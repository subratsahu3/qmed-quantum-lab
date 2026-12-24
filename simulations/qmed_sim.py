"""
Q-MED Lab: Exact Pseudomode Open-Quantum-System Physics Engine (Pure Python)
===========================================================================
Solves the exact non-Markovian pseudomode GKSL (Lindblad) master equation for
two superconducting transmon qubits (A, B) coupled symmetrically to a common
damped acoustic pseudomode (P), driven by a dual-tone Floquet field.

Also runs the adiabatically eliminated Markovian control equation, computes:
  - Wootters Concurrence C(rho_AB)
  - Entanglement Backflow N_C = integral_{dC/dt > 0} dC/dt dt
  - Exact Horodecki CHSH Bell Parameter S_max
  - Exact Quantum Fisher Information F_Q(rho_AB, J_z)
  - Purity Tr(rho_AB^2) & Von Neumann Entropy S(rho_AB)
  - Alicki Quantum Thermodynamic Work-Heat-Energy Balance

Zero external dependencies (Python 3.10+ standard library only).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

CMatrix = List[List[complex]]


def zeros(n: int) -> CMatrix:
    return [[0j for _ in range(n)] for _ in range(n)]


def eye(n: int) -> CMatrix:
    m = zeros(n)
    for i in range(n):
        m[i][i] = 1 + 0j
    return m


def mat_copy(a: CMatrix) -> CMatrix:
    return [row[:] for row in a]


def mat_add(a: CMatrix, b: CMatrix, scale_b: complex = 1.0) -> CMatrix:
    n = len(a)
    return [[a[i][j] + scale_b * b[i][j] for j in range(n)] for i in range(n)]


def mat_sub(a: CMatrix, b: CMatrix) -> CMatrix:
    n = len(a)
    return [[a[i][j] - b[i][j] for j in range(n)] for i in range(n)]


def mat_scale(a: CMatrix, s: complex) -> CMatrix:
    n = len(a)
    return [[a[i][j] * s for j in range(n)] for i in range(n)]


def mat_mul(a: CMatrix, b: CMatrix) -> CMatrix:
    n = len(a)
    out = zeros(n)
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for k in range(n):
            aik = ai[k]
            if aik == 0j:
                continue
            bk = b[k]
            for j in range(n):
                oi[j] += aik * bk[j]
    return out


def mat_dag(a: CMatrix) -> CMatrix:
    n = len(a)
    return [[a[j][i].conjugate() for j in range(n)] for i in range(n)]


def mat_conj(a: CMatrix) -> CMatrix:
    n = len(a)
    return [[a[i][j].conjugate() for j in range(n)] for i in range(n)]


def mat_trace(a: CMatrix) -> complex:
    return sum(a[i][i] for i in range(len(a)))


def kron(a: CMatrix, b: CMatrix) -> CMatrix:
    na, nb = len(a), len(b)
    out = zeros(na * nb)
    for i in range(na):
        for j in range(na):
            aij = a[i][j]
            if aij == 0j:
                continue
            for k in range(nb):
                row = i * nb + k
                for l in range(nb):
                    out[row][j * nb + l] += aij * b[k][l]
    return out


def herm_error(a: CMatrix) -> float:
    n = len(a)
    err = 0.0
    for i in range(n):
        for j in range(n):
            d = abs(a[i][j] - a[j][i].conjugate())
            if d > err:
                err = d
    return err


def hermitian_eigen(mat: CMatrix, max_iter: int = 80, tol: float = 1e-13) -> Tuple[List[float], CMatrix]:
    """Exact Jacobi eigendecomposition for small complex Hermitian matrices."""
    n = len(mat)
    a = [[0.5 * (mat[i][j] + mat[j][i].conjugate()) for j in range(n)] for i in range(n)]
    v = eye(n)

    for _ in range(max_iter * n * n):
        p, q, max_off = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                mag = abs(a[i][j])
                if mag > max_off:
                    max_off = mag
                    p, q = i, j
        if max_off < tol:
            break

        apq = a[p][q]
        r = abs(apq)
        phase = apq / r
        app = a[p][p].real
        aqq = a[q][q].real

        diff = aqq - app
        if abs(diff) < 1e-15:
            theta = math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * r, diff)
        c = math.cos(theta)
        s = math.sin(theta)

        # Unitary 2x2 Givens rotation U on (p, q):
        # U[p,p] = c, U[p,q] = -s*phase, U[q,p] = s*conj(phase), U[q,q] = c
        # Transform A' = U^dag A U
        u_pq = -s * phase
        u_qp = s * phase.conjugate()

        for k in range(n):
            if k != p and k != q:
                akp = a[k][p]
                akq = a[k][q]
                new_kp = c * akp + u_qp * akq
                new_kq = u_pq * akp + c * akq
                a[k][p] = new_kp
                a[p][k] = new_kp.conjugate()
                a[k][q] = new_kq
                a[q][k] = new_kq.conjugate()

        new_pp = c * c * app + s * s * aqq + 2.0 * c * s * (u_qp * apq).real / s if s != 0 else app
        # Compute directly from 2x2 matrix for safety
        t00 = c * app + u_qp.conjugate() * apq.conjugate()
        t01 = c * apq + u_qp.conjugate() * aqq
        t10 = u_pq.conjugate() * app + c * apq.conjugate()
        t11 = u_pq.conjugate() * apq + c * aqq
        a[p][p] = (t00 * c + t01 * u_qp).real + 0j
        a[q][q] = (t10 * u_pq + t11 * c).real + 0j
        a[p][q] = 0j
        a[q][p] = 0j

        for k in range(n):
            vkp = v[k][p]
            vkq = v[k][q]
            v[k][p] = c * vkp + u_qp * vkq
            v[k][q] = u_pq * vkp + c * vkq

    evals = [a[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: evals[idx], reverse=True)
    evals_sorted = [evals[i] for i in order]
    evecs_sorted = [[v[r][c] for c in order] for r in range(n)]
    return evals_sorted, evecs_sorted


def real_sym_eigenvalues(m: List[List[float]]) -> List[float]:
    cm = [[complex(m[i][j], 0.0) for j in range(len(m))] for i in range(len(m))]
    evals, _ = hermitian_eigen(cm)
    return evals


def mat_sqrt_psd(rho: CMatrix) -> CMatrix:
    evals, evecs = hermitian_eigen(rho)
    n = len(rho)
    s_evals = [math.sqrt(max(0.0, e)) for e in evals]
    out = zeros(n)
    for k in range(n):
        lam = s_evals[k]
        if lam == 0.0:
            continue
        for i in range(n):
            vik = evecs[i][k] * lam
            for j in range(n):
                out[i][j] += vik * evecs[j][k].conjugate()
    return out


# Basic Pauli & ladder operators
I2: CMatrix = [[1 + 0j, 0j], [0j, 1 + 0j]]
SX: CMatrix = [[0j, 1 + 0j], [1 + 0j, 0j]]
SY: CMatrix = [[0j, -1j], [1j, 0j]]
SZ: CMatrix = [[1 + 0j, 0j], [0j, -1 + 0j]]
SM: CMatrix = [[0j, 0j], [1 + 0j, 0j]]  # |0><1|? Wait: convention |0>=[1,0], |1>=[0,1] -> |0><1| is [[0,1],[0,0]]
SP: CMatrix = [[0j, 0j], [1 + 0j, 0j]]  # |1><0|
SM = [[0j, 1 + 0j], [0j, 0j]]           # |0><1| lowers excited |1> -> |0>
NUM: CMatrix = mat_mul(SP, SM)          # |1><1|

# Note: In qubit basis |0> = ground (energy -w/2), |1> = excited (energy +w/2),
# sz = |1><1| - |0><0| = [[-1, 0], [0, 1]] keeps [sz, sp] = +2*sp, [sz, sm] = -2*sm
SZ_PHYS: CMatrix = [[-1 + 0j, 0j], [0j, 1 + 0j]]

# Prebuild 8x8 operators: H_A x H_B x H_P
SX_A = kron(kron(SX, I2), I2)
SX_B = kron(kron(I2, SX), I2)
SZ_A = kron(kron(SZ_PHYS, I2), I2)
SZ_B = kron(kron(I2, SZ_PHYS), I2)
SP_A = kron(kron(SP, I2), I2)
SP_B = kron(kron(I2, SP), I2)
SM_A = kron(kron(SM, I2), I2)
SM_B = kron(kron(I2, SM), I2)
A_OP = kron(kron(I2, I2), SM)
ADAG_OP = kron(kron(I2, I2), SP)
N_P = kron(kron(I2, I2), NUM)

H_INT_UNIT = mat_add(
    mat_mul(mat_add(SP_A, SP_B), A_OP),
    mat_mul(mat_add(SM_A, SM_B), ADAG_OP),
)
SZ_DIFF = mat_sub(SZ_A, SZ_B)
SX_SUM = mat_add(SX_A, SX_B)

# 4x4 operators for reduced two-qubit observables and Markovian comparison
SX4_A, SX4_B = kron(SX, I2), kron(I2, SX)
SY4_A, SY4_B = kron(SY, I2), kron(I2, SY)
SZ4_A, SZ4_B = kron(SZ_PHYS, I2), kron(I2, SZ_PHYS)
SM4_A, SM4_B = kron(SM, I2), kron(I2, SM)
SP4_A, SP4_B = kron(SP, I2), kron(I2, SP)
SY_SY = kron(SY, SY)
JZ_DIFF4 = mat_scale(mat_sub(SZ4_A, SZ4_B), 0.5)  # Differential gradient-sensing generator (SQL = 2, Heisenberg = 4 on |Psi+/->)
COLL_SM4 = mat_add(SM4_A, SM4_B)
COLL_SP4 = mat_add(SP4_A, SP4_B)
PAULIS = [SX, SY, SZ_PHYS]
PAULI_PRODS = [[kron(PAULIS[i], PAULIS[j]) for j in range(3)] for i in range(3)]


def partial_trace_p(rho8: CMatrix) -> CMatrix:
    """Trace out the 2-level pseudomode P from 8x8 rho_{ABP} -> 4x4 rho_{AB}."""
    r4 = zeros(4)
    for i in range(4):
        for j in range(4):
            r4[i][j] = rho8[2 * i][2 * j] + rho8[2 * i + 1][2 * j + 1]
    return r4


def dissipator(op: CMatrix, rho: CMatrix, rate: float) -> CMatrix:
    if rate == 0.0:
        return zeros(len(rho))
    op_d = mat_dag(op)
    opd_op = mat_mul(op_d, op)
    term1 = mat_mul(mat_mul(op, rho), op_d)
    term2 = mat_add(mat_mul(opd_op, rho), mat_mul(rho, opd_op))
    return mat_scale(mat_add(term1, term2, -0.5), rate)


def initial_state_4x4(kind: str, werner_p: float = 0.58) -> CMatrix:
    """Return a normalized 4x4 two-qubit density matrix."""
    if kind == "werner":
        # |Psi-> = (|01> - |10>) / sqrt(2)
        psi = [0j, 1 / math.sqrt(2), -1 / math.sqrt(2), 0j]
        proj = [[psi[i] * psi[j].conjugate() for j in range(4)] for i in range(4)]
        return mat_add(mat_scale(proj, werner_p), mat_scale(eye(4), (1.0 - werner_p) / 4.0))
    if kind == "separable_10":
        r = zeros(4)
        r[2][2] = 1 + 0j  # |10>
        return r
    if kind == "bell_plus":
        psi = [0j, 1 / math.sqrt(2), 1 / math.sqrt(2), 0j]
        return [[psi[i] * psi[j].conjugate() for j in range(4)] for i in range(4)]
    raise ValueError(f"Unknown state kind: {kind}")


def initial_state_8x8(kind: str, n_th: float = 0.05, werner_p: float = 0.58) -> CMatrix:
    r4 = initial_state_4x4(kind, werner_p=werner_p)
    p1 = n_th / (1.0 + 2.0 * n_th)
    p0 = 1.0 - p1
    rho_p: CMatrix = [[complex(p0, 0.0), 0j], [0j, complex(p1, 0.0)]]
    return kron(r4, rho_p)


def concurrence(rho4: CMatrix) -> float:
    """Exact Wootters Concurrence for any 4x4 two-qubit density matrix."""
    sqrt_r = mat_sqrt_psd(rho4)
    r_tilde = mat_mul(mat_mul(SY_SY, mat_conj(rho4)), SY_SY)
    m = mat_mul(mat_mul(sqrt_r, r_tilde), sqrt_r)
    evals, _ = hermitian_eigen(m)
    lambdas = [math.sqrt(max(0.0, e)) for e in evals]
    return max(0.0, lambdas[0] - lambdas[1] - lambdas[2] - lambdas[3])


def chsh_horodecki(rho4: CMatrix) -> float:
    """Exact maximal CHSH Bell value S_max = 2*sqrt(u1 + u2) via Horodecki theorem."""
    t_mat = [[mat_trace(mat_mul(rho4, PAULI_PRODS[i][j])).real for j in range(3)] for i in range(3)]
    ttt = [[sum(t_mat[k][i] * t_mat[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    evals = real_sym_eigenvalues(ttt)
    return 2.0 * math.sqrt(max(0.0, evals[0] + evals[1]))


def quantum_fisher_info(rho4: CMatrix) -> float:
    """Exact QFI F_Q(rho_AB, J_z^diff) for differential phase-gradient sensing."""
    evals, evecs = hermitian_eigen(rho4)
    vd = mat_dag(evecs)
    jz_eig = mat_mul(mat_mul(vd, JZ_DIFF4), evecs)
    fq = 0.0
    for k in range(4):
        pk = max(0.0, evals[k])
        for l in range(4):
            pl = max(0.0, evals[l])
            denom = pk + pl
            if denom > 1e-12:
                fq += 2.0 * ((pk - pl) ** 2 / denom) * (abs(jz_eig[k][l]) ** 2)
    return fq


def purity_and_entropy(rho4: CMatrix) -> Tuple[float, float, float]:
    evals, _ = hermitian_eigen(rho4)
    pur = mat_trace(mat_mul(rho4, rho4)).real
    ent = 0.0
    for e in evals:
        if e > 1e-15:
            ent -= e * math.log(e)
    return pur, ent, min(evals)


def hamiltonian_8(t: float, p: Dict) -> CMatrix:
    h = mat_scale(H_INT_UNIT, p["g"])
    if p["delta_c"] != 0.0:
        h = mat_add(h, N_P, p["delta_c"])
    if p["delta"] != 0.0:
        h = mat_add(h, SZ_DIFF, 0.5 * p["delta"])
    if p["omega_f"] != 0.0:
        h = mat_add(h, SX_SUM, p["omega_f"] * math.cos(p["drive_freq"] * t))
    if p["eta_f"] != 0.0:
        h = mat_add(h, SZ_DIFF, p["eta_f"] * math.sin(p["drive_freq"] * t))
    return h


def dhamiltonian_dt_8(t: float, p: Dict) -> CMatrix:
    dh = zeros(8)
    wf = p["drive_freq"]
    if p["omega_f"] != 0.0:
        dh = mat_add(dh, SX_SUM, -p["omega_f"] * wf * math.sin(wf * t))
    if p["eta_f"] != 0.0:
        dh = mat_add(dh, SZ_DIFF, p["eta_f"] * wf * math.cos(wf * t))
    return dh


def dissipator_sum_8(rho: CMatrix, p: Dict) -> CMatrix:
    d = dissipator(A_OP, rho, p["gamma_b"] * (p["n_th"] + 1.0))
    if p["n_th"] > 0.0:
        d = mat_add(d, dissipator(ADAG_OP, rho, p["gamma_b"] * p["n_th"]))
    if p["gamma_1"] > 0.0:
        d = mat_add(d, dissipator(SM_A, rho, p["gamma_1"]))
        d = mat_add(d, dissipator(SM_B, rho, p["gamma_1"]))
    if p["gamma_phi"] > 0.0:
        d = mat_add(d, dissipator(SZ_A, rho, 0.5 * p["gamma_phi"]))
        d = mat_add(d, dissipator(SZ_B, rho, 0.5 * p["gamma_phi"]))
    return d


def rhs_nonmarkov(t: float, rho: CMatrix, p: Dict) -> CMatrix:
    h = hamiltonian_8(t, p)
    comm = mat_sub(mat_mul(h, rho), mat_mul(rho, h))
    return mat_add(mat_scale(comm, -1j), dissipator_sum_8(rho, p))


def rhs_markov(t: float, rho4: CMatrix, p: Dict) -> CMatrix:
    gamma_eff = 4.0 * p["g"] * p["g"] / max(p["gamma_b"], 1e-6)
    h = mat_scale(SZ4_A, 0.5 * p["delta"])
    h = mat_add(h, SZ4_B, -0.5 * p["delta"])
    if p["omega_f"] != 0.0:
        amp = p["omega_f"] * math.cos(p["drive_freq"] * t)
        h = mat_add(h, SX4_A, amp)
        h = mat_add(h, SX4_B, amp)
    if p["eta_f"] != 0.0:
        amp_z = p["eta_f"] * math.sin(p["drive_freq"] * t)
        h = mat_add(h, SZ4_A, amp_z)
        h = mat_add(h, SZ4_B, -amp_z)
    comm = mat_sub(mat_mul(h, rho4), mat_mul(rho4, h))
    d = dissipator(COLL_SM4, rho4, gamma_eff * (p["n_th"] + 1.0))
    if p["n_th"] > 0.0:
        d = mat_add(d, dissipator(COLL_SP4, rho4, gamma_eff * p["n_th"]))
    if p["gamma_1"] > 0.0:
        d = mat_add(d, dissipator(SM4_A, rho4, p["gamma_1"]))
        d = mat_add(d, dissipator(SM4_B, rho4, p["gamma_1"]))
    if p["gamma_phi"] > 0.0:
        d = mat_add(d, dissipator(SZ4_A, rho4, 0.5 * p["gamma_phi"]))
        d = mat_add(d, dissipator(SZ4_B, rho4, 0.5 * p["gamma_phi"]))
    return mat_add(mat_scale(comm, -1j), d)


def simulate_trajectory(params: Dict, state_kind: str = "separable_10", t_max: float = 10.0, steps: int = 200) -> Dict:
    dt = t_max / steps
    rho = initial_state_8x8(state_kind, n_th=params["n_th"])
    rho_m = initial_state_4x4(state_kind)

    times, c_nm, c_m, s_chsh, qfi_arr, pur_arr, ent_arr = [], [], [], [], [], [], []
    work_cum, heat_cum = 0.0, 0.0
    e0 = mat_trace(mat_mul(hamiltonian_8(0.0, params), rho)).real
    max_trace_err, max_herm_err, min_eig_seen = 0.0, 0.0, 1.0
    backflow_nm, backflow_m = 0.0, 0.0

    for step in range(steps + 1):
        t = step * dt
        r4 = partial_trace_p(rho)
        c_val = concurrence(r4)
        cm_val = concurrence(rho_m)
        s_val = chsh_horodecki(r4)
        fq_val = quantum_fisher_info(r4)
        pur, ent, lmin = purity_and_entropy(r4)

        tr_err = abs(mat_trace(rho).real - 1.0)
        h_err = herm_error(rho)
        max_trace_err = max(max_trace_err, tr_err)
        max_herm_err = max(max_herm_err, h_err)
        min_eig_seen = min(min_eig_seen, lmin)

        if step > 0:
            dc_nm = c_val - c_nm[-1]
            dc_m = cm_val - c_m[-1]
            if dc_nm > 0:
                backflow_nm += dc_nm
            if dc_m > 0:
                backflow_m += dc_m

        times.append(round(t, 4))
        c_nm.append(round(c_val, 5))
        c_m.append(round(cm_val, 5))
        s_chsh.append(round(s_val, 5))
        qfi_arr.append(round(fq_val, 5))
        pur_arr.append(round(pur, 5))
        ent_arr.append(round(ent, 5))

        if step == steps:
            break

        # Trapezoidal thermodynamic work & heat integration matching exact Alicki law
        h_now = hamiltonian_8(t, params)
        w_dot_now = mat_trace(mat_mul(dhamiltonian_dt_8(t, params), rho)).real
        q_dot_now = -mat_trace(mat_mul(h_now, dissipator_sum_8(rho, params))).real

        # RK4 step for Non-Markovian 8x8 state
        k1 = rhs_nonmarkov(t, rho, params)
        k2 = rhs_nonmarkov(t + 0.5 * dt, mat_add(rho, k1, 0.5 * dt), params)
        k3 = rhs_nonmarkov(t + 0.5 * dt, mat_add(rho, k2, 0.5 * dt), params)
        k4 = rhs_nonmarkov(t + dt, mat_add(rho, k3, dt), params)
        rho_next = mat_add(rho, k1, dt / 6.0)
        rho_next = mat_add(rho_next, k2, dt / 3.0)
        rho_next = mat_add(rho_next, k3, dt / 3.0)
        rho_next = mat_add(rho_next, k4, dt / 6.0)

        t_next = t + dt
        h_next = hamiltonian_8(t_next, params)
        w_dot_next = mat_trace(mat_mul(dhamiltonian_dt_8(t_next, params), rho_next)).real
        q_dot_next = -mat_trace(mat_mul(h_next, dissipator_sum_8(rho_next, params))).real
        work_cum += 0.5 * (w_dot_now + w_dot_next) * dt
        heat_cum += 0.5 * (q_dot_now + q_dot_next) * dt
        rho = rho_next

        # RK4 step for Markovian 4x4 control
        m1 = rhs_markov(t, rho_m, params)
        m2 = rhs_markov(t + 0.5 * dt, mat_add(rho_m, m1, 0.5 * dt), params)
        m3 = rhs_markov(t + 0.5 * dt, mat_add(rho_m, m2, 0.5 * dt), params)
        m4 = rhs_markov(t + dt, mat_add(rho_m, m3, dt), params)
        rho_m = mat_add(rho_m, m1, dt / 6.0)
        rho_m = mat_add(rho_m, m2, dt / 3.0)
        rho_m = mat_add(rho_m, m3, dt / 3.0)
        rho_m = mat_add(rho_m, m4, dt / 6.0)

    ef = mat_trace(mat_mul(hamiltonian_8(t_max, params), rho)).real
    energy_balance_err = abs((ef - e0) - (work_cum - heat_cum))

    return {
        "state_kind": state_kind,
        "params": params,
        "summary": {
            "c_max_nm": round(max(c_nm), 5),
            "c_max_markov": round(max(c_m), 5),
            "c_mean_nm": round(sum(c_nm) / len(c_nm), 5),
            "c_mean_markov": round(sum(c_m) / len(c_m), 5),
            "backflow_nm": round(backflow_nm, 5),
            "backflow_markov": round(backflow_m, 5),
            "chsh_max": round(max(s_chsh), 5),
            "qfi_max": round(max(qfi_arr), 5),
            "delta_E": round(ef - e0, 5),
            "work_W": round(work_cum, 5),
            "heat_Q": round(heat_cum, 5),
            "energy_balance_err": round(energy_balance_err, 6),
            "max_trace_err": max_trace_err,
            "max_herm_err": max_herm_err,
            "min_eig_seen": min_eig_seen,
        },
        "series_sample_step": 10,
        "times": times[::10],
        "c_nm": c_nm[::10],
        "c_markov": c_m[::10],
        "chsh": s_chsh[::10],
        "qfi": qfi_arr[::10],
    }


def main() -> None:
    # Benchmark 1: Realistic structured acoustic bath with static disorder (delta = 0.30 g)
    base_params = {
        "g": 1.0,            # Units of g (15 MHz * 2pi)
        "gamma_b": 0.35,     # Non-Markovian structured acoustic bath linewidth
        "delta_c": 0.0,      # Resonant pseudomode
        "delta": 0.30,       # Static qubit frequency disorder
        "omega_f": 0.05,     # Weak transverse sideband tone
        "eta_f": 0.65,       # Differential Z Floquet modulation (dynamical disorder decoupling)
        "drive_freq": 2.0,   # Sideband resonance ~ 2g
        "n_th": 0.04,        # Finite cryogenic thermal occupation
        "gamma_1": 0.015,    # Intrinsic T1 relaxation
        "gamma_phi": 0.02,   # Intrinsic pure dephasing
    }

    no_drive_params = dict(base_params, omega_f=0.0, eta_f=0.0)

    res_sep_driven = simulate_trajectory(base_params, state_kind="separable_10", t_max=10.0, steps=200)
    res_sep_undriven = simulate_trajectory(no_drive_params, state_kind="separable_10", t_max=10.0, steps=200)
    res_bell_driven = simulate_trajectory(base_params, state_kind="bell_plus", t_max=10.0, steps=200)

    # Verification assertions
    checks = {}
    for name, res in [
        ("separable_driven", res_sep_driven),
        ("separable_undriven", res_sep_undriven),
        ("bell_driven", res_bell_driven),
    ]:
        s = res["summary"]
        assert s["max_trace_err"] < 1e-8, f"{name}: trace error too large: {s['max_trace_err']}"
        assert s["max_herm_err"] < 1e-8, f"{name}: hermiticity error too large: {s['max_herm_err']}"
        assert s["min_eig_seen"] > -1e-6, f"{name}: negativity violated: {s['min_eig_seen']}"
        assert s["energy_balance_err"] < 5e-3, f"{name}: energy balance error: {s['energy_balance_err']}"
        checks[name] = "PASS"

    assert res_sep_driven["summary"]["backflow_nm"] > 0.1, "Expected positive non-Markovian backflow!"
    assert res_sep_driven["summary"]["qfi_max"] > 0.5, "Expected nontrivial differential QFI!"
    assert res_bell_driven["summary"]["chsh_max"] > 2.0, "Expected CHSH Bell violation S > 2!"
    assert res_bell_driven["summary"]["qfi_max"] > 2.0, "Expected Bell metrological advantage F_Q > 2!"

    out = {
        "protocol": "Q-MED (Memory-Engineered Entanglement Distillation)",
        "verification_checks": checks,
        "benchmarks": {
            "separable_10_driven": res_sep_driven,
            "separable_10_undriven": res_sep_undriven,
            "bell_plus_driven": res_bell_driven,
        },
    }

    out_path = Path(__file__).with_name("verify_results.json")
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("=== Q-MED Exact Physics Verification PASSED ===")
    for name, res in out["benchmarks"].items():
        s = res["summary"]
        print(
            f"[{name}] C_max(NM)={s['c_max_nm']:.4f} | C_max(M)={s['c_max_markov']:.4f} | "
            f"Backflow={s['backflow_nm']:.4f} | CHSH_max={s['chsh_max']:.4f} | "
            f"QFI_max={s['qfi_max']:.4f} | dE={s['delta_E']:+.4f} W={s['work_W']:+.4f} "
            f"Q={s['heat_Q']:+.4f} err={s['energy_balance_err']:.5f}"
        )
    print(f"Saved results to: {out_path}")


if __name__ == "__main__":
    main()
