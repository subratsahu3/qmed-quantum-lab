# Q-MED Lab — Memory-Engineered Entanglement Distillation

A futuristic yet physically grounded quantum physics research paper paired with **four functional interactive simulation laboratories** and an independent **exact Python physics verification engine** (zero external dependencies).

## Project Structure

- `paper/RESEARCH_PAPER.md` — Full research manuscript: exact pseudomode master equation, dual-tone Floquet Hamiltonian, Horodecki CHSH & Quantum Fisher Information formalism, Alicki thermodynamic audit, cryogenic SAW–transmon experimental blueprint, error budget, and falsification criteria.
- `simulations/qmed_sim.py` — Pure standard-library Python exact density-matrix RK4 solver (`8×8` complex system + pseudomode) with automated physics sanity checks (trace preservation, Hermiticity, positivity, energy conservation, Markovian vs. non-Markovian backflow comparison, Floquet disorder suppression).
- `simulations/verify_results.json` — Verified numerical benchmark output produced by `qmed_sim.py`.
- `lab/index.html` — Self-contained interactive 4-lab web suite (open directly in any browser):
  1. **Lab 1: Pseudomode Entanglement Chamber** — Real-time Non-Markovian vs. Markovian dynamics.
  2. **Lab 2: Tomography & Bell/CHSH Bench** — Simulated shot-noise Pauli measurements, reconstructed $\rho_{AB}$, and live CHSH violation gauge.
  3. **Lab 3: Floquet Phase-Space Scanner** — Live 2D heatmap sweep discovering the Entanglement Distillation Island.
  4. **Lab 4: Thermodynamic Audit & Cryogenic Blueprint** — Alicki work/heat/energy ledger, QFI SQL tracker, and interactive chip/dilution-fridge diagram.

## Quick Start

### Run the Python Physics Verification Engine
```powershell
python D:\Subrat\qmed-quantum-lab\simulations\qmed_sim.py
```

### Open the Interactive 4-Lab Suite
Open `D:\Subrat\qmed-quantum-lab\lab\index.html` directly in your browser (or serve locally with `python -m http.server 8080` inside `D:\Subrat\qmed-quantum-lab\lab`).
