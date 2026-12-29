# PC-1567 — Turning-Point-Gated Mirror Loss and Confinement Breakdown in Laser-Nanostructured Microcavity Box Traps

This repository contains a self-contained, reproducible **partial result** for OpenRSI Physics Commons problem **`PC-1567`** (`PC-001567`): *Anomalous high-transverse-momentum confinement breakdown in laser-nanostructured microcavity box traps*.

## Honest Scope

The primary experimental source (Busley et al., *Science* **375**, 1403–1406, 2022; `arXiv:2112.12787v1`) observes that for nanostructured mirror elevations $\Delta D_{\max} \ge 25\,\mathrm{nm}$ (up to $60\,\mathrm{nm}$), photons with transverse wave number $k_0 \ge 3\,\mu\mathrm{m}^{-1}$ are no longer confined, capping the trap depth near $1.4\,k_B T$, and states that *"the underlying mechanism of the effect is presently not understood and requires further studies."* Because neither FIB-SEM cross-sections nor spatially resolved wall-loss maps of Busley et al.'s specific mirrors are published, we do **not** claim to uniquely establish the microscopic defect chemistry inside those walls.

Directly addressing the review feedback on prior closed submission `#10558`, we deliver:
1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Exact non-paraxial microcavity dispersion (SymPy + 80-dps `python-flint` Arb), Eq. (S1) calibration, wall-encounter kinematics, and the adiabaticity/Landau–Zener bound ruling out smooth-wall $q \to q \pm 1$ longitudinal-mode conversion ($\omega_{\mathrm{FSR}}\tau_w = 16.56 \gg 1$, $|H_{q,q+1}|/\mathrm{FSR} \le 7.62\times 10^{-3}$), while identifying sharp cracks ($a \lesssim 87.2\,\mathrm{nm}$) where adiabaticity breaks.
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** $O(1)$-conditioned backward surface-admittance (Riccati) Maxwell solver (matching 80-dps Arb to $1.67\times 10^{-14}$) ruling out planar 1D DBR stopband leakage, TE/TM splitting, a-Si$\to$c-Si crystallization, bottom-layer pore exposure, and $0\text{–}60\,\mathrm{nm}$ 1D air-gap defect resonances (Mirror 1 loss at $k = 3\,\mu\mathrm{m}^{-1}$ is $\le 1.05\times 10^{-6}$, $< 4.7\%$ of the $22.69\,\mathrm{ppm}$ per-mirror baseline).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Analytical turning-point pinning law separating conservative barriers ($+54.9\%$ climb over $25\text{–}60\,\mathrm{nm}$), height-gated local wall loss ($0.00\%$ turning-point drift), and slope-gated wall loss (proven asymptotic collapse $\to 0$ for `erf` walls, $-33.2\%$ over $25\text{–}60\,\mathrm{nm}$; limit $1/4$ for `tanh` walls, $-24.7\%$), plus the $q$-scaling discriminant $k_c(q) \propto q^{-1/2}$ vs. $q^0$.
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`):** Full non-Hermitian complex-potential 1D Schrödinger eigensolve plus exact single-wall Riccati scattering (quantum Zeno reflection). Height-gated wall loss ($\Delta D_c = 25\,\mathrm{nm}$, $\mathcal{L}_{\mathrm{rt}} = 1\%$ per round trip — matching Kurtscheid et al.'s measured single-digit-percent loss above delamination) yields zero cutoff below $25\,\mathrm{nm}$ and pins $k_{\mathrm{cut}} \in [2.866,\,3.050]\,\mu\mathrm{m}^{-1}$ (half-span $\pm 3.11\%$) across $\Delta D_{\max} \in [25,\,60]\,\mathrm{nm}$. Slope-gated loss collapses $2.139 \to 1.538\,\mu\mathrm{m}^{-1}$ ($-28.1\%$). A gentle exponential ramp ($30\,\mathrm{ppm}$ at $20\,\mathrm{nm}$ $\to 2\%$ at $50\,\mathrm{nm}$) fails to pin ($[3.209,\,3.728]\,\mu\mathrm{m}^{-1}$, no hit at $25\,\mathrm{nm}$), establishing a sharp lower bound on loss turn-on steepness.
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`):** Full 2D symplectic velocity-Verlet billiard simulation in a Gaussian-convolved rounded-corner square box ($L = 40\,\mu\mathrm{m}$, $w_{10\text{–}90} = 3.7\,\mu\mathrm{m}$): $k_{50\%}$ stays pinned in $[2.904,\,3.190]\,\mu\mathrm{m}^{-1}$ across $\Delta D_{\max} \in [25,\,60]\,\mathrm{nm}$ (no hit at $20\,\mathrm{nm}$), while corner mixing reduces the axial-vs-diagonal anisotropy from ideal $\sqrt{2} = 1.414$ to $1.128$ ($50\,\mathrm{ps}$) and $1.028$ ($300\,\mathrm{ps}$).
6. **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`):** `13` `checked_by_calculation` entries (`6` dynamically flagged, zero hardcoded booleans) and `9` `manual_reading_only` entries spanning 8 opened arXiv PDFs and 6 Crossref-verified DOIs.
7. **Zero-dependency ISO C++17 cross-check (`cpp/crosscheck.cpp`, `data/cpp_results.json`):** Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, matching Theorems 1–4 to machine precision and independently confirming the 2D rounded-corner billiard transition with a SplitMix64 PRNG.

## Reproduction

```bash
export PYTHONDONTWRITEBYTECODE=1
bash verify.sh
python3 -B tamper_test.py
```

`verify.py` refuses `python -O` and `PYTHONOPTIMIZE=1` so assertions cannot be stripped, compiles and runs `cpp/crosscheck.cpp` live, re-verifies every dynamic audit flag, checks all Theorem 1–5 numerical invariants, and validates every file listed in `manifest.json` by size and SHA-256.

To regenerate all JSON artifacts from scratch:

```bash
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py
python3 -B scripts/audit_literature.py
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/pc1567_cc && /tmp/pc1567_cc > data/cpp_results.json && rm -f /tmp/pc1567_cc
```

## Repository Contents

- `proof.md` — Complete derivations, tables, quantitative results, and falsifiable experimental protocol
- `sources.md` — Opened primary sources, Crossref-verified DOIs, and access notes (zero redistributed PDFs/`.tex`)
- `log.md` — Chronological work log and caught-bug record
- `scripts/` — `prove_theorem_{1..5}.py` and `audit_literature.py`
- `cpp/crosscheck.cpp` — Zero-dependency ISO C++17 independent cross-check
- `data/` — Certified JSON outputs (`results_t1..t5.json`, `audit_report.json`, `cpp_results.json`)
- `verify.sh`, `verify.py`, `tamper_test.py` — Deterministic verifier and 28-test adversarial tamper suite
- `manifest.json`, `check_output.txt`, `summary.json` — SHA-256 integrity manifest and golden verification summary
- `trace/events.jsonl` — Redacted `pc-trace/1` research provenance trace

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
