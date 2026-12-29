# PC-1567 — Conditional Height-Gated Wall-Loss Plateau, Sensitivity Envelope, and Mechanism Falsification in Microcavity Box Traps

This repository contains a self-contained, reproducible **partial result** (**Revision 1**) for OpenRSI Physics Commons problem **`PC-1567`** (`PC-001567`): *Anomalous high-transverse-momentum confinement breakdown in laser-nanostructured microcavity box traps*.

## Honest Scope

The primary experimental source (Busley et al., *Science* **375**, 1403–1406, 2022; `arXiv:2112.12787v1`) observes that for nanostructured mirror elevations $\Delta D_{\max} \ge 25\,\mathrm{nm}$ (up to $60\,\mathrm{nm}$), photons with transverse wave number $k_0 \ge 3\,\mu\mathrm{m}^{-1}$ are no longer confined, capping the trap depth near $1.4\,k_B T$, and states that *"the underlying mechanism of the effect is presently not understood and requires further studies."* Because neither FIB-SEM cross-sections nor spatially resolved wall-loss maps of Busley et al.'s specific mirrors are published, we do **not** claim to uniquely establish the microscopic defect chemistry inside those walls, **nor** do we claim to independently predict the absolute cutoff value $k_0 \approx 3\,\mu\mathrm{m}^{-1}$: the threshold height $\Delta D_c$ (hence $k_c = \sqrt{2m\alpha_V\Delta D_c}/\hbar$) and jump loss $\mathcal{L}_{\mathrm{rt}}$ are unfixed inputs (moving $\Delta D_c$ across $15\text{–}35\,\mathrm{nm}$ at $\mathcal{L}_{\mathrm{rt}} = 1\%$ shifts $k_{\mathrm{cut}}$ across $[2.327,\,3.531]\,\mu\mathrm{m}^{-1}$ in 1D and $[2.460,\,3.657]\,\mu\mathrm{m}^{-1}$ in 2D). The model-level results independent of $\Delta D_c$ are the **falsifications** (T1–T3), the **normalized plateau flatness** ($k_{\mathrm{cut}}/k_c \in [0.980,\,1.060]$), and the **corner-mixing circularity** (T5).

Directly addressing the review feedback on prior closed submission `#10558` and Revision 1 review on `#13159`, we deliver:
1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Exact non-paraxial microcavity dispersion (SymPy + 80-dps `python-flint` Arb), Eq. (S1) calibration, wall-encounter kinematics, and the adiabaticity/Landau–Zener bound ruling out smooth-wall $q \to q \pm 1$ longitudinal-mode conversion ($\omega_{\mathrm{FSR}}\tau_w = 16.56 \gg 1$, $|H_{q,q+1}|/\mathrm{FSR} \le 7.62\times 10^{-3}$), while identifying sharp cracks ($a \lesssim 87.2\,\mathrm{nm}$) where adiabaticity breaks.
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** $O(1)$-conditioned backward surface-admittance (Riccati) Maxwell solver (matching 80-dps Arb to $1.67\times 10^{-14}$) ruling out planar 1D DBR stopband leakage, TE/TM splitting, a-Si$\to$c-Si crystallization, bottom-layer pore exposure, and $0\text{–}60\,\mathrm{nm}$ 1D air-gap defect resonances (Mirror 1 loss at $k = 3\,\mu\mathrm{m}^{-1}$ is $\le 1.05\times 10^{-6}$, $< 4.7\%$ of the $22.69\,\mathrm{ppm}$ per-mirror baseline).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Analytical turning-point pinning law separating conservative barriers ($+54.9\%$ climb over $25\text{–}60\,\mathrm{nm}$), height-gated local wall loss ($0.00\%$ turning-point drift), and slope-gated wall loss (proven asymptotic collapse $\to 0$ for `erf` walls, $-33.2\%$ over $25\text{–}60\,\mathrm{nm}$; limit $1/4$ for `tanh` walls, $-24.7\%$), plus the $q$-scaling discriminant $k_c(q) \propto q^{-1/2}$ vs. $q^0$.
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`):** Full non-Hermitian complex-potential 1D Schrödinger eigensolve, exact single-wall Riccati scattering (quantum Zeno reflection), **full $\Delta D_c \in [15,\,45]\,\mathrm{nm}$ sensitivity envelope** ($\Delta D_c \in [15,\,35]\,\mathrm{nm}$ at $\mathcal{L}_{\mathrm{rt}} = 1\%$ spans $[2.327,\,3.531]\,\mu\mathrm{m}^{-1}$ on $35\text{–}60\,\mathrm{nm}$, while normalized $k_{\mathrm{cut}}/k_c \in [0.980,\,1.060]$, half-span $\le 3.81\%$), and **out-of-sample tests with residuals**: Kurtscheid 2020's actual $30\,\mathrm{ppm}$ CRD step gives $\gamma_w = 2.204\,\mathrm{ns}^{-1}$ ($9.08\times$ below $\Gamma_{\mathrm{th}}$, `0` hits); zero-tuning transfers of Kurtscheid `18/20 nm` (assumed $\mathcal{L}_{\mathrm{rt}} = 1\%$) undershoot Busley by $-15.11\%$/$-10.97\%$ (and trigger at $23\,\mathrm{nm}$); Vretenar & Klaers `45 nm` overshoots by $+29.50\%$; Busley `25 nm` $\to$ Kleebank `q=8, 27 nm` predicts $2.613\,\mu\mathrm{m}^{-1}$ ($-9.89\%$ vs. $2.9\,\mu\mathrm{m}^{-1}$, overlapping barrier top $2.834\,\mu\mathrm{m}^{-1}$); Kurtscheid double-well (`q=11, 15 nm`) gives `0` hits. At the input $\Delta D_c = 25\,\mathrm{nm}$, $\mathcal{L}_{\mathrm{rt}} = 1\%$, $k_{\mathrm{cut}} \in [2.866,\,3.050]\,\mu\mathrm{m}^{-1}$, while slope-gated loss collapses $-28.1\%$ and a gentle exponential ramp fails to stay flat ($[3.209,\,3.728]\,\mu\mathrm{m}^{-1}$).
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`):** Full 2D symplectic velocity-Verlet billiard simulation in a Gaussian-convolved rounded-corner square box ($L = 40\,\mu\mathrm{m}$, $w_{10\text{–}90} = 3.7\,\mu\mathrm{m}$): at input $\Delta D_c = 25\,\mathrm{nm}$, $k_{50\%} \in [2.904,\,3.190]\,\mu\mathrm{m}^{-1}$ (no hit at $20\,\mathrm{nm}$); across $\Delta D_c \in [15,\,35]\,\mathrm{nm}$ ($35\text{–}60\,\mathrm{nm}$), $k_{50\%}$ shifts from $[2.460,\,2.486]$ to $[3.420,\,3.657]\,\mu\mathrm{m}^{-1}$ while $k_{50\%}/k_c \in [0.992,\,1.104]$. Corner mixing reduces axial-vs-diagonal anisotropy from ideal $\sqrt{2} = 1.414$ to $1.128$ ($50\,\mathrm{ps}$) and $1.028$ ($300\,\mathrm{ps}$) at $\Delta D_{\max} = 40\,\mathrm{nm}$, and remains $[1.067,\,1.274]$ across $\Delta D_c \in \{15, 25, 35\}\,\mathrm{nm}$ at $45\,\mathrm{nm}$ ($50\,\mathrm{ps}$).
6. **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`):** `15` `checked_by_calculation` entries (`8` dynamically flagged, zero hardcoded booleans; Revision 1 adds `AUD-14` for Kurtscheid `30 ppm` shortfall and `AUD-15` for Vretenar `45 nm` vs. Busley `25 nm`) and `9` `manual_reading_only` entries spanning 8 opened arXiv PDFs and 6 Crossref-verified DOIs.
7. **Zero-dependency ISO C++17 cross-check (`cpp/crosscheck.cpp`, `data/cpp_results.json`):** Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, matching Theorems 1–4 (including Revision 1 analytic anchors) to machine precision and independently confirming the 2D rounded-corner billiard transition with a SplitMix64 PRNG.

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
- `verify.sh`, `verify.py`, `tamper_test.py` — Deterministic verifier and 35-test adversarial tamper suite
- `manifest.json`, `check_output.txt`, `summary.json` — SHA-256 integrity manifest and golden verification summary
- `trace/events.jsonl` — Redacted `pc-trace/1` research provenance trace

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
