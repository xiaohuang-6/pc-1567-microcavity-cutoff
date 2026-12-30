# PC-1567 — Quantitative Mechanism Exclusions (and Withdrawn Height-Gated-Loss Hypothesis) in Microcavity Box Traps

This repository contains a self-contained, reproducible **partial result (exclusions only, Revision 2)** for OpenRSI Physics Commons problem **`PC-1567`** (`PC-001567`): *Anomalous high-transverse-momentum confinement breakdown in laser-nanostructured microcavity box traps*.

## Honest Scope

The primary experimental source (Busley et al., *Science* **375**, 1403–1406, 2022; `arXiv:2112.12787v1`) observes that for nanostructured mirror elevations $\Delta D_{\max} \ge 25\,\mathrm{nm}$ (up to $60\,\mathrm{nm}$), photons with transverse wave number $k_0 \ge 3\,\mu\mathrm{m}^{-1}$ are no longer confined, capping the trap depth near $1.4\,k_B T$, and states that *"the underlying mechanism of the effect is presently not understood and requires further studies."*

**Revision 2 withdrawal notice:** We **withdraw the height-gated wall-loss model (`H1`) as a supported result** and present this work as **quantitative exclusions only**. Switching on a loss at height $\Delta D_c$ places the cutoff near $k_c = \sqrt{2m\alpha_V\Delta D_c}/\hbar$ by construction (moving $\Delta D_c$ over $15\text{–}35\,\mathrm{nm}$ at $\mathcal{L}_{\mathrm{rt}} = 1\%$ shifts $k_{\mathrm{cut}}$ across $[2.327,\,3.531]\,\mu\mathrm{m}^{-1}$ in 1D and $[2.460,\,3.657]\,\mu\mathrm{m}^{-1}$ in 2D), and `H1` passes **no** independent above-threshold comparison with data not used to choose $\Delta D_c$ (Kurtscheid `30 ppm` gives `0` hits / $9.08\times$ shortfall; `18/20 nm` transfers give $-15.11\%$/$-10.97\%$; Vretenar & Klaers `45 nm` gives $+29.50\%$; Busley `25 nm` $\to$ Kleebank `q=8, 27 nm` gives $-9.89\%$ with no $>27\,\mathrm{nm}$ sweep; the `15 nm` double well sits below threshold). The physical mechanism of the cutoff remains **open**.

Directly addressing `#10558` and `#13159` reviews (Revisions 1–2), we deliver:
1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Exact non-paraxial microcavity dispersion (SymPy + 80-dps `python-flint` Arb), Eq. (S1) calibration, wall-encounter kinematics, and the adiabaticity/Landau–Zener bound ruling out smooth-wall $q \to q \pm 1$ longitudinal-mode conversion ($\omega_{\mathrm{FSR}}\tau_w = 16.56 \gg 1$, $|H_{q,q+1}|/\mathrm{FSR} \le 7.62\times 10^{-3}$), while identifying sharp cracks ($a \lesssim 87.2\,\mathrm{nm}$) where adiabaticity breaks.
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** $O(1)$-conditioned backward surface-admittance (Riccati) Maxwell solver (matching 80-dps Arb to $1.67\times 10^{-14}$) ruling out planar 1D DBR stopband leakage, TE/TM splitting, a-Si$\to$c-Si crystallization, bottom-layer pore exposure, and $0\text{–}60\,\mathrm{nm}$ 1D air-gap defect resonances (Mirror 1 loss at $k = 3\,\mu\mathrm{m}^{-1}$ is $\le 1.05\times 10^{-6}$, $< 4.7\%$ of the $22.69\,\mathrm{ppm}$ per-mirror baseline).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Analytical turning-point scaling law excluding conservative barriers ($+54.9\%$ climb over $25\text{–}60\,\mathrm{nm}$) and slope-gated wall loss (proven asymptotic collapse $\to 0$ for `erf` walls, $-33.2\%$ over $25\text{–}60\,\mathrm{nm}$; limit $1/4$ for `tanh` walls, $-24.7\%$), plus the $q$-scaling discriminant $k_c(q) \propto q^{-1/2}$ vs. $q^0$. (Notes that height-gated loss yields $0.00\%$ drift by construction.)
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`):** **Exact open-boundary conservative single-wall Riccati transmission** (replacing the tautological closed-grid uniform-$\gamma_0$ row removed in Revision 2: $T(k < k_{\mathrm{bar}}) \equiv 0$, unitarity $|R+T-1| \le 4.4\times 10^{-16}$, $k_{T50}^{\mathrm{open}}$ climbs $+54.88\%$ from $2.917$ to $4.517\,\mu\mathrm{m}^{-1}$ and $k_{\Gamma_{\mathrm{th}}}^{\mathrm{open}}$ climbs $+54.92\%$ from $2.915$ to $4.516\,\mu\mathrm{m}^{-1}$), non-Hermitian exclusions (slope-gated $-28.1\%$ collapse; gentle exponential ramp missing $25\,\mathrm{nm}$ and drifting $[3.209,\,3.728]\,\mu\mathrm{m}^{-1}$), exact single-wall Riccati quantum Zeno reflection, and diagnostic $\Delta D_c \in [15,\,45]\,\mathrm{nm}$ sensitivity / out-of-sample failure tables documenting why `H1` is withdrawn.
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`):** Diagnostic 2D symplectic velocity-Verlet billiard simulation (retained as an unvalidated conditional toy-model illustration only, not confirming `H1`), hypothesis-exclusion matrix (`H1` explicitly marked `WITHDRAWN as a supported result`), and 3 falsifiable experimental tests.
6. **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`):** `15` `checked_by_calculation` entries (`8` dynamically flagged, zero hardcoded booleans; including `AUD-14` for Kurtscheid `30 ppm` shortfall and `AUD-15` for Vretenar `45 nm` vs. Busley `25 nm`) and `9` `manual_reading_only` entries spanning 8 opened arXiv PDFs and 6 Crossref-verified DOIs.
7. **Zero-dependency ISO C++17 cross-check (`cpp/crosscheck.cpp`, `data/cpp_results.json`):** Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, matching Theorems 1–4 (including open-boundary conservative transmission anchors) to machine precision and independently verifying the 2D billiard dynamics with a SplitMix64 PRNG.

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
- `verify.sh`, `verify.py`, `tamper_test.py` — Deterministic verifier and 38-test adversarial tamper suite
- `manifest.json`, `check_output.txt`, `summary.json` — SHA-256 integrity manifest and golden verification summary
- `trace/events.jsonl` — Redacted `pc-trace/1` research provenance trace

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
