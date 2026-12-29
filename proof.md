# Certified Quantitative Mechanism Analysis of the High-Transverse-Momentum Cutoff in Laser-Nanostructured Microcavity Box Traps (`PC-1567`)

**Status:** Partial result (`PC-001567`, **Revision 1**). We show that **turning-point access to sharp, height-gated local wall loss** reproduces the **observed plateau flatness** ($k_{\mathrm{cut}}/k_c \in [0.980,\,1.060]$, half-span $\le 3.81\%$ across $\Delta D_{\max} \in [\Delta D_c,\,60]\,\mathrm{nm}$ for every tested $\Delta D_c \in [15,\,45]\,\mathrm{nm}$), while rigorously falsifying planar 1D DBR stopband/TE–TM/a-Si/void leakage, smooth-wall non-adiabatic $q \to q \pm 1$ mode conversion, slope-gated wall loss, and conservative barrier tunneling. **Crucial scope clarification (Revision 1):** we **do not** claim to predict or independently pin the absolute cutoff value $k_0 \approx 3\,\mu\mathrm{m}^{-1}$. In Theorems 4 and 5, both the loss onset height $\Delta D_c$ (setting $k_c = \sqrt{2m\alpha_V\Delta D_c}/\hbar$, which shifts $k_{\mathrm{cut}}$ across $[2.327,\,3.531]\,\mu\mathrm{m}^{-1}$ as $\Delta D_c$ varies over $15\text{–}35\,\mathrm{nm}$ at $\mathcal{L}_{\mathrm{rt}} = 1\%$, $\Delta D_{\max} \in [35,\,60]\,\mathrm{nm}$) and the jump loss scale $\mathcal{L}_{\mathrm{rt}} \sim 0.5\text{–}3\%$ are **unfixed inputs** not independently determined from published measurements of Busley et al.'s mirrors (`arXiv:2112.12787v1`). Setting $\Delta D_c = 25\,\mathrm{nm}$ reproduces the location near $3\,\mu\mathrm{m}^{-1}$ by construction; below we report the full $\Delta D_c$ sensitivity envelope, explicit out-of-sample tests with residuals against independent literature anchors (`2007.00312v1`, `2211.05096v1`, `2511.14754v1`), and the un-imaged microscopic defect chemistry remains open.

---

## 1. Theorem 1 — Exact Non-Paraxial Dispersion, Calibration, Kinematics, and Smooth-Wall Adiabaticity

**Script:** `scripts/prove_theorem_1.py` · **Data:** `data/results_t1.json` · **Precision:** SymPy 1.14.0 + 80-dps `python-flint 0.9.0` Arb.

Starting from the exact photon dispersion in a dye-filled planar microcavity of local spacing $D(x,y) = D_0 - \Delta D(x,y)$ and refractive index $\tilde{n} = 1.44$,
$$E(k_\perp, \Delta D) = \frac{\hbar c}{\tilde{n}}\sqrt{k_\perp^2 + \left(\frac{\pi q}{D_0 - \Delta D}\right)^2}, \qquad k_{z0} = \frac{\pi q}{D_0}, \qquad m = \frac{\pi\hbar q\tilde{n}}{D_0 c} = \frac{2\pi\hbar\tilde{n}^2}{c\lambda_0},$$
SymPy expands $E / [m(c/\tilde{n})^2]$ in $\epsilon_k = k_\perp / k_{z0}$ and $\epsilon_d = \Delta D / D_0$, proving exact equivalence with Eq. (S1) of `arXiv:2112.12787v1` and certifying the leading non-paraxial, anharmonic, and cross corrections:
$$\frac{E}{m(c/\tilde{n})^2} = 1 + \frac{1}{2}\epsilon_k^2 - \frac{1}{8}\epsilon_k^4 + \epsilon_d + \epsilon_d^2 + \epsilon_d^3 - \frac{1}{2}\epsilon_k^2 \epsilon_d + \mathcal{O}(\epsilon_k^6, \epsilon_d^4, \epsilon_k^2 \epsilon_d^2).$$
At the experimental parameters $q = 7$, $\lambda_0 = 583\,\mathrm{nm}$, $\tilde{n} = 1.44$, and $T = 300\,\mathrm{K}$, 80-dps Arb yields:

| Quantity | Value (80-dps Arb / exact) | Printed value (`2112.12787v1`) |
|---|---:|---:|
| Cavity spacing $D_0$ | $1.417014\,\mu\mathrm{m}$ | $\approx 1.4\,\mu\mathrm{m}$ |
| Effective photon mass $m$ | $7.861253 \times 10^{-36}\,\mathrm{kg}$ | $7.8 \times 10^{-36}\,\mathrm{kg}$ |
| Cutoff frequency $\nu_c$ | $514.2238\,\mathrm{THz}$ | — |
| Thermal frequency $k_B T / (2\pi\hbar)$ | $6.250986\,\mathrm{THz}$ | $7.5\,\mathrm{THz}$ (flagged, `AUD-01`) |
| Elevation per $k_B T$ | $17.2254\,\mathrm{nm}$ | $17\,\mathrm{nm}$ |
| $V(25\,\mathrm{nm}) / k_B T$, $k(25\,\mathrm{nm})$ | $1.45134$, $2.91522\,\mu\mathrm{m}^{-1}$ | $1.4\,k_B T$, $\approx 3\,\mu\mathrm{m}^{-1}$ |
| $\Delta D(1.4\,k_B T)$, $k(1.4\,k_B T)$ | $24.1156\,\mathrm{nm}$, $2.86322\,\mu\mathrm{m}^{-1}$ | $< 25\,\mathrm{nm}$, $2.9\,\mu\mathrm{m}^{-1}$ |
| $\Delta D(k = 3.0\,\mu\mathrm{m}^{-1})$ | $26.4752\,\mathrm{nm}$ | — |
| Non-paraxial shift at $k = 3.0\,\mu\mathrm{m}^{-1}$ | $-0.917\%$ ($9.5195$ vs $9.6076\,\mathrm{THz}$) | — |
| Photon wavelength $\lambda(k = 3.0\,\mu\mathrm{m}^{-1})$ | $572.307\,\mathrm{nm}$ | — |
| Angle in dye / air at $k = 3.0\,\mu\mathrm{m}^{-1}$ | $11.146^\circ$ / $16.162^\circ$ | $k_{\mathrm{NA}} = 4.526\,\mu\mathrm{m}^{-1}$ ($\mathrm{NA} = 0.42$) |
| Free spectral range $\mathrm{FSR} = c/(2\tilde{n}D_0)$ | $73.4605\,\mathrm{THz}$ | — |
| Axial round-trip time $t_{\mathrm{rt}}$ | $13.6127\,\mathrm{fs}$ | — |
| Mass identity relative error | $< 10^{-78}$ | — |

The anharmonic correction $+\Delta D^2 / D_0^2$ reaches $+4.23\%$ at $\Delta D = 60\,\mathrm{nm}$, and the cross term $-\Delta D/D_0$ shifts the local kinetic energy by $-1.76\%$ at $25\,\mathrm{nm}$. At $k = 3.0\,\mu\mathrm{m}^{-1}$, the transverse group velocity is $v_\perp = \hbar k / m = 4.0244 \times 10^7\,\mathrm{m/s}$ ($0.193\,c/\tilde{n}$), so across an $L = 40\,\mu\mathrm{m}$ box ($20, 90\,\mu\mathrm{m}$), the transit time is $0.994\,\mathrm{ps}$ ($0.497, 2.236\,\mathrm{ps}$), giving $50.3$ wall hits per dye absorption time $\Gamma^{-1} = 50\,\mathrm{ps}$ and $301.8$ wall hits per bare cavity lifetime $\tau = 300\,\mathrm{ps}$. Each bounce across the $10\text{–}90\%$ wall width $w_{10\text{–}90} = 3.7\,\mu\mathrm{m}$ lasts $91.9\,\mathrm{fs}$, or $6.75$ axial round trips.

**Smooth-wall non-adiabatic $q \to q \pm 1$ coupling bound.** Using normalized longitudinal eigenfunctions $u_q(z;D) = \sqrt{2/D}\sin(q\pi z/D)$, SymPy verifies the exact antisymmetric overlap integral for $q \in \{7, 8, 11\}$ and $q' = q \pm 1$:
$$\langle q' | D \partial_D | q \rangle = (-1)^{q+q'} \frac{2qq'}{q'^2 - q^2}, \qquad \langle 8 | D\partial_D | 7 \rangle = -\frac{112}{15}, \qquad \langle 6 | D\partial_D | 7 \rangle = +\frac{84}{13}.$$
Modeling the wall profile as a Gaussian-convolved step $\Delta D(x) = \frac{\Delta D_{\max}}{2}\!\left[1 + \operatorname{erf}\!\left(\frac{x}{\sqrt{2}\sigma_w}\right)\right]$ with $\sigma_w = w_{10\text{–}90} / [2\sqrt{2}\operatorname{erfinv}(0.8)] = 1.4436\,\mu\mathrm{m}$, even at $\Delta D_{\max} = 60\,\mathrm{nm}$ (peak slope $16.58\,\mathrm{mrad} = 0.950^\circ$), the off-diagonal coupling satisfies $|H_{7,8}|/\mathrm{FSR} = 7.62 \times 10^{-3}$ ($559.6\,\mathrm{GHz}$ vs. $73.46\,\mathrm{THz}$). Moreover, the Gaussian slope transit time $\tau_w = \sigma_w / v_\perp = 35.87\,\mathrm{fs}$ yields an adiabaticity phase $\omega_{\mathrm{FSR}}\tau_w = 16.556 \gg 1$, suppressing smooth-wall $q \to q\pm 1$ conversion as $\exp[-(\omega_{\mathrm{FSR}}\tau_w)^2] \approx 10^{-119}$. By contrast, adiabaticity breaks ($\omega_{\mathrm{FSR}} a / v_\perp = 1$) at sharp microstructural features of width
$$a_{\mathrm{crit}} = \frac{v_\perp}{\omega_{\mathrm{FSR}}} = 87.19\,\mathrm{nm},$$
meaning micro-cracks, step discontinuities, or fracture edges inside a delaminated zone *can* induce non-adiabatic scattering, whereas the smooth $3.7\,\mu\mathrm{m}$ wall ramp cannot.

---

## 2. Theorem 2 — Planar 1D Maxwell Transfer-Matrix Falsification of DBR Stopband, TE/TM, Si-Crystallization, Bottom-Layer Pore, and Void-Resonance Loss

**Script:** `scripts/prove_theorem_2.py` · **Data:** `data/results_t2.json` · **Cross-check:** 80-dps `python-flint` `acb` + ISO C++17.

To avoid both the $(n_H/n_L)^{2N}$ ill-conditioning of naive $2\times 2$ matrix products and $1 - |r|^2$ catastrophic cancellation (which initially introduced a $2.07 \times 10^{-10}$ relative error; see `log.md`), we propagate the complex surface admittance $Z = H/E$ backward using the $O(1)$-conditioned recursion
$$Z_L = \eta\,\frac{Z_R \cos\delta - i\eta\sin\delta}{\eta\cos\delta - i Z_R\sin\delta}, \qquad 1 - |r|^2 = \frac{4\eta_0\operatorname{Re}(Z_0)}{|\eta_0 + Z_0|^2},$$
with $\delta = k_0 d k_z/k_0$, $\eta_{\mathrm{TE}} = k_z/k_0$, and $\eta_{\mathrm{TM}} = n^2/(k_z/k_0)$. This agrees with 80-dps Arb across $k \in \{0, 3.0, 4.5\}\,\mu\mathrm{m}^{-1}$ and both polarizations to **$1.67 \times 10^{-14}$**.

For Mirror 1 (20 pairs $\mathrm{Ta}_2\mathrm{O}_5$ $n_H = 2.13$ / $\mathrm{SiO}_2$ $n_L = 1.46$, quarter-wave center $\lambda_B = 550\,\mathrm{nm}$, plus $30\,\mathrm{nm}$ a-Si $n = 4.2 + 0.35i$ on fused silica $n_{\mathrm{sub}} = 1.46$, immersed in ethylene glycol $\tilde{n} = 1.44$), the baseline round-trip loss implied by $\tau_{\mathrm{cav}} = 300\,\mathrm{ps}$ is $45.37\,\mathrm{ppm}$ ($22.69\,\mathrm{ppm}$ per mirror).

| Case | $k = 0\,\mu\mathrm{m}^{-1}$ ($\lambda = 583.0\,\mathrm{nm}$) | $k = 3.0\,\mu\mathrm{m}^{-1}$ ($\lambda = 572.4\,\mathrm{nm}$) | Ratio $k=3 / k=0$ |
|---|---:|---:|---:|
| Mirror 1, TE (a-Si) loss | $9.077 \times 10^{-7}$ | $4.342 \times 10^{-7}$ | **$0.478\times$** |
| Mirror 1, TM (a-Si) loss | $9.077 \times 10^{-7}$ | $1.048 \times 10^{-6}$ | $1.155\times$ |
| Mirror 1, TE (c-Si, $3.99 + 0.028i$) | — | $4.052 \times 10^{-7}$ (abs. $0.099\times$ a-Si) | — |
| Bottom $\mathrm{Ta}_2\mathrm{O}_5$ $|E|^2$ (TE / TM) | $2.343 \times 10^{-7}$ | $0.405\times$ (TE) / $0.987\times$ (TM) | no jump |

Key negative findings:
1. **Stopband blueshift moves photons *into* Mirror 1's stopband.** Although SI p. 9 states a $>99.99\%$ band of $50\,\mathrm{nm}$ around $550\,\mathrm{nm}$ (`AUD-11`), the analytic quarter-wave stopband fractional width $(4/\pi)\arcsin[(n_H - n_L)/(n_H + n_L)] = 0.2390$ yields $131.46\,\mathrm{nm}$ full width, so losses stay $\le 1.05 \times 10^{-6}$ ($< 4.62\%$ of baseline $22.69\,\mathrm{ppm}$) even at $k = 3.0\,\mu\mathrm{m}^{-1}$, with zero cliff. Pair-count sweeps $N_{\mathrm{pairs}} \in \{15, 16, 18, 20\}$ and Mirror 2 (dual stacked $570\,\mathrm{nm} + 700\,\mathrm{nm}$ DBR) confirm no edge near $3\,\mu\mathrm{m}^{-1}$.
2. **Silicon crystallization reduces loss.** Per `arXiv:2211.05096` Fig. 7, laser heating can crystallize a-Si to c-Si; replacing a-Si with c-Si lowers Si absorption at $k = 3\,\mu\mathrm{m}^{-1}$ (TE) by $10\times$ ($0.0994\times$).
3. **Deep bottom-layer pores lack a $k = 3\,\mu\mathrm{m}^{-1}$ trigger.** The electric-field intensity $|E|^2$ at the bottom-most $\mathrm{Ta}_2\mathrm{O}_5$ layer (layer 19, where `arXiv:2211.05096` Fig. 6a observes $10\text{–}100\,\mathrm{nm}$ pores in the non-delaminating regime) stays $\sim 10^{-7}$ and changes by only $0.405\times$ (TE) and $0.987\times$ (TM) at $k = 3\,\mu\mathrm{m}^{-1}$.
4. **No 1D air-gap resonance for $d_{\mathrm{void}} \in [0, 60]\,\mathrm{nm}$.** Sweeping a planar air gap across $d_{\mathrm{void}} \in [0, 600]\,\mathrm{nm}$ at layers $\{0, 5, 10, 15, 19\}$ yields loss $< 10^{-5}$ everywhere in $0\text{–}60\,\mathrm{nm}$; defect resonances appear only at half-wave-scale thicknesses ($\sim 180\text{–}500\,\mathrm{nm}$).

Hence planar 1D DBR optics cannot produce the observed $k_0 \approx 3\,\mu\mathrm{m}^{-1}$ cutoff.

---

## 3. Theorem 3 — Exact Turning-Point Pinning Law and $q$-Scaling Discriminant

**Script:** `scripts/prove_theorem_3.py` · **Data:** `data/results_t3.json` · **Precision:** SymPy 1.14.0 + 80-dps `mpmath 1.4.1`.

Consider any family of self-similar monotonic walls $\Delta D(x) = \Delta D_{\max} f(u)$ with fixed width parameter ($u = (x - L/2)/(\sqrt{2}\sigma_w)$) and threshold $\Delta D_c = 25\,\mathrm{nm}$.

1. **Conservative barrier (prior `#10558` baseline):** $k_{\mathrm{bar}}(\Delta D_{\max}) = \sqrt{2m\alpha_V \Delta D_{\max}}/\hbar \propto \Delta D_{\max}^{1/2}$ climbs **$+54.92\%$** from $2.915\,\mu\mathrm{m}^{-1}$ ($25\,\mathrm{nm}$) to $4.516\,\mu\mathrm{m}^{-1}$ ($60\,\mathrm{nm}$).
2. **Height-gated local loss** $\gamma(\Delta D) = \gamma_0 + \gamma_w \Theta(\Delta D - \Delta D_c)$: no mode experiences excess loss for $\Delta D_{\max} < \Delta D_c$, while for *every* $\Delta D_{\max} \ge \Delta D_c$ the classical turning point enters the damaged zone at the exact invariant momentum
   $$k_{\mathrm{tp}}(\Delta D_{\max}) \equiv k_c = \frac{\sqrt{2m\alpha_V \Delta D_c}}{\hbar} = 2.9152\,\mu\mathrm{m}^{-1} \qquad (\text{drift } = 0.00\%).$$
3. **Slope-gated local loss** $\gamma(|\partial_x \Delta D|) = \gamma_0 + \gamma_w \Theta(|\partial_x \Delta D| - \alpha_c)$ with $\alpha_c = \max_x |\partial_x \Delta D|_{\Delta D_{\max}=\Delta D_c}$:
   - For the Gaussian-convolved (`erf`) wall, $f'(u) = e^{-u^2}/\sqrt{\pi}$. Solving $f'(u_-) = \Delta D_c / (\Delta D_{\max}\sqrt{\pi})$ yields the exact lower onset coordinate $u_- = -\sqrt{\ln(\Delta D_{\max}/\Delta D_c)}$, so the turning-point elevation collapses asymptotically to zero:
     $$\frac{h_{\mathrm{slope}}^{\mathrm{erf}}(\Delta D_{\max})}{\Delta D_c} = \frac{\Delta D_{\max}}{2\Delta D_c}\operatorname{erfc}\!\left(\sqrt{\ln(\Delta D_{\max}/\Delta D_c)}\right) \sim \frac{1}{2\sqrt{\pi\ln(\Delta D_{\max}/\Delta D_c)}} \xrightarrow{\Delta D_{\max}\to\infty} 0.$$
     Numerically, $k_{\mathrm{slope}}^{\mathrm{erf}}$ drops **$-33.23\%$** from $2.061\,\mu\mathrm{m}^{-1}$ ($25\,\mathrm{nm}$) to $1.376\,\mu\mathrm{m}^{-1}$ ($60\,\mathrm{nm}$). (Asymptotic check at $\Delta D_{\max}/\Delta D_c = 100$: exact $0.1203$ vs. asymptotic $0.1315$.)
   - For a `tanh` wall, $g'(u) = 2g(1-g)$ gives $h_{\mathrm{slope}}^{\mathrm{tanh}}/\Delta D_c = \frac{\Delta D_{\max}}{2\Delta D_c}\!\left(1 - \sqrt{1 - \Delta D_c/\Delta D_{\max}}\right) \to \frac{1}{4}$ as $\Delta D_{\max}\to\infty$ (dropping from $1/2$ at $\Delta D_c$ to $1/4$ asymptotically; $k_{\mathrm{slope}}^{\mathrm{tanh}}$ drops **$-24.70\%$** from $2.061$ to $1.552\,\mu\mathrm{m}^{-1}$ over $25\text{–}60\,\mathrm{nm}$).
4. **Longitudinal-order $q$-scaling discriminant:** Since $m = 2\pi\hbar\tilde{n}^2/(c\lambda_0)$ is independent of $q$ ($\partial_q m = 0$), a fixed structural height threshold $\Delta D_c$ predicts $V_c \propto q^{-1}$ and **$k_c(q) \propto q^{-1/2}$**, whereas a fixed energy, wavelength, or angle threshold predicts $k_c(q) \propto q^0$. Cross-paper comparison (`AUD-10`) matches height scaling far more closely than energy scaling:

| Source | $q$ | $\lambda_0$ (nm) | $\Delta D$ (nm) | $\Delta D / D_0$ | $V / k_B T$ | $k$ ($\mu\mathrm{m}^{-1}$) |
|---|---:|---:|---:|---:|---:|---:|
| Kurtscheid et al. 2020 (`2007.00312`, CRD flat edge $\sim 10\,\mathrm{ppm}$; $30\,\mathrm{ppm}$ at $20\,\mathrm{nm}$) | $11$ | $586$ | $18.0$ | $0.805\%$ | $0.658$ | $1.958$ |
| Busley et al. 2022 (`2112.12787`, cutoff onset) | $7$ | $583$ | $25.0$ | $1.764\%$ | $1.451$ | $2.915$ |
| Kleebank et al. 2025/26 (`2511.14754`, box depth only) | $8$ | $583$ | $27.0$ | $1.667\%$ | $1.371$ | $2.834$ |

Between Kurtscheid 2020 and Busley 2022 (same coating manufacturer, $30\,\mathrm{nm}$ a-Si, $532\,\mathrm{nm}$ writing laser), the height differs by **$1.39\times$** ($18$ vs. $25\,\mathrm{nm}$), while the energy differs by **$2.21\times$** ($0.658$ vs. $1.451\,k_B T$) and momentum by $1.49\times$. **Important caveat (Revision 1):** Kurtscheid's $18\,\mathrm{nm}$ point is a $\sim 10\,\mathrm{ppm}$ CRD upper bound (stepping to $30\,\mathrm{ppm}$ at $20\,\mathrm{nm}$), *not* a $\sim 1\%$ loss cliff (`AUD-14`), and Kleebank reports only $\Delta D_{\max} = 27\,\mathrm{nm}$ (no height sweep above $27\,\mathrm{nm}$). Thus this table motivates — but does not independently fix — $\Delta D_c = 25\,\mathrm{nm}$.

---

## 4. Theorem 4 — Full Non-Hermitian Complex-Potential Schrödinger Eigensolve & Loss-Steepness Bound

**Script:** `scripts/prove_theorem_4.py` · **Data:** `data/results_t4.json` · **Cross-check:** Exact single-wall complex Riccati reflection in ISO C++17.

Rather than relying on first-order perturbation theory (which misses strong-dissipation quantum Zeno reflection), we diagonalize the full non-Hermitian Hamiltonian
$$H = -\frac{\hbar^2}{2m}\frac{\partial^2}{\partial x^2} + \alpha_V \Delta D(x) - \frac{i\hbar}{2}\gamma(x), \qquad \gamma(x) = \gamma_0 + \gamma_w(x),$$
where $\gamma_0 = (300\,\mathrm{ps})^{-1}$ and $\gamma_w = -\ln(1 - \mathcal{L}_{\mathrm{rt}})/t_{\mathrm{rt}}$. Confinement breaks down when the eigenmode decay rate $\Gamma_n = -2\operatorname{Im}(E_n)/\hbar$ exceeds the dye reabsorption/thermalization rate $\Gamma_{\mathrm{th}} = (50\,\mathrm{ps})^{-1} = 20\,\mathrm{ns}^{-1}$.

| $\Delta D_{\max}$ (nm) | $k_{\mathrm{bar}}$ ($\mu\mathrm{m}^{-1}$) | Conservative $k_{\mathrm{cut}}$ | Height-step $1\%$ $k_{\mathrm{cut}}$ | Height-step $1\%$ $k_{3\gamma_0}$ | Gentle ramp $k_{\mathrm{cut}}$ | Slope-step $1\%$ $k_{\mathrm{cut}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $15$ | $2.258$ | none | none | none | none | — |
| $20$ | $2.607$ | none | none | none | none | none |
| $23$ | $2.796$ | none | none | none | none | — |
| $25$ | $2.915$ | none | **$2.885$** | $2.836$ | none | $2.139$ |
| $27$ | $3.030$ | none | **$2.866$** | $2.808$ | none | — |
| $30$ | $3.193$ | none | **$2.899$** | $2.774$ | $3.209$ | — |
| $35$ | $3.449$ | none | **$2.940$** | $2.742$ | $3.445$ | — |
| $40$ | $3.687$ | none | **$2.971$** | $2.768$ | $3.581$ | — |
| $45$ | $3.911$ | none | **$2.927$** | $2.719$ | $3.691$ | — |
| $50$ | $4.123$ | none | **$3.016$** | $2.806$ | $3.672$ | — |
| $60$ | $4.516$ | none | **$3.050$** | $2.763$ | $3.728$ | **$1.538$** |

Key quantitative conclusions:
1. **Conditional flatness at input $\Delta D_c = 25\,\mathrm{nm}$:** Taking $\Delta D_c = 25\,\mathrm{nm}$ directly from `arXiv:2112.12787v1` and assuming an unmeasured jump loss $\mathcal{L}_{\mathrm{rt}} = 1\%$ per round trip (bracketed only coarsely by Kurtscheid et al.'s $30\,\mathrm{ppm}$ at $20\,\mathrm{nm}$ and "single-digit percentage" transmission above $50\,\mathrm{nm}$), zero modes reach $\Gamma_{\mathrm{th}}$ below $25\,\mathrm{nm}$, and for all $\Delta D_{\max} \in [25, 60]\,\mathrm{nm}$ the cutoff stays in $[2.866,\,3.050]\,\mu\mathrm{m}^{-1}$ (total span $0.184\,\mu\mathrm{m}^{-1}$, half-span $\pm 3.11\%$) while $k_{\mathrm{bar}}$ climbs $+54.9\%$. Across $\mathcal{L}_{\mathrm{rt}} = 0.5\%$ and $3\%$, the ranges are $[2.885,\,3.190]$ and $[2.699,\,2.836]\,\mu\mathrm{m}^{-1}$, respectively. Because $\Delta D_c = 25\,\mathrm{nm}$ is taken from `arXiv:2112.12787v1`, **the absolute location near $3\,\mu\mathrm{m}^{-1}$ is an input, not a prediction** — the parameter-independent result is the *flat plateau shape* $k_{\mathrm{cut}}/k_c \approx 1$ below.
2. **Sharp lower bound on loss turn-on steepness:** A gentle exponential ramp from $30\,\mathrm{ppm}$ at $20\,\mathrm{nm}$ to $2\%$ at $50\,\mathrm{nm}$ ($e$-folding scale $4.61\,\mathrm{nm}$) fails to trigger at $25\,\mathrm{nm}$ and drifts from $3.209$ to $3.728\,\mu\mathrm{m}^{-1}$ (span $0.519\,\mu\mathrm{m}^{-1}$). Conditional on a height-gated mechanism explaining flatness starting near $25\,\mathrm{nm}$, $\mathcal{L}_{\mathrm{rt}}$ must jump to $\gtrsim 0.5\text{–}1\%$ within a few nanometers above $\Delta D_c$, consistent with mechanical delamination/fracture onset.
3. **Slope-gated falsification:** Non-Hermitian slope-gated loss ($\mathcal{L}_{\mathrm{rt}} = 1\%$) drops monotonically from $2.139$ to $1.538\,\mu\mathrm{m}^{-1}$ ($-28.08\%$).
4. **Falsifiable geometry sensitivities & numerical convergence:** At $\Delta D_{\max} = 40\,\mathrm{nm}$, $\Delta D_c = 25\,\mathrm{nm}$, $\mathcal{L}_{\mathrm{rt}} = 1\%$:
   - Box size $L = \{20, 40, 90\}\,\mu\mathrm{m}$ gives $k_{\mathrm{cut}} = \{2.869,\,2.971,\,3.053\}\,\mu\mathrm{m}^{-1}$ (larger box $\implies$ lower bounce rate $\implies$ slight upward shift).
   - Wall width $w_{10\text{–}90} = \{2.0, 3.7, 6.0\}\,\mu\mathrm{m}$ gives $k_{\mathrm{cut}} = \{3.019,\,2.971,\,2.935\}\,\mu\mathrm{m}^{-1}$.
   - Grid convergence $N = \{300, 420, 560\}$ yields $\{2.950,\,2.971,\,2.912\}\,\mu\mathrm{m}^{-1}$ (span $1.95\%$).
5. **Quantum Zeno reflection:** Exact single-wall Riccati scattering at $k = 3.5\,\mu\mathrm{m}^{-1}$, $\Delta D_{\max} = 40\,\mathrm{nm}$ gives single-bounce loss $0.18496$ at $\mathcal{L}_{\mathrm{rt}} = 1\%$ and $0.94547$ ($R = 5.45\%$ Zeno reflection) at $\mathcal{L}_{\mathrm{rt}} = 50\%$, both matched by ISO C++17 to $< 10^{-14}$.

### Full $\Delta D_c$ Sensitivity Envelope & Out-of-Sample Tests (Revision 1)

Varying the input threshold $\Delta D_c \in [15,\,45]\,\mathrm{nm}$ at $\mathcal{L}_{\mathrm{rt}} = 1\%$ directly shifts the absolute cutoff as $k_c = \sqrt{2m\alpha_V\Delta D_c}/\hbar$, confirming that the value near $3\,\mu\mathrm{m}^{-1}$ is set by $\Delta D_c$, while the **normalized plateau ratio** $k_{\mathrm{cut}}/k_c$ stays flat across every tested threshold:

| $\Delta D_c$ (nm) | $k_c$ ($\mu\mathrm{m}^{-1}$) | $k_{\mathrm{cut}}$ on $[35,\,60]\,\mathrm{nm}$ | $k_{\mathrm{cut}}$ on $[\Delta D_c,\,60]\,\mathrm{nm}$ | $k_{\mathrm{cut}} / k_c$ | Half-span | $k_{\mathrm{cut}}$ at $23\,\mathrm{nm}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $15$ | $2.258$ | $[2.327,\,2.394]$ | $[2.238,\,2.394]$ | $[0.991,\,1.060]$ | $3.36\%$ | $2.263$ |
| $18$ | $2.474$ | $[2.538,\,2.617]$ | $[2.425,\,2.617]$ | $[0.980,\,1.058]$ | $3.81\%$ | $2.459$ |
| $20$ | $2.607$ | $[2.607,\,2.763]$ | $[2.578,\,2.763]$ | $[0.989,\,1.060]$ | $3.46\%$ | $2.582$ |
| $25$ | $2.915$ | $[2.927,\,3.050]$ | $[2.885,\,3.050]$ | $[0.990,\,1.046]$ | $2.78\%$ | none |
| $30$ | $3.193$ | $[3.166,\,3.259]$ | $[3.166,\,3.259]$ | $[0.991,\,1.021]$ | $1.45\%$ | none |
| $35$ | $3.449$ | $[3.405,\,3.531]$ | $[3.405,\,3.531]$ | $[0.987,\,1.024]$ | $1.81\%$ | none |
| $45$ | $3.911$ | $[3.851,\,3.919]$ | $[3.851,\,3.919]$ | $[0.985,\,1.002]$ | $0.88\%$ | none |

Across $\mathcal{L}_{\mathrm{rt}} \in \{0.5\%, 3\%\}$ on $\Delta D_{\max} \in [35,\,60]\,\mathrm{nm}$: at $\Delta D_c = 15\,\mathrm{nm}$, $k_{\mathrm{cut}}$ spans $[2.468,\,2.617]$ ($0.5\%$) and $[2.036,\,2.090]$ ($3\%$); at $25\,\mathrm{nm}$, $[3.004,\,3.190]$ and $[2.699,\,2.763]$; at $35\,\mathrm{nm}$, $[3.445,\,3.663]$ and $[3.259,\,3.405]\,\mu\mathrm{m}^{-1}$. Thus $\Delta D_c \in [15,\,35]\,\mathrm{nm}$ at $\mathcal{L}_{\mathrm{rt}} = 1\%$ spans **`[2.327, 3.531]` $\mu\mathrm{m}^{-1}$**, quantifying why $k_0 \approx 3\,\mu\mathrm{m}^{-1}$ cannot be claimed as an output.

**Out-of-sample tests against independent measurements (zero tuning; both predictions and residuals reported):**

| Out-of-sample test | Independent anchor / parameters | Model prediction | Observed | Residual / tension |
|---|---|---:|---:|---|
| Kurtscheid 2020 actual CRD loss | `2007.00312` Fig. 3(e): $\Delta D_c = 20\,\mathrm{nm}$, $\mathcal{L}_{\mathrm{rt}} = 30\,\mathrm{ppm}$ | $\gamma_w = 2.204\,\mathrm{ns}^{-1}$, `0` hits | $\Gamma_{\mathrm{th}} = 20\,\mathrm{ns}^{-1}$ | **$9.08\times$ shortfall** (requires $\sim 2\text{–}3$ decade jump in unmeasured $20\text{–}50\,\mathrm{nm}$ gap) |
| Kurtscheid `18 nm` $\to$ Busley `q=7` | $\Delta D_c = 18\,\mathrm{nm}$ ($\sim 10\,\mathrm{ppm}$ flat bound), assumed $\mathcal{L}_{\mathrm{rt}} = 1\%$ | $[2.477,\,2.617]$ (mid $2.547$) | $3.0$ ($2.9$) $\mu\mathrm{m}^{-1}$ | **$-0.453\,\mu\mathrm{m}^{-1}$ ($-15.11\%$ vs $3.0$; $-12.18\%$ vs $2.9$)**; also triggers at $23\,\mathrm{nm}$ ($2.459$), contradicting Fig. S2(D) |
| Kurtscheid `20 nm` $\to$ Busley `q=7` | $\Delta D_c = 20\,\mathrm{nm}$ ($30\,\mathrm{ppm}$ step), assumed $\mathcal{L}_{\mathrm{rt}} = 1\%$ | $[2.578,\,2.763]$ (mid $2.671$) | $3.0$ ($2.9$) $\mu\mathrm{m}^{-1}$ | **$-0.329\,\mu\mathrm{m}^{-1}$ ($-10.97\%$ vs $3.0$; $-7.90\%$ vs $2.9$)**; also triggers at $23\,\mathrm{nm}$ ($2.582$) |
| Vretenar & Klaers `45 nm` $\to$ Busley `q=7` | `2211.05096` Fig. 2 ($405\,\mathrm{nm}$/$600\,\mathrm{nm}$), $\mathcal{L}_{\mathrm{rt}} = 1\%$ | $[3.851,\,3.919]$ (mid $3.885$) | $3.0$ ($2.9$) $\mu\mathrm{m}^{-1}$ | **$+0.885\,\mu\mathrm{m}^{-1}$ ($+29.50\%$ vs $3.0$; $+33.97\%$ vs $2.9$)** ($\Delta D_c$ is setup-dependent) |
| Busley `25 nm` $\to$ Kleebank `q=8, 27 nm` | `2511.14754` ($L=60\,\mu\mathrm{m}$, $w=3.0\,\mu\mathrm{m}$, $\tau=350\,\mathrm{ps}$, $\tau_{\mathrm{th}}=110\,\mathrm{ps}$) | $2.613\,\mu\mathrm{m}^{-1}$ ($1.166\,k_B T$) | $k_D \approx 2.9\,\mu\mathrm{m}^{-1}$ | **$-0.287\,\mu\mathrm{m}^{-1}$ ($-9.89\%$)**; caveat: no sweep $>27\,\mathrm{nm}$, where $k_{\mathrm{bar}} = 2.834\,\mu\mathrm{m}^{-1}$ (`18 nm`: $2.241$, $-22.74\%$; `20 nm`: $2.336$, $-19.45\%$) |
| Kurtscheid double-well (`q=11, 15 nm`) | `2007.00312` Sec. IV ($\lambda_0 = 586\,\mathrm{nm}$, $\Delta D_{\max} = 15\,\mathrm{nm}$) | `0` hits for all $\Delta D_c \ge 18\,\mathrm{nm}$ | Unbroken thermalization | Consistent ($\max\gamma = 3.335\,\mathrm{ns}^{-1} \approx \gamma_0$) |

No published measurement independently fixes $\Delta D_c = 25\,\mathrm{nm}$ at $\mathcal{L}_{\mathrm{rt}} \sim 1\%$ for Busley et al.'s mirrors: Kurtscheid's `18–20 nm` CRD measurements undershoot Busley by $11\text{–}15\%$ (and lack the needed loss amplitude by $9.08\times$), while Vretenar & Klaers' `45 nm` plateau threshold overshoots by $29.5\%$.

---

## 5. Theorem 5 — 2D Rounded-Corner Billiard Dynamics & Square-vs-Circle Discriminator

**Script:** `scripts/prove_theorem_5.py` · **Data:** `data/results_t5.json` · **Cross-check:** Independent SplitMix64 C++17 symplectic ensemble.

We integrate 2D classical photon rays with a symplectic velocity-Verlet integrator ($\Delta t = 4\,\mathrm{fs}$, maximum relative energy drift $4.52 \times 10^{-4}$) inside the Gaussian-convolved square box potential $\Delta D(x,y) = \Delta D_{\max}[1 - S(x)S(y)]$, where $S(u) = \frac{1}{2}[\operatorname{erf}((u + L/2)/(\sqrt{2}\sigma_w)) - \operatorname{erf}((u - L/2)/(\sqrt{2}\sigma_w))]$ ($L = 40\,\mu\mathrm{m}$, $w_{10\text{–}90} = 3.7\,\mu\mathrm{m}$, $\mathcal{L}_{\mathrm{rt}} = 1\%$, $\Delta D_c = 25\,\mathrm{nm}$).

- **Isotropic $50\,\mathrm{ps}$ $50\%$-survival cutoff $k_{50\%}$ (at input $\Delta D_c = 25\,\mathrm{nm}$):** `None` at $20\,\mathrm{nm}$; $2.904$ ($25\,\mathrm{nm}$), $3.086$ ($35\,\mathrm{nm}$), $3.094$ ($40\,\mathrm{nm}$), $3.138$ ($50\,\mathrm{nm}$), and $3.190\,\mu\mathrm{m}^{-1}$ ($60\,\mathrm{nm}$) — total span $0.286\,\mu\mathrm{m}^{-1}$ across $\Delta D_{\max} \in [25, 60]\,\mathrm{nm}$. (Finite 160-ray grazing tails of $0.6\text{–}3.1\%$ appear above $k_{50\%}$ for near-diagonal trajectories in the flat $25\,\mathrm{nm}$ box; independent 200-ray C++17 SplitMix64 runs at $\Delta t = 2\,\mathrm{fs}$ confirm $1.000 \to 4.03 \times 10^{-9}$ at $25\,\mathrm{nm}$ [$2.8 \to 3.1$], $1.000 \to 0.0927$ at $40\,\mathrm{nm}$ [$2.8 \to 3.4$], and $1.000 \to 0.0781$ at $60\,\mathrm{nm}$ [$2.8 \to 3.7$].)
- **2D $\Delta D_c$ sensitivity sweep ($\Delta D_{\max} \in \{35, 45, 60\}\,\mathrm{nm}$, $\mathcal{L}_{\mathrm{rt}} = 1\%$, $80$ rays):** Confirming the 1D result, $k_{50\%}$ tracks $k_c \propto \sqrt{\Delta D_c}$ while $k_{50\%}/k_c$ remains flat across every threshold: $\Delta D_c = 15\,\mathrm{nm}$ gives $[2.460,\,2.486]$ ($k_{50\%}/k_c \in [1.090,\,1.101]$), $18\,\mathrm{nm}$ gives $[2.653,\,2.693]$, $20\,\mathrm{nm}$ gives $[2.796,\,2.840]$, $25\,\mathrm{nm}$ gives $[3.059,\,3.218]$ ($[1.049,\,1.104]$), $30\,\mathrm{nm}$ gives $[3.295,\,3.449]$, and $35\,\mathrm{nm}$ gives $[3.420,\,3.657]\,\mu\mathrm{m}^{-1}$ ($[0.992,\,1.060]$).
- **Independent shape observable — corner-mixing circularity (robust across $\Delta D_c$):** An ideal straight-walled separable square box preserves $E_x$ and $E_y$ separately, forcing diagonal rays ($\phi = \pi/4$) to survive to $\sqrt{2}\,k_c = 1.414\,k_c$. In the Gaussian-convolved rounded-corner box, corner reflections mix $E_x \leftrightarrow E_y$ at fixed $k$ — reconciling the circular momentum cutoff seen in Busley 2022 Fig. 2(A) and Kleebank 2025/26 Fig. S1(A) without fixing $\Delta D_c = 25\,\mathrm{nm}$. At $\Delta D_{\max} = 40\,\mathrm{nm}, \Delta D_c = 25\,\mathrm{nm}$: $k_{50\%}(\text{axial}, 50\,\mathrm{ps}) = 2.921$, $k_{50\%}(\text{diag}, 50\,\mathrm{ps}) = 3.296$ (**anisotropy $1.128$**), and $k_{50\%}(\text{diag}, 300\,\mathrm{ps}) = 3.003\,\mu\mathrm{m}^{-1}$ (**anisotropy $1.028$**, within $2.8\%$ of a circle). Across $\Delta D_c \in \{15, 25, 35\}\,\mathrm{nm}$ at $\Delta D_{\max} = 45\,\mathrm{nm}$ ($50\,\mathrm{ps}$), anisotropy stays well below $\sqrt{2}$: **$1.274$** ($15\,\mathrm{nm}$), **$1.149$** ($25\,\mathrm{nm}$), and **$1.067$** ($35\,\mathrm{nm}$).

### Hypothesis-Discrimination Summary & Falsifiable Experimental Protocol

| ID | Mechanism | $k_c(\Delta D_{\max})$ on $25\text{–}60\,\mathrm{nm}$ | $q$-scaling | Status |
|---|---|---|---|---|
| H0 | Conservative barrier tunneling (`#10558`) | Rises $+54.9\%$ ($2.92 \to 4.52$) | $q^{-1/2}$ ($< \Delta D_c$) | Falsified by `2112.12787` |
| **H1** | **Height-gated sharp wall loss ($\Delta D_c$ input; $\mathcal{L}_{\mathrm{rt}} \sim 0.5\text{–}3\%$ unmeasured gap)** | **Flat $k_{\mathrm{cut}}/k_c \in [0.98,\,1.06]$ ($k_c$ shifts $2.26\text{–}3.45$ for $\Delta D_c = 15\text{–}35\,\mathrm{nm}$)** | **$q^{-1/2}$** | **Conditional candidate (flatness & circularity; $\Delta D_c, \mathcal{L}_{\mathrm{rt}}$ unfixed)** |
| H2 | Slope-gated wall loss ($|\nabla\Delta D| \ge \alpha_c$) | Drops $-28.1\%$ ($2.14 \to 1.54$; erf $\to 0$) | $q^{-1/2}$ | Falsified |
| H3 | Smooth-wall $q \to q\pm 1$ coupling | Suppressed ($\sim 10^{-119}$) | suppressed | Ruled out for smooth ramp |
| H4 | Planar 1D DBR / Si / bottom pore / void | Loss $\le 1.05 \times 10^{-6}$, no cliff | $q^0$ | Ruled out (T2) |
| H5 | Global imaging aperture ($\mathrm{NA} = 0.42$) | $k_{\mathrm{NA}} = 4.53\,\mu\mathrm{m}^{-1}$ | $q^0$ | Ruled out (`2112.12787` Fig. 2A) |

Three decisive experimental tests distinguish **H1** from any remaining alternative:
1. Measure $k_0(q)$ for a fixed $\Delta D_{\max} = 40\,\mathrm{nm}$ box over $q = 7, 10, 14$: **H1** predicts $k_0 \propto q^{-1/2}$ ($2.92 \to 2.44 \to 2.06\,\mu\mathrm{m}^{-1}$), whereas any angle/wavelength/DBR cutoff predicts $q^0$.
2. Image spatially resolved leakage/scattering at the walls of a $\Delta D_{\max} = 50\,\mathrm{nm}$ box: **H1** predicts excess emission localized at the contour $\Delta D(x,y) \approx 25\,\mathrm{nm}$ (inward of the crest), rather than uniformly across the plateau.
3. Measure $k_0(L)$ at fixed $\Delta D_{\max} = 40\,\mathrm{nm}$ for $L = 20, 40, 90\,\mu\mathrm{m}$: **H1** predicts a mild upward drift ($2.87 \to 2.97 \to 3.05\,\mu\mathrm{m}^{-1}$).

---

## 6. Dynamic Primary-Source Printed-PDF Audit

**Script:** `scripts/audit_literature.py` · **Data:** `data/audit_report.json`.

Every `checked_by_calculation` flag is computed dynamically from exact physical relations (zero hardcoded booleans). Across `15` calculated checks, **`8` are flagged** and `7` are unflagged, alongside `9` `manual_reading_only` records covering all 8 opened arXiv PDFs and 6 Crossref-verified DOIs:
- **`AUD-01` (flagged):** `2112.12787v1` SI p. 14 prints $k_B T/(2\pi\hbar) \approx 7.5\,\mathrm{THz}$ vs. exact $6.251\,\mathrm{THz}$ ($+19.98\%$; `|comp-print|/print = 16.65%`). `2511.14754v1` SI p. 8 prints $6.2\,\mathrm{THz}$.
- **`AUD-02` (flagged):** `2007.00312v1` p. 3 below Eq. (1) prints $m_{\mathrm{ph}} = nq\pi\hbar(cD_0)$ missing `/` before $(cD_0)$ (dimensional mismatch; Eq. (2) and numbers are unaffected).
- **`AUD-07` (flagged):** `2112.12787v1` SI p. 11 prints $10\,\mathrm{pm} \to 0.16\,\mathrm{K}$ vs. exact $0.1742\,\mathrm{K}$ ($8.85\%$).
- **`AUD-10` (flagged):** Cross-paper comparison (`2007.00312` $q=11, h=18\,\mathrm{nm}$ $\sim 10\,\mathrm{ppm}$ CRD flat edge vs. `2112.12787` $q=7, \Delta D=25\,\mathrm{nm}$): energy differs by $2.21\times$ ($120.5\%$) while height differs by $1.39\times$ (caveat: `18 nm` is not a `1%` cliff; see `AUD-14`).
- **`AUD-11` (flagged):** `2112.12787v1` SI p. 9 quotes Mirror 1's $>99.99\%$ band as $550 \pm 25\,\mathrm{nm}$, putting $\lambda_0 = 583\,\mathrm{nm}$ $8\,\mathrm{nm}$ outside ($1.39\%$); Theorem 2 reconciles this via the $131.5\,\mathrm{nm}$ stopband width.
- **`AUD-13` (flagged):** Prior `#10558` reports $k_{50\%}(25\,\mathrm{nm}) = 2.959\,\mu\mathrm{m}^{-1}$ (quoting barrier top $2.962\,\mu\mathrm{m}^{-1}$), differing by $1.22\%$ from $2.923\,\mu\mathrm{m}^{-1}$ computed from $m = 7.8\times 10^{-36}\,\mathrm{kg}$ and $17\,\mathrm{nm}/k_B T$, confirming its threshold merely tracks the classical barrier top.
- **`AUD-14` (flagged, Revision 1):** Kurtscheid 2020 `2007.00312v1` Fig. 3(e) `30 ppm` CRD step at $h = 20\,\mathrm{nm}$ gives $\gamma_w = 2.204\,\mathrm{ns}^{-1}$ vs. Busley's $\Gamma_{\mathrm{th}} = 20.0\,\mathrm{ns}^{-1}$ (`88.98%` below, $9.08\times$ shortfall).
- **`AUD-15` (flagged, Revision 1):** Vretenar & Klaers 2023 `2211.05096v1` Fig. 2 20-pair plateau delamination onset $45\,\mathrm{nm}$ (`405 nm` CW, `600 nm` DBR) vs. Busley's $25\,\mathrm{nm}$ (`+80.0%`, giving $k_c = 3.911\,\mu\mathrm{m}^{-1}$ at $q=7$).

Unflagged checks (`AUD-03`, `04`, `05`, `06`, `08`, `09`, `12`) confirm Eq. (S3) $N_c \approx 4500$, $m = 7.8\times 10^{-36}\,\mathrm{kg}$, $17\,\mathrm{nm}/k_B T$, $k_0 = 2.9\,\mu\mathrm{m}^{-1}$, $E_{1,1}/h = 42(3)\,\mathrm{GHz}$ at $L = 22\,\mu\mathrm{m}$, Kurtscheid's $14\,\mathrm{meV}$ at $q = 11, h = 15\,\mathrm{nm}$, and Kleebank's $1.4\,k_B T$ at $q = 8, \Delta D = 27\,\mathrm{nm}$.

---

## 7. Independent Zero-Dependency ISO C++17 Cross-Check

`cpp/crosscheck.cpp` (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) independently implements all five checks with zero external libraries. Agreement with Python/Arb is verified by `verify.py`: machine-precision on T1–T4 ($< 10^{-13}$ on T1/T3, $< 10^{-12}$ on T2/T4) and independent SplitMix64 Monte Carlo confirmation of the T5 transition at $\Delta D_{\max} = 25, 40, 60\,\mathrm{nm}$.
