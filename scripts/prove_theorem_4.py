#!/usr/bin/env python3
"""Theorem 4: Open-boundary conservative barrier transmission, full non-Hermitian
complex-potential 1D Schrodinger eigensolve for exclusions (slope-gated, gentle ramp)
and diagnostic sensitivity/out-of-sample tests of the withdrawn height-gated-loss
hypothesis (H1), plus exact single-wall complex Riccati scattering (quantum Zeno
reflection) for PC-1567.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eig
from scipy.special import erf, erfinv

H_PLANCK = 6.62607015e-34
HBAR = H_PLANCK / (2.0 * math.pi)
C0 = 299792458.0
K_B = 1.380649e-23
T_TEMP = 300.0
LAM0 = 583.0e-9
N_DYE = 1.44
Q_MODE = 7
D0 = Q_MODE * LAM0 / (2.0 * N_DYE)
M_PH = math.pi * HBAR * Q_MODE * N_DYE / (D0 * C0)
ALPHA_V = M_PH * (C0 / N_DYE) ** 2 / D0
T_RT = 2.0 * N_DYE * D0 / C0
GAMMA0 = 1.0 / 300.0e-12
GAMMA_TH = 1.0 / 50.0e-12
ERFINV_08 = float(erfinv(0.8))


def sigma_from_w1090(w_um: float) -> float:
    return (w_um * 1.0e-6) / (2.0 * math.sqrt(2.0) * ERFINV_08)


def h_profile(x: np.ndarray, L: float, dD_max_nm: float, sigma: float) -> np.ndarray:
    dD = dD_max_nm * 1.0e-9
    return 0.5 * dD * (2.0 + erf((x - 0.5 * L) / (math.sqrt(2.0) * sigma)) + erf((-x - 0.5 * L) / (math.sqrt(2.0) * sigma)))


def slope_profile_abs(x: np.ndarray, L: float, dD_max_nm: float, sigma: float) -> np.ndarray:
    dD = dD_max_nm * 1.0e-9
    g1 = np.exp(-((x - 0.5 * L) ** 2) / (2.0 * sigma * sigma)) / (math.sqrt(2.0 * math.pi) * sigma)
    g2 = np.exp(-((-x - 0.5 * L) ** 2) / (2.0 * sigma * sigma)) / (math.sqrt(2.0 * math.pi) * sigma)
    return dD * np.abs(g1 - g2)


def solve_nonherm(
    dD_max_nm: float,
    mode: str,
    L_rt: float = 0.01,
    dD_c_nm: float = 25.0,
    L_um: float = 40.0,
    w1090_um: float = 3.7,
    N: int = 420,
    pad_um: float = 12.0,
    smooth_nm: float = 0.5,
    q_mode: int = Q_MODE,
    lam0_nm: float = 583.0,
    gamma0_s: float = GAMMA0,
    gamma_th_s: float = GAMMA_TH,
) -> dict[str, object]:
    """Solve full non-Hermitian H = T + V(x) - i*hbar*gamma(x)/2."""
    lam0 = lam0_nm * 1.0e-9
    d0 = q_mode * lam0 / (2.0 * N_DYE)
    m_ph = math.pi * HBAR * q_mode * N_DYE / (d0 * C0)
    alpha_v = m_ph * (C0 / N_DYE) ** 2 / d0
    t_rt = 2.0 * N_DYE * d0 / C0

    L = L_um * 1.0e-6
    sigma = sigma_from_w1090(w1090_um)
    Xmax = 0.5 * L + pad_um * 1.0e-6
    x = np.linspace(-Xmax, Xmax, N)
    dx = float(x[1] - x[0])
    hp = h_profile(x, L, dD_max_nm, sigma)
    V = alpha_v * hp

    if mode == "height_step":
        gw = -math.log(1.0 - L_rt) / t_rt
        gp = gamma0_s + gw * 0.5 * (1.0 + np.tanh((hp - dD_c_nm * 1.0e-9) / (smooth_nm * 1.0e-9)))
    elif mode == "kurtscheid_ramp":
        # Smooth exponential ramp motivated by Kurtscheid 2020 Fig 3e (~30 ppm at 20 nm) -> ~2% at 50 nm
        # L_ramp(h) = 30e-6 * exp((h - 20)/b), with b = 30 / ln(0.02 / 30e-6) = 4.614 nm
        b_nm = 30.0 / math.log(0.02 / 30.0e-6)
        h_nm = hp * 1.0e9
        L_loc = np.where(h_nm > 18.0, np.minimum(0.20, 30.0e-6 * np.exp((h_nm - 20.0) / b_nm)), 0.0)
        gp = gamma0_s + (-np.log(1.0 - L_loc) / t_rt)
    elif mode == "slope_step":
        sp_abs = slope_profile_abs(x, L, dD_max_nm, sigma)
        sc = (dD_c_nm * 1.0e-9) / (math.sqrt(2.0 * math.pi) * sigma)
        gw = -math.log(1.0 - L_rt) / t_rt
        gp = gamma0_s + gw * 0.5 * (1.0 + np.tanh((sp_abs - sc) / (0.05 * sc)))
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Scale Hamiltonian by hbar * 1e12 (rad/ps) for well-conditioned complex eigensolve
    scale = HBAR * 1.0e12
    kin_diag = (HBAR * HBAR) / (m_ph * dx * dx) / scale
    kin_off = -0.5 * (HBAR * HBAR) / (m_ph * dx * dx) / scale
    diag = kin_diag + V / scale - 0.5j * (gp * 1.0e-12)
    H = np.diag(diag) + np.diag(np.full(N - 1, kin_off), 1) + np.diag(np.full(N - 1, kin_off), -1)

    evals = eig(H, right=False)
    re_E = evals.real * scale
    gam = -2.0 * evals.imag * 1.0e12  # s^-1
    idx = np.argsort(re_E)
    re_E = re_E[idx]
    gam = gam[idx]
    k_eff = np.sqrt(np.maximum(2.0 * m_ph * re_E, 0.0)) / HBAR * 1.0e-6

    k_bar = math.sqrt(2.0 * m_ph * alpha_v * dD_max_nm * 1.0e-9) / HBAR * 1.0e-6
    hits = np.where((re_E > 0.0) & (gam >= gamma_th_s))[0]
    k_cut = float(k_eff[hits[0]]) if len(hits) else None
    E_cut_kBT = float(re_E[hits[0]] / (K_B * T_TEMP)) if len(hits) else None
    hits_cav = np.where((re_E > 0.0) & (gam >= 3.0 * gamma0_s))[0]
    k_cut_3g0 = float(k_eff[hits_cav[0]]) if len(hits_cav) else None

    # Sample Gamma(k) and survival S(k) = gamma_th_s / (gamma_th_s + Gamma(k)) at probe momenta
    probes = {}
    for kp in [1.5, 2.0, 2.5, 2.8, 3.0, 3.2, 3.5, 4.0]:
        j = int(np.argmin(np.abs(k_eff - kp)))
        g_j = float(gam[j])
        probes[f"{kp:.1f}"] = {
            "k_mode": float(k_eff[j]),
            "gamma_ns_inv": g_j * 1.0e-9,
            "survival_branch_ratio": float(gamma_th_s / (gamma_th_s + max(g_j, 0.0))),
        }

    return {
        "dD_max_nm": dD_max_nm,
        "k_bar_um_inv": k_bar,
        "k_cut_um_inv": k_cut,
        "E_cut_kBT": E_cut_kBT,
        "k_cut_3g0_um_inv": k_cut_3g0,
        "probes": probes,
    }


def open_boundary_conservative_T(
    k_um: float,
    dD_max_nm: float,
    w1090_um: float = 3.7,
    n_slices: int = 320,
) -> dict[str, float]:
    """Exact open-boundary transmission for a purely real conservative erf wall.

    Uses outgoing-wave radiation boundary condition Z_R = i*k_R at x -> +inf and
    backward O(1)-conditioned Riccati propagation (zero artificial loss gamma_w = 0).
    Replaces the tautological closed-grid uniform-gamma_0 eigenvalue test.
    """
    k_in = k_um * 1.0e6
    E = HBAR * HBAR * k_in * k_in / (2.0 * M_PH)
    sigma = sigma_from_w1090(w1090_um)
    xs = np.linspace(-8.0e-6, 8.0e-6, n_slices + 1)
    dx = float(xs[1] - xs[0])
    xm = 0.5 * (xs[:-1] + xs[1:])
    hp = 0.5 * dD_max_nm * 1.0e-9 * (1.0 + erf(xm / (math.sqrt(2.0) * sigma)))
    V = ALPHA_V * hp

    V_R = ALPHA_V * dD_max_nm * 1.0e-9
    k_R = np.sqrt(2.0 * M_PH * (E - V_R) / (HBAR * HBAR) + 0j)
    if k_R.imag < 0 or (k_R.imag == 0 and k_R.real < 0):
        k_R = -k_R

    Z = 1j * k_R
    for j in range(n_slices - 1, -1, -1):
        qj = np.sqrt(2.0 * M_PH * (E - V[j]) / (HBAR * HBAR) + 0j)
        if qj.imag < 0 or (qj.imag == 0 and qj.real < 0):
            qj = -qj
        z_arg = qj * dx
        if z_arg.imag > 20.0:
            Z = 1j * qj
        else:
            t_v = np.tan(z_arg)
            Z = qj * (Z + qj * t_v) / (qj - Z * t_v)

    den = 1j * k_in + Z
    T = float(max(0.0, (4.0 * k_in * Z.imag) / (den.real * den.real + den.imag * den.imag)))
    r = (1j * k_in - Z) / den
    R = float(abs(r) ** 2)
    return {"k_um_inv": k_um, "T": T, "R": R, "unitarity_err": abs(R + T - 1.0)}


def solve_open_boundary_conservative(
    dD_max_nm: float,
    L_um: float = 40.0,
    w1090_um: float = 3.7,
    n_slices: int = 320,
) -> dict[str, float]:
    """Compute open-boundary T=0.5 and Gamma_0+Gamma_esc=Gamma_th thresholds."""
    L = L_um * 1.0e-6
    k_bar = math.sqrt(2.0 * M_PH * ALPHA_V * dD_max_nm * 1.0e-9) / HBAR * 1.0e-6

    def bisect(mode: str) -> float:
        lo, hi = k_bar, k_bar + 0.5
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            T_val = open_boundary_conservative_T(mid, dD_max_nm, w1090_um=w1090_um, n_slices=n_slices)["T"]
            if mode == "T50":
                ok = T_val >= 0.5
            else:
                v_perp = HBAR * (mid * 1.0e6) / M_PH
                T_cap = min(T_val, 1.0 - 1.0e-15)
                gam_esc = -(v_perp / L) * math.log(1.0 - T_cap)
                ok = (GAMMA0 + gam_esc) >= GAMMA_TH
            if ok:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    k_t50 = bisect("T50")
    k_gth = bisect("Gth")
    sub = open_boundary_conservative_T(k_bar - 0.01, dD_max_nm, w1090_um=w1090_um, n_slices=n_slices)
    sup = open_boundary_conservative_T(k_bar + 0.10, dD_max_nm, w1090_um=w1090_um, n_slices=n_slices)
    k3 = open_boundary_conservative_T(3.0, dD_max_nm, w1090_um=w1090_um, n_slices=n_slices)
    v3 = HBAR * 3.0e6 / M_PH
    gam_esc_k3_ns = (-(v3 / L) * math.log(1.0 - min(k3["T"], 1.0 - 1.0e-15))) * 1.0e-9
    return {
        "dD_max_nm": dD_max_nm,
        "k_bar_um_inv": k_bar,
        "k_T50_um_inv": k_t50,
        "k_cut_Gth_um_inv": k_gth,
        "T_sub_kbar_minus_0p01": sub["T"],
        "T_sup_kbar_plus_0p10": sup["T"],
        "T_at_k3p0": k3["T"],
        "gamma_esc_k3p0_ns_inv": gam_esc_k3_ns,
        "max_unitarity_err": max(sub["unitarity_err"], sup["unitarity_err"], k3["unitarity_err"]),
    }


def single_wall_reflection_tmm(
    k_um: float,
    dD_max_nm: float,
    L_rt: float,
    dD_c_nm: float = 25.0,
    w1090_um: float = 3.7,
    smooth_nm: float = 0.5,
    n_slices: int = 320,
) -> dict[str, float]:
    """Exact 1D complex-potential scattering off a single wall [-8, +8] um via 2x2 transfer matrix."""
    k_in = k_um * 1.0e6
    E = HBAR * HBAR * k_in * k_in / (2.0 * M_PH)
    sigma = sigma_from_w1090(w1090_um)
    xs = np.linspace(-8.0e-6, 8.0e-6, n_slices + 1)
    dx = float(xs[1] - xs[0])
    xm = 0.5 * (xs[:-1] + xs[1:])
    hp = 0.5 * dD_max_nm * 1.0e-9 * (1.0 + erf(xm / (math.sqrt(2.0) * sigma)))
    gw = -math.log(1.0 - L_rt) / T_RT if L_rt > 0 else 0.0
    gp = GAMMA0 + gw * 0.5 * (1.0 + np.tanh((hp - dD_c_nm * 1.0e-9) / (smooth_nm * 1.0e-9)))
    V_eff = ALPHA_V * hp - 0.5j * HBAR * gp

    # Right-side asymptotic wavevector
    V_R = ALPHA_V * dD_max_nm * 1.0e-9 - 0.5j * HBAR * (GAMMA0 + gw * 0.5 * (1.0 + math.tanh((dD_max_nm - dD_c_nm) / smooth_nm)))
    k_R = np.sqrt(2.0 * M_PH * (E - V_R) / (HBAR * HBAR) + 0j)
    if k_R.imag < 0 or (k_R.imag == 0 and k_R.real < 0):
        k_R = -k_R

    # Transfer matrix relating [psi, psi'] from left to right: v_L = M_tot * v_R
    # For single slice of width dx with local q = sqrt(2m(E-V))/hbar:
    # psi(x) = A cos(q x) + B sin(q x) => [psi(0), psi'(0)] = [[cos(qdx), -sin(qdx)/q], [q sin(qdx), cos(qdx)]] [psi(dx), psi'(dx)]
    # Check stability: rescale at high evanescent barriers by tracking log-norm of impedance/Riccati ratio Z = psi'/psi!
    # Riccati propagation from right (Z_R = i*k_R) to left avoids ANY exponential overflow!
    Z = 1j * k_R
    # Propagate backward through slices
    for j in range(n_slices - 1, -1, -1):
        qj = np.sqrt(2.0 * M_PH * (E - V_eff[j]) / (HBAR * HBAR) + 0j)
        if qj.imag < 0:
            qj = -qj
        z_arg = qj * dx
        # Z_left = q * (Z*cos(q*dx) + q*sin(q*dx)) / (q*cos(q*dx) - Z*sin(q*dx))
        # Rewrite with t = tan(z_arg) using stable form for large Im(z_arg):
        if z_arg.imag > 20.0:
            # tan(a + i b) -> +i as b -> +inf, so Z_left -> i*q
            Z = 1j * qj
        else:
            t_v = np.tan(z_arg)
            Z = qj * (Z + qj * t_v) / (qj - Z * t_v)
    den = 1j * k_in + Z
    r = (1j * k_in - Z) / den
    # Zero-cancellation identity: 1 - |(ik-Z)/(ik+Z)|^2 = 4*k_in*Im(Z) / |ik+Z|^2
    A_single = float(max(0.0, (4.0 * k_in * Z.imag) / (den.real * den.real + den.imag * den.imag)))
    R_pow = float(1.0 - A_single) if A_single < 1.0 else float(abs(r) ** 2)
    return {"k_um_inv": k_um, "R_pow": R_pow, "loss_per_bounce": A_single}


def main() -> None:
    out_path = Path("data/results_t4.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    heights = [15, 20, 23, 25, 27, 30, 35, 40, 45, 50, 60]

    # 1. Exact open-boundary conservative barrier transmission (replaces closed-grid uniform-gamma_0 tautology)
    conservative_open = [solve_open_boundary_conservative(h) for h in heights]
    cons_cpp_anchors = {
        "T_25nm_k2p905": open_boundary_conservative_T(2.905, 25.0)["T"],
        "T_25nm_k3p015": open_boundary_conservative_T(3.015, 25.0)["T"],
        "T_60nm_k4p616": open_boundary_conservative_T(4.616, 60.0)["T"],
    }

    # 2. Height-gated step loss across L_rt sweep (0.05% .. 10%)
    height_lrt_sweep = {}
    for L_rt in [0.0005, 0.001, 0.005, 0.01, 0.02, 0.03, 0.05, 0.10]:
        key = f"{L_rt * 100:.2f}pct"
        height_lrt_sweep[key] = [solve_nonherm(h, "height_step", L_rt=L_rt) for h in [20, 25, 30, 35, 40, 45, 50, 60]]

    # 3. Primary reference case: height_step at L_rt = 1% across all 11 heights
    height_1pct_full = [solve_nonherm(h, "height_step", L_rt=0.01) for h in heights]

    # 4. Smooth Kurtscheid-motivated exponential loss ramp (30 ppm at 20 nm -> 2% at 50 nm)
    kurtscheid_ramp = [solve_nonherm(h, "kurtscheid_ramp") for h in heights]

    # 5. Slope-gated control (alpha_c = alpha_max(25 nm), L_rt = 1%)
    slope_1pct = [solve_nonherm(h, "slope_step", L_rt=0.01) for h in [20, 25, 27, 30, 35, 40, 45, 50, 60]]

    # 6. Box size sensitivity L = {20, 40, 90} um at dD_max = 40 nm, L_rt = 1%
    box_size_sens = [solve_nonherm(40.0, "height_step", L_rt=0.01, L_um=Lu, N=max(420, int(Lu * 10.5))) for Lu in [20.0, 40.0, 90.0]]
    for row, Lu in zip(box_size_sens, [20.0, 40.0, 90.0]):
        row["L_um"] = Lu

    # 7. Wall width sensitivity w_{10-90} = {2.0, 3.7, 6.0} um at dD_max = 40 nm, L_rt = 1%
    wall_width_sens = [solve_nonherm(40.0, "height_step", L_rt=0.01, w1090_um=wu) for wu in [2.0, 3.7, 6.0]]
    for row, wu in zip(wall_width_sens, [2.0, 3.7, 6.0]):
        row["w1090_um"] = wu

    # 8. Grid convergence check at dD_max = 40 nm, L_rt = 1%, N = {300, 420, 560}
    grid_conv = []
    for Nv in [300, 420, 560]:
        r = solve_nonherm(40.0, "height_step", L_rt=0.01, N=Nv)
        grid_conv.append({"N": Nv, "k_cut_um_inv": r["k_cut_um_inv"], "gamma_k3": r["probes"]["3.0"]["gamma_ns_inv"]})

    # 9. Single-wall complex Riccati/TMM reflection & absorption (capturing quantum Zeno reflection!)
    zeno_check = {}
    for L_rt in [0.001, 0.01, 0.05, 0.20, 0.50]:
        key = f"{L_rt * 100:.1f}pct"
        zeno_check[key] = [single_wall_reflection_tmm(ku, 40.0, L_rt) for ku in [2.5, 2.8, 2.9, 3.0, 3.2, 3.5, 4.0]]

    # 10. Diagnostic dD_c sensitivity envelope (shows dD_c sets k_c by construction;
    #     height-gated-loss model H1 is withdrawn as a supported result in Revision 2)
    ddc_grid = [15.0, 18.0, 20.0, 25.0, 30.0, 35.0, 45.0]
    ddc_heights = [20.0, 23.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0]
    ddc_sensitivity_1pct = {}
    ddc_summary_rows = []
    for ddc in ddc_grid:
        k_c = math.sqrt(2.0 * M_PH * ALPHA_V * ddc * 1.0e-9) / HBAR * 1.0e-6
        rows = [solve_nonherm(h, "height_step", L_rt=0.01, dD_c_nm=ddc) for h in ddc_heights]
        ddc_sensitivity_1pct[f"{int(ddc)}nm"] = rows
        vals_ge_ddc = [r["k_cut_um_inv"] for r in rows if r["dD_max_nm"] >= ddc and r["k_cut_um_inv"] is not None]
        vals_35_60 = [r["k_cut_um_inv"] for r in rows if r["dD_max_nm"] >= max(35.0, ddc) and r["k_cut_um_inv"] is not None]
        row_23 = [r for r in rows if r["dD_max_nm"] == 23.0][0]
        k_min_all, k_max_all = min(vals_ge_ddc), max(vals_ge_ddc)
        k_min_35_60, k_max_35_60 = min(vals_35_60), max(vals_35_60)
        ddc_summary_rows.append({
            "dD_c_nm": ddc,
            "k_c_analytic_um_inv": k_c,
            "k_cut_ge_dDc_min": k_min_all,
            "k_cut_ge_dDc_max": k_max_all,
            "norm_k_over_kc_min": k_min_all / k_c,
            "norm_k_over_kc_max": k_max_all / k_c,
            "norm_half_rel_span_pct": 50.0 * (k_max_all - k_min_all) / (0.5 * (k_max_all + k_min_all)),
            "k_cut_35_60_min": k_min_35_60,
            "k_cut_35_60_max": k_max_35_60,
            "k_cut_at_23nm": row_23["k_cut_um_inv"],
        })

    # Secondary (L_rt, dD_c) cross-grid over dD_max = [35, 40, 50, 60] nm
    ddc_lrt_cross = {}
    for L_rt in [0.005, 0.03]:
        for ddc in [15.0, 25.0, 35.0]:
            sub_rows = [solve_nonherm(h, "height_step", L_rt=L_rt, dD_c_nm=ddc) for h in [35.0, 40.0, 50.0, 60.0]]
            vals = [r["k_cut_um_inv"] for r in sub_rows if r["k_cut_um_inv"] is not None]
            ddc_lrt_cross[f"Lrt{L_rt*100:.1f}pct_dDc{int(ddc)}nm"] = {
                "L_rt": L_rt,
                "dD_c_nm": ddc,
                "k_cut_35_60_min": min(vals),
                "k_cut_35_60_max": max(vals),
                "rows": sub_rows,
            }

    # 11. Revision 1: Out-of-sample tests using independent anchor thresholds & observables
    #     (zero tuning to Busley 2022 cutoff; explicitly reports BOTH prediction and residual)
    # (a) Kurtscheid 2020 Fig. 3(e) actual measured 30 ppm CRD step at h=20 nm (no free loss parameter!)
    kurt_30ppm_rows = [solve_nonherm(h, "height_step", L_rt=30.0e-6, dD_c_nm=20.0) for h in [25.0, 40.0, 60.0]]
    gw_30ppm_ns = (-math.log(1.0 - 30.0e-6) / T_RT) * 1.0e-9
    kurt_30ppm_hits = sum(1 for r in kurt_30ppm_rows if r["k_cut_um_inv"] is not None)

    # (b) Independent anchor heights transferred zero-tuning to Busley 2022 (q=7, L_rt=1%)
    def transfer_summary(label: str, source: str, ddc: float, min_h: float, obs_k: float = 3.0) -> dict[str, object]:
        rows = ddc_sensitivity_1pct[f"{int(ddc)}nm"]
        vals = [r["k_cut_um_inv"] for r in rows if r["dD_max_nm"] >= min_h and r["k_cut_um_inv"] is not None]
        k_lo, k_hi = min(vals), max(vals)
        k_mid = 0.5 * (k_lo + k_hi)
        return {
            "label": label,
            "anchor_source": source,
            "dD_c_nm": ddc,
            "L_rt_assumed": 0.01,
            "height_range_nm": [min_h, 60.0],
            "pred_k_min_um_inv": k_lo,
            "pred_k_max_um_inv": k_hi,
            "pred_k_mid_um_inv": k_mid,
            "obs_busley_k_um_inv": obs_k,
            "residual_mid_um_inv": k_mid - obs_k,
            "residual_mid_pct": (k_mid - obs_k) / obs_k * 100.0,
            "residual_mid_vs_2p9_pct": (k_mid - 2.9) / 2.9 * 100.0,
        }

    oos_busley_transfers = [
        transfer_summary("Kurtscheid2020_flat_bound_18nm", "arXiv:2007.00312v1 Fig. 3(e) (flat ~10 ppm up to 18 nm)", 18.0, 25.0),
        transfer_summary("Kurtscheid2020_30ppm_step_20nm", "arXiv:2007.00312v1 Fig. 3(e) (30 ppm step at 20 nm)", 20.0, 25.0),
        transfer_summary("VretenarKlaers2023_plateau_45nm", "arXiv:2211.05096v1 Sec. III / Fig. 2 (405 nm/600 nm, 20-pair plateau delamination)", 45.0, 45.0),
    ]

    # (c) Kleebank et al. 2025/26 (arXiv:2511.14754v1: q=8, lam0=583 nm, L=60 um, w=3.0 um, dD_max=27 nm, tau_cav=350 ps, tau_th=110 ps)
    kleebank_oos = {}
    for label, ddc in [("dDc_25nm_from_Busley", 25.0), ("dDc_20nm_from_Kurtscheid", 20.0), ("dDc_18nm_from_Kurtscheid", 18.0)]:
        r_kl = solve_nonherm(
            27.0,
            "height_step",
            L_rt=0.01,
            dD_c_nm=ddc,
            L_um=60.0,
            w1090_um=3.0,
            N=630,
            q_mode=8,
            lam0_nm=583.0,
            gamma0_s=1.0 / 350.0e-12,
            gamma_th_s=1.0 / 110.0e-12,
        )
        obs_kD = 2.9
        k_pred = r_kl["k_cut_um_inv"]
        kleebank_oos[label] = {
            "dD_c_nm": ddc,
            "k_bar_27nm_um_inv": r_kl["k_bar_um_inv"],
            "pred_k_cut_um_inv": k_pred,
            "pred_E_cut_kBT": r_kl["E_cut_kBT"],
            "obs_kD_um_inv": obs_kD,
            "residual_um_inv": (k_pred - obs_kD) if k_pred is not None else None,
            "residual_pct": ((k_pred - obs_kD) / obs_kD * 100.0) if k_pred is not None else None,
            "note": "Caveat: Kleebank reports only dD_max=27 nm (no sweep >27 nm), where conservative barrier top is already 2.834 um^-1 (1.371 k_B T).",
        }

    # (d) Kurtscheid 2020 double-well (q=11, lam0=586 nm, dD_max=15 nm): predicts zero excess wall loss for dD_c >= 18 nm
    kurt_dw_oos = {}
    for ddc in [18.0, 20.0, 25.0, 35.0, 45.0]:
        r_dw = solve_nonherm(15.0, "height_step", L_rt=0.01, dD_c_nm=ddc, q_mode=11, lam0_nm=586.0)
        kurt_dw_oos[f"dDc_{int(ddc)}nm"] = {
            "k_cut_um_inv": r_dw["k_cut_um_inv"],
            "k_cut_3g0_um_inv": r_dw["k_cut_3g0_um_inv"],
            "max_probe_gamma_ns_inv": max(v["gamma_ns_inv"] for v in r_dw["probes"].values()),
        }

    # 12. Quantitative summary metrics (dynamic, computed directly from arrays)
    h1_25_60 = [r["k_cut_um_inv"] for r in height_1pct_full if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    kr_25_60 = [r["k_cut_um_inv"] for r in kurtscheid_ramp if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    sl_25_60 = [r["k_cut_um_inv"] for r in slope_1pct if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    h3_25_60 = [r["k_cut_um_inv"] for r in height_lrt_sweep["3.00pct"] if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    h05_25_60 = [r["k_cut_um_inv"] for r in height_lrt_sweep["0.50pct"] if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]

    row_15 = [r for r in ddc_summary_rows if r["dD_c_nm"] == 15.0][0]
    row_18 = [r for r in ddc_summary_rows if r["dD_c_nm"] == 18.0][0]
    row_20 = [r for r in ddc_summary_rows if r["dD_c_nm"] == 20.0][0]
    row_35 = [r for r in ddc_summary_rows if r["dD_c_nm"] == 35.0][0]
    row_45 = [r for r in ddc_summary_rows if r["dD_c_nm"] == 45.0][0]

    # Verify pinning flatness metric (diagnostic) and open-boundary conservative barrier rise
    c_25 = [r for r in conservative_open if r["dD_max_nm"] == 25][0]
    c_60 = [r for r in conservative_open if r["dD_max_nm"] == 60][0]
    summary = {
        "height_1pct_k_min": min(h1_25_60),
        "height_1pct_k_max": max(h1_25_60),
        "height_1pct_span_um_inv": max(h1_25_60) - min(h1_25_60),
        "height_1pct_half_rel_span_pct": 50.0 * (max(h1_25_60) - min(h1_25_60)) / (0.5 * (max(h1_25_60) + min(h1_25_60))),
        "height_0p5pct_k_range": [min(h05_25_60), max(h05_25_60)],
        "height_3pct_k_range": [min(h3_25_60), max(h3_25_60)],
        "kurtscheid_ramp_k_min": min(kr_25_60),
        "kurtscheid_ramp_k_max": max(kr_25_60),
        "kurtscheid_ramp_span_um_inv": max(kr_25_60) - min(kr_25_60),
        "slope_1pct_k_at_25": sl_25_60[0],
        "slope_1pct_k_at_60": sl_25_60[-1],
        "slope_1pct_drop_pct": (sl_25_60[-1] / sl_25_60[0] - 1.0) * 100.0,
        "cons_open_kT50_25nm": c_25["k_T50_um_inv"],
        "cons_open_kT50_60nm": c_60["k_T50_um_inv"],
        "cons_open_kT50_25_to_60_gain_pct": (c_60["k_T50_um_inv"] / c_25["k_T50_um_inv"] - 1.0) * 100.0,
        "cons_open_kGth_25nm": c_25["k_cut_Gth_um_inv"],
        "cons_open_kGth_60nm": c_60["k_cut_Gth_um_inv"],
        "cons_open_kGth_25_to_60_gain_pct": (c_60["k_cut_Gth_um_inv"] / c_25["k_cut_Gth_um_inv"] - 1.0) * 100.0,
        "cons_open_T50_25nm_vs_kbar_pct": (c_25["k_T50_um_inv"] / c_25["k_bar_um_inv"] - 1.0) * 100.0,
        "cons_open_max_T_sub_barrier": max(r["T_sub_kbar_minus_0p01"] for r in conservative_open),
        "cons_open_max_unitarity_err": max(r["max_unitarity_err"] for r in conservative_open),
        "height_1pct_below_25nm_hits": sum(1 for r in height_1pct_full if r["dD_max_nm"] < 25 and r["k_cut_um_inv"] is not None),
        "grid_conv_rel_span_pct": 100.0 * (max(g["k_cut_um_inv"] for g in grid_conv) - min(g["k_cut_um_inv"] for g in grid_conv)) / grid_conv[1]["k_cut_um_inv"],
        "zeno_k3p5_loss_1pct": zeno_check["1.0pct"][5]["loss_per_bounce"],
        "zeno_k3p5_loss_50pct": zeno_check["50.0pct"][5]["loss_per_bounce"],
        "zeno_k3p5_R_50pct": zeno_check["50.0pct"][5]["R_pow"],
        # Revision 1 summary metrics
        "dDc_15nm_k35_60_range": [row_15["k_cut_35_60_min"], row_15["k_cut_35_60_max"]],
        "dDc_35nm_k35_60_range": [row_35["k_cut_35_60_min"], row_35["k_cut_35_60_max"]],
        "dDc_15_to_35_k35_60_min": row_15["k_cut_35_60_min"],
        "dDc_15_to_35_k35_60_max": row_35["k_cut_35_60_max"],
        "dDc_18nm_k23nm_um_inv": row_18["k_cut_at_23nm"],
        "dDc_20nm_k23nm_um_inv": row_20["k_cut_at_23nm"],
        "dDc_45nm_k_range": [row_45["k_cut_ge_dDc_min"], row_45["k_cut_ge_dDc_max"]],
        "norm_plateau_max_half_rel_span_pct": max(r["norm_half_rel_span_pct"] for r in ddc_summary_rows),
        "kurtscheid_30ppm_gamma_w_ns_inv": gw_30ppm_ns,
        "kurtscheid_30ppm_shortfall_vs_Gamma_th": (GAMMA_TH * 1.0e-9) / gw_30ppm_ns,
        "kurtscheid_30ppm_hits": kurt_30ppm_hits,
        "oos_kurt18_resid_pct": oos_busley_transfers[0]["residual_mid_pct"],
        "oos_kurt20_resid_pct": oos_busley_transfers[1]["residual_mid_pct"],
        "oos_vretenar45_resid_pct": oos_busley_transfers[2]["residual_mid_pct"],
        "oos_kleebank_dDc25_k_um_inv": kleebank_oos["dDc_25nm_from_Busley"]["pred_k_cut_um_inv"],
        "oos_kleebank_dDc25_resid_pct": kleebank_oos["dDc_25nm_from_Busley"]["residual_pct"],
    }

    result = {
        "schema": "pc-1567-t4/1",
        "summary": summary,
        "conservative_open_boundary": conservative_open,
        "conservative_open_boundary_cpp_anchors": cons_cpp_anchors,
        "height_1pct_full": height_1pct_full,
        "height_lrt_sweep": height_lrt_sweep,
        "kurtscheid_ramp": kurtscheid_ramp,
        "slope_1pct": slope_1pct,
        "box_size_sens": box_size_sens,
        "wall_width_sens": wall_width_sens,
        "grid_convergence": grid_conv,
        "zeno_single_wall_40nm": zeno_check,
        "dDc_sensitivity_envelope": {
            "summary_rows": ddc_summary_rows,
            "by_dDc_1pct": ddc_sensitivity_1pct,
            "lrt_cross_35_60nm": ddc_lrt_cross,
        },
        "out_of_sample_tests": {
            "kurtscheid_2020_30ppm_actual_loss": {
                "L_rt": 30.0e-6,
                "dD_c_nm": 20.0,
                "gamma_w_ns_inv": gw_30ppm_ns,
                "gamma_th_ns_inv": GAMMA_TH * 1.0e-9,
                "shortfall_factor": (GAMMA_TH * 1.0e-9) / gw_30ppm_ns,
                "hits": kurt_30ppm_hits,
                "rows": kurt_30ppm_rows,
            },
            "busley_independent_anchor_transfers": oos_busley_transfers,
            "kleebank_2025_q8_27nm": kleebank_oos,
            "kurtscheid_2020_doublewell_q11_15nm": kurt_dw_oos,
        },
    }
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T4_OK open_cons_T50=[{summary['cons_open_kT50_25nm']:.3f},{summary['cons_open_kT50_60nm']:.3f}] "
          f"(+{summary['cons_open_kT50_25_to_60_gain_pct']:.2f}%) "
          f"unit_err={summary['cons_open_max_unitarity_err']:.1e} "
          f"h1pct=[{summary['height_1pct_k_min']:.3f},{summary['height_1pct_k_max']:.3f}] "
          f"dDc15_35=[{summary['dDc_15_to_35_k35_60_min']:.3f},{summary['dDc_15_to_35_k35_60_max']:.3f}] "
          f"k30ppm_hits={kurt_30ppm_hits} k_kl25={summary['oos_kleebank_dDc25_k_um_inv']:.3f} "
          f"grid_span={summary['grid_conv_rel_span_pct']:.2f}%")


if __name__ == "__main__":
    main()
