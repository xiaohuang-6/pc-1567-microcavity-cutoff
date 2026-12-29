#!/usr/bin/env python3
"""Theorem 4: Full non-Hermitian complex-potential 1D Schrodinger eigensolve
and exact piecewise-constant 2x2 complex transfer-matrix scattering calculation
(capturing quantum Zeno reflection) for PC-1567.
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
) -> dict[str, object]:
    """Solve full non-Hermitian H = T + V(x) - i*hbar*gamma(x)/2."""
    L = L_um * 1.0e-6
    sigma = sigma_from_w1090(w1090_um)
    Xmax = 0.5 * L + pad_um * 1.0e-6
    x = np.linspace(-Xmax, Xmax, N)
    dx = float(x[1] - x[0])
    hp = h_profile(x, L, dD_max_nm, sigma)
    V = ALPHA_V * hp

    if mode == "conservative":
        gp = np.full(N, GAMMA0)
    elif mode == "height_step":
        gw = -math.log(1.0 - L_rt) / T_RT
        gp = GAMMA0 + gw * 0.5 * (1.0 + np.tanh((hp - dD_c_nm * 1.0e-9) / (smooth_nm * 1.0e-9)))
    elif mode == "kurtscheid_ramp":
        # Smooth exponential ramp motivated by Kurtscheid 2020 Fig 3e (~30 ppm at 20 nm) -> ~2% at 50 nm
        # L_ramp(h) = 30e-6 * exp((h - 20)/b), with b = 30 / ln(0.02 / 30e-6) = 4.614 nm
        b_nm = 30.0 / math.log(0.02 / 30.0e-6)
        h_nm = hp * 1.0e9
        L_loc = np.where(h_nm > 18.0, np.minimum(0.20, 30.0e-6 * np.exp((h_nm - 20.0) / b_nm)), 0.0)
        gp = GAMMA0 + (-np.log(1.0 - L_loc) / T_RT)
    elif mode == "slope_step":
        sp_abs = slope_profile_abs(x, L, dD_max_nm, sigma)
        sc = (dD_c_nm * 1.0e-9) / (math.sqrt(2.0 * math.pi) * sigma)
        gw = -math.log(1.0 - L_rt) / T_RT
        gp = GAMMA0 + gw * 0.5 * (1.0 + np.tanh((sp_abs - sc) / (0.05 * sc)))
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Scale Hamiltonian by hbar * 1e12 (rad/ps) for well-conditioned complex eigensolve
    scale = HBAR * 1.0e12
    kin_diag = (HBAR * HBAR) / (M_PH * dx * dx) / scale
    kin_off = -0.5 * (HBAR * HBAR) / (M_PH * dx * dx) / scale
    diag = kin_diag + V / scale - 0.5j * (gp * 1.0e-12)
    H = np.diag(diag) + np.diag(np.full(N - 1, kin_off), 1) + np.diag(np.full(N - 1, kin_off), -1)

    evals = eig(H, right=False)
    re_E = evals.real * scale
    gam = -2.0 * evals.imag * 1.0e12  # s^-1
    idx = np.argsort(re_E)
    re_E = re_E[idx]
    gam = gam[idx]
    k_eff = np.sqrt(np.maximum(2.0 * M_PH * re_E, 0.0)) / HBAR * 1.0e-6

    k_bar = math.sqrt(2.0 * M_PH * ALPHA_V * dD_max_nm * 1.0e-9) / HBAR * 1.0e-6
    hits = np.where((re_E > 0.0) & (gam >= GAMMA_TH))[0]
    k_cut = float(k_eff[hits[0]]) if len(hits) else None
    E_cut_kBT = float(re_E[hits[0]] / (K_B * T_TEMP)) if len(hits) else None
    hits_cav = np.where((re_E > 0.0) & (gam >= 3.0 * GAMMA0))[0]
    k_cut_3g0 = float(k_eff[hits_cav[0]]) if len(hits_cav) else None

    # Sample Gamma(k) and survival S(k) = GAMMA_TH / (GAMMA_TH + Gamma(k)) at probe momenta
    probes = {}
    for kp in [1.5, 2.0, 2.5, 2.8, 3.0, 3.2, 3.5, 4.0]:
        j = int(np.argmin(np.abs(k_eff - kp)))
        g_j = float(gam[j])
        probes[f"{kp:.1f}"] = {
            "k_mode": float(k_eff[j]),
            "gamma_ns_inv": g_j * 1.0e-9,
            "survival_branch_ratio": float(GAMMA_TH / (GAMMA_TH + max(g_j, 0.0))),
        }

    return {
        "dD_max_nm": dD_max_nm,
        "k_bar_um_inv": k_bar,
        "k_cut_um_inv": k_cut,
        "E_cut_kBT": E_cut_kBT,
        "k_cut_3g0_um_inv": k_cut_3g0,
        "probes": probes,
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

    # 1. Conservative baseline
    conservative = [solve_nonherm(h, "conservative") for h in heights]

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

    # 10. Quantitative summary metrics (dynamic, computed directly from arrays)
    h1_25_60 = [r["k_cut_um_inv"] for r in height_1pct_full if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    kr_25_60 = [r["k_cut_um_inv"] for r in kurtscheid_ramp if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    sl_25_60 = [r["k_cut_um_inv"] for r in slope_1pct if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    h3_25_60 = [r["k_cut_um_inv"] for r in height_lrt_sweep["3.00pct"] if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]
    h05_25_60 = [r["k_cut_um_inv"] for r in height_lrt_sweep["0.50pct"] if r["dD_max_nm"] >= 25 and r["k_cut_um_inv"] is not None]

    # Verify pinning flatness metric: max_k / min_k - 1 across [25, 60] nm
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
        "conservative_cutoff_hits": sum(1 for r in conservative if r["k_cut_um_inv"] is not None),
        "height_1pct_below_25nm_hits": sum(1 for r in height_1pct_full if r["dD_max_nm"] < 25 and r["k_cut_um_inv"] is not None),
        "grid_conv_rel_span_pct": 100.0 * (max(g["k_cut_um_inv"] for g in grid_conv) - min(g["k_cut_um_inv"] for g in grid_conv)) / grid_conv[1]["k_cut_um_inv"],
        "zeno_k3p5_loss_1pct": zeno_check["1.0pct"][5]["loss_per_bounce"],
        "zeno_k3p5_loss_50pct": zeno_check["50.0pct"][5]["loss_per_bounce"],
        "zeno_k3p5_R_50pct": zeno_check["50.0pct"][5]["R_pow"],
    }

    result = {
        "schema": "pc-1567-t4/1",
        "summary": summary,
        "conservative": conservative,
        "height_1pct_full": height_1pct_full,
        "height_lrt_sweep": height_lrt_sweep,
        "kurtscheid_ramp": kurtscheid_ramp,
        "slope_1pct": slope_1pct,
        "box_size_sens": box_size_sens,
        "wall_width_sens": wall_width_sens,
        "grid_convergence": grid_conv,
        "zeno_single_wall_40nm": zeno_check,
    }
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T4_OK h1pct=[{summary['height_1pct_k_min']:.3f},{summary['height_1pct_k_max']:.3f}] "
          f"kramp=[{summary['kurtscheid_ramp_k_min']:.3f},{summary['kurtscheid_ramp_k_max']:.3f}] "
          f"slope=[{summary['slope_1pct_k_at_25']:.3f}->{summary['slope_1pct_k_at_60']:.3f}] "
          f"grid_span={summary['grid_conv_rel_span_pct']:.2f}%")


if __name__ == "__main__":
    main()
