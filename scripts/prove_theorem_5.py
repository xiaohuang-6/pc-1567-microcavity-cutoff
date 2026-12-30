#!/usr/bin/env python3
"""Theorem 5: Full 2D symplectic velocity-Verlet rounded-corner box billiard dynamics,
square-vs-circle momentum-space discriminator, and hypothesis-discrimination matrix for PC-1567.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.special import erf, erfinv

H_PLANCK = 6.62607015e-34
HBAR = H_PLANCK / (2.0 * math.pi)
C0 = 299792458.0
LAM0 = 583.0e-9
N_DYE = 1.44
Q_MODE = 7
D0 = Q_MODE * LAM0 / (2.0 * N_DYE)
M_PH = math.pi * HBAR * Q_MODE * N_DYE / (D0 * C0)
ALPHA_V = M_PH * (C0 / N_DYE) ** 2 / D0
T_RT = 2.0 * N_DYE * D0 / C0
GAMMA0 = 1.0 / 300.0e-12
SIGMA_W = 3.7e-6 / (2.0 * math.sqrt(2.0) * float(erfinv(0.8)))
L_BOX = 40.0e-6


def h_and_grad(x: np.ndarray, y: np.ndarray, dD_max: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    inv_s2 = 1.0 / (math.sqrt(2.0) * SIGMA_W)
    inv_n = 1.0 / (math.sqrt(2.0 * math.pi) * SIGMA_W)
    ax = (x + 0.5 * L_BOX) * inv_s2
    bx = (x - 0.5 * L_BOX) * inv_s2
    ay = (y + 0.5 * L_BOX) * inv_s2
    by = (y - 0.5 * L_BOX) * inv_s2
    Sx = 0.5 * (erf(ax) - erf(bx))
    Sy = 0.5 * (erf(ay) - erf(by))
    dSx = (np.exp(-ax * ax) - np.exp(-bx * bx)) * inv_n
    dSy = (np.exp(-ay * ay) - np.exp(-by * by)) * inv_n
    hv = dD_max * (1.0 - Sx * Sy)
    hx = -dD_max * dSx * Sy
    hy = -dD_max * Sx * dSy
    return hv, hx, hy


def simulate_ensemble(
    k_um: float,
    dD_max_nm: float,
    mode: str = "isotropic",
    L_rt: float = 0.01,
    dD_c_nm: float = 25.0,
    n_rays: int = 160,
    t_end: float = 50.0e-12,
    dt: float = 2.0e-15,
    seed: int = 1567,
) -> dict[str, float]:
    """Symplectic velocity-Verlet propagation with optical-depth accumulation."""
    rng = np.random.default_rng(seed + int(round(k_um * 100)) + int(round(dD_max_nm * 1000)))
    dD_max = dD_max_nm * 1.0e-9
    dD_c = dD_c_nm * 1.0e-9
    g_wall = -math.log(1.0 - L_rt) / T_RT
    x = rng.uniform(-L_BOX / 3.0, L_BOX / 3.0, n_rays)
    y = rng.uniform(-L_BOX / 3.0, L_BOX / 3.0, n_rays)
    if mode == "isotropic":
        phi = rng.uniform(0.0, 2.0 * math.pi, n_rays)
    elif mode == "axial":
        phi = rng.uniform(-0.02, 0.02, n_rays)
    elif mode == "diagonal":
        phi = math.pi / 4.0 + rng.uniform(-0.02, 0.02, n_rays)
    else:
        raise ValueError(mode)
    v0 = HBAR * (k_um * 1.0e6) / M_PH
    vx = v0 * np.cos(phi)
    vy = v0 * np.sin(phi)
    E0 = 0.5 * M_PH * (vx * vx + vy * vy) + ALPHA_V * h_and_grad(x, y, dD_max)[0]

    hv, hx, hy = h_and_grad(x, y, dD_max)
    ax = -ALPHA_V * hx / M_PH
    ay = -ALPHA_V * hy / M_PH
    n_steps = int(round(t_end / dt))
    tau_extra = np.zeros(n_rays)
    dwell_wall_steps = np.zeros(n_rays)

    for _ in range(n_steps):
        vx += 0.5 * ax * dt
        vy += 0.5 * ay * dt
        x += vx * dt
        y += vy * dt
        hv, hx, hy = h_and_grad(x, y, dD_max)
        ax = -ALPHA_V * hx / M_PH
        ay = -ALPHA_V * hy / M_PH
        vx += 0.5 * ax * dt
        vy += 0.5 * ay * dt
        hit = hv >= dD_c
        tau_extra += np.where(hit, g_wall * dt, 0.0)
        dwell_wall_steps += hit

    E1 = 0.5 * M_PH * (vx * vx + vy * vy) + ALPHA_V * hv
    max_energy_drift = float(np.max(np.abs(E1 - E0) / E0))
    surv_bare = math.exp(-GAMMA0 * t_end)
    surv_abs = np.exp(-GAMMA0 * t_end - tau_extra)
    surv_rel = np.exp(-tau_extra)  # wall-only survival relative to bare cavity
    return {
        "k_um_inv": k_um,
        "mean_surv_abs": float(np.mean(surv_abs)),
        "mean_surv_rel": float(np.mean(surv_rel)),
        "surv_bare": surv_bare,
        "frac_tau_extra_gt_1": float(np.mean(tau_extra > 1.0)),
        "mean_wall_dwell_fs": float(np.mean(dwell_wall_steps) * dt * 1.0e15),
        "max_energy_drift_rel": max_energy_drift,
    }


def interp_k50(rows: list[dict[str, float]]) -> float | None:
    for i in range(len(rows) - 1):
        y0, y1 = rows[i]["mean_surv_rel"], rows[i + 1]["mean_surv_rel"]
        if y0 >= 0.5 and y1 < 0.5:
            x0, x1 = rows[i]["k_um_inv"], rows[i + 1]["k_um_inv"]
            return float(x0 + (0.5 - y0) / (y1 - y0) * (x1 - x0))
    return None


def main() -> None:
    out_path = Path("data/results_t5.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    k_grid = [2.4, 2.7, 2.85, 2.95, 3.05, 3.2, 3.4, 3.7, 4.1, 4.4]
    iso_by_height = {}
    k50_by_height = {}
    max_drift = 0.0
    for dm in [20.0, 25.0, 35.0, 40.0, 50.0, 60.0]:
        rows = [simulate_ensemble(ku, dm, mode="isotropic", n_rays=160, t_end=50.0e-12, dt=4.0e-15) for ku in k_grid]
        iso_by_height[f"{int(dm)}nm"] = rows
        k50_by_height[f"{int(dm)}nm"] = interp_k50(rows)
        max_drift = max(max_drift, max(r["max_energy_drift_rel"] for r in rows))

    # Axial vs diagonal survival discriminator at dD_max = 40 nm (both 50 ps and 300 ps!)
    ax_50 = [simulate_ensemble(ku, 40.0, mode="axial", n_rays=100, t_end=50.0e-12, dt=4.0e-15) for ku in k_grid]
    dg_50 = [simulate_ensemble(ku, 40.0, mode="diagonal", n_rays=100, t_end=50.0e-12, dt=4.0e-15) for ku in k_grid]
    dg_300 = [simulate_ensemble(ku, 40.0, mode="diagonal", n_rays=80, t_end=300.0e-12, dt=4.0e-15) for ku in k_grid]
    max_drift = max(
        max_drift,
        max(r["max_energy_drift_rel"] for r in ax_50),
        max(r["max_energy_drift_rel"] for r in dg_50),
        max(r["max_energy_drift_rel"] for r in dg_300),
    )
    k50_ax_50 = interp_k50(ax_50)
    k50_dg_50 = interp_k50(dg_50)
    k50_dg_300 = interp_k50(dg_300)

    # Ideal separable square-box ratio is sqrt(2) = 1.41421356
    aniso_50 = (k50_dg_50 / k50_ax_50) if (k50_ax_50 and k50_dg_50) else None
    aniso_300 = (k50_dg_300 / k50_ax_50) if (k50_ax_50 and k50_dg_300) else None

    # Revision 1: dD_c sensitivity sweep (35-60 nm, L_rt=1%) + dD_c-independent corner-mixing isotropization
    ddc_sens_2d = []
    for ddc in [15.0, 18.0, 20.0, 25.0, 30.0, 35.0]:
        k_c = math.sqrt(2.0 * M_PH * ALPHA_V * ddc * 1.0e-9) / HBAR * 1.0e-6
        k_rel_grid = [round(k_c * f, 4) for f in [0.90, 0.97, 1.01, 1.05, 1.10, 1.16, 1.24, 1.35]]
        by_h = {}
        k50_h = {}
        for dm in [35.0, 45.0, 60.0]:
            if dm < ddc:
                k50_h[f"{int(dm)}nm"] = None
                continue
            r_list = [simulate_ensemble(ku, dm, mode="isotropic", dD_c_nm=ddc, n_rays=80, t_end=50.0e-12, dt=4.0e-15) for ku in k_rel_grid]
            max_drift = max(max_drift, max(r["max_energy_drift_rel"] for r in r_list))
            by_h[f"{int(dm)}nm"] = r_list
            k50_h[f"{int(dm)}nm"] = interp_k50(r_list)
        vals = [v for v in k50_h.values() if v is not None]
        ddc_sens_2d.append({
            "dD_c_nm": ddc,
            "k_c_analytic_um_inv": k_c,
            "k50_by_height": k50_h,
            "k50_35_60_min": min(vals),
            "k50_35_60_max": max(vals),
            "norm_k50_over_kc_min": min(vals) / k_c,
            "norm_k50_over_kc_max": max(vals) / k_c,
            "rows_by_height": by_h,
        })

    # Independent shape observable: axial-vs-diagonal anisotropy at dD_max = 45 nm across dD_c = {15, 25, 35} nm
    aniso_by_dDc = []
    for ddc in [15.0, 25.0, 35.0]:
        k_c = math.sqrt(2.0 * M_PH * ALPHA_V * ddc * 1.0e-9) / HBAR * 1.0e-6
        k_rel_grid = [round(k_c * f, 4) for f in [0.92, 0.98, 1.03, 1.08, 1.14, 1.22, 1.32, 1.44]]
        ax_r = [simulate_ensemble(ku, 45.0, mode="axial", dD_c_nm=ddc, n_rays=80, t_end=50.0e-12, dt=4.0e-15) for ku in k_rel_grid]
        dg_r = [simulate_ensemble(ku, 45.0, mode="diagonal", dD_c_nm=ddc, n_rays=80, t_end=50.0e-12, dt=4.0e-15) for ku in k_rel_grid]
        max_drift = max(max_drift, max(r["max_energy_drift_rel"] for r in ax_r), max(r["max_energy_drift_rel"] for r in dg_r))
        ka = interp_k50(ax_r)
        kd = interp_k50(dg_r)
        aniso_by_dDc.append({
            "dD_c_nm": ddc,
            "dD_max_nm": 45.0,
            "k50_axial_50ps": ka,
            "k50_diag_50ps": kd,
            "anisotropy_ratio_50ps": (kd / ka) if (ka and kd) else None,
        })

    # Discriminating hypothesis table (structured, quantitative, zero overclaim)
    hypotheses = [
        {
            "id": "H0",
            "mechanism": "Conservative paraxial barrier escape (open-boundary transmission; prior #10558)",
            "kc_vs_dDmax_25_60nm": "Open-boundary k_T50 rises +54.9% (2.917 -> 4.517 um^-1, tracking k_bar)",
            "kc_vs_q": "q^-1/2 (below dD_c)",
            "wall_emission_ring": "None (over-barrier escape only)",
            "status": "Falsified by Busley 2022 supplement",
        },
        {
            "id": "H1",
            "mechanism": "Turning-point access to height-gated mirror loss (dD >= dD_c, input parameter; L_rt ~ 0.5-3% unmeasured gap)",
            "kc_vs_dDmax_25_60nm": "Flat plateau k_cut/k_c ~ 1 by construction (k_c = sqrt(2 m alpha_V dD_c)/hbar shifts 2.26-3.45 um^-1 for dD_c = 15-35 nm)",
            "kc_vs_q": "q^-1/2 (fails out-of-sample tests: Kurtscheid 30 ppm gives 0 hits / 9.1x shortfall; 18/20 nm transfers -15%/-11%; Vretenar 45 nm +29.5%; Kleebank 27 nm -9.9%, no >27 nm sweep; 15 nm double well lies below threshold)",
            "wall_emission_ring": "Localized at contour dD(x,y) = dD_c (inward of wall crest for dD_max > dD_c)",
            "status": "WITHDRAWN as a supported result (Rev 2): unvalidated hypothesis only; k_cut ~ k_c by construction and no independent above-threshold test passes",
        },
        {
            "id": "H2",
            "mechanism": "Slope-gated wall loss (|grad dD| >= alpha_c)",
            "kc_vs_dDmax_25_60nm": "Drops -28% to -49% (2.14 -> 1.54 um^-1; erf asymptotic collapse -> 0)",
            "kc_vs_q": "q^-1/2",
            "wall_emission_ring": "Near half-height inflection (shifts down with dD_max)",
            "status": "Falsified by constant cutoff near 3 um^-1",
        },
        {
            "id": "H3",
            "mechanism": "Smooth-wall non-adiabatic q -> q +/- 1 longitudinal mode coupling",
            "kc_vs_dDmax_25_60nm": "Exponentially suppressed (omega_FSR*tau_w = 16.6; |H/FSR| <= 7.6e-3)",
            "kc_vs_q": "Strong suppression for all q",
            "wall_emission_ring": "Negligible for smooth 3.7 um wall; active only for sharp defects < ~85 nm",
            "status": "Ruled out for smooth ramp (possible secondary channel inside cracked zone)",
        },
        {
            "id": "H4",
            "mechanism": "Planar 1D DBR stopband edge / a-Si->c-Si / bottom-layer pore / 1D void resonance",
            "kc_vs_dDmax_25_60nm": "No cliff; loss < 1.1e-6 at k=3 (TE drops 2.07x, TM rises 1.21x)",
            "kc_vs_q": "q^0 (fixed angle/wavelength)",
            "wall_emission_ring": "Uniform across structured region",
            "status": "Ruled out by exact 2x2 Maxwell TMM (T2)",
        },
        {
            "id": "H5",
            "mechanism": "Global k-space/imaging cutoff (NA=0.42)",
            "kc_vs_dDmax_25_60nm": "k_NA = 4.53 um^-1 (> 3.0 um^-1 by 51%)",
            "kc_vs_q": "q^0",
            "wall_emission_ring": "None",
            "status": "Ruled out directly by Busley 2022 Fig. 2A",
        },
    ]

    k50_25_60 = [k50_by_height[k] for k in ["25nm", "35nm", "40nm", "50nm", "60nm"] if k50_by_height[k] is not None]
    d15 = [d for d in ddc_sens_2d if d["dD_c_nm"] == 15.0][0]
    d35 = [d for d in ddc_sens_2d if d["dD_c_nm"] == 35.0][0]
    summary = {
        "k50_by_height": k50_by_height,
        "k50_25_60_min": min(k50_25_60),
        "k50_25_60_max": max(k50_25_60),
        "k50_25_60_span_um_inv": max(k50_25_60) - min(k50_25_60),
        "k50_20nm_is_none": k50_by_height["20nm"] is None,
        "k50_axial_40nm_50ps": k50_ax_50,
        "k50_diag_40nm_50ps": k50_dg_50,
        "k50_diag_40nm_300ps": k50_dg_300,
        "anisotropy_ratio_50ps": aniso_50,
        "anisotropy_ratio_300ps": aniso_300,
        "ideal_separable_square_ratio": math.sqrt(2.0),
        "max_symplectic_energy_drift_rel": max_drift,
        "dDc_15nm_k50_35_60_range": [d15["k50_35_60_min"], d15["k50_35_60_max"]],
        "dDc_35nm_k50_35_60_range": [d35["k50_35_60_min"], d35["k50_35_60_max"]],
        "dDc_aniso_50ps_min": min(a["anisotropy_ratio_50ps"] for a in aniso_by_dDc if a["anisotropy_ratio_50ps"] is not None),
        "dDc_aniso_50ps_max": max(a["anisotropy_ratio_50ps"] for a in aniso_by_dDc if a["anisotropy_ratio_50ps"] is not None),
    }

    result = {
        "schema": "pc-1567-t5/1",
        "summary": summary,
        "isotropic_by_height_50ps": iso_by_height,
        "axial_40nm_50ps": ax_50,
        "diagonal_40nm_50ps": dg_50,
        "diagonal_40nm_300ps": dg_300,
        "dDc_sensitivity_2d": ddc_sens_2d,
        "anisotropy_by_dDc_45nm_50ps": aniso_by_dDc,
        "hypothesis_matrix": hypotheses,
    }
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T5_OK k50={k50_by_height} dDc15=[{d15['k50_35_60_min']:.3f},{d15['k50_35_60_max']:.3f}] "
          f"dDc35=[{d35['k50_35_60_min']:.3f},{d35['k50_35_60_max']:.3f}] "
          f"aniso_dDc=[{summary['dDc_aniso_50ps_min']:.3f},{summary['dDc_aniso_50ps_max']:.3f}] "
          f"ax={k50_ax_50:.3f} dg50={k50_dg_50:.3f} dg300={k50_dg_300:.3f} drift={max_drift:.2e}")


if __name__ == "__main__":
    main()
