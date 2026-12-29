#!/usr/bin/env python3
"""Theorem 2: Rigorous 2x2 complex Maxwell transfer-matrix falsification of
DBR stopband leakage, TE/TM splitting, a-Si/c-Si absorption, bottom-layer pore exposure,
and 1D delamination air-gap defect modes for PC-1567.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import flint
import numpy as np

flint.ctx.dps = 80

H_PLANCK = 6.62607015e-34
HBAR = H_PLANCK / (2.0 * math.pi)
C0 = 299792458.0
LAM0 = 583.0e-9
N_DYE = 1.44
Q_MODE = 7
D0 = Q_MODE * LAM0 / (2.0 * N_DYE)
KZ0 = 2.0 * math.pi * N_DYE / LAM0
T_RT = 2.0 * N_DYE * D0 / C0
TAU_CAV = 300.0e-12


def char_mat_np(n: complex, d: float, k0: float, s_th: float, pol: str) -> np.ndarray:
    kz = np.sqrt(n * n - s_th * s_th + 0j)
    if kz.imag < 0 or (kz.imag == 0 and kz.real < 0):
        kz = -kz
    delta = k0 * d * kz
    eta = kz if pol == "TE" else (n * n) / kz
    cd, sd = np.cos(delta), np.sin(delta)
    return np.array([[cd, -1j * sd / eta], [-1j * eta * sd, cd]], dtype=np.complex128)


def tmm_solve_np(
    lam: float,
    theta_dye: float,
    layers: list[tuple[complex, float]],
    n_inc: float = N_DYE,
    n_sub: float = 1.46,
    pol: str = "TE",
    field_layer_idx: int | None = None,
) -> dict[str, float]:
    """Condition-number-O(1) backward surface-admittance recursion (no (nH/nL)^2N blowup, no 1-R cancellation)."""
    k0 = 2.0 * math.pi / lam
    s_th = n_inc * math.sin(theta_dye)
    kz0 = math.sqrt(n_inc * n_inc - s_th * s_th)
    kzs = math.sqrt(n_sub * n_sub - s_th * s_th)
    eta0 = kz0 if pol == "TE" else (n_inc * n_inc) / kz0
    etas = kzs if pol == "TE" else (n_sub * n_sub) / kzs

    Z = complex(etas, 0.0)
    e_ratios: list[complex] = [0j] * len(layers)
    for idx in range(len(layers) - 1, -1, -1):
        n, d = layers[idx]
        kz = np.sqrt(n * n - s_th * s_th + 0j)
        if kz.imag < 0 or (kz.imag == 0 and kz.real < 0):
            kz = -kz
        delta = k0 * d * kz
        eta = kz if pol == "TE" else (n * n) / kz
        cd, sd = np.cos(delta), np.sin(delta)
        num = Z * cd - 1j * eta * sd
        den = eta * cd - 1j * Z * sd
        Z = eta * (num / den)
        e_ratios[idx] = eta / den  # E_right / E_left

    den0 = eta0 + Z
    den0_sq = float(den0.real * den0.real + den0.imag * den0.imag)
    loss = float(4.0 * eta0 * Z.real / den0_sq)
    r = (eta0 - Z) / den0
    R = float(1.0 - loss) if loss < 1.0 else float(abs(r) ** 2)
    e_cur = 2.0 * eta0 / den0
    e_sq_layer = 0.0
    for idx, er in enumerate(e_ratios):
        if field_layer_idx is not None and idx == field_layer_idx:
            e_sq_layer = float(abs(e_cur) ** 2)
        e_cur *= er
    T = float((etas / eta0) * (abs(e_cur) ** 2))
    A = float(max(0.0, loss - T))
    out = {"R": R, "T": T, "A": A, "loss": loss}
    if field_layer_idx is not None:
        out["E_sq_at_layer"] = e_sq_layer
    return out


def dbr_layers(
    lam_B: float,
    n_pairs: int,
    n_H: float = 2.13,
    n_L: float = 1.46,
    n_si: complex = 4.2 + 0.35j,
    d_si: float = 30.0e-9,
    void_d: float = 0.0,
    void_after_H_idx: int = -1,
) -> list[tuple[complex, float]]:
    dH = lam_B / (4.0 * n_H)
    dL = lam_B / (4.0 * n_L)
    ly: list[tuple[complex, float]] = []
    for i in range(n_pairs):
        ly.append((n_H, dH))
        if void_d > 0.0 and i == void_after_H_idx:
            ly.append((1.0, void_d))
        ly.append((n_L, dL))
    if d_si > 0.0:
        ly.append((n_si, d_si))
    return ly


def tmm_arb_loss(
    lam: float,
    k_um: float,
    lam_B: float = 550.0e-9,
    n_pairs: int = 20,
    n_H: float = 2.13,
    n_L: float = 1.46,
    n_si_re: float = 4.2,
    n_si_im: float = 0.35,
    d_si: float = 30.0e-9,
    pol: str = "TE",
) -> tuple[float, float, float]:
    """80-dps python-flint acb verification of 2x2 transfer matrix."""
    arb, acb = flint.arb, flint.acb
    pi_a = arb.pi()
    lam_a = arb(str(lam))
    n0 = arb("1.44")
    ns = arb("1.46")
    k0 = 2 * pi_a / lam_a
    s_th = arb(str(k_um)) * arb("1e6") / k0

    def mat2(n_c: flint.acb, d_a: flint.arb) -> tuple[flint.acb, flint.acb, flint.acb, flint.acb]:
        kz = (n_c * n_c - acb(s_th * s_th)).sqrt()
        if kz.imag < 0:
            kz = -kz
        dl = acb(k0 * d_a) * kz
        eta = kz if pol == "TE" else (n_c * n_c) / kz
        cd, sd = dl.cos(), dl.sin()
        im = acb(0, 1)
        return (cd, -im * sd / eta, -im * eta * sd, cd)

    m00, m01, m10, m11 = acb(1), acb(0), acb(0), acb(1)
    nH_c, nL_c = acb(str(n_H)), acb(str(n_L))
    dH_a = arb(str(lam_B)) / (4 * arb(str(n_H)))
    dL_a = arb(str(lam_B)) / (4 * arb(str(n_L)))
    MH = mat2(nH_c, dH_a)
    ML = mat2(nL_c, dL_a)
    # Pair matrix
    P = (
        MH[0] * ML[0] + MH[1] * ML[2],
        MH[0] * ML[1] + MH[1] * ML[3],
        MH[2] * ML[0] + MH[3] * ML[2],
        MH[2] * ML[1] + MH[3] * ML[3],
    )
    for _ in range(n_pairs):
        m00, m01, m10, m11 = (
            m00 * P[0] + m01 * P[2],
            m00 * P[1] + m01 * P[3],
            m10 * P[0] + m11 * P[2],
            m10 * P[1] + m11 * P[3],
        )
    if d_si > 0:
        MS = mat2(acb(str(n_si_re), str(n_si_im)), arb(str(d_si)))
        m00, m01, m10, m11 = (
            m00 * MS[0] + m01 * MS[2],
            m00 * MS[1] + m01 * MS[3],
            m10 * MS[0] + m11 * MS[2],
            m10 * MS[1] + m11 * MS[3],
        )
    kz0 = (n0 * n0 - s_th * s_th).sqrt()
    kzs = (ns * ns - s_th * s_th).sqrt()
    eta0 = kz0 if pol == "TE" else (n0 * n0) / kz0
    etas = kzs if pol == "TE" else (ns * ns) / kzs
    B = m00 + m01 * acb(etas)
    C = m10 + m11 * acb(etas)
    den = acb(eta0) * B + C
    t = acb(2 * eta0) / den
    den_sq = den.real * den.real + den.imag * den.imag
    loss = (4 * eta0 * (B * C.conjugate()).real) / den_sq
    T = (etas / eta0) * (t.real * t.real + t.imag * t.imag)
    A = loss - T
    return float(loss), float(T), float(A)


def lam_and_theta(k_um: float) -> tuple[float, float]:
    k = k_um * 1.0e6
    th = math.asin(k / math.sqrt(k * k + KZ0 * KZ0))
    lam = LAM0 / math.sqrt(1.0 + (k / KZ0) ** 2)
    return lam, th


def main() -> None:
    out_path = Path("data/results_t2.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # 1. Baseline per-mirror loss implied by tau_cav = 300 ps
    rt_loss_baseline = 1.0 - math.exp(-T_RT / TAU_CAV)
    per_mirror_baseline = 0.5 * rt_loss_baseline

    # 2. Mirror 1 (550 nm, 20 pairs Ta2O5/SiO2 + 30 nm a-Si) angle+frequency dispersion
    ly_m1_a = dbr_layers(550.0e-9, 20, n_si=4.2 + 0.35j, d_si=30.0e-9)
    ly_m1_c = dbr_layers(550.0e-9, 20, n_si=3.99 + 0.028j, d_si=30.0e-9)
    k_grid = [0.0, 1.0, 1.5, 2.0, 2.5, 2.8, 3.0, 3.2, 3.5, 4.0, 4.5]
    m1_sweep = []
    max_arb_diff = 0.0
    for ku in k_grid:
        lam_k, th_k = lam_and_theta(ku)
        te_a = tmm_solve_np(lam_k, th_k, ly_m1_a, pol="TE", field_layer_idx=38)
        tm_a = tmm_solve_np(lam_k, th_k, ly_m1_a, pol="TM", field_layer_idx=38)
        te_c = tmm_solve_np(lam_k, th_k, ly_m1_c, pol="TE")
        tm_c = tmm_solve_np(lam_k, th_k, ly_m1_c, pol="TM")
        if ku in (0.0, 3.0, 4.5):
            for pol, np_res in [("TE", te_a), ("TM", tm_a)]:
                la, Ta, Aa = tmm_arb_loss(lam_k, ku, pol=pol)
                rel = abs(la - np_res["loss"]) / max(la, 1e-30)
                max_arb_diff = max(max_arb_diff, rel)
                assert rel < 1e-12, f"TMM Arb mismatch at k={ku} {pol}: {rel}"
        m1_sweep.append({
            "k_um_inv": ku,
            "lam_nm": lam_k * 1e9,
            "theta_dye_deg": math.degrees(th_k),
            "theta_air_deg": math.degrees(math.asin(N_DYE * math.sin(th_k))),
            "TE_aSi": te_a,
            "TM_aSi": tm_a,
            "TE_cSi_loss": te_c["loss"],
            "TM_cSi_loss": tm_c["loss"],
            "TE_cSi_A": te_c["A"],
            "TM_cSi_A": tm_c["A"],
        })

    # 3. Mirror 2 (dual stacked DBR: 570 nm top 20 pairs + 700 nm lower 20 pairs, no Si)
    ly_m2 = dbr_layers(570.0e-9, 20, d_si=0.0) + dbr_layers(700.0e-9, 20, d_si=0.0)
    m2_sweep = []
    for ku in [0.0, 2.0, 3.0, 4.0, 4.5]:
        lam_k, th_k = lam_and_theta(ku)
        te = tmm_solve_np(lam_k, th_k, ly_m2, pol="TE")
        tm = tmm_solve_np(lam_k, th_k, ly_m2, pol="TM")
        m2_sweep.append({"k_um_inv": ku, "lam_nm": lam_k * 1e9, "TE_loss": te["loss"], "TM_loss": tm["loss"]})

    # 4. Pair-count & Bragg-center sensitivity (check stopband width & edge proximity)
    pair_sens = []
    for Np in [15, 16, 18, 20]:
        ly_n = dbr_layers(550.0e-9, Np, n_si=4.2 + 0.35j, d_si=30.0e-9)
        row = {"N_pairs": Np}
        for ku in [0.0, 3.0, 4.5]:
            lam_k, th_k = lam_and_theta(ku)
            row[f"k{ku}_TE"] = tmm_solve_np(lam_k, th_k, ly_n, pol="TE")["loss"]
            row[f"k{ku}_TM"] = tmm_solve_np(lam_k, th_k, ly_n, pol="TM")["loss"]
        # Compute nominal R>99.99% bandwidth and R>99% stopband FWHM at normal incidence
        lams_nm = np.linspace(440.0, 680.0, 481)
        Rs = np.array([tmm_solve_np(lv * 1e-9, 0.0, ly_n, pol="TE")["R"] for lv in lams_nm])
        idx_9999 = np.where(Rs >= 0.9999)[0]
        idx_99 = np.where(Rs >= 0.99)[0]
        row["bw_9999_nm"] = float(lams_nm[idx_9999[-1]] - lams_nm[idx_9999[0]]) if len(idx_9999) else 0.0
        row["lam_lo_9999_nm"] = float(lams_nm[idx_9999[0]]) if len(idx_9999) else None
        row["lam_hi_9999_nm"] = float(lams_nm[idx_9999[-1]]) if len(idx_9999) else None
        row["bw_99_nm"] = float(lams_nm[idx_99[-1]] - lams_nm[idx_99[0]]) if len(idx_99) else 0.0
        pair_sens.append(row)

    # 5. Analytic quarter-wave stopband fractional width (4/pi)*arcsin((nH-nL)/(nH+nL))
    nH_a, nL_a = flint.arb("2.13"), flint.arb("1.46")
    sb_frac = (flint.arb(4) / flint.arb.pi()) * ((nH_a - nL_a) / (nH_a + nL_a)).asin()
    sb_width_550_nm = float(sb_frac * flint.arb("550"))

    # 6. Delamination air-gap void sweep: d_void in [0, 600] nm at layers 0, 5, 10, 15, 19
    lam3, th3 = lam_and_theta(3.0)
    void_sweep = []
    for lyr in [0, 5, 10, 15, 19]:
        d_grid = np.linspace(0.0, 600.0, 301)
        l0_arr, l3_te_arr, l3_tm_arr = [], [], []
        for dv in d_grid:
            ly_v = dbr_layers(550.0e-9, 20, void_d=dv * 1e-9, void_after_H_idx=lyr)
            l0_arr.append(tmm_solve_np(LAM0, 0.0, ly_v, pol="TE")["loss"])
            l3_te_arr.append(tmm_solve_np(lam3, th3, ly_v, pol="TE")["loss"])
            l3_tm_arr.append(tmm_solve_np(lam3, th3, ly_v, pol="TM")["loss"])
        l0_a = np.array(l0_arr)
        l3e_a = np.array(l3_te_arr)
        l3m_a = np.array(l3_tm_arr)
        # Subset 0..60 nm (experimental height range)
        mask60 = d_grid <= 60.0
        i3 = int(np.argmax(l3e_a))
        void_sweep.append({
            "layer_after_H_idx": lyr,
            "max_loss_k0_0_60nm": float(np.max(l0_a[mask60])),
            "max_loss_k3_TE_0_60nm": float(np.max(l3e_a[mask60])),
            "max_loss_k3_TM_0_60nm": float(np.max(l3m_a[mask60])),
            "max_loss_k0_0_600nm": float(np.max(l0_a)),
            "max_loss_k3_TE_0_600nm": float(np.max(l3e_a)),
            "max_loss_k3_TM_0_600nm": float(np.max(l3m_a)),
            "peak_void_k3_TE_nm": float(d_grid[i3]),
            "peak_ratio_k3_over_k0": float(l3e_a[i3] / max(l0_a[i3], 1e-30)),
        })

    # 7. Ratios summarizing DBR falsification
    m1_k0 = m1_sweep[0]
    m1_k3 = [r for r in m1_sweep if r["k_um_inv"] == 3.0][0]
    e_bot_k0 = m1_k0["TE_aSi"]["E_sq_at_layer"]
    summary = {
        "rt_loss_baseline": rt_loss_baseline,
        "per_mirror_baseline": per_mirror_baseline,
        "per_mirror_baseline_ppm": per_mirror_baseline * 1e6,
        "analytic_stopband_frac": float(sb_frac),
        "analytic_stopband_550_nm": sb_width_550_nm,
        "m1_k0_loss": m1_k0["TE_aSi"]["loss"],
        "m1_k3_TE_loss": m1_k3["TE_aSi"]["loss"],
        "m1_k3_TM_loss": m1_k3["TM_aSi"]["loss"],
        "m1_TE_k3_over_k0": m1_k3["TE_aSi"]["loss"] / m1_k0["TE_aSi"]["loss"],
        "m1_TM_k3_over_k0": m1_k3["TM_aSi"]["loss"] / m1_k0["TM_aSi"]["loss"],
        "m1_k3_max_over_baseline": max(m1_k3["TE_aSi"]["loss"], m1_k3["TM_aSi"]["loss"]) / per_mirror_baseline,
        "bot_Ta2O5_Esq_k0": e_bot_k0,
        "bot_Ta2O5_Esq_k3_TE_ratio": m1_k3["TE_aSi"]["E_sq_at_layer"] / e_bot_k0,
        "bot_Ta2O5_Esq_k3_TM_ratio": m1_k3["TM_aSi"]["E_sq_at_layer"] / e_bot_k0,
        "cSi_vs_aSi_A_k3_TE_ratio": m1_k3["TE_cSi_A"] / max(m1_k3["TE_aSi"]["A"], 1e-30),
        "max_tmm_arb_rel_diff": max_arb_diff,
    }

    result = {
        "schema": "pc-1567-t2/1",
        "parameters": {
            "lam0_nm": LAM0 * 1e9,
            "n_dye": N_DYE,
            "q": Q_MODE,
            "n_H_Ta2O5": 2.13,
            "n_L_SiO2": 1.46,
            "n_aSi": "4.2+0.35i",
            "n_cSi": "3.99+0.028i",
            "d_Si_nm": 30.0,
            "n_sub": 1.46,
        },
        "summary": summary,
        "m1_sweep": m1_sweep,
        "m2_sweep": m2_sweep,
        "pair_sensitivity": pair_sens,
        "void_sweep": void_sweep,
    }
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T2_OK baseline={summary['per_mirror_baseline_ppm']:.2f}ppm "
          f"m1_k3_TE/k0={summary['m1_TE_k3_over_k0']:.3f} m1_k3_TM/k0={summary['m1_TM_k3_over_k0']:.3f} "
          f"arb_diff={max_arb_diff:.2e} sb_550={sb_width_550_nm:.2f}nm")


if __name__ == "__main__":
    main()
