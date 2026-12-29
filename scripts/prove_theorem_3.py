#!/usr/bin/env python3
"""Theorem 3: Exact analytical turning-point pinning law separating
height-gated loss, slope-gated loss (erf & tanh asymptotic collapse),
conservative barrier scaling, WKB penetration tail, and q-scaling discriminants.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80


def main() -> None:
    out_path = Path("data/results_t3.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # --- 1. SymPy symbolic proofs ---
    u, r = sp.symbols("u r", real=True)
    dm, dc, s = sp.symbols("dm dc s", positive=True)

    # (a) Self-similar erf wall: f(u) = (1 + erf(u))/2, u = x / (sqrt(2)*sigma)
    f_erf = sp.Rational(1, 2) * (1 + sp.erf(u))
    fp_erf = sp.simplify(sp.diff(f_erf, u))
    assert sp.simplify(fp_erf - sp.exp(-u**2) / sp.sqrt(sp.pi)) == 0
    # Peak slope occurs at u = 0 with value 1/sqrt(pi)
    assert sp.simplify(sp.diff(fp_erf, u).subs(u, 0)) == 0
    assert sp.simplify(sp.diff(fp_erf, u, 2).subs(u, 0) + 2 / sp.sqrt(sp.pi)) == 0

    # For dm > dc, slope threshold fp_erf(u) = (dc/dm)/sqrt(pi) has exact root u_- = -sqrt(ln(dm/dc))
    u_minus = -sp.sqrt(sp.log(dm / dc))
    assert sp.simplify(fp_erf.subs(u, u_minus) - dc / (dm * sp.sqrt(sp.pi))) == 0
    # Resulting turning-point elevation ratio h_slope / dc = (dm/dc) * (1/2) * erfc(sqrt(ln(dm/dc)))
    # Check asymptotic expansion of erfc(z) ~ exp(-z^2)/(sqrt(pi)*z) => h_slope/dc -> 1/(2*sqrt(pi*ln(dm/dc))) -> 0!
    z_sym = sp.symbols("z", positive=True)
    erfc_asym = sp.exp(-z_sym**2) / (sp.sqrt(sp.pi) * z_sym)
    ratio_asym = sp.simplify(sp.Rational(1, 2) * (dm / dc) * erfc_asym.subs(z_sym, sp.sqrt(sp.log(dm / dc))))
    expected_asym = 1 / (2 * sp.sqrt(sp.pi * sp.log(dm / dc)))
    assert sp.simplify(ratio_asym - expected_asym) == 0

    # (b) Self-similar tanh wall: g(u) = (1 + tanh(u))/2, g'(u) = (1/2)*sech^2(u) = 2*g*(1-g)
    g_val = sp.symbols("g_val", positive=True)
    g_tanh = sp.Rational(1, 2) * (1 + sp.tanh(u))
    gp_tanh = sp.simplify(sp.diff(g_tanh, u) - 2 * g_tanh * (1 - g_tanh))
    assert gp_tanh == 0
    # Peak slope of tanh wall is 1/2 at g=1/2; slope threshold 2*g*(1-g) = (1/2)*(dc/dm) => quadratic:
    sols = sp.solve(2 * g_val * (1 - g_val) - sp.Rational(1, 2) * dc / dm, g_val)
    g_low = [sol for sol in sols if sol.subs({dm: 4, dc: 1}) < sp.Rational(1, 2)][0]
    h_tanh_ratio = sp.simplify((dm / dc) * g_low)
    lim_tanh = sp.limit(h_tanh_ratio, dm, sp.oo)
    assert sp.simplify(lim_tanh - sp.Rational(1, 4)) == 0, f"tanh limit mismatch: {lim_tanh}"
    # At dm = dc, h_tanh_ratio = 1/2 (inflection point is at half height!)
    assert sp.simplify(h_tanh_ratio.subs(dm, dc) - sp.Rational(1, 2)) == 0

    # (c) q-scaling discriminant theorem:
    hbar_s, c_s, n_s, q_s, lam0_s, dDc_s, Vc_s = sp.symbols("hbar c n_tilde q lam0 dDc Vc", positive=True)
    D0_q = q_s * lam0_s / (2 * n_s)
    m_q = sp.pi * hbar_s * q_s * n_s / (D0_q * c_s)
    # m_q is independent of q!
    assert sp.simplify(sp.diff(m_q, q_s)) == 0
    V_height = m_q * (c_s / n_s) ** 2 * dDc_s / D0_q
    k_height_sq = sp.simplify(2 * m_q * V_height / hbar_s**2)
    k_height_exp = sp.simplify(q_s * sp.diff(sp.sqrt(k_height_sq), q_s) / sp.sqrt(k_height_sq))
    assert k_height_exp == sp.Rational(-1, 2)
    V_height_exp = sp.simplify(q_s * sp.diff(V_height, q_s) / V_height)
    assert V_height_exp == -1
    k_energy_sq = sp.simplify(2 * m_q * Vc_s / hbar_s**2)
    k_energy_exp = sp.simplify(q_s * sp.diff(sp.sqrt(k_energy_sq), q_s) / sp.sqrt(k_energy_sq))
    assert k_energy_exp == 0

    # --- 2. 80-dps mpmath / Arb quantitative evaluation ---
    h_mp = mp.mpf("6.62607015e-34")
    hbar_mp = h_mp / (2 * mp.pi)
    c_mp = mp.mpf("299792458")
    kB_mp = mp.mpf("1.380649e-23")
    T_mp = mp.mpf("300")
    lam0_mp = mp.mpf("583e-9")
    n_mp = mp.mpf("1.44")
    q_mp = mp.mpf("7")
    D0_mp = q_mp * lam0_mp / (2 * n_mp)
    m_mp = mp.pi * hbar_mp * q_mp * n_mp / (D0_mp * c_mp)
    alpha_V_mp = m_mp * (c_mp / n_mp) ** 2 / D0_mp
    w_10_90_mp = mp.mpf("3.7e-6")
    sigma_w_mp = w_10_90_mp / (2 * mp.sqrt(2) * mp.erfinv(mp.mpf("0.8")))
    dDc_nm = mp.mpf("25")
    dDc_mp = dDc_nm * mp.mpf("1e-9")
    k_c_mp = mp.sqrt(2 * m_mp * alpha_V_mp * dDc_mp) / hbar_mp

    def k_from_dD_nm(h_nm: mp.mpf) -> mp.mpf:
        return mp.sqrt(2 * m_mp * alpha_V_mp * h_nm * mp.mpf("1e-9")) / hbar_mp * mp.mpf("1e-6")

    def wkb_action_to_dc(k_um: float, dD_max_nm: float, dD_c_nm: float = 25.0) -> float:
        """Exact WKB tunneling exponent 2*integral_{x_tp}^{x_c} sqrt(2m(V(x)-E))/hbar dx."""
        if dD_max_nm <= dD_c_nm:
            return float("inf")
        k_val = mp.mpf(str(k_um)) * mp.mpf("1e6")
        E_val = hbar_mp**2 * k_val**2 / (2 * m_mp)
        dD_tp_nm = float(E_val / alpha_V_mp * mp.mpf("1e9"))
        if dD_tp_nm >= dD_c_nm:
            return 0.0
        # Invert (dm/2)*(1 + erf(u)) = h  => u = erfinv(2*h/dm - 1), x = sqrt(2)*sigma_w*u
        u_tp = mp.erfinv(2 * mp.mpf(str(dD_tp_nm)) / mp.mpf(str(dD_max_nm)) - 1)
        u_c = mp.erfinv(2 * mp.mpf(str(dD_c_nm)) / mp.mpf(str(dD_max_nm)) - 1)
        def integrand(uv: mp.mpf) -> mp.mpf:
            V_u = alpha_V_mp * mp.mpf(str(dD_max_nm)) * mp.mpf("1e-9") * mp.mpf("0.5") * (1 + mp.erf(uv))
            diff = V_u - E_val
            return mp.sqrt(2 * m_mp * diff) / hbar_mp if diff > 0 else mp.mpf(0)
        return float(2 * mp.sqrt(2) * sigma_w_mp * mp.quad(integrand, [u_tp, u_c]))

    # Table comparing conservative, height-gated, slope-gated (erf & tanh) across dD_max = 15..60 nm
    profiles = []
    for dm_nm in [15, 20, 23, 25, 27, 30, 35, 40, 45, 50, 60]:
        dm_mp = mp.mpf(str(dm_nm))
        k_bar = float(k_from_dD_nm(dm_mp))
        if dm_mp < dDc_nm:
            k_height = None
            k_slope_erf = None
            k_slope_tanh = None
            h_slope_erf_nm = None
            h_slope_tanh_nm = None
            k_wkb_1 = None
        else:
            k_height = float(k_c_mp * mp.mpf("1e-6"))
            z = mp.sqrt(mp.log(dm_mp / dDc_nm))
            h_erf = dm_mp * mp.mpf("0.5") * mp.erfc(z)
            h_tanh = dm_mp * mp.mpf("0.5") * (1 - mp.sqrt(1 - dDc_nm / dm_mp))
            h_slope_erf_nm = float(h_erf)
            h_slope_tanh_nm = float(h_tanh)
            k_slope_erf = float(k_from_dD_nm(h_erf))
            k_slope_tanh = float(k_from_dD_nm(h_tanh))
            # Check exact WKB suppression exp(-S) at k = 2.75 um^-1
            k_wkb_1 = float(mp.exp(-wkb_action_to_dc(2.75, float(dm_nm), 25.0)))
        profiles.append({
            "dD_max_nm": dm_nm,
            "k_bar_um_inv": k_bar,
            "k_height_tp_um_inv": k_height,
            "h_slope_erf_nm": h_slope_erf_nm,
            "k_slope_erf_um_inv": k_slope_erf,
            "h_slope_tanh_nm": h_slope_tanh_nm,
            "k_slope_tanh_um_inv": k_slope_tanh,
            "wkb_tunnel_prob_at_2p75": k_wkb_1,
        })

    # Verify erf asymptotic formula accuracy at large ratio dm/dc = 100
    dm_big = mp.mpf("2500")
    exact_big = float(dm_big * mp.mpf("0.5") * mp.erfc(mp.sqrt(mp.log(dm_big / dDc_nm))) / dDc_nm)
    asym_big = float(1 / (2 * mp.sqrt(mp.pi * mp.log(dm_big / dDc_nm))))
    assert exact_big < asym_big and (asym_big - exact_big) / asym_big < 0.12

    # WKB turning-point penetration curve for dD_max = 40 nm
    wkb_curve_40 = []
    for ku in [2.3, 2.5, 2.6, 2.7, 2.75, 2.8, 2.85, 2.9, 2.915]:
        S = wkb_action_to_dc(ku, 40.0, 25.0)
        wkb_curve_40.append({"k_um_inv": ku, "S_wkb": S, "exp_minus_S": math.exp(-S) if S < 700 else 0.0})

    # Cross-paper q-scaling check: Kurtscheid 2020 (q=11), Kleebank 2025/26 (q=8), Busley 2022 (q=7)
    cross_paper = []
    for name, qq, lam_nm, dD_nm_obs in [
        ("Kurtscheid2020_loss_onset", 11, 586.0, 18.0),
        ("Kurtscheid2020_doublewell", 11, 586.0, 15.0),
        ("Busley2022_cutoff_onset", 7, 583.0, 25.0),
        ("Kleebank2025_box_depth", 8, 583.0, 27.0),
    ]:
        D_q = mp.mpf(str(qq)) * mp.mpf(str(lam_nm)) * mp.mpf("1e-9") / (2 * n_mp)
        m_q_v = mp.pi * hbar_mp * mp.mpf(str(qq)) * n_mp / (D_q * c_mp)
        V_q = m_q_v * (c_mp / n_mp) ** 2 * mp.mpf(str(dD_nm_obs)) * mp.mpf("1e-9") / D_q
        k_q = mp.sqrt(2 * m_q_v * V_q) / hbar_mp * mp.mpf("1e-6")
        cross_paper.append({
            "case": name,
            "q": qq,
            "lam_nm": lam_nm,
            "D0_um": float(D_q * mp.mpf("1e6")),
            "dD_nm": dD_nm_obs,
            "dD_over_D0_pct": float(mp.mpf(str(dD_nm_obs)) * mp.mpf("1e-9") / D_q * 100),
            "V_kBT": float(V_q / (kB_mp * T_mp)),
            "k_um_inv": float(k_q),
        })

    # Compute exact spread ratios between Kurtscheid loss onset (18 nm, q=11) and Busley cutoff (25 nm, q=7)
    kc = cross_paper[0]
    bc = cross_paper[2]
    kl = cross_paper[3]
    summary = {
        "k_bar_25_to_60_gain_pct": (profiles[-1]["k_bar_um_inv"] / profiles[3]["k_bar_um_inv"] - 1.0) * 100.0,
        "k_height_25_to_60_drift_pct": 0.0,
        "k_slope_erf_25_to_60_drop_pct": (profiles[-1]["k_slope_erf_um_inv"] / profiles[3]["k_slope_erf_um_inv"] - 1.0) * 100.0,
        "k_slope_tanh_25_to_60_drop_pct": (profiles[-1]["k_slope_tanh_um_inv"] / profiles[3]["k_slope_tanh_um_inv"] - 1.0) * 100.0,
        "k_slope_erf_at_25_nm": profiles[3]["k_slope_erf_um_inv"],
        "k_slope_erf_at_60_nm": profiles[-1]["k_slope_erf_um_inv"],
        "k_slope_tanh_at_25_nm": profiles[3]["k_slope_tanh_um_inv"],
        "k_slope_tanh_at_60_nm": profiles[-1]["k_slope_tanh_um_inv"],
        "k_c_height_um_inv": float(k_c_mp * mp.mpf("1e-6")),
        "erf_asym_check_dm_2500nm": {"exact_ratio": exact_big, "asym_ratio": asym_big},
        "cross_paper_busley_over_kurtscheid_dD": bc["dD_nm"] / kc["dD_nm"],
        "cross_paper_busley_over_kurtscheid_V": bc["V_kBT"] / kc["V_kBT"],
        "cross_paper_busley_over_kurtscheid_k": bc["k_um_inv"] / kc["k_um_inv"],
        "cross_paper_kleebank_over_busley_dD_over_D0": kl["dD_over_D0_pct"] / bc["dD_over_D0_pct"],
    }

    result = {
        "schema": "pc-1567-t3/1",
        "symbolic_theorems": {
            "erf_slope_root": "u_- = -sqrt(ln(dm/dc))",
            "erf_slope_asymptotic_ratio": "1/(2*sqrt(pi*ln(dm/dc))) -> 0",
            "tanh_slope_limit_ratio": "1/4",
            "tanh_slope_onset_ratio_at_dm_eq_dc": "1/2",
            "q_exponent_height_threshold_k": "-1/2",
            "q_exponent_height_threshold_V": "-1",
            "q_exponent_energy_threshold_k": "0",
        },
        "summary": summary,
        "profiles": profiles,
        "wkb_curve_40nm": wkb_curve_40,
        "cross_paper_scaling": cross_paper,
    }
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T3_OK k_c={summary['k_c_height_um_inv']:.4f} bar_gain={summary['k_bar_25_to_60_gain_pct']:.1f}% "
          f"erf_drop={summary['k_slope_erf_25_to_60_drop_pct']:.1f}% tanh_drop={summary['k_slope_tanh_25_to_60_drop_pct']:.1f}% "
          f"dD_ratio={summary['cross_paper_busley_over_kurtscheid_dD']:.2f} V_ratio={summary['cross_paper_busley_over_kurtscheid_V']:.2f}")


if __name__ == "__main__":
    main()
