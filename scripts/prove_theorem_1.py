#!/usr/bin/env python3
"""Theorem 1: Exact non-paraxial microcavity dispersion, Eq. (S1) calibration,
wall-encounter kinematics, and adiabatic q -> q +/- 1 mode-coupling bound for PC-1567.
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


def arb_str(x: flint.arb, digits: int = 18) -> str:
    return mp.nstr(mp.mpf(x.str(digits + 8, radius=False)), digits)


def main() -> None:
    out_path = Path("data/results_t1.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # --- 1. SymPy symbolic derivation of exact dispersion + higher-order terms ---
    hbar_s, c_s, n_s, q_s, D0_s = sp.symbols("hbar c n_tilde q D0", positive=True)
    k_s, dD_s = sp.symbols("k dD", real=True)
    m_s = sp.pi * hbar_s * q_s * n_s / (D0_s * c_s)
    kz_s = sp.pi * q_s / (D0_s - dD_s)
    kz0_s = sp.pi * q_s / D0_s
    E_exact = hbar_s * c_s / n_s * sp.sqrt(k_s**2 + kz_s**2)

    # Series in k^2 and dD/D0
    eps_k, eps_d = sp.symbols("eps_k eps_d", real=True)
    E_scaled = E_exact.subs({k_s: eps_k * kz0_s, dD_s: eps_d * D0_s})
    E_rest = m_s * (c_s / n_s) ** 2
    ratio = sp.simplify(E_scaled / E_rest)
    # Taylor expand to order eps_k^4 and eps_d^2
    s_k = sp.series(ratio.subs(eps_d, 0), eps_k, 0, 6).removeO()
    s_d = sp.series(ratio.subs(eps_k, 0), eps_d, 0, 4).removeO()
    # Cross term coefficient of eps_k^2 * eps_d
    cross_series = sp.series(sp.series(ratio, eps_k, 0, 4).removeO(), eps_d, 0, 3).removeO()
    cross_coeff = sp.simplify(sp.diff(cross_series, eps_k, 2, eps_d, 1) / 2)

    assert sp.simplify(s_k - (1 + eps_k**2 / 2 - eps_k**4 / 8)) == 0
    assert sp.simplify(s_d - (1 + eps_d + eps_d**2 + eps_d**3)) == 0
    assert sp.simplify(cross_coeff - sp.Rational(-1, 2)) == 0

    # Verify printed Eq. (S1) potential coefficient equals m*(c/n)^2*(dD/D0)
    V_s1 = (c_s / n_s) ** 3 * m_s**2 / (sp.pi * hbar_s * q_s) * dD_s
    V_lin = E_rest * dD_s / D0_s
    assert sp.simplify(V_s1 - V_lin) == 0

    # Verify effective photon mass equivalence m = 2*pi*hbar*n^2/(c*lam0)
    lam0_s = 2 * n_s * D0_s / q_s
    m_lam = 2 * sp.pi * hbar_s * n_s**2 / (c_s * lam0_s)
    assert sp.simplify(m_s - m_lam) == 0

    # Verify non-adiabatic longitudinal mode overlap integral:
    # phi_q(z; D) = sqrt(2/D) * sin(q*pi*z/D), compute <q+1 | d_D | q> * D
    z_s, D_s = sp.symbols("z D", positive=True)
    qi, qj = sp.symbols("qi qj", integer=True, positive=True)
    xi = sp.symbols("xi", real=True)  # xi = z/D in [0, 1]
    # Exact analytical evaluation for explicit mode numbers q=7 -> q+1=8 and q-1=6
    ov_results = {}
    for q_val in [7, 8, 11]:
        u_q = sp.sqrt(2 / D_s) * sp.sin(q_val * sp.pi * z_s / D_s)
        for dq in [-1, 1]:
            qp = q_val + dq
            u_qp = sp.sqrt(2 / D_s) * sp.sin(qp * sp.pi * z_s / D_s)
            integrand = sp.simplify(u_qp * sp.diff(u_q, D_s))
            val = sp.simplify(sp.integrate(integrand, (z_s, 0, D_s)) * D_s)
            formula = (-1) ** (q_val + qp) * sp.Rational(2 * q_val * qp, qp**2 - q_val**2)
            assert sp.simplify(val - formula) == 0, f"Mismatch {q_val}->{qp}: {val} vs {formula}"
            # Antisymmetry check: <q'|D d_D|q> = -<q|D d_D|q'>
            u_q_rev = sp.sqrt(2 / D_s) * sp.sin(qp * sp.pi * z_s / D_s)
            u_qp_rev = sp.sqrt(2 / D_s) * sp.sin(q_val * sp.pi * z_s / D_s)
            val_rev = sp.simplify(sp.integrate(sp.simplify(u_qp_rev * sp.diff(u_q_rev, D_s)), (z_s, 0, D_s)) * D_s)
            assert sp.simplify(val + val_rev) == 0, f"Antisymmetry failed {q_val}->{qp}"
            ov_results[f"q{q_val}_to_q{qp}"] = float(val)

    # Verify exact ratio identity: |<q+1|D d_D|q>| = 2*q*(q+1)/(2*q+1)
    q_sym = sp.symbols("q_sym", positive=True)
    assert sp.simplify(2 * q_sym * (q_sym + 1) / ((q_sym + 1) ** 2 - q_sym**2) - 2 * q_sym * (q_sym + 1) / (2 * q_sym + 1)) == 0

    # --- 2. 80-dps python-flint Arb numerical certification ---
    arb = flint.arb
    pi_a = arb.pi()
    h_a = arb("6.62607015e-34")
    hbar_a = h_a / (2 * pi_a)
    c_a = arb("299792458")
    kB_a = arb("1.380649e-23")
    eV_a = arb("1.602176634e-19")
    T_a = arb("300")
    lam0_a = arb("583e-9")
    n_a = arb("1.44")
    q_a = arb("7")

    D0_a = q_a * lam0_a / (2 * n_a)
    m_a = pi_a * hbar_a * q_a * n_a / (D0_a * c_a)
    m_alt = 2 * pi_a * hbar_a * n_a**2 / (c_a * lam0_a)
    m_err = abs(m_a - m_alt) / m_a
    assert float(m_err.upper()) < 1e-78

    E_rest_a = m_a * (c_a / n_a) ** 2
    nu_c_a = E_rest_a / h_a
    kBT_a = kB_a * T_a
    kBT_THz_a = kBT_a / h_a * arb("1e-12")
    alpha_V_a = E_rest_a / D0_a  # J/m
    dD_per_kBT_a = kBT_a / alpha_V_a
    kz0_a = pi_a * q_a / D0_a
    fsr_a = c_a / (2 * n_a * D0_a)
    omega_fsr_a = 2 * pi_a * fsr_a
    t_rt_a = 2 * n_a * D0_a / c_a

    # Evaluate exact dispersion, paraxial, and anharmonic terms at k=3.0 um^-1 and dD={15,25,35,45,60} nm
    k3_a = arb("3.0e6")
    E_k3_par_a = hbar_a**2 * k3_a**2 / (2 * m_a)
    E_k3_ex_a = hbar_a * c_a / n_a * (k3_a**2 + kz0_a**2).sqrt() - E_rest_a
    nonparax_rel_a = (E_k3_ex_a - E_k3_par_a) / E_k3_par_a
    lam_k3_a = c_a / (nu_c_a + E_k3_ex_a / h_a)
    th_dye_k3_a = (k3_a / (k3_a**2 + kz0_a**2).sqrt()).asin()
    th_air_k3_a = (n_a * (k3_a / (k3_a**2 + kz0_a**2).sqrt())).asin()
    k_NA_a = arb("0.42") * 2 * pi_a / lam0_a

    # Check exact nonparaxial vs series match at k=3 um^-1
    eps_k3 = k3_a / kz0_a
    E_k3_o4 = E_k3_par_a * (1 - eps_k3**2 / 4)
    o4_rel_err = abs(E_k3_ex_a - E_k3_o4) / E_k3_par_a
    assert float(o4_rel_err.upper()) < 1e-3

    # Calibration points
    dD_25_a = arb("25e-9")
    V_25_a = alpha_V_a * dD_25_a
    k_25_a = (2 * m_a * V_25_a).sqrt() / hbar_a
    V_1p4_a = arb("1.4") * kBT_a
    dD_1p4_a = V_1p4_a / alpha_V_a
    k_1p4_a = (2 * m_a * V_1p4_a).sqrt() / hbar_a
    dD_k3_a = E_k3_par_a / alpha_V_a

    # Anharmonicity & cross-term checks
    anharm_table = []
    w_10_90_a = arb("3.7e-6")
    # 0.5*(1 + erf(x/(sqrt(2)*sigma))): 0.1->0.9 spans 2*sqrt(2)*erfinv(0.8)*sigma
    erfinv_08 = mp.erfinv(mp.mpf("0.8"))
    sigma_w_a = w_10_90_a / arb(mp.nstr(2 * mp.sqrt(2) * erfinv_08, 70))
    v_perp_k3_a = hbar_a * k3_a / m_a
    tau_w_a = sigma_w_a / v_perp_k3_a
    adiab_phase_a = omega_fsr_a * tau_w_a
    # Fourier-suppressed smooth-wall Landau-Zener factor exp(-(omega_fsr * tau_w)^2)
    log10_supp = -(adiab_phase_a**2) / arb(10).log()

    for dD_nm in [15, 25, 30, 35, 45, 50, 60]:
        dD_a = arb(str(dD_nm)) * arb("1e-9")
        eps_d_a = dD_a / D0_a
        V_lin_a = alpha_V_a * dD_a
        V_ex_a = E_rest_a * (1 / (1 - eps_d_a) - 1)
        cross_rel_a = -eps_d_a  # -(hbar^2 k^2 / 2m)*(dD/D0) / (hbar^2 k^2 / 2m)
        max_slope_a = dD_a / ((2 * pi_a).sqrt() * sigma_w_a)
        # Non-adiabatic off-diagonal matrix element |<q+1|H|q>| = hbar * v_perp * |<q+1|d_D|q>| * max_slope
        ov_78 = arb("112") / arb("15")  # 2*7*8/15
        H_off_a = hbar_a * v_perp_k3_a * (max_slope_a / D0_a) * ov_78
        ratio_fsr_a = H_off_a / (h_a * fsr_a)
        anharm_table.append({
            "dD_nm": dD_nm,
            "V_lin_kBT": float(V_lin_a / kBT_a),
            "V_exact_kBT": float(V_ex_a / kBT_a),
            "anharmonic_shift_pct": float((V_ex_a - V_lin_a) / V_lin_a * 100),
            "kinetic_cross_shift_pct": float(cross_rel_a * 100),
            "k_bar_um_inv": float((2 * m_a * V_lin_a).sqrt() / hbar_a * arb("1e-6")),
            "k_bar_exact_um_inv": float((2 * m_a * V_ex_a).sqrt() / hbar_a * arb("1e-6")),
            "max_slope_mrad": float(max_slope_a * arb("1e3")),
            "max_slope_deg": float(max_slope_a * arb("180") / pi_a),
            "H_q_qp1_GHz": float(H_off_a / h_a * arb("1e-9")),
            "H_q_qp1_over_FSR": float(ratio_fsr_a),
        })

    # Kinematics table across box sizes L = {20, 40, 90} um at k = 3.0 um^-1
    kinematics = []
    tau_cav_a = arb("300e-12")
    tau_abs_a = arb("50e-12")
    for L_um in [20, 40, 90]:
        L_a = arb(str(L_um)) * arb("1e-6")
        t_transit_a = L_a / v_perp_k3_a
        kinematics.append({
            "L_um": L_um,
            "t_transit_ps": float(t_transit_a * arb("1e12")),
            "bounces_per_50ps": float(tau_abs_a / t_transit_a),
            "bounces_per_300ps": float(tau_cav_a / t_transit_a),
            "dwell_in_3p7um_wall_fs": float((w_10_90_a / v_perp_k3_a) * arb("1e15")),
            "axial_rt_per_wall_hit": float((w_10_90_a / v_perp_k3_a) / t_rt_a),
        })

    # Sharp-crack characteristic width where adiabaticity parameter omega_FSR * a / v_perp = 1
    a_crit_a = v_perp_k3_a / omega_fsr_a

    # Also compute ground-state box energies E_{1,1}/h = pi*hbar/(2*m*L^2) and N_c Eq. (S3)
    E11_22 = float(pi_a * hbar_a / (2 * m_a * arb("22e-6") ** 2) * arb("1e-9"))
    E11_36 = float(pi_a * hbar_a / (2 * m_a * arb("36e-6") ** 2) * arb("1e-9"))
    lam_th_a = 2 * pi_a * hbar_a / (2 * pi_a * m_a * kBT_a).sqrt()

    result = {
        "schema": "pc-1567-t1/1",
        "symbolic_identities": {
            "paraxial_series_k": "1 + (1/2)*eps_k^2 - (1/8)*eps_k^4",
            "elevation_series_d": "1 + eps_d + eps_d^2 + eps_d^3",
            "cross_coeff_eps_k2_eps_d": "-1/2",
            "eq_s1_verified": True,
            "mass_equivalence_verified": True,
            "overlap_integrals_D_dD": ov_results,
        },
        "arb_80dps": {
            "D0_um": arb_str(D0_a * arb("1e6")),
            "m_kg": arb_str(m_a),
            "m_alt_rel_err": float(m_err.upper()),
            "nu_c_THz": arb_str(nu_c_a * arb("1e-12")),
            "kBT_over_h_THz": arb_str(kBT_THz_a),
            "kBT_eV": arb_str(kBT_a / eV_a),
            "dD_per_kBT_nm": arb_str(dD_per_kBT_a * arb("1e9")),
            "V_25nm_kBT": arb_str(V_25_a / kBT_a),
            "k_25nm_um_inv": arb_str(k_25_a * arb("1e-6")),
            "dD_1p4kBT_nm": arb_str(dD_1p4_a * arb("1e9")),
            "k_1p4kBT_um_inv": arb_str(k_1p4_a * arb("1e-6")),
            "dD_k3_nm": arb_str(dD_k3_a * arb("1e9")),
            "E_k3_paraxial_THz": arb_str(E_k3_par_a / h_a * arb("1e-12")),
            "E_k3_exact_THz": arb_str(E_k3_ex_a / h_a * arb("1e-12")),
            "nonparaxial_shift_pct_at_k3": arb_str(nonparax_rel_a * arb("100")),
            "o4_series_rel_err_at_k3": float(o4_rel_err.upper()),
            "lam_k3_nm": arb_str(lam_k3_a * arb("1e9")),
            "theta_dye_k3_deg": arb_str(th_dye_k3_a * arb("180") / pi_a),
            "theta_air_k3_deg": arb_str(th_air_k3_a * arb("180") / pi_a),
            "k_NA_um_inv": arb_str(k_NA_a * arb("1e-6")),
            "kz0_um_inv": arb_str(kz0_a * arb("1e-6")),
            "FSR_THz": arb_str(fsr_a * arb("1e-12")),
            "t_rt_fs": arb_str(t_rt_a * arb("1e15")),
            "v_perp_k3_m_s": arb_str(v_perp_k3_a),
            "sigma_w_um": arb_str(sigma_w_a * arb("1e6")),
            "tau_w_fs": arb_str(tau_w_a * arb("1e15")),
            "adiabatic_phase_omega_FSR_tau_w": arb_str(adiab_phase_a),
            "log10_smooth_wall_LZ_suppression": arb_str(log10_supp),
            "sharp_defect_crit_width_nm": arb_str(a_crit_a * arb("1e9")),
            "lambda_thermal_um": arb_str(lam_th_a * arb("1e6")),
            "E11_L22_GHz": E11_22,
            "E11_L36_GHz": E11_36,
        },
        "anharmonic_and_coupling": anharm_table,
        "kinematics_by_L": kinematics,
    }
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T1_OK D0={result['arb_80dps']['D0_um'][:8]}um m={result['arb_80dps']['m_kg'][:11]} "
          f"k25={result['arb_80dps']['k_25nm_um_inv'][:8]} adiab={result['arb_80dps']['adiabatic_phase_omega_FSR_tau_w'][:7]} "
          f"a_crit={result['arb_80dps']['sharp_defect_crit_width_nm'][:7]}nm")


if __name__ == "__main__":
    main()
