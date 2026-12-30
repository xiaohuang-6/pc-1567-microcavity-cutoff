#!/usr/bin/env python3
"""Independent verification harness for PC-1567.
Refuses python -O / PYTHONOPTIMIZE=1 so assertions can never be stripped.
Zero hardcoded booleans for audit claims: every check re-evaluates numerical relations.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    print("REFUSED: verification refuses python -O / PYTHONOPTIMIZE=1 (assertions required).", file=sys.stderr)
    sys.exit(2)


def rel_err(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-30)


def check_manifest(repo: Path) -> int:
    mpath = repo / "manifest.json"
    if not mpath.exists():
        raise AssertionError("manifest.json missing")
    data = json.loads(mpath.read_text(encoding="utf-8"))
    if data.get("schema") != "pc-manifest/1":
        raise AssertionError(f"bad manifest schema: {data.get('schema')}")
    if data.get("problem") != "PC-001567":
        raise AssertionError(f"bad manifest problem: {data.get('problem')}")
    files = data.get("files") or {}
    if not isinstance(files, dict) or len(files) < 15:
        raise AssertionError(f"manifest too small: {len(files)}")
    for rel, meta in sorted(files.items()):
        p = repo / rel
        if not p.is_file():
            raise AssertionError(f"manifest missing file: {rel}")
        raw = p.read_bytes()
        if len(raw) != meta["bytes"]:
            raise AssertionError(f"manifest size mismatch: {rel}")
        if hashlib.sha256(raw).hexdigest() != meta["sha256"]:
            raise AssertionError(f"manifest sha256 mismatch: {rel}")
    return len(files)


def run_cpp_crosscheck(repo: Path) -> dict[str, dict[str, float]]:
    src = repo / "cpp" / "crosscheck.cpp"
    if not src.is_file():
        raise AssertionError("cpp/crosscheck.cpp missing")
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "pc1567_cc"
        comp = subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(exe)],
            capture_output=True,
            text=True,
            check=False,
        )
        if comp.returncode != 0:
            raise AssertionError(f"C++17 compile failed: {comp.stderr}")
        run = subprocess.run([str(exe)], capture_output=True, text=True, check=False)
        if run.returncode != 0:
            raise AssertionError(f"C++17 run failed: {run.stderr}")
        return json.loads(run.stdout)


def verify_bundle(
    t1: dict,
    t2: dict,
    t3: dict,
    t4: dict,
    t5: dict,
    aud: dict,
    cpp: dict,
    check_manifest_flag: bool = True,
    run_cpp_live: bool = False,
    repo: Path = Path("."),
) -> dict[str, object]:
    # Schema checks
    if t1.get("schema") != "pc-1567-t1/1":
        raise AssertionError("bad T1 schema")
    if t2.get("schema") != "pc-1567-t2/1":
        raise AssertionError("bad T2 schema")
    if t3.get("schema") != "pc-1567-t3/1":
        raise AssertionError("bad T3 schema")
    if t4.get("schema") != "pc-1567-t4/1":
        raise AssertionError("bad T4 schema")
    if t5.get("schema") != "pc-1567-t5/1":
        raise AssertionError("bad T5 schema")
    if aud.get("schema") != "pc-1567-audit/1":
        raise AssertionError("bad audit schema")

    # Optional live C++17 compile + run
    if run_cpp_live:
        live = run_cpp_crosscheck(repo)
        for sec in ("t1", "t2", "t3", "t4", "t5"):
            for k, v in cpp[sec].items():
                if rel_err(live[sec][k], v) > 1e-13:
                    raise AssertionError(f"live C++ mismatch {sec}.{k}: {live[sec][k]} vs {v}")

    # --- Theorem 1 checks ---
    sym1 = t1["symbolic_identities"]
    if not sym1.get("eq_s1_verified") or not sym1.get("mass_equivalence_verified"):
        raise AssertionError("T1 symbolic identity failed")
    if sym1.get("cross_coeff_eps_k2_eps_d") != "-1/2":
        raise AssertionError("T1 cross coefficient wrong")
    a1 = t1["arb_80dps"]
    if float(a1["m_alt_rel_err"]) > 1e-75:
        raise AssertionError("T1 mass Arb identity loose")
    if float(a1["o4_series_rel_err_at_k3"]) > 1e-3:
        raise AssertionError("T1 O(k^4) series error too large")
    if not (2.85 < float(a1["k_25nm_um_inv"]) < 2.98):
        raise AssertionError("T1 k_25nm out of range")
    if float(a1["adiabatic_phase_omega_FSR_tau_w"]) < 10.0:
        raise AssertionError("T1 adiabatic phase too small")
    if float(a1["log10_smooth_wall_LZ_suppression"]) > -50.0:
        raise AssertionError("T1 LZ suppression unexpectedly weak")
    if not (70.0 < float(a1["sharp_defect_crit_width_nm"]) < 105.0):
        raise AssertionError("T1 sharp defect width out of range")
    if max(r["H_q_qp1_over_FSR"] for r in t1["anharmonic_and_coupling"]) >= 0.02:
        raise AssertionError("T1 off-diagonal coupling unexpectedly large")

    # --- Theorem 2 checks ---
    s2 = t2["summary"]
    if float(s2["max_tmm_arb_rel_diff"]) > 1e-12:
        raise AssertionError("T2 TMM Arb mismatch")
    if float(s2["m1_TE_k3_over_k0"]) >= 0.7:
        raise AssertionError("T2 TE loss did not drop as k moves into 550 nm stopband")
    if float(s2["m1_TM_k3_over_k0"]) >= 1.5:
        raise AssertionError("T2 TM loss rose unexpectedly")
    if float(s2["m1_k3_max_over_baseline"]) >= 0.1:
        raise AssertionError("T2 planar DBR loss not negligible vs baseline")
    for vr in t2["void_sweep"]:
        if vr["max_loss_k3_TE_0_60nm"] >= 1e-5:
            raise AssertionError(f"T2 unexpected void resonance in 0-60 nm at layer {vr['layer_after_H_idx']}")
    if float(s2["cSi_vs_aSi_A_k3_TE_ratio"]) >= 0.3:
        raise AssertionError("T2 c-Si should absorb much less than a-Si")
    if float(s2["bot_Ta2O5_Esq_k3_TM_ratio"]) >= 1.2:
        raise AssertionError("T2 bottom-layer TM field jump unexpected")

    # --- Theorem 3 checks ---
    s3 = t3["summary"]
    if abs(float(s3["k_height_25_to_60_drift_pct"])) > 1e-12:
        raise AssertionError("T3 height-gated drift must be identically zero")
    if float(s3["k_bar_25_to_60_gain_pct"]) < 50.0:
        raise AssertionError("T3 barrier gain too low")
    if float(s3["k_slope_erf_25_to_60_drop_pct"]) > -25.0:
        raise AssertionError("T3 erf slope-gated drop missing")
    if float(s3["k_slope_tanh_25_to_60_drop_pct"]) > -15.0:
        raise AssertionError("T3 tanh slope-gated drop missing")
    if t3["symbolic_theorems"]["q_exponent_height_threshold_k"] != "-1/2":
        raise AssertionError("T3 q exponent wrong")
    if t3["symbolic_theorems"]["tanh_slope_limit_ratio"] != "1/4":
        raise AssertionError("T3 tanh asymptotic limit wrong")
    if not (float(s3["cross_paper_busley_over_kurtscheid_V"]) > 1.8 * float(s3["cross_paper_busley_over_kurtscheid_dD"]) - 1.0):
        raise AssertionError("T3 cross-paper height vs energy consistency check failed")
    if float(s3["cross_paper_busley_over_kurtscheid_V"]) <= float(s3["cross_paper_busley_over_kurtscheid_dD"]):
        raise AssertionError("T3 energy spread must exceed height spread")

    # --- Theorem 4 checks ---
    s4 = t4["summary"]
    cons_open = t4["conservative_open_boundary"]
    if len(cons_open) != 11:
        raise AssertionError("T4 conservative_open_boundary must cover all 11 heights")
    if float(s4["cons_open_max_T_sub_barrier"]) != 0.0:
        raise AssertionError(f"T4 open-boundary sub-barrier T must be 0: {s4['cons_open_max_T_sub_barrier']}")
    if float(s4["cons_open_max_unitarity_err"]) >= 1e-13:
        raise AssertionError(f"T4 open-boundary unitarity error too large: {s4['cons_open_max_unitarity_err']}")
    if float(s4["cons_open_kT50_25_to_60_gain_pct"]) < 50.0 or float(s4["cons_open_kGth_25_to_60_gain_pct"]) < 50.0:
        raise AssertionError("T4 open-boundary conservative cutoff must climb >50% over 25-60 nm")
    if not (2.90 < float(s4["cons_open_kT50_25nm"]) < 2.94 and 4.48 < float(s4["cons_open_kT50_60nm"]) < 4.56):
        raise AssertionError("T4 open-boundary conservative k_T50 out of physical range")
    if s4["height_1pct_below_25nm_hits"] != 0:
        raise AssertionError("T4 height-gated 1% model must not trigger below 25 nm")
    if float(s4["height_1pct_span_um_inv"]) >= 0.30:
        raise AssertionError(f"T4 height-gated 1% span too wide: {s4['height_1pct_span_um_inv']}")
    if not (2.80 <= float(s4["height_1pct_k_min"]) and float(s4["height_1pct_k_max"]) <= 3.15):
        raise AssertionError("T4 height-gated 1% cutoff outside [2.80, 3.15]")
    if float(s4["kurtscheid_ramp_span_um_inv"]) <= 0.40 or float(s4["kurtscheid_ramp_k_min"]) <= 3.10:
        raise AssertionError(f"T4 gentle ramp should fail to pin at 25 nm/3 um^-1: {s4['kurtscheid_ramp_k_min']}, span={s4['kurtscheid_ramp_span_um_inv']}")
    if float(s4["slope_1pct_drop_pct"]) > -20.0:
        raise AssertionError("T4 slope-gated non-Hermitian drop missing")
    if float(s4["grid_conv_rel_span_pct"]) >= 3.0:
        raise AssertionError(f"T4 grid convergence loose: {s4['grid_conv_rel_span_pct']}")
    if float(s4["zeno_k3p5_loss_50pct"]) >= float(s4["zeno_k3p5_loss_1pct"]) * 50.0 and float(s4["zeno_k3p5_R_50pct"]) <= 0.1:
        raise AssertionError("T4 Zeno reflection check failed")
    if float(s4["zeno_k3p5_R_50pct"]) <= 0.0:
        raise AssertionError("T4 non-positive Zeno reflectance")
    # Revision 1 checks: dD_c sensitivity envelope & out-of-sample tests
    if not (2.10 < float(s4["dDc_15_to_35_k35_60_min"]) < 2.50):
        raise AssertionError(f"T4 dDc=15 nm k_min out of expected range: {s4['dDc_15_to_35_k35_60_min']}")
    if not (3.30 < float(s4["dDc_15_to_35_k35_60_max"]) < 3.70):
        raise AssertionError(f"T4 dDc=35 nm k_max out of expected range: {s4['dDc_15_to_35_k35_60_max']}")
    if float(s4["norm_plateau_max_half_rel_span_pct"]) >= 6.0:
        raise AssertionError(f"T4 normalized plateau span too wide: {s4['norm_plateau_max_half_rel_span_pct']}")
    if s4["kurtscheid_30ppm_hits"] != 0 or float(s4["kurtscheid_30ppm_gamma_w_ns_inv"]) >= 3.0:
        raise AssertionError("T4 Kurtscheid 30 ppm actual loss should not trigger Gamma_th")
    if float(s4["kurtscheid_30ppm_shortfall_vs_Gamma_th"]) <= 8.0:
        raise AssertionError("T4 Kurtscheid 30 ppm shortfall unexpectedly small")
    if float(s4["oos_kurt18_resid_pct"]) >= -10.0 or float(s4["oos_kurt20_resid_pct"]) >= -5.0:
        raise AssertionError("T4 Kurtscheid 18/20 nm out-of-sample residual unexpectedly small")
    if float(s4["oos_vretenar45_resid_pct"]) <= 20.0:
        raise AssertionError("T4 Vretenar 45 nm out-of-sample residual unexpectedly small")
    if s4["dDc_18nm_k23nm_um_inv"] is None or float(s4["dDc_18nm_k23nm_um_inv"]) >= 2.85:
        raise AssertionError("T4 dDc=18 nm should trigger below 2.85 um^-1 at dD_max=23 nm (tension with Fig. S2D)")
    if s4["oos_kleebank_dDc25_k_um_inv"] is None or not (2.55 < float(s4["oos_kleebank_dDc25_k_um_inv"]) < 2.95):
        raise AssertionError(f"T4 Kleebank q=8 dDc=25 nm prediction out of range: {s4['oos_kleebank_dDc25_k_um_inv']}")
    dw = t4["out_of_sample_tests"]["kurtscheid_2020_doublewell_q11_15nm"]
    for dk, dv in dw.items():
        if dv["k_cut_um_inv"] is not None:
            raise AssertionError(f"T4 Kurtscheid double-well (15 nm) unexpectedly cut at {dk}")

    # --- Theorem 5 checks ---
    s5 = t5["summary"]
    if not s5["k50_20nm_is_none"]:
        raise AssertionError("T5 20 nm box must not reach 50% wall loss")
    if float(s5["k50_25_60_span_um_inv"]) >= 0.45:
        raise AssertionError(f"T5 2D k50 span too wide: {s5['k50_25_60_span_um_inv']}")
    if float(s5["max_symplectic_energy_drift_rel"]) >= 1e-3:
        raise AssertionError(f"T5 symplectic drift too large: {s5['max_symplectic_energy_drift_rel']}")
    if len(t5["hypothesis_matrix"]) < 6:
        raise AssertionError("T5 hypothesis matrix incomplete")
    h1_rows = [h for h in t5["hypothesis_matrix"] if h["id"] == "H1"]
    if len(h1_rows) != 1 or "WITHDRAWN" not in h1_rows[0]["status"]:
        raise AssertionError("T5 H1 row must record Revision 2 withdrawal as a supported result")
    if float(s5["anisotropy_ratio_50ps"]) <= 1.0 or float(s5["anisotropy_ratio_50ps"]) > float(s5["ideal_separable_square_ratio"]) + 0.1:
        raise AssertionError("T5 anisotropy ratio out of physical bounds")
    # Revision 1 2D sensitivity & dD_c-independent corner-mixing circularity
    d15_lo = float(s5["dDc_15nm_k50_35_60_range"][0])
    d35_hi = float(s5["dDc_35nm_k50_35_60_range"][1])
    if not (2.15 < d15_lo < 2.60) or not (3.35 < d35_hi < 4.10):
        raise AssertionError(f"T5 dDc 15-35 nm k50 range unexpected: {d15_lo}, {d35_hi}")
    for row in t5["dDc_sensitivity_2d"]:
        if row["norm_k50_over_kc_min"] < 0.93 or row["norm_k50_over_kc_max"] > 1.25:
            raise AssertionError(f"T5 normalized k50/kc out of bounds for dDc={row['dD_c_nm']}")
    if float(s5["dDc_aniso_50ps_min"]) <= 1.0 or float(s5["dDc_aniso_50ps_max"]) >= 1.32:
        raise AssertionError(f"T5 anisotropy by dDc out of bounds: {s5['dDc_aniso_50ps_min']}, {s5['dDc_aniso_50ps_max']}")

    # --- Dynamic audit checks (recompute flagged booleans directly!) ---
    calc_entries = aud["checked_by_calculation"]
    if len(calc_entries) < 14:
        raise AssertionError("Audit too few checked_by_calculation entries")
    recomp_flags = 0
    for item in calc_entries:
        pct = rel_err(float(item["computed"]), float(item["printed"])) * 100.0
        if abs(pct - float(item["rel_diff_pct"])) > 0.01:
            raise AssertionError(f"Audit rel_diff_pct tamper on {item['id']}")
        exp_flag = pct > float(item["flag_threshold_pct"])
        if bool(item["flagged"]) != exp_flag:
            raise AssertionError(f"Audit flagged boolean mismatch on {item['id']}")
        if exp_flag:
            recomp_flags += 1
    if recomp_flags != int(aud["counts"]["flagged"]):
        raise AssertionError("Audit flagged count mismatch")
    if len(calc_entries) != int(aud["counts"]["checked_by_calculation"]):
        raise AssertionError("Audit count mismatch")
    if len(aud["manual_reading_only"]) != int(aud["counts"]["manual_reading_only"]):
        raise AssertionError("Audit manual count mismatch")
    if recomp_flags < 6:
        raise AssertionError("Audit unexpectedly low number of dynamic flags")

    # --- Cross-check Python vs ISO C++17 ---
    t1_err = max(
        rel_err(float(a1["D0_um"]), cpp["t1"]["D0_um"]),
        rel_err(float(a1["m_kg"]), cpp["t1"]["m_kg"]),
        rel_err(float(a1["dD_per_kBT_nm"]), cpp["t1"]["dD_per_kBT_nm"]),
        rel_err(float(a1["k_25nm_um_inv"]), cpp["t1"]["k_25nm_um_inv"]),
        rel_err(float(a1["E_k3_paraxial_THz"]), cpp["t1"]["E_k3_par_THz"]),
        rel_err(float(a1["E_k3_exact_THz"]), cpp["t1"]["E_k3_ex_THz"]),
        rel_err(float(a1["adiabatic_phase_omega_FSR_tau_w"]), cpp["t1"]["adiabatic_phase"]),
    )
    m1_k0 = t2["m1_sweep"][0]["TE_aSi"]["loss"]
    m1_k3 = [r for r in t2["m1_sweep"] if r["k_um_inv"] == 3.0][0]
    t2_err = max(
        rel_err(m1_k0, cpp["t2"]["m1_k0_loss"]),
        rel_err(m1_k3["TE_aSi"]["loss"], cpp["t2"]["m1_k3_TE_loss"]),
        rel_err(m1_k3["TM_aSi"]["loss"], cpp["t2"]["m1_k3_TM_loss"]),
        rel_err(m1_k3["TE_cSi_loss"], cpp["t2"]["m1_k3_cSi_TE_loss"]),
    )
    t3_err = max(
        rel_err(t3["profiles"][-1]["h_slope_erf_nm"], cpp["t3"]["h_slope_erf_60nm"]),
        rel_err(t3["profiles"][-1]["k_slope_erf_um_inv"], cpp["t3"]["k_slope_erf_60nm"]),
        rel_err(t3["profiles"][-1]["h_slope_tanh_nm"], cpp["t3"]["h_slope_tanh_60nm"]),
        rel_err(t3["profiles"][-1]["k_slope_tanh_um_inv"], cpp["t3"]["k_slope_tanh_60nm"]),
    )
    ddc_map = {r["dD_c_nm"]: r for r in t4["dDc_sensitivity_envelope"]["summary_rows"]}
    open_anc = t4["conservative_open_boundary_cpp_anchors"]
    if cpp["t4"]["cons_open_T_25nm_k2p905"] != 0.0 or open_anc["T_25nm_k2p905"] != 0.0:
        raise AssertionError("T4 open-boundary sub-barrier anchor T(2.905, 25nm) must be 0")
    t4_err = max(
        rel_err(float(s4["zeno_k3p5_loss_1pct"]), cpp["t4"]["zeno_1pct_k3p5_loss"]),
        rel_err(float(s4["zeno_k3p5_loss_50pct"]), cpp["t4"]["zeno_50pct_k3p5_loss"]),
        rel_err(float(open_anc["T_25nm_k3p015"]), cpp["t4"]["cons_open_T_25nm_k3p015"]),
        rel_err(float(open_anc["T_60nm_k4p616"]), cpp["t4"]["cons_open_T_60nm_k4p616"]),
        rel_err(float(ddc_map[15.0]["k_c_analytic_um_inv"]), cpp["t4"]["kc_15nm_um_inv"]),
        rel_err(float(ddc_map[18.0]["k_c_analytic_um_inv"]), cpp["t4"]["kc_18nm_um_inv"]),
        rel_err(float(ddc_map[20.0]["k_c_analytic_um_inv"]), cpp["t4"]["kc_20nm_um_inv"]),
        rel_err(float(ddc_map[35.0]["k_c_analytic_um_inv"]), cpp["t4"]["kc_35nm_um_inv"]),
        rel_err(float(ddc_map[45.0]["k_c_analytic_um_inv"]), cpp["t4"]["kc_45nm_um_inv"]),
        rel_err(float(s4["kurtscheid_30ppm_gamma_w_ns_inv"]), cpp["t4"]["kurtscheid_30ppm_gamma_w_ns_inv"]),
        rel_err(float(t4["out_of_sample_tests"]["kleebank_2025_q8_27nm"]["dDc_25nm_from_Busley"]["k_bar_27nm_um_inv"]), cpp["t4"]["kleebank_q8_k27nm_um_inv"]),
    )
    if t1_err >= 1e-13:
        raise AssertionError(f"C++ T1 error {t1_err}")
    if t2_err >= 1e-12:
        raise AssertionError(f"C++ T2 error {t2_err}")
    if t3_err >= 1e-13:
        raise AssertionError(f"C++ T3 error {t3_err}")
    if t4_err >= 1e-12:
        raise AssertionError(f"C++ T4 error {t4_err}")
    # T5 independent PRNG ensemble agreement within Monte Carlo sampling tolerance
    py_25_28 = [r for r in t5["isotropic_by_height_50ps"]["25nm"] if r["k_um_inv"] == 2.85][0]["mean_surv_rel"]
    py_25_32 = [r for r in t5["isotropic_by_height_50ps"]["25nm"] if r["k_um_inv"] == 3.2][0]["mean_surv_rel"]
    if cpp["t5"]["surv_rel_25nm_k2p8"] <= 0.99 or cpp["t5"]["surv_rel_25nm_k3p1"] >= 0.10:
        raise AssertionError("C++ T5 25 nm survival transition failed")
    if cpp["t5"]["surv_rel_40nm_k2p8"] <= 0.95 or cpp["t5"]["surv_rel_40nm_k3p4"] >= 0.15:
        raise AssertionError("C++ T5 40 nm survival transition failed")
    if cpp["t5"]["surv_rel_60nm_k2p8"] <= 0.95 or cpp["t5"]["surv_rel_60nm_k3p7"] >= 0.15:
        raise AssertionError("C++ T5 60 nm survival transition failed")
    if py_25_28 <= 0.9 or py_25_32 >= 0.1:
        raise AssertionError("Python T5 25 nm survival transition failed")

    # Manifest check
    manifest_count = check_manifest(repo) if check_manifest_flag else 0

    return {
        "audit_calc_count": len(calc_entries),
        "audit_flagged_count": recomp_flags,
        "audit_manual_count": len(aud["manual_reading_only"]),
        "cpp_t1_max_rel_err": f"{t1_err:.2e}",
        "cpp_t2_max_rel_err": f"{t2_err:.2e}",
        "cpp_t3_max_rel_err": f"{t3_err:.2e}",
        "cpp_t4_max_rel_err": f"{t4_err:.2e}",
        "cpp_t5_25nm_k2p8_k3p1": f"{cpp['t5']['surv_rel_25nm_k2p8']:.3f}->{cpp['t5']['surv_rel_25nm_k3p1']:.3f}",
        "cpp_t5_60nm_k2p8_k3p7": f"{cpp['t5']['surv_rel_60nm_k2p8']:.3f}->{cpp['t5']['surv_rel_60nm_k3p7']:.3f}",
        "manifest_files_verified": manifest_count,
        "t1_k25_um_inv": f"{float(a1['k_25nm_um_inv']):.6f}",
        "t2_m1_k3_max_over_baseline": f"{float(s2['m1_k3_max_over_baseline']):.4f}",
        "t3_erf_slope_drop_pct": f"{float(s3['k_slope_erf_25_to_60_drop_pct']):.2f}",
        "t4_cons_open_kT50_range": f"[{s4['cons_open_kT50_25nm']:.4f}, {s4['cons_open_kT50_60nm']:.4f}]",
        "t4_cons_open_gain_pct": f"{s4['cons_open_kT50_25_to_60_gain_pct']:.2f}",
        "t4_height_1pct_range": f"[{s4['height_1pct_k_min']:.4f}, {s4['height_1pct_k_max']:.4f}]",
        "t4_dDc_15_35_range": f"[{s4['dDc_15_to_35_k35_60_min']:.4f}, {s4['dDc_15_to_35_k35_60_max']:.4f}]",
        "t4_kurtscheid_ramp_range": f"[{s4['kurtscheid_ramp_k_min']:.4f}, {s4['kurtscheid_ramp_k_max']:.4f}]",
        "t5_k50_25_60_range": f"[{s5['k50_25_60_min']:.4f}, {s5['k50_25_60_max']:.4f}]",
        "t5_dDc_aniso_50ps_range": f"[{s5['dDc_aniso_50ps_min']:.3f}, {s5['dDc_aniso_50ps_max']:.3f}]",
    }


def main() -> None:
    repo = Path(".")
    t1 = json.loads((repo / "data/results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((repo / "data/results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((repo / "data/results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((repo / "data/results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((repo / "data/results_t5.json").read_text(encoding="utf-8"))
    aud = json.loads((repo / "data/audit_report.json").read_text(encoding="utf-8"))
    cpp = json.loads((repo / "data/cpp_results.json").read_text(encoding="utf-8"))

    summary = verify_bundle(t1, t2, t3, t4, t5, aud, cpp, check_manifest_flag=True, run_cpp_live=True, repo=repo)
    print("PC-1567 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
