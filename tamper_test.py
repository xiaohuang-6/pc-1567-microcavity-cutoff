#!/usr/bin/env python3
"""Adversarial tamper suite (38 tests) for PC-1567."""
from __future__ import annotations

import copy
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, ".")
import verify as V


def load_all(repo: Path) -> tuple[dict, ...]:
    names = [
        "data/results_t1.json",
        "data/results_t2.json",
        "data/results_t3.json",
        "data/results_t4.json",
        "data/results_t5.json",
        "data/audit_report.json",
        "data/cpp_results.json",
    ]
    return tuple(json.loads((repo / n).read_text(encoding="utf-8")) for n in names)


def expect_reject(name: str, fn) -> None:
    try:
        fn()
    except Exception:
        return
    raise AssertionError(f"TAMPER NOT REJECTED: {name}")


def main() -> None:
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise SystemExit("Refused under -O / PYTHONOPTIMIZE")
    repo = Path(".")
    base = load_all(repo)

    # First confirm clean passes
    V.verify_bundle(*base, check_manifest_flag=True, run_cpp_live=False, repo=repo)

    def mut(idx: int, fn):
        args = [copy.deepcopy(x) for x in base]
        fn(args[idx])
        return lambda: V.verify_bundle(*args, check_manifest_flag=False, run_cpp_live=False, repo=repo)

    tests = [
        ("01_t1_schema", mut(0, lambda d: d.__setitem__("schema", "bad"))),
        ("02_t1_eq_s1_false", mut(0, lambda d: d["symbolic_identities"].__setitem__("eq_s1_verified", False))),
        ("03_t1_cross_coeff", mut(0, lambda d: d["symbolic_identities"].__setitem__("cross_coeff_eps_k2_eps_d", "+1/2"))),
        ("04_t1_mass_err", mut(0, lambda d: d["arb_80dps"].__setitem__("m_alt_rel_err", 1e-10))),
        ("05_t1_k25_shift", mut(0, lambda d: d["arb_80dps"].__setitem__("k_25nm_um_inv", "3.5"))),
        ("06_t1_adiab_small", mut(0, lambda d: d["arb_80dps"].__setitem__("adiabatic_phase_omega_FSR_tau_w", "2.0"))),
        ("07_t1_lz_weak", mut(0, lambda d: d["arb_80dps"].__setitem__("log10_smooth_wall_LZ_suppression", "-5.0"))),
        ("08_t2_schema", mut(1, lambda d: d.__setitem__("schema", "bad"))),
        ("09_t2_arb_diff", mut(1, lambda d: d["summary"].__setitem__("max_tmm_arb_rel_diff", 1e-6))),
        ("10_t2_te_ratio", mut(1, lambda d: d["summary"].__setitem__("m1_TE_k3_over_k0", 1.5))),
        ("11_t2_baseline_ratio", mut(1, lambda d: d["summary"].__setitem__("m1_k3_max_over_baseline", 0.5))),
        ("12_t2_void_peak", mut(1, lambda d: d["void_sweep"][0].__setitem__("max_loss_k3_TE_0_60nm", 1e-3))),
        ("13_t3_schema", mut(2, lambda d: d.__setitem__("schema", "bad"))),
        ("14_t3_height_drift", mut(2, lambda d: d["summary"].__setitem__("k_height_25_to_60_drift_pct", 1.0))),
        ("15_t3_erf_drop", mut(2, lambda d: d["summary"].__setitem__("k_slope_erf_25_to_60_drop_pct", -5.0))),
        ("16_t3_q_exp", mut(2, lambda d: d["symbolic_theorems"].__setitem__("q_exponent_height_threshold_k", "0"))),
        ("17_t4_schema", mut(3, lambda d: d.__setitem__("schema", "bad"))),
        ("18_t4_cons_open_gain_low", mut(3, lambda d: d["summary"].__setitem__("cons_open_kT50_25_to_60_gain_pct", 5.0))),
        ("19_t4_below25_hits", mut(3, lambda d: d["summary"].__setitem__("height_1pct_below_25nm_hits", 1))),
        ("20_t4_span_wide", mut(3, lambda d: d["summary"].__setitem__("height_1pct_span_um_inv", 0.9))),
        ("21_t4_ramp_low", mut(3, lambda d: d["summary"].__setitem__("kurtscheid_ramp_k_min", 2.8))),
        ("22_t4_grid_loose", mut(3, lambda d: d["summary"].__setitem__("grid_conv_rel_span_pct", 10.0))),
        ("23_t5_20nm_cut", mut(4, lambda d: d["summary"].__setitem__("k50_20nm_is_none", False))),
        ("24_t5_drift_big", mut(4, lambda d: d["summary"].__setitem__("max_symplectic_energy_drift_rel", 0.05))),
        ("25_aud_flip_flag", mut(5, lambda d: d["checked_by_calculation"][0].__setitem__("flagged", not d["checked_by_calculation"][0]["flagged"]))),
        ("26_aud_rel_pct", mut(5, lambda d: d["checked_by_calculation"][1].__setitem__("rel_diff_pct", 0.1234))),
        ("27_cpp_t1_perturb", mut(6, lambda d: d["t1"].__setitem__("k_25nm_um_inv", d["t1"]["k_25nm_um_inv"] * 1.001))),
        ("28_t4_dDc15_shift", mut(3, lambda d: d["summary"].__setitem__("dDc_15_to_35_k35_60_min", 2.9))),
        ("29_t4_k30ppm_hits", mut(3, lambda d: d["summary"].__setitem__("kurtscheid_30ppm_hits", 1))),
        ("30_t4_norm_hspan", mut(3, lambda d: d["summary"].__setitem__("norm_plateau_max_half_rel_span_pct", 12.0))),
        ("31_t4_kurt18_resid", mut(3, lambda d: d["summary"].__setitem__("oos_kurt18_resid_pct", -1.0))),
        ("32_t4_dw_cut", mut(3, lambda d: d["out_of_sample_tests"]["kurtscheid_2020_doublewell_q11_15nm"]["dDc_25nm"].__setitem__("k_cut_um_inv", 2.1))),
        ("33_t5_aniso_dDc_high", mut(4, lambda d: d["summary"].__setitem__("dDc_aniso_50ps_max", 1.42))),
        ("34_cpp_t4_kc15_perturb", mut(6, lambda d: d["t4"].__setitem__("kc_15nm_um_inv", d["t4"]["kc_15nm_um_inv"] * 1.001))),
        ("35_t4_cons_open_sub_nonzero", mut(3, lambda d: d["summary"].__setitem__("cons_open_max_T_sub_barrier", 1e-3))),
        ("36_t5_h1_withdrawn_dropped", mut(4, lambda d: [h.__setitem__("status", "Supported") for h in d["hypothesis_matrix"] if h["id"] == "H1"])),
        ("37_cpp_t4_openT_perturb", mut(6, lambda d: d["t4"].__setitem__("cons_open_T_25nm_k3p015", d["t4"]["cons_open_T_25nm_k3p015"] * 1.001))),
    ]
    for name, fn in tests:
        expect_reject(name, fn)

    # 38: manifest SHA-256 tamper in temporary copy
    def manifest_tamper() -> None:
        with tempfile.TemporaryDirectory() as td:
            tr = Path(td) / "repo"
            tr.mkdir()
            shutil.copy2(repo / "manifest.json", tr / "manifest.json")
            m = json.loads((repo / "manifest.json").read_text(encoding="utf-8"))
            for rel in m["files"]:
                dst = tr / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(repo / rel, dst)
            # Flip 1 byte in README.md or results_t1.json
            target = tr / "data/results_t1.json"
            target.write_bytes(target.read_bytes() + b" ")
            V.check_manifest(tr)

    expect_reject("38_manifest_sha256", manifest_tamper)
    print(f"TAMPER_TESTS_PASSED={len(tests) + 1}/{len(tests) + 1}")


if __name__ == "__main__":
    main()
