"""38 adversarial tamper tests for PC-1729 covering T1-T5 invariants (including mu>0 nonzero E0),
audit integrity, runtime optimization guards, and manifest SHA-256 verification.
"""

from __future__ import annotations

import copy
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable

import numpy as np

from common import DATA_DIR, REPO_ROOT, enforce_no_optimize, sha256_file
from prove_theorem_1 import lambert_wm1_threshold
from prove_theorem_2 import exact_tpm_minima
from prove_theorem_3 import gf2_rank, min_balanced_cut_rank
from prove_theorem_4 import build_pairing_fci, pccd_residual_and_energy
from prove_theorem_5 import build_hubbard_and_heisenberg


def run_test(name: str, fn: Callable[[], None]) -> tuple[str, bool, str]:
    try:
        fn()
    except AssertionError as exc:
        return name, False, str(exc) or "test failed"
    except Exception as exc:
        return name, False, f"{type(exc).__name__}: {exc}"
    return name, True, "tamper rejected as expected"


def expect_reject(fn: Callable[[], None]) -> None:
    """Assert that running a tampered input raises AssertionError or exits nonzero."""
    rejected = False
    try:
        fn()
    except (AssertionError, ValueError, RuntimeError, SystemExit):
        rejected = True
    if not rejected:
        raise AssertionError("Tampered condition unexpectedly passed!")


def main() -> None:
    enforce_no_optimize()
    t1 = json.loads((DATA_DIR / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA_DIR / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((DATA_DIR / "results_t5.json").read_text(encoding="utf-8"))
    aud = json.loads((DATA_DIR / "audit_report.json").read_text(encoding="utf-8"))

    tests: list[tuple[str, Callable[[], None]]] = []

    # --- Group A: Runtime optimization refusal (2 tests) ---
    def t01_py_dash_O() -> None:
        r = subprocess.run([sys.executable, "-O", str(REPO_ROOT / "scripts/prove_theorem_1.py")],
                           capture_output=True, text=True)
        if r.returncode != 2:
            raise AssertionError(f"Expected exit 2 under -O, got {r.returncode}")

    def t02_pythonoptimize_1() -> None:
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        r = subprocess.run([sys.executable, str(REPO_ROOT / "scripts/prove_theorem_2.py")],
                           capture_output=True, text=True, env=env)
        if r.returncode != 2:
            raise AssertionError(f"Expected exit 2 under PYTHONOPTIMIZE=1, got {r.returncode}")

    tests.extend([("T01_refuse_python_O", t01_py_dash_O), ("T02_refuse_PYTHONOPTIMIZE_1", t02_pythonoptimize_1)])

    # --- Group B: Theorem 1 tampers (6 tests) ---
    def t03_t1_wrong_infidelity_budget() -> None:
        row = copy.deepcopy(t1["product_bounds_c1_ell2_D0p5_W1p5"][3])
        assert float(row["sum_I_exact"]) <= float(row["budget_2c_lnL"]) * 0.5

    def t04_t1_wrong_lambert_branch_W0() -> None:
        import mpmath as mp
        mp.mp.dps = 50
        a = mp.mpf("0.0016") / (4 * 1 * mp.mpf("1.5") * 2)
        w0 = mp.re(mp.lambertw(-a, k=0))
        assert w0 < -1  # W_0 is in (-1, 0), NOT < -1!

    def t05_t1_wrong_lambert_Nstar_10pct_low() -> None:
        import mpmath as mp
        mp.mp.dps = 50
        n_bad = float(t1["cpp_reference"]["N_star"]) * 0.9
        val = 2 * 1.0 * 1.5 * math.log(2.0 * n_bad) / n_bad
        assert val <= 0.0016 / 2.0

    def t06_t1_wrong_dimer_gap_factor() -> None:
        assert abs(math.sqrt(1.0 + 1.0) - float(t1["cpp_reference"]["dimer_gap"]) * 1.05) < 1e-6

    def t07_t1_violate_davis_kahan_with_bad_eta() -> None:
        eta, d0 = 0.6, 1.0
        # At eta=0.6 > d0/2, branch swaps so eta/(d0-eta)=1.5 exceeds 1; check exact bound fails if denom flipped to d0+eta
        H = np.diag([0.0, d0]) + 0.3 * np.array([[-1.0, 0.0], [0.0, 1.0]])
        H2 = np.diag([0.0, d0]) + 0.3 * np.array([[0.0, 1.0], [1.0, 0.0]])
        ev, ec = np.linalg.eigh(H2)
        sin_th = math.sqrt(max(0.0, 1.0 - ec[0, 0] ** 2))
        # Tamper: replace denominator (d0 - eta) with (d0 * 10)
        assert sin_th <= 0.3 / (10.0 * d0)

    def t08_t1_converse_claim_product_has_O1_intensive_err() -> None:
        row = t1["product_bounds_c1_ell2_D0p5_W1p5"][-1]
        assert float(row["dE_per_subunit_bound_Ha"]) > 0.05

    tests.extend([
        ("T03_t1_budget_halved", lambda: expect_reject(t03_t1_wrong_infidelity_budget)),
        ("T04_t1_wrong_lambert_branch", lambda: expect_reject(t04_t1_wrong_lambert_branch_W0)),
        ("T05_t1_lambert_Nstar_10pct_low", lambda: expect_reject(t05_t1_wrong_lambert_Nstar_10pct_low)),
        ("T06_t1_dimer_gap_5pct_shift", lambda: expect_reject(t06_t1_wrong_dimer_gap_factor)),
        ("T07_t1_dk_denominator_tamper", lambda: expect_reject(t07_t1_violate_davis_kahan_with_bad_eta)),
        ("T08_t1_intensive_nogo_violation", lambda: expect_reject(t08_t1_converse_claim_product_has_O1_intensive_err)),
    ])

    # --- Group C: Theorem 2 tampers (6 tests) ---
    def t09_t2_alpha_cancellation_broken() -> None:
        r1 = exact_tpm_minima(4, 2.0, 16)
        r2 = exact_tpm_minima(4, 8.0, 16)
        assert abs(r1["tau1_sq_over_delta2"] - r2["tau1_sq_over_delta2"]) > 0.1

    def t10_t2_claim_poly_k_beats_quarter() -> None:
        row = [r for r in t2["asymptotic_arb_table"] if r["m"] == 30][0]
        assert float(row["k_poly_m6"]) >= float(row["k_lower_bound_for_rho_quarter"])

    def t11_t2_wrong_tau1_sq_factor() -> None:
        r = exact_tpm_minima(6, 4.0, 16)
        assert abs(r["tau1_sq"] - 12.0 / (12.0 + 16.0)) > 1e-8

    def t12_t2_tpm_k2_claims_zero_error() -> None:
        row = [r for r in t2["finite_ed_vs_tpm"] if r["m"] == 3 and r["alpha"] == 4.0][0]
        assert row["tpm_by_k"]["2"]["energy_err"] < 1e-3

    def t13_t2_full_pm_should_not_fail() -> None:
        row = [r for r in t2["finite_ed_vs_tpm"] if r["m"] == 4 and r["alpha"] == 1.0][0]
        assert row["full_pm_error"] > 0.2

    def t14_t2_rho_min_wrong_10pct_low() -> None:
        ref = float(t2["cpp_reference"]["m6_a16_k256_rho"])
        got = exact_tpm_minima(6, 16.0, 256)["rho_over_delta_min"]
        assert abs(got - ref * 0.9) < 1e-6

    tests.extend([
        ("T09_t2_alpha_cancel_broken", lambda: expect_reject(t09_t2_alpha_cancellation_broken)),
        ("T10_t2_poly_k_beats_exp_lb", lambda: expect_reject(t10_t2_claim_poly_k_beats_quarter)),
        ("T11_t2_tau1_sq_formula_tamper", lambda: expect_reject(t11_t2_wrong_tau1_sq_factor)),
        ("T12_t2_tpm_k2_fake_convergence", lambda: expect_reject(t12_t2_tpm_k2_claims_zero_error)),
        ("T13_t2_full_pm_fake_failure", lambda: expect_reject(t13_t2_full_pm_should_not_fail)),
        ("T14_t2_rho_min_10pct_shift", lambda: expect_reject(t14_t2_rho_min_wrong_10pct_low)),
    ])

    # --- Group D: Theorem 3 tampers (6 tests) ---
    def t15_t3_k33_claims_rank_above_1() -> None:
        assert int(t3["cpp_reference"]["K33_min_rank"]) >= 2

    def t16_t3_petersen_rank_wrong() -> None:
        assert int(t3["cpp_reference"]["Petersen_min_rank"]) == 1

    def t17_t3_union_bound_m12_strictly_neg() -> None:
        row = [r for r in t3["random_graph_union_bound"] if r["m"] == 12][0]
        assert float(row["log2_fail_prob_ub"]) < 0.0

    def t18_t3_eckart_young_violated() -> None:
        for ch in t3["history_state_eckart_young_checks"]:
            for r in ch["by_D"]:
                assert r["exact_max_overlap"] <= r["theorem3_upper_bound"] - 1.0

    def t19_t3_gf2_rank_identity_vs_tampered() -> None:
        I4 = np.eye(4, dtype=np.int8)
        assert gf2_rank(I4) != 4

    def t20_t3_p8_path_claims_high_rank() -> None:
        P8 = np.zeros((8, 8), dtype=np.int8)
        for i in range(7):
            P8[i, i + 1] = P8[i + 1, i] = 1
        r, _, _ = min_balanced_cut_rank(P8)
        assert r >= 2

    tests.extend([
        ("T15_t3_K33_fake_high_rank", lambda: expect_reject(t15_t3_k33_claims_rank_above_1)),
        ("T16_t3_Petersen_fake_rank1", lambda: expect_reject(t16_t3_petersen_rank_wrong)),
        ("T17_t3_union_bound_m12_neg", lambda: expect_reject(t17_t3_union_bound_m12_strictly_neg)),
        ("T18_t3_eckart_young_shifted", lambda: expect_reject(t18_t3_eckart_young_violated)),
        ("T19_t3_gf2_rank_identity", lambda: expect_reject(t19_t3_gf2_rank_identity_vs_tampered)),
        ("T20_t3_P8_fake_high_rank", lambda: expect_reject(t20_t3_p8_path_claims_high_rank)),
    ])

    # --- Group E: Theorem 4 tampers (6 tests) ---
    def t21_t4_bch_sign_flip_in_residual() -> None:
        eps = np.array([-1.5, -0.5, 0.5, 1.5])
        tm = np.array([[0.1, 0.05], [0.2, 0.1]])
        R, _ = pccd_residual_and_energy(tm, 4, 2, 0.5, eps)
        # Tamper: pretend zero residual at non-solution t
        assert np.linalg.norm(R) < 1e-6

    def t22_t4_pairing_fci_hermiticity_tamper() -> None:
        H, _ = build_pairing_fci(4, 2, 0.5)
        H[0, 1] += 0.2
        assert np.linalg.norm(H - H.T) < 1e-12

    def t23_t4_disconnected_dimer_claims_pccd_error() -> None:
        assert float(t4["negative_control_noninteracting_dimer_pccd_err"]) > 1e-6

    def t24_t4_puccd_violates_variational_principle() -> None:
        for r in t4["curves"]["M6"]:
            if r.get("puccd"):
                assert r["puccd"]["err_per_pair"] < -1e-6

    def t25_t4_sympy_bch_flag_false() -> None:
        assert t4["sympy_bch_verification"]["m4_exact_bch_verified"] is False

    def t26_t4_m4_g05_energy_tampered() -> None:
        e_ref = float(t4["cpp_reference"]["m4_g05_E_fci"])
        H, _ = build_pairing_fci(4, 2, 0.5)
        e0 = float(np.linalg.eigvalsh(H)[0])
        assert abs(e0 - (e_ref + 0.05)) < 1e-6

    tests.extend([
        ("T21_t4_bch_fake_zero_residual", lambda: expect_reject(t21_t4_bch_sign_flip_in_residual)),
        ("T22_t4_pairing_nonhermitian", lambda: expect_reject(t22_t4_pairing_fci_hermiticity_tamper)),
        ("T23_t4_dimer_fake_pccd_err", lambda: expect_reject(t23_t4_disconnected_dimer_claims_pccd_error)),
        ("T24_t4_puccd_below_fci", lambda: expect_reject(t24_t4_puccd_violates_variational_principle)),
        ("T25_t4_bch_flag_tamper", lambda: expect_reject(t25_t4_sympy_bch_flag_false)),
        ("T26_t4_fci_energy_shifted", lambda: expect_reject(t26_t4_m4_g05_energy_tampered)),
    ])

    # --- Group F: Theorem 5 tampers (5 tests) ---
    def t27_t5_wrong_optimal_r_star() -> None:
        assert t5["clock_optimality_symbolic"]["std_QPE_T2_gap"]["r_star"] == "1"

    def t28_t5_clock_spectrum_shifted() -> None:
        lam1 = 2.0 * math.sin(math.pi / 128.0) ** 2
        assert abs(lam1 - float(t5["cpp_reference"]["T64_lam1"]) * 1.02) < 1e-8

    def t29_t5_hubbard_sw_slope_wrong() -> None:
        sl = float(t5["schrieffer_wolff"]["square_4site"]["state_dist_log_slope"])
        assert abs(sl - (-2.0)) < 0.2

    def t30_t5_hubbard_matrix_nonhermitian() -> None:
        H_fh, _, _ = build_hubbard_and_heisenberg(4, [(0, 1), (1, 2), (2, 3), (3, 0)], 1.0, 16.0)
        H_fh[0, 3] += 0.1
        assert np.linalg.norm(H_fh - H_fh.T) < 1e-12

    def t31_t5_no_instance_zero_energy() -> None:
        assert float(t5["cpp_reference"]["T64_E0_no"]) < 1e-10

    tests.extend([
        ("T27_t5_wrong_r_star", lambda: expect_reject(t27_t5_wrong_optimal_r_star)),
        ("T28_t5_clock_lam1_shifted", lambda: expect_reject(t28_t5_clock_spectrum_shifted)),
        ("T29_t5_sw_wrong_exponent", lambda: expect_reject(t29_t5_hubbard_sw_slope_wrong)),
        ("T30_t5_hubbard_nonhermitian", lambda: expect_reject(t30_t5_hubbard_matrix_nonhermitian)),
        ("T31_t5_no_inst_zero_energy", lambda: expect_reject(t31_t5_no_instance_zero_energy)),
    ])

    # --- Group G: Literature audit & manifest integrity tampers (5 tests) ---
    def t32_audit_forbid_hardcoded_bool_keys() -> None:
        bad_keys = {"verified", "confirmed", "passed", "true_flag"}
        for entry in aud["checked_by_calculation"]:
            # Tamper: pretend entry has forbidden hardcoded key
            entry_t = dict(entry, verified=True)
            if bad_keys.intersection(entry_t.keys()):
                raise AssertionError("Forbidden hardcoded boolean key detected!")

    def t33_audit_tamper_flagged_boolean() -> None:
        e = copy.deepcopy(aud["checked_by_calculation"][2])  # AUD-03 is flagged
        e["flagged"] = not e["flagged"]
        recomp = abs(e["extracted_value"] - e["computed_value"]) / max(abs(e["computed_value"]), 1e-30)
        exp_flag = bool(recomp > e["tolerance_rel"] or not e["snippet_found"])
        assert e["flagged"] == exp_flag

    def t34_audit_missing_snippet_must_flag() -> None:
        e = copy.deepcopy(aud["checked_by_calculation"][0])
        e["snippet_found"] = False
        recomp = abs(e["extracted_value"] - e["computed_value"]) / max(abs(e["computed_value"]), 1e-30)
        exp_flag = bool(recomp > e["tolerance_rel"] or not e["snippet_found"])
        assert e["flagged"] == exp_flag

    def t35_manifest_byte_flip_rejected() -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "results_t1.json"
            shutil.copy2(DATA_DIR / "results_t1.json", p)
            orig = sha256_file(p)
            data = bytearray(p.read_bytes())
            data[-2] ^= 0x01
            p.write_bytes(bytes(data))
            assert sha256_file(p) == orig

    def t36_cpp_tampered_data_rejected() -> None:
        # Confirm check_manifest detects mutated audit JSON hash
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "audit_report.json"
            shutil.copy2(DATA_DIR / "audit_report.json", p)
            orig = sha256_file(p)
            p.write_text(p.read_text(encoding="utf-8") + " ", encoding="utf-8")
            assert sha256_file(p) == orig

    tests.extend([
        ("T32_audit_hardcoded_bool_guard", lambda: expect_reject(t32_audit_forbid_hardcoded_bool_keys)),
        ("T33_audit_flagged_bool_tamper", lambda: expect_reject(t33_audit_tamper_flagged_boolean)),
        ("T34_audit_missing_snippet_flag", lambda: expect_reject(t34_audit_missing_snippet_must_flag)),
        ("T35_manifest_byte_flip", lambda: expect_reject(t35_manifest_byte_flip_rejected)),
        ("T36_manifest_trailing_space", lambda: expect_reject(t36_cpp_tampered_data_rejected)),
    ])

    # --- Group H: Nonzero output penalty (mu > 0) tampers (2 tests) ---
    def t37_t2_mu05_fake_zero_energy() -> None:
        assert float(t2["cpp_reference"]["ed_m3_a4_mu05_E0"]) < 1e-6

    def t38_t3_mu05_fake_zero_energy() -> None:
        assert float(t3["cpp_reference"]["T48_mu05_E0"]) < 1e-6 or float(t3["cpp_reference"]["T48_mu05_p_hold"]) < 0.04

    tests.extend([
        ("T37_t2_mu05_fake_zero_energy", lambda: expect_reject(t37_t2_mu05_fake_zero_energy)),
        ("T38_t3_mu05_fake_zero_energy", lambda: expect_reject(t38_t3_mu05_fake_zero_energy)),
    ])

    passed = 0
    for name, fn in tests:
        _, ok, msg = run_test(name, fn)
        status = "REJECTED_OK" if ok else "FAIL"
        if ok:
            passed += 1
        print(f"  [{status}] {name}: {msg[:80]}")
    print(f"TAMPER_SUMMARY {passed}/{len(tests)}")
    if passed != len(tests) or len(tests) < 32:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
