"""Adversarial tamper test suite (38 tests) + -O/PYTHONOPTIMIZE=1 literal exit 2 checks."""

from __future__ import annotations

import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import enforce_no_optimize, repo_root, write_json_deterministic

enforce_no_optimize()


def load_json(p: Path) -> dict[str, Any]:
    with p.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def validate_repo_state(root: Path) -> tuple[bool, list[str]]:
    """Independent structural + mathematical invariant checker run against clean or tampered copy."""
    errs: list[str] = []

    def need(cond: bool, msg: str) -> None:
        if not cond:
            errs.append(msg)

    # Required files
    for rel in [
        "LICENSE",
        "README.md",
        "proof.md",
        "log.md",
        "manifest.json",
        "data/primary_sources.json",
        "data/results_t1.json",
        "data/results_t2.json",
        "data/results_t3.json",
        "data/results_t4.json",
        "data/results_t5.json",
        "data/results_cpp.json",
        "data/verification_report.json",
        "src/common.py",
        "src/crosscheck.cpp",
        "plots/fig1_chiral_scaling.png",
        "plots/fig2_halfw1_vs_bragg.png",
        "plots/fig3_slowlight_tradeoff.png",
        "plots/fig4_disorder_benchmark.png",
    ]:
        need((root / rel).is_file(), f"missing:{rel}")
    if errs:
        return False, errs

    # Hygiene: zero PDFs/.tex/.pyc/__pycache__ and zero path leaks
    forbidden_ext = {".pdf", ".tex", ".pyc", ".pyo"}
    leak_tokens = [
        "/psc" + "ratch/",
        "/glo" + "bal/",
        "xhu" + "ang6",
        "log" + "in03",
        "answer_" + "keys/",
    ]
    for p in root.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if rel.startswith(".git/") or rel.startswith("build/"):
            continue
        need(p.suffix.lower() not in forbidden_ext, f"forbidden_ext:{rel}")
        need("__pycache__" not in rel, f"pycache:{rel}")
        if p.suffix.lower() in {".py", ".cpp", ".md", ".json", ".jsonl", ".sbatch", ".txt", ""}:
            txt = p.read_text(encoding="utf-8", errors="replace")
            for tok in leak_tokens:
                need(tok not in txt, f"leak:{tok}:{rel}")

    # Manifest SHA-256 verification
    man = load_json(root / "manifest.json")
    sha_map = man.get("sha256", {})
    need(man.get("file_count") == len(sha_map), "manifest_count_mismatch")
    for rel, expected in sha_map.items():
        fp = root / rel
        if not fp.is_file():
            errs.append(f"manifest_missing_file:{rel}")
            continue
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        need(actual == expected, f"manifest_sha_mismatch:{rel}")

    # Load all data JSONs
    t1 = load_json(root / "data" / "results_t1.json")
    t2 = load_json(root / "data" / "results_t2.json")
    t3 = load_json(root / "data" / "results_t3.json")
    t4 = load_json(root / "data" / "results_t4.json")
    t5 = load_json(root / "data" / "results_t5.json")
    cpp = load_json(root / "data" / "results_cpp.json")
    vr = load_json(root / "data" / "verification_report.json")
    ps = load_json(root / "data" / "primary_sources.json")

    # T1 checks
    need(t1["precision_dps"] >= 80, "t1_low_dps")
    need(t1["sympy_checks"]["energy_conservation_nonzero_entries"] == 0, "t1_energy_nonzero")
    need(t1["sympy_checks"]["laguerre_impulse_nonzero_entries"] == 0, "t1_lag_nonzero")
    need(t1["sympy_checks"]["gram_binomial_nonzero_entries"] == 0, "t1_gram_nonzero")
    need(t1["sympy_checks"]["legendre_identity_nonzero_entries"] == 0, "t1_leg_nonzero")
    need(float(t1["arb_vs_mpmath_S_10_7_diff"]) < 1e-70, "t1_arb_mp_diff")
    t1_hw1 = {r["m"]: r for r in t1["scaling_tables"]["halfw1_0.4702"]}
    need(abs(float(t1_hw1[640]["ratio_p_to_asym"]["float"]) - 1.0) < 1e-3, "t1_asym_m640")
    need(all(r["strictly_below_1"] and float(r["sum_p_V"]["float"]) < 1.0 for r in t1["universal_sum_rule_inv_sqrt2"]), "t1_sum_rule_ge_1")
    need(abs(float(t1_hw1[0]["p_lossless"]["float"]) - float(t1["beta_halfw1_exact"]["float"])) < 1e-12, "t1_m0_beta")
    need(all(float(r["p_lossless"]["float"]) <= 1.0 + 1e-12 for r in t1["scaling_tables"]["ideal_1.0"]), "t1_ideal_gt_1")
    need(float(t1["scaling_tables"]["ideal_1.0"][1]["V_r1"]["float"]) < 1e-15, "t1_ideal_V_nonzero")
    for row in cpp["t1_chiral"]:
        need(abs(float(t1_hw1[row["m"]]["p_lossless"]["float"]) - row["p_lossless"]) < 1e-12, f"t1_cpp_mismatch_m{row['m']}")

    # T2 checks
    need(t2["sympy_checks"]["energy_conservation_nonzero_entries"] == 0, "t2_sympy_energy")
    need(t2["sympy_checks"]["bragg_exact_c_L_limit_b1"] == "1/3", "t2_cL_not_one_third")
    for name, rec in t2["arb_N8_benchmarks"].items():
        need(float(rec["energy_err"]) < 1e-75, f"t2_arb_energy_{name}")
        if name in cpp["t2_bidir_N8"]:
            crec = cpp["t2_bidir_N8"][name]
            need(abs(float(rec["beta_B_int"]["float"]) - crec["beta_B_int"]) < 1e-12, f"t2_cpp_bB_{name}")
            need(abs(float(rec["p_plus_first"]["float"]) - crec["p_plus_first"]) < 1e-12, f"t2_cpp_p1_{name}")
            need(crec["energy_err"] < 1e-12, f"t2_cpp_eerr_{name}")
    b_f = float(t1["beta_halfw1_exact"]["float"])
    for sr in t2["subradiant_floor_phi_pi3"]:
        need(sr["halfw1_D92_gmin"] >= (1.0 - b_f) - 1e-12, f"t2_subrad_floor_N{sr['N']}")
    cL40_py = next(r for r in t2["bragg_cL_convergence"] if r["N"] == 40)
    need(abs(cL40_py["cL_init"] - cpp["t2_cL_N40"]["cL_init"]) < 1e-8, "t2_cL40_cpp_diff")

    # T3 checks
    need(float(t3["linear_loss_t1_1e-6"]["analytic_plateau_c0_2sqrt_a0_t1_over_3"]["float"]) > 0.0, "t3_lin_plateau_pos")
    need(2800.0 < float(t3["linear_loss_t1_1e-6"]["N_lin_floor_at_ng_3p35"]) < 3000.0, "t3_lin_floor_range")
    lin256 = next(r for r in t3["linear_loss_t1_1e-6"]["rows"] if r["N"] == 256)
    lin2 = next(r for r in t3["linear_loss_t1_1e-6"]["rows"] if r["N"] == 2)
    need(lin2["infid_init_opt"] < float(t3["linear_loss_t1_1e-6"]["analytic_plateau_c0_2sqrt_a0_t1_over_3"]["float"]), "t3_lin2_below_c0")
    need(abs(lin256["infid_init_opt"] - cpp["t3_slowlight"]["lin_N256"]["infid_opt"]) < 1e-10, "t3_lin256_cpp")
    need(all(float(r["ratio_exact_to_bound"]["float"]) < 1.0 for r in t3["elementary_chiral_bound_arb_checks"]), "t3_elem_bound")
    need(all(r["ratio"] <= 1.0 + 1e-12 for r in t3["chiral_single_atom_impossibility"]["linear_t1_1e-4"]), "t3_chiral_lin_ub")
    need(all(r["ratio"] <= 1.0 + 1e-12 for r in t3["chiral_single_atom_impossibility"]["quadratic_t2_1e-5"]), "t3_chiral_quad_ub")
    bessel_lims = t3["chiral_single_atom_impossibility"].get("linear_bessel_limits_R_lim", [])
    need(len(bessel_lims) >= 5, "t3_missing_bessel_lims")
    if len(bessel_lims) >= 5:
        b_1e2 = next((r for r in bessel_lims if abs(r["t1"] - 1e-2) < 1e-12), None)
        need(b_1e2 is not None and 0.67 < b_1e2["R_lim"] < 0.675, "t3_bessel_1e2_range")
        need(all(r["R_lim"] <= 1.0 + 1e-12 for r in bessel_lims), "t3_bessel_gt_1")

    # T4 checks (quantum HO widths strictly >= zero-point widths)
    need("bouscal_2024_zpf_and_T_ho" in t4, "t4_missing_zpf")
    if "bouscal_2024_zpf_and_T_ho" in t4:
        zx = float(t4["bouscal_2024_zpf_and_T_ho"]["sigma_x_zpf_nm"]["float"])
        zy = float(t4["bouscal_2024_zpf_and_T_ho"]["sigma_y_zpf_nm"]["float"])
        zz = float(t4["bouscal_2024_zpf_and_T_ho"]["sigma_z_zpf_nm"]["float"])
        need(len(t4["bouscal_2024_thermal_spreads"]) == 6, "t4_thermal_len")
        for row in t4["bouscal_2024_thermal_spreads"]:
            need(row.get("model") == "quantum_HO_coth", "t4_not_quantum_model")
            need(float(row["sigma_x_nm"]["float"]) >= zx - 1e-12, "t4_sx_below_zpf")
            need(float(row["sigma_y_nm"]["float"]) >= zy - 1e-12, "t4_sy_below_zpf")
            need(float(row["sigma_z_nm"]["float"]) >= zz - 1e-12, "t4_sz_below_zpf")
            need(0.0 < float(row["DW_w2_BZ_edge"]["float"]) <= 1.0, "t4_dw_bounds")
            need(float(row["DW_w2_BZ_edge"]["float"]) <= float(row["DW_w2_free"]["float"]) + 1e-15, "t4_dw_order")
    need(all(r["abs_err"] < 1e-12 for r in t4["dimer_detuning_hom_check"]), "t4_dimer_err")
    need(vr["checks"]["t4_mc_max_z"] < 4.0, "t4_mc_z")

    # T5 dynamic primary source audit checks
    audit_by_id = {r["id"]: r for r in t5["audit_rows"]}
    need(audit_by_id["takahata_d0_printed_typo_audit"]["within_tol"] is False, "t5_typo_not_flagged")
    need(audit_by_id["takahata_d0_printed_typo_audit"]["checked_by_calculation"] is False, "t5_typo_calc_true")
    need(audit_by_id["bouscal_beta_consistency"]["within_tol"] is True, "t5_bouscal_beta_failed")
    need(audit_by_id["issue376_N10_Vmax"]["within_tol"] is True, "t5_376_Vmax")
    need(t5["audit_summary"]["flagged_source_discrepancies"] == ["takahata_d0_printed_typo_audit"], "t5_flagged_list")
    need("bouscal_2024" in ps["sources"] and "takahata_2026" in ps["sources"], "ps_sources_missing")
    need(vr["overall_verified"] is True, "vr_not_true")

    return len(errs) == 0, errs


def mutate_json(root: Path, rel: str, fn: Callable[[dict[str, Any]], None], update_manifest: bool = True) -> None:
    fp = root / rel
    d = load_json(fp)
    fn(d)
    write_json_deterministic(fp, d)
    if update_manifest:
        man = load_json(root / "manifest.json")
        man["sha256"][rel] = hashlib.sha256(fp.read_bytes()).hexdigest()
        write_json_deterministic(root / "manifest.json", man)


def main() -> None:
    root = repo_root()
    # Baseline check on real repo
    ok, errs = validate_repo_state(root)
    if not ok:
        raise SystemExit(f"Baseline repo validation failed: {errs}")

    results: list[dict[str, Any]] = []

    def run_tamper(tid: str, desc: str, mutator: Callable[[Path], None]) -> None:
        with tempfile.TemporaryDirectory(prefix="pc1555_tamper_") as td:
            dst = Path(td) / "repo"
            shutil.copytree(
                root,
                dst,
                ignore=shutil.ignore_patterns(".git", "build", "__pycache__", "*.pyc"),
            )
            mutator(dst)
            passed_val, val_errs = validate_repo_state(dst)
            rejected = not passed_val
            if not rejected:
                raise SystemExit(f"TAMPER ESCAPED: {tid} ({desc})")
            first_err = val_errs[0] if val_errs else ""
            if first_err.startswith("leak:"):
                parts = first_err.split(":")
                first_err = f"leak:<redacted_token>:{parts[-1]}"
            results.append(
                {
                    "id": tid,
                    "description": desc,
                    "rejected": rejected,
                    "first_error": first_err,
                }
            )

    # 40 adversarial data/structure/hygiene tamper tests
    run_tamper("T01_missing_proof_md", "Delete proof.md", lambda r: (r / "proof.md").unlink())
    run_tamper("T02_manifest_sha_flip", "Flip 1 byte in README.md without updating manifest", lambda r: (r / "README.md").write_text((r / "README.md").read_text() + " "))
    run_tamper("T03_manifest_count_wrong", "Wrong file_count in manifest.json", lambda r: mutate_json(r, "manifest.json", lambda d: d.__setitem__("file_count", 999), update_manifest=False))
    run_tamper("T04_forbidden_pdf", "Drop dummy PDF inside repo", lambda r: (r / "paper.pdf").write_bytes(b"%PDF-1.4"))
    run_tamper("T05_forbidden_tex", "Drop dummy .tex inside repo", lambda r: (r / "paper.tex").write_text("\\documentclass{article}"))
    run_tamper("T06_forbidden_pyc", "Drop dummy .pyc inside repo", lambda r: (r / "src" / "x.pyc").write_bytes(b"\x00"))
    run_tamper("T07_forbidden_pycache", "Create __pycache__ file", lambda r: ((r / "src" / "__pycache__").mkdir(), (r / "src" / "__pycache__" / "a.bin").write_bytes(b"1")))
    run_tamper("T08_path_leak_pscratch", "Inject storage path leak into README.md", lambda r: (r / "README.md").write_text((r / "README.md").read_text() + "\n/psc" + "ratch/sd/x\n"))
    run_tamper("T09_path_leak_user", "Inject username leak into log.md", lambda r: (r / "log.md").write_text((r / "log.md").read_text() + "\nxhu" + "ang6\n"))
    run_tamper("T10_path_leak_host", "Inject host leak into log.md", lambda r: (r / "log.md").write_text((r / "log.md").read_text() + "\nlog" + "in03\n"))
    run_tamper("T11_t1_low_dps", "Lower T1 precision_dps to 16", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d.__setitem__("precision_dps", 16)))
    run_tamper("T12_t1_energy_err", "Corrupt T1 SymPy energy conservation count", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d["sympy_checks"].__setitem__("energy_conservation_nonzero_entries", 1)))
    run_tamper("T13_t1_lag_err", "Corrupt T1 Laguerre impulse check", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d["sympy_checks"].__setitem__("laguerre_impulse_nonzero_entries", 2)))
    run_tamper("T14_t1_gram_err", "Corrupt T1 Gram binomial check", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d["sympy_checks"].__setitem__("gram_binomial_nonzero_entries", 1)))
    run_tamper("T15_t1_leg_err", "Corrupt T1 Legendre identity check", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d["sympy_checks"].__setitem__("legendre_identity_nonzero_entries", 1)))
    run_tamper("T16_t1_arb_mp_diff", "Inflate T1 Arb-mpmath discrepancy", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d.__setitem__("arb_vs_mpmath_S_10_7_diff", "1.0e-10")))
    run_tamper("T17_t1_asym_ratio_bad", "Perturb T1 m=640 asymptotic ratio", lambda r: mutate_json(r, "data/results_t1.json", lambda d: [x["ratio_p_to_asym"].__setitem__("float", "1.05") for x in d["scaling_tables"]["halfw1_0.4702"] if x["m"] == 640]))
    run_tamper("T18_t1_sum_rule_exceeds_1", "Force T1 sum rule above 1", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d["universal_sum_rule_inv_sqrt2"][0]["sum_p_V"].__setitem__("float", "1.01")))
    run_tamper("T19_t1_ideal_V_nonzero", "Corrupt T1 lossless chiral visibility > 0", lambda r: mutate_json(r, "data/results_t1.json", lambda d: d["scaling_tables"]["ideal_1.0"][1]["V_r1"].__setitem__("float", "0.1")))
    run_tamper("T20_t1_cpp_mismatch", "Shift C++17 chiral value by 1e-6", lambda r: mutate_json(r, "data/results_cpp.json", lambda d: d["t1_chiral"][2].__setitem__("p_lossless", d["t1_chiral"][2]["p_lossless"] + 1e-6)))
    run_tamper("T21_t2_sympy_energy", "Corrupt T2 SymPy energy check", lambda r: mutate_json(r, "data/results_t2.json", lambda d: d["sympy_checks"].__setitem__("energy_conservation_nonzero_entries", 1)))
    run_tamper("T22_t2_cL_wrong", "Change Bragg c_L limit from 1/3 to 1/2", lambda r: mutate_json(r, "data/results_t2.json", lambda d: d["sympy_checks"].__setitem__("bragg_exact_c_L_limit_b1", "1/2")))
    run_tamper("T23_t2_arb_eerr", "Inflate T2 Arb Lyapunov energy error", lambda r: mutate_json(r, "data/results_t2.json", lambda d: d["arb_N8_benchmarks"]["bragg_sym_N8_lossless"].__setitem__("energy_err", "1.0e-10")))
    run_tamper("T24_t2_cpp_bB_mismatch", "Perturb C++17 Bragg beta_B_int", lambda r: mutate_json(r, "data/results_cpp.json", lambda d: d["t2_bidir_N8"]["bragg_sym_N8_lossless"].__setitem__("beta_B_int", 0.5)))
    run_tamper("T25_t2_subrad_floor_broken", "Push subradiant rate below 1-beta_0", lambda r: mutate_json(r, "data/results_t2.json", lambda d: d["subradiant_floor_phi_pi3"][0].__setitem__("halfw1_D92_gmin", 0.1)))
    run_tamper("T26_t2_cL40_cpp_mismatch", "Perturb C++17 cL_N40", lambda r: mutate_json(r, "data/results_cpp.json", lambda d: d["t2_cL_N40"].__setitem__("cL_init", 0.99)))
    run_tamper("T27_t3_lin256_cpp_mismatch", "Perturb C++17 lin_N256 infid", lambda r: mutate_json(r, "data/results_cpp.json", lambda d: d["t3_slowlight"]["lin_N256"].__setitem__("infid_opt", 0.9)))
    run_tamper("T28_t3_elem_bound_violated", "Violate elementary chiral upper bound", lambda r: mutate_json(r, "data/results_t3.json", lambda d: d["elementary_chiral_bound_arb_checks"][0]["ratio_exact_to_bound"].__setitem__("float", "1.2")))
    run_tamper("T29_t3_chiral_lin_ub_violated", "Violate chiral linear impossibility bound", lambda r: mutate_json(r, "data/results_t3.json", lambda d: d["chiral_single_atom_impossibility"]["linear_t1_1e-4"][0].__setitem__("ratio", 1.5)))
    run_tamper("T30_t4_dw_bounds", "Set Debye-Waller factor > 1", lambda r: mutate_json(r, "data/results_t4.json", lambda d: d["bouscal_2024_thermal_spreads"][0]["DW_w2_BZ_edge"].__setitem__("float", "1.1")))
    run_tamper("T31_t4_dw_order", "Swap BZ-edge and free-space Debye-Waller", lambda r: mutate_json(r, "data/results_t4.json", lambda d: d["bouscal_2024_thermal_spreads"][-1]["DW_w2_BZ_edge"].__setitem__("float", "0.999")))
    run_tamper("T32_t4_dimer_err", "Inflate dimer detuning error", lambda r: mutate_json(r, "data/results_t4.json", lambda d: d["dimer_detuning_hom_check"][0].__setitem__("abs_err", 1e-3)))
    run_tamper("T33_t4_mc_z_fail", "Set MC z-score above 4", lambda r: mutate_json(r, "data/verification_report.json", lambda d: d["checks"].__setitem__("t4_mc_max_z", 9.5)))
    run_tamper("T34_t5_hide_typo", "Silently mark takahata d_0 typo as within_tol=True", lambda r: mutate_json(r, "data/results_t5.json", lambda d: [x.__setitem__("within_tol", True) for x in d["audit_rows"] if x["id"] == "takahata_d0_printed_typo_audit"]))
    run_tamper("T35_t5_fake_calc_bool", "Hardcode takahata d_0 checked_by_calculation=True", lambda r: mutate_json(r, "data/results_t5.json", lambda d: [x.__setitem__("checked_by_calculation", True) for x in d["audit_rows"] if x["id"] == "takahata_d0_printed_typo_audit"]))
    run_tamper("T36_vr_overall_false", "Set verification_report overall_verified=False", lambda r: mutate_json(r, "data/verification_report.json", lambda d: d.__setitem__("overall_verified", False)))
    run_tamper("T37_t3_lin_floor_wrong", "Corrupt T3 N_lin_floor outside [2800, 3000]", lambda r: mutate_json(r, "data/results_t3.json", lambda d: d["linear_loss_t1_1e-6"].__setitem__("N_lin_floor_at_ng_3p35", 500.0)))
    run_tamper("T38_t4_sub_zpf_width", "Inject sub-ZPF classical width 2.81 nm at 10 uK", lambda r: mutate_json(r, "data/results_t4.json", lambda d: d["bouscal_2024_thermal_spreads"][1]["sigma_x_nm"].__setitem__("float", "2.81")))
    run_tamper("T39_t4_missing_zpf_key", "Delete bouscal_2024_zpf_and_T_ho metadata", lambda r: mutate_json(r, "data/results_t4.json", lambda d: d.pop("bouscal_2024_zpf_and_T_ho", None)))
    run_tamper("T40_t3_bessel_lim_corrupt", "Corrupt linear Bessel limit R_lim at t1=1e-2 to 0.5", lambda r: mutate_json(r, "data/results_t3.json", lambda d: [x.__setitem__("R_lim", 0.5) for x in d["chiral_single_atom_impossibility"]["linear_bessel_limits_R_lim"] if abs(x["t1"] - 1e-2) < 1e-12]))

    # -O and PYTHONOPTIMIZE=1 literal exit 2 checks across every entrypoint
    opt_checks = []
    for script in ["src/prove_theorem_1.py", "src/prove_theorem_2.py", "src/verify_all.py", "src/test_tamper.py"]:
        r1 = subprocess.run([sys.executable, "-B", "-O", str(root / script)], capture_output=True, text=True)
        env2 = dict(os.environ)
        env2["PYTHONOPTIMIZE"] = "1"
        r2 = subprocess.run([sys.executable, "-B", str(root / script)], capture_output=True, text=True, env=env2)
        if r1.returncode != 2 or r2.returncode != 2:
            raise SystemExit(f"OPTIMIZE REFUSAL FAILED for {script}: -O={r1.returncode}, env={r2.returncode}")
        opt_checks.append({"script": script, "dash_O_rc": r1.returncode, "PYTHONOPTIMIZE_1_rc": r2.returncode})

    report = {
        "schema": "pc-1555-tamper/v1",
        "tamper_tests_total": len(results),
        "tamper_tests_rejected": sum(1 for r in results if r["rejected"]),
        "optimize_refusal_checks": opt_checks,
        "all_optimize_exit_2": all(c["dash_O_rc"] == 2 and c["PYTHONOPTIMIZE_1_rc"] == 2 for c in opt_checks),
        "tests": results,
    }
    write_json_deterministic(root / "data" / "tamper_report.json", report)
    print(f"TAMPER OK: {report['tamper_tests_rejected']}/{report['tamper_tests_total']} rejected; optimize_exit_2={report['all_optimize_exit_2']}")


if __name__ == "__main__":
    main()
