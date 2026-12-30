"""Verify all PC-1555 results (T1-T5 + ISO C++17 cross-check), generate deterministic plots, and write manifest.json."""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import enforce_no_optimize, repo_root, write_json_deterministic

enforce_no_optimize()


def load_json(p: Path) -> dict[str, Any]:
    with p.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def check_results(root: Path) -> dict[str, Any]:
    t1 = load_json(root / "data" / "results_t1.json")
    t2 = load_json(root / "data" / "results_t2.json")
    t3 = load_json(root / "data" / "results_t3.json")
    t4 = load_json(root / "data" / "results_t4.json")
    t5 = load_json(root / "data" / "results_t5.json")
    cpp = load_json(root / "data" / "results_cpp.json")

    checks: dict[str, Any] = {}

    # 1. T1 vs C++17 exact Fourier & GL check
    t1_hw1 = {r["m"]: r for r in t1["scaling_tables"]["halfw1_0.4702"]}
    t1_cpp_max_err = 0.0
    t1_v1_max_err = 0.0
    t1_gl_max_err = 0.0
    for row in cpp["t1_chiral"]:
        m = row["m"]
        p_arb = float(t1_hw1[m]["p_lossless"]["float"])
        t1_cpp_max_err = max(t1_cpp_max_err, abs(p_arb - row["p_lossless"]))
        if m > 0:
            v_arb = float(t1_hw1[m]["V_r1"]["float"])
            t1_v1_max_err = max(t1_v1_max_err, abs(v_arb - row["V_r1"]))
        if row["gl_abs_err"] >= 0:
            t1_gl_max_err = max(t1_gl_max_err, row["gl_abs_err"])

    checks["t1_vs_cpp_p_max_err"] = t1_cpp_max_err
    checks["t1_vs_cpp_V1_max_err"] = t1_v1_max_err
    checks["t1_cpp_gl_max_err"] = t1_gl_max_err
    checks["t1_sympy_energy_err"] = t1["sympy_checks"]["energy_conservation_nonzero_entries"]
    checks["t1_arb_mpmath_diff"] = float(t1["arb_vs_mpmath_S_10_7_diff"])
    checks["t1_all_sum_rules_below_1"] = all(r["strictly_below_1"] for r in t1["universal_sum_rule_inv_sqrt2"])
    # Check asymptotic ratio approaches 1 at m=640 for halfw1
    checks["t1_m640_ratio_to_asym"] = float(t1_hw1[640]["ratio_p_to_asym"]["float"])
    checks["t1_ok"] = bool(
        t1_cpp_max_err < 1e-12
        and t1_v1_max_err < 1e-12
        and t1_gl_max_err < 1e-10
        and checks["t1_sympy_energy_err"] == 0
        and checks["t1_arb_mpmath_diff"] < 1e-70
        and checks["t1_all_sum_rules_below_1"]
        and abs(checks["t1_m640_ratio_to_asym"] - 1.0) < 1e-3
    )

    # 2. T2 Arb vs C++17 Cayley-Smith Lyapunov
    t2_cpp_max_err = 0.0
    t2_cpp_eerr = 0.0
    for name, crec in cpp["t2_bidir_N8"].items():
        arec = t2["arb_N8_benchmarks"][name]
        for key in ["p_plus_first", "p_plus_last", "p_tot_min", "beta_B_int", "beta_B_init", "V_plus_12"]:
            diff = abs(float(arec[key]["float"]) - crec[key])
            t2_cpp_max_err = max(t2_cpp_max_err, diff)
        t2_cpp_eerr = max(t2_cpp_eerr, crec["energy_err"])

    cL_py_40 = next(r for r in t2["bragg_cL_convergence"] if r["N"] == 40)
    cL_diff = abs(cL_py_40["cL_init"] - cpp["t2_cL_N40"]["cL_init"])
    cL_int_diff = abs(cL_py_40["cL_int"] - cpp["t2_cL_N40"]["cL_int"])
    checks["t2_arb_vs_cpp_max_err"] = t2_cpp_max_err
    checks["t2_cpp_max_energy_err"] = t2_cpp_eerr
    checks["t2_cL_N40_init_diff"] = cL_diff
    checks["t2_cL_N40_int_diff"] = cL_int_diff
    checks["t2_sympy_energy_err"] = t2["sympy_checks"]["energy_conservation_nonzero_entries"]
    checks["t2_ok"] = bool(
        t2_cpp_max_err < 1e-12
        and t2_cpp_eerr < 1e-12
        and cL_diff < 1e-8
        and cL_int_diff < 1e-8
        and checks["t2_sympy_energy_err"] == 0
    )

    # 3. T3 Python vs C++17 golden-section optimization
    lin256_py = next(r for r in t3["linear_loss_t1_1e-6"]["rows"] if r["N"] == 256)
    quad1024_py = next(r for r in t3["quadratic_loss_t2_1e-7"]["rows"] if r["N"] == 1024)
    lin_ng_diff = abs(lin256_py["ng_opt_unconstrained"] - cpp["t3_slowlight"]["lin_N256"]["ng_opt"]) / lin256_py["ng_opt_unconstrained"]
    lin_inf_diff = abs(lin256_py["infid_init_opt"] - cpp["t3_slowlight"]["lin_N256"]["infid_opt"])
    quad_ng_diff = abs(quad1024_py["ng_opt_unconstrained"] - cpp["t3_slowlight"]["quad_N1024"]["ng_opt"]) / quad1024_py["ng_opt_unconstrained"]
    quad_inf_diff = abs(quad1024_py["infid_unconstrained"] - cpp["t3_slowlight"]["quad_N1024"]["infid_opt"])
    chiral_bounds_ok = all(r["ratio"] <= 1.0 + 1e-12 for r in t3["chiral_single_atom_impossibility"]["linear_t1_1e-4"]) and all(
        r["ratio"] <= 1.0 + 1e-12 for r in t3["chiral_single_atom_impossibility"]["quadratic_t2_1e-5"]
    )
    checks["t3_lin256_ng_rel_diff"] = lin_ng_diff
    checks["t3_lin256_infid_diff"] = lin_inf_diff
    checks["t3_quad1024_ng_rel_diff"] = quad_ng_diff
    checks["t3_quad1024_infid_diff"] = quad_inf_diff
    checks["t3_chiral_upper_bounds_hold"] = chiral_bounds_ok
    checks["t3_ok"] = bool(
        lin_ng_diff < 1e-7
        and lin_inf_diff < 1e-10
        and quad_ng_diff < 1e-7
        and quad_inf_diff < 1e-10
        and chiral_bounds_ok
    )

    # 4. T4 Python MC (400 trials) vs C++17 MC (4000 trials) — check within 4 combined SEMs!
    mc_map = {
        "sym_sp0072": (0.5, 0.072, 0.0),
        "sym_sp0258": (0.5, 0.258, 0.0),
        "sym_sp0475": (0.5, 0.475, 0.0),
        "halfw1_sp0258": (0.92, 0.258, 0.0),
        "sym_sd0500": (0.5, 0.0, 0.5),
    }
    mc_z_scores = {}
    for cname, (dp, spv, sdv) in mc_map.items():
        py_rec = next(
            r for r in t4["mc_python_grid"] if r["Dp"] == dp and r["sigma_phi"] == spv and r["sigma_delta"] == sdv
        )
        cpp_rec = cpp["t4_mc_4000"][cname]
        diff = abs(py_rec["beta_B_int"]["mean"] - cpp_rec["beta_B_int_mean"])
        comb_sem = float(np.hypot(py_rec["beta_B_int"]["sem"], cpp_rec["beta_B_int_sem"]))
        mc_z_scores[cname] = diff / comb_sem if comb_sem > 0 else 0.0
    max_z = max(mc_z_scores.values())
    dimer_max_err = max(r["abs_err"] for r in t4["dimer_detuning_hom_check"])
    checks["t4_mc_z_scores"] = mc_z_scores
    checks["t4_mc_max_z"] = max_z
    checks["t4_dimer_max_err"] = dimer_max_err
    checks["t4_ok"] = bool(max_z < 4.0 and dimer_max_err < 1e-12)

    # 5. T5 dynamic primary-source audit
    flagged = t5["audit_summary"]["flagged_source_discrepancies"]
    checks["t5_total_checks"] = t5["audit_summary"]["total_checks"]
    checks["t5_within_tol_count"] = t5["audit_summary"]["within_tol_count"]
    checks["t5_flagged_discrepancies"] = flagged
    checks["t5_ok"] = bool(
        flagged == ["takahata_d0_printed_typo_audit"]
        and t5["audit_summary"]["all_non_typo_checks_within_tol"]
    )

    overall_ok = bool(
        checks["t1_ok"] and checks["t2_ok"] and checks["t3_ok"] and checks["t4_ok"] and checks["t5_ok"]
    )
    report = {
        "schema": "pc-1555-verification/v1",
        "overall_verified": overall_ok,
        "checks": checks,
    }
    write_json_deterministic(root / "data" / "verification_report.json", report)
    if not overall_ok:
        raise SystemExit(f"VERIFICATION FAILED: {json.dumps(checks, indent=2)}")
    return report


def save_fig_deterministic(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    # Strip PNG metadata timestamps/software version for byte-identical double runs
    fig.savefig(path, dpi=160, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)


def make_plots(root: Path) -> None:
    t1 = load_json(root / "data" / "results_t1.json")
    t2 = load_json(root / "data" / "results_t2.json")
    t3 = load_json(root / "data" / "results_t3.json")
    t4 = load_json(root / "data" / "results_t4.json")
    t5 = load_json(root / "data" / "results_t5.json")

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: Theorem 1 — Chiral m^{-1/2} extinction & growing HOM visibility V(r=1,5)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for label, disp, col in [
        ("halfw1_0.4702", r"Half-W1 ($\beta_0=0.4702$)", "#1f77b4"),
        ("high_0.9", r"$\beta_0=0.90$", "#ff7f0e"),
        ("veryhigh_0.99", r"$\beta_0=0.99$", "#2ca02c"),
    ]:
        rows = [r for r in t1["scaling_tables"][label] if r["m"] >= 1]
        ms = [r["m"] for r in rows]
        ps = [float(r["p_lossless"]["float"]) for r in rows]
        pa = [float(r["p_asym"]["float"]) for r in rows]
        ax1.loglog(ms, ps, "o-", color=col, markersize=4, label=disp)
        ax1.loglog(ms, pa, "--", color=col, alpha=0.55, linewidth=1.1)
    ax1.set_xlabel("Downstream dark atoms $m = N - 1$")
    ax1.set_ylabel(r"Forward collection $p_{+,1}$ ($\eta = 1$)")
    ax1.set_title("Chiral extinction law $p_{+,1} \\sim \\Theta(m^{-1/2})$")
    ax1.legend(fontsize=8)

    rows_hw = [r for r in t1["scaling_tables"]["halfw1_0.4702"] if r["m"] >= 5]
    ms2 = [r["m"] for r in rows_hw]
    v1 = [float(r["V_r1"]["float"]) for r in rows_hw]
    v1a = [float(r["V_r1_asym"]["float"]) for r in rows_hw]
    v5 = [float(r["V_r5"]["float"]) for r in rows_hw]
    v5a = [float(r["V_r5_asym"]["float"]) for r in rows_hw]
    ax2.semilogx(ms2, v1, "o-", color="#1f77b4", label=r"$V(r=1)$ exact")
    ax2.semilogx(ms2, v1a, "--", color="#1f77b4", alpha=0.6, label=r"$V(r=1)$ Gaussian asym.")
    ax2.semilogx(ms2, v5, "s-", color="#d62728", label=r"$V(r=5)$ exact")
    ax2.semilogx(ms2, v5a, "--", color="#d62728", alpha=0.6, label=r"$V(r=5)$ Gaussian asym.")
    ax2.set_xlabel("Downstream dark atoms $m$")
    ax2.set_ylabel("Pairwise HOM visibility $V_{1,1+r}^+$")
    ax2.set_title(r"Growing coherence length $r_{\mathrm{coh}} \propto \sqrt{m}$")
    ax2.legend(fontsize=8)
    save_fig_deterministic(fig, root / "plots" / "fig1_chiral_scaling.png")

    # Fig 2: Theorem 2 — Half-W1 (D+=0.92) vs Symmetric Bragg & Phase Sweep
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for key, disp, col, mk in [
        ("chiral_D100_phi0", r"Chiral $D_+=1.00$", "#2ca02c", "^"),
        ("halfw1_D92_phi0", r"Half-W1 $D_+=0.92, \phi=0$", "#1f77b4", "o"),
        ("halfw1_D92_phi_pi2", r"Half-W1 $D_+=0.92, \phi=\pi/2$", "#9467bd", "s"),
        ("sym_D50_phi0", r"Symmetric $D_+=0.50, \phi=0$", "#d62728", "v"),
    ]:
        rows = t2["halfw1_scaling"][key]
        ax1.loglog([r["N"] for r in rows], [r["p_plus_first"] for r in rows], marker=mk, color=col, label=disp)
    ax1.set_xlabel("Array size $N$")
    ax1.set_ylabel(r"Site-1 forward collection $p_{+,1}$")
    ax1.set_title(r"Single-atom forward yield ($\beta_0 = 0.4702$)")
    ax1.legend(fontsize=8)

    sw = t2["phi_sweep_N16"]
    ph = [r["phi_over_pi"] for r in sw]
    ax2.plot(ph, [r["halfw1_beta_B_int"] for r in sw], "-", color="#1f77b4", lw=2, label=r"Half-W1 $\beta_B^{\mathrm{int}}$ ($D_+=0.92$)")
    ax2.plot(ph, [r["sym_beta_B_int"] for r in sw], "--", color="#d62728", lw=2, label=r"Symmetric $\beta_B^{\mathrm{int}}$ ($D_+=0.50$)")
    ax2.plot(ph, [r["halfw1_p_plus_first"] for r in sw], ":", color="#1f77b4", lw=2, label=r"Half-W1 $p_{+,1}$")
    ax2.plot(ph, [r["sym_p_tot_min"] for r in sw], "-.", color="#d62728", lw=1.6, label=r"Symmetric $p_{\mathrm{tot},\min}$")
    ax2.set_xlabel(r"Bloch phase spacing $\phi / \pi$")
    ax2.set_ylabel("Branching / collection probability")
    ax2.set_title(r"Phase dependence at $N=16$, $\beta_0=0.4702$")
    ax2.legend(fontsize=8)
    save_fig_deterministic(fig, root / "plots" / "fig2_halfw1_vs_bragg.png")

    # Fig 3: Theorem 3 — Slow-light group-index loss vs Purcell tradeoff
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    lr = t3["linear_loss_t1_1e-6"]["rows"]
    qr = t3["quadratic_loss_t2_1e-7"]["rows"]
    ax1.loglog([r["N"] for r in lr], [r["infid_init_opt"] for r in lr], "o-", color="#d62728", label=r"Linear loss $\tilde\alpha_1 n_g$ (unconstr.)")
    ax1.loglog([r["N"] for r in lr], [r["infid_floored_335"] for r in lr], "v:", color="#ff7f0e", markersize=4, label=r"Linear loss ($n_g \geq 3.35$ floor)")
    ax1.axhline(float(t3["linear_loss_t1_1e-6"]["analytic_plateau_c0_2sqrt_a0_t1_over_3"]["float"]), ls="--", color="#d62728", alpha=0.6, label=r"Leading-order plateau $c_0$")
    ax1.loglog([r["N"] for r in qr], [r["infid_unconstrained"] for r in qr], "s-", color="#1f77b4", label=r"Quad. loss $\tilde\alpha_2 n_g^2$ (unconstr.)")
    ax1.loglog([r["N"] for r in qr], [r["infid_floored_335"] for r in qr], "^:", color="#2ca02c", label=r"Quad. loss ($n_g \geq 3.35$ floor)")
    ax1.loglog([r["N"] for r in qr], [r["infid_asym_N_m13"] for r in qr], "--", color="#1f77b4", alpha=0.55, label=r"$N^{-1/3}$ scaling")
    ax1.set_xlabel("Array size $N$")
    ax1.set_ylabel(r"Optimal collective infidelity $1 - \beta_B^*$")
    ax1.set_title("Slow-light collective tradeoff (Bouscal $a_0$)")
    ax1.legend(fontsize=7.5)

    cl = t3["chiral_single_atom_impossibility"]["linear_t1_1e-4"]
    cq = t3["chiral_single_atom_impossibility"]["quadratic_t2_1e-5"]
    ax2.loglog([r["N"] for r in cl], [r["p1_opt"] for r in cl], "o-", color="#d62728", label=r"Chiral $\max_{n_g} p_{+,1}$ ($\tilde\alpha_1=10^{-4}$)")
    ax2.loglog([r["N"] for r in cl], [r["analytic_ub_inv_m"] for r in cl], "--", color="#d62728", alpha=0.6, label=r"Bound $O(N^{-1})$")
    ax2.loglog([r["N"] for r in cq], [r["p1_opt"] for r in cq], "s-", color="#1f77b4", label=r"Chiral $\max_{n_g} p_{+,1}$ ($\tilde\alpha_2=10^{-5}$)")
    ax2.loglog([r["N"] for r in cq], [r["analytic_ub_m_m34"] for r in cq], "--", color="#1f77b4", alpha=0.6, label=r"Bound $O(N^{-3/4})$")
    ax2.set_xlabel("Array size $N$")
    ax2.set_ylabel(r"Optimal single-atom $p_{+,1}^*$")
    ax2.set_title("Impossibility bounds for chiral single-atom yield")
    ax2.legend(fontsize=7.5)
    fig.subplots_adjust(wspace=0.28)
    save_fig_deterministic(fig, root / "plots" / "fig3_slowlight_tradeoff.png")

    # Fig 4: Theorem 4 & 5 — Detuning dimer HOM + Cross-Platform PC-1555 Benchmark
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ds = np.linspace(0.0, 5.0, 200)
    b0 = float(t4["beta_halfw1"]["float"])
    # Exact isolated Lorentzian vs symmetric dimer (from closed-form check via numeric 2x2 Lyapunov)
    v_iso = 1.0 / (1.0 + ds**2)
    v_dim = []
    for dv in ds:
        A2 = np.array([[-0.5 - 0.5j * dv, -0.5 * b0], [-0.5 * b0, -0.5 + 0.5j * dv]])
        L2 = np.sqrt(0.5 * b0) * np.array([1.0, 1.0])
        from scipy.linalg import solve_continuous_lyapunov

        K2 = solve_continuous_lyapunov(A2.conj().T, -np.outer(L2.conj(), L2))
        v_dim.append(float(abs(K2[0, 1]) ** 2 / (K2[0, 0].real * K2[1, 1].real)))
    ax1.plot(ds, v_dim, "-", color="#1f77b4", lw=2, label=r"Symmetric Bragg dimer ($\beta_0=0.4702$)")
    ax1.plot(ds, v_iso, "--", color="#d62728", lw=2, label=r"Isolated emitter $1/(1+\delta^2)$")
    pts = t4["dimer_detuning_hom_check"]
    ax1.plot([p["delta_over_gamma1"] for p in pts], [p["V_sym_bragg_dimer"] for p in pts], "ko", markersize=5, label="SymPy exact check")
    ax1.set_xlabel(r"Pair detuning $\delta / \Gamma_1$")
    ax1.set_ylabel("Pairwise HOM visibility $V_{12}^+$")
    ax1.set_title("Collective detuning-mismatch HOM visibility")
    ax1.legend(fontsize=8)

    pl = t5["benchmark"]["platforms"]
    ax2.loglog([r["N"] for r in pl["nanofiber_takahata_exp_sym_bragg"]], [r["p_tot_site"] for r in pl["nanofiber_takahata_exp_sym_bragg"]], "o-", label=r"Nanofiber 2026 ($\beta_0=0.387\%$)")
    ax2.loglog([r["N"] for r in pl["halfw1_bouscal_sym_bragg"]], [r["p_tot_site"] for r in pl["halfw1_bouscal_sym_bragg"]], "s-", label=r"Half-W1 sym. Bragg ($\beta_0=47.0\%$)")
    ax2.loglog([r["N"] for r in pl["ideal_chiral_b_halfw1"]], [r["p_plus_first"] for r in pl["ideal_chiral_b_halfw1"]], "^-", label=r"Ideal chiral ($\beta_0=47.0\%$)")
    ax2.loglog([r["N"] for r in pl["issue_4814_driven_resonator_ref"]], [r["target_beta_quoted_from_4814"] for r in pl["issue_4814_driven_resonator_ref"]], "k*-", markersize=8, label=r"Issue #4814 driven res. (ref., $L\propto N^5$)")
    ax2.set_xlabel("Array size $N$")
    ax2.set_ylabel(r"Single-atom emission prob. $\beta_1$ / $p_1$")
    ax2.set_title("PC-1555 cross-platform single-atom scaling")
    ax2.set_ylim(1.5e-3, 1.5)
    ax2.legend(fontsize=7.5, loc="center left", bbox_to_anchor=(0.01, 0.27))
    fig.subplots_adjust(wspace=0.28)
    save_fig_deterministic(fig, root / "plots" / "fig4_disorder_benchmark.png")


def write_manifest(root: Path) -> dict[str, Any]:
    entries: dict[str, str] = {}
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if rel.startswith(".git/") or rel == "manifest.json" or rel.startswith("build/") or "__pycache__" in rel or rel.endswith(".pyc"):
            continue
        h = hashlib.sha256()
        h.update(p.read_bytes())
        entries[rel] = h.hexdigest()
    manifest = {
        "schema": "pc-1555-manifest/v1",
        "file_count": len(entries),
        "sha256": entries,
    }
    write_json_deterministic(root / "manifest.json", manifest)
    return manifest


def main() -> None:
    os.environ["SOURCE_DATE_EPOCH"] = "0"
    root = repo_root()
    report = check_results(root)
    make_plots(root)
    manifest = write_manifest(root)
    print(
        f"VERIFY OK: overall={report['overall_verified']}, "
        f"T1-T5+C++17 passed, manifest files={manifest['file_count']}"
    )


if __name__ == "__main__":
    main()
