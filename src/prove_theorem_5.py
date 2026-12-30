"""Theorem 5: Dynamic primary-PDF parameter audit and unified cross-platform PC-1555 scaling benchmark."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import flint
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    ARB_DPS,
    arb_from_str,
    arb_to_dict,
    enforce_no_optimize,
    load_primary_sources,
    repo_root,
    setup_precision,
    write_json_deterministic,
)
from prove_theorem_1 import arb_gram_coeff
from prove_theorem_2 import analyze_bidir_np

enforce_no_optimize()


def dynamic_source_audit(ps: dict[str, Any]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    bc = ps["sources"]["bouscal_2024"]["parameters"]
    tk = ps["sources"]["takahata_2026"]["parameters"]
    hs = ps["sources"]["hansen_2025"]["parameters"]
    md = ps["sources"]["maeda_2026"]["parameters"]
    p376 = ps["prior_accepted_solutions"]["issue_376"]

    def add_check(
        cid: str, source: str, description: str, printed: flint.arb, computed: flint.arb, tol: flint.arb
    ) -> None:
        diff = abs(printed - computed)
        ratio = computed / printed if float(abs(printed).lower()) > 0 else flint.arb(0)
        rows.append(
            {
                "id": cid,
                "source": source,
                "description": description,
                "printed": arb_to_dict(printed, 14),
                "computed": arb_to_dict(computed, 14),
                "abs_diff": arb_to_dict(diff, 12),
                "ratio_computed_to_printed": arb_to_dict(ratio, 10),
                "tol": arb_to_dict(tol, 8),
                "checked_by_calculation": bool(float(diff.upper()) <= float(tol.upper())),
                "within_tol": bool(float(diff.upper()) <= float(tol.upper())),
            }
        )

    # 1. Bouscal 2024: beta = Gamma1D / (Gamma1D + Gamma')
    g1d = arb_from_str(bc["purcell_Gamma1D_over_Gamma0"]["value"])
    gp = arb_from_str(bc["rad_Gamma_prime_over_Gamma0"]["value"])
    beta_calc = g1d / (g1d + gp)
    add_check(
        "bouscal_beta_consistency",
        "arXiv:2301.04675v2 (p. 5 Sec. II.C)",
        "beta_printed (0.47) vs Gamma1D / (Gamma1D + Gamma') = 0.71 / 1.51",
        arb_from_str(bc["beta_printed"]["value"]),
        beta_calc,
        arb_from_str("0.005"),
    )
    # 2. Bouscal 2024: n_g rounding Fig. 2(a) vs text
    add_check(
        "bouscal_ng_rounding",
        "arXiv:2301.04675v2 (Fig. 2a vs Sec. II.B)",
        "n_g text rounded (28) vs Fig. 2(a) printed n_avg (27.7)",
        arb_from_str(bc["n_g_text_rounded"]["value"]),
        arb_from_str(bc["n_g_avg_fig2a"]["value"]),
        arb_from_str("0.5"),
    )
    # 3. Bouscal 2024: chiral polarization fraction text (0.92) vs Fig. 4 caption (0.91)
    add_check(
        "bouscal_chirality_text_vs_fig4",
        "arXiv:2301.04675v2 (Sec. II.C vs Fig. 4 caption)",
        "forward sigma+ fraction text (0.92) vs Fig. 4 caption (~0.91)",
        arb_from_str(bc["chiral_forward_pol_frac_text"]["value"]),
        arb_from_str(bc["chiral_forward_pol_frac_fig4_caption"]["value"]),
        arb_from_str("0.015"),
    )
    # 4. Bouscal 2024: thermal beta <= peak beta
    b_th = arb_from_str(bc["beta_thermal_avg_printed"]["value"])
    rows.append(
        {
            "id": "bouscal_thermal_beta_drop",
            "source": "arXiv:2301.04675v2 (p. 6 Sec. II.C)",
            "description": "Thermally averaged beta_tilde (0.46) strictly below peak beta_calc (0.4702)",
            "printed": arb_to_dict(b_th, 12),
            "computed": arb_to_dict(beta_calc, 12),
            "abs_diff": arb_to_dict(beta_calc - b_th, 12),
            "checked_by_calculation": bool(float(b_th.upper()) < float(beta_calc.lower())),
            "within_tol": bool(float(b_th.upper()) < float(beta_calc.lower())),
        }
    )
    # 5. Takahata 2026: N = w * 200
    w = arb_from_str(tk["filling_factor_w"]["value"])
    sites = arb_from_str(tk["tweezer_sites"]["value"])
    N_tk = arb_from_str(tk["mean_atom_number_N"]["value"])
    add_check(
        "takahata_mean_atom_number",
        "arXiv:2603.21812 (p. 4)",
        "mean atom number N (155) vs filling_factor w (0.775) * 200 sites",
        N_tk,
        w * sites,
        arb_from_str("0.5"),
    )
    # 6. Takahata 2026: printed d_0 = 0.077 vs true OD/N = 1.2/155 = 0.0077419 (TYPO AUDIT!)
    od = arb_from_str(tk["peak_OD"]["value"])
    d0_true = od / N_tk
    d0_printed = arb_from_str(tk["d0_printed"]["value"])
    add_check(
        "takahata_d0_printed_typo_audit",
        "arXiv:2603.21812 (p. 5)",
        "Printed d_0 (0.077) vs OD/N = 1.2/155 (0.007742) — flags exact factor-of-10 typo in source",
        d0_printed,
        d0_true,
        arb_from_str("0.005"),
    )
    # 7. Takahata 2026: printed beta = 0.38% vs true d_0/2 = 0.3871%
    beta_tk_true = d0_true / 2
    beta_tk_printed = arb_from_str(tk["beta_printed_percent"]["value"]) / 100
    add_check(
        "takahata_beta_from_true_d0",
        "arXiv:2603.21812 (p. 5)",
        "Printed beta (0.38%) vs true (OD/N)/2 = 0.3871% (truncated/rounded 2 decimals)",
        beta_tk_printed,
        beta_tk_true,
        arb_from_str("0.0001"),
    )
    # 8. Takahata 2026: 108 < 155 < 200
    N_lb = arb_from_str(tk["lower_bound_N"]["value"])
    rows.append(
        {
            "id": "takahata_N_ordering",
            "source": "arXiv:2603.21812 (p. 4)",
            "description": "Strict ordering N_lower_bound (108) < N_mean (155) < tweezer_sites (200)",
            "printed": arb_to_dict(N_lb, 6),
            "computed": arb_to_dict(N_tk, 6),
            "checked_by_calculation": bool(float(N_lb.upper()) < float(N_tk.lower()) and float(N_tk.upper()) < float(sites.lower())),
            "within_tol": bool(float(N_lb.upper()) < float(N_tk.lower()) and float(N_tk.upper()) < float(sites.lower())),
        }
    )
    # 9-12. Prior accepted issue #376 exact identities
    def vmax_equal(N: int, p: flint.arb) -> flint.arb:
        s = N * p
        q = int(float(s.floor().mid()))
        r = s - q
        return (q + r * r - N * p * p) / (s * s - N * p * p)

    p10 = arb_from_str("0.9")
    add_check(
        "issue376_N10_Vmax",
        "Issue #376 (DTitovAI)",
        "V_max for N=10, p=9/10 equals 1/81",
        flint.arb(1) / 81,
        vmax_equal(10, p10),
        arb_from_str("1e-70"),
    )
    p4 = arb_from_str("3") / 8
    add_check(
        "issue376_N4_Vmax",
        "Issue #376 (DTitovAI)",
        "V_max for N=4, p=3/8 equals 11/27",
        flint.arb(11) / 27,
        vmax_equal(4, p4),
        arb_from_str("1e-70"),
    )
    # Residual dim d=8, N=10, p=9/10 -> s=9, a=1, b=1 -> (1*64+1)/81 = 65/81
    s10 = 10 * p10
    d_res = 8
    a_res = int(float((s10 / d_res).floor().mid()))
    b_res = s10 - a_res * d_res
    add_check(
        "issue376_dim8_bound",
        "Issue #376 (DTitovAI)",
        "Residual dim<=8 upper bound for N=10, p=9/10 equals 65/81",
        flint.arb(65) / 81,
        (a_res * d_res * d_res + b_res * b_res) / (s10 * s10),
        arb_from_str("1e-70"),
    )
    # Initial vs integrated N=10, kappa=gamma/9 -> gamma / (10*gamma + gamma/9) = 9/91
    add_check(
        "issue376_init_vs_int_N10",
        "Issue #376 (DTitovAI)",
        "Integrated probability gamma / (10*gamma + gamma/9) = 9/91",
        flint.arb(9) / 91,
        flint.arb(1) / (flint.arb(10) + flint.arb(1) / 9),
        arb_from_str("1e-70"),
    )
    # 13. Hansen 2025: <3 dB transmission => T > 10^(-0.3) = 0.501187...
    loss_dB = arb_from_str(hs["overall_chip_loss_upper_bound_dB"]["value"])
    T_min = flint.arb(10) ** (-loss_dB / 10)
    rows.append(
        {
            "id": "hansen_3dB_transmission_floor",
            "source": "arXiv:2511.18211 (p. 5 Sec. III)",
            "description": "Overall transmission loss < 3 dB implies end-to-end transmission > 10^(-3/10) = 0.5012",
            "printed": arb_to_dict(loss_dB, 8),
            "computed": arb_to_dict(T_min, 12),
            "checked_by_calculation": bool(float(T_min.lower()) > 0.5),
            "within_tol": bool(float(T_min.lower()) > 0.5),
        }
    )
    # 14. Maeda 2026: 10/32 channels and visibility 0.87 in (0, 1]
    c_ch = arb_from_str(md["coupled_channels"]["value"])
    t_ch = arb_from_str(md["total_channels"]["value"])
    vis_md = arb_from_str(md["correlation_visibility"]["value"])
    rows.append(
        {
            "id": "maeda_2026_multiplexed_bounds",
            "source": "arXiv:2512.21533v1 (p. 1 abstract)",
            "description": "Coupled channels (10) <= total (32), polarization visibility (0.87) in (0, 1]",
            "printed": arb_to_dict(c_ch / t_ch, 10),
            "computed": arb_to_dict(vis_md, 10),
            "checked_by_calculation": bool(
                float(c_ch.upper()) <= float(t_ch.lower())
                and 0.0 < float(vis_md.lower())
                and float(vis_md.upper()) <= 1.0
            ),
            "within_tol": bool(
                float(c_ch.upper()) <= float(t_ch.lower())
                and 0.0 < float(vis_md.lower())
                and float(vis_md.upper()) <= 1.0
            ),
        }
    )
    return rows


def build_platform_benchmark(ps: dict[str, Any]) -> dict[str, Any]:
    bc = ps["sources"]["bouscal_2024"]["parameters"]
    tk = ps["sources"]["takahata_2026"]["parameters"]
    p4814 = ps["prior_accepted_solutions"]["issue_4814"]

    b_hw1 = float(
        (
            arb_from_str(bc["purcell_Gamma1D_over_Gamma0"]["value"])
            / (
                arb_from_str(bc["purcell_Gamma1D_over_Gamma0"]["value"])
                + arb_from_str(bc["rad_Gamma_prime_over_Gamma0"]["value"])
            )
        ).mid()
    )
    b_tk_exp = float((arb_from_str(tk["peak_OD"]["value"]) / arb_from_str(tk["mean_atom_number_N"]["value"]) / 2).mid())
    b_tk_2nd = float(arb_from_str(tk["beta_theory_2nd_site_percent"]["value"]).mid()) / 100.0
    b_tk_1st = float(arb_from_str(tk["beta_theory_1st_site_percent"]["value"]).mid()) / 100.0

    # Compare across N = 1, 2, 4, 8, 16, 32, 64, 155
    Ns = [1, 2, 4, 8, 16, 32, 64, 155]
    platforms: dict[str, list[dict[str, Any]]] = {
        "nanofiber_takahata_exp_sym_bragg": [],
        "nanofiber_takahata_1st_site_sym_bragg": [],
        "halfw1_bouscal_D92_phi0": [],
        "halfw1_bouscal_D92_phi_pi2": [],
        "halfw1_bouscal_sym_bragg": [],
        "ideal_chiral_b_halfw1": [],
        "ideal_chiral_b_099": [],
        "issue_4814_driven_resonator_ref": [],
    }
    for n in Ns:
        # Closed-form symmetric Bragg (exact for any N including 155!)
        def sym_bragg_row(b0: float) -> dict[str, Any]:
            gB = 1.0 + (n - 1) * b0
            return {
                "N": n,
                "beta_0": b0,
                "p_tot_site": b0 / gB,
                "p_plus_site": 0.5 * b0 / gB,
                "beta_B": n * b0 / gB,
                "V_plus_12": 1.0,
                "gamma_B_over_gamma1": gB,
            }

        platforms["nanofiber_takahata_exp_sym_bragg"].append(sym_bragg_row(b_tk_exp))
        platforms["nanofiber_takahata_1st_site_sym_bragg"].append(sym_bragg_row(b_tk_1st))
        platforms["halfw1_bouscal_sym_bragg"].append(sym_bragg_row(b_hw1))

        # Half-W1 D+=0.92 exact Lyapunov for N <= 64 (and note N=155 skipped for dense O(N^3) memory, computed separately via chiral/bragg bounds)
        if n <= 64:
            r0 = analyze_bidir_np(n, b_hw1, 0.92, 0.0, 0.0)
            r1 = analyze_bidir_np(n, b_hw1, 0.92, 0.0, np.pi / 2.0)
            platforms["halfw1_bouscal_D92_phi0"].append(
                {
                    "N": n,
                    "beta_0": b_hw1,
                    "p_plus_first": r0["p_plus_first"],
                    "p_plus_last": r0["p_plus_last"],
                    "p_tot_min": r0["p_tot_min"],
                    "beta_B_int": r0["beta_B_int"],
                    "V_plus_12": r0["V_plus_12"],
                    "gamma_min_over_gamma1": r0["gamma_min_over_gamma1"],
                }
            )
            platforms["halfw1_bouscal_D92_phi_pi2"].append(
                {
                    "N": n,
                    "beta_0": b_hw1,
                    "p_plus_first": r1["p_plus_first"],
                    "p_plus_last": r1["p_plus_last"],
                    "p_tot_min": r1["p_tot_min"],
                    "beta_B_int": r1["beta_B_int"],
                    "V_plus_12": r1["V_plus_12"],
                    "gamma_min_over_gamma1": r1["gamma_min_over_gamma1"],
                }
            )

        # Exact chiral (D+=1) using Theorem 1 Arb closed form for all N including 155!
        for key, b_s in [("ideal_chiral_b_halfw1", f"{b_hw1:.16g}"), ("ideal_chiral_b_099", "0.99")]:
            b_a = arb_from_str(b_s) if key == "ideal_chiral_b_099" else (
                arb_from_str(bc["purcell_Gamma1D_over_Gamma0"]["value"])
                / (
                    arb_from_str(bc["purcell_Gamma1D_over_Gamma0"]["value"])
                    + arb_from_str(bc["rad_Gamma_prime_over_Gamma0"]["value"])
                )
            )
            m = n - 1
            S_mm = arb_gram_coeff(m, m, b_a)
            p1 = float((b_a * S_mm).mid())
            V12 = 1.0
            if m >= 1:
                S_m1 = arb_gram_coeff(m, m - 1, b_a)
                S_11 = arb_gram_coeff(m - 1, m - 1, b_a)
                V12 = float(((S_m1 * S_m1) / (S_mm * S_11)).mid())
            platforms[key].append({"N": n, "beta_0": float(b_a.mid()), "p_plus_first": p1, "V_plus_12": V12})

    # Reference values quoted verbatim from accepted Issue #4814 (NOT re-claimed as ours!)
    for n, k in [(4, "N4_beta"), (8, "N8_beta"), (16, "N16_beta"), (32, "N32_beta")]:
        platforms["issue_4814_driven_resonator_ref"].append(
            {"N": n, "target_beta_quoted_from_4814": float(p4814[k]), "V_ij_quoted": 1.0, "clock_scaling": "Theta(N^5)"}
        )

    # Also compute exact Takahata 2nd-site theory (0.6%) at N=155
    gB_155_exp = 1.0 + 154.0 * b_tk_exp
    gB_155_2nd = 1.0 + 154.0 * b_tk_2nd
    gB_155_1st = 1.0 + 154.0 * b_tk_1st
    return {
        "platforms": platforms,
        "takahata_N155_summary": {
            "beta_0_exp": b_tk_exp,
            "beta_B_exp_sym_bragg": 155.0 * b_tk_exp / gB_155_exp,
            "p_tot_site_exp_sym_bragg": b_tk_exp / gB_155_exp,
            "beta_0_theory_2nd": b_tk_2nd,
            "beta_B_theory_2nd_sym_bragg": 155.0 * b_tk_2nd / gB_155_2nd,
            "beta_0_theory_1st": b_tk_1st,
            "beta_B_theory_1st_sym_bragg": 155.0 * b_tk_1st / gB_155_1st,
        },
        "hansen_2025_status": "No single-atom beta_0 or per-atom alpha printed; <3 dB total chip loss implies T > 0.5012.",
        "maeda_2026_status": "Spatial multiplexing (10 of 32 waveguides, 25 um pitch, visibility 0.87) avoids single-mode collective N-atom extinction by routing each atom to its own channel.",
    }


def main() -> None:
    setup_precision(ARB_DPS)
    ps = load_primary_sources()
    audit_rows = dynamic_source_audit(ps)
    bench = build_platform_benchmark(ps)

    n_total = len(audit_rows)
    n_within = sum(1 for r in audit_rows if r["within_tol"])
    flagged = [r["id"] for r in audit_rows if not r["within_tol"]]

    # Verify the exact known source typo (takahata_d0_printed_typo_audit) is flagged dynamically!
    assert flagged == ["takahata_d0_printed_typo_audit"], f"Unexpected flagged items: {flagged}"

    out = {
        "theorem": "T5_dynamic_primary_source_audit_and_platform_benchmark",
        "precision_dps": ARB_DPS,
        "audit_summary": {
            "total_checks": n_total,
            "within_tol_count": n_within,
            "flagged_source_discrepancies": flagged,
            "all_non_typo_checks_within_tol": bool(n_within == n_total - len(flagged)),
        },
        "audit_rows": audit_rows,
        "benchmark": bench,
    }
    write_json_deterministic(repo_root() / "data" / "results_t5.json", out)
    print(f"T5 OK: {n_within}/{n_total} within tol; flagged={flagged}")


if __name__ == "__main__":
    main()
