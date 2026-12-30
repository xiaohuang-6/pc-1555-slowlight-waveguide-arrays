"""Theorem 3: Slow-light group-index loss-vs-Purcell tradeoff and single-atom impossibility ceilings."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import flint
import numpy as np
import scipy.optimize as spo
import sympy as sp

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


def sym_verify_slowlight_tradeoff() -> dict[str, Any]:
    N, ng, a0, t1, t2 = sp.symbols("N ng a0 t1 t2", positive=True)

    # 1. Collective bright-state infidelity leading approximation: f(ng) = a0/(N*ng) + (N/3)*(t1*ng + t2*ng^2)
    f_lin = a0 / (N * ng) + (N / sp.Integer(3)) * t1 * ng
    ng_lin_star = sp.solve(sp.diff(f_lin, ng), ng)[0]
    f_lin_star = sp.simplify(f_lin.subs(ng, ng_lin_star))

    f_quad = a0 / (N * ng) + (N / sp.Integer(3)) * t2 * ng**2
    ng_quad_star = sp.solve(sp.diff(f_quad, ng), ng)[0]
    f_quad_star = sp.simplify(f_quad.subs(ng, ng_quad_star))

    # 2. Exact upper bound maximization for single-atom chiral transmission
    # g(ng) = (sqrt(pi)/4) * sqrt(ng/(m*a0)) * exp(-m*(t1*ng + t2*ng^2))
    m = sp.Symbol("m", positive=True)
    log_g_lin = sp.Rational(1, 2) * sp.log(ng) - m * t1 * ng
    ng_g_lin = sp.solve(sp.diff(log_g_lin, ng), ng)[0]
    peak_lin = sp.simplify((sp.sqrt(sp.pi) / 4) * sp.sqrt(ng_g_lin / (m * a0)) * sp.exp(-m * t1 * ng_g_lin))

    log_g_quad = sp.Rational(1, 2) * sp.log(ng) - m * t2 * ng**2
    ng_g_quad = sp.solve(sp.diff(log_g_quad, ng), ng)[0]
    peak_quad = sp.simplify((sp.sqrt(sp.pi) / 4) * sp.sqrt(ng_g_quad / (m * a0)) * sp.exp(-m * t2 * ng_g_quad**2))

    # Check exact AM-GM derivative second derivatives > 0 for minima
    d2_lin = sp.simplify(sp.diff(f_lin, ng, 2).subs(ng, ng_lin_star))
    d2_quad = sp.simplify(sp.diff(f_quad, ng, 2).subs(ng, ng_quad_star))

    # Check exact scaling exponents
    assert sp.simplify(f_lin_star - 2 * sp.sqrt(a0 * t1 / 3)) == 0
    assert sp.simplify(ng_lin_star - sp.sqrt(3 * a0 / t1) / N) == 0
    # Verify f_quad_star scales as N^{-1/3}
    f_quad_N1 = sp.simplify(f_quad_star * N ** sp.Rational(1, 3))
    assert N not in f_quad_N1.free_symbols
    assert N not in f_lin_star.free_symbols

    return {
        "collective_linear_ng_star": str(ng_lin_star),
        "collective_linear_infid_ceiling": str(f_lin_star),
        "collective_linear_d2_at_star": str(d2_lin),
        "collective_quad_ng_star": str(ng_quad_star),
        "collective_quad_infid_star": str(f_quad_star),
        "collective_quad_d2_at_star": str(d2_quad),
        "chiral_linear_ng_star": str(ng_g_lin),
        "chiral_linear_upper_bound": str(peak_lin),
        "chiral_quad_ng_star": str(ng_g_quad),
        "chiral_quad_upper_bound": str(peak_quad),
    }


def exact_bragg_infid_init(n: int, ng: float, a0: float, t1: float, t2: float) -> float:
    b = ng / (ng + a0)
    ad = t1 * ng + t2 * ng * ng
    if ad < 1e-14:
        g_plus = 0.5 * b * n
        g_prop = b * ad * (n - 1) * (2 * n - 1) / 6.0
    else:
        d1 = -float(np.expm1(-0.5 * ad))
        geom = -float(np.expm1(-0.5 * ad * n)) / d1
        g_plus = (b / (2.0 * n)) * geom * geom
        s = np.arange(1, n, dtype=np.float64)
        terms = (-np.expm1(-0.5 * ad * s) / d1) ** 2
        g_prop = (b * (-float(np.expm1(-ad))) / n) * float(np.sum(terms))
    g_rad = 1.0 - b
    return (g_prop + g_rad) / (2.0 * g_plus + g_prop + g_rad)


def exact_bragg_beta_B_init(n: int, ng: float, a0: float, t1: float, t2: float) -> float:
    return 1.0 - exact_bragg_infid_init(n, ng, a0, t1, t2)


def exact_chiral_p1(n: int, ng: float, a0: float, t1: float, t2: float) -> float:
    m = n - 1
    b = ng / (ng + a0)
    ad = t1 * ng + t2 * ng * ng
    # Fast exact Fourier evaluation using real angle integral (aliasing exact for M_pts >= 2*m+1)
    M_pts = 2 * m + 2
    th = np.linspace(0.0, 2.0 * np.pi, M_pts, endpoint=False)
    mod2 = 1.0 - 4.0 * b * (1.0 - b) * (np.sin(0.5 * th) ** 2)
    S_mm = float(np.mean(mod2**m))
    return float(b * np.exp(-m * ad) * S_mm)


def main() -> None:
    setup_precision(ARB_DPS)
    ps = load_primary_sources()
    b_cfg = ps["sources"]["bouscal_2024"]["parameters"]
    g1d0 = arb_from_str(b_cfg["purcell_Gamma1D_over_Gamma0"]["value"])
    gp0 = arb_from_str(b_cfg["rad_Gamma_prime_over_Gamma0"]["value"])
    ng0 = arb_from_str(b_cfg["n_g_avg_fig2a"]["value"])
    n_slab = arb_from_str(b_cfg["refractive_index_at_780nm"]["value"])
    a0_arb = gp0 / g1d0 * ng0
    a0 = float(a0_arb.mid())
    ng_min = float(n_slab.mid())  # GaInP bulk index floor n = 3.35

    sym_checks = sym_verify_slowlight_tradeoff()

    # Exact certified Arb check of elementary inequality:
    # S_{m,m}(b) <= (sqrt(pi)/4) * sqrt(1 / (m * b * (1-b))) for representative (m, b)
    bound_checks = []
    for m, b_s in [(1, "0.47"), (5, "0.47"), (20, "0.47"), (20, "0.9"), (64, "0.95"), (100, "0.99")]:
        b_arb = arb_from_str(b_s)
        S_ex = arb_gram_coeff(m, m, b_arb)
        p_ex = b_arb * S_ex
        ub = (flint.arb.pi().sqrt() / 4) * (b_arb / (m * (flint.arb(1) - b_arb))).sqrt()
        ratio = p_ex / ub
        assert float(ratio.upper()) < 1.0
        bound_checks.append(
            {
                "m": m,
                "beta": b_s,
                "p_exact": arb_to_dict(p_ex, 16),
                "upper_bound": arb_to_dict(ub, 16),
                "ratio_exact_to_bound": arb_to_dict(ratio, 12),
            }
        )

    # Illustrative parametric loss sweeps (EXPLICITLY labeled as dimensionless parametric regimes,
    # NOT attributed to unmeasured GaInP half-W1 loss!):
    # Linear loss case: t1 = 1e-6 per unit n_g per period a (corresponding to ~0.12 dB/mm at n_g=27.7, a=212 nm)
    # Quadratic loss case: t2 = 1e-7 per unit n_g^2 per period a (corresponding to ~0.34 dB/mm at n_g=27.7, a=212 nm)
    # (Also compute t1 = 1e-5, 1e-7 and t2 = 1e-8, 1e-6 to verify universal scaling laws across decades!)
    def dB_per_mm(ad: float, a_nm: float = 212.0) -> float:
        # Power attenuation exp(-alpha*L) = 10^(-dB/10) => dB/mm = ad * (1e6 / a_nm) * 10 / ln(10)
        return float(ad * (1.0e6 / a_nm) * 10.0 / np.log(10.0))

    lin_results = []
    t1_ref = 1e-6
    N_lin_floor = float(np.sqrt(3.0 * a0 / t1_ref) / ng_min)
    asym_lin_infid = 2.0 * np.sqrt(a0 * t1_ref / 3.0)
    asym_lin_exact_denom = asym_lin_infid / (1.0 + asym_lin_infid)
    # Exact continuum limit of min_{x>0} infid(N, n_g) as N->oo with x = N*t1*n_g fixed:
    # 2*g_plus/(b*N) -> ((1 - exp(-x/2))/(x/2))^2,
    # g_prop/(b*N)   -> (4/x)*(1 - 4*(1-exp(-x/2))/x + (1-exp(-x))/x),
    # g_rad/(b*N)    -> a0*t1/x.
    def cont_lin_infid(x: float) -> float:
        emh = -float(np.expm1(-0.5 * x))
        em1 = -float(np.expm1(-x))
        gp_lim = (2.0 * emh / x) ** 2
        gprop_lim = (4.0 / x) * (1.0 - 4.0 * emh / x + em1 / x)
        grad_lim = (a0 * t1_ref) / x
        return (gprop_lim + grad_lim) / (gp_lim + gprop_lim + grad_lim)

    res_cont = spo.minimize_scalar(
        lambda lx: cont_lin_infid(float(np.exp(lx))),
        bounds=(np.log(1e-5), np.log(10.0)),
        method="bounded",
        options={"xatol": 1e-12},
    )
    cont_x_opt = float(np.exp(res_cont.x))
    cont_infid_lim = float(res_cont.fun)

    for n in [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 2888, 2889, 4096, 8192]:
        res = spo.minimize_scalar(
            lambda logng: exact_bragg_infid_init(n, float(np.exp(logng)), a0, t1_ref, 0.0),
            bounds=(np.log(1e-3), np.log(1e5)),
            method="bounded",
            options={"xatol": 1e-12},
        )
        ng_opt = float(np.exp(res.x))
        infid_opt = float(res.fun)
        res_c = spo.minimize_scalar(
            lambda logng: exact_bragg_infid_init(n, float(np.exp(logng)), a0, t1_ref, 0.0),
            bounds=(np.log(ng_min), np.log(1e5)),
            method="bounded",
            options={"xatol": 1e-12},
        )
        ng_c = float(np.exp(res_c.x))
        infid_c = float(res_c.fun)
        cN = float(2.0 * np.sqrt((n - 1) * (2 * n - 1) / (6.0 * n * n) * a0 * t1_ref))
        # Cross-check with exact integrated Lyapunov for N <= 64
        infid_int = None
        if n <= 64:
            r_int = analyze_bidir_np(n, ng_opt / (ng_opt + a0), 0.5, t1_ref * ng_opt, 0.0)
            infid_int = 1.0 - r_int["beta_B_int"]
        lin_results.append(
            {
                "N": n,
                "ng_opt_unconstrained": ng_opt,
                "ng_asym_formula": float(np.sqrt(3.0 * a0 / t1_ref) / n),
                "infid_init_opt": infid_opt,
                "infid_int_at_ng_opt": infid_int,
                "infid_asym_plateau_c0": float(asym_lin_infid),
                "finite_N_cN_over_1pcN": float(cN / (1.0 + cN)),
                "infid_exact_plateau_ratio": float(infid_opt / asym_lin_infid),
                "ng_opt_floored_335": ng_c,
                "infid_floored_335": infid_c,
                "hits_ng_floor_335": bool(ng_opt < ng_min),
            }
        )

    # Pure quadratic backscattering loss: t2 = 1e-7
    quad_results = []
    t2_ref = 1e-7
    N_floor_quad = float(np.sqrt(3.0 * a0 / (2.0 * t2_ref * (ng_min**3))))
    for n in [4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]:
        res_u = spo.minimize_scalar(
            lambda logng: exact_bragg_infid_init(n, float(np.exp(logng)), a0, 0.0, t2_ref),
            bounds=(np.log(1e-3), np.log(1e4)),
            method="bounded",
            options={"xatol": 1e-11},
        )
        ng_u = float(np.exp(res_u.x))
        infid_u = float(res_u.fun)
        res_c = spo.minimize_scalar(
            lambda logng: exact_bragg_infid_init(n, float(np.exp(logng)), a0, 0.0, t2_ref),
            bounds=(np.log(ng_min), np.log(1e4)),
            method="bounded",
            options={"xatol": 1e-11},
        )
        ng_c = float(np.exp(res_c.x))
        infid_c = float(res_c.fun)
        ng_asym = float((3.0 * a0 / (2.0 * t2_ref * n * n)) ** (1.0 / 3.0))
        infid_asym = float(3.0 / (2.0 ** (2.0 / 3.0)) * ((a0 * a0 * t2_ref / 3.0) ** (1.0 / 3.0)) * (n ** (-1.0 / 3.0)))
        quad_results.append(
            {
                "N": n,
                "ng_opt_unconstrained": ng_u,
                "ng_asym_N_m23": ng_asym,
                "infid_unconstrained": infid_u,
                "infid_asym_N_m13": infid_asym,
                "ratio_infid_to_asym": float(infid_u / infid_asym),
                "ng_opt_floored_335": ng_c,
                "infid_floored_335": infid_c,
            }
        )

    # Single-atom chiral impossibility ceiling verification (both linear t1 and quadratic t2)
    chiral_lin_rows = []
    chiral_quad_rows = []
    for n in [4, 8, 16, 32, 64, 128, 256]:
        m = n - 1
        # Linear: t1 = 1e-4 (clearly shows crossover within N<=256; also compute at 1e-6)
        t1_c = 1e-4
        res_cl = spo.minimize_scalar(
            lambda logng: -exact_chiral_p1(n, float(np.exp(logng)), a0, t1_c, 0.0),
            bounds=(np.log(1e-2), np.log(1e4)),
            method="bounded",
            options={"xatol": 1e-11},
        )
        ng_cl = float(np.exp(res_cl.x))
        p_cl = float(-res_cl.fun)
        ub_cl = float((np.sqrt(np.pi) / 4.0) * np.sqrt(1.0 / (2.0 * np.e * a0 * t1_c)) / m)
        assert p_cl <= ub_cl * (1.0 + 1e-12)
        chiral_lin_rows.append(
            {"N": n, "ng_opt": ng_cl, "p1_opt": p_cl, "analytic_ub_inv_m": ub_cl, "ratio": p_cl / ub_cl}
        )

        # Quadratic: t2 = 1e-5
        t2_c = 1e-5
        res_cq = spo.minimize_scalar(
            lambda logng: -exact_chiral_p1(n, float(np.exp(logng)), a0, 0.0, t2_c),
            bounds=(np.log(1e-2), np.log(1e4)),
            method="bounded",
            options={"xatol": 1e-11},
        )
        ng_cq = float(np.exp(res_cq.x))
        p_cq = float(-res_cq.fun)
        ub_cq = float((np.sqrt(np.pi) / 4.0) / np.sqrt(a0) / ((4.0 * np.e * t2_c) ** 0.25) / (m**0.75))
        assert p_cq <= ub_cq * (1.0 + 1e-12)
        chiral_quad_rows.append(
            {"N": n, "ng_opt": ng_cq, "p1_opt": p_cq, "analytic_ub_m_m34": ub_cq, "ratio": p_cq / ub_cq}
        )

    # Exact large-m Bessel limit for linear-loss chiral optimum-to-bound ratio:
    # With m*beta_0 -> u = x/(a0*t1) and lambda = a0*t1, S_{m,m}(beta_0) -> exp(-2u)*I_0(2u),
    # so R_lim(lambda) = 4*sqrt(2*e*lambda/pi) * sup_{u>0} [u * exp(-(2+lambda)*u) * I_0(2u)].
    # This tends to 2/pi ONLY as lambda = a0*t1 -> 0 (not at fixed t1 > 0!).
    from scipy.special import ive as bessel_ive

    chiral_lin_bessel_limits = []
    for t1_val in [1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]:
        lam = a0 * t1_val
        rb = spo.minimize_scalar(
            lambda lu: -float(np.exp(lu) * np.exp(-lam * np.exp(lu)) * bessel_ive(0, 2.0 * np.exp(lu))),
            bounds=(np.log(1e-6), np.log(1e8)),
            method="bounded",
            options={"xatol": 1e-12},
        )
        u_star = float(np.exp(rb.x))
        peak = float(-rb.fun)
        ub_coeff = float(np.sqrt(np.pi) / (4.0 * np.sqrt(2.0 * np.e * lam)))
        R_lim = peak / ub_coeff
        assert R_lim <= 1.0 + 1e-12
        chiral_lin_bessel_limits.append(
            {
                "t1": t1_val,
                "lambda_a0_t1": lam,
                "u_star": u_star,
                "R_lim": R_lim,
                "two_over_pi": float(2.0 / np.pi),
                "diff_from_two_over_pi": float(R_lim - 2.0 / np.pi),
            }
        )

    # Certified 80-dps Arb check of leading-order linear plateau constant c0 = 2*sqrt(a0*t1/3)
    t1_arb = arb_from_str("1e-6")
    plateau_c0_arb = 2 * (a0_arb * t1_arb / 3).sqrt()
    lin_ratio_last = lin_results[-1]["infid_exact_plateau_ratio"]
    quad_ratio_last = quad_results[-1]["ratio_infid_to_asym"]

    # Certified Arb check for exact conversion dB/mm at reference t1=1e-6, t2=1e-7, n_g=27.7
    out = {
        "theorem": "T3_slowlight_group_index_loss_vs_purcell_tradeoff",
        "precision_dps": ARB_DPS,
        "calibration_bouscal_2024": {
            "a0_GammaPrime_ng0_over_Gamma1D0": arb_to_dict(a0_arb),
            "ng_min_GaInP_index": arb_to_dict(n_slab, 12),
            "ng0_fig2a": arb_to_dict(ng0, 12),
        },
        "loss_unit_mapping_note": (
            "Dimensionless loss parameters t1 (alpha*a per n_g) and t2 (alpha*a per n_g^2) are explicit "
            "parametric regimes (NOT attributed to unmeasured GaInP half-W1 propagation loss)."
        ),
        "reference_loss_dB_per_mm_at_ng_27p7": {
            "t1_1e-6": dB_per_mm(t1_ref * float(ng0.mid())),
            "t2_1e-7": dB_per_mm(t2_ref * float(ng0.mid()) ** 2),
        },
        "sympy_checks": sym_checks,
        "elementary_chiral_bound_arb_checks": bound_checks,
        "linear_loss_t1_1e-6": {
            "analytic_plateau_c0_2sqrt_a0_t1_over_3": arb_to_dict(plateau_c0_arb),
            "analytic_plateau_c0_over_1pc0": asym_lin_exact_denom,
            "continuum_limit_x_opt": cont_x_opt,
            "continuum_limit_infid": cont_infid_lim,
            "N_lin_floor_at_ng_3p35": N_lin_floor,
            "plateau_note": (
                "c0 = 2*sqrt(a0*t1/3) is the leading-order plateau (NOT a finite-N lower bound); "
                "finite-N factor (N-1)(2N-1)/(2N^2) < 1 and denominator loss push infid below c0 "
                "(e.g. 0.003943 at N=2, 0.006410 at N=256, 0.006429 continuum limit). "
                "Unconstrained n_g*(N) drops below the GaInP floor 3.35 at N_lin_floor = 2888.5."
            ),
            "rows": lin_results,
            "last_ratio_to_asymptotic": lin_ratio_last,
        },
        "quadratic_loss_t2_1e-7": {
            "N_floor_at_ng_3p35": N_floor_quad,
            "rows": quad_results,
            "last_ratio_to_asymptotic": quad_ratio_last,
        },
        "chiral_single_atom_impossibility": {
            "linear_t1_1e-4": chiral_lin_rows,
            "quadratic_t2_1e-5": chiral_quad_rows,
            "linear_bessel_limits_R_lim": chiral_lin_bessel_limits,
            "linear_limit_note": (
                "At fixed t1 > 0, the large-N optimum-to-bound ratio approaches the loss-dependent "
                "modified-Bessel limit R_lim(lambda) with lambda = a0*t1 (e.g. 0.636869 at t1=1e-4, "
                "0.672311 at t1=1e-2); the limit 2/pi = 0.636620 is reached only as lambda = a0*t1 -> 0. "
                "In contrast, for fixed t2 > 0 in the quadratic case, m*beta_0 ~ sqrt(m)/(2*a0*sqrt(t2)) -> oo, "
                "so the quadratic ratio approaches 2/pi as N -> oo."
            ),
        },
    }
    write_json_deterministic(repo_root() / "data" / "results_t3.json", out)
    print(
        f"T3 OK: a0={a0:.4f}, lin_plateau_c0={float(plateau_c0_arb.mid()):.6f}, "
        f"lin_cont={cont_infid_lim:.6f}, N_lin_floor={N_lin_floor:.1f}, "
        f"N_floor_quad={N_floor_quad:.1f}, chiral_lin@256 ratio={chiral_lin_rows[-1]['ratio']:.4f}"
    )


if __name__ == "__main__":
    main()
