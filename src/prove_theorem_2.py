"""Theorem 2: Exact bidirectional lossy waveguide-QED model, Bragg loss law c_L = 1/3, half-W1 array, and subradiant floor."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import flint
import numpy as np
import scipy.linalg as la
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    ARB_DPS,
    acb_eye,
    arb_from_str,
    arb_max_norm_err,
    arb_solve_lyapunov_complex,
    arb_to_dict,
    enforce_no_optimize,
    load_primary_sources,
    repo_root,
    setup_precision,
    write_json_deterministic,
)

enforce_no_optimize()


def sym_verify_bidirectional_model(max_n: int = 4) -> dict[str, Any]:
    b, Dp, Dm, eta = sp.symbols("b Dp Dm eta", positive=True)
    phi = sp.Symbol("phi", real=True)
    s_loss, s_rad = sp.symbols("s_loss s_rad", positive=True)
    # Exact physical domain: 0 < b < 1, 0 < eta < 1, Dp + Dm = 1, s_loss^2 = 1 - eta^2, s_rad^2 = 1 - b
    nonzero_energy = 0

    for n in range(1, max_n + 1):
        A = sp.zeros(n, n)
        for i in range(n):
            A[i, i] = -sp.Rational(1, 2)
            for j in range(n):
                if j > i:
                    A[j, i] = -b * Dp * (eta ** (j - i)) * sp.exp(sp.I * phi * (j - i))
                elif j < i:
                    A[j, i] = -b * Dm * (eta ** (i - j)) * sp.exp(sp.I * phi * (i - j))
        Lp = sp.Matrix(
            1, n, lambda _, j: sp.sqrt(b * Dp) * (eta ** (n - 1 - j)) * sp.exp(sp.I * phi * (n - 1 - j))
        )
        Lm = sp.Matrix(
            1, n, lambda _, j: sp.sqrt(b * Dm) * (eta**j) * sp.exp(sp.I * phi * j)
        )
        Mp_rows = []
        Mm_rows = []
        for s in range(n - 1):
            Mp_rows.append([
                sp.sqrt(b * Dp) * s_loss * (eta ** (s - j)) * sp.exp(sp.I * phi * (s - j))
                if j <= s
                else sp.Integer(0)
                for j in range(n)
            ])
            Mm_rows.append([
                sp.sqrt(b * Dm) * s_loss * (eta ** (j - s - 1)) * sp.exp(sp.I * phi * (j - s - 1))
                if j >= s + 1
                else sp.Integer(0)
                for j in range(n)
            ])
        R_rad = s_rad * sp.eye(n)
        rhs = Lp.conjugate().T * Lp + Lm.conjugate().T * Lm + R_rad.conjugate().T * R_rad
        if n > 1:
            Mp = sp.Matrix(Mp_rows)
            Mm = sp.Matrix(Mm_rows)
            rhs = rhs + Mp.conjugate().T * Mp + Mm.conjugate().T * Mm
        diff = sp.simplify(
            (-(A + A.conjugate().T) - rhs).subs(
                {s_loss**2: 1 - eta**2, s_rad**2: 1 - b, Dm: 1 - Dp}
            )
        )
        for entry in diff:
            if entry != 0:
                nonzero_energy += 1

    # Exact closed-form Bragg initial rates and propagation-loss coefficient c_L
    # For N atoms, phi = 0, Dp = Dm = 1/2, eta = exp(-x/2) where x = alpha*d
    N, x, eps = sp.symbols("N x eps", positive=True)
    # Leading-order expansion of exact sum S_prop = sum_{s=0}^{N-2} ((1 - exp(-(s+1)*x/2))/(1 - exp(-x/2)))^2
    # At x -> 0: ((1-exp(-(s+1)x/2))/(1-exp(-x/2))) -> s+1, so sum = (N-1)*N*(2*N-1)/6
    s_idx = sp.Symbol("s", integer=True, nonnegative=True)
    sum_sq = sp.factor(sp.summation((s_idx + 1) ** 2, (s_idx, 0, N - 2)))
    expected_sq = sp.factor((N - 1) * N * (2 * N - 1) / 6)
    sum_sq_err = sp.simplify(sum_sq - expected_sq)

    # Exact Bragg lossless closed forms for arbitrary N
    g_B = 1 + (N - 1) * b
    p_single = b / g_B
    b_B = N * b / g_B
    gap_check = sp.simplify(b_B - N * p_single)
    infid_B = sp.simplify(1 - b_B)
    expected_infid_B = (1 - b) / (1 + (N - 1) * b)
    infid_err = sp.simplify(infid_B - expected_infid_B)

    # Exact O(alpha*d) coefficient of Gamma_{B,prop} / Gamma_B
    c_L_N = sp.simplify(sum_sq / (N**3 * b))
    c_L_limit = sp.limit(sum_sq / (N**3), N, sp.oo)

    # Exact O(alpha*d) expansion of exact Bragg initial branching beta_B^init for N=2,3,4
    bragg_taylor = {}
    for n in [2, 3, 4]:
        et = sp.exp(-eps / 2)
        g_plus = (b / (2 * n)) * sum(et ** (n - 1 - j) for j in range(n)) ** 2
        g_minus = (b / (2 * n)) * sum(et**j for j in range(n)) ** 2
        g_prop = (b * (1 - et**2) / n) * sum(
            sum(et ** (s - j) for j in range(s + 1)) ** 2 for s in range(n - 1)
        )
        g_rad = 1 - b
        g_tot = g_plus + g_minus + g_prop + g_rad
        beta_init = (g_plus + g_minus) / g_tot
        ser = sp.series(beta_init, eps, 0, 2).removeO()
        coeff_eps = sp.simplify(ser.coeff(eps, 1))
        # Exact analytical formula: - (1-b) * (N-1)/2 * ... wait compare with closed form!
        g_guid0 = n * b
        g_tot0 = 1 + (n - 1) * b
        dg_guid = -n * b * (n - 1) / 2
        dg_prop = b * (n - 1) * (2 * n - 1) / 6
        expected_coeff = sp.simplify((dg_guid * g_tot0 - n * b * (dg_guid + dg_prop)) / (g_tot0**2))
        diff_c = sp.simplify(coeff_eps - expected_coeff)
        assert diff_c == 0
        bragg_taylor[str(n)] = {
            "d_beta_d_alphad_at_0": str(expected_coeff),
            "check_diff": str(diff_c),
        }

    # Exact asymptotic limit of -d(beta_B^init)/d(alpha*d) / N at beta_0 = 1: 1/3
    dg_g = -N * b * (N - 1) / 2
    dg_p = b * (N - 1) * (2 * N - 1) / 6
    gt0 = 1 + (N - 1) * b
    exact_slope = sp.simplify(-(dg_g * gt0 - N * b * (dg_g + dg_p)) / (gt0**2))
    slope_over_N_b1 = sp.limit((exact_slope / N).subs(b, 1), N, sp.oo)
    # Exact check of ratio: also check slope_over_N for fixed b < 1 as N -> inf!
    slope_over_N_fixed_b = sp.limit(exact_slope / N, N, sp.oo)

    assert nonzero_energy == 0
    assert sum_sq_err == 0 and gap_check == 0 and infid_err == 0
    assert c_L_limit == sp.Rational(1, 3)
    assert slope_over_N_b1 == sp.Rational(1, 3)
    assert slope_over_N_fixed_b == sp.Rational(1, 3)

    return {
        "max_n_energy_checked": max_n,
        "energy_conservation_nonzero_entries": nonzero_energy,
        "prop_loss_sum_sq_formula": str(sum_sq),
        "prop_loss_sum_sq_err": str(sum_sq_err),
        "bragg_lossless_beta_B": str(b_B),
        "bragg_lossless_infidelity_err": str(infid_err),
        "bragg_exact_c_L_limit_b1": str(slope_over_N_b1),
        "bragg_exact_c_L_limit_fixed_b": str(slope_over_N_fixed_b),
        "bragg_taylor_N2_N4": bragg_taylor,
    }


def build_bidir_arb(
    n: int, beta: flint.arb, Dp: flint.arb, eta: flint.arb, phi: flint.arb
) -> tuple[flint.acb_mat, flint.acb_mat, flint.acb_mat, flint.acb_mat, flint.acb_mat]:
    Dm = flint.arb(1) - Dp
    A = flint.acb_mat(n, n)
    Lp = flint.acb_mat(1, n)
    Lm = flint.acb_mat(1, n)
    sbp = (beta * Dp).sqrt()
    sbm = (beta * Dm).sqrt()
    for i in range(n):
        A[i, i] = flint.acb(flint.arb(-1) / 2)
        Lp[0, i] = sbp * (eta ** (n - 1 - i)) * flint.acb(0, phi * (n - 1 - i)).exp()
        Lm[0, i] = sbm * (eta**i) * flint.acb(0, phi * i).exp()
        for j in range(n):
            if j > i:
                d = j - i
                A[j, i] = -beta * Dp * (eta**d) * flint.acb(0, phi * d).exp()
            elif j < i:
                d = i - j
                A[j, i] = -beta * Dm * (eta**d) * flint.acb(0, phi * d).exp()
    if n > 1:
        Mp = flint.acb_mat(n - 1, n)
        Mm = flint.acb_mat(n - 1, n)
        fp = (beta * Dp * (flint.arb(1) - eta * eta)).sqrt()
        fm = (beta * Dm * (flint.arb(1) - eta * eta)).sqrt()
        for s in range(n - 1):
            for j in range(s + 1):
                d = s - j
                Mp[s, j] = fp * (eta**d) * flint.acb(0, phi * d).exp()
            for j in range(s + 1, n):
                d = j - s - 1
                Mm[s, j] = fm * (eta**d) * flint.acb(0, phi * d).exp()
    else:
        Mp = flint.acb_mat(0, n)
        Mm = flint.acb_mat(0, n)
    return A, Lp, Lm, Mp, Mm


def analyze_bidir_arb(
    n: int, beta: flint.arb, Dp: flint.arb, eta: flint.arb, phi: flint.arb
) -> dict[str, Any]:
    A, Lp, Lm, Mp, Mm = build_bidir_arb(n, beta, Dp, eta, phi)
    Qp = Lp.conjugate().transpose() * Lp
    Qm = Lm.conjugate().transpose() * Lm
    Q_prop = (
        Mp.conjugate().transpose() * Mp + Mm.conjugate().transpose() * Mm
        if n > 1
        else flint.acb_mat(n, n)
    )
    Q_rad = acb_eye(n) * (flint.arb(1) - beta)
    Kp = arb_solve_lyapunov_complex(A, Qp)
    Km = arb_solve_lyapunov_complex(A, Qm)
    K_tot = arb_solve_lyapunov_complex(A, Qp + Qm + Q_prop + Q_rad)
    energy_err = arb_max_norm_err(K_tot - acb_eye(n))

    # Bright state |B> = (1/sqrt(N)) * exp(i * phi * j) (phase-matched forward Bragg/guided wave)
    v = flint.acb_mat(n, 1)
    inv_sn = flint.arb(1) / flint.arb(n).sqrt()
    for j in range(n):
        v[j, 0] = inv_sn * flint.acb(0, phi * j).exp()
    # Integrated branching of |B> into (+, -, tot)
    bB_p = (v.conjugate().transpose() * Kp * v)[0, 0].real
    bB_m = (v.conjugate().transpose() * Km * v)[0, 0].real
    bB_int = bB_p + bB_m
    # Initial decay-rate branching of |B>
    gB_p = (v.conjugate().transpose() * Qp * v)[0, 0].real
    gB_m = (v.conjugate().transpose() * Qm * v)[0, 0].real
    gB_tot = (v.conjugate().transpose() * (Qp + Qm + Q_prop + Q_rad) * v)[0, 0].real
    bB_init = (gB_p + gB_m) / gB_tot

    p_p = [Kp[i, i].real for i in range(n)]
    p_m = [Km[i, i].real for i in range(n)]
    p_tot = [p_p[i] + p_m[i] for i in range(n)]
    V_1N = (
        (abs(Kp[0, n - 1]) ** 2) / (p_p[0] * p_p[n - 1])
        if n > 1 and float(p_p[0]) > 0 and float(p_p[n - 1]) > 0
        else flint.arb(1)
    )
    V_12 = (
        (abs(Kp[0, 1]) ** 2) / (p_p[0] * p_p[1])
        if n > 1 and float(p_p[0]) > 0 and float(p_p[1]) > 0
        else flint.arb(1)
    )

    return {
        "N": n,
        "energy_err": f"{float(energy_err.upper()):.3e}",
        "p_plus_first": arb_to_dict(p_p[0]),
        "p_plus_last": arb_to_dict(p_p[n - 1]),
        "p_minus_first": arb_to_dict(p_m[0]),
        "p_minus_last": arb_to_dict(p_m[n - 1]),
        "p_tot_min": arb_to_dict(min(p_tot, key=lambda z: float(z.mid()))),
        "p_tot_max": arb_to_dict(max(p_tot, key=lambda z: float(z.mid()))),
        "V_plus_12": arb_to_dict(V_12),
        "V_plus_1N": arb_to_dict(V_1N),
        "beta_B_int": arb_to_dict(bB_int),
        "beta_B_plus_int": arb_to_dict(bB_p),
        "beta_B_init": arb_to_dict(bB_init),
        "gamma_B_tot": arb_to_dict(gB_tot),
    }


def analyze_bidir_np(n: int, beta: float, Dp: float, ad: float, phi: float) -> dict[str, float]:
    Dm = 1.0 - Dp
    eta = np.exp(-0.5 * ad)
    idx = np.arange(n)
    diff = idx[:, None] - idx[None, :]
    A = -0.5 * np.eye(n, dtype=np.complex128)
    mask_gt = diff > 0
    mask_lt = diff < 0
    A[mask_gt] = -beta * Dp * (eta ** diff[mask_gt]) * np.exp(1j * phi * diff[mask_gt])
    A[mask_lt] = -beta * Dm * (eta ** (-diff[mask_lt])) * np.exp(1j * phi * (-diff[mask_lt]))

    Lp = np.sqrt(beta * Dp) * (eta ** (n - 1 - idx)) * np.exp(1j * phi * (n - 1 - idx))
    Lm = np.sqrt(beta * Dm) * (eta**idx) * np.exp(1j * phi * idx)
    Qp = np.outer(Lp.conj(), Lp)
    Qm = np.outer(Lm.conj(), Lm)
    Kp = la.solve_continuous_lyapunov(A.conj().T, -Qp)
    Km = la.solve_continuous_lyapunov(A.conj().T, -Qm)

    evals = la.eigvals(A)
    rates = -2.0 * evals.real
    gmin = float(np.min(rates))
    gmax = float(np.max(rates))

    v = np.exp(1j * phi * idx) / np.sqrt(n)
    bB_p = float(np.real(v.conj() @ Kp @ v))
    bB_m = float(np.real(v.conj() @ Km @ v))
    bB_int = bB_p + bB_m

    # Initial rates of |B>
    gB_p = float(np.real(v.conj() @ Qp @ v))
    gB_m = float(np.real(v.conj() @ Qm @ v))
    gB_tot = float(np.real(v.conj() @ (-(A + A.conj().T)) @ v))
    bB_init = (gB_p + gB_m) / gB_tot

    pp = np.real(np.diag(Kp))
    pm = np.real(np.diag(Km))
    pt = pp + pm
    V12 = float(abs(Kp[0, 1]) ** 2 / (pp[0] * pp[1])) if n > 1 and pp[0] > 0 and pp[1] > 0 else 1.0
    V1N = float(abs(Kp[0, n - 1]) ** 2 / (pp[0] * pp[n - 1])) if n > 1 and pp[0] > 0 and pp[n - 1] > 0 else 1.0
    return {
        "N": n,
        "p_plus_first": float(pp[0]),
        "p_plus_last": float(pp[-1]),
        "p_minus_first": float(pm[0]),
        "p_minus_last": float(pm[-1]),
        "p_tot_min": float(np.min(pt)),
        "p_tot_max": float(np.max(pt)),
        "beta_B_int": bB_int,
        "beta_B_plus_int": bB_p,
        "beta_B_init": bB_init,
        "V_plus_12": V12,
        "V_plus_1N": V1N,
        "gamma_min_over_gamma1": gmin,
        "gamma_max_over_gamma1": gmax,
    }


def main() -> None:
    setup_precision(ARB_DPS)
    ps = load_primary_sources()
    b_p = arb_from_str(ps["sources"]["bouscal_2024"]["parameters"]["purcell_Gamma1D_over_Gamma0"]["value"])
    gp = arb_from_str(ps["sources"]["bouscal_2024"]["parameters"]["rad_Gamma_prime_over_Gamma0"]["value"])
    beta_halfw1 = b_p / (b_p + gp)
    Dp_halfw1 = arb_from_str(ps["sources"]["bouscal_2024"]["parameters"]["chiral_forward_pol_frac_text"]["value"])
    Dp_halfw1_low = arb_from_str(ps["sources"]["bouscal_2024"]["parameters"]["chiral_forward_pol_frac_fig4_caption"]["value"])

    sym_checks = sym_verify_bidirectional_model(max_n=4)

    # Certified 80-dps Arb checks for N=8 (Bragg, anti-Bragg, half-W1 lossless & lossy)
    arb_checks = {
        "bragg_sym_N8_lossless": analyze_bidir_arb(8, beta_halfw1, arb_from_str("0.5"), arb_from_str("1.0"), arb_from_str("0.0")),
        "antibragg_sym_N8_lossless": analyze_bidir_arb(8, beta_halfw1, arb_from_str("0.5"), arb_from_str("1.0"), flint.arb.pi() / 2),
        "halfw1_N8_phi0_lossless": analyze_bidir_arb(8, beta_halfw1, Dp_halfw1, arb_from_str("1.0"), arb_from_str("0.0")),
        "halfw1_N8_phi_pi2_lossless": analyze_bidir_arb(8, beta_halfw1, Dp_halfw1, arb_from_str("1.0"), flint.arb.pi() / 2),
        "halfw1_N8_phi_pi2_ad001": analyze_bidir_arb(8, beta_halfw1, Dp_halfw1, (-arb_from_str("0.01") / 2).exp(), flint.arb.pi() / 2),
        "halfw1_N8_D91_phi0_lossless": analyze_bidir_arb(8, beta_halfw1, Dp_halfw1_low, arb_from_str("1.0"), arb_from_str("0.0")),
        "bragg_sym_N8_b099_ad1e4": analyze_bidir_arb(8, arb_from_str("0.99"), arb_from_str("0.5"), (-arb_from_str("0.0001") / 2).exp(), arb_from_str("0.0")),
    }
    # Assert energy conservation < 1e-75 in Arb
    for k, rec in arb_checks.items():
        assert float(rec["energy_err"]) < 1e-75, f"Energy err failed for {k}: {rec['energy_err']}"

    # Verify exact Bragg closed-form slope c_L convergence to 1/3
    cL_rows = []
    b99 = 0.99
    ad_small = 1e-5
    for n in [10, 20, 40, 80]:
        r0 = analyze_bidir_np(n, b99, 0.5, 0.0, 0.0)
        r1 = analyze_bidir_np(n, b99, 0.5, ad_small, 0.0)
        cL_int = (r0["beta_B_int"] - r1["beta_B_int"]) / (n * ad_small)
        cL_init = (r0["beta_B_init"] - r1["beta_B_init"]) / (n * ad_small)
        cL_exact_init = (
            (n * b99 * (n - 1) / 2) * (1 + (n - 1) * b99)
            + n * b99 * (b99 * (n - 1) * (2 * n - 1) / 6 - n * b99 * (n - 1) / 2)
        ) / ((1 + (n - 1) * b99) ** 2 * n)
        cL_rows.append(
            {
                "N": n,
                "cL_int": cL_int,
                "cL_init": cL_init,
                "cL_exact_formula_init": float(cL_exact_init),
                "diff_init_formula": abs(cL_init - float(cL_exact_init)),
            }
        )
        assert abs(cL_init - float(cL_exact_init)) < 1e-3

    # Exact optimal N_opt(beta_0, alpha*d) sweep for collective bright state at Bragg spacing
    bragg_loss_curves = {}
    for ad_s in ["0.001", "0.0001", "0.00001"]:
        ad = float(ad_s)
        rows = []
        for n in [1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128]:
            r = analyze_bidir_np(n, float(beta_halfw1.mid()), 0.5, ad, 0.0)
            rows.append(r)
        best = max(rows, key=lambda x: x["beta_B_int"])
        bragg_loss_curves[ad_s] = {
            "rows": rows,
            "best_N_on_grid": best["N"],
            "best_beta_B_int": best["beta_B_int"],
        }

    # Half-W1 (D+=0.92, beta_0=0.71/1.51) N-scaling at phi = 0 (Bragg), pi/2 (anti-Bragg), 0.7 (generic)
    b_f = float(beta_halfw1.mid())
    halfw1_scaling = {}
    for name, Dp, phi in [
        ("halfw1_D92_phi0", 0.92, 0.0),
        ("halfw1_D92_phi_pi2", 0.92, np.pi / 2),
        ("halfw1_D92_phi_07", 0.92, 0.7),
        ("sym_D50_phi0", 0.50, 0.0),
        ("sym_D50_phi_pi2", 0.50, np.pi / 2),
        ("chiral_D100_phi0", 1.00, 0.0),
    ]:
        halfw1_scaling[name] = [
            analyze_bidir_np(n, b_f, Dp, 0.0, phi) for n in [1, 2, 4, 8, 16, 32, 64]
        ]

    # Phase sweep at N=16 for half-W1 (D+=0.92) vs symmetric (D+=0.50)
    phi_sweep = []
    for k in range(25):
        ph = float(np.pi * k / 24.0)
        rh = analyze_bidir_np(16, b_f, 0.92, 0.0, ph)
        rs = analyze_bidir_np(16, b_f, 0.50, 0.0, ph)
        phi_sweep.append(
            {
                "phi_over_pi": k / 24.0,
                "halfw1_p_plus_first": rh["p_plus_first"],
                "halfw1_p_tot_min": rh["p_tot_min"],
                "halfw1_beta_B_int": rh["beta_B_int"],
                "halfw1_beta_B_plus_int": rh["beta_B_plus_int"],
                "sym_p_tot_min": rs["p_tot_min"],
                "sym_beta_B_int": rs["beta_B_int"],
            }
        )

    # Subradiant linewidth floor test: lossless beta_0=1 vs beta_0=0.4702 vs beta_0=1 with ad=1e-3
    subrad_rows = []
    for n in [2, 4, 8, 16, 32, 64]:
        # Use non-Bragg phase phi = pi/3 (generic) to avoid trivial exact dark states at N>=2
        r_ideal = analyze_bidir_np(n, 1.0, 0.5, 0.0, np.pi / 3.0)
        r_loss_prop = analyze_bidir_np(n, 1.0, 0.5, 1e-3, np.pi / 3.0)
        r_halfw1 = analyze_bidir_np(n, b_f, 0.92, 0.0, np.pi / 3.0)
        r_halfw1_sym = analyze_bidir_np(n, b_f, 0.5, 0.0, np.pi / 3.0)
        assert r_halfw1["gamma_min_over_gamma1"] >= (1.0 - b_f) - 1e-12
        assert r_halfw1_sym["gamma_min_over_gamma1"] >= (1.0 - b_f) - 1e-12
        subrad_rows.append(
            {
                "N": n,
                "ideal_b1_lossless_gmin": r_ideal["gamma_min_over_gamma1"],
                "b1_ad1e3_gmin": r_loss_prop["gamma_min_over_gamma1"],
                "halfw1_D92_gmin": r_halfw1["gamma_min_over_gamma1"],
                "halfw1_D50_gmin": r_halfw1_sym["gamma_min_over_gamma1"],
                "rad_floor_1_minus_b": 1.0 - b_f,
            }
        )

    # Also compute exact Bragg analytical ceiling check against Arb for N=8, b=b_halfw1
    b_B_exact_N8 = (8 * beta_halfw1) / (1 + 7 * beta_halfw1)
    b_B_arb_N8 = arb_from_str(arb_checks["bragg_sym_N8_lossless"]["beta_B_int"]["mid"])
    assert float(abs(b_B_exact_N8 - b_B_arb_N8).upper()) < 1e-20

    out = {
        "theorem": "T2_bidirectional_lossy_transfer_bragg_cL_and_halfw1",
        "precision_dps": ARB_DPS,
        "sympy_checks": sym_checks,
        "arb_N8_benchmarks": arb_checks,
        "bragg_cL_convergence": cL_rows,
        "bragg_loss_curves": bragg_loss_curves,
        "halfw1_scaling": halfw1_scaling,
        "phi_sweep_N16": phi_sweep,
        "subradiant_floor_phi_pi3": subrad_rows,
    }
    write_json_deterministic(repo_root() / "data" / "results_t2.json", out)
    print("T2 OK: cL_init@80 =", cL_rows[-1]["cL_init"], "cL_int@80 =", cL_rows[-1]["cL_int"], "halfw1_N16_phi_pi2 p+1 =", halfw1_scaling["halfw1_D92_phi_pi2"][4]["p_plus_first"])


if __name__ == "__main__":
    main()
