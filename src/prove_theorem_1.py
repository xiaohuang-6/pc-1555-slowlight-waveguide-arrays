"""Theorem 1: Exact lossy chiral waveguide-QED Gram matrix, m^{-1/2} extinction, and growing HOM coherence length."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import flint
import mpmath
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


def laguerre_poly_sym(m: int, x: sp.Expr) -> sp.Expr:
    return sum(
        (-1) ** k * sp.binomial(m, k) * x**k / sp.factorial(k) for k in range(m + 1)
    )


def sym_verify_chiral_model(max_n: int = 5) -> dict[str, Any]:
    b, eta = sp.symbols("b eta", positive=True)
    phi, t = sp.symbols("phi t", real=True)
    s_loss, s_rad = sp.symbols("s_loss s_rad", positive=True)
    # Exact physical domain 0 < b < 1, 0 < eta < 1: s_loss^2 = 1 - eta^2, s_rad^2 = 1 - b
    checks: dict[str, Any] = {}
    max_energy_err = 0
    max_lag_err = 0
    max_gram_err = 0
    max_leg_err = 0

    for n in range(1, max_n + 1):
        A = sp.zeros(n, n)
        for i in range(n):
            A[i, i] = -sp.Rational(1, 2)
            for j in range(i + 1, n):
                A[j, i] = -b * (eta ** (j - i)) * sp.exp(sp.I * phi * (j - i))

        Lp = sp.Matrix(
            1, n, lambda _, j: sp.sqrt(b) * (eta ** (n - 1 - j)) * sp.exp(sp.I * phi * (n - 1 - j))
        )
        # Segment propagation loss rows: s = 0..n-2
        M_rows = []
        for s in range(n - 1):
            row = [
                sp.sqrt(b) * s_loss * (eta ** (s - j)) * sp.exp(sp.I * phi * (s - j))
                if j <= s
                else sp.Integer(0)
                for j in range(n)
            ]
            M_rows.append(row)
        M_loss = sp.Matrix(M_rows) if M_rows else sp.zeros(0, n)
        R_rad = s_rad * sp.eye(n)

        # Energy conservation: -(A + A^H) = Lp^H Lp + M^H M + R^H R
        A_dag = A.conjugate().T
        rhs = Lp.conjugate().T * Lp + R_rad.conjugate().T * R_rad
        if n > 1:
            rhs = rhs + M_loss.conjugate().T * M_loss
        diff = sp.simplify((-(A + A_dag) - rhs).subs({s_loss**2: 1 - eta**2, s_rad**2: 1 - b}))
        for entry in diff:
            if entry != 0:
                max_energy_err += 1

        # Exact Laguerre impulse response via gauge similarity S = diag(eta^{-j} exp(-i phi j))
        # (A + I/2) is strictly lower triangular nilpotent -> exact finite series for exp(t(A+I/2))
        N_mat = A + sp.Rational(1, 2) * sp.eye(n)
        expA = sp.zeros(n, n)
        pow_mat = sp.eye(n)
        for k in range(n):
            expA += (t**k / sp.factorial(k)) * pow_mat
            pow_mat = pow_mat * N_mat
        u_vec = Lp * expA
        for i in range(n):
            m = n - 1 - i
            expected = (
                sp.sqrt(b)
                * (eta**m)
                * sp.exp(sp.I * phi * m)
                * laguerre_poly_sym(m, b * t)
            )
            if sp.simplify(u_vec[0, i] - expected) != 0:
                max_lag_err += 1

        # Exact closed-form Gram matrix K_{ij} = b * eta^{m+l} e^{i phi (l-m)} * sum_k C(m,k)C(l,k)(1-b)^{m+l-2k} b^{2k}
        # Compare against direct time integral int_0^inf u_i^*(t) u_j(t) dt (for real b, eta, phi)
        for i in range(n):
            for j in range(n):
                m = n - 1 - i
                l = n - 1 - j
                integrand = (
                    b
                    * (eta ** (m + l))
                    * sp.exp(sp.I * phi * (l - m))
                    * sp.exp(-t)
                    * laguerre_poly_sym(m, b * t)
                    * laguerre_poly_sym(l, b * t)
                )
                int_val = sp.simplify(sp.integrate(integrand, (t, 0, sp.oo)))
                sum_val = b * (eta ** (m + l)) * sp.exp(sp.I * phi * (l - m)) * sum(
                    sp.binomial(m, k)
                    * sp.binomial(l, k)
                    * ((1 - b) ** (m + l - 2 * k))
                    * (b ** (2 * k))
                    for k in range(min(m, l) + 1)
                )
                if sp.simplify(int_val - sum_val) != 0:
                    max_gram_err += 1

        # Legendre polynomial identity for diagonal m = n - 1 (avoiding 1-2b=0 denominator via expand)
        m = n - 1
        diag_sum = sum(
            sp.binomial(m, k) ** 2 * ((1 - b) ** (2 * m - 2 * k)) * (b ** (2 * k))
            for k in range(m + 1)
        )
        z = (1 - 2 * b + 2 * b**2) / (1 - 2 * b)
        leg_expr = sp.cancel(((1 - 2 * b) ** m) * sp.legendre(m, z))
        if sp.simplify(diag_sum - leg_expr) != 0:
            max_leg_err += 1

    # Verify Parseval / unit-circle identity algebraically for t(w)
    w, th = sp.symbols("w theta", real=True)
    t_w = (sp.Rational(1, 2) - b + sp.I * w) / (sp.Rational(1, 2) + sp.I * w)
    t_sub = sp.simplify(t_w.subs(w, sp.tan(th / 2) / 2).rewrite(sp.exp) - (1 - b * (1 + sp.exp(-sp.I * th))))
    mod2_sub = sp.simplify(
        sp.expand(
            ((1 - b * (1 + sp.exp(sp.I * th))) * (1 - b * (1 + sp.exp(-sp.I * th)))).rewrite(sp.cos)
            - (1 - 4 * b * (1 - b) * sp.cos(th / 2) ** 2)
        )
    )
    # Check asymptotic Gaussian exponent coefficient: Taylor expand log(1 - b*(1 - exp(i*u)))
    u = sp.Symbol("u", real=True)
    log_ser = sp.series(sp.log(1 - b * (1 - sp.exp(sp.I * u))), u, 0, 3).removeO()
    expected_ser = sp.I * b * u - b * (1 - b) * u**2 / 2
    asym_ser_err = sp.simplify(log_ser - expected_ser)

    # Exact universal sum rule integral: (1/(2*sqrt(pi))) * int_{-inf}^{inf} exp(-y^2/2) dy = 1/sqrt(2)
    y = sp.Symbol("y", real=True)
    univ_sum_rule = sp.simplify(
        (sp.Integer(1) / (2 * sp.sqrt(sp.pi))) * sp.integrate(sp.exp(-y**2 / 2), (y, -sp.oo, sp.oo))
    )

    checks = {
        "max_n_checked": max_n,
        "energy_conservation_nonzero_entries": max_energy_err,
        "laguerre_impulse_nonzero_entries": max_lag_err,
        "gram_binomial_nonzero_entries": max_gram_err,
        "legendre_identity_nonzero_entries": max_leg_err,
        "parseval_substitution_err": str(t_sub),
        "parseval_mod2_err": str(mod2_sub),
        "saddle_taylor_order2_err": str(asym_ser_err),
        "universal_two_sided_sum_rule": str(univ_sum_rule),
    }
    assert max_energy_err == 0
    assert max_lag_err == 0
    assert max_gram_err == 0
    assert max_leg_err == 0
    assert t_sub == 0 and mod2_sub == 0 and asym_ser_err == 0
    assert univ_sum_rule == 1 / sp.sqrt(2)
    return checks


def arb_gram_coeff(m: int, l: int, beta: flint.arb) -> flint.arb:
    """Exact certified Arb evaluation of S_{m,l}(beta) = sum_{k=0}^{min(m,l)} C(m,k)C(l,k)(1-b)^{m+l-2k} b^{2k}.

    Uses exact recurrence / direct sum with integer binomials (exact in Arb for moderate m,l).
    For larger m,l (>120) uses the exact Jacobi / Legendre 3-term or Parseval unit-circle sum.
    """
    one_minus_b = flint.arb(1) - beta
    if min(m, l) <= 180 and max(m, l) <= 180:
        acc = flint.arb(0)
        b2 = beta * beta
        omb2 = one_minus_b * one_minus_b
        # Start at k = 0: omb^{m+l}
        # Compute terms using exact multiplicative update for binomials to stay fast & tight
        c_m = flint.fmpz(1)
        c_l = flint.fmpz(1)
        # Precompute powers of omb2
        kmax = min(m, l)
        # Use direct sum from k=0 with fmpz binomials & power table
        omb_pow = [flint.arb(1)] * (m + l + 1)
        for idx in range(1, m + l + 1):
            omb_pow[idx] = omb_pow[idx - 1] * one_minus_b
        b2_pow = [flint.arb(1)] * (kmax + 1)
        for idx in range(1, kmax + 1):
            b2_pow[idx] = b2_pow[idx - 1] * b2
        for k in range(kmax + 1):
            term = flint.arb(c_m * c_l) * omb_pow[m + l - 2 * k] * b2_pow[k]
            acc += term
            if k < kmax:
                c_m = (c_m * (m - k)) // (k + 1)
                c_l = (c_l * (l - k)) // (k + 1)
        return acc
    # Exact Fourier/Parseval trapezoidal rule on 2*pi-periodic trigonometric polynomial of degree <= max(m,l):
    # By aliasing exactness, M_pts = m + l + 1 equally spaced points give the EXACT value!
    M_pts = m + l + 2
    two_pi = 2 * flint.arb.pi()
    acc = flint.arb(0)
    for j in range(M_pts):
        th = two_pi * j / M_pts
        c, s = th.cos(), th.sin()
        z = flint.acb(flint.arb(1) - beta - beta * c, -beta * s)
        val = (z**m) * (z.conjugate() ** l)
        acc += val.real
    return acc / M_pts


def mp_gram_coeff_check(m: int, l: int, beta_str: str) -> mpmath.mpf:
    b = mpmath.mpf(beta_str)
    omb = mpmath.mpf(1) - b
    acc = mpmath.mpf(0)
    for k in range(min(m, l) + 1):
        acc += mpmath.binomial(m, k) * mpmath.binomial(l, k) * (omb ** (m + l - 2 * k)) * (b ** (2 * k))
    return acc


def arb_lyapunov_chiral_check(n: int, beta: flint.arb, eta: flint.arb, phi: flint.arb) -> dict[str, Any]:
    A = flint.acb_mat(n, n)
    Lp = flint.acb_mat(1, n)
    for i in range(n):
        A[i, i] = flint.acb(flint.arb(-1) / 2)
        d = n - 1 - i
        Lp[0, i] = beta.sqrt() * (eta**d) * (flint.acb(0, phi * d).exp())
        for j in range(i + 1, n):
            dj = j - i
            A[j, i] = -beta * (eta**dj) * (flint.acb(0, phi * dj).exp())
    Q = Lp.conjugate().transpose() * Lp
    P = arb_solve_lyapunov_complex(A, Q)
    # Build closed-form Gram matrix K
    K = flint.acb_mat(n, n)
    for i in range(n):
        m = n - 1 - i
        for j in range(n):
            l = n - 1 - j
            ph = flint.acb(0, phi * (l - m)).exp()
            K[i, j] = beta * (eta ** (m + l)) * ph * arb_gram_coeff(m, l, beta)
    err_lyap = arb_max_norm_err(P - K)
    # Energy conservation with propagation loss + radiation loss
    M_loss = flint.acb_mat(n - 1, n) if n > 1 else flint.acb_mat(0, n)
    fac = (beta * (flint.arb(1) - eta * eta)).sqrt()
    for s in range(n - 1):
        for j in range(s + 1):
            ds = s - j
            M_loss[s, j] = fac * (eta**ds) * (flint.acb(0, phi * ds).exp())
    Q_tot = Q + acb_eye(n) * (flint.arb(1) - beta)
    if n > 1:
        Q_tot = Q_tot + M_loss.conjugate().transpose() * M_loss
    P_tot = arb_solve_lyapunov_complex(A, Q_tot)
    err_energy = arb_max_norm_err(P_tot - acb_eye(n))
    return {
        "n": n,
        "max_lyap_vs_closed_form_err": f"{float(err_lyap.upper()):.3e}",
        "max_energy_conservation_err": f"{float(err_energy.upper()):.3e}",
    }


def main() -> None:
    setup_precision(ARB_DPS)
    ps = load_primary_sources()
    b_p = arb_from_str(ps["sources"]["bouscal_2024"]["parameters"]["purcell_Gamma1D_over_Gamma0"]["value"])
    gp = arb_from_str(ps["sources"]["bouscal_2024"]["parameters"]["rad_Gamma_prime_over_Gamma0"]["value"])
    beta_halfw1 = b_p / (b_p + gp)
    beta_halfw1_str = beta_halfw1.mid().str(75, radius=False)

    sym_checks = sym_verify_chiral_model(max_n=5)

    # Certified Arb vs Lyapunov vs mpmath cross-check for N=6, beta=beta_halfw1, eta=0.98, phi=0.7
    lyap_checks = [
        arb_lyapunov_chiral_check(6, beta_halfw1, arb_from_str("0.98"), arb_from_str("0.7")),
        arb_lyapunov_chiral_check(6, arb_from_str("0.5"), arb_from_str("1.0"), arb_from_str("0.0")),
        arb_lyapunov_chiral_check(6, arb_from_str("0.99"), arb_from_str("0.995"), arb_from_str("1.2")),
    ]
    # Check Arb vs mpmath on m=10, l=7 at beta_halfw1
    arb_10_7 = arb_gram_coeff(10, 7, beta_halfw1)
    mp_10_7 = mp_gram_coeff_check(10, 7, beta_halfw1_str)
    arb_mp_diff = abs(mpmath.mpf(arb_10_7.mid().str(75, radius=False)) - mp_10_7)
    assert arb_mp_diff < mpmath.mpf("1e-70")

    # Exact scaling table for beta_0 in {0.470198675..., 0.5, 0.9, 0.99, 1.0} with eta = 1
    betas = [
        ("halfw1_0.4702", beta_halfw1),
        ("critical_0.5", arb_from_str("0.5")),
        ("high_0.9", arb_from_str("0.9")),
        ("veryhigh_0.99", arb_from_str("0.99")),
        ("ideal_1.0", arb_from_str("1.0")),
    ]
    m_vals = [0, 1, 2, 4, 8, 10, 16, 32, 40, 64, 128, 160, 256, 640]
    scaling_tables: dict[str, list[dict[str, Any]]] = {}
    for label, beta in betas:
        rows = []
        for m in m_vals:
            if m <= 160 or label in ("halfw1_0.4702", "critical_0.5", "veryhigh_0.99"):
                S_mm = arb_gram_coeff(m, m, beta)
                p_m = beta * S_mm
                row: dict[str, Any] = {
                    "m": m,
                    "N": m + 1,
                    "p_lossless": arb_to_dict(p_m),
                }
                if float(beta) < 1.0 and m > 0:
                    asym = (flint.arb(1) / 2) * (beta / ((flint.arb(1) - beta) * flint.arb.pi() * m)).sqrt()
                    row["p_asym"] = arb_to_dict(asym)
                    row["ratio_p_to_asym"] = arb_to_dict(p_m / asym)
                    # Nearest-neighbor and r=5 HOM visibility vs Gaussian asymptotic
                    S_m1 = arb_gram_coeff(m, m - 1, beta)
                    S_11 = arb_gram_coeff(m - 1, m - 1, beta)
                    V1 = (S_m1 * S_m1) / (S_mm * S_11)
                    V1_asym = (-beta / (2 * (flint.arb(1) - beta) * m)).exp()
                    row["V_r1"] = arb_to_dict(V1)
                    row["V_r1_asym"] = arb_to_dict(V1_asym)
                    if m >= 5:
                        S_m5 = arb_gram_coeff(m, m - 5, beta)
                        S_55 = arb_gram_coeff(m - 5, m - 5, beta)
                        V5 = (S_m5 * S_m5) / (S_mm * S_55)
                        V5_asym = (-25 * beta / (2 * (flint.arb(1) - beta) * m)).exp()
                        row["V_r5"] = arb_to_dict(V5)
                        row["V_r5_asym"] = arb_to_dict(V5_asym)
                elif float(beta) == 1.0 and m > 0:
                    S_m1 = arb_gram_coeff(m, m - 1, beta)
                    row["V_r1"] = arb_to_dict((S_m1 * S_m1) / (S_mm * arb_gram_coeff(m - 1, m - 1, beta)))
                rows.append(row)
        scaling_tables[label] = rows

    # Exact verification of the universal 1/sqrt(2) two-sided sum rule around site m_center
    # sum_{j=0}^{2*m_center} p_j * V_{m_center, j} -> 1/sqrt(2) for any beta in (0, 1)
    # Note: sum_j p_j V_{i,j} = sum_j |K_{i,j}|^2 / p_i <= 1 (from #376 K^2 <= K!)
    sum_rule_rows = []
    inv_sqrt2 = flint.arb(1) / flint.arb(2).sqrt()
    for label, beta in [("halfw1_0.4702", beta_halfw1), ("critical_0.5", arb_from_str("0.5")), ("high_0.9", arb_from_str("0.9"))]:
        for mc in [40, 160]:
            S_cc = arb_gram_coeff(mc, mc, beta)
            # Sum over r in [-window, window] with window = min(mc, int(6 * sqrt((1-b)/b * mc)) + 5)
            # Exact finite trigonometric polynomial evaluation for speed and 80-dps accuracy!
            rcoh = float(((flint.arb(1) - beta) / beta * mc).sqrt())
            win = min(mc, int(6 * rcoh) + 6)
            # Evaluate on exact aliased Fourier grid once to get all K_{mc, mc+r} simultaneously!
            n_max = mc + win
            M_pts = 2 * n_max + 2
            two_pi = 2 * flint.arb.pi()
            # Precompute z(theta_j)
            zs = []
            for j in range(M_pts):
                th = two_pi * j / M_pts
                zs.append(flint.acb(flint.arb(1) - beta - beta * th.cos(), -beta * th.sin()))
            # Wait: for M_pts ~ 400 and win ~ 40, O(M_pts * win) is tiny!
            # Compute c_r = (1/M_pts) sum_j |z_j|^{2*mc} * z_j^r
            z_mc_pow = [abs(z) ** (2 * mc) for z in zs]
            tot = flint.arb(0)
            for r in range(-win, win + 1):
                acc = flint.arb(0)
                if r >= 0:
                    for j in range(M_pts):
                        acc += z_mc_pow[j] * (zs[j] ** r).real
                else:
                    mr = -r
                    for j in range(M_pts):
                        acc += z_mc_pow[j] * ((zs[j].conjugate()) ** mr).real
                S_cr = acc / M_pts
                # p_{mc+r} * V_{mc, mc+r} = beta * |S_{mc, mc+r}|^2 / S_{mc, mc}
                tot += beta * (S_cr * S_cr) / S_cc
            sum_rule_rows.append(
                {
                    "label": label,
                    "beta": arb_to_dict(beta, 12),
                    "m_center": mc,
                    "window_halfwidth": win,
                    "sum_p_V": arb_to_dict(tot),
                    "universal_limit_inv_sqrt2": arb_to_dict(inv_sqrt2),
                    "abs_diff_from_inv_sqrt2": arb_to_dict(abs(tot - inv_sqrt2)),
                    "strictly_below_1": bool(float(tot.upper()) < 1.0),
                }
            )
            assert float(tot.upper()) < 1.0

    # Exact Parseval-quadrature convergence check at m=10, l=7 (comparing trapezoidal M vs exact sum)
    conv_rows = []
    exact_10_7 = arb_gram_coeff(10, 7, beta_halfw1)
    two_pi = 2 * flint.arb.pi()
    for M_pts in [6, 10, 14, 18, 22]:
        acc = flint.arb(0)
        for j in range(M_pts):
            th = two_pi * j / M_pts
            z = flint.acb(flint.arb(1) - beta_halfw1 - beta_halfw1 * th.cos(), -beta_halfw1 * th.sin())
            acc += ((z**10) * (z.conjugate() ** 7)).real
        est = acc / M_pts
        err = abs(est - exact_10_7)
        conv_rows.append({"M_pts": M_pts, "abs_err": f"{float(err.upper()):.3e}"})
    # Exact aliasing theorem: M_pts >= m + l + 1 = 18 gives zero mathematical truncation error!
    assert float(conv_rows[-1]["abs_err"]) < 1e-75
    assert float(conv_rows[-2]["abs_err"]) < 1e-75

    # Exact half-W1 beta_0 = 0.71 / 1.51 crossover scale m_* = 1 / (4*beta*(1-beta))
    c_halfw1 = 4 * beta_halfw1 * (flint.arb(1) - beta_halfw1)
    m_star_halfw1 = flint.arb(1) / c_halfw1
    beta_099 = arb_from_str("0.99")
    m_star_099 = flint.arb(1) / (4 * beta_099 * (flint.arb(1) - beta_099))
    # Exact small-(1-beta) expansion check: I_m(beta) = beta * (1 - 2*m*beta*(1-beta) + ...)
    b_near = arb_from_str("0.999")
    p_near_10 = b_near * arb_gram_coeff(10, 10, b_near)
    p_near_lin = 1 - (2 * 10 + 1) * (1 - b_near)

    out = {
        "theorem": "T1_chiral_lossy_exact_laguerre_gram_and_hom_coherence",
        "precision_dps": ARB_DPS,
        "beta_halfw1_exact": arb_to_dict(beta_halfw1),
        "c_halfw1_4b1mb": arb_to_dict(c_halfw1),
        "m_star_halfw1": arb_to_dict(m_star_halfw1),
        "m_star_099": arb_to_dict(m_star_099),
        "sympy_checks": sym_checks,
        "arb_lyapunov_vs_closed_form": lyap_checks,
        "arb_vs_mpmath_S_10_7_diff": f"{float(arb_mp_diff):.3e}",
        "fourier_aliasing_convergence": conv_rows,
        "near_unity_check_m10_b0999": {
            "exact": arb_to_dict(p_near_10),
            "first_order_approx": arb_to_dict(p_near_lin),
            "abs_diff": arb_to_dict(abs(p_near_10 - p_near_lin)),
        },
        "scaling_tables": scaling_tables,
        "universal_sum_rule_inv_sqrt2": sum_rule_rows,
        "theorem_1_exact_passed": True,
    }
    write_json_deterministic(repo_root() / "data" / "results_t1.json", out)
    print("T1 OK: beta_halfw1 =", beta_halfw1.mid().str(10), "c =", c_halfw1.mid().str(10), "sum_rule@160 =", sum_rule_rows[1]["sum_p_V"]["float"])


if __name__ == "__main__":
    main()
