"""Theorem 4: Thermal position disorder (Debye-Waller law), Bouscal 87Rb trap spreads, and collective detuning HOM visibility."""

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
    arb_from_str,
    arb_to_dict,
    enforce_no_optimize,
    load_primary_sources,
    repo_root,
    setup_precision,
    write_json_deterministic,
)

enforce_no_optimize()


def sym_verify_disorder_and_detuning() -> dict[str, Any]:
    N, b, w2, d, g, ga = sp.symbols("N b w2 d g ga", positive=True)
    # 1. Disorder-averaged Bragg decay rate and initial branching ratio
    # E[Gamma_{B,guided}] = b * (1 + (N - 1)*w2), E[Gamma_{B,tot}] = (1-b) + b*(1 + (N-1)*w2) = 1 + (N-1)*b*w2
    g_guid_avg = b * (1 + (N - 1) * w2)
    g_tot_avg = 1 + (N - 1) * b * w2
    beta_avg_init = sp.simplify(g_guid_avg / g_tot_avg)
    infid_avg = sp.simplify(1 - beta_avg_init)
    infid_expected = (1 - b) / (1 + (N - 1) * b * w2)
    assert sp.simplify(infid_avg - infid_expected) == 0

    # Asymptotic amplification factor of infidelity relative to w2=1: 1/w2 = exp(sigma_phi^2)
    amp_ratio = sp.limit(infid_avg / ((1 - b) / (1 + (N - 1) * b)), N, sp.oo)
    assert sp.simplify(amp_ratio - 1 / w2) == 0

    # 2. Exact HOM visibility of two detuned emitters (detunings +d/2, -d/2) in:
    # (a) Isolated single-pass limit (rate ga): V = ga^2 / (ga^2 + d^2)
    t = sp.Symbol("t", positive=True)
    # Overlap integral |int_0^inf ga * exp(-ga*t - i*d*t) dt|^2 (re(ga + i*d) = ga > 0)
    int_iso = sp.integrate(ga * sp.exp(-(ga + sp.I * d) * t), (t, 0, sp.oo), conds="none")
    ov_iso = sp.simplify(sp.re(int_iso) ** 2 + sp.im(int_iso) ** 2)
    V_iso_expected = ga**2 / (ga**2 + d**2)
    assert sp.simplify(ov_iso - V_iso_expected) == 0

    # (b) Exact N=2 symmetric Bragg dimer with detunings (+d/2, -d/2), bare rate 1, guided fraction b!
    # A = [[-1/2 - i*d/2, -b/2], [-b/2, -1/2 + i*d/2]], Lp = sqrt(b/2)*[1, 1]
    A2 = sp.Matrix([[-sp.Rational(1, 2) - sp.I * d / 2, -b / 2], [-b / 2, -sp.Rational(1, 2) + sp.I * d / 2]])
    # Frequency-domain transfer amplitude u_j(w) = Lp * (i*w*I - A)^{-1} * e_j
    w = sp.Symbol("w", real=True)
    s = sp.I * w
    M_inv = (s * sp.eye(2) - A2).inv()
    Lp2 = sp.sqrt(b / 2) * sp.Matrix([[1, 1]])
    u1_s = sp.simplify((Lp2 * M_inv)[0, 0])
    u2_s = sp.simplify((Lp2 * M_inv)[0, 1])
    # Exact ratio u2(s)/u1(s) = (s + 1/2 - b/2 - i*d/2) / (s + 1/2 - b/2 + i*d/2)
    # Compute exact residue / pole integration for N=2 symmetric dimer!
    # Let D(s) = (s + 1/2)^2 + d^2/4 - b^2/4 = s^2 + s + (1 + d^2 - b^2)/4
    # Numerator of u1: sqrt(b/2) * (s + (1-b)/2 - i*d/2)
    # Numerator of u2: sqrt(b/2) * (s + (1-b)/2 + i*d/2)
    # Compute exact time-domain overlap via Lyapunov for general A2!
    # Wait: K_{+,12} = int_0^inf u1^*(t) u2(t) dt obeys A2^H K + K A2 = -Lp^H Lp
    # Solve symbolically!
    k11, k12, k22 = sp.symbols("k11 k12 k22")
    # K is Hermitian with k22 = k11 (by symmetry + real b,d => K22 = K11, K21 = conj(K12))
    k12r, k12i = sp.symbols("k12r k12i", real=True)
    k11_r = sp.Symbol("k11r", real=True)
    K_sym = sp.Matrix([[k11_r, k12r + sp.I * k12i], [k12r - sp.I * k12i, k11_r]])
    eq_mat = A2.conjugate().T * K_sym + K_sym * A2 + Lp2.conjugate().T * Lp2
    sol = sp.solve(
        [
            sp.re(eq_mat[0, 0]),
            sp.re(eq_mat[0, 1]),
            sp.im(eq_mat[0, 1]),
        ],
        [k11_r, k12r, k12i],
    )
    K11_ex = sp.factor(sol[k11_r])
    K12_ex = sp.simplify(sol[k12r] + sp.I * sol[k12i])
    V_dimer_sym = sp.factor(sp.simplify((sol[k12r] ** 2 + sol[k12i] ** 2) / (K11_ex**2)))
    # Check d = 0 -> V = 1! Check b -> 0 -> V = 1 / (1 + d^2)!
    assert sp.simplify(V_dimer_sym.subs(d, 0) - 1) == 0
    assert sp.simplify(V_dimer_sym.subs(b, 0) - 1 / (1 + d**2)) == 0
    # Check b = 1 (pure waveguide dimer, exact closed form!):
    V_dimer_b1 = sp.factor(V_dimer_sym.subs(b, 1))
    # Check d -> 0 expansion of V_dimer_sym!
    V_d2_coeff = sp.simplify(sp.series(V_dimer_sym, d, 0, 3).removeO().coeff(d, 2))
    # Also check N=2 CHIRAL dimer (Dp=1, Dm=0, detunings +d/2, -d/2):
    A2c = sp.Matrix([[-sp.Rational(1, 2) - sp.I * d / 2, 0], [-b, -sp.Rational(1, 2) + sp.I * d / 2]])
    Lc2 = sp.sqrt(b) * sp.Matrix([[1, 1]])
    c11, c22, c12r, c12i = sp.symbols("c11 c22 c12r c12i", real=True)
    Kc = sp.Matrix([[c11, c12r + sp.I * c12i], [c12r - sp.I * c12i, c22]])
    eqc = A2c.conjugate().T * Kc + Kc * A2c + Lc2.conjugate().T * Lc2
    solc = sp.solve(
        [sp.re(eqc[0, 0]), sp.re(eqc[1, 1]), sp.re(eqc[0, 1]), sp.im(eqc[0, 1])],
        [c11, c22, c12r, c12i],
    )
    V_chiral_dimer = sp.factor(
        sp.simplify((solc[c12r] ** 2 + solc[c12i] ** 2) / (solc[c11] * solc[c22]))
    )
    assert sp.simplify(V_chiral_dimer.subs(b, 0) - 1 / (1 + d**2)) == 0
    assert sp.simplify(V_chiral_dimer.subs(d, 0) - (1 - b) ** 2 / (1 - 2 * b + 2 * b**2)) == 0

    return {
        "disorder_avg_beta_B_init": str(beta_avg_init),
        "disorder_avg_infid_amplification": str(amp_ratio),
        "isolated_detuning_V": str(V_iso_expected),
        "sym_bragg_dimer_K11": str(K11_ex),
        "sym_bragg_dimer_V12": str(V_dimer_sym),
        "sym_bragg_dimer_V12_b1": str(V_dimer_b1),
        "sym_bragg_dimer_V12_d2_coeff": str(V_d2_coeff),
        "chiral_dimer_V12": str(V_chiral_dimer),
    }


def thermal_spreads_bouscal(ps: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    pc = ps["physical_constants"]
    bc = ps["sources"]["bouscal_2024"]["parameters"]
    two_pi = 2 * flint.arb.pi()
    h_planck = arb_from_str(pc["h_J_s"])
    hbar = h_planck / two_pi
    kB = arb_from_str(pc["k_B_J_per_K"])
    u = arb_from_str(pc["u_kg"])
    mRb = arb_from_str(pc["m_Rb87_u"]) * u
    lam = arb_from_str(pc["Rb87_D2_lambda_nm"]) * arb_from_str("1e-9")
    a_lat = arb_from_str(bc["lattice_period_a_nm"]["value"]) * arb_from_str("1e-9")
    kx_free = two_pi / lam
    kx_edge = flint.arb.pi() / a_lat
    wx = two_pi * arb_from_str(bc["omega_x_MHz"]["value"]) * arb_from_str("1e6")
    wy = two_pi * arb_from_str(bc["omega_y_MHz"]["value"]) * arb_from_str("1e6")
    wz = two_pi * arb_from_str(bc["omega_z_kHz"]["value"]) * arb_from_str("1e3")

    def zpf_and_Tho(w: flint.arb) -> tuple[flint.arb, flint.arb]:
        zpf = (hbar / (2 * mRb * w)).sqrt()
        t_ho = hbar * w / kB
        return zpf, t_ho

    zx, tx = zpf_and_Tho(wx)
    zy, ty = zpf_and_Tho(wy)
    zz, tz = zpf_and_Tho(wz)
    zpf_info = {
        "sigma_x_zpf_nm": arb_to_dict(zx * arb_from_str("1e9"), 12),
        "sigma_y_zpf_nm": arb_to_dict(zy * arb_from_str("1e9"), 12),
        "sigma_z_zpf_nm": arb_to_dict(zz * arb_from_str("1e9"), 12),
        "T_ho_x_uK": arb_to_dict(tx * arb_from_str("1e6"), 12),
        "T_ho_y_uK": arb_to_dict(ty * arb_from_str("1e6"), 12),
        "T_ho_z_uK": arb_to_dict(tz * arb_from_str("1e6"), 12),
    }

    def q_width(w: flint.arb, zpf: flint.arb, T_uK: int) -> tuple[flint.arb, flint.arb, flint.arb]:
        if T_uK == 0:
            return zpf, flint.arb(0), flint.arb(0)
        T = flint.arb(T_uK) * arb_from_str("1e-6")
        arg = hbar * w / (2 * kB * T)
        # coth(arg) = cosh(arg) / sinh(arg) in 80-dps Arb
        coth = arg.cosh() / arg.sinh()
        s_q = (zpf * zpf * coth).sqrt()
        s_cl = (kB * T / (mRb * w * w)).sqrt()
        n_bar = (coth - 1) / 2
        return s_q, s_cl, n_bar

    rows = []
    for T_uK in [0, 10, 50, 100, 300, 1300]:
        sx, sx_cl, nx = q_width(wx, zx, T_uK)
        sy, sy_cl, ny = q_width(wy, zy, T_uK)
        sz, sz_cl, nz = q_width(wz, zz, T_uK)
        sp_free = kx_free * sx
        sp_edge = kx_edge * sx
        dw_free = (-(sp_free * sp_free)).exp()
        dw_edge = (-(sp_edge * sp_edge)).exp()
        rows.append(
            {
                "T_uK": T_uK,
                "model": "quantum_HO_coth",
                "sigma_x_nm": arb_to_dict(sx * arb_from_str("1e9"), 12),
                "sigma_y_nm": arb_to_dict(sy * arb_from_str("1e9"), 12),
                "sigma_z_nm": arb_to_dict(sz * arb_from_str("1e9"), 12),
                "sigma_x_classical_nm": arb_to_dict(sx_cl * arb_from_str("1e9"), 12),
                "sigma_y_classical_nm": arb_to_dict(sy_cl * arb_from_str("1e9"), 12),
                "sigma_z_classical_nm": arb_to_dict(sz_cl * arb_from_str("1e9"), 12),
                "n_bar_x": arb_to_dict(nx, 12),
                "n_bar_y": arb_to_dict(ny, 12),
                "n_bar_z": arb_to_dict(nz, 12),
                "sigma_phi_free": arb_to_dict(sp_free, 12),
                "sigma_phi_BZ_edge": arb_to_dict(sp_edge, 12),
                "DW_w2_free": arb_to_dict(dw_free, 12),
                "DW_w2_BZ_edge": arb_to_dict(dw_edge, 12),
            }
        )
    return zpf_info, rows


def disorder_mc_python(
    n: int, beta: float, Dp: float, sigma_phi: float, sigma_delta: float, trials: int, seed: int
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    Dm = 1.0 - Dp
    bB_int_vals = np.empty(trials, dtype=np.float64)
    bB_init_vals = np.empty(trials, dtype=np.float64)
    p1_vals = np.empty(trials, dtype=np.float64)
    V12_vals = np.empty(trials, dtype=np.float64)

    v0 = np.ones(n, dtype=np.complex128) / np.sqrt(n)
    for t in range(trials):
        # Sorted positions along Bragg lattice: x_j = j * 2*pi + dphi_j (small sigma_phi keeps order)
        dphi = rng.normal(0.0, sigma_phi, size=n) if sigma_phi > 0 else np.zeros(n)
        det = rng.normal(0.0, sigma_delta, size=n) if sigma_delta > 0 else np.zeros(n)
        # Use exact ordered absolute distance |phi_i - phi_j| with |j - i|*2pi base
        # For Bragg base, phase factor between j>i is exp(i*(dphi_j - dphi_i))
        A = np.diag(-0.5 - 1j * det)
        for i in range(n):
            for j in range(i + 1, n):
                ph = np.exp(1j * (dphi[j] - dphi[i]))
                A[j, i] = -beta * Dp * ph
                A[i, j] = -beta * Dm * ph
        # Note: Lp_j = sqrt(b*Dp)*exp(-i*dphi_j), Lm_j = sqrt(b*Dm)*exp(+i*dphi_j)
        # Verify: (Lp^H Lp)_{ji} = b*Dp*exp(i*(dphi_j - dphi_i)) = -(A + A^H)_{ji}! Exact!
        Lp = np.sqrt(beta * Dp) * np.exp(-1j * dphi)
        Lm = np.sqrt(beta * Dm) * np.exp(1j * dphi)
        Qp = np.outer(Lp.conj(), Lp)
        Qm = np.outer(Lm.conj(), Lm)
        Kp = la.solve_continuous_lyapunov(A.conj().T, -Qp)
        Km = la.solve_continuous_lyapunov(A.conj().T, -Qm)
        bB_int_vals[t] = float(np.real(v0.conj() @ (Kp + Km) @ v0))
        g_guid = float(np.real(v0.conj() @ (Qp + Qm) @ v0))
        g_tot = float(np.real(v0.conj() @ (-(A + A.conj().T)) @ v0))
        bB_init_vals[t] = g_guid / g_tot
        p1_vals[t] = float(np.real(Kp[0, 0] + Km[0, 0]))
        pp0 = float(np.real(Kp[0, 0]))
        pp1 = float(np.real(Kp[1, 1]))
        V12_vals[t] = float(abs(Kp[0, 1]) ** 2 / (pp0 * pp1)) if pp0 > 0 and pp1 > 0 else 0.0

    def stats(arr: np.ndarray) -> dict[str, float]:
        return {
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr, ddof=1)),
            "sem": float(np.std(arr, ddof=1) / np.sqrt(len(arr))),
            "q05": float(np.quantile(arr, 0.05)),
            "q95": float(np.quantile(arr, 0.95)),
        }

    w2 = float(np.exp(-(sigma_phi**2)))
    theory_ratio_of_avg = float(beta * (1.0 + (n - 1) * w2) / (1.0 + (n - 1) * beta * w2))
    return {
        "N": n,
        "beta": beta,
        "Dp": Dp,
        "sigma_phi": sigma_phi,
        "sigma_delta": sigma_delta,
        "trials": trials,
        "beta_B_int": stats(bB_int_vals),
        "beta_B_init": stats(bB_init_vals),
        "p_tot_site1": stats(p1_vals),
        "V_plus_12": stats(V12_vals),
        "theory_ratio_of_avg_init": theory_ratio_of_avg,
    }


def main() -> None:
    setup_precision(ARB_DPS)
    ps = load_primary_sources()
    bc = ps["sources"]["bouscal_2024"]["parameters"]
    b_arb = arb_from_str(bc["purcell_Gamma1D_over_Gamma0"]["value"]) / (
        arb_from_str(bc["purcell_Gamma1D_over_Gamma0"]["value"])
        + arb_from_str(bc["rad_Gamma_prime_over_Gamma0"]["value"])
    )
    b_f = float(b_arb.mid())

    sym_checks = sym_verify_disorder_and_detuning()
    zpf_info, thermal_rows = thermal_spreads_bouscal(ps)

    # Check exact N=2 symmetric dimer vs numerical Lyapunov across detuning d
    dimer_checks = []
    for d_val in [0.0, 0.5, 1.0, 2.0, 5.0]:
        A = np.array([[-0.5 - 0.5j * d_val, -0.5 * b_f], [-0.5 * b_f, -0.5 + 0.5j * d_val]], dtype=np.complex128)
        Lp = np.sqrt(0.5 * b_f) * np.array([1.0, 1.0], dtype=np.complex128)
        Kp = la.solve_continuous_lyapunov(A.conj().T, -np.outer(Lp.conj(), Lp))
        V_num = float(abs(Kp[0, 1]) ** 2 / (np.real(Kp[0, 0]) * np.real(Kp[1, 1])))
        # Exact SymPy formula evaluation:
        d2, b2 = d_val * d_val, b_f * b_f
        # Plug into SymPy expression directly for zero transcription error
        b_s, d_s = sp.symbols("b d", positive=True)
        V_ex = float(
            sp.sympify(sym_checks["sym_bragg_dimer_V12"], locals={"b": b_s, "d": d_s}).subs(
                {b_s: b_f, d_s: d_val}
            )
        )
        V_iso = 1.0 / (1.0 + d2)
        assert abs(V_num - V_ex) < 1e-13
        dimer_checks.append(
            {
                "delta_over_gamma1": d_val,
                "V_sym_bragg_dimer": V_num,
                "V_exact_formula": V_ex,
                "V_isolated_emitter": V_iso,
                "abs_err": abs(V_num - V_ex),
            }
        )

    # Seeded disorder Monte Carlo (modest N=8,16 for fast exact Lyapunov; large 10,000-trial MC runs in C++17!)
    mc_grid = [
        disorder_mc_python(16, b_f, 0.5, 0.0, 0.0, 10, 155501),
        disorder_mc_python(16, b_f, 0.5, 0.072, 0.0, 400, 155502),
        disorder_mc_python(16, b_f, 0.5, 0.258, 0.0, 400, 155503),
        disorder_mc_python(16, b_f, 0.5, 0.475, 0.0, 400, 155504),
        disorder_mc_python(16, b_f, 0.92, 0.258, 0.0, 400, 155505),
        disorder_mc_python(16, b_f, 0.5, 0.0, 0.5, 400, 155506),
        disorder_mc_python(16, b_f, 0.5, 0.258, 0.5, 400, 155507),
    ]

    # MC convergence check for N=16, sigma_phi=0.475
    mc_conv = [
        disorder_mc_python(16, b_f, 0.5, 0.475, 0.0, tr, 155599)
        for tr in [50, 200, 800]
    ]

    out = {
        "theorem": "T4_thermal_disorder_debye_waller_and_detuning_hom",
        "precision_dps": ARB_DPS,
        "beta_halfw1": arb_to_dict(b_arb, 16),
        "sympy_checks": sym_checks,
        "bouscal_2024_zpf_and_T_ho": zpf_info,
        "bouscal_2024_thermal_spreads": thermal_rows,
        "thermal_model_note": (
            "Primary widths use the exact quantum harmonic oscillator variance "
            "(hbar / (2 m omega)) coth(hbar omega / (2 k_B T)); classical equipartition "
            "values are stored separately as sigma_*_classical_nm for comparison only. "
            "MC grid points use fixed dimensionless sigma_phi in {0.072, 0.258, 0.475}."
        ),
        "dimer_detuning_hom_check": dimer_checks,
        "mc_python_grid": mc_grid,
        "mc_convergence_N16_sp0475": [
            {"trials": r["trials"], "beta_B_int_mean": r["beta_B_int"]["mean"], "sem": r["beta_B_int"]["sem"]}
            for r in mc_conv
        ],
    }
    write_json_deterministic(repo_root() / "data" / "results_t4.json", out)
    print(
        "T4 OK: T=1300uK sx=",
        thermal_rows[-1]["sigma_x_nm"]["float"],
        "nm, DW_BZ=",
        thermal_rows[-1]["DW_w2_BZ_edge"]["float"],
        "dimer_V@d=1=",
        dimer_checks[2]["V_sym_bragg_dimer"],
    )


if __name__ == "__main__":
    main()
