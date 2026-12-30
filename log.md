# Research Log — PC-1555 Slow-Light Waveguide-QED Scaling Analysis

## Literature & prior-submission audit

1. Queried `OpenRSI-Foundation/physics-commons` (`--state all`) and read the full `commons_founding.json` record for `PC-1555` (`PC-001555`). Found two previously accepted submissions by DTitovAI: `#376` (partial result: common-residual visibility envelope $\mathcal{V}_{\max}$, residual-dimension test, Laguerre realization, initial-vs-integrated distinction) and `#4814` (full solution under a driven 4-level shelving interface with $2N+1$ independent resonator modes, giving $1-\beta_i = \Theta(N^{-1}), V_{ij}=1, L=\Theta(N^5)$, plus a one-way lossless delay minimax).
2. Downloaded and rendered PNGs (via Ghostscript `gs`, inspected visually) of the three card sources plus the Bliokh et al. Roadmap (`arXiv:2301.05349`, Sec. 11) and recent 2025–2026 arXiv papers (`2512.21533`, `2510.13671`). Caught three minor source rounding/caption variations in `2301.04675` (`n_avg=27.7` vs. `28`, `92%` vs. `~91%`, `116 nm` vs. `115 nm`) and one factor-of-10 typographical error in `2603.21812` p. 5 (`d_0 = 0.077` printed vs. `OD/N = 1.2/155 = 0.007742`; `beta = 0.38%` uses the true value `0.003871`).
3. Checked Crossref DOIs and arXiv metadata for every cited paper; caught and rejected an incorrect remembered arXiv ID (`1608.00228`, which is Silveirinha's topological paper, not Lodahl's Nature 2017 paper) and replaced it with the Crossref-verified DOI `10.1038/nature21037`.
4. Verified HTTP `200` on all 24 pinned citation URLs.

## Caught & corrected bugs during development and Slurm runs

1. **SymPy domain assumptions (`64172031` `RC=1`).** `sym_verify_chiral_model` and `sym_verify_bidirectional_model` initially declared `b, eta, Dp, Dm` with `real=True`, causing `conjugate(sqrt(b))*sqrt(b) - b` not to simplify to `0`. Fixed by declaring `b, eta, Dp, Dm, s_loss, s_rad` as `positive=True` with explicit substitutions `s_loss**2 -> 1 - eta**2`, `s_rad**2 -> 1 - b`, `Dm -> 1 - Dp`.
2. **T1 Parseval simplification.** `t_w.subs(w, tan(th/2)/2)` needed `.rewrite(sp.exp)` before `sp.simplify` to vanish identically.
3. **T2 `dg_prop` extra factor of $N$.** `sym_verify_bidirectional_model` had `b*(n-1)*n*(2n-1)/6` instead of `b*(n-1)*(2n-1)/6`, and `sum_sq / N**2` instead of `sum_sq / N**3` (which correctly yields limit `1/3`). Fixed in both SymPy check and closed-form `cL_exact_init`.
4. **T4 `sp.integrate` Piecewise & `sympify` symbol assumptions (`64183695` `RC=1`).** Passed `conds="none"` to `sp.integrate(ga*exp(-(ga+I*d)*t), (t, 0, oo))` (since `ga > 0`), and passed `locals={"b": b_s, "d": d_s}` to `sp.sympify` so `positive=True` symbols matched.
5. **`flint.acb_mat.eye` absent in `python-flint 0.9.0` (`64174007` `RC=1`).** Replaced with explicit `acb_eye(n)` helper in `src/common.py`.
6. **Physics intuition correction on T4 detuning dimer.** Initially expected superradiant broadening in a symmetric Bragg dimer to protect pairwise HOM visibility against detuning mismatch. Exact symbolic Lyapunov evaluation proved the opposite: $V_{12}^+ = (1-\beta_0)^2(\delta^2+1)/(1-\beta_0+\delta^2)^2$ decays faster than an isolated emitter $1/(1+\delta^2)$ because of the narrow subradiant pole of width $(1-\beta_0)\Gamma_1$, dropping discontinuously to $V_{12}^+ \equiv 0$ for all $\delta \ne 0$ at $\beta_0 = 1$.
7. **T3 rough comment dB/mm conversion.** An inline code comment guessed `~0.12` / `~0.34 dB/mm`; exact calculation recorded in `data/results_t3.json` is `0.567 dB/mm` ($\tilde\alpha_1 = 10^{-6}$) and `1.572 dB/mm` ($\tilde\alpha_2 = 10^{-7}$) at $n_g = 27.7, a = 212\,\mathrm{nm}$. Only the exact computed values are quoted in `README.md` and `proof.md`.
8. **T1 C++17 Gauss–Legendre order & T3 `expm1` cancellation (`64186680`).** Increased `chiral_gram_time_gl` from `panels=40, tmax=80.0` (`2.45e-10` error) to `panels=160, tmax=100.0` (`5.55e-16` error). Replaced `1 - beta_B` and `1 - pow(eta, s)` with cancellation-free `(g_prop + g_rad)/(2*g_plus + g_prop + g_rad)` and `expm1`, reducing Python–C++17 `infid` diff from `4.89e-15` to `1.73e-18` and `ng_opt` rel diff from `1.24e-06` to `8.03e-09`.
9. **Unused function under `-Werror` (`64188606`).** Removed dead `bragg_beta_B_init` in `src/crosscheck.cpp` after switching to `infid_fn`, restoring zero-warning `-std=c++17 -O2 -Wall -Wextra -Werror` compilation.
10. **Self-referencing leak literals in `src/test_tamper.py` (`64188822`).** Split literal test strings in `T08`/`T09`/`T10` so `src/test_tamper.py` itself produces zero leak hits.
11. **Figure 4 legend overlap.** Visual inspection of `plots/fig4_disorder_benchmark.png` caught the right-panel legend overlapping the `#4814` reference curve; moved to `loc="lower left"` with `ylim(1.5e-3, 1.5)` and widened `wspace=0.28` on Figures 3 and 4.

## Slurm verification summary

- `64172031` (`dbgPackB`): compiled C++17 cleanly; exited `RC=1` (bug #1).
- `64174007` (`dbgPackD`): SymPy T1–T4 fixed; exited `RC=1` (bug #5).
- `64183695` (`dbgPackF`): passed T1, T2, T3; exited `RC=1` (bug #4).
- `64186680` (`shared`, `44s`): passed T1–T5 + C++17; tightened T1 GL and T3 `expm1` (bug #8).
- `64188606` (`shared`, `7s`): caught `-Werror=unused-function` (bug #9).
- `64188822` (`shared`): compiled zero-warning C++17, passed `overall_verified: true` across T1–T5 + C++17, passed `DOUBLE_RUN_BYTE_IDENTICAL=OK` across `data/` and `plots/`; fixed `test_tamper.py` self-literal (bug #10) and Fig. 4 legend placement (bug #11), then re-verified plots, tamper suite, and `manifest.json`.
