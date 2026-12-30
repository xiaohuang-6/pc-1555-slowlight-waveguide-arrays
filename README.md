# PC-1555 — Scaling Laws and Impossibility Bounds for Passive Slow-Light Waveguide-QED Atomic Arrays

Partial result for [Physics Commons PC-1555](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1555) (*Near-unity coupling of many coherent atomic emitters to one guided optical mode*).

**Claim:** `partial result`. Experimental realization of a cold-atom waveguide interface achieving simultaneous near-unity per-atom emission probability ($\beta_i \to 1$) and high multi-site photon indistinguishability ($V_{ij} \to 1$) at growing array size $N$ remains strictly **open**.

## Relation to earlier accepted submissions

- **[Issue #376](https://github.com/OpenRSI-Foundation/physics-commons/issues/376)** (DTitovAI, `partial result`) derived the sharp pair-success-weighted HOM visibility envelope $\mathcal{V}_{\max}$ under a common residual state (giving $1/81$ for $N=10, p=9/10$ and $11/27$ for $N=4, p=3/8$), the residual-dimension test ($65/81$ for $d \le 8$), a passive one-port Laguerre realization, and the initial-rate vs. integrated-probability distinction ($9/91$ vs. $9/10$).
- **[Issue #4814](https://github.com/OpenRSI-Foundation/physics-commons/issues/4814)** (DTitovAI, `full solution` under a driven 4-level shelving interface with $2N+1$ independent resonator modes) established $1 - \beta_i(f) = \Theta(N^{-1})$, $V_{ij} = 1$, and mean waiting time $\Theta(N^5)$, plus an exact one-way lossless delay minimax optimum. As explicitly noted in `#4814`, passive two-level waveguide-QED arrays and realistic chip/nanofiber geometries were outside its scope.

This repository addresses the PC-1555 `entry_point` (*"Simulate collective decay and per-atom beta factors for a realistic slow-light photonic crystal waveguide array"*) with five certified theorems anchored to visually inspected parameters from the three primary card sources: [Bouscal et al. (2024)](https://arxiv.org/abs/2301.04675), [Hansen et al. (2025)](https://arxiv.org/abs/2511.18211), and [Takahata et al. (2026)](https://arxiv.org/abs/2603.21812).

## Summary of Certified Results

| Theorem | Key exact result | Verification |
|---|---|---|
| **T1** (Chiral lossy array) | Exact binomial/Parseval/Legendre Gram matrix $K_{+,N-1-m,N-1-l} = \beta_0 \eta^{m+l} e^{i\phi(l-m)} S_{m,l}(\beta_0)$; lossless ($\eta=1$) algebraic extinction $p_{+,N-1-m} \sim \frac{1}{2}\sqrt{\frac{\beta_0}{\pi(1-\beta_0)m}} = \Theta(m^{-1/2})$; growing HOM coherence length $r_{\mathrm{coh}}(m) = \sqrt{2(1-\beta_0)m/\beta_0}$; universal $\beta_0$-independent two-sided sum rule $\sum_r p_{+,N-1-(m-r)} V_{N-1-m,N-1-(m-r)}^+ \to 1/\sqrt{2} < 1$ (at $m_c=160$: `0.70729` half-W1, `0.70725` $\beta_0=0.5$, `0.70592` $\beta_0=0.9$). | SymPy exact (`n<=5`); 80-dps Arb vs. mpmath `2.283e-76`; Arb vs. C++17 `1.94e-16`; C++17 1280-pt GL `5.55e-16` |
| **T2** (Bidirectional lossy & half-W1) | Exact energy-conserving segment-loss generator; Bragg collective loss slope $c_L = \lim_{N\to\infty} \frac{1}{N}[-\partial_{\alpha d}\beta_B^{\mathrm{init}}|_0] = 1/3$ (at $N=80, \beta_0=0.99$: `0.32704` init, `0.32703` int); half-W1 ($D_+=0.92, \beta_0=0.71/1.51=0.4702$) beats symmetric Bragg for single-atom forward collection (`0.06501` vs. `0.02919` at $N=16, \phi=\pi/2$); unconditional subradiant linewidth floor $-2\operatorname{Re}\lambda \ge 1 - \beta_0 = 0.52980$ (and `0.000342` at $\beta_0=1, \alpha d=10^{-3}, N=64$ vs. $8\times 10^{-6}$ lossless). | SymPy exact (`n<=4`); 80-dps Arb Lyapunov err `< 1e-75`; Arb vs. C++17 Cayley–Smith `2.66e-15` |
| **T3** (Slow-light $n_g$ trade-off) | Calibrated to Bouscal ($a_0 = 31.2113, n_{g,\min} = 3.35$): linear loss $\tilde\alpha_1 n_g$ gives leading-order plateau $c_0 = 2\sqrt{a_0\tilde\alpha_1/3}$ (`0.006451` at $\tilde\alpha_1 = 10^{-6}$, `0.567 dB/mm` at $n_g=27.7$; continuum limit `0.006429`), **not** a finite-$N$ lower bound (`0.003943` at $N=2$, `0.006410` at $N=256$); unconstrained $n_g^*$ drops below the floor $n_{g,\min}=3.35$ near $N \approx 2888$ (leading-order $N_{\mathrm{lin,floor}}=2888.5$; exact $n_g^*(2888)=3.347$, floored `0.006823` at $N=4096$). Pure quadratic loss $\tilde\alpha_2 n_g^2$ yields $n_g^* = \Theta(N^{-2/3})$ and $1 - \beta_B^* = \Theta(N^{-1/3})$ until hitting $n_{g,\min}$ at $N_{\mathrm{floor}} = 3528.9$ ($\tilde\alpha_2 = 10^{-7}$, `1.572 dB/mm`). Unconditional chiral single-atom bounds $\sup_{n_g} p_{+,1} = O(N^{-1})$ ($\tilde\alpha_1 > 0$) and $O(N^{-3/4})$ ($\tilde\alpha_2 > 0$): for fixed $\tilde\alpha_1 > 0$, the large-$N$ ratio tends to the loss-dependent Bessel limit $R_{\lim}(a_0\tilde\alpha_1)$ (`0.636869` at $\tilde\alpha_1=10^{-4}$, `0.672311` at $\tilde\alpha_1=10^{-2}$, `0.695728` at $\tilde\alpha_1=10^{-1}$; `0.6363` at $N=256, \tilde\alpha_1=10^{-4}$), reaching $2/\pi \approx 0.636620$ only as $a_0\tilde\alpha_1 \to 0$ (whereas for fixed $\tilde\alpha_2>0$, the quadratic limit is $2/\pi$). | SymPy exact; cancellation-free `expm1` Python vs. C++17 golden-section: infid diff `2.60e-18` / `4.34e-18`, $n_g^*$ rel diff `1.89e-09` / `9.34e-09` |
| **T4** (Thermal disorder & detuning HOM) | Exact Debye–Waller ratio-of-averages amplification $e^{+\sigma_\phi^2}$; quantum HO thermal widths $\sigma_q(T) = \sqrt{(\hbar/2m\omega_q)\coth(\hbar\omega_q/2k_B T)}$ for $^{87}\mathrm{Rb}$ in Bouscal's trap (ZPF `5.764 / 5.392 / 26.47 nm`, $\hbar\omega_q/k_B = 83.99 / 95.98 / 3.98\,\mu\mathrm{K}$): at $T=10\,\mu\mathrm{K}$, $\sigma_x=5.766\,\mathrm{nm}$ (not classical `2.813`); at $T = 1300\,\mu\mathrm{K}$ ($U/2$), $\sigma_x = 32.079\,\mathrm{nm}$, $\sigma_y = 28.070\,\mathrm{nm}$, $\sigma_z = 676.24\,\mathrm{nm}$, $e^{-\sigma_\phi^2} = 0.9355$ (free $k_0$) / $0.7977$ (BZ edge $\pi/a$). On the fixed dimensionless MC grid at $N=16$, comparing each quantity to its own ordered value: for symmetric Bragg ($\sigma_\phi=0.475$), $\beta_B^{\mathrm{init}}$ drops `0.9342 -> 0.9198` (`1.44 pp`) vs. $\beta_B^{\mathrm{int}}$ `0.9342 -> 0.8783` (`5.59 pp`, `3.9x`); for half-W1 $D_+=0.92$ ($\sigma_\phi=0.258$), $\beta_B^{\mathrm{init}}$ drops `0.9342 -> 0.9302` (`0.40 pp`) vs. $\beta_B^{\mathrm{int}}$ `0.8639 -> 0.8309` (`3.30 pp`, `8.3x`; separate from the intrinsic `7.03 pp` ordered chiral gap). Exact Bragg dimer visibility $V_{12}^+ = (1-\beta_0)^2(\delta^2+1)/(1-\beta_0+\delta^2)^2$ is *lower* than isolated $1/(1+\delta^2)$ and jumps discontinuously to $V_{12}^+ \equiv 0$ for all $\delta \ne 0$ at $\beta_0 = 1$. | SymPy exact; dimer err `8.33e-17`; 4000-trial/pt C++17 MC vs. 400-trial Python MC max `z = 1.697` |
| **T5** (Dynamic PDF audit & benchmark) | 14 dynamic 80-dps Arb checks across printed primary-source scalars (`13/14` within tolerance, zero hardcoded booleans); dynamically flags a factor-of-10 typographical error in [Takahata et al. (2026)](https://arxiv.org/abs/2603.21812) p. 5 ($d_0 = 0.077$ printed vs. $\mathrm{OD}/N = 1.2/155 = 0.007742$; their $\beta = 0.38\%$ uses the true value $0.003871$). At $N=155$, symmetric Bragg collective $\beta_B = 0.3759$ while per-atom $p_{\mathrm{tot},i} = 0.002425$. | Dynamic Arb audit; cross-checks `#376` (`1/81`, `11/27`, `65/81`, `9/91`) identically |

## Figures

- `plots/fig1_chiral_scaling.png` — Exact chiral $m^{-1/2}$ extinction and growing pairwise HOM coherence length.
- `plots/fig2_halfw1_vs_bragg.png` — Half-W1 ($D_+=0.92$) vs. symmetric Bragg single-atom yield and Bloch-phase sweep ($N=16$).
- `plots/fig3_slowlight_tradeoff.png` — Collective slow-light ceiling/scaling vs. chiral single-atom impossibility bounds.
- `plots/fig4_disorder_benchmark.png` — Collective detuning-mismatch HOM visibility and PC-1555 cross-platform scaling benchmark.

## Reproduction

Requirements: Python 3.13 with `sympy`, `python-flint`, `mpmath`, `numpy`, `scipy`, `matplotlib`, and a C++17 compiler (`g++`).

```bash
export PYTHONDONTWRITEBYTECODE=1
export SOURCE_DATE_EPOCH=0
bash slurm/run_all.sbatch
```

This compiles `src/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, executes Theorems 1–5 and the ISO C++17 cross-check twice verifying byte-identical outputs in `data/` and `plots/`, runs `src/test_tamper.py` (40 adversarial tamper tests plus `-O` and `PYTHONOPTIMIZE=1` literal `exit 2` refusal checks), refreshes `manifest.json`, and asserts zero `.pyc`/`__pycache__` files.

## Files & licensing

- `proof.md` — Full analytical proofs and verified numerical tables.
- `log.md` — Research log including caught bugs, intuition corrections, and verification history.
- `data/primary_sources.json` — Visually verified scalar parameters and page/figure locators (no PDFs or `.tex` sources redistributed).
- `src/` — Reproducible Python (`SymPy`, `python-flint` Arb, `mpmath`, `SciPy`) and ISO C++17 source code.
- `trace/events.jsonl` — Selected UTC technical record with SHA-256 checksums.
- `manifest.json` — SHA-256 manifest of all tracked repository files.

Code is licensed under **Apache-2.0** (`LICENSE`); text and generated data artifacts are licensed under **CC BY 4.0**.
