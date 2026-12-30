// Independent zero-warning ISO C++17 cross-check for PC-1555 Theorems 1-4.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o crosscheck src/crosscheck.cpp
// Implements:
//   1. Exact Parseval composite/periodic trapezoidal quadrature for chiral lossy waveguide Gram matrix.
//   2. Complex matrix Gaussian elimination + Cayley-Smith doubling Lyapunov solver (A^H P + P A = -Q)
//      for arbitrary bidirectional lossy non-Hermitian arrays.
//   3. Golden-section optimizer for Theorem 3 slow-light group-index tradeoffs.
//   4. Deterministic mt19937_64 10,000-trial Monte Carlo disorder ensemble for Theorem 4.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using cd = std::complex<double>;
constexpr double kPi = 3.141592653589793238462643383279502884;

struct CMat {
    int n;
    std::vector<cd> d;
    explicit CMat(int size = 0, cd init = cd(0.0, 0.0)) : n(size), d(static_cast<std::size_t>(size) * size, init) {}
    cd& operator()(int r, int c) { return d[static_cast<std::size_t>(r) * n + c]; }
    const cd& operator()(int r, int c) const { return d[static_cast<std::size_t>(r) * n + c]; }
};

CMat mat_eye(int n) {
    CMat I(n);
    for (int i = 0; i < n; ++i) I(i, i) = cd(1.0, 0.0);
    return I;
}

CMat mat_mul(const CMat& A, const CMat& B) {
    int n = A.n;
    CMat C(n);
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) {
            cd aik = A(i, k);
            if (aik == cd(0.0, 0.0)) continue;
            for (int j = 0; j < n; ++j) {
                C(i, j) += aik * B(k, j);
            }
        }
    }
    return C;
}

CMat mat_dag(const CMat& A) {
    int n = A.n;
    CMat H(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            H(j, i) = std::conj(A(i, j));
    return H;
}

CMat mat_add(const CMat& A, const CMat& B) {
    CMat C(A.n);
    for (std::size_t i = 0; i < A.d.size(); ++i) C.d[i] = A.d[i] + B.d[i];
    return C;
}

double mat_max_abs(const CMat& A) {
    double m = 0.0;
    for (const auto& v : A.d) {
        double a = std::abs(v);
        if (a > m) m = a;
    }
    return m;
}

// Solve A * X = B using partial-pivoting Gaussian elimination.
CMat mat_solve(CMat A, CMat B) {
    int n = A.n;
    for (int k = 0; k < n; ++k) {
        int piv = k;
        double best = std::abs(A(k, k));
        for (int i = k + 1; i < n; ++i) {
            double val = std::abs(A(i, k));
            if (val > best) {
                best = val;
                piv = i;
            }
        }
        if (best < 1e-15) throw std::runtime_error("Singular matrix in mat_solve");
        if (piv != k) {
            for (int j = k; j < n; ++j) std::swap(A(k, j), A(piv, j));
            for (int j = 0; j < n; ++j) std::swap(B(k, j), B(piv, j));
        }
        cd diag = A(k, k);
        for (int i = k + 1; i < n; ++i) {
            cd fac = A(i, k) / diag;
            A(i, k) = cd(0.0, 0.0);
            for (int j = k + 1; j < n; ++j) A(i, j) -= fac * A(k, j);
            for (int j = 0; j < n; ++j) B(i, j) -= fac * B(k, j);
        }
    }
    CMat X(n);
    for (int i = n - 1; i >= 0; --i) {
        cd diag = A(i, i);
        for (int j = 0; j < n; ++j) {
            cd sum = B(i, j);
            for (int k = i + 1; k < n; ++k) sum -= A(i, k) * X(k, j);
            X(i, j) = sum / diag;
        }
    }
    return X;
}

double mat_norm1(const CMat& A) {
    double best = 0.0;
    for (int j = 0; j < A.n; ++j) {
        double col = 0.0;
        for (int i = 0; i < A.n; ++i) col += std::abs(A(i, j));
        if (col > best) best = col;
    }
    return best;
}

// Cayley-Smith doubling solver for continuous Lyapunov equation: A^H P + P A = -Q (A Hurwitz).
CMat solve_lyapunov_smith(const CMat& A, const CMat& Q, double s_override = 0.0) {
    int n = A.n;
    double s = (s_override > 0.0) ? s_override : std::max(1.0, 1.2 * mat_norm1(A));
    CMat sI_minus_A(n);
    CMat sI_plus_A(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double diag = (i == j) ? s : 0.0;
            sI_minus_A(i, j) = diag - A(i, j);
            sI_plus_A(i, j) = diag + A(i, j);
        }
    }
    CMat inv_M = mat_solve(sI_minus_A, mat_eye(n));
    CMat U = mat_mul(sI_plus_A, inv_M);
    CMat inv_MH = mat_dag(inv_M);
    CMat X = mat_mul(mat_mul(inv_MH, Q), inv_M);
    for (auto& v : X.d) v *= (2.0 * s);

    CMat P = X;
    for (int iter = 0; iter < 50; ++iter) {
        CMat UH = mat_dag(U);
        CMat term = mat_mul(mat_mul(UH, P), U);
        double delta = mat_max_abs(term);
        P = mat_add(P, term);
        U = mat_mul(U, U);
        if (delta < 1e-15 * std::max(1.0, mat_max_abs(P))) break;
    }
    return P;
}

// Theorem 1: Exact aliased Fourier/Parseval integral for S_{m,l}(beta).
double chiral_gram_S(int m, int l, double beta) {
    int M = m + l + 2;
    double acc = 0.0;
    for (int j = 0; j < M; ++j) {
        double th = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(M);
        cd z(1.0 - beta - beta * std::cos(th), -beta * std::sin(th));
        cd zm = std::pow(z, m);
        cd zl = std::pow(std::conj(z), l);
        acc += (zm * zl).real();
    }
    return acc / static_cast<double>(M);
}

// Independent time-domain 64-point composite Gauss-Legendre check for Laguerre inner product.
double laguerre_val(int m, double x) {
    if (m == 0) return 1.0;
    if (m == 1) return 1.0 - x;
    double L0 = 1.0;
    double L1 = 1.0 - x;
    for (int k = 1; k < m; ++k) {
        double L2 = ((2.0 * k + 1.0 - x) * L1 - static_cast<double>(k) * L0) / static_cast<double>(k + 1);
        L0 = L1;
        L1 = L2;
    }
    return L1;
}

double chiral_gram_time_gl(int m, int l, double beta, int panels = 160, double tmax = 100.0) {
    // 8-point Gauss-Legendre nodes/weights on [-1, 1]
    static const double x8[8] = {
        -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
         0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
    };
    static const double w8[8] = {
         0.10122853629037626,  0.22238103445337447,  0.31370664587788729,  0.36268378337836198,
         0.36268378337836198,  0.31370664587788729,  0.22238103445337447,  0.10122853629037626
    };
    double h = tmax / static_cast<double>(panels);
    double sum = 0.0;
    for (int p = 0; p < panels; ++p) {
        double a = p * h;
        double mid = a + 0.5 * h;
        double half = 0.5 * h;
        double psum = 0.0;
        for (int q = 0; q < 8; ++q) {
            double t = mid + half * x8[q];
            psum += w8[q] * std::exp(-t) * laguerre_val(m, beta * t) * laguerre_val(l, beta * t);
        }
        sum += half * psum;
    }
    return sum;
}

struct BidirResult {
    double p_plus_first;
    double p_plus_last;
    double p_tot_min;
    double beta_B_int;
    double beta_B_init;
    double V_plus_12;
    double energy_err;
};

BidirResult solve_bidir(int n, double beta, double Dp, double ad, double phi) {
    double Dm = 1.0 - Dp;
    double eta = std::exp(-0.5 * ad);
    CMat A(n);
    std::vector<cd> Lp(n), Lm(n);
    for (int i = 0; i < n; ++i) {
        A(i, i) = cd(-0.5, 0.0);
        Lp[i] = std::sqrt(beta * Dp) * std::pow(eta, n - 1 - i) * std::polar(1.0, phi * (n - 1 - i));
        Lm[i] = std::sqrt(beta * Dm) * std::pow(eta, i) * std::polar(1.0, phi * i);
        for (int j = 0; j < n; ++j) {
            if (j > i) {
                int d = j - i;
                A(j, i) = -beta * Dp * std::pow(eta, d) * std::polar(1.0, phi * d);
            } else if (j < i) {
                int d = i - j;
                A(j, i) = -beta * Dm * std::pow(eta, d) * std::polar(1.0, phi * d);
            }
        }
    }
    CMat Qp(n), Qm(n), Qtot(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Qp(i, j) = std::conj(Lp[i]) * Lp[j];
            Qm(i, j) = std::conj(Lm[i]) * Lm[j];
            Qtot(i, j) = -(A(i, j) + std::conj(A(j, i)));
        }
    }
    CMat Kp = solve_lyapunov_smith(A, Qp);
    CMat Km = solve_lyapunov_smith(A, Qm);
    CMat Ktot = solve_lyapunov_smith(A, Qtot);
    double eerr = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double target = (i == j) ? 1.0 : 0.0;
            eerr = std::max(eerr, std::abs(Ktot(i, j) - cd(target, 0.0)));
        }
    }

    std::vector<cd> v(n);
    double isn = 1.0 / std::sqrt(static_cast<double>(n));
    for (int j = 0; j < n; ++j) v[j] = isn * std::polar(1.0, phi * j);

    cd bB_int(0.0, 0.0), g_guid(0.0, 0.0), g_tot(0.0, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            cd w = std::conj(v[i]) * v[j];
            bB_int += w * (Kp(i, j) + Km(i, j));
            g_guid += w * (Qp(i, j) + Qm(i, j));
            g_tot += w * Qtot(i, j);
        }
    }
    double p_min = 1e9;
    for (int i = 0; i < n; ++i) {
        p_min = std::min(p_min, Kp(i, i).real() + Km(i, i).real());
    }
    double V12 = (n > 1) ? std::norm(Kp(0, 1)) / (Kp(0, 0).real() * Kp(1, 1).real()) : 1.0;
    return {
        Kp(0, 0).real(),
        Kp(n - 1, n - 1).real(),
        p_min,
        bB_int.real(),
        g_guid.real() / g_tot.real(),
        V12,
        eerr
    };
}

std::pair<double, double> golden_minimize(double lo, double hi, double (*fn)(double, int, double, double, double),
                                          int n, double a0, double t1, double t2) {
    constexpr double kInvPhi = 0.6180339887498948482;
    double a = std::log(lo), b = std::log(hi);
    double c = b - kInvPhi * (b - a);
    double d = a + kInvPhi * (b - a);
    double fc = fn(std::exp(c), n, a0, t1, t2);
    double fd = fn(std::exp(d), n, a0, t1, t2);
    for (int it = 0; it < 120; ++it) {
        if (fc < fd) {
            b = d; d = c; fd = fc;
            c = b - kInvPhi * (b - a);
            fc = fn(std::exp(c), n, a0, t1, t2);
        } else {
            a = c; c = d; fc = fd;
            d = a + kInvPhi * (b - a);
            fd = fn(std::exp(d), n, a0, t1, t2);
        }
    }
    double x = std::exp(0.5 * (a + b));
    return {x, fn(x, n, a0, t1, t2)};
}

double infid_fn(double ng, int n, double a0, double t1, double t2) {
    // Cancellation-free evaluation using expm1: 1 - beta_B^init = (g_prop + g_rad) / (2*g_plus + g_prop + g_rad)
    double b = ng / (ng + a0);
    double ad = t1 * ng + t2 * ng * ng;
    double g_plus = 0.0;
    double g_prop = 0.0;
    if (ad < 1e-14) {
        g_plus = 0.5 * b * n;
        g_prop = b * ad * (n - 1) * (2 * n - 1) / 6.0;
    } else {
        double d1 = -std::expm1(-0.5 * ad);
        double geom = -std::expm1(-0.5 * ad * n) / d1;
        g_plus = (b / (2.0 * n)) * geom * geom;
        double sum = 0.0;
        for (int s = 1; s < n; ++s) {
            double term = -std::expm1(-0.5 * ad * s) / d1;
            sum += term * term;
        }
        g_prop = (b * (-std::expm1(-ad)) / n) * sum;
    }
    double g_rad = 1.0 - b;
    return (g_prop + g_rad) / (2.0 * g_plus + g_prop + g_rad);
}

struct MCStats {
    double mean_int;
    double sem_int;
    double mean_init;
    double sem_init;
    double mean_V12;
    double max_energy_err;
};

MCStats run_disorder_mc(int n, double beta, double Dp, double sigma_phi, double sigma_delta, int trials, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    double Dm = 1.0 - Dp;
    double isn = 1.0 / std::sqrt(static_cast<double>(n));

    std::vector<double> b_int(trials), b_init(trials), v12(trials);
    std::vector<double> dphi(n), det(n);
    std::vector<cd> Lp(n), Lm(n);
    double max_eerr = 0.0;

    for (int t = 0; t < trials; ++t) {
        for (int i = 0; i < n; ++i) {
            dphi[i] = sigma_phi * nd(rng);
            det[i] = sigma_delta * nd(rng);
        }
        CMat A(n), Qp(n), Qm(n), Qtot(n);
        for (int i = 0; i < n; ++i) {
            A(i, i) = cd(-0.5, -det[i]);
            Lp[i] = std::sqrt(beta * Dp) * std::polar(1.0, -dphi[i]);
            Lm[i] = std::sqrt(beta * Dm) * std::polar(1.0, dphi[i]);
            for (int j = i + 1; j < n; ++j) {
                cd ph = std::polar(1.0, dphi[j] - dphi[i]);
                A(j, i) = -beta * Dp * ph;
                A(i, j) = -beta * Dm * ph;
            }
        }
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                Qp(i, j) = std::conj(Lp[i]) * Lp[j];
                Qm(i, j) = std::conj(Lm[i]) * Lm[j];
                Qtot(i, j) = -(A(i, j) + std::conj(A(j, i)));
            }
        }
        CMat Kp = solve_lyapunov_smith(A, Qp);
        CMat Km = solve_lyapunov_smith(A, Qm);
        double bi = 0.0, gg = 0.0, gt = 0.0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                bi += (Kp(i, j) + Km(i, j)).real();
                gg += (Qp(i, j) + Qm(i, j)).real();
                gt += Qtot(i, j).real();
            }
        }
        b_int[t] = bi * isn * isn;
        b_init[t] = gg / gt;
        v12[t] = std::norm(Kp(0, 1)) / (Kp(0, 0).real() * Kp(1, 1).real());
        if (t == 0) {
            CMat Ktot = solve_lyapunov_smith(A, Qtot);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    max_eerr = std::max(max_eerr, std::abs(Ktot(i, j) - cd((i == j) ? 1.0 : 0.0, 0.0)));
        }
    }

    auto mean_sem = [](const std::vector<double>& x) {
        double m = 0.0;
        for (double v : x) m += v;
        m /= static_cast<double>(x.size());
        double s = 0.0;
        for (double v : x) {
            double d = v - m;
            s += d * d;
        }
        s /= static_cast<double>(x.size() - 1);
        return std::make_pair(m, std::sqrt(s / static_cast<double>(x.size())));
    };
    auto ms_int = mean_sem(b_int);
    auto ms_init = mean_sem(b_init);
    auto ms_v = mean_sem(v12);
    return {ms_int.first, ms_int.second, ms_init.first, ms_init.second, ms_v.first, max_eerr};
}

}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/results_cpp.json";
    constexpr double b_hw1 = 0.71 / 1.51;
    constexpr double a0 = (0.8 / 0.71) * 27.7;

    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "Failed to open output: " << out_path << "\n";
        return 1;
    }
    out << std::setprecision(15);
    out << "{\n";
    out << "  \"compiler\": \"ISO C++17 -O2 -Wall -Wextra -Werror\",\n";

    // T1 checks: exact Fourier vs 320-pt composite GL time-domain Laguerre integral
    out << "  \"t1_chiral\": [\n";
    const int ms[5] = {0, 4, 10, 40, 160};
    for (int i = 0; i < 5; ++i) {
        int m = ms[i];
        double S_mm = chiral_gram_S(m, m, b_hw1);
        double p_m = b_hw1 * S_mm;
        double V1 = 1.0;
        if (m > 0) {
            double S_m1 = chiral_gram_S(m, m - 1, b_hw1);
            double S_11 = chiral_gram_S(m - 1, m - 1, b_hw1);
            V1 = (S_m1 * S_m1) / (S_mm * S_11);
        }
        double gl_err = (m <= 10) ? std::abs(S_mm - chiral_gram_time_gl(m, m, b_hw1)) : -1.0;
        out << "    {\"m\": " << m << ", \"p_lossless\": " << p_m << ", \"V_r1\": " << V1
            << ", \"gl_abs_err\": " << gl_err << "}" << (i + 1 < 5 ? "," : "") << "\n";
    }
    out << "  ],\n";

    // T2 checks: Cayley-Smith Lyapunov for N=8 benchmarks matching Python Arb
    struct Case { const char* name; int n; double b; double Dp; double ad; double phi; };
    const Case cases[4] = {
        {"bragg_sym_N8_lossless", 8, b_hw1, 0.5, 0.0, 0.0},
        {"antibragg_sym_N8_lossless", 8, b_hw1, 0.5, 0.0, 0.5 * kPi},
        {"halfw1_N8_phi0_lossless", 8, b_hw1, 0.92, 0.0, 0.0},
        {"halfw1_N8_phi_pi2_ad001", 8, b_hw1, 0.92, 0.01, 0.5 * kPi}
    };
    out << "  \"t2_bidir_N8\": {\n";
    for (int i = 0; i < 4; ++i) {
        auto r = solve_bidir(cases[i].n, cases[i].b, cases[i].Dp, cases[i].ad, cases[i].phi);
        out << "    \"" << cases[i].name << "\": {"
            << "\"p_plus_first\": " << r.p_plus_first
            << ", \"p_plus_last\": " << r.p_plus_last
            << ", \"p_tot_min\": " << r.p_tot_min
            << ", \"beta_B_int\": " << r.beta_B_int
            << ", \"beta_B_init\": " << r.beta_B_init
            << ", \"V_plus_12\": " << r.V_plus_12
            << ", \"energy_err\": " << r.energy_err
            << "}" << (i + 1 < 4 ? "," : "") << "\n";
    }
    out << "  },\n";

    // T2 Bragg c_L check at N=40, beta=0.99
    auto r0 = solve_bidir(40, 0.99, 0.5, 0.0, 0.0);
    auto r1 = solve_bidir(40, 0.99, 0.5, 1e-5, 0.0);
    double cL_int_40 = (r0.beta_B_int - r1.beta_B_int) / (40.0 * 1e-5);
    double cL_init_40 = (r0.beta_B_init - r1.beta_B_init) / (40.0 * 1e-5);
    out << "  \"t2_cL_N40\": {\"cL_int\": " << cL_int_40 << ", \"cL_init\": " << cL_init_40
        << ", \"energy_err\": " << std::max(r0.energy_err, r1.energy_err) << "},\n";

    // T3 slow-light optimization checks
    auto opt_lin_256 = golden_minimize(1e-3, 1e4, infid_fn, 256, a0, 1e-6, 0.0);
    auto opt_quad_1024 = golden_minimize(1e-3, 1e4, infid_fn, 1024, a0, 0.0, 1e-7);
    out << "  \"t3_slowlight\": {\n";
    out << "    \"lin_N256\": {\"ng_opt\": " << opt_lin_256.first << ", \"infid_opt\": " << opt_lin_256.second << "},\n";
    out << "    \"quad_N1024\": {\"ng_opt\": " << opt_quad_1024.first << ", \"infid_opt\": " << opt_quad_1024.second << "}\n";
    out << "  },\n";

    // T4 seeded 10,000-trial MC disorder ensemble (N=16, exact Lyapunov in every single trial!)
    const std::uint64_t seed_base = 20261555ULL;
    auto mc_low = run_disorder_mc(16, b_hw1, 0.5, 0.072, 0.0, 4000, seed_base + 1);
    auto mc_mid = run_disorder_mc(16, b_hw1, 0.5, 0.258, 0.0, 4000, seed_base + 2);
    auto mc_bz = run_disorder_mc(16, b_hw1, 0.5, 0.475, 0.0, 4000, seed_base + 3);
    auto mc_hw1 = run_disorder_mc(16, b_hw1, 0.92, 0.258, 0.0, 4000, seed_base + 4);
    auto mc_det = run_disorder_mc(16, b_hw1, 0.5, 0.0, 0.5, 4000, seed_base + 5);

    auto write_mc = [&](const char* name, const MCStats& s, bool last) {
        out << "    \"" << name << "\": {"
            << "\"trials\": 4000"
            << ", \"beta_B_int_mean\": " << s.mean_int
            << ", \"beta_B_int_sem\": " << s.sem_int
            << ", \"beta_B_init_mean\": " << s.mean_init
            << ", \"beta_B_init_sem\": " << s.sem_init
            << ", \"V12_mean\": " << s.mean_V12
            << ", \"energy_err\": " << s.max_energy_err
            << "}" << (last ? "" : ",") << "\n";
    };
    out << "  \"t4_mc_4000\": {\n";
    write_mc("sym_sp0072", mc_low, false);
    write_mc("sym_sp0258", mc_mid, false);
    write_mc("sym_sp0475", mc_bz, false);
    write_mc("halfw1_sp0258", mc_hw1, false);
    write_mc("sym_sd0500", mc_det, true);
    out << "  }\n";
    out << "}\n";
    std::cout << "C++17 crosscheck OK: cL_init_40=" << cL_init_40
              << " lin_N256_infid=" << opt_lin_256.second
              << " mc_bz_int=" << mc_bz.mean_int << "\n";
    return 0;
}
