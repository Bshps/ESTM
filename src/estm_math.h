#ifndef ESTM_MATH_HPP
#define ESTM_MATH_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace estm {

// Numerically stable log-sum-exp for a raw array
inline double log_sum_exp(const double* x, int n) {
    double m = x[0];
    for (int i = 1; i < n; ++i) {
        if (x[i] > m) m = x[i];
    }
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        s += std::exp(x[i] - m);
    }
    return m + std::log(s);
}

// Compute theta (length K) from eta (length K-1) with reference topic K-1 fixed at 0
inline void eta_to_theta(const double* eta, int K, double* theta) {
    const int K1 = K - 1;
    double m = 0.0;
    for (int k = 0; k < K1; ++k) {
        if (eta[k] > m) m = eta[k];
    }
    double s = 0.0;
    for (int k = 0; k < K1; ++k) {
        theta[k] = std::exp(eta[k] - m);
        s += theta[k];
    }
    theta[K1] = std::exp(-m);
    s += theta[K1];
    const double inv_s = 1.0 / s;
    for (int k = 0; k < K; ++k) {
        theta[k] *= inv_s;
    }
}

// In-place lower-triangular Cholesky decomposition of symmetric matrix A (n x n, row-major)
// Returns true on success. L is stored in lower triangle of L_out.
inline bool cholesky_decomp(const double* A, int n, double* L) {
    for (int i = 0; i < n * n; ++i) L[i] = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = A[i * n + j];
            for (int k = 0; k < j; ++k) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (sum <= 1e-14 || !std::isfinite(sum)) {
                    return false;
                }
                L[i * n + j] = std::sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    return true;
}

// Solve L L^T x = b given lower-triangular Cholesky factor L (n x n, row-major)
inline void cholesky_solve(const double* L, int n, const double* b, double* x) {
    // Forward substitution: L y = b
    for (int i = 0; i < n; ++i) {
        double sum = b[i];
        for (int j = 0; j < i; ++j) {
            sum -= L[i * n + j] * x[j];
        }
        x[i] = sum / L[i * n + i];
    }
    // Backward substitution: L^T x = y
    for (int i = n - 1; i >= 0; --i) {
        double sum = x[i];
        for (int j = i + 1; j < n; ++j) {
            sum -= L[j * n + i] * x[j];
        }
        x[i] = sum / L[i * n + i];
    }
}

// Compute inverse A^{-1} = (L L^T)^{-1} given lower-triangular L (n x n, row-major)
// Also returns log|A^{-1}| / 2 = -sum_i log(L_{ii})
inline double cholesky_inverse(const double* L, int n, double* invA) {
    std::vector<double> Linv(static_cast<size_t>(n) * n, 0.0);
    double half_logdet_inv = 0.0;
    for (int i = 0; i < n; ++i) {
        double diag = L[i * n + i];
        half_logdet_inv -= std::log(diag);
        Linv[i * n + i] = 1.0 / diag;
        for (int j = i + 1; j < n; ++j) {
            double sum = 0.0;
            for (int k = i; k < j; ++k) {
                sum -= L[j * n + k] * Linv[k * n + i];
            }
            Linv[j * n + i] = sum / L[j * n + j];
        }
    }
    // invA = Linv^T * Linv
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            double sum = 0.0;
            for (int k = j; k < n; ++k) {
                sum += Linv[k * n + i] * Linv[k * n + j];
            }
            invA[i * n + j] = sum;
            invA[j * n + i] = sum;
        }
    }
    return half_logdet_inv;
}

// 1D Cubic Hermite lookup table for topic partition functions:
//   log A_k(tau) = log sum_v exp(tau * u_{k,v})
//   mu_u(tau)    = E_{beta(tau)}[u_k]
//   var_u(tau)   = Var_{beta(tau)}(u_k)
// Indexed on uniform lambda grid [lam_min, lam_max] with tau = exp(lambda).
struct TopicPartitionTable {
    int K = 0;
    int G = 0;
    double lam_min = -2.5;
    double lam_max = 2.5;
    double step = 0.025;
    double inv_step = 40.0;

    // Layout: [k * G + g]
    std::vector<double> logA;
    std::vector<double> dlogA_dlam; // tau * mu_u(tau)
    std::vector<double> mu_u;
    std::vector<double> dmu_dlam;   // tau * var_u(tau)
    std::vector<double> var_u;

    void build(const double* u_row, int K_in, int V, double lmin, double lmax, int G_in = 241) {
        K = K_in;
        G = G_in;
        lam_min = lmin;
        lam_max = lmax;
        step = (lam_max - lam_min) / static_cast<double>(G - 1);
        inv_step = 1.0 / step;

        const size_t total = static_cast<size_t>(K) * static_cast<size_t>(G);
        logA.resize(total);
        dlogA_dlam.resize(total);
        mu_u.resize(total);
        dmu_dlam.resize(total);
        var_u.resize(total);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int k = 0; k < K; ++k) {
            const double* uk = u_row + static_cast<size_t>(k) * V;
            std::vector<double> w(V);
            for (int g = 0; g < G; ++g) {
                const double lam = lam_min + g * step;
                const double tau = std::exp(lam);
                double max_val = tau * uk[0];
                for (int v = 1; v < V; ++v) {
                    double val = tau * uk[v];
                    if (val > max_val) max_val = val;
                }
                double sum_w = 0.0;
                double sum_wu = 0.0;
                for (int v = 0; v < V; ++v) {
                    double wt = std::exp(tau * uk[v] - max_val);
                    w[v] = wt;
                    sum_w += wt;
                    sum_wu += wt * uk[v];
                }
                const double inv_sw = 1.0 / sum_w;
                const double m_u = sum_wu * inv_sw;
                double sum_wdiff2 = 0.0;
                for (int v = 0; v < V; ++v) {
                    double diff = uk[v] - m_u;
                    sum_wdiff2 += w[v] * diff * diff;
                }
                double v_u = sum_wdiff2 * inv_sw;
                if (v_u < 1e-12) v_u = 1e-12;

                const size_t idx = static_cast<size_t>(k) * G + g;
                logA[idx] = max_val + std::log(sum_w);
                mu_u[idx] = m_u;
                var_u[idx] = v_u;
                dlogA_dlam[idx] = tau * m_u;
                dmu_dlam[idx] = tau * v_u;
            }
        }
    }

    inline void eval(int k, double lam, double& out_logA, double& out_mu, double& out_var) const {
        if (lam <= lam_min) {
            const size_t idx = static_cast<size_t>(k) * G;
            out_logA = logA[idx];
            out_mu = mu_u[idx];
            out_var = var_u[idx];
            return;
        }
        if (lam >= lam_max) {
            const size_t idx = static_cast<size_t>(k) * G + (G - 1);
            out_logA = logA[idx];
            out_mu = mu_u[idx];
            out_var = var_u[idx];
            return;
        }
        const double pos = (lam - lam_min) * inv_step;
        int g = static_cast<int>(pos);
        if (g >= G - 1) g = G - 2;
        const double t = pos - static_cast<double>(g);
        const double t2 = t * t;
        const double t3 = t2 * t;
        const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        const double h10 = (t3 - 2.0 * t2 + t) * step;
        const double h01 = -2.0 * t3 + 3.0 * t2;
        const double h11 = (t3 - t2) * step;

        const size_t i0 = static_cast<size_t>(k) * G + g;
        const size_t i1 = i0 + 1;

        out_logA = h00 * logA[i0] + h10 * dlogA_dlam[i0] + h01 * logA[i1] + h11 * dlogA_dlam[i1];
        out_mu   = h00 * mu_u[i0] + h10 * dmu_dlam[i0]   + h01 * mu_u[i1] + h11 * dmu_dlam[i1];
        out_var  = (1.0 - t) * var_u[i0] + t * var_u[i1];
        if (out_var < 1e-12) out_var = 1e-12;
    }

    inline double eval_logA(int k, double lam) const {
        double a, m, v;
        eval(k, lam, a, m, v);
        return a;
    }
};

} // namespace estm

#endif // ESTM_MATH_HPP
