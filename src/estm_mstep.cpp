#include <algorithm>
#include <cmath>
#include <vector>

#include "estm_math.h"

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

using namespace estm;

namespace {

// Evaluate globally concave objective Q(u) and gradient g(u) for one topic k:
//   Q(u) = sum_v (S_v + alpha) * u_v
//          - sum_b W_b * log(sum_v exp(tau_b * u_v))
//          - V * alpha * log(sum_v exp(u_v))
// Returns Q(u).
double eval_topic_u(
    const std::vector<double>& u,
    const std::vector<double>& S_v,
    double alpha_beta,
    const std::vector<double>& bin_W,
    const std::vector<double>& bin_tau,
    std::vector<double>& grad,
    std::vector<double>& tmp_w
) {
    const int V = static_cast<int>(u.size());
    const int B = static_cast<int>(bin_W.size());
    const double V_alpha = static_cast<double>(V) * alpha_beta;

    double Q = 0.0;
    for (int v = 0; v < V; ++v) {
        const double coef = S_v[v] + alpha_beta;
        Q += coef * u[v];
        grad[v] = coef;
    }

    // Prior smoothing normalizer term: -V*alpha * logsumexp(u)
    if (V_alpha > 0.0) {
        double max_u = u[0];
        for (int v = 1; v < V; ++v) if (u[v] > max_u) max_u = u[v];
        double sum_e = 0.0;
        for (int v = 0; v < V; ++v) {
            double e = std::exp(u[v] - max_u);
            tmp_w[v] = e;
            sum_e += e;
        }
        Q -= V_alpha * (max_u + std::log(sum_e));
        const double scale = V_alpha / sum_e;
        for (int v = 0; v < V; ++v) {
            grad[v] -= scale * tmp_w[v];
        }
    }

    // Document/bin partition terms: -W_b * logsumexp(tau_b * u)
    for (int b = 0; b < B; ++b) {
        const double Wb = bin_W[b];
        if (Wb <= 0.0) continue;
        const double tb = bin_tau[b];
        double max_tu = tb * u[0];
        for (int v = 1; v < V; ++v) {
            double tu = tb * u[v];
            if (tu > max_tu) max_tu = tu;
        }
        double sum_e = 0.0;
        for (int v = 0; v < V; ++v) {
            double e = std::exp(tb * u[v] - max_tu);
            tmp_w[v] = e;
            sum_e += e;
        }
        Q -= Wb * (max_tu + std::log(sum_e));
        const double scale = (Wb * tb) / sum_e;
        for (int v = 0; v < V; ++v) {
            grad[v] -= scale * tmp_w[v];
        }
    }

    // Project gradient to zero-mean subspace (shift invariance of u)
    double mean_g = 0.0;
    for (int v = 0; v < V; ++v) mean_g += grad[v];
    mean_g /= static_cast<double>(V);
    for (int v = 0; v < V; ++v) grad[v] -= mean_g;

    return Q;
}

// Optimize one topic u_k via L-BFGS (maximizing concave Q(u))
void optimize_topic_u_lbfgs(
    std::vector<double>& u,
    const std::vector<double>& S_v,
    double alpha_beta,
    const std::vector<double>& bin_W,
    const std::vector<double>& bin_tau,
    int max_iter,
    double tol
) {
    const int V = static_cast<int>(u.size());
    const int M = 7;

    std::vector<double> grad(V), grad_new(V), tmp_w(V), dir(V), u_new(V);
    std::vector<std::vector<double>> s_hist(M, std::vector<double>(V, 0.0));
    std::vector<std::vector<double>> y_hist(M, std::vector<double>(V, 0.0));
    std::vector<double> rho_hist(M, 0.0);
    std::vector<double> alpha_lbfgs(M, 0.0);

    double Q = eval_topic_u(u, S_v, alpha_beta, bin_W, bin_tau, grad, tmp_w);
    int hist_len = 0;
    int hist_idx = 0;

    for (int it = 0; it < max_iter; ++it) {
        double gnorm = 0.0;
        for (int v = 0; v < V; ++v) {
            double ag = std::abs(grad[v]);
            if (ag > gnorm) gnorm = ag;
        }
        if (gnorm < tol) break;

        // L-BFGS two-loop recursion on negative objective (-Q, grad_neg = -grad)
        for (int v = 0; v < V; ++v) dir[v] = -grad[v];

        for (int i = hist_len - 1; i >= 0; --i) {
            int slot = (hist_idx - 1 - (hist_len - 1 - i) + M * 100) % M;
            double dot = 0.0;
            for (int v = 0; v < V; ++v) dot += s_hist[slot][v] * dir[v];
            alpha_lbfgs[i] = rho_hist[slot] * dot;
            for (int v = 0; v < V; ++v) dir[v] -= alpha_lbfgs[i] * y_hist[slot][v];
        }

        if (hist_len > 0) {
            int last = (hist_idx - 1 + M) % M;
            double sy = 0.0, yy = 0.0;
            for (int v = 0; v < V; ++v) {
                sy += s_hist[last][v] * y_hist[last][v];
                yy += y_hist[last][v] * y_hist[last][v];
            }
            double gamma = (yy > 1e-16) ? (sy / yy) : 1.0;
            if (gamma < 1e-6) gamma = 1e-6;
            if (gamma > 1e4) gamma = 1e4;
            for (int v = 0; v < V; ++v) dir[v] *= gamma;
        } else {
            // Scale initial steepest ascent step
            double scale = 1.0 / std::max(1.0, gnorm);
            for (int v = 0; v < V; ++v) dir[v] *= scale;
        }

        for (int i = 0; i < hist_len; ++i) {
            int slot = (hist_idx - hist_len + i + M * 100) % M;
            double dot = 0.0;
            for (int v = 0; v < V; ++v) dot += y_hist[slot][v] * dir[v];
            double beta_l = rho_hist[slot] * dot;
            for (int v = 0; v < V; ++v) dir[v] += s_hist[slot][v] * (alpha_lbfgs[i] - beta_l);
        }

        // Convert descent direction of (-Q) to ascent direction of Q
        double dir_deriv = 0.0;
        for (int v = 0; v < V; ++v) {
            dir[v] = -dir[v];
            dir_deriv += grad[v] * dir[v];
        }
        if (dir_deriv <= 0.0 || !std::isfinite(dir_deriv)) {
            // Reset L-BFGS memory and use steepest ascent
            hist_len = 0;
            double scale = 1.0 / std::max(1.0, gnorm);
            dir_deriv = 0.0;
            for (int v = 0; v < V; ++v) {
                dir[v] = grad[v] * scale;
                dir_deriv += grad[v] * dir[v];
            }
        }

        // Clamp extreme per-coordinate step to prevent exp overflow
        double max_d = 0.0;
        for (int v = 0; v < V; ++v) {
            double ad = std::abs(dir[v]);
            if (ad > max_d) max_d = ad;
        }
        if (max_d > 5.0) {
            double sc = 5.0 / max_d;
            for (int v = 0; v < V; ++v) dir[v] *= sc;
            dir_deriv *= sc;
        }

        // Armijo backtracking line search
        double step = 1.0;
        double Q_new = Q;
        bool accepted = false;
        for (int ls = 0; ls < 18; ++ls) {
            for (int v = 0; v < V; ++v) u_new[v] = u[v] + step * dir[v];
            // Re-normalize log-probabilities so logsumexp(u_new) = 0
            double lse = log_sum_exp(u_new.data(), V);
            for (int v = 0; v < V; ++v) {
                u_new[v] = std::max(-30.0, u_new[v] - lse);
            }
            lse = log_sum_exp(u_new.data(), V);
            for (int v = 0; v < V; ++v) u_new[v] -= lse;

            Q_new = eval_topic_u(u_new, S_v, alpha_beta, bin_W, bin_tau, grad_new, tmp_w);
            if (std::isfinite(Q_new) && Q_new >= Q + 1e-4 * step * dir_deriv) {
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) break;

        // Update L-BFGS curvature pair for (-Q): s = u_new - u, y = (-grad_new) - (-grad) = grad - grad_new
        double sy = 0.0;
        for (int v = 0; v < V; ++v) {
            double sv = u_new[v] - u[v];
            double yv = grad[v] - grad_new[v];
            s_hist[hist_idx][v] = sv;
            y_hist[hist_idx][v] = yv;
            sy += sv * yv;
        }
        if (sy > 1e-14) {
            rho_hist[hist_idx] = 1.0 / sy;
            hist_idx = (hist_idx + 1) % M;
            if (hist_len < M) hist_len++;
        }

        double max_du = 0.0;
        for (int v = 0; v < V; ++v) {
            double du = std::abs(u_new[v] - u[v]);
            if (du > max_du) max_du = du;
        }
        u.swap(u_new);
        grad.swap(grad_new);
        Q = Q_new;
        if (max_du < tol) break;
    }

    // Final exact normalization: sum_v exp(u_v) = 1
    double lse = log_sum_exp(u.data(), V);
    for (int v = 0; v < V; ++v) u[v] -= lse;
}

} // anonymous namespace

extern "C" SEXP estm_mstep_beta_cpp(
    SEXP S_kv_sexp,
    SEXP n_dk_sexp,
    SEXP lambda_mat_sexp,
    SEXP u_init_sexp,
    SEXP alpha_beta_sexp,
    SEXP max_iter_sexp,
    SEXP tol_sexp,
    SEXP n_bins_sexp
) {
    SEXP sdim = Rf_getAttrib(S_kv_sexp, R_DimSymbol);
    const int K = INTEGER(sdim)[0];
    const int V = INTEGER(sdim)[1];
    SEXP ndim = Rf_getAttrib(n_dk_sexp, R_DimSymbol);
    const int D = INTEGER(ndim)[0];

    const double* S_kv_col = REAL(S_kv_sexp);         // K x V
    const double* n_dk_col = REAL(n_dk_sexp);         // D x K
    const double* lam_col  = REAL(lambda_mat_sexp);   // D x K
    const double* u_in_col = REAL(u_init_sexp);       // K x V
    const double alpha_beta = REAL(alpha_beta_sexp)[0];
    const int max_iter = INTEGER(max_iter_sexp)[0];
    const double tol = REAL(tol_sexp)[0];
    const int n_bins = INTEGER(n_bins_sexp)[0];

    SEXP u_out_sexp = PROTECT(Rf_allocMatrix(REALSXP, K, V));
    double* u_out_col = REAL(u_out_sexp);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < K; ++k) {
        std::vector<double> S_v(V);
        std::vector<double> u_k(V);
        for (int v = 0; v < V; ++v) {
            S_v[v] = S_kv_col[k + static_cast<size_t>(v) * K];
            u_k[v] = u_in_col[k + static_cast<size_t>(v) * K];
        }

        // Check whether all lambda_{d,k} are identically zero (standard STM closed-form fast path)
        double max_abs_lam = 0.0;
        double min_lam = 1e300, max_lam = -1e300;
        for (int d = 0; d < D; ++d) {
            double l = lam_col[d + static_cast<size_t>(k) * D];
            double al = std::abs(l);
            if (al > max_abs_lam) max_abs_lam = al;
            if (l < min_lam) min_lam = l;
            if (l > max_lam) max_lam = l;
        }

        if (max_abs_lam < 1e-12) {
            double total = 0.0;
            for (int v = 0; v < V; ++v) total += S_v[v] + alpha_beta;
            const double log_total = std::log(std::max(total, 1e-300));
            for (int v = 0; v < V; ++v) {
                u_k[v] = std::log(std::max(S_v[v] + alpha_beta, 1e-300)) - log_total;
            }
        } else {
            // Build document or binned quadrature pairs (W_b, tau_b)
            std::vector<double> bin_W;
            std::vector<double> bin_tau;

            if (n_bins <= 0 || D <= n_bins || (max_lam - min_lam) < 1e-10) {
                bin_W.reserve(D);
                bin_tau.reserve(D);
                for (int d = 0; d < D; ++d) {
                    double w = n_dk_col[d + static_cast<size_t>(k) * D];
                    if (w > 1e-12) {
                        bin_W.push_back(w);
                        bin_tau.push_back(std::exp(lam_col[d + static_cast<size_t>(k) * D]));
                    }
                }
            } else {
                const int B = n_bins;
                std::vector<double> w_acc(B, 0.0);
                std::vector<double> wt_acc(B, 0.0);
                const double inv_span = static_cast<double>(B) / (max_lam - min_lam + 1e-12);
                for (int d = 0; d < D; ++d) {
                    double w = n_dk_col[d + static_cast<size_t>(k) * D];
                    if (w <= 1e-12) continue;
                    double l = lam_col[d + static_cast<size_t>(k) * D];
                    int b = static_cast<int>((l - min_lam) * inv_span);
                    if (b < 0) b = 0;
                    if (b >= B) b = B - 1;
                    w_acc[b] += w;
                    wt_acc[b] += w * std::exp(l);
                }
                for (int b = 0; b < B; ++b) {
                    if (w_acc[b] > 1e-12) {
                        bin_W.push_back(w_acc[b]);
                        bin_tau.push_back(wt_acc[b] / w_acc[b]);
                    }
                }
            }

            if (!bin_W.empty()) {
                optimize_topic_u_lbfgs(u_k, S_v, alpha_beta, bin_W, bin_tau, max_iter, tol);
            }
        }

        for (int v = 0; v < V; ++v) {
            u_out_col[k + static_cast<size_t>(v) * K] = u_k[v];
        }
    }

    UNPROTECT(1);
    return u_out_sexp;
}

extern "C" SEXP estm_compute_entropy_cpp(SEXP u_beta_sexp, SEXP lambda_mat_sexp) {
    SEXP udim = Rf_getAttrib(u_beta_sexp, R_DimSymbol);
    const int K = INTEGER(udim)[0];
    const int V = INTEGER(udim)[1];
    SEXP ldim = Rf_getAttrib(lambda_mat_sexp, R_DimSymbol);
    const int D = INTEGER(ldim)[0];

    const double* u_col = REAL(u_beta_sexp);
    const double* lam_col = REAL(lambda_mat_sexp);

    std::vector<double> u_row(static_cast<size_t>(K) * V);
    for (int v = 0; v < V; ++v) {
        for (int k = 0; k < K; ++k) {
            u_row[static_cast<size_t>(k) * V + v] = u_col[k + static_cast<size_t>(v) * K];
        }
    }

    // Find min/max lambda for accurate lookup table
    double lmin = -2.5, lmax = 2.5;
    for (int i = 0; i < D * K; ++i) {
        if (lam_col[i] < lmin) lmin = lam_col[i];
        if (lam_col[i] > lmax) lmax = lam_col[i];
    }
    lmin -= 0.05;
    lmax += 0.05;

    TopicPartitionTable ptable;
    ptable.build(u_row.data(), K, V, lmin, lmax, 241);

    SEXP H_out_sexp = PROTECT(Rf_allocMatrix(REALSXP, D, K));
    double* H_out = REAL(H_out_sexp);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < K; ++k) {
        for (int d = 0; d < D; ++d) {
            const double lam = lam_col[d + static_cast<size_t>(k) * D];
            const double tau = std::exp(lam);
            double logA, mu_u, var_u;
            ptable.eval(k, lam, logA, mu_u, var_u);
            double H = logA - tau * mu_u;
            if (H < 0.0) H = 0.0;
            H_out[d + static_cast<size_t>(k) * D] = H;
        }
    }

    UNPROTECT(1);
    return H_out_sexp;
}

extern "C" SEXP estm_eval_diagnostics_cpp(
    SEXP doc_ptr_sexp,
    SEXP doc_words_sexp,
    SEXP doc_counts_sexp,
    SEXP u_beta_sexp,
    SEXP theta_sexp,
    SEXP lambda_mat_sexp
) {
    const int* doc_ptr = INTEGER(doc_ptr_sexp);
    const int* doc_words = INTEGER(doc_words_sexp);
    const double* doc_counts = REAL(doc_counts_sexp);
    const int D = Rf_length(doc_ptr_sexp) - 1;

    SEXP udim = Rf_getAttrib(u_beta_sexp, R_DimSymbol);
    const int K = INTEGER(udim)[0];
    const int V = INTEGER(udim)[1];

    const double* u_col = REAL(u_beta_sexp);
    const double* theta_col = REAL(theta_sexp);
    const double* lam_col = REAL(lambda_mat_sexp);

    std::vector<double> u_row(static_cast<size_t>(K) * V);
    for (int v = 0; v < V; ++v) {
        for (int k = 0; k < K; ++k) {
            u_row[static_cast<size_t>(k) * V + v] = u_col[k + static_cast<size_t>(v) * K];
        }
    }

    double lmin = -2.5, lmax = 2.5;
    double max_abs_lam = 0.0;
    for (int i = 0; i < D * K; ++i) {
        double l = lam_col[i];
        if (l < lmin) lmin = l;
        if (l > lmax) lmax = l;
        if (std::abs(l) > max_abs_lam) max_abs_lam = std::abs(l);
    }
    lmin -= 0.05;
    lmax += 0.05;

    const bool has_gran = (max_abs_lam > 1e-12);
    TopicPartitionTable ptable;
    if (has_gran) {
        ptable.build(u_row.data(), K, V, lmin, lmax, 241);
    }

    double total_ll = 0.0;
    double total_dev = 0.0;
    double total_tokens = 0.0;

#ifdef _OPENMP
#pragma omp parallel for reduction(+:total_ll, total_dev, total_tokens) schedule(dynamic, 16)
#endif
    for (int d = 0; d < D; ++d) {
        const int start = doc_ptr[d];
        const int end = doc_ptr[d + 1];
        if (end <= start) continue;

        double N_d = 0.0;
        for (int idx = start; idx < end; ++idx) N_d += doc_counts[idx];
        if (N_d <= 0.0) continue;

        std::vector<double> log_th(K);
        std::vector<double> tau_d(K, 1.0);
        std::vector<double> logA_d(K, 0.0);
        for (int k = 0; k < K; ++k) {
            log_th[k] = std::log(std::max(theta_col[d + static_cast<size_t>(k) * D], 1e-300));
            if (has_gran) {
                double l = lam_col[d + static_cast<size_t>(k) * D];
                tau_d[k] = std::exp(l);
                logA_d[k] = ptable.eval_logA(k, l);
            }
        }

        double doc_ll = 0.0;
        double doc_dev = 0.0;
        std::vector<double> lp(K);
        for (int idx = start; idx < end; ++idx) {
            const int v = doc_words[idx];
            const double c = doc_counts[idx];
            if (c <= 0.0) continue;
            double max_lp = -1e300;
            for (int k = 0; k < K; ++k) {
                double val = log_th[k] + tau_d[k] * u_row[static_cast<size_t>(k) * V + v] - logA_d[k];
                lp[k] = val;
                if (val > max_lp) max_lp = val;
            }
            double s = 0.0;
            for (int k = 0; k < K; ++k) s += std::exp(lp[k] - max_lp);
            double log_q = max_lp + std::log(s);
            doc_ll += c * log_q;
            // Deviance contribution: 2 * c * log(c / (N_d * q))
            doc_dev += 2.0 * c * (std::log(c / N_d) - log_q);
        }
        total_ll += doc_ll;
        total_dev += doc_dev;
        total_tokens += N_d;
    }

    SEXP out = PROTECT(Rf_allocVector(REALSXP, 3));
    REAL(out)[0] = total_ll;
    REAL(out)[1] = total_dev;
    REAL(out)[2] = total_tokens;
    UNPROTECT(1);
    return out;
}
