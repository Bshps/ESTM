#include <algorithm>
#include <cmath>
#include <vector>

#include "estm_math.h"

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

using namespace estm;

namespace {

// Evaluate document log-posterior g(eta), gradient grad (length K-1),
// negative Hessian Hneg ((K-1) x (K-1), row-major), and optionally responsibilities phi (K x m_d)
double eval_doc_eta(
    const double* eta,
    int K,
    int m_d,
    const double* counts,
    double N_d,
    const double* log_B, // K x m_d, row-major [k * m_d + j]
    const double* mu_d,
    const double* siginv, // (K-1) x (K-1), row-major
    double rho_d,
    double* theta,
    double* grad,
    double* Hneg,
    double* phi_out, // optional (K x m_d, row-major)
    bool need_grad_hess
) {
    const int K1 = K - 1;
    eta_to_theta(eta, K, theta);

    // log_theta
    std::vector<double> log_theta(K);
    for (int k = 0; k < K; ++k) {
        log_theta[k] = std::log(std::max(theta[k], 1e-300));
    }

    std::vector<double> n_k(K, 0.0);
    if (need_grad_hess) {
        for (int i = 0; i < K1 * K1; ++i) Hneg[i] = 0.0;
    }

    double word_ll = 0.0;
    std::vector<double> lprob(K);
    std::vector<double> phi_j(K);

    for (int j = 0; j < m_d; ++j) {
        double max_lp = -1e300;
        for (int k = 0; k < K; ++k) {
            double lp = log_theta[k] + log_B[k * m_d + j];
            lprob[k] = lp;
            if (lp > max_lp) max_lp = lp;
        }
        double sum_exp = 0.0;
        for (int k = 0; k < K; ++k) {
            double e = std::exp(lprob[k] - max_lp);
            phi_j[k] = e;
            sum_exp += e;
        }
        const double cj = counts[j];
        word_ll += cj * (max_lp + std::log(sum_exp));

        if (need_grad_hess || phi_out != nullptr) {
            const double inv_s = 1.0 / sum_exp;
            for (int k = 0; k < K; ++k) {
                phi_j[k] *= inv_s;
                if (phi_out != nullptr) {
                    phi_out[k * m_d + j] = phi_j[k];
                }
                n_k[k] += cj * phi_j[k];
            }
            if (need_grad_hess) {
                for (int a = 0; a < K1; ++a) {
                    const double c_phi_a = cj * phi_j[a];
                    double* Hrow = Hneg + a * K1;
                    for (int b = a; b < K1; ++b) {
                        Hrow[b] += c_phi_a * phi_j[b];
                    }
                }
            }
        }
    }

    // Prior quadratic term: -0.5 * rho_d * (eta - mu_d)^T siginv (eta - mu_d)
    std::vector<double> diff(K1);
    std::vector<double> Pdiff(K1, 0.0);
    for (int a = 0; a < K1; ++a) diff[a] = eta[a] - mu_d[a];

    double quad = 0.0;
    for (int a = 0; a < K1; ++a) {
        double s = 0.0;
        const double* srow = siginv + a * K1;
        for (int b = 0; b < K1; ++b) {
            s += srow[b] * diff[b];
        }
        Pdiff[a] = rho_d * s;
        quad += diff[a] * Pdiff[a];
    }

    if (need_grad_hess) {
        for (int a = 0; a < K1; ++a) {
            grad[a] = n_k[a] - N_d * theta[a] - Pdiff[a];
            for (int b = a; b < K1; ++b) {
                double val = Hneg[a * K1 + b] - N_d * theta[a] * theta[b] + rho_d * siginv[a * K1 + b];
                if (a == b) {
                    val += (N_d * theta[a] - n_k[a]);
                }
                Hneg[a * K1 + b] = val;
                Hneg[b * K1 + a] = val;
            }
        }
    }

    return word_ll - 0.5 * quad;
}

// Optimize eta_d by damped Newton with Cholesky + Armijo backtracking.
// Returns final word_ll - 0.5 * rho_d * quad, and fills theta, phi, nu, half_logdet_nu.
double optimize_doc_eta(
    double* eta,
    int K,
    int m_d,
    const double* counts,
    double N_d,
    const double* log_B,
    const double* mu_d,
    const double* siginv,
    double rho_d,
    int maxit,
    double tol,
    double* theta,
    double* phi_out,
    double* nu_out,
    double& half_logdet_nu
) {
    const int K1 = K - 1;
    std::vector<double> grad(K1);
    std::vector<double> Hneg(K1 * K1);
    std::vector<double> Hwork(K1 * K1);
    std::vector<double> L(K1 * K1);
    std::vector<double> step(K1);
    std::vector<double> eta_try(K1);
    std::vector<double> theta_try(K);

    double obj = eval_doc_eta(eta, K, m_d, counts, N_d, log_B, mu_d, siginv, rho_d,
                              theta, grad.data(), Hneg.data(), nullptr, true);

    for (int it = 0; it < maxit; ++it) {
        double max_g = 0.0;
        for (int a = 0; a < K1; ++a) {
            double ag = std::abs(grad[a]);
            if (ag > max_g) max_g = ag;
        }
        if (max_g < tol) break;

        // Solve (Hneg + damp * I) * step = grad with adaptive Levenberg-Marquardt damping
        double damp = 0.0;
        bool factored = false;
        for (int attempt = 0; attempt < 12; ++attempt) {
            for (int i = 0; i < K1 * K1; ++i) Hwork[i] = Hneg[i];
            if (damp > 0.0) {
                for (int a = 0; a < K1; ++a) Hwork[a * K1 + a] += damp;
            }
            if (cholesky_decomp(Hwork.data(), K1, L.data())) {
                factored = true;
                break;
            }
            damp = (damp == 0.0) ? 1e-4 : damp * 10.0;
        }

        if (factored) {
            cholesky_solve(L.data(), K1, grad.data(), step.data());
        } else {
            // Fallback to scaled gradient ascent
            for (int a = 0; a < K1; ++a) step[a] = grad[a] / (1.0 + max_g);
        }

        // Guard directional derivative > 0
        double dir_deriv = 0.0;
        for (int a = 0; a < K1; ++a) dir_deriv += grad[a] * step[a];
        if (dir_deriv <= 0.0 || !std::isfinite(dir_deriv)) {
            for (int a = 0; a < K1; ++a) step[a] = grad[a];
            dir_deriv = 0.0;
            for (int a = 0; a < K1; ++a) dir_deriv += grad[a] * grad[a];
        }

        // Clamp max step size for stability
        double max_step = 0.0;
        for (int a = 0; a < K1; ++a) {
            double as = std::abs(step[a]);
            if (as > max_step) max_step = as;
        }
        if (max_step > 5.0) {
            const double sc = 5.0 / max_step;
            for (int a = 0; a < K1; ++a) step[a] *= sc;
            dir_deriv *= sc;
        }

        // Armijo backtracking line search
        double alpha = 1.0;
        bool accepted = false;
        double new_obj = obj;
        for (int ls = 0; ls < 15; ++ls) {
            for (int a = 0; a < K1; ++a) {
                eta_try[a] = std::max(-30.0, std::min(30.0, eta[a] + alpha * step[a]));
            }
            new_obj = eval_doc_eta(eta_try.data(), K, m_d, counts, N_d, log_B, mu_d, siginv, rho_d,
                                   theta_try.data(), nullptr, nullptr, nullptr, false);
            if (std::isfinite(new_obj) && new_obj >= obj + 1e-4 * alpha * dir_deriv) {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted) break;

        double max_diff = 0.0;
        for (int a = 0; a < K1; ++a) {
            double d = std::abs(eta_try[a] - eta[a]);
            if (d > max_diff) max_diff = d;
            eta[a] = eta_try[a];
        }
        obj = eval_doc_eta(eta, K, m_d, counts, N_d, log_B, mu_d, siginv, rho_d,
                           theta, grad.data(), Hneg.data(), nullptr, true);
        if (max_diff < tol) break;
    }

    // Final evaluation to get exact phi and Hessian at converged eta
    obj = eval_doc_eta(eta, K, m_d, counts, N_d, log_B, mu_d, siginv, rho_d,
                       theta, grad.data(), Hneg.data(), phi_out, true);

    // Invert Hneg via Cholesky (with tiny diagonal regularization only if needed)
    double damp = 0.0;
    bool ok = false;
    for (int attempt = 0; attempt < 12; ++attempt) {
        for (int i = 0; i < K1 * K1; ++i) Hwork[i] = Hneg[i];
        if (damp > 0.0) {
            for (int a = 0; a < K1; ++a) Hwork[a * K1 + a] += damp;
        }
        if (cholesky_decomp(Hwork.data(), K1, L.data())) {
            ok = true;
            break;
        }
        damp = (damp == 0.0) ? 1e-6 : damp * 10.0;
    }
    if (ok) {
        half_logdet_nu = cholesky_inverse(L.data(), K1, nu_out);
    } else {
        // Ultra-safe diagonal fallback
        half_logdet_nu = 0.0;
        for (int i = 0; i < K1 * K1; ++i) nu_out[i] = 0.0;
        for (int a = 0; a < K1; ++a) {
            double h_aa = std::max(Hneg[a * K1 + a], 1e-3);
            nu_out[a * K1 + a] = 1.0 / h_aa;
            half_logdet_nu -= 0.5 * std::log(h_aa);
        }
    }
    return obj;
}

// Optimize 1D lambda_{d,k} via damped Newton + backtracking line search
void optimize_lambda_1d(
    int k,
    double n_dk,
    double U_dk, // sum_j c_j phi_{k,j} u_{k, v_j}
    double m_dk,
    double var_k,
    const TopicPartitionTable& table,
    double lam_min,
    double lam_max,
    double& lam,
    double& post_var
) {
    const double inv_var = 1.0 / std::max(var_k, 1e-6);
    if (n_dk < 1e-10) {
        lam = std::max(lam_min, std::min(lam_max, m_dk));
        post_var = var_k;
        return;
    }

    lam = std::max(lam_min, std::min(lam_max, lam));

    auto eval_f = [&](double l, double& g, double& neg_h, double& h_gn) -> double {
        double logA, mu_u, var_u;
        table.eval(k, l, logA, mu_u, var_u);
        const double tau = std::exp(l);
        const double diff = l - m_dk;
        const double f = tau * U_dk - n_dk * logA - 0.5 * diff * diff * inv_var;
        g = tau * (U_dk - n_dk * mu_u) - diff * inv_var;
        h_gn = n_dk * tau * tau * var_u + inv_var;
        neg_h = h_gn - tau * (U_dk - n_dk * mu_u);
        return f;
    };

    double g = 0.0, neg_h = 0.0, h_gn = 0.0;
    double f_cur = eval_f(lam, g, neg_h, h_gn);

    for (int it = 0; it < 20; ++it) {
        if (std::abs(g) < 1e-8) break;
        const double curv = std::max(neg_h, h_gn);
        double delta = g / curv;
        if (delta > 1.0) delta = 1.0;
        if (delta < -1.0) delta = -1.0;

        double alpha = 1.0;
        bool accepted = false;
        double lam_new = lam;
        double f_new = f_cur;
        for (int ls = 0; ls < 12; ++ls) {
            lam_new = std::max(lam_min, std::min(lam_max, lam + alpha * delta));
            double g_t, nh_t, hgn_t;
            f_new = eval_f(lam_new, g_t, nh_t, hgn_t);
            if (std::isfinite(f_new) && f_new >= f_cur - 1e-12) {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted || std::abs(lam_new - lam) < 1e-8) break;
        lam = lam_new;
        f_cur = eval_f(lam, g, neg_h, h_gn);
    }

    eval_f(lam, g, neg_h, h_gn);
    const double final_curv = std::max(neg_h, h_gn);
    post_var = 1.0 / std::max(final_curv, inv_var);
}

// Optimize exact Gaussian variational objective for omega_d:
//   F(omega, v) = -(K-1)*omega - 0.5*exp(-2*omega + 2*v)*q_d
//                 - ((omega - m)^2 + v)/(2*var_om) + 0.5*log(v)
// Jointly strictly concave in (omega, v > 0)!
void optimize_omega_1d(
    int K1,
    double q_d,
    double m_om,
    double var_om,
    double om_min,
    double om_max,
    double& om,
    double& v_om
) {
    const double inv_var = 1.0 / std::max(var_om, 1e-6);
    om = std::max(om_min, std::min(om_max, om));
    v_om = std::max(1e-5, std::min(var_om, v_om));

    for (int outer = 0; outer < 6; ++outer) {
        // 1) Newton for omega given v_om
        for (int it = 0; it < 10; ++it) {
            double e2 = std::exp(std::min(-2.0 * om + 2.0 * v_om, 10.0));
            double g = -static_cast<double>(K1) + e2 * q_d - (om - m_om) * inv_var;
            double neg_h = 2.0 * e2 * q_d + inv_var;
            double step = g / neg_h;
            if (step > 0.75) step = 0.75;
            if (step < -0.75) step = -0.75;
            double om_new = std::max(om_min, std::min(om_max, om + step));
            double diff = std::abs(om_new - om);
            om = om_new;
            if (diff < 1e-8) break;
        }
        // 2) Exact 1D Newton in log(v) for v given omega
        //    dF/dv = -e^{-2*om + 2*v}*q_d - 0.5*inv_var + 0.5/v = 0
        double log_v = std::log(std::max(v_om, 1e-8));
        for (int it = 0; it < 10; ++it) {
            double v = std::exp(log_v);
            double e2 = std::exp(std::min(-2.0 * om + 2.0 * v, 10.0));
            // dF/d(log v) = v * dF/dv = -v*e2*q_d - 0.5*v*inv_var + 0.5
            double g = -v * e2 * q_d - 0.5 * v * inv_var + 0.5;
            // d^2F/d(log v)^2 = -v*(1 + 2*v)*e2*q_d - 0.5*v*inv_var < 0
            double neg_h = v * (1.0 + 2.0 * v) * e2 * q_d + 0.5 * v * inv_var;
            double step = g / std::max(neg_h, 1e-12);
            if (step > 1.0) step = 1.0;
            if (step < -1.0) step = -1.0;
            log_v += step;
            log_v = std::max(-14.0, std::min(std::log(var_om + 1e-8), log_v));
            if (std::abs(step) < 1e-8) break;
        }
        v_om = std::exp(log_v);
    }
}

} // anonymous namespace

extern "C" SEXP estm_estep_cpp(
    SEXP doc_ptr_sexp,
    SEXP doc_words_sexp,
    SEXP doc_counts_sexp,
    SEXP u_beta_sexp,
    SEXP mu_eta_sexp,
    SEXP siginv_sexp,
    SEXP logdet_sigma_sexp,
    SEXP eta_init_sexp,
    SEXP lambda_init_sexp,
    SEXP m_lambda_sexp,
    SEXP var_lambda_sexp,
    SEXP omega_init_sexp,
    SEXP m_omega_sexp,
    SEXP var_omega_sexp,
    SEXP control_sexp
) {
    const int* doc_ptr = INTEGER(doc_ptr_sexp);
    const int* doc_words = INTEGER(doc_words_sexp);
    const double* doc_counts = REAL(doc_counts_sexp);
    const int D = Rf_length(doc_ptr_sexp) - 1;

    SEXP u_dim = Rf_getAttrib(u_beta_sexp, R_DimSymbol);
    const int K = INTEGER(u_dim)[0];
    const int V = INTEGER(u_dim)[1];
    const int K1 = K - 1;

    const double* u_beta_col = REAL(u_beta_sexp);
    const double* mu_eta_col = REAL(mu_eta_sexp);       // D x K1
    const double* siginv_col = REAL(siginv_sexp);       // K1 x K1
    const double logdet_sigma = REAL(logdet_sigma_sexp)[0];
    const double* eta_init_col = REAL(eta_init_sexp);   // D x K1
    const double* lam_init_col = REAL(lambda_init_sexp);// D x K
    const double* m_lam_col = REAL(m_lambda_sexp);      // D x K
    const double* var_lam = REAL(var_lambda_sexp);      // length K
    const double* om_init = REAL(omega_init_sexp);      // length D
    const double* m_om = REAL(m_omega_sexp);            // length D
    const double var_om = REAL(var_omega_sexp)[0];
    const double* ctrl = REAL(control_sexp);

    const int gran_mode    = static_cast<int>(ctrl[0]); // 0=none, 1=latent
    const int disp_mode    = static_cast<int>(ctrl[1]); // 0=none, 1=latent, 2=covariate
    const int inner_passes = std::max(1, static_cast<int>(ctrl[2]));
    const int eta_maxit    = std::max(5, static_cast<int>(ctrl[3]));
    const double eta_tol   = ctrl[4];
    const double lam_min   = ctrl[5];
    const double lam_max   = ctrl[6];
    const double om_min    = ctrl[7];
    const double om_max    = ctrl[8];
    const int store_nu     = static_cast<int>(ctrl[9]);

    // Convert u_beta (K x V col-major) -> row-major u_row[k * V + v]
    std::vector<double> u_row(static_cast<size_t>(K) * V);
    for (int v = 0; v < V; ++v) {
        for (int k = 0; k < K; ++k) {
            u_row[static_cast<size_t>(k) * V + v] = u_beta_col[k + static_cast<size_t>(v) * K];
        }
    }

    // Row-major siginv
    std::vector<double> siginv_row(static_cast<size_t>(K1) * K1);
    for (int b = 0; b < K1; ++b) {
        for (int a = 0; a < K1; ++a) {
            siginv_row[a * K1 + b] = siginv_col[a + b * K1];
        }
    }

    // Build 1D partition function lookup table if granularity is enabled
    TopicPartitionTable ptable;
    if (gran_mode == 1) {
        ptable.build(u_row.data(), K, V, lam_min, lam_max, 241);
    }

    // Allocate all R return objects BEFORE OpenMP parallel loop
    SEXP eta_out_sexp       = PROTECT(Rf_allocMatrix(REALSXP, D, K1));
    SEXP theta_out_sexp     = PROTECT(Rf_allocMatrix(REALSXP, D, K));
    SEXP nu_sum_sexp        = PROTECT(Rf_allocMatrix(REALSXP, K1, K1));
    SEXP lam_out_sexp       = PROTECT(Rf_allocMatrix(REALSXP, D, K));
    SEXP lam_var_out_sexp   = PROTECT(Rf_allocMatrix(REALSXP, D, K));
    SEXP om_out_sexp        = PROTECT(Rf_allocVector(REALSXP, D));
    SEXP om_var_out_sexp    = PROTECT(Rf_allocVector(REALSXP, D));
    SEXP rho_out_sexp       = PROTECT(Rf_allocVector(REALSXP, D));
    SEXP qd_out_sexp        = PROTECT(Rf_allocVector(REALSXP, D));
    SEXP S_kv_sexp          = PROTECT(Rf_allocMatrix(REALSXP, K, V));
    SEXP C_kv_sexp          = PROTECT(Rf_allocMatrix(REALSXP, K, V));
    SEXP n_dk_sexp          = PROTECT(Rf_allocMatrix(REALSXP, D, K));
    SEXP elbo_sexp          = PROTECT(Rf_allocVector(REALSXP, D));
    SEXP eta_nu_sexp;
    if (store_nu == 1) {
        SEXP dims = PROTECT(Rf_allocVector(INTSXP, 3));
        INTEGER(dims)[0] = K1;
        INTEGER(dims)[1] = K1;
        INTEGER(dims)[2] = D;
        eta_nu_sexp = PROTECT(Rf_allocArray(REALSXP, dims));
    } else {
        eta_nu_sexp = PROTECT(Rf_allocMatrix(REALSXP, D, K1));
    }

    double* eta_out     = REAL(eta_out_sexp);
    double* theta_out   = REAL(theta_out_sexp);
    double* nu_sum_out  = REAL(nu_sum_sexp);
    double* lam_out     = REAL(lam_out_sexp);
    double* lam_var_out = REAL(lam_var_out_sexp);
    double* om_out      = REAL(om_out_sexp);
    double* om_var_out  = REAL(om_var_out_sexp);
    double* rho_out     = REAL(rho_out_sexp);
    double* qd_out      = REAL(qd_out_sexp);
    double* S_kv_out    = REAL(S_kv_sexp);
    double* C_kv_out    = REAL(C_kv_sexp);
    double* n_dk_out    = REAL(n_dk_sexp);
    double* elbo_out    = REAL(elbo_sexp);
    double* eta_nu_out  = REAL(eta_nu_sexp);

    std::fill(nu_sum_out, nu_sum_out + static_cast<size_t>(K1) * K1, 0.0);
    std::fill(S_kv_out, S_kv_out + static_cast<size_t>(K) * V, 0.0);
    std::fill(C_kv_out, C_kv_out + static_cast<size_t>(K) * V, 0.0);

#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        std::vector<double> S_local(static_cast<size_t>(K) * V, 0.0);
        std::vector<double> C_local(static_cast<size_t>(K) * V, 0.0);
        std::vector<double> nu_local(static_cast<size_t>(K1) * K1, 0.0);

        std::vector<double> eta_d(K1);
        std::vector<double> mu_d(K1);
        std::vector<double> theta_d(K);
        std::vector<double> nu_d(K1 * K1);
        std::vector<double> lam_d(K);
        std::vector<double> lam_v_d(K);
        std::vector<double> log_B;
        std::vector<double> phi_d;
        std::vector<double> n_k(K);
        std::vector<double> U_k(K);
        std::vector<double> diff(K1);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (int d = 0; d < D; ++d) {
            const int start = doc_ptr[d];
            const int end = doc_ptr[d + 1];
            const int m_d = end - start;
            const int* words = doc_words + start;
            const double* counts = doc_counts + start;

            double N_d = 0.0;
            for (int j = 0; j < m_d; ++j) N_d += counts[j];

            for (int a = 0; a < K1; ++a) {
                eta_d[a] = eta_init_col[d + static_cast<size_t>(a) * D];
                mu_d[a]  = mu_eta_col[d + static_cast<size_t>(a) * D];
            }
            for (int k = 0; k < K; ++k) {
                lam_d[k] = (gran_mode == 1) ? lam_init_col[d + static_cast<size_t>(k) * D] : 0.0;
                lam_v_d[k] = (gran_mode == 1) ? var_lam[k] : 0.0;
            }
            double om_d = 0.0;
            double om_v_d = 0.0;
            if (disp_mode == 1) {
                om_d = om_init[d];
                om_v_d = std::min(var_om, 0.25);
            } else if (disp_mode == 2) {
                om_d = m_om[d];
                om_v_d = 0.0;
            }
            double rho_d = (disp_mode == 0) ? 1.0 : std::exp(std::min(-2.0 * om_d + 2.0 * om_v_d, 4.0));

            log_B.resize(static_cast<size_t>(K) * std::max(1, m_d));
            phi_d.resize(static_cast<size_t>(K) * std::max(1, m_d));

            double half_logdet_nu = 0.0;
            double obj_eta = 0.0;
            double q_d = 0.0;

            const int n_passes = (gran_mode == 0 && disp_mode != 1) ? 1 : inner_passes;

            for (int pass = 0; pass < n_passes; ++pass) {
                // Build document-specific log_B_{k, j} = tau_{d,k} * u_{k, v_j} - logA_k(tau_{d,k})
                for (int k = 0; k < K; ++k) {
                    const double* uk = u_row.data() + static_cast<size_t>(k) * V;
                    if (gran_mode == 1) {
                        const double tau = std::exp(lam_d[k]);
                        const double logA = ptable.eval_logA(k, lam_d[k]);
                        for (int j = 0; j < m_d; ++j) {
                            log_B[static_cast<size_t>(k) * m_d + j] = tau * uk[words[j]] - logA;
                        }
                    } else {
                        for (int j = 0; j < m_d; ++j) {
                            log_B[static_cast<size_t>(k) * m_d + j] = uk[words[j]];
                        }
                    }
                }

                // 1) Update eta_d, theta_d, phi_d, nu_d
                if (m_d > 0) {
                    obj_eta = optimize_doc_eta(
                        eta_d.data(), K, m_d, counts, N_d, log_B.data(),
                        mu_d.data(), siginv_row.data(), rho_d,
                        eta_maxit, eta_tol,
                        theta_d.data(), phi_d.data(), nu_d.data(), half_logdet_nu
                    );
                } else {
                    for (int a = 0; a < K1; ++a) eta_d[a] = mu_d[a];
                    eta_to_theta(eta_d.data(), K, theta_d.data());
                    obj_eta = 0.0;
                    // nu_d = (rho_d * siginv)^{-1}
                    std::vector<double> Pmat(K1 * K1), Lmat(K1 * K1);
                    for (int i = 0; i < K1 * K1; ++i) Pmat[i] = rho_d * siginv_row[i];
                    if (cholesky_decomp(Pmat.data(), K1, Lmat.data())) {
                        half_logdet_nu = cholesky_inverse(Lmat.data(), K1, nu_d.data());
                    } else {
                        half_logdet_nu = 0.0;
                        std::fill(nu_d.begin(), nu_d.end(), 0.0);
                        for (int a = 0; a < K1; ++a) nu_d[a * K1 + a] = 1.0;
                    }
                }

                // Compute q_d = (eta - mu)^T siginv (eta - mu) + tr(siginv * nu)
                for (int a = 0; a < K1; ++a) diff[a] = eta_d[a] - mu_d[a];
                double quad_no_rho = 0.0;
                double tr_term = 0.0;
                for (int a = 0; a < K1; ++a) {
                    const double* srow = siginv_row.data() + a * K1;
                    double s = 0.0;
                    for (int b = 0; b < K1; ++b) {
                        s += srow[b] * diff[b];
                        tr_term += srow[b] * nu_d[b * K1 + a];
                    }
                    quad_no_rho += diff[a] * s;
                }
                q_d = std::max(quad_no_rho + tr_term, 1e-8);

                // Compute n_k and U_k
                for (int k = 0; k < K; ++k) {
                    double nk = 0.0;
                    double Uk = 0.0;
                    const double* uk = u_row.data() + static_cast<size_t>(k) * V;
                    const double* phik = phi_d.data() + static_cast<size_t>(k) * m_d;
                    for (int j = 0; j < m_d; ++j) {
                        const double w = counts[j] * phik[j];
                        nk += w;
                        Uk += w * uk[words[j]];
                    }
                    n_k[k] = nk;
                    U_k[k] = Uk;
                }

                // 2) Update lambda_{d,k}
                if (gran_mode == 1) {
                    for (int k = 0; k < K; ++k) {
                        const double m_dk = m_lam_col[d + static_cast<size_t>(k) * D];
                        optimize_lambda_1d(k, n_k[k], U_k[k], m_dk, var_lam[k],
                                           ptable, lam_min, lam_max, lam_d[k], lam_v_d[k]);
                    }
                }

                // 3) Update omega_d
                if (disp_mode == 1) {
                    optimize_omega_1d(K1, q_d, m_om[d], var_om, om_min, om_max, om_d, om_v_d);
                    rho_d = std::exp(std::min(-2.0 * om_d + 2.0 * om_v_d, 4.0));
                }
            }

            // Recompute final word_ll at updated (eta_d, lam_d, om_d) for exact ELBO
            if ((gran_mode == 1 || disp_mode == 1) && m_d > 0) {
                if (gran_mode == 1) {
                    for (int k = 0; k < K; ++k) {
                        const double* uk = u_row.data() + static_cast<size_t>(k) * V;
                        const double tau = std::exp(lam_d[k]);
                        const double logA = ptable.eval_logA(k, lam_d[k]);
                        for (int j = 0; j < m_d; ++j) {
                            log_B[static_cast<size_t>(k) * m_d + j] = tau * uk[words[j]] - logA;
                        }
                    }
                }
                obj_eta = eval_doc_eta(eta_d.data(), K, m_d, counts, N_d, log_B.data(),
                                       mu_d.data(), siginv_row.data(), rho_d,
                                       theta_d.data(), nullptr, nullptr, phi_d.data(), false);
                for (int k = 0; k < K; ++k) {
                    double nk = 0.0;
                    const double* phik = phi_d.data() + static_cast<size_t>(k) * m_d;
                    for (int j = 0; j < m_d; ++j) nk += counts[j] * phik[j];
                    n_k[k] = nk;
                }
            }

            // Assemble per-document ELBO
            double elbo_d = obj_eta - 0.5 * logdet_sigma + half_logdet_nu - static_cast<double>(K1) * om_d;
            if (gran_mode == 1) {
                for (int k = 0; k < K; ++k) {
                    const double m_dk = m_lam_col[d + static_cast<size_t>(k) * D];
                    const double dl = lam_d[k] - m_dk;
                    const double vk = std::max(var_lam[k], 1e-8);
                    const double pvk = std::max(lam_v_d[k], 1e-12);
                    elbo_d -= 0.5 * ((dl * dl) / vk + std::log(vk / pvk));
                }
            }
            if (disp_mode == 1) {
                const double dom = om_d - m_om[d];
                const double vo = std::max(var_om, 1e-8);
                const double pvo = std::max(om_v_d, 1e-12);
                elbo_d -= 0.5 * ((dom * dom + pvo) / vo + std::log(vo / pvo) - 1.0);
            }

            // Write per-doc outputs
            for (int a = 0; a < K1; ++a) {
                eta_out[d + static_cast<size_t>(a) * D] = eta_d[a];
            }
            for (int k = 0; k < K; ++k) {
                theta_out[d + static_cast<size_t>(k) * D] = theta_d[k];
                lam_out[d + static_cast<size_t>(k) * D] = lam_d[k];
                lam_var_out[d + static_cast<size_t>(k) * D] = lam_v_d[k];
                n_dk_out[d + static_cast<size_t>(k) * D] = n_k[k];
            }
            om_out[d] = om_d;
            om_var_out[d] = om_v_d;
            rho_out[d] = rho_d;
            qd_out[d] = q_d;
            elbo_out[d] = elbo_d;

            if (store_nu == 1) {
                double* dst = eta_nu_out + static_cast<size_t>(d) * K1 * K1;
                for (int b = 0; b < K1; ++b) {
                    for (int a = 0; a < K1; ++a) {
                        dst[a + b * K1] = nu_d[a * K1 + b];
                    }
                }
            } else {
                for (int a = 0; a < K1; ++a) {
                    eta_nu_out[d + static_cast<size_t>(a) * D] = nu_d[a * K1 + a];
                }
            }

            // Accumulate thread-local sufficient statistics
            for (int a = 0; a < K1; ++a) {
                for (int b = 0; b < K1; ++b) {
                    nu_local[a * K1 + b] += rho_d * nu_d[a * K1 + b];
                }
            }
            for (int k = 0; k < K; ++k) {
                const double tau = (gran_mode == 1) ? std::exp(lam_d[k]) : 1.0;
                const double* phik = phi_d.data() + static_cast<size_t>(k) * m_d;
                double* Srow = S_local.data() + static_cast<size_t>(k) * V;
                double* Crow = C_local.data() + static_cast<size_t>(k) * V;
                for (int j = 0; j < m_d; ++j) {
                    const int v = words[j];
                    const double c_phi = counts[j] * phik[j];
                    Crow[v] += c_phi;
                    Srow[v] += tau * c_phi;
                }
            }
        }

#ifdef _OPENMP
#pragma omp critical
#endif
        {
            for (int b = 0; b < K1; ++b) {
                for (int a = 0; a < K1; ++a) {
                    nu_sum_out[a + b * K1] += nu_local[a * K1 + b];
                }
            }
            for (int v = 0; v < V; ++v) {
                for (int k = 0; k < K; ++k) {
                    S_kv_out[k + static_cast<size_t>(v) * K] += S_local[static_cast<size_t>(k) * V + v];
                    C_kv_out[k + static_cast<size_t>(v) * K] += C_local[static_cast<size_t>(k) * V + v];
                }
            }
        }
    } // end omp parallel

    // Pack result list
    const int n_out = 14;
    SEXP res = PROTECT(Rf_allocVector(VECSXP, n_out));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, n_out));

    SET_VECTOR_ELT(res, 0,  eta_out_sexp);     SET_STRING_ELT(names, 0,  Rf_mkChar("eta"));
    SET_VECTOR_ELT(res, 1,  theta_out_sexp);   SET_STRING_ELT(names, 1,  Rf_mkChar("theta"));
    SET_VECTOR_ELT(res, 2,  nu_sum_sexp);      SET_STRING_ELT(names, 2,  Rf_mkChar("nu_sum"));
    SET_VECTOR_ELT(res, 3,  lam_out_sexp);     SET_STRING_ELT(names, 3,  Rf_mkChar("lambda"));
    SET_VECTOR_ELT(res, 4,  lam_var_out_sexp); SET_STRING_ELT(names, 4,  Rf_mkChar("lambda_var"));
    SET_VECTOR_ELT(res, 5,  om_out_sexp);      SET_STRING_ELT(names, 5,  Rf_mkChar("omega"));
    SET_VECTOR_ELT(res, 6,  om_var_out_sexp);  SET_STRING_ELT(names, 6,  Rf_mkChar("omega_var"));
    SET_VECTOR_ELT(res, 7,  rho_out_sexp);     SET_STRING_ELT(names, 7,  Rf_mkChar("rho"));
    SET_VECTOR_ELT(res, 8,  qd_out_sexp);      SET_STRING_ELT(names, 8,  Rf_mkChar("q_d"));
    SET_VECTOR_ELT(res, 9,  S_kv_sexp);        SET_STRING_ELT(names, 9,  Rf_mkChar("S_kv"));
    SET_VECTOR_ELT(res, 10, C_kv_sexp);        SET_STRING_ELT(names, 10, Rf_mkChar("C_kv"));
    SET_VECTOR_ELT(res, 11, n_dk_sexp);        SET_STRING_ELT(names, 11, Rf_mkChar("n_dk"));
    SET_VECTOR_ELT(res, 12, elbo_sexp);        SET_STRING_ELT(names, 12, Rf_mkChar("elbo"));
    SET_VECTOR_ELT(res, 13, eta_nu_sexp);      SET_STRING_ELT(names, 13, Rf_mkChar(store_nu == 1 ? "eta_nu" : "eta_var"));

    Rf_setAttrib(res, R_NamesSymbol, names);
    UNPROTECT(store_nu == 1 ? 17 : 16);
    return res;
}
