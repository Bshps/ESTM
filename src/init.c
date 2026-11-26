#define R_NO_REMAP
#include <stdlib.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP estm_estep_cpp(
    SEXP doc_ptr,
    SEXP doc_words,
    SEXP doc_counts,
    SEXP u_beta,
    SEXP mu_eta,
    SEXP siginv,
    SEXP logdet_sigma,
    SEXP eta_init,
    SEXP lambda_init,
    SEXP m_lambda,
    SEXP var_lambda,
    SEXP omega_init,
    SEXP m_omega,
    SEXP var_omega,
    SEXP control_vec
);

extern SEXP estm_mstep_beta_cpp(
    SEXP S_kv,
    SEXP n_dk,
    SEXP lambda_mat,
    SEXP u_init,
    SEXP alpha_beta,
    SEXP max_iter,
    SEXP tol,
    SEXP n_bins
);

extern SEXP estm_compute_entropy_cpp(
    SEXP u_beta,
    SEXP lambda_mat
);

extern SEXP estm_eval_diagnostics_cpp(
    SEXP doc_ptr,
    SEXP doc_words,
    SEXP doc_counts,
    SEXP u_beta,
    SEXP theta,
    SEXP lambda_mat
);

static const R_CallMethodDef CallEntries[] = {
    {"estm_estep_cpp",            (DL_FUNC) &estm_estep_cpp,            15},
    {"estm_mstep_beta_cpp",       (DL_FUNC) &estm_mstep_beta_cpp,        8},
    {"estm_compute_entropy_cpp",  (DL_FUNC) &estm_compute_entropy_cpp,   2},
    {"estm_eval_diagnostics_cpp", (DL_FUNC) &estm_eval_diagnostics_cpp,  6},
    {NULL, NULL, 0}
};

void R_init_ESTM(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
