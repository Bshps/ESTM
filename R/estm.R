#' Entropy Structural Topic Model (ESTM)
#'
#' Fits the Entropy Structural Topic Model via Laplace-variational
#' Expectation-Maximization. Alongside standard topic prevalence (\code{theta}),
#' ESTM jointly models two orthogonal information-entropy layers:
#' \enumerate{
#'   \item \strong{Layer 1 -- Within-topic word granularity} (\eqn{\lambda_{d,k}}):
#'     document-topic inverse-temperature scaling
#'     \eqn{\beta_{d,k,v} \propto \beta_{k,v}^{\exp(\lambda_{d,k})}}, capturing
#'     whether document \eqn{d} discusses topic \eqn{k} with focused/specialized
#'     vocabulary (low entropy, \eqn{\lambda_{d,k} > 0}) or broad/general
#'     vocabulary (high entropy, \eqn{\lambda_{d,k} < 0}).
#'   \item \strong{Layer 2 -- Between-topic document dispersion} (\eqn{\omega_d}):
#'     heteroscedastic scaling of the logistic-normal topic prior
#'     \eqn{\eta_d \sim \mathcal{N}(X_d \Gamma, e^{2\omega_d}\Sigma)}, capturing
#'     whether document \eqn{d} concentrates strongly on few topics or diffuses
#'     across many topics.
#' }
#'
#' Both layers operate in purely unsupervised variational inference mode when
#' their covariate formulas are \code{NULL}, and seamlessly support structural
#' covariate regression when formulas are supplied. Setting both
#' \code{granularity_mode = "none"} and \code{dispersion_mode = "none"} strictly
#' recovers a standard logistic-normal structural topic model.
#'
#' @param documents Document-term representation: \code{Matrix::dgCMatrix},
#'   \code{quanteda::dfm}, dense matrix, \code{slam::simple_triplet_matrix},
#'   \code{stm}-style list, or \code{estm_corpus}.
#' @param K Integer number of topics (\code{K >= 2}).
#' @param prevalence Optional one-sided formula or numeric matrix of document
#'   covariates predicting topic proportions (\code{theta}).
#' @param granularity Optional one-sided formula or numeric matrix of document
#'   covariates predicting within-topic word granularity (\code{lambda}). When
#'   \code{NULL} and \code{granularity_mode = "latent"}, granularity is inferred
#'   purely from document text via variational inference.
#' @param dispersion Optional one-sided formula or numeric matrix of document
#'   covariates predicting between-topic dispersion (\code{omega}).
#' @param data Optional \code{data.frame} containing covariates referenced in
#'   formulas.
#' @param vocab Optional character vector of vocabulary terms (used if
#'   \code{documents} lacks column names).
#' @param granularity_mode Either \code{"latent"} (default, enables Layer 1 VI)
#'   or \code{"none"} (disables Layer 1, fixing \eqn{\lambda_{d,k} \equiv 0}).
#' @param dispersion_mode One of \code{"latent"} (default, enables Layer 2 VI),
#'   \code{"covariate"} (deterministic heteroscedasticity from \code{dispersion}
#'   covariates), or \code{"none"} (homoscedastic \eqn{\Sigma}).
#' @param init Initialization strategy for the base topic-word profiles:
#'   \code{"spectral"} (default; spectral anchor-word decomposition for
#'   reproducible mode selection), \code{"kmeans"} (spherical k-means++
#'   clustering), \code{"random"} (random Dirichlet perturbation around corpus
#'   frequencies), or \code{"custom"} (user-supplied \code{K x V} matrix via
#'   \code{control = list(custom_beta = ...)}). Because variational EM optimizes
#'   a non-convex objective, comparing \code{"spectral"} against multi-seed
#'   \code{"kmeans"} or \code{"random"} runs is recommended for sensitivity
#'   checks.
#' @param max_em_its Maximum number of EM iterations (default 200).
#' @param em_tol Relative ELBO convergence tolerance (default \code{1e-5}).
#' @param seed Optional integer random seed for reproducibility.
#' @param verbose Logical; print EM progress (default \code{TRUE}).
#' @param report_every Print progress every \code{report_every} iterations (default 5).
#' @param control Named list of advanced optimization and prior controls.
#'
#' @return An object of class \code{"estm"}.
#' @export
estm <- function(documents,
                 K,
                 prevalence = NULL,
                 granularity = NULL,
                 dispersion = NULL,
                 data = NULL,
                 vocab = NULL,
                 granularity_mode = c("latent", "none"),
                 dispersion_mode = c("latent", "covariate", "none"),
                 init = c("spectral", "kmeans", "random", "custom"),
                 max_em_its = 200L,
                 em_tol = 1e-5,
                 seed = NULL,
                 verbose = TRUE,
                 report_every = 5L,
                 control = list()) {

  granularity_mode <- match.arg(granularity_mode)
  dispersion_mode <- match.arg(dispersion_mode)
  init <- match.arg(init)

  if (missing(K) || !is.numeric(K) || length(K) != 1L || K < 2 || K != floor(K)) {
    stop("K must be a single integer >= 2.")
  }
  K <- as.integer(K)

  if (!is.numeric(max_em_its) || length(max_em_its) != 1L || max_em_its < 1) {
    stop("max_em_its must be a positive integer.")
  }
  max_em_its <- as.integer(max_em_its)

  corpus <- as_estm_corpus(documents, vocab = vocab)
  if (corpus$D < 2L) stop("Corpus must contain at least 2 documents.")
  if (corpus$V < K) stop("Vocabulary size (", corpus$V, ") must be at least K (", K, ").")

  # Default control settings
  ctrl <- list(
    alpha_beta = 0.01,
    sigma_prior = 0.05,
    prevalence_ridge = 1e-4,
    granularity_ridge = 1e-2,
    dispersion_ridge = 1e-2,
    init_var_lambda = 0.25,
    init_var_omega = 0.20,
    var_floor = 0.02,
    var_ceil = 2.0,
    lambda_bounds = c(-2.5, 2.5),
    omega_bounds = c(-2.0, 2.0),
    warmup_its = 2L,
    min_em_its = 6L,
    estep_inner_passes = 2L,
    eta_maxit = 40L,
    eta_tol = 1e-7,
    beta_maxit = 25L,
    beta_tol = 1e-6,
    beta_n_bins = 32L,
    spectral_max_vocab = 2500L,
    store_nu = NULL,
    custom_beta = NULL,
    seed = seed
  )
  if (length(control) > 0L) {
    unknown <- setdiff(names(control), names(ctrl))
    if (length(unknown) > 0L) {
      stop("Unknown control argument(s): ", paste(unknown, collapse = ", "))
    }
    for (nm in names(control)) ctrl[[nm]] <- control[[nm]]
  }

  if (dispersion_mode == "covariate" && is.null(dispersion)) {
    warning("dispersion_mode = 'covariate' with dispersion = NULL; falling back to dispersion_mode = 'none'.")
    dispersion_mode <- "none"
  }

  X_info <- .build_design(prevalence, data, corpus$D, include_intercept = TRUE, center_cols = FALSE, label = "prevalence")
  Z_info <- .build_design(granularity, data, corpus$D, include_intercept = FALSE, center_cols = TRUE, label = "granularity")
  W_info <- .build_design(dispersion, data, corpus$D, include_intercept = FALSE, center_cols = TRUE, label = "dispersion")

  fit <- .estm_fit(
    corpus = corpus,
    K = K,
    X_info = X_info,
    Z_info = Z_info,
    W_info = W_info,
    granularity_mode = granularity_mode,
    dispersion_mode = dispersion_mode,
    init = init,
    max_em_its = max_em_its,
    em_tol = em_tol,
    verbose = verbose,
    report_every = as.integer(report_every),
    control = ctrl
  )
  fit$call <- match.call()
  fit
}
