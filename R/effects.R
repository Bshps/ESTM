#' Internal helper: draw a single posterior sample of theta (D x K) from q(eta)
#' @keywords internal
.sample_theta_once <- function(object) {
  D <- object$D
  K <- object$K
  K1 <- K - 1L
  eta_draw <- matrix(0.0, nrow = D, ncol = K1)

  if (!is.null(object$eta_nu)) {
    for (d in seq_len(D)) {
      nu_d <- object$eta_nu[, , d, drop = TRUE]
      if (!is.matrix(nu_d)) nu_d <- matrix(nu_d, nrow = K1, ncol = K1)
      ch <- try(chol(0.5 * (nu_d + t(nu_d))), silent = TRUE)
      if (inherits(ch, "try-error")) {
        eta_draw[d, ] <- object$eta[d, ] + stats::rnorm(K1) * sqrt(pmax(diag(nu_d), 1e-8))
      } else {
        eta_draw[d, ] <- object$eta[d, ] + as.numeric(stats::rnorm(K1) %*% ch)
      }
    }
  } else {
    sd_mat <- sqrt(pmax(object$eta_var, 1e-8))
    eta_draw <- object$eta + matrix(stats::rnorm(D * K1), nrow = D, ncol = K1) * sd_mat
  }

  eta_full <- cbind(eta_draw, 0.0)
  rmax <- apply(eta_full, 1L, max)
  ex <- exp(eta_full - rmax)
  ex / rowSums(ex)
}

#' Inverse link helper for supported GLM/GAM families
#' @keywords internal
.inv_link <- function(eta, family = "gaussian") {
  switch(
    family,
    gaussian = eta,
    quasibinomial = stats::plogis(eta),
    gamma = exp(pmin(eta, 50.0)),
    stop("Unsupported family: ", family)
  )
}

#' Resolve cluster vector from column name or direct vector
#' @keywords internal
.resolve_cluster <- function(cluster, metadata, D) {
  if (is.null(cluster)) return(NULL)
  if (is.character(cluster) && length(cluster) == 1L && cluster %in% names(metadata)) {
    cl <- metadata[[cluster]]
  } else if (length(cluster) == D) {
    cl <- cluster
  } else {
    stop("cluster must be a column name in metadata or a vector of length ", D, ".")
  }
  if (any(is.na(cl))) stop("Missing values found in cluster identifier.")
  if (length(unique(cl)) < 2L) stop("cluster must contain at least 2 distinct groups.")
  as.character(cl)
}

#' Compute sandwich covariance (HC1 or CR1) from bread matrix B and score matrix U
#' @keywords internal
.sandwich_vcov <- function(B, U, vcov_type, cluster_vec = NULL) {
  n <- nrow(U)
  p <- ncol(U)
  df <- max(n - p, 1L)
  if (vcov_type == "HC1") {
    meat <- crossprod(U)
    V <- (n / df) * (B %*% meat %*% B)
  } else if (vcov_type == "CR1") {
    if (is.null(cluster_vec)) {
      stop("vcov_type = 'CR1' requires a cluster variable via 'cluster'.")
    }
    U_cl <- rowsum(U, group = cluster_vec, reorder = FALSE)
    G <- nrow(U_cl)
    if (G < 2L) stop("At least 2 clusters are required for CR1 variance estimation.")
    scale_cr <- (G / (G - 1.0)) * ((n - 1.0) / df)
    meat <- crossprod(U_cl)
    V <- scale_cr * (B %*% meat %*% B)
  } else {
    stop("Unsupported sandwich vcov_type: ", vcov_type)
  }
  0.5 * (V + t(V))
}

#' Multivariate normal draw from N(bhat, V) with safe Cholesky fallback
#' @keywords internal
.mvn_coef_draw <- function(bhat, V) {
  p <- length(bhat)
  V <- 0.5 * (V + t(V))
  ch <- try(chol(V + diag(1e-10, p)), silent = TRUE)
  if (inherits(ch, "try-error")) {
    eig <- eigen(V, symmetric = TRUE)
    vals <- pmax(eig$values, 1e-10)
    V_pd <- eig$vectors %*% (vals * t(eig$vectors))
    ch <- try(chol(0.5 * (V_pd + t(V_pd)) + diag(1e-10, p)), silent = TRUE)
    if (inherits(ch, "try-error")) {
      return(bhat + stats::rnorm(p) * sqrt(pmax(diag(V), 1e-10)))
    }
  }
  bhat + as.numeric(stats::rnorm(p) %*% ch)
}

#' Unified GLM / GAM posterior coefficient draw supporting classical, HC1, and CR1 variance
#' @keywords internal
.reg_posterior_draw <- function(X, y, w = NULL,
                                family = "gaussian",
                                method = "glm",
                                vcov_type = "classical",
                                cluster_vec = NULL,
                                gam_formula = NULL,
                                gam_data = NULL) {
  n <- length(y)
  pw <- if (is.null(w)) rep(1.0, n) else pmax(as.numeric(w), 1e-12)

  # Enforce domain boundaries cleanly for non-Gaussian families
  if (family == "quasibinomial") {
    y <- pmin(pmax(y, 1e-6), 1.0 - 1e-6)
  } else if (family == "gamma") {
    y <- pmax(y, 1e-6)
  }

  if (method == "gam") {
    fam_obj <- switch(
      family,
      gaussian = stats::gaussian(),
      quasibinomial = stats::quasibinomial(link = "logit"),
      gamma = stats::Gamma(link = "log")
    )
    df_g <- gam_data
    df_g$.estm_y <- y
    df_g$.estm_w <- pw
    fit_g <- suppressWarnings(do.call(
      mgcv::gam,
      list(
        formula = gam_formula,
        data = df_g,
        family = fam_obj,
        weights = quote(.estm_w),
        method = "REML"
      )
    ))
    bhat <- stats::coef(fit_g)
    bhat[is.na(bhat)] <- 0.0
    if (vcov_type == "classical") {
      V <- stats::vcov(fit_g, unconditional = TRUE)
    } else {
      X_lp <- stats::predict(fit_g, type = "lpmatrix")
      mu <- as.numeric(stats::fitted(fit_g))
      # Unscaled bread matrix from penalized Hessian inverse
      sig2 <- if (!is.null(fit_g$sig2) && is.finite(fit_g$sig2) && fit_g$sig2 > 0) fit_g$sig2 else 1.0
      B <- fit_g$Vp / sig2
      # Score contributions u_i = pw_i * (y_i - mu_i) / (V(mu_i) * g'(mu_i)) * x_i
      denom <- switch(
        family,
        gaussian = rep(1.0, n),
        quasibinomial = rep(1.0, n),
        gamma = pmax(mu, 1e-8)
      )
      score_wt <- pw * (y - mu) / denom
      U <- X_lp * score_wt
      V <- .sandwich_vcov(B, U, vcov_type = vcov_type, cluster_vec = cluster_vec)
    }
    return(list(draw = .mvn_coef_draw(bhat, V), fit = fit_g))
  }

  # Fast path for Gaussian GLM (OLS / WLS)
  p <- ncol(X)
  df <- max(n - p, 1L)
  if (family == "gaussian") {
    if (is.null(w)) {
      qrX <- qr(X)
      bhat <- qr.coef(qrX, y)
      bhat[is.na(bhat)] <- 0.0
      res <- y - as.numeric(X %*% bhat)
      XtWX <- crossprod(X)
      s2 <- sum(res^2) / df
      U <- X * res
    } else {
      sw <- sqrt(pw)
      Xw <- X * sw
      yw <- y * sw
      qrX <- qr(Xw)
      bhat <- qr.coef(qrX, yw)
      bhat[is.na(bhat)] <- 0.0
      res <- y - as.numeric(X %*% bhat)
      XtWX <- crossprod(Xw)
      s2 <- sum(pw * res^2) / df
      U <- X * (pw * res)
    }
    B <- tryCatch(solve(XtWX), error = function(e) MASS::ginv(XtWX))
    V <- if (vcov_type == "classical") {
      B * s2
    } else {
      .sandwich_vcov(B, U, vcov_type = vcov_type, cluster_vec = cluster_vec)
    }
    return(list(draw = .mvn_coef_draw(bhat, V), fit = NULL))
  }

  # Non-Gaussian GLM via stats::glm.fit (quasibinomial fractional logit / Gamma log-link)
  fam_obj <- if (family == "quasibinomial") {
    stats::quasibinomial(link = "logit")
  } else {
    stats::Gamma(link = "log")
  }
  fit_glm <- suppressWarnings(stats::glm.fit(x = X, y = y, weights = pw, family = fam_obj))
  bhat <- fit_glm$coefficients
  bhat[is.na(bhat)] <- 0.0
  mu <- as.numeric(fit_glm$fitted.values)
  w_wrk <- as.numeric(fit_glm$weights)
  XtWX <- crossprod(X * sqrt(pmax(w_wrk, 0)))
  B <- tryCatch(solve(XtWX), error = function(e) MASS::ginv(XtWX))

  if (vcov_type == "classical") {
    # Quasi-likelihood dispersion estimate
    v_mu <- fam_obj$variance(mu)
    phi <- sum(pw * (y - mu)^2 / pmax(v_mu, 1e-12)) / df
    V <- B * max(phi, 1e-8)
  } else {
    denom <- if (family == "quasibinomial") rep(1.0, n) else pmax(mu, 1e-8)
    U <- X * (pw * (y - mu) / denom)
    V <- .sandwich_vcov(B, U, vcov_type = vcov_type, cluster_vec = cluster_vec)
  }
  list(draw = .mvn_coef_draw(bhat, V), fit = NULL)
}

#' Summarize posterior coefficient draws into a clean table
#' @keywords internal
.summarize_draws <- function(draws_mat, coef_names) {
  est <- colMeans(draws_mat)
  se <- apply(draws_mat, 2L, stats::sd)
  z <- est / pmax(se, 1e-12)
  pval <- 2.0 * stats::pnorm(-abs(z))
  ci_low <- apply(draws_mat, 2L, stats::quantile, probs = 0.025, names = FALSE)
  ci_high <- apply(draws_mat, 2L, stats::quantile, probs = 0.975, names = FALSE)
  df <- data.frame(
    term = coef_names,
    estimate = est,
    std_error = se,
    z_value = z,
    p_value = pval,
    p_adj = pval,
    ci_lower = ci_low,
    ci_upper = ci_high,
    stringsAsFactors = FALSE
  )
  rownames(df) <- NULL
  df
}

#' Apply Benjamini-Hochberg FDR adjustment per term across topics
#' @keywords internal
.apply_fdr_tables <- function(tables) {
  n_comp <- length(tables)
  if (n_comp <= 1L) return(tables)
  n_terms <- nrow(tables[[1L]])
  for (j in seq_len(n_terms)) {
    pvec <- vapply(tables, function(tb) tb$p_value[j], numeric(1L))
    qvec <- stats::p.adjust(pvec, method = "BH")
    for (i in seq_len(n_comp)) {
      tables[[i]]$p_adj[j] <- qvec[i]
    }
  }
  tables
}

#' Build model matrix for GAM or GLM inference and capture lightweight GAM template
#' @keywords internal
.prepare_effect_design <- function(formula, metadata, D, method) {
  if (!is.data.frame(metadata)) metadata <- as.data.frame(metadata)
  if (nrow(metadata) != D) {
    stop("metadata rows (", nrow(metadata), ") must equal number of documents (", D, ").")
  }
  if (method == "gam") {
    # Rewrite one-sided ~ rhs to .estm_y ~ rhs for mgcv::gam
    rhs_txt <- paste(deparse(formula[[length(formula)]]), collapse = " ")
    gam_f <- stats::as.formula(paste(".estm_y ~", rhs_txt), env = environment(formula))
    df_tmp <- metadata
    df_tmp$.estm_y <- sin(seq_len(D))
    fit_tpl <- suppressWarnings(mgcv::gam(gam_f, data = df_tmp, family = stats::gaussian(), method = "REML"))
    X_lp <- stats::predict(fit_tpl, type = "lpmatrix")
    return(list(
      X = X_lp,
      cnames = colnames(X_lp),
      terms = fit_tpl$terms,
      xlevels = fit_tpl$xlevels,
      gam_formula = gam_f,
      gam_template = fit_tpl
    ))
  }
  mf <- stats::model.frame(formula, data = metadata, na.action = stats::na.fail)
  tt <- stats::terms(mf)
  X <- stats::model.matrix(tt, data = mf)
  list(
    X = X,
    cnames = colnames(X),
    terms = tt,
    xlevels = stats::.getXlevels(tt, mf),
    gam_formula = NULL,
    gam_template = NULL
  )
}

#' Build linear-predictor design matrix on newdata for either GLM or GAM effect objects
#' @keywords internal
.build_effect_newdata_matrix <- function(effect, newdata) {
  if (identical(effect$method, "gam") && !is.null(effect$gam_template)) {
    return(stats::predict(effect$gam_template, newdata = newdata, type = "lpmatrix"))
  }
  stats::model.matrix(stats::delete.response(effect$terms), data = newdata, xlev = effect$xlevels)
}

#' Estimate Covariate Effects on Topic Prevalence
#'
#' Estimates the relationship between document covariates and topic proportions
#' (\code{theta}) using the method of composition, propagating both variational
#' posterior uncertainty from \eqn{q(\eta_d)} and regression uncertainty.
#' Supports Gaussian (OLS), Quasibinomial (fractional logit), Gamma (log-link),
#' penalized GAM smoothing (\code{mgcv::gam}), heteroscedasticity-consistent
#' (\code{"HC1"}), and cluster-robust (\code{"CR1"}) variance estimation.
#'
#' @param object A fitted \code{"estm"} model.
#' @param formula One-sided formula specifying covariates (e.g. \code{~ x1 + x2}
#'   or \code{~ x1 + s(time)} when \code{method = "gam"}).
#' @param metadata \code{data.frame} with \code{object$D} rows containing covariates.
#' @param topics Integer vector of topic indices to analyze (default all topics).
#' @param family Response distribution family: \code{"gaussian"} (default),
#'   \code{"quasibinomial"} (fractional logit), or \code{"gamma"} (log-link).
#' @param method Regression engine: \code{"glm"} (default) or \code{"gam"}
#'   (penalized generalized additive model via \code{mgcv::gam} with REML).
#' @param vcov_type Covariance estimator: \code{"classical"} (default),
#'   \code{"HC1"} (heteroscedasticity-consistent), or \code{"CR1"}
#'   (cluster-robust; automatically selected when \code{cluster} is supplied).
#' @param cluster Optional cluster column name in \code{metadata} or vector of
#'   length \code{object$D} for cluster-robust inference.
#' @param nsims Number of Monte Carlo posterior draws (default 200).
#' @param seed Optional random seed.
#'
#' @return An object of class \code{"estm_effect"}.
#' @export
estimate_prevalence <- function(object, formula, metadata,
                                topics = seq_len(object$K),
                                family = c("gaussian", "quasibinomial", "gamma"),
                                method = c("glm", "gam"),
                                vcov_type = c("classical", "HC1", "CR1"),
                                cluster = NULL,
                                nsims = 200L, seed = NULL) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  family <- match.arg(family)
  method <- match.arg(method)
  vcov_type <- match.arg(vcov_type)
  if (!is.null(cluster) && vcov_type == "classical") vcov_type <- "CR1"
  cl_vec <- .resolve_cluster(cluster, metadata, object$D)
  if (!is.null(seed)) set.seed(seed)

  des <- .prepare_effect_design(formula, metadata, object$D, method)
  p <- length(des$cnames)
  topics <- as.integer(topics)
  draws_list <- lapply(topics, function(k) matrix(0.0, nrow = nsims, ncol = p))
  names(draws_list) <- paste0("Topic", topics)

  for (s in seq_len(nsims)) {
    th_s <- .sample_theta_once(object)
    for (idx in seq_along(topics)) {
      k <- topics[idx]
      fit_s <- .reg_posterior_draw(
        X = des$X, y = th_s[, k], w = NULL,
        family = family, method = method, vcov_type = vcov_type,
        cluster_vec = cl_vec, gam_formula = des$gam_formula, gam_data = metadata
      )
      draws_list[[idx]][s, ] <- fit_s$draw
    }
  }

  tables <- .apply_fdr_tables(lapply(draws_list, .summarize_draws, coef_names = des$cnames))

  structure(
    list(
      target = "prevalence",
      scale = "theta",
      family = family,
      method = method,
      vcov_type = vcov_type,
      cluster_var = if (is.character(cluster) && length(cluster) == 1L) cluster else NULL,
      formula = formula,
      terms = des$terms,
      xlevels = des$xlevels,
      gam_template = des$gam_template,
      metadata = as.data.frame(metadata),
      topics = topics,
      nsims = as.integer(nsims),
      draws = draws_list,
      tables = tables
    ),
    class = "estm_effect"
  )
}

#' Estimate Covariate Effects on Within-Topic Word Granularity (Layer 1)
#'
#' Estimates how document covariates relate to within-topic vocabulary
#' granularity (\eqn{\lambda_{d,k}}), inverse temperature
#' (\eqn{\tau_{d,k} = e^{\lambda_{d,k}}}), or exact document-topic Shannon word
#' entropy (\eqn{H_{d,k}}), propagating variational posterior uncertainty
#' \eqn{v_{d,k}} via the method of composition.
#'
#' @param object A fitted \code{"estm"} model with \code{granularity_mode = "latent"}.
#' @param formula One-sided formula specifying covariates.
#' @param metadata \code{data.frame} with \code{object$D} rows.
#' @param topics Integer vector of topic indices (default all topics).
#' @param scale Outcome scale: \code{"lambda"} (log-granularity, default),
#'   \code{"entropy"} (exact Shannon word entropy in nats), or \code{"tau"}
#'   (inverse temperature \eqn{\exp(\lambda)}).
#' @param weight Regression weighting: \code{"topic_count"} (default, weights
#'   documents by expected topic word count \eqn{n_{d,k}}) or \code{"none"}.
#' @param family Response family: \code{"gaussian"} (default),
#'   \code{"quasibinomial"}, or \code{"gamma"}.
#' @param method Regression engine: \code{"glm"} (default) or \code{"gam"}.
#' @param vcov_type Variance estimator: \code{"classical"} (default),
#'   \code{"HC1"}, or \code{"CR1"}.
#' @param cluster Optional cluster column name or vector for CR1 inference.
#' @param nsims Number of Monte Carlo posterior draws (default 200).
#' @param seed Optional random seed.
#'
#' @return An object of class \code{"estm_effect"}.
#' @export
estimate_granularity <- function(object, formula, metadata,
                                 topics = seq_len(object$K),
                                 scale = c("lambda", "entropy", "tau"),
                                 weight = c("topic_count", "none"),
                                 family = c("gaussian", "quasibinomial", "gamma"),
                                 method = c("glm", "gam"),
                                 vcov_type = c("classical", "HC1", "CR1"),
                                 cluster = NULL,
                                 nsims = 200L, seed = NULL) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  if (object$granularity$mode == "none") {
    stop("Cannot estimate granularity effects when granularity_mode = 'none'.")
  }
  scale <- match.arg(scale)
  weight <- match.arg(weight)
  family <- match.arg(family)
  method <- match.arg(method)
  vcov_type <- match.arg(vcov_type)
  if (!is.null(cluster) && vcov_type == "classical") vcov_type <- "CR1"
  cl_vec <- .resolve_cluster(cluster, metadata, object$D)
  if (family == "gamma" && scale == "lambda") {
    stop("family = 'gamma' requires strictly positive outcomes; use scale = 'entropy' or scale = 'tau'.")
  }
  if (family == "quasibinomial" && scale != "entropy") {
    stop("family = 'quasibinomial' requires outcomes in (0, 1); use scale = 'entropy' (normalized) or family = 'gaussian'.")
  }
  if (!is.null(seed)) set.seed(seed)

  des <- .prepare_effect_design(formula, metadata, object$D, method)
  p <- length(des$cnames)
  topics <- as.integer(topics)
  D <- object$D
  K <- object$K

  lam_mu <- object$granularity$mean
  lam_sd <- sqrt(pmax(object$granularity$var, 1e-10))

  draws_list <- lapply(topics, function(k) matrix(0.0, nrow = nsims, ncol = p))
  names(draws_list) <- paste0("Topic", topics)

  for (s in seq_len(nsims)) {
    lam_s <- lam_mu + matrix(stats::rnorm(D * K), nrow = D, ncol = K) * lam_sd
    if (scale == "lambda") {
      Y_s <- lam_s
    } else if (scale == "tau") {
      Y_s <- exp(lam_s)
    } else {
      Y_s <- .Call("estm_compute_entropy_cpp", object$beta$logbeta, lam_s, PACKAGE = "ESTM")
      if (family == "quasibinomial") Y_s <- Y_s / log(object$V)
    }
    for (idx in seq_along(topics)) {
      k <- topics[idx]
      w_k <- if (weight == "topic_count") pmax(object$doc_topic_counts[, k], 1e-4) else NULL
      fit_s <- .reg_posterior_draw(
        X = des$X, y = Y_s[, k], w = w_k,
        family = family, method = method, vcov_type = vcov_type,
        cluster_vec = cl_vec, gam_formula = des$gam_formula, gam_data = metadata
      )
      draws_list[[idx]][s, ] <- fit_s$draw
    }
  }

  tables <- .apply_fdr_tables(lapply(draws_list, .summarize_draws, coef_names = des$cnames))

  structure(
    list(
      target = "granularity",
      scale = if (scale == "entropy" && family == "quasibinomial") "entropy_norm" else scale,
      family = family,
      method = method,
      vcov_type = vcov_type,
      cluster_var = if (is.character(cluster) && length(cluster) == 1L) cluster else NULL,
      formula = formula,
      terms = des$terms,
      xlevels = des$xlevels,
      gam_template = des$gam_template,
      metadata = as.data.frame(metadata),
      topics = topics,
      nsims = as.integer(nsims),
      draws = draws_list,
      tables = tables
    ),
    class = "estm_effect"
  )
}

#' Estimate Covariate Effects on Between-Topic Document Dispersion (Layer 2)
#'
#' Estimates how document covariates relate to document-level between-topic
#' dispersion (\eqn{\omega_d}), multiplicative scale (\eqn{s_d = e^{\omega_d}}),
#' document topic Shannon entropy (\eqn{H(\theta_d)}), normalized entropy
#' (\eqn{H(\theta_d)/\log K}), or effective topic count (\eqn{\exp(H(\theta_d))}).
#'
#' @param object A fitted \code{"estm"} model.
#' @param formula One-sided formula specifying covariates.
#' @param metadata \code{data.frame} with \code{object$D} rows.
#' @param scale Outcome scale: \code{"omega"} (default), \code{"scale"},
#'   \code{"doc_entropy"}, \code{"doc_entropy_norm"}, or \code{"eff_topics"}.
#' @param family Response family: \code{"gaussian"} (default),
#'   \code{"quasibinomial"}, or \code{"gamma"}.
#' @param method Regression engine: \code{"glm"} (default) or \code{"gam"}.
#' @param vcov_type Variance estimator: \code{"classical"} (default),
#'   \code{"HC1"}, or \code{"CR1"}.
#' @param cluster Optional cluster column name or vector for CR1 inference.
#' @param nsims Number of Monte Carlo posterior draws (default 200).
#' @param seed Optional random seed.
#'
#' @return An object of class \code{"estm_effect"}.
#' @export
estimate_dispersion <- function(object, formula, metadata,
                                scale = c("omega", "scale", "doc_entropy",
                                          "doc_entropy_norm", "eff_topics"),
                                family = c("gaussian", "quasibinomial", "gamma"),
                                method = c("glm", "gam"),
                                vcov_type = c("classical", "HC1", "CR1"),
                                cluster = NULL,
                                nsims = 200L, seed = NULL) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  scale <- match.arg(scale)
  family <- match.arg(family)
  method <- match.arg(method)
  vcov_type <- match.arg(vcov_type)
  if (!is.null(cluster) && vcov_type == "classical") vcov_type <- "CR1"
  cl_vec <- .resolve_cluster(cluster, metadata, object$D)
  if (scale %in% c("omega", "scale") && object$dispersion$mode == "none") {
    stop("Cannot estimate omega/scale effects when dispersion_mode = 'none'. Use scale = 'doc_entropy' instead.")
  }
  if (family == "gamma" && scale == "omega") {
    stop("family = 'gamma' requires strictly positive outcomes; use scale = 'scale', 'doc_entropy', or 'eff_topics'.")
  }
  if (family == "quasibinomial" && scale != "doc_entropy_norm") {
    stop("family = 'quasibinomial' requires outcomes in (0, 1); use scale = 'doc_entropy_norm'.")
  }
  if (!is.null(seed)) set.seed(seed)

  des <- .prepare_effect_design(formula, metadata, object$D, method)
  p <- length(des$cnames)
  D <- object$D
  om_mu <- object$dispersion$mean
  om_sd <- sqrt(pmax(object$dispersion$var, 1e-10))

  draws_mat <- matrix(0.0, nrow = nsims, ncol = p)
  for (s in seq_len(nsims)) {
    if (scale %in% c("doc_entropy", "doc_entropy_norm", "eff_topics")) {
      th_s <- .sample_theta_once(object)
      h_s <- as.numeric(-rowSums(th_s * log(pmax(th_s, 1e-300))))
      y_s <- switch(
        scale,
        doc_entropy = h_s,
        doc_entropy_norm = h_s / log(object$K),
        eff_topics = exp(h_s)
      )
    } else {
      om_s <- om_mu + stats::rnorm(D) * om_sd
      y_s <- if (scale == "omega") om_s else exp(om_s)
    }
    fit_s <- .reg_posterior_draw(
      X = des$X, y = y_s, w = NULL,
      family = family, method = method, vcov_type = vcov_type,
      cluster_vec = cl_vec, gam_formula = des$gam_formula, gam_data = metadata
    )
    draws_mat[s, ] <- fit_s$draw
  }

  draws_list <- list(Document = draws_mat)
  tables <- list(Document = .summarize_draws(draws_mat, des$cnames))

  structure(
    list(
      target = "dispersion",
      scale = scale,
      family = family,
      method = method,
      vcov_type = vcov_type,
      cluster_var = if (is.character(cluster) && length(cluster) == 1L) cluster else NULL,
      formula = formula,
      terms = des$terms,
      xlevels = des$xlevels,
      gam_template = des$gam_template,
      metadata = as.data.frame(metadata),
      topics = 1L,
      nsims = as.integer(nsims),
      draws = draws_list,
      tables = tables
    ),
    class = "estm_effect"
  )
}

#' @export
print.estm_effect <- function(x, ...) {
  cl_txt <- if (!is.null(x$cluster_var)) paste0(", cluster = '", x$cluster_var, "'") else ""
  cat(sprintf(
    "ESTM Effect Estimate: %s (scale = '%s', family = '%s', method = '%s', vcov = '%s'%s, nsims = %d)\n",
    x$target, x$scale, x$family, x$method, x$vcov_type, cl_txt, x$nsims
  ))
  cat("Formula: ", deparse(x$formula), "\n", sep = "")
  cat("Components: ", paste(names(x$tables), collapse = ", "), "\n", sep = "")
  invisible(x)
}

#' @export
summary.estm_effect <- function(object, topics = NULL, ...) {
  keys <- names(object$tables)
  if (!is.null(topics) && !(object$target %in% c("dispersion", "doc_entropy"))) {
    want <- paste0("Topic", as.integer(topics))
    keys <- intersect(keys, want)
  }
  cat(sprintf(
    "=== ESTM Effect Summary (%s | scale='%s' | family='%s' | method='%s' | vcov='%s') ===\n",
    object$target, object$scale, object$family, object$method, object$vcov_type
  ))
  cat("Formula:", deparse(object$formula), "\n\n")
  for (nm in keys) {
    cat("---", nm, "---\n")
    tb <- object$tables[[nm]]
    tb_print <- tb
    tb_print[, -1L] <- lapply(tb_print[, -1L, drop = FALSE], function(v) round(v, 4L))
    print(tb_print, row.names = FALSE)
    cat("\n")
  }
  invisible(object$tables[keys])
}

#' @export
plot.estm_effect <- function(x,
                             topic = NULL,
                             covariate = NULL,
                             moderator = NULL,
                             engine = c("base", "ggplot2"),
                             ...) {
  engine <- match.arg(engine)
  if (engine == "ggplot2" && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for engine = 'ggplot2'.")
  }

  preset <- attr(x$formula, "estm_preset")
  if (identical(covariate, "auto") && !is.null(preset)) covariate <- preset$var
  if (identical(moderator, "auto") && !is.null(preset)) moderator <- preset$by

  nm <- if (is.null(topic)) names(x$tables)[1L] else {
    if (is.numeric(topic)) paste0("Topic", as.integer(topic)) else as.character(topic)
  }
  if (!all(nm %in% names(x$tables))) {
    stop("Requested topic/component not found in effect object.")
  }

  if (is.null(covariate)) {
    tb <- tidy_effects(x, topics = nm, exclude_intercept = TRUE)
    if (engine == "ggplot2") {
      p <- ggplot2::ggplot(
        tb,
        ggplot2::aes(x = ggplot2::.data[["estimate"]], y = ggplot2::.data[["term"]])
      ) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
        ggplot2::geom_errorbarh(
          ggplot2::aes(xmin = ggplot2::.data[["ci_lower"]], xmax = ggplot2::.data[["ci_upper"]]),
          height = 0.2, linewidth = 0.7, color = "#1f77b4"
        ) +
        ggplot2::geom_point(size = 2.5, color = "#1f77b4") +
        ggplot2::labs(
          x = paste0("Coefficient on ", x$target, " (", x$scale, ", ", x$family, ")"),
          y = NULL,
          title = paste0(paste(nm, collapse = ", "), " - ", x$target, " effects")
        ) +
        ggplot2::theme_minimal()
      if (length(nm) > 1L) p <- p + ggplot2::facet_wrap(~ topic, scales = "free_x")
      return(p)
    }

    tb1 <- tb[tb$topic == nm[1L], , drop = FALSE]
    n_t <- nrow(tb1)
    xlim <- range(c(tb1$ci_lower, tb1$ci_upper, 0))
    old_mar <- graphics::par("mar")
    on.exit(graphics::par(mar = old_mar))
    graphics::par(mar = c(4.5, 9, 3, 2))
    graphics::plot(
      tb1$estimate, rev(seq_len(n_t)),
      xlim = xlim, ylim = c(0.5, n_t + 0.5),
      yaxt = "n", pch = 19, col = "#1f77b4",
      xlab = paste0("Coefficient on ", x$target, " (", x$scale, ", ", x$family, ")"),
      ylab = "",
      main = paste0(nm[1L], " - ", x$target, " effects"),
      ...
    )
    graphics::abline(v = 0, lty = 2, col = "gray50")
    graphics::segments(tb1$ci_lower, rev(seq_len(n_t)), tb1$ci_upper, rev(seq_len(n_t)),
                       lwd = 2, col = "#1f77b4")
    graphics::axis(2L, at = rev(seq_len(n_t)), labels = tb1$term, las = 1)
    return(invisible(tb))
  }

  pred_df <- tidy_effects(x, topics = nm, covariate = covariate, moderator = moderator)
  is_cat <- isTRUE(attr(pred_df, "is_categorical"))
  ylab_txt <- paste0(x$target, " (", x$scale, ")")

  if (engine == "ggplot2") {
    has_mod <- !is.null(moderator)
    if (is_cat) {
      pred_df$x_f <- as.factor(pred_df$x)
      if (has_mod) {
        p <- ggplot2::ggplot(
          pred_df,
          ggplot2::aes(
            x = ggplot2::.data[["x_f"]], y = ggplot2::.data[["mean"]],
            color = ggplot2::.data[["moderator"]], group = ggplot2::.data[["moderator"]]
          )
        ) +
          ggplot2::geom_errorbar(
            ggplot2::aes(ymin = ggplot2::.data[["ci_lower"]], ymax = ggplot2::.data[["ci_upper"]]),
            width = 0.15, position = ggplot2::position_dodge(width = 0.3)
          ) +
          ggplot2::geom_point(size = 2.6, position = ggplot2::position_dodge(width = 0.3)) +
          ggplot2::labs(x = covariate, y = ylab_txt, color = moderator)
      } else {
        p <- ggplot2::ggplot(
          pred_df,
          ggplot2::aes(x = ggplot2::.data[["x_f"]], y = ggplot2::.data[["mean"]])
        ) +
          ggplot2::geom_errorbar(
            ggplot2::aes(ymin = ggplot2::.data[["ci_lower"]], ymax = ggplot2::.data[["ci_upper"]]),
            width = 0.15, color = "#1f77b4"
          ) +
          ggplot2::geom_point(size = 2.6, color = "#1f77b4") +
          ggplot2::labs(x = covariate, y = ylab_txt)
      }
    } else {
      if (has_mod) {
        p <- ggplot2::ggplot(
          pred_df,
          ggplot2::aes(
            x = ggplot2::.data[["x"]], y = ggplot2::.data[["mean"]],
            color = ggplot2::.data[["moderator"]], fill = ggplot2::.data[["moderator"]]
          )
        ) +
          ggplot2::geom_ribbon(
            ggplot2::aes(ymin = ggplot2::.data[["ci_lower"]], ymax = ggplot2::.data[["ci_upper"]]),
            alpha = 0.2, color = NA
          ) +
          ggplot2::geom_line(linewidth = 0.9) +
          ggplot2::labs(x = covariate, y = ylab_txt, color = moderator, fill = moderator)
      } else {
        p <- ggplot2::ggplot(
          pred_df,
          ggplot2::aes(x = ggplot2::.data[["x"]], y = ggplot2::.data[["mean"]])
        ) +
          ggplot2::geom_ribbon(
            ggplot2::aes(ymin = ggplot2::.data[["ci_lower"]], ymax = ggplot2::.data[["ci_upper"]]),
            fill = "#1f77b4", alpha = 0.2
          ) +
          ggplot2::geom_line(color = "#1f77b4", linewidth = 0.9) +
          ggplot2::labs(x = covariate, y = ylab_txt)
      }
    }
    if (length(nm) > 1L) p <- p + ggplot2::facet_wrap(~ topic, scales = "free_y")
    p <- p + ggplot2::ggtitle(paste0("Predicted ", x$target, " by ", covariate)) + ggplot2::theme_minimal()
    return(p)
  }

  sub <- pred_df[pred_df$topic == nm[1L], , drop = FALSE]
  ylim <- range(c(sub$ci_lower, sub$ci_upper))
  pal <- c("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b")

  if (!is.null(moderator)) {
    mods <- unique(sub$moderator)
    if (is_cat) {
      x_lvls <- unique(sub$x)
      xpos <- seq_along(x_lvls)
      graphics::plot(
        NA, xlim = c(0.6, length(x_lvls) + 0.4), ylim = ylim, xaxt = "n",
        xlab = covariate, ylab = ylab_txt,
        main = paste0(nm[1L], " predicted ", x$target, " by ", covariate, " x ", moderator), ...
      )
      graphics::axis(1L, at = xpos, labels = as.character(x_lvls))
      offsets <- seq(-0.15, 0.15, length.out = length(mods))
      for (mi in seq_along(mods)) {
        sm <- sub[sub$moderator == mods[mi], , drop = FALSE]
        col_m <- pal[(mi - 1L) %% length(pal) + 1L]
        xp <- match(sm$x, x_lvls) + offsets[mi]
        graphics::segments(xp, sm$ci_lower, xp, sm$ci_upper, lwd = 2, col = col_m)
        graphics::points(xp, sm$mean, pch = 19, col = col_m)
      }
      graphics::legend("topright", legend = paste(moderator, "=", mods), col = pal[seq_along(mods)],
                       pch = 19, lwd = 2, bty = "n", cex = 0.85)
    } else {
      graphics::plot(
        NA, xlim = range(sub$x), ylim = ylim,
        xlab = covariate, ylab = ylab_txt,
        main = paste0(nm[1L], " predicted ", x$target, " by ", covariate, " x ", moderator), ...
      )
      for (mi in seq_along(mods)) {
        sm <- sub[sub$moderator == mods[mi], , drop = FALSE]
        sm <- sm[order(sm$x), , drop = FALSE]
        col_m <- pal[(mi - 1L) %% length(pal) + 1L]
        graphics::polygon(
          c(sm$x, rev(sm$x)), c(sm$ci_lower, rev(sm$ci_upper)),
          col = grDevices::adjustcolor(col_m, alpha.f = 0.18), border = NA
        )
        graphics::lines(sm$x, sm$mean, lwd = 2, col = col_m)
      }
      graphics::legend("topright", legend = paste(moderator, "=", mods), col = pal[seq_along(mods)],
                       lwd = 2, bty = "n", cex = 0.85)
    }
    return(invisible(pred_df))
  }

  if (is_cat) {
    xpos <- seq_len(nrow(sub))
    graphics::plot(
      xpos, sub$mean, ylim = ylim, xaxt = "n", pch = 19, col = "#1f77b4",
      xlab = covariate, ylab = ylab_txt,
      main = paste0(nm[1L], " predicted ", x$target, " by ", covariate), ...
    )
    graphics::segments(xpos, sub$ci_lower, xpos, sub$ci_upper, lwd = 2, col = "#1f77b4")
    graphics::axis(1L, at = xpos, labels = as.character(sub$x))
  } else {
    sub <- sub[order(sub$x), , drop = FALSE]
    graphics::plot(
      sub$x, sub$mean, type = "l", lwd = 2, col = "#1f77b4", ylim = ylim,
      xlab = covariate, ylab = ylab_txt,
      main = paste0(nm[1L], " predicted ", x$target, " by ", covariate), ...
    )
    graphics::polygon(
      c(sub$x, rev(sub$x)), c(sub$ci_lower, rev(sub$ci_upper)),
      col = grDevices::adjustcolor("#1f77b4", alpha.f = 0.2), border = NA
    )
    graphics::lines(sub$x, sub$mean, lwd = 2, col = "#1f77b4")
  }
  invisible(pred_df)
}
