#' Build and center design matrices cleanly for prevalence / granularity / dispersion
#' @keywords internal
.build_design <- function(spec, data, D, include_intercept = TRUE, center_cols = FALSE, label = "covariate") {
  if (is.null(spec)) {
    if (include_intercept) {
      X <- matrix(1.0, nrow = D, ncol = 1L)
      colnames(X) <- "(Intercept)"
      return(list(
        mat = X, formula = ~ 1, terms = NULL, xlevels = NULL,
        col_means = 0, has_covariates = FALSE, colnames = "(Intercept)"
      ))
    } else {
      return(list(
        mat = matrix(0.0, nrow = D, ncol = 0L),
        formula = NULL, terms = NULL, xlevels = NULL,
        col_means = numeric(0L), has_covariates = FALSE, colnames = character(0L)
      ))
    }
  }

  if (inherits(spec, "formula")) {
    if (is.null(data)) {
      mf <- stats::model.frame(spec, na.action = stats::na.fail)
    } else {
      if (!is.data.frame(data)) data <- as.data.frame(data)
      if (nrow(data) != D) {
        stop("Number of rows in data (", nrow(data), ") does not match number of documents (", D, ").")
      }
      mf <- stats::model.frame(spec, data = data, na.action = stats::na.fail)
    }
    tt <- stats::terms(mf)
    if (attr(tt, "response") == 1L) {
      stop(label, " formula must be one-sided (e.g. ~ x1 + x2).")
    }
    mm <- stats::model.matrix(tt, data = mf)
    xlevels <- stats::.getXlevels(tt, mf)
  } else if (is.matrix(spec) || is.data.frame(spec)) {
    mm <- as.matrix(spec)
    storage.mode(mm) <- "double"
    if (nrow(mm) != D) {
      stop(label, " matrix has ", nrow(mm), " rows but corpus has ", D, " documents.")
    }
    if (is.null(colnames(mm))) colnames(mm) <- paste0("V", seq_len(ncol(mm)))
    tt <- NULL
    xlevels <- NULL
  } else {
    stop(label, " must be NULL, a one-sided formula, or a numeric matrix.")
  }

  if (any(!is.finite(mm))) {
    stop("Non-finite or missing values found in ", label, " covariates.")
  }

  # Identify intercept column if present
  is_int <- apply(mm, 2L, function(col) all(abs(col - 1.0) < 1e-12))

  if (include_intercept) {
    if (!any(is_int)) {
      mm <- cbind("(Intercept)" = 1.0, mm)
    }
    col_means <- rep(0.0, ncol(mm))
    has_cov <- ncol(mm) > 1L
  } else {
    # Drop intercept & constant columns for scale identifiability
    if (any(is_int)) {
      mm <- mm[, !is_int, drop = FALSE]
    }
    if (ncol(mm) > 0L) {
      sds <- apply(mm, 2L, stats::sd)
      mm <- mm[, sds > 1e-12, drop = FALSE]
    }
    if (ncol(mm) > 0L && center_cols) {
      col_means <- colMeans(mm)
      mm <- sweep(mm, 2L, col_means, "-")
    } else {
      col_means <- numeric(ncol(mm))
    }
    has_cov <- ncol(mm) > 0L
  }

  list(
    mat = unname(mm),
    formula = if (inherits(spec, "formula")) spec else NULL,
    terms = tt,
    xlevels = xlevels,
    col_means = col_means,
    has_covariates = has_cov,
    colnames = colnames(mm)
  )
}

#' Weighted ridge regression: solves (X^T diag(w) X + ridge * P) B = X^T diag(w) Y
#' @keywords internal
.weighted_ridge <- function(X, Y, w = NULL, ridge = 1e-4, penalize_first = TRUE) {
  p <- ncol(X)
  if (p == 0L) {
    return(matrix(0.0, nrow = 0L, ncol = ncol(Y)))
  }
  if (is.null(w)) {
    XtWX <- crossprod(X)
    XtWY <- crossprod(X, Y)
  } else {
    w_sqrt <- sqrt(pmax(w, 0))
    Xw <- X * w_sqrt
    Yw <- Y * w_sqrt
    XtWX <- crossprod(Xw)
    XtWY <- crossprod(Xw, Yw)
  }
  pen <- rep(ridge, p)
  if (!penalize_first && p >= 1L) pen[1L] <- 0.0
  diag(XtWX) <- diag(XtWX) + pen

  sol <- tryCatch(
    solve(XtWX, XtWY),
    error = function(e) MASS::ginv(XtWX) %*% XtWY
  )
  sol
}

#' Strictly concave Newton solver for fixed-covariate dispersion (dispersion_mode = "covariate")
#' Maximizes sum_d [-(K-1) * W_d^T delta - 0.5 * exp(-2 * W_d^T delta) * q_d] - 0.5 * ridge * ||delta||^2
#' @keywords internal
.update_dispersion_covariate <- function(W, q_d, K1, delta_init, ridge = 1e-3, om_bound = 2.0) {
  p <- ncol(W)
  if (p == 0L) return(numeric(0L))
  delta <- if (length(delta_init) == p) delta_init else rep(0.0, p)

  eval_obj <- function(d_vec) {
    eta_w <- pmax(-om_bound, pmin(om_bound, as.numeric(W %*% d_vec)))
    e2 <- exp(-2.0 * eta_w)
    sum(-K1 * eta_w - 0.5 * e2 * q_d) - 0.5 * ridge * sum(d_vec^2)
  }

  obj <- eval_obj(delta)
  for (it in seq_len(25L)) {
    eta_w <- pmax(-om_bound, pmin(om_bound, as.numeric(W %*% delta)))
    e2 <- exp(-2.0 * eta_w)
    g <- as.numeric(crossprod(W, -K1 + e2 * q_d)) - ridge * delta
    if (max(abs(g)) < 1e-7) break
    wt <- 2.0 * e2 * q_d
    Hneg <- crossprod(W * sqrt(wt))
    diag(Hneg) <- diag(Hneg) + ridge
    step <- tryCatch(solve(Hneg, g), error = function(e) g / (max(abs(g)) + 1.0))
    ms <- max(abs(step))
    if (ms > 1.0) step <- step / ms

    alpha <- 1.0
    accepted <- FALSE
    for (ls in seq_len(12L)) {
      d_try <- delta + alpha * step
      o_try <- eval_obj(d_try)
      if (is.finite(o_try) && o_try >= obj - 1e-12) {
        delta <- d_try
        obj <- o_try
        accepted <- TRUE
        break
      }
      alpha <- alpha * 0.5
    }
    if (!accepted) break
  }
  delta
}

#' Safe symmetric positive-definite inversion returning siginv and logdet
#' @keywords internal
.invert_sigma <- function(Sigma) {
  K1 <- nrow(Sigma)
  Sigma <- 0.5 * (Sigma + t(Sigma))
  ch <- try(chol(Sigma), silent = TRUE)
  if (inherits(ch, "try-error")) {
    eig <- eigen(Sigma, symmetric = TRUE)
    vals <- pmax(eig$values, 1e-4)
    Sigma <- eig$vectors %*% (vals * t(eig$vectors))
    Sigma <- 0.5 * (Sigma + t(Sigma))
    ch <- chol(Sigma)
  }
  siginv <- chol2inv(ch)
  logdet <- 2.0 * sum(log(diag(ch)))
  list(sigma = Sigma, siginv = siginv, logdet = logdet)
}

#' Core Variational EM fitting engine for ESTM
#' @keywords internal
.estm_fit <- function(corpus, K, X_info, Z_info, W_info,
                      granularity_mode, dispersion_mode,
                      init, max_em_its, em_tol, verbose, report_every,
                      control) {
  t_start <- proc.time()[3L]

  D <- corpus$D
  V <- corpus$V
  K1 <- K - 1L

  X <- X_info$mat
  Z <- Z_info$mat
  W <- W_info$mat

  # 1. Initialize base topic-word profiles beta (K x V) and u_beta = log(beta)
  beta_init <- .init_estm_beta(
    corpus = corpus, K = K, init = init,
    custom_beta = control$custom_beta,
    max_vocab = control$spectral_max_vocab,
    seed = control$seed,
    verbose = verbose
  )
  u_beta <- log(pmax(beta_init, 1e-12))
  for (k in seq_len(K)) {
    m_u <- max(u_beta[k, ])
    u_beta[k, ] <- u_beta[k, ] - (m_u + log(sum(exp(u_beta[k, ] - m_u))))
  }

  # 2. Initialize prevalence parameters (Gamma, Sigma, eta)
  eta <- matrix(0.0, nrow = D, ncol = K1)
  Gamma <- matrix(0.0, nrow = ncol(X), ncol = K1)
  mu_eta <- matrix(0.0, nrow = D, ncol = K1)
  Sigma <- diag(1.0, nrow = K1)
  sig_obj <- .invert_sigma(Sigma)

  # 3. Initialize Layer 1 (Granularity) parameters
  lambda <- matrix(0.0, nrow = D, ncol = K)
  lambda_var <- matrix(0.0, nrow = D, ncol = K)
  gamma_gran <- matrix(0.0, nrow = ncol(Z), ncol = K)
  m_lambda <- matrix(0.0, nrow = D, ncol = K)
  var_lambda <- rep(control$init_var_lambda, K)

  # 4. Initialize Layer 2 (Dispersion) parameters
  omega <- rep(0.0, D)
  omega_var <- rep(0.0, D)
  delta_disp <- rep(0.0, ncol(W))
  m_omega <- rep(0.0, D)
  var_omega <- control$init_var_omega
  rho <- rep(1.0, D)

  # Warmup iterations before unlocking latent granularity/dispersion
  warmup_its <- as.integer(control$warmup_its)
  if (granularity_mode == "none" && dispersion_mode == "none") warmup_its <- 0L
  if (max_em_its <= warmup_its + 2L) warmup_its <- 0L

  store_nu_flag <- if (is.null(control$store_nu)) {
    as.integer((as.numeric(D) * K1 * K1) <= 2e7)
  } else {
    as.integer(isTRUE(control$store_nu))
  }

  elbo_history <- numeric(max_em_its)
  converged <- FALSE
  its_done <- 0L
  estep_res <- NULL

  for (it in seq_len(max_em_its)) {
    its_done <- it
    in_warmup <- (it <= warmup_its)

    active_gran <- if (in_warmup || granularity_mode == "none") 0L else 1L
    active_disp <- if (in_warmup || dispersion_mode == "none") {
      0L
    } else if (dispersion_mode == "latent") {
      1L
    } else {
      2L
    }

    # Only store full eta_nu on the last iteration or when store_nu is requested
    # (during intermediate EM iterations we only need nu_sum, saving memory & copy time)
    ctrl_vec <- as.numeric(c(
      active_gran,
      active_disp,
      control$estep_inner_passes,
      control$eta_maxit,
      control$eta_tol,
      control$lambda_bounds[1L],
      control$lambda_bounds[2L],
      control$omega_bounds[1L],
      control$omega_bounds[2L],
      0L
    ))

    # --- E-Step ---
    estep_res <- .Call(
      "estm_estep_cpp",
      corpus$doc_ptr,
      corpus$doc_words,
      corpus$doc_counts,
      u_beta,
      mu_eta,
      sig_obj$siginv,
      as.numeric(sig_obj$logdet),
      eta,
      lambda,
      m_lambda,
      var_lambda,
      omega,
      m_omega,
      as.numeric(var_omega),
      ctrl_vec,
      PACKAGE = "ESTM"
    )

    eta <- estep_res$eta
    lambda <- estep_res$lambda
    lambda_var <- estep_res$lambda_var
    omega <- estep_res$omega
    omega_var <- estep_res$omega_var
    rho <- estep_res$rho
    q_d <- estep_res$q_d
    S_kv <- estep_res$S_kv
    n_dk <- estep_res$n_dk

    # Total MAP-ELBO (includes Dirichlet smoothing log-prior on u_beta for M-step consistency)
    beta_prior_term <- if (control$alpha_beta > 0) control$alpha_beta * sum(u_beta) else 0.0
    total_elbo <- sum(estep_res$elbo) + beta_prior_term
    elbo_history[it] <- total_elbo

    # --- Convergence check ---
    if (it > warmup_its + 2L) {
      prev_elbo <- elbo_history[it - 1L]
      rel_change <- (total_elbo - prev_elbo) / (abs(prev_elbo) + 1e-12)
      if (verbose && (it %% report_every == 0L || it == warmup_its + 1L)) {
        message(sprintf(
          "Iter %3d | ELBO: %12.2f | per-token: %7.4f | rel.change: %+.2e",
          it, total_elbo, total_elbo / max(corpus$total_tokens, 1), rel_change
        ))
      }
      if (it >= control$min_em_its && abs(rel_change) < em_tol) {
        converged <- TRUE
        break
      }
    } else if (verbose && (it == 1L || it %% report_every == 0L)) {
      tag <- if (in_warmup) " [warmup]" else ""
      message(sprintf(
        "Iter %3d%s | ELBO: %12.2f | per-token: %7.4f",
        it, tag, total_elbo, total_elbo / max(corpus$total_tokens, 1)
      ))
    }

    # --- M-Step ---
    # 1) Prevalence regression Gamma & mu_eta
    Gamma <- .weighted_ridge(
      X, eta, w = if (active_disp == 0L) NULL else rho,
      ridge = control$prevalence_ridge, penalize_first = FALSE
    )
    mu_eta <- X %*% Gamma

    # 2) Baseline topic covariance Sigma
    resid_eta <- eta - mu_eta
    if (active_disp == 0L) {
      cov_emp <- (crossprod(resid_eta) + estep_res$nu_sum) / D
    } else {
      cov_emp <- (crossprod(resid_eta * sqrt(rho)) + estep_res$nu_sum) / D
    }
    sp <- control$sigma_prior
    if (sp > 0) {
      cov_emp <- (1.0 - sp) * cov_emp + sp * diag(diag(cov_emp), nrow = K1)
    }
    Sigma <- cov_emp

    # 3) Layer 2: Dispersion M-step + exact zero-mean identifiability anchoring
    if (active_disp == 1L) {
      om_bar <- mean(omega)
      omega <- omega - om_bar
      Sigma <- exp(2.0 * om_bar) * Sigma

      if (ncol(W) > 0L) {
        delta_disp <- as.numeric(.weighted_ridge(
          W, matrix(omega, ncol = 1L), ridge = control$dispersion_ridge, penalize_first = TRUE
        ))
        m_omega <- as.numeric(W %*% delta_disp)
      } else {
        m_omega <- rep(0.0, D)
      }
      var_omega <- mean((omega - m_omega)^2 + omega_var)
      var_omega <- max(control$var_floor, min(control$var_ceil, var_omega))
    } else if (active_disp == 2L && ncol(W) > 0L) {
      delta_disp <- .update_dispersion_covariate(
        W, q_d, K1, delta_disp,
        ridge = control$dispersion_ridge,
        om_bound = max(abs(control$omega_bounds))
      )
      m_omega <- as.numeric(W %*% delta_disp)
    }

    sig_obj <- .invert_sigma(Sigma)
    Sigma <- sig_obj$sigma

    # 4) Layer 1: Granularity M-step + active-document (n_dk-weighted) identifiability anchoring
    if (active_gran == 1L) {
      for (k in seq_len(K)) {
        w_k <- n_dk[, k]
        w_sum <- sum(w_k)
        lam_bar <- if (w_sum > 1e-8) sum(w_k * lambda[, k]) / w_sum else mean(lambda[, k])
        if (abs(lam_bar) > 1e-12) {
          lambda[, k] <- lambda[, k] - lam_bar
          scale_k <- exp(lam_bar)
          # Absorb scale_k into u_beta[k, ] and rescale S_kv[k, ] consistently
          uk_new <- scale_k * u_beta[k, ]
          m_uk <- max(uk_new)
          u_beta[k, ] <- uk_new - (m_uk + log(sum(exp(uk_new - m_uk))))
          S_kv[k, ] <- S_kv[k, ] * exp(-lam_bar)
        }
      }

      if (ncol(Z) > 0L) {
        for (k in seq_len(K)) {
          # Weight granularity regression by topic presence so inactive docs do not distort gamma_k
          w_k <- pmax(n_dk[, k], 1e-4)
          w_k <- w_k / mean(w_k)
          gamma_gran[, k] <- as.numeric(.weighted_ridge(
            Z, matrix(lambda[, k], ncol = 1L), w = w_k,
            ridge = control$granularity_ridge, penalize_first = TRUE
          ))
        }
        m_lambda <- Z %*% gamma_gran
      } else {
        m_lambda <- matrix(0.0, nrow = D, ncol = K)
      }

      for (k in seq_len(K)) {
        w_k <- pmax(n_dk[, k], 1e-4)
        vk <- sum(w_k * ((lambda[, k] - m_lambda[, k])^2 + lambda_var[, k])) / sum(w_k)
        var_lambda[k] <- max(control$var_floor, min(control$var_ceil, vk))
      }
    }

    # 5) Base topic-word profiles u_beta (globally concave L-BFGS / closed-form when lambda == 0)
    u_beta <- .Call(
      "estm_mstep_beta_cpp",
      S_kv,
      n_dk,
      if (active_gran == 1L) lambda else matrix(0.0, nrow = D, ncol = K),
      u_beta,
      as.numeric(control$alpha_beta),
      as.integer(control$beta_maxit),
      as.numeric(control$beta_tol),
      as.integer(control$beta_n_bins),
      PACKAGE = "ESTM"
    )
  }

  # Final E-step to store exact aligned posterior quantities (and full eta_nu if requested)
  final_gran <- if (granularity_mode == "none") 0L else 1L
  final_disp <- if (dispersion_mode == "none") 0L else if (dispersion_mode == "latent") 1L else 2L
  ctrl_final <- as.numeric(c(
    final_gran, final_disp,
    control$estep_inner_passes,
    control$eta_maxit, control$eta_tol,
    control$lambda_bounds[1L], control$lambda_bounds[2L],
    control$omega_bounds[1L], control$omega_bounds[2L],
    store_nu_flag
  ))
  final_es <- .Call(
    "estm_estep_cpp",
    corpus$doc_ptr, corpus$doc_words, corpus$doc_counts,
    u_beta, mu_eta, sig_obj$siginv, as.numeric(sig_obj$logdet),
    eta, lambda, m_lambda, var_lambda,
    omega, m_omega, as.numeric(var_omega),
    ctrl_final,
    PACKAGE = "ESTM"
  )

  # Exact document-topic word entropies H_{d,k}
  H_dk <- .Call("estm_compute_entropy_cpp", u_beta, final_es$lambda, PACKAGE = "ESTM")

  beta_mat <- exp(u_beta)
  beta_mat <- beta_mat / rowSums(beta_mat)
  topic_entropy <- as.numeric(-rowSums(beta_mat * u_beta))
  doc_topic_entropy <- as.numeric(-rowSums(final_es$theta * log(pmax(final_es$theta, 1e-300))))

  # Assign informative row/column names
  topic_names <- paste0("Topic", seq_len(K))
  rownames(u_beta) <- rownames(beta_mat) <- topic_names
  colnames(u_beta) <- colnames(beta_mat) <- corpus$vocab
  rownames(final_es$theta) <- corpus$docnames
  colnames(final_es$theta) <- topic_names
  rownames(final_es$eta) <- corpus$docnames
  colnames(final_es$eta) <- topic_names[seq_len(K1)]
  rownames(final_es$lambda) <- rownames(final_es$lambda_var) <- rownames(H_dk) <- corpus$docnames
  colnames(final_es$lambda) <- colnames(final_es$lambda_var) <- colnames(H_dk) <- topic_names
  names(final_es$omega) <- names(final_es$omega_var) <- names(doc_topic_entropy) <- corpus$docnames
  names(topic_entropy) <- names(var_lambda) <- topic_names

  if (nrow(Gamma) > 0L) {
    rownames(Gamma) <- X_info$colnames
    colnames(Gamma) <- topic_names[seq_len(K1)]
  }
  if (nrow(gamma_gran) > 0L) {
    rownames(gamma_gran) <- Z_info$colnames
    colnames(gamma_gran) <- topic_names
  }
  if (length(delta_disp) > 0L) {
    names(delta_disp) <- W_info$colnames
  }

  elapsed <- as.numeric(proc.time()[3L] - t_start)

  structure(
    list(
      K = as.integer(K),
      D = D,
      V = V,
      vocab = corpus$vocab,
      docnames = corpus$docnames,
      theta = final_es$theta,
      eta = final_es$eta,
      eta_nu = if (store_nu_flag == 1L) final_es$eta_nu else NULL,
      eta_var = if (store_nu_flag == 0L) final_es$eta_var else NULL,
      beta = list(
        prob = beta_mat,
        logbeta = u_beta,
        topic_entropy = topic_entropy,
        word_counts = final_es$C_kv
      ),
      prevalence = list(
        gamma = Gamma,
        mu = mu_eta,
        sigma = Sigma,
        siginv = sig_obj$siginv,
        logdet_sigma = sig_obj$logdet,
        design = X_info
      ),
      granularity = list(
        mode = granularity_mode,
        mean = final_es$lambda,
        var = final_es$lambda_var,
        tau = exp(final_es$lambda),
        entropy = H_dk,
        gamma = gamma_gran,
        prior_mean = m_lambda,
        prior_var = var_lambda,
        design = Z_info
      ),
      dispersion = list(
        mode = dispersion_mode,
        mean = final_es$omega,
        var = final_es$omega_var,
        scale = exp(final_es$omega),
        delta = delta_disp,
        prior_mean = m_omega,
        prior_var = var_omega,
        design = W_info
      ),
      doc_topic_entropy = doc_topic_entropy,
      doc_topic_counts = final_es$n_dk,
      convergence = list(
        elbo = elbo_history[seq_len(its_done)],
        final_elbo = sum(final_es$elbo) + if (control$alpha_beta > 0) control$alpha_beta * sum(u_beta) else 0.0,
        per_token_elbo = sum(final_es$elbo) / max(corpus$total_tokens, 1),
        iterations = its_done,
        converged = converged,
        elapsed_sec = elapsed
      ),
      control = control
    ),
    class = "estm"
  )
}
