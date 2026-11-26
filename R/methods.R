#' @export
print.estm <- function(x, ...) {
  cat(sprintf(
    "ESTM model: K = %d topics, D = %d documents, V = %d terms\n",
    x$K, x$D, x$V
  ))
  cat(sprintf(
    "  Layer 1 (Granularity): mode = '%s', covariates = %d\n",
    x$granularity$mode, ncol(x$granularity$design$mat)
  ))
  cat(sprintf(
    "  Layer 2 (Dispersion):  mode = '%s', covariates = %d\n",
    x$dispersion$mode, ncol(x$dispersion$design$mat)
  ))
  cat(sprintf(
    "  Convergence: %s in %d iterations (final ELBO = %.2f, per-token = %.4f, %.2fs)\n",
    if (x$convergence$converged) "converged" else "max_em_its reached",
    x$convergence$iterations,
    x$convergence$final_elbo,
    x$convergence$per_token_elbo,
    x$convergence$elapsed_sec
  ))
  invisible(x)
}

#' @export
summary.estm <- function(object, n = 7L, ...) {
  print(object)
  cat("\n--- Topics (Base Entropy H(beta_k) & Top Words) ---\n")
  tw <- top_words(object, n = n)
  props <- colMeans(object$theta)
  for (k in seq_len(object$K)) {
    cat(sprintf(
      "Topic %2d (prop = %.3f, base H = %.2f, sd(lambda) = %.3f):\n",
      k, props[k], object$beta$topic_entropy[k],
      stats::sd(object$granularity$mean[, k])
    ))
    cat("  Prob:", paste(tw$prob[k, ], collapse = ", "), "\n")
    cat("  FREX:", paste(tw$frex[k, ], collapse = ", "), "\n")
  }
  if (nrow(object$granularity$gamma) > 0L) {
    cat("\n--- Layer 1 Granularity Coefficients (gamma) ---\n")
    print(round(object$granularity$gamma, 4L))
  }
  if (length(object$dispersion$delta) > 0L) {
    cat("\n--- Layer 2 Dispersion Coefficients (delta) ---\n")
    print(round(object$dispersion$delta, 4L))
  }
  invisible(object)
}

#' @export
plot.estm <- function(x,
                      type = c("summary", "entropy", "typology", "topic_landscape",
                               "convergence", "granularity", "word_shift"),
                      topics = NULL,
                      n = 5L,
                      engine = c("base", "ggplot2"),
                      ...) {
  type <- match.arg(type)
  engine <- match.arg(engine)
  K <- x$K
  if (is.null(topics)) topics <- seq_len(K)

  if (engine == "ggplot2" && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for engine = 'ggplot2'.")
  }

  if (type == "convergence") {
    df <- data.frame(iteration = seq_along(x$convergence$elbo), elbo = x$convergence$elbo)
    if (engine == "ggplot2") {
      return(
        ggplot2::ggplot(df, ggplot2::aes(x = ggplot2::.data[["iteration"]], y = ggplot2::.data[["elbo"]])) +
          ggplot2::geom_line(color = "#1f77b4", linewidth = 0.8) +
          ggplot2::geom_point(color = "#1f77b4", size = 2) +
          ggplot2::labs(x = "EM Iteration", y = "Total ELBO", title = "ESTM Variational ELBO Convergence") +
          ggplot2::theme_minimal()
      )
    }
    graphics::plot(
      df$iteration, df$elbo, type = "b", pch = 19, col = "#1f77b4",
      xlab = "EM Iteration", ylab = "Total ELBO",
      main = "ESTM Variational ELBO Convergence", ...
    )
    return(invisible(df))
  }

  if (type == "summary") {
    tt <- tidy_topics(x, n_words = n)
    tt <- tt[tt$topic_id %in% topics, , drop = FALSE]
    tt <- tt[order(tt$prevalence), , drop = FALSE]
    tt$label <- paste0("T", tt$topic_id, ": ", tt$top_prob)
    tt$topic_f <- factor(tt$topic, levels = tt$topic)
    if (engine == "ggplot2") {
      return(
        ggplot2::ggplot(tt, ggplot2::aes(x = ggplot2::.data[["prevalence"]], y = ggplot2::.data[["topic_f"]])) +
          ggplot2::geom_col(fill = "#4c78a8", width = 0.65) +
          ggplot2::geom_text(ggplot2::aes(label = ggplot2::.data[["label"]]), hjust = -0.05, size = 3.2) +
          ggplot2::xlim(0, max(tt$prevalence) * 2.2) +
          ggplot2::labs(x = "Expected Topic Proportion", y = NULL, title = "ESTM Expected Topic Proportions") +
          ggplot2::theme_minimal()
      )
    }
    old_mar <- graphics::par("mar")
    on.exit(graphics::par(mar = old_mar))
    graphics::par(mar = c(4.5, 4, 3, 2))
    bp <- graphics::barplot(
      tt$prevalence, horiz = TRUE, xlim = c(0, max(tt$prevalence) * 2.2),
      col = "#4c78a8", border = NA,
      xlab = "Expected Topic Proportion",
      main = "ESTM Expected Topic Proportions", ...
    )
    graphics::text(tt$prevalence + max(tt$prevalence) * 0.03, bp, labels = tt$label, pos = 4, cex = 0.85)
    return(invisible(tt))
  }

  if (type == "entropy" || type == "typology") {
    td <- tidy_documents(x, add_quadrant = TRUE)
    if (type == "typology") {
      med_b <- stats::median(td$between_topic_entropy_norm)
      med_g <- stats::median(td$weighted_granularity)
      if (engine == "ggplot2") {
        return(
          ggplot2::ggplot(
            td,
            ggplot2::aes(
              x = ggplot2::.data[["between_topic_entropy_norm"]],
              y = ggplot2::.data[["weighted_granularity"]],
              color = ggplot2::.data[["quadrant"]]
            )
          ) +
            ggplot2::geom_vline(xintercept = med_b, linetype = "dashed", color = "gray55") +
            ggplot2::geom_hline(yintercept = med_g, linetype = "dashed", color = "gray55") +
            ggplot2::geom_point(alpha = 0.65, size = 1.8) +
            ggplot2::labs(
              x = "Normalized Between-Topic Entropy H(theta_d) / log(K)",
              y = "Topic-Weighted Within-Topic Granularity (lambda)",
              color = "Discourse Archetype",
              title = "ESTM 2x2 Discourse Typology"
            ) +
            ggplot2::theme_minimal()
        )
      }
      pal <- c("#1b9e77", "#7570b3", "#d95f02", "#66a61e")
      cols <- grDevices::adjustcolor(pal[as.integer(td$quadrant)], alpha.f = 0.65)
      graphics::plot(
        td$between_topic_entropy_norm, td$weighted_granularity,
        pch = 19, col = cols,
        xlab = "Normalized Between-Topic Entropy H(theta_d) / log(K)",
        ylab = "Topic-Weighted Within-Topic Granularity (lambda)",
        main = "ESTM 2x2 Discourse Typology", ...
      )
      graphics::abline(v = med_b, h = med_g, lty = 2, col = "gray50")
      return(invisible(td))
    }

    if (engine == "ggplot2") {
      return(
        ggplot2::ggplot(
          td,
          ggplot2::aes(
            x = ggplot2::.data[["between_topic_entropy_norm"]],
            y = ggplot2::.data[["within_topic_entropy_norm"]]
          )
        ) +
          ggplot2::geom_point(alpha = 0.55, color = "#2c7fb8") +
          ggplot2::labs(
            x = "Normalized Between-Topic Entropy H(theta_d) / log(K)",
            y = "Normalized Within-Topic Word Entropy",
            title = "ESTM Document Entropy Map"
          ) +
          ggplot2::theme_minimal()
      )
    }
    graphics::plot(
      td$between_topic_entropy_norm, td$within_topic_entropy_norm,
      pch = 19, col = grDevices::adjustcolor("#2c7fb8", alpha.f = 0.55),
      xlab = "Normalized Between-Topic Entropy H(theta_d) / log(K)",
      ylab = "Normalized Within-Topic Word Entropy",
      main = "ESTM Document Entropy Map", ...
    )
    return(invisible(td))
  }

  if (type == "topic_landscape") {
    tt <- tidy_topics(x, n_words = 3L)
    tt <- tt[tt$topic_id %in% topics, , drop = FALSE]
    if (engine == "ggplot2") {
      return(
        ggplot2::ggplot(
          tt,
          ggplot2::aes(
            x = ggplot2::.data[["prevalence"]],
            y = ggplot2::.data[["base_entropy"]],
            size = ggplot2::.data[["granularity_sd"]],
            label = ggplot2::.data[["topic"]]
          )
        ) +
          ggplot2::geom_point(color = "#4c78a8", alpha = 0.75) +
          ggplot2::geom_text(vjust = -0.9, size = 3.2, show.legend = FALSE) +
          ggplot2::labs(
            x = "Expected Topic Prevalence",
            y = "Baseline Word Entropy H(beta_k)",
            size = "SD(lambda)",
            title = "ESTM Topic Prevalence vs. Specificity Landscape"
          ) +
          ggplot2::theme_minimal()
      )
    }
    cex_sz <- 1.0 + 2.5 * (tt$granularity_sd / max(tt$granularity_sd, 1e-6))
    xr <- range(tt$prevalence)
    yr <- range(tt$base_entropy)
    xpad <- max(diff(xr) * 0.14, 0.02)
    ypad <- max(diff(yr) * 0.14, 0.1)
    graphics::plot(
      tt$prevalence, tt$base_entropy,
      xlim = c(max(0, xr[1L] - xpad), xr[2L] + xpad),
      ylim = c(yr[1L] - ypad, yr[2L] + ypad),
      pch = 19, cex = cex_sz, col = grDevices::adjustcolor("#4c78a8", alpha.f = 0.75),
      xlab = "Expected Topic Prevalence",
      ylab = "Baseline Word Entropy H(beta_k)",
      main = "Topic Prevalence vs. Specificity Landscape", ...
    )
    graphics::text(tt$prevalence, tt$base_entropy, labels = tt$topic, pos = 3, cex = 0.85)
    return(invisible(tt))
  }

  if (type == "word_shift") {
    ws <- tidy_word_shift(x, topic = topics[1L], n = max(as.integer(n), 8L))
    if (engine == "ggplot2") {
      ws$word_f <- factor(ws$word, levels = rev(unique(ws$word)))
      return(
        ggplot2::ggplot(
          ws,
          ggplot2::aes(x = ggplot2::.data[["prob"]], y = ggplot2::.data[["word_f"]])
        ) +
          ggplot2::geom_col(fill = "#2c7fb8") +
          ggplot2::facet_wrap(~ regime, scales = "free_x") +
          ggplot2::labs(
            x = "Word Probability", y = NULL,
            title = sprintf("%s Word Distribution Zoom Across Granularity", ws$topic[1L])
          ) +
          ggplot2::theme_minimal()
      )
    }
    regimes <- unique(ws$regime)
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par))
    graphics::par(mfrow = c(1L, length(regimes)), mar = c(4, 6, 3, 1))
    for (rg in regimes) {
      sub <- ws[ws$regime == rg, , drop = FALSE]
      sub <- sub[rev(seq_len(nrow(sub))), , drop = FALSE]
      graphics::barplot(sub$prob, names.arg = sub$word, horiz = TRUE, las = 1,
                        col = "#2c7fb8", border = NA, xlab = "Prob", main = rg)
    }
    return(invisible(ws))
  }

  if (type == "granularity") {
    lam <- x$granularity$mean[, topics, drop = FALSE]
    if (engine == "ggplot2") {
      df_long <- data.frame(
        topic = rep(colnames(lam), each = nrow(lam)),
        lambda = as.numeric(lam),
        stringsAsFactors = FALSE
      )
      df_long$topic <- factor(df_long$topic, levels = colnames(lam))
      return(
        ggplot2::ggplot(df_long, ggplot2::aes(x = ggplot2::.data[["topic"]], y = ggplot2::.data[["lambda"]])) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray45") +
          ggplot2::geom_boxplot(fill = "#72b7b2", color = "#2c5f5d", outlier.alpha = 0.4) +
          ggplot2::labs(x = NULL, y = "Log-Granularity (lambda)",
                        title = "Document-Level Within-Topic Granularity Distribution") +
          ggplot2::theme_minimal()
      )
    }
    graphics::boxplot(
      lam, col = "#72b7b2", border = "#2c5f5d",
      ylab = expression(hat(lambda)[dk] ~ "(log-granularity)"),
      main = "Document-Level Within-Topic Granularity Distribution", ...
    )
    graphics::abline(h = 0, lty = 2, col = "gray40")
    return(invisible(lam))
  }
}

#' Out-of-Sample Variational Inference for New Documents
#'
#' Performs out-of-sample variational inference on new documents holding all
#' global parameters (\eqn{\beta_k, \Sigma, \sigma^2_{\lambda,k}, \sigma^2_\omega})
#' fixed from the trained \code{"estm"} model. By default (\code{use_covariates = FALSE}),
#' inference relies solely on the text of \code{newdata} under neutral corpus-baseline priors.
#'
#' @param object A fitted \code{"estm"} model.
#' @param newdata New document-term matrix or \code{estm_corpus}.
#' @param data Optional \code{data.frame} of covariates for \code{newdata}
#'   (only used when \code{use_covariates = TRUE}).
#' @param use_covariates Logical; if \code{FALSE} (default), uses corpus-baseline
#'   priors for text-only posterior inference.
#' @param store_nu Logical; whether to return full \code{eta} posterior covariance arrays.
#' @param ... Unused.
#'
#' @return A list containing out-of-sample \code{theta}, \code{eta},
#'   \code{granularity} (\code{mean}, \code{var}, \code{tau}, \code{entropy}),
#'   \code{dispersion} (\code{mean}, \code{var}, \code{scale}),
#'   \code{doc_topic_entropy}, and \code{elbo}.
#' @export
predict.estm <- function(object, newdata, data = NULL, use_covariates = FALSE,
                         store_nu = FALSE, ...) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")

  corpus_new <- .align_new_corpus(newdata, object$vocab)
  D_new <- corpus_new$D
  K <- object$K
  K1 <- K - 1L

  # Prior means for new documents
  if (isTRUE(use_covariates) && !is.null(data)) {
    # Prevalence prior
    X_des <- object$prevalence$design
    if (!is.null(X_des$terms)) {
      X_new <- stats::model.matrix(stats::delete.response(X_des$terms), data = data, xlev = X_des$xlevels)
      mu_eta_new <- X_new %*% object$prevalence$gamma
    } else {
      mu_eta_new <- matrix(rep(colMeans(object$prevalence$mu), each = D_new), nrow = D_new, ncol = K1)
    }

    # Granularity prior
    Z_des <- object$granularity$design
    if (Z_des$has_covariates && !is.null(Z_des$terms)) {
      Z_raw <- stats::model.matrix(stats::delete.response(Z_des$terms), data = data, xlev = Z_des$xlevels)
      Z_raw <- Z_raw[, Z_des$colnames, drop = FALSE]
      Z_new <- sweep(Z_raw, 2L, Z_des$col_means, "-")
      m_lam_new <- Z_new %*% object$granularity$gamma
    } else {
      m_lam_new <- matrix(0.0, nrow = D_new, ncol = K)
    }

    # Dispersion prior
    W_des <- object$dispersion$design
    if (W_des$has_covariates && !is.null(W_des$terms)) {
      W_raw <- stats::model.matrix(stats::delete.response(W_des$terms), data = data, xlev = W_des$xlevels)
      W_raw <- W_raw[, W_des$colnames, drop = FALSE]
      W_new <- sweep(W_raw, 2L, W_des$col_means, "-")
      m_om_new <- as.numeric(W_new %*% object$dispersion$delta)
    } else {
      m_om_new <- rep(0.0, D_new)
    }
  } else {
    # Text-only corpus-baseline priors
    mu_base <- colMeans(object$prevalence$mu)
    mu_eta_new <- matrix(rep(mu_base, each = D_new), nrow = D_new, ncol = K1)
    m_lam_new <- matrix(0.0, nrow = D_new, ncol = K)
    m_om_new <- rep(0.0, D_new)
  }

  gran_flag <- if (object$granularity$mode == "none") 0L else 1L
  disp_flag <- if (object$dispersion$mode == "none") {
    0L
  } else if (object$dispersion$mode == "latent") {
    1L
  } else {
    if (isTRUE(use_covariates)) 2L else 0L
  }

  ctrl <- object$control
  ctrl_vec <- as.numeric(c(
    gran_flag,
    disp_flag,
    max(3L, ctrl$estep_inner_passes),
    ctrl$eta_maxit,
    ctrl$eta_tol,
    ctrl$lambda_bounds[1L],
    ctrl$lambda_bounds[2L],
    ctrl$omega_bounds[1L],
    ctrl$omega_bounds[2L],
    as.integer(isTRUE(store_nu))
  ))

  es <- .Call(
    "estm_estep_cpp",
    corpus_new$doc_ptr,
    corpus_new$doc_words,
    corpus_new$doc_counts,
    object$beta$logbeta,
    mu_eta_new,
    object$prevalence$siginv,
    as.numeric(object$prevalence$logdet_sigma),
    mu_eta_new,
    m_lam_new,
    m_lam_new,
    object$granularity$prior_var,
    m_om_new,
    m_om_new,
    as.numeric(object$dispersion$prior_var),
    ctrl_vec,
    PACKAGE = "ESTM"
  )

  H_dk <- .Call("estm_compute_entropy_cpp", object$beta$logbeta, es$lambda, PACKAGE = "ESTM")
  doc_topic_ent <- as.numeric(-rowSums(es$theta * log(pmax(es$theta, 1e-300))))

  tnames <- paste0("Topic", seq_len(K))
  rownames(es$theta) <- rownames(es$lambda) <- rownames(es$lambda_var) <- rownames(H_dk) <- corpus_new$docnames
  colnames(es$theta) <- colnames(es$lambda) <- colnames(es$lambda_var) <- colnames(H_dk) <- tnames
  names(es$omega) <- names(es$omega_var) <- names(doc_topic_ent) <- corpus_new$docnames

  list(
    theta = es$theta,
    eta = es$eta,
    granularity = list(
      mean = es$lambda,
      var = es$lambda_var,
      tau = exp(es$lambda),
      entropy = H_dk
    ),
    dispersion = list(
      mean = es$omega,
      var = es$omega_var,
      scale = exp(es$omega)
    ),
    doc_topic_entropy = doc_topic_ent,
    elbo = es$elbo,
    total_elbo = sum(es$elbo)
  )
}
