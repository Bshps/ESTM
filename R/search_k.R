#' Construct a Token-Level Held-Out Document Split for ESTM
#'
#' Creates a reproducible held-out evaluation split by randomly holding out
#' \code{proportion} of word tokens from \code{N} documents. Models trained on
#' \code{train_dtm} can then be evaluated on the unobserved token halves in
#' \code{missing_dtm} without vocabulary mismatch.
#'
#' @param documents Document-term matrix or \code{estm_corpus}.
#' @param vocab Optional character vector of vocabulary terms.
#' @param N Number of documents from which to hold out tokens. Defaults to
#'   \code{max(10L, min(500L, floor(0.15 * D)))}.
#' @param proportion Fraction of tokens held out per selected document (default 0.5).
#' @param seed Optional random seed.
#'
#' @return An object of class \code{"estm_heldout"} containing
#'   \code{train_dtm}, \code{missing_dtm}, \code{heldout_idx}, and \code{vocab}.
#' @export
make_heldout <- function(documents, vocab = NULL, N = NULL, proportion = 0.5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (!is.numeric(proportion) || length(proportion) != 1L || proportion <= 0 || proportion >= 1) {
    stop("proportion must be strictly between 0 and 1.")
  }

  corpus <- as_estm_corpus(documents, vocab = vocab)
  D <- corpus$D
  V <- corpus$V
  dtm <- corpus$dtm
  doc_len <- corpus$doc_lengths

  eligible <- which(doc_len >= 4)
  if (length(eligible) < 2L) {
    stop("At least 2 documents with >= 4 tokens are required to construct a held-out split.")
  }
  if (is.null(N)) {
    N <- max(10L, min(500L, floor(0.15 * D)))
  }
  N <- min(as.integer(N), length(eligible))
  ho_idx <- sort(sample(eligible, size = N, replace = FALSE))

  # Extract CSR for fast token-level splitting
  dtm_t <- methods::as(Matrix::t(dtm), "dgCMatrix")
  p_vec <- dtm_t@p
  i_vec <- dtm_t@i + 1L
  x_vec <- dtm_t@x

  tr_i <- vector("list", D)
  tr_j <- vector("list", D)
  tr_x <- vector("list", D)

  ho_i <- vector("list", N)
  ho_j <- vector("list", N)
  ho_x <- vector("list", N)

  is_ho <- logical(D)
  is_ho[ho_idx] <- TRUE
  ho_pos <- integer(D)
  ho_pos[ho_idx] <- seq_len(N)

  for (d in seq_len(D)) {
    s <- p_vec[d] + 1L
    e <- p_vec[d + 1L]
    if (e < s) next
    words_d <- i_vec[s:e]
    counts_d <- as.integer(round(x_vec[s:e]))
    if (!is_ho[d]) {
      tr_i[[d]] <- rep.int(d, length(words_d))
      tr_j[[d]] <- words_d
      tr_x[[d]] <- counts_d
    } else {
      # Exact token-level random split without replacement
      tokens <- rep(words_d, times = counts_d)
      n_tot <- length(tokens)
      n_miss <- max(1L, min(n_tot - 1L, as.integer(floor(proportion * n_tot))))
      miss_sel <- sample.int(n_tot, size = n_miss, replace = FALSE)
      keep_flag <- rep(TRUE, n_tot)
      keep_flag[miss_sel] <- FALSE

      t_tr <- tabulate(tokens[keep_flag], nbins = V)
      t_ho <- tabulate(tokens[!keep_flag], nbins = V)
      nz_tr <- which(t_tr > 0L)
      nz_ho <- which(t_ho > 0L)

      tr_i[[d]] <- rep.int(d, length(nz_tr))
      tr_j[[d]] <- nz_tr
      tr_x[[d]] <- t_tr[nz_tr]

      hp <- ho_pos[d]
      ho_i[[hp]] <- rep.int(hp, length(nz_ho))
      ho_j[[hp]] <- nz_ho
      ho_x[[hp]] <- t_ho[nz_ho]
    }
  }

  train_dtm <- Matrix::sparseMatrix(
    i = unlist(tr_i, use.names = FALSE),
    j = unlist(tr_j, use.names = FALSE),
    x = as.numeric(unlist(tr_x, use.names = FALSE)),
    dims = c(D, V),
    dimnames = list(corpus$docnames, corpus$vocab)
  )
  train_dtm <- methods::as(train_dtm, "dgCMatrix")

  missing_dtm <- Matrix::sparseMatrix(
    i = unlist(ho_i, use.names = FALSE),
    j = unlist(ho_j, use.names = FALSE),
    x = as.numeric(unlist(ho_x, use.names = FALSE)),
    dims = c(N, V),
    dimnames = list(corpus$docnames[ho_idx], corpus$vocab)
  )
  missing_dtm <- methods::as(missing_dtm, "dgCMatrix")

  # Ensure all retained vocabulary terms appear at least once in train_dtm
  keep_v <- Matrix::colSums(train_dtm) > 0
  if (!all(keep_v)) {
    train_dtm <- train_dtm[, keep_v, drop = FALSE]
    missing_dtm <- missing_dtm[, keep_v, drop = FALSE]
  }

  structure(
    list(
      train_dtm = train_dtm,
      missing_dtm = missing_dtm,
      heldout_idx = ho_idx,
      vocab = colnames(train_dtm),
      proportion = proportion,
      N_heldout = N
    ),
    class = "estm_heldout"
  )
}

#' Model Selection Across Candidate Topic Counts (K) for ESTM
#'
#' Evaluates a sequence of candidate topic numbers \code{K} for the ESTM using a shared token-level held-out split, reporting held-out
#' log-likelihood, semantic coherence, exclusivity, residual deviance,
#' granularity signal-to-noise ratio (\eqn{\mathrm{SNR}_\lambda}), and
#' document-topic entropy / effective topic counts.
#'
#' @param documents Document-term matrix or \code{estm_corpus}.
#' @param K Integer vector of candidate topic numbers (each \code{>= 2}).
#' @param prevalence Optional prevalence formula or matrix.
#' @param granularity Optional granularity formula or matrix.
#' @param dispersion Optional dispersion formula or matrix.
#' @param data Optional covariate \code{data.frame}.
#' @param vocab Optional character vector of vocabulary terms.
#' @param granularity_mode Either \code{"latent"} or \code{"none"}.
#' @param dispersion_mode One of \code{"latent"}, \code{"covariate"}, or \code{"none"}.
#' @param heldout Optional pre-built \code{"estm_heldout"} object from
#'   \code{\link{make_heldout}}. If \code{NULL}, one is created automatically.
#' @param heldout_prop Fraction of tokens held out per held-out document (default 0.5).
#' @param heldout_n Number of held-out documents (default automatic).
#' @param M Number of top words used for semantic coherence and exclusivity (default 10).
#' @param init Initialization method passed to \code{\link{estm}} (default \code{"spectral"}).
#' @param max_em_its Maximum EM iterations per candidate \code{K} (default 100).
#' @param em_tol Relative ELBO tolerance (default \code{1e-4}).
#' @param seed Optional random seed.
#' @param verbose Logical; print progress per \code{K}.
#' @param control Named list of control options passed to \code{\link{estm}}.
#'
#' @return An object of class \code{"estm_search_k"} with \code{results}
#'   (\code{data.frame}), \code{heldout_info}, and \code{call}.
#' @export
search_k <- function(documents,
                     K,
                     prevalence = NULL,
                     granularity = NULL,
                     dispersion = NULL,
                     data = NULL,
                     vocab = NULL,
                     granularity_mode = c("latent", "none"),
                     dispersion_mode = c("latent", "covariate", "none"),
                     heldout = NULL,
                     heldout_prop = 0.5,
                     heldout_n = NULL,
                     M = 10L,
                     init = "spectral",
                     max_em_its = 100L,
                     em_tol = 1e-4,
                     seed = NULL,
                     verbose = TRUE,
                     control = list()) {

  granularity_mode <- match.arg(granularity_mode)
  dispersion_mode <- match.arg(dispersion_mode)

  K <- sort(unique(as.integer(K)))
  if (length(K) < 1L || any(is.na(K)) || any(K < 2L)) {
    stop("K must be a vector of integers >= 2.")
  }

  if (is.null(heldout)) {
    ho <- make_heldout(documents, vocab = vocab, N = heldout_n,
                       proportion = heldout_prop, seed = seed)
  } else {
    if (!inherits(heldout, "estm_heldout")) {
      stop("heldout must be an 'estm_heldout' object created by make_heldout().")
    }
    ho <- heldout
  }

  train_corpus <- as_estm_corpus(ho$train_dtm)
  miss_corpus <- .dgc_to_estm_corpus(ho$missing_dtm)

  n_k <- length(K)
  res_df <- data.frame(
    K = K,
    heldout_ll = rep(NA_real_, n_k),
    coherence = rep(NA_real_, n_k),
    exclusivity = rep(NA_real_, n_k),
    residual_dev = rep(NA_real_, n_k),
    granularity_snr = rep(NA_real_, n_k),
    mean_doc_entropy = rep(NA_real_, n_k),
    mean_doc_entropy_norm = rep(NA_real_, n_k),
    eff_topics = rep(NA_real_, n_k),
    mean_topic_entropy = rep(NA_real_, n_k),
    elbo_per_token = rep(NA_real_, n_k),
    iterations = rep(NA_integer_, n_k),
    converged = rep(NA, n_k),
    elapsed_sec = rep(NA_real_, n_k)
  )

  for (idx in seq_along(K)) {
    k_val <- K[idx]
    if (verbose) message(sprintf("[search_k] Fitting ESTM with K = %d (%d/%d)...", k_val, idx, n_k))
    fit_k <- estm(
      documents = train_corpus,
      K = k_val,
      prevalence = prevalence,
      granularity = granularity,
      dispersion = dispersion,
      data = data,
      granularity_mode = granularity_mode,
      dispersion_mode = dispersion_mode,
      init = init,
      max_em_its = max_em_its,
      em_tol = em_tol,
      seed = seed,
      verbose = FALSE,
      control = control
    )

    # 1) Exact held-out log-likelihood on missing halves using inferred (theta, lambda)
    ho_theta <- fit_k$theta[ho$heldout_idx, , drop = FALSE]
    ho_lam <- fit_k$granularity$mean[ho$heldout_idx, , drop = FALSE]
    ho_diag <- .Call(
      "estm_eval_diagnostics_cpp",
      miss_corpus$doc_ptr, miss_corpus$doc_words, miss_corpus$doc_counts,
      fit_k$beta$logbeta, ho_theta, ho_lam,
      PACKAGE = "ESTM"
    )
    res_df$heldout_ll[idx] <- ho_diag[1L] / max(ho_diag[3L], 1.0)

    # 2) Residual multinomial deviance per token on training corpus
    tr_diag <- .Call(
      "estm_eval_diagnostics_cpp",
      train_corpus$doc_ptr, train_corpus$doc_words, train_corpus$doc_counts,
      fit_k$beta$logbeta, fit_k$theta, fit_k$granularity$mean,
      PACKAGE = "ESTM"
    )
    res_df$residual_dev[idx] <- tr_diag[2L] / max(tr_diag[3L], 1.0)

    # 3) Semantic coherence & exclusivity
    res_df$coherence[idx] <- mean(topic_coherence(fit_k, train_corpus, M = M))
    res_df$exclusivity[idx] <- mean(exclusivity(fit_k, M = M))

    # 4) Granularity signal-to-noise ratio (Bayesian reliability: 1 - E[v_dk]/sigma^2_k)
    if (granularity_mode == "latent") {
      post_v_mean <- colMeans(fit_k$granularity$var)
      prior_v <- pmax(fit_k$granularity$prior_var, 1e-8)
      snr_k <- pmax(0.0, pmin(1.0, 1.0 - post_v_mean / prior_v))
      res_df$granularity_snr[idx] <- mean(snr_k)
    }

    # 5) Document-level entropy profile
    h_doc <- fit_k$doc_topic_entropy
    res_df$mean_doc_entropy[idx] <- mean(h_doc)
    res_df$mean_doc_entropy_norm[idx] <- mean(h_doc) / log(k_val)
    res_df$eff_topics[idx] <- mean(exp(h_doc))
    res_df$mean_topic_entropy[idx] <- mean(fit_k$beta$topic_entropy)

    # 6) Convergence stats
    res_df$elbo_per_token[idx] <- fit_k$convergence$per_token_elbo
    res_df$iterations[idx] <- fit_k$convergence$iterations
    res_df$converged[idx] <- fit_k$convergence$converged
    res_df$elapsed_sec[idx] <- fit_k$convergence$elapsed_sec
  }

  structure(
    list(
      results = res_df,
      heldout_info = list(N_heldout = ho$N_heldout, proportion = ho$proportion,
                          heldout_tokens = sum(ho$missing_dtm)),
      granularity_mode = granularity_mode,
      dispersion_mode = dispersion_mode,
      call = match.call()
    ),
    class = "estm_search_k"
  )
}

#' @export
print.estm_search_k <- function(x, ...) {
  cat(sprintf(
    "ESTM Model Selection (search_k): %d candidates, held-out docs = %d (%d tokens)\n",
    nrow(x$results), x$heldout_info$N_heldout, as.integer(x$heldout_info$heldout_tokens)
  ))
  show_cols <- c("K", "heldout_ll", "coherence", "exclusivity", "residual_dev",
                 "granularity_snr", "eff_topics", "mean_doc_entropy_norm")
  df <- x$results[, show_cols, drop = FALSE]
  df[, -1L] <- lapply(df[, -1L, drop = FALSE], function(v) round(v, 4L))
  print(df, row.names = FALSE)
  invisible(x)
}

#' @export
plot.estm_search_k <- function(x, ...) {
  r <- x$results
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par))
  graphics::par(mfrow = c(2L, 3L), mar = c(4.2, 4.2, 2.8, 1.2))

  plot_panel <- function(y, ylab, main, col = "#1f77b4") {
    if (all(is.na(y))) {
      graphics::plot.new()
      graphics::text(0.5, 0.5, "Not applicable\n(mode = 'none')")
      return()
    }
    graphics::plot(r$K, y, type = "b", pch = 19, lwd = 2, col = col,
                   xlab = "Number of Topics (K)", ylab = ylab, main = main, ...)
  }

  plot_panel(r$heldout_ll, "Per-token Log-Likelihood", "Held-out Likelihood (Higher Better)", "#1f77b4")
  plot_panel(r$coherence, "Mean Coherence", "Semantic Coherence (Higher Better)", "#2ca02c")
  plot_panel(r$exclusivity, "Mean Exclusivity", "Topic Exclusivity (Higher Better)", "#9467bd")
  plot_panel(r$residual_dev, "Deviance / Token", "Residual Deviance (Lower Better)", "#d62728")
  plot_panel(r$granularity_snr, "Granularity SNR [0, 1]", "Within-Topic Granularity Reliability", "#ff7f0e")
  plot_panel(r$eff_topics, "Mean exp(H(theta_d))", "Effective Topics per Document", "#17becf")

  invisible(r)
}
