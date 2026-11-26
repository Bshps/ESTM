#' Top Words per Topic (Probability, FREX, Lift, and Score)
#'
#' Extracts the highest-ranking vocabulary terms for each topic using four
#' complementary criteria: highest base probability, FREX (harmonic mean of
#' frequency and exclusivity), Lift (ratio to corpus frequency), and Score.
#'
#' @param object A fitted \code{"estm"} model.
#' @param n Number of top words per topic (default 7).
#' @param frex_weight Weight on exclusivity in FREX (\code{0 < w < 1}, default 0.5).
#'
#' @return A list with character matrices \code{prob}, \code{frex}, \code{lift},
#'   and \code{score} (each \code{K x n}).
#' @export
top_words <- function(object, n = 7L, frex_weight = 0.5) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  K <- object$K
  V <- object$V
  n <- min(as.integer(n), V)
  vocab <- object$vocab
  beta <- object$beta$prob
  logbeta <- object$beta$logbeta

  # Highest probability
  prob_mat <- t(apply(beta, 1L, function(r) vocab[order(r, decreasing = TRUE)[seq_len(n)]]))

  # Exclusivity: beta_{k,v} / sum_j beta_{j,v}
  col_s <- colSums(beta)
  excl <- sweep(beta, 2L, pmax(col_s, 1e-30), "/")

  # ECDF ranks across vocabulary for each topic
  ecdf_row <- function(mat) {
    t(apply(mat, 1L, function(r) rank(r, ties.method = "average") / length(r)))
  }
  r_freq <- ecdf_row(beta)
  r_excl <- ecdf_row(excl)
  frex_val <- 1.0 / (frex_weight / r_excl + (1.0 - frex_weight) / r_freq)
  frex_mat <- t(apply(frex_val, 1L, function(r) vocab[order(r, decreasing = TRUE)[seq_len(n)]]))

  # Lift: beta_{k,v} / mean_word_prob
  word_freq <- colSums(object$beta$word_counts) + 1e-6
  word_freq <- word_freq / sum(word_freq)
  lift_val <- sweep(beta, 2L, word_freq, "/")
  lift_mat <- t(apply(lift_val, 1L, function(r) vocab[order(r, decreasing = TRUE)[seq_len(n)]]))

  # Score: beta_{k,v} * (log(beta_{k,v}) - mean_j log(beta_{j,v}))
  mean_lb <- colMeans(logbeta)
  score_val <- beta * sweep(logbeta, 2L, mean_lb, "-")
  score_mat <- t(apply(score_val, 1L, function(r) vocab[order(r, decreasing = TRUE)[seq_len(n)]]))

  tnames <- paste0("Topic", seq_len(K))
  rownames(prob_mat) <- rownames(frex_mat) <- rownames(lift_mat) <- rownames(score_mat) <- tnames
  colnames(prob_mat) <- colnames(frex_mat) <- colnames(lift_mat) <- colnames(score_mat) <- paste0("W", seq_len(n))

  list(prob = prob_mat, frex = frex_mat, lift = lift_mat, score = score_mat)
}

#' Document-Level Entropy Summary
#'
#' Summarizes both entropy layers for every document in a fitted \code{"estm"}
#' model: between-topic entropy \eqn{H(\theta_d)}, latent dispersion
#' \eqn{\hat{\omega}_d}, topic-weighted within-topic word entropy
#' \eqn{\sum_k \theta_{d,k} H_{d,k}}, and topic-weighted granularity
#' \eqn{\sum_k \theta_{d,k} \hat{\lambda}_{d,k}}.
#'
#' @param object A fitted \code{"estm"} model.
#' @param normalized Logical; also include normalized entropy in \code{[0, 1]}
#'   divided by \eqn{\log K} and \eqn{\log V} (default \code{TRUE}).
#'
#' @return A \code{data.frame} with one row per document.
#' @export
doc_entropy <- function(object, normalized = TRUE) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  theta <- object$theta
  H_dk <- object$granularity$entropy
  lam_dk <- object$granularity$mean

  within_entropy <- rowSums(theta * H_dk)
  within_granularity <- rowSums(theta * lam_dk)
  between_entropy <- object$doc_topic_entropy

  df <- data.frame(
    doc = object$docnames,
    between_topic_entropy = between_entropy,
    dispersion_omega = object$dispersion$mean,
    dispersion_scale = object$dispersion$scale,
    within_topic_entropy = within_entropy,
    weighted_granularity = within_granularity,
    stringsAsFactors = FALSE
  )
  if (normalized) {
    df$between_topic_entropy_norm <- between_entropy / log(object$K)
    df$within_topic_entropy_norm <- within_entropy / log(object$V)
  }
  rownames(df) <- NULL
  df
}

#' Semantic Coherence per Topic
#'
#' Computes Mimno et al. (2011) semantic coherence on the top \code{M} most
#' probable words of each topic given the corpus document-term matrix.
#'
#' @param object A fitted \code{"estm"} model.
#' @param documents Document-term matrix or \code{estm_corpus}.
#' @param M Number of top words per topic (default 10).
#'
#' @return Named numeric vector of length \code{K}.
#' @export
topic_coherence <- function(object, documents, M = 10L) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  corpus <- .align_new_corpus(documents, object$vocab)
  B <- (corpus$dtm > 0) * 1.0 # binary doc-term occurrence matrix (D x V)

  K <- object$K
  M <- min(as.integer(M), object$V)
  beta <- object$beta$prob
  coh <- numeric(K)

  for (k in seq_len(K)) {
    top_idx <- order(beta[k, ], decreasing = TRUE)[seq_len(M)]
    B_sub <- as.matrix(B[, top_idx, drop = FALSE])
    co_mat <- crossprod(B_sub)
    df_vec <- diag(co_mat)
    val <- 0.0
    for (i in 2L:M) {
      for (j in seq_len(i - 1L)) {
        val <- val + log((co_mat[i, j] + 1.0) / max(df_vec[j], 1.0))
      }
    }
    coh[k] <- val
  }
  names(coh) <- paste0("Topic", seq_len(K))
  coh
}

#' Topic Exclusivity Score
#'
#' Computes mean FREX exclusivity across the top \code{M} words of each topic.
#'
#' @param object A fitted \code{"estm"} model.
#' @param M Number of top words per topic (default 10).
#' @param frex_weight Weight on exclusivity (default 0.7).
#'
#' @return Named numeric vector of length \code{K}.
#' @export
exclusivity <- function(object, M = 10L, frex_weight = 0.7) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  beta <- object$beta$prob
  K <- object$K
  M <- min(as.integer(M), object$V)

  col_s <- colSums(beta)
  excl <- sweep(beta, 2L, pmax(col_s, 1e-30), "/")
  r_freq <- t(apply(beta, 1L, function(r) rank(r, ties.method = "average") / length(r)))
  r_excl <- t(apply(excl, 1L, function(r) rank(r, ties.method = "average") / length(r)))
  frex_val <- 1.0 / (frex_weight / r_excl + (1.0 - frex_weight) / r_freq)

  out <- numeric(K)
  for (k in seq_len(K)) {
    top_idx <- order(frex_val[k, ], decreasing = TRUE)[seq_len(M)]
    out[k] <- mean(frex_val[k, top_idx])
  }
  names(out) <- paste0("Topic", seq_len(K))
  out
}
