#' Clean-room topic initialization for ESTM
#' Supports spectral anchor-word recovery, spherical k-means++, random, and custom beta.
#' @keywords internal
.init_estm_beta <- function(corpus, K, init = c("spectral", "kmeans", "random", "custom"),
                            custom_beta = NULL, max_vocab = 2500L, seed = NULL, verbose = TRUE) {
  init <- match.arg(init)
  if (!is.null(seed)) set.seed(seed)

  D <- corpus$D
  V <- corpus$V
  dtm <- corpus$dtm

  if (init == "custom") {
    if (is.null(custom_beta) || !is.matrix(custom_beta)) {
      stop("init = 'custom' requires a numeric K x V matrix in control$custom_beta.")
    }
    if (nrow(custom_beta) != K || ncol(custom_beta) != V) {
      stop("custom_beta must have dimensions K x V (", K, " x ", V, ").")
    }
    if (any(custom_beta < 0) || any(!is.finite(custom_beta))) {
      stop("custom_beta must contain finite non-negative entries.")
    }
    beta <- custom_beta + 1e-8
    beta <- beta / rowSums(beta)
    return(beta)
  }

  if (init == "random") {
    if (verbose) message("Initializing ESTM with random Dirichlet perturbation...")
    base_freq <- as.numeric(Matrix::colSums(dtm)) + 1.0
    base_freq <- base_freq / sum(base_freq)
    beta <- matrix(0, nrow = K, ncol = V)
    for (k in seq_len(K)) {
      g <- stats::rgamma(V, shape = 0.5 + 5.0 * base_freq, rate = 1.0)
      beta[k, ] <- g / sum(g)
    }
    return(beta)
  }

  if (init == "kmeans") {
    if (verbose) message("Initializing ESTM with spherical k-means++...")
    return(.init_spherical_kmeans(dtm, K))
  }

  # Default: Spectral Anchor-Word Initialization (Arora et al., 2013; clean-room implementation)
  if (verbose) message("Initializing ESTM with spectral anchor-word decomposition...")
  beta <- tryCatch(
    .init_spectral_anchors(dtm, K, max_vocab = max_vocab),
    error = function(e) {
      if (verbose) message("Spectral initialization fell back to spherical k-means++ (", conditionMessage(e), ").")
      .init_spherical_kmeans(dtm, K)
    }
  )
  beta
}

#' Clean-room unbiased co-occurrence + randomized SVD + Successive Projection Algorithm
#' @keywords internal
.init_spectral_anchors <- function(dtm, K, max_vocab = 2500L) {
  D <- nrow(dtm)
  V <- ncol(dtm)

  doc_len <- as.numeric(Matrix::rowSums(dtm))
  valid_d <- which(doc_len >= 2)
  if (length(valid_d) < K) {
    stop("Too few documents with >= 2 tokens for spectral co-occurrence.")
  }

  dtm_v <- dtm[valid_d, , drop = FALSE]
  len_v <- doc_len[valid_d]

  # Subset to top max_vocab frequent terms for the Gram matrix if V is large
  tf_all <- as.numeric(Matrix::colSums(dtm_v))
  if (V > max_vocab) {
    top_idx <- order(tf_all, decreasing = TRUE)[seq_len(max_vocab)]
    top_idx <- sort(top_idx)
  } else {
    top_idx <- seq_len(V)
  }
  V0 <- length(top_idx)
  if (V0 < K) stop("Active vocabulary smaller than K.")

  X_sub <- dtm_v[, top_idx, drop = FALSE]
  w_doc <- 1.0 / (len_v * (len_v - 1.0))

  # Unbiased co-occurrence Q = (1/D_valid) * (X^T diag(w) X - diag(X^T w))
  Xw <- X_sub * sqrt(w_doc)
  Q <- as.matrix(Matrix::crossprod(Xw))
  diag_corr <- as.numeric(Matrix::crossprod(X_sub, w_doc))
  diag(Q) <- diag(Q) - diag_corr
  Q[Q < 0] <- 0
  Q <- Q / length(valid_d)

  row_mass <- rowSums(Q)
  pos_rows <- row_mass > 1e-12
  if (sum(pos_rows) < K) stop("Insufficient co-occurring terms for spectral recovery.")

  # Row-normalized transition matrix Qbar[i, j] = P(w2 = j | w1 = i)
  Qbar <- matrix(0, nrow = V0, ncol = V0)
  Qbar[pos_rows, ] <- Q[pos_rows, , drop = FALSE] / row_mass[pos_rows]

  # Randomized low-rank projection to rank r
  r <- min(K + 6L, sum(pos_rows) - 1L, V0)
  r <- max(r, K)
  Omega <- matrix(stats::rnorm(V0 * r), nrow = V0, ncol = r)
  Y <- Qbar %*% Omega
  qr_Y <- qr(Y)
  U_basis <- qr.Q(qr_Y)
  # Projected rows in R^r (each row v has coordinates Z_proj[v, ])
  Z_proj <- Qbar %*% (t(Qbar) %*% U_basis)
  # Normalize projected space by QR for numerical conditioning
  sv <- svd(Z_proj, nu = min(K, ncol(Z_proj)), nv = 0L)
  P_emb <- sv$u %*% diag(sv$d[seq_len(ncol(sv$u))], nrow = ncol(sv$u))

  # Successive Projection Algorithm (SPA) to find K anchor words
  anchors <- integer(K)
  R_mat <- P_emb
  # Mask out zero-mass rows
  R_mat[!pos_rows, ] <- 0
  for (k in seq_len(K)) {
    norms <- rowSums(R_mat^2)
    if (k > 1L) norms[anchors[seq_len(k - 1L)]] <- -1
    a_k <- which.max(norms)
    anchors[k] <- a_k
    u_vec <- R_mat[a_k, ]
    u_norm2 <- sum(u_vec^2)
    if (u_norm2 > 1e-14) {
      proj <- as.numeric(R_mat %*% u_vec) / u_norm2
      R_mat <- R_mat - outer(proj, u_vec)
    }
  }

  # Recover P(topic k | word v) for each v in 1..V0 via exponentiated gradient
  # minimizing || Qbar[v, ] - sum_k c_{v,k} Qbar[anchor_k, ] ||^2 over simplex
  A_mat <- Qbar[anchors, , drop = FALSE] # K x V0
  AAt <- tcrossprod(A_mat)              # K x K
  AQ <- tcrossprod(A_mat, Qbar)         # K x V0

  C_mat <- matrix(1.0 / K, nrow = K, ncol = V0)
  L_lip <- max(eigen(AAt, symmetric = TRUE, only.values = TRUE)$values, 1e-6)
  step <- 0.5 / L_lip
  for (it in seq_len(40L)) {
    grad <- AAt %*% C_mat - AQ
    C_new <- C_mat * exp(-step * grad)
    cs <- colSums(C_new)
    cs[cs <= 1e-30] <- 1.0
    C_mat <- sweep(C_new, 2L, cs, "/")
  }

  # Bayes' rule: P(w | k) proportional to P(k | w) * P(w)
  p_w <- row_mass / sum(row_mass)
  beta_sub <- sweep(C_mat, 2L, p_w, "*") # K x V0
  beta_sub <- beta_sub + 1e-5 / V0
  beta_sub <- beta_sub / rowSums(beta_sub)

  if (V0 == V) {
    return(beta_sub)
  }

  # Extend to full vocabulary V by soft document projection
  doc_topic <- as.matrix(X_sub %*% t(beta_sub))
  doc_topic <- doc_topic + 1e-6
  doc_topic <- doc_topic / rowSums(doc_topic)
  beta_full <- as.matrix(Matrix::crossprod(doc_topic, dtm_v)) # K x V
  beta_full <- beta_full + 1e-4
  beta_full <- beta_full / rowSums(beta_full)
  beta_full
}

#' Spherical k-means++ fallback / explicit initializer
#' @keywords internal
.init_spherical_kmeans <- function(dtm, K) {
  D <- nrow(dtm)
  V <- ncol(dtm)

  # TF-IDF weighting + L2 normalization
  df <- as.numeric(Matrix::colSums(dtm > 0))
  idf <- log((D + 1.0) / (df + 1.0)) + 1.0
  X_tfidf <- dtm %*% Matrix::Diagonal(x = idf)
  row_norms <- sqrt(as.numeric(Matrix::rowSums(X_tfidf^2)))
  row_norms[row_norms < 1e-12] <- 1.0
  X_norm <- Matrix::Diagonal(x = 1.0 / row_norms) %*% X_tfidf

  # K-means++ seeding (using cosine distance 1 - dot)
  centers <- matrix(0, nrow = K, ncol = V)
  c1 <- sample.int(D, 1L)
  centers[1L, ] <- as.numeric(X_norm[c1, ])
  min_dist <- rep(Inf, D)

  for (k in seq_len(K)) {
    if (k > 1L) {
      probs <- pmax(min_dist, 0)
      if (sum(probs) <= 1e-12) probs <- rep(1.0, D)
      ck <- sample.int(D, 1L, prob = probs)
      centers[k, ] <- as.numeric(X_norm[ck, ])
    }
    sim <- as.numeric(X_norm %*% centers[k, ])
    dist_k <- pmax(0, 1.0 - sim)
    min_dist <- pmin(min_dist, dist_k)
  }

  # 10 iterations of spherical k-means
  assign <- integer(D)
  for (it in seq_len(10L)) {
    sims <- as.matrix(X_norm %*% t(centers))
    new_assign <- max.col(sims, ties.method = "first")
    if (identical(new_assign, assign)) break
    assign <- new_assign
    for (k in seq_len(K)) {
      idx <- which(assign == k)
      if (length(idx) > 0L) {
        ck_vec <- as.numeric(Matrix::colSums(X_norm[idx, , drop = FALSE]))
        cn <- sqrt(sum(ck_vec^2))
        if (cn > 1e-12) centers[k, ] <- ck_vec / cn
      }
    }
  }

  # Compute smoothed topic-word distributions from cluster counts
  beta <- matrix(0, nrow = K, ncol = V)
  global_tf <- as.numeric(Matrix::colSums(dtm)) + 1.0
  global_tf <- global_tf / sum(global_tf)
  for (k in seq_len(K)) {
    idx <- which(assign == k)
    if (length(idx) > 0L) {
      counts_k <- as.numeric(Matrix::colSums(dtm[idx, , drop = FALSE])) + 0.05 + 0.5 * global_tf
    } else {
      counts_k <- stats::rgamma(V, shape = 0.5 + 5.0 * global_tf, rate = 1.0)
    }
    beta[k, ] <- counts_k / sum(counts_k)
  }
  beta
}
