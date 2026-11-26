#' Simulate Synthetic Corpus from the ESTM Generative Process
#'
#' Generates documents, metadata covariates, and known ground-truth latent
#' variables (\eqn{\beta_k, \theta_d, \lambda_{d,k}, \omega_d, H_{d,k}}) from
#' the ESTM generative process for parameter-recovery validation
#' and benchmarking.
#'
#' @param D Number of documents (default 300).
#' @param V Vocabulary size (default 200).
#' @param K Number of topics (default 4).
#' @param doc_length Mean document length in tokens (default 100).
#' @param prev_effect Magnitude of covariate effect on prevalence \eqn{\eta_d} (default 0.8).
#' @param gran_effect Magnitude of covariate effect on granularity \eqn{\lambda_{d,k}} (default 0.5).
#' @param disp_effect Magnitude of covariate effect on dispersion \eqn{\omega_d} (default 0.35).
#' @param sigma_lambda Standard deviation of latent within-topic granularity (default 0.35).
#' @param sigma_omega Standard deviation of latent between-topic dispersion (default 0.25).
#' @param seed Optional random seed.
#'
#' @return A list with \code{dtm} (\code{dgCMatrix}), \code{meta} (\code{data.frame}),
#'   \code{vocab}, and \code{truth} (all true parameters and latent variables).
#' @export
simulate_estm <- function(D = 300L, V = 200L, K = 4L, doc_length = 100L,
                          prev_effect = 0.8, gran_effect = 0.5, disp_effect = 0.35,
                          sigma_lambda = 0.35, sigma_omega = 0.25,
                          seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  D <- as.integer(D)
  V <- as.integer(V)
  K <- as.integer(K)
  K1 <- K - 1L

  # 1. Construct well-separated base topic-word distributions with Zipf-like decay
  #    so inverse-temperature scaling produces clear sharpness/entropy variation
  beta_true <- matrix(0.0, nrow = K, ncol = V)
  block_size <- floor(V / K)
  for (k in seq_len(K)) {
    idx_start <- (k - 1L) * block_size + 1L
    idx_end <- if (k == K) V else k * block_size
    block <- seq(idx_start, idx_end)
    # Zipf-like core-to-periphery gradient inside each topic's vocabulary block
    w <- rep(0.05, V)
    ranks <- seq_along(block)
    w[block] <- 20.0 / (ranks^1.15)
    beta_true[k, ] <- w / sum(w)
  }
  u_true <- log(beta_true)
  vocab <- paste0("w", seq_len(V))
  colnames(beta_true) <- colnames(u_true) <- vocab
  rownames(beta_true) <- rownames(u_true) <- paste0("Topic", seq_len(K))

  # 2. Generate document covariates
  treatment <- stats::rbinom(D, size = 1L, prob = 0.5)
  x_cont <- stats::rnorm(D)
  meta <- data.frame(treatment = treatment, x_cont = x_cont)
  tr_c <- treatment - mean(treatment)
  xc_c <- x_cont - mean(x_cont)

  # 3. Layer 2: Document-level dispersion omega_d & topic proportions theta_d
  delta_true <- c(treatment = disp_effect)
  omega_true <- tr_c * disp_effect + stats::rnorm(D, 0, sigma_omega)
  omega_true <- omega_true - mean(omega_true)
  scale_true <- exp(omega_true)

  Gamma_true <- matrix(0.0, nrow = 2L, ncol = K1)
  Gamma_true[2L, ] <- seq(-prev_effect, prev_effect, length.out = K1)
  X_mat <- cbind(1.0, tr_c)
  mu_eta_true <- X_mat %*% Gamma_true

  Sigma_true <- diag(0.8, nrow = K1)
  if (K1 >= 2L) {
    for (i in seq_len(K1)) {
      for (j in seq_len(K1)) {
        if (i != j) Sigma_true[i, j] <- 0.15
      }
    }
  }
  chol_S <- chol(Sigma_true)

  eta_true <- matrix(0.0, nrow = D, ncol = K1)
  for (d in seq_len(D)) {
    eta_true[d, ] <- mu_eta_true[d, ] + scale_true[d] * as.numeric(stats::rnorm(K1) %*% chol_S)
  }
  eta_full <- cbind(eta_true, 0.0)
  rmax <- apply(eta_full, 1L, max)
  ex <- exp(eta_full - rmax)
  theta_true <- ex / rowSums(ex)

  # 4. Layer 1: Document-topic granularity lambda_{d,k}
  gamma_gran_true <- matrix(0.0, nrow = 2L, ncol = K)
  rownames(gamma_gran_true) <- c("treatment", "x_cont")
  colnames(gamma_gran_true) <- paste0("Topic", seq_len(K))
  gamma_gran_true[1L, ] <- gran_effect * ifelse(seq_len(K) %% 2L == 1L, 1.0, -1.0)
  gamma_gran_true[2L, ] <- 0.3 * gran_effect

  lambda_true <- matrix(0.0, nrow = D, ncol = K)
  for (k in seq_len(K)) {
    m_k <- tr_c * gamma_gran_true[1L, k] + xc_c * gamma_gran_true[2L, k]
    lk <- m_k + stats::rnorm(D, 0, sigma_lambda)
    lambda_true[, k] <- lk - mean(lk)
  }

  # 5. Sample document word counts using tilted beta_{d,k}(exp(lambda_{d,k}))
  N_d <- pmax(15L, stats::rpois(D, lambda = doc_length))
  i_list <- vector("list", D)
  j_list <- vector("list", D)
  x_list <- vector("list", D)
  H_true <- matrix(0.0, nrow = D, ncol = K)

  for (d in seq_len(D)) {
    z_counts <- as.integer(stats::rmultinom(1L, size = N_d[d], prob = theta_true[d, ]))
    doc_w <- numeric(V)
    for (k in seq_len(K)) {
      tau_dk <- exp(lambda_true[d, k])
      lu <- tau_dk * u_true[k, ]
      lu <- lu - max(lu)
      bk <- exp(lu)
      bk <- bk / sum(bk)
      H_true[d, k] <- -sum(bk * log(pmax(bk, 1e-300)))
      if (z_counts[k] > 0L) {
        doc_w <- doc_w + as.numeric(stats::rmultinom(1L, size = z_counts[k], prob = bk))
      }
    }
    nz <- which(doc_w > 0)
    i_list[[d]] <- rep.int(d, length(nz))
    j_list[[d]] <- nz
    x_list[[d]] <- doc_w[nz]
  }

  docnames <- paste0("doc_", seq_len(D))
  dtm <- Matrix::sparseMatrix(
    i = unlist(i_list, use.names = FALSE),
    j = unlist(j_list, use.names = FALSE),
    x = unlist(x_list, use.names = FALSE),
    dims = c(D, V),
    dimnames = list(docnames, vocab)
  )
  dtm <- methods::as(dtm, "dgCMatrix")

  list(
    dtm = dtm,
    meta = meta,
    vocab = vocab,
    truth = list(
      beta = beta_true,
      theta = theta_true,
      eta = eta_true,
      lambda = lambda_true,
      omega = omega_true,
      entropy = H_true,
      Gamma = Gamma_true,
      Sigma = Sigma_true,
      gamma_gran = gamma_gran_true,
      delta_disp = delta_true
    )
  )
}
