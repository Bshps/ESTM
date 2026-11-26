# ==============================================================================
# Section 5: High-Power Monte Carlo Simulation Benchmarks for ESTM
# 1. Parameter Recovery & Length Invariance: K0=8, V=500, D in {500,1000},
#    N_d in {80,160,320}, 20 replications/cell (120 fits, reporting Mean & SD)
# 2. Frequentist Type-I Error & Power: 100 MC reps under H0 + 100 under H1
#    (200 fits, D=400, V=300, K0=6, G=50 clusters) across Prevalence,
#    Granularity, Dispersion, and Cluster-Block Permutation
# 3. Diagnostic Response of search_k under Known Complexity K0=8 (D=1000, V=500)
# 4. Large-Scale Runtime Scaling up to D=8000 (K=10, V=1000, 1.2M tokens)
# ==============================================================================
library(Matrix)
library(ESTM)

out_res <- "replication/results"
out_fig <- "replication/figures"
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

# Exact linear-sum assignment (Hungarian algorithm) for topic alignment at any K
hungarian_max <- function(S) {
  n <- nrow(S)
  cost <- max(S) - S
  u <- numeric(n + 1L); v <- numeric(n + 1L)
  p <- integer(n + 1L); way <- integer(n + 1L)
  for (i in seq_len(n)) {
    p[1L] <- i
    j0 <- 1L
    minv <- rep(Inf, n + 1L)
    used <- logical(n + 1L)
    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      delta <- Inf
      j1 <- 1L
      for (j in 2L:(n + 1L)) {
        if (!used[j]) {
          cur <- cost[i0, j - 1L] - u[i0 + 1L] - v[j]
          if (cur < minv[j]) {
            minv[j] <- cur
            way[j] <- j0
          }
          if (minv[j] < delta) {
            delta <- minv[j]
            j1 <- j
          }
        }
      }
      for (j in seq_len(n + 1L)) {
        if (used[j]) {
          u[p[j] + 1L] <- u[p[j] + 1L] + delta
          v[j] <- v[j] - delta
        } else {
          minv[j] <- minv[j] - delta
        }
      }
      j0 <- j1
      if (p[j0] == 0L) break
    }
    repeat {
      j1 <- way[j0]
      p[j0] <- p[j1]
      j0 <- j1
      if (j0 == 1L) break
    }
  }
  perm <- integer(n)
  for (j in 2L:(n + 1L)) perm[p[j]] <- j - 1L
  perm
}

align_topics <- function(beta_est, beta_true) {
  K <- nrow(beta_true)
  ne <- beta_est / sqrt(rowSums(beta_est^2))
  nt <- beta_true / sqrt(rowSums(beta_true^2))
  sim <- nt %*% t(ne)
  perm <- hungarian_max(sim)
  list(perm = perm, mean_cos = mean(sim[cbind(seq_len(K), perm)]))
}

cat("=== 5.1: Unsupervised Recovery & Length Invariance (K0=8, V=500, 20 reps/cell) ===\n")
t_s1 <- proc.time()[3L]
grid <- expand.grid(D = c(500L, 1000L), doc_length = c(80L, 160L, 320L))
n_rep <- 20L
K_rec <- 8L
V_rec <- 500L
rec_rows <- vector("list", nrow(grid) * n_rep)
row_idx <- 0L

for (g in seq_len(nrow(grid))) {
  D_g <- grid$D[g]; L_g <- grid$doc_length[g]
  for (r in seq_len(n_rep)) {
    sd_val <- 2000L * g + r
    sim <- simulate_estm(
      D = D_g, V = V_rec, K = K_rec, doc_length = L_g,
      prev_effect = 0.7, gran_effect = 0.55, disp_effect = 0.40,
      sigma_lambda = 0.45, sigma_omega = 0.35, seed = sd_val
    )
    n_tr <- as.integer(floor(0.8 * D_g))
    tr_idx <- seq_len(n_tr); te_idx <- (n_tr + 1L):D_g

    fit_u <- estm(
      sim$dtm[tr_idx, ], K = K_rec,
      prevalence = NULL, granularity = NULL, dispersion = NULL,
      granularity_mode = "latent", dispersion_mode = "latent",
      max_em_its = 45L, em_tol = 1e-4, seed = sd_val, verbose = FALSE
    )
    al <- align_topics(fit_u$beta$prob, sim$truth$beta)
    p <- al$perm

    th_cor <- mean(vapply(seq_len(K_rec), function(k) {
      cor(fit_u$theta[, p[k]], sim$truth$theta[tr_idx, k])
    }, numeric(1L)))
    lam_cor <- mean(vapply(seq_len(K_rec), function(k) {
      act <- sim$truth$theta[tr_idx, k] > 0.15
      if (sum(act) < 8L) return(NA_real_)
      cor(fit_u$granularity$mean[act, p[k]], sim$truth$lambda[tr_idx[act], k])
    }, numeric(1L)), na.rm = TRUE)
    om_cor <- cor(fit_u$dispersion$mean, sim$truth$omega[tr_idx])
    dl_tr <- as.numeric(Matrix::rowSums(sim$dtm[tr_idx, ]))
    len_cor <- max(vapply(seq_len(K_rec), function(k) {
      abs(cor(fit_u$granularity$mean[, p[k]], dl_tr))
    }, numeric(1L)))

    pred <- predict(fit_u, sim$dtm[te_idx, ], use_covariates = FALSE)
    oos_th <- mean(vapply(seq_len(K_rec), function(k) {
      cor(pred$theta[, p[k]], sim$truth$theta[te_idx, k])
    }, numeric(1L)))
    oos_lam <- mean(vapply(seq_len(K_rec), function(k) {
      act <- sim$truth$theta[te_idx, k] > 0.15
      if (sum(act) < 6L) return(NA_real_)
      cor(pred$granularity$mean[act, p[k]], sim$truth$lambda[te_idx[act], k])
    }, numeric(1L)), na.rm = TRUE)

    row_idx <- row_idx + 1L
    rec_rows[[row_idx]] <- data.frame(
      D = D_g, doc_length = L_g, rep = r,
      beta_cos = al$mean_cos, theta_cor = th_cor,
      lambda_cor = lam_cor, omega_cor = om_cor,
      max_len_cor = len_cor, oos_theta_cor = oos_th,
      oos_lambda_cor = oos_lam, elapsed = fit_u$convergence$elapsed_sec
    )
  }
  cat(sprintf("  Completed grid cell %d/%d (D=%d, N_d=%d)\n", g, nrow(grid), D_g, L_g))
}
rec_df <- do.call(rbind, rec_rows)
rec_mean <- aggregate(. ~ D + doc_length, data = rec_df[, -3L], FUN = mean)
rec_sd   <- aggregate(. ~ D + doc_length, data = rec_df[, -3L], FUN = sd)
cat(sprintf("Study 5.1 elapsed: %.1fs\n", proc.time()[3L] - t_s1))
cat("--- Means ---\n"); print(rec_mean, digits = 4, row.names = FALSE)
cat("--- SDs ---\n");   print(rec_sd,   digits = 4, row.names = FALSE)

cat("\n=== 5.2: Frequentist Type-I Error (H0) & Power (H1) (100 MC reps/regime, G=50 clusters) ===\n")
t_s2 <- proc.time()[3L]
n_mc <- 100L
K_inf <- 6L
inf_rows <- vector("list", 2L * n_mc)
i_idx <- 0L

for (regime in c("H0_null", "H1_alt")) {
  g_eff <- if (regime == "H0_null") 0.0 else 0.45
  d_eff <- if (regime == "H0_null") 0.0 else 0.40
  p_eff <- if (regime == "H0_null") 0.0 else 0.60

  for (m in seq_len(n_mc)) {
    sd_m <- 8000L + (if (regime == "H1_alt") 1000L else 0L) + m
    sim_m <- simulate_estm(
      D = 400L, V = 300L, K = K_inf, doc_length = 150L,
      prev_effect = p_eff, gran_effect = g_eff, disp_effect = d_eff,
      sigma_lambda = 0.40, sigma_omega = 0.35, seed = sd_m
    )
    meta_m <- sim_m$meta
    idx0 <- which(meta_m$treatment == 0)
    idx1 <- which(meta_m$treatment == 1)
    cid <- character(nrow(meta_m))
    cid[idx0] <- paste0("C0_", rep(seq_len(25L), length.out = length(idx0)))
    cid[idx1] <- paste0("C1_", rep(seq_len(25L), length.out = length(idx1)))
    meta_m$cluster_id <- cid

    fit_m <- estm(
      sim_m$dtm, K = K_inf,
      prevalence = NULL, granularity = NULL, dispersion = NULL,
      granularity_mode = "latent", dispersion_mode = "latent",
      max_em_its = 35L, em_tol = 1e-4, seed = sd_m, verbose = FALSE
    )
    al_m <- align_topics(fit_m$beta$prob, sim_m$truth$beta)
    t1 <- al_m$perm[1L]

    ef_prev_qb <- estimate_prevalence(
      fit_m, ~ treatment + x_cont, meta_m, topics = t1,
      family = "quasibinomial", vcov_type = "CR1", cluster = "cluster_id",
      nsims = 50L, seed = sd_m
    )
    ct_prev <- contrast_effects(ef_prev_qb, "treatment", 1, 0, type = "ame")

    ef_gran_cr <- estimate_granularity(
      fit_m, ~ treatment + x_cont, meta_m, topics = t1,
      scale = "lambda", family = "gaussian", vcov_type = "CR1", cluster = "cluster_id",
      nsims = 50L, seed = sd_m
    )
    tb_gran <- ef_gran_cr$tables[[1L]]
    p_gran_cr <- tb_gran$p_value[tb_gran$term == "treatment"]

    ef_disp_cr <- estimate_dispersion(
      fit_m, ~ treatment + x_cont, meta_m,
      family = "gaussian", vcov_type = "CR1", cluster = "cluster_id",
      nsims = 50L, seed = sd_m
    )
    tb_disp <- ef_disp_cr$tables[[1L]]
    p_disp_cr <- tb_disp$p_value[tb_disp$term == "treatment"]

    gt_perm <- test_group_entropy(
      fit_m, group = "treatment", metadata = meta_m,
      metric = "mean_granularity", topic = t1, cluster = "cluster_id",
      nsims = 40L, nperm = 199L, seed = sd_m
    )

    i_idx <- i_idx + 1L
    inf_rows[[i_idx]] <- data.frame(
      regime = regime, rep = m,
      rej_prev_qb  = as.integer(ct_prev$p_value[1L] < 0.05),
      rej_gran_cr1 = as.integer(p_gran_cr < 0.05),
      rej_disp_cr1 = as.integer(p_disp_cr < 0.05),
      rej_perm_cl  = as.integer(gt_perm$p_perm < 0.05)
    )
  }
  cat(sprintf("  Completed %s (%d/%d reps)\n", regime, n_mc, n_mc))
}
inf_df <- do.call(rbind, inf_rows)
inf_summary <- aggregate(cbind(rej_prev_qb, rej_gran_cr1, rej_disp_cr1, rej_perm_cl) ~ regime,
                         data = inf_df, FUN = mean)
cat(sprintf("Study 5.2 elapsed: %.1fs\n", proc.time()[3L] - t_s2))
print(inf_summary, digits = 3, row.names = FALSE)

cat("\n=== 5.3: Diagnostic Response of search_k (K0 = 8, D = 1000, V = 500) ===\n")
t_s3 <- proc.time()[3L]
sim_sk <- simulate_estm(
  D = 1000L, V = 500L, K = 8L, doc_length = 200L,
  prev_effect = 0.7, gran_effect = 0.55, disp_effect = 0.40,
  sigma_lambda = 0.45, sigma_omega = 0.35, seed = 2026
)
sk_sim <- search_k(
  sim_sk$dtm, K = c(4L, 6L, 8L, 10L, 12L, 16L, 20L),
  heldout_n = 150L, M = 10L, max_em_its = 35L, em_tol = 1e-4,
  seed = 2026, verbose = FALSE
)
cat(sprintf("Study 5.3a (search_k) elapsed: %.1fs\n", proc.time()[3L] - t_s3))
print(sk_sim)

cat("\n=== 5.3b: Large-Scale Computational Scaling (K = 10, V = 1000, D up to 8000) ===\n")
scale_Ds <- c(250L, 500L, 1000L, 2000L, 4000L, 8000L)
scale_rows <- lapply(scale_Ds, function(Dn) {
  s_tmp <- simulate_estm(D = Dn, V = 1000L, K = 10L, doc_length = 150L, seed = 77)
  t0 <- proc.time()[3L]
  f_tmp <- estm(s_tmp$dtm, K = 10L, max_em_its = 30L, em_tol = 1e-4, seed = 77, verbose = FALSE)
  dt <- proc.time()[3L] - t0
  cat(sprintf("  D = %4d (%7d tokens): %2d iters in %5.2fs (%.3fs/iter)\n",
              Dn, sum(s_tmp$dtm), f_tmp$convergence$iterations, dt, dt / f_tmp$convergence$iterations))
  data.frame(D = Dn, total_tokens = sum(s_tmp$dtm), iters = f_tmp$convergence$iterations,
             elapsed_sec = dt, sec_per_iter = dt / f_tmp$convergence$iterations)
})
scale_df <- do.call(rbind, scale_rows)
print(scale_df, digits = 3, row.names = FALSE)

# Save complete benchmark results
saveRDS(list(
  rec_df = rec_df, rec_mean = rec_mean, rec_sd = rec_sd,
  inf_df = inf_df, inf_summary = inf_summary,
  sk_sim = sk_sim, scale_df = scale_df
), file = file.path(out_res, "sim_results.rds"))

# Vector PDF Figure: Recovery vs Document Length (D = 1000, K0 = 8, V = 500) + Large-Scale Scaling
grDevices::pdf(file.path(out_fig, "fig_sim_recovery.pdf"), width = 10.8, height = 4.4)
graphics::par(mfrow = c(1L, 2L), mar = c(4.3, 4.3, 2.8, 1.4), cex.main = 0.98)
subD <- rec_mean[rec_mean$D == 1000L, ]
graphics::plot(subD$doc_length, subD$lambda_cor, type = "b", pch = 19, lwd = 2,
               col = "#1f77b4", ylim = c(0.45, 1.0),
               xlab = "Mean Document Length (Tokens)", ylab = "Correlation with Latent Truth",
               main = "(a) Unsupervised Recovery (D = 1000, K0 = 8, V = 500)")
graphics::lines(subD$doc_length, subD$theta_cor, type = "b", pch = 17, lwd = 2, col = "#2ca02c")
graphics::lines(subD$doc_length, subD$oos_lambda_cor, type = "b", pch = 15, lwd = 2, lty = 2, col = "#d62728")
graphics::lines(subD$doc_length, subD$omega_cor, type = "b", pch = 18, lwd = 2, col = "#9467bd")
graphics::legend(x = 148, y = 0.77,
                 legend = c("Prevalence (theta)", "Granularity (lambda, in-sample)",
                            "Granularity (lambda, held-out)", "Dispersion (omega)"),
                 col = c("#2ca02c", "#1f77b4", "#d62728", "#9467bd"),
                 pch = c(17, 19, 15, 18), lty = c(1, 1, 2, 1), lwd = 2, bty = "n", cex = 0.80)

graphics::plot(scale_df$D, scale_df$elapsed_sec, type = "b", pch = 19, lwd = 2, col = "#1f77b4",
               xlab = "Number of Documents (D)", ylab = "Wall-Clock Runtime (Seconds)",
               main = "(b) Computational Scaling (K = 10, V = 1000)")
grDevices::dev.off()

# Vector PDF Figure: Simulation search_k diagnostics (K0 = 8)
grDevices::pdf(file.path(out_fig, "fig_sim_searchk.pdf"), width = 10.5, height = 6.2)
plot(sk_sim)
grDevices::dev.off()

cat("\nALL HIGH-POWER SECTION 5 SIMULATION BENCHMARKS COMPLETE!\n")
