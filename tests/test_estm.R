library(ESTM)

# Helper: align estimated topics to true topics by maximum cosine similarity of beta
align_topics <- function(beta_est, beta_true) {
  K <- nrow(beta_true)
  norm_e <- beta_est / sqrt(rowSums(beta_est^2))
  norm_t <- beta_true / sqrt(rowSums(beta_true^2))
  sim <- norm_t %*% t(norm_e) # K x K: row = true, col = est
  # Exact permutation search for small K <= 6
  perm_best <- seq_len(K)
  score_best <- -Inf
  gen_perms <- function(v) {
    if (length(v) == 1L) return(list(v))
    out <- list()
    for (i in seq_along(v)) {
      sub <- gen_perms(v[-i])
      for (p in sub) out[[length(out) + 1L]] <- c(v[i], p)
    }
    out
  }
  for (p in gen_perms(seq_len(K))) {
    sc <- sum(sim[cbind(seq_len(K), p)])
    if (sc > score_best) {
      score_best <- sc
      perm_best <- p
    }
  }
  list(perm = perm_best, mean_cos = score_best / K)
}

cat("=== Test 1: Corpus ingestion formats ===\n")
sim_small <- simulate_estm(D = 40, V = 40, K = 3, doc_length = 50, seed = 101)
c1 <- as_estm_corpus(sim_small$dtm)
c2 <- as_estm_corpus(as.matrix(sim_small$dtm))
stm_list <- lapply(seq_len(nrow(sim_small$dtm)), function(d) {
  row_d <- sim_small$dtm[d, ]
  nz <- which(row_d > 0)
  rbind(nz, as.integer(row_d[nz]))
})
c3 <- as_estm_corpus(stm_list, vocab = sim_small$vocab)
stopifnot(identical(c1$doc_ptr, c2$doc_ptr), identical(c1$doc_words, c2$doc_words))
stopifnot(identical(c1$doc_ptr, c3$doc_ptr), identical(c1$doc_counts, c3$doc_counts))
cat("PASS: dgCMatrix, dense matrix, and stm-list produce identical CSR.\n")

cat("\n=== Test 2: Degeneration to Standard STM (granularity='none', dispersion='none') ===\n")
fit_base <- estm(
  sim_small$dtm, K = 3, prevalence = ~ treatment, data = sim_small$meta,
  granularity_mode = "none", dispersion_mode = "none",
  max_em_its = 30, em_tol = 1e-5, seed = 101, verbose = FALSE
)
stopifnot(all(fit_base$granularity$mean == 0))
stopifnot(all(fit_base$dispersion$mean == 0))
elbo_vec <- fit_base$convergence$elbo
rel_diffs <- diff(elbo_vec) / abs(head(elbo_vec, -1L))
stopifnot(tail(elbo_vec, 1L) > elbo_vec[1L] + 100)
stopifnot(all(rel_diffs > -1e-4)) # Laplace-VI ELBO stability
al_base <- align_topics(fit_base$beta$prob, sim_small$truth$beta)
cat(sprintf("Base STM degeneration: mean beta cosine = %.4f, iters = %d\n",
            al_base$mean_cos, fit_base$convergence$iterations))
stopifnot(al_base$mean_cos > 0.90)
cat("PASS: Strict degeneration to standard logistic-normal STM verified.\n")

cat("\n=== Test 3: Pure Unsupervised VI Recovery (NO granularity/dispersion covariates!) ===\n")
sim <- simulate_estm(
  D = 320, V = 160, K = 4, doc_length = 140,
  prev_effect = 0.7, gran_effect = 0.6, disp_effect = 0.45,
  sigma_lambda = 0.45, sigma_omega = 0.35, seed = 2026
)

fit_unsup <- estm(
  sim$dtm, K = 4,
  prevalence = NULL, granularity = NULL, dispersion = NULL,
  granularity_mode = "latent", dispersion_mode = "latent",
  max_em_its = 50, em_tol = 1e-5, seed = 2026, verbose = FALSE
)

al <- align_topics(fit_unsup$beta$prob, sim$truth$beta)
perm <- al$perm
cat(sprintf("Unsupervised ESTM: beta cosine = %.4f, iters = %d, elapsed = %.2fs\n",
            al$mean_cos, fit_unsup$convergence$iterations, fit_unsup$convergence$elapsed_sec))
stopifnot(al$mean_cos > 0.94)

# Verify identifiability anchoring (active-document weighted zero means for lambda, zero mean for omega)
w_means <- sapply(seq_len(4L), function(k) {
  w <- fit_unsup$doc_topic_counts[, k]
  sum(w * fit_unsup$granularity$mean[, k]) / sum(w)
})
stopifnot(all(abs(w_means) < 0.05))
stopifnot(abs(mean(fit_unsup$dispersion$mean)) < 0.05)

# Verify theta recovery
theta_est <- fit_unsup$theta[, perm]
theta_cor <- mean(sapply(1:4, function(k) cor(theta_est[, k], sim$truth$theta[, k])))
cat(sprintf("  Theta recovery mean correlation: %.4f\n", theta_cor))
stopifnot(theta_cor > 0.88)

# Verify PURELY UNSUPERVISED document-topic granularity recovery on active docs (theta > 0.2)
lam_est <- fit_unsup$granularity$mean[, perm]
gran_cors <- sapply(1:4, function(k) {
  active <- sim$truth$theta[, k] > 0.20
  cor(lam_est[active, k], sim$truth$lambda[active, k])
})
cat(sprintf("  Unsupervised Lambda recovery correlations (active docs): %s (mean = %.4f)\n",
            paste(round(gran_cors, 3), collapse = ", "), mean(gran_cors)))
stopifnot(mean(gran_cors) > 0.60)

# Verify granularity is NOT merely document length (unlike broken v0.2.0!)
doc_lens <- as.numeric(Matrix::rowSums(sim$dtm))
len_cors <- sapply(1:4, function(k) abs(cor(lam_est[, k], doc_lens)))
cat(sprintf("  Max |cor(lambda, doc_length)|: %.4f (must be low, proving length-invariance)\n",
            max(len_cors)))
stopifnot(max(len_cors) < 0.25)

# Verify exact entropy monotonicity with lambda
H_est <- fit_unsup$granularity$entropy[, perm]
ent_mono <- sapply(1:4, function(k) cor(lam_est[, k], H_est[, k]))
cat(sprintf("  cor(lambda, H(beta_dk)): %s (must be strongly negative)\n",
            paste(round(ent_mono, 3), collapse = ", ")))
stopifnot(all(ent_mono < -0.95))

# Verify unsupervised Layer 2 dispersion recovery
om_cor <- cor(fit_unsup$dispersion$mean, sim$truth$omega)
cat(sprintf("  Unsupervised Omega (Layer 2 dispersion) correlation: %.4f\n", om_cor))
stopifnot(om_cor > 0.25)
cat("PASS: Purely unsupervised ESTM VI recovers both granularity and dispersion!\n")

cat("\n=== Test 4: Structured Covariate ESTM & Effect Recovery ===\n")
fit_cov <- estm(
  sim$dtm, K = 4,
  prevalence = ~ treatment,
  granularity = ~ treatment + x_cont,
  dispersion = ~ treatment,
  data = sim$meta,
  granularity_mode = "latent", dispersion_mode = "latent",
  max_em_its = 50, em_tol = 1e-5, seed = 2026, verbose = FALSE
)
al_cov <- align_topics(fit_cov$beta$prob, sim$truth$beta)
perm_c <- al_cov$perm
gamma_est <- fit_cov$granularity$gamma[, perm_c]
cat("  True granularity gamma[treatment, ]:", round(sim$truth$gamma_gran[1, ], 3), "\n")
cat("  Est  granularity gamma[treatment, ]:", round(gamma_est[1, ], 3), "\n")
cat("  True dispersion  delta[treatment]  :", round(sim$truth$delta_disp, 3), "\n")
cat("  Est  dispersion  delta[treatment]  :", round(fit_cov$dispersion$delta, 3), "\n")
stopifnot(all(sign(gamma_est[1, ]) == sign(sim$truth$gamma_gran[1, ])))
stopifnot(sign(fit_cov$dispersion$delta[1]) == sign(sim$truth$delta_disp[1]))

# Posterior uncertainty effect functions
ef_prev <- estimate_prevalence(fit_cov, ~ treatment, sim$meta, nsims = 60, seed = 1)
ef_gran <- estimate_granularity(fit_cov, ~ treatment + x_cont, sim$meta, scale = "lambda", nsims = 60, seed = 1)
ef_ent  <- estimate_granularity(fit_cov, ~ treatment, sim$meta, topics = 1:2, scale = "entropy", nsims = 40, seed = 1)
ef_disp <- estimate_dispersion(fit_cov, ~ treatment, sim$meta, scale = "omega", nsims = 60, seed = 1)
stopifnot(inherits(ef_prev, "estm_effect"), inherits(ef_gran, "estm_effect"),
          inherits(ef_ent, "estm_effect"), inherits(ef_disp, "estm_effect"))
cat("PASS: Structured covariate regression & Monte Carlo effect estimation verified!\n")

cat("\n=== Test 5: Leakage-Free Out-of-Sample Prediction (Study 2 Workflow) ===\n")
train_idx <- seq_len(240)
test_idx <- 241:320
fit_tr <- estm(
  sim$dtm[train_idx, ], K = 4,
  granularity_mode = "latent", dispersion_mode = "latent",
  max_em_its = 40, seed = 2026, verbose = FALSE
)
pred_te <- predict(fit_tr, sim$dtm[test_idx, ], use_covariates = FALSE)
al_tr <- align_topics(fit_tr$beta$prob, sim$truth$beta)
perm_tr <- al_tr$perm

te_theta_cor <- mean(sapply(1:4, function(k) {
  cor(pred_te$theta[, perm_tr[k]], sim$truth$theta[test_idx, k])
}))
te_lam_cor <- mean(sapply(1:4, function(k) {
  active <- sim$truth$theta[test_idx, k] > 0.20
  if (sum(active) < 5) return(NA_real_)
  cor(pred_te$granularity$mean[active, perm_tr[k]], sim$truth$lambda[test_idx[active], k])
}), na.rm = TRUE)
cat(sprintf("  Out-of-sample (text-only) theta cor = %.4f, lambda cor = %.4f\n",
            te_theta_cor, te_lam_cor))
stopifnot(te_theta_cor > 0.85, te_lam_cor > 0.55)
cat("PASS: Leakage-free out-of-sample prediction verified!\n")

cat("\n=== Test 6: Diagnostics (top_words, doc_entropy, topic_coherence, exclusivity) ===\n")
tw <- top_words(fit_cov, n = 5)
de <- doc_entropy(fit_cov)
coh <- topic_coherence(fit_cov, sim$dtm, M = 6)
exc <- exclusivity(fit_cov, M = 6)
stopifnot(nrow(tw$prob) == 4, ncol(tw$prob) == 5, nrow(de) == 320,
          length(coh) == 4, all(is.finite(coh)), length(exc) == 4, all(is.finite(exc)))
cat("PASS: All diagnostics and utilities verified!\n")

cat("\n=== Test 7: Model Selection via make_heldout() and search_k() ===\n")
sk <- search_k(
  sim$dtm, K = c(2L, 4L, 6L),
  granularity_mode = "latent", dispersion_mode = "latent",
  heldout_n = 40L, M = 6L, max_em_its = 25L, em_tol = 1e-4,
  seed = 2026, verbose = FALSE
)
print(sk)
stopifnot(inherits(sk, "estm_search_k"), nrow(sk$results) == 3L)
stopifnot(all(is.finite(sk$results$heldout_ll)),
          all(is.finite(sk$results$residual_dev)),
          all(is.finite(sk$results$granularity_snr)))
# True K = 4 should achieve substantially higher held-out log-likelihood than under-specified K = 2
stopifnot(sk$results$heldout_ll[sk$results$K == 4L] > sk$results$heldout_ll[sk$results$K == 2L])
cat("PASS: search_k() held-out likelihood, residual deviance, and granularity SNR verified!\n")

cat("\n=== Test 8: Formula Presets, Contrasts, Tidy Extractors, Exemplars & ESTM Plots ===\n")
f_grp <- estm_formula("group", var = "treatment", controls = "x_cont")
f_int <- estm_formula("interaction", var = "x_cont", by = "treatment", spline = TRUE, df = 3)
stopifnot(inherits(f_grp, "formula"), !is.null(attr(f_int, "estm_preset")))

all_ef <- estimate_all_effects(fit_cov, f_grp, sim$meta, nsims = 40, seed = 7)
stopifnot(inherits(all_ef, "estm_all_effects"))

ct_gran <- contrast_effects(all_ef$granularity, covariate = "treatment", level1 = 1, level0 = 0)
stopifnot(inherits(ct_gran, "estm_contrast"), nrow(ct_gran) == 4L)

tt <- tidy_topics(fit_cov, n_words = 4L)
td <- tidy_documents(fit_cov, metadata = sim$meta, add_quadrant = TRUE)
te_coef <- tidy_effects(all_ef$granularity, exclude_intercept = TRUE)
te_pred <- tidy_effects(all_ef$granularity, covariate = "auto")
ef_int <- estimate_granularity(fit_cov, f_int, sim$meta, topics = 1:2, nsims = 30, seed = 7)
te_int <- tidy_effects(ef_int, covariate = "auto", moderator = "auto")
ws <- tidy_word_shift(fit_cov, topic = 1L, lambda_values = c(-0.7, 0, 0.7), n = 6L)
ex <- find_exemplars(fit_cov, topic = 1L, texts = paste("Document", seq_len(fit_cov$D)), n = 3L)

stopifnot(nrow(tt) == 4L, nrow(td) == 320L, "quadrant" %in% names(td),
          nrow(te_coef) == 8L, nrow(te_pred) == 8L,
          "moderator" %in% names(te_int), nrow(ws) == 18L,
          nrow(ex$high_granularity) == 3L, nrow(ex$low_granularity) == 3L,
          all(ex$high_granularity$lambda > ex$low_granularity$lambda))

# Verify base plotting executes cleanly to null device
grDevices::pdf(NULL)
plot(fit_cov, type = "typology")
plot(fit_cov, type = "topic_landscape")
plot(fit_cov, type = "word_shift", topics = 1L)
plot(ct_gran)
plot_dual_effects(all_ef, term = "treatment")
plot(ef_int, topic = 1L, covariate = "auto", moderator = "auto")
grDevices::dev.off()
cat("PASS: Formula presets, contrasts, tidy extractors, exemplars, and S3 plots verified!\n")

cat("\n=== Test 9: GLM Families, Penalized GAM, HC1/CR1 Variance, Wald & Permutation Tests ===\n")
meta_panel <- sim$meta
meta_panel$unit_id <- rep(paste0("U", seq_len(40L)), each = 8L)
# Make a cluster-invariant binary group for cluster-level permutation test
unit_grp <- rep(c(0L, 1L), times = 20L)
meta_panel$cluster_grp <- rep(unit_grp, each = 8L)

# 9a) Quasibinomial (fractional logit) GLM + HC1 + AME / at_means / link contrasts
ef_qb <- estimate_prevalence(
  fit_cov, ~ treatment + x_cont, meta_panel,
  topics = 1:2, family = "quasibinomial", vcov_type = "HC1", nsims = 40L, seed = 9
)
ct_ame <- contrast_effects(ef_qb, "treatment", 1, 0, type = "ame")
ct_mem <- contrast_effects(ef_qb, "treatment", 1, 0, type = "at_means")
ct_lnk <- contrast_effects(ef_qb, "treatment", 1, 0, type = "link")
pred_qb <- tidy_effects(ef_qb, covariate = "x_cont")
stopifnot(all(pred_qb$mean > 0 & pred_qb$mean < 1),
          all(pred_qb$ci_lower >= 0 & pred_qb$ci_upper <= 1),
          "p_adj" %in% names(ct_ame), nrow(ct_mem) == 2L, nrow(ct_lnk) == 2L)

# 9b) Gamma log-link GLM + CR1 cluster-robust SE on within-topic Shannon entropy
ef_gam_ent <- estimate_granularity(
  fit_cov, ~ treatment + x_cont, meta_panel,
  topics = 1:2, scale = "entropy", family = "gamma",
  vcov_type = "CR1", cluster = "unit_id", nsims = 30L, seed = 9
)
pred_ge <- tidy_effects(ef_gam_ent, covariate = "x_cont")
stopifnot(all(pred_ge$mean > 0), identical(ef_gam_ent$vcov_type, "CR1"))

# 9c) Penalized REML GAM via mgcv::gam + joint Wald test
f_gam <- estm_formula("gam_smooth", var = "x_cont", controls = "treatment", k = 5L)
ef_smooth <- estimate_granularity(
  fit_cov, f_gam, meta_panel,
  topics = 1L, scale = "lambda", method = "gam", vcov_type = "HC1",
  nsims = 25L, seed = 9
)
wt_gam <- wald_test(ef_smooth, pattern = "s\\(x_cont\\)")
pred_gam <- tidy_effects(ef_smooth, covariate = "auto")
stopifnot(nrow(wt_gam) == 1L, is.finite(wt_gam$wald_stat), nrow(pred_gam) == 50L)

# 9d) Composite document-level entropy inference
ef_doc_w <- estimate_doc_entropy(
  fit_cov, ~ treatment + x_cont, meta_panel,
  metric = "within_entropy", family = "gamma", vcov_type = "CR1", cluster = "unit_id",
  nsims = 30L, seed = 9
)
ef_doc_b <- estimate_doc_entropy(
  fit_cov, ~ treatment + x_cont, meta_panel,
  metric = "between_entropy_norm", family = "quasibinomial", vcov_type = "HC1",
  nsims = 30L, seed = 9
)
stopifnot(inherits(ef_doc_w, "estm_effect"), inherits(ef_doc_b, "estm_effect"))

# 9e) Cross-document / group-level entropy permutation tests (document & cluster levels)
gt_agenda <- test_group_entropy(
  fit_cov, group = "treatment", metadata = meta_panel,
  metric = "corpus_agenda_entropy", nsims = 40L, nperm = 99L, seed = 9
)
gt_gran <- test_group_entropy(
  fit_cov, group = "treatment", metadata = meta_panel,
  metric = "mean_granularity", topic = 1L, nsims = 40L, nperm = 99L, seed = 9
)
gt_clust <- test_group_entropy(
  fit_cov, group = "cluster_grp", metadata = meta_panel,
  metric = "mean_doc_entropy", cluster = "unit_id", nsims = 40L, nperm = 99L, seed = 9
)
stopifnot(inherits(gt_agenda, "estm_group_test"), gt_agenda$p_perm > 0, gt_agenda$p_perm <= 1)
stopifnot(gt_gran$p_perm < 0.05) # strong simulated treatment effect on Topic 1 granularity
stopifnot(identical(gt_clust$perm_mode, "cluster"), gt_clust$n_clusters == 40L)

grDevices::pdf(NULL)
plot(gt_gran)
grDevices::dev.off()
cat("PASS: GLM families, penalized GAM, HC1/CR1 variance, Wald, and permutation tests verified!\n")
cat("\nALL ESTM TESTS PASSED SUCCESSFULLY!\n")
