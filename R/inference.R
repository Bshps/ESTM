#' Estimate Covariate Effects on Document-Level Composite Entropy
#'
#' Performs statistical inference on document-level composite entropy
#' metrics by jointly propagating variational posterior uncertainty from both
#' \eqn{q(\eta_d)} (topic proportions) and \eqn{q(\lambda_{d,k})} (within-topic
#' granularity) alongside regression sampling uncertainty (classical, HC1, or
#' CR1 cluster-robust) under GLM or GAM specifications.
#'
#' @param object A fitted \code{"estm"} model.
#' @param formula One-sided covariate formula (supports \code{s(...)} when
#'   \code{method = "gam"}).
#' @param metadata \code{data.frame} with \code{object$D} rows.
#' @param metric Document-level composite entropy outcome:
#'   \code{"within_entropy"} (\eqn{\sum_k \theta_{d,k} H_{d,k}}, default),
#'   \code{"weighted_granularity"} (\eqn{\sum_k \theta_{d,k} \lambda_{d,k}}),
#'   \code{"within_entropy_norm"} (\eqn{\sum_k \theta_{d,k} H_{d,k} / \log V}),
#'   \code{"between_entropy"} (\eqn{H(\theta_d)}),
#'   \code{"between_entropy_norm"} (\eqn{H(\theta_d)/\log K}), or
#'   \code{"eff_topics"} (\eqn{\exp(H(\theta_d))}).
#' @param family Response family: \code{"gaussian"} (default),
#'   \code{"quasibinomial"}, or \code{"gamma"}.
#' @param method Regression engine: \code{"glm"} (default) or \code{"gam"}.
#' @param vcov_type Covariance estimator: \code{"classical"} (default),
#'   \code{"HC1"}, or \code{"CR1"}.
#' @param cluster Optional cluster column name or vector for CR1 inference.
#' @param nsims Number of Monte Carlo posterior draws (default 200).
#' @param seed Optional random seed.
#'
#' @return An object of class \code{"estm_effect"}.
#' @export
estimate_doc_entropy <- function(object, formula, metadata,
                                 metric = c("within_entropy", "weighted_granularity",
                                            "within_entropy_norm", "between_entropy",
                                            "between_entropy_norm", "eff_topics"),
                                 family = c("gaussian", "quasibinomial", "gamma"),
                                 method = c("glm", "gam"),
                                 vcov_type = c("classical", "HC1", "CR1"),
                                 cluster = NULL,
                                 nsims = 200L, seed = NULL) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  metric <- match.arg(metric)
  family <- match.arg(family)
  method <- match.arg(method)
  vcov_type <- match.arg(vcov_type)
  if (!is.null(cluster) && vcov_type == "classical") vcov_type <- "CR1"
  cl_vec <- .resolve_cluster(cluster, metadata, object$D)

  if (family == "gamma" && metric == "weighted_granularity") {
    stop("family = 'gamma' requires strictly positive outcomes; use an entropy or eff_topics metric.")
  }
  if (family == "quasibinomial" && !(metric %in% c("within_entropy_norm", "between_entropy_norm"))) {
    stop("family = 'quasibinomial' requires outcomes in (0, 1); use 'within_entropy_norm' or 'between_entropy_norm'.")
  }
  if (!is.null(seed)) set.seed(seed)

  des <- .prepare_effect_design(formula, metadata, object$D, method)
  p <- length(des$cnames)
  D <- object$D
  K <- object$K
  has_gran <- (object$granularity$mode == "latent")
  lam_mu <- object$granularity$mean
  lam_sd <- sqrt(pmax(object$granularity$var, 1e-10))

  draws_mat <- matrix(0.0, nrow = nsims, ncol = p)
  for (s in seq_len(nsims)) {
    th_s <- .sample_theta_once(object)
    if (metric %in% c("between_entropy", "between_entropy_norm", "eff_topics")) {
      h_b <- as.numeric(-rowSums(th_s * log(pmax(th_s, 1e-300))))
      y_s <- switch(
        metric,
        between_entropy = h_b,
        between_entropy_norm = h_b / log(K),
        eff_topics = exp(h_b)
      )
    } else {
      lam_s <- if (has_gran) {
        lam_mu + matrix(stats::rnorm(D * K), nrow = D, ncol = K) * lam_sd
      } else {
        matrix(0.0, nrow = D, ncol = K)
      }
      if (metric == "weighted_granularity") {
        y_s <- as.numeric(rowSums(th_s * lam_s))
      } else {
        H_s <- .Call("estm_compute_entropy_cpp", object$beta$logbeta, lam_s, PACKAGE = "ESTM")
        w_ent <- as.numeric(rowSums(th_s * H_s))
        y_s <- if (metric == "within_entropy_norm") w_ent / log(object$V) else w_ent
      }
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
      target = "doc_entropy",
      scale = metric,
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

#' Joint Wald Chi-Squared Test for Term Blocks in an ESTM Effect Object
#'
#' Tests the joint null hypothesis \eqn{H_0: \beta_I = 0} for a subset of
#' coefficients (such as spline basis columns, GAM smooth terms, multi-level
#' factors, or interaction terms) using the posterior draw covariance matrix.
#'
#' @param effect An \code{"estm_effect"} object.
#' @param terms Optional character vector of exact coefficient names to test.
#' @param pattern Optional regular expression matching coefficient names (e.g.
#'   \code{"ReportYear"} or \code{"s\\(time\\)"}). If both \code{terms} and
#'   \code{pattern} are \code{NULL}, tests all non-intercept coefficients jointly.
#' @param topics Optional subset of topic indices or component names.
#'
#' @return A \code{data.frame} with columns \code{topic}, \code{terms_tested},
#'   \code{wald_stat}, \code{df}, \code{p_value}, and \code{p_adj} (BH-FDR).
#' @export
wald_test <- function(effect, terms = NULL, pattern = NULL, topics = NULL) {
  if (!inherits(effect, "estm_effect")) stop("effect must be an 'estm_effect' object.")
  keys <- names(effect$tables)
  if (!is.null(topics) && !(effect$target %in% c("dispersion", "doc_entropy"))) {
    want <- if (is.numeric(topics)) paste0("Topic", as.integer(topics)) else as.character(topics)
    keys <- intersect(keys, want)
  }
  if (length(keys) == 0L) stop("No matching components found.")

  all_terms <- effect$tables[[1L]]$term
  if (!is.null(terms)) {
    idx <- which(all_terms %in% terms)
  } else if (!is.null(pattern)) {
    idx <- grep(pattern, all_terms)
  } else {
    idx <- which(all_terms != "(Intercept)")
  }
  if (length(idx) == 0L) stop("No coefficient terms matched the requested specification.")

  matched_label <- paste(all_terms[idx], collapse = ", ")
  q <- length(idx)

  rows <- lapply(keys, function(nm) {
    B <- effect$draws[[nm]][, idx, drop = FALSE]
    bbar <- colMeans(B)
    Vb <- stats::cov(B)
    Vb <- 0.5 * (Vb + t(Vb))
    Vinv <- tryCatch(solve(Vb), error = function(e) MASS::ginv(Vb))
    W <- as.numeric(t(bbar) %*% Vinv %*% bbar)
    W <- max(W, 0.0)
    pval <- stats::pchisq(W, df = q, lower.tail = FALSE)
    data.frame(
      topic = nm,
      terms_tested = matched_label,
      wald_stat = W,
      df = q,
      p_value = pval,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$p_adj <- if (nrow(out) > 1L) stats::p.adjust(out$p_value, method = "BH") else out$p_value
  rownames(out) <- NULL
  out
}

#' Cross-Document and Group-Level Entropy Difference Test with Permutation Inference
#'
#' Tests whether two groups of documents differ significantly in cross-document
#' or group-averaged entropy metrics, combining variational posterior uncertainty
#' propagation with exact finite-sample permutation inference (supporting
#' cluster-level permutation when documents are grouped within repeated units).
#'
#' @param object A fitted \code{"estm"} model.
#' @param group Grouping variable: either a column name in \code{metadata} or a
#'   vector of length \code{object$D}.
#' @param metadata Optional \code{data.frame} with \code{object$D} rows (required
#'   when \code{group} or \code{cluster} is specified by column name).
#' @param levels Optional length-2 vector \code{c(level0, level1)} defining the
#'   comparison \code{level1 - level0}. Defaults to the two sorted unique values
#'   of \code{group}.
#' @param metric Entropy quantity to compare across groups:
#'   \code{"corpus_agenda_entropy"} (Shannon entropy of each group's pooled
#'   average topic distribution \eqn{H(\bar{\theta}_1) - H(\bar{\theta}_0)}),
#'   \code{"mean_doc_entropy"} (difference in mean document-topic entropy
#'   \eqn{\overline{H(\theta_d)}_1 - \overline{H(\theta_d)}_0}),
#'   \code{"mean_within_entropy"} (difference in mean within-topic word entropy),
#'   or \code{"mean_granularity"} (difference in mean log-granularity).
#' @param topic Optional integer topic index for \code{"mean_within_entropy"} or
#'   \code{"mean_granularity"}. When \code{NULL}, uses topic-weighted document
#'   averages; when specified, compares \eqn{n_{d,k}}-weighted topic-\code{k}
#'   values across groups.
#' @param cluster Optional cluster column name or vector of length \code{object$D}
#'   for cluster-preserving block permutation.
#' @param nsims Number of Monte Carlo variational posterior draws (default 200).
#' @param nperm Number of random permutations (default 500).
#' @param seed Optional random seed.
#'
#' @return An object of class \code{"estm_group_test"} containing observed group
#'   estimates, posterior 95\% credible interval, two-sided permutation p-value,
#'   and full posterior and permutation null draws.
#' @export
test_group_entropy <- function(object,
                               group,
                               metadata = NULL,
                               levels = NULL,
                               metric = c("corpus_agenda_entropy", "mean_doc_entropy",
                                          "mean_within_entropy", "mean_granularity"),
                               topic = NULL,
                               cluster = NULL,
                               nsims = 200L,
                               nperm = 500L,
                               seed = NULL) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  metric <- match.arg(metric)
  if (!is.null(seed)) set.seed(seed)

  D <- object$D
  K <- object$K
  if (is.character(group) && length(group) == 1L) {
    if (is.null(metadata) || !(group %in% names(metadata))) {
      stop("group column '", group, "' not found in metadata.")
    }
    g_raw <- metadata[[group]]
    group_label <- group
  } else if (length(group) == D) {
    g_raw <- group
    group_label <- "group"
  } else {
    stop("group must be a column name in metadata or a vector of length ", D, ".")
  }

  cl_vec <- if (!is.null(cluster)) .resolve_cluster(cluster, metadata, D) else NULL

  if (is.null(levels)) {
    uvals <- sort(unique(g_raw[!is.na(g_raw)]))
    if (length(uvals) != 2L) {
      stop("group has ", length(uvals), " unique values; specify levels = c(level0, level1) explicitly.")
    }
    lv0 <- uvals[1L]
    lv1 <- uvals[2L]
  } else {
    if (length(levels) != 2L) stop("levels must have length 2: c(level0, level1).")
    lv0 <- levels[1L]
    lv1 <- levels[2L]
  }

  keep <- !is.na(g_raw) & (g_raw == lv0 | g_raw == lv1)
  if (sum(g_raw[keep] == lv0) < 2L || sum(g_raw[keep] == lv1) < 2L) {
    stop("Each compared group must contain at least 2 documents.")
  }
  g_bin <- as.integer(g_raw[keep] == lv1) # 1 = level1, 0 = level0
  cl_sub <- if (!is.null(cl_vec)) cl_vec[keep] else NULL

  # Pre-generate variational posterior draws for the requested metric
  nsims <- as.integer(nsims)
  nperm <- as.integer(nperm)
  has_gran <- (object$granularity$mode == "latent")
  lam_mu <- object$granularity$mean
  lam_sd <- sqrt(pmax(object$granularity$var, 1e-10))

  if (!is.null(topic)) {
    topic <- as.integer(topic)
    if (topic < 1L || topic > K) stop("topic must be between 1 and ", K, ".")
  }
  w_topic <- if (!is.null(topic)) pmax(object$doc_topic_counts[keep, topic], 1e-6) else NULL

  # Compute statistic given a single posterior draw and binary group indicator g_ind
  stat_from_draw <- function(draw_obj, g_ind) {
    i1 <- (g_ind == 1L)
    i0 <- (g_ind == 0L)
    if (metric == "corpus_agenda_entropy") {
      p1 <- colMeans(draw_obj[i1, , drop = FALSE])
      p0 <- colMeans(draw_obj[i0, , drop = FALSE])
      h1 <- -sum(p1 * log(pmax(p1, 1e-300)))
      h0 <- -sum(p0 * log(pmax(p0, 1e-300)))
      return(c(g1 = h1, g0 = h0, diff = h1 - h0))
    }
    if (!is.null(topic) && metric %in% c("mean_within_entropy", "mean_granularity")) {
      m1 <- sum(w_topic[i1] * draw_obj[i1]) / sum(w_topic[i1])
      m0 <- sum(w_topic[i0] * draw_obj[i0]) / sum(w_topic[i0])
      return(c(g1 = m1, g0 = m0, diff = m1 - m0))
    }
    m1 <- mean(draw_obj[i1])
    m0 <- mean(draw_obj[i0])
    c(g1 = m1, g0 = m0, diff = m1 - m0)
  }

  draws_store <- vector("list", nsims)
  obs_g1 <- numeric(nsims)
  obs_g0 <- numeric(nsims)
  obs_diff <- numeric(nsims)

  for (s in seq_len(nsims)) {
    if (metric == "corpus_agenda_entropy") {
      th_s <- .sample_theta_once(object)[keep, , drop = FALSE]
      draws_store[[s]] <- th_s
    } else if (metric == "mean_doc_entropy") {
      th_s <- .sample_theta_once(object)[keep, , drop = FALSE]
      draws_store[[s]] <- as.numeric(-rowSums(th_s * log(pmax(th_s, 1e-300))))
    } else {
      lam_s <- if (has_gran) {
        lam_mu + matrix(stats::rnorm(D * K), nrow = D, ncol = K) * lam_sd
      } else {
        matrix(0.0, nrow = D, ncol = K)
      }
      if (metric == "mean_granularity") {
        if (!is.null(topic)) {
          draws_store[[s]] <- lam_s[keep, topic]
        } else {
          th_s <- .sample_theta_once(object)[keep, , drop = FALSE]
          draws_store[[s]] <- as.numeric(rowSums(th_s * lam_s[keep, , drop = FALSE]))
        }
      } else {
        H_s <- .Call("estm_compute_entropy_cpp", object$beta$logbeta, lam_s, PACKAGE = "ESTM")
        if (!is.null(topic)) {
          draws_store[[s]] <- H_s[keep, topic]
        } else {
          th_s <- .sample_theta_once(object)[keep, , drop = FALSE]
          draws_store[[s]] <- as.numeric(rowSums(th_s * H_s[keep, , drop = FALSE]))
        }
      }
    }
    st <- stat_from_draw(draws_store[[s]], g_bin)
    obs_g1[s] <- st["g1"]
    obs_g0[s] <- st["g0"]
    obs_diff[s] <- st["diff"]
  }

  est_diff <- mean(obs_diff)

  # Permutation null distribution (document-level or cluster-level block permutation)
  perm_mode <- "document"
  if (!is.null(cl_sub)) {
    # Check whether group is invariant within clusters
    u_cl <- unique(cl_sub)
    cl_g <- vapply(u_cl, function(cid) {
      vals <- unique(g_bin[cl_sub == cid])
      if (length(vals) == 1L) vals[1L] else -1L
    }, integer(1L))
    if (all(cl_g >= 0L)) {
      perm_mode <- "cluster"
      cl_map <- match(cl_sub, u_cl)
    } else {
      warning("group varies within some clusters; falling back to within-sample document permutation.")
    }
  }

  perm_diffs <- numeric(nperm)
  for (r in seq_len(nperm)) {
    s_idx <- ((r - 1L) %% nsims) + 1L
    if (perm_mode == "cluster") {
      g_cl_perm <- sample(cl_g, replace = FALSE)
      g_perm <- g_cl_perm[cl_map]
    } else {
      g_perm <- sample(g_bin, replace = FALSE)
    }
    perm_diffs[r] <- stat_from_draw(draws_store[[s_idx]], g_perm)["diff"]
  }

  p_perm <- (1.0 + sum(abs(perm_diffs) >= abs(est_diff))) / (nperm + 1.0)

  structure(
    list(
      metric = metric,
      topic = topic,
      group_var = group_label,
      level1 = lv1,
      level0 = lv0,
      n_group1 = sum(g_bin == 1L),
      n_group0 = sum(g_bin == 0L),
      perm_mode = perm_mode,
      n_clusters = if (perm_mode == "cluster") length(u_cl) else NA_integer_,
      estimate = est_diff,
      group1_mean = mean(obs_g1),
      group0_mean = mean(obs_g0),
      post_sd = stats::sd(obs_diff),
      ci_lower = stats::quantile(obs_diff, probs = 0.025, names = FALSE),
      ci_upper = stats::quantile(obs_diff, probs = 0.975, names = FALSE),
      p_perm = p_perm,
      nsims = nsims,
      nperm = nperm,
      obs_draws = obs_diff,
      perm_null = perm_diffs
    ),
    class = "estm_group_test"
  )
}

#' @export
print.estm_group_test <- function(x, ...) {
  top_txt <- if (!is.null(x$topic)) paste0(" (Topic", x$topic, ")") else ""
  cl_txt <- if (x$perm_mode == "cluster") sprintf(", %d clusters", x$n_clusters) else ""
  cat(sprintf(
    "ESTM Group Entropy Test: %s%s\n",
    x$metric, top_txt
  ))
  cat(sprintf(
    "  Contrast: %s = %s (n=%d) minus %s = %s (n=%d)\n",
    x$group_var, as.character(x$level1), x$n_group1,
    x$group_var, as.character(x$level0), x$n_group0
  ))
  cat(sprintf(
    "  Group means: %.4f vs %.4f | Difference = %+.4f (95%% posterior CI: [%+.4f, %+.4f])\n",
    x$group1_mean, x$group0_mean, x$estimate, x$ci_lower, x$ci_upper
  ))
  cat(sprintf(
    "  Permutation test (%s-level%s, nperm=%d, nsims=%d): two-sided p = %.4g\n",
    x$perm_mode, cl_txt, x$nperm, x$nsims, x$p_perm
  ))
  invisible(x)
}

#' @export
plot.estm_group_test <- function(x, engine = c("base", "ggplot2"), ...) {
  engine <- match.arg(engine)
  df <- data.frame(perm_diff = x$perm_null)
  title_txt <- sprintf(
    "Permutation Null: %s (%s: %s - %s, p = %.4g)",
    x$metric, x$group_var, as.character(x$level1), as.character(x$level0), x$p_perm
  )
  if (engine == "ggplot2") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("Package 'ggplot2' is required for engine = 'ggplot2'.")
    }
    p <- ggplot2::ggplot(df, ggplot2::aes(x = ggplot2::.data[["perm_diff"]])) +
      ggplot2::geom_histogram(bins = 30, fill = "#aec7e8", color = "#1f77b4", alpha = 0.85) +
      ggplot2::geom_vline(xintercept = x$estimate, color = "#d62728", linetype = "dashed", linewidth = 1) +
      ggplot2::labs(x = "Permuted Group Difference", y = "Count", title = title_txt) +
      ggplot2::theme_minimal()
    return(p)
  }
  xlim <- range(c(x$perm_null, x$estimate))
  graphics::hist(
    x$perm_null, breaks = 25, xlim = xlim,
    col = "#aec7e8", border = "#1f77b4",
    xlab = "Permuted Group Difference", main = title_txt, ...
  )
  graphics::abline(v = x$estimate, col = "#d62728", lty = 2, lwd = 2)
  invisible(df)
}
