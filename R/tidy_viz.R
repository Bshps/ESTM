#' Tidy Topic-Level Summary Table (ggplot2-Ready)
#'
#' Extracts a tidy \code{data.frame} of topic-level properties combining
#' corpus prevalence, baseline word entropy \eqn{H(\beta_k)}, cross-document
#' granularity dispersion, and top representative terms.
#'
#' @param object A fitted \code{"estm"} model.
#' @param n_words Number of top words to concatenate into summary labels (default 5).
#'
#' @return A \code{data.frame} with one row per topic.
#' @export
tidy_topics <- function(object, n_words = 5L) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  tw <- top_words(object, n = n_words)
  K <- object$K
  data.frame(
    topic_id = seq_len(K),
    topic = paste0("Topic", seq_len(K)),
    prevalence = as.numeric(colMeans(object$theta)),
    base_entropy = as.numeric(object$beta$topic_entropy),
    base_entropy_norm = as.numeric(object$beta$topic_entropy) / log(object$V),
    granularity_sd = apply(object$granularity$mean, 2L, stats::sd),
    granularity_prior_sd = sqrt(pmax(object$granularity$prior_var, 0)),
    top_prob = apply(tw$prob, 1L, paste, collapse = ", "),
    top_frex = apply(tw$frex, 1L, paste, collapse = ", "),
    stringsAsFactors = FALSE
  )
}

#' Tidy Document-Level Entropy & Typology Table (ggplot2-Ready)
#'
#' Extracts document-level between-topic entropy, latent dispersion, within-topic
#' granularity/entropy, dominant topic, and the 2x2 discourse typology
#' quadrant (split at sample medians), optionally joined with document metadata
#' for direct \code{ggplot2} visualization.
#'
#' @param object A fitted \code{"estm"} model.
#' @param metadata Optional \code{data.frame} with \code{object$D} rows to bind.
#' @param add_quadrant Logical; classify documents into the 2x2 discourse
#'   typology quadrants (default \code{TRUE}).
#'
#' @return A tidy \code{data.frame} with one row per document.
#' @export
tidy_documents <- function(object, metadata = NULL, add_quadrant = TRUE) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  df <- doc_entropy(object, normalized = TRUE)
  df$eff_topics <- exp(df$between_topic_entropy)
  df$dominant_topic_id <- max.col(object$theta, ties.method = "first")
  df$dominant_topic <- paste0("Topic", df$dominant_topic_id)
  df$dominant_theta <- object$theta[cbind(seq_len(object$D), df$dominant_topic_id)]
  df$dominant_lambda <- object$granularity$mean[cbind(seq_len(object$D), df$dominant_topic_id)]

  if (isTRUE(add_quadrant)) {
    med_b <- stats::median(df$between_topic_entropy_norm)
    med_g <- stats::median(df$weighted_granularity)
    df$quadrant <- ifelse(
      df$between_topic_entropy_norm <= med_b & df$weighted_granularity >= med_g,
      "Deep Specialist",
      ifelse(
        df$between_topic_entropy_norm <= med_b & df$weighted_granularity < med_g,
        "Narrow Generalist",
        ifelse(
          df$between_topic_entropy_norm > med_b & df$weighted_granularity >= med_g,
          "Multi-Domain Specialist",
          "Broad Generalist"
        )
      )
    )
    df$quadrant <- factor(
      df$quadrant,
      levels = c("Deep Specialist", "Multi-Domain Specialist",
                 "Narrow Generalist", "Broad Generalist")
    )
  }

  if (!is.null(metadata)) {
    meta_df <- as.data.frame(metadata)
    if (nrow(meta_df) != object$D) {
      stop("metadata must have ", object$D, " rows.")
    }
    overlap <- intersect(names(df), names(meta_df))
    if (length(overlap) > 0L) {
      names(meta_df)[match(overlap, names(meta_df))] <- paste0("meta_", overlap)
    }
    df <- cbind(df, meta_df)
  }
  rownames(df) <- NULL
  df
}

#' Tidy Coefficient Table or Predicted Effect Curves (ggplot2-Ready)
#'
#' Converts an \code{"estm_effect"} object into a tidy \code{data.frame} ready
#' for custom \code{ggplot2} plotting. When \code{covariate = NULL}, returns the
#' posterior regression coefficient summary across topics; when \code{covariate}
#' (and optionally \code{moderator}) is supplied, computes Monte Carlo predicted
#' means and 95\% intervals across a covariate grid (automatically inheriting
#' preset metadata from \code{\link{estm_formula}} if present).
#'
#' @param effect An \code{"estm_effect"} object.
#' @param topics Optional integer vector or character vector of topic names.
#' @param covariate Optional name of focal covariate for prediction curves. If
#'   \code{"auto"}, reads \code{var} from \code{attr(effect$formula, "estm_preset")}.
#' @param moderator Optional name of grouping/moderating covariate for interaction
#'   curves. If \code{"auto"}, reads \code{by} from \code{estm_preset}.
#' @param n_grid Number of grid points for continuous covariates (default 50).
#' @param exclude_intercept Logical; drop \code{"(Intercept)"} from coefficient
#'   table when other terms exist (default \code{FALSE}).
#'
#' @return A tidy \code{data.frame}.
#' @export
tidy_effects <- function(effect,
                         topics = NULL,
                         covariate = NULL,
                         moderator = NULL,
                         n_grid = 50L,
                         exclude_intercept = FALSE) {
  if (!inherits(effect, "estm_effect")) stop("effect must be an 'estm_effect' object.")

  preset <- attr(effect$formula, "estm_preset")
  if (identical(covariate, "auto") && !is.null(preset)) covariate <- preset$var
  if (identical(moderator, "auto") && !is.null(preset)) moderator <- preset$by

  keys <- names(effect$tables)
  if (!is.null(topics) && effect$target != "dispersion") {
    want <- if (is.numeric(topics)) paste0("Topic", as.integer(topics)) else as.character(topics)
    keys <- intersect(keys, want)
  }
  if (length(keys) == 0L) stop("No matching topics found.")

  if (is.null(covariate)) {
    rows <- lapply(keys, function(nm) {
      tb <- effect$tables[[nm]]
      if (isTRUE(exclude_intercept) && nrow(tb) > 1L && tb$term[1L] == "(Intercept)") {
        tb <- tb[-1L, , drop = FALSE]
      }
      tb$topic <- nm
      tb$target <- effect$target
      tb$scale <- effect$scale
      tb[, c("topic", "term", "estimate", "std_error", "z_value", "p_value",
             "p_adj", "ci_lower", "ci_upper", "target", "scale")]
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    return(out)
  }

  meta <- effect$metadata
  if (!covariate %in% names(meta)) stop("covariate '", covariate, "' not found in metadata.")
  if (!is.null(moderator) && !moderator %in% names(meta)) {
    stop("moderator '", moderator, "' not found in metadata.")
  }

  vals <- meta[[covariate]]
  is_cat <- is.factor(vals) || is.character(vals) || length(unique(vals)) <= 5L
  grid_x <- if (is_cat) sort(unique(vals)) else seq(min(vals), max(vals), length.out = as.integer(n_grid))

  if (!is.null(moderator)) {
    mvals <- meta[[moderator]]
    if (is.factor(mvals) || is.character(mvals) || length(unique(mvals)) <= 6L) {
      grid_m <- sort(unique(mvals))
    } else {
      grid_m <- as.numeric(stats::quantile(mvals, probs = c(0.1, 0.5, 0.9), na.rm = TRUE))
    }
    comb <- expand.grid(x = grid_x, mod = grid_m, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  } else {
    comb <- data.frame(x = grid_x, stringsAsFactors = FALSE)
  }

  newdata <- meta[rep(1L, nrow(comb)), , drop = FALSE]
  for (col in names(newdata)) {
    if (col == covariate) {
      if (is.factor(meta[[col]])) {
        newdata[[col]] <- factor(comb$x, levels = levels(meta[[col]]))
      } else {
        newdata[[col]] <- comb$x
      }
    } else if (!is.null(moderator) && col == moderator) {
      if (is.factor(meta[[col]])) {
        newdata[[col]] <- factor(comb$mod, levels = levels(meta[[col]]))
      } else {
        newdata[[col]] <- comb$mod
      }
    } else if (is.numeric(meta[[col]])) {
      newdata[[col]] <- mean(meta[[col]], na.rm = TRUE)
    } else if (is.factor(meta[[col]])) {
      newdata[[col]] <- factor(levels(meta[[col]])[1L], levels = levels(meta[[col]]))
    } else {
      newdata[[col]] <- meta[[col]][1L]
    }
  }

  X_new <- .build_effect_newdata_matrix(effect, newdata)
  fam <- if (!is.null(effect$family)) effect$family else "gaussian"

  rows <- lapply(keys, function(nm) {
    eta_preds <- X_new %*% t(effect$draws[[nm]])
    preds <- .inv_link(eta_preds, fam)
    df_k <- data.frame(
      topic = nm,
      x = comb$x,
      mean = rowMeans(preds),
      ci_lower = apply(preds, 1L, stats::quantile, probs = 0.025, names = FALSE),
      ci_upper = apply(preds, 1L, stats::quantile, probs = 0.975, names = FALSE),
      target = effect$target,
      scale = effect$scale,
      stringsAsFactors = FALSE
    )
    if (!is.null(moderator)) {
      df_k$moderator <- as.character(comb$mod)
    }
    df_k
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "covariate") <- covariate
  attr(out, "moderator") <- moderator
  attr(out, "is_categorical") <- is_cat
  out
}

#' Inspect How Topic Word Probabilities Zoom Across Granularity Levels
#'
#' Evaluates a topic's tilted word distribution
#' \eqn{\beta_{k,v}(e^\lambda) \propto \beta_{k,v}^{\exp(\lambda)}} across
#' user-specified \code{lambda_values}, returning a tidy \code{data.frame}
#' showing how probability mass concentrates on core terms as granularity rises.
#'
#' @param object A fitted \code{"estm"} model.
#' @param topic Integer topic index (default 1).
#' @param lambda_values Numeric vector of \eqn{\lambda} values to compare
#'   (default \code{c(-0.75, 0, 0.75)}).
#' @param n Number of top baseline words to include (default 10).
#'
#' @return A tidy \code{data.frame} with columns \code{topic}, \code{lambda},
#'   \code{regime}, \code{entropy}, \code{word}, \code{prob}, and \code{rank}.
#' @export
tidy_word_shift <- function(object, topic = 1L, lambda_values = c(-0.75, 0, 0.75), n = 10L) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  k <- as.integer(topic)
  if (k < 1L || k > object$K) stop("topic must be between 1 and ", object$K, ".")
  u_k <- object$beta$logbeta[k, ]
  top_idx <- order(u_k, decreasing = TRUE)[seq_len(min(as.integer(n), object$V))]

  rows <- lapply(lambda_values, function(lam) {
    tau <- exp(lam)
    lu <- tau * u_k
    lu <- lu - max(lu)
    p <- exp(lu)
    p <- p / sum(p)
    H_val <- -sum(p * log(pmax(p, 1e-300)))
    lbl <- sprintf("lambda = %.2f (H = %.2f)", lam, H_val)
    data.frame(
      topic = paste0("Topic", k),
      lambda = lam,
      regime = lbl,
      entropy = H_val,
      word = object$vocab[top_idx],
      prob = p[top_idx],
      rank = seq_along(top_idx),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Find Exemplar Documents for Qualitative Close Reading
#'
#' Retrieves representative high-granularity (focused/specialized),
#' low-granularity (broad/general), and high-prevalence documents for a given
#' topic to support qualitative validation in empirical research.
#'
#' @param object A fitted \code{"estm"} model.
#' @param topic Integer topic index (default 1).
#' @param texts Optional character vector of original document texts (length \code{object$D}).
#' @param n Number of exemplar documents per category (default 3).
#' @param min_theta Minimum topic proportion \eqn{\theta_{d,k}} required for a
#'   document to qualify as active when ranking granularity (default 0.20).
#'
#' @return A list with \code{high_granularity}, \code{low_granularity}, and
#'   \code{high_prevalence} data frames.
#' @export
find_exemplars <- function(object, topic = 1L, texts = NULL, n = 3L, min_theta = 0.20) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  k <- as.integer(topic)
  if (k < 1L || k > object$K) stop("topic must be between 1 and ", object$K, ".")
  if (!is.null(texts) && length(texts) != object$D) {
    stop("texts must have length ", object$D, ".")
  }

  th_k <- object$theta[, k]
  lam_k <- object$granularity$mean[, k]
  ent_k <- object$granularity$entropy[, k]

  active <- which(th_k >= min_theta)
  if (length(active) < n) {
    active <- order(th_k, decreasing = TRUE)[seq_len(min(object$D, max(n * 3L, 10L)))]
  }

  build_tbl <- function(idx) {
    df <- data.frame(
      doc_idx = idx,
      doc = object$docnames[idx],
      theta = th_k[idx],
      lambda = lam_k[idx],
      entropy = ent_k[idx],
      stringsAsFactors = FALSE
    )
    if (!is.null(texts)) df$text <- as.character(texts[idx])
    rownames(df) <- NULL
    df
  }

  n_take <- min(as.integer(n), length(active))
  hi_g <- active[order(lam_k[active], decreasing = TRUE)[seq_len(n_take)]]
  lo_g <- active[order(lam_k[active], decreasing = FALSE)[seq_len(n_take)]]
  hi_p <- order(th_k, decreasing = TRUE)[seq_len(min(as.integer(n), object$D))]

  list(
    topic = paste0("Topic", k),
    high_granularity = build_tbl(hi_g),
    low_granularity = build_tbl(lo_g),
    high_prevalence = build_tbl(hi_p)
  )
}

#' Plot the Dual-Effect Plane: Prevalence Effect vs. Granularity Effect
#'
#' Visualizes how a single covariate simultaneously shifts \emph{how much} each
#' topic is discussed (prevalence effect on the x-axis) and \emph{how specifically}
#' it is discussed (granularity effect on the y-axis), with 95\% cross-hair
#' uncertainty intervals.
#'
#' @param prev_effect An \code{"estm_effect"} object from \code{\link{estimate_prevalence}}
#'   (or an \code{"estm_all_effects"} bundle from \code{\link{estimate_all_effects}}).
#' @param gran_effect An \code{"estm_effect"} object from \code{\link{estimate_granularity}}
#'   (ignored when \code{prev_effect} is an \code{"estm_all_effects"} bundle).
#' @param term Character name of the regression coefficient to compare (defaults
#'   to the first non-intercept term).
#' @param engine Plotting engine: \code{"base"} (default) or \code{"ggplot2"}.
#' @param ... Additional graphical parameters passed to base \code{plot()}.
#'
#' @return If \code{engine = "ggplot2"}, returns a \code{ggplot} object;
#'   otherwise invisibly returns the merged tidy \code{data.frame}.
#' @export
plot_dual_effects <- function(prev_effect,
                              gran_effect = NULL,
                              term = NULL,
                              engine = c("base", "ggplot2"),
                              ...) {
  engine <- match.arg(engine)
  if (inherits(prev_effect, "estm_all_effects")) {
    gran_effect <- prev_effect$granularity
    prev_effect <- prev_effect$prevalence
  }
  if (!inherits(prev_effect, "estm_effect") || !inherits(gran_effect, "estm_effect")) {
    stop("Provide 'estm_effect' objects for prevalence and granularity (or an 'estm_all_effects' bundle).")
  }

  tp <- tidy_effects(prev_effect, exclude_intercept = TRUE)
  tg <- tidy_effects(gran_effect, exclude_intercept = TRUE)
  if (is.null(term)) {
    common_terms <- intersect(unique(tp$term), unique(tg$term))
    if (length(common_terms) == 0L) stop("No shared regression terms between prevalence and granularity effects.")
    term <- common_terms[1L]
  }
  tp <- tp[tp$term == term, , drop = FALSE]
  tg <- tg[tg$term == term, , drop = FALSE]
  df <- merge(tp, tg, by = "topic", suffixes = c("_prev", "_gran"))
  if (nrow(df) == 0L) stop("Term '", term, "' not found in both effect objects.")

  xlab_txt <- sprintf("Effect of '%s' on Prevalence (%s)", term, prev_effect$scale)
  ylab_txt <- sprintf("Effect of '%s' on Granularity (%s)", term, gran_effect$scale)

  if (engine == "ggplot2") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("Package 'ggplot2' is required for engine = 'ggplot2'.")
    }
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = ggplot2::.data[["estimate_prev"]],
        y = ggplot2::.data[["estimate_gran"]],
        label = ggplot2::.data[["topic"]]
      )
    ) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray55") +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray55") +
      ggplot2::geom_errorbar(
        ggplot2::aes(
          ymin = ggplot2::.data[["ci_lower_gran"]],
          ymax = ggplot2::.data[["ci_upper_gran"]]
        ),
        width = 0, alpha = 0.65, color = "#1f77b4"
      ) +
      ggplot2::geom_errorbarh(
        ggplot2::aes(
          xmin = ggplot2::.data[["ci_lower_prev"]],
          xmax = ggplot2::.data[["ci_upper_prev"]]
        ),
        height = 0, alpha = 0.65, color = "#1f77b4"
      ) +
      ggplot2::geom_point(size = 3, color = "#d62728") +
      ggplot2::geom_text(vjust = -0.8, size = 3.3) +
      ggplot2::labs(
        x = xlab_txt, y = ylab_txt,
        title = sprintf("ESTM Effect Plane (%s)", term)
      ) +
      ggplot2::theme_minimal()
    return(p)
  }

  xlim <- range(c(df$ci_lower_prev, df$ci_upper_prev, 0))
  ylim <- range(c(df$ci_lower_gran, df$ci_upper_gran, 0))
  xpad <- max(diff(xlim) * 0.10, 0.01)
  ypad <- max(diff(ylim) * 0.12, 0.02)
  graphics::plot(
    df$estimate_prev, df$estimate_gran,
    xlim = c(xlim[1L] - xpad, xlim[2L] + xpad),
    ylim = c(ylim[1L] - ypad, ylim[2L] + ypad),
    pch = 19, col = "#d62728",
    xlab = xlab_txt, ylab = ylab_txt,
    main = sprintf("ESTM Effect Plane (%s)", term), ...
  )
  graphics::abline(h = 0, v = 0, lty = 2, col = "gray55")
  graphics::segments(df$ci_lower_prev, df$estimate_gran, df$ci_upper_prev, df$estimate_gran,
                     col = "#1f77b4", lwd = 1.5)
  graphics::segments(df$estimate_prev, df$ci_lower_gran, df$estimate_prev, df$ci_upper_gran,
                     col = "#1f77b4", lwd = 1.5)
  graphics::text(df$estimate_prev, df$estimate_gran, labels = df$topic, pos = 3, cex = 0.85)
  invisible(df)
}
