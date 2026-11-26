#' Construct Structured Formula Presets for ESTM Modeling and Visualization
#'
#' Builds validated one-sided R formulas for common empirical covariate
#' specifications (group comparisons, linear trends, natural splines, GAM smooth
#' terms, interactions, and polynomials) and attaches structured metadata so
#' downstream \code{\link{tidy_effects}} and \code{plot()} methods automatically
#' choose appropriate layouts.
#'
#' @param type Preset type: one of \code{"group"}, \code{"linear"},
#'   \code{"spline"}, \code{"gam_smooth"}, \code{"interaction"}, or
#'   \code{"polynomial"}.
#' @param var Character name of the primary covariate.
#' @param by Optional character name of a moderating/grouping covariate
#'   (required when \code{type = "interaction"}; optional for \code{"gam_smooth"}).
#' @param controls Optional character vector of control variable names to
#'   include additively.
#' @param df Degrees of freedom for natural cubic splines (\code{splines::ns})
#'   when \code{type = "spline"} or \code{type = "interaction"} with
#'   \code{spline = TRUE} (default 4).
#' @param degree Polynomial degree when \code{type = "polynomial"} (default 2).
#' @param spline Logical; when \code{type = "interaction"}, whether to expand
#'   \code{var} using \code{splines::ns(var, df)} (default \code{FALSE}).
#' @param k Basis dimension for \code{mgcv::s()} when \code{type = "gam_smooth"}
#'   (default \code{-1} for automatic selection by \code{mgcv}).
#'
#' @return A one-sided \code{formula} with attribute \code{"estm_preset"}
#'   recording the structured specification.
#' @export
estm_formula <- function(type = c("group", "linear", "spline", "gam_smooth",
                                  "interaction", "polynomial"),
                         var,
                         by = NULL,
                         controls = NULL,
                         df = 4L,
                         degree = 2L,
                         spline = FALSE,
                         k = -1L) {
  type <- match.arg(type)
  if (missing(var) || !is.character(var) || length(var) != 1L || !nzchar(var)) {
    stop("var must be a single non-empty character variable name.")
  }

  main_term <- switch(
    type,
    group = var,
    linear = var,
    spline = sprintf("splines::ns(%s, df = %d)", var, as.integer(df)),
    gam_smooth = {
      if (!is.null(by) && nzchar(by)) {
        sprintf("s(%s, by = %s, k = %d) + %s", var, by, as.integer(k), by)
      } else {
        sprintf("s(%s, k = %d)", var, as.integer(k))
      }
    },
    polynomial = sprintf("poly(%s, %d, raw = TRUE)", var, as.integer(degree)),
    interaction = {
      if (is.null(by) || !is.character(by) || length(by) != 1L || !nzchar(by)) {
        stop("type = 'interaction' requires a single character variable name in 'by'.")
      }
      lhs <- if (isTRUE(spline)) sprintf("splines::ns(%s, df = %d)", var, as.integer(df)) else var
      sprintf("%s * %s", lhs, by)
    }
  )

  rhs_parts <- main_term
  if (!is.null(controls) && length(controls) > 0L) {
    controls <- as.character(controls)
    controls <- controls[nzchar(controls)]
    if (length(controls) > 0L) {
      rhs_parts <- c(rhs_parts, controls)
    }
  }

  f <- stats::as.formula(paste("~", paste(rhs_parts, collapse = " + ")), env = parent.frame())
  attr(f, "estm_preset") <- list(
    type = type,
    var = var,
    by = by,
    controls = controls,
    df = as.integer(df),
    degree = as.integer(degree),
    spline = isTRUE(spline),
    k = as.integer(k)
  )
  f
}

#' Estimate Prevalence, Granularity, and Dispersion Effects Together
#'
#' Convenience wrapper that runs \code{\link{estimate_prevalence}},
#' \code{\link{estimate_granularity}}, and \code{\link{estimate_dispersion}}
#' in a single call using a shared (or layer-specific) formula and consistent
#' regression settings (GLM/GAM family, variance estimator, and clustering).
#'
#' @param object A fitted \code{"estm"} model.
#' @param formula Default one-sided formula applied to all active layers unless
#'   overridden by layer-specific formulas.
#' @param metadata \code{data.frame} with one row per document.
#' @param topics Integer vector of topic indices (default all topics).
#' @param prevalence_formula Optional override formula for prevalence.
#' @param granularity_formula Optional override formula for granularity.
#' @param dispersion_formula Optional override formula for dispersion.
#' @param prevalence_family GLM/GAM family for prevalence: \code{"gaussian"}
#'   (default), \code{"quasibinomial"}, or \code{"gamma"}.
#' @param granularity_family GLM/GAM family for granularity (default \code{"gaussian"}).
#' @param dispersion_family GLM/GAM family for dispersion (default \code{"gaussian"}).
#' @param method Regression engine: \code{"glm"} (default) or \code{"gam"}.
#' @param vcov_type Covariance estimator: \code{"classical"} (default),
#'   \code{"HC1"}, or \code{"CR1"}.
#' @param cluster Optional cluster column name or vector for CR1 inference.
#' @param granularity_scale Scale for Layer 1: \code{"lambda"} (default),
#'   \code{"entropy"}, or \code{"tau"}.
#' @param granularity_weight Regression weighting for Layer 1:
#'   \code{"topic_count"} (default) or \code{"none"}.
#' @param dispersion_scale Scale for Layer 2: \code{"omega"} (default),
#'   \code{"scale"}, \code{"doc_entropy"}, \code{"doc_entropy_norm"}, or
#'   \code{"eff_topics"}.
#' @param nsims Number of Monte Carlo posterior draws (default 200).
#' @param seed Optional random seed.
#'
#' @return A list of class \code{"estm_all_effects"} containing
#'   \code{prevalence}, \code{granularity}, and \code{dispersion} effect objects.
#' @export
estimate_all_effects <- function(object,
                                 formula,
                                 metadata,
                                 topics = seq_len(object$K),
                                 prevalence_formula = formula,
                                 granularity_formula = formula,
                                 dispersion_formula = formula,
                                 prevalence_family = c("gaussian", "quasibinomial", "gamma"),
                                 granularity_family = c("gaussian", "quasibinomial", "gamma"),
                                 dispersion_family = c("gaussian", "quasibinomial", "gamma"),
                                 method = c("glm", "gam"),
                                 vcov_type = c("classical", "HC1", "CR1"),
                                 cluster = NULL,
                                 granularity_scale = c("lambda", "entropy", "tau"),
                                 granularity_weight = c("topic_count", "none"),
                                 dispersion_scale = c("omega", "scale", "doc_entropy",
                                                      "doc_entropy_norm", "eff_topics"),
                                 nsims = 200L,
                                 seed = NULL) {
  if (!inherits(object, "estm")) stop("object must be a fitted 'estm' model.")
  prevalence_family <- match.arg(prevalence_family)
  granularity_family <- match.arg(granularity_family)
  dispersion_family <- match.arg(dispersion_family)
  method <- match.arg(method)
  vcov_type <- match.arg(vcov_type)
  granularity_scale <- match.arg(granularity_scale)
  granularity_weight <- match.arg(granularity_weight)
  dispersion_scale <- match.arg(dispersion_scale)

  ef_prev <- estimate_prevalence(
    object, formula = prevalence_formula, metadata = metadata,
    topics = topics, family = prevalence_family, method = method,
    vcov_type = vcov_type, cluster = cluster, nsims = nsims, seed = seed
  )

  ef_gran <- if (object$granularity$mode != "none") {
    estimate_granularity(
      object, formula = granularity_formula, metadata = metadata,
      topics = topics, scale = granularity_scale, weight = granularity_weight,
      family = granularity_family, method = method,
      vcov_type = vcov_type, cluster = cluster,
      nsims = nsims, seed = if (is.null(seed)) NULL else seed + 1L
    )
  } else {
    NULL
  }

  disp_sc <- if (object$dispersion$mode == "none" && dispersion_scale %in% c("omega", "scale")) {
    "doc_entropy"
  } else {
    dispersion_scale
  }
  ef_disp <- estimate_dispersion(
    object, formula = dispersion_formula, metadata = metadata,
    scale = disp_sc, family = dispersion_family, method = method,
    vcov_type = vcov_type, cluster = cluster,
    nsims = nsims, seed = if (is.null(seed)) NULL else seed + 2L
  )

  structure(
    list(
      prevalence = ef_prev,
      granularity = ef_gran,
      dispersion = ef_disp,
      formula = formula
    ),
    class = "estm_all_effects"
  )
}

#' Compute First-Difference Contrasts from an ESTM Effect Object
#'
#' Computes exact Monte Carlo posterior contrasts comparing \code{level1}
#' against \code{level0} for a focal covariate across topics or document-level
#' outcomes. Supports Average Marginal Effects (\code{"ame"}, response scale),
#' Marginal Effects at Means (\code{"at_means"}, response scale), and
#' linear-predictor contrasts (\code{"link"}) across Gaussian, Quasibinomial,
#' Gamma, and GAM specifications.
#'
#' @param effect An \code{"estm_effect"} object.
#' @param covariate Character name of the focal covariate.
#' @param level1 Upper or comparison value of \code{covariate}.
#' @param level0 Reference value of \code{covariate}.
#' @param topics Optional subset of topic indices or names.
#' @param type Contrast definition: \code{"ame"} (default, average marginal
#'   first difference on the response scale), \code{"at_means"} (response-scale
#'   first difference holding other covariates at sample means/reference levels),
#'   or \code{"link"} (linear-predictor scale difference).
#'
#' @return A tidy \code{data.frame} of class \code{c("estm_contrast", "data.frame")}
#'   with columns \code{topic}, \code{contrast}, \code{contrast_type},
#'   \code{estimate}, \code{std_error}, \code{z_value}, \code{p_value},
#'   \code{p_adj}, \code{ci_lower}, \code{ci_upper}, \code{target}, and
#'   \code{scale}.
#' @export
contrast_effects <- function(effect, covariate, level1, level0,
                             topics = NULL,
                             type = c("ame", "at_means", "link")) {
  if (!inherits(effect, "estm_effect")) stop("effect must be an 'estm_effect' object.")
  type <- match.arg(type)
  if (!covariate %in% names(effect$metadata)) {
    stop("covariate '", covariate, "' not found in effect$metadata.")
  }

  keys <- names(effect$tables)
  if (!is.null(topics) && !(effect$target %in% c("dispersion", "doc_entropy"))) {
    want <- if (is.numeric(topics)) paste0("Topic", as.integer(topics)) else as.character(topics)
    keys <- intersect(keys, want)
  }
  if (length(keys) == 0L) stop("No matching topics found.")

  meta <- effect$metadata
  fam <- if (!is.null(effect$family)) effect$family else "gaussian"

  set_cov <- function(df, val) {
    if (is.factor(meta[[covariate]])) {
      df[[covariate]] <- factor(val, levels = levels(meta[[covariate]]))
    } else {
      df[[covariate]] <- val
    }
    df
  }

  if (type == "ame" || type == "link") {
    nd1 <- set_cov(meta, level1)
    nd0 <- set_cov(meta, level0)
    X1 <- .build_effect_newdata_matrix(effect, nd1)
    X0 <- .build_effect_newdata_matrix(effect, nd0)
  } else {
    make_mean_row <- function(val) {
      nd <- meta[1L, , drop = FALSE]
      for (col in names(nd)) {
        if (col == covariate) {
          nd <- set_cov(nd, val)
        } else if (is.numeric(meta[[col]])) {
          nd[[col]] <- mean(meta[[col]], na.rm = TRUE)
        } else if (is.factor(meta[[col]])) {
          nd[[col]] <- factor(levels(meta[[col]])[1L], levels = levels(meta[[col]]))
        } else {
          nd[[col]] <- meta[[col]][1L]
        }
      }
      nd
    }
    X1 <- .build_effect_newdata_matrix(effect, make_mean_row(level1))
    X0 <- .build_effect_newdata_matrix(effect, make_mean_row(level0))
  }

  rows <- lapply(keys, function(nm) {
    B_mat <- effect$draws[[nm]] # nsims x p
    if (type == "link" || fam == "gaussian") {
      dx <- colMeans(X1 - X0)
      diffs <- as.numeric(B_mat %*% dx)
    } else {
      eta1 <- X1 %*% t(B_mat) # nrow x nsims
      eta0 <- X0 %*% t(B_mat)
      diffs <- colMeans(.inv_link(eta1, fam) - .inv_link(eta0, fam))
    }
    est <- mean(diffs)
    se <- stats::sd(diffs)
    z <- est / pmax(se, 1e-12)
    pval <- 2.0 * stats::pnorm(-abs(z))
    data.frame(
      topic = nm,
      contrast = sprintf("%s: %s - %s", covariate, as.character(level1), as.character(level0)),
      contrast_type = type,
      estimate = est,
      std_error = se,
      z_value = z,
      p_value = pval,
      ci_lower = stats::quantile(diffs, probs = 0.025, names = FALSE),
      ci_upper = stats::quantile(diffs, probs = 0.975, names = FALSE),
      target = effect$target,
      scale = effect$scale,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$p_adj <- if (nrow(out) > 1L) stats::p.adjust(out$p_value, method = "BH") else out$p_value
  out <- out[, c("topic", "contrast", "contrast_type", "estimate", "std_error",
                 "z_value", "p_value", "p_adj", "ci_lower", "ci_upper", "target", "scale")]
  rownames(out) <- NULL
  class(out) <- c("estm_contrast", "data.frame")
  attr(out, "covariate") <- covariate
  attr(out, "level1") <- level1
  attr(out, "level0") <- level0
  out
}

#' @export
plot.estm_contrast <- function(x, engine = c("base", "ggplot2"), sort = TRUE, ...) {
  engine <- match.arg(engine)
  df <- as.data.frame(x)
  if (isTRUE(sort) && nrow(df) > 1L) {
    df <- df[order(df$estimate), , drop = FALSE]
  }
  df$topic <- factor(df$topic, levels = df$topic)
  xlab_txt <- sprintf("Contrast in %s (%s, %s): %s",
                      df$target[1L], df$scale[1L], df$contrast_type[1L], df$contrast[1L])

  if (engine == "ggplot2") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("Package 'ggplot2' is required for engine = 'ggplot2'.")
    }
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = ggplot2::.data[["estimate"]],
        y = ggplot2::.data[["topic"]]
      )
    ) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      ggplot2::geom_errorbarh(
        ggplot2::aes(
          xmin = ggplot2::.data[["ci_lower"]],
          xmax = ggplot2::.data[["ci_upper"]]
        ),
        height = 0.2, linewidth = 0.7, color = "#1f77b4"
      ) +
      ggplot2::geom_point(size = 2.6, color = "#1f77b4") +
      ggplot2::labs(x = xlab_txt, y = NULL, title = "ESTM Contrasts") +
      ggplot2::theme_minimal()
    return(p)
  }

  n_t <- nrow(df)
  xlim <- range(c(df$ci_lower, df$ci_upper, 0))
  old_mar <- graphics::par("mar")
  on.exit(graphics::par(mar = old_mar))
  graphics::par(mar = c(4.5, 7, 3, 2))
  graphics::plot(
    df$estimate, seq_len(n_t),
    xlim = xlim, ylim = c(0.5, n_t + 0.5),
    yaxt = "n", pch = 19, col = "#1f77b4",
    xlab = xlab_txt, ylab = "",
    main = "ESTM Contrasts", ...
  )
  graphics::abline(v = 0, lty = 2, col = "gray50")
  graphics::segments(df$ci_lower, seq_len(n_t), df$ci_upper, seq_len(n_t), lwd = 2, col = "#1f77b4")
  graphics::axis(2L, at = seq_len(n_t), labels = as.character(df$topic), las = 1)
  invisible(df)
}
