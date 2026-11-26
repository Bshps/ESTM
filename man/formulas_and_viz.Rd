\name{formulas_and_viz}
\alias{estm_formula}
\alias{estimate_all_effects}
\alias{contrast_effects}
\alias{plot.estm_contrast}
\alias{tidy_topics}
\alias{tidy_documents}
\alias{tidy_effects}
\alias{tidy_word_shift}
\alias{find_exemplars}
\alias{plot_dual_effects}
\title{Formula Presets, Tidy Extractors, and Publication Visualization for ESTM}
\description{
Provides structured formula presets (\code{estm_formula}), unified multi-layer
effect estimation (\code{estimate_all_effects}), first-difference and average
marginal effect contrasts (\code{contrast_effects}), tidy \code{ggplot2}-ready
data extractors (\code{tidy_topics}, \code{tidy_documents},
\code{tidy_effects}, \code{tidy_word_shift}), qualitative exemplar retrieval
(\code{find_exemplars}), and the ESTM effect plane
(\code{plot_dual_effects}).
}
\usage{
estm_formula(type = c("group", "linear", "spline", "gam_smooth",
                      "interaction", "polynomial"),
             var, by = NULL, controls = NULL, df = 4L, degree = 2L,
             spline = FALSE, k = -1L)

estimate_all_effects(object, formula, metadata, topics = seq_len(object$K),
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
                     nsims = 200L, seed = NULL)

contrast_effects(effect, covariate, level1, level0, topics = NULL,
                 type = c("ame", "at_means", "link"))

\method{plot}{estm_contrast}(x, engine = c("base", "ggplot2"), sort = TRUE, ...)

tidy_topics(object, n_words = 5L)

tidy_documents(object, metadata = NULL, add_quadrant = TRUE)

tidy_effects(effect, topics = NULL, covariate = NULL, moderator = NULL,
             n_grid = 50L, exclude_intercept = FALSE)

tidy_word_shift(object, topic = 1L, lambda_values = c(-0.75, 0, 0.75), n = 10L)

find_exemplars(object, topic = 1L, texts = NULL, n = 3L, min_theta = 0.20)

plot_dual_effects(prev_effect, gran_effect = NULL, term = NULL,
                  engine = c("base", "ggplot2"), ...)
}
\arguments{
  \item{type}{For \code{estm_formula}: preset type (\code{"group"},
    \code{"linear"}, \code{"spline"}, \code{"gam_smooth"},
    \code{"interaction"}, or \code{"polynomial"}). For \code{contrast_effects}:
    contrast scale (\code{"ame"}, \code{"at_means"}, or \code{"link"}).}
  \item{var}{Primary covariate name.}
  \item{by}{Moderator covariate name.}
  \item{controls}{Optional character vector of additive control variables.}
  \item{df}{Spline degrees of freedom (default 4).}
  \item{degree}{Polynomial degree (default 2).}
  \item{spline}{Logical; expand \code{var} with a natural spline inside an interaction.}
  \item{k}{Basis dimension for \code{mgcv::s()} when \code{type = "gam_smooth"}.}
  \item{object}{A fitted \code{"estm"} model.}
  \item{formula}{Default one-sided covariate formula.}
  \item{metadata}{\code{data.frame} of document covariates.}
  \item{topics}{Integer vector or character vector of topic names.}
  \item{prevalence_formula, granularity_formula, dispersion_formula}{Optional layer-specific formula overrides.}
  \item{prevalence_family, granularity_family, dispersion_family}{GLM/GAM response families.}
  \item{method}{Regression engine: \code{"glm"} (default) or \code{"gam"}.}
  \item{vcov_type}{Variance estimator: \code{"classical"} (default), \code{"HC1"}, or \code{"CR1"}.}
  \item{cluster}{Optional cluster column name or vector for CR1 inference.}
  \item{granularity_scale}{Scale for Layer 1 effects.}
  \item{granularity_weight}{Weighting for Layer 1 regression.}
  \item{dispersion_scale}{Scale for Layer 2 effects.}
  \item{nsims}{Number of Monte Carlo posterior draws.}
  \item{seed}{Optional random seed.}
  \item{effect}{An \code{"estm_effect"} object.}
  \item{covariate}{Focal covariate name (or \code{"auto"}).}
  \item{level1, level0}{Contrast levels for \code{covariate}.}
  \item{x}{An \code{"estm_contrast"} object.}
  \item{engine}{Plotting backend: \code{"base"} or \code{"ggplot2"}.}
  \item{sort}{Logical; sort topics by effect size.}
  \item{n_words, n}{Number of top words or exemplars.}
  \item{add_quadrant}{Logical; add 2x2 entropy typology quadrants.}
  \item{moderator}{Optional moderating variable name (or \code{"auto"}).}
  \item{n_grid}{Grid resolution for continuous prediction curves.}
  \item{exclude_intercept}{Logical; exclude intercept term from coefficient table.}
  \item{topic}{Integer topic index.}
  \item{lambda_values}{Numeric vector of granularity values.}
  \item{texts}{Optional character vector of raw document texts.}
  \item{min_theta}{Minimum topic proportion for active-document exemplar ranking.}
  \item{prev_effect, gran_effect}{\code{"estm_effect"} objects (or an
    \code{"estm_all_effects"} bundle in \code{prev_effect}).}
  \item{term}{Coefficient term name to compare on the dual-effect plane.}
  \item{...}{Additional graphical parameters.}
}
\value{
Structured formulas, tidy data frames, exemplar lists, or plots depending on
the function called.
}
