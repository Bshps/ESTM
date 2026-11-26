\name{estimate_effects}
\alias{estimate_prevalence}
\alias{estimate_granularity}
\alias{estimate_dispersion}
\alias{print.estm_effect}
\alias{summary.estm_effect}
\alias{plot.estm_effect}
\title{Covariate Effect Estimation for ESTM}
\description{
Estimates covariate relationships with topic prevalence (\code{theta}),
within-topic word granularity (\code{lambda}, \code{tau}, or exact Shannon
entropy), and between-topic dispersion (\code{omega}, scale, document topic
entropy, or effective topic count) via the method of composition. Supports
Gaussian (OLS/WLS), Quasibinomial (fractional logit), and Gamma (log-link)
generalized linear models, penalized generalized additive models
(\code{mgcv::gam} with REML), classical, HC1, and CR1 cluster-robust variance
estimators, and Benjamini-Hochberg FDR adjustment across topics.
}
\usage{
estimate_prevalence(object, formula, metadata, topics = seq_len(object$K),
                    family = c("gaussian", "quasibinomial", "gamma"),
                    method = c("glm", "gam"),
                    vcov_type = c("classical", "HC1", "CR1"),
                    cluster = NULL, nsims = 200L, seed = NULL)

estimate_granularity(object, formula, metadata, topics = seq_len(object$K),
                     scale = c("lambda", "entropy", "tau"),
                     weight = c("topic_count", "none"),
                     family = c("gaussian", "quasibinomial", "gamma"),
                     method = c("glm", "gam"),
                     vcov_type = c("classical", "HC1", "CR1"),
                     cluster = NULL, nsims = 200L, seed = NULL)

estimate_dispersion(object, formula, metadata,
                    scale = c("omega", "scale", "doc_entropy",
                              "doc_entropy_norm", "eff_topics"),
                    family = c("gaussian", "quasibinomial", "gamma"),
                    method = c("glm", "gam"),
                    vcov_type = c("classical", "HC1", "CR1"),
                    cluster = NULL, nsims = 200L, seed = NULL)

\method{print}{estm_effect}(x, ...)
\method{summary}{estm_effect}(object, topics = NULL, ...)
\method{plot}{estm_effect}(x, topic = NULL, covariate = NULL, moderator = NULL,
     engine = c("base", "ggplot2"), ...)
}
\arguments{
  \item{object}{A fitted \code{"estm"} model (or \code{"estm_effect"} for \code{summary}).}
  \item{formula}{One-sided covariate formula (supports \code{s(...)} when
    \code{method = "gam"}).}
  \item{metadata}{\code{data.frame} with one row per document.}
  \item{topics}{Integer vector of topic indices.}
  \item{scale}{Outcome scale for granularity or dispersion effects.}
  \item{weight}{Regression weighting for granularity effects:
    \code{"topic_count"} (default) or \code{"none"}.}
  \item{family}{Response family: \code{"gaussian"} (default),
    \code{"quasibinomial"} (fractional logit), or \code{"gamma"} (log-link).}
  \item{method}{Regression engine: \code{"glm"} (default) or \code{"gam"}.}
  \item{vcov_type}{Covariance estimator: \code{"classical"} (default),
    \code{"HC1"}, or \code{"CR1"} (cluster-robust).}
  \item{cluster}{Optional cluster column name in \code{metadata} or vector of
    length \code{object$D} for cluster-robust inference.}
  \item{nsims}{Number of Monte Carlo posterior draws.}
  \item{seed}{Optional random seed.}
  \item{x}{An \code{"estm_effect"} object.}
  \item{topic}{Topic index or component name to plot.}
  \item{covariate}{Optional covariate name for predicted effect curve plotting
    (or \code{"auto"} when using \code{\link{estm_formula}}).}
  \item{moderator}{Optional moderating/grouping covariate for interaction curves
    (or \code{"auto"} when using \code{\link{estm_formula}}).}
  \item{engine}{Plotting backend: \code{"base"} (default) or \code{"ggplot2"}.}
  \item{...}{Additional graphical parameters.}
}
\value{
An object of class \code{"estm_effect"} containing posterior draws and summary
tables with estimates, standard errors, z-values, p-values, BH-FDR adjusted
\code{p_adj}, and 95\% intervals.
}
\references{
Lewis, J. B., & Linzer, D. A. (2005). Estimating regression models in which the
dependent variable is based on estimates. \emph{Political Analysis}, 13(4),
345--364. \doi{10.1093/pan/mpi026}

Treier, S., & Jackman, S. (2008). Democracy as a latent variable.
\emph{American Journal of Political Science}, 52(1), 201--217.
\doi{10.1111/j.1540-5907.2007.00308.x}

Papke, L. E., & Wooldridge, J. M. (1996). Econometric methods for fractional
response variables with an application to 401(k) plan participation rates.
\emph{Journal of Applied Econometrics}, 11(6), 619--632.

Wood, S. N. (2017). \emph{Generalized Additive Models: An Introduction with R}
(2nd ed.). Chapman and Hall/CRC.

MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
covariance matrix estimators with improved finite sample properties.
\emph{Journal of Econometrics}, 29(3), 305--325.

Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. \emph{Biometrika}, 73(1), 13--22.

Cameron, A. C., & Miller, D. L. (2015). A practitioner's guide to
cluster-robust inference. \emph{Journal of Human Resources}, 50(2), 317--372.

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A
practical and powerful approach to multiple testing. \emph{Journal of the Royal
Statistical Society: Series B}, 57(1), 289--300.

Roberts, M. E., Stewart, B. M., Tingley, D., Lucas, C., Leder-Luis, J.,
Gadarian, S. K., Albertson, B., & Rand, D. G. (2014). Structural topic models
for open-ended survey responses. \emph{American Journal of Political Science},
58(4), 1064--1082. \doi{10.1111/ajps.12103}

Roberts, M. E., Stewart, B. M., & Airoldi, E. M. (2016). A model of text for
experimentation in the social sciences. \emph{Journal of the American
Statistical Association}, 111(515), 988--1003.
\doi{10.1080/01621459.2016.1141684}
}
