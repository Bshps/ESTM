\name{estm_inference}
\alias{estimate_doc_entropy}
\alias{wald_test}
\alias{test_group_entropy}
\alias{print.estm_group_test}
\alias{plot.estm_group_test}
\title{Composite Entropy Inference, Joint Wald Tests, and Permutation Tests}
\description{
Provides statistical inference for document-level composite entropy
(\code{estimate_doc_entropy}), joint Wald chi-squared tests on blocks of
regression or spline coefficients (\code{wald_test}), and cross-document /
group-level entropy difference tests combining variational posterior
propagation with nonparametric (or cluster-preserving) permutation testing
(\code{test_group_entropy}).
}
\usage{
estimate_doc_entropy(object, formula, metadata,
                     metric = c("within_entropy", "weighted_granularity",
                                "within_entropy_norm", "between_entropy",
                                "between_entropy_norm", "eff_topics"),
                     family = c("gaussian", "quasibinomial", "gamma"),
                     method = c("glm", "gam"),
                     vcov_type = c("classical", "HC1", "CR1"),
                     cluster = NULL, nsims = 200L, seed = NULL)

wald_test(effect, terms = NULL, pattern = NULL, topics = NULL)

test_group_entropy(object, group, metadata = NULL, levels = NULL,
                   metric = c("corpus_agenda_entropy", "mean_doc_entropy",
                              "mean_within_entropy", "mean_granularity"),
                   topic = NULL, cluster = NULL,
                   nsims = 200L, nperm = 500L, seed = NULL)

\method{print}{estm_group_test}(x, ...)
\method{plot}{estm_group_test}(x, engine = c("base", "ggplot2"), ...)
}
\arguments{
  \item{object}{A fitted \code{"estm"} model.}
  \item{formula}{One-sided covariate formula.}
  \item{metadata}{\code{data.frame} with one row per document.}
  \item{metric}{Entropy quantity to analyze.}
  \item{family}{Response family: \code{"gaussian"} (default),
    \code{"quasibinomial"}, or \code{"gamma"}.}
  \item{method}{Regression engine: \code{"glm"} (default) or \code{"gam"}.}
  \item{vcov_type}{Covariance estimator: \code{"classical"} (default),
    \code{"HC1"}, or \code{"CR1"}.}
  \item{cluster}{Optional cluster column name or vector of length \code{object$D}.}
  \item{nsims}{Number of Monte Carlo variational posterior draws.}
  \item{seed}{Optional random seed.}
  \item{effect}{An \code{"estm_effect"} object.}
  \item{terms}{Optional character vector of exact coefficient names.}
  \item{pattern}{Optional regular expression matching coefficient names.}
  \item{topics}{Optional subset of topic indices or component names.}
  \item{group}{Grouping column name in \code{metadata} or vector of length \code{object$D}.}
  \item{levels}{Optional length-2 vector \code{c(level0, level1)}.}
  \item{topic}{Optional integer topic index for topic-specific group tests.}
  \item{nperm}{Number of random permutations (default 500).}
  \item{x}{An \code{"estm_group_test"} object.}
  \item{engine}{Plotting backend: \code{"base"} (default) or \code{"ggplot2"}.}
  \item{...}{Additional graphical parameters.}
}
\value{
\code{estimate_doc_entropy} returns an \code{"estm_effect"} object.
\code{wald_test} returns a \code{data.frame} with Wald chi-squared statistics,
degrees of freedom, p-values, and BH-FDR adjusted \code{p_adj}.
\code{test_group_entropy} returns an \code{"estm_group_test"} object with
group means, posterior 95\% credible interval, and exact two-sided permutation
p-value.
}
\references{
Phipson, B., & Smyth, G. K. (2010). Permutation P-values should never be zero:
calculating exact P-values when permutations are randomly drawn.
\emph{Statistical Applications in Genetics and Molecular Biology}, 9(1),
Article 39. \doi{10.2202/1544-6115.1585}

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a
practical and powerful approach to multiple testing. \emph{Journal of the
Royal Statistical Society: Series B}, 57(1), 289--300.
}
