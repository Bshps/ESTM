\name{estm}
\alias{estm}
\alias{print.estm}
\alias{summary.estm}
\alias{plot.estm}
\title{Entropy Structural Topic Model (ESTM)}
\description{
Fits the Entropy Structural Topic Model via Laplace-variational
Expectation-Maximization, jointly modeling topic prevalence (\code{theta}),
within-topic word granularity (\code{lambda}), and between-topic document
dispersion (\code{omega}).
}
\usage{
estm(documents, K, prevalence = NULL, granularity = NULL, dispersion = NULL,
     data = NULL, vocab = NULL,
     granularity_mode = c("latent", "none"),
     dispersion_mode = c("latent", "covariate", "none"),
     init = c("spectral", "kmeans", "random", "custom"),
     max_em_its = 200L, em_tol = 1e-5, seed = NULL,
     verbose = TRUE, report_every = 5L, control = list())

\method{print}{estm}(x, ...)
\method{summary}{estm}(object, n = 7L, ...)
\method{plot}{estm}(x, type = c("summary", "entropy", "typology", "topic_landscape",
     "convergence", "granularity", "word_shift"),
     topics = NULL, n = 5L, engine = c("base", "ggplot2"), ...)
}
\arguments{
  \item{documents}{Document-term matrix (\code{dgCMatrix}, \code{matrix},
    \code{quanteda} dfm, \code{slam} triplet matrix), \code{stm}-style list,
    or \code{estm_corpus}.}
  \item{K}{Integer number of topics (\code{K >= 2}).}
  \item{prevalence}{Optional one-sided formula or numeric matrix for topic prevalence.}
  \item{granularity}{Optional one-sided formula or numeric matrix for Layer 1
    within-topic word granularity.}
  \item{dispersion}{Optional one-sided formula or numeric matrix for Layer 2
    between-topic document dispersion.}
  \item{data}{Optional \code{data.frame} of document covariates.}
  \item{vocab}{Optional vocabulary character vector.}
  \item{granularity_mode}{Either \code{"latent"} or \code{"none"}.}
  \item{dispersion_mode}{One of \code{"latent"}, \code{"covariate"}, or \code{"none"}.}
  \item{init}{Initialization method for base topic-word profiles:
    \code{"spectral"} (default; spectral anchor-word decomposition for
    reproducible starting values), \code{"kmeans"} (spherical k-means++
    clustering), \code{"random"} (random Dirichlet perturbation), or
    \code{"custom"} (user-supplied \code{K x V} matrix in
    \code{control$custom_beta}). Because variational EM optimizes a non-convex
    objective, comparing \code{"spectral"} against multi-seed \code{"kmeans"}
    or \code{"random"} runs is recommended.}
  \item{max_em_its}{Maximum EM iterations.}
  \item{em_tol}{Relative ELBO convergence tolerance.}
  \item{seed}{Optional integer random seed.}
  \item{verbose}{Logical; print progress messages.}
  \item{report_every}{Iteration interval for progress printing.}
  \item{control}{Named list of advanced optimization and prior controls.}
  \item{x, object}{A fitted \code{"estm"} model.}
  \item{n}{Number of top words to display.}
  \item{type}{Plot type: \code{"summary"}, \code{"entropy"}, \code{"typology"},
    \code{"topic_landscape"}, \code{"convergence"}, \code{"granularity"},
    or \code{"word_shift"}.}
  \item{topics}{Optional subset of topic indices.}
  \item{engine}{Plotting backend: \code{"base"} (default) or \code{"ggplot2"}.}
  \item{...}{Additional arguments passed to plotting functions.}
}
\value{
An object of class \code{"estm"} containing \code{theta}, \code{eta},
\code{beta}, \code{prevalence}, \code{granularity}, \code{dispersion},
\code{doc_topic_entropy}, and \code{convergence}.
}
\references{
Blei, D. M., & Lafferty, J. D. (2007). A correlated topic model of Science.
\emph{The Annals of Applied Statistics}, 1(1), 17--35.
\doi{10.1214/07-AOAS114}

Wang, C., & Blei, D. M. (2013). Variational inference in nonconjugate models.
\emph{Journal of Machine Learning Research}, 14(1), 1005--1031.

Arora, S., Ge, R., Halpern, Y., Mimno, D., Moitra, A., Sontag, D., Wu, Y., &
Zhu, M. (2013). A practical algorithm for topic modeling with provable
guarantees. \emph{Proceedings of the 30th International Conference on Machine
Learning (ICML)}, 280--288.

Roberts, M. E., Stewart, B. M., & Airoldi, E. M. (2016). A model of text for
experimentation in the social sciences. \emph{Journal of the American
Statistical Association}, 111(515), 988--1003.
\doi{10.1080/01621459.2016.1141684}

Roberts, M. E., Stewart, B. M., & Tingley, D. (2016). Navigating the local
modes of big data: The case of topic models. In R. M. Alvarez (Ed.),
\emph{Computational Social Science: Discovery and Prediction} (pp. 51--97).
Cambridge University Press. \doi{10.1017/CBO9781316257340.004}

Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). stm: An R package for
structural topic models. \emph{Journal of Statistical Software}, 91(2), 1--40.
\doi{10.18637/jss.v091.i02}

Dhillon, I. S., & Modha, D. S. (2001). Concept decompositions for large sparse
text data using clustering. \emph{Machine Learning}, 42(1--2), 143--175.
\doi{10.1023/A:1007612920971}

Arthur, D., & Vassilvitskii, S. (2007). k-means++: The advantages of careful
seeding. \emph{Proceedings of SODA 2007}, 1027--1035.
}
\examples{
sim <- simulate_estm(D = 80, V = 60, K = 3, doc_length = 60, seed = 42)
fit <- estm(sim$dtm, K = 3, prevalence = ~ treatment,
            granularity = ~ treatment, data = sim$meta,
            max_em_its = 15, seed = 42, verbose = FALSE)
print(fit)
}
