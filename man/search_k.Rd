\name{search_k}
\alias{search_k}
\alias{make_heldout}
\alias{print.estm_search_k}
\alias{plot.estm_search_k}
\title{Model Selection Across Candidate Topic Counts (K) for ESTM}
\description{
Constructs a token-level held-out evaluation split (\code{make_heldout}) and
evaluates a sequence of candidate topic numbers \code{K} for the ESTM (\code{search_k}) using held-out log-likelihood, semantic coherence,
exclusivity, residual multinomial deviance, within-topic granularity
signal-to-noise ratio, and document-topic entropy / effective topic counts.
}
\usage{
make_heldout(documents, vocab = NULL, N = NULL, proportion = 0.5, seed = NULL)

search_k(documents, K, prevalence = NULL, granularity = NULL, dispersion = NULL,
         data = NULL, vocab = NULL,
         granularity_mode = c("latent", "none"),
         dispersion_mode = c("latent", "covariate", "none"),
         heldout = NULL, heldout_prop = 0.5, heldout_n = NULL,
         M = 10L, init = "spectral", max_em_its = 100L, em_tol = 1e-4,
         seed = NULL, verbose = TRUE, control = list())

\method{print}{estm_search_k}(x, ...)
\method{plot}{estm_search_k}(x, ...)
}
\arguments{
  \item{documents}{Document-term matrix or \code{estm_corpus}.}
  \item{vocab}{Optional character vector of vocabulary terms.}
  \item{N}{Number of documents from which to hold out tokens.}
  \item{proportion}{Fraction of tokens held out per selected document (default 0.5).}
  \item{K}{Integer vector of candidate topic numbers (each \code{>= 2}).}
  \item{prevalence}{Optional prevalence formula or matrix.}
  \item{granularity}{Optional granularity formula or matrix.}
  \item{dispersion}{Optional dispersion formula or matrix.}
  \item{data}{Optional covariate \code{data.frame}.}
  \item{granularity_mode}{Either \code{"latent"} or \code{"none"}.}
  \item{dispersion_mode}{One of \code{"latent"}, \code{"covariate"}, or \code{"none"}.}
  \item{heldout}{Optional pre-built \code{"estm_heldout"} object.}
  \item{heldout_prop}{Fraction of tokens held out per held-out document.}
  \item{heldout_n}{Number of held-out documents.}
  \item{M}{Number of top words for coherence and exclusivity.}
  \item{init}{Initialization strategy passed to \code{\link{estm}}.}
  \item{max_em_its}{Maximum EM iterations per candidate \code{K}.}
  \item{em_tol}{Relative ELBO tolerance.}
  \item{seed}{Optional random seed.}
  \item{verbose}{Logical; print progress.}
  \item{control}{Named list of advanced controls passed to \code{\link{estm}}.}
  \item{x}{An \code{"estm_search_k"} object.}
  \item{...}{Additional graphical parameters.}
}
\value{
\code{make_heldout} returns an object of class \code{"estm_heldout"}.
\code{search_k} returns an object of class \code{"estm_search_k"} containing
a \code{results} data frame of diagnostics across candidate \code{K}.
}
\references{
Wallach, H. M., Murray, I., Salakhutdinov, R., & Mimno, D. (2009). Evaluation
methods for topic models. \emph{Proceedings of ICML 2009}, 1105--1112.
\doi{10.1145/1553374.1553515}

Mimno, D., Wallach, H. M., Talley, E., Leenders, M., & McCallum, A. (2011).
Optimizing semantic coherence in topic models. \emph{Proceedings of EMNLP 2011},
262--272.

Bischof, J. M., & Airoldi, E. M. (2012). Summarizing topical content with word
frequency and exclusivity. \emph{Proceedings of ICML 2012}, 201--208.

Taddy, M. (2012). On estimation and selection for topic models.
\emph{Proceedings of AISTATS 2012}, 22, 1184--1193.

Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). stm: An R package for
structural topic models. \emph{Journal of Statistical Software}, 91(2), 1--40.
\doi{10.18637/jss.v091.i02}
}
\examples{
sim <- simulate_estm(D = 80, V = 60, K = 3, doc_length = 60, seed = 42)
sk <- search_k(sim$dtm, K = c(2, 3, 4), max_em_its = 15, seed = 42, verbose = FALSE)
print(sk)
}
