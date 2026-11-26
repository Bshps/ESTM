\name{estm_utilities}
\alias{as_estm_corpus}
\alias{top_words}
\alias{doc_entropy}
\alias{topic_coherence}
\alias{exclusivity}
\alias{simulate_estm}
\title{Corpus Conversion, Topic Diagnostics, and Simulation for ESTM}
\description{
Utilities for ingesting document-term matrices, inspecting top words,
computing document-level entropies, evaluating semantic coherence and
exclusivity, and simulating synthetic corpora from the ESTM generative process.
}
\usage{
as_estm_corpus(documents, vocab = NULL, min_termfreq = 1L, min_docfreq = 1L)

top_words(object, n = 7L, frex_weight = 0.5)

doc_entropy(object, normalized = TRUE)

topic_coherence(object, documents, M = 10L)

exclusivity(object, M = 10L, frex_weight = 0.7)

simulate_estm(D = 300L, V = 200L, K = 4L, doc_length = 100L,
              prev_effect = 0.8, gran_effect = 0.5, disp_effect = 0.35,
              sigma_lambda = 0.35, sigma_omega = 0.25, seed = NULL)
}
\arguments{
  \item{documents}{Document-term matrix or document list.}
  \item{vocab}{Optional character vector of vocabulary terms.}
  \item{min_termfreq}{Minimum total corpus frequency to retain a term.}
  \item{min_docfreq}{Minimum document frequency to retain a term.}
  \item{object}{A fitted \code{"estm"} model.}
  \item{n}{Number of top words per topic.}
  \item{frex_weight}{Weight on exclusivity in FREX.}
  \item{normalized}{Logical; include normalized entropies in \code{[0, 1]}.}
  \item{M}{Number of top words for coherence and exclusivity.}
  \item{D}{Number of simulated documents.}
  \item{V}{Vocabulary size.}
  \item{K}{Number of topics.}
  \item{doc_length}{Mean document length in tokens.}
  \item{prev_effect}{Covariate effect magnitude on prevalence.}
  \item{gran_effect}{Covariate effect magnitude on granularity.}
  \item{disp_effect}{Covariate effect magnitude on dispersion.}
  \item{sigma_lambda}{Latent granularity standard deviation.}
  \item{sigma_omega}{Latent dispersion standard deviation.}
  \item{seed}{Optional random seed.}
}
\value{
See individual function descriptions for return values.
}
\references{
Mimno, D., Wallach, H. M., Talley, E., Leenders, M., & McCallum, A. (2011).
Optimizing semantic coherence in topic models. \emph{Proceedings of EMNLP 2011},
262--272.

Bischof, J. M., & Airoldi, E. M. (2012). Summarizing topical content with word
frequency and exclusivity. \emph{Proceedings of ICML 2012}, 201--208.

Benoit, K., Watanabe, K., Wang, H., Nulty, P., Obeng, A., M{\"u}ller, S., &
Matsuo, A. (2018). quanteda: An R package for the quantitative analysis of
textual data. \emph{Journal of Open Source Software}, 3(30), 774.
\doi{10.21105/joss.00774}

Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). stm: An R package for
structural topic models. \emph{Journal of Statistical Software}, 91(2), 1--40.
\doi{10.18637/jss.v091.i02}
}
