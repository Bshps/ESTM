\name{predict.estm}
\alias{predict.estm}
\title{Out-of-Sample Document Inference for ESTM}
\description{
Performs variational inference on new documents holding global topic-word
profiles and prior variances fixed from a fitted \code{"estm"} model.
}
\usage{
\method{predict}{estm}(object, newdata, data = NULL, use_covariates = FALSE,
        store_nu = FALSE, ...)
}
\arguments{
  \item{object}{A fitted \code{"estm"} model.}
  \item{newdata}{New document-term matrix or \code{estm_corpus}.}
  \item{data}{Optional \code{data.frame} of covariates (only used if
    \code{use_covariates = TRUE}).}
  \item{use_covariates}{Logical; default \code{FALSE} for text-only
    variational projection using corpus-baseline priors.}
  \item{store_nu}{Logical; return full \code{eta} posterior covariance array.}
  \item{...}{Unused.}
}
\value{
A list with \code{theta}, \code{eta}, \code{granularity}, \code{dispersion},
\code{doc_topic_entropy}, \code{elbo}, and \code{total_elbo}.
}
