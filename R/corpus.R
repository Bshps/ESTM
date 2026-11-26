#' Convert a Document-Term Representation into an ESTM Corpus
#'
#' Converts a sparse document-term matrix (\code{Matrix::dgCMatrix},
#' \code{quanteda::dfm}), dense numeric matrix, \code{slam} simple triplet
#' matrix, or \code{stm}-style list of 2-row matrices into the internal
#' compressed sparse row (CSR) representation used by \code{\link{estm}}.
#'
#' @param documents Document-term matrix or document list.
#' @param vocab Optional character vector of vocabulary terms. Required when
#'   \code{documents} is a list of 2-row matrices without column names.
#' @param min_termfreq Minimum total corpus count to keep a term (default 1).
#' @param min_docfreq Minimum number of documents a term must appear in (default 1).
#'
#' @return An object of class \code{"estm_corpus"}.
#' @export
as_estm_corpus <- function(documents, vocab = NULL, min_termfreq = 1L, min_docfreq = 1L) {
  if (inherits(documents, "estm_corpus")) {
    return(documents)
  }

  dtm <- .to_dgcmatrix(documents, vocab = vocab)
  if (any(dtm@x < 0) || any(!is.finite(dtm@x))) {
    stop("Document-term counts must be finite non-negative numbers.")
  }

  # Drop explicit zeros
  if (any(dtm@x == 0)) {
    dtm <- Matrix::drop0(dtm)
  }

  term_names <- colnames(dtm)
  if (is.null(term_names)) {
    if (!is.null(vocab) && length(vocab) == ncol(dtm)) {
      term_names <- as.character(vocab)
    } else {
      term_names <- paste0("term_", seq_len(ncol(dtm)))
    }
    colnames(dtm) <- term_names
  }

  doc_names <- rownames(dtm)
  if (is.null(doc_names)) {
    doc_names <- paste0("doc_", seq_len(nrow(dtm)))
    rownames(dtm) <- doc_names
  }

  # Optional vocabulary filtering
  if (min_termfreq > 1L || min_docfreq > 1L) {
    tf <- Matrix::colSums(dtm)
    df <- Matrix::colSums(dtm > 0)
    keep_v <- (tf >= min_termfreq) & (df >= min_docfreq)
    if (!any(keep_v)) stop("No vocabulary terms remain after frequency filtering.")
    dtm <- dtm[, keep_v, drop = FALSE]
  }

  # Remove zero-count columns so every term appears at least once
  tf <- Matrix::colSums(dtm)
  if (any(tf == 0)) {
    keep_v <- tf > 0
    if (!any(keep_v)) stop("All vocabulary terms have zero counts.")
    dtm <- dtm[, keep_v, drop = FALSE]
  }

  .dgc_to_estm_corpus(dtm)
}

#' @keywords internal
.to_dgcmatrix <- function(documents, vocab = NULL) {
  if (methods::is(documents, "dgCMatrix")) {
    return(documents)
  }
  if (methods::is(documents, "Matrix")) {
    return(methods::as(documents, "dgCMatrix"))
  }
  if (is.matrix(documents)) {
    return(methods::as(Matrix::Matrix(documents, sparse = TRUE), "dgCMatrix"))
  }
  if (inherits(documents, "simple_triplet_matrix")) {
    dtm <- Matrix::sparseMatrix(
      i = documents$i,
      j = documents$j,
      x = as.numeric(documents$v),
      dims = c(documents$nrow, documents$ncol),
      dimnames = documents$dimnames
    )
    return(methods::as(dtm, "dgCMatrix"))
  }
  if (is.list(documents)) {
    D <- length(documents)
    if (D == 0L) stop("documents list is empty.")
    if (is.null(vocab)) {
      max_idx <- max(vapply(documents, function(m) {
        if (length(m) == 0L) 0L else max(as.integer(m[1L, ]))
      }, integer(1L)))
      V <- max_idx
      vocab <- paste0("term_", seq_len(V))
    } else {
      V <- length(vocab)
    }
    i_list <- vector("list", D)
    j_list <- vector("list", D)
    x_list <- vector("list", D)
    for (d in seq_len(D)) {
      m <- documents[[d]]
      if (!is.matrix(m) || nrow(m) != 2L) {
        stop("Each element of a document list must be a 2-row matrix (word indices, counts).")
      }
      if (ncol(m) > 0L) {
        idx <- as.integer(m[1L, ])
        cnt <- as.numeric(m[2L, ])
        if (any(idx < 1L | idx > V)) {
          stop("Word indices out of range 1..length(vocab) in document ", d, ".")
        }
        i_list[[d]] <- rep.int(d, length(idx))
        j_list[[d]] <- idx
        x_list[[d]] <- cnt
      }
    }
    i_vec <- unlist(i_list, use.names = FALSE)
    j_vec <- unlist(j_list, use.names = FALSE)
    x_vec <- unlist(x_list, use.names = FALSE)
    doc_names <- names(documents)
    if (is.null(doc_names)) doc_names <- paste0("doc_", seq_len(D))
    dtm <- Matrix::sparseMatrix(
      i = i_vec, j = j_vec, x = x_vec,
      dims = c(D, V),
      dimnames = list(doc_names, as.character(vocab))
    )
    return(methods::as(dtm, "dgCMatrix"))
  }
  stop("Unsupported documents type. Provide a dgCMatrix, matrix, quanteda dfm, slam triplet matrix, or stm-style list.")
}

#' @keywords internal
.dgc_to_estm_corpus <- function(dtm) {
  # Convert column-compressed dgCMatrix (D x V) to row-compressed CSR via transpose
  dtm_t <- Matrix::t(dtm)
  dtm_t <- methods::as(dtm_t, "dgCMatrix")

  D <- nrow(dtm)
  V <- ncol(dtm)
  doc_lengths <- as.numeric(Matrix::rowSums(dtm))

  structure(
    list(
      doc_ptr = as.integer(dtm_t@p),
      doc_words = as.integer(dtm_t@i),   # 0-based word indices
      doc_counts = as.numeric(dtm_t@x),
      D = as.integer(D),
      V = as.integer(V),
      vocab = colnames(dtm),
      docnames = rownames(dtm),
      doc_lengths = doc_lengths,
      total_tokens = sum(doc_lengths),
      dtm = dtm
    ),
    class = "estm_corpus"
  )
}

#' Align a new corpus to a trained model's vocabulary
#' @keywords internal
.align_new_corpus <- function(newdata, target_vocab) {
  if (inherits(newdata, "estm_corpus")) {
    dtm_new <- newdata$dtm
  } else {
    dtm_new <- .to_dgcmatrix(newdata, vocab = NULL)
  }

  new_vocab <- colnames(dtm_new)
  if (is.null(new_vocab)) {
    if (ncol(dtm_new) == length(target_vocab)) {
      colnames(dtm_new) <- target_vocab
      return(.dgc_to_estm_corpus(dtm_new))
    }
    stop("New document-term matrix has no column names and its column count does not match fit$vocab.")
  }

  V_target <- length(target_vocab)
  D_new <- nrow(dtm_new)
  doc_names <- rownames(dtm_new)
  if (is.null(doc_names)) doc_names <- paste0("newdoc_", seq_len(D_new))

  match_idx <- match(new_vocab, target_vocab)
  keep_cols <- which(!is.na(match_idx))
  if (length(keep_cols) == 0L) {
    stop("None of the terms in newdata match the trained model vocabulary.")
  }

  # Extract triplets from matched columns and remap column indices to 1..V_target
  sub_dtm <- methods::as(dtm_new[, keep_cols, drop = FALSE], "TsparseMatrix")
  mapped_j <- match_idx[keep_cols[sub_dtm@j + 1L]]
  aligned <- Matrix::sparseMatrix(
    i = sub_dtm@i + 1L,
    j = mapped_j,
    x = as.numeric(sub_dtm@x),
    dims = c(D_new, V_target),
    dimnames = list(doc_names, target_vocab)
  )
  aligned <- methods::as(aligned, "dgCMatrix")
  .dgc_to_estm_corpus(aligned)
}
