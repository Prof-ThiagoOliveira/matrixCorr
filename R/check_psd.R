#' Check whether a result is positive semidefinite
#'
#' Computes the smallest eigenvalue of a symmetric coefficient matrix and
#' reports whether the matrix is positive semidefinite. It also reports whether
#' the method that built a matrixCorr result guarantees this property.
#'
#' The eigenvalues describe the stored values. The guarantee describes the
#' method and holds when every coefficient is defined and finite. A matrix can
#' therefore be positive semidefinite although its method gives no guarantee,
#' as often happens after pairwise deletion of a few missing values.
#'
#' @param x A square symmetric matrix, or a matrix or sparse result from
#'   matrixCorr. Edge lists, rectangular results, directed matrices and results
#'   without a diagonal are rejected.
#' @param tol Non-negative number. The matrix is accepted when its smallest
#'   eigenvalue is at least \code{-tol}. By default, \code{tol} is the square
#'   root of machine precision times the largest absolute eigenvalue, or times
#'   one if that is larger.
#'
#' @return An object of class \code{matrixCorr_psd}, a list with
#'   \code{psd} (\code{TRUE}, \code{FALSE}, or \code{NA} when a value is
#'   missing or infinite), \code{min_eigenvalue}, \code{tolerance},
#'   \code{dimension}, \code{guarantee} (\code{"guaranteed"},
#'   \code{"not_guaranteed"}, \code{"not_applicable"} or \code{"unknown"}) and
#'   \code{reason}.
#'
#' @examples
#' check_psd(pearson_corr(datasets::trees))
#'
#' # Hard thresholding can remove the property
#' R <- matrix(c(1, 0.8, 0.8, 0.8, 1, 0.3, 0.8, 0.3, 1), 3)
#' check_psd(R)
#' R[abs(R) < 0.5] <- 0
#' check_psd(R)
#' @export
check_psd <- function(x, tol = NULL) {
  if (inherits(x, "corr_edge_list")) {
    abort_bad_arg("x", message = "must be a matrix or sparse result, not an edge list.")
  }
  if (isFALSE(attr(x, "diag", exact = TRUE))) {
    abort_bad_arg("x", message = "has no diagonal. Compute it with `diag = TRUE`.")
  }
  guarantee <- .mc_psd_one(attr(x, "psd_status", exact = TRUE)) %||% "unknown"
  reason <- .mc_psd_one(attr(x, "psd_reason", exact = TRUE))

  m <- if (is.list(x) && !is.data.frame(x)) x[["est", exact = TRUE]] else x
  if (inherits(m, "Matrix")) m <- Matrix::as.matrix(m)
  if (!is.matrix(m) || !is.numeric(m) || !nrow(m) || nrow(m) != ncol(m)) {
    abort_bad_arg("x", message = "must be a square numeric matrix.")
  }
  m <- matrix(as.numeric(m), nrow(m))
  if (!isSymmetric(m, tol = 1e-8)) {
    abort_bad_arg("x", message = "must be symmetric.")
  }
  if (!is.null(tol) &&
      (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0)) {
    abort_bad_arg("tol", message = "must be a single non-negative number.")
  }

  min_eigenvalue <- NA_real_
  if (all(is.finite(m))) {
    values <- eigen(m, symmetric = TRUE, only.values = TRUE)$values
    min_eigenvalue <- min(values)
    tol <- tol %||% (sqrt(.Machine$double.eps) * max(1, abs(values)))
  }

  structure(
    list(
      psd = if (is.na(min_eigenvalue)) NA else min_eigenvalue >= -tol,
      min_eigenvalue = min_eigenvalue,
      tolerance = tol %||% NA_real_,
      dimension = nrow(m),
      guarantee = guarantee,
      reason = reason %||% NA_character_
    ),
    class = "matrixCorr_psd"
  )
}

#' @rdname check_psd
#' @param digits Number of significant digits for the smallest eigenvalue.
#' @param ... Unused.
#' @export
print.matrixCorr_psd <- function(x, digits = 4, ...) {
  yes_no <- function(value) if (is.na(value)) "undetermined" else if (value) "yes" else "no"
  by_method <- switch(
    x$guarantee,
    guaranteed = "yes",
    not_guaranteed = "no",
    NULL
  )
  items <- c(
    dimensions = sprintf("%d x %d", x$dimension, x$dimension),
    smallest_eigenvalue = format(signif(x$min_eigenvalue, digits)),
    positive_semidefinite = yes_no(x$psd),
    guaranteed_by_method = by_method
  )
  cat("Positive semidefiniteness check\n")
  cat(paste0("  ", format(names(items)), " : ", items), sep = "\n")
  invisible(x)
}
