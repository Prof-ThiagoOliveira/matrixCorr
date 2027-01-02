#' @title Pairwise shrinkage correlation
#'
#' @description
#' Computes a shrinkage correlation matrix for the numeric columns of a matrix or
#' data frame. The Schafer-Strimmer estimator stabilises the Pearson correlations
#' by shrinking the off-diagonal entries towards zero.
#'
#' @param data A numeric matrix or a data frame with at least two numeric
#' columns. All non-numeric columns will be excluded. Columns must be numeric
#' and contain no \code{NA}s.
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads. Defaults to
#'   \code{getOption("matrixCorr.threads", 1L)}.
#' @param output Output representation for the computed estimates.
#'   \itemize{
#'   \item \code{"matrix"} (default): full dense matrix; best when you need
#'   matrix algebra, dense heatmaps, or full compatibility with existing code.
#'   \item \code{"sparse"}: sparse matrix from \pkg{Matrix} containing only
#'   retained entries; best when many values are dropped by thresholding.
#'   \item \code{"edge_list"}: long-form data frame with columns
#'   \code{row}, \code{col}, \code{value}; convenient for filtering, joins,
#'   and network-style workflows.
#'   }
#' @param threshold Non-negative absolute-value filter for non-matrix outputs:
#'   keep entries with \code{abs(value) >= threshold}. Use
#'   \code{threshold > 0} when you want only stronger associations (typically
#'   with \code{output = "sparse"} or \code{"edge_list"}). Keep
#'   \code{threshold = 0} to retain all values. Must be \code{0} when
#'   \code{output = "matrix"}.
#' @param diag Logical; whether to include diagonal entries in
#'   \code{"sparse"} and \code{"edge_list"} outputs.
#'
#' @return A symmetric numeric matrix of class \code{shrinkage_corr} (with
#' compatibility class \code{schafer_corr}) where entry \code{(i, j)} is the
#' shrunk correlation between the \code{i}-th and \code{j}-th numeric columns.
#' Attributes:
#' \itemize{
#'   \item \code{method} = \code{"schafer_shrinkage"}
#'   \item \code{description} = \code{"Schafer-Strimmer shrinkage correlation
#'   matrix"}
#'   \item \code{package} = \code{"matrixCorr"}
#' }
#' Columns with zero variance are set to \code{NA} across row/column (including
#' the diagonal), matching \code{pearson_corr()} behaviour.
#'
#' @details
#' Let \eqn{R} be the sample Pearson correlation matrix. The Schafer-Strimmer
#' shrinkage estimator targets the identity in correlation space and uses the
#' Schafer-Strimmer shrinkage intensity \eqn{\hat\lambda} (the unbiased-moment
#' estimator of
#' \eqn{\lambda^* = \sum_{i\neq j}\mathrm{Var}(r_{ij}) / \sum_{i\neq j} E[r_{ij}^2]},
#' clamped to \eqn{[0,1]}; Schafer & Strimmer, 2005). The returned estimator is
#' \eqn{R_{\mathrm{shr}} = (1-\hat\lambda)R + \hat\lambda I}. The estimated
#' intensity is stored in attribute \code{"lambda"}.
#' Because \eqn{R} is a complete-data Pearson Gram matrix and
#' the target is the identity, the convex combination remains positive
#' semidefinite when every coefficient is defined and finite. The result
#' records that structural guarantee. A later hard threshold or edge-list
#' representation is classified separately.
#'
#' \strong{Computational complexity.} The correlation matrix and the shrinkage
#' intensity both come from cross-products of the standardised columns, at a cost
#' of \eqn{O(n p^2)} with \eqn{O(p^2)} output storage.
#'
#' @note
#' No missing values are permitted. Columns with fewer than two observations
#' or zero variance are flagged as \code{NA} (row/column).
#'
#' @references
#' Schäfer, J. & Strimmer, K. (2005). A shrinkage approach to large-scale
#' covariance matrix estimation and implications for functional genomics.
#' \emph{Statistical Applications in Genetics and Molecular Biology}, 4(1), Article 32.
#' \doi{10.2202/1544-6115.1175}
#'
#' @examples
#' # Shrink correlations among seven survey percentages from 30 departments.
#' survey <- shrinkage_corr(datasets::attitude)
#' print(survey, digits = 2)
#' summary(survey)
#' estimate(survey)
#' tidy(survey)
#' plot(survey)
#' check_psd(survey)
#' # Weight given to the identity matrix
#' attr(survey, "lambda")
#'
#' ## Multivariate normal with AR(1) dependence (Toeplitz correlation)
#' set.seed(1)
#' n <- 80; p <- 40; rho <- 0.6
#' d <- abs(outer(seq_len(p), seq_len(p), "-"))
#' Sigma <- rho^d
#'
#' X <- matrix(rnorm(n * p), n) %*% chol(Sigma)
#' colnames(X) <- paste0("V", seq_len(p))
#'
#' Rshr <- shrinkage_corr(X)
#' print(Rshr, digits = 2, n = 6, max_vars = 6)
#' plot(Rshr, show_value = FALSE)
#'
#' ## Shrinkage typically moves the sample correlation closer to the truth
#' Rraw <- stats::cor(X)
#' off  <- upper.tri(Sigma, diag = FALSE)
#' mae_raw <- mean(abs(Rraw[off] - Sigma[off]))
#' mae_shr <- mean(abs(Rshr[off] - Sigma[off]))
#' print(c(MAE_raw = mae_raw, MAE_shrunk = mae_shr))
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(Rshr)
#' }
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso \code{\link{print.shrinkage_corr}},
#'   \code{\link{plot.shrinkage_corr}}, \code{\link{pearson_corr}}
#' @author Thiago de Paula Oliveira
#' @export
shrinkage_corr <- function(data,
                           n_threads = getOption("matrixCorr.threads", 1L),
                           output = c("matrix", "sparse", "edge_list"),
                           threshold = 0,
                           diag = TRUE) {
  output_cfg <- .mc_validate_output_args(
    output = output,
    threshold = threshold,
    diag = diag
  )
  numeric_data <- validate_corr_input(data)
  colnames_data <- colnames(numeric_data)

  prev_threads <- .mc_prepare_omp_threads(
    n_threads
  )
  if (!is.null(prev_threads)) {
    on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
  }

  # call the C++ backend
  result <- sss_cor_cpp(numeric_data)
  lambda <- attr(result, "lambda")
  attr(result, "lambda") <- NULL
  if (!is.null(colnames_data)) {
    dimnames(result) <- .mc_square_dimnames(colnames_data)
  }

  out <- .mc_structure_corr_matrix(
    result,
    class_name = "shrinkage_corr",
    method = "schafer_shrinkage",
    description = "Schafer-Strimmer shrinkage correlation matrix",
    symmetric = TRUE,
    classes = c("shrinkage_corr", "schafer_corr", "matrix")
  )
  if (!is.null(lambda)) out <- structure(out, lambda = lambda)
  .mc_finalize_corr_output_fast(
    out,
    output = output_cfg$output,
    threshold = output_cfg$threshold,
    diag = output_cfg$diag
  )
}

#' Compatibility alias for \code{shrinkage_corr()}.
#'
#' @rdname shrinkage_corr
#' @export
schafer_corr <- function(data,
                         n_threads = getOption("matrixCorr.threads", 1L),
                         output = c("matrix", "sparse", "edge_list"),
                         threshold = 0,
                         diag = TRUE) {
  shrinkage_corr(
    data,
    n_threads = n_threads,
    output = output,
    threshold = threshold,
    diag = diag
  )
}

#' @rdname shrinkage_corr
#' @method print shrinkage_corr
#' @title Print Method for \code{shrinkage_corr} Objects
#'
#' @param x An object of class \code{shrinkage_corr} or
#'   \code{schafer_corr}.
#' @param digits Integer; number of decimal places to print.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param ... Additional arguments passed to \code{print}.
#'
#' @return Invisibly returns \code{x}.
#' @export
print.shrinkage_corr <- function(x, digits = 4, n = NULL, topn = NULL,
                                 max_vars = NULL, width = NULL,
                                 show_ci = NULL, ...) {
  .mc_print_corr_matrix(
    x,
    header = "Schafer-Strimmer shrinkage correlation matrix",
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
}

#' @rdname shrinkage_corr
#' @method print schafer_corr
#' @export
print.schafer_corr <- print.shrinkage_corr

#' @rdname shrinkage_corr
#' @method plot shrinkage_corr
#' @title Plot Method for \code{shrinkage_corr} Objects
#'
#' @param x An object of class \code{shrinkage_corr} or
#'   \code{schafer_corr}.
#' @param title Plot title.
#' @param cluster Logical; if TRUE, reorder rows/cols by hierarchical clustering
#'        on distance \eqn{1 - r}.
#' @param hclust_method Linkage method for \code{hclust}; default \code{"complete"}.
#' @param triangle One of \code{"full"}, \code{"upper"}, \code{"lower"}.
#' Default to \code{upper}.
#' @param show_value Logical; if \code{TRUE} (default), overlay numeric values
#'   on the heatmap tiles (subject to \code{value_text_limit}).
#' @param value_text_limit Integer threshold controlling when values are drawn.
#' @param value_text_size Font size for values if shown.
#' @param palette Character; \code{"diverging"} (default) or \code{"viridis"}.
#' @param ... Additional arguments passed to \code{ggplot2::theme()}.
#'
#' @return A \code{ggplot} object.
#' @import ggplot2
#' @export
plot.shrinkage_corr <- function(
    x,
    title = "Schafer-Strimmer shrinkage correlation",
    cluster = TRUE,
    hclust_method = "complete",
    triangle = c("upper", "lower", "full"),
    show_value = TRUE,
    value_text_limit = 60,
    value_text_size = 3,
    palette = c("diverging", "viridis"),
    ...
) {
  check_inherits(x, c("shrinkage_corr", "schafer_corr"))
  theme_args <- list(...)
  if (!is.null(theme_args$show_values)) {
    .mc_warn_deprecated_arg("show_values")
    show_value <- theme_args$show_values
  }
  theme_args$show_values <- NULL
  check_bool(show_value, arg = "show_value")
  triangle <- .mc_match_arg(triangle)
  palette  <- .mc_match_arg(palette)

  mat <- as.matrix(x)
  p   <- ncol(mat)

  # clustering to reveal blocks
  if (cluster && p > 1) {
    d <- stats::as.dist(1 - pmax(pmin(mat, 1), -1))
    hc <- stats::hclust(d, method = hclust_method)
    ord <- hc$order
    mat <- mat[ord, ord, drop = FALSE]
  }

  if (triangle == "upper") {
    mat[lower.tri(mat)] <- NA_real_
  } else if (triangle == "lower") {
    mat[upper.tri(mat)] <- NA_real_
  }
  rn <- rownames(mat); if (is.null(rn)) rn <- as.character(seq_len(p))
  cn <- colnames(mat); if (is.null(cn)) cn <- as.character(seq_len(p))
  df <- data.frame(
    Var1 = factor(rep(rn, each = p), levels = rev(rn)),
    Var2 = factor(rep(cn, times = p), levels = cn),
    r    = as.vector(mat),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$r), , drop = FALSE]   # drop masked NAs

  # Palette
  if (palette == "diverging") {
    fill_scale <- ggplot2::scale_fill_gradient2(
      low = "indianred1", mid = "white", high = "steelblue1",
      midpoint = 0, limits = c(-1, 1), name = "r"
    )
  } else {
    if (!requireNamespace("viridisLite", quietly = TRUE)) {
      .mc_abort("Package {.pkg viridisLite} is required for {.arg palette} = \"viridis\".")
    }
    fill_scale <- ggplot2::scale_fill_gradientn(
      colours = viridisLite::viridis(256, option = "B"),
      limits = c(-1, 1), name = "r"
    )
  }

  p_ <- ggplot2::ggplot(df, ggplot2::aes(x = Var2, y = Var1, fill = r)) +
    ggplot2::geom_raster() +
    fill_scale +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    do.call(ggplot2::theme, c(list(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    ), theme_args))

  # Draw numbers only for small matrices
  if (show_value && p <= value_text_limit) {
    p_ <- p_ + ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", r)),
      size = value_text_size, colour = "black"
    )
  } else if (p > 60) {
    # Hide tick labels for very large matrices
    p_ <- p_ + ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank()
    )
  }

  p_
}

#' @rdname shrinkage_corr
#' @method plot schafer_corr
#' @export
plot.schafer_corr <- plot.shrinkage_corr

#' @rdname shrinkage_corr
#' @method summary shrinkage_corr
#' @param object An object of class \code{shrinkage_corr} or
#'   \code{schafer_corr}.
#' @export
summary.shrinkage_corr <- function(object, n = NULL, topn = NULL,
                                   max_vars = NULL, width = NULL,
                                   show_ci = NULL, ...) {
  .mc_summary_corr_matrix(object, topn = topn)
}

#' @rdname shrinkage_corr
#' @method summary schafer_corr
#' @export
summary.schafer_corr <- summary.shrinkage_corr


