#' @title Pairwise Spearman's rank correlation
#'
#' @description
#' Computes pairwise Spearman's rank correlations for the numeric columns of a
#' matrix or data frame. Optional confidence intervals are available via a
#' jackknife Euclidean-likelihood method.
#'
#' @param data A numeric matrix or a data frame with at least two numeric
#' columns. All non-numeric columns will be excluded. Each column must have
#' at least two non-missing values.
#' @param na_method Character scalar controlling missing-data handling.
#'   \code{"error"} rejects missing, \code{NaN}, and infinite values.
#'   \code{"pairwise"} recomputes each correlation on its own pairwise
#'   complete-case overlap. This is permissive, but different matrix entries
#'   may be based on different rows. \code{"complete"} performs listwise
#'   deletion once across the retained numeric columns and then computes the
#'   estimator on the common complete sample.
#' @param ci Logical (default \code{FALSE}). If \code{TRUE}, attach
#' jackknife Euclidean-likelihood confidence intervals for the off-diagonal
#' Spearman correlations.
#' @param conf_level Confidence level used when \code{ci = TRUE}. Default is
#' \code{0.95}.
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads for the
#'   package's own loops, including the block scan of thresholded output.
#'   Results do not depend on it. The BLAS keeps its own thread count, so with a
#'   multithreaded BLAS set it to one thread when \code{n_threads > 1}. Defaults
#'   to \code{getOption("matrixCorr.threads", 1L)}.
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
#' @return A symmetric numeric matrix where the \code{(i, j)}-th element is
#' the Spearman correlation between the \code{i}-th and \code{j}-th
#' numeric columns of the input. When \code{ci = TRUE}, matrix output also
#' carries a \code{ci} attribute with elements \code{est}, \code{lwr.ci},
#' \code{upr.ci}, and \code{conf.level}. Thresholded output stores the
#' limits of the retained entries, as sparse matrices with the pattern of a
#' sparse result or as columns \code{lwr} and \code{upr} of an edge list. When
#' pairwise-complete evaluation is
#' used, pairwise sample sizes are stored in \code{attr(x, "diagnostics")$n_complete}.
#'
#' @details
#' For each column \eqn{j=1,\ldots,p}, let
#' \eqn{R_{\cdot j} \in \{1,\ldots,n\}^n} denote the (mid-)ranks of
#' \eqn{X_{\cdot j}}, assigning average ranks to ties. The mean rank is
#' \eqn{\bar R_j = (n+1)/2} regardless of ties. Define the centred rank
#' vectors \eqn{\tilde R_{\cdot j} = R_{\cdot j} - \bar R_j \mathbf{1}},
#' where \eqn{\mathbf{1}\in\mathbb{R}^n} is the all-ones vector. The
#' Spearman correlation between columns \eqn{i} and \eqn{j} is the Pearson
#' correlation of their rank vectors:
#' \deqn{
#' \rho_S(i,j) \;=\;
#' \frac{\sum_{k=1}^n (R_{ki}-\bar R_i)(R_{kj}-\bar R_j)}
#'      {\sqrt{\sum_{k=1}^n (R_{ki}-\bar R_i)^2}\;
#'       \sqrt{\sum_{k=1}^n (R_{kj}-\bar R_j)^2}}.
#' }
#' In matrix form, with \eqn{R=[R_{\cdot 1},\ldots,R_{\cdot p}]},
#' \eqn{\mu=(n+1)\mathbf{1}_p/2} for \eqn{\mathbf{1}_p\in\mathbb{R}^p}, and
#' \eqn{S_R=\bigl(R-\mathbf{1}\mu^\top\bigr)^\top
#'            \bigl(R-\mathbf{1}\mu^\top\bigr)/(n-1)},
#' the Spearman correlation matrix is
#' \deqn{
#' \widehat{\rho}_S \;=\; D^{-1/2} S_R D^{-1/2}, \qquad
#' D \;=\; \mathrm{diag}(\mathrm{diag}(S_R)).
#' }
#' When there are no ties, the familiar rank-difference formula obtains
#' \deqn{
#' \rho_S(i,j) \;=\; 1 - \frac{6}{n(n^2-1)} \sum_{k=1}^n d_k^2,
#' \quad d_k \;=\; R_{ki}-R_{kj},
#' }
#' but this expression does \emph{not} hold under ties; computing Pearson on
#' mid-ranks (as above) is the standard tie-robust approach. Without ties,
#' \eqn{\mathrm{Var}(R_{\cdot j})=(n^2-1)/12}; with ties, the variance is
#' smaller.
#'
#' \eqn{\rho_S(i,j) \in [-1,1]} and \eqn{\widehat{\rho}_S} is symmetric
#' positive semi-definite by construction (up to floating-point error). The
#' implementation symmetrises the result to remove round-off asymmetry.
#' Spearman's correlation is invariant to strictly monotone transformations
#' applied separately to each variable.
#'
#' \strong{Computational complexity.} Each column is ranked (mid-ranks) to form \eqn{R}.
#' The product \eqn{R^\top R} is computed via a 'BLAS' symmetric rank update
#' ('SYRK'), and centred using
#' \deqn{
#' (R-\mathbf{1}\mu^\top)^\top (R-\mathbf{1}\mu^\top)
#' \;=\; R^\top R \;-\; n\,\mu\mu^\top,
#' }
#' avoiding an explicit centred copy. Division by \eqn{n-1} yields the sample
#' covariance of ranks; standardising by \eqn{D^{-1/2}} gives \eqn{\widehat{\rho}_S}.
#' Columns with zero rank variance (all values equal) are returned as \code{NA}
#' along their row/column; the corresponding diagonal entry is also \code{NA}.
#'
#' When \code{na_method = "pairwise"}, each \eqn{(i,j)} estimate is recomputed
#' on the pairwise complete-case overlap of columns \eqn{i} and \eqn{j}.
#' Ranks computed once on a common sample make Spearman's matrix a Pearson
#' Gram matrix of those ranks, so positive semidefiniteness is guaranteed when
#' every coefficient is defined and finite. Pairwise deletion does not inherit
#' that guarantee. Use \code{\link{check_psd}()} to check a result.
#' When \code{ci = TRUE}, confidence intervals are computed in 'C++' using the
#' jackknife Euclidean-likelihood method of de Carvalho and Marques (2012).
#' For a pairwise estimate \eqn{U = \hat\rho_S}, delete-one jackknife
#' pseudo-values are formed as
#' \deqn{
#' Z_i = nU - (n-1)U_{(-i)}, \qquad i = 1,\ldots,n,
#' }
#' where \eqn{U_{(-i)}} is the Spearman correlation after removing observation
#' \eqn{i}. The confidence limits solve
#' \deqn{
#' \frac{n(U-\theta)^2}{n^{-1}\sum_{i=1}^n (Z_i - \theta)^2}
#' = \chi^2_{1,\;\texttt{conf\_level}}.
#' }
#' Each interval uses only the two columns of its pair. With thresholded
#' output and complete data, listwise deletion included, the limits are
#' therefore computed for the retained pairs alone and stored as described
#' under \code{\link{pearson_corr}}; they equal the limits of matrix output.
#' With \code{na_method = "pairwise"}, the matrix result is computed and the
#' limits of the retained pairs are kept.
#'
#' Ranking costs
#' \eqn{O\!\bigl(p\,n\log n\bigr)}; forming and normalising
#' \eqn{R^\top R} costs \eqn{O\!\bigl(n p^2\bigr)} with \eqn{O(p^2)} additional
#' memory. The optional jackknife Euclidean-likelihood confidence intervals add
#' \eqn{O\!\bigl(n\log n\bigr)} time per pair. Leaving out one observation
#' changes the sums of ranks by amounts that are updated exactly, without
#' ranking the other observations again.
#'
#' @note Missing values are rejected when \code{na_method = "error"}. A pair
#' with fewer than three complete observations is \code{NA}, with a warning.
#'
#' @references
#' Spearman, C. (1904). The proof and measurement of association between
#' two things. \emph{The American Journal of Psychology}, 15(1), 72-101.
#' \doi{10.2307/1412159}
#'
#' de Carvalho, M., & Marques, F. J. (2012). Jackknife Euclidean
#' likelihood-based inference for Spearman's rho. \emph{North American Actuarial
#' Journal}, 16(4), 487-492.
#' \doi{10.1080/10920277.2012.10597644}
#'
#' @examples
#' # Does ranking black cherry trees give the same association on a log scale?
#' X <- datasets::trees
#' X_mono <- transform(X, Volume = log(Volume))
#' sp_X <- spearman_rho(X)
#' sp_m <- spearman_rho(X_mono)
#' round(max(abs(sp_X - sp_m)), 3)
#'
#' print(sp_X, digits = 2)
#' summary(sp_X)
#' estimate(sp_X)
#' tidy(sp_X)
#' plot(sp_X)
#' check_psd(sp_X)
#'
#' ## Confidence intervals
#' sp_ci <- spearman_rho(X, ci = TRUE)
#' print(sp_ci, show_ci = "yes")
#' ci(sp_ci)
#' confint(sp_ci)
#'
#' ## Ties handled via mid-ranks
#' # Several cars have the same recorded speed.
#' tied <- datasets::cars
#' sp_tied <- spearman_rho(tied, ci = TRUE)
#' print(sp_tied, digits = 2, show_ci = "yes")
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(sp_X)
#' }
#'
#' @useDynLib matrixCorr, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [kendall_tau()], [pearson_corr()], \code{\link{print.spearman_rho}},
#'   \code{\link{plot.spearman_rho}}
#' @author Thiago de Paula Oliveira
#' @export
spearman_rho <- function(data,
                         na_method = c("error", "pairwise", "complete"),
                         ci = FALSE,
                         conf_level = 0.95,
                         n_threads = getOption("matrixCorr.threads", 1L),
                         output = c("matrix", "sparse", "edge_list"),
                         threshold = 0,
                         diag = TRUE,
                         ...) {
  .mc_corr_wrapper(
    data = data,
    dots = list(...),
    na_method = na_method,
    na_method_missing = missing(na_method),
    ci = ci,
    conf_level = conf_level,
    n_threads = n_threads,
    output = output,
    threshold = threshold,
    diag = diag,
    estimator_class = "spearman_rho",
    method = "spearman",
    description = "Pairwise Spearman's rank correlation matrix",
    kernel_matrix = function(x, ...) .mc_constant_diag_na(spearman_matrix_cpp(x, ...), x),
    kernel_pairwise = spearman_matrix_pairwise_cpp,
    kernel_threshold = spearman_threshold_triplets_cpp,
    min_n = 2L,
    symmetric = TRUE,
    thresholded_output = TRUE,
    pair_ci = if (isTRUE(ci)) .mc_spearman_pair_ci(conf_level, n_threads),
    small_sample_label = "Spearman correlation"
  )
}

# Jackknife Euclidean likelihood limits for retained pairs of complete data.
# Each interval uses only the two columns of its pair.
.mc_spearman_pair_ci <- function(conf_level, n_threads) {
  limits <- function(data, i, j, r) {
    spearman_pair_ci_cpp(data, i - 1L, j - 1L, conf_level, as.integer(n_threads))
  }
  list(limits = limits, meta = list(conf.level = conf_level), diag_limit = NaN)
}

.mc_spearman_pairwise_summary <- function(object,
                                          digits = 4,
                                          ci_digits = 3,
                                          show_ci = NULL) {
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )
  check_inherits(object, "spearman_rho")

  .mc_pairwise_matrix_summary(
    object,
    class_name = "summary.spearman_rho",
    digits = digits,
    ci_digits = ci_digits,
    show_ci = show_ci,
    include_p = NULL
  )
}

#' @rdname spearman_rho
#' @method print spearman_rho
#' @title Print Method for \code{spearman_rho} Objects
#'
#' @param x An object of class \code{spearman_rho}.
#' @param digits Integer; number of decimal places to print.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param ci_digits Integer; digits for Spearman confidence limits.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param ... Additional arguments passed to \code{print}.
#'
#' @return Invisibly returns the \code{spearman_rho} object.
#' @export
print.spearman_rho <- function(x,
                               digits = 4,
                               n = NULL,
                               topn = NULL,
                               max_vars = NULL,
                               width = NULL,
                               ci_digits = 3,
                               show_ci = NULL,
                               ...) {
  .mc_print_corr_matrix(
    x,
    header = "Spearman correlation matrix",
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
  invisible(x)
}

#' @rdname spearman_rho
#' @method plot spearman_rho
#' @title Plot Method for \code{spearman_rho} Objects
#'
#' @param x An object of class \code{spearman_rho}.
#' @param title Plot title. Default is \code{"Spearman's rank correlation
#' heatmap"}.
#' @param low_color Colour for the minimum rho value. Default is
#'  \code{"indianred1"}.
#' @param high_color Colour for the maximum rho value. Default is
#' \code{"steelblue1"}.
#' @param mid_color Colour for zero correlation. Default is \code{"white"}.
#' @param value_text_size Font size for displaying correlation values. Default
#' is \code{4}.
#' @param ci_text_size Text size for confidence intervals in the heatmap.
#' @param show_value Logical; if \code{TRUE} (default), overlay numeric values
#'   on the heatmap tiles.
#' @param ... Additional arguments passed to \code{ggplot2::theme()} or other
#' \code{ggplot2} layers.
#'
#' @return A \code{ggplot} object representing the heatmap.
#' @import ggplot2
#' @export
plot.spearman_rho <-
  function(x, title = "Spearman's rank correlation heatmap",
           low_color = "indianred1", high_color = "steelblue1",
           mid_color = "white", value_text_size = 4,
           ci_text_size = 3, show_value = TRUE, ...) {
    check_bool(show_value, arg = "show_value")
    ci <- .mc_ci_attr(x)
    if (is.null(ci) || is.null(ci$lwr.ci) || is.null(ci$upr.ci)) {
      return(.mc_plot_corr_matrix(
        x, class_name = "spearman_rho", fill_name = "Rho",
        title = title, low_color = low_color, high_color = high_color,
        mid_color = mid_color, value_text_size = value_text_size,
        show_value = show_value, ...
      ))
    }

    df <- .mc_plot_ci_df(x, ci, estimate_col = "rho")

    p <- ggplot2::ggplot(df, ggplot2::aes(x = Var2, y = Var1, fill = .data$rho)) +
      ggplot2::geom_tile(color = "white") +
      ggplot2::scale_fill_gradient2(
        low = low_color,
        high = high_color,
        mid = mid_color,
        midpoint = 0,
        limits = c(-1, 1),
        name = "Rho"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid = ggplot2::element_blank(),
        ...
      ) +
      ggplot2::coord_fixed() +
      ggplot2::labs(title = title, x = NULL, y = NULL)
  p <- .mc_add_positional_axis_scales(p, attr(df, "mc_axis_labels", exact = TRUE))

    if (isTRUE(show_value)) {
      p <- p + ggplot2::geom_text(ggplot2::aes(label = label), size = value_text_size, color = "black")
    }

    if (isTRUE(show_value) && any(!is.na(df$ci_label))) {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(label = ci_label, y = as.numeric(Var1) - 0.25),
        size = ci_text_size,
        color = "gray30",
        na.rm = TRUE
      )
    }

    p
  }

#' @rdname spearman_rho
#' @method summary spearman_rho
#' @param object An object of class \code{spearman_rho}.
#' @param ci_digits Integer; digits for Spearman confidence limits in the
#'   pairwise summary.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @export
summary.spearman_rho <- function(object,
                                 n = NULL,
                                 topn = NULL,
                                 max_vars = NULL,
                                 width = NULL,
                                 ci_digits = 3,
                                 show_ci = NULL,
                                 ...) {
  check_inherits(object, "spearman_rho")
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )
  if (is.null(.mc_ci_attr(object))) {
    return(.mc_summary_corr_matrix(object, topn = topn))
  }
  .mc_spearman_pairwise_summary(
    object,
    ci_digits = ci_digits,
    show_ci = show_ci
  )
}

#' @rdname spearman_rho
#' @method print summary.spearman_rho
#' @param x An object of class \code{summary.spearman_rho}.
#' @export
print.summary.spearman_rho <- function(x, digits = NULL, n = NULL,
                                       topn = NULL, max_vars = NULL,
                                       width = NULL, show_ci = NULL, ...) {
  .mc_print_pairwise_summary_digest(
    x,
    title = "Spearman correlation summary",
    digits = .mc_coalesce(digits, 4),
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ci_method = "jackknife_euclidean_likelihood",
    ...
  )
  invisible(x)
}


