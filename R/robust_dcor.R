#' @title Pairwise robust distance correlation
#'
#' @description
#' Computes robust distance correlations by applying the biloop transformation
#' to each numeric variable and then computing a U-centred robust
#' distance-correlation statistic on the transformed variables.
#'
#' @param data A numeric matrix or a data frame with at least two numeric
#'   columns. All non-numeric columns will be excluded.
#' @param na_method Character scalar controlling missing-data handling.
#'   \code{"error"} rejects missing, \code{NaN}, and infinite values.
#'   \code{"pairwise"} recomputes each estimate on its own pairwise
#'   complete-case overlap. This is permissive, but different matrix entries
#'   may be based on different rows. \code{"complete"} performs listwise
#'   deletion once across the retained numeric columns and then computes the
#'   estimator on the common complete sample.
#' @param p_value Logical (default \code{FALSE}). If \code{TRUE}, attach
#' permutation p-values for pairwise independence.
#' @param n_perm Positive integer; number of permutations used when
#' \code{p_value = TRUE}. Default \code{999}.
#' @param seed Optional positive integer seed for permutation inference. With
#'   \code{NULL}, the seed is drawn from R's random number generator, so
#'   \code{set.seed()} makes the p-values reproducible. The permutations are
#'   drawn with the C++ standard library, so a given seed reproduces the
#'   p-values on one platform but can give slightly different p-values under
#'   another compiler or standard library.
#' @param c_const Positive numeric tuning constant for the biloop
#' transformation. Default \code{4}.
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads. Defaults to
#' \code{getOption("matrixCorr.threads", 1L)}.
#' @param output Output representation for the computed estimates:
#'   \code{"matrix"} (default), \code{"sparse"}, or \code{"edge_list"}.
#' @param threshold Non-negative absolute-value filter for non-matrix outputs:
#'   keep entries with \code{abs(value) >= threshold}. Must be \code{0} when
#'   \code{output = "matrix"}.
#' @param diag Logical; whether to include diagonal entries in
#' \code{"sparse"} and \code{"edge_list"} outputs.
#' @param ... Not used. An unknown argument is an error.
#' @param x,object An object of class \code{robust_dcor}.
#' @param digits Integer; number of decimal places to print.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; \code{NULL}
#'   derives this from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param title Plot title.
#' @param low_color,high_color,mid_color Colours used in the heatmap.
#' @param value_text_size,ci_text_size Text sizes for plot labels.
#' @param show_value Logical; overlay numeric values if \code{TRUE}.
#'
#' @return A symmetric correlation result. Dense output inherits from
#' \code{robust_dcor}, \code{corr_matrix}, and \code{matrix}. Sparse and
#' edge-list outputs use the package-standard \code{corr_sparse} and
#' \code{corr_edge_list} representations.
#'
#' @section Relationship to [dcor()] and [bcdcor()]:
#' The default [dcor()] uses double centring on the original data and reports
#' the correlation scale. [bcdcor()] uses U-centring and reports a signed
#' squared-scale ratio on the original data. This function computes the
#' U-centred ratio on the biloop coordinates and clips negative values to zero.
#'
#' @details
#'
#' For each variable \eqn{x = (x_1,\ldots,x_n)}, the function first robustly
#' standardises values using the median
#' \deqn{m_x = \mathrm{median}(x)}
#' and the median absolute deviation, scaled as in [stats::mad()] to estimate
#' the standard deviation of normal data,
#' \deqn{s_x = 1.4826\,\mathrm{median}\{|x_i - m_x|\}.}
#' If this scale is zero or non-finite, the implementation falls back to
#' \eqn{\mathrm{IQR}(x) / 1.34898} and then the ordinary sample standard
#' deviation. Columns with no positive finite fallback scale are treated as
#' degenerate.
#'
#' The standardised value \eqn{z_i = (x_i - m_x) / s_x} is mapped to two
#' bounded coordinates by the biloop transformation
#' \deqn{\theta_i = 2\pi\tanh(z_i / c),}
#' \deqn{u_i =
#' \begin{cases}
#' c\{1-\cos(\theta_i)\}, & z_i > 0,\\
#' -c\{1-\cos(\theta_i)\}, & z_i < 0,\\
#' 0, & z_i = 0,
#' \end{cases}}
#' and
#' \deqn{v_i = \sin(\theta_i).}
#' Pairwise distances are Euclidean distances in this transformed
#' two-dimensional space,
#' \deqn{D^{(j)}_{ab} =
#' \left[(u_{aj}-u_{bj})^2 + (v_{aj}-v_{bj})^2\right]^{1/2},\quad a \ne b,}
#' with zero diagonal.
#'
#' The transformed distance matrix is U-centred as
#' \deqn{A^{(j)}_{ab} =
#' D^{(j)}_{ab} - \frac{r^{(j)}_a + r^{(j)}_b}{n - 2}
#' + \frac{S^{(j)}}{(n - 1)(n - 2)},\quad a \ne b,}
#' where \eqn{r^{(j)}_a = \sum_{b \ne a}D^{(j)}_{ab}} and
#' \eqn{S^{(j)} = \sum_{a \ne b}D^{(j)}_{ab}}. The diagonal of
#' \eqn{A^{(j)}} is zero.
#'
#' For variables \eqn{j} and \eqn{k}, the U-centred robust squared distance
#' covariance estimator is
#' \deqn{\widehat{\mathrm{dCov}}^2_u(j,k) =
#' \frac{2}{n(n-3)}\sum_{a < b} A^{(j)}_{ab} A^{(k)}_{ab}.}
#' For positive transformed distance variances, define
#' \deqn{T_U = \frac{\widehat{\mathrm{dCov}}^2_u(j,k)}
#' {\sqrt{\widehat{\mathrm{dCov}}^2_u(j,j)\widehat{\mathrm{dCov}}^2_u(k,k)}}.}
#' The reported estimate is \eqn{\max(0,T_U)} and lies in \eqn{[0,1]}.
#' An off-diagonal coefficient is \code{NA} when either transformed
#' distance variance is zero or fewer than four complete pairs are available.
#' The clipped U-centred ratio is the matrixCorr finite-sample convention
#' for the biloop transformation of Leyder et al. (2026, Section 5).
#'
#' \strong{Computational complexity.} The distances cost \eqn{O(n^2 p)}, and the
#' products for all pairs cost \eqn{O(n^2 p^2)}. Permutation inference is computed
#' for every unique column pair, so that work grows as
#' \eqn{p(p-1)n_\mathrm{perm}/2}. A warning is given for large requests. Reduce
#' \code{n_perm} or the number of columns, or leave out the p-values, when this
#' cost is not intended.
#'
#' @references
#' Leyder, S., Raymaekers, J., & Rousseeuw, P. J. (2026). Robust distance
#' covariance. \emph{International Statistical Review}, 94(1), 1--25.
#' \doi{10.1111/insr.70005}
#'
#' Székely, G. J., & Rizzo, M. L. (2014). Partial distance correlation with
#' methods for dissimilarities. \emph{The Annals of Statistics}, 42(6),
#' 2382--2412. \doi{10.1214/14-AOS1255}
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [dcor()], [bcdcor()], [wincor()], [pbcor()], [skipped_corr()]
#'
#' @examples
#' # Do hotter stars tend to be brighter in the Cygnus OB1 star cluster?
#' # The giant stars have a different temperature-luminosity pattern.
#' X <- robustbase::starsCYG
#' c(classical = estimate(dcor(X, squared = TRUE))[1, 2], robust = estimate(robust_dcor(X))[1, 2])
#'
#' ## One diagonal outlier can inflate classical dCor more than robust dCor.
#' set.seed(45)
#' x <- rnorm(20)
#' y <- rnorm(20)
#' x[1] <- 10
#' y[1] <- 10
#' X_out <- cbind(x = x, y = y)
#'
#' classical <- dcor(X_out, squared = TRUE)
#' robust <- robust_dcor(X_out)
#' round(c(
#'   dcor_squared = classical["x", "y"],
#'   robust_dcor = robust["x", "y"]
#' ), 3)
#'
#' print(classical)
#' print(robust)
#' summary(robust)
#' estimate(robust)
#' tidy(robust)
#' plot(robust)
#' check_psd(robust)
#'
#' ## Several variables.
#' set.seed(7)
#' z <- rnorm(120)
#' X_multi <- cbind(
#'   linear = z + rnorm(120, sd = 0.3),
#'   nonlinear = z^2 + rnorm(120, sd = 0.3),
#'   noise = rnorm(120),
#'   outlier = rnorm(120)
#' )
#' X_multi[1, "outlier"] <- 12
#' X_multi[1, "noise"] <- 12
#'
#' robust_multi <- robust_dcor(X_multi)
#'
#' print(robust_multi)
#' summary(robust_multi)
#' plot(robust_multi)
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(robust_multi)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
robust_dcor <- function(data,
                        na_method = c("error", "pairwise", "complete"),
                        p_value = FALSE,
                        n_perm = 999L,
                        seed = NULL,
                        c_const = 4,
                        n_threads = getOption("matrixCorr.threads", 1L),
                        output = c("matrix", "sparse", "edge_list"),
                        threshold = 0,
                        diag = TRUE,
                        ...) {
  output_cfg <- .mc_validate_output_args(
    output = output,
    threshold = threshold,
    diag = diag
  )

  legacy_args <- .mc_take_deprecated_args(list(...), c("check_na", "inference"), warn = FALSE)
  na_cfg <- resolve_na_args(
    na_method = na_method,
    check_na = legacy_args$check_na %||% NULL,
    na_method_missing = missing(na_method),
    allowed = c("error", "pairwise", "complete")
  )

  check_bool(p_value, arg = "p_value")
  if (!is.null(legacy_args$inference)) {
    .mc_warn_deprecated_arg("inference")
    inference <- match_arg(legacy_args$inference, c("none", "permutation"), arg_name = "inference")
    if (identical(inference, "permutation")) p_value <- TRUE
  }
  check_scalar_numeric(c_const, arg = "c_const", lower = 0, closed_lower = FALSE)
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")

  if (!is.null(seed)) seed <- check_scalar_int_pos(seed, arg = "seed")
  if (isTRUE(p_value)) {
    n_perm <- check_scalar_int_pos(n_perm, arg = "n_perm")
    if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  }

  numeric_data <- validate_corr_input(data, check_na = na_cfg$check_na)
  diagnostics_extra <- NULL
  if (identical(na_cfg$na_method, "complete")) {
    cc <- .mc_complete_case_matrix(numeric_data, min_n = 4L, arg = "data")
    numeric_data <- cc$data
    diagnostics_extra <- cc$diagnostics
  }
  colnames_data <- colnames(numeric_data)
  dn <- .mc_square_dimnames(colnames_data)

  if (isTRUE(p_value)) {
    .mc_warn_large_robust_dcor_permutation_request(
      n_cols = ncol(numeric_data),
      n_perm = n_perm
    )
  }

  prev_threads <- .mc_prepare_omp_threads(
    n_threads
  )
  if (!is.null(prev_threads)) {
    on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
  }

  diagnostics <- NULL
  inference_attr <- NULL
  if (!identical(na_cfg$na_method, "pairwise") && !isTRUE(p_value)) {
    est <- .mc_robust_dcor_blocks(numeric_data, c_const, n_threads)
  } else {
    res <- robust_dcor_matrix_pairwise_cpp(
      numeric_data,
      c_const = c_const,
      return_inference = isTRUE(p_value),
      n_perm = n_perm,
      seed = seed,
      n_threads = n_threads
    )
    est <- res$est
    diagnostics <- list(
      n_complete = .mc_set_matrix_dimnames(unclass(res$n_complete), colnames_data),
      scale_method = "median_mad_with_fallback"
    )

    if (isTRUE(p_value)) {
      inference_attr <- list(
        method = "permutation",
        estimate = .mc_set_matrix_dimnames(unclass(res$estimate), colnames_data),
        statistic = NULL,
        parameter = matrix(
          n_perm,
          nrow = ncol(numeric_data),
          ncol = ncol(numeric_data),
          dimnames = dn
        ),
        p_value = .mc_set_matrix_dimnames(unclass(res$p_value), colnames_data),
        alternative = "greater",
        n_perm = n_perm
      )
    }
  }
  diagnostics <- .mc_merge_diagnostics(diagnostics, diagnostics_extra)

  est <- .mc_set_matrix_dimnames(est, colnames_data)

  out <- .mc_structure_corr_matrix(
    est,
    class_name = "robust_dcor",
    method = "robust_distance_correlation",
    description = paste0(
      "Biloop-transformed robust distance correlation; c_const = ",
      c_const,
      "; NA mode = ",
      na_cfg$na_method,
      "."
    ),
    symmetric = TRUE,
    diagnostics = diagnostics,
    dimnames = dn,
    extra_attrs = c(
      list(
        transform = "biloop",
        c_const = c_const,
        standardise = "median_mad",
        classical_ref = "dcor"
      ),
      if (!is.null(inference_attr)) list(inference = inference_attr)
    )
  )

  .mc_finalize_corr_output_fast(
    out,
    output = output_cfg$output,
    threshold = output_cfg$threshold,
    diag = output_cfg$diag
  )
}

.mc_warn_large_robust_dcor_permutation_request <- function(n_cols,
                                                           n_perm,
                                                           warn_at = 100000L) {
  n_pairs <- choose(as.numeric(n_cols), 2)
  n_tests <- n_pairs * as.numeric(n_perm)
  if (!is.finite(n_tests) || n_tests <= warn_at) {
    return(invisible(FALSE))
  }

  cli::cli_warn(
    c(
      "Permutation inference for {.fn robust_dcor} can be expensive.",
      "i" = "This request runs {format(n_pairs, big.mark = ',')} pairwise permutation test{?s} x {format(n_perm, big.mark = ',')} permutation{?s} = {format(n_tests, big.mark = ',')} resampled pair evaluations.",
      "i" = "Reduce {.arg n_perm}, reduce the number of columns, or set {.arg p_value} = {.val FALSE} if p-values are not needed."
    ),
    class = c("matrixCorr_warning", "matrixCorr_permutation_warning")
  )
  invisible(TRUE)
}

#' @rdname robust_dcor
#' @method print robust_dcor
#' @export
print.robust_dcor <- function(x,
                              digits = 4,
                              n = NULL,
                              topn = NULL,
                              max_vars = NULL,
                              width = NULL,
                              show_ci = NULL,
                              ...) {
  .mc_print_corr_matrix(
    x,
    header = "Robust distance correlation matrix",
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

#' @rdname robust_dcor
#' @method summary robust_dcor
#' @export
summary.robust_dcor <- function(object, topn = NULL, show_ci = NULL, ...) {
  NextMethod("summary")
}

#' @rdname robust_dcor
#' @method plot robust_dcor
#' @export
plot.robust_dcor <- function(x,
                             title = NULL,
                             low_color = "indianred1",
                             high_color = "steelblue1",
                             mid_color = "white",
                             value_text_size = 4,
                             ci_text_size = 3,
                             show_value = TRUE,
                             ...) {
  .mc_plot_corr_result(
    x,
    title = title %||% "Robust distance correlation heatmap",
    low_color = low_color,
    high_color = high_color,
    mid_color = mid_color,
    value_text_size = value_text_size,
    ci_text_size = ci_text_size,
    show_value = show_value,
    ...
  )
}

# Cache at most two blocks of packed distance triangles. A single pair
# still needs two triangles even when those alone exceed the budget.
.mc_robust_dcor_blocks <- function(x, c_const, n_threads, budget = 512 * 1024^2) {
  p <- ncol(x)
  bytes <- 4 * nrow(x) * (nrow(x) - 1)
  if (p * bytes <= budget) return(robust_dcor_matrix_cpp(x, c_const, n_threads))
  width <- max(1, floor(budget / (2 * bytes)))
  blocks <- split(seq_len(p), ceiling(seq_len(p) / width))
  out <- matrix(NA_real_, p, p)
  for (j in seq_along(blocks)) {
    for (i in seq_len(j - 1L)) {
      cols <- c(blocks[[i]], blocks[[j]])
      out[cols, cols] <- robust_dcor_matrix_cpp(x[, cols, drop = FALSE], c_const, n_threads)
    }
  }
  out
}
