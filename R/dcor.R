#' @title Pairwise distance correlation (dCor)
#'
#' @description
#' Computes pairwise distance correlations for the numeric columns of a matrix or
#' data frame. Population distance correlation is a non-negative measure of
#' dependence that can capture nonlinear and non-monotonic relationships. By
#' default, `dcor()` returns the conventional sample distance
#' correlation \eqn{R_n}; set `squared = TRUE` to return \eqn{R_n^2}.
#'
#' @param data A numeric matrix or a data frame with at least two numeric
#'   columns. All non-numeric columns will be excluded.
#' @param squared Logical; if `FALSE` (default), return the correlation-scale
#'   estimate. If `TRUE`, return the squared-scale result described below.
#' @param estimator One of `v` (conventional, default), `u` (U-centred), or
#'   `improved` (bootstrap-weighted U/V combination).
#' @param n_boot Number of smoothed bootstrap replicates per pair for `improved`
#'   (at least two). Use `set.seed()` for reproducibility.
#' @param bandwidth Positive smoothing bandwidth in observation units, either
#'   shared or one per retained numeric column. By default, `stats::bw.nrd0`
#'   is applied to each margin on the rows used for that pair. This rule is
#'   the package default. The source paper does not prescribe a rule.
#' @param na_method Character scalar controlling missing-data handling.
#'   \code{"error"} rejects missing, \code{NaN}, and infinite values.
#'   \code{"pairwise"} recomputes each estimate on its own pairwise
#'   complete-case overlap. This is permissive, but different matrix entries
#'   may be based on different rows. \code{"complete"} performs listwise
#'   deletion once across the retained numeric columns and then computes the
#'   estimator on the common complete sample.
#' @param p_value Logical (default \code{FALSE}). Compatibility option. If
#'   \code{TRUE}, attach the Székely-Rizzo t-test metadata computed from the
#'   signed bias-corrected statistic returned by `bcdcor()`, not from the
#'   estimates in the main matrix.
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads. Defaults to
#'   \code{getOption("matrixCorr.threads", 1L)}.
#' @param output Output representation for the computed estimates:
#'   \code{"matrix"} (default), \code{"sparse"}, or \code{"edge_list"}.
#' @param threshold Non-negative absolute-value filter for non-matrix outputs:
#'   keep entries with \code{abs(value) >= threshold}. Must be \code{0} when
#'   \code{output = "matrix"}.
#' @param diag Logical; whether to include diagonal entries in
#'   \code{"sparse"} and \code{"edge_list"} outputs.
#' @param ... Not used. An unknown argument is an error.
#'
#' @return A symmetric correlation result where the \code{(i, j)} entry is
#' the selected estimate. The `estimator` attribute identifies the method.
#' For improved estimates, `attr(result, "diagnostics")$lambda`
#' gives the weight on U for each pair (`NA` where no weight was fitted). When
#' `p_value = TRUE`, the `inference` attribute contains
#' `bcdcor`, `statistic`, `parameter`, and `p_value`; the t-test uses the
#' signed U-centred statistic in `inference$bcdcor`.
#'
#' @details
#' For distances \eqn{a_{ij}=|x_i-x_j|}, define the conventional doubly centred
#' distances
#' \deqn{A_{ij}=a_{ij}-\bar a_{i\cdot}-\bar a_{\cdot j}+\bar a_{\cdot\cdot}.}
#' Define \eqn{B_{ij}} analogously for \eqn{y}. The sample squared distance
#' covariance is
#' \deqn{V_n^2(x,y)=\frac{1}{n^2}\sum_{i,j} A_{ij}B_{ij},}
#' with \eqn{V_n^2(x,x)} and \eqn{V_n^2(y,y)} defined analogously. The
#' conventional squared distance correlation is
#' \deqn{R_n^2(x,y)=
#' \frac{V_n^2(x,y)}{\sqrt{V_n^2(x,x)V_n^2(y,y)}}.}
#' By default, `dcor()` returns \eqn{R_n=\sqrt{R_n^2}} unless `squared = TRUE`.
#'
#' For `estimator = "u"`, the squared-scale estimate is the signed ratio
#' returned by `bcdcor()`. On the correlation scale we use its signed square
#' root, following the software convention used in the authors' simulations.
#' Unbiasedness applies to squared distance covariance before normalisation.
#'
#' For `estimator = "improved"`, Algorithm 1 of Monroy-Castillo et al. (2025)
#' resamples paired rows with replacement and adds independent Gaussian noise
#' to each margin. Bootstrap biases use the observed V estimate as reference.
#' We use sample variances and covariances (divisor `n_boot - 1`) in equation (8)
#' and constrain the weight on U to the unit interval. When bootstrap
#' moments are undefined the estimate is NA. When the criterion is flat we
#' use V. The combination can be negative. With `squared = TRUE` we return
#' the ordinary square of the fitted combination. This argument changes the
#' reporting scale only for the improved estimator.
#'
#' Under the required finite first-moment conditions, population distance
#' correlation is zero if and only if the variables are independent. This
#' population property should not be read as a sample-level test by itself.
#'
#' \strong{Computational complexity.} A pair costs \eqn{O(n \log n)} time through
#' sorted sums. The improved
#' estimator repeats the calculation for each of the `n_boot` replicates of each
#' pair.
#'
#' @section Difference between `dcor()` and `bcdcor()`:
#' By default, `dcor()` returns conventional non-negative distance correlation \eqn{R_n}.
#' `dcor(squared = TRUE)` returns conventional \eqn{R_n^2}. `bcdcor()` returns
#' a U-centred bias-corrected squared distance-correlation statistic that may be
#' negative in finite samples and is used by the bias-corrected dCor t-test. In
#' finite samples, `bcdcor(x)` is not generally equal to `dcor(x)^2`.
#'
#' The t reference distribution is a limit for increasing dimension. With
#' single columns it is an approximation, and the test can reject slightly more
#' often than the nominal level. `hsic()` offers a permutation test.
#'
#' @note Requires \eqn{n \ge 4}. Columns with zero distance variance yield
#' \code{NA} in their off-diagonal row/column entries.
#'
#' @references
#' Székely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007).
#' Measuring and testing dependence by correlation of distances.
#' \emph{Annals of Statistics}, 35(6), 2769-2794.
#' \doi{10.1214/009053607000000505}
#'
#' Székely, G. J., & Rizzo, M. L. (2013). The distance correlation t-test of
#' independence in high dimension. \emph{Journal of Multivariate Analysis},
#' 117, 193-213.
#' \doi{10.1016/j.jmva.2013.02.012}
#'
#' Monroy-Castillo, B. E., Jácome, M. A., & Cao, R. (2025). Improved distance
#' correlation estimation. \emph{Applied Intelligence}, 55(4), 263.
#' \doi{10.1007/s10489-024-05940-x}
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [bcdcor()], [robust_dcor()], [hsic()]
#'
#' @examples
#' # Is eruption duration associated with waiting time to the next eruption?
#' X <- datasets::faithful
#' D <- dcor(X)
#' print(D, digits = 2)
#' summary(D)
#' estimate(D)
#' tidy(D)
#' plot(D)
#' check_psd(D)
#'
#' ## The squared scale and the U-centred estimator
#' dcor(X, squared = TRUE)
#' dcor(X, estimator = "u")
#'
#' \donttest{
#' ## A curved relation that Pearson correlation misses
#' set.seed(123)
#' n <- 300
#' x <- rnorm(n)
#' y <- x^2 + rnorm(n, sd = 0.25)
#'
#' cor(x, y)
#' dcor(cbind(x = x, y = y))
#'
#' ## Test of independence through dcor()
#' fit <- dcor(cbind(x = x, y = y), p_value = TRUE)
#' fit
#'
#' # The displayed matrix contains conventional dCor.
#' # The attached t-test is based on the signed bias-corrected statistic.
#' inf <- attr(fit, "inference")
#' inf$bcdcor
#' inf$p_value
#'
#' ## Missing-data modes
#' X_miss <- cbind(
#'   a = c(1, 2, NA, 4, 5, 6),
#'   b = c(2, 3, 4, 5, NA, 7),
#'   c = c(6, 5, 4, 3, 2, 1)
#' )
#'
#' dcor(X_miss, na_method = "complete")
#' dcor(X_miss, na_method = "pairwise")
#'
#' ## Edge-list output for larger matrices
#' set.seed(11)
#' X <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' colnames(X) <- paste0("V", seq_len(ncol(X)))
#'
#' dcor(
#'   X,
#'   output = "edge_list",
#'   threshold = 0.2,
#'   diag = FALSE
#' )
#' }
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(D)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
dcor <- function(data,
                 squared = FALSE,
                 na_method = c("error", "pairwise", "complete"),
                 p_value = FALSE,
                 n_threads = getOption("matrixCorr.threads", 1L),
                 output = c("matrix", "sparse", "edge_list"),
                 threshold = 0,
                 diag = TRUE,
                 ...,
                 estimator = c("v", "u", "improved"),
                 n_boot = 1000L,
                 bandwidth = NULL) {
  estimator <- if (missing(estimator) || identical(estimator, "v")) "v" else .mc_match_arg(estimator)
  check_bool(squared, arg = "squared")
  if (estimator == "v" && ...length() == 0L && missing(na_method) &&
      isFALSE(p_value) && missing(output) && missing(threshold) && missing(diag)) {
    return(.mc_dcor_dense(data, n_threads, squared = squared))
  }
  renamed_args <- .mc_take_renamed_args("dcor", list(...), given = c(if (!missing(n_boot)) "n_boot"))
  if ("n_boot" %in% names(renamed_args$values)) n_boot <- renamed_args$values$n_boot
  output_cfg <- .mc_prepare_corr_output(output, threshold, diag)
  na_cfg <- .mc_resolve_corr_na(
    na_method = na_method,
    dots = renamed_args$dots,
    na_method_missing = missing(na_method),
    allowed = c("error", "pairwise", "complete")
  )
  if (!isFALSE(p_value)) {
    check_bool(p_value, arg = "p_value")
  } else if (!is.logical(p_value) || length(p_value) != 1L || is.na(p_value)) {
    check_bool(p_value, arg = "p_value")
  }
  input <- .mc_prepare_corr_input(data, na_cfg = na_cfg, min_n = 4L)
  if (estimator == "improved" && !is.null(bandwidth)) {
    # Keep explicit bandwidths in the original observation units.
    if (is.numeric(bandwidth) && length(bandwidth) %in% c(1L, ncol(input$data))) {
      magnitudes <- apply(abs(input$data), 2L, function(v) max(v[is.finite(v)], 0))
      adjust <- magnitudes > 0 & (magnitudes < 1e-140 | magnitudes > 1e140)
      if (any(adjust)) bandwidth <- bandwidth / ifelse(adjust, magnitudes, 1)
    }
  }
  input$data <- .mc_dcor_centre(input$data)
  diagnostics <- NULL
  inference_attr <- NULL

  .mc_with_omp_threads(
    n_threads,
    {
      pairwise <- identical(na_cfg$na_method, "pairwise")
      if (estimator != "v" || p_value) {
        if (pairwise || p_value) {
          bc_pairwise <- bcdcor_matrix_pairwise_cpp(input$data, return_inference = p_value)
          u2 <- if (p_value) bc_pairwise$estimate else bc_pairwise$est
        } else {
          u2 <- bcdcor_matrix_cpp(input$data)
        }
      }
      if (estimator != "u") {
        v_squared <- estimator == "v" && squared
        if (pairwise) {
          v_pair <- dcor_matrix_pairwise_cpp(input$data, squared = v_squared)
          dcor_matrix <- v_pair$est
        } else {
          dcor_matrix <- dcor_matrix_cpp(input$data, squared = v_squared)
        }
      }
      if (pairwise) {
        counts <- if (estimator == "v") v_pair$n_complete else bc_pairwise$n_complete
        diagnostics <- list(n_complete = .mc_set_matrix_dimnames(counts, input$colnames))
      }
      if (estimator == "u") {
        dcor_matrix <- if (squared) u2 else sign(u2) * sqrt(abs(u2))
      }
      if (estimator == "improved") {
        n_boot <- check_scalar_int_pos(n_boot, arg = "n_boot")
        if (n_boot < 2L) .mc_abort("{.arg n_boot} must be at least two.")
        p <- ncol(input$data)
        if (!is.null(bandwidth) && (!is.numeric(bandwidth) ||
            !length(bandwidth) %in% c(1L, p) || any(!is.finite(bandwidth) | bandwidth <= 0))) {
          .mc_abort("{.arg bandwidth} must be positive and finite, shared or one per column.")
        }
        if (!is.null(bandwidth)) bandwidth <- rep_len(bandwidth, p)
        lambda <- matrix(NA_real_, p, p, dimnames = input$dimnames)
        for (j in seq.int(2L, p)) {
          for (i in seq_len(j - 1L)) {
            v <- dcor_matrix[i, j]
            u <- sign(u2[i, j]) * sqrt(abs(u2[i, j]))
            value <- NA_real_
            if (is.finite(v) && is.finite(u)) {
              keep <- is.finite(input$data[, i]) & is.finite(input$data[, j])
              weight <- .mc_dcor_weight(input$data[keep, i], input$data[keep, j],
                                        v, n_boot, bandwidth[c(i, j)])
              lambda[i, j] <- lambda[j, i] <- weight
              value <- weight * u + (1 - weight) * v
            }
            dcor_matrix[i, j] <- dcor_matrix[j, i] <- value
          }
        }
        diagnostics$lambda <- lambda
        if (squared) dcor_matrix <- dcor_matrix^2
      }

      if (isTRUE(p_value)) {
        diagnostics <- .mc_merge_diagnostics(
          diagnostics,
          list(n_complete = .mc_set_matrix_dimnames(unclass(bc_pairwise$n_complete), input$colnames))
        )
        inference_attr <- list(
          method = "bcdcor_t_test",
          bcdcor = .mc_set_matrix_dimnames(unclass(bc_pairwise$estimate), input$colnames),
          statistic = .mc_set_matrix_dimnames(unclass(bc_pairwise$statistic), input$colnames),
          parameter = .mc_set_matrix_dimnames(unclass(bc_pairwise$parameter), input$colnames),
          p_value = .mc_set_matrix_dimnames(unclass(bc_pairwise$p_value), input$colnames),
          alternative = "greater"
        )
      }

      .mc_finalize_corr_result(
        mat = dcor_matrix,
        class_name = "dcor",
        method = "distance_correlation",
        description = .mc_dcor_description(squared, estimator),
        output_cfg = output_cfg,
        diagnostics = .mc_merge_diagnostics(diagnostics, input$diagnostics),
        dimnames = input$dimnames,
        symmetric = TRUE,
        extra_attrs = c(
          list(squared = squared, estimator = estimator),
          if (!is.null(inference_attr)) list(inference = inference_attr)
        )
      )
    }
  )
}

# Build the fixed metadata once through the shared constructor. Only the
# dimensions and names depend on the observations in the default dense call.
.mc_dcor_metadata <- local({
  templates <- list()
  function(bias_corrected, squared) {
    key <- if (bias_corrected) "u" else if (squared) "v2" else "v"
    if (is.null(templates[[key]])) {
      mat <- diag(2L)
      out <- if (bias_corrected) {
        .mc_new_corr_matrix(mat, "bcdcor", "bias_corrected_distance_correlation",
                            .mc_bcdcor_description(), symmetric = TRUE)
      } else {
        .mc_new_corr_matrix(mat, "dcor", "distance_correlation",
                            .mc_dcor_description(squared), symmetric = TRUE,
                            extra_attrs = list(squared = isTRUE(squared), estimator = "v"))
      }
      templates[[key]] <<- attributes(out)
    }
    templates[[key]]
  }
})

.mc_dcor_dense <- function(data, n_threads, squared = FALSE, bias_corrected = FALSE) {
  input <- .mc_prepare_corr_input(data, list(na_method = "error", check_na = TRUE), min_n = 4L)
  x <- dcor_centre_cpp(input$data)
  mat <- .mc_with_omp_threads(n_threads, {
    if (bias_corrected) bcdcor_matrix_cpp(x) else dcor_matrix_cpp(x, squared)
  })
  attrs <- .mc_dcor_metadata(bias_corrected, squared)
  attrs$dim <- attrs$corr_dim <- dim(mat)
  attrs$dimnames <- attrs$corr_dimnames <- input$dimnames
  if (!bias_corrected) attrs$squared <- squared
  attributes(mat) <- attrs
  mat
}

# Distances do not depend on location, but the O(n log n) sums cancel when means
# are large relative to the spread, so columns are centred first.
.mc_dcor_centre <- function(x) {
  for (j in seq_len(ncol(x))) {
    v <- x[, j]
    ok <- is.finite(v)
    magnitude <- max(abs(v[ok]), 0)
    if (magnitude > 0 && (magnitude < 1e-140 || magnitude > 1e140)) {
      v <- v / magnitude
    }
    centre <- mean(v[ok])
    if (is.finite(centre)) x[, j] <- v - centre
  }
  x
}

.mc_dcor_weight <- function(x, y, v, B, bandwidth) {
  if (is.null(bandwidth)) bandwidth <- c(stats::bw.nrd0(x), stats::bw.nrd0(y))
  n <- length(x)
  u_boot <- v_boot <- numeric(B)
  for (b in seq_len(B)) {
    rows <- sample.int(n, n, replace = TRUE)
    xb <- x[rows] + bandwidth[1L] * stats::rnorm(n)
    yb <- y[rows] + bandwidth[2L] * stats::rnorm(n)
    u2 <- bcdcor_pair_cpp(xb, yb)
    u_boot[b] <- sign(u2) * sqrt(abs(u2))
    v_boot[b] <- dcor_pair_cpp(xb, yb)
  }
  if (any(!is.finite(u_boot)) || any(!is.finite(v_boot))) return(NA_real_)
  # Equation (8), collecting differences before estimating the moments.
  delta <- v_boot - u_boot
  bias_diff <- mean(delta)
  denominator <- stats::var(delta) + bias_diff^2
  if (denominator == 0) return(0)
  numerator <- stats::cov(v_boot, delta) + (mean(v_boot) - v) * bias_diff
  max(0, min(1, numerator / denominator))
}

.mc_dcor_description <- function(squared = FALSE, estimator = "v") {
  if (estimator != "v") {
    scale <- if (squared) "squared distance correlation" else "distance correlation"
    return(sprintf("Pairwise %s matrix (%s estimator)", scale, estimator))
  }
  if (isTRUE(squared)) {
    "Pairwise squared distance correlation matrix"
  } else {
    "Pairwise distance correlation matrix"
  }
}

.mc_bcdcor_description <- function() {
  "Pairwise bias-corrected squared distance correlation matrix"
}

#' @title Pairwise bias-corrected squared distance correlation
#'
#' @description
#' Computes the U-centred bias-corrected squared distance-correlation statistic
#' for every pair of numeric columns of a matrix or data frame. Unlike
#' conventional distance correlation, this finite-sample statistic may be
#' negative. It is the statistic used by the Székely-Rizzo bias-corrected
#' distance-correlation t-test.
#'
#' @inheritParams dcor
#' @param p_value Logical (default \code{FALSE}). If \code{TRUE}, attach
#'   pairwise p-values, test statistics, and degrees of freedom from the
#'   bias-corrected distance-correlation t-test.
#' @param low_color,mid_color,high_color Colours used in the `bcdcor()` heatmap.
#'
#' @return A symmetric correlation result where the \code{(i, j)} entry is the
#' signed U-centred bias-corrected squared distance-correlation statistic. The
#' object has class \code{bcdcor}. When `p_value = TRUE`, the `inference`
#' attribute contains `bcdcor`, `statistic`, `parameter`, and `p_value`.
#'
#' @details
#' Let \eqn{A^{(x)}} and \eqn{A^{(y)}} be U-centred distance matrices. The
#' U-centred construction provides an unbiased estimator of squared distance
#' covariance,
#' \deqn{V_{n,U}^2(x,y)=\frac{1}{n(n-3)}
#'       \sum_{i \ne j} A^{(x)}_{ij} A^{(y)}_{ij}.}
#' The bias-corrected squared distance-correlation statistic is
#' \deqn{R_n^\ast(x,y)=
#' \frac{V_{n,U}^2(x,y)}
#'      {\sqrt{V_{n,U}^2(x,x)V_{n,U}^2(y,y)}}.}
#' This ratio is signed and may be negative in finite samples.
#'
#' When `p_value = TRUE`, the t statistic is
#' \deqn{T = \sqrt{M - 1}\frac{R_n^\ast}
#'        {\sqrt{1 - (R_n^\ast)^2}}, \quad
#'        M=\frac{n(n-3)}{2},}
#' referenced to a Student \eqn{t} distribution with \eqn{M-1} degrees of
#' freedom. The signed statistic is not clipped before inference.
#'
#' A column whose U-centred variance is zero has no coefficient and gives
#' \code{NA}. This holds for a constant column and for a column in which only one
#' value differs from the others.
#'
#' A pair costs \eqn{O(n \log n)} time through sorted sums. With fewer than 64
#' rows the direct \eqn{O(n^2)} sums are used.
#'
#' @section Difference between `dcor()` and `bcdcor()`:
#' By default, `dcor()` returns conventional non-negative distance correlation \eqn{R_n}.
#' `dcor(squared = TRUE)` returns conventional \eqn{R_n^2}. `bcdcor()` returns
#' the U-centred bias-corrected squared statistic used by the t-test. In finite
#' samples, `bcdcor(x)` is not generally equal to `dcor(x)^2`.
#'
#' The t reference distribution is a limit for increasing dimension. With
#' single columns it is an approximation, and the test can reject slightly more
#' often than the nominal level. `hsic()` offers a permutation test.
#'
#' @references
#' Székely, G. J., & Rizzo, M. L. (2013). The distance correlation t-test of
#' independence in high dimension. \emph{Journal of Multivariate Analysis},
#' 117, 193-213.
#' \doi{10.1016/j.jmva.2013.02.012}
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [dcor()], [robust_dcor()], [hsic()]
#'
#' @examples
#' # Is eruption duration associated with waiting time to the next eruption?
#' X <- datasets::faithful
#' dcor(X, squared = TRUE)
#'
#' B <- bcdcor(X)
#' print(B, digits = 2)
#' summary(B)
#' estimate(B)
#' tidy(B)
#' plot(B)
#' check_psd(B)
#'
#' \donttest{
#' ## Two independent variables can give a negative value
#' set.seed(3)
#' bcdcor(cbind(x = rnorm(80), y = rnorm(80)))
#'
#' ## Bias-corrected dCor t-test
#' set.seed(2026)
#' n <- 80
#' x <- rnorm(n)
#' y <- x^2 + rnorm(n, sd = 0.25)
#' X <- cbind(x = x, y = y)
#'
#' fit <- bcdcor(X, p_value = TRUE)
#'
#' fit
#' summary(fit)
#'
#' inf <- attr(fit, "inference")
#' inf$bcdcor
#' inf$statistic
#' inf$parameter
#' inf$p_value
#'
#' ## Missing-data modes
#' X_miss <- cbind(
#'   a = c(1, 2, NA, 4, 5, 6),
#'   b = c(2, 3, 4, 5, NA, 7),
#'   c = c(6, 5, 4, 3, 2, 1)
#' )
#'
#' bcdcor(X_miss, na_method = "complete")
#' bcdcor(X_miss, na_method = "pairwise")
#'
#' ## Edge-list thresholding uses absolute magnitude and preserves signs
#' set.seed(3)
#' X <- cbind(x = rnorm(80), y = rnorm(80), z = rnorm(80))
#'
#' bcdcor(
#'   X,
#'   output = "edge_list",
#'   threshold = 0.001,
#'   diag = FALSE
#' )
#' }
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(B)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
bcdcor <- function(data,
                   na_method = c("error", "pairwise", "complete"),
                   p_value = FALSE,
                   n_threads = getOption("matrixCorr.threads", 1L),
                   output = c("matrix", "sparse", "edge_list"),
                   threshold = 0,
                   diag = TRUE,
                   ...) {
  if (...length() == 0L && missing(na_method) && isFALSE(p_value) &&
      missing(output) && missing(threshold) && missing(diag)) {
    return(.mc_dcor_dense(data, n_threads, bias_corrected = TRUE))
  }
  output_cfg <- .mc_prepare_corr_output(output, threshold, diag)
  na_cfg <- .mc_resolve_corr_na(
    na_method = na_method,
    dots = list(...),
    na_method_missing = missing(na_method),
    allowed = c("error", "pairwise", "complete")
  )
  if (!isFALSE(p_value)) {
    check_bool(p_value, arg = "p_value")
  } else if (!is.logical(p_value) || length(p_value) != 1L || is.na(p_value)) {
    check_bool(p_value, arg = "p_value")
  }
  input <- .mc_prepare_corr_input(data, na_cfg = na_cfg, min_n = 4L)
  input$data <- .mc_dcor_centre(input$data)
  diagnostics <- NULL
  inference_attr <- NULL

  .mc_with_omp_threads(
    n_threads,
    {
      if (isTRUE(p_value) || identical(na_cfg$na_method, "pairwise")) {
        pairwise <- bcdcor_matrix_pairwise_cpp(
          input$data,
          return_inference = p_value
        )
        bc_matrix <- pairwise$est
        diagnostics <- list(
          n_complete = .mc_set_matrix_dimnames(unclass(pairwise$n_complete), input$colnames)
        )

        if (isTRUE(p_value)) {
          inference_attr <- list(
            method = "bcdcor_t_test",
            bcdcor = .mc_set_matrix_dimnames(unclass(pairwise$estimate), input$colnames),
            statistic = .mc_set_matrix_dimnames(unclass(pairwise$statistic), input$colnames),
            parameter = .mc_set_matrix_dimnames(unclass(pairwise$parameter), input$colnames),
            p_value = .mc_set_matrix_dimnames(unclass(pairwise$p_value), input$colnames),
            alternative = "greater"
          )
        }
      } else {
        bc_matrix <- bcdcor_matrix_cpp(input$data)
      }

      .mc_finalize_corr_result(
        mat = bc_matrix,
        class_name = "bcdcor",
        method = "bias_corrected_distance_correlation",
        description = .mc_bcdcor_description(),
        output_cfg = output_cfg,
        diagnostics = .mc_merge_diagnostics(diagnostics, input$diagnostics),
        dimnames = input$dimnames,
        symmetric = TRUE,
        extra_attrs = if (!is.null(inference_attr)) list(inference = inference_attr)
      )
    }
  )
}

.mc_dcor_pairwise_summary <- function(object,
                                      digits = 4,
                                      p_digits = 4) {
  check_inherits(object, c("dcor", "bcdcor"))

  inf <- .mc_inference_attr(object)
  has_p <- is.list(inf) && is.matrix(inf$p_value)
  estimator_class <- .mc_corr_estimator_class(object)
  extra_columns <- list()
  if (is.list(inf) && is.matrix(inf$bcdcor) && !inherits(object, "bcdcor")) {
    extra_columns$bcdcor <- list(matrix = inf$bcdcor, digits = digits)
  }
  if (has_p) {
    extra_columns$statistic <- list(matrix = inf$statistic, digits = digits)
    extra_columns$df <- list(matrix = inf$parameter, digits = digits)
    extra_columns$p_value <- list(matrix = inf$p_value, digits = p_digits)
  }
  .mc_pairwise_matrix_summary(
    object,
    class_name = paste0("summary.", estimator_class),
    digits = digits,
    p_digits = p_digits,
    include_ci = FALSE,
    include_p = has_p,
    extra_columns = extra_columns,
    extra_attrs = list(
      inference_method = if (isTRUE(has_p)) inf$method %||% NA_character_ else NA_character_,
      squared = attr(object, "squared", exact = TRUE) %||% FALSE
    )
  )
}

#' @rdname dcor
#' @method print dcor
#' @title Print Method for \code{dcor} Objects
#'
#' @param x An object of class \code{dcor}.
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
print.dcor <- function(x, digits = 4, n = NULL, topn = NULL,
                       max_vars = NULL, width = NULL,
                       show_ci = NULL, ...) {
  .mc_print_corr_matrix(
    x,
    header = if (isTRUE(attr(x, "squared", exact = TRUE))) {
      "Squared distance correlation (dCor^2) matrix"
    } else {
      "Distance correlation (dCor) matrix"
    },
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
}

#' @rdname dcor
#' @method plot dcor
#' @title Plot Method for \code{dcor} Objects
#'
#' @param x An object of class \code{dcor}.
#' @param title Plot title. Default is \code{"Distance correlation heatmap"}.
#' @param low_color Colour for zero correlation. Default is \code{"white"}.
#' @param high_color Colour for strong correlation. Default is \code{"steelblue1"}.
#' @param value_text_size Font size for displaying values. Default is \code{4}.
#' @param show_value Logical; if \code{TRUE} (default), overlay numeric values
#'   on the heatmap tiles.
#' @param ... Additional arguments passed to \code{ggplot2::theme()} or other
#' \code{ggplot2} layers.
#'
#' @return A \code{ggplot} object representing the heatmap.
#' @import ggplot2
#' @export
plot.dcor <-
  function(x, title = NULL,
           low_color = "white", high_color = "steelblue1",
           value_text_size = 4, show_value = TRUE, ...) {

    check_inherits(x, "dcor")
    check_bool(show_value, arg = "show_value")
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      .mc_abort("Package {.pkg ggplot2} is required for plotting.")
    }

    mat <- as.matrix(x)
    df <- as.data.frame(as.table(mat))
    colnames(df) <- c("Var1", "Var2", "value")

    df$Var1 <- factor(df$Var1, levels = rev(unique(df$Var1)))
    fill_label <- if (isTRUE(attr(x, "squared", exact = TRUE))) "dCor^2" else "dCor"
    title <- title %||% if (isTRUE(attr(x, "squared", exact = TRUE))) {
      "Squared distance correlation heatmap"
    } else {
      "Distance correlation heatmap"
    }

    p <- ggplot2::ggplot(df, ggplot2::aes(Var2, Var1, fill = .data$value)) +
      ggplot2::geom_tile(color = "white") +
      ggplot2::scale_fill_gradient(
        low = low_color, high = high_color,
        limits = c(0, 1), name = fill_label
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid = ggplot2::element_blank(),
        ...
      ) +
      ggplot2::coord_fixed() +
      ggplot2::labs(title = title, x = NULL, y = NULL)

    if (isTRUE(show_value) && !is.null(value_text_size) && is.finite(value_text_size)) {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(label = sprintf("%.2f", .data$value)),
        size = value_text_size,
        color = "black"
      )
    }

    p
  }

#' @rdname dcor
#' @method summary dcor
#' @param object An object of class \code{dcor}.
#' @export
summary.dcor <- function(object, n = NULL, topn = NULL,
                         max_vars = NULL, width = NULL,
                         show_ci = NULL, ...) {
  check_inherits(object, "dcor")
  inf <- .mc_inference_attr(object)
  if (!is.list(inf) || !is.matrix(inf$p_value)) {
    return(.mc_summary_corr_matrix(object, topn = topn))
  }
  .mc_dcor_pairwise_summary(object)
}

#' @rdname dcor
#' @method print summary.dcor
#' @param x An object of class \code{summary.dcor}.
#' @export
print.summary.dcor <- function(x, digits = NULL, n = NULL,
                               topn = NULL, max_vars = NULL,
                               width = NULL, show_ci = NULL, ...) {
  .mc_print_pairwise_summary_digest(
    x,
    title = if (isTRUE(attr(x, "squared", exact = TRUE))) {
      "Squared distance correlation summary"
    } else {
      "Distance correlation summary"
    },
    digits = .mc_coalesce(digits, 4),
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    extra_items = c(inference = attr(x, "inference_method", exact = TRUE)),
    ...
  )
  invisible(x)
}

#' @rdname bcdcor
#' @method print bcdcor
#' @export
print.bcdcor <- function(x, digits = 4, n = NULL, topn = NULL,
                         max_vars = NULL, width = NULL,
                         show_ci = NULL, ...) {
  .mc_print_corr_matrix(
    x,
    header = "Bias-corrected squared distance correlation matrix",
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
}

#' @rdname bcdcor
#' @method plot bcdcor
#' @export
plot.bcdcor <-
  function(x, title = "Bias-corrected squared distance correlation heatmap",
           low_color = "firebrick3", mid_color = "white", high_color = "steelblue1",
           value_text_size = 4, show_value = TRUE, ...) {

    check_inherits(x, "bcdcor")
    check_bool(show_value, arg = "show_value")
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      .mc_abort("Package {.pkg ggplot2} is required for plotting.")
    }

    mat <- as.matrix(x)
    df <- as.data.frame(as.table(mat))
    colnames(df) <- c("Var1", "Var2", "value")

    df$Var1 <- factor(df$Var1, levels = rev(unique(df$Var1)))

    p <- ggplot2::ggplot(df, ggplot2::aes(Var2, Var1, fill = .data$value)) +
      ggplot2::geom_tile(color = "white") +
      ggplot2::scale_fill_gradient2(
        low = low_color, mid = mid_color, high = high_color,
        midpoint = 0, name = "bc-dCor^2"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid = ggplot2::element_blank(),
        ...
      ) +
      ggplot2::coord_fixed() +
      ggplot2::labs(title = title, x = NULL, y = NULL)

    if (isTRUE(show_value) && !is.null(value_text_size) && is.finite(value_text_size)) {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(label = sprintf("%.2f", .data$value)),
        size = value_text_size,
        color = "black"
      )
    }

    p
  }

#' @rdname bcdcor
#' @method summary bcdcor
#' @export
summary.bcdcor <- function(object, n = NULL, topn = NULL,
                           max_vars = NULL, width = NULL,
                           show_ci = NULL, ...) {
  check_inherits(object, "bcdcor")
  inf <- .mc_inference_attr(object)
  if (!is.list(inf) || !is.matrix(inf$p_value)) {
    return(.mc_summary_corr_matrix(object, topn = topn))
  }
  .mc_dcor_pairwise_summary(object)
}

#' @rdname bcdcor
#' @method print summary.bcdcor
#' @export
print.summary.bcdcor <- function(x, digits = NULL, n = NULL,
                                 topn = NULL, max_vars = NULL,
                                 width = NULL, show_ci = NULL, ...) {
  .mc_print_pairwise_summary_digest(
    x,
    title = "Bias-corrected squared distance correlation summary",
    digits = .mc_coalesce(digits, 4),
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    extra_items = c(inference = attr(x, "inference_method", exact = TRUE)),
    ...
  )
  invisible(x)
}
