#' @title Pairwise Lin's concordance correlation coefficient
#'
#' @description
#' Computes all pairwise Lin's Concordance Correlation Coefficients (CCC)
#' from the numeric columns of a matrix or data frame. CCC measures both
#' precision (Pearson correlation) and accuracy (closeness to the 45-degree line).
#' This function is backed by a high-performance 'C++' implementation.
#'
#' Lin's CCC quantifies the concordance between a new test/measurement
#' and a gold-standard for the same variable. Like a correlation, CCC
#' ranges from -1 to 1 with perfect agreement at 1, and it cannot exceed the
#' absolute value of the Pearson correlation between variables. It can be
#' legitimately computed even with small samples (e.g., 10 observations),
#' and results are often similar to intraclass correlation coefficients.
#' CCC provides a single summary of agreement, but it may not capture
#' systematic bias; a Bland-Altman plot (differences vs. means) is recommended
#' to visualize bias, proportional trends, and heteroscedasticity (see
#' \code{\link{ba}}).
#'
#' @details
#' Lin's CCC is defined as
#' \deqn{
#' \rho_c \;=\; \frac{2\,\mathrm{cov}(X, Y)}
#'                  {\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2},
#' }
#' where \eqn{\mu_X,\mu_Y} are the means, \eqn{\sigma_X^2,\sigma_Y^2} the
#' variances, and \eqn{\mathrm{cov}(X,Y)} the covariance. Equivalently,
#' \deqn{
#' \rho_c \;=\; r \times C_b, \qquad
#' r \;=\; \frac{\mathrm{cov}(X,Y)}{\sigma_X \sigma_Y}, \quad
#' C_b \;=\; \frac{2 \sigma_X \sigma_Y}
#'                {\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2}.
#' }
#' Because \eqn{0 < C_b \le 1} whenever \eqn{\sigma_X, \sigma_Y > 0},
#' \eqn{|\rho_c| \le |r| \le 1}, \eqn{\rho_c = r} iff
#' \eqn{\mu_X=\mu_Y} and \eqn{\sigma_X=\sigma_Y}, and \eqn{\rho_c=1} iff, in
#' addition, \eqn{r=1}. CCC is symmetric in \eqn{(X,Y)} and penalises both
#' location and scale differences; unlike Pearson's \eqn{r}, it is not invariant
#' to affine transformations that change means or variances.
#'
#' When \code{ci = TRUE}, large-sample confidence intervals for
#' \eqn{\rho_c} are returned for each pair. \code{ci_method = "delta"} uses Lin's
#' delta-method standard error and then forms limits on a Fisher-z transformed
#' CCC scale before mapping back to \eqn{[-1, 1]}. This standard error assumes
#' bivariate normal data. With heavy tailed or skewed dependent data the
#' intervals are too narrow, and a larger sample does not correct them.
#'
#' With \code{ci_method = "jackknife"}, the standard error comes from the data.
#' Let \eqn{z_{(k)}} be the Fisher-z transformed CCC without observation
#' \eqn{k}, and \eqn{\bar z} the mean of these \eqn{n} values. Then
#' \deqn{
#' \operatorname{SE}_J(z) = \sqrt{\frac{n - 1}{n}
#'   \sum_{k=1}^{n} \bigl(z_{(k)} - \bar z\bigr)^2},
#' }
#' and the limits are \eqn{\tanh\{z \pm t_{n-1,\,1-\alpha/2}
#' \operatorname{SE}_J(z)\}}. The estimate does not change. The interval needs
#' finite fourth moments and more than three observations, and it can still be
#' too narrow in small samples from strongly skewed distributions. Limits are
#' \code{NA} when the CCC equals one in absolute value, or does so after one
#' observation is removed. A delta method interval for a CCC of one in
#' absolute value has both limits equal to the estimate.
#'
#' Both intervals use only the two columns of their pair. With thresholded
#' output and complete data, listwise deletion included, the limits are
#' therefore computed for the retained pairs alone. A sparse result keeps
#' \code{lwr.ci} and \code{upr.ci} in \code{attr(x, "ci")} as sparse matrices
#' with its own pattern, and an edge list gains columns \code{lwr} and
#' \code{upr}; they equal the limits of matrix output. With
#' \code{na_method = "pairwise"}, the matrix result is computed and the limits
#' of the retained pairs are kept.
#'
#' A constant variable has \eqn{\rho_c = 0} with any other variable, because
#' the covariance is zero. The coefficient is undefined, and missing in the
#' result, only when both variables are constant and equal.
#'
#' Missing-data handling follows the same contract as \code{\link{pearson_corr}}
#' and \code{\link{spearman_rho}}. With \code{na_method = "error"} (default),
#' missing and non-finite values are rejected. With \code{"complete"}, rows
#' incomplete in any retained numeric column are removed once before all pairwise
#' CCC estimates are computed. With \code{"pairwise"}, each method pair is
#' computed on its own complete finite overlap, and \code{n_complete}
#' diagnostics may vary by pair. Thresholded output with a positive threshold
#' and complete data shares one sample, so
#' \code{attr(x, "diagnostics")$n_complete} is then the single count. Pairwise CIs require at least three complete
#' observations for that pair.
#'
#' Negative CCC estimates are fully supported. Matrix output preserves the
#' signed estimate, while thresholded \code{"sparse"} and \code{"edge_list"}
#' outputs retain entries according to \code{abs(CCC) >= threshold}.
#'
#' Probability of agreement, available through \code{\link{prob_agree}},
#' answers a
#' different question from CCC. CCC is a coefficient-based summary of
#' concordance between paired measurements. `prob_agree()` follows Stevens and
#' Anderson-Cook (2017) and estimates the probability that two estimated
#' quantities or curves differ by no more than a user-specified practical
#' tolerance.
#'
#' @param data A numeric matrix or data frame with at least two numeric columns.
#' Non-numeric columns will be ignored.
#' @param ci Logical; if TRUE, return lower and upper confidence bounds
#' @param conf_level Confidence level for CI, default = 0.95
#' @param na_method Character scalar controlling missing-data handling.
#'   \code{"error"} rejects missing, \code{NaN}, and infinite values.
#'   \code{"complete"} removes rows incomplete in any retained numeric column
#'   before computing all CCC estimates. \code{"pairwise"} recomputes each
#'   method pair on its own complete finite overlap.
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
#' @param verbose Logical; if TRUE, prints how many threads are used
#' @param ci_method Character; interval used when \code{ci = TRUE}. \code{"delta"}
#'   (default) uses the standard error of Lin, which assumes bivariate normal
#'   data. \code{"jackknife"} suits data with heavy tails or skewness. See
#'   Details.
#'
#' @return A symmetric numeric matrix with class \code{"ccc"} and attributes:
#' \itemize{
#'   \item \code{method}: The method used ("Lin's concordance")
#'   \item \code{description}: Description string
#' }
#'  If \code{ci = FALSE}, returns matrix of class \code{"ccc"}.
#'         If \code{ci = TRUE}, returns a list with elements: \code{est},
#'         \code{lwr.ci}, \code{upr.ci}.
#'
#' @seealso \code{\link{print.mc_ccc}}, \code{\link{plot.ccc}},
#' \code{\link{ba}}, \code{\link{prob_agree}}, and \code{\link{cia}}.
#' See \code{\link{robust_ccc}} for MCD based robust concordance using joint
#' reweighted location and scatter estimates.
#' \code{ccc()} answers the question "How well do two paired measurements
#' agree overall, accounting for both correlation and mean/scale bias?".
#' In contrast, \code{cia()} answers "Are two or more methods
#' interchangeable at the individual level relative to within-method
#' replicate disagreement?".
#'
#' @seealso For repeated measurements look at \code{\link{ccc_rm_reml}},
#' \code{\link{ccc_rm_ustat}} or \code{\link{ba_rm}}
#'
#' @examples
#' # Bland and Altman (1986): two peak-flow readings per meter per person (L/min).
#' path <- system.file("extdata", "peak-flow.csv", package = "matrixCorr")
#' flow <- utils::read.csv(path)
#' # Compare meters on the first reading for each of the 17 people.
#' first <- subset(flow, reading == 1)
#' meters <- unclass(stats::xtabs(flow ~ subject + meter, data = first))
#' fit <- ccc(meters, ci = TRUE)
#' print(fit)
#' summary(fit)
#' estimate(fit)
#' tidy(fit)
#' ci(fit)
#' confint(fit)
#' plot(fit)
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fit)
#' }
#'
#' @importFrom stats var cov cor
#' @importFrom graphics plot
#' @importFrom ggplot2 ggplot aes geom_tile geom_text scale_fill_gradient2
#' @importFrom ggplot2 theme_minimal element_text coord_fixed labs theme
#' @author Thiago de Paula Oliveira
#' @references
#' Lin LI-K (1989). A concordance correlation coefficient to evaluate
#' reproducibility. \emph{Biometrics}, 45(1), 255-268.
#' \doi{10.2307/2532051}
#' @references
#' Corrections (2000). \emph{Biometrics}, 56(1), 324-325.
#' \doi{10.1111/j.0006-341X.2000.00324.x}
#' @references
#' Bland JM, Altman DG (1986). Statistical methods for assessing agreement
#' between two methods of clinical measurement. \emph{The Lancet}, 327(8476),
#' 307-310.
#' \doi{10.1016/S0140-6736(86)90837-8}
#' @export
ccc <- function(data, ci = FALSE, conf_level = 0.95,
                na_method = c("error", "complete", "pairwise"),
                n_threads = getOption("matrixCorr.threads", 1L),
                output = c("matrix", "sparse", "edge_list"),
                threshold = 0,
                diag = TRUE,
                verbose = FALSE,
                ci_method = c("delta", "jackknife")) {
  ci_method <- match_arg(ci_method, c("delta", "jackknife"), arg_name = "ci_method")
  ci_label <- if (identical(ci_method, "jackknife")) "jackknife_fisher_z" else "lin_delta_fisher_z"
  output_cfg <- .mc_validate_thresholded_output_request(
    output = output,
    threshold = threshold,
    diag = diag
  )
  check_bool(ci, arg = "ci")
  if (isTRUE(ci)) {
    check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  }
  check_bool(verbose, arg = "verbose")
  na_method <- match_arg(na_method, c("error", "complete", "pairwise"), arg_name = "na_method")

  numeric_data <- validate_corr_input(data, check_na = identical(na_method, "error"))
  diagnostics_extra <- NULL
  if (identical(na_method, "complete")) {
    cc <- .mc_complete_case_matrix(
      numeric_data,
      min_n = 2L,
      arg = "data"
    )
    numeric_data <- cc$data
    diagnostics_extra <- cc$diagnostics
  }
  mat <- .mc_ccc_scale_input(numeric_data)
  colnames_data <- colnames(numeric_data)
  dn <- .mc_square_dimnames(colnames_data)
  if (!is.null(diagnostics_extra)) {
    diagnostics_extra$n_complete_common <- diagnostics_extra$n_complete
    diagnostics_extra$n_complete <- NULL
  }
  # Every pair shares the same rows here. The thresholded route keeps this
  # count as a scalar; the other routes expand it to a matrix below.
  diag_payload <- .mc_merge_diagnostics(list(
    n_complete = as.integer(nrow(mat))
  ), diagnostics_extra)

  prev_threads <- .mc_prepare_omp_threads(
    n_threads
  )
  if (!is.null(prev_threads)) {
    on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
  }

  inform_if_verbose(
    "Using {openmp_threads()} OpenMP thread{?s}.",
    .verbose = verbose
  )

  # Two rows define the estimate but leave no degrees of freedom for limits.
  short <- isTRUE(ci) && !identical(na_method, "pairwise") && nrow(mat) < 3L
  if (short) .mc_ccc_warn_no_limits()
  # Thresholded output stores limits for the retained pairs only. With
  # complete data, listwise deletion included, they are computed for those
  # pairs alone.
  stored_ci <- isTRUE(ci) && !identical(output_cfg$output, "matrix")
  if ((!isTRUE(ci) || stored_ci) && .mc_supports_direct_threshold_path(
    method = "ccc",
    na_method = if (identical(na_method, "complete")) "error" else na_method,
    ci = FALSE,
    output = output_cfg$output,
    threshold = output_cfg$threshold,
    pairwise = FALSE,
    has_ci = FALSE
  )) {
    trip <- ccc_threshold_triplets_cpp(
      mat,
      threshold = output_cfg$threshold,
      diag = output_cfg$diag,
      n_threads = as.integer(n_threads)
    )
    out <- .mc_finalize_triplets_output(
      triplets = trip,
      output = output_cfg$output,
      estimator_class = "ccc",
      method = "Lin's concordance",
      description = "Pairwise Lin's concordance correlation matrix",
      threshold = output_cfg$threshold,
      diag = output_cfg$diag,
      source_dim = as.integer(c(ncol(mat), ncol(mat))),
      source_dimnames = dn,
      diagnostics = diag_payload,
      symmetric = TRUE
    )
    if (stored_ci) {
      out <- .mc_attach_pair_ci(
        out, mat, .mc_ccc_pair_limits(ci_method, conf_level, n_threads),
        meta = list(conf.level = conf_level, ci.method = ci_label), diag_limit = 1
      )
      attr(out, "ci.method") <- ci_label
    }
    return(out)
  }
  diag_payload$n_complete <- matrix(
    as.integer(nrow(mat)),
    nrow = ncol(mat),
    ncol = ncol(mat),
    dimnames = dn
  )

  if (identical(na_method, "pairwise")) {
    ccc_lin <- .mc_ccc_pairwise(
      mat = mat,
      colnames_data = colnames_data,
      conf_level = conf_level,
      ci = ci
    )
    diag_payload <- ccc_lin$diagnostics
    if (isTRUE(ci)) {
      if (identical(ci_method, "jackknife")) {
        ccc_lin <- .mc_ccc_jackknife(ccc_lin, mat, diag_payload$n_complete, conf_level)
      }
      ccc_out <- structure(
        list(est = ccc_lin$est, lwr.ci = ccc_lin$lwr.ci, upr.ci = ccc_lin$upr.ci),
        class = c("mc_ccc", "ccc", "ccc_ci"),
        method = "Lin's concordance",
        description = "Pairwise Lin's concordance with confidence intervals",
        package = "matrixCorr",
        conf.level = conf_level,
        ci.method = ci_label,
        diagnostics = diag_payload
      )
      ccc_out <- .mc_mark_psd_not_applicable(ccc_out, .mc_ccc_psd_reason)
      if (identical(output_cfg$output, "matrix")) {
        return(ccc_out)
      }
      dense_obj <- .mc_structure_corr_matrix(
        ccc_lin$est,
        class_name = "ccc",
        method = "Lin's concordance",
        description = "Pairwise Lin's concordance with confidence intervals",
        diagnostics = diag_payload,
        dimnames = dn,
        symmetric = TRUE,
        classes = c("ccc", "matrix"),
        extra_attrs = list(
          ci = list(
            est = ccc_lin$est,
            lwr.ci = ccc_lin$lwr.ci,
            upr.ci = ccc_lin$upr.ci,
            conf.level = conf_level,
            ci.method = ci_label
          ),
          conf.level = conf_level,
          ci.method = ci_label
        )
      )
      return(.mc_compact_ci(.mc_finalize_corr_output_fast(
        dense_obj,
        output = output_cfg$output,
        threshold = output_cfg$threshold,
        diag = output_cfg$diag
      )))
    }
    dense_obj <- .mc_new_corr_matrix(
      mat = ccc_lin$est,
      estimator_class = "ccc",
      method = "Lin's concordance",
      description = "Pairwise Lin's concordance correlation matrix",
      diagnostics = diag_payload,
      symmetric = TRUE
    )
    return(.mc_finalize_corr_output_fast(
      dense_obj,
      output = output_cfg$output,
      threshold = output_cfg$threshold,
      diag = output_cfg$diag
    ))
  }

  if (ci) {
    if (short) {
      missing <- matrix(NA_real_, ncol(mat), ncol(mat))
      ccc_lin <- list(est = ccc_cpp(mat), lwr.ci = missing, upr.ci = missing)
    } else {
      ccc_lin <- ccc_with_ci_cpp(mat, conf_level)
    }
    if (!short && identical(ci_method, "jackknife")) {
      ccc_lin <- .mc_ccc_jackknife(ccc_lin, mat, nrow(mat), conf_level)
    }
    diag(ccc_lin$est)    <- 1
    diag(ccc_lin$lwr.ci) <- 1
    diag(ccc_lin$upr.ci) <- 1
    ccc_lin$est <- .mc_set_matrix_dimnames(ccc_lin$est, colnames_data)
    ccc_lin$lwr.ci <- .mc_set_matrix_dimnames(ccc_lin$lwr.ci, colnames_data)
    ccc_lin$upr.ci <- .mc_set_matrix_dimnames(ccc_lin$upr.ci, colnames_data)

    ccc_lin <- structure(
      ccc_lin,
      class = c("mc_ccc", "ccc", "ccc_ci"),
      method = "Lin's concordance",
      description = "Pairwise Lin's concordance with confidence intervals",
      package = "matrixCorr",
      conf.level = conf_level,
      ci.method = ci_label,
      diagnostics = diag_payload
    )
    ccc_lin <- .mc_mark_psd_not_applicable(ccc_lin, .mc_ccc_psd_reason)
    if (!identical(output_cfg$output, "matrix")) {
      ci_attr <- list(
        est = .mc_set_matrix_dimnames(unclass(ccc_lin$est), colnames_data),
        lwr.ci = .mc_set_matrix_dimnames(unclass(ccc_lin$lwr.ci), colnames_data),
        upr.ci = .mc_set_matrix_dimnames(unclass(ccc_lin$upr.ci), colnames_data),
        conf.level = conf_level,
        ci.method = ci_label
      )
      dense_obj <- .mc_structure_corr_matrix(
        ccc_lin$est,
        class_name = "ccc",
        method = "Lin's concordance",
        description = "Pairwise Lin's concordance with confidence intervals",
        diagnostics = diag_payload,
        dimnames = dn,
        symmetric = TRUE,
        classes = c("ccc", "matrix"),
        extra_attrs = list(ci = ci_attr, conf.level = conf_level, ci.method = ci_label)
      )
      return(.mc_compact_ci(.mc_finalize_corr_output_fast(
        dense_obj,
        output = output_cfg$output,
        threshold = output_cfg$threshold,
        diag = output_cfg$diag
      )))
    }
  } else {
    ccc_lin <- .mc_ccc_point_result(mat, colnames_data, diag_payload)
    if (!identical(output_cfg$output, "matrix")) {
      ccc_lin <- .mc_finalize_corr_output_fast(
        ccc_lin,
        output = output_cfg$output,
        threshold = output_cfg$threshold,
        diag = output_cfg$diag
      )
    }
  }

  ccc_lin
}

.mc_ccc_warn_no_limits <- function() {
  cli::cli_warn(
    c(
      "Confidence limits of the CCC need at least three complete observations.",
      "i" = "The estimates from two observations are returned with missing limits."
    ),
    class = "matrixCorr_warning"
  )
}

.mc_ccc_scale_input <- function(numeric_data) {
  # A common scale preserves the mean difference and both variance terms.
  # min() and max() scan the data without the copies that range() makes.
  limits <- suppressWarnings(c(
    min(numeric_data, 0, na.rm = TRUE),
    max(numeric_data, 0, na.rm = TRUE)
  ))
  if (any(!is.finite(limits))) {
    limits <- range(numeric_data, 0, finite = TRUE)
  }
  magnitude <- max(abs(limits))
  mat <- numeric_data
  if (is.finite(magnitude) && magnitude > 0 &&
      (magnitude < 1e-70 || magnitude > 1e70)) {
    column_max <- vapply(seq_len(ncol(mat)), function(j) {
      max(abs(range(mat[, j], 0, finite = TRUE)))
    }, numeric(1))
    # Leave mixed scales alone if a common divisor would erase smaller pairs.
    if (all(column_max == 0 | column_max / magnitude >= 1e-60)) {
      mat <- mat / magnitude
    }
  }
  mat
}

# Limits for retained pairs of complete data, as the dense route computes
# them: Lin's delta method interval from the pair's two columns, or jackknife
# limits from the pair's leave one out values.
.mc_ccc_pair_limits <- function(ci_method, conf_level, n_threads) {
  function(data, i, j, r) {
    if (nrow(data) < 3L) {
      missing <- rep(NA_real_, length(r))
      return(list(lwr = missing, upr = missing))
    }
    if (identical(ci_method, "jackknife")) {
      se <- pair_list_ci_cpp(data, i - 1L, j - 1L, concordance = TRUE, type = 0L,
                             n_boot = 0L, conf_level = conf_level, seed = 0L,
                             n_threads = as.integer(n_threads))$se
      return(.mc_jackknife_limits(r, se, rep(nrow(data), length(r)), conf_level))
    }
    lwr <- upr <- numeric(length(i))
    for (t in seq_along(i)) {
      fit <- ccc_with_ci_cpp(data[, c(i[t], j[t]), drop = FALSE], conf_level)
      lwr[t] <- fit$lwr.ci[1L, 2L]
      upr[t] <- fit$upr.ci[1L, 2L]
    }
    list(lwr = lwr, upr = upr)
  }
}

# Replaces the off-diagonal limits and leaves the estimates unchanged.
.mc_ccc_jackknife <- function(fit, mat, n_complete, conf_level) {
  limits <- .mc_jackknife_limits(
    fit$est, pair_jackknife_se_cpp(mat, concordance = TRUE), n_complete, conf_level
  )
  off <- row(fit$est) != col(fit$est) & n_complete > 2L
  fit$lwr.ci[off] <- limits$lwr[off]
  fit$upr.ci[off] <- limits$upr[off]
  fit
}

.mc_ccc_point_result <- function(mat, colnames_data, diagnostics) {
  .mc_new_corr_matrix(
    mat = .mc_set_matrix_dimnames(ccc_cpp(mat), colnames_data),
    estimator_class = "ccc",
    method = "Lin's concordance",
    description = "Pairwise Lin's concordance correlation matrix",
    diagnostics = diagnostics,
    symmetric = TRUE
  )
}

.mc_ccc_pairwise <- function(mat, colnames_data = NULL, conf_level = 0.95, ci = FALSE) {
  p <- ncol(mat)
  dn <- .mc_square_dimnames(colnames_data)
  est <- matrix(NA_real_, p, p, dimnames = dn)
  lwr <- matrix(NA_real_, p, p, dimnames = dn)
  upr <- matrix(NA_real_, p, p, dimnames = dn)
  n_complete <- matrix(0L, p, p, dimnames = dn)
  diag(est) <- 1
  diag(lwr) <- 1
  diag(upr) <- 1
  short <- FALSE

  for (i in seq_len(p)) {
    xi <- mat[, i]
    ok_i <- is.finite(xi)
    n_complete[i, i] <- sum(ok_i)
    if (sum(ok_i) < 2L || all(xi[ok_i] == xi[which(ok_i)[1L]])) {
      est[i, i] <- NA_real_
      lwr[i, i] <- NA_real_
      upr[i, i] <- NA_real_
    }
  }

  if (p >= 2L) {
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        keep <- is.finite(mat[, i]) & is.finite(mat[, j])
        n_ij <- sum(keep)
        n_complete[i, j] <- n_complete[j, i] <- as.integer(n_ij)
        if (n_ij < 2L) {
          next
        }
        pair_mat <- mat[keep, c(i, j), drop = FALSE]
        short <- short || (isTRUE(ci) && n_ij == 2L)
        if (isTRUE(ci) && n_ij > 2L) {
          pair_ci <- ccc_with_ci_cpp(pair_mat, conf_level)
          est[i, j] <- est[j, i] <- pair_ci$est[1L, 2L]
          lwr[i, j] <- lwr[j, i] <- pair_ci$lwr.ci[1L, 2L]
          upr[i, j] <- upr[j, i] <- pair_ci$upr.ci[1L, 2L]
        } else {
          pair_est <- ccc_cpp(pair_mat)
          est[i, j] <- est[j, i] <- pair_est[1L, 2L]
        }
      }
    }
  }

  if (short) .mc_ccc_warn_no_limits()

  list(
    est = est,
    lwr.ci = lwr,
    upr.ci = upr,
    diagnostics = list(
      n_complete = n_complete,
      na_method = "pairwise"
    )
  )
}


#' @rdname ccc
#' @method print mc_ccc
#' @param digits Integer; decimals for CCC estimates (default 4).
#' @param ci_digits Integer; decimals for CI bounds (default 4).
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param ... Passed to \code{\link[base]{print.data.frame}}.
#' @export
print.mc_ccc <- function(x,
                      digits = 4,
                      ci_digits = 4,
                      n = NULL,
                      topn = NULL,
                      max_vars = NULL,
                      width = NULL,
                      show_ci = NULL,
                      ...) {
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("print_show_ci", "yes")
  )

  # -- identify object type ----------------------------------------------------
  is_ci_obj <- inherits(x, "ccc_ci") ||
    (is.list(x) && all(c("est", "lwr.ci", "upr.ci") %in% names(x)))

  if (is_ci_obj) {
    est <- as.matrix(x$est)
    lwr <- as.matrix(x$lwr.ci)
    upr <- as.matrix(x$upr.ci)
  } else if (is.matrix(x)) {
    est <- as.matrix(x)
    lwr <- matrix(NA_real_, nrow(est), ncol(est), dimnames = dimnames(est))
    upr <- lwr
  } else {
    abort_bad_arg("x",
      message = "must be a matrix or a list with elements `est`, `lwr.ci`, and `upr.ci`."
    )
  }

  rn <- rownames(est); cn <- colnames(est)
  if (is.null(rn)) rn <- paste0("m", seq_len(nrow(est)))
  if (is.null(cn)) cn <- rn

  .mc_print_corr_matrix(
    x,
    header = "Lin's concordance correlation matrix",
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    mat = est,
    ...
  )
  invisible(x)
}

#' @rdname ccc
#' @method summary mc_ccc
#' @param object A \code{"ccc"} or \code{"ccc_ci"} object to summarize.
#' @param digits Integer; decimals for CCC estimates (default 4).
#' @param ci_digits Integer; decimals for CI bounds (default 2).
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param ... Ignored.
#' @return For \code{summary.mc_ccc}, a data frame with columns
#'   \code{item1}, \code{item2}, \code{estimate}, and (optionally)
#'   \code{lwr}, \code{upr}, plus \code{n_complete} when available.
#' @export
summary.mc_ccc <- function(object,
                        digits = 4,
                        ci_digits = 2,
                        n = NULL,
                        topn = NULL,
                        max_vars = NULL,
                        width = NULL,
                        show_ci = NULL,
                        ...) {
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )

  # detect CI container
  is_ci_obj <- inherits(object, "ccc_ci") ||
    (is.list(object) && all(c("est", "lwr.ci", "upr.ci") %in% names(object)))

  if (is_ci_obj) {
    est <- as.matrix(object$est)
    lwr <- as.matrix(object$lwr.ci)
    upr <- as.matrix(object$upr.ci)
    conf_level <- suppressWarnings(as.numeric(attr(object, "conf.level")))
  } else if (is.matrix(object)) {
    est <- as.matrix(object)
    lwr <- matrix(NA_real_, nrow(est), ncol(est), dimnames = dimnames(est))
    upr <- lwr
    conf_level <- NA_real_
  } else {
    abort_bad_arg("object",
      message = "must be a matrix or a list with elements `est`, `lwr.ci`, and `upr.ci`."
    )
  }

  # labels (fallback if missing)
  rn <- rownames(est); cn <- colnames(est)
  if (is.null(rn)) rn <- as.character(seq_len(nrow(est)))
  if (is.null(cn)) cn <- as.character(seq_len(ncol(est)))

  # decide whether to include CI columns
  has_any_ci <- any(is.finite(lwr) | is.finite(upr))
  include_ci <- identical(show_ci, "yes") && has_any_ci
  diag_attr <- attr(object, "diagnostics", exact = TRUE)

  # 1x1 case
  if (nrow(est) == 1L && ncol(est) == 1L) {
    df <- data.frame(
      method1  = rn[1],
      method2  = cn[1],
      estimate = round(est[1, 1], digits),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    if (is.list(diag_attr) && is.matrix(diag_attr$n_complete)) {
      df$n_complete <- as.integer(diag_attr$n_complete[1, 1])
    }
    if (include_ci) {
      df$lwr <- if (is.na(lwr[1,1])) NA_real_ else round(lwr[1,1], ci_digits)
      df$upr <- if (is.na(upr[1,1])) NA_real_ else round(upr[1,1], ci_digits)
    }
  } else {
    # long table over i<j
    rows <- vector("list", nrow(est) * (ncol(est) - 1L) / 2L); k <- 0L
    for (i in seq_len(nrow(est) - 1L)) {
      for (j in (i + 1L):ncol(est)) {
        k <- k + 1L
        rec <- list(
          method1  = rn[i],
          method2  = cn[j],
          estimate = round(est[i, j], digits)
        )
        if (is.list(diag_attr) && is.matrix(diag_attr$n_complete)) {
          rec$n_complete <- as.integer(diag_attr$n_complete[i, j])
        }
        if (include_ci) {
          rec$lwr <- if (is.na(lwr[i, j])) NA_real_ else round(lwr[i, j], ci_digits)
          rec$upr <- if (is.na(upr[i, j])) NA_real_ else round(upr[i, j], ci_digits)
        }
        rows[[k]] <- rec
      }
    }
    df <- do.call(rbind.data.frame, rows)
    rownames(df) <- NULL
    # ensure proper column types
    num_cols <- c("estimate", if (include_ci) c("lwr","upr"))
    for (nm in num_cols) df[[nm]] <- as.numeric(df[[nm]])
  }

  # carry attrs for printing
  df <- .mc_finalize_summary_df(df, class_name = "summary.ccc")
  df <- .mc_copy_psd_attrs(df, object)
  attr(df, "overview") <- .mc_summary_corr_matrix(est, topn = topn)
  attr(df, "conf.level") <- if (is.finite(conf_level)) conf_level else NA_real_
  used_ci <- attr(object, "ci.method", exact = TRUE)
  if (is.character(used_ci) && length(used_ci) == 1L) {
    attr(df, "ci_method") <- used_ci
  }
  attr(df, "has_ci")     <- isTRUE(include_ci)
  attr(df, "digits")     <- digits
  attr(df, "ci_digits")  <- ci_digits
  df
}

#' @rdname ccc
#' @method print summary.ccc
#' @param ... Passed to \code{\link[base]{print.data.frame}}.
#' @export
print.summary.ccc <- function(x, digits = NULL, n = NULL,
                              topn = NULL, max_vars = NULL,
                              width = NULL, show_ci = NULL, ...) {
  .mc_print_pairwise_summary_digest(
    x,
    title = "Lin's concordance summary",
    digits = .mc_coalesce(digits, 4),
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ci_method = .mc_coalesce(attr(x, "ci_method", exact = TRUE), "lin_delta_fisher_z"),
    ...
  )
  invisible(x)
}


#' @rdname ccc
#' @method plot ccc
#' @param x An object of class \code{"ccc"} (either a matrix or a list with CIs).
#' @param title Title for the plot.
#' @param low_color Color for low CCC values.
#' @param high_color Color for high CCC values.
#' @param mid_color Color for mid CCC values.
#' @param value_text_size Text size for CCC values in the heatmap.
#' @param ci_text_size Text size for confidence intervals.
#' @param show_value Logical; if \code{TRUE} (default), overlay numeric values
#'   on the heatmap tiles.
#' @param ... Passed to \code{ggplot2::theme()}.
#' @export
plot.ccc <- function(x,
                     title = "Lin's Concordance Correlation Heatmap",
                     low_color = "indianred1",
                     high_color = "steelblue1",
                     mid_color = "white",
                     value_text_size = 4,
                     ci_text_size = 3,
                     show_value = TRUE,
                     ...) {

  check_inherits(x, "ccc")
  check_bool(show_value, arg = "show_value")

  # --- Build long data with proper alignment by (Var1, Var2) ---
  est_mat <- if (is.list(x) && !is.null(x$est)) x$est else unclass(x)
  df_est  <- as.data.frame(as.table(est_mat))
  names(df_est) <- c("Var1", "Var2", "CCC")

  if (is.list(x) && !is.null(x$lwr.ci) && !is.null(x$upr.ci)) {
    df_lwr <- as.data.frame(as.table(x$lwr.ci)); names(df_lwr)[3] <- "lwr"
    df_upr <- as.data.frame(as.table(x$upr.ci)); names(df_upr)[3] <- "upr"
    df <- Reduce(function(a, b) merge(a, b, by = c("Var1","Var2"), all = TRUE),
                 list(df_est, df_lwr, df_upr))

    # Blank CI on the diagonal (show 1.00 but no CI there)
    diag_idx <- df$Var1 == df$Var2
    df$lwr[diag_idx] <- NA_real_
    df$upr[diag_idx] <- NA_real_
    df$ci_label <- ifelse(is.na(df$lwr) | is.na(df$upr),
                          NA_character_,
                          sprintf("(%.2f, %.2f)", df$lwr, df$upr))
  } else {
    df <- df_est
    df$ci_label <- NA_character_
  }

  # Reverse Y axis for heatmap look, keep X in natural order
  lev_row <- unique(df_est$Var1)
  lev_col <- unique(df_est$Var2)
  df$Var1 <- factor(df$Var1, levels = rev(lev_row))
  df$Var2 <- factor(df$Var2, levels = lev_col)

  # Main estimate label
  df$label <- sprintf("%.2f", df$CCC)

  # --- Plot ---
  p <- ggplot2::ggplot(df, ggplot2::aes(x = Var2, y = Var1, fill = CCC)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient2(
      low = low_color, high = high_color, mid = mid_color,
      midpoint = 0, limits = c(-1, 1), name = "CCC"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank(),
      ...
    ) +
    ggplot2::labs(title = title, x = NULL, y = NULL)

  if (isTRUE(show_value)) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = label), size = value_text_size)
  }

  if (isTRUE(show_value) && any(!is.na(df$ci_label))) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = ci_label, y = as.numeric(Var1) - 0.25),
      size = ci_text_size, color = "gray30", na.rm = TRUE
    )
  }

  p
}



.mc_ccc_psd_reason <- "The result is an agreement matrix, not a joint correlation matrix."
