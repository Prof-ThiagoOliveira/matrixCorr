#' @title Repeated-measures correlation (rmcorr)
#'
#' @description
#' Computes repeated-measures correlation for two or more continuous responses
#' observed repeatedly within subjects. Supply a \code{data.frame} plus column
#' names, or pass the response matrix/data frame and subject vector directly.
#' The repeated observations are indexed only by \code{subject}, so no explicit
#' time variable is modelled, and the method targets a common within-subject
#' linear association after removing subject-specific means.
#'
#' @param data Optional \code{data.frame}/matrix containing the repeated-measures
#'   dataset.
#' @param response Either:
#'   \itemize{
#'     \item a character vector of at least two column names in \code{data}, or
#'     \item a numeric matrix/data frame with at least two columns.
#'   }
#'   If exactly two responses are supplied, the function returns a pairwise
#'   repeated-measures correlation object of class \code{"rmcorr"}. If three or
#'   more responses are supplied, a matrix of class \code{"rmcorr_matrix"} is
#'   returned. For \code{estimator = "ancova"} this matrix is symmetric; for
#'   \code{estimator = "weighted"} it is directed (entry \eqn{[j,k]} uses
#'   variable \eqn{j} as explanatory and variable \eqn{k} as response).
#' @param subject Subject identifier (factor/character/integer/numeric) or a
#'   single character string naming the subject column in \code{data}.
#' @param conf_level Confidence level for the intervals of the
#'   repeated-measures correlation. Default is \code{0.95}.
#' @param estimator Character scalar selecting the repeated-measures
#'   correlation estimator. \code{"ancova"} (default) is the classical
#'   subject-centred repeated-measures correlation. \code{"weighted"} is the
#'   weighted repeated-measures correlation coefficient of Kondo et al. (2025),
#'   designed for incomplete or unbalanced repeated-measurement schedules.
#' @param ci_method Confidence-interval engine. \code{"auto"} (default)
#'   resolves to \code{"fisher_z"} for \code{estimator = "ancova"} and to
#'   subject-level \code{"bootstrap"} for \code{estimator = "weighted"} when
#'   \code{n_boot > 0}; otherwise \code{"none"}. \code{"jackknife"} suits data
#'   with heavy tails and is available for \code{estimator = "ancova"}.
#'   \code{"none"} returns \code{NA} bounds.
#' @param n_boot Integer \eqn{\ge 0}. Number of subject-level bootstrap
#'   resamples when \code{ci_method = "bootstrap"}.
#' @param seed Optional positive integer seed used for bootstrap
#'   reproducibility.
#' @param na_method Character scalar controlling missing-data handling.
#'   \code{"error"} rejects missing values in the selected response columns or
#'   \code{subject}. \code{"pairwise"} uses pairwise complete cases and drops
#'   subjects with fewer than two complete pairs for the specific contrast.
#'   \code{"complete"} removes rows with missing or non-finite values in
#'   \code{subject} and all selected response variables before fitting.
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads used in
#'   matrix mode. Defaults to \code{getOption("matrixCorr.threads", 1L)}.
#' @param keep_data Logical (default \code{FALSE}). If \code{TRUE}, returned
#'   objects retain a compact copy of the numeric response matrix plus encoded
#'   subject identifiers. For pairwise fits this enables \code{plot()} to
#'   reconstruct subject-level fitted lines lazily; for matrix outputs it also
#'   allows \code{view_corr_shiny()} to rebuild pairwise scatterplots from the
#'   returned object alone.
#' @param verbose Logical; if \code{TRUE}, prints a short note about the thread
#'   count used in matrix mode.
#' @param ... Not used. An unknown argument is an error.
#'
#' @return
#' Either a \code{"rmcorr"} object (exactly two responses) or a
#' \code{"rmcorr_matrix"} object (pairwise results when \eqn{\ge}3 responses).
#'
#' \strong{If \code{"rmcorr"} (exactly two responses)}, outputs include:
#' \itemize{
#'   \item \code{estimate}; repeated-measures correlation estimate.
#'   \item \code{p_value}; two-sided p-value for the common within-subject slope.
#'   \item \code{lwr}, \code{upr}; confidence interval limits for
#'         \code{estimate}.
#'   \item \code{slope}; common within-subject slope.
#'   \item \code{df}; residual degrees of freedom \eqn{N - S - 1}.
#'   \item \code{n_obs}; number of complete observations retained after
#'         dropping subjects with fewer than two repeated pairs.
#'   \item \code{n_subjects}; number of contributing subjects.
#'   \item \code{responses}; names of the fitted response variables.
#'   \item compatibility aliases \code{r}, \code{conf_int}, and \code{based.on}
#'         are reconstructed on access without duplicate storage.
#'   \item when \code{keep_data = TRUE}, compact source data are retained so
#'         \code{plot()} can lazily reconstruct \code{data_long},
#'         \code{intercepts}, and fitted lines; these are otherwise not stored.
#' }
#'
#' \strong{If \code{"rmcorr_matrix"} (\eqn{\ge}3 responses)}, outputs are:
#' \itemize{
#'   \item a numeric matrix of pairwise repeated-measures correlations. It is
#'         symmetric for \code{estimator = "ancova"} and directed for
#'         \code{estimator = "weighted"} (entry \eqn{[j,k]} = \eqn{r_w(X_k \mid X_j)}).
#'   \item attributes \code{method}, \code{description}, and
#'         \code{package = "matrixCorr"}.
#'   \item \code{diagnostics}; a list with square matrices for \code{slope},
#'         \code{p_value}, \code{df}, \code{n_complete}, \code{n_subjects},
#'         \code{conf_low}, and \code{conf_high}, plus scalar
#'         \code{conf_level}.
#' }
#'
#' @details
#' Repeated-measures correlation estimates the common \emph{within-subject}
#' linear association between two variables measured repeatedly on the same
#' subjects. It differs from agreement methods such as Lin's CCC or
#' Bland-Altman analysis because those target concordance or interchangeability,
#' whereas repeated-measures correlation targets the strength of the
#' subject-centred association.
#'
#' For subject \eqn{i = 1,\ldots,S} and repeated observations
#' \eqn{j = 1,\ldots,n_i}, let \eqn{x_{ij}} and \eqn{y_{ij}} denote the two
#' responses. Define subject-specific means
#' \deqn{\bar x_i = \frac{1}{n_i}\sum_{j=1}^{n_i} x_{ij}, \qquad
#'       \bar y_i = \frac{1}{n_i}\sum_{j=1}^{n_i} y_{ij}.}
#' The repeated-measures correlation uses within-subject centred values
#' \deqn{x^\ast_{ij} = x_{ij} - \bar x_i, \qquad
#'       y^\ast_{ij} = y_{ij} - \bar y_i}
#' and computes
#' \deqn{r_{\mathrm{rm}} =
#'       \frac{\sum_i \sum_j x^\ast_{ij} y^\ast_{ij}}
#'            {\sqrt{\left(\sum_i \sum_j {x^\ast_{ij}}^2\right)
#'                   \left(\sum_i \sum_j {y^\ast_{ij}}^2\right)}}.}
#'
#' Equivalently, this is the correlation implied by an ANCOVA model with a
#' common slope and subject-specific intercepts:
#' \deqn{y_{ij} = \alpha_i + \beta x_{ij} + \varepsilon_{ij}.}
#' The returned slope is
#' \deqn{\hat\beta =
#'       \frac{\sum_i \sum_j x^\ast_{ij} y^\ast_{ij}}
#'            {\sum_i \sum_j {x^\ast_{ij}}^2},}
#' and the subject-specific fitted intercepts are
#' \eqn{\hat\alpha_i = \bar y_i - \hat\beta \bar x_i}. Residual degrees of
#' freedom are \eqn{N - S - 1}, where \eqn{N = \sum_i n_i} after filtering to
#' complete observations and retaining only subjects with at least two repeated
#' pairs.
#'
#' Confidence intervals are computed with a Fisher \eqn{z}-transformation of
#' \eqn{r_{\mathrm{rm}}} and then back-transformed to the correlation scale. In
#' matrix mode, the same estimator is applied to every pair of selected
#' response columns. The \code{"fisher_z"} standard error assumes normal errors.
#' With heavy tailed errors the intervals are too narrow, and more subjects do
#' not correct them.
#'
#' With \code{ci_method = "jackknife"}, the standard error on the \eqn{z} scale is
#' \deqn{\sqrt{\frac{S - 1}{S}\sum_{i=1}^{S}\bigl(z_{(i)} - \bar z\bigr)^2},}
#' where \eqn{z_{(i)}} is the transformed correlation without subject \eqn{i}
#' and \eqn{\bar z} is the mean of these values. The limits use the \eqn{t}
#' distribution with \eqn{S - 1} degrees of freedom and need more than three
#' subjects. The p-value always comes from the test of the common slope, which
#' assumes normal errors.
#'
#' With \code{estimator = "weighted"}, the package implements the weighted
#' repeated-measures estimator from Kondo et al. (2025) using complete observed
#' \eqn{(x,y)} pairs per contrast. This estimator does not impute missing data;
#' it uses per-subject complete-pair sets and weighted sums of explained and
#' residual quantities from the fixed-subject ANCOVA decomposition.
#'
#' The weighted estimator is \emph{directional}: it is defined from an ANCOVA
#' with a designated response \eqn{Y} and explanatory variable \eqn{X}, so under
#' unbalanced observation counts the value depends on the assignment of the two
#' roles. On complete balanced data it
#' reduces to the symmetric classical repeated-measures correlation. In
#' \code{"rmcorr_matrix"} outputs the direction is recorded as
#' \eqn{R_{jk} = r_w(X_k \mid X_j)} (row = explanatory, column = response).
#'
#' The slope comes from the unweighted ANCOVA. A negative weighted explained
#' sum of squares beyond floating-point rounding gives an undefined coefficient
#' and interval. The sums of squares are retained in the diagnostics.
#' Positive semidefiniteness does not apply to the directed matrix.
#'
#' Bootstrap intervals resample whole subjects. With a supplied seed, each
#' weighted contrast starts from the same random stream, so a contrast's
#' interval is reproducible across variable orders and in two-variable mode.
#'
#' @references
#' Bakdash, J. Z., & Marusich, L. R. (2017). Repeated Measures Correlation.
#' \emph{Frontiers in Psychology}, 8, 456.
#' \doi{10.3389/fpsyg.2017.00456}
#'
#' Kondo, M., Nagashima, K., Isono, S., & Sato, Y. (2025). Weighted Repeated
#' Measures Correlation Coefficient: A New Correlation Coefficient for Handling
#' Missing Data With Repeated Measures. \emph{Statistics in Medicine},
#' 44(10-12), e70046. \doi{10.1002/sim.70046}
#'
#' @examples
#' # How closely does circumference track age within the same orange tree?
#' fit <- rmcorr(datasets::Orange, response = c("age", "circumference"),
#'               subject = "Tree", keep_data = TRUE)
#' print(fit)
#' summary(fit)
#' estimate(fit)
#' tidy(fit)
#' confint(fit)
#' plot(fit)
#'
#' ## Three or more responses give a matrix
#' # Simulated plants measured on six visits.
#' set.seed(1)
#' visits <- data.frame(plant = rep(1:12, each = 6))
#' visits$height <- rnorm(12, 50, 8)[visits$plant] + rnorm(72, sd = 3)
#' visits$leaves <- rnorm(12, 20, 5)[visits$plant] +
#'   0.4 * visits$height + rnorm(72, sd = 1)
#' visits$roots <- rnorm(12, 10, 4)[visits$plant] + rnorm(72, sd = 2)
#' fit_mat <- rmcorr(visits, response = c("height", "leaves", "roots"),
#'                   subject = "plant", keep_data = TRUE)
#' summary(fit_mat)
#' plot(fit_mat)
#' check_psd(fit_mat)
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fit_mat)
#' }
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [pearson_corr()], [ba_rm()], [ccc_rm_reml()]
#' @author Thiago de Paula Oliveira
#' @export
rmcorr <- function(data = NULL, response, subject,
                   na_method = c("error", "pairwise", "complete"), conf_level = 0.95,
                   n_threads = getOption("matrixCorr.threads", 1L),
                   keep_data = FALSE,
                   verbose = FALSE,
                   estimator = c("ancova", "weighted"),
                   ci_method = c("auto", "fisher_z", "jackknife", "bootstrap", "none"),
                   n_boot = 999L,
                   seed = NULL,
                   ...) {
  # R would partially match `ci` to `ci_method` and fail in match.arg().
  if ("ci" %in% names(sys.call())) {
    abort_bad_arg(
      "ci",
      message = paste0(
        "is not an argument of rmcorr(). Use `ci_method` (\"auto\", ",
        "\"fisher_z\", \"jackknife\", \"bootstrap\" or \"none\")."
      )
    )
  }
  # legacy positional signature support: rmcorr(response, subject, ...)
  if (!missing(data) && missing(subject)) {
    data_nrow <- tryCatch(NROW(data), error = function(...) NA_integer_)
    response_is_subject_vector <-
      !missing(response) &&
      isTRUE(length(response) == data_nrow) &&
      !(
        is.character(response) &&
        length(response) >= 2L &&
        inherits(data, "data.frame") &&
        all(response %in% names(data))
      )

    if (!inherits(data, "data.frame") || response_is_subject_vector) {
      subject <- response
      response <- data
      data <- NULL
    }
  }

  estimator <- .mc_match_arg(estimator)
  ci_method <- .mc_match_arg(ci_method)
  n_boot <- .mc_rmcorr_check_n_boot(n_boot)
  if (!is.null(seed)) {
    seed <- check_scalar_int_pos(seed, arg = "seed")
  }
  ci_method_resolved <- .mc_rmcorr_resolve_ci_method(
    estimator = estimator,
    ci_method = ci_method,
    n_boot = n_boot
  )

  if (...length() == 0L &&
      missing(na_method) &&
      isFALSE(keep_data) &&
      isFALSE(verbose) &&
      identical(estimator, "ancova") &&
      identical(ci_method_resolved, "fisher_z")) {
    check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
    n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")

    resolved <- .mc_rmcorr_resolve_inputs(data = data, response = response, subject = subject)
    response_mat <- resolved$response
    subject_vec <- resolved$subject
    response_names <- colnames(response_mat)

    if (ncol(response_mat) < 2L) {
      abort_bad_arg(
        "response",
        message = "must supply at least two numeric response columns."
      )
    }
    if (nrow(response_mat) != length(subject_vec)) {
      abort_bad_arg(
        "response",
        message = "and {.arg subject} must have the same number of observations."
      )
    }

    .mc_check_latent_missing(
      list(response = response_mat, subject = subject_vec),
      check_na = TRUE,
      arg = "response"
    )

    subj_info <- .mc_rmcorr_encode_subject(subject_vec, arg = "subject")

    if (ncol(response_mat) == 2L) {
      stats <- rmcorr_pair_cpp(
        x = response_mat[, 1L],
        y = response_mat[, 2L],
        subject = subj_info$code,
        conf_level = conf_level
      )
      return(.mc_rmcorr_build_pair_object(
        stats = stats,
        response_mat = response_mat,
        subject = subject_vec,
        response_names = response_names,
        subject_name = resolved$subject_name,
        na_method = "error",
        conf_level = conf_level,
        keep_data = FALSE
      ))
    }

    prev_threads <- .mc_prepare_omp_threads(
      n_threads
    )
    if (!is.null(prev_threads)) {
      on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
    }

    out <- rmcorr_matrix_cpp(
      x = response_mat,
      y = response_mat,
      subject = subj_info$code,
      symmetric = TRUE,
      conf_level = conf_level,
      n_threads = n_threads
    )

    est <- out$estimate
    dimnames(est) <- list(response_names, response_names)
    diagnostics <- list(
      slope = .mc_rmcorr_set_dimnames(out$slope, response_names),
      p_value = .mc_rmcorr_set_dimnames(out$p_value, response_names),
      df = .mc_rmcorr_set_dimnames(out$df, response_names),
      n_complete = .mc_rmcorr_set_dimnames(out$n_complete, response_names),
      n_subjects = .mc_rmcorr_set_dimnames(out$n_subjects, response_names),
      conf_low = .mc_rmcorr_set_dimnames(out$conf_low, response_names),
      conf_high = .mc_rmcorr_set_dimnames(out$conf_high, response_names),
      conf_level = conf_level
    )
    return(.mc_structure_corr_matrix(
      est,
      class_name = "rmcorr_matrix",
      method = "rmcorr",
      description = "Repeated-measures correlation matrix",
      symmetric = TRUE,
      diagnostics = diagnostics
    ))
  }

  legacy_args <- .mc_take_deprecated_args(list(...), "check_na", warn = FALSE)
  na_cfg <- resolve_na_args(
    na_method = na_method,
    check_na = legacy_args$check_na %||% NULL,
    na_method_missing = missing(na_method),
    allowed = c("error", "pairwise", "complete")
  )

  check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  check_bool(keep_data, arg = "keep_data")
  check_bool(verbose, arg = "verbose")
  ci_conf_level_cpp <- if (identical(ci_method_resolved, "fisher_z")) conf_level else -1

  resolved <- .mc_rmcorr_resolve_inputs(data = data, response = response, subject = subject)
  response_mat <- resolved$response
  subject_vec <- resolved$subject
  diagnostics_extra <- NULL
  if (identical(na_cfg$na_method, "complete")) {
    cc <- .mc_rmcorr_complete_cases(response_mat, subject_vec, min_n = 2L)
    response_mat <- cc$response
    subject_vec <- cc$subject
    diagnostics_extra <- cc$diagnostics
  }
  response_names <- colnames(response_mat)

  if (ncol(response_mat) < 2L) {
    abort_bad_arg(
      "response",
      message = "must supply at least two numeric response columns."
    )
  }

  if (nrow(response_mat) != length(subject_vec)) {
    abort_bad_arg(
      "response",
      message = "and {.arg subject} must have the same number of observations."
    )
  }

  if (na_cfg$check_na) {
    .mc_check_latent_missing(
      list(response = response_mat, subject = subject_vec),
      check_na = TRUE,
      arg = "response"
    )
  }

  subj_info <- .mc_rmcorr_encode_subject(subject_vec, arg = "subject")

  if (ncol(response_mat) == 2L) {
    stats <- .mc_rmcorr_pair_stats_dispatch(
      x = response_mat[, 1L],
      y = response_mat[, 2L],
      subject_code = subj_info$code,
      estimator = estimator,
      conf_level = ci_conf_level_cpp
    )
    if (identical(ci_method_resolved, "bootstrap") && isTRUE(stats$valid)) {
      dat_pair <- .mc_rmcorr_pair_data(response_mat, subject_vec)
      ci_vals <- .mc_rmcorr_bootstrap_ci_from_pair_data(
        dat = dat_pair,
        estimator = estimator,
        conf_level = conf_level,
        n_boot = n_boot,
        seed = seed
      )
      stats$conf_low <- ci_vals[[1L]]
      stats$conf_high <- ci_vals[[2L]]
    } else if (identical(ci_method_resolved, "jackknife")) {
      limits <- .mc_rmcorr_jackknife_limits(response_mat, subject_vec, conf_level)
      stats$conf_low <- limits$lwr
      stats$conf_high <- limits$upr
    } else if (identical(ci_method_resolved, "none")) {
      stats$conf_low <- NA_real_
      stats$conf_high <- NA_real_
    }

    include_extended <- !(
      identical(estimator, "ancova") &&
      identical(ci_method_resolved, "fisher_z")
    )
    return(.mc_rmcorr_build_pair_object(
      stats = stats,
      response_mat = response_mat,
      subject = subject_vec,
      response_names = response_names,
      subject_name = resolved$subject_name,
      na_method = na_cfg$na_method,
      conf_level = conf_level,
      keep_data = keep_data,
      estimator = if (include_extended) estimator else NULL,
      ci_method = if (include_extended) ci_method_resolved else NULL,
      n_boot = if (include_extended && identical(ci_method_resolved, "bootstrap")) n_boot else NULL,
      seed = if (include_extended && identical(ci_method_resolved, "bootstrap")) seed else NULL,
      diagnostics_extra = diagnostics_extra
    ))
  }

  if (verbose) {
    cli::cli_inform("Using {n_threads} OpenMP thread{?s}.")
  }

  prev_threads <- .mc_prepare_omp_threads(
    n_threads
  )
  if (!is.null(prev_threads)) {
    on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
  }

  out <- .mc_rmcorr_matrix_stats_dispatch(
    response_mat = response_mat,
    subject_code = subj_info$code,
    estimator = estimator,
    conf_level = ci_conf_level_cpp,
    n_threads = n_threads
  )

  est <- out$estimate
  dimnames(est) <- list(response_names, response_names)
  conf_low <- .mc_rmcorr_set_dimnames(out$conf_low, response_names)
  conf_high <- .mc_rmcorr_set_dimnames(out$conf_high, response_names)
  if (identical(ci_method_resolved, "bootstrap")) {
    boot_ci <- .mc_rmcorr_matrix_bootstrap_ci(
      response_mat = response_mat,
      subject = subject_vec,
      estimator = estimator,
      conf_level = conf_level,
      n_boot = n_boot,
      seed = seed,
      estimates = est
    )
    conf_low <- boot_ci$conf_low
    conf_high <- boot_ci$conf_high
  } else if (identical(ci_method_resolved, "jackknife")) {
    diag(conf_low) <- diag(conf_high) <- diag(est)
    for (j in seq_len(ncol(est) - 1L)) {
      for (k in (j + 1L):ncol(est)) {
        limits <- .mc_rmcorr_jackknife_limits(
          response_mat[, c(j, k), drop = FALSE], subject_vec, conf_level
        )
        conf_low[j, k] <- conf_low[k, j] <- limits$lwr
        conf_high[j, k] <- conf_high[k, j] <- limits$upr
      }
    }
  } else if (identical(ci_method_resolved, "none")) {
    conf_low[,] <- NA_real_
    conf_high[,] <- NA_real_
  }

  diagnostics <- list(
    slope = .mc_rmcorr_set_dimnames(out$slope, response_names),
    p_value = .mc_rmcorr_set_dimnames(out$p_value, response_names),
    df = .mc_rmcorr_set_dimnames(out$df, response_names),
    n_complete = .mc_rmcorr_set_dimnames(out$n_complete, response_names),
    n_subjects = .mc_rmcorr_set_dimnames(out$n_subjects, response_names),
    conf_low = conf_low,
    conf_high = conf_high,
    conf_level = conf_level
  )
  if (identical(estimator, "weighted")) {
    diagnostics$weighted_ss_x <- .mc_rmcorr_set_dimnames(out$weighted_ss_x, response_names)
    diagnostics$weighted_ss_e <- .mc_rmcorr_set_dimnames(out$weighted_ss_e, response_names)
    diagnostics$obs_per_subject_min <- .mc_rmcorr_set_dimnames(out$obs_per_subject_min, response_names)
    diagnostics$obs_per_subject_max <- .mc_rmcorr_set_dimnames(out$obs_per_subject_max, response_names)
    diagnostics$valid <- .mc_rmcorr_set_dimnames(out$valid, response_names)
    diag(diagnostics$valid) <- NA
    diagnostics$estimator <- "weighted"
    diagnostics$ci_method <- ci_method_resolved
  } else if (!identical(ci_method_resolved, "fisher_z")) {
    diagnostics$ci_method <- ci_method_resolved
  }
  diagnostics <- .mc_merge_diagnostics(diagnostics, diagnostics_extra)

  directional <- identical(estimator, "weighted")
  out_obj <- .mc_structure_corr_matrix(
    est,
    class_name = "rmcorr_matrix",
    method = "rmcorr",
    description = if (directional) {
      "Weighted repeated-measures correlation matrix (directed: row j explains column k)"
    } else {
      "Repeated-measures correlation matrix"
    },
    symmetric = !directional,
    diagnostics = diagnostics,
    extra_attrs = if (ci_method_resolved != "none") {
      list(ci = list(lwr.ci = conf_low, upr.ci = conf_high,
                     conf.level = conf_level, ci.method = ci_method_resolved))
    }
  )
  if (directional) {
    out_obj <- .mc_stamp_psd(out_obj, "not_applicable",
      "Weighted repeated-measures correlation gives directed associations.",
      output = "matrix", threshold = 0, diag = TRUE
    )
  }
  if (keep_data) {
    attr(out_obj, "source_data") <- .mc_rmcorr_compact_source_data(
      response_mat = response_mat,
      subject = subject_vec,
      subject_name = resolved$subject_name,
      conf_level = conf_level,
      estimator = estimator,
      ci_method = ci_method_resolved,
      n_boot = if (identical(ci_method_resolved, "bootstrap")) n_boot else NULL,
      seed = if (identical(ci_method_resolved, "bootstrap")) seed else NULL
    )
  }
  out_obj
}

#' @rdname rmcorr
#' @export
rmcorr_weighted <- function(data = NULL, response, subject, ...) {
  rmcorr(
    data = data,
    response = response,
    subject = subject,
    estimator = "weighted",
    ...
  )
}

.mc_rmcorr_check_n_boot <- function(n_boot) {
  ok <- length(n_boot) == 1L &&
    is.numeric(n_boot) &&
    !is.na(n_boot) &&
    is.finite(n_boot) &&
    n_boot >= 0 &&
    abs(n_boot - round(n_boot)) <= sqrt(.Machine$double.eps)
  if (!ok) {
    abort_bad_arg("n_boot", message = "must be a non-negative integer.")
  }
  as.integer(n_boot)
}

.mc_rmcorr_resolve_ci_method <- function(estimator, ci_method, n_boot) {
  if (identical(ci_method, "auto")) {
    if (identical(estimator, "ancova")) {
      return("fisher_z")
    }
    return(if (n_boot > 0L) "bootstrap" else "none")
  }
  if (identical(ci_method, "jackknife") && !identical(estimator, "ancova")) {
    abort_bad_arg(
      "ci_method",
      message = "{.val jackknife} is available only for {.code estimator = \"ancova\"}."
    )
  }
  if (identical(ci_method, "bootstrap") && n_boot <= 0L) {
    abort_bad_arg(
      "n_boot",
      message = "must be positive when {.arg ci_method} is {.val bootstrap}."
    )
  }
  ci_method
}

.mc_rmcorr_pair_stats_dispatch <- function(x, y, subject_code, estimator, conf_level) {
  if (identical(estimator, "weighted")) {
    return(rmcorr_pair_weighted_cpp(
      x = x,
      y = y,
      subject = subject_code,
      conf_level = conf_level
    ))
  }
  rmcorr_pair_cpp(
    x = x,
    y = y,
    subject = subject_code,
    conf_level = conf_level
  )
}

.mc_rmcorr_matrix_stats_dispatch <- function(response_mat, subject_code, estimator,
                                             conf_level, n_threads) {
  # The weighted estimator of Kondo et al. (2025) is directional: its value
  # depends on which variable is the explanatory (x) and which the response (y).
  # Under unbalanced observation counts the two directions differ, so we keep the
  # full (non-symmetric) matrix with entry [j, k] = r_w(X_k | X_j). The classical
  # ANCOVA estimator is symmetric, so only the upper triangle is computed there.
  directional <- identical(estimator, "weighted")
  if (directional) {
    return(rmcorr_matrix_weighted_cpp(
      x = response_mat,
      y = response_mat,
      subject = subject_code,
      symmetric = FALSE,
      conf_level = conf_level,
      n_threads = n_threads
    ))
  }
  rmcorr_matrix_cpp(
    x = response_mat,
    y = response_mat,
    subject = subject_code,
    symmetric = TRUE,
    conf_level = conf_level,
    n_threads = n_threads
  )
}

.mc_rmcorr_resample_subject_blocks <- function(dat, draw = NULL, keep_source = FALSE) {
  if (!nrow(dat)) {
    return(list(data = dat, draw = integer()))
  }
  dat$.subject <- droplevels(factor(dat$.subject))
  idx_by_subject <- split(seq_len(nrow(dat)), dat$.subject, drop = TRUE)
  n_subjects <- length(idx_by_subject)
  if (!n_subjects) {
    return(list(data = dat[0, , drop = FALSE], draw = integer()))
  }
  if (is.null(draw)) {
    draw <- sample.int(n_subjects, size = n_subjects, replace = TRUE)
  } else {
    draw <- as.integer(draw)
    bad_draw <- !length(draw) ||
      any(is.na(draw)) ||
      any(draw < 1L | draw > n_subjects, na.rm = TRUE)
    if (bad_draw) {
      abort_bad_arg("draw", message = "contains invalid subject indices.")
    }
  }

  counts <- vapply(idx_by_subject, length, integer(1))
  n_out <- sum(counts[draw], na.rm = TRUE)
  out <- data.frame(
    .response1 = numeric(n_out),
    .response2 = numeric(n_out),
    .subject = integer(n_out),
    check.names = FALSE
  )
  if (isTRUE(keep_source)) {
    out$.subject_source <- character(n_out)
  }

  cursor <- 1L
  subj_levels <- levels(dat$.subject)
  src_row_names <- attr(dat, "row.names")
  if (length(src_row_names) == 2L &&
      is.na(src_row_names[[1L]]) &&
      src_row_names[[2L]] < 0L) {
    src_row_names <- seq_len(nrow(dat))
  }
  out_row_names <- vector(mode = typeof(src_row_names), length = n_out)
  for (b in seq_along(draw)) {
    src <- draw[[b]]
    idx <- idx_by_subject[[src]]
    len <- length(idx)
    if (!len) next
    rng <- seq.int(cursor, cursor + len - 1L)
    out$.response1[rng] <- dat$.response1[idx]
    out$.response2[rng] <- dat$.response2[idx]
    out$.subject[rng] <- b
    out_row_names[rng] <- src_row_names[idx]
    if (isTRUE(keep_source)) {
      out$.subject_source[rng] <- subj_levels[[src]]
    }
    cursor <- cursor + len
  }

  out$.subject <- factor(out$.subject, levels = seq_along(draw))
  if (isTRUE(keep_source)) {
    out$.subject_source <- factor(out$.subject_source, levels = subj_levels)
  }
  attr(out, "row.names") <- out_row_names
  list(data = out, draw = draw)
}

.mc_rmcorr_bootstrap_ci_from_pair_data <- function(dat, estimator, conf_level, n_boot, seed = NULL) {
  if (n_boot <= 0L || !nrow(dat)) {
    return(c(NA_real_, NA_real_))
  }
  dat$.subject <- droplevels(factor(dat$.subject))
  if (nlevels(dat$.subject) < 2L) {
    return(c(NA_real_, NA_real_))
  }
  if (any(table(dat$.subject) < 2L)) {
    return(c(NA_real_, NA_real_))
  }

  boot_vals <- .mc_eval_with_seed(
    seed,
    rmcorr_bootstrap_cpp(
      x = dat$.response1,
      y = dat$.response2,
      subject = as.integer(dat$.subject),
      weighted = identical(estimator, "weighted"),
      n_boot = n_boot
    )
  )
  .mc_percentile_boot_ci(boot_vals, conf_level = conf_level)
}

# Removing a subject removes its within-subject sums of squares and products.
.mc_rmcorr_jackknife_limits <- function(response_mat, subject, conf_level) {
  missing_limits <- list(lwr = NA_real_, upr = NA_real_)
  dat <- .mc_rmcorr_pair_data(response_mat, subject)
  n <- nlevels(dat$.subject)
  if (!nrow(dat) || n <= 3L) return(missing_limits)
  within <- function(x) {
    x <- x - stats::ave(x, dat$.subject)
    x / max(abs(x))
  }
  x <- within(dat$.response1)
  y <- within(dat$.response2)
  if (anyNA(x) || anyNA(y)) return(missing_limits)
  sums <- rowsum(cbind(xx = x^2, yy = y^2, xy = x * y), dat$.subject)
  coefficient <- function(s) s[, "xy"] / sqrt(s[, "xx"] * s[, "yy"])
  total <- colSums(sums)
  # Summing the other subjects avoids losing digits when one of them dominates.
  without <- t(vapply(seq_len(n), function(i) colSums(sums[-i, , drop = FALSE]), total))
  estimate <- coefficient(t(total))
  se <- .mc_jackknife_se(
    .mc_jackknife_z(estimate), matrix(.mc_jackknife_z(coefficient(without))), n
  )
  .mc_jackknife_limits(unname(estimate), se, n, conf_level)
}

.mc_rmcorr_matrix_bootstrap_ci <- function(response_mat,
                                           subject,
                                           estimator,
                                           conf_level,
                                           n_boot,
                                           seed = NULL,
                                           estimates) {
  p <- ncol(response_mat)
  nm <- colnames(response_mat)
  out_low <- matrix(NA_real_, nrow = p, ncol = p, dimnames = list(nm, nm))
  out_high <- matrix(NA_real_, nrow = p, ncol = p, dimnames = list(nm, nm))

  if (p >= 1L) {
    diag(out_low) <- diag(estimates)
    diag(out_high) <- diag(estimates)
  }

  if (p < 2L || n_boot <= 0L) {
    return(list(
      conf_low = out_low,
      conf_high = out_high
    ))
  }
  directional <- identical(estimator, "weighted")
  pairs <- if (directional) row(estimates) != col(estimates) else upper.tri(estimates)
  pairs <- which(t(pairs), arr.ind = TRUE)
  for (i in seq_len(nrow(pairs))) {
    j <- pairs[i, 2L]
    k <- pairs[i, 1L]
    if (!is.finite(estimates[j, k])) next
    dat <- .mc_rmcorr_pair_data(response_mat[, c(j, k), drop = FALSE], subject)
    ci_vals <- .mc_rmcorr_bootstrap_ci_from_pair_data(
      dat = dat, estimator = estimator, conf_level = conf_level, n_boot = n_boot,
      seed = if (directional) seed else .mc_seed_offset(seed, i - 1L)
    )
    out_low[j, k] <- ci_vals[[1L]]
    out_high[j, k] <- ci_vals[[2L]]
    if (!directional) {
      out_low[k, j] <- ci_vals[[1L]]
      out_high[k, j] <- ci_vals[[2L]]
    }
  }

  list(conf_low = out_low, conf_high = out_high)
}

.mc_rmcorr_resolve_inputs <- function(data, response, subject) {
  pull_data_col <- function(df, x, arg) {
    if (is.character(x) && length(x) >= 1L) {
      missing_cols <- setdiff(x, names(df))
      if (length(missing_cols) > 0L) {
        abort_bad_arg(
          "data",
          message = "is missing required column{cli::qty(length(missing_cols))}{?s}: {paste(missing_cols, collapse = ', ')}.",
          missing_cols = missing_cols
        )
      }
      if (identical(arg, "response")) {
        return(df[x])
      }
      if (length(x) != 1L) {
        abort_bad_arg(
          arg,
          message = "must be a vector or a single column name in {.arg data}."
        )
      }
      return(df[[x]])
    }
    x
  }

  if (!is.null(data)) {
    if (!inherits(data, "data.frame")) {
      data <- as.data.frame(data, stringsAsFactors = FALSE)
    }
    response <- pull_data_col(data, response, "response")
    subject_name <-
      if (is.character(subject) && length(subject) == 1L) subject else "subject"
    subject <- pull_data_col(data, subject, "subject")
  } else {
    subject_name <- "subject"
  }

  response_mat <- .mc_extract_continuous_matrix(response, arg = "response", min_cols = 2L)

  if (!is.atomic(subject) && !is.factor(subject)) {
    abort_bad_arg(
      "subject",
      message = "must be a vector or a single column name in {.arg data}."
    )
  }

  list(
    response = response_mat,
    subject = subject,
    subject_name = subject_name
  )
}

.mc_rmcorr_encode_subject <- function(subject, arg = "subject") {
  if (is.numeric(subject)) {
    bad <- is.na(subject) | is.nan(subject) | is.infinite(subject)
    if (any(bad)) subject[bad] <- NA_real_
  }
  f <- factor(subject)
  if (nlevels(f) < 2L) {
    abort_bad_arg(
      arg,
      message = "must contain at least two distinct subjects."
    )
  }
  list(code = as.integer(f), levels = levels(f))
}

.mc_rmcorr_pair_data <- function(response_mat, subject) {
  dat <- data.frame(
    .response1 = as.numeric(response_mat[, 1L]),
    .response2 = as.numeric(response_mat[, 2L]),
    .subject = subject,
    check.names = FALSE
  )
  dat <- dat[stats::complete.cases(dat), , drop = FALSE]
  if (!nrow(dat)) return(dat)
  counts <- table(dat$.subject)
  keep <- names(counts[counts >= 2L])
  dat <- dat[dat$.subject %in% keep, , drop = FALSE]
  dat$.subject <- droplevels(factor(dat$.subject))
  rownames(dat) <- NULL
  dat
}

# Rows per subject in .mc_rmcorr_pair_data(), without building the data frame.
.mc_rmcorr_subject_counts <- function(response_mat, subject) {
  code <- as.integer(factor(subject))
  observed <- !is.na(response_mat[, 1L]) & !is.na(response_mat[, 2L]) & !is.na(code)
  counts <- tabulate(code[observed])
  counts[counts >= 2L]
}

.mc_rmcorr_complete_cases <- function(response_mat, subject, min_n = 2L) {
  finite_response <- apply(is.finite(response_mat), 1L, all)
  valid_subject <- !is.na(subject)
  if (is.numeric(subject)) {
    valid_subject <- valid_subject & is.finite(subject)
  }
  keep <- finite_response & valid_subject
  n_original <- nrow(response_mat)
  n_complete <- sum(keep)
  if (n_complete < min_n) {
    abort_bad_arg(
      "response",
      message = "must retain at least {min_n} complete rows when {.arg na_method} is {.val complete}; retained {n_complete}.",
      min_n = min_n,
      n_complete = n_complete
    )
  }
  list(
    response = response_mat[keep, , drop = FALSE],
    subject = subject[keep],
    diagnostics = list(
      na_method = "complete",
      n_original = n_original,
      n_complete = n_complete,
      n_removed = n_original - n_complete,
      complete_rows = keep,
      common_sample = TRUE
    )
  )
}

.mc_rmcorr_build_pair_object <- function(stats, response_mat, subject,
                                         response_names, subject_name,
                                         na_method,
                                         conf_level, keep_data = FALSE,
                                         estimator = NULL,
                                         ci_method = NULL,
                                         n_boot = NULL,
                                         seed = NULL,
                                         diagnostics_extra = NULL) {
  slope <- as.numeric(stats$slope)
  valid <- isTRUE(stats$valid) && is.finite(stats$estimate)

  subj_counts <- .mc_rmcorr_subject_counts(response_mat, subject)
  payload <- list(
    estimate = as.numeric(stats$estimate),
    p_value = as.numeric(stats$p_value),
    lwr = as.numeric(stats$conf_low),
    upr = as.numeric(stats$conf_high),
    conf_level = conf_level,
    slope = slope,
    df = as.numeric(stats$df),
    n_obs = as.integer(stats$n_complete),
    n_subjects = as.integer(stats$n_subjects),
    na_method = na_method,
    responses = response_names,
    subject_name = subject_name,
    obs_per_subject_min = if (length(subj_counts)) min(subj_counts) else NA_integer_,
    obs_per_subject_max = if (length(subj_counts)) max(subj_counts) else NA_integer_,
    valid = valid
  )

  if (!is.null(estimator)) {
    payload$estimator <- estimator
    payload$ci_method <- ci_method %||% NA_character_
    payload$n_complete <- as.integer(stats$n_complete)
    if (!is.null(n_boot)) payload$n_boot <- as.integer(n_boot)
    if (!is.null(seed)) payload$seed <- as.integer(seed)
    payload$weighted_ss_x <- as.numeric(stats$weighted_ss_x)
    payload$weighted_ss_e <- as.numeric(stats$weighted_ss_e)
  }
  payload <- .mc_merge_diagnostics(payload, diagnostics_extra)

  out <- structure(
    payload,
    class = "rmcorr",
    method = "rmcorr",
    description = "Repeated-measures correlation",
    package = "matrixCorr"
  )
  if (isTRUE(keep_data)) {
    attr(out, "source_data") <- .mc_rmcorr_compact_source_data(
      response_mat = response_mat,
      subject = subject,
      subject_name = subject_name,
      conf_level = conf_level,
      estimator = estimator,
      ci_method = ci_method,
      n_boot = n_boot,
      seed = seed
    )
  }
  out
}

.mc_rmcorr_set_dimnames <- function(x, nm) {
  x <- as.matrix(x)
  dimnames(x) <- list(nm, nm)
  x
}

.mc_rmcorr_pick_diag_vals <- function(diag_attr, object, field) {
  x <- diag_attr[[field]]
  m <- as.matrix(object)
  if (!is.matrix(x) || !identical(dim(x), dim(m))) return(numeric())
  selector <- if (isTRUE(nrow(m) == ncol(m)) && nrow(m) > 1L) {
    upper.tri(m, diag = FALSE)
  } else {
    matrix(TRUE, nrow(m), ncol(m))
  }
  vals <- x[selector]
  vals[is.finite(vals)]
}

.mc_rmcorr_compact_source_data <- function(response_mat, subject, subject_name,
                                           conf_level,
                                           estimator = NULL,
                                           ci_method = NULL,
                                           n_boot = NULL,
                                           seed = NULL) {
  f <- factor(subject)
  out <- list(
    response = unname(response_mat),
    response_names = colnames(response_mat),
    subject_code = as.integer(f),
    subject_levels = levels(f),
    subject_name = subject_name,
    conf_level = conf_level
  )
  if (!is.null(estimator)) out$estimator <- estimator
  if (!is.null(ci_method)) out$ci_method <- ci_method
  if (!is.null(n_boot)) out$n_boot <- as.integer(n_boot)
  if (!is.null(seed)) out$seed <- as.integer(seed)
  out
}

.mc_rmcorr_pair_plot_payload <- function(x) {
  source_data <- attr(x, "source_data", exact = TRUE)
  if (!is.list(source_data) || is.null(source_data$response) || is.null(source_data$subject_code)) {
    return(NULL)
  }

  subject <- factor(
    source_data$subject_code,
    levels = seq_along(source_data$subject_levels),
    labels = source_data$subject_levels
  )
  dat <- .mc_rmcorr_pair_data(source_data$response, subject)
  if (!nrow(dat)) {
    return(list(data_long = dat, intercepts = numeric(), fitted = dat[0, c(".subject"), drop = FALSE]))
  }

  slope <- as.numeric(x$estimate) * 0 + as.numeric(x$slope)
  intercepts <- tapply(
    dat$.response2 - slope * dat$.response1,
    dat$.subject,
    mean
  )
  fitted <- do.call(
    rbind,
    lapply(names(intercepts), function(s) {
      idx <- dat$.subject == s
      x_min <- min(dat$.response1[idx])
      x_max <- max(dat$.response1[idx])
      b0 <- as.numeric(intercepts[[s]])
      data.frame(
        .subject = s,
        x = c(x_min, x_max),
        y = c(b0 + slope * x_min, b0 + slope * x_max),
        check.names = FALSE
      )
    })
  )
  list(data_long = dat, intercepts = intercepts, fitted = fitted)
}

.mc_rmcorr_component_names <- function(x) {
  out <- c(
    "estimate", "p_value", "lwr", "upr", "conf_level", "slope", "df",
    "n_obs", "n_subjects", "na_method", "responses", "subject_name",
    "obs_per_subject_min", "obs_per_subject_max", "valid"
  )
  extra <- intersect(
    c(
      "estimator", "ci_method", "n_boot", "seed", "n_complete",
      "weighted_ss_x", "weighted_ss_e"
    ),
    names(unclass(x))
  )
  out <- c(out, extra)
  out <- c(out, "r", "conf_int", "based.on")
  if (!is.null(attr(x, "source_data", exact = TRUE))) {
    out <- c(out, "source_data", "data_long", "intercepts", "fitted")
  }
  unique(out)
}

#' @export
names.rmcorr <- function(x) {
  .mc_rmcorr_component_names(x)
}

#' @export
`$.rmcorr` <- function(x, name) {
  core <- unclass(x)
  switch(name,
    r = core$estimate,
    conf_int = c(lower = core$lwr, upper = core$upr),
    based.on = core$n_obs,
    source_data = attr(x, "source_data", exact = TRUE),
    data_long = {
      payload <- .mc_rmcorr_pair_plot_payload(x)
      if (is.null(payload)) NULL else payload$data_long
    },
    intercepts = {
      payload <- .mc_rmcorr_pair_plot_payload(x)
      if (is.null(payload)) NULL else payload$intercepts
    },
    fitted = {
      payload <- .mc_rmcorr_pair_plot_payload(x)
      if (is.null(payload)) NULL else payload$fitted
    },
    core[[name]]
  )
}

#' @export
`[[.rmcorr` <- function(x, i, ...) {
  if (is.numeric(i)) {
    nms <- names(x)
    if (length(i) != 1L || is.na(i) || i < 1L || i > length(nms)) {
      abort_bad_arg("i", message = "must be a valid component index.")
    }
    i <- nms[[i]]
  }
  `$.rmcorr`(x, i)
}

#' @title Methods for pairwise rmcorr objects
#' @description Print, summarise, and plot methods for pairwise
#'   repeated-measures correlation objects of class \code{"rmcorr"} and
#'   \code{"summary.rmcorr"}.
#' @param x An object of class \code{"rmcorr"} or \code{"summary.rmcorr"}.
#' @param object An object of class \code{"rmcorr"}.
#' @param digits Number of significant digits to print.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param title Optional plot title for \code{plot.rmcorr()}. Defaults to a
#'   title containing the estimated repeated-measures correlation.
#' @param point_alpha Alpha transparency for scatterplot points.
#' @param line_width Line width for subject-specific fitted lines.
#' @param show_legend Logical; if \code{TRUE}, shows the subject legend in the
#'   pairwise scatterplot.
#' @param show_value Logical; included for a consistent plotting interface.
#'   Pairwise repeated-measures plots do not overlay numeric cell values, so this
#'   argument currently has no effect.
#' @param ... Additional arguments passed to downstream methods. For
#'   \code{plot.rmcorr()}, these are passed to \code{ggplot2::theme()}.
#' @rdname rmcorr_methods
#' @method print rmcorr
#' @export
print.rmcorr <- function(x, digits = 4, n = NULL, topn = NULL,
                         max_vars = NULL, width = NULL,
                         show_ci = NULL, ...) {
  check_inherits(x, "rmcorr")
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("print_show_ci", "yes")
  )
  digest <- c(
    method = attr(x, "method"),
    if (!is.null(x$estimator)) c(estimator = x$estimator),
    responses = sprintf("%s vs %s", x$responses[[1L]], x$responses[[2L]]),
    n_obs = x$n_obs,
    n_subjects = x$n_subjects,
    estimate = format(signif(x$estimate, digits = digits)),
    if (identical(show_ci, "yes")) {
      c(ci = sprintf(
        "[%s, %s] (%g%%)",
        format(signif(x$lwr, digits = digits)),
        format(signif(x$upr, digits = digits)),
        100 * x$conf_level
      ))
    }
  )
  .mc_print_named_digest(digest, header = "Repeated-measures correlation preview:")
  invisible(x)
}

#' @rdname rmcorr_methods
#' @method summary rmcorr
#' @export
summary.rmcorr <- function(object, n = NULL, topn = NULL,
                           max_vars = NULL, width = NULL,
                           show_ci = NULL, ...) {
  check_inherits(object, "rmcorr")
  ci_method <- object$ci_method %||% "fisher_z"
  out <- list(
    class = "rmcorr",
    method = attr(object, "method"),
    description = attr(object, "description"),
    responses = object$responses,
    n_obs = object$n_obs,
    n_subjects = object$n_subjects,
    df = object$df,
    estimate = object$estimate,
    slope = object$slope,
    p_value = object$p_value,
    lwr = object$lwr,
    upr = object$upr,
    conf_level = object$conf_level,
    obs_per_subject_min = object$obs_per_subject_min %||% NA_integer_,
    obs_per_subject_max = object$obs_per_subject_max %||% NA_integer_,
    n_intercepts = object$n_subjects %||% NA_integer_,
    ci_method = ci_method,
    ci_width = if (all(is.finite(c(object$lwr, object$upr)))) object$upr - object$lwr else NA_real_,
    valid = isTRUE(object$valid)
  )
  if (!is.null(object$estimator)) out$estimator <- object$estimator
  if (!is.null(object$n_complete)) out$n_complete <- object$n_complete
  if (!is.null(object$weighted_ss_x)) out$weighted_ss_x <- object$weighted_ss_x
  if (!is.null(object$weighted_ss_e)) out$weighted_ss_e <- object$weighted_ss_e
  if (!is.null(object$n_boot)) out$n_boot <- object$n_boot
  if (!is.null(object$seed)) out$seed <- object$seed
  .mc_finalize_summary_list(out, class_name = "summary.rmcorr")
}

#' @rdname rmcorr_methods
#' @method print summary.rmcorr
#' @export
print.summary.rmcorr <- function(x, digits = 4, n = NULL, topn = NULL,
                                 max_vars = NULL, width = NULL,
                                 show_ci = NULL, ...) {
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )
  digest <- c(
    method = x$method,
    if (!is.null(x$estimator)) c(estimator = x$estimator),
    responses = sprintf("%s vs %s", x$responses[[1L]], x$responses[[2L]]),
    n_obs = x$n_obs,
    n_subjects = x$n_subjects,
    obs_per_subject = .mc_format_scalar_or_range(
      x$obs_per_subject_min,
      x$obs_per_subject_max,
      digits = digits,
      integer = TRUE
    ),
    df = format(signif(x$df, digits = digits)),
    estimate = format(signif(x$estimate, digits = digits)),
    slope = format(signif(x$slope, digits = digits)),
    p_value = format(signif(x$p_value, digits = digits)),
    if (identical(show_ci, "yes")) {
      c(
        interval = sprintf(
          "[%s, %s]",
          format(signif(x$lwr, digits = digits)),
          format(signif(x$upr, digits = digits))
        ),
        ci_level = sprintf("%g%%", 100 * x$conf_level),
        ci_method = x$ci_method,
        ci_width = format(signif(x$ci_width, digits = digits))
      )
    }
  )
  if (is.finite(x$n_intercepts) && x$n_intercepts > 0L) {
    digest <- c(digest, fitted_subjects = x$n_intercepts)
  }
  if (!is.null(x$n_complete) && is.finite(x$n_complete)) {
    digest <- c(digest, n_complete = x$n_complete)
  }
  if (!is.null(x$weighted_ss_x) && is.finite(x$weighted_ss_x)) {
    digest <- c(digest, weighted_ss_x = format(signif(x$weighted_ss_x, digits = digits)))
  }
  if (!is.null(x$weighted_ss_e) && is.finite(x$weighted_ss_e)) {
    digest <- c(digest, weighted_ss_e = format(signif(x$weighted_ss_e, digits = digits)))
  }
  if (!is.null(x$n_boot) && is.finite(x$n_boot)) {
    digest <- c(digest, n_boot = x$n_boot)
  }
  if (!isTRUE(x$valid)) {
    digest <- c(digest, valid = "no")
  }
  digest <- digest[!is.na(digest) & nzchar(digest)]
  .mc_print_named_digest(digest, header = "Repeated-measures correlation summary:")
  invisible(x)
}

#' @rdname rmcorr_methods
#' @method plot rmcorr
#' @export
plot.rmcorr <- function(x,
                        title = NULL,
                        point_alpha = 0.8,
                        line_width = 0.8,
                        show_legend = FALSE,
                        show_value = TRUE,
                        ...) {
  check_inherits(x, "rmcorr")
  check_bool(show_value, arg = "show_value")
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .mc_abort("Package {.pkg ggplot2} is required for plotting.")
  }
  payload <- .mc_rmcorr_pair_plot_payload(x)
  if (is.null(payload)) {
    .mc_abort(
      c(
        "The repeated-measures correlation fit does not retain plotting data.",
        "i" = "Refit with {.code keep_data = TRUE} to enable {.fn plot} for pairwise repeated-measures correlations."
      )
    )
  }
  if (!nrow(payload$data_long) || !isTRUE(x$valid)) {
    .mc_abort("The repeated-measures correlation fit is not valid for plotting.")
  }

  title <- title %||% sprintf(
    "Repeated-measures correlation: r = %.2f",
    x$r
  )

  p <- ggplot2::ggplot(
    payload$data_long,
    ggplot2::aes(
      x = .data$.response1,
      y = .data$.response2,
      colour = .data$.subject
    )
  ) +
    ggplot2::geom_point(alpha = point_alpha) +
    ggplot2::geom_line(
      data = payload$fitted,
      ggplot2::aes(x = .data$x, y = .data$y, colour = .data$.subject, group = .data$.subject),
      linewidth = line_width,
      inherit.aes = FALSE
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = if (show_legend) "right" else "none",
      ...
    ) +
    ggplot2::labs(
      title = title,
      x = x$responses[[1L]],
      y = x$responses[[2L]],
      colour = x$subject_name
    )

  p
}

#' @title Methods for rmcorr matrix objects
#' @description Print, summarise, and plot methods for repeated-measures
#'   correlation matrix objects of class \code{"rmcorr_matrix"} and
#'   \code{"summary.rmcorr_matrix"}.
#' @param x An object of class \code{"rmcorr_matrix"} or
#'   \code{"summary.rmcorr_matrix"}.
#' @param object An object of class \code{"rmcorr_matrix"}.
#' @param digits Number of significant digits to print.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param title Plot title for \code{plot.rmcorr_matrix()}.
#' @param low_color,high_color,mid_color Colours used for negative, positive,
#'   and midpoint values in the heatmap.
#' @param value_text_size Size of the overlaid numeric value labels in the
#'   heatmap.
#' @param show_value Logical; if \code{TRUE} (default), overlay numeric values
#'   on heatmap tiles when the plot type supports them.
#' @param ... Additional arguments passed to downstream methods.
#' @rdname rmcorr_matrix_methods
#' @method print rmcorr_matrix
#' @export
print.rmcorr_matrix <- function(x, digits = 4, n = NULL,
                                topn = NULL, max_vars = NULL,
                                width = NULL, show_ci = NULL, ...) {
  .mc_print_corr_matrix(
    x,
    header = "Repeated-measures correlation matrix",
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
}

#' @rdname rmcorr_matrix_methods
#' @method plot rmcorr_matrix
#' @export
plot.rmcorr_matrix <- function(x, title = "Repeated-measures correlation heatmap",
                               low_color = "indianred1",
                               high_color = "steelblue1",
                               mid_color = "white",
                               value_text_size = 4,
                               show_value = TRUE, ...) {
  .mc_plot_corr_matrix(
    x,
    class_name = "rmcorr_matrix",
    fill_name = "rmcorr",
    title = title,
    low_color = low_color,
    high_color = high_color,
    mid_color = mid_color,
    value_text_size = value_text_size,
    show_value = show_value,
    ...
  )
}

#' @rdname rmcorr_matrix_methods
#' @method summary rmcorr_matrix
#' @export
summary.rmcorr_matrix <- function(object, n = NULL, topn = NULL,
                                  max_vars = NULL, width = NULL,
                                  show_ci = NULL, ...) {
  check_inherits(object, "rmcorr_matrix")
  diag_attr <- attr(object, "diagnostics")
  m <- as.matrix(object)
  symmetric <- isTRUE(nrow(m) == ncol(m)) && isTRUE(isSymmetric(unclass(m)))
  vals <- if (symmetric && nrow(m) > 1L) {
    m[upper.tri(m, diag = FALSE)]
  } else {
    as.vector(m)
  }
  vals <- vals[is.finite(vals)]
  n_pairs <- if (symmetric) {
    stats::setNames(nrow(m) * (nrow(m) - 1L) / 2L, NULL)
  } else {
    stats::setNames(nrow(m) * ncol(m), NULL)
  }

  out <- list(
    class = class(object)[1L],
    method = attr(object, "method"),
    description = attr(object, "description"),
    estimator = diag_attr$estimator %||% "ancova",
    ci_method = diag_attr$ci_method %||% "fisher_z",
    n_variables = if (symmetric) nrow(m) else NA_integer_,
    n_pairs = as.integer(n_pairs),
    n_rows = nrow(m),
    n_cols = ncol(m),
    symmetric = symmetric,
    n_missing = sum(is.na(m)),
    estimate_min = if (length(vals)) min(vals) else NA_real_,
    estimate_max = if (length(vals)) max(vals) else NA_real_,
    header = "Repeated-measures correlation summary"
  )
  out$df_min <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "df")
    if (length(vals)) min(vals) else NA_real_
  }
  out$df_max <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "df")
    if (length(vals)) max(vals) else NA_real_
  }
  out$n_complete_min <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "n_complete")
    if (length(vals)) min(vals) else NA_real_
  }
  out$n_complete_max <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "n_complete")
    if (length(vals)) max(vals) else NA_real_
  }
  out$n_subjects_min <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "n_subjects")
    if (length(vals)) min(vals) else NA_real_
  }
  out$n_subjects_max <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "n_subjects")
    if (length(vals)) max(vals) else NA_real_
  }
  out$p_value_min <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "p_value")
    if (length(vals)) min(vals) else NA_real_
  }
  out$p_value_max <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "p_value")
    if (length(vals)) max(vals) else NA_real_
  }
  out$conf_level <- diag_attr$conf_level %||% NA_real_
  out$weighted_ss_x_min <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "weighted_ss_x")
    if (length(vals)) min(vals) else NA_real_
  }
  out$weighted_ss_x_max <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "weighted_ss_x")
    if (length(vals)) max(vals) else NA_real_
  }
  out$weighted_ss_e_min <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "weighted_ss_e")
    if (length(vals)) min(vals) else NA_real_
  }
  out$weighted_ss_e_max <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "weighted_ss_e")
    if (length(vals)) max(vals) else NA_real_
  }
  out$obs_per_subject_min <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "obs_per_subject_min")
    if (length(vals)) min(vals) else NA_real_
  }
  out$obs_per_subject_max <- {
    vals <- .mc_rmcorr_pick_diag_vals(diag_attr, object, "obs_per_subject_max")
    if (length(vals)) max(vals) else NA_real_
  }
  out$valid_rate <- {
    vv <- diag_attr$valid
    if (is.matrix(vv) && identical(dim(vv), dim(m))) {
      selector <- if (symmetric && nrow(m) > 1L) upper.tri(m, diag = FALSE) else matrix(TRUE, nrow(m), ncol(m))
      vals <- as.logical(vv[selector])
      vals <- vals[!is.na(vals)]
      if (length(vals)) mean(vals) else NA_real_
    } else {
      NA_real_
    }
  }
  out$top_results <- .mc_summary_top_pairs(object, digits = 4, topn = .mc_coalesce(topn, .mc_display_option("summary_topn", 5L)))
  .mc_finalize_summary_list(out, class_name = "summary.rmcorr_matrix")
}

#' @rdname rmcorr_matrix_methods
#' @method print summary.rmcorr_matrix
#' @export
print.summary.rmcorr_matrix <- function(x, digits = 4, n = NULL,
                                        topn = NULL, max_vars = NULL,
                                        width = NULL, show_ci = NULL, ...) {
  cfg <- .mc_resolve_display_args(
    context = "summary",
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci
  )
  digest <- c(
    method = x$method,
    estimator = x$estimator %||% "ancova",
    dimensions = sprintf("%d x %d", x$n_rows, x$n_cols),
    pairs = .mc_count_fmt(x$n_pairs),
    estimate = .mc_format_scalar_or_range(x$estimate_min, x$estimate_max, digits = digits)
  )
  if (!is.null(x$ci_method) && nzchar(x$ci_method)) {
    digest <- c(digest, ci_method = x$ci_method)
  }
  if (!is.na(x$n_variables)) digest <- c(digest, n_variables = x$n_variables)
  if (is.finite(x$conf_level)) digest <- c(digest, conf_level = format(signif(x$conf_level, digits = digits)))
  if (is.finite(x$n_complete_min) && is.finite(x$n_complete_max)) {
    digest <- c(digest, n_complete = .mc_format_scalar_or_range(x$n_complete_min, x$n_complete_max, digits = digits))
  }
  if (is.finite(x$df_min) && is.finite(x$df_max)) {
    digest <- c(digest, df = .mc_format_scalar_or_range(x$df_min, x$df_max, digits = digits))
  }
  if (is.finite(x$n_subjects_min) && is.finite(x$n_subjects_max)) {
    digest <- c(digest, n_subjects = .mc_format_scalar_or_range(x$n_subjects_min, x$n_subjects_max, digits = digits))
  }
  if (is.finite(x$p_value_min) && is.finite(x$p_value_max)) {
    digest <- c(digest, p_value = .mc_format_scalar_or_range(x$p_value_min, x$p_value_max, digits = digits))
  }
  if (is.finite(x$obs_per_subject_min) && is.finite(x$obs_per_subject_max)) {
    digest <- c(digest, obs_per_subject = .mc_format_scalar_or_range(x$obs_per_subject_min, x$obs_per_subject_max, digits = digits))
  }
  if (is.finite(x$weighted_ss_x_min) && is.finite(x$weighted_ss_x_max)) {
    digest <- c(digest, weighted_ss_x = .mc_format_scalar_or_range(x$weighted_ss_x_min, x$weighted_ss_x_max, digits = digits))
  }
  if (is.finite(x$weighted_ss_e_min) && is.finite(x$weighted_ss_e_max)) {
    digest <- c(digest, weighted_ss_e = .mc_format_scalar_or_range(x$weighted_ss_e_min, x$weighted_ss_e_max, digits = digits))
  }
  if (is.finite(x$valid_rate)) {
    digest <- c(digest, valid_rate = sprintf("%.1f%%", 100 * x$valid_rate))
  }
  if (isTRUE(x$n_missing > 0L)) {
    digest <- c(digest, missing = .mc_count_fmt(x$n_missing))
  }
  .mc_print_named_digest(digest, header = x$header %||% "Repeated-measures correlation summary")
  if (is.data.frame(x$top_results) && nrow(x$top_results)) {
    .mc_print_ranked_pairs_preview(
      x$top_results,
      header = "Strongest pairs by |estimate|",
      topn = cfg$topn,
      max_vars = cfg$max_vars,
      width = cfg$width,
      digits = digits,
      ci_digits = .mc_coalesce(attr(x, "ci_digits", exact = TRUE), digits),
      show_ci = cfg$show_ci,
      ...
    )
  }
  invisible(x)
}

print.summary_rmcorr <- print.summary.rmcorr
print.summary_rmcorr_matrix <- print.summary.rmcorr_matrix
