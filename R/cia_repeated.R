#' @title Repeated-measures coefficient of individual agreement
#'
#' @description
#' Computes pairwise repeated-measures coefficients of individual agreement
#' (CIA) from long-format matched repeated-measures data using the categorical
#' condition ANOVA formulation of Haber, Gao, and Barnhart (2010).
#'
#' @details
#' `cia_rm()` is for matched repeated measurements under conditions such as
#' raters, visits, laboratories, treatments, or time points. It is not a
#' technical-replicate estimator. If the same subject has true technical
#' replicates within each subject-method cell, use [cia()] instead.
#'
#' Let `Y_ijk` denote the measurement on subject `i`, with method `j`, under
#' condition `k`, and consider the model
#' \deqn{
#' Y_{ijk} = \mu + \alpha_i + \beta_j + \gamma_k +
#' (\alpha\beta)_{ij} + (\alpha\gamma)_{ik} + (\beta\gamma)_{jk} + e_{ijk}.
#' }
#' Here subject is random, method and time/condition are fixed,
#' subject-method and subject-time are random interactions, method-time is a
#' fixed interaction, and `e_ijk` is the residual.
#'
#' For each method pair and condition `k`, the repeated-measures CIA is
#' \deqn{
#' \psi_k = \frac{2\sigma_e^2}{d_k^2 + 2\sigma_{\alpha\beta}^2 + 2\sigma_e^2},
#' }
#' where `d_k` is the condition-specific mean difference between the two
#' methods, \eqn{\sigma_{\alpha\beta}^2} is the subject-method variance
#' component, and \eqn{\sigma_e^2} is the residual variance component.
#'
#' The function fits this estimator separately to every method pair. The
#' homogeneity of agreement across conditions is tested by the method-time
#' interaction,
#' \deqn{
#' F = \frac{MS_{\mathrm{method}\times\mathrm{time}}}{MS_{\mathrm{error}}}.
#' }
#' The returned `homogeneity_F` attribute stores this test statistic for each
#' method pair, and `homogeneity_p` stores the corresponding upper-tail
#' `F`-test p-value using degrees of freedom `df_method_time` and `df_error`.
#' Larger `homogeneity_F` values and smaller `homogeneity_p` values indicate
#' stronger evidence that agreement changes across conditions, meaning that the
#' condition-specific CIA curves should be interpreted directly rather than
#' relying on a single pooled/common coefficient. Conversely, a small
#' `homogeneity_F` and a non-small `homogeneity_p` indicate that the data do
#' not show strong evidence of method-by-condition heterogeneity, so a common
#' estimate may be a reasonable summary if it is scientifically meaningful.
#'
#' When `homogeneous = TRUE`, the function also reports a common or pooled CIA
#' for each method pair from the reduced model that pools the method-time sum of
#' squares into the residual term. That common estimate is meaningful only when
#' agreement is reasonably homogeneous across conditions.
#'
#' Confidence intervals can be computed by a delta-method normal approximation
#' or by a subject-level percentile bootstrap. The delta-method interval is the
#' default. For each method pair and condition `k`, let
#' \eqn{\hat\psi_k} be the ANOVA estimator, let \eqn{g_k} be its numerical
#' gradient with respect to the subject-level moment vector, and let
#' \eqn{\Sigma} be the empirical covariance matrix of that moment vector divided
#' by the number of subjects. The delta-method standard error is
#' \deqn{
#' \widehat{\mathrm{se}}(\hat\psi_k) =
#' \sqrt{\max\left(g_k^\top \Sigma g_k, 0\right)}.
#' }
#' The raw normal interval is
#' \deqn{
#' \hat\psi_k \pm z_{1-\alpha/2}\,\widehat{\mathrm{se}}(\hat\psi_k).
#' }
#' Under the bootstrap option, the interval is given by the empirical
#' percentile limits from subject-resampled estimates.
#'
#' With `ci_method = "jackknife"`, let \eqn{\hat\psi_{(i)}} be the unconstrained
#' estimate without subject \eqn{i}. The limits are
#' \deqn{
#' \log\hat\psi \pm t_{n-1,\,1-\alpha/2}
#' \sqrt{\frac{n - 1}{n}\sum_{i=1}^{n}
#' \bigl(\log\hat\psi_{(i)} - \overline{\log\hat\psi}\bigr)^2},
#' }
#' transformed back by the exponential. The limits use the unconstrained ratio
#' and are capped at one under `estimator = "vc_constrained"`. They need more
#' than three subjects and are missing when a ratio is not positive.
#'
#' The argument `estimator` controls whether the reported result is the literal
#' method-of-moments ratio or a bounded variance-component variant. Under
#' `estimator = "vc_constrained"`, the estimated subject-method variance
#' component is constrained to be non-negative before converting it back to CIA,
#' and the reported interval limits are also truncated to the CIA parameter
#' space,
#' \deqn{
#' \mathrm{lwr} = \max(0, \mathrm{lwr}_{\mathrm{raw}}), \qquad
#' \mathrm{upr} = \min(1, \mathrm{upr}_{\mathrm{raw}}).
#' }
#' This keeps the reported interval inside the CIA parameter space `[0, 1]`.
#' Use `estimator = "mom_unconstrained"` to inspect the literal raw
#' method-of-moments estimator and the corresponding unbounded interval on the
#' estimator scale.
#'
#' The function requires exactly one observation in every
#' subject-method-time cell. It therefore targets the balanced repeated-measures
#' ANOVA setting from the cited paper and returns an error otherwise.
#'
#' @param data A data frame in long format.
#' @param response Character scalar naming the numeric response column.
#' @param subject Character scalar naming the subject identifier column.
#' @param method Character scalar naming the method column. Required.
#' @param time Character scalar naming the repeated condition column. Required.
#' @param ci Logical; if \code{TRUE}, attach confidence intervals computed by
#'   the selected \code{ci_method}.
#' @param conf_level Confidence level used when \code{ci = TRUE}. Default is
#'   \code{0.95}.
#' @param n_threads Integer \eqn{\geq 1}. Accepted so that all estimators share
#'   this argument. The calculation runs on one thread. Defaults to
#'   \code{getOption("matrixCorr.threads", 1L)}.
#' @param estimator One of `"vc_constrained"` or `"mom_unconstrained"`.
#'   `"vc_constrained"` is the default bounded variance-component estimator. It
#'   constrains the estimated subject-method variance component to be
#'   non-negative before converting it back to CIA. `"mom_unconstrained"` is
#'   the raw method-of-moments CIA ratio and may exceed 1.
#' @param ci_method One of `"delta"`, `"bootstrap"`, `"none"`, or `"jackknife"`.
#'   The delta method is the default when `ci = TRUE`. `"jackknife"` gives wider
#'   intervals that are closer to the nominal coverage with few subjects.
#' @param verbose Logical; if `TRUE`, emit progress messages for CI work.
#' @param digits Integer; number of decimal places stored on the result and
#'   used when it is printed.
#' @param use_message Kept for compatibility and has no effect. Verbose
#'   output always uses \pkg{cli} messages.
#' @param homogeneous Logical; if `TRUE`, also compute the pooled/common CIA
#'   from the reduced model without method-time interaction.
#' @param n_boot Number of subject-bootstrap resamples when `ci = TRUE`.
#' @param seed Optional positive integer seed for reproducible bootstrap
#'   resampling.
#' @param ... Unused.
#'
#' @return
#' If `ci = FALSE`, the result is a list of class `c("cia_rm", "cia")`.
#' If `ci = TRUE`, the result is a list of class
#' `c("cia_rm", "cia_ci", "cia")`.
#'
#' The main components are listed below.
#' \itemize{
#'   \item `est`: condition-specific pairwise CIA estimates.
#'   \item `common`: pairwise overall summary CIA estimates from the reduced
#'   homogeneous model.
#'   \item `condition`: the ordered condition/time labels used in the output.
#'   \item `se`: standard errors for `est` when `ci = TRUE`.
#'   \item `lwr.ci` and `upr.ci`: lower and upper confidence limits for `est`
#'   when `ci = TRUE`.
#'   \item `common.se`: standard errors for `common` when `ci = TRUE`.
#'   \item `common.lwr.ci` and `common.upr.ci`: lower and upper confidence
#'   limits for `common` when `ci = TRUE`.
#' }
#'
#' When there are three or more methods, additional overall multi-method
#' components are returned:
#' \itemize{
#'   \item `overall`: condition-specific overall CIA across all methods.
#'   \item `overall.common`: the overall summary CIA across all methods when
#'   `homogeneous = TRUE`.
#'   \item `overall.se`: standard errors for `overall` when `ci = TRUE`.
#'   \item `overall.lwr.ci` and `overall.upr.ci`: lower and upper confidence
#'   limits for `overall` when `ci = TRUE`.
#'   \item `overall.common.se`: standard errors for `overall.common` when
#'   `ci = TRUE`.
#'   \item `overall.common.lwr.ci` and `overall.common.upr.ci`: lower and upper
#'   confidence limits for `overall.common` when `ci = TRUE`.
#' }
#'
#' The object carries pairwise ANOVA diagnostics as attributes, including
#' `sigma2_error`, `sigma2_subject_method`, `repeatability`,
#' `homogeneity_F`, `homogeneity_p`, `df_method_time`, `df_error`,
#' `n_obs`, `n_subjects`, `n_methods`, `n_times`, `time_levels`, and
#' `method_levels`. Here `homogeneity_F` is the method-time interaction test
#' statistic for each method pair, and `homogeneity_p` is the corresponding
#' p-value for the null hypothesis of homogeneous agreement across conditions.
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [ccc_rm_reml()], [icc_rm_reml()], and [cia()].
#'
#' @references
#' Haber M, Gao J, Barnhart HX. (2010). Evaluation of agreement between
#' measurement methods from data with matched repeated measurements via the
#' coefficient of individual agreement. \emph{Journal of Data Science}, 8(3),
#' 457-469.
#' \doi{10.6339/JDS.2010.08(3).619}
#'
#' Barnhart HX, Kosinski AS, Haber MJ. (2007). Assessing individual agreement.
#' \emph{Journal of Biopharmaceutical Statistics}, 17(4), 697-719.
#' \doi{10.1080/10543400701329489}
#'
#' @examples
#' # Bland and Altman (1986): two peak-flow readings per meter per person (L/min).
#' path <- system.file("extdata", "peak-flow.csv", package = "matrixCorr")
#' flow <- utils::read.csv(path)
#' # Compare disagreement between meters with variation across readings.
#' fit <- cia_rm(flow, response = "flow", subject = "subject",
#'               method = "meter", time = "reading", ci = TRUE)
#' print(fit)
#' summary(fit)
#' estimate(fit)
#' tidy(fit)
#' confint(fit)
#'
#' ## Agreement at each of five visits
#' set.seed(2)
#' dat_time <- expand.grid(
#'   id = factor(sprintf("s%02d", 1:10)),
#'   method = factor(c("Assay_A", "Assay_B", "Assay_C", "Assay_D")),
#'   time = factor(
#'     c("baseline", "week2", "month1", "month2", "month3"),
#'     levels = c("baseline", "week2", "month1", "month2", "month3")
#'   ),
#'   KEEP.OUT.ATTRS = FALSE
#' )
#' subj_eff <- rnorm(nlevels(dat_time$id), sd = 0.9)[dat_time$id]
#' method_shift <- c(
#'   Assay_A = 0, Assay_B = 0.20, Assay_C = -0.10, Assay_D = 0.35
#' )[dat_time$method]
#' time_shift <- c(
#'   baseline = 0, week2 = 0.10, month1 = 0.22, month2 = 0.32, month3 = 0.42
#' )[dat_time$time]
#' interaction_shift <-
#'   ifelse(dat_time$method == "Assay_B" & dat_time$time == "month3", 0.10, 0) +
#'   ifelse(dat_time$method == "Assay_D" & dat_time$time == "month2", -0.08, 0)
#' dat_time$y <- subj_eff + method_shift + time_shift +
#'   interaction_shift + rnorm(nrow(dat_time), sd = 0.30)
#'
#' fit_time <- cia_rm(
#'   dat_time,
#'   response = "y",
#'   subject = "id",
#'   method = "method",
#'   time = "time",
#'   ci = TRUE
#' )
#' print(fit_time)
#' plot(fit_time)
#'
#' ## Agreement over 15 days
#' set.seed(3)
#' dat_days <- expand.grid(
#'   id = factor(sprintf("s%02d", 1:12)),
#'   method = factor(c("Sensor_A", "Sensor_B", "Sensor_C")),
#'   time = 1:15,
#'   KEEP.OUT.ATTRS = FALSE
#' )
#' subj_eff <- rnorm(nlevels(dat_days$id), sd = 0.8)[dat_days$id]
#' method_shift <- c(Sensor_A = 0, Sensor_B = 0.15, Sensor_C = -0.08)[dat_days$method]
#' day_trend <- 0.05 * dat_days$time
#' interaction_shift <- ifelse(dat_days$method == "Sensor_B", 0.01 * dat_days$time, 0) +
#'   ifelse(dat_days$method == "Sensor_C", -0.005 * dat_days$time, 0)
#' dat_days$y <- subj_eff + method_shift + day_trend +
#'   interaction_shift + rnorm(nrow(dat_days), sd = 0.22)
#'
#' fit_days <- cia_rm(
#'   dat_days,
#'   response = "y",
#'   subject = "id",
#'   method = "method",
#'   time = "time",
#'   ci = TRUE
#' )
#' plot(fit_days, facet_by_pair = TRUE)
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fit_time)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
cia_rm <- function(data,
                   response,
                   subject,
                   method = NULL,
                   time = NULL,
                   ci = FALSE,
                   conf_level = 0.95,
                   n_threads = getOption("matrixCorr.threads", 1L),
                   estimator = c("vc_constrained", "mom_unconstrained"),
                   ci_method = c("delta", "bootstrap", "none", "jackknife"),
                   verbose = FALSE,
                   digits = 4,
                   use_message = TRUE,
                   homogeneous = FALSE,
                   n_boot = 1000L,
                   seed = NULL,
                   ...) {
  renamed_args <- .mc_take_renamed_args("cia_rm", list(...), given = c(if (!missing(ci_method)) "ci_method", if (!missing(n_boot)) "n_boot"))
  if ("ci_method" %in% names(renamed_args$values)) ci_method <- renamed_args$values$ci_method
  if ("n_boot" %in% names(renamed_args$values)) n_boot <- renamed_args$values$n_boot
  estimator <- .mc_match_arg(estimator)
  ci_method <- .mc_match_arg(ci_method)
  check_bool(ci, arg = "ci")
  check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  check_bool(verbose, arg = "verbose")
  digits <- check_scalar_int_pos(digits, arg = "digits")
  check_bool(use_message, arg = "use_message")
  check_bool(homogeneous, arg = "homogeneous")
  n_boot <- check_scalar_int_pos(n_boot, arg = "n_boot")
  if (n_boot < 2L) {
    abort_bad_arg("n_boot", message = "must be >= 2.")
  }
  if (!is.null(seed)) {
    seed <- check_scalar_int_pos(seed, arg = "seed")
  }
  if (is.null(method)) {
    abort_bad_arg("method", message = "must be supplied.")
  }
  if (is.null(time)) {
    abort_bad_arg("time", message = "must be supplied.")
  }
  if (isTRUE(ci) && identical(ci_method, "none")) {
    abort_bad_arg("ci_method", message = "must not be {.val none} when {.arg ci} is TRUE.")
  }
  if (!isTRUE(ci)) {
    ci_method <- "none"
  }

  prep <- .mc_cia_rm_prepare(
    data = data,
    response = response,
    subject = subject,
    method = method,
    time = time
  )

  raw <- cia_rm_anova_cpp(
    y = prep$y,
    subject = prep$subject_code,
    method = prep$method_code,
    time = prep$time_code,
    n_subjects = prep$n_subjects,
    n_methods = prep$n_methods,
    n_times = prep$n_times,
    homogeneous = homogeneous,
    constrain_vc = identical(estimator, "vc_constrained"),
    n_threads = n_threads
  )

  out <- .mc_cia_rm_build_object(
    prep = prep,
    raw = raw,
    ci = ci,
    conf_level = conf_level,
    homogeneous = homogeneous,
    digits = digits
  )
  attr(out, "estimator") <- estimator

  if (!isTRUE(ci)) {
    return(out)
  }

  if (isTRUE(verbose)) {
    cli::cli_inform(
      "Computing {if (identical(ci_method, 'delta')) 'delta-method' else ci_method} confidence intervals for repeated-measures CIA."
    )
  }

  if (ci_method %in% c("delta", "jackknife")) {
    limits <- if (identical(ci_method, "delta")) .mc_cia_rm_delta else .mc_cia_rm_jackknife
    delta <- limits(
      prep = prep,
      raw = raw,
      conf_level = conf_level,
      homogeneous = homogeneous,
      estimator = estimator,
      n_threads = n_threads
    )
    out$se <- delta$se
    out$lwr.ci <- delta$lwr
    out$upr.ci <- delta$upr
    out$common.se <- delta$common_se
    out$common.lwr.ci <- delta$common_lwr
    out$common.upr.ci <- delta$common_upr
    if (prep$n_methods >= 3L) {
      out$overall.se <- delta$overall_se
      out$overall.lwr.ci <- delta$overall_lwr
      out$overall.upr.ci <- delta$overall_upr
      out$overall.common.se <- delta$overall_common_se
      out$overall.common.lwr.ci <- delta$overall_common_lwr
      out$overall.common.upr.ci <- delta$overall_common_upr
    }
    attr(out, "ci.method") <- if (identical(ci_method, "delta")) "delta_normal" else "jackknife_log"
    attr(out, "estimator") <- estimator
  } else if (identical(ci_method, "bootstrap")) {
    boot <- .mc_cia_rm_bootstrap(
      prep = prep,
      homogeneous = homogeneous,
      B = n_boot,
      conf_level = conf_level,
      seed = seed,
      n_threads = n_threads,
      estimator = estimator
    )
    out$lwr.ci <- boot$lwr
    out$upr.ci <- boot$upr
    out$common.lwr.ci <- boot$common_lwr
    out$common.upr.ci <- boot$common_upr
    if (prep$n_methods >= 3L) {
      out$overall.lwr.ci <- boot$overall_lwr
      out$overall.upr.ci <- boot$overall_upr
      out$overall.common.lwr.ci <- boot$overall_common_lwr
      out$overall.common.upr.ci <- boot$overall_common_upr
    }
    attr(out, "ci.method") <- "subject_bootstrap_percentile"
    attr(out, "estimator") <- estimator
    attr(out, "bootstrap") <- boot[c("n_successful", "B")]
  }

  out
}

.mc_cia_rm_prepare <- function(data, response, subject, method, time) {
  df <- as.data.frame(data)
  cols <- c(response, subject, method, time)
  names(cols) <- c("response", "subject", "method", "time")
  for (nm in names(cols)) {
    check_scalar_character(cols[[nm]], arg = nm)
  }
  check_required_cols(df, unname(cols), df_arg = "data")

  df <- df[, unname(cols), drop = FALSE]
  names(df) <- names(cols)
  time_raw <- df$time

  df$response <- suppressWarnings(as.numeric(df$response))
  if (any(!is.finite(df$response))) {
    abort_bad_arg("response", message = "must contain only finite numeric values.")
  }
  if (anyNA(df$subject) || anyNA(df$method) || anyNA(df$time)) {
    abort_bad_arg("data", message = "must not contain missing values in subject, method, or time.")
  }

  df$subject <- .mc_used_factor(df$subject)
  df$method <- .mc_used_factor(df$method)
  df$time <- .mc_used_factor(df$time)
  time_meta <- .mc_cia_rm_time_meta(time_raw = time_raw, time_factor = df$time)

  if (nlevels(df$method) < 2L) {
    abort_bad_arg("method", message = "must retain at least two method levels.")
  }
  if (nlevels(df$time) < 2L) {
    abort_bad_arg("time", message = "must retain at least two time/condition levels.")
  }
  if (nlevels(df$subject) < 2L) {
    abort_bad_arg("subject", message = "must retain at least two subjects.")
  }

  counts <- stats::xtabs(~ subject + method + time, data = df)
  if (any(counts != 1L)) {
    abort_bad_arg(
      "data",
      message = paste(
        "cia_rm() currently implements the balanced categorical repeated-measures ANOVA estimator;",
        "each subject-method-time cell must contain exactly one observation."
      )
    )
  }

  ord <- order(df$subject, df$method, df$time)
  df <- df[ord, , drop = FALSE]
  rownames(df) <- NULL

  subject_levels <- levels(df$subject)
  method_levels <- levels(df$method)
  time_levels <- levels(df$time)
  subject_code <- as.integer(df$subject)
  method_code <- as.integer(df$method)
  time_code <- as.integer(df$time)
  subject_rows <- split(seq_len(nrow(df)), subject_code)

  list(
    data = df,
    y = df$response,
    subject_code = subject_code,
    method_code = method_code,
    time_code = time_code,
    subject_levels = subject_levels,
    method_levels = method_levels,
    time_levels = time_levels,
    n_subjects = length(subject_levels),
    n_methods = length(method_levels),
    n_times = length(time_levels),
    n_obs = nrow(df),
    subject_rows = subject_rows,
    rows_per_subject = length(method_levels) * length(time_levels),
    time_var = cols[["time"]],
    time_scale = time_meta$scale,
    time_plot_values = time_meta$values
  )
}

.mc_cia_rm_time_meta <- function(time_raw, time_factor) {
  time_levels <- levels(time_factor)
  level_index <- match(time_levels, as.character(time_factor))
  raw_levels <- time_raw[level_index]
  scale <- "categorical"
  values <- as.character(time_levels)

  if (inherits(raw_levels, "Date")) {
    scale <- "continuous"
    values <- as.Date(raw_levels)
  } else if (inherits(raw_levels, c("POSIXct", "POSIXlt"))) {
    scale <- "continuous"
    values <- as.POSIXct(raw_levels)
  } else if (is.numeric(time_raw) || is.integer(time_raw)) {
    scale <- "continuous"
    values <- as.numeric(raw_levels)
  } else {
    num_vals <- suppressWarnings(as.numeric(as.character(time_levels)))
    if (all(is.finite(num_vals))) {
      scale <- "continuous"
      values <- num_vals
    } else {
      date_vals <- tryCatch(
        suppressWarnings(as.Date(as.character(time_levels))),
        error = function(...) rep(as.Date(NA), length(time_levels))
      )
      if (all(!is.na(date_vals))) {
        scale <- "continuous"
        values <- date_vals
      }
    }
  }

  list(scale = scale, values = values)
}

.mc_cia_rm_array <- function(x, method_levels, time_levels) {
  arr <- array(
    as.numeric(x),
    dim = c(length(method_levels), length(method_levels), length(time_levels)),
    dimnames = list(method_levels, method_levels, time_levels)
  )
  arr
}

.mc_cia_rm_matrix <- function(x, method_levels) {
  mat <- as.matrix(x)
  dimnames(mat) <- .mc_square_dimnames(method_levels)
  mat
}

.mc_cia_rm_build_object <- function(prep, raw, ci, conf_level, homogeneous, digits) {
  est <- .mc_cia_rm_array(raw$est, prep$method_levels, prep$time_levels)
  common <- .mc_cia_rm_matrix(raw$common, prep$method_levels)
  common_sigma2_error <- .mc_cia_rm_matrix(raw$common_sigma2_error, prep$method_levels)
  common_sigma2_subject_method <- .mc_cia_rm_matrix(raw$common_sigma2_subject_method, prep$method_levels)
  common_repeatability <- .mc_cia_rm_matrix(raw$common_repeatability, prep$method_levels)
  has_overall <- prep$n_methods >= 3L
  overall <- if (has_overall) stats::setNames(as.numeric(raw$overall), prep$time_levels) else NULL
  overall_common <- if (has_overall) {
    if (isTRUE(homogeneous)) as.numeric(raw$overall_common) else NA_real_
  } else {
    NULL
  }

  if (!isTRUE(homogeneous)) {
    common[row(common) != col(common)] <- NA_real_
    common_sigma2_error[row(common_sigma2_error) != col(common_sigma2_error)] <- NA_real_
    common_sigma2_subject_method[row(common_sigma2_subject_method) != col(common_sigma2_subject_method)] <- NA_real_
    common_repeatability[row(common_repeatability) != col(common_repeatability)] <- NA_real_
  }

  out <- if (isTRUE(ci)) {
    structure(
      list(
        est = est,
        se = array(NA_real_, dim = dim(est), dimnames = dimnames(est)),
        lwr.ci = array(NA_real_, dim = dim(est), dimnames = dimnames(est)),
        upr.ci = array(NA_real_, dim = dim(est), dimnames = dimnames(est)),
        common = common,
        common.se = matrix(NA_real_, nrow = prep$n_methods, ncol = prep$n_methods, dimnames = .mc_square_dimnames(prep$method_levels)),
        common.lwr.ci = matrix(NA_real_, nrow = prep$n_methods, ncol = prep$n_methods, dimnames = .mc_square_dimnames(prep$method_levels)),
        common.upr.ci = matrix(NA_real_, nrow = prep$n_methods, ncol = prep$n_methods, dimnames = .mc_square_dimnames(prep$method_levels)),
        condition = prep$time_levels
      ),
      class = c("cia_rm", "cia_ci", "cia")
    )
  } else {
    structure(
      list(
        est = est,
        common = common,
        condition = prep$time_levels
      ),
      class = c("cia_rm", "cia")
    )
  }

  if (has_overall) {
    out$overall <- overall
    out$overall.common <- overall_common
    if (isTRUE(ci)) {
      out$overall.se <- stats::setNames(rep(NA_real_, prep$n_times), prep$time_levels)
      out$overall.lwr.ci <- stats::setNames(rep(NA_real_, prep$n_times), prep$time_levels)
      out$overall.upr.ci <- stats::setNames(rep(NA_real_, prep$n_times), prep$time_levels)
      out$overall.common.se <- NA_real_
      out$overall.common.lwr.ci <- NA_real_
      out$overall.common.upr.ci <- NA_real_
    }
  }

  attr(out, "method") <- "Repeated-measures coefficient of individual agreement"
  attr(out, "description") <- "Pairwise repeated-measures CIA from categorical-condition ANOVA"
  attr(out, "package") <- "matrixCorr"
  if (isTRUE(ci)) attr(out, "conf.level") <- conf_level
  attr(out, "sigma2_error") <- .mc_cia_rm_matrix(raw$sigma2_error, prep$method_levels)
  attr(out, "sigma2_subject_method") <- .mc_cia_rm_matrix(raw$sigma2_subject_method, prep$method_levels)
  attr(out, "repeatability") <- .mc_cia_rm_matrix(raw$repeatability, prep$method_levels)
  attr(out, "method_time_diff") <- .mc_cia_rm_array(raw$method_time_diff, prep$method_levels, prep$time_levels)
  attr(out, "ms_subject_method") <- .mc_cia_rm_matrix(raw$ms_subject_method, prep$method_levels)
  attr(out, "ms_method_time") <- .mc_cia_rm_matrix(raw$ms_method_time, prep$method_levels)
  attr(out, "ms_error") <- .mc_cia_rm_matrix(raw$ms_error, prep$method_levels)
  attr(out, "ss_subject_method") <- .mc_cia_rm_matrix(raw$ss_subject_method, prep$method_levels)
  attr(out, "ss_method_time") <- .mc_cia_rm_matrix(raw$ss_method_time, prep$method_levels)
  attr(out, "ss_error") <- .mc_cia_rm_matrix(raw$ss_error, prep$method_levels)
  attr(out, "df_subject_method") <- .mc_cia_rm_matrix(raw$df_subject_method, prep$method_levels)
  attr(out, "df_method_time") <- .mc_cia_rm_matrix(raw$df_method_time, prep$method_levels)
  attr(out, "df_error") <- .mc_cia_rm_matrix(raw$df_error, prep$method_levels)
  attr(out, "homogeneity_F") <- .mc_cia_rm_matrix(raw$homogeneity_F, prep$method_levels)
  attr(out, "homogeneity_p") <- .mc_cia_rm_matrix(raw$homogeneity_p, prep$method_levels)
  attr(out, "common_sigma2_error") <- common_sigma2_error
  attr(out, "common_sigma2_subject_method") <- common_sigma2_subject_method
  attr(out, "common_repeatability") <- common_repeatability
  attr(out, "overall_sigma2_error") <- if (has_overall) as.numeric(raw$overall_sigma2_error) else NULL
  attr(out, "overall_sigma2_subject_method") <- if (has_overall) as.numeric(raw$overall_sigma2_subject_method) else NULL
  attr(out, "overall_repeatability") <- if (has_overall) as.numeric(raw$overall_repeatability) else NULL
  attr(out, "overall_homogeneity_F") <- if (has_overall) as.numeric(raw$overall_homogeneity_F) else NULL
  attr(out, "overall_homogeneity_p") <- if (has_overall) as.numeric(raw$overall_homogeneity_p) else NULL
  attr(out, "overall_df_subject_method") <- if (has_overall) as.numeric(raw$overall_df_subject_method) else NULL
  attr(out, "overall_df_method_time") <- if (has_overall) as.numeric(raw$overall_df_method_time) else NULL
  attr(out, "overall_df_error") <- if (has_overall) as.numeric(raw$overall_df_error) else NULL
  attr(out, "overall_common_sigma2_error") <- if (has_overall) {
    if (isTRUE(homogeneous)) as.numeric(raw$overall_common_sigma2_error) else NA_real_
  } else {
    NULL
  }
  attr(out, "overall_common_sigma2_subject_method") <- if (has_overall) {
    if (isTRUE(homogeneous)) as.numeric(raw$overall_common_sigma2_subject_method) else NA_real_
  } else {
    NULL
  }
  attr(out, "overall_common_repeatability") <- if (has_overall) {
    if (isTRUE(homogeneous)) as.numeric(raw$overall_common_repeatability) else NA_real_
  } else {
    NULL
  }
  attr(out, "n_obs") <- prep$n_obs
  attr(out, "n_subjects") <- prep$n_subjects
  attr(out, "n_methods") <- prep$n_methods
  attr(out, "n_times") <- prep$n_times
  attr(out, "time_levels") <- prep$time_levels
  attr(out, "time_var") <- prep$time_var
  attr(out, "time_scale") <- prep$time_scale
  attr(out, "time_plot_values") <- prep$time_plot_values
  attr(out, "method_levels") <- prep$method_levels
  attr(out, "homogeneous") <- homogeneous
  attr(out, "digits") <- digits
  out
}

.mc_cia_rm_apply_bounds <- function(lwr, upr, estimator) {
  if (identical(estimator, "vc_constrained")) {
    lwr <- pmax(0, lwr)
    upr <- pmin(1, upr)
  }
  list(lwr = lwr, upr = upr)
}

.mc_cia_rm_jackknife <- function(prep, raw, conf_level, homogeneous, estimator, n_threads = 1L) {
  # The unconstrained ratios keep the limits informative when a constrained
  # estimate sits at one.
  fit <- function(keep) {
    rows <- unlist(prep$subject_rows[keep], use.names = FALSE)
    out <- cia_rm_anova_cpp(
      y = prep$y[rows],
      subject = rep(seq_along(keep), each = prep$rows_per_subject),
      method = prep$method_code[rows],
      time = prep$time_code[rows],
      n_subjects = length(keep),
      n_methods = prep$n_methods,
      n_times = prep$n_times,
      homogeneous = homogeneous,
      constrain_vc = FALSE,
      n_threads = n_threads
    )
    parts <- lapply(out[c("est", "common", "overall", "overall_common")], as.numeric)
    unlist(parts, use.names = FALSE)
  }
  everyone <- seq_len(prep$n_subjects)
  full <- fit(everyone)
  # The ANOVA needs at least two subjects after one is removed.
  without <- if (prep$n_subjects > 3L) {
    t(vapply(everyone, function(i) fit(everyone[-i]), full))
  } else {
    matrix(NA_real_, prep$n_subjects, length(full))
  }
  limits <- .mc_cia_jackknife(full, without, prep$n_subjects, conf_level, estimator)

  sizes <- c(
    est = prep$n_methods^2 * prep$n_times, common = prep$n_methods^2,
    overall = length(raw$overall), overall_common = length(raw$overall_common)
  )
  part <- rep(names(sizes), sizes)
  shape <- function(values) {
    values <- split(values, factor(part, names(sizes)))
    list(
      est = .mc_cia_rm_array(values$est, prep$method_levels, prep$time_levels),
      common = .mc_cia_rm_matrix(matrix(values$common, prep$n_methods), prep$method_levels),
      overall = if (prep$n_methods >= 3L) stats::setNames(values$overall, prep$time_levels),
      overall_common = if (prep$n_methods >= 3L) values$overall_common
    )
  }
  se <- shape(limits$se)
  lwr <- shape(limits$lwr)
  upr <- shape(limits$upr)
  list(
    se = se$est, lwr = lwr$est, upr = upr$est,
    common_se = se$common, common_lwr = lwr$common, common_upr = upr$common,
    overall_se = se$overall, overall_lwr = lwr$overall, overall_upr = upr$overall,
    overall_common_se = se$overall_common, overall_common_lwr = lwr$overall_common,
    overall_common_upr = upr$overall_common
  )
}

.mc_cia_rm_delta <- function(prep, raw, conf_level, homogeneous, estimator, n_threads = 1L) {
  delta_raw <- cia_rm_delta_cpp(
    y = prep$y,
    subject = prep$subject_code,
    method = prep$method_code,
    time = prep$time_code,
    n_subjects = prep$n_subjects,
    n_methods = prep$n_methods,
    n_times = prep$n_times,
    homogeneous = homogeneous,
    constrain_vc = identical(estimator, "vc_constrained"),
    conf_level = conf_level,
    n_threads = n_threads
  )

  out <- list(
    se = .mc_cia_rm_array(delta_raw$se, prep$method_levels, prep$time_levels),
    lwr = .mc_cia_rm_array(delta_raw$lwr, prep$method_levels, prep$time_levels),
    upr = .mc_cia_rm_array(delta_raw$upr, prep$method_levels, prep$time_levels),
    common_se = .mc_cia_rm_matrix(delta_raw$common_se, prep$method_levels),
    common_lwr = .mc_cia_rm_matrix(delta_raw$common_lwr, prep$method_levels),
    common_upr = .mc_cia_rm_matrix(delta_raw$common_upr, prep$method_levels),
    overall_se = NULL,
    overall_lwr = NULL,
    overall_upr = NULL,
    overall_common_se = NULL,
    overall_common_lwr = NULL,
    overall_common_upr = NULL
  )

  if (prep$n_methods >= 3L) {
    out$overall_se <- stats::setNames(as.numeric(delta_raw$overall_se), prep$time_levels)
    out$overall_lwr <- stats::setNames(as.numeric(delta_raw$overall_lwr), prep$time_levels)
    out$overall_upr <- stats::setNames(as.numeric(delta_raw$overall_upr), prep$time_levels)
    out$overall_common_se <- as.numeric(delta_raw$overall_common_se)
    out$overall_common_lwr <- as.numeric(delta_raw$overall_common_lwr)
    out$overall_common_upr <- as.numeric(delta_raw$overall_common_upr)
  }

  out
}

.mc_cia_rm_bootstrap <- function(prep, homogeneous, B, conf_level, seed = NULL, n_threads = 1L, estimator = "vc_constrained") {
  .mc_eval_with_seed(seed, {
    alpha <- (1 - conf_level) / 2
    pair_idx <- which(upper.tri(matrix(FALSE, prep$n_methods, prep$n_methods)), arr.ind = TRUE)
    n_pairs <- nrow(pair_idx)
    pair_time_linear <- as.vector(vapply(seq_len(prep$n_times), function(k) {
      pair_idx[, 1L] + (pair_idx[, 2L] - 1L) * prep$n_methods +
        (k - 1L) * prep$n_methods * prep$n_methods
    }, numeric(n_pairs)))
    common_linear <- pair_idx[, 1L] + (pair_idx[, 2L] - 1L) * prep$n_methods
    pair_est_boot <- matrix(NA_real_, nrow = B, ncol = n_pairs * prep$n_times)
    pair_common_boot <- matrix(NA_real_, nrow = B, ncol = n_pairs)
    overall_arr <- if (prep$n_methods >= 3L) {
      matrix(NA_real_, nrow = prep$n_times, ncol = B)
    } else {
      NULL
    }
    overall_common_arr <- if (prep$n_methods >= 3L) rep(NA_real_, B) else NULL
    subject_code <- rep(seq_len(prep$n_subjects), each = prep$rows_per_subject)

    for (b in seq_len(B)) {
      sampled <- sample.int(prep$n_subjects, size = prep$n_subjects, replace = TRUE)
      boot_rows <- integer(prep$n_obs)
      pos <- 1L
      for (i in seq_along(sampled)) {
        idx <- prep$subject_rows[[sampled[[i]]]]
        rng <- pos:(pos + length(idx) - 1L)
        boot_rows[rng] <- idx
        pos <- pos + length(idx)
      }

      y <- prep$y[boot_rows]
      method_code <- prep$method_code[boot_rows]
      time_code <- prep$time_code[boot_rows]

      boot_raw <- tryCatch(
        cia_rm_anova_cpp(
          y = y,
          subject = subject_code,
          method = method_code,
          time = time_code,
          n_subjects = prep$n_subjects,
          n_methods = prep$n_methods,
          n_times = prep$n_times,
          homogeneous = homogeneous,
          constrain_vc = identical(estimator, "vc_constrained"),
          n_threads = n_threads
        ),
        error = function(...) NULL
      )
      if (is.null(boot_raw)) {
        next
      }
      pair_est_boot[b, ] <- as.numeric(boot_raw$est)[pair_time_linear]
      pair_common_boot[b, ] <- as.numeric(boot_raw$common)[common_linear]
      if (prep$n_methods >= 3L) {
        overall_arr[, b] <- as.numeric(boot_raw$overall)
        overall_common_arr[[b]] <- as.numeric(boot_raw$overall_common)
      }
    }

    lwr <- array(NA_real_, dim = c(prep$n_methods, prep$n_methods, prep$n_times), dimnames = list(prep$method_levels, prep$method_levels, prep$time_levels))
    upr <- lwr
    common_lwr <- matrix(NA_real_, prep$n_methods, prep$n_methods, dimnames = .mc_square_dimnames(prep$method_levels))
    common_upr <- common_lwr
    overall_lwr <- if (prep$n_methods >= 3L) stats::setNames(rep(NA_real_, prep$n_times), prep$time_levels) else NULL
    overall_upr <- if (prep$n_methods >= 3L) stats::setNames(rep(NA_real_, prep$n_times), prep$time_levels) else NULL
    overall_common_lwr <- if (prep$n_methods >= 3L) NA_real_ else NULL
    overall_common_upr <- if (prep$n_methods >= 3L) NA_real_ else NULL
    for (k in seq_len(prep$n_times)) {
      diag(lwr[, , k]) <- 1
      diag(upr[, , k]) <- 1
    }
    diag(common_lwr) <- 1
    diag(common_upr) <- 1

    for (p in seq_len(n_pairs)) {
      i <- pair_idx[p, 1L]
      j <- pair_idx[p, 2L]
      for (k in seq_len(prep$n_times)) {
        col <- p + (k - 1L) * n_pairs
        vals <- pair_est_boot[, col]
        ok <- is.finite(vals)
        if (sum(ok) >= 2L) {
          qs <- stats::quantile(vals[ok], probs = c(alpha, 1 - alpha), names = FALSE, type = 6, na.rm = TRUE)
          bounded <- .mc_cia_rm_apply_bounds(as.numeric(qs[[1L]]), as.numeric(qs[[2L]]), estimator)
          lwr[i, j, k] <- bounded$lwr
          lwr[j, i, k] <- bounded$lwr
          upr[i, j, k] <- bounded$upr
          upr[j, i, k] <- bounded$upr
        }
      }
      vals_common <- pair_common_boot[, p]
      ok_common <- is.finite(vals_common)
      if (sum(ok_common) >= 2L) {
        qs <- stats::quantile(vals_common[ok_common], probs = c(alpha, 1 - alpha), names = FALSE, type = 6, na.rm = TRUE)
        bounded_common <- .mc_cia_rm_apply_bounds(as.numeric(qs[[1L]]), as.numeric(qs[[2L]]), estimator)
        common_lwr[i, j] <- bounded_common$lwr
        common_lwr[j, i] <- bounded_common$lwr
        common_upr[i, j] <- bounded_common$upr
        common_upr[j, i] <- bounded_common$upr
      }
    }

    if (prep$n_methods >= 3L) {
      for (k in seq_len(prep$n_times)) {
        vals <- overall_arr[k, ]
        ok <- is.finite(vals)
        if (sum(ok) >= 2L) {
          qs <- stats::quantile(vals[ok], probs = c(alpha, 1 - alpha), names = FALSE, type = 6, na.rm = TRUE)
          bounded <- .mc_cia_rm_apply_bounds(as.numeric(qs[[1L]]), as.numeric(qs[[2L]]), estimator)
          overall_lwr[[k]] <- bounded$lwr
          overall_upr[[k]] <- bounded$upr
        }
      }
      ok_common <- is.finite(overall_common_arr)
      if (sum(ok_common) >= 2L) {
        qs <- stats::quantile(overall_common_arr[ok_common], probs = c(alpha, 1 - alpha), names = FALSE, type = 6, na.rm = TRUE)
        bounded_common <- .mc_cia_rm_apply_bounds(as.numeric(qs[[1L]]), as.numeric(qs[[2L]]), estimator)
        overall_common_lwr <- bounded_common$lwr
        overall_common_upr <- bounded_common$upr
      }
    }

    list(
      lwr = lwr,
      upr = upr,
      common_lwr = common_lwr,
      common_upr = common_upr,
      overall_lwr = overall_lwr,
      overall_upr = overall_upr,
      overall_common_lwr = overall_common_lwr,
      overall_common_upr = overall_common_upr,
      n_successful = sum(rowSums(is.finite(pair_est_boot)) > 0L),
      B = B
    )
  })
}

.mc_cia_rm_flatten <- function(object) {
  est <- object$est
  se <- object$se
  method_levels <- attr(object, "method_levels", exact = TRUE)
  time_levels <- attr(object, "time_levels", exact = TRUE)
  sigma2_error <- attr(object, "sigma2_error", exact = TRUE)
  sigma2_subject_method <- attr(object, "sigma2_subject_method", exact = TRUE)
  repeatability <- attr(object, "repeatability", exact = TRUE)
  homogeneity_F <- attr(object, "homogeneity_F", exact = TRUE)
  homogeneity_p <- attr(object, "homogeneity_p", exact = TRUE)
  common <- object$common
  common_se <- object$common.se
  common_sigma2_error <- attr(object, "common_sigma2_error", exact = TRUE)
  common_sigma2_subject_method <- attr(object, "common_sigma2_subject_method", exact = TRUE)
  common_repeatability <- attr(object, "common_repeatability", exact = TRUE)
  has_ci <- inherits(object, "cia_ci")

  rows <- vector("list", 0L)
  for (i in seq_len(length(method_levels) - 1L)) {
    for (j in (i + 1L):length(method_levels)) {
      for (k in seq_along(time_levels)) {
        row <- data.frame(
          method_1 = method_levels[[i]],
          method_2 = method_levels[[j]],
          time = time_levels[[k]],
          cia = as.numeric(est[i, j, k]),
          sigma2_error = as.numeric(sigma2_error[i, j]),
          sigma2_subject_method = as.numeric(sigma2_subject_method[i, j]),
          repeatability = as.numeric(repeatability[i, j]),
          homogeneity_F = as.numeric(homogeneity_F[i, j]),
          homogeneity_p = as.numeric(homogeneity_p[i, j]),
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
        if (!is.null(se)) {
          row$se <- as.numeric(se[i, j, k])
        }
        if (has_ci) {
          row$lwr.ci <- as.numeric(object$lwr.ci[i, j, k])
          row$upr.ci <- as.numeric(object$upr.ci[i, j, k])
        }
        rows[[length(rows) + 1L]] <- row
      }

      if (is.finite(common[i, j])) {
        row_common <- data.frame(
          method_1 = method_levels[[i]],
          method_2 = method_levels[[j]],
          time = "common",
          cia = as.numeric(common[i, j]),
          sigma2_error = as.numeric(common_sigma2_error[i, j]),
          sigma2_subject_method = as.numeric(common_sigma2_subject_method[i, j]),
          repeatability = as.numeric(common_repeatability[i, j]),
          homogeneity_F = as.numeric(homogeneity_F[i, j]),
          homogeneity_p = as.numeric(homogeneity_p[i, j]),
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
        if (!is.null(common_se)) {
          row_common$se <- as.numeric(common_se[i, j])
        }
        if (has_ci) {
          row_common$lwr.ci <- as.numeric(object$common.lwr.ci[i, j])
          row_common$upr.ci <- as.numeric(object$common.upr.ci[i, j])
        }
        rows[[length(rows) + 1L]] <- row_common
      }
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

.mc_cia_rm_overall_df <- function(object) {
  overall <- object$overall
  if (is.null(overall)) {
    return(NULL)
  }
  has_ci <- inherits(object, "cia_ci")
  out <- data.frame(
    time = names(overall) %||% attr(object, "time_levels", exact = TRUE),
    cia = as.numeric(overall),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (!is.null(object$overall.se)) {
    out$se <- as.numeric(object$overall.se)
  }
  if (has_ci && !is.null(object$overall.lwr.ci) && !is.null(object$overall.upr.ci)) {
    out$lwr.ci <- as.numeric(object$overall.lwr.ci)
    out$upr.ci <- as.numeric(object$overall.upr.ci)
  }
  out
}

.mc_cia_rm_overall_common_df <- function(object) {
  overall_common <- object$overall.common
  if (is.null(overall_common) || !is.finite(overall_common)) {
    return(NULL)
  }
  has_ci <- inherits(object, "cia_ci")
  out <- data.frame(
    time = "common",
    cia = as.numeric(overall_common),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (!is.null(object$overall.common.se)) {
    out$se <- as.numeric(object$overall.common.se)
  }
  if (has_ci && !is.null(object$overall.common.lwr.ci) && !is.null(object$overall.common.upr.ci)) {
    out$lwr.ci <- as.numeric(object$overall.common.lwr.ci)
    out$upr.ci <- as.numeric(object$overall.common.upr.ci)
  }
  out
}

#' @rdname cia_rm
#' @method summary cia_rm
#' @param object A `cia_rm` object.
#' @param ci_digits Integer; number of digits for confidence interval bounds.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; \code{NULL}
#'   derives this from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of `"yes"` or `"no"`.
#' @param ... Unused.
#' @export
summary.cia_rm <- function(object,
                           digits = 4,
                           ci_digits = 3,
                           n = NULL,
                           topn = NULL,
                           max_vars = NULL,
                           width = NULL,
                           show_ci = NULL,
                           ...) {
  out <- .mc_cia_rm_flatten(object)
  num_cols <- c("cia", "sigma2_error", "sigma2_subject_method", "repeatability", "homogeneity_F", "homogeneity_p")
  if ("se" %in% names(out)) {
    num_cols <- c("se", num_cols)
  }
  for (nm in intersect(num_cols, names(out))) {
    out[[nm]] <- round(out[[nm]], digits)
  }
  for (nm in intersect(c("lwr.ci", "upr.ci"), names(out))) {
    out[[nm]] <- round(out[[nm]], ci_digits)
  }
  out <- .mc_finalize_summary_df(out, class_name = "summary.cia_rm", repeated = TRUE)
  attr(out, "conf.level") <- attr(object, "conf.level", exact = TRUE)
  attr(out, "has_ci") <- inherits(object, "cia_ci")
  attr(out, "digits") <- digits
  attr(out, "ci_digits") <- ci_digits
  attr(out, "method") <- attr(object, "method", exact = TRUE)
  attr(out, "description") <- attr(object, "description", exact = TRUE)
  attr(out, "n_subjects_total") <- attr(object, "n_subjects", exact = TRUE)
  attr(out, "n_methods_total") <- attr(object, "n_methods", exact = TRUE)
  attr(out, "n_times_total") <- attr(object, "n_times", exact = TRUE)
  attr(out, "homogeneous") <- attr(object, "homogeneous", exact = TRUE)
  overall_out <- .mc_cia_rm_overall_df(object)
  if (!is.null(overall_out)) {
    for (nm in intersect(c("cia", "se"), names(overall_out))) {
      overall_out[[nm]] <- round(overall_out[[nm]], digits)
    }
    for (nm in intersect(c("lwr.ci", "upr.ci"), names(overall_out))) {
      overall_out[[nm]] <- round(overall_out[[nm]], ci_digits)
    }
  }
  overall_common_out <- .mc_cia_rm_overall_common_df(object)
  if (!is.null(overall_common_out)) {
    for (nm in intersect(c("cia", "se"), names(overall_common_out))) {
      overall_common_out[[nm]] <- round(overall_common_out[[nm]], digits)
    }
    for (nm in intersect(c("lwr.ci", "upr.ci"), names(overall_common_out))) {
      overall_common_out[[nm]] <- round(overall_common_out[[nm]], ci_digits)
    }
  }
  attr(out, "overall_section") <- overall_out
  attr(out, "overall_common_section") <- overall_common_out
  out
}

#' @rdname cia_rm
#' @method print cia_rm
#' @param x A `cia_rm` object.
#' @export
print.cia_rm <- function(x,
                         digits = 4,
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

  legacy <- .mc_extract_legacy_display_args(
    list(...),
    n = n,
    topn = topn,
    max_vars = max_vars
  )
  cfg <- .mc_resolve_display_args(
    context = "print",
    n = legacy$n,
    topn = legacy$topn,
    max_vars = legacy$max_vars,
    width = width,
    show_ci = show_ci
  )

  has_ci <- inherits(x, "cia_ci")
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level", exact = TRUE)))
  if (length(cl) != 1L || !is.finite(cl)) cl <- NA_real_

  digest <- c(
    n_subjects = .mc_count_fmt(attr(x, "n_subjects", exact = TRUE)),
    n_methods = .mc_count_fmt(attr(x, "n_methods", exact = TRUE)),
    n_times = .mc_count_fmt(attr(x, "n_times", exact = TRUE))
  )
  if (isTRUE(attr(x, "homogeneous", exact = TRUE))) {
    digest <- c(digest, common = "yes")
  }
  if (has_ci && identical(cfg$show_ci, "yes")) {
    digest <- c(digest, ci = sprintf("%g%%", 100 * cl))
  }
  .mc_print_named_digest(
    digest,
    header = "Repeated-measures coefficient of individual agreement"
  )
  cat("\n")

  preview <- .mc_cia_rm_flatten(x)
  keep <- c("method_1", "method_2", "time", "cia", "lwr.ci", "upr.ci")
  preview <- preview[, intersect(keep, names(preview)), drop = FALSE]
  if ("cia" %in% names(preview)) {
    preview$cia <- round(preview$cia, digits)
  }
  for (nm in intersect(c("lwr.ci", "upr.ci"), names(preview))) {
    preview[[nm]] <- round(preview[[nm]], digits)
  }
  if (!has_ci || identical(cfg$show_ci, "no")) {
    preview <- preview[, setdiff(names(preview), c("lwr.ci", "upr.ci")), drop = FALSE]
  }

  condition_rows <- preview$time != "common"
  common_rows <- preview$time == "common"
  overall_preview <- .mc_cia_rm_overall_df(x)
  overall_common_preview <- .mc_cia_rm_overall_common_df(x)
  if (!is.null(overall_preview)) {
    overall_preview$cia <- round(overall_preview$cia, digits)
    for (nm in intersect(c("lwr.ci", "upr.ci"), names(overall_preview))) {
      overall_preview[[nm]] <- round(overall_preview[[nm]], digits)
    }
    if (!has_ci || identical(cfg$show_ci, "no")) {
      overall_preview <- overall_preview[, setdiff(names(overall_preview), c("lwr.ci", "upr.ci")), drop = FALSE]
    }
  }
  if (!is.null(overall_common_preview)) {
    overall_common_preview$cia <- round(overall_common_preview$cia, digits)
    for (nm in intersect(c("lwr.ci", "upr.ci"), names(overall_common_preview))) {
      overall_common_preview[[nm]] <- round(overall_common_preview[[nm]], digits)
    }
    if (!has_ci || identical(cfg$show_ci, "no")) {
      overall_common_preview <- overall_common_preview[, setdiff(names(overall_common_preview), c("lwr.ci", "upr.ci")), drop = FALSE]
    }
  }

  if (any(condition_rows)) {
    cat("Condition-specific CIA estimates\n\n")
    do.call(
      .mc_print_preview_table,
      c(
        list(
          df = preview[condition_rows, , drop = FALSE],
          n = cfg$n,
          topn = cfg$topn,
          max_vars = cfg$max_vars,
          width = cfg$width,
          context = "print",
          full_hint = TRUE,
          summary_hint = TRUE
        ),
        legacy$dots
      )
    )
  }
  if (any(common_rows)) {
    cat("\nCommon CIA estimates\n\n")
    do.call(
      .mc_print_preview_table,
      c(
        list(
          df = preview[common_rows, , drop = FALSE],
          n = cfg$n,
          topn = cfg$topn,
          max_vars = cfg$max_vars,
          width = cfg$width,
          context = "print",
          full_hint = TRUE,
          summary_hint = TRUE
        ),
        legacy$dots
      )
    )
  }
  if (!is.null(overall_preview) && nrow(overall_preview)) {
    cat("\nOverall multi-method CIA\n\n")
    do.call(
      .mc_print_preview_table,
      c(
        list(
          df = overall_preview,
          n = cfg$n,
          topn = cfg$topn,
          max_vars = cfg$max_vars,
          width = cfg$width,
          context = "print",
          full_hint = TRUE,
          summary_hint = TRUE
        ),
        legacy$dots
      )
    )
  }
  if (!is.null(overall_common_preview) && nrow(overall_common_preview)) {
    cat("\nCommon overall CIA\n\n")
    do.call(
      .mc_print_preview_table,
      c(
        list(
          df = overall_common_preview,
          n = cfg$n,
          topn = cfg$topn,
          max_vars = cfg$max_vars,
          width = cfg$width,
          context = "print",
          full_hint = TRUE,
          summary_hint = TRUE
        ),
        legacy$dots
      )
    )
  }
  invisible(x)
}

#' @rdname cia_rm
#' @method print summary.cia_rm
#' @param x A `summary.cia_rm` object.
#' @export
print.summary.cia_rm <- function(x,
                                 digits = NULL,
                                 n = NULL,
                                 topn = NULL,
                                 max_vars = NULL,
                                 width = NULL,
                                 show_ci = NULL,
                                 ...) {
  show_ci <- .mc_resolve_show_ci(show_ci, context = "summary")
  has_ci <- isTRUE(attr(x, "has_ci"))
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level", exact = TRUE)))
  if (length(cl) != 1L || !is.finite(cl)) cl <- NA_real_

  legacy <- .mc_extract_legacy_display_args(
    list(...),
    n = n,
    topn = topn,
    max_vars = max_vars
  )
  cfg <- .mc_resolve_display_args(
    context = "summary",
    n = legacy$n,
    topn = legacy$topn,
    max_vars = legacy$max_vars,
    width = width,
    show_ci = show_ci
  )

  cat(
    "\n",
    .mc_header_with_ci(
      "Repeated-measures coefficient of individual agreement",
      cl,
      if (has_ci) cfg$show_ci else "no"
    ),
    "\n\n",
    sep = ""
  )

  estimates <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
  keep_est <- c("method_1", "method_2", "time", "cia", "se", "lwr.ci", "upr.ci")
  estimates <- estimates[, intersect(keep_est, names(estimates)), drop = FALSE]
  if (!has_ci || identical(cfg$show_ci, "no")) {
    estimates <- estimates[, setdiff(names(estimates), c("lwr.ci", "upr.ci")), drop = FALSE]
  }

  diagnostics <- unique(
    as.data.frame(
      x[, c(
        "method_1", "method_2",
        "sigma2_error", "sigma2_subject_method",
        "repeatability", "homogeneity_F", "homogeneity_p"
      ), drop = FALSE],
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  )
  overall_estimates <- attr(x, "overall_section", exact = TRUE)
  overall_common_estimates <- attr(x, "overall_common_section", exact = TRUE)

  cat("CIA estimates\n\n")
  do.call(
    .mc_print_preview_table,
    c(
      list(
        df = estimates,
        n = cfg$n,
        topn = cfg$topn,
        max_vars = cfg$max_vars,
        width = cfg$width,
        context = "summary",
        full_hint = FALSE,
        summary_hint = FALSE
      ),
      legacy$dots
    )
  )

  if (!is.null(overall_estimates) && nrow(overall_estimates)) {
    cat("\nOverall multi-method CIA\n\n")
    do.call(
      .mc_print_preview_table,
      c(
        list(
          df = overall_estimates,
          n = cfg$n,
          topn = cfg$topn,
          max_vars = cfg$max_vars,
          width = cfg$width,
          context = "summary",
          full_hint = FALSE,
          summary_hint = FALSE
        ),
        legacy$dots
      )
    )
  }

  if (!is.null(overall_common_estimates) && nrow(overall_common_estimates)) {
    cat("\nCommon overall CIA\n\n")
    do.call(
      .mc_print_preview_table,
      c(
        list(
          df = overall_common_estimates,
          n = cfg$n,
          topn = cfg$topn,
          max_vars = cfg$max_vars,
          width = cfg$width,
          context = "summary",
          full_hint = FALSE,
          summary_hint = FALSE
        ),
        legacy$dots
      )
    )
  }

  if (nrow(diagnostics)) {
    cat("\nPair diagnostics\n\n")
    do.call(
      .mc_print_preview_table,
      c(
        list(
          df = diagnostics,
          n = cfg$n,
          topn = cfg$topn,
          max_vars = cfg$max_vars,
          width = cfg$width,
          context = "summary",
          full_hint = FALSE,
          summary_hint = FALSE
        ),
        legacy$dots
      )
    )
  }
  invisible(x)
}

#' @rdname cia_rm
#' @method plot cia_rm
#' @param title Optional plot title.
#' @param facet_by_pair Logical; if `TRUE`, draw one panel per method pair.
#' @param facet_scales Passed to `ggplot2::facet_wrap(scales = ...)` when
#'   `facet_by_pair = TRUE`. One of `"fixed"` or `"free_y"`.
#' @param show_ci Logical; if `TRUE` and confidence intervals are present, show
#'   them on the plot. By default this is inferred from the object class.
#' @param show_common Logical; if `TRUE` and common estimates are available,
#'   draw dashed horizontal reference lines for the pooled/common CIA.
#' @param point_size Numeric point size passed to `ggplot2::geom_point()`.
#' @param line_size Numeric line width passed to `ggplot2::geom_line()`.
#' @param ci_alpha Numeric alpha used for confidence ribbons in continuous
#'   plots.
#' @param ci_linewidth Numeric line width used for confidence-interval
#'   error bars in categorical plots.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @export
plot.cia_rm <- function(x,
                        title = NULL,
                        facet_by_pair = FALSE,
                        facet_scales = c("fixed", "free_y"),
                        show_ci = NULL,
                        show_common = TRUE,
                        point_size = 2.2,
                        line_size = 0.7,
                        ci_alpha = 0.16,
                        ci_linewidth = 0.45,
                        ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .mc_abort("Package {.pkg ggplot2} is required for plotting.")
  }
  if (!inherits(x, "cia_rm")) {
    .mc_abort("{.arg x} must inherit from {.cls cia_rm}.")
  }
  check_bool(facet_by_pair, arg = "facet_by_pair")
  facet_scales <- .mc_match_arg(facet_scales)
  check_bool(show_common, arg = "show_common")
  if (!is.null(show_ci)) {
    check_bool(show_ci, arg = "show_ci")
  }

  if (is.null(show_ci)) {
    show_ci <- inherits(x, "cia_ci")
  }

  df <- .mc_cia_rm_flatten(x)
  df <- df[df$time != "common", , drop = FALSE]
  if (!nrow(df)) {
    .mc_abort("No condition-specific CIA rows are available for plotting.")
  }

  df$pair <- paste(df$method_1, df$method_2, sep = " vs ")
  time_levels <- attr(x, "time_levels", exact = TRUE)
  time_scale <- attr(x, "time_scale", exact = TRUE)
  time_values <- attr(x, "time_plot_values", exact = TRUE)
  time_var <- attr(x, "time_var", exact = TRUE)
  if (!length(time_levels) || !length(time_values) || length(time_levels) != length(time_values)) {
    time_levels <- unique(df$time)
    time_values <- time_levels
    time_scale <- "categorical"
  }

  if (identical(time_scale, "continuous")) {
    df$time_value <- time_values[match(df$time, time_levels)]
    ord <- order(df$pair, df$time_value)
    df <- df[ord, , drop = FALSE]
  } else {
    df$time_value <- factor(df$time, levels = time_levels)
  }

  common_df <- df[FALSE, c("pair", "cia"), drop = FALSE]
  if (isTRUE(show_common) && is.matrix(x$common)) {
    common_rows <- .mc_cia_rm_flatten(x)
    common_rows <- common_rows[common_rows$time == "common", , drop = FALSE]
    if (nrow(common_rows)) {
      common_rows$pair <- paste(common_rows$method_1, common_rows$method_2, sep = " vs ")
      common_df <- common_rows[, c("pair", "cia"), drop = FALSE]
    }
  }

  has_ci_cols <- all(c("lwr.ci", "upr.ci") %in% names(df))
  show_ci <- isTRUE(show_ci) && has_ci_cols
  if (is.null(title)) {
    title <- if (identical(time_scale, "continuous")) {
      "Repeated-measures CIA across condition levels"
    } else {
      "Repeated-measures CIA by condition"
    }
  }

  subtitle <- if (identical(time_scale, "continuous")) {
    "Condition scale detected as continuous/discrete"
  } else {
    "Condition scale detected as categorical"
  }

  if (identical(time_scale, "continuous")) {
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = .data$time_value,
        y = .data$cia,
        colour = .data$pair,
        group = .data$pair
      )
    )
    if (show_ci) {
      p <- p + ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$lwr.ci, ymax = .data$upr.ci, fill = .data$pair),
        alpha = ci_alpha,
        colour = NA,
        inherit.aes = TRUE
      )
    }
    if (nrow(common_df)) {
      p <- p + ggplot2::geom_hline(
        data = common_df,
        ggplot2::aes(yintercept = .data$cia, colour = .data$pair),
        linetype = "dashed",
        linewidth = 0.45,
        inherit.aes = FALSE
      )
    }
    p <- p +
      ggplot2::geom_line(linewidth = line_size) +
      ggplot2::geom_point(size = point_size) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        ...
      ) +
      ggplot2::labs(
        title = title,
        subtitle = subtitle,
        x = time_var,
        y = "CIA",
        colour = "Method pair",
        fill = "Method pair"
      )

    if (isTRUE(facet_by_pair)) {
      p <- p +
        ggplot2::facet_wrap(ggplot2::vars(.data$pair), scales = facet_scales) +
        ggplot2::guides(colour = "none", fill = "none")
    }
    return(p)
  }

  dodge <- if (isTRUE(facet_by_pair)) {
    ggplot2::position_identity()
  } else {
    ggplot2::position_dodge(width = 0.45)
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$time_value,
      y = .data$cia,
      colour = .data$pair
    )
  )
  if (show_ci) {
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data$lwr.ci, ymax = .data$upr.ci),
      width = 0.15,
      linewidth = ci_linewidth,
      position = dodge
    )
  }
  if (nrow(common_df)) {
    p <- p + ggplot2::geom_hline(
      data = common_df,
      ggplot2::aes(yintercept = .data$cia, colour = .data$pair),
      linetype = "dashed",
      linewidth = 0.45,
      inherit.aes = FALSE
    )
  }
  p <- p +
    ggplot2::geom_point(size = point_size, position = dodge) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 25, hjust = 1),
      ...
    ) +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = time_var,
      y = "CIA",
      colour = "Method pair"
    )

  if (isTRUE(facet_by_pair)) {
    p <- p +
      ggplot2::facet_wrap(ggplot2::vars(.data$pair), scales = facet_scales) +
      ggplot2::guides(colour = "none")
  }
  p
}

