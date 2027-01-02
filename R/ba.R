#' @title Bland-Altman statistics with confidence intervals
#'
#' @description
#' Computes the Bland-Altman mean difference and limits of agreement (LoA)
#' between two numeric measurement vectors, with t-based confidence intervals
#' for the mean difference and for each LoA.
#' If `group2` is omitted and `group1` is a numeric matrix or data frame with
#' at least two numeric columns, `ba()` computes all pairwise contrasts across
#' methods and returns a pairwise Bland-Altman matrix object.
#'
#' Lin's concordance correlation coefficient (CCC) is a complementary,
#' single-number summary of agreement that combines precision and accuracy. It
#' may miss systematic or magnitude-dependent bias, so consider reporting it
#' alongside the Bland-Altman analysis.
#'
#' @details
#' Given paired measurements \eqn{(x_i, y_i)}, Bland-Altman analysis uses
#' \eqn{d_i = x_i - y_i} (or \eqn{y_i - x_i} if \code{mode = 2}) and
#' \eqn{m_i = (x_i + y_i)/2}. The mean difference \eqn{\bar d} estimates bias.
#' The limits of agreement (LoA) are \eqn{\bar d \pm z \cdot s_d}, where
#' \eqn{s_d} is the sample standard deviation of \eqn{d_i} and \eqn{z}
#' (argument \code{loa_multiplier}) is typically 1.96 for nominal 95% LoA.
#'
#' When `group2` is omitted and `group1` is a wide numeric matrix or data
#' frame, the same two-method calculation is applied to every unordered column
#' pair. The returned pairwise matrices follow the requested `mode`. With
#' `mode = 1`, upper-triangle entries represent row minus column. With
#' `mode = 2`, upper-triangle entries represent column minus row. In `print()`,
#' `summary()` and `tidy()`, each difference is `item1` minus `item2`.
#'
#' Confidence intervals use Student's \eqn{t} distribution with \eqn{n-1}
#' degrees of freedom, with
#' \itemize{
#'   \item Mean-difference CI given by \eqn{\bar d \pm t_{n-1,\,1-\alpha/2}\,
#'   s_d/\sqrt{n}}; and
#'   \item LoA CI given by \eqn{(\bar d \pm z\, s_d) \;\pm\;
#'   t_{n-1,\,1-\alpha/2}\, s_d\,\sqrt{1/n + z^2/[2(n-1)]}}.
#' }
#'
#' Assumptions include approximately normal differences and roughly constant
#' variability across the measurement range; if differences increase with
#' magnitude, consider a transformation before analysis. With skewed or heavy
#' tailed differences, the intervals for the limits of agreement are too narrow
#' at any sample size, and the limits themselves need not contain the intended
#' share of the differences. `limits = "percentile"` avoids the normal model.
#' Missing values are removed pairwise, so a row with an \code{NA} in either
#' input is dropped.
#'
#' \strong{Percentile limits (`limits = "percentile"`).} The limits are the
#' sample quantiles of the differences at probabilities \eqn{p = \Phi(-z)} and
#' \eqn{1 - p}, which are 2.5% and 97.5% for the default multiplier. They
#' describe the same central share of differences as the usual limits when the
#' differences are normal, and keep that meaning for any continuous
#' distribution. The sample quantile is the order statistic of rank
#' \eqn{(n+1)p}, with linear interpolation between neighbouring ranks
#' (`type = 6` in [stats::quantile()]).
#'
#' Their confidence intervals are those of Hutson (1999). The coverage of an
#' order statistic of fractional rank \eqn{r = (n+1)u} is taken as
#' \eqn{\mathrm{Beta}(r,\, n+1-r)}. The two ends for the lower limit are the
#' interpolated order statistics at the ranks that solve
#' \eqn{\Pr\{\mathrm{Beta}(r,\, n+1-r) \le p\} = 1-\alpha/2} and
#' \eqn{\alpha/2}, and the ranks for the upper limit follow by symmetry. An end
#' whose rank falls outside 1 to \eqn{n} cannot be estimated from the data and
#' is `NA`, while the other end keeps its one-sided level. At 95% confidence and
#' the default multiplier both ends need at least 146 pairs. Below 40 pairs the
#' limits are the smallest and largest difference, which contain fewer than 95%
#' of future differences on average, and `ba()` gives a warning. These intervals
#' are wider than the normal-theory ones when the differences are normal. The
#' bias stays the mean difference with its \eqn{t} interval, and `sd_loa` stays
#' the standard deviation of the differences. Percentile limits are constant
#' over the measurement range, so they do not replace `model = "linear"`.
#'
#' \strong{Regression-based limits (`model = "linear"`).} When bias or spread
#' changes with the size of the measurement, constant limits can be misleading.
#' With `model = "linear"`, `ba()` fits the regression-based limits of Bland and
#' Altman (1999, section 3.2) by maximum likelihood,
#' \deqn{d_i \sim N\{a + b x_i,\; \exp(c + g x_i)^2\},}
#' where \eqn{x_i = (m_i - \bar m)/s_m} is the standardised paired mean. The
#' conditional limits at a paired mean \eqn{m} are
#' \eqn{a + b x \pm z \exp(c + g x)}. The fit in 'C++' starts from least
#' squares, uses Fisher scoring for the first iterations and then
#' Newton-Raphson with the observed information, and declares convergence when
#' the Newton decrement falls below \eqn{10^{-10}}. Because the likelihood can
#' have more than one maximum with very few pairs, it starts from log-SD slopes
#' of 0, \eqn{\pm 1} and \eqn{\pm 3} and keeps the highest maximum. Point
#' estimates are maximum likelihood and agree with
#' `nlme::gls()` using `varExp()`. Pointwise intervals for the conditional bias
#' and limits use the delta method with the observed information, standard
#' errors scaled by \eqn{\sqrt{n/(n-4)}} and a \eqn{t_{n-4}} quantile. They
#' remain approximate. In simulations at nominal 95%, intervals for the
#' conditional limits covered about 90% with 20 pairs, 91% with 30, 93% with
#' 55 and 95% with 200, and intervals for the conditional bias covered 94% to 95%.
#' A likelihood-ratio test compares the model with constant bias and SD (two
#' degrees of freedom), and Wald tests (with the same scaled standard errors
#' and \eqn{t_{n-4}} reference) are given for each coefficient. At the 5%
#' level the likelihood-ratio test rejected a true constant model in about 18%
#' of samples with 10 pairs, 8% with 20, 7% with 30 and 6% with 55; `ba()`
#' warns below 30 pairs. With 10 pairs a higher maximum than the one returned
#' existed in about 0.3% of simulated samples. With few pairs the likelihood
#' may have no finite maximum, and `ba()` then stops with an error. Because the
#' maximum-likelihood SD divides by \eqn{n}, the fitted limits are slightly
#' narrower than unbiased ones in small samples.
#' The original Bland-Altman proposal regresses absolute residuals on the mean
#' in a second step, whereas maximum likelihood estimates the mean and the SD jointly.
#'
#' A slope of the difference on the paired mean does not by itself identify a
#' biased method. Because \eqn{\mathrm{Cov}(D, M) = [\mathrm{Var}(X) -
#' \mathrm{Var}(Y)]/2}, unequal method variances also produce a slope.
#' Separating proportional from differential bias requires repeated readings
#' by at least one method. The linear model is available for two paired
#' vectors only, and it estimates a smooth trend. It describes how agreement
#' varies over the observed range and should not be extrapolated.
#'
#' Probability of agreement, available through \code{\link{prob_agree}}, is a
#' tolerance-based companion to Bland-Altman analysis. Bland-Altman reports bias
#' and limits of agreement for paired differences. `prob_agree()` instead uses
#' the sampling distribution of estimated differences to quantify the
#' probability that two estimated quantities or curves agree within a
#' user-specified practical tolerance.
#'
#' @param group1 Numeric vector of paired measurements, or a numeric matrix/data
#'   frame with at least two numeric columns when `group2` is omitted.
#' @param group2 Optional numeric vector of paired measurements. If omitted,
#'   `group1` must be a numeric matrix or data frame and all unordered numeric
#'   column pairs are analysed.
#' @param loa_multiplier Positive scalar; the multiple of the standard deviation used to
#'   define the LoA (default 1.96 for nominal 95% agreement). The confidence
#'   intervals always use \eqn{t_{n-1,\,1-\alpha/2}} regardless of this choice.
#' @param mode Integer; 1 uses \code{group1 - group2}, 2 uses \code{group2 - group1}.
#' @param conf_level Confidence level for the reported intervals. Default is
#'   \code{0.95}.
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads. Defaults to
#'   \code{getOption("matrixCorr.threads", 1L)}.
#' @param verbose Logical; if TRUE, prints how many OpenMP threads are used.
#' @param model `"constant"` (default) for the classical limits with constant
#'   bias and SD, or `"linear"` for regression-based limits in which the mean
#'   difference and the log SD are linear in the paired mean. `"linear"`
#'   requires `group2` and at least ten complete pairs.
#' @param at For `model = "linear"`, the paired-mean values at which the
#'   conditional bias and limits are reported. Defaults to the 10th, 50th and
#'   90th percentiles of the observed paired means. Must be `NULL` for the
#'   constant model.
#' @param limits `"sd"` (default) for limits at the mean difference plus and
#'   minus `loa_multiplier` standard deviations, or `"percentile"` for limits at
#'   the matching percentiles of the differences, which do not assume normal
#'   differences. See Details. `"percentile"` requires `model = "constant"`.
#'
#' @return
#' If `group1` and `group2` are both supplied, an object of class
#' \code{"ba"} (list) with elements:
#' \itemize{
#'   \item \code{means}, \code{diffs}: numeric vectors
#'   \item \code{groups}: data.frame used after NA removal
#'   \item \code{n_obs}: integer, number of complete pairs used.
#'   \item \code{based.on}: compatibility alias for \code{n_obs}.
#'   \item \code{lower.limit}, \code{mean.diffs}, \code{upper.limit}
#'   \item \code{lines}: named numeric vector (lower, mean, upper)
#'   \item \code{CI.lines}: named numeric vector for CIs of those lines
#'   \item \code{loa_multiplier}, \code{critical.diff}
#' }
#'
#' With `model = "linear"`, the object also contains `model`, `at`,
#' `conditional` (a data frame with the conditional bias, SD, limits and their
#' intervals at each `at` value), `coefficients` (estimates, standard errors and
#' Wald tests on the standardised scale), `coefficients_original` (the same
#' model on the original paired-mean scale), `vcov`, `center`, `spread`,
#' `loglik` and `lrt`. The scalar fields `mean.diffs`, `lower.limit`,
#' `upper.limit` and `CI.lines` then hold the conditional values at the mean of
#' the paired means; `summary()`, `tidy()`, `estimate()` and `confint()` return
#' one row per `at` value.
#'
#' With `limits = "percentile"`, the object also contains `limits`, and the
#' `"ci.method"` attribute is `"fractional_order_statistics"`. `summary()` and
#' `tidy()` gain a `limits` column.
#'
#' If `group2` is omitted and `group1` is a wide numeric matrix or data frame,
#' an object of class \code{"ba_matrix"} with pairwise components:
#' \itemize{
#'   \item \code{bias}: pairwise matrix of Bland-Altman mean differences.
#'   \item \code{sd_loa}: pairwise matrix of SDs of differences.
#'   \item \code{loa_lower}, \code{loa_upper}: pairwise matrices of LoA
#'   endpoints.
#'   \item \code{width}: pairwise matrix of LoA widths.
#'   \item \code{n}: integer pairwise matrix of complete-case counts.
#'   \item \code{mean_ci_low}, \code{mean_ci_high}: pairwise matrices of CI
#'   bounds for the mean difference.
#'   \item \code{loa_lower_ci_low}, \code{loa_lower_ci_high}: pairwise matrices
#'   of CI bounds for the lower LoA.
#'   \item \code{loa_upper_ci_low}, \code{loa_upper_ci_high}: pairwise matrices
#'   of CI bounds for the upper LoA.
#'   \item \code{methods}: character vector of analysed method names.
#'   \item \code{loa_multiplier}, \code{mode}: calculation settings reused for
#'   every pair.
#' }
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso \code{\link{ba_rm}} for repeated measurements,
#'  \code{\link{print.ba}}, \code{\link{plot.ba}}, \code{\link{ccc}} and
#'  \code{\link{prob_agree}}
#'
#' @examples
#' # Bland and Altman (1986): two peak-flow readings per meter per person (L/min).
#' path <- system.file("extdata", "peak-flow.csv", package = "matrixCorr")
#' flow <- utils::read.csv(path)
#' # Compare meters on the first reading for each of the 17 people.
#' first <- subset(flow, reading == 1)
#' meters <- unclass(stats::xtabs(flow ~ subject + meter, data = first))
#' # Bias and limits of agreement are in litres per minute.
#' fit <- ba(meters[, "Wright"], meters[, "Mini"])
#' print(fit)
#' summary(fit)
#' estimate(fit)
#' tidy(fit)
#' plot(fit)
#'
#' ## Confidence intervals of the bias and of both limits
#' confint(fit)
#'
#' ## Every pair of columns at once
#' fit_all <- ba(meters)
#' summary(fit_all)
#'
#' ## Regression-based limits
#' # Bias and SD are linear functions of the mean.
#' linear <- ba(meters[, 1], meters[, 2], model = "linear")
#' summary(linear)
#' plot(linear)
#'
#' ## Limits for skewed differences, without a normal model
#' set.seed(1)
#' reference <- rnorm(200, 50, 8)
#' ba(reference + rexp(200), reference, limits = "percentile")
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fit)
#' }
#'
#' @references
#' Bland JM, Altman DG (1986). Statistical methods for assessing agreement
#' between two methods of clinical measurement. \emph{The Lancet}, 327(8476),
#' 307-310.
#' \doi{10.1016/S0140-6736(86)90837-8}
#'
#' Bland JM, Altman DG (1999). Measuring agreement in method comparison studies.
#' \emph{Statistical Methods in Medical Research}, 8(2), 135-160.
#' \doi{10.1177/096228029900800204}
#'
#' Hutson AD (1999). Calculating nonparametric confidence intervals for quantiles
#' using fractional order statistics. \emph{Journal of Applied Statistics}, 26(3),
#' 343-353. \doi{10.1080/02664769922458}
#'
#' Gerke O (2020). Nonparametric limits of agreement in method comparison
#' studies: a simulation study on extreme quantile estimation. \emph{International
#' Journal of Environmental Research and Public Health}, 17(22), 8330.
#' \doi{10.3390/ijerph17228330}
#'
#' @author Thiago de Paula Oliveira
#'
#' @export
ba <- function(group1,
               group2,
               loa_multiplier = 1.96,
               mode = 1L,
               conf_level = 0.95,
               n_threads = getOption("matrixCorr.threads", 1L),
               verbose = FALSE,
               model = c("constant", "linear"),
               at = NULL,
               limits = c("sd", "percentile")) {
  model <- .mc_match_arg(model, c("constant", "linear"))
  limits <- match_arg(limits, c("sd", "percentile"), arg_name = "limits")
  if (identical(model, "linear")) {
    if (identical(limits, "percentile")) {
      abort_bad_arg("limits", message = "{.val percentile} needs {.code model = \"constant\"}.")
    }
    if (missing(group2)) {
      abort_bad_arg("model",
        message = "{.val linear} needs two paired vectors in {.arg group1} and {.arg group2}."
      )
    }
    return(.mc_ba_fit_linear(
      group1 = group1,
      group2 = group2,
      loa_multiplier = loa_multiplier,
      mode = mode,
      conf_level = conf_level,
      at = at
    ))
  }
  if (!is.null(at)) {
    abort_bad_arg("at", message = "is used only with {.code model = \"linear\"}.")
  }
  if (missing(group2)) {
    out <- .mc_ba_fit_matrix(
      data = group1,
      loa_multiplier = loa_multiplier,
      mode = mode,
      conf_level = conf_level,
      n_threads = n_threads,
      verbose = verbose,
      limits = limits
    )
    n_pairs <- out$n[upper.tri(out$n)]
  } else {
    out <- .mc_ba_fit_two(
      group1 = group1,
      group2 = group2,
      loa_multiplier = loa_multiplier,
      mode = mode,
      conf_level = conf_level,
      n_threads = n_threads,
      verbose = verbose,
      limits = limits
    )
    n_pairs <- out$n_obs
  }
  if (identical(limits, "percentile")) {
    .mc_ba_percentile_notes(min(n_pairs), loa_multiplier, conf_level)
  }
  if (any(n_pairs == 2L, na.rm = TRUE)) {
    cli::cli_warn(c(
      "{.fn ba} used only two pairs, so the SD of the differences has one degree of freedom.",
      "i" = "The limits of agreement are too uncertain to interpret."
    ))
  }
  out
}

# Percentile limits of the differences with the intervals of Hutson (1999).
# Ranks may be fractional; an end outside the observed ranks is NA.
.mc_ba_percentile_limits <- function(diffs, loa_multiplier, conf_level) {
  n <- length(diffs)
  p <- stats::pnorm(-loa_multiplier)
  tail <- (1 - conf_level) / 2
  rank_for <- function(target) {
    root <- stats::uniroot(
      function(u) stats::pbeta(p, (n + 1) * u, (n + 1) * (1 - u)) - target,
      interval = c(.Machine$double.eps, 1 - .Machine$double.eps), tol = 1e-13
    )$root
    (n + 1) * root
  }
  ranks <- c(rank_for(1 - tail), rank_for(tail))
  sorted <- sort(diffs)
  at_rank <- function(r) {
    low <- pmin(pmax(floor(r), 1), n)
    high <- pmin(low + 1, n)
    value <- sorted[low] + (r - low) * (sorted[high] - sorted[low])
    value[r < 1 | r > n] <- NA_real_
    value
  }
  estimate <- at_rank(pmin(pmax((n + 1) * c(p, 1 - p), 1), n))
  list(estimate = estimate, lower = at_rank(ranks), upper = at_rank(n + 1 - rev(ranks)))
}

# Pairs needed for the limits to lie inside the data, and for both ends of
# their confidence intervals to do so.
.mc_ba_percentile_sizes <- function(loa_multiplier, conf_level) {
  p <- stats::pnorm(-loa_multiplier)
  c(limits = ceiling(1 / p - 1), intervals = ceiling(log((1 - conf_level) / 2) / log1p(-p)))
}

.mc_ba_percentile_notes <- function(n, loa_multiplier, conf_level) {
  need <- .mc_ba_percentile_sizes(loa_multiplier, conf_level)
  share <- sprintf("%.3g%%", 100 * (2 * stats::pnorm(loa_multiplier) - 1))
  level <- sprintf("%g%%", 100 * conf_level)
  if (n < need[["limits"]]) {
    cli::cli_warn(c(
      "Percentile limits need at least {need[['limits']]} pairs; {n} {?is/are} available.",
      "i" = "The limits are the smallest and largest difference and contain fewer than {share} of future differences on average."
    ))
  } else if (n < need[["intervals"]]) {
    cli::cli_inform(c(
      "The outer ends of the {level} intervals for percentile limits need at least {need[['intervals']]} pairs and are {.val {NA}} with {n}."
    ))
  }
  invisible(NULL)
}

.mc_ba_is_percentile <- function(x) identical(unclass(x)$limits, "percentile")

# Percentages of the differences below the two percentile limits.
.mc_ba_percentile_label <- function(loa_multiplier) {
  p <- 100 * stats::pnorm(-loa_multiplier)
  sprintf("%s%% and %s%% percentiles of the differences",
          format(p, digits = 3), format(100 - p, digits = 3))
}

.mc_ba_fit_two <- function(group1,
                           group2,
                           loa_multiplier,
                           mode,
                           conf_level,
                           n_threads,
                           verbose,
                           limits = "sd") {
  # -- validate ---------------------------------------------------------------
  if (!is.numeric(group1) || !is.numeric(group2)) {
    .mc_abort("{.arg group1} and {.arg group2} must be numeric vectors.",
              class = "matrixCorr_arg_error")
  }
  check_same_length(group1, group2, arg_x = "group1", arg_y = "group2")
  if (!is.numeric(loa_multiplier) || length(loa_multiplier) != 1L || !is.finite(loa_multiplier) || loa_multiplier <= 0) {
    abort_bad_arg("loa_multiplier",
      message = "`{arg}` must be a positive scalar."
    )
  }
  if (!rlang::is_scalar_integerish(mode) || !(as.integer(mode) %in% c(1L, 2L))) {
    abort_bad_arg("mode",
      message = "must be 1 or 2."
    )
  }
  mode <- as.integer(mode)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    abort_bad_arg("conf_level",
      message = "`conf_level` must be in (0, 1)."
    )
  }
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  check_bool(verbose, arg = "verbose")

  called.with <- length(group1)
  complete_pairs <- is.finite(group1) & is.finite(group2)
  n_pairs <- sum(complete_pairs)
  if (n_pairs < called.with) {
    cli::cli_inform(
      "{.fn ba} removed {called.with - n_pairs} pair{?s} with a missing or non-finite value; {n_pairs} complete pair{?s} remain{?s/}."
    )
  }
  if (n_pairs < 2L) {
    abort_bad_arg("group1",
      message = "must provide at least two complete pairs with {.arg group2} after removing missing values (found {n_pairs}).",
      n_pairs = n_pairs
    )
  }
  inform_if_verbose(
    "Using {n_threads} OpenMP thread{?s}.",
    .verbose = verbose
  )

  # -- compute in C++ ---------------------------------------------------------
  prev_threads <- get_omp_threads()
  on.exit(set_omp_threads(as.integer(prev_threads)), add = TRUE)
  # The compiled result has class "ba", whose `$` method is not needed here.
  ba_out <- unclass(bland_altman_cpp(
    group1 = group1[complete_pairs],
    group2 = group2[complete_pairs],
    loa_multiplier = loa_multiplier,
    mode = mode,
    conf_level = conf_level,
    n_threads = n_threads
  ))
  ba_out <- list(
    means = as.numeric(ba_out$means),
    diffs = as.numeric(ba_out$diffs),
    n_obs = as.integer(ba_out$based.on),
    lower.limit = as.numeric(ba_out$lower.limit),
    mean.diffs = as.numeric(ba_out$mean.diffs),
    upper.limit = as.numeric(ba_out$upper.limit),
    loa_multiplier = as.numeric(ba_out$loa_multiplier),
    critical.diff = as.numeric(ba_out$critical.diff),
    ci = .mc_ba_normalize_ci_lines(ba_out$CI.lines),
    mode = mode
  )
  attributes(ba_out) <- list(
    names = names(ba_out),
    class = "ba",
    method = "Bland-Altman",
    description = "Mean difference and limits of agreement with CIs",
    package = "matrixCorr",
    conf.level = conf_level,
    called.with = called.with
  )
  if (identical(limits, "percentile")) {
    found <- .mc_ba_percentile_limits(ba_out$diffs, loa_multiplier, conf_level)
    lines <- ba_out$ci
    lines[c("lower.limit.ci.lower", "lower.limit.ci.upper")] <- found$lower
    lines[c("upper.limit.ci.lower", "upper.limit.ci.upper")] <- found$upper
    # `$<-` is not defined for the class, so the list is edited without it.
    stored <- attributes(ba_out)
    core <- unclass(ba_out)
    core$lower.limit <- found$estimate[[1L]]
    core$upper.limit <- found$estimate[[2L]]
    core$ci <- lines
    core$limits <- "percentile"
    stored$names <- names(core)
    attributes(core) <- stored
    ba_out <- core
    attr(ba_out, "method") <- "Bland-Altman (percentile limits)"
    attr(ba_out, "description") <- "Mean difference and percentile limits of agreement with CIs"
    attr(ba_out, "ci.method") <- "fractional_order_statistics"
  }
  ba_out
}

# Regression-based limits (Bland and Altman 1999, section 3.2) fitted by
# maximum likelihood: D ~ N(a + b x, exp(c + g x)^2), with x the paired mean
# standardised by its sample mean and SD. Returns a "ba" object whose scalar
# fields hold the conditional values at the mean of the paired means.
.mc_ba_fit_linear <- function(group1, group2, loa_multiplier, mode,
                              conf_level, at) {
  if (!is.numeric(group1) || !is.numeric(group2)) {
    .mc_abort("{.arg group1} and {.arg group2} must be numeric vectors.",
              class = "matrixCorr_arg_error")
  }
  check_same_length(group1, group2, arg_x = "group1", arg_y = "group2")
  if (!is.numeric(loa_multiplier) || length(loa_multiplier) != 1L ||
      !is.finite(loa_multiplier) || loa_multiplier <= 0) {
    abort_bad_arg("loa_multiplier", message = "`{arg}` must be a positive scalar.")
  }
  if (!rlang::is_scalar_integerish(mode) || !(as.integer(mode) %in% c(1L, 2L))) {
    abort_bad_arg("mode", message = "must be 1 or 2.")
  }
  mode <- as.integer(mode)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    abort_bad_arg("conf_level", message = "`conf_level` must be in (0, 1).")
  }
  keep <- is.finite(group1) & is.finite(group2)
  n_drop <- sum(!keep)
  if (n_drop > 0L) {
    cli::cli_inform(
      "{.fn ba} removed {n_drop} pair{?s} with a missing or non-finite value; {sum(keep)} complete pair{?s} remain{?s/}."
    )
  }
  g1 <- as.numeric(group1[keep])
  g2 <- as.numeric(group2[keep])
  n <- length(g1)
  if (n < 10L) {
    abort_bad_arg("group1",
      message = "must provide at least ten complete pairs for {.code model = \"linear\"} (found {n}).",
      n_pairs = n
    )
  }
  means <- (g1 + g2) / 2
  diffs <- if (identical(mode, 1L)) g1 - g2 else g2 - g1
  center <- mean(means)
  spread <- stats::sd(means)
  if (!is.finite(spread) || spread <= 0) {
    abort_bad_arg("group1", message = "has no variation in the paired means, so a slope cannot be estimated.")
  }
  if (is.null(at)) {
    at <- as.numeric(stats::quantile(means, c(0.1, 0.5, 0.9), names = FALSE))
  }
  if (!is.numeric(at) || !length(at) || any(!is.finite(at))) {
    abort_bad_arg("at", message = "must be a numeric vector of finite paired-mean values.")
  }
  at <- as.numeric(at)

  fit <- tryCatch(
    ba_linear_cpp(diffs, (means - center) / spread),
    error = function(e) {
      .mc_abort(c(
        "The regression-based limits have no finite maximum-likelihood fit for these data.",
        "i" = "The SD slope diverges, which can happen with few pairs; use {.code model = \"constant\"} or more pairs.",
        "x" = "{conditionMessage(e)}"
      ))
    }
  )
  theta <- stats::setNames(as.numeric(fit$par), c("a", "b", "c", "g"))
  info <- fit$information
  ev <- eigen(info, symmetric = TRUE, only.values = TRUE)$values
  if (!isTRUE(fit$converged) || any(!is.finite(ev)) || min(ev) <= 0) {
    .mc_abort(c(
      "The regression-based Bland-Altman model did not converge to a maximum.",
      "i" = "Check for outlying pairs or use {.code model = \"constant\"}."
    ))
  }
  vcov <- solve(info)
  dimnames(vcov) <- list(names(theta), names(theta))

  if (n < 30L) {
    cli::cli_warn(c(
      "{.code model = \"linear\"} with {n} pairs: intervals and tests are approximate.",
      "i" = "With fewer than about 30 pairs the delta-method intervals undercover and the likelihood-ratio test is liberal."
    ))
  }
  conditional <- .mc_ba_linear_conditional(theta, vcov, at, center, spread,
                                           loa_multiplier, conf_level, n)
  centre_row <- .mc_ba_linear_conditional(theta, vcov, center, center, spread,
                                          loa_multiplier, conf_level, n)

  # Constant-variance, constant-mean ML fit for the likelihood-ratio test.
  sigma0 <- sqrt(mean((diffs - mean(diffs))^2))
  loglik0 <- -n / 2 * (log(2 * pi * sigma0^2) + 1)
  lrt <- 2 * (fit$loglik - loglik0)
  # Same small-sample scaling and t reference as the conditional intervals.
  se <- sqrt(n / (n - 4)) * sqrt(diag(vcov))
  z <- theta / se
  coefficients <- data.frame(
    term = c("intercept", "slope", "log_sd_intercept", "log_sd_slope"),
    scale = c("standardised", "standardised", "standardised", "standardised"),
    estimate = unname(theta),
    se = unname(se),
    statistic = unname(z),
    p_value = unname(2 * stats::pt(-abs(z), df = n - 4)),
    stringsAsFactors = FALSE
  )
  original <- c(
    intercept = unname(theta[["a"]] - theta[["b"]] * center / spread),
    slope = unname(theta[["b"]] / spread),
    log_sd_intercept = unname(theta[["c"]] - theta[["g"]] * center / spread),
    log_sd_slope = unname(theta[["g"]] / spread)
  )

  ci_lines <- c(
    lower.limit.ci.lower = centre_row$lo_lwr,
    lower.limit.ci.upper = centre_row$lo_upr,
    mean.diff.ci.lower = centre_row$bias_lwr,
    mean.diff.ci.upper = centre_row$bias_upr,
    upper.limit.ci.lower = centre_row$up_lwr,
    upper.limit.ci.upper = centre_row$up_upr
  )
  out <- structure(
    list(
      means = means,
      diffs = diffs,
      n_obs = as.integer(n),
      lower.limit = centre_row$loa_low,
      mean.diffs = centre_row$bias,
      upper.limit = centre_row$loa_up,
      loa_multiplier = as.numeric(loa_multiplier),
      critical.diff = as.numeric(loa_multiplier) * centre_row$sd_loa,
      ci = ci_lines,
      mode = mode,
      model = "linear",
      at = at,
      conditional = conditional,
      coefficients = coefficients,
      coefficients_original = original,
      vcov = vcov,
      center = center,
      spread = spread,
      loglik = as.numeric(fit$loglik),
      lrt = c(statistic = lrt, df = 2, p_value = stats::pchisq(lrt, 2, lower.tail = FALSE)),
      iterations = as.integer(fit$iterations)
    ),
    class = "ba"
  )
  attr(out, "method") <- "Bland-Altman (regression-based limits)"
  attr(out, "description") <- "Mean difference and limits of agreement as functions of the paired mean"
  attr(out, "package") <- "matrixCorr"
  attr(out, "conf.level") <- conf_level
  attr(out, "ci.method") <- "delta (observed information)"
  attr(out, "called.with") <- length(group1)
  out
}

# Conditional bias, SD and limits at paired-mean values `at`, with Wald
# intervals from the delta method on (a, b, c, g). With n pairs and four
# parameters, the standard errors are scaled by sqrt(n / (n - 4)) and the
# quantile is t with n - 4 degrees of freedom, a small-sample correction for
# the maximum-likelihood scale.
.mc_ba_linear_conditional <- function(theta, vcov, at, center, spread,
                                      loa_multiplier, conf_level, n) {
  u <- (at - center) / spread
  bias <- theta[["a"]] + theta[["b"]] * u
  sd <- exp(theta[["c"]] + theta[["g"]] * u)
  q <- stats::qt(1 - (1 - conf_level) / 2, df = n - 4)
  inflate <- sqrt(n / (n - 4))
  se_of <- function(grad) inflate * sqrt(rowSums((grad %*% vcov) * grad))
  zero <- rep(0, length(u))
  g_bias <- cbind(1, u, zero, zero)
  g_low <- cbind(1, u, -loa_multiplier * sd, -loa_multiplier * sd * u)
  g_up <- cbind(1, u, loa_multiplier * sd, loa_multiplier * sd * u)
  se_bias <- se_of(g_bias)
  se_low <- se_of(g_low)
  se_up <- se_of(g_up)
  low <- bias - loa_multiplier * sd
  up <- bias + loa_multiplier * sd
  data.frame(
    at = at,
    bias = bias,
    sd_loa = sd,
    loa_low = low,
    loa_up = up,
    bias_lwr = bias - q * se_bias,
    bias_upr = bias + q * se_bias,
    lo_lwr = low - q * se_low,
    lo_upr = low + q * se_low,
    up_lwr = up - q * se_up,
    up_upr = up + q * se_up,
    row.names = NULL
  )
}

.mc_ba_is_linear <- function(x) identical(unclass(x)$model, "linear")

.mc_ba_fit_matrix <- function(data,
                              loa_multiplier,
                              mode,
                              conf_level,
                              n_threads,
                              verbose,
                              limits = "sd") {
  if (is.data.frame(data)) {
    is_num <- vapply(data, is.numeric, logical(1))
    if (!any(is_num)) {
      abort_bad_arg("group1",
        message = "must contain at least two numeric columns when {.arg group2} is omitted."
      )
    }
    data <- data[is_num]
  }

  if (!is.matrix(data) && !is.data.frame(data)) {
    abort_bad_arg("group1",
      message = "must be a numeric matrix or data frame when {.arg group2} is omitted."
    )
  }
  if (is.matrix(data) && !is.numeric(data)) {
    abort_bad_arg("group1",
      message = "must be a numeric matrix when {.arg group2} is omitted."
    )
  }

  data_wide <- as.data.frame(data, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(data_wide) < 2L) {
    abort_bad_arg("group1",
      message = "must contain at least two numeric columns when {.arg group2} is omitted."
    )
  }
  methods <- names(data_wide)
  if (is.null(methods) || anyNA(methods) || any(methods == "")) {
    methods <- paste0("method", seq_len(ncol(data_wide)))
    names(data_wide) <- methods
  }

  if (!is.numeric(loa_multiplier) || length(loa_multiplier) != 1L || !is.finite(loa_multiplier) || loa_multiplier <= 0) {
    abort_bad_arg("loa_multiplier",
      message = "`{arg}` must be a positive scalar."
    )
  }
  if (!rlang::is_scalar_integerish(mode) || !(as.integer(mode) %in% c(1L, 2L))) {
    abort_bad_arg("mode",
      message = "must be 1 or 2."
    )
  }
  mode <- as.integer(mode)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    abort_bad_arg("conf_level",
      message = "`conf_level` must be in (0, 1)."
    )
  }
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  check_bool(verbose, arg = "verbose")

  if (isTRUE(verbose)) {
    inform_if_verbose(
      "Pairwise Bland-Altman: {ncol(data_wide)} methods -> {choose(ncol(data_wide), 2L)} pairs.",
      .verbose = TRUE
    )
  }

  mm <- length(methods)
  bias <- .make_named_matrix_ba(methods)
  sd_loa <- .make_named_matrix_ba(methods)
  loa_lower <- .make_named_matrix_ba(methods)
  loa_upper <- .make_named_matrix_ba(methods)
  width <- .make_named_matrix_ba(methods)
  n_mat <- .make_named_matrix_ba(methods, NA_integer_, "integer")
  mean_ci_low <- .make_named_matrix_ba(methods)
  mean_ci_high <- .make_named_matrix_ba(methods)
  lo_ci_low <- .make_named_matrix_ba(methods)
  lo_ci_high <- .make_named_matrix_ba(methods)
  hi_ci_low <- .make_named_matrix_ba(methods)
  hi_ci_high <- .make_named_matrix_ba(methods)

  for (i in 1:(mm - 1L)) for (j in (i + 1L):mm) {
    keep <- !is.na(data_wide[[i]]) & !is.na(data_wide[[j]])
    n_pair <- sum(keep)
    n_mat[i, j] <- n_pair
    n_mat[j, i] <- n_pair
    if (n_pair < 2L) {
      next
    }

    fit <- .mc_ba_fit_two(
      group1 = data_wide[[i]],
      group2 = data_wide[[j]],
      loa_multiplier = loa_multiplier,
      mode = mode,
      conf_level = conf_level,
      n_threads = n_threads,
      verbose = FALSE,
      limits = limits
    )

    md <- as.numeric(fit$mean.diffs)
    sdv <- as.numeric(fit$critical.diff) / as.numeric(fit$loa_multiplier)
    lo <- as.numeric(fit$lower.limit)
    hi <- as.numeric(fit$upper.limit)

    bias[i, j] <- md
    bias[j, i] <- -md
    sd_loa[i, j] <- sdv
    sd_loa[j, i] <- sdv
    loa_lower[i, j] <- lo
    loa_lower[j, i] <- -hi
    loa_upper[i, j] <- hi
    loa_upper[j, i] <- -lo
    width[i, j] <- hi - lo
    width[j, i] <- hi - lo

    mean_ci_low[i, j] <- as.numeric(fit$CI.lines[["mean.diff.ci.lower"]])
    mean_ci_high[i, j] <- as.numeric(fit$CI.lines[["mean.diff.ci.upper"]])
    lo_ci_low[i, j] <- as.numeric(fit$CI.lines[["lower.limit.ci.lower"]])
    lo_ci_high[i, j] <- as.numeric(fit$CI.lines[["lower.limit.ci.upper"]])
    hi_ci_low[i, j] <- as.numeric(fit$CI.lines[["upper.limit.ci.lower"]])
    hi_ci_high[i, j] <- as.numeric(fit$CI.lines[["upper.limit.ci.upper"]])

    mean_ci_low[j, i] <- -mean_ci_high[i, j]
    mean_ci_high[j, i] <- -mean_ci_low[i, j]
    lo_ci_low[j, i] <- -hi_ci_high[i, j]
    lo_ci_high[j, i] <- -hi_ci_low[i, j]
    hi_ci_low[j, i] <- -lo_ci_high[i, j]
    hi_ci_high[j, i] <- -lo_ci_low[i, j]
  }

  out <- structure(
    list(
      bias = bias,
      sd_loa = sd_loa,
      loa_lower = loa_lower,
      loa_upper = loa_upper,
      width = width,
      n = n_mat,
      mean_ci_low = mean_ci_low,
      mean_ci_high = mean_ci_high,
      loa_lower_ci_low = lo_ci_low,
      loa_lower_ci_high = lo_ci_high,
      loa_upper_ci_low = hi_ci_low,
      loa_upper_ci_high = hi_ci_high,
      methods = methods,
      loa_multiplier = loa_multiplier,
      mode = mode,
      data_wide = data_wide
    ),
    class = c("ba_matrix", "list")
  )
  attr(out, "method") <- "Bland-Altman"
  attr(out, "description") <- "Pairwise mean differences and limits of agreement with CIs"
  attr(out, "package") <- "matrixCorr"
  attr(out, "conf.level") <- conf_level
  if (identical(limits, "percentile")) {
    out$limits <- "percentile"
    attr(out, "method") <- "Bland-Altman (percentile limits)"
    attr(out, "ci.method") <- "fractional_order_statistics"
  }
  out
}

.mc_ba_normalize_ci_lines <- function(x) {
  out <- as.numeric(x)
  nms <- names(x)
  if (is.null(nms) && length(out) == 6L) {
    nms <- c(
      "lower.limit.ci.lower",
      "lower.limit.ci.upper",
      "mean.diff.ci.lower",
      "mean.diff.ci.upper",
      "upper.limit.ci.lower",
      "upper.limit.ci.upper"
    )
  }
  stats::setNames(out, nms)
}

.mc_ba_groups <- function(x) {
  means <- as.numeric(unclass(x)$means)
  diffs <- as.numeric(unclass(x)$diffs)
  mode <- as.integer(unclass(x)$mode %||% 1L)
  if (identical(mode, 2L)) {
    group1 <- means - diffs / 2
    group2 <- means + diffs / 2
  } else {
    group1 <- means + diffs / 2
    group2 <- means - diffs / 2
  }
  data.frame(group1 = group1, group2 = group2, check.names = FALSE)
}

.mc_ba_lines <- function(x) {
  c(
    lower.limit = as.numeric(unclass(x)$lower.limit),
    mean.diffs = as.numeric(unclass(x)$mean.diffs),
    upper.limit = as.numeric(unclass(x)$upper.limit)
  )
}

.mc_ba_ci_lines <- function(x) {
  ci <- .mc_ba_normalize_ci_lines(unclass(x)$ci %||% numeric())
  if (length(ci)) {
    return(ci)
  }
  numeric()
}

#' @export
names.ba <- function(x) {
  unique(c(
    names(unclass(x)),
    "based.on",
    "groups",
    "lines",
    "CI.lines"
  ))
}

#' @export
`$.ba` <- function(x, name) {
  core <- unclass(x)
  switch(name,
    based.on = core$n_obs,
    groups = .mc_ba_groups(x),
    lines = .mc_ba_lines(x),
    CI.lines = .mc_ba_ci_lines(x),
    core[[name]]
  )
}

#' @export
`[[.ba` <- function(x, i, ...) {
  if (is.numeric(i)) {
    nms <- names(x)
    if (length(i) != 1L || is.na(i) || i < 1L || i > length(nms)) {
      abort_bad_arg("i", message = "must be a valid component index.")
    }
    i <- nms[[i]]
  }
  `$.ba`(x, i)
}

#' @rdname ba
#' @method print ba
#' @param x A \code{"ba"} object.
#' @param digits Number of digits for estimates (default 3).
#' @param ci_digits Number of digits for CI bounds (default 3).
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param ... Unused.
#' @export
print.ba <- function(x, digits = 3, ci_digits = 3,
                     n = NULL, topn = NULL,
                     max_vars = NULL, width = NULL,
                     show_ci = NULL, ...) {
  check_inherits(x, "ba")
  show_ci <- .mc_resolve_show_ci(show_ci, context = "print")
  if (.mc_ba_is_linear(x)) {
    return(.mc_print_ba_linear(x, digits = digits, ci_digits = ci_digits,
                               show_ci = show_ci, n = n, topn = topn,
                               max_vars = max_vars, width = width, ...))
  }

  n_pairs <- as.integer(x$based.on)
  loa_multiplier <- as.numeric(x$loa_multiplier)
  cl  <- suppressWarnings(as.numeric(attr(x, "conf.level")))
  if (!is.finite(cl)) cl <- NA_real_

  # core numbers (as scalars)
  bias   <- as.numeric(x$mean.diffs)
  loa_lo <- as.numeric(x$lower.limit)
  loa_hi <- as.numeric(x$upper.limit)
  sd_d   <- as.numeric(x$critical.diff) / loa_multiplier
  loa_width <- loa_hi - loa_lo

  # CIs (robust extraction by name)
  cil <- function(nm) as.numeric(x$CI.lines[[nm]])
  bias_l <- cil("mean.diff.ci.lower"); bias_u <- cil("mean.diff.ci.upper")
  lo_l   <- cil("lower.limit.ci.lower"); lo_u <- cil("lower.limit.ci.upper")
  hi_l   <- cil("upper.limit.ci.lower"); hi_u <- cil("upper.limit.ci.upper")

  .mc_print_named_digest(
    c(
      based_on = n_pairs,
      loa_rule = if (.mc_ba_is_percentile(x)) .mc_ba_percentile_label(loa_multiplier) else
        sprintf("mean +/- %.3g * SD", loa_multiplier),
      if (identical(show_ci, "yes") && is.finite(cl)) c(ci = sprintf("%g%%", 100 * cl)),
      sd_diff = formatC(sd_d, format = "f", digits = digits),
      width = formatC(loa_width, format = "f", digits = digits)
    ),
    header = "Bland-Altman preview:"
  )
  cat("\n")

  # nicely aligned three-row table
  df <- data.frame(
    quantity = c("Mean difference", "Lower LoA", "Upper LoA"),
    estimate = c(bias, loa_lo, loa_hi),
    lwr      = c(bias_l, lo_l, hi_l),
    upr      = c(bias_u, lo_u, hi_u),
    check.names = FALSE,
    row.names   = NULL
  )
  df$estimate <- formatC(df$estimate, format = "f", digits = digits)
  if (identical(show_ci, "yes")) {
    df$lwr <- formatC(df$lwr, format = "f", digits = ci_digits)
    df$upr <- formatC(df$upr, format = "f", digits = ci_digits)
  } else {
    df$lwr <- NULL
    df$upr <- NULL
  }

  .mc_print_preview_table(
    df,
    n = .mc_coalesce(n, .mc_display_option("print_max_rows", 20L)),
    topn = .mc_coalesce(topn, .mc_display_option("print_topn", 5L)),
    max_vars = .mc_coalesce(max_vars, .mc_display_option("print_max_vars", NULL)),
    width = .mc_coalesce(width, getOption("width", 80L)),
    context = "print",
    full_hint = TRUE,
    summary_hint = TRUE,
    ...
  )
  invisible(x)
}

.mc_print_ba_linear <- function(x, digits, ci_digits, show_ci, n, topn,
                                max_vars, width, ...) {
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level")))
  lrt <- x$lrt
  .mc_print_named_digest(
    c(
      based_on = as.integer(x$based.on),
      model = "regression-based (mean and log SD linear in the paired mean)",
      loa_rule = sprintf("a + b x +/- %.3g * exp(c + g x), conditional on the paired mean", as.numeric(x$loa_multiplier)),
      if (identical(show_ci, "yes") && is.finite(cl)) c(ci = sprintf("%g%% pointwise (delta method, t with n - 4 df)", 100 * cl)),
      lrt_p = format.pval(lrt[["p_value"]], digits = 3)
    ),
    header = "Bland-Altman preview:"
  )
  cat("\n")
  cond <- x$conditional
  fmt <- function(v, d) formatC(v, format = "f", digits = d)
  k <- nrow(cond)
  idx <- rep(seq_len(k), each = 3L)
  df <- data.frame(
    at = fmt(cond$at[idx], digits),
    quantity = rep(c("Mean difference", "Lower LoA", "Upper LoA"), times = k),
    estimate = fmt(as.vector(rbind(cond$bias, cond$loa_low, cond$loa_up)), digits),
    lwr = fmt(as.vector(rbind(cond$bias_lwr, cond$lo_lwr, cond$up_lwr)), ci_digits),
    upr = fmt(as.vector(rbind(cond$bias_upr, cond$lo_upr, cond$up_upr)), ci_digits),
    check.names = FALSE,
    row.names = NULL
  )
  if (!identical(show_ci, "yes")) {
    df$lwr <- NULL
    df$upr <- NULL
  }
  .mc_print_preview_table(
    df,
    n = .mc_coalesce(n, .mc_display_option("print_max_rows", 20L)),
    topn = .mc_coalesce(topn, .mc_display_option("print_topn", 5L)),
    max_vars = .mc_coalesce(max_vars, .mc_display_option("print_max_vars", NULL)),
    width = .mc_coalesce(width, getOption("width", 80L)),
    context = "print",
    full_hint = TRUE,
    summary_hint = TRUE,
    ...
  )
  invisible(x)
}

#' @rdname ba
#' @method summary ba
#' @param object A \code{"ba"} object.
#' @export
summary.ba <- function(object,
                       digits = 3,
                       ci_digits = 3,
                       ...) {
  check_inherits(object, "ba")
  if (.mc_ba_is_linear(object)) {
    return(.mc_summary_ba_linear(object, digits = digits, ci_digits = ci_digits))
  }

  cil <- function(nm) as.numeric(object$CI.lines[[nm]])

  out <- data.frame(
    n_obs          = as.integer(object$based.on),
    bias           = round(as.numeric(object$mean.diffs), digits),
    sd_loa         = round(as.numeric(object$critical.diff) / as.numeric(object$loa_multiplier), digits),
    loa_low        = round(as.numeric(object$lower.limit), digits),
    loa_up         = round(as.numeric(object$upper.limit), digits),
    width          = round(as.numeric(object$upper.limit - object$lower.limit), digits),
    loa_multiplier = round(as.numeric(object$loa_multiplier), digits),
    bias_lwr       = round(cil("mean.diff.ci.lower"), ci_digits),
    bias_upr       = round(cil("mean.diff.ci.upper"), ci_digits),
    lo_lwr         = round(cil("lower.limit.ci.lower"), ci_digits),
    lo_upr         = round(cil("lower.limit.ci.upper"), ci_digits),
    up_lwr         = round(cil("upper.limit.ci.lower"), ci_digits),
    up_upr         = round(cil("upper.limit.ci.upper"), ci_digits),
    check.names = FALSE
  )
  if (.mc_ba_is_percentile(object)) out$limits <- "percentile"

  out <- .mc_finalize_summary_df(out, class_name = "summary.ba")
  attr(out, "conf.level") <- suppressWarnings(as.numeric(attr(object, "conf.level")))
  attr(out, "digits") <- digits
  attr(out, "ci_digits") <- ci_digits
  out
}

#' @rdname ba
#' @method print summary.ba
#' @param ... Passed to \code{\link[base]{print.data.frame}}.
#' @export
print.summary.ba <- function(x, digits = NULL, n = NULL,
                             topn = NULL, max_vars = NULL,
                             width = NULL, show_ci = NULL, ...) {
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level")))
  show_ci <- .mc_resolve_show_ci(show_ci, context = "summary")
  linear <- "at" %in% names(x)
  header <- .mc_header_with_ci(
    if (linear) "Bland-Altman, regression-based limits (two methods)" else "Bland-Altman (two methods)",
    cl, show_ci
  )
  .mc_print_sectioned_table(
    x,
    sections = list(
      list(
        title = if (linear) "Conditional agreement estimates" else "Agreement estimates",
        cols = c(if (linear) "at", "n_obs", "bias", "sd_loa", "loa_low", "loa_up", "width", "loa_multiplier",
                 if ("limits" %in% names(x)) "limits")
      ),
      list(
        title = "Confidence intervals",
        cols = c("bias_lwr", "bias_upr", "lo_lwr", "lo_upr", "up_lwr", "up_upr")
      )
    ),
    header = header,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    print_overview = FALSE,
    ...
  )
  coefs <- attr(x, "coefficients", exact = TRUE)
  if (linear && is.data.frame(coefs)) {
    .mc_ba_print_linear_tests(coefs, attr(x, "lrt", exact = TRUE))
  }
  invisible(x)
}

.mc_ba_print_linear_tests <- function(coefs, lrt) {
  cat("\nModel: difference ~ N(a + b x, exp(c + g x)^2), x = standardised paired mean\n")
  shown <- data.frame(
    term = coefs$term,
    estimate = formatC(coefs$estimate, format = "f", digits = 4),
    se = formatC(coefs$se, format = "f", digits = 4),
    t = formatC(coefs$statistic, format = "f", digits = 2),
    p_value = format.pval(coefs$p_value, digits = 3),
    check.names = FALSE
  )
  print(shown, row.names = FALSE, right = TRUE)
  if (length(lrt) == 3L && all(is.finite(lrt))) {
    cat(sprintf("Likelihood-ratio test against constant bias and SD: chi-squared = %.3f, df = %d, p = %s\n",
                lrt[["statistic"]], as.integer(lrt[["df"]]), format.pval(lrt[["p_value"]], digits = 3)))
  }
  cat("A slope can also reflect unequal method variances: Cov(D, M) = [Var(X) - Var(Y)] / 2.\n")
  invisible(NULL)
}

.mc_summary_ba_linear <- function(object, digits = 3, ci_digits = 3) {
  cond <- object$conditional
  out <- data.frame(
    at = round(cond$at, digits),
    n_obs = as.integer(object$based.on),
    bias = round(cond$bias, digits),
    sd_loa = round(cond$sd_loa, digits),
    loa_low = round(cond$loa_low, digits),
    loa_up = round(cond$loa_up, digits),
    width = round(cond$loa_up - cond$loa_low, digits),
    loa_multiplier = round(as.numeric(object$loa_multiplier), digits),
    bias_lwr = round(cond$bias_lwr, ci_digits),
    bias_upr = round(cond$bias_upr, ci_digits),
    lo_lwr = round(cond$lo_lwr, ci_digits),
    lo_upr = round(cond$lo_upr, ci_digits),
    up_lwr = round(cond$up_lwr, ci_digits),
    up_upr = round(cond$up_upr, ci_digits),
    check.names = FALSE
  )
  out <- .mc_finalize_summary_df(out, class_name = "summary.ba")
  attr(out, "conf.level") <- suppressWarnings(as.numeric(attr(object, "conf.level")))
  attr(out, "digits") <- digits
  attr(out, "ci_digits") <- ci_digits
  attr(out, "coefficients") <- object$coefficients
  attr(out, "lrt") <- object$lrt
  out
}

#' @rdname ba
#' @method plot ba
#' @param x A \code{"ba"} object.
#' @param title Plot title.
#' @param subtitle Optional subtitle. If NULL, shows n and LoA summary.
#' @param point_alpha Point transparency.
#' @param point_size Point size.
#' @param line_size Line width for mean/LoA.
#' @param shade_ci Logical; if TRUE, draw shaded CI bands instead of 6 dashed
#' lines.
#' @param shade_alpha Transparency of CI bands.
#' @param smoother One of "none", "loess" or "lm", for a line through the differences.
#'   Either line only describes the plotted points. The fitted trend is that of
#'   `ba(model = "linear")`.
#' @param symmetrize_y Logical; if TRUE, y-axis centred at mean difference
#' with symmetric limits.
#' @param show_value Logical; included for a consistent plotting interface.
#'   Bland-Altman plots do not overlay numeric cell values, so this argument
#'   currently has no effect.
#' @param ... Passed to \code{ggplot2::theme()} (ggplot path) or \code{plot()}.
#' @importFrom graphics abline lines par rect
#' @export
plot.ba <- function(x,
                    title = "Bland-Altman Plot",
                    subtitle = NULL,
                    point_alpha = 0.7,
                    point_size  = 2.2,
                    line_size   = 0.8,
                    shade_ci    = TRUE,
                    shade_alpha = 0.08,
                    smoother    = c("none", "loess", "lm"),
                    symmetrize_y = TRUE,
                    show_value = TRUE,
                    ...) {
  check_inherits(x, "ba")
  check_bool(show_value, arg = "show_value")
  smoother <- .mc_match_arg(smoother)
  if (.mc_ba_is_linear(x)) {
    return(.mc_plot_ba_linear(x, title = title, subtitle = subtitle,
                              point_alpha = point_alpha, point_size = point_size,
                              line_size = line_size, shade_ci = shade_ci,
                              shade_alpha = shade_alpha, smoother = smoother, ...))
  }

  means <- as.numeric(x$means)
  diffs <- as.numeric(x$diffs)

  # scalars
  md    <- as.numeric(x$mean.diffs)
  loaL  <- as.numeric(x$lower.limit)
  loaU  <- as.numeric(x$upper.limit)
  loa_multiplier <- as.numeric(x$loa_multiplier)
  n     <- as.integer(x$based.on)
  sd_d  <- as.numeric(x$critical.diff) / loa_multiplier
  cl    <- suppressWarnings(as.numeric(attr(x, "conf.level")))
  ci    <- function(nm) as.numeric(x$CI.lines[[nm]])

  # A band needs both of its ends; percentile limits may lack the outer one.
  band_lines <- list(
    c("mean.diff.ci.lower", "mean.diff.ci.upper"),
    c("lower.limit.ci.lower", "lower.limit.ci.upper"),
    c("upper.limit.ci.lower", "upper.limit.ci.upper")
  )
  bands <- Filter(function(b) all(is.finite(b)), lapply(band_lines, function(nm) c(ci(nm[1L]), ci(nm[2L]))))
  ends <- c(vapply(unlist(band_lines), ci, numeric(1)))
  ends <- unname(ends[is.finite(ends)])

  if (is.null(subtitle)) {
    loa_name <- if (.mc_ba_is_percentile(x)) "percentile LoA" else "LoA"
    subtitle <- if (is.finite(cl)) {
      sprintf("n = %d; mean diff = %.2f; %s = [%.2f, %.2f]; %g%% CI shown",
              n, md, loa_name, loaL, loaU, 100*cl)
    } else {
      sprintf("n = %d; mean diff = %.2f; %s = [%.2f, %.2f]",
              n, md, loa_name, loaL, loaU)
    }
  }

  # y limits (symmetric around md if requested)
  y_rng <- range(c(diffs, loaL, loaU), na.rm = TRUE)
  if (isTRUE(symmetrize_y)) {
    half <- max(abs(y_rng - md))
    y_rng <- c(md - half, md + half)
  }

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    ## ---------- Base fallback ----------
    plot(means, diffs,
         xlab = "Mean of methods", ylab = "Difference between methods",
         main = title, sub = subtitle,
         pch = 16, cex = point_size / 2.2,
         col = grDevices::gray(0.2, alpha = point_alpha),
         ylim = y_rng, ...)
    # shaded CI bands (rectangles)
    if (shade_ci) {
      usr <- par("usr")
      for (band in bands) {
        rect(xleft = usr[1], xright = usr[2], ybottom = band[1L], ytop = band[2L],
             border = NA, col = grDevices::gray(0.2, alpha = shade_alpha))
      }
    } else {
      abline(h = ends, lty = 2)
    }
    # reference & main lines
    abline(h = 0,   col = "grey70", lty = 3)
    abline(h = md,  lwd = line_size * 1.4)
    abline(h = loaL, lwd = line_size * 1.2)
    abline(h = loaU, lwd = line_size * 1.2)

    # optional smoother
    if (smoother != "none") {
      fit <- if (smoother == "lm") stats::lm(diffs ~ means) else stats::loess(diffs ~ means)
      xs <- seq(min(means), max(means), length.out = 200)
      ys <- stats::predict(fit, newdata = data.frame(means = xs))
      lines(xs, ys, lty = 1, col = "grey40")
    }
    return(invisible(NULL))
  }

  ## ---------- ggplot path ----------
  df <- data.frame(means = means, diffs = diffs)
  xr <- range(means, na.rm = TRUE)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = means, y = diffs))

  if (shade_ci) {
    for (band in bands) {
      p <- p + ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = band[1L], ymax = band[2L],
                                 alpha = shade_alpha)
    }
  } else {
    p <- p + ggplot2::geom_hline(yintercept = ends, linetype = "dashed")
  }

  p <- p +
    ggplot2::geom_point(alpha = point_alpha, size = point_size) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dotted", color = "grey40") +
    ggplot2::geom_hline(yintercept = md,   linewidth = line_size) +
    ggplot2::geom_hline(yintercept = loaL, linewidth = line_size) +
    ggplot2::geom_hline(yintercept = loaU, linewidth = line_size)

  if (smoother == "lm") {
    p <- p + ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.7)
  } else if (smoother == "loess") {
    p <- p + ggplot2::geom_smooth(method = "loess", se = FALSE, linewidth = 0.7, span = 0.9)
  }

  p <- p +
    ggplot2::coord_cartesian(ylim = y_rng, expand = TRUE) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), ...) +
    ggplot2::labs(title = title, subtitle = subtitle,
                  x = "Mean of methods", y = "Difference between methods")

  p
}

.mc_plot_ba_linear <- function(x, title, subtitle, point_alpha, point_size,
                               line_size, shade_ci, shade_alpha, smoother, ...) {
  means <- as.numeric(x$means)
  diffs <- as.numeric(x$diffs)
  grid <- seq(min(means), max(means), length.out = 200L)
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level")))
  band <- .mc_ba_linear_conditional(
    stats::setNames(x$coefficients$estimate, c("a", "b", "c", "g")), x$vcov,
    grid, x$center, x$spread, as.numeric(x$loa_multiplier),
    if (is.finite(cl)) cl else 0.95, as.integer(x$based.on)
  )
  if (is.null(subtitle)) {
    subtitle <- sprintf(
      "n = %d; limits vary with the paired mean (LRT p = %s)%s",
      as.integer(x$based.on), format.pval(x$lrt[["p_value"]], digits = 3),
      if (isTRUE(shade_ci) && is.finite(cl)) sprintf("; pointwise %g%% CI shaded", 100 * cl) else ""
    )
  }
  y_rng <- range(c(diffs, band$lo_lwr, band$up_upr), na.rm = TRUE)
  pairs <- list(c("bias_lwr", "bias_upr"), c("lo_lwr", "lo_upr"), c("up_lwr", "up_upr"))

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    plot(means, diffs, xlab = "Mean of methods", ylab = "Difference between methods",
         main = title, sub = subtitle, pch = 16, cex = point_size / 2.2,
         col = grDevices::gray(0.2, alpha = point_alpha), ylim = y_rng, ...)
    if (isTRUE(shade_ci)) {
      shade <- grDevices::gray(0.2, alpha = shade_alpha)
      for (pair in pairs) {
        graphics::polygon(c(grid, rev(grid)), c(band[[pair[1]]], rev(band[[pair[2]]])),
                          border = NA, col = shade)
      }
    }
    abline(h = 0, col = "grey70", lty = 3)
    lines(grid, band$bias, lwd = line_size * 1.4)
    lines(grid, band$loa_low, lwd = line_size * 1.2)
    lines(grid, band$loa_up, lwd = line_size * 1.2)
    if (smoother != "none") {
      fit <- if (smoother == "lm") stats::lm(diffs ~ means) else stats::loess(diffs ~ means)
      lines(grid, stats::predict(fit, newdata = data.frame(means = grid)), col = "grey40")
    }
    return(invisible(NULL))
  }

  df <- data.frame(means = means, diffs = diffs)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$means, y = .data$diffs))
  if (isTRUE(shade_ci)) {
    for (pair in pairs) {
      ribbon <- data.frame(means = grid, lo = band[[pair[1]]], hi = band[[pair[2]]])
      p <- p + ggplot2::geom_ribbon(
        data = ribbon,
        ggplot2::aes(x = .data$means, ymin = .data$lo, ymax = .data$hi),
        inherit.aes = FALSE, alpha = shade_alpha
      )
    }
  }
  curves <- data.frame(means = rep(grid, 3L),
                       value = c(band$bias, band$loa_low, band$loa_up),
                       line = rep(c("bias", "lower", "upper"), each = length(grid)))
  p <- p +
    ggplot2::geom_point(alpha = point_alpha, size = point_size) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dotted", color = "grey40") +
    ggplot2::geom_line(data = curves,
                       ggplot2::aes(x = .data$means, y = .data$value, group = .data$line),
                       inherit.aes = FALSE, linewidth = line_size)
  if (smoother == "lm") {
    p <- p + ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.7)
  } else if (smoother == "loess") {
    p <- p + ggplot2::geom_smooth(method = "loess", se = FALSE, linewidth = 0.7, span = 0.9)
  }
  p +
    ggplot2::coord_cartesian(ylim = y_rng, expand = TRUE) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), ...) +
    ggplot2::labs(title = title, subtitle = subtitle,
                  x = "Mean of methods", y = "Difference between methods")
}

#' @rdname ba
#' @method print ba_matrix
#' @param x A \code{"ba_matrix"} object.
#' @param style Show the pairwise result as \code{"pairs"} or \code{"matrices"}.
#' @export
print.ba_matrix <- function(x,
                            digits = 3,
                            ci_digits = 3,
                            n = NULL,
                            topn = NULL,
                            max_vars = NULL,
                            width = NULL,
                            show_ci = NULL,
                            style = c("pairs", "matrices"),
                            ...) {
  check_inherits(x, "ba_matrix")
  style <- .mc_match_arg(style)
  show_ci <- .mc_resolve_show_ci(show_ci, context = "print")
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level")))

  if (style == "matrices") {
    .mc_print_named_digest(
      c(
        methods = length(x$methods),
        mode = if (identical(as.integer(x$mode), 1L)) "row - column" else "column - row",
        if (identical(show_ci, "yes") && is.finite(cl)) c(ci = sprintf("%g%%", 100 * cl)),
        components = "bias, sd_loa, loa_low, loa_up, width, n"
      ),
      header = "Bland-Altman matrix preview:"
    )
    cat("\nPrimary component: bias\n\n")
    .mc_print_preview_matrix(
      x$bias,
      digits = digits,
      n = .mc_coalesce(n, .mc_display_option("print_max_rows", 20L)),
      topn = .mc_coalesce(topn, .mc_display_option("print_topn", 5L)),
      max_vars = .mc_coalesce(max_vars, .mc_display_option("print_max_vars", NULL)),
      width = .mc_coalesce(width, getOption("width", 80L)),
      context = "print",
      full_hint = TRUE,
      summary_hint = TRUE,
      ...
    )
    return(invisible(x))
  }

  sm <- summary(x, digits = digits, ci_digits = ci_digits)
  cols <- c("item1", "item2", "bias", "sd_loa", "loa_low", "loa_up", "width", "n_obs")
  df <- as.data.frame(sm)[, cols[cols %in% names(sm)], drop = FALSE]
  header <- .mc_header_with_ci(
    sprintf("Bland-Altman%s (%s)", if (.mc_ba_is_percentile(x)) ", percentile limits" else "",
            "item1 - item2"),
    cl,
    show_ci
  )
  .mc_print_summary_table(
    df,
    header = header,
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    print_overview = FALSE,
    ...
  )
  invisible(x)
}

#' @rdname ba
#' @method summary ba_matrix
#' @export
summary.ba_matrix <- function(object,
                              digits = 3,
                              ci_digits = 3,
                              ...) {
  check_inherits(object, "ba_matrix")
  methods <- object$methods
  m <- length(methods)

  # The matrices hold row minus column for mode 1 and column minus row for
  # mode 2. The table names the methods so that bias is item1 - item2.
  flip <- identical(as.integer(object$mode), 2L)
  rows <- vector("list", m * (m - 1L) / 2L)
  k <- 0L
  for (i in 1:(m - 1L)) for (j in (i + 1L):m) {
    k <- k + 1L
    rows[[k]] <- list(
      method1 = methods[if (flip) j else i],
      method2 = methods[if (flip) i else j],
      bias = round(object$bias[i, j], digits),
      sd_loa = round(object$sd_loa[i, j], digits),
      loa_low = round(object$loa_lower[i, j], digits),
      loa_up = round(object$loa_upper[i, j], digits),
      width = round(object$width[i, j], digits),
      n_obs = suppressWarnings(as.integer(object$n[i, j])),
      loa_multiplier = round(as.numeric(object$loa_multiplier), digits),
      bias_lwr = round(object$mean_ci_low[i, j], ci_digits),
      bias_upr = round(object$mean_ci_high[i, j], ci_digits),
      lo_lwr = round(object$loa_lower_ci_low[i, j], ci_digits),
      lo_upr = round(object$loa_lower_ci_high[i, j], ci_digits),
      up_lwr = round(object$loa_upper_ci_low[i, j], ci_digits),
      up_upr = round(object$loa_upper_ci_high[i, j], ci_digits)
    )
  }

  rows <- do.call(rbind.data.frame, rows)
  if (.mc_ba_is_percentile(object)) rows$limits <- "percentile"
  out <- .mc_finalize_summary_df(rows, class_name = "summary.ba_matrix")
  attr(out, "conf.level") <- suppressWarnings(as.numeric(attr(object, "conf.level")))
  attr(out, "mode") <- as.integer(object$mode)
  out
}

#' @rdname ba
#' @method print summary.ba_matrix
#' @export
print.summary.ba_matrix <- function(x, digits = NULL, n = NULL,
                                    topn = NULL, max_vars = NULL,
                                    width = NULL, show_ci = NULL, ...) {
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level")))
  show_ci <- .mc_resolve_show_ci(show_ci, context = "summary")
  header <- .mc_header_with_ci(
    "Bland-Altman (pairwise item1 - item2)",
    cl,
    show_ci
  )
  .mc_print_sectioned_table(
    x,
    sections = list(
      list(
        title = "Agreement estimates",
        cols = c("item1", "item2", "n_obs", "bias", "sd_loa", "loa_low", "loa_up", "width", "loa_multiplier",
                 if ("limits" %in% names(x)) "limits")
      ),
      list(
        title = "Confidence intervals",
        cols = c("bias_lwr", "bias_upr", "lo_lwr", "lo_upr", "up_lwr", "up_upr")
      )
    ),
    header = header,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    print_overview = FALSE,
    ...
  )
  invisible(x)
}

#' @rdname ba
#' @method plot ba_matrix
#' @param pairs Optional character vector of pair labels to display.
#' @param against Optional single method name; if supplied, only contrasts
#'   involving that method are plotted.
#' @param facet_scales Either \code{"free_y"} (default) or \code{"fixed"}.
#' @export
plot.ba_matrix <- function(x,
                           pairs = NULL,
                           against = NULL,
                           facet_scales = c("free_y", "fixed"),
                           title = "Bland-Altman (pairwise)",
                           point_alpha = 0.6,
                           point_size = 1.8,
                           line_size = 0.7,
                           shade_ci = TRUE,
                           shade_alpha = 0.08,
                           smoother = c("none", "loess", "lm"),
                           show_value = TRUE,
                           ...) {
  check_inherits(x, "ba_matrix")
  check_bool(show_value, arg = "show_value")
  facet_scales <- .mc_match_arg(facet_scales)
  smoother <- .mc_match_arg(smoother)
  methods <- x$methods
  mode <- as.integer(x$mode %||% 1L)
  m <- length(methods)
  lab_pair <- function(i, j) {
    if (identical(mode, 2L)) {
      paste(methods[j], "\u2212", methods[i])
    } else {
      paste(methods[i], "\u2212", methods[j])
    }
  }

  idx_upper <- which(upper.tri(matrix(NA_real_, m, m)), arr.ind = TRUE)
  all_pairs <- data.frame(
    i = idx_upper[, 1],
    j = idx_upper[, 2],
    lab = lab_pair(idx_upper[, 1], idx_upper[, 2]),
    stringsAsFactors = FALSE
  )

  if (!is.null(against)) {
    if (!against %in% methods) {
      abort_bad_arg("against",
        message = "must be one of: {methods*?{, }{ and }}.",
        methods = methods
      )
    }
    hit <- match(against, methods)
    keep_against <- all_pairs[["i"]] == hit | all_pairs[["j"]] == hit
    all_pairs <- all_pairs[keep_against, , drop = FALSE]
  } else if (!is.null(pairs)) {
    keep_pairs <- all_pairs[["lab"]] %in% pairs
    all_pairs <- all_pairs[keep_pairs, , drop = FALSE]
    if (!nrow(all_pairs)) {
      abort_bad_arg("pairs",
        message = "None of the requested pairs matched available contrasts."
      )
    }
  }
  pairs_order <- all_pairs$lab

  bands <- data.frame(
    pair = lab_pair(idx_upper[, 1], idx_upper[, 2]),
    md = as.vector(x$bias[idx_upper]),
    loaL = as.vector(x$loa_lower[idx_upper]),
    loaU = as.vector(x$loa_upper[idx_upper]),
    md_l = as.vector(x$mean_ci_low[idx_upper]),
    md_u = as.vector(x$mean_ci_high[idx_upper]),
    lo_l = as.vector(x$loa_lower_ci_low[idx_upper]),
    lo_u = as.vector(x$loa_lower_ci_high[idx_upper]),
    hi_l = as.vector(x$loa_upper_ci_low[idx_upper]),
    hi_u = as.vector(x$loa_upper_ci_high[idx_upper]),
    stringsAsFactors = FALSE
  )
  bands <- bands[bands$pair %in% pairs_order, , drop = FALSE]
  bands$pair <- factor(bands$pair, levels = pairs_order)

  pts <- do.call(rbind, lapply(seq_len(nrow(all_pairs)), function(k) {
    i <- all_pairs$i[k]
    j <- all_pairs$j[k]
    a <- x$data_wide[[i]]
    b <- x$data_wide[[j]]
    keep <- !is.na(a) & !is.na(b)
    if (!any(keep)) {
      return(NULL)
    }
    means <- (a[keep] + b[keep]) / 2
    diffs <- if (identical(mode, 2L)) b[keep] - a[keep] else a[keep] - b[keep]
    data.frame(pair = all_pairs$lab[k], means = means, diffs = diffs, stringsAsFactors = FALSE)
  }))
  if (!is.null(pts) && nrow(pts)) {
    pts$pair <- factor(pts$pair, levels = pairs_order)
  } else {
    pts <- NULL
  }

  p <- ggplot2::ggplot() + ggplot2::facet_wrap(~ pair, scales = facet_scales)
  p <- p +
    ggplot2::geom_blank(data = bands, ggplot2::aes(x = 0, y = md)) +
    ggplot2::geom_blank(data = bands, ggplot2::aes(x = 0, y = loaL)) +
    ggplot2::geom_blank(data = bands, ggplot2::aes(x = 0, y = loaU))

  if (shade_ci) {
    p <- p +
      ggplot2::geom_rect(data = bands[is.finite(bands$md_l) & is.finite(bands$md_u), ], ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = md_l, ymax = md_u),
                         inherit.aes = FALSE, alpha = shade_alpha) +
      ggplot2::geom_rect(data = bands[is.finite(bands$lo_l) & is.finite(bands$lo_u), ], ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = lo_l, ymax = lo_u),
                         inherit.aes = FALSE, alpha = shade_alpha) +
      ggplot2::geom_rect(data = bands[is.finite(bands$hi_l) & is.finite(bands$hi_u), ], ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = hi_l, ymax = hi_u),
                         inherit.aes = FALSE, alpha = shade_alpha)
  } else {
    p <- p +
      ggplot2::geom_hline(data = bands[is.finite(bands$md_l), ], ggplot2::aes(yintercept = md_l), linetype = "dashed") +
      ggplot2::geom_hline(data = bands[is.finite(bands$md_u), ], ggplot2::aes(yintercept = md_u), linetype = "dashed") +
      ggplot2::geom_hline(data = bands[is.finite(bands$lo_l), ], ggplot2::aes(yintercept = lo_l), linetype = "dashed") +
      ggplot2::geom_hline(data = bands[is.finite(bands$lo_u), ], ggplot2::aes(yintercept = lo_u), linetype = "dashed") +
      ggplot2::geom_hline(data = bands[is.finite(bands$hi_l), ], ggplot2::aes(yintercept = hi_l), linetype = "dashed") +
      ggplot2::geom_hline(data = bands[is.finite(bands$hi_u), ], ggplot2::aes(yintercept = hi_u), linetype = "dashed")
  }

  p <- p +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.35, linetype = "dotted", colour = "grey40") +
    ggplot2::geom_hline(data = bands, ggplot2::aes(yintercept = md), linewidth = line_size) +
    ggplot2::geom_hline(data = bands, ggplot2::aes(yintercept = loaL), linewidth = line_size) +
    ggplot2::geom_hline(data = bands, ggplot2::aes(yintercept = loaU), linewidth = line_size)

  if (!is.null(pts)) {
    p <- p + ggplot2::geom_point(data = pts, ggplot2::aes(x = means, y = diffs),
                                 alpha = point_alpha, size = point_size)
    if (smoother == "lm") {
      p <- p + ggplot2::geom_smooth(data = pts, ggplot2::aes(x = means, y = diffs),
                                    method = "lm", se = FALSE, linewidth = 0.7)
    } else if (smoother == "loess") {
      p <- p + ggplot2::geom_smooth(data = pts, ggplot2::aes(x = means, y = diffs),
                                    method = "loess", se = FALSE, linewidth = 0.7, span = 0.9)
    }
  }

  p +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), ...) +
    ggplot2::labs(
      title = title,
      x = if (!is.null(pts)) "Mean of methods" else NULL,
      y = if (identical(mode, 2L)) "Difference (column - row)" else "Difference (row - column)"
    )
}
