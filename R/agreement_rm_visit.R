#' @title Lin's CCC and limits of agreement at matched visits
#'
#' @description
#' Computes Lin's concordance correlation coefficient (CCC), bias, and limits
#' of agreement (LoA) for two readings taken on the same subject at the
#' same visit. The fit uses all supplied readings in the joint mixed-effects
#' model described in [agreement_rm_avg()].
#'
#' @inheritParams agreement_rm_avg
#' @param visits Vector of visit labels. If \code{NULL} (default), use all
#'   visits at which at least one subject was measured by both methods. An
#'   explicitly selected visit can have no observed pair if its mean
#'   difference and covariance are estimable from the observed design.
#' @param weights Numeric vector. Named weights are aligned to visit labels.
#'   Unnamed weights follow the order of the selected visits. Weights must be
#'   finite and nonnegative, with a positive sum. They are normalised to sum
#'   to one. The default gives equal weight to the selected visits. Visits
#'   with zero weight have missing fitted moments in the output.
#'
#' @details
#' \strong{Method order.} The order follows the observed factor levels of
#' \code{method}. Other inputs are converted using [factor()]. Bias and LoA
#' are for method 1 minus method 2, or the reverse with \code{mode = 2}.
#'
#' \strong{Concordance correlation coefficient.} With several selected visits,
#' draw a visit using weights \eqn{w_t}. Use the same selected visit for the
#' paired and independent-subject comparisons. Let \eqn{b_t} be the fitted
#' mean difference, \eqn{V_{1t}} and \eqn{V_{2t}} the marginal variances,
#' and \eqn{C_t} the covariance at visit \eqn{t}. The CCC is
#' \deqn{\frac{2\sum_t w_t C_t}{\sum_t w_t(V_{1t}+V_{2t}+b_t^2)}.}
#' Each selected visit contributes its squared bias. To compare two subject
#' averages over shared visits, use [agreement_rm_avg()] with
#' \code{schedule = "matched"}.
#'
#' \strong{Limits of agreement.} The bias is \eqn{\sum_t w_t b_t}. The LoA are
#' central quantiles of the visit-weighted mixture of difference
#' distributions with means \eqn{b_t} and variances
#' \eqn{V_{1t}+V_{2t}-2C_t}. At a single visit, these are Gaussian limits
#' for one pair of readings.
#'
#' @return A list of class \code{"agreement_rm_visit"} with components:
#' \itemize{
#'   \item \code{estimates}: a row with the method labels, CCC
#'     (\code{estimate}), \code{bias}, \code{lower_limit}, and
#'     \code{upper_limit}. [estimate()] and [tidy()] return this table.
#'   \item \code{visits}: selected visit labels, normalised weights, counts
#'     of observed complete pairs, and fitted moments.
#'   \item \code{loa_level}, \code{mode}: the LoA coverage probability and
#'     the direction of the differences.
#'   \item \code{fit}: fitting sample counts, GLS coefficients, variance
#'     components, and \code{converged}.
#' }
#' The paired means and differences at positively weighted visits are
#' retained for Bland-Altman plots.
#' When \code{ci = TRUE}, [confint()] returns pointwise confidence intervals
#' for CCC and both LoA endpoints. [ci()] also returns their joint covariance.
#' The large-sample delta calculation holds the visit weights fixed. CCC bounds
#' are restricted to \eqn{[0,1]}. The standard errors assume normal random
#' effects and errors. Skewed or heavy tailed subject effects make the intervals
#' too narrow at any sample size. See [agreement_rm_avg()] for fit diagnostics.
#'
#' @references
#' Lin LI-K (1989). A concordance correlation coefficient to evaluate
#' reproducibility. \emph{Biometrics}, 45(1), 255-268.
#' \doi{10.2307/2532051}
#'
#' Bland JM, Altman DG (1999). Measuring agreement in method comparison studies.
#' \emph{Statistical Methods in Medical Research}, 8(2), 135-160.
#' \doi{10.1177/096228029900800204}
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [agreement_rm_avg()], [ccc_rm_reml()], [ba_rm()]
#' @examples
#' # Two methods read at three visits. Their difference changes sign between
#' # the first and the second visit.
#' set.seed(24)
#' data <- expand.grid(id = 1:20, visit = 1:3, method = c("A", "B"))
#' id_effect <- rnorm(20)
#' data$y <- id_effect[data$id] + data$visit +
#'   (data$method == "B") * c(1, -1, 0)[data$visit] + rnorm(nrow(data), sd = 0.4)
#' # Use 95% limits of agreement and 90% confidence intervals.
#' fit <- agreement_rm_visit(data, "y", "id", "method", "visit",
#'                           visits = c(1, 2), weights = c(1, 2),
#'                           interaction = TRUE, ci = TRUE, conf_level = 0.90, vc_select = "none",
#'                           include_subj_method = FALSE, include_subj_time = FALSE)
#' print(fit)
#' summary(fit)
#' estimate(fit)
#' tidy(fit)
#' confint(fit)
#' fit$visits
#' plot(fit)
#' plot(fit, type = "ccc", title = "Concordance")
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fit)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
agreement_rm_visit <- function(data, response, subject, method, time,
                               visits = NULL, weights = NULL, loa_level = 0.95,
                               interaction = FALSE,
                               n_threads = getOption("matrixCorr.threads", 1L),
                               max_iter = 100, tol = 1e-6,
                               vc_select = c("auto", "none"),
                               include_subj_method = NULL, include_subj_time = NULL,
                               ci = FALSE, conf_level = 0.95,
                               ar = c("none", "car1"), elapsed = NULL, decay = NA_real_,
                               mode = 1L) {
  ar <- .mc_match_arg(ar)
  if (!rlang::is_scalar_integerish(mode) || !(as.integer(mode) %in% c(1L, 2L))) {
    abort_bad_arg("mode", message = "must be 1 or 2.")
  }
  mode <- as.integer(mode)
  check_prob_scalar(loa_level, arg = "loa_level", open_ends = TRUE)
  check_bool(ci, arg = "ci")
  check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  panel <- .mc_rm_agreement_panel(data, response, subject, method, time)
  panel$elapsed <- .mc_car1_elapsed(as.data.frame(data), elapsed, decay, ar)
  subjects <- split(seq_len(nrow(panel)), panel$subject)
  visit_levels <- levels(panel$time)
  observed <- .mc_rm_subject_visits(panel)
  shared <- lapply(observed, .mc_rm_shared_visits)
  counts <- tabulate(as.integer(unlist(shared, use.names = FALSE)), length(visit_levels))
  if (is.null(visits)) {
    visits <- visit_levels[counts > 0L]
    if (!length(visits)) {
      .mc_abort("No visit has jointly observed readings from both methods on a subject.")
    }
  }
  selected <- .mc_rm_visit_selection(visits, weights, visit_levels, "visits")
  fit <- .mc_rm_agreement_fit(panel, subjects, interaction, n_threads, max_iter, tol,
                              vc_select, include_subj_method, include_subj_time, ci, decay, mode,
                              caller = "agreement_rm_visit")
  ci <- ci && !is.null(fit$inference)

  positive <- which(selected$weight > 0)
  time <- selected$time[positive]
  method <- c(1L, 2L)
  X <- .mc_rm_target_design(rep(method, length(time)), rep(time, each = 2L),
                            panel, fit$target_design)
  moments <- lapply(seq_along(time), function(i) {
    visit <- time[i]
    .mc_rm_target_moments(method, rep(visit, 2L), diag(2L),
                          X[2L * i - c(1L, 0L), , drop = FALSE], fit,
                          paste("visit", sQuote(visit_levels[visit])))
  })
  positions <- match(seq_along(selected$time), positive)
  gradients <- if (ci) lapply(moments, attr, "gradient", exact = TRUE)[positions]
  moments <- do.call(rbind, moments)[positions, , drop = FALSE]
  visit_table <- data.frame(
    visit = visit_levels[selected$time], weight = selected$weight,
    n_pairs = counts[selected$time], moments, row.names = NULL
  )
  methods <- levels(panel$method)
  estimates <- data.frame(
    item1 = methods[1L], item2 = methods[2L],
    .mc_rm_agreement_estimates(visit_table, selected$weight, loa_level, "selected visits", gradients)
  )
  result <- list(estimates = estimates, visits = visit_table,
                 loa_level = loa_level, mode = mode, fit = fit$details)
  attr(result, "plot_pairs") <- .mc_rm_visit_plot_pairs(panel, time, fit$contrast)
  if (ci) result <- .mc_rm_agreement_ci(result, fit$inference, conf_level)
  structure(result, class = c("agreement_rm_visit", "list"), package = "matrixCorr")
}

#' @export
tidy.agreement_rm_visit <- tidy.agreement_rm_avg

#' @export
estimate.agreement_rm_visit <- estimate.agreement_rm_avg

#' @export
confint.agreement_rm_visit <- confint.agreement_rm_avg

#' @export
summary.agreement_rm_visit <- function(object, ...) {
  .mc_rm_agreement_summary(object, "summary.agreement_rm_visit")
}

#' @export
print.agreement_rm_visit <- print.agreement_rm_avg

#' @export
print.summary.agreement_rm_visit <- function(x, digits = 4, ...) {
  .mc_rm_agreement_print(x, "Agreement between single readings at matched visits", digits, ...)
}

#' @rdname plot.agreement_rm_avg
#' @export
plot.agreement_rm_visit <- function(x, title = "Agreement at matched visits",
                                    type = "auto", ...) {
  visits <- x$visits$visit[x$visits$weight > 0]
  label <- if (length(visits) == 1L) {
    paste("Visit", visits)
  } else {
    sprintf("Weighted comparison (%d visits)", length(visits))
  }
  .mc_rm_plot_dispatch(x, tidy(x), label, list(attr(x, "plot_pairs", exact = TRUE)),
                       list(x$visits), title, type)
}
