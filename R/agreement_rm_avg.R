#' @title Lin's CCC and limits of agreement for repeated-measures averages
#'
#' @description
#' Computes Lin's concordance correlation coefficient (CCC), bias, and limits
#' of agreement (LoA) for two methods' subject averages. All comparisons use
#' the same fitted joint mixed-effects model.
#'
#' @param data A data frame in long format with one row per observed reading.
#' @param response Character. Response variable name. Readings must be finite and numeric.
#' @param subject Character. Subject ID variable name.
#' @param method Character. Method variable name, with exactly two observed levels.
#' @param time Character. Visit variable name. Each subject, method, and visit
#'   combination must be unique. Identifiers must be non-missing.
#' @param schedule Character vector. Options are:
#'   \itemize{
#'     \item \code{"available"} (default): average each method over its observed
#'       visits. Use subjects with readings from both methods.
#'     \item \code{"matched"}: average both methods over the visits they share
#'       within subject. Use subjects with at least one shared visit.
#'     \item \code{"planned"}: average each method over the visits specified in
#'       \code{planned}. If \code{planned} is supplied and \code{schedule} is
#'       omitted, only the planned comparisons are evaluated.
#'   }
#'   Supply several options to compare them at the same fit.
#' @param ar Character. Residual model, either `"none"` (default) or `"car1"`.
#' @param elapsed Numeric elapsed-time column for `ar = "car1"`. The visit
#'   identifier in `time` still controls visit matching.
#' @param decay Positive continuous-time decay per elapsed-time unit, or
#'   `NA_real_` to estimate it by Gaussian REML. The fit reports decay and half-life.
#' @param loa_level Numeric in \eqn{(0,1)}. Coverage of the central LoA
#'   (default \code{0.95}).
#' @param ci Logical (default \code{FALSE}). If \code{TRUE}, attach pointwise
#'   delta-method confidence intervals for the CCC and both limits of
#'   agreement.
#' @param conf_level Confidence level used when \code{ci = TRUE}. Default is
#'   \code{0.95}.
#' @param interaction Logical. Include the method-by-visit fixed interaction?
#'   (default \code{FALSE}).
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads requested.
#'   The mixed model runs on one thread unless parallel fitting is enabled. See
#'   the section on threads in [ccc_rm_reml()]. Defaults to
#'   \code{getOption("matrixCorr.threads", 1L)}.
#' @param max_iter Integer. Maximum iterations for variance-component updates
#'   (default \code{100}).
#' @param tol Numeric. Convergence tolerance on parameter change
#'   (default \code{1e-6}).
#' @param vc_select Character. Variance-component setting as in [ccc_rm_reml()].
#' @param include_subj_method,include_subj_time Logical or \code{NULL}. Include
#'   the subject-by-method and subject-by-visit effects when
#'   \code{vc_select = "none"}.
#' @param planned Named list of comparisons. For each comparison, supply a
#'   \code{visits} list with an entry named for each method. Optionally supply a
#'   \code{weights} list with entries named for the methods to be weighted.
#'   Named weight vectors are aligned to visit labels. Unnamed vectors follow
#'   the order of the specified visits. Weights must be finite and nonnegative,
#'   with a positive sum within method. They are normalised to sum to one.
#'   Omitted weights give equal weight to the selected visits. For continuous
#'   time, each plan can also include an `elapsed` list keyed by method and
#'   aligned with its visits. Without it, a requested visit must have a
#'   unique observed elapsed time within the method, or across the data
#'   when that method has no readings at the visit.
#' @param mode Integer. 1 (default) subtracts the second method from the first
#'   and 2 subtracts the first from the second, as in [ba()] and [ba_rm()].
#'
#' @details
#' \strong{Model.} The Gaussian model includes fixed method and visit effects, a
#' random subject intercept, optional subject-by-method and subject-by-visit
#' effects, and independent residuals by default. With \code{ar = "car1"},
#' the residual correlation at elapsed distance \eqn{d} is
#' \eqn{\exp(-\lambda d)} within a subject and method, where
#' \eqn{\lambda} is the decay rate. Different methods have independent
#' residuals. Times must be distinct within each subject and method.
#' Visit identity still determines shared visit effects.
#' Failure to estimate the requested residual covariance structure produces an
#' informative error. Any decision to fit a simpler statistical model must be
#' made explicitly by the analyst. Convergence failure does not constitute
#' statistical evidence supporting residual independence. Independent residuals
#' can be requested with \code{ar = "none"}.
#' The fixed means are computed by GLS at the final fitted covariance. The fit
#' uses all supplied readings, including subjects who contribute no comparison.
#' Omit rows for unobserved
#' readings.
#'
#' \strong{Method order.} The order follows the observed levels of \code{method}.
#' Other inputs are converted using [factor()]. Bias and LoA are for
#' method 1 minus method 2, or the reverse with \code{mode = 2}.
#'
#' \strong{Concordance correlation coefficient.} Let \eqn{V_{1s}} and \eqn{V_{2s}}
#' be the variances of the two averages, \eqn{C_s} their covariance, and
#' \eqn{b_s} their fitted mean difference for schedule \eqn{s}. The CCC is
#' \deqn{\frac{2\sum_s p_s C_s}{\sum_s p_s(V_{1s}+V_{2s}+b_s^2)}.}
#' The subject-by-visit contribution to \eqn{C_s} uses the product of the
#' two weights at each shared visit. For observed schedules, readings within
#' a method are weighted equally and \eqn{p_s} is the proportion of eligible
#' subjects with schedule \eqn{s}. Each planned comparison uses its own
#' schedule with \eqn{p_s=1} for a new subject. The specified visit labels
#' must occur in the data. The design must identify the mean difference
#' and covariance for that comparison. Visits with zero weight make no
#' contribution.
#'
#' \strong{Limits of agreement.} For schedule \eqn{s}, differences have mean
#' \eqn{b_s} and variance \eqn{V_{1s}+V_{2s}-2C_s}. The bias is
#' \eqn{\sum_s p_s b_s}. The LoA are central Gaussian quantiles for a
#' planned comparison and central quantiles of the mixture over schedules
#' for an observed comparison.
#'
#' @return A list of class \code{"agreement_rm_avg"} with components:
#' \itemize{
#'   \item \code{estimates}: one row per comparison, with method labels
#'     (\code{item1}, \code{item2}), CCC (\code{estimate}), \code{bias},
#'     \code{lower_limit}, \code{upper_limit}, \code{n_subjects}, and the
#'     number of readings averaged (\code{n_obs}). [estimate()] and [tidy()]
#'     return this table. Planned comparisons have a \code{scenario} label
#'     and missing comparison counts.
#'   \item \code{schedules}: contributing subject IDs, visits, counts,
#'     weights, and fitted moments for each observed pair of visit sets.
#'   \item \code{planned}: visits, normalised weights, and fitted moments
#'     for each planned comparison, when requested.
#'   \item \code{loa_level}, \code{mode}: the LoA coverage probability and
#'     the direction of the differences.
#'   \item \code{fit}: fitting sample counts, GLS coefficients, variance
#'     components, and \code{converged}, which the summary shows when the fit did
#'     not converge. When components are aliased, the fit can return one of
#'     several allocations with the same estimable moments. For continuous
#'     time, \code{fit$car1} gives the decay, half-life in elapsed-time units,
#'     Gaussian REML log-likelihood, and fit and inference status.
#' }
#' The paired means and differences for observed comparisons are retained
#' for Bland-Altman plots.
#' When \code{ci = TRUE}, [confint()] returns the confidence intervals and
#' [ci()] also returns the joint covariance of the estimates. These
#' large-sample intervals hold the comparison weights fixed. CCC bounds
#' are restricted to \eqn{[0,1]}. The function warns if the fit is away
#' from a likelihood stationary point or a variance component is near zero.
#' For continuous time, the delta calculation includes estimated log decay.
#' Confidence intervals are unavailable at a variance boundary, with weak
#' decay identification, or when their gradients are unidentified.
#' The standard errors assume normal random effects and errors. Skewed or heavy
#' tailed subject effects make the intervals too narrow at any sample size.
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
#' @seealso [agreement_rm_visit()], [ccc_rm_reml()], [ba_rm()]
#' @examples
#' # Agreement between averages of up to three visits. Eight subjects have no
#' # device reading at the first visit.
#' set.seed(24)
#' panel <- expand.grid(subject = 1:20, time = 1:3,
#'                      method = c("reference", "device"))
#' panel$method <- factor(panel$method, levels = c("reference", "device"))
#' subject_effect <- rnorm(20)
#' panel$value <- subject_effect[panel$subject] + panel$time / 2 +
#'   (panel$method == "device") / 2 + rnorm(nrow(panel), sd = 0.4)
#' panel <- subset(panel, !(subject <= 8 & time == 1 & method == "device"))
#' fit <- agreement_rm_avg(panel, "value", "subject", "method", "time",
#'                         schedule = c("available", "matched"), ci = TRUE,
#'                         vc_select = "none", include_subj_method = FALSE,
#'                         include_subj_time = FALSE)
#' print(fit)
#' summary(fit)
#' estimate(fit)
#' tidy(fit)
#' confint(fit)
#' fit$schedules$available
#' plot(fit)
#'
#' ## Planned schedules
#' plans <- list(
#'   same_visits = list(visits = list(reference = 1:2, device = 1:2)),
#'   later_device = list(visits = list(reference = 1:2, device = 2:3),
#'                       weights = list(device = c(1, 3)))
#' )
#' # The simulated data have a random subject intercept and independent errors.
#' planned_fit <- agreement_rm_avg(panel, "value", "subject", "method", "time",
#'                                 planned = plans, ci = TRUE, vc_select = "none",
#'                                 include_subj_method = FALSE, include_subj_time = FALSE)
#' estimate(planned_fit)
#' confint(planned_fit)
#' plot(planned_fit)
#' plot(planned_fit, type = "ccc", title = "Concordance")
#'
#' ## Averages over actual elapsed minutes
#' panel$minutes <- c(0, 3, 10)[panel$time] + panel$subject / 20
#' continuous_fit <- agreement_rm_avg(
#'   panel, "value", "subject", "method", "time", schedule = "matched",
#'   ar = "car1", elapsed = "minutes", decay = log(2) / 3, vc_select = "none",
#'   include_subj_method = FALSE, include_subj_time = FALSE
#' )
#' estimate(continuous_fit)
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fit)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
agreement_rm_avg <- function(data, response, subject, method, time,
                             schedule = "available", loa_level = 0.95,
                             interaction = FALSE,
                             n_threads = getOption("matrixCorr.threads", 1L),
                             max_iter = 100, tol = 1e-6,
                             vc_select = c("auto", "none"),
                             include_subj_method = NULL, include_subj_time = NULL,
                             planned = NULL, ci = FALSE, conf_level = 0.95,
                             ar = c("none", "car1"), elapsed = NULL, decay = NA_real_,
                             mode = 1L) {
  ar <- .mc_match_arg(ar)
  if (!rlang::is_scalar_integerish(mode) || !(as.integer(mode) %in% c(1L, 2L))) {
    abort_bad_arg("mode", message = "must be 1 or 2.")
  }
  mode <- as.integer(mode)
  if (missing(schedule) && !is.null(planned)) schedule <- "planned"
  schedule <- unique(.mc_match_arg(schedule, c("available", "matched", "planned"), several.ok = TRUE))
  check_prob_scalar(loa_level, arg = "loa_level", open_ends = TRUE)
  check_bool(ci, arg = "ci")
  check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  panel <- .mc_rm_agreement_panel(data, response, subject, method, time)
  panel$elapsed <- .mc_car1_elapsed(as.data.frame(data), elapsed, decay, ar)
  subjects <- split(seq_len(nrow(panel)), panel$subject)
  methods <- levels(panel$method)
  has_planned <- "planned" %in% schedule
  if (has_planned) {
    plans <- .mc_rm_avg_plans(planned, methods, levels(panel$time), panel)
  } else if (!is.null(planned)) {
    abort_bad_arg("schedule", message = 'must include "planned" when planned scenarios are supplied.')
  }

  observed <- setdiff(schedule, "planned")
  pairs <- if (length(observed)) .mc_rm_avg_pairs(panel, subjects, observed) else list()
  fit <- .mc_rm_agreement_fit(panel, subjects, interaction, n_threads, max_iter, tol,
                              vc_select, include_subj_method, include_subj_time, ci, decay, mode)
  ci <- ci && !is.null(fit$inference)
  schedules <- lapply(pairs, .mc_rm_avg_project, panel = panel, subjects = subjects, fit = fit)
  estimates <- lapply(schedule, function(selection) {
    if (selection == "planned") return(NULL)
    moments <- schedules[[selection]]
    data.frame(
      item1 = methods[1L], item2 = methods[2L], schedule = selection,
      .mc_rm_agreement_estimates(moments, moments$weight, loa_level, paste(selection, "visits")),
      n_subjects = sum(moments$n_subjects),
      n_obs = sum(moments$n_subjects * (lengths(moments$visits1) + lengths(moments$visits2)))
    )
  })

  if (has_planned) {
    planned_moments <- .mc_rm_avg_planned_moments(plans, panel, fit)
    estimates <- lapply(estimates, function(table) {
      if (!is.null(table)) table$scenario <- NA_character_
      table
    })
    estimates[[match("planned", schedule)]] <- do.call(rbind, lapply(
      seq_len(nrow(planned_moments)), function(i) {
        scenario <- planned_moments$scenario[i]
        data.frame(
          item1 = methods[1L], item2 = methods[2L], schedule = "planned",
          .mc_rm_agreement_estimates(planned_moments[i, ], 1, loa_level, scenario,
                                     attr(planned_moments, "gradients")[i]),
          n_subjects = NA_integer_, n_obs = NA_integer_, scenario = scenario
        )
      }
    ))
  }

  result <- list(estimates = do.call(rbind, estimates), schedules = schedules,
                 loa_level = loa_level, mode = mode, fit = fit$details)
  if (has_planned) result$planned <- planned_moments
  if (ci) {
    result <- .mc_rm_agreement_ci(result, fit$inference, conf_level)
    result$schedules <- lapply(result$schedules, function(moments) {
      attr(moments, "gradients") <- NULL
      moments
    })
    if (has_planned) attr(result$planned, "gradients") <- NULL
  }
  if (length(pairs)) {
    attr(result, "plot_pairs") <- lapply(pairs, .mc_rm_avg_plot_pairs,
                                         panel = panel, subjects = subjects,
                                         contrast = fit$contrast)
  }
  structure(result, class = c("agreement_rm_avg", "list"), package = "matrixCorr")
}

.mc_rm_agreement_panel <- function(data, response, subject, method, time) {
  columns <- list(response = response, subject = subject, method = method, time = time)
  for (arg in names(columns)) check_scalar_character(columns[[arg]], arg = arg)
  data <- as.data.frame(data)
  check_required_cols(data, unlist(columns, use.names = FALSE))
  panel <- data.frame(
    response = data[[response]],
    subject = factor(data[[subject]]),
    method = factor(data[[method]]),
    time = factor(data[[time]])
  )
  .validate_rm_wrapper_inputs(panel, "response", "subject", "method", "time")
  if (nlevels(panel$method) != 2L) {
    abort_bad_arg("method", message = "must contain exactly two observed methods.")
  }
  if (.mc_any_duplicated_codes(as.integer(panel$subject), as.integer(panel$method),
                               as.integer(panel$time))) {
    abort_bad_arg("data", message = "contains duplicate subject-method-visit keys.")
  }
  panel
}

.mc_rm_subject_visits <- function(panel) {
  method_code <- as.integer(panel$method)
  visit_code <- as.integer(panel$time)
  # Sorting the visits once leaves them sorted within every subject.
  sorted <- order(visit_code)
  first <- sorted[method_code[sorted] == 1L]
  second <- sorted[method_code[sorted] == 2L]
  first <- split(visit_code[first], panel$subject[first])
  second <- split(visit_code[second], panel$subject[second])
  mapply(function(x, y) list(x, y), first, second, SIMPLIFY = FALSE)
}

# The visits of a pair are distinct, so matching them is enough.
.mc_rm_shared_visits <- function(pair) {
  pair[[1L]][match(pair[[1L]], pair[[2L]], 0L) > 0L]
}

.mc_rm_avg_pairs <- function(panel, subjects, schedule) {
  visits <- .mc_rm_subject_visits(panel)
  eligible <- vapply(visits, function(pair) all(lengths(pair) > 0L), logical(1L))
  if (!any(eligible)) {
    .mc_abort("No subject has readings from both methods.")
  }
  lapply(setNames(schedule, schedule), function(selection) {
    target <- visits[eligible]
    if (selection == "matched") {
      target <- lapply(target, function(pair) {
        shared <- .mc_rm_shared_visits(pair)
        list(shared, shared)
      })
      target <- Filter(function(pair) length(pair[[1L]]) > 0L, target)
      if (!length(target)) {
        .mc_abort("No subject has a shared visit for both methods.")
      }
    }
    target
  })
}

.mc_rm_agreement_fit <- function(panel, subjects, interaction, n_threads, max_iter, tol,
                                 vc_select, include_subj_method, include_subj_time, ci,
                                 decay = NA_real_, mode = 1L, caller = "agreement_rm_avg") {
  vc_select <- .mc_match_arg(vc_select, c("auto", "none"))
  check_bool(interaction, arg = "interaction")
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  max_iter <- check_scalar_int_pos(max_iter, arg = "max_iter")
  check_scalar_nonneg(tol, arg = "tol", strict = TRUE)
  if (!is.null(include_subj_method)) check_bool(include_subj_method, arg = "include_subj_method")
  if (!is.null(include_subj_time)) check_bool(include_subj_time, arg = "include_subj_time")
  .mc_warn_unused_vc_args(vc_select, include_subj_method, include_subj_time)

  previous_threads <- .mc_prepare_omp_threads(n_threads)
  on.exit(.mc_exit_omp_threads(previous_threads), add = TRUE)
  joint <- ccc_lmm_reml_pairwise(
    df = panel, fml = if (interaction) ~ method + time + method:time else ~ method + time,
    response = "response", rind = "subject", method = "method", time = "time",
    slope = "none", slope_var = NULL, slope_Z = NULL, drop_zero_cols = TRUE,
    Dmat = NULL, ar = if (is.null(panel$elapsed)) "none" else "car1",
    ar_rho = NA_real_, max_iter = max_iter, tol = tol,
    conf_level = 0.95, verbose = FALSE, digits = 4, use_message = TRUE,
    extra_label = NULL, ci = ci && !is.null(panel$elapsed), ci_mode_int = 2L,
    all_time_lvls = levels(panel$time),
    vc_select = vc_select, include_subj_method = include_subj_method,
    include_subj_time = include_subj_time, vc_engine_name = caller, return_pair_fit = TRUE,
    elapsed = panel$elapsed, decay = decay
  )
  fit <- .mc_rm_avg_gls(joint, panel, subjects, ci)
  fit$target_design <- joint$target_design
  # Weights of the two methods in every difference.
  fit$contrast <- if (mode == 1L) c(1, -1) else c(-1, 1)
  fit$details <- list(n_obs = nrow(panel), n_subjects = length(subjects),
                      coefficients = fit$coefficients, variance_components = fit$variances,
                      converged = !isFALSE(joint$fit$converged))
  if (!is.null(joint$fit$car1)) {
    fit$details$residual_model <- "car1"
    fit$details$car1 <- joint$fit$car1
  }
  fit
}

.mc_rm_avg_bases <- function(method, time, elapsed = NULL, decay = NULL) {
  n <- length(method)
  # Factor codes compare as the labels do, without the factor methods.
  if (is.factor(method)) method <- as.integer(method)
  if (is.factor(time)) time <- as.integer(time)
  residual <- if (is.null(elapsed)) diag(n) else .mc_car1_correlation(method, elapsed, decay)
  list(matrix(1, n, n), outer(method, method, `==`), outer(time, time, `==`), residual)
}

# Number of the visit layout of each subject. Layouts list the methods and
# visits in the order of the rows.
.mc_rm_layouts <- function(panel, subjects) {
  codes <- paste(as.integer(panel$method), as.integer(panel$time))
  keys <- vapply(subjects, function(rows) paste(codes[rows], collapse = ";"), character(1L),
                 USE.NAMES = FALSE)
  match(keys, unique(keys))
}

.mc_rm_avg_gls <- function(joint, panel, subjects, ci = FALSE) {
  native <- joint$fit
  car1 <- !is.null(native$car1)
  ci <- ci && (!car1 || native$car1$inference == "available")
  fields <- c("sigma2_subject", "sigma2_subject_method", "sigma2_subject_time", "sigma2_error")
  variances <- vapply(native[fields], as.numeric, numeric(1L))
  active <- which(c(TRUE, native$include_subj_method, native$include_subj_time, TRUE))
  if (any(!is.finite(variances)) || any(variances < 0)) {
    .mc_abort("The joint model did not return finite, non-negative variance components.")
  }

  design <- joint$design[order(joint$rows), , drop = FALSE]
  q <- qr.Q(qr(design))
  n_components <- length(active)
  p <- ncol(design)
  whitened <- matrix(0, nrow(panel), p + 1L)
  gram <- applied_gram <- matrix(0, n_components, n_components)
  forms <- matrix(0, p * p, n_components)
  # Without continuous time, subjects with the same visits share their
  # covariance, so each layout is factorised once.
  layouts <- if (!car1) .mc_rm_layouts(panel, subjects)
  cache <- vector("list", if (car1) 0L else max(layouts))
  full_design <- cbind(design, panel$response)
  for (i in seq_along(subjects)) {
    rows <- subjects[[i]]
    shared <- if (!car1) cache[[layouts[[i]]]]
    if (is.null(shared)) {
      bases <- .mc_rm_avg_bases(panel$method[rows], panel$time[rows],
                                panel$elapsed[rows], native$decay)[active]
      bases <- lapply(bases, `storage.mode<-`, "double")
      basis <- matrix(unlist(bases, use.names = FALSE), nrow = length(rows)^2)
      covariance <- matrix(basis %*% variances[active], length(rows))
      root <- tryCatch(chol(covariance), error = function(e) {
        .mc_abort("The final fitted covariance could not be used for GLS.", parent = e)
      })
      shared <- list(bases = bases, basis_gram = crossprod(basis), root = t(root))
      if (!car1) cache[[layouts[[i]]]] <- shared
    }
    whitened[rows, ] <- forwardsolve(shared$root, full_design[rows, , drop = FALSE])

    # For P = I - QQ', the REML covariance basis is P B P. Accumulate
    # its Frobenius Gram matrix without forming full-panel matrices.
    block <- rm_basis_block_cpp(shared$bases, q, rows)
    gram <- gram + shared$basis_gram
    applied_gram <- applied_gram + block$applied_gram
    forms <- forms + block$forms
  }
  scales <- sqrt(diag(gram))
  restricted <- (gram - 2 * applied_gram + crossprod(forms)) / outer(scales, scales)
  eig <- eigen(restricted, symmetric = TRUE)
  null <- eig$vectors[, eig$values <= 1e-10, drop = FALSE] / scales
  null <- sweep(null, 2L, sqrt(colSums(null^2)), "/")

  coefficients <- qr.coef(qr(whitened[, seq_len(p), drop = FALSE]), whitened[, p + 1L])
  if (any(!is.finite(coefficients))) {
    .mc_abort("The final GLS coefficients could not be estimated.")
  }
  names(coefficients) <- colnames(design)
  fit <- list(coefficients = coefficients, mean = drop(design %*% coefficients),
              variances = variances, active = active, null = null)
  fit$decay <- native$decay
  fit$decay_estimated <- isTRUE(native$car1$decay_estimated)
  if (ci) {
    residual <- whitened[, p + 1L] - drop(whitened[, seq_len(p), drop = FALSE] %*% coefficients)
    fit$inference <- if (car1) native$inference else .mc_rm_agreement_information(
      panel, subjects, layouts, lapply(cache, `[[`, "root"), whitened[, seq_len(p), drop = FALSE],
      residual, active, variances, native$varFix
    )
    fit$design <- design
  }
  fit
}

.mc_rm_avg_project <- function(pairs, panel, subjects, fit) {
  keys <- vapply(pairs, function(pair) {
    paste(paste(pair[[1L]], collapse = ","), paste(pair[[2L]], collapse = ","), sep = ":")
  }, character(1L))
  # Identical visit labels can have different residual covariance at actual
  # elapsed times. Give each subject its own projection in continuous time.
  groups <- if (is.null(panel$elapsed)) {
    split(names(pairs), match(keys, unique(keys)))
  } else as.list(names(pairs))
  moments <- lapply(groups, function(ids) {
    representative <- ids[1L]
    pair <- pairs[[representative]]
    rows <- subjects[[representative]]
    method <- as.integer(panel$method[rows])
    time <- as.integer(panel$time[rows])
    selected <- cbind(method == 1L & time %in% pair[[1L]],
                      method == 2L & time %in% pair[[2L]])
    keep <- rowSums(selected) > 0L
    W <- sweep(selected[keep, , drop = FALSE], 2L, lengths(pair), "/")
    means <- drop(crossprod(W, fit$mean[rows[keep]]))
    bias_design <- if (!is.null(fit$inference)) {
      crossprod(W %*% fit$contrast, fit$design[rows[keep], , drop = FALSE])
    }
    .mc_rm_agreement_moments(method[keep], time[keep], W, fit, means,
                             bias_design = bias_design, elapsed = panel$elapsed[rows[keep]])
  })
  out <- .mc_rm_moment_table(moments)
  out$n_subjects <- lengths(groups, use.names = FALSE)
  out$weight <- out$n_subjects / length(pairs)
  out$subjects <- unname(groups)
  representatives <- vapply(groups, `[[`, character(1L), 1L)
  visits <- levels(panel$time)
  out$visits1 <- lapply(unname(pairs[representatives]), function(pair) visits[pair[[1L]]])
  out$visits2 <- lapply(unname(pairs[representatives]), function(pair) visits[pair[[2L]]])
  if (!is.null(panel$elapsed)) {
    for (method in 1:2) {
      out[[paste0("elapsed", method)]] <- lapply(representatives, function(id) {
        rows <- subjects[[id]]
        rows <- rows[as.integer(panel$method[rows]) == method]
        panel$elapsed[rows[match(pairs[[id]][[method]], as.integer(panel$time[rows]))]]
      })
    }
  }
  out
}

.mc_rm_agreement_moments <- function(method, time, W, fit, means,
                                     bias = sum(fit$contrast * means),
                                     target = NULL, bias_design = NULL, elapsed = NULL) {
  bases <- .mc_rm_avg_bases(method, time, elapsed, fit$decay)[fit$active]
  projected <- vapply(bases, function(b) as.numeric(crossprod(W, b %*% W)), numeric(4L))
  tolerance <- if (is.null(target)) 1e-8 else 1e-12
  if (any(abs(crossprod(fit$null, t(projected))) > tolerance)) {
    engine <- if (is.null(fit$decay)) "joint REML fit" else "joint continuous-time REML fit"
    if (is.null(target)) {
      .mc_abort(
        "The requested schedule covariance is not identifiable from this {engine}."
      )
    }
    .mc_abort("The covariance for {target} is not identifiable from this {engine}.")
  }
  joint <- drop(projected %*% fit$variances[fit$active])
  marginal <- projected[1L, ] + projected[4L, ]
  difference_variance <- max(0, sum((marginal - 2 * projected[2L, ]) * fit$variances[fit$active]))
  moments <- c(mean1 = means[1L], mean2 = means[2L], bias = bias, variance1 = joint[1L],
               variance2 = joint[4L], covariance = joint[2L],
               difference_variance = difference_variance)
  if (!is.null(bias_design)) {
    if (isTRUE(fit$decay_estimated)) {
      dC <- if (is.null(elapsed)) matrix(0, nrow(W), nrow(W)) else {
        .mc_car1_correlation(method, elapsed, fit$decay, derivative = TRUE)
      }
      derivative <- as.numeric(crossprod(W, dC %*% W)) * fit$variances[4L]
      marginal <- c(marginal, derivative[1L] + derivative[4L])
      projected <- cbind(projected, derivative)
    }
    zeros <- numeric(length(bias_design))
    attr(moments, "gradient") <- rbind(
      bias = c(as.numeric(bias_design), numeric(length(marginal))),
      marginal = c(zeros, marginal), covariance = c(zeros, projected[2L, ])
    )
  }
  moments
}

.mc_rm_moment_table <- function(moments) {
  out <- as.data.frame(do.call(rbind, unname(moments)))
  if (!is.null(attr(moments[[1L]], "gradient"))) {
    attr(out, "gradients") <- lapply(moments, attr, "gradient", exact = TRUE)
  }
  out
}

.mc_rm_agreement_estimates <- function(moments, weights, loa_level, target,
                                        gradients = attr(moments, "gradients", exact = TRUE)) {
  positive <- weights > 0
  if (!is.null(gradients)) gradients <- gradients[positive]
  weights <- weights[positive]
  moments <- moments[positive, , drop = FALSE]
  denominator <- sum(weights * (moments$variance1 + moments$variance2 + moments$bias^2))
  numerator <- 2 * sum(weights * moments$covariance)
  if (!is.finite(denominator) || denominator <= 0 || !is.finite(numerator)) {
    .mc_abort("The schedule-conditioned CCC is undefined for {.val {target}}.")
  }

  tail_probability <- (1 - loa_level) / 2
  sd <- sqrt(moments$difference_variance)
  out <- list(estimate = numerator / denominator, bias = sum(weights * moments$bias),
              lower_limit = .mc_rm_avg_quantile(tail_probability, moments$bias, sd, weights),
              upper_limit = .mc_rm_avg_quantile(tail_probability, moments$bias, sd, weights,
                                                lower.tail = FALSE))
  if (!is.null(gradients)) {
    out$.gradient <- I(list(.mc_rm_agreement_gradient(
      moments, weights, out, denominator, gradients
    )))
  }
  out
}

.mc_rm_visit_selection <- function(visits, weights, visit_levels, arg) {
  if (!(is.character(visits) || is.numeric(visits) || is.factor(visits)) ||
      !is.null(dim(visits)) || !length(visits) || anyNA(visits)) {
    abort_bad_arg(arg, message = "must specify a non-empty vector of observed visit labels.")
  }
  visits <- as.character(visits)
  if (anyDuplicated(visits)) {
    abort_bad_arg(arg, message = "contains duplicate visit labels.")
  }
  time <- match(visits, visit_levels)
  if (anyNA(time)) {
    unknown <- visits[is.na(time)]
    abort_bad_arg(arg, message = "contains unknown visit labels: {.val {unknown}}.")
  }
  if (is.null(weights)) {
    weights <- rep(1, length(visits))
  } else {
    if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights) != length(visits) ||
        any(!is.finite(weights)) || any(weights < 0) || !any(weights > 0)) {
      abort_bad_arg("weights", message = paste(
        "must provide one finite, non-negative number per selected visit",
        "and have a positive sum."
      ))
    }
    if (!is.null(names(weights))) {
      if (anyDuplicated(names(weights)) || !setequal(visits, names(weights))) {
        abort_bad_arg("weights", message = "names must match the selected visit labels.")
      }
      weights <- weights[match(visits, names(weights))]
    }
  }
  weights <- unname(weights / max(weights))
  list(time = time, weight = weights / sum(weights))
}

.mc_rm_avg_plans <- function(planned, methods, visit_levels, panel = NULL) {
  if (!is.list(planned) || !length(planned) || is.null(names(planned)) ||
      anyNA(names(planned)) || any(!nzchar(names(planned))) || anyDuplicated(names(planned))) {
    abort_bad_arg("planned", message = "must be a list of scenarios with unique, non-empty names.")
  }
  lapply(planned, function(plan) {
    if (!is.list(plan) || anyDuplicated(names(plan)) ||
        !all(names(plan) %in% c("visits", "weights", "elapsed"))) {
      abort_bad_arg("planned", message = "each scenario must contain visits and optional weights.")
    }
    visits <- plan[["visits"]]
    weights <- plan[["weights"]]
    if (!is.list(visits) || anyDuplicated(names(visits)) ||
        length(visits) != length(methods) || !setequal(names(visits), methods)) {
      abort_bad_arg("planned", message = "scenario visits must be keyed by both method labels.")
    }
    if (!is.null(weights) && (!is.list(weights) || anyDuplicated(names(weights)) ||
        length(names(weights)) != length(weights) || !all(names(weights) %in% methods))) {
      abort_bad_arg("planned", message = "scenario weights must be keyed by method label.")
    }
    elapsed <- plan[["elapsed"]]
    if (!is.null(elapsed) && (is.null(panel$elapsed) || !is.list(elapsed) ||
        anyDuplicated(names(elapsed)) || length(names(elapsed)) != length(elapsed) ||
        !all(names(elapsed) %in% methods))) {
      abort_bad_arg("planned", message = "scenario elapsed times require car1 and must be keyed by method label.")
    }
    lapply(methods, function(method) {
      out <- .mc_rm_visit_selection(visits[[match(method, names(visits))]],
                             weights[[match(method, names(weights))]],
                             visit_levels, "planned")
      if (!is.null(panel$elapsed)) {
        u <- elapsed[[match(method, names(elapsed))]]
        use <- out$weight > 0
        if (is.null(u)) {
          u <- vapply(out$time, function(t) {
            at_visit <- as.integer(panel$time) == t
            at_method <- at_visit & panel$method == method
            values <- unique(panel$elapsed[if (any(at_method)) at_method else at_visit])
            if (length(values) == 1L) values else NA_real_
          }, 0.0)
        } else if (!is.numeric(u) || length(u) != length(out$time) || any(!is.finite(u))) {
          abort_bad_arg("planned", message = "supply one finite elapsed time per selected visit.")
        } else if (!is.null(names(u))) {
          labels <- visit_levels[out$time]
          if (anyDuplicated(names(u)) || !setequal(labels, names(u))) {
            abort_bad_arg("planned", message = "elapsed time names must match the selected visit labels.")
          }
          u <- u[labels]
        }
        if (anyNA(u[use])) {
          abort_bad_arg("planned", message = "supply elapsed times when a requested visit has no unique elapsed time.")
        }
        if (anyDuplicated(u[use])) {
          abort_bad_arg("planned", message = "elapsed times must be distinct within each method's positively weighted visits.")
        }
        out$elapsed <- unname(u)
      }
      out
    })
  })
}

.mc_rm_target_design <- function(method, time, panel, design) {
  methods <- levels(panel$method)
  visits <- levels(panel$time)
  newdata <- data.frame(method = factor(methods[method], levels = methods),
                        time = factor(visits[time], levels = visits))
  model.matrix(design$formula, newdata, contrasts.arg = design$contrasts)
}

.mc_rm_target_moments <- function(method, time, W, X, fit, target, elapsed = NULL) {
  design <- fit$target_design
  means_design <- crossprod(W, X)
  contrasts <- rbind(means_design, fit$contrast %*% means_design)
  estimable <- rep(TRUE, nrow(contrasts))
  if (!is.null(design$row_basis)) {
    Q <- design$row_basis
    residual <- contrasts - (contrasts %*% Q) %*% t(Q)
    tolerance <- 64 * .Machine$double.eps * ncol(X)
    estimable <- rowSums(abs(residual)) <= tolerance * pmax(1, rowSums(abs(contrasts)))
  }
  if (!estimable[3L]) {
    .mc_abort("The fixed mean difference for {target} is not estimable from the observed design.")
  }

  fitted <- drop(contrasts[, design$columns, drop = FALSE] %*% fit$coefficients)
  fitted[!estimable] <- NA_real_
  bias_design <- if (!is.null(fit$inference)) contrasts[3L, design$columns]
  .mc_rm_agreement_moments(method, time, W, fit, fitted[1:2], fitted[3L], target, bias_design, elapsed)
}

.mc_rm_avg_planned_moments <- function(plans, panel, fit) {
  moments <- lapply(names(plans), function(scenario) {
    plan <- plans[[scenario]]
    visits <- lapply(plan, `[[`, "time")
    time <- unlist(visits, use.names = FALSE)
    weights <- unlist(lapply(plan, `[[`, "weight"), use.names = FALSE)
    method <- rep(seq_along(plan), lengths(visits))
    positive <- weights > 0
    W <- cbind(method == 1L, method == 2L) * weights
    method <- method[positive]
    time <- time[positive]
    X <- .mc_rm_target_design(method, time, panel, fit$target_design)
    .mc_rm_target_moments(method, time, W[positive, , drop = FALSE], X, fit,
                          paste("planned scenario", sQuote(scenario)),
                          unlist(lapply(plan, `[[`, "elapsed"), use.names = FALSE)[positive])
  })
  out <- .mc_rm_moment_table(moments)
  out$scenario <- names(plans)
  visits <- levels(panel$time)
  out$visits1 <- lapply(unname(plans), function(plan) visits[plan[[1L]]$time])
  out$visits2 <- lapply(unname(plans), function(plan) visits[plan[[2L]]$time])
  out$weights1 <- lapply(unname(plans), function(plan) plan[[1L]]$weight)
  out$weights2 <- lapply(unname(plans), function(plan) plan[[2L]]$weight)
  if (!is.null(panel$elapsed)) {
    out$elapsed1 <- lapply(unname(plans), function(plan) plan[[1L]]$elapsed)
    out$elapsed2 <- lapply(unname(plans), function(plan) plan[[2L]]$elapsed)
  }
  out
}

.mc_rm_avg_quantile <- function(probability, mean, sd, weight, lower.tail = TRUE) {
  bounds <- stats::qnorm(probability, mean, sd, lower.tail = lower.tail)
  lower <- min(bounds)
  upper <- max(bounds)
  if (!all(is.finite(c(lower, upper)))) {
    .mc_abort("The requested limits of agreement are not finite.")
  }
  # Invert the CDF by bisection, including any point masses at zero SD.
  for (iteration in seq_len(128L)) {
    midpoint <- lower / 2 + upper / 2
    if (midpoint <= lower || midpoint >= upper) break
    tail <- sum(weight * stats::pnorm(midpoint, mean, sd, lower.tail = lower.tail))
    reached <- if (lower.tail) tail >= probability else tail <= probability
    if (reached) {
      upper <- midpoint
    } else {
      lower <- midpoint
    }
  }
  upper
}

#' @export
tidy.agreement_rm_avg <- function(x, ...) x$estimates

#' @export
estimate.agreement_rm_avg <- tidy.agreement_rm_avg

#' @export
confint.agreement_rm_avg <- function(object, parm, level = NULL, ...) {
  payload <- attr(object, "ci", exact = TRUE)
  if (!is.null(payload)) {
    .mc_check_confint_level_value(payload$conf.level, level = level)
    return(payload$intervals)
  }
  .mc_confint_from_object(object, level = level, ...)
}

#' @export
summary.agreement_rm_avg <- function(object, ...) {
  .mc_rm_agreement_summary(object, "summary.agreement_rm_avg")
}

.mc_rm_agreement_summary <- function(object, class_name) {
  result <- .mc_finalize_summary_df(tidy(object), class_name, repeated = TRUE)
  attr(result, "loa_level") <- object$loa_level
  attr(result, "mode") <- object$mode
  # Shown only when the fit stopped before it converged.
  if (isFALSE(object$fit$converged)) result$converged <- FALSE
  result
}

#' @export
print.agreement_rm_avg <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' @export
print.summary.agreement_rm_avg <- function(x, digits = 4, ...) {
  .mc_rm_agreement_print(x, "Agreement between subject averages", digits, ...)
}

.mc_rm_agreement_print <- function(x, title, digits, ...) {
  table <- as.data.frame(x)
  measures <- c("estimate", "bias", "lower_limit", "upper_limit")
  table[measures] <- lapply(table[measures], round, digits = digits)
  .mc_print_summary_table(
    table,
    header = sprintf("%s (%g%% limits, method %d minus method %d)", title,
                     100 * attr(x, "loa_level"), attr(x, "mode"), 3L - attr(x, "mode")),
    digits = digits, print_overview = FALSE, ...
  )
  invisible(x)
}

#' Plot repeated-measures agreement
#'
#' Plot observed pairs, fitted differences, or Lin's CCC. The differences
#' have the direction set by \code{mode} in the fit.
#'
#' @param x An object from [agreement_rm_avg()] or [agreement_rm_visit()].
#' @param title Plot title.
#' @param type Character. Options are:
#'   \itemize{
#'     \item \code{"auto"} (default): show a Bland-Altman plot when all
#'       comparisons have observed pairs, and fitted difference densities
#'       otherwise.
#'     \item \code{"bland-altman"}: plot observed differences against the
#'       mean of the two readings or subject averages. Only comparisons with
#'       observed pairs are shown. For a weighted visit comparison, the
#'       fitted lines use the visit weights, and the points show the observed
#'       pairs at positively weighted visits.
#'     \item \code{"difference"}: show the fitted difference density for each
#'       comparison, including planned schedules.
#'     \item \code{"ccc"}: show CCC on its own axis, with one row per
#'       comparison. Use this as a companion plot.
#'     \item \code{"summary"}: show bias and limits of agreement in a
#'       dot-and-interval plot, with CCC alongside.
#'   }
#'   If the fit contains confidence intervals, the Bland-Altman and density
#'   views shade the intervals for each LoA endpoint. The CCC view draws the
#'   confidence interval around the CCC estimate.
#' @param ... Unused.
#' @return A ggplot object.
#' @name plot.agreement_rm_avg
#' @seealso [agreement_rm_avg()], [agreement_rm_visit()]
#' @export
plot.agreement_rm_avg <- function(x, title = "Agreement between subject averages",
                                  type = "auto", ...) {
  estimates <- tidy(x)
  labels <- unname(c(available = "Available visits", matched = "Matched visits")[estimates$schedule])
  planned <- estimates$schedule == "planned"
  if (any(planned)) labels[planned] <- estimates$scenario[planned]
  observed <- attr(x, "plot_pairs", exact = TRUE)
  points <- lapply(estimates$schedule, function(s) observed[[s]])
  moments <- lapply(seq_along(labels), function(i) {
    if (!planned[i]) return(x$schedules[[estimates$schedule[i]]])
    out <- x$planned[match(estimates$scenario[i], x$planned$scenario), , drop = FALSE]
    out$weight <- 1
    out
  })
  .mc_rm_plot_dispatch(x, estimates, labels, points, moments, title, type)
}

.mc_rm_agreement_plot <- function(estimates, labels, loa_level, title, ci = NULL, mode = 1L) {
  rows <- seq_len(nrow(estimates))
  estimates$position <- rev(rows)
  difference <- .mc_rm_difference_label(estimates, mode)
  ccc <- sprintf("CCC %.3f", estimates$estimate)
  if (!is.null(ci)) {
    ccc_bounds <- ci$intervals[ci$intervals$metric == "ccc", ]
    ccc_bounds <- ccc_bounds[match(rows, ccc_bounds$comparison), ]
    ccc <- sprintf("%s [%.3f, %.3f]", ccc, ccc_bounds$lwr, ccc_bounds$upr)
  }

  p <- ggplot2::ggplot(estimates, ggplot2::aes(y = .data$position)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey55", linetype = "dashed")
  if (!is.null(ci)) {
    limits <- ci$intervals[ci$intervals$metric %in% c("lower_limit", "upper_limit"), ]
    limits$position <- estimates$position[limits$comparison]
    p <- p + ggplot2::geom_segment(
      data = limits,
      ggplot2::aes(x = .data$lwr, xend = .data$upr, yend = .data$position),
      linewidth = 5, colour = "#BCD7DB"
    )
  }
  p <- p +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$lower_limit, xend = .data$upper_limit, yend = .data$position),
      linewidth = 0.8, colour = "#225B6B"
    ) +
    ggplot2::geom_point(ggplot2::aes(x = .data$bias), size = 2.8, colour = "#225B6B") +
    ggplot2::scale_x_continuous(limits = function(limits) range(0, limits)) +
    ggplot2::scale_y_continuous(
      breaks = rows, labels = rev(labels), expand = ggplot2::expansion(add = 0.5),
      sec.axis = ggplot2::dup_axis(name = NULL, labels = rev(ccc))
    ) +
    ggplot2::labs(x = difference, y = NULL, title = title,
                  subtitle = sprintf("%g%% limits of agreement", 100 * loa_level)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.y.right = ggplot2::element_text(hjust = 0)
    )
  if (!is.null(ci)) {
    p <- p + ggplot2::geom_segment(
      data = limits,
      ggplot2::aes(x = .data$estimate, xend = .data$estimate,
                   y = .data$position - 0.065, yend = .data$position + 0.065),
      linewidth = 0.6, colour = "#225B6B"
    ) + ggplot2::labs(caption = sprintf(
      "The dot shows bias. Shading and brackets show %g%% confidence intervals.",
      100 * ci$conf.level
    ))
  }
  p
}
