#' @title Repeated-Measures Lin's Concordance Correlation Coefficient (CCC)
#'
#' @description
#' Computes all pairwise Lin's Concordance Correlation Coefficients (CCC)
#' across multiple methods (L \eqn{\geq} 2) for repeated-measures data.
#' Each subject must be measured by all methods across the same set of time
#' points or replicates.
#'
#' CCC measures both accuracy (how close measurements are to the line of
#' equality) and precision (Pearson correlation). Confidence intervals are
#' optionally computed using a U-statistics-based estimator with Fisher's Z
#' transformation
#'
#' @param data A data frame containing the repeated-measures dataset.
#' @param response Character. Name of the numeric outcome column.
#' @param method Character. Name of the method column (factor with L
#' \eqn{\geq} 2 levels).
#' @param subject Character. Column identifying subjects. Every subject must
#'   have measurements from all methods (and times, when supplied); rows with
#'   incomplete \{subject, time, method\} coverage are dropped per pair.
#' @param time Character or NULL. Name of the time/repetition column. If NULL,
#' one time point is assumed.
#' @param Dmat Optional numeric weight matrix (T \eqn{\times} T) for
#' timepoints. Defaults to identity.
#' @param delta Numeric. Exponent applied to the absolute pointwise differences
#'   between two method trajectories before the time-weighted quadratic form is
#'   evaluated. Internally, the function forms
#'   \eqn{v_t = |X_t - Y_t|^\delta} and then computes
#'   \eqn{v^\top D v}, where \eqn{D} is \code{Dmat}.
#'   Therefore, when \code{Dmat} is diagonal:
#'   \itemize{
#'     \item \code{delta = 1} (default) gives the standard quadratic
#'       repeated-measures CCC distance,
#'       \eqn{(X - Y)^\top D (X - Y)}.
#'     \item \code{delta = 2} gives a fourth-power loss,
#'       which puts stronger emphasis on large disagreements.
#'     \item \code{delta = 0} gives a binary disagreement indicator before
#'       aggregation, analogous to a repeated-measures kappa-type distance.
#'   }
#'   In most applications, \code{delta = 1} should be used because it matches
#'   the usual quadratic distance used in repeated-measures CCC.
#
#' @param ci Logical. If TRUE, returns confidence intervals (default FALSE).
#' @param conf_level Confidence level for CI (default 0.95).
#' @param n_threads Integer (\eqn{\geq} 1). Number of OpenMP threads to use for computation.
#'   Defaults to \code{getOption("matrixCorr.threads", 1L)}.
#' @param verbose Logical. If TRUE, prints diagnostic output (default FALSE).
#'
#' @return
#' If \code{ci = FALSE}, a symmetric matrix of class \code{"ccc"} (estimates only).
#' If \code{ci = TRUE}, a list of class \code{"ccc"}, \code{"ccc_ci"} with elements:
#' \itemize{
#'   \item \code{est}: CCC estimate matrix
#'   \item \code{lwr.ci}: Lower bound matrix
#'   \item \code{upr.ci}: Upper bound matrix
#' }
#'
#' @details
#' This function computes pairwise Lin's Concordance Correlation Coefficient
#' (CCC) between methods in a repeated-measures design using a
#' U-statistics-based nonparametric estimator proposed by
#' Carrasco et al. (2013). It is computationally efficient and robust,
#' particularly for large-scale or balanced longitudinal designs.
#'
#' Lin's CCC is defined as
#' \deqn{
#' \rho_c = \frac{2 \cdot \mathrm{cov}(X, Y)}{\sigma_X^2 + \sigma_Y^2 +
#' (\mu_X - \mu_Y)^2}
#' }{
#' CCC = 2 * cov(X, Y) / [var(X) + var(Y) + (mean(X) - mean(Y))^2]
#' }
#' where:
#' \itemize{
#'   \item \eqn{X} and \eqn{Y} are paired measurements from two methods.
#'   \item \eqn{\mu_X}, \eqn{\mu_Y} are means, and \eqn{\sigma_X^2},
#'   \eqn{\sigma_Y^2} are variances.
#' }
#'
#' ## U-statistics Estimation
#' For repeated measures across \eqn{T} time points and \eqn{n} subjects we
#' assume
#' \itemize{
#'   \item all \eqn{n(n-1)} pairs of subjects are considered to compute a
#'   U-statistic estimator for within-method and cross-method distances.
#'   \item if `delta > 0`, pairwise distances are raised to a power before
#'   applying a time-weighted kernel matrix \eqn{D}.
#'   \item if `delta = 0`, the method reduces to a version similar to a
#'   repeated-measures kappa.
#' }
#'
#' ## Confidence Intervals
#' Confidence intervals are constructed using a **Fisher Z-transformation**
#' of the CCC. Specifically,
#' \itemize{
#'   \item The CCC is transformed using
#'   \eqn{Z = 0.5 \log((1 + \rho_c) / (1 - \rho_c))}.
#'   \item Standard errors are computed from the asymptotic variance of the
#'   U-statistic.
#'   \item Normal-based intervals are computed on the Z-scale and then
#'   back-transformed to the CCC scale.
#' }
#'
#' ## Assumptions
#' \itemize{
#'   \item The design must be **balanced**, where all subjects must have
#'   complete observations for all methods and time points.
#'   \item The method is **nonparametric** and does not require assumptions
#'   of normality or linear mixed effects.
#'   \item Weights (`Dmat`) allow differential importance of time points.
#' }
#'
#' For **unbalanced** or **complex hierarchical** data (e.g.,
#' missing timepoints, covariate adjustments), consider using
#' \code{\link{ccc_rm_reml}}, which uses a variance components approach
#' via linear mixed models.
#'
#' @references
#' Lin L (1989). A concordance correlation coefficient to evaluate reproducibility.
#' \emph{Biometrics}, 45: 255-268.
#'
#' Lin L (2000). A note on the concordance correlation coefficient.
#' \emph{Biometrics}, 56: 324-325.
#'
#' Carrasco JL, Jover L (2003). Estimating the concordance correlation coefficient:
#' a new approach. \emph{Computational Statistics & Data Analysis}, 47(4): 519-539.
#'
#' @seealso \code{\link{ccc}}, \code{\link{ccc_rm_reml}},
#' \code{\link{plot.ccc}}, \code{\link{print.ccc}}
#'
#' @examples
#' # Bland and Altman (1986): two peak-flow readings per meter per person (L/min).
#' path <- system.file("extdata", "peak-flow.csv", package = "matrixCorr")
#' flow <- utils::read.csv(path)
#' # Estimate concordance across meters using both readings.
#' fit <- ccc_rm_ustat(flow, response = "flow", subject = "subject",
#'                     method = "meter", time = "reading", ci = TRUE)
#' tidy(fit)
#'
#' @author Thiago de Paula Oliveira
#' @export
ccc_rm_ustat <- function(data,
                        response,
                        subject,
                        method,
                        time = NULL,
                        ci = FALSE,
                        conf_level = 0.95,
                        n_threads = getOption("matrixCorr.threads", 1L),
                        verbose = FALSE,
                        Dmat = NULL,
                        delta = 1) {
  df <- as.data.frame(data)

  req_cols <- c(response, subject, method)
  if (!is.null(time)) req_cols <- c(req_cols, time)
  check_required_cols(df, req_cols, df_arg = "data")

  if (!is.numeric(df[[response]])) {
    abort_bad_arg("response",
      message = "must reference a numeric column in {.arg data}."
    )
  }
  df[[subject]] <- droplevels(factor(df[[subject]]))
  df[[method]]  <- droplevels(factor(df[[method]]))
  method_levels <- levels(df[[method]])
  L <- length(method_levels)

  if (L < 2) {
    abort_bad_arg("method",
      message = "must have at least two levels."
    )
  }

  if (!is.null(time)) {
    df[[time]] <- droplevels(factor(df[[time]]))
    df$time_i <- as.integer(df[[time]]) - 1L
    ntime <- length(levels(df[[time]]))
  } else {
    df$time_i <- 0L
    ntime <- 1L
  }
  df$subject_i <- as.integer(df[[subject]]) - 1L

  check_scalar_nonneg(delta, arg = "delta", strict = FALSE)
  check_bool(ci, arg = "ci")
  check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  check_bool(verbose, arg = "verbose")
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")

  if (is.null(Dmat)) {
    Dmat <- diag(ntime)
  } else {
    Dmat <- as.matrix(Dmat)
    if (!is.numeric(Dmat) || any(!is.finite(Dmat))) {
      abort_bad_arg("Dmat",
        message = "must be a finite numeric matrix."
      )
    }
    check_matrix_dims(Dmat, nrow = ntime, ncol = ntime, arg = "Dmat")
    check_symmetric_matrix(Dmat, arg = "Dmat")
  }

  cccr_est <- matrix(1, L, L, dimnames = list(method_levels, method_levels))
  n_obs <- n_subjects <- matrix(NA_integer_, L, L, dimnames = dimnames(cccr_est))
  cccr_lwr <- matrix(NA_real_, L, L, dimnames = list(method_levels, method_levels))
  cccr_upr <- matrix(NA_real_, L, L, dimnames = list(method_levels, method_levels))

  needed <- c(response, method, subject)
  if (!is.null(time)) needed <- c(needed, time)
  complete_mask <- stats::complete.cases(df[, needed, drop = FALSE])
  response_vec <- df[[response]]
  subject_vec <- df$subject_i
  time_vec <- df$time_i
  method_code <- as.integer(df[[method]])
  rows_by_method <- split(seq_len(nrow(df)), method_code)

  prev_threads <- .mc_prepare_omp_threads(
    n_threads
  )
  if (!is.null(prev_threads)) {
    on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
  }
  inform_if_verbose(
    "Using {get_omp_threads()} OpenMP thread{?s}.",
    .verbose = verbose
  )

  # Loop over all method pairs
  for (i in 1:(L - 1)) {
    for (j in (i + 1):L) {
      m1 <- method_levels[i]
      m2 <- method_levels[j]

      pair_rows <- c(rows_by_method[[i]], rows_by_method[[j]])
      pair_rows <- pair_rows[complete_mask[pair_rows]]
      if (!length(pair_rows)) {
        cli::cli_abort(
          c(
            "No complete observations for method pair {.val {m1}} vs {.val {m2}}.",
            "i" = "Ensure each subject has both methods observed at the same time points."
          )
        )
      }

      sid <- subject_vec[pair_rows]
      tim <- time_vec[pair_rows]
      met_i <- as.integer(method_code[pair_rows] == j)
      uid <- sort(unique(sid))
      if (!length(uid)) {
        cli::cli_abort(
          "No subjects available for method pair {.val {m1}} vs {.val {m2}}."
        )
      }

      sid_idx <- match(sid, uid)
      rows_by_subj <- tabulate(sid_idx, nbins = length(uid))
      combo_code <- sid_idx + length(uid) * (tim + ntime * met_i)
      uniq_combo <- !duplicated(combo_code)
      uniq_by_subj <- tabulate(sid_idx[uniq_combo], nbins = length(uid))

      complete_subj <- (rows_by_subj == (ntime * 2L)) & (uniq_by_subj == (ntime * 2L))
      ns_complete <- sum(complete_subj)
      if (!ns_complete) {
        cli::cli_abort(
          "All subjects have incomplete method/time coverage for {.val {m1}} vs {.val {m2}}."
        )
      }

      if (ns_complete < 2L) {
        cli::cli_abort(
          c(
            "At least two subjects with complete observations are required for {.val {m1}} vs {.val {m2}}.",
            "i" = "Provide additional subjects or relax filtering so each retained subject has both methods at all time points."
          )
        )
      }

      keep_mask <- complete_subj[sid_idx]
      pair_rows <- pair_rows[keep_mask]
      tim <- tim[keep_mask]
      met_i <- met_i[keep_mask]
      complete_map <- cumsum(complete_subj) - 1L
      subject_pair <- complete_map[sid_idx[keep_mask]]
      ns <- ns_complete

      res <- cccUst_rcpp(response_vec[pair_rows],
                         met_i,
                         tim,
                         subject_pair,
                         0, 1,
                         ntime, ns,
                         Dmat, delta,
                         conf_level)

      n_obs[i, j] <- n_obs[j, i] <- length(pair_rows)
      n_subjects[i, j] <- n_subjects[j, i] <- ns
      cccr_est[i, j] <- cccr_est[j, i] <- res$CCC
      cccr_lwr[i, j] <- cccr_lwr[j, i] <- res$LL_CI
      cccr_upr[i, j] <- cccr_upr[j, i] <- res$UL_CI
    }
  }

  if (ci) {
    result <- structure(list(est = cccr_est, lwr.ci = cccr_lwr, upr.ci = cccr_upr),
                        class = c("ccc", "ccc_ci"))
  } else {
    result <- structure(cccr_est, class = c("ccc", "matrix"))
  }
  attr(result, "method") <- "Repeated-measures Lin's concordance"
  attr(result, "description") <- if (ci) {
    "Repeated-measures CCC (pairwise) with confidence intervals"
  } else {
    "Repeated-measures CCC (pairwise matrix)"
  }
  attr(result, "package") <- "matrixCorr"
  attr(result, "n_obs") <- n_obs
  attr(result, "n_subjects") <- n_subjects
  if (ci) attr(result, "conf.level") <- conf_level

  return(result)
}

#' @title Concordance Correlation via REML (Linear Mixed-Effects Model)
#'
#' @description
#' Compute Lin's Concordance Correlation Coefficient (CCC) from a linear
#' mixed-effects model fitted by REML. The fixed-effects part can include
#' \code{method} and/or \code{time} (optionally their interaction), with a
#' subject-specific random intercept to capture between-subject variation.
#' Large \eqn{n \times n} inversions are avoided by solving small per-subject
#' systems.
#'
#' \strong{Assumption:} time levels are treated as \emph{regular, equally spaced}
#' visits indexed by their order within subject. The AR(1) residual model is
#' in discrete time on the visit index (not calendar time). \code{NA} time codes
#' break the serial run. Gaps in the factor levels are \emph{ignored} (adjacent
#' observed visits are treated as lag-1).
#'
#' @param data A data frame.
#' @param response Character. Response variable name.
#' @param subject Character. Subject ID variable name.
#' @param method Character or \code{NULL}. Optional column name of method factor
#'   (added to fixed effects).
#' @param time Character or \code{NULL}. Optional column name of time factor
#'   (added to fixed effects).
#' @param interaction Logical. Include \code{method:time} interaction?
#'   (default \code{FALSE}).
#' @param max_iter Integer. Maximum iterations for variance-component updates
#'   (default \code{100}).
#' @param tol Numeric. Convergence tolerance on parameter change
#'   (default \code{1e-6}).
#'
#' @param Dmat Optional \eqn{n_t \times n_t} numeric matrix to weight/aggregate
#'   time-specific fixed biases in the \eqn{S_B} quadratic form. If supplied, it
#'   is used (after optional mass rescaling; see \code{Dmat_rescale}) whenever at
#'   least two \emph{present} time levels exist; otherwise it is ignored. \strong{If
#'   \code{Dmat} is \code{NULL}}, a canonical kernel \eqn{D_m} is \emph{constructed}
#'   from \code{Dmat_type} and \code{Dmat_weights} (see below). \code{Dmat} should be
#'   symmetric positive semidefinite; small asymmetries are symmetrized internally.
#'
#' @param Dmat_type Character, one of \code{c("time-avg","typical-visit",
#'   "weighted-avg","weighted-sq")}. Only used when \code{Dmat = NULL}.
#'   It selects the aggregation target for time-specific fixed biases in
#'   \eqn{S_B}. Options are:
#'
#'   \itemize{
#'     \item \code{"time-avg"}: square of the time-averaged bias, \eqn{D_m=(1/n_t)\,11^\top}.
#'     \item \code{"typical-visit"}: average of squared per-time biases, \eqn{D_m=I_{n_t}}.
#'     \item \code{"weighted-avg"}: square of a weighted average, \eqn{D_m=n_t\,w\,w^\top} with \eqn{\sum w=1}.
#'     \item \code{"weighted-sq"}: weighted average of squared biases, \eqn{D_m=n_t\,\mathrm{diag}(w)} with \eqn{\sum w=1}.
#'   }
#'   Pick \code{"time-avg"} for CCC targeting the time-averaged measurement; pick
#'   \code{"typical-visit"} for CCC targeting a randomly sampled visit (typical occasion).
#'   Default \code{"time-avg"}.
#'
#' @param Dmat_weights Optional numeric weights \eqn{w} used when
#'   \code{Dmat_type \%in\% c("weighted-avg","weighted-sq")}. Must be nonnegative and
#'   finite. If \code{names(w)} are provided, they should match the \emph{full} time
#'   levels in \code{data}; they are aligned to the \emph{present} time subset per fit.
#'   If unnamed, the length must equal the number of present time levels. In all cases
#'   \eqn{w} is internally normalized to sum to 1.
#'
#' @param Dmat_rescale Logical. When \code{TRUE} (default), the supplied/built
#'   \eqn{D_m} is rescaled to satisfy the simple mass rule
#'   \eqn{1^\top D_m 1 = n_t}. This keeps the \eqn{S_B} denominator invariant and
#'   harmonizes with the \eqn{\kappa}-shrinkage used for variance terms.
#'
#' @param ci Logical. If \code{TRUE}, return a CI container; limits are computed
#'   by a large-sample delta method for CCC (see \strong{CIs} note below).
#' @param conf_level Numeric in \eqn{(0,1)}. Confidence level when
#'   \code{ci = TRUE} (default \code{0.95}).
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads to use for
#'   computation. Defaults to \code{getOption("matrixCorr.threads", 1L)}.
#' @param ci_mode Character scalar; one of \code{c("auto","raw","logit")}.
#'   Controls how confidence intervals are computed when \code{ci = TRUE}.
#'   If \code{"raw"}, a Wald CI is formed on the CCC scale and truncated to
#'   \code{[0,1]}. If \code{"logit"}, a Wald CI is computed on the
#'   \eqn{\mathrm{logit}(\mathrm{CCC})} scale and back-transformed to the
#'   original scale (often more stable near 0 or 1). If \code{"auto"}
#'   (default), the method is chosen per estimate based on simple diagnostics
#'   (e.g., proximity to the \code{[0,1]} boundary / numerical stability),
#'   typically preferring \code{"logit"} near the boundaries and \code{"raw"}
#'   otherwise.
#' @param verbose Logical. If \code{TRUE}, prints a structured summary of the
#'   fitted variance components and \eqn{S_B} for each fit. Default \code{FALSE}.
#' @param digits Integer \eqn{(\ge 0)}. Number of decimal places to use in the
#'   printed summary when \code{verbose = TRUE}. Default \code{4}.
#' @param use_message Logical. When \code{verbose = TRUE}, verbose summaries
#'   are emitted with \pkg{cli} messages.
#'
#' @param ar Character. Residual correlation structure: \code{"none"} (iid,
#'   default), \code{"ar1"} within contiguous visit runs, or \code{"car1"}
#'   within the observed elapsed times for each subject and method. The
#'   continuous-time model requires a visit column and \code{slope = "none"}.
#'   It uses Gaussian maximum likelihood and the existing CCC bias correction.
#' @param elapsed Numeric elapsed-time column for `ar = "car1"`. Visit
#'   identity remains in `time`.
#' @param decay Positive continuous-time decay per unit of elapsed time, or
#'   `NA_real_` to estimate it by Gaussian ML. The fitted decay, half-life,
#'   likelihood and status are recorded in the `car1` attribute.
#' @param ar_rho Numeric in \eqn{(-0.999,\,0.999)} or \code{NA}.
#'   If \code{ar = "ar1"} and \code{ar_rho} is finite, it is treated as fixed.
#'   If \code{ar = "ar1"} and \code{ar_rho = NA}, \eqn{\rho} is estimated by
#'   profiling a 1-D objective (REML when available; an approximation otherwise).
#'   Default \code{NA_real_}. Automatic estimation searches \eqn{[-0.99, 0.99]}
#'   on the Fisher scale. The \code{ar1_profile} attribute contains per-pair
#'   likelihoods, estimates and diagnostic status. Wald intervals are withheld
#'   if the estimate reaches the guard or the sampled likelihood support
#'   reaches a guard or spans at least 0.5 correlation units. Sampled values
#'   are supported when twice their log-likelihood drop is at most the
#'   \code{conf_level} quantile of a chi-squared distribution with one degree
#'   of freedom. This is a sensitivity diagnostic. For other fits, Wald
#'   intervals condition on the estimated correlation.
#' @param slope Character. Optional extra random-effect design \eqn{Z}.
#'   With \code{"subject"} a single random slope is added (one column in \eqn{Z});
#'   with \code{"method"} one column per method level is added; with
#'   \code{"custom"} you provide \code{slope_Z} directly. Default
#'   \code{c("none","subject","method","custom")}.
#' @param slope_var For \code{slope \%in\% c("subject","method")}, a character
#'   string giving the name of a column in \code{data} used as the slope regressor
#'   (e.g., centered time). It is looked up inside \code{data}; do not
#'   pass the vector itself. NAs are treated as zeros in \eqn{Z}.
#' @param slope_Z For \code{slope = "custom"}, a numeric matrix with \eqn{n}
#'   rows (same order as \code{data}) providing the full extra random-effect
#'   design \eqn{Z}. \strong{Each column of \code{slope_Z} has its own variance
#'   component} \eqn{\sigma_{Z,j}^2}; columns are treated as \emph{uncorrelated}
#'   (diagonal block in \eqn{G}). Ignored otherwise.
#' @param drop_zero_cols Logical. When \code{slope = "method"}, drop all-zero
#'   columns of \eqn{Z} after subsetting (useful in pairwise fits). Default
#'   \code{TRUE}.
#'
#' @param vc_select Character scalar; one of \code{c("auto","none")}.
#'   Controls how the subject by method \eqn{\sigma^2_{A\times M}} ("subj_method") and
#'   subject by time \eqn{\sigma^2_{A\times T}} ("subj_time") variance components are
#'   included. If \code{"auto"} (default), the function performs boundary-aware
#'   REML likelihood-ratio tests (LRTs; null on the boundary at zero with a
#'   half-\eqn{\chi^2_1} reference) to decide whether to retain each component,
#'   in the order given by \code{vc_test_order}. If \code{"none"}, no testing
#'   is done and inclusion is taken from \code{include_subj_method}/\code{include_subj_time}
#'   (or, if \code{NULL}, from the mere presence of the corresponding factor in
#'   the design).  In pairwise fits, the decision is made independently for each
#'   method pair.
#'
#' @param vc_alpha Numeric scalar in \eqn{(0,1)}; default \code{0.05}.
#'   Per-component significance level for the boundary-aware REML LRTs used when
#'   \code{vc_select = "auto"}. The tests are one-sided for variance components
#'   on the boundary and are *not* multiplicity-adjusted.
#'
#' @param vc_test_order Character vector (length 2) with a permutation of
#'   \code{c("subj_time","subj_method")}; default \code{c("subj_time","subj_method")}. Specifies the order
#'   in which the two variance components are tested when \code{vc_select = "auto"}.
#'   The component tested first may be dropped before testing the second. If a
#'   factor is absent in the design (e.g., no time factor so "subj_time" is undefined),
#'   the corresponding test is skipped.
#'
#' @param include_subj_method,include_subj_time Logical scalars or \code{NULL}.
#'   When \code{vc_select = "none"}, these control whether the
#'   \eqn{\sigma^2_{A\times M}} ("subj_method") and \eqn{\sigma^2_{A\times T}} ("subj_time")
#'   random effects are included (\code{TRUE}) or excluded (\code{FALSE}) in the model.
#'   If \code{NULL} (default), inclusion defaults to the presence of the
#'   corresponding factor in the data (i.e., at least two method/time levels).
#'   When \code{vc_select = "auto"}, these arguments are ignored (automatic
#'   selection is used instead).
#'
#' @param sb_zero_tol Non-negative numeric scalar; default \code{1e-10}.
#'   Numerical threshold for the fixed-effect dispersion term \eqn{S_B}.
#'   After computing \eqn{\widehat{S_B}} and its delta-method variance, if
#'   \eqn{\widehat{S_B} \le} \code{sb_zero_tol} or non-finite, the procedure
#'   treats \eqn{S_B} as fixed at zero in the delta step. It sets
#'   \eqn{d_{S_B}=0} and \eqn{\mathrm{Var}(\widehat{S_B})=0}, preventing
#'   numerical blow-ups of \code{SE(CCC)} when \eqn{\widehat{S_B}\to 0} and the
#'   fixed-effects variance is ill-conditioned for the contrast. This stabilises
#'   inference in rare boundary cases; it has no effect when
#'   \eqn{\widehat{S_B}} is comfortably above the threshold.

#'
#' @details
#' For measurement \eqn{y_{ij}} on subject \eqn{i} under fixed
#' levels (method, time), we fit
#' \deqn{ y = X\beta + Zu + \varepsilon,\qquad
#'        u \sim N(0,\,G),\ \varepsilon \sim N(0,\,R). }
#' Notation: \eqn{m} subjects, \eqn{n=\sum_i n_i} total rows;
#' \eqn{nm} method levels; \eqn{nt} time levels; \eqn{q_Z} extra
#' random-slope columns (if any); \eqn{r=1+nm+nt} (or \eqn{1+nm+nt+q_Z} with slopes).
#' Here \eqn{Z} is the subject-structured random-effects design and \eqn{G} is
#' block-diagonal at the subject level with the following \emph{per-subject}
#' parameterisation. Specifically,
#' \itemize{
#'   \item one random intercept with variance \eqn{\sigma_A^2};
#'   \item optionally, \emph{method} deviations (one column per method level)
#'         with a common variance \eqn{\sigma_{A\times M}^2} and zero
#'         covariances across levels (i.e., multiple of an identity);
#'   \item optionally, \emph{time} deviations (one column per time level)
#'         with a common variance \eqn{\sigma_{A\times T}^2} and zero
#'         covariances across levels;
#'   \item optionally, an \emph{extra} random effect aligned with \eqn{Z}
#'         (random slope), where each \emph{column} has its own variance
#'         \eqn{\sigma_{Z,j}^2} and columns are uncorrelated.
#' }
#' The fixed-effects design is \code{~ 1 + method + time} and, if
#' \code{interaction=TRUE}, \code{+ method:time}.
#'
#' \strong{Residual correlation \eqn{R} (regular, equally spaced time).}
#' Write \eqn{R_i=\sigma_E^2\,C_i(\rho)}. With \code{ar="none"}, \eqn{C_i=I}.
#' With \code{ar="ar1"}, within-subject residuals follow a \emph{discrete} AR(1)
#' process along the visit index after sorting by increasing time level. Ties
#' retain input order, and any \code{NA} time code breaks the series so each
#' contiguous block of non-\code{NA} times forms a run. The correlation
#' between \emph{adjacent observed visits} in a run is \eqn{\rho}; we do not use
#' calendar-time gaps. Internally we work with the \emph{precision} of the AR(1)
#' correlation: for a run of length \eqn{L\ge 2}, the tridiagonal inverse has
#' \deqn{ (C^{-1})_{11}=(C^{-1})_{LL}=\frac{1}{1-\rho^2},\quad
#'        (C^{-1})_{tt}=\frac{1+\rho^2}{1-\rho^2}\ (2\le t\le L-1),\quad
#'        (C^{-1})_{t,t+1}=(C^{-1})_{t+1,t}=\frac{-\rho}{1-\rho^2}. }
#' The working inverse is \eqn{\,R_i^{-1}=\sigma_E^{-2}\,C_i(\rho)^{-1}}.
#'
#' \strong{Per-subject Woodbury system.} For subject \eqn{i} with \eqn{n_i}
#' rows, define the per-subject random-effects design \eqn{U_i} (columns:
#' intercept, method indicators, time indicators; dimension
#' \eqn{\,r=1+nm+nt\,}). The core never forms
#' \eqn{V_i = R_i + U_i G U_i^\top} explicitly. Instead,
#' \deqn{ M_i \;=\; G^{-1} \;+\; U_i^\top R_i^{-1} U_i, }
#' and accumulates GLS blocks via rank-\eqn{r} corrections using
#' \eqn{\,V_i^{-1} = R_i^{-1}-R_i^{-1}U_i M_i^{-1}U_i^\top R_i^{-1}\,}:
#' \deqn{ X^\top V^{-1} X \;=\; \sum_i \Big[
#'        X_i^\top R_i^{-1}X_i \;-\; (X_i^\top R_i^{-1}U_i)\,
#'        M_i^{-1}\,(U_i^\top R_i^{-1}X_i) \Big], }
#' \deqn{ X^\top V^{-1} y \;=\; \sum_i \Big[
#'        X_i^\top R_i^{-1}y_i \;-\; (X_i^\top R_i^{-1}U_i)\,M_i^{-1}\,
#'        (U_i^\top R_i^{-1}y_i) \Big]. }
#' Because \eqn{G^{-1}} is diagonal with positive entries, each \eqn{M_i} is
#' symmetric positive definite; solves/inversions use symmetric-PD routines with
#' a small diagonal ridge and a pseudo-inverse if needed.
#'
#' \strong{Random-slope \eqn{Z}.}
#' Besides \eqn{U_i}, the function can include an extra design \eqn{Z_i}.
#' \itemize{
#'   \item \code{slope="subject"}: \eqn{Z} has one column (the regressor in
#'         \code{slope_var}); \eqn{Z_{i}} is the subject-\eqn{i} block, with its own
#'         variance \eqn{\sigma_{Z,1}^2}.
#'   \item \code{slope="method"}: \eqn{Z} has one column per method level;
#'         row \eqn{t} uses the slope regressor if its method equals level \eqn{\ell},
#'         otherwise 0; all-zero columns can be dropped via
#'         \code{drop_zero_cols=TRUE} after subsetting. Each column has its own
#'         variance \eqn{\sigma_{Z,\ell}^2}.
#'   \item \code{slope="custom"}: \eqn{Z} is provided fully via \code{slope_Z}.
#'         Each column is an independent random effect with its own variance
#'         \eqn{\sigma_{Z,j}^2}; cross-covariances among columns are set to 0.
#' }
#' Computations simply augment \eqn{\tilde U_i=[U_i\ Z_i]} and the corresponding
#' inverse-variance block. The EM updates then include, for each column \eqn{j=1,\ldots,q_Z},
#' \deqn{ \sigma_{Z,j}^{2\,(new)} \;=\; \frac{1}{m}
#'       \sum_{i=1}^m \Big( b_{i,\text{extra},j}^2 +
#'       (M_i^{-1})_{\text{extra},jj} \Big)
#'       \quad (\text{if } q_Z>0). }
#' \emph{Interpretation:} the \eqn{\sigma_{Z,j}^2} represent additional within-subject
#' variability explained by the slope regressor(s) in column \eqn{j} and are \emph{not} part of the CCC
#' denominator (agreement across methods/time).
#'
#' \strong{EM-style variance-component updates.} With current \eqn{\hat\beta},
#' form residuals \eqn{r_i = y_i - X_i\hat\beta}. The BLUPs and conditional
#' covariances are
#' \deqn{ b_i \;=\; M_i^{-1}\,(U_i^\top R_i^{-1} r_i), \qquad
#'       \mathrm{Var}(b_i\mid y) \;=\; M_i^{-1}. }
#' Let \eqn{e_i=r_i-U_i b_i}. Expected squares then yield closed-form updates:
#' \deqn{ \sigma_A^{2\,(new)} \;=\; \frac{1}{m}\sum_i \Big( b_{i,0}^2 +
#' (M_i^{-1})_{00} \Big), }
#' \deqn{ \sigma_{A\times M}^{2\,(new)} \;=\; \frac{1}{m\,nm}
#'       \sum_i \sum_{\ell=1}^{nm}\!\Big( b_{i,\ell}^2 +
#'       (M_i^{-1})_{\ell\ell} \Big)
#'       \quad (\text{if } nm>0), }
#' \deqn{ \sigma_{A\times T}^{2\,(new)} \;=\; \frac{1}{m\,nt}
#'       \sum_i \sum_{t=1}^{nt}
#'       \Big( b_{i,t}^2 + (M_i^{-1})_{tt} \Big)
#'       \quad (\text{if } nt>0), }
#' \deqn{ \sigma_E^{2\,(new)} \;=\; \frac{1}{n} \sum_i
#'       \Big( e_i^\top C_i(\rho)^{-1} e_i \;+\;
#'       \mathrm{tr}\!\big(M_i^{-1}U_i^\top C_i(\rho)^{-1} U_i\big) \Big), }
#' together with the per-column update for \eqn{\sigma_{Z,j}^2} given above.
#' Iterate until the \eqn{\ell_1} change across components is \eqn{<}\code{tol}
#' or \code{max_iter} is reached.
#'
#' \strong{Fixed-effect dispersion \eqn{S_B}: choosing the time-kernel \eqn{D_m}.}
#'
#' Let \eqn{d = L^\top \hat\beta} stack the within-time, pairwise method differences,
#' grouped by time as \eqn{d=(d_1^\top,\ldots,d_{n_t}^\top)^\top} with
#' \eqn{d_t \in \mathbb{R}^{P}} and \eqn{P = n_m(n_m-1)}. The symmetric
#' positive semidefinite kernel \eqn{D_m \succeq 0} selects which functional of the
#' bias profile \eqn{t \mapsto d_t} is targeted by \eqn{S_B}. Internally, the code
#' rescales any supplied/built \eqn{D_m} to satisfy \eqn{1^\top D_m 1 = n_t} for
#' stability and comparability.
#'
#' \itemize{
#'   \item \code{Dmat_type = "time-avg"} (square of the time-averaged bias).
#'     Let \deqn{ w \;=\; \frac{1}{n_t}\,\mathbf{1}_{n_t}, \qquad
#'                D_m \;\propto\; I_P \otimes (w\,w^\top), }
#'     so that
#'     \deqn{ d^\top D_m d \;\propto\; \sum_{p=1}^{P}
#'            \left( \frac{1}{n_t}\sum_{t=1}^{n_t} d_{t,p} \right)^{\!2}. }
#'     Methods have equal \eqn{\textit{time-averaged}}
#'     means within subject, i.e. \eqn{\sum_{t=1}^{n_t} d_{t,p}/n_t = 0} for all
#'     \eqn{p}. Appropriate when decisions depend on an average over time and
#'     opposite-signed biases are allowed to cancel.
#'
#'   \item \code{Dmat_type = "typical-visit"} (average of squared per-time biases).
#'     With equal visit probability, take
#'     \deqn{ D_m \;\propto\; I_P \otimes
#'            \mathrm{diag}\!\Big(\tfrac{1}{n_t},\ldots,\tfrac{1}{n_t}\Big), }
#'     yielding
#'     \deqn{ d^\top D_m d \;\propto\; \frac{1}{n_t}
#'            \sum_{t=1}^{n_t}\sum_{p=1}^{P} d_{t,p}^{\,2}. }
#'     Methods agree on a \eqn{\textit{typical}}
#'     occasion drawn uniformly from the visit set. Use when each visit matters
#'     on its own; alternating signs \eqn{d_{t,p}} do not cancel.
#'
#'   \item \code{Dmat_type = "weighted-avg"} (square of a weighted time average).
#'     For user weights \eqn{a=(a_1,\ldots,a_{n_t})^\top} with \eqn{a_t \ge 0}, set
#'     \deqn{ w \;=\; \frac{a}{\sum_{t=1}^{n_t} a_t}, \qquad
#'            D_m \;\propto\; I_P \otimes (w\,w^\top), }
#'     so that
#'     \deqn{ d^\top D_m d \;\propto\; \sum_{p=1}^{P}
#'            \left( \sum_{t=1}^{n_t} w_t\, d_{t,p} \right)^{\!2}. }
#'     Methods have equal \eqn{\textit{weighted
#'     time-averaged}} means, i.e. \eqn{\sum_{t=1}^{n_t} w_t\, d_{t,p} = 0} for all
#'     \eqn{p}. Use when some visits (e.g., baseline/harvest) are a priori more
#'     influential; opposite-signed biases may cancel according to \eqn{w}.
#'
#'   \item \code{Dmat_type = "weighted-sq"} (weighted average of squared per-time biases).
#'     With the same weights \eqn{w}, take
#'     \deqn{ D_m \;\propto\; I_P \otimes \mathrm{diag}(w_1,\ldots,w_{n_t}), }
#'     giving
#'     \deqn{ d^\top D_m d \;\propto\; \sum_{t=1}^{n_t} w_t
#'            \sum_{p=1}^{P} d_{t,p}^{\,2}. }
#'     Methods agree at visits sampled with
#'     probabilities \eqn{\{w_t\}}, counting each visit's discrepancy on its own.
#'     Use when per-visit agreement is required but some visits should be
#'     emphasised more than others.
#' }
#'
#' \strong{Time-averaging for CCC (regular visits).}
#' The reported CCC targets agreement of the \emph{time-averaged} measurements
#' per method within subject by default (\code{Dmat_type="time-avg"}). Averaging over \eqn{T}
#' non-\code{NA} visits shrinks time-varying components by
#' \deqn{ \kappa_T^{(g)} \;=\; 1/T, \qquad
#'       \kappa_T^{(e)} \;=\; \{T + 2\sum_{k=1}^{T-1}(T-k)\rho^k\}/T^2, }
#' with \eqn{\kappa_T^{(e)}=1/T} when residuals are i.i.d. With unbalanced \eqn{T}, the
#' implementation averages the per-(subject,method) \eqn{\kappa} values across the
#' pairs contributing to CCC and then clamps \eqn{\kappa_T^{(e)}} to
#' \eqn{[10^{-12},\,1]} for numerical stability. Choosing
#' \code{Dmat_type="typical-visit"} makes \eqn{S_B} match the interpretation of a
#' randomly sampled occasion instead.
#'
#' \strong{Concordance correlation coefficient.} The CCC used is
#' \deqn{ \mathrm{CCC} \;=\;
#'       \frac{\sigma_A^2 + \kappa_T^{(g)}\,\sigma_{A\times T}^2}
#'            {\sigma_A^2 + \sigma_{A\times M}^2 +
#'             \kappa_T^{(g)}\,\sigma_{A\times T}^2 + S_B +
#'             \kappa_T^{(e)}\,\sigma_E^2}. }
#' Special cases: with no method factor, \eqn{S_B=\sigma_{A\times M}^2=0}; with
#' a single time level, \eqn{\sigma_{A\times T}^2=0} (no \eqn{\kappa}-shrinkage).
#' When \eqn{T=1} or \eqn{\rho=0}, both \eqn{\kappa}-factors equal 1. The \emph{extra}
#' random-effect variances \eqn{\{\sigma_{Z,j}^2\}} (if used) are \emph{not} included.
#'
#' \strong{CIs / SEs (delta method for CCC).}
#' Let
#' \deqn{ \theta \;=\; \big(\sigma_A^2,\ \sigma_{A\times M}^2,\
#' \sigma_{A\times T}^2,\ \sigma_E^2,\ S_B\big)^\top, }
#' and write \eqn{\mathrm{CCC}(\theta)=N/D} with
#' \eqn{N=\sigma_A^2+\kappa_T^{(g)}\sigma_{A\times T}^2} and
#' \eqn{D=\sigma_A^2+\sigma_{A\times M}^2+\kappa_T^{(g)}\sigma_{A\times T}^2+S_B+\kappa_T^{(e)}\sigma_E^2}.
#' The gradient components are
#' \deqn{ \frac{\partial\,\mathrm{CCC}}{\partial \sigma_A^2}
#'       \;=\; \frac{\sigma_{A\times M}^2 + S_B + \kappa_T^{(e)}\sigma_E^2}{D^2}, }
#' \deqn{ \frac{\partial\,\mathrm{CCC}}{\partial \sigma_{A\times M}^2}
#'       \;=\; -\,\frac{N}{D^2}, \qquad
#'        \frac{\partial\,\mathrm{CCC}}{\partial \sigma_{A\times T}^2}
#'       \;=\; \frac{\kappa_T^{(g)}\big(\sigma_{A\times M}^2 + S_B +
#'                                     \kappa_T^{(e)}\sigma_E^2\big)}{D^2}, }
#' \deqn{ \frac{\partial\,\mathrm{CCC}}{\partial \sigma_E^2}
#'       \;=\; -\,\frac{\kappa_T^{(e)}\,N}{D^2}, \qquad
#'        \frac{\partial\,\mathrm{CCC}}{\partial S_B}
#'       \;=\; -\,\frac{N}{D^2}. }
#'
#' \emph{Estimating \eqn{\mathrm{Var}(\hat\theta)}.}
#' The EM updates write each variance component as an average of per-subject
#' quantities. For subject \eqn{i},
#' \deqn{ t_{A,i} \;=\; b_{i,0}^2 + (M_i^{-1})_{00},\qquad
#'        t_{M,i} \;=\; \frac{1}{nm}\sum_{\ell=1}^{nm}
#'                        \Big(b_{i,\ell}^2 + (M_i^{-1})_{\ell\ell}\Big), }
#' \deqn{ t_{T,i} \;=\; \frac{1}{nt}\sum_{j=1}^{nt}
#'                        \Big(b_{i,j}^2 + (M_i^{-1})_{jj}\Big),\qquad
#'        s_i \;=\; \frac{e_i^\top C_i(\rho)^{-1} e_i +
#'        \mathrm{tr}\!\big(M_i^{-1}U_i^\top C_i(\rho)^{-1} U_i\big)}{n_i}, }
#' where \eqn{b_i = M_i^{-1}(U_i^\top R_i^{-1} r_i)} and
#' \eqn{M_i = G^{-1} + U_i^\top R_i^{-1} U_i}.
#' With \eqn{m} subjects, form the empirical covariance of the stacked
#' subject vectors and scale by \eqn{m} to approximate the covariance of the
#' means:
#' \deqn{ \widehat{\mathrm{Cov}}\!\left(
#'       \begin{bmatrix} t_{A,\cdot} \\ t_{M,\cdot} \\ t_{T,\cdot} \end{bmatrix}
#'       \right)
#'       \;\approx\; \frac{1}{m}\,
#'        \mathrm{Cov}_i\!\left(
#'       \begin{bmatrix} t_{A,i} \\ t_{M,i} \\ t_{T,i} \end{bmatrix}\right). }
#' (Drop rows/columns as needed when \code{nm==0} or \code{nt==0}.)
#'
#' The residual variance estimator is a weighted mean
#' \eqn{\hat\sigma_E^2=\sum_i w_i s_i} with \eqn{w_i=n_i/n}. Its variance is
#' approximated by the variance of a weighted mean of independent terms,
#' \deqn{ \widehat{\mathrm{Var}}(\hat\sigma_E^2)
#'       \;\approx\; \Big(\sum_i w_i^2\Big)\,\widehat{\mathrm{Var}}(s_i), }
#' where \eqn{\widehat{\mathrm{Var}}(s_i)} is the sample variance across
#' subjects. The method-dispersion term uses the quadratic-form delta already
#' computed for \eqn{S_B}:
#' \deqn{ \widehat{\mathrm{Var}}(S_B)
#'       \;=\; \frac{2\,\mathrm{tr}\!\big((A_{\!fix}\,\mathrm{Var}(\hat\beta))^2\big)
#'              \;+\; 4\,\hat\beta^\top A_{\!fix}\,\mathrm{Var}(\hat\beta)\,
#'              A_{\!fix}\,\hat\beta}
#'                    {\big[nm\,(nm-1)\,\max(nt,1)\big]^2}, }
#' with \eqn{A_{\!fix}=L\,D_m\,L^\top}.
#'
#' \emph{Putting it together.} Assemble
#' \eqn{\widehat{\mathrm{Var}}(\hat\theta)} by combining the
#' \eqn{(\sigma_A^2,\sigma_{A\times M}^2,\sigma_{A\times T}^2)} covariance
#' block from the subject-level empirical covariance, add the
#' \eqn{\widehat{\mathrm{Var}}(\hat\sigma_E^2)} and
#' \eqn{\widehat{\mathrm{Var}}(S_B)} terms on the diagonal,
#' and ignore cross-covariances across these blocks (a standard large-sample
#' simplification). Then
#' \deqn{ \widehat{\mathrm{se}}\{\widehat{\mathrm{CCC}}\}
#'       \;=\; \sqrt{\,\nabla \mathrm{CCC}(\hat\theta)^\top\,
#'                     \widehat{\mathrm{Var}}(\hat\theta)\,
#'                     \nabla \mathrm{CCC}(\hat\theta)\,}. }
#'
#' A two-sided \eqn{(1-\alpha)} normal CI is
#' \deqn{ \widehat{\mathrm{CCC}} \;\pm\; z_{1-\alpha/2}\,
#'       \widehat{\mathrm{se}}\{\widehat{\mathrm{CCC}}\}, }
#' truncated to \eqn{[0,1]} in the output for convenience. When \eqn{S_B} is
#' truncated at 0 or samples are very small/imbalanced, the normal CI can be
#' mildly anti-conservative near the boundary; a logit transform for CCC or a
#' subject-level (cluster) bootstrap can be used for sensitivity analysis.
#'
#' \strong{Choosing \eqn{\rho} for AR(1).}
#' When \code{ar="ar1"} and \code{ar_rho = NA}, \eqn{\rho} is estimated by
#' profiling the REML log-likelihood at \eqn{(\hat\beta,\hat G,\hat\sigma_E^2)}.
#' With very few visits per subject, \eqn{\rho} can be weakly identified; consider
#' sensitivity checks over a plausible range.
#'
#' Failure to estimate the requested residual covariance structure produces an
#' informative error. Any decision to fit a simpler statistical model must be
#' made explicitly by the analyst. Convergence failure does not constitute
#' statistical evidence supporting residual independence. Independent residuals
#' can be requested with \code{ar = "none"}. Omitting \code{time} with that
#' default still uses the U-statistic estimator. Requesting \code{ar = "ar1"}
#' or \code{ar = "car1"} without the repeated measurements needed to identify
#' that structure is an error.
#'
#' @section Notes on stability and performance:
#' All per-subject solves are \eqn{\,r\times r} with \eqn{r=1+nm+nt+q_Z}, so cost
#' scales with the number of subjects and the fixed-effects dimension rather
#' than the total number of observations. Solvers use symmetric-PD paths with
#' a small diagonal ridge and pseudo-inverse,
#' which helps for very small/unbalanced subsets and near-boundary estimates.
#' For \code{AR(1)}, observations are ordered by time within subject; \code{NA} time codes
#' break the run, and gaps between factor levels are treated as regular steps
#' (elapsed time is not used).
#'
#' \emph{Heteroscedastic slopes across \eqn{Z} columns are supported.}
#' Each \eqn{Z} column has its own variance component \eqn{\sigma_{Z,j}^2}, but
#' cross-covariances among \eqn{Z} columns are set to zero (diagonal block). Column
#' rescaling changes the implied prior on \eqn{b_{i,\text{extra}}} but does not
#' introduce correlations.
#'
#' @section Threading and BLAS guards:
#' The C++ backend uses OpenMP loops while also forcing vendor BLAS libraries to
#' run single-threaded so that overall CPU usage stays predictable. This guard
#' is applied to OpenBLAS, Apple's Accelerate, and Intel MKL when their runtime
#' controls are available. You can opt out manually by setting
#' \code{MATRIXCORR_DISABLE_BLAS_GUARD=1} in the environment before loading
#' \pkg{matrixCorr}.
#'
#' @seealso \code{build_L_Dm_Z_cpp}
#' for constructing \eqn{L}/\eqn{D_m}/\eqn{Z}; \code{\link{ccc_rm_ustat}}
#' for a U-statistic alternative; and \pkg{cccrm} for a reference approach via
#' \pkg{nlme}.
#'
#' @references
#' Lin L (1989). A concordance correlation coefficient to evaluate reproducibility.
#' \emph{Biometrics}, 45: 255-268.
#'
#' Lin L (2000). A note on the concordance correlation coefficient.
#' \emph{Biometrics}, 56: 324-325.
#'
#' Carrasco, J. L. et al. (2013). Estimation of the concordance
#' correlation coefficient for repeated measures using SAS and R.
#' \emph{Computer Methods and Programs in Biomedicine}, 109(3), 293-304.
#' \doi{10.1016/j.cmpb.2012.09.002}
#'
#' King et al. (2007). A Class of Repeated Measures Concordance
#' Correlation Coefficients.
#' \emph{Journal of Biopharmaceutical Statistics}, 17(4).
#' \doi{10.1080/10543400701329455}
#'
#' @examples
#' # Bland and Altman (1986): two peak-flow readings per meter per person (L/min).
#' path <- system.file("extdata", "peak-flow.csv", package = "matrixCorr")
#' flow <- utils::read.csv(path)
#' # Estimate concordance across meters with a mixed model.
#' fit <- ccc_rm_reml(flow, response = "flow", subject = "subject",
#'                    method = "meter", time = "reading")
#' tidy(fit)
#'
#' # ====================================================================
#' # 1) Subject x METHOD variance present, no time
#' #     y_{i,m} = mu + b_m + u_i + w_{i,m} + e_{i,m}
#' #     with u_i ~ N(0, s_A^2), w_{i,m} ~ N(0, s_{AxM}^2)
#' # ====================================================================
#' set.seed(102)
#' n_subj <- 60
#' n_time <- 8
#'
#' id     <- factor(rep(seq_len(n_subj), each = 2 * n_time))
#' time   <- factor(rep(rep(seq_len(n_time), times = 2), times = n_subj))
#' method <- factor(rep(rep(c("A","B"),    each  = n_time), times = n_subj))
#'
#' sigA  <- 0.6   # subject
#' sigAM <- 0.3   # subject x method
#' sigAT <- 0.5   # subject x time
#' sigE  <- 0.4   # residual
#' # Expected estimate S_B = 0.2^2 = 0.04
#' biasB <- 0.2   # fixed method bias
#'
#' # random effects
#' u_i <- rnorm(n_subj, 0, sqrt(sigA))
#' u   <- u_i[as.integer(id)]
#'
#' sm      <- interaction(id, method, drop = TRUE)
#' w_im_lv <- rnorm(nlevels(sm), 0, sqrt(sigAM))
#' w_im    <- w_im_lv[as.integer(sm)]
#'
#' st      <- interaction(id, time, drop = TRUE)
#' g_it_lv <- rnorm(nlevels(st), 0, sqrt(sigAT))
#' g_it    <- g_it_lv[as.integer(st)]
#'
#' # residuals & response
#' e <- rnorm(length(id), 0, sqrt(sigE))
#' y <- (method == "B") * biasB + u + w_im + g_it + e
#'
#' dat_both <- data.frame(y, id, method, time)
#'
#' # Both sigma2_subject_method and sigma2_subject_time are identifiable here
#' fit_both <- ccc_rm_reml(dat_both, "y", "id", method = "method", time = "time",
#'                          vc_select = "auto", ci = TRUE, verbose = TRUE)
#' summary(fit_both)
#' estimate(fit_both)
#' tidy(fit_both)
#' ci(fit_both)
#' confint(fit_both)
#' plot(fit_both)
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fit_both)
#' }
#'
#' # ====================================================================
#' # 2) Subject x TIME variance present (sag > 0) with two methods
#' #     y_{i,m,t} = mu + b_m + u_i + g_{i,t} + e_{i,m,t}
#' #     where g_{i,t} ~ N(0, s_{AxT}^2) shared across methods at time t
#' # ====================================================================
#' set.seed(202)
#' n_subj <- 60; n_time <- 14
#' id     <- factor(rep(seq_len(n_subj), each = 2 * n_time))
#' method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))
#' time   <- factor(rep(rep(seq_len(n_time), times = 2), times = n_subj))
#'
#' sigA  <- 0.7
#' sigAT <- 0.5
#' sigE  <- 0.5
#' biasB <- 0.25
#'
#' u   <- rnorm(n_subj, 0, sqrt(sigA))[as.integer(id)]
#' gIT <- rnorm(n_subj * n_time, 0, sqrt(sigAT))
#' g   <- gIT[ (as.integer(id) - 1L) * n_time + as.integer(time) ]
#' y   <- (method == "B") * biasB + u + g + rnorm(length(id), 0, sqrt(sigE))
#' dat_sag <- data.frame(y, id, method, time)
#'
#' # sigma_AT should be retained; sigma_AM may be dropped (since w_{i,m}=0)
#' fit_sag <- ccc_rm_reml(dat_sag, "y", "id", method = "method", time = "time",
#'                         vc_select = "auto", verbose = TRUE)
#' summary(fit_sag)
#' plot(fit_sag)
#'
#' # ====================================================================
#' # 3) BOTH components present: sab > 0 and sag > 0 (2 methods x T times)
#' #     y_{i,m,t} = mu + b_m + u_i + w_{i,m} + g_{i,t} + e_{i,m,t}
#' # ====================================================================
#' set.seed(303)
#' n_subj <- 60; n_time <- 4
#' id     <- factor(rep(seq_len(n_subj), each = 2 * n_time))
#' method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))
#' time   <- factor(rep(rep(seq_len(n_time), times = 2), times = n_subj))
#'
#' sigA  <- 0.8
#' sigAM <- 0.3
#' sigAT <- 0.4
#' sigE  <- 0.5
#' biasB <- 0.2
#'
#' u   <- rnorm(n_subj, 0, sqrt(sigA))[as.integer(id)]
#' # (subject, method) random deviations: repeat per (i,m) across its times
#' wIM <- rnorm(n_subj * 2, 0, sqrt(sigAM))
#' w   <- wIM[ (as.integer(id) - 1L) * 2 + as.integer(method) ]
#' # (subject, time) random deviations: shared across methods at time t
#' gIT <- rnorm(n_subj * n_time, 0, sqrt(sigAT))
#' g   <- gIT[ (as.integer(id) - 1L) * n_time + as.integer(time) ]
#' y   <- (method == "B") * biasB + u + w + g + rnorm(length(id), 0, sqrt(sigE))
#' dat_both <- data.frame(y, id, method, time)
#'
#' fit_both <- ccc_rm_reml(dat_both, "y", "id", method = "method", time = "time",
#'                          vc_select = "auto", verbose = TRUE, ci = TRUE)
#' summary(fit_both)
#' plot(fit_both)
#'
#' # If you want to force-include both VCs (skip testing):
#' fit_both_forced <-
#'  ccc_rm_reml(dat_both, "y", "id", method = "method", time = "time",
#'               vc_select = "none", include_subj_method  = TRUE,
#'               include_subj_time  = TRUE, verbose = TRUE)
#' summary(fit_both_forced)
#' plot(fit_both_forced)
#'
#' # ====================================================================
#' # 4) D_m choices: time-averaged (default) vs typical visit
#' # ====================================================================
#' # Time-average
#' ccc_rm_reml(dat_both, "y", "id", method = "method", time = "time",
#'              vc_select = "none", include_subj_method  = TRUE,
#'              include_subj_time  = TRUE, Dmat_type = "time-avg")
#'
#' # Typical visit
#' ccc_rm_reml(dat_both, "y", "id", method = "method", time = "time",
#'              vc_select = "none", include_subj_method  = TRUE,
#'              include_subj_time  = TRUE, Dmat_type = "typical-visit")
#'
#' # ====================================================================
#' # 5) AR(1) residual correlation with fixed rho (larger example)
#' # ====================================================================
#' \donttest{
#' set.seed(10)
#' n_subj   <- 40
#' n_time   <- 10
#' methods  <- c("A", "B", "C", "D")
#' nm       <- length(methods)
#' id     <- factor(rep(seq_len(n_subj), each = n_time * nm))
#' method <- factor(rep(rep(methods, each = n_time), times = n_subj),
#'                  levels = methods)
#' time   <- factor(rep(rep(seq_len(n_time), times = nm), times = n_subj))
#'
#' beta0    <- 0
#' beta_t   <- 0.2
#' bias_met <- c(A = 0.00, B = 0.30, C = -0.15, D = 0.05)
#' sigA     <- 1.0
#' rho_true <- 0.6
#' sigE     <- 0.7
#'
#' t_num <- as.integer(time)
#' t_c   <- t_num - mean(seq_len(n_time))
#' mu    <- beta0 + beta_t * t_c + bias_met[as.character(method)]
#'
#' u_subj <- rnorm(n_subj, 0, sqrt(sigA))
#' u      <- u_subj[as.integer(id)]
#'
#' e <- numeric(length(id))
#' for (s in seq_len(n_subj)) {
#'   for (m in methods) {
#'     idx <- which(id == levels(id)[s] & method == m)
#'     e[idx] <- stats::arima.sim(list(ar = rho_true), n = n_time, sd = sigE)
#'   }
#' }
#' y <- mu + u + e
#' dat_ar4 <- data.frame(y = y, id = id, method = method, time = time)
#'
#' fit4 <- ccc_rm_reml(dat_ar4,
#'              response = "y", subject = "id", method = "method", time = "time",
#'              ar = "ar1", ar_rho = 0.6, verbose = TRUE)
#' fit4
#' summary(fit4)
#' plot(fit4)
#' }
#'
#' # ====================================================================
#' # 6) Random slope variants (subject, method, custom Z)
#' # ====================================================================
#' \donttest{
#' ## By SUBJECT
#' set.seed(2)
#' n_subj <- 60; n_time <- 4
#' id  <- factor(rep(seq_len(n_subj), each = 2 * n_time))
#' tim <- factor(rep(rep(seq_len(n_time), times = 2), times = n_subj))
#' method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))
#' subj <- as.integer(id)
#' slope_i <- rnorm(n_subj, 0, 0.15)
#' slope_vec <- slope_i[subj]
#' base <- rnorm(n_subj, 0, 1.0)[subj]
#' tnum <- as.integer(tim)
#' y <- base + 0.3*(method=="B") + slope_vec*(tnum - mean(seq_len(n_time))) +
#'      rnorm(length(id), 0, 0.5)
#' dat_s <- data.frame(y, id, method, time = tim)
#' dat_s$t_num <- as.integer(dat_s$time)
#' dat_s$t_c   <- ave(dat_s$t_num, dat_s$id, FUN = function(v) v - mean(v))
#' ccc_rm_reml(dat_s, "y", "id", method = "method", time = "time",
#'              slope = "subject", slope_var = "t_c", verbose = TRUE)
#'
#' ## By METHOD
#' set.seed(3)
#' n_subj <- 60; n_time <- 4
#' id  <- factor(rep(seq_len(n_subj), each = 2 * n_time))
#' tim <- factor(rep(rep(seq_len(n_time), times = 2), times = n_subj))
#' method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))
#' slope_m <- ifelse(method=="B", 0.25, 0.00)
#' base <- rnorm(n_subj, 0, 1.0)[as.integer(id)]
#' tnum <- as.integer(tim)
#' y <- base + 0.3*(method=="B") + slope_m*(tnum - mean(seq_len(n_time))) +
#'      rnorm(length(id), 0, 0.5)
#' dat_m <- data.frame(y, id, method, time = tim)
#' dat_m$t_num <- as.integer(dat_m$time)
#' dat_m$t_c   <- ave(dat_m$t_num, dat_m$id, FUN = function(v) v - mean(v))
#' ccc_rm_reml(dat_m, "y", "id", method = "method", time = "time",
#'              slope = "method", slope_var = "t_c", verbose = TRUE)
#'
#' ## SUBJECT + METHOD random slopes (custom Z)
#' set.seed(4)
#' n_subj <- 50; n_time <- 4
#' id  <- factor(rep(seq_len(n_subj), each = 2 * n_time))
#' tim <- factor(rep(rep(seq_len(n_time), times = 2), times = n_subj))
#' method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))
#' subj <- as.integer(id)
#' slope_subj <- rnorm(n_subj, 0, 0.12)[subj]
#' slope_B    <- ifelse(method=="B", 0.18, 0.00)
#' tnum <- as.integer(tim)
#' base <- rnorm(n_subj, 0, 1.0)[subj]
#' y <- base + 0.3*(method=="B") +
#'      (slope_subj + slope_B) * (tnum - mean(seq_len(n_time))) +
#'      rnorm(length(id), 0, 0.5)
#' dat_bothRS <- data.frame(y, id, method, time = tim)
#' dat_bothRS$t_num <- as.integer(dat_bothRS$time)
#' dat_bothRS$t_c   <- ave(dat_bothRS$t_num, dat_bothRS$id, FUN = function(v) v - mean(v))
#' MM <- model.matrix(~ 0 + method, data = dat_bothRS)
#' Z_custom <- cbind(
#'   subj_slope = dat_bothRS$t_c,
#'   MM * dat_bothRS$t_c
#' )
#' ccc_rm_reml(dat_bothRS, "y", "id", method = "method", time = "time",
#'              slope = "custom", slope_Z = Z_custom, verbose = TRUE)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @importFrom stats as.formula model.matrix setNames qnorm optimize
#'
#' @section Model overview:
#' Internally, the call is routed to `ccc_lmm_reml_pairwise()`, which fits one
#' repeated-measures mixed model per pair of methods. Each model includes:
#' \itemize{
#'   \item subject random intercepts (always)
#'   \item optional subject-by-method (`sigma^2_{A \times M}`) and
#'         subject-by-time (`sigma^2_{A \times T}`) variance components
#'   \item optional random slopes specified via `slope`/`slope_var`/`slope_Z`
#'   \item residual structure `ar = "none"` (iid) or `ar = "ar1"`
#' }
#' D-matrix options (`Dmat_type`, `Dmat`, `Dmat_weights`) control how time
#' averaging operates when translating variance components into CCC summaries.
#'
#' @name ccc_rm_reml
NULL

#' Internal input checks for repeated-measures REML wrappers.
#' @keywords internal
#' @noRd
.validate_rm_wrapper_inputs <- function(df, response, subject, method = NULL, time = NULL,
                                        slope = c("none", "subject", "method", "custom"),
                                        slope_var = NULL, slope_Z = NULL,
                                        include_subj_time = NULL,
                                        vc_select = c("auto", "none")) {
  slope <- match.arg(slope)
  vc_select <- match.arg(vc_select)

  if (!is.numeric(df[[response]]) || any(!is.finite(df[[response]]))) {
    abort_bad_arg("response",
      message = "must reference a finite numeric column in {.arg data}."
    )
  }

  for (arg in c(subject, method, time)) {
    if (is.null(arg)) next
    if (anyNA(df[[arg]])) {
      abort_bad_arg(arg,
        message = "must not contain missing values for repeated-measures REML fits."
      )
    }
  }

  if (isTRUE(include_subj_time) && is.null(time)) {
    abort_bad_arg("include_subj_time",
      message = "cannot be TRUE when {.arg time} is NULL."
    )
  }

  if (identical(slope, "subject") || identical(slope, "method")) {
    if (is.null(slope_var)) {
      abort_bad_arg("slope_var",
        message = "must be supplied when {.arg slope} is {.val {slope}}."
      )
    }
    if (!is.numeric(df[[slope_var]]) || any(!is.finite(df[[slope_var]]))) {
      abort_bad_arg("slope_var",
        message = "must reference a finite numeric column in {.arg data}."
      )
    }
  }

  if (identical(slope, "custom")) {
    if (is.null(slope_Z)) {
      abort_bad_arg("slope_Z",
        message = "must be supplied when {.arg slope} is {.val custom}."
      )
    }
    slope_Z <- as.matrix(slope_Z)
    check_matrix_dims(slope_Z, nrow = nrow(df), arg = "slope_Z")
    if (!is.numeric(slope_Z) || ncol(slope_Z) <= 0L || any(!is.finite(slope_Z))) {
      abort_bad_arg("slope_Z",
        message = "must be a finite numeric matrix with at least one column."
      )
    }
  } else {
    slope_Z <- NULL
  }

  slope_Z
}

#' @rdname ccc_rm_reml
#' @export
ccc_rm_reml <- function(data, response, subject,
                         method = NULL, time = NULL,
                         ci = FALSE, conf_level = 0.95,
                         n_threads = getOption("matrixCorr.threads", 1L),
                         ci_mode = c("auto","raw","logit"),
                         verbose = FALSE, digits = 4, use_message = TRUE,
                         interaction = FALSE,
                         max_iter = 100, tol = 1e-6,
                         Dmat = NULL,
                         Dmat_type = c("time-avg","typical-visit","weighted-avg","weighted-sq"),
                         Dmat_weights = NULL,
                         Dmat_rescale = TRUE,
                         ar = c("none", "ar1", "car1"),
                         ar_rho = NA_real_,
                         slope = c("none", "subject", "method", "custom"),
                         slope_var = NULL,
                         slope_Z = NULL,
                         drop_zero_cols = TRUE,
                         vc_select = c("auto","none"),
                         vc_alpha = 0.05,
                         vc_test_order = c("subj_time","subj_method"),
                         include_subj_method = NULL,
                         include_subj_time = NULL,
                         sb_zero_tol = 1e-10, elapsed = NULL, decay = NA_real_) {

  ar         <- match.arg(ar)
  slope      <- match.arg(slope)
  Dmat_type  <- match.arg(Dmat_type)
  vc_select    <- match.arg(vc_select)
  vc_test_order<- match.arg(vc_test_order, several.ok = TRUE)
  ci_mode <- match.arg(ci_mode)
  ci_mode_int <- switch(ci_mode, raw = 0L, logit = 1L, auto = 2L)

  check_bool(interaction, arg = "interaction")
  max_iter <- check_scalar_int_pos(max_iter, arg = "max_iter")
  check_scalar_nonneg(tol, arg = "tol", strict = TRUE)
  check_bool(ci, arg = "ci")
  check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  check_bool(verbose, arg = "verbose")
  check_bool(use_message, arg = "use_message")
  check_bool(Dmat_rescale, arg = "Dmat_rescale")
  check_bool(drop_zero_cols, arg = "drop_zero_cols")
  check_prob_scalar(vc_alpha, arg = "vc_alpha", open_ends = TRUE)

  if (identical(ar, "ar1")) {
    if (length(ar_rho) != 1L) {
      abort_bad_arg("ar_rho",
        message = "must be length 1 (or NA to estimate)."
      )
    }
    if (!is.na(ar_rho)) {
      check_scalar_numeric(ar_rho,
                           arg = "ar_rho",
                           lower = -0.999,
                           upper = 0.999,
                           closed_lower = FALSE,
                           closed_upper = FALSE)
    }
  } else {
    if (ar == "car1" && (length(ar_rho) != 1L || !is.na(ar_rho))) {
      abort_bad_arg("ar_rho", message = "applies to discrete AR(1); use decay for car1.")
    }
    ar_rho <- NA_real_
  }

  df <- as.data.frame(data)
  elapsed_values <- .mc_car1_elapsed(df, elapsed, decay, ar)
  if (ar == "car1" && (is.null(time) || slope != "none")) {
    cli::cli_abort("Continuous-time CCC requires visit identity and supports the random-intercept components with decay in place of ar_rho.")
  }

  req_cols <- c(response, subject, method, time, slope_var)
  req_cols <- req_cols[!vapply(req_cols, is.null, logical(1))]
  check_required_cols(df, req_cols, df_arg = "data")

  df[[response]] <- as.numeric(df[[response]])
  df[[subject]] <- factor(df[[subject]])
  if (!is.null(method))  df[[method]]  <- factor(df[[method]])
  if (!is.null(time)) df[[time]] <- factor(df[[time]])
  slope_Z <- .validate_rm_wrapper_inputs(
    df = df,
    response = response,
    subject = subject,
    method = method,
    time = time,
    slope = slope,
    slope_var = slope_var,
    slope_Z = slope_Z,
    include_subj_time = include_subj_time,
    vc_select = vc_select
  )
  all_time_lvls <- if (!is.null(time)) levels(df[[time]]) else character(0)

  terms_rhs <- "1"
  if (!is.null(method)) terms_rhs <- c(terms_rhs, method)
  if (!is.null(time))   terms_rhs <- c(terms_rhs, time)
  if (!is.null(method) && !is.null(time) && interaction) {
    terms_rhs <- c(terms_rhs, sprintf("%s:%s", method, time))
  }
  fml <- as.formula(paste("~", paste(terms_rhs, collapse = " + ")))

  extra_label <- switch(slope,
                        "subject" = "random slope (subject)",
                        "method"  = "random slope (by method)",
                        "custom"  = "custom random effect",
                        NULL)

  if (is.null(method) || nlevels(df[[method]]) < 2L) {
    cli::cli_abort(
      c(
        "At least two method levels are required to compute pairwise CCC.",
        "i" = "Supply {.arg method} with >= 2 levels; the overall CCC is not computed."
      )
    )
  }

  if (is.null(time)) {
    if (identical(ar, "ar1")) {
      .mc_abort_covariance(
        structure = "AR(1)",
        estimator = "ccc_rm_reml",
        reason = "no time index was supplied, so the autocorrelation is not identifiable"
      )
    }
    return(.ccc_rm_reml_no_time_fallback(
      df = df,
      response = response,
      rind = subject,
      method = method,
      ci = ci,
      conf_level = conf_level,
      out_class = "ccc_rm_reml",
      out_method = "Variance Components REML - pairwise",
      out_description = "Lin's CCC per method pair from random-effects LMM"
    ))
  }

  # Only pairwise path remains
  prev_threads <- .mc_prepare_omp_threads(
    n_threads
  )
  if (!is.null(prev_threads)) {
    on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
  }

  return(
    ccc_lmm_reml_pairwise(
      df                = df,
      fml               = fml,
      response          = response,
      rind              = subject,
      method            = method,
      time              = time,
      slope             = slope,
      slope_var         = slope_var,
      slope_Z           = slope_Z,
      drop_zero_cols    = drop_zero_cols,
      Dmat              = Dmat,
      ar                = ar,
      ar_rho            = ar_rho,
      max_iter          = max_iter,
      tol               = tol,
      conf_level        = conf_level,
      verbose           = verbose,
      digits            = digits,
      use_message       = use_message,
      extra_label       = extra_label,
      ci                = ci,
      ci_mode_int       = ci_mode_int,
      all_time_lvls     = all_time_lvls,
      Dmat_type         = Dmat_type,
      Dmat_weights      = Dmat_weights,
      Dmat_rescale      = Dmat_rescale,
      vc_select         = vc_select,
      vc_alpha          = vc_alpha,
      vc_test_order     = vc_test_order,
      include_subj_method = include_subj_method,
      include_subj_time   = include_subj_time,
      sb_zero_tol       = sb_zero_tol,
      elapsed           = elapsed_values,
      decay             = decay
    )
  )
}

#' @title num_or_na
#' @description Helper to safely coerce a value to numeric or return NA if invalid.
#' @keywords internal
num_or_na <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) != 1 || !is.finite(x)) NA_real_ else x
}

#' @title compute_ci_from_se
#' @description Compute confidence intervals from point estimate and standard error.
#' @keywords internal
compute_ci_from_se <- function(ccc, se, level) {
  if (!is.finite(ccc) || !is.finite(se)) return(c(NA_real_, NA_real_))
  z <- qnorm(1 - (1 - level)/2)
  c(max(0, min(1, ccc - z * se)), max(0, min(1, ccc + z * se)))
}

#' @keywords internal
#' @importFrom stats plogis qlogis
compute_ci_logit_from_se <- function(ccc, se, level) {
  if (!is.finite(ccc) || !is.finite(se) || ccc <= 0 || ccc >= 1) return(c(NA_real_, NA_real_))
  z <- qnorm(1 - (1 - level)/2)
  mu <- qlogis(ccc)
  se_logit <- se / (ccc * (1 - ccc))  # delta
  l <- plogis(mu - z * se_logit)
  u <- plogis(mu + z * se_logit)
  c(max(0, min(1, l)), max(0, min(1, u)))
}

#' @keywords internal
infer_ci_method <- function(ans, ci_mode_int, conf_level, tie_tol = 1e-8) {
  if (is.null(ans)) return(ans)

  # Respect explicit fields if backend already set them
  if (!is.null(ans$ci_method) || !is.null(ans$ci_mode_code)) {
    if (is.null(ans$conf_level)) ans$conf_level <- conf_level
    return(ans)
  }

  method <- ci_mode_name(ci_mode_int)   # "wald-raw" / "wald-logit" / "auto"
  code   <- ci_mode_int                 # 0 / 1 / 2

  if (ci_mode_int == 2L) {  # auto
    ccc <- num_or_na(ans$ccc)
    se  <- num_or_na(ans$se_ccc)
    lwr <- num_or_na(ans$lwr)
    upr <- num_or_na(ans$upr)

    if (is.finite(ccc) && is.finite(se)) {
      if (is.finite(lwr) && is.finite(upr)) {
        raw_ci   <- compute_ci_from_se(ccc, se, conf_level)
        logit_ci <- compute_ci_logit_from_se(ccc, se, conf_level)

        d_raw   <- sum(abs(raw_ci   - c(lwr, upr)))
        d_logit <- sum(abs(logit_ci - c(lwr, upr)))

        if (is.finite(d_raw) && is.finite(d_logit)) {
          if (abs(d_raw - d_logit) <= tie_tol) {
            # near tie: prefer logit near boundaries, else raw
            prefer_logit <- (ccc < 0.1 || ccc > 0.9)
            if (prefer_logit) { method <- "wald-logit"; code <- 1L }
            else              { method <- "wald-raw";   code <- 0L }
          } else if (d_logit < d_raw) {
            method <- "wald-logit"; code <- 1L
          } else {
            method <- "wald-raw";   code <- 0L
          }
        }
      } else {
        # R will build CI later with compute_ci_from_se -> raw
        method <- "wald-raw"; code <- 0L
      }
    }
  }

  ans$ci_method    <- method
  ans$ci_mode_code <- code
  if (is.null(ans$conf_level)) ans$conf_level <- conf_level
  ans
}

#' @title num_or_na_vec
#' @description Display variance component estimation details to the console.
#' @keywords internal
num_or_na_vec <- function(x) {
  if (is.null(x)) return(NULL)
  x <- suppressWarnings(as.numeric(x))
  if (!length(x)) return(NULL)
  x[!is.finite(x)] <- NA_real_
  x
}


#' @title .vc_message
#' @description Display variance component estimation details to the console.
#' @keywords internal
.vc_message <- function(ans, label, nm, nt, conf_level,
                        digits = 4, use_message = TRUE,
                        extra_label = NULL,
                        ar = c("none", "ar1"),
                        ar_rho = NA_real_,
                        engine_name = "ccc_rm_reml",
                        se_label = "SE(CCC)") {
  ar <- match.arg(ar)

  fmt <- function(x) {
    if (is.null(x)) return("NA")
    x <- suppressWarnings(as.numeric(x))
    if (length(x) == 0 || all(!is.finite(x))) return("NA")
    if (length(x) == 1) {
      return(formatC(x, format = "f", digits = digits))
    }
    # vector: pretty-print as a comma-separated list
    paste0("[", paste(formatC(x, format = "f", digits = digits), collapse = ", "), "]")
  }

  colw <- 38L
  v <- function(s, x) sprintf("  %-*s : %s", colw, s, fmt(x))

  out <- c(
    sprintf("---- matrixCorr::%s - variance-components (%s) ----", engine_name, label),
    sprintf("Design: methods nm = %d, times nt = %d", nm, nt)
  )
  if (!is.null(ans$car1)) {
    diagnostic <- ans$car1
    info <- sprintf("Continuous-time AR(1), decay = %s, half-life = %s",
                    fmt(diagnostic$decay), fmt(diagnostic$half_life))
    out <- c(out, paste("Residual correlation:", info),
             paste("Gaussian ML status:", diagnostic$status))
    if (identical(diagnostic$inference, "unavailable")) {
      out <- c(out, "Confidence intervals unavailable.")
    }
  } else if (identical(ar, "ar1")) {
    info <- if (is.na(ar_rho)) "AR(1) (rho estimated)" else sprintf("AR(1) with rho = %s", fmt(ar_rho))
    out <- c(out, paste("Residual correlation:", info))
  } else {
    out <- c(out, "Residual correlation: independent (iid)")
  }

  out <- c(out,
           "Estimates:",
           v("sigma_A^2 (subject)",             ans[["sigma2_subject"]]),
           v("sigma_A_M^2 (subject x method)",  ans[["sigma2_subject_method"]]),
           v("sigma_A_T^2 (subject x time)",    ans[["sigma2_subject_time"]]),
           v("sigma_E^2 (error)",               ans[["sigma2_error"]]))

  if (!is.null(ans[["sigma2_extra"]])) {
    lab <- if (is.null(extra_label)) "extra random effect" else extra_label
    out <- c(out, v(sprintf("sigma_Z^2 (%s)", lab), ans[["sigma2_extra"]]))
  }

  out <- c(out,
           v("S_B (fixed-effect dispersion)",   ans[["SB"]]),
           v(se_label,                          ans[["se_metric"]] %||% ans[["se_ccc"]]))

  has_bounds <- is.finite(num_or_na(ans$lwr)) && is.finite(num_or_na(ans$upr))
  if (has_bounds || (is.null(ans$car1) && !is.null(ans$ci_method))) {
    cm <- ans$ci_method %||% ci_mode_name(ans$ci_mode_code %||% NA_integer_)
    cl <- ans$conf_level %||% conf_level
    out <- c(out, sprintf("CI: %s (conf_level = %s)", cm, fmt(cl)))
  }
  out <- c(out,
           "--------------------------------------------------------------------------")

  msg <- paste(out, collapse = "\n")
  if (isTRUE(use_message)) {
    cli::cli_inform(msg)
  } else {
    message(msg)
  }
}

#' @title build_LDZ
#' @description Internal helper to construct L, Dm, and Z matrices for random effects.
#' @keywords internal
build_LDZ <- function(colnames_X, method_levels, time_levels, Dsub, df_sub,
                      method_name, time_name, slope, interaction, slope_var,
                      drop_zero_cols) {
  slope_mode_cpp <- switch(slope, none = "none", subject = "subject", method = "method", custom = "none")
  if (!identical(slope, "custom")) {
    build_L_Dm_Z_cpp(
      colnames_X      = colnames_X,
      rmet_name       = if (is.null(method_name)) NULL else method_name,
      rtime_name      = if (is.null(time_name)) NULL else time_name,
      method_levels   = if (is.null(method_name)) character(0) else method_levels,
      time_levels     = if (is.null(time_name)) character(0) else time_levels,
      has_interaction = interaction,
      Dmat_global     = Dsub,
      slope_mode      = slope_mode_cpp,
      slope_var       = if (!is.null(slope_var)) df_sub[[slope_var]] else NULL,
      method_codes    = if (!is.null(method_name)) as.integer(df_sub[[method_name]]) else NULL,
      drop_zero_cols  = drop_zero_cols
    )
  } else {
    build_L_Dm_cpp(
      colnames_X      = colnames_X,
      rmet_name       = if (is.null(method_name)) NULL else method_name,
      rtime_name      = if (is.null(time_name)) NULL else time_name,
      method_levels   = if (is.null(method_name)) character(0) else method_levels,
      time_levels     = if (is.null(time_name)) character(0) else time_levels,
      has_interaction = interaction,
      Dmat_global     = Dsub
    )
  }
}

#' @title run_cpp
#' @description Wrapper for calling 'C++' backend for CCC estimation.
#' @keywords internal
#' @name run_cpp
NULL

#' Internal validation for variance-component index codes.
#' @keywords internal
#' @noRd
.validate_vc_index_codes <- function(x, arg, expected_max = NULL, allow_empty = FALSE) {
  if (!is.integer(x)) {
    cli::cli_abort("{.arg {arg}} must be an integer vector before calling {.fn ccc_vc_cpp}.")
  }
  if (!length(x)) {
    if (allow_empty) return(invisible(NULL))
    cli::cli_abort("{.arg {arg}} must not be empty before calling {.fn ccc_vc_cpp}.")
  }
  if (anyNA(x)) {
    cli::cli_abort("{.arg {arg}} must not contain missing values before calling {.fn ccc_vc_cpp}.")
  }
  if (any(!is.finite(as.numeric(x))) || any(x <= 0L)) {
    cli::cli_abort("{.arg {arg}} must contain only positive finite integer codes before calling {.fn ccc_vc_cpp}.")
  }

  u <- sort.int(unique(x), method = "quick")
  if (!identical(u, seq_len(max(x)))) {
    cli::cli_abort("{.arg {arg}} must use contiguous 1..K integer codes before calling {.fn ccc_vc_cpp}.")
  }
  if (!is.null(expected_max) && max(x) != expected_max) {
    cli::cli_abort("{.arg {arg}} codes must have maximum {.val {expected_max}} before calling {.fn ccc_vc_cpp}.")
  }
}

.validate_run_cpp_inputs <- function(Xr, yr, subject, method_int, time_int, nm, nt,
                                     Lr = NULL, auxDr = NULL, Zr = NULL,
                                     include_subj_method = TRUE,
                                     include_subj_time = TRUE,
                                     time_weights = NULL) {
  if (!is.matrix(Xr) || !is.numeric(Xr)) {
    cli::cli_abort("{.arg Xr} must be a numeric matrix before calling {.fn ccc_vc_cpp}.")
  }
  if (!is.numeric(yr) || is.matrix(yr)) {
    cli::cli_abort("{.arg yr} must be a numeric vector before calling {.fn ccc_vc_cpp}.")
  }
  if (any(!is.finite(Xr))) {
    cli::cli_abort("{.arg Xr} must contain only finite numeric values before calling {.fn ccc_vc_cpp}.")
  }
  if (any(!is.finite(yr))) {
    cli::cli_abort("{.arg yr} must contain only finite numeric values before calling {.fn ccc_vc_cpp}.")
  }
  if (nrow(Xr) != length(yr)) {
    cli::cli_abort("{.arg Xr} row count must match {.arg yr} length before calling {.fn ccc_vc_cpp}.")
  }

  .validate_vc_index_codes(subject, "subject")
  .validate_vc_index_codes(method_int, "method", expected_max = nm)
  if (length(subject) != length(yr)) {
    cli::cli_abort("{.arg subject} length must match {.arg yr} before calling {.fn ccc_vc_cpp}.")
  }
  if (length(method_int) != length(yr)) {
    cli::cli_abort("{.arg method} length must match {.arg yr} before calling {.fn ccc_vc_cpp}.")
  }

  has_time <- length(time_int) > 0L
  if (has_time) {
    .validate_vc_index_codes(time_int, "time", expected_max = nt)
    if (length(time_int) != length(yr)) {
      cli::cli_abort("{.arg time} length must match {.arg yr} before calling {.fn ccc_vc_cpp}.")
    }
  } else {
    if (isTRUE(include_subj_time)) {
      cli::cli_abort("A subject-time random component requires a non-empty {.arg time} vector.")
    }
    if (!(nt %in% c(0L, 1L))) {
      cli::cli_abort("When {.arg time} is absent, {.arg nt} must be 0 or 1.")
    }
  }

  if (!is.null(Lr)) {
    if (!is.matrix(Lr) || !is.numeric(Lr)) {
      cli::cli_abort("{.arg Lr} must be a numeric matrix or {.code NULL}.")
    }
    if (any(!is.finite(Lr))) {
      cli::cli_abort("{.arg Lr} must contain only finite numeric values.")
    }
    if (nrow(Lr) != ncol(Xr)) {
      cli::cli_abort("{.arg Lr} must have {.val {ncol(Xr)}} rows.")
    }
    if (ncol(Lr) <= 0L) {
      cli::cli_abort("{.arg Lr} must have at least one column when supplied.")
    }
  } else if (nm > 0L) {
    cli::cli_abort("{.arg Lr} must be present when method contrasts are used.")
  }

  if (!is.null(auxDr)) {
    if (!is.matrix(auxDr) || !is.numeric(auxDr)) {
      cli::cli_abort("{.arg auxDr} must be a numeric matrix or {.code NULL}.")
    }
    if (any(!is.finite(auxDr))) {
      cli::cli_abort("{.arg auxDr} must contain only finite numeric values.")
    }
    if (is.null(Lr)) {
      cli::cli_abort("{.arg auxDr} cannot be supplied without {.arg Lr}.")
    }
    if (!identical(dim(auxDr), c(ncol(Lr), ncol(Lr)))) {
      cli::cli_abort("{.arg auxDr} must be a square matrix with dimension {.val {ncol(Lr)}}.")
    }
  } else if (!is.null(Lr)) {
    cli::cli_abort("{.arg auxDr} must be present when {.arg Lr} is supplied.")
  }

  if (!is.null(Zr)) {
    if (!is.matrix(Zr) || !is.numeric(Zr)) {
      cli::cli_abort("{.arg Zr} must be a numeric matrix or {.code NULL}.")
    }
    if (any(!is.finite(Zr))) {
      cli::cli_abort("{.arg Zr} must contain only finite numeric values.")
    }
    if (nrow(Zr) != nrow(Xr)) {
      cli::cli_abort("{.arg Zr} must have {.val {nrow(Xr)}} rows.")
    }
    if (ncol(Zr) == 0L) {
      Zr <- NULL
    }
  }

  if (!is.null(time_weights)) {
    if (!has_time) {
      cli::cli_abort("{.arg time_weights} requires a non-empty {.arg time} vector.")
    }
    if (!is.numeric(time_weights) || anyNA(time_weights) || any(!is.finite(time_weights)) || any(time_weights < 0)) {
      cli::cli_abort("{.arg time_weights} must contain only finite non-negative values.")
    }
    if (length(time_weights) != nt) {
      cli::cli_abort("{.arg time_weights} length must match {.arg nt}.")
    }
  }

  invisible(NULL)
}

#' @rdname run_cpp
run_cpp <- function(Xr, yr, subject, method_int, time_int, Laux, Z,
                    use_ar1, ar1_rho, max_iter, tol, conf_level, ci_mode_int,
                    include_subj_method = TRUE, include_subj_time = TRUE,
                    sb_zero_tol = 1e-10, eval_single_visit = FALSE,
                    time_weights = NULL,
                    metric_mode = 0L,
                    loglik_only = FALSE,
                    need_reml_loglik = TRUE) {

  # Guard: you cannot include a random component whose dimension is 0
  include_subj_method <- isTRUE(include_subj_method) && isTRUE(Laux$nm > 0)
  include_subj_time   <- isTRUE(include_subj_time)   && isTRUE(Laux$nt > 0)

  Lr <- if (is.null(Laux$L)) NULL else unname(as.matrix(Laux$L))
  auxDr <- if (is.null(Laux$Dm)) NULL else unname(as.matrix(Laux$Dm))
  Zr <- if (is.null(Z)) NULL else unname(as.matrix(Z))
  if (!is.null(Zr) && ncol(Zr) == 0L) {
    Zr <- NULL
  }
  time_arg <- if (length(time_int)) as.integer(time_int) else integer(0)
  time_weights_arg <- if (is.null(time_weights)) NULL else as.numeric(time_weights)

  .validate_run_cpp_inputs(
    Xr = Xr,
    yr = yr,
    subject = as.integer(subject),
    method_int = as.integer(method_int),
    time_int = time_arg,
    nm = as.integer(Laux$nm),
    nt = as.integer(Laux$nt),
    Lr = Lr,
    auxDr = auxDr,
    Zr = Zr,
    include_subj_method = include_subj_method,
    include_subj_time = include_subj_time,
    time_weights = time_weights_arg
  )

  ccc_vc_cpp(
    Xr = unname(Xr),
    yr = yr,
    subject = subject,
    method  = method_int,
    time    = time_arg,
    nm = Laux$nm, nt = Laux$nt,
    max_iter = max_iter, tol = tol,
    conf_level = conf_level,
    ci_mode = ci_mode_int,
    Lr    = Lr,
    auxDr = auxDr,
    Zr    = Zr,
    use_ar1 = use_ar1,
    ar1_rho = as.numeric(ar1_rho),
    include_subj_method = include_subj_method,
    include_subj_time   = include_subj_time,
    sb_zero_tol = as.numeric(sb_zero_tol),
    eval_single_visit = eval_single_visit,
    time_weights = time_weights_arg,
    metric_mode = as.integer(metric_mode),
    ll_only = isTRUE(loglik_only),
    need_loglik = isTRUE(need_reml_loglik)
  )
}

#' @keywords internal
ci_mode_name <- function(code) {
  switch(as.character(code),
         "0" = "wald-raw",
         "1" = "wald-logit",
         "2" = "auto",     # chosen per-estimate in C++
         "unknown")
}

#' @title estimate_rho
#' @description Estimate AR(1) correlation parameter rho by optimizing REML log-likelihood.
#' @keywords internal
estimate_rho <- function(Xr, yr, subject, method_int, time_int, Laux, Z,
                         rho_lo = -0.99, rho_hi = 0.99,
                         max_iter = 100, tol = 1e-6, conf_level = 0.95,
                         ci_mode_int,
                         include_subj_method = TRUE, include_subj_time = TRUE,
                         sb_zero_tol = 1e-10, eval_single_visit = FALSE,
                         time_weights = NULL,
                         metric_mode = 0L) {
  evaluations <- list()
  objective <- function(z) {
    r <- tanh(z)
    key <- sprintf("%.17g", z)
    if (!is.null(evaluations[[key]])) return(evaluations[[key]]$objective)
    fit <- tryCatch(run_cpp(Xr, yr, subject, method_int, time_int, Laux, Z,
                   use_ar1 = TRUE, ar1_rho = r,
                   max_iter = max_iter, tol = tol, conf_level = conf_level,
                   ci_mode_int = ci_mode_int,
                   include_subj_method = include_subj_method,
                   include_subj_time   = include_subj_time,
                   sb_zero_tol = sb_zero_tol,
                   eval_single_visit = eval_single_visit,
                   time_weights = time_weights,
                   metric_mode = metric_mode,
                   loglik_only = FALSE,
                   need_reml_loglik = TRUE), error = function(e) NULL)
    ll <- num_or_na(fit[["reml_loglik"]])
    value <- if (is.finite(ll)) -ll else 1e100
    evaluations[[key]] <<- data.frame(
      rho = r, loglik = ll, objective = value,
      estimate = num_or_na(fit[[if (metric_mode == 0L) "ccc" else "metric"]]),
      sigma2_subject = num_or_na(fit[["sigma2_subject"]]),
      sigma2_resid = num_or_na(fit[["sigma2_error"]])
    )
    value
  }
  grid <- seq(atanh(rho_lo), atanh(rho_hi), length.out = 17L)
  values <- vapply(grid, objective, 0.0)
  if (!any(values < 1e100)) cli::cli_abort("The discrete AR(1) likelihood could not be evaluated.")
  best <- which.min(values)
  local <- stats::optimize(objective, grid[pmax(1L, pmin(length(grid), best + c(-1L, 1L)))],
                    tol = 1e-5)
  rho <- tanh(if (local$objective < values[best]) local$minimum else grid[best])
  profile <- do.call(rbind, unname(evaluations))
  profile$objective <- NULL
  list(rho = rho, used_reml = TRUE,
       profile = .mc_ar1_profile_summary(profile, rho, c(rho_lo, rho_hi), conf_level))
}

#' @keywords internal
recommend_ar1_from_refit <- function(ans_iid, Xr, yr, subject, method_int, time_int, Laux, Z,
                                     max_iter = 100, tol = 1e-6, conf_level = 0.95,
                                     ci_mode_int,
                                     include_subj_method = TRUE, include_subj_time = TRUE,
                                     sb_zero_tol = 1e-10, eval_single_visit = FALSE,
                                     time_weights = NULL) {
  if (!isTRUE(ans_iid[["use_ar1"]])) return(FALSE)

  rho_fit <- tryCatch(
    estimate_rho(
      Xr, yr, subject, method_int, time_int, Laux, Z,
      max_iter = max_iter, tol = tol, conf_level = conf_level,
      ci_mode_int = ci_mode_int,
      include_subj_method = include_subj_method,
      include_subj_time   = include_subj_time,
      sb_zero_tol = sb_zero_tol,
      eval_single_visit = eval_single_visit,
      time_weights = time_weights
    ),
    error = function(e) NULL
  )
  rho_hat <- num_or_na(rho_fit$rho %||% NA_real_)
  if (!is.finite(rho_hat) || rho_hat <= 0) return(FALSE)

  sag_share <- if (isTRUE(include_subj_time)) {
    sag_hat <- num_or_na(ans_iid[["sigma2_subject_time"]])
    se_hat  <- num_or_na(ans_iid[["sigma2_error"]])
    if (is.finite(sag_hat) && is.finite(se_hat)) {
      sag_hat / max(1e-12, sag_hat + se_hat)
    } else {
      0
    }
  } else {
    0
  }
  thr <- if (sag_share > 0.25) 0.20 else 0.10
  rho_hat >= thr
}

#' @keywords internal
#' @importFrom stats pchisq
p_half_chisq1 <- function(lrt) 0.5 * pchisq(lrt, df = 1, lower.tail = FALSE)

#' @keywords internal
reml_lrt_select <- function(Xr, yr, subject, method_int, time_int, Laux, Z,
                            ar = c("none","ar1"), ar_rho = NA_real_,
                            max_iter = 100, tol = 1e-6, conf_level = 0.95,
                            ci_mode_int,
                            alpha = 0.05, test_order = c("subj_time","subj_method"),
                            sb_zero_tol = 1e-10,
                            eval_single_visit = FALSE,
                            time_weights = NULL,
                            metric_mode = 0L) {
  ar <- match.arg(ar)
  can_subj_method <- isTRUE(Laux$nm > 0)
  can_subj_time   <- isTRUE(Laux$nt > 0)

  inc_subj_method <- can_subj_method
  inc_subj_time   <- can_subj_time

  # Function to get rho for a given (inc_subj_method, inc_subj_time)
  get_rho <- function(inc_subj_method, inc_subj_time) {
    if (!identical(ar, "ar1") || !is.na(ar_rho)) return(ar_rho)
    er <- estimate_rho(Xr, yr, subject, method_int, time_int, Laux, Z,
                       max_iter = max_iter, tol = tol, conf_level = conf_level,
                       ci_mode_int = ci_mode_int,
                       include_subj_method = inc_subj_method,
                       include_subj_time   = inc_subj_time,
                       sb_zero_tol = sb_zero_tol,
                       eval_single_visit = eval_single_visit,
                       time_weights = time_weights,
                       metric_mode = metric_mode)
    er$rho
  }

  # Fit full (with rho profiled if needed)
  rho_full <- get_rho(inc_subj_method, inc_subj_time)
  fit_full <- run_cpp(Xr, yr, subject, method_int, time_int, Laux, Z,
                      use_ar1 = identical(ar, "ar1"),
                      ar1_rho = if (identical(ar, "ar1")) rho_full else 0,
                      max_iter = max_iter, tol = tol, conf_level = conf_level,
                      ci_mode_int = ci_mode_int,
                      include_subj_method = inc_subj_method,
                      include_subj_time   = inc_subj_time,
                      sb_zero_tol = sb_zero_tol,
                      eval_single_visit = eval_single_visit,
                      time_weights = time_weights,
                      metric_mode = metric_mode)

  for (what in test_order) {
    if (what == "subj_time" && inc_subj_time) {
      rho0 <- get_rho(inc_subj_method, FALSE)
      fit0_ll <- run_cpp(Xr, yr, subject, method_int, time_int, Laux, Z,
                         use_ar1 = identical(ar, "ar1"),
                         ar1_rho = if (identical(ar, "ar1")) rho0 else 0,
                         max_iter = max_iter, tol = tol, conf_level = conf_level,
                         ci_mode_int = ci_mode_int,
                         include_subj_method = inc_subj_method, include_subj_time = FALSE,
                         sb_zero_tol = sb_zero_tol,
                         eval_single_visit = eval_single_visit,
                         time_weights = time_weights,
                         metric_mode = metric_mode,
                         loglik_only = FALSE,
                         need_reml_loglik = TRUE)
      lrt <- 2 * (as.numeric(fit_full$reml_loglik) - as.numeric(fit0_ll$reml_loglik))
      p   <- p_half_chisq1(max(lrt, 0))
      if (is.finite(p) && p > alpha) {
        inc_subj_time <- FALSE
        fit_full <- run_cpp(Xr, yr, subject, method_int, time_int, Laux, Z,
                            use_ar1 = identical(ar, "ar1"),
                            ar1_rho = if (identical(ar, "ar1")) rho0 else 0,
                            max_iter = max_iter, tol = tol, conf_level = conf_level,
                            ci_mode_int = ci_mode_int,
                            include_subj_method = inc_subj_method, include_subj_time = FALSE,
                            sb_zero_tol = sb_zero_tol,
                            eval_single_visit = eval_single_visit,
                            time_weights = time_weights,
                            metric_mode = metric_mode,
                            need_reml_loglik = FALSE)
        rho_full <- rho0
      }
    }
    if (what == "subj_method" && inc_subj_method) {
      rho0 <- get_rho(FALSE, inc_subj_time)
      fit0_ll <- run_cpp(Xr, yr, subject, method_int, time_int, Laux, Z,
                         use_ar1 = identical(ar, "ar1"),
                         ar1_rho = if (identical(ar, "ar1")) rho0 else 0,
                         max_iter = max_iter, tol = tol, conf_level = conf_level,
                         ci_mode_int = ci_mode_int,
                         include_subj_method = FALSE, include_subj_time = inc_subj_time,
                         sb_zero_tol = sb_zero_tol,
                         eval_single_visit = eval_single_visit,
                         time_weights = time_weights,
                         metric_mode = metric_mode,
                         loglik_only = FALSE,
                         need_reml_loglik = TRUE)
      lrt <- 2 * (as.numeric(fit_full$reml_loglik) - as.numeric(fit0_ll$reml_loglik))
      p   <- p_half_chisq1(max(lrt, 0))
      if (is.finite(p) && p > alpha) {
        inc_subj_method <- FALSE
        fit_full <- run_cpp(Xr, yr, subject, method_int, time_int, Laux, Z,
                            use_ar1 = identical(ar, "ar1"),
                            ar1_rho = if (identical(ar, "ar1")) rho0 else 0,
                            max_iter = max_iter, tol = tol, conf_level = conf_level,
                            ci_mode_int = ci_mode_int,
                            include_subj_method = FALSE, include_subj_time = inc_subj_time,
                            sb_zero_tol = sb_zero_tol,
                            eval_single_visit = eval_single_visit,
                            time_weights = time_weights,
                            metric_mode = metric_mode,
                            need_reml_loglik = FALSE)
        rho_full <- rho0
      }
    }
  }

  list(include_subj_method = inc_subj_method,
       include_subj_time   = inc_subj_time,
       rho = rho_full,
       fit = fit_full)
}

#' @keywords internal
.ccc_rm_reml_no_time_fallback <- function(df,
                                          response,
                                          rind,
                                          method,
                                          ci,
                                          conf_level,
                                          out_class,
                                          out_method,
                                          out_description) {
  fit <- ccc_rm_ustat(
    df,
    response = response,
    subject = rind,
    method = method,
    ci = ci,
    conf_level = conf_level
  )

  method_levels <- levels(droplevels(df[[method]]))
  Lm <- length(method_levels)
  dn <- list(method_levels, method_levels)

  n_obs_mat <- matrix(NA_integer_, Lm, Lm, dimnames = dn)
  n_subjects_mat <- matrix(NA_integer_, Lm, Lm, dimnames = dn)
  method_code_all <- as.integer(df[[method]])
  idx_by_method <- lapply(seq_len(Lm), function(k) which(method_code_all == k))
  subject_all <- df[[rind]]

  for (i in seq_len(Lm - 1L)) {
    for (j in (i + 1L):Lm) {
      idx <- sort.int(c(idx_by_method[[i]], idx_by_method[[j]]), method = "quick")
      subj_pair <- droplevels(factor(subject_all[idx]))
      met_pair <- droplevels(factor(df[[method]][idx]))
      complete_mask <- stats::complete.cases(df[idx, c(response, rind, method), drop = FALSE])
      subj_pair <- subj_pair[complete_mask]
      met_pair <- met_pair[complete_mask]

      sid <- as.integer(subj_pair)
      mid <- as.integer(met_pair)
      rows_by_subj <- tabulate(sid, nbins = nlevels(subj_pair))
      combo_code <- sid + nlevels(subj_pair) * mid
      uniq_combo <- !duplicated(combo_code)
      uniq_by_subj <- tabulate(sid[uniq_combo], nbins = nlevels(subj_pair))
      complete_subj <- (rows_by_subj == 2L) & (uniq_by_subj == 2L)
      n_subjects_pair <- sum(complete_subj)
      n_obs_pair <- 2L * n_subjects_pair

      n_subjects_mat[i, j] <- n_subjects_mat[j, i] <- as.integer(n_subjects_pair)
      n_obs_mat[i, j] <- n_obs_mat[j, i] <- as.integer(n_obs_pair)
    }
  }

  diag(n_subjects_mat) <- NA_integer_
  diag(n_obs_mat) <- NA_integer_

  empty_vc <- matrix(NA_real_, Lm, Lm, dimnames = dn)
  empty_extra <- matrix(vector("list", Lm * Lm), Lm, Lm, dimnames = dn)
  ar1_na <- matrix(NA_real_, Lm, Lm, dimnames = dn)
  ar1_pairs <- matrix(NA_integer_, Lm, Lm, dimnames = dn)
  ar1_use <- matrix(FALSE, Lm, Lm, dimnames = dn)

  if (isTRUE(ci)) {
    out <- structure(
      list(
        est = as.matrix(fit$est),
        lwr.ci = as.matrix(fit$lwr.ci),
        upr.ci = as.matrix(fit$upr.ci)
      ),
      class = c("ccc_rm_reml", "matrixCorr_ccc_ci", "matrixCorr_ccc", "ccc")
    )
    attr(out, "conf.level") <- conf_level
  } else {
    out <- structure(
      as.matrix(fit),
      class = c("ccc_rm_reml", "matrixCorr_ccc", "ccc", "matrix")
    )
  }

  attr(out, "method") <- paste0(out_method, " (no-time fallback)")
  attr(out, "description") <- paste0(out_description, " [fallback via ccc_rm_ustat]")
  attr(out, "package") <- "matrixCorr"
  attr(out, "residual_model") <- "iid"
  attr(out, "sigma2_subject") <- empty_vc
  attr(out, "sigma2_subject_method") <- empty_vc
  attr(out, "sigma2_subject_time") <- empty_vc
  attr(out, "sigma2_error") <- empty_vc
  attr(out, "sigma2_extra") <- empty_extra
  attr(out, "SB") <- empty_vc
  attr(out, "se_ccc") <- empty_vc
  attr(out, "n_obs") <- n_obs_mat
  attr(out, "n_subjects") <- n_subjects_mat
  attr(out, "ar1_rho_lag1") <- ar1_na
  attr(out, "ar1_pairs") <- ar1_pairs
  attr(out, "ar1_pval") <- ar1_na
  attr(out, "use_ar1") <- ar1_use
  out
}

#' @title ccc_lmm_reml_pairwise
#' @description Internal function to handle pairwise CCC estimation for each method pair.
#' @param return_pair_fit Return the native fit and fixed-effect design information
#'   for two-method agreement targets.
#' @keywords internal
ccc_lmm_reml_pairwise <- function(df, fml, response, rind, method, time,
                                  slope, slope_var, slope_Z, drop_zero_cols,
                                  Dmat, ar, ar_rho, max_iter, tol,
                                  conf_level, verbose, digits, use_message,
                                  extra_label, ci, ci_mode_int, all_time_lvls,
                                  Dmat_type = c("time-avg","typical-visit","weighted-avg","weighted-sq"),
                                  Dmat_weights = NULL,
                                  Dmat_rescale = TRUE,
                                  vc_select = c("auto","none"),
                                  vc_alpha = 0.05,
                                  vc_test_order = c("subj_time","subj_method"),
                                  include_subj_method = NULL,
                                  include_subj_time = NULL,
                                  sb_zero_tol = 1e-10,
                                  metric_mode = 0L,
                                  estimate_key = "ccc",
                                  se_key = "se_ccc",
                                  out_class = "ccc_rm_reml",
                                  out_method = "Variance Components REML - pairwise",
                                  out_description = "Lin's CCC per method pair from random-effects LMM",
                                  summary_title = "Repeated-measures concordance matrix",
                                  vc_engine_name = "ccc_rm_reml",
                                  vc_se_label = "SE(CCC)",
                                  return_pair_fit = FALSE, elapsed = NULL, decay = NA_real_) {
  interaction_requested <- !is.null(time) &&
    grepl(":", paste(deparse(fml), collapse = ""), fixed = TRUE)

  Dmat_type <- match.arg(Dmat_type)
  eval_single_visit <- Dmat_type %in% c("typical-visit","weighted-sq")
  vc_select <- match.arg(vc_select)
  vc_test_order <- match.arg(vc_test_order, several.ok = TRUE)

  df[[method]] <- droplevels(df[[method]])
  method_levels <- levels(df[[method]])
  Lm <- length(method_levels)
  if (return_pair_fit && (Lm != 2L || is.null(time))) {
    cli::cli_abort("The joint schedule fit requires two methods and a visit column.")
  }

  if (is.null(time) && identical(out_class, "ccc_rm_reml")) {
    if (identical(ar, "ar1")) {
      .mc_abort_covariance(
        structure = "AR(1)",
        estimator = vc_engine_name,
        reason = "no time index was supplied, so the autocorrelation is not identifiable"
      )
    }
    return(.ccc_rm_reml_no_time_fallback(
      df = df,
      response = response,
      rind = rind,
      method = method,
      ci = ci,
      conf_level = conf_level,
      out_class = out_class,
      out_method = out_method,
      out_description = out_description
    ))
  }

  method_code_all <- as.integer(df[[method]])
  idx_by_method <- lapply(seq_len(Lm), function(k) which(method_code_all == k))
  Dfull_input <- if (!is.null(Dmat)) as.matrix(Dmat) else NULL

  est_mat <- matrix(1,  Lm, Lm, dimnames = list(method_levels, method_levels))
  if (isTRUE(ci)) {
    lwr_mat <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
    upr_mat <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
  }

  rho_mat <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
  car1 <- identical(ar, "car1")
  estimate_ar1 <- identical(ar, "ar1") && is.na(ar_rho)
  if (estimate_ar1) ar1_profiles <- matrix(list(NULL), Lm, Lm, dimnames = dimnames(rho_mat))
  if (car1) {
    out_method <- "Variance Components Gaussian ML (continuous-time AR(1)) - pairwise"
    car1_fits <- matrix(list(NULL), Lm, Lm, dimnames = dimnames(rho_mat))
    decay_mat <- rho_mat
  }
  n_obs_mat <- matrix(NA_integer_, Lm, Lm, dimnames = list(method_levels, method_levels))
  n_subjects_mat <- matrix(NA_integer_, Lm, Lm, dimnames = list(method_levels, method_levels))

  vc_subject        <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
  ci_methods        <- matrix(NA_character_, Lm, Lm, dimnames = dimnames(vc_subject))
  vc_subject_method <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
  vc_subject_time   <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
  vc_error          <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
  vc_extra <- matrix(vector("list", Lm * Lm), Lm, Lm,
                     dimnames = list(method_levels, method_levels))
  vc_SB             <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))
  vc_se_metric      <- matrix(NA_real_, Lm, Lm, dimnames = list(method_levels, method_levels))

  ar1_rho_lag1_mat <- matrix(NA_real_,    Lm, Lm, dimnames = list(method_levels, method_levels))
  ar1_pairs_mat    <- matrix(NA_integer_, Lm, Lm, dimnames = list(method_levels, method_levels))
  ar1_pval_mat     <- matrix(NA_real_,    Lm, Lm, dimnames = list(method_levels, method_levels))
  ar1_reco_mat     <- matrix(NA,          Lm, Lm, dimnames = list(method_levels, method_levels))

  for (i in 1:(Lm - 1L)) {
    for (j in (i + 1L):Lm) {
      m1 <- method_levels[i]; m2 <- method_levels[j]

      idx       <- sort.int(c(idx_by_method[[i]], idx_by_method[[j]]), method = "quick")
      subj_fac  <- droplevels(df[[rind]][idx])
      subj_int  <- as.integer(subj_fac)
      y_sub     <- df[[response]][idx]
      met_fac   <- droplevels(df[[method]][idx])        # exactly 2 levels
      time_fac  <- if (!is.null(time)) droplevels(df[[time]][idx]) else NULL
      df_sub    <- df[idx, , drop = FALSE]
      df_sub[[rind]] <- subj_fac
      df_sub[[method]] <- met_fac
      if (!is.null(time)) df_sub[[time]] <- time_fac
      n_obs_mat[i, j] <- n_obs_mat[j, i] <- as.integer(length(y_sub))
      n_subjects_mat[i, j] <- n_subjects_mat[j, i] <- as.integer(length(unique(subj_int)))

      has_time_levels <- !is.null(time_fac) && nlevels(time_fac) >= 2L
      pair_terms_rhs <- c("1", method)
      if (has_time_levels) pair_terms_rhs <- c(pair_terms_rhs, time)
      if (has_time_levels && isTRUE(interaction_requested)) {
        pair_terms_rhs <- c(pair_terms_rhs, sprintf("%s:%s", method, time))
      }
      pair_fml <- as.formula(paste("~", paste(pair_terms_rhs, collapse = " + ")))
      if (return_pair_fit) {
        contrasts <- setNames(list("contr.treatment"), method)
        if (has_time_levels) contrasts[[time]] <- "contr.treatment"
        Xp <- model.matrix(pair_fml, data = df_sub, contrasts.arg = contrasts)
      } else {
        Xp <- model.matrix(pair_fml, data = df_sub)
      }

      lev_time_sub <- if (has_time_levels) levels(time_fac) else character(0)

      # -------- Build/subset Dmat for this pair (only if >= 2 time levels) --------
      if (has_time_levels) {
        if (!is.null(Dmat)) {
          Dfull <- Dfull_input
          if (!is.null(all_time_lvls) &&
              nrow(Dfull) == length(all_time_lvls) && ncol(Dfull) == length(all_time_lvls)) {
            pos  <- match(lev_time_sub, all_time_lvls)
            Dsub <- Dfull[pos, pos, drop = FALSE]
          } else if (nrow(Dfull) == length(lev_time_sub) && ncol(Dfull) == length(lev_time_sub)) {
            Dsub <- Dfull
          } else {
            cli::cli_abort(
              c(
                "Dmat has incompatible dimension for present time levels in a pairwise fit.",
                "i" = "Provide a square matrix matching either all time levels in {.arg data} or the present pairwise subset."
              )
            )
          }
          if (isTRUE(Dmat_rescale))
            Dsub <- .Dmat_normalise_mass(Dsub, length(lev_time_sub))
          Dsub <- 0.5 * (Dsub + t(Dsub))
        } else {
          w_sub <- .align_weights_to_levels(Dmat_weights, lev_time_sub, all_time_lvls)
          Dsub  <- .Dmat_build_kernel(length(lev_time_sub),
                                      type    = Dmat_type,
                                      w       = w_sub,
                                      rescale = Dmat_rescale)
        }
      } else {
        Dsub <- NULL
      }

      # --- per-pair weights for the covariance summaries ---
      time_weights_kappa <- NULL
      if (has_time_levels && (identical(Dmat_type, "weighted-avg") ||
                             (identical(Dmat_type, "weighted-sq") && metric_mode == 0L &&
                              !identical(slope, "none")))) {
        w_sub <- .align_weights_to_levels(Dmat_weights, lev_time_sub, all_time_lvls)
        if (is.null(w_sub)) w_sub <- rep(1 / length(lev_time_sub), length(lev_time_sub))
        sw <- sum(w_sub, na.rm = TRUE)
        if (!is.finite(sw) || sw <= 0) {
          abort_bad_arg("Dmat_weights",
            message = "must sum to a positive finite number."
          )
        }
        time_weights_kappa <- as.numeric(w_sub / sw)
      }

      has_interaction <- isTRUE(interaction_requested) && has_time_levels

      Laux <- build_LDZ(
        colnames_X      = colnames(Xp),
        method_levels   = levels(met_fac),
        time_levels     = lev_time_sub,
        Dsub            = Dsub,
        df_sub          = df_sub,
        method_name     = method,
        time_name       = time,
        slope           = slope,
        interaction     = has_interaction,
        slope_var       = slope_var,
        drop_zero_cols  = drop_zero_cols
      )

      if (return_pair_fit) {
        # Retain the original row space for testing extrapolated contrasts.
        design_qr <- qr(Xp)
        if (design_qr$rank >= nrow(Xp)) {
          cli::cli_abort("The joint model has no residual degrees of freedom.")
        }
        columns <- sort(design_qr$pivot[seq_len(design_qr$rank)])
        row_basis <- if (length(columns) < ncol(Xp)) {
          qr.Q(qr(t(unique(Xp))))[, seq_along(columns), drop = FALSE]
        } else NULL
        target_design <- list(formula = pair_fml, contrasts = contrasts,
                              columns = columns, row_basis = row_basis)
        Xp <- Xp[, columns, drop = FALSE]
        Laux$L <- Laux$L[columns, , drop = FALSE]
      }

      method_int <- if (nlevels(met_fac) >= 2L) as.integer(met_fac) else integer(0)

      # --------- NORMALISE TIME VECTOR (avoids 0-length in C++) ---------
      time_int <- if (has_time_levels) as.integer(time_fac) else integer(0)

      # ----------------------- LENGTH CHECKS -----------------------------
      n <- length(y_sub)
      check_same_length(subj_int,  y_sub,      arg_x = "subject", arg_y = "response")
      check_same_length(method_int, y_sub,     arg_x = "method",  arg_y = "response")
      if (length(time_int)) {
        check_same_length(time_int, y_sub, arg_x = "time", arg_y = "response")
      }

      # ------------- Decide if AR(1) is actually identifiable ------------
      has_ar1_info <- {
        if (!length(time_int)) FALSE else
          any(vapply(split(time_int, subj_int),
                     function(v) length(unique(v)) >= 2L, logical(1)))
      }
      if (identical(ar, "ar1") && !isTRUE(has_ar1_info)) {
        .mc_abort_covariance(
          structure = "AR(1)",
          estimator = if (isTRUE(return_pair_fit)) "agreement_rm" else vc_engine_name,
          reason = "no subject has two or more distinct time points, so the autocorrelation is not identifiable",
          pair = sprintf("methods %s and %s", m1, m2)
        )
      }
      use_ar1_eff <- identical(ar, "ar1")

      Zp <- if (!identical(slope, "custom")) Laux$Z else {
        if (is.null(slope_Z)) NULL else as.matrix(slope_Z)[idx, , drop = FALSE]
      }

      ## Decide inclusions for this pair
      inc_pair <- if (identical(vc_select, "none")) {
        list(
          subj_method = if (!is.null(include_subj_method)) isTRUE(include_subj_method) else Laux$nm > 0,
          subj_time   = if (!is.null(include_subj_time))   isTRUE(include_subj_time)   else Laux$nt > 0
        )
      } else if (identical(vc_select, "auto")) {
        # Use the stable full-model fit path for automatic selection. The
        # likelihood-refit branch used for variance-component LRT selection has
        # shown platform-specific native instability in CI, whereas the direct
        # pairwise REML fit remains stable.
        list(
          subj_method = Laux$nm > 0,
          subj_time   = Laux$nt > 0
        )
      } else NULL

      {
        inc_subj_method_eff <- if (is.null(inc_pair)) (Laux$nm > 0) else inc_pair$subj_method
        inc_subj_time_eff   <- if (is.null(inc_pair)) (Laux$nt > 0) else inc_pair$subj_time

        rho_used <- if (use_ar1_eff && is.na(ar_rho)) {
          er <- tryCatch(
            estimate_rho(
              Xp, y_sub, subj_int, method_int, time_int, Laux, Zp,
              max_iter = max_iter, tol = tol, conf_level = conf_level,
              ci_mode_int = ci_mode_int,
              include_subj_method = inc_subj_method_eff,
              include_subj_time   = inc_subj_time_eff,
              sb_zero_tol = sb_zero_tol,
              eval_single_visit = eval_single_visit,
              time_weights = time_weights_kappa,
              metric_mode = metric_mode
            ),
            error = identity
          )
          if (inherits(er, "error") || !is.finite(er$rho)) {
            .mc_abort_covariance(
              structure = "AR(1)",
              estimator = if (isTRUE(return_pair_fit)) "agreement_rm" else vc_engine_name,
              reason = if (inherits(er, "error")) {
                conditionMessage(er)
              } else {
                "the autocorrelation estimate was not finite"
              },
              pair = sprintf("methods %s and %s", m1, m2),
              parent = if (inherits(er, "error")) er else NULL
            )
          }
          er$profile$inference <- if (!ci) "not requested" else if (er$profile$status != "ok") {
            "unavailable"
          } else "conditional on estimated rho"
          ar1_profiles[i, j] <- ar1_profiles[j, i] <- list(er$profile)
          if (er$profile$status != "ok") {
            cli::cli_warn("Discrete AR(1) profile for {m1} and {m2}: {er$profile$status}.")
          }
          er$rho
        } else ar_rho

        ans <- if (car1) {
          elapsed_pair <- elapsed[idx]
          visit_pair <- as.integer(time_fac)
          if (anyDuplicated(data.frame(subj_int, method_int, visit_pair))) {
            cli::cli_abort("Duplicate subject-method-visit rows are not supported for continuous-time agreement.")
          }
          value <- .mc_car1_joint(Xp, y_sub, subj_int, method_int, visit_pair, elapsed_pair,
                                  decay, inc_subj_method_eff, inc_subj_time_eff && has_time_levels,
                                  max_iter, tol, ci,
                                  estimator = if (isTRUE(return_pair_fit)) "agreement_rm" else vc_engine_name,
                                  pair = sprintf("methods %s and %s", m1, m2))
          if (!return_pair_fit) value <- .mc_car1_legacy_ccc(
            value, Xp, subj_int, method_int, visit_pair, elapsed_pair, Laux,
            time_weights_kappa, eval_single_visit, ci, conf_level, ci_mode_int, sb_zero_tol
          )
          value
        } else tryCatch(
          run_cpp(
            Xp, y_sub, subj_int, method_int, time_int, Laux, Zp,
            use_ar1 = use_ar1_eff,
            ar1_rho = if (use_ar1_eff) rho_used else 0,
            max_iter = max_iter, tol = tol, conf_level = conf_level,
            ci_mode_int = ci_mode_int,
            include_subj_method = inc_subj_method_eff,
            include_subj_time   = inc_subj_time_eff,
            sb_zero_tol = sb_zero_tol,
            eval_single_visit = eval_single_visit,
            time_weights = time_weights_kappa,
            metric_mode = metric_mode,
            need_reml_loglik = FALSE
          ),
          error = function(e) {
            if (isTRUE(use_ar1_eff)) {
              .mc_abort_covariance(
                structure = "AR(1)",
                estimator = if (isTRUE(return_pair_fit)) "agreement_rm" else vc_engine_name,
                reason = conditionMessage(e),
                pair = sprintf("methods %s and %s", m1, m2),
                parent = e
              )
            }
            if (return_pair_fit) {
              cli::cli_abort("Could not fit the joint repeated-measures model.", parent = e)
            }
            cli::cli_warn(
              "ccc_vc_cpp failed for pair ({.val {m1}}, {.val {m2}}): {conditionMessage(e)}"
            )
            NULL
          }
        )
        if (return_pair_fit) {
          return(list(fit = ans, design = Xp, rows = idx, target_design = target_design))
        }
        ans <- infer_ci_method(ans, ci_mode_int, conf_level)
      }

      # ---- record results (common to both branches) ----
      if (car1) {
        decay_mat[i, j] <- decay_mat[j, i] <- ans$decay
        car1_fits[i, j] <- car1_fits[j, i] <- list(ans$car1)
      }
      rho_mat[i, j] <- rho_mat[j, i] <- as.numeric(rho_used)

      val <- if (is.null(ans)) NA_real_ else num_or_na(ans[[estimate_key]])
      est_mat[i, j] <- est_mat[j, i] <- val

      if (!is.null(ans)) {
        vc_subject[i, j]        <- vc_subject[j, i]        <- num_or_na(ans[["sigma2_subject"]])
        vc_subject_method[i, j] <- vc_subject_method[j, i] <- num_or_na(ans[["sigma2_subject_method"]])
        vc_subject_time[i, j]   <- vc_subject_time[j, i]   <- num_or_na(ans[["sigma2_subject_time"]])
        vc_error[i, j]          <- vc_error[j, i]          <- num_or_na(ans[["sigma2_error"]])

        extra_vec <- ans[["sigma2_extra"]]
        vc_extra[i, j] <- list(extra_vec)
        vc_extra[j, i] <- list(extra_vec)

        ci_label <- ans[["ci_mode_label_used"]] %||% ans[["ci_method"]]
        if (length(ci_label) == 1L) {
          ci_methods[i, j] <- ci_methods[j, i] <- switch(ci_label,
            raw = "wald-raw", logit = "wald-logit", ci_label)
        }
        vc_SB[i, j]             <- vc_SB[j, i]             <- num_or_na(ans[["SB"]])
        vc_se_metric[i, j]      <- vc_se_metric[j, i]      <- num_or_na(ans[[se_key]])

        ar1_rho_lag1_mat[i, j] <- ar1_rho_lag1_mat[j, i] <- num_or_na(ans[["ar1_rho_lag1"]])
        ar1_pairs_mat[i, j]    <- ar1_pairs_mat[j, i]    <- suppressWarnings(as.integer(ans[["ar1_pairs"]]))
        ar1_pval_mat[i, j]     <- ar1_pval_mat[j, i]     <- num_or_na(ans[["ar1_pval"]])
        ar1_reco <- isTRUE(ans[["use_ar1"]])
        ar1_reco_mat[i, j]     <- ar1_reco_mat[j, i]     <- ar1_reco

        if (isTRUE(verbose)) {
          .vc_message(ans, label = sprintf("Pair: %s vs %s", m1, m2),
                      nm = Laux$nm, nt = Laux$nt,
                      conf_level = conf_level, digits = digits,
                      use_message = use_message,
                      extra_label = extra_label, ar = if (use_ar1_eff) "ar1" else "none",
                      ar_rho = if (use_ar1_eff) rho_used else NA_real_,
                      engine_name = vc_engine_name,
                      se_label = vc_se_label)
        }
      }

      if (isTRUE(ci) && (!estimate_ar1 || is.null(ar1_profiles[[i, j]]) ||
                         identical(ar1_profiles[[i, j]]$status, "ok"))) {
        lwr_cpp <- num_or_na(if (!is.null(ans)) ans[["lwr"]] else NA_real_)
        upr_cpp <- num_or_na(if (!is.null(ans)) ans[["upr"]] else NA_real_)
        if (is.na(lwr_cpp) || is.na(upr_cpp)) {
          se_cpp <- num_or_na(if (!is.null(ans)) ans[[se_key]] else NA_real_)
          ci2 <- compute_ci_from_se(num_or_na(val), se_cpp, conf_level)
          lwr_cpp <- ci2[1]; upr_cpp <- ci2[2]
        }
        lwr_mat[i, j] <- lwr_mat[j, i] <- lwr_cpp
        upr_mat[i, j] <- upr_mat[j, i] <- upr_cpp
      }
    }
  }

  if (!identical(ar, "ar1")) {
    if (any(ar1_reco_mat == TRUE, na.rm = TRUE)) {
      inform_if_verbose(
        "Positive lag-1 residual correlation detected in at least one pair. Consider `ar = \"ar1\"` to model within-subject serial correlation.",
        .verbose = verbose
      )
    }
  }

  residual_model_eff <- if (car1) {
    "car1"
  } else if (identical(ar, "ar1")) {
    "ar1"
  } else {
    "iid"
  }

  diag(est_mat) <- 1
  if (isTRUE(ci)) {
    diag(lwr_mat) <- NA_real_
    diag(upr_mat) <- NA_real_
    ci_classes <- if (identical(out_class, "ccc_rm_reml")) {
      c("ccc_rm_reml", "matrixCorr_ccc_ci", "matrixCorr_ccc", "ccc")
    } else {
      c(out_class, "icc_ci", "icc")
    }
    out <- structure(list(est = est_mat, lwr.ci = lwr_mat, upr.ci = upr_mat),
                     class = ci_classes)
    attr(out, "method")      <- out_method
    attr(out, "description") <- out_description
    attr(out, "package")     <- "matrixCorr"
    attr(out, "conf.level")  <- conf_level
    attr(out, "ci.method")   <- ci_methods
    attr(out, "residual_model") <- residual_model_eff
    if (identical(residual_model_eff, "ar1")) attr(out, "ar_rho") <- rho_mat
    if (estimate_ar1) attr(out, "ar1_profile") <- ar1_profiles
    if (car1) {
      attr(out, "decay") <- decay_mat
      attr(out, "car1") <- car1_fits
    }

    attr(out, "sigma2_subject")        <- vc_subject
    attr(out, "sigma2_subject_method") <- vc_subject_method
    attr(out, "sigma2_subject_time")   <- vc_subject_time
    attr(out, "sigma2_error")          <- vc_error
    attr(out, "sigma2_extra")          <- vc_extra
    attr(out, "SB")                    <- vc_SB
    attr(out, se_key)                  <- vc_se_metric
    attr(out, "n_obs")                 <- n_obs_mat
    attr(out, "n_subjects")            <- n_subjects_mat

    if (!identical(ar, "ar1") && !car1) {
      attr(out, "ar1_rho_lag1") <- ar1_rho_lag1_mat
      attr(out, "ar1_pairs")    <- ar1_pairs_mat
      attr(out, "ar1_pval")     <- ar1_pval_mat
      attr(out, "use_ar1")      <- ar1_reco_mat
    }

    return(out)
  } else {
    est_classes <- if (identical(out_class, "ccc_rm_reml")) {
      c("ccc_rm_reml", "matrixCorr_ccc", "ccc", "matrix")
    } else {
      c(out_class, "icc", "matrix")
    }
    out <- structure(est_mat, class = est_classes)
    attr(out, "method")      <- out_method
    attr(out, "description") <- out_description
    attr(out, "package")     <- "matrixCorr"
    attr(out, "residual_model") <- residual_model_eff
    if (identical(residual_model_eff, "ar1")) attr(out, "ar_rho") <- rho_mat
    if (estimate_ar1) attr(out, "ar1_profile") <- ar1_profiles
    if (car1) {
      attr(out, "decay") <- decay_mat
      attr(out, "car1") <- car1_fits
    }

    attr(out, "sigma2_subject")        <- vc_subject
    attr(out, "sigma2_subject_method") <- vc_subject_method
    attr(out, "sigma2_subject_time")   <- vc_subject_time
    attr(out, "sigma2_error")          <- vc_error
    attr(out, "sigma2_extra")          <- vc_extra
    attr(out, "SB")                    <- vc_SB
    attr(out, se_key)                  <- vc_se_metric
    attr(out, "n_obs")                 <- n_obs_mat
    attr(out, "n_subjects")            <- n_subjects_mat

    if (!identical(ar, "ar1") && !car1) {
      attr(out, "ar1_rho_lag1") <- ar1_rho_lag1_mat
      attr(out, "ar1_pairs")    <- ar1_pairs_mat
      attr(out, "ar1_pval")     <- ar1_pval_mat
      attr(out, "use_ar1")      <- ar1_reco_mat
    }

    return(out)
  }
}


#' @keywords internal
.Dmat_normalise_mass <- function(D, target_mass) {
  if (is.null(D)) return(NULL)
  one <- rep(1, nrow(D))
  mass <- as.numeric(t(one) %*% D %*% one)
  # leave as is; 'C++' will guard S_B
  if (!is.finite(mass) || mass <= 0) return(D)
  D * (target_mass / mass)
}

#' @keywords internal
.Dmat_build_kernel <- function(nt, type = c("time-avg","typical-visit","weighted-avg","weighted-sq"),
                               w = NULL, rescale = TRUE) {
  type <- match.arg(type)
  if (nt < 2) return(NULL)
  if (type %in% c("weighted-avg","weighted-sq")) {
    if (is.null(w)) w <- rep(1/nt, nt)
    w <- check_weights(w, n = nt, arg = "Dmat_weights")
    sw <- sum(w)
    if (sw <= 0) {
      abort_bad_arg("Dmat_weights",
        message = "must sum to a positive finite number."
      )
    }
    w <- w / sw
  }
  D <- switch(type,
              "time-avg"      = (1/nt) * matrix(1, nt, nt),
              "typical-visit" = diag(nt),
              "weighted-avg"  = nt * (w %o% w),
              "weighted-sq"   = nt * diag(w)
  )
  if (rescale) D <- .Dmat_normalise_mass(D, nt)
  # symmetrise softly for safety
  0.5 * (D + t(D))
}

#' Align (optional named) weights to a subset of time levels
#' @keywords internal
.align_weights_to_levels <- function(w, present_lvls, all_lvls) {
  if (is.null(w)) return(NULL)
  if (!is.null(names(w))) {
    idx <- match(present_lvls, all_lvls)
    if (anyNA(idx)) {
      abort_bad_arg("Dmat_weights",
        message = "Present time levels not found in {.arg all_time_lvls}."
      )
    }
    w_all <- rep(NA_real_, length(all_lvls))
    w_all[seq_along(all_lvls)] <- w[all_lvls]
    w_sub <- w_all[idx]
    if (anyNA(w_sub)) {
      abort_bad_arg("Dmat_weights",
        message = "Missing weights for some present time levels."
      )
    }
    as.numeric(w_sub)
  } else {
    if (length(w) != length(present_lvls)) {
      abort_bad_arg("Dmat_weights",
        message = "Unnamed weights must have length equal to the number of present time levels."
      )
    }
    as.numeric(w)
  }
}

#' Print method for matrixCorr CCC objects
#'
#' @param x A `matrixCorr_ccc` or `matrixCorr_ccc_ci` object.
#' @param digits Number of digits for CCC estimates.
#' @param ci_digits Number of digits for CI bounds.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives
#'   this from console width.
#' @param width Optional display width; defaults to `getOption("width")`.
#' @param show_ci One of `"yes"` or `"no"`.
#' @param ... Passed to underlying printers.
#' @export
#' @method print matrixCorr_ccc
print.matrixCorr_ccc <- function(x,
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
  is_ci_obj <- inherits(x, "matrixCorr_ccc_ci") ||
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
    header = "Repeated-measures concordance matrix",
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

#' Print method for matrixCorr CCC objects with CIs
#'
#' @inheritParams print.matrixCorr_ccc
#' @export
#' @method print matrixCorr_ccc_ci
print.matrixCorr_ccc_ci <- function(x, ...) {
  print.matrixCorr_ccc(x, ...)
}

#' S3 print for legacy class `ccc_ci`
#'
#' For compatibility with objects that still carry class `"ccc_ci"`.
#' @inheritParams print.matrixCorr_ccc
#' @export
#' @method print ccc_ci
print.ccc_ci <- function(x, ...) {
  print.matrixCorr_ccc(x, ...)
}

#' @title Summary Method for `ccc_rm_reml` Objects
#'
#' @description Produces a detailed summary of a `"ccc_rm_reml"` object, including
#' Lin's CCC estimates and associated variance component estimates per method pair.
#'
#' @param object An object of class `"ccc_rm_reml"`, as returned by [ccc_rm_reml()].
#' @param digits Integer; number of decimal places to round CCC estimates and components.
#' @param ci_digits Integer; decimal places for confidence interval bounds.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives
#'   this from console width.
#' @param width Optional display width; defaults to `getOption("width")`.
#' @param show_ci Character string indicating whether to show confidence
#'   intervals: `"yes"` shows CI information when available and `"no"`
#'   suppresses it.
#' @param ... Additional arguments (ignored).
#'
#' @return A data frame of class `"summary.ccc_rm_reml"` with columns:
#'   \code{item1}, \code{item2}, \code{estimate}, and optionally \code{lwr},
#'   \code{upr}, plus canonical repeated-measures counts \code{n_subjects} and
#'   \code{n_obs}. Method-specific columns retain the scientific variance
#'   component outputs: \code{sigma2_subject}, \code{sigma2_subject_method},
#'   \code{sigma2_subject_time}, \code{sigma2_error}, \code{sigma2_extra},
#'   \code{SB}, and \code{se_ccc}.
#'
#' @export
#' @method summary ccc_rm_reml
summary.ccc_rm_reml <- function(object,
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

  # Base CCC summary (handles CI and formatting choices)
  base_summary <- summary.ccc(object, digits = digits,
                              ci_digits = ci_digits, topn = topn,
                              max_vars = max_vars, width = width,
                              show_ci = show_ci)

  # Pull the estimate matrix to know the size/order of pairs
  est_mat <- if (is.list(object) && !is.null(object$est)) {
    as.matrix(object$est)
  } else {
    as.matrix(object)
  }

  rn <- rownames(est_mat); cn <- colnames(est_mat)
  if (is.null(rn)) rn <- as.character(seq_len(nrow(est_mat)))
  if (is.null(cn)) cn <- as.character(seq_len(ncol(est_mat)))

  n_pairs <- if (nrow(est_mat) == 1L && ncol(est_mat) == 1L) 1L else {
    nrow(est_mat) * (ncol(est_mat) - 1L) / 2L
  }

  # Helper: extract VC values in the same order as summary.ccc builds rows (numeric-only)
  extract_pairs_num <- function(val) {
    # Overall 1x1
    if (nrow(est_mat) == 1L && ncol(est_mat) == 1L) {
      if (is.null(val)) return(NA_real_)
      if (is.matrix(val)) return(suppressWarnings(as.numeric(val[1, 1])))
      return(suppressWarnings(as.numeric(val[1])))
    }
    # Pairwise
    out <- numeric(n_pairs)
    k <- 0L
    for (i in seq_len(nrow(est_mat) - 1L)) {
      for (j in (i + 1L):ncol(est_mat)) {
        k <- k + 1L
        if (is.null(val)) {
          out[k] <- NA_real_
        } else if (is.matrix(val)) {
          out[k] <- suppressWarnings(as.numeric(val[i, j]))
        } else {
          vv <- suppressWarnings(as.numeric(val))
          out[k] <- if (length(vv) == 1L) vv else NA_real_
        }
      }
    }
    out
  }

  # UPDATED: extract sigma2_extra as list of numeric vectors (one per pair / overall)
  extract_pairs_extra_list <- function(val) {
    # Overall 1x1
    if (nrow(est_mat) == 1L && ncol(est_mat) == 1L) {
      if (is.null(val)) return(list(NULL))
      if (is.matrix(val) && typeof(val) == "list") {
        return(list(val[[1, 1]]))
      }
      # could be a plain numeric vector
      return(list(suppressWarnings(as.numeric(if (is.matrix(val)) val[1, 1] else val))))
    }
    # Pairwise
    if (is.matrix(val) && typeof(val) == "list") {
      out <- vector("list", n_pairs)
      k <- 0L
      for (i in seq_len(nrow(est_mat) - 1L)) {
        for (j in (i + 1L):ncol(est_mat)) {
          k <- k + 1L
          out[[k]] <- val[[i, j]]
        }
      }
      return(out)
    } else if (is.null(val)) {
      return(vector("list", n_pairs))
    } else {
      # fallback: recycle a single numeric(vector) across pairs
      vv <- suppressWarnings(as.numeric(val))
      return(replicate(n_pairs, vv, simplify = FALSE))
    }
  }

  vc_names_num <- c("sigma2_subject",
                    "sigma2_subject_method",
                    "sigma2_subject_time",
                    "sigma2_error",
                    "SB",
                    "se_ccc")

  # Numeric VCs (same as before)
  vc_cols_num <- lapply(vc_names_num, function(nm) extract_pairs_num(attr(object, nm)))
  names(vc_cols_num) <- vc_names_num

  # sigma2_extra as list of vectors (may be NULL / varying lengths)
  extra_list <- extract_pairs_extra_list(attr(object, "sigma2_extra"))
  # Round each vector
  extra_list <- lapply(extra_list, function(v) if (is.null(v)) NULL else round(as.numeric(v), digits))

  # Determine max number of extra components across pairs/overall
  max_k <- 0L
  for (v in extra_list) if (!is.null(v)) max_k <- max(max_k, length(v))
  # Build extra columns sigma2_extra1..K (NA where not available)
  extra_cols <- list()
  if (max_k > 0L) {
    for (k in seq_len(max_k)) {
      colk <- rep(NA_real_, n_pairs)
      for (r in seq_len(n_pairs)) {
        v <- extra_list[[r]]
        if (!is.null(v) && length(v) >= k) colk[r] <- v[k]
      }
      extra_cols[[paste0("sigma2_extra", k)]] <- colk
    }
  }

  # Assemble output
  out <- base_summary
  out$n_subjects <- as.integer(extract_pairs_num(attr(object, "n_subjects")))
  out$n_obs <- as.integer(extract_pairs_num(attr(object, "n_obs")))

  # Attach numeric VC columns (rounded)
  for (nm in vc_names_num) {
    out[[nm]] <- as.numeric(round(vc_cols_num[[nm]], digits))
  }

  # Attach expanded extra columns
  if (length(extra_cols)) {
    for (nm in names(extra_cols)) {
      out[[nm]] <- as.numeric(extra_cols[[nm]])
    }
  } else {
    # keep a single column to signal absence, if you prefer:
    # out[["sigma2_extra1"]] <- NA_real_
  }

  extract_pairs_num_mat <- function(val) {
    # Overall 1x1
    if (nrow(est_mat) == 1L && ncol(est_mat) == 1L) {
      return(suppressWarnings(as.numeric(if (is.matrix(val)) val[1,1] else val)))
    }
    outv <- numeric(n_pairs); k <- 0L
    for (i in seq_len(nrow(est_mat) - 1L)) {
      for (j in (i + 1L):ncol(est_mat)) {
        k <- k + 1L
        outv[k] <- suppressWarnings(as.numeric(if (is.matrix(val)) val[i, j] else val))
      }
    }
    outv
  }
  # helper to pull logical per-pair
  extract_pairs_logi_mat <- function(val) {
    as_logi <- function(x) isTRUE(x)
    # Overall 1x1
    if (nrow(est_mat) == 1L && ncol(est_mat) == 1L) {
      v <- if (is.matrix(val)) val[1,1] else val
      return(as_logi(v))
    }
    outv <- logical(n_pairs); k <- 0L
    if (is.matrix(val)) {
      for (i in seq_len(nrow(est_mat) - 1L)) {
        for (j in (i + 1L):ncol(est_mat)) {
          k <- k + 1L
          outv[k] <- as_logi(val[i, j])
        }
      }
    } else {
      outv[] <- as_logi(val)
    }
    outv
  }

  has_attr <- function(obj, nm) !is.null(attr(obj, nm))

  ar1_cols <- list()

  if (has_attr(object, "ar_rho")) {
    ar1_rho_attr <- attr(object, "ar_rho")
    ar1_cols$ar1_rho <- extract_pairs_num_mat(ar1_rho_attr)
  }

  if (has_attr(object, "ar1_rho_lag1")) {
    ar1_rho_lag1_attr <- attr(object, "ar1_rho_lag1")
    ar1_cols$ar1_rho_lag1 <- extract_pairs_num_mat(ar1_rho_lag1_attr)
  }
  if (has_attr(object, "ar1_pairs")) {
    ar1_pairs_attr <- attr(object, "ar1_pairs")
    ar1_cols$ar1_pairs <- extract_pairs_num_mat(ar1_pairs_attr)
  }
  if (has_attr(object, "ar1_pval")) {
    ar1_pval_attr <- attr(object, "ar1_pval")
    ar1_cols$ar1_pval <- extract_pairs_num_mat(ar1_pval_attr)
  }
  if (has_attr(object, "use_ar1")) {
    ar1_reco_attr <- attr(object, "use_ar1")
    ar1_cols$use_ar1 <- extract_pairs_logi_mat(ar1_reco_attr)
  }

  # then, after you build `out`, add only what you have:
  if (!is.null(ar1_cols$ar1_rho)) {
    out[["ar1_rho"]] <- ifelse(is.finite(ar1_cols$ar1_rho),
                               round(ar1_cols$ar1_rho, digits), NA_real_)
  }
  if (!is.null(ar1_cols$ar1_rho_lag1)) {
    vals <- ifelse(is.finite(ar1_cols$ar1_rho_lag1),
                   round(ar1_cols$ar1_rho_lag1, digits), NA_real_)
    out[["ar1_rho_lag1"]] <- vals
    out[["ar1_rho_mom"]]  <- vals  # synonym kept for compatibility/tests
  }
  if (!is.null(ar1_cols$ar1_pairs)) {
    out[["ar1_pairs"]] <- ifelse(is.finite(ar1_cols$ar1_pairs),
                                 as.integer(ar1_cols$ar1_pairs), NA_integer_)
  }
  if (!is.null(ar1_cols$ar1_pval)) {
    out[["ar1_pval"]] <- ifelse(is.finite(ar1_cols$ar1_pval),
                                round(ar1_cols$ar1_pval, digits), NA_real_)
  }
  if (!is.null(ar1_cols$use_ar1)) {
    out[["use_ar1"]]        <- ar1_cols$use_ar1
    out[["ar1_recommend"]]  <- ar1_cols$use_ar1
  }

  attr(out, "conf.level") <- attr(base_summary, "conf.level")
  attr(out, "has_ci")     <- attr(base_summary, "has_ci")
  attr(out, "digits")     <- digits
  attr(out, "ci_digits")  <- ci_digits
  .mc_finalize_summary_df(
    out,
    class_name = "summary.ccc_rm_reml",
    repeated = TRUE
  )
}

#' @rdname summary.ccc_rm_reml
#' @method print summary.ccc_rm_reml
#' @param x An object of class \code{"summary.ccc_rm_reml"}.
#' @param ... Passed to \code{\link[base]{print.data.frame}}.
#' @export
print.summary.ccc_rm_reml <- function(x, digits = NULL, n = NULL,
                                      topn = NULL, max_vars = NULL,
                                      width = NULL, show_ci = NULL, ...) {
  show_ci <- .mc_resolve_show_ci(show_ci, context = "summary")
  has_ci <- isTRUE(attr(x, "has_ci")) ||
    all(c("lwr", "upr") %in% names(x))
  cl <- suppressWarnings(as.numeric(attr(x, "conf.level")))
  if (!is.finite(cl)) cl <- NA_real_

  header <- .mc_header_with_ci("Repeated-measures concordance (REML)", cl, if (has_ci) show_ci else "no")
  .mc_print_sectioned_table(
    x,
    sections = list(
      list(
        title = "Concordance estimates",
        cols = c("item1", "item2", "estimate", "lwr", "upr", "n_subjects", "n_obs", "SB", "se_ccc")
      ),
      list(
        title = "Variance components",
        cols = c("sigma2_subject", "sigma2_subject_method", "sigma2_subject_time",
                 "sigma2_error", grep("^sigma2_extra", names(x), value = TRUE))
      ),
      list(
        title = "AR(1) diagnostics",
        cols = c("ar1_rho", "ar1_rho_lag1", "ar1_rho_mom",
                 "ar1_pairs", "ar1_pval", "use_ar1", "ar1_recommend")
      )
    ),
    header = header,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
  invisible(x)
}
