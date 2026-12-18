#' Renamed functions
#'
#' `bland_altman()` is now [ba()], `bland_altman_repeated()` is [ba_rm()],
#' `biweight_mid_corr()` is [bicor()], `distance_corr()` is [dcor()],
#' `partial_correlation()` is [pcorr()], `ccc_lmm_reml()` is [ccc_rm_reml()],
#' and `ccc_pairwise_u_stat()` is [ccc_rm_ustat()]. The old names will be
#' removed on 31 December 2027.
#'
#' @name deprecated-matrixCorr
#' @keywords internal
NULL

# Everything deprecated is listed here. To remove it, delete this file, then the
# code that calls `.mc_take_deprecated_args()` or `.mc_warn_deprecated_arg()`.
# `test_deprecated_api.R` fails from the removal date while any of it remains.
.mc_deprecated <- list(
  removal_date = as.Date("2027-12-31"),
  functions = c(
    bland_altman = "ba",
    bland_altman_repeated = "ba_rm",
    biweight_mid_corr = "bicor",
    distance_corr = "dcor",
    partial_correlation = "pcorr",
    ccc_lmm_reml = "ccc_rm_reml",
    ccc_pairwise_u_stat = "ccc_rm_ustat"
  ),
  arguments = c(
    check_na = "Use {.arg na_method} instead.",
    na_method = "Use {.val error} or {.val pairwise} instead of a logical value.",
    show_values = "Use {.arg show_value} instead.",
    vc_alpha = "It has no effect because no test selects the variance components.",
    vc_test_order = "It has no effect because no test selects the variance components."
  )
)

.mc_deprecate <- function(old, details = NULL) {
  new <- .mc_deprecated$functions[[old]]
  msg <- paste0(
    "`", old, "()` is deprecated; use `", new, "()` instead. It will be removed on ",
    format(.mc_deprecated$removal_date), ".",
    if (!is.null(details)) paste0(" ", details) else ""
  )
  .Deprecated(new = new, package = "matrixCorr", msg = msg)
  invisible(NULL)
}

.mc_warn_deprecated_arg <- function(arg, usage = "{.arg {arg}}") {
  cli::cli_warn(
    c(
      paste(usage, "is deprecated and will be removed on {format(.mc_deprecated$removal_date)}."),
      "i" = .mc_deprecated$arguments[[arg]]
    ),
    class = c("matrixCorr_warning", "matrixCorr_deprecated_warning")
  )
}

# Takes deprecated arguments from the dots. Any other argument is an error.
.mc_take_deprecated_args <- function(dots, allowed, warn = TRUE) {
  .mc_extract_legacy_aliases(dots, allowed = allowed)
  if (isTRUE(warn)) for (arg in names(dots)) .mc_warn_deprecated_arg(arg)
  dots
}

#' @rdname deprecated-matrixCorr
#' @usage NULL
#' @export
bland_altman <- function(group1,
                         group2,
                         two = 1.96,
                         mode = 1L,
                         conf_level = 0.95,
                         n_threads = getOption("matrixCorr.threads", 1L),
                         verbose = FALSE) {
  .mc_deprecate(
    "bland_altman",
    details = "Argument `two` was renamed to `loa_multiplier`."
  )

  ba(
    group1 = group1,
    group2 = group2,
    loa_multiplier = two,
    mode = mode,
    conf_level = conf_level,
    n_threads = n_threads,
    verbose = verbose
  )
}

#' @rdname deprecated-matrixCorr
#' @usage NULL
#' @export
bland_altman_repeated <- function(data = NULL, response, subject, method, time,
                                  two = 1.96, conf_level = 0.95,
                                  n_threads = getOption("matrixCorr.threads", 1L),
                                  include_slope = FALSE,
                                  use_ar1 = FALSE, ar1_rho = NA_real_,
                                  max_iter = 200L, tol = 1e-6,
                                  verbose = FALSE) {
  .mc_deprecate(
    "bland_altman_repeated",
    details = "Argument `two` was renamed to `loa_multiplier`."
  )

  ba_rm(
    data = data,
    response = response,
    subject = subject,
    method = method,
    time = time,
    loa_multiplier = two,
    conf_level = conf_level,
    n_threads = n_threads,
    include_slope = include_slope,
    use_ar1 = use_ar1,
    ar1_rho = ar1_rho,
    max_iter = max_iter,
    tol = tol,
    verbose = verbose
  )
}

#' @rdname deprecated-matrixCorr
#' @usage NULL
#' @export
biweight_mid_corr <- function(
    data,
    c_const = 9,
    max_p_outliers = 1,
    pearson_fallback = c("hybrid", "none", "all"),
    na_method = c("error", "pairwise", "complete"),
    mad_consistent = FALSE,
    w = NULL,
    sparse_threshold = NULL,
    n_threads = getOption("matrixCorr.threads", 1L),
    output = c("matrix", "sparse", "edge_list"),
    threshold = 0,
    diag = TRUE
) {
  .mc_deprecate("biweight_mid_corr")

  bicor(
    data = data,
    c_const = c_const,
    max_p_outliers = max_p_outliers,
    pearson_fallback = pearson_fallback,
    na_method = na_method,
    mad_consistent = mad_consistent,
    w = w,
    sparse_threshold = sparse_threshold,
    n_threads = n_threads,
    output = output,
    threshold = threshold,
    diag = diag
  )
}

#' @rdname deprecated-matrixCorr
#' @usage NULL
#' @export
distance_corr <- function(data, na_method = c("error", "pairwise", "complete"), ...) {
  .mc_deprecate("distance_corr")
  if (missing(na_method)) {
    return(dcor(data = data, ...))
  }
  dcor(data = data, na_method = na_method, ...)
}

#' @rdname deprecated-matrixCorr
#' @usage NULL
#' @export
partial_correlation <- function(data,
                                method = c("oas", "ridge", "sample"),
                                lambda = 1e-3,
                                return_cov_precision = FALSE,
                                ci = FALSE,
                                conf_level = 0.95,
                                output = c("matrix", "sparse", "edge_list"),
                                threshold = 0,
                                diag = TRUE) {
  .mc_deprecate(
    "partial_correlation",
    details = "This wrapper preserves the pre-1.0 default `method = \"oas\"`."
  )

  pcorr(
    data = data,
    method = match.arg(method),
    lambda = lambda,
    return_cov_precision = return_cov_precision,
    ci = ci,
    conf_level = conf_level,
    output = output,
    threshold = threshold,
    diag = diag
  )
}

#' @rdname deprecated-matrixCorr
#' @usage NULL
#' @export
ccc_lmm_reml <- function(data, response, rind,
                         method = NULL, time = NULL, interaction = FALSE,
                         max_iter = 100, tol = 1e-6,
                         Dmat = NULL,
                         Dmat_type = c("time-avg", "typical-visit", "weighted-avg", "weighted-sq"),
                         Dmat_weights = NULL,
                         Dmat_rescale = TRUE,
                         ci = FALSE, conf_level = 0.95,
                         ci_mode = c("auto", "raw", "logit"),
                         verbose = FALSE, digits = 4, use_message = TRUE,
                         ar = c("none", "ar1"),
                         ar_rho = NA_real_,
                         slope = c("none", "subject", "method", "custom"),
                         slope_var = NULL,
                         slope_Z = NULL,
                         drop_zero_cols = TRUE,
                         vc_select = c("auto", "none"),
                         include_subj_method = NULL,
                         include_subj_time = NULL,
                         sb_zero_tol = 1e-10, ...) {
  .mc_deprecate("ccc_lmm_reml")
  ci_mode <- match.arg(ci_mode)

  ccc_rm_reml(
    data = data,
    response = response,
    subject = rind,
    method = method,
    time = time,
    interaction = interaction,
    max_iter = max_iter,
    tol = tol,
    Dmat = Dmat,
    Dmat_type = Dmat_type,
    Dmat_weights = Dmat_weights,
    Dmat_rescale = Dmat_rescale,
    ci = ci,
    conf_level = conf_level,
    ci_mode = ci_mode,
    verbose = verbose,
    digits = digits,
    use_message = use_message,
    ar = match.arg(ar),
    ar_rho = ar_rho,
    slope = slope,
    slope_var = slope_var,
    slope_Z = slope_Z,
    drop_zero_cols = drop_zero_cols,
    vc_select = vc_select,
    include_subj_method = include_subj_method,
    include_subj_time = include_subj_time,
    sb_zero_tol = sb_zero_tol,
    ...
  )
}

#' @rdname deprecated-matrixCorr
#' @usage NULL
#' @export
ccc_pairwise_u_stat <- function(data,
                                response,
                                method,
                                subject,
                                time = NULL,
                                Dmat = NULL,
                                delta = 1,
                                ci = FALSE,
                                conf_level = 0.95,
                                n_threads = getOption("matrixCorr.threads", 1L),
                                verbose = FALSE) {
  .mc_deprecate("ccc_pairwise_u_stat")

  ccc_rm_ustat(
    data = data,
    response = response,
    method = method,
    subject = subject,
    time = time,
    Dmat = Dmat,
    delta = delta,
    ci = ci,
    conf_level = conf_level,
    n_threads = n_threads,
    verbose = verbose
  )
}

