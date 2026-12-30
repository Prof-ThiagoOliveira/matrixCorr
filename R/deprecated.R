#' Renamed functions
#'
#' `bland_altman()` is now [ba()], `bland_altman_repeated()` is [ba_rm()],
#' `biweight_mid_corr()` is [bicor()], `distance_corr()` is [dcor()],
#' `partial_correlation()` is [pcorr()], `ccc_lmm_reml()` is [ccc_rm_reml()],
#' and `ccc_pairwise_u_stat()` is [ccc_rm_ustat()]. The old names will be
#' removed on 31 December 2027. `view_rmcorr_shiny()` is part of
#' [view_corr_shiny()] and will be removed on the same date.
#'
#' Arguments now share one name across the package. `ci_mode` in
#' [ccc_rm_reml()] and [icc_rm_reml()], `se_method` in [gwet_ac()],
#' [krippendorff_alpha()] and [multirater_kappa()], and `inference` in [cia()]
#' and [cia_rm()] are now `ci_method`. `B` in [cia()], [cia_rm()] and [dcor()]
#' and `bootstrap_reps` in [xi_corr()] are now `n_boot`, and `B` in [hsic()]
#' is `n_perm`. `return_p_value` in [pcorr()] is `p_value`,
#' `include_subject_method` in [ccc_glmm()] is `include_subj_method`, and
#' `ar1_rho` in [ba_rm()] is `ar_rho`. `use_ar1` in [ba_rm()] is replaced by
#' `ar = "ar1"`, `sparse_threshold` in [bicor()] by `threshold` with
#' `output = "sparse"`, and `inference` in [robust_dcor()] by
#' `p_value = TRUE`. The old argument names give a warning and will be removed
#' on 31 December 2027.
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
    ccc_pairwise_u_stat = "ccc_rm_ustat",
    view_rmcorr_shiny = "view_corr_shiny"
  ),
  arguments = c(
    check_na = "Use {.arg na_method} instead.",
    na_method = "Use {.val error} or {.val pairwise} instead of a logical value.",
    show_values = "Use {.arg show_value} instead.",
    vc_alpha = "It has no effect because no test selects the variance components.",
    vc_test_order = "It has no effect because no test selects the variance components.",
    use_ar1 = "Use {.code ar = \"ar1\"} instead.",
    sparse_threshold = "Use {.arg threshold} with {.code output = \"sparse\"} instead.",
    inference = "Use {.code p_value = TRUE} for permutation p-values."
  ),
  # Arguments renamed to the names shared across the package, by function.
  renamed = list(
    ccc_rm_reml = c(ci_mode = "ci_method"),
    icc_rm_reml = c(ci_mode = "ci_method"),
    gwet_ac = c(se_method = "ci_method"),
    krippendorff_alpha = c(se_method = "ci_method"),
    multirater_kappa = c(se_method = "ci_method"),
    cia = c(inference = "ci_method", B = "n_boot"),
    cia_rm = c(inference = "ci_method", B = "n_boot"),
    dcor = c(B = "n_boot"),
    hsic = c(B = "n_perm"),
    xi_corr = c(bootstrap_reps = "n_boot"),
    pcorr = c(return_p_value = "p_value"),
    ccc_glmm = c(include_subject_method = "include_subj_method"),
    ba_rm = c(ar1_rho = "ar_rho")
  ),
  # Deprecated arguments without a renamed counterpart, by function.
  dropped = list(
    ba_rm = "use_ar1",
    bicor = "sparse_threshold",
    robust_dcor = "inference"
  )
)

# Deprecated argument names that `fun` still accepts through its dots.
.mc_deprecated_arg_names <- function(fun) {
  c(names(.mc_deprecated$renamed[[fun]]), .mc_deprecated$dropped[[fun]])
}

.mc_deprecate <- function(old, details = NULL) {
  new <- .mc_deprecated$functions[[old]]
  cli::cli_warn(
    c(
      "{.fn {old}} is deprecated; use {.fn {new}} instead. It will be removed on {format(.mc_deprecated$removal_date)}.",
      "i" = if (!is.null(details)) .mc_literal(details)
    ),
    class = c("matrixCorr_warning", "deprecatedWarning")
  )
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

# Takes the renamed arguments of `fun` from the dots, warns, and returns their
# values under the new names with the remaining dots. `given` names the new
# arguments the caller supplied; giving both names of one argument is an
# error.
.mc_take_renamed_args <- function(fun, dots, given = character()) {
  map <- .mc_deprecated$renamed[[fun]]
  values <- list()
  for (old in intersect(names(dots), names(map))) {
    new <- map[[old]]
    if (new %in% given) {
      abort_bad_arg(old, message = "is deprecated and {.arg {new}} is also given. Give only {.arg {new}}.")
    }
    cli::cli_warn(
      c(
        "{.arg {old}} is deprecated and will be removed on {format(.mc_deprecated$removal_date)}.",
        "i" = "Use {.arg {new}} instead."
      ),
      class = c("matrixCorr_warning", "matrixCorr_deprecated_warning")
    )
    values[new] <- list(dots[[old]])
    dots[[old]] <- NULL
  }
  list(values = values, dots = dots)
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
    ar = if (isTRUE(use_ar1)) "ar1" else "none",
    ar_rho = ar1_rho,
    max_iter = max_iter,
    tol = tol,
    verbose = verbose,
    # The old name keeps its old direction, second method minus first.
    mode = 2L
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

  args <- list(
    data = data,
    c_const = c_const,
    max_p_outliers = max_p_outliers,
    pearson_fallback = pearson_fallback,
    na_method = na_method,
    mad_consistent = mad_consistent,
    w = w,
    n_threads = n_threads,
    output = output,
    threshold = threshold,
    diag = diag
  )
  # The wrapper itself is deprecated, so its use of sparse_threshold warns once.
  if (!is.null(sparse_threshold)) args$sparse_threshold <- sparse_threshold
  suppressWarnings(do.call(bicor, args), classes = "matrixCorr_deprecated_warning")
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
    method = .mc_match_arg(method),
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
                         sb_zero_tol = 0, ...) {
  .mc_deprecate("ccc_lmm_reml")
  if ("subject" %in% names(list(...))) {
    abort_bad_arg("subject", message = "is named {.arg rind} in {.fn ccc_lmm_reml}.")
  }
  ci_mode <- .mc_match_arg(ci_mode)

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
    ci_method = ci_mode,
    verbose = verbose,
    digits = digits,
    use_message = use_message,
    ar = .mc_match_arg(ar),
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

