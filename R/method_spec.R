# Statistical specifications and the estimator registry.
#
# A specification records an analysis. It does not fit it, and it does not
# carry a dataset. `fit_methods()` resolves specifications against data.

#' Estimators the workflow can dispatch in this version.
#'
#' The registry is intentionally smaller than the package. An estimator is
#' listed only when the workflow tests its input adapter and its extraction.
#'
#' @return A named list of registry entries.
#' @noRd
.mc_workflow_registry <- local({
  registry <- NULL
  function() {
    if (is.null(registry)) registry <<- list(
      pearson = .mc_registry_entry(
        id = "pearson",
        fun = "pearson_corr",
        domain = "association",
        role = "matrix",
        estimand = "pooled_association",
        independent_ci = "argument",
        cross = TRUE
      ),
      spearman = .mc_registry_entry(
        id = "spearman",
        fun = "spearman_rho",
        domain = "association",
        role = "matrix",
        estimand = "pooled_association",
        independent_ci = "argument"
      ),
      kendall = .mc_registry_entry(
        id = "kendall",
        fun = "kendall_tau",
        domain = "association",
        role = "matrix",
        estimand = "pooled_association",
        independent_ci = "argument"
      ),
      bicor = .mc_registry_entry("bicor", "bicor", "association", "matrix",
                                  "robust_association", independent_ci = "argument"),
      pbcor = .mc_registry_entry("pbcor", "pbcor", "association", "matrix",
                                  "robust_association", independent_ci = "argument"),
      wincor = .mc_registry_entry("wincor", "wincor", "association", "matrix",
                                   "robust_association", independent_ci = "argument"),
      skipped = .mc_registry_entry("skipped", "skipped_corr", "association", "matrix",
                                    "robust_association", independent_ci = "argument"),
      dcor = .mc_registry_entry("dcor", "dcor", "association", "matrix",
                                 "nonlinear_dependence", independent_ci = "argument"),
      bcdcor = .mc_registry_entry("bcdcor", "bcdcor", "association", "matrix",
                                   "nonlinear_dependence", independent_ci = "argument"),
      robust_dcor = .mc_registry_entry("robust_dcor", "robust_dcor", "association", "matrix",
                                        "nonlinear_dependence", independent_ci = "argument"),
      lancaster = .mc_registry_entry("lancaster", "lancaster_corr", "association", "matrix",
                                      "nonlinear_dependence", independent_ci = "argument"),
      hsic = .mc_registry_entry("hsic", "hsic", "association", "matrix",
                                 "kernel_dependence", independent_ci = "argument"),
      xi = .mc_registry_entry("xi", "xi_corr", "association", "matrix",
                               "directional_dependence", independent_ci = "argument"),
      pcorr = .mc_registry_entry("pcorr", "pcorr", "association", "matrix",
                                  "conditional_association", independent_ci = "argument"),
      shrinkage = .mc_registry_entry("shrinkage", "shrinkage_corr", "association", "matrix",
                                      "regularised_association", independent_ci = "no"),
      robust_ccc = .mc_registry_entry("robust_ccc", "robust_ccc", "concordance", "matrix",
                                       "concordance", independent_ci = "argument"),
      ccc = .mc_registry_entry(
        id = "ccc",
        fun = "ccc",
        domain = "concordance",
        role = "matrix",
        estimand = "concordance",
        independent_ci = "argument"
      ),
      cohen_kappa = .mc_registry_entry(
        "cohen_kappa", "cohen_kappa", "agreement", "categorical", "categorical_agreement",
        independent_ci = "argument"
      ),
      weighted_kappa = .mc_registry_entry(
        "weighted_kappa", "weighted_kappa", "agreement", "categorical", "categorical_agreement",
        independent_ci = "argument"
      ),
      multirater_kappa = .mc_registry_entry(
        "multirater_kappa", "multirater_kappa", "agreement", "categorical", "categorical_agreement",
        independent_ci = "argument"
      ),
      gwet_ac = .mc_registry_entry(
        "gwet_ac", "gwet_ac", "agreement", "categorical", "categorical_agreement",
        independent_ci = "argument"
      ),
      krippendorff_alpha = .mc_registry_entry(
        "krippendorff_alpha", "krippendorff_alpha", "reliability", "categorical", "categorical_reliability",
        independent_ci = "argument"
      ),
      tetrachoric = .mc_registry_entry(
        "tetrachoric", "tetrachoric", "association", "categorical", "latent_association",
        independent_ci = "argument"
      ),
      polychoric = .mc_registry_entry(
        "polychoric", "polychoric", "association", "categorical", "latent_association",
        independent_ci = "argument"
      ),
      biserial = .mc_registry_entry(
        "biserial", "biserial", "association", "mixed", "latent_association",
        independent_ci = "argument"
      ),
      polyserial = .mc_registry_entry(
        "polyserial", "polyserial", "association", "mixed", "latent_association",
        independent_ci = "argument"
      ),
      ba = .mc_registry_entry(
        id = "ba",
        fun = "ba",
        domain = "agreement",
        role = "paired",
        estimand = "agreement",
        independent_ci = "always",
        dimensionless = FALSE
      ),
      rmcorr = .mc_registry_entry(
        id = "rmcorr",
        fun = "rmcorr",
        domain = "association",
        role = "repeated_wide",
        estimand = "within_subject_association",
        required = "subject",
        consumes = c(subject = "subject"),
        independent_ci = "no"
      ),
      icc = .mc_registry_entry(
        id = "icc",
        fun = "icc",
        domain = "reliability",
        role = "ratings",
        estimand = "reliability",
        independent_ci = "no"
      ),
      ccc_rm_reml = .mc_registry_entry(
        "ccc_rm_reml", "ccc_rm_reml", "concordance", "repeated_long", "repeated_concordance",
        required = c("response", "subject", "method"), consumes = .mc_long_roles()
      ),
      ccc_rm_ustat = .mc_registry_entry(
        "ccc_rm_ustat", "ccc_rm_ustat", "concordance", "repeated_long", "repeated_concordance",
        required = c("response", "subject", "method"), consumes = .mc_long_roles()
      ),
      icc_rm_reml = .mc_registry_entry(
        "icc_rm_reml", "icc_rm_reml", "reliability", "repeated_long", "repeated_reliability",
        required = c("response", "subject", "method"), consumes = .mc_long_roles()
      ),
      ccc_glmm = .mc_registry_entry(
        "ccc_glmm", "ccc_glmm", "concordance", "repeated_long", "repeated_concordance",
        required = c("response", "subject", "method"),
        consumes = c(response = "response", subject = "subject", method = "method",
                     replicate = "replicate")
      ),
      cia = .mc_registry_entry(
        "cia", "cia", "agreement", "repeated_long", "replicated_agreement",
        required = c("response", "subject", "method", "replicate"),
        consumes = c(response = "response", subject = "subject", method = "method",
                     replicate = "replicate")
      ),
      cia_rm = .mc_registry_entry(
        "cia_rm", "cia_rm", "agreement", "repeated_long", "repeated_individual_agreement",
        required = names(.mc_long_roles()), consumes = .mc_long_roles()
      ),
      agreement_rm_avg = .mc_registry_entry(
        "agreement_rm_avg", "agreement_rm_avg", "agreement", "repeated_long", "repeated_agreement",
        required = names(.mc_long_roles()), consumes = .mc_long_roles(), dimensionless = FALSE
      ),
      agreement_rm_visit = .mc_registry_entry(
        "agreement_rm_visit", "agreement_rm_visit", "agreement", "repeated_long", "repeated_agreement",
        required = names(.mc_long_roles()), consumes = .mc_long_roles(), dimensionless = FALSE
      ),
      ba_rm = .mc_registry_entry(
        id = "ba_rm",
        fun = "ba_rm",
        domain = "agreement",
        role = "repeated_long",
        estimand = "repeated_agreement",
        required = c("response", "subject", "method", "time"),
        consumes = .mc_long_roles(),
        independent_ci = "no",
        dimensionless = FALSE
      )
    )
    registry
  }
})

.mc_long_roles <- function() {
  roles <- c("response", "subject", "method", "time")
  stats::setNames(roles, roles)
}

#' @noRd
.mc_registry_entry <- function(id,
                               fun,
                               domain,
                               role,
                               estimand,
                               required = character(),
                               consumes = character(),
                               independent_ci = c("no", "argument", "always"),
                               dimensionless = TRUE,
                               cross = FALSE) {
  independent_ci <- .mc_match_arg(independent_ci)
  # cross marks a matrix estimator whose `y` names a second set of columns.
  list(
    id = id,
    fun = fun,
    domain = domain,
    role = role,
    estimand = estimand,
    required = required,
    consumes = consumes,
    independent_ci = independent_ci,
    dimensionless = dimensionless,
    cross = cross
  )
}

#' Aliases resolved before a specification is stored.
#' @noRd
.mc_estimator_aliases <- function() {
  c(pearson_corr = "pearson", spearman_rho = "spearman", kendall_tau = "kendall",
    bland_altman = "ba", bland_altman_repeated = "ba_rm", distance_corr = "dcor",
    lancaster_corr = "lancaster", xi_corr = "xi", shrinkage_corr = "shrinkage",
    partial_correlation = "pcorr", schafer_corr = "shrinkage",
    biweight_mid_corr = "bicor", ccc_lmm_reml = "ccc_rm_reml",
    ccc_pairwise_u_stat = "ccc_rm_ustat", skipped_corr = "skipped",
    rmcorr_weighted = "rmcorr")
}

#' Arguments implied by a native name that fixes an option of its estimator.
#' @noRd
.mc_alias_arguments <- function(estimator) {
  if (identical(estimator, "rmcorr_weighted")) list(estimator = "weighted") else list()
}

#' Roles a design list may name.
#'
#' A role is included only when a supported estimator consumes it. `rater` is
#' not a role in this version.
#' @noRd
.mc_design_roles <- function() {
  c("subject", "time", "method", "response", "replicate", "key")
}

#' Column names reserved by the rectangular result.
#' @noRd
.mc_tidy_reserved <- function() {
  c(
    "name", "dataset", "domain", "method", "estimand_scope", "statistic",
    "grouping", "item1", "item2", "estimate", "lwr", "upr", "n_complete",
    "n_subjects", "n_input", "n_obs", "n_raters", "conf.level", "conf_level", "ci_method",
    "model", "type", "unit", "scope", "selected", "test_statistic",
    "task_id", "status", "n_prepared", "prepared_layout", "na_method", "sample_scope",
    "scale", "measurement_unit", "directional", "panel", "scenario", ".axis", ".facet", ".series"
  )
}

#' Constructor formals that must not hide a native argument.
#' @noRd
.mc_spec_reserved <- function() {
  c("estimator", "name", "dataset", "vars", "design", "group_by")
}

#' @noRd
# cli shortens long vectors; the lists of supported names are shown in full.
mc_full_list <- function(x) cli::cli_vec(x, list("vec-trunc" = Inf))

#' @noRd
.mc_match_estimator <- function(estimator) {
  if (!is.character(estimator) || length(estimator) != 1L ||
        !nzchar(estimator) || is.na(estimator)) {
    abort_bad_arg(
      "estimator",
      message = "must be a single estimator name, such as {.val pearson}."
    )
  }
  aliases <- .mc_estimator_aliases()
  if (estimator %in% names(aliases)) {
    estimator <- unname(aliases[[estimator]])
  }
  registry <- .mc_workflow_registry()
  if (!estimator %in% names(registry)) {
    abort_bad_arg(
      "estimator",
      message = paste0(
        "{.val {estimator}} is not a supported workflow estimator. Supported ",
        "estimators: {.val {mc_full_list(names(registry))}}."
      ),
      .hint = paste(
        "Aliases:",
        paste(paste0(names(aliases), " -> ", aliases), collapse = ", "),
        "."
      )
    )
  }
  estimator
}

#' @noRd
.mc_estimator_arguments <- local({
  signatures <- NULL
  function() {
    if (is.null(signatures)) {
      by_estimator <- lapply(.mc_workflow_registry(), function(entry) {
        blocked <- if (entry$role == "categorical" || entry$id == "xi") c("...", "y") else "..."
        setdiff(names(formals(get(entry$fun, mode = "function"))), blocked)
      })
      signatures <<- list(
        by_estimator = by_estimator,
        all = unique(unlist(by_estimator, use.names = FALSE))
      )
    }
    signatures
  }
})

.mc_estimator_formals <- function(entry) .mc_estimator_arguments()$by_estimator[[entry$id]]

#' Reject arguments the native function does not declare.
#'
#' Dots in the native signature are not a back door. Only documented formals
#' are forwarded.
#' @noRd
.mc_validate_estimator_args <- function(entry, args, arg = "...") {
  if (!length(args)) {
    return(invisible(args))
  }
  if (is.null(names(args)) || any(!nzchar(names(args)))) {
    abort_bad_arg(arg, message = "estimator arguments must be named.")
  }
  allowed <- c(.mc_estimator_formals(entry), .mc_deprecated_arg_names(entry$fun))
  unknown <- setdiff(names(args), allowed)
  if (length(unknown)) {
    abort_bad_arg(
      arg,
      message = "{.val {unknown[[1L]]}} is not an argument of {.fn {entry$fun}}.",
      .hint = "Shared defaults that do not apply to an estimator are skipped. An argument supplied for that estimator is not."
    )
  }
  blocked <- intersect(names(args), c("data", "group1", "group2"))
  if (length(blocked)) {
    abort_bad_arg(
      arg,
      message = paste0(
        "{.arg {blocked[[1L]]}} is supplied by the workflow from {.arg data} and ",
        "{.arg vars}."
      )
    )
  }
  invisible(args)
}

#' @noRd
.mc_validate_native_args <- function(entry, native_args) {
  if (is.null(native_args)) {
    return(list())
  }
  if (!is.list(native_args) ||
        is.null(names(native_args)) ||
        any(!nzchar(names(native_args)))) {
    abort_bad_arg(
      "native_args",
      message = "must be a named list of native arguments whose names collide with {.fn method_spec}."
    )
  }
  reserved <- intersect(.mc_estimator_formals(entry), .mc_spec_reserved())
  extra <- setdiff(names(native_args), reserved)
  if (length(extra)) {
    abort_bad_arg(
      "native_args",
      message = paste0(
        "{.val {extra[[1L]]}} does not collide with the specification ",
        "constructor. Pass it in {.arg ...}."
      )
    )
  }
  .mc_validate_estimator_args(entry, native_args, arg = "native_args")
  native_args
}

#' @noRd
.mc_validate_vars <- function(vars) {
  if (is.null(vars)) {
    return(NULL)
  }
  if (!is.character(vars) || !length(vars) || anyNA(vars) || any(!nzchar(vars))) {
    abort_bad_arg(
      "vars",
      message = "must be a character vector of measurement-column names."
    )
  }
  if (anyDuplicated(vars)) {
    abort_bad_arg("vars", message = "contains a duplicated column name.")
  }
  vars
}

.mc_validate_dataset_name <- function(dataset) {
  if (!is.null(dataset) &&
        (!is.character(dataset) || length(dataset) != 1L ||
           !nzchar(dataset) || is.na(dataset))) {
    abort_bad_arg("dataset", message = "must be a single dataset name.")
  }
  invisible(dataset)
}

#' Validate and return a design with its names preserved.
#' @noRd
.mc_design_list <- function(design) {
  if (is.null(design)) {
    return(NULL)
  }
  if (!is.list(design) || is.data.frame(design) ||
        is.null(names(design)) || any(!nzchar(names(design)))) {
    abort_bad_arg(
      "design",
      message = "must be a named list of column roles, such as {.code list(subject = \"subject\", time = \"time\")}."
    )
  }
  raw_names <- names(design)
  if (anyDuplicated(raw_names)) {
    abort_bad_arg("design", message = "names the same role twice.")
  }
  unknown <- setdiff(raw_names, .mc_design_roles())
  if (length(unknown)) {
    abort_bad_arg(
      "design",
      message = paste0(
        "role {.val {unknown[[1L]]}} is not used by a supported estimator. ",
        "Supported roles: {.val {mc_full_list(.mc_design_roles())}}."
      )
    )
  }
  out <- vector("list", length(design))
  names(out) <- raw_names
  for (role in raw_names) {
    value <- design[[role]]
    if (!is.character(value) || !length(value) || anyNA(value) || any(!nzchar(value))) {
      abort_bad_arg(
        "design",
        message = "role {.val {role}} must name one or more columns."
      )
    }
    if (!role %in% c("response", "key") && length(value) != 1L) {
      abort_bad_arg(
        "design",
        message = "role {.val {role}} must name exactly one column."
      )
    }
    if (anyDuplicated(value)) {
      abort_bad_arg(
        "design",
        message = "role {.val {role}} repeats a column name."
      )
    }
    out[[role]] <- value
  }
  out
}

#' Normalise a grouping specification.
#'
#' `NULL` means "inherit" when this is a method specification, and "no
#' grouping" when this is the workflow argument. The caller decides.
#' A character vector is one scheme. A named list is one scheme per element.
#' `character(0)` is one scheme that disables grouping.
#'
#' @return A named list of character vectors, or `NULL` when inheriting.
#' @noRd
.mc_grouping_schemes <- function(group_by, arg = "group_by") {
  if (is.null(group_by)) {
    return(NULL)
  }
  if (is.character(group_by)) {
    if (anyNA(group_by)) {
      abort_bad_arg(arg, message = "cannot contain missing column names.")
    }
    if (!length(group_by)) {
      return(list(ungrouped = character()))
    }
    if (any(!nzchar(group_by)) || anyDuplicated(group_by)) {
      abort_bad_arg(arg, message = "must name each grouping column once.")
    }
    scheme <- paste(group_by, collapse = "_")
    out <- list(group_by)
    names(out) <- scheme
    return(out)
  }
  if (is.list(group_by) && !is.data.frame(group_by)) {
    if (!length(group_by)) {
      abort_bad_arg(arg, message = "a list of grouping schemes cannot be empty.")
    }
    if (is.null(names(group_by)) || any(!nzchar(names(group_by)))) {
      abort_bad_arg(
        arg,
        message = "a list of grouping schemes must name every scheme."
      )
    }
    if (anyDuplicated(names(group_by))) {
      abort_bad_arg(arg, message = "reuses a grouping-scheme name.")
    }
    out <- lapply(names(group_by), function(nm) {
      value <- group_by[[nm]]
      if (is.null(value)) {
        abort_bad_arg(
          arg,
          message = paste0(
            "scheme {.val {nm}} is NULL. Use {.code character(0)} to request no ",
            "grouping."
          )
        )
      }
      if (!is.character(value) || anyNA(value) || any(!nzchar(value)) ||
            anyDuplicated(value)) {
        abort_bad_arg(
          arg,
          message = paste0(
            "scheme {.val {nm}} must be a character vector of column names, or ",
            "{.code character(0)}."
          )
        )
      }
      value
    })
    names(out) <- names(group_by)
    return(out)
  }
  abort_bad_arg(
    arg,
    message = "must be NULL, a character vector, or a named list of character vectors."
  )
}

#' Specify one statistical analysis
#'
#' `method_spec()` records an estimator and the arguments that belong to it.
#' It does not load data and it does not estimate anything. Pass the
#' specification to [fit_methods()], which can apply the same protocol to
#' another dataset.
#'
#' @param estimator Estimator name. Numeric association methods include
#'   `pearson`, `spearman`, `kendall`, `bicor`, `pbcor`, `wincor`,
#'   `skipped`, `dcor`, `bcdcor`, `robust_dcor`, `lancaster`, `hsic`, `xi`,
#'   `pcorr`, and `shrinkage`. Concordance and reliability methods include
#'   `ccc`, `robust_ccc`, `ccc_rm_reml`, `ccc_rm_ustat`, `ccc_glmm`,
#'   `icc`, and `icc_rm_reml`. Repeated correlation uses `rmcorr`.
#'   Continuous agreement methods include `ba`, `ba_rm`, `cia`, `cia_rm`,
#'   `agreement_rm_avg`, and `agreement_rm_visit`. Categorical and latent
#'   methods include `cohen_kappa`, `weighted_kappa`, `multirater_kappa`,
#'   `gwet_ac`, `krippendorff_alpha`, `polychoric`, and `tetrachoric`.
#'   `biserial` and `polyserial` pair numeric with discrete measurements.
#'   Native names such as `pearson_corr` and `xi_corr` are also accepted, and
#'   `rmcorr_weighted` selects the weighted estimator of `rmcorr`.
#'   [prob_agree()] returns a fitted curve and is called directly.
#' @param ... Arguments of that estimator, evaluated in the ordinary way.
#'   Names that are not formals of the estimator are an error. In particular,
#'   `ci = TRUE` is an error for `ba()` because `ba()` has no `ci` argument.
#'   `data`, `group1`, and `group2` are reserved for the workflow.
#'   For `biserial` and `polyserial`, `y` names the discrete columns. Without
#'   it, the measurement columns that are not numeric are the discrete ones.
#'   For `pearson`, `y` names a second set of columns, and the result holds
#'   the correlations between the measurement columns and those columns, as
#'   [pearson_corr()] gives them with its own `y`. The named columns are then
#'   left out of the automatic measurement selection, and one measurement
#'   column is enough. `defaults = list(y = ...)` in [fit_methods()] sets it
#'   for every `pearson` specification.
#' @param name Optional specification name. When the specification is an
#'   element of a named list, that name is used and `name` must agree with it.
#' @param dataset Name of one dataset when [fit_methods()] receives a named
#'   list of datasets. Leave `NULL` when there is a single dataset.
#' @param vars Measurement columns, in the order the estimator should see
#'   them. `NULL` inherits the workflow selection, or the numeric measurement
#'   columns when the workflow does not set one.
#' @param design Named list of column roles used by this estimator. Supported
#'   roles include `subject`, `time`, `method`, `response`, `replicate`,
#'   and `key`. `NULL` inherits the workflow design. A role the estimator does
#'   not consume is recorded and is not forwarded.
#' @param group_by Grouping for this estimator only. `NULL` inherits the
#'   workflow grouping. `character(0)` disables grouping. A character vector
#'   is one joint scheme. A named list is several schemes. Use
#'   `character(0)` inside that list for an ungrouped scheme.
#' @param native_args Native arguments whose names are the same as arguments
#'   of `method_spec()`. The only such argument among the supported estimators
#'   is `rmcorr(estimator = ...)`. Pass it as
#'   `native_args = list(estimator = "weighted")`.
#'
#' @details
#' Grouping stratifies the analysis. It does not adjust, residualise, or
#' change the estimator. A Pearson specification grouped by time estimates
#' association within each occasion. It is not a repeated-measures
#' correlation, even when the design names a subject column.
#'
#' The same column must not be requested by an explicit estimator argument
#' and by a design role under two different names. The workflow reports that
#' contradiction and does not choose one.
#'
#' @return An object of class `matrixCorr_spec`. It can be saved with
#'   [saveRDS()] and reused. It does not contain a dataset.
#'
#' @seealso [fit_methods()], [method_set()], [workflow_methods()],
#'   [extract_fit()]
#'
#' @examples
#' # A specification holds the estimator and its settings, not the data.
#' method_spec("pearson", ci = TRUE)
#'
#' ## Settings that differ between estimators
#' # Maize height (cm) from drone images and by hand, on the same plots over one
#' # season. The CCC is estimated by visit, the other two on all visits.
#' path <- system.file("extdata", "maize", "paired-2019.csv.gz",
#'                     package = "matrixCorr")
#' maize <- utils::read.csv(path)
#' protocol <- list(
#'   association = method_spec("pearson", ci = TRUE),
#'   limits      = method_spec("ba", vars = c("manual", "uav")),
#'   by_visit    = method_spec("ccc", group_by = "visit", ci = TRUE)
#' )
#' protocol$by_visit
#'
#' fits <- fit_methods(subset(maize, planting == 1), protocol,
#'                     vars = c("uav", "manual"))
#' summary(fits)
#' plot(fits)
#'
#' ## The same protocol on new data
#' late <- fit_methods(subset(maize, planting == 2), protocol,
#'                     vars = c("uav", "manual"))
#' summary(late)
#'
#' ## One estimator with two settings
#' # Agreement between judges who scored wines from 1 to 5, first counting only
#' # identical scores, then giving credit to scores that are close.
#' wine <- utils::read.csv(
#'   system.file("extdata", "wine-ratings.csv", package = "matrixCorr")
#' )
#' kappas <- fit_methods(
#'   wine,
#'   list(
#'     exact = method_spec("cohen_kappa"),
#'     close = method_spec("weighted_kappa", weights = "quadratic", levels = 1:5),
#'     panel = method_spec("gwet_ac", input = "ratings", weights = "quadratic",
#'                         levels = 1:5)
#'   ),
#'   vars = c("judge1", "judge2", "judge3")
#' )
#' summary(kappas)
#'
#' ## A repeated-measures estimator with its own design
#' flow <- utils::read.csv(
#'   system.file("extdata", "peak-flow.csv", package = "matrixCorr")
#' )
#' meters <- method_spec(
#'   "ccc_rm_reml", ci = TRUE,
#'   design = list(response = "flow", subject = "subject", method = "meter",
#'                 time = "reading")
#' )
#' tidy(fit_methods(flow, list(meters = meters)))
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(kappas, data = wine)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
method_spec <- function(estimator,
                        ...,
                        name = NULL,
                        dataset = NULL,
                        vars = NULL,
                        design = NULL,
                        group_by = NULL,
                        native_args = NULL) {
  args <- list(...)
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args))))) {
    abort_bad_arg(
      "...",
      message = paste(
        "contains an unnamed value.",
        "The workflow id is {.arg estimator}.",
        "Pass {.fn rmcorr}'s own {.arg estimator} argument as {.code native_args = list(estimator = \"weighted\")}."
      )
    )
  }
  implied <- .mc_alias_arguments(estimator)
  estimator <- .mc_match_estimator(estimator)
  entry <- .mc_workflow_registry()[[estimator]]
  .mc_validate_estimator_args(entry, args)
  native_args <- .mc_validate_native_args(entry, native_args)
  overlap <- intersect(names(args), names(native_args))
  if (length(overlap)) {
    abort_bad_arg(
      "native_args",
      message = "{.val {overlap[[1L]]}} is already supplied as an estimator argument."
    )
  }
  args <- c(args, native_args)
  for (nm in names(implied)) {
    if (!is.null(args[[nm]]) && !identical(args[[nm]], implied[[nm]])) {
      abort_bad_arg(
        "native_args",
        message = "{.val {nm}} contradicts the estimator name, which sets it to {.val {implied[[nm]]}}."
      )
    }
    args[[nm]] <- implied[[nm]]
  }
  if (!is.null(name) &&
        (!is.character(name) || length(name) != 1L || !nzchar(name) || is.na(name))) {
    abort_bad_arg("name", message = "must be a single non-missing name.")
  }
  .mc_validate_dataset_name(dataset)
  vars <- .mc_validate_vars(vars)
  design <- .mc_design_list(design)
  # Validate the shape now. NULL stays NULL so fit_methods() can inherit.
  .mc_grouping_schemes(group_by)
  .mc_reject_group_name_collisions(group_by)

  structure(
    list(
      estimator = estimator,
      name = name,
      dataset = dataset,
      vars = vars,
      design = design,
      group_by = group_by,
      args = args
    ),
    class = "matrixCorr_spec"
  )
}

#' @noRd
.mc_reject_group_name_collisions <- function(group_by) {
  schemes <- .mc_grouping_schemes(group_by)
  if (!length(schemes)) {
    return(invisible(NULL))
  }
  cols <- unique(unlist(schemes, use.names = FALSE))
  hit <- intersect(cols, .mc_tidy_reserved())
  if (length(hit)) {
    abort_bad_arg(
      "group_by",
      message = paste0(
        "column {.val {hit[[1L]]}} collides with a column in the workflow ",
        "result. Rename it in the data before grouping."
      )
    )
  }
  invisible(NULL)
}

#' @export
print.matrixCorr_spec <- function(x, ...) {
  cat("matrixCorr specification\n")
  cat("  Estimator: ", x$estimator, "\n", sep = "")
  if (!is.null(x$name)) {
    cat("  Name:      ", x$name, "\n", sep = "")
  }
  if (!is.null(x$dataset)) {
    cat("  Dataset:   ", x$dataset, "\n", sep = "")
  }
  if (!is.null(x$vars)) {
    cat("  Variables: ", paste(x$vars, collapse = ", "), "\n", sep = "")
  }
  if (!is.null(x$design)) {
    roles <- paste(names(x$design), unlist(x$design), sep = " = ")
    cat("  Design:    ", paste(roles, collapse = "; "), "\n", sep = "")
  }
  if (!is.null(x$group_by)) {
    cat("  Grouping:  ", .mc_grouping_label(x$group_by), "\n", sep = "")
  }
  if (length(x$args)) {
    cat("  Arguments: ", paste(names(x$args), collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

#' @noRd
.mc_grouping_label <- function(group_by) {
  schemes <- .mc_grouping_schemes(group_by)
  if (!length(schemes)) {
    return("inherit")
  }
  paste(vapply(names(schemes), function(nm) {
    cols <- schemes[[nm]]
    if (!length(cols)) {
      nm
    } else {
      paste0(nm, " [", paste(cols, collapse = ", "), "]")
    }
  }, character(1)), collapse = "; ")
}

#' Turn the three method interfaces into a named list of specifications.
#' @noRd
.mc_normalise_methods <- function(methods) {
  if (inherits(methods, "matrixCorr_spec")) {
    label <- methods$name %||% methods$estimator
    methods <- list(methods)
    names(methods) <- label
  }
  if (is.character(methods)) {
    if (!length(methods) || anyNA(methods) || any(!nzchar(methods))) {
      abort_bad_arg("methods", message = "must name at least one estimator.")
    }
    specs <- lapply(methods, function(id) {
      method_spec(id)
    })
    ids <- lapply(specs, `[`, c("estimator", "args"))
    if (anyDuplicated(ids) && !anyDuplicated(methods)) {
      abort_bad_arg("methods", message = "Aliases resolve to the same estimator. Name separate specifications to run it twice.")
    }
    names(specs) <- methods
  } else if (is.list(methods) && !is.data.frame(methods)) {
    if (!length(methods)) {
      abort_bad_arg("methods", message = "must contain at least one specification.")
    }
    labels <- names(methods) %||% rep("", length(methods))
    for (i in which(is.na(labels) | !nzchar(labels))) {
      entry <- methods[[i]]
      if (!inherits(entry, "matrixCorr_spec") || is.null(entry$name)) {
        abort_bad_arg("methods", message = "list elements must be named or supply a specification name.")
      }
      labels[[i]] <- entry$name
    }
    specs <- Map(.mc_coerce_method, unname(methods), unname(labels))
    names(specs) <- labels
  } else {
    abort_bad_arg(
      "methods",
      message = "must be a character vector, a named list of argument lists, or a named list of {.fn method_spec} objects."
    )
  }
  if (anyDuplicated(names(specs))) {
    dup <- names(specs)[duplicated(names(specs))][[1L]]
    abort_bad_arg(
      "methods",
      message = paste0(
        "reuses the specification name {.val {dup}}. Name each specification ",
        "once."
      )
    )
  }
  specs
}

#' @noRd
.mc_coerce_method <- function(entry, nm) {
  if (inherits(entry, "matrixCorr_spec")) {
    if (!is.null(entry$name) && !identical(entry$name, nm)) {
      abort_bad_arg(
        "methods",
        message = "specification {.val {entry$name}} is stored under the name {.val {nm}}."
      )
    }
    entry$name <- nm
    return(entry)
  }
  if (is.character(entry) && length(entry) == 1L) {
    spec <- method_spec(entry)
    spec$name <- nm
    return(spec)
  }
  if (is.list(entry) && !is.data.frame(entry)) {
    # A named argument list: the list name is the estimator, unless `estimator`
    # is set inside the list. The list name is always the specification name.
    if ("estimator" %in% names(entry)) {
      estimator <- entry$estimator
      entry$estimator <- NULL
    } else {
      estimator <- nm
    }
    reserved <- intersect(names(entry), .mc_spec_reserved())
    # `estimator` was removed. The remaining reserved names are specification
    # fields. Everything else is a native argument.
    fields <- entry[reserved]
    native <- entry[setdiff(names(entry), c(reserved, "native_args"))]
    native_args <- entry[["native_args"]]
    spec <- do.call(
      method_spec,
      c(
        list(
          estimator = estimator,
          name = nm,
          dataset = fields$dataset,
          vars = fields$vars,
          design = fields$design,
          group_by = fields$group_by,
          native_args = native_args
        ),
        native
      )
    )
    return(spec)
  }
  abort_bad_arg(
    "methods",
    message = paste0(
      "element {.val {nm}} must be a {.fn method_spec} or a list of estimator ",
      "arguments."
    )
  )
}
