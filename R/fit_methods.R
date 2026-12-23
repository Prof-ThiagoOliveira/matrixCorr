# Orchestration for method_spec(). Estimation stays in the native functions.

#' Fit several matrixCorr estimators on one protocol.
#'
#' `fit_methods()` binds data to a statistical protocol, expands grouping
#' schemes into estimation tasks, and calls the existing estimators. When
#' the design identifies repeated observations, it can prepare the layout
#' required by each estimator.
#'
#' @param data A data frame or matrix, or a named list of those.
#'   A grouped data frame is rejected: ungroup it and set `group_by` if
#'   stratification is intended. Datasets in a list are never merged.
#' @param methods Estimators to fit. A character vector uses each estimator's
#'   own defaults. A named list of argument lists uses the list names as the
#'   specification names and, unless `estimator` is set inside a list, as the
#'   estimator names. A list of [method_spec()] objects uses the list names
#'   where supplied and each specification's own name otherwise. When both
#'   names are supplied, they must agree. Names must be unique.
#'   A [method_set()] can stand alone or share a list with other sets
#'   and specifications. Set labels appear in design and diagnostic summaries.
#' @param vars Measurement columns shared by the protocol, in the order the
#'   estimators should see them. A specification can replace them with its own
#'   `vars`. When both are `NULL`, numeric workflows select numeric columns and
#'   categorical workflows also select factors, characters and logicals, except columns
#'   named by `design` or by the grouping scheme of that task. A numeric
#'   column is not assumed to be a measurement once it has been declared as a
#'   design or grouping column.
#' @param design Shared column roles. Supported roles are `subject`, `time`,
#'   `method`, `response`, `replicate`, and `key`. A specification can replace
#'   individual roles.
#'   A role is forwarded only when that estimator uses it. Supplying `subject`
#'   does not turn a Pearson correlation into a repeated-measures correlation,
#'   and supplying `time` does not adjust an estimator for time.
#' @param group_by Shared stratification. `NULL` fits each specification once,
#'   on all rows. A character vector is one joint scheme. A named list is one
#'   scheme per element; `character(0)` in that list is an ungrouped scheme.
#'   These are separate analyses, not an adjustment for the grouping columns.
#' @param defaults Arguments forwarded to every estimator that declares them.
#'   An explicit specification argument wins. A default the estimator does not
#'   declare is recorded and is not an error. Recognised inference defaults
#'   that are unavailable for the selected method are also recorded. An
#'   unknown default is an error.
#' @param on_error `"stop"` (the default) or `"continue"`. Unknown estimators,
#'   duplicated names, unknown datasets, missing columns, contradictory design
#'   roles, illegal arguments, and missing grouping values are configuration
#'   errors and stop before any estimator is called. A failure inside one
#'   group, including a repeated-measures estimator left with no replication,
#'   follows `on_error`.
#' @param seed `NULL` leaves the random-number generator untouched. An integer
#'   gives each task its own stream from the workflow seed and the task
#'   identity, then restores the generator. A seed passed to an estimator,
#'   such as `rmcorr(seed = ...)`, is left to that estimator. Adding another
#'   specification does not change the stream of an existing task.
#'
#' @details
#' ## Precedence
#'
#' \itemize{
#'   \item **Estimator arguments:** specification, then set defaults, then workflow defaults, then
#'     the estimator.
#'   \item **Measurement columns:** specification `vars`, then set `vars`, then workflow
#'     `vars`, then numeric columns that are neither design columns nor
#'     grouping columns in any grouping scheme of that specification.
#'     A numeric time column used to stratify one scheme is therefore
#'     excluded from the measurements in the ungrouped scheme.
#'   \item **Response selection:** for `rmcorr()` and `ba_rm()`, an explicit
#'     `response` argument and `design$response` compete with `vars`.
#'     Conflicting selections result in an error.
#'   \item **Grouping:** specification, then set, then workflow, then a single
#'     ungrouped fit. A specification with `NULL` inherits the workflow
#'     grouping, whereas `character(0)` explicitly disables grouping.
#'   \item **Design:** an explicit estimator argument, then the specification
#'     design, then the set design, then the workflow design. Assigning different columns to
#'     the same design role results in an error.
#' }
#'
#' ## Preparing repeated observations
#'
#' With wide data, `subject` and `time` identify a row. Estimators that need
#' long data receive one row per observed selected measurement, in `vars`
#' order. A missing wide cell is an absent measurement in the long layout.
#' With long data, `subject`, `time`, `method`, and `response` identify the
#' matching measurements. Existing selections of literal columns take
#' precedence. Otherwise `vars` can select method levels or be omitted to use
#' the observed levels. Factor methods keep their level order. An absent
#' measurement becomes a missing cell in the wide representation.
#'
#' The optional `design$key` adds columns to the subject and time key.
#' It only affects alignment and is distinct from a native `replicate` role.
#' Duplicate observation identities are errors. Prepare specialised
#' row-dependent design matrices directly with the native estimator.
#'
#' ## Grouping
#'
#' Only observed combinations are fitted. Unused factor levels are not
#' expanded into a grid. Factor columns keep their level order; other columns
#' keep first-appearance order. The first column of a joint scheme varies
#' slowest. Missing grouping values stop the workflow. They are not dropped
#' and they are not treated as a level.
#'
#' Grouping by time estimates the association within each occasion.
#' `rmcorr()` estimates the within-subject association across occasions.
#' Those are different analyses. The workflow does not switch from one to the
#' other when a fit fails.
#'
#' ## Intervals and dependence
#'
#' Intervals are requested only when the specification, the defaults, or the
#' estimator's own default requests them. `ba()` always returns an interval
#' because that is what `ba()` does; it has no `ci` argument. When a subject
#' column is supplied and a task's rows repeat subjects, an estimator whose
#' inference assumes independent pairs keeps that inference and records a
#' warning. A task that has one row per subject does not get that warning.
#' Group-specific intervals are not simultaneous intervals.
#'
#' ## Bland-Altman direction
#'
#' `vars` of length two calls `ba(x, y)` with that order, so the differences
#' are first minus second when `mode = 1`. Three or more columns call the
#' matrix method. To call the matrix method on a two-column object, pass that
#' object and leave `vars` unset.
#' Workflow tables order the two method labels as minuend and subtrahend.
#' This reverses the input order for `ba(mode = 2)` and the factor level order
#' for `ba_rm()`, following the direction fitted by those estimators.
#'
#' ## Preparation
#'
#' Within one call, group membership indices are built once for each dataset
#' and grouping specification. Compatible tasks can reuse a group slice and
#' ordered measurement columns within a bounded cache. Ordinary Pearson,
#' Spearman and Lin CCC point estimates can share input validation. Each
#' estimator applies its own missing-data rule and numerical method.
#' Set `options(matrixCorr.share_preparation = FALSE)` to use independent
#' preparation for each task. Temporary preparation data are released before
#' the fitset is returned.
#'
#' The workflow aligns wide and long measurements when the design identifies
#' observations. The caller prepares scientific transformations, unrestricted
#' reshaping, covariate adjustment, and the analysis cohort.
#'
#' To use a common complete-case sample for wide estimators, filter rows on all
#' required measurements before calling `fit_methods()`. Repeated and mixed
#' models can still differ in eligibility, for example when they require
#' repeated observations per subject, matched visits, or a complete schedule.
#' Pre-filtering can also discard measurements a model could otherwise use and
#' change the target population or schedule.
#'
#' @return A `matrixCorr_fitset`. Each specification is either the original
#'   estimator object or, when that specification has more than one task, a
#'   `matrixCorr_grouped_fit`. Provenance is stored on the object and printed
#'   by [summary()]. The default summary reports estimates.
#'   `summary(fits, type = "design")` reports the resolved specifications.
#'   [tidy()] returns the rectangular estimates. [estimate()] and [ci()]
#'   return the native extractions. For overall ICC they return the requested
#'   coefficient and its interval. The original fitted object retains all six
#'   coefficients. [plot()] dispatches to the native plot by default.
#'   Use `type = "estimates"` for comparative plots and `type = "agreement"`
#'   for bias and limits of agreement.
#'
#' @seealso [method_spec()], [method_set()], [extract_fit()]
#'
#' @examples
#' measurements <- data.frame(
#'   subject = rep(c("S1", "S2"), each = 4),
#'   time = rep(1:4, times = 2),
#'   gender = rep(c("Female", "Male"), each = 4),
#'   uav = c(10, 12, 13, 15, 8, 9, 11, 14),
#'   manual = c(9, 11, 12, 14, 8, 10, 11, 13)
#' )
#' fits <- fit_methods(
#'   measurements,
#'   vars = c("uav", "manual"),
#'   design = list(subject = "subject", time = "time"),
#'   methods = c("pearson", "rmcorr")
#' )
#' fits
#'
#' @author Thiago de Paula Oliveira
#' @export
fit_methods <- function(data,
                        methods,
                        vars = NULL,
                        design = NULL,
                        group_by = NULL,
                        defaults = NULL,
                        on_error = c("stop", "continue"),
                        seed = NULL) {
  on_error <- match.arg(on_error)
  vars <- .mc_validate_vars(vars)
  design <- .mc_design_list(design)
  .mc_reject_group_name_collisions(group_by)
  defaults <- .mc_validate_defaults(defaults)
  seed <- .mc_validate_seed(seed)
  registry <- .mc_dataset_registry(data)
  specs <- .mc_normalise_methods(.mc_expand_method_sets(methods))
  workflow_schemes <- .mc_grouping_schemes(group_by)
  if (is.null(workflow_schemes)) {
    workflow_schemes <- list(ungrouped = character())
  }

  cache <- new.env(parent = emptyenv())
  cache$next_id <- 0L
  cache$key_columns <- new.env(parent = emptyenv())
  tasks <- .mc_expand_tasks(
    specs = specs,
    registry = registry,
    vars = vars,
    design = design,
    workflow_schemes = workflow_schemes,
    defaults = defaults,
    cache = cache
  )

  rng <- .mc_rng_capture(seed)
  on.exit(.mc_rng_restore(rng), add = TRUE)

  fits <- vector("list", length(specs))
  names(fits) <- names(specs)
  by_spec <- split(seq_along(tasks), vapply(tasks, `[[`, "", "specification"))
  if (.mc_share_preparation() && cache$next_id > 1L) {
    cache$slices <- vector("list", cache$next_id)
    cache$preparation_budget <- 512 * 1024
  }

  for (nm in names(specs)) {
    idx <- by_spec[[nm]]
    objects <- vector("list", length(idx))
    for (j in seq_along(idx)) {
      task <- tasks[[idx[[j]]]]
      outcome <- .mc_run_task(
        task = task,
        data = registry$objects[[task$dataset_key]],
        seed = seed,
        on_error = on_error,
        cache = cache
      )
      tasks[[idx[[j]]]] <- outcome$task
      objects[[j]] <- outcome$fit
    }
    if (length(idx) == 1L && !length(tasks[[idx]]$group)) {
      fits[[nm]] <- objects[[1L]]
    } else {
      fits[[nm]] <- .mc_collect_spec(objects, .mc_task_key_frame(tasks[idx], cache$key_columns), specs[[nm]])
    }
  }
  cache$frame <- NULL
  cache$frame_key <- NULL
  cache$layout_frame <- NULL
  cache$numeric <- NULL
  cache$slices <- NULL

  .mc_report_warnings(tasks)

  stored <- lapply(tasks, .mc_task_public)
  structure(
    fits,
    class = c("matrixCorr_fitset", "list"),
    tasks = stored,
    specs = specs,
    datasets = .mc_dataset_overview(registry),
    on_error = on_error,
    seed = seed
  )
}

#' Pull one original fitted object out of a workflow.
#'
#' `$` is enough when a specification was fitted once. A grouped specification
#' holds several original objects, and this function selects one of them.
#'
#' @param x A `matrixCorr_fitset` from [fit_methods()].
#' @param name Specification name.
#' @param grouping Grouping-scheme name. Required when the specification has
#'   more than one scheme and `group` is set.
#' @param group A named list identifying the group, such as
#'   `list(gender = "Female")`. Column types must match the data.
#'
#' @return The object returned by the native estimator, or a
#'   `matrixCorr_grouped_fit` when several groups remain.
#'
#' @author Thiago de Paula Oliveira
#' @export
extract_fit <- function(x, name, grouping = NULL, group = NULL) {
  if (!inherits(x, "matrixCorr_fitset")) {
    abort_bad_arg("x", message = "must be a {.cls matrixCorr_fitset}.")
  }
  if (!is.character(name) || length(name) != 1L || !name %in% names(x)) {
    abort_bad_arg("name", message = "must be one specification name in {.arg x}.")
  }
  fit <- x[[name]]
  if (!inherits(fit, "matrixCorr_grouped_fit")) {
    if (!is.null(grouping) || !is.null(group)) {
      abort_bad_arg(
        "grouping",
        message = paste0("specification {.val ", name, "} has a single fitted object.")
      )
    }
    return(fit)
  }
  keys <- attr(fit, "keys")
  keep <- rep(TRUE, nrow(keys))
  if (!is.null(grouping)) {
    if (!is.character(grouping) || length(grouping) != 1L ||
          !grouping %in% keys$grouping) {
      abort_bad_arg("grouping", message = "must name a grouping scheme of this specification.")
    }
    keep <- keep & keys$grouping == grouping
  }
  if (!is.null(group)) {
    if (!is.list(group) || is.null(names(group)) || any(!nzchar(names(group)))) {
      abort_bad_arg("group", message = "must be a named list of group values.")
    }
    for (nm in names(group)) {
      if (!nm %in% names(keys)) {
        abort_bad_arg(
          "group",
          message = paste0("column {.val ", nm, "} is not a grouping column of this specification.")
        )
      }
      equal <- .mc_value_equal(keys[[nm]], group[[nm]])
      equal[is.na(equal)] <- FALSE
      keep <- keep & equal
    }
  }
  if (!isTRUE(any(keep))) {
    abort_bad_arg("group", message = "does not match a fitted group.")
  }
  chosen <- fit[keep]
  if (length(chosen) == 1L) {
    out <- chosen[[1L]]
    if (inherits(out, "matrixCorr_failed_fit")) {
      cli::cli_abort(
        c(
          "This estimation task failed.",
          "x" = out$message
        ),
        class = "matrixCorr_workflow_error"
      )
    }
    return(out)
  }
  structure(
    chosen,
    class = class(fit),
    keys = keys[keep, , drop = FALSE],
    specification = attr(fit, "specification")
  )
}

# ---------------------------------------------------------------------------
# Validation and expansion
# ---------------------------------------------------------------------------

#' @noRd
.mc_grouped_df_error <- function() {
  cli::cli_abort(
    c(
      "The data are already grouped.",
      "x" = "{.fn fit_methods} does not inherit grouping from a grouped data frame.",
      "i" = "Ungroup the data and set {.arg group_by} to the stratification you want."
    ),
    class = c("matrixCorr_workflow_config", "matrixCorr_error")
  )
}

#' @noRd
.mc_dataset_registry <- function(data) {
  if (inherits(data, "grouped_df")) {
    .mc_grouped_df_error()
  }
  if (is.data.frame(data) || is.matrix(data)) {
    return(list(objects = list(data = data), single = TRUE))
  }
  ok <- is.list(data) && length(data) &&
    !is.null(names(data)) && all(nzchar(names(data)))
  if (!ok) {
    abort_bad_arg(
      "data",
      message = "must be a data frame, a numeric matrix, or a named list of those."
    )
  }
  if (anyDuplicated(names(data))) {
    abort_bad_arg("data", message = "reuses a dataset name.")
  }
  for (nm in names(data)) {
    element <- data[[nm]]
    if (inherits(element, "grouped_df")) {
      .mc_grouped_df_error()
    }
    if (!is.data.frame(element) && !is.matrix(element)) {
      abort_bad_arg(
        "data",
        message = paste0("element {.val ", nm, "} must be a data frame or a numeric matrix.")
      )
    }
  }
  list(objects = data, single = FALSE)
}

#' @noRd
.mc_validate_defaults <- function(defaults) {
  if (is.null(defaults)) {
    return(list())
  }
  if (!is.list(defaults) || is.data.frame(defaults) ||
        is.null(names(defaults)) || any(!nzchar(names(defaults))) ||
        anyDuplicated(names(defaults))) {
    abort_bad_arg("defaults", message = "must be a named list of estimator arguments.")
  }
  blocked <- intersect(names(defaults), c("data", "group1", "group2"))
  if (length(blocked)) {
    abort_bad_arg(
      "defaults",
      message = paste0(
        "{.arg ", blocked[[1L]],
        "} is supplied by the workflow from {.arg data} and {.arg vars}."
      )
    )
  }
  known <- .mc_estimator_arguments()$all
  unknown <- setdiff(names(defaults), known)
  if (length(unknown)) {
    abort_bad_arg(
      "defaults",
      message = paste0(
        "{.val ", unknown[[1L]],
        "} is not an argument of any supported estimator."
      )
    )
  }
  defaults
}

#' @noRd
.mc_validate_seed <- function(seed) {
  if (is.null(seed)) {
    return(NULL)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        abs(seed - round(seed)) > 0 ||
        seed > .Machine$integer.max || seed < -.Machine$integer.max) {
    abort_bad_arg(
      "seed",
      message = "must be a single finite integer in the 32-bit range, or NULL."
    )
  }
  as.integer(round(seed))
}

#' @noRd
.mc_expand_tasks <- function(specs, registry, vars, design, workflow_schemes, defaults,
                            cache = NULL) {
  if (is.null(cache)) {
    cache <- new.env(parent = emptyenv())
    cache$next_id <- 0L
  }
  tasks <- list()
  estimators <- .mc_workflow_registry()
  for (nm in names(specs)) {
    spec <- specs[[nm]]
    entry <- estimators[[spec$estimator]]
    data_name <- .mc_resolve_dataset_name(spec, registry)
    data <- registry$objects[[if (registry$single) "data" else spec$dataset]]
    shared_vars <- vars
    shared_design <- design
    shared_defaults <- defaults
    if (!is.null(spec$set)) {
      settings <- .mc_set_settings(spec, entry, vars, design, defaults, data)
      shared_vars <- settings$vars
      shared_design <- settings$design
      shared_defaults <- settings$defaults
    }
    supplied <- .mc_design_for_dataset(spec, shared_design, data, entry)
    resolved_args <- .mc_merge_defaults(spec$args, shared_defaults, entry)
    discrete <- NULL
    second <- NULL
    if (entry$role == "mixed") {
      discrete <- .mc_validate_discrete(resolved_args$args$y, data)
      resolved_args$args$y <- NULL
    } else if (isTRUE(entry$cross) && !is.null(resolved_args$args$y)) {
      second <- .mc_validate_second_set(resolved_args$args$y, data)
      resolved_args$args$y <- NULL
    }
    point_matrix <- is.null(second) && .mc_default_point_matrix(entry$id, resolved_args$args)
    schemes <- .mc_grouping_schemes(spec$group_by)
    if (is.null(schemes)) {
      schemes <- workflow_schemes
    }
    .mc_check_columns_exist(data, unlist(schemes, use.names = FALSE), "group_by")
    # Automatic selection must use one measurement set for every scheme of
    # this specification. A numeric grouping column of one scheme is not a
    # measurement in the others.
    specification_groups <- unique(unlist(schemes, use.names = FALSE))
    layout <- .mc_measurement_layout(spec, entry, supplied, resolved_args$args,
                                     data, shared_vars, specification_groups)
    if (!is.null(layout)) supplied <- layout$design
    for (scheme in names(schemes)) {
      cols <- schemes[[scheme]]
      .mc_structural_facts(cache, data, data_name)
      measurements <- if (!is.null(layout)) {
        list(vars = layout$vars,
             response = if (entry$role == "repeated_long") supplied$response else layout$vars,
             explicit = !is.null(spec$vars) || !is.null(shared_vars))
      } else .mc_resolve_measurements(
        spec = spec,
        entry = entry,
        method_design = spec$design,
        workflow_design = shared_design,
        workflow_vars = shared_vars,
        group_cols = cols,
        specification_groups = specification_groups,
        data = data,
        args = resolved_args$args,
        cache = cache,
        dataset_key = data_name,
        discrete = discrete,
        second = second
      )
      groups <- .mc_cached_groups(cache, data, data_name, cols)
      interface <- .mc_ba_interface(
        entry = entry,
        vars = measurements$vars,
        data = data,
        explicit = measurements$explicit
      )
      template <- .mc_new_task(
        specification = nm,
        entry = entry,
        dataset = data_name,
        dataset_key = if (registry$single) "data" else spec$dataset,
        scheme = scheme,
        vars = measurements$vars,
        response = measurements$response,
        supplied = supplied,
        method_design = spec$design,
        args = resolved_args$args,
        explicit = names(spec$args),
        from_defaults = resolved_args$applied,
        defaults_ignored = resolved_args$ignored,
        ba_interface = interface,
        whole = isTRUE(measurements$whole),
        layout = layout,
        point_matrix = point_matrix,
        discrete = measurements$discrete,
        second = second
      )
      tasks <- c(tasks, lapply(groups, .mc_task_group, template = template))
    }
  }
  ids <- vapply(tasks, `[[`, "", "task_id")
  if (anyDuplicated(ids)) {
    cli::cli_abort(
      "Two estimation tasks resolved to the same identity.",
      class = c("matrixCorr_workflow_config", "matrixCorr_error")
    )
  }
  tasks
}

#' @noRd
.mc_resolve_dataset_name <- function(spec, registry) {
  if (registry$single) {
    if (!is.null(spec$dataset)) {
      abort_bad_arg(
        "dataset",
        message = "is used when {.arg data} is a named list of datasets."
      )
    }
    return(NA_character_)
  }
  if (is.null(spec$dataset) || !spec$dataset %in% names(registry$objects)) {
    abort_bad_arg(
      "dataset",
      message = paste0(
        "specification {.val ", spec$name,
        "} must name one of: ",
        paste0("{.val ", names(registry$objects), "}", collapse = ", "),
        "."
      )
    )
  }
  spec$dataset
}

#' Keep design roles that apply to this dataset.
#'
#' A consumed role, or a role set on this specification, must name a real
#' column. A workflow role this estimator does not use may belong to another
#' dataset; it is dropped when the column is absent.
#' @noRd
.mc_design_for_dataset <- function(spec, workflow_design, data, entry) {
  supplied <- .mc_merge_design(spec$design, workflow_design)
  if (!length(supplied)) {
    return(supplied)
  }
  have <- if (is.matrix(data)) colnames(data) else names(data)
  if (is.null(have)) {
    have <- character()
  }
  method_roles <- if (is.null(spec$design)) character() else names(spec$design)
  for (role in names(supplied)) {
    if (all(supplied[[role]] %in% have)) {
      next
    }
    needed <- role == "key" || role %in% names(entry$consumes) || role %in% method_roles ||
      role %in% entry$required
    if (needed) {
      .mc_check_columns_exist(data, supplied[[role]], "design")
    }
    supplied[[role]] <- NULL
  }
  supplied
}

#' Method roles replace workflow roles. Other workflow roles are kept.
#' @noRd
.mc_merge_design <- function(method_design, workflow_design) {
  if (is.null(workflow_design)) {
    workflow_design <- list()
  }
  if (is.null(method_design)) {
    return(workflow_design)
  }
  out <- workflow_design
  for (role in names(method_design)) {
    out[[role]] <- method_design[[role]]
  }
  out
}

#' @noRd
.mc_check_columns_exist <- function(data, cols, arg) {
  cols <- unique(cols[!is.na(cols) & nzchar(cols)])
  if (!length(cols)) {
    return(invisible(NULL))
  }
  have <- if (is.matrix(data)) colnames(data) else names(data)
  if (is.null(have)) {
    abort_bad_arg(arg, message = "refers to columns, but the dataset has no column names.")
  }
  missing <- setdiff(cols, have)
  if (length(missing)) {
    abort_bad_arg(
      arg,
      message = paste0("column {.val ", missing[[1L]], "} is not in the dataset.")
    )
  }
  invisible(NULL)
}

#' @noRd
.mc_merge_defaults <- function(args, defaults, entry) {
  allowed <- .mc_estimator_formals(entry)
  applied <- character()
  ignored <- character()
  extra <- list()
  settings <- c(args, defaults[setdiff(names(defaults), names(args))])
  ci_method <- settings$ci_method %||% settings$se_method
  unavailable <- switch(entry$id,
    pcorr = if (!identical(settings$method %||% "sample", "sample")) c("ci", "p_value"),
    krippendorff_alpha = c(
      if (!identical(settings$method, "analytical")) "p_value",
      if (identical(ci_method, "none")) c("ci", "p_value")
    ),
    multirater_kappa = if (identical(ci_method, "none")) c("ci", "p_value"),
    gwet_ac = if (identical(ci_method, "none")) c("ci", "p_value")
  )
  for (requested in names(defaults)) {
    nm <- requested
    if (nm %in% names(args)) {
      next
    }
    if (nm %in% allowed &&
        !(nm %in% unavailable && isTRUE(defaults[[requested]]))) {
      extra[[nm]] <- defaults[[requested]]
      applied <- c(applied, nm)
    } else {
      ignored <- c(ignored, requested)
    }
  }
  list(args = c(args, extra), applied = applied, ignored = ignored)
}

#' Resolve measurement columns and, where relevant, a long-data response.
#'
#' An explicit argument, a method design role, and method `vars` are
#' contradictory when they disagree. Inherited workflow settings fill gaps
#' and do not contradict a more specific selection.
#' @noRd
.mc_resolve_measurements <- function(spec, entry, method_design, workflow_design,
                                     workflow_vars, group_cols, data, args,
                                     cache = NULL, dataset_key = NA_character_,
                                     specification_groups = group_cols,
                                     discrete = NULL,
                                     second = NULL) {
  role <- entry$role
  if (role %in% c("repeated_wide", "repeated_long")) {
    chosen <- .mc_choose_response(
      spec = spec,
      method_design = method_design,
      workflow_design = workflow_design,
      workflow_vars = workflow_vars,
      args = args,
      require_one = identical(role, "repeated_long")
    )
    if (identical(role, "repeated_wide") && (is.null(chosen) || length(chosen) < 2L)) {
      abort_bad_arg(
        "vars",
        message = paste0(
          "specification {.val ", spec$name,
          "} needs at least two response columns for {.fn rmcorr}."
        )
      )
    }
    if (identical(role, "repeated_long") && (is.null(chosen) || length(chosen) != 1L)) {
      abort_bad_arg(
        "design",
        message = paste0(
          "specification {.val ", spec$name,
          "} needs one {.val response} column for {.fn ", entry$fun, "}."
        )
      )
    }
    .mc_check_columns_exist(data, chosen, "vars")
    .mc_reject_measurement_overlap(
      chosen, group_cols, .mc_design_without_response(method_design, workflow_design), spec$estimator
    )
    return(list(
      vars = chosen,
      response = chosen,
      explicit = !is.null(spec$vars) || !is.null(args$response) || !is.null(method_design$response)
    ))
  }

  if (!is.null(args$response)) {
    abort_bad_arg(
      "response",
      message = paste0(
        "is not a measurement argument of {.fn ", entry$fun,
        "}. Set {.arg vars}."
      )
    )
  }
  chosen <- NULL
  explicit <- FALSE
  if (is.matrix(data) && is.null(colnames(data)) &&
        is.null(spec$vars) && is.null(workflow_vars)) {
    if (length(group_cols) || length(.mc_design_without_response(method_design, workflow_design))) {
      abort_bad_arg(
        "vars",
        message = "a matrix without column names cannot drop design or grouping columns. Give the matrix column names or set {.arg vars}."
      )
    }
    return(list(vars = NULL, response = NULL, explicit = FALSE, whole = TRUE))
  }
  if (!is.null(spec$vars)) {
    chosen <- spec$vars
    explicit <- TRUE
  } else if (!is.null(workflow_vars)) {
    chosen <- workflow_vars
    explicit <- TRUE
  } else {
    # Columns of a second set are not measurements of the first.
    protected <- unique(c(
      specification_groups,
      unlist(.mc_merge_design(method_design, workflow_design), use.names = FALSE),
      second
    ))
    chosen <- if (role %in% c("categorical", "mixed") && is.data.frame(data)) {
      categorical <- vapply(data, function(x) {
        is.factor(x) || is.character(x) || is.logical(x) || .mc_is_measurement_column(x)
      }, logical(1))
      setdiff(names(data)[categorical], protected)
    } else if (is.null(cache)) {
      .mc_auto_vars(data, protected)
    } else {
      setdiff(
        .mc_structural_facts(cache, data, dataset_key)$numeric_columns,
        protected
      )
    }
    # Naming the discrete columns leaves the numeric ones as their partners.
    if (length(discrete)) {
      chosen <- Filter(function(col) .mc_is_measurement_column(.mc_column(data, col)), chosen)
    }
    if (length(union(chosen, discrete)) < (if (length(second)) 1L else 2L)) {
      abort_bad_arg(
        "vars",
        message = paste0(
          "specification {.val ", spec$name,
          "} has fewer than two measurement columns after design and grouping columns are excluded."
        )
      )
    }
  }
  .mc_check_columns_exist(data, chosen, "vars")
  if (role == "mixed") {
    numeric <- vapply(chosen, function(col) .mc_is_measurement_column(.mc_column(data, col)), logical(1))
    discrete <- discrete %||% chosen[!numeric]
    continuous <- setdiff(chosen, discrete)
    if (!length(discrete) || !length(continuous) || !all(numeric[match(continuous, chosen)])) {
      abort_bad_arg(
        "vars",
        message = paste0(
          "specification {.val ", spec$estimator,
          "} needs at least one numeric and one discrete column."
        ),
        .hint = "Name discrete columns that are stored as numbers in {.arg y}."
      )
    }
    chosen <- c(continuous, discrete)
  }
  .mc_reject_measurement_overlap(
    c(chosen, second), group_cols, .mc_design_without_response(method_design, workflow_design),
    spec$estimator
  )
  list(vars = chosen, response = NULL, explicit = explicit, whole = FALSE, discrete = discrete)
}

# Columns named by `y` for an estimator that correlates two sets of columns.
.mc_validate_second_set <- function(y, data) {
  if (!is.character(y) || !length(y) || anyNA(y) || any(!nzchar(y)) || anyDuplicated(y)) {
    abort_bad_arg("y", message = "must name each column of the second set once.")
  }
  .mc_check_columns_exist(data, y, "y")
  y
}

#' @noRd
.mc_validate_discrete <- function(y, data) {
  if (is.null(y)) {
    return(NULL)
  }
  if (!is.character(y) || !length(y) || anyNA(y) || any(!nzchar(y)) || anyDuplicated(y)) {
    abort_bad_arg("y", message = "must name each discrete measurement column once.")
  }
  .mc_check_columns_exist(data, y, "y")
  y
}

#' @noRd
.mc_choose_response <- function(spec, method_design, workflow_design, workflow_vars,
                                args, require_one) {
  stated <- list(args$response, if (is.null(method_design)) NULL else method_design$response, spec$vars)
  stated <- Filter(Negate(is.null), stated)
  if (length(stated) >= 2L &&
        !all(vapply(stated, function(x) identical(x, stated[[1L]]), logical(1)))) {
    abort_bad_arg(
      "design",
      message = paste0(
        "specification {.val ", spec$name,
        "} names two different response selections."
      )
    )
  }
  if (length(stated)) {
    return(stated[[1L]])
  }
  inherited_design <- if (is.null(workflow_design)) NULL else workflow_design$response
  if (!is.null(inherited_design) && !is.null(workflow_vars) &&
        !identical(inherited_design, workflow_vars)) {
    abort_bad_arg(
      "design",
      message = paste0(
        "specification {.val ", spec$name,
        "} inherits different {.arg vars} and {.arg design$response} selections."
      )
    )
  }
  if (!is.null(inherited_design)) {
    return(inherited_design)
  }
  workflow_vars
}

#' @noRd
.mc_design_without_response <- function(method_design, workflow_design) {
  roles <- .mc_merge_design(method_design, workflow_design)
  roles$response <- NULL
  roles
}

#' @noRd
.mc_reject_measurement_overlap <- function(vars, group_cols, design, estimator) {
  if (is.null(vars)) {
    return(invisible(NULL))
  }
  protected <- unique(c(group_cols, unlist(design, use.names = FALSE)))
  hit <- intersect(vars, protected)
  if (length(hit)) {
    abort_bad_arg(
      "vars",
      message = paste0(
        "column {.val ", hit[[1L]],
        "} is also a design or grouping column. ",
        "Name the measurements explicitly without it, or remove it from the design or grouping."
      )
    )
  }
  invisible(NULL)
}

#' @noRd
.mc_cached_groups <- function(cache, data, data_name, cols) {
  key <- .mc_cache_key(c(if (is.na(data_name)) "data" else data_name, cols))
  # The cache key must differ for different dataset objects that share a name
  # only within one fit_methods() call, where names are unique.
  if (is.null(cache[[key]])) {
    groups <- .mc_group_rows(data, cols)
    for (i in seq_along(groups)) {
      cache$next_id <- cache$next_id + 1L
      groups[[i]]$id <- cache$next_id
      values <- groups[[i]]$values
      if (length(values)) groups[[i]]$token <- .mc_cache_key(vapply(values, .mc_value_token, ""))
    }
    cache[[key]] <- groups
  }
  cache[[key]]
}

#' @noRd
.mc_group_rows <- function(data, cols) {
  n <- nrow(data)
  if (!length(cols)) {
    return(list(list(rows = seq_len(n), values = list(), label = "all")))
  }
  parts <- lapply(cols, function(col) .mc_column(data, col))
  present <- stats::complete.cases(as.data.frame(parts, stringsAsFactors = FALSE, optional = TRUE))
  if (!all(present)) {
    abort_bad_arg(
      "group_by",
      message = paste0(
        "{sum(!present)} record{?s} have a missing grouping value. ",
        "They are not dropped and they are not fitted as their own group."
      )
    )
  }
  facs <- lapply(parts, .mc_group_factor)
  splitter <- interaction(facs, drop = TRUE, lex.order = TRUE, sep = "\001")
  blocks <- split(seq_len(n), splitter)
  lapply(names(blocks), function(nm) {
    rows <- blocks[[nm]]
    values <- lapply(parts, function(v) v[[rows[[1L]]]])
    names(values) <- cols
    list(
      rows = rows,
      values = values,
      label = paste(vapply(values, .mc_value_label, character(1)), collapse = ", ")
    )
  })
}

#' Use integer levels so observed values cannot collide in interaction().
#' @noRd
.mc_group_factor <- function(v) {
  if (is.factor(v)) {
    return(factor(as.integer(v), levels = seq_along(levels(v))))
  }
  if (inherits(v, "POSIXt")) {
    v <- as.POSIXct(v)
  }
  observed <- unique(v)
  factor(match(v, observed), levels = seq_along(observed))
}

#' Length-prefixed parts cannot collide when a name contains the separator.
#' @noRd
.mc_cache_key <- function(parts) {
  parts <- as.character(parts)
  parts[is.na(parts)] <- "NA"
  if (!length(parts)) {
    return("0:")
  }
  paste(sprintf("%d:%s", nchar(parts), parts), collapse = "\037")
}

#' @noRd
.mc_value_label <- function(v) {
  if (length(v) != 1L) {
    return(paste(v, collapse = ","))
  }
  if (inherits(v, "POSIXt")) {
    return(format(v))
  }
  if (inherits(v, "Date")) {
    return(format(v))
  }
  as.character(v)
}

#' @noRd
.mc_column <- function(data, name) {
  if (is.matrix(data)) data[, name] else data[[name]]
}

#' @noRd
.mc_new_task <- function(specification, entry, dataset, dataset_key, scheme,
                         vars, response, supplied, method_design, args, explicit,
                         from_defaults, defaults_ignored, ba_interface, whole = FALSE,
                         layout = NULL, point_matrix = FALSE, discrete = NULL,
                         second = NULL) {
  if (is.null(method_design)) {
    method_design <- list()
  }
  consumed <- list()
  effective <- supplied
  structural <- list()
  for (role in names(entry$consumes)) {
    arg_name <- unname(entry$consumes[[role]])
    given <- args[[arg_name]]
    stated <- method_design[[role]]
    if (!is.null(given) && !is.null(stated) && !identical(given, stated)) {
      abort_bad_arg(
        "design",
        message = paste0(
          "specification {.val ", specification,
          "} sets {.arg ", arg_name, "} to {.val ", paste(given, collapse = ", "),
          "} and design role {.val ", role, "} to {.val ",
          paste(stated, collapse = ", "), "}."
        )
      )
    }
    chosen <- if (!is.null(given)) given else effective[[role]]
    if (!is.null(given)) {
      effective[[role]] <- given
    }
    if (is.null(chosen) && role %in% entry$required) {
      abort_bad_arg(
        "design",
        message = paste0(
          "specification {.val ", specification,
          "} requires design role {.val ", role, "}."
        )
      )
    }
    if (!is.null(chosen)) {
      structural[[arg_name]] <- chosen
      consumed[[role]] <- chosen
    }
  }
  if (entry$role == "repeated_wide") {
    structural$response <- vars
    consumed$response <- vars
  }
  unused <- effective
  for (role in names(consumed)) {
    unused[[role]] <- NULL
  }
  if (entry$role %in% c("matrix", "ratings", "categorical", "paired") &&
      length(vars) < (if (length(second)) 1L else 2L) && !isTRUE(whole)) {
    abort_bad_arg(
      "vars",
      message = paste0(
        "specification {.val ", specification,
        "} needs at least two measurement columns."
      )
    )
  }

  forward <- args[setdiff(names(args), names(structural))]
  list(
    task_id = .mc_cache_key(c(specification, entry$id, scheme)),
    specification = specification,
    estimator = entry$id,
    fun = entry$fun,
    role = entry$role,
    layout = layout,
    domain = entry$domain,
    estimand = .mc_estimand(entry, forward),
    dimensionless = entry$dimensionless,
    point_matrix = point_matrix,
    independent_ci = entry$independent_ci,
    dataset = dataset,
    dataset_key = dataset_key,
    scheme = scheme,
    group = NULL,
    group_label = NULL,
    rows = NULL,
    vars = vars,
    discrete = discrete,
    second = second,
    response = response,
    subject = structural$subject,
    method_col = structural$method,
    time_col = structural$time,
    design_supplied = effective,
    design_consumed = consumed,
    design_unused = unused,
    args = forward,
    structural = structural,
    args_explicit = explicit,
    args_defaults = from_defaults,
    defaults_ignored = defaults_ignored,
    ba_interface = ba_interface,
    status = "pending",
    warnings = character(),
    error = NA_character_,
    n_input = NULL,
    group_id = NULL
  )
}

# Both parts of the identifier are length-prefixed. The resulting identifier
# remains stable across specifications and is also used for seeds.
.mc_task_group <- function(group, template) {
  if (length(group$values)) template$task_id <- paste0(template$task_id, "\037", group$token)
  template$group <- group$values
  template$group_label <- group$label
  template$rows <- group$rows
  template$n_input <- length(group$rows)
  template$group_id <- group$id
  template
}

#' @noRd
.mc_value_token <- function(v) {
  body <- if (length(v) == 1L &&
                (is.numeric(v) || inherits(v, c("Date", "POSIXt", "difftime")))) {
    value <- as.numeric(v)
    sprintf("%a", if (value == 0) 0 else value)
  } else {
    .mc_value_label(v)
  }
  paste0(paste(class(v), collapse = "/"), "=", body)
}

#' @noRd
.mc_estimand <- function(entry, args) {
  if (entry$id != "icc") {
    return(entry$estimand)
  }
  scope <- args$scope
  if (is.null(scope)) {
    return("pairwise_reliability")
  }
  if (identical(scope, "overall")) {
    return("overall_reliability")
  }
  if (identical(scope, "pairwise")) {
    return("pairwise_reliability")
  }
  "reliability"
}

#' @noRd
.mc_ba_interface <- function(entry, vars, data, explicit) {
  if (entry$role != "paired") {
    return(NA_character_)
  }
  original <- if (is.matrix(data)) colnames(data) else names(data)
  # A two-column object passed through unchanged uses ba(data), which returns
  # the matrix class. An explicit pair uses ba(x, y) so the direction is the
  # order of `vars`.
  if (!explicit && !is.null(original) && identical(vars, original)) {
    return("matrix")
  }
  if (length(vars) == 2L) {
    return("vectors")
  }
  "matrix"
}

#' @noRd
.mc_auto_vars <- function(data, protected) {
  if (is.matrix(data)) {
    cols <- colnames(data)
  } else {
    cols <- names(data)[vapply(data, .mc_is_measurement_column, logical(1))]
  }
  if (is.null(cols)) {
    cols <- character()
  }
  setdiff(cols, protected)
}

#' @noRd
.mc_is_measurement_column <- function(col) {
  is.numeric(col) && !inherits(col, c("POSIXt", "Date", "difftime"))
}

# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------

#' @noRd
.mc_run_task <- function(task, data, seed, on_error, cache = NULL) {
  warnings <- character()
  fit <- tryCatch({
    prepared <- .mc_prepare_task(task, data, cache)
    task <- prepared$task
    warnings <- prepared$warnings
    if (!is.null(seed) && is.null(task$args$seed)) {
      set.seed(.mc_task_seed(seed, task$task_id))
    }
    withCallingHandlers(
      prepared$call(),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }, error = identity)
  task$warnings <- warnings
  task$rows <- NULL
  if (inherits(fit, "error")) {
    task$status <- "failed"
    task$error <- conditionMessage(fit)
    if (identical(on_error, "stop")) .mc_task_abort(task, fit)
    fit <- structure(list(message = task$error), class = "matrixCorr_failed_fit")
  } else {
    task$status <- "success"
  }
  list(task = task, fit = fit)
}

#' Fill automatic variables on the group-specific rows and build the call.
#' @noRd
.mc_prepare_task <- function(task, data, cache = NULL) {
  projection <- is.null(task$layout) && length(task$vars) &&
    task$role %in% c("matrix", "paired") && is.null(task$design_supplied$subject) &&
    (identical(class(data), "data.frame") || identical(class(data), c("matrix", "array")))
  slice <- NULL
  if (is.null(task$layout) && !is.null(cache$slices)) {
    columns <- if (projection) unique(c(task$vars, task$second)) else NULL
    slice <- cache$slices[[task$group_id]]
    if (!is.null(slice) && !identical(slice$columns, columns)) {
      slice <- NULL
    } else if (is.null(slice)) {
      # Account for the row slice, projection and validation copies. Wide
      # groups retain the existing one-frame path.
      width <- if (projection) length(columns) else ncol(data)
      cost <- 1024 + (128 + 24 * length(task$rows)) * width
      if (cost <= cache$preparation_budget) {
        slice <- new.env(parent = emptyenv())
        slice$columns <- columns
        if (projection) {
          slice$data <- if (.mc_rows_cover_all(task$rows, nrow(data))) {
            .mc_select_cols(data, columns)
          } else {
            data[task$rows, columns, drop = FALSE]
          }
          slice$frame_key <- .mc_cache_key(c(task$group_id, columns))
          slice$frame <- slice$data
        } else {
          slice$data <- .mc_slice_rows(data, task$rows)
        }
        cache$slices[[task$group_id]] <- slice
        cache$preparation_budget <- cache$preparation_budget - cost
      }
    }
  }
  sliced <- if (is.null(slice)) {
    .mc_prepare_layout(task, .mc_slice_rows(data, task$rows), cache)
  } else {
    slice$data
  }
  task$n_prepared <- nrow(sliced)
  if (!task$dimensionless) {
    variables <- task$layout$vars %||% task$vars
    response <- task$layout$design$response %||% task$response
    units <- function(column) {
      unit <- attr(.mc_column(data, column), "units", exact = TRUE)
      if (is.character(unit) && length(unit) == 1L) unit else NA_character_
    }
    if (!is.null(response) && response %in% names(data) && !is.null(task$method_col)) {
      variables <- .mc_workflow_levels(.mc_column(sliced, task$method_col))
      task$measurement_units <- stats::setNames(rep(units(response), length(variables)), variables)
    } else if (length(variables)) {
      task$measurement_units <- stats::setNames(vapply(variables, units, character(1)), variables)
    }
  }
  warnings <- character()
  vars <- task$vars
  if (!is.null(vars) && (is.null(task$layout) || task$layout$type == "long to wide") &&
      !(projection && !is.null(slice))) {
    .mc_check_columns_exist(sliced, vars, "vars")
  }

  inference <- isTRUE(task$args$ci) || isTRUE(task$args$p_value) || isTRUE(task$args$return_p_value)
  if (identical(task$independent_ci, "argument") && inference ||
        identical(task$independent_ci, "always")) {
    note <- .mc_dependence_warning(task, sliced)
    if (!is.null(note)) {
      warnings <- c(warnings, note)
    }
  }

  if (!is.null(task$method_col) && task$method_col %in% names(sliced)) {
    lev <- .mc_column(sliced, task$method_col)
    if (!is.factor(lev)) {
      lev <- factor(lev)
    }
    task$method_levels <- levels(droplevels(lev))
  }
  entry_role <- task$role
  call <- .mc_build_call(task, sliced, entry_role, vars, slice %||% cache)
  task$call_label <- call$label
  list(task = task, call = call$run, warnings = warnings)
}

#' @noRd
.mc_build_call <- function(task, sliced, role, vars, cache = NULL) {
  group_id <- task$group_id
  if (!is.null(task$layout)) {
    design <- task$layout$design
    group_id <- .mc_cache_key(c(group_id, task$layout$type, names(design),
                                unlist(design, use.names = FALSE)))
  }
  if (role == "matrix" && length(task$second)) {
    frame <- .mc_shared_frame(cache, group_id, sliced, unique(c(vars, task$second)))
    args <- c(
      list(data = .mc_select_cols(frame, vars), y = .mc_select_cols(frame, task$second)),
      task$args
    )
    label <- paste0(task$fun, "(data[, c(", paste(vars, collapse = ", "),
                    ")], y = data[, c(", paste(task$second, collapse = ", "), ")])")
  } else if (role %in% c("matrix", "ratings", "categorical")) {
    frame <- .mc_shared_frame(cache, group_id, sliced, vars)
    label <- if (is.null(vars)) {
      paste0(task$fun, "(data)")
    } else {
      paste0(task$fun, "(data[, c(", paste(vars, collapse = ", "), ")])")
    }
    if (task$point_matrix && is.null(task$layout) && length(vars) &&
        !is.null(cache) && .mc_share_preparation() && prod(dim(frame)) <= 65536L) {
      return(list(run = function() .mc_fit_point_matrix(frame, task$estimator, cache), label = label))
    }
    args <- c(list(data = frame), task$args)
  } else if (role == "mixed") {
    frame <- .mc_shared_frame(cache, group_id, sliced, vars)
    continuous <- setdiff(vars, task$discrete)
    args <- c(
      list(data = .mc_select_cols(frame, continuous), y = .mc_select_cols(frame, task$discrete)),
      task$args
    )
    label <- paste0(task$fun, "(data[, c(", paste(continuous, collapse = ", "),
                    ")], data[, c(", paste(task$discrete, collapse = ", "), ")])")
  } else if (role == "paired") {
    if (identical(task$ba_interface, "vectors")) {
      frame <- .mc_shared_frame(cache, group_id, sliced, vars)
      args <- c(
        list(
          group1 = .mc_column(frame, vars[[1L]]),
          group2 = .mc_column(frame, vars[[2L]])
        ),
        task$args
      )
      label <- paste0("ba(", vars[[1L]], ", ", vars[[2L]], ")")
    } else {
      frame <- .mc_shared_frame(cache, group_id, sliced, vars)
      args <- c(list(group1 = frame), task$args)
      label <- "ba(data)"
    }
  } else if (role == "repeated_wide") {
    args <- c(
      list(data = sliced, response = vars, subject = task$subject),
      task$args
    )
    label <- paste0("rmcorr(response = c(", paste(vars, collapse = ", "), "), subject = ", task$subject, ")")
  } else if (role == "repeated_long") {
    args <- c(list(data = sliced), task$structural, task$args)
    label <- paste0(task$fun, "(data, ", paste(names(task$structural), collapse = ", "), ")")
  } else {
    cli::cli_abort("Unsupported estimator role.", class = "matrixCorr_error")
  }
  fn <- get(task$fun, mode = "function", inherits = TRUE)
  list(run = function() do.call(fn, args), label = label)
}

#' @noRd
.mc_dependence_warning <- function(task, sliced) {
  subject <- task$design_supplied$subject
  if (is.null(subject) || length(subject) != 1L) {
    return(NULL)
  }
  ids <- .mc_column(sliced, subject)
  ids <- ids[!is.na(ids)]
  if (!anyDuplicated(ids)) {
    return(NULL)
  }
  paste0(
    "Specification '", task$specification,
    "' uses ", task$fun,
    " on repeated observations within '", subject,
    "' (group: ", task$group_label,
    "). The estimate is the requested one. Its inference may assume independent observational pairs."
  )
}

#' @noRd
.mc_task_abort <- function(task, error) {
  dataset <- if (is.na(task$dataset)) "(single dataset)" else task$dataset
  cli::cli_abort(
    c(
      "matrixCorr workflow error.",
      "i" = "Specification: {.val {task$specification}}.",
      "i" = "Estimator: {.val {task$estimator}}.",
      "i" = "Dataset: {.val {dataset}}.",
      "i" = "Grouping scheme: {.val {task$scheme}}.",
      "i" = "Group: {task$group_label}.",
      "x" = "Original estimator message: {conditionMessage(error)}"
    ),
    parent = error,
    class = c("matrixCorr_workflow_error", "matrixCorr_error")
  )
}

#' Preparation reuse is local to one `fit_methods()` call and can be turned off.
#' @noRd
.mc_share_preparation <- function() {
  isTRUE(getOption("matrixCorr.share_preparation", TRUE))
}

#' @noRd
.mc_rows_cover_all <- function(rows, n) {
  length(rows) == n && n > 0L &&
    rows[[1L]] == 1 && rows[[n]] == n &&
    !is.unsorted(rows, strictly = TRUE)
}

#' One materialised column selection at a time. A later estimator reuses it
#' only when the group and the columns match. The previous frame is released
#' when the key changes, and the caller releases the last frame at the end.
#' @noRd
.mc_shared_frame <- function(cache, group_id, sliced, vars) {
  if (is.null(vars)) {
    return(sliced)
  }
  if (is.null(cache) || is.null(group_id) || !.mc_share_preparation()) {
    return(.mc_select_cols(sliced, vars))
  }
  key <- .mc_cache_key(c(group_id, vars))
  if (identical(cache$frame_key, key)) {
    return(cache$frame)
  }
  frame <- .mc_select_cols(sliced, vars)
  cache$numeric <- NULL
  cache$frame_key <- key
  cache$frame <- frame
  frame
}

#' Factual description of one dataset. It does not decide whether an
#' estimator may use a row, and it does not record a single `validated` flag.
#' @noRd
.mc_structural_facts <- function(cache, data, dataset_key) {
  token <- if (is.na(dataset_key)) "data" else dataset_key
  key <- paste0("facts\037", .mc_cache_key(token))
  if (!is.null(cache[[key]])) {
    return(cache[[key]])
  }
  facts <- list(
    rows = nrow(data),
    cols = ncol(data),
    names = if (is.matrix(data)) colnames(data) else names(data),
    double_matrix = is.matrix(data) && is.double(data),
    numeric_columns = .mc_auto_vars(data, character()),
    checks = c("dimensions", "column_names", "numeric_columns")
  )
  cache[[key]] <- facts
  facts
}

#' @noRd
.mc_slice_rows <- function(data, rows) {
  # Re-subsetting all rows can change automatic data-frame row names.
  # Preserve the original object when no rows are excluded or reordered.
  if (.mc_rows_cover_all(rows, nrow(data))) {
    return(data)
  }
  if (is.matrix(data)) {
    return(data[rows, , drop = FALSE])
  }
  if (inherits(data, "data.table")) {
    # Pass an evaluated character vector so data.table does not look for a
    # column named by the calling symbol.
    return(data[rows, names(data), with = FALSE])
  }
  data[rows, , drop = FALSE]
}

#' @noRd
.mc_select_cols <- function(data, cols) {
  if (is.matrix(data)) {
    return(data[, cols, drop = FALSE])
  }
  if (inherits(data, "data.table")) {
    return(data[, cols, with = FALSE])
  }
  data[, cols, drop = FALSE]
}

#' @noRd
.mc_task_seed <- function(seed, task_id) {
  raw <- charToRaw(enc2utf8(paste0(seed, "\r", task_id)))
  acc <- 0
  for (b in as.integer(raw)) {
    acc <- (acc * 131 + b) %% 2147483647
  }
  if (!acc) {
    acc <- 1
  }
  as.integer(acc)
}

#' @noRd
.mc_rng_capture <- function(seed) {
  if (is.null(seed)) {
    return(NULL)
  }
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    list(had = TRUE, value = get(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  } else {
    list(had = FALSE)
  }
}

#' @noRd
.mc_rng_restore <- function(rng) {
  if (is.null(rng)) {
    return(invisible(NULL))
  }
  if (isTRUE(rng$had)) {
    assign(".Random.seed", rng$value, envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
  invisible(NULL)
}

#' @noRd
.mc_report_warnings <- function(tasks) {
  flagged <- Filter(function(task) length(task$warnings) > 0L, tasks)
  if (!length(flagged)) {
    return(invisible(NULL))
  }
  messages <- unlist(lapply(flagged, `[[`, "warnings"), use.names = FALSE)
  keys <- sub(" \\(group:.*$", "", messages)
  counts <- table(keys)
  shown_keys <- names(counts)[seq_len(min(8L, length(counts)))]
  shown <- paste0(shown_keys, " [", as.integer(counts[shown_keys]), " task(s)]")
  bullets <- c(
    paste0(
      length(flagged),
      " estimation task(s) produced warnings. summary(fits, type = \"diagnostics\") identifies the tasks."
    ),
    setNames(shown, rep("!", length(shown)))
  )
  unique_msgs <- names(counts)
  if (length(unique_msgs) > length(shown)) {
    bullets <- c(
      bullets,
      "i" = paste0(length(unique_msgs) - length(shown), " further distinct warning(s) are stored on the tasks.")
    )
  }
  cli::cli_warn(bullets)
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Collections
# ---------------------------------------------------------------------------

#' @noRd
.mc_collect_spec <- function(objects, keys, spec) {
  names(objects) <- .mc_fit_names(keys)
  structure(
    objects,
    class = c("matrixCorr_grouped_fit", "list"),
    keys = keys,
    specification = spec
  )
}

#' Names are display labels. Identity lives in the keys, not in the name.
#' @noRd
.mc_fit_names <- function(keys) {
  labels <- paste(keys$grouping, keys$group, sep = ": ")
  if (anyDuplicated(labels)) {
    labels <- make.unique(labels, sep = " #")
  }
  labels
}

#' @noRd
.mc_task_key_frame <- function(tasks, cache = NULL) {
  key <- paste(vapply(tasks, `[[`, 0L, "group_id"), collapse = ",")
  groups <- if (!is.null(cache)) cache[[key]]
  if (is.null(groups)) {
    group_cols <- unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE))
    groups <- stats::setNames(lapply(group_cols, function(col) .mc_group_column(tasks, col)), group_cols)
    if (!is.null(cache)) cache[[key]] <- groups
  }
  structure(c(list(
    task_id = vapply(tasks, `[[`, "", "task_id"),
    grouping = vapply(tasks, `[[`, "", "scheme"),
    group = vapply(tasks, `[[`, "", "group_label"),
    status = vapply(tasks, `[[`, "", "status")
  ), groups), class = "data.frame", row.names = .set_row_names(length(tasks)))
}

#' @noRd
.mc_group_column <- function(tasks, col) {
  values <- lapply(tasks, function(task) {
    if (col %in% names(task$group)) task$group[[col]] else NA
  })
  template <- NULL
  for (value in values) {
    if (!(length(value) == 1L && is.na(value) && !is.factor(value))) {
      template <- value
      break
    }
  }
  if (is.null(template)) {
    return(rep(NA, length(values)))
  }
  out <- vector(mode = typeof(template), length = length(values))
  if (is.factor(template)) {
    levels <- unique(unlist(lapply(values, function(v) {
      if (is.factor(v)) levels(v) else character()
    })))
    return(factor(vapply(values, function(v) {
      if (all(is.na(v))) NA_character_ else as.character(v)
    }, character(1)), levels = levels))
  }
  if (inherits(template, "Date")) {
    out <- as.Date(rep(NA, length(values)))
    for (i in seq_along(values)) {
      if (!all(is.na(values[[i]]))) out[[i]] <- values[[i]]
    }
    return(out)
  }
  if (inherits(template, "POSIXt")) {
    out <- as.POSIXct(rep(NA_real_, length(values)), tz = attr(template, "tzone"))
    for (i in seq_along(values)) {
      if (!all(is.na(values[[i]]))) out[[i]] <- values[[i]]
    }
    return(out)
  }
  for (i in seq_along(values)) {
    if (all(is.na(values[[i]]))) {
      out[[i]] <- NA
    } else {
      out[[i]] <- values[[i]]
    }
  }
  out
}

#' Drop row indexes and closures before the result is stored.
#' @noRd
.mc_task_public <- function(task) {
  task$rows <- NULL
  task$dataset_key <- NULL
  task$structural <- NULL
  task$group_id <- NULL
  task$point_matrix <- NULL
  task
}

#' @noRd
.mc_dataset_overview <- function(registry) {
  data.frame(
    dataset = if (registry$single) NA_character_ else names(registry$objects),
    rows = vapply(registry$objects, nrow, integer(1)),
    cols = vapply(registry$objects, ncol, integer(1)),
    stringsAsFactors = FALSE
  )
}

#' @noRd
.mc_value_equal <- function(column, value) {
  if (length(value) != 1L) {
    abort_bad_arg("group", message = "each group value must have length one.")
  }
  if (is.factor(column) || is.factor(value)) {
    return(as.character(column) == as.character(value))
  }
  column == value
}

# ---------------------------------------------------------------------------
# Print, summary, subset
# ---------------------------------------------------------------------------

#' @noRd
.mc_estimator_label <- function(id) {
  switch(
    id,
    pearson = "Pearson",
    spearman = "Spearman",
    kendall = "Kendall",
    ccc = "CCC",
    ba = "BA",
    rmcorr = "RMcorr",
    icc = "ICC",
    ba_rm = "BA repeated",
    id
  )
}

#' @export
print.matrixCorr_grouped_fit <- function(x, ...) {
  keys <- attr(x, "keys")
  cat("Grouped matrixCorr fits\n")
  cat(sprintf("  Specification: %s\n", attr(x, "specification")$name))
  cat(sprintf("  Tasks:         %d\n", length(x)))
  show <- utils::head(keys, 12L)
  cat(paste(utils::capture.output(print(show, row.names = FALSE)), collapse = "\n"), "\n", sep = "")
  if (nrow(keys) > nrow(show)) {
    cat(sprintf("  ... %d further groups\n", nrow(keys) - nrow(show)))
  }
  invisible(x)
}

#' @export
print.matrixCorr_failed_fit <- function(x, ...) {
  cat("Failed matrixCorr estimation\n")
  cat(x$message, "\n", sep = "")
  invisible(x)
}


#' @noRd
.mc_design_text <- function(design) {
  if (!length(design)) {
    return("")
  }
  paste(names(design), vapply(design, paste, "", collapse = ","), sep = "=", collapse = "; ")
}

#' @noRd
.mc_diagnostic_frame <- function(tasks, object) {
  out <- data.frame(
    name = vapply(tasks, `[[`, "", "specification"),
    estimator = vapply(tasks, `[[`, "", "estimator"),
    dataset = vapply(tasks, function(task) {
      if (is.na(task$dataset)) NA_character_ else task$dataset
    }, character(1)),
    grouping = vapply(tasks, `[[`, "", "scheme"),
    group = vapply(tasks, `[[`, "", "group_label"),
    status = vapply(tasks, `[[`, "", "status"),
    n_warnings = vapply(tasks, function(task) length(task$warnings), integer(1)),
    warnings = vapply(tasks, function(task) paste(task$warnings, collapse = " | "), character(1)),
    error = vapply(tasks, `[[`, "", "error"),
    n_input = vapply(tasks, `[[`, 0L, "n_input"),
    n_prepared = vapply(tasks, function(task) task$n_prepared %||% NA_integer_, integer(1)),
    call = vapply(tasks, function(task) {
      if (is.null(task$call_label)) NA_character_ else task$call_label
    }, character(1)),
    stringsAsFactors = FALSE
  )
  counts <- lapply(tasks, function(task) .mc_task_diagnostics(task, object[[task$specification]]))
  out <- cbind(out, .mc_stack_frames(counts))
  out <- .mc_add_set_labels(out, object)
  for (nm in unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE))) {
    target <- utils::tail(make.unique(c(names(out), nm)), 1L)
    out[[target]] <- .mc_group_column(tasks, nm)
  }
  out
}


#' @export
`[.matrixCorr_fitset` <- function(x, i) {
  tasks <- attr(x, "tasks")
  specs <- attr(x, "specs")
  datasets <- attr(x, "datasets")
  on_error <- attr(x, "on_error")
  seed <- attr(x, "seed")
  y <- unclass(x)[i]
  kept <- names(y)
  structure(
    y,
    class = c("matrixCorr_fitset", "list"),
    tasks = Filter(function(task) task$specification %in% kept, tasks),
    specs = specs[kept],
    datasets = datasets,
    on_error = on_error,
    seed = seed
  )
}

#' @export
`[<-.matrixCorr_fitset` <- function(x, ..., value) {
  .mc_reject_replacement()
}

#' @export
`[[<-.matrixCorr_fitset` <- function(x, ..., value) {
  .mc_reject_replacement()
}

#' @export
`$<-.matrixCorr_fitset` <- function(x, name, value) {
  .mc_reject_replacement()
}

#' @noRd
.mc_reject_replacement <- function() {
  cli::cli_abort(
    c(
      "A workflow result cannot be edited in place.",
      "i" = "Changing one fit would leave its specification and diagnostics behind. Refit with {.fn fit_methods}."
    ),
    class = c("matrixCorr_workflow_config", "matrixCorr_error")
  )
}

#' @export
`[.matrixCorr_grouped_fit` <- function(x, i) {
  keys <- attr(x, "keys")
  if (is.character(i)) {
    pos <- match(i, names(x))
  } else {
    pos <- seq_along(x)[i]
  }
  if (anyNA(pos)) {
    abort_bad_arg("i", message = "does not match the grouped fits.")
  }
  y <- unclass(x)[pos]
  structure(
    y,
    class = class(x),
    keys = keys[pos, , drop = FALSE],
    specification = attr(x, "specification")
  )
}

# ---------------------------------------------------------------------------

#' @noRd
.mc_tidy_task <- function(task, spec_fit) {
  if (!identical(task$status, "success")) {
    return(NULL)
  }
  .mc_tidy_task_fit(task, .mc_fit_for_task(spec_fit, task))
}

.mc_tidy_task_fit <- function(task, fit) {
  if (inherits(fit, "matrixCorr_failed_fit") || is.null(fit)) {
    return(NULL)
  }
  body <- .mc_tidy_native(fit, task)
  body <- .mc_tidy_details(body, fit, task)
  meta <- .mc_tidy_meta(task, nrow(body))
  collisions <- names(body) %in% names(task$group)
  if (any(collisions)) {
    existing <- unique(c(names(body)[!collisions], names(meta)))
    renamed <- make.unique(c(existing, paste0("native.", names(body)[collisions])))
    names(body)[collisions] <- utils::tail(renamed, sum(collisions))
  }
  # Both components already contain one value per estimate.
  records <- unclass(body)
  records[names(meta)] <- meta
  body <- structure(records, row.names = attr(body, "row.names", exact = TRUE),
                    class = "data.frame")
  group_cols <- setdiff(names(meta), c(
    "name", "dataset", "domain", "method", "estimand_scope", "grouping"
  ))
  repeated_ccc <- body$statistic == "ccc" & task$estimator %in% c("agreement_rm_avg", "agreement_rm_visit")
  body$domain[repeated_ccc] <- "concordance"
  body$estimand_scope[repeated_ccc] <- "repeated_concordance"
  has_ci <- is.finite(body$lwr) & is.finite(body$upr)
  body$conf_level <- rep(NA_real_, nrow(body))
  if (any(has_ci)) body$conf_level[has_ci] <- .mc_known_conf_level(fit, task)
  lead <- c(
    "name", "dataset", "domain", "method", "estimand_scope", "statistic",
    "grouping", group_cols, "item1", "item2", "estimate", "lwr", "upr",
    "conf_level", "ci_method", "scale", "measurement_unit", "n_input", "n_prepared",
    "prepared_layout", "n_complete", "n_obs", "n_subjects", "n_raters", "na_method", "sample_scope"
  )
  body[, c(intersect(lead, names(body)), setdiff(names(body), lead)), drop = FALSE]
}

#' Confidence level only when the native object or the resolved arguments state it.
#' @noRd
.mc_known_conf_level <- function(fit, task) {
  for (nm in c("conf.level", "conf_level")) {
    payload <- .mc_fit_field(fit, "ci")
    value <- .mc_fit_field(fit, nm) %||% if (is.list(payload)) payload[[nm]]
    value <- suppressWarnings(as.numeric(value))
    if (length(value) == 1L && is.finite(value)) {
      return(value)
    }
  }
  for (nm in c("conf_level", "conf.level")) {
    if (!is.null(task$args[[nm]])) {
      value <- suppressWarnings(as.numeric(task$args[[nm]]))
      if (length(value) == 1L && is.finite(value)) {
        return(value)
      }
    }
  }
  NA_real_
}

#' @noRd
.mc_fit_for_task <- function(spec_fit, task) {
  if (!inherits(spec_fit, "matrixCorr_grouped_fit")) {
    return(spec_fit)
  }
  keys <- attr(spec_fit, "keys")
  hit <- which(keys$task_id == task$task_id)
  if (length(hit) != 1L) {
    return(NULL)
  }
  spec_fit[[hit]]
}

#' @noRd
.mc_tidy_meta <- function(task, n) {
  frame <- list(
    name = rep(task$specification, n),
    dataset = rep(task$dataset, n),
    domain = rep(task$domain, n),
    method = rep(task$estimator, n),
    estimand_scope = rep(task$estimand, n),
    grouping = rep(task$scheme, n)
  )
  c(frame, lapply(task$group, rep, times = n))
}

#' @noRd
.mc_tidy_native <- function(fit, task) {
  if (inherits(fit, "icc_overall")) {
    return(.mc_tidy_icc_overall(fit))
  }
  if (inherits(fit, c("ba", "ba_matrix", "ba_repeated", "ba_repeated_matrix"))) {
    return(.mc_tidy_ba_native(fit, task))
  }
  if (inherits(fit, c("agreement_rm_avg", "agreement_rm_visit"))) {
    return(.mc_tidy_repeated_agreement(fit, task))
  }
  scalar <- .mc_workflow_rating_value(fit)
  if (!is.null(scalar)) {
    native <- data.frame(
      item1 = NA_character_, item2 = NA_character_, estimate = scalar,
      lwr = fit$lwr.ci, upr = fit$upr.ci, p_value = fit$p_value,
      statistic = fit$statistic, se = fit$se, n_items = fit$n_items
    )
  } else if (inherits(fit, "corr_edge_list")) {
    recorded <- .mc_tidy_sparse_recorded(fit, FALSE, "upper", TRUE)
    native <- .mc_tidy_attach_stored_fields(
      recorded$out, fit, recorded$idx, recorded$dm, recorded$symmetric
    )
  } else {
    native <- tidy(fit)
  }
  if (inherits(fit, "corr_edge_list") && is.data.frame(native) && !ncol(native)) {
    # Native edge tidy uses a zero-column frame when no selected pairs remain.
    # Adapt canonical empty and diagonal-only payloads, leaving invalid mappings
    # to the normal schema error.
    pairs <- .mc_resolve_indexed_pairs(fit)
    if (nrow(pairs) == nrow(fit) && all(is.finite(pairs$i) & pairs$i == pairs$j)) {
      native <- data.frame(item1 = character(), item2 = character(), estimate = numeric())
    }
  }
  if (inherits(fit, "cia_rm")) {
    # The condition labels the rows in summaries and plots. Rows over all
    # methods keep missing pair labels.
    names(native)[names(native) == "time"] <- "scenario"
  }
  out <- .mc_harmonise_tidy(native, task)
  if (inherits(fit, c("ccc_glmm", "ccc_rm_reml")) && is.matrix(fit)) {
    # These native summaries round for printing. Keep the pair labels and
    # ancillary fields, but take the estimate and intervals from storage.
    fields <- if (inherits(fit, "ccc_glmm")) {
      c(estimate = "rho_ccc", lwr = "rho_ccc_lwr.ci", upr = "rho_ccc_upr.ci")
    } else {
      c(estimate = "unrounded")
    }
    for (field in names(fields)) {
      value <- if (fields[[field]] == "unrounded") fit else .mc_fit_field(fit, fields[[field]])
      out[[field]] <- .mc_pair_field(value, out, fit) %||% out[[field]]
    }
  }
  out
}

.mc_tidy_repeated_agreement <- function(fit, task) {
  native <- tidy(fit)
  metrics <- c(ccc = "estimate", bias = "bias", lower_limit = "lower_limit", upper_limit = "upper_limit")
  intervals <- attr(fit, "ci", exact = TRUE)$intervals
  if (inherits(fit, "agreement_rm_visit")) {
    native$visit_schedule <- I(list(fit$visits[c("visit", "weight", "n_pairs")]))
  }
  pieces <- lapply(names(metrics), function(metric) {
    piece <- native[, setdiff(names(native), unname(metrics)), drop = FALSE]
    label <- switch(metric, lower_limit = "loa_lower", upper_limit = "loa_upper", metric)
    piece$statistic <- rep(label, nrow(piece))
    piece$estimate <- native[[metrics[[metric]]]]
    if (metric != "ccc") {
      items <- piece$item1
      piece$item1 <- piece$item2
      piece$item2 <- items
    }
    if (is.data.frame(intervals)) {
      selected <- intervals[intervals$metric == metric, , drop = FALSE]
      rows <- match(seq_len(nrow(piece)), selected$comparison)
      piece$lwr <- selected$lwr[rows]
      piece$upr <- selected$upr[rows]
      piece$se <- selected$se[rows]
    }
    piece
  })
  .mc_harmonise_tidy(do.call(rbind, pieces), task)
}

.mc_workflow_rating_value <- function(fit) {
  if (!is.list(fit)) return(NULL)
  if (inherits(fit, "multirater_kappa")) return(fit$kappa)
  if (inherits(fit, "krippendorff_alpha")) return(fit$alpha)
  if (inherits(fit, "gwet_ac")) return(fit$ac)
  NULL
}

#' @noRd
.mc_tidy_icc_overall <- function(fit) {
  coefs <- fit$coefficients
  selected <- coefs$coefficient == attr(fit, "selected_coefficient", exact = TRUE)
  form <- match(sub("k$", "", coefs$coefficient), c("ICC1", "ICC2", "ICC3"))
  model <- c("oneway", "twoway_random", "twoway_mixed")[form]
  model[selected] <- attr(fit, "model", exact = TRUE)
  out <- data.frame(
    statistic = coefs$coefficient,
    item1 = NA_character_,
    item2 = NA_character_,
    estimate = coefs$estimate,
    lwr = if ("lwr" %in% names(coefs)) coefs$lwr else NA_real_,
    upr = if ("upr" %in% names(coefs)) coefs$upr else NA_real_,
    n_complete = .mc_scalar_attr(fit, "n_complete"),
    n_subjects = .mc_scalar_attr(fit, "n_subjects"),
    test_statistic = coefs$statistic,
    df1 = coefs$df1,
    df2 = coefs$df2,
    p_value = coefs$p_value,
    n_raters = .mc_scalar_attr(fit, "n_raters"),
    model = model,
    type = ifelse(form == 2L, "agreement", "consistency"),
    unit = ifelse(endsWith(coefs$coefficient, "k"), "average", "single"),
    scope = attr(fit, "scope", exact = TRUE),
    selected = selected,
    stringsAsFactors = FALSE
  )
  out
}

#' @noRd
.mc_scalar_attr <- function(fit, nm) {
  value <- attr(fit, nm, exact = TRUE)
  diagnostics <- attr(fit, "diagnostics", exact = TRUE)
  if (is.null(value) && is.list(diagnostics)) {
    value <- diagnostics[[nm]]
  }
  if (is.list(fit) && is.null(value) && !is.null(fit[[nm]])) {
    value <- fit[[nm]]
  }
  if (is.numeric(value) && length(value) == 1L) value else NA_real_
}

#' Native bias and both limits, without the rounding used by summary().
#' @noRd
.mc_ba_components <- function(x) {
  if (inherits(x, "ba_matrix") || inherits(x, "ba_repeated_matrix")) {
    return(.mc_ba_matrix_components(x))
  }
  if (inherits(x, "ba") && .mc_ba_is_linear(x)) {
    cond <- x[["conditional", exact = TRUE]]
    return(data.frame(
      at = cond$at,
      bias = cond$bias,
      loa_lower = cond$loa_low,
      loa_upper = cond$loa_up,
      bias_lwr = cond$bias_lwr,
      bias_upr = cond$bias_upr,
      lo_lwr = cond$lo_lwr,
      lo_upr = cond$lo_upr,
      up_lwr = cond$up_lwr,
      up_upr = cond$up_upr,
      n_obs = .mc_num1(x[["n_obs", exact = TRUE]]),
      stringsAsFactors = FALSE
    ))
  }
  if (is.null(x[["mean.diffs", exact = TRUE]]) ||
        is.null(x[["lower.limit", exact = TRUE]]) ||
        is.null(x[["upper.limit", exact = TRUE]])) {
    abort_bad_arg("x", message = "does not contain Bland-Altman estimates.")
  }
  bias <- .mc_num1(x[["mean.diffs", exact = TRUE]])
  lower <- .mc_num1(x[["lower.limit", exact = TRUE]])
  upper <- .mc_num1(x[["upper.limit", exact = TRUE]])
  lines <- x[["CI.lines", exact = TRUE]] %||% x[["ci", exact = TRUE]]
  pull <- function(nm) {
    if (is.null(lines)) {
      return(NA_real_)
    }
    .mc_num1(lines[[nm]])
  }
  out <- data.frame(
    bias = bias,
    loa_lower = lower,
    loa_upper = upper,
    bias_lwr = pull("mean.diff.ci.lower"),
    bias_upr = pull("mean.diff.ci.upper"),
    lo_lwr = pull("lower.limit.ci.lower"),
    lo_upr = pull("lower.limit.ci.upper"),
    up_lwr = pull("upper.limit.ci.lower"),
    up_upr = pull("upper.limit.ci.upper"),
    n_obs = .mc_num1(x[["n_obs", exact = TRUE]] %||% x[["based.on", exact = TRUE]]),
    stringsAsFactors = FALSE
  )
  out
}

#' @noRd
.mc_ba_matrix_components <- function(x) {
  methods <- x[["methods", exact = TRUE]]
  bias <- x[["bias", exact = TRUE]]
  lower <- x[["loa_lower", exact = TRUE]]
  upper <- x[["loa_upper", exact = TRUE]]
  if (is.null(methods) && is.matrix(bias)) {
    methods <- rownames(bias)
  }
  if (is.null(methods) || is.null(bias) || is.null(lower) || is.null(upper)) {
    abort_bad_arg("x", message = "does not contain Bland-Altman estimates.")
  }
  m <- length(methods)
  if (m < 2L) {
    abort_bad_arg("x", message = "does not contain Bland-Altman estimates.")
  }
  cell <- function(mat, i, j) {
    if (is.null(mat)) {
      return(NA_real_)
    }
    .mc_num1(mat[i, j])
  }
  rows <- vector("list", m * (m - 1L) / 2L)
  k <- 0L
  for (i in seq_len(m - 1L)) {
    for (j in (i + 1L):m) {
      k <- k + 1L
      lo <- cell(lower, i, j)
      up <- cell(upper, i, j)
      rows[[k]] <- data.frame(
        item1 = methods[[i]],
        item2 = methods[[j]],
        bias = cell(bias, i, j),
        loa_lower = lo,
        loa_upper = up,
        bias_lwr = cell(x[["mean_ci_low", exact = TRUE]], i, j),
        bias_upr = cell(x[["mean_ci_high", exact = TRUE]], i, j),
        lo_lwr = cell(x[["loa_lower_ci_low", exact = TRUE]], i, j),
        lo_upr = cell(x[["loa_lower_ci_high", exact = TRUE]], i, j),
        up_lwr = cell(x[["loa_upper_ci_low", exact = TRUE]], i, j),
        up_upr = cell(x[["loa_upper_ci_high", exact = TRUE]], i, j),
        n_obs = cell(x[["n", exact = TRUE]], i, j),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

#' @noRd
.mc_num1 <- function(x) {
  value <- suppressWarnings(as.numeric(x))
  if (!length(value) || all(is.na(value))) {
    return(NA_real_)
  }
  value[[1L]]
}

#' One row per limit, using the native unrounded estimates.
#' Limits are not stored as the interval of the bias.
#' @noRd
.mc_tidy_ba_native <- function(fit, task) {
  comp <- .mc_ba_components(fit)
  pieces <- lapply(seq_len(nrow(comp)), function(i) {
    row <- comp[i, , drop = FALSE]
    item1 <- if ("item1" %in% names(row) && !is.na(row$item1)) {
      as.character(row$item1)
    } else if (length(task$method_levels) >= 2L) {
      task$method_levels[[1L]]
    } else if (length(task$vars)) {
      task$vars[[1L]]
    } else {
      NA_character_
    }
    item2 <- if ("item2" %in% names(row) && !is.na(row$item2)) {
      as.character(row$item2)
    } else if (length(task$method_levels) >= 2L) {
      task$method_levels[[2L]]
    } else if (length(task$vars) >= 2L) {
      task$vars[[2L]]
    } else {
      NA_character_
    }
    if (task$estimator == "ba_rm" || isTRUE(task$args$mode == 2L)) {
      items <- c(item2, item1)
      item1 <- items[[1L]]
      item2 <- items[[2L]]
    }
    piece <- data.frame(
      statistic = c("bias", "loa_lower", "loa_upper"),
      item1 = item1,
      item2 = item2,
      estimate = c(row$bias, row$loa_lower, row$loa_upper),
      lwr = c(row$bias_lwr, row$lo_lwr, row$up_lwr),
      upr = c(row$bias_upr, row$lo_upr, row$up_upr),
      n_complete = row$n_obs,
      n_obs = row$n_obs,
      n_subjects = NA_real_,
      stringsAsFactors = FALSE
    )
    if ("at" %in% names(row)) {
      piece$at <- row$at
    }
    piece
  })
  do.call(rbind, pieces)
}

#' @noRd
.mc_harmonise_tidy <- function(native, task) {
  if (!is.data.frame(native) || !"estimate" %in% names(native) ||
      !is.numeric(native$estimate)) {
    stop(sprintf("Malformed native tidy result for specification '%s' (%s): expected a numeric estimate column.",
                 task$specification, task$estimator), call. = FALSE)
  }
  n <- nrow(native)
  if ("statistic" %in% names(native) && is.numeric(native$statistic)) {
    names(native)[names(native) == "statistic"] <- "test_statistic"
  }
  label <- switch(task$estimator, pearson = "r", spearman = "rho",
                  kendall = "tau", ccc = "ccc", rmcorr = "rmcorr",
                  task$estimator)
  defaults <- list(
    statistic = label,
    item1 = if (length(task$vars)) task$vars[[1L]] else NA_character_,
    item2 = if (length(task$vars) >= 2L) task$vars[[2L]] else NA_character_,
    lwr = NA_real_,
    upr = NA_real_,
    n_complete = NA_real_,
    n_subjects = NA_real_
  )
  for (nm in setdiff(names(defaults), names(native))) {
    native[[nm]] <- rep_len(defaults[[nm]], n)
  }
  for (nm in c("statistic", "item1", "item2")) native[[nm]] <- as.character(native[[nm]])
  keep_first <- c("statistic", "item1", "item2", "estimate", "lwr", "upr", "n_complete", "n_subjects")
  native[, c(keep_first, setdiff(names(native), keep_first)), drop = FALSE]
}

#' @noRd
.mc_stack_frames <- function(pieces) {
  pieces <- Filter(is.data.frame, pieces)
  if (!length(pieces)) {
    return(data.frame())
  }
  names_all <- unique(unlist(lapply(pieces, names), use.names = FALSE))
  core <- c(
    "name", "dataset", "domain", "method", "estimand_scope", "statistic",
    "grouping", "item1", "item2", "estimate", "lwr", "upr",
    "n_complete", "n_subjects"
  )
  names_all <- c(intersect(core, names_all), setdiff(names_all, core))
  sizes <- vapply(pieces, nrow, integer(1))
  records <- lapply(pieces, unclass)
  out <- lapply(names_all, function(nm) .mc_stack_column(records, nm, sizes))
  names(out) <- names_all
  as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)
}

#' @noRd
.mc_stack_column <- function(pieces, nm, sizes) {
  values <- lapply(pieces, `[[`, nm)
  template <- NULL
  for (value in values) {
    if (!is.null(value)) {
      template <- value
      break
    }
  }
  if (is.null(template)) {
    return(rep(NA, sum(sizes)))
  }
  filled <- if (!any(vapply(values, is.null, logical(1)))) values else lapply(seq_along(pieces), function(i) {
    value <- values[[i]]
    if (is.null(value)) {
      return(.mc_rep_na(template, sizes[[i]]))
    }
    value
  })
  if (is.list(template)) return(I(do.call(c, lapply(filled, as.list))))
  .mc_combine_values(filled)
}

#' @noRd
.mc_rep_na <- function(template, n) {
  if (is.list(template)) return(rep(list(NULL), n))
  if (is.factor(template)) {
    return(factor(rep(NA_character_, n), levels = levels(template)))
  }
  if (inherits(template, "Date")) {
    return(as.Date(rep(NA, n)))
  }
  if (inherits(template, "POSIXt")) {
    return(as.POSIXct(rep(NA_real_, n), tz = attr(template, "tzone") %||% "UTC"))
  }
  rep(NA, n)
}

#' @noRd
.mc_combine_values <- function(values) {
  if (!is.list(values)) {
    return(values)
  }
  template <- NULL
  for (value in values) {
    if (is.atomic(value) || is.factor(value)) {
      template <- value
      break
    }
  }
  if (is.null(template)) {
    return(unlist(values, use.names = FALSE))
  }
  if (is.factor(template)) {
    levels <- unique(unlist(lapply(values, function(v) {
      if (is.factor(v)) {
        return(levels(v))
      }
      if (is.null(v)) {
        return(character())
      }
      as.character(v[!is.na(v)])
    }), use.names = FALSE))
    chars <- unlist(lapply(values, function(v) {
      if (is.null(v)) {
        return(character())
      }
      as.character(v)
    }), use.names = FALSE)
    return(factor(chars, levels = levels))
  }
  if (inherits(template, "POSIXt") || inherits(template, "Date")) {
    out <- template[0]
    for (value in values) {
      out <- c(out, value)
    }
    return(out)
  }
  unlist(values, use.names = FALSE)
}


#' Plot a fitted workflow
#'
#' Use a native plot for one selected fit or compare estimates across
#' specifications and groups. Comparative plots facet by statistical domain,
#' scale. Comparisons with up to eight measurement pairs show points and
#' intervals for each pair. Larger selections show the distribution of
#' estimates across pairs within each specification and group. Confidence
#' intervals in the detailed view are pointwise.
#'
#' @param x A fitted workflow.
#' @param name,estimator,domain,dataset,grouping Selectors as in
#'   [summary.matrixCorr_fitset()].
#' @param group Named list of grouping values. Native plots require a single fit.
#' @param type One of `"native"`, `"estimates"` or `"agreement"`. The latter
#'   displays bias and both limits of agreement, each with its own interval
#'   when available. Overall ICC plots display only the requested coefficient.
#' @param ... Arguments forwarded to the native plot.
#' @return A comparative ggplot or the result of the native plot method.
#' @export
plot.matrixCorr_fitset <- function(x,
                                   name = NULL,
                                   estimator = NULL,
                                   domain = NULL,
                                   dataset = NULL,
                                   grouping = NULL,
                                   group = NULL,
                                   type = c("native", "estimates", "agreement"),
                                   ...) {
  type <- match.arg(type)
  tasks <- .mc_select_tasks(x, name, estimator, domain, dataset, grouping)
  if (type == "native") {
    name <- unique(vapply(tasks, `[[`, "", "specification"))
    if (length(name) != 1L) {
      abort_bad_arg("name", message = "must identify one specification for a native plot.")
    }
    fit <- extract_fit(x, name = name, grouping = grouping, group = group)
    if (inherits(fit, "matrixCorr_grouped_fit")) {
      abort_bad_arg("group", message = "select one group when plotting the native fitted object.")
    }
    return(plot(fit, ...))
  }

  group_names <- unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE))
  if (!is.null(group)) {
    if (!is.list(group) || !length(group) || is.null(names(group)) ||
        any(!names(group) %in% group_names) || any(lengths(group) != 1L)) {
      abort_bad_arg("group", message = "must be a named list of single grouping values.")
    }
    tasks <- Filter(function(task) {
      all(names(group) %in% names(task$group)) && all(vapply(names(group), function(nm) {
        .mc_value_equal(task$group[[nm]], group[[nm]])
      }, logical(1)))
    }, tasks)
    if (!length(tasks)) abort_bad_arg("group", message = "no task matches these grouping values.")
  }
  if (type == "agreement") {
    tasks <- Filter(function(task) task$estimator %in%
      c("ba", "ba_rm", "agreement_rm_avg", "agreement_rm_visit"), tasks)
  }
  table <- .mc_tidy_selection_table(x, tasks)
  table$.group_columns <- I(attr(table, "group_applicable", exact = TRUE))
  if ("selected" %in% names(table)) table <- table[!table$selected %in% FALSE, , drop = FALSE]
  if (type == "agreement") table <- table[table$scale == "measurement difference", , drop = FALSE]
  failed <- sum(vapply(tasks, function(task) task$status == "failed", logical(1)))
  if (!nrow(table) || !any(is.finite(table$estimate))) {
    abort_bad_arg("type", message = "no defined estimates match this selection. See summary(fits, type = 'diagnostics').")
  }
  .mc_plot_estimates(table, failed)
}

.mc_plot_estimates <- function(table, failed) {
  dimensional <- table$scale == "measurement difference"
  pair <- ifelse(is.na(table$item1), table$panel,
    paste0(table$item1, ifelse(dimensional, " \u2212 ", ifelse(table$directional, " \u2192 ", " / ")), table$item2))
  pair[is.na(pair)] <- "Overall"
  unit <- ifelse(is.na(table$measurement_unit), "measurement units", table$measurement_unit)
  scale <- ifelse(dimensional, paste0("Difference (", unit, ")"), table$scale)
  raw <- table$scale == "raw HSIC"
  scale[raw] <- paste(scale[raw], table$kernel[raw], table$bandwidth[raw], table$estimator[raw], sep = " / ")
  detail <- vapply(table$estimand_scope, .mc_estimand_phrase, character(1))
  detail[table$estimand_scope == "pooled_association" & table$grouping != "ungrouped"] <- "Group-specific association"
  detail <- paste0(detail, ifelse(scale == "coefficient", "", paste0("\n", scale)))
  context <- ifelse(is.na(table$dataset), "", paste0(table$dataset, " / "))
  schedule <- table$scenario %||% rep(NA_character_, nrow(table))
  missing <- is.na(schedule)
  if ("schedule" %in% names(table)) schedule[missing] <- table$schedule[missing]

  statistic <- vapply(table$statistic, .mc_statistic_label, character(1))
  label <- ifelse(dimensional, paste(table$name, statistic, sep = " / "), table$name)
  group_axis <- lapply(seq_len(nrow(table)), function(i) {
    cols <- table$.group_columns[[i]]
    if (!length(cols)) return(list(value = label[i], stratum = ""))
    values <- vapply(cols, function(col) .mc_fmt_identifier(table[[col]][i]), character(1))
    last <- length(cols)
    stratum <- if (last > 1L) paste(paste(cols[-last], values[-last], sep = "="), collapse = ", ") else ""
    list(value = values[last], stratum = stratum)
  })
  axis <- vapply(group_axis, `[[`, "", "value")
  stratum <- vapply(group_axis, `[[`, "", "stratum")
  grouped <- lengths(table$.group_columns) > 0L
  scheme <- ifelse(grouped, paste0(context, table$grouping, "\n"), context)
  base_panel <- paste0(scheme, detail, ifelse(is.na(schedule), "", paste0("\n", schedule)))
  # Keep units and comparison orientation in the detail view. For a wide
  # selection the points show the spread across pairs on the original scale.
  pair_count <- vapply(split(pair, base_panel), function(x) length(unique(x)), integer(1))
  overview <- any(pair_count > 8L)
  panel <- if (overview) base_panel else paste0(base_panel, "\n", pair)
  table$.facet <- factor(panel, levels = unique(panel))

  panel_names <- split(table$name, table$.facet)
  single_method <- lengths(lapply(panel_names, unique))[as.character(table$.facet)] == 1L
  series <- ifelse(dimensional & single_method, statistic, label)
  series[nzchar(stratum)] <- ifelse(single_method[nzchar(stratum)], stratum[nzchar(stratum)],
                                   paste(series[nzchar(stratum)], stratum[nzchar(stratum)], sep = " / "))
  table$.series <- factor(series, levels = unique(series))
  table$.axis <- factor(axis, levels = rev(unique(axis)))
  has_ci <- is.finite(table$lwr) & is.finite(table$upr)
  levels <- sort(unique(table$conf_level[has_ci & is.finite(table$conf_level)]))
  intervals <- if (!overview && any(has_ci)) {
    levels <- if (length(levels)) paste(vapply(levels, .mc_fmt_conf_level, ""), collapse = ", ") else ""
    paste0("Pointwise confidence intervals", if (nzchar(levels)) paste0(" (", levels, ")"), ".")
  }
  caption <- paste(c(
    intervals,
    if (overview) "Each point is one measurement pair. tidy() returns the pair labels and intervals.",
    if (failed) sprintf("%d failed task(s). See the diagnostic summary.", failed)
  ), collapse = " ")

  dodge <- ggplot2::position_dodge(width = 0.55, preserve = "single")
  sections <- nlevels(table$.facet)
  panel_series <- lengths(lapply(split(series, table$.facet), unique))
  legend_values <- unique(series[grouped & panel_series[as.character(table$.facet)] > 1L])
  display_legend <- length(legend_values) > 0L
  palette <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#70465E")
  colours <- if (length(legend_values) <= length(palette)) {
    values <- stats::setNames(rep("#41536A", nlevels(table$.series)), levels(table$.series))
    values[legend_values] <- palette[seq_along(legend_values)]
    ggplot2::scale_colour_manual(values = values, breaks = legend_values)
  } else {
    ggplot2::scale_colour_viridis_d(end = 0.85, breaks = legend_values)
  }
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = .axis, y = estimate, colour = .series))
  if (!overview && any(has_ci)) {
    plot <- plot + ggplot2::geom_linerange(
      ggplot2::aes(ymin = lwr, ymax = upr), position = dodge,
      linewidth = 0.65, na.rm = TRUE, show.legend = FALSE
    )
  }
  plot +
    ggplot2::geom_point(position = dodge, size = if (overview) 1.4 else 2.3,
      alpha = if (overview) 0.45 else 1, na.rm = TRUE, show.legend = display_legend) +
    ggplot2::facet_wrap(ggplot2::vars(.facet), scales = "free", ncol = min(2L, sections)) +
    ggplot2::coord_flip() +
    colours +
    ggplot2::labs(x = NULL, y = "Estimate", colour = NULL, caption = caption) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = if (display_legend) "bottom" else "none",
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey92"),
      panel.spacing = grid::unit(1.25, "lines"),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, lineheight = 1.1),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "grey35")
    )
}
