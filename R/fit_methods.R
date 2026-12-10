# Orchestration for method_spec(). Estimation stays in the native functions.

#' Fit several matrixCorr estimators on one protocol.
#'
#' `fit_methods()` binds data to a statistical protocol, expands grouping
#' schemes into estimation tasks, and calls the existing estimators. It does
#' not implement a second estimation engine, and it does not reshape, adjust,
#' or rank the results.
#'
#' @param data A data frame or numeric matrix, or a named list of those.
#'   A grouped data frame is rejected: ungroup it and set `group_by` if
#'   stratification is intended. Datasets in a list are never merged.
#' @param methods Estimators to fit. A character vector uses each estimator's
#'   own defaults. A named list of argument lists uses the list names as the
#'   specification names and, unless `estimator` is set inside a list, as the
#'   estimator names. A named list of [method_spec()] objects uses the list
#'   names as the specification names.
#' @param vars Measurement columns shared by the protocol, in the order the
#'   estimators should see them. A specification can replace them with its own
#'   `vars`. When both are `NULL`, numeric columns are used, except columns
#'   named by `design` or by the grouping scheme of that task. A numeric
#'   column is not assumed to be a measurement once it has been declared as a
#'   design or grouping column.
#' @param design Shared column roles. Supported roles are `subject`, `time`,
#'   `method`, and `response`. A specification can replace individual roles.
#'   A role is forwarded only when that estimator uses it. Supplying `subject`
#'   does not turn a Pearson correlation into a repeated-measures correlation,
#'   and supplying `time` does not adjust an estimator for time.
#' @param group_by Shared stratification. `NULL` fits each specification once,
#'   on all rows. A character vector is one joint scheme. A named list is one
#'   scheme per element; `character(0)` in that list is an ungrouped scheme.
#'   These are separate analyses, not an adjustment for the grouping columns.
#' @param defaults Arguments forwarded to every estimator that declares them.
#'   An explicit specification argument wins. A default the estimator does not
#'   declare is recorded and is not an error. An unknown default, one that no
#'   supported estimator declares, is an error.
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
#' Estimator arguments: specification, then `defaults`, then the estimator.
#' Measurement columns: specification `vars`, then workflow `vars`, then the
#' numeric columns that are not design or grouping columns. For `rmcorr()` and
#' `ba_rm()`, an explicit `response` argument and `design$response` compete
#' with `vars`; two different selections are an error.
#' Grouping: specification, then workflow, then one ungrouped fit. `NULL` on a
#' specification inherits. `character(0)` on a specification disables grouping.
#' Design: an explicit estimator argument, then the specification design, then
#' the workflow design. The same role may not name two different columns.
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
#' interval assumes independent pairs keeps that interval and records a
#' warning. A task that has one row per subject does not get that warning.
#' Group-specific intervals are not simultaneous intervals.
#'
#' ## Bland-Altman direction
#'
#' `vars` of length two calls `ba(x, y)` with that order, so the differences
#' are first minus second when `mode = 1`. Three or more columns call the
#' matrix method. To call the matrix method on a two-column object, pass that
#' object and leave `vars` unset.
#'
#' ## What this does not do
#'
#' A single correlation, or one estimator split by a single column, may be
#' clearer as a direct call or as a grouped summary outside the package.
#' The workflow is for several estimands, several data structures, or a
#' protocol that should be repeated. It does not select estimators, adjust
#' for covariates, reshape between wide and long data, or combine estimands
#' into a score.
#'
#' @return A `matrixCorr_fitset`. Each specification is either the original
#'   estimator object or, when that specification has more than one task, a
#'   `matrixCorr_grouped_fit`. Provenance is stored on the object and printed
#'   by [summary()]. [tidy()] stacks the estimates. [estimate()] and [ci()]
#'   return the native extractions. [plot()] dispatches to the native plot
#'   unless `type = "estimates"`.
#'
#' @seealso [method_spec()], [extract_fit()]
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
  specs <- .mc_normalise_methods(methods)
  workflow_schemes <- .mc_grouping_schemes(group_by)
  if (is.null(workflow_schemes)) {
    workflow_schemes <- list(ungrouped = character())
  }

  tasks <- .mc_expand_tasks(
    specs = specs,
    registry = registry,
    vars = vars,
    design = design,
    workflow_schemes = workflow_schemes,
    defaults = defaults
  )

  rng <- .mc_rng_capture(seed)
  on.exit(.mc_rng_restore(rng), add = TRUE)

  fits <- vector("list", length(specs))
  names(fits) <- names(specs)
  by_spec <- split(seq_along(tasks), vapply(tasks, `[[`, "", "specification"))
  # split() sorts names. Put them back in specification order.
  by_spec <- by_spec[names(specs)]

  for (nm in names(specs)) {
    idx <- by_spec[[nm]]
    objects <- vector("list", length(idx))
    for (j in seq_along(idx)) {
      task <- tasks[[idx[[j]]]]
      outcome <- .mc_run_task(
        task = task,
        data = registry$objects[[task$dataset_key]],
        seed = seed,
        on_error = on_error
      )
      tasks[[idx[[j]]]] <- outcome$task
      objects[[j]] <- outcome$fit
    }
    keys <- .mc_task_key_frame(tasks[idx])
    fits[[nm]] <- .mc_collect_spec(objects, keys, specs[[nm]])
  }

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
      keep <- keep & .mc_value_equal(keys[[nm]], group[[nm]])
    }
  }
  if (!any(keep)) {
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
  known <- unique(unlist(lapply(.mc_workflow_registry(), .mc_estimator_formals), use.names = FALSE))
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
        abs(seed - round(seed)) > 0) {
    abort_bad_arg("seed", message = "must be a single finite integer, or NULL.")
  }
  as.integer(seed)
}

#' @noRd
.mc_expand_tasks <- function(specs, registry, vars, design, workflow_schemes, defaults) {
  cache <- new.env(parent = emptyenv())
  tasks <- list()
  for (nm in names(specs)) {
    spec <- specs[[nm]]
    entry <- .mc_workflow_registry()[[spec$estimator]]
    data_name <- .mc_resolve_dataset_name(spec, registry)
    data <- registry$objects[[if (registry$single) "data" else spec$dataset]]
    supplied <- .mc_design_for_dataset(spec, design, data, entry)
    resolved_args <- .mc_merge_defaults(spec$args, defaults, entry)
    schemes <- .mc_grouping_schemes(spec$group_by)
    if (is.null(schemes)) {
      schemes <- workflow_schemes
    }
    .mc_check_columns_exist(data, unlist(schemes, use.names = FALSE), "group_by")
    for (scheme in names(schemes)) {
      cols <- schemes[[scheme]]
      measurements <- .mc_resolve_measurements(
        spec = spec,
        entry = entry,
        method_design = spec$design,
        workflow_design = design,
        workflow_vars = vars,
        group_cols = cols,
        data = data,
        args = resolved_args$args
      )
      groups <- .mc_cached_groups(cache, data, data_name, cols)
      interface <- .mc_ba_interface(
        entry = entry,
        vars = measurements$vars,
        data = data,
        explicit = measurements$explicit
      )
      for (group in groups) {
        tasks[[length(tasks) + 1L]] <- .mc_new_task(
          specification = nm,
          entry = entry,
          dataset = data_name,
          dataset_key = if (registry$single) "data" else spec$dataset,
          scheme = scheme,
          group = group,
          vars = measurements$vars,
          response = measurements$response,
          supplied = supplied,
          method_design = spec$design,
          args = resolved_args$args,
          explicit = names(spec$args),
          from_defaults = resolved_args$applied,
          defaults_ignored = resolved_args$ignored,
          ba_interface = interface,
          whole = isTRUE(measurements$whole)
        )
      }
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
    needed <- role %in% names(entry$consumes) || role %in% method_roles ||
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
  for (nm in names(defaults)) {
    if (nm %in% names(args)) {
      next
    }
    if (nm %in% allowed) {
      extra[[nm]] <- defaults[[nm]]
      applied <- c(applied, nm)
    } else {
      ignored <- c(ignored, nm)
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
                                     workflow_vars, group_cols, data, args) {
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
          "} needs one {.val response} column for {.fn ba_rm}."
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
    protected <- unique(c(
      group_cols,
      unlist(.mc_merge_design(method_design, workflow_design), use.names = FALSE)
    ))
    chosen <- .mc_auto_vars(data, protected)
    if (length(chosen) < 2L) {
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
  .mc_reject_measurement_overlap(
    chosen, group_cols, .mc_design_without_response(method_design, workflow_design), spec$estimator
  )
  list(vars = chosen, response = NULL, explicit = explicit, whole = FALSE)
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
  key <- paste(c(if (is.na(data_name)) "data" else data_name, cols), collapse = "\r")
  if (!nzchar(key)) {
    key <- "data"
  }
  # The cache key must differ for different dataset objects that share a name
  # only within one fit_methods() call, where names are unique.
  if (is.null(cache[[key]])) {
    cache[[key]] <- .mc_group_rows(data, cols)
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

#' Factors keep level order. Everything else keeps first appearance.
#' @noRd
.mc_group_factor <- function(v) {
  if (is.factor(v)) {
    observed <- intersect(levels(v), as.character(v))
    return(factor(as.character(v), levels = observed))
  }
  factor(as.character(v), levels = unique(as.character(v)))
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
.mc_new_task <- function(specification, entry, dataset, dataset_key, scheme, group,
                         vars, response, supplied, method_design, args, explicit,
                         from_defaults, defaults_ignored, ba_interface, whole = FALSE) {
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
  if (entry$role %in% c("matrix", "ratings", "paired") && length(vars) < 2L && !isTRUE(whole)) {
    abort_bad_arg(
      "vars",
      message = paste0(
        "specification {.val ", specification,
        "} needs at least two columns for {.fn ba}."
      )
    )
  }

  forward <- args[setdiff(names(args), names(structural))]
  group_values <- group$values
  task_id <- paste(
    c(specification, entry$id, scheme, vapply(group_values, .mc_value_token, character(1))),
    collapse = "\037"
  )
  list(
    task_id = task_id,
    specification = specification,
    estimator = entry$id,
    fun = entry$fun,
    domain = entry$domain,
    estimand = .mc_estimand(entry, forward),
    dimensionless = entry$dimensionless,
    independent_ci = entry$independent_ci,
    dataset = dataset,
    dataset_key = dataset_key,
    scheme = scheme,
    group = group_values,
    group_label = group$label,
    rows = group$rows,
    vars = vars,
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
    n_input = length(group$rows)
  )
}

#' @noRd
.mc_value_token <- function(v) {
  paste0(paste(class(v), collapse = "/"), "=", .mc_value_label(v))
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
.mc_run_task <- function(task, data, seed, on_error) {
  prepared <- .mc_prepare_task(task, data)
  task <- prepared$task
  if (!is.null(seed) && is.null(task$args$seed)) {
    set.seed(.mc_task_seed(seed, task$task_id))
  }
  box <- new.env(parent = emptyenv())
  box$warnings <- character()
  fit <- tryCatch(
    withCallingHandlers(
      prepared$call(),
      warning = function(w) {
        box$warnings <- c(box$warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
  task$warnings <- c(prepared$warnings, box$warnings)
  if (inherits(fit, "error")) {
    task$status <- "failed"
    task$error <- conditionMessage(fit)
    if (identical(on_error, "stop")) {
      .mc_task_abort(task, fit)
    }
    failed <- structure(
      list(message = conditionMessage(fit)),
      class = "matrixCorr_failed_fit"
    )
    task$rows <- NULL
    return(list(task = task, fit = failed))
  }
  task$status <- "success"
  task$rows <- NULL
  task$sample <- .mc_sample_note(fit)
  list(task = task, fit = fit)
}

#' Fill automatic variables on the group-specific rows and build the call.
#' @noRd
.mc_prepare_task <- function(task, data) {
  sliced <- .mc_slice_rows(data, task$rows)
  warnings <- character()
  vars <- task$vars
  if (!is.null(vars)) {
    .mc_check_columns_exist(sliced, vars, "vars")
  }

  if (identical(task$independent_ci, "argument") && isTRUE(task$args$ci) ||
        identical(task$independent_ci, "always")) {
    note <- .mc_dependence_warning(task, sliced)
    if (!is.null(note)) {
      warnings <- c(warnings, note)
    }
  }

  entry_role <- .mc_workflow_registry()[[task$estimator]]$role
  call <- .mc_build_call(task, sliced, entry_role, vars)
  task$call_label <- call$label
  list(task = task, call = call$run, warnings = warnings)
}

#' @noRd
.mc_build_call <- function(task, sliced, role, vars) {
  fn <- get(task$fun, mode = "function", inherits = TRUE)
  if (role %in% c("matrix", "ratings")) {
    frame <- if (is.null(vars)) sliced else .mc_select_cols(sliced, vars)
    args <- c(list(data = frame), task$args)
    label <- if (is.null(vars)) {
      paste0(task$fun, "(data)")
    } else {
      paste0(task$fun, "(data[, c(", paste(sprintf("%s", vars), collapse = ", "), ")])")
    }
  } else if (role == "paired") {
    if (identical(task$ba_interface, "vectors")) {
      args <- c(
        list(
          group1 = .mc_column(sliced, vars[[1L]]),
          group2 = .mc_column(sliced, vars[[2L]])
        ),
        task$args
      )
      label <- paste0("ba(", vars[[1L]], ", ", vars[[2L]], ")")
    } else {
      frame <- if (is.null(vars)) sliced else .mc_select_cols(sliced, vars)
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
    args <- c(
      list(
        data = sliced,
        response = task$structural$response,
        subject = task$structural$subject,
        method = task$structural$method,
        time = task$structural$time
      ),
      task$args
    )
    label <- "ba_rm(data, response, subject, method, time)"
  } else {
    cli::cli_abort("Unsupported estimator role.", class = "matrixCorr_error")
  }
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
    "). The estimate is the requested one. Its interval may assume independent observational pairs."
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

#' @noRd
.mc_slice_rows <- function(data, rows) {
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
.mc_sample_note <- function(fit) {
  note <- list()
  for (nm in c("n_obs", "n_complete", "n_subjects", "n_raters")) {
    value <- if (is.list(fit)) fit[[nm]] else NULL
    if (is.null(value)) {
      value <- attr(fit, nm, exact = TRUE)
    }
    diagnostics <- attr(fit, "diagnostics", exact = TRUE)
    if (is.null(value) && is.list(diagnostics)) {
      value <- diagnostics[[nm]]
    }
    if (is.numeric(value) && length(value) == 1L) {
      note[[nm]] <- value
    }
  }
  note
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
      " estimation task(s) produced warnings. summary() identifies the tasks."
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
  if (length(objects) == 1L) {
    return(objects[[1L]])
  }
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
.mc_task_key_frame <- function(tasks) {
  group_cols <- unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE))
  frame <- data.frame(
    task_id = vapply(tasks, `[[`, "", "task_id"),
    grouping = vapply(tasks, `[[`, "", "scheme"),
    group = vapply(tasks, `[[`, "", "group_label"),
    status = vapply(tasks, `[[`, "", "status"),
    stringsAsFactors = FALSE
  )
  for (col in group_cols) {
    frame[[col]] <- .mc_group_column(tasks, col)
  }
  frame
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

#' @export
print.matrixCorr_fitset <- function(x, ...) {
  tasks <- attr(x, "tasks")
  status <- vapply(tasks, `[[`, "", "status")
  warned <- vapply(tasks, function(task) length(task$warnings) > 0L, logical(1))
  schemes <- unique(paste(vapply(tasks, `[[`, "", "specification"),
                          vapply(tasks, `[[`, "", "scheme"), sep = "\r"))
  datasets <- attr(x, "datasets")
  cat("matrixCorr statistical workflow\n\n")
  cat(sprintf("Datasets:              %d\n", nrow(datasets)))
  cat(sprintf("Specifications:        %d\n", length(x)))
  cat(sprintf("Grouping schemes:      %d\n", length(schemes)))
  cat(sprintf("Estimation tasks:      %d\n\n", length(tasks)))
  cat(sprintf("Successful:            %d\n", sum(status == "success")))
  cat(sprintf("  of which warnings:   %d\n", sum(status == "success" & warned)))
  cat(sprintf("Failed:                %d\n\n", sum(status == "failed")))
  cat(sprintf("%-18s %-12s %s\n", "Specification", "Estimator", "Grouping"))
  for (nm in names(x)) {
    mine <- Filter(function(task) identical(task$specification, nm), tasks)
    label <- .mc_estimator_label(mine[[1L]]$estimator)
    groups <- paste(unique(vapply(mine, `[[`, "", "scheme")), collapse = ", ")
    cat(sprintf("%-18s %-12s %s\n", nm, label, groups))
  }
  invisible(x)
}

#' @noRd
.mc_estimator_label <- function(id) {
  switch(
    id,
    pearson = "Pearson",
    spearman = "Spearman",
    kendall = "Kendall",
    ccc = "CCC",
    ba = "BA",
    rmcorr = "rmcorr",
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

#' @export
summary.matrixCorr_fitset <- function(object, ...) {
  tasks <- attr(object, "tasks")
  rows <- lapply(names(object), function(nm) {
    mine <- Filter(function(task) identical(task$specification, nm), tasks)
    first <- mine[[1L]]
    warned <- sum(vapply(mine, function(task) length(task$warnings) > 0L, logical(1)))
    data.frame(
      name = nm,
      estimator = first$estimator,
      domain = first$domain,
      estimand_scope = first$estimand,
      dataset = if (is.na(first$dataset)) NA_character_ else first$dataset,
      vars = paste(unique(unlist(lapply(mine, `[[`, "vars"))), collapse = ", "),
      design_used = .mc_design_text(first$design_consumed),
      design_unused = .mc_design_text(first$design_unused),
      grouping = paste(unique(vapply(mine, `[[`, "", "scheme")), collapse = ", "),
      n_tasks = length(mine),
      n_success = sum(vapply(mine, function(task) task$status == "success", logical(1))),
      n_warnings = warned,
      n_failed = sum(vapply(mine, function(task) task$status == "failed", logical(1))),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  diagnostics <- .mc_diagnostic_frame(tasks)
  structure(
    out,
    class = c("summary.matrixCorr_fitset", "data.frame"),
    diagnostics = diagnostics
  )
}

#' @noRd
.mc_design_text <- function(design) {
  if (!length(design)) {
    return("")
  }
  paste(names(design), vapply(design, paste, "", collapse = ","), sep = "=", collapse = "; ")
}

#' @noRd
.mc_diagnostic_frame <- function(tasks) {
  data.frame(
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
    call = vapply(tasks, function(task) {
      if (is.null(task$call_label)) NA_character_ else task$call_label
    }, character(1)),
    stringsAsFactors = FALSE
  )
}

#' @export
print.summary.matrixCorr_fitset <- function(x, ...) {
  cat("matrixCorr workflow summary\n\n")
  show <- x
  class(show) <- "data.frame"
  print(show, row.names = FALSE)
  diagnostics <- attr(x, "diagnostics", exact = TRUE)
  if (is.data.frame(diagnostics) && nrow(diagnostics) > 0L) {
  keep <- diagnostics$status != "success" | diagnostics$n_warnings > 0L
  keep[is.na(keep)] <- FALSE
  failed <- diagnostics[keep, , drop = FALSE]
  if (nrow(failed) > 0L) {
    cat("\nTasks with warnings or failures\n")
    keep <- failed[, c("name", "grouping", "group", "status", "n_warnings", "error"), drop = FALSE]
    print(utils::head(keep, 20L), row.names = FALSE)
    if (nrow(failed) > 20L) {
      cat(sprintf("... %d further tasks\n", nrow(failed) - 20L))
    }
  }
  }
  cat(
    "\nGrouping fits each estimator inside the named strata. ",
    "It does not adjust for those columns.\n",
    "A time-specific correlation is not a repeated-measures correlation.\n",
    "Intervals are estimator-specific and are not simultaneous across groups.\n",
    sep = ""
  )
  invisible(x)
}

#' @export
`[.summary.matrixCorr_fitset` <- function(x, i, j, drop = FALSE) {
  class(x) <- "data.frame"
  attr(x, "diagnostics") <- NULL
  if (missing(i) && missing(j)) {
    return(x)
  }
  if (missing(j)) {
    return(x[i, , drop = drop])
  }
  if (missing(i)) {
    return(x[, j, drop = drop])
  }
  x[i, j, drop = drop]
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
# Extraction
# ---------------------------------------------------------------------------

#' @export
tidy.matrixCorr_fitset <- function(x,
                                   name = NULL,
                                   grouping = NULL,
                                   max_rows = NULL,
                                   ...) {
  tasks <- attr(x, "tasks")
  if (!is.null(name)) {
    tasks <- Filter(function(task) task$specification %in% name, tasks)
  }
  if (!is.null(grouping)) {
    tasks <- Filter(function(task) task$scheme %in% grouping, tasks)
  }
  if (!length(tasks)) {
    abort_bad_arg("name", message = "does not match a specification in this workflow.")
  }
  pieces <- lapply(tasks, function(task) {
    .mc_tidy_task(task, x[[task$specification]])
  })
  out <- .mc_stack_frames(pieces)
  attr(out, "grouping_na") <- "not_applicable"
  if (!is.null(max_rows)) {
    if (!is.numeric(max_rows) || length(max_rows) != 1L || max_rows < 1) {
      abort_bad_arg("max_rows", message = "must be a single positive number.")
    }
    max_rows <- as.integer(max_rows)
    if (nrow(out) > max_rows) {
      omitted <- nrow(out) - max_rows
      out <- out[seq_len(max_rows), , drop = FALSE]
      attr(out, "truncated") <- TRUE
      attr(out, "omitted_rows") <- omitted
      cli::cli_warn(c(
        "tidy() returned the first {max_rows} row(s).",
        "i" = "{omitted} further row(s) were omitted because {.arg max_rows} was set."
      ))
    }
  }
  out
}

#' @noRd
.mc_tidy_task <- function(task, spec_fit) {
  if (!identical(task$status, "success")) {
    return(NULL)
  }
  fit <- .mc_fit_for_task(spec_fit, task)
  if (inherits(fit, "matrixCorr_failed_fit") || is.null(fit)) {
    return(NULL)
  }
  body <- .mc_tidy_native(fit, task)
  if (!nrow(body)) {
    return(NULL)
  }
  meta <- .mc_tidy_meta(task, nrow(body))
  for (nm in names(meta)) {
    body[[nm]] <- meta[[nm]]
  }
  group_cols <- setdiff(names(meta), c(
    "name", "dataset", "domain", "method", "estimand_scope", "grouping"
  ))
  lead <- c(
    "name", "dataset", "domain", "method", "estimand_scope", "statistic",
    "grouping", group_cols, "item1", "item2", "estimate", "lwr", "upr",
    "n_complete", "n_subjects"
  )
  body[, c(intersect(lead, names(body)), setdiff(names(body), lead)), drop = FALSE]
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
  frame <- data.frame(
    name = rep(task$specification, n),
    dataset = rep(task$dataset, n),
    domain = rep(task$domain, n),
    method = rep(task$estimator, n),
    estimand_scope = rep(task$estimand, n),
    grouping = rep(task$scheme, n),
    stringsAsFactors = FALSE
  )
  for (nm in names(task$group)) {
    frame[[nm]] <- rep(task$group[[nm]], n)
  }
  frame
}

#' @noRd
.mc_tidy_native <- function(fit, task) {
  if (inherits(fit, "icc_overall")) {
    return(.mc_tidy_icc_overall(fit))
  }
  if (inherits(fit, c("ba", "ba_matrix", "ba_repeated", "ba_repeated_matrix"))) {
    native <- tidy(fit)
    return(.mc_reshape_ba(native, task))
  }
  native <- tidy(fit)
  .mc_harmonise_tidy(native, task)
}

#' @noRd
.mc_tidy_icc_overall <- function(fit) {
  coefs <- fit$coefficients
  selected <- attr(fit, "selected_coefficient", exact = TRUE)
  out <- data.frame(
    statistic = coefs$coefficient,
    item1 = NA_character_,
    item2 = NA_character_,
    estimate = coefs$estimate,
    lwr = if ("lwr" %in% names(coefs)) coefs$lwr else NA_real_,
    upr = if ("upr" %in% names(coefs)) coefs$upr else NA_real_,
    n_complete = NA_real_,
    n_subjects = .mc_scalar_attr(fit, "n_subjects"),
    n_raters = .mc_scalar_attr(fit, "n_raters"),
    model = attr(fit, "model", exact = TRUE),
    type = attr(fit, "type", exact = TRUE),
    unit = attr(fit, "unit", exact = TRUE),
    scope = attr(fit, "scope", exact = TRUE),
    selected = coefs$coefficient == selected,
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

#' One row per limit. Limits are not stored as the interval of the bias.
#' @noRd
.mc_reshape_ba <- function(native, task) {
  pieces <- lapply(seq_len(nrow(native)), function(i) {
    row <- native[i, , drop = FALSE]
    item1 <- if ("item1" %in% names(row)) row$item1 else task$vars[[1L]]
    item2 <- if ("item2" %in% names(row)) row$item2 else task$vars[[2L]]
    n_obs <- if ("n_obs" %in% names(row)) row$n_obs else NA_real_
    data.frame(
      statistic = c("bias", "loa_lower", "loa_upper"),
      item1 = item1,
      item2 = item2,
      estimate = c(row$bias, row$loa_low, row$loa_up),
      lwr = c(
        if ("bias_lwr" %in% names(row)) row$bias_lwr else NA_real_,
        if ("lo_lwr" %in% names(row)) row$lo_lwr else NA_real_,
        if ("up_lwr" %in% names(row)) row$up_lwr else NA_real_
      ),
      upr = c(
        if ("bias_upr" %in% names(row)) row$bias_upr else NA_real_,
        if ("lo_upr" %in% names(row)) row$lo_upr else NA_real_,
        if ("up_upr" %in% names(row)) row$up_upr else NA_real_
      ),
      n_complete = n_obs,
      n_subjects = NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pieces)
}

#' @noRd
.mc_harmonise_tidy <- function(native, task) {
  if (!is.data.frame(native)) {
    native <- as.data.frame(native, stringsAsFactors = FALSE)
  }
  if ("statistic" %in% names(native) && is.numeric(native$statistic)) {
    names(native)[names(native) == "statistic"] <- "test_statistic"
  }
  if (!"statistic" %in% names(native)) {
    native$statistic <- switch(
      task$estimator,
      pearson = "r",
      spearman = "rho",
      kendall = "tau",
      ccc = "ccc",
      rmcorr = "rmcorr",
      task$estimator
    )
  }
  if (!"item1" %in% names(native)) {
    native$item1 <- if (length(task$vars)) task$vars[[1L]] else NA_character_
  }
  if (!"item2" %in% names(native)) {
    native$item2 <- if (length(task$vars) >= 2L) task$vars[[2L]] else NA_character_
  }
  if (!"lwr" %in% names(native)) native$lwr <- NA_real_
  if (!"upr" %in% names(native)) native$upr <- NA_real_
  if (!"n_complete" %in% names(native)) {
    native$n_complete <- if ("n_obs" %in% names(native)) native$n_obs else NA_real_
  }
  if (!"n_subjects" %in% names(native)) native$n_subjects <- NA_real_
  keep_first <- c("statistic", "item1", "item2", "estimate", "lwr", "upr", "n_complete", "n_subjects")
  rest <- setdiff(names(native), keep_first)
  native[, c(keep_first, rest), drop = FALSE]
}

#' @noRd
.mc_stack_frames <- function(pieces) {
  pieces <- Filter(function(piece) is.data.frame(piece) && nrow(piece) > 0L, pieces)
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
  out <- lapply(names_all, function(nm) .mc_stack_column(pieces, nm))
  names(out) <- names_all
  as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)
}

#' @noRd
.mc_stack_column <- function(pieces, nm) {
  values <- lapply(pieces, function(piece) {
    if (nm %in% names(piece)) piece[[nm]] else NULL
  })
  template <- NULL
  for (value in values) {
    if (!is.null(value)) {
      template <- value
      break
    }
  }
  if (is.null(template)) {
    return(rep(NA, sum(vapply(pieces, nrow, integer(1)))))
  }
  filled <- lapply(seq_along(pieces), function(i) {
    value <- values[[i]]
    n <- nrow(pieces[[i]])
    if (is.null(value)) {
      return(.mc_rep_na(template, n))
    }
    value
  })
  .mc_combine_values(filled)
}

#' @noRd
.mc_rep_na <- function(template, n) {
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
      if (is.factor(v)) levels(v) else character()
    }), use.names = FALSE))
    chars <- unlist(lapply(values, function(v) {
      if (is.factor(v)) as.character(v) else rep(NA_character_, length(v))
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

#' @noRd
.mc_map_spec <- function(fit, fn) {
  if (inherits(fit, "matrixCorr_failed_fit")) {
    return(NULL)
  }
  if (inherits(fit, "matrixCorr_grouped_fit")) {
    out <- lapply(fit, fn)
    names(out) <- names(fit)
    return(out)
  }
  fn(fit)
}

#' @export
estimate.matrixCorr_fitset <- function(x, ...) {
  lapply(x, function(fit) {
    .mc_map_spec(fit, function(object) {
      extracted <- tryCatch(estimate(object), error = function(e) NULL)
      if (!is.null(extracted)) {
        return(extracted)
      }
      if (is.list(object) && !is.null(object$estimate)) {
        return(object$estimate)
      }
      object
    })
  })
}

#' @export
ci.matrixCorr_fitset <- function(x, ...) {
  lapply(x, function(fit) {
    .mc_map_spec(fit, function(object) {
      extracted <- tryCatch(ci(object), error = function(e) NULL)
      if (!is.null(extracted)) {
        return(extracted)
      }
      native <- tryCatch(tidy(object), error = function(e) NULL)
      if (is.data.frame(native) && all(c("lwr", "upr") %in% names(native))) {
        keep <- intersect(c("item1", "item2", "estimate", "lwr", "upr"), names(native))
        return(native[, keep, drop = FALSE])
      }
      NULL
    })
  })
}

#' @export
plot.matrixCorr_fitset <- function(x,
                                   name = NULL,
                                   grouping = NULL,
                                   group = NULL,
                                   type = c("native", "estimates"),
                                   ...) {
  type <- match.arg(type)
  if (!is.character(name) || length(name) != 1L) {
    abort_bad_arg("name", message = "must name one specification.")
  }
  if (identical(type, "native")) {
    fit <- extract_fit(x, name = name, grouping = grouping, group = group)
    if (inherits(fit, "matrixCorr_grouped_fit")) {
      abort_bad_arg(
        "group",
        message = "select one group when plotting the native fitted object."
      )
    }
    return(plot(fit, ...))
  }
  table <- tidy(x, name = name, grouping = grouping)
  if (!is.null(group)) {
    for (nm in names(group)) {
      if (!nm %in% names(table)) {
        abort_bad_arg("group", message = paste0("column {.val ", nm, "} is not in the tidy result."))
      }
      table <- table[.mc_value_equal(table[[nm]], group[[nm]]), , drop = FALSE]
    }
  }
  table <- table[table$estimand_scope %in% c(
    "pooled_association", "within_subject_association", "concordance",
    "pairwise_reliability", "overall_reliability", "reliability"
  ), , drop = FALSE]
  if (!nrow(table)) {
    abort_bad_arg(
      "type",
      message = "found no dimensionless estimates. Plot agreement with {.code type = \"native\"}."
    )
  }
  table$pair <- ifelse(
    is.na(table$item1),
    as.character(table$statistic),
    paste(table$item1, table$item2, sep = " - ")
  )
  axis <- .mc_estimate_axis(table, grouping)
  table$.axis <- axis$values
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = .axis, y = estimate)) +
    ggplot2::geom_point(na.rm = TRUE)
  if (any(is.finite(table$lwr) & is.finite(table$upr))) {
    plot <- plot + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lwr, ymax = upr),
      width = 0.15,
      na.rm = TRUE
    )
  }
  if (isTRUE(axis$connect)) {
    plot <- plot + ggplot2::geom_line(
      ggplot2::aes(group = pair),
      na.rm = TRUE
    )
  }
  plot +
    ggplot2::facet_wrap(ggplot2::vars(pair), scales = "free_y") +
    ggplot2::labs(
      x = axis$label,
      y = "Estimate",
      title = name,
      subtitle = "Intervals are estimator-specific, not simultaneous."
    )
}

#' @noRd
.mc_estimate_axis <- function(table, grouping) {
  group_cols <- setdiff(
    names(table),
    c(.mc_tidy_reserved(), "pair", ".axis")
  )
  # Grouping columns are those that are not part of the core schema and are
  # not entirely missing for this selection.
  candidates <- group_cols[vapply(group_cols, function(nm) {
    !all(is.na(table[[nm]]))
  }, logical(1))]
  if (length(candidates) == 1L &&
        (is.numeric(table[[candidates]]) || is.ordered(table[[candidates]]) ||
           inherits(table[[candidates]], c("Date", "POSIXt")))) {
    return(list(values = table[[candidates]], label = candidates, connect = TRUE))
  }
  if (length(candidates)) {
    labels <- do.call(paste, c(table[candidates], list(sep = ", ")))
  } else {
    labels <- table$grouping
  }
  list(values = labels, label = if (length(candidates)) paste(candidates, collapse = ", ") else "grouping", connect = FALSE)
}
