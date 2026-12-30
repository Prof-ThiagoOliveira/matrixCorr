# Turns anything the package returns into one record for each thing the viewer
# can show. There is no Shiny code here, so it can be tested on its own.

# A named list of records. `spec` is the value of the first picker, `group`
# that of the second (NA when the result is not grouped), `info` the parsed
# square matrix (NULL when there is none), `code` the R expression that returns
# the object, and `views` says which tabs apply.
.mc_view_items <- function(x, obj_name = "x") {
  # The order matters, because a workflow and a grouped fit are also lists.
  if (inherits(x, "matrixCorr_fitset")) {
    items <- lapply(attr(x, "tasks"), function(task) {
      group <- if (length(task$group)) {
        sprintf("%s: %s", task$scheme, task$group_label)
      } else {
        NA_character_
      }
      code <- .mc_view_deparse(.mc_view_call(obj_name, x, task), task$group)
      .mc_view_item(.mc_task_fit(x, task), task$specification, group, task, code)
    })
  } else if (inherits(x, "matrixCorr_grouped_fit")) {
    items <- lapply(names(x), function(group) {
      .mc_view_item(x[[group]], "default", group,
                    code = sprintf("%s[[%s]]", obj_name, .mc_view_quote(group)))
    })
  } else if (.mc_view_is_list(x)) {
    items <- .mc_view_list_items(x, obj_name)
  } else {
    items <- list(.mc_view_item(x, "default"))
  }
  keys <- make.unique(vapply(items, `[[`, "", "key"), sep = " ")
  items <- Map(function(item, key) {
    item$key <- key
    if (!is.null(item$info)) item$info$name <- key
    item
  }, unname(items), keys)
  stats::setNames(items, keys)
}

# An unclassed list of results. A list that is itself one result, such as a
# list holding `est` or `pcor`, is not.
.mc_view_is_list <- function(x) {
  is.list(x) && !is.data.frame(x) &&
    (is.null(oldClass(x)) || identical(oldClass(x), "list")) &&
    inherits(try(.mc_parse_corr_object(x, "default"), silent = TRUE), "try-error")
}

.mc_view_list_items <- function(x, obj_name) {
  if (!length(x)) return(list())
  labels <- .mc_list_labels(x, "Matrix")
  given <- names(x) %||% rep("", length(x))
  items <- list()
  skipped <- character()
  for (i in seq_along(x)) {
    # Index by position when the name is missing or repeated.
    by_name <- !is.na(given[[i]]) && nzchar(given[[i]]) && sum(given == given[[i]], na.rm = TRUE) == 1L
    code <- sprintf("%s[[%s]]", obj_name, if (by_name) .mc_view_quote(given[[i]]) else i)
    found <- tryCatch(.mc_view_items(x[[i]], code), error = function(e) e)
    if (inherits(found, "error")) {
      message <- trimws(gsub("\\s+", " ", conditionMessage(found)))
      skipped <- c(skipped, sprintf("%s (%s)", labels[[i]], message))
      next
    }
    for (item in found) {
      # Single results inside the list have no code of their own yet.
      item$code <- item$code %||% code
      item$spec <- if (identical(item$spec, "default")) labels[[i]] else paste(labels[[i]], item$spec)
      item$key <- .mc_view_key(item$spec, item$group)
      items <- c(items, list(item))
    }
  }
  if (length(items) && length(skipped)) {
    cli::cli_warn(c("The viewer skipped {length(skipped)} element{?s} of {.arg x}:",
                    stats::setNames(.mc_literal(skipped), rep("*", length(skipped)))))
  }
  items
}

.mc_view_key <- function(spec, group) {
  if (is.na(group)) spec else sprintf("%s [%s]", spec, group)
}

.mc_view_quote <- function(v) paste0("\"", gsub("([\"\\\\])", "\\\\\\1", v), "\"")

# A fitted result has a tidy() method. Raw data and plain matrices do not count.
.mc_view_is_result <- function(fit) {
  if (class(fit)[[1L]] %in% c("data.frame", "tbl_df", "data.table", "list")) return(FALSE)
  .mc_view_has_method("tidy", fit)
}

.mc_view_has_method <- function(generic, fit) {
  any(vapply(class(fit), function(cl) {
    !is.null(utils::getS3method(generic, cl, optional = TRUE))
  }, logical(1)))
}

# The square matrix behind a result. It fails with the reason when there is none.
.mc_view_matrix <- function(fit, label) {
  if (inherits(fit, "rmcorr_matrix")) {
    # Without stored data there are no pair plots, but the matrix still shows.
    info <- tryCatch(.mc_parse_rmcorr_object(fit, label), error = function(e) NULL)
    if (!is.null(info)) return(info)
  }
  info <- .mc_parse_corr_object(fit, label)
  if (nrow(info$matrix) < 2L) .mc_abort("A matrix view needs at least two variables.")
  info
}

.mc_view_item <- function(fit, spec, group = NA_character_, task = NULL, code = NULL) {
  key <- .mc_view_key(spec, group)
  failed <- inherits(fit, "matrixCorr_failed_fit")
  info <- NULL
  if (!failed) {
    info <- tryCatch(.mc_view_matrix(fit, key), error = function(e) e)
    if (inherits(info, "error")) {
      # Something that is neither a matrix nor a result reports why.
      if (is.null(task) && !.mc_view_is_result(fit)) rlang::cnd_signal(info)
      info <- NULL
    }
  }
  has_plot <- !failed && is.null(info) && .mc_view_has_method("plot", fit)
  # A single repeated-measures pair can be drawn only if it kept its data.
  if (has_plot && inherits(fit, "rmcorr")) {
    has_plot <- !is.null(.mc_rmcorr_pair_plot_payload(fit))
  }
  list(
    key = key, spec = spec, group = group, fit = fit, task = task, info = info, code = code,
    views = c(
      message = failed,
      heatmap = !is.null(info),
      # Plain matrices are already listed pair by pair in the Pairs tab.
      estimates = !failed && (!is.null(task) || is.null(info)),
      pair_plot = !is.null(info[["source_data"]]),
      plot = has_plot
    )
  )
}

# The tabs that apply to one record.
.mc_view_tabs <- function(item, workflow, n_matrices) {
  v <- item$views
  c(
    if (workflow) "Overview",
    if (v[["heatmap"]]) c("Heatmap", "Pairs", "Distribution"),
    if (v[["heatmap"]] && n_matrices > 1L) "Compare",
    if (v[["estimates"]]) "Estimates",
    if (v[["pair_plot"]]) "Pair Plot",
    if (v[["plot"]]) "Plot",
    if (v[["message"]]) "Status",
    if (!v[["message"]]) "Code"
  )
}

# A call to extract_fit() that returns the native object of one task.
.mc_view_call <- function(obj_name, x, task) {
  out <- list(as.name("extract_fit"), str2lang(obj_name), task$specification)
  if (inherits(x[[task$specification]], "matrixCorr_grouped_fit")) {
    out$grouping <- task$scheme
    if (length(task$group)) {
      values <- lapply(task$group, function(v) {
        if (is.factor(v)) as.character(v)
        else if (inherits(v, "Date")) call("as.Date", format(v))
        else v
      })
      out$group <- as.call(c(as.name("list"), values))
    }
  }
  as.call(out)
}

# Fifteen digits read well but do not identify every number, such as 1/3.
.mc_view_deparse <- function(call, group) {
  rounded <- vapply(group, function(v) {
    is.double(v) && !identical(as.numeric(format(as.numeric(v), digits = 15)), as.numeric(v))
  }, logical(1))
  control <- c("keepNA", "keepInteger", "niceNames", "showAttributes", if (any(rounded)) "digits17")
  paste(deparse(call, control = control), collapse = "\n")
}

# The rows of `data` that a record was fitted to, or NULL when they are not there.
.mc_view_data <- function(data, task) {
  if (is.null(data) || is.null(task)) return(data)
  if (!is.data.frame(data)) {
    data <- data[[if (is.na(task$dataset)) 1L else task$dataset]]
  }
  for (column in names(task$group)) {
    if (!column %in% names(data)) return(NULL)
    data <- data[data[[column]] %in% task$group[[column]], , drop = FALSE]
  }
  data
}

# Every estimate of one record, however many there are.
.mc_view_estimates <- function(x, item) {
  if (is.null(item$task)) {
    fit <- item$fit
    tbl <- as.data.frame(tidy(fit))
    # tidy() gives the bias and limits of an agreement fit as columns. List
    # them as rows, as in a workflow.
    if (any(c("bias", "lower_limit") %in% names(tbl))) {
      task <- list(estimator = class(fit)[[1L]], vars = c(tbl$item1[1L], tbl$item2[1L]))
      tbl <- as.data.frame(.mc_tidy_native(fit, task))
    }
    return(tbl)
  }
  as.data.frame(.mc_tidy_selection_table(x, list(item$task), warn_failed = FALSE))
}

# The part of an estimate table that a page can hold.
.mc_view_estimate_table <- function(tbl, n = 100L) {
  if (nrow(tbl) > n) {
    tbl <- tbl[utils::head(order(-abs(tbl$estimate)), n), , drop = FALSE]
  }
  columns <- intersect(c("item1", "item2", "time", "scenario", "at", "statistic",
                         "estimate", "lwr", "upr",
                         "p_value", "n_complete", "n_obs"), names(tbl))
  tbl <- tbl[columns]
  if (identical(as.numeric(tbl$n_obs), as.numeric(tbl$n_complete))) tbl$n_obs <- NULL
  if (!is.null(tbl$statistic)) {
    tbl$statistic <- vapply(as.character(tbl$statistic), .mc_statistic_label, character(1))
  }
  .mc_view_labels(.mc_view_counts(tbl[vapply(tbl, function(v) !all(is.na(v)), logical(1))]))
}

# Column headings, with the words that the Pairs tab uses.
.mc_view_labels <- function(tbl) {
  labels <- c(
    item1 = "Variable 1", item2 = "Variable 2", time = "Condition", scenario = "Condition",
    at = "At mean", statistic = "Statistic", estimate = "Estimate",
    lwr = "Lower", upr = "Upper", p_value = "P-value", n_complete = "N", n_obs = "Observations",
    name = "Name", estimator = "Estimator", dataset = "Dataset", grouping = "Grouping",
    group = "Group", status = "Status", n_estimated = "Estimated", n_estimands = "Requested",
    n_warnings = "Warnings"
  )
  names(tbl) <- unname(labels[names(tbl)])
  tbl
}

# Counts are stored as doubles and would otherwise print with decimals.
.mc_view_counts <- function(tbl) {
  counts <- startsWith(names(tbl), "n_")
  tbl[counts] <- lapply(tbl[counts], as.integer)
  tbl
}

# One row for each task of a workflow.
.mc_view_overview <- function(x) {
  tbl <- as.data.frame(suppressWarnings(summary(x, type = "diagnostics")))
  columns <- intersect(c("name", "estimator", "dataset", "grouping", "group", "status",
                         "n_estimated", "n_estimands", "n_warnings"), names(tbl))
  tbl <- tbl[columns]
  keep <- vapply(tbl, function(v) !all(is.na(v) | v %in% c("", "ungrouped", "all")), logical(1))
  if (!any(tbl$n_warnings > 0, na.rm = TRUE)) keep <- setdiff(keep, "n_warnings")
  .mc_view_labels(.mc_view_counts(tbl[keep]))
}

# One line for each failed task.
.mc_view_failures <- function(x) {
  failed <- Filter(function(task) identical(task$status, "failed"), attr(x, "tasks"))
  vapply(failed, function(task) {
    label <- .mc_view_key(task$specification, if (length(task$group)) task$group_label else NA)
    sprintf("%s failed. %s", label, trimws(gsub("\\s+", " ", task$error)))
  }, "")
}

# Pixels that keep the rows of a forest legible. Other figures use a fixed height.
.mc_view_figure_height <- function(figure) {
  rows <- NROW(attr(figure$data, "keys"))
  if (!rows) 640L else as.integer(min(max(420L, 170L + 19L * rows), 6000L))
}
