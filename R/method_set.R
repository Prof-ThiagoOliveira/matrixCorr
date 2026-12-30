#' Share settings across a subset of a protocol
#'
#' Use `method_set()` when several estimates use the same table, columns,
#' grouping or inference settings. Pass a set directly to [fit_methods()]
#' or mix sets and individual specifications in a list.
#'
#' @param methods Estimator names, or a list of named estimators,
#'   [method_spec()] objects or argument lists as in [fit_methods()].
#'   Names label the individual fits. Use different names when repeating
#'   an estimator. Sets cannot contain other sets.
#' @param dataset Name of the input table when fitting a list of datasets.
#'   Omit for a single data frame or matrix.
#' @param vars Measurement columns in the order the estimators should use.
#' @param design Named list of column roles, merged one role at a time.
#' @param group_by Grouping columns or named grouping schemes. Use
#'   `character(0)` to turn off inherited grouping.
#' @param defaults Named list of estimator arguments. As in [fit_methods()],
#'   unsupported defaults are recorded in the design summary.
#'
#' @details A method overrides its set, which overrides [fit_methods()].
#'   The most specific `vars` and `group_by` replace the whole selection.
#'   Design roles and estimator defaults are inherited by name. An explicit
#'   argument to [method_spec()] must be supported by that estimator.
#'
#'   Set names label the design summary. Results stay in declaration order
#'   and use the individual names, so [extract_fit()] works the same way
#'   with or without sets. These names must be unique across the protocol.
#'
#' @return A `matrixCorr_method_set` containing specifications and shared
#'   settings. No observations are read and no models are fitted.
#' @seealso [method_spec()], [fit_methods()], [extract_fit()]
#' @examples
#' by_species <- method_set(
#'   c("pearson", "spearman"),
#'   group_by = "Species", defaults = list(ci = TRUE)
#' )
#' protocol <- list(within = by_species, pooled = method_spec("pearson"))
#' fits <- fit_methods(iris, protocol, vars = c("Sepal.Length", "Petal.Length"))
#' summary(fits)
#' summary(fits, type = "design")
#' extract_fit(fits, "pearson", group = list(Species = "setosa"))
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(fits)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
method_set <- function(methods, dataset = NULL, vars = NULL, design = NULL,
                       group_by = NULL, defaults = NULL) {
  if (.mc_is_method_set(methods) ||
      (is.list(methods) && any(vapply(methods, .mc_is_method_set, logical(1))))) {
    abort_bad_arg("methods", message = "cannot nest sets. Put them side by side in a list.")
  }
  if (is.character(methods) && !is.null(names(methods))) {
    labels <- names(methods)
    unnamed <- !is.na(labels) & !nzchar(labels)
    labels[unnamed] <- methods[unnamed]
    methods <- stats::setNames(as.list(unname(methods)), labels)
  }
  specs <- .mc_normalise_methods(methods)
  .mc_validate_dataset_name(dataset)
  .mc_grouping_schemes(group_by)
  .mc_reject_group_name_collisions(group_by)
  structure(
    list(methods = specs, dataset = dataset, vars = .mc_validate_vars(vars),
         design = .mc_design_list(design), group_by = group_by,
         defaults = .mc_validate_defaults(defaults)),
    class = "matrixCorr_method_set"
  )
}

.mc_is_method_set <- function(x) inherits(x, "matrixCorr_method_set")

#' @export
print.matrixCorr_method_set <- function(x, ...) {
  cat("matrixCorr method set\n")
  if (!is.null(x$dataset)) cat("  Dataset: ", x$dataset, "\n", sep = "")
  if (!is.null(x$vars)) cat("  Variables: ", paste(x$vars, collapse = ", "), "\n", sep = "")
  if (!is.null(x$group_by)) cat("  Grouping: ", .mc_grouping_label(x$group_by), "\n", sep = "")
  if (length(x$design)) cat("  Design: ", .mc_design_text(x$design), "\n", sep = "")
  if (length(x$defaults)) cat("  Defaults: ", paste(names(x$defaults), collapse = ", "), "\n", sep = "")
  for (nm in names(x$methods)) {
    cat("  ", nm, ": ", x$methods[[nm]]$estimator, "\n", sep = "")
  }
  invisible(x)
}

# Preserve individual names for task IDs, random streams and extraction.
.mc_expand_method_sets <- function(methods) {
  if (.mc_is_method_set(methods)) methods <- list(methods)
  if (!is.list(methods) || is.data.frame(methods) || inherits(methods, "matrixCorr_spec") ||
      !any(vapply(methods, .mc_is_method_set, logical(1)))) return(methods)

  pieces <- lapply(seq_along(methods), function(i) {
    set <- methods[[i]]
    if (!.mc_is_method_set(set)) return(methods[i])
    label <- names(methods)[i] %||% ""
    if (is.na(label)) abort_bad_arg("methods", message = "set names cannot be missing.")
    lapply(set$methods, function(spec) {
      spec$dataset <- spec$dataset %||% set$dataset
      spec$group_by <- spec$group_by %||% set$group_by
      spec$set <- list(name = label, vars = set$vars, design = set$design,
                       defaults = set$defaults)
      spec
    })
  })
  do.call(c, pieces)
}

# Resolve roles before checking the columns of the selected dataset. A lower
# level may name a column that only exists on the original dataset.
.mc_set_settings <- function(spec, entry, vars, design, defaults, data) {
  set <- spec$set
  shared <- .mc_merge_design(set$design, design)
  args <- set$defaults
  roles <- entry$consumes
  if (entry$role == "repeated_wide") roles["response"] <- "response"

  # A role may be given as a native argument or as a design column.
  # Do not let a less specific argument override a more specific column.
  for (role in names(roles)) {
    key <- roles[[role]]
    member <- spec$args[[key]] %||% spec$design[[role]]
    value <- args[[key]] %||% set$design[[role]]
    if (!is.null(member)) {
      shared[[role]] <- member
      args[[key]] <- defaults[[key]] <- NULL
    } else if (!is.null(value)) {
      if (!is.null(args[[key]]) && !is.null(set$design[[role]]) &&
          !identical(args[[key]], set$design[[role]])) {
        abort_bad_arg("design", message = "conflicting set columns for {.val {role}}.")
      }
      shared[[role]] <- value
      defaults[[key]] <- NULL
    }
  }

  # In long data a vector of method levels selects methods, not a response.
  # In wide data multiple measurements may need to be stacked before fitting.
  if ("response" %in% names(roles)) {
    selected <- spec$vars %||% set$vars %||% vars
    if (entry$role == "repeated_long") {
      shared$method <- shared$method %||% defaults$method
      shared$response <- shared$response %||% defaults$response
    }
    columns <- colnames(data)
    select_methods <- length(selected) > 1L && !all(selected %in% columns) &&
      length(shared$method) == 1L && shared$method %in% columns &&
      length(shared$response) == 1L && shared$response %in% columns
    if (select_methods && entry$role == "repeated_wide") {
      .mc_check_columns_exist(data, shared$time, "design")
    }
    if (!select_methods) {
      own <- spec$args$response %||% spec$design$response
      common <- args$response %||% set$design$response
      if (!is.null(spec$vars) || !is.null(own)) {
        common <- own
        args$response <- defaults$response <- NULL
        vars <- set$vars <- NULL
      } else if (!is.null(set$vars) || !is.null(common)) {
        if (!is.null(set$vars) && !is.null(common) && !identical(set$vars, common)) {
          abort_bad_arg("vars", message = "conflicts with the response selected in this method set.")
        }
        defaults$response <- NULL
        vars <- NULL
      }
      if (!is.null(spec$vars) || !is.null(set$vars) || !is.null(common)) {
        shared$response <- common
        if (entry$role == "repeated_long" && length(selected) == 1L) {
          shared$response <- common %||% selected
        }
      }
    }
  }
  list(vars = set$vars %||% vars, design = shared,
       defaults = c(args, defaults[setdiff(names(defaults), names(args))]))
}

.mc_add_set_labels <- function(out, object) {
  specs <- attr(object, "specs")
  sets <- vapply(out$name, function(nm) specs[[nm]]$set$name %||% "", "")
  if (any(nzchar(sets))) out$method_set <- unname(sets)
  out
}
