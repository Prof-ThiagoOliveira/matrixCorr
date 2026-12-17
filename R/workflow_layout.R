# Resolve representation changes using explicit design columns. The data are
# converted after groups have been sliced, and only for the task that needs it.
.mc_measurement_layout <- function(spec, entry, supplied, args, data, vars, groups) {
  selection <- spec$vars %||% vars
  for (role in names(entry$consumes)) {
    value <- args[[entry$consumes[[role]]]]
    if (!is.null(value) && is.null(spec$design[[role]])) supplied[[role]] <- value
  }
  roles <- c("subject", "time", "method", "response")
  have <- if (is.matrix(data)) colnames(data) else names(data)
  # One response column cannot hold both numeric and discrete measurements.
  is_long <- all(roles %in% names(supplied)) && length(supplied$response) == 1L &&
    entry$role != "mixed"
  if (is_long && entry$role != "repeated_long" &&
      is.null(args$response) && (is.null(selection) || !all(selection %in% have))) {
    protected <- unique(c(unlist(supplied, use.names = FALSE), groups))
    if (is.null(selection) && entry$role != "repeated_wide" &&
        length(.mc_auto_vars(data, protected)) >= 2L) return(NULL)
    for (role in roles) .mc_check_columns_exist(data, supplied[[role]], "design")
    observed <- .mc_workflow_levels(.mc_column(data, supplied$method))
    chosen <- selection %||% observed
    if (length(chosen) < 2L || any(!chosen %in% observed)) {
      abort_bad_arg("vars", message = "must select at least two observed method levels for long-to-wide preparation.")
    }
    if (any(chosen %in% protected)) {
      abort_bad_arg("vars", message = "a method level conflicts with a design or grouping column.")
    }
    return(list(type = "long to wide", vars = chosen, design = supplied))
  }
  if (entry$role != "repeated_long") return(NULL)

  has_long_roles <- !is.null(supplied$method) && length(supplied$response) == 1L
  if (has_long_roles && !is.null(selection) && !all(selection %in% have)) {
    observed <- .mc_workflow_levels(.mc_column(data, supplied$method))
    if (length(selection) < 2L || any(!selection %in% observed)) {
      abort_bad_arg("vars", message = "must select at least two observed method levels.")
    }
    return(list(type = "select long methods", vars = selection, design = supplied))
  }
  if (has_long_roles || !is.null(supplied$method) || !is.null(supplied$response) ||
      is.null(supplied$subject) || is.null(supplied$time)) return(NULL)

  for (role in c("subject", "time")) .mc_check_columns_exist(data, supplied[[role]], "design")
  chosen <- selection %||% .mc_auto_vars(data, c(groups, unlist(supplied, use.names = FALSE)))
  .mc_check_columns_exist(data, chosen, "vars")
  .mc_reject_measurement_overlap(chosen, groups, supplied, spec$estimator)
  if (length(chosen) < 2L) {
    abort_bad_arg("vars", message = "wide-to-long preparation needs at least two measurement columns.")
  }
  generated <- utils::tail(make.unique(c(have, ".mc_method", ".mc_response")), 2L)
  supplied$method <- generated[[1L]]
  supplied$response <- generated[[2L]]
  list(type = "wide to long", vars = chosen, design = supplied)
}

.mc_workflow_levels <- function(x) {
  if (is.factor(x)) levels(droplevels(x)) else levels(factor(x))
}

.mc_prepare_layout <- function(task, data, cache) {
  plan <- task$layout
  if (is.null(plan)) return(data)

  design <- plan$design
  key <- unique(c(design$subject, design$time, design$key))
  extra_args <- task$args[intersect(names(task$args), c("elapsed", "slope_var", "replicate"))]
  extra <- unlist(Filter(is.character, extra_args), use.names = FALSE)
  id <- .mc_cache_key(c(task$group_id, plan$type, .mc_cache_key(plan$vars),
                       .mc_cache_key(c(names(design), unlist(design))), .mc_cache_key(extra)))
  reuse <- !is.null(cache) && .mc_share_preparation()
  if (reuse && identical(cache$layout_id, id)) return(cache$layout_frame)

  if (plan$type == "select long methods") {
    method <- as.character(.mc_column(data, design$method))
    prepared <- .mc_slice_rows(data, which(method %in% plan$vars))
    prepared <- as.data.frame(prepared)
    old <- prepared[[design$method]]
    prepared[[design$method]] <- factor(old, levels = plan$vars, ordered = is.ordered(old))
  } else if (plan$type == "wide to long") {
    if (anyDuplicated(.mc_observation_key(data, key))) {
      abort_bad_arg("design", message = "wide rows repeat the observation key. Supply a distinguishing design$key.")
    }
    selected <- lapply(plan$vars, function(col) .mc_column(data, col))
    if (!all(vapply(selected, .mc_is_measurement_column, logical(1)))) {
      abort_bad_arg("vars", message = "wide-to-long preparation requires numeric measures.")
    }
    keep <- unique(c(key, design$replicate, names(task$group), extra))
    .mc_check_columns_exist(data, keep, "design")
    values <- do.call(c, selected)
    present <- !is.na(values)
    source_rows <- rep(seq_len(nrow(data)), times = length(selected))[present]
    methods <- rep(plan$vars, each = nrow(data))[present]
    prepared <- as.data.frame(.mc_select_cols(data, keep))[source_rows, , drop = FALSE]
    prepared[[design$method]] <- factor(methods, levels = plan$vars)
    prepared[[design$response]] <- values[present]
    rownames(prepared) <- NULL
  } else {
    method <- as.character(.mc_column(data, design$method))
    if (anyNA(method)) abort_bad_arg("design", message = "the method column contains missing observation identities.")
    keep <- which(method %in% plan$vars)
    data <- as.data.frame(.mc_slice_rows(data, keep))
    method <- method[keep]
    ids <- .mc_observation_key(data, key)
    row <- match(ids, unique(ids))
    column <- match(method, plan$vars)
    if (anyDuplicated(data.frame(row, column))) {
      abort_bad_arg("design", message = "duplicate observations share a key and method. Supply a distinguishing design$key.")
    }
    prepared <- data[!duplicated(ids), unique(c(key, names(task$group))), drop = FALSE]
    values <- data[[design$response]]
    rows <- split(seq_along(column), factor(column, levels = seq_along(plan$vars)))
    for (j in seq_along(rows)) {
      take <- rows[[j]]
      aligned <- values[rep(NA_integer_, nrow(prepared))]
      aligned[row[take]] <- values[take]
      prepared[[plan$vars[[j]]]] <- aligned
    }
    rownames(prepared) <- NULL
  }
  if (reuse) {
    cache$layout_id <- id
    cache$layout_frame <- prepared
  }
  prepared
}

.mc_observation_key <- function(data, key) {
  cols <- lapply(key, function(col) .mc_column(data, col))
  if (any(vapply(cols, anyNA, logical(1)))) {
    abort_bad_arg("design", message = "the observation key contains missing values.")
  }
  # Tuple components are integer IDs, so separators cannot occur in values.
  ids <- lapply(cols, function(col) match(col, unique(col)))
  do.call(paste, c(ids, sep = ":"))
}
