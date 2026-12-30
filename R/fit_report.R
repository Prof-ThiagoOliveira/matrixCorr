# Reporting for a fitted workflow. Estimation and the tidy schema stay in
# fit_methods.R. These methods only choose tasks and present results.

#' @noRd
.mc_select_tasks <- function(x,
                              name = NULL,
                              estimator = NULL,
                              domain = NULL,
                              dataset = NULL,
                              grouping = NULL) {
  tasks <- attr(x, "tasks")
  .mc_selector <- function(value, arg, allowed, what) {
    if (is.null(value)) {
      return(invisible(NULL))
    }
    if (!is.character(value) || !length(value) || anyNA(value) || any(!nzchar(value))) {
      abort_bad_arg(arg, message = "must be a character vector.")
    }
    unknown <- setdiff(value, allowed)
    if (length(unknown)) {
      abort_bad_arg(
        arg,
        message = "{.val {unknown[[1L]]}} does not match a {what} in this workflow."
      )
    }
    invisible(NULL)
  }
  .mc_selector(name, "name", names(x), "specification")
  .mc_selector(
    estimator, "estimator",
    unique(vapply(tasks, `[[`, "", "estimator")),
    "estimator"
  )
  .mc_selector(
    domain, "domain",
    unique(vapply(tasks, `[[`, "", "domain")),
    "domain"
  )
  datasets <- unique(vapply(tasks, function(task) {
    if (is.na(task$dataset)) NA_character_ else task$dataset
  }, character(1)))
  datasets <- datasets[!is.na(datasets)]
  if (!is.null(dataset) && !length(datasets)) {
    abort_bad_arg("dataset", message = "this workflow has one dataset.")
  }
  .mc_selector(dataset, "dataset", datasets, "dataset")
  .mc_selector(
    grouping, "grouping",
    unique(vapply(tasks, `[[`, "", "scheme")),
    "grouping scheme"
  )
  if (!is.null(name)) {
    tasks <- Filter(function(task) task$specification %in% name, tasks)
  }
  if (!is.null(estimator)) {
    tasks <- Filter(function(task) task$estimator %in% estimator, tasks)
  }
  if (!is.null(domain)) {
    tasks <- Filter(function(task) task$domain %in% domain, tasks)
  }
  if (!is.null(dataset)) {
    tasks <- Filter(function(task) task$dataset %in% dataset, tasks)
  }
  if (!is.null(grouping)) {
    tasks <- Filter(function(task) task$scheme %in% grouping, tasks)
  }
  if (!length(tasks)) {
    abort_bad_arg("name", message = "no task matches this selection.")
  }
  tasks
}

#' @noRd
.mc_offdiag_pairs <- function(p) {
  p <- as.numeric(p)
  if (!is.finite(p) || p < 2) {
    return(0)
  }
  p * (p - 1) / 2
}

#' Stored size used only to decide whether a table may be expanded.
#' For a square dense matrix this is the number of off-diagonal pairs.
#' For a sparse matrix or an edge list it is the number of stored entries,
#' which can include the diagonal and is not a count of unique pairs.
#' @noRd
.mc_reported_pairs <- function(fit) {
  fit <- .mc_estimate_matrix(fit)
  if (inherits(fit, "corr_edge_list") || inherits(fit, "sparseMatrix")) {
    return(.mc_unique_offdiag_pairs(fit))
  }
  if (is.matrix(fit) && nrow(fit) == ncol(fit) && ncol(fit) > 1L) {
    return(.mc_offdiag_pairs(ncol(fit)))
  }
  NA_real_
}

#' Concordance and reliability fits with intervals are lists that hold the
#' matrix of estimates. Other fits are returned unchanged.
#' @noRd
.mc_estimate_matrix <- function(fit) {
  if (is.list(fit) && is.matrix(fit[["est", exact = TRUE]])) fit[["est", exact = TRUE]] else fit
}

#' Unique unordered off-diagonal pairs. Stored entries can include the diagonal
#' and both triangles, so they are not a pair count.
#' @noRd
.mc_unique_offdiag_pairs <- function(fit) {
  if (inherits(fit, "corr_edge_list")) {
    i <- if ("row" %in% names(fit)) fit$row else fit[[1L]]
    j <- if ("col" %in% names(fit)) fit$col else fit[[2L]]
  } else {
    trip <- Matrix::summary(fit)
    i <- trip$i
    j <- trip$j
  }
  off <- !is.na(i) & !is.na(j) & i != j
  if (!any(off)) {
    return(0)
  }
  i <- i[off]
  j <- j[off]
  if (is.character(i) || is.character(j)) {
    labels <- unique(c(i, j))
    i <- match(i, labels)
    j <- match(j, labels)
  }
  # One number per pair, which is much cheaper to compare than text.
  high <- pmax(i, j)
  length(unique(as.numeric(high) * (max(high) + 1) + pmin(i, j)))
}

#' @noRd
.mc_stored_entries <- function(fit) {
  if (inherits(fit, "corr_edge_list")) {
    return(as.numeric(nrow(fit)))
  }
  if (inherits(fit, "sparseMatrix")) {
    return(as.numeric(Matrix::nnzero(fit)))
  }
  NA_real_
}

#' @noRd
.mc_is_large_result <- function(fit) {
  n <- .mc_reported_pairs(fit)
  is.finite(n) && n > 2000L
}

#' Summaries list pair estimates only while the table stays short.
#' @noRd
.mc_exceeds_summary <- function(fit) {
  n <- .mc_reported_pairs(fit)
  is.finite(n) && n > 15L
}

#' @noRd
.mc_estimand_phrase <- function(estimand) {
  switch(
    estimand,
    pooled_association = "Association",
    robust_association = "Robust association",
    nonlinear_dependence = "Nonlinear dependence",
    kernel_dependence = "Kernel dependence",
    directional_dependence = "Directional dependence",
    conditional_association = "Conditional association",
    regularised_association = "Regularised association",
    repeated_concordance = "Repeated-measures concordance",
    repeated_reliability = "Repeated-measures reliability",
    latent_association = "Latent association",
    categorical_agreement = "Categorical agreement",
    categorical_reliability = "Categorical reliability",
    within_subject_association = "Within-subject association",
    concordance = "Concordance",
    replicated_agreement = "Replicated agreement",
    repeated_individual_agreement = "Repeated-measures individual agreement",
    agreement = "Agreement",
    repeated_agreement = "Repeated agreement",
    pairwise_reliability = "Pairwise reliability",
    overall_reliability = "Overall reliability",
    reliability = "Reliability",
    estimand
  )
}

#' @noRd
.mc_domain_title <- function(domain) {
  switch(
    domain,
    association = "Association",
    concordance = "Concordance",
    agreement = "Agreement",
    reliability = "Reliability",
    domain
  )
}

#' @noRd
.mc_statistic_label <- function(statistic) {
  switch(
    statistic,
    bias = "Bias",
    loa_lower = "Lower agreement limit",
    loa_upper = "Upper agreement limit",
    statistic
  )
}

#' @noRd
.mc_display_digits <- function(digits) {
  if (length(digits) != 1L || !is.numeric(digits) || !is.finite(digits) ||
        digits < 0 || digits > 22 || abs(digits - round(digits)) > 1e-8) {
    abort_bad_arg("digits", message = "must be a single integer from 0 to 22.")
  }
  as.integer(round(digits))
}

#' Format an estimate for display. Exact 0, 1 and -1 stay exact.
#' A value that would otherwise look like one of those is printed with
#' enough extra precision to show that it is not.
#' @noRd
.mc_fmt_num <- function(x, digits = 4L) {
  digits <- .mc_display_digits(digits)
  vapply(x, function(value) .mc_fmt_one(value, digits), character(1))
}

#' @noRd
.mc_fmt_one <- function(value, digits) {
  if (!is.finite(value)) {
    return("")
  }
  label <- formatC(value, format = "f", digits = digits)
  for (special in c(0, 1, -1)) {
    if (value == special) {
      return(label)
    }
    if (identical(label, formatC(special, format = "f", digits = digits))) {
      if (abs(value) > 0 && abs(value) < 10^(-digits)) {
        return(formatC(value, format = "g", digits = max(3L, digits)))
      }
      for (extra in (digits + 1L):12L) {
        expanded <- formatC(value, format = "f", digits = extra)
        if (!identical(expanded, formatC(special, format = "f", digits = extra))) {
          return(expanded)
        }
      }
      return(formatC(value, format = "g", digits = 8L))
    }
  }
  label
}

#' Grouping identifiers keep their own representation.
#' @noRd
.mc_fmt_identifier <- function(x) {
  if (inherits(x, "POSIXt")) {
    return(format(x))
  }
  if (inherits(x, "Date")) {
    return(format(x, "%Y-%m-%d"))
  }
  if (is.factor(x) || is.character(x) || is.logical(x)) {
    return(as.character(x))
  }
  if (is.integer(x)) {
    return(as.character(x))
  }
  ifelse(is.finite(x), format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE), NA_character_)
}

#' Printed mark for a grouping field that does not apply to the row.
#' The underlying value stays missing.
#' @noRd
.mc_fmt_group_column <- function(col, name, applicable) {
  natural <- .mc_fmt_identifier(col)
  if (is.null(applicable)) {
    natural[is.na(natural)] <- "NA"
    return(natural)
  }
  if (is.character(applicable)) {
    applicable <- strsplit(applicable, "\037", fixed = TRUE)
  }
  vapply(seq_along(natural), function(i) {
    if (!name %in% applicable[[i]]) {
      return("\u2014")
    }
    if (is.na(natural[[i]])) {
      return("NA")
    }
    natural[[i]]
  }, character(1))
}

#' @noRd
.mc_icc_phrase <- function(value, kind) {
  if (is.null(value) || length(value) != 1L || is.na(value)) {
    return("")
  }
  if (kind == "model") {
    return(switch(
      value,
      oneway = "One-way",
      twoway_random = "Two-way random",
      twoway_mixed = "Two-way mixed",
      value
    ))
  }
  if (kind == "type") {
    return(switch(value, consistency = "Consistency", agreement = "Agreement", value))
  }
  if (kind == "unit") {
    return(switch(
      value,
      single = "Single measurement",
      average = "Average measurement",
      value
    ))
  }
  switch(value, overall = "Overall", pairwise = "Pairwise", value)
}

#' @noRd
.mc_role_phrase <- function(role) {
  switch(role, subject = "Subject", time = "Time", method = "Method", response = "Response", role)
}

#' @export
print.matrixCorr_fitset <- function(x, ...) {
  tasks <- attr(x, "tasks")
  datasets <- attr(x, "datasets")
  cat("matrixCorr statistical workflow\n\n")
  if (nrow(datasets) == 1L) {
    if (!is.na(datasets$dataset[[1L]])) {
      cat(sprintf("Dataset: %s\n", datasets$dataset[[1L]]))
    }
    cat(sprintf("Observations: %d\n", datasets$rows[[1L]]))
  } else {
    for (i in seq_len(nrow(datasets))) {
      cat(sprintf("Dataset: %s (%d observations)\n", datasets$dataset[[i]], datasets$rows[[i]]))
    }
  }
  var_sets <- lapply(tasks, `[[`, "vars")
  var_sets <- var_sets[lengths(var_sets) > 0L]
  if (length(var_sets) && length(unique(lapply(var_sets, sort))) == 1L) {
    cat(sprintf("Measurement variables: %d\n", length(var_sets[[1L]])))
  }
  cat(sprintf("Specifications: %d\n", length(x)))
  design_lines <- .mc_design_lines(tasks)
  if (length(design_lines)) {
    cat("\nExperimental design:\n")
    cat(paste0(design_lines, collapse = "\n"), "\n", sep = "")
  }
  cat("\nFitted estimators:\n")
  for (nm in names(x)) {
    mine <- Filter(function(task) identical(task$specification, nm), tasks)
    cat(sprintf("  %-14s %s\n", nm, .mc_estimand_phrase(mine[[1L]]$estimand)))
  }
  status <- vapply(tasks, `[[`, "", "status")
  cat("\nExecution:\n")
  cat(sprintf("  Successful: %d\n", sum(status == "success")))
  cat(sprintf("  Failed:     %d\n", sum(status == "failed")))
  notes <- .mc_print_notes(tasks)
  if (length(notes)) {
    cat("\nDiagnostics:\n")
    cat(paste0("  ", notes, collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

#' @noRd
.mc_design_lines <- function(tasks) {
  lines <- character()
  for (role in c("subject", "time", "method", "response")) {
    values <- unique(unlist(lapply(tasks, function(task) task$design_supplied[[role]]), use.names = FALSE))
    if (length(values)) {
      lines <- c(lines, sprintf("  %s: %s", .mc_role_phrase(role), paste(values, collapse = ", ")))
    }
  }
  lines
}

#' @noRd
.mc_print_notes <- function(tasks) {
  notes <- character()
  warned <- Filter(function(task) {
    identical(task$status, "success") && length(task$warnings) > 0L
  }, tasks)
  if (length(warned)) {
    messages <- unique(unlist(lapply(warned, `[[`, "warnings"), use.names = FALSE))
    notes <- c(
      notes,
      sprintf("%d successful task(s) with warnings.", length(warned)),
      messages,
      "summary(fits, type = \"diagnostics\") identifies the tasks."
    )
  }
  failed <- sum(vapply(tasks, function(task) identical(task$status, "failed"), logical(1)))
  if (failed > 0L) {
    notes <- c(notes, sprintf("%d task(s) failed.", failed))
    if (!length(warned)) {
      notes <- c(notes, "summary(fits, type = \"diagnostics\") identifies the tasks.")
    }
  }
  notes
}

#' Summarise a fitted workflow.
#'
#' The default summary reports estimates and, where the estimator returned
#' them, confidence intervals. `type = "design"` reports how each
#' specification was resolved. `type = "diagnostics"` reports task status,
#' warnings, errors, analytical sample and availability of estimates and
#' intervals. The diagnostic table gives one row per task. A count that varies
#' across its estimates is given as a range. Unknown counts are missing.
#' An undefined coefficient in a completed task is recorded separately from a
#' failed task. Pairwise counts exclude the diagonal.
#' For repeated-measures models, the table flags a variance component estimated
#' as zero. It does not test the model otherwise. A bias that changes between
#' visits is not flagged when `ba_rm()` fits one bias to all of them, so compare
#' limits by visit, for example with `ba()` grouped by the visit column.
#' With `type = "results"`, a matrix of coefficients with more than 15 pairs is
#' described by its dimensions, with or without intervals. It is not expanded
#' into a pair table. `tidy()` lists every pair.
#'
#' @param object A `matrixCorr_fitset`.
#' @param name,estimator,domain,dataset,grouping Character selectors. A value
#'   that is not present in the workflow is an error. Several matches are all
#'   reported. Selectors that do not intersect are an error.
#' @param type `"results"`, `"design"`, or `"diagnostics"`.
#' @param digits Decimal places used when printing estimates. The stored
#'   results are not rounded. A value that would look like exact 0, 1, or -1
#'   is printed with extra precision. Default 4, as for matrix printing.
#' @param ... Passed to the design and diagnostic printers.
#'
#' @return For `type = "results"`, a summary object. For `"design"`, a data
#'   frame with one row per selected specification. For `"diagnostics"`, a
#'   data frame with one row per selected task.
#'
#' @seealso [fit_methods()], [tidy.matrixCorr_fitset()]
#' @author Thiago de Paula Oliveira
#' @export
summary.matrixCorr_fitset <- function(object,
                                       name = NULL,
                                       estimator = NULL,
                                       domain = NULL,
                                       dataset = NULL,
                                       grouping = NULL,
                                       type = c("results", "design", "diagnostics"),
                                       digits = 4L,
                                       ...) {
  type <- .mc_match_arg(type)
  digits <- .mc_display_digits(digits)
  tasks <- .mc_select_tasks(
    object,
    name = name,
    estimator = estimator,
    domain = domain,
    dataset = dataset,
    grouping = grouping
  )
  if (identical(type, "design")) {
    return(.mc_design_summary(object, tasks))
  }
  if (identical(type, "diagnostics")) {
    out <- .mc_diagnostic_frame(tasks, object)
    return(structure(out, class = c("summary.matrixCorr_fitset", "data.frame")))
  }
  .mc_results_summary(object, tasks, digits = digits)
}

#' @noRd
.mc_design_summary <- function(object, tasks) {
  spec_names <- unique(vapply(tasks, `[[`, "", "specification"))
  rows <- lapply(spec_names, function(nm) {
    mine <- Filter(function(task) identical(task$specification, nm), tasks)
    first <- mine[[1L]]
    warned <- sum(vapply(mine, function(task) length(task$warnings) > 0L, logical(1)))
    data.frame(
      name = nm,
      estimator = first$estimator,
      domain = first$domain,
      estimand_scope = first$estimand,
      dataset = if (is.na(first$dataset)) NA_character_ else first$dataset,
      vars = paste(unique(unlist(lapply(mine, `[[`, "vars"), use.names = FALSE)), collapse = ", "),
      design_used = .mc_design_text(first$design_consumed),
      design_unused = .mc_design_text(first$design_unused),
      preparation = if (is.null(first$layout)) "native" else first$layout$type,
      defaults_ignored = paste(first$defaults_ignored, collapse = ", "),
      grouping = paste(unique(vapply(mine, `[[`, "", "scheme")), collapse = ", "),
      n_tasks = length(mine),
      n_success = sum(vapply(mine, function(task) identical(task$status, "success"), logical(1))),
      n_warnings = warned,
      n_failed = sum(vapply(mine, function(task) identical(task$status, "failed"), logical(1))),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- .mc_add_set_labels(out, object)
  rownames(out) <- NULL
  structure(
    out,
    class = c("summary.matrixCorr_fitset", "data.frame"),
    diagnostics = .mc_diagnostic_frame(tasks, object),
    summary_type = "design"
  )
}

#' @noRd
.mc_results_summary <- function(object, tasks, digits = 4L) {
  records <- list()
  icc <- list()
  overviews <- list()
  failures <- list()
  for (task in tasks) {
    if (!identical(task$status, "success")) {
      failures[[length(failures) + 1L]] <- task
      next
    }
    fit <- .mc_fit_for_task(object[[task$specification]], task)
    if (is.null(fit) || inherits(fit, "matrixCorr_failed_fit")) {
      failures[[length(failures) + 1L]] <- task
      next
    }
    if (.mc_exceeds_summary(fit)) {
      overviews[[length(overviews) + 1L]] <- .mc_overview_record(task, fit)
      next
    }
    piece <- .mc_tidy_task(task, object[[task$specification]])
    if (is.null(piece) || !nrow(piece)) {
      next
    }
    if (inherits(fit, "icc_overall")) {
      chosen <- piece[piece$selected %in% TRUE, , drop = FALSE]
      if (!nrow(chosen)) {
        chosen <- piece
      }
      attr(chosen, "mc_groups") <- names(task$group)
      icc[[length(icc) + 1L]] <- chosen
      next
    }
    attr(piece, "mc_groups") <- names(task$group)
    records[[length(records) + 1L]] <- piece
  }
  warned <- Filter(function(task) {
    identical(task$status, "success") && length(task$warnings) > 0L
  }, tasks)
  structure(
    list(
      records = records,
      icc = icc,
      overviews = overviews,
      failures = failures,
      schemes = unique(vapply(tasks, `[[`, "", "scheme")),
      warning_messages = unique(unlist(lapply(warned, `[[`, "warnings"), use.names = FALSE)),
      n_warned = length(warned)
    ),
    class = "summary.matrixCorr_fitset",
    digits = digits
  )
}

#' @noRd
.mc_overview_record <- function(task, fit) {
  estimates <- .mc_estimate_matrix(fit)
  p <- if (is.matrix(estimates) || inherits(estimates, "sparseMatrix")) ncol(estimates) else NA_integer_
  n <- .mc_reported_pairs(fit)
  output <- attr(fit, "output", exact = TRUE)
  if (is.null(output)) {
    output <- if (inherits(fit, "sparseMatrix")) {
      "sparse"
    } else if (inherits(fit, "corr_edge_list")) {
      "edge list"
    } else {
      "matrix"
    }
  }
  threshold <- attr(fit, "threshold", exact = TRUE)
  has_ci <- isTRUE(.mc_has_ci_payload(fit)) || isTRUE(task$args$ci)
  list(
    domain = task$domain,
    scheme = task$scheme,
    label = .mc_estimator_label(task$estimator),
    variables = p,
    pairs = n,
    stored = .mc_stored_entries(fit),
    output = output,
    threshold = if (is.numeric(threshold) && length(threshold) == 1L) threshold else NA_real_,
    has_ci = has_ci,
    group = task$group_label
  )
}

#' @export
print.summary.matrixCorr_fitset <- function(x, ..., digits = NULL) {
  if (is.data.frame(x)) {
    return(.mc_print_table_summary(x, ...))
  }
  if (is.null(digits)) {
    digits <- attr(x, "digits", exact = TRUE)
  }
  if (is.null(digits)) {
    digits <- 4L
  }
  .mc_print_result_summary(x, digits = .mc_display_digits(digits))
  invisible(x)
}

#' @noRd
.mc_print_table_summary <- function(x, ...) {
  title <- if (identical(attr(x, "summary_type", exact = TRUE), "design")) {
    "Workflow design\n\n"
  } else {
    "Workflow diagnostics\n\n"
  }
  cat(title)
  show <- as.data.frame(x)
  blank <- vapply(show, function(col) {
    all(is.na(col) | (is.character(col) & !nzchar(col)))
  }, logical(1))
  show <- show[, !blank, drop = FALSE]
  print(show, row.names = FALSE)
  if (identical(attr(x, "summary_type", exact = TRUE), "design")) {
    cat(
      "\nThis table records the resolved specifications. ",
      "summary(fits) reports the estimates.\n",
      sep = ""
    )
  }
  invisible(x)
}

#' @noRd
.mc_print_result_summary <- function(x, digits = 4L) {
  if (!length(x$records) && !length(x$icc) && !length(x$overviews) && !length(x$failures)) {
    cat("No estimates to report.\n")
    return(invisible(x))
  }
  domain_of <- function(items, pull) {
    if (!length(items)) character() else vapply(items, pull, character(1))
  }
  domains <- unique(c(
    domain_of(x$records, function(piece) piece$domain[[1L]]),
    domain_of(x$icc, function(piece) piece$domain[[1L]]),
    domain_of(x$overviews, function(item) item$domain)
  ))
  domains <- c(
    intersect(c("association", "concordance", "agreement", "reliability"), domains),
    setdiff(domains, c("association", "concordance", "agreement", "reliability"))
  )
  multiple_schemes <- length(unique(c(
    domain_of(x$records, function(piece) piece$grouping[[1L]]),
    domain_of(x$icc, function(piece) piece$grouping[[1L]]),
    domain_of(x$overviews, function(item) item$scheme),
    if (length(x$failures)) vapply(x$failures, `[[`, "", "scheme") else character()
  ))) > 1L
  schemes <- unique(c(
    domain_of(x$records, function(piece) piece$grouping[[1L]]),
    domain_of(x$icc, function(piece) piece$grouping[[1L]]),
    domain_of(x$overviews, function(item) item$scheme)
  ))
  schemes <- c(
    intersect(c("ungrouped", "overall"), schemes),
    setdiff(schemes, c("ungrouped", "overall"))
  )
  for (scheme in schemes) {
    title <- .mc_scheme_title(scheme, multiple_schemes)
    if (!is.null(title)) {
      cat(title, "\n\n", sep = "")
    }
    pieces <- Filter(function(piece) identical(piece$grouping[[1L]], scheme), x$records)
    if (length(pieces) && .mc_can_unify(pieces)) {
      .mc_print_estimate_block(.mc_stack_frames(pieces), .mc_group_names(pieces), digits)
      cat("\n")
    } else {
      scheme_domains <- intersect(domains, domain_of(pieces, function(piece) piece$domain[[1L]]))
      for (domain in scheme_domains) {
        cat(.mc_domain_title(domain), "\n\n", sep = "")
        domain_pieces <- Filter(function(piece) identical(piece$domain[[1L]], domain), pieces)
        if (length(domain_pieces)) {
          .mc_print_estimate_block(.mc_stack_frames(domain_pieces), .mc_group_names(domain_pieces), digits)
          cat("\n")
        }
      }
    }
    icc_pieces <- Filter(function(piece) identical(piece$grouping[[1L]], scheme), x$icc)
    if (length(icc_pieces)) {
      .mc_print_icc_block(.mc_stack_frames(icc_pieces), .mc_group_names(icc_pieces), digits)
      cat("\n")
    }
    for (item in Filter(function(item) identical(item$scheme, scheme), x$overviews)) {
      cat(.mc_overview_text(item, digits), "\n", sep = "")
    }
    if (length(Filter(function(item) identical(item$scheme, scheme), x$overviews))) {
      cat("\n")
    }
  }
  if (length(x$overviews)) {
    cat("Results with more than 15 pairs are not listed. Use tidy() to get all estimates and intervals.\n\n")
  }
  if (length(x$failures)) {
    cat("Failed\n\n")
    for (task in x$failures) {
      cat(sprintf(
        "%s, %s: %s\n",
        task$specification,
        task$group_label,
        task$error
      ))
    }
    cat("\n")
  }
  has_interval <- length(x$records) > 0L && any(vapply(x$records, function(piece) {
    any(is.finite(piece$lwr))
  }, logical(1)))
  if (length(x$schemes) > 1L && has_interval) {
    cat("Intervals belong to each estimator. They are not simultaneous across groups.\n")
  }
  .mc_print_result_diagnostics(x)
  invisible(x)
}

#' @noRd
.mc_print_result_diagnostics <- function(x) {
  n_warned <- x$n_warned %||% 0L
  n_failed <- length(x$failures)
  if (!n_warned && !n_failed) {
    return(invisible(NULL))
  }
  cat("\nDiagnostics:\n")
  if (n_warned) {
    cat(sprintf("  %d successful task(s) with warnings.\n", n_warned))
    messages <- x$warning_messages
    if (length(messages)) {
      cat(paste0("  ", messages, collapse = "\n"), "\n", sep = "")
    }
  }
  if (n_failed) {
    cat(sprintf("  %d failed task(s).\n", n_failed))
  }
  cat("  summary(fits, type = \"diagnostics\") identifies the tasks.\n")
  invisible(NULL)
}

#' @noRd
.mc_scheme_title <- function(scheme, show) {
  if (scheme %in% c("ungrouped", "overall")) {
    if (!show) {
      return(NULL)
    }
    return("Overall")
  }
  paste("By", gsub("_", " ", scheme))
}

#' @noRd
.mc_print_estimate_block <- function(df, group_cols, digits = 4L) {
  groups <- .mc_present_group_cols(df, group_cols)
  level_note <- .mc_conf_level_note(df)
  if (!is.null(level_note)) {
    cat(level_note, "\n\n", sep = "")
  }
  if (.mc_can_widen(df, groups)) {
    if (any(!is.na(df$item1))) {
      cat(sprintf("%s and %s\n\n", df$item1[[which(!is.na(df$item1))[1L]]], df$item2[[which(!is.na(df$item1))[1L]]]))
    }
    .mc_print_aligned(.mc_wide_estimates(df, groups, digits))
    return(invisible(NULL))
  }
  .mc_print_aligned(.mc_long_estimates(df, groups, digits))
}

#' @noRd
.mc_conf_level_note <- function(df) {
  if (!"conf_level" %in% names(df) || !all(is.finite(df$lwr) | is.finite(df$upr))) {
    return(NULL)
  }
  levels <- unique(df$conf_level[is.finite(df$conf_level)])
  if (length(levels) == 1L) {
    return(sprintf("%s confidence intervals", .mc_fmt_conf_level(levels)))
  }
  NULL
}

#' @noRd
.mc_fmt_conf_level <- function(level) {
  sprintf("%g%%", level * 100)
}

#' @noRd
.mc_group_names <- function(pieces) {
  unique(unlist(lapply(pieces, function(piece) attr(piece, "mc_groups", exact = TRUE)), use.names = FALSE))
}

#' One row per estimator and one shared pair can share a table.
#' @noRd
.mc_can_unify <- function(pieces) {
  if (any(vapply(pieces, function(piece) identical(piece$domain[[1L]], "agreement"), logical(1)))) {
    return(FALSE)
  }
  if (any(vapply(pieces, nrow, integer(1)) != 1L)) {
    return(FALSE)
  }
  pairs <- unique(vapply(pieces, function(piece) paste(piece$item1[[1L]], piece$item2[[1L]]), character(1)))
  length(pairs) == 1L
}

#' @noRd
.mc_present_group_cols <- function(df, group_cols) {
  cols <- intersect(group_cols, names(df))
  if (!length(cols)) {
    return(character())
  }
  cols[vapply(cols, function(nm) !all(is.na(df[[nm]])), logical(1))]
}

#' @noRd
.mc_estimator_column <- function(df) {
  labels <- vapply(df$method, .mc_estimator_label, character(1))
  if (any(duplicated(labels) & !duplicated(paste(labels, df$name)))) {
    return(df$name)
  }
  labels
}

#' @noRd
.mc_can_widen <- function(df, groups) {
  if (!length(groups) || length(unique(df$name)) < 2L) {
    return(FALSE)
  }
  if (any(df$domain == "agreement")) {
    return(FALSE)
  }
  if (length(unique(paste(df$item1, df$item2))) != 1L) {
    return(FALSE)
  }
  key <- interaction(df[groups], drop = TRUE, lex.order = TRUE)
  counts <- table(key, df$name)
  all(counts <= 1L)
}

#' @noRd
.mc_long_estimates <- function(df, groups, digits = 4L) {
  out <- data.frame(Estimator = .mc_estimator_column(df), stringsAsFactors = FALSE)
  datasets <- df$dataset[!is.na(df$dataset)]
  if (length(unique(datasets)) > 1L) {
    out$Dataset <- ifelse(is.na(df$dataset), "", df$dataset)
  }
  for (nm in groups) {
    shown <- .mc_fmt_identifier(df[[nm]])
    shown[is.na(shown)] <- "NA"
    out[[.mc_pretty_name(nm)]] <- shown
  }
  if (any(!is.na(df$item1))) {
    out[["Variable 1"]] <- ifelse(is.na(df$item1), "", as.character(df$item1))
    out[["Variable 2"]] <- ifelse(is.na(df$item2), "", as.character(df$item2))
  }
  if ("scenario" %in% names(df) && any(!is.na(df$scenario))) {
    out$Condition <- ifelse(is.na(df$scenario), "", as.character(df$scenario))
  }
  per_estimator <- tapply(df$statistic, df$name, function(values) length(unique(values)) > 1L)
  show_statistic <- any(df$domain == "agreement") || any(per_estimator)
  if (show_statistic) {
    out$Statistic <- vapply(df$statistic, .mc_statistic_label, character(1))
  }
  out$Estimate <- .mc_fmt_num(df$estimate, digits)
  if (any(is.finite(df$lwr) | is.finite(df$upr))) {
    out[["Lower CI"]] <- .mc_fmt_num(df$lwr, digits)
    out[["Upper CI"]] <- .mc_fmt_num(df$upr, digits)
    if ("conf_level" %in% names(df)) {
      has_interval <- is.finite(df$lwr) | is.finite(df$upr)
      levels <- unique(df$conf_level[has_interval & is.finite(df$conf_level)])
      mixed <- length(levels) > 1L || (length(levels) == 1L && !all(has_interval))
      if (mixed) {
        out$Level <- ifelse(
          has_interval & is.finite(df$conf_level),
          .mc_fmt_conf_level(df$conf_level),
          ""
        )
      }
    }
  }
  out
}

#' @noRd
.mc_wide_estimates <- function(df, groups, digits = 4L) {
  labels <- .mc_estimator_column(df)
  df$.label <- labels
  keys <- unique(df[groups])
  out <- keys
  names(out) <- vapply(groups, .mc_pretty_name, character(1))
  for (label in unique(labels)) {
    values <- rep("", nrow(keys))
    for (i in seq_len(nrow(keys))) {
      hit <- df$.label == label
      for (nm in groups) {
        hit <- hit & !is.na(df[[nm]]) & df[[nm]] == keys[[nm]][[i]]
      }
      if (any(hit)) {
        row <- df[which(hit)[[1L]], , drop = FALSE]
        values[[i]] <- if (is.finite(row$lwr) && is.finite(row$upr)) {
          cell <- sprintf(
            "%s [%s, %s]",
            .mc_fmt_num(row$estimate, digits),
            .mc_fmt_num(row$lwr, digits),
            .mc_fmt_num(row$upr, digits)
          )
          levels <- if ("conf_level" %in% names(df)) {
            unique(df$conf_level[is.finite(df$lwr) & is.finite(df$conf_level)])
          } else {
            numeric()
          }
          if (length(levels) > 1L && is.finite(row$conf_level)) {
            cell <- paste(cell, .mc_fmt_conf_level(row$conf_level))
          }
          cell
        } else {
          .mc_fmt_num(row$estimate, digits)
        }
      }
    }
    out[[label]] <- values
  }
  pretty <- vapply(groups, .mc_pretty_name, character(1))
  for (nm in pretty) {
    shown <- .mc_fmt_identifier(out[[nm]])
    shown[is.na(shown)] <- "NA"
    out[[nm]] <- shown
  }
  out
}

#' @noRd
.mc_pretty_name <- function(nm) {
  paste(toupper(substring(nm, 1L, 1L)), substring(nm, 2L), sep = "")
}

#' @noRd
.mc_print_icc_block <- function(df, group_cols, digits = 4L) {
  groups <- .mc_present_group_cols(df, group_cols)
  for (i in seq_len(nrow(df))) {
    row <- df[i, , drop = FALSE]
    cat("Intraclass correlation coefficient\n")
    if (length(groups)) {
      cat(sprintf(
        "  Group: %s\n",
        paste(vapply(groups, function(nm) {
          paste(.mc_pretty_name(nm), .mc_fmt_identifier(row[[nm]]))
        }, character(1)), collapse = ", ")
      ))
    }
    if (length(unique(df$name)) > 1L || !identical(row$name, row$method)) {
      cat(sprintf("  Specification: %s\n", row$name))
    }
    cat(sprintf("  Model: %s\n", .mc_icc_phrase(row$model, "model")))
    cat(sprintf("  Type: %s\n", .mc_icc_phrase(row$type, "type")))
    cat(sprintf("  Unit: %s\n", .mc_icc_phrase(row$unit, "unit")))
    cat(sprintf("  Scope: %s\n", .mc_icc_phrase(row$scope, "scope")))
    cat(sprintf("  ICC: %s\n", .mc_fmt_num(row$estimate, digits)))
    if (is.finite(row$lwr) && is.finite(row$upr)) {
      level <- if ("conf_level" %in% names(row) && is.finite(row$conf_level)) {
        paste0(.mc_fmt_conf_level(row$conf_level), " ")
      } else {
        ""
      }
      cat(sprintf(
        "  %sconfidence interval: [%s, %s]\n",
        level,
        .mc_fmt_num(row$lwr, digits),
        .mc_fmt_num(row$upr, digits)
      ))
    }
    if (i < nrow(df)) {
      cat("\n")
    }
  }
  cat("The other ANOVA coefficients remain on the fitted object.\n")
}

#' @noRd
.mc_overview_text <- function(item, digits = 4L) {
  pair_word <- if (identical(item$output, "sparse") || identical(item$output, "edge list") || identical(item$output, "edge_list")) {
    stored <- item$stored
    if (is.finite(stored)) {
      sprintf("off-diagonal pairs (%d stored entries)", stored)
    } else {
      "off-diagonal pairs"
    }
  } else {
    "off-diagonal pairs"
  }
  threshold <- ""
  if (is.finite(item$threshold) && item$threshold > 0) {
    threshold <- sprintf(", threshold %s", .mc_fmt_num(item$threshold, digits))
  }
  interval <- if (isTRUE(item$has_ci)) ", confidence intervals stored" else ", no confidence interval"
  group <- if (!identical(item$group, "all")) sprintf(" (%s)", item$group) else ""
  sprintf(
    "%s%s: %d variables, %d %s, %s output%s%s.",
    item$label,
    group,
    item$variables,
    item$pairs,
    pair_word,
    item$output,
    threshold,
    interval
  )
}

#' @noRd
.mc_print_aligned <- function(df) {
  df[] <- lapply(df, function(col) {
    if (is.factor(col)) as.character(col) else as.character(col)
  })
  widths <- vapply(seq_along(df), function(j) {
    max(nchar(c(names(df)[[j]], df[[j]])), na.rm = TRUE)
  }, integer(1))
  header <- paste(mapply(.mc_pad, names(df), widths), collapse = "  ")
  cat(header, "\n", sep = "")
  for (i in seq_len(nrow(df))) {
    cat(paste(mapply(.mc_pad, as.character(df[i, , drop = TRUE]), widths), collapse = "  "), "\n", sep = "")
  }
  invisible(df)
}

#' @noRd
.mc_pad <- function(text, width) {
  format(text, width = width, justify = "left")
}

#' @export
`[.summary.matrixCorr_fitset` <- function(x, i, j, drop = FALSE) {
  if (!is.data.frame(x)) {
    .mc_abort(
      c(
        "This summary is the estimate report.",
        "i" = "Use {.code type = \"design\"} or {.code type = \"diagnostics\"} for a table."
      ),
      class = c("matrixCorr_workflow_config", "matrixCorr_error")
    )
  }
  class(x) <- "data.frame"
  attr(x, "diagnostics") <- NULL
  attr(x, "summary_type") <- NULL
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

#' Rectangular estimates from a fitted workflow.
#'
#' The returned data frame keeps a stable set of columns. Printing it shows
#' the estimate columns and omits columns that are missing throughout the
#' selection. Printing uses four decimal places by default (`digits`) and does
#' not change the stored numbers. Grouping columns keep their own
#' representation. A grouping field that does not apply to a row is printed
#' as an em dash; the stored value remains missing.
#' `dplyr` and `data.table` can still select any stored column.
#' Every pair is returned, however many there are. A result on `p` variables has
#' `p * (p - 1) / 2` pairs, at about 200 bytes a row, so a million pairs need
#' about 200 MB. Printing shows the first 20 rows.
#'
#' `n_input` and `n_prepared` count rows before and after workflow alignment.
#' See `prepared_layout` for the representation. `n_complete` and `n_obs`
#' report native complete cases and observations used, and can vary by estimate.
#' A native observation may be a wide row, a matched difference, or a long
#' measurement. `n_subjects` counts native observational units when available.
#' Other sample fields include `n_raters`, `na_method`, and `sample_scope`.
#' Missing metadata are represented by `NA`.
#'
#' `scale` distinguishes coefficients, dependence statistics and physical
#' differences. Difference rows report the minuend as `item1`; `lwr` and
#' `upr` are the confidence bounds for that row's statistic. A common
#' character `units` attribute on the measurement columns is displayed when
#' available. ICC rows retain the model, type and unit. Overall ICC includes
#' the other native coefficients, with the requested row marked by `selected`.
#'
#' @param x A `matrixCorr_fitset`.
#' @param name,estimator,domain,dataset,grouping Selectors, as in
#'   [summary.matrixCorr_fitset()].
#' @param max_rows Maximum number of rows to return. Truncation is reported.
#'   The whole table is built first, so it does not save memory.
#' @param ... Unused.
#'
#' @return A data frame of class `matrixCorr_tidy`.
#' @author Thiago de Paula Oliveira
#' @export
tidy.matrixCorr_fitset <- function(x,
                                    name = NULL,
                                    estimator = NULL,
                                    domain = NULL,
                                    dataset = NULL,
                                    grouping = NULL,
                                    max_rows = NULL,
                                    ...) {
  if (!is.null(max_rows)) {
    if (!is.numeric(max_rows) || length(max_rows) != 1L || !is.finite(max_rows) ||
          max_rows < 1 || abs(max_rows - round(max_rows)) > 1e-8) {
      abort_bad_arg("max_rows", message = "must be a single positive whole number.")
    }
    max_rows <- round(max_rows)
  }
  tasks <- .mc_select_tasks(
    x,
    name = name,
    estimator = estimator,
    domain = domain,
    dataset = dataset,
    grouping = grouping
  )
  .mc_tidy_selection_table(x, tasks, max_rows)
}

.mc_tidy_selection_table <- function(x, tasks, max_rows = NULL, warn_failed = TRUE) {
  if (!length(tasks)) abort_bad_arg("type", message = "no agreement tasks match this selection.")
  specs <- vapply(tasks, `[[`, "", "specification")
  positions <- split(seq_along(tasks), specs)
  ids <- vapply(tasks, `[[`, "", "task_id")
  native <- vector("list", length(tasks))
  for (nm in names(positions)) {
    index <- positions[[nm]]
    fitted <- x[[nm]]
    native[index] <- if (inherits(fitted, "matrixCorr_grouped_fit")) {
      unclass(fitted)[match(ids[index], attr(fitted, "keys")$task_id)]
    } else {
      list(fitted)
    }
  }
  pieces <- Map(function(task, fit) {
    if (!identical(task$status, "success")) return(NULL)
    .mc_tidy_task_fit(task, fit)
  }, tasks, native)
  applicable <- unlist(lapply(seq_along(tasks), function(i) {
    piece <- pieces[[i]]
    if (!is.data.frame(piece) || !nrow(piece)) {
      return(list())
    }
    rep(list(names(tasks[[i]]$group)), nrow(piece))
  }), recursive = FALSE, use.names = FALSE)
  out <- .mc_stack_frames(pieces)
  if (!ncol(out)) {
    failed <- Filter(function(task) identical(task$status, "failed"), tasks)
    if (length(failed)) {
      abort_bad_arg(
        "name",
        message = paste0(
          "no successful estimate matches this selection. ",
          "{failed[[1L]]$specification}: {failed[[1L]]$error}"
        )
      )
    }
    abort_bad_arg("name", message = "no successful estimate matches this selection.")
  }
  failed <- Filter(function(task) identical(task$status, "failed"), tasks)
  if (length(failed) && warn_failed) {
    cli::cli_warn(c(
      "{length(failed)} failed task{?s} {?is/are} omitted from this table.",
      "x" = "{failed[[1L]]$specification}: {failed[[1L]]$error}",
      "i" = "summary(fits, type = \"diagnostics\") identifies them."
    ))
  }
  if (!is.null(max_rows)) {
    if (nrow(out) > max_rows) {
      omitted <- nrow(out) - max_rows
      out <- out[seq_len(max_rows), , drop = FALSE]
      applicable <- applicable[seq_len(max_rows)]
      attr(out, "truncated") <- TRUE
      attr(out, "omitted_rows") <- omitted
      cli::cli_warn(c(
        "tidy() returned the first {max_rows} row{?s}.",
        "i" = "{omitted} further row{?s} {?was/were} omitted because {.arg max_rows} was set."
      ))
    }
  }
  attr(out, "grouping_na") <- "not_applicable"
  attr(out, "group_applicable") <- applicable
  attr(out, "group_columns") <- unique(unlist(
    lapply(tasks, function(task) names(task$group)),
    use.names = FALSE
  ))
  class(out) <- c("matrixCorr_tidy", "data.frame")
  out
}

#' @export
print.matrixCorr_tidy <- function(x, ..., digits = 4L) {
  digits <- .mc_display_digits(digits)
  show <- as.data.frame(x, stringsAsFactors = FALSE)
  attr(show, "group_columns") <- attr(x, "group_columns", exact = TRUE)
  keep <- .mc_tidy_display_cols(show)
  cat(sprintf("matrixCorr estimates: %d row(s)\n\n", nrow(x)))
  n <- min(nrow(show), 20L)
  if (n > 0L) {
    shown <- show[seq_len(n), keep, drop = FALSE]
    if ("statistic" %in% names(shown)) {
      shown$statistic <- vapply(as.character(shown$statistic), .mc_statistic_label, character(1))
    }
    applicable <- attr(x, "group_applicable", exact = TRUE)
    if (!is.null(applicable)) {
      applicable <- applicable[seq_len(n)]
    }
    groups <- attr(x, "group_columns", exact = TRUE) %||% character()
    for (nm in names(shown)) {
      if (nm %in% groups) {
        shown[[nm]] <- .mc_fmt_group_column(shown[[nm]], nm, applicable)
      } else if (identical(nm, "conf_level")) {
        shown[[nm]] <- ifelse(is.finite(shown[[nm]]), .mc_fmt_conf_level(shown[[nm]]), "")
      } else if (is.numeric(shown[[nm]])) {
        shown[[nm]] <- .mc_fmt_num(shown[[nm]], digits)
      } else {
        shown[[nm]] <- as.character(shown[[nm]])
      }
    }
    names(shown)[names(shown) == "lwr"] <- "Lower CI"
    names(shown)[names(shown) == "upr"] <- "Upper CI"
    names(shown)[names(shown) == "conf_level"] <- "Level"
    names(shown)[names(shown) == "item1"] <- "Variable 1"
    names(shown)[names(shown) == "item2"] <- "Variable 2"
    .mc_print_aligned(shown)
  }
  if (nrow(show) > n) {
    cat(sprintf("... %d further rows. Every row is in the data frame.\n", nrow(show) - n))
  }
  invisible(x)
}

#' @noRd
.mc_tidy_display_cols <- function(df) {
  core <- c("name", "statistic", "item1", "item2", "estimate")
  if ("dataset" %in% names(df) && any(!is.na(df$dataset))) {
    core <- c("dataset", core)
  }
  if ("grouping" %in% names(df) && !all(df$grouping %in% c("ungrouped", "overall"))) {
    core <- c(core, "grouping")
  }
  groups <- attr(df, "group_columns", exact = TRUE)
  if (is.null(groups)) {
    groups <- character()
  }
  groups <- intersect(groups, names(df))
  groups <- groups[vapply(groups, function(nm) !all(is.na(df[[nm]])), logical(1))]
  core <- c(core, groups)
  if ("at" %in% names(df) && any(!is.na(df$at))) {
    core <- c(core, "at")
  }
  if (any(is.finite(df$lwr) | is.finite(df$upr))) {
    core <- c(core, "lwr", "upr")
  }
  if ("conf_level" %in% names(df) && any(is.finite(df$conf_level))) {
    levels <- unique(df$conf_level[is.finite(df$conf_level)])
    if (length(levels) > 1L) {
      core <- c(core, "conf_level")
    }
  }
  optional <- c("model", "type", "unit", "scope", "selected")
  for (nm in optional) {
    if (nm %in% names(df) && !anyNA(df[[nm]])) {
      core <- c(core, nm)
    }
  }
  intersect(unique(core), names(df))
}

#' @export
estimate.matrixCorr_fitset <- function(x,
                                        name = NULL,
                                        estimator = NULL,
                                        domain = NULL,
                                        dataset = NULL,
                                        grouping = NULL,
                                        ...) {
  .mc_extract_workflow(
    x,
    name = name,
    estimator = estimator,
    domain = domain,
    dataset = dataset,
    grouping = grouping,
    extract = function(object) {
      if (inherits(object, "icc_overall")) {
        selected <- attr(object, "selected_coefficient", exact = TRUE)
        row <- match(selected, object$coefficients$coefficient)
        return(stats::setNames(object$coefficients$estimate[row], selected))
      }
      rating <- .mc_workflow_rating_value(object)
      if (!is.null(rating)) return(rating)
      extracted <- .mc_call_or_absent(
        estimate(object),
        absent = "does not expose a matrixCorr estimate"
      )
      if (!inherits(extracted, "matrixCorr_absent_extraction")) {
        return(extracted)
      }
      if (is.list(object) && !is.null(object$estimate) && length(object$estimate) == 1L) {
        return(object$estimate)
      }
      object
    }
  )
}

#' @export
ci.matrixCorr_fitset <- function(x,
                                  name = NULL,
                                  estimator = NULL,
                                  domain = NULL,
                                  dataset = NULL,
                                  grouping = NULL,
                                  ...) {
  .mc_extract_workflow(
    x,
    name = name,
    estimator = estimator,
    domain = domain,
    dataset = dataset,
    grouping = grouping,
    extract = function(object) {
      if (inherits(object, "icc_overall")) {
        coefficients <- object$coefficients
        if (!all(c("lwr", "upr") %in% names(coefficients))) {
          return(NULL)
        }
        selected <- attr(object, "selected_coefficient", exact = TRUE)
        row <- match(selected, coefficients$coefficient)
        return(list(
          lwr = stats::setNames(coefficients$lwr[row], selected),
          upr = stats::setNames(coefficients$upr[row], selected),
          conf.level = attr(object, "conf.level", exact = TRUE),
          ci.method = NULL
        ))
      }
      extracted <- .mc_call_or_absent(
        ci(object),
        absent = "No confidence intervals are available"
      )
      if (!inherits(extracted, "matrixCorr_absent_extraction")) {
        return(extracted)
      }
      if (inherits(object, c("corr_result", "sparseMatrix"))) {
        return(NULL)
      }
      native <- tryCatch(tidy(object), error = function(e) {
        if (grepl("does not expose a tidy matrixCorr representation", conditionMessage(e), fixed = TRUE)) {
          return(NULL)
        }
        rlang::cnd_signal(e)
      })
      if (is.data.frame(native) && all(c("lwr", "upr") %in% names(native))) {
        keep <- intersect(c("item1", "item2", "estimate", "lwr", "upr"), names(native))
        return(native[, keep, drop = FALSE])
      }
      NULL
    }
  )
}

#' An expected "not available" condition is not an extraction failure.
#' @noRd
.mc_call_or_absent <- function(expr, absent) {
  tryCatch(
    expr,
    error = function(e) {
      if (grepl(absent, conditionMessage(e), fixed = TRUE)) {
        return(structure(list(), class = "matrixCorr_absent_extraction"))
      }
      rlang::cnd_signal(e)
    }
  )
}

#' @noRd
.mc_extract_workflow <- function(x, name, estimator, domain, dataset, grouping, extract) {
  filtered <- !is.null(name) || !is.null(estimator) || !is.null(domain) ||
    !is.null(dataset) || !is.null(grouping)
  tasks <- if (filtered) {
    .mc_select_tasks(x, name, estimator, domain, dataset, grouping)
  } else {
    attr(x, "tasks")
  }
  specs <- unique(vapply(tasks, `[[`, "", "specification"))
  # Preserve specification order.
  specs <- intersect(names(x), specs)
  out <- lapply(specs, function(nm) {
    mine <- Filter(function(task) identical(task$specification, nm), tasks)
    tryCatch(
      .mc_extract_tasks(x[[nm]], mine, extract),
      matrixCorr_workflow_error = function(e) {
        if (length(specs) == 1L) {
          rlang::cnd_signal(e)
        }
        structure(
          list(message = conditionMessage(e)),
          class = "matrixCorr_failed_fit"
        )
      }
    )
  })
  names(out) <- specs
  if (filtered && length(out) == 1L) {
    return(out[[1L]])
  }
  out
}

#' @noRd
.mc_extract_tasks <- function(spec_fit, tasks, extract) {
  failed <- Filter(function(task) identical(task$status, "failed"), tasks)
  successful <- Filter(function(task) identical(task$status, "success"), tasks)
  if (!length(successful)) {
    if (length(failed)) {
      .mc_abort(
        c(
          "This estimation task failed.",
          setNames(vapply(failed, function(task) {
            .mc_literal(paste0(task$specification, " (", task$group_label, "): ", task$error))
          }, character(1)), rep("x", length(failed)))
        ),
        class = "matrixCorr_workflow_error"
      )
    }
    return(NULL)
  }
  if (length(failed)) {
    cli::cli_warn(c(
      "{length(failed)} failed task{?s} {?is/are} omitted from this extraction.",
      "i" = "summary(fits, type = \"diagnostics\") identifies them."
    ))
  }
  if (!inherits(spec_fit, "matrixCorr_grouped_fit") && length(successful) == 1L) {
    return(extract(spec_fit))
  }
  values <- lapply(successful, function(task) {
    fit <- .mc_fit_for_task(spec_fit, task)
    extract(fit)
  })
  if (inherits(spec_fit, "matrixCorr_grouped_fit")) {
    keys <- attr(spec_fit, "keys")
    labels <- names(spec_fit)[match(vapply(successful, `[[`, "", "task_id"), keys$task_id)]
  } else {
    labels <- vapply(successful, `[[`, "", "group_label")
  }
  names(values) <- labels
  if (length(values) == 1L) {
    return(values[[1L]])
  }
  values
}
