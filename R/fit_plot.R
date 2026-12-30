# ---------------------------------------------------------------------------
# Comparative plot for fitted workflows
# ---------------------------------------------------------------------------

# Colours: the first three Okabe-Ito slots pass every colour-vision check on
# white; slots 4 to 6 need a second channel (shape), which the drawers add.
# Okabe-Ito colours. Black comes fifth: orange next to vermillion is hard
# to tell apart.
.mc_plot_palette <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#000000", "#56B4E9", "#E69F00")
.mc_plot_ink <- "#33414E"
.mc_plot_difference_ids <- c("ba", "ba_rm", "agreement_rm_avg", "agreement_rm_visit")

#' Plot a fitted workflow
#'
#' Draws the selected fits in one figure suited to the results. A single fit
#' uses its own plot when that plot shows more than its estimates, namely the
#' observed differences of a Bland-Altman fit or a heatmap of three or more
#' variables. Estimates indexed by an ordered grouping column with at least
#' four values, such as visit dates, are drawn against that column. A
#' selection of Bland-Altman fits that keep their pairs is drawn as
#' differences against means, one panel per fit and group. Other selections
#' form a forest table in which all unit-free coefficients share one axis and
#' agreement differences get one panel per measurement unit, with each
#' estimate printed beside its interval when space allows. Selections with
#' more than `max_rows` rows of pairwise coefficients become one heatmap per
#' specification and group. Confidence intervals are drawn for each estimate.
#' Estimate figures cannot hold a result with more than 2000 pairs. It is left
#' out with a warning of class `matrixCorr_large_omitted` and named in the
#' caption. A selection of only such results is an error. Select one of them
#' with `type = "native"` to draw its heatmap, which `"auto"` also does for most
#' estimators.
#'
#' @param x A fitted workflow.
#' @param name,estimator,domain,dataset,grouping Selectors as in
#'   [summary.matrixCorr_fitset()].
#' @param group Named list of grouping values. Native plots require a single fit.
#' @param type One of `"auto"`, `"estimates"`, `"profile"`, `"agreement"`,
#'   `"bland_altman"`, `"matrix"` or `"native"`. `"auto"` chooses as described
#'   above. `"estimates"` always draws the forest table. `"profile"` draws the
#'   estimates against an ordered grouping column, or against the levels of any
#'   grouping column when none is ordered. `"agreement"` draws the bias and
#'   limits of agreement as a forest table, and `"bland_altman"` draws the
#'   differences against the means with the bias and limits. `"matrix"` draws
#'   heatmaps, with the full matrix for directional coefficients. `"native"`
#'   calls the plot method of one fit. Overall ICC plots display only the
#'   requested coefficient.
#' @param max_rows Largest number of forest rows before `"auto"` switches to
#'   heatmaps.
#' @param values Print each estimate and its interval beside the forest table.
#'   `NULL`, the default, prints them when they fit, for at most 15 rows.
#' @param ... Arguments forwarded to the native plot.
#' @details Failed and undefined estimates are written in their row and named
#'   in the caption; they are never drawn as points. Advice that does not
#'   describe the figure, such as the availability of a profile or the
#'   diagnostics summary, is given once per session as a message. A numeric
#'   grouping column with four or more values is treated as ordered; convert
#'   numeric codes to a factor to draw them as categories. At a width of 7
#'   inches a forest table needs about 0.17 inches per row plus about 0.9
#'   inches for titles, axis and caption.
#' @return A ggplot, or the result of the native plot method.
#' @export
plot.matrixCorr_fitset <- function(x,
                                   name = NULL,
                                   estimator = NULL,
                                   domain = NULL,
                                   dataset = NULL,
                                   grouping = NULL,
                                   group = NULL,
                                   type = c("auto", "estimates", "profile", "agreement",
                                            "bland_altman", "matrix", "native"),
                                   max_rows = 20L,
                                   values = NULL,
                                   ...) {
  type <- .mc_match_arg(type)
  # The object's name, for the one-time hints ("x" when it is not a name).
  x_name <- deparse(substitute(x))
  if (length(x_name) != 1L || !grepl("^[.A-Za-z][.A-Za-z0-9_]*$", x_name)) x_name <- "x"
  check_scalar_int_pos(max_rows)
  if (!is.null(values) && !(is.logical(values) && length(values) == 1L && !is.na(values))) {
    abort_bad_arg("values", message = "must be NULL, TRUE or FALSE.")
  }
  tasks <- .mc_select_tasks(x, name, estimator, domain, dataset, grouping)
  if (!is.null(group)) tasks <- .mc_plot_group_filter(tasks, group)

  if (type == "auto" && length(tasks) == 1L && .mc_plot_native_useful(x, tasks[[1L]])) {
    type <- "native"
  }
  if (type == "native") {
    return(.mc_plot_native(x, tasks, grouping, group, ...))
  }
  if (type %in% c("agreement", "bland_altman")) {
    tasks <- Filter(function(task) task$estimator %in% .mc_plot_difference_ids, tasks)
    if (!length(tasks)) abort_bad_arg("type", message = "no agreement tasks match this selection.")
  }
  # Thousands of estimates cannot be read in one figure. Draw the other results
  # and say which were left out. tidy() still lists every pair.
  large <- vapply(tasks, function(task) {
    identical(task$status, "success") && .mc_is_large_result(.mc_task_fit(x, task))
  }, logical(1))
  omitted <- character()
  if (any(large)) {
    # Thresholded output can be large in some groups only. Name those groups.
    specs <- vapply(tasks, `[[`, "", "specification")
    groups <- vapply(tasks, `[[`, "", "group_label")
    partly <- specs %in% specs[!large]
    omitted <- unique(ifelse(partly, paste0(specs, " (", groups, ")"), specs)[large])
    tasks <- tasks[!large]
    if (!length(tasks)) {
      abort_bad_arg(
        "name",
        message = "selects only results with more than 2000 pairs ({.val {omitted}}).",
        .hint = "Select one result with {.arg name}, {.arg grouping} and {.arg group}, and set {.code type = \"native\"}, to draw its heatmap."
      )
    }
    cli::cli_warn(
      "plot() leaves out {.val {omitted}}, with more than 2000 pairs.",
      class = c("matrixCorr_large_omitted", "matrixCorr_warning")
    )
    if (type == "auto" && length(tasks) == 1L && .mc_plot_native_useful(x, tasks[[1L]])) {
      return(.mc_plot_note_omitted(plot(.mc_task_fit(x, tasks[[1L]]), ...), omitted))
    }
  }
  rows <- .mc_plot_rows(x, tasks)
  if (type %in% c("agreement", "bland_altman")) rows <- .mc_plot_keep(rows, rows$.difference)
  if (!nrow(rows) || !any(is.finite(rows$estimate))) {
    abort_bad_arg("type", message = "no defined estimates match this selection. See summary(fits, type = 'diagnostics').")
  }
  time <- .mc_plot_time_column(rows, tasks)
  automatic <- type == "auto"
  if (automatic) type <- .mc_plot_choose(x, tasks, rows, time, max_rows)

  if (any(rows$.status != "estimate") || (attr(rows, "n_undefined") %||% 0) > 0) {
    .mc_plot_once("diagnostics", sprintf(
      "summary(%s, type = \"diagnostics\") gives the reasons for failed and undefined estimates.", x_name
    ))
  }
  figure <- switch(type,
    profile = {
      if (is.null(time$column)) {
        abort_bad_arg("type", message = "a profile needs a grouping column with ordered values (dates, numbers or an ordered factor).")
      }
      .mc_plot_profile(rows, time)
    },
    bland_altman = .mc_plot_bland_altman(x, tasks, rows),
    matrix = {
      if (!.mc_plot_matrix_ok(rows)) {
        abort_bad_arg("type", message = "a matrix plot needs pairwise coefficients on at least three variables.")
      }
      .mc_plot_matrix(rows, tasks)
    },
    {
      if (automatic && isTRUE(time$ordered)) {
        .mc_plot_once("profile", sprintf("plot(%s, type = \"profile\") draws the estimates against %s.",
                                         x_name, time$column))
      }
      .mc_plot_forest(.mc_plot_layout(rows), values = values)
    }
  )
  .mc_plot_note_omitted(figure, omitted)
}

# A saved figure loses the warning, so the caption also names what is missing.
#' @noRd
.mc_plot_note_omitted <- function(figure, omitted) {
  if (!length(omitted) || !inherits(figure, "ggplot")) return(figure)
  note <- .mc_plot_caption(paste0("Not shown, more than 2000 pairs: ", toString(omitted), "."))
  figure + ggplot2::labs(caption = paste(c(figure$labels$caption, note), collapse = "\n"))
}

# A message shown once per session, for advice that does not belong in a
# figure caption.
.mc_plot_state <- new.env(parent = emptyenv())
.mc_plot_state$shown <- character()

#' @noRd
.mc_plot_once <- function(id, text) {
  if (!id %in% .mc_plot_state$shown) {
    .mc_plot_state$shown <- c(.mc_plot_state$shown, id)
    cli::cli_inform("{text}")
  }
  invisible(NULL)
}

# The decision rule, separate so that it can be tested without drawing.
#' @noRd
.mc_plot_choose <- function(x, tasks, rows, time, max_rows) {
  if (isTRUE(time$auto)) return("profile")
  if (all(rows$.difference) && .mc_plot_ba_panels(x, tasks, rows) <= 6L) return("bland_altman")
  forest_rows <- attr(.mc_plot_layout(rows), "n_rows")
  if (forest_rows > max_rows && .mc_plot_matrix_ok(rows)) return("matrix")
  "estimates"
}

# A native plot is the default for one fit only when it shows more than the
# estimates: the observed pairs of a Bland-Altman fit, or a heatmap of at
# least three variables. Single coefficients (rmcorr, repeated CCC or ICC,
# kappa for several raters) read better as a forest row, and rmcorr fitted
# by fit_methods() keeps no data for its own plot.
#' @noRd
.mc_plot_native_useful <- function(x, task) {
  if (!identical(task$status, "success")) return(FALSE)
  if (task$estimator %in% .mc_plot_difference_ids) {
    return(!is.null(.mc_ba_points(.mc_task_fit(x, task))))
  }
  if (task$estimator %in% c("rmcorr", "cia_rm", "multirater_kappa", "krippendorff_alpha")) return(FALSE)
  length(task$vars) >= 3L
}

#' @noRd
.mc_plot_native <- function(x, tasks, grouping, group, ...) {
  name <- unique(vapply(tasks, `[[`, "", "specification"))
  if (length(name) != 1L) {
    abort_bad_arg("name", message = "must identify one specification for a native plot.")
  }
  if (is.null(group) && length(tasks) == 1L && length(tasks[[1L]]$group)) {
    group <- as.list(tasks[[1L]]$group)
  }
  fit <- extract_fit(x, name = name, grouping = grouping, group = group)
  if (inherits(fit, "matrixCorr_grouped_fit")) {
    abort_bad_arg("group", message = "select one group when plotting the native fitted object.")
  }
  plot(fit, ...)
}

# The fitted object behind one task.
#' @noRd
.mc_task_fit <- function(x, task) {
  fit <- x[[task$specification]]
  if (inherits(fit, "matrixCorr_grouped_fit")) {
    keys <- attr(fit, "keys", exact = TRUE)
    fit <- fit[[match(task$task_id, keys$task_id)]]
  }
  fit
}

#' Short display label for an estimator id
#' @noRd
.mc_plot_label <- function(id) {
  labels <- c(
    pearson = "Pearson", spearman = "Spearman", kendall = "Kendall",
    bicor = "Biweight", pbcor = "Percentage bend", wincor = "Winsorised",
    skipped = "Skipped", dcor = "dCor", bcdcor = "Bias-corrected dCor",
    robust_dcor = "Robust dCor", lancaster = "Lancaster", hsic = "HSIC",
    xi = "Chatterjee xi", pcorr = "Partial", shrinkage = "Shrinkage partial",
    robust_ccc = "Robust CCC", ccc = "CCC", cohen_kappa = "Cohen kappa",
    weighted_kappa = "Weighted kappa", multirater_kappa = "Fleiss kappa",
    gwet_ac = "Gwet AC", krippendorff_alpha = "Krippendorff alpha",
    tetrachoric = "Tetrachoric", polychoric = "Polychoric",
    biserial = "Biserial", polyserial = "Polyserial", ba = "Bland-Altman",
    rmcorr = "RM corr", icc = "ICC", ccc_rm_reml = "CCC, REML",
    ccc_rm_ustat = "CCC, U-statistic", icc_rm_reml = "ICC, REML",
    ccc_glmm = "CCC, GLMM", cia = "CIA", cia_rm = "Repeated CIA",
    agreement_rm_avg = "Repeated agreement",
    agreement_rm_visit = "Visit agreement", ba_rm = "Repeated BA"
  )
  out <- unname(labels[id])
  ifelse(is.na(out), id, out)
}

#' @noRd
.mc_plot_spec_label <- function(name, method, short = FALSE) {
  label <- .mc_plot_label(method)
  # The task name is left out when it only restates the method: it equals
  # the method id, or every word of it is a word of the method id or label
  # ("kappa" for cohen_kappa, "repeated_ba" for ba_rm, "Repeated BA").
  words <- function(x) lapply(strsplit(tolower(x), "[^a-z0-9]+"), function(w) w[nzchar(w)])
  restates <- name == method | mapply(function(n, m, l) length(n) > 0L && all(n %in% c(m, l)),
                                      words(name), words(method), words(label))
  if (short) {
    # Panel and profile titles also drop a one-letter name, a name that
    # begins the method id ("pear", or "ccc_rm" for ccc_rm_reml) and a name
    # that the method id begins ("ccc_by_visit" for ccc).
    lower <- tolower(name)
    id <- tolower(method)
    after <- substr(lower, nchar(id) + 1L, nchar(id) + 1L)
    restates <- restates | nchar(name) == 1L | (nzchar(lower) & startsWith(id, lower)) |
      (startsWith(lower, id) & !grepl("[a-z]", after))
  }
  out <- ifelse(restates, label, paste0(name, " (", label, ")"))
  # Two tasks never share a label: where shortening would make them equal,
  # both keep the task name.
  key <- paste(name, method, sep = "\r")
  first <- !duplicated(key)
  shared <- out[first][duplicated(out[first]) | duplicated(out[first], fromLast = TRUE)]
  clash <- restates & out %in% shared
  out[clash] <- paste0(name[clash], " (", label[clash], ")")
  out
}

# Natural order for grouping labels: dates and numbers by value, labels with
# a leading number (60k, 90k, 120k) by that number, other labels as text.
#' @noRd
.mc_plot_level_order <- function(values) {
  labels <- vapply(values, .mc_fmt_identifier, "")
  key <- vapply(values, function(v) {
    if (is.factor(v)) as.numeric(as.integer(v))
    else if (is.numeric(v) || inherits(v, c("Date", "POSIXt"))) as.numeric(v)
    else NA_real_
  }, numeric(1))
  if (!all(is.finite(key))) {
    lead <- suppressWarnings(as.numeric(sub("^\\s*(-?[0-9.]+).*$", "\\1", labels)))
    key <- if (all(is.finite(lead))) lead else rep(NA_real_, length(labels))
  }
  ord <- if (all(is.finite(key))) order(key, labels) else order(labels)
  unique(labels[ord])
}

# One row per estimate plus one placeholder row for each task that failed or
# returned no estimate, so the figure keeps its place.
#' @noRd
.mc_plot_rows <- function(x, tasks) {
  # The figure keeps failed tasks, so tidy()'s warning about omitting them
  # does not apply.
  table <- .mc_tidy_selection_table(x, tasks, warn_failed = FALSE)
  applicable <- attr(table, "group_applicable", exact = TRUE)
  rows <- as.data.frame(table, stringsAsFactors = FALSE)
  attr(rows, "group_applicable") <- NULL
  if (is.null(applicable)) applicable <- rep(list(character()), nrow(rows))
  rows$.glab <- lapply(seq_len(nrow(rows)), function(i) {
    cols <- applicable[[i]]
    stats::setNames(vapply(cols, function(col) .mc_fmt_identifier(rows[[col]][i]), ""), cols)
  })
  if ("selected" %in% names(rows)) rows <- rows[!rows$selected %in% FALSE, , drop = FALSE]
  if (!"directional" %in% names(rows)) rows$directional <- FALSE
  rows$.status <- ifelse(is.finite(rows$estimate), "estimate", "undefined")

  diag <- .mc_diagnostic_frame(tasks, x)
  empty <- is.finite(diag$n_estimated) & diag$n_estimated == 0
  # A placeholder row stands for a failed or empty task that has no row in
  # the table; an empty task whose rows carry missing estimates keeps them.
  key <- function(spec, glab) paste(spec, paste(names(glab), glab, sep = "=", collapse = "\r"), sep = "\t")
  row_key <- vapply(seq_len(nrow(rows)), function(i) key(rows$name[i], rows$.glab[[i]]), "")
  task_key <- vapply(tasks, function(task) {
    key(task$specification, vapply(task$group %||% list(), .mc_fmt_identifier, ""))
  }, "")
  odd <- which((diag$status != "success" | empty) & !task_key %in% row_key)
  if (length(odd)) {
    holders <- rows[rep(NA_integer_, length(odd)), , drop = FALSE]
    for (k in seq_along(odd)) {
      task <- tasks[[odd[k]]]
      vars <- task$vars
      difference <- task$estimator %in% .mc_plot_difference_ids
      holders$name[k] <- task$specification
      holders$method[k] <- task$estimator
      holders$domain[k] <- task$domain
      holders$item1[k] <- if (length(vars) == 2L) vars[1L] else NA_character_
      holders$item2[k] <- if (length(vars) == 2L) vars[2L] else NA_character_
      holders$scale[k] <- if (difference) "measurement difference" else "coefficient"
      holders$statistic[k] <- if (difference) "bias" else NA_character_
      holders$directional[k] <- FALSE
      holders$.glab[k] <- list(vapply(task$group %||% list(), .mc_fmt_identifier, ""))
      for (g in names(task$group)) {
        if (g %in% names(holders)) holders[[g]][k] <- task$group[[g]]
      }
      holders$.status[k] <- if (diag$status[odd[k]] != "success") {
        "failed"
      } else if (grepl("empty thresholded", diag$diagnostic[odd[k]] %||% "")) {
        "none retained"
      } else {
        "undefined"
      }
    }
    rows <- rbind(rows, holders)
  }
  rows$.difference <- rows$scale %in% "measurement difference"
  rownames(rows) <- NULL
  # A placeholder keeps the measurement unit of its specification, so a
  # failed group stays in the same panel.
  if ("measurement_unit" %in% names(rows)) {
    lost <- rows$.status != "estimate" & is.na(rows$measurement_unit)
    known <- !is.na(rows$measurement_unit)
    rows$measurement_unit[lost] <- rows$measurement_unit[known][match(rows$name[lost], rows$name[known])]
  }

  # Diagnostics that qualify a drawn estimate, for the caption. A missing
  # interval is flagged only on rows without one.
  task_of <- match(vapply(seq_len(nrow(rows)), function(i) key(rows$name[i], rows$.glab[[i]]), ""), task_key)
  signals <- strsplit(ifelse(is.na(task_of), "", diag$diagnostic[task_of] %||% ""), " | ", fixed = TRUE)
  no_ci <- !(is.finite(rows$lwr) & is.finite(rows$upr))
  rows$.flag <- vapply(seq_len(nrow(rows)), function(i) {
    f <- intersect(signals[[i]], .mc_plot_flag_signals)
    if (!no_ci[i]) f <- setdiff(f, "unavailable interval")
    paste(f, collapse = "|")
  }, "")
  rows$.flag[rows$.status != "estimate"] <- ""

  group_cols <- unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE))
  attr(rows, "levels_of") <- lapply(stats::setNames(group_cols, group_cols), function(g) {
    values <- Filter(function(v) !is.null(v) && length(v) == 1L && !is.na(v),
                     lapply(tasks, function(task) task$group[[g]]))
    if (!length(values)) return(character())
    .mc_plot_level_order(values)
  })
  # Every estimate that a successful task could not define (for example a
  # constant column in one group) is counted for the caption, drawn or not.
  none_kept <- grepl("empty thresholded", diag$diagnostic %||% rep("", nrow(diag)))
  missing <- pmax(0, diag$n_estimands - diag$n_estimated)
  attr(rows, "n_undefined") <- sum(missing[diag$status == "success" & !none_kept], na.rm = TRUE)
  rows
}

# ---------------------------------------------------------------------------
# Ordered grouping column for profiles
# ---------------------------------------------------------------------------

# A grouping column can be a profile axis when its values are ordered (Date,
# date-time, number, ordered factor) and it has at least four distinct
# values. Repeated CIA reports its time condition in `scenario`. `auto` is
# TRUE when every row carries the column and the series fit the panels: at
# most three per specification and six specifications (colour tells them
# apart), or at most twelve in all (one panel each).
#' @noRd
.mc_plot_time_column <- function(rows, tasks) {
  none <- list(column = NULL, auto = FALSE)
  candidates <- names(attr(rows, "levels_of") %||% list())
  ordered <- vapply(candidates, function(g) {
    v <- rows[[g]]
    (inherits(v, c("Date", "POSIXt")) || is.numeric(v) || is.ordered(v)) &&
      length(unique(v[!is.na(v)])) >= 4L
  }, logical(1))
  column <- candidates[ordered]
  if (!length(column) && "scenario" %in% names(rows) && all(rows$method %in% "cia_rm")) {
    numeric_scenario <- suppressWarnings(as.numeric(as.character(rows$scenario)))
    if (all(is.finite(numeric_scenario)) && length(unique(numeric_scenario)) >= 3L) {
      column <- "scenario"
    }
  }
  automatic <- length(column) > 0L
  if (!automatic) {
    # An explicit type = "profile" may use any grouping column with two or
    # more values, placed in level order.
    n_any <- vapply(candidates, function(g) length(unique(rows[[g]][!is.na(rows[[g]])])), integer(1))
    column <- candidates[n_any >= 2L]
  }
  if (!length(column)) return(none)
  # Prefer the column with the most distinct values.
  n_values <- vapply(column, function(g) length(unique(rows[[g]][!is.na(rows[[g]])])), integer(1))
  column <- column[which.max(n_values)]
  value <- rows[[column]]
  if (identical(column, "scenario")) value <- suppressWarnings(as.numeric(as.character(value)))
  if (!automatic && !(inherits(value, c("Date", "POSIXt")) || is.numeric(value))) {
    labels <- ifelse(is.na(value), NA_character_, vapply(value, .mc_fmt_identifier, ""))
    value <- factor(labels, levels = attr(rows, "levels_of")[[column]])
  }
  covered <- !is.na(value)
  series <- .mc_plot_series_key(rows, column)
  per_spec <- tapply(series[covered], rows$name[covered], function(s) length(unique(s)))
  # Up to three series share a panel by colour; more become one panel per
  # series, which stays readable up to twelve panels.
  n_specs <- length(unique(rows$name))
  fits_panels <- all(per_spec <= 3L) && n_specs <= 6L || sum(per_spec) <= 12L
  auto <- automatic && all(covered) && fits_panels
  list(column = column, value = value, auto = auto, ordered = automatic)
}

# Series within a specification: the other grouping columns, variants and
# pairs.
#' @noRd
.mc_plot_series_key <- function(rows, column) {
  others <- setdiff(names(attr(rows, "levels_of") %||% list()), column)
  pieces <- lapply(others, function(g) {
    lab <- vapply(rows$.glab, function(l) if (g %in% names(l)) paste(g, l[[g]]) else "", "")
    lab
  })
  pair <- ifelse(is.na(rows$item1), "",
                 paste(pmin(rows$item1, rows$item2), pmax(rows$item1, rows$item2)))
  n_pairs <- length(unique(pair[nzchar(pair)]))
  if (n_pairs > 1L) pieces <- c(pieces, list(ifelse(rows$.difference | is.na(rows$item1), "",
                                                    paste(rows$item1, "and", rows$item2))))
  if (!length(pieces)) return(rep("", nrow(rows)))
  out <- do.call(paste, c(pieces, sep = "\r"))
  out <- gsub("^\r+|\r+$", "", gsub("\r+", "\r", out))
  gsub("\r", ", ", out)
}

# ---------------------------------------------------------------------------
# Forest table
# ---------------------------------------------------------------------------

# Layout of the forest table: sections (panels), header rows, row positions,
# colour and dodge offsets. Returned as a data frame with attributes so that
# it can be tested without drawing.
#' @noRd
.mc_plot_layout <- function(rows, stratum_colour = TRUE) {
  levels_of <- attr(rows, "levels_of") %||% list()
  n <- nrow(rows)
  difference <- rows$.difference
  unit <- ifelse(is.na(rows$measurement_unit %||% rep(NA, n)), "measurement units", rows$measurement_unit)
  rows$.unit_label <- unit
  rows$.section <- ifelse(difference, paste0("difference:", unit),
                          ifelse(rows$scale %in% "raw HSIC", "raw", "coefficient"))
  rows$.family <- .mc_plot_family(rows$domain)
  rows$.spec <- .mc_plot_spec_label(rows$name, rows$method)
  # ASCII only: pdf() cannot encode an en dash, a minus sign or an arrow.
  sep <- ifelse(difference, " - ", ifelse(rows$directional %in% TRUE, " -> ", " and "))
  # Coefficients for several raters (Fleiss kappa, Krippendorff alpha) name
  # their rater set in `panel`.
  raters <- if ("panel" %in% names(rows)) ifelse(is.na(rows$item1), rows$panel, NA_character_) else rep(NA_character_, n)
  rows$.pair <- ifelse(is.na(rows$item1), raters, paste0(rows$item1, sep, rows$item2))
  unordered <- ifelse(is.na(rows$item1), raters,
                      paste(pmin(rows$item1, rows$item2), pmax(rows$item1, rows$item2), sep = "\r"))
  pair_keys <- unique(unordered[!is.na(unordered)])
  coefficient_pairs <- unique(unordered[!difference & !is.na(unordered)])
  spec_pairs <- tapply(rows$.pair[!difference], rows$.spec[!difference],
                       function(p) length(unique(p[!is.na(p)])))
  spec_pairs <- spec_pairs[rows$.spec]
  spec_pairs[is.na(spec_pairs)] <- 0L
  show_pair <- !difference & (length(coefficient_pairs) > 1L | spec_pairs > 1L)

  group_cols <- names(levels_of)
  n_levels <- lengths(levels_of)
  candidates <- group_cols[n_levels >= 2L & n_levels <= 3L]
  stratum <- if (length(candidates) && stratum_colour) candidates[which.min(n_levels[candidates])] else NULL

  variant_cols <- intersect(c("scenario", "schedule"), names(rows))
  variant_cols <- variant_cols[vapply(rows[variant_cols], function(col) {
    is.character(col) || is.factor(col)
  }, logical(1))]
  variant <- if (length(variant_cols)) {
    apply(rows[variant_cols], 1L, function(v) paste(v[!is.na(v) & nzchar(v)], collapse = ", "))
  } else rep("", n)
  # Repeated CIA reports one estimate per time condition.
  timed <- rows$method %in% "cia_rm" & nzchar(variant)
  variant[timed] <- paste("time", variant[timed])
  rows$.unit <- vapply(seq_len(n), function(i) {
    g <- rows$.glab[[i]]
    g <- g[setdiff(names(g), stratum)]
    parts <- c(unname(g), variant[i], if (isTRUE(show_pair[i])) rows$.pair[i])
    paste(parts[!is.na(parts) & nzchar(parts)], collapse = ", ")
  }, "")

  level_index <- vapply(group_cols, function(g) {
    vapply(rows$.glab, function(lab) {
      if (g %in% names(lab)) match(lab[[g]], levels_of[[g]]) else 0L
    }, integer(1))
  }, integer(n))
  if (!is.matrix(level_index)) level_index <- matrix(level_index, nrow = n)
  sort_cols <- c(lapply(seq_len(ncol(level_index)), function(j) level_index[, j]),
                 list(match(variant, unique(variant)), match(rows$.pair, unique(rows$.pair)), seq_len(n)))
  rows$.rank <- order(do.call(order, sort_cols))

  colour_by <- "none"
  colour_levels <- "estimate"
  rows$.colour <- rep("estimate", n)
  coef_rows <- !difference & !is.na(unordered)
  pair_sets <- tapply(unordered[coef_rows], rows$.spec[coef_rows], function(u) paste(sort(unique(u)), collapse = "\n"))
  pair_mode <- is.null(stratum) && !length(group_cols) && length(pair_sets) >= 4L &&
    length(unique(pair_sets)) == 1L && length(coefficient_pairs) %in% 2:3 &&
    !any(rows$directional[coef_rows] %in% TRUE) && all(!is.na(rows$item1[!difference]))
  if (pair_mode) {
    # Many estimators on the same two or three pairs: rows are estimators
    # and colour marks the pair.
    colour_by <- "pair"
    pair_label <- ifelse(is.na(rows$item1), NA_character_, paste(rows$item1, "and", rows$item2))
    rows$.colour <- ifelse(difference, "difference", pair_label)
    colour_levels <- c(unique(pair_label[!difference]), if (any(difference)) "difference")
    rows$.unit[!difference] <- ""
  } else if (!is.null(stratum)) {
    v <- vapply(rows$.glab, function(lab) if (stratum %in% names(lab)) lab[[stratum]] else NA_character_, "")
    colour_by <- "stratum"
    rows$.colour <- ifelse(is.na(v), "overall", v)
    colour_levels <- c(levels_of[[stratum]], if (anyNA(v)) "overall")
  } else if (any(!difference)) {
    # Estimators that share their rows (pairs or groups) are drawn on the
    # same rows, whatever their family.
    units <- split(rows$.unit[!difference], rows$.spec[!difference])
    several <- lengths(lapply(units, unique)) > 1L
    signature <- vapply(units, function(u) paste(sort(unique(u)), collapse = "\r"), "")
    if (any(duplicated(signature[several])) && length(units) <= 6L) {
      colour_by <- "estimator"
      rows$.colour <- rows$.spec
      colour_levels <- c(unique(rows$.spec[!difference]), if (any(difference)) "difference")
      rows$.colour[difference] <- "difference"
      # One block of rows: estimator families are named in the legend.
      rows$.family[!difference] <- "Estimates"
    }
  }

  several_units <- tapply(rows$.unit[!difference], rows$.spec[!difference],
                          function(u) length(unique(u)) > 1L)
  multi <- unname(several_units[rows$.spec]) %in% TRUE
  in_coefficients <- !difference & rows$.section == "coefficient"
  # Single-row specifications on different pairs: each pair becomes a
  # sub-header with the specifications as its rows, instead of repeating
  # long "name (Method), a and b" labels.
  pair_headers <- colour_by == "none" && any(in_coefficients) && !any(multi[in_coefficients]) &&
    length(unique(rows$.pair[in_coefficients & !is.na(rows$.pair)])) > 1L &&
    length(unique(rows$.spec[in_coefficients])) > 1L
  if (colour_by == "pair") {
    rows$.sub <- NA_character_
    rows$.row <- rows$.spec
  } else if (colour_by == "estimator") {
    rows$.sub <- NA_character_
    rows$.row <- ifelse(nzchar(rows$.unit), rows$.unit, rows$.spec)
  } else if (pair_headers) {
    rows$.sub <- ifelse(in_coefficients & nzchar(rows$.unit), rows$.unit, NA_character_)
    rows$.row <- rows$.spec
    rows$.family[in_coefficients] <- "Estimates"
  } else {
    rows$.sub <- ifelse(multi, rows$.spec, NA_character_)
    # A single-row specification keeps its pair when pairs differ.
    single <- ifelse(nzchar(rows$.unit) & show_pair, paste0(rows$.spec, ", ", rows$.unit), rows$.spec)
    rows$.row <- ifelse(multi, rows$.unit, single)
  }
  if (any(difference)) {
    pair <- ifelse(is.na(rows$.pair), "", paste0(", ", rows$.pair))
    rows$.family[difference] <- paste0(rows$.spec, pair, " (", unit, ")")[difference]
    rows$.sub[difference] <- NA_character_
    label <- rows$.unit
    if (colour_by == "stratum") {
      lead <- ifelse(rows$.colour == "overall", "overall", paste(stratum, rows$.colour))
      label <- ifelse(nzchar(label), paste(lead, label, sep = ", "), lead)
    }
    label[!nzchar(label)] <- "Bias and limits"
    rows$.row[difference] <- label[difference]
  }

  # Rows with no natural order are sorted by the first specification:
  # several pairs, or one character grouping column with four or more
  # values (factors, numbers and dates keep their order).
  nominal <- length(group_cols) == 1L && n_levels[1L] >= 4L &&
    is.character(rows[[group_cols[1L]]]) && is.null(stratum)
  by_pairs <- colour_by == "estimator" && length(pair_keys) > 1L && !length(group_cols)
  sorted_by <- NULL
  if ((by_pairs || nominal) && any(!difference)) {
    first <- !difference & rows$.spec == rows$.spec[!difference][1L] & rows$.status == "estimate"
    unit_key <- rows$.unit
    score <- tapply(-rows$estimate[first], unit_key[first], function(v) v[1L])
    rank <- match(unit_key, names(score)[order(score, na.last = TRUE)])
    rows$.rank <- ifelse(is.na(rank), n + rows$.rank, rank)
    # The caption says so when the order is visible across two or more rows.
    if (length(score) >= 2L) sorted_by <- rows$.spec[!difference][1L]
  }

  family_order <- c("Association", "Concordance", "Reliability", "Agreement", "Other")
  sections <- unique(rows$.section[order(rows$.section != "coefficient", rows$.section != "raw")])
  key_rows <- list()
  add_key <- function(section, key, label, kind) {
    key_rows[[length(key_rows) + 1L]] <<- data.frame(section = section, key = key, label = label,
                                                     kind = kind, stringsAsFactors = FALSE)
  }
  rows$.key <- NA_character_
  titles <- character()
  for (section in sections) {
    here <- rows$.section == section
    specs_here <- unique(rows$.spec[here])
    # A section with one specification needs no header for it: the panel
    # title names it.
    one_spec <- length(specs_here) == 1L && colour_by == "none" && !grepl("^difference:", section)
    spec_in_title <- one_spec && any(!is.na(rows$.sub[here]))
    if (one_spec) rows$.sub[here] <- NA_character_
    families <- unique(rows$.family[here][order(match(rows$.family[here], family_order, nomatch = 0L),
                                               seq_len(sum(here)))])
    show_family <- length(families) > 1L
    titles[section] <- if (section %in% c("coefficient", "raw")) {
      pieces <- c(
        if (spec_in_title) specs_here,
        if (section == "coefficient" && length(coefficient_pairs) == 1L && !anyNA(rows$item1[here])) {
          first <- which(here)[1L]
          paste(rows$item1[first], "and", rows$item2[first])
        }
      )
      if (section == "raw") "Raw HSIC" else if (length(pieces)) paste(pieces, collapse = ", ") else "Coefficients"
    } else if (!show_family) {
      families
    } else {
      paste0("Differences (", sub("^difference:", "", section), ")")
    }
    indent <- if (show_family) "   " else ""
    for (family in families) {
      in_family <- here & rows$.family == family
      merged <- show_family && length(unique(rows$.spec[in_family])) == 1L &&
        all(!is.na(rows$.sub[in_family]))
      sub_indent <- if (merged) "" else indent
      singles <- in_family & is.na(rows$.sub)
      if (show_family && !any(in_family & !is.na(rows$.sub)) &&
          identical(unique(rows$.row[singles]), "Bias and limits")) {
        key <- paste("R", section, family, "", "Bias and limits")
        add_key(section, key, family, "row")
        rows$.key[singles] <- key
        next
      }
      if (show_family && !merged) add_key(section, paste("F", section, family), family, "header")
      by_rank <- colour_by == "estimator" || one_spec || !section %in% c("coefficient", "raw")
      single_rows <- if (by_rank) {
        unique(rows$.row[singles][order(rows$.rank[singles])])
      } else {
        unique(rows$.row[singles])
      }
      for (r in single_rows) {
        key <- paste("R", section, family, "", r)
        add_key(section, key, paste0(indent, r), "row")
        rows$.key[singles & rows$.row == r] <- key
      }
      for (s in unique(rows$.sub[in_family & !is.na(rows$.sub)])) {
        add_key(section, paste("S", section, family, s), paste0(sub_indent, s), "header")
        mine <- in_family & rows$.sub %in% s
        for (r in unique(rows$.row[mine][order(rows$.rank[mine])])) {
          key <- paste("R", section, family, s, r)
          add_key(section, key, paste0(sub_indent, "   ", r), "row")
          rows$.key[mine & rows$.row == r] <- key
        }
      }
    }
  }
  keys <- do.call(rbind, key_rows)
  keys$y <- rev(seq_len(nrow(keys)))
  keys$bold <- keys$kind == "header"
  rows$.y <- keys$y[match(rows$.key, keys$key)]

  # Several colours on one row are spread around the row centre, using only
  # the colours present in that row; the spread grows with their number but
  # stays well inside the row, so that rows remain visibly grouped.
  rows$.colour <- factor(rows$.colour, levels = colour_levels)
  rows$.offset <- 0
  max_per_row <- 1L
  if (colour_by != "none") {
    for (k in unique(rows$.key)) {
      mine <- rows$.key == k
      present <- colour_levels[colour_levels %in% as.character(rows$.colour[mine])]
      m <- length(present)
      if (m > 1L) {
        half <- min(0.18 + 0.06 * (m - 2L), 0.34)
        slot <- match(as.character(rows$.colour[mine]), present)
        rows$.offset[mine] <- seq(half, -half, length.out = m)[slot]
        max_per_row <- max(max_per_row, m)
      }
    }
  }
  rows$.yd <- rows$.y + rows$.offset

  attr(rows, "keys") <- keys
  attr(rows, "sections") <- sections
  attr(rows, "titles") <- titles
  attr(rows, "colour_by") <- colour_by
  attr(rows, "stratum") <- stratum
  attr(rows, "n_rows") <- sum(!keys$bold)
  attr(rows, "dodged") <- any(rows$.offset != 0)
  attr(rows, "per_row") <- max_per_row
  attr(rows, "sorted_by") <- sorted_by
  attr(rows, "n_undefined") <- attr(rows, "n_undefined") %||% 0
  rows
}

# Coefficient axis: always ends at 1 (or above, for an unbounded scale),
# starts at 0 or below when any value is under 0.5, otherwise just below the
# smallest value so that near-perfect coefficients stay readable.
#' @noRd
.mc_plot_coef_limits <- function(values) {
  values <- values[is.finite(values)]
  if (!length(values)) return(c(0, 1))
  lo <- min(values)
  upper <- max(1, values)
  lower <- if (lo >= 0.5) floor((lo - 0.02) * 20) / 20 else min(0, lo)
  c(lower, upper)
}

# Numbers for the value column. ASCII hyphen for negatives.
#' @noRd
.mc_plot_fmt <- function(x, digits) {
  out <- formatC(x, format = "f", digits = digits)
  out[!is.finite(x)] <- "NA"
  out
}

#' @noRd
.mc_plot_digits <- function(x) {
  top <- max(abs(x[is.finite(x)]), 0)
  if (top == 0) return(2L)
  as.integer(min(3, max(0, 2 - floor(log10(top)))))
}

# Confidence level of the limits of agreement, from loa_level or the
# multiplier of the standard deviation.
#' @noRd
.mc_plot_loa_level <- function(rows) {
  level <- if ("loa_level" %in% names(rows)) rows$loa_level else rep(NA_real_, nrow(rows))
  if ("loa_multiplier" %in% names(rows)) {
    from_k <- 2 * stats::pnorm(rows$loa_multiplier) - 1
    level[is.na(level)] <- from_k[is.na(level)]
  }
  level <- unique(round(level[is.finite(level)], 3))
  if (length(level) == 1L) .mc_fmt_conf_level(level) else NULL
}

# Caption sentence on intervals: printed only when some drawn row has one,
# naming the specifications without one when the two are mixed.
#' @noRd
.mc_plot_ci_note <- function(spec, has_ci, conf_level, lead = "Lines show") {
  if (!any(has_ci)) return(NULL)
  levels <- sort(unique(conf_level[has_ci & is.finite(conf_level)]))
  level <- if (length(levels)) paste0(paste(vapply(levels, .mc_fmt_conf_level, ""), collapse = ", "), " ") else ""
  text <- sprintf("%s %sconfidence intervals", lead, level)
  with <- unique(spec[has_ci])
  without <- setdiff(unique(spec[!has_ci]), with)
  if (!length(without)) return(paste0(text, if (all(has_ci)) " for each estimate", "."))
  listable <- function(x) length(x) <= 3L && !any(grepl(",", x, fixed = TRUE))
  if (length(with) < length(without) && listable(with)) {
    return(sprintf("%s, given only for %s.", text, .mc_plot_and(with)))
  }
  paste0(text, ". ", if (listable(without)) {
    sprintf("There is no interval for %s.", .mc_plot_or(without))
  } else {
    "Rows without lines have no interval."
  })
}

# Caption sentences naming the estimates that failed, are undefined or kept
# no pair, so that a status in the figure is never read as an estimate.
#' @noRd
.mc_plot_status_note <- function(who, status, n_undefined = 0) {
  # Sentences open with fixed words, never with a user-chosen name.
  out <- character()
  failed <- unique(who[status == "failed"])
  if (length(failed)) {
    out <- c(out, if (length(failed) <= 4L) sprintf("Estimation failed for %s.", .mc_plot_and(failed))
                  else sprintf("Estimation failed for %d tasks.", length(failed)))
  }
  drawn <- unique(who[status == "undefined"])
  if (length(drawn)) {
    out <- c(out, if (length(drawn) <= 4L) sprintf("Estimates are undefined for %s.", .mc_plot_and(drawn))
                  else sprintf("%d estimates are undefined.", length(drawn)))
  }
  hidden <- n_undefined - length(drawn)
  if (hidden > 0) {
    out <- c(out, sprintf("%d %sestimate%s %s undefined.", hidden, if (length(drawn)) "further " else "",
                          if (hidden > 1L) "s" else "", if (hidden > 1L) "are" else "is"))
  }
  none <- unique(who[status == "none retained"])
  if (length(none)) {
    out <- c(out, if (length(none) <= 4L) sprintf("No pair passed the threshold for %s.", .mc_plot_and(none))
                  else sprintf("No pair passed the threshold for %d results.", length(none)))
  }
  out
}

#' @noRd
.mc_plot_forest <- function(lay, values = NULL) {
  keys <- attr(lay, "keys")
  sections <- attr(lay, "sections")
  titles <- attr(lay, "titles")
  colour_by <- attr(lay, "colour_by")
  dodged <- isTRUE(attr(lay, "dodged"))
  several <- length(sections) > 1L
  title_levels <- unname(titles[sections])
  lay$.sec <- factor(titles[lay$.section], levels = title_levels)
  keys$.sec <- factor(titles[keys$section], levels = title_levels)
  n_rows <- attr(lay, "n_rows")
  per_row <- attr(lay, "per_row") %||% 1L

  ba <- lay$.difference & lay$statistic %in% c("bias", "loa_lower", "loa_upper") & lay$.status == "estimate"
  points <- lay[!ba & lay$.status == "estimate", , drop = FALSE]
  has_ci <- is.finite(lay$lwr) & is.finite(lay$upr)
  odd <- lay$.status != "estimate"
  if (is.null(lay$.flag)) lay$.flag <- ""

  palette <- .mc_plot_palette
  colour_levels <- levels(lay$.colour)
  colours <- if (colour_by == "none") {
    c(estimate = .mc_plot_ink)
  } else {
    core <- setdiff(colour_levels, c("overall", "difference"))
    v <- stats::setNames(rep_len(palette, length(core)), core)
    if ("overall" %in% colour_levels) v <- c(v, overall = "grey40")
    if ("difference" %in% colour_levels) v <- c(v, difference = .mc_plot_ink)
    v
  }
  legend_keys <- setdiff(names(colours), "difference")
  scale_name <- if (colour_by == "stratum") attr(lay, "stratum") else NULL
  # The legend is drawn when coloured coefficient marks exist. The title
  # line then sits above it.
  has_legend <- colour_by != "none" && nrow(points) > 0L

  # Three decimals when the coefficient axis is zoomed to less than 0.2.
  in_coef <- lay$.section == "coefficient"
  coef_limits <- .mc_plot_coef_limits(c(lay$estimate[in_coef], lay$lwr[in_coef], lay$upr[in_coef]))
  coef_digits <- if (diff(coef_limits) < 0.2) 3L else 2L

  # Coloured coefficient rows print one value per colour, in legend order:
  # in fixed columns for up to three colours, otherwise each row lists its
  # own colours. They are shown for up to three marks per row when the
  # legend still fits in two rows beside the value column.
  text_size <- 2.9
  text_pt <- text_size * ggplot2::.pt
  columns <- colour_by != "none"
  core_colours <- setdiff(colour_levels, "difference")
  in_columns <- columns & lay$.section %in% c("coefficient", "raw")
  present <- core_colours[core_colours %in% as.character(lay$.colour[in_columns])]
  packed <- length(present) > 3L
  step <- if (coef_digits == 3L) 13L else 11L
  n_slots <- if (packed) per_row else length(present)
  label_pt <- 8.8 * max(.mc_plot_text_em(keys$label), 0)
  column_pt <- 8 + text_pt * .mc_plot_text_em(paste0(strrep(" ", max(n_slots - 1L, 0L) * step),
                                                     "-0.", strrep("0", coef_digits)))
  # About 5.3 pt of legend per character, keys included (95 across 7 in).
  beside <- .mc_plot_legend_rows(legend_keys, budget = (504 - 12 - label_pt - column_pt) / 5.3, title = scale_name)
  fits_columns <- per_row <= 3L && beside <= 2L
  show_values <- values %||% (n_rows <= 15L && (!columns || fits_columns))
  use_columns <- isTRUE(show_values) && any(in_columns)
  legend_rows <- if (!has_legend) 0L else if (use_columns) beside else .mc_plot_legend_rows(legend_keys, title = scale_name)

  # A status shares its row with other colours only when the row is dodged;
  # then it names its colour.
  per_key <- tapply(as.character(lay$.colour), lay$.key, function(v) length(unique(v)))
  crowded <- per_key[lay$.key] > 1L
  status_label <- ifelse(crowded, paste(as.character(lay$.colour), lay$.status), lay$.status)
  # On a dodged row the statuses share one label, for example "ICC and
  # Pearson undefined, CCC failed", wrapped to a quarter of the width.
  row_status <- function(i) {
    d <- lay[i, , drop = FALSE]
    d <- d[d$.status != "estimate", , drop = FALSE]
    parts <- vapply(unique(d$.status), function(st) {
      paste(.mc_plot_and(unique(as.character(d$.colour[d$.status == st]))), st)
    }, "")
    paste(parts, collapse = ", ")
  }
  wrap <- function(text) vapply(text, function(s) paste(strwrap(s, width = 24L), collapse = "\n"), "",
                                USE.NAMES = FALSE)

  value_rows <- column_rows <- heads <- status_rows <- NULL
  if (isTRUE(show_values)) {
    standard <- which(!in_columns)
    if (length(standard)) {
      # One label per plotted mark: a Bland-Altman triple, a coefficient or
      # a status.
      mark <- ifelse(ba, paste(lay$.key, lay$.colour), paste0(lay$.key, "\r", seq_len(nrow(lay))))[standard]
      value_rows <- do.call(rbind, lapply(split(standard, factor(mark, levels = unique(mark))), function(i) {
        d <- lay[i, , drop = FALSE]
        first <- d[1L, , drop = FALSE]
        if (first$.status != "estimate") {
          return(data.frame(.sec = first$.sec, .y = first$.yd, label = wrap(status_label[i[1L]]), odd = TRUE,
                            row.names = NULL))
        }
        if (all(d$.difference)) {
          pick <- function(s) d$estimate[match(s, d$statistic)]
          digits <- .mc_plot_digits(lay$estimate[lay$.section == first$.section & ba])
          label <- sprintf("%s (%s, %s)", .mc_plot_fmt(pick("bias"), digits),
                           .mc_plot_fmt(pick("loa_lower"), digits), .mc_plot_fmt(pick("loa_upper"), digits))
        } else {
          digits <- if (first$.section == "raw") .mc_plot_digits(first$estimate) else coef_digits
          label <- .mc_plot_fmt(first$estimate, digits)
          if (is.finite(first$lwr) && is.finite(first$upr)) {
            label <- sprintf("%s [%s, %s]", label, .mc_plot_fmt(first$lwr, digits), .mc_plot_fmt(first$upr, digits))
          }
        }
        data.frame(.sec = first$.sec, .y = first$.yd, label = label, odd = FALSE, row.names = NULL)
      }))
    }
    if (use_columns) {
      # Values sit on the row centre line; spaces (about 0.28 em each) set
      # the columns apart. A colour without an estimate shows NA; a row
      # without any estimate is described.
      column_rows <- do.call(rbind, lapply(unique(lay$.key[in_columns]), function(k) {
        i <- which(lay$.key == k & in_columns)
        d <- lay[i, , drop = FALSE]
        if (all(d$.status != "estimate")) {
          return(data.frame(.sec = d$.sec[1L], .y = d$.y[1L], label = wrap(row_status(i)),
                            .colour = NA_character_, odd = TRUE, row.names = NULL))
        }
        own <- if (packed) present[present %in% as.character(d$.colour)] else present
        slot <- match(as.character(d$.colour), own)
        digits <- if (d$.section[1L] == "raw") .mc_plot_digits(d$estimate) else coef_digits
        text <- ifelse(d$.status == "estimate", .mc_plot_signed(d$estimate, digits), "NA")
        data.frame(.sec = d$.sec, .y = d$.y, label = paste0(strrep(" ", (slot - 1L) * step), text),
                   .colour = as.character(d$.colour), odd = d$.status != "estimate", row.names = NULL)
      }))
    }
    # Column headings sit on each panel's title line (for the first panel
    # of a figure with a legend, on the legend line), never on a row.
    heads <- do.call(rbind, lapply(seq_along(sections), function(j) {
      section <- sections[j]
      here <- lay$.section == section
      ci_levels <- unique(lay$conf_level[here & has_ci & is.finite(lay$conf_level %||% NA)])
      ci <- if (length(ci_levels) == 1L) paste0(" [", .mc_fmt_conf_level(ci_levels), " CI]") else if (any(has_ci[here])) " [CI]" else ""
      head <- if (grepl("^difference:", section)) {
        loa <- .mc_plot_loa_level(lay[here, , drop = FALSE])
        paste0("Bias (", if (!is.null(loa)) paste0(loa, " "), "limits)")
      } else if (use_columns && any(in_columns[here])) {
        "Estimate"
      } else {
        paste0("Estimate", ci)
      }
      data.frame(.sec = factor(title_levels[j], levels = title_levels), label = head,
                 vjust = if (j == 1L && has_legend) -0.55 else -0.3)
    }))
  } else if (any(odd)) {
    # Without a value column, statuses go in the same place, right of the
    # panel and outside the data range.
    keys_odd <- unique(lay$.key[odd])
    status_rows <- do.call(rbind, lapply(keys_odd, function(k) {
      i <- which(lay$.key == k)
      data.frame(.sec = lay$.sec[i[1L]], .y = lay$.y[i[1L]],
                 label = wrap(if (any(crowded[i])) row_status(i) else lay$.status[i[odd[i]]][1L]),
                 odd = TRUE, row.names = NULL)
    }))
  }

  # Axis extent: coefficient panels end at 1 and start at 0 unless every
  # value exceeds 0.5; other panels include 0.
  extent <- do.call(rbind, lapply(sections, function(section) {
    here <- lay$.section == section
    span <- c(lay$estimate[here], lay$lwr[here], lay$upr[here])
    span <- span[is.finite(span)]
    limits <- if (section == "coefficient") .mc_plot_coef_limits(span) else range(c(span, 0))
    data.frame(.sec = factor(unname(titles[section]), levels = title_levels), x = limits)
  }))
  zero <- do.call(rbind, lapply(split(extent, extent$.sec, drop = TRUE), function(e) {
    if (min(e$x) <= 0 && max(e$x) >= 0) data.frame(.sec = e$.sec[1L], x = 0)
  }))
  # Half a row above the first key (clear of the title line) and a little
  # less below the last, more when dodged points need it.
  spread <- max(abs(lay$.offset))
  margin <- c(max(0.4, spread + 0.12), max(0.5, spread + 0.2))
  pad <- keys[rep(seq_len(nrow(keys)), 2L), c(".sec", "y"), drop = FALSE]
  pad$y <- pad$y + rep(c(-margin[1L], margin[2L]), each = nrow(keys))
  lower <- tapply(extent$x, extent$.sec, min)
  upper <- tapply(extent$x, extent$.sec, max)
  pad$x <- ifelse(rep(c(TRUE, FALSE), each = nrow(keys)), lower[as.character(pad$.sec)], upper[as.character(pad$.sec)])

  # Colour alone is safe for three hues; beyond that add shape. Filled
  # shapes of one size: a cross would read as a missing value.
  shapes <- colour_by != "none" && length(setdiff(colour_levels, c("overall", "difference"))) > 3L
  point_size <- if (!dodged) 2.2 else if (shapes) 2.1 else if (per_row == 2L) 1.8 else 1.6
  ci_width <- if (!dodged) 0.55 else 0.45

  p <- ggplot2::ggplot(lay, ggplot2::aes(y = .data$.yd, colour = .data$.colour)) +
    ggplot2::geom_blank(data = pad, ggplot2::aes(x = .data$x, y = .data$y), inherit.aes = FALSE) +
    (if (!is.null(zero)) ggplot2::geom_vline(data = zero, ggplot2::aes(xintercept = .data$x),
                                             colour = "grey60", linewidth = 0.4))
  if (any(ba)) {
    lower <- lay[ba & lay$statistic == "loa_lower", c(".sec", ".yd", ".colour", "estimate")]
    upper <- lay[ba & lay$statistic == "loa_upper", c(".sec", ".yd", ".colour", "estimate")]
    names(lower)[4L] <- "lower"
    names(upper)[4L] <- "upper"
    band <- merge(lower, upper, by = c(".sec", ".yd", ".colour"))
    if (nrow(band)) {
      p <- p + ggplot2::geom_linerange(
        data = band, ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
        linewidth = 3.2, alpha = 0.22, show.legend = FALSE
      )
      ticks <- rbind(
        data.frame(band[c(".sec", ".yd", ".colour")], x = band$lower),
        data.frame(band[c(".sec", ".yd", ".colour")], x = band$upper)
      )
      p <- p + ggplot2::geom_segment(
        data = ticks, ggplot2::aes(x = .data$x, xend = .data$x, y = .data$.yd - 0.22, yend = .data$.yd + 0.22),
        linewidth = 0.7, show.legend = FALSE
      )
    }
  }
  if (any(has_ci)) {
    p <- p + ggplot2::geom_linerange(
      data = lay[has_ci, , drop = FALSE], ggplot2::aes(xmin = .data$lwr, xmax = .data$upr),
      linewidth = ci_width, show.legend = FALSE
    )
  }
  point_aes <- if (shapes) {
    ggplot2::aes(x = .data$estimate, shape = .data$.colour, fill = .data$.colour)
  } else {
    ggplot2::aes(x = .data$estimate)
  }
  if (nrow(points)) {
    p <- p + ggplot2::geom_point(data = points, point_aes, size = point_size)
  }
  if (any(ba)) {
    p <- p + ggplot2::geom_point(data = lay[ba & lay$statistic == "bias", , drop = FALSE],
                                 ggplot2::aes(x = .data$estimate), size = point_size, show.legend = FALSE)
  }

  # Right margin from the widest text in the value column.
  widths <- c(.mc_plot_text_em(c(value_rows$label, column_rows$label, status_rows$label)),
              1.08 * .mc_plot_text_em(heads$label))
  right_margin <- if (length(widths)) 8 + max(widths) * text_pt else 5.5
  column <- rbind(value_rows, status_rows,
                  if (!is.null(column_rows)) column_rows[is.na(column_rows$.colour), c(".sec", ".y", "label", "odd"), drop = FALSE])
  if (!is.null(column) && nrow(column)) {
    p <- p +
      ggplot2::geom_text(data = column[!column$odd, , drop = FALSE],
                         ggplot2::aes(x = Inf, y = .data$.y, label = .data$label),
                         inherit.aes = FALSE, hjust = 0, size = text_size, colour = "grey15") +
      ggplot2::geom_text(data = column[column$odd, , drop = FALSE],
                         ggplot2::aes(x = Inf, y = .data$.y, label = .data$label),
                         inherit.aes = FALSE, hjust = 0, size = text_size, colour = "grey35",
                         fontface = "italic", lineheight = 0.9)
  }
  if (!is.null(column_rows)) {
    # Each value in a darker shade of its colour, for contrast on white.
    coloured <- column_rows[!is.na(column_rows$.colour), , drop = FALSE]
    ink <- .mc_plot_darken(colours[coloured$.colour])
    plain <- !coloured$odd
    if (any(plain)) {
      p <- p + ggplot2::geom_text(data = coloured[plain, , drop = FALSE],
                                  ggplot2::aes(x = Inf, y = .data$.y, label = .data$label),
                                  inherit.aes = FALSE, hjust = 0, size = text_size, colour = ink[plain])
    }
    if (any(!plain)) {
      p <- p + ggplot2::geom_text(data = coloured[!plain, , drop = FALSE],
                                  ggplot2::aes(x = Inf, y = .data$.y, label = .data$label),
                                  inherit.aes = FALSE, hjust = 0, size = text_size, fontface = "italic",
                                  colour = ink[!plain])
    }
  }
  if (!is.null(heads)) {
    p <- p + ggplot2::geom_text(data = heads, ggplot2::aes(x = Inf, y = Inf, label = .data$label, vjust = .data$vjust),
                                inherit.aes = FALSE, hjust = 0, size = text_size, colour = "grey35", fontface = "bold")
  }
  # With a legend, the first panel's title is the title line above it and
  # later panels are titled on a line of their own above each panel.
  plot_title <- NULL
  if (has_legend) {
    if (several || !identical(title_levels[1L], "Coefficients")) plot_title <- title_levels[1L]
    if (several) {
      later <- data.frame(.sec = factor(title_levels[-1L], levels = title_levels), label = title_levels[-1L])
      p <- p + ggplot2::geom_text(data = later, ggplot2::aes(x = -Inf, y = Inf, label = .data$label),
                                  inherit.aes = FALSE, hjust = 0, vjust = -0.3, size = 8.8 / ggplot2::.pt,
                                  fontface = "bold", colour = "grey10")
    }
  }

  who <- vapply(which(odd), function(i) {
    extra <- c(if (colour_by %in% c("stratum", "pair")) as.character(lay$.colour[i]), lay$.unit[i])
    extra <- extra[!is.na(extra) & nzchar(extra)]
    paste0(lay$.spec[i], if (length(extra)) paste0(" (", paste(extra, collapse = ", "), ")"))
  }, "")
  ci_rows <- lay$.status == "estimate" & (!lay$.difference | lay$statistic %in% "bias")
  flags <- lay$.flag
  flags[ci_rows] <- .mc_plot_unlisted_flags(lay$.spec[ci_rows], has_ci[ci_rows], flags[ci_rows])
  flag_rows <- which(ci_rows & nzchar(flags))
  flag_who <- vapply(flag_rows, function(i) {
    extra <- c(if (colour_by %in% c("stratum", "pair")) as.character(lay$.colour[i]), lay$.unit[i])
    extra <- extra[!is.na(extra) & nzchar(extra)]
    paste0(lay$.spec[i], if (length(extra)) paste0(" (", paste(extra, collapse = ", "), ")"))
  }, "")
  loa <- .mc_plot_loa_level(lay[lay$.difference, , drop = FALSE])
  sorted_by <- attr(lay, "sorted_by")
  caption <- c(
    .mc_plot_ci_note(lay$.spec[ci_rows], has_ci[ci_rows], lay$conf_level[ci_rows] %||% rep(NA_real_, sum(ci_rows))),
    if (any(ba)) sprintf("Bars span the %slimits of agreement and the point marks the bias.",
                         if (!is.null(loa)) paste0(loa, " ") else ""),
    if (use_columns && length(present) > 1L) "Values follow the legend order.",
    if (!is.null(sorted_by)) sprintf("Rows are sorted by %s, highest first.", sorted_by),
    .mc_plot_status_note(who, lay$.status[odd], attr(lay, "n_undefined") %||% 0),
    .mc_plot_flag_note(flag_who, flags[flag_rows])
  )
  label_fun <- function(breaks) {
    index <- match(round(breaks, 6), round(keys$y, 6))
    as.expression(lapply(index, function(j) {
      if (is.na(j)) return("")
      if (keys$bold[j]) bquote(bold(.(keys$label[j]))) else keys$label[j]
    }))
  }
  # A lone coefficient panel names its scale on the axis; the title line of
  # a lone raw HSIC or difference panel names its scale and unit already.
  x_label <- if (!several && sections[1L] == "coefficient") "Coefficient"

  p <- p +
    ggplot2::scale_colour_manual(values = colours, drop = FALSE, name = scale_name,
                                 breaks = if (colour_by == "none") NULL else legend_keys) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.06))) +
    ggplot2::scale_y_continuous(breaks = keys$y, labels = label_fun, minor_breaks = NULL,
                                expand = ggplot2::expansion(add = 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = x_label, y = NULL, title = plot_title, caption = .mc_plot_caption(caption)) +
    .mc_plot_theme() +
    ggplot2::theme(
      legend.position = if (has_legend) "top" else "none",
      plot.title.position = "panel",
      plot.margin = ggplot2::margin(4, right_margin, 4, 4)
    )
  if (has_legend) {
    p <- p + ggplot2::guides(colour = ggplot2::guide_legend(nrow = legend_rows, byrow = TRUE))
  }
  if (shapes) {
    shape_values <- stats::setNames(rep_len(c(16, 17, 15, 23, 25, 1, 0), length(colour_levels)), colour_levels)
    p <- p +
      ggplot2::scale_shape_manual(values = shape_values, name = scale_name, breaks = legend_keys) +
      ggplot2::scale_fill_manual(values = colours, name = scale_name, breaks = legend_keys, drop = FALSE) +
      ggplot2::guides(shape = ggplot2::guide_legend(nrow = legend_rows, byrow = TRUE),
                      fill = ggplot2::guide_legend(nrow = legend_rows, byrow = TRUE))
  }
  facet_args <- list(ggplot2::vars(.data$.sec), ncol = 1L, scales = "free")
  new_ggplot <- utils::packageVersion("ggplot2") >= "4.0.0"
  if (several && new_ggplot) facet_args$space <- "free_y"
  facet <- do.call(ggplot2::facet_wrap, facet_args)
  if (several && !new_ggplot) facet <- .mc_facet_free_rows(facet)
  p <- p + facet
  if (has_legend) {
    # Titles are drawn as text, so the strips go; panels keep a title line
    # of space between them.
    p <- p + ggplot2::theme(strip.text = ggplot2::element_blank())
    if (several) p <- p + ggplot2::theme(panel.spacing.y = ggplot2::unit(21, "pt"))
  } else if (!several && identical(title_levels, "Coefficients") && is.null(heads)) {
    # A lone panel titled only "Coefficients" with no value heading needs
    # no title line: the axis title says the same.
    p <- p + ggplot2::theme(strip.text = ggplot2::element_blank())
  }
  attr(p, "legend_rows") <- legend_rows
  attr(p, "row_units") <- sum(vapply(split(keys$y, keys$section), function(y) diff(range(y)) + sum(margin), numeric(1)))
  p
}

# A darker shade of a colour (three quarters of each channel).
#' @noRd
.mc_plot_darken <- function(col, factor = 0.75) {
  if (!length(col)) return(character())
  rgb <- grDevices::col2rgb(col) * factor
  grDevices::rgb(rgb[1L, ], rgb[2L, ], rgb[3L, ], maxColorValue = 255)
}

# Signed numbers for value columns: a space stands in for the minus sign of
# a positive value, so that columns of mixed signs stay aligned.
#' @noRd
.mc_plot_signed <- function(x, digits) {
  out <- .mc_plot_fmt(x, digits)
  ifelse(is.finite(x) & x < 0, out, paste0(" ", out))
}

# Approximate width in em of each label (its widest line) in a sans-serif
# face, used to reserve the right margin for the value column.
#' @noRd
.mc_plot_text_em <- function(x) {
  if (!length(x)) return(numeric())
  char_em <- function(ch) {
    ifelse(ch == " ", 0.278,
    ifelse(ch %in% c(".", ",", ";", ":", "i", "j", "l", "I", "!", "'", "|"), 0.28,
    ifelse(ch %in% c("-", "(", ")", "[", "]", "f", "t", "r"), 0.36,
    ifelse(grepl("[0-9]", ch), 0.556,
    ifelse(ch %in% c("m", "w", "M", "W"), 0.86,
    ifelse(grepl("[A-Z]", ch), 0.68, 0.56))))))
  }
  vapply(strsplit(as.character(x), "\n", fixed = TRUE), function(lines) {
    if (!length(lines)) return(0)
    max(vapply(lines, function(s) sum(char_em(strsplit(s, "", fixed = TRUE)[[1L]])), numeric(1)))
  }, numeric(1))
}

# Caption sentences for drawn estimates that the diagnostics qualify, such
# as a missing interval or a variance component at zero.
#' @noRd
.mc_plot_flag_note <- function(who, flag) {
  if (!length(who)) return(NULL)
  phrases <- list(
    "No interval could be computed for %s." = "unavailable interval",
    "A measurement was constant for %s." = "constant measurement",
    "A variance component was estimated at zero for %s." = "variance component at zero",
    "A convergence problem was reported for %s." = c("model non-convergence", "model convergence"),
    "The model fit was singular or on a boundary for %s." = "boundary variance",
    "Replication was insufficient for %s." = "insufficient replication",
    "Observations may not be independent for %s." = "potential dependence"
  )
  parts <- strsplit(flag, "|", fixed = TRUE)
  out <- character()
  for (sentence in names(phrases)) {
    hit <- unique(who[vapply(parts, function(s) any(phrases[[sentence]] %in% s), logical(1))])
    if (!length(hit)) next
    out <- c(out, sprintf(sentence, if (length(hit) <= 3L) .mc_plot_and(hit) else paste(length(hit), "estimates")))
  }
  out
}

# Diagnostic signals that qualify a drawn estimate. Signals about estimates
# that are not drawn are covered by the status sentences.
.mc_plot_flag_signals <- c("unavailable interval", "constant measurement", "variance component at zero",
                           "model non-convergence", "model convergence", "boundary variance",
                           "insufficient replication", "potential dependence")

# An interval missing from a specification that has none at all is named by
# the interval sentence already; the flag keeps the rest.
#' @noRd
.mc_plot_unlisted_flags <- function(spec, has_ci, flag) {
  if (!any(has_ci)) return(flag)
  listed <- setdiff(unique(spec[!has_ci]), unique(spec[has_ci]))
  drop <- spec %in% listed
  flag[drop] <- vapply(strsplit(flag[drop], "|", fixed = TRUE), function(f) {
    paste(setdiff(f, "unavailable interval"), collapse = "|")
  }, "")
  flag
}

# facet_wrap() gained space = "free_y" in ggplot2 4.0.0. For 3.5.x the
# facet is extended so that each panel row is as tall as its y range, which
# keeps one row pitch across the sections of a forest.
#' @noRd
.mc_facet_free_rows <- function(facet) {
  ggplot2::ggproto(NULL, facet,
    draw_panels = function(self, panels, layout, x_scales, y_scales, ranges, coord, data, theme, params) {
      table <- ggplot2::ggproto_parent(facet, self)$draw_panels(
        panels, layout, x_scales, y_scales, ranges, coord, data, theme, params
      )
      span <- vapply(ranges, function(r) diff(r$y.range), numeric(1))
      cells <- table$layout[grepl("^panel", table$layout$name), , drop = FALSE]
      cells <- cells[order(cells$t), , drop = FALSE]
      if (nrow(cells) == length(span)) table$heights[cells$t] <- grid::unit(span, "null")
      table
    }
  )
}

# Caption sentences run on, wrapped to about 110 characters, the width of
# a 7 inch figure at the caption size.
#' @noRd
.mc_plot_caption <- function(sentences, width = 110L) {
  sentences <- sentences[!is.na(sentences) & nzchar(sentences)]
  if (!length(sentences)) return(NULL)
  text <- paste(sentences, collapse = " ")
  lines <- strwrap(text, width = width)
  # Narrow the wrap while it keeps the same number of lines, so the last
  # line is not a stray word.
  if (length(lines) > 1L) {
    for (w in seq(width - 2L, 60L, by = -2L)) {
      try_lines <- strwrap(text, width = w)
      if (length(try_lines) > length(lines)) break
      lines <- try_lines
      if (nchar(lines[length(lines)]) >= 0.6 * max(nchar(lines))) break
    }
  }
  gsub("\001", " ", paste(lines, collapse = "\n"), fixed = TRUE)
}

#' @noRd
.mc_plot_or <- function(x) {
  if (length(x) <= 1L) return(paste(x, collapse = ""))
  paste(paste(x[-length(x)], collapse = ", "), "or", x[length(x)])
}

#' @noRd
.mc_plot_and <- function(x) {
  if (length(x) <= 1L) return(paste(x, collapse = ""))
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

# Legend rows so that long estimator labels wrap instead of running off the
# page at 7 inches.
#' @noRd
.mc_plot_legend_rows <- function(labels, budget = 95, title = NULL) {
  # About 95 characters of legend text fit across 7 inches, counting about
  # 5 characters for each key and its spacing. Filling by row, each column
  # is as wide as its widest label; a title sits on the left of the first.
  if (length(title) == 1L && !is.na(title) && nzchar(title)) budget <- budget - nchar(title) - 2
  n <- length(labels)
  for (rows in seq_len(n)) {
    cols <- ceiling(n / rows)
    width <- vapply(seq_len(cols), function(j) max(nchar(labels[seq(j, n, by = cols)])), numeric(1))
    if (sum(width + 5) <= budget) return(as.integer(rows))
  }
  as.integer(n)
}

#' @noRd
.mc_plot_theme <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      legend.justification = "left",
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = ggplot2::unit(3, "pt"),
      legend.title = ggplot2::element_text(size = ggplot2::rel(0.9)),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.85)),
      legend.key.height = ggplot2::unit(11, "pt"),
      legend.key.spacing.y = ggplot2::unit(1, "pt"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey94", linewidth = 0.3),
      panel.grid.major.x = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      panel.spacing = ggplot2::unit(0.6, "lines"),
      axis.text.y = ggplot2::element_text(hjust = 0, colour = "grey10"),
      axis.title.x = ggplot2::element_text(colour = "grey20", size = ggplot2::rel(0.9)),
      axis.title.y = ggplot2::element_text(colour = "grey20", size = ggplot2::rel(0.9)),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, colour = "grey10",
                                         margin = ggplot2::margin(2, 0, 3, 0)),
      strip.clip = "off",
      plot.title = ggplot2::element_text(face = "bold", colour = "grey10", size = ggplot2::rel(0.8), hjust = 0,
                                         margin = ggplot2::margin(0, 0, 5, 0)),
      plot.subtitle = ggplot2::element_text(colour = "grey30", size = ggplot2::rel(0.9)),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "grey35", size = ggplot2::rel(0.78)),
      plot.title.position = "plot",
      plot.caption.position = "plot"
    )
}

# ---------------------------------------------------------------------------
# Profile over an ordered grouping column
# ---------------------------------------------------------------------------

#' @noRd
.mc_plot_profile <- function(rows, time) {
  column <- time$column
  keep <- !is.na(time$value)
  dropped <- unique(rows$name[!keep])
  rows <- rows[keep, , drop = FALSE]
  rows$.t <- time$value[keep]
  # Panel titles drop a task name that only abbreviates the method.
  rows$.spec <- .mc_plot_spec_label(rows$name, rows$method, short = TRUE)
  rows$.series <- .mc_plot_series_key(rows, column)
  # Series follow the grouping levels, not the order of the rows.
  levels_of <- attr(rows, "levels_of") %||% list()
  series_rank <- vapply(rows$.glab, function(g) {
    g <- g[setdiff(names(g), column)]
    if (!length(g)) return(0)
    sum(vapply(names(g), function(col) match(g[[col]], levels_of[[col]]) %||% 0L, integer(1)) *
          10^(rev(seq_along(g)) * 3))
  }, numeric(1))
  rows <- rows[order(series_rank, seq_len(nrow(rows))), , drop = FALSE]
  unit <- ifelse(is.na(rows$measurement_unit %||% rep(NA, nrow(rows))), "measurement units", rows$measurement_unit)
  rows$.panel <- ifelse(rows$.difference,
                        paste0(rows$.spec, ", ", rows$item1, " - ", rows$item2, " (", unit, ")"),
                        rows$.spec)
  series_levels <- unique(rows$.series)
  n_series <- length(series_levels)
  one_spec <- length(unique(rows$.panel)) == 1L
  # The title line, above the legend, names the pair. Panels split by
  # series name the specification there too.
  first <- which(!is.na(rows$item1))[1L]
  pairs <- unique(paste(pmin(rows$item1, rows$item2), pmax(rows$item1, rows$item2))[!is.na(rows$item1)])
  pair <- if (length(pairs) == 1L) paste(rows$item1[first], "and", rows$item2[first])
  title <- pair
  if (n_series > 3L) {
    rows$.panel <- if (one_spec) rows$.series else {
      ifelse(nzchar(rows$.series), paste0(rows$.panel, ", ", rows$.series), rows$.panel)
    }
    rows$.series <- ""
    series_levels <- ""
    title <- if (one_spec) paste(c(rows$.spec[1L], pair), collapse = " for ") else pair
  }
  panel_levels <- unique(rows$.panel[order(rows$.difference)])
  n_panels <- length(panel_levels)
  ncol <- if (n_panels <= 3L) 1L else if (n_panels <= 6L) 2L else if (n_panels <= 9L) 3L else 4L
  single <- n_panels == 1L
  stacked <- !single && ncol == 1L
  # Each panel's y-axis title: the scale of its estimates.
  y_titles <- vapply(panel_levels, function(panel) {
    mine <- rows$.panel == panel
    if (any(rows$.difference[mine])) return(paste0("Difference (", unit[mine][1L], ")"))
    if (all(rows$method[mine] %in% c("cia", "cia_rm"))) "CIA" else "Coefficient"
  }, "")
  names(y_titles) <- panel_levels
  if (single) {
    # One panel: its title is the title line.
    title <- if (rows$.difference[1L] || is.null(pair)) panel_levels else paste(panel_levels, pair, sep = ", ")
  }
  rows$.panel <- factor(rows$.panel, levels = panel_levels)
  rows$.series <- factor(rows$.series, levels = series_levels)

  # Series share each visit. A small shift, 1.5% of the axis (one to two
  # days on a date axis), keeps their marks and intervals apart; the lines
  # follow the marks.
  show_colour <- length(series_levels) > 1L
  t <- rows$.t
  t_levels <- if (is.factor(t)) levels(t)
  x0 <- if (is.factor(t)) as.integer(t) else as.numeric(t)
  step <- 0
  if (show_colour) {
    step <- 0.015 * diff(range(x0, finite = TRUE))
    if (inherits(t, "Date")) step <- min(2, max(1, step))
  }
  x <- x0 + (as.integer(rows$.series) - (length(series_levels) + 1) / 2) * step
  as_time <- function(v) {
    if (inherits(t, "Date")) {
      structure(v, class = "Date")
    } else if (inherits(t, "POSIXct")) {
      structure(v, class = c("POSIXct", "POSIXt"), tzone = attr(t, "tzone") %||% "")
    } else {
      v
    }
  }
  rows$.xd <- as_time(x)
  # The left edge of a panel, in the class of the axis.
  x_edge <- as_time(-Inf)

  estimates <- rows[rows$.status == "estimate", , drop = FALSE]
  coefficient <- estimates[!estimates$.difference, , drop = FALSE]
  ba <- estimates[estimates$.difference, , drop = FALSE]
  bias <- ba[ba$statistic == "bias", , drop = FALSE]
  limits <- ba[ba$statistic %in% c("loa_lower", "loa_upper"), , drop = FALSE]
  centre <- rbind(coefficient, bias)
  has_ci <- is.finite(centre$lwr) & is.finite(centre$upr)
  limit_ci <- limits[is.finite(limits$lwr) & is.finite(limits$upr), , drop = FALSE]
  odd <- rows[rows$.status != "estimate", , drop = FALSE]

  colours <- if (show_colour) {
    stats::setNames(.mc_plot_palette[seq_along(series_levels)], series_levels)
  } else {
    stats::setNames(.mc_plot_ink, series_levels)
  }
  # One rule for every y axis: the range of what is drawn (estimates,
  # intervals and limits). Coefficient panels share theirs.
  blank <- NULL
  coef_range <- NULL
  if (nrow(coefficient)) {
    coef_range <- range(c(coefficient$estimate, coefficient$lwr, coefficient$upr), finite = TRUE)
    anchor <- unique(as.character(coefficient$.panel))
    blank <- data.frame(.panel = factor(rep(anchor, each = 2L), levels = panel_levels),
                        y = rep(coef_range, length(anchor)), .xd = rows$.xd[1L])
  }
  # Zero line only where zero lies within a panel's range.
  zero_panels <- unique(c(
    if (!is.null(coef_range) && coef_range[1L] <= 0 && coef_range[2L] >= 0) as.character(unique(coefficient$.panel)),
    unlist(lapply(split(ba, ba$.panel, drop = TRUE), function(d) {
      r <- range(c(d$estimate, d$lwr, d$upr), finite = TRUE)
      if (r[1L] <= 0 && r[2L] >= 0) as.character(d$.panel[1L])
    }))
  ))

  p <- ggplot2::ggplot(centre, ggplot2::aes(x = .data$.xd, y = .data$estimate, colour = .data$.series,
                                            group = .data$.series))
  if (!is.null(blank)) {
    p <- p + ggplot2::geom_blank(data = blank, ggplot2::aes(x = .data$.xd, y = .data$y), inherit.aes = FALSE)
  }
  if (length(zero_panels)) {
    p <- p + ggplot2::geom_hline(data = data.frame(.panel = factor(zero_panels, levels = panel_levels), y = 0),
                                 ggplot2::aes(yintercept = .data$y), colour = "grey60", linewidth = 0.4)
  }
  loa <- .mc_plot_loa_level(rows[rows$.difference, , drop = FALSE])
  loa_key <- paste0(if (!is.null(loa)) paste0(loa, " ") else "", "limits of agreement")
  keyed <- nrow(limits) > 0L
  if (keyed) {
    # Gaps at failed tasks, as for the bias.
    gaps <- odd[odd$.difference, , drop = FALSE]
    if (nrow(gaps)) {
      gaps <- gaps[rep(seq_len(nrow(gaps)), 2L), , drop = FALSE]
      gaps$statistic <- rep(c("loa_lower", "loa_upper"), each = nrow(gaps) / 2L)
    }
    limit_path <- rbind(limits, gaps)
    limit_path <- limit_path[order(limit_path$.panel, limit_path$.series, limit_path$statistic,
                                   as.numeric(limit_path$.xd)), , drop = FALSE]
    limit_path$.key <- loa_key
    p <- p + ggplot2::geom_line(data = limit_path,
                                ggplot2::aes(group = interaction(.data$.series, .data$statistic),
                                             linetype = .data$.key),
                                linewidth = 0.5, na.rm = TRUE, show.legend = c(colour = FALSE, linetype = TRUE))
    if (nrow(limit_ci)) {
      p <- p + ggplot2::geom_linerange(data = limit_ci, ggplot2::aes(ymin = .data$lwr, ymax = .data$upr),
                                       linewidth = 0.4, alpha = 0.45, show.legend = FALSE)
    }
  }
  if (any(has_ci)) {
    p <- p + ggplot2::geom_linerange(data = centre[has_ci, , drop = FALSE],
                                     ggplot2::aes(ymin = .data$lwr, ymax = .data$upr),
                                     linewidth = 0.5, alpha = 0.6, show.legend = FALSE)
  }
  # Lines join estimates only along an ordered axis, and break where a task
  # failed or was undefined. The bias line is named in the legend beside
  # the limits.
  if (!isFALSE(time$ordered)) {
    path <- rbind(centre, odd[!odd$.difference | odd$statistic %in% "bias", , drop = FALSE])
    path <- path[order(path$.panel, path$.series, as.numeric(path$.xd)), , drop = FALSE]
    coef_path <- path[!path$.difference, , drop = FALSE]
    bias_path <- path[path$.difference, , drop = FALSE]
    if (nrow(coef_path)) {
      p <- p + ggplot2::geom_line(data = coef_path, linewidth = 0.5, alpha = 0.9, na.rm = TRUE)
    }
    if (nrow(bias_path)) {
      if (keyed) {
        bias_path$.key <- "Bias"
        p <- p + ggplot2::geom_line(data = bias_path, ggplot2::aes(linetype = .data$.key), linewidth = 0.5,
                                    alpha = 0.9, na.rm = TRUE)
      } else {
        p <- p + ggplot2::geom_line(data = bias_path, linewidth = 0.5, alpha = 0.9, na.rm = TRUE)
      }
    }
  }
  p <- p + ggplot2::geom_point(size = 1.8, alpha = 0.85)
  if (nrow(odd)) {
    odd$y <- -Inf
    p <- p + ggplot2::geom_text(data = odd, ggplot2::aes(y = .data$y, label = .data$.status),
                                vjust = -0.6, size = 2.6, fontface = "italic", show.legend = FALSE)
  }
  if (inherits(t, "Date")) {
    p <- p + ggplot2::scale_x_date(labels = function(d) trimws(format(d, "%e %b")))
  } else if (is.factor(t)) {
    p <- p + ggplot2::scale_x_continuous(breaks = seq_along(t_levels), labels = t_levels, minor_breaks = NULL)
  } else if (is.numeric(t) && length(unique(t)) <= 12L) {
    p <- p + ggplot2::scale_x_continuous(breaks = sort(unique(t)), minor_breaks = NULL)
  }
  # "\001" holds a space that the caption wrap must not break ("17 Jul").
  t_label <- function(v) if (inherits(v, "Date")) trimws(format(v, "%e\001%b")) else as.character(v)
  place <- paste0(t_label(odd$.t), ifelse(nzchar(as.character(odd$.series)),
                                          paste0(" (", as.character(odd$.series), ")"), ""))
  who <- paste(odd$.spec, "at", place)
  drawn_ci <- has_ci | centre$.spec %in% limit_ci$.spec
  flags <- .mc_plot_unlisted_flags(centre$.spec, drawn_ci, centre$.flag %||% rep("", nrow(centre)))
  flagged <- centre[nzchar(flags), , drop = FALSE]
  flag_who <- paste0(flagged$.spec, " at ", t_label(flagged$.t),
                     ifelse(nzchar(as.character(flagged$.series)), paste0(" (", as.character(flagged$.series), ")"), ""))
  caption <- c(
    .mc_plot_ci_note(centre$.spec, drawn_ci,
                     centre$conf_level %||% rep(NA_real_, nrow(centre)), lead = "Vertical lines show"),
    if (length(unique(place)) == 1L) {
      # One visit and series: name it once.
      c(if (any(odd$.status == "failed")) {
          sprintf("Estimation failed at %s for %s.", place[1L], .mc_plot_and(unique(odd$.spec[odd$.status == "failed"])))
        },
        if (any(odd$.status == "undefined")) {
          sprintf("Estimates are undefined at %s for %s.", place[1L],
                  .mc_plot_and(unique(odd$.spec[odd$.status == "undefined"])))
        })
    } else {
      .mc_plot_status_note(who, odd$.status)
    },
    .mc_plot_flag_note(flag_who, flags[nzchar(flags)]),
    if (length(dropped)) sprintf("Estimates with no %s are not shown (%s).", column, .mc_plot_and(dropped))
  )
  x_title <- if (identical(column, "scenario")) "time" else column
  has_legend <- show_colour || keyed
  p <- p +
    ggplot2::scale_colour_manual(values = colours, name = NULL,
                                 breaks = if (show_colour) series_levels else NULL) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = x_title, title = title, caption = .mc_plot_caption(caption)) +
    .mc_plot_theme() +
    ggplot2::theme(legend.position = if (has_legend) "top" else "none",
                   plot.title.position = "panel",
                   panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = 0.3))
  if (single) {
    p <- p + ggplot2::labs(y = unname(y_titles[1L]))
  } else if (stacked) {
    # Stacked panels: the strip on the left is each panel's y-axis title and
    # the panel title sits on a line of its own above the panel.
    p <- p +
      ggplot2::facet_wrap(ggplot2::vars(.data$.panel), ncol = 1L, scales = "free_y", strip.position = "left",
                          labeller = ggplot2::as_labeller(y_titles)) +
      ggplot2::geom_text(data = data.frame(.panel = factor(panel_levels, levels = panel_levels), label = panel_levels,
                                           .xd = rep(x_edge, length(panel_levels))),
                         ggplot2::aes(x = .data$.xd, y = Inf, label = .data$label), inherit.aes = FALSE,
                         hjust = 0, vjust = -0.45, size = 8.8 / ggplot2::.pt, fontface = "bold", colour = "grey10") +
      ggplot2::labs(y = NULL) +
      ggplot2::theme(
        strip.placement = "outside",
        strip.text.y.left = ggplot2::element_text(angle = 90, face = "plain", colour = "grey20", size = 9.9,
                                                  hjust = 0.5, margin = ggplot2::margin(0, 3, 0, 0)),
        panel.spacing.y = ggplot2::unit(19, "pt"),
        legend.box.spacing = ggplot2::unit(17, "pt")
      )
    # The first panel title needs the same room below the title line when
    # there is no legend.
    if (!has_legend && !is.null(title)) {
      p <- p + ggplot2::theme(plot.title = ggplot2::element_text(margin = ggplot2::margin(0, 0, 17, 0)))
    } else if (!has_legend) {
      p <- p + ggplot2::theme(plot.margin = ggplot2::margin(17, 5.5, 4, 4))
    }
  } else {
    coefficient_only <- !any(rows$.difference)
    p <- p +
      ggplot2::facet_wrap(ggplot2::vars(.data$.panel), ncol = ncol, scales = if (coefficient_only) "fixed" else "free_y") +
      ggplot2::labs(y = if (length(unique(y_titles)) == 1L) unname(y_titles[1L]))
  }
  if (keyed) {
    p <- p + ggplot2::scale_linetype_manual(values = stats::setNames(c("solid", "22"), c("Bias", loa_key)),
                                            breaks = c("Bias", loa_key), name = NULL) +
      ggplot2::guides(colour = ggplot2::guide_legend(order = 1L),
                      linetype = ggplot2::guide_legend(order = 2L, override.aes = list(colour = "grey30")))
  }
  p
}

# ---------------------------------------------------------------------------
# Bland-Altman small multiples
# ---------------------------------------------------------------------------

# Observed pairs behind a Bland-Altman type fit: columns item1, item2, mean
# and diff, where diff is item1 - item2 for the stated items. NULL when the
# fit keeps no pairs. Package version: an internal S3 generic with one
# method per class, next to each class's plot method.
#' @noRd
.mc_ba_points <- function(fit) {
  if (inherits(fit, "ba_matrix")) {
    m <- fit$methods
    if (is.null(fit$data_wide) || length(m) < 2L) return(NULL)
    mode <- as.integer(fit$mode %||% 1L)
    out <- list()
    for (i in seq_len(length(m) - 1L)) for (j in seq.int(i + 1L, length(m))) {
      a <- fit$data_wide[[i]]
      b <- fit$data_wide[[j]]
      keep <- !is.na(a) & !is.na(b)
      if (!any(keep)) next
      first <- if (identical(mode, 2L)) m[j] else m[i]
      second <- if (identical(mode, 2L)) m[i] else m[j]
      diff <- if (identical(mode, 2L)) b[keep] - a[keep] else a[keep] - b[keep]
      out[[length(out) + 1L]] <- data.frame(item1 = first, item2 = second, mean = (a[keep] + b[keep]) / 2,
                                            diff = diff, variant = NA_character_)
    }
    return(if (length(out)) do.call(rbind, out))
  }
  if (inherits(fit, c("ba", "ba_repeated"))) {
    if (is.null(fit$means) || is.null(fit$diffs)) return(NULL)
    return(data.frame(item1 = NA_character_, item2 = NA_character_, mean = as.numeric(fit$means),
                      diff = as.numeric(fit$diffs), variant = NA_character_))
  }
  if (inherits(fit, c("agreement_rm_avg", "agreement_rm_visit"))) {
    pairs <- attr(fit, "plot_pairs", exact = TRUE)
    if (is.null(pairs)) return(NULL)
    if (is.data.frame(pairs)) pairs <- list(pairs)
    out <- lapply(seq_along(pairs), function(k) {
      d <- pairs[[k]]
      if (is.null(d) || !nrow(d)) return(NULL)
      data.frame(item1 = NA_character_, item2 = NA_character_, mean = d$mean, diff = d$difference,
                 variant = names(pairs)[k] %||% NA_character_)
    })
    out <- do.call(rbind, out)
    return(if (!is.null(out) && nrow(out)) out)
  }
  NULL
}

# Panels: one per task, pair and schedule.
#' @noRd
.mc_plot_ba_frames <- function(x, tasks, rows) {
  ba_rows <- rows[rows$.difference & rows$.status == "estimate", , drop = FALSE]
  out <- list()
  for (task in tasks) {
    if (!task$estimator %in% .mc_plot_difference_ids || !identical(task$status, "success")) next
    pts <- .mc_ba_points(.mc_task_fit(x, task))
    if (is.null(pts)) return(NULL)
    mine <- ba_rows$name == task$specification
    for (g in names(task$group)) {
      mine <- mine & vapply(seq_len(nrow(ba_rows)), function(i) {
        isTRUE(.mc_value_equal(ba_rows[[g]][i], task$group[[g]]))
      }, logical(1))
    }
    here <- ba_rows[mine, , drop = FALSE]
    if (!nrow(here)) next
    if ("schedule" %in% names(here) && any(!is.na(pts$variant))) {
      here$.variant <- here$schedule
    } else {
      here$.variant <- NA_character_
      pts$variant <- NA_character_
    }
    pairs <- unique(here[c("item1", "item2", ".variant")])
    for (k in seq_len(nrow(pairs))) {
      a <- pairs$item1[k]
      b <- pairs$item2[k]
      v <- pairs$.variant[k]
      p <- if (all(is.na(pts$item1))) pts else {
        same <- pts$item1 == a & pts$item2 == b
        flip <- pts$item1 == b & pts$item2 == a
        q <- pts[same | flip, , drop = FALSE]
        q$diff[flip[same | flip]] <- -q$diff[flip[same | flip]]
        q
      }
      if (!is.na(v)) p <- p[p$variant %in% v, , drop = FALSE]
      lines <- here[here$item1 == a & here$item2 == b & (is.na(v) | here$.variant %in% v), , drop = FALSE]
      glab <- lines$.glab[[1L]]
      out[[length(out) + 1L]] <- list(
        spec = .mc_plot_spec_label(task$specification, task$estimator),
        group = paste(paste(names(glab), glab), collapse = ", "),
        variant = if (is.na(v)) "" else v,
        item1 = a, item2 = b,
        unit = if (is.na(lines$measurement_unit[1L] %||% NA)) "measurement units" else lines$measurement_unit[1L],
        points = p, lines = lines
      )
    }
  }
  out
}

#' @noRd
.mc_plot_ba_panels <- function(x, tasks, rows) {
  frames <- .mc_plot_ba_frames(x, tasks, rows)
  if (is.null(frames)) return(Inf)
  length(frames)
}

#' @noRd
.mc_plot_bland_altman <- function(x, tasks, rows) {
  frames <- .mc_plot_ba_frames(x, tasks, rows)
  if (is.null(frames) || !length(frames)) {
    abort_bad_arg("type", message = "these agreement fits keep no observed pairs; use type = \"agreement\".")
  }
  # Panel labels keep only the parts that differ between panels; the rest
  # goes to the subtitle and axis titles.
  part <- function(field) vapply(frames, `[[`, "", field)
  name <- vapply(frames, function(f) f$lines$name[1L], "")
  method <- vapply(frames, function(f) f$lines$method[1L], "")
  spec <- part("spec")
  group <- part("group")
  variant <- part("variant")
  pair <- paste(part("item1"), "-", part("item2"))
  unit <- part("unit")
  same_unit <- length(unique(unit)) == 1L
  varies <- function(p) length(unique(p)) > 1L
  spec_part <- if (varies(method)) spec else name
  pair_part <- if (same_unit) pair else paste0(pair, " (", unit, ")")
  pieces <- list(spec_part, group, variant, pair_part)
  varying <- vapply(pieces, varies, logical(1))
  if (!same_unit) varying[4L] <- TRUE
  # Up to three panels are wide enough to name the fit in each title, which
  # saves a title line above them.
  if (!varying[1L] && length(frames) <= 3L) {
    pieces[[1L]] <- spec
    varying[1L] <- TRUE
  }
  n_obs <- vapply(frames, function(f) nrow(f$points), integer(1))
  label <- if (any(varying)) {
    apply(do.call(cbind, pieces[varying]), 1L, function(v) paste(v[nzchar(v)], collapse = ", "))
  } else rep("", length(frames))
  label <- ifelse(nzchar(label), paste0(label, ifelse(nchar(label) > 34, "\n", ", "), "n = ", n_obs),
                  paste0("n = ", n_obs))
  label <- factor(label, levels = unique(label))

  points <- do.call(rbind, lapply(seq_along(frames), function(k) {
    data.frame(.panel = label[k], mean = frames[[k]]$points$mean, diff = frames[[k]]$points$diff)
  }))
  lines <- do.call(rbind, lapply(seq_along(frames), function(k) {
    l <- frames[[k]]$lines
    data.frame(.panel = label[k], statistic = l$statistic, estimate = l$estimate, lwr = l$lwr, upr = l$upr)
  }))
  lines$name <- c(bias = "Bias", loa_lower = "Lower", loa_upper = "Upper")[lines$statistic]
  digits <- .mc_plot_digits(lines$estimate)
  lines$text <- paste0(" ", lines$name, " ", .mc_plot_fmt(lines$estimate, digits))
  ci <- lines[is.finite(lines$lwr) & is.finite(lines$upr), , drop = FALSE]

  # Labels sit in the right margin of each panel, off the points. Labels
  # closer than about one text line are pushed apart.
  lines$label_y <- lines$estimate
  span_of <- function(panel) {
    keep <- if (same_unit) rep(TRUE, nrow(points)) else points$.panel == panel
    mine <- if (same_unit) rep(TRUE, nrow(lines)) else lines$.panel == panel
    diff(range(c(points$diff[keep], lines$estimate[mine], lines$lwr[mine], lines$upr[mine]), finite = TRUE))
  }
  for (panel in levels(label)) {
    i <- which(lines$.panel == panel)
    i <- i[order(lines$estimate[i])]
    gap <- 0.08 * span_of(panel)
    for (k in seq_along(i)[-1L]) {
      if (lines$label_y[i[k]] - lines$label_y[i[k - 1L]] < gap) lines$label_y[i[k]] <- lines$label_y[i[k - 1L]] + gap
    }
  }
  label_size <- 2.5
  label_width <- 6 + max(nchar(lines$text)) * label_size * ggplot2::.pt * 0.56

  alpha <- max(0.15, min(0.6, 12 / sqrt(max(n_obs))))
  p <- ggplot2::ggplot(points, ggplot2::aes(x = .data$mean, y = .data$diff))
  if (nrow(ci)) {
    p <- p + ggplot2::geom_rect(data = ci, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$lwr, ymax = .data$upr),
                                inherit.aes = FALSE, fill = "#0072B2", alpha = 0.12)
  }
  p <- p +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_point(size = if (max(n_obs) > 2000L) 0.6 else 1.1, alpha = alpha, colour = "grey20", stroke = 0) +
    ggplot2::geom_hline(data = lines, ggplot2::aes(yintercept = .data$estimate,
                                                   linetype = .data$statistic == "bias"),
                        colour = "#0072B2", linewidth = 0.6, show.legend = FALSE) +
    ggplot2::geom_text(data = lines, ggplot2::aes(x = Inf, y = .data$label_y, label = .data$text),
                       inherit.aes = FALSE, hjust = 0, size = label_size, colour = "#0B3C5D") +
    ggplot2::scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22")) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::facet_wrap(ggplot2::vars(.data$.panel), scales = if (same_unit) "fixed" else "free",
                        ncol = min(3L, length(frames)))
  first_unit <- unit[1L]
  y_label <- if (!same_unit) {
    "Difference"
  } else if (!varies(pair)) {
    paste0("Difference, ", pair[1L], " (", first_unit, ")")
  } else {
    paste0("Difference (", first_unit, ")")
  }
  loa <- .mc_plot_loa_level(rows[rows$.difference, , drop = FALSE])
  caption <- paste0(
    "The solid line marks the bias and dashed lines the ", if (!is.null(loa)) paste0(loa, " "), "limits of agreement",
    if (nrow(ci)) sprintf(", with bands for their %s confidence intervals.",
                          paste(vapply(sort(unique(rows$conf_level[is.finite(rows$conf_level %||% NA) & rows$.difference])),
                                       .mc_fmt_conf_level, ""), collapse = ", ")) else "."
  )
  p +
    ggplot2::labs(x = paste0("Mean of the two measurements", if (same_unit) paste0(" (", first_unit, ")") else ""),
                  y = y_label, caption = caption,
                  subtitle = if (!varying[1L]) spec[1L]) +
    .mc_plot_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
                   panel.border = ggplot2::element_rect(fill = NA, colour = "grey85", linewidth = 0.3),
                   panel.spacing.x = ggplot2::unit(label_width + 4, "pt"),
                   plot.margin = ggplot2::margin(4, label_width + 2, 4, 4))
}

# ---------------------------------------------------------------------------
# Heatmaps
# ---------------------------------------------------------------------------

# Heatmaps need pairwise coefficients on a bounded scale. Directional
# coefficients fill both triangles; failed or undefined groups keep an
# empty panel.
#' @noRd
.mc_plot_matrix_ok <- function(rows) {
  est <- rows[rows$.status == "estimate", , drop = FALSE]
  if (!nrow(est) || any(rows$.difference)) return(FALSE)
  if (anyNA(est$item1) || any(est$scale %in% "raw HSIC")) return(FALSE)
  length(unique(c(est$item1, est$item2))) >= 3L
}

# Text colour with the better contrast on a given fill.
#' @noRd
.mc_plot_ink_on <- function(fill) {
  luminance <- function(col) {
    rgb <- grDevices::col2rgb(col) / 255
    lin <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
    colSums(lin * c(0.2126, 0.7152, 0.0722))
  }
  lum <- luminance(fill)
  dark <- luminance("grey10")
  ifelse(1.05 / (lum + 0.05) > (lum + 0.05) / (dark + 0.05), "white", "grey10")
}

# Short name of the statistic for the colour bar.
#' @noRd
.mc_plot_bar_title <- function(est) {
  methods <- unique(est$method)
  symbols <- c(pearson = "r", spearman = "rho", kendall = "tau", xi = "xi", dcor = "dCor",
               bcdcor = "dCor", robust_dcor = "dCor", ccc = "CCC", robust_ccc = "CCC", icc = "ICC",
               bicor = "r", pbcor = "r", wincor = "r", skipped = "r", shrinkage = "r", pcorr = "r",
               polychoric = "r", polyserial = "r", tetrachoric = "r", biserial = "r",
               lancaster = "Lancaster", hsic = "HSIC", cohen_kappa = "kappa", weighted_kappa = "kappa",
               gwet_ac = "AC")
  pick <- unique(ifelse(methods %in% names(symbols), symbols[methods], NA_character_))
  if (length(pick) == 1L && !is.na(pick)) return(pick)
  scales <- unique(est$scale)
  if (length(scales) == 1L && !is.na(scales)) {
    return(paste0(toupper(substr(scales, 1L, 1L)), substring(scales, 2L)))
  }
  "Estimate"
}

#' @noRd
.mc_plot_matrix <- function(rows, tasks) {
  n_undefined <- attr(rows, "n_undefined") %||% 0
  # Panel titles drop a task name that only abbreviates the method.
  spec <- .mc_plot_spec_label(rows$name, rows$method, short = TRUE)
  levels_of <- attr(rows, "levels_of") %||% list()
  group <- vapply(rows$.glab, function(g) paste(paste(names(g), g), collapse = ", "), "")
  rows$.panel <- ifelse(nzchar(group), paste0(spec, ", ", group), spec)
  rows$.spec <- spec
  rows$.group <- group
  # Panels in specification order, then grouping levels.
  level_rank <- vapply(rows$.glab, function(g) {
    if (!length(g)) return(0)
    sum(vapply(names(g), function(col) match(g[[col]], levels_of[[col]]) %||% 0L, integer(1)) *
          10^(rev(seq_along(g)) * 3))
  }, numeric(1))
  rows <- rows[order(match(rows$.spec, unique(rows$.spec)), level_rank), , drop = FALSE]
  est <- rows[rows$.status == "estimate", , drop = FALSE]
  items <- unique(c(est$item1, est$item2))
  declared <- unique(unlist(lapply(tasks, `[[`, "vars"), use.names = FALSE))
  vars <- c(intersect(declared, items), setdiff(items, declared))
  p_n <- length(vars)
  panels <- unique(rows$.panel)
  directional <- tapply(rows$directional %in% TRUE, rows$.panel, any)
  # Thresholded fits: the threshold of each panel, when it is a fixed
  # absolute value.
  spec_of <- stats::setNames(spec, paste(rows$name, rows$method, sep = "\r"))
  task_panel <- vapply(tasks, function(task) {
    s <- unname(spec_of[paste(task$specification, task$estimator, sep = "\r")])
    if (is.na(s)) s <- .mc_plot_spec_label(task$specification, task$estimator, short = TRUE)
    g <- vapply(task$group %||% list(), .mc_fmt_identifier, "")
    if (length(g)) paste0(s, ", ", paste(paste(names(g), g), collapse = ", ")) else s
  }, "")
  cutoff <- vapply(tasks, function(task) {
    t <- task$args$threshold
    if (is.numeric(t) && length(t) == 1L && t > 0) t else if (!is.null(task$args$threshold_fdr)) 0 else NA_real_
  }, numeric(1))
  thresholded_panel <- stats::setNames(!is.na(cutoff[match(panels, task_panel)]), panels)
  cells <- do.call(rbind, lapply(panels, function(panel) {
    d <- est[est$.panel == panel, , drop = FALSE]
    a <- match(d$item1, vars)
    b <- match(d$item2, vars)
    grid <- expand.grid(i = seq_len(p_n), j = seq_len(p_n))
    if (isTRUE(directional[[panel]])) {
      grid <- grid[grid$i != grid$j, , drop = FALSE]
      key <- paste(a, b)
      grid$estimate <- d$estimate[match(paste(grid$i, grid$j), key)]
    } else {
      grid <- grid[grid$i > grid$j, , drop = FALSE]
      key <- paste(pmax(a, b), pmin(a, b))
      grid$estimate <- d$estimate[match(paste(grid$i, grid$j), key)]
    }
    grid$.panel <- rep(panel, nrow(grid))
    grid$.cell <- ifelse(is.finite(grid$estimate), "estimate",
                         if (isTRUE(thresholded_panel[[panel]])) "dropped" else "undefined")
    grid
  }))
  # A panel without a single estimate is named in the caption.
  status <- tapply(rows$.status, rows$.panel, function(s) if (any(s == "estimate")) "" else s[1L])
  empty_panel <- names(status)[nzchar(status)]
  cells$.cell[cells$.panel %in% empty_panel] <- "empty"
  cells$.panel <- factor(cells$.panel, levels = panels)
  any_directional <- any(directional)
  mixed <- any_directional && !all(directional)
  cells$.y <- factor(vars[cells$i], levels = rev(if (any_directional) vars else vars[-1L]))
  cells$.x <- factor(vars[cells$j], levels = if (any_directional) vars else vars[-p_n])
  nonnegative <- all(est$scale %in% c("distance correlation", "robust distance correlation",
                                      "Lancaster dependence", "normalised HSIC")) ||
    all(est$estimate >= 0, na.rm = TRUE) && all(est$method %in% c("dcor", "robust_dcor", "lancaster", "hsic"))

  # Colour scale. A fixed threshold greys out the excluded range on the bar,
  # in the same grey as the cells it removed.
  low <- "#D55E00"; mid <- "#F4F4F4"; high <- "#0072B2"; dropped_grey <- "#DADADA"
  ramp <- grDevices::colorRamp(if (nonnegative) c(mid, high) else c(low, mid, high), space = "Lab")
  limits <- if (nonnegative) c(0, 1) else c(-1, 1)
  to_unit <- function(v) (v - limits[1L]) / diff(limits)
  colour_at <- function(v) grDevices::rgb(pmin(pmax(ramp(to_unit(v)), 0), 255), maxColorValue = 255)
  cut_value <- unique(cutoff[is.finite(cutoff) & cutoff > 0])
  bar_title <- .mc_plot_bar_title(est)
  fill <- if (length(cut_value) == 1L && cut_value < 1) {
    t <- cut_value
    if (nonnegative) {
      ggplot2::scale_fill_gradientn(colours = c(dropped_grey, dropped_grey, colour_at(t), high),
                                    values = c(0, t, t + 1e-6, 1), limits = limits,
                                    breaks = sort(unique(c(0, t, 1))), name = bar_title)
    } else {
      ggplot2::scale_fill_gradientn(
        colours = c(low, colour_at(-t), dropped_grey, dropped_grey, colour_at(t), high),
        values = to_unit(c(-1, -t - 1e-6, -t, t, t + 1e-6, 1)), limits = limits,
        breaks = sort(unique(c(-1, -t, 0, t, 1))), name = bar_title
      )
    }
  } else if (nonnegative) {
    ggplot2::scale_fill_gradient(low = mid, high = high, limits = limits, breaks = c(0, 0.5, 1), name = bar_title)
  } else {
    ggplot2::scale_fill_gradient2(low = low, mid = mid, high = high, midpoint = 0, limits = limits,
                                  breaks = c(-1, -0.5, 0, 0.5, 1), name = bar_title)
  }

  # Values are printed when cells are large enough: at most about 18 cells
  # across and down the whole figure at 7 inches.
  one_group <- length(levels_of) == 1L && all(lengths(rows$.glab) == 1L)
  grid_layout <- one_group && length(unique(rows$.spec)) > 1L
  n_specs <- length(unique(rows$.spec))
  panel_cols <- if (grid_layout) length(panels) / n_specs else min(if (one_group) 4L else 3L, length(panels))
  panel_rows <- ceiling(length(panels) / panel_cols)
  cells_across <- panel_cols * (if (any_directional) p_n else p_n - 1L)
  cells_down <- panel_rows * (if (any_directional) p_n else p_n - 1L)
  values <- cells_across <= 18L && cells_down <= 18L
  # Column names stay level while about 75 characters of them fit across.
  flat <- cells_across * (max(nchar(as.character(unique(cells$.x)))) + 1L) <= 75L

  cells$.spec <- factor(rows$.spec[match(cells$.panel, rows$.panel)], levels = unique(rows$.spec))
  cells$.group <- factor(rows$.group[match(cells$.panel, rows$.panel)], levels = unique(rows$.group))
  shown <- cells[cells$.cell == "estimate", , drop = FALSE]
  undefined <- cells[cells$.cell == "undefined", , drop = FALSE]
  dropped <- cells[cells$.cell == "dropped", , drop = FALSE]
  empty <- cells[cells$.cell == "empty", , drop = FALSE]

  # In a grid, the specification names the row on the left, outside the
  # variable names, and the group heads each column.
  facet <- if (grid_layout) {
    ggplot2::facet_grid(rows = ggplot2::vars(.data$.spec), cols = ggplot2::vars(.data$.group), switch = "y")
  } else {
    ggplot2::facet_wrap(ggplot2::vars(.data$.panel), ncol = panel_cols,
                        scales = if (mixed) "free" else "fixed")
  }
  p <- ggplot2::ggplot(cells, ggplot2::aes(x = .data$.x, y = .data$.y)) +
    ggplot2::geom_blank()
  if (nrow(shown)) {
    p <- p + ggplot2::geom_tile(data = shown, ggplot2::aes(fill = .data$estimate), colour = "white", linewidth = 0.6)
  }
  if (nrow(dropped)) {
    p <- p + ggplot2::geom_tile(data = dropped, fill = dropped_grey, colour = "white", linewidth = 0.6)
  }
  # Cell text is at least 7 pt, in the ink with the better contrast.
  cell_text <- if (cells_across <= 12L) 2.7 else 2.5
  if (nrow(undefined)) {
    p <- p + ggplot2::geom_tile(data = undefined, fill = "grey55", colour = "white", linewidth = 0.6) +
      ggplot2::geom_text(data = undefined, label = "NA", size = cell_text, colour = .mc_plot_ink_on("#8C8C8C"))
  }
  if (nrow(empty)) {
    p <- p + ggplot2::geom_tile(data = empty, fill = "grey92", colour = "white", linewidth = 0.6)
  }
  p <- p + fill + facet +
    ggplot2::labs(x = NULL, y = NULL) +
    .mc_plot_theme(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.x = if (flat) ggplot2::element_text() else ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      axis.text.y = ggplot2::element_text(hjust = 1),
      legend.key.height = ggplot2::unit(1.1, "cm"),
      legend.key.width = ggplot2::unit(0.3, "cm"),
      legend.title = ggplot2::element_text(size = ggplot2::rel(0.95), face = "bold"),
      strip.placement = "outside",
      strip.text.y.left = ggplot2::element_text(angle = 90, face = "bold", colour = "grey10", hjust = 0.5,
                                                margin = ggplot2::margin(0, 4, 0, 0))
    )
  # Cells fill the figure: square cells left wide side margins at 7 inches.
  if (values && nrow(shown)) {
    shown$ink <- .mc_plot_ink_on(colour_at(pmin(pmax(shown$estimate, limits[1L]), limits[2L])))
    p <- p + ggplot2::geom_text(
      data = shown, ggplot2::aes(label = sprintf("%.2f", .data$estimate), colour = .data$ink),
      size = cell_text, show.legend = FALSE
    ) + ggplot2::scale_colour_identity()
  }
  if (length(empty_panel)) {
    notes <- data.frame(.panel = factor(empty_panel, levels = panels), label = status[empty_panel])
    notes$.spec <- factor(rows$.spec[match(empty_panel, rows$.panel)], levels = levels(cells$.spec))
    notes$.group <- factor(rows$.group[match(empty_panel, rows$.panel)], levels = levels(cells$.group))
    p <- p + ggplot2::geom_text(data = notes, ggplot2::aes(x = Inf, y = Inf, label = .data$label),
                                inherit.aes = FALSE, hjust = 1.1, vjust = 1.5, size = 3, fontface = "italic",
                                colour = "grey35")
  }
  xi_only <- all(est$method[est$directional %in% TRUE] %in% "xi")
  caption <- c(
    if (nrow(dropped)) {
      if (length(cut_value) == 1L) {
        sprintf("Light grey cells were below the threshold of %s in absolute value and were not kept.",
                format(cut_value))
      } else "Light grey cells were not kept by the threshold."
    },
    if (nrow(undefined) || n_undefined > 0) {
      k <- max(n_undefined, nrow(undefined))
      sprintf("Cells marked NA are undefined (%d estimate%s).", k, if (k > 1L) "s" else "")
    },
    if (any_directional) {
      if (xi_only) "Each cell is xi(row -> column), how well the row variable predicts the column variable."
      else "Each directional cell reads from the row variable to the column variable."
    },
    if (length(empty_panel)) sprintf("No matrix is available for %s.", .mc_plot_and(empty_panel))
  )
  p + ggplot2::labs(caption = .mc_plot_caption(caption))
}

#' @noRd
.mc_plot_group_filter <- function(tasks, group) {
  group_names <- unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE))
  if (!is.list(group) || !length(group) || is.null(names(group)) ||
      any(!names(group) %in% group_names) || any(lengths(group) != 1L)) {
    abort_bad_arg("group", message = "must be a named list of single grouping values.")
  }
  tasks <- Filter(function(task) {
    all(names(group) %in% names(task$group)) && all(vapply(names(group), function(nm) {
      isTRUE(.mc_value_equal(task$group[[nm]], group[[nm]]))
    }, logical(1)))
  }, tasks)
  if (!length(tasks)) abort_bad_arg("group", message = "no task matches these grouping values.")
  tasks
}

#' @noRd
.mc_plot_family <- function(domain) {
  out <- c(association = "Association", concordance = "Concordance",
           reliability = "Reliability", agreement = "Agreement")[domain]
  ifelse(is.na(out), "Other", unname(out))
}

#' @noRd
.mc_plot_keep <- function(rows, keep) {
  out <- rows[keep, , drop = FALSE]
  attr(out, "levels_of") <- attr(rows, "levels_of")
  out
}
