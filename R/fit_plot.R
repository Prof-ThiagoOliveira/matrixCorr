# ---------------------------------------------------------------------------
# Comparative plot for fitted workflows
# ---------------------------------------------------------------------------

#' Plot a fitted workflow
#'
#' Draws the selected fits in one figure. With a single selected fit the
#' default is that fit's own plot. Otherwise the estimates form a forest
#' table. All unit-free coefficients share one axis, and agreement
#' differences get one panel per measurement unit below it. A specification
#' with several rows (groups, pairs or scenarios) has a bold header followed
#' by indented rows. Colour marks a grouping column with two or three levels;
#' without one, it marks estimators that share the same rows. Failed and
#' undefined tasks keep their rows, labelled in grey. Confidence intervals
#' are pointwise.
#'
#' @param x A fitted workflow.
#' @param name,estimator,domain,dataset,grouping Selectors as in
#'   [summary.matrixCorr_fitset()].
#' @param group Named list of grouping values. Native plots require a single fit.
#' @param type One of `"auto"`, `"estimates"`, `"agreement"`, `"matrix"` or
#'   `"native"`. `"auto"` draws the native plot when the selection holds one
#'   fit, the forest table when it has at most `max_rows` estimate rows,
#'   lower-triangle heatmaps (one per specification and group) for longer
#'   selections of symmetric pairwise coefficients, and otherwise one row per
#'   specification with a point for each pair. `"estimates"` always draws the
#'   forest table or, beyond `max_rows`, the row-per-specification overview.
#'   `"agreement"` keeps only the bias and limits of agreement, each with its
#'   own interval when available. `"matrix"` draws the heatmaps.
#'   Overall ICC plots display only the requested coefficient.
#' @param max_rows Largest number of estimate rows drawn as a forest table.
#' @param ... Arguments forwarded to the native plot.
#' @return A ggplot, or the result of the native plot method.
#' @export
plot.matrixCorr_fitset <- function(x,
                                   name = NULL,
                                   estimator = NULL,
                                   domain = NULL,
                                   dataset = NULL,
                                   grouping = NULL,
                                   group = NULL,
                                   type = c("auto", "estimates", "agreement", "matrix", "native"),
                                   max_rows = 30L,
                                   ...) {
  type <- match.arg(type)
  check_scalar_int_pos(max_rows)
  tasks <- .mc_select_tasks(x, name, estimator, domain, dataset, grouping)
  if (!is.null(group)) {
    tasks <- .mc_plot_group_filter(tasks, group)
  }
  if (type == "auto" && length(tasks) == 1L && identical(tasks[[1L]]$status, "success")) {
    type <- "native"
  }
  if (type == "native") {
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
    return(plot(fit, ...))
  }
  if (type == "agreement") {
    tasks <- Filter(function(task) task$estimator %in% .mc_plot_difference_ids, tasks)
    if (!length(tasks)) {
      abort_bad_arg("type", message = "no agreement tasks match this selection.")
    }
  }
  rows <- .mc_plot_rows(x, tasks)
  if (type == "agreement") {
    rows <- .mc_plot_keep(rows, rows$.difference)
  }
  if (!nrow(rows) || !any(is.finite(rows$estimate))) {
    abort_bad_arg("type", message = "no defined estimates match this selection. See summary(fits, type = 'diagnostics').")
  }
  matrix_ok <- .mc_plot_matrix_ok(rows)
  if (type == "matrix") {
    if (!matrix_ok) {
      abort_bad_arg("type", message = "a matrix plot needs symmetric pairwise coefficients on at least three variables.")
    }
    return(.mc_plot_matrix(rows, tasks))
  }
  forest <- .mc_plot_layout(rows)
  if (attr(forest, "n_rows") > max_rows) {
    if (type == "auto" && matrix_ok) {
      return(.mc_plot_matrix(rows, tasks))
    }
    forest <- .mc_plot_layout(rows, overview = TRUE)
  }
  .mc_plot_forest(forest)
}

.mc_plot_difference_ids <- c("ba", "ba_rm", "agreement_rm_avg", "agreement_rm_visit")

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
    biserial = "Biserial", polyserial = "Polyserial", ba = "Bland\u2013Altman",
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

# One row per estimate plus one placeholder row for each task that failed or
# returned no estimate, so the figure keeps its place.
#' @noRd
.mc_plot_rows <- function(x, tasks) {
  table <- .mc_tidy_selection_table(x, tasks)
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
  rows$.status <- rep("estimate", nrow(rows))
  rows$.task <- rep(NA_integer_, nrow(rows))

  diag <- .mc_diagnostic_frame(tasks, x)
  empty <- is.finite(diag$n_estimated) & diag$n_estimated == 0
  odd <- which(diag$status != "success" | empty)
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

  group_cols <- unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE))
  attr(rows, "levels_of") <- lapply(stats::setNames(group_cols, group_cols), function(g) {
    values <- Filter(function(v) !is.null(v) && length(v) == 1L && !is.na(v),
                     lapply(tasks, function(task) task$group[[g]]))
    if (!length(values)) return(character())
    labels <- vapply(values, .mc_fmt_identifier, "")
    key <- vapply(values, function(v) {
      if (is.factor(v)) as.numeric(as.integer(v))
      else if (is.numeric(v) || inherits(v, c("Date", "POSIXt"))) as.numeric(v)
      else NA_real_
    }, numeric(1))
    ord <- if (all(is.finite(key))) order(key) else order(labels)
    unique(labels[ord])
  })
  rows
}

# Layout of the forest table: sections (panels), header rows, row positions,
# colour and dodge offsets. Returned as a data frame with attributes so that
# it can be tested without drawing.
#' @noRd
.mc_plot_layout <- function(rows, overview = FALSE) {
  levels_of <- attr(rows, "levels_of") %||% list()
  n <- nrow(rows)
  difference <- rows$.difference
  unit <- ifelse(is.na(rows$measurement_unit %||% rep(NA, n)), "measurement units", rows$measurement_unit)
  rows$.section <- ifelse(difference, paste0("difference:", unit),
                          ifelse(rows$scale %in% "raw HSIC", "raw", "coefficient"))
  rows$.family <- .mc_plot_family(rows$domain)
  method_label <- .mc_plot_label(rows$method)
  rows$.spec <- ifelse(rows$name == rows$method, method_label,
                       paste0(rows$name, " (", method_label, ")"))
  sep <- ifelse(difference, " - ", ifelse(rows$directional %in% TRUE, " \u2192 ", " and "))
  rows$.pair <- ifelse(is.na(rows$item1), NA_character_, paste0(rows$item1, sep, rows$item2))
  unordered <- ifelse(is.na(rows$item1), NA_character_,
                      paste(pmin(rows$item1, rows$item2), pmax(rows$item1, rows$item2), sep = "\r"))
  pair_keys <- unique(unordered[!is.na(unordered)])
  spec_pairs <- tapply(rows$.pair[!difference], rows$.spec[!difference],
                       function(p) length(unique(p[!is.na(p)])))
  spec_pairs <- spec_pairs[rows$.spec]
  spec_pairs[is.na(spec_pairs)] <- 0L
  show_pair <- !overview & !difference &
    (length(unique(unordered[!difference & !is.na(unordered)])) > 1L | spec_pairs > 1L)

  group_cols <- names(levels_of)
  n_levels <- lengths(levels_of)
  candidates <- group_cols[n_levels >= 2L & n_levels <= 3L]
  stratum <- if (length(candidates)) candidates[which.min(n_levels[candidates])] else NULL

  variant_cols <- intersect(c("scenario", "schedule", "visit_schedule"), names(rows))
  variant_cols <- variant_cols[vapply(rows[variant_cols], function(col) {
    is.character(col) || is.factor(col)
  }, logical(1))]
  variant <- if (length(variant_cols)) {
    apply(rows[variant_cols], 1L, function(v) paste(v[!is.na(v) & nzchar(v)], collapse = ", "))
  } else rep("", n)
  rows$.unit <- vapply(seq_len(n), function(i) {
    g <- rows$.glab[[i]]
    g <- g[setdiff(names(g), stratum)]
    parts <- c(unname(g), variant[i], if (isTRUE(show_pair[i])) rows$.pair[i])
    paste(parts[!is.na(parts) & nzchar(parts)], collapse = ", ")
  }, "")

  # Order units by grouping levels, then variants and pairs as they appear.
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
  if (!is.null(stratum)) {
    v <- vapply(rows$.glab, function(lab) if (stratum %in% names(lab)) lab[[stratum]] else NA_character_, "")
    colour_by <- "stratum"
    rows$.colour <- ifelse(is.na(v), "overall", v)
    colour_levels <- c(levels_of[[stratum]], if (anyNA(v)) "overall")
  } else if (any(!difference)) {
    units <- split(rows$.unit[!difference], rows$.spec[!difference])
    several <- lengths(lapply(units, unique)) > 1L
    family <- rows$.family[!difference][match(names(units), rows$.spec[!difference])]
    signature <- paste(family, vapply(units, function(u) paste(sort(unique(u)), collapse = "\r"), ""))
    if (any(duplicated(signature[several])) && length(units) <= 6L) {
      colour_by <- "estimator"
      rows$.colour <- rows$.spec
      colour_levels <- unique(rows$.spec)
    }
  }

  several_units <- tapply(rows$.unit[!difference], rows$.spec[!difference],
                          function(u) length(unique(u)) > 1L)
  multi <- unname(several_units[rows$.spec]) %in% TRUE | overview
  if (colour_by == "estimator") {
    rows$.sub <- NA_character_
    rows$.row <- ifelse(nzchar(rows$.unit), rows$.unit, rows$.spec)
    if (overview) rows$.row <- rows$.spec
  } else {
    rows$.sub <- ifelse(multi & !overview, rows$.spec, NA_character_)
    rows$.row <- ifelse(multi & !overview, rows$.unit, rows$.spec)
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

  # Estimator mode with several pairs: sort rows by the first estimator.
  if (colour_by == "estimator" && length(pair_keys) > 1L && !overview && !length(group_cols)) {
    first <- !difference & rows$.spec == rows$.spec[!difference][1L]
    score <- stats::setNames(-rows$estimate[first], rows$.row[first])
    rank <- match(rows$.row, names(score)[order(score, na.last = TRUE)])
    rows$.rank <- ifelse(is.na(rank), n + rows$.rank, rank)
  }

  family_order <- c("Association", "Concordance", "Reliability", "Agreement", "Other")
  sections <- unique(rows$.section[order(rows$.section != "coefficient", rows$.section != "raw")])
  key_rows <- list()
  add_key <- function(section, key, label, bold) {
    key_rows[[length(key_rows) + 1L]] <<- data.frame(section = section, key = key, label = label,
                                                     bold = bold, stringsAsFactors = FALSE)
  }
  rows$.key <- NA_character_
  titles <- character()
  for (section in sections) {
    here <- rows$.section == section
    families <- unique(rows$.family[here][order(match(rows$.family[here], family_order, nomatch = 0L),
                                               seq_len(sum(here)))])
    show_family <- length(families) > 1L
    titles[section] <- if (section == "coefficient") {
      "Coefficients"
    } else if (section == "raw") {
      "Raw HSIC"
    } else if (!show_family) {
      families
    } else {
      paste0("Differences (", sub("^difference:", "", section), ")")
    }
    indent <- if (show_family) "   " else ""
    for (family in families) {
      in_family <- here & rows$.family == family
      # A family holding one grouped specification shows only that header.
      merged <- show_family && length(unique(rows$.spec[in_family])) == 1L &&
        all(!is.na(rows$.sub[in_family]))
      sub_indent <- if (merged) "" else indent
      singles <- in_family & is.na(rows$.sub)
      # A difference header with one unlabelled row becomes that row.
      if (show_family && !any(in_family & !is.na(rows$.sub)) &&
          identical(unique(rows$.row[singles]), "Bias and limits")) {
        key <- paste("R", section, family, "", "Bias and limits")
        add_key(section, key, family, FALSE)
        rows$.key[singles] <- key
        next
      }
      if (show_family && !merged) add_key(section, paste("F", section, family), family, TRUE)
      # Single-row specifications keep their order; rows of one estimator
      # family or one difference panel follow the grouping levels.
      by_rank <- colour_by == "estimator" || !section %in% c("coefficient", "raw")
      single_rows <- if (by_rank) {
        unique(rows$.row[singles][order(rows$.rank[singles])])
      } else {
        unique(rows$.row[singles])
      }
      for (r in single_rows) {
        key <- paste("R", section, family, "", r)
        add_key(section, key, paste0(indent, r), FALSE)
        rows$.key[singles & rows$.row == r] <- key
      }
      for (s in unique(rows$.sub[in_family & !is.na(rows$.sub)])) {
        add_key(section, paste("S", section, family, s), paste0(sub_indent, s), TRUE)
        mine <- in_family & rows$.sub %in% s
        for (r in unique(rows$.row[mine][order(rows$.rank[mine])])) {
          key <- paste("R", section, family, s, r)
          add_key(section, key, paste0(sub_indent, "   ", r), FALSE)
          rows$.key[mine & rows$.row == r] <- key
        }
      }
    }
  }
  keys <- do.call(rbind, key_rows)
  keys$y <- rev(seq_len(nrow(keys)))
  rows$.y <- keys$y[match(rows$.key, keys$key)]

  # Fixed dodge slots: each colour keeps its position within a block.
  rows$.colour <- factor(rows$.colour, levels = colour_levels)
  rows$.offset <- 0
  if (colour_by != "none" && !overview) {
    block <- ifelse(rows$.difference, rows$.key,
                    if (colour_by == "estimator") paste(rows$.section, rows$.family) else rows$.spec)
    for (b in unique(block)) {
      mine <- block == b
      present <- colour_levels[colour_levels %in% as.character(rows$.colour[mine])]
      k <- length(present)
      if (k > 1L && !all(rows$.difference[mine])) {
        slot <- match(as.character(rows$.colour[mine]), present)
        rows$.offset[mine] <- ((k + 1) / 2 - slot) * 0.66 / k
      }
    }
  }
  rows$.yd <- rows$.y + rows$.offset

  pairs_shown <- unique(rows$.pair[!is.na(rows$item1)])
  subtitle <- if (length(pair_keys) == 1L) {
    first <- which(!is.na(rows$item1))[1L]
    paste(rows$item1[first], "and", rows$item2[first])
  }
  attr(rows, "keys") <- keys
  attr(rows, "sections") <- sections
  attr(rows, "titles") <- titles
  attr(rows, "colour_by") <- colour_by
  attr(rows, "stratum") <- stratum
  attr(rows, "subtitle") <- subtitle
  attr(rows, "n_rows") <- sum(!keys$bold)
  attr(rows, "overview") <- overview
  attr(rows, "pairs") <- pairs_shown
  rows
}

#' @noRd
.mc_plot_forest <- function(lay) {
  keys <- attr(lay, "keys")
  sections <- attr(lay, "sections")
  titles <- attr(lay, "titles")
  colour_by <- attr(lay, "colour_by")
  overview <- attr(lay, "overview")
  several <- length(sections) > 1L
  title_levels <- unname(titles[sections])
  lay$.sec <- factor(titles[lay$.section], levels = title_levels)
  keys$.sec <- factor(titles[keys$section], levels = title_levels)
  keys$x <- 0
  # Half a row above and below each key, so that a panel's height is its
  # number of rows, even for a panel with one row.
  pad <- keys[rep(seq_len(nrow(keys)), 2L), , drop = FALSE]
  pad$y <- pad$y + rep(c(-0.5, 0.5), each = nrow(keys))

  ba <- lay$.difference & lay$statistic %in% c("bias", "loa_lower", "loa_upper") &
    lay$.status == "estimate"
  points <- lay[!ba, , drop = FALSE]
  has_ci <- is.finite(lay$lwr) & is.finite(lay$upr)

  okabe <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
  colour_levels <- levels(lay$.colour)
  values <- if (colour_by == "none") {
    c(estimate = "#3B4B5E")
  } else {
    core <- setdiff(colour_levels, "overall")
    v <- stats::setNames(rep_len(okabe, length(core)), core)
    if ("overall" %in% colour_levels) v <- c(v, overall = "grey45")
    v
  }
  shapes <- colour_by == "estimator" && length(colour_levels) > 3L

  p <- ggplot2::ggplot(lay, ggplot2::aes(y = .yd, colour = .colour)) +
    ggplot2::geom_blank(data = pad, ggplot2::aes(x = x, y = y), inherit.aes = FALSE) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4)
  if (any(ba)) {
    lower <- lay[ba & lay$statistic == "loa_lower", c(".sec", ".yd", ".colour", "estimate")]
    upper <- lay[ba & lay$statistic == "loa_upper", c(".sec", ".yd", ".colour", "estimate")]
    names(lower)[4L] <- "lower"
    names(upper)[4L] <- "upper"
    band <- merge(lower, upper, by = c(".sec", ".yd", ".colour"))
    if (nrow(band)) {
      p <- p + ggplot2::geom_linerange(
        data = band, ggplot2::aes(xmin = lower, xmax = upper),
        linewidth = 2.6, alpha = 0.2, show.legend = FALSE
      )
    }
  }
  if (!overview && any(has_ci)) {
    p <- p + ggplot2::geom_linerange(
      data = lay[has_ci, , drop = FALSE], ggplot2::aes(xmin = lwr, xmax = upr),
      linewidth = 0.6, show.legend = FALSE
    )
  }
  point_aes <- if (shapes) ggplot2::aes(x = estimate, shape = .colour) else ggplot2::aes(x = estimate)
  if (any(is.finite(points$estimate))) {
    p <- p + ggplot2::geom_point(
      data = points[is.finite(points$estimate), , drop = FALSE], point_aes,
      size = if (overview) 1.6 else 2.3, alpha = if (overview) 0.5 else 1
    )
  }
  if (any(ba)) {
    p <- p +
      ggplot2::geom_point(data = lay[ba & lay$statistic == "bias", , drop = FALSE],
                          ggplot2::aes(x = estimate), size = 2.3, show.legend = FALSE) +
      ggplot2::geom_point(data = lay[ba & lay$statistic != "bias", , drop = FALSE],
                          ggplot2::aes(x = estimate), shape = 124, size = 4.5, show.legend = FALSE)
  }
  odd <- lay$.status != "estimate"
  if (any(odd)) {
    notes <- lay[odd, , drop = FALSE]
    who <- if (colour_by == "stratum") paste0(" (", notes$.colour, ")") else ""
    notes$label <- paste0(notes$.status, who)
    notes$x <- -Inf
    p <- p + ggplot2::geom_text(
      data = notes, ggplot2::aes(x = x, label = label), hjust = -0.05, size = 2.9,
      fontface = "italic", colour = "grey35", show.legend = FALSE
    )
  }

  levels_ci <- sort(unique(lay$conf_level[has_ci & is.finite(lay$conf_level %||% NA)]))
  caption <- c(
    if (!overview && any(has_ci)) sprintf(
      "Lines show pointwise %s confidence intervals.",
      paste(vapply(levels_ci, .mc_fmt_conf_level, ""), collapse = ", ")
    ),
    if (any(ba)) "Shaded bars span the limits of agreement and circles mark the bias.",
    if (overview) "Each point is one measurement pair. tidy() returns the pair labels and intervals.",
    if (any(lay$.status == "failed")) sprintf(
      "%d failed task(s). summary(fits, type = \"diagnostics\") explains them.",
      sum(lay$.status == "failed")
    ),
    if (any(lay$.status %in% c("undefined", "none retained"))) {
      "summary(fits, type = \"diagnostics\") explains undefined or empty results."
    }
  )
  label_fun <- function(breaks) {
    index <- match(round(breaks, 6), round(keys$y, 6))
    as.expression(lapply(index, function(j) {
      if (is.na(j)) return("")
      # Bold plotmath fonts may lack the minus sign.
      if (keys$bold[j]) bquote(bold(.(gsub("\u2212", "-", keys$label[j])))) else keys$label[j]
    }))
  }
  single <- if (!several) sections[1L] else ""
  x_label <- if (several) {
    "Estimate"
  } else if (single == "coefficient") {
    "Coefficient"
  } else if (single == "raw") {
    "HSIC"
  } else {
    paste0("Difference (", sub("^difference:", "", single), ")")
  }
  subtitle <- attr(lay, "subtitle")
  if (!several && grepl("^difference:", single)) subtitle <- unname(titles[single])

  p <- p +
    ggplot2::scale_colour_manual(
      values = values, drop = FALSE,
      name = if (colour_by == "stratum") attr(lay, "stratum") else NULL,
      breaks = if (colour_by == "none") NULL else names(values)
    ) +
    ggplot2::scale_y_continuous(breaks = keys$y, labels = label_fun, minor_breaks = NULL,
                                expand = ggplot2::expansion(add = 0.1)) +
    ggplot2::labs(x = x_label, y = NULL, subtitle = subtitle,
                  caption = if (length(caption)) paste(caption, collapse = "\n")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = if (colour_by == "none") "none" else "top",
      legend.justification = "left",
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey94"),
      panel.grid.major.x = ggplot2::element_line(colour = "grey91", linewidth = 0.3),
      panel.spacing = ggplot2::unit(1, "lines"),
      axis.text.y = ggplot2::element_text(hjust = 0, colour = "grey10"),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = "grey30", size = ggplot2::rel(0.9)),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "grey35", size = ggplot2::rel(0.8)),
      plot.title.position = "plot",
      plot.caption.position = "plot"
    )
  if (shapes) {
    p <- p + ggplot2::scale_shape_manual(
      values = stats::setNames(c(16, 17, 15, 18, 3, 4)[seq_along(colour_levels)], colour_levels),
      name = NULL, breaks = colour_levels
    )
  }
  if (several) {
    facet_args <- list(ggplot2::vars(.sec), ncol = 1L, scales = "free")
    if (utils::packageVersion("ggplot2") >= "4.0.0") facet_args$space <- "free_y"
    p <- p + do.call(ggplot2::facet_wrap, facet_args)
  }
  p
}

# Heatmaps need symmetric pairwise coefficients on a bounded scale.
#' @noRd
.mc_plot_matrix_ok <- function(rows) {
  if (!nrow(rows) || any(rows$.difference) || any(rows$.status != "estimate")) return(FALSE)
  if (anyNA(rows$item1) || any(rows$directional %in% TRUE) || any(rows$scale %in% "raw HSIC")) {
    return(FALSE)
  }
  length(unique(c(rows$item1, rows$item2))) >= 3L
}

#' @noRd
.mc_plot_matrix <- function(rows, tasks) {
  method_label <- .mc_plot_label(rows$method)
  spec <- ifelse(rows$name == rows$method, method_label, paste0(rows$name, " (", method_label, ")"))
  group <- vapply(rows$.glab, function(g) paste(unname(g), collapse = ", "), "")
  rows$.panel <- ifelse(nzchar(group), paste0(spec, ", ", group), spec)
  items <- unique(c(rows$item1, rows$item2))
  declared <- unique(unlist(lapply(tasks, `[[`, "vars"), use.names = FALSE))
  vars <- c(intersect(declared, items), setdiff(items, declared))
  p_n <- length(vars)
  panels <- unique(rows$.panel)
  grid <- expand.grid(i = seq_len(p_n), j = seq_len(p_n))
  grid <- grid[grid$i > grid$j, , drop = FALSE]
  cells <- do.call(rbind, lapply(panels, function(panel) {
    d <- rows[rows$.panel == panel, , drop = FALSE]
    a <- match(d$item1, vars)
    b <- match(d$item2, vars)
    key <- paste(pmax(a, b), pmin(a, b))
    out <- grid
    out$.panel <- panel
    out$estimate <- d$estimate[match(paste(out$i, out$j), key)]
    out
  }))
  cells$.panel <- factor(cells$.panel, levels = panels)
  cells$.y <- factor(vars[cells$i], levels = rev(vars[-1L]))
  cells$.x <- factor(vars[cells$j], levels = vars[-p_n])
  values <- p_n <= 7L && length(panels) <= 2L
  thresholded <- any(vapply(tasks, function(task) {
    !is.null(task$args$threshold) || !is.null(task$args$threshold_fdr)
  }, logical(1)))
  caption <- if (anyNA(cells$estimate)) {
    if (thresholded) "Grey cells were not retained by the threshold." else "Grey cells have no estimate."
  }
  p <- ggplot2::ggplot(cells, ggplot2::aes(x = .x, y = .y, fill = estimate)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradient2(
      low = "indianred1", mid = "white", high = "steelblue1", midpoint = 0,
      limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), na.value = "grey93", name = NULL
    ) +
    ggplot2::coord_fixed() +
    ggplot2::facet_wrap(ggplot2::vars(.panel), ncol = min(3L, length(panels))) +
    ggplot2::labs(x = NULL, y = NULL, caption = caption) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0),
      legend.key.height = ggplot2::unit(1.4, "cm"),
      legend.key.width = ggplot2::unit(0.3, "cm"),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "grey35", size = ggplot2::rel(0.85))
    )
  if (values) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = ifelse(is.finite(estimate), gsub("-", "\u2212", sprintf("%.2f", estimate)), "")),
      size = 2.6, colour = "grey15"
    )
  }
  p
}
