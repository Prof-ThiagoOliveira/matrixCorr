draw <- plot

plot_panel <- function() {
  set.seed(18)
  reference <- stats::rnorm(40)
  method <- reference + stats::rnorm(40, sd = 0.3)
  data.frame(reference, method)
}

visit_panel <- function() {
  set.seed(3)
  d <- expand.grid(plot = 1:12, visit = as.Date("2024-05-01") + 7 * 0:4, site = c("north", "south"))
  d$truth <- stats::rnorm(nrow(d), 50 + 10 * as.numeric(d$visit - min(d$visit)) / 7, 8)
  d$uav <- d$truth + stats::rnorm(nrow(d), 0, 4)
  d$manual <- d$truth + 2 + stats::rnorm(nrow(d), 0, 3)
  attr(d$uav, "units") <- attr(d$manual, "units") <- "cm"
  d
}

# Every text a figure prints: axis keys, captions, titles and text layers.
plot_text <- function(p) {
  b <- ggplot2::ggplot_build(p)
  layer_text <- unlist(lapply(b$data, function(d) if ("label" %in% names(d)) as.character(d$label)))
  keys <- attr(p$data, "keys")$label
  c(keys, layer_text, unlist(p$labels[c("title", "subtitle", "caption", "x", "y")]),
    unlist(lapply(b$layout$layout[grepl("^\\.", names(b$layout$layout))], as.character)))
}

# Layers that draw text, with their built data.
text_layers <- function(p) {
  b <- ggplot2::ggplot_build(p)
  Filter(function(d) "label" %in% names(d), b$data)
}

# Point shapes drawn anywhere in a figure.
point_shapes <- function(p) {
  b <- ggplot2::ggplot_build(p)
  unlist(lapply(seq_along(p$layers), function(i) {
    if (inherits(p$layers[[i]]$geom, "GeomPoint")) b$data[[i]]$shape
  }))
}

# The once-per-session hints start afresh.
reset_hints <- function() .mc_plot_state$shown <- character()

test_that("a single fit uses its own plot only when that plot adds to the estimates", {
  x <- plot_panel()
  heat <- fit_methods(data.frame(x, third = x$reference + stats::rnorm(40)), methods = "pearson")
  expect_null(attr(draw(heat)$data, "keys"))
  limits <- fit_methods(x, methods = "ba")
  expect_null(attr(draw(limits)$data, "keys"))
  one <- fit_methods(x, methods = "ccc", defaults = list(ci = TRUE))
  expect_equal(attr(draw(one)$data, "n_rows"), 1L)
  repeated <- data.frame(subject = rep(1:15, each = 3), x = stats::rnorm(45))
  repeated$y <- repeated$x + stats::rnorm(45)
  rm <- fit_methods(repeated, methods = "rmcorr", design = list(subject = "subject"), vars = c("x", "y"))
  expect_no_error(p <- draw(rm))
  expect_equal(attr(p$data, "n_rows"), 1L)
})

test_that("several fits of one pair share a coefficient axis that ends at 1", {
  x <- plot_panel()
  fits <- fit_methods(x, methods = c("pearson", "spearman", "ccc"), defaults = list(ci = TRUE))
  p <- draw(fits)
  lay <- p$data
  expect_identical(attr(lay, "sections"), "coefficient")
  expect_equal(attr(lay, "n_rows"), 3L)
  keys <- attr(lay, "keys")
  expect_identical(keys$label[keys$bold], c("Association", "Concordance"))
  expect_identical(attr(lay, "colour_by"), "none")
  # The pair is the panel title, in the order the pair was declared.
  expect_identical(unname(attr(lay, "titles")[["coefficient"]]), "reference and method")
  expect_identical(p$labels$caption, "Lines show 95% confidence intervals for each estimate.")
  text <- plot_text(p)
  # Two decimals, three when the axis is zoomed to less than 0.2.
  expect_true(any(grepl("^0\\.[0-9]{2,3} \\[0\\.[0-9]{2,3}, [01]\\.[0-9]{2,3}\\]$", text)))
  # The column heading sits on the title line above the panel, not on a row.
  heading <- Filter(function(d) any(d$label == "Estimate [95% CI]"), text_layers(p))
  expect_length(heading, 1L)
  expect_true(all(is.infinite(heading[[1L]]$y)))
  expect_false(any(keys$label %in% c("Estimate [95% CI]", "Estimate", "Bias (95% limits)")))
  expect_equal(max(ggplot2::layer_scales(p)$x$range$range), 1)
})

test_that("captions name the rows with or without intervals and never carry code", {
  expect_null(.mc_plot_ci_note(c("A", "B"), c(FALSE, FALSE), c(NA, NA)))
  expect_identical(.mc_plot_ci_note(c("A", "B"), c(TRUE, TRUE), c(0.95, 0.95)),
                   "Lines show 95% confidence intervals for each estimate.")
  expect_identical(.mc_plot_ci_note(c("A", "B", "C"), c(TRUE, FALSE, FALSE), c(0.95, NA, NA)),
                   "Lines show 95% confidence intervals, given only for A.")
  expect_identical(.mc_plot_ci_note(c("A", "B", "C"), c(TRUE, TRUE, FALSE), c(0.9, 0.9, NA)),
                   "Lines show 90% confidence intervals. There is no interval for C.")
  # A specification with an interval on some rows only: no claim for each.
  expect_identical(.mc_plot_ci_note(c("A", "A"), c(TRUE, FALSE), c(0.95, NA)),
                   "Lines show 95% confidence intervals.")
  expect_identical(.mc_plot_status_note(c("CCC (tiny)", "ICC (tiny)"), c("failed", "undefined"), 3),
                   c("Estimation failed for CCC (tiny).", "Estimates are undefined for ICC (tiny).",
                     "2 further estimates are undefined."))
  x <- plot_panel()
  fits <- fit_methods(x, methods = list(r = method_spec("pearson", ci = TRUE), d = method_spec("dcor")))
  caption <- draw(fits)$labels$caption
  expect_match(caption, "There is no interval for d \\(dCor\\)\\.")
  expect_false(grepl("type =|summary\\(|tidy\\(", caption))
  none <- fit_methods(x, methods = c("pearson", "spearman"))
  expect_null(draw(none)$labels$caption)
})

test_that("task names that restate the method are left out of labels", {
  expect_identical(.mc_plot_spec_label(c("kappa", "bp_r", "pearson", "r", "repeated_ba"),
                                       c("cohen_kappa", "pearson", "pearson", "pearson", "ba_rm")),
                   c("Cohen kappa", "bp_r (Pearson)", "Pearson", "r (Pearson)", "Repeated BA"))
  # Never two tasks with one label.
  expect_identical(.mc_plot_spec_label(c("ccc", "CCC"), c("ccc", "ccc")), c("ccc (CCC)", "CCC (CCC)"))
  # Panel and profile titles also drop one-letter names and names that
  # begin the method id, but never merge two tasks.
  expect_identical(.mc_plot_spec_label(c("p", "ccc_rm", "ccc_by_visit", "by_visit", "cccx"),
                                       c("pearson", "ccc_rm_reml", "ccc", "pearson", "ccc"), short = TRUE),
                   c("Pearson", "CCC, REML", "CCC", "by_visit (Pearson)", "cccx (CCC)"))
  expect_identical(.mc_plot_spec_label("p", "pearson"), "p (Pearson)")
  expect_identical(.mc_plot_spec_label(c("p", "pearson"), c("pearson", "pearson"), short = TRUE),
                   c("p (Pearson)", "pearson (Pearson)"))
})

test_that("the coefficient axis starts at 0 unless every value exceeds 0.5", {
  expect_equal(.mc_plot_coef_limits(c(0.2, 0.9)), c(0, 1))
  expect_equal(.mc_plot_coef_limits(c(-0.4, 0.3)), c(-0.4, 1))
  expect_equal(.mc_plot_coef_limits(c(0.91, 0.99)), c(0.85, 1))
  expect_equal(.mc_plot_coef_limits(numeric()), c(0, 1))
})

test_that("differences get their own panel and unit, and labels stay ASCII", {
  x <- plot_panel()
  attr(x$reference, "units") <- attr(x$method, "units") <- "mg/L"
  fits <- fit_methods(x, methods = c("pearson", "ba"))
  p <- draw(fits)
  lay <- p$data
  expect_identical(attr(lay, "sections"), c("coefficient", "difference:mg/L"))
  expect_match(attr(lay, "titles")[["difference:mg/L"]], "Bland-Altman, reference - method \\(mg/L\\)")
  ba <- lay[lay$.difference, ]
  expect_setequal(ba$statistic, c("bias", "loa_lower", "loa_upper"))
  expect_length(unique(ba$.y), 1L)
  heading <- Filter(function(d) any(d$label == "Bias (95% limits)"), text_layers(p))
  expect_length(heading, 1L)
  expect_true(all(is.infinite(heading[[1L]]$y)))
  expect_false(any(grepl("[\u2013\u2212\u2192]", plot_text(p))))
  # The value column replaced the explanation of the bar; a key stays.
  expect_match(gsub("\n", " ", p$labels$caption), "Bars span the 95% limits of agreement and the point marks the bias.",
               fixed = TRUE)
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(print(p))
})

test_that("a grouping column with two or three levels is drawn by colour, centred on each row", {
  bad <- iris
  bad$Petal.Length[bad$Species == "setosa"] <- 1
  fits <- suppressWarnings(fit_methods(
    bad, methods = method_set(c("pearson", "ccc"), group_by = "Species"),
    vars = c("Sepal.Length", "Petal.Length"), on_error = "continue"
  ))
  p <- draw(fits)
  lay <- p$data
  expect_identical(attr(lay, "colour_by"), "stratum")
  expect_identical(levels(lay$.colour), levels(iris$Species))
  held <- lay[lay$.status != "estimate", ]
  expect_equal(nrow(held), 1L)
  expect_identical(as.character(held$.colour), "setosa")
  # Each row's points are centred on it, in the order of the levels.
  centre <- as.vector(tapply(lay$.offset, lay$.key, mean))
  expect_equal(centre, rep(0, length(centre)))
  first <- lay[lay$.key == lay$.key[1L], ]
  expect_identical(order(-first$.offset), order(as.integer(first$.colour)))
  # One value per colour in legend order; the undefined estimate is NA in
  # its column, never drawn as a point.
  labels <- unlist(lapply(text_layers(p), function(d) as.character(d$label)))
  expect_true("NA" %in% trimws(labels))
  expect_true(any(grepl("^ +0\\.[0-9]{2}$", labels)))
  expect_match(p$labels$caption, "Values follow the legend order.", fixed = TRUE)
  expect_false(any(point_shapes(p) %in% c(3, 4, 8)))
  # The title line sits above the legend; the heading shares the legend line.
  expect_identical(p$labels$title, "Sepal.Length and Petal.Length")
  expect_identical(p$theme$plot.title.position, "panel")
  expect_s3_class(p$theme$strip.text, "element_blank")
  heading <- Filter(function(d) any(d$label == "Estimate"), text_layers(p))
  expect_length(heading, 1L)
  drawn <- ggplot2::layer_data(p, which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))[1L])
  expect_equal(nrow(drawn), sum(lay$.status == "estimate"))
  expect_match(p$labels$caption, "Estimates are undefined for Pearson \\(setosa\\)\\.")
  # The pointer to the diagnostics is a message shown once, not a caption.
  expect_false(grepl("diagnostics", p$labels$caption))
  reset_hints()
  expect_message(draw(fits), "summary(fits, type = \"diagnostics\")", fixed = TRUE)
  expect_no_message(draw(fits))
})

test_that("a failed stratum is named in its row and in the caption", {
  bad <- iris
  bad$Sepal.Length[bad$Species == "setosa"] <- NA
  fits <- suppressWarnings(fit_methods(
    bad, methods = method_set(c("pearson", "ccc"), group_by = "Species"),
    vars = c("Sepal.Length", "Petal.Length"), on_error = "continue"
  ))
  p <- suppressMessages(draw(fits))
  lay <- p$data
  odd <- lay[lay$.status != "estimate", ]
  expect_gt(nrow(odd), 0L)
  labels <- trimws(unlist(lapply(text_layers(p), function(d) as.character(d$label))))
  expect_true(any(grepl("(failed|undefined)$", labels)) || "NA" %in% labels)
  expect_match(p$labels$caption, "(Estimation failed for|Estimates are undefined for) .*setosa")
  expect_false(any(point_shapes(p) %in% c(3, 4, 8)))
})

test_that("five estimators on shared rows keep distinct shapes without crosses", {
  set.seed(3)
  level <- sample(4L, 60, replace = TRUE)
  rate <- function(p) factor(ifelse(stats::runif(60) < p, level, sample(4L, 60, replace = TRUE)), levels = 1:4)
  ratings <- data.frame(r1 = rate(0.8), r2 = rate(0.7), r3 = rate(0.5))
  fits <- fit_methods(ratings, methods = list(
    kappa = method_spec("cohen_kappa"), weighted = method_spec("weighted_kappa", levels = 1:4),
    gwet = method_spec("gwet_ac"), fleiss = method_spec("multirater_kappa"),
    alpha = method_spec("krippendorff_alpha")
  ))
  p <- draw(fits)
  shapes <- point_shapes(p)
  expect_false(any(shapes %in% c(3, 4, 8)))
  expect_length(unique(shapes), 5L)
  # Fleiss kappa and Krippendorff alpha: filled diamond and triangle, in
  # reddish purple and black, not a small diamond and an open circle.
  expect_true(all(c(23, 25) %in% shapes))
  expect_false(any(shapes %in% c(1, 18)))
  expect_identical(.mc_plot_palette[4:5], c("#CC79A7", "#000000"))
  lay <- p$data
  centre <- as.vector(tapply(lay$.offset, lay$.key, mean))
  expect_equal(centre, rep(0, length(centre)))
  # The legend wraps to the width of the figure instead of running off it.
  expect_lte(attr(p, "legend_rows"), 2L)
  expect_identical(.mc_plot_legend_rows(rep("Krippendorff alpha", 8)), 2L)
})

test_that("two pairs with the same estimators use the pair as a sub-heading", {
  set.seed(5)
  n <- 60
  d <- data.frame(a1 = stats::rnorm(n), b1 = stats::rnorm(n), a2 = stats::rnorm(n), b2 = stats::rnorm(n))
  d$b1 <- d$a1 + stats::rnorm(n, sd = 0.5)
  d$b2 <- d$a2 + stats::rnorm(n, sd = 0.5)
  fits <- fit_methods(d, methods = list(
    one = method_set(c(r1 = "pearson", c1 = "ccc"), vars = c("a1", "b1"), defaults = list(ci = TRUE)),
    two = method_set(c(r2 = "pearson", c2 = "ccc"), vars = c("a2", "b2"), defaults = list(ci = TRUE))
  ))
  p <- draw(fits)
  keys <- attr(p$data, "keys")
  expect_identical(keys$label[keys$bold], c("a1 and b1", "a2 and b2"))
  expect_identical(trimws(keys$label[!keys$bold]), c("r1 (Pearson)", "c1 (CCC)", "r2 (Pearson)", "c2 (CCC)"))
  expect_false(any(grepl(", a1 and b1|, a2 and b2", keys$label)))
})

test_that("estimators sharing many groups share rows, and nominal groups sort by estimate", {
  d <- visit_panel()
  d$block <- rep(sprintf("b%02d", 1:6), length.out = nrow(d))
  fits <- fit_methods(d, methods = method_set(c("pearson", "ccc"), group_by = "block"), vars = c("uav", "manual"))
  p <- draw(fits)
  lay <- p$data
  expect_identical(attr(lay, "colour_by"), "estimator")
  expect_equal(attr(lay, "n_rows"), 6L)
  rows <- lay[lay$.spec == "Pearson", ]
  expect_identical(order(rows$.y), order(rows$estimate))
  expect_match(p$labels$caption, "Rows are sorted by Pearson, highest first.", fixed = TRUE)
})

test_that("ordered groups with four or more values give a profile", {
  d <- visit_panel()
  fits <- fit_methods(d, methods = method_set(c(concordance = "ccc", limits = "ba"),
                                              group_by = list(visit = c("site", "visit"))),
                      vars = c("uav", "manual"))
  p <- draw(fits)
  expect_true(inherits(p$data$.t, "Date"))
  expect_setequal(levels(p$data$.series), c("site north", "site south"))
  # One pair: the title line names it, above the legend.
  expect_setequal(levels(p$data$.panel), c("concordance (CCC)", "limits (Bland-Altman), uav - manual (cm)"))
  expect_identical(p$labels$title, "uav and manual")
  expect_null(p$labels$subtitle)
  # Series sharing a visit are shifted by one day in all, so their
  # intervals do not overprint; lines follow the marks.
  expect_false(any(vapply(p$layers, function(l) inherits(l$position, c("PositionDodge", "PositionJitter")), logical(1))))
  expect_setequal(unique(as.numeric(p$data$.xd - p$data$.t)), c(-0.5, 0.5))
  # Stacked panels: the strip on the left is each panel's y-axis title.
  built <- ggplot2::ggplot_build(p)
  expect_identical(p$facet$params$strip.position, "left")
  titles <- p$facet$params$labeller(data.frame(.panel = levels(p$data$.panel)))[[1L]]
  expect_identical(unname(titles), c("Coefficient", "Difference (cm)"))
  # One y-range rule: coefficient panels span the estimates and intervals.
  coef <- p$data[!p$data$.difference & p$data$.status == "estimate", ]
  expect_equal(ggplot2::layer_scales(p, 1L, 1L)$y$range$range,
               range(c(coef$estimate, coef$lwr, coef$upr), finite = TRUE))
  # The solid line is named "Bias" beside the dashed limits of agreement.
  expect_identical(built$plot$scales$get_scales("linetype")$get_labels(), c("Bias", "95% limits of agreement"))
  limit_ci <- vapply(p$layers, function(l) {
    inherits(l$geom, "GeomLinerange") && is.data.frame(l$data) && any(l$data$statistic %in% c("loa_lower", "loa_upper"))
  }, logical(1))
  expect_true(any(limit_ci))
  expect_match(p$labels$caption, "Vertical lines show 95% confidence intervals")
  expect_false(grepl("pointwise", p$labels$caption))
  expect_false(grepl("type =", p$labels$caption))
  # An explicit forest carries no pointer back to the profile.
  reset_hints()
  forest <- expect_no_message(draw(fits, type = "estimates"))
  expect_false(is.null(attr(forest$data, "keys")))
  # Mixed with an ungrouped fit: forest, with a one-time pointer to the profile.
  both <- fit_methods(d, methods = list(
    pooled = method_spec("ccc"),
    by_visit = method_set(c(concordance = "ccc"), group_by = list(visit = c("site", "visit")))
  ), vars = c("uav", "manual"))
  expect_message(forest <- draw(both), "plot(both, type = \"profile\") draws the estimates against visit",
                 fixed = TRUE)
  expect_false(is.null(attr(forest$data, "keys")))
  expect_false(grepl("type =", forest$labels$caption %||% ""))
  expect_no_message(draw(both))
  profile <- draw(both, type = "profile")
  expect_match(profile$labels$caption, "Estimates with no visit are not shown \\(pooled\\)")
})

test_that("agreement-only selections draw Bland-Altman panels with the fitted lines", {
  d <- visit_panel()
  fits <- fit_methods(d, methods = method_set(c(limits = "ba"), group_by = "site"), vars = c("uav", "manual"))
  p <- draw(fits)
  expect_true(all(c("mean", "diff") %in% names(p$data)))
  expect_identical(nlevels(p$data$.panel), 2L)
  # The bias line is the mean of the plotted differences.
  north <- p$data[grepl("north", p$data$.panel), ]
  bias <- tidy(fits)
  bias <- bias$estimate[bias$statistic == "bias" & bias$site == "north"]
  expect_equal(mean(north$diff), bias, tolerance = 1e-8)
  # Line labels sit in the right margin, clear of the points.
  labels <- Filter(function(d) any(grepl("^ Bias ", d$label)), text_layers(p))
  expect_length(labels, 1L)
  expect_true(all(is.infinite(labels[[1L]]$x)))
  forest <- draw(fits, type = "agreement")
  expect_identical(attr(forest$data, "sections"), "difference:cm")
  expect_error(draw(fit_methods(d, methods = "pearson", vars = c("uav", "manual")), type = "agreement"),
               "no agreement tasks")
})

test_that("long pairwise selections switch to heatmaps", {
  set.seed(4)
  x <- matrix(stats::rnorm(30 * 9), 30, dimnames = list(NULL, paste0("v", 1:9)))
  fits <- fit_methods(x, methods = c("pearson", "spearman"))
  heat <- draw(fits)
  expect_true(all(c(".x", ".y", ".panel") %in% names(heat$data)))
  expect_equal(nrow(heat$data), 2L * choose(9, 2))
  wide <- draw(fits, type = "estimates")
  expect_identical(attr(wide$data, "colour_by"), "estimator")
  expect_equal(attr(wide$data, "n_rows"), choose(9, 2))
  expect_equal(attr(draw(fits, max_rows = 100)$data, "n_rows"), choose(9, 2))
  expect_error(draw(fits, max_rows = 0), "max_rows")
  directional <- fit_methods(x[, 1:4], methods = "xi")
  full <- draw(directional, type = "matrix")
  expect_equal(nrow(full$data), 4L * 3L)
  expect_match(full$labels$caption, "Each cell is xi\\(row -> column\\), how well the row variable predicts")
  expect_identical(full$scales$get_scales("fill")$name, "xi")
  # Small matrices print their values, at 7 pt or more, in ink that
  # contrasts with the cell.
  values <- Filter(function(d) any(grepl("^-?[01]\\.[0-9]{2}$", d$label)), text_layers(full))
  expect_length(values, 1L)
  expect_true(all(values[[1L]]$size >= 7 / ggplot2::.pt))
  expect_identical(.mc_plot_ink_on(c("#FFFFFF", "#0B3C5D", "#7FA7CE", "#2C7BB6")),
                   c("grey10", "white", "grey10", "white"))
  # A one-letter task name is left out of the panel title.
  short <- draw(fit_methods(x, methods = list(p = method_spec("pearson"))), type = "matrix")
  expect_identical(levels(short$data$.panel), "Pearson")
})

test_that("thresholded edge lists grey the dropped range on the colour bar", {
  fits <- fit_methods(mtcars[1:6], methods = list(
    p = method_spec("pearson", output = "edge_list", threshold = 0.6)
  ))
  p <- draw(fits, type = "matrix")
  fill <- p$scales$get_scales("fill")
  expect_identical(fill$name, "r")
  expect_true(all(c(-0.6, 0.6) %in% fill$get_breaks()))
  expect_match(p$labels$caption, "below the threshold of 0.6 in absolute value")
  expect_true("dropped" %in% p$data$.cell)
})

test_that("many estimators on two or three pairs are coloured by pair", {
  set.seed(8)
  x <- data.frame(a = stats::rnorm(30))
  x$b <- x$a + stats::rnorm(30)
  x$c <- stats::rnorm(30)
  fits <- fit_methods(x, methods = c("pearson", "spearman", "kendall", "ccc"))
  lay <- draw(fits)$data
  expect_identical(attr(lay, "colour_by"), "pair")
  expect_equal(attr(lay, "n_rows"), 4L)
})

test_that("multi-rater coefficients share the row of their rater set", {
  set.seed(3)
  level <- sample(3L, 50, replace = TRUE)
  rate <- function() factor(ifelse(stats::runif(50) < 0.7, level, sample(3L, 50, replace = TRUE)), levels = 1:3)
  ratings <- data.frame(r1 = rate(), r2 = rate(), r3 = rate())
  fits <- fit_methods(ratings, methods = c("cohen_kappa", "multirater_kappa"))
  keys <- attr(draw(fits)$data, "keys")
  expect_true(any(grepl("^r1, r2, r3$", keys$label)) || any(grepl("^Fleiss kappa, r1, r2, r3$", keys$label)))
})

test_that("every estimator id has an ASCII display label", {
  ids <- names(matrixCorr:::.mc_workflow_registry())
  labels <- .mc_plot_label(ids)
  expect_false(any(labels == ids))
  expect_false(any(grepl("[^ -~]", labels)))
})

test_that("every registered estimator draws alone and with a coefficient beside it", {
  skip_on_cran()
  d <- registry_data()
  registry <- matrixCorr:::.mc_workflow_registry()
  for (id in names(registry)) {
    entry <- registry[[id]]
    case <- registry_call(id, entry, d)
    args <- registry_arguments(id, get(entry$fun, mode = "function"))
    spec <- do.call(method_spec, c(list(id), args))
    alone <- quiet_seeded(fit_methods(case$data, methods = list(fit = spec), design = case$design, vars = case$vars))
    for (type in c("auto", "estimates")) {
      built <- quiet_seeded(ggplot2::ggplot_build(draw(alone, type = type)))
      expect_true(length(built$data) > 0L, info = paste(id, type))
    }
    # A second, ungrouped coefficient on the same data where the role has one.
    partner <- switch(entry$role, matrix = , paired = , mixed = "pearson", ratings = , categorical = "cohen_kappa",
                      repeated_wide = "rmcorr", repeated_long = "ccc_rm_reml")
    if (identical(partner, id)) next
    if (entry$role %in% c("categorical", "ratings") && id == "tetrachoric") partner <- "pearson"
    pair <- quiet_seeded(tryCatch(fit_methods(
      case$data, methods = list(fit = spec, partner = method_spec(partner)),
      design = case$design, vars = case$vars, on_error = "continue"
    ), error = function(e) NULL))
    if (is.null(pair)) next
    built <- quiet_seeded(ggplot2::ggplot_build(draw(pair)))
    expect_true(length(built$data) > 0L, info = paste(id, "with", partner))
  }
})

test_that("grouping levels follow their natural order", {
  expect_identical(.mc_plot_level_order(list("120k", "60k", "90k")), c("60k", "90k", "120k"))
  expect_identical(.mc_plot_level_order(list(10L, 2L, 1L)), c("1", "2", "10"))
  expect_identical(.mc_plot_level_order(list("b", "a")), c("a", "b"))
  days <- list(as.Date("2024-06-13"), as.Date("2024-06-05"))
  expect_identical(.mc_plot_level_order(days), c("2024-06-05", "2024-06-13"))
})

test_that("heatmaps form a specification by group grid and count undefined cells", {
  cars <- mtcars[c("mpg", "disp", "hp", "wt", "qsec", "drat", "am")]
  cars$qsec[cars$am == 1] <- 17
  fits <- suppressWarnings(fit_methods(cars, methods = method_set(c("pearson", "spearman"), group_by = "am"),
                                       on_error = "continue"))
  p <- draw(fits)
  expect_true(all(c(".x", ".y", ".panel") %in% names(p$data)))
  expect_s3_class(p$facet, "FacetGrid")
  # Specifications name the rows on the left; cells fill the width.
  expect_identical(p$facet$params$switch, "y")
  expect_identical(p$theme$strip.placement, "outside")
  expect_false(inherits(p$coordinates, "CoordFixed"))
  expect_null(p$theme$aspect.ratio)
  expect_match(p$labels$caption, "Cells marked NA are undefined \\(10 estimates\\)")
  # Undefined cells are dark grey with NA written on them, unlike values near 0.
  na_text <- Filter(function(d) any(d$label == "NA"), text_layers(p))
  expect_length(na_text, 1L)
  expect_equal(sum(na_text[[1L]]$label == "NA"), 10L)
  expect_true(all(na_text[[1L]]$size >= 7 / ggplot2::.pt))
  undefined <- Filter(function(l) {
    inherits(l$geom, "GeomTile") && is.data.frame(l$data) && nrow(l$data) > 0L && all(l$data$.cell == "undefined")
  }, p$layers)
  expect_length(undefined, 1L)
  expect_identical(undefined[[1L]]$aes_params$fill, "grey55")
  expect_identical(p$scales$get_scales("fill")$name, "Coefficient")
  forest <- suppressMessages(draw(fits, type = "estimates"))
  expect_match(forest$labels$caption, "10 estimates are undefined")
})

test_that("drawn estimates that the diagnostics qualify are flagged in the caption", {
  bad <- iris
  bad$Petal.Length[bad$Species == "setosa"] <- 1
  fits <- suppressWarnings(fit_methods(
    bad, methods = method_set(c("pearson", "ccc"), group_by = "Species", defaults = list(ci = TRUE)),
    vars = c("Sepal.Length", "Petal.Length"), on_error = "continue"
  ))
  p <- suppressMessages(draw(fits))
  expect_match(p$labels$caption, "No interval could be computed for CCC (setosa).", fixed = TRUE)
  expect_match(p$labels$caption, "^Lines show 95% confidence intervals\\. ")
  expect_identical(
    .mc_plot_flag_note(c("A", "B"), c("unavailable interval", "model convergence|boundary variance")),
    c("No interval could be computed for A.", "A convergence problem was reported for B.",
      "The model fit was singular or on a boundary for B.")
  )
  # A specification with no interval at all is named once, by the interval
  # sentence.
  expect_identical(.mc_plot_unlisted_flags(c("A", "B"), c(FALSE, TRUE), c("unavailable interval", "")), c("", ""))
  expect_identical(.mc_plot_unlisted_flags(c("A", "A"), c(FALSE, TRUE), c("unavailable interval", "")),
                   c("unavailable interval", ""))
})

test_that("a zoomed coefficient axis prints three decimals", {
  set.seed(12)
  a <- stats::rnorm(50)
  close <- fit_methods(data.frame(a, b = a + stats::rnorm(50, sd = 0.05)), methods = c("pearson", "ccc"))
  p <- draw(close)
  expect_lt(diff(.mc_plot_coef_limits(p$data$estimate)), 0.2)
  labels <- unlist(lapply(text_layers(p), function(d) as.character(d$label)))
  expect_true(all(grepl("^0\\.[0-9]{3}$", labels[grepl("^0\\.", labels)])))
  expect_true(any(grepl("^0\\.[0-9]{3}$", labels)))
})

test_that("grouped forests put the title line above the legend and title later panels in text", {
  d <- visit_panel()
  d <- d[d$visit == min(d$visit), ]
  attr(d$uav, "units") <- attr(d$manual, "units") <- "cm"
  fits <- fit_methods(d, methods = method_set(c("pearson", "ba"), group_by = "site"), vars = c("uav", "manual"))
  p <- draw(fits)
  expect_identical(attr(p$data, "colour_by"), "stratum")
  expect_identical(p$labels$title, "uav and manual")
  expect_s3_class(p$theme$strip.text, "element_blank")
  later <- Filter(function(d) any(grepl("^Bland-Altman, uav - manual \\(cm\\)$", d$label)), text_layers(p))
  expect_length(later, 1L)
  expect_true(all(is.infinite(later[[1L]]$y)))
  # Values per site for the coefficient, the triple for each Bland-Altman row.
  labels <- unlist(lapply(text_layers(p), function(d) as.character(d$label)))
  expect_true(any(grepl("^-?[0-9.]+ \\(-?[0-9.]+, -?[0-9.]+\\)$", labels)))
})
