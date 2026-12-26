plot_panel <- function() {
  set.seed(18)
  reference <- stats::rnorm(40)
  method <- reference + stats::rnorm(40, sd = 0.3)
  data.frame(reference, method)
}

test_that("one fit draws its native plot and several fits share one axis", {
  x <- plot_panel()
  single <- fit_methods(x, methods = "pearson")
  expect_null(attr(plot(single)$data, "keys"))
  fits <- fit_methods(x, methods = c("pearson", "spearman", "ccc"),
                      defaults = list(ci = TRUE))
  p <- plot(fits)
  lay <- p$data
  expect_identical(attr(lay, "sections"), "coefficient")
  expect_equal(attr(lay, "n_rows"), 3L)
  keys <- attr(lay, "keys")
  expect_identical(keys$label[keys$bold], c("Association", "Concordance"))
  expect_identical(attr(lay, "colour_by"), "none")
  expect_identical(attr(lay, "subtitle"), "reference and method")
  expect_match(p$labels$caption, "pointwise 95%")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("differences get their own panel with the measurement unit", {
  x <- plot_panel()
  attr(x$reference, "units") <- attr(x$method, "units") <- "mg/L"
  fits <- fit_methods(x, methods = c("pearson", "ba"))
  lay <- plot(fits)$data
  expect_identical(attr(lay, "sections"), c("coefficient", "difference:mg/L"))
  expect_match(attr(lay, "titles")[["difference:mg/L"]], "reference - method \\(mg/L\\)")
  ba <- lay[lay$.difference, ]
  expect_setequal(ba$statistic, c("bias", "loa_lower", "loa_upper"))
  expect_length(unique(ba$.y), 1L)
})

test_that("a small grouping column is drawn by colour in fixed slots", {
  bad <- iris
  bad$Petal.Length[bad$Species == "setosa"] <- 1
  fits <- suppressWarnings(fit_methods(
    bad, methods = method_set(c("pearson", "ccc"), group_by = "Species"),
    vars = c("Sepal.Length", "Petal.Length"), on_error = "continue"
  ))
  p <- suppressWarnings(plot(fits))
  lay <- p$data
  expect_identical(attr(lay, "colour_by"), "stratum")
  expect_identical(levels(lay$.colour), levels(iris$Species))
  held <- lay[lay$.status != "estimate", ]
  expect_equal(nrow(held), 1L)
  expect_identical(as.character(held$.colour), "setosa")
  # setosa keeps the top slot in both rows.
  slots <- tapply(lay$.offset, as.character(lay$.colour), unique)
  expect_true(all(lengths(slots) == 1L))
  expect_gt(slots[["setosa"]], slots[["virginica"]])
  expect_match(p$labels$caption, "diagnostics")
})

test_that("long pairwise selections switch to heatmaps or an overview", {
  set.seed(4)
  x <- matrix(stats::rnorm(30 * 9), 30, dimnames = list(NULL, paste0("v", 1:9)))
  fits <- fit_methods(x, methods = c("pearson", "spearman"))
  heat <- plot(fits)
  expect_true(all(c(".x", ".y", ".panel") %in% names(heat$data)))
  expect_equal(nrow(heat$data), 2L * choose(9, 2))
  overview <- plot(fits, type = "estimates")
  expect_true(attr(overview$data, "overview"))
  wide <- plot(fits, max_rows = 100)
  expect_identical(attr(wide$data, "colour_by"), "estimator")
  expect_equal(attr(wide$data, "n_rows"), choose(9, 2))
  expect_error(plot(fits, max_rows = 0), "max_rows")
})

test_that("every estimator id has a display label", {
  ids <- names(.mc_workflow_registry())
  expect_false(any(.mc_plot_label(ids) == ids))
})
