reporting_panel <- function() {
  data.frame(
    subject = rep(sprintf("S%02d", 1:4), each = 3),
    time = rep(1:3, times = 4),
    gender = rep(c("Female", "Male"), each = 6),
    uav = c(10, 12, 13, 11, 12, 14, 20, 21, 23, 19, 22, 24),
    manual = c(9.6, 11.5, 12.7, 10.8, 11.9, 13.6, 19.4, 20.6, 22.5, 18.7, 21.4, 23.6),
    stringsAsFactors = FALSE
  )
}

test_that("the default print and summary report estimates rather than the design table", {
  dat <- reporting_panel()
  fits <- suppressWarnings(fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject", time = "time"),
    methods = c("pearson", "rmcorr", "ccc", "ba")
  ))
  printed <- paste(capture.output(fits), collapse = "\n")
  expect_match(printed, "Successful: 4")
  expect_match(printed, "Within-subject association")
  expect_match(printed, "independent observational pairs")
  expect_match(printed, "type = \"diagnostics\"")
  expect_no_match(printed, "design_used")

  summarised <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(summarised, "Association")
  expect_match(summarised, "Pearson")
  expect_match(summarised, "RMcorr")
  expect_match(summarised, "Concordance")
  agreement <- paste(capture.output(summary(fits, name = "ba")), collapse = "\n")
  expect_match(agreement, "Bias")
  expect_match(agreement, "Lower agreement limit")
  expect_match(agreement, "Upper agreement limit")
  expect_no_match(agreement, "design_used")

  design <- summary(fits, type = "design")
  expect_s3_class(design, "data.frame")
  expect_true(all(c("design_used", "design_unused", "n_tasks") %in% names(design)))
  expect_identical(sum(design$n_tasks), 4L)
})

test_that("selectors are shared and reject unknown or empty requests", {
  dat <- reporting_panel()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = c("pearson", "ccc"),
    group_by = list(overall = character(0), gender = "gender")
  )
  expect_error(summary(fits, name = "missing"), "missing")
  expect_error(tidy(fits, domain = "agreement"), "agreement")
  expect_error(estimate(fits, grouping = "time"), "time")
  expect_error(ci(fits, estimator = "pearson", domain = "concordance"), "no task")

  gender <- paste(capture.output(summary(fits, grouping = "gender")), collapse = "\n")
  expect_match(gender, "Female")
  expect_match(gender, "Male")
  expect_match(gender, "Pearson")
  expect_match(gender, "CCC")
  expect_no_match(gender, "Overall")

  association <- paste(capture.output(summary(fits, domain = "association")), collapse = "\n")
  expect_match(association, "Pearson")
  expect_no_match(association, "CCC")

  pearson_rows <- tidy(fits, name = "pearson")
  expect_true(all(pearson_rows$method == "pearson"))
  expect_true(all(c("estimate", "lwr", "upr", "n_subjects") %in% names(pearson_rows)))
  expect_s3_class(pearson_rows, "data.frame")
})

test_that("Bland-Altman intervals are not printed as the limits of agreement", {
  dat <- reporting_panel()
  fits <- suppressWarnings(fit_methods(dat, vars = c("uav", "manual"), methods = "ba"))
  table <- tidy(fits)
  bias <- table$estimate[table$statistic == "bias"]
  limit <- table$estimate[table$statistic == "loa_lower"]
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, .mc_fmt_num(bias), fixed = TRUE)
  expect_match(text, .mc_fmt_num(limit), fixed = TRUE)
  expect_match(text, "Lower CI")
  expect_match(text, "95% confidence intervals")
  expect_equal(bias, as.numeric(fits$ba$mean.diffs))
  expect_false(isTRUE(all.equal(table$lwr[table$statistic == "bias"], limit)))
  expect_equal(table$lwr[table$statistic == "loa_lower"], unname(ci(fits$ba)$loa_low[["lwr"]]))
  printed <- paste(capture.output(table), collapse = "\n")
  expect_match(printed, "matrixCorr estimates")
  expect_match(printed, "Bias")
  expect_false(grepl("n_subjects", printed))
  expect_true("n_subjects" %in% names(table))
})

test_that("ICC summary shows the requested coefficient and keeps the ANOVA table", {
  ratings <- data.frame(
    a = c(1, 2, 3, 4, 5, 6),
    b = c(1.2, 1.8, 3.1, 3.9, 5.2, 5.7),
    c = c(0.8, 2.1, 2.7, 4.2, 4.9, 6.1)
  )
  fits <- fit_methods(
    ratings,
    methods = method_spec(
      "icc",
      model = "twoway_mixed",
      type = "consistency",
      unit = "single",
      scope = "overall",
      ci = TRUE
    )
  )
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, "Two-way mixed")
  expect_match(text, "Consistency")
  expect_match(text, "Single measurement")
  expect_match(text, "ICC:")
  expect_match(text, "confidence interval:")
  full <- tidy(fits)
  expect_true(sum(full$selected) == 1L)
  expect_gt(nrow(full), 1L)
  selected <- fits$icc$coefficients[fits$icc$coefficients$coefficient == "ICC3", ]
  expect_identical(estimate(fits)$icc, c(ICC3 = selected$estimate))
  expect_identical(ci(fits)$icc$lwr, c(ICC3 = selected$lwr))
  expect_identical(ci(fits)$icc$upr, c(ICC3 = selected$upr))
  expect_length(estimate(extract_fit(fits, "icc")), 6L)
  expect_equal(fits$icc, icc(
    ratings,
    model = "twoway_mixed",
    type = "consistency",
    unit = "single",
    scope = "overall",
    ci = TRUE
  ))
})

test_that("estimate and ci accept the same selectors and keep native objects", {
  dat <- reporting_panel()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = list(
      association = method_spec("pearson", ci = TRUE),
      concordance = method_spec("ccc", ci = TRUE)
    ),
    group_by = "gender"
  )
  expect_equal(estimate(fits, name = "association"), lapply(fits$association, estimate))
  expect_equal(ci(fits, name = "concordance"), lapply(fits$concordance, ci))
  gender <- estimate(fits, domain = "association", grouping = "gender")
  expect_type(gender, "list")
  expect_length(gender, 2L)
  expect_equal(estimate(fits)$association, lapply(fits$association, estimate))
  expect_false(is.matrix(estimate(fits)))
})

test_that("a large correlation is summarised without listing every pair", {
  set.seed(1)
  mat <- matrix(
    rnorm(30 * 70),
    30,
    70,
    dimnames = list(NULL, paste0("v", seq_len(70)))
  )
  sparse <- fit_methods(
    mat[, seq_len(20)],
    methods = list(screen = method_spec("pearson", output = "sparse", threshold = 0))
  )
  sparse_text <- paste(capture.output(summary(sparse)), collapse = "\n")
  expect_match(sparse_text, "sparse")
  expect_lt(nchar(sparse_text), 400)
  expect_true(inherits(sparse$screen, "sparseMatrix"))
  expect_equal(
    sparse$screen,
    pearson_corr(mat[, seq_len(20)], output = "sparse", threshold = 0)
  )

  fits <- fit_methods(mat, methods = "pearson")
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, "70 variables")
  expect_lt(nchar(text), 400)
  expect_error(tidy(fits), "pairs")
  expect_equal(fits$pearson, pearson_corr(mat))
})

test_that("failed tasks remain visible and do not replace successful estimates", {
  dat <- reporting_panel()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    on_error = "continue",
    methods = list(
      association = "pearson",
      within = method_spec("rmcorr", group_by = "subject")
    )
  )
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, "Failed")
  expect_match(text, "two distinct subjects")
  expect_equal(fits$association, pearson_corr(dat[, c("uav", "manual")]))
  expect_s3_class(fits$within, "matrixCorr_grouped_fit")
  diagnostics <- summary(fits, type = "diagnostics")
  expect_true(any(diagnostics$status == "failed"))
})

test_that("multiple datasets are identified in the summary", {
  dat <- reporting_panel()
  ratings <- data.frame(
    a = c(1, 2, 3, 4, 5, 6),
    b = c(1.1, 2.2, 2.8, 4.1, 4.9, 6.2)
  )
  fits <- fit_methods(
    list(heights = dat, ratings = ratings),
    methods = list(
      association = method_spec("pearson", dataset = "heights", vars = c("uav", "manual")),
      reliability = method_spec(
        "icc", dataset = "ratings", model = "twoway_mixed",
        type = "consistency", unit = "single", scope = "overall"
      )
    )
  )
  text <- paste(capture.output(summary(fits, type = "design")), collapse = "\n")
  expect_match(text, "heights")
  expect_match(text, "ratings")
  expect_match(paste(capture.output(fits), collapse = "\n"), "heights")
})

test_that("printed tidy groups come from task metadata, not the scheme name", {
  dat <- data.frame(
    gender = rep(c("F", "M"), each = 6),
    uav = c(1, 2, 3, 2, 3, 4, 10, 11, 12, 11, 12, 13),
    manual = c(1.2, 2.1, 2.8, 1.5, 2.4, 3.2, 8, 9, 10, 8.5, 9.2, 10.1)
  )
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = "pearson",
    group_by = list(demographic = "gender")
  )
  table <- tidy(fits)
  expect_true("gender" %in% names(table))
  expect_identical(attr(table, "group_columns"), "gender")
  printed <- paste(capture.output(table), collapse = "\n")
  expect_match(printed, "gender")
  expect_match(printed, "F")
  expect_match(printed, "M")
})

test_that("small non-zero estimates are not printed as zero", {
  expect_false(identical(.mc_fmt_num(1.23e-7), "0.000"))
  expect_match(.mc_fmt_num(1.23e-7), "1.23e-07")
  expect_equal(.mc_offdiag_pairs(50000), 50000 * 49999 / 2)
  expect_true(is.finite(.mc_offdiag_pairs(50000)))
})

test_that("two pearson specifications keep their own intervals", {
  dat <- data.frame(uav = 1:8, manual = c(1.1, 1.8, 3.4, 3.9, 7.5, 9.2, 10.1, 10.8))
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = list(
      pearson_90 = method_spec("pearson", ci = TRUE, conf_level = 0.90),
      pearson_95 = method_spec("pearson", ci = TRUE, conf_level = 0.95)
    )
  )
  expect_identical(fits$pearson_90, pearson_corr(dat, ci = TRUE, conf_level = 0.90))
  expect_identical(fits$pearson_95, pearson_corr(dat, ci = TRUE, conf_level = 0.95))
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, "pearson_90")
  expect_match(text, "pearson_95")
  expect_false(isTRUE(all.equal(
    ci(fits, name = "pearson_90"),
    ci(fits, name = "pearson_95")
  )))
})

test_that("absent correlation confidence intervals need no long table", {
  data <- reporting_panel()[, c("uav", "manual")]
  fits <- fit_methods(data, methods = "pearson")
  local_mocked_bindings(tidy = function(...) stop("unexpected long table"))
  expect_null(ci(fits)$pearson)
})

test_that("unexpected extraction failures propagate through workflow accessors", {
  fits <- fit_methods(reporting_panel(), vars = c("uav", "manual"), methods = "pearson")
  local_mocked_bindings(estimate = function(...) stop("unexpected extraction error"))
  expect_error(estimate.matrixCorr_fitset(fits), "unexpected extraction error")
})

test_that("edge pairs remain distinct when measurement names contain separators", {
  data <- matrix(seq_len(24), 6, 4,
                 dimnames = list(NULL, c("u", "v\037w", "u\037v", "w")))
  fits <- fit_methods(data, methods = method_spec("pearson", output = "edge_list", diag = FALSE))
  expect_equal(.mc_reported_pairs(fits$pearson), choose(ncol(data), 2))
})

test_that("tidy prints values for grouping names that contain separators", {
  data <- data.frame(a = 1:8, b = c(2, 4, 1, 6, 3, 5, 8, 7))
  name <- "district\037code"
  data[[name]] <- rep(c("north", "south"), each = 4)
  fits <- fit_methods(data, methods = "pearson", group_by = name)
  rows <- tidy(fits)
  expect_identical(rows[[name]], c("north", "south"))
  expect_match(paste(capture.output(print(rows)), collapse = "\n"), "north")
  expect_match(paste(capture.output(print(rows)), collapse = "\n"), "south")
})

test_that("undefined ICC results coexist with successful workflow reporting", {
  x <- data.frame(a = 1, b = 1, c = 1)[rep(1L, 8L), ]
  y <- data.frame(a = 1:8, b = (1:8)^2, c = 1)
  specs <- list(method_spec("icc", name = "constant", dataset = "x", ci = TRUE),
                method_spec("icc", name = "partial", dataset = "y", ci = TRUE),
                overall = method_spec("icc", dataset = "y", vars = c("a", "b"),
                                      scope = "overall", ci = TRUE))
  f <- fit_methods(list(x = x, y = y), methods = specs)
  out <- tidy(f)
  const <- out[out$name == "constant", ]
  expect_identical(nrow(const), 3L)
  expect_true(all(is.na(const$estimate)))
  expect_equal(const$n_complete, rep(8, 3))
  dg <- summary(f, type = "diagnostics")
  expect_equal(dg$n_estimated, c(0, 1, 1))
  expect_equal(dg$n_estimands, c(3, 3, 1))
  expect_no_error(summary(f))
  expect_no_error(ci(f))
  native <- extract_fit(f, "overall")$coefficients
  overall <- out[out$name == "overall", ]
  expect_equal(overall$p_value, native$p_value)
  expect_equal(overall$test_statistic, native$statistic)
})

test_that("native tidy harmonisation handles empty and malformed results distinctly", {
  task <- list(estimator = "icc", specification = "report", vars = c("a", "b"))
  empty <- matrixCorr:::.mc_harmonise_tidy(data.frame(estimate = numeric()), task)
  expect_equal(nrow(empty), 0L)
  expect_type(empty$statistic, "character")
  expect_type(empty$lwr, "double")
  expect_error(matrixCorr:::.mc_harmonise_tidy(data.frame(item1 = "a"), task),
               "Malformed native tidy result.*report")
})

test_that("zero available correlation pairs keep a typed workflow schema", {
  dat <- data.frame(a = rep(1, 6), b = rep(2, 6))
  native <- tidy(pearson_corr(dat, ci = TRUE))
  expect_identical(nrow(native), 0L)
  expect_type(native$estimate, "double")
  expect_type(native$item1, "character")
  fits <- fit_methods(dat, methods = method_spec("pearson", ci = TRUE))
  table <- tidy(fits)
  expect_identical(nrow(table), 0L)
  expect_type(table$estimate, "double")
  expect_no_error(summary(fits))
})

test_that("an empty thresholded edge workflow reports zero estimates", {
  dat <- data.frame(a = c(-1, -1, 1, 1), b = c(-1, 1, -1, 1))
  for (include_diagonal in c(FALSE, TRUE)) {
    fits <- fit_methods(dat, methods = method_spec("pearson", output = "edge_list",
                                                   threshold = .9, diag = include_diagonal))
    expect_equal(nrow(tidy(fits)), 0L)
    expect_type(tidy(fits)$estimate, "double")
  }
})
