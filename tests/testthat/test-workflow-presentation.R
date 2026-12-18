test_that("workflow Bland-Altman tables preserve full precision and direction", {
  x <- c(1, 2, 3, 4, 6, 7)
  y <- c(1.4, 1.8, 3.1, 4.2, 5.5, 7.4)
  data <- data.frame(x = x, y = y)
  forward <- fit_methods(data, vars = c("x", "y"), methods = "ba")
  reverse <- fit_methods(data, vars = c("y", "x"), methods = "ba")
  expect_equal(tidy(reverse)$estimate, -tidy(forward)$estimate[c(1L, 3L, 2L)])
  expect_identical(estimate(forward)$ba, estimate(ba(x, y)))
  expect_identical(estimate(ba(x, y), digits = 6)$loa_low, round(ba(x, y)$lower.limit, 6))
  expect_identical(estimate(forward)$ba$loa_low, as.numeric(ba(x, y)$lower.limit))
  expect_identical(sort(tidy(forward)$estimate),
                   sort(as.numeric(unlist(ba(x, y)[c("mean.diffs", "lower.limit", "upper.limit")]))))
  mode_two <- fit_methods(data, vars = c("x", "y"), methods = method_spec("ba", mode = 2L))
  expect_identical(tidy(mode_two)$item1, rep("y", 3L))
  expect_identical(tidy(mode_two)$item2, rep("x", 3L))
  expect_identical(tidy(mode_two)$estimate, tidy(reverse)$estimate)
})

test_that("display precision does not turn near-perfect or tiny values into exact bounds", {
  expect_identical(.mc_fmt_num(1), "1.0000")
  expect_identical(.mc_fmt_num(0), "0.0000")
  expect_identical(.mc_fmt_num(-1), "-1.0000")
  expect_false(identical(.mc_fmt_num(0.99998), "1.0000"))
  expect_false(identical(.mc_fmt_num(-0.99998), "-1.0000"))
  expect_match(.mc_fmt_num(0.99998), "0.99998")
  expect_false(identical(.mc_fmt_num(1.23e-7), "0.0000"))
  expect_match(.mc_fmt_num(1.23e-7), "1.23e-07")
  expect_match(.mc_fmt_num(123456789.123456), "123456789.1235")

  # The correlation is just below 1 (about 1 - 9e-8), not exactly 1, so the
  # display must not round it to a bound on any BLAS.
  dat <- data.frame(uav = 1:8, manual = 1:8 + 1e-3 * rep(c(1, -1), 4))
  native <- pearson_corr(dat)
  fits <- fit_methods(dat, methods = "pearson")
  before <- fits$pearson[1, 2]
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, .mc_fmt_num(before), fixed = TRUE)
  expect_false(identical(.mc_fmt_num(before), "1.0000"))
  expect_identical(fits$pearson, native)
  expect_equal(unname(fits$pearson[1, 2]), unname(before))
})

test_that("grouping identifiers keep their type and non-applicable fields stay missing", {
  dat <- data.frame(
    subject = rep(1:4, each = 3),
    time = rep(1:3, times = 4),
    gender = factor(rep(c("Female", "Male"), each = 6)),
    day = as.Date("2020-01-01") + rep(0:2, times = 4),
    when = as.POSIXct("2020-01-01 08:00:00", tz = "UTC") + rep(0:2, times = 4) * 3600,
    uav = c(10, 12, 13, 11, 12, 14, 20, 21, 23, 19, 22, 24),
    manual = c(9.6, 11.5, 12.7, 10.8, 11.9, 13.6, 19.4, 20.6, 22.5, 18.7, 21.4, 23.6)
  )
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = "pearson",
    group_by = list(overall = character(0), time = "time", day = "day", when = "when", gender = "gender")
  )
  table <- tidy(fits)
  expect_type(table$time, "integer")
  expect_s3_class(table$day, "Date")
  expect_s3_class(table$when, "POSIXct")
  expect_s3_class(table$gender, "factor")
  expect_true(all(is.na(table$gender[table$grouping == "overall"])))
  expect_true(all(is.na(table$time[table$grouping == "gender"])))
  printed <- paste(capture.output(table), collapse = "\n")
  expect_match(printed, "\u2014")
  expect_match(printed, "2020-01-01")
  expect_match(printed, "Female")
  expect_false(grepl("1.0000", printed))
  expect_match(printed, "1")
})

test_that("mixed confidence levels stay attached to their specifications", {
  dat <- data.frame(uav = 1:8, manual = c(1.1, 1.8, 3.4, 3.9, 7.5, 9.2, 10.1, 10.8))
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = list(
      pearson_90 = method_spec("pearson", ci = TRUE, conf_level = 0.90),
      pearson_95 = method_spec("pearson", ci = TRUE, conf_level = 0.95)
    )
  )
  table <- tidy(fits)
  expect_equal(table$conf_level[table$name == "pearson_90"], 0.90)
  expect_equal(table$conf_level[table$name == "pearson_95"], 0.95)
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, "90%")
  expect_match(text, "95%")
  expect_match(text, "Level")
  expect_identical(fits$pearson_90, pearson_corr(dat, ci = TRUE, conf_level = 0.90))
})

test_that("warnings point at the diagnostic summary and keep the original message", {
  dat <- data.frame(
    subject = rep(sprintf("S%02d", 1:4), each = 3),
    uav = c(10, 12, 13, 11, 12, 14, 20, 21, 23, 19, 22, 24),
    manual = c(9.6, 11.5, 12.7, 10.8, 11.9, 13.6, 19.4, 20.6, 22.5, 18.7, 21.4, 23.6)
  )
  fits <- suppressWarnings(fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    methods = "ba"
  ))
  printed <- paste(capture.output(fits), collapse = "\n")
  summarised <- paste(capture.output(summary(fits)), collapse = "\n")
  diagnostics <- summary(fits, type = "diagnostics")
  expect_match(printed, "independent observational pairs")
  expect_match(printed, "type = \"diagnostics\"")
  expect_no_match(printed, "Repeated observations detected")
  expect_match(summarised, "type = \"diagnostics\"")
  expect_match(summarised, "1 successful task")
  expect_equal(diagnostics$n_warnings, 1L)
  expect_match(diagnostics$warnings, "independent observational pairs")
  expect_identical(diagnostics$status, "success")
})

test_that("sparse and wide summaries do not replace the fitted object", {
  set.seed(2)
  wide <- matrix(rnorm(80), 20, 8, dimnames = list(NULL, letters[1:8]))
  sparse <- pearson_corr(wide, output = "sparse", threshold = 0)
  fits <- fit_methods(
    wide,
    methods = list(screen = method_spec("pearson", output = "sparse", threshold = 0))
  )
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, "stored entries")
  expect_identical(fits$screen, sparse)
  expect_false(is.matrix(fits$screen))
  dense <- fit_methods(wide, methods = "pearson")
  dense_text <- paste(capture.output(summary(dense)), collapse = "\n")
  expect_match(dense_text, "off-diagonal pairs")
  expect_identical(dense$pearson, pearson_corr(wide))
})
