test_that("Bland-Altman point estimates keep the native values and direction", {
  x <- c(1, 2, 3, 4, 6, 7)
  y <- c(1.4, 1.8, 3.1, 4.2, 5.5, 7.4)
  forward <- ba(x, y)
  reverse <- ba(y, x)
  est <- estimate(forward)
  back <- estimate(reverse)
  expect_equal(est$bias, as.numeric(forward$mean.diffs))
  expect_equal(est$loa_low, as.numeric(forward$lower.limit))
  expect_equal(est$loa_up, as.numeric(forward$upper.limit))
  expect_false(any(c("loa_lower", "loa_upper") %in% names(est)))
  expect_equal(back$bias, -est$bias)
  expect_equal(back$loa_low, -est$loa_up)
  expect_equal(back$loa_up, -est$loa_low)
  expect_false(isTRUE(all.equal(est$bias, summary(forward)$bias)))

  wide <- data.frame(uav = x, manual = y, sensor = y + 0.3)
  matrix_fit <- ba(wide)
  matrix_est <- estimate(matrix_fit)
  expect_equal(matrix_est$bias, c(
    matrix_fit$bias["uav", "manual"],
    matrix_fit$bias["uav", "sensor"],
    matrix_fit$bias["manual", "sensor"]
  ))
  expect_equal(matrix_est$loa_low[[1L]], matrix_fit$loa_lower["uav", "manual"])

  long <- data.frame(
    subject = rep(1:6, each = 4),
    time = rep(1:2, 12),
    method = rep(rep(c("A", "B"), each = 2), 6),
    y = rep(c(x, y), length.out = 24)
  )
  repeated <- ba_rm(long, response = "y", subject = "subject", method = "method", time = "time")
  repeated_est <- estimate(repeated)
  expect_equal(repeated_est$bias, as.numeric(repeated$mean.diffs))
  expect_equal(repeated_est$loa_low, as.numeric(repeated$lower.limit))
  expect_equal(repeated_est$loa_up, as.numeric(repeated$upper.limit))

  fits <- fit_methods(
    data.frame(uav = x, manual = y),
    vars = c("uav", "manual"),
    methods = "ba"
  )
  expect_equal(estimate(fits)$ba, estimate(ba(x, y)))
  expect_equal(estimate(fits)$ba$bias, as.numeric(fits$ba$mean.diffs))
  expect_error(estimate(structure(list(other = 1), class = "ba")), "Bland-Altman")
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

  dat <- data.frame(uav = 1:8, manual = 1:8 + 1e-4)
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
