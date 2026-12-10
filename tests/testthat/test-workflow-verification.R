test_that("automatic measurements stay the same across grouping schemes", {
  dat <- data.frame(
    subject = rep(1:4, each = 3),
    time = rep(1:3, times = 4),
    gender = rep(c("F", "M"), each = 6),
    year = rep(2020, 12),
    uav = c(1, 2, 3, 2, 3, 4, 10, 11, 12, 11, 12, 13),
    manual = c(1.2, 2.1, 2.8, 1.5, 2.4, 3.2, 8, 9, 10, 8.5, 9.2, 10.1)
  )
  fits <- fit_methods(
    dat,
    design = list(subject = "subject"),
    methods = "pearson",
    group_by = list(
      overall = character(0),
      gender = "gender",
      time = "time"
    )
  )
  selected <- lapply(attr(fits, "tasks"), `[[`, "vars")
  expect_true(all(vapply(selected, function(vars) identical(vars, selected[[1L]]), logical(1))))
  expect_false("time" %in% selected[[1L]])
  expect_false("subject" %in% selected[[1L]])
  expect_identical(selected[[1L]], c("year", "uav", "manual"))
  overall <- extract_fit(fits, "pearson", grouping = "overall")
  expect_identical(overall, pearson_corr(dat[, c("year", "uav", "manual")]))
  by_time <- extract_fit(fits, "pearson", group = list(time = 1))
  expect_s3_class(by_time, "pearson_corr")
  slice <- dat[dat$time == 1, c("year", "uav", "manual")]
  expect_identical(by_time, pearson_corr(slice))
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

test_that("shared preparation does not change pearson or CCC", {
  dat <- data.frame(
    uav = c(1, 2, 3, 4, 8, 9, 10, 11),
    manual = c(1.1, 1.8, 3.4, 3.9, 7.5, 9.2, 10.1, 10.8),
    sensor = c(0.9, 2.2, 2.7, 4.4, 8.1, 8.6, 10.4, 11.2)
  )
  fit_one <- function(share) {
    old <- options(matrixCorr.share_preparation = share)
    on.exit(options(old), add = TRUE)
    fit_methods(dat, vars = c("uav", "manual", "sensor"), methods = c("pearson", "ccc"))
  }
  shared <- fit_one(TRUE)
  private <- fit_one(FALSE)
  native_p <- pearson_corr(dat)
  native_c <- ccc(dat)
  expect_identical(shared$pearson, native_p)
  expect_identical(shared$ccc, native_c)
  expect_identical(private$pearson, native_p)
  expect_identical(private$ccc, native_c)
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
