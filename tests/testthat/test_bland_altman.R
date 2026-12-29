test_that("structure, classes and lengths are correct", {
  set.seed(1)
  x <- rnorm(20, 100, 10)
  y <- x + rnorm(20, 0, 8)

  ba <- ba(x, y)

  expect_s3_class(ba, "ba")
  expect_true(all(c("means","diffs","groups","based.on",
                    "lower.limit","mean.diffs","upper.limit",
                    "lines","CI.lines","loa_multiplier","critical.diff") %in% names(ba)))
  expect_false(any(c("groups", "based.on", "lines", "CI.lines") %in% names(unclass(ba))))

  # basic size checks
  expect_equal(length(ba$means), ba$based.on)
  expect_equal(length(ba$diffs), ba$based.on)
  expect_equal(nrow(ba$groups),  ba$based.on)

  # named vectors present
  expect_true(all(c("lower.limit","mean.diffs","upper.limit") %in% names(ba$lines)))
  expect_true(all(c("lower.limit.ci.lower","lower.limit.ci.upper",
                    "mean.diff.ci.lower","mean.diff.ci.upper",
                    "upper.limit.ci.lower","upper.limit.ci.upper")
                  %in% names(ba$CI.lines)))
})

test_that("ba stores a smaller canonical object than the legacy expanded layout", {
  set.seed(31)
  fit <- ba(rnorm(200), rnorm(200))

  legacy_like <- c(
    unclass(fit),
    list(
      groups = fit$groups,
      based.on = fit$based.on,
      lines = fit$lines,
      CI.lines = fit$CI.lines
    )
  )

  expect_lt(as.numeric(object.size(fit)), as.numeric(object.size(legacy_like)))
})

test_that("matches known output on the 12-row example (exact numbers)", {
  example.data <- data.frame(
    sex = gl(2, 6, labels = c("f", "m")),
    m1  = c(16,10,14,18,16,15,18,19,14,11,11,17),
    m2  = c(18, 9,15,19,19,13,19,20,14,11,13,17)
  )
  ba <- ba(example.data$m1, example.data$m2)

  expect_equal(as.numeric(ba$based.on), 12L)
  expect_equal(as.numeric(ba$mean.diffs),  -2/3,      tolerance = 1e-6)
  expect_equal(as.numeric(ba$lower.limit), -3.353217, tolerance = 1e-6)
  expect_equal(as.numeric(ba$upper.limit),  2.019883, tolerance = 1e-6)
  expect_equal(as.numeric(ba$critical.diff), 2.68655, tolerance = 1e-5)

  d <- example.data$m1 - example.data$m2
  for (z in c(0.5, 1.96, 3)) {
    fit <- matrixCorr::ba(example.data$m1, example.data$m2, loa_multiplier = z)
    se <- sd(d) * sqrt(1 / 12 + z^2 / 22)
    half <- qt(0.975, 11) * c(se, sd(d) / sqrt(12), se)
    limits <- mean(d) + c(-z, 0, z) * sd(d)
    expect_equal(as.numeric(fit$lines), limits)
    expect_equal(as.numeric(fit$critical.diff), z * sd(d))
    expect_equal(unname(fit$CI.lines), as.vector(rbind(limits - half, limits + half)))
  }
})

test_that("summary.ba returns a compact summary object and prints grouped sections", {
  set.seed(11)
  x <- rnorm(40, 100, 10)
  y <- x + rnorm(40, 0, 8)

  fit <- ba(x, y)
  sm <- summary(fit)

  expect_s3_class(sm, "summary.ba")
  expect_true(all(c("n_obs", "bias", "sd_loa", "loa_low", "loa_up", "width",
                    "loa_multiplier", "bias_lwr", "bias_upr",
                    "lo_lwr", "lo_upr", "up_lwr", "up_upr") %in% names(sm)))

  out <- capture.output(print(sm))
  expect_true(any(grepl("^Agreement estimates$", out)))
  expect_true(any(grepl("^Confidence intervals$", out)))
})

test_that("ba accepts wide input and returns pairwise matrices", {
  set.seed(12)
  dat <- data.frame(
    A = rnorm(40, 100, 8),
    B = rnorm(40, 101, 9),
    C = rnorm(40,  99, 7)
  )

  fit <- ba(dat)
  sm <- summary(fit)

  expect_s3_class(fit, "ba_matrix")
  expect_s3_class(sm, "summary.ba_matrix")
  expect_equal(dim(fit$bias), c(3L, 3L))
  expect_equal(fit$methods, c("A", "B", "C"))
  expect_equal(unname(diag(fit$bias)), rep(NA_real_, 3L))
  expect_equal(fit$bias[lower.tri(fit$bias)], -t(fit$bias)[lower.tri(fit$bias)], tolerance = 1e-12)
  expect_equal(fit$sd_loa[lower.tri(fit$sd_loa)], t(fit$sd_loa)[lower.tri(fit$sd_loa)], tolerance = 1e-12)
  expect_equal(nrow(sm), 3L)
  expect_true(all(c("item1", "item2", "bias", "sd_loa", "loa_low", "loa_up",
                    "width", "n_obs", "bias_lwr", "bias_upr",
                    "lo_lwr", "lo_upr", "up_lwr", "up_upr") %in% names(sm)))
})

test_that("wide ba honors mode orientation", {
  set.seed(13)
  dat <- data.frame(
    A = rnorm(30),
    B = rnorm(30),
    C = rnorm(30)
  )

  fit1 <- ba(dat, mode = 1L)
  fit2 <- ba(dat, mode = 2L)

  expect_equal(fit1$bias, -fit2$bias, tolerance = 1e-12)
  expect_equal(fit1$loa_lower, -fit2$loa_upper, tolerance = 1e-12)
  expect_equal(fit1$loa_upper, -fit2$loa_lower, tolerance = 1e-12)
})

test_that("wide ba skips contrasts with fewer than two complete pairs", {
  dat <- data.frame(
    A = c(1, 2, NA, NA),
    B = c(1, 2, 3, NA),
    C = c(NA, NA, 3, 4)
  )

  expect_warning(fit <- ba(dat), "only two pairs")

  expect_equal(fit$n["A", "B"], 2L)
  expect_equal(fit$n["A", "C"], 0L)
  expect_true(is.na(fit$bias["A", "C"]))
  expect_true(is.na(fit$sd_loa["A", "C"]))
})

test_that("mode=2 flips the sign as expected", {
  set.seed(3)
  x <- rnorm(40, 100, 10)
  y <- x + rnorm(40, 0, 8)

  m1 <- ba(x, y, mode = 1)  # diffs = x - y
  m2 <- ba(x, y, mode = 2)  # diffs = y - x

  # means are the same, diffs flip sign
  expect_equal(as.numeric(m1$means), as.numeric(m2$means))
  expect_equal(as.numeric(m1$diffs), -as.numeric(m2$diffs))

  # scalar summaries flip sign accordingly
  expect_equal(as.numeric(m1$mean.diffs), -as.numeric(m2$mean.diffs))
  expect_equal(as.numeric(m1$lower.limit), -as.numeric(m2$upper.limit), tolerance = 1e-12)
  expect_equal(as.numeric(m1$upper.limit), -as.numeric(m2$lower.limit), tolerance = 1e-12)

  # CI lines for mean difference flip sign; LoA CIs swap and flip
  expect_equal(as.numeric(m1$CI.lines["mean.diff.ci.lower"]),
               -as.numeric(m2$CI.lines["mean.diff.ci.upper"]), tolerance = 1e-12)
  expect_equal(as.numeric(m1$CI.lines["mean.diff.ci.upper"]),
               -as.numeric(m2$CI.lines["mean.diff.ci.lower"]), tolerance = 1e-12)
})

test_that("pairwise NA removal works and 'based.on' reflects that", {
  x <- c(1, 2, NA, 4, 5, 6)
  y <- c(1, NA, 3, 4, NA, 7)
  # valid pairs: (1,1), (4,4), (6,7) => n = 3
  ba <- ba(x, y)
  expect_equal(as.integer(ba$based.on), 3L)
  expect_equal(length(ba$means), 3L)
  expect_equal(nrow(ba$groups), 3L)
})

test_that("constant difference yields zero SD and zero-width LoA/CI", {
  set.seed(4)
  g1 <- rnorm(30, 50, 5)
  g2 <- g1 + 2                       # constant +2
  ba <- ba(g1, g2)         # diffs = g1 - g2 = -2

  expect_equal(as.numeric(ba$mean.diffs), -2, tolerance = 1e-12)
  expect_equal(as.numeric(ba$critical.diff), 0, tolerance = 1e-12)
  expect_equal(as.numeric(ba$lower.limit), -2, tolerance = 1e-12)
  expect_equal(as.numeric(ba$upper.limit), -2, tolerance = 1e-12)

  # all CI lines collapse to the corresponding estimates
  expect_equal(as.numeric(ba$CI.lines["mean.diff.ci.lower"]), -2, tolerance = 1e-12)
  expect_equal(as.numeric(ba$CI.lines["mean.diff.ci.upper"]), -2, tolerance = 1e-12)
  expect_equal(as.numeric(ba$CI.lines["lower.limit.ci.lower"]), -2, tolerance = 1e-12)
  expect_equal(as.numeric(ba$CI.lines["lower.limit.ci.upper"]), -2, tolerance = 1e-12)
  expect_equal(as.numeric(ba$CI.lines["upper.limit.ci.lower"]), -2, tolerance = 1e-12)
  expect_equal(as.numeric(ba$CI.lines["upper.limit.ci.upper"]), -2, tolerance = 1e-12)
})

test_that("ba honors n_threads without changing estimates", {
  set.seed(44)
  x <- rnorm(80, 100, 10)
  y <- x + rnorm(80, 0, 8)

  fit1 <- ba(x, y, n_threads = 1L)
  fit2 <- ba(x, y, n_threads = 2L)

  expect_equal(unclass(fit1), unclass(fit2), tolerance = 1e-12)
  expect_equal(fit1$groups, fit2$groups, tolerance = 1e-12)
  expect_equal(fit1$lines, fit2$lines, tolerance = 1e-12)
  expect_equal(fit1$CI.lines, fit2$CI.lines, tolerance = 1e-12)
})

test_that("errors on invalid inputs", {
  expect_error(ba(1:3, 1:2), "same length")
  expect_error(ba(letters[1:3], 1:3), "numeric", ignore.case = TRUE)
  expect_error(ba(1:3, 1:3, loa_multiplier = 0), "positive")
  expect_error(ba(1:3, 1:3, mode = 0), "1 or 2")
  expect_error(ba(data.frame(a = letters[1:3], b = letters[4:6])), "numeric columns")
  expect_error(ba(1:3, 1:3, conf_level = 1.5), "in \\(0, 1\\)")
})

test_that("requires at least two complete pairs", {
  x <- c(1, NA)
  y <- c(1, 2)
  expect_error(
    ba(x, y),
    "at least two complete pairs",
    fixed = FALSE
  )
})

test_that("plot.ba returns a ggplot without line-size deprecation warnings", {
  skip_if_not_installed("ggplot2")

  set.seed(5)
  x <- rnorm(40, 100, 10)
  y <- x + rnorm(40, 0, 8)
  fit <- ba(x, y)

  expect_no_warning(
    expect_s3_class(plot(fit), "ggplot")
  )
})

test_that("plot.ba_matrix returns a ggplot without line-size deprecation warnings", {
  skip_if_not_installed("ggplot2")

  set.seed(14)
  dat <- data.frame(
    A = rnorm(40, 100, 8),
    B = rnorm(40, 101, 9),
    C = rnorm(40,  99, 7)
  )
  fit <- ba(dat)

  expect_no_warning(
    expect_s3_class(plot(fit), "ggplot")
  )
})

test_that("limits from two pairs give a warning and a diagnostic", {
  expect_warning(two <- ba(c(1, 3), c(2, 2)), "only two pairs")
  expect_equal(two$n_obs, 2L)
  expect_no_warning(ba(c(1, 3, 5), c(2, 2, 4)))
  wide <- data.frame(a = c(1, 3, NA, NA), b = c(2, 2, 5, 1), c = c(4, 3, 1, 2))
  expect_warning(ba(wide), "only two pairs")
  expect_no_warning(ba(data.frame(a = c(1, NA, NA, NA), b = c(2, 2, 5, 1), c = c(NA, 3, 1, 2))))

  d <- data.frame(x = c(1, 3, 1, 3, 5), y = c(2, 2, 2, 2, 4), g = c("a", "a", "b", "b", "b"))
  fits <- suppressWarnings(fit_methods(d, "ba", vars = c("x", "y"), group_by = "g"))
  shown <- as.data.frame(summary(fits, type = "diagnostics"))
  expect_equal(shown$diagnostic, c("insufficient replication", ""))
  expect_match(attr(fits, "tasks")[[1L]]$warnings, "only two pairs")
})
