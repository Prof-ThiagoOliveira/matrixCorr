# Percentile limits of agreement: ba(limits = "percentile").
skewed_pairs <- function(n, seed = 1) {
  set.seed(seed)
  y <- rnorm(n, 50, 8)
  list(x = y + rexp(n), y = y)
}
# Interval end at the fractional rank whose Beta law puts `target` below `p`.
end_at <- function(d, p, target) {
  n <- length(d)
  ranks <- seq(0.001, n + 0.999, length.out = 2e5)
  below <- stats::pbeta(p, ranks, n + 1 - ranks)
  use <- below > 0.001 & below < 0.999
  r <- stats::approx(below[use], ranks[use], xout = target)$y
  if (r < 1 || r > n) return(NA_real_)
  stats::approx(seq_len(n), sort(d), xout = r)$y
}

test_that("percentile limits are sample quantiles with order-statistic intervals", {
  s <- skewed_pairs(300)
  d <- s$x - s$y
  p <- stats::pnorm(-1.96)
  fit <- ba(s$x, s$y, limits = "percentile")
  expect_equal(c(fit$lower.limit, fit$upper.limit), unname(stats::quantile(d, c(p, 1 - p), type = 6)), tolerance = 1e-12)
  expect_equal(unname(fit$CI.lines[c("lower.limit.ci.lower", "lower.limit.ci.upper")]),
               c(end_at(d, p, 0.975), end_at(d, p, 0.025)), tolerance = 1e-5)
  expect_equal(unname(fit$CI.lines[c("upper.limit.ci.lower", "upper.limit.ci.upper")]),
               c(end_at(d, 1 - p, 0.975), end_at(d, 1 - p, 0.025)), tolerance = 1e-5)
  usual <- ba(s$x, s$y)
  expect_identical(fit$mean.diffs, usual$mean.diffs)
  expect_identical(fit$CI.lines[3:4], usual$CI.lines[3:4])
  expect_identical(summary(fit)$sd_loa, summary(usual)$sd_loa)
})

test_that("the ranks bracket the exact binomial interval for a quantile", {
  # With ranks as data, an end equals its rank.
  for (n in c(150, 400, 1000)) for (level in c(0.9, 0.95)) {
    p <- stats::pnorm(-1.96)
    r <- .mc_ba_percentile_limits(as.numeric(seq_len(n)), 1.96, level)
    below <- function(k) stats::pbinom(k - 1, n, p, lower.tail = FALSE)
    tail <- (1 - level) / 2
    expect_gte(below(floor(r$lower[1])), 1 - tail - 1e-9)
    expect_lte(below(ceiling(r$lower[1])), 1 - tail + 1e-9)
    expect_gte(below(floor(r$lower[2])), tail - 1e-9)
    expect_lte(below(ceiling(r$lower[2])), tail + 1e-9)
    expect_equal(r$upper, n + 1 - rev(r$lower), tolerance = 1e-9)
  }
})

test_that("percentile limits follow the direction and the units", {
  s <- skewed_pairs(200, 2)
  a <- ba(s$x, s$y, limits = "percentile")
  b <- ba(s$x, s$y, mode = 2, limits = "percentile")
  expect_equal(unname(b$CI.lines), -rev(unname(a$CI.lines)), tolerance = 1e-10)
  expect_equal(c(b$lower.limit, b$upper.limit), -c(a$upper.limit, a$lower.limit), tolerance = 1e-10)
  scaled <- ba(10 * s$x, 10 * s$y, limits = "percentile")
  expect_equal(scaled$CI.lines, 10 * a$CI.lines, tolerance = 1e-10)
  wide <- ba(data.frame(x = s$x, y = s$y), limits = "percentile")
  expect_equal(wide$loa_lower[1, 2], a$lower.limit)
  expect_equal(wide$loa_upper_ci_high[1, 2], a$CI.lines[["upper.limit.ci.upper"]])
  expect_equal(wide$loa_lower[2, 1], b$lower.limit, tolerance = 1e-10)
})

test_that("an interval end outside the data is missing and is reported", {
  s <- skewed_pairs(146, 3)
  expect_silent(full <- ba(s$x, s$y, limits = "percentile"))
  expect_true(all(is.finite(full$CI.lines)))
  expect_message(short <- ba(s$x[-1], s$y[-1], limits = "percentile"), "at least 146 pairs")
  expect_identical(is.na(unname(short$CI.lines)), c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_warning(few <- ba(s$x[1:20], s$y[1:20], limits = "percentile"), "at least 40 pairs")
  expect_equal(c(few$lower.limit, few$upper.limit), range((s$x - s$y)[1:20]))
  expect_equal(unname(.mc_ba_percentile_sizes(1.96, 0.95)), c(40, 146))
  # Two pairs still give a result.
  expect_warning(ba(c(1, 2), c(0, 3), limits = "percentile"), "at least 40 pairs")
})

test_that("printing, plots and extractors accept percentile limits", {
  s <- skewed_pairs(100, 4)
  fit <- suppressMessages(ba(s$x, s$y, limits = "percentile"))
  wide <- suppressMessages(ba(data.frame(x = s$x, y = s$y, z = s$y + 1), limits = "percentile"))
  expect_output(print(fit), "2.5% and 97.5% percentiles")
  expect_output(print(summary(fit)), "percentile")
  expect_output(print(wide), "percentile limits")
  expect_output(print(summary(wide)), "percentile")
  expect_identical(ci(fit)$ci.method, "fractional_order_statistics")
  expect_identical(ci(wide)$ci.method, "fractional_order_statistics")
  expect_identical(as.data.frame(tidy(fit))$limits, "percentile")
  expect_equal(as.data.frame(tidy(fit))$loa_low, fit$lower.limit)
  expect_s3_class(as.data.frame(confint(fit)), "data.frame")
  for (shade in c(TRUE, FALSE)) {
    expect_no_warning(ggplot2::ggplot_build(plot(fit, shade_ci = shade)))
    expect_no_warning(ggplot2::ggplot_build(plot(wide, shade_ci = shade)))
  }
})

test_that("the usual limits stay the default", {
  s <- skewed_pairs(60, 5)
  expect_identical(ba(s$x, s$y), ba(s$x, s$y, limits = "sd"))
  expect_null(ba(s$x, s$y)$limits)
  expect_false("limits" %in% names(summary(ba(s$x, s$y))))
  expect_error(ba(s$x, s$y, model = "linear", limits = "percentile"), "constant")
  expect_error(ba(s$x, s$y, limits = "median"), "limits")
})

test_that("fit_methods() passes percentile limits through", {
  s <- skewed_pairs(160, 6)
  fits <- fit_methods(data.frame(x = s$x, y = s$y),
                      methods = list(limits = method_spec("ba", vars = c("x", "y"), limits = "percentile")))
  direct <- ba(s$x, s$y, limits = "percentile")
  rows <- as.data.frame(tidy(fits))
  expect_equal(rows$estimate[match(c("loa_lower", "loa_upper"), rows$statistic)], c(direct$lower.limit, direct$upper.limit))
  expect_equal(rows$lwr[rows$statistic == "loa_lower"], direct$CI.lines[["lower.limit.ci.lower"]])
  expect_no_warning(ggplot2::ggplot_build(plot(fits)))
})
