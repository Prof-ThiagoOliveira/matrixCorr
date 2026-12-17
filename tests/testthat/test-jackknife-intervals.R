leave_one_out_limits <- function(x, coefficient, conf_level) {
  n <- nrow(x)
  z <- vapply(seq_len(n), function(i) atanh(coefficient(x[-i, , drop = FALSE])), numeric(1))
  se <- sqrt((n - 1) / n * sum((z - mean(z))^2))
  tanh(atanh(coefficient(x)) + c(-1, 1) * stats::qt((1 + conf_level) / 2, n - 1) * se)
}

jackknife_cases <- list(
  pearson = list(fit = pearson_corr, coefficient = function(x) stats::cor(x)[1, 2]),
  ccc = list(fit = ccc, coefficient = function(x) {
    v <- stats::cov(x) * (nrow(x) - 1) / nrow(x)
    2 * v[1, 2] / (v[1, 1] + v[2, 2] + (mean(x[, 1]) - mean(x[, 2]))^2)
  }),
  pcorr = list(fit = pcorr, coefficient = function(x) {
    precision <- solve(stats::cov(x))
    -precision[1, 2] / sqrt(precision[1, 1] * precision[2, 2])
  })
)

jackknife_data <- function() {
  set.seed(71)
  x <- matrix(rt(25 * 3, df = 3), 25) + rnorm(25)
  x[, 2] <- 1.5 * x[, 2] + 0.5
  x[7, ] <- 40 * x[7, ]
  colnames(x) <- c("a", "b", "c")
  x
}

test_that("jackknife limits equal those from refitting without each observation", {
  x <- jackknife_data()
  for (case in jackknife_cases) {
    fit <- case$fit(x, ci = TRUE, ci_method = "jackknife", conf_level = 0.9)
    expected <- leave_one_out_limits(x, case$coefficient, 0.9)
    row <- tidy(fit)[1L, ]
    expect_equal(c(row$lwr, row$upr), expected, tolerance = 1e-10)
    expect_equal(estimate(fit), estimate(case$fit(x, ci = TRUE)), tolerance = 0)
  }
})

test_that("jackknife limits do not depend on the measurement unit", {
  x <- jackknife_data()
  for (case in jackknife_cases) {
    limits <- function(data) {
      out <- tidy(case$fit(data, ci = TRUE, ci_method = "jackknife"))
      cbind(out$lwr, out$upr)
    }
    expect_equal(limits(x * 1e100), limits(x), tolerance = 1e-8)
    expect_equal(limits(x * 1e-100), limits(x), tolerance = 1e-8)
    expect_equal(limits(x + 1e6), limits(x), tolerance = 1e-6)
  }
})

test_that("jackknife limits use the complete rows of each pair", {
  x <- jackknife_data()
  x[3, "a"] <- NA
  for (case in jackknife_cases[c("pearson", "ccc")]) {
    fit <- case$fit(x, ci = TRUE, ci_method = "jackknife", na_method = "pairwise")
    row <- tidy(fit)[1L, ]
    expect_equal(c(row$lwr, row$upr),
                 leave_one_out_limits(x[-3, ], case$coefficient, 0.95), tolerance = 1e-10)
  }
})

test_that("jackknife limits are missing when one observation determines the fit", {
  x <- cbind(a = 1:9, b = 2 * (1:9), c = c(1, rep(0, 8)))
  limits <- ci(pearson_corr(x, ci = TRUE, ci_method = "jackknife"))
  expect_true(all(is.na(limits$lwr.ci)) && all(is.na(limits$upr.ci)))
  same <- cbind(a = 1:9, b = 1:9)
  expect_true(is.na(ci(ccc(same, ci = TRUE, ci_method = "jackknife"))$lwr["a", "b"]))
  # Only the first row separates the first column from the second.
  set.seed(72)
  base <- rnorm(12)
  nearly <- cbind(a = base, b = replace(base, 1L, 5), c = rnorm(12))
  limits <- ci(pcorr(nearly, ci = TRUE, ci_method = "jackknife"))$lwr.ci
  expect_true(all(is.na(limits[upper.tri(limits)])))
})

test_that("printed summaries name the jackknife and omit the normal-theory test", {
  x <- jackknife_data()
  for (case in jackknife_cases) {
    fit <- case$fit(x, ci = TRUE, ci_method = "jackknife")
    expect_output(print(summary(fit)), "jackknife_fisher_z")
  }
  expect_output(print(summary(pcorr(x, ci = TRUE, ci_method = "jackknife", return_details = TRUE))),
                "jackknife_fisher_z")
  expect_null(summary(pearson_corr(x, ci = TRUE, ci_method = "jackknife"))$p_value)
  expect_error(pearson_corr(x, ci = TRUE, ci_method = "bootstrap"), "ci_method")
})

test_that("workflows pass the interval method to the estimator", {
  x <- as.data.frame(jackknife_data())
  fits <- fit_methods(x, methods = list(
    pearson = method_spec("pearson", ci = TRUE, ci_method = "jackknife"),
    ccc = method_spec("ccc", ci = TRUE, ci_method = "jackknife"),
    pcorr = method_spec("pcorr", ci = TRUE, ci_method = "jackknife")
  ))
  for (name in names(jackknife_cases)) {
    direct <- tidy(jackknife_cases[[name]]$fit(x, ci = TRUE, ci_method = "jackknife"))
    expect_equal(tidy(fits[[name]])$lwr, direct$lwr)
  }
})
