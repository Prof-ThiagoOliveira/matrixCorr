# Regression-based Bland-Altman limits: ba(model = "linear").

ba_linear_reference <- function(d, x) {
  # Independent maximum likelihood fit with stats::optim on the same model.
  nll <- function(b) -sum(stats::dnorm(d, b[1] + b[2] * x, exp(b[3] + b[4] * x), log = TRUE))
  start <- c(stats::coef(stats::lm(d ~ x)), log(stats::sd(d)), 0)
  stats::optim(start, nll, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-14, maxit = 1000))
}

simulate_ba_linear <- function(n, a = 1, b = 0.5, c = log(2), g = 0.3, seed = 1) {
  set.seed(seed)
  truth <- stats::runif(n, 10, 30)
  x <- (truth - mean(truth)) / stats::sd(truth)
  d <- a + b * x + exp(c + g * x) * stats::rnorm(n)
  list(y1 = truth + d / 2, y2 = truth - d / 2)
}

test_that("linear model matches an independent likelihood fit", {
  s <- simulate_ba_linear(120)
  fit <- ba(s$y1, s$y2, model = "linear")
  m <- (s$y1 + s$y2) / 2
  x <- (m - mean(m)) / stats::sd(m)
  ref <- ba_linear_reference(s$y1 - s$y2, x)
  expect_equal(fit$coefficients$estimate, unname(ref$par), tolerance = 1e-5)
  expect_equal(fit$loglik, -ref$value, tolerance = 1e-8)
  expect_equal(unname(fit$vcov), unname(solve(ref$hessian)), tolerance = 1e-3)
})

test_that("conditional limits and delta intervals follow from the coefficients", {
  s <- simulate_ba_linear(80, seed = 2)
  fit <- ba(s$y1, s$y2, model = "linear", at = c(12, 20, 28), conf_level = 0.9)
  th <- stats::setNames(fit$coefficients$estimate, c("a", "b", "c", "g"))
  u <- (c(12, 20, 28) - fit$center) / fit$spread
  bias <- th[["a"]] + th[["b"]] * u
  sd <- exp(th[["c"]] + th[["g"]] * u)
  expect_equal(fit$conditional$bias, bias)
  expect_equal(fit$conditional$loa_low, bias - 1.96 * sd)
  expect_equal(fit$conditional$loa_up, bias + 1.96 * sd)
  grad <- cbind(1, u, 1.96 * sd, 1.96 * sd * u)
  se_up <- sqrt(80 / 76) * sqrt(rowSums((grad %*% fit$vcov) * grad))
  expect_equal(fit$conditional$up_upr, bias + 1.96 * sd + stats::qt(0.95, 76) * se_up)
  expect_equal(fit$coefficients_original[["slope"]], th[["b"]] / fit$spread)
})

test_that("likelihood-ratio test uses the constant-model maximum likelihood", {
  s <- simulate_ba_linear(60, seed = 3)
  fit <- ba(s$y1, s$y2, model = "linear")
  d <- s$y1 - s$y2
  ll0 <- sum(stats::dnorm(d, mean(d), sqrt(mean((d - mean(d))^2)), log = TRUE))
  expect_equal(fit$lrt[["statistic"]], 2 * (fit$loglik - ll0))
  expect_equal(fit$lrt[["df"]], 2)
})

test_that("with no trend the linear model recovers the constant model", {
  set.seed(4)
  truth <- stats::runif(400, 10, 30)
  d <- 2 + stats::rnorm(400, sd = 1.5)
  fit <- ba(truth + d / 2, truth - d / 2, model = "linear")
  const <- ba(truth + d / 2, truth - d / 2)
  expect_equal(fit$mean.diffs, const$mean.diffs, tolerance = 0.05)
  expect_equal(fit$critical.diff / 1.96, const$critical.diff / 1.96, tolerance = 0.05)
  expect_gt(fit$lrt[["p_value"]], 0.001)
})

test_that("mode reverses the sign of the difference", {
  s <- simulate_ba_linear(50, seed = 5)
  f1 <- ba(s$y1, s$y2, model = "linear")
  f2 <- ba(s$y1, s$y2, model = "linear", mode = 2L)
  expect_equal(f2$conditional$bias, -f1$conditional$bias, tolerance = 1e-8)
  expect_equal(f2$conditional$sd_loa, f1$conditional$sd_loa, tolerance = 1e-8)
})

test_that("S3 methods and accessors return one row per evaluation point", {
  s <- simulate_ba_linear(70, seed = 6)
  fit <- ba(s$y1, s$y2, model = "linear", at = c(15, 25))
  expect_s3_class(fit, "ba")
  expect_output(print(fit), "regression-based")
  sm <- summary(fit)
  expect_s3_class(sm, "summary.ba")
  expect_equal(nrow(sm), 2L)
  expect_output(print(sm), "Likelihood-ratio test")
  td <- tidy(fit)
  expect_equal(td$at, c(15, 25))
  expect_equal(td$bias, fit$conditional$bias)
  expect_true(all(c("at", "bias", "loa_low", "loa_up") %in% names(estimate(fit))))
  expect_equal(nrow(confint(fit)), 2L)
  expect_equal(ci(fit)$bias[, "lwr"], fit$conditional$bias_lwr)
  expect_equal(unname(fit$lines[["mean.diffs"]]), fit$coefficients$estimate[1])
  expect_length(fit$CI.lines, 6L)
  expect_true("conditional" %in% names(fit))
  expect_equal(fit[["at"]], c(15, 25))
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
})

test_that("linear model works inside a protocol", {
  s <- simulate_ba_linear(80, seed = 7)
  dat <- data.frame(g = rep(c("p", "q"), each = 40), y1 = s$y1, y2 = s$y2)
  prot <- list(v = method_set(dataset = "d", group_by = "g", methods = list(
    lin = method_spec("ba", vars = c("y1", "y2"), model = "linear", at = 20)
  )))
  td <- as.data.frame(tidy(fit_methods(prot, data = list(d = dat))))
  expect_equal(nrow(td), 6L)
  expect_true(all(td$at == 20))
  one <- ba(dat$y1[dat$g == "p"], dat$y2[dat$g == "p"], model = "linear", at = 20)
  expect_equal(td$estimate[td$g == "p" & td$statistic == "bias"], one$conditional$bias)
})

test_that("invalid linear-model inputs are rejected", {
  s <- simulate_ba_linear(30, seed = 8)
  expect_error(ba(cbind(s$y1, s$y2), model = "linear"), "two paired vectors")
  expect_warning(ba(s$y1[1:20], s$y2[1:20], model = "linear"), "approximate")
  expect_error(ba(s$y1, s$y2, at = 20), "only with")
  expect_error(ba(s$y1[1:9], s$y2[1:9], model = "linear"), "at least ten")
  expect_error(ba(rep(1, 10), rep(1, 10) + 1:10 * 0, model = "linear"))
  expect_error(ba(s$y1, s$y2, model = "linear", at = NA_real_), "finite")
})

test_that("the fit converges when the data follow the constant model", {
  # Fisher scoring alone stopped short in about 3.5% of such samples with n = 20.
  fails <- 0L
  for (seed in 1:300) {
    set.seed(seed)
    m <- stats::rnorm(20, 50, 10)
    d <- stats::rnorm(20, -2, 3)
    fit <- tryCatch(suppressWarnings(ba(m + d / 2, m - d / 2, model = "linear")),
                    error = function(e) NULL)
    if (is.null(fit)) {
      fails <- fails + 1L
      next
    }
    x <- (m - mean(m)) / stats::sd(m)
    ref <- ba_linear_reference(d, x)
    expect_gte(fit$loglik, -ref$value - 1e-6)
  }
  expect_equal(fails, 0L)
})

test_that("a sample without a finite maximum gives an informative error", {
  set.seed(301)
  m <- stats::rnorm(10, 50, 10)
  d <- stats::rnorm(10, -2, 3)
  expect_error(suppressWarnings(ba(m + d / 2, m - d / 2, model = "linear")),
               "no finite maximum")
})
