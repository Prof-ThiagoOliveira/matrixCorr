test_that("classical partial-correlation tests reject unidentified samples", {
  x <- cbind(a = 1:9, b = c(1, 4, 2, 5, 7, 6, 3, 8, 9),
             c = c(2, 5, 1, 3, 8, 6, 4, 7, 9))
  x <- cbind(x, duplicate = x[, "c"])
  expect_error(pcorr(x, return_p_value = TRUE), "rank-deficient")
  expect_error(pcorr(x, return_p_value = TRUE, ci = TRUE,
                     return_cov_precision = TRUE, return_details = TRUE), "rank-deficient")
})

test_that("Kendall two-vector mode rejects matrix operands", {
  x <- matrix(1:12, 6)
  expect_error(kendall_tau(x, 1:12), "numeric vectors")
  expect_error(kendall_tau(1:12, x), "numeric vectors")
})

test_that("Pearson estimates and intervals survive extreme changes in units", {
  x <- cbind(a = c(-3, 1, 5, 2, 7), b = c(4, -2, 1, 2, 8))
  r <- unname(stats::cor(x)[1L, 2L])
  for (factor in c(1e-160, 1e-100, 1e100, 1e160)) {
    changed <- cbind(a = x[, 1L] * factor, b = x[, 2L] / factor)
    expect_equal(estimate(pearson_corr(changed))[1L, 2L], r, tolerance = 1e-12)
    expect_equal(pearson_corr(changed, output = "edge_list", diag = FALSE)$value, r,
                 tolerance = 1e-12)
    f <- pearson_corr(changed, ci = TRUE)
    expect_equal(estimate(f)[1L, 2L], r, tolerance = 1e-12)
    expect_equal(ci(f)$lwr.ci[1L, 2L], tanh(atanh(r) - qnorm(.975) / sqrt(2)),
                 tolerance = 1e-12)
  }
  level <- 1 - .Machine$double.eps / 2
  f <- pearson_corr(x, ci = TRUE, conf_level = level)
  expect_equal(ci(f)$upr.ci[1L, 2L], tanh(atanh(r) + qnorm((1 - level) / 2, lower.tail = FALSE) / sqrt(2)),
               tolerance = 1e-12)
})

test_that("Lin concordance and its interval survive common changes in units", {
  x <- cbind(a = c(-3, 1, 5, 2, 7), b = c(4, -2, 1, 2, 8))
  baseline <- ccc(x, ci = TRUE)
  for (factor in c(1e-160, 1e160)) {
    expect_equal(estimate(ccc(factor * x)), estimate(baseline), tolerance = 1e-12)
    f <- ccc(factor * x, ci = TRUE)
    expect_equal(ci(f), ci(baseline), tolerance = 1e-12)
  }
  outcome <- ccc(cbind(a = c(NA_real_, NA_real_), b = c(NA_real_, NA_real_)),
                 na_method = "pairwise")
  expect_true(is.na(estimate(outcome)[1L, 2L]))
})

test_that("Lin concordance handles degenerate moments and extreme confidence levels", {
  mat <- cbind(a = 1:7, b = c(3, 1, 2, 6, 5, 7, 4))
  constant <- cbind(a = mat[, 1L], b = 3)
  for (na in c("error", "pairwise")) {
    expect_equal(estimate(ccc(constant, na_method = na))[1L, 2L], 0)
    fit <- ccc(constant, na_method = na, ci = TRUE)
    expect_equal(estimate(fit)[1L, 2L], 0)
    expect_true(is.na(ci(fit)$lwr[1L, 2L]))
  }
  level <- 1 - .Machine$double.eps / 2
  plain <- ccc(mat, ci = TRUE)
  z_halfwidth <- diff(atanh(c(ci(plain)$lwr[1L, 2L], ci(plain)$upr[1L, 2L]))) / 2
  zcrit <- qnorm((1 - level) / 2, lower.tail = FALSE)
  ref <- tanh(atanh(estimate(plain)[1L, 2L]) + c(-1, 1) * z_halfwidth * zcrit / qnorm(.975))
  wide <- ci(ccc(mat, ci = TRUE, conf_level = level))
  expect_equal(c(wide$lwr[1L, 2L], wide$upr[1L, 2L]), ref, tolerance = 1e-12)
})

test_that("within-subject statistics survive extreme finite measurement units", {
  data <- data.frame(subject = rep(1:6, each = 3), x = rep(1:3, 6),
                     y = c(1, 2, 4, 1, 4, 3, 3, 4, 8, 1, 3, 4, 4, 7, 9, 1, 2, 4))
  lm_fit <- lm(y ~ x + factor(subject), data)
  slope <- unname(coef(lm_fit)["x"])
  p <- coef(summary(lm_fit))["x", "Pr(>|t|)"]
  for (estimator in c("ancova", "weighted")) {
    fit <- function(data, level = .95) {
      rmcorr(data, c("x", "y"), "subject", estimator = estimator,
             ci_method = if (estimator == "ancova") "fisher_z" else "none",
             conf_level = level)
    }
    ref <- fit(data)
    for (scale in c(1e-160, 1e100, 1e160)) {
      ans <- fit(transform(data, x = x * scale, y = y * scale))
      expect_equal(ans$estimate, ref$estimate, tolerance = 1e-12)
      expect_equal(ans$p_value, p, tolerance = 1e-12)
      expect_equal(ans$slope, slope, tolerance = 1e-12)
    }
    if (estimator == "ancova") {
      level <- 1 - .Machine$double.eps / 2
      wide <- fit(data, level)
      limit <- tanh(atanh(ref$estimate) + c(-1, 1) *
                      qnorm((1 - level) / 2, lower.tail = FALSE) / sqrt(ref$df - 1))
      expect_equal(c(wide$lwr, wide$upr), limit, tolerance = 1e-12)
    }
  }
})

test_that("normal quantiles stay finite at the highest supported confidence level", {
  level <- 1 - .Machine$double.eps / 2
  z <- qnorm((1 - level) / 2, lower.tail = FALSE)
  x <- cbind(a = seq_len(40), b = ((seq_len(40) * 17) %% 41))
  cor <- kendall_tau(x, ci = TRUE, conf_level = level)
  tau <- stats::cor(x, method = "kendall")[1L, 2L]
  expected <- tanh(atanh(tau) + c(-1, 1) * z * sqrt(.437 / (nrow(x) - 4)))
  expect_equal(c(ci(cor)$lwr.ci[1L, 2L], ci(cor)$upr.ci[1L, 2L]), expected,
               tolerance = 1e-12)

  counts <- matrix(c(75, 9, 8, 8, 6, 76, 8, 10, 9, 7, 78, 6, 7, 8, 9, 76), 4)
  a <- rep(row(counts), counts)
  b <- rep(col(counts), counts)
  for (fit in list(cohen_kappa, weighted_kappa)) {
    result <- fit(a, b, ci = TRUE, p_value = TRUE, conf_level = level)
    infer <- attr(result, "inference")
    expected <- pmax(-1, pmin(1, infer$estimate + c(-1, 1) * z * infer$se))
    expect_equal(c(ci(result)$lwr.ci, ci(result)$upr.ci), expected, tolerance = 1e-12)
  }
})

test_that("Chatterjee xi normal intervals retain the upper tail near one", {
  x <- seq_len(40)
  mat <- cbind(x = x, y = (17 * x) %% 41)
  level <- 1 - .Machine$double.eps / 2
  result <- xi_corr(mat, ci = TRUE, ci_method = "dette_kroll", seed = 315L,
                    bootstrap_reps = 99L, conf_level = level)
  bounds <- ci(result)
  expected <- estimate(result)[1L, 2L] + c(-1, 1) * bounds$se[1L, 2L] *
    qnorm((1 - level) / 2, lower.tail = FALSE)
  expect_true(all(is.finite(expected)))
  expect_equal(c(bounds$lwr.ci[1L, 2L], bounds$upr.ci[1L, 2L]), expected,
               tolerance = 1e-12)
})

test_that("an unrelated extreme column does not erase ordinary CCC pairs", {
  x <- cbind(a = c(-3, 1, 5, 2, 7), b = c(4, -2, 1, 2, 8))
  ref <- estimate(ccc(x))[1L, 2L]
  extended <- cbind(x, extreme = seq_len(nrow(x)) * 1e200)
  expect_equal(estimate(ccc(extended))[1L, 2L], ref, tolerance = 1e-12)
})

test_that("Lin's delta interval uses the finite limit at zero correlation", {
  a <- rep(c(-1, 1), 20)
  b <- rep(c(-1, -1, 1, 1), 10)
  for (y in list(b, 2 * b + 3)) {
    mat <- cbind(a = a, b = y)
    cb <- 2 * sqrt(mean((a - mean(a))^2) * mean((y - mean(y))^2)) /
      (mean((a - mean(a))^2) + mean((y - mean(y))^2) + (mean(a) - mean(y))^2)
    delta <- qnorm(.975) * cb / sqrt(length(a) - 2)
    expect_equal(estimate(ccc(mat, ci = TRUE))[1L, 2L], 0)
    interval <- ci(ccc(mat, ci = TRUE))
    expect_equal(c(interval$lwr[1L, 2L], interval$upr[1L, 2L]),
                 tanh(c(-delta, delta)), tolerance = 1e-12)
  }
})

test_that("agreement intervals evaluate the small tail without making it zero", {
  level <- 1 - .Machine$double.eps / 2
  a <- seq_len(24)
  b <- a + rep(c(-1, .15, 1, 2), 6)
  fit <- ba(a, b, conf_level = level)
  d <- a - b
  ref <- mean(d) + qt((1 - level) / 2, length(d) - 1, lower.tail = FALSE) *
    sd(d) / sqrt(length(d))
  expect_equal(unname(fit$CI.lines["mean.diff.ci.upper"]), ref, tolerance = 1e-12)
  expect_true(all(is.finite(fit$CI.lines)))

  g <- expand.grid(method = factor(c("A", "B")), time = 1:4, subject = 1:14)
  g$y <- g$subject + g$time + ifelse(g$method == "B",
    .5 + sin(g$subject + 2 * g$time) / 3, 0)
  usual <- ba_rm(g, "y", "subject", "method", "time")
  extreme <- ba_rm(g, "y", "subject", "method", "time", conf_level = level)
  bounds <- c("mean.diff.ci.lower", "mean.diff.ci.upper")
  ref <- usual$mean.diffs + (usual$CI.lines[bounds] - usual$mean.diffs) *
    qnorm((1 - level) / 2, lower.tail = FALSE) / qnorm(.975)
  expect_equal(extreme$CI.lines[bounds], ref, tolerance = 1e-12)

  ratings <- cbind(a = a, b = b, c = a + rep(c(1, -2, 1), 8))
  fit <- icc(ratings, model = "oneway", scope = "overall", ci = TRUE,
             conf_level = level)
  n <- nrow(ratings)
  k <- ncol(ratings)
  F <- (k * var(rowMeans(ratings))) /
    (sum((ratings - rowMeans(ratings))^2) / (n * (k - 1)))
  fl <- F / qf((1 - level) / 2, n - 1, n * (k - 1), lower.tail = FALSE)
  fu <- F * qf((1 - level) / 2, n * (k - 1), n - 1, lower.tail = FALSE)
  row <- fit$coefficients[fit$coefficients$coefficient == "ICC1", ]
  expect_equal(c(row$lwr, row$upr),
               (c(fl, fu) - 1) / (c(fl, fu) + k - 1), tolerance = 1e-12)
})

test_that("Fleiss kappa Wald inference preserves small tails", {
  set.seed(20)
  latent <- sample(1:3, 180, replace = TRUE)
  ratings <- sapply(seq_len(4L), function(rater) {
    ifelse(runif(180) < .7, latent, sample(1:3, 180, replace = TRUE))
  })
  level <- 1 - .Machine$double.eps / 2
  result <- multirater_kappa(ratings, ci = TRUE, p_value = TRUE, conf_level = level)
  expected_p <- 2 * pnorm(abs(result$statistic), lower.tail = FALSE)
  expected_ci <- result$kappa + c(-1, 1) * result$se *
    qnorm((1 - level) / 2, lower.tail = FALSE)
  expect_gt(result$p_value, 0)
  expect_equal(result$p_value / expected_p, 1, tolerance = 1e-12)
  expect_equal(c(result$lwr.ci, result$upr.ci), expected_ci, tolerance = 1e-12)
})


test_that("mixed-scale CCC preserves identifiable pairs in every output path", {
  x <- seq_len(12) - 6.5
  y <- x + rep(c(-1, 1), 6)
  for (scale in c(1e-160, 1e160)) {
    original <- cbind(a = x, b = x * scale, c = y * scale)
    expected <- 2 * mean(x * y) / (mean(x^2) + mean(y^2))
    for (na_method in c("error", "pairwise")) {
      fitted <- ccc(original, ci = TRUE, na_method = na_method)
      pair <- ccc(cbind(b = x, c = y), ci = TRUE, na_method = na_method)
      expect_equal(estimate(fitted)[2:3, 2:3], estimate(pair), tolerance = 1e-12)
      expect_equal(ci(fitted)$lwr[2:3, 2:3], ci(pair)$lwr, tolerance = 1e-12)
    }
    expect_equal(estimate(ccc(original))[2, 3], expected, tolerance = 1e-12)
    sparse <- ccc(original, output = "sparse", threshold = .5)
    expect_equal(sparse[2, 3], expected, tolerance = 1e-12)
  }
})
