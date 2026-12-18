# Reference percentile and BCa limits written from Davison and Hinkley (1997,
# Section 5.3), with quantiles interpolated on the normal scale at (B + 1) p.
ref_quantile <- function(sorted, level) {
  B <- length(sorted)
  vapply(level, function(p) {
    rank <- (B + 1) * p
    if (rank < 1 || rank > B) return(NA_real_)
    k <- trunc(rank)
    if (k == rank) return(sorted[k])
    lo <- stats::qnorm(k / (B + 1))
    hi <- stats::qnorm((k + 1) / (B + 1))
    sorted[k] + (stats::qnorm(p) - lo) / (hi - lo) * (sorted[k + 1] - sorted[k])
  }, numeric(1))
}

ref_bca <- function(estimate, replicates, jackknife, conf_level) {
  t <- sort(replicates[is.finite(replicates)])
  z0 <- stats::qnorm(sum(t < estimate) / length(t))
  d <- mean(jackknife) - jackknife
  a <- sum(d^3) / (6 * sum(d^2)^1.5)
  z <- stats::qnorm((1 + c(-conf_level, conf_level)) / 2)
  levels <- stats::pnorm(z0 + (z0 + z) / (1 - a * (z0 + z)))
  list(limits = ref_quantile(t, levels), z0 = z0, a = a)
}

ref_coefficient <- function(x, y, concordance) {
  if (!concordance) return(stats::cor(x, y))
  n <- length(x)
  2 * stats::cov(x, y) * (n - 1) / n /
    (stats::var(x) * (n - 1) / n + stats::var(y) * (n - 1) / n + (mean(x) - mean(y))^2)
}

parts <- function(x, y, concordance, n_boot = 999L, conf_level = 0.95, seed = 1L) {
  matrixCorr:::pair_bootstrap_parts_cpp(x, y, concordance, n_boot, conf_level, seed)
}

test_that("BCa limits equal the reference calculation on the same replicates", {
  set.seed(31)
  for (concordance in c(FALSE, TRUE)) {
    for (n in c(12L, 40L, 150L)) {
      x <- rnorm(n)
      y <- 0.6 * x + rnorm(n, sd = 0.8) + if (concordance) 0.2 else 0
      x <- exp(x)
      fit <- parts(x, y, concordance, n_boot = 999L, conf_level = 0.9, seed = n)
      expect_equal(fit$estimate, ref_coefficient(x, y, concordance), tolerance = 1e-12)
      jackknife <- vapply(seq_len(n), function(i) {
        ref_coefficient(x[-i], y[-i], concordance)
      }, numeric(1))
      expect_equal(fit$jackknife, jackknife, tolerance = 1e-12)
      expect_length(fit$replicates, 999L)
      ref <- ref_bca(fit$estimate, fit$replicates, fit$jackknife, 0.9)
      expect_equal(fit$bias_correction, ref$z0, tolerance = 1e-12)
      expect_equal(fit$acceleration, ref$a, tolerance = 1e-12)
      expect_equal(c(fit$lwr, fit$upr), ref$limits, tolerance = 1e-12)
    }
  }
})

test_that("matrix results use the pair engine and match its limits", {
  set.seed(32)
  x <- matrix(rnorm(60 * 3), 60) + rnorm(60)
  for (method in c("bca", "percentile")) {
    fit <- pearson_corr(x, ci = TRUE, ci_method = method, n_boot = 499, seed = 7)
    limits <- ci(fit)
    expect_identical(attr(fit, "ci")$ci.method, paste0(method, "_bootstrap"))
    expect_identical(attr(fit, "ci")$bootstrap$seed, 7L)
    expect_true(all(limits$lwr[upper.tri(limits$lwr)] < fit[upper.tri(fit)]))
    expect_true(all(limits$upr[upper.tri(limits$upr)] > fit[upper.tri(fit)]))
  }
  bca <- pearson_corr(x, ci = TRUE, ci_method = "bca", n_boot = 499, seed = 7)
  percentile <- pearson_corr(x, ci = TRUE, ci_method = "percentile", n_boot = 499, seed = 7)
  # With the same seed both methods use the same replicates.
  one <- matrixCorr:::pair_bootstrap_parts_cpp(x[, 1], x[, 3], FALSE, 499L, 0.95, 7L, 0L, 2L)
  expect_equal(ci(bca)$lwr[1, 3], one$lwr, tolerance = 1e-14)
  expect_equal(ci(percentile)$lwr[1, 3],
               ref_quantile(sort(one$replicates), 0.025), tolerance = 1e-12)
})

test_that("bootstrap limits do not depend on threads and follow the seed", {
  set.seed(33)
  x <- matrix(rnorm(70 * 5), 70) + rnorm(70)
  x[sample(length(x), 25)] <- NA
  for (method in c("bca", "percentile")) {
    one <- pearson_corr(x, na_method = "pairwise", ci = TRUE, ci_method = method, seed = 3,
                        n_threads = 1)
    two <- pearson_corr(x, na_method = "pairwise", ci = TRUE, ci_method = method, seed = 3,
                        n_threads = 2)
    expect_identical(one, two)
  }
  set.seed(5)
  first <- pearson_corr(x[, 1:3], na_method = "pairwise", ci = TRUE, ci_method = "bca")
  set.seed(5)
  second <- pearson_corr(x[, 1:3], na_method = "pairwise", ci = TRUE, ci_method = "bca")
  expect_identical(first, second)
})

test_that("each replicate is the coefficient of its resampled rows", {
  set.seed(34)
  for (concordance in c(FALSE, TRUE)) {
    for (n in c(9L, 40L)) {
      x <- exp(rnorm(n))
      y <- x + rnorm(n) + 0.5
      fit <- parts(x, y, concordance, n_boot = 30L, seed = n)
      rows <- matrix(fit$rows, n)
      direct <- apply(rows, 2L, function(i) ref_coefficient(x[i], y[i], concordance))
      expect_equal(fit$replicates, direct, tolerance = 1e-12)
      expect_true(all(rows >= 1L & rows <= n))
    }
  }
})

test_that("each undefined BCa interval has its own status and no limits", {
  interval <- function(estimate, replicates, jackknife = c(-1, 0, 2), conf_level = 0.9) {
    matrixCorr:::bca_interval_cpp(estimate, replicates, jackknife, conf_level)
  }
  spread <- seq(-1, 1, length.out = 99)
  expect_identical(interval(0.1, spread)$status, 0L)
  expect_identical(interval(NaN, spread)$status, 9L)
  expect_identical(interval(0.1, c(0.2, NA))$status, 1L)
  expect_identical(interval(0.1, rep(0.3, 50))$status, 2L)
  # No replicate below the estimate, and a replicate equal to it is not counted.
  expect_identical(interval(-1, spread)$status, 3L)
  expect_identical(interval(0.1, spread, c(0.1, NA, 0.2))$status, 4L)
  expect_identical(interval(0.1, spread, c(0.2, 0.2, 0.2))$status, 5L)
  # The acceleration is at most 1/6, so 1 - a (z0 + z) is negative only for a
  # level near one.
  skewed <- interval(0.1, spread, c(rep(0, 49), -10), conf_level = 1 - 1e-9)
  expect_gt(skewed$acceleration, 0.15)
  expect_identical(skewed$status, 6L)
  # Twenty replicates cannot resolve a level below 1 / 21.
  expect_identical(interval(0, seq(-1, 1, length.out = 20), conf_level = 0.99)$status, 7L)
  for (fit in list(interval(NaN, spread), interval(0.1, rep(0.3, 50)), skewed)) {
    expect_true(is.na(fit$lwr) && is.na(fit$upr))
  }
  # Replicates that are not finite are dropped and counted.
  kept <- interval(0.1, c(spread, NA, Inf, NaN))
  expect_identical(kept$n_valid, 99L)
  expect_equal(c(kept$lwr, kept$upr), c(interval(0.1, spread)$lwr, interval(0.1, spread)$upr))
  percentile <- matrixCorr:::bca_interval_cpp(0.1, spread, numeric(), 0.9, accelerated = FALSE)
  expect_equal(c(percentile$lwr, percentile$upr), ref_quantile(spread, c(0.05, 0.95)))
})

test_that("undefined limits in a matrix are NA with the reason recorded", {
  x <- seq_len(20)
  expect_warning(
    fit <- pearson_corr(cbind(x, 2 * x + 1), ci = TRUE, ci_method = "bca", seed = 1),
    "all bootstrap replicates are equal"
  )
  expect_true(is.na(ci(fit)$lwr[1, 2]) && !is.nan(ci(fit)$lwr[1, 2]))
  expect_identical(attr(fit, "ci")$bootstrap$status[1, 2], "all bootstrap replicates are equal")

  set.seed(35)
  y <- matrix(rnorm(40), 20)
  expect_warning(
    small <- pearson_corr(y, ci = TRUE, ci_method = "bca", n_boot = 20, conf_level = 0.99,
                          seed = 1),
    "too few bootstrap replicates"
  )
  expect_true(is.na(ci(small)$upr[1, 2]) || is.na(ci(small)$lwr[1, 2]))
})

test_that("bootstrap settings are validated and never ignored", {
  x <- datasets::trees
  expect_warning(pearson_corr(x, ci = TRUE, n_boot = 100), "no effect")
  expect_warning(pearson_corr(x, ci = TRUE, ci_method = "jackknife", seed = 1), "seed")
  expect_warning(pearson_corr(x, ci = TRUE, n_boot = 100, seed = 2), "have no effect")
  # Without intervals the seed is not drawn, so R's generator is untouched.
  set.seed(1)
  before <- .Random.seed
  pearson_corr(x, ci_method = "bca")
  expect_identical(.Random.seed, before)
  expect_error(pearson_corr(x, ci = TRUE, ci_method = "bca", n_boot = 1), "at least 2")
})

test_that("bootstrap intervals report no normal theory p-value", {
  fit <- pearson_corr(datasets::trees, ci = TRUE, ci_method = "bca", n_boot = 299, seed = 1)
  out <- summary(fit)
  expect_identical(attr(out, "ci_method"), "bca_bootstrap")
  expect_false("p_value" %in% names(out) && any(is.finite(out$p_value)))
})

test_that("fit_methods passes the bootstrap settings to each estimator", {
  set.seed(36)
  d <- as.data.frame(matrix(rnorm(60 * 3), 60) + rnorm(60))
  fit <- fit_methods(d, list(
    b = method_spec("pearson_corr", ci = TRUE, ci_method = "bca", n_boot = 299, seed = 4),
    p = method_spec("pearson_corr", ci = TRUE, ci_method = "percentile", n_boot = 299, seed = 4)
  ), vars = names(d))
  out <- as.data.frame(tidy(fit))
  expect_setequal(unique(out$ci_method), c("bca_bootstrap", "percentile_bootstrap"))
  direct <- pearson_corr(d, ci = TRUE, ci_method = "bca", n_boot = 299, seed = 4)
  expect_equal(out$lwr[out$name == "b" & out$item1 == "V1" & out$item2 == "V2"],
               ci(direct)$lwr["V1", "V2"], tolerance = 1e-12)
})

test_that("bootstrap settings without intervals give one warning", {
  X <- as.matrix(datasets::trees)
  expect_warning(fit <- pearson_corr(X, n_boot = 99), "no effect unless")
  expect_equal(as.matrix(fit), as.matrix(pearson_corr(X)))
  expect_warning(pearson_corr(X, ci_method = "bca", seed = 1), "no effect unless")
  w <- testthat::capture_warnings(pearson_corr(X, y = X, n_boot = 99, seed = 1))
  expect_length(w, 1L)
  expect_no_warning(pearson_corr(X, ci = TRUE, ci_method = "percentile", n_boot = 199, seed = 1))
})
