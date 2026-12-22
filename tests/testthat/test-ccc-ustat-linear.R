# Direct sums over ordered pairs, written from the definition.
ustat_direct <- function(x, y, weights, delta = 1) {
  n <- nrow(x)
  kernel <- function(d) if (delta == 0) as.numeric(d != 0) else abs(d)^delta
  distance <- function(a, b) sum(weights * kernel(a - b)^2)
  within <- vapply(seq_len(n), function(i) distance(x[i, ], y[i, ]), numeric(1))
  p1 <- p2 <- numeric(n)
  for (i in seq_len(n)) {
    others <- setdiff(seq_len(n), i)
    p1[i] <- mean((within[i] + within[others]) / 2)
    p2[i] <- mean(vapply(others, function(j) {
      (distance(x[i, ], y[j, ]) + distance(x[j, ], y[i, ])) / 2
    }, numeric(1)))
  }
  value <- function(u, v, n) (n - 1) * (v - u) / (u + (n - 1) * v)
  u <- mean(p1)
  v <- mean(p2)
  gradient <- n * (n - 1) * c(-v, u) / (u + (n - 1) * v)^2
  covariance <- 4 * crossprod(cbind(p1 - u, p2 - v)) / n^2
  list(
    estimate = value(u, v, n),
    se = sqrt(drop(gradient %*% covariance %*% gradient)),
    without = if (n > 2) {
      value((n * u - 2 * p1) / (n - 2), (n * v - 2 * p2) / (n - 2), n - 1)
    } else {
      rep(NA_real_, n)
    }
  )
}

ustat_kernel <- function(x, y, D, delta = 1) {
  n <- nrow(x)
  visits <- ncol(x)
  matrixCorr:::cccUst_rcpp(
    c(x, y), rep(0:1, each = n * visits),
    rep(rep(seq_len(visits) - 1L, each = n), 2),
    rep(seq_len(n) - 1L, 2 * visits),
    0L, 1L, visits, n, D, delta, 0.95
  )
}

expect_ustat <- function(x, y, weights, tolerance = 1e-9, delta = 1) {
  direct <- ustat_direct(x, y, weights, delta)
  fit <- ustat_kernel(x, y, diag(weights, nrow = length(weights)), delta)
  expect_equal(fit$CCC, direct$estimate, tolerance = tolerance)
  expect_equal(fit$SE_CCC, direct$se, tolerance = tolerance)
  expect_equal(as.numeric(fit$without), direct$without, tolerance = tolerance)
}

test_that("trajectory CCC from visit means equals direct sums over pairs", {
  set.seed(20)
  for (n in c(2L, 3L, 8L, 40L)) {
    for (visits in c(1L, 2L, 5L)) {
      subject <- rnorm(n)
      x <- subject + matrix(rnorm(n * visits), n)
      y <- subject + 0.3 + matrix(rnorm(n * visits), n)
      expect_ustat(x, y, rep(1, visits))
      expect_ustat(x, y, seq_len(visits) / 2)
      expect_ustat(x, y, replace(rep(1, visits), visits, if (visits > 1L) 0 else 1))
    }
  }
})

test_that("trajectory CCC is stable for offsets, extreme scales, and outliers", {
  set.seed(21)
  subject <- rnorm(30)
  x <- subject + matrix(rnorm(90), 30)
  y <- subject + matrix(rnorm(90), 30)
  weights <- rep(1, 3)
  reference <- ustat_kernel(x, y, diag(3))
  # The standard error squares the U-statistics, so only the estimate is
  # checked at these scales.
  for (scale in c(1e-100, 1e100)) {
    scaled <- ustat_kernel(x * scale, y * scale, diag(3))
    expect_equal(scaled$CCC, reference$CCC, tolerance = 1e-10)
    expect_equal(as.numeric(scaled$without), as.numeric(reference$without), tolerance = 1e-10)
  }
  # The direct sums use the same rounded inputs.
  expect_ustat(x + 1e8, y + 1e8, weights)
  # Removing the outlying subject cancels most of each sum, in the direct
  # calculation as well, so its jackknife value and the standard error agree
  # only to the precision that remains.
  expect_ustat(replace(x, 1, 1e6), y, weights, tolerance = 1e-3)
  # One subject's own distance dominates all others.
  expect_ustat(cbind(c(0, 1, 1)), cbind(c(1, 1e-7, 0)), 1)
  # Here the variance of the estimate is 0, so its rounded value has either
  # sign and the standard error is 0 or NaN depending on the platform. Only
  # the estimate and the jackknife values are compared.
  x <- cbind(c(0, 1e-6, -1e-6, 0))
  y <- cbind(c(1e3, 0, 1e-6, 0))
  direct <- suppressWarnings(ustat_direct(x, y, 1))
  fit <- ustat_kernel(x, y, diag(1))
  expect_equal(fit$CCC, direct$estimate, tolerance = 1e-9)
  expect_true(is.nan(fit$SE_CCC) || abs(fit$SE_CCC) < 1e-6)
  expect_equal(as.numeric(fit$without)[c(1, 4)], direct$without[c(1, 4)])
  expect_equal(as.numeric(fit$without)[2:3], direct$without[2:3], tolerance = 1e-6)
})

test_that("trajectory CCC for delta 0 and 2 equals direct sums over pairs", {
  set.seed(23)
  for (n in c(3L, 8L, 40L)) {
    for (visits in c(1L, 3L)) {
      subject <- rnorm(n)
      x <- subject + matrix(rnorm(n * visits), n)
      y <- subject + 0.3 + matrix(rnorm(n * visits), n)
      weights <- seq_len(visits) / 2
      expect_ustat(x, y, weights, delta = 2)
      expect_ustat(x + 1e4, y + 1e4, weights, delta = 2)
      # Ties make the indicator kernel count equal readings.
      expect_ustat(round(x), round(y), weights, delta = 0)
      expect_ustat(x, y, weights, delta = 0)
    }
  }
  # One subject's own distance dominates all others.
  expect_ustat(cbind(c(0, 1, 1)), cbind(c(1, 1e-7, 0)), 1, delta = 2)
  # Without subject 1 every distance is 0, so its jackknife value is 0 / 0 and
  # rounding decides between NaN and 0. The other values are defined.
  x <- cbind(c(0, 0, 0))
  y <- cbind(c(1, 0, 0))
  direct <- ustat_direct(x, y, 1, delta = 0)
  fit <- ustat_kernel(x, y, diag(1), delta = 0)
  expect_equal(fit$CCC, direct$estimate, tolerance = 1e-9)
  expect_equal(fit$SE_CCC, direct$se, tolerance = 1e-9)
  expect_equal(as.numeric(fit$without)[2:3], direct$without[2:3], tolerance = 1e-9)
})

test_that("diagonal, dense, and threaded trajectory CCC calculations agree", {
  set.seed(22)
  x <- matrix(rnorm(60), 20)
  y <- x + matrix(rnorm(60, sd = 0.4), 20)
  nearly <- diag(3)
  nearly[1, 2] <- nearly[2, 1] <- 1e-300
  # The dense weight matrix is evaluated pair by pair, so only the count of
  # pairwise rows differs.
  drop_count <- function(fit) fit[setdiff(names(fit), "pairwise_rows")]
  for (delta in c(0, 1, 2, 1.5)) {
    expect_equal(drop_count(ustat_kernel(x, y, nearly, delta)),
                 drop_count(ustat_kernel(x, y, diag(3), delta)), tolerance = 1e-12)
    expect_equal(drop_count(ustat_kernel(round(x), round(y), nearly, delta)),
                 drop_count(ustat_kernel(round(x), round(y), diag(3), delta)),
                 tolerance = 1e-12)
  }
  constant <- matrix(1, 5, 2)
  expect_true(is.nan(ustat_kernel(constant, constant, diag(2))$CCC))
})

test_that("infinite readings are rejected for every delta", {
  dat <- expand.grid(id = 1:6, method = c("A", "B"), time = 1:2)
  dat$y <- seq_len(nrow(dat)) / 3
  dat$y[c(1, 7)] <- Inf
  for (delta in c(0, 1, 2)) {
    expect_error(
      ccc_rm_ustat(dat, response = "y", subject = "id", method = "method", time = "time",
                   delta = delta),
      "infinite"
    )
  }
  dat$y[c(1, 7)] <- NA
  expect_no_error(
    ccc_rm_ustat(dat, response = "y", subject = "id", method = "method", time = "time")
  )
})
