# Reference values from complete refits without each subject.
icc_ratio <- function(x, form) {
  n <- nrow(x)
  k <- ncol(x)
  subject <- rowMeans(x) - mean(x)
  rater <- colMeans(x) - mean(x)
  error <- x - outer(rowMeans(x), rater, "+")
  msr <- k * sum(subject^2) / (n - 1)
  msc <- n * sum(rater^2) / (k - 1)
  mse <- sum(error^2) / ((n - 1) * (k - 1))
  msw <- (n * sum(rater^2) + sum(error^2)) / (n * (k - 1))
  shift <- (msc - mse) / n
  switch(form, msr / msw, (msr + shift) / (mse + shift), msr / mse)
}
icc_reference <- function(x, form, average = FALSE, level = 0.95) {
  n <- nrow(x)
  k <- ncol(x)
  z <- log(icc_ratio(x, form)) / 2
  deleted <- vapply(seq_len(n), function(i) log(icc_ratio(x[-i, , drop = FALSE], form)) / 2, 0)
  se <- sqrt((n - 1) / n * sum((deleted - mean(deleted))^2))
  ratio <- exp(2 * (z + c(-1, 1) * qt((1 + level) / 2, n - 1) * se))
  single <- (ratio - 1) / (ratio + k - 1)
  if (average) k * single / (1 + (k - 1) * single) else single
}
icc_data <- function(n, k, seed, scale = 1) {
  set.seed(seed)
  x <- rexp(n) + matrix(rt(n * k, 5), n) + rep(seq_len(k) / 2, each = n)
  colnames(x) <- paste0("r", seq_len(k))
  scale * x
}
forms <- list(
  list("oneway", "consistency", 1L), list("twoway_random", "agreement", 2L), list("twoway_mixed", "consistency", 3L)
)

test_that("pairwise ICC jackknife limits match refits without each subject", {
  x <- icc_data(25, 3, 1)
  for (form in forms) for (unit in c("single", "average")) for (level in c(0.9, 0.95)) {
    fit <- icc(x, model = form[[1]], type = form[[2]], unit = unit, ci = TRUE,
               conf_level = level, ci_method = "jackknife")
    limits <- ci(fit)
    for (pair in list(c(1, 2), c(1, 3), c(2, 3))) {
      expect_equal(c(limits$lwr[pair[1], pair[2]], limits$upr[pair[1], pair[2]]),
                   icc_reference(x[, pair], form[[3]], unit == "average", level), tolerance = 1e-10)
    }
    expect_equal(limits$lwr, t(limits$lwr))
    expect_identical(estimate(fit), estimate(icc(x, model = form[[1]], type = form[[2]], unit = unit)))
    expect_identical(attr(fit, "ci.method"), "jackknife_log_ratio")
  }
})

test_that("overall ICC jackknife limits match refits and keep the ANOVA table", {
  x <- icc_data(20, 4, 2)
  jack <- icc(x, scope = "overall", ci = TRUE, ci_method = "jackknife")
  classical <- icc(x, scope = "overall", ci = TRUE)
  for (i in 1:6) {
    expect_equal(unlist(jack$coefficients[i, c("lwr", "upr")], use.names = FALSE),
                 icc_reference(x, (i - 1L) %% 3L + 1L, i > 3L), tolerance = 1e-10)
  }
  same <- setdiff(names(classical$coefficients), c("lwr", "upr"))
  expect_identical(names(jack$coefficients), names(classical$coefficients))
  expect_identical(jack$coefficients[same], classical$coefficients[same])
  expect_identical(jack$anova, classical$anova)
  expect_output(print(summary(jack)), "jackknife_log_ratio")
  expect_no_match(capture.output(print(summary(classical))), "jackknife")
})

test_that("the ANOVA interval stays the default", {
  x <- icc_data(15, 3, 3)
  expect_identical(icc(x, ci = TRUE), icc(x, ci = TRUE, ci_method = "anova"))
  expect_identical(attr(icc(x, ci = TRUE), "ci.method"), "anova_f")
  expect_identical(icc(x, ci_method = "jackknife"), icc(x))
  expect_error(icc(x, ci = TRUE, ci_method = "bootstrap"), "ci_method")
})

test_that("ICC jackknife limits use the rows observed for each pair", {
  x <- icc_data(30, 3, 4)
  x[2:4, 1] <- NA
  x[9, 3] <- NA
  fit <- icc(x, ci = TRUE, ci_method = "jackknife", na_method = "pairwise", n_threads = 2L)
  for (pair in list(c(1, 2), c(1, 3), c(2, 3))) {
    kept <- x[stats::complete.cases(x[, pair]), pair]
    expect_equal(c(fit$lwr.ci[pair[1], pair[2]], fit$upr.ci[pair[1], pair[2]]),
                 icc_reference(kept, 1L), tolerance = 1e-10)
  }
  overall <- icc(x, scope = "overall", ci = TRUE, ci_method = "jackknife", na_method = "pairwise")
  expect_equal(unlist(overall$coefficients[2, c("lwr", "upr")], use.names = FALSE),
               icc_reference(x[stats::complete.cases(x), ], 2L), tolerance = 1e-10)
})

test_that("ICC jackknife limits do not depend on location or scale", {
  x <- icc_data(20, 2, 5)
  limits <- function(y) unlist(icc(y, scope = "overall", ci = TRUE, ci_method = "jackknife")$coefficients[c("lwr", "upr")])
  for (y in list(x + 1e8, x * 1e150, x * 1e-150)) expect_equal(limits(y), limits(x), tolerance = 1e-6)
  # One subject that dominates every sum of squares.
  y <- x
  y[7, ] <- c(1e9, 3e9)
  expect_equal(unlist(icc(y, scope = "overall", ci = TRUE, ci_method = "jackknife")$coefficients[3, c("lwr", "upr")],
                      use.names = FALSE), icc_reference(y, 3L), tolerance = 1e-6)
})

test_that("ICC jackknife limits are missing where they are undefined", {
  x <- icc_data(12, 2, 6)
  limits <- function(y) {
    fit <- icc(y, model = "twoway_mixed", ci = TRUE, ci_method = "jackknife")
    c(fit$lwr.ci[1, 2], fit$upr.ci[1, 2])
  }
  expect_true(all(is.finite(limits(x[1:4, ]))))
  expect_true(all(is.na(limits(x[1:3, ]))))
  expect_true(all(is.na(limits(cbind(a = x[, 1], b = x[, 1] + 1)))))
  # Perfect consistency after one subject is removed.
  almost <- cbind(a = x[, 1], b = x[, 1] + c(3, rep(1, 11)))
  expect_true(all(is.na(limits(almost))))
  expect_true(all(is.na(limits(cbind(a = x[, 1], b = 1)))))
})
