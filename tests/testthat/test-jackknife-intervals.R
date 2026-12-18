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

test_that("jackknife limits do not depend on a large common offset", {
  # Adding 1e8 to columns with spread 1e-6 and subtracting it again is exact,
  # so both inputs hold the same data.
  set.seed(31)
  n <- 40
  Z <- matrix(rnorm(n * 4), n) %*% chol(0.6^abs(outer(1:4, 1:4, "-")))
  Z[, 2] <- Z[, 2] + 0.3
  X <- Z * 1e-6 + 1e8
  Xs <- X - 1e8
  colnames(X) <- colnames(Xs) <- paste0("V", 1:4)
  for (fit in list(
    function(d) pearson_corr(d, ci = TRUE, ci_method = "jackknife"),
    function(d) pcorr(d, ci = TRUE, ci_method = "jackknife"),
    function(d) ccc(d, ci = TRUE, ci_method = "jackknife")
  )) {
    a <- ci(fit(X))
    b <- ci(fit(Xs))
    expect_equal(a$lwr, b$lwr, tolerance = 1e-12)
    expect_equal(a$upr, b$upr, tolerance = 1e-12)
  }
  el <- pearson_corr(X, ci = TRUE, ci_method = "jackknife", output = "edge_list",
                     threshold = 0, diag = FALSE)
  dense <- ci(pearson_corr(Xs, ci = TRUE, ci_method = "jackknife"))
  idx <- cbind(match(el$row, colnames(X)), match(el$col, colnames(X)))
  expect_equal(el$lwr, dense$lwr[idx], tolerance = 1e-12)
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

repeated_design <- function(n = 8L) {
  set.seed(73)
  d <- expand.grid(time = 1:3, method = c("A", "B", "C"), subject = seq_len(n))
  d$y <- stats::rnorm(n)[d$subject] + 0.2 * (d$method == "B") + stats::rnorm(nrow(d), sd = 0.6)
  d$x <- d$y + stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d
}

# Refits without each subject in `subjects` and forms the interval directly.
leave_one_subject_out <- function(d, statistic, to, from, conf_level = 0.95,
                                  subjects = unique(d$subject)) {
  values <- vapply(subjects, function(i) to(statistic(d[d$subject != i, ])), numeric(1))
  n <- length(values)
  se <- sqrt((n - 1) / n * sum((values - mean(values))^2))
  from(to(statistic(d)) + c(-1, 1) * stats::qt((1 + conf_level) / 2, n - 1) * se)
}

first_limits <- function(fit) {
  row <- tidy(fit)[1L, ]
  c(row$lwr, row$upr)
}

test_that("ccc_rm_ustat and rmcorr jackknife limits equal leave-one-subject-out refits", {
  d <- repeated_design()
  ustat <- function(d, ...) ccc_rm_ustat(d, "y", "subject", "method", "time", ...)
  fit <- ustat(d, ci = TRUE, conf_level = 0.9, ci_method = "jackknife")
  expect_equal(first_limits(fit),
               leave_one_subject_out(d, function(d) ustat(d)["A", "B"], atanh, tanh, 0.9),
               tolerance = 1e-10)
  expect_equal(estimate(fit), estimate(ustat(d, ci = TRUE)), tolerance = 0)
  expect_output(print(summary(fit)), "jackknife_fisher_z")

  pair <- function(d, ...) rmcorr(d, c("x", "y"), "subject", ...)
  fit <- pair(d, ci_method = "jackknife")
  expected <- leave_one_subject_out(d, function(d) pair(d)$estimate, atanh, tanh)
  expect_equal(c(fit$lwr, fit$upr), expected, tolerance = 1e-10)
  # A subject with one complete pair does not contribute.
  single <- rbind(d, transform(d[1L, ], subject = 99L))
  expect_equal(first_limits(pair(single, ci_method = "jackknife")), expected, tolerance = 1e-10)
  all_pairs <- rmcorr(d, c("x", "y", "w"), "subject", ci_method = "jackknife")
  limits <- ci(all_pairs)
  expect_equal(c(limits$lwr["x", "y"], limits$upr["x", "y"]), expected, tolerance = 1e-10)
  expect_equal(first_limits(all_pairs), expected, tolerance = 1e-10)
  expect_error(pair(d, estimator = "weighted", ci_method = "jackknife"), "ancova")
})

test_that("CIA jackknife limits equal leave-one-subject-out refits", {
  d <- repeated_design(12L)
  for (reference in list(NULL, "B")) {
    pairwise <- function(d, ...) {
      cia(d, "y", "subject", "method", "time", reference = reference,
          estimator = "mom_unconstrained", ...)
    }
    expect_equal(first_limits(pairwise(d, ci = TRUE, inference = "jackknife")),
                 leave_one_subject_out(d, function(d) pairwise(d)["A", "B"], log, exp),
                 tolerance = 1e-10)
    fit <- pairwise(d, scope = "overall", ci = TRUE, inference = "jackknife")
    overall <- function(d) as.numeric(estimate(pairwise(d, scope = "overall")))[1L]
    expect_equal(c(fit$lwr.ci, fit$upr.ci), leave_one_subject_out(d, overall, log, exp),
                 tolerance = 1e-10)
  }
  # Subject 4 has no rating by method B, so it does not contribute to the pair.
  d <- d[!(d$subject == 4L & d$method == "B"), ]
  fit <- cia(d, "y", "subject", "method", "time", estimator = "mom_unconstrained",
             ci = TRUE, inference = "jackknife")
  statistic <- function(d) {
    cia(d, "y", "subject", "method", "time", estimator = "mom_unconstrained")["A", "B"]
  }
  expect_equal(first_limits(fit),
               leave_one_subject_out(d, statistic, log, exp, subjects = setdiff(1:12, 4L)),
               tolerance = 1e-10)
})

test_that("cia_rm jackknife limits equal leave-one-subject-out refits", {
  d <- repeated_design()
  repeated <- function(d, ...) {
    cia_rm(d, "y", "subject", "method", "time", estimator = "mom_unconstrained", ...)
  }
  fit <- repeated(d, ci = TRUE, inference = "jackknife")
  check <- function(lwr, upr, statistic) {
    expect_equal(c(lwr, upr), leave_one_subject_out(d, statistic, log, exp), tolerance = 1e-10)
  }
  check(fit$lwr.ci["A", "C", 2], fit$upr.ci["A", "C", 2], function(d) repeated(d)$est["A", "C", 2])
  check(fit$common.lwr.ci["A", "C"], fit$common.upr.ci["A", "C"],
        function(d) repeated(d)$common["A", "C"])
  check(fit$overall.lwr.ci[[2]], fit$overall.upr.ci[[2]], function(d) repeated(d)$overall[[2]])
  check(fit$overall.common.lwr.ci, fit$overall.common.upr.ci, function(d) repeated(d)$overall.common)
  constrained <- cia_rm(d, "y", "subject", "method", "time", ci = TRUE, inference = "jackknife")
  expect_true(all(constrained$upr.ci <= 1))
})

test_that("repeated-measures jackknife limits need more than three subjects", {
  d <- repeated_design(3L)
  expect_true(is.na(rmcorr(d, c("x", "y"), "subject", ci_method = "jackknife")$lwr))
  fit <- ccc_rm_ustat(d, "y", "subject", "method", "time", ci = TRUE, ci_method = "jackknife")
  expect_true(is.na(ci(fit)$lwr["A", "B"]))
  fit <- cia_rm(d, "y", "subject", "method", "time", ci = TRUE, inference = "jackknife")
  expect_true(all(is.na(fit$lwr.ci["A", "B", ])))
})

test_that("ci() names the limits lwr and upr for every correlation result", {
  x <- jackknife_data()
  for (fit in list(pearson_corr(x, ci = TRUE), ccc(x, ci = TRUE), spearman_rho(x, ci = TRUE))) {
    expect_true(all(c("lwr", "upr") %in% names(ci(fit))))
    expect_equal(ci(fit)[["lwr"]][1, 2], tidy(fit)$lwr[[1L]])
  }
})
