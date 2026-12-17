accuracy_panel <- function(n = 40L, seed = 1L, sd_method = 0.5) {
  set.seed(seed)
  d <- expand.grid(time = 1:4, method = factor(c("A", "B")), id = seq_len(n))
  d$y <- stats::rnorm(n)[d$id] +
    stats::rnorm(2L * n, sd = sd_method)[d$id + n * (d$method == "B")] +
    0.3 * (d$method == "B") + stats::rnorm(nrow(d), sd = 0.7)
  d
}

test_that("the U-statistic CCC standard error agrees with the jackknife", {
  d <- accuracy_panel(n = 150L, seed = 11L)
  fit <- ccc_rm_ustat(d, "y", "id", "method", "time", ci = TRUE)
  limits <- confint(fit)
  # The interval is symmetric on the Fisher scale.
  se_z <- (atanh(limits$upr) - atanh(limits$lwr)) / (2 * stats::qnorm(0.975))
  z <- vapply(unique(d$id), function(i) {
    atanh(ccc_rm_ustat(d[d$id != i, ], "y", "id", "method", "time")[1, 2])
  }, numeric(1))
  n <- length(z)
  expect_equal(se_z, sqrt((n - 1) / n * sum((z - mean(z))^2)), tolerance = 0.05)
})

test_that("default repeated-measures REML fits reach the lme4 optimum", {
  skip_if_not_installed("lme4")
  for (seed in 1:3) {
    d <- accuracy_panel(seed = seed, sd_method = if (seed == 2L) 0 else 0.5)
    d$sm <- interaction(d$id, d$method)
    ref <- suppressMessages(lme4::lmer(
      y ~ method + factor(time) + (1 | id) + (1 | sm), d,
      control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9))
    ))
    vc <- as.data.frame(lme4::VarCorr(ref))
    expected <- stats::setNames(vc$vcov, vc$grp)[c("id", "sm", "Residual")]
    fit <- ccc_rm_reml(d, "y", "id", "method", "time", vc_select = "none",
                       include_subj_method = TRUE, include_subj_time = FALSE)
    observed <- vapply(c("sigma2_subject", "sigma2_subject_method", "sigma2_error"),
                       function(nm) attr(fit, nm)[1, 2], numeric(1))
    expect_equal(unname(observed), unname(expected), tolerance = 1e-5)
  }
})

test_that("repeated Bland-Altman variances reach the REML optimum at every scale", {
  skip_if_not_installed("lme4")
  for (seed in c(1L, 4L)) {
    d <- accuracy_panel(seed = seed, sd_method = 0.15)
    pairs <- data.frame(id = d$id[d$method == "A"],
                        diff = d$y[d$method == "B"] - d$y[d$method == "A"])
    ref <- suppressMessages(lme4::lmer(
      diff ~ 1 + (1 | id), pairs,
      control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9))
    ))
    vc <- as.data.frame(lme4::VarCorr(ref))$vcov
    for (scale in c(1e-6, 1, 1e6)) {
      fit <- ba_rm(transform(d, y = y * scale), "y", "id", "method", "time")
      expect_equal(fit$sigma2_subject / scale^2, vc[[1L]], tolerance = 1e-4)
      expect_equal(fit$sigma2_resid / scale^2, vc[[2L]], tolerance = 1e-4)
    }
  }
})

test_that("Kendall matrices do not depend on the measurement unit", {
  set.seed(12)
  x <- matrix(stats::rnorm(120), 40)
  reference <- stats::cor(x, method = "kendall")
  for (scale in c(1e-150, 1e-9, 1, 1e150)) {
    expect_equal(unname(estimate(kendall_tau(x * scale))), reference, tolerance = 1e-14)
  }
})

test_that("a large common offset leaves dependence estimates unchanged", {
  set.seed(13)
  x <- round(matrix(stats::rnorm(200), 50) %*% chol(0.4 + 0.6 * diag(4)), 6)
  for (estimator in list(schafer_corr, pcorr, dcor, bcdcor)) {
    expect_equal(estimate(estimator(x + 2^24)), estimate(estimator(x)), tolerance = 1e-6)
  }
})

test_that("skipped correlation is undefined for a constant column", {
  set.seed(14)
  x <- cbind(a = stats::rnorm(40), b = stats::rnorm(40), c = 1)
  fit <- estimate(skipped_corr(x))
  expect_true(all(is.nan(fit[c("a", "b"), "c"])))
  expect_true(is.finite(fit["a", "b"]))
})

test_that("Poisson CCC components match lme4 for large counts", {
  skip_if_not_installed("lme4")
  set.seed(15)
  n <- 40L
  d <- expand.grid(rep = 1:3, method = factor(c("A", "B")), id = seq_len(n))
  d$y <- stats::rpois(nrow(d), exp(5 + 0.1 * (d$method == "B") + stats::rnorm(n, sd = 0.5)[d$id]))
  # Subject estimates are very precise here, so fixed quadrature nodes miss them.
  ref <- lme4::glmer(y ~ method + (1 | id), d, family = stats::poisson(), nAGQ = 25)
  fit <- ccc_glmm(d, "y", "id", "method", "rep")
  expect_equal(attr(fit, "sigma2_subject")[1, 2], as.numeric(lme4::VarCorr(ref)$id),
               tolerance = 1e-3)
})

test_that("accessors return stored precision", {
  set.seed(16)
  x <- stats::rnorm(30)
  y <- x + stats::rnorm(30, sd = 0.3)
  fit <- ba(x, y)
  expect_identical(tidy(fit)$bias, as.numeric(fit$mean.diffs))
  expect_identical(tidy(fit, digits = 2)$bias, round(as.numeric(fit$mean.diffs), 2))
  ratings <- matrix(sample(3L, 90L, TRUE), 30L)
  kappa <- multirater_kappa(ratings, ci = TRUE)
  expect_identical(tidy(kappa)$estimate, kappa$kappa)
  expect_identical(confint(kappa)$lwr, kappa$lwr.ci)
})

test_that("probability of agreement reports separated and unconverged curves", {
  d <- data.frame(pass = c(rep(0:1, each = 10), rep(0:1, 10)), age = rep(1:20, 2),
                  group = rep(c("old", "new"), each = 20))
  expect_error(prob_agree(d, "pass", "age", "group", delta = 0.05), "separates.*old")
  d$pass[c(10, 11)] <- c(1, 0)
  expect_no_warning(prob_agree(d, "pass", "age", "group", delta = 0.05))
  expect_warning(prob_agree(d, "pass", "age", "group", delta = 0.05, max_iter = 1),
                 "did not converge")
})

test_that("named Gwet weights equal their definitions", {
  set.seed(31)
  ratings <- matrix(sample(1:5, 120, replace = TRUE), 30)
  ratings[cbind(1:10, 2)] <- ratings[cbind(1:10, 1)]
  i <- row(diag(5))
  j <- col(diag(5))
  gap <- abs(i - j)
  unit_max <- function(d) 1 - d / max(d)
  bipolar <- gap^2 / ((i + j - 2) * (10 - i - j))
  bipolar[!is.finite(bipolar)] <- 0
  definitions <- list(
    unweighted = diag(5),
    linear = unit_max(gap),
    quadratic = unit_max(gap^2),
    ordinal = unit_max(choose(gap + 1, 2)),
    radical = unit_max(sqrt(gap)),
    ratio = 1 - ((i - j) / (i + j))^2 / (4 / 6)^2,
    circular = unit_max(sin(pi * gap / 5)^2),
    bipolar = unit_max(bipolar)
  )
  for (scheme in names(definitions)) {
    named <- gwet_ac(ratings, input = "ratings", weights = scheme, ci = TRUE)
    custom <- gwet_ac(ratings, input = "ratings", weights = definitions[[scheme]], ci = TRUE)
    expect_equal(tidy(named)[c("estimate", "lwr", "upr")], tidy(custom)[c("estimate", "lwr", "upr")],
                 tolerance = 1e-12, info = scheme)
  }
})

test_that("count tables give the same Krippendorff alpha as the ratings", {
  set.seed(32)
  ratings <- matrix(sample(1:4, 160, replace = TRUE), 40)
  ratings[1:15, 2:4] <- ratings[1:15, 1]
  ratings[c(3, 50, 90)] <- NA
  counts <- t(apply(ratings, 1L, function(x) table(factor(x, levels = 1:4))))
  for (level in c("nominal", "ordinal", "interval", "ratio")) {
    expect_equal(
      estimate(krippendorff_alpha(counts, input = "counts", level = level)),
      estimate(krippendorff_alpha(ratings, level = level, na_method = "available")),
      tolerance = 1e-12, info = level
    )
  }
  expect_error(krippendorff_alpha(-counts, input = "counts"), class = "matrixCorr_error")
  expect_error(krippendorff_alpha(counts + 0.5, input = "counts"), class = "matrixCorr_error")
})
