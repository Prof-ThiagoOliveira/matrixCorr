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
  fit <- ccc_rm_ustat(d, "y", "id", "method", "time", ci = TRUE, ci_method = "delta")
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

test_that("graphical lasso returns a positive definite inverse when p exceeds n", {
  set.seed(288)
  fit <- pcorr(matrix(rnorm(800), 20), method = "glasso",
               return_cov_precision = TRUE, return_details = TRUE)
  expect_gt(min(eigen(fit$precision, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_lt(max(abs(fit$cov %*% fit$precision - diag(40))), 1e-6)
})

test_that("sparse ordinal tables are corrected once in count units", {
  z <- matrix(c(6, 0, 1, 0, 4, 0), 3)
  a <- rep(row(z), z)
  b <- rep(col(z), z)
  z[z == 0] <- 0.5
  ref <- as.numeric(polychoric(as.table(z), correct = 0))
  expect_equal(as.numeric(polychoric(a, b)), ref)
  for (ci in c(FALSE, TRUE)) {
    expect_equal(estimate(polychoric(cbind(a, b), ci = ci))[1, 2], ref)
  }
})

test_that("binary polyserial correlation remains finite in the normal tail", {
  set.seed(20)
  x <- rnorm(2000)
  y <- as.integer(x + rnorm(2000) > 0)
  x[1] <- 100
  y[1] <- 1
  z <- as.numeric(scale(x))
  ref <- suppressWarnings(glm(y ~ z, family = binomial("probit")))
  b <- coef(ref)[[2]]
  expect_equal(as.numeric(polyserial(x, y)), b / sqrt(1 + b^2), tolerance = 2e-4)
})

test_that("dependence estimates and linear permutations preserve scale", {
  set.seed(42)
  x <- matrix(sample(-10:10, 120, TRUE), 40)
  x[, 2] <- x[, 1] + x[, 2]
  for (f in list(dcor, bcdcor, skipped_corr)) {
    for (s in c(1e90, 1e-90)) expect_equal(estimate(f(x * s)), estimate(f(x)))
  }
  linear <- function(z) tidy(hsic(z, kernel = "linear", p_value = TRUE, n_perm = 99, seed = 1))
  reference <- linear(x)$p_value
  for (s in c(1e-5, 1e90, 1e-90)) {
    fit <- linear(x * s)
    expect_equal(fit$p_value, reference)
    expect_equal(fit$estimate[1], cor(x)[1, 2]^2)
  }
  raw <- hsic(x + 1e8, kernel = "linear", normalise = FALSE)
  expect_equal(estimate(raw)[1, 2], (cov(x)[1, 2] * 39 / 40)^2)
  expect_equal(.mc_robust_dcor_blocks(x, 4, 1L, budget = 1), robust_dcor_matrix_cpp(x))
})

test_that("average agreement ICC is undefined across the transformation pole", {
  x <- 1:10
  a <- cbind(x, y = 11 - x + rep(c(-1, 1), 5))
  for (scope in c("pairwise", "overall")) {
    fit <- tidy(icc(a, "twoway_random", "agreement", "average", scope = scope, ci = TRUE))
    if (scope == "overall") fit <- fit[fit$selected, ]
    expect_true(all(is.na(fit[c("estimate", "lwr", "upr")])))
  }
})

test_that("repeated agreement and its intervals are invariant to response units", {
  d <- accuracy_panel(seed = 11L)
  for (f in list(cia_rm, ccc_rm_reml, icc_rm_reml)) {
    fit <- function(x) tidy(f(x, "y", "id", "method", "time", ci = TRUE))[c("estimate", "lwr", "upr")]
    expect_equal(fit(transform(d, y = y * 1e-8)), fit(d), tolerance = 1e-5)
  }
})

test_that("ordinal bootstrap uncertainty agrees with full item refits", {
  set.seed(213)
  x <- matrix(sample(1:4, 45, TRUE, prob = c(.5, .2, .2, .1)), 15)
  x[1:6, 2:3] <- x[1:6, 1]
  fit <- function(z, ...) tidy(krippendorff_alpha(z, levels = 1:4, level = "ordinal", ...))
  set.seed(81)
  ref <- replicate(49, fit(x[sample.int(15, 15, TRUE), ], return_matrices = TRUE)$estimate)
  expect_equal(fit(x, ci = TRUE, n_boot = 49, seed = 81)$se, sd(ref))
})

test_that("agreement probabilities are invariant to the predictor origin", {
  set.seed(101)
  d <- data.frame(g = rep(1:2, each = 100), x = rep(1:100, 2))
  d$y <- rbinom(200, 1, plogis(-2 + d$x * .04 + .2 * d$g))
  fit <- function(z) prob_agree(z, "y", "x", "g", delta = .1, grid_size = 10)$prob_agree
  expect_equal(fit(transform(d, x = x + 1e6)), fit(d))
})
