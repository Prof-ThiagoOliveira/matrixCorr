quiet <- function(expr) suppressWarnings(suppressMessages(expr))
stored_limits <- function(fit, i = 1L, j = 2L) {
  stored <- attr(fit, "ci", exact = TRUE)
  c(stored$lwr.ci[i, j], stored$upr.ci[i, j])
}

# ---- rows left after deletion ----

test_that("two-vector Kendall drops incomplete pairs for every deletion rule", {
  x <- c(3.1, 1.2, NA, 4.8, 2.2, 5.9, 7.3, 6.1)
  y <- c(2.0, 1.1, 5.0, NA, 3.3, 4.9, 6.2, 7.7)
  expected <- cor(x, y, use = "complete.obs", method = "kendall")
  for (rule in c("pairwise", "complete")) {
    expect_equal(as.numeric(kendall_tau(x, y, na_method = rule)), expected)
    y_inf <- replace(y, 4L, Inf)
    expect_equal(as.numeric(kendall_tau(x, y_inf, na_method = rule)), expected)
  }
  expect_error(kendall_tau(x, y), class = "matrixCorr_error")
})

test_that("a pair with two rows left is missing with a warning in every form", {
  X <- cbind(a = c(1, 2, NA, NA, 5), b = c(3, 5, 1, NA, NA), c = c(2, 1, 4, 3, NA))
  for (estimator in list(pearson_corr, spearman_rho, kendall_tau)) {
    for (rule in c("pairwise", "complete")) {
      expect_warning(fit <- estimator(X, na_method = rule), "at least three")
      expect_true(is.na(fit["a", "b"]))
      expect_warning(
        edges <- estimator(X, na_method = rule, output = "edge_list", diag = FALSE),
        "at least three"
      )
      value <- edges$value[edges$row == "a" & edges$col == "b"]
      expect_true(!length(value) || is.na(value))
    }
    expect_warning(fit <- estimator(X[1:2, ]), "at least three")
    expect_true(is.na(fit["a", "b"]))
  }
  expect_warning(value <- kendall_tau(c(1, 2, NA), c(2, 3, 1), na_method = "pairwise"), "three")
  expect_true(is.na(value))
})

# ---- Kendall interval ----

test_that("Brown-Benedetti limits follow the delta method and do not depend on order", {
  counts <- matrix(c(80, 6, 4, 3, 1, 6), 2L)
  cell <- which(counts > 0, arr.ind = TRUE)
  x <- rep(cell[, 1L], counts[counts > 0])
  y <- rep(cell[, 2L], counts[counts > 0])
  xy <- stored_limits(kendall_tau(cbind(x, y), ci = TRUE, ci_method = "brown_benedetti"))
  yx <- stored_limits(kendall_tau(cbind(y, x), ci = TRUE, ci_method = "brown_benedetti"))
  expect_equal(xy, yx, tolerance = 1e-12)

  tau_b <- function(p) {
    sx <- sign(outer(1:2, 1:2, "-"))
    sy <- sign(outer(1:3, 1:3, "-"))
    s <- sum(vapply(1:3, function(b) sum(vapply(1:2, function(a) {
      p[a, b] * sum(p * outer(sx[a, ], sy[b, ]))
    }, 0)), 0))
    s / sqrt((1 - sum(rowSums(p)^2)) * (1 - sum(colSums(p)^2)))
  }
  p <- counts / sum(counts)
  h <- 1e-6
  influence <- vapply(seq_along(p), function(k) {
    e <- replace(p * 0, k, 1)
    (tau_b((1 - h) * p + h * e) - tau_b((1 + h) * p - h * e)) / (2 * h)
  }, 0)
  se <- sqrt(sum(p * influence^2) / sum(counts))
  expect_equal(xy, tau_b(p) + c(-1, 1) * qnorm(0.975) * se, tolerance = 1e-5)
})

# ---- partial correlation ----

test_that("sample partial correlations ignore constant columns and warn when singular", {
  set.seed(11)
  Z <- matrix(rnorm(180), 60) %*% matrix(c(1, 0.5, 0.3, 0, 1, 0.4, 0, 0, 1), 3)
  colnames(Z) <- c("a", "b", "c")
  expected <- -cov2cor(solve(cov(Z)))[1, 2]
  for (scale in c(1, 1e-5)) {
    fit <- expect_no_warning(pcorr(cbind(Z * scale, k = 3), method = "sample"))
    fit <- as.matrix(unclass(fit))
    expect_equal(unname(fit["a", "b"]), expected, tolerance = 1e-8)
    expect_true(all(is.na(fit["k", ])))
  }
  W <- matrix(rnorm(160), 8)
  expect_warning(pcorr(W, method = "sample"), "not defined")
  expect_warning(pcorr(cbind(Z, d = Z[, 1] + Z[, 2]), method = "sample"), "not defined")
  expect_no_warning(pcorr(W, method = "shrink"))
})

# ---- robust correlations ----

test_that("skipped correlation keeps the requested level and the input rows", {
  set.seed(4)
  x <- rnorm(20)
  X <- cbind(x = x, y = x + rnorm(20))
  X[20, ] <- c(12, -12)
  X[1:3, 1] <- NA
  hochberg <- quiet(skipped_corr(X, na_method = "complete", p_value = TRUE, n_boot = 60L,
                                 p_adjust = "hochberg", fwe_level = 0.2, seed = 1L))
  expect_identical(attr(hochberg, "inference")$fwe_level, 0.2)
  for (rule in c("complete", "pairwise")) {
    fit <- quiet(skipped_corr(X, na_method = rule, return_masks = TRUE))
    expect_true(20L %in% skipped_corr_masks(fit, 1L, 2L))
  }
  set.seed(9)
  before <- .Random.seed
  skipped_corr(X[4:20, ])
  expect_identical(.Random.seed, before)
})

test_that("percentage bend scores use the same order statistic as the estimate", {
  set.seed(8)
  X <- cbind(rnorm(90), rnorm(90))
  scores <- .mc_pbcor_scores(X[, 1], beta = 0.3)
  other <- .mc_pbcor_scores(X[, 2], beta = 0.3)
  expect_equal(sum(scores * other) / sqrt(sum(scores^2) * sum(other^2)),
               pbcor(X, beta = 0.3)[1, 2], tolerance = 1e-12)
})

test_that("a column with one differing value has no U-centred correlation", {
  for (n in c(20L, 40L, 64L, 100L, 200L)) {
    X <- cbind(a = replace(rep(0.1, n), 2L, 0.7), b = replace(rep(0.3, n), 5L, 0.9),
               c = seq_len(n)^1.5)
    expect_true(is.na(bcdcor(X)["a", "b"]))
    expect_true(is.na(dcor(X, estimator = "u")["a", "b"]))
    expect_true(is.na(quiet(robust_dcor(X))["a", "b"]))
  }
})

test_that("robust distance correlation scales by the consistent MAD in every route", {
  ucentre <- function(x) {
    z <- (x - median(x)) / stats::mad(x)
    angle <- 2 * pi * tanh(z / 4)
    D <- as.matrix(dist(cbind(sign(z) * 4 * (1 - cos(angle)), sin(angle))))
    n <- length(x)
    U <- D - outer(rowSums(D), rowSums(D), "+") / (n - 2) + sum(D) / ((n - 1) * (n - 2))
    diag(U) <- 0
    U
  }
  set.seed(21)
  x <- rnorm(40)
  y <- x^2 + 0.3 * rnorm(40)
  A <- ucentre(x)
  B <- ucentre(y)
  expected <- sqrt(sum(A * B) / sqrt(sum(A^2) * sum(B^2)))
  dense <- robust_dcor(cbind(x, y))[1, 2]
  expect_true(any(abs(dense - c(expected, expected^2)) < 1e-10))
  X <- rbind(cbind(x, y), c(NA, 1))
  expect_equal(robust_dcor(X, na_method = "pairwise")[1, 2], dense, tolerance = 1e-12)
  edges <- robust_dcor(cbind(x, y), output = "edge_list", diag = FALSE)
  expect_equal(edges$value, dense, tolerance = 1e-12)
  tested <- robust_dcor(cbind(x, y), p_value = TRUE, n_perm = 9L, seed = 1L)
  expect_equal(attr(tested, "inference")$estimate[1, 2], dense, tolerance = 1e-12)
})

# ---- latent correlations ----

test_that("polyserial reaches its maximum with many categories", {
  set.seed(5)
  u <- rnorm(300)
  g <- as.integer(cut(0.6 * u + 0.8 * rnorm(300), c(-Inf, qnorm((1:8) / 9), Inf)))
  # polycor::polyserial(u, ordered(g), ML = TRUE)
  expect_equal(as.numeric(polyserial(u, ordered(g))), 0.569423, tolerance = 5e-4)
  local_mocked_bindings(matrixCorr_polyserial_mle_cpp = function(...) NA_real_)
  expect_warning(value <- polyserial(u, ordered(g)), "did not converge")
  expect_true(is.na(value))
})

test_that("the default polychoric estimate is the maximum of its own likelihood", {
  expect_equal(as.numeric(polychoric(as.table(diag(400, 5)))), 0.990643, tolerance = 1e-5)
})

test_that("biserial and polyserial drop infinite values and reject constants", {
  set.seed(6)
  x <- rnorm(40)
  y <- x + rnorm(40) > 0
  z <- ordered(cut(x + rnorm(40), 3L, labels = FALSE))
  x_inf <- replace(x, 7L, Inf)
  expect_equal(as.numeric(biserial(x_inf, y, na_method = "pairwise")),
               as.numeric(biserial(x[-7], y[-7])))
  expect_equal(as.numeric(polyserial(x_inf, z, na_method = "pairwise")),
               as.numeric(polyserial(x[-7], z[-7])))
  expect_true(is.na(biserial(rep(0.1, 10), rep(c(TRUE, FALSE), 5))))
})

# ---- agreement on categories ----

test_that("categories come from the ratings that are used in every input form", {
  x <- c(1, 1, 2, 2, 5, 5, 1, 3, NA)
  y <- c(1, 2, 2, 5, 5, 2, 1, NA, 3)
  X <- cbind(x, y)
  used <- X[1:7, ]
  factors <- as.data.frame(lapply(as.data.frame(used), factor, levels = 1:5))
  for (scheme in c("unweighted", "linear", "quadratic")) {
    expected <- as.numeric(gwet_ac(used, weights = scheme)[1, 2])
    for (rule in c("pairwise", "complete")) {
      expect_equal(as.numeric(gwet_ac(x, y, na_method = rule, weights = scheme)), expected)
      expect_equal(as.numeric(gwet_ac(X, na_method = rule, weights = scheme)[1, 2]), expected)
    }
    panel <- gwet_ac(X, input = "ratings", na_method = "complete", weights = scheme)
    expect_equal(panel$ac, expected)
    # A third column with another category does not change the pair.
    wide <- cbind(used, z = c(3, 1, 2, 2, 5, 5, 4))
    expect_equal(as.numeric(gwet_ac(wide, weights = scheme)[1, 2]), expected)
    if (scheme != "unweighted") next
    expect_equal(as.numeric(gwet_ac(factors$x, factors$y)), expected)
    expect_equal(as.numeric(gwet_ac(factors)[1, 2]), expected)
    expect_equal(gwet_ac(factors, input = "ratings")$ac, expected)
  }
  # irrCAC::gwet.ac1.raw() on the complete rows
  expect_equal(as.numeric(gwet_ac(x, y, na_method = "pairwise")), 0.35878, tolerance = 1e-4)

  fixed <- c(gwet_ac(used, levels = 1:5)[1, 2], gwet_ac(x, y, levels = 1:5, na_method = "pairwise"),
             gwet_ac(X, levels = 1:5, input = "ratings", na_method = "complete")$ac)
  expect_equal(fixed, rep(fixed[[1L]], 3L))
  expect_gt(abs(fixed[[1L]] - 0.35878), 0.05)
})

test_that("weighted and free-marginal kappa ignore categories of removed rows", {
  x <- c(1, 1, 2, 2, 5, 5, 1, 3, NA)
  y <- c(1, 2, 2, 5, 5, 2, 1, NA, 3)
  X <- cbind(x, y)
  for (scheme in c("linear", "quadratic")) {
    expected <- as.numeric(weighted_kappa(x[1:7], y[1:7], weights = scheme))
    for (rule in c("pairwise", "complete")) {
      expect_equal(as.numeric(weighted_kappa(x, y, na_method = rule, weights = scheme)), expected)
      expect_equal(as.numeric(weighted_kappa(X, na_method = rule, weights = scheme)[1, 2]), expected)
    }
  }
  one <- cbind(c("A", "A", "B"), c("A", "A", NA))
  expect_equal(multirater_kappa(one, na_method = "complete")$n_items, 2L)
  randolph <- function(...) multirater_kappa(..., method = "randolph")$kappa
  expected <- randolph(X[1:7, ])
  expect_equal(randolph(X, na_method = "complete"), expected)
  expect_equal(randolph(X, na_method = "available"), expected)
  factors <- as.data.frame(lapply(as.data.frame(X[1:7, ]), factor, levels = 1:5))
  expect_equal(randolph(factors), expected)
  expect_gt(randolph(X[1:7, ], levels = 1:5), expected)
})

test_that("agreement coefficients have no limits when the variance is zero", {
  P <- cbind(a = c(1, 1, 2, 2, 3, 3), b = c(1, 1, 2, 2, 3, 3), c = c(1, 1, 2, 2, 3, 3))
  for (estimator in list(cohen_kappa, weighted_kappa, gwet_ac)) {
    fit <- estimator(P, ci = TRUE)
    expect_equal(as.numeric(fit[1, 2]), 1)
    expect_true(all(is.na(stored_limits(fit))))
  }
  for (fit in list(gwet_ac(P, input = "ratings", ci = TRUE), multirater_kappa(P, ci = TRUE))) {
    fit <- as.data.frame(fit)
    expect_true(all(is.na(fit[c("se", "lwr.ci", "upr.ci")])))
  }
  constant <- ccc(cbind(a = c(1, 4, 2, 6, 3), b = 1), ci = TRUE, ci_method = "jackknife")
  expect_equal(constant$est[1, 2], 0)
  expect_true(is.na(constant$lwr.ci[1, 2]) && is.na(constant$upr.ci[1, 2]))
})

# ---- concordance, ICC and Bland-Altman ----

test_that("ICC treats a constant column in the same way in both scopes", {
  X <- cbind(a = c(1, 2, 4, 5), b = 3, c = c(2, 2, 5, 4))
  pair <- icc(X[, 1:2], model = "oneway", type = "consistency")
  expect_true(is.na(pair[1, 2]))
  overall <- icc(X[, 1:2], scope = "overall", ci = TRUE)$coefficients
  expect_true(all(is.na(overall[c("estimate", "lwr", "upr")])))
  expect_true(all(is.finite(icc(X, scope = "overall")$coefficients$estimate)))
})

test_that("robust CCC has a unit diagonal for a valid column at alpha one", {
  set.seed(5)
  fits <- replicate(20L, diag(robust_ccc(matrix(rnorm(60), 30), alpha = 1)))
  expect_equal(unname(fits), array(1, dim(fits)))
})

test_that("Bland-Altman analysis leaves out infinite readings", {
  expect_message(fit <- ba(c(1, Inf, 3, 4, 6), c(1, 2, 3, 5, 5)), "non-finite")
  expect_equal(fit$mean.diffs, ba(c(1, 3, 4, 6), c(1, 3, 5, 5))$mean.diffs)
  expect_true(all(is.finite(c(fit$lower.limit, fit$upper.limit))))
})

test_that("repeated Bland-Altman analysis pairs readings by the exact time", {
  set.seed(12)
  D <- expand.grid(time = 1:5, method = c("A", "B"), subject = factor(1:12))
  D$y <- rnorm(12)[D$subject] + rnorm(nrow(D), sd = 0.4)
  run <- function(D, ...) {
    ba_rm(D, response = "y", subject = "subject", method = "method", time = "time", ...)
  }
  whole <- run(D)
  halves <- D
  halves$time <- D$time / 2
  expect_equal(run(halves)$mean.diffs, whole$mean.diffs)
  apart <- D
  apart$time <- D$time + ifelse(D$method == "A", 0.2, 0.7)
  expect_error(run(apart))
  expect_error(run(halves, ar = "ar1"), "car1")
})

test_that("pairwise CIA components are variances and constrained limits stop at one", {
  set.seed(14)
  D <- expand.grid(replicate = 1:2, method = c("A", "B"), subject = factor(1:20))
  D$y <- rnorm(20)[D$subject] + rnorm(nrow(D))
  run <- function(D, ...) {
    quiet(cia(D, response = "y", subject = "subject", method = "method",
              replicate = "replicate", ...))
  }
  pairwise <- run(D, scope = "pairwise")
  overall <- run(D, scope = "overall")
  expect_equal(pairwise["A", "B"], overall$cia[[1L]], tolerance = 1e-10)
  expect_equal(attr(pairwise, "tau2")["A", "B"], overall$tau2[[1L]], tolerance = 1e-10)
  expect_equal(attr(pairwise, "sigma2_within")["A", "B"],
               mean(tapply(D$y, D[c("subject", "method")], var)), tolerance = 1e-10)
  limits <- function(estimator) {
    run(D, scope = "pairwise", estimator = estimator, ci = TRUE, ci_method = "delta")$upr.ci["A", "B"]
  }
  expect_gt(limits("mom_unconstrained"), 1)
  expect_identical(limits("vc_constrained"), 1)
})

test_that("Poisson CCC says why a pair has no estimate", {
  set.seed(3)
  D <- expand.grid(replicate = 1:2, method = c("A", "B"), subject = factor(1:15))
  D$y <- rpois(nrow(D), exp(1 + rnorm(15, sd = 0.6)[D$subject]))
  run <- function(...) {
    ccc_glmm(D, response = "y", subject = "subject", method = "method", replicate = "replicate", ...)
  }
  expect_warning(fit <- run(max_iter = 1L), "did not converge")
  expect_identical(attr(fit, "fit_status")["A", "B"], "nonconverged")
  expect_false(attr(fit, "converged")["A", "B"])
})

# ---- repeated-measures concordance ----

repeated_panel <- function(n = 12L, visits = 5L) {
  D <- expand.grid(time = seq_len(visits), method = factor(c("A", "B")), subject = factor(seq_len(n)))
  D$y <- rnorm(n)[D$subject] + 0.2 * (D$method == "B") +
    0.5 * rnorm(n * visits)[as.integer(interaction(D$subject, D$time))] + rnorm(nrow(D), sd = 0.5)
  D
}

test_that("an unconverged REML fit is recorded in the object and its summary", {
  set.seed(31)
  D <- repeated_panel()[-c(3, 17, 40, 58, 77), ]
  for (estimator in list(ccc_rm_reml, icc_rm_reml)) {
    run <- function(...) {
      estimator(D, response = "y", subject = "subject", method = "method", time = "time", ...)
    }
    expect_warning(fit <- run(max_iter = 1L), "did not converge")
    expect_false(attr(fit, "converged")["A", "B"])
    expect_false(summary(fit)$converged)
    fit <- run()
    expect_true(attr(fit, "converged")["A", "B"])
    expect_null(summary(fit)$converged)
  }
  for (estimator in list(agreement_rm_avg, agreement_rm_visit)) {
    run <- function(...) {
      estimator(D, response = "y", subject = "subject", method = "method", time = "time", ...)
    }
    expect_warning(fit <- run(max_iter = 1L), "did not converge")
    expect_false(fit$fit$converged)
    expect_false(any(summary(fit)$converged))
    expect_true(run()$fit$converged)
  }
})

test_that("an AR(1) profile with unconverged fits is reported", {
  set.seed(32)
  D <- repeated_panel(20L, 6L)
  run <- function(...) {
    ccc_rm_reml(D, response = "y", subject = "subject", method = "method", time = "time",
                ar = "ar1", ci = TRUE, ...)
  }
  messages <- character()
  fit <- withCallingHandlers(run(max_iter = 1L), warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_match(paste(messages, collapse = " "), "left out of the AR\\(1\\) profile")
  expect_false(attr(fit, "ar1_profile")[["A", "B"]]$status == "ok")
  expect_true(is.na(fit$lwr.ci["A", "B"]))
})

test_that("U-statistic concordance names duplicates and needs four subjects for limits", {
  set.seed(33)
  D <- repeated_panel(10L, 3L)
  run <- function(D, ...) {
    ccc_rm_ustat(D, response = "y", subject = "subject", method = "method", time = "time", ...)
  }
  expect_message(fit <- run(rbind(D, D[1L, ])), "exactly one reading")
  expect_equal(fit["A", "B"], run(D[D$subject != "1", ])["A", "B"])
  few <- droplevels(D[D$subject %in% c("1", "2"), ])
  for (kind in c("delta", "jackknife")) {
    expect_warning(fit <- run(few, ci = TRUE, ci_method = kind), "at least four subjects")
    expect_true(is.na(fit$lwr.ci["A", "B"]) && is.na(fit$upr.ci["A", "B"]))
  }
})

test_that("errors of the repeated agreement functions name the function called", {
  set.seed(34)
  D <- repeated_panel()
  D$hours <- D$time * 1.5
  expect_error(
    suppressWarnings(agreement_rm_avg(D, response = "y", subject = "subject", method = "method",
                                      time = "time", ar = "car1", elapsed = "hours", max_iter = 1L)),
    "agreement_rm_avg"
  )
})

test_that("probability of agreement needs a positive tolerance and fitted rows only", {
  set.seed(35)
  D <- data.frame(y = rbinom(80, 1, 0.5), x = runif(80, 20, 40), g = rep(c("a", "b"), 40))
  used <- range(D$x[-1L])
  D$y[1L] <- NA
  D$x[1L] <- 90
  expect_equal(range(prob_agree(D, "y", "x", "g", delta = 0.1)$x), used)
  expect_error(prob_agree(D, "y", "x", "g", delta = 0), "positive")
})
