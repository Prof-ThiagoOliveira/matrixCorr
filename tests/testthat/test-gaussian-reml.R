make_reml_panel <- function() {
  set.seed(148)
  d <- expand.grid(time = factor(1:4), method = factor(c("A", "B")), subject = factor(1:32))
  d$sm <- interaction(d$subject, d$method)
  d$st <- interaction(d$subject, d$time)
  d$y <- 1 + 0.3 * (d$method == "B") + 0.2 * as.integer(d$time) +
    rnorm(nlevels(d$subject), sd = 1.2)[d$subject] +
    rnorm(nlevels(d$sm), sd = 0.45)[d$sm] +
    rnorm(nlevels(d$st), sd = 0.6)[d$st] + rnorm(nrow(d), sd = 0.5)
  d
}

test_that("Gaussian variance components, fixed effects and likelihood match lme4 REML", {
  skip_if_not_installed("lme4")
  all <- make_reml_panel()
  for (d in list(all, all[-seq(3, nrow(all), by = 11), ])) {
    ref <- lme4::lmer(y ~ method + time + (1 | subject) + (1 | sm) + (1 | st), d,
                      REML = TRUE, control = lme4::lmerControl(optimizer = "bobyqa",
                                                              optCtrl = list(rhoend = 1e-10)))
    vc <- as.data.frame(lme4::VarCorr(ref))
    v <- setNames(vc$vcov, vc$grp)[c("subject", "sm", "st", "Residual")]
    X <- model.matrix(~ method + time, d)
    args <- list(X, d$y, as.integer(d$subject), as.integer(d$method), as.integer(d$time),
                 2L, 4L, max_iter = 1500L, tol = 1e-10)
    fit <- do.call(ccc_vc_cpp, args)
    v_native <- unlist(fit[c("sigma2_subject", "sigma2_subject_method", "sigma2_subject_time",
                             "sigma2_error")], use.names = FALSE)
    expect_equal(v_native, unname(v), tolerance = 2e-6)
    expect_equal(as.numeric(fit$beta), unname(lme4::fixef(ref)), tolerance = 2e-6)
    expect_equal(fit$reml_loglik, as.numeric(logLik(ref)), tolerance = 1e-9)
    expect_equal(do.call(ccc_vc_cpp, c(args, list(ll_only = TRUE)))$reml_loglik,
                 fit$reml_loglik, tolerance = 1e-10)
  }
})

test_that("public repeated-measures agreement and reliability use REML components", {
  skip_if_not_installed("lme4")
  d <- make_reml_panel()
  ref <- lme4::lmer(y ~ method + time + (1 | subject) + (1 | sm) + (1 | st), d,
                    REML = TRUE)
  vc <- as.data.frame(lme4::VarCorr(ref))
  v <- setNames(vc$vcov, vc$grp)
  bias2 <- unname(lme4::fixef(ref)["methodB"])^2
  SB <- max(0, bias2 - as.matrix(vcov(ref))["methodB", "methodB"]) / 2
  avg_cov <- v[["subject"]] + v[["st"]] / 4
  avg_var <- avg_cov + v[["sm"]] + v[["Residual"]] / 4
  visit_cov <- v[["subject"]] + v[["st"]]
  visit_var <- visit_cov + v[["sm"]] + v[["Residual"]]
  common <- list(data = d, response = "y", subject = "subject", method = "method", time = "time",
                 vc_select = "none", include_subj_method = TRUE, include_subj_time = TRUE,
                 max_iter = 1000L, tol = 1e-9, ci = FALSE)
  ccc_fit <- do.call(ccc_rm_reml, common)
  icc_fit <- do.call(icc_rm_reml, c(common, list(type = "agreement")))
  avg <- do.call(agreement_rm_avg, common)
  visit <- do.call(agreement_rm_visit, c(common, list(interaction = FALSE)))
  expect_equal(ccc_fit[1, 2], avg_cov / (avg_var + SB), tolerance = 5e-5)
  expect_equal(icc_fit[1, 2], v[["subject"]] / (avg_var + SB), tolerance = 5e-5)
  expect_equal(tidy(avg)$estimate[1], 2 * avg_cov / (2 * avg_var + bias2), tolerance = 5e-5)
  expect_equal(tidy(visit)$estimate, 2 * visit_cov / (2 * visit_var + bias2), tolerance = 5e-5)
})

test_that("repeated Bland-Altman bias, limits and variances agree with a paired REML fit", {
  skip_if_not_installed("lme4")
  d <- make_reml_panel()
  d$time <- as.integer(d$time)
  paired <- reshape(d[c("subject", "time", "method", "y")], idvar = c("subject", "time"),
                    timevar = "method", direction = "wide")
  paired$difference <- paired$y.B - paired$y.A
  paired$level <- (paired$y.B + paired$y.A) / 2
  paired$level <- paired$level - mean(paired$level)
  paired <- paired[-seq(5, nrow(paired), by = 11), ]
  keep <- paste(d$subject, d$time) %in% paste(paired$subject, paired$time)
  paired$level <- paired$level - mean(paired$level)
  for (slope in c(FALSE, TRUE)) {
    formula <- if (slope) difference ~ level + (1 | subject) else difference ~ 1 + (1 | subject)
    ref <- lme4::lmer(formula, paired, REML = TRUE)
    vc <- as.data.frame(lme4::VarCorr(ref))
    fit <- ba_rm(d[keep, ], "y", "subject", "method", "time", ar = "none", mode = 2,
                 include_slope = slope, max_iter = 1000L, tol = 1e-10)
    bias <- unname(lme4::fixef(ref)[1L])
    expect_equal(c(fit$sigma2_subject, fit$sigma2_resid), vc$vcov, tolerance = 2e-5)
    expect_equal(fit$mean.diffs, bias, tolerance = 2e-5)
    expect_equal(unname(fit$lines), bias + c(-1.96, 0, 1.96) * sqrt(sum(vc$vcov)),
                 tolerance = 2e-5)
    if (slope) expect_equal(fit$beta_slope, unname(lme4::fixef(ref)[2L]), tolerance = 2e-5)
  }
})

test_that("grouped AR(1) REML with a fixed correlation equals the likelihood maximum", {
  # Restricted likelihood written from the definition. A missed visit ends an
  # AR(1) run, and residuals in different runs are uncorrelated.
  set.seed(42)
  rho <- 0.5
  d <- expand.grid(t = 1:5, m = c("A", "B"), id = 1:30)
  subject <- rnorm(30)
  by_method <- matrix(rnorm(60, sd = 0.6), 30)
  by_time <- matrix(rnorm(150, sd = 0.4), 30)
  noise <- sapply(1:60, function(k) as.numeric(stats::arima.sim(list(ar = rho), 5)))
  d$y <- subject[d$id] + by_method[cbind(d$id, as.integer(d$m))] +
    by_time[cbind(d$id, d$t)] + 0.3 * (d$m == "B") + c(noise) * sqrt(1 - rho^2)
  # Twenty four subjects share one layout and six miss a visit.
  d <- d[!((d$id %in% 1:4 & d$t == 3) | (d$id %in% 5:6 & d$t == 2 & d$m == "A")), ]
  d$tf <- factor(d$t)

  correlation <- function(time, method) {
    out <- diag(length(time))
    for (a in seq_along(time)) for (b in seq_along(time)) {
      if (a == b || method[a] != method[b]) next
      same <- which(method == method[a])
      same <- same[order(time[same])]
      run <- cumsum(c(1, diff(time[same]) != 1))
      ra <- match(a, same)
      rb <- match(b, same)
      if (run[ra] == run[rb]) out[a, b] <- rho^abs(ra - rb)
    }
    out
  }
  X <- stats::model.matrix(~ m + tf, d)
  parts <- lapply(split(seq_len(nrow(d)), d$id), function(r) {
    list(J = matrix(1, length(r), length(r)), M = outer(d$m[r], d$m[r], "=="),
         T = outer(d$t[r], d$t[r], "=="), C = correlation(d$t[r], d$m[r]),
         X = X[r, , drop = FALSE], y = d$y[r])
  })
  loglik <- function(theta) {
    v <- exp(theta)
    logdet <- 0
    XVX <- 0
    XVy <- 0
    inverse <- vector("list", length(parts))
    for (i in seq_along(parts)) {
      p <- parts[[i]]
      root <- chol(v[1] * p$J + v[2] * p$M + v[3] * p$T + v[4] * p$C)
      logdet <- logdet + 2 * sum(log(diag(root)))
      inverse[[i]] <- chol2inv(root)
      XVX <- XVX + crossprod(p$X, inverse[[i]] %*% p$X)
      XVy <- XVy + crossprod(p$X, inverse[[i]] %*% p$y)
    }
    beta <- solve(XVX, XVy)
    quadratic <- sum(vapply(seq_along(parts), function(i) {
      r <- parts[[i]]$y - parts[[i]]$X %*% beta
      sum(r * (inverse[[i]] %*% r))
    }, numeric(1)))
    -0.5 * (logdet + as.numeric(determinant(XVX)$modulus) + quadratic)
  }
  best <- stats::optim(rep(0, 4), function(theta) -loglik(theta), method = "BFGS",
                       control = list(reltol = 1e-14, maxit = 1000))
  fit <- function(threads) {
    ccc_rm_reml(d, "y", "id", "m", "tf", ar = "ar1", ar_rho = rho, vc_select = "none",
                include_subj_method = TRUE, include_subj_time = TRUE, ci = FALSE,
                max_iter = 2000, tol = 1e-12, n_threads = threads)
  }
  one <- fit(1)
  components <- vapply(c("sigma2_subject", "sigma2_subject_method", "sigma2_subject_time",
                         "sigma2_error"), function(a) attr(one, a)[1, 2], numeric(1))
  expect_equal(unname(components), exp(best$par), tolerance = 1e-6)
  expect_equal(loglik(log(components)), -best$value, tolerance = 1e-9)
  expect_equal(fit(2), one, tolerance = 1e-12)
})
