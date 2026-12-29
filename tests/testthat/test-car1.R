car1_test_correlation <- function(times, rate) {
  exp(-rate * abs(outer(times, times, "-")))
}

car1_test_panel <- function() {
  set.seed(130)
  data <- expand.grid(id = 1:55, visit = c("a", "b", "c", "d"), method = c("A", "B"))
  step <- c(0, 0.8, 2.4, 5)
  data$minutes <- step[as.integer(data$visit)] * (0.7 + data$id / 100)
  data$value <- 0
  for (rows in split(seq_len(nrow(data)), data$id)) {
    visit <- data$visit[rows]
    method <- data$method[rows]
    C <- car1_test_correlation(data$minutes[rows], 0.5) * outer(method, method, "==")
    V <- 1 + 0.35 * outer(method, method, "==") + 0.6 * outer(visit, visit, "==") + 1.2 * C
    data$value[rows] <- as.integer(visit) / 3 + (method == "B") * step[as.integer(visit)] / 5 +
      drop(t(chol(V)) %*% rnorm(length(rows)))
  }
  data
}

car1_test_dense <- function(X, y, subjects, covariance) {
  pieces <- lapply(split(seq_along(y), subjects), function(rows) {
    root <- chol(covariance(rows))
    list(Xy = forwardsolve(t(root), cbind(X[rows, , drop = FALSE], y[rows])),
         logdet = 2 * sum(log(diag(root))))
  })
  Z <- do.call(rbind, lapply(pieces, "[[", "Xy"))
  p <- ncol(X)
  A <- Z[, seq_len(p), drop = FALSE]
  b <- qr.coef(qr(A), Z[, p + 1L])
  quad <- sum((Z[, p + 1L] - drop(A %*% b))^2)
  logdet <- sum(vapply(pieces, "[[", numeric(1), "logdet"))
  list(beta = unname(b), quadratic = quad, logdet = logdet, varFix = solve(crossprod(A)),
       loglik = -0.5 * ((length(y) - p) * log(2 * pi) + logdet + quad +
                          as.numeric(determinant(crossprod(A), logarithm = TRUE)$modulus)))
}

test_that("continuous-time innovations match dense irregular and discrete-grid correlations", {
  times <- c(0, 1, 4)
  C <- car1_test_correlation(times, log(2))
  expect_equal(C[upper.tri(C)], c(1 / 2, 1 / 16, 1 / 8))
  expect_equal(mean(C[c(1, 3), c(1, 3)]), 17 / 32)
  for (times in list(3, times, c(0, 1e-6, 1, 1e4), seq(0, by = 2, length.out = 8))) {
    X <- cbind(1, seq_along(times), cos(times))
    C <- car1_test_correlation(times, log(2))
    native <- mc_car1_whiten_cpp(X, times, log(2))
    expect_equal(crossprod(native$values), crossprod(X, solve(C, X)), tolerance = 1e-8)
    expect_equal(native$logdet, 2 * sum(log(diag(chol(C)))), tolerance = 1e-8)
  }
  expect_equal(C, (1 / 4)^abs(outer(seq_along(times), seq_along(times), "-")))
  long_gap <- matrix(c(1e22, 1), ncol = 1)
  expect_equal(mc_car1_whiten_cpp(long_gap, c(0, 1e4), 1)$values, long_gap)
  expect_error(mc_car1_whiten_cpp(matrix(1, 2), c(2, 2), 1), "increase")
})

test_that("continuous-time joint likelihood matches an independently optimized dense REML model", {
  d <- car1_test_panel()
  X <- model.matrix(~ method * visit, d)
  group <- cbind(1L, as.integer(d$method), as.integer(d$visit))
  cov <- function(rows, v, rate) {
    M <- outer(d$method[rows], d$method[rows], "==")
    G <- outer(d$visit[rows], d$visit[rows], "==")
    v[1] + v[2] * M + v[3] * G + v[4] * M * car1_test_correlation(d$minutes[rows], rate)
  }
  cache <- mc_car1_cache_cpp(X, d$value, d$id, group[, 2], d$minutes, group)
  for (rate in c(0.21, 0.5, 1.5)) {
    ratios <- c(0.3, 0.6, 0.8)
    native <- mc_car1_profile_cpp(cache, ratios, rate)
    dense <- car1_test_dense(X, d$value, d$id, function(rows) {
      cov(rows, c(ratios, 1) * native$sigma2_error, rate)
    })
    expect_equal(as.numeric(native$beta), dense$beta, tolerance = 1e-10)
    expect_equal(native$varFix, dense$varFix, tolerance = 1e-10, ignore_attr = "dimnames")
    expect_equal(native$quadratic, dense$quadratic)
    expect_equal(native$logdet, dense$logdet)
    expect_equal(native$loglik, dense$loglik)
  }
  native <- .mc_car1_blocks(X, d$value, d$id, group[, 2], d$minutes, group,
                            NA_real_, 200L, 1e-6, inference = TRUE)
  dense <- optim(log(c(1, 0.35, 0.6, 1.2, 0.5)), function(theta) {
    params <- exp(theta)
    -car1_test_dense(X, d$value, d$id, function(rows) {
      cov(rows, params[1:4], params[5])
    })$loglik
  }, method = "BFGS", control = list(reltol = 1e-11))
  expect_equal(native$car1$status, "ok")
  expect_equal(native$car1$criterion, "Gaussian REML")
  expect_equal(native$loglik, -dense$value, tolerance = 1e-7)
  expect_equal(c(native$variances, native$decay), exp(dense$par), tolerance = 2e-3)
  rate <- native$decay
  eps <- 1e-5
  rows <- which(d$id == 1)
  series <- d$method[rows]
  elapsed <- d$minutes[rows]
  marginal <- function(log_rate) {
    car1_test_correlation(elapsed, exp(log_rate)) * outer(series, series, "==")
  }
  expect_equal(.mc_car1_correlation(series, elapsed, rate, derivative = TRUE),
               (marginal(log(rate) + eps) - marginal(log(rate) - eps)) / (2 * eps))
  expect_true(native$inference$decay_identifiable)
})

test_that("continuous-time profiling is invariant to a large fitted response shift", {
  id <- rep(1:8, each = 4)
  elapsed <- rep(c(0, 1, 2.5, 5), 8)
  y <- sin(seq_along(id))
  groups <- matrix(1L, length(id), 1)
  for (X in list(matrix(1, length(id), 1), matrix(1 + elapsed, ncol = 1))) {
    profile <- function(response) {
      cache <- mc_car1_cache_cpp(X, response, id, rep(1L, length(id)), elapsed, groups)
      mc_car1_profile_cpp(cache, 0.4, 0.5)
    }
    reference <- profile(y)
    shifted <- profile(y + 1e8 * X[, 1])
    expect_lt(abs(drop(shifted$beta - reference$beta) - 1e8), 2e-7)
    for (component in c("sigma2_error", "varFix", "logdet", "loglik")) {
      expect_equal(shifted[[component]], reference[[component]], tolerance = 1e-7)
    }
  }
})

test_that("joint CAR(1) agreement projects actual observed times and planned times", {
  d <- car1_test_panel()
  d <- subset(d, !(id <= 8 & method == "B" & visit == "a"))
  plan <- list(
    same = list(visits = list(A = c("a", "b"), B = c("a", "b")),
                elapsed = list(A = c(0, 1), B = c(0, 1))),
    overlap = list(visits = list(A = c("a", "b"), B = c("b", "c")),
                   elapsed = list(A = c(0, 1), B = c(1, 4)), weights = list(B = c(1, 3))),
    disjoint = list(visits = list(A = c("a", "b"), B = c("c", "d")),
                    elapsed = list(A = c(0, 1), B = c(4, 7)))
  )
  run <- function(data, rate = 0.5, planned = plan, ci = FALSE) {
    agreement_rm_avg(data, "value", "id", "method", "visit",
                     schedule = c("available", "matched", "planned"), planned = planned,
                     ar = "car1", elapsed = "minutes", decay = rate, interaction = TRUE, ci = ci)
  }
  result <- run(d, ci = TRUE)
  expect_s3_class(result, "agreement_rm_avg")
  expect_s3_class(summary(result), "summary.agreement_rm_avg")
  expect_s3_class(plot(result), "ggplot")
  expect_s3_class(plot(result, type = "ccc"), "ggplot")
  expect_equal(result$fit$residual_model, "car1")
  expect_equal(result$fit$car1$inference, "available")
  expect_true(all(is.finite(confint(result)$se)))
  expect_equal(tidy(result), estimate(result))
  v <- result$fit$variance_components
  calc <- function(a, b, ua, ub, wa, wb) {
    methods <- rep(c("A", "B"), c(length(a), length(b)))
    visits <- c(a, b)
    M <- outer(methods, methods, "==")
    G <- outer(visits, visits, "==")
    V <- v[1] + v[2] * M + v[3] * G +
      v[4] * M * car1_test_correlation(c(ua, ub), 0.5)
    Z <- model.matrix(~ method * visit, data.frame(
      method = factor(methods, levels(d$method)), visit = factor(visits, levels(d$visit))))
    W <- cbind(c(wa, rep(0, length(b))), c(rep(0, length(a)), wb))
    list(means = drop(crossprod(W, Z %*% result$fit$coefficients)),
         covariance = crossprod(W, V %*% W))
  }
  for (i in seq_along(plan)) {
    p <- plan[[i]]
    a <- p$visits$A
    b <- p$visits$B
    direct <- calc(a, b, p$elapsed$A, p$elapsed$B, c(0.5, 0.5),
                   if (i == 2) c(0.25, 0.75) else c(0.5, 0.5))
    V <- direct$covariance
    bias <- -diff(direct$means)
    row <- result$estimates[result$estimates$scenario %in% names(plan)[i], ]
    expect_equal(row$estimate, 2 * V[1, 2] / (sum(diag(V)) + bias^2))
    expect_equal(c(row$lower_limit, row$upper_limit),
                 bias + qnorm(c(0.025, 0.975)) * sqrt(sum(diag(V)) - 2 * V[1, 2]))
  }
  for (kind in c("available", "matched")) {
    s <- result$schedules[[kind]]
    row <- result$estimates[result$estimates$schedule == kind, ]
    expect_equal(nrow(s), 55L)
    for (i in seq_len(nrow(s))) {
      a <- s$visits1[[i]]
      b <- s$visits2[[i]]
      direct <- calc(a, b, s$elapsed1[[i]], s$elapsed2[[i]],
                     rep(1 / length(a), length(a)), rep(1 / length(b), length(b)))
      expect_equal(s$covariance[i], direct$covariance[1, 2])
      expect_equal(s$variance1[i], direct$covariance[1, 1])
      expect_equal(s$variance2[i], direct$covariance[2, 2])
    }
    mixture <- function(q) weighted.mean(pnorm(q, s$bias, sqrt(s$difference_variance)), s$weight)
    expect_equal(c(mixture(row$lower_limit), mixture(row$upper_limit)), c(0.025, 0.975))
  }
  reordered <- d[sample(nrow(d)), ]
  expect_equal(estimate(run(reordered)), estimate(result), tolerance = 1e-6)
  reversed <- estimate(run(transform(d, method = factor(method, c("B", "A")))))
  expect_equal(reversed$estimate, result$estimates$estimate, tolerance = 1e-6)
  expect_equal(reversed$bias, -result$estimates$bias, tolerance = 1e-6)
  expect_equal(reversed$lower_limit, -result$estimates$upper_limit, tolerance = 1e-6)
  expect_equal(reversed$upper_limit, -result$estimates$lower_limit, tolerance = 1e-6)
  shifted <- d
  shifted$minutes <- shifted$minutes + shifted$id * 15 + (shifted$method == "B") * 80
  expect_equal(estimate(run(shifted)), estimate(result), tolerance = 1e-6)
  converted <- d
  converted$minutes <- 60 * converted$minutes
  seconds <- lapply(plan, function(p) {
    p$elapsed <- lapply(p$elapsed, "*", 60)
    p
  })
  expect_equal(estimate(run(converted, 0.5 / 60, seconds)), estimate(result), tolerance = 1e-6)
  expect_error(run(d, planned = list(same = list(visits = plan$same$visits))), "elapsed")
  common_times <- transform(d, minutes = c(0, 0.8, 2.4, 5)[as.integer(visit)] + (method == "B"))
  inferred <- run(common_times, planned = list(same = list(visits = plan$same$visits)))
  expect_equal(inferred$planned$elapsed1[[1]], c(0, 0.8))
  expect_equal(inferred$planned$elapsed2[[1]], c(1, 1.8))
  estimated <- run(d, NA_real_, ci = TRUE)
  expect_true(estimated$fit$car1$decay_estimated)
  expect_true(all(is.finite(confint(estimated)$se)))

  X <- model.matrix(~ method * visit, d)
  beta <- estimated$fit$coefficients
  v <- estimated$fit$variance_components
  rate <- estimated$fit$car1$decay
  p <- ncol(X)
  parameters <- c(beta, v, log(rate))
  V <- matrix(0, nrow(d), nrow(d))
  basis <- replicate(5, V, simplify = FALSE)
  for (rows in split(seq_len(nrow(d)), d$id)) {
    M <- outer(d$method[rows], d$method[rows], "==")
    G <- outer(d$visit[rows], d$visit[rows], "==")
    lag <- abs(outer(d$minutes[rows], d$minutes[rows], "-")) * rate
    C <- M * exp(-lag)
    V[rows, rows] <- v[1] + v[2] * M + v[3] * G + v[4] * C
    blocks <- list(matrix(1, length(rows), length(rows)), M, G, C, -v[4] * lag * C)
    for (i in seq_along(basis)) basis[[i]][rows, rows] <- blocks[[i]]
  }
  VinvX <- solve(V, X)
  p_cov <- crossprod(X, VinvX)
  P <- solve(V) - VinvX %*% solve(p_cov, t(VinvX))
  PB <- lapply(basis, function(B) P %*% B)
  information <- outer(seq_along(basis), seq_along(basis), Vectorize(function(i, j) {
    sum(PB[[i]] * t(PB[[j]])) / 2
  }))
  parameter_cov <- matrix(0, p + 5, p + 5)
  parameter_cov[seq_len(p), seq_len(p)] <- solve(p_cov)
  parameter_cov[p + 1:5, p + 1:5] <- solve(information)
  target <- function(theta) {
    # Build all four target rows even though subject 1 is missing one device reading.
    design <- model.matrix(~ method * visit, expand.grid(
      visit = factor(c("a", "b"), levels(d$visit)), method = levels(d$method)))
    b <- -diff(colMeans(matrix(design %*% theta[seq_len(p)], 2)))
    v <- theta[p + 1:4]
    residual <- mean(car1_test_correlation(c(0, 1), exp(theta[p + 5])))
    marginal <- v[1] + v[2] + v[3] / 2 + v[4] * residual
    shared <- v[1] + v[3] / 2
    c(2 * shared / (2 * marginal + b^2),
      b + qnorm(c(0.025, 0.975)) * sqrt(2 * (marginal - shared)))
  }
  gradient <- vapply(seq_along(parameters), function(i) {
    h <- numeric(length(parameters))
    h[i] <- 1e-5
    (target(parameters + h) - target(parameters - h)) / (2e-5)
  }, numeric(3))
  derived <- gradient %*% parameter_cov %*% t(gradient)
  expect_equal(ci(estimated)$vcov[7:9, 7:9], derived, tolerance = 1e-7, ignore_attr = "dimnames")
})

test_that("single visits use marginal reading variances and BA uses elapsed pair times", {
  d <- car1_test_panel()
  visit <- agreement_rm_visit(d, "value", "id", "method", "visit", visits = "b",
                              ar = "car1", elapsed = "minutes", decay = 0.5)
  expect_s3_class(summary(visit), "summary.agreement_rm_visit")
  expect_s3_class(plot(visit), "ggplot")
  v <- visit$fit$variance_components
  b <- visit$estimates$bias
  expect_equal(visit$estimates$estimate, unname(2 * (v[1] + v[3]) / (2 * sum(v) + b^2)))
  expect_equal(c(visit$estimates$lower_limit, visit$estimates$upper_limit),
               unname(b + qnorm(c(0.025, 0.975)) * sqrt(2 * (v[2] + v[4]))))
  limits <- function(data, ...) {
    ba_rm(data, "value", "id", "method", "visit", ar = "car1", decay = 0.5,
          mode = 2, ...)
  }
  ba <- limits(d, elapsed = "minutes")
  expect_equal(ba$residual_model, "car1")
  expect_s3_class(summary(ba), "summary.ba_repeated")
  expect_s3_class(plot(ba), "ggplot")
  A <- subset(d, method == "A")
  B <- subset(d, method == "B")
  dif <- B$value - A$value
  X <- matrix(1, nrow(A))
  dense <- optim(log(c(0.7, 2.4)), function(theta) {
    variance <- exp(theta)
    -car1_test_dense(X, dif, A$id, function(rows) {
      variance[1] + variance[2] * car1_test_correlation(A$minutes[rows], 0.5)
    })$loglik
  }, method = "BFGS", control = list(reltol = 1e-11))
  expect_equal(ba$car1$logLik, -dense$value, tolerance = 1e-7)
  expect_equal(c(ba$sigma2_subject, ba$sigma2_resid), exp(dense$par), tolerance = 1e-3)
  expect_true(all(is.finite(unlist(confint(ba)[-(1:2)]))))
  shifted <- d
  shifted$value <- shifted$value + 2 * (shifted$method == "B")
  shifted <- limits(shifted, elapsed = "minutes")
  expect_equal(shifted$mean.diffs - ba$mean.diffs, 2, tolerance = 1e-6)
  expect_equal(shifted$lower.limit - ba$lower.limit, 2, tolerance = 1e-6)
  expect_equal(shifted$upper.limit - ba$upper.limit, 2, tolerance = 1e-6)
  differ <- transform(d, reading_time = minutes + as.integer(method) / 10)
  expect_error(limits(differ, elapsed = "reading_time"), "pair_elapsed")
  expect_equal(limits(differ, elapsed = "reading_time", pair_elapsed = "minutes"), ba)
  expect_equal(limits(d[sample(nrow(d)), ], elapsed = "minutes")$mean.diffs, ba$mean.diffs, tolerance = 1e-6)
  estimated_ba <- ba_rm(d, "value", "id", "method", "visit", ar = "car1",
                        elapsed = "minutes", include_slope = TRUE)
  expect_true(estimated_ba$car1$decay_estimated)
  expect_true(is.finite(estimated_ba$beta_slope))
  expect_s3_class(estimated_ba, "ba_repeated")
  same_time <- transform(d, minutes = 1)
  expect_error(limits(same_time, elapsed = "minutes"), "distinct")
  expect_error(agreement_rm_avg(same_time, "value", "id", "method", "visit",
                               ar = "car1", elapsed = "minutes", decay = 0.5), "distinct")
  expect_error(agreement_rm_visit(subset(d, visit == "a"), "value", "id", "method", "visit",
                                 ar = "car1", elapsed = "minutes"), "no within-series gaps")

  # At a common parameter vector, the difference projection cancels subject and visit effects.
  u <- c(0, 1, 4)
  C <- car1_test_correlation(u, 0.5)
  diagonal <- v[1] + v[2] + v[3] * diag(3) + v[4] * C
  off_diagonal <- v[1] + v[3] * diag(3)
  difference <- cbind(-diag(3), diag(3))
  joint <- rbind(cbind(diagonal, off_diagonal), cbind(off_diagonal, diagonal))
  expect_equal(difference %*% joint %*% t(difference), 2 * v[2] + 2 * v[4] * C)
})

test_that("continuous-time CCC retains the repeated CCC interfaces", {
  d <- car1_test_panel()
  run <- function(data, rate, ci = FALSE, ...) {
    ccc_rm_reml(data, "value", "id", "method", "visit", ar = "car1", elapsed = "minutes",
                decay = rate, ci = ci, interaction = TRUE, ...)
  }
  ref <- run(d, 0.5)
  expect_s3_class(ref, "ccc_rm_reml")
  expect_identical(attr(ref, "residual_model"), "car1")
  expect_true(is.finite(estimate(ref)[1, 2]))
  expect_equal(attr(ref, "decay")[1, 2], 0.5)
  component <- function(name) attr(ref, name)[1, 2]
  residual_factor <- mean(vapply(split(d$minutes, list(d$id, d$method)), function(u) {
    mean(car1_test_correlation(u, 0.5))
  }, 0.0))
  shared <- component("sigma2_subject") + component("sigma2_subject_time") / 4
  expected <- shared / (shared + component("sigma2_subject_method") +
                          component("SB") + residual_factor * component("sigma2_error"))
  expect_equal(as.numeric(estimate(ref)[1, 2]), expected)
  expect_equal(estimate(run(transform(d, minutes = 60 * minutes), 0.5 / 60)),
               estimate(ref), tolerance = 1e-6, ignore_attr = TRUE)
  inferred <- run(d, NA_real_, ci = TRUE)
  expect_s3_class(inferred, "ccc_rm_reml")
  expect_true(all(is.finite(c(inferred$lwr.ci[1, 2], inferred$upr.ci[1, 2]))))
  expect_error(run(d, 0.5, ar_rho = 0.5), "discrete")
  seconds <- transform(d, minutes = 60 * minutes)
  scaled <- run(seconds, NA_real_, ci = TRUE)
  expect_equal(attr(scaled, "decay") * 60, attr(inferred, "decay"), tolerance = 1e-6)
})

test_that("continuous-time fits distinguish known decay from unidentified decay", {
  d <- car1_test_panel()
  # With one observation per method, a common visit still identifies a
  # single-visit comparison at a fixed decay.
  one <- subset(d, visit == "a")
  visit <- agreement_rm_visit(one, "value", "id", "method", "visit",
                              ar = "car1", elapsed = "minutes", decay = 0.5)
  expect_true(is.finite(visit$estimates$estimate))
  expect_error(ba_rm(one, "value", "id", "method", "visit",
                     ar = "car1", elapsed = "minutes"), "no within-series gaps")
  two <- transform(subset(d, visit %in% c("a", "b")), minutes = as.integer(visit))
  # Every subject has the same two-by-two covariance. Its diagonal and
  # off-diagonal supply only two independent moments for three parameters.
  expect_warning(
    weak <- ba_rm(two, "value", "id", "method", "visit", ar = "car1", elapsed = "minutes"),
    "weak_decay_identification"
  )
  expect_equal(weak$car1$inference, "unavailable")
  expect_true(all(is.finite(c(weak$lower.limit, weak$upper.limit))))
  expect_error(suppressWarnings(ba_rm(d, "value", "id", "method", "visit",
                     ar = "car1", elapsed = "minutes", use_ar1 = TRUE)), "conflicts")
})
