rm_avg_panel <- function() {
  set.seed(44)
  panel <- expand.grid(id = 1:32, visit = 1:4, method = c("A", "B"))
  panel$method <- factor(panel$method, levels = c("A", "B"))
  subject <- rnorm(32, sd = 2)
  subject_method <- matrix(rnorm(64, sd = 0.6), ncol = 2)
  subject_visit <- matrix(rnorm(128, sd = 0.8), ncol = 4)
  panel$y <- subject[panel$id] + panel$visit +
    (panel$method == "B") * c(1, -2, 2, 5)[panel$visit] +
    subject_method[cbind(panel$id, as.integer(panel$method))] +
    subject_visit[cbind(panel$id, panel$visit)] + rnorm(nrow(panel), sd = 0.5)
  panel
}

rm_avg_agreement <- function(panel, ...) {
  agreement_rm_avg(panel, "y", "id", "method", "visit", interaction = TRUE, ...)
}

test_that("a single matched schedule gives Lin CCC and Gaussian limits", {
  panel <- rm_avg_panel()
  result <- rm_avg_agreement(panel, schedule = c("available", "matched"), loa_level = 0.9)
  estimates <- tidy(result)
  columns <- setdiff(names(estimates), "schedule")
  expect_equal(as.list(estimates[1L, columns]), as.list(estimates[2L, columns]))

  moments <- result$schedules$matched
  expect_equal(nrow(moments), 1L)
  expect_equal(moments$weight, 1)
  expect_equal(moments$visits1[[1L]], as.character(1:4))
  v <- unname(result$fit$variance_components)
  marginal <- v[1L] + v[2L] + (v[3L] + v[4L]) / 4
  covariance <- v[1L] + v[3L] / 4
  bias <- with(panel, mean(y[method == "A"]) - mean(y[method == "B"]))
  expect_equal(estimates$bias[1L], bias)
  expect_equal(estimates$estimate[1L], 2 * covariance / (2 * marginal + bias^2))
  expect_equal(c(estimates$lower_limit[1L], estimates$upper_limit[1L]),
               qnorm(c(0.05, 0.95), bias, sqrt(2 * (marginal - covariance))))
})

test_that("both policies use one fit and agree with dense projection and mixture inversion", {
  panel <- subset(rm_avg_panel(),
                  !(id <= 8 & method == "B" & visit >= 3) &
                  !(id >= 9 & id <= 16 & method == "A" & visit != 2) &
                  !(id >= 9 & id <= 16 & method == "B" & visit == 2) &
                  !(id >= 17 & id <= 22 & method == "B" & visit == 2) &
                  !(id == 32 & (method == "B" | visit != 1)))
  result <- rm_avg_agreement(panel, schedule = c("available", "matched"))
  available <- rm_avg_agreement(panel)
  matched <- rm_avg_agreement(panel, schedule = "matched")
  expect_identical(result$fit, available$fit)
  expect_identical(result$fit, matched$fit)
  expect_equal(result$fit$n_obs, nrow(panel))
  expect_equal(result$fit$n_subjects, 32L)
  expect_equal(result$estimates$n_subjects, c(31, 23))
  expect_equal(result$estimates$n_obs, c(nrow(panel) - 1, 2 * (8 * 2 + 6 * 3 + 9 * 4)))

  legacy <- ccc_rm_reml(panel, "y", "id", "method", "visit", interaction = TRUE)
  fields <- names(result$fit$variance_components)
  v <- vapply(fields, function(field) attr(legacy, field)[1L, 2L], numeric(1L))
  expect_identical(v, result$fit$variance_components)

  # Independent dense block covariance and normal equations, as in the
  # manuscript audit. Build the schedules from the panel itself.
  by_id <- split(seq_len(nrow(panel)), panel$id)
  design <- model.matrix(~ method * factor(visit), panel)
  covariance <- lapply(by_id, function(rows) {
    v[1L] + v[2L] * outer(panel$method[rows], panel$method[rows], `==`) +
      v[3L] * outer(panel$visit[rows], panel$visit[rows], `==`) + v[4L] * diag(length(rows))
  })
  terms <- Map(function(rows, V) {
    X <- design[rows, , drop = FALSE]
    crossprod(X, solve(V, cbind(X, panel$y[rows])))
  }, by_id, covariance)
  normal <- Reduce(`+`, terms)
  p <- ncol(design)
  fitted <- drop(design %*% solve(normal[, seq_len(p)], normal[, p + 1L]))
  for (policy in c("available", "matched")) {
    moments <- Map(function(rows, V) {
      a <- panel$method[rows] == "A"
      visit <- panel$visit[rows]
      if (policy == "matched") {
        shared <- visit %in% intersect(visit[a], visit[!a])
        W <- cbind(a & shared, !a & shared)
      } else {
        W <- cbind(a, !a)
      }
      n <- colSums(W)
      if (any(n == 0)) return(NULL)
      W <- sweep(W, 2L, n, "/")
      b <- -diff(drop(crossprod(W, fitted[rows])))
      S <- crossprod(W, V %*% W)
      c(bias = b, covariance = S[1L, 2L], denominator = sum(diag(S)) + b^2,
        sd = sqrt(sum(diag(S)) - 2 * S[1L, 2L]))
    }, by_id, covariance)
    moments <- do.call(rbind, moments)
    cdf <- function(x) mean(pnorm(x, moments[, "bias"], moments[, "sd"]))
    limits <- vapply(c(0.025, 0.975), function(p) {
      uniroot(function(x) cdf(x) - p, c(-50, 50), tol = 1e-11)$root
    }, numeric(1L))
    actual <- subset(tidy(result), schedule == policy)
    expect_equal(actual$estimate, 2 * sum(moments[, "covariance"]) / sum(moments[, "denominator"]))
    expect_equal(actual$bias, mean(moments[, "bias"]))
    expect_equal(c(actual$lower_limit, actual$upper_limit), limits)
    expect_equal(sum(result$schedules[[policy]]$weight), 1)
  }

  swapped <- tidy(rm_avg_agreement(transform(panel, method = relevel(method, "B")),
                                  schedule = c("available", "matched")))
  forward <- tidy(result)
  expect_identical(swapped$item1, forward$item2)
  expect_equal(swapped$estimate, forward$estimate)
  expect_equal(swapped$bias, -forward$bias)
  expect_equal(swapped$lower_limit, -forward$upper_limit)
  expect_equal(swapped$upper_limit, -forward$lower_limit)
  expect_gt(abs(mean(c(forward$lower_limit[1L], forward$upper_limit[1L])) - forward$bias[1L]),
            0.001)
})

test_that("disjoint visits can identify the target without separating visit and error effects", {
  panel <- subset(rm_avg_panel(), (visit <= 2 & method == "A") | (visit >= 3 & method == "B"))
  fit <- rm_avg_agreement(panel)
  moments <- fit$schedules$available
  v <- unname(fit$fit$variance_components)
  expect_equal(moments$visits1[[1L]], c("1", "2"))
  expect_equal(moments$visits2[[1L]], c("3", "4"))
  expect_equal(moments$covariance, v[1L])
  expect_equal(moments$variance1, v[1L] + v[2L] + (v[3L] + v[4L]) / 2)
  expect_equal(tidy(fit)$n_subjects, 32)
  expect_error(rm_avg_agreement(panel, schedule = "matched"), "No subject has a shared visit")
})

test_that("invalid keys and non-estimable comparisons fail with specific diagnostics", {
  panel <- rm_avg_panel()
  expect_error(rm_avg_agreement(rbind(panel, panel[1L, ])), "duplicate subject-method-visit")
  expect_error(rm_avg_agreement(subset(panel, method == "A")), "exactly two observed methods")
  one_method_per_subject <- subset(panel, (id <= 16 & method == "A") |
                                    (id > 16 & method == "B"))
  expect_error(rm_avg_agreement(one_method_per_subject), "No subject has readings from both")
  expect_error(rm_avg_agreement(subset(panel, id == 1)), "no residual degrees of freedom")
  one_subject_per_visit <- subset(panel, id == visit)
  expect_error(
    agreement_rm_avg(one_subject_per_visit, "y", "id", "method", "visit"),
    "schedule covariance is not identifiable"
  )
})

test_that("agreement dispatch preserves oriented estimates and distinguishes LoA from CI", {
  panel <- rm_avg_panel()
  fit <- rm_avg_agreement(panel)
  expect_identical(class(fit), c("agreement_rm_avg", "list"))
  expect_identical(estimate(fit), tidy(fit))
  expect_identical(getS3method("estimate", class(fit)[1L]), getS3method("tidy", class(fit)[1L]))
  sm <- summary(fit)
  expect_identical(class(sm), c("summary.agreement_rm_avg", "summary.matrixCorr", "data.frame"))
  expect_identical(estimate(fit)$estimate, sm$estimate)
  expect_identical(sm$lower_limit, tidy(fit)$lower_limit)
  expect_output(print(fit, width = 150), "95% limits, method 1 minus method 2")
  expect_output(print(sm, width = 150), "upper_limit")
  expect_error(ci(fit), "No confidence intervals are available")
  expect_error(confint(fit), "does not contain confidence limits")
  expect_false(isS4(fit))

  legacy_ccc <- ccc_rm_reml(panel, "y", "id", "method", "visit")
  expect_identical(class(legacy_ccc), c("ccc_rm_reml", "matrixCorr_ccc", "ccc", "matrix"))
  expect_s3_class(summary(legacy_ccc), "summary.ccc_rm_reml")
  legacy_ba <- ba_rm(panel, "y", "id", "method", "visit")
  expect_identical(class(legacy_ba), c("ba_repeated", "list"))
  expect_s3_class(summary(legacy_ba), "summary.ba_repeated")
})

test_that("named planned averages share the observed fit and match dense projections", {
  panel <- subset(rm_avg_panel(), visit != 4 | (id <= 16 & method == "A") |
                                    (id > 16 & method == "B"))
  plans <- list(
    common = list(visits = list(A = c(1, 4), B = c(1, 4))),
    weighted = list(visits = list(B = c(3, 4), A = c(1, 2)),
                    weights = list(B = c("4" = 3, "3" = 1), A = c(3, 2)))
  )
  result <- rm_avg_agreement(panel, planned = plans)
  both <- rm_avg_agreement(panel, schedule = c("matched", "planned", "available"), planned = plans)
  observed <- rm_avg_agreement(panel, schedule = c("matched", "available"))
  expect_identical(result$fit, observed$fit)
  expect_identical(both$fit, result$fit)
  expect_identical(both$schedules, observed$schedules)
  expect_identical(tidy(both)$schedule, c("matched", "planned", "planned", "available"))
  expect_identical(tidy(result)$scenario, c("common", "weighted"))
  expect_true(all(is.na(tidy(result)$n_subjects)))
  expect_true(all(is.na(tidy(result)$n_obs)))
  expect_equal(result$planned$weights1, list(c(0.5, 0.5), c(0.6, 0.4)))
  expect_equal(result$planned$weights2, list(c(0.5, 0.5), c(0.25, 0.75)))

  # Build the target rows independently of the observed subject blocks.
  covariance <- function(method, visit, v) {
    v[1L] + v[2L] * outer(method, method, `==`) +
      v[3L] * outer(visit, visit, `==`) + v[4L] * diag(length(visit))
  }
  v <- unname(result$fit$variance_components)
  X <- model.matrix(~ method * factor(visit), panel)
  normal <- Reduce(`+`, lapply(split(seq_len(nrow(panel)), panel$id), function(i) {
    V <- covariance(panel$method[i], panel$visit[i], v)
    crossprod(X[i, ], solve(V, cbind(X[i, ], panel$y[i])))
  }))
  beta <- solve(normal[, seq_len(ncol(X))], normal[, ncol(normal)])
  for (i in 1:2) {
    moment <- result$planned[i, ]
    time <- c(moment$visits1[[1]], moment$visits2[[1]])
    method <- rep(c("A", "B"), each = 2L)
    new <- data.frame(method = factor(method), visit = factor(time, levels = 1:4))
    means <- model.matrix(~ method * visit, new) %*% beta
    W <- cbind(c(moment$weights1[[1]], 0, 0), c(0, 0, moment$weights2[[1]]))
    S <- crossprod(W, covariance(method, time, v) %*% W)
    b <- drop(crossprod(W[, 1L] - W[, 2L], means))
    sd <- sqrt(drop(crossprod(c(-1, 1), S %*% c(-1, 1))))
    expect_equal(moment$bias, b)
    expect_equal(tidy(result)$estimate[i], 2 * S[1, 2] / (sum(diag(S)) + b^2))
    expect_equal(c(tidy(result)$lower_limit[i], tidy(result)$upper_limit[i]),
                 qnorm(c(0.025, 0.975), b, sd))
  }
  swapped <- tidy(rm_avg_agreement(transform(panel, method = relevel(method, "B")), planned = plans))
  forward <- tidy(result)
  expect_identical(swapped$item1, forward$item2)
  expect_equal(swapped$estimate, forward$estimate)
  expect_equal(swapped$bias, -forward$bias)
  expect_equal(swapped$lower_limit, -forward$upper_limit)
  expect_equal(swapped$upper_limit, -forward$lower_limit)
})

test_that("matched single readings use the exact diagonal-kernel comparison", {
  panel <- subset(rm_avg_panel(), visit %in% 1:2)
  panel$y <- with(panel, y - ave(y, method, visit) + (method == "B") * c(-2, 2)[visit])
  visit_fit <- function(panel, ...) {
    agreement_rm_visit(panel, "y", "id", "method", "visit", interaction = TRUE, ...)
  }
  default <- visit_fit(panel)
  expect_equal(default$visits$weight, c(0.5, 0.5))
  expect_equal(default$visits$n_pairs, c(32, 32))
  expect_equal(default$visits$bias, c(2, -2))
  fit <- visit_fit(panel, visits = 1:2, weights = c("2" = 3, "1" = 1))
  expect_equal(fit$visits$weight, c(0.25, 0.75))
  expect_identical(fit$fit, default$fit)

  v <- unname(fit$fit$variance_components)
  K <- diag(c(0.25, 0.75))
  across <- v[1L] + v[3L] * diag(2)
  within <- across + v[2L] + v[4L] * diag(2)
  d <- c(2, -2)
  independent <- sum(diag(K %*% (2 * within))) + drop(crossprod(d, K %*% d))
  paired <- sum(diag(K %*% (2 * (within - across)))) + drop(crossprod(d, K %*% d))
  expect_equal(tidy(fit)$estimate, 1 - paired / independent)
  sd <- sqrt(2 * (v[2L] + v[4L]))
  limits <- vapply(c(0.025, 0.975), function(prob) {
    uniroot(function(x) sum(diag(K) * pnorm(x, d, sd)) - prob,
            c(-20, 20), tol = 1e-11)$root
  }, numeric(1L))
  expect_equal(tidy(fit)$bias, sum(diag(K) * d))
  expect_equal(c(tidy(fit)$lower_limit, tidy(fit)$upper_limit), limits)
  averaged <- rm_avg_agreement(panel, schedule = "matched")
  expect_equal(tidy(averaged)$bias, 0, tolerance = 1e-12)
  expect_equal(tidy(default)$bias, 0, tolerance = 1e-12)
  expect_gt(tidy(averaged)$estimate, tidy(default)$estimate)

  single <- tidy(visit_fit(panel, visits = 1))
  expect_equal(single$estimate, 2 * across[1, 1] / (2 * within[1, 1] + d[1]^2))
  expect_equal(c(single$lower_limit, single$upper_limit), qnorm(c(0.025, 0.975), d[1], sd))
  swapped <- tidy(visit_fit(transform(panel, method = relevel(method, "B")), weights = c(1, 3)))
  forward <- tidy(fit)
  expect_identical(swapped$item1, forward$item2)
  expect_equal(swapped$estimate, forward$estimate)
  expect_equal(swapped$bias, -forward$bias)
  expect_equal(swapped$lower_limit, -forward$upper_limit)
  expect_equal(swapped$upper_limit, -forward$lower_limit)
})

test_that("the exact Lin bias term gives 0.4 in the fixed-moment example", {
  fit <- list(active = 1:4, null = matrix(0, 4, 0), variances = c(1, 0, 0, 1),
              contrast = c(1, -1))
  moments <- matrixCorr:::.mc_rm_agreement_moments(1:2, c(1, 1), diag(2), fit, c(0, 1))
  out <- matrixCorr:::.mc_rm_agreement_estimates(as.data.frame(as.list(moments)), 1, 0.95, "visit")
  expect_equal(out$estimate, 0.4)
  expect_equal(out$bias, -1)
  expect_equal(c(out$lower_limit, out$upper_limit), qnorm(c(0.025, 0.975), -1, sqrt(2)))
})

test_that("explicit targets distinguish fixed and covariance identifiability", {
  panel <- subset(rm_avg_panel(), method == "A" | visit != 4)
  fit_visit <- function(data, ...) agreement_rm_visit(data, "y", "id", "method", "visit", ...)
  expect_identical(fit_visit(panel, interaction = TRUE)$visits$visit, as.character(1:3))
  expect_error(fit_visit(panel, visits = 4, interaction = TRUE), "mean difference.*not estimable")
  expect_equal(fit_visit(panel, visits = 4)$visits$n_pairs, 0L)

  weighted <- fit_visit(panel, visits = c(1, 4), weights = c(1, 0), interaction = TRUE)
  expect_equal(weighted$visits$weight, c(1, 0))
  expect_true(is.na(weighted$visits$bias[2L]))
  expect_identical(tidy(weighted), tidy(fit_visit(panel, visits = 1, interaction = TRUE)))

  plans <- list(new = list(visits = list(A = 1, B = c(1, 4))))
  expect_error(rm_avg_agreement(panel, planned = plans), "mean difference.*not estimable")
  plans$new$weights <- list(B = c(1, 0))
  expect_equal(rm_avg_agreement(panel, planned = plans)$planned$weights2[[1L]], c(1, 0))

  disjoint <- subset(rm_avg_panel(), (visit <= 2) == ((method == "A") == (id <= 16)))
  expect_no_error(rm_avg_agreement(disjoint))
  expect_no_error(rm_avg_agreement(disjoint, planned = list(
    new = list(visits = list(A = 1:2, B = 3:4))
  )))
  expect_error(rm_avg_agreement(disjoint, planned = list(
    new = list(visits = list(A = 1:2, B = 1:2))
  )), "covariance.*not identifiable")
  expect_error(fit_visit(disjoint), "No visit has jointly observed readings")
  expect_error(fit_visit(disjoint, visits = 1), "covariance.*not identifiable")
})

test_that("visit selection validates inputs and dispatches as a compact agreement result", {
  panel <- rm_avg_panel()
  fit_visit <- function(...) agreement_rm_visit(panel, "y", "id", "method", "visit", ...)
  expect_error(fit_visit(visits = c(1, 1)), "duplicate visit")
  expect_error(fit_visit(visits = 5), "unknown visit")
  expect_error(fit_visit(visits = 1:2, weights = c(0, 0)), "positive sum")
  expect_error(fit_visit(visits = 1:2, weights = c(1, Inf)), "finite")
  expect_error(fit_visit(visits = 1:2, weights = c(1, -1)), "non-negative")
  expect_error(fit_visit(visits = 1:2, weights = c("1" = 1, "3" = 1)), "names must match")
  expect_error(rm_avg_agreement(panel, planned = list(list(visits = list(A = 1, B = 1)))),
               "unique, non-empty names")
  expect_error(rm_avg_agreement(panel, planned = list(new = list(visits = list(A = 1, C = 1)))),
               "both method labels")
  expect_error(rm_avg_agreement(panel, planned = list(new = list(visits = list(A = 1, B = 5)))),
               "unknown visit")

  fit <- fit_visit()
  expect_identical(class(fit), c("agreement_rm_visit", "list"))
  expect_identical(estimate(fit), tidy(fit))
  expect_identical(getS3method("estimate", "agreement_rm_visit"),
                   getS3method("estimate", "agreement_rm_avg"))
  expect_identical(class(summary(fit)),
                   c("summary.agreement_rm_visit", "summary.matrixCorr", "data.frame"))
  expect_output(print(fit, width = 150), "Agreement between single readings at matched visits")
  expect_output(print(summary(fit), width = 150), "upper_limit")
  expect_error(ci(fit), "No confidence intervals are available")
  expect_error(confint(fit), "does not contain confidence limits")
  expect_false(isS4(fit))
})

test_that("the average plot uses the stored comparison order, endpoints, and CCC", {
  panel <- subset(rm_avg_panel(), !(id <= 8 & method == "B" & visit >= 3))
  panel$y <- panel$y + 30 * (panel$method == "A")
  fit <- rm_avg_agreement(
    panel, schedule = c("available", "matched", "planned"), loa_level = 0.9,
    planned = list("Early A, late B" = list(visits = list(A = 1:2, B = 3:4)))
  )
  estimates <- tidy(fit)
  p <- plot(fit, type = "summary")
  expect_s3_class(p, "ggplot")

  built <- ggplot2::ggplot_build(p)
  axes <- built$layout$panel_params[[1L]]
  expect_equal(rev(axes$y$get_labels()), c("Available visits", "Matched visits", "Early A, late B"))
  expect_equal(rev(axes$y.sec$get_labels()), sprintf("CCC %.3f", estimates$estimate))
  expect_equal(built$data[[1L]]$xintercept, 0)
  expect_true(all(estimates$lower_limit > 0))
  expect_lt(axes$x.range[1L], 0)
  expect_equal(built$data[[2L]]$x, estimates$lower_limit)
  expect_equal(built$data[[2L]]$xend, estimates$upper_limit)
  expect_equal(built$data[[3L]]$x, estimates$bias)
  expect_equal(built$data[[2L]]$y, c(3, 2, 1))
  expect_identical(p$labels$x, "Difference (A - B)")
  expect_identical(p$labels$subtitle, "90% limits of agreement")
})

test_that("the visit plot labels both single and weighted comparisons in method order", {
  panel <- transform(rm_avg_panel(), method = relevel(method, "B"))
  single <- agreement_rm_visit(panel, "y", "id", "method", "visit", visits = 2)
  weighted <- agreement_rm_visit(panel, "y", "id", "method", "visit",
                                 visits = 1:3, weights = c(1, 2, 0))
  expect_s3_class(plot(single, type = "summary"), "ggplot")
  p <- plot(weighted, title = "Reading agreement", type = "summary")
  expect_s3_class(p, "ggplot")
  one <- ggplot2::ggplot_build(plot(single, type = "summary"))$layout$panel_params[[1L]]
  many <- ggplot2::ggplot_build(p)$layout$panel_params[[1L]]
  expect_equal(one$y$get_labels(), "Visit 2")
  expect_equal(many$y$get_labels(), "Weighted comparison (2 visits)")
  expect_equal(many$y.sec$get_labels(), sprintf("CCC %.3f", tidy(weighted)$estimate))
  expect_identical(p$labels$x, "Difference (B - A)")
  expect_identical(p$labels$title, "Reading agreement")
})

test_that("visit delta covariance matches dense information and numerical derivatives", {
  panel <- rm_avg_panel()
  fit <- agreement_rm_visit(panel, "y", "id", "method", "visit", visits = 1:3,
                            weights = c(1, 0, 2), interaction = TRUE, max_iter = 2000,
                            loa_level = 0.9, ci = TRUE, conf_level = 0.98)
  payload <- ci(fit)
  expect_identical(payload$intervals, confint(fit, level = 0.98))
  expect_equal(payload$conf.level, 0.98)
  expect_equal(payload$intervals$metric, c("ccc", "lower_limit", "upper_limit"))
  expect_error(confint(fit, level = 0.95), "level")
  expect_equal(payload$intervals$se^2, unname(diag(payload$vcov)))
  expect_equal(payload$intervals$upr[2:3] - payload$intervals$estimate[2:3],
               qnorm(0.99) * payload$intervals$se[2:3])
  p <- plot(fit, type = "summary")
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$data[[4L]]), 1L)
  expect_equal(built$data[[2L]]$x, payload$intervals$lwr[2:3])
  expect_equal(built$data[[2L]]$xend, payload$intervals$upr[2:3])
  expect_equal(built$data[[2L]]$y, rep(built$data[[4L]]$y, 2L))
  expect_equal(built$data[[5L]]$x, payload$intervals$estimate[2:3])
  expect_match(p$labels$caption, "98% confidence intervals")
  expect_match(p$labels$subtitle, "90% limits of agreement")
  expect_identical(estimate(fit), estimate(agreement_rm_visit(
    panel, "y", "id", "method", "visit", visits = 1:3, weights = c(1, 0, 2),
    interaction = TRUE, max_iter = 2000, loa_level = 0.9
  )))

  beta <- fit$fit$coefficients
  v <- fit$fit$variance_components
  block <- panel[panel$id == 1L, ]
  X <- model.matrix(~ method * factor(visit), block)
  bases <- list(matrix(1, 8, 8), outer(block$method, block$method, `==`),
                outer(block$visit, block$visit, `==`), diag(8))
  V <- Reduce(`+`, Map(`*`, bases, v))
  V <- kronecker(diag(32), V)
  X_full <- X[rep(seq_len(nrow(X)), 32), , drop = FALSE]
  VinvX <- solve(V, X_full)
  fixed_cov <- solve(crossprod(X_full, VinvX))
  P <- solve(V) - VinvX %*% fixed_cov %*% t(VinvX)
  PB <- lapply(bases, function(B) P %*% kronecker(diag(32), B))
  info <- outer(seq_along(bases), seq_along(bases), Vectorize(function(k, l) {
    sum(PB[[k]] * t(PB[[l]])) / 2
  }))
  param_cov <- matrix(0, length(beta) + length(v), length(beta) + length(v))
  param_cov[seq_along(beta), seq_along(beta)] <- fixed_cov
  param_cov[-seq_along(beta), -seq_along(beta)] <- solve(info)
  reference <- function(theta) {
    v <- tail(theta, 4)
    differences <- drop((X[1:4, ] - X[5:8, ]) %*% head(theta, length(beta)))[c(1, 3)]
    weights <- c(1, 2) / 3
    ccc <- 2 * (v[1] + v[3]) / sum(weights * (2 * sum(v) + differences^2))
    sd <- sqrt(2 * (v[2] + v[4]))
    cdf <- function(x) sum(weights * pnorm(x, differences, sd))
    c(ccc, vapply(c(0.05, 0.95), function(p) {
      uniroot(function(x) cdf(x) - p, c(-50, 50), tol = 1e-12)$root
    }, numeric(1)))
  }
  theta <- c(beta, v)
  J <- vapply(seq_along(theta), function(i) {
    step <- numeric(length(theta))
    step[i] <- 1e-5
    (reference(theta + step) - reference(theta - step)) / (2e-5)
  }, numeric(3))
  expect_equal(payload$intervals$estimate, unname(reference(theta)), tolerance = 1e-8)
  expect_equal(unname(payload$vcov), unname(J %*% param_cov %*% t(J)), tolerance = 1e-7)
})

test_that("average delta intervals share covariance across schedules and support aliasing", {
  panel <- rm_avg_panel()
  plans <- list(common = list(visits = list(A = 1:4, B = 1:4)),
                disjoint = list(visits = list(A = 1:2, B = 3:4)))
  args <- list(panel = panel, schedule = c("available", "matched", "planned"),
               planned = plans, max_iter = 2000)
  fit <- do.call(rm_avg_agreement, c(args, list(ci = TRUE)))
  point <- do.call(rm_avg_agreement, args)
  expect_identical(tidy(fit), tidy(point))
  expect_identical(fit$schedules, point$schedules)
  expect_identical(fit$planned, point$planned)
  intervals <- confint(fit)
  expect_identical(intervals$comparison, rep(1:4, each = 3L))
  expect_equal(intervals$se[1:3], intervals$se[4:6])
  expect_equal(intervals$se[1:3], intervals$se[7:9])
  covariance <- ci(fit)$vcov
  expect_equal(unname(covariance[1:3, 1:3]), unname(covariance[1:3, 7:9]))
  expect_true(all(is.finite(covariance)))

  built <- ggplot2::ggplot_build(plot(fit, type = "summary"))
  ccc <- intervals[intervals$metric == "ccc", ]
  endpoints <- intervals[intervals$metric != "ccc", ]
  expect_equal(nrow(built$data[[4L]]), 4L)
  expect_equal(built$data[[2L]]$x, endpoints$lwr)
  expect_equal(built$data[[2L]]$xend, endpoints$upr)
  expect_equal(built$data[[5L]]$x, endpoints$estimate)
  expect_equal(rev(built$layout$panel_params[[1L]]$y.sec$get_labels()),
               sprintf("CCC %.3f [%.3f, %.3f]", ccc$estimate, ccc$lwr, ccc$upr))

  disjoint <- subset(panel, (visit <= 2) == ((method == "A") == (id <= 16)))
  aliased <- rm_avg_agreement(disjoint, max_iter = 2000, ci = TRUE)
  expect_true(all(is.finite(confint(aliased)$se)))
  # Missing cells leave no closed-form step, so one iteration is not enough.
  messages <- capture_warnings(
    rm_avg_agreement(panel[-c(3, 10, 22, 31, 47), ], max_iter = 1, ci = TRUE)
  )
  expect_match(messages, "did not converge in 1 iteration", all = FALSE)
})

test_that("Bland-Altman plots use the observed subject averages and reading pairs", {
  panel <- subset(rm_avg_panel(), !(id <= 8 & method == "B" & visit >= 3))
  fit <- rm_avg_agreement(panel, schedule = c("available", "matched"))
  p <- plot(fit)
  expect_identical(p$labels$x, "Mean of the two subject averages")
  expect_identical(p$labels$y, "Difference (A - B)")
  plot_data <- ggplot2::ggplot_build(p)$data[[2L]]
  expect_equal(as.integer(table(plot_data$PANEL)), c(32L, 32L))
  subject <- subset(panel, id == 1)
  a <- mean(subject$y[subject$method == "A"])
  b <- mean(subject$y[subject$method == "B"])
  expect_equal(plot_data$x[1L], (a + b) / 2)
  expect_equal(plot_data$y[1L], a - b)
  matched_a <- mean(subject$y[subject$method == "A" & subject$visit <= 2])
  expect_equal(plot_data$x[33L], (matched_a + b) / 2)
  expect_equal(plot_data$y[33L], matched_a - b)

  visit <- agreement_rm_visit(panel, "y", "id", "method", "visit",
                              visits = 1:3, weights = c(0, 1, 2), ci = TRUE,
                              vc_select = "none", include_subj_method = FALSE,
                              include_subj_time = FALSE,
                              max_iter = 2000)
  p <- plot(visit)
  expect_identical(p$labels$x, "Mean of the two readings")
  built <- ggplot2::ggplot_build(p)
  points <- built$data[[3L]]
  a2 <- subject$y[subject$visit == 2 & subject$method == "A"]
  b2 <- subject$y[subject$visit == 2 & subject$method == "B"]
  expect_equal(nrow(points), 56L)
  expect_equal(points$x[1L], (a2 + b2) / 2)
  expect_equal(points$y[1L], a2 - b2)
  expect_equal(built$data[[1L]]$ymin, confint(visit)$lwr[2:3])
  expect_equal(built$data[[1L]]$ymax, confint(visit)$upr[2:3])
  expect_equal(built$data[[5L]]$yintercept, tidy(visit)$lower_limit)

  no_pairs <- subset(panel, visit != 4 | method == "A")
  extrapolated <- agreement_rm_visit(no_pairs, "y", "id", "method", "visit", visits = 4)
  expect_identical(plot(extrapolated)$labels$y, "Fitted density")
  expect_error(plot(extrapolated, type = "bland-altman"), "no observed pairs")
})

test_that("density and CCC plots use the same fitted comparisons and confidence intervals", {
  panel <- rm_avg_panel()
  plans <- list(common = list(visits = list(A = 1:2, B = 1:2)),
                disjoint = list(visits = list(A = 1:2, B = 3:4)))
  fit <- rm_avg_agreement(panel, planned = plans, ci = TRUE, max_iter = 2000)
  p <- plot(fit)
  expect_identical(p$labels$y, "Fitted density")
  built <- ggplot2::ggplot_build(p)
  limits <- confint(fit)
  endpoints <- limits[limits$metric != "ccc", ]
  expect_equal(built$data[[1L]]$xmin, endpoints$lwr)
  expect_equal(built$data[[1L]]$xmax, endpoints$upr)
  expect_equal(built$data[[5L]]$xintercept, tidy(fit)$lower_limit)
  density <- built$data[[3L]]
  first <- density$PANEL == 1L
  moments <- fit$planned[1L, ]
  expect_equal(density$y[first], dnorm(density$x[first], moments$bias,
                                      sqrt(moments$difference_variance)))
  expect_error(plot(fit, type = "bland-altman"), "no observed pairs")

  p <- plot(fit, type = "ccc")
  expect_identical(p$labels$x, "Lin's CCC")
  built <- ggplot2::ggplot_build(p)
  ccc <- limits[limits$metric == "ccc", ]
  expect_equal(built$data[[1L]]$x, ccc$lwr)
  expect_equal(built$data[[1L]]$xend, ccc$upr)
  expect_equal(built$data[[2L]]$x, tidy(fit)$estimate)
  expect_equal(rev(built$layout$panel_params[[1L]]$y$get_labels()), names(plans))

  mixed <- rm_avg_agreement(panel, schedule = c("available", "planned"),
                            planned = plans, ci = TRUE, max_iter = 2000)
  expect_identical(plot(mixed)$labels$y, "Fitted density")
  p <- ggplot2::ggplot_build(plot(mixed, type = "bland-altman"))
  expect_equal(nrow(p$layout$layout), 1L)
  expect_equal(nrow(p$data[[1L]]), 2L)
  expect_equal(nrow(p$data[[3L]]), 32L)
})

test_that("mode sets the direction and leaves the CCC unchanged", {
  panel <- rm_avg_panel()
  panel$y <- panel$y + 3 * (panel$method == "A")
  wide <- reshape(panel, idvar = c("id", "visit"), timevar = "method", direction = "wide")
  first <- list(
    avg = suppressWarnings(rm_avg_agreement(panel, ci = TRUE)),
    visit = suppressWarnings(agreement_rm_visit(panel, "y", "id", "method", "visit", interaction = TRUE, ci = TRUE))
  )
  second <- list(
    avg = suppressWarnings(rm_avg_agreement(panel, ci = TRUE, mode = 2)),
    visit = suppressWarnings(agreement_rm_visit(panel, "y", "id", "method", "visit", interaction = TRUE,
                                                ci = TRUE, mode = 2))
  )
  for (kind in names(first)) {
    a <- first[[kind]]
    b <- second[[kind]]
    # The same direction as ba() and ba_rm().
    expect_equal(tidy(a)$bias, ba(wide$y.A, wide$y.B)$mean.diffs)
    expect_equal(sign(tidy(a)$bias), sign(ba_rm(panel, "y", "id", "method", "visit")$mean.diffs))
    expect_equal(tidy(a)$estimate, tidy(b)$estimate)
    expect_equal(as.numeric(tidy(a)[c("bias", "lower_limit", "upper_limit")]),
                 -as.numeric(tidy(b)[c("bias", "upper_limit", "lower_limit")]))
    ci_a <- confint(a)
    ci_b <- confint(b)
    expect_equal(ci_a$lwr[ci_a$metric == "lower_limit"], -ci_b$upr[ci_b$metric == "upper_limit"])
    expect_equal(ci_a[ci_a$metric == "ccc", c("lwr", "upr")], ci_b[ci_b$metric == "ccc", c("lwr", "upr")])
    points <- function(x) {
      d <- attr(x, "plot_pairs")
      if (is.data.frame(d)) d$difference else d[[1L]]$difference
    }
    expect_equal(points(a), -points(b))
    expect_equal(mean(points(a)), tidy(a)$bias)
    expect_equal(plot(a)$labels$y, "Difference (A - B)")
    expect_equal(plot(b)$labels$y, "Difference (B - A)")
    expect_output(print(a), "method 1 minus method 2")
    expect_output(print(b), "method 2 minus method 1")
  }
  expect_error(rm_avg_agreement(panel, mode = 3), "1 or 2")
  expect_error(agreement_rm_visit(panel, "y", "id", "method", "visit", mode = NA), "1 or 2")
})

test_that("workflow tables name the difference as item1 minus item2 in both modes", {
  panel <- rm_avg_panel()
  panel$y <- panel$y + 3 * (panel$method == "A")
  for (estimator in c("agreement_rm_avg", "agreement_rm_visit", "ba_rm")) {
    rows <- lapply(1:2, function(mode) {
      as.data.frame(tidy(fit_methods(panel, list(one = method_spec(estimator, mode = mode)), vars = c("A", "B"),
                                     design = list(response = "y", subject = "id", method = "method",
                                                   time = "visit"))))
    })
    bias <- lapply(rows, function(r) r[r$statistic == "bias", ])
    expect_equal(c(bias[[1L]]$item1, bias[[1L]]$item2), c("A", "B"))
    expect_equal(c(bias[[2L]]$item1, bias[[2L]]$item2), c("B", "A"))
    expect_gt(bias[[1L]]$estimate, 0)
    expect_equal(bias[[1L]]$estimate, -bias[[2L]]$estimate)
  }
})
