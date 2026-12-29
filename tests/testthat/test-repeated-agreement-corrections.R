test_that("repeated Bland-Altman covariance fit is invariant to an offset", {
  set.seed(404)
  n_subjects <- 48L
  n_visits <- 6L
  panel <- expand.grid(visit = seq_len(n_visits), id = seq_len(n_subjects))
  correlation <- 0.55^abs(outer(seq_len(n_visits), seq_len(n_visits), "-"))
  errors <- matrix(rnorm(n_subjects * n_visits), n_subjects, n_visits) %*%
    chol(correlation)
  panel$x <- rnorm(nrow(panel))
  panel$delta <- rnorm(n_subjects, sd = 0.85)[panel$id] +
    errors[cbind(panel$id, panel$visit)]
  data <- rbind(transform(panel, method = 1L, y = x),
                transform(panel, method = 2L, y = x + delta))

  fit_at <- function(offset, ar) {
    shifted <- transform(data, y = y + offset * (method == 2L))
    ba_rm(shifted, "y", "id", "method", "visit", ar = if (ar) "ar1" else "none", mode = 2,
          max_iter = 1000L, tol = 1e-9)
  }

  for (ar in c(FALSE, TRUE)) {
    original <- fit_at(0, ar)
    for (offset in c(0.8, 1.5, 16384)) {
      shifted <- fit_at(offset, ar)
      expect_equal(shifted$sigma2_subject, original$sigma2_subject, tolerance = 1e-6)
      expect_equal(shifted$sigma2_resid, original$sigma2_resid, tolerance = 1e-6)
      expect_equal(shifted$ar1_rho, original$ar1_rho)
      expect_equal(shifted$lines, original$lines + offset, tolerance = 1e-6)
      expect_equal(shifted$CI.lines - offset, original$CI.lines, tolerance = 1e-5)
    }
  }
})

test_that("the repeated CCC projects fitted random slopes onto both visit summaries", {
  set.seed(1534)
  data <- expand.grid(visit = 1:4, method = 1:2, id = 1:100)
  data$t <- data$visit - 2.5
  data$y <- rnorm(100, sd = 0.4)[data$id] + rnorm(100, sd = 1.1)[data$id] * data$t +
    rnorm(nrow(data), sd = 0.55)
  data$visit <- factor(data$visit)
  get_fit <- function(type, weights, slope, ydata = data) {
    ccc_rm_reml(ydata, "y", "id", "method", "visit", interaction = TRUE,
                vc_select = "none", include_subj_method = FALSE,
                include_subj_time = FALSE, slope = slope, slope_var = "t",
                Dmat_type = type, Dmat_weights = weights)
  }
  components <- function(fit) {
    c(A = attr(fit, "sigma2_subject")[1, 2],
      E = attr(fit, "sigma2_error")[1, 2],
      B = attr(fit, "SB")[1, 2])
  }
  slope_variances <- function(fit) unlist(attr(fit, "sigma2_extra")[[1, 2]])

  end_visit <- c(0, 0, 0, 1)
  fitted <- get_fit("weighted-sq", end_visit, "subject")
  v <- components(fitted)
  contribution <- slope_variances(fitted) * 1.5^2
  expect_equal(unname(fitted[1, 2]), unname((v["A"] + contribution) / (sum(v) + contribution)))

  weights <- c(0.25, 0, 0, 0.75)
  fitted <- get_fit("weighted-avg", weights, "subject")
  v <- components(fitted)
  contribution <- slope_variances(fitted) * sum(weights * seq(-1.5, 1.5))^2
  denom <- v["A"] + v["B"] + sum(weights^2) * v["E"] + contribution
  expect_equal(unname(fitted[1, 2]), unname((v["A"] + contribution) / denom))

  method_data <- data
  method_data$y <- rnorm(100, sd = 0.4)[data$id] +
    rnorm(200, sd = 1.1)[data$id + 100 * (data$method == 2)] * data$t +
    rnorm(nrow(data), sd = 0.55)
  fitted <- get_fit("weighted-sq", end_visit, "method", method_data)
  v <- components(fitted)
  contribution <- mean(slope_variances(fitted)) * 1.5^2
  expect_equal(unname(fitted[1, 2]), unname(v["A"] / (sum(v) + contribution)))

  one_visit <- subset(data, visit == "4")
  one_visit$t <- seq(-2, 2, length.out = 100)[one_visit$id]
  one_visit$y <- rnorm(100, sd = 0.4)[one_visit$id] +
    rnorm(100, sd = 1.1)[one_visit$id] * one_visit$t + rnorm(nrow(one_visit), sd = 0.55)
  fitted <- get_fit("time-avg", NULL, "subject", one_visit)
  v <- components(fitted)
  contribution <- slope_variances(fitted) * mean(one_visit$t^2)
  expect_gt(contribution, 0)
  expect_equal(unname(fitted[1, 2]), unname((v["A"] + contribution) / (sum(v) + contribution)))
})

test_that("only identifiable repeated-measures coefficients are reported", {
  set.seed(739)
  d <- expand.grid(id = 1:40, m = c("A", "B"))
  d$v <- 1 + (d$id + (d$m == "B")) %% 3
  d$y <- rnorm(40)[d$id] + rnorm(80)
  # Different visits within every subject alias the visit effect with error.
  # ICC needs their sum, but CCC also needs the visit effect separately.
  expect_warning(z <- ccc_rm_reml(d, "y", "id", "m", "v"), "not identifiable")
  expect_true(is.na(z[1, 2]))
  expect_true(is.finite(icc_rm_reml(d, "y", "id", "m", "v")[1, 2]))

  d <- expand.grid(id = 1:20, v = 1:3)
  d$m <- ifelse(d$id <= 10, "A", "B")
  d$y <- rpois(nrow(d), 4)
  for (f in list(ccc_rm_reml, icc_rm_reml)) {
    expect_warning(z <- f(d, "y", "id", "m", "v"), "share no subjects")
    expect_true(is.na(z[1, 2]))
  }
  expect_warning(z <- ccc_glmm(d, "y", "id", "m", "v", include_subj_method = TRUE),
                 "not identifiable")
  expect_equal(attr(z, "fit_status")[1, 2], "not_identifiable")
})

test_that("Poisson agreement isolates zero totals and reverses both coefficients", {
  set.seed(924)
  d <- expand.grid(id = 1:48, m = c("A", "B", "C"), v = 1:4)
  d$y <- rpois(nrow(d), exp(0.6 + 0.8 * (d$m == "B") + rnorm(48, sd = 0.5)[d$id]))
  d$y[d$m == "C"] <- 0L
  # One warning covers both pairs.
  expect_warning(z <- ccc_glmm(d, "y", "id", "m", "v", ci = TRUE),
                 "gave 2 warnings.*A.*C.*zero counts.*B.*C.*zero counts")
  expect_true(is.finite(z[1, 2]))
  expect_true(all(is.na(z[1:2, 3])))
  expect_true(all(attr(z, "fit_status")[1:2, 3] == "zero_method_total"))
  b <- attr(z, "beta0")
  expect_equal(b[2, 1], b[1, 2] + attr(z, "beta_method")[1, 2])
})

test_that("factor codes cannot become repeated measurements", {
  d <- expand.grid(id = 1:10, m = c("A", "B"), v = 1:3)
  d$y <- factor(seq_len(nrow(d)))
  for (f in list(agreement_rm_avg, agreement_rm_visit, ccc_rm_reml, icc_rm_reml)) {
    expect_error(f(d, "y", "id", "m", "v"), "finite numeric")
  }
})

test_that("trajectory agreement preserves ratios outside the Fisher domain", {
  d <- expand.grid(id = 1:4, m = c("A", "B"), v = 1:2)
  d$y <- (d$id - 2.5) * ifelse(d$m == "A", 1, -1)
  for (delta in 1:2) {
    expect_warning(z <- ccc_rm_ustat(d, "y", "id", "m", "v", ci = TRUE, delta = delta),
                   "Fisher inference")
    expect_equal(z$est[1, 2], c(-1, -53 / 29)[delta])
    expect_identical(c(z$lwr.ci[1, 2], z$upr.ci[1, 2]), rep(NA_real_, 2))
  }
})
