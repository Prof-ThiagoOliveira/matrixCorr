covariance_pair_data <- function(methods = c("A", "B"), times = 1:3) {
  dat <- expand.grid(subject = 1:4, time = times, method = methods,
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  dat$y <- seq_len(nrow(dat)) / 10
  dat$method <- factor(dat$method, levels = methods)
  dat$subject <- factor(dat$subject)
  dat
}

test_that("forced AR(1) failures name the estimator, pair, and original cause", {
  dat <- covariance_pair_data()
  calls <- logical()
  testthat::local_mocked_bindings(
    ccc_vc_cpp = function(use_ar1, ...) {
      calls <<- c(calls, isTRUE(use_ar1))
      stop("variance-component estimation failed to converge", call. = FALSE)
    },
    .package = "matrixCorr"
  )

  quiet <- expect_error(
    ccc_rm_reml(dat, "y", "subject", method = "method", time = "time",
                ar = "ar1", ar_rho = 0.4, verbose = FALSE, vc_select = "none"),
    "variance-component estimation failed to converge",
    class = "matrixCorr_covariance_error"
  )
  loud <- expect_error(
    ccc_rm_reml(dat, "y", "subject", method = "method", time = "time",
                ar = "ar1", ar_rho = 0.4, verbose = TRUE, vc_select = "none"),
    class = "matrixCorr_covariance_error"
  )
  expect_match(conditionMessage(quiet), "AR\\(1\\)")
  expect_match(conditionMessage(quiet), "ccc_rm_reml")
  expect_match(conditionMessage(quiet), "methods A and B")
  expect_identical(conditionMessage(loud), conditionMessage(quiet))
  expect_true(all(calls))

  icc_calls <- logical()
  testthat::local_mocked_bindings(
    ccc_vc_cpp = function(use_ar1, ...) {
      icc_calls <<- c(icc_calls, isTRUE(use_ar1))
      stop("observed information matrix was not invertible", call. = FALSE)
    },
    .package = "matrixCorr"
  )
  expect_error(
    icc_rm_reml(dat, "y", "subject", method = "method", time = "time",
                ar = "ar1", ar_rho = 0.2, verbose = FALSE, vc_select = "none"),
    "observed information matrix was not invertible",
    class = "matrixCorr_covariance_error"
  )
  expect_true(all(icc_calls))
})

test_that("failed autocorrelation estimation does not substitute a fixed value", {
  dat <- covariance_pair_data()
  calls <- logical()
  testthat::local_mocked_bindings(
    ccc_vc_cpp = function(use_ar1, ...) {
      calls <<- c(calls, isTRUE(use_ar1))
      stop("forced AR(1) likelihood failure", call. = FALSE)
    },
    .package = "matrixCorr"
  )
  expect_error(
    ccc_rm_reml(dat, "y", "subject", method = "method", time = "time",
                ar = "ar1", verbose = FALSE, vc_select = "none"),
    "could not be evaluated",
    class = "matrixCorr_covariance_error"
  )
  expect_true(length(calls) > 0L)
  expect_true(all(calls))
})

test_that("AR(1) without a time index is an error and the no-time iid path remains", {
  dat <- data.frame(
    y = rnorm(12),
    id = factor(rep(1:6, each = 2)),
    method = factor(rep(c("A", "B"), 6))
  )
  expect_error(
    ccc_rm_reml(dat, "y", "id", method = "method", ar = "ar1", verbose = FALSE),
    "no time index was supplied",
    class = "matrixCorr_covariance_error"
  )
  fit <- ccc_rm_reml(dat, "y", "id", method = "method", ar = "none", ci = FALSE)
  expect_s3_class(fit, "ccc_rm_reml")
  expect_identical(attr(fit, "residual_model"), "iid")
})

test_that("repeated-measures ICC rejects AR(1) when time is not repeated", {
  dat <- data.frame(
    y = rnorm(12),
    id = factor(rep(1:6, each = 2)),
    method = factor(rep(c("A", "B"), 6)),
    time = factor(rep("visit1", 12))
  )
  expect_error(
    icc_rm_reml(dat, "y", "id", method = "method", time = "time", ar = "ar1", verbose = FALSE),
    "not identifiable",
    class = "matrixCorr_covariance_error"
  )
  expect_error(
    icc_rm_reml(dat, "y", "id", method = "method", time = "time", ar = "ar1", verbose = TRUE),
    "icc_rm_reml",
    class = "matrixCorr_covariance_error"
  )
})

test_that("a fixed zero autocorrelation remains an AR(1) model", {
  dat <- covariance_pair_data()
  dat$y <- dat$y + as.integer(dat$method)
  fit <- ccc_rm_reml(dat, "y", "subject", method = "method", time = "time",
                     ar = "ar1", ar_rho = 0, ci = FALSE, verbose = FALSE,
                     vc_select = "none", max_iter = 500)
  expect_identical(attr(fit, "residual_model"), "ar1")
  expect_equal(attr(fit, "ar_rho")["A", "B"], 0, tolerance = 1e-12)

  selected <- ccc_rm_reml(dat, "y", "subject", method = "method", time = "time",
                          ar = "ar1", ar_rho = 0.2, ci = FALSE, verbose = FALSE,
                          vc_select = "none", include_subj_time = FALSE,
                          include_subj_method = TRUE)
  expect_identical(attr(selected, "residual_model"), "ar1")
  expect_equal(attr(selected, "ar_rho")["A", "B"], 0.2, tolerance = 1e-12)
})

test_that("forced CAR(1) non-convergence is an error and does not return an iid fit", {
  set.seed(130)
  dat <- expand.grid(id = 1:12, visit = c("a", "b", "c", "d"), method = c("A", "B"),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  step <- c(0, 0.8, 2.4, 5)
  dat$minutes <- step[match(dat$visit, c("a", "b", "c", "d"))] * (0.7 + dat$id / 100)
  dat$value <- rnorm(nrow(dat)) + (dat$method == "B") * 0.3
  dat$method <- factor(dat$method, levels = c("A", "B"))
  dat$visit <- factor(dat$visit, levels = c("a", "b", "c", "d"))
  real_optim <- stats::optim
  testthat::local_mocked_bindings(
    optim = function(...) {
      result <- real_optim(...)
      result$convergence <- 1L
      result
    },
    .package = "stats"
  )
  quiet <- expect_error(
    ba_rm(dat, "value", "id", "method", "visit", ar = "car1",
          elapsed = "minutes", decay = 0.4, verbose = FALSE),
    "did not converge",
    class = "matrixCorr_covariance_error"
  )
  loud <- expect_error(
    ba_rm(dat, "value", "id", "method", "visit", ar = "car1",
          elapsed = "minutes", decay = 0.4, verbose = TRUE),
    class = "matrixCorr_covariance_error"
  )
  expect_match(conditionMessage(quiet), "CAR\\(1\\)")
  expect_match(conditionMessage(quiet), "ba_rm")
  expect_false(grepl("using iid", conditionMessage(quiet), fixed = TRUE))
  expect_identical(conditionMessage(loud), conditionMessage(quiet))
  expect_error(
    ccc_rm_reml(dat, "value", "id", method = "method", time = "visit",
                ar = "car1", elapsed = "minutes", decay = 0.4,
                verbose = FALSE, vc_select = "none"),
    "did not converge",
    class = "matrixCorr_covariance_error"
  )
})

test_that("the REML backend rejects a requested AR(1) model without time", {
  set.seed(125)
  n_subj <- 8L
  id <- rep(seq_len(n_subj), each = 2L)
  method <- rep(c(1L, 2L), times = n_subj)
  y <- rnorm(length(id))
  X <- cbind("(Intercept)" = 1, method_b = as.numeric(method == 2L))
  expect_error(
    matrixCorr:::ccc_vc_cpp(
      Xr = X, yr = y, subject = id, method = method, time = integer(0),
      nm = 2L, nt = 0L, use_ar1 = TRUE, ar1_rho = 0.2,
      include_subj_method = FALSE, include_subj_time = FALSE
    ),
    "no time index was supplied"
  )
})
