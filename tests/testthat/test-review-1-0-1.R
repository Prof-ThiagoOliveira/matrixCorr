test_that("loading cccrm or WRS2 does not replace matrixCorr print methods", {
  skip_if_not_installed("cccrm")
  skip_if_not_installed("WRS2")
  set.seed(1)
  x <- ccc(data.frame(a = rnorm(20), b = rnorm(20)))
  y <- pbcor(matrix(rnorm(60), 20))
  expect_identical(class(x)[2], "mc_ccc")
  expect_true(inherits(x, "ccc"))
  suppressMessages({
    loadNamespace("cccrm")
    loadNamespace("WRS2")
  })
  expect_no_error(utils::capture.output(print(x)))
  expect_no_error(utils::capture.output(summary(x)))
  expect_no_error(utils::capture.output(print(y)))
  expect_no_error(utils::capture.output(summary(y)))
  # matrixCorr registers no print() or summary() method for "ccc" or "pbcor",
  # so cccrm objects keep cccrm's methods after matrixCorr is loaded.
  ns <- asNamespace("matrixCorr")
  methods_table <- get(".__S3MethodsTable__.", envir = ns)
  expect_false(any(c("print.ccc", "summary.ccc", "print.pbcor") %in% ls(methods_table)))
})

test_that("ccc_rm_ustat defaults to the subject jackknife and labels intervals", {
  set.seed(2)
  d <- expand.grid(time = 1:3, method = c("A", "B"), id = 1:25)
  d$y <- rnorm(25)[d$id] + rnorm(nrow(d), sd = 0.6)
  jk <- ccc_rm_ustat(d, "y", "id", "method", "time", ci = TRUE)
  dl <- ccc_rm_ustat(d, "y", "id", "method", "time", ci = TRUE, ci_method = "delta")
  expect_identical(attr(jk, "ci.method"), "subject_jackknife_fisher_z")
  expect_identical(attr(dl, "ci.method"), "ustat_delta_fisher_z")
  z <- vapply(1:25, function(i) {
    atanh(ccc_rm_ustat(d[d$id != i, ], "y", "id", "method", "time")[1, 2])
  }, numeric(1))
  se <- sqrt(24 / 25 * sum((z - mean(z))^2))
  ref <- tanh(atanh(jk$est[1, 2]) + c(-1, 1) * stats::qt(0.975, 24) * se)
  expect_equal(c(jk$lwr.ci[1, 2], jk$upr.ci[1, 2]), ref, tolerance = 1e-10)
  expect_equal(unname(attr(jk, "pairwise_rows")[1, 2]), 0L)
})

test_that("bicor jackknife limits equal a brute-force delete-one jackknife", {
  set.seed(3)
  X <- matrix(rnorm(150), 30, 5)
  fit <- bicor(X, ci = TRUE, ci_method = "jackknife")
  z <- vapply(1:30, function(i) atanh(bicor(X[-i, ])[1, 3]), numeric(1))
  se <- sqrt(29 / 30 * sum((z - mean(z))^2))
  ref <- tanh(atanh(fit[1, 3]) + c(-1, 1) * stats::qt(0.975, 29) * se)
  ci <- attr(fit, "ci")
  expect_equal(c(ci$lwr.ci[1, 3], ci$upr.ci[1, 3]), ref, tolerance = 1e-10)
  expect_identical(ci$ci.method, "jackknife_fisher_z_bicor")
  X[2, 2] <- NA
  expect_error(bicor(X, na_method = "pairwise", ci = TRUE, ci_method = "jackknife"),
               "complete data")
})

test_that("estimate() on an overall ICC table is named and records the selection", {
  set.seed(4)
  X <- matrix(rnorm(60), 20, 3)
  fit <- icc(X, model = "twoway_random", type = "agreement", unit = "single",
             scope = "overall")
  est <- estimate(fit)
  expect_named(est, c("ICC1", "ICC2", "ICC3", "ICC1k", "ICC2k", "ICC3k"))
  expect_identical(attr(est, "selected"), "ICC2")
  expect_equal(as.vector(est), fit$coefficients$estimate)
})

test_that("Pearson and Spearman need three observations", {
  d <- data.frame(a = c(1, 2), b = c(3, 5))
  expect_warning(p <- pearson_corr(d), "at least three")
  expect_true(is.na(estimate(p)[1, 2]))
  expect_warning(s <- spearman_rho(d), "at least three")
  expect_true(is.na(estimate(s)[1, 2]))
})

test_that("constant columns have an NA diagonal for Pearson, Spearman and Kendall", {
  set.seed(5)
  K <- cbind(a = rnorm(10), b = rep(1, 10), c = rnorm(10))
  for (f in list(pearson_corr, spearman_rho, kendall_tau)) {
    e <- estimate(suppressWarnings(f(K)))
    expect_true(is.na(e[2, 2]))
    expect_false(any(is.nan(e)))
    expect_equal(e[1, 1], 1)
  }
})

test_that("ba() prints with two pairs and reports dropped pairs", {
  expect_no_error(utils::capture.output(print(ba(c(1, 4), c(2, 6)))))
  expect_message(ba(c(1, NA, 4, 5), c(2, 3, 6, 6)), "removed 1 pair")
})

test_that("workflow_methods() lists the registry", {
  w <- workflow_methods()
  expect_s3_class(w, "data.frame")
  expect_true(all(c("pearson", "ccc_rm_ustat", "icc") %in% w$id))
  expect_identical(nrow(w), length(matrixCorr:::.mc_workflow_registry()))
})
