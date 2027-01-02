test_that("ba_rm() reports where the bias and limits apply when a slope is fitted", {
  set.seed(1)
  d <- expand.grid(id = 1:25, time = 1:3, method = c("A", "B"))
  u <- rnorm(25, 100, 15)
  d$y <- u[d$id] * ifelse(d$method == "B", 1.15, 1) + rnorm(nrow(d), 0, 4)
  fit <- ba_rm(d, response = "y", subject = "id", method = "method",
               time = "time", include_slope = TRUE)
  expect_equal(fit$reference_mean, mean(fit$means), tolerance = 1e-8)
  expect_equal(summary(fit)$at_pair_mean, round(fit$reference_mean, 3))
  expect_output(print(fit), "apply at a pair mean of")

  # the slope line passes through the bias at the reference mean
  built <- ggplot2::ggplot_build(plot(fit))$data
  line <- Filter(function(layer) all(c("slope", "intercept") %in% names(layer)), built)[[1L]]
  expect_equal(line$intercept + line$slope * fit$reference_mean,
               fit$mean.diffs, tolerance = 1e-8)

  plain <- ba_rm(d, response = "y", subject = "id", method = "method", time = "time")
  expect_false(any(grepl("pair mean of", capture.output(print(plain)))))
})
