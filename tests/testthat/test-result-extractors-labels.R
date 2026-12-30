test_that("confint() keeps the labels that identify each interval", {
  readings <- expand.grid(id = 1:8, method = c("A", "B"), time = 1:2)
  set.seed(1)
  readings$y <- rnorm(8)[readings$id] + rnorm(nrow(readings), sd = 0.3)
  fit <- cia_rm(readings, "y", "id", "method", "time", ci = TRUE)
  limits <- confint(fit)
  expect_named(limits, c("item1", "item2", "time", "lwr", "upr"))
  expect_equal(limits$time, tidy(fit)$time)
  expect_equal(limits$lwr, tidy(fit)$lwr)

  overall <- icc(matrix(readings$y, 8), scope = "overall", ci = TRUE)
  expect_named(confint(overall), c("coefficient", "lwr", "upr"))
  expect_equal(confint(overall)$coefficient, names(estimate(overall)))

  expect_named(confint(pearson_corr(mtcars[1:3], ci = TRUE)),
               c("item1", "item2", "lwr", "upr"))
  expect_named(confint(rmcorr(Orange, c("age", "circumference"), "Tree")),
               c("lwr", "upr"))
})

test_that("confint() keeps the evaluation point of a probability of agreement", {
  set.seed(1)
  parts <- data.frame(age = runif(120, 0, 60), group = rep(c("a", "b"), 60))
  parts$pass <- rbinom(120, 1, plogis(2 - 0.04 * parts$age))
  fit <- prob_agree(parts, response = "pass", predictor = "age",
                    group = "group", delta = 0.1)
  limits <- confint(fit)
  expect_named(limits, c("group1", "group2", "age", "lwr", "upr"))
  expect_equal(limits$age, tidy(fit)$age)
})

test_that("robust_ccc() prints a matrix and not its attributes", {
  fit <- robust_ccc(as.matrix(iris[1:40, 1:3]), seed = 1)
  shown <- capture.output(out <- withVisible(print(fit)))
  expect_false(out$visible)
  expect_match(shown[1], "Robust concordance correlation matrix", fixed = TRUE)
  expect_false(any(grepl("attr(", shown, fixed = TRUE)))
})

test_that("ci() returns a plain estimate matrix", {
  ordered_cars <- data.frame(lapply(mtcars[c("cyl", "gear")], ordered))
  fit <- polychoric(ordered_cars, ci = TRUE)
  expect_named(attributes(ci(fit)$est), c("dim", "dimnames"))
  expect_equal(ci(fit)$est, estimate(fit))
})
