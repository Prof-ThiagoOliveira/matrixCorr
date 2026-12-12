test_that("method_spec stores a protocol and does not fit it", {
  spec <- method_spec(
    "pearson",
    ci = TRUE,
    name = "association",
    vars = c("uav", "manual"),
    design = list(subject = "subject", time = "time"),
    group_by = list(overall = character(), gender = "gender")
  )

  expect_s3_class(spec, "matrixCorr_spec")
  expect_identical(spec$estimator, "pearson")
  expect_identical(spec$args, list(ci = TRUE))
  expect_false(any(vapply(spec, function(x) is.data.frame(x) || is.matrix(x), logical(1))))

  path <- tempfile(fileext = ".rds")
  saveRDS(spec, path)
  restored <- readRDS(path)
  expect_identical(restored, spec)
})

test_that("aliases and unknown estimators are resolved before fitting", {
  expect_identical(method_spec("bland_altman")$estimator, "ba")
  expect_error(method_spec("not_an_estimator"), "not a supported")
  expect_error(method_spec("ba", ci = TRUE), "not an argument")
  expect_error(method_spec("pearson", data = mtcars), "supplied by the workflow")
})

test_that("rmcorr's estimator argument remains reachable", {
  spec <- method_spec("rmcorr", native_args = list(estimator = "weighted"))
  expect_identical(spec$args$estimator, "weighted")
  expect_error(
    method_spec("rmcorr", native_args = list(ci = TRUE)),
    "does not collide"
  )
  expect_error(
    method_spec("pearson", estimator = "weighted"),
    "unnamed value"
  )
})

test_that("design roles and grouping syntax are checked on the specification", {
  expect_error(method_spec("pearson", design = list(rater = "rater")), "not used")
  expect_error(method_spec("pearson", design = list(subject = c("a", "b"))), "exactly one")
  expect_error(method_spec("pearson", group_by = list("gender")), "must name")
  expect_error(method_spec("pearson", group_by = list(gender = NULL)), "character\\(0\\)")
  expect_error(method_spec("pearson", group_by = "estimate"), "collides")
})

test_that("the three method interfaces become the same specification class", {
  panel <- data.frame(uav = 1:5, manual = 1:5 + 0.1)
  character_fit <- fit_methods(panel, methods = c("pearson", "ccc"))
  list_fit <- fit_methods(panel, methods = list(pearson = list(), ccc = list(ci = FALSE)))
  spec_fit <- fit_methods(panel, methods = list(
    pearson = method_spec("pearson"),
    ccc = method_spec("ccc")
  ))

  expect_named(character_fit, c("pearson", "ccc"))
  expect_named(list_fit, c("pearson", "ccc"))
  expect_named(spec_fit, c("pearson", "ccc"))
  expect_equal(character_fit$pearson, spec_fit$pearson)
  expect_equal(character_fit$ccc, spec_fit$ccc)
  expect_s3_class(attr(spec_fit, "specs")$pearson, "matrixCorr_spec")
})

test_that("workflow list names resolve without overwriting explicit names", {
  a <- method_spec("pearson", name = "first")
  b <- method_spec("spearman", name = "second")
  x <- data.frame(a = 1:8, b = (1:8)^2)
  expect_named(fit_methods(x, methods = list(a, b)), c("first", "second"))
  expect_named(fit_methods(x, methods = list(first = a, another = "spearman")),
               c("first", "another"))
  expect_error(fit_methods(x, methods = list(wrong = a)), "stored under")
  expect_error(fit_methods(x, methods = list(a, a)), "reuses")
  expect_error(fit_methods(x, methods = list(method_spec("pearson"))), "must be named")
})
