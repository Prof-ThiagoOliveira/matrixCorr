make_duplicate_panel <- function() {
  d <- expand.grid(
    subject = 1:4, time = 1:2, method = c("A", "B"),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  d$y <- d$subject + d$time + 2 * (d$method == "B") +
    c(0.1, 0.2, 0.3, 0.4)[d$subject]
  d
}

add_duplicate <- function(d, delta = 10, first = FALSE) {
  extra <- transform(d[1L, ], y = y + delta)
  if (first) rbind(extra, d) else rbind(d, extra)
}

test_that("ba_rm rejects duplicate keys by default", {
  d <- make_duplicate_panel()
  dup <- add_duplicate(d)

  args <- list(
    data = dup, response = "y", subject = "subject",
    method = "method", time = "time"
  )

  expect_error(do.call(ba_rm, args), "Duplicate subject-time-method")
  expect_error(
    do.call(ba_rm, c(args, list(use_ar1 = TRUE))),
    "Duplicate subject-time-method"
  )
})

test_that("duplicate policies last, first and mean are deterministic", {
  d <- make_duplicate_panel()
  dup <- add_duplicate(d)
  n_pairs <- nrow(d) / 2

  run <- function(data, duplicates) {
    ba_rm(
      data, response = "y", subject = "subject",
      method = "method", time = "time", duplicates = duplicates
    )$mean.diffs
  }

  base <- run(d, "error")
  expect_equal(run(dup, "first"), base, tolerance = 1e-8)
  expect_equal(run(dup, "last"), base - 10 / n_pairs, tolerance = 1e-8)
  expect_equal(run(dup, "mean"), base - 5 / n_pairs, tolerance = 1e-8)
})

test_that("the mean policy does not depend on row order", {
  d <- make_duplicate_panel()
  last <- add_duplicate(d, first = FALSE)
  first <- add_duplicate(d, first = TRUE)

  run <- function(data, duplicates) {
    ba_rm(
      data, response = "y", subject = "subject",
      method = "method", time = "time", duplicates = duplicates
    )$mean.diffs
  }

  expect_equal(run(last, "mean"), run(first, "mean"), tolerance = 1e-10)
  expect_error(run(last, "error"), "Duplicate subject-time-method")
  expect_error(run(first, "error"), "Duplicate subject-time-method")
})

test_that("a missing replicate does not trigger the duplicate error", {
  d <- make_duplicate_panel()
  dup <- rbind(d, transform(d[1L, ], y = NA_real_))

  expect_no_error(
    ba_rm(
      dup, response = "y", subject = "subject",
      method = "method", time = "time"
    )
  )
})

test_that("CAR(1) requires unique keys and only the error policy", {
  d <- make_duplicate_panel()
  dup <- add_duplicate(d)

  args <- list(
    data = dup, response = "y", subject = "subject",
    method = "method", time = "time",
    ar = "car1", elapsed = "time", decay = 1
  )

  expect_error(
    do.call(ba_rm, args),
    "Duplicate subject-method-visit"
  )
  expect_error(
    do.call(ba_rm, c(args, list(duplicates = "mean"))),
    "requires unique"
  )
})

test_that("fit_methods uses the ba_rm duplicate policy on the long path", {
  d <- make_duplicate_panel()
  dup <- add_duplicate(d)
  design <- list(
    subject = "subject", time = "time",
    method = "method", response = "y"
  )

  expect_error(
    fit_methods(
      dup,
      methods = list(ba = method_spec("ba_rm")),
      design = design
    ),
    "Duplicate subject-time-method"
  )

  fit <- fit_methods(
    dup,
    methods = list(ba = method_spec("ba_rm", duplicates = "mean")),
    design = design
  )
  direct <- ba_rm(
    dup, response = "y", subject = "subject",
    method = "method", time = "time", duplicates = "mean"
  )
  tab <- tidy(fit)
  expect_equal(
    tab$estimate[tab$statistic == "bias"],
    direct$mean.diffs,
    tolerance = 1e-10
  )
})
