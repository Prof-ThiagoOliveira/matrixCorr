# The two populations have different sizes and biases. Reusing the wrong
# table or reversing either contrast changes more than the metadata.
set_layout_data <- function() {
  set.seed(812)
  panel <- expand.grid(id = 1:20, visit = 1:4)
  panel$a <- panel$id + 3 * panel$visit + rnorm(nrow(panel))
  panel$b <- panel$a + panel$id / 6 + rnorm(nrow(panel))
  paired <- data.frame(a = 1:31, b = 1:31 + rnorm(31, 12))
  long <- stats::reshape(panel, varying = list(c("a", "b")), v.names = "value",
                         timevar = "device", times = c("a", "b"),
                         idvar = c("id", "visit"), direction = "long")
  long$device <- factor(long$device, levels = c("a", "b"))
  list(paired = paired, repeated = long[sample(nrow(long)), ], panel = panel)
}

set_layout_protocol <- function() {
  list(
    agreement = method_set(
      dataset = "paired", vars = c("a", "b"),
      methods = list(limits = method_spec("ba", vars = c("b", "a")), ccc = "ccc")
    ),
    repeated = method_set(
      dataset = "repeated", vars = c("a", "b"),
      design = list(subject = "id", time = "visit", method = "device", response = "value"),
      methods = list(within = "rmcorr", repeated_limits = "ba_rm", trajectory = "ccc_rm_ustat")
    )
  )
}

test_that("one protocol fits wide agreement and shuffled long repeated data", {
  d <- set_layout_data()
  input <- d[c("paired", "repeated")]
  before <- unserialize(serialize(input, NULL))
  protocol <- set_layout_protocol()
  fit <- fit_methods(input, protocol)
  expect_identical(input, before)
  expect_identical(names(fit), c("limits", "ccc", "within", "repeated_limits", "trajectory"))
  info <- summary(fit, type = "diagnostics")
  expect_identical(info$dataset, rep(c("paired", "repeated"), c(2, 3)))
  expect_identical(info$method_set, rep(c("agreement", "repeated"), c(2, 3)))
  expect_identical(info$prepared_layout, c("wide", "wide", "wide", "long", "long"))
  expect_equal(info$n_input, c(31, 31, 160, 160, 160))
  expect_equal(info$n_prepared, c(31, 31, 80, 160, 160))
  expect_true(all(info$status == "success"))
  # Compare the within-plot association against the pre-reshape measurements.
  refs <- list(
    limits = ba(d$paired$b, d$paired$a),
    ccc = ccc(d$paired),
    within = rmcorr(d$panel, subject = "id", response = c("a", "b")),
    repeated_limits = ba_rm(d$repeated, "value", "id", "device", "visit"),
    trajectory = ccc_rm_ustat(d$repeated, "value", "id", "device", "visit")
  )
  for (nm in names(refs)) {
    expect_equal(estimate(extract_fit(fit, nm)), estimate(refs[[nm]]), info = nm)
  }
  expect_equal(unname(estimate(fit$limits)$bias), mean(d$paired$b - d$paired$a))
  expect_equal(unname(estimate(fit$repeated_limits)$bias), mean(d$panel$a - d$panel$b))
  # Reverse both input and row order. Results must be keyed by names and IDs.
  other <- fit_methods(lapply(rev(input), function(x) x[rev(seq_len(nrow(x))), ]), protocol)
  for (nm in names(refs)) {
    expect_equal(estimate(other[[nm]]), estimate(fit[[nm]]), tolerance = 1e-7, info = nm)
  }
})

test_that("a single protocol isolates reshaping, grouping and failures by dataset", {
  d <- set_layout_data()
  input <- d[c("paired", "repeated")]
  input$paired$site <- rep(c("west", "east"), length.out = 31)
  protocol <- set_layout_protocol()
  protocol$agreement <- method_set(
    list(limits = method_spec("ba", vars = c("b", "a")), ccc = "ccc"),
    dataset = "paired", vars = c("a", "b"), group_by = "site")
  fit <- fit_methods(input, protocol)
  expect_equal(summary(fit, type = "design")$n_tasks, c(2, 2, 1, 1, 1))
  for (site in c("west", "east")) {
    g <- input$paired[input$paired$site == site, ]
    obj <- extract_fit(fit, "limits", group = list(site = site))
    expect_equal(estimate(obj)$bias, mean(g$b - g$a))
  }
  other <- input
  other$repeated$value[other$repeated$device == "b"] <-
    other$repeated$value[other$repeated$device == "b"] + 50
  changed <- fit_methods(other, protocol)
  expect_identical(changed$limits, fit$limits)
  expect_identical(changed$ccc, fit$ccc)
  expect_equal(estimate(changed$repeated_limits)$bias - estimate(fit$repeated_limits)$bias, -50)
  bad <- input
  bad$repeated <- rbind(bad$repeated, bad$repeated[1, ])
  expect_error(fit_methods(bad, protocol), "duplicate")
  partial <- suppressWarnings(fit_methods(bad, protocol, on_error = "continue"))
  expect_identical(partial$limits, fit$limits)
  expect_identical(partial$ccc, fit$ccc)
  expect_s3_class(partial$within, "matrixCorr_failed_fit")
  diag <- summary(partial, type = "diagnostics")
  expect_true(all(diag$dataset[diag$status == "failed"] == "repeated"))
  input$repeated$visit <- NULL
  expect_error(fit_methods(input, protocol), "visit")
})
