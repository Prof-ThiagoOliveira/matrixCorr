panel_measurements <- function() {
  data.frame(
    subject = rep(sprintf("S%02d", 1:6), each = 3),
    time = rep(1:3, times = 6),
    gender = factor(rep(c("Female", "Male"), each = 9), levels = c("Female", "Male")),
    uav = c(
      10, 12, 13, 11, 12, 14, 9, 10, 12,
      20, 21, 23, 19, 22, 24, 18, 20, 22
    ),
    manual = c(
      9.5, 11.4, 12.8, 10.6, 11.7, 13.5, 8.8, 9.9, 11.6,
      19.2, 20.5, 22.4, 18.6, 21.3, 23.5, 17.7, 19.4, 21.6
    ),
    sensor = c(
      10.4, 12.2, 13.1, 11.2, 12.4, 14.2, 9.3, 10.4, 12.2,
      20.3, 21.4, 23.2, 19.4, 22.1, 24.2, 18.2, 20.3, 22.1
    ),
    stringsAsFactors = FALSE
  )
}

test_that("an ungrouped workflow matches the native calls", {
  dat <- panel_measurements()
  fits <- suppressWarnings(fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject", time = "time"),
    methods = c("pearson", "spearman", "kendall", "ccc", "rmcorr", "ba")
  ))
  ba_task <- Filter(function(task) task$estimator == "ba", attr(fits, "tasks"))[[1L]]
  expect_match(ba_task$warnings, "independent observational pairs")

  expect_equal(fits$pearson, pearson_corr(dat[, c("uav", "manual")]))
  expect_equal(fits$spearman, spearman_rho(dat[, c("uav", "manual")]))
  expect_equal(fits$kendall, kendall_tau(dat[, c("uav", "manual")]))
  expect_equal(fits$ccc, ccc(dat[, c("uav", "manual")]))
  expect_equal(
    fits$rmcorr,
    rmcorr(dat, response = c("uav", "manual"), subject = "subject")
  )
  expect_equal(fits$ba, ba(dat$uav, dat$manual))
  expect_s3_class(fits$ba, "ba")
  expect_false(inherits(fits$ba, "ba_matrix"))

  pearson_task <- Filter(function(task) task$estimator == "pearson", attr(fits, "tasks"))[[1L]]
  expect_identical(pearson_task$design_consumed, list())
  expect_identical(pearson_task$design_unused$time, "time")
  rm_task <- Filter(function(task) task$estimator == "rmcorr", attr(fits, "tasks"))[[1L]]
  expect_identical(rm_task$design_consumed$subject, "subject")
  expect_identical(rm_task$design_unused$time, "time")
  expect_null(rm_task$design_consumed$time)
})

test_that("variable order is kept and a method can replace the shared selection", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual", "sensor"),
    methods = list(
      association = method_spec("pearson"),
      agreement = method_spec("ba", vars = c("sensor", "manual"))
    )
  )

  expect_identical(colnames(fits$association), c("uav", "manual", "sensor"))
  expect_equal(fits$agreement, ba(dat$sensor, dat$manual))
  expect_equal(fits$agreement$mean.diffs, ba(dat$sensor, dat$manual)$mean.diffs)
  expect_false(isTRUE(all.equal(
    fits$agreement$mean.diffs,
    ba(dat$manual, dat$sensor)$mean.diffs
  )))
})

test_that("a two-column object without vars uses the matrix Bland-Altman method", {
  dat <- panel_measurements()[, c("uav", "manual")]
  fits <- fit_methods(dat, methods = "ba")
  expect_equal(fits$ba, ba(dat))
  expect_s3_class(fits$ba, "ba_matrix")
})

test_that("declared identifiers are not treated as measurements", {
  dat <- panel_measurements()
  dat$subject_id <- rep(1:6, each = 3)
  fits <- fit_methods(
    dat,
    design = list(subject = "subject_id", time = "time"),
    methods = "pearson"
  )
  expect_identical(colnames(fits$pearson), c("uav", "manual", "sensor"))
  expect_error(
    fit_methods(dat, vars = c("subject_id", "uav"), design = list(subject = "subject_id"), methods = "pearson"),
    "design or grouping"
  )
})

test_that("explicit arguments override shared design and contradictions stop", {
  dat <- panel_measurements()
  dat$plot <- dat$subject
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject", time = "time"),
    methods = list(within_plot = method_spec("rmcorr", subject = "plot"))
  )
  expect_equal(
    fits$within_plot,
    rmcorr(dat, response = c("uav", "manual"), subject = "plot")
  )
  expect_error(
    fit_methods(
      dat,
      vars = c("uav", "manual"),
      methods = method_spec("rmcorr", subject = "plot", design = list(subject = "subject"))
    ),
    "design role"
  )
})

test_that("defaults apply only to estimators that declare them", {
  dat <- panel_measurements()[, c("uav", "manual")]
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = c("pearson", "ba"),
    defaults = list(ci = TRUE, conf_level = 0.9)
  )
  expect_equal(fits$pearson, pearson_corr(dat, ci = TRUE, conf_level = 0.9))
  expect_equal(fits$ba, ba(dat$uav, dat$manual, conf_level = 0.9))
  ba_task <- Filter(function(task) task$estimator == "ba", attr(fits, "tasks"))[[1L]]
  expect_identical(ba_task$defaults_ignored, "ci")
  expect_false("ci" %in% names(ba_task$args))
  expect_error(fit_methods(dat, methods = "pearson", defaults = list(not_real = TRUE)), "not an argument")
})

test_that("grouped fits reproduce separately subsetted calls", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    methods = c("pearson", "rmcorr"),
    group_by = "gender"
  )

  for (level in levels(dat$gender)) {
    rows <- dat$gender == level
    subset <- dat[rows, , drop = FALSE]
    expect_equal(
      extract_fit(fits, "pearson", group = list(gender = level)),
      pearson_corr(subset[, c("uav", "manual")])
    )
    expect_equal(
      extract_fit(fits, "rmcorr", group = list(gender = level)),
      rmcorr(subset, response = c("uav", "manual"), subject = "subject")
    )
  }
})

test_that("grouping schemes expand to observed combinations only", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = c("pearson", "ccc", "ba"),
    group_by = list(
      overall = character(),
      gender = "gender",
      time = "time",
      gender_time = c("gender", "time")
    )
  )

  expect_length(attr(fits, "tasks"), 36L)
  expect_identical(sum(summary(fits, type = "design")$n_tasks), 36L)
  keys <- attr(fits$pearson, "keys")
  joint <- keys[keys$grouping == "gender_time", c("gender", "time")]
  expect_identical(nrow(joint), 6L)
  expect_identical(as.character(joint$gender), rep(c("Female", "Male"), each = 3))
  expect_identical(joint$time, rep(1:3, times = 2))

  dat$gender <- factor(dat$gender, levels = c("Female", "Male", "Other"))
  sparse_levels <- fit_methods(dat, vars = c("uav", "manual"), methods = "pearson", group_by = "gender")
  expect_length(sparse_levels$pearson, 2L)
})

test_that("method grouping inherits, overrides, or disables the workflow grouping", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    group_by = "gender",
    methods = list(
      association = method_spec("pearson"),
      association_by_time = method_spec("pearson", group_by = "time"),
      overall_agreement = method_spec("ba", group_by = character())
    )
  )

  expect_s3_class(fits$association, "matrixCorr_grouped_fit")
  expect_identical(unique(attr(fits$association, "keys")$grouping), "gender")
  expect_identical(unique(attr(fits$association_by_time, "keys")$grouping), "time")
  expect_s3_class(fits$overall_agreement, "ba")
  expect_equal(fits$overall_agreement, ba(dat$uav, dat$manual))
})

test_that("repeated-measures grouping keeps the native result, including an undefined estimate", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    methods = method_spec("rmcorr", group_by = "time")
  )
  slice <- dat[dat$time == 1L, , drop = FALSE]
  native <- rmcorr(slice, response = c("uav", "manual"), subject = "subject")
  got <- extract_fit(fits, "rmcorr", group = list(time = 1L))
  expect_equal(got, native)
  expect_true(is.na(got$estimate))
  expect_false(inherits(got, "pearson_corr"))

  one_subject <- dat[dat$subject == "S01", , drop = FALSE]
  expect_error(
    rmcorr(one_subject, response = c("uav", "manual"), subject = "subject"),
    "two distinct subjects"
  )
  expect_error(
    fit_methods(
      one_subject,
      vars = c("uav", "manual"),
      design = list(subject = "subject"),
      methods = "rmcorr"
    ),
    "two distinct subjects"
  )
})

test_that("a repeated-measures warning follows the group actually analysed", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    methods = list(pooled = method_spec("pearson", ci = TRUE, group_by = c("gender", "time"))),
    group_by = "gender"
  )
  tasks <- attr(fits, "tasks")
  warned <- vapply(tasks, function(task) length(task$warnings) > 0L, logical(1))
  expect_false(any(warned))

  warned_fit <- suppressWarnings(fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    methods = method_spec("pearson", ci = TRUE)
  ))
  expect_match(attr(warned_fit, "tasks")[[1L]]$warnings, "independent observational pairs")
})

test_that("missing grouping values are a configuration error", {
  dat <- panel_measurements()
  dat$gender[c(1L, 4L)] <- NA
  expect_error(
    fit_methods(dat, vars = c("uav", "manual"), methods = "pearson", group_by = "gender"),
    "2 record"
  )
})

test_that("multiple datasets stay separate", {
  wide <- panel_measurements()
  blocks <- data.frame(
    A = c(1, 2, 3, 4, 5, 6),
    B = c(1.1, 1.8, 3.2, 3.7, 5.1, 6.4),
    C = c(0.7, 2.2, 2.6, 4.1, 4.8, 5.9)
  )
  long <- data.frame(
    y = c(5, 5.4, 6, 6.3, 7, 7.2, 8, 8.4),
    subject = rep(1:2, each = 4),
    method = rep(c("A", "B"), 4),
    time = rep(c(1, 1, 2, 2), 2),
    stringsAsFactors = FALSE
  )
  fits <- fit_methods(
    list(wide = wide, blocks = blocks, long = long),
    methods = list(
      association = method_spec("pearson", dataset = "wide", vars = c("uav", "manual"), ci = TRUE),
      reliability = method_spec(
        "icc",
        dataset = "blocks",
        model = "twoway_mixed",
        type = "consistency",
        unit = "single",
        scope = "overall",
        ci = TRUE
      ),
      repeated_agreement = method_spec(
        "ba_rm",
        dataset = "long",
        design = list(response = "y", subject = "subject", method = "method", time = "time")
      )
    )
  )

  expect_equal(fits$association, pearson_corr(wide[, c("uav", "manual")], ci = TRUE))
  expect_equal(
    fits$reliability,
    icc(blocks, model = "twoway_mixed", type = "consistency", unit = "single", scope = "overall", ci = TRUE)
  )
  expect_equal(
    fits$repeated_agreement,
    ba_rm(long, response = "y", subject = "subject", method = "method", time = "time")
  )
  expect_identical(attr(fits, "tasks")[[2L]]$estimand, "overall_reliability")
  expect_error(
    fit_methods(list(wide = wide, blocks = blocks), methods = "pearson"),
    "must name one"
  )
})

test_that("an unnamed matrix is passed through unchanged", {
  set.seed(4)
  mat <- matrix(rnorm(30), 10, 3)
  fits <- fit_methods(mat, methods = "pearson")
  expect_equal(fits$pearson, pearson_corr(mat))
})

test_that("sparse output is stored as the native sparse object", {
  set.seed(11)
  mat <- matrix(rnorm(40), 20, 4, dimnames = list(NULL, letters[1:4]))
  fits <- fit_methods(
    mat,
    methods = list(screen = method_spec("pearson", output = "sparse", threshold = 0.2))
  )
  reference <- pearson_corr(mat, output = "sparse", threshold = 0.2)
  expect_equal(fits$screen, reference)
  expect_true(inherits(fits$screen, "sparseMatrix"))
  expect_false(is.matrix(fits$screen))
})

test_that("tidy keeps limits of agreement out of the bias interval", {
  dat <- panel_measurements()
  fits <- fit_methods(dat, vars = c("uav", "manual"), methods = "ba")
  table <- tidy(fits)
  points <- estimate(fits$ba)
  intervals <- ci(fits$ba)
  expect_identical(table$statistic, c("bias", "loa_lower", "loa_upper"))
  expect_equal(table$estimate, c(points$bias, points$loa_lower, points$loa_upper))
  expect_equal(table$lwr[table$statistic == "bias"], unname(intervals$bias[["lwr"]]))
  expect_equal(table$lwr[table$statistic == "loa_lower"], unname(intervals$loa_low[["lwr"]]))
  expect_false(isTRUE(all.equal(table$lwr[table$statistic == "bias"], points$loa_lower)))
  expect_equal(points$bias, as.numeric(fits$ba$mean.diffs))
  expect_equal(points$loa_lower, as.numeric(fits$ba$lower.limit))
  expect_equal(points$loa_upper, as.numeric(fits$ba$upper.limit))
})

test_that("tidy selection and truncation happen on the requested rows", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual", "sensor"),
    methods = c("pearson", "ccc"),
    group_by = "gender"
  )
  gender_only <- tidy(fits, grouping = "gender")
  expect_true(all(gender_only$grouping == "gender"))
  pearson_only <- tidy(fits, name = "pearson")
  expect_identical(unique(pearson_only$method), "pearson")
  expect_warning(short <- tidy(fits, max_rows = 2L), "omitted")
  expect_identical(nrow(short), 2L)
  expect_identical(attr(short, "truncated"), TRUE)
  expect_gt(attr(short, "omitted_rows"), 0L)
})

test_that("estimate and ci preserve native extractions", {
  dat <- panel_measurements()[, c("uav", "manual")]
  fits <- fit_methods(dat, methods = list(association = method_spec("pearson", ci = TRUE), agreement = "ba"))
  expect_equal(estimate(fits)$association, estimate(fits$association))
  expect_equal(ci(fits)$association, ci(fits$association))
  expect_s3_class(estimate(fits)$agreement, "data.frame")
})

test_that("plot dispatches to the native fit and can draw dimensionless estimates", {
  dat <- panel_measurements()
  fits <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    methods = list(
      association = method_spec("pearson", ci = TRUE, group_by = "time"),
      agreement = method_spec("ba")
    )
  )
  expect_s3_class(plot(fits, name = "agreement"), "ggplot")
  expect_s3_class(plot(fits, name = "association", type = "estimates"), "ggplot")
  expect_error(plot(fits, name = "agreement", type = "estimates"), "dimensionless")
})

test_that("subsetting keeps metadata and replacement is rejected", {
  dat <- panel_measurements()[, c("uav", "manual")]
  fits <- fit_methods(dat, methods = c("pearson", "ccc", "ba"))
  part <- fits[c("pearson", "ba")]
  expect_s3_class(part, "matrixCorr_fitset")
  expect_named(part, c("pearson", "ba"))
  expect_identical(vapply(attr(part, "tasks"), `[[`, "", "specification"), c("pearson", "ba"))
  expect_equal(part$pearson, fits$pearson)
  expect_error(part$pearson <- 1, "cannot be edited")
  expect_error(part[[1]] <- 1, "cannot be edited")
  expect_error(part[1] <- list(1), "cannot be edited")
})

test_that("a workflow seed is task-specific and restores the generator", {
  dat <- panel_measurements()
  set.seed(99)
  before <- get(".Random.seed", envir = .GlobalEnv)
  fit_methods(dat, vars = c("uav", "manual"), methods = "pearson")
  expect_identical(get(".Random.seed", envir = .GlobalEnv), before)

  one <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    methods = list(
      other = method_spec("pearson"),
      repeated = method_spec("rmcorr", ci_method = "bootstrap", n_boot = 25L)
    ),
    seed = 17L
  )
  two <- fit_methods(
    dat,
    vars = c("uav", "manual"),
    design = list(subject = "subject"),
    methods = list(
      repeated = method_spec("rmcorr", ci_method = "bootstrap", n_boot = 25L),
      later = method_spec("ccc")
    ),
    seed = 17L
  )
  expect_equal(one$repeated$estimate, two$repeated$estimate)
  expect_equal(one$repeated$lwr, two$repeated$lwr)
  expect_identical(get(".Random.seed", envir = .GlobalEnv), before)
})

test_that("native missing-data arguments are forwarded unchanged", {
  dat <- panel_measurements()[, c("uav", "manual")]
  dat$uav[c(1L, 5L)] <- NA
  fits <- fit_methods(
    dat,
    methods = list(
      pairwise = method_spec("pearson", na_method = "pairwise"),
      complete = method_spec("ccc", na_method = "complete")
    )
  )
  expect_equal(fits$pairwise, pearson_corr(dat, na_method = "pairwise"))
  expect_equal(fits$complete, ccc(dat, na_method = "complete"))
})

test_that("a grouped data frame must be ungrouped explicitly", {
  skip_if_not_installed("dplyr")
  dat <- panel_measurements()
  expect_error(
    fit_methods(dplyr::group_by(dat, gender), vars = c("uav", "manual"), methods = "pearson"),
    "already grouped"
  )
  fits <- dat |>
    fit_methods(vars = c("uav", "manual"), methods = "pearson")
  expect_equal(fits$pearson, pearson_corr(dat[, c("uav", "manual")]))
})

test_that("tibbles and data tables use their native subsetting", {
  dat <- panel_measurements()
  skip_if_not_installed("tibble")
  tb <- tibble::as_tibble(dat)
  fits <- fit_methods(tb, vars = c("uav", "manual"), methods = "pearson")
  expect_equal(fits$pearson, pearson_corr(tb[, c("uav", "manual")]))

  skip_if_not_installed("data.table")
  dt <- data.table::as.data.table(dat)
  fits_dt <- fit_methods(dt, vars = c("uav", "manual"), methods = "ccc")
  expect_equal(fits_dt$ccc, ccc(dt[, c("uav", "manual"), with = FALSE]))
})
