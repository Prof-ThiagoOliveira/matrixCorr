preparation_measurements <- function() {
  data.frame(
    subject = rep(sprintf("S%02d", 1:6), each = 3),
    time = rep(1:3, times = 6),
    gender = factor(rep(c("Female", "Male"), each = 9), levels = c("Female", "Male")),
    uav = c(10, 12, 13, 11, 12, 14, 9, 10, 12, 20, 21, 23, 19, 22, 24, 18, 20, 22),
    manual = c(9.5, 11.4, 12.8, 10.6, 11.7, 13.5, 8.8, 9.9, 11.6, 19.2, 20.5, 22.4, 18.6, 21.3, 23.5, 17.7, 19.4, 21.6),
    sensor = c(10.4, 12.2, 13.1, 11.2, 12.4, 14.2, 9.3, 10.4, 12.2, 20.3, 21.4, 23.2, 19.4, 22.1, 24.2, 18.2, 20.3, 22.1),
    stringsAsFactors = FALSE
  )
}

test_that("structural facts and group indices are reused inside one call", {
  dat <- preparation_measurements()
  cache <- new.env(parent = emptyenv())
  cache$next_id <- 0L

  first <- .mc_cached_groups(cache, dat, "measurements", "gender")
  second <- .mc_cached_groups(cache, dat, "measurements", "gender")
  expect_identical(first, second)
  expect_identical(first[[1L]]$rows, second[[1L]]$rows)
  expect_true(is.integer(first[[1L]]$id))

  facts <- .mc_structural_facts(cache, dat, "measurements")
  expect_identical(.mc_structural_facts(cache, dat, "measurements"), facts)
  expect_equal(facts$rows, nrow(dat))
  expect_equal(facts$cols, ncol(dat))
  expect_false(facts$double_matrix)
  expect_equal(facts$checks, c("dimensions", "column_names", "numeric_columns"))
  expect_false("validated" %in% names(facts))
  expect_true(all(c("uav", "manual", "sensor", "time") %in% facts$numeric_columns))
  expect_false("gender" %in% facts$numeric_columns)
  expect_false("subject" %in% facts$numeric_columns)
})

test_that("the same measurement selection is reused and can be turned off", {
  dat <- preparation_measurements()
  cache <- new.env(parent = emptyenv())
  vars <- c("uav", "manual", "sensor")
  select_cols <- .mc_select_cols
  selections <- 0L
  local_mocked_bindings(.mc_select_cols = function(...) {
    selections <<- selections + 1L
    select_cols(...)
  })

  expect_equal(.mc_slice_rows(dat, seq_len(nrow(dat))), dat)
  one <- .mc_shared_frame(cache, 1L, dat, vars)
  two <- .mc_shared_frame(cache, 1L, dat, vars)
  expect_equal(one, two)
  expect_equal(selections, 1L)

  other <- .mc_shared_frame(cache, 2L, dat, vars)
  expect_equal(other, one)
  expect_equal(selections, 2L)

  female <- dat[dat$gender == "Female", , drop = FALSE]
  male <- dat[dat$gender == "Male", , drop = FALSE]
  .mc_shared_frame(cache, 3L, female, vars)
  male_frame <- .mc_shared_frame(cache, 4L, male, vars)
  expect_equal(selections, 4L)
  expect_equal(male_frame$uav, male$uav)

  old <- options(matrixCorr.share_preparation = FALSE)
  on.exit(options(old), add = TRUE)
  expect_equal(.mc_slice_rows(dat, seq_len(nrow(dat))), dat)
  .mc_shared_frame(cache, 1L, dat, vars)
  expect_equal(selections, 5L)
})

test_that("shared preparation matches native estimators and the private-copy path", {
  dat <- preparation_measurements()
  methods <- list(
    pearson = method_spec("pearson", ci = TRUE),
    spearman = method_spec("spearman", ci = TRUE),
    kendall = method_spec("kendall", ci = TRUE),
    concordance = method_spec("ccc", ci = TRUE),
    agreement = method_spec("ba"),
    reliability = method_spec(
      "icc",
      model = "twoway_mixed",
      type = "consistency",
      unit = "single",
      scope = "overall",
      ci = TRUE
    )
  )
  shared <- suppressWarnings(fit_methods(
    dat,
    vars = c("uav", "manual", "sensor"),
    design = list(subject = "subject"),
    methods = methods
  ))
  old <- options(matrixCorr.share_preparation = FALSE)
  on.exit(options(old), add = TRUE)
  private <- suppressWarnings(fit_methods(
    dat,
    vars = c("uav", "manual", "sensor"),
    design = list(subject = "subject"),
    methods = methods
  ))
  cols <- dat[, c("uav", "manual", "sensor")]
  expect_equal(shared$pearson, pearson_corr(cols, ci = TRUE))
  expect_equal(shared$concordance, ccc(cols, ci = TRUE))
  expect_equal(shared$spearman, spearman_rho(cols, ci = TRUE))
  expect_equal(shared$kendall, kendall_tau(cols, ci = TRUE))
  expect_equal(shared$agreement, ba(cols))
  expect_equal(
    shared$reliability,
    icc(
      cols,
      model = "twoway_mixed",
      type = "consistency",
      unit = "single",
      scope = "overall",
      ci = TRUE
    )
  )
  for (name in names(methods)) {
    expect_identical(shared[[name]], private[[name]], info = name)
  }
  expect_null(attr(shared, "tasks")[[1L]]$group_id)
})

test_that("private preparation preserves automatic row names in complete-case fits", {
  data <- preparation_measurements()
  data$uav[1L] <- NA_real_
  vars <- c("uav", "manual", "sensor")
  spec <- method_spec("rmcorr", vars = vars, subject = "subject", keep_data = TRUE,
                      na_method = "complete", ci_method = "none")
  old <- options(matrixCorr.share_preparation = FALSE)
  on.exit(options(old), add = TRUE)
  private <- fit_methods(data, methods = spec)
  options(matrixCorr.share_preparation = TRUE)
  shared <- fit_methods(data, methods = spec)
  native <- rmcorr(data, response = vars, subject = "subject", keep_data = TRUE,
                   na_method = "complete", ci_method = "none")
  expect_identical(private$rmcorr, native)
  expect_identical(shared$rmcorr, native)
})

test_that("default point matrices share validation without changing native results", {
  dat <- preparation_measurements()
  measures <- c("uav", "manual", "sensor")
  native <- list(pearson = pearson_corr, spearman = spearman_rho, ccc = ccc)
  # Validation is shared between single-threaded fits.
  old <- options(matrixCorr.threads = 1L)
  on.exit(options(old), add = TRUE)
  validation <- validate_corr_input
  calls <- 0L
  local_mocked_bindings(validate_corr_input = function(...) {
    calls <<- calls + 1L
    validation(...)
  })
  for (multiplier in c(1, 1e-180, 1e180)) {
    x <- dat[measures] * multiplier
    x$gender <- dat$gender
    reference <- lapply(native, function(fit) lapply(split(x[measures], x$gender), fit))
    calls <- 0L
    fit <- fit_methods(x, names(native), vars = measures, group_by = "gender")
    expect_identical(calls, 2L)
    for (name in names(native)) {
      expect_identical(unname(lapply(fit[[name]], identity)), unname(reference[[name]]))
    }
  }
})
