# Regression tests for defects confirmed against commit 971ea5b.
# Each example is small enough to run inside the package suite.

panel <- function() {
  data.frame(
    x = c(1, 2, 3, 4, 5, 6),
    y = c(1.2, 2.4, 2.7, 4.4, 5.1, 6.3),
    stringsAsFactors = FALSE
  )
}

test_that("distinct numeric values that print alike stay in different groups", {
  g <- c(1, 1, 1 + 2^-52, 1 + 2^-52)
  dat <- data.frame(x = c(1, 2, 3, 4), y = c(4, 1, 2, 5), g = g)
  fits <- fit_methods(dat, vars = c("x", "y"), methods = "pearson", group_by = "g")
  expect_s3_class(fits$pearson, "matrixCorr_grouped_fit")
  keys <- attr(fits$pearson, "keys")
  expect_equal(nrow(keys), 2L)
  expect_false(identical(keys$g[[1L]], keys$g[[2L]]))
  first <- extract_fit(fits, name = "pearson", group = list(g = 1))
  second <- extract_fit(fits, name = "pearson", group = list(g = 1 + 2^-52))
  expect_equal(first, pearson_corr(dat[1:2, c("x", "y")]))
  expect_equal(second, pearson_corr(dat[3:4, c("x", "y")]))
  expect_false(isTRUE(all.equal(first, second)))
})

test_that("a character grouping value survives beside a factor of the same name", {
  left <- data.frame(
    x = 1:4, y = 2:5,
    gender = factor(c("F", "F", "M", "M"))
  )
  right <- data.frame(
    x = 1:4, y = 5:2,
    gender = c("F", "F", "M", "M")
  )
  fits <- fit_methods(
    list(left = left, right = right),
    methods = list(
      left = method_spec("pearson", dataset = "left", vars = c("x", "y"), group_by = "gender"),
      right = method_spec("pearson", dataset = "right", vars = c("x", "y"), group_by = "gender")
    )
  )
  tab <- tidy(fits)
  expect_false(anyNA(tab$gender))
  expect_setequal(as.character(tab$gender), c("F", "M"))
  expect_equal(
    extract_fit(fits, name = "right", group = list(gender = "M")),
    pearson_corr(right[right$gender == "M", c("x", "y")])
  )
})

test_that("one observed group remains a grouped fit", {
  dat <- panel()
  dat$gender <- "F"
  fits <- fit_methods(dat, vars = c("x", "y"), methods = "pearson", group_by = "gender")
  expect_s3_class(fits$pearson, "matrixCorr_grouped_fit")
  expect_equal(
    extract_fit(fits, name = "pearson", group = list(gender = "F")),
    pearson_corr(dat[, c("x", "y")])
  )
})

test_that("a seed outside the 32-bit range is rejected before coercion", {
  dat <- panel()
  expect_error(
    fit_methods(dat, vars = c("x", "y"), methods = "pearson", seed = 2147483648),
    "32-bit"
  )
  expect_error(
    fit_methods(dat, vars = c("x", "y"), methods = "pearson", seed = 1.5),
    "32-bit"
  )
  expect_error(
    fit_methods(dat, vars = c("x", "y"), methods = "pearson", seed = NA_real_),
    "32-bit"
  )
  expect_s3_class(
    fit_methods(dat, vars = c("x", "y"), methods = "pearson", seed = 2147483647),
    "matrixCorr_fitset"
  )
})

test_that("max_rows accepts only a positive whole number", {
  fits <- fit_methods(panel(), vars = c("x", "y"), methods = "pearson")
  expect_error(tidy(fits, max_rows = 1.5), "whole number")
  expect_error(tidy(fits, max_rows = NA_real_), "whole number")
  expect_error(tidy(fits, max_rows = NaN), "whole number")
  expect_error(tidy(fits, max_rows = Inf), "whole number")
  expect_error(tidy(fits, max_rows = 0), "whole number")
  one <- suppressWarnings(tidy(fits, max_rows = 1L))
  expect_equal(nrow(one), 1L)
})

test_that("contradictory plotting selectors do not choose a specification", {
  dat <- panel()
  fits <- fit_methods(
    dat,
    vars = c("x", "y"),
    methods = list(pearson = "pearson", ccc = "ccc")
  )
  expect_error(
    plot(fits, name = "pearson", estimator = "ccc", type = "native"),
    "no task matches"
  )
})

test_that("an overall ICC estimate plot contains only the requested coefficient", {
  ratings <- data.frame(
    r1 = c(1, 2, 3, 4, 5, 6),
    r2 = c(1.1, 1.8, 3.2, 3.9, 5.2, 6.1),
    r3 = c(0.8, 2.2, 2.7, 4.4, 4.8, 5.9)
  )
  fits <- fit_methods(
    ratings,
    methods = method_spec(
      "icc",
      model = "twoway_mixed",
      type = "consistency",
      unit = "single",
      scope = "overall"
    )
  )
  drawn <- plot(fits, type = "estimates")
  expect_equal(nrow(drawn$data), 1L)
  expect_true(all(drawn$data$selected %in% TRUE))
  expect_false(any(grepl("^ICC1$", drawn$data$statistic)))
})

test_that("shared defaults cannot pass data or the paired columns", {
  dat <- panel()
  expect_error(
    fit_methods(dat, vars = c("x", "y"), methods = "pearson", defaults = list(data = dat)),
    "supplied by the workflow"
  )
  expect_error(
    fit_methods(dat, vars = c("x", "y"), methods = "ba", defaults = list(group1 = dat$x)),
    "supplied by the workflow"
  )
})

test_that("a preparation failure is recorded when estimation is allowed to continue", {
  assign(
    "[.mc_bad_slice",
    function(x, i, j, ..., drop = FALSE) {
      stop("slice failed during preparation", call. = FALSE)
    },
    envir = .GlobalEnv
  )
  on.exit(rm("[.mc_bad_slice", envir = .GlobalEnv), add = TRUE)
  dat <- panel()
  dat$g <- rep(c("A", "B"), each = 3)
  class(dat) <- c("mc_bad_slice", "data.frame")
  fits <- fit_methods(
    dat,
    vars = c("x", "y"),
    methods = "pearson",
    group_by = "g",
    on_error = "continue"
  )
  diagnostics <- summary(fits, type = "diagnostics")
  expect_true(all(diagnostics$status == "failed"))
  expect_match(paste(diagnostics$error, collapse = " "), "slice failed during preparation")
  expect_error(estimate(fits), "slice failed during preparation")
})

test_that("sparse pair counts are unique off-diagonal pairs and the object stays sparse", {
  set.seed(1)
  wide <- matrix(rnorm(80), 10, 8, dimnames = list(NULL, paste0("v", 1:8)))
  native <- pearson_corr(wide, output = "sparse", threshold = 0, diag = TRUE)
  fits <- fit_methods(
    wide,
    methods = method_spec("pearson", output = "sparse", threshold = 0, diag = TRUE)
  )
  expect_true(inherits(fits$pearson, "sparseMatrix"))
  expect_identical(fits$pearson, native)
  text <- paste(capture.output(summary(fits)), collapse = "\n")
  expect_match(text, "28 off-diagonal pairs")
  expect_match(text, "stored entries")
  expect_false(grepl("64 off-diagonal", text, fixed = TRUE))
})

test_that("a failed task stays identifiable and is not replaced by another estimator", {
  dat <- data.frame(subject = 1, x = 1:4, y = 2:5)
  fits <- fit_methods(
    dat,
    vars = c("x", "y"),
    design = list(subject = "subject"),
    on_error = "continue",
    methods = list(association = "pearson", within = "rmcorr")
  )
  diagnostics <- summary(fits, type = "diagnostics")
  expect_true(any(diagnostics$status == "failed" & diagnostics$name == "within"))
  expect_error(estimate(fits, name = "within"), "two distinct subjects")
  extracted <- suppressWarnings(estimate(fits))
  expect_s3_class(extracted$within, "matrixCorr_failed_fit")
  expect_equal(
    extracted$association,
    estimate(pearson_corr(dat[, c("x", "y")]))
  )
  expect_false(inherits(extracted$within, "rmcorr"))
})

test_that("repeated-measures Bland-Altman reports the method levels", {
  long <- data.frame(
    subject = rep(1:6, each = 4),
    time = rep(1:2, 12),
    method = rep(rep(c("UAV", "Manual"), each = 2), 6),
    y = rep(c(1, 2, 3, 4, 6, 7, 1.4, 1.8, 3.1, 4.2, 5.5, 7.4), length.out = 24)
  )
  fits <- fit_methods(
    long,
    methods = method_spec(
      "ba_rm",
      response = "y",
      subject = "subject",
      method = "method",
      time = "time"
    )
  )
  tab <- tidy(fits)
  levels <- levels(droplevels(factor(long$method)))
  expect_equal(unique(tab$item1), levels[[1L]])
  expect_equal(unique(tab$item2), levels[[2L]])
  expect_false(any(tab$item1 == "y", na.rm = TRUE))
})

test_that("estimate() keeps the historical Bland-Altman columns at native precision", {
  x <- c(1, 2, 3, 4, 6, 7)
  y <- c(1.4, 1.8, 3.1, 4.2, 5.5, 7.4)
  fit <- ba(x, y)
  est <- estimate(fit)
  expect_equal(
    setdiff(names(est), c("item1", "item2")),
    c("n_obs", "bias", "sd_loa", "loa_low", "loa_up", "width", "loa_multiplier")
  )
  expect_equal(est$bias, as.numeric(fit$mean.diffs))
  expect_equal(est$loa_low, as.numeric(fit$lower.limit))
  expect_equal(est$loa_up, as.numeric(fit$upper.limit))
  expect_equal(est$n_obs, as.numeric(fit$based.on))
  expect_equal(est$sd_loa, as.numeric(fit$critical.diff) / as.numeric(fit$loa_multiplier))
  expect_equal(est$width, as.numeric(fit$upper.limit - fit$lower.limit))
  expect_equal(est$loa_multiplier, as.numeric(fit$loa_multiplier))
  expect_false(isTRUE(all.equal(est$bias, summary(fit)$bias)))
})

test_that("preparation cache keys do not collide on an embedded delimiter", {
  expect_false(identical(
    matrixCorr:::.mc_cache_key(c("a", "b\rc")),
    matrixCorr:::.mc_cache_key(c("a\rb", "c"))
  ))
})

test_that("tasks do not receive another dataset, group, or cached frame", {
  snow <- data.frame(
    x = 1:8,
    y = 2 * (1:8),
    gender = rep(c("F", "M"), each = 4)
  )
  other <- data.frame(
    x = 1:8,
    y = -(1:8),
    gender = rep(c("F", "M"), each = 4)
  )
  fits <- fit_methods(
    list("site\u2603" = snow, "a\rb" = other),
    methods = list(
      snow = method_spec(
        "pearson", dataset = "site\u2603", vars = c("x", "y"), group_by = "gender"
      ),
      other = method_spec(
        "pearson", dataset = "a\rb", vars = c("x", "y"), group_by = "gender"
      )
    )
  )
  expect_equal(
    extract_fit(fits, name = "snow", group = list(gender = "F")),
    pearson_corr(snow[snow$gender == "F", c("x", "y")])
  )
  expect_equal(
    extract_fit(fits, name = "other", group = list(gender = "M")),
    pearson_corr(other[other$gender == "M", c("x", "y")])
  )
  expect_false(isTRUE(all.equal(
    extract_fit(fits, name = "snow", group = list(gender = "F")),
    extract_fit(fits, name = "other", group = list(gender = "F"))
  )))
})

test_that("shared and private preparation agree for a deterministic workflow", {
  dat <- panel()
  old <- getOption("matrixCorr.share_preparation")
  on.exit(options(matrixCorr.share_preparation = old), add = TRUE)
  options(matrixCorr.share_preparation = TRUE)
  shared <- fit_methods(
    dat,
    vars = c("x", "y"),
    methods = list(pearson = "pearson", ccc = "ccc", ba = "ba")
  )
  options(matrixCorr.share_preparation = FALSE)
  private <- fit_methods(
    dat,
    vars = c("x", "y"),
    methods = list(pearson = "pearson", ccc = "ccc", ba = "ba")
  )
  expect_identical(shared$pearson, private$pearson)
  expect_identical(shared$ccc, private$ccc)
  expect_identical(shared$ba, private$ba)
  expect_identical(shared$pearson, pearson_corr(dat[, c("x", "y")]))
  expect_identical(shared$ccc, ccc(dat[, c("x", "y")]))
  expect_identical(shared$ba, ba(dat$x, dat$y))
})

test_that("reordered stochastic specifications keep their own results", {
  dat <- data.frame(
    subject = rep(1:8, each = 2),
    x = c(1, 1.2, 2, 2.1, 3, 2.8, 4, 4.4, 5, 4.7, 6, 6.2, 7, 6.6, 8, 8.3),
    y = c(1.1, 1.4, 1.8, 2.4, 2.6, 3.1, 3.8, 4.2, 4.6, 5.1, 5.4, 6.1, 6.5, 7.2, 7.4, 8.1)
  )
  spec <- function(nm) {
    method_spec(
      "rmcorr",
      vars = c("x", "y"),
      subject = "subject",
      ci_method = "bootstrap",
      n_boot = 15L,
      name = nm
    )
  }
  forward <- fit_methods(
    dat,
    design = list(subject = "subject"),
    seed = 11L,
    methods = list(first = spec("first"), second = spec("second"))
  )
  reverse <- fit_methods(
    dat,
    design = list(subject = "subject"),
    seed = 11L,
    methods = list(second = spec("second"), first = spec("first"))
  )
  expect_identical(forward$first, reverse$first)
  expect_identical(forward$second, reverse$second)
})

test_that("task identities do not collide when a name contains the separator", {
  left <- matrixCorr:::.mc_cache_key(c("pearson", "pearson", "gender", "character=a\037b"))
  right <- matrixCorr:::.mc_cache_key(c("pearson\037pearson", "gender", "character=a", "b"))
  expect_false(identical(left, right))
  dat <- panel()
  dat$g <- c("a\037b", "a\037b", "a", "a", "b", "b")
  fits <- fit_methods(dat, vars = c("x", "y"), methods = "pearson", group_by = "g")
  ids <- vapply(attr(fits, "tasks"), `[[`, "", "task_id")
  expect_equal(length(unique(ids)), length(ids))
  expect_equal(
    extract_fit(fits, name = "pearson", group = list(g = "a\037b")),
    pearson_corr(dat[dat$g == "a\037b", c("x", "y")])
  )
})

test_that("repeated-measures method labels follow factor level order", {
  long <- data.frame(
    subject = rep(1:6, each = 4),
    time = rep(1:2, 12),
    method = factor(rep(rep(c("UAV", "Manual"), each = 2), 6), levels = c("UAV", "Manual")),
    y = rep(c(1, 2, 3, 4, 6, 7, 1.4, 1.8, 3.1, 4.2, 5.5, 7.4), length.out = 24)
  )
  native <- ba_rm(long, response = "y", subject = "subject", method = "method", time = "time")
  fits <- fit_methods(
    long,
    methods = method_spec(
      "ba_rm", response = "y", subject = "subject", method = "method", time = "time"
    )
  )
  expect_identical(fits[[1L]], native)
  tab <- tidy(fits)
  expect_equal(unique(tab$item1), "UAV")
  expect_equal(unique(tab$item2), "Manual")
  expect_equal(unique(tab$estimate[tab$statistic == "bias"]), as.numeric(native$mean.diffs))
  expect_false(identical(unique(tab$item1), "Manual"))
})

test_that("missing grouping values and conflicting roles stop before estimation", {
  dat <- panel()
  dat$gender <- c("F", "F", NA, "M", "M", "M")
  expect_error(
    fit_methods(dat, vars = c("x", "y"), methods = "pearson", group_by = "gender"),
    "missing grouping value"
  )
  expect_error(
    fit_methods(
      dat,
      vars = c("x", "y"),
      design = list(subject = "x"),
      methods = "pearson"
    ),
    "design or grouping"
  )
})
