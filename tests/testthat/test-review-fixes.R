test_that("default calls use one OpenMP thread", {
  skip_on_cran()
  skip_if_not(file.exists("/proc/self/status"))
  skip_if_not(nzchar(system.file("Meta", package = "matrixCorr")))
  code <- paste(
    "library(matrixCorr)",
    "threads <- function() grep('^Threads', readLines('/proc/self/status'), value = TRUE)",
    "x <- matrix(rnorm(40000), 2000)",
    "before <- threads()",
    "invisible(list(pearson_corr(x), ccc(x), spearman_rho(x), icc(x), bicor(x)))",
    "cat(identical(before, threads()))",
    sep = "; "
  )
  out <- run_rscript(code)
  expect_identical(utils::tail(out, 1L), "TRUE")
})

test_that("the input check restores the thread count", {
  previous <- get_omp_threads()
  on.exit(set_omp_threads(previous), add = TRUE)
  set_omp_threads(3L)
  target <- get_omp_threads()
  validate_corr_input(matrix(rnorm(20), 10))
  expect_identical(get_omp_threads(), target)
  expect_error(validate_corr_input(matrix(c(NA, rnorm(19)), 10)))
  expect_identical(get_omp_threads(), target)
})

test_that("tidy() has no default method, so other packages cannot replace it", {
  exported <- getNamespaceInfo("matrixCorr", "S3methods")
  tidy_classes <- exported[exported[, 1L] == "tidy", 2L]
  expect_false("default" %in% tidy_classes)
  set.seed(11)
  x <- matrix(rnorm(90), 30, 3, dimnames = list(NULL, c("a", "b", "c")))
  k <- matrix(sample(1:3, 90, TRUE), 30, 3)
  fits <- list(
    ccc(x), ccc(x, ci = TRUE), icc(x), icc(x, scope = "overall"),
    cohen_kappa(k), weighted_kappa(k), krippendorff_alpha(k), gwet_ac(k),
    multirater_kappa(k)
  )
  for (fit in fits) {
    expect_true(any(class(fit) %in% tidy_classes))
    expect_s3_class(tidy(fit), "data.frame")
  }
})

test_that("Bland-Altman tables name the pair so that bias is item1 - item2", {
  set.seed(12)
  d <- expand.grid(id = 1:15, time = 1:3, method = c("A", "B", "C"))
  d$y <- rnorm(15, 50, 5)[d$id] + c(0, 5, 9)[d$method] + rnorm(nrow(d), sd = 0.1)
  many <- tidy(ba_rm(d, "y", "id", "method", "time"))
  two <- tidy(ba_rm(droplevels(subset(d, method != "C")), "y", "id", "method", "time"))
  expect_identical(many$item1, c("A", "A", "B"))
  expect_identical(many$item2, c("B", "C", "C"))
  expect_equal(many$bias, c(-5, -9, -4), tolerance = 0.05)
  expect_identical(c(two$item1, two$item2), c("A", "B"))
  expect_equal(two$bias, many$bias[1L], tolerance = 1e-8)

  fit <- ba_rm(d, "y", "id", "method", "time")
  shown <- capture.output(print(fit))
  expect_true(any(grepl("item1 - item2", shown, fixed = TRUE)))
  expect_true(any(grepl("^ *B +C ", shown)))
  p <- plot(fit, pairs = "A - C")
  expect_identical(as.character(unique(p$layers[[1L]]$data$pair)), "A \u2212 C")

  wide <- data.frame(A = rnorm(20, 50, 5))
  wide$B <- wide$A + 5 + rnorm(20, sd = 0.1)
  wide$C <- wide$A + 9 + rnorm(20, sd = 0.1)
  one <- tidy(ba(wide))
  flipped <- tidy(ba(wide, mode = 2L))
  expect_identical(c(one$item1[1L], one$item2[1L]), c("A", "B"))
  expect_identical(c(flipped$item1[1L], flipped$item2[1L]), c("B", "A"))
  expect_equal(one$bias, -flipped$bias)
  expect_true(any(grepl("^ *A +B ", capture.output(print(ba(wide))))))
})

test_that("ccc_rm_reml() needs a time column", {
  d <- expand.grid(id = factor(1:15), rep = 1:3, method = factor(c("A", "B")))
  d$y <- rnorm(15, 0, 2)[d$id] + rnorm(nrow(d))
  expect_error(ccc_rm_reml(d, "y", "id", "method"), "needs `time`", fixed = TRUE)
})

test_that("ccc_rm_ustat() says how many subjects it leaves out", {
  d <- expand.grid(id = 1:12, time = 1:3, method = c("A", "B"))
  d$y <- rnorm(12, 0, 2)[d$id] + rnorm(nrow(d), sd = 0.3)
  expect_no_message(ccc_rm_ustat(d, "y", "id", "method", "time"))
  expect_message(
    fit <- ccc_rm_ustat(d[-c(1, 15), ], "y", "id", "method", "time"),
    "2 of 12 subjects were left out"
  )
  expect_identical(attr(fit, "n_subjects")[1L, 2L], 10L)
})

test_that("a constant column has no sample partial correlation", {
  set.seed(13)
  x <- cbind(a = rnorm(25), b = rnorm(25), c = 2)
  fit <- estimate(pcorr(x))
  expect_true(all(is.na(fit["c", ])) && all(is.na(fit[, "c"])))
  expect_equal(fit["a", "b"], cor(x[, 1L], x[, 2L]), tolerance = 1e-6)
})

test_that("a grouped fit prints its groups without internal codes", {
  set.seed(14)
  d <- data.frame(g = rep(c("x", "y"), each = 15), a = rnorm(30), b = rnorm(30))
  fits <- fit_methods(d, vars = c("a", "b"), group_by = "g",
                      methods = list(r = method_spec("pearson")))
  shown <- capture.output(print(extract_fit(fits, "r")))
  expect_false(any(grepl("task_id|character=", shown)))
  expect_true(any(grepl("(^| )x$", trimws(shown))))
})

test_that("ba_rm() has the direction of ba(), and mode = 2 reverses both", {
  set.seed(15)
  d <- expand.grid(time = 1:4, subject = 1:12, method = c("A", "B", "C"))
  d$y <- rnorm(12, 0, 2)[d$subject] + as.integer(d$method) + rnorm(nrow(d), sd = 0.5)
  two <- droplevels(d[d$method != "C", ])
  fit <- function(data, ...) ba_rm(data, "y", "subject", "method", "time", ...)

  old <- fit(two, mode = 2)
  new <- fit(two)
  expect_identical(new$mode, 1L)
  expect_identical(formals(ba_rm)$mode, formals(ba)$mode)
  expect_equal(sort(old$diffs), sort(two$y[two$method == "B"] - two$y[two$method == "A"]))
  expect_equal(new$diffs, -old$diffs)
  expect_equal(new$mean.diffs, -old$mean.diffs)
  expect_equal(c(new$lower.limit, new$upper.limit), -c(old$upper.limit, old$lower.limit))
  wide <- data.frame(A = two$y[two$method == "A"], B = two$y[two$method == "B"])
  expect_equal(new$mean.diffs, ba(wide$A, wide$B)$mean.diffs, tolerance = 1e-6)
  expect_equal(old$mean.diffs, ba(wide$A, wide$B, mode = 2)$mean.diffs, tolerance = 1e-6)
  expect_identical(unlist(summary(old)[1L, 1:2], use.names = FALSE), c("B", "A"))
  expect_identical(unlist(summary(new)[1L, 1:2], use.names = FALSE), c("A", "B"))

  old3 <- fit(d, include_slope = TRUE, mode = 2)
  new3 <- fit(d, include_slope = TRUE)
  expect_equal(new3$bias, t(old3$bias))
  expect_equal(new3$loa_lower, t(old3$loa_lower))
  expect_equal(new3$loa_upper_ci_high, t(old3$loa_upper_ci_high))
  expect_equal(new3$slope, t(old3$slope))
  labels <- summary(new3)
  expect_equal(labels$bias, -summary(old3)$bias)
  expect_identical(labels$item1, summary(old3)$item2)
  layers <- plot(new3)$layers
  drawn <- Filter(function(layer) "diffs" %in% names(layer$data), layers)[[1L]]$data
  means <- c(tapply(d$y, d$method, mean))
  expect_equal(as.numeric(tapply(drawn$diffs, drawn$pair, mean)),
               unname(means[c("A", "A", "B")] - means[c("B", "C", "C")]))
  expect_error(fit(two, mode = 3), "must be 1 or 2")
})

test_that("a protocol gives ba() and ba_rm() one order", {
  set.seed(16)
  d <- data.frame(plot = rep(1:15, 3), visit = rep(1:3, each = 15), hand = rnorm(45, 200, 10))
  d$uav <- d$hand - 5 + rnorm(45)
  expect_warning(
    fits <- fit_methods(d, vars = c("uav", "hand"),
      design = list(subject = "plot", time = "visit"),
      methods = list(once = "ba", repeated = "ba_rm",
                     reversed = method_spec("ba_rm", mode = 2))),
    "repeated observations"
  )
  out <- as.data.frame(tidy(fits))
  bias <- out[out$statistic %in% "bias", ]
  bias <- bias[match(c("once", "repeated", "reversed"), bias$name), ]
  expect_identical(bias$item1, c("uav", "uav", "hand"))
  expect_identical(bias$item2, c("hand", "hand", "uav"))
  expect_equal(bias$estimate, c(-5, -5, 5), tolerance = 0.1)
})
