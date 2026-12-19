# Correlations between two sets of columns. The oracle is stats::cor(x, y).

cross_data <- function(n, px, py, seed) {
  set.seed(seed)
  x <- matrix(rnorm(n * px), n, px, dimnames = list(NULL, paste0("x", seq_len(px))))
  y <- matrix(rnorm(n * py), n, py, dimnames = list(NULL, paste0("y", seq_len(py))))
  y[, 1] <- x[, 1] + rnorm(n, sd = 0.3)
  y[, py] <- -x[, px] + rnorm(n, sd = 0.5)
  list(x = x, y = y)
}

test_that("the cross matrix equals stats::cor(x, y) on awkward columns", {
  d <- cross_data(50, 7, 5, 1)
  d$x[, 2] <- d$x[, 2] + 1e8
  d$y[, 3] <- d$y[, 3] * 1e-150
  d$x[, 4] <- round(d$x[, 4])
  d$y[, 2] <- 5
  fit <- pearson_corr(d$x, y = d$y)
  expect_identical(dim(fit), c(7L, 5L))
  expect_identical(dimnames(fit), list(colnames(d$x), colnames(d$y)))
  oracle <- suppressWarnings(stats::cor(d$x, d$y))
  expect_equal(unclass(estimate(fit)), oracle, tolerance = 1e-12)
  # No structural classification is recorded for a rectangular result.
  expect_identical(attr(fit, "psd_status", exact = TRUE), "unknown")
  expect_equal(unclass(estimate(pearson_corr(d$x[, 1, drop = FALSE], y = d$y[, 1, drop = FALSE]))),
               stats::cor(d$x[, 1, drop = FALSE], d$y[, 1, drop = FALSE]), tolerance = 1e-12)
})

test_that("thresholded cross output equals the filtered dense result", {
  d <- cross_data(40, 300, 260, 2)
  dense <- stats::cor(d$x, d$y)
  for (threads in c(1L, 2L)) {
    edges <- pearson_corr(d$x, y = d$y, output = "edge_list", threshold = 0.4, n_threads = threads)
    keep <- which(abs(dense) >= 0.4, arr.ind = TRUE)
    expect_equal(nrow(edges), nrow(keep))
    expect_equal(edges$value, dense[cbind(match(edges$row, colnames(d$x)),
                                          match(edges$col, colnames(d$y)))], tolerance = 1e-12)
  }
  sparse <- pearson_corr(d$x, y = d$y, output = "sparse", threshold = 0.4)
  expect_identical(dim(sparse), c(300L, 260L))
  m <- as.matrix(sparse)
  expect_equal(m[abs(dense) >= 0.4], dense[abs(dense) >= 0.4], tolerance = 1e-12)
  expect_true(all(m[abs(dense) < 0.4] == 0))
})

test_that("y = x gives the square result with each pair twice", {
  d <- cross_data(30, 6, 2, 3)
  square <- pearson_corr(d$x)
  cross <- pearson_corr(d$x, y = d$x)
  expect_equal(unclass(estimate(cross)), unclass(estimate(square)), tolerance = 1e-12)
  edges <- pearson_corr(d$x, y = d$x, output = "edge_list", threshold = 0.05)
  dense <- stats::cor(d$x)
  expect_equal(nrow(edges), sum(abs(dense) >= 0.05))
  expect_warning(pearson_corr(d$x, y = d$x, diag = FALSE), "no effect")
})

test_that("cross intervals, pairwise deletion and significance thresholds match the square result", {
  d <- cross_data(35, 4, 3, 4)
  z <- cbind(d$x, d$y)
  xi <- 1:4
  yi <- 5:7
  for (method in c("fisher", "jackknife")) {
    cross <- pearson_corr(d$x, y = d$y, ci = TRUE, ci_method = method)
    square <- pearson_corr(z, ci = TRUE, ci_method = method)
    expect_equal(ci(cross)$lwr.ci, ci(square)$lwr.ci[xi, yi], tolerance = 1e-12)
    expect_equal(ci(cross)$upr.ci, ci(square)$upr.ci[xi, yi], tolerance = 1e-12)
  }
  boot <- pearson_corr(d$x, y = d$y, ci = TRUE, ci_method = "bca", n_boot = 199, seed = 3)
  boot_square <- pearson_corr(z, ci = TRUE, ci_method = "bca", n_boot = 199, seed = 3)
  expect_equal(ci(boot)$lwr.ci, ci(boot_square)$lwr.ci[xi, yi], tolerance = 1e-12)

  d$x[3, 2] <- NA
  pw <- pearson_corr(d$x, y = d$y, na_method = "pairwise")
  expect_equal(unclass(estimate(pw)), stats::cor(d$x, d$y, use = "pairwise.complete.obs"),
               tolerance = 1e-12)
  cc <- pearson_corr(d$x, y = d$y, na_method = "complete")
  keep <- stats::complete.cases(d$x, d$y)
  expect_equal(unclass(estimate(cc)), stats::cor(d$x[keep, ], d$y[keep, ]), tolerance = 1e-12)
  expect_equal(attr(cc, "n_complete"), sum(keep))

  d <- cross_data(40, 30, 25, 5)
  r <- stats::cor(d$x, d$y)
  p <- 2 * stats::pt(-abs(r) * sqrt(38 / (1 - r^2)), 38)
  q <- pearson_corr(d$x, y = d$y, output = "edge_list", threshold_fdr = 0.1)
  expect_equal(nrow(q), sum(stats::p.adjust(p, "BH") <= 0.1))
  expect_equal(attr(q, "n_tests"), length(p))
  sig <- pearson_corr(d$x, y = d$y, output = "edge_list", threshold_p = 0.01)
  expect_equal(nrow(sig), sum(p <= 0.01))
  with_ci <- pearson_corr(d$x, y = d$y, output = "edge_list", threshold_fdr = 0.1, ci = TRUE)
  expect_identical(paste(with_ci$row, with_ci$col), paste(q$row, q$col))
})

test_that("sparse x and y give the dense cross result", {
  skip_if_not_installed("Matrix")
  set.seed(6)
  x <- Matrix::rsparsematrix(60, 12, 0.2)
  y <- Matrix::rsparsematrix(60, 9, 0.2)
  fit <- pearson_corr(x, y = y)
  expect_equal(unclass(estimate(fit)), suppressWarnings(stats::cor(as.matrix(x), as.matrix(y))),
               tolerance = 1e-12)
  edges <- pearson_corr(x, y = y, output = "edge_list", threshold = 0.2)
  dense_edges <- pearson_corr(as.matrix(x), y = as.matrix(y), output = "edge_list", threshold = 0.2)
  expect_equal(edges$value, dense_edges$value, tolerance = 1e-12)
  expect_error(pearson_corr(x, y = as.matrix(y)), "sparse")
})

test_that("cross requests with mismatched rows are rejected", {
  d <- cross_data(20, 3, 2, 7)
  expect_error(pearson_corr(d$x, y = d$y[-1, ]), "same number of rows")
})

test_that("the workflow passes a second set of columns to pearson_corr()", {
  set.seed(8)
  d <- data.frame(g = rep(c("a", "b"), each = 30), x1 = rnorm(60), x2 = rnorm(60),
                  y1 = rnorm(60), y2 = rnorm(60))
  d$y1 <- d$y1 + d$x1
  fit <- fit_methods(d, list(cross = method_spec("pearson", y = c("y1", "y2")),
                             square = method_spec("spearman")), group_by = "g")
  est <- tidy(fit)
  cross <- est[est$name == "cross" & est$g == "a", ]
  direct <- pearson_corr(d[d$g == "a", c("x1", "x2")], y = d[d$g == "a", c("y1", "y2")])
  expect_equal(nrow(cross), 4L)
  expect_equal(sort(cross$estimate), sort(as.vector(unclass(estimate(direct)))), tolerance = 1e-12)
  expect_equal(sum(est$name == "square" & est$g == "a"), 6L)

  single <- fit_methods(d[, -1], method_spec("pearson", vars = "x1", y = c("y1", "y2"),
                                             ci = TRUE, ci_method = "jackknife"))
  expect_equal(nrow(tidy(single)), 2L)
  inherited <- fit_methods(d[, -1], method_spec("pearson"), defaults = list(y = c("y1", "y2")))
  expect_equal(nrow(tidy(inherited)), 4L)
  expect_error(fit_methods(d, method_spec("pearson", y = "missing_column")), "missing_column")
})

test_that("y is the second argument, as in the other estimators with y", {
  expect_identical(names(formals(pearson_corr))[1:3], c("data", "y", "na_method"))
  set.seed(4)
  X <- matrix(stats::rnorm(60), 20, 3, dimnames = list(NULL, c("a", "b", "c")))
  Y <- matrix(stats::rnorm(40), 20, 2, dimnames = list(NULL, c("u", "v")))
  expect_identical(pearson_corr(X, Y), pearson_corr(X, y = Y))
  expect_equal(unclass(pearson_corr(X, Y)), stats::cor(X, Y), ignore_attr = TRUE)
  expect_error(pearson_corr(X, "pairwise"), "na_method = \"pairwise\"", fixed = TRUE)
  expect_error(pearson_corr(X, TRUE), "by name", fixed = TRUE)
})
