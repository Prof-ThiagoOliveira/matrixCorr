# pearson_corr() on a dgCMatrix. The oracle is pearson_corr() on the same
# data stored dense.

skip_if_not_installed("Matrix")

sparse_case <- function(n, p, density, seed) {
  set.seed(seed)
  S <- Matrix::rsparsematrix(n, p, density)
  colnames(S) <- paste0("V", seq_len(p))
  S
}

expect_dense_equal <- function(S, ...) {
  dense <- pearson_corr(as.matrix(S), ...)
  sparse <- pearson_corr(S, ...)
  expect_equal(unclass(estimate(sparse)), unclass(estimate(dense)), tolerance = 1e-12)
  sparse
}

test_that("sparse input equals dense input on awkward columns", {
  S <- sparse_case(60, 23, 0.1, 1)
  S[, 3] <- 0                         # all zero, so NA as a constant column
  S[, 4] <- 0
  S[7, 4] <- 2.5                      # a single nonzero
  S[, 5] <- 4                         # constant and fully stored
  S[, 6] <- stats::rnorm(60) + 1e8     # large offset, fully stored
  S[, 7] <- S[, 7] * 1e-200           # extreme scales
  S[, 8] <- S[, 8] * 1e200
  S[, 9] <- round(stats::rnorm(60))   # ties
  S <- Matrix::drop0(S)
  S <- methods::as(S, "CsparseMatrix")
  fit <- expect_dense_equal(S)
  r <- estimate(fit)
  expect_true(all(is.na(r[3, ])) && all(is.na(r[, 5])))
  expect_equal(unname(r[6, 1]), stats::cor(as.matrix(S)[, 6], as.matrix(S)[, 1]), tolerance = 1e-12)
  expect_equal(attr(fit, "n_complete"), 60L)
  expect_identical(attr(fit, "psd_status"), attr(pearson_corr(as.matrix(S)), "psd_status"))
})

test_that("sparse input works at several densities and with two columns", {
  for (density in c(0.01, 0.05, 0.3)) {
    expect_dense_equal(sparse_case(200, 40, density, 2))
  }
  S <- sparse_case(30, 2, 0.5, 3)
  S[1, ] <- c(1, 2)
  expect_dense_equal(S)
})

test_that("sparse thresholded output equals filtered dense output", {
  S <- sparse_case(80, 300, 0.05, 4)
  S[, 2] <- S[, 1] + Matrix::rsparsematrix(80, 1, 0.02)
  dense <- pearson_corr(as.matrix(S), output = "edge_list", threshold = 0.25)
  sparse <- pearson_corr(S, output = "edge_list", threshold = 0.25)
  expect_equal(as.data.frame(sparse)[, c("row", "col", "value")],
               as.data.frame(dense)[, c("row", "col", "value")], tolerance = 1e-12)
  sm <- pearson_corr(S, output = "sparse", threshold = 0.25, diag = FALSE)
  dm <- pearson_corr(as.matrix(S), output = "sparse", threshold = 0.25, diag = FALSE)
  expect_equal(as.matrix(sm), as.matrix(dm), tolerance = 1e-12)
  q <- pearson_corr(S, output = "edge_list", threshold_fdr = 0.1)
  qd <- pearson_corr(as.matrix(S), output = "edge_list", threshold_fdr = 0.1)
  expect_identical(paste(q$row, q$col), paste(qd$row, qd$col))
  expect_equal(attr(q, "threshold"), attr(qd, "threshold"), tolerance = 1e-12)
})

test_that("sparse kernels do not depend on blocks or threads", {
  S <- sparse_case(50, 37, 0.1, 5)
  S[, 9] <- stats::rnorm(50) + 1e8
  S <- methods::as(S, "CsparseMatrix")
  one <- pearson_sparse_triplets_cpp(S, 0.1, TRUE, 0L, 5L, 1L)
  dense <- pearson_threshold_triplets_cpp(as.matrix(S), 0.1, TRUE, 5L, 1L)
  expect_identical(one$i, dense$i)
  expect_identical(one$j, dense$j)
  expect_equal(one$x, dense$x, tolerance = 1e-12)
  edges <- seq(0, 1, length.out = 257L)
  h <- pearson_sparse_histogram_cpp(S, edges, 0L, 5L, 1L)
  m <- pearson_sparse_matrix_cpp(S, 0L, 5L, 1L)
  for (threads in c(2L, 4L)) {
    expect_identical(pearson_sparse_triplets_cpp(S, 0.1, TRUE, 0L, 5L, threads), one)
    expect_identical(pearson_sparse_histogram_cpp(S, edges, 0L, 5L, threads), h)
    expect_identical(pearson_sparse_matrix_cpp(S, 0L, 5L, threads), m)
  }
  expect_equal(m, pearson_sparse_matrix_cpp(S, 0L, 256L, 1L), tolerance = 1e-14)
  expect_true(isSymmetric(m))
})

test_that("Fisher intervals for sparse input equal those for dense input", {
  S <- sparse_case(40, 6, 0.3, 6)
  S[, 4] <- 0
  S <- Matrix::drop0(S)
  sparse <- pearson_corr(S, ci = TRUE, conf_level = 0.9)
  dense <- pearson_corr(as.matrix(S), ci = TRUE, conf_level = 0.9)
  expect_equal(attr(sparse, "ci"), attr(dense, "ci"), tolerance = 1e-12)
  expect_equal(unclass(sparse), unclass(dense), tolerance = 1e-12)
})

test_that("unsupported sparse requests give clear errors", {
  S <- sparse_case(20, 4, 0.3, 7)
  expect_error(pearson_corr(S, na_method = "pairwise"), "complete data")
  expect_error(pearson_corr(S, ci = TRUE, ci_method = "jackknife"), "fisher")
  expect_error(pearson_corr(methods::as(S, "TsparseMatrix")), "dgCMatrix")
  bad <- S
  bad@x[1] <- NA
  expect_error(pearson_corr(bad), "missing or infinite")
  expect_equal(estimate(pearson_corr(S, na_method = "complete")), estimate(pearson_corr(S)))
})
