# Dense and thresholded paths, block size, thread count, and the equality boundary.
# The triplet collectors are internal. These tests run inside the package namespace.

sparse_matches_dense <- function(dense, sparse, threshold) {
  observed <- as.matrix(sparse)
  expect_identical(dim(observed), dim(dense))
  keep <- is.finite(dense) & abs(dense) >= threshold
  diag(keep) <- FALSE
  expect_equal(observed[keep], dense[keep], tolerance = 1e-12)
  expect_true(all(observed[!keep] == 0))
}

triplet_frame <- function(trip) {
  ord <- order(trip$i, trip$j)
  data.frame(i = trip$i[ord], j = trip$j[ord], x = trip$x[ord])
}

expect_same_triplets <- function(a, b) {
  expect_equal(triplet_frame(a), triplet_frame(b), tolerance = 1e-12)
}

test_that("thresholded Pearson, Spearman and biweight match their dense coefficients", {
  skip_if_not_installed("Matrix")
  set.seed(20261209)
  X <- matrix(rnorm(50 * 7), 50, 7)
  X <- cbind(X, negative = -X[, 1] + rnorm(50, sd = 0.02))
  colnames(X) <- paste0("V", seq_len(ncol(X)))
  threshold <- 0.25

  pearson <- pearson_corr(X, na_method = "error", ci = FALSE, n_threads = 1L)
  spearman <- spearman_rho(X, na_method = "error", ci = FALSE, n_threads = 1L)
  biweight <- bicor(X, na_method = "error", ci = FALSE, n_threads = 1L, pearson_fallback = "none")
  pearson_sparse <- pearson_corr(X, output = "sparse", threshold = threshold, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  spearman_sparse <- spearman_rho(X, output = "sparse", threshold = threshold, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  biweight_sparse <- bicor(X, output = "sparse", threshold = threshold, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L, pearson_fallback = "none")

  sparse_matches_dense(pearson, pearson_sparse, threshold)
  sparse_matches_dense(spearman, spearman_sparse, threshold)
  sparse_matches_dense(biweight, biweight_sparse, threshold)
  expect_true(any(pearson[upper.tri(pearson)] <= -threshold))
  expect_true(any(as.matrix(pearson_sparse)[upper.tri(pearson)] <= -threshold))
})

test_that("a coefficient exactly at the threshold is retained and the next smaller one is not", {
  set.seed(11)
  X <- matrix(rnorm(80 * 5), 80, 5)
  colnames(X) <- paste0("V", seq_len(ncol(X)))
  dense <- pearson_corr(X, na_method = "error", ci = FALSE, n_threads = 1L)
  upper <- dense[upper.tri(dense)]
  upper <- upper[is.finite(upper)]
  boundary <- max(abs(upper))
  retained <- pearson_corr(X, output = "sparse", threshold = boundary, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  excluded <- pearson_corr(X, output = "sparse", threshold = boundary + 1e-8, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  expect_equal(Matrix::nnzero(retained), 2L)
  expect_equal(max(abs(as.matrix(retained))), boundary, tolerance = 1e-12)
  expect_equal(Matrix::nnzero(excluded), 0L)

  rank_dense <- spearman_rho(X, na_method = "error", ci = FALSE, n_threads = 1L)
  rank_upper <- abs(rank_dense[upper.tri(rank_dense)])
  rank_boundary <- max(rank_upper[is.finite(rank_upper)])
  rank_retained <- spearman_rho(X, output = "sparse", threshold = rank_boundary, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  rank_excluded <- spearman_rho(X, output = "sparse", threshold = rank_boundary + 1e-8, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  expect_equal(Matrix::nnzero(rank_retained), 2L)
  expect_equal(Matrix::nnzero(rank_excluded), 0L)

  robust <- bicor(X, na_method = "error", ci = FALSE, n_threads = 1L, pearson_fallback = "none")
  robust_upper <- abs(robust[upper.tri(robust)])
  robust_boundary <- max(robust_upper[is.finite(robust_upper)])
  robust_retained <- bicor(X, output = "sparse", threshold = robust_boundary, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L, pearson_fallback = "none")
  robust_excluded <- bicor(X, output = "sparse", threshold = robust_boundary + 1e-8, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L, pearson_fallback = "none")
  expect_equal(Matrix::nnzero(robust_retained), 2L)
  expect_equal(Matrix::nnzero(robust_excluded), 0L)
})

test_that("thresholded coefficients do not depend on block size or thread count", {
  set.seed(19)
  X <- matrix(rnorm(36 * 9), 36, 9)
  colnames(X) <- paste0("V", seq_len(ncol(X)))
  threshold <- 0.20
  pearson_blocks <- lapply(c(1L, 2L, 3L, 17L, 256L), function(block) {
    pearson_threshold_triplets_cpp(X, threshold, FALSE, block_size = block)
  })
  spearman_blocks <- lapply(c(1L, 2L, 3L, 17L, 256L), function(block) {
    spearman_threshold_triplets_cpp(X, threshold, FALSE, block_size = block)
  })
  biweight_blocks <- lapply(c(1L, 2L, 3L, 17L, 256L), function(block) {
    bicor_threshold_triplets_cpp(X, threshold = threshold, diag = FALSE, block_size = block, pearson_fallback = 0L, n_threads = 1L)
  })
  for (blocks in list(pearson_blocks, spearman_blocks, biweight_blocks)) {
    for (block in blocks[-1L]) expect_same_triplets(blocks[[1L]], block)
  }

  pearson_threads <- lapply(c(1L, 2L), function(threads) {
    pearson_corr(X, output = "sparse", threshold = threshold, diag = FALSE, na_method = "error", ci = FALSE, n_threads = threads)
  })
  spearman_threads <- lapply(c(1L, 2L), function(threads) {
    spearman_rho(X, output = "sparse", threshold = threshold, diag = FALSE, na_method = "error", ci = FALSE, n_threads = threads)
  })
  biweight_threads <- lapply(c(1L, 2L), function(threads) {
    bicor(X, output = "sparse", threshold = threshold, diag = FALSE, na_method = "error", ci = FALSE, n_threads = threads, pearson_fallback = "none")
  })
  expect_equal(as.matrix(pearson_threads[[1L]]), as.matrix(pearson_threads[[2L]]), tolerance = 1e-12)
  expect_equal(as.matrix(spearman_threads[[1L]]), as.matrix(spearman_threads[[2L]]), tolerance = 1e-12)
  expect_equal(as.matrix(biweight_threads[[1L]]), as.matrix(biweight_threads[[2L]]), tolerance = 1e-12)
})
