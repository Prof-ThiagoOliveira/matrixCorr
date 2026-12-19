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
  # The boundary comes from the thresholded route itself. Some BLAS libraries,
  # such as MKL by default, do not reproduce a product bit for bit between
  # calls, so the boundary is lowered by a relative 1e-12 to test that the
  # threshold is inclusive up to rounding.
  all_pairs <- pearson_corr(X, output = "sparse", threshold = 0, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  boundary <- max(abs(all_pairs@x))
  retained <- pearson_corr(X, output = "sparse", threshold = boundary * (1 - 1e-12), diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  excluded <- pearson_corr(X, output = "sparse", threshold = boundary + 1e-8, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  expect_equal(Matrix::nnzero(retained), 2L)
  expect_equal(max(abs(as.matrix(retained))), boundary, tolerance = 1e-12)
  expect_equal(Matrix::nnzero(excluded), 0L)

  rank_all <- spearman_rho(X, output = "sparse", threshold = 0, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  rank_boundary <- max(abs(rank_all@x))
  rank_retained <- spearman_rho(X, output = "sparse", threshold = rank_boundary * (1 - 1e-12), diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  rank_excluded <- spearman_rho(X, output = "sparse", threshold = rank_boundary + 1e-8, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L)
  expect_equal(Matrix::nnzero(rank_retained), 2L)
  expect_equal(Matrix::nnzero(rank_excluded), 0L)

  robust_all <- bicor(X, output = "sparse", threshold = 0, diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L, pearson_fallback = "none")
  robust_boundary <- max(abs(robust_all@x))
  robust_retained <- bicor(X, output = "sparse", threshold = robust_boundary * (1 - 1e-12), diag = FALSE, na_method = "error", ci = FALSE, n_threads = 1L, pearson_fallback = "none")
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

test_that("threaded triplet kernels return the same triplets in the same order", {
  set.seed(20261218)
  n <- 40
  X <- matrix(rnorm(n * 37), n, 37)
  X[, 2] <- X[, 1] + rnorm(n, sd = 0.1)
  X[, 30] <- -X[, 3] + rnorm(n, sd = 0.2)
  X[, 5] <- 1
  X[, 6] <- X[, 6] + 1e8
  X[, 7] <- X[, 7] * 1e-6
  X[, 8] <- round(X[, 8])
  kernels <- list(
    pearson = function(t) pearson_threshold_triplets_cpp(X, 0.2, TRUE, 5L, t),
    spearman = function(t) spearman_threshold_triplets_cpp(X, 0.2, FALSE, 5L, t),
    ccc = function(t) ccc_threshold_triplets_cpp(X, 0.2, TRUE, 5L, t),
    bicor = function(t) bicor_threshold_triplets_cpp(X, threshold = 0.2, block_size = 5L, n_threads = t),
    pbcor = function(t) pbcor_threshold_triplets_cpp(X, threshold = 0.2, block_size = 5L, n_threads = t),
    wincor = function(t) wincor_threshold_triplets_cpp(X, threshold = 0.2, block_size = 5L, n_threads = t)
  )
  for (name in names(kernels)) {
    one <- kernels[[name]](1L)
    expect_gt(length(one$x), 37L)
    for (threads in c(2L, 4L)) {
      expect_identical(kernels[[name]](threads), one, label = paste(name, threads))
    }
  }
  # Two columns give a single block pair.
  expect_identical(pearson_threshold_triplets_cpp(X[, 1:2], 0, TRUE, 256L, 4L),
                   pearson_threshold_triplets_cpp(X[, 1:2], 0, TRUE, 256L, 1L))
})

test_that("n_threads reaches the thresholded public routes", {
  set.seed(7)
  X <- matrix(rnorm(30 * 21), 30, 21)
  X[, 2] <- X[, 1] + rnorm(30, sd = 0.3)
  for (fun in list(pearson_corr, spearman_rho, ccc)) {
    one <- fun(X, output = "edge_list", threshold = 0.1, n_threads = 1L)
    four <- fun(X, output = "edge_list", threshold = 0.1, n_threads = 4L)
    expect_equal(four, one, tolerance = 1e-12)
  }
})

test_that("threaded kappa and Gwet threshold kernels keep the single thread order", {
  set.seed(31)
  n <- 60
  base <- sample(1:3, n, replace = TRUE)
  X <- sapply(1:23, function(j) ifelse(runif(n) < 0.6, base, sample(1:3, n, replace = TRUE)))
  storage.mode(X) <- "integer"
  W <- 1 - abs(outer(1:3, 1:3, "-")) / 2
  kernels <- list(
    cohen = function(t) cohen_kappa_threshold_triplets_cpp(X, 3L, 0.05, TRUE, 4L, t),
    weighted = function(t) weighted_kappa_threshold_triplets_cpp(X, W, 0.05, TRUE, 4L, t),
    gwet = function(t) gwet_ac_threshold_triplets_cpp(X, W, FALSE, 0.05, TRUE, 4L, t)
  )
  for (name in names(kernels)) {
    one <- kernels[[name]](1L)
    expect_gt(length(one$x), 23L)
    expect_false(is.unsorted(one$i))
    for (threads in c(2L, 4L)) {
      expect_identical(kernels[[name]](threads), one, label = paste(name, threads))
    }
  }
})

test_that("thresholded CCC and kappas keep one common count instead of a p by p matrix", {
  set.seed(70)
  n <- 80
  X <- matrix(rnorm(n * 9), n, 9, dimnames = list(NULL, paste0("V", 1:9)))
  X[, 2] <- X[, 1] + rnorm(n, sd = 0.3)
  base <- sample(1:4, n, TRUE)
  K <- sapply(1:9, function(j) ifelse(runif(n) < 0.6, base, sample(1:4, n, TRUE)))
  colnames(K) <- paste0("R", 1:9)
  K[c(5, 9), 3] <- NA
  W <- 1 - abs(outer(1:4, 1:4, "-")) / 3
  kept <- K[stats::complete.cases(K), ]
  fits <- list(
    ccc = list(ccc(X, output = "edge_list", threshold = 0.05), ccc(X), n),
    cohen = list(cohen_kappa(K, output = "edge_list", threshold = 0.02, na_method = "complete"),
                 cohen_kappa(K, na_method = "complete"), nrow(kept)),
    weighted = list(weighted_kappa(kept, weights = W, output = "edge_list", threshold = 0.02),
                    weighted_kappa(kept, weights = W), nrow(kept)),
    gwet = list(gwet_ac(K, output = "edge_list", threshold = 0.02, na_method = "complete"),
                gwet_ac(K, na_method = "complete"), nrow(kept))
  )
  for (name in names(fits)) {
    thresholded <- fits[[name]][[1]]
    dense <- unclass(estimate(fits[[name]][[2]]))
    expect_identical(attr(thresholded, "diagnostics")$n_complete, as.integer(fits[[name]][[3]]),
                     label = name)
    e <- as.data.frame(thresholded)
    off <- e$row != e$col
    expect_equal(e$value[off], dense[cbind(e$row[off], e$col[off])], tolerance = 1e-12,
                 label = name)
    keep <- abs(dense[upper.tri(dense)]) >= attr(thresholded, "threshold")
    expect_equal(sum(off), sum(keep, na.rm = TRUE), label = name)
    if ("n" %in% names(tidy(thresholded))) {
      expect_true(all(tidy(thresholded)$n == fits[[name]][[3]]))
    }
  }
})
