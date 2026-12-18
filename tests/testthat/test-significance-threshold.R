# Thresholds on p-values and on the false discovery rate for pearson_corr().
# Oracles use dense stats::cor(), the t test and stats::p.adjust().

pair_p_values <- function(X) {
  r <- suppressWarnings(stats::cor(X))
  n <- nrow(X)
  up <- which(upper.tri(r), arr.ind = TRUE)
  rr <- r[up]
  p <- 2 * stats::pt(-abs(rr) * sqrt((n - 2) / (1 - rr^2)), n - 2)
  data.frame(i = up[, 1], j = up[, 2], r = rr, p = p)
}


selected_pairs <- function(fit, X) {
  e <- as.data.frame(fit)
  ids <- match(e$row, colnames(X))
  jds <- match(e$col, colnames(X))
  off <- ids != jds
  sort(paste(pmin(ids, jds), pmax(ids, jds))[off])
}

make_data <- function(n, p, seed, signal = 8) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p)
  for (k in seq_len(signal)) X[, k + 1] <- X[, k] * runif(1, 0.1, 0.6) + rnorm(n)
  colnames(X) <- paste0("V", seq_len(p))
  X
}

test_that("threshold_p keeps exactly the pairs with p-value at most alpha", {
  X <- make_data(30, 25, 1)
  X[, 3] <- X[, 3] + 1e8
  X[, 4] <- X[, 4] * 1e-9
  X[, 5] <- round(X[, 5])
  ref <- pair_p_values(X)
  for (alpha in c(0.001, 0.05, 0.3)) {
    # Keep the oracle away from the boundary.
    expect_gt(min(abs(ref$p - alpha) / alpha), 1e-6)
    fit <- pearson_corr(X, output = "edge_list", threshold_p = alpha, diag = FALSE)
    expect_identical(selected_pairs(fit, X), sort(paste(ref$i, ref$j)[ref$p <= alpha]))
    expect_equal(attr(fit, "threshold_p"), alpha)
    tau <- attr(fit, "threshold")
    expect_equal(2 * stats::pt(-tau * sqrt(28 / (1 - tau^2)), 28), alpha, tolerance = 1e-10)
  }
  sparse <- pearson_corr(X, output = "sparse", threshold_p = 0.05)
  expect_equal(sum(Matrix::triu(sparse, 1) != 0), sum(ref$p <= 0.05))
})

test_that("threshold_fdr equals Benjamini and Hochberg on all pairs", {
  cases <- list(
    list(n = 40, p = 30, seed = 2, signal = 10),
    list(n = 12, p = 17, seed = 3, signal = 4),
    list(n = 200, p = 9, seed = 4, signal = 8),
    list(n = 25, p = 2, seed = 5, signal = 1)
  )
  for (case in cases) {
    X <- make_data(case$n, case$p, case$seed, case$signal)
    ref <- pair_p_values(X)
    for (q in c(0.01, 0.1, 0.5)) {
      expected <- sort(paste(ref$i, ref$j)[stats::p.adjust(ref$p, "BH") <= q])
      for (threads in c(1L, 2L)) {
        fit <- pearson_corr(X, output = "edge_list", threshold_fdr = q, diag = FALSE,
                            n_threads = threads)
        expect_identical(selected_pairs(fit, X), expected,
                         label = paste(case$p, q, threads))
      }
      expect_equal(attr(fit, "n_tests"), nrow(ref))
      if (length(expected)) {
        expect_equal(attr(fit, "threshold"),
                     min(abs(ref$r[stats::p.adjust(ref$p, "BH") <= q])))
      } else {
        expect_equal(attr(fit, "threshold"), 1)
      }
    }
  }
})

test_that("threshold_fdr handles no selection, full selection, ties and constant columns", {
  set.seed(6)
  noise <- matrix(rnorm(20 * 6), 20, 6, dimnames = list(NULL, paste0("V", 1:6)))
  none <- pearson_corr(noise, output = "edge_list", threshold_fdr = 1e-6)
  expect_equal(attr(none, "threshold"), 1)
  expect_true(all(none$row == none$col))
  expect_equal(nrow(none), 6L)

  z <- rnorm(50)
  strong <- sapply(1:5, function(k) z + rnorm(50, sd = 0.05))
  colnames(strong) <- paste0("S", 1:5)
  all_pairs <- pearson_corr(strong, output = "edge_list", threshold_fdr = 0.05, diag = FALSE)
  expect_equal(nrow(all_pairs), 10L)

  # Duplicated columns give tied p-values, and a constant column has none.
  X <- make_data(30, 12, 7)
  X[, 11] <- X[, 1]
  X[, 12] <- 3
  ref <- pair_p_values(X)
  ref <- ref[is.finite(ref$p), ]
  expected <- sort(paste(ref$i, ref$j)[stats::p.adjust(ref$p, "BH") <= 0.1])
  fit <- suppressWarnings(pearson_corr(X, output = "edge_list", threshold_fdr = 0.1, diag = FALSE))
  expect_identical(selected_pairs(fit, X), expected)
  expect_equal(attr(fit, "n_tests"), nrow(ref))
})

test_that("the dense route with intervals filters at the same cutoff", {
  X <- make_data(40, 15, 8)
  plain <- pearson_corr(X, output = "edge_list", threshold_fdr = 0.1)
  with_ci <- pearson_corr(X, output = "edge_list", threshold_fdr = 0.1, ci = TRUE)
  expect_equal(attr(with_ci, "threshold"), attr(plain, "threshold"))
  expect_identical(selected_pairs(with_ci, X), selected_pairs(plain, X))
  X[2, 3] <- NA
  complete <- pearson_corr(X, output = "edge_list", threshold_p = 0.01, na_method = "complete")
  expected <- pair_p_values(X[stats::complete.cases(X), ])
  expect_identical(selected_pairs(complete, X),
                   sort(paste(expected$i, expected$j)[expected$p <= 0.01]))
})

test_that("significance thresholds reject unsupported requests", {
  X <- make_data(20, 5, 9, signal = 2)
  expect_error(pearson_corr(X, output = "edge_list", threshold_p = 0.05, threshold_fdr = 0.05),
               "only one")
  expect_error(pearson_corr(X, output = "edge_list", threshold = 0.3, threshold_p = 0.05),
               "nonzero")
  expect_error(pearson_corr(X, threshold_p = 0.05), "sparse")
  expect_error(pearson_corr(X, output = "edge_list", threshold_p = 1.5))
  X[1, 1] <- NA
  expect_error(pearson_corr(X, output = "edge_list", threshold_fdr = 0.05, na_method = "pairwise"),
               "complete data")
  expect_error(pearson_corr(X[1:2, ], output = "edge_list", threshold_p = 0.05,
                            na_method = "complete"))
})

test_that("the coefficient histogram matches dense counts for any thread count", {
  X <- make_data(30, 37, 10)
  X[, 4] <- 2
  X[, 6] <- X[, 6] + 1e8
  r <- suppressWarnings(stats::cor(X))
  upper <- abs(r[upper.tri(r)])
  upper <- upper[is.finite(upper)]
  edges <- seq(0, 1, length.out = 1025L)
  # Cells are closed on the left, with the last one closed on both sides.
  oracle <- tabulate(findInterval(upper, edges, rightmost.closed = TRUE), 1024L)
  one <- pearson_abs_histogram_cpp(X, edges, 0L, 5L, 1L)
  expect_equal(sum(one), length(upper))
  # Dense and blockwise coefficients can differ in the last bits, which only
  # moves values that sit on an edge.
  expect_lte(sum(abs(one - oracle)), 2)
  for (threads in c(2L, 4L)) {
    expect_identical(pearson_abs_histogram_cpp(X, edges, 0L, 5L, threads), one)
  }
  # The counts agree exactly with a screen at the same edges.
  trip <- pearson_threshold_triplets_cpp(X, threshold = edges[700], diag = FALSE, block_size = 5L)
  expect_equal(length(trip$x), sum(one[700:1024]))
})

test_that("threshold_fdr gives the same selection with several blocks and threads", {
  # More than 256 columns, so the scan uses several blocks of the default size.
  X <- make_data(60, 300, 11, signal = 0)
  for (k in seq(10, 290, by = 7)) X[, k] <- X[, k - 9] * runif(1, 0.3, 1.2) + rnorm(60)
  ref <- pair_p_values(X)
  expected <- sort(paste(ref$i, ref$j)[stats::p.adjust(ref$p, "BH") <= 0.2])
  expect_gt(length(expected), 20L)
  for (threads in c(1L, 3L)) {
    fit <- pearson_corr(X, output = "edge_list", threshold_fdr = 0.2, diag = FALSE,
                        n_threads = threads)
    expect_identical(selected_pairs(fit, X), expected)
  }
})

test_that("threshold_p cutoff has p-value alpha for very small alpha", {
  n <- 60
  df <- n - 2
  p_at <- function(r) 2 * stats::pt(-r * sqrt(df / (1 - r^2)), df)
  for (alpha in c(0.05, 1e-8, 1e-15, 1e-30)) {
    tau <- matrixCorr:::.mc_pearson_critical_r(alpha, n)
    expect_true(tau > 0 && tau < 1)
    expect_equal(p_at(tau), alpha, tolerance = 1e-10)
  }
})
