test_that("complete Kendall matrices count tied groups independently of ordering", {
  set.seed(117)
  for (n in c(2L, 3L, 7L, 16L, 31L, 32L, 33L, 95L, 96L, 97L, 257L)) {
    x <- cbind(increasing = seq_len(n), decreasing = rev(seq_len(n)),
               random = rnorm(n), binary = sample.int(2L, n, TRUE),
               ordinal = sample.int(7L, n, TRUE), constant = rep(3, n))
    x <- cbind(x, copy = x[, "ordinal"], tied = -x[, "ordinal"])
    expected <- suppressWarnings(stats::cor(x, method = "kendall"))
    # A constant column has no defined coefficient, not even with itself.
    diag(expected) <- ifelse(apply(x, 2L, function(v) length(unique(v)) < 2L), NA, 1)
    fit <- kendall_tau(x, n_threads = 1L)
    expect_equal(as.numeric(fit), as.numeric(expected), tolerance = 1e-13)
    perm <- sample(ncol(x))
    alt <- kendall_tau(x[sample(n), perm], n_threads = 2L)
    expect_identical(as.numeric(alt), as.numeric(fit[perm, perm]))
    expect_identical(as.numeric(fit), as.numeric(kendall_tau(x, n_threads = 2L)))
    expect_equal(as.numeric(fit), as.numeric(kendall_tau(x, na_method = "pairwise")),
                 tolerance = 1e-13)
  }
})

test_that("Kendall tree traversal agrees with direct counting for all ternary triples", {
  x <- t(as.matrix(expand.grid(rep(list(0:2), 3L))))
  rows <- combn(nrow(x), 2L)
  signs <- sign(x[rows[1, ], ] - x[rows[2, ], ])
  score <- crossprod(signs)
  ref <- score / sqrt(outer(diag(score), diag(score)))
  ref[is.nan(ref)] <- NA_real_
  diag(ref) <- ifelse(apply(x, 2L, function(v) length(unique(v)) < 2L), NA, 1)
  expect_equal(as.numeric(kendall_tau(x)), as.numeric(ref), tolerance = 1e-14)
})

test_that("Kendall scores exceed the signed 32-bit range without overflow", {
  x <- seq_len(70000L)
  v <- cbind(x, -x, x %% 2L, x, -x)
  z <- kendall_tau(v)
  expect_equal(as.numeric(z[1, c(2, 4, 5)]), c(-1, 1, -1))
  expect_equal(z[1, 3], kendall_tau(v[, 1], v[, 3]), tolerance = 1e-13)
})

test_that("rank reuse preserves a complete-case slice and output representations", {
  x <- cbind(a = c(-1e200, -1e-200, 0, 1e-200, 1e200, 1, NA),
             b = c(3, 3, 0, 2, 3, 2, 4), c = c(3, 2, 1, 3, 1, 1, 1))
  ref <- cor(x, method = "kendall", use = "complete.obs")
  z <- kendall_tau(x, na_method = "complete")
  expect_equal(as.numeric(z), as.numeric(ref), tolerance = 1e-13)
  clean <- x[complete.cases(x), ]
  ci <- kendall_tau(clean, ci = TRUE)
  expect_equal(as.numeric(ci), as.numeric(ref), tolerance = 1e-13)
  sparse <- kendall_tau(clean, output = "sparse", threshold = 0.2)
  ref[abs(ref) < 0.2] <- 0
  expect_equal(as.numeric(as.matrix(sparse)), as.numeric(ref), tolerance = 1e-13)
  edges <- as.data.frame(kendall_tau(clean, output = "edge_list", threshold = 0.2,
                                     diag = FALSE))
  expect_equal(nrow(edges), sum(upper.tri(ref) & ref != 0))
  expect_equal(edges$value, as.numeric(ref[cbind(edges$row, edges$col)]), tolerance = 1e-13)
})

test_that("integer matrices with row names alone keep the unnamed-column behaviour", {
  x <- matrix(1:15, ncol = 3)
  y <- x
  rownames(y) <- letters[1:5]
  expect_identical(kendall_tau(y), kendall_tau(x))
  expect_identical(pearson_corr(y), pearson_corr(x))
})
