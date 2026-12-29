# Defects fixed for 1.0.0.

small <- function(n) {
  set.seed(3)
  matrix(rnorm(3 * n), n, dimnames = list(NULL, c("a", "b", "c")))
}

test_that("ccc() keeps the estimate of two observations and leaves out its limits", {
  X <- small(2)
  plain <- as.matrix(ccc(X))
  for (method in c("delta", "jackknife")) for (na in c("error", "complete", "pairwise")) {
    expect_warning(fit <- ccc(X, ci = TRUE, ci_method = method, na_method = na), "at least three")
    expect_equal(as.matrix(fit), plain, ignore_attr = TRUE)
    limits <- ci(fit)
    off <- upper.tri(plain)
    expect_true(all(is.na(limits$lwr[off])) && all(is.na(limits$upr[off])))
  }
  expect_warning(edges <- ccc(X, ci = TRUE, output = "edge_list", diag = FALSE), "at least three")
  expect_equal(nrow(as.data.frame(edges)), 3L)
  expect_no_warning(ccc(small(3), ci = TRUE))
})

test_that("results with limits convert to the matrix of estimates", {
  X <- small(20)
  d <- expand.grid(id = 1:15, time = 1:3, method = c("A", "B", "C"))
  set.seed(4)
  d$y <- rnorm(15, sd = 2)[d$id] + rnorm(nrow(d))
  pairs <- list(
    list(ccc(X), ccc(X, ci = TRUE)),
    list(icc(X, scope = "pairwise"), icc(X, scope = "pairwise", ci = TRUE)),
    list(ccc_rm_ustat(d, "y", "id", "method", "time"), ccc_rm_ustat(d, "y", "id", "method", "time", ci = TRUE)),
    list(ccc_rm_reml(d, "y", "id", "method", "time"), ccc_rm_reml(d, "y", "id", "method", "time", ci = TRUE))
  )
  for (p in pairs) {
    m <- as.matrix(p[[2L]])
    expect_type(m, "double")
    expect_identical(dim(m), c(3L, 3L))
    expect_equal(m, as.matrix(p[[1L]]), ignore_attr = TRUE)
    expect_identical(rownames(m), rownames(as.matrix(p[[1L]])))
  }
})

test_that("messages name the count and the argument correctly", {
  expect_message(try(ba(c(1, NA, 3), c(1, 2, NA), verbose = TRUE), silent = TRUE), "1 complete pair remains")
  expect_message(suppressWarnings(ba(c(1, NA, 3), c(1, 2, 4), verbose = TRUE)), "2 complete pairs remain\\.")
  X <- Matrix::Matrix(small(10), sparse = TRUE)
  expect_error(pearson_corr(methods::as(X, "CsparseMatrix"), na_method = "pairwise"), "`data` is sparse")
})
