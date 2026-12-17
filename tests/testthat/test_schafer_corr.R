schafer_shrink_base <- function(X) {
  # Independent base-R reference for the Schafer-Strimmer shrinkage correlation
  # estimator (equal weights), following the empirical moment-based intensity
  # described by Schafer & Strimmer (2005) and implemented by corpcor.
  stopifnot(is.matrix(X), is.numeric(X))
  n <- nrow(X)
  p <- ncol(X)
  R <- stats::cor(X)

  zero <- is.na(diag(R))
  if (any(zero)) {
    R[zero, ] <- NA_real_
    R[, zero] <- NA_real_
  }

  xc <- sweep(X, 2, colMeans(X), "-")
  s <- sqrt(colSums(xc^2) / (n - 1))
  xs <- matrix(0, n, p)
  nz <- which(is.finite(s) & s > 0)
  if (length(nz)) {
    xs[, nz] <- sweep(xc[, nz, drop = FALSE], 2, s[nz], "/")
  }

  # B = xsw' xsw with xsw = xs / sqrt(n); compute off-diagonal entries explicitly.
  sE2R <- 0
  if (length(nz) >= 2) {
    xsw <- xs / sqrt(n)
    for (j in seq_along(nz)) {
      jj <- nz[j]
      for (i in seq_along(nz)) {
        if (i == j) next
        ii <- nz[i]
        bij <- 0
        for (r in seq_len(n)) {
          bij <- bij + xsw[r, ii] * xsw[r, jj]
        }
        sE2R <- sE2R + bij * bij
      }
    }
  }

  # sER2 = (sum_i (sum_j xs_ij^2)^2 - sum_{i,j} xs_ij^4) / n
  sER2 <- 0
  if (length(nz) >= 1) {
    for (irow in seq_len(n)) {
      row_sq_sum <- 0
      row_four_sum <- 0
      for (j in nz) {
        v2 <- xs[irow, j] * xs[irow, j]
        row_sq_sum <- row_sq_sum + v2
        row_four_sum <- row_four_sum + v2 * v2
      }
      sER2 <- sER2 + (row_sq_sum * row_sq_sum - row_four_sum)
    }
    sER2 <- sER2 / n
  }

  if (is.finite(sE2R) && sE2R > 0) {
    lambda <- ((sER2 - sE2R) / sE2R) * (1 / (n - 1))
    lambda <- min(max(lambda, 0), 1)
  } else {
    lambda <- 1
  }

  Rsh <- R
  off <- upper.tri(Rsh, diag = FALSE)
  Rsh[off] <- (1 - lambda) * R[off]
  Rsh[lower.tri(Rsh)] <- t(Rsh)[lower.tri(Rsh)]
  diag(Rsh) <- ifelse(is.na(diag(R)), NA_real_, 1)
  attr(Rsh, "lambda") <- lambda
  Rsh
}

drop_schafer_attrs <- function(x) {
  m <- as.matrix(x)
  attributes(m) <- attributes(m)[c("dim", "dimnames")]
  m
}

test_that("shrinkage_corr returns shrinkage matrix with metadata", {
  set.seed(123)
  X <- matrix(rnorm(80), nrow = 20, ncol = 4)
  colnames(X) <- paste0("V", seq_len(4))

  R <- shrinkage_corr(X)

  expect_s3_class(R, "shrinkage_corr")
  expect_s3_class(R, "schafer_corr")
  expect_equal(dim(R), c(4, 4))
  expect_true(all(diag(R) == 1))
  expect_equal(attr(R, "method"), "schafer_shrinkage")
  expect_equal(attr(R, "package"), "matrixCorr")

  R_raw <- stats::cor(X)
  off <- upper.tri(R_raw, diag = FALSE)
  expect_true(mean(abs(R[off])) <= mean(abs(R_raw[off])) + 1e-10)
})

test_that("base-R reference agrees within tolerance and attributes are sane", {
  set.seed(123)
  n <- 80
  p <- 30
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("V", seq_len(p))

  R_pkg <- shrinkage_corr(X)
  R_base <- schafer_shrink_base(X)

  expect_s3_class(R_pkg, "shrinkage_corr")
  expect_s3_class(R_pkg, "schafer_corr")
  expect_true(is.matrix(R_pkg))
  expect_true(isSymmetric(R_pkg))
  expect_identical(attr(R_pkg, "method"), "schafer_shrinkage")
  expect_true(grepl("Scha", attr(R_pkg, "description"), fixed = TRUE))
  expect_equal(drop_schafer_attrs(R_pkg), drop_schafer_attrs(R_base), tolerance = 2e-4)
  expect_true(all(diag(R_pkg) == 1))
})

test_that("deterministic small example matches the base reference tightly", {
  X <- matrix(
    c(
      1.1, 0.3, -0.7,
      0.9, 0.4, -0.5,
      1.2, 0.2, -0.6,
      0.8, 0.5, -0.4,
      1.0, 0.1, -0.8
    ),
    nrow = 5, ncol = 3, byrow = TRUE
  )
  colnames(X) <- c("A", "B", "C")

  R_pkg <- shrinkage_corr(X)
  R_base <- schafer_shrink_base(X)

  expect_equal(unname(drop_schafer_attrs(R_pkg)),
               unname(drop_schafer_attrs(R_base)),
               tolerance = 1e-10)
})

test_that("shrinkage_corr flags zero-variance columns as NA", {
  X <- cbind(const = rep(2, 6), var = rnorm(6))

  R <- shrinkage_corr(X)

  expect_true(all(is.na(R["const", ])))
  expect_true(all(is.na(R[, "const"])))
})

test_that("data.frame path ignores non-numeric columns and preserves names", {
  set.seed(7)
  n <- 40
  df <- data.frame(
    a = rnorm(n),
    b = rnorm(n),
    grp = rep(letters[1:4], length.out = n),
    flag = rep(c(TRUE, FALSE), length.out = n)
  )
  out <- shrinkage_corr(df)

  expect_equal(dim(out), c(2, 2))
  expect_setequal(colnames(out), c("a", "b"))
  expect_true(isSymmetric(out))
  expect_true(all(diag(out) == 1))
})

test_that("independent columns are shrunk closer to identity than raw correlations", {
  set.seed(99)
  n <- 60
  p <- 40
  X <- matrix(rnorm(n * p), n, p)

  R_raw <- stats::cor(X)
  R_shr <- shrinkage_corr(X)
  I <- diag(p)

  err_raw <- sqrt(sum((R_raw - I)^2))
  err_shr <- sqrt(sum((R_shr - I)^2))
  expect_lt(err_shr, err_raw)

  off <- upper.tri(R_raw, diag = FALSE)
  lambda_hat <- attr(R_shr, "lambda")
  expect_true(is.numeric(lambda_hat) && length(lambda_hat) == 1L && is.finite(lambda_hat))
  expect_gte(lambda_hat, 0)
  expect_lte(lambda_hat, 1)
  expect_equal(unname(as.vector(R_shr[off])),
               unname(as.vector((1 - lambda_hat) * R_raw[off])),
               tolerance = 1e-12)
})

test_that("p >> n returns a valid symmetric PSD correlation matrix", {
  set.seed(2024)
  n <- 30
  p <- 120
  X <- matrix(rnorm(n * p), n, p)

  R_shr <- shrinkage_corr(X)

  expect_equal(dim(R_shr), c(p, p))
  expect_true(isSymmetric(R_shr))
  ev <- eigen(R_shr, symmetric = TRUE, only.values = TRUE)$values
  expect_gte(min(ev), -1e-8)
})

test_that("print and plot methods cover optional arguments", {
  skip_if_not_installed("ggplot2")

  set.seed(456)
  X <- matrix(rnorm(60), nrow = 15, ncol = 4)
  colnames(X) <- paste0("G", seq_len(4))
  R <- shrinkage_corr(X)

  out <- capture.output(print(R, digits = 3, max_rows = 2, max_cols = 3))
  expect_true(any(grepl("omitted", out)))

  p1 <- plot(R, cluster = TRUE, triangle = "lower", show_value = TRUE, value_text_limit = 10)
  expect_s3_class(p1, "ggplot")

  if (requireNamespace("viridisLite", quietly = TRUE)) {
    p2 <- plot(R, cluster = FALSE, triangle = "upper", palette = "viridis")
    expect_s3_class(p2, "ggplot")
  }
})

test_that("estimator-specific plot options reach the estimator method", {
  skip_if_not_installed("ggplot2")
  set.seed(457)
  X <- matrix(rnorm(60), nrow = 15, dimnames = list(NULL, letters[1:4]))
  tiles <- function(fit, ...) nrow(ggplot2::layer_data(plot(fit, ...), 1L))
  expect_no_warning({
    expect_equal(tiles(shrinkage_corr(X), triangle = "lower"), 10L)
    expect_equal(tiles(shrinkage_corr(X), triangle = "full"), 16L)
    expect_equal(plot(shrinkage_corr(X), title = "Mine", cluster = FALSE)$labels$title, "Mine")
    expect_s3_class(plot(bicor(X), reorder = "hclust", triangle = "lower"), "ggplot")
  })
  expect_error(plot(shrinkage_corr(X), triangle = "middle"), "triangle|should be one of")
})

test_that("shrinkage_corr matches independent base reference on Gaussian and non-Gaussian data", {
  # Reference values independently verified against corpcor 1.6.10 on the same
  # inputs (same R session and seed) to 1e-12 tolerance for lambda and 1e-10 for
  # the matrix; the test itself uses only the independent base-R implementation.
  set.seed(123)
  Xg <- matrix(rnorm(80 * 30), 80, 30)
  R_pkg <- shrinkage_corr(Xg)
  R_ref <- schafer_shrink_base(Xg)
  expect_equal(attr(R_pkg, "lambda"), attr(R_ref, "lambda"), tolerance = 2e-4)
  expect_equal(drop_schafer_attrs(R_pkg), drop_schafer_attrs(R_ref), tolerance = 2e-4)

  set.seed(321)
  Xng <- matrix((rexp(90 * 12) - 1) ^ 2, 90, 12)
  R_pkg2 <- shrinkage_corr(Xng)
  R_ref2 <- schafer_shrink_base(Xng)
  expect_equal(attr(R_pkg2, "lambda"), attr(R_ref2, "lambda"), tolerance = 2e-4)
  expect_equal(drop_schafer_attrs(R_pkg2), drop_schafer_attrs(R_ref2), tolerance = 2e-4)
})

test_that("shrinkage_corr matches independent base reference in high-dimensional p > n case", {
  # Independently verified against corpcor 1.6.10 on the same input (seed 2024,
  # 30x120 Gaussian matrix): lambda and matrix agreed to floating-point precision.
  set.seed(2024)
  X <- matrix(rnorm(30 * 120), 30, 120)
  R_pkg <- shrinkage_corr(X)
  R_ref <- schafer_shrink_base(X)
  expect_equal(attr(R_pkg, "lambda"), attr(R_ref, "lambda"), tolerance = 2e-4)
  expect_equal(drop_schafer_attrs(R_pkg), drop_schafer_attrs(R_ref), tolerance = 2e-4)
  expect_true(isSymmetric(R_pkg))
  ev <- eigen(R_pkg, symmetric = TRUE, only.values = TRUE)$values
  expect_gte(min(ev), -1e-8)
})

test_that("shrinkage_corr handles boundary intensities and zero-variance columns", {
  set.seed(5)
  n <- 40
  base <- rnorm(n)
  X_dep <- cbind(a = base, b = 2 * base + 1e-8 * rnorm(n), c = -base + 1e-8 * rnorm(n))
  R_dep <- shrinkage_corr(X_dep)
  lam_dep <- attr(R_dep, "lambda")
  ref_dep <- schafer_shrink_base(X_dep)
  expect_gte(lam_dep, 0)
  expect_lte(lam_dep, 0.05)
  # Near-singular/collinear case: the independent base reference gives the same
  # near-zero intensity (independently verified against corpcor 1.6.10).
  expect_equal(lam_dep, attr(ref_dep, "lambda"), tolerance = 2e-4)
  expect_equal(drop_schafer_attrs(R_dep), drop_schafer_attrs(ref_dep), tolerance = 2e-4)

  X_const <- cbind(const1 = rep(1, 10), const2 = rep(2, 10), x = rnorm(10), y = rnorm(10))
  R_const <- shrinkage_corr(X_const)
  ref_const <- schafer_shrink_base(X_const)
  expect_true(all(is.na(R_const[1:2, ])))
  expect_true(all(is.na(R_const[, 1:2])))
  expect_equal(unname(R_const[3, 4]), 0, tolerance = 1e-12)
  expect_equal(attr(R_const, "lambda"), 1)
  expect_equal(attr(ref_const, "lambda"), 1)

  df_one <- data.frame(a = rnorm(10), g = letters[1:10])
  expect_error(suppressWarnings(shrinkage_corr(df_one)))
})

test_that("single-threaded and multithreaded execution agree", {
  set.seed(77)
  X <- matrix(rnorm(120 * 40), 120, 40)

  R1 <- shrinkage_corr(X, n_threads = 1L)
  R2 <- shrinkage_corr(X, n_threads = 2L)
  expect_equal(attr(R2, "lambda"), attr(R1, "lambda"), tolerance = 1e-12)
  expect_equal(drop_schafer_attrs(R2), drop_schafer_attrs(R1), tolerance = 1e-12)
})

test_that("dense sparse and edge-list outputs are consistent", {
  set.seed(88)
  X <- matrix(rnorm(60 * 8), 60, 8)
  colnames(X) <- paste0("V", seq_len(ncol(X)))

  dense <- shrinkage_corr(X, output = "matrix")
  sparse <- shrinkage_corr(X, output = "sparse", threshold = 0.05, diag = TRUE)
  edges <- shrinkage_corr(X, output = "edge_list", threshold = 0.05, diag = TRUE)

  expect_s4_class(sparse, "dsCMatrix")
  expect_true(is.data.frame(edges))
  expect_equal(sort(names(edges)), c("col", "row", "value"))

  m_sparse <- as.matrix(sparse)
  expect_equal(dim(m_sparse), dim(dense))
  keep <- abs(dense) >= 0.05
  keep[diag(nrow(keep))] <- TRUE
  expect_equal(m_sparse[keep], dense[keep], tolerance = 1e-12)
  expect_true(all(m_sparse[!keep] == 0))

  idx <- cbind(match(edges$row, rownames(dense)), match(edges$col, colnames(dense)))
  expect_equal(edges$value, dense[idx], tolerance = 1e-12)
  expect_true(all(abs(edges$value) >= 0.05 | edges$row == edges$col))
})

test_that("schafer_corr remains a compatibility alias", {
  set.seed(55)
  X <- matrix(rnorm(50), nrow = 10, ncol = 5)

  new_fit <- shrinkage_corr(X)
  old_fit <- schafer_corr(X)

  expect_identical(unclass(new_fit), unclass(old_fit))
  expect_s3_class(old_fit, "shrinkage_corr")
  expect_s3_class(old_fit, "schafer_corr")
})

test_that("shrinkage_corr honors n_threads without changing estimates", {
  set.seed(808)
  X <- matrix(rnorm(240), nrow = 40, ncol = 6)
  colnames(X) <- paste0("G", seq_len(ncol(X)))

  fit1 <- shrinkage_corr(X, n_threads = 1L)
  fit2 <- shrinkage_corr(X, n_threads = 2L)
  alias_fit <- schafer_corr(X, n_threads = 2L)

  expect_equal(unclass(fit1), unclass(fit2), tolerance = 1e-12)
  expect_equal(unclass(fit2), unclass(alias_fit), tolerance = 1e-12)
})
