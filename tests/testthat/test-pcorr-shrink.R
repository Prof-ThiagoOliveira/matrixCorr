pcor_of <- function(Theta) {
  d <- 1 / sqrt(diag(Theta))
  P <- -Theta * outer(d, d)
  diag(P) <- 1
  P
}

shrink_oracle <- function(X, lambda) {
  R <- stats::cor(X)
  R_l <- (1 - lambda) * R
  diag(R_l) <- 1
  pcor_of(solve(R_l))
}

# Precision of c I + A'A from the singular value decomposition of A, a route
# independent of the Cholesky factor used by the package:
# Omega = (I - V diag(s^2 / (c + s^2)) V') / c.
svd_precision <- function(A, c) {
  s <- svd(A, nu = 0)
  w <- s$d^2 / (c + s$d^2)
  (diag(ncol(A)) - s$v %*% (w * t(s$v))) / c
}

bare <- function(x) {
  m <- as.matrix(x)
  attributes(m) <- list(dim = dim(m))
  m
}

shrink_data <- function(n, p, seed, common = 0.4) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p) + common * rnorm(n)
  colnames(X) <- paste0("V", seq_len(p))
  X
}

test_that("dense shrink matches inversion of the shrunken correlation", {
  for (dims in list(c(50, 10), c(40, 40), c(200, 3))) {
    X <- shrink_data(dims[1], dims[2], 11)
    fit <- pcorr(X, method = "shrink", return_details = TRUE)
    lambda <- fit$shrinkage
    expect_identical(fit$route, "dense")
    expect_true(fit$shrinkage_estimated)
    expect_equal(lambda, attr(shrinkage_corr(X), "lambda"), tolerance = 1e-12)
    expect_equal(lambda, attr(schafer_shrink_base(X), "lambda"), tolerance = 1e-12)
    expect_equal(bare(fit$pcor), bare(shrink_oracle(X, lambda)), tolerance = 1e-12)
  }
})

test_that("low-rank shrink matches inversion of the shrunken correlation", {
  for (dims in list(c(30, 120), c(12, 300), c(40, 41))) {
    X <- shrink_data(dims[1], dims[2], 12)
    fit <- pcorr(X, method = "shrink", return_details = TRUE)
    expect_identical(fit$route, "low_rank")
    expect_equal(fit$shrinkage, attr(shrinkage_corr(X), "lambda"), tolerance = 1e-12)
    expect_equal(bare(fit$pcor), bare(shrink_oracle(X, fit$shrinkage)), tolerance = 1e-10)
  }
})

test_that("shrink reproduces published reference values", {
  # Verified against corpcor 1.6.10 on pre-centred input; values from
  # pcor.shrink(), produced by dev/shrinkage_pcor_reference.R.
  idx <- cbind(c(1, 1, 2, 3, 2), c(2, 3, 3, 4, 5))
  ref <- list(
    list(n = 40, p = 6, seed = 101, lambda = 0.35285580975122116,
         values = c(0.10253842173393947, 0.057445586541278577, 0.12133396277686311,
                    0.07305585033530998, 0.23181243762914638),
         spv = c(0.94250050503146587, 0.80587940938961489, 0.9409885954943108,
                 0.86383663682484702)),
    list(n = 30, p = 120, seed = 2024, lambda = 0.50276859378958783,
         values = c(-0.0049861993018017478, 0.0097524492375786736, -0.031907417190189837,
                    -0.0053923353203007007, 0.0033911862298991449),
         spv = c(0.61649736192657723, 0.60573309670449504, 0.61174870038572959,
                 0.63310307397033794))
  )
  for (r in ref) {
    set.seed(r$seed)
    X <- matrix(rnorm(r$n * r$p), r$n, r$p)
    X <- X + 0.4 * rnorm(r$n)
    X <- sweep(X, 2, colMeans(X))
    fit <- pcorr(X, method = "shrink", return_details = TRUE)
    expect_equal(fit$shrinkage, r$lambda, tolerance = 1e-12)
    expect_equal(unname(fit$pcor[idx]), r$values, tolerance = 1e-10)
    expect_equal(unname(fit$spv[1:4]), r$spv, tolerance = 1e-10)
  }
})

test_that("standardised partial variances are the reciprocal precision diagonal", {
  for (dims in list(c(50, 10), c(30, 120))) {
    X <- shrink_data(dims[1], dims[2], 13)
    fit <- pcorr(X, method = "shrink", return_details = TRUE,
                 return_cov_precision = TRUE)
    R_l <- (1 - fit$shrinkage) * stats::cor(X)
    diag(R_l) <- 1
    expect_equal(unname(fit$spv), unname(1 / diag(solve(R_l))), tolerance = 1e-10)
    expect_equal(bare(fit$cov), bare(R_l), tolerance = 1e-12)
    expect_equal(fit$cov %*% fit$precision, diag(dims[2]),
                 tolerance = 1e-8, ignore_attr = TRUE)
  }
  plain <- pcorr(shrink_data(30, 120, 13), method = "shrink")
  expect_null(attr(plain, "spv", exact = TRUE))
})

test_that("ridge and OAS with p > n agree with an independent precision", {
  X <- shrink_data(40, 120, 14, common = 0)
  n <- nrow(X)
  Xc <- sweep(X, 2, colMeans(X))
  for (lambda in c(1e-2, 1e-6)) {
    fit <- pcorr(X, method = "ridge", lambda = lambda, return_details = TRUE)
    expect_identical(fit$route, "low_rank")
    ref <- pcor_of(svd_precision(Xc / sqrt(n - 1), lambda))
    expect_equal(bare(fit$pcor), bare(ref), tolerance = 1e-9)
  }

  # With lambda = 0 the covariance is singular and the 1e-8 jitter applies.
  zero <- pcorr(X, method = "ridge", lambda = 0, return_details = TRUE,
                return_cov_precision = TRUE)
  expect_identical(zero$jitter, 1e-8)
  ref <- pcor_of(svd_precision(Xc / sqrt(n - 1), 1e-8))
  expect_equal(bare(zero$pcor), bare(ref), tolerance = 1e-9)
  expect_true(all(is.finite(zero$precision)))

  oas <- pcorr(X, method = "oas", return_details = TRUE, return_cov_precision = TRUE)
  S <- crossprod(Xc) / n
  p <- ncol(X)
  trS <- sum(diag(S))
  trS2 <- sum(S^2)
  rho <- ((1 - 2 / p) * trS2 + trS^2) / ((n + 1 - 2 / p) * (trS2 - trS^2 / p))
  rho <- min(1, max(0, rho))
  expect_equal(oas$rho, rho, tolerance = 1e-12)
  ref <- pcor_of(svd_precision(sqrt((1 - rho) / n) * Xc, rho * trS / p))
  expect_equal(bare(oas$pcor), bare(ref), tolerance = 1e-10)
  Sigma <- (1 - rho) * S + diag(rho * trS / p, p)
  expect_equal(bare(oas$cov), bare(Sigma), tolerance = 1e-12)
})

test_that("supplied shrinkage gives the estimated fit when equal to it", {
  for (dims in list(c(50, 10), c(30, 120))) {
    X <- shrink_data(dims[1], dims[2], 15)
    est <- pcorr(X, method = "shrink", return_details = TRUE)
    sup <- pcorr(X, method = "shrink", shrinkage = est$shrinkage, return_details = TRUE)
    expect_false(sup$shrinkage_estimated)
    expect_identical(sup$pcor, est$pcor)
    other <- pcorr(X, method = "shrink", shrinkage = 0.8, return_details = TRUE)
    expect_equal(other$shrinkage, 0.8)
    expect_equal(bare(other$pcor), bare(shrink_oracle(X, 0.8)), tolerance = 1e-10)
  }
})

test_that("thresholded low-rank output equals the dense result", {
  X <- shrink_data(30, 150, 16)
  for (method in c("shrink", "ridge", "oas")) {
    fit <- function(...) {
      if (identical(method, "ridge")) pcorr(X, method = method, lambda = 0.05, ...)
      else pcorr(X, method = method, ...)
    }
    dense <- as.matrix(fit())
    for (thr in c(0, 0.02)) {
      for (dg in c(TRUE, FALSE)) {
        el <- fit(output = "edge_list", threshold = thr, diag = dg)
        sp <- fit(output = "sparse", threshold = thr, diag = dg)
        keep <- upper.tri(dense, diag = dg) & abs(dense) >= thr
        expect_equal(nrow(el), sum(keep))
        expect_identical(attr(el, "route", exact = TRUE), "low_rank")
        idx <- cbind(match(el$row, colnames(X)), match(el$col, colnames(X)))
        expect_identical(el$value, dense[idx])
        expect_identical(sum(abs(Matrix::triu(sp, k = if (dg) 0 else 1)) > 0), sum(keep))
        expect_equal(as.matrix(Matrix::triu(sp, k = if (dg) 0 else 1)),
                     dense * keep, ignore_attr = TRUE)
      }
    }
  }
})

test_that("a value exactly at the threshold is retained", {
  X <- shrink_data(30, 150, 27)
  dense <- as.matrix(pcorr(X, method = "shrink"))
  thr <- abs(dense[3, 7])
  el <- pcorr(X, method = "shrink", output = "edge_list", threshold = thr, diag = FALSE)
  keep <- upper.tri(dense) & abs(dense) >= thr
  expect_equal(nrow(el), sum(keep))
  expect_true(any(el$row == "V3" & el$col == "V7"))
})

test_that("shrink handles two columns, data frames and unnamed input", {
  X <- shrink_data(30, 2, 28)
  two <- pcorr(X, method = "shrink", return_details = TRUE)
  expect_equal(bare(two$pcor), bare(shrink_oracle(X, two$shrinkage)), tolerance = 1e-12)

  Y <- shrink_data(25, 60, 28)
  df <- data.frame(Y, label = rep(letters[1:5], 5), flag = rep(c(TRUE, FALSE), length.out = 25))
  expect_identical(pcorr(df, method = "shrink"), pcorr(Y, method = "shrink"))

  U <- unname(Y)
  el <- pcorr(U, method = "shrink", output = "edge_list", threshold = 0.02)
  ref <- as.matrix(pcorr(U, method = "shrink"))
  expect_gt(nrow(el), 0)
  expect_equal(nrow(el), sum(upper.tri(ref, diag = TRUE) & abs(ref) >= 0.02))
})

test_that("ridge with a small penalty and large variances uses the low-rank route", {
  X <- 100 * shrink_data(40, 120, 29, common = 0)
  n <- nrow(X)
  fit <- pcorr(X, method = "ridge", lambda = 1e-3, return_details = TRUE)
  expect_identical(fit$route, "low_rank")
  Xc <- sweep(X, 2, colMeans(X))
  ref <- pcor_of(svd_precision(Xc / sqrt(n - 1), 1e-3))
  expect_equal(bare(fit$pcor), bare(ref), tolerance = 1e-9)
})

test_that("low-rank screen does not depend on block size or threads", {
  X <- shrink_data(25, 97, 17)
  kernel <- matrixCorr:::pcorr_lowrank_threshold_triplets_cpp
  base <- kernel(X, "shrink", threshold = 0.01, diag = FALSE, block_size = 256L)
  ob <- order(base$i, base$j)
  base <- list(i = base$i[ob], j = base$j[ob], x = base$x[ob])
  # A BLAS may choose its kernel by block shape, so different block sizes
  # agree to rounding. The blocks do not depend on the thread count, so for
  # one block size the result is identical on any number of threads.
  for (bs in c(1L, 2L, 3L, 17L, 256L)) {
    one <- NULL
    for (th in c(1L, 2L, 4L)) {
      out <- kernel(X, "shrink", threshold = 0.01, diag = FALSE,
                    block_size = bs, n_threads = th)
      ord <- order(out$i, out$j)
      out <- list(i = out$i[ord], j = out$j[ord], x = out$x[ord])
      if (is.null(one)) one <- out
      expect_identical(out, one)
    }
    expect_identical(one$i, base$i)
    expect_identical(one$j, base$j)
    expect_equal(one$x, base$x, tolerance = 1e-12)
  }
  d1 <- pcorr(X, method = "shrink", n_threads = 1L)
  d4 <- pcorr(X, method = "shrink", n_threads = 4L)
  expect_identical(bare(d1), bare(d4))
})

test_that("shrink metadata is recorded on every output", {
  X <- shrink_data(30, 90, 18)
  m <- pcorr(X, method = "shrink")
  el <- pcorr(X, method = "shrink", output = "edge_list", threshold = 0.02)
  for (obj in list(m, el)) {
    expect_identical(attr(obj, "method", exact = TRUE), "partial_correlation_shrink")
    expect_identical(attr(obj, "partial_method", exact = TRUE), "shrink")
    expect_true(attr(obj, "shrinkage_estimated", exact = TRUE))
    expect_true(is.na(attr(obj, "lambda", exact = TRUE)))
    expect_true(is.na(attr(obj, "rho", exact = TRUE)))
    expect_identical(attr(obj, "route", exact = TRUE), "low_rank")
  }
  expect_equal(attr(m, "shrinkage", exact = TRUE), attr(el, "shrinkage", exact = TRUE))
  expect_identical(attr(m, "psd_status", exact = TRUE), "not_guaranteed")
  diag_el <- attr(el, "diagnostics", exact = TRUE)
  expect_identical(diag_el$n_complete, 30L)
  expect_identical(diag_el$n_conditioning, 88L)
  expect_identical(attr(el, "na_method", exact = TRUE), "error")
  expect_identical(attr(el, "n_complete", exact = TRUE), 30L)
  expect_null(attr(pcorr(X, method = "oas"), "shrinkage", exact = TRUE))
})

test_that("constant columns give NA rows for shrink and zero rows for ridge and OAS", {
  for (dims in list(c(50, 10), c(30, 120))) {
    X <- shrink_data(dims[1], dims[2], 19)
    X[, 4] <- 2.5
    fit <- pcorr(X, method = "shrink", return_details = TRUE)
    expect_true(all(is.na(fit$pcor[4, ])))
    expect_true(all(is.na(fit$pcor[, 4])))
    expect_true(is.na(fit$spv[4]))
    expect_false(anyNA(fit$pcor[-4, -4]))
    cp <- pcorr(X, method = "shrink", return_details = TRUE, return_cov_precision = TRUE)
    expect_equal(unname(c(cp$cov[4, 4], cp$precision[4, 4])), c(1, 1))
    expect_equal(unname(cp$cov[4, -4]), rep(0, dims[2] - 1))
    expect_equal(unname(cp$precision[4, -4]), rep(0, dims[2] - 1))
    ref <- shrink_oracle(X[, -4], fit$shrinkage)
    expect_equal(bare(fit$pcor[-4, -4]), bare(ref), tolerance = 1e-10)
    # stats::cor() inside the reference warns about the constant column.
    base <- suppressWarnings(schafer_shrink_base(X))
    expect_equal(fit$shrinkage, attr(base, "lambda"), tolerance = 1e-12)
    without <- pcorr(X[, -4], method = "shrink", return_details = TRUE)
    expect_equal(fit$shrinkage, without$shrinkage, tolerance = 1e-12)
    for (method in c("ridge", "oas")) {
      other <- estimate(pcorr(X, method = method, lambda = 0.05))
      expect_equal(unname(other[4, -4]), rep(0, dims[2] - 1))
    }
  }
})

test_that("zero shrinkage needs more observations than variables", {
  expect_error(pcorr(shrink_data(30, 120, 20), method = "shrink", shrinkage = 0),
               "singular")
  expect_error(pcorr(shrink_data(40, 40, 20), method = "shrink", shrinkage = 0),
               "singular")
  X <- shrink_data(60, 8, 20)
  zero <- pcorr(X, method = "shrink", shrinkage = 0)
  expect_equal(bare(zero), bare(pcorr(X)), tolerance = 1e-12)
  ident <- pcorr(shrink_data(30, 120, 20), method = "shrink", shrinkage = 1)
  expect_equal(bare(ident), diag(120))
  none <- pcorr(shrink_data(30, 120, 20), method = "shrink", shrinkage = 1,
                output = "edge_list", threshold = 1e-12, diag = FALSE)
  expect_equal(nrow(none), 0L)
})

test_that("shrink is invariant to separate rescaling and shifts", {
  for (dims in list(c(50, 10), c(30, 120))) {
    X <- shrink_data(dims[1], dims[2], 21)
    scale <- 10^seq(-6, 6, length.out = dims[2])
    Y <- sweep(sweep(X, 2, scale, "*"), 2, 1e3 * scale * seq_len(dims[2]), "+")
    a <- pcorr(X, method = "shrink", return_details = TRUE)
    b <- pcorr(Y, method = "shrink", return_details = TRUE)
    expect_equal(b$shrinkage, a$shrinkage, tolerance = 1e-10)
    expect_equal(bare(b$pcor), bare(a$pcor), tolerance = 1e-9)
  }
  # A column with a large mean and a small spread; the shift back is exact.
  for (dims in list(c(40, 8), c(20, 60))) {
    Y <- shrink_data(dims[1], dims[2], 23)
    Y[, 1] <- Y[, 1] * 1e-6 + 1e8
    Ys <- Y
    Ys[, 1] <- Ys[, 1] - 1e8
    expect_equal(attr(shrinkage_corr(Y), "lambda"), attr(shrinkage_corr(Ys), "lambda"),
                 tolerance = 1e-12)
    a <- pcorr(Y, method = "shrink", return_details = TRUE)
    b <- pcorr(Ys, method = "shrink", return_details = TRUE)
    expect_equal(a$shrinkage, b$shrinkage, tolerance = 1e-12)
    expect_equal(bare(a$pcor), bare(b$pcor), tolerance = 1e-12)
  }
  X <- shrink_data(30, 120, 22)
  big <- pcorr(X + 1e8, method = "shrink")
  expect_equal(bare(big), bare(pcorr(X, method = "shrink")), tolerance = 1e-6)
})

test_that("shrink arguments are validated", {
  X <- shrink_data(30, 12, 23)
  expect_error(pcorr(X, method = "ridge", shrinkage = 0.3), "shrinkage")
  expect_error(pcorr(X, shrinkage = 0.3), "shrinkage")
  expect_error(pcorr(X, method = "shrink", shrinkage = 1.5), "shrinkage")
  expect_error(pcorr(X, method = "shrink", shrinkage = -0.1), "shrinkage")
  expect_error(pcorr(X, method = "shrink", shrinkage = c(0.1, 0.2)), "shrinkage")
  expect_error(pcorr(X, method = "shrink", ci = TRUE), "ci")
  expect_error(pcorr(X, method = "shrink", return_p_value = TRUE), "return_p_value")
  expect_error(pcorr(X[1:2, ], method = "shrink"), "at least 3 rows")
  expect_error(pcorr(X, method = "shrink", n_threads = 0), "n_threads")
  expect_error(pcorr(X, method = "shrink", lambda = 0.1), "lambda")
  X_inf <- X
  X_inf[2, 3] <- Inf
  expect_error(pcorr(X_inf, method = "shrink"), "finite|missing")
  expect_error(
    pcorr(shrink_data(20, 60, 23), method = "shrink", output = "edge_list",
          return_details = TRUE),
    "point estimates only"
  )
})

test_that("shrink works with complete-case deletion and the workflow", {
  X <- shrink_data(40, 60, 24)
  X[3, 5] <- NA
  fit <- pcorr(X, method = "shrink", na_method = "complete", output = "edge_list",
               threshold = 0.02)
  expect_identical(attr(fit, "diagnostics", exact = TRUE)$n_complete, 39L)
  ref <- as.matrix(pcorr(X[-3, ], method = "shrink"))
  idx <- cbind(match(fit$row, colnames(X)), match(fit$col, colnames(X)))
  expect_identical(fit$value, ref[idx])

  fits <- fit_methods(
    X[-3, 1:12],
    methods = list(shrunk = method_spec("pcorr", method = "shrink"),
                   sample = method_spec("pcorr"))
  )
  expect_identical(
    extract_fit(fits, "shrunk"),
    pcorr(X[-3, 1:12], method = "shrink")
  )
})

test_that("shrink print, summary and plot carry the method label", {
  X <- shrink_data(30, 8, 25)
  fit <- pcorr(X, method = "shrink", return_details = TRUE)
  expect_true(any(grepl("shrinkage, lambda=", capture.output(print(fit)))))
  expect_no_error(capture.output(summary(pcorr(X, method = "shrink"))))
  skip_if_not_installed("ggplot2")
  p <- plot(fit)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$title, "shrinkage")
})

test_that("low-rank shrink scales to many variables", {
  skip_on_cran()
  X <- shrink_data(20, 20000, 26)
  elapsed <- system.time(
    el <- pcorr(X, method = "shrink", output = "edge_list", threshold = 8e-4,
                diag = FALSE, n_threads = 2L)
  )[["elapsed"]]
  message(sprintf("n = 20, p = 20000 thresholded shrink: %.1f s", elapsed))
  expect_s3_class(el, "corr_edge_list")
  expect_gt(nrow(el), 0)
  expect_true(all(abs(el$value) >= 8e-4))

  # Woodbury in base R: B = C^{-1} A with C C' = lambda I + A A'.
  n <- nrow(X)
  lambda <- attr(el, "shrinkage", exact = TRUE)
  Z <- scale(X)
  Z2 <- Z^2
  S_A <- sum(rowSums(Z2)^2 - rowSums(Z2^2))
  S_B <- sum(tcrossprod(Z)^2) - sum(colSums(Z2)^2)
  expect_equal(lambda, min(1, max(0, (n * S_A - S_B) / ((n - 1) * S_B))),
               tolerance = 1e-10)
  A <- sqrt((1 - lambda) / (n - 1)) * Z
  M <- tcrossprod(A)
  diag(M) <- diag(M) + lambda
  B <- backsolve(chol(M), A, transpose = TRUE)
  d <- 1 - colSums(B^2)
  i <- match(el$row, colnames(X))
  j <- match(el$col, colnames(X))
  ref <- colSums(B[, i, drop = FALSE] * B[, j, drop = FALSE]) / sqrt(d[i] * d[j])
  expect_equal(el$value, ref, tolerance = 1e-10)
})

test_that("zero shrinkage with p > n and few non constant columns adds no jitter", {
  set.seed(4)
  n <- 30
  X <- matrix(stats::rnorm(n * 60), n)
  X[, 21:60] <- 1
  colnames(X) <- paste0("V", 1:60)
  # Sample partial correlations of the non constant columns, from the inverse
  # of their correlation matrix.
  Theta <- solve(stats::cor(X[, 1:20]))
  d <- 1 / sqrt(diag(Theta))
  P <- -Theta * outer(d, d)
  diag(P) <- 1
  fit <- pcorr(X, method = "shrink", shrinkage = 0, return_details = TRUE,
               return_cov_precision = TRUE)
  expect_identical(fit$jitter, 0)
  expect_equal(bare(fit$pcor)[1:20, 1:20], unname(P), tolerance = 1e-10)
  expect_equal(unname(fit$precision[1:20, 1:20]), unname(Theta), tolerance = 1e-10)
  expect_true(all(is.na(bare(fit$pcor)[21, ])))
  el <- pcorr(X, method = "shrink", shrinkage = 0, output = "edge_list",
              threshold = 0.1, diag = FALSE)
  expect_equal(nrow(el), sum(upper.tri(P) & abs(P) >= 0.1))
})
