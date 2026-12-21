# Extracted from test_schafer_corr.R:239

# prequel ----------------------------------------------------------------------
schafer_shrink_reference <- function(X) {
  # Independent base-R reference for the Schafer-Strimmer shrinkage correlation
  # estimator (equal weights), following the empirical-moment intensity
  # lambda* = sum_{i<j} Var(q_ij) / sum_{i<j} E[q_ij]^2, q_k,ij = z_ki * z_kj,
  # clipped to [0, 1] (Schafer & Strimmer, 2005). Pairwise product means and
  # sampling variances are computed directly (no C++-style algebraic shortcuts).
  # Intended only for small-scale numerical verification.
  X <- as.matrix(X)

  stopifnot(
    is.numeric(X),
    all(is.finite(X)),
    nrow(X) >= 2L,
    ncol(X) >= 1L
  )

  n <- nrow(X)
  p <- ncol(X)

  s <- apply(X, 2L, stats::sd)
  valid <- is.finite(s) & s > 0
  idx <- which(valid)

  R <- matrix(
    NA_real_,
    nrow = p,
    ncol = p,
    dimnames = list(colnames(X), colnames(X))
  )

  lambda <- 1

  if (length(idx) >= 1L) {
    R[cbind(idx, idx)] <- 1
  }

  if (length(idx) >= 2L) {
    Z <- scale(X[, idx, drop = FALSE])

    numerator <- 0
    denominator <- 0

    for (j in seq_len(ncol(Z) - 1L)) {
      for (k in seq.int(j + 1L, ncol(Z))) {
        q <- Z[, j] * Z[, k]

        numerator <- numerator +
          stats::var(q) / n

        denominator <- denominator +
          mean(q)^2
      }
    }

    if (denominator > 0) {
      lambda <- min(1, max(0, numerator / denominator))
    }

    R_valid <- stats::cor(X[, idx, drop = FALSE])
    R_valid <- (1 - lambda) * R_valid
    diag(R_valid) <- 1

    R[idx, idx] <- R_valid
  }

  attr(R, "lambda") <- lambda
  R
}
schafer_shrink_base <- schafer_shrink_reference
drop_schafer_attrs <- function(x) {
  m <- as.matrix(x)
  attributes(m) <- attributes(m)[c("dim", "dimnames")]
  m
}

# test -------------------------------------------------------------------------
set.seed(123)
Xg <- matrix(rnorm(80 * 30), 80, 30)
R_pkg <- shrinkage_corr(Xg)
R_ref <- schafer_shrink_reference(Xg)
expect_equal(attr(R_pkg, "lambda"), attr(R_ref, "lambda"), tolerance = 1e-10)
expect_equal(drop_schafer_attrs(R_pkg), drop_schafer_attrs(R_ref), tolerance = 1e-10)
set.seed(321)
Xng <- matrix((rexp(90 * 12) - 1) ^ 2, 90, 12)
R_pkg2 <- shrinkage_corr(Xng)
R_ref2 <- schafer_shrink_reference(Xng)
expect_equal(attr(R_pkg2, "lambda"), attr(R_ref2, "lambda"), tolerance = 1e-10)
expect_equal(drop_schafer_attrs(R_pkg2), drop_schafer_attrs(R_ref2), tolerance = 1e-10)
