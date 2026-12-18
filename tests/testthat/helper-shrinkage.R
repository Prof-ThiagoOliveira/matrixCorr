# Independent base R reference for the Schafer and Strimmer shrinkage
# correlation, shared by the shrinkage correlation and partial correlation tests.
schafer_shrink_base <- function(X) {
  # Independent base-R reference for the Schafer-Strimmer shrinkage correlation
  # estimator (equal weights), following the empirical moment-based intensity
  # described by Schafer & Strimmer (2005) and implemented by corpcor.
  stopifnot(is.matrix(X), is.numeric(X))
  n <- nrow(X)
  p <- ncol(X)
  # Constant columns are expected here and give NA, which is handled below.
  R <- suppressWarnings(stats::cor(X))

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
