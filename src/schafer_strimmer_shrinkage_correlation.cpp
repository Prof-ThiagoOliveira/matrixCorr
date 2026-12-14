// Thiago de Paula Oliveira
// cor_shrink_ss.cpp — Schäfer–Strimmer shrinkage correlation

#include <RcppArmadillo.h>
#include <limits>
#include <cmath>
#include <algorithm>
#include "matrixCorr_detail.h"
#include "matrixCorr_omp.h"
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using matrixCorr_detail::linalg::centered_crossprod_no_copy;
using matrixCorr_detail::linalg::copy_upper_to_lower_inplace;

// X is n x p (no NA). Returns p x p shrinkage correlation matrix.
// [[Rcpp::export]]
Rcpp::NumericMatrix sss_cor_cpp(SEXP X_) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");

  const arma::uword n = Rf_nrows(X_);
  const arma::uword p = Rf_ncols(X_);
  if (n < 3 || p < 2) Rcpp::stop("Need >= 3 rows and >= 2 columns.");
  const bool use_omp = (p >= 64u && omp_get_max_threads() > 1);

  // No-copy view
  arma::mat X(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);

  // XtX = (X - mu)'(X - mu), computed without a centered copy of X.
  arma::rowvec mu;
  arma::mat XtX = centered_crossprod_no_copy(X, mu);

  // Sample covariance (unbiased)
  XtX /= static_cast<double>(n - 1);

  // Standard deviations; clamp tiny negatives on diagonal
  arma::vec s = arma::sqrt(
    arma::clamp(XtX.diag(), 0.0, std::numeric_limits<double>::infinity())
  );

  // Build sample correlation on XtX (upper triangle)
  arma::vec inv_s = 1.0 / s;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) if (use_omp)
  #endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
    const arma::uword uj = static_cast<arma::uword>(j);
    const double sj = inv_s[uj];
    if (!std::isfinite(sj) || sj == 0.0) continue;
    for (arma::uword i = 0; i <= uj; ++i) {
      const double si = inv_s[i];
      if (!std::isfinite(si) || si == 0.0) continue;
      XtX(i, uj) *= (si * sj);
    }
  }
  XtX.diag().ones();

  // Identify zero-variance columns to propagate NA later
  arma::uvec zero = arma::find(s == 0.0);

  // ------------------------------------------------------------
  // Schafer-Strimmer shrinkage intensity lambda (equal weights, w_i = 1/n).
  // xs = (X - mean) / sd (sample sd, n-1).
  // xsw = xs / sqrt(n), B = xsw' * xsw = (n-1)/n * R.
  // sE2R = sum(B^2) - sum(colSums(xsw^2)^2) = sum(B^2) - p*((n-1)/n)^2
  // sER2 = (sum_i (rowSum(xs_ij^2))^2 - sum_{i,j} xs_ij^4) / n
  // lambda = clamp(((sER2 - sE2R) / sE2R) * 1/(n-1), 0, 1)
  // ------------------------------------------------------------
  double lambda = 1.0;
  const double dn = static_cast<double>(n);
  // Build standardized data xs (n x p), zero for zero-variance columns.
  arma::mat xs(n, p, arma::fill::zeros);
  for (arma::uword j = 0; j < p; ++j) {
    const double sj = s[j];
    if (!std::isfinite(sj) || sj == 0.0) continue;
    const double mj = mu[j];
    const double invsj = 1.0 / sj;
    for (arma::uword i = 0; i < n; ++i) {
      xs(i, j) = (X(i, j) - mj) * invsj;
    }
  }
  // sE2R via B = (n-1)/n * R, where R is XtX (correlation, upper triangle filled)
  const double scaleB = (dn - 1.0) / dn;
  long double sE2R = 0.0L;
  for (arma::uword j = 0; j < p; ++j) {
    if (!(s[j] > 0.0) || !std::isfinite(s[j])) continue;
    for (arma::uword i = 0; i < p; ++i) {
      if (!(s[i] > 0.0) || !std::isfinite(s[i])) continue;
      double rij = (i <= j) ? XtX(i, j) : XtX(j, i);
      if (!std::isfinite(rij)) continue;
      const double bij = scaleB * rij;
      sE2R += static_cast<long double>(bij) * static_cast<long double>(bij);
    }
  }
  // subtract sum(colSums(xsw^2)^2); for nonzero-variance cols colSums(xsw^2)=(n-1)/n
  arma::uword p_nz = 0;
  for (arma::uword j = 0; j < p; ++j) {
    if (s[j] > 0.0 && std::isfinite(s[j])) ++p_nz;
  }
  const double colsq = (dn - 1.0) / dn;
  sE2R -= static_cast<long double>(p_nz) * static_cast<long double>(colsq) * static_cast<long double>(colsq);

  // sER2 = (sum_i (sum_j xs_ij^2)^2 - sum_{i,j} xs_ij^4) / n
  long double sER2 = 0.0L;
  #ifdef _OPENMP
  #pragma omp parallel for reduction(+:sER2) schedule(static) if (use_omp)
  #endif
  for (arma::sword ii = 0; ii < static_cast<arma::sword>(n); ++ii) {
    const arma::uword i = static_cast<arma::uword>(ii);
    long double rowsum = 0.0L;
    long double rowsum4 = 0.0L;
    for (arma::uword j = 0; j < p; ++j) {
      const double v = xs(i, j);
      const double v2 = v * v;
      rowsum += static_cast<long double>(v2);
      rowsum4 += static_cast<long double>(v2 * v2);
    }
    sER2 += rowsum * rowsum - rowsum4;
  }
  sER2 /= static_cast<long double>(dn);

  if (sE2R > 0.0L) {
    lambda = static_cast<double>(((sER2 - sE2R) / sE2R) * (1.0 / (dn - 1.0)));
    lambda = std::max(0.0, std::min(1.0, lambda));
  } else {
    lambda = 1.0;
  }
  const double shrink = 1.0 - lambda;

  // ------------------------------------------------------------
  // R_shrunk = (1-lambda)R; diag=1
  // ------------------------------------------------------------
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) if (use_omp)
    #endif
    for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
      const arma::uword uj = static_cast<arma::uword>(j);
      XtX(uj, uj) = 1.0;
      for (arma::uword i = 0; i < uj; ++i) {
        const double rij = XtX(i, uj);
        if (std::isfinite(rij)) {
          XtX(i, uj) = shrink * rij;
        }
      }
    }
  copy_upper_to_lower_inplace(XtX);

  // Propagate NA for zero-variance columns
  for (arma::uword k = 0; k < zero.n_elem; ++k) {
    const arma::uword j = zero[k];
    XtX.row(j).fill(arma::datum::nan);
    XtX.col(j).fill(arma::datum::nan);
    XtX(j, j) = arma::datum::nan;
  }

  // shrinkage correlation matrix
  Rcpp::NumericMatrix out = Rcpp::wrap(XtX);
  out.attr("lambda") = lambda;
  return out;
}
