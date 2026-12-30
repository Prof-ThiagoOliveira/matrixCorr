// Thiago de Paula Oliveira
// cor_shrink_ss.cpp — Schäfer–Strimmer shrinkage correlation

#include <RcppArmadillo.h>
#include <cmath>
#include "matrixCorr_detail.h"
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using matrixCorr_detail::cov_shrinkage::standardised_correlation;
using matrixCorr_detail::cov_shrinkage::schafer_strimmer_lambda;

// X is n x p (no NA). Returns the p x p shrinkage correlation matrix
// (1 - lambda) R + lambda I, with NA rows and columns for constant columns.
// [[Rcpp::export]]
Rcpp::NumericMatrix sss_cor_cpp(SEXP X_) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");

  const arma::uword n = Rf_nrows(X_);
  const arma::uword p = Rf_ncols(X_);
  if (n < 3 || p < 2) Rcpp::stop("Need >= 3 rows and >= 2 columns.");

  arma::mat X(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);
  Rcpp::NumericMatrix out(static_cast<int>(p), static_cast<int>(p));
  arma::mat R(out.begin(), p, p, false, true);
  const matrixCorr_detail::cov_shrinkage::StandardisedCorrelation sc = standardised_correlation(X, R);
  const double lambda = schafer_strimmer_lambda(sc.S_A, sc.S_B, static_cast<double>(n));
  const double shrink = 1.0 - lambda;

  for (arma::uword j = 0; j < p; ++j) {
    for (arma::uword i = 0; i <= j; ++i) {
      if (sc.valid[i] == 0u || sc.valid[j] == 0u) {
        R(i, j) = arma::datum::nan;
      } else if (i != j) {
        R(i, j) *= shrink;
      }
    }
  }

  matrixCorr_detail::symmetric::mirror_upper(out.begin(), p);
  out.attr("lambda") = lambda;
  return out;
}
