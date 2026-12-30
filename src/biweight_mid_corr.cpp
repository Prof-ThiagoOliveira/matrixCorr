// Thiago de Paula Oliveira
// src-bicor.cpp
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]
#include <RcppArmadillo.h>
#include <limits>     // for std::numeric_limits
#include <cmath>      // for std::floor, std::ceil
#include <algorithm>  // for std::max
#include "matrixCorr_omp.h"
#include "symmetric_crossprod.h"
#include "threshold_triplets.h"

// only what we use from matrixCorr_detail
#include "matrixCorr_detail.h"
using namespace matrixCorr_detail;
using matrixCorr_detail::standardise_bicor::standardise_bicor_column;
using matrixCorr_detail::standardise_bicor::standardise_bicor_column_weighted;

using namespace Rcpp;
using namespace arma;

namespace {

// Z'Z for the standardised columns, limited to [-1, 1]. Rows and columns of
// degenerate columns are missing, and the diagonal is 1.
Rcpp::NumericMatrix bicor_from_scores(const arma::mat& Z,
                                      const std::vector<unsigned char>& col_valid) {
  const arma::uword p = Z.n_cols;
  Rcpp::NumericMatrix out(static_cast<int>(p), static_cast<int>(p));
  symmetric::crossprod_upper(Z, out.begin());
  for (arma::uword k = 0; k < p; ++k) {
    double* col = out.begin() + k * p;
    for (arma::uword j = 0; j < k; ++j) {
      double& val = col[j];
      if (!col_valid[j] || !col_valid[k]) val = arma::datum::nan;
      else if (val > 1.0) val = 1.0;
      else if (val < -1.0) val = -1.0;
    }
    col[k] = 1.0;
  }
  symmetric::mirror_upper(out.begin(), p);
  return out;
}

} // namespace

// Biweight mid-correlation matrix
//
// Computes the biweight mid-correlation for all column pairs of X.
// No missing/Inf values are allowed in X for this fast variant.
// Set `pearson_fallback=1` (individual) to obtain the hybrid correlation when
// MAD==0 in a column.
// X Numeric matrix (rows = observations, cols = variables).
// c_const Tuning constant multiplying raw MAD (default 9.0).
// maxPOutliers Maximum proportion of low *and* high outliers to permit (>0 to cap).
// If < 1, columns are side-rescaled so that these quantiles (if beyond |u>=1) map to |u|=1.
// pearson_fallback 0 = never (returns NA for MAD==0); 1 = individual fallback when needed;
// 2 = force Pearson for all columns (i.e., ordinary Pearson).
// n_threads Number of OpenMP threads (>=1).
// Symmetric p x p matrix of correlations. Diagonals are 1 where defined, NA if
// the column is degenerate.
// [[Rcpp::export]]
Rcpp::NumericMatrix bicor_matrix_cpp(const arma::mat &X,
                           const double c_const = 9.0,
                           const double maxPOutliers = 1.0,
                           const int pearson_fallback = 1,
                           const int n_threads = 1) {
  const std::size_t n = X.n_rows, p = X.n_cols;
  if (p == 0 || n < 2) stop("X must have >=2 rows and >=1 column.");
  if (!X.is_finite()) stop("X contains NA/NaN/Inf; please handle missingness upstream.");

  // Standardised columns
  arma::mat Z(n, p, fill::zeros);
  std::vector<unsigned char> col_valid(p, 0);

  // Standardise each column in parallel
#ifdef _OPENMP
  omp_set_num_threads(std::max(1, n_threads));
#pragma omp parallel for schedule(static)
#endif
  for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(p); ++j) {
    bool ok = false;
    arma::vec zcol(Z.colptr(static_cast<arma::uword>(j)), n, false, true);
    standardise_bicor_column(X.col(j), zcol, pearson_fallback, c_const, maxPOutliers, ok);
    col_valid[static_cast<std::size_t>(j)] = ok ? 1u : 0u;
  }

  return bicor_from_scores(Z, col_valid);
}

// bicor for two vectors (hybrid if one side falls back to Pearson).
// [[Rcpp::export]]
double bicor_vec_cpp(const arma::vec &x, const arma::vec &y,
                     const double c_const = 9.0,
                     const double maxPOutliers = 1.0,
                     const int pearson_fallback = 1) {
  if (x.n_elem != y.n_elem) stop("x and y must have the same length.");
  if (!x.is_finite() || !y.is_finite()) stop("x or y contains NA/NaN/Inf.");

  arma::vec zx(x.n_elem, fill::zeros), zy(y.n_elem, fill::zeros);
  bool okx=false, oky=false;
  standardise_bicor_column(x, zx, pearson_fallback, c_const, maxPOutliers, okx);
  standardise_bicor_column(y, zy, pearson_fallback, c_const, maxPOutliers, oky);

  double val = arma::dot(zx, zy);
  if (std::isfinite(val)) {
    if (val > 1.0) val = 1.0;
    else if (val < -1.0) val = -1.0;
  }
  // If either side is degenerate, return NA
  if (!okx || !oky) return std::numeric_limits<double>::quiet_NaN();
  return val;
}

// [[Rcpp::export]]
arma::mat bicor_matrix_pairwise_cpp(const arma::mat &X,
                                    const double c_const = 9.0,
                                    const double maxPOutliers = 1.0,
                                    const int pearson_fallback = 1,
                                    const int min_n = 5,
                                    const int n_threads = 1) {
  const std::size_t n = X.n_rows, p = X.n_cols;
  if (p == 0 || n < 2) stop("X must have >=2 rows and >=1 column.");

  // initialise with NaN (constructor can't take 'datum::nan')
  arma::mat R(p, p, arma::fill::none);
  R.fill(arma::datum::nan);

  std::vector<arma::uvec> finite_idx(p);
  for (std::size_t j = 0; j < p; ++j) {
    finite_idx[j] = arma::find_finite(X.col(j));
  }

#ifdef _OPENMP
  omp_set_num_threads(std::max(1, n_threads));
#pragma omp parallel for schedule(dynamic)
#endif
  for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(p); ++j) {
    const arma::uvec& idx_j = finite_idx[static_cast<std::size_t>(j)];
    for (std::size_t k = static_cast<std::size_t>(j); k < p; ++k) {
      if (k == static_cast<std::size_t>(j)) continue;  // handle diagonal later

      const arma::uvec& idx_k = finite_idx[k];
      const std::size_t possible = std::min(idx_j.n_elem, idx_k.n_elem);
      if (possible < static_cast<std::size_t>(min_n)) continue;

      static thread_local std::vector<arma::uword> overlap_idx;
      overlap_idx.clear();
      overlap_idx.reserve(possible);

      arma::uword ia = 0, ib = 0;
      while (ia < idx_j.n_elem && ib < idx_k.n_elem) {
        const arma::uword a_val = idx_j[ia];
        const arma::uword b_val = idx_k[ib];
        if (a_val == b_val) {
          overlap_idx.push_back(a_val);
          ++ia; ++ib;
        } else if (a_val < b_val) {
          ++ia;
        } else {
          ++ib;
        }
      }

      const std::size_t overlap_n = overlap_idx.size();
      if (overlap_n < static_cast<std::size_t>(min_n)) continue;

      static thread_local arma::vec xbuf;
      static thread_local arma::vec ybuf;
      xbuf.set_size(overlap_n);
      ybuf.set_size(overlap_n);

      const double* colj_ptr = X.colptr(static_cast<arma::uword>(j));
      const double* colk_ptr = X.colptr(static_cast<arma::uword>(k));
      for (std::size_t t = 0; t < overlap_n; ++t) {
        const arma::uword row = overlap_idx[t];
        xbuf[t] = colj_ptr[row];
        ybuf[t] = colk_ptr[row];
      }

      static thread_local arma::vec zj_buf;
      static thread_local arma::vec zk_buf;
      bool okj = false, okk = false;
      standardise_bicor_column(xbuf, zj_buf, pearson_fallback, c_const, maxPOutliers, okj);
      standardise_bicor_column(ybuf, zk_buf, pearson_fallback, c_const, maxPOutliers, okk);

      double val = arma::datum::nan;
      if (okj && okk) {
        val = arma::dot(zj_buf, zk_buf);
        if (std::isfinite(val)) {
          if (val > 1.0) val = 1.0;
          else if (val < -1.0) val = -1.0;
        }
      }
      R(j, k) = val;
      R(k, j) = val;
    }
  }

  for (std::size_t j = 0; j < p; ++j) {
    if (finite_idx[j].n_elem < 2) {
      R.row(j).fill(arma::datum::nan);
      R.col(j).fill(arma::datum::nan);
      R(j, j) = 1.0;
    } else {
      R(j, j) = 1.0;
    }
  }
  return R;
}

// Complete-data bicor upper-triplet kernel for thresholded outputs.
// [[Rcpp::export]]
Rcpp::List bicor_threshold_triplets_cpp(const arma::mat& X,
                                        const double c_const = 9.0,
                                        const double maxPOutliers = 1.0,
                                        const int pearson_fallback = 1,
                                        const double threshold = 0.0,
                                        const bool diag = true,
                                        const int block_size = 256,
                                        const int n_threads = 1) {
  const std::size_t n = X.n_rows, p = X.n_cols;
  if (p == 0 || n < 2) stop("X must have >=2 rows and >=1 column.");
  if (!X.is_finite()) stop("X contains NA/NaN/Inf; please handle missingness upstream.");
  if (!(threshold >= 0.0) || !std::isfinite(threshold)) stop("threshold must be finite and >= 0.");
  if (block_size < 1) stop("block_size must be >= 1.");

  arma::mat Z(n, p, fill::zeros);
  std::vector<unsigned char> col_valid(p, 0u);

#ifdef _OPENMP
  omp_set_num_threads(std::max(1, n_threads));
#pragma omp parallel for schedule(static)
#endif
  for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(p); ++j) {
    bool ok = false;
    arma::vec zcol(Z.colptr(static_cast<arma::uword>(j)), n, false, true);
    standardise_bicor_column(X.col(static_cast<arma::uword>(j)), zcol, pearson_fallback, c_const, maxPOutliers, ok);
    col_valid[static_cast<std::size_t>(j)] = ok ? 1u : 0u;
  }

  const auto trip = matrixCorr_detail::threshold_triplets::collect_upper_triplets(
    p,
    static_cast<std::size_t>(block_size),
    diag,
    threshold,
    [&](std::size_t j0, std::size_t j1, std::size_t k0, std::size_t k1) -> arma::mat {
      arma::mat blk = symmetric::block_crossprod(Z, j0, j1, k0, k1);

      for (std::size_t c = 0u; c < (k1 - k0); ++c) {
        const std::size_t gk = k0 + c;
        const std::size_t last = j0 == k0 ? c + 1u : j1 - j0;
        double* col = blk.colptr(static_cast<arma::uword>(c));
        for (std::size_t r = 0u; r < last; ++r) {
          const std::size_t gj = j0 + r;
          if (gj == gk) col[r] = 1.0;
          else if (!col_valid[gj] || !col_valid[gk]) col[r] = NA_REAL;
          else if (col[r] > 1.0) col[r] = 1.0;
          else if (col[r] < -1.0) col[r] = -1.0;
        }
      }
      return blk;
    },
    n_threads
  );

  return matrixCorr_detail::threshold_triplets::as_list(trip);
}


// [[Rcpp::export]]
Rcpp::NumericMatrix bicor_matrix_weighted_cpp(const arma::mat &X,
                                    const arma::vec &w,
                                    const double c_const = 9.0,
                                    const double maxPOutliers = 1.0,
                                    const int pearson_fallback = 1,
                                    const int n_threads = 1) {
  const std::size_t n = X.n_rows, p = X.n_cols;
  if (p == 0 || n < 2) stop("X must have >=2 rows and >=1 column.");
  if (w.n_elem != n) stop("Length of weights `w` must match nrow(X).");
  if (!X.is_finite()) stop("X contains NA/NaN/Inf; use pairwise kernel or clean data.");
  if (!w.is_finite() || arma::any(w < 0)) stop("Weights must be finite and non-negative.");

  arma::mat Z(n, p, arma::fill::zeros);
  std::vector<unsigned char> col_valid(p, 0);

#ifdef _OPENMP
  omp_set_num_threads(std::max(1, n_threads));
#pragma omp parallel for schedule(static)
#endif
  for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(p); ++j) {
    bool ok = false;
    arma::vec zcol(Z.colptr(static_cast<arma::uword>(j)), n, false, true);
    standardise_bicor_column_weighted(X.col(j), w, zcol, pearson_fallback, c_const, maxPOutliers, ok);
    col_valid[static_cast<std::size_t>(j)] = ok ? 1u : 0u;
  }

  return bicor_from_scores(Z, col_valid);
}

// [[Rcpp::export]]
arma::mat bicor_matrix_weighted_pairwise_cpp(const arma::mat &X,
                                             const arma::vec &w,
                                             const double c_const = 9.0,
                                             const double maxPOutliers = 1.0,
                                             const int pearson_fallback = 1,
                                             const int min_n = 5,
                                             const int n_threads = 1) {
  const std::size_t n = X.n_rows, p = X.n_cols;
  if (p == 0 || n < 2) stop("X must have >=2 rows and >=1 column.");
  if (w.n_elem != n)   stop("Length of weights `w` must match nrow(X).");
  if (!w.is_finite() || arma::any(w < 0)) stop("Weights must be finite and non-negative.");

  arma::mat R(p, p, arma::fill::none);
  R.fill(arma::datum::nan);

  std::vector<arma::uvec> finite_idx(p);
  for (std::size_t j = 0; j < p; ++j) {
    finite_idx[j] = arma::find_finite(X.col(j));
  }

#ifdef _OPENMP
  omp_set_num_threads(std::max(1, n_threads));
#pragma omp parallel for schedule(dynamic)
#endif
  for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(p); ++j) {
    const arma::uvec& idx_j = finite_idx[static_cast<std::size_t>(j)];
    for (std::size_t k = static_cast<std::size_t>(j); k < p; ++k) {
      if (k == static_cast<std::size_t>(j)) continue;

      const arma::uvec& idx_k = finite_idx[k];
      const std::size_t possible = std::min(idx_j.n_elem, idx_k.n_elem);
      if (possible < static_cast<std::size_t>(min_n)) continue;

      static thread_local std::vector<arma::uword> overlap_idx;
      overlap_idx.clear();
      overlap_idx.reserve(possible);

      arma::uword ia = 0, ib = 0;
      while (ia < idx_j.n_elem && ib < idx_k.n_elem) {
        const arma::uword a_val = idx_j[ia];
        const arma::uword b_val = idx_k[ib];
        if (a_val == b_val) {
          overlap_idx.push_back(a_val);
          ++ia; ++ib;
        } else if (a_val < b_val) {
          ++ia;
        } else {
          ++ib;
        }
      }

      const std::size_t overlap_n = overlap_idx.size();
      if (overlap_n < static_cast<std::size_t>(min_n)) continue;

      static thread_local arma::vec xbuf;
      static thread_local arma::vec ybuf;
      static thread_local arma::vec wbuf;
      xbuf.set_size(overlap_n);
      ybuf.set_size(overlap_n);
      wbuf.set_size(overlap_n);

      const double* colj_ptr = X.colptr(static_cast<arma::uword>(j));
      const double* colk_ptr = X.colptr(static_cast<arma::uword>(k));
      const double* w_ptr    = w.memptr();
      for (std::size_t t = 0; t < overlap_n; ++t) {
        const arma::uword row = overlap_idx[t];
        xbuf[t] = colj_ptr[row];
        ybuf[t] = colk_ptr[row];
        wbuf[t] = w_ptr[row];
      }

      static thread_local arma::vec zj_buf;
      static thread_local arma::vec zk_buf;
      bool okj = false, okk = false;
      standardise_bicor_column_weighted(xbuf, wbuf, zj_buf, pearson_fallback, c_const, maxPOutliers, okj);
      standardise_bicor_column_weighted(ybuf, wbuf, zk_buf, pearson_fallback, c_const, maxPOutliers, okk);

      double val = arma::datum::nan;
      if (okj && okk) {
        val = arma::dot(zj_buf, zk_buf);
        if (std::isfinite(val)) {
          if (val > 1.0) val = 1.0;
          else if (val < -1.0) val = -1.0;
        }
      }
      R(j, k) = val;
      R(k, j) = val;
    }
  }

  for (std::size_t j = 0; j < p; ++j) {
    if (finite_idx[j].n_elem < 2) {
      R.row(j).fill(arma::datum::nan);
      R.col(j).fill(arma::datum::nan);
      R(j, j) = 1.0;
    } else {
      R(j, j) = 1.0;
    }
  }
  return R;
}
