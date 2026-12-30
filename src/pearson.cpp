// Thiago de Paula Oliveira
// pearson.cpp -- upper-triangular Pearson kernel with a single mirror pass
#include <RcppArmadillo.h>
#include <algorithm>
#include <limits>
#include <cmath>
#include <vector>
#include "centered_crossproducts.h"
#include "correlation_math.h"
#include "symmetric_crossprod.h"
#include "threshold_triplets.h"
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using matrixCorr::correlation_math::clamp_corr_na;
using matrixCorr::correlation_math::fisher_z;
using matrixCorr::correlation_math::fisher_z_inv;

using matrixCorr_detail::centered_crossproducts::ColumnCenters;
using matrixCorr_detail::centered_crossproducts::largest_finite_magnitude;
using matrixCorr_detail::centered_crossproducts::needs_centering;
using matrixCorr_detail::centered_crossproducts::sum_four_columns;

// Rescale only columns whose magnitudes threaten the cross-products.
inline arma::mat pearson_rescale(const arma::mat& input) {
  arma::mat scaled;
  for (arma::uword j = 0; j < input.n_cols; ++j) {
    const double* col = input.colptr(j);
    const double largest = largest_finite_magnitude(col, input.n_rows);
    if (largest == 0.0 || (largest >= 1e-70 && largest <= 1e70)) continue;
    if (scaled.is_empty()) scaled = input;
    const int exponent = std::ilogb(largest);
    for (arma::uword i = 0; i < input.n_rows; ++i) {
      if (std::isfinite(col[i])) scaled(i, j) = std::scalbn(col[i], -exponent);
    }
  }
  return scaled;
}

struct PearsonScaleInfo {
  arma::rowvec mu;
  arma::vec inv_s;
  std::vector<unsigned char> valid;
  ColumnCenters centers;
};

inline PearsonScaleInfo compute_pearson_scale_info(const arma::mat& X) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  const double n_d = static_cast<double>(n);

  PearsonScaleInfo out{
    arma::rowvec(p, arma::fill::zeros),
    arma::vec(p, arma::fill::zeros),
    std::vector<unsigned char>(static_cast<std::size_t>(p), 0u),
    ColumnCenters()
  };

  // Sums and sums of squares, four columns at a time.
  arma::vec sums(p), squares(p);
  const arma::sword groups = static_cast<arma::sword>(p / 4u);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (arma::sword g = 0; g < groups; ++g) {
    const arma::uword first = 4u * static_cast<arma::uword>(g);
    sum_four_columns(X, first, [](const double x, int) { return x; }, sums.memptr() + first);
    sum_four_columns(X, first, [](const double x, int) { return x * x; }, squares.memptr() + first);
  }
  for (arma::uword j = 4u * static_cast<arma::uword>(groups); j < p; ++j) {
    const double* xj = X.colptr(j);
    double sum = 0.0, sumsq = 0.0;
    for (arma::uword i = 0; i < n; ++i) {
      sum += xj[i];
      sumsq += xj[i] * xj[i];
    }
    sums[j] = sum;
    squares[j] = sumsq;
  }

  int center = 0;
  for (arma::uword uj = 0; uj < p; ++uj) {
    const double sumsq = squares[uj];
    const double mu = sums[uj] / n_d;
    const double d = sumsq - n_d * mu * mu;

    center |= needs_centering(mu, d / n_d);
    out.mu[uj] = mu;
    if (d > 0.0 && std::isfinite(d)) {
      out.inv_s[uj] = 1.0 / std::sqrt(d);
      out.valid[static_cast<std::size_t>(uj)] = 1u;
    }
  }

  if (center != 0) {
    out.centers = ColumnCenters(X);
    // The centered cross-product already includes the mean correction.
    out.mu.zeros();
    for (arma::uword j = 0; j < p; ++j) {
      const double d = out.centers.sum_squares[j];
      out.valid[j] = d > 0.0 && std::isfinite(d);
      out.inv_s[j] = out.valid[j] ? 1.0 / std::sqrt(d) : 0.0;
    }
  }

  return out;
}

// X is n x p (double, no NA). Returns p x p Pearson correlation matrix.
// [[Rcpp::export]]
Rcpp::NumericMatrix pearson_matrix_cpp(SEXP X_) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");

  const arma::uword n = Rf_nrows(X_);
  const arma::uword p = Rf_ncols(X_);
  if (n < 2 || p < 2) Rcpp::stop("Need >= 2 rows and >= 2 columns.");

  const arma::mat input(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);
  const arma::mat scaled = pearson_rescale(input);
  const arma::mat& X = scaled.is_empty() ? input : scaled;
  const double n_d = static_cast<double>(n);

  const PearsonScaleInfo scale = compute_pearson_scale_info(X);
  const double* mu_ptr = scale.mu.memptr();
  const double* inv_ptr = scale.inv_s.memptr();
  const std::vector<unsigned char>& valid = scale.valid;

  // Everything is computed in the memory of the result.
  Rcpp::NumericMatrix result(static_cast<int>(p), static_cast<int>(p));
  arma::mat R(result.begin(), p, p, false, true);

  if (scale.centers.active()) {
    scale.centers.add_crossprod(X, 0, p, 0, p, R);
  } else {
#if defined(ARMA_USE_BLAS)
    const arma::blas_int N = static_cast<arma::blas_int>(p);
    const arma::blas_int K = static_cast<arma::blas_int>(n);
    const double alpha = 1.0;
    const double beta = 0.0;
    const char uplo = 'U';
    const char trans = 'T';
    arma::blas::syrk<double>(
      &uplo, &trans, &N, &K,
      &alpha, X.memptr(), &K,
      &beta, R.memptr(), &N
    );
#else
    R = X.t() * X;
#endif
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
  const arma::uword uj = static_cast<arma::uword>(j);
  const bool valid_j = valid[static_cast<std::size_t>(uj)] != 0u;
  const double mu_j = mu_ptr[uj];
  const double inv_j = inv_ptr[uj];

  for (arma::uword i = 0; i < uj; ++i) {
    double val = NA_REAL;

    if (valid_j && valid[static_cast<std::size_t>(i)] != 0u) {
      const double num = R(i, uj) - n_d * mu_ptr[i] * mu_j;
      val = clamp_corr_na(num * inv_ptr[i] * inv_j);
    }

    R(i, uj) = val;
  }

  R(uj, uj) = valid_j ? 1.0 : NA_REAL;
}

  matrixCorr_detail::symmetric::mirror_upper(R.memptr(), p);
  return result;
}

// Complete data prepared once for blockwise Pearson coefficients. Columns
// [0, p_rows) give the rows of the coefficient matrix. In square mode the same
// columns give its columns; otherwise columns [p_rows, p) do.
class PearsonBlocks {
public:
  PearsonBlocks(SEXP x, const arma::uword p_cols)
    : input_(REAL(x), Rf_nrows(x), Rf_ncols(x), false, true),
      scaled_(pearson_rescale(input_)),
      data_(scaled_.is_empty() ? input_ : scaled_),
      scale_(compute_pearson_scale_info(data_)),
      n_d_(static_cast<double>(data_.n_rows)),
      square_(p_cols == 0u),
      offset_(square_ ? 0u : data_.n_cols - p_cols) {}

  std::size_t rows() const { return square_ ? data_.n_cols : offset_; }
  std::size_t cols() const { return square_ ? data_.n_cols : data_.n_cols - offset_; }
  bool square() const { return square_; }

  // Coefficients for rows [j0, j1) and columns [k0, k1). Undefined values are
  // NA. In square mode a diagonal block fills its upper triangle only.
  arma::mat operator()(const std::size_t j0, const std::size_t j1,
                       const std::size_t k0, const std::size_t k1) const {
    const std::size_t c0 = k0 + offset_;
    const std::size_t c1 = k1 + offset_;
    arma::mat blk;
    if (scale_.centers.active()) {
      blk = scale_.centers.crossprod(data_, j0, j1, c0, c1);
    } else {
      blk = matrixCorr_detail::symmetric::block_crossprod(data_, j0, j1, c0, c1);
    }
    const double* mu = scale_.mu.memptr();
    const double* inv = scale_.inv_s.memptr();
    const bool on_diagonal = square_ && j0 == k0;
    for (std::size_t c = 0u; c < (k1 - k0); ++c) {
      const std::size_t gk = c0 + c;
      const std::size_t last = on_diagonal ? c + 1u : j1 - j0;
      double* col = blk.colptr(static_cast<arma::uword>(c));
      for (std::size_t r = 0u; r < last; ++r) {
        const std::size_t gj = j0 + r;
        double val = NA_REAL;
        if (scale_.valid[gj] != 0u && scale_.valid[gk] != 0u) {
          const double num = col[r] - n_d_ * mu[gj] * mu[gk];
          val = (square_ && gj == gk) ? 1.0 : clamp_corr_na(num * inv[gj] * inv[gk]);
        }
        col[r] = val;
      }
    }
    return blk;
  }

private:
  const arma::mat input_;
  const arma::mat scaled_;
  const arma::mat& data_;
  const PearsonScaleInfo scale_;
  const double n_d_;
  const bool square_;
  const std::size_t offset_;
};

inline void check_pearson_complete(SEXP X_, const arma::uword p_cols) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");
  const arma::uword n = Rf_nrows(X_);
  const arma::uword p = Rf_ncols(X_);
  if (n < 2) Rcpp::stop("Need >= 2 rows.");
  if (p_cols == 0u ? p < 2 : (p_cols >= p)) Rcpp::stop("Need >= 2 columns.");
}

inline void check_scan_args(const double threshold, const int block_size) {
  if (!(threshold >= 0.0) || !std::isfinite(threshold))
    Rcpp::stop("threshold must be finite and >= 0.");
  if (block_size < 1)
    Rcpp::stop("block_size must be >= 1.");
}

// Complete-data Pearson upper-triplet kernel for thresholded outputs.
// [[Rcpp::export]]
Rcpp::List pearson_threshold_triplets_cpp(SEXP X_,
                                          const double threshold = 0.0,
                                          const bool diag = true,
                                          const int block_size = 256,
                                          const int n_threads = 1,
                                          const int p_cols = 0) {
  const arma::uword cols = static_cast<arma::uword>(std::max(0, p_cols));
  check_pearson_complete(X_, cols);
  check_scan_args(threshold, block_size);
  const PearsonBlocks blocks(X_, cols);
  return matrixCorr_detail::threshold_triplets::as_list(
    matrixCorr_detail::threshold_triplets::collect_triplets(
      blocks.rows(), blocks.cols(), blocks.square(), static_cast<std::size_t>(block_size),
      diag, threshold, n_threads, blocks
    )
  );
}

// Coefficients between the first ncol(X) - p_cols columns of a complete data
// matrix and its last p_cols columns.
// [[Rcpp::export]]
Rcpp::NumericMatrix pearson_cross_matrix_cpp(SEXP X_, const int p_cols, const int block_size = 256,
                                   const int n_threads = 1) {
  if (p_cols < 1) Rcpp::stop("p_cols must be >= 1.");
  check_pearson_complete(X_, static_cast<arma::uword>(p_cols));
  check_scan_args(0.0, block_size);
  const PearsonBlocks blocks(X_, static_cast<arma::uword>(p_cols));
  return matrixCorr_detail::threshold_triplets::dense_from_blocks(
    blocks.rows(), blocks.cols(), false, static_cast<std::size_t>(block_size), n_threads, blocks
  );
}

// Counts of the absolute off diagonal coefficients in the cells
// [edges[c], edges[c + 1]), with the last cell closed. Columns after the first
// ncol(X) - p_cols give the second matrix when p_cols > 0.
// [[Rcpp::export]]
Rcpp::NumericVector pearson_abs_histogram_cpp(SEXP X_,
                                              const Rcpp::NumericVector& edges,
                                              const int p_cols = 0,
                                              const int block_size = 256,
                                              const int n_threads = 1) {
  check_pearson_complete(X_, static_cast<arma::uword>(std::max(0, p_cols)));
  check_scan_args(0.0, block_size);
  const std::vector<double> e(edges.begin(), edges.end());
  if (e.size() < 2u || !std::is_sorted(e.begin(), e.end()))
    Rcpp::stop("edges must be increasing.");
  const PearsonBlocks blocks(X_, static_cast<arma::uword>(std::max(0, p_cols)));
  const std::vector<double> counts = matrixCorr_detail::threshold_triplets::abs_histogram(
    blocks.rows(), blocks.cols(), blocks.square(), static_cast<std::size_t>(block_size), e,
    n_threads, blocks
  );
  return Rcpp::NumericVector(counts.begin(), counts.end());
}

// Pairwise-complete Pearson matrix with optional Fisher-z confidence intervals.
// [[Rcpp::export]]
Rcpp::List pearson_matrix_pairwise_cpp(SEXP X_,
                                       const bool return_ci = false,
                                       const double conf_level = 0.95) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");
  if (return_ci && !(conf_level > 0.0 && conf_level < 1.0))
    Rcpp::stop("conf_level must be in (0,1).");

  const arma::uword n = Rf_nrows(X_);
  const arma::uword p = Rf_ncols(X_);
  if (n < 2 || p < 2) Rcpp::stop("Need >= 2 rows and >= 2 columns.");

  const arma::mat input(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);
  arma::mat X = pearson_rescale(input);
  if (X.is_empty()) X = input;

  std::vector<arma::uvec> finite_idx(p);
  for (arma::uword j = 0; j < p; ++j) {
    finite_idx[j] = arma::find_finite(X.col(j));
  }
  // The running means below lose the digits of a small spread around a large
  // mean. Each column is first shifted by its own finite mean, computed in two
  // passes. The shift leaves every coefficient unchanged and the subtraction is
  // exact for values near the mean.
  for (arma::uword j = 0; j < p; ++j) {
    const arma::uvec& idx = finite_idx[j];
    if (idx.n_elem == 0u) continue;
    double* col = X.colptr(j);
    double centre = 0.0;
    for (const arma::uword i : idx) centre += col[i];
    centre /= static_cast<double>(idx.n_elem);
    double residual = 0.0;
    for (const arma::uword i : idx) residual += col[i] - centre;
    centre += residual / static_cast<double>(idx.n_elem);
    if (!std::isfinite(centre)) continue;
    for (const arma::uword i : idx) col[i] -= centre;
  }

  arma::mat R(p, p, arma::fill::none);
  R.fill(arma::datum::nan);

  arma::Mat<int> n_complete(p, p, arma::fill::zeros);

  arma::mat lwr;
  arma::mat upr;
  if (return_ci) {
    lwr.set_size(p, p);
    upr.set_size(p, p);
    lwr.fill(arma::datum::nan);
    upr.fill(arma::datum::nan);
  }

  double zcrit = NA_REAL;
  if (return_ci) {
    const double upper = 0.5 * (1.0 + conf_level);
    zcrit = upper < 1.0
      ? R::qnorm5(upper, 0.0, 1.0, 1, 0)
      : R::qnorm5(0.5 * (1.0 - conf_level), 0.0, 1.0, 0, 0);
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
    const arma::uword uj = static_cast<arma::uword>(j);
    const arma::uvec& idx_j = finite_idx[uj];
    const arma::uword n_idx_j = idx_j.n_elem;
    const arma::uword* idx_j_ptr = idx_j.memptr();
    const double* colj_ptr = X.colptr(uj);

    for (arma::uword k = uj + 1u; k < p; ++k) {
      const arma::uvec& idx_k = finite_idx[k];
      const arma::uword n_idx_k = idx_k.n_elem;
      const std::size_t possible = std::min(n_idx_j, n_idx_k);
      if (possible < 2u) continue;

      const arma::uword* idx_k_ptr = idx_k.memptr();
      const double* colk_ptr = X.colptr(k);
      arma::uword ia = 0u, ib = 0u;
      int overlap_n = 0;
      double mean_x = 0.0;
      double mean_y = 0.0;
      double sxx = 0.0;
      double syy = 0.0;
      double sxy = 0.0;
      while (ia < n_idx_j && ib < n_idx_k) {
        const arma::uword a = idx_j_ptr[ia];
        const arma::uword b = idx_k_ptr[ib];
        if (a == b) {
          const double x = colj_ptr[a];
          const double y = colk_ptr[b];
          ++overlap_n;
          const double inv_n = 1.0 / static_cast<double>(overlap_n);
          const double dx = x - mean_x;
          const double dy = y - mean_y;
          mean_x += dx * inv_n;
          mean_y += dy * inv_n;
          sxx += dx * (x - mean_x);
          syy += dy * (y - mean_y);
          sxy += dx * (y - mean_y);
          ++ia;
          ++ib;
        } else if (a < b) {
          ++ia;
        } else {
          ++ib;
        }
      }

      n_complete(uj, k) = overlap_n;
      n_complete(k, uj) = overlap_n;
      if (overlap_n < 2) continue;

      double r = arma::datum::nan;
      if (sxx > 0.0 && syy > 0.0) {
        const double product = sxx * syy;
        const double divisor = std::isnormal(product)
          ? std::sqrt(product) : std::sqrt(sxx) * std::sqrt(syy);
        r = clamp_corr_na(sxy / divisor);
      }
      R(uj, k) = r;
      R(k, uj) = r;

      if (return_ci && std::isfinite(r) && overlap_n > 3) {
        const double zr = fisher_z(r);
        const double se = 1.0 / std::sqrt(static_cast<double>(overlap_n) - 3.0);
        lwr(uj, k) = fisher_z_inv(zr - zcrit * se);
        upr(uj, k) = fisher_z_inv(zr + zcrit * se);
        lwr(k, uj) = lwr(uj, k);
        upr(k, uj) = upr(uj, k);
      }
    }
  }

  for (arma::uword j = 0; j < p; ++j) {
    const arma::uvec& idx = finite_idx[j];
    n_complete(j, j) = static_cast<int>(idx.n_elem);

    if (idx.n_elem < 2u) {
      R.row(j).fill(arma::datum::nan);
      R.col(j).fill(arma::datum::nan);
      if (return_ci) {
        lwr.row(j).fill(arma::datum::nan);
        lwr.col(j).fill(arma::datum::nan);
        upr.row(j).fill(arma::datum::nan);
        upr.col(j).fill(arma::datum::nan);
      }
      continue;
    }

    const double* col_ptr = X.colptr(j);
    double sum = 0.0;
    for (arma::uword t = 0; t < idx.n_elem; ++t) {
      sum += col_ptr[idx[t]];
    }
    const double mean = sum / static_cast<double>(idx.n_elem);

    double ss = 0.0;
    for (arma::uword t = 0; t < idx.n_elem; ++t) {
      const double d = col_ptr[idx[t]] - mean;
      ss += d * d;
    }

    if (ss > 0.0) {
      R(j, j) = 1.0;
    } else {
      R.row(j).fill(arma::datum::nan);
      R.col(j).fill(arma::datum::nan);
    }
  }

  Rcpp::List out = Rcpp::List::create(
    Rcpp::_["est"] = R,
    Rcpp::_["n_complete"] = n_complete
  );
  if (return_ci) {
    out["lwr"] = lwr;
    out["upr"] = upr;
    out["conf_level"] = conf_level;
  }
  return out;
}

// Fisher z limits from coefficients and a common sample size, as in
// pearson_matrix_pairwise_cpp. Limits are NaN when r is not finite or n <= 3.
// [[Rcpp::export]]
Rcpp::List pearson_fisher_limits_cpp(Rcpp::NumericVector r, const double n,
                                     const double conf_level) {
  const R_xlen_t m = r.size();
  Rcpp::NumericVector lwr(m, R_NaN), upr(m, R_NaN);
  if (n > 3.0) {
    const double upper = 0.5 * (1.0 + conf_level);
    const double zcrit = upper < 1.0
      ? R::qnorm5(upper, 0.0, 1.0, 1, 0)
      : R::qnorm5(0.5 * (1.0 - conf_level), 0.0, 1.0, 0, 0);
    const double se = 1.0 / std::sqrt(n - 3.0);
    for (R_xlen_t t = 0; t < m; ++t) {
      if (!std::isfinite(r[t])) continue;
      const double zr = fisher_z(r[t]);
      lwr[t] = fisher_z_inv(zr - zcrit * se);
      upr[t] = fisher_z_inv(zr + zcrit * se);
    }
  }
  return Rcpp::List::create(Rcpp::Named("lwr") = lwr, Rcpp::Named("upr") = upr);
}
