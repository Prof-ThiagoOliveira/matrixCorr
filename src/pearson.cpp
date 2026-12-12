// Thiago de Paula Oliveira
// pearson.cpp -- upper-triangular Pearson kernel with a single mirror pass
#include <RcppArmadillo.h>
#include <limits>
#include <cmath>
#include <vector>
#include "centered_crossproducts.h"
#include "correlation_math.h"
#include "threshold_triplets.h"
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using matrixCorr::correlation_math::clamp_corr_na;
using matrixCorr::correlation_math::fisher_z;
using matrixCorr::correlation_math::fisher_z_inv;

using matrixCorr_detail::centered_crossproducts::ColumnCenters;
using matrixCorr_detail::centered_crossproducts::needs_centering;

// Rescale only columns whose magnitudes threaten the cross-products.
inline arma::mat pearson_rescale(const arma::mat& input) {
  arma::mat scaled;
  for (arma::uword j = 0; j < input.n_cols; ++j) {
    double largest = 0.0;
    const double* col = input.colptr(j);
    for (arma::uword i = 0; i < input.n_rows; ++i) {
      if (std::isfinite(col[i])) largest = std::max(largest, std::abs(col[i]));
    }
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

  int center = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:center)
#endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
    const arma::uword uj = static_cast<arma::uword>(j);
    const double* xj = X.colptr(uj);

    double sum = 0.0;
    double sumsq = 0.0;
    for (arma::uword i = 0; i < n; ++i) {
      const double v = xj[i];
      sum += v;
      sumsq += v * v;
    }

    const double mu = sum / n_d;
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
arma::mat pearson_matrix_cpp(SEXP X_) {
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

  arma::mat R;

  if (scale.centers.active()) {
    R = scale.centers.crossprod(X, 0, p, 0, p);
  } else {
#if defined(ARMA_USE_BLAS)
    R.zeros(p, p);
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
    R(uj, i) = val;
  }

  R(uj, uj) = valid_j ? 1.0 : NA_REAL;
}

return R;
}

// Complete-data Pearson upper-triplet kernel for thresholded outputs.
// [[Rcpp::export]]
Rcpp::List pearson_threshold_triplets_cpp(SEXP X_,
                                          const double threshold = 0.0,
                                          const bool diag = true,
                                          const int block_size = 256) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");
  if (!(threshold >= 0.0) || !std::isfinite(threshold))
    Rcpp::stop("threshold must be finite and >= 0.");
  if (block_size < 1)
    Rcpp::stop("block_size must be >= 1.");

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

  const std::size_t pz = static_cast<std::size_t>(p);
  const auto trip = matrixCorr_detail::threshold_triplets::collect_upper_triplets(
    pz,
    static_cast<std::size_t>(block_size),
    diag,
    threshold,
    [&](std::size_t j0, std::size_t j1, std::size_t k0, std::size_t k1) -> arma::mat {
      arma::mat blk;
      if (scale.centers.active()) {
        blk = scale.centers.crossprod(X, j0, j1, k0, k1);
      } else {
        blk = X.cols(j0, j1 - 1u).t() * X.cols(k0, k1 - 1u);
      }

      for (std::size_t r = 0u; r < (j1 - j0); ++r) {
        const std::size_t gj = j0 + r;
        double val = NA_REAL;
        if (valid[gj] != 0u) {
          const double mu_j = mu_ptr[gj];
          const double inv_j = inv_ptr[gj];
          const std::size_t first = j0 == k0 ? r : 0u;
          for (std::size_t c = first; c < (k1 - k0); ++c) {
            const std::size_t gk = k0 + c;
            val = NA_REAL;
            if (valid[gk] != 0u) {
              const double num = blk(r, c) - n_d * mu_j * mu_ptr[gk];
              val = gj == gk ? 1.0 : clamp_corr_na(num * inv_j * inv_ptr[gk]);
            }
            blk(static_cast<arma::uword>(r), static_cast<arma::uword>(c)) = val;
          }
        } else {
          blk.row(static_cast<arma::uword>(r)).fill(NA_REAL);
        }
      }

      return blk;
    }
  );

  return matrixCorr_detail::threshold_triplets::as_list(trip);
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
  const arma::mat scaled = pearson_rescale(input);
  const arma::mat& X = scaled.is_empty() ? input : scaled;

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

  std::vector<arma::uvec> finite_idx(p);
  for (arma::uword j = 0; j < p; ++j) {
    finite_idx[j] = arma::find_finite(X.col(j));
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
