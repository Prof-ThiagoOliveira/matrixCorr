#ifndef MATRIXCORR_SYMMETRIC_CROSSPROD_H
#define MATRIXCORR_SYMMETRIC_CROSSPROD_H

#include <RcppArmadillo.h>
#include <algorithm>
#include "matrixCorr_omp.h"

namespace matrixCorr_detail {
namespace symmetric {

// Copies the upper triangle of a p x p matrix into its lower triangle. Small
// tiles keep the reads and the writes in cache, which a loop over whole columns
// does not do once p exceeds a few hundred. Each tile writes its own entries.
inline void mirror_upper(double* a, const arma::uword p) {
  const arma::uword tile = 32u;
  const arma::sword tiles = static_cast<arma::sword>((p + tile - 1u) / tile);
#ifdef _OPENMP
  const bool use_omp = p >= 256u && omp_get_max_threads() > 1;
#pragma omp parallel for schedule(dynamic) if (use_omp)
#endif
  for (arma::sword t = 0; t < tiles; ++t) {
    const arma::uword j0 = static_cast<arma::uword>(t) * tile;
    const arma::uword j1 = std::min(p, j0 + tile);
    for (arma::uword i0 = 0; i0 <= j0; i0 += tile) {
      for (arma::uword j = j0; j < j1; ++j) {
        const arma::uword i1 = std::min(j, i0 + tile);
        for (arma::uword i = i0; i < i1; ++i) a[j + i * p] = a[i + j * p];
      }
    }
  }
}

// Writes the upper triangle of X'X into the zeroed p x p array `out`. The tiny
// cases go through Armadillo, which has its own loops for them.
inline void crossprod_upper(const arma::mat& X, double* out) {
  const arma::uword p = X.n_cols;
#if defined(ARMA_USE_BLAS)
  if (X.n_elem > 48u && !X.is_vec()) {
    const arma::blas_int N = static_cast<arma::blas_int>(p);
    const arma::blas_int K = static_cast<arma::blas_int>(X.n_rows);
    const double one = 1.0, zero = 0.0;
    const char uplo = 'U', trans = 'T';
    arma::blas::syrk<double>(&uplo, &trans, &N, &K, &one, X.memptr(), &K, &zero, out, &N);
    return;
  }
#endif
  const arma::mat XtX = X.t() * X;
  std::copy(XtX.begin(), XtX.end(), out);
}

// Cross-products of columns [j0, j1) with columns [k0, k1) of X. A block on the
// diagonal is symmetric, so only its upper triangle is computed, at half the
// cost of the full product; the rest of that block stays zero.
inline arma::mat block_crossprod(const arma::mat& X, const std::size_t j0, const std::size_t j1,
                                 const std::size_t k0, const std::size_t k1) {
#if defined(ARMA_USE_BLAS)
  if (j0 == k0 && j1 == k1) {
    arma::mat out(j1 - j0, j1 - j0, arma::fill::zeros);
    const arma::blas_int N = static_cast<arma::blas_int>(j1 - j0);
    const arma::blas_int K = static_cast<arma::blas_int>(X.n_rows);
    const double one = 1.0, zero = 0.0;
    const char uplo = 'U', trans = 'T';
    arma::blas::syrk<double>(&uplo, &trans, &N, &K, &one, X.colptr(j0), &K, &zero,
                             out.memptr(), &N);
    return out;
  }
#endif
  return X.cols(j0, j1 - 1u).t() * X.cols(k0, k1 - 1u);
}

} // namespace symmetric
} // namespace matrixCorr_detail

#endif // MATRIXCORR_SYMMETRIC_CROSSPROD_H
