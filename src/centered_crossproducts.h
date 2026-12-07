#ifndef MATRIXCORR_CENTERED_CROSSPRODUCTS_H
#define MATRIXCORR_CENTERED_CROSSPRODUCTS_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>

namespace matrixCorr_detail {
namespace centered_crossproducts {

inline bool needs_centering(const double mean, const double variance) {
  // Bound the disparity between the raw and centered second moments.
  // Switch before cancellation approaches the point of rounding to zero.
  return !std::isfinite(variance) ||
    std::abs(mean) > 32.0 * std::sqrt(std::max(variance, 0.0));
}

struct ColumnCenters {
  arma::rowvec origin;
  arma::rowvec mean_offset;
  arma::vec sum_squares;

  ColumnCenters() = default;

  explicit ColumnCenters(const arma::mat& X)
    : origin(X.row(0)), mean_offset(X.n_cols), sum_squares(X.n_cols) {
    for (arma::uword j = 0; j < X.n_cols; ++j) {
      const double* column = X.colptr(j);
      const double anchor = origin[j];
      double sum = 0.0;
      for (arma::uword i = 0; i < X.n_rows; ++i) {
        sum += column[i] - anchor;
      }
      const double offset = sum / static_cast<double>(X.n_rows);
      mean_offset[j] = offset;

      double ss = 0.0;
      for (arma::uword i = 0; i < X.n_rows; ++i) {
        const double deviation = (column[i] - anchor) - offset;
        ss += deviation * deviation;
      }
      sum_squares[j] = ss;
    }
  }

  bool active() const { return !origin.is_empty(); }

  double mean_difference(const arma::uword j, const arma::uword k) const {
    return (origin[j] - origin[k]) + (mean_offset[j] - mean_offset[k]);
  }

  void fill_panel(const arma::mat& X, arma::mat& panel,
                  const arma::uword first_row, const arma::uword rows,
                  const arma::uword first_col) const {
    for (arma::uword j = 0; j < panel.n_cols; ++j) {
      const arma::uword col = first_col + j;
      const double* input = X.colptr(col) + first_row;
      double* output = panel.colptr(j);
      for (arma::uword i = 0; i < rows; ++i) {
        output[i] = (input[i] - origin[col]) - mean_offset[col];
      }
    }
  }

  // Same-column panels only need the upper triangle. The output is created
  // once and accumulated directly so only the centered input is batched.
  arma::mat crossprod(const arma::mat& X,
                      const arma::uword j0, const arma::uword j1,
                      const arma::uword k0, const arma::uword k1) const {
    const bool same_panel = j0 == k0;
    const arma::uword left_cols = j1 - j0;
    const arma::uword right_cols = k1 - k0;
    const arma::uword panel_cols = same_panel ? left_cols : left_cols + right_cols;
    const arma::uword max_elements = 1024u * 1024u;
    const arma::uword batch = std::min(X.n_rows,
      std::max(arma::uword(1), max_elements / panel_cols));

    arma::mat out(left_cols, right_cols, arma::fill::zeros);
    arma::mat left(batch, left_cols, arma::fill::none);
    arma::mat right;
    if (!same_panel) right.set_size(batch, right_cols);

    for (arma::uword row = 0; row < X.n_rows; row += batch) {
      const arma::uword rows = std::min(batch, X.n_rows - row);
      fill_panel(X, left, row, rows, j0);
      if (!same_panel) fill_panel(X, right, row, rows, k0);

#if defined(ARMA_USE_BLAS)
      const arma::blas_int m = static_cast<arma::blas_int>(left_cols);
      const arma::blas_int n = static_cast<arma::blas_int>(right_cols);
      const arma::blas_int k = static_cast<arma::blas_int>(rows);
      const arma::blas_int leading = static_cast<arma::blas_int>(batch);
      const double one = 1.0;
      const char trans = 'T';
      if (same_panel) {
        const char upper = 'U';
        arma::blas::syrk<double>(&upper, &trans, &m, &k,
          &one, left.memptr(), &leading, &one, out.memptr(), &m);
      } else {
        const char no_trans = 'N';
        arma::blas::gemm<double>(&trans, &no_trans, &m, &n, &k,
          &one, left.memptr(), &leading, right.memptr(), &leading,
          &one, out.memptr(), &m);
      }
#else
      if (same_panel) {
        out += left.head_rows(rows).t() * left.head_rows(rows);
      } else {
        out += left.head_rows(rows).t() * right.head_rows(rows);
      }
#endif
    }

    return out;
  }
};

} // namespace centered_crossproducts
} // namespace matrixCorr_detail

#endif // MATRIXCORR_CENTERED_CROSSPRODUCTS_H
