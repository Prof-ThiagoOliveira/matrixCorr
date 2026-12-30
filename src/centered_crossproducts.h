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

// Largest absolute value among the finite entries, or zero without any. Four
// running maxima skip NaN and end at the same value as one would.
inline double largest_finite_magnitude(const double* x, const arma::uword n) {
  double m[4] = {0.0, 0.0, 0.0, 0.0};
  arma::uword k = 0;
  for (; k + 4u <= n; k += 4u) {
    m[0] = std::max(m[0], std::abs(x[k]));
    m[1] = std::max(m[1], std::abs(x[k + 1u]));
    m[2] = std::max(m[2], std::abs(x[k + 2u]));
    m[3] = std::max(m[3], std::abs(x[k + 3u]));
  }
  for (; k < n; ++k) m[0] = std::max(m[0], std::abs(x[k]));
  double largest = std::max(std::max(m[0], m[1]), std::max(m[2], m[3]));
  if (std::isfinite(largest)) return largest;
  largest = 0.0;
  for (k = 0; k < n; ++k) {
    if (std::isfinite(x[k])) largest = std::max(largest, std::abs(x[k]));
  }
  return largest;
}

// Sums over the rows of columns first, ..., first + 3 of X, where `term(x, t)`
// gives the t-th column's term. A running sum waits for the previous addition,
// so four of them side by side take about as long as one. Each sum keeps its
// own order, so the results are those of four separate loops.
template <class Term>
inline void sum_four_columns(const arma::mat& X, const arma::uword first,
                             const Term& term, double* out) {
  const double* c0 = X.colptr(first);
  const double* c1 = X.colptr(first + 1u);
  const double* c2 = X.colptr(first + 2u);
  const double* c3 = X.colptr(first + 3u);
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  for (arma::uword i = 0; i < X.n_rows; ++i) {
    s0 += term(c0[i], 0);
    s1 += term(c1[i], 1);
    s2 += term(c2[i], 2);
    s3 += term(c3[i], 3);
  }
  out[0] = s0;
  out[1] = s1;
  out[2] = s2;
  out[3] = s3;
}

struct ColumnCenters {
  arma::rowvec origin;
  arma::rowvec mean_offset;
  arma::vec sum_squares;

  ColumnCenters() = default;

  explicit ColumnCenters(const arma::mat& X)
    : origin(X.row(0)), mean_offset(X.n_cols), sum_squares(X.n_cols) {
    arma::uword j = 0;
    const double rows = static_cast<double>(X.n_rows);
    for (; j + 4u <= X.n_cols; j += 4u) {
      const double a[4] = {origin[j], origin[j + 1u], origin[j + 2u], origin[j + 3u]};
      double m[4];
      sum_four_columns(X, j, [a](const double x, const int t) { return x - a[t]; }, m);
      for (int t = 0; t < 4; ++t) mean_offset[j + t] = m[t] = m[t] / rows;
      sum_four_columns(X, j, [a, m](const double x, const int t) {
        const double deviation = (x - a[t]) - m[t];
        return deviation * deviation;
      }, sum_squares.memptr() + j);
    }
    for (; j < X.n_cols; ++j) {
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
      const double anchor = origin[col], offset = mean_offset[col];
#ifdef _OPENMP
#pragma omp simd
#endif
      for (arma::uword i = 0; i < rows; ++i) output[i] = (input[i] - anchor) - offset;
    }
  }

  arma::mat crossprod(const arma::mat& X,
                      const arma::uword j0, const arma::uword j1,
                      const arma::uword k0, const arma::uword k1) const {
    arma::mat out(j1 - j0, k1 - k0, arma::fill::zeros);
    add_crossprod(X, j0, j1, k0, k1, out);
    return out;
  }

  // Same-column panels only need the upper triangle. The output is
  // accumulated directly so only the centered input is batched.
  void add_crossprod(const arma::mat& X,
                     const arma::uword j0, const arma::uword j1,
                     const arma::uword k0, const arma::uword k1,
                     arma::mat& out) const {
    const bool same_panel = j0 == k0;
    const arma::uword left_cols = j1 - j0;
    const arma::uword right_cols = k1 - k0;
    const arma::uword panel_cols = same_panel ? left_cols : left_cols + right_cols;
    const arma::uword max_elements = 1024u * 1024u;
    const arma::uword batch = std::min(X.n_rows,
      std::max(arma::uword(1), max_elements / panel_cols));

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
  }
};

} // namespace centered_crossproducts
} // namespace matrixCorr_detail

#endif // MATRIXCORR_CENTERED_CROSSPRODUCTS_H
