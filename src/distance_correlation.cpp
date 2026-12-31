// Thiago de Paula Oliveira

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <random>
#include <cstdint>
#include <limits>
#include "matrixCorr_omp.h"
#include "order_select.h"

// All four moments use the same prefix. Store them together so each
// observation needs just one query and one update of the Fenwick tree.
struct DistanceMoments {
  double count, y, x, xy;
  void add(const DistanceMoments& v) {
    count += v.count;
    y += v.y;
    x += v.x;
    xy += v.xy;
  }
};

inline double dot_ptr(const double* a, const double* b, const int n) {
  double out = 0.0;
  for (int i = 0; i < n; ++i) out += a[i] * b[i];
  return out;
}

// The U-centred distances of a column are all zero, and so is its distance
// variance, exactly when every value except the smallest and the largest is the
// same. Rounding would leave a small positive number instead.
inline bool zero_u_variance(const double* x, const int n) {
  int lowest = 0, highest = 0;
  for (int i = 1; i < n; ++i) {
    if (x[i] < x[lowest]) lowest = i;
    if (x[i] >= x[highest]) highest = i;
  }
  int first = 0;
  while (first < n && (first == lowest || first == highest)) ++first;
  for (int i = first + 1; i < n; ++i) {
    if (i != lowest && i != highest && x[i] != x[first]) return false;
  }
  return true;
}

inline double bcdcor_ratio(const double xy, const double x2, const double y2) {
  if (!std::isfinite(x2) || !std::isfinite(y2) || x2 <= 0.0 || y2 <= 0.0) {
    return NA_REAL;
  }
  const double denom = (std::sqrt(x2) * std::sqrt(y2));
  const double dcor = xy / denom;
  if (!std::isfinite(dcor)) return NA_REAL;
  return dcor;
}

inline double conventional_dcor_r2_ratio(
  const double xy,
  const double x2,
  const double y2
) {
  if (!std::isfinite(x2) || !std::isfinite(y2) || x2 <= 0.0 || y2 <= 0.0) {
    return NA_REAL;
  }
  double r2 = xy / (std::sqrt(x2) * std::sqrt(y2));
  if (!std::isfinite(r2)) return NA_REAL;

  const double tol = 64.0 * std::numeric_limits<double>::epsilon();
  if (r2 < 0.0 && r2 > -tol) r2 = 0.0;
  if (r2 > 1.0 && r2 < 1.0 + tol) r2 = 1.0;
  if (r2 < 0.0) return NA_REAL;
  return r2;
}

inline double clip_dcor_estimate(const double dcor) {
  if (!std::isfinite(dcor)) return NA_REAL;
  if (dcor < 0.0) return 0.0;
  if (dcor > 1.0) return 1.0;
  return dcor;
}

inline double u_centered_cov_stat(
  const double pair_sum,
  const double row_dot,
  const double total_x,
  const double total_y,
  const int n
) {
  const double dn = static_cast<double>(n);
  const double term1 = pair_sum / (dn * static_cast<double>(n - 3));
  const double term2 = 2.0 * row_dot / (dn * static_cast<double>(n - 2) * static_cast<double>(n - 3));
  const double term3 = (total_x * total_y) /
    (dn * static_cast<double>(n - 1) * static_cast<double>(n - 2) * static_cast<double>(n - 3));
  return term1 - term2 + term3;
}

inline double v_centered_cov_stat(
  const double pair_sum,
  const double row_dot,
  const double total_x,
  const double total_y,
  const int n
) {
  const double dn = static_cast<double>(n);
  return pair_sum / (dn * dn) -
    2.0 * row_dot / (dn * dn * dn) +
    (total_x * total_y) / (dn * dn * dn * dn);
}

inline double finalize_dcor(const double xy, const double x2, const double y2) {
  return clip_dcor_estimate(bcdcor_ratio(xy, x2, y2));
}

inline void dcor_t_test_from_signed(
  const double bc_dcor,
  const int n,
  double& tstat,
  double& df,
  double& p_value
) {
  const double dn = static_cast<double>(n);
  const double M = dn * static_cast<double>(n - 3) / 2.0;
  df = M - 1.0;
  if (!std::isfinite(bc_dcor)) {
    tstat = NA_REAL;
    p_value = NA_REAL;
    return;
  }

  const double bc_clamped = std::max(-1.0, std::min(1.0, bc_dcor));
  const double denom_sq = 1.0 - bc_clamped * bc_clamped;
  if (denom_sq <= 0.0) {
    tstat = (bc_clamped >= 0.0) ? R_PosInf : R_NegInf;
    p_value = (bc_clamped >= 0.0) ? 0.0 : 1.0;
    return;
  }

  tstat = std::sqrt(M - 1.0) * bc_clamped / std::sqrt(denom_sq);
  if (!std::isfinite(tstat)) {
    p_value = NA_REAL;
    return;
  }
  // The caller evaluates the R distribution tail after the parallel loop.
}

inline void compute_row_sums_and_total_quadratic_ptr(
  const double* x,
  const int n,
  double* row_sums,
  double& total_sum
) {
  std::fill(row_sums, row_sums + n, 0.0);
  total_sum = 0.0;

  for (int i = 0; i < n; ++i) {
    const double xi = x[i];
    for (int j = i + 1; j < n; ++j) {
      const double dx = std::abs(xi - x[j]);
      row_sums[i] += dx;
      row_sums[j] += dx;
      total_sum += 2.0 * dx;
    }
  }
}

// Cache the permutation, not a second sorted copy of each column.
// Above 64 MiB of permutations use the per-thread scratch space instead.
class DistanceOrders {
  int n;
  std::vector<int> indices;
public:
  DistanceOrders(int rows, int cols) : n(rows) {
    const auto size = static_cast<std::size_t>(rows) * cols;
    if (size <= (64u << 20) / sizeof(int)) indices.resize(size);
  }
  int* column(int j) {
    return indices.empty() ? nullptr : indices.data() + static_cast<std::size_t>(j) * n;
  }
};

inline const int* distance_order(const double* x, int n, int* order = nullptr) {
  MC_THREAD_BUFFER(std::vector<int>, scratch);
  if (!order) {
    scratch.resize(n);
    order = scratch.data();
  }
  std::iota(order, order + n, 0);
  std::sort(order, order + n, [x](int a, int b) { return x[a] < x[b]; });
  return order;
}

// In sorted order r_i = sum_j |x_i - x_j| and S = sum_i r_i.
inline void compute_row_sums_and_total_fast_ptr(
  const double* x,
  const int n,
  double* row_sums,
  double& total_sum,
  int* cache = nullptr
) {
  const int* order = distance_order(x, n, cache);
  double grand = 0.0;
  for (int i = 0; i < n; ++i) grand += x[i];

  double prefix = 0.0;
  total_sum = 0.0;
  for (int pos = 0; pos < n; ++pos) {
    const int idx = order[static_cast<std::size_t>(pos)];
    const double xi = x[idx];
    const double ri =
      (2.0 * static_cast<double>(pos) - static_cast<double>(n)) * xi +
      grand - 2.0 * prefix;
    row_sums[idx] = ri;
    total_sum += ri;
    prefix += xi;
  }
}

// Fast O(n log n) evaluation of:
// sum_{i != j} |x_i - x_j| |y_i - y_j|
// using x-order traversal and Fenwick trees over y-ranks.
inline int compute_rank_y_ptr(const double* y,
                              const int n,
                              const int* y_order,
                              std::vector<int>& rank_y) {
  if (!y_order) y_order = distance_order(y, n);
  rank_y.resize(n);
  int m = 0;
  bool first = true;
  double last = 0.0;
  for (int pos = 0; pos < n; ++pos) {
    const int idx = y_order[static_cast<std::size_t>(pos)];
    const double yi = y[idx];
    if (first || yi != last) {
      ++m;
      last = yi;
      first = false;
    }
    rank_y[static_cast<std::size_t>(idx)] = m;
  }
  return m;
}

inline double sum_cross_abs_prod_ranked_ptr(const double* x,
                                            const double* y,
                                            const int n,
                                            const int* rank_y,
                                            const int m,
                                            const int* order = nullptr) {
  if (n < 2) return 0.0;
  // Equal x values contribute zero, regardless of their order within a tie.
  if (!order) order = distance_order(x, n);
  MC_THREAD_BUFFER(std::vector<DistanceMoments>, tree);
  tree.assign(static_cast<std::size_t>(m) + 1, DistanceMoments{});

  double total_count = 0.0;
  double total_y = 0.0;
  double total_x = 0.0;
  double total_xy = 0.0;
  double out = 0.0;

  for (int t = 0; t < n; ++t) {
    const int idx = order[static_cast<std::size_t>(t)];
    const int r = rank_y[static_cast<std::size_t>(idx)];
    const double xi = x[idx];
    const double yi = y[idx];

    DistanceMoments prefix{};
    for (unsigned k = r; k; k &= k - 1) prefix.add(tree[k]);
    const double count_le = prefix.count;
    const double sum_y_le = prefix.y;
    const double sum_x_le = prefix.x;
    const double sum_xy_le = prefix.xy;
    const double count_gt = total_count - count_le;
    const double sum_y_gt = total_y - sum_y_le;
    const double sum_x_gt = total_x - sum_x_le;
    const double sum_xy_gt = total_xy - sum_xy_le;

    const double a_j =
      yi * count_le - sum_y_le + sum_y_gt - yi * count_gt;
    const double b_j =
      yi * (sum_x_le - sum_x_gt) + (sum_xy_gt - sum_xy_le);

    out += xi * a_j - b_j;

    const DistanceMoments point{1.0, yi, xi, xi * yi};
    for (unsigned k = r; k < tree.size(); k += k & -k) tree[k].add(point);
    total_count += 1.0;
    total_y += yi;
    total_x += xi;
    total_xy += xi * yi;
  }

  return 2.0 * out;
}

// For a single pair, retain the two permutations until the ranks and
// cross-product are computed. This also covers pairwise deletion.
inline double distance_pair_sums(const double* x, const double* y, int n,
                                 double* rx, double* ry, double& sx, double& sy) {
  MC_THREAD_BUFFER(std::vector<int>, x_order);
  MC_THREAD_BUFFER(std::vector<int>, y_order);
  MC_THREAD_BUFFER(std::vector<int>, rank_y);
  x_order.resize(n);
  y_order.resize(n);
  compute_row_sums_and_total_fast_ptr(x, n, rx, sx, x_order.data());
  compute_row_sums_and_total_fast_ptr(y, n, ry, sy, y_order.data());
  const int m = compute_rank_y_ptr(y, n, y_order.data(), rank_y);
  return sum_cross_abs_prod_ranked_ptr(x, y, n, rank_y.data(), m, x_order.data());
}

inline double conventional_dcor_from_stats(
  const double Sxy_pair,
  const double Sxx_pair,
  const double Syy_pair,
  const double row_dot_xy,
  const double row_dot_xx,
  const double row_dot_yy,
  const double Sx,
  const double Sy,
  const int n,
  const bool squared
) {
  const double XY = v_centered_cov_stat(Sxy_pair, row_dot_xy, Sx, Sy, n);
  const double X2 = v_centered_cov_stat(Sxx_pair, row_dot_xx, Sx, Sx, n);
  const double Y2 = v_centered_cov_stat(Syy_pair, row_dot_yy, Sy, Sy, n);
  const double r2 = conventional_dcor_r2_ratio(XY, X2, Y2);
  if (squared || !std::isfinite(r2)) return r2;
  return std::sqrt(r2);
}

inline double conventional_dcor_ptr(
  const double* x,
  const double* y,
  const int n,
  const bool squared
) {
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for distance correlation");

  MC_THREAD_BUFFER(std::vector<double>, Rx_buf);
  MC_THREAD_BUFFER(std::vector<double>, Ry_buf);
  Rx_buf.assign(static_cast<std::size_t>(n), 0.0);
  Ry_buf.assign(static_cast<std::size_t>(n), 0.0);

  double Sx = 0.0;
  double Sy = 0.0;
  const double Sxy_pair = distance_pair_sums(x, y, n, Rx_buf.data(), Ry_buf.data(), Sx, Sy);

  double sum_x = 0.0, sum_x2 = 0.0;
  double sum_y = 0.0, sum_y2 = 0.0;
  for (int i = 0; i < n; ++i) {
    const double xi = x[i];
    const double yi = y[i];
    sum_x += xi;
    sum_x2 += xi * xi;
    sum_y += yi;
    sum_y2 += yi * yi;
  }

  const double Sxx_pair =
    2.0 * (static_cast<double>(n) * sum_x2 - sum_x * sum_x);
  const double Syy_pair =
    2.0 * (static_cast<double>(n) * sum_y2 - sum_y * sum_y);

  return conventional_dcor_from_stats(
    Sxy_pair,
    Sxx_pair,
    Syy_pair,
    dot_ptr(Rx_buf.data(), Ry_buf.data(), n),
    dot_ptr(Rx_buf.data(), Rx_buf.data(), n),
    dot_ptr(Ry_buf.data(), Ry_buf.data(), n),
    Sx,
    Sy,
    n,
    squared
  );
}

inline int collect_complete_pair_ptr(
  const double* x,
  const double* y,
  const int n,
  std::vector<double>& xi,
  std::vector<double>& yi
) {
  xi.clear();
  yi.clear();
  xi.reserve(static_cast<std::size_t>(n));
  yi.reserve(static_cast<std::size_t>(n));
  for (int r = 0; r < n; ++r) {
    const double a = x[r];
    const double b = y[r];
    if (std::isfinite(a) && std::isfinite(b)) {
      xi.push_back(a);
      yi.push_back(b);
    }
  }
  return static_cast<int>(xi.size());
}

// Conventional V-statistic distance correlation.
// Centre validated complete columns without allocating R subsets. As in
// mean.default, correct the first mean by the mean residual. Rescale only
// at extreme magnitudes to keep the distance products in range.
// [[Rcpp::export]]
Rcpp::NumericMatrix dcor_centre_cpp(const Rcpp::NumericMatrix& x) {
  const int n = x.nrow();
  Rcpp::NumericMatrix result(Rcpp::no_init(n, x.ncol()));
  for (int j = 0; j < x.ncol(); ++j) {
    const double* src = x.begin() + static_cast<std::size_t>(j) * n;
    double* dst = result.begin() + static_cast<std::size_t>(j) * n;
    double magnitude = 0.0;
    for (int k = 0; k < n; ++k) magnitude = std::max(magnitude, std::abs(src[k]));
    if (magnitude > 0 && (magnitude < 1e-140 || magnitude > 1e140)) {
      for (int k = 0; k < n; ++k) dst[k] = src[k] / magnitude;
      src = dst;
    }
    long double sum = 0;
    for (int k = 0; k < n; ++k) sum += src[k];
    const long double mean = sum / n;
    long double correction = 0;
    for (int k = 0; k < n; ++k) correction += src[k] - mean;
    const double centre = static_cast<double>(mean + correction / n);
    for (int k = 0; k < n; ++k) dst[k] = src[k] - centre;
  }
  return result;
}

// [[Rcpp::export]]
double dcor_pair_cpp(const arma::vec& x, const arma::vec& y, const bool squared = false) {
  const int n = static_cast<int>(x.n_elem);
  return conventional_dcor_ptr(x.memptr(), y.memptr(), n, squared);
}

// Full matrix of conventional V-statistic distance correlations.
// [[Rcpp::export]]
arma::mat dcor_matrix_cpp(const arma::mat& X, const bool squared = false) {
  const int n = static_cast<int>(X.n_rows);
  const int p = static_cast<int>(X.n_cols);
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for distance correlation");
  arma::mat R(p, p, arma::fill::eye);

  if (static_cast<double>(n) * static_cast<double>(p) > 5e7) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < p; ++j) {
      for (int i = 0; i < j; ++i) {
        const double d = conventional_dcor_ptr(X.colptr(i), X.colptr(j), n, squared);
        R(i, j) = d;
        R(j, i) = d;
      }
    }
    return R;
  }

  DistanceOrders orders(n, p);
  arma::mat row_sums(n, p, arma::fill::none);
  arma::vec totals(p, arma::fill::zeros);
  arma::vec self_vvar(p, arma::fill::zeros);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 0; j < p; ++j) {
    const double* xj = X.colptr(j);
    double* rj = row_sums.colptr(j);
    double Sj = 0.0;
    compute_row_sums_and_total_fast_ptr(xj, n, rj, Sj, orders.column(j));
    totals[j] = Sj;

    double sum_x = 0.0;
    double sum_x2 = 0.0;
    for (int k = 0; k < n; ++k) {
      const double v = xj[k];
      sum_x += v;
      sum_x2 += v * v;
    }
    const double Sxx_pair =
      2.0 * (static_cast<double>(n) * sum_x2 - sum_x * sum_x);
    self_vvar[j] = v_centered_cov_stat(
      Sxx_pair,
      dot_ptr(rj, rj, n),
      Sj,
      Sj,
      n
    );
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 1; j < p; ++j) {
    const double* xj = X.colptr(j);
    const double* rj = row_sums.colptr(j);
    const double Sj = totals[j];
    const double Y2 = self_vvar[j];

    MC_THREAD_BUFFER(std::vector<int>, rank_y);
    const int m = compute_rank_y_ptr(xj, n, orders.column(j), rank_y);

    for (int i = 0; i < j; ++i) {
      const double* xi = X.colptr(i);
      const double* ri = row_sums.colptr(i);
      const double X2 = self_vvar[i];
      double d = NA_REAL;
      if (std::isfinite(X2) && X2 > 0.0 && std::isfinite(Y2) && Y2 > 0.0) {
        const double Sxy_pair = sum_cross_abs_prod_ranked_ptr(
          xi, xj, n, rank_y.data(), m, orders.column(i)
        );
        const double XY = v_centered_cov_stat(
          Sxy_pair,
          dot_ptr(ri, rj, n),
          totals[i],
          Sj,
          n
        );
        const double r2 = conventional_dcor_r2_ratio(XY, X2, Y2);
        d = (squared || !std::isfinite(r2)) ? r2 : std::sqrt(r2);
        if (!std::isfinite(d)) d = conventional_dcor_ptr(xi, xj, n, squared);
      }
      R(i, j) = d;
      R(j, i) = d;
    }
  }

  return R;
}

// Pairwise-complete conventional V-statistic distance correlations.
// [[Rcpp::export]]
Rcpp::List dcor_matrix_pairwise_cpp(const arma::mat& X, const bool squared = false) {
  const int n = static_cast<int>(X.n_rows);
  const int p = static_cast<int>(X.n_cols);
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for distance correlation");

  arma::mat est(p, p, arma::fill::eye);
  arma::mat n_complete(p, p, arma::fill::zeros);

  for (int j = 0; j < p; ++j) {
    int n_j = 0;
    const double* xj = X.colptr(j);
    for (int r = 0; r < n; ++r) {
      if (std::isfinite(xj[r])) ++n_j;
    }
    n_complete(j, j) = static_cast<double>(n_j);
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 1; j < p; ++j) {
    std::vector<double> xi;
    std::vector<double> xjv;
    for (int i = 0; i < j; ++i) {
      const int nij = collect_complete_pair_ptr(
        X.colptr(i), X.colptr(j), n, xi, xjv
      );
      double d = NA_REAL;
      if (nij >= 4) d = conventional_dcor_ptr(xi.data(), xjv.data(), nij, squared);
      est(i, j) = d;
      est(j, i) = d;
      n_complete(i, j) = static_cast<double>(nij);
      n_complete(j, i) = static_cast<double>(nij);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("est") = est,
    Rcpp::Named("n_complete") = n_complete
  );
}

inline double bcdcor_from_precomputed_quadratic_ptr(
  const double* x,
  const double* y,
  const double* row_sums_x,
  const double* row_sums_y,
  const double total_sum_x,
  const double total_sum_y,
  const int n
) {
  const double inv_nm2 = 1.0 / static_cast<double>(n - 2);
  const double add_x = total_sum_x / (static_cast<double>(n - 1) * (n - 2));
  const double add_y = total_sum_y / (static_cast<double>(n - 1) * (n - 2));

  double XY = 0.0;
  double X2 = 0.0;
  double Y2 = 0.0;

  for (int i = 0; i < n; ++i) {
    const double rxi = row_sums_x[i];
    const double ryi = row_sums_y[i];
    const double xi = x[i];
    const double yi = y[i];
    for (int j = i + 1; j < n; ++j) {
      const double dx = std::abs(xi - x[j]);
      const double dy = std::abs(yi - y[j]);
      const double ax = dx - (rxi + row_sums_x[j]) * inv_nm2 + add_x;
      const double ay = dy - (ryi + row_sums_y[j]) * inv_nm2 + add_y;
      XY += ax * ay;
      X2 += ax * ax;
      Y2 += ay * ay;
    }
  }

  const double scale = 2.0 / (static_cast<double>(n) * static_cast<double>(n - 3));
  XY *= scale;
  X2 *= scale;
  Y2 *= scale;
  return bcdcor_ratio(XY, X2, Y2);
}

inline double bcdcor_signed_from_precomputed_quadratic_ptr(
  const double* x,
  const double* y,
  const double* row_sums_x,
  const double* row_sums_y,
  const double total_sum_x,
  const double total_sum_y,
  const int n
) {
  const double inv_nm2 = 1.0 / static_cast<double>(n - 2);
  const double add_x = total_sum_x / (static_cast<double>(n - 1) * (n - 2));
  const double add_y = total_sum_y / (static_cast<double>(n - 1) * (n - 2));

  double XY = 0.0;
  double X2 = 0.0;
  double Y2 = 0.0;

  for (int i = 0; i < n; ++i) {
    const double rxi = row_sums_x[i];
    const double ryi = row_sums_y[i];
    const double xi = x[i];
    const double yi = y[i];
    for (int j = i + 1; j < n; ++j) {
      const double dx = std::abs(xi - x[j]);
      const double dy = std::abs(yi - y[j]);
      const double ax = dx - (rxi + row_sums_x[j]) * inv_nm2 + add_x;
      const double ay = dy - (ryi + row_sums_y[j]) * inv_nm2 + add_y;
      XY += ax * ay;
      X2 += ax * ax;
      Y2 += ay * ay;
    }
  }

  const double scale = 2.0 / (static_cast<double>(n) * static_cast<double>(n - 3));
  XY *= scale;
  X2 *= scale;
  Y2 *= scale;
  return bcdcor_ratio(XY, X2, Y2);
}

inline double bcdcor_quadratic_ptr(const double* x, const double* y, const int n) {
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for bias-corrected dCor");
  MC_THREAD_BUFFER(std::vector<double>, Rx_buf);
  MC_THREAD_BUFFER(std::vector<double>, Ry_buf);
  Rx_buf.assign(static_cast<std::size_t>(n), 0.0);
  Ry_buf.assign(static_cast<std::size_t>(n), 0.0);
  double Sx = 0.0;
  double Sy = 0.0;
  compute_row_sums_and_total_quadratic_ptr(x, n, Rx_buf.data(), Sx);
  compute_row_sums_and_total_quadratic_ptr(y, n, Ry_buf.data(), Sy);
  return bcdcor_from_precomputed_quadratic_ptr(
    x, y, Rx_buf.data(), Ry_buf.data(), Sx, Sy, n
  );
}

inline double bcdcor_quadratic_signed_ptr(const double* x, const double* y, const int n) {
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for bias-corrected dCor");
  MC_THREAD_BUFFER(std::vector<double>, Rx_buf);
  MC_THREAD_BUFFER(std::vector<double>, Ry_buf);
  Rx_buf.assign(static_cast<std::size_t>(n), 0.0);
  Ry_buf.assign(static_cast<std::size_t>(n), 0.0);
  double Sx = 0.0;
  double Sy = 0.0;
  compute_row_sums_and_total_quadratic_ptr(x, n, Rx_buf.data(), Sx);
  compute_row_sums_and_total_quadratic_ptr(y, n, Ry_buf.data(), Sy);
  return bcdcor_signed_from_precomputed_quadratic_ptr(
    x, y, Rx_buf.data(), Ry_buf.data(), Sx, Sy, n
  );
}

// Fast per-pair path:
// - O(n log n) cross-distance term via Fenwick trees
// - exact U-statistic normalization for bias-corrected squared dCor
inline double bcdcor_fast_ptr(const double* x, const double* y, const int n) {
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for bias-corrected dCor");

  MC_THREAD_BUFFER(std::vector<double>, Rx_buf);
  MC_THREAD_BUFFER(std::vector<double>, Ry_buf);
  Rx_buf.assign(static_cast<std::size_t>(n), 0.0);
  Ry_buf.assign(static_cast<std::size_t>(n), 0.0);

  double Sx = 0.0;
  double Sy = 0.0;
  const double Sxy_pair = distance_pair_sums(x, y, n, Rx_buf.data(), Ry_buf.data(), Sx, Sy);

  double sum_x = 0.0, sum_x2 = 0.0;
  double sum_y = 0.0, sum_y2 = 0.0;
  for (int i = 0; i < n; ++i) {
    const double xi = x[i];
    const double yi = y[i];
    sum_x += xi;
    sum_x2 += xi * xi;
    sum_y += yi;
    sum_y2 += yi * yi;
  }

  const double Sxx_pair =
    2.0 * (static_cast<double>(n) * sum_x2 - sum_x * sum_x);
  const double Syy_pair =
    2.0 * (static_cast<double>(n) * sum_y2 - sum_y * sum_y);

  const double row_dot_xy = dot_ptr(Rx_buf.data(), Ry_buf.data(), n);
  const double row_dot_xx = dot_ptr(Rx_buf.data(), Rx_buf.data(), n);
  const double row_dot_yy = dot_ptr(Ry_buf.data(), Ry_buf.data(), n);

  const double XY = u_centered_cov_stat(Sxy_pair, row_dot_xy, Sx, Sy, n);
  const double X2 = u_centered_cov_stat(Sxx_pair, row_dot_xx, Sx, Sx, n);
  const double Y2 = u_centered_cov_stat(Syy_pair, row_dot_yy, Sy, Sy, n);
  return bcdcor_ratio(XY, X2, Y2);
}

// U-centred distances of the pairs a < b of one column, in row order, and the
// sum of their squares.
inline double u_centred_distances(const double* x, const int n, double* out) {
  MC_THREAD_BUFFER(std::vector<double>, rows);
  rows.resize(static_cast<std::size_t>(n));
  double total = 0.0;
  compute_row_sums_and_total_quadratic_ptr(x, n, rows.data(), total);
  const double inv_nm2 = 1.0 / static_cast<double>(n - 2);
  const double add = total / (static_cast<double>(n - 1) * (n - 2));
  double squares = 0.0;
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) {
      const double value = std::abs(x[a] - x[b]) - (rows[a] + rows[b]) * inv_nm2 + add;
      *out++ = value;
      squares += value * value;
    }
  }
  return squares;
}

// Dispatch policy:
// - small n uses exact O(n^2) path (lower constant overhead)
// - otherwise use fast O(n log n) path with exact fallback if needed
inline double bcdcor_dispatch_ptr(const double* x, const double* y, const int n) {
  if (zero_u_variance(x, n) || zero_u_variance(y, n)) return NA_REAL;
  if (n < 64) return bcdcor_quadratic_ptr(x, y, n);
  const double fast = bcdcor_fast_ptr(x, y, n);
  if (std::isfinite(fast)) return fast;
  return bcdcor_quadratic_ptr(x, y, n);
}

// Pairwise U-centred bias-corrected squared distance-correlation statistic.
// [[Rcpp::export]]
double bcdcor_pair_cpp(const arma::vec& x, const arma::vec& y) {
  const int n = static_cast<int>(x.n_elem);
  return bcdcor_dispatch_ptr(x.memptr(), y.memptr(), n);
}

// Full matrix of U-centred bias-corrected squared distance-correlation statistics:
// precompute per-column statistics once, then evaluate upper-triangle pairs.
// [[Rcpp::export]]
arma::mat bcdcor_matrix_cpp(const arma::mat& X) {
  const int n = static_cast<int>(X.n_rows);
  const int p = static_cast<int>(X.n_cols);
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for bias-corrected dCor");
  arma::mat R(p, p, arma::fill::eye);

  // Small n uses the exact quadratic sums. The centred distances of a column
  // serve all of its pairs, so they are formed once.
  if (n < 64) {
    const int m = n * (n - 1) / 2;
    arma::mat centred(m, p, arma::fill::none);
    std::vector<double> squares(static_cast<std::size_t>(p));
    const double scale = 2.0 / (static_cast<double>(n) * static_cast<double>(n - 3));
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < p; ++j) {
      const double u2 = scale * u_centred_distances(X.colptr(j), n, centred.colptr(j));
      squares[static_cast<std::size_t>(j)] = zero_u_variance(X.colptr(j), n) ? 0.0 : u2;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < p; ++j) {
      for (int i = 0; i < j; ++i) {
        const double XY = scale * dot_ptr(centred.colptr(i), centred.colptr(j), m);
        const double d = bcdcor_ratio(XY, squares[static_cast<std::size_t>(i)],
                                      squares[static_cast<std::size_t>(j)]);
        R(i, j) = d;
        R(j, i) = d;
      }
    }
    return R;
  }

  // Memory-guard path for very large n*p: avoid materialising full n x p row_sums.
  if (static_cast<double>(n) * static_cast<double>(p) > 5e7) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < p; ++j) {
      for (int i = 0; i < j; ++i) {
        const double* xi = X.colptr(i);
        const double* xj = X.colptr(j);
        const double d = bcdcor_dispatch_ptr(xi, xj, n);
        R(i, j) = d;
        R(j, i) = d;
      }
    }
    return R;
  }

  DistanceOrders orders(n, p);
  arma::mat row_sums(n, p, arma::fill::none);
  arma::vec totals(p, arma::fill::zeros);
  arma::vec self_uvar(p, arma::fill::zeros);

  // Precompute per-column row sums, totals, and self U-variance terms.
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 0; j < p; ++j) {
    const double* xj = X.colptr(j);
    double* rj = row_sums.colptr(j);
    double Sj = 0.0;
    compute_row_sums_and_total_fast_ptr(xj, n, rj, Sj, orders.column(j));
    totals[j] = Sj;

    double sum_x = 0.0;
    double sum_x2 = 0.0;
    for (int k = 0; k < n; ++k) {
      const double v = xj[k];
      sum_x += v;
      sum_x2 += v * v;
    }
    const double Sxx_pair =
      2.0 * (static_cast<double>(n) * sum_x2 - sum_x * sum_x);
    const double row_dot = dot_ptr(rj, rj, n);
    self_uvar[j] = zero_u_variance(xj, n) ? 0.0 :
      u_centered_cov_stat(Sxx_pair, row_dot, Sj, Sj, n);
  }

  // Parallelize over upper-triangular column pairs (uniform work).
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 1; j < p; ++j) {
    const double* xj = X.colptr(j);
    const double* rj = row_sums.colptr(j);
    const double Sj = totals[j];
    const double Y2 = self_uvar[j];
    if (!(std::isfinite(Y2) && Y2 > 0.0)) {
      for (int i = 0; i < j; ++i) {
        R(i, j) = NA_REAL;
        R(j, i) = NA_REAL;
      }
      continue;
    }

    MC_THREAD_BUFFER(std::vector<int>, rank_y);
    const int m = compute_rank_y_ptr(xj, n, orders.column(j), rank_y);
    for (int i = 0; i < j; ++i) {
      const double* xi = X.colptr(i);
      const double* ri = row_sums.colptr(i);
      const double Si = totals[i];
      const double X2 = self_uvar[i];
      double d = NA_REAL;
      if (std::isfinite(X2) && X2 > 0.0) {
        const double Sxy_pair = sum_cross_abs_prod_ranked_ptr(
          xi, xj, n, rank_y.data(), m, orders.column(i)
        );
        const double row_dot_xy = dot_ptr(ri, rj, n);
        const double XY = u_centered_cov_stat(Sxy_pair, row_dot_xy, Si, Sj, n);
        d = bcdcor_ratio(XY, X2, Y2);
        if (!std::isfinite(d)) d = bcdcor_quadratic_ptr(xi, xj, n);
      }
      R(i, j) = d;
      R(j, i) = d;
    }
  }
  return R;
}

// Pairwise matrix path for U-centred bias-corrected squared dCor with optional t-test inference.
// [[Rcpp::export]]
Rcpp::List bcdcor_matrix_pairwise_cpp(
  const arma::mat& X,
  const bool return_inference = false
) {
  const int n = static_cast<int>(X.n_rows);
  const int p = static_cast<int>(X.n_cols);
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for bias-corrected dCor");

  arma::mat est(p, p, arma::fill::eye);
  arma::mat n_complete(p, p, arma::fill::zeros);

  for (int j = 0; j < p; ++j) {
    int n_j = 0;
    const double* xj = X.colptr(j);
    for (int r = 0; r < n; ++r) {
      if (std::isfinite(xj[r])) ++n_j;
    }
    n_complete(j, j) = static_cast<double>(n_j);
  }

  if (!return_inference) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < p; ++j) {
      std::vector<double> xi;
      std::vector<double> xjv;
      for (int i = 0; i < j; ++i) {
        const int nij = collect_complete_pair_ptr(
          X.colptr(i), X.colptr(j), n, xi, xjv
        );
        double d = NA_REAL;
        if (nij >= 4) d = bcdcor_dispatch_ptr(xi.data(), xjv.data(), nij);
        est(i, j) = d;
        est(j, i) = d;
        n_complete(i, j) = static_cast<double>(nij);
        n_complete(j, i) = static_cast<double>(nij);
      }
    }
    return Rcpp::List::create(
      Rcpp::Named("est") = est,
      Rcpp::Named("n_complete") = n_complete
    );
  }

  arma::mat estimate(p, p, arma::fill::eye);
  arma::mat statistic(p, p, arma::fill::value(NA_REAL));
  arma::mat parameter(p, p, arma::fill::value(NA_REAL));
  arma::mat p_value(p, p, arma::fill::value(NA_REAL));

  auto finish = [&]() {
    for (int j = 1; j < p; ++j) {
      for (int i = 0; i < j; ++i) {
        if (std::isfinite(statistic(i, j)))
          p_value(i, j) = p_value(j, i) = R::pt(statistic(i, j), parameter(i, j), 0, 0);
      }
    }
    return Rcpp::List::create(
      Rcpp::Named("est") = est,
      Rcpp::Named("n_complete") = n_complete,
      Rcpp::Named("estimate") = estimate,
      Rcpp::Named("statistic") = statistic,
      Rcpp::Named("parameter") = parameter,
      Rcpp::Named("p_value") = p_value
    );
  };
  const double df_value =
    static_cast<double>(n) * static_cast<double>(n - 3) / 2.0 - 1.0;
  for (int j = 0; j < p; ++j) {
    parameter(j, j) = NA_REAL;
  }

  bool has_nonfinite = false;
  for (int j = 0; j < p && !has_nonfinite; ++j) {
    const double* xj = X.colptr(j);
    for (int r = 0; r < n; ++r) {
      if (!std::isfinite(xj[r])) {
        has_nonfinite = true;
        break;
      }
    }
  }

  if (has_nonfinite) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < p; ++j) {
      std::vector<double> xi;
      std::vector<double> xjv;
      for (int i = 0; i < j; ++i) {
        const int nij = collect_complete_pair_ptr(
          X.colptr(i), X.colptr(j), n, xi, xjv
        );
        double raw = NA_REAL;
        double tstat = NA_REAL;
        double pval = NA_REAL;
        double df = NA_REAL;
        if (nij >= 4) {
          raw = bcdcor_dispatch_ptr(xi.data(), xjv.data(), nij);
          dcor_t_test_from_signed(raw, nij, tstat, df, pval);
        }

        est(i, j) = raw;
        est(j, i) = raw;
        estimate(i, j) = raw;
        estimate(j, i) = raw;
        statistic(i, j) = tstat;
        statistic(j, i) = tstat;
        parameter(i, j) = df;
        parameter(j, i) = df;
        p_value(i, j) = pval;
        p_value(j, i) = pval;
        n_complete(i, j) = static_cast<double>(nij);
        n_complete(j, i) = static_cast<double>(nij);
      }
    }

    return finish();
  }

  for (int j = 1; j < p; ++j) {
    for (int i = 0; i < j; ++i) {
      n_complete(i, j) = static_cast<double>(n);
      n_complete(j, i) = static_cast<double>(n);
    }
  }

  if (n < 64) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < p; ++j) {
      for (int i = 0; i < j; ++i) {
        const double* xi = X.colptr(i);
        const double* xj = X.colptr(j);
        const double raw = bcdcor_dispatch_ptr(xi, xj, n);
        double tstat = NA_REAL;
        double pval = NA_REAL;
        double df = df_value;
        dcor_t_test_from_signed(raw, n, tstat, df, pval);

        est(i, j) = raw;
        est(j, i) = raw;
        estimate(i, j) = raw;
        estimate(j, i) = raw;
        statistic(i, j) = tstat;
        statistic(j, i) = tstat;
        parameter(i, j) = df;
        parameter(j, i) = df;
        p_value(i, j) = pval;
        p_value(j, i) = pval;
      }
    }

    return finish();
  }

  DistanceOrders orders(n, p);
  arma::mat row_sums(n, p, arma::fill::none);
  arma::vec totals(p, arma::fill::zeros);
  arma::vec self_uvar(p, arma::fill::zeros);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 0; j < p; ++j) {
    const double* xj = X.colptr(j);
    double* rj = row_sums.colptr(j);
    double Sj = 0.0;
    compute_row_sums_and_total_fast_ptr(xj, n, rj, Sj, orders.column(j));
    totals[j] = Sj;

    double sum_x = 0.0;
    double sum_x2 = 0.0;
    for (int k = 0; k < n; ++k) {
      const double v = xj[k];
      sum_x += v;
      sum_x2 += v * v;
    }
    const double Sxx_pair =
      2.0 * (static_cast<double>(n) * sum_x2 - sum_x * sum_x);
    const double row_dot = dot_ptr(rj, rj, n);
    self_uvar[j] = zero_u_variance(xj, n) ? 0.0 :
      u_centered_cov_stat(Sxx_pair, row_dot, Sj, Sj, n);
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 1; j < p; ++j) {
    const double* xj = X.colptr(j);
    const double* rj = row_sums.colptr(j);
    const double Sj = totals[j];
    const double Y2 = self_uvar[j];
    if (!(std::isfinite(Y2) && Y2 > 0.0)) {
      for (int i = 0; i < j; ++i) {
        est(i, j) = NA_REAL;
        est(j, i) = NA_REAL;
        estimate(i, j) = NA_REAL;
        estimate(j, i) = NA_REAL;
        statistic(i, j) = NA_REAL;
        statistic(j, i) = NA_REAL;
        parameter(i, j) = df_value;
        parameter(j, i) = df_value;
        p_value(i, j) = NA_REAL;
        p_value(j, i) = NA_REAL;
      }
      continue;
    }

    MC_THREAD_BUFFER(std::vector<int>, rank_y);
    const int m = compute_rank_y_ptr(xj, n, orders.column(j), rank_y);
    for (int i = 0; i < j; ++i) {
      const double* xi = X.colptr(i);
      const double* ri = row_sums.colptr(i);
      const double Si = totals[i];
      const double X2 = self_uvar[i];

      double raw = NA_REAL;
      if (std::isfinite(X2) && X2 > 0.0) {
        const double Sxy_pair = sum_cross_abs_prod_ranked_ptr(
          xi, xj, n, rank_y.data(), m, orders.column(i)
        );
        const double row_dot_xy = dot_ptr(ri, rj, n);
        const double XY = u_centered_cov_stat(Sxy_pair, row_dot_xy, Si, Sj, n);
        raw = bcdcor_ratio(XY, X2, Y2);
        if (!std::isfinite(raw)) raw = bcdcor_quadratic_signed_ptr(xi, xj, n);
      }

      double tstat = NA_REAL;
      double pval = NA_REAL;
      double df = df_value;
      dcor_t_test_from_signed(raw, n, tstat, df, pval);

      est(i, j) = raw;
      est(j, i) = raw;
      estimate(i, j) = raw;
      estimate(j, i) = raw;
      statistic(i, j) = tstat;
      statistic(j, i) = tstat;
      parameter(i, j) = df;
      parameter(j, i) = df;
      p_value(i, j) = pval;
      p_value(j, i) = pval;
    }
  }

  return finish();
}

struct BiloopColumn {
  std::vector<double> u;
  std::vector<double> v;
  bool valid;
  double centre;
  double scale;
};

inline double median_cpp(std::vector<double> x) {
  if (x.empty()) return NA_REAL;
  return matrixCorr_detail::order_select::median(x.data(), x.size());
}

inline double quantile_type7_sorted(const std::vector<double>& x, const double prob) {
  const int n = static_cast<int>(x.size());
  if (n == 0) return NA_REAL;
  if (n == 1) return x[0];
  const double h = 1.0 + (static_cast<double>(n) - 1.0) * prob;
  const int lo = static_cast<int>(std::floor(h));
  const int hi = static_cast<int>(std::ceil(h));
  const double frac = h - static_cast<double>(lo);
  const double xlo = x[static_cast<std::size_t>(lo - 1)];
  const double xhi = x[static_cast<std::size_t>(hi - 1)];
  return xlo + frac * (xhi - xlo);
}

inline double raw_mad_cpp(const std::vector<double>& x, const double med) {
  std::vector<double> dev;
  dev.reserve(x.size());
  for (double xi : x) dev.push_back(std::abs(xi - med));
  return median_cpp(dev);
}

inline double iqr_scale_cpp(std::vector<double> x) {
  const int n = static_cast<int>(x.size());
  if (n < 2) return NA_REAL;
  std::sort(x.begin(), x.end());
  const double q1 = quantile_type7_sorted(x, 0.25);
  const double q3 = quantile_type7_sorted(x, 0.75);
  const double out = (q3 - q1) / 1.34898;
  return std::isfinite(out) ? out : NA_REAL;
}

inline double sample_sd_cpp(const std::vector<double>& x) {
  const int n = static_cast<int>(x.size());
  if (n < 2) return NA_REAL;
  double mean = 0.0;
  for (double xi : x) mean += xi;
  mean /= static_cast<double>(n);
  double ss = 0.0;
  for (double xi : x) {
    const double d = xi - mean;
    ss += d * d;
  }
  const double out = std::sqrt(ss / static_cast<double>(n - 1));
  return std::isfinite(out) ? out : NA_REAL;
}

inline BiloopColumn biloop_transform_column(
  const double* x,
  const int n,
  const double c_const
) {
  BiloopColumn out;
  out.u.assign(static_cast<std::size_t>(n), NA_REAL);
  out.v.assign(static_cast<std::size_t>(n), NA_REAL);
  out.valid = false;
  out.centre = NA_REAL;
  out.scale = NA_REAL;

  if (n < 4 || !(std::isfinite(c_const) && c_const > 0.0)) return out;

  std::vector<double> vals;
  vals.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(x[i])) return out;
    vals.push_back(x[i]);
  }

  const double med = median_cpp(vals);
  double scale = 1.4826 * raw_mad_cpp(vals, med);
  if (!(std::isfinite(scale) && scale > 0.0)) scale = iqr_scale_cpp(vals);
  if (!(std::isfinite(scale) && scale > 0.0)) scale = sample_sd_cpp(vals);
  if (!(std::isfinite(scale) && scale > 0.0)) {
    out.centre = med;
    out.scale = scale;
    return out;
  }

  constexpr double two_pi = 6.283185307179586476925286766559;
  for (int i = 0; i < n; ++i) {
    const double z = (x[i] - med) / scale;
    const double theta = two_pi * std::tanh(z / c_const);
    const double loop = c_const * (1.0 - std::cos(theta));
    out.u[static_cast<std::size_t>(i)] = (z > 0.0) ? loop : ((z < 0.0) ? -loop : 0.0);
    out.v[static_cast<std::size_t>(i)] = std::sin(theta);
  }
  out.valid = true;
  out.centre = med;
  out.scale = scale;
  return out;
}

inline std::vector<double> ucentered_biloop_upper(
  const BiloopColumn& col,
  const int n,
  double& uvar
) {
  const std::size_t m = static_cast<std::size_t>(n) * static_cast<std::size_t>(n - 1) / 2U;
  std::vector<double> out(m, NA_REAL);
  uvar = NA_REAL;
  if (!col.valid || n < 4) return out;

  std::vector<double> row_sums(static_cast<std::size_t>(n), 0.0);
  double total = 0.0;
  std::size_t idx = 0U;
  for (int a = 0; a < n; ++a) {
    const double ua = col.u[static_cast<std::size_t>(a)];
    const double va = col.v[static_cast<std::size_t>(a)];
    for (int b = a + 1; b < n; ++b, ++idx) {
      const double du = ua - col.u[static_cast<std::size_t>(b)];
      const double dv = va - col.v[static_cast<std::size_t>(b)];
      const double d = std::sqrt(du * du + dv * dv);
      out[idx] = d;
      row_sums[static_cast<std::size_t>(a)] += d;
      row_sums[static_cast<std::size_t>(b)] += d;
      total += 2.0 * d;
    }
  }

  const double inv_nm2 = 1.0 / static_cast<double>(n - 2);
  const double add = total / (static_cast<double>(n - 1) * (n - 2));
  double ss = 0.0;
  double distance_ss = 0.0;
  idx = 0U;
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b, ++idx) {
      distance_ss += out[idx] * out[idx];
      const double centered = out[idx] -
        (row_sums[static_cast<std::size_t>(a)] + row_sums[static_cast<std::size_t>(b)]) * inv_nm2 +
        add;
      out[idx] = centered;
      ss += centered * centered;
    }
  }

  uvar = (2.0 / (static_cast<double>(n) * static_cast<double>(n - 3))) * ss;
  // Centred distances of the order of rounding are zero, as for a column in
  // which one value differs from the others.
  if (!(std::isfinite(uvar) && uvar > 0.0) || ss <= 1e-24 * distance_ss) uvar = NA_REAL;
  return out;
}

inline double robust_dcor_from_dot(const double dot, const double vx, const double vy,
                                   const int n) {
  if (!(std::isfinite(vx) && vx > 0.0 && std::isfinite(vy) && vy > 0.0)) return NA_REAL;
  const double cov = (2.0 / (static_cast<double>(n) * static_cast<double>(n - 3))) * dot;
  return finalize_dcor(cov, vx, vy);
}

inline double robust_dcor_from_ucentered(
  const std::vector<double>& ax,
  const std::vector<double>& ay,
  const double vx,
  const double vy,
  const int n
) {
  if (!(std::isfinite(vx) && vx > 0.0 && std::isfinite(vy) && vy > 0.0)) return NA_REAL;
  double dot = 0.0;
  const std::size_t m = ax.size();
  for (std::size_t i = 0; i < m; ++i) dot += ax[i] * ay[i];
  return robust_dcor_from_dot(dot, vx, vy, n);
}

// Inner products of one column with several others, summed from first to last
// entry as above. Each running sum waits for its own last addition, so four
// sums take little longer than one. Blocks keep the shared column in the cache.
inline void robust_dcor_dots(
  const std::vector< std::vector<double> >& columns,
  const int first,
  const int last,
  const std::vector<double>& shared,
  std::vector<double>& dots
) {
  constexpr std::size_t block = 1024;
  dots.assign(static_cast<std::size_t>(last - first), 0.0);
  for (std::size_t from = 0; from < shared.size(); from += block) {
    const std::size_t size = std::min(block, shared.size() - from);
    const double* y = shared.data() + from;
    int k = first;
    for (; k + 4 <= last; k += 4) {
      const double* a = columns[static_cast<std::size_t>(k)].data() + from;
      const double* b = columns[static_cast<std::size_t>(k + 1)].data() + from;
      const double* c = columns[static_cast<std::size_t>(k + 2)].data() + from;
      const double* d = columns[static_cast<std::size_t>(k + 3)].data() + from;
      double* out = dots.data() + (k - first);
      double s0 = out[0], s1 = out[1], s2 = out[2], s3 = out[3];
      for (std::size_t i = 0; i < size; ++i) {
        s0 += a[i] * y[i];
        s1 += b[i] * y[i];
        s2 += c[i] * y[i];
        s3 += d[i] * y[i];
      }
      out[0] = s0; out[1] = s1; out[2] = s2; out[3] = s3;
    }
    for (; k < last; ++k) {
      const double* a = columns[static_cast<std::size_t>(k)].data() + from;
      double s = dots[static_cast<std::size_t>(k - first)];
      for (std::size_t i = 0; i < size; ++i) s += a[i] * y[i];
      dots[static_cast<std::size_t>(k - first)] = s;
    }
  }
}

inline double robust_dcor_pair_complete_ptr(
  const double* x,
  const double* y,
  const int n,
  const double c_const
) {
  BiloopColumn bx = biloop_transform_column(x, n, c_const);
  BiloopColumn by = biloop_transform_column(y, n, c_const);
  double vx = NA_REAL;
  double vy = NA_REAL;
  std::vector<double> ax = ucentered_biloop_upper(bx, n, vx);
  std::vector<double> ay = ucentered_biloop_upper(by, n, vy);
  return robust_dcor_from_ucentered(ax, ay, vx, vy, n);
}

inline double robust_dcor_permutation_p_value(
  const std::vector<double>& ax,
  const std::vector<double>& ay,
  const double vx,
  const double vy,
  const double observed,
  const int n,
  const int n_perm,
  std::mt19937_64& rng
) {
  if (!(std::isfinite(observed) && n_perm > 0)) return NA_REAL;
  std::vector<int> perm(static_cast<std::size_t>(n));
  std::iota(perm.begin(), perm.end(), 0);
  // A square copy finds a permuted entry with one row and one column index.
  const std::size_t width = static_cast<std::size_t>(n);
  std::vector<double> square(width * width, 0.0);
  std::size_t at = 0U;
  for (std::size_t a = 0; a < width; ++a) {
    for (std::size_t c = a + 1; c < width; ++c, ++at)
      square[a * width + c] = square[c * width + a] = ay[at];
  }

  // Draw four permutations in sequence and sum them together.
  constexpr int batch = 4;
  std::vector<int> perms[batch];
  for (auto& p : perms) p = perm;
  int ge = 0;
  const double scale = 2.0 / (static_cast<double>(n) * static_cast<double>(n - 3));
  for (int done = 0; done < n_perm; done += batch) {
    const int used = std::min(batch, n_perm - done);
    for (int b = 0; b < used; ++b) {
      std::shuffle(perm.begin(), perm.end(), rng);
      perms[b] = perm;
    }
    const int* p0 = perms[0].data();
    const int* p1 = perms[1].data();
    const int* p2 = perms[2].data();
    const int* p3 = perms[3].data();
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    const double* x = ax.data();
    for (int a = 0; a < n; ++a) {
      const double* y0 = square.data() + p0[a] * width;
      const double* y1 = square.data() + p1[a] * width;
      const double* y2 = square.data() + p2[a] * width;
      const double* y3 = square.data() + p3[a] * width;
      for (int c = a + 1; c < n; ++c, ++x) {
        s0 += *x * y0[p0[c]];
        s1 += *x * y1[p1[c]];
        s2 += *x * y2[p2[c]];
        s3 += *x * y3[p3[c]];
      }
    }
    const double dots[batch] = {s0, s1, s2, s3};
    for (int b = 0; b < used; ++b) {
      const double perm_est = finalize_dcor(scale * dots[b], vx, vy);
      if (std::isfinite(perm_est) && perm_est >= observed - 1e-15) ++ge;
    }
  }
  return (static_cast<double>(ge) + 1.0) / (static_cast<double>(n_perm) + 1.0);
}

// [[Rcpp::export]]
Rcpp::NumericMatrix robust_dcor_matrix_cpp(
  Rcpp::NumericMatrix X,
  double c_const = 4.0,
  int n_threads = 1
) {
  const int n = X.nrow();
  const int p = X.ncol();
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for unbiased robust dCor");
  if (!(std::isfinite(c_const) && c_const > 0.0)) Rcpp::stop("c_const must be positive and finite");

  Rcpp::NumericMatrix R(p, p);
  for (int j = 0; j < p; ++j) R(j, j) = 1.0;

  std::vector<BiloopColumn> cols(static_cast<std::size_t>(p));
  std::vector< std::vector<double> > uc(static_cast<std::size_t>(p));
  std::vector<double> uvar(static_cast<std::size_t>(p), NA_REAL);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
  for (int j = 0; j < p; ++j) {
    cols[static_cast<std::size_t>(j)] = biloop_transform_column(&X(0, j), n, c_const);
    uc[static_cast<std::size_t>(j)] = ucentered_biloop_upper(
      cols[static_cast<std::size_t>(j)],
      n,
      uvar[static_cast<std::size_t>(j)]
    );
  }

  for (int j = 0; j < p; ++j) {
    if (!(std::isfinite(uvar[static_cast<std::size_t>(j)]) && uvar[static_cast<std::size_t>(j)] > 0.0)) {
      R(j, j) = NA_REAL;
    }
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
  for (int j = 1; j < p; ++j) {
    std::vector<double> dots;
    robust_dcor_dots(uc, 0, j, uc[static_cast<std::size_t>(j)], dots);
    for (int i = 0; i < j; ++i) {
      const double d = robust_dcor_from_dot(
        dots[static_cast<std::size_t>(i)],
        uvar[static_cast<std::size_t>(i)],
        uvar[static_cast<std::size_t>(j)],
        n
      );
      R(i, j) = d;
      R(j, i) = d;
    }
  }
  return R;
}

// [[Rcpp::export]]
Rcpp::List robust_dcor_matrix_pairwise_cpp(
  Rcpp::NumericMatrix X,
  double c_const = 4.0,
  bool return_inference = false,
  int n_perm = 999,
  Rcpp::Nullable<Rcpp::IntegerVector> seed = R_NilValue,
  int n_threads = 1
) {
  const int n = X.nrow();
  const int p = X.ncol();
  if (n < 4) Rcpp::stop("Sample size must be at least 4 for unbiased robust dCor");
  if (!(std::isfinite(c_const) && c_const > 0.0)) Rcpp::stop("c_const must be positive and finite");
  if (return_inference && n_perm < 1) Rcpp::stop("n_perm must be positive");

  Rcpp::NumericMatrix est(p, p);
  Rcpp::NumericMatrix n_complete(p, p);
  Rcpp::NumericMatrix estimate(p, p);
  Rcpp::NumericMatrix p_value(p, p);
  std::vector<char> complete(static_cast<std::size_t>(p));
  for (int j = 0; j < p; ++j) {
    est(j, j) = 1.0;
    estimate(j, j) = 1.0;
    p_value(j, j) = NA_REAL;
    int n_j = 0;
    for (int r = 0; r < n; ++r) {
      if (std::isfinite(X(r, j))) ++n_j;
    }
    n_complete(j, j) = n_j;
    complete[static_cast<std::size_t>(j)] = n_j == n;
  }

  // Centred distances of the columns without missing values. A pair of such
  // columns uses every row, so they serve all of its partners.
  std::vector< std::vector<double> > uc(static_cast<std::size_t>(p));
  std::vector<double> uvar(static_cast<std::size_t>(p), NA_REAL);
  if (std::count(complete.begin(), complete.end(), 1) > 1) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
    for (int j = 0; j < p; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      if (complete[uj])
        uc[uj] = ucentered_biloop_upper(biloop_transform_column(&X(0, j), n, c_const), n, uvar[uj]);
    }
  }

  if (!return_inference) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
    for (int j = 1; j < p; ++j) {
      for (int i = 0; i < j; ++i) {
        const std::size_t ui = static_cast<std::size_t>(i), uj = static_cast<std::size_t>(j);
        if (complete[ui] && complete[uj]) {
          est(i, j) = est(j, i) = robust_dcor_from_ucentered(uc[ui], uc[uj], uvar[ui], uvar[uj], n);
          n_complete(i, j) = n_complete(j, i) = n;
          continue;
        }
        std::vector<double> xi;
        std::vector<double> xj;
        xi.reserve(static_cast<std::size_t>(n));
        xj.reserve(static_cast<std::size_t>(n));
        for (int r = 0; r < n; ++r) {
          const double a = X(r, i);
          const double b = X(r, j);
          if (std::isfinite(a) && std::isfinite(b)) {
            xi.push_back(a);
            xj.push_back(b);
          }
        }
        const int nij = static_cast<int>(xi.size());
        double d = NA_REAL;
        if (nij >= 4) d = robust_dcor_pair_complete_ptr(xi.data(), xj.data(), nij, c_const);
        est(i, j) = d;
        est(j, i) = d;
        n_complete(i, j) = nij;
        n_complete(j, i) = nij;
      }
    }
    return Rcpp::List::create(
      Rcpp::Named("est") = est,
      Rcpp::Named("n_complete") = n_complete
    );
  }

  int seed_base = 1234567;
  if (seed.isNotNull()) {
    Rcpp::IntegerVector seed_vec(seed);
    if (seed_vec.size() > 0 && seed_vec[0] != NA_INTEGER) seed_base = seed_vec[0];
  } else {
    seed_base = static_cast<int>(std::random_device{}());
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
  for (int j = 1; j < p; ++j) {
    for (int i = 0; i < j; ++i) {
      const std::size_t ui = static_cast<std::size_t>(i), uj = static_cast<std::size_t>(j);
      const bool whole = complete[ui] && complete[uj];
      std::vector<double> xi;
      std::vector<double> xj;
      if (!whole) {
        xi.reserve(static_cast<std::size_t>(n));
        xj.reserve(static_cast<std::size_t>(n));
        for (int r = 0; r < n; ++r) {
          const double a = X(r, i);
          const double b = X(r, j);
          if (std::isfinite(a) && std::isfinite(b)) {
            xi.push_back(a);
            xj.push_back(b);
          }
        }
      }
      const int nij = whole ? n : static_cast<int>(xi.size());
      double d = NA_REAL;
      double pval = NA_REAL;
      if (nij >= 4) {
        double vx = uvar[ui];
        double vy = uvar[uj];
        std::vector<double> own_x, own_y;
        if (!whole) {
          own_x = ucentered_biloop_upper(biloop_transform_column(xi.data(), nij, c_const), nij, vx);
          own_y = ucentered_biloop_upper(biloop_transform_column(xj.data(), nij, c_const), nij, vy);
        }
        const std::vector<double>& ax = whole ? uc[ui] : own_x;
        const std::vector<double>& ay = whole ? uc[uj] : own_y;
        d = robust_dcor_from_ucentered(ax, ay, vx, vy, nij);
        std::mt19937_64 rng(
          static_cast<std::uint64_t>(seed_base) +
            104729ULL * static_cast<std::uint64_t>(i + 1) +
            1000003ULL * static_cast<std::uint64_t>(j + 1)
        );
        pval = robust_dcor_permutation_p_value(ax, ay, vx, vy, d, nij, n_perm, rng);
      }
      est(i, j) = d;
      est(j, i) = d;
      estimate(i, j) = d;
      estimate(j, i) = d;
      p_value(i, j) = pval;
      p_value(j, i) = pval;
      n_complete(i, j) = nij;
      n_complete(j, i) = nij;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("est") = est,
    Rcpp::Named("n_complete") = n_complete,
    Rcpp::Named("estimate") = estimate,
    Rcpp::Named("p_value") = p_value
  );
}
