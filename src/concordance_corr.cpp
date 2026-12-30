// Thiago de Paula Oliveira
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include "centered_crossproducts.h"
#include "matrixCorr_detail.h"
#include "symmetric_crossprod.h"
#include "threshold_triplets.h"
using namespace Rcpp;

// only what we use from matrixCorr_detail
using namespace matrixCorr_detail;
using matrixCorr_detail::centered_crossproducts::ColumnCenters;
using matrixCorr_detail::centered_crossproducts::needs_centering;
using matrixCorr_detail::moments::col_means_vars_pop;
using matrixCorr_detail::ccc_bits::ccc_from_stats_via_cov;
using matrixCorr_detail::ccc_bits::ccc_from_stats_via_r;
using matrixCorr_detail::norm1::qnorm01;
using matrixCorr_detail::ccc_se::se_delta;
using matrixCorr_detail::fisherz::ci_from_z;
using matrixCorr_detail::symm::put;

// [[Rcpp::plugins(openmp)]]
// [[Rcpp::depends(RcppArmadillo)]]

namespace {

// The concordance lies in [-1, 1]. Rounding can carry it just outside, for
// example for two identical columns, so it is clamped back.
double ccc_from_moments(double gap, double vx, double vy, double cov) {
  const double value = std::isnormal(vx * vy) && vx > 0.0 && vy > 0.0
    ? ccc_from_stats_via_r(gap, 0.0, vx, vy, cov)
    : ccc_from_stats_via_cov(gap, 0.0, vx, vy, cov);
  if (value > 1.0) return 1.0;
  if (value < -1.0) return -1.0;
  return value;
}

struct CccMoments {
  double gap, var_x, var_y, cov;
};

struct CccColumns {
  arma::vec means;
  arma::vec vars;
  ColumnCenters centers;
  arma::uvec extreme;

  explicit CccColumns(const arma::mat& X) {
    col_means_vars_pop(X, means, vars);
    extreme.zeros(X.n_cols);
    for (arma::uword j = 0; j < X.n_cols; ++j) {
      if (!std::isfinite(vars[j]) || vars[j] < 1e-140 || vars[j] > 1e140 ||
          std::abs(means[j]) > 1e70) {
        const double magnitude = arma::abs(X.col(j)).max();
        extreme[j] = magnitude > 0 && (magnitude < 1e-70 || magnitude > 1e70);
      }
    }
    for (arma::uword j = 0; j < X.n_cols; ++j) {
      if (needs_centering(means[j], vars[j])) {
        centers = ColumnCenters(X);
        vars = centers.sum_squares / static_cast<double>(X.n_rows);
        break;
      }
    }
  }

  double mean_difference(const arma::uword j, const arma::uword k) const {
    return centers.active() ? centers.mean_difference(j, k) : means[j] - means[k];
  }

  // Writes the upper triangle into the zeroed matrix `cov`.
  void covariance_upper(const arma::mat& X, arma::mat& cov) const {
    const double n = static_cast<double>(X.n_rows);
    const bool centred = centers.active();
    if (centred) centers.add_crossprod(X, 0, X.n_cols, 0, X.n_cols, cov);
    else symmetric::crossprod_upper(X, cov.memptr());
    for (arma::uword k = 0; k < X.n_cols; ++k) {
      double* col = cov.colptr(k);
      for (arma::uword j = 0; j <= k; ++j) {
        col[j] /= n;
        if (!centred) col[j] -= means[j] * means[k];
      }
    }
  }

  // The covariance of the first two columns.
  double pair_covariance(const arma::mat& X) const {
    arma::mat cov(X.n_cols, X.n_cols, arma::fill::zeros);
    covariance_upper(X, cov);
    return cov(0, 1);
  }

  CccMoments pair(const arma::mat& X, arma::uword j, arma::uword k, double cov) const {
    if (extreme[j] || extreme[k]) {
      // A pair-specific common divisor preserves Lin's estimand when an
      // unrelated column makes a matrix-wide divisor unsuitable.
      const double scale = std::max(arma::abs(X.col(j)).max(),
                                    arma::abs(X.col(k)).max());
      arma::mat pair(X.n_rows, 2);
      pair.col(0) = X.col(j) / scale;
      pair.col(1) = X.col(k) / scale;
      const CccColumns scaled(pair);
      return {scaled.mean_difference(0, 1), scaled.vars[0], scaled.vars[1],
              scaled.pair_covariance(pair)};
    }
    return {mean_difference(j, k), vars[j], vars[k], cov};
  }
};

double critical_value(const double conf_level) {
  const double alpha = 1.0 - conf_level;
  const double upper = 1.0 - alpha / 2.0;
  return upper < 1.0 ? qnorm01(upper) : R::qnorm(alpha / 2.0, 0.0, 1.0, 0, 0);
}

// Lin's delta-method limits on the Fisher z scale. They stay missing when a
// column is constant or fewer than three rows are available.
void ccc_limits(const CccMoments& m, const double p_val, const int n,
                const double zcrit, double& lci, double& uci) {
  const double gap = m.gap, var_x = m.var_x, var_y = m.var_y, cov_xy = m.cov;
  if (!(var_x > 0.0 && var_y > 0.0 && n > 2)) return;
  const double sd_product = std::sqrt(var_x * var_y);
  // Rounding can carry r just outside [-1, 1], as for identical columns.
  const double r = std::max(-1.0, std::min(1.0, cov_xy / sd_product));
  const double u2 = gap * gap / sd_product;
  double se = se_delta(r, p_val, -gap / std::pow(var_x * var_y, 0.25), n);
  if (std::isfinite(r) && std::abs(r) < 1e-12) {
    // Rewrite the terms containing p/r using Lin's bias correction.
    const double cb = 2.0 * sd_product / (var_x + var_y + gap * gap);
    const double pu2 = p_val == 0.0 ? 0.0 : p_val * u2;
    const double variance = (1.0 - r * r) * (1.0 - p_val * p_val) +
      2.0 * r * (1.0 - p_val) * pu2 - 0.5 * pu2 * pu2;
    se = cb * std::sqrt(variance / (static_cast<double>(n) - 2.0));
  }
  if (std::abs(p_val) == 1.0) {
    // Perfect concordance or discordance has no sampling spread on the z
    // scale, so both limits equal the estimate.
    lci = uci = p_val;
  } else {
    ci_from_z(p_val, se / (1.0 - p_val * p_val), zcrit, lci, uci);
  }
}

} // namespace

// [[Rcpp::export]]
Rcpp::NumericMatrix ccc_cpp(const arma::mat& X) {
  const int p = X.n_cols;
  // The covariances are replaced by the coefficients in place.
  Rcpp::NumericMatrix result(p, p);
  arma::mat est(result.begin(), p, p, false, true);

  const CccColumns columns(X);
  columns.covariance_upper(X, est);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < j; ++i) {
      const auto m = columns.pair(X, i, j, est(i, j));
      est(i, j) = ccc_from_moments(m.gap, m.var_x, m.var_y, m.cov);
    }
    est(j, j) = 1.0;
  }

  symmetric::mirror_upper(est.memptr(), est.n_cols);
  return result;
}

// [[Rcpp::export]]
List ccc_with_ci_cpp(const arma::mat& X, double conf_level = 0.95) {
  const int n = X.n_rows;
  const int p = X.n_cols;

  Rcpp::NumericMatrix est_out(p, p), lwr_out(p, p), upr_out(p, p);
  arma::mat est(est_out.begin(), p, p, false, true);
  arma::mat lwr(lwr_out.begin(), p, p, false, true);
  arma::mat upr(upr_out.begin(), p, p, false, true);

  const CccColumns columns(X);
  columns.covariance_upper(X, est);

  const double zcrit = critical_value(conf_level);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < j; ++i) {
      const auto m = columns.pair(X, i, j, est(i, j));
      const double p_val = ccc_from_moments(m.gap, m.var_x, m.var_y, m.cov);

      double lci = NA_REAL, uci = NA_REAL;
      ccc_limits(m, p_val, n, zcrit, lci, uci);

      est(i, j) = p_val;
      lwr(i, j) = lci;
      upr(i, j) = uci;
    }
    est(j, j) = 1.0;
  }

  for (arma::mat* m : {&est, &lwr, &upr}) symmetric::mirror_upper(m->memptr(), m->n_cols);
  return List::create(
    Named("est")    = est_out,
    Named("lwr.ci") = lwr_out,
    Named("upr.ci") = upr_out
  );
}

// Largest absolute value among the finite entries of a double matrix.
// [[Rcpp::export]]
double largest_magnitude_cpp(const Rcpp::NumericMatrix& x) {
  return matrixCorr_detail::centered_crossproducts::largest_finite_magnitude(
    x.begin(), static_cast<arma::uword>(x.size()));
}

// Each pair uses the rows that are complete for its two columns.
// [[Rcpp::export]]
List ccc_pairwise_cpp(const arma::mat& X, const double conf_level, const bool ci) {
  const arma::uword n = X.n_rows, p = X.n_cols;
  arma::mat est(p, p), lwr(p, p), upr(p, p);
  est.fill(NA_REAL);
  lwr.fill(NA_REAL);
  upr.fill(NA_REAL);
  Rcpp::IntegerMatrix n_complete(p, p);
  const double zcrit = ci ? critical_value(conf_level) : NA_REAL;
  bool short_pair = false;

  for (arma::uword j = 0; j < p; ++j) {
    const double* x = X.colptr(j);
    int count = 0;
    double first = 0.0;
    bool varies = false;
    for (arma::uword r = 0; r < n; ++r) {
      if (!std::isfinite(x[r])) continue;
      if (count++ == 0) first = x[r];
      else if (x[r] != first) varies = true;
    }
    n_complete(j, j) = count;
    if (varies) est(j, j) = lwr(j, j) = upr(j, j) = 1.0;
  }

  std::vector<double> buffer(2 * n);
  for (arma::uword i = 0; i < p; ++i) {
    for (arma::uword j = i + 1; j < p; ++j) {
      const double* x = X.colptr(i);
      const double* y = X.colptr(j);
      arma::uword m = 0;
      for (arma::uword r = 0; r < n; ++r) m += std::isfinite(x[r]) && std::isfinite(y[r]);
      n_complete(i, j) = n_complete(j, i) = static_cast<int>(m);
      if (m < 2) continue;
      arma::uword k = 0;
      for (arma::uword r = 0; r < n; ++r) {
        if (!std::isfinite(x[r]) || !std::isfinite(y[r])) continue;
        buffer[k] = x[r];
        buffer[m + k] = y[r];
        ++k;
      }
      const arma::mat pair(buffer.data(), m, 2, false, true);
      const CccColumns columns(pair);
      const CccMoments moments = columns.pair(pair, 0, 1, columns.pair_covariance(pair));
      const double value = ccc_from_moments(moments.gap, moments.var_x, moments.var_y, moments.cov);
      put(est, static_cast<int>(i), static_cast<int>(j), value);
      if (!ci) continue;
      if (m == 2) {
        short_pair = true;
        continue;
      }
      double lci = NA_REAL, uci = NA_REAL;
      ccc_limits(moments, value, static_cast<int>(m), zcrit, lci, uci);
      put(lwr, static_cast<int>(i), static_cast<int>(j), lci);
      put(upr, static_cast<int>(i), static_cast<int>(j), uci);
    }
  }

  return List::create(
    Named("est") = est,
    Named("lwr.ci") = lwr,
    Named("upr.ci") = upr,
    Named("n_complete") = n_complete,
    Named("short") = short_pair
  );
}

// [[Rcpp::export]]
int openmp_threads() {
  int n = 1;
#ifdef _OPENMP
  n = omp_get_max_threads();
#endif
  return n;
}

// Complete-data CCC upper-triplet kernel for thresholded outputs.
// [[Rcpp::export]]
Rcpp::List ccc_threshold_triplets_cpp(const arma::mat& X,
                                      const double threshold = 0.0,
                                      const bool diag = true,
                                      const int block_size = 256,
                                      const int n_threads = 1) {
  if (!(threshold >= 0.0) || !std::isfinite(threshold)) {
    Rcpp::stop("threshold must be finite and >= 0.");
  }
  if (block_size < 1) {
    Rcpp::stop("block_size must be >= 1.");
  }
  if (X.n_rows < 2 || X.n_cols < 2) {
    Rcpp::stop("Need >= 2 rows and >= 2 columns.");
  }
  if (!X.is_finite()) {
    Rcpp::stop("X contains NA/NaN/Inf; please handle missingness upstream.");
  }

  const std::size_t p = static_cast<std::size_t>(X.n_cols);
  const arma::uword n = static_cast<arma::uword>(X.n_rows);
  const double n_d = static_cast<double>(n);

  const CccColumns columns(X);

  const auto trip = matrixCorr_detail::threshold_triplets::collect_upper_triplets(
    p,
    static_cast<std::size_t>(block_size),
    diag,
    threshold,
    [&](std::size_t j0, std::size_t j1, std::size_t k0, std::size_t k1) -> arma::mat {
      arma::mat blk;
      if (columns.centers.active()) {
        blk = columns.centers.crossprod(X, j0, j1, k0, k1);
      } else {
        blk = symmetric::block_crossprod(X, j0, j1, k0, k1);
      }

      const bool centred = columns.centers.active();
      for (std::size_t c = 0u; c < (k1 - k0); ++c) {
        const arma::uword gk = static_cast<arma::uword>(k0 + c);
        const std::size_t last = j0 == k0 ? c + 1u : j1 - j0;
        double* col = blk.colptr(static_cast<arma::uword>(c));
        for (std::size_t r = 0u; r < last; ++r) {
          const arma::uword gj = static_cast<arma::uword>(j0 + r);
          if (gj == gk) {
            col[r] = 1.0;
            continue;
          }
          if (!centred) col[r] -= n_d * (columns.means[gj] * columns.means[gk]);
          const auto m = columns.pair(X, gj, gk, col[r] / n_d);
          col[r] = ccc_from_moments(m.gap, m.var_x, m.var_y, m.cov);
        }
      }
      return blk;
    },
    n_threads
  );

  return matrixCorr_detail::threshold_triplets::as_list(trip);
}
