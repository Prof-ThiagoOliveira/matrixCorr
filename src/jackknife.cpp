// Jackknife standard errors on the Fisher z scale for correlation matrices.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// The z transform is unbounded at one, and rounding dominates very close to it.
constexpr double kBoundary = 1.0 - 1e-12;

// Running sum of squares around the mean of the leave-one-out values.
struct JackknifeSpread {
  double mean = 0.0;
  double squares = 0.0;
  double count = 0.0;
  bool ok = true;

  void add(const double coefficient) {
    if (!(std::fabs(coefficient) < kBoundary)) {
      ok = false;
      return;
    }
    const double z = std::atanh(coefficient);
    count += 1.0;
    const double step = z - mean;
    mean += step / count;
    squares += step * (z - mean);
  }
  double se() const {
    return ok && count > 1.0
      ? std::sqrt((count - 1.0) / count * squares)
      : std::numeric_limits<double>::quiet_NaN();
  }
};

struct PairSums {
  double xx = 0.0, yy = 0.0, xy = 0.0;
};

// Sums around the means without observation `skip`.
PairSums sums_without(const std::vector<double>& x, const std::vector<double>& y,
                      const std::size_t skip) {
  PairSums s;
  double mean_x = 0.0, mean_y = 0.0, count = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (i == skip) continue;
    count += 1.0;
    const double dx = x[i] - mean_x;
    const double dy = y[i] - mean_y;
    mean_x += dx / count;
    mean_y += dy / count;
    s.xx += dx * (x[i] - mean_x);
    s.yy += dy * (y[i] - mean_y);
    s.xy += dx * (y[i] - mean_y);
  }
  return s;
}

double pair_jackknife_se(std::vector<double>& x, std::vector<double>& y,
                         const bool concordance) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::size_t n = x.size();
  if (n <= 3u) return nan;
  const double size = static_cast<double>(n);
  const double rest = size - 1.0;

  // Centre and scale so that squares neither overflow nor underflow.
  double centre[2] = {0.0, 0.0}, scale[2] = {0.0, 0.0};
  std::vector<double>* columns[2] = {&x, &y};
  for (int c = 0; c < 2; ++c) {
    for (std::size_t i = 0; i < n; ++i) {
      centre[c] += ((*columns[c])[i] - centre[c]) / static_cast<double>(i + 1u);
    }
    for (double& value : *columns[c]) {
      value -= centre[c];
      scale[c] = std::max(scale[c], std::fabs(value));
    }
  }
  double shift = centre[0] - centre[1];
  // Concordance depends on both scales and on the mean difference.
  if (concordance) scale[0] = scale[1] = std::max(scale[0], scale[1]);
  if (!(scale[0] > 0.0) || !(scale[1] > 0.0)) return nan;
  PairSums all;
  for (std::size_t i = 0; i < n; ++i) {
    x[i] /= scale[0];
    y[i] /= scale[1];
    all.xx += x[i] * x[i];
    all.yy += y[i] * y[i];
    all.xy += x[i] * y[i];
  }
  shift = concordance ? shift / scale[0] : 0.0;

  JackknifeSpread spread;
  for (std::size_t i = 0; i < n && spread.ok; ++i) {
    const double inflate = size / rest;
    PairSums s;
    s.xx = all.xx - inflate * x[i] * x[i];
    s.yy = all.yy - inflate * y[i] * y[i];
    s.xy = all.xy - inflate * x[i] * y[i];
    // The update loses precision when one observation carries most of the spread.
    if (s.xx < 1e-4 * all.xx || s.yy < 1e-4 * all.yy) s = sums_without(x, y, i);
    if (concordance) {
      const double gap = shift + (y[i] - x[i]) / rest;
      spread.add(2.0 * s.xy / (s.xx + s.yy + rest * gap * gap));
    } else {
      spread.add(s.xx > 0.0 && s.yy > 0.0 ? s.xy / std::sqrt(s.xx * s.yy) : nan);
    }
  }
  return spread.se();
}

}  // namespace

// One standard error per pair of columns, from the rows where both are finite.
// [[Rcpp::export]]
arma::mat pair_jackknife_se_cpp(Rcpp::NumericMatrix data, const bool concordance) {
  const int p = data.ncol();
  const arma::mat X(data.begin(), data.nrow(), p, false, true);
  arma::mat out(p, p);
  out.fill(arma::datum::nan);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
  for (int j = 0; j < p - 1; ++j) {
    std::vector<double> x, y;
    x.reserve(X.n_rows);
    y.reserve(X.n_rows);
    for (int k = j + 1; k < p; ++k) {
      x.clear();
      y.clear();
      for (arma::uword i = 0; i < X.n_rows; ++i) {
        if (std::isfinite(X(i, j)) && std::isfinite(X(i, k))) {
          x.push_back(X(i, j));
          y.push_back(X(i, k));
        }
      }
      out(j, k) = pair_jackknife_se(x, y, concordance);
      out(k, j) = out(j, k);
    }
  }
  return out;
}

// Deleting one row changes the crossproduct by a rank one term, so each
// leave-one-out precision matrix follows from the full one.
// [[Rcpp::export]]
arma::mat partial_jackknife_se_cpp(Rcpp::NumericMatrix data) {
  const arma::uword n = data.nrow(), p = data.ncol();
  arma::mat out(p, p);
  out.fill(arma::datum::nan);
  // Partial correlations do not depend on the location or scale of a column.
  arma::mat X(data.begin(), n, p);
  for (arma::uword j = 0; j < p; ++j) {
    X.col(j) -= arma::mean(X.col(j));
    const double largest = arma::abs(X.col(j)).max();
    if (!(largest > 0.0)) return out;
    X.col(j) /= largest;
    X.col(j) /= arma::norm(X.col(j));
  }
  arma::mat precision;
  if (!arma::inv_sympd(precision, X.t() * X)) return out;

  const arma::mat projected = X * precision;
  const double inflate = static_cast<double>(n) / (n - 1.0);
  std::vector<JackknifeSpread> spread(p * p);
  arma::vec diagonal(p);
  for (arma::uword i = 0; i < n; ++i) {
    const double remaining = 1.0 - inflate * arma::dot(projected.row(i), X.row(i));
    // Without this row the covariance matrix is singular.
    if (remaining < 1e-10) return out;
    const double weight = inflate / remaining;
    for (arma::uword j = 0; j < p; ++j) {
      diagonal[j] = precision(j, j) + weight * projected(i, j) * projected(i, j);
    }
    for (arma::uword k = 1; k < p; ++k) {
      for (arma::uword j = 0; j < k; ++j) {
        const double entry = precision(j, k) + weight * projected(i, j) * projected(i, k);
        spread[j + k * p].add(-entry / std::sqrt(diagonal[j] * diagonal[k]));
      }
    }
  }
  for (arma::uword k = 1; k < p; ++k) {
    for (arma::uword j = 0; j < k; ++j) {
      out(j, k) = out(k, j) = spread[j + k * p].se();
    }
  }
  return out;
}
