// Jackknife standard errors on the Fisher z scale for correlation matrices.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include "bootstrap_bca.h"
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

// A pair of columns centred and scaled so that squares neither overflow nor
// underflow, with the sums over all observations.
struct ScaledPair {
  std::vector<double> x, y;
  PairSums all;
  double shift = 0.0;  // scaled mean difference, used by concordance
  bool concordance = false;
  bool ok = false;
};

// A column centred on its own mean, with its largest absolute value.
struct CentredColumn {
  std::vector<double> values;
  double largest = 0.0;
};

CentredColumn centre_column(std::vector<double> x) {
  CentredColumn out;
  // A second pass removes the rounding of the first mean, which matters when
  // the mean is large relative to the spread. The leave-one-out downdate
  // assumes the columns sum to zero.
  for (int pass = 0; pass < 2; ++pass) {
    double mean = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) mean += (x[i] - mean) / static_cast<double>(i + 1u);
    for (double& value : x) value -= mean;
  }
  for (const double value : x) out.largest = std::max(out.largest, std::fabs(value));
  out.values = std::move(x);
  return out;
}

// The mean difference comes from the differences of each pair of readings,
// which are exact when the two columns share a large offset; the difference
// of the two rounded means is not.
double mean_gap(const double* x, const double* y, const std::size_t n) {
  double gap = 0.0;
  for (std::size_t i = 0; i < n; ++i) gap += ((x[i] - y[i]) - gap) / static_cast<double>(i + 1u);
  double refine = 0.0;
  for (std::size_t i = 0; i < n; ++i) refine += ((x[i] - y[i]) - gap - refine) / static_cast<double>(i + 1u);
  return gap + refine;
}

// `gap` is the mean difference and is used by concordance only.
ScaledPair scale_centred(const CentredColumn& x, const CentredColumn& y, const double gap,
                         const bool concordance) {
  ScaledPair out;
  out.concordance = concordance;
  const std::size_t n = x.values.size();
  double scale_x = x.largest, scale_y = y.largest;
  // Concordance depends on both scales and on the mean difference.
  if (concordance) scale_x = scale_y = std::max(scale_x, scale_y);
  if (!(scale_x > 0.0) || !(scale_y > 0.0)) return out;
  out.x.resize(n);
  out.y.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    out.x[i] = x.values[i] / scale_x;
    out.y[i] = y.values[i] / scale_y;
    out.all.xx += out.x[i] * out.x[i];
    out.all.yy += out.y[i] * out.y[i];
    out.all.xy += out.x[i] * out.y[i];
  }
  out.shift = concordance ? gap / scale_x : 0.0;
  out.ok = true;
  return out;
}

ScaledPair scale_pair(std::vector<double> x, std::vector<double> y, const bool concordance) {
  const double gap = concordance ? mean_gap(x.data(), y.data(), x.size()) : 0.0;
  return scale_centred(centre_column(std::move(x)), centre_column(std::move(y)), gap, concordance);
}

double pair_coefficient(const PairSums& s, const double gap, const double count,
                        const bool concordance) {
  if (concordance) return 2.0 * s.xy / (s.xx + s.yy + count * gap * gap);
  return s.xx > 0.0 && s.yy > 0.0 ? s.xy / std::sqrt(s.xx * s.yy)
                                  : std::numeric_limits<double>::quiet_NaN();
}

// Coefficient of the whole sample, from the scaled columns.
double pair_estimate(const ScaledPair& pair) {
  return pair_coefficient(pair.all, pair.shift, static_cast<double>(pair.x.size()),
                          pair.concordance);
}

// The coefficient without each observation in turn. Removing one observation
// is a rank one downdate of the sums.
void pair_leave_one_out(const ScaledPair& pair, std::vector<double>& out) {
  const std::size_t n = pair.x.size();
  const double size = static_cast<double>(n);
  const double rest = size - 1.0;
  const double inflate = size / rest;
  const std::vector<double>& x = pair.x;
  const std::vector<double>& y = pair.y;
  out.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    PairSums s;
    s.xx = pair.all.xx - inflate * x[i] * x[i];
    s.yy = pair.all.yy - inflate * y[i] * y[i];
    s.xy = pair.all.xy - inflate * x[i] * y[i];
    // The update loses precision when one observation carries most of the spread.
    if (s.xx < 1e-4 * pair.all.xx || s.yy < 1e-4 * pair.all.yy) s = sums_without(x, y, i);
    const double gap = pair.shift + (y[i] - x[i]) / rest;
    out[i] = pair_coefficient(s, gap, rest, pair.concordance);
  }
}

// The coefficient of one bootstrap sample, given by row indices.
double pair_resample(const ScaledPair& pair, const std::vector<std::size_t>& rows) {
  const double count = static_cast<double>(rows.size());
  double mean_x = 0.0, mean_y = 0.0;
  for (const std::size_t i : rows) {
    mean_x += pair.x[i];
    mean_y += pair.y[i];
  }
  mean_x /= count;
  mean_y /= count;
  PairSums s;
  for (const std::size_t i : rows) {
    const double dx = pair.x[i] - mean_x;
    const double dy = pair.y[i] - mean_y;
    s.xx += dx * dx;
    s.yy += dy * dy;
    s.xy += dx * dy;
  }
  return pair_coefficient(s, pair.shift + mean_x - mean_y, count, pair.concordance);
}

double pair_jackknife_se(const ScaledPair& pair) {
  if (!pair.ok) return std::numeric_limits<double>::quiet_NaN();
  std::vector<double> without;
  pair_leave_one_out(pair, without);
  JackknifeSpread spread;
  for (std::size_t i = 0; i < without.size() && spread.ok; ++i) spread.add(without[i]);
  return spread.se();
}

// Collects the rows where both columns are finite.
void finite_pair(const arma::mat& X, const int j, const int k,
                 std::vector<double>& x, std::vector<double>& y) {
  x.clear();
  y.clear();
  for (arma::uword i = 0; i < X.n_rows; ++i) {
    if (std::isfinite(X(i, j)) && std::isfinite(X(i, k))) {
      x.push_back(X(i, j));
      y.push_back(X(i, k));
    }
  }
}

// Jackknife standard errors for pairs of columns. Columns of complete data are
// centred once and shared by their pairs; otherwise each pair is centred on
// the rows where both of its columns are finite.
class PairJackknife {
public:
  // `used` marks the columns that occur in a pair.
  PairJackknife(const arma::mat& X, const bool concordance, const std::vector<char>& used)
    : X_(X), concordance_(concordance), complete_(X.n_rows > 3u && X.is_finite()) {
    if (!complete_) return;
    columns_.resize(X.n_cols);
    for (arma::uword j = 0; j < X.n_cols; ++j) {
      if (used[j]) columns_[j] = centre_column(std::vector<double>(X.begin_col(j), X.end_col(j)));
    }
  }

  // `x` and `y` are buffers that belong to the calling thread.
  double operator()(const int j, const int k, std::vector<double>& x,
                    std::vector<double>& y) const {
    if (complete_) {
      const double gap = concordance_ ? mean_gap(X_.colptr(j), X_.colptr(k), X_.n_rows) : 0.0;
      return pair_jackknife_se(scale_centred(columns_[j], columns_[k], gap, concordance_));
    }
    finite_pair(X_, j, k, x, y);
    if (x.size() <= 3u) return std::numeric_limits<double>::quiet_NaN();
    return pair_jackknife_se(scale_pair(std::move(x), std::move(y), concordance_));
  }

private:
  const arma::mat& X_;
  const bool concordance_;
  const bool complete_;
  std::vector<CentredColumn> columns_;
};

namespace bca = matrixCorr_detail::bca;

// Percentile or BCa interval for one pair. Each pair draws from its own
// stream, so the result does not depend on the thread count or on the other
// columns.
bca::Interval pair_bootstrap_interval(std::vector<double>& x, std::vector<double>& y,
                                      const bool concordance, const bool accelerated,
                                      const int n_boot, const double conf_level,
                                      const std::uint64_t stream,
                                      std::vector<double>* replicates_out = nullptr,
                                      std::vector<double>* jackknife_out = nullptr,
                                      double* estimate_out = nullptr,
                                      std::vector<int>* rows_out = nullptr) {
  bca::Interval out;
  const std::size_t n = x.size();
  if (n <= 3u) {
    out.status = bca::kEstimateUndefined;
    return out;
  }
  const ScaledPair pair = scale_pair(std::move(x), std::move(y), concordance);
  if (!pair.ok) {
    out.status = bca::kEstimateUndefined;
    return out;
  }
  const double estimate = pair_estimate(pair);
  bca::IndexSampler sampler(stream);
  std::vector<std::size_t> rows(n);
  std::vector<double> replicates(static_cast<std::size_t>(n_boot));
  for (int b = 0; b < n_boot; ++b) {
    for (std::size_t i = 0; i < n; ++i) rows[i] = static_cast<std::size_t>(sampler(n));
    if (rows_out != nullptr) rows_out->insert(rows_out->end(), rows.begin(), rows.end());
    replicates[static_cast<std::size_t>(b)] = pair_resample(pair, rows);
  }
  if (replicates_out != nullptr) *replicates_out = replicates;
  if (estimate_out != nullptr) *estimate_out = estimate;
  if (!accelerated) return bca::percentile_interval(replicates, conf_level);
  std::vector<double> without;
  pair_leave_one_out(pair, without);
  if (jackknife_out != nullptr) *jackknife_out = without;
  return bca::bca_interval(estimate, replicates, without, conf_level);
}

// Seed of the stream of pair (j, k). Mixing the seed and each index in turn
// keeps the streams apart for any seed and any number of columns, up to a
// collision of 64 bit hashes.
std::uint64_t pair_stream(const int seed, const int j, const int k) {
  std::uint64_t state = bca::splitmix64(static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed)));
  state = bca::splitmix64(state ^ static_cast<std::uint64_t>(static_cast<std::uint32_t>(j)));
  return bca::splitmix64(state ^ static_cast<std::uint64_t>(static_cast<std::uint32_t>(k)));
}

}  // namespace

// One standard error per pair of columns, from the rows where both are finite.
// [[Rcpp::export]]
arma::mat pair_jackknife_se_cpp(Rcpp::NumericMatrix data, const bool concordance) {
  const int p = data.ncol();
  const arma::mat X(data.begin(), data.nrow(), p, false, true);
  arma::mat out(p, p);
  out.fill(arma::datum::nan);
  const PairJackknife standard_error(X, concordance, std::vector<char>(p, 1));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
  for (int j = 0; j < p - 1; ++j) {
    std::vector<double> x, y;
    for (int k = j + 1; k < p; ++k) {
      out(j, k) = standard_error(j, k, x, y);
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
    // Two passes, so the columns sum to zero even when a mean is large
    // relative to the spread; the rank one downdate relies on it.
    X.col(j) -= arma::mean(X.col(j));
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

// Bootstrap intervals for every pair of columns, from the rows where both are
// finite. `accelerated` selects BCa over percentile limits.
// [[Rcpp::export]]
Rcpp::List pair_bootstrap_ci_cpp(Rcpp::NumericMatrix data, const bool concordance,
                                 const bool accelerated, const int n_boot,
                                 const double conf_level, const int seed) {
  const int p = data.ncol();
  const arma::mat X(data.begin(), data.nrow(), p, false, true);
  arma::mat lower(p, p), upper(p, p), z0(p, p), acceleration(p, p);
  lower.fill(arma::datum::nan);
  upper.fill(arma::datum::nan);
  z0.fill(arma::datum::nan);
  acceleration.fill(arma::datum::nan);
  arma::imat valid(p, p, arma::fill::zeros), status(p, p, arma::fill::zeros);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
  for (int j = 0; j < p - 1; ++j) {
    std::vector<double> x, y;
    x.reserve(X.n_rows);
    y.reserve(X.n_rows);
    for (int k = j + 1; k < p; ++k) {
      finite_pair(X, j, k, x, y);
      const bca::Interval fit = pair_bootstrap_interval(
        x, y, concordance, accelerated, n_boot, conf_level, pair_stream(seed, j, k));
      lower(j, k) = lower(k, j) = fit.lower;
      upper(j, k) = upper(k, j) = fit.upper;
      z0(j, k) = z0(k, j) = fit.bias_correction;
      acceleration(j, k) = acceleration(k, j) = fit.acceleration;
      valid(j, k) = valid(k, j) = fit.n_valid;
      status(j, k) = status(k, j) = fit.status;
    }
  }
  return Rcpp::List::create(
    Rcpp::Named("lwr") = lower, Rcpp::Named("upr") = upper,
    Rcpp::Named("bias_correction") = z0, Rcpp::Named("acceleration") = acceleration,
    Rcpp::Named("n_boot_valid") = valid, Rcpp::Named("status") = status);
}

// Intervals for listed pairs of columns, from the rows where both are finite.
// `j` and `k` hold 0-based columns with j < k, so each pair draws from the same
// stream as in pair_bootstrap_ci_cpp. `type` is 0 for jackknife standard
// errors, 1 for percentile and 2 for BCa limits. Each pair writes only its own
// entry, so the result does not depend on the thread count.
// [[Rcpp::export]]
Rcpp::List pair_list_ci_cpp(Rcpp::NumericMatrix data, Rcpp::IntegerVector j,
                            Rcpp::IntegerVector k, const bool concordance, const int type,
                            const int n_boot, const double conf_level, const int seed,
                            const int n_threads = 1) {
  const int p = data.ncol();
  const R_xlen_t m = j.size();
  if (k.size() != m) Rcpp::stop("`j` and `k` must have the same length.");
  for (R_xlen_t t = 0; t < m; ++t) {
    if (j[t] < 0 || k[t] <= j[t] || k[t] >= p) Rcpp::stop("Pair indices must satisfy 0 <= j < k < p.");
  }
  const arma::mat X(data.begin(), data.nrow(), p, false, true);
  const int* jj = j.begin();
  const int* kk = k.begin();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> se(type == 0 ? m : 0, nan);
  std::vector<double> lower(type == 0 ? 0 : m, nan), upper(type == 0 ? 0 : m, nan);
  std::vector<double> z0(type == 2 ? m : 0, nan), acceleration(type == 2 ? m : 0, nan);
  std::vector<int> valid(type == 0 ? 0 : m, 0), status(type == 0 ? 0 : m, 0);
  std::unique_ptr<const PairJackknife> standard_error;
  if (type == 0) {
    std::vector<char> used(p, 0);
    for (R_xlen_t t = 0; t < m; ++t) used[jj[t]] = used[kk[t]] = 1;
    standard_error.reset(new PairJackknife(X, concordance, used));
  }
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads > 0 ? n_threads : 1)
#endif
  {
    std::vector<double> x, y;
    x.reserve(X.n_rows);
    y.reserve(X.n_rows);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (R_xlen_t t = 0; t < m; ++t) {
      if (type == 0) {
        se[t] = (*standard_error)(jj[t], kk[t], x, y);
        continue;
      }
      finite_pair(X, jj[t], kk[t], x, y);
      const bca::Interval fit = pair_bootstrap_interval(
        x, y, concordance, type == 2, n_boot, conf_level, pair_stream(seed, jj[t], kk[t]));
      lower[t] = fit.lower;
      upper[t] = fit.upper;
      valid[t] = fit.n_valid;
      status[t] = fit.status;
      if (type == 2) {
        z0[t] = fit.bias_correction;
        acceleration[t] = fit.acceleration;
      }
    }
  }
  if (type == 0) return Rcpp::List::create(Rcpp::Named("se") = se);
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("lwr") = lower, Rcpp::Named("upr") = upper,
    Rcpp::Named("n_boot_valid") = valid, Rcpp::Named("status") = status);
  if (type == 2) {
    out["bias_correction"] = z0;
    out["acceleration"] = acceleration;
  }
  return out;
}

// The inputs of one pair's interval, for checks against a reference.
// [[Rcpp::export]]
Rcpp::List pair_bootstrap_parts_cpp(Rcpp::NumericVector x_, Rcpp::NumericVector y_,
                                    const bool concordance, const int n_boot,
                                    const double conf_level, const int seed,
                                    const int j = 0, const int k = 1) {
  std::vector<double> x(x_.begin(), x_.end()), y(y_.begin(), y_.end());
  std::vector<double> replicates, jackknife;
  std::vector<int> rows;
  double estimate = NA_REAL;
  const bca::Interval fit = pair_bootstrap_interval(
    x, y, concordance, true, n_boot, conf_level, pair_stream(seed, j, k),
    &replicates, &jackknife, &estimate, &rows);
  for (int& row : rows) ++row;
  return Rcpp::List::create(
    Rcpp::Named("estimate") = estimate, Rcpp::Named("replicates") = replicates,
    Rcpp::Named("jackknife") = jackknife, Rcpp::Named("lwr") = fit.lower,
    Rcpp::Named("upr") = fit.upper, Rcpp::Named("bias_correction") = fit.bias_correction,
    Rcpp::Named("acceleration") = fit.acceleration, Rcpp::Named("status") = fit.status,
    Rcpp::Named("rows") = rows);
}

// The percentile and BCa calculations on given inputs, for checks of each
// way an interval can be undefined.
// [[Rcpp::export]]
Rcpp::List bca_interval_cpp(const double estimate, Rcpp::NumericVector replicates_,
                            Rcpp::NumericVector jackknife_, const double conf_level,
                            const bool accelerated = true) {
  std::vector<double> replicates(replicates_.begin(), replicates_.end());
  const std::vector<double> jackknife(jackknife_.begin(), jackknife_.end());
  const bca::Interval fit = accelerated
    ? bca::bca_interval(estimate, replicates, jackknife, conf_level)
    : bca::percentile_interval(replicates, conf_level);
  return Rcpp::List::create(
    Rcpp::Named("lwr") = fit.lower, Rcpp::Named("upr") = fit.upper,
    Rcpp::Named("bias_correction") = fit.bias_correction,
    Rcpp::Named("acceleration") = fit.acceleration,
    Rcpp::Named("levels") = Rcpp::NumericVector::create(fit.level_lower, fit.level_upper),
    Rcpp::Named("n_valid") = fit.n_valid, Rcpp::Named("status") = fit.status);
}
