// Thiago de Paula Oliveira
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <vector>
#include "matrixCorr_omp.h"
#include "rank_counts.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using matrixCorr_detail::rank_counts::RankedColumn;

namespace {

inline double na_nan() {
  return NA_REAL;
}

inline bool is_finite_d(const double x) {
  return std::isfinite(x);
}

void shuffle_slice(std::vector<int>& ord, const int first, const int last) {
  for (int i = last - 1; i > first; --i) {
    const double u = R::runif(0.0, 1.0);
    const int j = first + static_cast<int>(std::floor(u * static_cast<double>(i - first + 1)));
    std::swap(ord[static_cast<std::size_t>(i)], ord[static_cast<std::size_t>(j)]);
  }
}

// Shuffle the rows within each group of tied x ranks.
void shuffle_ties(std::vector<int>& ord, const std::vector<int>& x_rank) {
  const int n = static_cast<int>(ord.size());
  for (int start = 0, end; start < n; start = end) {
    end = start + 1;
    while (end < n && x_rank[ord[end]] == x_rank[ord[start]]) ++end;
    if (end - start > 1) shuffle_slice(ord, start, end);
  }
}

// Number of responses up to each response (le) and below it (lt).
struct ResponseRanks {
  std::vector<int> le, lt;
};

// The coefficient from the rows in the order of x.
double xi_from_order(const std::vector<int>& ord, const ResponseRanks& y) {
  const int n = static_cast<int>(ord.size());
  double denom_sum = 0.0;
  for (const int row : ord) {
    const double li = static_cast<double>(n) - y.lt[row];
    denom_sum += li * (static_cast<double>(n) - li);
  }
  if (!(denom_sum > 0.0) || !std::isfinite(denom_sum)) return na_nan();

  long long diff_sum = 0;
  for (int i = 0; i < n - 1; ++i) diff_sum += std::abs(y.le[ord[i + 1]] - y.le[ord[i]]);
  const double numerator = static_cast<double>(n) * static_cast<double>(diff_sum);
  const double denominator = 2.0 * denom_sum;
  return 1.0 - numerator / denominator;
}

double upper_bound_ratio(const double raw, const double upper) {
  if (!(upper > 0.0) || !std::isfinite(upper)) return na_nan();
  const double corrected = raw / upper;
  return corrected < -1.0 ? -1.0 : corrected;
}

// Coefficients for rows that two ranked columns share, from the sorts of the
// whole columns.
class XiPair {
 public:
  XiPair(const RankedColumn& x, const RankedColumn& y, const bool random)
      : x_(x), y_(y), random_(random) {
    const std::vector<int>& other = x.rank;
    n_ = x.complete ? static_cast<int>(y.order.size()) : 0;
    if (!x.complete) for (const int row : y.order) n_ += other[row] > 0;
  }

  int size() const { return n_; }

  double value(const bool correct) {
    const double raw = coefficient(x_, y_);
    if (!correct || !std::isfinite(raw)) return raw;
    return upper_bound_ratio(raw, coefficient(y_, y_));
  }

 private:
  const RankedColumn& x_;
  const RankedColumn& y_;
  const bool random_;
  int n_ = 0;
  std::vector<int> ord_;
  ResponseRanks ranks_;
  bool ranked_ = false, varies_ = false;

  double coefficient(const RankedColumn& x, const RankedColumn& y) {
    if (n_ < 2) return na_nan();
    if (!ranked_) rank_response();
    if (!varies_) return na_nan();  // before any random number is drawn
    const std::vector<int>& other = &x == &y ? x_.rank : y.rank;
    ord_.clear();
    ord_.reserve(n_);
    for (const int row : x.order) if (other[row]) ord_.push_back(row);
    if (random_ && x.tied) shuffle_ties(ord_, x.rank);
    return xi_from_order(ord_, ranks_);
  }

  void rank_response() {
    ranks_.le.resize(y_.rank.size());
    ranks_.lt.resize(y_.rank.size());
    ord_.clear();
    ord_.reserve(n_);
    for (const int row : y_.order) if (x_.rank[row]) ord_.push_back(row);
    for (int start = 0, end; start < n_; start = end) {
      end = start + 1;
      while (end < n_ && y_.rank[ord_[end]] == y_.rank[ord_[start]]) ++end;
      for (int k = start; k < end; ++k) {
        ranks_.le[ord_[k]] = end;
        ranks_.lt[ord_[k]] = start;
      }
    }
    ranked_ = true;
    varies_ = n_ > 0 && ranks_.le[ord_[0]] < n_;
  }
};

bool matrix_all_finite(const arma::mat& X) {
  const double* ptr = X.memptr();
  const arma::uword n_elem = X.n_elem;
  for (arma::uword i = 0; i < n_elem; ++i) {
    if (!is_finite_d(ptr[i])) return false;
  }
  return true;
}

std::vector<RankedColumn> rank_columns(const arma::mat& X, const int n_threads) {
  std::vector<RankedColumn> columns(X.n_cols);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads > 1)
#endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(X.n_cols); ++j)
    columns[j].prepare(X.colptr(j), static_cast<int>(X.n_rows), true);
  return columns;
}

// Complete columns without random tie breaking. The denominator depends on the
// response alone, so it is computed once per column.
arma::mat chatterjee_xi_matrix_prepared_cpp(const std::vector<RankedColumn>& columns,
                                            const bool correct,
                                            const int n_threads) {
  const arma::uword p = columns.size();
  const int n = static_cast<int>(columns[0].order.size());
  std::vector<std::vector<int>> le(p, std::vector<int>(n));
  std::vector<double> denom(p, 0.0);

  auto raw_value = [&](const arma::uword x, const arma::uword y) -> double {
    if (!(denom[y] > 0.0 && std::isfinite(denom[y]))) return na_nan();
    const int* order = columns[x].order.data();
    const int* ranks = le[y].data();
    long long diff_sum = 0;
    int last = ranks[order[0]];
    for (int i = 1; i < n; ++i) {
      const int next = ranks[order[i]];
      diff_sum += std::abs(next - last);
      last = next;
    }
    const double numerator = static_cast<double>(n) * static_cast<double>(diff_sum);
    return 1.0 - numerator / (2.0 * denom[y]);
  };

  for (arma::uword j = 0; j < p; ++j) {
    const RankedColumn& column = columns[j];
    std::vector<int> lt(n);
    for (int start = 0, end; start < n; start = end) {
      end = start + 1;
      while (end < n && column.rank[column.order[end]] == column.rank[column.order[start]]) ++end;
      for (int k = start; k < end; ++k) {
        le[j][column.order[k]] = end;
        lt[column.order[k]] = start;
      }
    }
    for (int i = 0; i < n; ++i) {
      const double li = static_cast<double>(n) - lt[i];
      denom[j] += li * (static_cast<double>(n) - li);
    }
  }
  std::vector<double> self(p, na_nan());
  if (correct) for (arma::uword j = 0; j < p; ++j) self[j] = raw_value(j, j);

  arma::mat out(p, p, arma::fill::none);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_threads) if(n_threads > 1)
#endif
  for (arma::sword ii = 0; ii < static_cast<arma::sword>(p); ++ii) {
    const arma::uword i = static_cast<arma::uword>(ii);
    for (arma::uword j = 0; j < p; ++j) {
      const double raw = raw_value(i, j);
      out(i, j) = correct && std::isfinite(raw) ? upper_bound_ratio(raw, self[j]) : raw;
    }
  }

  return out;
}

// Draws m of n rows without replacement by the first m steps of a shuffle. The
// steps are undone afterwards, so the next draw starts from the same order
// without writing all n rows again.
class RowSampler {
 public:
  RowSampler(const int n, const int m) : rows_(n), swaps_(m) {
    std::iota(rows_.begin(), rows_.end(), 0);
  }

  template <class Use>
  void draw(Use&& use) {
    const int n = static_cast<int>(rows_.size());
    const int m = static_cast<int>(swaps_.size());
    for (int i = 0; i < m; ++i) {
      const double u = R::runif(0.0, 1.0);
      const int j = i + static_cast<int>(std::floor(u * static_cast<double>(n - i)));
      std::swap(rows_[i], rows_[j]);
      swaps_[i] = j;
    }
    use(rows_.data());
    for (int i = m - 1; i >= 0; --i) std::swap(rows_[i], rows_[swaps_[i]]);
  }

 private:
  std::vector<int> rows_, swaps_;
};

// The coefficient of a small sample, given the ranks of its values in the data.
class XiSample {
 public:
  explicit XiSample(const int m) : x(m), y(m), key_(m), ord_(m) {
    ranks_.le.resize(m);
    ranks_.lt.resize(m);
  }

  std::vector<int> x, y;

  double value(const bool random, const bool correct) {
    const int m = static_cast<int>(x.size());
    sort_rows(y);
    if (y[ord_[0]] == y[ord_[m - 1]]) return na_nan();
    for (int start = 0, end; start < m; start = end) {
      end = start + 1;
      while (end < m && y[ord_[end]] == y[ord_[start]]) ++end;
      for (int k = start; k < end; ++k) {
        ranks_.le[ord_[k]] = end;
        ranks_.lt[ord_[k]] = start;
      }
    }
    sort_rows(x);
    if (random) shuffle_ties(ord_, x);
    const double raw = xi_from_order(ord_, ranks_);
    if (!correct || !std::isfinite(raw)) return raw;
    sort_rows(y);
    if (random) shuffle_ties(ord_, y);
    return upper_bound_ratio(raw, xi_from_order(ord_, ranks_));
  }

 private:
  std::vector<std::uint64_t> key_;
  std::vector<int> ord_;
  ResponseRanks ranks_;

  // Rows by rank, with tied rows in their present order.
  void sort_rows(const std::vector<int>& rank) {
    for (std::size_t i = 0; i < key_.size(); ++i)
      key_[i] = (static_cast<std::uint64_t>(rank[i]) << 32) | i;
    std::sort(key_.begin(), key_.end());
    for (std::size_t i = 0; i < key_.size(); ++i)
      ord_[i] = static_cast<int>(key_[i] & 0xffffffffu);
  }
};

double sample_sd(const std::vector<double>& x) {
  const int n = static_cast<int>(x.size());
  if (n < 2) return na_nan();
  double mean = 0.0;
  for (double v : x) mean += v;
  mean /= static_cast<double>(n);
  double ss = 0.0;
  for (double v : x) {
    const double d = v - mean;
    ss += d * d;
  }
  return std::sqrt(ss / static_cast<double>(n - 1));
}

double quantile_type7(std::vector<double> x, const double prob) {
  x.erase(std::remove_if(x.begin(), x.end(), [](double v) { return !std::isfinite(v); }), x.end());
  const int n = static_cast<int>(x.size());
  if (n == 0) return na_nan();
  if (n == 1) return x[0];
  std::sort(x.begin(), x.end());
  const double h = 1.0 + (static_cast<double>(n) - 1.0) * prob;
  const int lo = static_cast<int>(std::floor(h));
  const double frac = h - static_cast<double>(lo);
  if (lo <= 1) return x[0] + frac * (x[1] - x[0]);
  if (lo >= n) return x[static_cast<std::size_t>(n - 1)];
  const double x0 = x[static_cast<std::size_t>(lo - 1)];
  const double x1 = x[static_cast<std::size_t>(lo)];
  return x0 + frac * (x1 - x0);
}

int choose_m(const int n, const int user_m, const std::string& method) {
  if (n < 3) return NA_INTEGER;
  int m = user_m;
  if (m == NA_INTEGER || m <= 0) {
    if (method == "n_choose_m") {
      m = static_cast<int>(std::round(2.0 * std::sqrt(static_cast<double>(n))));
    } else {
      m = static_cast<int>(std::floor(std::sqrt(static_cast<double>(n))));
    }
  }
  if (m < 2) m = 2;
  if (m > n - 1) m = n - 1;
  return m;
}

void bootstrap_ci_pair(const std::vector<int>& x,
                       const std::vector<int>& y,
                       const double xi_n,
                       const double conf_level,
                       const std::string& method,
                       const int bootstrap_reps,
                       const int m,
                       const bool random,
                       const bool correct,
                       double& lwr,
                       double& upr,
                       double& se) {
  lwr = na_nan();
  upr = na_nan();
  se = na_nan();
  const int n = static_cast<int>(x.size());
  if (!std::isfinite(xi_n) || n < 3 || m < 2 || m >= n || bootstrap_reps < 2) return;

  RowSampler sampler(n, m);
  XiSample sample(m);
  std::vector<double> boot;
  boot.reserve(static_cast<std::size_t>(bootstrap_reps));

  for (int b = 0; b < bootstrap_reps; ++b) {
    sampler.draw([&](const int* rows) {
      for (int k = 0; k < m; ++k) {
        sample.x[k] = x[rows[k]];
        sample.y[k] = y[rows[k]];
      }
    });
    const double val = sample.value(random, correct);
    if (std::isfinite(val)) boot.push_back(val);
  }

  if (boot.size() < 2u) return;
  const double alpha = 1.0 - conf_level;
  const double upper = 1.0 - alpha / 2.0;
  const double z = upper < 1.0 ? R::qnorm(upper, 0.0, 1.0, 1, 0)
                               : R::qnorm(alpha / 2.0, 0.0, 1.0, 0, 0);

  if (method == "dette_kroll") {
    const double sd_boot = sample_sd(boot);
    if (!std::isfinite(sd_boot)) return;
    const double sigma_hat = std::sqrt(static_cast<double>(m)) * sd_boot;
    se = sigma_hat / std::sqrt(static_cast<double>(n));
    lwr = xi_n - z * se;
    upr = xi_n + z * se;
    return;
  }

  std::vector<double> tstar;
  tstar.reserve(boot.size());
  const double scale_m = std::sqrt(static_cast<double>(m));
  for (double val : boot) {
    tstar.push_back(scale_m * (val - xi_n));
  }
  const double q_hi = quantile_type7(tstar, 1.0 - alpha / 2.0);
  const double q_lo = quantile_type7(tstar, alpha / 2.0);
  if (!std::isfinite(q_hi) || !std::isfinite(q_lo)) return;

  // Finite m-out-of-n bootstrap samples can put both quantiles on the same
  // side of zero. Anchor the inversion at zero so the reported interval keeps
  // the observed estimate inside without truncating to the parameter range.
  const double q_hi_anchor = std::max(q_hi, 0.0);
  const double q_lo_anchor = std::min(q_lo, 0.0);
  const double scale_n = std::sqrt(static_cast<double>(n));
  lwr = xi_n - q_hi_anchor / scale_n;
  upr = xi_n - q_lo_anchor / scale_n;
  se = sample_sd(tstar) / scale_n;
}

void validate_options(const std::string& tie_method,
                      const std::string& bias_correction) {
  if (tie_method != "random" && tie_method != "first") {
    Rcpp::stop("tie_method must be 'random' or 'first'.");
  }
  if (bias_correction != "none" && bias_correction != "upper_bound") {
    Rcpp::stop("bias_correction must be 'none' or 'upper_bound'.");
  }
}

} // namespace

// [[Rcpp::export]]
double chatterjee_xi_vec_cpp(Rcpp::NumericVector x,
                             Rcpp::NumericVector y,
                             std::string tie_method = "random",
                             std::string bias_correction = "none") {
  validate_options(tie_method, bias_correction);
  if (x.size() != y.size()) Rcpp::stop("x and y must have the same length.");
  const int n = static_cast<int>(x.size());
  RankedColumn rx, ry;
  rx.prepare(REAL(x), n, true);
  ry.prepare(REAL(y), n, true);
  return XiPair(rx, ry, tie_method == "random").value(bias_correction == "upper_bound");
}

// [[Rcpp::export]]
arma::mat chatterjee_xi_matrix_cpp(const arma::mat& X,
                                   std::string tie_method = "random",
                                   std::string bias_correction = "none",
                                   int n_threads = 1) {
  validate_options(tie_method, bias_correction);
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (n < 2u || p < 2u) Rcpp::stop("Need >= 2 rows and >= 2 columns.");

  const bool random = tie_method == "random";
  const bool correct = bias_correction == "upper_bound";
  const std::vector<RankedColumn> columns = rank_columns(X, n_threads);
  const bool tied = std::any_of(columns.begin(), columns.end(),
                                [](const RankedColumn& c) { return c.tied; });
  if (matrix_all_finite(X) && !(random && tied)) {
    return chatterjee_xi_matrix_prepared_cpp(columns, correct, n_threads);
  }

  arma::mat out(p, p, arma::fill::none);
  // Random tie breaking draws from R, which only the main thread may do.
  const bool can_parallel = !random && n_threads > 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_threads) if(can_parallel)
#endif
  for (arma::sword i = 0; i < static_cast<arma::sword>(p); ++i)
    for (arma::uword j = 0; j < p; ++j)
      out(i, j) = XiPair(columns[i], columns[j], random).value(correct);
  return out;
}

// [[Rcpp::export]]
Rcpp::List chatterjee_xi_matrix_pairwise_cpp(SEXP X_,
                                             bool return_ci = false,
                                             double conf_level = 0.95,
                                             std::string ci_method = "auto",
                                             int bootstrap_reps = 999,
                                             Rcpp::Nullable<Rcpp::IntegerVector> m = R_NilValue,
                                             int large_sample_cutoff = 1000,
                                             std::string tie_method = "random",
                                             std::string bias_correction = "none",
                                             int n_threads = 1) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_)) Rcpp::stop("Numeric double matrix required.");
  validate_options(tie_method, bias_correction);
  if (ci_method != "auto" && ci_method != "dette_kroll" && ci_method != "n_choose_m") {
    Rcpp::stop("ci_method must be 'auto', 'dette_kroll', or 'n_choose_m'.");
  }
  if (return_ci && !(conf_level > 0.0 && conf_level < 1.0)) {
    Rcpp::stop("conf_level must be in (0,1).");
  }
  if (return_ci && bootstrap_reps < 2) {
    Rcpp::stop("bootstrap_reps must be >= 2 when return_ci is TRUE.");
  }

  const arma::uword n = static_cast<arma::uword>(Rf_nrows(X_));
  const arma::uword p = static_cast<arma::uword>(Rf_ncols(X_));
  if (n < 2u || p < 2u) Rcpp::stop("Need >= 2 rows and >= 2 columns.");
  arma::mat X(REAL(X_), n, p, false, true);

  int user_m = NA_INTEGER;
  if (m.isNotNull()) {
    Rcpp::IntegerVector mv(m);
    if (mv.size() > 0) user_m = mv[0];
  }

  arma::mat est(p, p, arma::fill::none);
  est.fill(arma::datum::nan);
  arma::Mat<int> n_complete(p, p, arma::fill::zeros);
  arma::mat lwr(p, p, arma::fill::none);
  arma::mat upr(p, p, arma::fill::none);
  arma::mat se(p, p, arma::fill::none);
  arma::Mat<int> m_mat(p, p, arma::fill::zeros);
  Rcpp::CharacterMatrix method_mat(p, p);
  lwr.fill(arma::datum::nan);
  upr.fill(arma::datum::nan);
  se.fill(arma::datum::nan);

  const bool random = tie_method == "random";
  const bool correct = bias_correction == "upper_bound";
  const std::vector<RankedColumn> columns = rank_columns(X, n_threads);

  const bool can_parallel = !return_ci && tie_method == "first" && n_threads > 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_threads) if(can_parallel)
#endif
  for (arma::sword ii = 0; ii < static_cast<arma::sword>(p); ++ii) {
    const arma::uword i = static_cast<arma::uword>(ii);
    for (arma::uword j = 0; j < p; ++j) {
      XiPair pair(columns[i], columns[j], random);
      const int nc = pair.size();
      n_complete(i, j) = nc;
      if (nc < 2) continue;

      const double val = pair.value(correct);
      est(i, j) = val;

      if (return_ci) {
        std::string method_use = ci_method;
        if (method_use == "auto") {
          method_use = (nc > large_sample_cutoff) ? "n_choose_m" : "dette_kroll";
        }
        const int mi = choose_m(nc, user_m, method_use);
        m_mat(i, j) = mi;
        method_mat(i, j) = method_use;
        std::vector<int> xr, yr;
        xr.reserve(static_cast<std::size_t>(nc));
        yr.reserve(static_cast<std::size_t>(nc));
        for (arma::uword row = 0; row < n; ++row) {
          if (!columns[i].rank[row] || !columns[j].rank[row]) continue;
          xr.push_back(columns[i].rank[row]);
          yr.push_back(columns[j].rank[row]);
        }
        double lo = na_nan();
        double hi = na_nan();
        double sei = na_nan();
        bootstrap_ci_pair(
          xr, yr, val, conf_level, method_use, bootstrap_reps, mi,
          random, correct, lo, hi, sei
        );
        lwr(i, j) = lo;
        upr(i, j) = hi;
        se(i, j) = sei;
      }
    }
  }

  Rcpp::List out = Rcpp::List::create(
    Rcpp::_["est"] = est,
    Rcpp::_["n_complete"] = n_complete
  );
  if (return_ci) {
    out["lwr"] = lwr;
    out["upr"] = upr;
    out["conf_level"] = conf_level;
    out["ci_method"] = method_mat;
    out["se"] = se;
    out["m"] = m_mat;
    out["bootstrap_reps"] = bootstrap_reps;
  }
  return out;
}
