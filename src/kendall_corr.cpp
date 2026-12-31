// kendall_corr.cpp
// Thiago de Paula Oliveira
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <string>
#include <vector>
#include "matrixCorr_detail.h"
#include "matrixCorr_omp.h"
#include "rank_counts.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using matrixCorr_detail::order_stats::tau_two_vectors_fast;
using matrixCorr_detail::rank_counts::RankCounter;
using matrixCorr_detail::rank_counts::RankedColumn;
using matrixCorr_detail::rank_counts::RankedPair;

namespace {

// Buffers that one worker reuses across column pairs.
struct KendallWorker {
  RankedPair pair;
  RankCounter counter;
  std::vector<int> concordant, discordant;
  arma::vec pseudo, offset;

  double tau() {
    if (!pair.x_untied || !pair.y_untied) return NA_REAL;
    return score() / std::sqrt(double(pair.x_untied) * double(pair.y_untied));
  }

  // Concordant minus discordant pairs of rows.
  long long score() {
    const int n = pair.n;
    const int* yr = pair.yr.data();
    return counter.visit(pair.y_levels + 1, n, !pair.tied, [&](auto counts) {
      if (!pair.tied) {
        long long smaller = 0;
        for (int k = 0; k < n; ++k) {
          smaller += counts.less(yr[k]);
          counts.insert(yr[k]);
        }
        return 2 * smaller - 1LL * n * (n - 1) / 2;
      }
      long long total = 0;
      for (int first = 0, end; first < n; first = end) {
        end = pair.group_end(first);
        // Only earlier x groups are counted. The second count includes the rows
        // tied on y, so first minus that count is the number of larger rows.
        for (int k = first; k < end; ++k)
          total += 1LL * counts.less(yr[k]) + counts.less(yr[k] + 1) - first;
        for (int k = first; k < end; ++k) counts.insert(yr[k]);
      }
      return total;
    });
  }

  // Numbers of rows concordant and discordant with each row of the pair.
  void count_rows() {
    const int n = pair.n;
    const int* yr = pair.yr.data();
    concordant.assign(n, 0);
    discordant.assign(n, 0);
    // Rows with a smaller x, then rows with a larger x.
    counter.visit(pair.y_levels + 1, n, !pair.tied, [&](auto counts) {
      for (int first = 0, end; first < n; first = end) {
        end = pair.group_end(first);
        for (int k = first; k < end; ++k) {
          concordant[k] += counts.less(yr[k]);
          discordant[k] += first - counts.less(yr[k] + 1);
        }
        for (int k = first; k < end; ++k) counts.insert(yr[k]);
      }
    });
    counter.visit(pair.y_levels + 1, n, !pair.tied, [&](auto counts) {
      for (int end = n, first; end > 0; end = first) {
        first = end - 1;
        while (first > 0 && pair.xr[first - 1] == pair.xr[end - 1]) --first;
        for (int k = first; k < end; ++k) {
          concordant[k] += n - end - counts.less(yr[k] + 1);
          discordant[k] += counts.less(yr[k]);
        }
        for (int k = first; k < end; ++k) counts.insert(yr[k]);
      }
    });
  }
};

inline double clamp_tau(double x) {
  if (!std::isfinite(x)) return NA_REAL;
  if (x > 1.0) return 1.0;
  if (x < -1.0) return -1.0;
  return x;
}

inline double bounded_atanh(double x) {
  constexpr double eps = 1e-15;
  const double xc = std::min(1.0 - eps, std::max(-1.0 + eps, x));
  return std::atanh(xc);
}

template <class Func>
double bisect_root(Func&& g, double lo, double hi,
                   double f_lo, double f_hi,
                   const double tol = 1e-10,
                   const int max_iter = 200) {
  if (std::abs(f_lo) <= tol) return lo;
  if (std::abs(f_hi) <= tol) return hi;

  double left = lo;
  double right = hi;
  double f_left = f_lo;

  for (int iter = 0; iter < max_iter; ++iter) {
    const double mid = 0.5 * (left + right);
    const double f_mid = g(mid);
    if (!std::isfinite(f_mid) || std::abs(f_mid) <= tol ||
        0.5 * (right - left) <= tol) {
      return mid;
    }
    if ((f_left <= 0.0 && f_mid <= 0.0) || (f_left >= 0.0 && f_mid >= 0.0)) {
      left = mid;
      f_left = f_mid;
    } else {
      right = mid;
    }
  }

  return 0.5 * (left + right);
}

inline bool kendall_fieller_ci_core(const double tau,
                                    const int n,
                                    const double crit,
                                    double& lwr,
                                    double& upr) {
  lwr = NA_REAL;
  upr = NA_REAL;
  if (!std::isfinite(tau) || n <= 4) return false;

  const double z = bounded_atanh(tau);
  const double se = std::sqrt(0.437 / (static_cast<double>(n) - 4.0));

  lwr = clamp_tau(std::tanh(z - crit * se));
  upr = clamp_tau(std::tanh(z + crit * se));
  return std::isfinite(lwr) && std::isfinite(upr);
}

struct KendallBBCell {
  int xr = 0;
  int yr = 0;
  int count = 0;
  double pi_c = 0.0;
  double pi_d = 0.0;
};

inline bool kendall_brown_benedetti_ci_core(KendallWorker& worker,
                                            const double crit,
                                            double& tau,
                                            double& lwr,
                                            double& upr) {
  lwr = NA_REAL;
  upr = NA_REAL;
  tau = NA_REAL;

  RankedPair& pair = worker.pair;
  const int n = pair.n;

  // The sums over cells run in the order of the x rank, then the y rank.
  // Levels missing from the overlap have a zero count and add nothing.
  for (int first = 0, end; first < n; first = end) {
    end = pair.group_end(first);
    std::sort(pair.yr.begin() + first, pair.yr.begin() + end);
  }
  worker.count_rows();

  std::vector<KendallBBCell> cells;
  cells.reserve(n);
  std::vector<double> row_counts(static_cast<std::size_t>(pair.xr[n - 1]) + 1, 0.0);
  std::vector<double> col_counts(static_cast<std::size_t>(pair.y_levels) + 1, 0.0);
  for (int k = 0, end; k < n; k = end) {
    end = k + 1;
    while (end < n && pair.xr[end] == pair.xr[k] && pair.yr[end] == pair.yr[k]) ++end;
    KendallBBCell cell;
    cell.xr = pair.xr[k];
    cell.yr = pair.yr[k];
    cell.count = end - k;
    cell.pi_c = worker.concordant[k];
    cell.pi_d = worker.discordant[k];
    cells.push_back(cell);
    row_counts[cell.xr] += cell.count;
    col_counts[cell.yr] += cell.count;
  }

  double C = 0.0;
  double D = 0.0;
  for (const auto& cell : cells) {
    C += cell.pi_c * static_cast<double>(cell.count);
    D += cell.pi_d * static_cast<double>(cell.count);
  }
  C *= 0.5;
  D *= 0.5;

  const double nd = static_cast<double>(n);
  const double n0 = nd * (nd - 1.0) / 2.0;
  double n1 = 0.0;
  double n2 = 0.0;
  double rowsum_sq = 0.0;
  double colsum_sq = 0.0;
  for (double rc : row_counts) {
    n1 += rc * (rc - 1.0) / 2.0;
    const double p = rc / nd;
    rowsum_sq += p * p;
  }
  for (double cc : col_counts) {
    n2 += cc * (cc - 1.0) / 2.0;
    const double p = cc / nd;
    colsum_sq += p * p;
  }

  const double den_tau = std::sqrt((n0 - n1) * (n0 - n2));
  if (!(den_tau > 0.0)) return false;
  tau = clamp_tau((C - D) / den_tau);
  if (!std::isfinite(tau)) return false;

  const double delta1 = std::sqrt(std::max(0.0, 1.0 - rowsum_sq));
  const double delta2 = std::sqrt(std::max(0.0, 1.0 - colsum_sq));
  if (!(delta1 > 0.0) || !(delta2 > 0.0)) return false;

  const double Pdiff = 2.0 * (C - D) / (nd * nd);
  double sum_pi_tauphi = 0.0;
  double sum_pi_tauphi2 = 0.0;
  for (const auto& cell : cells) {
    const double pi = static_cast<double>(cell.count) / nd;
    const double rowprob = row_counts[static_cast<std::size_t>(cell.xr)] / nd;
    const double colprob = col_counts[static_cast<std::size_t>(cell.yr)] / nd;
    const double pdiff = (cell.pi_c - cell.pi_d) / nd;
    // Each margin enters with the ratio of its partner's delta to its own, so
    // the variance does not depend on the order of the two variables.
    const double tauphi =
      2.0 * pdiff * delta1 * delta2 +
      Pdiff * rowprob * delta2 / delta1 +
      Pdiff * colprob * delta1 / delta2;
    sum_pi_tauphi += pi * tauphi;
    sum_pi_tauphi2 += pi * tauphi * tauphi;
  }

  double sigma2 =
    (sum_pi_tauphi2 - sum_pi_tauphi * sum_pi_tauphi) /
    std::pow(delta1 * delta2, 4.0) / nd;
  if (sigma2 < std::numeric_limits<double>::epsilon() * 10.0) sigma2 = 0.0;
  if (!(sigma2 >= 0.0) || !std::isfinite(sigma2)) return false;

  const double half_width = crit * std::sqrt(sigma2);
  lwr = clamp_tau(std::max(tau - half_width, -1.0));
  upr = clamp_tau(std::min(tau + half_width, 1.0));
  return std::isfinite(lwr) && std::isfinite(upr);
}

inline bool kendall_ifel_pseudo_obs(KendallWorker& worker, double& tau_hat) {
  RankedPair& pair = worker.pair;
  const int n = pair.n;
  if (n < 3) return false;

  worker.count_rows();
  pair.count_y_ties();
  double s_total = 0.0;
  for (int k = 0; k < n; ++k) s_total += worker.concordant[k] - worker.discordant[k];
  s_total *= 0.5;  // each pair of rows was counted from both sides
  const double a_total = static_cast<double>(pair.x_untied);
  const double b_total = static_cast<double>(pair.y_untied);

  if (!(a_total > 0.0) || !(b_total > 0.0)) return false;

  tau_hat = s_total / std::sqrt(a_total * b_total);
  tau_hat = clamp_tau(tau_hat);
  if (!std::isfinite(tau_hat)) return false;

  const double n0 = 0.5 * static_cast<double>(n) * static_cast<double>(n - 1u);
  const double s_bar = s_total / n0;
  const double a_bar = a_total / n0;
  const double b_bar = b_total / n0;
  if (!(a_bar > 0.0) || !(b_bar > 0.0)) return false;

  const double den = std::sqrt(a_bar * b_bar);
  const double inv_nm1 = 1.0 / static_cast<double>(n - 1);

  // The likelihood sums run in the order of the data.
  pair.find_places();
  arma::vec& w = worker.pseudo;
  w.set_size(n);
  for (int first = 0, end; first < n; first = end) {
    end = pair.group_end(first);
    for (int k = first; k < end; ++k) {
      const double s_i = (worker.concordant[k] - worker.discordant[k]) * inv_nm1;
      const double a_i = (n - (end - first)) * inv_nm1;
      const double b_i = (n - pair.y_ties[pair.yr[k]]) * inv_nm1;
      const double psi_i = 2.0 * (
        (s_i - s_bar) / den -
          0.5 * tau_hat * ((a_i - a_bar) / a_bar + (b_i - b_bar) / b_bar)
      );
      w[pair.place[pair.row[k]]] = tau_hat + psi_i;
    }
  }

  return true;
}

inline bool kendall_el_ratio_stat(const arma::vec& w,
                                  const double theta,
                                  arma::vec& v,
                                  double& stat) {
  constexpr double tol = 1e-12;
  constexpr double domain_eps = 1e-12;

  stat = std::numeric_limits<double>::infinity();
  if (w.n_elem == 0u || !std::isfinite(theta)) return false;

  v = w - theta;
  const double vmax = v.max();
  const double vmin = v.min();

  if (std::max(std::abs(vmax), std::abs(vmin)) <= tol) {
    stat = 0.0;
    return true;
  }

  if (!(vmin < 0.0 && vmax > 0.0)) return false;

  double lo = -std::numeric_limits<double>::infinity();
  double hi = std::numeric_limits<double>::infinity();
  for (arma::uword i = 0; i < v.n_elem; ++i) {
    const double vi = v[i];
    if (vi > 0.0) {
      lo = std::max(lo, -1.0 / vi);
    } else if (vi < 0.0) {
      hi = std::min(hi, -1.0 / vi);
    }
  }
  lo += domain_eps;
  hi -= domain_eps;
  if (!(lo < hi) || !std::isfinite(lo) || !std::isfinite(hi)) return false;

  const auto g = [&](double lambda) -> double {
    double acc = 0.0;
    for (arma::uword i = 0; i < v.n_elem; ++i) {
      const double den = 1.0 + lambda * v[i];
      if (!(den > 0.0) || !std::isfinite(den)) {
        return (lambda > 0.0)
          ? std::numeric_limits<double>::infinity()
          : -std::numeric_limits<double>::infinity();
      }
      acc += v[i] / den;
    }
    return acc;
  };

  const double g0 = arma::accu(v);
  double lambda = 0.0;
  if (std::abs(g0) > tol) {
    const double g_lo = g(lo);
    const double g_hi = g(hi);
    if (!std::isfinite(g_lo) || !std::isfinite(g_hi) || g_lo <= 0.0 || g_hi >= 0.0) {
      return false;
    }
    lambda = bisect_root(g, lo, hi, g_lo, g_hi);
  }

  double llr = 0.0;
  for (arma::uword i = 0; i < v.n_elem; ++i) {
    const double den = 1.0 + lambda * v[i];
    if (!(den > 0.0) || !std::isfinite(den)) return false;
    llr += 2.0 * std::log(den);
  }
  stat = llr;
  return std::isfinite(stat);
}

inline bool kendall_ifel_ci_core(KendallWorker& worker,
                                 const double crit,
                                 double& lwr,
                                 double& upr) {
  constexpr double theta_eps = 1e-10;

  lwr = NA_REAL;
  upr = NA_REAL;

  double tau_hat = NA_REAL;
  if (!kendall_ifel_pseudo_obs(worker, tau_hat)) return false;
  const arma::vec& w = worker.pseudo;

  const double spread = arma::mean(arma::square(w - tau_hat));
  if (!std::isfinite(spread)) return false;
  if (spread <= 1e-14) {
    lwr = tau_hat;
    upr = tau_hat;
    return true;
  }

  const auto f = [&](double theta) -> double {
    double stat = 0.0;
    if (!kendall_el_ratio_stat(w, theta, worker.offset, stat)) {
      return std::numeric_limits<double>::infinity();
    }
    return stat - crit;
  };

  const double w_min = w.min();
  const double w_max = w.max();
  const double left_edge = std::max(-1.0, w_min);
  const double right_edge = std::min(1.0, w_max);

  if (tau_hat <= left_edge + theta_eps) {
    lwr = left_edge;
  } else {
    const double left_start = std::min(tau_hat, left_edge + theta_eps);
    const double f_left = f(left_start);
    const double f_tau = f(tau_hat);
    if (!std::isfinite(f_left) || f_left > 0.0) {
      lwr = bisect_root(f, left_start, tau_hat, f_left, f_tau);
    } else {
      lwr = left_edge;
    }
  }

  if (tau_hat >= right_edge - theta_eps) {
    upr = right_edge;
  } else {
    const double right_start = std::max(tau_hat, right_edge - theta_eps);
    const double f_tau = f(tau_hat);
    const double f_right = f(right_start);
    if (!std::isfinite(f_right) || f_right > 0.0) {
      upr = bisect_root(f, tau_hat, right_start, f_tau, f_right);
    } else {
      upr = right_edge;
    }
  }

  lwr = clamp_tau(lwr);
  upr = clamp_tau(upr);
  return std::isfinite(lwr) && std::isfinite(upr);
}

} // namespace

// ---------------------------- Matrix version ---------------------------------
// [[Rcpp::export]]
Rcpp::NumericMatrix kendall_matrix_cpp(Rcpp::NumericMatrix mat){
  const int n = mat.nrow();
  const int p = mat.ncol();

  const double* mat_ptr = mat.begin();

  // --- Scalar fast path (p == 2): raw doubles, no discretisation
  if (p == 2) {
    const double* x = &mat(0, 0);
    const double* y = &mat(0, 1);
    const double tau = tau_two_vectors_fast(x, y, n);
    Rcpp::NumericMatrix out(2, 2);
    out(0,0) = out(1,1) = 1.0;
    out(0,1) = out(1,0) = tau;
    return out;
  }

  Rcpp::NumericMatrix out(p, p);
  for (int j = 0; j < p; ++j) out(j,j) = 1.0;
  if (p < 2) return out;
  std::vector<RankedColumn> columns(p);
  const int workers = std::min(p - 1, omp_get_max_threads());
  double* result = out.begin();
#if defined(_OPENMP)
#pragma omp parallel num_threads(workers) if(workers > 1)
#endif
  {
#if defined(_OPENMP)
#pragma omp for schedule(static)
#endif
    for (int j = 0; j < p; ++j)
      columns[j].prepare(mat_ptr + static_cast<std::size_t>(j) * n, n, false);

    KendallWorker worker;
#if defined(_OPENMP)
#pragma omp for schedule(dynamic, 1)
#endif
    for (int i = 0; i < p - 1; ++i) {
      worker.pair.set_first(columns[i]);
      for (int j = i + 1; j < p; ++j) {
        worker.pair.set_second(columns[j]);
        const double tau = worker.tau();
        result[static_cast<std::size_t>(i) * p + j] = tau;
        result[static_cast<std::size_t>(j) * p + i] = tau;
      }
    }
  }
  return out;
}

// ---------------------------- Two-vector wrapper ------------------------------
// [[Rcpp::export]]
double kendall_tau2_cpp(Rcpp::NumericVector x, Rcpp::NumericVector y) {
  const R_xlen_t n = x.size();
  if (n != y.size() || n < 2) return NA_REAL;
  const double* px = x.begin();
  const double* py = y.begin();
  return matrixCorr_detail::order_stats::tau_two_vectors_fast(px, py, static_cast<int>(n));
}


// [[Rcpp::export]]
double kendall_tau2_from_mat_cpp(Rcpp::NumericMatrix mat) {
  if (mat.ncol() != 2 || mat.nrow() < 2) return NA_REAL;
  const int n = mat.nrow();
  const double* x = &mat(0, 0);
  const double* y = &mat(0, 1);
  return matrixCorr_detail::order_stats::tau_two_vectors_fast(x, y, n);
}

// [[Rcpp::export]]
Rcpp::List kendall_matrix_pairwise_cpp(SEXP X_,
                                       const bool return_ci = false,
                                       const double conf_level = 0.95,
                                       const std::string ci_method = "fieller") {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");
  if (return_ci && !(conf_level > 0.0 && conf_level < 1.0))
    Rcpp::stop("conf_level must be in (0,1).");
  if (return_ci &&
      ci_method != "fieller" &&
      ci_method != "if_el" &&
      ci_method != "brown_benedetti")
    Rcpp::stop("ci_method must be one of 'fieller', 'if_el', or 'brown_benedetti'.");

  const arma::uword n = static_cast<arma::uword>(Rf_nrows(X_));
  const arma::uword p = static_cast<arma::uword>(Rf_ncols(X_));
  if (n < 2 || p < 2) Rcpp::stop("Need >= 2 rows and >= 2 columns.");

  arma::mat X(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);

  arma::mat est(p, p, arma::fill::none);
  est.fill(arma::datum::nan);
  arma::Mat<int> n_complete(p, p, arma::fill::zeros);

  arma::mat lwr;
  arma::mat upr;
  if (return_ci) {
    lwr.set_size(p, p);
    upr.set_size(p, p);
    lwr.fill(arma::datum::nan);
    upr.fill(arma::datum::nan);
  }

  // Quantiles are computed once here, because OpenMP workers must not call R.
  const double el_crit = R::qchisq(conf_level, 1.0, 1, 0);
  const double upper = 1.0 - 0.5 * (1.0 - conf_level);
  const double z_crit = upper < 1.0 ? R::qnorm(upper, 0.0, 1.0, 1, 0)
                                    : R::qnorm(0.5 * (1.0 - conf_level), 0.0, 1.0, 0, 0);
  std::vector<RankedColumn> columns(p);
#ifdef _OPENMP
#pragma omp parallel if(p >= 4u && omp_get_max_threads() > 1)
#endif
  {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j)
      columns[j].prepare(X.colptr(j), static_cast<int>(n), true);

    KendallWorker worker;
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
      const arma::uword uj = static_cast<arma::uword>(j);
      worker.pair.set_first(columns[uj]);
      for (arma::uword k = uj + 1u; k < p; ++k) {
        if (std::min(columns[uj].order.size(), columns[k].order.size()) < 2u) continue;
        worker.pair.set_second(columns[k]);
        const int overlap = worker.pair.n;
        n_complete(uj, k) = n_complete(k, uj) = overlap;
        if (overlap < 2) continue;

        const double tau = worker.tau();
        est(uj, k) = est(k, uj) = tau;
        if (!return_ci || !std::isfinite(tau)) continue;

        double lo = arma::datum::nan;
        double hi = arma::datum::nan;
        bool ok = false;
        if (ci_method == "fieller") {
          ok = kendall_fieller_ci_core(tau, overlap, z_crit, lo, hi);
        } else if (ci_method == "brown_benedetti") {
          double tau_bb = arma::datum::nan;
          ok = kendall_brown_benedetti_ci_core(worker, z_crit, tau_bb, lo, hi);
          if (ok && std::isfinite(tau_bb)) est(uj, k) = est(k, uj) = tau_bb;
        } else {
          ok = kendall_ifel_ci_core(worker, el_crit, lo, hi);
        }
        if (ok) {
          lwr(uj, k) = lwr(k, uj) = lo;
          upr(uj, k) = upr(k, uj) = hi;
        }
      }
    }
  }

  for (arma::uword j = 0; j < p; ++j) {
    const std::size_t used = columns[j].order.size();
    n_complete(j, j) = static_cast<int>(used);
    est(j, j) = (used >= 2u) ? 1.0 : arma::datum::nan;
    if (return_ci) {
      lwr(j, j) = arma::datum::nan;
      upr(j, j) = arma::datum::nan;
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
    out["ci_method"] = ci_method;
  }
  return out;
}
