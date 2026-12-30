// Thiago de Paula Oliveira
#include <RcppArmadillo.h>
#include <limits>
#include <cmath>
#include <vector>
#include "correlation_math.h"
#include "matrixCorr_detail.h"
#include "rank_counts.h"
#include "threshold_triplets.h"
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using matrixCorr_detail::ranking::safe_inv_stddev;
using matrixCorr_detail::ranking::rank_vector;
using matrixCorr::correlation_math::clamp_corr_na;
using matrixCorr_detail::rank_counts::RankCounter;
using matrixCorr_detail::rank_counts::RankedColumn;
using matrixCorr_detail::rank_counts::RankedPair;

namespace {

// Correlation from the raw sums of squares and products of average ranks.
inline double rank_correlation(const double n_d, const double sum_xx,
                               const double sum_yy, const double sum_xy) {
  const double mean_rank = 0.5 * (n_d + 1.0);
  const double adj = n_d * mean_rank * mean_rank;
  const double sxx = sum_xx - adj;
  const double syy = sum_yy - adj;
  const double sxy = sum_xy - adj;
  if (!(sxx > 0.0) || !(syy > 0.0)) return arma::datum::nan;
  return clamp_corr_na(sxy / std::sqrt(sxx * syy));
}

inline double pearson_from_ranks(const arma::vec& rx, const arma::vec& ry) {
  const arma::uword n = rx.n_elem;
  if (n != ry.n_elem || n < 2u) return arma::datum::nan;

  const double* rx_ptr = rx.memptr();
  const double* ry_ptr = ry.memptr();

  double sum_xx = 0.0;
  double sum_yy = 0.0;
  double sum_xy = 0.0;
  for (arma::uword i = 0u; i < n; ++i) {
    const double vx = rx_ptr[i];
    const double vy = ry_ptr[i];
    sum_xx += vx * vx;
    sum_yy += vy * vy;
    sum_xy += vx * vy;
  }

  return rank_correlation(static_cast<double>(n), sum_xx, sum_yy, sum_xy);
}

// Buffers that one worker reuses across column pairs.
struct SpearmanWorker {
  RankedPair pair;
  RankCounter counter;
  std::vector<long long> x2, y2;  // doubled average ranks, whole numbers
  std::vector<long long> y_below, joint;
  arma::vec rx, ry, pseudo, squares;

  // Average ranks of the shared rows, from the sorts of the whole columns.
  double rho() {
    const int n = pair.n;
    x2.resize(n);
    y2.resize(n);
    for (int first = 0, end; first < n; first = end) {
      end = pair.group_end(first);
      std::fill(x2.begin() + first, x2.begin() + end, 1LL * first + end + 1);
    }
    pair.count_y_ties();
    y_below.resize(pair.y_ties.size());
    long long below = 0;
    for (std::size_t r = 0; r < pair.y_ties.size(); ++r) {
      y_below[r] = 2 * below + pair.y_ties[r] + 1;
      below += pair.y_ties[r];
    }
    for (int k = 0; k < n; ++k) y2[k] = y_below[pair.yr[k]];

    pair.find_places();
    rx.set_size(n);
    ry.set_size(n);
    for (int k = 0; k < n; ++k) {
      const int at = pair.place[pair.row[k]];
      rx[at] = 0.5 * x2[k];
      ry[at] = 0.5 * y2[k];
    }
    return pearson_from_ranks(rx, ry);
  }

  // Jackknife pseudo-values of rho(). Leaving out row i lowers each larger rank
  // by one and each tied rank by a half, so the sums change by whole numbers of
  // quarters. They are updated exactly, without ranking the rows again.
  bool pseudo_values(const double u) {
    const int n = pair.n;
    const int m = n - 1;

    // f(i) is twice the number of rows above row i on y plus the ties, among the
    // rows inserted so far. Before and after row i's own x group is inserted,
    // f adds up to the sum over the other rows of the two reductions of the
    // doubled ranks, plus one for row i itself.
    joint.assign(n, -1);
    counter.visit(pair.y_levels + 1, n, !pair.tied, [&](auto counts) {
      const int* yr = pair.yr.data();
      auto add_f = [&](int k, int inserted) {
        joint[k] += 2LL * inserted - counts.less(yr[k] + 1) - counts.less(yr[k]);
      };
      for (int end = n, first; end > 0; end = first) {
        first = end - 1;
        while (first > 0 && pair.xr[first - 1] == pair.xr[end - 1]) --first;
        for (int k = first; k < end; ++k) add_f(k, n - end);
        for (int k = first; k < end; ++k) counts.insert(yr[k]);
        for (int k = first; k < end; ++k) add_f(k, n - first);
      }
    });

    // y_below[r] becomes the sum of the x ranks at y ranks up to r.
    std::fill(y_below.begin(), y_below.end(), 0);
    long long total = 0, sum_xy = 0, x_ties = 0, y_ties = 0;
    for (int k = 0; k < n; ++k) {
      y_below[pair.yr[k]] += x2[k];
      total += x2[k];
      sum_xy += x2[k] * y2[k];
    }
    for (std::size_t r = 1; r < y_below.size(); ++r) y_below[r] += y_below[r - 1];
    for (const long long t : pair.y_ties) y_ties += t * t * t - t;
    for (int first = 0, end; first < n; first = end) {
      end = pair.group_end(first);
      const long long t = end - first;
      x_ties += t * t * t - t;
    }

    // Sum of squared doubled ranks of m rows with the given tie correction.
    auto square_sum = [m](long long ties) {
      return (2LL * m * (m + 1LL) * (2LL * m + 1LL) - ties) / 3;
    };

    pseudo.set_size(n);
    long long y_seen = 0;
    for (int first = 0, end; first < n; first = end) {
      end = pair.group_end(first);
      const long long tx = end - first;
      long long y_group = 0;
      for (int k = first; k < end; ++k) y_group += y2[k];
      y_seen += y_group;
      const double sum_xx = 0.25 * square_sum(x_ties - 3 * tx * (tx - 1));
      for (int k = first; k < end; ++k) {
        const int r = pair.yr[k];
        const long long ty = pair.y_ties[r];
        const long long x_group = y_below[r] - y_below[r - 1];
        const long long y_change = 2 * (total - y_seen) + y_group - y2[k];
        const long long x_change = 2 * (total - y_below[r]) + x_group - x2[k];
        const double sum_yy = 0.25 * square_sum(y_ties - 3 * ty * (ty - 1));
        const double cross = 0.25 *
          (sum_xy - x2[k] * y2[k] - y_change - x_change + joint[k]);
        const double u_drop = m < 2 ? arma::datum::nan
          : rank_correlation(static_cast<double>(m), sum_xx, sum_yy, cross);
        if (!std::isfinite(u_drop)) return false;
        pseudo[pair.place[pair.row[k]]] = static_cast<double>(n) * u -
          static_cast<double>(m) * u_drop;
      }
    }
    return true;
  }
};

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

inline bool spearman_jel_ci_core(SpearmanWorker& worker,
                                 const double u,
                                 const double crit,
                                 double& lwr,
                                 double& upr) {
  const int n = worker.pair.n;
  lwr = arma::datum::nan;
  upr = arma::datum::nan;
  if (!std::isfinite(u) || n < 3) return false;
  if (!worker.pseudo_values(u)) return false;
  const arma::vec& pseudo = worker.pseudo;
  arma::vec& squares = worker.squares;

  const double pseudo_var = arma::mean(arma::square(pseudo - u));
  if (!std::isfinite(pseudo_var)) return false;
  if (pseudo_var <= 1e-14) {
    lwr = u;
    upr = u;
    return true;
  }

  const auto g = [&](double theta) -> double {
    squares = arma::square(pseudo - theta);
    const double s = arma::mean(squares);
    const double num = static_cast<double>(n) * (u - theta) * (u - theta);
    if (!(s > 0.0)) {
      return (num <= 1e-18) ? -crit : std::numeric_limits<double>::infinity();
    }
    return num / s - crit;
  };

  if (u <= -1.0) {
    lwr = u;
  } else {
    const double g_lo = g(-1.0);
    const double g_u = g(u);
    if (!std::isfinite(g_lo) || g_lo <= 0.0) {
      lwr = -1.0;
    } else if (std::isfinite(g_u) && g_u <= 0.0) {
      lwr = bisect_root(g, -1.0, u, g_lo, g_u);
    } else {
      lwr = u;
    }
  }

  if (u >= 1.0) {
    upr = u;
  } else {
    const double g_hi = g(1.0);
    const double g_u = g(u);
    if (!std::isfinite(g_hi) || g_hi <= 0.0) {
      upr = 1.0;
    } else if (std::isfinite(g_u) && g_u <= 0.0) {
      upr = bisect_root(g, u, 1.0, g_u, g_hi);
    } else {
      upr = u;
    }
  }

  lwr = clamp_corr_na(lwr);
  upr = clamp_corr_na(upr);
  return std::isfinite(lwr) && std::isfinite(upr);
}

} // namespace

// [[Rcpp::export]]
arma::mat spearman_matrix_cpp(SEXP X_) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");

  const arma::uword n = static_cast<arma::uword>(Rf_nrows(X_));
  const arma::uword p = static_cast<arma::uword>(Rf_ncols(X_));
  if (n < 2 || p < 2) Rcpp::stop("Need >= 2 rows and >= 2 columns.");

  arma::mat X(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);

  arma::mat R(n, p);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (p >= 4u && omp_get_max_threads() > 1)
#endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
    const arma::uword uj = static_cast<arma::uword>(j);
    arma::vec out_col(R.colptr(uj), n, false, true);
    rank_vector(X.col(uj), out_col);
  }

  arma::mat RtR(p, p);
#if defined(ARMA_USE_BLAS)
  {
    RtR.zeros();
    const arma::blas_int N = static_cast<arma::blas_int>(p);
    const arma::blas_int K = static_cast<arma::blas_int>(n);
    const double alpha = 1.0, beta = 0.0;
    const char uplo  = 'U';
    const char trans = 'T';
    arma::blas::syrk<double>(&uplo, &trans, &N, &K,
                             &alpha, R.memptr(), &K,
                             &beta,  RtR.memptr(), &N);
    matrixCorr_detail::linalg::copy_upper_to_lower_inplace(RtR);
  }
#else
  RtR = R.t() * R;
#endif

  const double mu = 0.5 * (static_cast<double>(n) + 1.0);
  RtR -= static_cast<double>(n) * mu * mu;

  arma::vec s2 = RtR.diag() / static_cast<double>(n - 1);
  s2 = arma::clamp(s2, 0.0, std::numeric_limits<double>::infinity());
  arma::vec s  = arma::sqrt(s2);

  RtR /= static_cast<double>(n - 1);
  arma::vec inv_s = safe_inv_stddev(s);
  RtR.each_row() %= inv_s.t();
  RtR.each_col() %= inv_s;

  RtR.diag().ones();
  arma::uvec zero = arma::find(s == 0.0);
  for (arma::uword k = 0; k < zero.n_elem; ++k) {
    const arma::uword j = zero[k];
    RtR.row(j).fill(arma::datum::nan);
    RtR.col(j).fill(arma::datum::nan);
    RtR(j, j) = arma::datum::nan;
  }

  return RtR;
}

// [[Rcpp::export]]
Rcpp::List spearman_matrix_pairwise_cpp(SEXP X_,
                                        const bool return_ci = false,
                                        const double conf_level = 0.95) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");
  if (return_ci && !(conf_level > 0.0 && conf_level < 1.0))
    Rcpp::stop("conf_level must be in (0,1).");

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

  // Computed once here, because OpenMP workers must not call into R.
  const double el_crit = R::qchisq(conf_level, 1.0, 1, 0);
  std::vector<RankedColumn> columns(p);
#ifdef _OPENMP
#pragma omp parallel if (p >= 4u && omp_get_max_threads() > 1)
#endif
  {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j)
      columns[j].prepare(X.colptr(j), static_cast<int>(n), true);

    SpearmanWorker worker;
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

        const double rho = worker.rho();
        est(uj, k) = est(k, uj) = rho;
        if (!return_ci || !std::isfinite(rho)) continue;

        double lo = arma::datum::nan;
        double hi = arma::datum::nan;
        if (spearman_jel_ci_core(worker, rho, el_crit, lo, hi)) {
          lwr(uj, k) = lwr(k, uj) = lo;
          upr(uj, k) = upr(k, uj) = hi;
        }
      }
    }
  }

  for (arma::uword j = 0; j < p; ++j) {
    const RankedColumn& column = columns[j];
    n_complete(j, j) = static_cast<int>(column.order.size());
    if (column.order.size() < 2u) {
      est.row(j).fill(arma::datum::nan);
      est.col(j).fill(arma::datum::nan);
      if (return_ci) {
        lwr.row(j).fill(arma::datum::nan);
        lwr.col(j).fill(arma::datum::nan);
        upr.row(j).fill(arma::datum::nan);
        upr.col(j).fill(arma::datum::nan);
      }
      continue;
    }
    est(j, j) = (column.levels > 1) ? 1.0 : arma::datum::nan;
  }

  Rcpp::List out = Rcpp::List::create(
    Rcpp::_["est"] = est,
    Rcpp::_["n_complete"] = n_complete
  );
  if (return_ci) {
    out["lwr"] = lwr;
    out["upr"] = upr;
    out["conf_level"] = conf_level;
  }
  return out;
}

// Jackknife empirical likelihood limits for listed pairs of complete data, as
// spearman_matrix_pairwise_cpp computes them. `j` and `k` are 0-based columns.
// Each pair writes only its own entry, so the result does not depend on the
// thread count.
// [[Rcpp::export]]
Rcpp::List spearman_pair_ci_cpp(Rcpp::NumericMatrix data, Rcpp::IntegerVector j,
                                Rcpp::IntegerVector k, const double conf_level,
                                const int n_threads = 1) {
  const int p = data.ncol();
  const arma::uword n = static_cast<arma::uword>(data.nrow());
  const R_xlen_t m = j.size();
  if (k.size() != m) Rcpp::stop("`j` and `k` must have the same length.");
  for (R_xlen_t t = 0; t < m; ++t) {
    if (j[t] < 0 || j[t] >= p || k[t] < 0 || k[t] >= p) Rcpp::stop("Pair indices out of range.");
  }
  const arma::mat X(data.begin(), n, p, false, true);
  const int* jj = j.begin();
  const int* kk = k.begin();
  std::vector<double> lwr(m, arma::datum::nan), upr(m, arma::datum::nan);
  std::vector<unsigned char> used(p, 0u);
  for (R_xlen_t t = 0; t < m; ++t) used[jj[t]] = used[kk[t]] = 1u;
  std::vector<RankedColumn> columns(p);
  // Computed once here, because OpenMP workers must not call into R.
  const double el_crit = R::qchisq(conf_level, 1.0, 1, 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads > 0 ? n_threads : 1)
#endif
  {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int c = 0; c < p; ++c)
      if (used[c]) columns[c].prepare(X.colptr(c), static_cast<int>(n), false);

    SpearmanWorker worker;
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (R_xlen_t t = 0; t < m; ++t) {
      worker.pair.set_first(columns[jj[t]]);
      worker.pair.set_second(columns[kk[t]]);
      const double rho = worker.rho();
      if (!std::isfinite(rho)) continue;
      double lo = arma::datum::nan, hi = arma::datum::nan;
      if (spearman_jel_ci_core(worker, rho, el_crit, lo, hi)) {
        lwr[t] = lo;
        upr[t] = hi;
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("lwr") = lwr, Rcpp::Named("upr") = upr);
}

// Complete-data Spearman upper-triplet kernel for thresholded outputs.
// [[Rcpp::export]]
Rcpp::List spearman_threshold_triplets_cpp(SEXP X_,
                                           const double threshold = 0.0,
                                           const bool diag = true,
                                           const int block_size = 256,
                                           const int n_threads = 1) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");
  if (!(threshold >= 0.0) || !std::isfinite(threshold))
    Rcpp::stop("threshold must be finite and >= 0.");
  if (block_size < 1)
    Rcpp::stop("block_size must be >= 1.");

  const arma::uword n = static_cast<arma::uword>(Rf_nrows(X_));
  const arma::uword p = static_cast<arma::uword>(Rf_ncols(X_));
  if (n < 2 || p < 2) Rcpp::stop("Need >= 2 rows and >= 2 columns.");

  arma::mat X(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);
  const double mean_rank = 0.5 * (static_cast<double>(n) + 1.0);

  arma::mat Z(n, p, arma::fill::zeros);
  std::vector<unsigned char> valid(static_cast<std::size_t>(p), 0u);

  for (arma::uword j = 0; j < p; ++j) {
    arma::vec rj = rank_vector(X.col(j));
    rj -= mean_rank;
    const double ss = arma::dot(rj, rj);
    if (ss > 0.0 && std::isfinite(ss)) {
      Z.col(j) = rj / std::sqrt(ss);
      valid[static_cast<std::size_t>(j)] = 1u;
    }
  }

  const auto trip = matrixCorr_detail::threshold_triplets::collect_upper_triplets(
    static_cast<std::size_t>(p),
    static_cast<std::size_t>(block_size),
    diag,
    threshold,
    [&](std::size_t j0, std::size_t j1, std::size_t k0, std::size_t k1) -> arma::mat {
      arma::mat blk = Z.cols(static_cast<arma::uword>(j0), static_cast<arma::uword>(j1 - 1u)).t() *
        Z.cols(static_cast<arma::uword>(k0), static_cast<arma::uword>(k1 - 1u));

      for (std::size_t r = 0u; r < (j1 - j0); ++r) {
        const std::size_t gj = j0 + r;
        for (std::size_t c = 0u; c < (k1 - k0); ++c) {
          const std::size_t gk = k0 + c;
          double val = NA_REAL;
          if (valid[gj] && valid[gk]) {
            if (gj == gk) {
              val = 1.0;
            } else {
              val = clamp_corr_na(blk(
                static_cast<arma::uword>(r),
                static_cast<arma::uword>(c)
              ));
            }
          }
          blk(static_cast<arma::uword>(r), static_cast<arma::uword>(c)) = val;
        }
      }
      return blk;
    },
    n_threads
  );

  return matrixCorr_detail::threshold_triplets::as_list(trip);
}
