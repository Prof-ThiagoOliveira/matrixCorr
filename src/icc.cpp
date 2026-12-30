// Thiago de Paula Oliveira
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]
#include <RcppArmadillo.h>
#include "centered_crossproducts.h"
#include "symmetric_crossprod.h"
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

constexpr int ICC_FORM_1 = 0;
constexpr int ICC_FORM_2 = 1;
constexpr int ICC_FORM_3 = 2;

inline double icc_upper_f(double alpha, double df1, double df2) {
  const double upper = 1.0 - alpha / 2.0;
  return upper < 1.0 ? R::qf(upper, df1, df2, 1, 0)
                     : R::qf(alpha / 2.0, df1, df2, 0, 0);
}

inline bool is_positive_finite(const double x) {
  return std::isfinite(x) && x > 0.0;
}

// Work in common binary units only when quadratic moments risk leaving
// normal floating-point range. Missing observations are left untouched.
int icc_scale(const arma::mat& X, arma::mat& scaled) {
  const double magnitude =
    matrixCorr_detail::centered_crossproducts::largest_finite_magnitude(X.memptr(), X.n_elem);
  if (magnitude == 0.0 || (magnitude >= 1e-120 && magnitude <= 1e120)) return 0;

  const int exponent = std::ilogb(magnitude);
  scaled = X;
  scaled.transform([exponent](double value) { return std::ldexp(value, -exponent); });
  return exponent;
}

// Algebraic form of the Satterthwaite numerator that does not cancel
// to round-off when between-subject variation is zero or very small.
double icc_agreement_df(double msr, double msc, double mse, double n,
                        double k, double single) {
  const double f_rater = msc / mse;
  const double contrast = k * single * f_rater;
  const double offset = n * (1.0 + (k - 1.0) * single) - k * single;
  const double denom = msr + (k - 1.0) * mse + k * (msc - mse) / n;
  const double subject_term = (msr / denom) * ((n - 1.0) * k + k * f_rater);
  const double norm = std::hypot(std::sqrt(n - 1.0) * contrast, offset);
  const double ratio = subject_term / norm;
  return (k - 1.0) * (n - 1.0) * ratio * ratio;
}

struct PairMoments {
  int n = 0;
  double origin_x = 0.0, origin_y = 0.0;
  double sum_x = 0.0, sum_y = 0.0;
  bool varied_x = false, varied_y = false;
  double ss_sum = 0.0, ss_diff = 0.0;

  void add(double x, double y) {
    if (n++ == 0) {
      origin_x = x;
      origin_y = y;
    }
    x -= origin_x;
    y -= origin_y;
    sum_x += x;
    sum_y += y;
    varied_x |= x != 0.0;
    varied_y |= y != 0.0;
    const double plus = x + y, minus = x - y;
    ss_sum += plus * plus;
    ss_diff += minus * minus;
  }
};

inline PairMoments compute_overlap_moments(const arma::uvec& idx_j,
                                            const arma::uvec& idx_k,
                                            const double* x, const double* y) {
  PairMoments out;
  arma::uword ia = 0u, ib = 0u;
  while (ia < idx_j.n_elem && ib < idx_k.n_elem) {
    const arma::uword a = idx_j[ia], b = idx_k[ib];
    if (a == b) {
      out.add(x[a], y[b]);
      ++ia;
      ++ib;
    } else if (a < b) {
      ++ia;
    } else {
      ++ib;
    }
  }
  return out;
}

// The average-measure transformation has a pole at -1/(k-1).
inline double average_icc(double single, double k) {
  const double denom = 1.0 + (k - 1.0) * single;
  return is_positive_finite(denom) ? k * single / denom : NA_REAL;
}

inline bool icc_pair_from_anova(const int n,
                                const double ssr,
                                const double sse,
                                const double ssc,
                                const int form_code,
                                const bool average_unit,
                                const bool return_ci,
                                const double conf_level,
                                double& estimate,
                                double& lwr,
                                double& upr) {
  estimate = NA_REAL;
  lwr = NA_REAL;
  upr = NA_REAL;
  const double n_d = static_cast<double>(n);
  const double df_subject = static_cast<double>(n - 1);
  const double df_error = static_cast<double>(n - 1);
  const double df_within = static_cast<double>(n);
  if (!(df_subject > 0.0) || !(df_error > 0.0) || !(df_within > 0.0)) return false;

  const double msr = ssr / df_subject;
  const double msc = ssc;
  const double mse = sse / df_error;
  const double msw = (ssc + sse) / df_within;
  const double k = 2.0;

  double single_est = NA_REAL;
  if (form_code == ICC_FORM_1) {
    const double denom = msr + (k - 1.0) * msw;
    if (!is_positive_finite(denom)) return false;
    single_est = (msr - msw) / denom;
  } else if (form_code == ICC_FORM_2) {
    const double denom = msr + (k - 1.0) * mse + k * (msc - mse) / n_d;
    if (!is_positive_finite(denom)) return false;
    single_est = (msr - mse) / denom;
  } else {
    const double denom = msr + (k - 1.0) * mse;
    if (!is_positive_finite(denom)) return false;
    single_est = (msr - mse) / denom;
  }

  estimate = average_unit
    ? average_icc(single_est, k)
    : single_est;

  if (!std::isfinite(estimate)) estimate = NA_REAL;
  if (!return_ci || !std::isfinite(estimate)) return true;

  const double alpha = 1.0 - conf_level;
  if (!(alpha > 0.0 && alpha < 1.0)) return true;

  if (form_code == ICC_FORM_1) {
    if (!is_positive_finite(msw)) return true;
    const double F = msr / msw;
    if (!std::isfinite(F) || F < 0.0) return true;
    const double F_lo = F / icc_upper_f(alpha, df_subject, static_cast<double>(n));
    const double F_hi = F * icc_upper_f(alpha, static_cast<double>(n), df_subject);
    if (!std::isfinite(F_lo) || !std::isfinite(F_hi)) return true;
    lwr = (F_lo - 1.0) / (F_lo + (k - 1.0));
    upr = (F_hi - 1.0) / (F_hi + (k - 1.0));
  } else if (form_code == ICC_FORM_3) {
    if (!is_positive_finite(mse)) return true;
    const double F = msr / mse;
    if (!std::isfinite(F) || F < 0.0) return true;
    const double F_lo = F / icc_upper_f(alpha, df_subject, df_error);
    const double F_hi = F * icc_upper_f(alpha, df_error, df_subject);
    if (!std::isfinite(F_lo) || !std::isfinite(F_hi)) return true;
    lwr = (F_lo - 1.0) / (F_lo + (k - 1.0));
    upr = (F_hi - 1.0) / (F_hi + (k - 1.0));
  } else {
    if (!is_positive_finite(mse)) return true;
    const double Fj = msc / mse;
    if (!std::isfinite(Fj) || Fj < 0.0) return true;

    const double v = icc_agreement_df(msr, msc, mse, n_d, k, single_est);
    if (!is_positive_finite(v)) return true;

    const double F_hi = icc_upper_f(alpha, df_subject, v);
    const double F_lo = icc_upper_f(alpha, v, df_subject);
    if (!std::isfinite(F_lo) || !std::isfinite(F_hi)) return true;

    const double denom_lo = F_hi * (k * msc + (k * n_d - k - n_d) * mse) + n_d * msr;
    const double denom_hi = k * msc + (k * n_d - k - n_d) * mse + n_d * F_lo * msr;
    if (!is_positive_finite(denom_lo) || !is_positive_finite(denom_hi)) return true;

    lwr = n_d * (msr - F_hi * mse) / denom_lo;
    upr = n_d * (F_lo * msr - mse) / denom_hi;
  }

  if (average_unit && std::isfinite(lwr) && std::isfinite(upr)) {
    lwr = average_icc(lwr, k);
    upr = average_icc(upr, k);
    if (!std::isfinite(lwr) || !std::isfinite(upr)) lwr = upr = NA_REAL;
  }

  if (std::isfinite(lwr) && std::isfinite(upr) && lwr > upr) std::swap(lwr, upr);
  return true;
}

// Near a zero sum-of-squares, recompute the transformed observations
// directly instead of subtracting nearly equal cross-products.
double icc_pair_ss(const double* x, const double* y, arma::uword n,
                   double origin_x, double origin_y, double centre, double sign) {
  double ss = 0.0;
  for (arma::uword i = 0; i < n; ++i) {
    const double deviation = ((x[i] - origin_x) + sign * (y[i] - origin_y)) - centre;
    ss += deviation * deviation;
  }
  return 0.5 * ss;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List icc_matrix_cpp(const arma::mat& input,
                          const int form_code = 0,
                          const bool average_unit = false,
                          const bool pairwise_complete = false,
                          const bool return_ci = false,
                          const double conf_level = 0.95,
                          const int n_threads = 1) {
  arma::mat scaled;
  const arma::mat& X = icc_scale(input, scaled) == 0 ? input : scaled;
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (n < 2u || p < 2u) Rcpp::stop("Need >= 2 rows and >= 2 columns.");
  if (return_ci && !(conf_level > 0.0 && conf_level < 1.0)) {
    Rcpp::stop("conf_level must be in (0,1).");
  }

  const int size = static_cast<int>(p), ci_size = return_ci ? size : 0;
  Rcpp::NumericMatrix est_out(size, size), lwr_out(ci_size, ci_size), upr_out(ci_size, ci_size);
  Rcpp::IntegerMatrix n_out(size, size);
  arma::mat est(est_out.begin(), p, p, false, true);
  arma::mat lwr(lwr_out.begin(), ci_size, ci_size, false, true);
  arma::mat upr(upr_out.begin(), ci_size, ci_size, false, true);
  arma::Mat<int> n_complete(n_out.begin(), p, p, false, true);
  lwr.fill(arma::datum::nan);
  upr.fill(arma::datum::nan);

#ifdef _OPENMP
  omp_set_num_threads(std::max(1, n_threads));
#endif

  const bool complete = X.is_finite();
  if (!complete && !pairwise_complete) {
    Rcpp::stop("X contains NA/NaN/Inf; please handle missingness upstream.");
  }
  if (complete) {
    const double n_d = static_cast<double>(n);
    const matrixCorr_detail::centered_crossproducts::ColumnCenters centres(X);
    // The cross-products are replaced by the coefficients in place.
    centres.add_crossprod(X, 0, p, 0, p, est);

#ifdef _OPENMP
#pragma omp parallel for if(!return_ci) schedule(static)
#endif
    for (arma::sword column = 1; column < static_cast<arma::sword>(p); ++column) {
      const arma::uword k = static_cast<arma::uword>(column);
      for (arma::uword uj = 0u; uj < k; ++uj) {
        const double sx = centres.sum_squares[uj], sy = centres.sum_squares[k];
        const double average_ss = 0.5 * (sx + sy);
        double ssr = average_ss + est(uj, k);
        double sse = average_ss - est(uj, k);
        // A small contrast relative to its component norms loses precision.
        const double cancellation = std::sqrt(std::numeric_limits<double>::epsilon()) * average_ss;
        if (ssr <= cancellation && sx > 0.0 && sy > 0.0) {
          ssr = icc_pair_ss(X.colptr(uj), X.colptr(k), n, centres.origin[uj], centres.origin[k],
                           centres.mean_offset[uj] + centres.mean_offset[k], 1.0);
        }
        if (sse <= cancellation && sx > 0.0 && sy > 0.0) {
          sse = icc_pair_ss(X.colptr(uj), X.colptr(k), n, centres.origin[uj], centres.origin[k],
                           centres.mean_offset[uj] - centres.mean_offset[k], -1.0);
        }
        const double gap = centres.mean_difference(uj, k);
        double estimate = NA_REAL, ci_l = NA_REAL, ci_u = NA_REAL;
        const bool ok = sx > 0.0 && sy > 0.0 && icc_pair_from_anova(
          static_cast<int>(n), ssr, sse, 0.5 * n_d * gap * gap,
          form_code,
          average_unit,
          return_ci,
          conf_level,
          estimate,
          ci_l,
          ci_u
        );
        est(uj, k) = ok ? estimate : NA_REAL;
        if (return_ci) {
          lwr(uj, k) = ok ? ci_l : NA_REAL;
          upr(uj, k) = ok ? ci_u : NA_REAL;
        }
      }
    }

    matrixCorr_detail::symmetric::mirror_upper(est.memptr(), p);
    if (return_ci) {
      matrixCorr_detail::symmetric::mirror_upper(lwr.memptr(), p);
      matrixCorr_detail::symmetric::mirror_upper(upr.memptr(), p);
    }
    n_complete.fill(static_cast<int>(n));
  } else {
    std::vector<arma::uvec> finite_idx(p);
    for (arma::uword j = 0u; j < p; ++j) {
      finite_idx[j] = arma::find_finite(X.col(j));
      n_complete(j, j) = static_cast<int>(finite_idx[j].n_elem);
    }

#ifdef _OPENMP
#pragma omp parallel for if(!return_ci) schedule(dynamic)
#endif
    for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
      const arma::uword uj = static_cast<arma::uword>(j);
      const arma::uvec& idx_j = finite_idx[uj];
      const double* colj_ptr = X.colptr(uj);

      for (arma::uword k = uj + 1u; k < p; ++k) {
        const arma::uvec& idx_k = finite_idx[k];
        const PairMoments moments = compute_overlap_moments(idx_j, idx_k, colj_ptr, X.colptr(k));
        const double count = moments.n;
        if (count < 2.0) {
          n_complete(uj, k) = n_complete(k, uj) = moments.n;
          continue;
        }
        const double mx = moments.sum_x / count, my = moments.sum_y / count;
        const double plus = mx + my, minus = mx - my;
        double ssr = 0.5 * (moments.ss_sum - count * plus * plus);
        double sse = 0.5 * (moments.ss_diff - count * minus * minus);
        // Repeat only contrasts for which subtraction loses precision.
        const double guard = std::sqrt(std::numeric_limits<double>::epsilon());
        const bool retry_r = ssr <= guard * moments.ss_sum;
        const bool retry_e = sse <= guard * moments.ss_diff;
        if (moments.varied_x && moments.varied_y && (retry_r || retry_e)) {
          if (retry_r) ssr = 0.0;
          if (retry_e) sse = 0.0;
          arma::uword i = 0, j = 0;
          while (i < idx_j.n_elem && j < idx_k.n_elem) {
            const arma::uword row = idx_j[i], other = idx_k[j];
            if (row == other) {
              const double x = (colj_ptr[row] - moments.origin_x) - mx;
              const double y = (X(row, k) - moments.origin_y) - my;
              if (retry_r) ssr += 0.5 * (x + y) * (x + y);
              if (retry_e) sse += 0.5 * (x - y) * (x - y);
            }
            if (row <= other) ++i;
            if (other <= row) ++j;
          }
        }
        const double gap = (moments.origin_x - moments.origin_y) + minus;
        double estimate = NA_REAL, ci_l = NA_REAL, ci_u = NA_REAL;
        const bool ok = moments.varied_x && moments.varied_y && icc_pair_from_anova(
          moments.n, ssr, sse, 0.5 * count * gap * gap,
          form_code,
          average_unit,
          return_ci,
          conf_level,
          estimate,
          ci_l,
          ci_u
        );
        n_complete(uj, k) = moments.n;
        n_complete(k, uj) = moments.n;
        est(uj, k) = ok ? estimate : NA_REAL;
        est(k, uj) = est(uj, k);
        if (return_ci) {
          lwr(uj, k) = ok ? ci_l : NA_REAL;
          lwr(k, uj) = lwr(uj, k);
          upr(uj, k) = ok ? ci_u : NA_REAL;
          upr(k, uj) = upr(uj, k);
        }
      }
    }
  }

  est.diag().fill(1.0);
  if (return_ci) {
    lwr.diag().fill(1.0);
    upr.diag().fill(1.0);
  }

  Rcpp::List out = Rcpp::List::create(
    Rcpp::_["est"] = est_out,
    Rcpp::_["n_complete"] = n_out
  );
  if (return_ci) {
    out["lwr.ci"] = lwr_out;
    out["upr.ci"] = upr_out;
    out["conf_level"] = conf_level;
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::List icc_overall_cpp(const arma::mat& input,
                           const bool return_ci = false,
                           const double conf_level = 0.95) {
  arma::mat scaled;
  const int exponent = icc_scale(input, scaled);
  const arma::mat& X = exponent == 0 ? input : scaled;
  const arma::uword n = X.n_rows;
  const arma::uword k = X.n_cols;
  if (n < 2u || k < 2u) {
    Rcpp::stop("Need >= 2 rows and >= 2 columns.");
  }
  if (!X.is_finite()) {
    Rcpp::stop("X contains NA/NaN/Inf; please handle missingness upstream.");
  }
  if (return_ci && !(conf_level > 0.0 && conf_level < 1.0)) {
    Rcpp::stop("conf_level must be in (0,1).");
  }

  const double n_d = static_cast<double>(n);
  const double k_d = static_cast<double>(k);
  const double origin = X(0, 0);
  arma::vec row_means(n, arma::fill::zeros);
  arma::vec col_means(k, arma::fill::zeros);
  for (arma::uword j = 0; j < k; ++j) {
    for (arma::uword i = 0; i < n; ++i) {
      const double z = X(i, j) - origin;
      row_means[i] += z;
      col_means[j] += z;
    }
  }
  row_means /= k_d;
  col_means /= n_d;
  const double grand_mean = arma::mean(col_means);
  const double ss_subject = k_d * arma::accu(arma::square(row_means - grand_mean));
  const double ss_rater = n_d * arma::accu(arma::square(col_means - grand_mean));
  double ss_error = 0.0;
  for (arma::uword j = 0; j < k; ++j) {
    const double rater_effect = col_means[j] - grand_mean;
    for (arma::uword i = 0; i < n; ++i) {
      const double residual = ((X(i, j) - origin) - row_means[i]) - rater_effect;
      ss_error += residual * residual;
    }
  }
  const double ss_within = ss_error + ss_rater;
  const auto original_units = [exponent](double value) { return std::ldexp(value, 2 * exponent); };

  const double df_subject = n_d - 1.0;
  const double df_rater = k_d - 1.0;
  const double df_error = (n_d - 1.0) * (k_d - 1.0);
  const double df_within = n_d * (k_d - 1.0);

  const double ms_subject = (df_subject > 0.0) ? ss_subject / df_subject : NA_REAL;
  const double ms_rater = (df_rater > 0.0) ? ss_rater / df_rater : NA_REAL;
  const double ms_error = (df_error > 0.0) ? ss_error / df_error : NA_REAL;
  const double ms_within = (df_within > 0.0) ? ss_within / df_within : NA_REAL;

  const double icc1 = (is_positive_finite(ms_subject + (k_d - 1.0) * ms_within))
    ? (ms_subject - ms_within) / (ms_subject + (k_d - 1.0) * ms_within)
    : NA_REAL;
  const double icc2 = (is_positive_finite(ms_subject + (k_d - 1.0) * ms_error + k_d * (ms_rater - ms_error) / n_d))
    ? (ms_subject - ms_error) / (ms_subject + (k_d - 1.0) * ms_error + k_d * (ms_rater - ms_error) / n_d)
    : NA_REAL;
  const double icc3 = (is_positive_finite(ms_subject + (k_d - 1.0) * ms_error))
    ? (ms_subject - ms_error) / (ms_subject + (k_d - 1.0) * ms_error)
    : NA_REAL;
  const double icc1k = is_positive_finite(ms_subject) ? (ms_subject - ms_within) / ms_subject : NA_REAL;
  const double icc2k = is_positive_finite(ms_subject + (ms_rater - ms_error) / n_d)
    ? (ms_subject - ms_error) / (ms_subject + (ms_rater - ms_error) / n_d)
    : NA_REAL;
  const double icc3k = is_positive_finite(ms_subject) ? (ms_subject - ms_error) / ms_subject : NA_REAL;

  const double f11 = is_positive_finite(ms_within) ? ms_subject / ms_within : NA_REAL;
  const double f21 = is_positive_finite(ms_error) ? ms_subject / ms_error : NA_REAL;
  const double p11 = std::isfinite(f11)
    ? -std::expm1(R::pf(f11, df_subject, df_within, 1, 1))
    : NA_REAL;
  const double p21 = std::isfinite(f21)
    ? -std::expm1(R::pf(f21, df_subject, df_error, 1, 1))
    : NA_REAL;

  Rcpp::NumericVector lwr(6, NA_REAL);
  Rcpp::NumericVector upr(6, NA_REAL);

  if (return_ci) {
    const double alpha = 1.0 - conf_level;

    if (std::isfinite(f11) && df_subject > 0.0 && df_within > 0.0) {
      const double f1l = f11 / icc_upper_f(alpha, df_subject, df_within);
      const double f1u = f11 * icc_upper_f(alpha, df_within, df_subject);
      if (std::isfinite(f1l) && std::isfinite(f1u)) {
        lwr[0] = (f1l - 1.0) / (f1l + (k_d - 1.0));
        upr[0] = (f1u - 1.0) / (f1u + (k_d - 1.0));
        lwr[3] = average_icc(lwr[0], k_d);
        upr[3] = average_icc(upr[0], k_d);
      }
    }

    if (std::isfinite(f21) && df_subject > 0.0 && df_error > 0.0) {
      const double f3l = f21 / icc_upper_f(alpha, df_subject, df_error);
      const double f3u = f21 * icc_upper_f(alpha, df_error, df_subject);
      if (std::isfinite(f3l) && std::isfinite(f3u)) {
        lwr[2] = (f3l - 1.0) / (f3l + (k_d - 1.0));
        upr[2] = (f3u - 1.0) / (f3u + (k_d - 1.0));
        lwr[5] = average_icc(lwr[2], k_d);
        upr[5] = average_icc(upr[2], k_d);
      }
    }

    if (std::isfinite(icc2) && is_positive_finite(ms_error)) {
      const double v = icc_agreement_df(ms_subject, ms_rater, ms_error, n_d, k_d, icc2);
      if (is_positive_finite(v)) {
        const double f2u = icc_upper_f(alpha, n_d - 1.0, v);
        const double f2l = icc_upper_f(alpha, v, n_d - 1.0);
        if (std::isfinite(f2u) && std::isfinite(f2l)) {
          const double num_l = n_d * (ms_subject - f2u * ms_error);
          const double den_l = f2u * (k_d * ms_rater + (k_d * n_d - k_d - n_d) * ms_error) + n_d * ms_subject;
          const double num_u = n_d * (f2l * ms_subject - ms_error);
          const double den_u = k_d * ms_rater + (k_d * n_d - k_d - n_d) * ms_error + n_d * f2l * ms_subject;
          if (is_positive_finite(den_l) && is_positive_finite(den_u)) {
            lwr[1] = num_l / den_l;
            upr[1] = num_u / den_u;
            if (std::isfinite(icc2k) && std::isfinite(average_icc(lwr[1], k_d))) {
              lwr[4] = average_icc(lwr[1], k_d);
              upr[4] = average_icc(upr[1], k_d);
            }
          }
        }
      }
    }
  }

  Rcpp::CharacterVector coefficient =
    Rcpp::CharacterVector::create("ICC1", "ICC2", "ICC3", "ICC1k", "ICC2k", "ICC3k");
  Rcpp::CharacterVector label =
    Rcpp::CharacterVector::create("Single absolute", "Single random", "Single fixed",
                                  "Average absolute", "Average random", "Average fixed");
  Rcpp::NumericVector estimate =
    Rcpp::NumericVector::create(icc1, icc2, icc3, icc1k, icc2k, icc3k);
  Rcpp::NumericVector statistic =
    Rcpp::NumericVector::create(f11, f21, f21, f11, f21, f21);
  Rcpp::NumericVector df1 =
    Rcpp::NumericVector::create(df_subject, df_subject, df_subject, df_subject, df_subject, df_subject);
  Rcpp::NumericVector df2 =
    Rcpp::NumericVector::create(df_within, df_error, df_error, df_within, df_error, df_error);
  Rcpp::NumericVector p_value =
    Rcpp::NumericVector::create(p11, p21, p21, p11, p21, p21);

  Rcpp::List coefficient_list = Rcpp::List::create(
    Rcpp::_["coefficient"] = coefficient,
    Rcpp::_["label"] = label,
    Rcpp::_["estimate"] = estimate,
    Rcpp::_["statistic"] = statistic,
    Rcpp::_["df1"] = df1,
    Rcpp::_["df2"] = df2,
    Rcpp::_["p_value"] = p_value
  );
  if (return_ci) {
    coefficient_list["lwr"] = lwr;
    coefficient_list["upr"] = upr;
  }
  coefficient_list.attr("class") = "data.frame";
  coefficient_list.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -6);

  Rcpp::List anova = Rcpp::List::create(
    Rcpp::_["component"] = Rcpp::CharacterVector::create("subjects", "raters", "residual"),
    Rcpp::_["df"] = Rcpp::NumericVector::create(df_subject, df_rater, df_error),
    Rcpp::_["sum_sq"] = Rcpp::NumericVector::create(original_units(ss_subject), original_units(ss_rater), original_units(ss_error)),
    Rcpp::_["mean_sq"] = Rcpp::NumericVector::create(original_units(ms_subject), original_units(ms_rater), original_units(ms_error)),
    Rcpp::_["statistic"] = Rcpp::NumericVector::create(f21, is_positive_finite(ms_error) ? ms_rater / ms_error : NA_REAL, NA_REAL),
    Rcpp::_["p_value"] = Rcpp::NumericVector::create(p21, is_positive_finite(ms_error) ? -std::expm1(R::pf(ms_rater / ms_error, df_rater, df_error, 1, 1)) : NA_REAL, NA_REAL)
  );
  anova.attr("class") = "data.frame";
  anova.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -3);

  Rcpp::NumericVector mean_squares =
    Rcpp::NumericVector::create(original_units(ms_subject), original_units(ms_rater), original_units(ms_error), original_units(ms_within));
  mean_squares.names() =
    Rcpp::CharacterVector::create("ms_subject", "ms_rater", "ms_error", "ms_within");

  return Rcpp::List::create(
    Rcpp::_["coefficients"] = coefficient_list,
    Rcpp::_["anova"] = anova,
    Rcpp::_["mean_squares"] = mean_squares,
    Rcpp::_["n_subjects"] = static_cast<int>(n),
    Rcpp::_["n_raters"] = static_cast<int>(k)
  );
}

namespace {

// Delete-one-subject jackknife for the ICCs of n subjects rated by k raters.
// Every single-measure ICC equals (Q - 1) / (Q + k - 1) for a ratio Q of
// variance estimates, so the standard error is computed on log(Q) / 2. For two
// raters this is the Fisher z scale. Deleting one subject changes the ANOVA
// sums of squares by a term that depends on that subject only.
class IccJackknife {
public:
  // Columns hold the ratings of the same subjects without missing values.
  void load(const std::vector<std::vector<double>>& columns) {
    k_ = columns.size();
    n_ = columns[0].size();
    subject_.assign(n_, 0.0);
    residual_.resize(n_ * k_);
    rater_.resize(k_);
    const double count = static_cast<double>(n_), raters = static_cast<double>(k_);
    double grand = 0.0;
    for (std::size_t j = 0; j < k_; ++j) {
      // Two passes, so each column sums to zero even when its mean is large
      // relative to its spread; the downdates rely on it.
      const double origin = columns[j][0];
      double centre = 0.0;
      for (std::size_t i = 0; i < n_; ++i) residual_[i + j * n_] = columns[j][i] - origin;
      for (int pass = 0; pass < 2; ++pass) {
        double mean = 0.0;
        for (std::size_t i = 0; i < n_; ++i) mean += residual_[i + j * n_];
        mean /= count;
        for (std::size_t i = 0; i < n_; ++i) residual_[i + j * n_] -= mean;
        centre += mean;
      }
      rater_[j] = (origin - columns[0][0]) + centre;
      grand += rater_[j] / raters;
      for (std::size_t i = 0; i < n_; ++i) subject_[i] += residual_[i + j * n_] / raters;
    }
    ssc_ = ssr_ = sse_ = 0.0;
    for (std::size_t j = 0; j < k_; ++j) {
      rater_[j] -= grand;
      ssc_ += count * rater_[j] * rater_[j];
      for (std::size_t i = 0; i < n_; ++i) {
        residual_[i + j * n_] -= subject_[i];
        sse_ += residual_[i + j * n_] * residual_[i + j * n_];
      }
    }
    for (const double value : subject_) ssr_ += raters * value * value;
  }

  // Centre and standard error of log(Q) / 2 for forms `first` to `last`.
  void compute(double centre[3], double se[3], const int first, const int last) const {
    double mean[3] = {0.0, 0.0, 0.0}, squares[3] = {0.0, 0.0, 0.0};
    const double count = static_cast<double>(n_), rest = count - 1.0;
    const double raters = static_cast<double>(k_), inflate = count / rest;
    for (int form = first; form <= last; ++form) {
      centre[form] = half_log_ratio(ssr_, sse_, ssc_, count, form);
      se[form] = NA_REAL;
    }
    if (n_ <= 3u) return;
    for (std::size_t i = 0; i < n_; ++i) {
      double own = 0.0, ssc = 0.0;
      for (std::size_t j = 0; j < k_; ++j) {
        const double error = residual_[i + j * n_];
        const double effect = rater_[j] - error / rest;
        own += error * error;
        ssc += rest * effect * effect;
      }
      double ssr = ssr_ - inflate * raters * subject_[i] * subject_[i];
      double sse = sse_ - inflate * own;
      // Subtraction loses precision when this subject dominates a sum.
      if (ssr <= kCancel * ssr_) ssr = raters * squares_without(subject_.data(), i);
      if (sse <= kCancel * sse_) {
        sse = 0.0;
        for (std::size_t j = 0; j < k_; ++j) sse += squares_without(residual_.data() + j * n_, i);
      }
      for (int form = first; form <= last; ++form) {
        // An undefined value stays undefined through the running sums.
        const double value = half_log_ratio(ssr, sse, ssc, rest, form);
        const double step = value - mean[form];
        mean[form] += step / static_cast<double>(i + 1u);
        squares[form] += step * (value - mean[form]);
      }
    }
    for (int form = first; form <= last; ++form) {
      if (std::isfinite(squares[form])) se[form] = std::sqrt(rest / count * squares[form]);
    }
  }

private:
  static constexpr double kCancel = 1e-8;
  static constexpr double kBoundary = 1e-12;
  std::size_t n_ = 0u, k_ = 0u;
  std::vector<double> subject_, residual_, rater_;
  double ssr_ = 0.0, sse_ = 0.0, ssc_ = 0.0;

  // Sum of squares around the mean without element `skip` of a vector that
  // sums to zero.
  double squares_without(const double* values, const std::size_t skip) const {
    const double mean = -values[skip] / (static_cast<double>(n_) - 1.0);
    double out = 0.0;
    for (std::size_t i = 0; i < n_; ++i) {
      if (i != skip) out += (values[i] - mean) * (values[i] - mean);
    }
    return out;
  }

  double half_log_ratio(const double ssr, const double sse, const double ssc,
                        const double count, const int form) const {
    const double df_rater = static_cast<double>(k_) - 1.0;
    double upper = ssr / (count - 1.0), lower;
    if (form == ICC_FORM_1) {
      lower = (ssc + sse) / (count * df_rater);
    } else {
      lower = sse / ((count - 1.0) * df_rater);
      if (form == ICC_FORM_2) {
        const double shift = (ssc / df_rater - lower) / count;
        upper += shift;
        lower += shift;
      }
    }
    // The coefficient is at a limit of its range when either term vanishes.
    if (!(upper > kBoundary * lower) || !(lower > kBoundary * upper)) return NA_REAL;
    return 0.5 * std::log(upper / lower);
  }
};

// Single-measure or average-measure ICC from log(Q) / 2.
inline double icc_from_half_log(const double z, const double k, const bool average) {
  if (!std::isfinite(z)) return NA_REAL;
  return average ? -std::expm1(-2.0 * z)
                 : 1.0 - k / (std::exp(2.0 * z) + k - 1.0);
}

} // namespace

// Jackknife limits for every pair of columns, from the rows where both are
// finite.
// [[Rcpp::export]]
Rcpp::List icc_jackknife_cpp(const arma::mat& input, const int form_code,
                             const bool average_unit, const double conf_level,
                             const int n_threads = 1) {
  arma::mat scaled;
  const arma::mat& X = icc_scale(input, scaled) == 0 ? input : scaled;
  const arma::uword n = X.n_rows, p = X.n_cols;
  arma::mat centre(p, p), se(p, p);
  arma::Mat<int> count(p, p, arma::fill::zeros);
  centre.fill(NA_REAL);
  se.fill(NA_REAL);

#ifdef _OPENMP
#pragma omp parallel num_threads(std::max(1, n_threads))
#endif
  {
    IccJackknife jackknife;
    std::vector<std::vector<double>> pair(2);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
      const arma::uword first = static_cast<arma::uword>(j);
      for (arma::uword second = first + 1u; second < p; ++second) {
        pair[0].clear();
        pair[1].clear();
        for (arma::uword i = 0; i < n; ++i) {
          if (std::isfinite(X(i, first)) && std::isfinite(X(i, second))) {
            pair[0].push_back(X(i, first));
            pair[1].push_back(X(i, second));
          }
        }
        count(first, second) = static_cast<int>(pair[0].size());
        if (pair[0].size() <= 3u) continue;
        double z[3], spread[3];
        jackknife.load(pair);
        jackknife.compute(z, spread, form_code, form_code);
        centre(first, second) = z[form_code];
        se(first, second) = spread[form_code];
      }
    }
  }

  arma::mat lwr(p, p), upr(p, p);
  lwr.fill(NA_REAL);
  upr.fill(NA_REAL);
  // The quantile function of R is not thread safe.
  for (arma::uword k = 1; k < p; ++k) {
    for (arma::uword j = 0; j < k; ++j) {
      if (!std::isfinite(centre(j, k)) || !std::isfinite(se(j, k))) continue;
      const double half = R::qt((1.0 - conf_level) / 2.0, count(j, k) - 1.0, 0, 0) * se(j, k);
      lwr(j, k) = lwr(k, j) = icc_from_half_log(centre(j, k) - half, 2.0, average_unit);
      upr(j, k) = upr(k, j) = icc_from_half_log(centre(j, k) + half, 2.0, average_unit);
    }
  }
  lwr.diag().fill(1.0);
  upr.diag().fill(1.0);
  return Rcpp::List::create(Rcpp::_["lwr.ci"] = lwr, Rcpp::_["upr.ci"] = upr);
}

// Jackknife limits for the six coefficients of the overall table.
// [[Rcpp::export]]
Rcpp::List icc_overall_jackknife_cpp(const arma::mat& input, const double conf_level) {
  arma::mat scaled;
  const arma::mat& X = icc_scale(input, scaled) == 0 ? input : scaled;
  std::vector<std::vector<double>> columns(X.n_cols);
  for (arma::uword j = 0; j < X.n_cols; ++j) columns[j].assign(X.begin_col(j), X.end_col(j));
  double z[3], se[3];
  IccJackknife jackknife;
  jackknife.load(columns);
  jackknife.compute(z, se, ICC_FORM_1, ICC_FORM_3);
  const double k = static_cast<double>(X.n_cols);
  Rcpp::NumericVector lwr(6, NA_REAL), upr(6, NA_REAL);
  for (int form = 0; form < 3; ++form) {
    if (!std::isfinite(z[form]) || !std::isfinite(se[form])) continue;
    const double half = R::qt((1.0 - conf_level) / 2.0, X.n_rows - 1.0, 0, 0) * se[form];
    for (int average = 0; average < 2; ++average) {
      lwr[form + 3 * average] = icc_from_half_log(z[form] - half, k, average == 1);
      upr[form + 3 * average] = icc_from_half_log(z[form] + half, k, average == 1);
    }
  }
  return Rcpp::List::create(Rcpp::_["lwr"] = lwr, Rcpp::_["upr"] = upr);
}
