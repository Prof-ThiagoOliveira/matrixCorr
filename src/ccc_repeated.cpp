// Thiago de Paula Oliveira
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include "matrixCorr_omp.h"
using namespace Rcpp;

// [[Rcpp::plugins(openmp)]]

namespace {

inline bool is_diagonal_matrix(const arma::mat& M) {
  const arma::uword nr = M.n_rows;
  const arma::uword nc = M.n_cols;
  if (nr != nc) return false;
  for (arma::uword j = 0; j < nc; ++j) {
    for (arma::uword i = 0; i < nr; ++i) {
      if (i != j && M(i, j) != 0.0) return false;
    }
  }
  return true;
}

inline void fill_abs_delta_diff(const arma::mat& A,
                                const int row_a,
                                const arma::mat& B,
                                const int row_b,
                                const int ntime,
                                const bool delta_zero,
                                const bool delta_one,
                                const bool delta_two,
                                const double delta,
                                std::vector<double>& out) {
  for (int t = 0; t < ntime; ++t) {
    const double d = std::fabs(A(row_a, t) - B(row_b, t));
    if (delta_zero) {
      out[static_cast<std::size_t>(t)] = (d != 0.0) ? 1.0 : 0.0;
    } else if (delta_one) {
      out[static_cast<std::size_t>(t)] = d;
    } else if (delta_two) {
      out[static_cast<std::size_t>(t)] = d * d;
    } else {
      out[static_cast<std::size_t>(t)] = std::pow(d, delta);
    }
  }
}

inline double qform_diag(const std::vector<double>& v,
                         const std::vector<double>& diag_w) {
  const std::size_t n = v.size();
  double acc = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double vi = v[i];
    acc += diag_w[i] * vi * vi;
  }
  return acc;
}

inline double qform_dense(const std::vector<double>& v,
                          const arma::mat& D,
                          const int ntime) {
  double acc = 0.0;
  for (int r = 0; r < ntime; ++r) {
    const double vr = v[static_cast<std::size_t>(r)];
    double row_acc = 0.0;
    for (int c = 0; c < ntime; ++c) {
      row_acc += D(r, c) * v[static_cast<std::size_t>(c)];
    }
    acc += vr * row_acc;
  }
  return acc;
}

// Adds sum_j sum_t w_t k(a_it - b_jt) to total[i] for the kernels of
// delta = 0, 1 and 2, k(d) = [d != 0], d^2 and d^4, and adds to bound[i] the
// sum of the absolute values of the terms that formed it, which bounds the
// rounding error. The weights are nonnegative.
//  delta = 0  n minus the number of b_jt equal to a_it, an exact count.
//  delta = 1  n (a - mean)^2 + sum_j (b_j - mean)^2, all terms nonnegative.
//  delta = 2  n a^4 - 4 a^3 S1 + 6 a^2 S2 - 4 a S3 + S4, with a and the power
//             sums S_k of b centred at the mean of b.
void add_cross_kernel(const arma::mat& A,
                      const arma::mat& B,
                      const std::vector<double>& weights,
                      const int power,
                      std::vector<double>& total,
                      std::vector<double>& bound) {
  const arma::uword n = B.n_rows;
  const double count = static_cast<double>(n);
  std::vector<double> sorted;
  for (arma::uword t = 0; t < B.n_cols; ++t) {
    const double weight = weights[t];
    if (weight == 0.0) continue;
    const double* a = A.colptr(t);
    const double* b = B.colptr(t);
    if (power == 0) {
      sorted.assign(b, b + n);
      std::sort(sorted.begin(), sorted.end());
      for (arma::uword i = 0; i < n; ++i) {
        const auto range = std::equal_range(sorted.begin(), sorted.end(), a[i]);
        const double term = weight * (count - static_cast<double>(range.second - range.first));
        total[i] += term;
        bound[i] += term;
      }
      continue;
    }
    // Shifting by an observed value keeps the mean accurate for large offsets.
    const double origin = b[0];
    double centre = 0.0;
    for (arma::uword j = 0; j < n; ++j) centre += b[j] - origin;
    centre /= count;
    double s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0;
    for (arma::uword j = 0; j < n; ++j) {
      const double d = (b[j] - origin) - centre;
      const double d2 = d * d;
      s1 += d;
      s2 += d2;
      if (power == 2) {
        s3 += d2 * d;
        s4 += d2 * d2;
      }
    }
    for (arma::uword i = 0; i < n; ++i) {
      const double d = (a[i] - origin) - centre;
      const double d2 = d * d;
      if (power == 1) {
        const double term = weight * (count * d2 + s2);
        total[i] += term;
        bound[i] += term;
      } else {
        const double positive = count * d2 * d2 + 6.0 * d2 * s2 + s4;
        const double negative = 4.0 * d * (d2 * s1 + s3);
        total[i] += weight * (positive - negative);
        bound[i] += weight * (positive + std::fabs(negative));
      }
    }
  }
}

} // namespace

// [[Rcpp::export]]
List cccUst_rcpp(NumericVector y_vec,
                 IntegerVector met_vec,
                 IntegerVector time_vec,
                 IntegerVector subj_vec,
                 int nmet0,
                 int nmet1,
                 int ntime,
                 int ns,
                 NumericMatrix Dmat,
                 double delta,
                 double cl) {

  arma::mat D = Rcpp::as<arma::mat>(Dmat); // Convert once
  const bool D_is_diag = is_diagonal_matrix(D);
  std::vector<double> D_diag;
  if (D_is_diag) {
    D_diag.resize(static_cast<std::size_t>(ntime));
    for (int t = 0; t < ntime; ++t) {
      D_diag[static_cast<std::size_t>(t)] = D(t, t);
    }
  }

  // Reshape into ns x ntime matrices
  if (y_vec.size() != met_vec.size() ||
      y_vec.size() != time_vec.size() ||
      y_vec.size() != subj_vec.size()) {
    Rcpp::stop("Input vectors must have the same length");
  }

  if (ns < 2) {
    Rcpp::stop("At least two subjects are required to compute repeated-measures CCC");
  }

  arma::mat X(ns, ntime, arma::fill::zeros);
  arma::mat Y(ns, ntime, arma::fill::zeros);
  arma::umat seenX(ns, ntime, arma::fill::zeros);
  arma::umat seenY(ns, ntime, arma::fill::zeros);

  for (int i = 0; i < y_vec.size(); ++i) {
    int mi = met_vec[i];
    int ti = time_vec[i];
    int si = subj_vec[i];
    if (ti < 0 || ti >= ntime) {
      Rcpp::stop("time index out of bounds");
    }
    if (si < 0 || si >= ns) {
      Rcpp::stop("subject index out of bounds");
    }
    if (mi == nmet0) {
      if (seenX(si, ti)) Rcpp::stop("duplicate observations for method 0");
      X(si, ti) = y_vec[i];
      seenX(si, ti) = 1u;
    } else if (mi == nmet1) {
      if (seenY(si, ti)) Rcpp::stop("duplicate observations for method 1");
      Y(si, ti) = y_vec[i];
      seenY(si, ti) = 1u;
    }
  }

  if (arma::accu(seenX) != static_cast<unsigned int>(ns * ntime) ||
      arma::accu(seenY) != static_cast<unsigned int>(ns * ntime)) {
    Rcpp::stop("Missing observations detected for at least one subject/time cell");
  }

  const bool delta_zero = (delta == 0.0);
  const bool delta_one = (!delta_zero && delta == 1.0);
  const bool delta_two = (!delta_zero && delta == 2.0);

  arma::vec within_quad(ns, arma::fill::zeros);
  std::vector<double> diff_within(static_cast<std::size_t>(ntime));
  for (int i = 0; i < ns; ++i) {
    fill_abs_delta_diff(
      X, i, Y, i, ntime,
      delta_zero, delta_one, delta_two, delta,
      diff_within
    );
    within_quad[i] = D_is_diag ? qform_diag(diff_within, D_diag) : qform_dense(diff_within, D, ntime);
  }

  const double n = static_cast<double>(ns);

  // Averages over the other subjects. phi1 is half the sum of two
  // within-subject terms, so its average follows from their total.
  const double within_total = arma::accu(within_quad);
  arma::vec phi1_sum(ns);
  for (int i = 0; i < ns; ++i) {
    phi1_sum[i] = 0.5 * (within_quad[i] + (within_total - within_quad[i]) / (n - 1.0));
  }

  // For delta = 0, 1 or 2 and nonnegative diagonal weights, the kernel sums
  // from subject i to all subjects follow from counts or power sums of each
  // visit, so the work is linear in the number of subjects up to a sort.
  // Otherwise every pair is evaluated.
  bool from_means = (delta_zero || delta_one || delta_two) && D_is_diag;
  for (std::size_t t = 0; from_means && t < D_diag.size(); ++t) {
    from_means = D_diag[t] >= 0.0;
  }
  std::vector<double> cross(static_cast<std::size_t>(ns), 0.0);
  std::vector<double> bound(static_cast<std::size_t>(ns), 0.0);
  if (from_means) {
    const int power = delta_zero ? 0 : (delta_one ? 1 : 2);
    add_cross_kernel(X, Y, D_diag, power, cross, bound);
    add_cross_kernel(Y, X, D_diag, power, cross, bound);
  }

  arma::vec phi2_sum(ns);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if (!from_means)
#endif
  for (int i = 0; i < ns; ++i) {
    if (from_means) {
      const double all = cross[static_cast<std::size_t>(i)];
      const double others = all - 2.0 * within_quad[i];
      // When the result is small against the terms that formed it, rounding
      // could dominate, and that row is then evaluated pair by pair.
      if (others > 1e-4 * bound[static_cast<std::size_t>(i)]) {
        phi2_sum[i] = 0.5 * others / (n - 1.0);
        continue;
      }
    }

    std::vector<double> d3(static_cast<std::size_t>(ntime));
    std::vector<double> d4(static_cast<std::size_t>(ntime));
    double phi2_acc = 0.0;
    for (int j = 0; j < ns; ++j) {
      if (i == j) continue;
      fill_abs_delta_diff(
        X, i, Y, j, ntime,
        delta_zero, delta_one, delta_two, delta,
        d3
      );
      fill_abs_delta_diff(
        X, j, Y, i, ntime,
        delta_zero, delta_one, delta_two, delta,
        d4
      );
      phi2_acc += D_is_diag
        ? 0.5 * (qform_diag(d3, D_diag) + qform_diag(d4, D_diag))
        : 0.5 * (qform_dense(d3, D, ntime) + qform_dense(d4, D, ntime));
    }
    phi2_sum[i] = phi2_acc / (n - 1.0);
  }

  // Number of subjects whose cross sum was evaluated pair by pair: all of them
  // when the visit-sum route does not apply, otherwise those whose sum failed
  // the precision check above.
  int pairwise_rows = ns;
  if (from_means) {
    pairwise_rows = 0;
    for (int i = 0; i < ns; ++i) {
      const double others = cross[static_cast<std::size_t>(i)] - 2.0 * within_quad[i];
      if (!(others > 1e-4 * bound[static_cast<std::size_t>(i)])) ++pairwise_rows;
    }
  }

  const double U = within_total / n;
  const double V = arma::accu(phi2_sum) / n;
  const double denom = n * (n - 1.0);

  const double total = U + (n - 1.0) * V;
  const double CCC = (n - 1.0) * (V - U) / total;

  // Variance and CI
  double s11 = 0.0;
  double s12 = 0.0;
  double s22 = 0.0;
  for (int i = 0; i < ns; ++i) {
    const double d1 = phi1_sum[i] - U;
    const double d2 = phi2_sum[i] - V;
    s11 += d1 * d1;
    s12 += d1 * d2;
    s22 += d2 * d2;
  }

  arma::mat Saux(2, 2, arma::fill::zeros);
  Saux(0, 0) = s11;
  Saux(0, 1) = s12;
  Saux(1, 0) = s12;
  Saux(1, 1) = s22;

  // Both phi1 and phi2 are symmetric kernels of degree two, so the variance of
  // each U-statistic is four times that of its projection. phi1 averages the
  // two within-subject terms, hence its projection carries a factor one half.
  const arma::mat Smat = 4.0 * Saux / (n * n);

  arma::rowvec dev(2);
  dev[0] = (-denom * V) / std::pow(U + (n - 1.0) * V, 2);
  dev[1] = (denom * U) / std::pow(U + (n - 1.0) * V, 2);

  double VarCCC = arma::as_scalar(dev * Smat * dev.t());

  // Fisher Z-based confidence interval
  double z = NA_REAL, seZ = NA_REAL, ci_low = NA_REAL, ci_upp = NA_REAL;
  if (std::abs(CCC) < 1.0) {
    z = std::atanh(CCC);
    seZ = std::sqrt(VarCCC) / (1 - CCC * CCC);
    const double zcrit = R::qnorm((1.0 - cl) / 2.0, 0.0, 1.0, false, false);
    ci_low = std::tanh(z - zcrit * seZ);
    ci_upp = std::tanh(z + zcrit * seZ);
  }

  // Each pair enters both ordered sums, so removing a subject removes its row
  // and its column.
  NumericVector without(ns, NA_REAL);
  if (ns > 2) {
    const double rest = n - 1.0;
    for (int i = 0; i < ns; ++i) {
      const double u = (denom * U - 2.0 * rest * phi1_sum[i]) / (rest * (rest - 1.0));
      const double v = (denom * V - 2.0 * rest * phi2_sum[i]) / (rest * (rest - 1.0));
      without[i] = ((rest - 1.0) * (v - u)) / (u + (rest - 1.0) * v);
    }
  }

  return List::create(
    Named("CCC")     = CCC,
    Named("LL_CI")   = ci_low,
    Named("UL_CI")   = ci_upp,
    Named("SE_CCC")  = std::sqrt(VarCCC),
    Named("Z")       = z,
    Named("SE_Z")    = seZ,
    Named("without") = without,
    Named("pairwise_rows") = pairwise_rows
  );
}

// [[Rcpp::export]]
void set_omp_threads(const int n) {
#ifdef _OPENMP
  omp_set_num_threads(n);
#endif
}

// [[Rcpp::export]]
int get_omp_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}
