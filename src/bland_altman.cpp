// Thiago de Paula Oliveira
#include <RcppArmadillo.h>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

// [[Rcpp::plugins(openmp)]]
// [[Rcpp::depends(RcppArmadillo)]]

#include "matrixCorr_detail.h"
#include "matrixCorr_omp.h"
using matrixCorr_detail::moments::sample_var;

inline double mean_ba_ptr(const double* x, int n) {
  if (n <= 0) return NA_REAL;
  long double s = 0.0L;
  for (int i = 0; i < n; ++i) s += x[i];
  return static_cast<double>(s / static_cast<long double>(n));
}

// [[Rcpp::export]]
List bland_altman_cpp(NumericVector group1,
                      NumericVector group2,
                      double loa_multiplier = 1.96,
                      int    mode       = 1,
                      double conf_level = 0.95,
                      int n_threads = 1) {
  if (group1.size() != group2.size())
    stop("Error in bland.altman.stats: groups differ in length.");
  if (loa_multiplier <= 0.0)
    stop("Error in bland.altman.stats: improper value of 'loa_multiplier'.");
  if (mode != 1 && mode != 2)
    stop("Error in bland.altman.stats: mode must be either 1 or 2.");
  if (!(conf_level > 0.0 && conf_level < 1.0))
    stop("conf_level must be in (0,1).");
  omp_set_num_threads(std::max(1, n_threads));

  const int n_all = group1.size();
  // -- pairwise NA removal -----------------------------------------------------
  std::vector<double> g1;
  std::vector<double> g2;
  g1.reserve(n_all);
  g2.reserve(n_all);
  for (int i = 0; i < n_all; ++i) {
    const double a = group1[i];
    const double b = group2[i];
    if (!NumericVector::is_na(a) && !NumericVector::is_na(b)) {
      g1.push_back(a);
      g2.push_back(b);
    }
  }
  const int n = static_cast<int>(g1.size());
  if (n < 2) {
    warning("Warning in bland.altman.stats: less than 2 data pairs after deleting NAs.");
  }

  // -- compute means and diffs -------------------------------------------------
  NumericVector means(n), diffs(n);
  for (int i = 0; i < n; ++i) {
    const double a = g1[i];
    const double b = g2[i];
    means[i] = (a + b) / 2.0;
    diffs[i] = (mode == 1) ? (a - b) : (b - a);
  }

  // -- summary stats -----------------------------------------------------------
  const double mean_diffs = mean_ba_ptr(diffs.begin(), n);

  double sd_diffs = NA_REAL;
  if (n >= 2) {
    arma::vec diffs_view(diffs.begin(), static_cast<arma::uword>(n), /*copy_aux_mem*/ false, /*strict*/ true);
    sd_diffs = std::sqrt(sample_var(diffs_view));
  }

  const double critical   = loa_multiplier * sd_diffs;
  const double lower      = mean_diffs - critical;
  const double upper      = mean_diffs + critical;

  // -- t quantiles for CIs ------------------------------
  const double t1 = R::qt((1.0 - conf_level) / 2.0, n - 1, /*lower_tail*/1, /*log_p*/0);
  const double upper_prob = (conf_level + 1.0) / 2.0;
  const double t2 = upper_prob < 1.0 ? R::qt(upper_prob, n - 1, 1, 0) : -t1;

  // Delta approximation using Var(s) ~ sigma^2 / (2(n - 1)).
  const double se_limit = sd_diffs * std::hypot(1.0 / std::sqrt(n), loa_multiplier / std::sqrt(2.0 * (n - 1)));
  const double se_mean  = sd_diffs / std::sqrt(static_cast<double>(n));

  NumericVector lines = NumericVector::create(
    _["lower.limit"] = lower,
    _["mean.diffs"]  = mean_diffs,
    _["upper.limit"] = upper
  );

  NumericVector CI_lines = NumericVector::create(
    _["lower.limit.ci.lower"] = lower + t1 * se_limit,
    _["lower.limit.ci.upper"] = lower + t2 * se_limit,
    _["mean.diff.ci.lower"]   = mean_diffs + t1 * se_mean,
    _["mean.diff.ci.upper"]   = mean_diffs + t2 * se_mean,
    _["upper.limit.ci.lower"] = upper + t1 * se_limit,
    _["upper.limit.ci.upper"] = upper + t2 * se_limit
  );

  return List::create(
    _["means"]         = means,
    _["diffs"]         = diffs,
    _["based.on"]      = n,
    _["lower.limit"]   = lower,
    _["mean.diffs"]    = mean_diffs,
    _["upper.limit"]   = upper,
    _["lines"]         = lines,
    _["CI.lines"]      = CI_lines,
    _["loa_multiplier"] = loa_multiplier,
    _["critical.diff"] = critical
  );
}

// Regression-based Bland-Altman model fitted by maximum likelihood:
//   d_i ~ N(a + b x_i, exp(c + g x_i)^2),
// where x is the standardised paired mean. Fisher scoring with step halving
// on the log-likelihood; the observed information is returned at the optimum.
static double ba_linear_loglik(const arma::vec& d, const arma::vec& x,
                               const arma::vec& th) {
  const double log2pi = std::log(2.0 * M_PI);
  double ll = 0.0;
  for (arma::uword i = 0; i < d.n_elem; ++i) {
    const double eta = th[2] + th[3] * x[i];
    const double e = d[i] - th[0] - th[1] * x[i];
    ll += -eta - 0.5 * e * e * std::exp(-2.0 * eta) - 0.5 * log2pi;
  }
  return ll;
}

// [[Rcpp::export]]
List ba_linear_cpp(NumericVector diffs, NumericVector x,
                   int max_iter = 500, double tol = 1e-10) {
  const arma::uword n = diffs.size();
  if (n != static_cast<arma::uword>(x.size()) || n < 5)
    stop("ba_linear_cpp: need matching vectors with at least five pairs.");
  arma::vec d(diffs.begin(), n, false, true);
  arma::vec u(x.begin(), n, false, true);

  // Start: least squares for the mean, constant log SD.
  arma::mat X(n, 2);
  X.col(0).ones();
  X.col(1) = u;
  arma::vec ab = arma::solve(X, d);
  arma::vec r = d - X * ab;
  const double s0 = std::sqrt(arma::dot(r, r) / static_cast<double>(n));
  if (!(s0 > 0.0) || !std::isfinite(s0))
    stop("ba_linear_cpp: the differences have no residual variation.");
  // Score, expected (Fisher) and observed information at theta.
  auto derivs = [&](const arma::vec& par, arma::vec& g, arma::mat& fisher, arma::mat& obs) {
    g.zeros(4);
    fisher.zeros(4, 4);
    obs.zeros(4, 4);
    for (arma::uword i = 0; i < n; ++i) {
      const double eta = par[2] + par[3] * u[i];
      const double w = std::exp(-2.0 * eta);
      const double e = d[i] - par[0] - par[1] * u[i];
      const double xi = u[i];
      const double s2 = e * e * w;
      g[0] += e * w;
      g[1] += xi * e * w;
      g[2] += s2 - 1.0;
      g[3] += xi * (s2 - 1.0);
      fisher(0, 0) += w;  fisher(0, 1) += xi * w;  fisher(1, 1) += xi * xi * w;
      fisher(2, 2) += 2.0; fisher(2, 3) += 2.0 * xi; fisher(3, 3) += 2.0 * xi * xi;
      obs(0, 0) += w;  obs(0, 1) += xi * w;  obs(1, 1) += xi * xi * w;
      obs(0, 2) += 2.0 * e * w;  obs(0, 3) += 2.0 * xi * e * w;
      obs(1, 2) += 2.0 * xi * e * w;  obs(1, 3) += 2.0 * xi * xi * e * w;
      obs(2, 2) += 2.0 * s2;  obs(2, 3) += 2.0 * xi * s2;  obs(3, 3) += 2.0 * xi * xi * s2;
    }
    fisher = arma::symmatu(fisher);
    obs = arma::symmatu(obs);
  };

  // Fisher scoring while far from the optimum, Newton-Raphson with the
  // observed information once it is positive definite. Each step is halved
  // until the log-likelihood does not decrease. Convergence is declared when
  // the Newton decrement g' I^{-1} g falls below tol. Returns false if the
  // log-likelihood becomes non-finite or the information is singular.
  auto optimise = [&](arma::vec& th, double& ll, int& iter, bool& converged) -> bool {
    ll = ba_linear_loglik(d, u, th);
    if (!std::isfinite(ll)) return false;
    converged = false;
    iter = 0;
    arma::vec grad(4);
    arma::mat fisher(4, 4), obs(4, 4);
    for (; iter < max_iter; ++iter) {
      derivs(th, grad, fisher, obs);
      arma::vec step;
      arma::mat R;
      const bool use_newton = iter >= 3 && arma::chol(R, obs);
      if (!(use_newton && arma::solve(step, obs, grad, arma::solve_opts::no_approx))) {
        if (!arma::solve(step, fisher, grad, arma::solve_opts::no_approx)) return false;
      }
      const double decrement = arma::dot(grad, step);
      if (use_newton && decrement < tol) {
        converged = true;
        return true;
      }
      double scale = 1.0;
      arma::vec cand = th + step;
      double ll_new = ba_linear_loglik(d, u, cand);
      int halvings = 0;
      while ((!std::isfinite(ll_new) || ll_new < ll - 1e-12) && halvings < 50) {
        scale *= 0.5;
        cand = th + scale * step;
        ll_new = ba_linear_loglik(d, u, cand);
        ++halvings;
      }
      if (!std::isfinite(ll_new)) return false;
      th = cand;
      ll = ll_new;
    }
    return true;
  };

  // With few pairs the likelihood can have more than one maximum, so the fit
  // starts from log-SD slopes 0, +/-1 and +/-3 and keeps the highest converged
  // maximum.
  const double g_starts[5] = {0.0, 1.0, -1.0, 3.0, -3.0};
  arma::vec th;
  double ll = R_NegInf;
  int iter = 0;
  bool converged = false;
  bool found = false;
  for (double g0 : g_starts) {
    arma::vec th_s = {ab[0], ab[1], std::log(s0), g0};
    double ll_s;
    int iter_s;
    bool conv_s;
    if (!optimise(th_s, ll_s, iter_s, conv_s)) continue;
    const bool better = !found || (conv_s && !converged) ||
                        (conv_s == converged && ll_s > ll + 1e-9);
    if (better) {
      th = th_s;
      ll = ll_s;
      iter = iter_s;
      converged = conv_s;
      found = true;
    }
  }
  if (!found) stop("ba_linear_cpp: non-finite log-likelihood or singular information matrix.");

  // Observed information (negative Hessian of the log-likelihood) and score.
  arma::mat H(4, 4, arma::fill::zeros);
  arma::vec score(4, arma::fill::zeros);
  for (arma::uword i = 0; i < n; ++i) {
    const double eta = th[2] + th[3] * u[i];
    const double w = std::exp(-2.0 * eta);
    const double e = d[i] - th[0] - th[1] * u[i];
    const double xi = u[i];
    score[0] += e * w;
    score[1] += xi * e * w;
    score[2] += e * e * w - 1.0;
    score[3] += xi * (e * e * w - 1.0);
    H(0, 0) += w;
    H(0, 1) += xi * w;
    H(1, 1) += xi * xi * w;
    H(0, 2) += 2.0 * e * w;
    H(0, 3) += 2.0 * xi * e * w;
    H(1, 2) += 2.0 * xi * e * w;
    H(1, 3) += 2.0 * xi * xi * e * w;
    H(2, 2) += 2.0 * e * e * w;
    H(2, 3) += 2.0 * xi * e * e * w;
    H(3, 3) += 2.0 * xi * xi * e * e * w;
  }
  H = arma::symmatu(H);

  return List::create(
    _["par"] = NumericVector(th.begin(), th.end()),
    _["loglik"] = ll,
    _["information"] = H,
    _["score"] = NumericVector(score.begin(), score.end()),
    _["iterations"] = iter,
    _["converged"] = converged
  );
}

// [[Rcpp::export]]
int ba_openmp_threads() {
  int n = 1;
#ifdef _OPENMP
  n = omp_get_max_threads();
#endif
  return n;
}
