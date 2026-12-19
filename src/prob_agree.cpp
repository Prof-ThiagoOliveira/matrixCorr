// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

namespace {

inline double clamp01(double x) {
  if (!std::isfinite(x)) return NA_REAL;
  if (x < 0.0) return 0.0;
  if (x > 1.0) return 1.0;
  return x;
}

inline double pnorm_std(double x) {
  return R::pnorm(x, 0.0, 1.0, 1, 0);
}

inline double dnorm_std(double x) {
  return R::dnorm(x, 0.0, 1.0, 0);
}

inline double inv_link(double eta, int link_code) {
  if (link_code == 0) return eta;
  if (link_code == 1) {
    if (eta >= 0.0) {
      const double z = std::exp(-eta);
      return 1.0 / (1.0 + z);
    }
    const double z = std::exp(eta);
    return z / (1.0 + z);
  }
  return pnorm_std(eta);
}

inline double deriv_link(double eta, int link_code) {
  if (link_code == 0) return 1.0;
  if (link_code == 1) {
    const double p = inv_link(eta, link_code);
    return p * (1.0 - p);
  }
  return dnorm_std(eta);
}

inline double theta_from_diff(double diff, double se, double lower, double upper) {
  if (!std::isfinite(diff) || !std::isfinite(se) ||
      !std::isfinite(lower) || !std::isfinite(upper)) {
    return NA_REAL;
  }
  if (se == 0.0) {
    return (diff >= lower && diff <= upper) ? 1.0 : 0.0;
  }
  const double z_l = (lower - diff) / se;
  const double z_u = (upper - diff) / se;
  return clamp01(pnorm_std(z_u) - pnorm_std(z_l));
}

inline double se_from_var(double var) {
  if (!std::isfinite(var)) return NA_REAL;
  if (var < 0.0) {
    if (var > -1e-12) var = 0.0;
    else return NA_REAL;
  }
  return std::sqrt(std::max(0.0, var));
}

inline double variance_quad(const arma::vec& g1,
                            const arma::vec& g2,
                            const arma::mat& vcov1,
                            const arma::mat& vcov2,
                            const arma::mat& cov12) {
  return arma::as_scalar(g1.t() * vcov1 * g1) +
    arma::as_scalar(g2.t() * vcov2 * g2) -
    2.0 * arma::as_scalar(g1.t() * cov12 * g2);
}

inline double theta_from_betas(const arma::rowvec& x1, const arma::rowvec& x2,
                               const arma::vec& beta1,
                               const arma::vec& beta2,
                               const arma::mat& vcov1,
                               const arma::mat& vcov2,
                               const arma::mat& cov12,
                               int link_code,
                               double lower,
                               double upper) {
  const double eta1 = arma::as_scalar(x1 * beta1);
  const double eta2 = arma::as_scalar(x2 * beta2);
  const double est1 = inv_link(eta1, link_code);
  const double est2 = inv_link(eta2, link_code);
  arma::vec g1 = (deriv_link(eta1, link_code) * x1).t();
  arma::vec g2 = (deriv_link(eta2, link_code) * x2).t();
  const double se = se_from_var(variance_quad(g1, g2, vcov1, vcov2, cov12));
  return theta_from_diff(est1 - est2, se, lower, upper);
}

struct GlmFit {
  arma::vec beta;
  arma::mat vcov;
  int n_obs;
  bool converged;
  int iterations;
  double center, scale;
};

inline GlmFit fit_binomial_curve(const arma::vec& y,
                                 const arma::vec& x,
                                 int link_code,
                                 int max_iter,
                                 double tol) {
  const int n = y.n_elem;
  arma::mat X(n, 2);
  X.col(0).ones();
  const double center = arma::mean(x);
  const double scale = arma::stddev(x);
  if (!(scale > 0.0)) stop("The predictor must vary within each group.");
  X.col(1) = (x - center) / scale;
  arma::vec beta(2, arma::fill::zeros);
  const double ybar = std::min(1.0 - 1e-6, std::max(1e-6, arma::mean(y)));
  beta[0] = link_code == 1 ? std::log(ybar / (1.0 - ybar)) : R::qnorm(ybar, 0.0, 1.0, 1, 0);
  bool converged = false;
  int iter = 0;
  arma::mat xtwx(2, 2, arma::fill::zeros);

  for (iter = 0; iter < max_iter; ++iter) {
    arma::vec eta = X * beta;
    arma::vec z(n), w(n);
    for (int i = 0; i < n; ++i) {
      double mu = inv_link(eta[i], link_code);
      mu = std::min(1.0 - 1e-8, std::max(1e-8, mu));
      double deta = deriv_link(eta[i], link_code);
      deta = std::max(1e-10, deta);
      w[i] = (deta * deta) / (mu * (1.0 - mu));
      z[i] = eta[i] + (y[i] - mu) / deta;
    }
    const arma::vec root = arma::sqrt(w);
    arma::vec beta_new;
    const bool ok = arma::solve(beta_new, X.each_col() % root, z % root,
                                arma::solve_opts::no_approx);
    if (!ok || !beta_new.is_finite()) {
      stop("Binomial reliability model fit failed because the information matrix is singular.");
    }
    if (arma::max(arma::abs(beta_new - beta)) < tol) {
      beta = beta_new;
      converged = true;
      ++iter;
      break;
    }
    beta = beta_new;
  }

  arma::vec eta = X * beta;
  arma::vec w(n);
  for (int i = 0; i < n; ++i) {
    double mu = inv_link(eta[i], link_code);
    mu = std::min(1.0 - 1e-8, std::max(1e-8, mu));
    double deta = deriv_link(eta[i], link_code);
    deta = std::max(1e-10, deta);
    w[i] = (deta * deta) / (mu * (1.0 - mu));
  }
  arma::mat Xw = X.each_col() % w;
  xtwx = X.t() * Xw;
  arma::mat vcov;
  bool ok = arma::inv_sympd(vcov, xtwx);
  if (!ok || !vcov.is_finite()) {
    stop("Binomial reliability model fit failed because the information matrix is singular.");
  }

  return GlmFit{beta, vcov, n, converged, iter, center, scale};
}

} // namespace

// [[Rcpp::export]]
Rcpp::List prob_agree_fit_cpp(const Rcpp::NumericVector& response,
                              const Rcpp::NumericVector& predictor,
                              const Rcpp::IntegerVector& group,
                              const Rcpp::NumericVector& eval_predictor,
                              int link_code,
                              const Rcpp::NumericVector& lower,
                              const Rcpp::NumericVector& upper,
                              bool ci,
                              int ci_method,
                              double conf_level,
                              int max_iter,
                              double tol) {
  const int n = response.size();
  if (predictor.size() != n || group.size() != n) {
    stop("response, predictor, and group must have the same length.");
  }
  const int groups = Rcpp::max(group);
  if (groups < 2 || groups > n) stop("Invalid group count.");
  std::vector<std::vector<double>> xs(groups), ys(groups);
  for (int i = 0; i < n; ++i) {
    const int k = group[i];
    if (k < 1 || k > groups || !std::isfinite(predictor[i]) ||
        (response[i] != 0 && response[i] != 1)) stop("Invalid curve input.");
    xs[k-1].push_back(predictor[i]);
    ys[k-1].push_back(response[i]);
  }
  std::vector<GlmFit> fits;
  for (int k = 0; k < groups; ++k) {
    if (xs[k].size() < 3) stop("Each group must contain at least three complete observations.");
    arma::vec y(ys[k]);
    if (y.min() == y.max()) stop("Each group must contain both response outcomes (0 and 1) to fit a reliability curve.");
    fits.push_back(fit_binomial_curve(y, arma::vec(xs[k]), link_code, max_iter, tol));
  }
  auto compare = [&](const GlmFit& fit1, const GlmFit& fit2) {
  const int m = eval_predictor.size();
  if (lower.size() != m || upper.size() != m) {
    stop("Tolerance vectors must have length equal to eval_predictor.");
  }
  NumericVector est1(m), est2(m), diff(m), se_diff(m), se_theta(m, NA_REAL),
    theta(m), lwr(m, NA_REAL), upr(m, NA_REAL);
  const double alpha = 1.0 - conf_level;
  const double crit = R::qnorm(1.0 - alpha / 2.0, 0.0, 1.0, 1, 0);
  arma::mat cov12(2, 2, arma::fill::zeros);

  for (int i = 0; i < m; ++i) {
    const arma::rowvec x1 = {1.0, (eval_predictor[i] - fit1.center) / fit1.scale};
    const arma::rowvec x2 = {1.0, (eval_predictor[i] - fit2.center) / fit2.scale};
    const double eta1 = arma::as_scalar(x1 * fit1.beta);
    const double eta2 = arma::as_scalar(x2 * fit2.beta);
    est1[i] = inv_link(eta1, link_code);
    est2[i] = inv_link(eta2, link_code);
    diff[i] = est1[i] - est2[i];
    arma::vec g1 = (deriv_link(eta1, link_code) * x1).t();
    arma::vec g2 = (deriv_link(eta2, link_code) * x2).t();
    se_diff[i] = se_from_var(variance_quad(g1, g2, fit1.vcov, fit2.vcov, cov12));
    theta[i] = theta_from_diff(diff[i], se_diff[i], lower[i], upper[i]);

    if (ci_method == 1 && std::isfinite(theta[i])) {
      arma::vec grad(4, arma::fill::zeros);
      for (int j = 0; j < 2; ++j) {
        const double step1 = std::max(1e-6, std::abs(fit1.beta[j]) * 1e-5);
        arma::vec bp = fit1.beta;
        arma::vec bm = fit1.beta;
        bp[j] += step1;
        bm[j] -= step1;
        const double tp = theta_from_betas(x1, x2, bp, fit2.beta, fit1.vcov, fit2.vcov, cov12, link_code, lower[i], upper[i]);
        const double tm = theta_from_betas(x1, x2, bm, fit2.beta, fit1.vcov, fit2.vcov, cov12, link_code, lower[i], upper[i]);
        grad[j] = (tp - tm) / (2.0 * step1);

        const double step2 = std::max(1e-6, std::abs(fit2.beta[j]) * 1e-5);
        bp = fit2.beta;
        bm = fit2.beta;
        bp[j] += step2;
        bm[j] -= step2;
        const double tp2 = theta_from_betas(x1, x2, fit1.beta, bp, fit1.vcov, fit2.vcov, cov12, link_code, lower[i], upper[i]);
        const double tm2 = theta_from_betas(x1, x2, fit1.beta, bm, fit1.vcov, fit2.vcov, cov12, link_code, lower[i], upper[i]);
        grad[2 + j] = (tp2 - tm2) / (2.0 * step2);
      }
      arma::mat sigma(4, 4, arma::fill::zeros);
      sigma.submat(0, 0, 1, 1) = fit1.vcov;
      sigma.submat(2, 2, 3, 3) = fit2.vcov;
      se_theta[i] = se_from_var(arma::as_scalar(grad.t() * sigma * grad));
      if (ci && std::isfinite(se_theta[i])) {
        lwr[i] = clamp01(theta[i] - crit * se_theta[i]);
        upr[i] = clamp01(theta[i] + crit * se_theta[i]);
      }
    }
  }

  List out = List::create(
    _["predictor"] = clone(eval_predictor),
    _["prob_agree"] = theta
  );
  if (ci) {
    out["lwr.ci"] = lwr;
    out["upr.ci"] = upr;
  }
  // Only reported coefficients and their covariance need original units.
  auto report = [&](const GlmFit& f, const char* beta, const char* vcov) {
    arma::mat A = {{1.0, -f.center / f.scale}, {0.0, 1.0 / f.scale}};
    out[beta] = wrap(arma::vec(A * f.beta));
    out[vcov] = wrap(arma::mat(A * f.vcov * A.t()));
  };
  report(fit1, "beta1", "vcov1");
  report(fit2, "beta2", "vcov2");
  out["n1"] = fit1.n_obs;
  out["n2"] = fit2.n_obs;
  out["converged"] = LogicalVector::create(fit1.converged, fit2.converged);
  out["iterations"] = IntegerVector::create(fit1.iterations, fit2.iterations);
  return out;
  };
  List pairs(static_cast<R_xlen_t>(groups) * (groups - 1) / 2);
  R_xlen_t pos = 0;
  for (int i = 0; i < groups; ++i)
    for (int j = i + 1; j < groups; ++j) pairs[pos++] = compare(fits[i], fits[j]);
  return pairs;
}
