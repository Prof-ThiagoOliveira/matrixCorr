// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>

using namespace Rcpp;

struct SubjectPoissonBlock {
  double y1 = 0.0;
  double y2 = 0.0;
  double n1 = 0.0;
  double n2 = 0.0;
  double log_factorial = 0.0;
};

static std::vector<SubjectPoissonBlock> aggregate_subject_blocks(
    const Rcpp::NumericVector& y,
    const Rcpp::IntegerVector& subject,
    const Rcpp::IntegerVector& method_code,
    const int n_subjects
) {
  const int n = y.size();
  std::vector<SubjectPoissonBlock> blocks(n_subjects);

  for (int r = 0; r < n; ++r) {
    if (!R_finite(y[r]) || y[r] < 0.0 ||
        IntegerVector::is_na(subject[r]) ||
        IntegerVector::is_na(method_code[r]) ||
        subject[r] < 1 || subject[r] > n_subjects ||
        method_code[r] < 1 || method_code[r] > 2) {
      Rcpp::stop("Invalid Poisson GLMM likelihood inputs.");
    }

    SubjectPoissonBlock& block = blocks[subject[r] - 1];
    if (method_code[r] == 1) {
      block.y1 += y[r];
      block.n1 += 1.0;
    } else {
      block.y2 += y[r];
      block.n2 += 1.0;
    }
    block.log_factorial += std::lgamma(y[r] + 1.0);
  }

  return blocks;
}

static std::vector<SubjectPoissonBlock> subject_blocks_from_vectors(
    const Rcpp::NumericVector& y1,
    const Rcpp::NumericVector& y2,
    const Rcpp::NumericVector& n1,
    const Rcpp::NumericVector& n2,
    const Rcpp::NumericVector& log_factorial
) {
  const int n_subjects = y1.size();
  if (y2.size() != n_subjects ||
      n1.size() != n_subjects ||
      n2.size() != n_subjects ||
      log_factorial.size() != n_subjects) {
    Rcpp::stop("Invalid Poisson GLMM likelihood inputs.");
  }

  std::vector<SubjectPoissonBlock> blocks(n_subjects);
  for (int s = 0; s < n_subjects; ++s) {
    if (!R_finite(y1[s]) || !R_finite(y2[s]) ||
        !R_finite(n1[s]) || !R_finite(n2[s]) ||
        !R_finite(log_factorial[s])) {
      Rcpp::stop("Invalid Poisson GLMM likelihood inputs.");
    }
    blocks[s].y1 = y1[s];
    blocks[s].y2 = y2[s];
    blocks[s].n1 = n1[s];
    blocks[s].n2 = n2[s];
    blocks[s].log_factorial = log_factorial[s];
  }
  return blocks;
}

static double log_sum_exp(const std::vector<double>& values) {
  double max_log = values[0];
  for (std::size_t i = 1; i < values.size(); ++i) {
    if (values[i] > max_log) max_log = values[i];
  }

  double sum_exp = 0.0;
  for (double value : values) {
    sum_exp += std::exp(value - max_log);
  }

  if (!std::isfinite(sum_exp) || sum_exp <= 0.0) return R_NegInf;
  return max_log + std::log(sum_exp);
}

struct PoissonPosterior {
  double loglik = R_NegInf;
  arma::vec mean;  // posterior mean of the random effect on each method
  bool ok = false;
};

// Marginal likelihood of one subject by adaptive Gauss-Hermite quadrature.
// The random effects on the two linear predictors are u = L z with z standard
// normal. The rule is centred at the posterior mode of z and scaled by the
// curvature there, so its accuracy does not depend on the size of the counts.
static PoissonPosterior integrate_subject(
    const SubjectPoissonBlock& block,
    const double beta0,
    const double beta_method,
    const arma::mat& L,
    const Rcpp::NumericVector& gh_nodes,
    const Rcpp::NumericVector& gh_weights
) {
  PoissonPosterior out;
  const arma::uword d = L.n_cols;
  const arma::vec total = {block.y1, block.y2};
  const arma::vec exposure = {block.n1, block.n2};
  const arma::vec offset = {beta0, beta0 + beta_method};

  auto log_joint = [&](const arma::vec& z) {
    const arma::vec eta = offset + L * z;
    const double value = arma::dot(total, eta) - arma::dot(exposure, arma::exp(eta)) -
      block.log_factorial - 0.5 * arma::dot(z, z);
    return std::isfinite(value) ? value : R_NegInf;
  };
  auto negative_hessian = [&](const arma::vec& z) {
    const arma::vec rate = exposure % arma::exp(offset + L * z);
    return arma::mat(arma::eye(d, d) + L.t() * arma::diagmat(rate) * L);
  };

  // The log joint density is strictly concave, so damped Newton steps reach its
  // only mode.
  arma::vec mode(d, arma::fill::zeros);
  double current = log_joint(mode);
  if (!std::isfinite(current)) return out;
  bool found = false;
  for (int iter = 0; iter < 200 && !found; ++iter) {
    const arma::vec rate = exposure % arma::exp(offset + L * mode);
    const arma::vec gradient = L.t() * (total - rate) - mode;
    arma::mat root;
    if (!arma::chol(root, negative_hessian(mode))) return out;
    const arma::mat half = arma::inv(arma::trimatu(root));
    const arma::vec step = half * (half.t() * gradient);
    // Half the squared distance to the mode in posterior standard deviations.
    if (arma::dot(gradient, step) < 1e-10) {
      found = true;
      break;
    }
    double fraction = 1.0;
    double proposed = log_joint(mode + step);
    while (!(proposed >= current) && fraction > 1e-10) {
      fraction *= 0.5;
      proposed = log_joint(mode + fraction * step);
    }
    if (!(proposed >= current)) {
      return out;
    }
    mode += fraction * step;
    current = proposed;
  }
  if (!found) return out;

  arma::mat root;
  if (!arma::chol(root, negative_hessian(mode))) return out;
  const arma::mat spread = std::sqrt(2.0) * arma::inv(arma::trimatu(root));
  const int Q = gh_nodes.size();
  const int n_terms = d == 1u ? Q : Q * Q;
  std::vector<double> log_terms(n_terms);
  arma::mat effects(2, n_terms);
  for (int k = 0; k < n_terms; ++k) {
    arma::vec x(d);
    double log_weight = 0.0;
    int index = k;
    for (arma::uword j = 0; j < d; ++j, index /= Q) {
      x[j] = gh_nodes[index % Q];
      log_weight += std::log(gh_weights[index % Q]) + x[j] * x[j];
    }
    const arma::vec z = mode + spread * x;
    log_terms[k] = log_weight + log_joint(z);
    effects.col(k) = L * z;
  }
  const double log_sum = log_sum_exp(log_terms);
  if (!std::isfinite(log_sum)) return out;
  out.loglik = log_sum - 0.5 * static_cast<double>(d) * std::log(M_PI) -
    arma::accu(arma::log(root.diag()));

  out.mean.zeros(2);
  double mass = 0.0;
  for (int k = 0; k < n_terms; ++k) {
    const double weight = std::exp(log_terms[k] - log_sum);
    out.mean += weight * effects.col(k);
    mass += weight;
  }
  out.mean /= mass;
  out.ok = true;
  return out;
}

// Returns false when the parameters do not define a proper random-effect
// covariance.
static bool random_effect_root(const Rcpp::NumericVector& par,
                               const bool include_subject_method,
                               arma::mat& L) {
  if (par.size() != (include_subject_method ? 4 : 3)) {
    Rcpp::stop("Invalid Poisson GLMM likelihood inputs.");
  }
  for (double value : par) if (!std::isfinite(value)) return false;
  const double subject = std::exp(2.0 * par[2]);
  if (!std::isfinite(subject) || subject <= 0.0) return false;
  if (!include_subject_method) {
    L = arma::mat(2, 1, arma::fill::value(std::sqrt(subject)));
    return true;
  }
  const double interaction = std::exp(2.0 * par[3]);
  if (!std::isfinite(interaction) || interaction <= 0.0) return false;
  // Subject and subject by method effects enter each linear predictor as a sum.
  const double l11 = std::sqrt(subject + interaction);
  const double l21 = subject / l11;
  L = {{l11, 0.0},
       {l21, std::sqrt(interaction * (2.0 * subject + interaction)) / l11}};
  return true;
}

static void check_quadrature_rule(const Rcpp::NumericVector& gh_nodes,
                                  const Rcpp::NumericVector& gh_weights) {
  if (gh_nodes.size() != gh_weights.size() || gh_nodes.size() < 3) {
    Rcpp::stop("Gauss-Hermite nodes and weights must have matching length >= 3.");
  }
}

// [[Rcpp::export]]
Rcpp::List ccc_glmm_poisson_prepare_blocks_cpp(
    Rcpp::NumericVector y,
    Rcpp::IntegerVector subject,
    Rcpp::IntegerVector method_code,
    int n_subjects
) {
  const int n = y.size();
  if (subject.size() != n || method_code.size() != n) {
    Rcpp::stop("Invalid Poisson GLMM likelihood inputs.");
  }
  if (n_subjects < 1) {
    Rcpp::stop("n_subjects must be positive.");
  }

  const std::vector<SubjectPoissonBlock> blocks =
      aggregate_subject_blocks(y, subject, method_code, n_subjects);
  Rcpp::NumericVector y1(n_subjects);
  Rcpp::NumericVector y2(n_subjects);
  Rcpp::NumericVector n1(n_subjects);
  Rcpp::NumericVector n2(n_subjects);
  Rcpp::NumericVector log_factorial(n_subjects);
  for (int s = 0; s < n_subjects; ++s) {
    y1[s] = blocks[s].y1;
    y2[s] = blocks[s].y2;
    n1[s] = blocks[s].n1;
    n2[s] = blocks[s].n2;
    log_factorial[s] = blocks[s].log_factorial;
  }

  return Rcpp::List::create(
    Rcpp::Named("y1") = y1,
    Rcpp::Named("y2") = y2,
    Rcpp::Named("n1") = n1,
    Rcpp::Named("n2") = n2,
    Rcpp::Named("log_factorial") = log_factorial
  );
}

// [[Rcpp::export]]
double ccc_glmm_poisson_ghq_nll_blocks_cpp(
    Rcpp::NumericVector par,
    Rcpp::NumericVector y1,
    Rcpp::NumericVector y2,
    Rcpp::NumericVector n1,
    Rcpp::NumericVector n2,
    Rcpp::NumericVector log_factorial,
    bool include_subject_method,
    Rcpp::NumericVector gh_nodes,
    Rcpp::NumericVector gh_weights
) {
  check_quadrature_rule(gh_nodes, gh_weights);
  const std::vector<SubjectPoissonBlock> blocks =
      subject_blocks_from_vectors(y1, y2, n1, n2, log_factorial);
  arma::mat L;
  if (!random_effect_root(par, include_subject_method, L)) return R_PosInf;

  double total_loglik = 0.0;
  for (const SubjectPoissonBlock& block : blocks) {
    const PoissonPosterior subject =
      integrate_subject(block, par[0], par[1], L, gh_nodes, gh_weights);
    if (!subject.ok) return R_PosInf;
    total_loglik += subject.loglik;
  }
  return -total_loglik;
}

// Posterior means of the random effects on each linear predictor, one row per
// subject and one column per method.
// [[Rcpp::export]]
arma::mat ccc_glmm_poisson_posterior_cpp(
    Rcpp::NumericVector par,
    Rcpp::NumericVector y1,
    Rcpp::NumericVector y2,
    Rcpp::NumericVector n1,
    Rcpp::NumericVector n2,
    Rcpp::NumericVector log_factorial,
    bool include_subject_method,
    Rcpp::NumericVector gh_nodes,
    Rcpp::NumericVector gh_weights
) {
  check_quadrature_rule(gh_nodes, gh_weights);
  const std::vector<SubjectPoissonBlock> blocks =
      subject_blocks_from_vectors(y1, y2, n1, n2, log_factorial);
  arma::mat out(blocks.size(), 2);
  out.fill(NA_REAL);
  arma::mat L;
  if (!random_effect_root(par, include_subject_method, L)) return out;
  for (std::size_t s = 0; s < blocks.size(); ++s) {
    const PoissonPosterior subject =
      integrate_subject(blocks[s], par[0], par[1], L, gh_nodes, gh_weights);
    if (subject.ok) out.row(s) = subject.mean.t();
  }
  return out;
}
