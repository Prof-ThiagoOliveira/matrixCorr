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

// Gauss-Hermite nodes with the log weights of the rule that integrates against
// the standard normal density after recentring.
struct QuadratureRule {
  std::vector<double> node;
  std::vector<double> log_weight;

  QuadratureRule() : node(1, 0.0), log_weight(1, 0.0) {}
  QuadratureRule(const Rcpp::NumericVector& nodes, const Rcpp::NumericVector& weights)
      : node(nodes.begin(), nodes.end()), log_weight(nodes.size()) {
    for (std::size_t i = 0; i < node.size(); ++i) {
      log_weight[i] = std::log(weights[i]) + node[i] * node[i];
    }
  }
};

// Lower triangular map from standard normal z to the random effects on the two
// linear predictors. A single shared effect has a zero second column.
struct EffectRoot {
  double l[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
  bool single = true;
};

struct PoissonPosterior {
  double loglik = R_NegInf;
  double mean[2] = {NA_REAL, NA_REAL};  // posterior mean of the effect on each method
  // Posterior means of the score residual y - rate on each method, alone and
  // multiplied by each coordinate of z.
  double residual[2] = {0.0, 0.0};
  double residual_z[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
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
    const EffectRoot& root,
    const QuadratureRule& first,
    const QuadratureRule& second
) {
  PoissonPosterior out;
  const double total[2] = {block.y1, block.y2};
  const double exposure[2] = {block.n1, block.n2};
  const double offset[2] = {beta0, beta0 + beta_method};
  const auto& l = root.l;

  auto log_joint = [&](const double z0, const double z1, double* rate) {
    double value = -block.log_factorial - 0.5 * (z0 * z0 + z1 * z1);
    for (int i = 0; i < 2; ++i) {
      const double eta = offset[i] + l[i][0] * z0 + l[i][1] * z1;
      rate[i] = exposure[i] * std::exp(eta);
      value += total[i] * eta - rate[i];
    }
    return std::isfinite(value) ? value : R_NegInf;
  };

  // The log joint density is strictly concave, so damped Newton steps reach its
  // only mode. The negative Hessian is factorised as R'R with R upper triangular.
  double mode[2] = {0.0, 0.0};
  double rate[2];
  double current = log_joint(0.0, 0.0, rate);
  if (!std::isfinite(current)) return out;
  double r00 = 1.0, r01 = 0.0, r11 = 1.0;
  bool found = false;
  for (int iter = 0; iter < 200; ++iter) {
    double h00 = 1.0, h01 = 0.0, h11 = 1.0;
    double gradient[2] = {-mode[0], -mode[1]};
    for (int i = 0; i < 2; ++i) {
      h00 += rate[i] * l[i][0] * l[i][0];
      h01 += rate[i] * l[i][0] * l[i][1];
      h11 += rate[i] * l[i][1] * l[i][1];
      gradient[0] += l[i][0] * (total[i] - rate[i]);
      gradient[1] += l[i][1] * (total[i] - rate[i]);
    }
    r00 = std::sqrt(h00);
    r01 = h01 / r00;
    const double remainder = h11 - r01 * r01;
    if (!std::isfinite(r00) || !std::isfinite(remainder) || remainder <= 0.0) return out;
    r11 = std::sqrt(remainder);
    const double half0 = gradient[0] / r00;
    const double half1 = (gradient[1] - r01 * half0) / r11;
    // Half the squared distance to the mode in posterior standard deviations.
    if (half0 * half0 + half1 * half1 < 1e-10) {
      found = true;
      break;
    }
    const double step1 = half1 / r11;
    const double step0 = (half0 - r01 * step1) / r00;
    double fraction = 1.0;
    double proposed_rate[2];
    double proposed = log_joint(mode[0] + step0, mode[1] + step1, proposed_rate);
    while (!(proposed >= current) && fraction > 1e-10) {
      fraction *= 0.5;
      proposed = log_joint(mode[0] + fraction * step0, mode[1] + fraction * step1, proposed_rate);
    }
    if (!(proposed >= current)) return out;
    mode[0] += fraction * step0;
    mode[1] += fraction * step1;
    rate[0] = proposed_rate[0];
    rate[1] = proposed_rate[1];
    current = proposed;
  }
  if (!found) return out;

  // Node coordinates are z = mode + sqrt(2) R^{-1} x.
  const double s00 = M_SQRT2 / r00;
  const double s11 = M_SQRT2 / r11;
  const double s01 = -r01 * s11 / r00;
  const std::size_t n_first = first.node.size();
  const std::size_t n_second = second.node.size();
  double mass = 0.0, z_mean[2] = {0.0, 0.0};
  for (std::size_t b = 0; b < n_second; ++b) {
    const double z1 = mode[1] + s11 * second.node[b];
    const double shift = mode[0] + s01 * second.node[b];
    for (std::size_t a = 0; a < n_first; ++a) {
      const double z0 = shift + s00 * first.node[a];
      // Terms are relative to the mode, where the integrand is largest up to
      // the quadrature weight.
      const double weight = std::exp(
        first.log_weight[a] + second.log_weight[b] + log_joint(z0, z1, rate) - current);
      if (weight <= 0.0) continue;
      mass += weight;
      z_mean[0] += weight * z0;
      z_mean[1] += weight * z1;
      for (int i = 0; i < 2; ++i) {
        const double residual = weight * (total[i] - rate[i]);
        out.residual[i] += residual;
        out.residual_z[i][0] += residual * z0;
        out.residual_z[i][1] += residual * z1;
      }
    }
  }
  if (!std::isfinite(mass) || mass <= 0.0) return out;
  out.loglik = current + std::log(mass) -
    (root.single ? 0.5 : 1.0) * std::log(M_PI) - std::log(r00) - std::log(r11);
  for (int i = 0; i < 2; ++i) {
    out.mean[i] = (l[i][0] * z_mean[0] + l[i][1] * z_mean[1]) / mass;
    out.residual[i] /= mass;
    out.residual_z[i][0] /= mass;
    out.residual_z[i][1] /= mass;
  }
  out.ok = true;
  return out;
}

// Returns false when the parameters do not define a proper random-effect
// covariance.
static bool random_effect_root(const Rcpp::NumericVector& par,
                               const bool include_subject_method,
                               EffectRoot& root) {
  if (par.size() != (include_subject_method ? 4 : 3)) {
    Rcpp::stop("Invalid Poisson GLMM likelihood inputs.");
  }
  for (double value : par) if (!std::isfinite(value)) return false;
  const double subject = std::exp(2.0 * par[2]);
  if (!std::isfinite(subject) || subject <= 0.0) return false;
  if (!include_subject_method) {
    root.l[0][0] = root.l[1][0] = std::sqrt(subject);
    return true;
  }
  const double interaction = std::exp(2.0 * par[3]);
  if (!std::isfinite(interaction) || interaction <= 0.0) return false;
  // Subject and subject by method effects enter each linear predictor as a sum.
  const double l11 = std::sqrt(subject + interaction);
  root.l[0][0] = l11;
  root.l[1][0] = subject / l11;
  root.l[1][1] = std::sqrt(interaction * (2.0 * subject + interaction)) / l11;
  root.single = false;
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

// Negative log-likelihood followed by its gradient. By Fisher's identity the
// gradient is the posterior mean of the complete-data score, evaluated with the
// nodes that give the likelihood, so one pass over the subjects gives both.
// [[Rcpp::export]]
Rcpp::NumericVector ccc_glmm_poisson_ghq_value_gradient_cpp(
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
  Rcpp::NumericVector out(par.size() + 1, NA_REAL);
  out[0] = R_PosInf;
  EffectRoot root;
  if (!random_effect_root(par, include_subject_method, root)) return out;

  const QuadratureRule rule(gh_nodes, gh_weights);
  const QuadratureRule second = root.single ? QuadratureRule() : rule;
  double total_loglik = 0.0;
  double residual[2] = {0.0, 0.0};
  double residual_z[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
  for (const SubjectPoissonBlock& block : blocks) {
    const PoissonPosterior subject =
      integrate_subject(block, par[0], par[1], root, rule, second);
    if (!subject.ok) return out;
    total_loglik += subject.loglik;
    for (int i = 0; i < 2; ++i) {
      residual[i] += subject.residual[i];
      for (int j = 0; j < 2; ++j) residual_z[i][j] += subject.residual_z[i][j];
    }
  }

  out[0] = -total_loglik;
  out[1] = -(residual[0] + residual[1]);
  out[2] = -residual[1];
  const auto& l = root.l;
  if (root.single) {
    out[3] = -(l[0][0] * residual_z[0][0] + l[1][0] * residual_z[1][0]);
    return out;
  }
  // Derivatives of the root with respect to each log standard deviation.
  const double variance[2] = {std::exp(2.0 * par[2]), std::exp(2.0 * par[3])};
  for (int k = 0; k < 2; ++k) {
    const double d00 = variance[k] / l[0][0];
    const double d10 = (k == 0 ? 2.0 * variance[0] / l[0][0] : 0.0) - l[1][0] * d00 / l[0][0];
    const double d11 = (l[0][0] * d00 - l[1][0] * d10) / l[1][1];
    out[3 + k] = -(d00 * residual_z[0][0] + d10 * residual_z[1][0] + d11 * residual_z[1][1]);
  }
  return out;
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
  return ccc_glmm_poisson_ghq_value_gradient_cpp(
    par, y1, y2, n1, n2, log_factorial, include_subject_method, gh_nodes, gh_weights)[0];
}

// [[Rcpp::export]]
Rcpp::NumericVector ccc_glmm_poisson_ghq_gradient_cpp(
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
  const Rcpp::NumericVector both = ccc_glmm_poisson_ghq_value_gradient_cpp(
    par, y1, y2, n1, n2, log_factorial, include_subject_method, gh_nodes, gh_weights);
  return Rcpp::NumericVector(both.begin() + 1, both.end());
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
  EffectRoot root;
  if (!random_effect_root(par, include_subject_method, root)) return out;
  const QuadratureRule rule(gh_nodes, gh_weights);
  const QuadratureRule second = root.single ? QuadratureRule() : rule;
  for (std::size_t s = 0; s < blocks.size(); ++s) {
    const PoissonPosterior subject =
      integrate_subject(blocks[s], par[0], par[1], root, rule, second);
    if (subject.ok) {
      out(s, 0) = subject.mean[0];
      out(s, 1) = subject.mean[1];
    }
  }
  return out;
}
