// Thiago de Paula Oliveira
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <unordered_map>
#include <map>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <cstdlib>
#include <cctype>
#include <string>

#include "matrixCorr_omp.h"
#include "blas_thread_guard.h"

#include "matrixCorr_detail.h"

using namespace Rcpp;
using namespace arma;

// ---- use helpers from matrixCorr_detail ----
using matrixCorr_detail::timeseries::ar1::make_Cinv_by_method;
using matrixCorr_detail::indexing::BySubject;
using matrixCorr_detail::indexing::reindex;
using matrixCorr_detail::indexing::group_by_subject;
using matrixCorr_detail::design::build_U_base;
using matrixCorr_detail::timeseries::kappas::clamp01;
using matrixCorr_detail::timeseries::kappas::kappa_g_weighted;

// =========================
// ==  helpers (thread guard)
// =========================
#ifdef _OPENMP
namespace detail_blas_guard {
using matrixCorr_detail::blas_guard::env_flag_true;
using matrixCorr_detail::blas_guard::BLASThreadGuard;

struct OMPThreadGuard {
  int saved_threads = 1;
  bool active = false;

  explicit OMPThreadGuard(int target = 1, bool enable = true) : active(enable) {
#ifdef _OPENMP
    if (!active) return;
    saved_threads = omp_get_max_threads();
    if (saved_threads != target) omp_set_num_threads(std::max(1, target));
#else
    (void)target;
#endif
  }

  ~OMPThreadGuard() {
#ifdef _OPENMP
    if (!active) return;
    omp_set_num_threads(std::max(1, saved_threads));
#endif
  }
};

using matrixCorr_detail::blas_guard::guard_disabled;

inline bool vc_blas_guard_enabled() {
  // This engine already forces its OpenMP region to a single thread. The
  // additional BLAS-runtime probing done by BLASThreadGuard has shown
  // platform-specific instability on Linux/FlexiBLAS builds, including the
  // repeated-measures REML segfault reproduced by inst/repro/
  // repro-ccc-vc-segfault.R. Keep the BLAS guard opt-in here instead of on by
  // default; other engines can continue to use the broader package-level
  // behavior.
  return env_flag_true("MATRIXCORR_ENABLE_VC_BLAS_GUARD");
}

inline bool vc_parallel_disabled() {
  return !env_flag_true("MATRIXCORR_ENABLE_PARALLEL_VC_CPP");
}

inline void harden_omp_runtime_once() {
  omp_set_dynamic(0);
#if defined(_OPENMP) && (_OPENMP >= 201307)
  omp_set_max_active_levels(1);
#else
  omp_set_nested(0);
#endif
}
} // namespace detail_blas_guard
#endif // _OPENMP

// =========================
// ==  restricted likelihood
// =========================
// The marginal covariance of one subject is
//   V = sum_j theta_j U_j U_j' + theta_e C,
// where U_j holds the columns of variance component j and C is the residual
// correlation. Component order is subject, subject by method, subject by time,
// one entry per extra column, and the residual variance last.
namespace {

struct RemlPattern {
  arma::mat U;
  arma::mat C;
  int count = 0;
  // Refreshed for every set of variance components.
  arma::mat Vinv;
  arma::mat T;      // Vinv U
  arma::mat CT;     // C T, kept only when C is not the identity
  arma::mat K;      // U' Vinv U
  double logdet = 0.0;
  bool ok = false;
};

struct RemlSubject {
  std::vector<int> rows;  // ordered by time
  std::vector<int> tim;
  std::vector<int> met;
  int pattern = 0;
  arma::mat X;
  arma::vec y;
};

// Subjects that share a covariance pattern and fixed effect design. Their
// responses enter the likelihood only through the mean and the scatter about
// it, so each likelihood evaluation costs one term per group.
struct RemlGroup {
  int pattern = 0;
  double count = 0.0;
  arma::mat X;
  arma::vec mean;     // average response
  arma::mat scatter;  // sum of (y - mean)(y - mean)'
};

struct RemlState {
  bool ok = false;
  double loglik = -arma::datum::inf;
  arma::vec beta;
  arma::mat fixed_vcov;
  arma::vec score;
  arma::mat information;
};

struct RemlFit {
  arma::vec theta;
  RemlState state;
  bool converged = false;
  int iterations = 0;
};

class RemlModel {
public:
  std::vector<RemlSubject> subjects;
  std::vector<RemlPattern> patterns;
  std::vector<RemlGroup> groups;
  std::vector<std::pair<int, int>> blocks;  // first and last column of U per component
  bool iid = true;
  int n = 0;
  int p = 0;
  int n_theta = 0;
  double start_variance = 0.0;
  // Components at which the pattern factors and the fixed effects stand. An
  // accepted step is evaluated again for its derivatives, and need not be
  // factorised twice.
  arma::vec factored;
  arma::vec fixed_beta;
  arma::mat fixed_vcov, fixed_root;
  double normal_logdet = 0.0;

  bool factored_at(const arma::vec& theta) const {
    return factored.n_elem == theta.n_elem &&
      std::equal(theta.begin(), theta.end(), factored.begin());
  }

  RemlModel(const arma::mat& X, const arma::vec& y, const BySubject& S,
            const arma::mat& Z, const int qZ, const int nm_re, const int nt_re,
            const int nm, const bool use_ar1, const double rho)
    : iid(!use_ar1), n(X.n_rows), p(X.n_cols) {
    int column = 0;
    blocks.emplace_back(column, column);
    ++column;
    if (nm_re > 0) { blocks.emplace_back(column, column + nm_re - 1); column += nm_re; }
    if (nt_re > 0) { blocks.emplace_back(column, column + nt_re - 1); column += nt_re; }
    for (int j = 0; j < qZ; ++j, ++column) blocks.emplace_back(column, column);
    n_theta = static_cast<int>(blocks.size()) + 1;

    std::map<std::string, int> seen;
    subjects.resize(S.rows.size());
    for (std::size_t i = 0; i < S.rows.size(); ++i) {
      RemlSubject& subject = subjects[i];
      const int n_i = static_cast<int>(S.rows[i].size());
      std::vector<int> ord(n_i);
      std::iota(ord.begin(), ord.end(), 0);
      // Missing times go last and ties keep the input order.
      std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) {
        const int ta = S.tim[i][a], tb = S.tim[i][b];
        if (ta < 0 || tb < 0) return ta >= 0 && tb < 0;
        return ta < tb;
      });
      subject.X.set_size(n_i, p);
      subject.y.set_size(n_i);
      std::string key;
      for (int k = 0; k < n_i; ++k) {
        const int row = S.rows[i][ord[k]];
        subject.rows.push_back(row);
        subject.tim.push_back(S.tim[i][ord[k]]);
        subject.met.push_back(nm > 0 ? S.met[i][ord[k]] : -1);
        subject.X.row(k) = X.row(row);
        subject.y[k] = y[row];
        key += std::to_string(subject.met[k]) + "," + std::to_string(subject.tim[k]) + ";";
        for (int j = 0; j < qZ; ++j) {
          const double z = Z(row, j);
          key.append(reinterpret_cast<const char*>(&z), sizeof(double));
        }
      }
      const auto found = seen.find(key);
      if (found != seen.end()) {
        subject.pattern = found->second;
      } else {
        subject.pattern = static_cast<int>(patterns.size());
        seen.emplace(key, subject.pattern);
        RemlPattern pattern;
        build_U_base(subject.met, subject.tim, nm_re, nt_re, pattern.U);
        if (qZ > 0) {
          arma::mat Zi(n_i, qZ);
          for (int k = 0; k < n_i; ++k) Zi.row(k) = Z.row(subject.rows[k]);
          pattern.U = arma::join_rows(pattern.U, Zi);
        }
        if (use_ar1) {
          arma::mat precision;
          make_Cinv_by_method(subject.tim, subject.met, nm, rho, precision);
          if (!arma::inv_sympd(pattern.C, precision)) {
            Rcpp::stop("The requested AR(1) correlation matrix is not positive definite.");
          }
        } else {
          pattern.C.eye(n_i, n_i);
        }
        patterns.push_back(std::move(pattern));
      }
      ++patterns[subject.pattern].count;
    }

    build_groups();

    arma::vec coefficients;
    if (!arma::solve(coefficients, X, y)) Rcpp::stop("Cannot estimate the fixed effects for REML.");
    start_variance = arma::accu(arma::square(y - X * coefficients)) /
      static_cast<double>(std::max(1, n - p));
  }

  void build_groups() {
    std::map<std::pair<int, std::string>, int> seen;
    std::vector<std::vector<int>> members;
    for (std::size_t i = 0; i < subjects.size(); ++i) {
      const RemlSubject& subject = subjects[i];
      const std::string design(reinterpret_cast<const char*>(subject.X.memptr()),
                               sizeof(double) * subject.X.n_elem);
      const auto key = std::make_pair(subject.pattern, design);
      const auto found = seen.find(key);
      if (found != seen.end()) {
        members[found->second].push_back(static_cast<int>(i));
      } else {
        seen.emplace(key, static_cast<int>(groups.size()));
        RemlGroup group;
        group.pattern = subject.pattern;
        group.X = subject.X;
        groups.push_back(std::move(group));
        members.push_back(std::vector<int>(1, static_cast<int>(i)));
      }
    }
    for (std::size_t g = 0; g < groups.size(); ++g) {
      RemlGroup& group = groups[g];
      group.count = static_cast<double>(members[g].size());
      group.mean.zeros(group.X.n_rows);
      for (const int i : members[g]) group.mean += subjects[i].y;
      group.mean /= group.count;
      group.scatter.zeros(group.X.n_rows, group.X.n_rows);
      for (const int i : members[g]) {
        const arma::vec centred = subjects[i].y - group.mean;
        group.scatter += centred * centred.t();
      }
    }
  }

  // Conditional residuals when the residual correlation is the identity.
  arma::vec conditional_residual(const RemlSubject& subject, const RemlFit& fit) const {
    return fit.theta[n_theta - 1] *
      (patterns[subject.pattern].Vinv * (subject.y - subject.X * fit.state.beta));
  }

  // Factorises every pattern at `theta` and solves for the fixed effects. Sums
  // run over a fixed number of subject blocks, so they do not depend on threads.
  bool factorise(const arma::vec& theta) {
    if (factored_at(theta)) return true;
    factored.reset();
    const int n_random = n_theta - 1;
    const int n_patterns = static_cast<int>(patterns.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(n_patterns > 1 && omp_get_max_threads() > 1)
#endif
    for (int g = 0; g < n_patterns; ++g) {
      RemlPattern& pattern = patterns[g];
      arma::vec weight(pattern.U.n_cols);
      for (int j = 0; j < n_random; ++j) {
        weight.subvec(blocks[j].first, blocks[j].second).fill(theta[j]);
      }
      arma::mat V = theta[n_random] * pattern.C;
      V += (pattern.U.each_row() % weight.t()) * pattern.U.t();
      arma::mat root;
      pattern.ok = arma::chol(root, arma::symmatu(V)) && arma::inv_sympd(pattern.Vinv, arma::symmatu(V));
      if (!pattern.ok) continue;
      pattern.logdet = 2.0 * arma::accu(arma::log(root.diag()));
      pattern.T = pattern.Vinv * pattern.U;
      pattern.K = pattern.U.t() * pattern.T;
    }
    for (const RemlPattern& pattern : patterns) {
      if (!pattern.ok || !std::isfinite(pattern.logdet)) return false;
    }

    const int m = static_cast<int>(groups.size());
    const int n_blocks = std::min(m, 64);
    std::vector<arma::mat> XVX(n_blocks, arma::mat(p, p, arma::fill::zeros));
    std::vector<arma::vec> XVy(n_blocks, arma::vec(p, arma::fill::zeros));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n_blocks > 1 && omp_get_max_threads() > 1)
#endif
    for (int b = 0; b < n_blocks; ++b) {
      for (int i = b; i < m; i += n_blocks) {
        const RemlGroup& group = groups[i];
        const arma::mat VX = patterns[group.pattern].Vinv * group.X;
        XVX[b] += group.count * (group.X.t() * VX);
        XVy[b] += VX.t() * (group.count * group.mean);
      }
    }
    for (int b = 1; b < n_blocks; ++b) { XVX[0] += XVX[b]; XVy[0] += XVy[b]; }
    const arma::mat normal = arma::symmatu(XVX[0]);
    arma::mat normal_root;
    if (!arma::chol(normal_root, normal) || !arma::inv_sympd(fixed_vcov, normal) ||
        !arma::chol(fixed_root, arma::symmatu(fixed_vcov), "lower")) return false;
    normal_logdet = 2.0 * arma::accu(arma::log(normal_root.diag()));
    fixed_beta = fixed_vcov * XVy[0];
    factored = theta;
    return true;
  }

  // Restricted log-likelihood with its score and expected information.
  RemlState evaluate(const arma::vec& theta, const bool derivatives) {
    RemlState out;
    if (!factorise(theta)) return out;
    out.beta = fixed_beta;
    out.fixed_vcov = fixed_vcov;
    const int n_random = n_theta - 1;
    const int m = static_cast<int>(groups.size());
    const int n_blocks = std::min(m, 64);
    if (derivatives && !iid) {
      const int n_patterns = static_cast<int>(patterns.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(n_patterns > 1 && omp_get_max_threads() > 1)
#endif
      for (int g = 0; g < n_patterns; ++g) patterns[g].CT = patterns[g].C * patterns[g].T;
    }

    struct Sums {
      double quadratic = 0.0;
      arma::vec forms;            // r' Vinv B_j Vinv r
      arma::mat crossed;          // tr(F X' Vinv B_j Vinv B_k Vinv X)
      std::vector<arma::mat> G;   // L' X' Vinv B_j Vinv X L, with F = LL'
    };
    std::vector<Sums> sums(n_blocks);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n_blocks > 1 && omp_get_max_threads() > 1)
#endif
    for (int b = 0; b < n_blocks; ++b) {
      Sums& sum = sums[b];
      if (derivatives) {
        sum.forms.zeros(n_theta);
        sum.crossed.zeros(n_theta, n_theta);
        sum.G.assign(n_theta, arma::mat(p, p, arma::fill::zeros));
      }
      for (int i = b; i < m; i += n_blocks) {
        const RemlGroup& group = groups[i];
        const RemlPattern& pattern = patterns[group.pattern];
        const double c = group.count;
        const arma::vec offset = group.mean - group.X * out.beta;
        // A group of one subject has no scatter, and its terms are quadratic
        // forms in u = Vinv r. Larger groups use the sum of r r' over the group.
        const bool single = c == 1.0;
        arma::vec u;
        arma::mat residuals;
        if (single) {
          u = pattern.Vinv * offset;
          sum.quadratic += arma::dot(offset, u);
        } else {
          residuals = group.scatter + c * (offset * offset.t());
          sum.quadratic += arma::accu(pattern.Vinv % residuals);
        }
        if (!derivatives) continue;

        const arma::mat XL = group.X * fixed_root;
        const arma::mat A = XL.t() * pattern.T;
        const arma::mat VXL = pattern.Vinv * XL;
        const arma::mat CVXL = iid ? VXL : arma::mat(pattern.C * VXL);
        const arma::mat TCVXL = pattern.T.t() * CVXL;
        // Sum of (U' u)(U' u)' with u = Vinv r, or U' u itself for one subject.
        const arma::vec Uu = single ? arma::vec(pattern.U.t() * u) : arma::vec();
        const arma::mat UU = single ? arma::mat() : arma::mat(pattern.T.t() * residuals * pattern.T);
        for (int j = 0; j < n_random; ++j) {
          const arma::span sj(blocks[j].first, blocks[j].second);
          const auto Aj = A.cols(blocks[j].first, blocks[j].second);
          sum.forms[j] += single ? arma::accu(arma::square(Uu(sj))) : arma::trace(UU(sj, sj));
          sum.G[j] += c * (Aj * Aj.t());
          for (int k = j; k < n_random; ++k) {
            const arma::span sk(blocks[k].first, blocks[k].second);
            sum.crossed(j, k) += c * arma::accu(
              (Aj * pattern.K(sj, sk)) % A.cols(blocks[k].first, blocks[k].second));
          }
          sum.crossed(j, n_random) += c * arma::accu(
            Aj.t() % TCVXL.rows(blocks[j].first, blocks[j].second));
        }
        if (single) {
          sum.forms[n_random] += iid ? arma::dot(u, u) : arma::dot(u, pattern.C * u);
        } else {
          // tr(Vinv C Vinv R), as the sum of Vinv R times the transpose of Vinv C.
          const arma::mat VR = pattern.Vinv * residuals;
          sum.forms[n_random] += iid ? arma::accu(VR % pattern.Vinv)
                                     : arma::accu(VR % (pattern.C * pattern.Vinv));
        }
        sum.G[n_random] += c * (VXL.t() * CVXL);
        sum.crossed(n_random, n_random) += c * arma::accu(CVXL % (pattern.Vinv * CVXL));
      }
    }
    for (int b = 1; b < n_blocks; ++b) {
      sums[0].quadratic += sums[b].quadratic;
      if (!derivatives) continue;
      sums[0].forms += sums[b].forms;
      sums[0].crossed += sums[b].crossed;
      for (int j = 0; j < n_theta; ++j) sums[0].G[j] += sums[b].G[j];
    }
    const Sums& sum = sums[0];

    double logdet = 0.0;
    for (const RemlPattern& pattern : patterns) logdet += pattern.count * pattern.logdet;
    out.loglik = -0.5 * (static_cast<double>(n - p) * std::log(2.0 * arma::datum::pi) +
      logdet + normal_logdet + sum.quadratic);
    if (!std::isfinite(out.loglik)) return out;

    if (derivatives) {
      arma::vec trace(n_theta, arma::fill::zeros);
      arma::mat gram(n_theta, n_theta, arma::fill::zeros);
      for (const RemlPattern& pattern : patterns) {
        const double w = pattern.count;
        const arma::mat& CT = iid ? pattern.T : pattern.CT;
        for (int j = 0; j < n_random; ++j) {
          const arma::span sj(blocks[j].first, blocks[j].second);
          trace[j] += w * arma::trace(pattern.K(sj, sj));
          for (int k = j; k < n_random; ++k) {
            const arma::span sk(blocks[k].first, blocks[k].second);
            gram(j, k) += w * arma::accu(arma::square(pattern.K(sj, sk)));
          }
          gram(j, n_random) += w * arma::accu(
            pattern.T.cols(blocks[j].first, blocks[j].second) %
            CT.cols(blocks[j].first, blocks[j].second));
        }
        const arma::mat CV = iid ? pattern.Vinv : arma::mat(pattern.C * pattern.Vinv);
        trace[n_random] += w * arma::trace(CV);
        gram(n_random, n_random) += w * arma::accu(CV % CV.t());
      }
      out.score.set_size(n_theta);
      out.information.set_size(n_theta, n_theta);
      for (int j = 0; j < n_theta; ++j) {
        out.score[j] = 0.5 * (sum.forms[j] - trace[j] + arma::trace(sum.G[j]));
        for (int k = j; k < n_theta; ++k) {
          out.information(j, k) = out.information(k, j) = 0.5 * (
            gram(j, k) - 2.0 * sum.crossed(j, k) + arma::accu(sum.G[j] % sum.G[k]));
        }
      }
      if (!out.score.is_finite() || !out.information.is_finite()) return out;
    }
    out.ok = true;
    return out;
  }

  RemlFit fit(const int max_iter, const double tol);
};

// Root B of the inverse information, so that the inverse is BB' on the
// identifiable subspace. Aliased components have no information of their own.
// `null` holds the directions that the data cannot separate.
void information_root(const arma::mat& information, arma::mat& root, arma::mat& null) {
  const arma::uword q = information.n_rows;
  arma::vec scale = arma::sqrt(arma::clamp(information.diag(), 0.0, arma::datum::inf));
  scale.replace(0.0, 1.0);
  arma::vec values;
  arma::mat vectors;
  const arma::mat scaled = arma::symmatu(information / (scale * scale.t()));
  if (q == 0 || !arma::eig_sym(values, vectors, scaled) || !(values.max() > 0.0)) {
    root.zeros(q, 0);
    null = arma::diagmat(scale);
    return;
  }
  const arma::uvec keep = arma::find(values > 1e-10 * values.max());
  const arma::uvec drop = arma::find(values <= 1e-10 * values.max());
  root = vectors.cols(keep);
  root.each_row() /= arma::sqrt(values(keep)).t();
  root.each_col() /= scale;
  null = vectors.cols(drop);
  null.each_col() /= scale;
}

// Fisher scoring step with the lower bounds handled by an active set. A
// component that would cross its bound stops there and the others are solved
// again conditional on that move.
arma::vec bounded_scoring_step(const RemlState& state, const arma::vec& theta,
                               const arma::vec& lower) {
  const arma::uword q = theta.n_elem;
  arma::vec step(q, arma::fill::zeros);
  arma::uvec free(q, arma::fill::ones);
  for (arma::uword j = 0; j < q; ++j) {
    if (theta[j] <= lower[j] && state.score[j] <= 0.0) free[j] = 0u;
  }
  for (arma::uword pass = 0; pass <= q; ++pass) {
    const arma::uvec active = arma::find(free == 1u);
    if (active.is_empty()) break;
    const arma::vec gradient = state.score - state.information * (step % (1.0 - arma::conv_to<arma::vec>::from(free)));
    arma::mat root, null;
    information_root(state.information(active, active), root, null);
    step(active) = root * (root.t() * gradient(active));
    bool crossed = false;
    for (arma::uword j : active) {
      if (theta[j] + step[j] < lower[j]) {
        step[j] = lower[j] - theta[j];
        free[j] = 0u;
        crossed = true;
      }
    }
    if (!crossed) break;
  }
  return step;
}

RemlFit RemlModel::fit(const int max_iter, const double tol) {
  RemlFit out;
  if (!(start_variance > 0.0) || !std::isfinite(start_variance)) {
    Rcpp::stop("The response has no residual variation around the fixed effects.");
  }
  arma::vec lower(n_theta, arma::fill::zeros);
  lower[n_theta - 1] = 1e-10 * start_variance;
  out.theta = arma::vec(n_theta, arma::fill::value(start_variance / n_theta));
  out.state = evaluate(out.theta, true);
  if (!out.state.ok) Rcpp::stop("Cannot evaluate the restricted likelihood at the starting values.");

  for (int iter = 0; iter < max_iter; ++iter) {
    out.iterations = iter + 1;
    const arma::vec step = bounded_scoring_step(out.state, out.theta, lower);
    const double allowance = 1e-12 * (1.0 + std::fabs(out.state.loglik));
    bool accepted = false;
    arma::vec candidate;
    double fraction = 1.0;
    for (int half = 0; half < 30 && !accepted; ++half, fraction *= 0.5) {
      candidate = arma::max(out.theta + fraction * step, lower);
      const RemlState trial = evaluate(candidate, false);
      accepted = trial.ok && trial.loglik >= out.state.loglik - allowance;
    }
    if (!accepted) {
      // No uphill move is representable, so the decrement decides.
      out.converged = arma::dot(out.state.score, step) < 1e-8;
      break;
    }
    const double change = arma::accu(arma::abs(step)) / arma::accu(out.theta);
    out.theta = candidate;
    out.state = evaluate(out.theta, true);
    if (!out.state.ok) Rcpp::stop("The restricted likelihood became singular during estimation.");
    if (change < tol) {
      out.converged = true;
      break;
    }
  }
  if (!out.converged) {
    // The last accepted step may have reached the maximum.
    const arma::vec step = bounded_scoring_step(out.state, out.theta, lower);
    out.converged = arma::accu(arma::abs(step)) / arma::accu(out.theta) < tol;
  }
  // Leave the pattern factors at the returned components. A rejected trial
  // moves them, otherwise the state is already the one at these components.
  if (!factored_at(out.theta)) out.state = evaluate(out.theta, true);
  return out;
}

} // namespace

// =================== main entry ===================
// [[Rcpp::export]]
Rcpp::List ccc_vc_cpp(
    Rcpp::NumericMatrix Xr,
    Rcpp::NumericVector yr,
    Rcpp::IntegerVector subject,
    Rcpp::IntegerVector method,
    Rcpp::IntegerVector time,
    int nm, int nt,
    int max_iter = 200,
    double tol = 1e-6,
    double conf_level = 0.95,
    int ci_mode = 2,
    Rcpp::Nullable<Rcpp::NumericMatrix> Lr = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericMatrix> auxDr = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericMatrix> Zr = R_NilValue,
    bool use_ar1 = false,
    double ar1_rho = 0.0,
    bool include_subj_method = true,
    bool include_subj_time = true,
    double sb_zero_tol = 0.0,
    bool eval_single_visit = false,
    Rcpp::Nullable<Rcpp::NumericVector> time_weights = R_NilValue,
    int metric_mode = 0,
    bool ll_only = false,
    bool need_loglik = true
) {
#ifdef _OPENMP
#ifndef MATRIXCORR_NO_BLAS_GUARD
  detail_blas_guard::harden_omp_runtime_once();
  detail_blas_guard::BLASThreadGuard _guard_one_thread_blas(
    1, detail_blas_guard::vc_blas_guard_enabled() && !detail_blas_guard::guard_disabled());
#endif
  detail_blas_guard::OMPThreadGuard _guard_one_thread_omp(
    1, detail_blas_guard::vc_parallel_disabled());
#endif

  const int n = yr.size();
  if (n <= 0) stop("ccc_vc_cpp requires at least one observation.");
  if (Xr.nrow() != n) stop("nrow(X) must match length(y)");
  if (Xr.ncol() <= 0) stop("ccc_vc_cpp requires at least one fixed-effect column.");
  if (subject.size() != n) stop("length(subject) mismatch");
  if (method.size()  && method.size()!=n)  stop("length(method) mismatch");
  if (time.size()    && time.size()!=n)    stop("length(time) mismatch");
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(yr[i])) stop("yr must contain only finite values.");
  }
  for (int j = 0; j < Xr.ncol(); ++j) {
    for (int i = 0; i < n; ++i) {
      if (!std::isfinite(Xr(i, j))) stop("Xr must contain only finite values.");
    }
  }
  if (nm < 0) stop("nm must be nonnegative.");
  if (nt < 0) stop("nt must be nonnegative.");

  const bool has_time = time.size() > 0;
  if (!has_time && include_subj_time) {
    stop("include_subj_time=TRUE requires a non-empty time vector.");
  }
  if (!has_time && !(nt == 0 || nt == 1)) {
    stop("When time is absent, nt must be 0 or 1.");
  }
  if (has_time && nt <= 0) {
    stop("A non-empty time vector requires nt >= 1.");
  }

  auto validate_codes = [&](const Rcpp::IntegerVector& x,
                            const char* name,
                            int expected_max,
                            bool allow_empty) {
    const int len = x.size();
    if (len == 0) {
      if (!allow_empty) stop("%s must not be empty.", name);
      return;
    }
    int max_code = 0;
    for (int i = 0; i < len; ++i) {
      const int v = x[i];
      if (v == NA_INTEGER || v <= 0) {
        stop("%s must contain positive non-missing integer codes.", name);
      }
      if (v > max_code) max_code = v;
    }
    std::vector<unsigned char> seen(static_cast<size_t>(max_code + 1), 0);
    for (int i = 0; i < len; ++i) {
      seen[static_cast<size_t>(x[i])] = 1;
    }
    for (int code = 1; code <= max_code; ++code) {
      if (!seen[static_cast<size_t>(code)]) {
        stop("%s must use contiguous 1..K integer codes.", name);
      }
    }
    if (expected_max >= 0 && max_code != expected_max) {
      stop("%s maximum (%d) must equal expected level count (%d).",
           name, max_code, expected_max);
    }
  };

  validate_codes(subject, "subject", -1, false);
  validate_codes(method, "method", nm, false);
  if (has_time) {
    validate_codes(time, "time", nt, false);
  }
  if (!has_time) {
    nt = 0;
    if (use_ar1) {
      Rcpp::stop("The requested AR(1) residual structure cannot be estimated because no time index was supplied.");
    }
  }

  arma::mat X(Xr.begin(), Xr.nrow(), Xr.ncol(), true);
  arma::vec y(yr.begin(), yr.size(), true);
  const int p = X.n_cols;

  // ---- parse time_weights
  std::vector<double> w_time;
  bool has_w_time = false;
  if (time_weights.isNotNull()) {
    if (!has_time) {
      Rcpp::stop("time_weights requires a non-empty time vector.");
    }
    Rcpp::NumericVector wR(time_weights.get());
    if (wR.size() > 0) {
      w_time.assign(wR.begin(), wR.end());
      if (static_cast<int>(w_time.size()) != nt) {
        Rcpp::stop("time_weights length (%d) must equal nt (%d) for this pair.",
                   static_cast<int>(w_time.size()), nt);
      }
      // normalise to sum=1 (R side already does it, but safe here)
      double s = 0.0;
      for (double v : w_time) {
        if (!std::isfinite(v) || v < 0.0) Rcpp::stop("time_weights must be finite and nonnegative.");
        s += v;
      }
      if (s <= 0.0) Rcpp::stop("time_weights sum must be positive.");
      for (double &v : w_time) v /= s;
      has_w_time = true;
    }
  }

  // Optional extra random effects Z
  arma::mat Z; int qZ = 0; bool has_extra = false;
  if (Zr.isNotNull()) {
    Rcpp::NumericMatrix Zrm = Zr.get();
    if (Zrm.ncol() > 0) {
      for (int j = 0; j < Zrm.ncol(); ++j) {
        for (int i = 0; i < Zrm.nrow(); ++i) {
          if (!std::isfinite(Zrm(i, j))) stop("Zr must contain only finite values.");
        }
      }
      Z = arma::mat(Zrm.begin(), Zrm.nrow(), Zrm.ncol(), true);
      if ((int)Z.n_rows != n) stop("Zr must have n rows");
      qZ = (int)Z.n_cols;
      has_extra = (qZ > 0);
    } else if (Zrm.nrow() > 0 && (int)Zrm.nrow() != n) {
      stop("Zr with zero columns must still have n rows.");
    }
  }

  if (use_ar1) {
    if (!std::isfinite(ar1_rho)) stop("ar1_rho is NA/NaN.");
    if (std::fabs(ar1_rho) >= 0.999) stop("ar1_rho must be in (-0.999,0.999).");
    if (nt == 0) stop("The requested AR(1) residual structure cannot be estimated because the time dimension is empty.");
  }

  // subject indexing
  std::vector<int> subj_idx; int m = 0;
  reindex(subject, subj_idx, m, NA_INTEGER);
  BySubject S = group_by_subject(subj_idx, method, time, m);

  // Included random blocks
  const int nm_re = include_subj_method ? nm : 0;
  const int nt_re = include_subj_time ? nt : 0;
  if (nt_re > 0 && !has_time) {
    stop("Subject-time random effects require a non-empty time vector.");
  }

  RemlModel model(X, y, S, Z, qZ, nm_re, nt_re, nm, use_ar1, ar1_rho);
  const RemlFit fit = model.fit(max_iter, tol);
  const int index_sab = nm_re > 0 ? 1 : -1;
  const int index_sag = nt_re > 0 ? 1 + (nm_re > 0) : -1;
  const int index_tau = 1 + (nm_re > 0) + (nt_re > 0);
  const int index_se = model.n_theta - 1;
  const double sa = fit.theta[0];
  const double sab = index_sab > 0 ? fit.theta[index_sab] : 0.0;
  const double sag = index_sag > 0 ? fit.theta[index_sag] : 0.0;
  const double se = fit.theta[index_se];
  const arma::vec tau2 = has_extra ? arma::vec(fit.theta.subvec(index_tau, index_tau + qZ - 1))
                                   : arma::vec();
  const arma::vec& beta = fit.state.beta;
  const arma::mat& VarFix = fit.state.fixed_vcov;
  const double reml_loglik = need_loglik || ll_only ? fit.state.loglik : NA_REAL;

  if (ll_only) {
    return Rcpp::List::create(
      _["reml_loglik"] = reml_loglik,
      _["converged"] = fit.converged
    );
  }

  // -------- SB & CCC & CI --------
  double SB = 0.0, varSB = 0.0;
  if (nm > 0 && Lr.isNotNull() && auxDr.isNotNull()) {
    Rcpp::NumericMatrix Lrm = Rcpp::as<Rcpp::NumericMatrix>(Lr);
    Rcpp::NumericMatrix Drm = Rcpp::as<Rcpp::NumericMatrix>(auxDr);
    if (Lrm.nrow() != p) stop("Lr row count must match ncol(X).");
    if (Lrm.ncol() <= 0) stop("Lr must have at least one column when method effects are present.");
    if (Drm.nrow() != Lrm.ncol() || Drm.ncol() != Lrm.ncol()) {
      stop("auxDr must be a square matrix with dimension ncol(Lr).");
    }
    for (int j = 0; j < Lrm.ncol(); ++j) {
      for (int i = 0; i < Lrm.nrow(); ++i) {
        if (!std::isfinite(Lrm(i, j))) stop("Lr must contain only finite values.");
      }
    }
    for (int j = 0; j < Drm.ncol(); ++j) {
      for (int i = 0; i < Drm.nrow(); ++i) {
        if (!std::isfinite(Drm(i, j))) stop("auxDr must contain only finite values.");
      }
    }
    arma::mat L(Lrm.begin(), X.n_cols, Lrm.ncol(), true);
    arma::mat auxD(Drm.begin(), Drm.nrow(), Drm.ncol(), true);
    // S_B is the between-method variance: for k methods it averages
    // (b_i - b_j)^2 over the k * (k - 1) ordered pairs. L holds each unordered
    // pair once per time block, so the divisor is twice its column count.
    // For two methods and one common difference d this gives d^2 / 2, the
    // method term in the denominator of Lin's CCC.
    const double den = 2.0 * static_cast<double>(Lrm.ncol());

    arma::vec difmed = L.t() * beta;
    arma::mat Afix   = L * auxD * L.t();
    double num = arma::as_scalar(difmed.t() * auxD * difmed) - arma::trace(Afix * VarFix);
    SB = std::max(num / den, 0.0);
    if (!std::isfinite(SB)) SB = 0.0;

    arma::mat AV = Afix * VarFix;
    double term1 = 2.0 * arma::trace(AV * AV);
    double term2 = 4.0 * arma::as_scalar(beta.t() * Afix * VarFix * Afix * beta);
    varSB = std::max((term1 + term2) / (den * den), 0.0);
    if (!std::isfinite(varSB) || varSB < 0.0) varSB = 0.0;
  }
  bool sb_fixed_zero = (!std::isfinite(SB) || SB <= sb_zero_tol);
  if (sb_fixed_zero) { SB = 0.0; varSB = 0.0; }

  // kappa factors for time-averaged CCC
  double kappa_g_bar = 1.0;
  double kappa_e_bar = 1.0;
  int    units = 0;

  if (!eval_single_visit) { // time-avg or weighted-avg
    if (nt > 0) {
      kappa_g_bar = 0.0;
      kappa_e_bar = 0.0;

      auto unit_kappas = [&](const std::vector<int>& times_obs)
        -> std::pair<double,double>
        {
          // unique observed time codes (0..nt-1), ignore negatives
          std::vector<int> tuniq;
          tuniq.reserve(times_obs.size());
          for (int t : times_obs) if (t >= 0) tuniq.push_back(t);
          if (tuniq.empty()) return {NAN, NAN};

          std::sort(tuniq.begin(), tuniq.end());
          tuniq.erase(std::unique(tuniq.begin(), tuniq.end()), tuniq.end());
          const int T = static_cast<int>(tuniq.size());

          std::vector<double> wsub(T, 1.0 / static_cast<double>(T));
          if (has_w_time) {
            // sub-weights for observed times, renormalised to 1
            double s = 0.0;
            for (int i = 0; i < T; ++i) s += w_time[tuniq[i]];
            if (s > 0.0) for (int i = 0; i < T; ++i) wsub[i] = w_time[tuniq[i]] / s;
          }
          const double kg = kappa_g_weighted(wsub);
          if (!use_ar1) return {kg, kg};
          // Residuals are correlated only within runs of adjacent visits, as in
          // the fitted residual correlation.
          double ke = 0.0;
          for (int i = 0; i < T; ++i) {
            ke += wsub[i] * wsub[i];
            double rho_lag = 1.0;
            for (int j = i + 1; j < T && tuniq[j] == tuniq[j - 1] + 1; ++j) {
              rho_lag *= ar1_rho;
              ke += 2.0 * wsub[i] * wsub[j] * rho_lag;
            }
          }
          return {kg, clamp01(ke)};
        };

      for (int i = 0; i < m; ++i) {
        const auto& met_i = S.met[i];
        const auto& tim_i = S.tim[i];

        if (nm > 0) {
          for (int l = 0; l < nm; ++l) {
            std::vector<int> times_obs; times_obs.reserve(tim_i.size());
            for (size_t k = 0; k < tim_i.size(); ++k){
              if (met_i[k] == l && tim_i[k] >= 0) times_obs.push_back(tim_i[k]);
              }

              auto kp = unit_kappas(times_obs);
              if (std::isfinite(kp.first) && std::isfinite(kp.second)) {
                kappa_g_bar += kp.first;
                kappa_e_bar += kp.second;
                ++units;
              }
          }
        } else { // no method factor: just per subject
          std::vector<int> times_obs; times_obs.reserve(tim_i.size());
          for (size_t k = 0; k < tim_i.size(); ++k) {
            if (tim_i[k] >= 0) times_obs.push_back(tim_i[k]);
            }

            auto kp = unit_kappas(times_obs);
            if (std::isfinite(kp.first) && std::isfinite(kp.second)) {
              kappa_g_bar += kp.first;
              kappa_e_bar += kp.second;
              ++units;
            }
        }
      }

      if (units > 0) {
        kappa_g_bar /= static_cast<double>(units);
        kappa_e_bar /= static_cast<double>(units);
      } else {
        kappa_g_bar = 1.0;
        kappa_e_bar = 1.0;
      }

      kappa_g_bar = clamp01(kappa_g_bar);
      kappa_e_bar = clamp01(kappa_e_bar);
    } else {
      // no time factor
      kappa_g_bar = 0.0;
      kappa_e_bar = 1.0;
    }
  }

  // Project the fitted extra design onto the same pair of summaries.
  arma::rowvec extra_cov_by_column(qZ, arma::fill::zeros);
  arma::rowvec extra_var_by_column(qZ, arma::fill::zeros);
  if (has_extra && metric_mode == 0 && nm == 2) {
    struct VisitDesign {
      arma::rowvec sum;
      int count = 0;
    };
    int paired_subjects = 0;
    for (int i = 0; i < m; ++i) {
      std::map<int, VisitDesign> visits[2];
      for (size_t j = 0; j < S.rows[i].size(); ++j) {
        const int visit_index = has_time ? S.tim[i][j] : 0;
        auto& visit = visits[S.met[i][j]][visit_index];
        if (visit.count == 0) visit.sum.zeros(qZ);
        visit.sum += Z.row(S.rows[i][j]);
        ++visit.count;
      }
      if (visits[0].empty() || visits[1].empty()) continue;
      arma::rowvec subject_cov(qZ, arma::fill::zeros);
      arma::rowvec subject_var(qZ, arma::fill::zeros);
      if (eval_single_visit) {
        double total_weight = 0.0;
        for (const auto& entry : visits[0]) {
          const auto other = visits[1].find(entry.first);
          if (other == visits[1].end()) continue;
          const double w = has_w_time ? w_time[entry.first] : 1.0;
          arma::rowvec z1 = entry.second.sum / entry.second.count;
          arma::rowvec z2 = other->second.sum / other->second.count;
          subject_cov += w * (z1 % z2);
          subject_var += w * 0.5 * (arma::square(z1) + arma::square(z2));
          total_weight += w;
        }
        if (total_weight <= 0.0) continue;
        subject_cov /= total_weight;
        subject_var /= total_weight;
      } else {
        arma::rowvec z[2] = {arma::rowvec(qZ, arma::fill::zeros),
                            arma::rowvec(qZ, arma::fill::zeros)};
        for (int method_index = 0; method_index < 2; ++method_index) {
          const auto& series = visits[method_index];
          double total_weight = 0.0;
          for (const auto& entry : series) {
            const double w = has_w_time ? w_time[entry.first] : 1.0;
            z[method_index] += (w / entry.second.count) * entry.second.sum;
            total_weight += w;
          }
          if (total_weight <= 0.0) {
            for (const auto& entry : series) {
              z[method_index] += entry.second.sum / entry.second.count;
            }
            total_weight = series.size();
          }
          z[method_index] /= total_weight;
        }
        subject_cov = z[0] % z[1];
        subject_var = 0.5 * (arma::square(z[0]) + arma::square(z[1]));
      }
      extra_cov_by_column += subject_cov;
      extra_var_by_column += subject_var;
      ++paired_subjects;
    }
    const double paired = paired_subjects > 0 ? paired_subjects : NA_REAL;
    extra_cov_by_column /= paired;
    extra_var_by_column /= paired;
  }
  const double extra_cov = has_extra ? arma::as_scalar(extra_cov_by_column * tau2) : 0.0;
  const double extra_var = has_extra ? arma::as_scalar(extra_var_by_column * tau2) : 0.0;

  const double sab_eff = include_subj_method ? sab : 0.0;
  const double sag_eff = include_subj_time ? sag : 0.0;
  const double sag_bar = (nt > 0 ? kappa_g_bar * sag_eff : 0.0);
  const double se_bar  = kappa_e_bar * se;
  const double Nnum = sa + sag_bar + extra_cov;
  const double denominator = sa + sab_eff + sag_bar + SB + se_bar + extra_var;
  const double ccc = Nnum / denominator;

  // Delta method. The variance components use the inverse expected REML
  // information. Their estimates are asymptotically independent of the fixed
  // effects, so the contribution of S_B is added.
  const double Dden = denominator > 0.0 ? denominator : NA_REAL;
  const double N_over_D2 = ccc / Dden;
  const double d_sa = (1.0 - ccc) / Dden;
  arma::vec gradient(model.n_theta, arma::fill::zeros);
  gradient[0] = d_sa;
  if (index_sab > 0) gradient[index_sab] = -N_over_D2;
  if (index_sag > 0) gradient[index_sag] = kappa_g_bar * d_sa;
  for (int j = 0; j < qZ; ++j) {
    gradient[index_tau + j] = extra_cov_by_column[j] / Dden - extra_var_by_column[j] * N_over_D2;
  }
  gradient[index_se] = -kappa_e_bar * N_over_D2;
  const double d_SB  = sb_fixed_zero ? 0.0 : -N_over_D2;

  arma::mat information_factor, information_null;
  information_root(fit.state.information, information_factor, information_null);
  auto identifiable = [&](const arma::vec& g) {
    if (information_null.n_cols == 0) return true;
    const arma::vec unresolved = information_null.t() * g;
    const arma::vec size = arma::abs(information_null).t() * arma::abs(g);
    for (arma::uword j = 0; j < unresolved.n_elem; ++j) {
      // At a zero coefficient the gradient can be exactly zero on the
      // aliased components. Allow for roundoff in the null eigenvector.
      const double roundoff = 64 * std::numeric_limits<double>::epsilon() *
        arma::norm(g) * arma::norm(information_null.col(j));
      if (std::abs(unresolved[j]) > 1e-6 * size[j] + roundoff) return false;
    }
    return true;
  };
  auto delta_se = [&](const arma::vec& g, const double g_SB) {
    const arma::vec projected = information_factor.t() * g;
    const double variance = arma::dot(projected, projected) + g_SB * g_SB * varSB;
    return std::isfinite(variance) ? std::sqrt(variance) : NA_REAL;
  };
  // A ratio that changes along a null direction has no unique point estimate.
  const bool ccc_identifiable = identifiable(gradient);
  bool target_identifiable = ccc_identifiable;
  const double se_ccc = target_identifiable && std::isfinite(ccc) ? delta_se(gradient, d_SB) : NA_REAL;
  const double alpha = 1.0 - std::min(std::max(conf_level, 0.0), 1.0);
  const double z = R::qnorm(1.0 - 0.5 * alpha, 0.0, 1.0, 1, 0);
  const double eps_c = 1e-12;
  auto expit = [](double x){ return 1.0 / (1.0 + std::exp(-x)); };
  const double ci_lower_domain = (has_extra && metric_mode == 0) ? -1.0 : 0.0;
  const double ci_domain_width = 1.0 - ci_lower_domain;
  auto clamp_ci = [&](double x) {
    if (!std::isfinite(x)) return NA_REAL;
    return std::min(1.0, std::max(ci_lower_domain, x));
  };
  auto order_ci = [&](double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b)) {
      return std::make_pair(NA_REAL, NA_REAL);
    }
    if (a <= b) return std::make_pair(a, b);
    return std::make_pair(b, a);
  };
  auto build_ci = [&](double estimate_in, double se_in) {
    const double se_safe = (std::isfinite(se_in) && se_in >= 0.0) ? se_in : NA_REAL;
    double raw_l = clamp_ci(estimate_in - z * se_safe);
    double raw_u = clamp_ci(estimate_in + z * se_safe);
    std::pair<double, double> raw_ord = order_ci(raw_l, raw_u);
    raw_l = raw_ord.first;
    raw_u = raw_ord.second;

    const double scaled = (estimate_in - ci_lower_domain) / ci_domain_width;
    double est_mid = std::isfinite(scaled)
      ? std::min(1.0 - eps_c, std::max(eps_c, scaled)) : NA_REAL;
    double phi = std::log(est_mid / (1.0 - est_mid));
    double se_phi = se_safe / (ci_domain_width * std::max(eps_c, est_mid * (1.0 - est_mid)));
    double logit_l = clamp_ci(ci_lower_domain + ci_domain_width * expit(phi - z * se_phi));
    double logit_u = clamp_ci(ci_lower_domain + ci_domain_width * expit(phi + z * se_phi));
    std::pair<double, double> logit_ord = order_ci(logit_l, logit_u);
    logit_l = logit_ord.first;
    logit_u = logit_ord.second;

    // Fisher z: z = atanh(estimate) with se_z = se / (1 - estimate^2), limits
    // back transformed with tanh and floored at the lower end of the domain.
    const double est_z = std::isfinite(estimate_in)
      ? std::min(1.0 - eps_c, std::max(-1.0 + eps_c, estimate_in)) : NA_REAL;
    const double z_hat = std::atanh(est_z);
    const double se_z = se_safe / (1.0 - est_z * est_z);
    double fisher_l = clamp_ci(std::tanh(z_hat - z * se_z));
    double fisher_u = clamp_ci(std::tanh(z_hat + z * se_z));
    std::pair<double, double> fisher_ord = order_ci(fisher_l, fisher_u);
    fisher_l = fisher_ord.first;
    fisher_u = fisher_ord.second;

    int mode_used = ci_mode;
    if (ci_mode == 3) {
      return Rcpp::List::create(
        _["lwr"] = fisher_l,
        _["upr"] = fisher_u,
        _["lwr_raw"] = raw_l,
        _["upr_raw"] = raw_u,
        _["lwr_logit"] = logit_l,
        _["upr_logit"] = logit_u,
        _["ci_mode_used"] = 3,
        _["ci_mode_label_used"] = "fisher_z"
      );
    }
    if (ci_mode == 2) {
      bool near_boundary = (estimate_in > 0.90 || estimate_in < 0.10);
      bool clipped_raw   = (raw_l <= eps_c || raw_u >= 1.0 - eps_c);
      bool tight_near_bd = (se_safe < 0.5 * std::min(estimate_in, 1.0 - estimate_in));
      mode_used = (near_boundary || clipped_raw || tight_near_bd) ? 1 : 0;
    }

    double out_l = (mode_used == 1 ? logit_l : raw_l);
    double out_u = (mode_used == 1 ? logit_u : raw_u);
    if (!std::isfinite(out_l) || !std::isfinite(out_u)) {
      mode_used = 0;
      out_l = raw_l;
      out_u = raw_u;
    }
    std::pair<double, double> out_ord = order_ci(out_l, out_u);
    out_l = out_ord.first;
    out_u = out_ord.second;

    return Rcpp::List::create(
      _["lwr"] = out_l,
      _["upr"] = out_u,
      _["lwr_raw"] = raw_l,
      _["upr_raw"] = raw_u,
      _["lwr_logit"] = logit_l,
      _["upr_logit"] = logit_u,
      _["ci_mode_used"] = mode_used,
      _["ci_mode_label_used"] = (mode_used == 1 ? "logit" : "raw")
    );
  };

  Rcpp::List ccc_ci = build_ci(ccc, se_ccc);
  double lwr_raw = Rcpp::as<double>(ccc_ci["lwr_raw"]);
  double upr_raw = Rcpp::as<double>(ccc_ci["upr_raw"]);
  double lwr_logit = Rcpp::as<double>(ccc_ci["lwr_logit"]);
  double upr_logit = Rcpp::as<double>(ccc_ci["upr_logit"]);
  int ci_mode_used = Rcpp::as<int>(ccc_ci["ci_mode_used"]);
  double lwr = Rcpp::as<double>(ccc_ci["lwr"]);
  double upr = Rcpp::as<double>(ccc_ci["upr"]);

  double metric = ccc;
  double se_metric = se_ccc;
  double metric_lwr = lwr;
  double metric_upr = upr;
  double metric_lwr_raw = lwr_raw;
  double metric_upr_raw = upr_raw;
  double metric_lwr_logit = lwr_logit;
  double metric_upr_logit = upr_logit;
  int metric_ci_mode_used = ci_mode_used;
  std::string metric_ci_label = Rcpp::as<std::string>(ccc_ci["ci_mode_label_used"]);
  std::string metric_label = "ccc";

  if (metric_mode == 1 || metric_mode == 2) {
    const double denom_metric = sa + sab_eff + sag_bar + se_bar + (metric_mode == 2 ? SB : 0.0);
    const double denom_safe = denom_metric > 0.0 ? denom_metric : NA_REAL;
    metric = sa / denom_safe;
    metric_label = (metric_mode == 1 ? "icc_consistency" : "icc_agreement");

    const double sa_over_D2 = metric / denom_safe;
    arma::vec g_metric(model.n_theta, arma::fill::zeros);
    g_metric[0] = (1.0 - metric) / denom_safe;
    if (index_sab > 0) g_metric[index_sab] = -sa_over_D2;
    if (index_sag > 0) g_metric[index_sag] = -kappa_g_bar * sa_over_D2;
    g_metric[index_se] = -kappa_e_bar * sa_over_D2;
    target_identifiable = identifiable(g_metric);
    se_metric = target_identifiable ?
      delta_se(g_metric, (metric_mode == 2 && !sb_fixed_zero) ? -sa_over_D2 : 0.0) : NA_REAL;

    Rcpp::List metric_ci = build_ci(metric, se_metric);
    metric_lwr = Rcpp::as<double>(metric_ci["lwr"]);
    metric_upr = Rcpp::as<double>(metric_ci["upr"]);
    metric_lwr_raw = Rcpp::as<double>(metric_ci["lwr_raw"]);
    metric_upr_raw = Rcpp::as<double>(metric_ci["upr_raw"]);
    metric_lwr_logit = Rcpp::as<double>(metric_ci["lwr_logit"]);
    metric_upr_logit = Rcpp::as<double>(metric_ci["upr_logit"]);
    metric_ci_mode_used = Rcpp::as<int>(metric_ci["ci_mode_used"]);
    metric_ci_label = Rcpp::as<std::string>(metric_ci["ci_mode_label_used"]);

    lwr = metric_lwr;
    upr = metric_upr;
    lwr_raw = metric_lwr_raw;
    upr_raw = metric_upr_raw;
    lwr_logit = metric_lwr_logit;
    upr_logit = metric_upr_logit;
    ci_mode_used = metric_ci_mode_used;
  }

  // AR(1) diagnostic (moments)
  double ar1_rho_mom  = NA_REAL;
  double ar1_pval     = NA_REAL;
  int    ar1_pairs    = 0;
  bool   ar1_recommend = false;
  if (!use_ar1 && nt > 0) {
    std::vector<double> num_m(nm, 0.0), den1_m(nm, 0.0), den2_m(nm, 0.0);
    std::vector<int>    pairs_m(nm, 0);
    for (int i = 0; i < m; ++i) {
      const RemlSubject& subject_i = model.subjects[i];
      const std::vector<int>& met_ord = subject_i.met;
      const std::vector<int>& tim_ord = subject_i.tim;
      const int n_i = static_cast<int>(subject_i.rows.size());
      if (n_i <= 1) continue;
      const arma::vec e = model.conditional_residual(subject_i, fit);

      for (int l = 0; l < nm; ++l) {
        std::vector<std::pair<int,int>> idx;
        idx.reserve(n_i);

        // collect (time, index) pairs for this method l
        for (int k = 0; k < n_i; ++k) {
          if (met_ord[k] == l && tim_ord[k] >= 0) {
            idx.emplace_back(tim_ord[k], k);
          }
        }

        // if there’s fewer than 2 observations, skip this method
        if ((int)idx.size() <= 1) continue;

        std::sort(idx.begin(), idx.end());

        for (size_t t = 0; t + 1 < idx.size(); ++t) {
          double a = e[ idx[t].second     ];
          double b = e[ idx[t+1].second   ];
          num_m[l]  += a * b;
          den1_m[l] += a * a;
          den2_m[l] += b * b;
          pairs_m[l] += 1;
        }
      }
    }
    double num_pool = 0.0, den1_pool = 0.0, den2_pool = 0.0; int pairs_pool = 0;
    for (int l = 0; l < nm; ++l) {
      if (pairs_m[l] >= 3 && den1_m[l] > 0.0 && den2_m[l] > 0.0) {
        num_pool   += num_m[l];
        den1_pool  += den1_m[l];
        den2_pool  += den2_m[l];
        pairs_pool += pairs_m[l];
      }
    }
    if (pairs_pool >= 3 && den1_pool > 0.0 && den2_pool > 0.0) {
      const double rho_pool = num_pool / std::sqrt(den1_pool * den2_pool);
      const double zt = rho_pool * std::sqrt((double)pairs_pool);
      const double pval = 2.0 * R::pnorm(-std::fabs(zt), 0.0, 1.0, 1, 0);
      const double sag_share = (include_subj_time ? sag / (sag + se) : 0.0);
      const double thr   = (sag_share > 0.25 ? 0.20 : 0.10);
      const double p_thr = (sag_share > 0.25 ? 0.01 : 0.05);
      ar1_rho_mom  = rho_pool;
      ar1_pval     = pval;
      ar1_pairs    = pairs_pool;
      // Conditional residuals can show mild negative lag-1 correlation under
      // IID errors because the BLUP step induces shrinkage within subject.
      // Recommend AR(1) only for positive serial persistence, which is the
      // pattern the residual AR(1) option is meant to capture in practice.
      ar1_recommend = (rho_pool >= thr && pval < p_thr);
    } else {
      ar1_rho_mom = NA_REAL; ar1_pval = NA_REAL; ar1_pairs = 0; ar1_recommend = false;
    }
  }

  SEXP sigma2_extra = R_NilValue;
  if (has_extra) sigma2_extra = Rcpp::NumericVector(tau2.begin(), tau2.end());

  return Rcpp::List::create(
    _["sigma2_subject"]        = sa,
    _["sigma2_subject_method"] = sab,
    _["sigma2_subject_time"]   = sag,
    _["sigma2_error"]          = se,
    _["sigma2_extra"]          = sigma2_extra,
    _["SB"]                    = SB,
    _["beta"]                  = beta,
    _["varFix"]                = VarFix,
    _["target_identifiable"]   = target_identifiable,
    _["ccc"]                   = ccc_identifiable ? ccc : NA_REAL,
    _["metric"]                = target_identifiable ? metric : NA_REAL,
    _["metric_label"]          = metric_label,
    _["lwr"]                   = lwr,
    _["upr"]                   = upr,
    _["lwr_raw"]               = lwr_raw,
    _["upr_raw"]               = upr_raw,
    _["lwr_logit"]             = lwr_logit,
    _["upr_logit"]             = upr_logit,
    _["ci_mode_input"]         = ci_mode,       // 0,1,2
    _["ci_mode_used"]          = ci_mode_used,  // 0 or 1
    _["ci_mode_label_used"]    = metric_ci_label,
    _["se_ccc"]                = se_ccc,
    _["se_metric"]             = se_metric,
    _["conf_level"]            = conf_level,
    _["reml_loglik"]           = reml_loglik,
    _["ar1_rho_lag1"]          = ar1_rho_mom,
    _["ar1_pairs"]             = ar1_pairs,
    _["ar1_pval"]              = ar1_pval,
    _["use_ar1"]               = ar1_recommend,
    _["include_subj_method"]   = include_subj_method,
    _["include_subj_time"]     = include_subj_time,
    _["sb_fixed_zero"]         = sb_fixed_zero,
    _["converged"]             = fit.converged,
    _["iterations"]            = fit.iterations
  );
}
