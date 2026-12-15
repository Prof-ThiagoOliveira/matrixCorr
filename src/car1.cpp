// [[Rcpp::depends(RcppArmadillo)]]
#include "car1.h"
#include <algorithm>
#include <map>
#include <utility>
#include <vector>

namespace {
struct Block {
  arma::mat data;
  arma::vec gaps;
  arma::uvec components;
};
struct Model {
  std::vector<Block> blocks;
  double response_center;
  arma::uword p;
  arma::uword n;
  arma::uword components;
};
struct ProfileBlock {
  arma::mat values;
  arma::mat root;
};
}

// [[Rcpp::export]]
Rcpp::List mc_car1_whiten_cpp(arma::mat values, const arma::vec& elapsed, double decay) {
  if (values.n_rows != elapsed.n_elem || !elapsed.is_finite() ||
      !std::isfinite(decay) || decay <= 0.0) Rcpp::stop("Invalid elapsed times or decay.");
  arma::vec gaps(elapsed.n_elem, arma::fill::zeros);
  for (arma::uword i = 1; i < elapsed.n_elem; ++i) {
    gaps[i] = elapsed[i] - elapsed[i - 1];
    if (!std::isfinite(gaps[i]) || gaps[i] <= 0.0) Rcpp::stop("Elapsed times must increase within a series.");
  }
  const double logdet = matrixCorr_detail::car1::whiten(values, gaps, decay);
  if (!std::isfinite(logdet)) Rcpp::stop("Continuous-time residual covariance is numerically singular.");
  return Rcpp::List::create(Rcpp::_["values"] = values, Rcpp::_["logdet"] = logdet);
}

// [[Rcpp::export]]
SEXP mc_car1_cache_cpp(const arma::mat& X, const arma::vec& y, Rcpp::IntegerVector subject,
                       Rcpp::IntegerVector series, const arma::vec& elapsed,
                       Rcpp::IntegerMatrix groups) {
  const auto n = X.n_rows;
  if (n == 0 || X.n_cols == 0 || !X.is_finite() || !y.is_finite() ||
      y.n_elem != n || elapsed.n_elem != n || !elapsed.is_finite() ||
      subject.size() != static_cast<R_xlen_t>(n) || series.size() != subject.size() ||
      groups.nrow() != subject.size()) Rcpp::stop("Invalid continuous-time model rows.");
  Rcpp::XPtr<Model> model(new Model, true);
  model->p = X.n_cols;
  model->n = n;
  model->components = groups.ncol();
  // Remove a common offset before whitening when the first term is an intercept.
  model->response_center = arma::all(X.col(0) == 1.0) ? arma::mean(y) : 0.0;
  std::map<int, std::vector<arma::uword>> by_subject;
  for (arma::uword i = 0; i < n; ++i) by_subject[subject[i]].push_back(i);
  for (auto& entry : by_subject) {
    auto& rows = entry.second;
    std::sort(rows.begin(), rows.end(), [&](arma::uword a, arma::uword b) {
      if (series[a] != series[b]) return series[a] < series[b];
      return elapsed[a] < elapsed[b];
    });
    Block block;
    block.gaps.zeros(rows.size());
    std::vector<std::map<int, arma::uword>> columns(groups.ncol());
    std::vector<arma::uword> components;
    for (int k = 0; k < groups.ncol(); ++k) {
      for (const auto row : rows) {
        const auto inserted = columns[k].emplace(groups(row, k), components.size());
        if (inserted.second) components.push_back(k);
      }
    }
    block.components = arma::conv_to<arma::uvec>::from(components);
    block.data.zeros(rows.size(), model->p + 1 + components.size());
    for (arma::uword i = 0; i < rows.size(); ++i) {
      const auto r = rows[i];
      block.data.row(i).cols(0, model->p - 1) = X.row(r);
      block.data(i, model->p) = y[r] - model->response_center;
      for (int k = 0; k < groups.ncol(); ++k) {
        block.data(i, model->p + 1 + columns[k].at(groups(r, k))) = 1.0;
      }
      if (i > 0 && series[r] == series[rows[i - 1]]) {
        const double gap = elapsed[r] - elapsed[rows[i - 1]];
        if (!std::isfinite(gap) || gap <= 0.0) {
          Rcpp::stop("Elapsed times must be distinct within each continuous-time residual series.");
        }
        block.gaps[i] = gap;
      }
    }
    model->blocks.push_back(std::move(block));
  }
  return model;
}

// Profile the common residual scale under Gaussian REML.
// ratios[k] is the variance of random-effect group k divided by residual variance.
// [[Rcpp::export]]
Rcpp::List mc_car1_profile_cpp(SEXP cache, const arma::vec& ratios, double decay) {
  Rcpp::XPtr<Model> model(cache);
  if (ratios.n_elem != model->components || !ratios.is_finite() ||
      arma::any(ratios < 0) || !std::isfinite(decay) || decay <= 0.0) return Rcpp::List();
  const arma::uword p = model->p;
  arma::mat normal(p + 1, p + 1, arma::fill::zeros);
  std::vector<ProfileBlock> whitened;
  whitened.reserve(model->blocks.size());
  double logdet = 0.0;
  for (const auto& block : model->blocks) {
    whitened.push_back(ProfileBlock{block.data, arma::mat()});
    auto& values = whitened.back().values;
    auto& root = whitened.back().root;
    const double residual_logdet = matrixCorr_detail::car1::whiten(values, block.gaps, decay);
    if (!std::isfinite(residual_logdet) || !values.is_finite()) return Rcpp::List();
    logdet += residual_logdet;
    const arma::mat A = values.cols(0, p);
    if (block.components.is_empty()) {
      normal += A.t() * A;
      continue;
    }
    auto Z = values.cols(p + 1, values.n_cols - 1);
    Z.each_row() %= arma::sqrt(ratios.elem(block.components)).t();
    arma::mat middle = Z.t() * Z;
    middle.diag() += 1.0;
    arma::mat projected;
    if (!arma::chol(root, middle, "lower") ||
        !arma::solve(projected, arma::trimatl(root), Z.t() * A, arma::solve_opts::fast)) {
      return Rcpp::List();
    }
    normal += A.t() * A - projected.t() * projected;
    logdet += 2.0 * arma::sum(arma::log(root.diag()));
  }
  arma::mat fixed_covariance;
  if (!arma::inv_sympd(fixed_covariance, normal.submat(0, 0, p - 1, p - 1))) return Rcpp::List();
  const arma::vec cross = normal.submat(0, p, p - 1, p);
  arma::vec beta = fixed_covariance * cross;
  double rss = 0.0;
  for (const auto& block : whitened) {
    const auto& values = block.values;
    arma::vec residual = values.col(p) - values.cols(0, p - 1) * beta;
    if (!block.root.is_empty()) {
      const auto Z = values.cols(p + 1, values.n_cols - 1);
      const auto& L = block.root;
      arma::vec whitened_rhs, effects;
      if (!arma::solve(whitened_rhs, arma::trimatl(L), Z.t() * residual, arma::solve_opts::fast) ||
          !arma::solve(effects, arma::trimatu(L.t()), whitened_rhs, arma::solve_opts::fast)) {
        return Rcpp::List();
      }
      // The marginal quadratic is the penalized residual norm at the
      // conditional random-effects estimate.
      residual -= Z * effects;
      rss += arma::dot(effects, effects);
    }
    rss += arma::dot(residual, residual);
  }
  const double residual_df = static_cast<double>(model->n) - static_cast<double>(p);
  const double se = rss / residual_df;
  if (!std::isfinite(se) || se <= 0.0) return Rcpp::List();
  double fixed_logdet;
  if (!arma::log_det_sympd(fixed_logdet, normal.submat(0, 0, p - 1, p - 1))) {
    return Rcpp::List();
  }
  beta[0] += model->response_center;
  return Rcpp::List::create(Rcpp::_["beta"] = beta, Rcpp::_["varFix"] = se * fixed_covariance,
    Rcpp::_["sigma2_error"] = se, Rcpp::_["quadratic"] = rss / se,
    Rcpp::_["logdet"] = logdet + model->n * std::log(se),
    Rcpp::_["loglik"] = -0.5 * (logdet + fixed_logdet + residual_df * (1 + std::log(2 * arma::datum::pi * se))));
}
