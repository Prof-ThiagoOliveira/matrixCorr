// Partial correlations from a covariance of the form c I + A'A
// Thiago de Paula Oliveira
// lowrank_pcor.h
#ifndef MATRIXCORR_LOWRANK_PCOR_H
#define MATRIXCORR_LOWRANK_PCOR_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "centered_crossproducts.h"
#include "matrixCorr_detail.h"

namespace matrixCorr_detail {
namespace lowrank_pcor {

// The covariance estimators that have the form Sigma = c I_p + A'A with A of
// size n x p:
//   shrink  c = lambda,    A = sqrt((1 - lambda) / (n - 1)) Z
//   ridge   c = lambda,    A = X_c / sqrt(n - 1)
//   oas     c = rho mu,    A = sqrt((1 - rho) / n) X_c
// where X_c is the centred data and Z the standardised data. With
// M = c I_n + A A' = C C' and B = C^{-1} A, the Woodbury identity gives
//   Omega = Sigma^{-1} = (I_p - B'B) / c,
// so with d_i = 1 - ||b_i||^2 the partial correlations are
//   rho_ij = b_i' b_j / sqrt(d_i d_j)
// and no p x p matrix is needed.
enum class Method { shrink, ridge, oas };

inline Method parse_method(const std::string& method) {
  if (method == "shrink") return Method::shrink;
  if (method == "ridge") return Method::ridge;
  if (method == "oas") return Method::oas;
  throw std::invalid_argument("Unknown low-rank method: '" + method + "'.");
}

struct LowRankPcorFactor {
  arma::mat B;                        // n x p, B = C^{-1} A (empty for the identity)
  arma::vec inv_scale;                // 1 / sqrt(d_i), zero for invalid columns
  arma::vec d;                        // d_i = 1 - ||b_i||^2
  std::vector<unsigned char> valid;   // 0 gives NA rows and columns
  double c = 0.0;                     // scalar part of Sigma, jitter included
  double a = 0.0;                     // A = a W with W the centred or standardised data
  double weight = 0.0;                // lambda (shrink, ridge) or rho (oas)
  double jitter = 0.0;
  bool identity = false;              // Sigma proportional to I_p
  // With shrinkage intensity 0 and fewer non constant columns than
  // observations, R restricted to those columns is inverted directly, and
  // P_valid holds its partial correlations, indexed through position.
  arma::mat P_valid;
  arma::mat Omega_valid;
  std::vector<arma::uword> position;
};

// Centred data X_c, with constant columns detected from the two pass sum of
// squares, so a large common offset does not leave a spurious variance.
inline arma::mat centred_data(const arma::mat& X, arma::vec& sum_squares) {
  const centered_crossproducts::ColumnCenters centers(X);
  arma::mat Xc(X.n_rows, X.n_cols, arma::fill::none);
  centers.fill_panel(X, Xc, 0u, X.n_rows, 0u);
  sum_squares = centers.sum_squares;
  return Xc;
}

// Cholesky factor of c I_n + a^2 G. When the factorisation fails, c is raised
// by 1e-8, 1e-7, ... in turn, as the dense route raises the covariance
// diagonal, and jitter records the last step. Returns false past 1e-2.
// With c <= 0 the covariance A'A has rank below p and is singular, so the
// schedule starts at once rather than trusting a factorisation that
// succeeds only through rounding.
inline bool lower_cholesky(const arma::mat& G, const double a2, double& c,
                           double& jitter, arma::mat& L) {
  if (!(c > 0.0)) {
    jitter = 1e-8;
    c += jitter;
  }
  for (;;) {
    arma::mat M = a2 * G;
    M.diag() += c;
    if (arma::chol(L, M, "lower")) return true;
    jitter = (jitter == 0.0) ? 1e-8 : jitter * 10.0;
    if (jitter > 1e-2) return false;
    c += jitter;
  }
}

// Builds the factor for the given method. For shrink, a negative weight asks
// for the estimated intensity. Throws on failure and never calls the R API.
inline LowRankPcorFactor build_lowrank_pcor_factor(const arma::mat& X,
                                                   const Method method,
                                                   const double weight,
                                                   bool& weight_estimated) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  const double dn = static_cast<double>(n);
  LowRankPcorFactor f;
  f.valid.assign(p, 1u);
  weight_estimated = false;

  arma::vec ss;
  arma::mat W = centred_data(X, ss);
  arma::uword p_valid = p;
  if (method == Method::shrink) {
    p_valid = 0;
    for (arma::uword j = 0; j < p; ++j) {
      const double var = ss[j] / (dn - 1.0);
      if (std::isfinite(var) && var > 0.0) {
        W.col(j) *= 1.0 / std::sqrt(var);
        ++p_valid;
      } else {
        W.col(j).zeros();
        f.valid[j] = 0u;
      }
    }
  }

  // n x n Gram of the centred or standardised data.
  arma::mat G = W * W.t();

  double c = 0.0;
  double a2 = 0.0;
  if (method == Method::shrink) {
    double lambda = weight;
    if (lambda < 0.0) {
      const long double S_A = cov_shrinkage::schafer_strimmer_row_moment(
        n, p, [&](const arma::uword i, const arma::uword j) { return W(i, j); });
      const long double S_B = cov_shrinkage::schafer_strimmer_gram_moment(W, G);
      lambda = cov_shrinkage::schafer_strimmer_lambda(S_A, S_B, dn);
      weight_estimated = true;
    }
    f.weight = lambda;
    if (lambda >= 1.0) {
      f.identity = true;
    } else if (lambda <= 0.0 && p_valid >= n) {
      throw std::domain_error(
        "The shrinkage intensity is 0 and the correlation matrix is singular "
        "because the number of non-constant variables is at least the number "
        "of observations.");
    } else if (lambda <= 0.0) {
      // R is the sample correlation of the non constant columns, of size
      // p_valid < n, so it is inverted directly rather than through c I + A'A
      // with c = 0, which is singular. It is formed as on the dense route, so
      // both routes give the same result and the same jitter.
      f.position.assign(p, 0u);
      std::vector<arma::uword> cols;
      for (arma::uword j = 0; j < p; ++j) {
        if (f.valid[j] != 0u) {
          f.position[j] = static_cast<arma::uword>(cols.size());
          cols.push_back(j);
        }
      }
      const arma::uvec idx(cols);
      arma::mat Omega(idx.n_elem, idx.n_elem, arma::fill::zeros);
      cov_shrinkage::standardised_correlation(X.cols(idx), Omega);
      linalg::copy_upper_to_lower_inplace(Omega);
      for (;;) {
        arma::mat work = Omega;
        if (linalg::invert_spd_inplace(work)) {
          Omega = std::move(work);
          break;
        }
        f.jitter = (f.jitter == 0.0) ? 1e-8 : f.jitter * 10.0;
        if (f.jitter > 1e-2) {
          throw std::runtime_error("Covariance not positive definite; jitter exceeded limit.");
        }
        Omega.diag() += f.jitter;
      }
      f.Omega_valid = Omega;
      f.P_valid = Omega;
      if (!linalg::precision_to_pcor_inplace(f.P_valid)) {
        throw std::runtime_error("Precision diagonal must be positive and finite.");
      }
      f.c = 0.0;
      f.inv_scale.zeros(p);
      f.d.ones(p);
      for (arma::uword j = 0; j < p; ++j) {
        if (f.valid[j] != 0u) f.d[j] = 1.0 / Omega(f.position[j], f.position[j]);
      }
      return f;
    }
    c = lambda;
    a2 = (1.0 - lambda) / (dn - 1.0);
  } else if (method == Method::ridge) {
    f.weight = weight;
    c = weight;
    a2 = 1.0 / (dn - 1.0);
  } else {
    // tr(S) and tr(S^2) of S = X_c'X_c / n, using ||X_c'X_c||_F = ||X_c X_c'||_F.
    long double tr = 0.0L;
    for (arma::uword j = 0; j < p; ++j) tr += static_cast<long double>(ss[j]);
    long double frob = 0.0L;
    for (arma::uword j = 0; j < n; ++j) {
      for (arma::uword i = 0; i < n; ++i) {
        const long double g = static_cast<long double>(G(i, j));
        frob += g * g;
      }
    }
    const double tr_S = static_cast<double>(tr / static_cast<long double>(dn));
    const double tr_S2 = static_cast<double>(frob / (static_cast<long double>(dn) * dn));
    const double rho = cov_shrinkage::oas_rho_from_gram(tr_S, tr_S2, dn, p);
    f.weight = rho;
    if (rho >= 1.0) f.identity = true;
    c = rho * tr_S / static_cast<double>(p);
    a2 = (1.0 - rho) / dn;
  }

  f.inv_scale.zeros(p);
  f.d.ones(p);
  if (f.identity) {
    if (!(c > 0.0)) throw std::domain_error("The covariance matrix is zero.");
    f.c = c;
    f.a = 0.0;
    f.B.zeros(0, p);
    for (arma::uword j = 0; j < p; ++j) {
      if (f.valid[j] != 0u) f.inv_scale[j] = 1.0;
    }
    return f;
  }

  arma::mat L;
  if (!lower_cholesky(G, a2, c, f.jitter, L)) {
    throw std::runtime_error("Covariance not positive definite; jitter exceeded limit.");
  }
  G.reset();
  f.c = c;
  f.a = std::sqrt(a2);

  // B = C^{-1} A, solved in place in W.
  W *= f.a;
#if defined(ARMA_USE_LAPACK)
  {
    char uplo = 'L';
    char trans = 'N';
    char unit = 'N';
    arma::blas_int nn = static_cast<arma::blas_int>(n);
    arma::blas_int nrhs = static_cast<arma::blas_int>(p);
    arma::blas_int info = 0;
    arma::lapack::trtrs(&uplo, &trans, &unit, &nn, &nrhs, L.memptr(), &nn,
                        W.memptr(), &nn, &info);
    if (info != 0) throw std::runtime_error("Triangular solve failed.");
  }
#else
  W = arma::solve(arma::trimatl(L), W, arma::solve_opts::fast);
#endif
  f.B = std::move(W);

  for (arma::uword j = 0; j < p; ++j) {
    if (f.valid[j] == 0u) continue;
    const double* b = f.B.colptr(j);
    long double ss_b = 0.0L;
    for (arma::uword i = 0; i < n; ++i) {
      ss_b += static_cast<long double>(b[i]) * static_cast<long double>(b[i]);
    }
    const double dj = static_cast<double>(1.0L - ss_b);
    if (!std::isfinite(dj) || !(dj > 0.0)) {
      throw std::runtime_error(
        "The precision matrix is numerically singular; a larger penalty is needed.");
    }
    f.d[j] = dj;
    f.inv_scale[j] = 1.0 / std::sqrt(dj);
  }
  return f;
}

// Block (j0:j1, k0:k1) of the partial correlation matrix. Invalid columns
// give NA, the diagonal is 1, and values are clamped to [-1, 1].
struct LowRankPcorBlocks {
  const LowRankPcorFactor& f;

  arma::mat operator()(const std::size_t j0, const std::size_t j1,
                       const std::size_t k0, const std::size_t k1) const {
    const arma::uword rows = static_cast<arma::uword>(j1 - j0);
    const arma::uword cols = static_cast<arma::uword>(k1 - k0);
    arma::mat blk;
    if (!f.P_valid.is_empty()) {
      blk.set_size(rows, cols);
      for (arma::uword c = 0; c < cols; ++c) {
        const std::size_t gk = k0 + c;
        for (arma::uword r = 0; r < rows; ++r) {
          const std::size_t gj = j0 + r;
          blk(r, c) = (f.valid[gj] == 0u || f.valid[gk] == 0u)
            ? NA_REAL
            : f.P_valid(f.position[gj], f.position[gk]);
        }
      }
      return blk;
    }
    if (f.B.n_rows > 0u) {
      blk = symmetric::block_crossprod(f.B, j0, j1, k0, k1);
    } else {
      blk.zeros(rows, cols);
    }
    for (arma::uword c = 0; c < cols; ++c) {
      const std::size_t gk = k0 + c;
      for (arma::uword r = 0; r < rows; ++r) {
        const std::size_t gj = j0 + r;
        double v;
        if (f.valid[gj] == 0u || f.valid[gk] == 0u) {
          v = NA_REAL;
        } else if (gj == gk) {
          v = 1.0;
        } else {
          v = blk(r, c) * f.inv_scale[gj] * f.inv_scale[gk];
          v = std::max(-1.0, std::min(1.0, v));
        }
        blk(r, c) = v;
      }
    }
    return blk;
  }
};

// Sigma = c I + a^2 W'W and Omega = (I - B'B) / c as p x p matrices, for
// callers that ask for them. W is recovered from B through the data.
inline void lowrank_cov_precision(const arma::mat& X, const LowRankPcorFactor& f,
                                  const Method method, arma::mat& Sigma,
                                  arma::mat& Omega) {
  const arma::uword p = X.n_cols;
  arma::vec ss;
  arma::mat W = centred_data(X, ss);
  if (method == Method::shrink) {
    const double dn = static_cast<double>(X.n_rows);
    for (arma::uword j = 0; j < p; ++j) {
      if (f.valid[j] != 0u) W.col(j) *= 1.0 / std::sqrt(ss[j] / (dn - 1.0));
      else W.col(j).zeros();
    }
  }
  if (!f.P_valid.is_empty()) {
    Sigma.zeros(p, p);
    Omega.zeros(p, p);
    const double dn = static_cast<double>(X.n_rows);
    for (arma::uword k = 0; k < p; ++k) {
      for (arma::uword j = 0; j < p; ++j) {
        if (f.valid[j] == 0u || f.valid[k] == 0u) continue;
        Sigma(j, k) = arma::dot(W.col(j), W.col(k)) / (dn - 1.0);
        Omega(j, k) = f.Omega_valid(f.position[j], f.position[k]);
      }
    }
    Sigma.diag().ones();
    for (arma::uword j = 0; j < p; ++j) {
      if (f.valid[j] == 0u) Omega(j, j) = 1.0;
    }
    return;
  }
  const double a2 = f.identity ? 0.0 : f.a * f.a;
  Sigma = a2 * (W.t() * W);
  Sigma.diag() += f.c;
  if (f.B.n_rows > 0u) {
    Omega = -(f.B.t() * f.B);
  } else {
    Omega.zeros(p, p);
  }
  Omega.diag() += 1.0;
  Omega /= f.c;
  // A constant column is uncorrelated with the others and has unit variance
  // on the correlation scale, as in the dense route.
  for (arma::uword j = 0; j < p; ++j) {
    if (f.valid[j] == 0u) {
      Sigma(j, j) = 1.0;
      Omega(j, j) = 1.0;
    }
  }
}

} // namespace lowrank_pcor
} // namespace matrixCorr_detail

#endif // MATRIXCORR_LOWRANK_PCOR_H
