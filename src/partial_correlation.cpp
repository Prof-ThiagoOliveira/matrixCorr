// Partial correlation with sample / ridge / OAS covariance estimators
// Thiago de Paula Oliveira
// partial_correlation.cpp
#include <RcppArmadillo.h>
#include <limits>
#include <cmath>
#include <algorithm>
#include "correlation_math.h"
#include "matrixCorr_detail.h"
#include "matrixCorr_omp.h"
#include "lowrank_pcor.h"
#include "threshold_triplets.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

// functions we use here:
using namespace matrixCorr_detail;
using matrixCorr_detail::linalg::centered_crossprod_no_copy;
using matrixCorr_detail::linalg::invert_spd_inplace;
using matrixCorr_detail::linalg::precision_to_pcor_inplace;
using matrixCorr_detail::cov_shrinkage::oas_shrink_inplace;
using matrixCorr_detail::sparse_precision::graphical_lasso;
using matrixCorr::correlation_math::clamp_corr_nan;
namespace lowrank = matrixCorr_detail::lowrank_pcor;

namespace {

arma::mat partial_correlation_p_values(const arma::mat& pcor,
                                       const arma::uword n,
                                       const arma::uword p) {
  if (n <= p) {
    Rcpp::stop("return_p_value requires n > p for the sample partial-correlation test.");
  }
  if (!pcor.is_finite()) {
    Rcpp::stop("Partial correlation matrix must contain only finite values when return_p_value = TRUE.");
  }

  const double df = static_cast<double>(n - p);
  arma::mat p_value(p, p, arma::fill::zeros);
  for (arma::sword j = 1; j < static_cast<arma::sword>(p); ++j) {
    const arma::uword uj = static_cast<arma::uword>(j);
    for (arma::uword i = 0; i < uj; ++i) {
      double r = clamp_corr_nan(pcor(i, uj));
      const double denom = 1.0 - (r * r);
      const double p_ij =
        (denom <= 0.0)
          ? 0.0
          : 2.0 * R::pt(-std::abs(r * std::sqrt(df / denom)), df, /*lower_tail*/ 1, /*log_p*/ 0);

      p_value(i, uj) = p_ij;
      p_value(uj, i) = p_ij;
    }
  }

  return p_value;
}

bool invert_spd_with_jitter_inplace(arma::mat& S,
                                    double& jitter,
                                    const double max_jitter = 1e-2) {
  if (jitter < 0.0) jitter = 0.0;
  for (;;) {
    arma::mat work = S;
    if (invert_spd_inplace(work)) {
      S = std::move(work);
      return true;
    }
    if (jitter == 0.0) jitter = 1e-8; else jitter *= 10.0;
    if (jitter > max_jitter) return false;
    S.diag() += jitter;
  }
}

bool invert_spd_with_jitter_keep_covariance(arma::mat& Sigma,
                                            arma::mat& Theta,
                                            double& jitter,
                                            const double max_jitter = 1e-2) {
  if (jitter < 0.0) jitter = 0.0;
  Theta = Sigma;
  for (;;) {
    arma::mat work = Theta;
    if (invert_spd_inplace(work)) {
      Theta = std::move(work);
      return true;
    }
    if (jitter == 0.0) jitter = 1e-8; else jitter *= 10.0;
    if (jitter > max_jitter) return false;
    Sigma.diag() += jitter;
    Theta.diag() += jitter;
  }
}

void check_finite_matrix(SEXP X_, arma::uword& n, arma::uword& p) {
  if (!Rf_isReal(X_) || !Rf_isMatrix(X_))
    Rcpp::stop("Numeric double matrix required.");
  n = static_cast<arma::uword>(Rf_nrows(X_));
  p = static_cast<arma::uword>(Rf_ncols(X_));
  if (n < 2 || p < 2) Rcpp::stop("Need >= 2 rows and >= 2 columns.");
  const double* x_ptr = REAL(X_);
  const arma::uword n_elem = n * p;
  for (arma::uword idx = 0; idx < n_elem; ++idx) {
    if (!std::isfinite(x_ptr[idx])) {
      Rcpp::stop("Input matrix must contain only finite values.");
    }
  }
}

// Standardised partial variances 1 / omega_ii of the dense shrinkage route,
// with NA rows and columns of pcor for constant columns.
Rcpp::NumericVector shrink_spv_and_mask(const arma::vec& theta_diag,
                                        const std::vector<unsigned char>& valid,
                                        arma::mat& pcor) {
  Rcpp::NumericVector spv(theta_diag.n_elem);
  for (arma::uword j = 0; j < theta_diag.n_elem; ++j) {
    if (valid[j] != 0u) {
      spv[j] = 1.0 / theta_diag[j];
    } else {
      spv[j] = NA_REAL;
      pcor.row(j).fill(NA_REAL);
      pcor.col(j).fill(NA_REAL);
    }
  }
  return spv;
}

// Shrinkage intensity requested by the caller, or -1 to estimate it.
double shrink_weight(const double shrinkage) {
  if (ISNAN(shrinkage)) return -1.0;
  if (shrinkage < 0.0 || shrinkage > 1.0) Rcpp::stop("shrinkage must lie in [0, 1].");
  return shrinkage;
}

lowrank::LowRankPcorFactor factor_for(const arma::mat& X, const std::string& method,
                                      const double lambda, const double shrinkage,
                                      bool& estimated) {
  const lowrank::Method m = lowrank::parse_method(method);
  if (m == lowrank::Method::shrink && X.n_rows < 3u) {
    Rcpp::stop("method = 'shrink' needs at least 3 observations.");
  }
  if (m == lowrank::Method::ridge && lambda < 0.0) Rcpp::stop("lambda must be non-negative.");
  const double weight = (m == lowrank::Method::shrink) ? shrink_weight(shrinkage) : lambda;
  return lowrank::build_lowrank_pcor_factor(X, m, weight, estimated);
}

// Standardised partial variances c / d_i of the shrinkage route.
Rcpp::NumericVector factor_spv(const lowrank::LowRankPcorFactor& f) {
  Rcpp::NumericVector spv(f.d.n_elem);
  for (arma::uword j = 0; j < f.d.n_elem; ++j) {
    // With the direct inverse of zero shrinkage, d holds 1 / omega_ii itself.
    const double value = f.P_valid.is_empty() ? f.c / f.d[j] : f.d[j];
    spv[j] = (f.valid[j] != 0u) ? value : NA_REAL;
  }
  return spv;
}

// Partial correlations, and optionally covariance and precision, through
// the factor of Sigma = c I + A'A.
Rcpp::List lowrank_partial_correlation(const arma::mat& X, const std::string& method,
                                       const double lambda, const double shrinkage,
                                       const bool return_cov_precision,
                                       const int n_threads) {
  bool estimated = false;
  const lowrank::LowRankPcorFactor f = factor_for(X, method, lambda, shrinkage, estimated);
  const arma::uword p = X.n_cols;
  Rcpp::NumericMatrix pcor = matrixCorr_detail::threshold_triplets::dense_from_blocks(
    p, p, true, 256u, n_threads, lowrank::LowRankPcorBlocks{f}
  );
  const bool shrink = method == "shrink";
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("pcor")      = pcor,
    Rcpp::Named("p_value")   = R_NilValue,
    Rcpp::Named("method")    = method,
    Rcpp::Named("lambda")    = (method == "ridge" ? lambda : NA_REAL),
    Rcpp::Named("rho")       = (method == "oas" ? f.weight : NA_REAL),
    Rcpp::Named("jitter")    = f.jitter,
    Rcpp::Named("shrinkage") = (shrink ? f.weight : NA_REAL),
    Rcpp::Named("shrinkage_estimated") = (shrink ? Rcpp::wrap(estimated) : Rcpp::wrap(NA_LOGICAL)),
    Rcpp::Named("spv")       = (shrink ? Rcpp::wrap(factor_spv(f)) : R_NilValue),
    Rcpp::Named("route")     = "low_rank"
  );
  if (return_cov_precision) {
    arma::mat Sigma, Omega;
    lowrank::lowrank_cov_precision(X, f, lowrank::parse_method(method), Sigma, Omega);
    out["cov"] = Sigma;
    out["precision"] = Omega;
  }
  return out;
}

} // namespace

// Partial correlation matrix with sample / ridge / OAS / graphical-lasso estimators
// @param X_ Numeric double matrix (n x p). No NAs.
// @param method One of "sample", "ridge", "oas", "glasso". Default "sample".
// @param lambda Penalty parameter for "ridge" (covariance diagonal inflation) or
//        "glasso" (L1 penalty on off-diagonal precision entries). Ignored for
//        "sample", "oas" and "shrink".
// @param shrinkage Intensity in [0, 1] for "shrink"; NA estimates it.
// @param n_threads Threads for the low-rank route.
// @param return_cov_precision If TRUE, return covariance and precision matrices.
// @param return_p_value If TRUE, also return two-sided p-values for the sample
//        partial correlations. Supported only for method = "sample" with n > p.
// @return A list with elements: \code{pcor}, and optionally \code{cov}, \code{precision},
//         \code{p_value}, \code{method}, \code{lambda}, \code{rho} (for OAS).
// @export
// [[Rcpp::export]]
 Rcpp::List partial_correlation_cpp(SEXP X_,
                                    const std::string method = "sample",
                                    const double lambda = 1e-3,
                                    const bool return_cov_precision = true,
                                    const bool return_p_value = false,
                                    const double shrinkage = NA_REAL,
                                    const int n_threads = 1) {
   arma::uword n = 0, p = 0;
   check_finite_matrix(X_, n, p);

   // No-copy
   arma::mat X(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);

   if (return_p_value && method != "sample") {
     Rcpp::stop("return_p_value is available only for method = 'sample'.");
   }

   // With p > n the shrinkage, ridge and OAS covariances are c I plus a
   // matrix of rank below n, and the Woodbury route avoids inverting p x p.
   const bool lowrank_method = method == "shrink" || method == "ridge" || method == "oas";
   if (lowrank_method && p > n) {
     return lowrank_partial_correlation(X, method, lambda, shrinkage,
                                        return_cov_precision, n_threads);
   }

   arma::mat Sigma;
   arma::rowvec mu;
   double rho = NA_REAL;         // OAS shrinkage weight (if used)
   double shrink_lambda = NA_REAL;
   int shrink_estimated = NA_LOGICAL;
   std::vector<unsigned char> valid;
   bool used_glasso = false;
   if (method == "shrink") {
     if (n < 3) Rcpp::stop("method = 'shrink' needs at least 3 observations.");
     const double weight = shrink_weight(shrinkage);
     Sigma.zeros(p, p);
     matrixCorr_detail::cov_shrinkage::StandardisedCorrelation sc =
       matrixCorr_detail::cov_shrinkage::standardised_correlation(X, Sigma);
     shrink_estimated = weight < 0.0;
     shrink_lambda = shrink_estimated
       ? matrixCorr_detail::cov_shrinkage::schafer_strimmer_lambda(sc.S_A, sc.S_B, static_cast<double>(n))
       : weight;
     if (shrink_lambda <= 0.0 && sc.p_valid >= n) {
       Rcpp::stop("The shrinkage intensity is 0 and the correlation matrix is singular "
                  "because the number of non-constant variables is at least the number "
                  "of observations.");
     }
     Sigma *= (1.0 - shrink_lambda);
     Sigma.diag().ones();
     matrixCorr_detail::linalg::copy_upper_to_lower_inplace(Sigma);
     valid = std::move(sc.valid);
   } else {
     // (X - mu)'(X - mu), computed without forming a centered copy.
     Sigma = centered_crossprod_no_copy(X, mu);
   }

   if (method == "shrink") {
     // R_lambda = (1 - lambda) R + lambda I, built above.
   } else if (method == "sample" || method == "ridge") {
     const double inv_unbiased = 1.0 / static_cast<double>(n - 1);
     Sigma *= inv_unbiased;
     if (method == "ridge") {
       if (lambda < 0.0) Rcpp::stop("lambda must be non-negative.");
       if (lambda > 0.0) Sigma.diag() += lambda;
     }
   } else if (method == "oas") {
     Sigma *= 1.0 / static_cast<double>(n);
     oas_shrink_inplace(Sigma, static_cast<double>(n), rho);
   } else if (method == "glasso") {
     if (lambda < 0.0) Rcpp::stop("lambda must be non-negative.");
     Sigma *= 1.0 / static_cast<double>(n);
     used_glasso = true;
   } else {
     Rcpp::stop("Unknown method: '%s' (use 'sample', 'ridge', 'oas', 'shrink', or 'glasso').", method.c_str());
   }
   const bool shrink = method == "shrink";
   // Largest variance inflation factor. It is of the order of 1 / epsilon when
   // the sample covariance is singular and only rounding lets it be inverted.
   double max_vif = NA_REAL;
   const arma::vec sample_variance =
     method == "sample" ? arma::vec(Sigma.diag()) : arma::vec();

   double jitter = 0.0;
   arma::mat Theta;

   if (used_glasso) {
     arma::mat Sigma_hat;
     if (lambda == 0.0) {
       if (!invert_spd_with_jitter_keep_covariance(Sigma, Theta, jitter)) {
         Rcpp::stop("Covariance not positive definite; jitter exceeded limit.");
       }
     } else {
       if (!graphical_lasso(Sigma, lambda, Sigma_hat, Theta)) {
         Rcpp::stop("Graphical lasso failed to converge.");
       }
       Sigma = std::move(Sigma_hat);
     }
   }

   if (return_cov_precision) {
     if (!used_glasso) {
       if (!invert_spd_with_jitter_keep_covariance(Sigma, Theta, jitter)) {
         Rcpp::stop("Covariance not positive definite; jitter exceeded limit.");
       }
     }

     if (method == "sample") max_vif = arma::max(sample_variance % Theta.diag());
     arma::mat pcor = Theta;
     if (!precision_to_pcor_inplace(pcor)) {
       Rcpp::stop("Precision diagonal must be positive and finite.");
     }
     Rcpp::RObject spv = R_NilValue;
     if (shrink) spv = shrink_spv_and_mask(Theta.diag(), valid, pcor);

     arma::mat p_value;
     if (return_p_value) {
       p_value = partial_correlation_p_values(pcor, n, p);
     }

     Rcpp::List out = Rcpp::List::create(
       Rcpp::Named("pcor")      = pcor,
       Rcpp::Named("cov")       = Sigma,
       Rcpp::Named("precision") = Theta,
       Rcpp::Named("p_value")   = return_p_value ? Rcpp::wrap(p_value) : R_NilValue,
       Rcpp::Named("method")    = method,
       Rcpp::Named("lambda")    = (method == "ridge" ? lambda : NA_REAL),
       Rcpp::Named("rho")       = (method == "oas"   ? rho    : NA_REAL),
       Rcpp::Named("jitter")    = jitter,
       Rcpp::Named("shrinkage") = shrink_lambda,
       Rcpp::Named("shrinkage_estimated") = Rcpp::LogicalVector::create(shrink_estimated),
       Rcpp::Named("spv")       = spv,
       Rcpp::Named("route")     = "dense",
       Rcpp::Named("max_vif")   = max_vif
     );
     return out;
   } else {
     if (used_glasso) {
       Sigma = std::move(Theta);
     } else if (!invert_spd_with_jitter_inplace(Sigma, jitter)) {
       Rcpp::stop("Covariance not positive definite; jitter exceeded limit.");
     }
     const arma::vec theta_diag = Sigma.diag();
     if (method == "sample") max_vif = arma::max(sample_variance % theta_diag);
     if (!precision_to_pcor_inplace(Sigma)) {
       Rcpp::stop("Precision diagonal must be positive and finite.");
     }
     Rcpp::RObject spv = R_NilValue;
     if (shrink) spv = shrink_spv_and_mask(theta_diag, valid, Sigma);

     arma::mat p_value;
     if (return_p_value) {
       p_value = partial_correlation_p_values(Sigma, n, p);
     }

     return Rcpp::List::create(
       Rcpp::Named("pcor")    = Sigma,
       Rcpp::Named("p_value") = return_p_value ? Rcpp::wrap(p_value) : R_NilValue,
       Rcpp::Named("lambda")  = (method == "ridge" ? lambda : NA_REAL),
       Rcpp::Named("rho")     = (method == "oas"   ? rho    : NA_REAL),
       Rcpp::Named("jitter")  = jitter,
       Rcpp::Named("shrinkage") = shrink_lambda,
       Rcpp::Named("shrinkage_estimated") = Rcpp::LogicalVector::create(shrink_estimated),
       Rcpp::Named("spv")     = spv,
       Rcpp::Named("route")   = "dense",
       Rcpp::Named("max_vif") = max_vif
     );
   }
 }

// Thresholded partial correlations of the shrinkage, ridge or OAS estimator
// through the factor of Sigma = c I + A'A, as 1-based upper triangle triplets.
// [[Rcpp::export]]
Rcpp::List pcorr_lowrank_threshold_triplets_cpp(SEXP X_,
                                                const std::string method,
                                                const double lambda = 1e-3,
                                                const double shrinkage = NA_REAL,
                                                const double threshold = 0.0,
                                                const bool diag = true,
                                                const int block_size = 256,
                                                const int n_threads = 1) {
  arma::uword n = 0, p = 0;
  check_finite_matrix(X_, n, p);
  if (!std::isfinite(threshold) || threshold < 0.0) Rcpp::stop("threshold must be finite and >= 0.");
  if (block_size < 1) Rcpp::stop("block_size must be >= 1.");
  arma::mat X(REAL(X_), n, p, /*copy_aux_mem*/ false, /*strict*/ true);
  bool estimated = false;
  const lowrank::LowRankPcorFactor f = factor_for(X, method, lambda, shrinkage, estimated);
  Rcpp::List out = matrixCorr_detail::threshold_triplets::as_list(
    matrixCorr_detail::threshold_triplets::collect_upper_triplets(
      p, static_cast<std::size_t>(block_size), diag, threshold,
      lowrank::LowRankPcorBlocks{f}, n_threads
    )
  );
  const bool shrink = method == "shrink";
  out["rho"] = (method == "oas" ? f.weight : NA_REAL);
  out["jitter"] = f.jitter;
  out["shrinkage"] = (shrink ? f.weight : NA_REAL);
  out["shrinkage_estimated"] = Rcpp::LogicalVector::create(shrink ? static_cast<int>(estimated) : NA_LOGICAL);
  return out;
}
