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
#ifdef _OPENMP
#if defined(__unix__) || defined(__APPLE__)
#include <dlfcn.h>
#endif
#endif

#include "matrixCorr_detail.h"

using namespace Rcpp;
using namespace arma;

// ---- use helpers from matrixCorr_detail ----
using matrixCorr_detail::linalg::inv_sympd_safe;
using matrixCorr_detail::linalg::solve_sympd_safe;
using matrixCorr_detail::linalg::logdet_spd_safe;
using matrixCorr_detail::timeseries::ar1::kappa_T;
using matrixCorr_detail::timeseries::ar1::make_Cinv_by_method;
using matrixCorr_detail::indexing::BySubject;
using matrixCorr_detail::indexing::reindex;
using matrixCorr_detail::indexing::group_by_subject;
using matrixCorr_detail::design::build_U_base;
using matrixCorr_detail::design::gram_UtU;
using matrixCorr_detail::design::accumulate_Ut_vec;
using matrixCorr_detail::design::add_U_times;
using matrixCorr_detail::linalg::rows_take_to;
using matrixCorr_detail::moments::sample_var;
using matrixCorr_detail::timeseries::kappas::clamp01;
using matrixCorr_detail::timeseries::kappas::kappa_e_equal_ar1;
using matrixCorr_detail::timeseries::kappas::kappa_g_weighted;
using matrixCorr_detail::timeseries::kappas::kappa_e_weighted_ar1;

// =========================
// ==  helpers (thread guard)
// =========================
#ifdef _OPENMP
namespace detail_blas_guard {
inline bool env_flag_true(const char* key) {
  const char* val = std::getenv(key);
  if (!val) return false;
  if (!*val) return true;
  const char c0 = static_cast<char>(std::tolower(static_cast<unsigned char>(val[0])));
  return (c0 == '1' || c0 == 't' || c0 == 'y');
}

#if defined(__unix__) || defined(__APPLE__)
inline void* safe_dlsym(const char* symbol) {
  dlerror();
  void* ptr = dlsym(RTLD_DEFAULT, symbol);
  const char* err = dlerror();
  return (err == nullptr) ? ptr : nullptr;
}
#endif

struct BLASThreadGuard {
  int saved_openblas = -1;
  int saved_mkl      = -1;
  bool active        = false;
  using OB_get_t = int  (*)();
  using OB_set_t = void (*)(int);
  using MKL_get_t = int  (*)();
  using MKL_set_t = void (*)(int);
  using MKL_dyn_t = void (*)(int);
  OB_get_t  ob_get  = nullptr;
  OB_set_t  ob_set  = nullptr;
  OB_set_t  ob_set_local = nullptr;
  MKL_get_t mkl_get = nullptr;
  MKL_set_t mkl_set_local = nullptr;
  MKL_dyn_t mkl_set_dynamic = nullptr;

  explicit BLASThreadGuard(int one = 1, bool enable = true) : active(enable) {
    if (!active) return;
#if defined(__APPLE__)
    setenv("VECLIB_MAXIMUM_THREADS", "1", 1);
    setenv("ACCELERATE_MAX_THREADS", "1", 1);
#endif
#if defined(__unix__) || defined(__APPLE__)
    ob_get       = reinterpret_cast<OB_get_t>( safe_dlsym("openblas_get_num_threads") );
    ob_set       = reinterpret_cast<OB_set_t>( safe_dlsym("openblas_set_num_threads") );
    ob_set_local = reinterpret_cast<OB_set_t>( safe_dlsym("openblas_set_num_threads_local") );
    mkl_get = reinterpret_cast<MKL_get_t>( safe_dlsym("mkl_get_max_threads") );
    if (!mkl_get)
      mkl_get = reinterpret_cast<MKL_get_t>( safe_dlsym("MKL_Get_Max_Threads") );
    mkl_set_local = reinterpret_cast<MKL_set_t>( safe_dlsym("mkl_set_num_threads_local") );
    if (!mkl_set_local)
      mkl_set_local = reinterpret_cast<MKL_set_t>( safe_dlsym("MKL_Set_Num_Threads_Local") );
    mkl_set_dynamic = reinterpret_cast<MKL_dyn_t>( safe_dlsym("mkl_set_dynamic") );
#endif
    if (ob_get)   saved_openblas = ob_get();
    if (mkl_get)  saved_mkl      = mkl_get();
    if (ob_set_local)      ob_set_local(one);
    else if (ob_set)       ob_set(one);
    if (mkl_set_local)     mkl_set_local(one);
    if (mkl_set_dynamic)   mkl_set_dynamic(0);
  }
  ~BLASThreadGuard() {
    if (!active) return;
    if (saved_openblas > 0) {
      if (ob_set_local) ob_set_local(saved_openblas);
      else if (ob_set)  ob_set(saved_openblas);
    }
    if (saved_mkl > 0 && mkl_set_local) mkl_set_local(saved_mkl);
    if (mkl_set_dynamic) mkl_set_dynamic(1);
  }
};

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

inline bool guard_disabled() {
  return env_flag_true("MATRIXCORR_DISABLE_BLAS_GUARD");
}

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

// -------- local structs for caching --------
struct Cache {
  arma::mat UtU;   // r x r
  arma::vec Uty;   // r
  arma::mat Utx;   // r x p
  arma::vec Xty;   // p
  arma::mat XtX;   // p x p
  int n_i;
};

struct PrecompGen {
  int n_i = 0;
  std::vector<int> rows_ord;     // subject's rows, ordered by time
  std::vector<int> tim_ord;      // ordered time codes
  std::vector<int> met_ord;      // ordered method codes (may be -1)
  arma::mat X_i;                 // n_i x p
  arma::vec y_i;                 // n_i
  arma::mat Ueff;                // n_i x r_eff
  arma::mat Cinv;                // n_i x n_i (I if iid)
  // Precomputed with Cinv (no se scaling):
  arma::mat XTCX;   // p x p
  arma::vec XTCy;   // p
  arma::mat UTCX;   // r_eff x p
  arma::vec UTCy;   // r_eff
  arma::mat UCU;    // r_eff x r_eff
};

// Build per-subject blocks once (AR1 and/or extra Z)
static std::vector<PrecompGen>
  precompute_general_blocks(const arma::mat& X,
                            const arma::vec& y,
                            const BySubject& S,
                            const arma::mat& Z, bool has_extra, int qZ,
                            int nm_re, int nt_re, int nm_full, int nt_full,
                            bool use_ar1, double ar1_rho,
                            double /*eps*/) {
    const int m = static_cast<int>(S.rows.size());
    const int p = X.n_cols;
    const int r_base = 1 + (nm_re>0?nm_re:0) + (nt_re>0?nt_re:0);
    const int r_eff  = r_base + (has_extra ? qZ : 0);
    std::vector<PrecompGen> out(m);

#ifdef _OPENMP
    const bool parallel_subjects = (m > 1 && omp_get_max_threads() > 1);
#pragma omp parallel for schedule(static) if(parallel_subjects)
#endif
    for (int i=0; i<m; ++i) {
      const auto& rows_i = S.rows[i];
      const auto& met_i  = S.met[i];
      const auto& tim_i  = S.tim[i];
      const int n_i = static_cast<int>(rows_i.size());
      if (n_i == 0) continue;

      // order by time (NA last), stable within NA
      std::vector<int> ord(n_i);
      std::iota(ord.begin(), ord.end(), 0);
      std::stable_sort(ord.begin(), ord.end(), [&](int a, int b){
        int ta = tim_i[a], tb = tim_i[b];
        if (ta < 0 && tb < 0) return a < b;
        if (ta < 0) return false;
        if (tb < 0) return true;
        return ta < tb;
      });

      PrecompGen P;
      P.n_i = n_i;
      P.rows_ord.resize(n_i);
      P.tim_ord.resize(n_i);
      P.met_ord.assign(n_i, -1);
      P.X_i.set_size(n_i, p);
      P.y_i.set_size(n_i);

      for (int k = 0; k < n_i; ++k) {
        const int g = rows_i[ ord[k] ];
        P.rows_ord[k] = g;
        P.X_i.row(k) = X.row(g);
        P.y_i[k]     = y[g];
        P.tim_ord[k] = nt_full>0 ? tim_i[ ord[k] ] : -1;
        if (nm_full>0) P.met_ord[k] = met_i[ ord[k] ];
      }

      // Ueff = [1 | method dummies (nm_re) | time dummies (nt_re) | Zi?]
      arma::mat Ubase;
      build_U_base(P.met_ord, P.tim_ord, nm_re, nt_re, Ubase);
      if (has_extra) {
        arma::mat Zi;
        rows_take_to(Z, rows_i, Zi);
        // reorder rows to 'ord'
        arma::uvec ord_u = arma::conv_to<arma::uvec>::from(ord);
        Zi = Zi.rows(ord_u);
        P.Ueff.set_size(n_i, r_eff);
        P.Ueff.cols(0, r_base-1) = Ubase;
        P.Ueff.cols(r_base, r_eff-1) = Zi;
      } else {
        P.Ueff = std::move(Ubase);
      }

      // Cinv (AR1 or I), independent of se. Identity is the requested
      // independent-residual model, not a substitute for a failed AR(1) fit.
      P.Cinv.zeros(n_i, n_i);
      if (use_ar1 && nt_full > 0) {
        make_Cinv_by_method(P.tim_ord, P.met_ord, nm_full, ar1_rho, P.Cinv);
      } else if (use_ar1) {
        Rcpp::stop("The requested AR(1) residual structure cannot be estimated because the time dimension is empty.");
      } else {
        P.Cinv.eye(n_i, n_i);
      }

      // Precompute with Cinv
      arma::mat CX = P.Cinv * P.X_i;
      arma::vec Cy = P.Cinv * P.y_i;
      P.XTCX = P.X_i.t() * CX;
      P.XTCy = P.X_i.t() * Cy;

      arma::mat CU = P.Cinv * P.Ueff;
      P.UTCX = P.Ueff.t() * CX;
      P.UTCy = P.Ueff.t() * Cy;
      P.UCU  = P.Ueff.t() * CU;

      out[i] = std::move(P);
    }
    return out;
  }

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
    double sb_zero_tol = 1e-10,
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

  // EM init
  double sa  = 1.0;
  double sab = (nm_re>0 ? 0.5 : 0.0);
  double sag = (nt_re>0 ? 0.5 : 0.0);
  double se  = 1.0;
  arma::vec tau2; if (has_extra) tau2 = arma::vec(qZ, arma::fill::value(0.5));
  const double eps = 1e-10;
  arma::vec beta(p, arma::fill::zeros);

  const int r = 1 + (nm_re>0?nm_re:0) + (nt_re>0?nt_re:0);
  const int r_eff = r + (has_extra ? qZ : 0);

  // ---------- Precompute invariants ----------
  // IID residual path cache
  std::vector<Cache> C_iid;
  bool iid_shared_utu = false;
  arma::mat iid_utu_ref;
  if (!(use_ar1 || has_extra)) {
    C_iid.resize(m);
    for (int i=0; i<m; ++i) {
      const auto& rows = S.rows[i];
      const auto& met  = S.met[i];
      const auto& tim  = S.tim[i];
      const int   n_i  = (int)rows.size();
      C_iid[i].n_i = n_i;

      C_iid[i].UtU.set_size(r,r);
      gram_UtU(met, tim, n_i, nm_re, nt_re, C_iid[i].UtU);

      C_iid[i].Uty.set_size(r);
      accumulate_Ut_vec(rows, met, tim, nm_re, nt_re, [&](int idx){ return y[idx]; }, C_iid[i].Uty);

      C_iid[i].Utx.set_size(r, p);
      for (int k=0;k<p;++k) {
        arma::vec tmp(r, arma::fill::zeros);
        accumulate_Ut_vec(rows, met, tim, nm_re, nt_re, [&](int idx){ return X(idx,k); }, tmp);
        C_iid[i].Utx.col(k) = tmp;
      }

      C_iid[i].Xty.set_size(p);
      C_iid[i].XtX.zeros(p,p);
      for (int k=0; k<p; ++k) {
        double sxy = 0.0;
        for (int idx : rows) sxy += X(idx,k) * y[idx];
        C_iid[i].Xty[k] = sxy;
        for (int l=k; l<p; ++l) {
          double sxx = 0.0;
          for (int idx : rows) sxx += X(idx,k) * X(idx,l);
          C_iid[i].XtX(k,l) = sxx;
          if (l!=k) C_iid[i].XtX(l,k) = sxx;
        }
      }
    }

    if (m > 0 && C_iid[0].n_i > 0) {
      iid_shared_utu = true;
      iid_utu_ref = C_iid[0].UtU;
      for (int i = 1; i < m; ++i) {
        if (C_iid[i].n_i == 0) continue;
        if (!arma::approx_equal(C_iid[i].UtU, iid_utu_ref, "absdiff", 0.0)) {
          iid_shared_utu = false;
          break;
        }
      }
    }
  }

  // General path cache: AR(1) and/or extra Z
  std::vector<PrecompGen> PG;
  if (use_ar1 || has_extra) {
    PG = precompute_general_blocks(X, y, S, Z, has_extra, qZ,
                                   nm_re, nt_re, nm, nt,
                                   use_ar1, ar1_rho, eps);
  }

  // delta-method accumulators
  std::vector<double> sa_term(m, 0.0);
  std::vector<double> sab_term(m, 0.0);
  std::vector<double> sag_term(m, 0.0);
  std::vector<double> se_term(m, 0.0);

#ifdef _OPENMP
  const int nthreads = omp_get_max_threads();
  std::vector<arma::mat> XtViX_tls(nthreads, arma::mat(p,p, arma::fill::zeros));
  std::vector<arma::vec> XtViy_tls(nthreads, arma::vec(p, arma::fill::zeros));
#endif

  // ===================== EM iterations =====================
  for (int iter=0; iter<max_iter; ++iter) {

    // (1) Assemble XtViX, XtViy
    arma::mat XtViX(p,p,arma::fill::zeros);
    arma::vec XtViy(p, arma::fill::zeros);

    if (use_ar1 || has_extra) {
      const double inv_se = 1.0 / std::max(se, eps);

      arma::vec prior_prec(r_eff, fill::zeros);
      {
        int pos = 0;
        prior_prec[pos++] = 1.0 / std::max(sa,  eps);
        for (int l=0; l<nm_re; ++l) prior_prec[pos++] = 1.0 / std::max(sab, eps);
        for (int t=0; t<nt_re; ++t) prior_prec[pos++] = 1.0 / std::max(sag, eps);
        for (int j=0; j<qZ;    ++j) prior_prec[pos++] = 1.0 / std::max(tau2[j], eps);
      }

#ifdef _OPENMP
      for (int t=0; t<nthreads; ++t) {
        XtViX_tls[t].zeros();
        XtViy_tls[t].zeros();
      }
#pragma omp parallel for schedule(static) if(nthreads > 1)
      for (int i=0; i<m; ++i) {
        if (PG[i].n_i == 0) continue;
        int tid = omp_get_thread_num();
        arma::mat M(r_eff, r_eff, fill::zeros);
        M.diag() = prior_prec;
        M += inv_se * PG[i].UCU;

        arma::vec S_y = inv_se * PG[i].UTCy;
        arma::mat S_X = inv_se * PG[i].UTCX;
        arma::mat A(r_eff, 1+p);
        A.col(0)      = S_y;
        A.cols(1, p)  = S_X;
        arma::mat Zsol = solve_sympd_safe(M, A);

        arma::vec Z_y = Zsol.col(0);
        arma::mat Z_X = Zsol.cols(1, p);
        XtViy_tls[tid] += (inv_se * PG[i].XTCy) - (S_X.t() * Z_y);
        XtViX_tls[tid] += arma::symmatu((inv_se * PG[i].XTCX) - (S_X.t() * Z_X));
      }
      for (int t=0; t<nthreads; ++t) { XtViX += XtViX_tls[t]; XtViy += XtViy_tls[t]; }
#else
      for (int i=0; i<m; ++i) {
        if (PG[i].n_i == 0) continue;

        arma::mat M(r_eff, r_eff, fill::zeros);
        M.diag() = prior_prec;
        M += inv_se * PG[i].UCU;

        arma::vec S_y = inv_se * PG[i].UTCy;
        arma::mat S_X = inv_se * PG[i].UTCX;
        arma::mat A(r_eff, 1+p);
        A.col(0)      = S_y;
        A.cols(1, p)  = S_X;
        arma::mat Zsol = solve_sympd_safe(M, A);

        arma::vec Z_y = Zsol.col(0);
        arma::mat Z_X = Zsol.cols(1, p);
        XtViy += (inv_se * PG[i].XTCy) - (S_X.t() * Z_y);
        XtViX += arma::symmatu((inv_se * PG[i].XTCX) - (S_X.t() * Z_X));
      }
#endif

    } else {
      // IID path (uses cached sufficient stats)
      const double inv_se = 1.0 / std::max(se, eps);
      arma::mat Minv_shared_beta;
      bool use_shared_beta = false;
      if (iid_shared_utu) {
        arma::mat M_shared(r, r, arma::fill::zeros);
        M_shared(0,0) = 1.0 / std::max(sa, eps);
        int off = 1;
        if (nm_re>0) { for (int l=0; l<nm_re; ++l) M_shared(off+l, off+l) = 1.0 / std::max(sab, eps); off += nm_re; }
        if (nt_re>0) { for (int t=0; t<nt_re; ++t) M_shared(off+t, off+t) = 1.0 / std::max(sag, eps); }
        M_shared += inv_se * iid_utu_ref;
        use_shared_beta = inv_sympd_safe(Minv_shared_beta, M_shared) && Minv_shared_beta.is_finite();
      }
#ifdef _OPENMP
      for (int t=0; t<nthreads; ++t) {
        XtViX_tls[t].zeros();
        XtViy_tls[t].zeros();
      }
#pragma omp parallel for schedule(static) if(nthreads > 1)
      for (int i=0; i<m; ++i) {
        const Cache& Ci = C_iid[i];
        if (Ci.n_i == 0) continue;
        int tid = omp_get_thread_num();

        arma::vec S_y = Ci.Uty * inv_se;
        arma::mat S_X = Ci.Utx * inv_se;
        arma::mat A(r, 1+p);
        A.col(0)    = S_y;
        A.cols(1,p) = S_X;
        arma::mat Zsol = use_shared_beta ? (Minv_shared_beta * A) : arma::mat();
        if (!use_shared_beta) {
          arma::mat M(r,r,fill::zeros);
          M(0,0) = 1.0 / std::max(sa,  eps);
          int off = 1;
          if (nm_re>0) { for (int l=0; l<nm_re; ++l) M(off+l, off+l) = 1.0 / std::max(sab, eps); off += nm_re; }
          if (nt_re>0) { for (int t=0; t<nt_re; ++t) M(off+t, off+t) = 1.0 / std::max(sag, eps); }
          M += inv_se * Ci.UtU;
          Zsol = solve_sympd_safe(M, A);
        }

        arma::vec Z_y = Zsol.col(0);
        arma::mat Z_X = Zsol.cols(1,p);
        XtViy_tls[tid] += (inv_se * Ci.Xty) - (S_X.t() * Z_y);
        XtViX_tls[tid] += arma::symmatu((inv_se * Ci.XtX) - (S_X.t() * Z_X));
      }
      for (int t=0; t<nthreads; ++t) { XtViX += XtViX_tls[t]; XtViy += XtViy_tls[t]; }
#else
      for (int i=0; i<m; ++i) {
        const Cache& Ci = C_iid[i];
        if (Ci.n_i == 0) continue;

        arma::vec S_y = Ci.Uty * inv_se;
        arma::mat S_X = Ci.Utx * inv_se;
        arma::mat A(r, 1+p);
        A.col(0)    = S_y;
        A.cols(1,p) = S_X;
        arma::mat Zsol = use_shared_beta ? (Minv_shared_beta * A) : arma::mat();
        if (!use_shared_beta) {
          arma::mat M(r,r,fill::zeros);
          M(0,0) = 1.0 / std::max(sa,  eps);
          int off = 1;
          if (nm_re>0) { for (int l=0; l<nm_re; ++l) M(off+l, off+l) = 1.0 / std::max(sab, eps); off += nm_re; }
          if (nt_re>0) { for (int t=0; t<nt_re; ++t) M(off+t, off+t) = 1.0 / std::max(sag, eps); }
          M += inv_se * Ci.UtU;
          Zsol = solve_sympd_safe(M, A);
        }

        arma::vec Z_y = Zsol.col(0);
        arma::mat Z_X = Zsol.cols(1,p);
        XtViy += (inv_se * Ci.Xty) - (S_X.t() * Z_y);
        XtViX += arma::symmatu((inv_se * Ci.XtX) - (S_X.t() * Z_X));
      }
#endif
    }

    // Integrating the fixed effects adds their GLS uncertainty to the
    // conditional second moments of both random effects and residuals.
    arma::mat fixed_vcov;
    arma::mat fixed_root;
    if (!inv_sympd_safe(fixed_vcov, XtViX) || !arma::chol(fixed_root, fixed_vcov, "lower")) {
      Rcpp::stop("Cannot estimate the fixed effects for REML.");
    }
    beta = fixed_vcov * XtViy;

    // W = M^{-1} U' R^{-1} X. The two corrections are the squared row
    // norms of W L and tr[L' (X-UW)' C^{-1} (X-UW) L], with LL' = Var(beta).
    const double inv_se = 1.0 / se;
    auto reml_moments = [&](const arma::vec& b, const arma::mat& Minv,
                            const arma::mat& Ucx, const arma::mat& Ucu,
                            const arma::mat& Xcx, double& residual_trace) -> arma::vec {
      const arma::mat UcxL = Ucx * fixed_root;
      const arma::mat WL = inv_se * (Minv * UcxL);
      residual_trace += arma::trace(Minv * Ucu) +
        arma::accu(fixed_root % (Xcx * fixed_root)) -
        2.0 * arma::accu(WL % UcxL) + arma::accu(WL % (Ucu * WL));
      return arma::square(b) + Minv.diag() + arma::sum(arma::square(WL), 1);
    };

    // (3) M-step: update variances
    double sa_acc = 0.0, sab_acc = 0.0, sag_acc = 0.0;
    double se_sumsq = 0.0, se_trace = 0.0;
    arma::vec r_global = y - X * beta;
    arma::vec tau2_acc; if (has_extra) tau2_acc = arma::vec(qZ, arma::fill::zeros);

    if (use_ar1 || has_extra) {
      const double inv_se = 1.0 / std::max(se, eps);
      arma::vec prior_prec(r_eff, fill::zeros);
      {
        int pos = 0;
        prior_prec[pos++] = 1.0 / std::max(sa,  eps);
        for (int l=0; l<nm_re; ++l) prior_prec[pos++] = 1.0 / std::max(sab, eps);
        for (int t=0; t<nt_re; ++t) prior_prec[pos++] = 1.0 / std::max(sag, eps);
        for (int j=0; j<qZ;    ++j) prior_prec[pos++] = 1.0 / std::max(tau2[j], eps);
      }

#ifdef _OPENMP
      int nthreads2 = omp_get_max_threads();
      std::vector<double> sa_tls(nthreads2,0.0), sab_tls(nthreads2,0.0),
      sag_tls(nthreads2,0.0), ss_tls(nthreads2,0.0),
      tr_tls(nthreads2,0.0);
      std::vector<arma::vec> tau2_tls(nthreads2, arma::vec(qZ, arma::fill::zeros));
#pragma omp parallel for schedule(static) if(nthreads2 > 1)
      for (int i=0; i<m; ++i) {
        if (PG[i].n_i == 0) continue;
        int tid = omp_get_thread_num();

        arma::vec r_i(PG[i].n_i);
        for (int t=0; t<PG[i].n_i; ++t) r_i[t] = r_global[ PG[i].rows_ord[t] ];

        arma::mat M(r_eff, r_eff, fill::zeros);
        M.diag() = prior_prec;
        M += inv_se * PG[i].UCU;

        arma::vec Utr = inv_se * ( PG[i].Ueff.t() * (PG[i].Cinv * r_i) );
        arma::mat Minv;
        inv_sympd_safe(Minv, M);
        arma::vec b_i = Minv * Utr;

        arma::vec e = r_i - PG[i].Ueff * b_i;
        const double ss = arma::dot(e, PG[i].Cinv * e);
        double trace = 0.0;
        const arma::vec moments = reml_moments(b_i, Minv, PG[i].UTCX, PG[i].UCU,
                                               PG[i].XTCX, trace);
        ss_tls[tid] += ss;
        tr_tls[tid] += trace;
        se_term[i] = (ss + trace) / PG[i].n_i;
        sa_term[i] = moments[0];
        sa_tls[tid] += sa_term[i];
        int pos = 1;
        if (nm_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nm_re - 1));
          sab_tls[tid] += sum;
          sab_term[i] = sum / nm_re;
          pos += nm_re;
        }
        if (nt_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nt_re - 1));
          sag_tls[tid] += sum;
          sag_term[i] = sum / nt_re;
          pos += nt_re;
        }
        if (has_extra) tau2_tls[tid] += moments.tail(qZ);
      }
      for (int t=0; t<nthreads2; ++t) {
        sa_acc  += sa_tls[t];
        sab_acc += sab_tls[t];
        sag_acc += sag_tls[t];
        se_sumsq+= ss_tls[t];
        se_trace+= tr_tls[t];
        if (has_extra) tau2_acc += tau2_tls[t];
      }
#else
      for (int i=0; i<m; ++i) {
        if (PG[i].n_i == 0) continue;

        arma::vec r_i(PG[i].n_i);
        for (int t=0; t<PG[i].n_i; ++t) r_i[t] = r_global[ PG[i].rows_ord[t] ];

        arma::mat M(r_eff, r_eff, fill::zeros);
        M.diag() = prior_prec;
        M += inv_se * PG[i].UCU;

        arma::vec Utr = inv_se * ( PG[i].Ueff.t() * (PG[i].Cinv * r_i) );
        arma::mat Minv;
        inv_sympd_safe(Minv, M);
        arma::vec b_i = Minv * Utr;

        arma::vec e = r_i - PG[i].Ueff * b_i;
        const double ss = arma::dot(e, PG[i].Cinv * e);
        double trace = 0.0;
        const arma::vec moments = reml_moments(b_i, Minv, PG[i].UTCX, PG[i].UCU,
                                               PG[i].XTCX, trace);
        se_sumsq += ss;
        se_trace += trace;
        se_term[i] = (ss + trace) / PG[i].n_i;
        sa_term[i] = moments[0];
        sa_acc += sa_term[i];
        int pos = 1;
        if (nm_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nm_re - 1));
          sab_acc += sum;
          sab_term[i] = sum / nm_re;
          pos += nm_re;
        }
        if (nt_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nt_re - 1));
          sag_acc += sum;
          sag_term[i] = sum / nt_re;
          pos += nt_re;
        }
        if (has_extra) tau2_acc += moments.tail(qZ);
      }
#endif

    } else {
      // IID path
      const double inv_se_iid = 1.0 / std::max(se, eps);
      arma::mat Minv_shared_mstep;
      bool use_shared_mstep = false;
      if (iid_shared_utu) {
        arma::mat M_shared(r, r, arma::fill::zeros);
        M_shared(0,0) = 1.0 / std::max(sa, eps);
        int off = 1;
        if (nm_re>0) { for (int l=0; l<nm_re; ++l) M_shared(off+l, off+l) = 1.0 / std::max(sab, eps); off += nm_re; }
        if (nt_re>0) { for (int t=0; t<nt_re; ++t) M_shared(off+t, off+t) = 1.0 / std::max(sag, eps); }
        M_shared += inv_se_iid * iid_utu_ref;
        use_shared_mstep = inv_sympd_safe(Minv_shared_mstep, M_shared) && Minv_shared_mstep.is_finite();
      }
#ifdef _OPENMP
      int nthreads2 = omp_get_max_threads();
      std::vector<double> sa_tls(nthreads2,0.0), sab_tls(nthreads2,0.0),
      sag_tls(nthreads2,0.0), ss_tls(nthreads2,0.0),
      tr_tls(nthreads2,0.0);
#pragma omp parallel for schedule(static) if(nthreads2 > 1)
      for (int i=0; i<m; ++i) {
        const Cache& Ci = C_iid[i];
        if (Ci.n_i == 0) continue;
        int tid = omp_get_thread_num();

        arma::vec Utr = (Ci.Uty - Ci.Utx * beta) / std::max(se,eps);
        arma::vec b_i;
        arma::mat Minv;
        if (use_shared_mstep) {
          b_i = Minv_shared_mstep * Utr;
          Minv = Minv_shared_mstep;
        } else {
          arma::mat M(r,r, fill::zeros);
          M(0,0) = 1.0 / std::max(sa, eps);
          int off = 1;
          if (nm_re>0) { for (int l=0;l<nm_re;++l) M(off+l, off+l) = 1.0/std::max(sab,eps); off += nm_re; }
          if (nt_re>0) { for (int t=0;t<nt_re;++t) M(off+t, off+t) = 1.0/std::max(sag,eps); }
          M += (1.0/std::max(se,eps)) * Ci.UtU;
          inv_sympd_safe(Minv, M);
          b_i = Minv * Utr;
        }

        arma::vec r_i(Ci.n_i);
        for (int t=0; t<Ci.n_i; ++t) r_i[t] = r_global[ S.rows[i][t] ];

        arma::vec Ub(Ci.n_i, arma::fill::zeros);
        add_U_times(S.rows[i], S.met[i], S.tim[i], nm_re, nt_re, b_i, Ub);

        double ss = 0.0;
        for (int t = 0; t < Ci.n_i; ++t) {
          const double e = r_i[t] - Ub[t];
          ss += e * e;
        }
        double trace = 0.0;
        const arma::vec moments = reml_moments(b_i, Minv, Ci.Utx, Ci.UtU, Ci.XtX, trace);
        ss_tls[tid] += ss;
        tr_tls[tid] += trace;
        se_term[i] = (ss + trace) / Ci.n_i;
        sa_term[i] = moments[0];
        sa_tls[tid] += sa_term[i];
        int pos = 1;
        if (nm_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nm_re - 1));
          sab_tls[tid] += sum;
          sab_term[i] = sum / nm_re;
          pos += nm_re;
        }
        if (nt_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nt_re - 1));
          sag_tls[tid] += sum;
          sag_term[i] = sum / nt_re;
          pos += nt_re;
        }
      }
      for (int t=0;t<nthreads2;++t) {
        sa_acc+=sa_tls[t]; sab_acc+=sab_tls[t]; sag_acc+=sag_tls[t];
        se_sumsq+=ss_tls[t]; se_trace+=tr_tls[t];
      }
#else
      for (int i=0; i<m; ++i) {
        const Cache& Ci = C_iid[i];
        if (Ci.n_i == 0) continue;

        arma::vec Utr = (Ci.Uty - Ci.Utx * beta) / std::max(se,eps);
        arma::vec b_i;
        arma::mat Minv;
        if (use_shared_mstep) {
          b_i = Minv_shared_mstep * Utr;
          Minv = Minv_shared_mstep;
        } else {
          arma::mat M(r,r, fill::zeros);
          M(0,0) = 1.0 / std::max(sa, eps);
          int off = 1;
          if (nm_re>0) { for (int l=0;l<nm_re;++l) M(off+l, off+l) = 1.0/std::max(sab,eps); off += nm_re; }
          if (nt_re>0) { for (int t=0;t<nt_re;++t) M(off+t, off+t) = 1.0/std::max(sag,eps); }
          M += (1.0/std::max(se,eps)) * Ci.UtU;
          inv_sympd_safe(Minv, M);
          b_i = Minv * Utr;
        }

        arma::vec r_i(Ci.n_i);
        for (int t=0; t<Ci.n_i; ++t) r_i[t] = r_global[ S.rows[i][t] ];

        arma::vec Ub(Ci.n_i, arma::fill::zeros);
        add_U_times(S.rows[i], S.met[i], S.tim[i], nm_re, nt_re, b_i, Ub);

        double ss = 0.0;
        for (int t = 0; t < Ci.n_i; ++t) {
          const double e = r_i[t] - Ub[t];
          ss += e * e;
        }
        double trace = 0.0;
        const arma::vec moments = reml_moments(b_i, Minv, Ci.Utx, Ci.UtU, Ci.XtX, trace);
        se_sumsq += ss;
        se_trace += trace;
        se_term[i] = (ss + trace) / Ci.n_i;
        sa_term[i] = moments[0];
        sa_acc += sa_term[i];
        int pos = 1;
        if (nm_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nm_re - 1));
          sab_acc += sum;
          sab_term[i] = sum / nm_re;
          pos += nm_re;
        }
        if (nt_re > 0) {
          const double sum = arma::accu(moments.subvec(pos, pos + nt_re - 1));
          sag_acc += sum;
          sag_term[i] = sum / nt_re;
          pos += nt_re;
        }
      }
#endif
    }

    double sa_new = std::max(sa_acc / m, eps);
    double sab_new = nm_re > 0 ? std::max(sab_acc / (m * nm_re), eps) : 0.0;
    double sag_new = nt_re > 0 ? std::max(sag_acc / (m * nt_re), eps) : 0.0;
    arma::vec tau2_new = tau2;
    if (has_extra) {
      for (int j = 0; j < qZ; ++j) tau2_new[j] = std::max(tau2_acc[j] / m, eps);
    }
    double se_new = std::max((se_sumsq + se_trace) / n, eps);

    double diff = std::fabs(sa_new - sa)
      + std::fabs(sab_new - sab)
      + std::fabs(sag_new - sag)
      + (has_extra ? arma::accu(arma::abs(tau2_new - tau2)) : 0.0)
      + std::fabs(se_new  - se);
      sa = sa_new; sab = sab_new; sag = sag_new; se = se_new; if (has_extra) tau2 = tau2_new;
      if (diff < tol) break;
  } // EM loop

  // ---------------- VarFix ----------------
  arma::mat XtViX_final(p,p,arma::fill::zeros);
  arma::vec XtViy_final(p, arma::fill::zeros);
  if (use_ar1 || has_extra) {
    const double inv_se = 1.0 / std::max(se, eps);
    arma::vec prior_prec(r_eff, fill::zeros);
    int pos = 0;
    prior_prec[pos++] = 1.0 / std::max(sa,  eps);
    for (int l=0; l<nm_re; ++l) prior_prec[pos++] = 1.0 / std::max(sab, eps);
    for (int t=0; t<nt_re; ++t) prior_prec[pos++] = 1.0 / std::max(sag, eps);
    for (int j=0; j<qZ;    ++j) prior_prec[pos++] = 1.0 / std::max(tau2[j], eps);

#ifdef _OPENMP
    int nthreads3 = omp_get_max_threads();
    std::vector<arma::mat> XtViX_tls2(nthreads3, arma::mat(p,p, arma::fill::zeros));
    std::vector<arma::vec> XtViy_tls2(nthreads3, arma::vec(p, arma::fill::zeros));
#pragma omp parallel for schedule(static) if(nthreads3 > 1)
    for (int i=0; i<m; ++i) {
      if (PG[i].n_i == 0) continue;
      int tid = omp_get_thread_num();
      arma::mat M(r_eff, r_eff, fill::zeros);
      M.diag() = prior_prec;
      M += inv_se * PG[i].UCU;

      arma::mat S_ux = inv_se * PG[i].UTCX;     // r_eff x p
      arma::mat Zx   = solve_sympd_safe(M, S_ux);
      XtViX_tls2[tid] += arma::symmatu((inv_se * PG[i].XTCX) - (S_ux.t() * Zx));
      XtViy_tls2[tid] += inv_se * (PG[i].XTCy - Zx.t() * PG[i].UTCy);
    }
    for (int t = 0; t < nthreads3; ++t) {
      XtViX_final += XtViX_tls2[t];
      XtViy_final += XtViy_tls2[t];
    }
#else
    for (int i=0; i<m; ++i) {
      if (PG[i].n_i == 0) continue;
      arma::mat M(r_eff, r_eff, fill::zeros);
      M.diag() = prior_prec;
      M += inv_se * PG[i].UCU;

      arma::mat S_ux = inv_se * PG[i].UTCX;
      arma::mat Zx   = solve_sympd_safe(M, S_ux);
      XtViX_final += arma::symmatu((inv_se * PG[i].XTCX) - (S_ux.t() * Zx));
      XtViy_final += inv_se * (PG[i].XTCy - Zx.t() * PG[i].UTCy);
    }
#endif
  } else {
    const double inv_se_final = 1.0 / std::max(se, eps);
    arma::mat Minv_shared_final;
    bool use_shared_final = false;
    if (iid_shared_utu) {
      arma::mat M_shared(r, r, arma::fill::zeros);
      M_shared(0,0) = 1.0 / std::max(sa, eps);
      int off = 1;
      if (nm_re>0) { for (int l=0; l<nm_re; ++l) M_shared(off+l, off+l) = 1.0/std::max(sab,eps); off += nm_re; }
      if (nt_re>0) { for (int t=0; t<nt_re; ++t) M_shared(off+t, off+t) = 1.0/std::max(sag,eps); }
      M_shared += inv_se_final * iid_utu_ref;
      use_shared_final = inv_sympd_safe(Minv_shared_final, M_shared) && Minv_shared_final.is_finite();
    }
#ifdef _OPENMP
    int nthreads3 = omp_get_max_threads();
    std::vector<arma::mat> XtViX_tls2(nthreads3, arma::mat(p,p, arma::fill::zeros));
    std::vector<arma::vec> XtViy_tls2(nthreads3, arma::vec(p, arma::fill::zeros));
#pragma omp parallel for schedule(static) if(nthreads3 > 1)
    for (int i=0; i<m; ++i) {
      const Cache& Ci = C_iid[i];
      if (Ci.n_i == 0) continue;
      int tid = omp_get_thread_num();
      arma::mat S_ux = Ci.Utx * inv_se_final;
      arma::mat Zx = use_shared_final ? (Minv_shared_final * S_ux) : arma::mat();
      if (!use_shared_final) {
        arma::mat M(r,r, fill::zeros);
        M(0,0) = 1.0 / std::max(sa, eps);
        int off = 1;
        if (nm_re>0) { for (int l=0;l<nm_re;++l) M(off+l, off+l) = 1.0/std::max(sab,eps); off += nm_re; }
        if (nt_re>0) { for (int t=0;t<nt_re;++t) M(off+t, off+t) = 1.0/std::max(sag,eps); }
        M += inv_se_final * Ci.UtU;
        Zx = solve_sympd_safe(M, S_ux);
      }
      XtViX_tls2[tid] += arma::symmatu((inv_se_final * Ci.XtX) - (S_ux.t() * Zx));
      XtViy_tls2[tid] += inv_se_final * (Ci.Xty - Zx.t() * Ci.Uty);
    }
    for (int t = 0; t < nthreads3; ++t) {
      XtViX_final += XtViX_tls2[t];
      XtViy_final += XtViy_tls2[t];
    }
#else
    for (int i=0; i<m; ++i) {
      const Cache& Ci = C_iid[i];
      if (Ci.n_i == 0) continue;
      arma::mat S_ux = Ci.Utx * inv_se_final;
      arma::mat Zx = use_shared_final ? (Minv_shared_final * S_ux) : arma::mat();
      if (!use_shared_final) {
        arma::mat M(r,r, fill::zeros);
        M(0,0) = 1.0 / std::max(sa, eps);
        int off = 1;
        if (nm_re>0) { for (int l=0;l<nm_re;++l) M(off+l, off+l) = 1.0/std::max(sab,eps); off += nm_re; }
        if (nt_re>0) { for (int t=0;t<nt_re;++t) M(off+t, off+t) = 1.0/std::max(sag,eps); }
        M += inv_se_final * Ci.UtU;
        Zx = solve_sympd_safe(M, S_ux);
      }
      XtViX_final += arma::symmatu((inv_se_final * Ci.XtX) - (S_ux.t() * Zx));
      XtViy_final += inv_se_final * (Ci.Xty - Zx.t() * Ci.Uty);
    }
#endif
  }

  arma::mat VarFix;
  if (!inv_sympd_safe(VarFix, XtViX_final)) Rcpp::stop("Failed to invert XtViX.");
  if (!VarFix.is_finite()) Rcpp::stop("VarFix is not finite");

  beta = VarFix * XtViy_final;

  if (ll_only) {
    // Fast path used by internal REML-LRT and rho profiling: only return REML log-likelihood.
    const double two_pi = 2.0 * std::acos(-1.0);

    const double lg_sa  = std::log(std::max(sa,  eps));
    const double lg_sab = (nm_re>0 ? std::log(std::max(sab, eps)) : 0.0);
    const double lg_sag = (nt_re>0 ? std::log(std::max(sag, eps)) : 0.0);
    double sum_lg_tau = 0.0;
    if (has_extra) {
      for (int j=0; j<qZ; ++j) sum_lg_tau += std::log(std::max(tau2[j], eps));
    }

    double logdetG_one = 0.0;
    logdetG_one += lg_sa;
    if (nm_re>0) logdetG_one += nm_re * lg_sab;
    if (nt_re>0) logdetG_one += nt_re * lg_sag;
    logdetG_one += sum_lg_tau;

    double sum_logdetR  = 0.0;
    double sum_logdetM  = 0.0;
    arma::vec XtViy_final(p, arma::fill::zeros);
    double yTRVY_final  = 0.0;

    if (use_ar1 || has_extra) {
      const double inv_se = 1.0 / std::max(se, eps);

      arma::vec prior_prec(r_eff, fill::zeros);
      int pos2 = 0;
      prior_prec[pos2++] = 1.0 / std::max(sa,  eps);
      for (int l=0; l<nm_re; ++l) prior_prec[pos2++] = 1.0 / std::max(sab, eps);
      for (int t=0; t<nt_re; ++t) prior_prec[pos2++] = 1.0 / std::max(sag, eps);
      for (int j=0; j<qZ;    ++j) prior_prec[pos2++] = 1.0 / std::max(tau2[j], eps);

      const double lg_se = std::log(std::max(se, eps));
      for (int i=0; i<m; ++i) {
        if (PG[i].n_i == 0) continue;

        if (use_ar1 && nt > 0) {
          // R_i = se * C_i, and we already have Cinv_i = C_i^{-1} (by method)
          // log|R_i| = n_i*log(se) + log|C_i| = n_i*lg_se - log|Cinv_i|
          sum_logdetR += PG[i].n_i * lg_se - logdet_spd_safe(PG[i].Cinv);
        } else {
          sum_logdetR += PG[i].n_i * lg_se;
        }

        arma::mat M(r_eff, r_eff, fill::zeros);
        M.diag() = prior_prec;
        M += inv_se * PG[i].UCU;

        sum_logdetM += logdet_spd_safe(M);

        double yTRiny = inv_se * arma::as_scalar( PG[i].y_i.t() * (PG[i].Cinv * PG[i].y_i) );
        arma::vec S_uy = inv_se * PG[i].UTCy;
        arma::mat Minv; inv_sympd_safe(Minv, M);
        double corr = arma::as_scalar(S_uy.t() * (Minv * S_uy));
        yTRVY_final += (yTRiny - corr);

        arma::mat S_ux = inv_se * PG[i].UTCX;
        arma::vec tmpv = inv_se * PG[i].XTCy;
        XtViy_final += tmpv - S_ux.t() * (Minv * S_uy);
      }
    } else {
      const double inv_se_iid = 1.0 / std::max(se, eps);
      arma::mat Minv_shared_ll;
      bool use_shared_ll = false;
      double shared_logdetM = NA_REAL;
      if (iid_shared_utu) {
        arma::mat M_shared(r, r, arma::fill::zeros);
        M_shared(0,0) = 1.0 / std::max(sa, eps);
        int off = 1;
        if (nm_re>0) { for (int l=0; l<nm_re; ++l) M_shared(off+l, off+l) = 1.0/std::max(sab, eps); off += nm_re; }
        if (nt_re>0) { for (int t=0; t<nt_re; ++t) M_shared(off+t, off+t) = 1.0/std::max(sag, eps); }
        M_shared += inv_se_iid * iid_utu_ref;
        use_shared_ll = inv_sympd_safe(Minv_shared_ll, M_shared) && Minv_shared_ll.is_finite();
        if (use_shared_ll) shared_logdetM = logdet_spd_safe(M_shared);
      }
      for (int i=0; i<m; ++i) {
        const Cache& Ci = C_iid[i];
        if (Ci.n_i == 0) continue;

        sum_logdetR += Ci.n_i * std::log(std::max(se, eps));

        arma::mat Minv;
        if (use_shared_ll) {
          Minv = Minv_shared_ll;
        } else {
          arma::mat M(r,r, fill::zeros);
          M(0,0) = 1.0 / std::max(sa,  eps);
          int off = 1;
          if (nm_re>0) { for (int l=0; l<nm_re; ++l) M(off+l, off+l) = 1.0/std::max(sab, eps); off += nm_re; }
          if (nt_re>0) { for (int t=0; t<nt_re; ++t) M(off+t, off+t) = 1.0/std::max(sag, eps); }
          M += (1.0/std::max(se, eps)) * Ci.UtU;
          sum_logdetM += logdet_spd_safe(M);
          inv_sympd_safe(Minv, M);
        }
        if (use_shared_ll) {
          sum_logdetM += shared_logdetM;
        }

        arma::vec S_uy = (1.0/std::max(se, eps)) * (Ci.Uty);

        double y2 = 0.0;
        for (int idx : S.rows[i]) { const double yi = y[idx]; y2 += yi * yi; }
        double yTRiny = (1.0/std::max(se, eps)) * y2;

        double corr = arma::as_scalar(S_uy.t() * (Minv * S_uy));
        yTRVY_final += (yTRiny - corr);

        arma::mat S_ux = (1.0/std::max(se, eps)) * Ci.Utx;
        arma::vec tmpv = (1.0/std::max(se, eps)) * Ci.Xty;
        XtViy_final += tmpv - S_ux.t() * (Minv * S_uy);
      }
    }

    double logdetXtViX = logdet_spd_safe(XtViX_final);
    double yPy = yTRVY_final - arma::as_scalar( XtViy_final.t() * (VarFix * XtViy_final) );
    double reml_loglik = -0.5 * (
      ((double)n - (double)p) * std::log(two_pi)
      + sum_logdetR
      + (double)m * logdetG_one
      + sum_logdetM
      + logdetXtViX
      + yPy
    );

    return Rcpp::List::create(
      _["reml_loglik"] = reml_loglik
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
    // L contains undirected method-pair contrasts only.
    // Therefore the normalising denominator must match the number of
    // constructed contrasts, not the directed-pair count nm * (nm - 1).
    const double den = static_cast<double>(Lrm.ncol());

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

          if (!has_w_time) {
            const double kg = 1.0 / static_cast<double>(T);
            const double ke = use_ar1 ? kappa_e_equal_ar1(T, ar1_rho) : kg;
            return {kg, ke};
          }

          // build sub-weights for observed times and renormalize to 1
          std::vector<double> wsub(T, 0.0);
          double s = 0.0;
          for (int i = 0; i < T; ++i) { wsub[i] = w_time[tuniq[i]]; s += wsub[i]; }
          if (s <= 0.0) {
            const double kg = 1.0 / static_cast<double>(T);
            const double ke = use_ar1 ? kappa_e_equal_ar1(T, ar1_rho) : kg;
            return {kg, ke};
          }
          for (double &v : wsub) v /= s;

          const double kg = kappa_g_weighted(wsub);
          const double ke = use_ar1 ? kappa_e_weighted_ar1(wsub, ar1_rho) : kg;
          return {kg, ke};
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
  double extra_cov = 0.0;
  double extra_var = 0.0;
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
      double subject_cov = 0.0;
      double subject_var = 0.0;
      if (eval_single_visit) {
        double total_weight = 0.0;
        for (const auto& entry : visits[0]) {
          const auto other = visits[1].find(entry.first);
          if (other == visits[1].end()) continue;
          const double w = has_w_time ? w_time[entry.first] : 1.0;
          arma::rowvec z1 = entry.second.sum / entry.second.count;
          arma::rowvec z2 = other->second.sum / other->second.count;
          subject_cov += w * arma::dot(tau2, z1 % z2);
          subject_var += w * 0.5 * arma::dot(tau2, arma::square(z1) + arma::square(z2));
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
        subject_cov = arma::dot(tau2, z[0] % z[1]);
        subject_var = 0.5 * arma::dot(tau2, arma::square(z[0]) + arma::square(z[1]));
      }
      extra_cov += subject_cov;
      extra_var += subject_var;
      ++paired_subjects;
    }
    extra_cov = paired_subjects > 0 ? extra_cov / paired_subjects : NA_REAL;
    extra_var = paired_subjects > 0 ? extra_var / paired_subjects : NA_REAL;
  }

  const double sab_eff = include_subj_method ? sab : 0.0;
  const double sag_eff = include_subj_time ? sag : 0.0;
  const double sag_bar = (nt > 0 ? kappa_g_bar * sag_eff : 0.0);
  const double se_bar  = kappa_e_bar * se;
  const double Nnum = sa + sag_bar + extra_cov;
  const double denominator = sa + sab_eff + sag_bar + SB + se_bar + extra_var;
  const double ccc = Nnum / denominator;

  // The existing delta method conditions on the fitted extra variances.
  const double Dden = std::max(denominator, 1e-14);
  const double variance_minus_covariance = sab_eff + SB + se_bar + extra_var - extra_cov;
  const double d_sa = variance_minus_covariance / (Dden * Dden);
  const double d_sab = include_subj_method ? (-Nnum / (Dden * Dden)) : 0.0;
  const double d_sag = include_subj_time ? kappa_g_bar * d_sa : 0.0;
  const double d_se  = -kappa_e_bar * Nnum / (Dden * Dden);
  const double d_SB  = sb_fixed_zero ? 0.0 : (-Nnum / (Dden * Dden));

  arma::mat Zdm;
  if (include_subj_method && include_subj_time) {
    Zdm.set_size(m, 3);
    for (int i = 0; i < m; ++i) { Zdm(i,0)=sa_term[i]; Zdm(i,1)=sab_term[i]; Zdm(i,2)=sag_term[i]; }
  } else if (include_subj_method && !include_subj_time) {
    Zdm.set_size(m, 2);
    for (int i = 0; i < m; ++i) { Zdm(i,0)=sa_term[i]; Zdm(i,1)=sab_term[i]; }
  } else if (!include_subj_method && include_subj_time) {
    Zdm.set_size(m, 2);
    for (int i = 0; i < m; ++i) { Zdm(i,0)=sa_term[i]; Zdm(i,1)=sag_term[i]; }
  } else {
    Zdm.set_size(m, 1);
    for (int i = 0; i < m; ++i) { Zdm(i,0)=sa_term[i]; }
  }
  arma::mat Sigma_vc;
  if (m < 2) {
    Sigma_vc.zeros(Zdm.n_cols, Zdm.n_cols);
  } else {
    if (Zdm.n_cols == 1u) {
      Sigma_vc.set_size(1,1);
      Sigma_vc(0,0) = sample_var(Zdm.col(0)) / (double)m;
    } else {
      Sigma_vc = arma::cov(Zdm) / (double)m;
    }
  }

  arma::vec se_vec(m);
  double n_total = 0.0;
  for (int i = 0; i < m; ++i) n_total += (double)(use_ar1||has_extra ? PG[i].n_i : C_iid[i].n_i);
  double w2sum = 0.0;
  for (int i = 0; i < m; ++i) {
    se_vec[i] = se_term[i];
    const int ni = (use_ar1||has_extra ? PG[i].n_i : C_iid[i].n_i);
    const double wi = ((double)ni) / std::max(1.0, n_total);
    w2sum += wi * wi;
  }
  double var_sehat = sample_var(se_vec) * w2sum;

  double var_ccc = 0.0;
  if (include_subj_method && include_subj_time) {
    arma::vec g(3); g[0]=d_sa; g[1]=d_sab; g[2]=d_sag;
    var_ccc += arma::as_scalar(g.t() * Sigma_vc * g);
  } else if (include_subj_method && !include_subj_time) {
    arma::vec g(2); g[0]=d_sa; g[1]=d_sab;
    var_ccc += arma::as_scalar(g.t() * Sigma_vc * g);
  } else if (!include_subj_method && include_subj_time) {
    arma::vec g(2); g[0]=d_sa; g[1]=d_sag;
    var_ccc += arma::as_scalar(g.t() * Sigma_vc * g);
  } else {
    var_ccc += d_sa * d_sa * Sigma_vc(0,0);
  }
  var_ccc += d_se * d_se * var_sehat;
  var_ccc += d_SB * d_SB * varSB;

  // Delta-method SE
  double se_ccc = std::isfinite(ccc) ? std::sqrt(std::max(0.0, var_ccc)) : NA_REAL;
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
    double se_safe = (std::isfinite(se_in) && se_in >= 0.0) ? se_in : 0.0;
    double raw_l = clamp_ci(estimate_in - z * se_safe);
    double raw_u = clamp_ci(estimate_in + z * se_safe);
    std::pair<double, double> raw_ord = order_ci(raw_l, raw_u);
    raw_l = raw_ord.first;
    raw_u = raw_ord.second;

    const double scaled = (estimate_in - ci_lower_domain) / ci_domain_width;
    double est_mid = std::isfinite(scaled)
      ? std::min(1.0 - eps_c, std::max(eps_c, scaled)) : NA_REAL;
    double phi = std::log(est_mid / (1.0 - est_mid));
    double se_phi = (se_safe > 0.0) ? (se_safe / (ci_domain_width * std::max(eps_c, est_mid * (1.0 - est_mid)))) : 0.0;
    double logit_l = clamp_ci(ci_lower_domain + ci_domain_width * expit(phi - z * se_phi));
    double logit_u = clamp_ci(ci_lower_domain + ci_domain_width * expit(phi + z * se_phi));
    std::pair<double, double> logit_ord = order_ci(logit_l, logit_u);
    logit_l = logit_ord.first;
    logit_u = logit_ord.second;

    int mode_used = ci_mode;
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
    const double denom_safe = std::max(denom_metric, 1e-14);
    metric = sa / denom_safe;
    metric_label = (metric_mode == 1 ? "icc_consistency" : "icc_agreement");

    const double d_sa_metric =
      (sab_eff + sag_bar + se_bar + (metric_mode == 2 ? SB : 0.0)) / (denom_safe * denom_safe);
    const double d_sab_metric = include_subj_method ? (-sa / (denom_safe * denom_safe)) : 0.0;
    const double d_sag_metric = include_subj_time ? (-kappa_g_bar * sa / (denom_safe * denom_safe)) : 0.0;
    const double d_se_metric  = -kappa_e_bar * sa / (denom_safe * denom_safe);
    const double d_SB_metric  = (metric_mode == 2 && !sb_fixed_zero) ? (-sa / (denom_safe * denom_safe)) : 0.0;

    double var_metric = 0.0;
    if (include_subj_method && include_subj_time) {
      arma::vec g_metric(3); g_metric[0]=d_sa_metric; g_metric[1]=d_sab_metric; g_metric[2]=d_sag_metric;
      var_metric += arma::as_scalar(g_metric.t() * Sigma_vc * g_metric);
    } else if (include_subj_method && !include_subj_time) {
      arma::vec g_metric(2); g_metric[0]=d_sa_metric; g_metric[1]=d_sab_metric;
      var_metric += arma::as_scalar(g_metric.t() * Sigma_vc * g_metric);
    } else if (!include_subj_method && include_subj_time) {
      arma::vec g_metric(2); g_metric[0]=d_sa_metric; g_metric[1]=d_sag_metric;
      var_metric += arma::as_scalar(g_metric.t() * Sigma_vc * g_metric);
    } else {
      var_metric += d_sa_metric * d_sa_metric * Sigma_vc(0,0);
    }
    var_metric += d_se_metric * d_se_metric * var_sehat;
    var_metric += d_SB_metric * d_SB_metric * varSB;
    se_metric = std::sqrt(std::max(0.0, var_metric));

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

  // -------- REML log-likelihood (uses precomp) --------
  double reml_loglik = NA_REAL;
  if (need_loglik) {
    const double two_pi = 2.0 * std::acos(-1.0);

    const double lg_sa  = std::log(std::max(sa,  eps));
    const double lg_sab = (nm_re>0 ? std::log(std::max(sab, eps)) : 0.0);
    const double lg_sag = (nt_re>0 ? std::log(std::max(sag, eps)) : 0.0);
    double sum_lg_tau = 0.0; if (has_extra) for (int j=0; j<qZ; ++j) sum_lg_tau += std::log(std::max(tau2[j], eps));

    double logdetG_one = 0.0;
    logdetG_one += lg_sa;
    if (nm_re>0) logdetG_one += nm_re * lg_sab;
    if (nt_re>0) logdetG_one += nt_re * lg_sag;
    logdetG_one += sum_lg_tau;

    double sum_logdetR  = 0.0;
    double sum_logdetM  = 0.0;
    arma::vec XtViy_final(p, arma::fill::zeros);
    double yTRVY_final  = 0.0;
    if (use_ar1 || has_extra) {
      const double inv_se = 1.0 / std::max(se, eps);

      arma::vec prior_prec(r_eff, fill::zeros);
      int pos2 = 0;
      prior_prec[pos2++] = 1.0 / std::max(sa,  eps);
      for (int l=0; l<nm_re; ++l) prior_prec[pos2++] = 1.0 / std::max(sab, eps);
      for (int t=0; t<nt_re; ++t) prior_prec[pos2++] = 1.0 / std::max(sag, eps);
      for (int j=0; j<qZ;    ++j) prior_prec[pos2++] = 1.0 / std::max(tau2[j], eps);

      const double lg_se = std::log(std::max(se, eps));
      for (int i=0; i<m; ++i) {
        if (PG[i].n_i == 0) continue;

        if (use_ar1 && nt > 0) {
          // R_i = se * C_i, and we already have Cinv_i = C_i^{-1} (by method)
          // log|R_i| = n_i*log(se) + log|C_i| = n_i*lg_se - log|Cinv_i|
          sum_logdetR += PG[i].n_i * lg_se - logdet_spd_safe(PG[i].Cinv);
        } else {
          sum_logdetR += PG[i].n_i * lg_se;
        }

        arma::mat M(r_eff, r_eff, fill::zeros);
        M.diag() = prior_prec;
        M += inv_se * PG[i].UCU;

        sum_logdetM += logdet_spd_safe(M);

        double yTRiny = inv_se * arma::as_scalar( PG[i].y_i.t() * (PG[i].Cinv * PG[i].y_i) );
        arma::vec S_uy = inv_se * PG[i].UTCy;
        arma::mat Minv; inv_sympd_safe(Minv, M);
        double corr = arma::as_scalar(S_uy.t() * (Minv * S_uy));
        yTRVY_final += (yTRiny - corr);

        arma::mat S_ux = inv_se * PG[i].UTCX;
        arma::vec tmpv = inv_se * PG[i].XTCy;
        XtViy_final += tmpv - S_ux.t() * (Minv * S_uy);
      }
    } else {
      for (int i=0; i<m; ++i) {
        const Cache& Ci = C_iid[i];
        if (Ci.n_i == 0) continue;

        sum_logdetR += Ci.n_i * std::log(std::max(se, eps));

        arma::mat M(r,r, fill::zeros);
        M(0,0) = 1.0 / std::max(sa,  eps);
        int off = 1;
        if (nm_re>0) { for (int l=0; l<nm_re; ++l) M(off+l, off+l) = 1.0/std::max(sab, eps); off += nm_re; }
        if (nt_re>0) { for (int t=0; t<nt_re; ++t) M(off+t, off+t) = 1.0/std::max(sag, eps); }
        M += (1.0/std::max(se, eps)) * Ci.UtU;

        sum_logdetM += logdet_spd_safe(M);

        arma::mat Minv; inv_sympd_safe(Minv, M);

        arma::vec S_uy = (1.0/std::max(se, eps)) * (Ci.Uty);

        double y2 = 0.0;
        for (int idx : S.rows[i]) { const double yi = y[idx]; y2 += yi * yi; }
        double yTRiny = (1.0/std::max(se, eps)) * y2;

        double corr = arma::as_scalar(S_uy.t() * (Minv * S_uy));
        yTRVY_final += (yTRiny - corr);

        arma::mat S_ux = (1.0/std::max(se, eps)) * Ci.Utx;
        arma::vec tmpv = (1.0/std::max(se, eps)) * Ci.Xty;
        XtViy_final += tmpv - S_ux.t() * (Minv * S_uy);

      }
    }

    double logdetXtViX = logdet_spd_safe(XtViX_final);
    double yPy = yTRVY_final - arma::as_scalar( XtViy_final.t() * (VarFix * XtViy_final) );
    reml_loglik = -0.5 * (
      ((double)n - (double)p) * std::log(two_pi)
      + sum_logdetR
      + (double)m * logdetG_one
      + sum_logdetM
      + logdetXtViX
      + yPy
    );
  }

  // AR(1) diagnostic (moments)
  double ar1_rho_mom  = NA_REAL;
  double ar1_pval     = NA_REAL;
  int    ar1_pairs    = 0;
  bool   ar1_recommend = false;
  if (!use_ar1 && nt > 0) {
    arma::mat Ubase, Ueff, Zi, M;
    arma::mat X_i;
    arma::vec y_i, r_i, Utr, b_i, e;
    arma::mat Minv_diag_shared;
    bool use_shared_diag = false;
    if (iid_shared_utu && !has_extra) {
      arma::mat M_shared(r, r, arma::fill::zeros);
      M_shared(0,0) = 1.0 / std::max(sa, 1e-12);
      int offs = 1;
      if (include_subj_method) { for (int l = 0; l < nm; ++l) M_shared(offs + l, offs + l) = 1.0 / std::max(sab, 1e-12); offs += nm; }
      if (include_subj_time)   { for (int t = 0; t < nt; ++t) M_shared(offs + t, offs + t) = 1.0 / std::max(sag, 1e-12); }
      M_shared += (1.0 / std::max(se, 1e-12)) * iid_utu_ref;
      use_shared_diag = inv_sympd_safe(Minv_diag_shared, M_shared) && Minv_diag_shared.is_finite();
    }
    std::vector<double> num_m(nm, 0.0), den1_m(nm, 0.0), den2_m(nm, 0.0);
    std::vector<int>    pairs_m(nm, 0);
    for (int i = 0; i < m; ++i) {
      const auto& rows_i = S.rows[i];
      const auto& met_i  = S.met[i];
      const auto& tim_i  = S.tim[i];
      const int   n_i    = (int)rows_i.size();
      if (n_i <= 1) continue;

      std::vector<int> ord(n_i);
      std::iota(ord.begin(), ord.end(), 0);
      std::stable_sort(ord.begin(), ord.end(), [&](int a, int b){
        int ta = tim_i[a], tb = tim_i[b];
        if (ta < 0 && tb < 0) return a < b;
        if (ta < 0) return false;
        if (tb < 0) return true;
        return ta < tb;
      });

      X_i.set_size(n_i, X.n_cols);
      y_i.set_size(n_i);
      for (int k = 0; k < n_i; ++k) {
        int g = rows_i[ ord[k] ];
        X_i.row(k) = X.row(g);
        y_i[k]     = y[g];
      }
      std::vector<int> tim_ord(n_i, -1), met_ord(n_i, -1);
      for (int k = 0; k < n_i; ++k) {
        int ok = ord[k];
        tim_ord[k] = tim_i[ ok ];
        met_ord[k] = (nm > 0 ? met_i[ ok ] : -1);
      }
      const int r_base = 1 + (include_subj_method ? nm : 0) + (include_subj_time ? nt : 0);
      Ubase.zeros(n_i, r_base);
      for (int t = 0; t < n_i; ++t) Ubase(t,0) = 1.0;
      int col = 1;
      if (include_subj_method) {
        for (int t = 0; t < n_i; ++t) if (met_ord[t] >= 0) Ubase(t, col + met_ord[t]) = 1.0;
        col += nm;
      }
      if (include_subj_time) {
        for (int t = 0; t < n_i; ++t) if (tim_ord[t] >= 0) Ubase(t, col + tim_ord[t]) = 1.0;
      }
      Ueff = Ubase;

      r_i = y_i - X_i * beta;
      Utr = (1.0 / std::max(se, 1e-12)) * (Ueff.t() * r_i);
      if (use_shared_diag) {
        b_i = Minv_diag_shared * Utr;
      } else {
        M.zeros(Ueff.n_cols, Ueff.n_cols);
        int off = 0;
        M(off,off) = 1.0 / std::max(sa, 1e-12); off += 1;
        if (include_subj_method) { for (int l = 0; l < nm; ++l) M(off+l, off+l) = 1.0 / std::max(sab, 1e-12); off += nm; }
        if (include_subj_time)   { for (int t = 0; t < nt; ++t) M(off+t, off+t) = 1.0 / std::max(sag, 1e-12); off += nt; }
        M += (1.0 / std::max(se, 1e-12)) * (Ueff.t() * Ueff);
        b_i = solve_sympd_safe(M, Utr);
      }
      e   = r_i - Ueff * b_i;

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
      const double sag_share = (include_subj_time ? sag / std::max(1e-12, sag + se) : 0.0);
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
    _["ccc"]                   = ccc,
    _["metric"]                = metric,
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
    _["sb_fixed_zero"]         = sb_fixed_zero
  );
}
