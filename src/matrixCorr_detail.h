#pragma once
#include <RcppArmadillo.h>
#include <cmath>
#include <algorithm>
#include <functional>
#include <vector>
#include <numeric>
#include <limits>
#include <cstdint>
#include <cstring>
#include "matrixCorr_omp.h"
#include "centered_crossproducts.h"
#include "symmetric_crossprod.h"

namespace matrixCorr_detail {

//------------------------------------------------------------------------------
// ---------- clamp variants ----------
//------------------------------------------------------------------------------
namespace clamp_policy {
// NaN-preserving (comparisons with NaN are false -> returns x i.e., NaN)
inline double nan_preserve(double x, double lo, double hi) noexcept {
  return (x < lo) ? lo : (x > hi) ? hi : x;
}
// Saturate NaN to midpoint of [lo, hi] (alternative behavior)
inline double saturate_nan(double x, double lo, double hi) noexcept {
  if (std::isnan(x)) return 0.5 * (lo + hi);
  return (x < lo) ? lo : (x > hi) ? hi : x;
}
}
//------------------------------------------------------------------------------
// ---------- standard normal helpers ----------
//------------------------------------------------------------------------------
namespace norm1 {
inline double Phi(double x)     { return R::pnorm(x, 0.0, 1.0, 1, 0); }
inline double phi(double x)     { return R::dnorm(x, 0.0, 1.0, 0); }
inline double qnorm01(double p) { return R::qnorm(p, 0.0, 1.0, 1, 0); }
}

//------------------------------------------------------------------------------
// ---------- Brent minimizer (scalar 1D) ----------
//------------------------------------------------------------------------------
namespace brent {

template<class F>
inline double optimize(F&& f, double a, double b,
                       double tol = 1e-8, int max_iter = 100)
  noexcept(noexcept(std::declval<F&>()(std::declval<double>())))
  {
    auto&& func = f; // non-const reference to the callable
    using std::abs;
    constexpr double golden = 0.3819660112501051; // more precise
    const double eps = std::numeric_limits<double>::epsilon();

    double x = a + golden * (b - a), w = x, v = x;
    double fx = func(x), fw = fx, fv = fx;
    double d = 0.0, e = 0.0;

    for (int iter = 0; iter < max_iter; ++iter){
      double m = 0.5 * (a + b);
      double tol1 = tol * abs(x) + eps;
      double tol2 = 2.0 * tol1;

      if (abs(x - m) <= tol2 - 0.5 * (b - a)) break;

      double p = 0, q = 0, r = 0;
      if (abs(e) > tol1){
        r = (x - w) * (fx - fv);
        q = (x - v) * (fx - fw);
        p = (x - v) * q - (x - w) * r;
        q = 2.0 * (q - r);
        if (q > 0) p = -p;
        q = abs(q);
        const double etemp = e;
        e = d;

        if (abs(p) >= abs(0.5 * q * etemp) || p <= q * (a - x) || p >= q * (b - x)){
          e = (x < m) ? b - x : a - x;
          d = golden * e;
        } else {
          d = p / q;
          double u = x + d;
          if (u - a < tol2 || b - u < tol2)
            d = tol1 * ((m - x >= 0) ? 1 : -1);
        }
      } else {
        e = (x < m) ? b - x : a - x;
        d = golden * e;
      }

      double u = x + ((abs(d) >= tol1) ? d : tol1 * ((d > 0) ? 1 : -1));
      double fu = func(u);

      if (fu <= fx){
        if (u < x) b = x; else a = x;
        v = w; fv = fw;
        w = x; fw = fx;
        x = u; fx = fu;
      } else {
        if (u < x) a = u; else b = u;
        if (fu <= fw || w == x){
          v = w; fv = fw;
          w = u; fw = fu;
        } else if (fu <= fv || v == x || v == w){
          v = u; fv = fu;
        }
      }
    }
    return x;
  }
} // namespace brent


//------------------------------------------------------------------------------
// ---------- BVN CDF (adaptive 1D integration) ----------
//------------------------------------------------------------------------------
namespace bvn_adaptive {
using matrixCorr_detail::norm1::Phi;
using matrixCorr_detail::norm1::qnorm01;

struct BVNParams { double b, rho, sigma; };

inline double bvn_integrand(double t, const BVNParams& P){
  if (t <= 0.0) return 0.0;
  if (t >= 1.0) t = std::nextafter(1.0, 0.0);
  double z = qnorm01(t);
  double arg = (P.b - P.rho * z) / P.sigma;
  return Phi(arg);
}

template<class F>
inline double simpson_rec(const F& f, double a, double b,
                          double fa, double fb, double fm, double S, int depth)
  noexcept(noexcept(f(a)))
  {
    double m  = 0.5 * (a + b);
    double lm = 0.5 * (a + m);
    double rm = 0.5 * (m + b);
    double flm = f(lm);
    double frm = f(rm);
    double Sleft  = (m - a) * (fa + 4.0 * flm + fm) / 6.0;
    double Sright = (b - m) * (fm + 4.0 * frm + fb) / 6.0;
    double S2 = Sleft + Sright;
    if (depth <= 0 || std::abs(S2 - S) < 1e-9 * (1.0 + std::abs(S2))) return S2;
    return simpson_rec(f, a, m, fa, fm, flm, Sleft,  depth - 1) +
      simpson_rec(f, m, b, fm, fb, frm, Sright, depth - 1);
  }

template<class F>
inline double integrate_adaptive(F&& f, double a, double b)
  noexcept(noexcept(std::declval<F&>()(a)))
  {
    const F& func = f;                           // bind once
    double fa = func(a), fb = func(b), fm = func(0.5 * (a + b));
    double S  = (b - a) * (fa + 4.0 * fm + fb) / 6.0;
    return simpson_rec(func, a, b, fa, fb, fm, S, 20);
  }

inline double Phi2(double a, double b, double rho){
  using matrixCorr_detail::clamp_policy::nan_preserve; // clamp rho here
  if (std::isinf(a) && a < 0) return 0.0;
  if (std::isinf(b) && b < 0) return 0.0;
  if (std::isinf(a) && a > 0 && std::isinf(b) && b > 0) return 1.0;
  if (std::isinf(a) && a > 0) return Phi(b);
  if (std::isinf(b) && b > 0) return Phi(a);

  rho = nan_preserve(rho, -0.999999, 0.999999);
  double pa = Phi(a);
  if (pa <= 0.0) return 0.0;
  double sigma = std::sqrt(1.0 - rho * rho);

  if (rho > 0.99999)   return Phi(std::min(a, b));
  if (rho < -0.99999)  return std::max(0.0, Phi(a) + Phi(b) - 1.0);

  BVNParams P{b, rho, sigma};
  auto f = [&](double t){ return bvn_integrand(t, P); };
  // integrate t in [0, Φ(a)]
  double pa_clamped = std::min(1.0, std::max(0.0, pa));
  return integrate_adaptive(f, 0.0, pa_clamped);
}

inline double rect_prob(double al, double au, double bl, double bu, double rho){
  double A = Phi2(au, bu, rho);
  double B = Phi2(al, bu, rho);
  double C = Phi2(au, bl, rho);
  double D = Phi2(al, bl, rho);
  double p = A - B - C + D;
  return (p <= 0.0) ? 0.0 : p;
}
} // namespace bvn_adaptive

//------------------------------------------------------------------------------
// ---------- BVN CDF (fast fixed Gauss-Legendre quadrature) ----------
//------------------------------------------------------------------------------
namespace bvn_fast {
using matrixCorr_detail::norm1::Phi;

constexpr double INV_2PI = 0.15915494309189533577;

static constexpr double GL_X[10] = {
  0.9931285991850949, 0.9639719272779138, 0.9122344282513259,
  0.8391169718222188, 0.7463319064601508, 0.6360536807265150,
  0.5108670019508271, 0.3737060887154195, 0.2277858511416451,
  0.07652652113349733
};

static constexpr double GL_W[10] = {
  0.01761400713915212, 0.04060142980038694, 0.06267204833410906,
  0.08327674157670475, 0.1019301198172404, 0.1181945319615184,
  0.1316886384491766, 0.1420961093183821, 0.1491729864726037,
  0.1527533871307258
};

inline double bvn_theta_integrand(double theta, double a, double b) noexcept {
  const double ct = std::cos(theta);
  const double denom = ct * ct;
  if (!(denom > 0.0) || !std::isfinite(denom)) return 0.0;
  const double st = std::sin(theta);
  const double expo = -(a * a - 2.0 * a * b * st + b * b) / (2.0 * denom);
  if (expo < -745.0) return 0.0;
  return std::exp(expo);
}

inline double Phi2(double a, double b, double rho){
  using matrixCorr_detail::clamp_policy::nan_preserve;

  if (std::isinf(a) && a < 0) return 0.0;
  if (std::isinf(b) && b < 0) return 0.0;
  if (std::isinf(a) && a > 0 && std::isinf(b) && b > 0) return 1.0;
  if (std::isinf(a) && a > 0) return Phi(b);
  if (std::isinf(b) && b > 0) return Phi(a);

  rho = nan_preserve(rho, -0.999999, 0.999999);
  const double pa = Phi(a);
  const double pb = Phi(b);
  if (rho == 0.0) return pa * pb;
  if (rho > 0.99999) return Phi(std::min(a, b));
  if (rho < -0.99999) return std::max(0.0, pa + pb - 1.0);

  const double alpha = std::asin(rho);
  const double center = 0.5 * alpha;
  const double half = 0.5 * alpha;
  double quad = 0.0;

  for (int i = 0; i < 10; ++i) {
    const double t1 = center - half * GL_X[i];
    const double t2 = center + half * GL_X[i];
    quad += GL_W[i] * (
      bvn_theta_integrand(t1, a, b) +
      bvn_theta_integrand(t2, a, b)
    );
  }

  double out = pa * pb + half * quad * INV_2PI;
  const double lo = std::max(0.0, pa + pb - 1.0);
  const double hi = std::min(pa, pb);
  if (!std::isfinite(out)) return NA_REAL;
  return nan_preserve(out, lo, hi);
}

inline double rect_prob(double al, double au, double bl, double bu, double rho){
  const double A = Phi2(au, bu, rho);
  const double B = Phi2(al, bu, rho);
  const double C = Phi2(au, bl, rho);
  const double D = Phi2(al, bl, rho);
  const double p = A - B - C + D;
  return (p <= 0.0) ? 0.0 : p;
}
} // namespace bvn_fast

//------------------------------------------------------------------------------
// ---------- ranking utilities ----------
//------------------------------------------------------------------------------
namespace ranking {

// Close-enough comparator: treat a and b as a tie if |a-b| <= abs_eps + rel_eps*max(|a|,|b|)
inline bool is_close(double a, double b, double abs_eps, double rel_eps) noexcept {
  const double diff = std::abs(a - b);
  return diff <= (abs_eps + rel_eps * std::max(std::abs(a), std::abs(b)));
}

// In-place tolerance-capable ranker (average ranks).
// Writes ranks (1-based) into 'out' without extra return allocation.
// Uses a fast path when there are no ties.
inline void rank_vector_eps(const arma::vec& x,
                            arma::vec& out,
                            double abs_eps = 0.0,
                            double rel_eps = 0.0,
                            bool   stable  = false)
{
  const arma::uword n = x.n_elem;
  // Sort indices (non-stable is faster, stability not needed for average tie ranks)
  arma::uvec idx = stable ? arma::stable_sort_index(x) : arma::sort_index(x);
  // no ties
  bool has_tie = false;
  if (n > 1u) {
    if (abs_eps == 0.0 && rel_eps == 0.0) {
      double prev = x[idx[0]];
      for (arma::uword k = 1; k < n; ++k) {
        const double cur = x[idx[k]];
        if (cur == prev) { has_tie = true; break; }
        prev = cur;
      }
    } else {
      double prev = x[idx[0]];
      for (arma::uword k = 1; k < n; ++k) {
        const double cur = x[idx[k]];
        if (is_close(cur, prev, abs_eps, rel_eps)) { has_tie = true; break; }
        prev = cur;
      }
    }
  }

  if (!has_tie) {
    // Strictly increasing — ranks are just positions + 1
    for (arma::uword k = 0; k < n; ++k)
      out[idx[k]] = static_cast<double>(k + 1);
    return;
  }

  // Build sorted values only when ties are present.
  arma::vec xs = x.elem(idx);

  // average ranks over tie groups
  arma::uword i = 0;
  while (i < n) {
    arma::uword j = i + 1;
    const double xi = xs[i];
    if (abs_eps == 0.0 && rel_eps == 0.0) {
      while (j < n && xs[j] == xi) ++j;
    } else {
      while (j < n && is_close(xs[j], xi, abs_eps, rel_eps)) ++j;
    }
    const double avg_rank = 0.5 * static_cast<double>(i + j - 1) + 1.0; // 1-based average
    for (arma::uword k = i; k < j; ++k) out[idx[k]] = avg_rank;
    i = j;
  }
}

// Average ranks with exact ties by an LSD radix sort on order-preserving
// 64-bit keys. Ranks are integers or half-integers, so they equal those of
// rank_vector_eps() exactly. Returns false, leaving out untouched, when x holds
// a NaN, so the caller keeps the comparison-sort behaviour for that case.
inline bool rank_vector_radix(const double* x, double* out, const arma::uword n) {
  if (n > static_cast<arma::uword>(std::numeric_limits<std::uint32_t>::max()))
    return false;
  MC_THREAD_BUFFER(std::vector<std::uint64_t>, key);
  MC_THREAD_BUFFER(std::vector<std::uint64_t>, key_tmp);
  MC_THREAD_BUFFER(std::vector<std::uint32_t>, pos);
  MC_THREAD_BUFFER(std::vector<std::uint32_t>, pos_tmp);
  key.resize(n); key_tmp.resize(n); pos.resize(n); pos_tmp.resize(n);
  for (arma::uword i = 0; i < n; ++i) {
    double v = x[i];
    if (v != v) return false;
    if (v == 0.0) v = 0.0;  // -0 and +0 compare equal, so they share a key
    std::uint64_t u;
    std::memcpy(&u, &v, sizeof(u));
    key[i] = (u >> 63) ? ~u : (u | 0x8000000000000000ULL);
    pos[i] = static_cast<std::uint32_t>(i);
  }
  constexpr int bits = 11;
  constexpr std::uint64_t mask = (1u << bits) - 1u;
  std::uint32_t count[1u << bits];
  for (int shift = 0; shift < 64; shift += bits) {
    std::memset(count, 0, sizeof(count));
    for (arma::uword i = 0; i < n; ++i) ++count[(key[i] >> shift) & mask];
    if (count[(key[0] >> shift) & mask] == n) continue;  // digit shared by all
    std::uint32_t start = 0;
    for (std::uint32_t d = 0; d <= mask; ++d) {
      const std::uint32_t c = count[d];
      count[d] = start;
      start += c;
    }
    for (arma::uword i = 0; i < n; ++i) {
      const std::uint32_t at = count[(key[i] >> shift) & mask]++;
      key_tmp[at] = key[i];
      pos_tmp[at] = pos[i];
    }
    key.swap(key_tmp);
    pos.swap(pos_tmp);
  }
  arma::uword i = 0;
  while (i < n) {
    arma::uword j = i + 1;
    while (j < n && key[j] == key[i]) ++j;
    const double avg_rank = 0.5 * static_cast<double>(i + j - 1) + 1.0;
    for (arma::uword k = i; k < j; ++k) out[pos[k]] = avg_rank;
    i = j;
  }
  return true;
}

// exact ties only
inline void rank_vector(const arma::vec& x, arma::vec& out) {
  // The radix sort's fixed cost per pass pays off from a few hundred values.
  if (x.n_elem >= 512u && rank_vector_radix(x.memptr(), out.memptr(), x.n_elem))
    return;
  rank_vector_eps(x, out, /*abs_eps=*/0.0, /*rel_eps=*/0.0, /*stable=*/false);
}

// return-by-value
inline arma::vec rank_vector(const arma::vec& x) {
  arma::vec out(x.n_elem);
  rank_vector(x, out);
  return out;
}

inline arma::vec safe_inv_stddev(const arma::vec& s) {
  arma::vec inv_s(s.n_elem, arma::fill::zeros);
  arma::uvec nz = arma::find(s > 0.0);
  inv_s.elem(nz) = 1.0 / s.elem(nz);
  return inv_s;
}

} // namespace ranking
//------------------------------------------------------------------------------
// ---------- order-statistics + pairwise ----------
//------------------------------------------------------------------------------
namespace order_stats {

// ---------- Tiny insertion sort for [s, e) ----------
template <typename T>
inline void insertion_sort_range(T* a, int s, int e) noexcept {
  for (int i = s + 1; i < e; ++i) {
    T v = a[i]; int j = i - 1;
    while (j >= s && a[j] > v) { a[j + 1] = a[j]; --j; }
    a[j + 1] = v;
  }
}

// ---------- Count ties (Ms) on a sorted buffer ----------
template <typename T>
inline long long getMs_T(const T* dat, int len) noexcept {
  long long Ms = 0, tie = 0;
  for (int i = 1; i < len; ++i) {
    if (dat[i] == dat[i - 1]) ++tie;
    else if (tie) { Ms += tie * (tie + 1) / 2; tie = 0; }
  }
  if (tie) Ms += tie * (tie + 1) / 2;
  return Ms;
}
inline long long getMs_ll(const long long* dat, int len) noexcept {
  return getMs_T<long long>(dat, len);
}
inline long long getMs_double(const double* dat, int len) noexcept {
  return getMs_T<double>(dat, len);
}

// ---------- Bottom-up mergesort inversion counter (non-allocating) ----------
template <typename T>
inline long long inv_count_inplace(T* __restrict__ a,
                                   T* __restrict__ buf,
                                   const int n) noexcept {
  if (n < 2) return 0LL;
  long long inv = 0;
  constexpr int TH = 96; // warm-up block size (tune 64–128 if you like)

  auto insertion_block = [&](int L, int R) noexcept {
    long long v_inv = 0;
    for (int i = L + 1; i <= R; ++i) {
      T v = a[i]; int j = i - 1;
      while (j >= L && a[j] > v) { a[j + 1] = a[j]; --j; ++v_inv; }
      a[j + 1] = v;
    }
    return v_inv;
  };

  // Warm small blocks with insertion sort (cache-friendly).
  for (int L = 0; L < n; L += TH) {
    const int R = std::min(L + TH - 1, n - 1);
    inv += insertion_block(L, R);
  }

  // Bottom-up merges (count cross inversions).
  for (int width = TH; width < n; width <<= 1) {
    for (int L = 0; L < n; L += 2 * width) {
      const int M = std::min(L + width, n);
      const int R = std::min(L + 2 * width, n);
      int i = L, j = M, k = L;
      while (i < M && j < R) {
        if (a[i] <= a[j]) buf[k++] = a[i++];
        else { buf[k++] = a[j++]; inv += (M - i); }
      }
      while (i < M) buf[k++] = a[i++];
      while (j < R) buf[k++] = a[j++];
      for (int t = L; t < R; ++t) a[t] = buf[t];
    }
  }
  return inv;
}

// ---------- p==2 fast path: double-specialized Knight O(n log n) ----------
inline double tau_two_vectors_fast(const double* x,
                                   const double* y,
                                   int n) {
  if (n < 2) return NA_REAL;

  // per-thread reusable buffers
  MC_THREAD_BUFFER(std::vector<int>, ord);
  MC_THREAD_BUFFER(std::vector<double>, ybuf);
  MC_THREAD_BUFFER(std::vector<double>, mrg);
  if ((int)ord.capacity() < n) { ord.reserve(n); ybuf.reserve(n); mrg.reserve(n); }
  ord.resize(n); ybuf.resize(n); mrg.resize(n);

  // argsort(x) with strict-weak ordering (tie-break by index)
  struct IdxLess {
    const double* x;
    bool operator()(int a, int b) const noexcept {
      const double xa = x[a], xb = x[b];
      return (xa < xb) || (!(xb < xa) && a < b);
    }
  };
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(), IdxLess{ x });

  // y|x
  for (int k = 0; k < n; ++k) ybuf[k] = y[ord[k]];

  // sort y within equal-x runs; accumulate m1 and within-run Ms
  long long m1 = 0, s_acc = 0;
  for (int s = 0; s < n; ) {
    int e = s + 1;
    const double xi = x[ord[s]];
    while (e < n && x[ord[e]] == xi) ++e;
    const int L = e - s;
    if (L > 1) {
      m1 += 1LL * L * (L - 1) / 2;
      if (L <= 32) insertion_sort_range<double>(ybuf.data(), s, e);
      else         std::sort(ybuf.begin() + s, ybuf.begin() + e);
      s_acc += getMs_double(ybuf.data() + s, L);
    }
    s = e;
  }

  // global inversion count on y|x + global Ms on sorted y
  const long long inv = inv_count_inplace<double>(ybuf.data(), mrg.data(), n);
  const long long m2  = getMs_double(ybuf.data(), n);

  const long long n0  = 1LL * n * (n - 1) / 2LL;
  const double    S   = double(n0) - double(m1) - double(m2)
    - 2.0 * double(inv) + double(s_acc);
  const double    den1 = double(n0 - m1);
  const double    den2 = double(n0 - m2);
  if (den1 <= 0.0 || den2 <= 0.0) return NA_REAL;
  return S / std::sqrt(den1 * den2);
}

} // namespace order_stats

//------------------------------------------------------------------------------
// ---------- pairwise ----------
//------------------------------------------------------------------------------

namespace pairwise {

// Generic pairwise matrix builder for any column-wise metric:
//   metric(col_i, col_j) -> double
template <class Metric>
inline arma::mat apply_ptr(const arma::mat& X, Metric&& metric){
  const arma::uword p = X.n_cols, n = X.n_rows;
  arma::mat M(p, p, arma::fill::ones);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j){
    const double* cj = X.colptr(static_cast<arma::uword>(j));
    for (arma::uword k = static_cast<arma::uword>(j) + 1; k < p; ++k){
      const double* ck = X.colptr(k);
      const double v = metric(cj, ck, n);
      M(j,k) = v; M(k,j) = v;
    }
  }
  return M;
}

// double(const arma::vec&, const arma::vec&)
template <class Metric>
inline arma::mat apply(const arma::mat& X, Metric metric){
  const arma::uword p = X.n_cols;
  arma::mat M(p, p, arma::fill::ones);
  for (arma::uword j = 0; j < p; ++j){
    for (arma::uword k = j + 1; k < p; ++k){
      const double v = metric(X.col(j), X.col(k));
      M(j,k) = v; M(k,j) = v;
    }
  }
  return M;
}
} // namespace pairwise

//------------------------------------------------------------------------------
// ---------- linear algebra helpers ----------
//------------------------------------------------------------------------------
namespace linalg {

// Copy the stored upper triangle into the lower triangle without allocating a
// temporary full matrix.
inline void copy_upper_to_lower_inplace(arma::mat& M) {
  symmetric::mirror_upper(M.memptr(), M.n_cols);
}

// X'X (upper triangle via BLAS SYRK) then symmetrize.
// Returns p x p matrix XtX = X'X.
inline arma::mat crossprod_no_copy(const arma::mat& X) {
  const arma::uword n = X.n_rows, p = X.n_cols;
  arma::mat XtX(p, p);
#if defined(ARMA_USE_BLAS)
{
  XtX.zeros();
  const arma::blas_int N = static_cast<arma::blas_int>(p);
  const arma::blas_int K = static_cast<arma::blas_int>(n);
  const double alpha = 1.0, beta = 0.0;
  const char uplo  = 'U';
  const char trans = 'T';
  arma::blas::syrk<double>(&uplo, &trans, &N, &K,
                           &alpha, X.memptr(), &K,
                           &beta,  XtX.memptr(), &N);
  copy_upper_to_lower_inplace(XtX);
}
#else
XtX = X.t() * X;
#endif
return XtX;
}

// M := M - n * mu * mu' (operate on upper triangle) then symmetrize.
// mu is 1 x p.
inline void subtract_n_outer_mu(arma::mat& M, const arma::rowvec& mu, double n) {
  const arma::uword p = M.n_cols;
  const double scale = -n;
#ifdef _OPENMP
  const bool use_omp = (p >= 64u && omp_get_max_threads() > 1);
#pragma omp parallel for schedule(static) if (use_omp)
#endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
    const arma::uword uj = static_cast<arma::uword>(j);
    const double muj = mu[uj];
    const double fj  = scale * muj; // = -n * mu_j
    for (arma::uword i = 0; i <= uj; ++i) {
      M(i, uj) += fj * mu[i];       // -= n * mu_i * mu_j
    }
  }
  copy_upper_to_lower_inplace(M);
}

// Compute (X - mu)'(X - mu) without forming a centered copy of X.
// This avoids an extra full-matrix symmetrization compared with
// crossprod_no_copy() + subtract_n_outer_mu().
inline arma::mat centered_crossprod_no_copy(const arma::mat& X, arma::rowvec& mu_out) {
  // Centre before multiplying. X'X - n mu mu' cancels when means are large
  // relative to the standard deviations.
  const centered_crossproducts::ColumnCenters centers(X);
  mu_out = centers.origin + centers.mean_offset;
  arma::mat XtX = centers.crossprod(X, 0, X.n_cols, 0, X.n_cols);
  copy_upper_to_lower_inplace(XtX);
  return XtX;
}

// Ensure positive definiteness by geometric diagonal jitter until chol succeeds.
inline void make_pd_inplace(arma::mat& S, double& jitter, const double max_jitter = 1e-2) {
  if (jitter < 0) jitter = 0.0;
  arma::mat C;
  for (;;) {
    if (arma::chol(C, S, "upper")) return;
    if (jitter == 0.0) jitter = 1e-8; else jitter *= 10.0;
    if (jitter > max_jitter)
      Rcpp::stop("Covariance not positive definite; jitter exceeded limit.");
    S.diag() += jitter;
  }
}

// Invert an SPD matrix in place using Cholesky + POTRI when LAPACK is
// available. The matrix contents are undefined if this returns false.
inline bool invert_spd_inplace(arma::mat& A) {
  if (A.n_rows != A.n_cols) return false;
  if (A.n_rows == 0) return true;
#if defined(ARMA_USE_LAPACK)
  arma::blas_int n = static_cast<arma::blas_int>(A.n_rows);
  arma::blas_int info = 0;
  char uplo = 'U';
  arma::lapack::potrf(&uplo, &n, A.memptr(), &n, &info);
  if (info != 0) return false;
  arma::lapack::potri(&uplo, &n, A.memptr(), &n, &info);
  if (info != 0) return false;
  copy_upper_to_lower_inplace(A);
  return A.is_finite();
#else
  arma::mat out;
  if (!arma::inv_sympd(out, A)) return false;
  A = std::move(out);
  return A.is_finite();
#endif
}

// Convert a precision matrix to partial correlations in place.
inline bool precision_to_pcor_inplace(arma::mat& Theta) {
  arma::vec d = Theta.diag();
  if (d.min() <= 0.0 || !d.is_finite()) return false;
  d = 1.0 / arma::sqrt(d);

  const arma::uword p = Theta.n_cols;
#ifdef _OPENMP
  const bool use_omp = (p >= 64u && omp_get_max_threads() > 1);
#pragma omp parallel for schedule(static) if (use_omp)
#endif
  for (arma::sword j = 0; j < static_cast<arma::sword>(p); ++j) {
    const arma::uword uj = static_cast<arma::uword>(j);
    const double sj = d[uj];
    for (arma::uword i = 0; i < uj; ++i) {
      const double val = -Theta(i, uj) * (d[i] * sj);
      Theta(i, uj) = val;
      Theta(uj, i) = val;
    }
    Theta(uj, uj) = 1.0;
  }
  return true;
}

// Robust inverse of SPD/SPSD with geometric diagonal jitter; SVD fallback.
// Returns true if a numerically finite inverse is obtained.
inline bool inv_sympd_safe(arma::mat& out,
                           const arma::mat& A,
                           double init_jitter = 1e-8,
                           double max_jitter  = 1e-2)
{
  if (arma::inv_sympd(out, A)) return true;

  arma::mat Aj = A;
  double base = 1.0;
  if (A.n_rows > 0) {
    const double tr = arma::trace(A);
    if (std::isfinite(tr) && tr > 0.0) base = std::max(1.0, tr / A.n_rows);
  }
  double lam = std::max(1e-12, init_jitter * base);

  for (; lam <= max_jitter; lam *= 10.0) {
    Aj = A; Aj.diag() += lam;
    if (arma::inv_sympd(out, Aj)) return true;
  }
  out = arma::pinv(A);
  return out.is_finite();
}

// Solve A * X = B for SPD/SPSD A with the same jitter/SVD strategy.
inline arma::mat solve_sympd_safe(const arma::mat& A,
                                  const arma::mat& B,
                                  double init_jitter = 1e-8,
                                  double max_jitter  = 1e-2)
{
  arma::mat X;
  // Fast path: try Cholesky/solve first
  {
    arma::mat L;
    if (arma::chol(L, A, "lower")) {
      X = arma::solve(arma::trimatl(L), B, arma::solve_opts::fast);
      X = arma::solve(arma::trimatu(L.t()), X, arma::solve_opts::fast);
      return X;
    }
  }
  // Fallback via inv_sympd_safe
  arma::mat Ai;
  if (!inv_sympd_safe(Ai, A, init_jitter, max_jitter)) {
    // As a last resort, pseudo-inverse
    Ai = arma::pinv(A);
  }
  return Ai * B;
}

// Log|A| for SPD/SPSD with jitter; SVD fallback (sums log positive singulars).
inline double logdet_spd_safe(const arma::mat& A,
                              double init_jitter = 1e-8,
                              double max_jitter  = 1e-2)
{
  arma::mat L;
  if (arma::chol(L, A, "lower"))
    return 2.0 * arma::sum(arma::log(L.diag()));

  arma::mat Aj = A;
  double base = 1.0;
  if (A.n_rows > 0) {
    const double tr = arma::trace(A);
    if (std::isfinite(tr) && tr > 0.0) base = std::max(1.0, tr / A.n_rows);
  }
  double lam = std::max(1e-12, init_jitter * base);

  for (; lam <= max_jitter; lam *= 10.0) {
    Aj = A; Aj.diag() += lam;
    if (arma::chol(L, Aj, "lower"))
      return 2.0 * arma::sum(arma::log(L.diag()));
  }
  arma::vec s;
  arma::mat U, V;
  arma::svd(U, s, V, A);
  double acc = 0.0;
  for (arma::uword i = 0; i < s.n_elem; ++i) if (s[i] > 0.0) acc += std::log(s[i]);
  return acc;
}

} // namespace linalg

//------------------------------------------------------------------------------
// ---------- covariance shrinkage (OAS) ----------
//------------------------------------------------------------------------------
namespace cov_shrinkage {

// OAS weight of Chen, Wiesel, Eldar and Hero (2010) for the target mu*I, from
// tr(S) and tr(S^2) of the maximum likelihood covariance S with n samples.
// A zero denominator means S is already proportional to the identity.
inline double oas_rho_from_gram(const double tr_S, const double tr_S2,
                                const double n, const arma::uword p) {
  const double pd  = static_cast<double>(p);
  const double num = (1.0 - 2.0 / pd) * tr_S2 + tr_S * tr_S;
  const double den = (n + 1.0 - 2.0 / pd) * (tr_S2 - (tr_S * tr_S) / pd);
  const double rho = (den > 0.0) ? (num / den) : 1.0;
  return std::max(0.0, std::min(1.0, rho));
}

// Chen–Wiesel–Hero (2010) OAS shrinkage to mu*I.
// Input: cov_mle = (1/n) * (X - mu)'(X - mu), with n samples.
// Returns Sigma = (1 - rho)*S + rho*mu*I, rho in [0,1]; writes rho to rho_out.
inline arma::mat oas_shrink(const arma::mat& cov_mle, double n, double& rho_out) {
  const arma::uword p = cov_mle.n_cols;
  const double trS  = arma::trace(cov_mle);
  const double trS2 = arma::accu(cov_mle % cov_mle); // Frobenius^2 = tr(S^2)
  const double mu   = trS / static_cast<double>(p);
  const double rho  = oas_rho_from_gram(trS, trS2, n, p);
  rho_out = rho;

  arma::mat Sigma = (1.0 - rho) * cov_mle;
  Sigma.diag() += rho * mu; // add rho*mu*I
  return Sigma;
}

// In-place variant that reuses the covariance work matrix.
inline void oas_shrink_inplace(arma::mat& cov_mle, double n, double& rho_out) {
  const arma::uword p = cov_mle.n_cols;
  const double trS  = arma::trace(cov_mle);
  const double trS2 = arma::accu(cov_mle % cov_mle);
  const double mu   = trS / static_cast<double>(p);
  const double rho  = oas_rho_from_gram(trS, trS2, n, p);
  rho_out = rho;

  cov_mle *= (1.0 - rho);
  cov_mle.diag() += rho * mu;
}

// Schafer and Strimmer (2005) intensity for the correlation target I, with
// equal weights. Z is the n x p standardised data (sd divisor n - 1), with
// zero columns for constant variables. The intensity is
//   lambda = clamp((n S_A - S_B) / ((n - 1) S_B), 0, 1),
//   S_A = sum_k [(sum_i z_ki^2)^2 - sum_i z_ki^4],
//   S_B = sum_{i != j} (z_i' z_j)^2,
// and is 1 when S_B is not positive. Sums are accumulated in long double.
// `value(i, j)` returns z_ij. Two rows are summed together, which halves the
// passes over the columns and still keeps every running sum in a register.
template <class Value>
inline long double schafer_strimmer_row_moment(const arma::uword n, const arma::uword p,
                                               const Value& value) {
  std::vector<long double> rows(n + 1u, 0.0L);
  const arma::sword pairs = static_cast<arma::sword>((n + 1u) / 2u);
#ifdef _OPENMP
  const bool use_omp = (p >= 64u && omp_get_max_threads() > 1);
#pragma omp parallel for schedule(static) if (use_omp)
#endif
  for (arma::sword t = 0; t < pairs; ++t) {
    const arma::uword a = 2u * static_cast<arma::uword>(t);
    const arma::uword b = std::min(a + 1u, n - 1u);
    long double sq_a = 0.0L, quartic_a = 0.0L, sq_b = 0.0L, quartic_b = 0.0L;
    for (arma::uword j = 0; j < p; ++j) {
      const double va = value(a, j), vb = value(b, j);
      const double va2 = va * va, vb2 = vb * vb;
      sq_a += static_cast<long double>(va2);
      quartic_a += static_cast<long double>(va2 * va2);
      sq_b += static_cast<long double>(vb2);
      quartic_b += static_cast<long double>(vb2 * vb2);
    }
    rows[a] = sq_a * sq_a - quartic_a;
    if (b > a) rows[b] = sq_b * sq_b - quartic_b;
  }
  long double S_A = 0.0L;
  for (const long double row : rows) S_A += row;
  return S_A;
}

// S_B from the upper triangle of the sample correlation matrix R, where
// z_i' z_j = (n - 1) r_ij. Columns with valid[j] == 0 are skipped.
inline long double schafer_strimmer_corr_moment(const arma::mat& R,
                                                const std::vector<unsigned char>& valid,
                                                const double n) {
  const arma::uword p = R.n_cols;
  long double off = 0.0L;
  for (arma::uword j = 1; j < p; ++j) {
    if (valid[j] == 0u) continue;
    for (arma::uword i = 0; i < j; ++i) {
      if (valid[i] == 0u) continue;
      const double r = R(i, j);
      if (!std::isfinite(r)) continue;
      off += static_cast<long double>(r) * static_cast<long double>(r);
    }
  }
  const long double m = static_cast<long double>(n - 1.0);
  return 2.0L * m * m * off;
}

// S_B from the n x n Gram matrix G = Z Z', using
// sum_{i != j} (z_i' z_j)^2 = ||Z Z'||_F^2 - sum_j ||z_j||^4.
inline long double schafer_strimmer_gram_moment(const arma::mat& Z, const arma::mat& G) {
  long double frob = 0.0L;
  for (arma::uword j = 0; j < G.n_cols; ++j) {
    for (arma::uword i = 0; i < G.n_rows; ++i) {
      const long double g = static_cast<long double>(G(i, j));
      frob += g * g;
    }
  }
  long double norms = 0.0L;
  for (arma::uword j = 0; j < Z.n_cols; ++j) {
    const double* z = Z.colptr(j);
    long double ss = 0.0L;
    for (arma::uword i = 0; i < Z.n_rows; ++i) {
      ss += static_cast<long double>(z[i]) * static_cast<long double>(z[i]);
    }
    norms += ss * ss;
  }
  return frob - norms;
}

inline double schafer_strimmer_lambda(const long double S_A, const long double S_B,
                                      const double n) {
  if (!(S_B > 0.0L)) return 1.0;
  const long double nn = static_cast<long double>(n);
  const double lambda = static_cast<double>((nn * S_A - S_B) / ((nn - 1.0L) * S_B));
  if (!std::isfinite(lambda)) return 1.0;
  return std::max(0.0, std::min(1.0, lambda));
}

// Schafer and Strimmer moments of X. The upper triangle of the sample
// correlation matrix, with a unit diagonal, goes into the zeroed p x p matrix
// R. Constant columns are marked invalid, and their entries of R are zero.
struct StandardisedCorrelation {
  std::vector<unsigned char> valid;
  arma::uword p_valid = 0;
  long double S_A = 0.0L;
  long double S_B = 0.0L;
};

inline StandardisedCorrelation standardised_correlation(const arma::mat& X, arma::mat& R) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  const double dn = static_cast<double>(n);
  StandardisedCorrelation out;
  // One set of two pass centres for R and for Z, so a large mean does not
  // leave a rounded offset in the standardised data.
  const centered_crossproducts::ColumnCenters centers(X);
  centers.add_crossprod(X, 0, p, 0, p, R);

  arma::vec s(p);
  out.valid.assign(p, 0u);
  for (arma::uword j = 0; j < p; ++j) {
    s[j] = std::sqrt(std::max(R(j, j) / (dn - 1.0), 0.0));
    if (std::isfinite(s[j]) && s[j] > 0.0) {
      out.valid[j] = 1u;
      ++out.p_valid;
    }
  }

  for (arma::uword j = 0; j < p; ++j) {
    double* col = R.colptr(j);
    for (arma::uword i = 0; i < j; ++i) {
      if (out.valid[i] == 0u || out.valid[j] == 0u) col[i] = 0.0;
      else col[i] = col[i] / (dn - 1.0) / (s[i] * s[j]);
    }
    col[j] = 1.0;
  }

  // The standardised data are not stored, only their row moments.
  const arma::vec scale = 1.0 / s;
  const double* data = X.memptr();
  const double* origin = centers.origin.memptr();
  const double* offset = centers.mean_offset.memptr();
  const double* by = scale.memptr();
  const unsigned char* valid = out.valid.data();
  out.S_A = schafer_strimmer_row_moment(n, p, [=](const arma::uword i, const arma::uword j) {
    return valid[j] == 0u ? 0.0 : ((data[i + j * n] - origin[j]) - offset[j]) * by[j];
  });
  out.S_B = schafer_strimmer_corr_moment(R, out.valid, dn);
  return out;
}

} // namespace cov_shrinkage

//------------------------------------------------------------------------------
// ---------- graphical lasso (complete-data Gaussian case) ----------
//------------------------------------------------------------------------------
namespace sparse_precision {

inline double soft_threshold(double z, double rho) noexcept {
  if (z > rho) return z - rho;
  if (z < -rho) return z + rho;
  return 0.0;
}

// Graphical lasso for a single penalty value on complete Gaussian data.
// Input S is the MLE covariance (1/n scaling). On success, W is the estimated
// covariance dual variable and Theta the sparse precision estimate.
inline bool graphical_lasso(const arma::mat& input,
                            double rho,
                            arma::mat& W,
                            arma::mat& Theta,
                            arma::uword max_outer = 200,
                            arma::uword max_inner = 5000,
                            double tol = 1e-12)
{
  const arma::uword p = input.n_cols;
  if (input.n_rows != p) return false;
  if (p == 0) {
    W.reset();
    Theta.reset();
    return true;
  }
  if (p == 1) {
    const double d = input(0, 0);
    if (!(d > 0.0) || !std::isfinite(d)) return false;
    W.set_size(1, 1);
    Theta.set_size(1, 1);
    W(0, 0) = d;
    Theta(0, 0) = 1.0 / d;
    return true;
  }

  // Keep the dual tolerance in relative covariance units. Start strictly
  // inside the positive definite cone even when the sample is rank deficient.
  const double scale = input.diag().max();
  if (!(scale > 0.0) || !std::isfinite(scale)) return false;
  const arma::mat S = input / scale;
  rho /= scale;
  W = S * std::max(0.0, 1.0 - rho);
  W.diag() = S.diag();
  Theta.zeros(p, p);
  arma::mat Beta(p, p, arma::fill::zeros);

  arma::vec beta(p - 1);
  arma::vec resid(p - 1);
  arma::vec w12(p - 1);
  arma::vec old_w12(p - 1);

  for (arma::uword outer = 0; outer < max_outer; ++outer) {
    bool solved = true;
    double max_change = 0.0;

    for (arma::uword j = 0; j < p; ++j) {
      arma::uword k = 0;
      for (arma::uword i = 0; i < p; ++i) {
        if (i == j) continue;
        beta[k] = Beta(i, j);
        old_w12[k] = W(i, j);
        ++k;
      }

      k = 0;
      for (arma::uword i = 0; i < p; ++i) {
        if (i == j) continue;
        double acc = S(i, j);
        arma::uword l = 0;
        for (arma::uword ii = 0; ii < p; ++ii) {
          if (ii == j) continue;
          acc -= W(i, ii) * beta[l];
          ++l;
        }
        resid[k] = acc;
        ++k;
      }

      bool inner_ok = false;
      for (arma::uword inner = 0; inner < max_inner; ++inner) {
        double max_delta = 0.0;
        k = 0;
        for (arma::uword i = 0; i < p; ++i) {
          if (i == j) continue;
          const double old = beta[k];
          const double denom = W(i, i);
          if (!(denom > 0.0) || !std::isfinite(denom)) return false;
          const double c = resid[k] + denom * old;
          const double neu = soft_threshold(c, rho) / denom;
          const double delta = neu - old;
          if (delta != 0.0) {
            beta[k] = neu;
            arma::uword l = 0;
            for (arma::uword ii = 0; ii < p; ++ii) {
              if (ii == j) continue;
              resid[l] -= W(ii, i) * delta;
              ++l;
            }
            max_delta = std::max(max_delta, std::abs(delta));
          }
          ++k;
        }
        // Once a support is identified, solve on that support directly.
        // Resume descent if any sign or inactive constraint is wrong.
        if (max_delta < tol * 0.01) {
          inner_ok = true;
          break;
        }
        if (inner % 32 == 15) {
          const arma::uvec active = arma::find(beta);
          arma::uvec idx = active;
          idx.elem(arma::find(idx >= j)) += 1;
          arma::vec candidate;
          if (!active.is_empty() && arma::solve(candidate, W.submat(idx, idx),
              arma::vec(S.col(j)).elem(idx) - rho * arma::sign(beta.elem(active)),
              arma::solve_opts::likely_sympd + arma::solve_opts::no_approx) &&
              arma::all(candidate % beta.elem(active) > 0.0)) {
            beta.elem(active) = candidate;
            arma::vec r = S.col(j) - W.cols(idx) * candidate;
            r.shed_row(j);
            resid = r;
            if (arma::abs(r).max() <= rho + tol) {
              inner_ok = true;
              break;
            }
          }
        }
      }

      // An unfinished regression may take W outside the positive definite cone.
      // Retain the warm start, but only update W after convergence.
      if (inner_ok) {
        w12 = S.col(j);
        w12.shed_row(j);
        w12 -= resid;
      } else {
        solved = false;
        w12 = old_w12;
      }

      k = 0;
      for (arma::uword i = 0; i < p; ++i) {
        if (i == j) continue;
        W(i, j) = w12[k];
        W(j, i) = w12[k];
        Beta(i, j) = beta[k];
        max_change = std::max(max_change, std::abs(w12[k] - old_w12[k]));
        ++k;
      }
    }

    if (!W.is_finite()) return false;
    if (!solved || max_change > tol) continue;
    // Recover all columns from the same iterate. Earlier regression
    // coefficients refer to earlier versions of W.
    if (!arma::inv_sympd(Theta, W)) return false;
    for (arma::uword j = 0; j < p; ++j) {
      for (arma::uword i = 0; i < j; ++i) {
        if (Beta(i,j) == 0.0 && Beta(j,i) == 0.0) Theta(i,j) = Theta(j,i) = 0.0;
      }
    }
    const double error = arma::abs(W * Theta - arma::eye(p, p)).max();
    if (!(error <= 1e-6)) continue;
    // KKT fixed point for the off-diagonal L1 penalty.
    for (arma::uword j = 0; j < p && solved; ++j) {
      for (arma::uword i = 0; i < j; ++i) {
        const double x = Theta(i, j);
        if (std::abs(x - soft_threshold(x + W(i, j) - S(i, j), rho)) > 1e-5) {
          solved = false;
          break;
        }
      }
    }
    if (solved && Theta.is_sympd()) {
      W *= scale;
      Theta /= scale;
      return Theta.is_finite() && W.is_finite();
    }
  }
  return false;
}

} // namespace sparse_precision

//------------------------------------------------------------------------------
// ---------- moments ----------
//------------------------------------------------------------------------------
namespace moments {

// Means and population variances (uses arma::var * ((n-1)/n) exactly as in your code)
inline void col_means_vars_pop(const arma::mat& X,
                               arma::vec& means,
                               arma::vec& vars_pop) {
  const arma::uword p = X.n_cols;
  const double n = static_cast<double>(X.n_rows);
  means.set_size(p);
  vars_pop.set_size(p);
  for (arma::uword j = 0; j < p; ++j) {
    const auto col = X.col(j);
    means[j]    = arma::mean(col);
    vars_pop[j] = arma::var(col) * ((n - 1.0) / n);
  }
}


// Population covariance via manual loop (matches ccc_cpp evaluation route)
inline double cov_xy_pop_manual(const double* x, const double* y,
                                const arma::uword n,
                                double mean_x, double mean_y) {
  double s = 0.0;
  for (arma::uword k = 0; k < n; ++k) s += (x[k] - mean_x) * (y[k] - mean_y);
  return s / static_cast<double>(n);
}

inline double cov_xy_pop_manual(const arma::vec& x, const arma::vec& y,
                                double mean_x, double mean_y) {
  return cov_xy_pop_manual(x.memptr(), y.memptr(), x.n_elem, mean_x, mean_y);
}

// Population covariance from arma::cov (unbiased) scaled to population
inline double cov_xy_pop_arma(const arma::vec& x, const arma::vec& y) {
  const double n = static_cast<double>(x.n_elem);
  return arma::as_scalar(arma::cov(x, y)) * ((n - 1.0) / n);
}

// Correlation from cov and population variances
inline double corr_from_covvar(double cov_xy, double var_x, double var_y) {
  const double denom = std::sqrt(var_x * var_y);
  return (denom > 0.0) ? (cov_xy / denom) : std::numeric_limits<double>::quiet_NaN();
}

// Unbiased sample variance (n-1 denominator); returns 0 for n<2 (as a safe default).
inline double sample_var(const arma::vec& v) {
  const arma::uword n = v.n_elem;
  if (n < 2u) return 0.0;
  const double mu = arma::mean(v);
  double acc = 0.0;
  for (arma::uword i = 0; i < n; ++i) { const double d = v[i] - mu; acc += d*d; }
  return acc / static_cast<double>(n - 1u);
}

inline double sample_cov(const arma::vec& a, const arma::vec& b) {
  const arma::uword n = std::min(a.n_elem, b.n_elem);
  if (n < 2u) return 0.0;
  const double ma = arma::mean(a);
  const double mb = arma::mean(b);
  double acc = 0.0;
  for (arma::uword i = 0; i < n; ++i) acc += (a[i] - ma) * (b[i] - mb);
  return acc / (double)(n - 1);
}

} // namespace moments

//------------------------------------------------------------------------------
// ---------- ccc helpers ----------
//------------------------------------------------------------------------------

namespace ccc_bits {

// EXACT evaluation order as your current code (r -> sxy -> p).
inline double ccc_from_stats_via_r(double mean_x, double mean_y,
                                   double var_x,  double var_y,
                                   double cov_xy) {
  const double r   = cov_xy / std::sqrt(var_x * var_y);
  const double sxy = r * std::sqrt(var_x * var_y);  // equals cov_xy, but keeps order
  const double dmu = mean_x - mean_y;
  const double den = var_x + var_y + dmu * dmu;
  return (den > 0.0) ? (2.0 * sxy / den) : std::numeric_limits<double>::quiet_NaN();
}

// Algebraically equivalent, slightly fewer ops (use only if tiny FP diffs are acceptable)
inline double ccc_from_stats_via_cov(double mean_x, double mean_y,
                                     double var_x,  double var_y,
                                     double cov_xy) {
  const double dmu = mean_x - mean_y;
  const double den = var_x + var_y + dmu * dmu;
  return (den > 0.0) ? (2.0 * cov_xy / den) : std::numeric_limits<double>::quiet_NaN();
}

} // namespace ccc_bits

//------------------------------------------------------------------------------
// ---------- fisherz ----------
//------------------------------------------------------------------------------

namespace fisherz {
using matrixCorr_detail::clamp_policy::nan_preserve;

inline double z(double r) noexcept {
  const double one_minus = std::nextafter(1.0, 0.0);       // < 1.0
  const double neg_one_plus = std::nextafter(-1.0, 0.0);   // > -1.0
  r = nan_preserve(r, neg_one_plus, one_minus);
  return std::atanh(r);
}
inline double inv(double z) noexcept {
  double r = std::tanh(z);
  const double one_minus = std::nextafter(1.0, 0.0);
  if (r >  one_minus) r = one_minus;
  if (r < -one_minus) r = -one_minus;
  return r;
}

inline void ci_from_z(double p, double se_t, double zcrit,
                      double& lci, double& uci) noexcept {
  const double t   = z(p);
  const double lzt = t - zcrit * se_t;
  const double uzt = t + zcrit * se_t;
  lci = inv(lzt);
  uci = inv(uzt);
}
} // namespace fisherz

//------------------------------------------------------------------------------
// ---------- ccc_se ----------
//------------------------------------------------------------------------------

namespace ccc_se {
inline double se_delta(double r, double p, double u, int n) {
  if (n <= 2) return std::numeric_limits<double>::quiet_NaN();
  const double eps = 1e-12;
  if (!std::isfinite(r) || std::abs(r) < eps)
    return std::numeric_limits<double>::infinity();

  const double r2 = r * r;
  const double p2 = p * p;
  const double term =
    ((1.0 - r2) * p2 * (1.0 - p2) / r2)
    + (2.0 * p * p * p * (1.0 - p) * u * u / r)
    - (0.5 * p2 * p2 * u * u * u * u / r2);
    return std::sqrt(term / (static_cast<double>(n) - 2.0));
}
} // namespace ccc_se

//------------------------------------------------------------------------------
// ---------- symm ----------
//------------------------------------------------------------------------------
namespace symm {

// Assign both [i,j] and [j,i]
inline void put(arma::mat& M, arma::uword i, arma::uword j, double v) {
  M(i, j) = v; M(j, i) = v;
}

// Iterate (i<j) pairs; body(i,j) is a callable.
// Parallelise outer loop safely if desired.
template <class Body>
inline void for_upper_pairs(arma::uword p, Body body) {
  for (arma::uword i = 0; i < p; ++i)
    for (arma::uword j = i + 1; j < p; ++j)
      body(i, j);
}

} // namespace symm

//------------------------------------------------------------------------------
// ---------- covmat ----------
//------------------------------------------------------------------------------
namespace covmat {

// Returns population covariance: S = (X'X - n * mu * mu') / n
// population covariance: S = (X'X - n * mu * mu') / n
// Default = fast BLAS-3 two-pass path (your current implementation).
// Optionally: stable_centered=true -> center into a temporary then do SYRK.
// Optionally: method = "welford" -> one-pass, very stable, BLAS-2; good when p is small/moderate.
inline arma::mat cov_pop(const arma::mat& X,
                         arma::rowvec& mu_out,
                         bool stable_centered = false)
{
  const arma::uword n_rows = X.n_rows;
  const arma::uword p      = X.n_cols;

  if (n_rows == 0) {
    mu_out.set_size(p); mu_out.fill(arma::datum::nan);
    arma::mat out(p, p);
    out.fill(arma::datum::nan);
    return out;
  }

  const double n = static_cast<double>(n_rows);
  mu_out = arma::mean(X, 0);

  if (stable_centered) {
    // More numerically stable when |mu| is large relative to the spread:
    // compute S = (Xc'Xc)/n with Xc = X - 1*mu. Costs one p-by-n copy.
    arma::mat Xc = X.each_row() - mu_out;
    arma::mat XtXc = linalg::crossprod_no_copy(Xc);   // (X - mu)'(X - mu)
    XtXc /= n;
    return XtXc;
  }

  // Fast two-pass (your original): BLAS SYRK on X, then subtract n * mu * mu'
  arma::mat XtX = linalg::crossprod_no_copy(X);       // X'X
  linalg::subtract_n_outer_mu(XtX, mu_out, n);        // XtX -= n * mu * mu'
  XtX /= n;                                           // population scaling
  return XtX;
}

// One-pass Welford/Chan-Golub-LeVeque style population covariance.
// Very stable; updates mean and M2 with each row. Complexity O(n p^2).
// Prefer when p is small/medium.
inline arma::mat cov_pop_welford(const arma::mat& X, arma::rowvec& mu_out)
{
  const arma::uword n_rows = X.n_rows;
  const arma::uword p      = X.n_cols;

  if (n_rows == 0) {
    mu_out.set_size(p); mu_out.fill(arma::datum::nan);
    arma::mat out(p, p);
    out.fill(arma::datum::nan);
    return out;
  }

  arma::rowvec mean(p, arma::fill::zeros);
  arma::mat    M2(p, p, arma::fill::zeros);

  double k = 0.0;
  for (arma::uword i = 0; i < n_rows; ++i) {
    const arma::rowvec xi = X.row(i);
    const arma::rowvec delta  = xi - mean;
    k += 1.0;
    const arma::rowvec delta2 = delta / k;
    mean += delta2;
    // rank-1 update: M2 += (xi - mean_old)' * (xi - mean_new)
    // which equals (delta)' * (xi - mean) after the mean update.
    M2  += arma::trans(delta) * (xi - mean);
  }

  mu_out = mean;
  // population covariance
  M2 /= k;
  // enforce exact symmetry (accumulated FP noise)
  M2 = arma::symmatu(M2);
  return M2;
}

} // namespace covmat

//------------------------------------------------------------------------------
// ---------- quantile_utils ----------
//------------------------------------------------------------------------------
namespace quantile_utils {
// Weighted quantile for sorted values 's'
// If not sorted, sort both together before calling this function.
inline double weighted_quantile_sorted(const arma::vec &s, const arma::vec &ws, double p) {
  const std::size_t n = s.n_elem;
  if (n == 0) return std::numeric_limits<double>::quiet_NaN();
  if (p <= 0.0) return s.front();
  if (p >= 1.0) return s.back();
  const double W = arma::accu(ws);
  if (!(W > 0.0)) return std::numeric_limits<double>::quiet_NaN();

  // cumulative weight target
  const double target = p * W;
  double csum = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    csum += ws[i];
    if (csum >= target) {
      // Optional linear interpolation to the previous point
      if (i == 0) return s[0];
      const double csum_prev = csum - ws[i];
      const double wgap = ws[i];
      if (wgap <= 0.0) return s[i];
      const double frac = (target - csum_prev) / wgap; // in [0,1]
      return s[i-1] + frac * (s[i] - s[i-1]);
    }
  }
  return s.back();
}

inline double weighted_median(const arma::vec &x, const arma::vec &w) {
  arma::uvec ord = arma::stable_sort_index(x);       // stable to keep determinism
  arma::vec xs = x.elem(ord), ws = w.elem(ord);
  return weighted_quantile_sorted(xs, ws, 0.5);
}

inline double weighted_mad(const arma::vec &x, const arma::vec &w, double med) {
  arma::vec dev = arma::abs(x - med);
  return weighted_median(dev, w);
}

// Linear interpolation for quantiles on a sorted vector (p in [0,1]).
inline double quantile_sorted(const arma::vec &s, double p) {
  const std::size_t n = s.n_elem;
  if (n == 0) return std::numeric_limits<double>::quiet_NaN();
  if (p <= 0.0) return s.front();
  if (p >= 1.0) return s.back();
  double pos = p * (n - 1);
  std::size_t lo = static_cast<std::size_t>(std::floor(pos));
  std::size_t hi = static_cast<std::size_t>(std::ceil(pos));
  double frac = pos - lo;
  return (1.0 - frac) * s[lo] + frac * s[hi];
}
} // namespace quantile_utils

//------------------------------------------------------------------------------
// ---------- standardise_bicor ----------
//------------------------------------------------------------------------------
namespace standardise_bicor {

inline double median_inplace(std::vector<double>& values) {
  const std::size_t n = values.size();
  if (n == 0) return std::numeric_limits<double>::quiet_NaN();

  const std::size_t mid = n / 2;
  auto begin = values.begin();
  auto mid_it = begin + static_cast<std::ptrdiff_t>(mid);
  auto end = values.end();

  std::nth_element(begin, mid_it, end);
  const double hi = *mid_it;
  if ((n & 1u) != 0u) return hi;

  const double lo = *std::max_element(begin, mid_it);
  return 0.5 * (lo + hi);
}

inline double quantile_sorted_std(const std::vector<double>& sorted, double p) {
  const std::size_t n = sorted.size();
  if (n == 0) return std::numeric_limits<double>::quiet_NaN();
  if (p <= 0.0) return sorted.front();
  if (p >= 1.0) return sorted.back();

  const double pos = p * static_cast<double>(n - 1);
  const std::size_t lo = static_cast<std::size_t>(std::floor(pos));
  const std::size_t hi = static_cast<std::size_t>(std::ceil(pos));
  const double frac = pos - static_cast<double>(lo);
  return (1.0 - frac) * sorted[lo] + frac * sorted[hi];
}

// A mean is rounded, so a constant column can leave noise around it that looks
// like spread. Constant columns are found from their values instead. Rows with
// zero weight do not count.
inline bool is_constant_column(const arma::vec& x, const arma::vec* weights = nullptr) {
  double first = 0.0;
  bool seen = false;
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    if (weights != nullptr && !((*weights)[i] > 0.0)) continue;
    if (!seen) {
      first = x[i];
      seen = true;
    } else if (x[i] != first) {
      return false;
    }
  }
  return true;
}

inline bool standardise_pearson_column(const arma::vec& x, arma::vec& z) {
  const std::size_t n = x.n_elem;
  if (z.n_elem != n) z.set_size(n);
  if (is_constant_column(x)) {
    z.fill(arma::datum::nan);
    return false;
  }

  const double* x_ptr = x.memptr();
  double sum = 0.0;
  for (std::size_t i = 0; i < n; ++i) sum += x_ptr[i];
  const double mu = sum / static_cast<double>(n);

  double denom2 = 0.0;
  double* z_ptr = z.memptr();
  for (std::size_t i = 0; i < n; ++i) {
    const double centered = x_ptr[i] - mu;
    z_ptr[i] = centered;
    denom2 += centered * centered;
  }

  if (!(denom2 > 0.0)) {
    z.fill(arma::datum::nan);
    return false;
  }

  const double inv_norm = 1.0 / std::sqrt(denom2);
  for (std::size_t i = 0; i < n; ++i) z_ptr[i] *= inv_norm;
  return true;
}

inline bool standardise_pearson_column_weighted(const arma::vec& x, const arma::vec& wobs,
                                                const double total_weight, arma::vec& z) {
  if (!is_constant_column(x, &wobs)) {
    const double mu = arma::dot(x, wobs) / total_weight;
    const arma::vec weighted = (x - mu) % wobs;
    const double denom2 = arma::dot(weighted, weighted);
    if (denom2 > 0.0) {
      z = weighted / std::sqrt(denom2);
      return true;
    }
  }
  z.fill(arma::datum::nan);
  return false;
}

// Standardise one column with *weights* (no NA, already subset if needed).
inline void standardise_bicor_column_weighted(const arma::vec& x,
                                              const arma::vec& wobs,
                                              arma::vec& z,
                                              int   pearson_fallback_mode,
                                              double c_const,
                                              double maxPOutliers,
                                              bool& col_is_valid)
{
  const std::size_t n = x.n_elem;
  if (z.n_elem != n) z.set_size(n);
  z.zeros();
  col_is_valid = false;

  if (n == 0) { z.fill(arma::datum::nan); return; }

  // Degenerate if all observation weights are zero
  const double Wtot = arma::accu(wobs);
  if (!(Wtot > 0.0)) { z.fill(arma::datum::nan); return; }

  // Force Pearson
  if (pearson_fallback_mode == 2) {
    col_is_valid = standardise_pearson_column_weighted(x, wobs, Wtot, z);
    return;
  }

  // Weighted median and MAD
  const double med = matrixCorr_detail::quantile_utils::weighted_median(x, wobs);
  const double mad = matrixCorr_detail::quantile_utils::weighted_mad(x, wobs, med);

  if (!(mad > 0.0)) {
    if (pearson_fallback_mode == 0) { z.fill(arma::datum::nan); return; }
    // Pearson fallback with observation weights
    col_is_valid = standardise_pearson_column_weighted(x, wobs, Wtot, z);
    return;
  }

  // Side-cap quantiles for rescaling
  double scale_neg = 1.0, scale_pos = 1.0;
  if (maxPOutliers < 1.0) {
    arma::uvec ord = arma::stable_sort_index(x);
    arma::vec xs = x.elem(ord), ws = wobs.elem(ord);
    const double qL = matrixCorr_detail::quantile_utils::weighted_quantile_sorted(xs, ws, maxPOutliers);
    const double qU = matrixCorr_detail::quantile_utils::weighted_quantile_sorted(xs, ws, 1.0 - maxPOutliers);
    const double uL = (qL - med) / (c_const * mad);
    const double uU = (qU - med) / (c_const * mad);
    if (std::abs(uL) > 1.0) scale_neg = std::abs(uL);
    if (std::abs(uU) > 1.0) scale_pos = std::abs(uU);
  }

  arma::vec xm = x - med;
  arma::vec u  = xm / (c_const * mad);
  if (maxPOutliers < 1.0 && (scale_neg > 1.0 || scale_pos > 1.0)) {
    for (std::size_t i = 0; i < n; ++i) {
      if (xm[i] < 0.0)      u[i] /= scale_neg;
      else if (xm[i] > 0.0) u[i] /= scale_pos;
    }
  }

  arma::vec wt(n, arma::fill::zeros);
  for (std::size_t i = 0; i < n; ++i) {
    const double a = u[i];
    if (std::abs(a) < 1.0) {
      const double t = (1.0 - a*a);
      wt[i] = t * t;
    }
  }
  wt %= wobs; // combine Tukey and observation weights

  arma::vec r = xm % wt;
  const double denom2 = arma::dot(r, r);
  if (!(denom2 > 0.0)) {
    if (pearson_fallback_mode >= 1) {
      col_is_valid = standardise_pearson_column_weighted(x, wobs, Wtot, z);
      return;
    }
    z.fill(arma::datum::nan);
    return;
  }

  z = r / std::sqrt(denom2);
  col_is_valid = true;
}

// Core unweighted standardiser (exactly same maths/flow as your .cpp)
inline void standardise_bicor_column(const arma::vec& x,
                                     arma::vec& z,
                                     int   pearson_fallback_mode,
                                     double c_const,
                                     double maxPOutliers,
                                     bool& col_is_valid)
{
  const std::size_t n = x.n_elem;
  if (z.n_elem != n) z.set_size(n);
  z.zeros();
  col_is_valid = false;
  const double* x_ptr = x.memptr();
  double* z_ptr = z.memptr();

  // Force Pearson for this column
  if (pearson_fallback_mode == 2) {
    col_is_valid = standardise_pearson_column(x, z);
    return;
  }

  std::vector<double> work(n);
  for (std::size_t i = 0; i < n; ++i) work[i] = x_ptr[i];
  const double med = median_inplace(work);

  for (std::size_t i = 0; i < n; ++i) work[i] = std::abs(x_ptr[i] - med);
  const double mad = median_inplace(work);

  // If MAD == 0, either NA or Pearson fallback
  if (!(mad > 0.0)) {
    if (pearson_fallback_mode == 0) { z.fill(arma::datum::nan); return; }
    col_is_valid = standardise_pearson_column(x, z);
    return;
  }

  // Side-cap quantiles so chosen tails map to |u| = 1. WGCNA maps them to 0.5.
  double scale_neg = 1.0, scale_pos = 1.0;
  if (maxPOutliers < 1.0) {
    for (std::size_t i = 0; i < n; ++i) work[i] = x_ptr[i];
    std::sort(work.begin(), work.end());
    const double qL = quantile_sorted_std(work, maxPOutliers);
    const double qU = quantile_sorted_std(work, 1.0 - maxPOutliers);
    const double uL = (qL - med) / (c_const * mad);
    const double uU = (qU - med) / (c_const * mad);
    if (std::abs(uL) > 1.0) scale_neg = std::abs(uL);
    if (std::abs(uU) > 1.0) scale_pos = std::abs(uU);
  }

  const double inv_cmad = 1.0 / (c_const * mad);
  const bool use_side_cap = maxPOutliers < 1.0 && (scale_neg > 1.0 || scale_pos > 1.0);
  double denom2 = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double xm = x_ptr[i] - med;
    double u = xm * inv_cmad;
    if (use_side_cap) {
      if (xm < 0.0) u /= scale_neg;
      else if (xm > 0.0) u /= scale_pos;
    }

    double zi = 0.0;
    if (std::abs(u) < 1.0) {
      const double t = 1.0 - u * u;
      zi = xm * t * t;
    }
    z_ptr[i] = zi;
    denom2 += zi * zi;
  }

  if (!(denom2 > 0.0)) {
    if (pearson_fallback_mode >= 1) {
      col_is_valid = standardise_pearson_column(x, z);
      if (col_is_valid) return;
    }
    z.fill(arma::datum::nan);
    return;
  }

  const double inv_norm = 1.0 / std::sqrt(denom2);
  for (std::size_t i = 0; i < n; ++i) z_ptr[i] *= inv_norm;
  col_is_valid = true;
}

// Compatibility overload keeping your old trailing argument.
// Safe no-op forwarder; avoids touching existing call-sites.
inline void standardise_bicor_column(const arma::vec& x,
                                     arma::vec& z,
                                     int   pearson_fallback_mode,
                                     double c_const,
                                     double maxPOutliers,
                                     bool& col_is_valid,
                                     int /*n_threads_unused*/)
{
  standardise_bicor_column(x, z, pearson_fallback_mode, c_const, maxPOutliers,
                           col_is_valid);
}

} // namespace standardise_bicor

namespace timeseries {
namespace ar1 {

inline void make_Cinv_by_method(const std::vector<int>& tim_ord,
                                const std::vector<int>& met_ord,
                                int nm_levels, double rho,
                                arma::mat& Cinv) {
  if (tim_ord.size() != met_ord.size()) {
    Rcpp::stop("make_Cinv_by_method(): time/method vectors must have the same length.");
  }
  if (nm_levels <= 0) {
    Rcpp::stop("make_Cinv_by_method(): method level count must be positive.");
  }
  Cinv.zeros(tim_ord.size(), tim_ord.size());
  const double r2 = rho * rho;
  const double denom = std::max(1.0 - r2, 1e-12);

  for (int l = 0; l < nm_levels; ++l) {
    // collect indices of rows with method==l and time>=0, in current order
    std::vector<int> idx;
    idx.reserve(tim_ord.size());
    for (int k = 0; k < (int)tim_ord.size(); ++k) {
      if (met_ord[k] < -1 || met_ord[k] >= nm_levels) {
        Rcpp::stop("make_Cinv_by_method(): method code out of bounds.");
      }
      if (met_ord[k] == l && tim_ord[k] >= 0) idx.push_back(k);
    }

      // Walk contiguous runs in subject order. A method can appear in multiple
      // separated time segments, especially in irregular panels; each segment
      // needs its own AR(1) block.
      int s = 0;
      while (s < (int)idx.size()) {
        int e = s;
        while (e + 1 < (int)idx.size() &&
               tim_ord[idx[e + 1]] == tim_ord[idx[e]] + 1) ++e;
        const int L = e - s + 1;
        if (L == 1) {
          Cinv(idx[s], idx[s]) += 1.0;
        } else {
          Cinv(idx[s], idx[s])     += 1.0 / denom;
          Cinv(idx[e], idx[e])     += 1.0 / denom;
          for (int t = s + 1; t <= e - 1; ++t)
            Cinv(idx[t], idx[t])   += (1.0 + r2) / denom;
          for (int t = s; t <= e - 1; ++t) {
            const int a = idx[t], b = idx[t+1];
            Cinv(a, b) += -rho / denom;
            Cinv(b, a) += -rho / denom;
          }
        }
        s = e + 1;
      }
  }
  Cinv.diag() += 1e-10;
}

} // namespace matrixCorr_detail::timeseries::ar1

namespace kappas {
// ---- helpers for weighted kappas -------------------------------------------
inline double clamp01(double x, double lo = 1e-12, double hi = 1.0) {
  if (!std::isfinite(x)) return lo;
  if (x < lo) return lo;
  if (x > hi) return hi;
  return x;
}

// weighted kappa_g = sum_t w_t^2
inline double kappa_g_weighted(const std::vector<double>& w) {
  double s = 0.0;
  for (double wt : w) s += wt * wt;
  return clamp01(s);
}

} // namespace kappas

} // namespace matrixCorr_detail::timeseries

namespace indexing {

struct BySubject {
  std::vector<std::vector<int>> rows; // row indices per subject
  std::vector<std::vector<int>> met;  // method codes per row (−1 if missing)
  std::vector<std::vector<int>> tim;  // time   codes per row (−1 if missing)
};

// Reindex an integer label vector to 0..(m-1). NA handling optional.
// For Rcpp::IntegerVector pass na_value = NA_INTEGER; otherwise choose a sentinel (e.g., INT_MIN).
template <class IntVec>
inline void reindex(const IntVec& ids,
                    std::vector<int>& out_idx,
                    int& m_out,
                    int na_value = std::numeric_limits<int>::min())
{
  const int n = static_cast<int>(ids.size());
  out_idx.resize(n);
  std::unordered_map<int,int> map;
  map.reserve(static_cast<size_t>(n));
  int next = 0;

  for (int i = 0; i < n; ++i) {
    const int s = ids[i];
    if (s == na_value) Rcpp::stop("reindex(): input contains NA/sentinel");
    auto it = map.find(s);
    if (it == map.end()) { map.emplace(s, next); out_idx[i] = next; ++next; }
    else out_idx[i] = it->second;
  }
  m_out = next;
}

// Group rows by subject (already reindexed 0..m-1). Method/time may be empty vectors.
template <class MethodVec, class TimeVec>
inline BySubject group_by_subject(const std::vector<int>& subj_idx,
                                  const MethodVec& method,
                                  const TimeVec&  time,
                                  int m)
{
  BySubject S;
  S.rows.assign(m, {});
  S.met.assign(m, {});
  S.tim.assign(m, {});
  const int n = static_cast<int>(subj_idx.size());

  for (int i = 0; i < n; ++i) {
    const int j = subj_idx[i];
    S.rows[j].push_back(i);
    if (static_cast<int>(method.size()) > 0) {
      const int v = method[i];
      S.met[j].push_back(v == NA_INTEGER ? -1 : (v - 1));
    } else {
      S.met[j].push_back(-1);
    }
    if (static_cast<int>(time.size()) > 0) {
      const int v = time[i];
      S.tim[j].push_back(v == NA_INTEGER ? -1 : (v - 1));
    } else {
      S.tim[j].push_back(-1);
    }
  }
  return S;
}

} // namespace matrixCorr_detail::indexing

namespace design {

// Build the "base" subject-level design U = [1 | method dummies | time dummies]
inline void build_U_base(const std::vector<int>& met_i,   // size n_i, −1 allowed
                         const std::vector<int>& tim_i,   // size n_i, −1 allowed
                         int nm,                          // #method levels used in U
                         int nt,                          // #time   levels used in U
                         arma::mat& U)                    // n_i x r_base
{
  if (met_i.size() != tim_i.size()) {
    Rcpp::stop("build_U_base(): method/time vectors must have the same length.");
  }
  const int n_i   = static_cast<int>(tim_i.size());
  const int rbase = 1 + (nm > 0 ? nm : 0) + (nt > 0 ? nt : 0);
  U.zeros(n_i, rbase);

  for (int t = 0; t < n_i; ++t) U(t, 0) = 1.0;

  int col = 1;
  if (nm > 0) {
    for (int t = 0; t < n_i; ++t) {
      const int l = met_i[t];
      if (l >= nm) Rcpp::stop("build_U_base(): method code out of bounds.");
      if (l >= 0) U(t, col + l) = 1.0;
    }
    col += nm;
  }
  if (nt > 0) {
    for (int t = 0; t < n_i; ++t) {
      const int tt = tim_i[t];
      if (tt >= nt) Rcpp::stop("build_U_base(): time code out of bounds.");
      if (tt >= 0) U(t, col + tt) = 1.0;
    }
  }
}

// out += Uextra * a_extra (no-op if empty)
inline void add_extra_times(const arma::mat& Uextra,
                            const arma::vec& a_extra,
                            arma::vec& out)
{
  if (Uextra.n_rows == 0 || Uextra.n_cols == 0) return;
  out += Uextra * a_extra;
}

} // namespace matrixCorr_detail::design
} // namespace matrixCorr_detail
