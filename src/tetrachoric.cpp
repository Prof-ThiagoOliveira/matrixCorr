// Thiago de Paula Oliveira
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <R_ext/Applic.h>
#include <cmath>
#include <algorithm>
#include <functional>
#include <limits>
#include <vector>

#include "matrixCorr_detail.h"

using matrixCorr_detail::clamp_policy::nan_preserve;
using matrixCorr_detail::norm1::Phi;
using matrixCorr_detail::norm1::phi;
using matrixCorr_detail::norm1::qnorm01;
using matrixCorr_detail::brent::optimize;
using matrixCorr_detail::bvn_fast::Phi2;

using namespace Rcpp;

namespace {

struct PolyserialPrepared {
  std::vector<double> x;
  std::vector<int> y;
};

struct PolyserialFitDetails {
  std::vector<double> z;
  std::vector<int> y;
  std::vector<double> par;
  double estimate{NA_REAL};
  double fmin{NA_REAL};
  int ncat{0};
  int n_obs{0};
};

struct PolyserialOptimData {
  const std::vector<double>* z;
  const std::vector<int>* y;
  const std::vector<double>* log_density;
  double maxcor;
  bool interior;
};

inline double polyserial_penalty() {
  return std::numeric_limits<double>::infinity();
}

bool polyserial_prepare_xy(const NumericVector& x,
                           const IntegerVector& y,
                           bool pairwise_complete,
                           PolyserialPrepared& out) {
  const int n = x.size();
  if (n != y.size()) return false;

  out.x.clear();
  out.y.clear();
  out.x.reserve(n);
  out.y.reserve(n);

  for (int i = 0; i < n; ++i) {
    const double xi = x[i];
    const int yi = y[i];
    const bool bad_x = NumericVector::is_na(xi) || !std::isfinite(xi);
    const bool bad_y = IntegerVector::is_na(yi);
    if (bad_x || bad_y) {
      if (pairwise_complete) continue;
      return false;
    }
    out.x.push_back(xi);
    out.y.push_back(yi);
  }

  const int n_complete = static_cast<int>(out.x.size());
  if (n_complete < 2) return false;

  std::vector<int> levels = out.y;
  std::sort(levels.begin(), levels.end());
  levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
  if (levels.size() < 2) return false;

  for (int& yi : out.y) {
    yi = static_cast<int>(std::lower_bound(levels.begin(), levels.end(), yi) - levels.begin()) + 1;
  }

  return true;
}

// Normal log densities of the scores. They do not depend on the parameters.
std::vector<double> polyserial_log_density(const std::vector<double>& z) {
  std::vector<double> out(z.size());
  for (std::size_t i = 0; i < z.size(); ++i) out[i] = R::dnorm(z[i], 0, 1, true);
  return out;
}

double polyserial_negloglik_core(const std::vector<double>& z,
                                 const std::vector<int>& y,
                                 const std::vector<double>& log_density,
                                 const double* pars,
                                 const int ncat,
                                 const double maxcor) {
  if (ncat < 2) return NA_REAL;

  double rho = pars[0];
  if (std::abs(rho) > maxcor) rho = (rho > 0.0 ? maxcor : -maxcor);
  if (std::abs(rho) >= 1.0) return polyserial_penalty();

  const double denom_sq = 1.0 - rho * rho;
  if (!(denom_sq > 0.0) || !std::isfinite(denom_sq)) return polyserial_penalty();
  const double denom = std::sqrt(denom_sq);

  double out = 0.0;
  for (int i = 0, n = static_cast<int>(z.size()); i < n; ++i) {
    const int yi = y[i];
    if (yi < 1 || yi > ncat) return polyserial_penalty();

    double lower_cut = (yi == 1) ? -INFINITY : pars[yi - 1];
    double upper_cut = (yi == ncat) ? INFINITY : pars[yi];
    if (upper_cut < lower_cut) return polyserial_penalty();

    const double upper = (upper_cut - rho * z[i]) / denom;
    const double lower = (lower_cut - rho * z[i]) / denom;
    // Subtract on the smaller tail and retain finite log probabilities
    // even when the density or the interval probability underflows.
    const bool left = lower < 0.0;
    // An open end leaves a single tail probability.
    if (left ? yi == 1 : yi == ncat) {
      const double tail = R::pnorm(left ? upper : lower, 0, 1, left, true);
      if (!(tail > -INFINITY)) return polyserial_penalty();
      out -= log_density[i] + tail;
      continue;
    }
    const double hi = R::pnorm(left ? upper : lower, 0, 1, left, true);
    const double lo = R::pnorm(left ? lower : upper, 0, 1, left, true);
    if (!(hi > lo)) return polyserial_penalty();
    out -= log_density[i] + hi + std::log(-std::expm1(lo - hi));
  }

  return out;
}

double polyserial_optim_fn(int n, double* par, void* ex) {
  PolyserialOptimData* data = static_cast<PolyserialOptimData*>(ex);
  if (data->interior && std::abs(par[0]) >= data->maxcor) return polyserial_penalty();
  return polyserial_negloglik_core(*data->z, *data->y, *data->log_density, par, n, data->maxcor);
}

double polyserial_fit_full_mle(const std::vector<double>& x,
                               const std::vector<int>& y,
                               const double maxcor = 0.9999);

bool polyserial_fit_full_details(const std::vector<double>& x,
                                 const std::vector<int>& y,
                                 PolyserialFitDetails& fit,
                                 const double maxcor = 0.9999) {
  const int n = static_cast<int>(x.size());
  fit = PolyserialFitDetails{};
  if (n != static_cast<int>(y.size()) || n < 2) return false;

  // Scale by a power of two before subtraction, then sum offsets to retain
  // variation around a large common location.
  const auto range = std::minmax_element(x.begin(), x.end());
  if (*range.first == *range.second) return false;
  const int exponent = std::ilogb(std::max(std::abs(*range.first), std::abs(*range.second)));
  const double origin = std::scalbn(x.front(), -exponent);
  std::vector<double> z(n);
  long double mx = 0.0;
  double my = 0.0;
  for (int i = 0; i < n; ++i) {
    z[i] = std::scalbn(x[i], -exponent) - origin;
    mx += z[i];
    my += y[i];
  }
  mx /= n;
  my /= n;

  double sxx = 0.0;
  double syy = 0.0;
  double sxy = 0.0;
  for (int i = 0; i < n; ++i) {
    const double dx = static_cast<double>(z[i] - mx);
    const double dy = y[i] - my;
    sxx += dx * dx;
    syy += dy * dy;
    sxy += dx * dy;
    z[i] = dx;
  }

  if (!(sxx > 0.0) || !(syy > 0.0)) return false;

  const double sx = std::sqrt(sxx / (n - 1));
  const double sy = std::sqrt(syy / (n - 1));
  if (!(sx > 0.0) || !(sy > 0.0)) return false;

  for (double& zi : z) zi /= sx;

  const int ncat = *std::max_element(y.begin(), y.end());
  if (ncat < 2) return false;

  std::vector<double> freq(ncat, 0.0);
  for (int yi : y) freq[yi - 1] += 1.0;
  if (std::count_if(freq.begin(), freq.end(), [](double f) { return f > 0.0; }) < 2) {
    return false;
  }

  std::vector<double> par(ncat);
  double acc = 0.0;
  for (int k = 0; k < ncat - 1; ++k) {
    acc += freq[k] / n;
    par[k + 1] = qnorm01(nan_preserve(acc, 1e-12, 1.0 - 1e-12));
  }

  double denom = 0.0;
  for (int k = 1; k < ncat; ++k) denom += phi(par[k]);
  if (!(denom > 0.0) || !std::isfinite(denom)) return false;

  double rho = std::sqrt(static_cast<double>(n - 1) / n) * sy * (sxy / std::sqrt(sxx * syy)) / denom;
  if (std::abs(rho) > maxcor) rho = (rho > 0.0 ? maxcor : -maxcor);
  const std::vector<double> log_density = polyserial_log_density(z);
  auto minimize = [&](std::vector<double>& result, double& value, bool interior) {
    std::vector<double> start = par;
    start[0] = rho;
    PolyserialOptimData data{&z, &y, &log_density, maxcor, interior};
    int fail = 0, fncount = 0;
    const double tol = interior ? 1e-11 : std::sqrt(std::numeric_limits<double>::epsilon());
    auto search = [&](int limit) {
      nmmin(ncat, start.data(), result.data(), &value, polyserial_optim_fn,
            &fail, R_NegInf, tol, &data, 1.0, 0.5, 2.0, 0, &fncount, limit);
    };
    search(500);
    // With many categories the first search can stop at its limit. Start again
    // from the last point until a complete search no longer lowers the value.
    for (int round = 0, unfinished = fail; unfinished != 0 && round < 50; ++round) {
      const double previous = value;
      start = result;
      search(500 * ncat);
      if (fail == 0 && previous - value <= tol * (std::abs(value) + tol)) break;
    }
    return fail == 0 && std::isfinite(value) && std::isfinite(result[0]);
  };

  std::vector<double> opt_par(ncat);
  double fmin = polyserial_penalty();
  if (!minimize(opt_par, fmin, false)) return false;

  // A simplex on the clipped plateau can miss a better interior maximum.
  if (std::abs(rho) >= maxcor || std::abs(opt_par[0]) >= maxcor) {
    rho = std::copysign(0.9, opt_par[0]);
    std::vector<double> retry(ncat);
    double loss = polyserial_penalty();
    // A retry that merely approaches the cap is still a boundary fit.
    if (minimize(retry, loss, true) && loss < fmin &&
        maxcor - std::abs(retry[0]) > std::sqrt(std::numeric_limits<double>::epsilon())) {
      opt_par.swap(retry);
      fmin = loss;
    }
  }

  fit.z = std::move(z);
  fit.y = y;
  fit.par = std::move(opt_par);
  fit.estimate = nan_preserve(fit.par[0], -maxcor, maxcor);
  fit.fmin = fmin;
  fit.ncat = ncat;
  fit.n_obs = n;
  fit.par[0] = fit.estimate;
  return true;
}

double polyserial_fit_full_mle(const std::vector<double>& x,
                               const std::vector<int>& y,
                               const double maxcor) {
  PolyserialFitDetails fit;
  if (!polyserial_fit_full_details(x, y, fit, maxcor)) return NA_REAL;
  return fit.estimate;
}

} // namespace

static inline NumericMatrix drop_zero_margins(const NumericMatrix& tab) {
  const int nr = tab.nrow();
  const int nc = tab.ncol();
  std::vector<int> keep_r;
  std::vector<int> keep_c;
  keep_r.reserve(nr);
  keep_c.reserve(nc);

  for (int i = 0; i < nr; ++i) {
    double rs = 0.0;
    for (int j = 0; j < nc; ++j) rs += tab(i, j);
    if (rs > 0.0) keep_r.push_back(i);
  }
  for (int j = 0; j < nc; ++j) {
    double cs = 0.0;
    for (int i = 0; i < nr; ++i) cs += tab(i, j);
    if (cs > 0.0) keep_c.push_back(j);
  }

  NumericMatrix out(keep_r.size(), keep_c.size());
  for (int i = 0; i < static_cast<int>(keep_r.size()); ++i) {
    for (int j = 0; j < static_cast<int>(keep_c.size()); ++j) {
      out(i, j) = tab(keep_r[i], keep_c[j]);
    }
  }
  return out;
}

static inline void cutpoints_from_table(const NumericMatrix& tab,
                                        std::vector<double>& rc,
                                        std::vector<double>& cc) {
  const int nr = tab.nrow();
  const int nc = tab.ncol();
  rc.clear();
  cc.clear();
  if (nr < 2 || nc < 2) return;

  NumericVector rsum(nr), csum(nc);
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nc; ++j) {
      rsum[i] += tab(i, j);
      csum[j] += tab(i, j);
    }
  }

  double acc = 0.0;
  rc.reserve(nr - 1);
  for (int i = 0; i < nr - 1; ++i) {
    acc += rsum[i];
    rc.push_back(qnorm01(nan_preserve(acc, 1e-12, 1.0 - 1e-12)));
  }

  acc = 0.0;
  cc.reserve(nc - 1);
  for (int j = 0; j < nc - 1; ++j) {
    acc += csum[j];
    cc.push_back(qnorm01(nan_preserve(acc, 1e-12, 1.0 - 1e-12)));
  }
}

static inline void cutpoints_from_rowmajor(const std::vector<double>& tab,
                                           int nr, int nc,
                                           std::vector<double>& rc,
                                           std::vector<double>& cc) {
  rc.clear();
  cc.clear();
  if (nr < 2 || nc < 2) return;

  std::vector<double> rsum(nr, 0.0), csum(nc, 0.0);
  for (int i = 0; i < nr; ++i) {
    const int off = i * nc;
    for (int j = 0; j < nc; ++j) {
      const double v = tab[off + j];
      rsum[i] += v;
      csum[j] += v;
    }
  }

  double acc = 0.0;
  rc.reserve(nr - 1);
  for (int i = 0; i < nr - 1; ++i) {
    acc += rsum[i];
    rc.push_back(qnorm01(nan_preserve(acc, 1e-12, 1.0 - 1e-12)));
  }

  acc = 0.0;
  cc.reserve(nc - 1);
  for (int j = 0; j < nc - 1; ++j) {
    acc += csum[j];
    cc.push_back(qnorm01(nan_preserve(acc, 1e-12, 1.0 - 1e-12)));
  }
}

struct PolyWorkspace {
  int nr{0};
  int nc{0};
  std::vector<double> rc;
  std::vector<double> cc;
  std::vector<double> rc_phi;
  std::vector<double> cc_phi;
  std::vector<double> prob;
  std::vector<double> corner;

  void reset(const std::vector<double>& rc_in, const std::vector<double>& cc_in) {
    rc = rc_in;
    cc = cc_in;
    nr = static_cast<int>(rc.size()) + 1;
    nc = static_cast<int>(cc.size()) + 1;
    rc_phi.resize(rc.size());
    cc_phi.resize(cc.size());
    for (int i = 0; i < static_cast<int>(rc.size()); ++i) rc_phi[i] = Phi(rc[i]);
    for (int j = 0; j < static_cast<int>(cc.size()); ++j) cc_phi[j] = Phi(cc[j]);
    prob.assign(static_cast<std::size_t>(nr * nc), 0.0);
  }
};

// Phi2() for many thresholds and one correlation. The angles of the quadrature
// depend on the correlation alone, so their sines and cosines are computed once.
class Phi2AtRho {
 public:
  explicit Phi2AtRho(const double rho) : rho_(nan_preserve(rho, -0.999999, 0.999999)) {
    using matrixCorr_detail::bvn_fast::GL_X;
    const double alpha = std::asin(rho_);
    half_ = 0.5 * alpha;
    for (int i = 0; i < 10; ++i) {
      const double angle[2] = {half_ - half_ * GL_X[i], half_ + half_ * GL_X[i]};
      for (int side = 0; side < 2; ++side) {
        const double ct = std::cos(angle[side]);
        square_[2 * i + side] = ct * ct;
        sine_[2 * i + side] = std::sin(angle[side]);
      }
    }
  }

  // pa and pb are the normal probabilities below a and b.
  double operator()(const double a, const double b, const double pa, const double pb) const {
    using namespace matrixCorr_detail::bvn_fast;
    if (!std::isfinite(a) || !std::isfinite(b) || !(std::abs(rho_) <= 0.99999) || rho_ == 0.0)
      return Phi2(a, b, rho_);
    double quad = 0.0;
    for (int i = 0; i < 10; ++i)
      quad += GL_W[i] * (integrand(2 * i, a, b) + integrand(2 * i + 1, a, b));
    const double out = pa * pb + half_ * quad * INV_2PI;
    if (!std::isfinite(out)) return NA_REAL;
    return nan_preserve(out, std::max(0.0, pa + pb - 1.0), std::min(pa, pb));
  }

 private:
  double rho_, half_;
  double sine_[20], square_[20];

  // The integrand of Phi2() at one angle.
  double integrand(const int node, const double a, const double b) const {
    const double denom = square_[node];
    if (!(denom > 0.0) || !std::isfinite(denom)) return 0.0;
    const double expo = -(a * a - 2.0 * a * b * sine_[node] + b * b) / (2.0 * denom);
    return expo < -745.0 ? 0.0 : std::exp(expo);
  }
};

static inline double tetra_nll_fixed_thresholds(double rho,
                                                double a, double b, double c, double d,
                                                double rc, double cc) {
  const double p11 = Phi2(rc, cc, rho);
  const double p21 = Phi(rc) - p11;
  const double p12 = Phi(cc) - p11;
  const double p22 = 1.0 - Phi(rc) - p12;

  if ((a > 0.0 && (!(p11 > 0.0) || !std::isfinite(p11))) ||
      (b > 0.0 && (!(p21 > 0.0) || !std::isfinite(p21))) ||
      (c > 0.0 && (!(p12 > 0.0) || !std::isfinite(p12))) ||
      (d > 0.0 && (!(p22 > 0.0) || !std::isfinite(p22)))) {
    return R_PosInf;
  }

  return -((a ? a * std::log(p11) : 0) + (b ? b * std::log(p21) : 0) +
           (c ? c * std::log(p12) : 0) + (d ? d * std::log(p22) : 0));
}

static inline void poly_prob_from_thresholds(double rho, PolyWorkspace& ws) {
  const int nr = ws.nr;
  const int nc = ws.nc;
  std::fill(ws.prob.begin(), ws.prob.end(), 0.0);

  if (nr == 2 && nc == 2) {
    const double p11 = Phi2(ws.rc[0], ws.cc[0], rho);
    ws.prob[0] = p11;
    ws.prob[1] = ws.rc_phi[0] - p11;
    ws.prob[2] = ws.cc_phi[0] - p11;
    ws.prob[3] = 1.0 - ws.rc_phi[0] - ws.prob[2];
    return;
  }

  // Up to four cells share a corner. The first row and column of corners lie at
  // minus infinity, where the distribution function is zero.
  const Phi2AtRho phi2(rho);
  ws.corner.assign(static_cast<std::size_t>(nr) * nc, 0.0);
  for (int i = 0; i < nr - 1; ++i) {
    const double* above = ws.corner.data() + static_cast<std::size_t>(i) * nc;
    double* below = ws.corner.data() + static_cast<std::size_t>(i + 1) * nc;
    const int off = i * nc;
    for (int j = 0; j < nc - 1; ++j) {
      below[j + 1] = phi2(ws.rc[i], ws.cc[j], ws.rc_phi[i], ws.cc_phi[j]);
      const double p = below[j + 1] - above[j + 1] - below[j] + above[j];
      ws.prob[off + j] = p <= 0.0 ? 0.0 : p;
    }
  }

  double sum_row0 = 0.0;
  for (int j = 0; j < nc - 1; ++j) sum_row0 += ws.prob[j];
  ws.prob[nc - 1] = ws.rc_phi[0] - sum_row0;

  double sum_col0 = 0.0;
  for (int i = 0; i < nr - 1; ++i) sum_col0 += ws.prob[i * nc];
  ws.prob[(nr - 1) * nc] = ws.cc_phi[0] - sum_col0;

  for (int i = 1; i < nr - 1; ++i) {
    double row_sum = 0.0;
    const int off = i * nc;
    for (int j = 0; j < nc - 1; ++j) row_sum += ws.prob[off + j];
    ws.prob[off + nc - 1] = ws.rc_phi[i] - ws.rc_phi[i - 1] - row_sum;
  }

  for (int j = 1; j < nc - 1; ++j) {
    double col_sum = 0.0;
    for (int i = 0; i < nr - 1; ++i) col_sum += ws.prob[i * nc + j];
    ws.prob[(nr - 1) * nc + j] = ws.cc_phi[j] - ws.cc_phi[j - 1] - col_sum;
  }

  double last_row_sum = 0.0;
  const int last_row = (nr - 1) * nc;
  for (int j = 0; j < nc - 1; ++j) last_row_sum += ws.prob[last_row + j];
  ws.prob[last_row + nc - 1] = 1.0 - ws.rc_phi[nr - 2] - last_row_sum;
}

namespace {
double ordinal_mass(const PolyWorkspace& w, int i, int j, double r);
}

static inline double poly_nll_fixed_thresholds(double rho,
                                               const double* tab,
                                               PolyWorkspace& ws) {
  poly_prob_from_thresholds(rho, ws);

  double out = 0.0;
  const int n = ws.nr * ws.nc;
  for (int idx = 0; idx < n; ++idx) {
    const double nij = tab[idx];
    if (nij <= 0.0) continue;
    double pij = ws.prob[idx];
    // Small cells and strong correlations lose accuracy by subtraction, which
    // would stop the search away from the maximum.
    if (pij < 1e-7 || std::abs(rho) > 0.95) {
      pij = ordinal_mass(ws, idx / ws.nc, idx % ws.nc, rho);
    }
    if (!(pij > 0.0) || !std::isfinite(pij)) return R_PosInf;
    out -= nij * std::log(pij);
  }
  return out;
}

// For positive association the smaller off-diagonal mass equals
// min(Phi(a), Phi(b)) - Phi2(a,b,rho). Integrate from rho = 1 using
// t = acos(rho) to avoid cancellation and the singular endpoint density.
static double discordance(double angle, double a, double b) {
  using namespace matrixCorr_detail::bvn_fast;
  auto integrand = [&](double t) {
    const double x = (a - b) / std::sin(t / 2);
    const double y = (a + b) / std::cos(t / 2);
    return std::exp(-(x*x + y*y) / 8);
  };
  double result = 0;
  // Resolve the transition at t ~ |a-b| for nearly coincident thresholds.
  double lo = 0, hi = a == b ? angle : std::min(angle, std::abs(a-b) / 4);
  while (lo < angle) {
    const double mid = (lo + hi) / 2, half = (hi - lo) / 2;
    for (int i = 0; i < 10; ++i) {
      const double h = half * GL_X[i];
      result += half * GL_W[i] * (integrand(mid-h) + integrand(mid+h));
    }
    lo = hi;
    hi = std::min(angle, 2 * hi);
  }
  return result * INV_2PI;
}

// Transposing a 2 by 2 table interchanges b and c without changing rho.
static double tetra_from_counts(const double* tab, double correct) {
  double a = tab[0], b = tab[1], c = tab[2], d = tab[3];
  if (a + b == 0 || c + d == 0 || a + c == 0 || b + d == 0) return NA_REAL;
  if (a == 0) a = correct;
  if (b == 0) b = correct;
  if (c == 0) c = correct;
  if (d == 0) d = correct;
  if (a == 0 || d == 0) return -1;
  if (b == 0 || c == 0) return 1;
  if (a*d == b*c) return 0;

  // Reflect negative associations so only the upper endpoint is needed.
  const bool negative = a*d < b*c;
  if (negative) { std::swap(a,b); std::swap(c,d); }
  const double total = a+b+c+d;
  const double x = qnorm01((a+b)/total), y = qnorm01((a+c)/total);
  const double target = std::min(b,c)/total;
  // Safeguard Newton steps with the bracket of the monotone mass.
  double lo = 0, hi = std::acos(0.0), angle = hi;
  for (int i = 0; i < 60; ++i) {
    const double mass = angle < 0.32 ? discordance(angle, x, y) :
      (a + std::min(b,c))/total - Phi2(x, y, std::cos(angle));
    if (mass == target) break;
    if (mass < target) lo = angle;
    else hi = angle;
    const double slope = phi(x)*phi((y-x*std::cos(angle))/std::sin(angle));
    const double next = slope > 0 ? angle - (mass-target)/slope : NA_REAL;
    if (std::abs(next-angle) < 1e-14) break;
    angle = next > lo && next < hi ? next : (lo+hi)/2;
  }
  const double rho = std::cos(angle);
  return negative ? -rho : rho;
}

// [[Rcpp::export]]
double matrixCorr_tetrachoric_mle_cpp(Rcpp::NumericMatrix tab, double correct = 0.5) {
  if (tab.nrow() != 2 || tab.ncol() != 2) return NA_REAL;
  return tetra_from_counts(tab.begin(), correct);
}

// [[Rcpp::export]]
double matrixCorr_tetrachoric_fixed_cpp(Rcpp::NumericMatrix tab, double rc, double cc, double correct = 0.5) {
  if (tab.nrow() != 2 || tab.ncol() != 2) return NA_REAL;

  double a = tab(0, 0), b = tab(1, 0), c = tab(0, 1), d = tab(1, 1);
  if (a + b == 0 || c + d == 0 || a + c == 0 || b + d == 0) return NA_REAL;

  const bool any_zero = (a <= 0.0) || (b <= 0.0) || (c <= 0.0) || (d <= 0.0);
  if (correct > 0.0 && any_zero) {
    if (a <= 0.0) a += correct;
    if (b <= 0.0) b += correct;
    if (c <= 0.0) c += correct;
    if (d <= 0.0) d += correct;
  }

  auto nll = [&](double rho) { return tetra_nll_fixed_thresholds(rho, a, b, c, d, rc, cc); };
  const double est = optimize(nll, -1.0, 1.0, 1e-8, 250);
  return nan_preserve(est, -1.0, 1.0);
}

// Correct counts before estimating marginal probabilities.
template <class Table>
double normalize_counts(Table& counts, double correct) {
  double total = 0.0;
  for (double& v : counts) {
    if (v == 0.0) v = correct;
    total += v;
  }
  for (double& v : counts) v /= total;
  return total;
}

// [[Rcpp::export]]
double matrixCorr_polychoric_mle_cpp(NumericMatrix tab, double correct = 0.5) {
  if (tab.nrow() < 2 || tab.ncol() < 2) return NA_REAL;

  NumericMatrix N = clone(tab);
  double tot = 0.0;
  for (int i = 0; i < N.nrow(); ++i) {
    for (int j = 0; j < N.ncol(); ++j) {
      tot += N(i, j);
    }
  }
  if (tot <= 0.0) return NA_REAL;

  N = drop_zero_margins(N);
  if (N.nrow() < 2 || N.ncol() < 2) return NA_REAL;
  if (N.nrow() == 2 && N.ncol() == 2) {
    return tetra_from_counts(N.begin(), correct);
  }
  normalize_counts(N, correct);

  std::vector<double> rc, cc;
  cutpoints_from_table(N, rc, cc);
  if (rc.empty() || cc.empty()) return NA_REAL;

  PolyWorkspace ws;
  ws.reset(rc, cc);
  std::vector<double> tab_vec(static_cast<std::size_t>(N.nrow() * N.ncol()));
  for (int i = 0; i < N.nrow(); ++i) {
    for (int j = 0; j < N.ncol(); ++j) {
      tab_vec[static_cast<std::size_t>(i * N.ncol() + j)] = N(i, j);
    }
  }

  auto nll = [&](double rho) { return poly_nll_fixed_thresholds(rho, tab_vec.data(), ws); };
  const double est = optimize(nll, -1.0, 1.0, 1e-8, 250);
  return nan_preserve(est, -1.0, 1.0);
}

// [[Rcpp::export]]
double matrixCorr_polychoric_fixed_cpp(NumericMatrix tab, NumericVector rc_in, NumericVector cc_in) {
  if (tab.nrow() < 2 || tab.ncol() < 2) return NA_REAL;

  NumericMatrix N = clone(tab);
  double tot = 0.0;
  for (int i = 0; i < N.nrow(); ++i) {
    for (int j = 0; j < N.ncol(); ++j) {
      tot += N(i, j);
    }
  }
  if (tot <= 0.0) return NA_REAL;

  for (int i = 0; i < N.nrow(); ++i) {
    for (int j = 0; j < N.ncol(); ++j) {
      N(i, j) /= tot;
    }
  }

  if (rc_in.size() != N.nrow() - 1 || cc_in.size() != N.ncol() - 1) {
    return NA_REAL;
  }
  std::vector<double> rc(rc_in.size()), cc(cc_in.size());
  std::copy(rc_in.begin(), rc_in.end(), rc.begin());
  std::copy(cc_in.begin(), cc_in.end(), cc.begin());

  PolyWorkspace ws;
  ws.reset(rc, cc);
  std::vector<double> tab_vec(static_cast<std::size_t>(N.nrow() * N.ncol()));
  for (int i = 0; i < N.nrow(); ++i) {
    for (int j = 0; j < N.ncol(); ++j) {
      tab_vec[static_cast<std::size_t>(i * N.ncol() + j)] = N(i, j);
    }
  }

  auto nll = [&](double rho) { return poly_nll_fixed_thresholds(rho, tab_vec.data(), ws); };
  const double est = optimize(nll, -1.0, 1.0, 1e-8, 250);
  return nan_preserve(est, -1.0, 1.0);
}

struct PolyPairBuffers {
  std::vector<double> row_sum;
  std::vector<double> col_sum;
  std::vector<int> keep_r;
  std::vector<int> keep_c;
  std::vector<double> tab;
  std::vector<double> rc;
  std::vector<double> cc;
  PolyWorkspace ws;
};

static inline double poly_from_counts_local(const double* raw, int nr, int nc,
                                            double correct, PolyPairBuffers& buf) {
  double tot = 0.0;
  buf.row_sum.assign(nr, 0.0);
  buf.col_sum.assign(nc, 0.0);
  for (int i = 0; i < nr; ++i) {
    const int off = i * nc;
    for (int j = 0; j < nc; ++j) {
      const double v = raw[off + j];
      tot += v;
      buf.row_sum[i] += v;
      buf.col_sum[j] += v;
    }
  }
  if (tot <= 0.0) return NA_REAL;

  buf.keep_r.clear();
  buf.keep_c.clear();
  for (int i = 0; i < nr; ++i) if (buf.row_sum[i] > 0.0) buf.keep_r.push_back(i);
  for (int j = 0; j < nc; ++j) if (buf.col_sum[j] > 0.0) buf.keep_c.push_back(j);
  const int nr2 = static_cast<int>(buf.keep_r.size());
  const int nc2 = static_cast<int>(buf.keep_c.size());
  if (nr2 < 2 || nc2 < 2) return NA_REAL;

  buf.tab.assign(static_cast<std::size_t>(nr2 * nc2), 0.0);
  for (int i = 0; i < nr2; ++i) {
    const int src_off = buf.keep_r[i] * nc;
    const int dst_off = i * nc2;
    for (int j = 0; j < nc2; ++j) {
      buf.tab[dst_off + j] = raw[src_off + buf.keep_c[j]];
    }
  }

  if (nr2 == 2 && nc2 == 2) {
    return tetra_from_counts(buf.tab.data(), correct);
  }
  normalize_counts(buf.tab, correct);
  cutpoints_from_rowmajor(buf.tab, nr2, nc2, buf.rc, buf.cc);
  if (buf.rc.empty() || buf.cc.empty()) return NA_REAL;

  buf.ws.reset(buf.rc, buf.cc);
  auto nll = [&](double rho) { return poly_nll_fixed_thresholds(rho, buf.tab.data(), buf.ws); };
  const double est = optimize(nll, -1.0, 1.0, 1e-8, 250);
  return nan_preserve(est, -1.0, 1.0);
}

static inline double poly_from_counts_fixed(const double* raw, int nr, int nc,
                                            const double* rc, const double* cc) {
  double tot = 0.0;
  for (int idx = 0; idx < nr * nc; ++idx) tot += raw[idx];
  if (tot <= 0.0) return NA_REAL;

  std::vector<double> tab(static_cast<std::size_t>(nr * nc));
  for (int idx = 0; idx < nr * nc; ++idx) tab[idx] = raw[idx] / tot;
  std::vector<double> rc_vec(rc, rc + nr - 1);
  std::vector<double> cc_vec(cc, cc + nc - 1);
  PolyWorkspace ws;
  ws.reset(rc_vec, cc_vec);
  auto nll = [&](double rho) { return poly_nll_fixed_thresholds(rho, tab.data(), ws); };
  const double est = optimize(nll, -1.0, 1.0, 1e-8, 250);
  return nan_preserve(est, -1.0, 1.0);
}

// [[Rcpp::export]]
NumericMatrix matrixCorr_tetrachoric_matrix_cpp(IntegerMatrix x,
                                                double correct = 0.5,
                                                bool pairwise_complete = true) {
  const int n = x.nrow();
  const int p = x.ncol();
  NumericMatrix out(p, p);
  std::fill(out.begin(), out.end(), NA_REAL);

  for (int j = 0; j < p; ++j) {
    bool seen0 = false, seen1 = false;
    for (int i = 0; i < n; ++i) {
      const int v = x(i, j);
      if (v == NA_INTEGER) continue;
      if (v == 1) seen0 = true;
      else if (v == 2) seen1 = true;
      if (seen0 && seen1) break;
    }
    out(j, j) = (seen0 && seen1) ? 1.0 : NA_REAL;
  }

  double tab[4];
  for (int j = 0; j < p - 1; ++j) {
    for (int k = j + 1; k < p; ++k) {
      std::fill(tab, tab + 4, 0.0);
      bool seen_x0 = false, seen_x1 = false, seen_y0 = false, seen_y1 = false;
      for (int i = 0; i < n; ++i) {
        const int xv = x(i, j);
        const int yv = x(i, k);
        if (xv == NA_INTEGER || yv == NA_INTEGER) {
          if (pairwise_complete) continue;
          continue;
        }
        if (xv < 1 || xv > 2 || yv < 1 || yv > 2) continue;
        const int xi = xv - 1;
        const int yi = yv - 1;
        tab[xi * 2 + yi] += 1.0;
        seen_x0 = seen_x0 || (xi == 0);
        seen_x1 = seen_x1 || (xi == 1);
        seen_y0 = seen_y0 || (yi == 0);
        seen_y1 = seen_y1 || (yi == 1);
      }
      if (!(seen_x0 && seen_x1 && seen_y0 && seen_y1)) continue;
      const double est = tetra_from_counts(tab, correct);
      out(j, k) = est;
      out(k, j) = est;
    }
  }

  return out;
}

// [[Rcpp::export]]
NumericMatrix matrixCorr_polychoric_matrix_cpp(IntegerMatrix x, IntegerVector n_levels,
                                               NumericMatrix tau_mat, bool global_all = false,
                                               double correct = 0.5,
                                               bool pairwise_complete = true) {
  const int n = x.nrow();
  const int p = x.ncol();
  NumericMatrix out(p, p);
  std::fill(out.begin(), out.end(), NA_REAL);

  int max_levels = 0;
  for (int j = 0; j < p; ++j) max_levels = std::max(max_levels, n_levels[j]);
  if (max_levels > 46340) Rcpp::stop("Too many categories for a contingency table.");
  std::vector<double> raw(static_cast<std::size_t>(max_levels) * max_levels, 0.0);
  PolyPairBuffers buf;

  for (int j = 0; j < p; ++j) {
    std::vector<int> seen(static_cast<std::size_t>(n_levels[j]), 0);
    int n_seen = 0;
    for (int i = 0; i < n; ++i) {
      const int v = x(i, j);
      if (v == NA_INTEGER || v < 1 || v > n_levels[j]) continue;
      if (!seen[static_cast<std::size_t>(v - 1)]) {
        seen[static_cast<std::size_t>(v - 1)] = 1;
        n_seen++;
      }
      if (n_seen >= 2) break;
    }
    out(j, j) = (n_seen >= 2) ? 1.0 : NA_REAL;
  }

  for (int j = 0; j < p - 1; ++j) {
    for (int k = j + 1; k < p; ++k) {
      const int nr = n_levels[j];
      const int nc = n_levels[k];
      const int m = nr * nc;
      std::fill(raw.begin(), raw.begin() + m, 0.0);
      std::vector<int> seen_r(static_cast<std::size_t>(nr), 0);
      std::vector<int> seen_c(static_cast<std::size_t>(nc), 0);
      int nr_seen = 0, nc_seen = 0;

      for (int i = 0; i < n; ++i) {
        const int xv = x(i, j);
        const int yv = x(i, k);
        if (xv == NA_INTEGER || yv == NA_INTEGER) {
          if (pairwise_complete) continue;
          continue;
        }
        if (xv < 1 || xv > nr || yv < 1 || yv > nc) continue;
        raw[(xv - 1) * nc + (yv - 1)] += 1.0;
        if (!seen_r[static_cast<std::size_t>(xv - 1)]) {
          seen_r[static_cast<std::size_t>(xv - 1)] = 1;
          nr_seen++;
        }
        if (!seen_c[static_cast<std::size_t>(yv - 1)]) {
          seen_c[static_cast<std::size_t>(yv - 1)] = 1;
          nc_seen++;
        }
      }

      if (nr_seen < 2 || nc_seen < 2) continue;

      double est = NA_REAL;
      if (nr == 2 && nc == 2) {
        est = tetra_from_counts(raw.data(), correct);
      } else if (global_all && !pairwise_complete && std::find(raw.begin(), raw.begin() + m, 0.0) == raw.begin() + m) {
        est = poly_from_counts_fixed(
          raw.data(), nr, nc,
          &tau_mat(0, j), &tau_mat(0, k)
        );
      } else {
        est = poly_from_counts_local(raw.data(), nr, nc, correct, buf);
      }
      out(j, k) = est;
      out(k, j) = est;
    }
  }

  return out;
}

// [[Rcpp::export]]
double matrixCorr_biserial_latent_cpp(NumericVector x, LogicalVector y) {
  const int n = x.size();
  if (n != y.size() || n < 2) return NA_REAL;

  // A constant such as 0.1 has a small nonzero variance after rounding.
  if (!(*std::min_element(x.begin(), x.end()) < *std::max_element(x.begin(), x.end()))) {
    return NA_REAL;
  }

  double mx = 0.0;
  for (int i = 0; i < n; ++i) mx += x[i];
  mx /= n;

  double v = 0.0;
  for (int i = 0; i < n; ++i) {
    const double d = x[i] - mx;
    v += d * d;
  }
  if (v <= 0.0) return NA_REAL;
  const double sx = std::sqrt(v / (n - 1));

  int n1 = 0, n0 = 0;
  double s1 = 0.0, s0 = 0.0;
  for (int i = 0; i < n; ++i) {
    if (y[i]) {
      s1 += x[i];
      n1++;
    } else {
      s0 += x[i];
      n0++;
    }
  }
  if (n1 == 0 || n0 == 0) return NA_REAL;

  const double mean1 = s1 / n1;
  const double mean0 = s0 / n0;
  const double p = nan_preserve(static_cast<double>(n1) / n, 1e-12, 1.0 - 1e-12);
  const double q = 1.0 - p;
  const double zp = phi(qnorm01(p));
  const double r = ((mean1 - mean0) / sx) * (p * q) / zp;
  return nan_preserve(r, -1.0, 1.0);
}

// Limits are the coefficients whose standardised distance from the estimate
// equals `crit`, with the large-sample variance of Tate (1955) at the limit.
// [[Rcpp::export]]
NumericVector matrixCorr_biserial_limits_cpp(double r, double p, double n, double crit) {
  const double z = qnorm01(p);
  const double d = phi(z);
  // `p` is the upper proportion, so the threshold is -z.
  const double constant = p * (1.0 - p) / (d * d);
  const double quadratic = constant * z * z - (2.0 * p - 1.0) * z / d - 2.5;
  auto outside = [&](const double rho) {
    const double square = rho * rho;
    const double variance = square * square + square * quadratic + constant;
    return std::fabs(r - rho) > crit * std::sqrt(std::max(variance, 0.0) / n);
  };
  NumericVector limits(2);
  for (int side = 0; side < 2; ++side) {
    double far = side == 0 ? -1.0 : 1.0;
    double near = r;
    if (outside(far)) {
      while (std::fabs(far - near) > 1e-14) {
        const double middle = 0.5 * (far + near);
        if (middle == far || middle == near) break;
        (outside(middle) ? far : near) = middle;
      }
      far = 0.5 * (far + near);
    }
    limits[side] = far;
  }
  return limits;
}

// [[Rcpp::export]]
double matrixCorr_polyserial_mle_cpp(NumericVector x, IntegerVector y) {
  PolyserialPrepared prep;
  if (!polyserial_prepare_xy(x, y, false, prep)) return NA_REAL;
  return polyserial_fit_full_mle(prep.x, prep.y);
}

// [[Rcpp::export]]
double matrixCorr_polyserial_negloglik_cpp(NumericVector z, IntegerVector y,
                                           NumericVector pars, double maxcor = 0.9999) {
  const int n = z.size();
  const int ncat = pars.size();
  if (n != y.size() || ncat < 2) return NA_REAL;

  std::vector<double> z_std(n);
  std::vector<int> y_int(n);
  for (int i = 0; i < n; ++i) {
    z_std[i] = z[i];
    y_int[i] = y[i];
  }

  return polyserial_negloglik_core(z_std, y_int, polyserial_log_density(z_std),
                                   REAL(pars), ncat, maxcor);
}

namespace {

constexpr double kLatentMaxcor = 0.9999;

double latent_safe_step(const std::vector<double>& theta,
                        int idx,
                        const std::function<double(const std::vector<double>&)>& fn) {
  double h = std::pow(std::numeric_limits<double>::epsilon(), 0.25) *
    std::max(1.0, std::abs(theta[static_cast<std::size_t>(idx)]));
  for (int it = 0; it < 12; ++it) {
    std::vector<double> tp = theta;
    std::vector<double> tm = theta;
    tp[static_cast<std::size_t>(idx)] += h;
    tm[static_cast<std::size_t>(idx)] -= h;
    const double fp = fn(tp);
    const double fm = fn(tm);
    if (std::isfinite(fp) && std::isfinite(fm)) return h;
    h *= 0.5;
  }
  return NA_REAL;
}

arma::mat latent_numeric_hessian(const std::vector<double>& theta,
                                 const std::function<double(const std::vector<double>&)>& fn) {
  const int p = static_cast<int>(theta.size());
  arma::mat H(p, p, arma::fill::zeros);
  const double f0 = fn(theta);
  if (!std::isfinite(f0)) {
    H.fill(NA_REAL);
    return H;
  }

  std::vector<double> step(static_cast<std::size_t>(p), NA_REAL);
  for (int i = 0; i < p; ++i) {
    step[static_cast<std::size_t>(i)] = latent_safe_step(theta, i, fn);
    if (!std::isfinite(step[static_cast<std::size_t>(i)])) {
      H.fill(NA_REAL);
      return H;
    }
  }

  for (int i = 0; i < p; ++i) {
    const double hi = step[static_cast<std::size_t>(i)];
    std::vector<double> tp = theta;
    std::vector<double> tm = theta;
    tp[static_cast<std::size_t>(i)] += hi;
    tm[static_cast<std::size_t>(i)] -= hi;
    const double fp = fn(tp);
    const double fm = fn(tm);
    if (!std::isfinite(fp) || !std::isfinite(fm)) {
      H.fill(NA_REAL);
      return H;
    }
    H(i, i) = (fp - 2.0 * f0 + fm) / (hi * hi);

    for (int j = i + 1; j < p; ++j) {
      const double hj = step[static_cast<std::size_t>(j)];
      std::vector<double> tpp = theta;
      std::vector<double> tpm = theta;
      std::vector<double> tmp = theta;
      std::vector<double> tmm = theta;
      tpp[static_cast<std::size_t>(i)] += hi;
      tpp[static_cast<std::size_t>(j)] += hj;
      tpm[static_cast<std::size_t>(i)] += hi;
      tpm[static_cast<std::size_t>(j)] -= hj;
      tmp[static_cast<std::size_t>(i)] -= hi;
      tmp[static_cast<std::size_t>(j)] += hj;
      tmm[static_cast<std::size_t>(i)] -= hi;
      tmm[static_cast<std::size_t>(j)] -= hj;
      const double fpp = fn(tpp);
      const double fpm = fn(tpm);
      const double fmp = fn(tmp);
      const double fmm = fn(tmm);
      if (!std::isfinite(fpp) || !std::isfinite(fpm) ||
          !std::isfinite(fmp) || !std::isfinite(fmm)) {
        H.fill(NA_REAL);
        return H;
      }
      const double hij = (fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
      H(i, j) = hij;
      H(j, i) = hij;
    }
  }

  return 0.5 * (H + H.t());
}

List latent_wald_result(double estimate,
                        double se,
                        int n_obs,
                        double conf_level,
                        const std::string& ci_method,
                        const std::string& inference_method,
                        double nll) {
  double statistic = NA_REAL;
  double p_value = NA_REAL;
  double lwr = NA_REAL;
  double upr = NA_REAL;

  if (std::isfinite(estimate) && std::isfinite(se) && se > 0.0) {
    statistic = estimate / se;
    p_value = 2.0 * R::pnorm5(std::abs(statistic), 0.0, 1.0, false, false);
    const double zcrit = R::qnorm5(0.5 * (1.0 + conf_level), 0.0, 1.0, true, false);
    lwr = std::max(-1.0, estimate - zcrit * se);
    upr = std::min(1.0, estimate + zcrit * se);
  }

  return List::create(
    _["estimate"] = estimate,
    _["se"] = se,
    _["statistic"] = statistic,
    _["parameter"] = NA_REAL,
    _["p_value"] = p_value,
    _["lwr"] = lwr,
    _["upr"] = upr,
    _["n_obs"] = n_obs,
    _["conf.level"] = conf_level,
    _["ci.method"] = ci_method,
    _["inference.method"] = inference_method,
    _["nll"] = nll
  );
}

// Near a Frechet bound, start with the overlap at perfect correlation.
// Difference the small discordant masses separately to preserve rare cells.
double ordinal_mass(const PolyWorkspace& w, int i, int j, double r) {
  const double a = i ? w.rc[i-1] : R_NegInf;
  const double b = i+1 < w.nr ? w.rc[i] : R_PosInf;
  double c = j ? w.cc[j-1] : R_NegInf;
  double d = j+1 < w.nc ? w.cc[j] : R_PosInf;
  if (r < 0) { std::swap(c,d); c = -c; d = -d; }
  const double angle = std::acos(std::abs(r));
  auto gap = [&](double x, double y) {
    return std::isfinite(x) && std::isfinite(y) ? discordance(angle, x, y) : 0.0;
  };
  const double overlap = Phi(std::min(b,d)) - Phi(std::max(a,c));
  return std::max(0.0, overlap) + gap(a,d) + gap(b,c) - gap(a,c) - gap(b,d);
}

// Two-stage influence function. Each corner density contributes to the
// rho derivatives of four rectangles, with alternating signs.
double ordinal_se(PolyWorkspace& w, double r, double n) {
  const int nr = w.nr, nc = w.nc;
  const double sd = std::sqrt((1-r)*(1+r));
  std::vector<double> score(w.prob.size(), 0.0);
  for (int i = 0; i < nr-1; ++i) {
    for (int j = 0; j < nc-1; ++j) {
      const int k = i*nc+j;
      const double d = phi(w.rc[i]) * phi((w.cc[j]-r*w.rc[i])/sd) / sd;
      score[k] += d;
      score[k+1] -= d;
      score[k+nc] -= d;
      score[k+nc+1] += d;
    }
  }
  double info = 0;
  for (size_t k = 0; k < score.size(); ++k) {
    if (w.prob[k] <= 0) {
      if (std::abs(score[k]) > 1e-12) return NA_REAL;
      score[k] = 0;
      continue;
    }
    const double d = score[k];
    score[k] /= w.prob[k];
    info += d * score[k];
  }
  if (!(info > 0)) return NA_REAL;

  // Project the score onto each estimated marginal quantile influence.
  // The marginal density cancels, leaving conditional category masses.
  auto adjustment = [&](const std::vector<double>& cuts, const std::vector<double>& other,
                        int stride, int step) {
    std::vector<double> adj(cuts.size()+1, 0.0);
    double center = 0;
    for (int i = static_cast<int>(cuts.size())-1; i >= 0; --i) {
      double weight = 0, lo = R_NegInf;
      for (size_t j = 0; j <= other.size(); ++j) {
        const double hi = j == other.size() ? R_PosInf : (other[j]-r*cuts[i])/sd;
        const double mass = lo > 0 ? Phi(-lo)-Phi(-hi) : Phi(hi)-Phi(lo);
        const size_t k = i*stride+j*step;
        weight += (score[k]-score[k+stride])*mass;
        lo = hi;
      }
      adj[i] = adj[i+1]+weight;
      center += weight*Phi(cuts[i]);
    }
    for (double& x : adj) x -= center;
    return adj;
  };
  const auto rows = adjustment(w.rc, w.cc, nc, 1);
  const auto cols = adjustment(w.cc, w.rc, 1, nc);
  double variance = 0;
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nc; ++j) {
      const int k = i*nc+j;
      const double influence = (score[k]-rows[i]-cols[j])/info;
      variance += w.prob[k]*influence*influence;
    }
  }
  return variance > 0 && std::isfinite(variance) ? std::sqrt(variance/n) : NA_REAL;
}

List ordinal_inference(const NumericMatrix& tab, double correct, double conf_level,
                       bool tetra) {
  const double r = tetra ? matrixCorr_tetrachoric_mle_cpp(tab, correct)
                         : matrixCorr_polychoric_mle_cpp(tab, correct);
  const double n = sum(tab);
  double se = NA_REAL, nll = NA_REAL;
  if (std::abs(r) < 1 && n > 0) {
    NumericMatrix counts = drop_zero_margins(tab);
    const double total = normalize_counts(counts, correct);
    std::vector<double> rc, cc;
    cutpoints_from_table(counts, rc, cc);
    PolyWorkspace w;
    w.reset(rc, cc);
    // A binary table is saturated. Its fitted masses are available exactly.
    const bool binary = w.nr == 2 && w.nc == 2;
    if (!binary) poly_prob_from_thresholds(r, w);
    nll = 0;
    for (int i = 0; i < w.nr; ++i) {
      for (int j = 0; j < w.nc; ++j) {
        double& p = w.prob[i*w.nc+j];
        if (binary) p = counts(i,j);
        else if (p < 1e-7 || std::abs(r) > 0.95) p = ordinal_mass(w, i, j, r);
        if (counts(i,j) > 0) nll -= total*counts(i,j)*std::log(p);
      }
    }
    se = ordinal_se(w, r, n);
  }
  const std::string name = tetra ? "tetrachoric" : "polychoric";
  const int n_obs = n >= 0 && n <= INT_MAX ? static_cast<int>(n) : NA_INTEGER;
  return latent_wald_result(r, se, n_obs, conf_level,
                            "wald_information_"+name, "wald_z_"+name, nll);
}

List polyserial_inference_impl(const NumericVector& x,
                               const IntegerVector& y,
                               double conf_level) {
  PolyserialPrepared prep;
  if (!polyserial_prepare_xy(x, y, false, prep)) {
    return latent_wald_result(NA_REAL, NA_REAL,
                              0, conf_level,
                              "wald_information_polyserial",
                              "wald_z_polyserial",
                              NA_REAL);
  }

  PolyserialFitDetails fit;
  if (!polyserial_fit_full_details(prep.x, prep.y, fit, kLatentMaxcor)) {
    return latent_wald_result(NA_REAL, NA_REAL,
                              static_cast<int>(prep.x.size()), conf_level,
                              "wald_information_polyserial",
                              "wald_z_polyserial",
                              NA_REAL);
  }

  const std::vector<double> log_density = polyserial_log_density(fit.z);
  auto fn = [&](const std::vector<double>& par) {
    // Reject steps across the cap so latent_safe_step can shrink the stencil.
    if (std::abs(par[0]) >= kLatentMaxcor) return R_PosInf;
    return polyserial_negloglik_core(fit.z, fit.y, log_density, par.data(), fit.ncat, kLatentMaxcor);
  };
  arma::mat H;
  if (std::abs(fit.estimate) < kLatentMaxcor) H = latent_numeric_hessian(fit.par, fn);
  double se = NA_REAL;
  arma::mat cov;
  if (H.n_rows && H.is_finite() && arma::inv_sympd(cov, H) && cov(0,0) > 0) {
    // For a Gaussian predictor, Var(log sample SD) is approximately 1/(2n).
    const double r = fit.estimate;
    se = std::hypot(std::sqrt(cov(0,0)), r*(1-r*r)/std::sqrt(2.0*fit.n_obs));
  }
  return latent_wald_result(fit.estimate, se, fit.n_obs, conf_level,
                            "wald_information_polyserial",
                            "wald_z_polyserial",
                            fit.fmin);
}

} // namespace

// [[Rcpp::export]]
List matrixCorr_tetrachoric_inference_cpp(NumericMatrix tab,
                                          double correct = 0.5,
                                          double conf_level = 0.95) {
  return ordinal_inference(tab, correct, conf_level, true);
}

// [[Rcpp::export]]
List matrixCorr_polychoric_inference_cpp(NumericMatrix tab,
                                         double correct = 0.5,
                                         double conf_level = 0.95) {
  return ordinal_inference(tab, correct, conf_level, false);
}

// [[Rcpp::export]]
List matrixCorr_polyserial_inference_cpp(NumericVector x,
                                         IntegerVector y,
                                         double conf_level = 0.95) {
  return polyserial_inference_impl(x, y, conf_level);
}

// [[Rcpp::export]]
double matrixCorr_polydi_mle_cpp(NumericMatrix tab, double correct = 0.5) {
  const int R = tab.nrow(), C = tab.ncol();
  if (R < 2 || C != 2) return NA_REAL;
  return matrixCorr_polychoric_mle_cpp(tab, correct);
}
