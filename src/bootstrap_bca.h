// Bootstrap percentile and bias corrected and accelerated (BCa) intervals.
//
// The interval code knows nothing about the estimator. It takes the estimate,
// its bootstrap replicates and its jackknife values with one unit removed at a
// time, and follows the conventions of Davison and Hinkley (1997, Section 5.3)
// that boot::bca.ci() and boot::norm.inter() implement.
//  * Replicates that are not finite are dropped and counted.
//  * z0 = qnorm(#{t* < t} / B), with ties not counted.
//  * a = sum(d^3) / (6 sum(d^2)^1.5), d_i = mean(t_(-.)) - t_(-i), so the
//    jackknife values are centred on their mean (Efron and Tibshirani, 1993).
//  * Quantiles interpolate the order statistics at (B + 1) alpha on the normal
//    scale.
// Nothing here calls the R API, so it can run inside OpenMP workers.
#ifndef MATRIXCORR_BOOTSTRAP_BCA_H
#define MATRIXCORR_BOOTSTRAP_BCA_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace matrixCorr_detail {
namespace bca {

// Reasons an interval is not available. The R side maps them to text.
enum Status : int {
  kOk = 0,
  kTooFewReplicates = 1,    // fewer than two finite bootstrap replicates
  kDegenerateBootstrap = 2, // all finite replicates are equal
  kBiasUndefined = 3,       // no replicate below the estimate, or none above
  kJackknifeFailed = 4,     // a jackknife value is not finite
  kJackknifeDegenerate = 5, // all jackknife values are equal
  kAdjustmentSingular = 6,  // 1 - a (z0 + z) is not positive for one limit
  kResolution = 7,          // adjusted level beyond the bootstrap order statistics
  kReversed = 8,            // lower limit above upper limit
  kEstimateUndefined = 9    // the estimate itself is not finite
};

struct Interval {
  double lower = std::numeric_limits<double>::quiet_NaN();
  double upper = std::numeric_limits<double>::quiet_NaN();
  double bias_correction = std::numeric_limits<double>::quiet_NaN();
  double acceleration = std::numeric_limits<double>::quiet_NaN();
  double level_lower = std::numeric_limits<double>::quiet_NaN();
  double level_upper = std::numeric_limits<double>::quiet_NaN();
  int n_valid = 0;
  int status = kOk;
};

inline double norm_cdf(const double z) {
  return 0.5 * std::erfc(-z / std::sqrt(2.0));
}

// Wichura (1988), algorithm AS 241, as used by R's qnorm().
inline double norm_quantile(const double p) {
  if (!(p > 0.0 && p < 1.0)) {
    if (p == 0.0) return -std::numeric_limits<double>::infinity();
    if (p == 1.0) return std::numeric_limits<double>::infinity();
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double q = p - 0.5;
  if (std::fabs(q) <= 0.425) {
    const double r = 0.180625 - q * q;
    return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r +
      67265.770927008700853) * r + 45921.953931549871457) * r +
      13731.693765509461125) * r + 1971.5909503065514427) * r +
      133.14166789178437745) * r + 3.387132872796366608) /
      (((((((r * 5226.495278852545925 + 28729.085735721942674) * r +
      39307.89580009271061) * r + 21213.794301586595867) * r +
      5394.1960214247511077) * r + 687.1870074920579083) * r +
      42.313330701600911252) * r + 1.0);
  }
  double r = q < 0.0 ? p : 1.0 - p;
  r = std::sqrt(-std::log(r));
  double value;
  if (r <= 5.0) {
    r -= 1.6;
    value = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r +
      0.24178072517745061177) * r + 1.27045825245236838258) * r +
      3.64784832476320460504) * r + 5.7694972214606914055) * r +
      4.6303378461565452959) * r + 1.42343711074968357734) /
      (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r +
      0.0151986665636164571966) * r + 0.14810397642748007459) * r +
      0.68976733498510000455) * r + 1.6763848301838038494) * r +
      2.05319162663775882187) * r + 1.0);
  } else {
    r -= 5.0;
    value = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r +
      0.0012426609473880784386) * r + 0.026532189526576123093) * r +
      0.29656057182850489123) * r + 1.7848265399172913358) * r +
      5.4637849111641143699) * r + 6.6579046435011037772) /
      (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r +
      1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r +
      0.0148753612908506148525) * r + 0.13692988092273580531) * r +
      0.59983220655588793769) * r + 1.0);
  }
  return q < 0.0 ? -value : value;
}

inline std::uint64_t splitmix64(std::uint64_t x) {
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}

// Uniform integers in [0, n) from the raw engine output. Rejection removes
// the modulo bias, and the result does not depend on the standard library,
// unlike std::uniform_int_distribution.
class IndexSampler {
public:
  explicit IndexSampler(const std::uint64_t seed) : engine_(splitmix64(seed)) {}
  std::uint64_t operator()(const std::uint64_t n) {
    const std::uint64_t limit = (0 - n) % n;  // 2^64 mod n
    std::uint64_t draw;
    do {
      draw = engine_();
    } while (draw < limit);
    return draw % n;
  }
private:
  std::mt19937_64 engine_;
};

// Order statistic interpolation of boot::norm.inter() for one level. `sorted`
// holds the finite replicates in increasing order. Levels whose rank falls
// outside [1, B] cannot be resolved by B replicates and give NaN.
inline double normal_scale_quantile(const std::vector<double>& sorted, const double level) {
  const double count = static_cast<double>(sorted.size());
  const double rank = (count + 1.0) * level;
  if (!(rank >= 1.0 && rank <= count)) return std::numeric_limits<double>::quiet_NaN();
  const double whole = std::trunc(rank);
  const std::size_t k = static_cast<std::size_t>(whole);
  if (whole == rank) return sorted[k - 1u];
  const double below = norm_quantile(whole / (count + 1.0));
  const double above = norm_quantile((whole + 1.0) / (count + 1.0));
  const double lower = sorted[k - 1u];
  const double upper = sorted[k];
  return lower + (norm_quantile(level) - below) / (above - below) * (upper - lower);
}

// Drops replicates that are not finite and sorts the rest in place. Returns false when
// fewer than two remain or all are equal, after setting the status.
inline bool prepare_replicates(std::vector<double>& replicates, Interval& out) {
  replicates.erase(std::remove_if(replicates.begin(), replicates.end(),
                                  [](const double v) { return !std::isfinite(v); }),
                   replicates.end());
  out.n_valid = static_cast<int>(replicates.size());
  if (replicates.size() < 2u) {
    out.status = kTooFewReplicates;
    return false;
  }
  std::sort(replicates.begin(), replicates.end());
  if (replicates.front() == replicates.back()) {
    out.status = kDegenerateBootstrap;
    return false;
  }
  return true;
}

inline void finish(Interval& out, const std::vector<double>& sorted,
                   const double level_lower, const double level_upper) {
  out.level_lower = level_lower;
  out.level_upper = level_upper;
  const double lower = normal_scale_quantile(sorted, level_lower);
  const double upper = normal_scale_quantile(sorted, level_upper);
  if (!std::isfinite(lower) || !std::isfinite(upper)) {
    out.status = kResolution;
    return;
  }
  if (lower > upper) {
    out.status = kReversed;
    return;
  }
  out.lower = lower;
  out.upper = upper;
}

// Percentile interval. `replicates` is reordered.
inline Interval percentile_interval(std::vector<double>& replicates, const double conf_level) {
  Interval out;
  if (!prepare_replicates(replicates, out)) return out;
  const double tail = (1.0 - conf_level) / 2.0;
  finish(out, replicates, tail, 1.0 - tail);
  return out;
}

// BCa interval. `replicates` is reordered. The jackknife values must all be
// finite: an incomplete jackknife does not define the acceleration.
inline Interval bca_interval(const double estimate, std::vector<double>& replicates,
                             const std::vector<double>& jackknife, const double conf_level) {
  Interval out;
  if (!std::isfinite(estimate)) {
    out.status = kEstimateUndefined;
    return out;
  }
  if (!prepare_replicates(replicates, out)) return out;

  const auto below = std::lower_bound(replicates.begin(), replicates.end(), estimate);
  const double share = static_cast<double>(below - replicates.begin()) /
    static_cast<double>(replicates.size());
  out.bias_correction = norm_quantile(share);
  if (!std::isfinite(out.bias_correction)) {
    out.status = kBiasUndefined;
    return out;
  }

  double mean = 0.0;
  for (const double value : jackknife) {
    if (!std::isfinite(value)) {
      out.status = kJackknifeFailed;
      return out;
    }
    mean += value;
  }
  if (jackknife.size() < 2u) {
    out.status = kJackknifeFailed;
    return out;
  }
  // Equal values have no spread, although their computed mean can differ from
  // them in the last bit.
  const auto range = std::minmax_element(jackknife.begin(), jackknife.end());
  if (*range.first == *range.second) {
    out.status = kJackknifeDegenerate;
    return out;
  }
  mean /= static_cast<double>(jackknife.size());
  double squares = 0.0, cubes = 0.0;
  for (const double value : jackknife) {
    const double d = mean - value;
    squares += d * d;
    cubes += d * d * d;
  }
  if (!(squares > 0.0)) {
    out.status = kJackknifeDegenerate;
    return out;
  }
  out.acceleration = cubes / (6.0 * std::pow(squares, 1.5));

  const double tail = (1.0 - conf_level) / 2.0;
  const double z0 = out.bias_correction;
  double levels[2];
  const double critical[2] = {norm_quantile(tail), norm_quantile(1.0 - tail)};
  for (int side = 0; side < 2; ++side) {
    const double shifted = z0 + critical[side];
    const double denominator = 1.0 - out.acceleration * shifted;
    if (!(denominator > 0.0)) {
      out.status = kAdjustmentSingular;
      return out;
    }
    levels[side] = norm_cdf(z0 + shifted / denominator);
  }
  finish(out, replicates, levels[0], levels[1]);
  return out;
}

}  // namespace bca
}  // namespace matrixCorr_detail

#endif  // MATRIXCORR_BOOTSTRAP_BCA_H
