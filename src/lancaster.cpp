// Pairwise Lancaster estimates and inference (Holzmann & Klar, 2025).
#include "matrixCorr_detail.h"
#include "correlation_math.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <random>
#include <vector>

namespace {
using Values = std::vector<double>;
using Pair = std::pair<int, int>;

// Include half ranks for bootstrap ties. Reflect the lower tail exactly so
// equal absolute scores remain equal when their squares are correlated.
Values normal_scores(int n) {
  Values table(2 * static_cast<size_t>(n) + 1);
  for (size_t k = 2; k <= static_cast<size_t>(n) + 1; ++k) {
    double z = R::qnorm(0.5 * k / (n + 1.0), 0, 1, true, false);
    table[k] = z;
    table[table.size() + 1 - k] = -z;
  }
  return table;
}

Values rank_transform(const Values& raw, const Values& table) {
  Values scores(raw.size());
  // The radix sort returns average ranks. Twice the average rank of a tie group
  // is its first plus its last position, which indexes the table.
  if (raw.size() >= 512 &&
      matrixCorr_detail::ranking::rank_vector_radix(raw.data(), scores.data(), raw.size())) {
    for (double& r : scores) r = table[static_cast<size_t>(2 * r)];
    return scores;
  }
  std::vector<size_t> order(raw.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&](size_t a, size_t b) { return raw[a] < raw[b]; });
  for (size_t i = 0; i < order.size();) {
    size_t end = i + 1;
    while (end < order.size() && raw[order[end]] == raw[order[i]]) ++end;
    const double z = table[i + 1 + end];
    for (; i < end; ++i) scores[order[i]] = z;
  }
  return scores;
}

// Tie group of each finite value of a column, numbered in increasing order. In
// any selection of rows, bootstrap samples included, the normal scores follow
// from the number of selected rows in each group, so one sort serves them all.
struct TieGroups {
  std::vector<int> group;
  int levels = 0;

  void prepare(const double* raw, int n) {
    std::vector<int> order;
    order.reserve(n);
    for (int i = 0; i < n; ++i) if (std::isfinite(raw[i])) order.push_back(i);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return raw[a] < raw[b]; });
    group.assign(n, -1);
    for (size_t i = 0; i < order.size(); ++i) {
      if (i == 0 || raw[order[i]] != raw[order[i - 1]]) ++levels;
      group[order[i]] = levels - 1;
    }
  }

  // The last two arguments are working space.
  void scores(const std::vector<int>& rows, const Values& table, Values& out,
              std::vector<int>& count, Values& score) const {
    count.assign(levels, 0);
    score.resize(levels);
    for (const int row : rows) ++count[group[row]];
    size_t below = 0;
    for (int g = 0; g < levels; ++g) {
      if (count[g] == 0) continue;
      const size_t end = below + count[g];
      score[g] = table[below + 1 + end];
      below = end;
    }
    out.resize(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) out[i] = score[group[rows[i]]];
  }
};

// A column with its tie groups, which only the rank method fills.
struct Column {
  const double* raw;
  TieGroups ties;
};

// Shifting before summation protects tightly clustered observations. Binary
// rescaling protects the subtraction when the data span the double range.
bool center_and_normalize(Values& values) {
  double low = values.front(), high = values.front();
#ifdef _OPENMP
#pragma omp simd reduction(min:low) reduction(max:high)
#endif
  for (size_t i = 0; i < values.size(); ++i) {
    low = values[i] < low ? values[i] : low;
    high = values[i] > high ? values[i] : high;
  }
  if (low == high) return false;
  const int exponent = std::ilogb(std::max(std::abs(low), std::abs(high)));
  // Scaling by a power of two is exact, so multiplying by a representable
  // factor gives the same values as scalbn without a library call per value.
  const bool direct = exponent > -1000 && exponent < 1000;
  const double factor = direct ? std::ldexp(1.0, -exponent) : 0.0;
  auto scale = [&](double x) { return direct ? x * factor : std::scalbn(x, -exponent); };
  const double origin = scale(values.front());
  long double sum = 0;
  for (double& x : values) {
    x = scale(x) - origin;
    sum += x;
  }
  const long double mean = sum / values.size();
  long double ss = 0;
  for (double& x : values) {
    x = static_cast<double>(x - mean);
    ss += static_cast<long double>(x) * x;
  }
  const double norm = std::sqrt(static_cast<double>(ss));
  for (double& x : values) x /= norm;
  return true;
}

struct Scores {
  Values linear, quadratic;
  Values group_score;      // working space of select_scores()
  std::vector<int> count;
  bool valid = false;
};

// Turn scores.linear from raw values or normal scores into both components.
void finish_scores(Scores& scores, bool rank_based) {
  // For tied ranks the normal scores can have nonzero mean. Their squares
  // must be taken before centering; moment scores must be centered first.
  scores.valid = false;
  if (rank_based) scores.quadratic = scores.linear;
  if (!center_and_normalize(scores.linear)) return;
  if (!rank_based) scores.quadratic = scores.linear;
  for (double& x : scores.quadratic) x *= x;
  scores.valid = center_and_normalize(scores.quadratic);
}

Scores make_scores(const Values& raw, const Values& quantiles) {
  Scores scores;
  if (raw.size() < 3) return scores;
  const bool rank_based = !quantiles.empty();
  scores.linear = rank_based ? rank_transform(raw, quantiles) : raw;
  finish_scores(scores, rank_based);
  return scores;
}

// Component scores of the selected rows. The vectors in out keep their memory.
void select_scores(const Column& column, const std::vector<int>& rows,
                   const Values& quantiles, Scores& out) {
  const bool rank_based = !quantiles.empty();
  if (rank_based) {
    column.ties.scores(rows, quantiles, out.linear, out.count, out.group_score);
  } else {
    out.linear.resize(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) out.linear[i] = column.raw[rows[i]];
  }
  finish_scores(out, rank_based);
}

struct Components {
  double first, second;
  double estimate() const { return std::max(std::abs(first), std::abs(second)); }
};

Components components(const Scores& a, const Scores& b, const std::vector<int>* perm = nullptr) {
  long double first = 0, second = 0;
  for (size_t i = 0; i < a.linear.size(); ++i) {
    const size_t k = perm ? (*perm)[i] : i;
    first += static_cast<long double>(a.linear[i]) * b.linear[k];
    second += static_cast<long double>(a.quadratic[i]) * b.quadratic[k];
  }
  return {matrixCorr::correlation_math::clamp_corr_na(first),
          matrixCorr::correlation_math::clamp_corr_na(second)};
}

// The components of x with two partners. Each long double sum waits for its own
// last addition, so four sums take little longer than two. Every sum keeps the
// order of components().
void components_two(const Scores& x, const Scores& y, const Scores& z, Components out[2]) {
  long double y1 = 0, y2 = 0, z1 = 0, z2 = 0;
  for (size_t i = 0; i < x.linear.size(); ++i) {
    y1 += static_cast<long double>(x.linear[i]) * y.linear[i];
    y2 += static_cast<long double>(x.quadratic[i]) * y.quadratic[i];
    z1 += static_cast<long double>(x.linear[i]) * z.linear[i];
    z2 += static_cast<long double>(x.quadratic[i]) * z.quadratic[i];
  }
  using matrixCorr::correlation_math::clamp_corr_na;
  out[0] = {clamp_corr_na(y1), clamp_corr_na(y2)};
  out[1] = {clamp_corr_na(z1), clamp_corr_na(z2)};
}

std::mt19937 pair_rng(int seed, int j, int k, int stream) {
  std::seed_seq sequence{seed, j, k, stream};
  return std::mt19937(sequence);
}

struct Interval {
  double lower = NA_REAL, upper = NA_REAL;
  int count = 0;
};

// Lemma 1: P(max(U,V) <= q) is the bivariate normal CDF at (q,q).
// Evaluate the complementary probability in the lower tails for precision.
double max_normal_quantile(double sx, double sy, double rho, double critical,
                           double tail) {
  const double scale = std::max(sx, sy);
  double low = scale * critical;
  if (std::min(sx, sy) == 0 || rho >= 1) return low;
  double high = scale * (critical + 2);
  for (int i = 0; i < 45; ++i) {
    const double q = 0.5 * (low + high);
    const double x = -q / sx, y = -q / sy;
    const double upper = matrixCorr_detail::norm1::Phi(x) +
      matrixCorr_detail::norm1::Phi(y) - matrixCorr_detail::bvn_fast::Phi2(x, y, rho);
    if (upper > tail) low = q;
    else high = q;
  }
  return high;
}

Interval bootstrap_ci(const Column& x, const Column& y, const std::vector<int>& shared,
                      const Values& quantiles, Components obs, int draws, double critical, double tail,
                      bool conservative, std::mt19937 rng) {
  Interval ci;
  const bool first = std::abs(obs.first) >= std::abs(obs.second);
  std::uniform_int_distribution<int> sample(0, static_cast<int>(shared.size()) - 1);
  std::vector<int> rows(shared.size());
  Scores a, c;
  double mean1 = 0, mean2 = 0, ss1 = 0, ss2 = 0, cross = 0;
  for (int b = 0; b < draws; ++b) {
    for (int& row : rows) row = shared[sample(rng)];
    select_scores(x, rows, quantiles, a);
    select_scores(y, rows, quantiles, c);
    if (!a.valid || !c.valid) continue;
    const Components replicate = components(a, c);
    const double d1 = replicate.first - mean1, d2 = replicate.second - mean2;
    ++ci.count;
    mean1 += d1 / ci.count;
    mean2 += d2 / ci.count;
    ss1 += d1 * (replicate.first - mean1);
    ss2 += d2 * (replicate.second - mean2);
    cross += d1 * (replicate.second - mean2);
  }
  if (ci.count >= 2) {
    const double sx = std::sqrt(ss1 / (ci.count - 1));
    const double sy = std::sqrt(ss2 / (ci.count - 1));
    const double width = critical * (first ? sx : sy);
    double left = width;
    if (conservative) {
      double rho = sx > 0 && sy > 0 ? cross / std::sqrt(ss1 * ss2) : 0;
      if (obs.first * obs.second < 0) rho = -rho;
      left = max_normal_quantile(sx, sy, rho, critical, tail);
    }
    ci.lower = std::max(0.0, obs.estimate() - left);
    ci.upper = std::min(1.0, obs.estimate() + width);
  }
  return ci;
}

double permutation_p(const Scores& x, const Scores& y, double observed,
                     int draws, std::mt19937 rng) {
  std::vector<int> perm(x.linear.size());
  std::iota(perm.begin(), perm.end(), 0);
  int exceed = 0;
  const double cutoff = observed - 32 * std::numeric_limits<double>::epsilon();
  for (int b = 0; b < draws; ++b) {
    std::shuffle(perm.begin(), perm.end(), rng);
    if (components(x, y, &perm).estimate() >= cutoff) ++exceed;
  }
  return (exceed + 1.0) / (draws + 1.0);
}
} // namespace

// [[Rcpp::export]]
Rcpp::List lancaster_matrix_cpp(Rcpp::NumericMatrix X, bool rank_based, bool ci,
                                bool p_value, double conf_level, int n_boot,
                                int n_perm, int seed, int n_threads, bool conservative) {
  const int n = X.nrow(), p = X.ncol();
  const double critical = ci ? R::qnorm((1 - conf_level) / 2, 0, 1, false, false) : 0;
  auto matrix = [p](bool needed) {
    Rcpp::NumericMatrix out(needed ? p : 0, needed ? p : 0);
    std::fill(out.begin(), out.end(), NA_REAL);
    return out;
  };
  auto est = matrix(true), first = matrix(true), second = matrix(true);
  auto lower = matrix(ci), upper = matrix(ci), prob = matrix(p_value);
  Rcpp::IntegerMatrix count(p, p), successes(ci ? p : 0, ci ? p : 0);
  const double* data = REAL(X);
  auto column = [&](int j) { return data + static_cast<size_t>(n) * j; };

  std::vector<bool> complete(p);
  for (int j = 0; j < p; ++j) {
    complete[j] = std::all_of(column(j), column(j) + n,
                             [](double x) { return std::isfinite(x); });
  }
  std::vector<Column> columns(p);
  const bool select_rows = ci || std::find(complete.begin(), complete.end(), false) != complete.end();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads > 1)
#endif
  for (int j = 0; j < p; ++j) {
    columns[j].raw = column(j);
    if (rank_based && select_rows) columns[j].ties.prepare(column(j), n);
  }

  std::map<int, std::vector<Pair>> groups;
  for (int j = 0; j < p; ++j) {
    for (int k = j; k < p; ++k) {
      int size = n;
      if (!complete[j] || !complete[k]) {
        size = 0;
        for (int i = 0; i < n; ++i)
          size += std::isfinite(column(j)[i]) && std::isfinite(column(k)[i]);
      }
      count(j,k) = count(k,j) = size;
      if (size >= 3) groups[size].emplace_back(j,k);
    }
  }

  // Group by pair count so quantiles are computed once on the main thread
  // and only one table is live. Complete columns also share their transforms.
  for (const auto& group : groups) {
    Rcpp::checkUserInterrupt();
    const int size = group.first;
    const Values quantiles = rank_based ? normal_scores(size) : Values{};
    std::vector<Scores> cached(p);
    if (size == n) {
      for (int j = 0; j < p; ++j)
        if (complete[j]) cached[j] = make_scores(Values(column(j), column(j) + n), quantiles);
    }
    const auto& pairs = group.second;
    auto run_pair = [&](std::ptrdiff_t t, const Components* known) {
      const auto [j,k] = pairs[t];
      std::vector<int> shared;
      if (size != n || (ci && j != k)) {
        shared.reserve(size);
        for (int i = 0; i < n; ++i)
          if (std::isfinite(column(j)[i]) && std::isfinite(column(k)[i])) shared.push_back(i);
      }
      Scores a, b;
      if (size != n) {
        select_scores(columns[j], shared, quantiles, a);
        select_scores(columns[k], shared, quantiles, b);
      }
      const Scores& sx = size == n ? cached[j] : a;
      const Scores& sy = size == n ? cached[k] : b;
      if (!sx.valid || !sy.valid) return;
      const Components obs = j == k ? Components{1, 1} : known ? *known : components(sx, sy);
      est(j,k) = est(k,j) = obs.estimate();
      first(j,k) = first(k,j) = obs.first;
      second(j,k) = second(k,j) = obs.second;
      if (j == k) {
        if (ci) lower(j,j) = upper(j,j) = 1;
        return;
      }
      if (ci) {
        const auto interval = bootstrap_ci(columns[j], columns[k], shared, quantiles, obs, n_boot, critical,
                                           (1 - conf_level) / 2, conservative, pair_rng(seed, j, k, 1));
        lower(j,k) = lower(k,j) = interval.lower;
        upper(j,k) = upper(k,j) = interval.upper;
        successes(j,k) = successes(k,j) = interval.count;
      }
      if (p_value) prob(j,k) = prob(k,j) = permutation_p(
        sx, sy, obs.estimate(), n_perm, pair_rng(seed, j, k, 2));
    };

    // Neighbouring pairs mostly share their first column.
    const std::ptrdiff_t n_pairs = static_cast<std::ptrdiff_t>(pairs.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_threads) if(n_threads > 1)
#endif
    for (std::ptrdiff_t t = 0; t < n_pairs; t += 2) {
      Components both[2];
      bool known = false;
      if (size == n && t + 1 < n_pairs && pairs[t].first == pairs[t + 1].first) {
        const Scores& x = cached[pairs[t].first];
        const Scores& y = cached[pairs[t].second];
        const Scores& z = cached[pairs[t + 1].second];
        known = x.valid && y.valid && z.valid;
        if (known) components_two(x, y, z, both);
      }
      run_pair(t, known ? &both[0] : nullptr);
      if (t + 1 < n_pairs) run_pair(t + 1, known ? &both[1] : nullptr);
    }
  }
  Rcpp::List out = Rcpp::List::create(Rcpp::_["est"] = est, Rcpp::_["first"] = first,
                                      Rcpp::_["second"] = second, Rcpp::_["n_complete"] = count);
  if (ci) {
    out["lwr"] = lower;
    out["upr"] = upper;
    out["n_boot_success"] = successes;
  }
  if (p_value) out["p_value"] = prob;
  return out;
}
