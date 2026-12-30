#pragma once
// Order statistics without a full sort.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace matrixCorr_detail {
namespace order_select {

// Same result as std::nth_element on [lo, hi). The partition writes every value
// and moves the boundary by the outcome of the comparison, so it does not wait
// for a branch that is wrong half of the time. Short ranges, unlucky pivots and
// values that cannot be ordered are left to std::nth_element.
inline void select(double* a, std::size_t lo, std::size_t hi, const std::size_t k) {
  for (int round = 0; round < 60 && hi - lo > 16; ++round) {
    const std::size_t mid = lo + (hi - lo) / 2;
    const double x = a[lo], y = a[mid], z = a[hi - 1];
    const double pivot = std::max(std::min(x, y), std::min(std::max(x, y), z));
    std::size_t split = lo;
    for (std::size_t i = lo; i < hi; ++i) {
      const double v = a[i];
      a[i] = a[split];
      a[split] = v;
      split += v < pivot;
    }
    if (k < split) {
      hi = split;
    } else if (split > lo) {
      lo = split;
    } else {
      // Nothing is below the pivot. Set aside its ties, so that repeated values
      // also end the search.
      for (std::size_t i = lo; i < hi; ++i) {
        const double v = a[i];
        a[i] = a[split];
        a[split] = v;
        split += v == pivot;
      }
      if (k < split) return;
      if (split == lo) break;
      lo = split;
    }
  }
  std::nth_element(a + lo, a + k, a + hi);
}

inline double largest(const double* a, const std::size_t n) {
  double out = a[0];
#ifdef _OPENMP
#pragma omp simd reduction(max:out)
#endif
  for (std::size_t i = 1; i < n; ++i) out = a[i] > out ? a[i] : out;
  return out;
}

// Middle value, or the mean of the two middle values, each divided by divisor.
// Afterwards the values before position n / 2 are not larger than those from
// there on.
inline double median(double* a, const std::size_t n, const double divisor = 1.0) {
  if (n == 0) return std::nan("");
  const std::size_t half = n / 2;
  select(a, 0, n, half);
  if (n % 2 == 1) return a[half] / divisor;
  return 0.5 * (largest(a, half) / divisor + a[half] / divisor);
}

} // namespace order_select
} // namespace matrixCorr_detail
