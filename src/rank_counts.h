#pragma once
// Ranked columns and running counts of ranks, shared by the Kendall and Spearman
// kernels.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace matrixCorr_detail {
namespace rank_counts {

// Answers "how many inserted ranks are smaller than r" while ranks are added
// one at a time. A rank is read as two to four digits in base 16. Each digit
// keeps the counts of all its values up to date, so a query is one load per
// digit and an insertion adds one row of 16 flags per digit. Neither has a
// branch that depends on the data, which a binary indexed tree cannot avoid.
//
// Low is the type of the counts of the two lowest digits. Distinct ranks allow
// std::uint8_t, because fewer than 256 of them share the higher digits.
// Repeated ranks need std::uint16_t.
template <class Low, int Digits>
class DigitCounts {
 public:
  unsigned less(unsigned r) const {
    unsigned count = ones_[r];
    count += tens_[r >> 4];
    if constexpr (Digits > 2) count += hundreds_[r >> 8];
    if constexpr (Digits > 3) count += thousands_[r >> 12];
    return count;
  }

  void insert(unsigned r) const {
    add_larger(ones_, r);
    add_larger(tens_, r >> 4);
    if constexpr (Digits > 2) add_larger(hundreds_, r >> 8);
    if constexpr (Digits > 3) add_larger(thousands_, r >> 12);
  }

 private:
  friend class RankCounter;

  template <class T>
  struct Flags {
    alignas(64) T row[16][16];
    constexpr Flags() : row() {
      for (int d = 0; d < 16; ++d)
        for (int k = 0; k < 16; ++k) row[d][k] = k > d;
    }
  };

  // Add one to the counts of the larger values of this digit.
  template <class T>
  static void add_larger(T* counts, unsigned position) {
    static constexpr Flags<T> flags;
    T* __restrict__ count = counts + (position & ~15u);
    const T* __restrict__ row = flags.row[position & 15u];
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int k = 0; k < 16; ++k) count[k] += row[k];
  }

  Low* ones_ = nullptr;
  Low* tens_ = nullptr;
  std::uint16_t* hundreds_ = nullptr;
  std::uint16_t* thousands_ = nullptr;
};

// Binary indexed tree with the same interface, for sizes that 16-bit counts
// cannot hold.
class TreeCounts {
 public:
  unsigned less(unsigned r) const {
    unsigned count = 0;
    for (unsigned k = r; k; k &= k - 1) count += tree_[k];
    return count;
  }

  void insert(unsigned r) const {
    for (std::size_t k = static_cast<std::size_t>(r) + 1; k < size_; k += k & (~k + 1))
      ++tree_[k];
  }

 private:
  friend class RankCounter;
  unsigned* tree_ = nullptr;
  std::size_t size_ = 0;
};

// Owns the counts and reuses their memory. visit() calls body with an empty
// counter for ranks 0 to largest and at most `inserted` insertions. The body
// receives the counter by value. A write to a byte may change any object in
// memory, so the compiler would otherwise load the addresses again each time.
class RankCounter {
 public:
  template <class Body>
  auto visit(int largest, int inserted, bool distinct, Body&& body) {
    if (std::max(largest, inserted) > 65535) {
      tree_.assign(static_cast<std::size_t>(largest) + 2, 0);
      TreeCounts counts;
      counts.tree_ = tree_.data();
      counts.size_ = tree_.size();
      return body(counts);
    }
    return distinct ? by_digits<std::uint8_t>(narrow_, largest, body)
                    : by_digits<std::uint16_t>(wide_, largest, body);
  }

 private:
  template <class Low, class Body>
  auto by_digits(std::vector<Low>* low, int largest, Body&& body) {
    if (largest < 256) return body(prepare<Low, 2>(low, largest));
    if (largest < 4096) return body(prepare<Low, 3>(low, largest));
    return body(prepare<Low, 4>(low, largest));
  }

  template <class Low, int Digits>
  DigitCounts<Low, Digits> prepare(std::vector<Low>* low, int largest) {
    DigitCounts<Low, Digits> counts;
    counts.ones_ = clear(low[0], largest);
    counts.tens_ = clear(low[1], largest >> 4);
    if (Digits > 2) counts.hundreds_ = clear(high_[0], largest >> 8);
    if (Digits > 3) counts.thousands_ = clear(high_[1], largest >> 12);
    return counts;
  }

  // Zero whole rows of 16 counts, up to the row that holds the largest value.
  template <class T>
  static T* clear(std::vector<T>& counts, int largest) {
    counts.assign(static_cast<std::size_t>(largest | 15) + 1, 0);
    return counts.data();
  }

  std::vector<std::uint8_t> narrow_[2];
  std::vector<std::uint16_t> wide_[2], high_[2];
  std::vector<unsigned> tree_;
};

// The rows in increasing order and their one-based dense ranks, from a single
// sort. Tied rows keep the order of the data. Rows with a missing or infinite
// value can be left out. They have rank 0.
struct RankedColumn {
  std::vector<int> order, rank;
  int levels = 0;
  long long untied = 0;  // pairs of rows without a tie
  bool complete = false, tied = false;

  void prepare(const double* x, int n, bool finite_only) {
    rank.assign(n, 0);
    order.clear();
    order.reserve(n);
    for (int i = 0; i < n; ++i)
      if (!finite_only || std::isfinite(x[i])) order.push_back(i);
    std::sort(order.begin(), order.end(), [x](int a, int b) { return x[a] < x[b]; });
    const int used = static_cast<int>(order.size());
    for (int start = 0, end; start < used; start = end) {
      end = start + 1;
      while (end < used && x[order[end]] == x[order[start]]) ++end;
      untied += 1LL * start * (end - start);
      ++levels;
      if (end - start > 1) std::sort(order.begin() + start, order.begin() + end);
      for (int k = start; k < end; ++k) rank[order[k]] = levels;
    }
    complete = used == n;
    tied = levels < used;
  }
};

// Rows shared by two columns, listed in the order of the first column. The
// ranks can have gaps, which leave every comparison unchanged.
struct RankedPair {
  std::vector<int> row, xr, yr;
  std::vector<int> y_ties;  // rows at each rank of the second column
  std::vector<int> place;   // position of each data row among the shared rows
  int n = 0, y_levels = 0;
  long long x_untied = 0, y_untied = 0;
  bool tied = false;

  // Select the first column. Its rows and ranks serve all complete partners.
  void set_first(const RankedColumn& x) {
    first_ = &x;
    first_loaded_ = false;
  }

  void set_second(const RankedColumn& y) {
    const RankedColumn& x = *first_;
    y_levels = y.levels;
    tied = x.tied || y.tied;
    if (!x.complete || !y.complete) {
      load_shared(x, y);
      return;
    }
    n = static_cast<int>(x.order.size());
    if (!first_loaded_) {
      row = x.order;
      xr.resize(n);
      for (int k = 0; k < n; ++k) xr[k] = x.rank[row[k]];
      first_loaded_ = true;
    }
    yr.resize(n);
    const int* order = x.order.data();
    const int* rank = y.rank.data();
    int* out = yr.data();
    for (int k = 0; k < n; ++k) out[k] = rank[order[k]];
    x_untied = x.untied;
    y_untied = y.untied;
  }

  int group_end(int first) const {
    int end = first + 1;
    while (end < n && xr[end] == xr[first]) ++end;
    return end;
  }

  void count_y_ties() {
    y_ties.assign(static_cast<std::size_t>(y_levels) + 1, 0);
    for (int k = 0; k < n; ++k) ++y_ties[yr[k]];
  }

  void find_places() {
    place.assign(first_->rank.size(), 0);
    for (int k = 0; k < n; ++k) place[row[k]] = 1;
    int before = 0;
    for (int& p : place) {
      const int shared = p;
      p = before;
      before += shared;
    }
  }

 private:
  const RankedColumn* first_ = nullptr;
  bool first_loaded_ = false;

  void load_shared(const RankedColumn& x, const RankedColumn& y) {
    const int size = static_cast<int>(x.order.size());
    first_loaded_ = false;
    row.resize(size);
    xr.resize(size);
    yr.resize(size);
    int used = 0;
    for (const int i : x.order) {
      if (!y.rank[i]) continue;
      row[used] = i;
      xr[used] = x.rank[i];
      yr[used] = y.rank[i];
      ++used;
    }
    n = used;
    x_untied = y_untied = 1LL * n * (n - 1) / 2;
    if (x.tied) {
      for (int first = 0, end; first < n; first = end) {
        end = group_end(first);
        x_untied -= 1LL * (end - first) * (end - first - 1) / 2;
      }
    }
    if (y.tied) {
      count_y_ties();
      for (const long long t : y_ties) y_untied -= t * (t - 1) / 2;
    }
  }
};

} // namespace rank_counts
} // namespace matrixCorr_detail
