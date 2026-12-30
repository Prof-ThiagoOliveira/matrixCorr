#ifndef MATRIXCORR_THRESHOLD_TRIPLETS_H
#define MATRIXCORR_THRESHOLD_TRIPLETS_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <string>
#include <vector>

#include "matrixCorr_omp.h"
#include "blas_thread_guard.h"
#include "symmetric_crossprod.h"

namespace matrixCorr_detail {
namespace threshold_triplets {

struct TripletBuffer {
  std::vector<int> i;
  std::vector<int> j;
  std::vector<double> x;

  std::size_t size() const { return x.size(); }

  void reserve(const std::size_t n) {
    i.reserve(n);
    j.reserve(n);
    x.reserve(n);
  }

  void push(const std::size_t row, const std::size_t col, const double value) {
    i.push_back(static_cast<int>(row + 1u));
    j.push_back(static_cast<int>(col + 1u));
    x.push_back(value);
  }

  void append(const TripletBuffer& other) {
    i.insert(i.end(), other.i.begin(), other.i.end());
    j.insert(j.end(), other.j.begin(), other.j.end());
    x.insert(x.end(), other.x.begin(), other.x.end());
  }
};

inline bool retain_value(const double value, const double threshold) {
  return std::isfinite(value) && std::abs(value) >= threshold;
}

// A block of rows [j0, j1) by columns [k0, k1) of the coefficient matrix.
struct BlockPair {
  std::size_t j0, j1, k0, k1;
};

// Square mode lists the blocks on and above the diagonal of a p by p matrix.
// Rectangular mode lists every block of a p_rows by p_cols matrix.
inline std::vector<BlockPair> block_pairs(const std::size_t p_rows,
                                          const std::size_t p_cols,
                                          const std::size_t block_size,
                                          const bool square) {
  const std::size_t bs = std::max<std::size_t>(1u, block_size);
  std::vector<BlockPair> out;
  for (std::size_t j0 = 0u; j0 < p_rows; j0 += bs) {
    const std::size_t j1 = std::min(p_rows, j0 + bs);
    for (std::size_t k0 = square ? j0 : 0u; k0 < p_cols; k0 += bs) {
      out.push_back({j0, j1, k0, std::min(p_cols, k0 + bs)});
    }
  }
  return out;
}

// Retained entries of one block, in row major order. In square mode a block
// on the diagonal keeps its upper triangle only.
template <class BlockComputer>
void scan_block(const BlockPair& b, const bool square, const bool include_diag,
                const double threshold, BlockComputer& compute_block,
                TripletBuffer& out) {
  const arma::mat block = compute_block(b.j0, b.j1, b.k0, b.k1);
  const bool on_diagonal = square && b.j0 == b.k0;
  for (std::size_t r = 0u; r < b.j1 - b.j0; ++r) {
    const std::size_t c_start = on_diagonal ? (include_diag ? r : r + 1u) : 0u;
    for (std::size_t c = c_start; c < b.k1 - b.k0; ++c) {
      const double value = block(static_cast<arma::uword>(r), static_cast<arma::uword>(c));
      if (retain_value(value, threshold)) out.push(b.j0 + r, b.k0 + c, value);
    }
  }
}

// Scans the coefficient matrix block by block and keeps the entries whose
// absolute value reaches the threshold. Blocks are shared among n_threads
// threads, each block writes to its own buffer, and the buffers are joined in
// block order, so the output does not depend on the number of threads.
// compute_block must not call the R API. The BLAS keeps its own thread count.
// Setting MATRIXCORR_ENABLE_BLAS_GUARD holds OpenBLAS and MKL to one thread
// while the scan runs; the guard is opt in because probing the BLAS runtime
// has been unstable on some Linux builds.
template <class BlockComputer>
TripletBuffer collect_triplets(const std::size_t p_rows,
                               const std::size_t p_cols,
                               const bool square,
                               const std::size_t block_size,
                               const bool include_diag,
                               const double threshold,
                               const int n_threads,
                               BlockComputer&& compute_block) {
  TripletBuffer out;
  if (p_rows == 0u || p_cols == 0u) return out;
  const std::vector<BlockPair> pairs = block_pairs(p_rows, p_cols, block_size, square);
  const std::size_t total = square
    ? (include_diag ? (p_rows * (p_rows + 1u)) / 2u : (p_rows * (p_rows - 1u)) / 2u)
    : p_rows * p_cols;
  const std::size_t initial = threshold <= 0.0
    ? total
    : std::min<std::size_t>(total, std::max<std::size_t>(1024u, 8u * std::max(p_rows, p_cols)));

  const int threads = std::max(1, std::min<int>(n_threads, static_cast<int>(pairs.size())));
  if (threads == 1) {
    out.reserve(initial);
    for (const BlockPair& b : pairs) {
      scan_block(b, square, include_diag, threshold, compute_block, out);
    }
    return out;
  }

  std::vector<TripletBuffer> parts(pairs.size());
  bool failed = false;
  std::string message;
  {
    const blas_guard::BLASThreadGuard guard(1, blas_guard::scan_guard_enabled(), false);
    // Only reached with more than one thread.
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(threads)
#endif
    for (std::ptrdiff_t t = 0; t < static_cast<std::ptrdiff_t>(pairs.size()); ++t) {
      try {
        scan_block(pairs[static_cast<std::size_t>(t)], square, include_diag, threshold,
                   compute_block, parts[static_cast<std::size_t>(t)]);
      } catch (const std::exception& e) {
#ifdef _OPENMP
#pragma omp critical(matrixcorr_threshold_failure)
#endif
        {
          if (!failed) message = e.what();
          failed = true;
        }
      } catch (...) {
#ifdef _OPENMP
#pragma omp critical(matrixcorr_threshold_failure)
#endif
        {
          if (!failed) message = "block computation failed";
          failed = true;
        }
      }
    }
  }
  if (failed) Rcpp::stop(message);

  std::size_t retained = 0u;
  for (const TripletBuffer& part : parts) retained += part.size();
  out.reserve(retained);
  for (TripletBuffer& part : parts) {
    out.append(part);
    part = TripletBuffer();
  }
  return out;
}

// Counts of the finite absolute coefficients off the diagonal in the cells
// edges[c] <= |r| < edges[c + 1], with values at or above the last edge in the
// last cell. A cell is found by comparing with the same edges a later screen
// uses as thresholds, so the counts agree with that screen exactly. Counts are
// summed per thread and then over threads, so they do not depend on the
// number of threads.
template <class BlockComputer>
std::vector<double> abs_histogram(const std::size_t p_rows,
                                  const std::size_t p_cols,
                                  const bool square,
                                  const std::size_t block_size,
                                  const std::vector<double>& edges,
                                  const int n_threads,
                                  BlockComputer&& compute_block) {
  const std::size_t cells = edges.size() - 1u;
  std::vector<unsigned long long> total(cells, 0ull);
  if (p_rows == 0u || p_cols == 0u) return std::vector<double>(cells, 0.0);
  const std::vector<BlockPair> pairs = block_pairs(p_rows, p_cols, block_size, square);
  const int threads = std::max(1, std::min<int>(n_threads, static_cast<int>(pairs.size())));
  bool failed = false;
  std::string message;
  {
    const blas_guard::BLASThreadGuard guard(1, threads > 1 && blas_guard::scan_guard_enabled(), false);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
    {
      std::vector<unsigned long long> local(cells, 0ull);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
      for (std::ptrdiff_t t = 0; t < static_cast<std::ptrdiff_t>(pairs.size()); ++t) {
        try {
          const BlockPair& b = pairs[static_cast<std::size_t>(t)];
          const arma::mat block = compute_block(b.j0, b.j1, b.k0, b.k1);
          const bool on_diagonal = square && b.j0 == b.k0;
          for (std::size_t r = 0u; r < b.j1 - b.j0; ++r) {
            for (std::size_t c = on_diagonal ? r + 1u : 0u; c < b.k1 - b.k0; ++c) {
              const double value = std::abs(block(static_cast<arma::uword>(r),
                                                  static_cast<arma::uword>(c)));
              if (!std::isfinite(value)) continue;
              std::size_t cell = static_cast<std::size_t>(
                std::upper_bound(edges.begin(), edges.end(), value) - edges.begin());
              cell = cell == 0u ? 0u : std::min(cell - 1u, cells - 1u);
              ++local[cell];
            }
          }
        } catch (const std::exception& e) {
#ifdef _OPENMP
#pragma omp critical(matrixcorr_threshold_failure)
#endif
          {
            if (!failed) message = e.what();
            failed = true;
          }
        }
      }
#ifdef _OPENMP
#pragma omp critical(matrixcorr_histogram_merge)
#endif
      for (std::size_t c = 0u; c < cells; ++c) total[c] += local[c];
    }
  }
  if (failed) Rcpp::stop(message);
  return std::vector<double>(total.begin(), total.end());
}

// The full coefficient matrix assembled from blocks. In square mode the upper
// triangle is computed and mirrored, so the result is exactly symmetric. Each
// block writes its own entries, so the result does not depend on the number
// of threads.
template <class BlockComputer>
Rcpp::NumericMatrix dense_from_blocks(const std::size_t p_rows,
                            const std::size_t p_cols,
                            const bool square,
                            const std::size_t block_size,
                            const int n_threads,
                            BlockComputer&& compute_block) {
  Rcpp::NumericMatrix result(Rcpp::no_init(static_cast<int>(p_rows), static_cast<int>(p_cols)));
  arma::mat out(result.begin(), p_rows, p_cols, false, true);
  const std::vector<BlockPair> pairs = block_pairs(p_rows, p_cols, block_size, square);
  const int threads = std::max(1, std::min<int>(n_threads, static_cast<int>(pairs.size())));
  bool failed = false;
  std::string message;
  {
    const blas_guard::BLASThreadGuard guard(1, threads > 1 && blas_guard::scan_guard_enabled(), false);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(threads)
#endif
    for (std::ptrdiff_t t = 0; t < static_cast<std::ptrdiff_t>(pairs.size()); ++t) {
      const BlockPair& b = pairs[static_cast<std::size_t>(t)];
      try {
        const arma::mat blk = compute_block(b.j0, b.j1, b.k0, b.k1);
        const bool on_diagonal = square && b.j0 == b.k0;
        for (std::size_t c = 0; c < b.k1 - b.k0; ++c) {
          const std::size_t last = on_diagonal ? c + 1u : b.j1 - b.j0;
          for (std::size_t r = 0; r < last; ++r) {
            const double v = blk(static_cast<arma::uword>(r), static_cast<arma::uword>(c));
            out(b.j0 + r, b.k0 + c) = v;
          }
        }
      } catch (const std::exception& e) {
#ifdef _OPENMP
#pragma omp critical(matrixcorr_threshold_failure)
#endif
        {
          if (!failed) message = e.what();
          failed = true;
        }
      }
    }
  }
  if (failed) Rcpp::stop(message);
  if (square) symmetric::mirror_upper(out.memptr(), out.n_cols);
  return result;
}

// Upper triangle of a symmetric p by p coefficient matrix.
template <class BlockComputer>
TripletBuffer collect_upper_triplets(const std::size_t p,
                                     const std::size_t block_size,
                                     const bool include_diag,
                                     const double threshold,
                                     BlockComputer&& compute_block,
                                     const int n_threads = 1) {
  return collect_triplets(p, p, true, block_size, include_diag, threshold, n_threads,
                          compute_block);
}

// Puts triplets in row major order, the order a single thread produces when it
// visits pairs (j, k) with j ascending and then k ascending. Kernels that join
// buffers kept per thread use it so the order does not depend on scheduling.
inline void sort_row_major(std::vector<int>& i, std::vector<int>& j, std::vector<double>& x) {
  const std::size_t n = x.size();
  std::vector<std::size_t> order(n);
  for (std::size_t t = 0u; t < n; ++t) order[t] = t;
  std::sort(order.begin(), order.end(), [&](const std::size_t a, const std::size_t b) {
    return i[a] != i[b] ? i[a] < i[b] : j[a] < j[b];
  });
  std::vector<int> i2(n), j2(n);
  std::vector<double> x2(n);
  for (std::size_t t = 0u; t < n; ++t) {
    i2[t] = i[order[t]];
    j2[t] = j[order[t]];
    x2[t] = x[order[t]];
  }
  i.swap(i2);
  j.swap(j2);
  x.swap(x2);
}

inline Rcpp::List as_list(const TripletBuffer& out) {
  return Rcpp::List::create(
    Rcpp::_["i"] = Rcpp::wrap(out.i),
    Rcpp::_["j"] = Rcpp::wrap(out.j),
    Rcpp::_["x"] = Rcpp::wrap(out.x)
  );
}

} // namespace threshold_triplets
} // namespace matrixCorr_detail

#endif // MATRIXCORR_THRESHOLD_TRIPLETS_H
