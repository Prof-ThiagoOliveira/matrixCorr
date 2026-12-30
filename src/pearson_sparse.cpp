// Pearson correlation for a column compressed sparse matrix (dgCMatrix).
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include "centered_crossproducts.h"
#include "correlation_math.h"
#include "threshold_triplets.h"

using matrixCorr::correlation_math::clamp_corr_na;
using matrixCorr_detail::centered_crossproducts::needs_centering;

namespace {

// Blockwise Pearson coefficients from the nonzeros of a sparse matrix. A block
// multiplies the sparse left columns by a dense copy of the right columns, so
// it costs the number of left nonzeros times the block width. Columns whose
// mean is large against their spread are held centred and dense, so that their
// products do not lose precision; the other columns stay sparse. With L and R
// the stored left and right columns and a the mean of a column stored raw (0
// for a centred one), the centred cross product is
//   sum(L R) - a_k sum(L) - a_j sum(R) + n a_j a_k.
class SparsePearsonBlocks {
public:
  SparsePearsonBlocks(const Rcpp::S4& S, const int p_cols)
    : row_(INTEGER(S.slot("i"))), start_(INTEGER(S.slot("p"))) {
    const Rcpp::IntegerVector dim = S.slot("Dim");
    n_ = static_cast<std::size_t>(dim[0]);
    p_ = static_cast<std::size_t>(dim[1]);
    square_ = p_cols <= 0;
    offset_ = square_ ? 0u : p_ - static_cast<std::size_t>(p_cols);
    const Rcpp::NumericVector x = S.slot("x");
    value_.assign(x.begin(), x.end());
    mean_.assign(p_, 0.0);
    raw_mean_.assign(p_, 0.0);
    stored_sum_.assign(p_, 0.0);
    inv_.assign(p_, 0.0);
    valid_.assign(p_, 0u);
    centred_.assign(p_, 0u);
    const double n_d = static_cast<double>(n_);
    for (std::size_t j = 0; j < p_; ++j) {
      const int a = start_[j];
      const int b = start_[j + 1];
      // Columns with extreme magnitudes are scaled by a power of two, which
      // leaves their correlations unchanged.
      double largest = 0.0;
      for (int t = a; t < b; ++t) largest = std::max(largest, std::abs(value_[t]));
      if (largest != 0.0 && (largest < 1e-70 || largest > 1e70)) {
        const int exponent = std::ilogb(largest);
        for (int t = a; t < b; ++t) value_[t] = std::scalbn(value_[t], -exponent);
      }
      double sum = 0.0;
      for (int t = a; t < b; ++t) sum += value_[t];
      const double zeros = n_d - static_cast<double>(b - a);
      double mu = sum / n_d;
      double shift = -zeros * mu;
      for (int t = a; t < b; ++t) shift += value_[t] - mu;
      mu += shift / n_d;
      double ss = zeros * mu * mu;
      double centred_sum = -zeros * mu;
      for (int t = a; t < b; ++t) {
        const double d = value_[t] - mu;
        ss += d * d;
        centred_sum += d;
      }
      mean_[j] = mu;
      valid_[j] = ss > 0.0 && std::isfinite(ss);
      inv_[j] = valid_[j] ? 1.0 / std::sqrt(ss) : 0.0;
      centred_[j] = needs_centering(mu, ss / n_d);
      raw_mean_[j] = centred_[j] ? 0.0 : mu;
      stored_sum_[j] = centred_[j] ? centred_sum : sum;
    }
  }

  std::size_t rows() const { return square_ ? p_ : offset_; }
  std::size_t cols() const { return square_ ? p_ : p_ - offset_; }
  bool square() const { return square_; }
  std::size_t n() const { return n_; }

  arma::mat operator()(const std::size_t j0, const std::size_t j1,
                       const std::size_t k0, const std::size_t k1) const {
    const std::size_t c0 = k0 + offset_;
    const std::size_t width = k1 - k0;
    const std::size_t height = j1 - j0;
    // Right columns as rows of a dense panel, so that one reading of every
    // right column is contiguous.
    arma::mat right(width, n_, arma::fill::zeros);
    for (std::size_t c = 0; c < width; ++c) fill_column(c0 + c, right, c);
    arma::mat blk(height, width, arma::fill::zeros);
    std::vector<double> left(n_);
    for (std::size_t r = 0; r < height; ++r) {
      const std::size_t gj = j0 + r;
      if (!valid_[gj]) {
        blk.row(r).fill(NA_REAL);
        continue;
      }
      double* out = blk.memptr() + r;
      if (centred_[gj]) {
        dense_centred(gj, left);
        for (std::size_t c = 0; c < width; ++c) {
          const double* rc = right.colptr(0) + c;
          double s = 0.0;
          for (std::size_t i = 0; i < n_; ++i) s += left[i] * rc[i * width];
          out[c * height] = s;
        }
      } else {
        for (int t = start_[gj]; t < start_[gj + 1]; ++t) {
          const double v = value_[t];
          const double* rc = right.colptr(static_cast<arma::uword>(row_[t]));
          for (std::size_t c = 0; c < width; ++c) out[c * height] += v * rc[c];
        }
      }
      for (std::size_t c = 0; c < width; ++c) {
        const std::size_t gk = c0 + c;
        double val = NA_REAL;
        if (square_ && gj == gk) {
          val = 1.0;
        } else if (valid_[gk]) {
          const double s = out[c * height]
            - raw_mean_[gk] * stored_sum_[gj]
            - raw_mean_[gj] * stored_sum_[gk]
            + static_cast<double>(n_) * raw_mean_[gj] * raw_mean_[gk];
          val = clamp_corr_na(s * inv_[gj] * inv_[gk]);
        }
        out[c * height] = val;
      }
    }
    return blk;
  }

private:
  void dense_centred(const std::size_t j, std::vector<double>& out) const {
    std::fill(out.begin(), out.end(), -mean_[j]);
    for (int t = start_[j]; t < start_[j + 1]; ++t) out[row_[t]] = value_[t] - mean_[j];
  }

  // Column j as stored: centred and dense, or raw with its zeros.
  void fill_column(const std::size_t j, arma::mat& panel, const std::size_t c) const {
    const std::size_t width = panel.n_rows;
    double* base = panel.memptr() + c;
    if (centred_[j]) {
      for (std::size_t i = 0; i < n_; ++i) base[i * width] = -mean_[j];
      for (int t = start_[j]; t < start_[j + 1]; ++t) base[row_[t] * width] = value_[t] - mean_[j];
    } else {
      for (int t = start_[j]; t < start_[j + 1]; ++t) base[row_[t] * width] = value_[t];
    }
  }

  const int* row_;
  const int* start_;
  std::vector<double> value_;
  std::size_t n_ = 0, p_ = 0, offset_ = 0;
  bool square_ = true;
  std::vector<double> mean_, raw_mean_, stored_sum_, inv_;
  std::vector<unsigned char> valid_, centred_;
};

void check_sparse_args(const Rcpp::S4& S, const int p_cols, const int block_size) {
  const Rcpp::IntegerVector dim = S.slot("Dim");
  if (dim[0] < 2) Rcpp::stop("Need >= 2 rows.");
  if (p_cols <= 0 ? dim[1] < 2 : p_cols >= dim[1]) Rcpp::stop("Need >= 2 columns.");
  if (block_size < 1) Rcpp::stop("block_size must be >= 1.");
}

} // namespace

// Dense Pearson matrix of a dgCMatrix. With p_cols > 0 the last p_cols
// columns give the columns of the result and the others its rows.
// [[Rcpp::export]]
Rcpp::NumericMatrix pearson_sparse_matrix_cpp(const Rcpp::S4& S, const int p_cols = 0,
                                    const int block_size = 256, const int n_threads = 1) {
  check_sparse_args(S, p_cols, block_size);
  const SparsePearsonBlocks blocks(S, p_cols);
  return matrixCorr_detail::threshold_triplets::dense_from_blocks(
    blocks.rows(), blocks.cols(), blocks.square(), static_cast<std::size_t>(block_size),
    n_threads, blocks
  );
}

// Retained triplets of a dgCMatrix, as pearson_threshold_triplets_cpp().
// [[Rcpp::export]]
Rcpp::List pearson_sparse_triplets_cpp(const Rcpp::S4& S, const double threshold = 0.0,
                                       const bool diag = true, const int p_cols = 0,
                                       const int block_size = 256, const int n_threads = 1) {
  check_sparse_args(S, p_cols, block_size);
  if (!(threshold >= 0.0) || !std::isfinite(threshold))
    Rcpp::stop("threshold must be finite and >= 0.");
  const SparsePearsonBlocks blocks(S, p_cols);
  return matrixCorr_detail::threshold_triplets::as_list(
    matrixCorr_detail::threshold_triplets::collect_triplets(
      blocks.rows(), blocks.cols(), blocks.square(), static_cast<std::size_t>(block_size),
      diag, threshold, n_threads, blocks
    )
  );
}

// Histogram of absolute coefficients of a dgCMatrix, as
// pearson_abs_histogram_cpp().
// [[Rcpp::export]]
Rcpp::NumericVector pearson_sparse_histogram_cpp(const Rcpp::S4& S, const Rcpp::NumericVector& edges,
                                                 const int p_cols = 0, const int block_size = 256,
                                                 const int n_threads = 1) {
  check_sparse_args(S, p_cols, block_size);
  const std::vector<double> e(edges.begin(), edges.end());
  if (e.size() < 2u || !std::is_sorted(e.begin(), e.end()))
    Rcpp::stop("edges must be increasing.");
  const SparsePearsonBlocks blocks(S, p_cols);
  const std::vector<double> counts = matrixCorr_detail::threshold_triplets::abs_histogram(
    blocks.rows(), blocks.cols(), blocks.square(), static_cast<std::size_t>(block_size), e,
    n_threads, blocks
  );
  return Rcpp::NumericVector(counts.begin(), counts.end());
}
