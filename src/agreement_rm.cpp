// Thiago de Paula Oliveira
// Accumulation over subjects for the repeated agreement fits
#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <vector>
#ifndef FCONE
#define FCONE
#endif

namespace {

// Z = X Y, or t(X) Y when transposed. These are the BLAS calls of the matrix
// products in R, so the sums keep their last digits.
void product(const bool transposed, const double* x, const int nrx, const int ncx,
             const double* y, const int nry, const int ncy, double* z) {
  const double one = 1.0, zero = 0.0;
  const int step = 1;
  const char* side = transposed ? "T" : "N";
  if (ncy == 1) {
    F77_CALL(dgemv)(side, &nrx, &ncx, &one, x, &nrx, y, &step, &zero, z, &step FCONE);
  } else if ((transposed ? ncx : nrx) == 1) {
    F77_CALL(dgemv)("T", &nry, &ncy, &one, y, &nry, x, &step, &zero, z, &step FCONE);
  } else {
    const int rows = transposed ? ncx : nrx, inner = transposed ? nrx : ncx;
    F77_CALL(dgemm)(side, "N", &rows, &ncy, &inner, &one, x, &nrx, y, &nry,
                    &zero, z, &rows FCONE FCONE);
  }
}

Rcpp::NumericMatrix gram(const std::vector<double>& x, const int rows, const int cols) {
  Rcpp::NumericMatrix out(cols, cols);
  const double one = 1.0, zero = 0.0;
  F77_CALL(dsyrk)("U", "T", &cols, &rows, &one, x.data(), &rows, &zero, out.begin(), &cols
                  FCONE FCONE);
  for (int j = 1; j < cols; ++j)
    for (int i = 0; i < j; ++i) out(j, i) = out(i, j);
  return out;
}

} // namespace

// Contribution of one subject to the REML information. For every covariance
// basis B and the rows Q_i of the orthonormal design, this gives the
// cross-products of the vectors B Q_i and the forms t(Q_i) B Q_i, with one
// column per basis. With residuals r it also gives the score terms
// t(r) B r - tr(B) + tr(t(Q_i) B Q_i).
// [[Rcpp::export]]
Rcpp::List rm_basis_block_cpp(Rcpp::List bases, Rcpp::NumericMatrix Q, Rcpp::IntegerVector rows,
                              Rcpp::Nullable<Rcpp::NumericVector> residual = R_NilValue) {
  const int n = rows.size(), p = Q.ncol(), k = bases.size();
  std::vector<double> block(static_cast<std::size_t>(n) * p);
  for (int j = 0; j < p; ++j)
    for (int i = 0; i < n; ++i) block[static_cast<std::size_t>(j) * n + i] = Q(rows[i] - 1, j);

  const std::size_t size = block.size();
  std::vector<double> applied(size * k), r, Br(n);
  Rcpp::NumericMatrix forms(p * p, k);
  Rcpp::NumericVector score(residual.isNull() ? 0 : k);
  if (residual.isNotNull()) {
    const Rcpp::NumericVector all(residual.get());
    r.resize(n);
    for (int i = 0; i < n; ++i) r[i] = all[rows[i] - 1];
  }
  for (int b = 0; b < k; ++b) {
    const Rcpp::NumericMatrix B(static_cast<SEXP>(bases[b]));
    if (B.nrow() != n || B.ncol() != n) Rcpp::stop("Covariance bases must match the subject rows.");
    double* product_b = applied.data() + size * b;
    product(false, B.begin(), n, n, block.data(), n, p, product_b);
    product(true, block.data(), n, p, product_b, n, p, &forms(0, b));
    if (r.empty()) continue;
    double quadratic = 0.0;
    product(false, B.begin(), n, n, r.data(), n, 1, Br.data());
    product(true, r.data(), n, 1, Br.data(), n, 1, &quadratic);
    // Extended precision, as in sum().
    long double trace = 0.0, projected = 0.0;
    for (int i = 0; i < n; ++i) trace += B(i, i);
    for (std::size_t i = 0; i < size; ++i) {
      const double term = block[i] * product_b[i];
      projected += term;
    }
    score[b] = quadratic - static_cast<double>(trace) + static_cast<double>(projected);
  }
  return Rcpp::List::create(Rcpp::_["applied_gram"] = gram(applied, static_cast<int>(size), k),
                            Rcpp::_["forms"] = forms, Rcpp::_["score"] = score);
}
