// Thiago de Paula Oliveira
// validate_corr_input.cpp
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

namespace {
const char* missing_values_message =
   "Missing values are not allowed when na_method = \"error\"; "
   "non-finite values are not allowed either. "
   "Use na_method = \"pairwise\" to use pairwise complete observations, "
   "or na_method = \"complete\" to drop rows with missing or non-finite values before computing correlations.";
}

// ---- helpers (single-thread safe) ----
inline bool any_na_int_vec(const int* pi, int n){
   for (int i = 0; i < n; ++i) if (pi[i] == NA_INTEGER) return true;
   return false;
}
inline bool any_na_logi_vec(const int* pl, int n){ // LOGICALSXP uses int storage
   for (int i = 0; i < n; ++i) if (pl[i] == NA_LOGICAL) return true;
   return false;
}
inline bool has_class(SEXP x, const char* cls){
   return Rf_inherits(x, cls);
}

// TRUE if any value is NA, NaN or infinite. The scan is short, so it uses one
// thread whatever `n_threads` is.
inline bool any_nonfinite(const double* x, R_xlen_t n){
   // A finite value times zero is zero, and any other value gives NaN. The sum
   // is therefore zero or NaN whatever its order, so it can use vectors.
   const R_xlen_t block = 4096;
   for (R_xlen_t first = 0; first < n; first += block) {
      const R_xlen_t last = std::min(n, first + block);
      double sum = 0.0;
#ifdef _OPENMP
#pragma omp simd reduction(+:sum)
#endif
      for (R_xlen_t i = first; i < last; ++i) sum += x[i] * 0.0;
      if (std::isnan(sum)) return true;
   }
   return false;
}

// [[Rcpp::export]]
 Rcpp::NumericMatrix validate_corr_input_cpp(SEXP data, bool check_na = true, int min_cols = 2){
    const char* too_few = min_cols <= 1 ? "At least one numeric column is required." : "At least two numeric columns are required.";
    const bool is_mat = Rf_isMatrix(data);
    const bool is_df  = Rf_inherits(data, "data.frame");
    if (!is_mat && !is_df) Rcpp::stop("Input must be a matrix or a data frame.");

    // ---------------- matrix path ----------------
    if (is_mat){
       const int nr = Rf_nrows(data);
       const int nc = Rf_ncols(data);
       if (nc < min_cols) Rcpp::stop(too_few);
       if (nr < 2) Rcpp::stop("Each column must contain at least two values.");

       const SEXPTYPE t = TYPEOF(data);

       // double matrix: shallow wrap; optional NA scan
       if (t == REALSXP){
          if (check_na && any_nonfinite(REAL(data), static_cast<R_xlen_t>(nr) * nc))
             Rcpp::stop(missing_values_message);
          return Rcpp::NumericMatrix(data); // shallow, no copy
       }

       // integer matrix: convert to double directly into destination matrix
       if (t == INTSXP){
          Rcpp::IntegerMatrix Mi(data);
          Rcpp::NumericMatrix M(nr, nc);
          bool bad = false;
          for (int j = 0; j < nc; ++j){
             if (bad) break;
             const int* src = &(Mi(0, j));
             double*    dst = &(M(0, j));
             if (check_na){
               for (int i = 0; i < nr; ++i) {
                 const int v = src[i];
                 if (v == NA_INTEGER) { bad = true; break; }
                 dst[i] = static_cast<double>(v);
               }
             } else {
               for (int i = 0; i < nr; ++i) {
                 const int v = src[i];
                 dst[i] = (v == NA_INTEGER) ? NA_REAL : static_cast<double>(v);
               }
             }
          }
          if (bad) Rcpp::stop(missing_values_message);

          // preserve colnames
          Rcpp::List dn = Mi.attr("dimnames");
          if (dn.size() == 2 && !Rf_isNull(dn[1])){
             Rcpp::CharacterVector src = dn[1];
             M.attr("dimnames") = Rcpp::List::create(R_NilValue, Rcpp::clone(src));
          }
          return M;
       }

       // reject logical matrices: cannot drop columns in matrix path
       if (t == LGLSXP){
          Rcpp::stop("Logical matrices are not supported; use a data.frame so non-numeric columns can be dropped.");
       }

       Rcpp::stop("Matrix must be numeric (integer or double).");
    }

    // ---------------- data.frame path ----------------
    Rcpp::List df(data);
    const int p_all = df.size();
    if (p_all < 1) Rcpp::stop("No columns found.");

    // select true numeric columns (drop factors, logicals, and common time classes)
    std::vector<int> idx; idx.reserve(p_all);
    std::vector<unsigned char> is_real;
    std::vector<const double*> real_ptr;
    std::vector<const int*> int_ptr;
    is_real.reserve(p_all);
    real_ptr.reserve(p_all);
    int_ptr.reserve(p_all);
    int n = -1;
    for (int j = 0; j < p_all; ++j){
       SEXP col = df[j];
       const SEXPTYPE t = TYPEOF(col);

       if (Rf_isFactor(col)) continue;           // drop factor/ordered
       if (t == LGLSXP) continue;                // drop logical
       if (has_class(col, "Date") || has_class(col, "POSIXct") || has_class(col, "difftime")) continue;

       if (t != REALSXP && t != INTSXP) continue;

       const int len = Rf_length(col);
       if (len < 2) Rcpp::stop("All numeric columns must have at least two values.");
       if (n == -1) n = len; else if (len != n) Rcpp::stop("All numeric columns must have the same length.");

       idx.push_back(j);
       if (t == REALSXP){
         is_real.push_back(1u);
         real_ptr.push_back(REAL(col));
         int_ptr.push_back(nullptr);
       } else {
         is_real.push_back(0u);
         real_ptr.push_back(nullptr);
         int_ptr.push_back(INTEGER(col));
       }
    }

    if (idx.empty())  Rcpp::stop("No numeric columns found in the input.");
    if (static_cast<int>(idx.size()) < min_cols) Rcpp::stop(too_few);

    const int k = static_cast<int>(idx.size());

    // fill directly into destination matrix
    Rcpp::NumericMatrix M(n, k);
    bool bad = false;

    for (int jj = 0; jj < k; ++jj){
       if (bad) break;
       double* dst = &(M(0, jj));
       if (is_real[static_cast<size_t>(jj)]){
          const double* pr = real_ptr[static_cast<size_t>(jj)];
          if (check_na){
             for (int i = 0; i < n; ++i){
                const double v = pr[i];
                if (!std::isfinite(v)) { bad = true; break; }
                dst[i] = v;
             }
          } else {
             std::copy(pr, pr + n, dst);
          }
       } else { // INTSXP
          const int* pi = int_ptr[static_cast<size_t>(jj)];
          if (check_na){
             for (int i = 0; i < n; ++i){
                const int v = pi[i];
                if (v == NA_INTEGER) { bad = true; break; }
                dst[i] = static_cast<double>(v);
             }
          } else {
             for (int i = 0; i < n; ++i) {
                const int v = pi[i];
                dst[i] = (v == NA_INTEGER) ? NA_REAL : static_cast<double>(v);
             }
          }
       }
    }

    if (bad) Rcpp::stop(missing_values_message);

    // set column names (serial; safe)
    std::vector<std::string> colnames;
    colnames.reserve(k);
    Rcpp::CharacterVector src_names = df.attr("names");
    for (int jj = 0; jj < k; ++jj){
       const int j = idx[jj];
       if (src_names.size() > j && !src_names.isNULL()){
         colnames.emplace_back(Rcpp::as<std::string>(src_names[j]));
       } else {
         colnames.emplace_back(std::string());
       }
    }
    M.attr("dimnames") = Rcpp::List::create(R_NilValue, Rcpp::wrap(colnames));
    return M;
 }

// [[Rcpp::export]]
Rcpp::List complete_case_matrix_cpp(Rcpp::NumericMatrix x) {
   const int nr = x.nrow();
   const int nc = x.ncol();

   Rcpp::LogicalVector keep(nr);
   int n_complete = 0;

   for (int i = 0; i < nr; ++i) {
      bool row_ok = true;
      for (int j = 0; j < nc; ++j) {
         if (!R_finite(x(i, j))) {
            row_ok = false;
            break;
         }
      }
      keep[i] = row_ok ? TRUE : FALSE;
      if (row_ok) ++n_complete;
   }

   Rcpp::NumericMatrix out(n_complete, nc);
   int dst_i = 0;
   for (int i = 0; i < nr; ++i) {
      if (keep[i] != TRUE) continue;
      for (int j = 0; j < nc; ++j) {
         out(dst_i, j) = x(i, j);
      }
      ++dst_i;
   }

   SEXP dn_sexp = x.attr("dimnames");
   if (dn_sexp != R_NilValue) {
      Rcpp::List dn(dn_sexp);
      if (dn.size() != 2) {
         return Rcpp::List::create(
            Rcpp::_["data"] = out,
            Rcpp::_["complete_rows"] = keep,
            Rcpp::_["n_original"] = nr,
            Rcpp::_["n_complete"] = n_complete
         );
      }
      SEXP row_names = dn[0];
      SEXP col_names = dn[1];
      Rcpp::RObject out_row_names = R_NilValue;
      Rcpp::RObject out_col_names = R_NilValue;
      if (row_names != R_NilValue) {
         Rcpp::CharacterVector rn(row_names);
         keep.attr("names") = Rcpp::clone(rn);
         Rcpp::CharacterVector kept_names(n_complete);
         dst_i = 0;
         for (int i = 0; i < nr; ++i) {
            if (keep[i] == TRUE) {
               kept_names[dst_i++] = rn[i];
            }
         }
         out_row_names = kept_names;
      }
      if (col_names != R_NilValue) {
         out_col_names = Rcpp::clone(Rcpp::CharacterVector(col_names));
      }
      out.attr("dimnames") = Rcpp::List::create(
         out_row_names,
         out_col_names
      );
   }

   return Rcpp::List::create(
      Rcpp::_["data"] = out,
      Rcpp::_["complete_rows"] = keep,
      Rcpp::_["n_original"] = nr,
      Rcpp::_["n_complete"] = n_complete
   );
}

// Columns whose finite values number fewer than two or are all equal; the C++
// form of the column test in .mc_constant_diag_na(), without copying columns.
// [[Rcpp::export]]
Rcpp::LogicalVector constant_columns_cpp(const Rcpp::NumericMatrix& x) {
   const R_xlen_t nr = x.nrow();
   const R_xlen_t nc = x.ncol();
   Rcpp::LogicalVector constant(nc);
   for (R_xlen_t j = 0; j < nc; ++j) {
      const double* col = &x[j * nr];
      R_xlen_t i = 0;
      while (i < nr && !std::isfinite(col[i])) ++i;
      if (i == nr) {
         constant[j] = TRUE;
         continue;
      }
      const double first = col[i];
      R_xlen_t finite = 1;
      bool same = true;
      for (++i; i < nr; ++i) {
         const double v = col[i];
         if (!std::isfinite(v)) continue;
         ++finite;
         if (v != first) {
            same = false;
            break;
         }
      }
      constant[j] = finite < 2 || same;
   }
   return constant;
}
