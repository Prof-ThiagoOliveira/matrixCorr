// Runs when the package is loaded, after Rcpp registers the native routines.
#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// Allow calls only through the registered symbols, as R-devel checks.
// [[Rcpp::init]]
void force_registered_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
