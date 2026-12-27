# Compiled code reports errors as C++ exceptions. Each wrapper that
# Rcpp::compileAttributes() writes in RcppExports.R is evaluated in .mc_cpp(),
# so these errors reach the user as cli errors. The file name keeps this step
# after RcppExports.R and utils.R when the package is built.
local({
  ns <- parent.env(environment())
  for (name in ls(ns, all.names = TRUE)) {
    fun <- get(name, envir = ns)
    if (is.function(fun) && any(grepl(".Call(`_matrixCorr_", deparse(body(fun)), fixed = TRUE))) {
      body(fun) <- call(".mc_cpp", body(fun))
      assign(name, fun, envir = ns)
    }
  }
})
