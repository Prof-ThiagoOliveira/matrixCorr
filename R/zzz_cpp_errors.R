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

# The input check runs before an estimator applies `n_threads`, and its loops
# would otherwise use every core. It is short, so it uses one thread.
local({
  ns <- parent.env(environment())
  fun <- get("validate_corr_input", envir = ns)
  body(fun) <- call(".mc_one_thread", body(fun))
  assign("validate_corr_input", fun, envir = ns)
})
