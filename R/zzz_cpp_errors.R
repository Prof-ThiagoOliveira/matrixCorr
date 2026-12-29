# Compiled code reports errors as C++ exceptions. Each wrapper that
# Rcpp::compileAttributes() writes in RcppExports.R gets a calling handler, so
# these errors reach the user as cli errors. A calling handler costs far less
# than tryCatch() and keeps no reference to the result, which R would copy when
# names are added. The two thread helpers raise no errors. The file name keeps
# this step after RcppExports.R and utils.R when the package is built.
local({
  ns <- parent.env(environment())
  for (name in setdiff(ls(ns, all.names = TRUE), c("get_omp_threads", "set_omp_threads"))) {
    fun <- get(name, envir = ns)
    if (is.function(fun) && any(grepl(".Call(`_matrixCorr_", deparse(body(fun)), fixed = TRUE))) {
      code <- body(fun)
      if (identical(code[[1L]], as.name("{")) && length(code) == 2L) code <- code[[2L]]
      body(fun) <- call("withCallingHandlers", code, `C++Error` = quote(.mc_cpp_error))
      assign(name, fun, envir = ns)
    }
  }
})
