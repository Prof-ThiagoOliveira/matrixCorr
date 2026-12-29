# Runs R code in a new session where the OpenMP default is four threads.
run_rscript <- function(code) {
  suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", shQuote(code)),
    stdout = TRUE, stderr = FALSE,
    env = c("OMP_NUM_THREADS=4", "OPENBLAS_NUM_THREADS=1",
            paste0("R_LIBS=", paste(.libPaths(), collapse = .Platform$path.sep)))
  ))
}
