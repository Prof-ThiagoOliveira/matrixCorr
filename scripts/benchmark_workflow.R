# Modest, reproducible timing for the workflow.
# Not a continuous-integration test. Spearman, Kendall, and high-dimensional
# sparse fits are excluded because their native cost dominates preparation.
# Run from the package root: Rscript scripts/benchmark_workflow.R

pkgload::load_all(".", quiet = TRUE)
options(matrixCorr.threads = 1L)

elapsed <- function(expr) {
  gc()
  unname(system.time(force(expr))[["elapsed"]])
}

set.seed(1)
n <- 5000
dat <- data.frame(uav = rnorm(n), manual = rnorm(n), sensor = rnorm(n))

native <- replicate(3, elapsed({
  pearson_corr(dat)
  ccc(dat)
  ba(dat)
}))

one <- function(share) {
  old <- options(matrixCorr.share_preparation = share)
  on.exit(options(old), add = TRUE)
  replicate(3, elapsed(fit_methods(dat, methods = c("pearson", "ccc", "ba"))))
}

shared <- one(TRUE)
private <- one(FALSE)
result <- data.frame(
  implementation = c("native", "workflow_shared", "workflow_private"),
  rep1 = c(native[1], shared[1], private[1]),
  rep2 = c(native[2], shared[2], private[2]),
  rep3 = c(native[3], shared[3], private[3]),
  median_seconds = c(median(native), median(shared), median(private)),
  n = n,
  p = 3L,
  threads = 1L
)
print(result)
cat(R.version.string, "\n")
cat(sessionInfo()$BLAS, "\n")
write.csv(result, "scripts/workflow_benchmark.csv", row.names = FALSE)
