# Invoke with GNU time for a fresh R process. See README.md.
library(matrixCorr)
options(matrixCorr.threads = 1L)
RhpcBLASctl::blas_set_num_threads(1L)
RhpcBLASctl::omp_set_num_threads(1L)
# Load the same dependencies in every process before fitting.
stopifnot(requireNamespace("metrica"), requireNamespace("lme4"))
for (file in c("prepare", "common", "conventional", "standalone", "unified", "benchmark")) {
  source(file.path("maize-workflow", paste0(file, ".R")))
}
maize <- read_maize_snapshot("inst/extdata/maize/paired-2018.csv.gz")
matched <- c("pooled", "ranks", "by_visit", "ccc_by_visit", "within_plot")
route <- match.arg(commandArgs(trailingOnly = TRUE)[1L],
  c("baseline", "conventional", "standalone", "unified", "shared", "unshared"))
result <- switch(route,
  baseline = NULL,
  conventional = conventional_maize(maize, matched_only = TRUE),
  standalone = standalone_maize(maize, matched_only = TRUE),
  unified = unified_table(maize, maize_protocol[matched]),
  shared = { options(matrixCorr.share_preparation = TRUE); grouped_benchmark()() },
  unshared = { options(matrixCorr.share_preparation = FALSE); grouped_benchmark()() }
)
invisible(result)
