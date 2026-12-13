# Run from the matrixCorr repository root. See README.md for invocation.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Supply the raw data directory (or '-') and an output directory.")
out <- args[2L]
iterations <- if (length(args) >= 3L) as.integer(args[3L]) else 15L
stopifnot(!is.na(iterations), iterations >= 0L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

library(matrixCorr)
Sys.setenv(TZ = "UTC")
options(matrixCorr.threads = 1L)
RhpcBLASctl::blas_set_num_threads(1L)
RhpcBLASctl::omp_set_num_threads(1L)
for (file in c("prepare", "common", "conventional", "standalone", "unified", "profile", "benchmark")) {
  source(file.path("maize-workflow", paste0(file, ".R")))
}
save_table <- function(x, file) write.csv(as.data.frame(x), file.path(out, file), row.names = FALSE)

keys <- c("name", "planting", "visit", "statistic")
matched_names <- c("pooled", "ranks", "by_visit", "ccc_by_visit", "within_plot")
for (year in 2018:2019) {
  snapshot <- read_maize_snapshot(file.path("inst", "extdata", "maize",
                                           sprintf("paired-%s.csv.gz", year)))
  maize <- snapshot
  if (args[1L] != "-") {
    input <- prepare_maize(args[1L], year)
    target <- file.path(out, sprintf("paired-%s.csv", year))
    write.csv(input$data, target, row.names = FALSE)
    maize <- read_maize_snapshot(target)
    stopifnot(isTRUE(all.equal(maize, snapshot, tolerance = 1e-12)))
    save_table(input$audit, sprintf("attrition-%s.csv", year))
  }
  # Retain raw measurement differences when examining field-design strata.
  cells <- aggregate(cbind(n_pairs = rep(1L, nrow(maize)), difference_sum = maize$manual - maize$uav),
                     maize[c("planting", "density", "block", "visit")], sum)
  cells$mean_difference_cm <- cells$difference_sum / cells$n_pairs
  save_table(cells, sprintf("design-cells-%s.csv", year))

  fit <- unified_maize(maize)
  rows <- tidy(fit)
  methods <- list(conventional = conventional_maize(maize),
                  standalone = standalone_maize(maize), unified = rows)
  save_table(summary(fit, type = "design"), sprintf("design-%s.csv", year))
  save_table(summary(fit, type = "diagnostics"), sprintf("diagnostics-%s.csv", year))
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"
  for (route in names(methods)) {
    save_table(methods[[route]], sprintf("%s-%s.csv", route, year))
    for (agreement in c(FALSE, TRUE)) {
      p <- if (route == "unified") unified_profile(fit, agreement) else
        maize_profile(methods[[route]], agreement)
      ggplot2::ggsave(file.path(out, sprintf("%s-%s-%s.pdf", route, year,
        if (agreement) "agreement" else "estimates")), p, device = pdf_device,
        width = 10, height = 8)
    }
  }

  compare <- function(reference) {
    a <- as.data.frame(rows)[c(keys, "estimate", "lwr", "upr")]
    b <- methods[[reference]]
    joint <- merge(a, b, by = keys, suffixes = c("_unified", "_reference"))
    stopifnot(nrow(joint) == nrow(a), nrow(joint) == nrow(b))
    joint$abs_error <- abs(joint$estimate_unified - joint$estimate_reference)
    joint
  }
  direct <- compare("standalone")
  external <- compare("conventional")
  stopifnot(max(direct$abs_error) < 1e-10,
    isTRUE(all.equal(direct$lwr_unified, direct$lwr_reference, tolerance = 1e-10)),
    isTRUE(all.equal(direct$upr_unified, direct$upr_reference, tolerance = 1e-10)),
    max(external$abs_error[external$name %in% matched_names]) < 1e-10)
  save_table(direct, sprintf("equivalence-direct-%s.csv", year))
  save_table(external, sprintf("comparison-conventional-%s.csv", year))
}

save_table(measure_code(), "workflow-size.csv")
capture.output(sessionInfo(), file = file.path(out, "session-info.txt"))
if (iterations > 0L) {
  maize <- read_maize_snapshot("inst/extdata/maize/paired-2018.csv.gz")
  matched <- maize_protocol[matched_names]
  comparators <- bench::mark(
    conventional = conventional_maize(maize, matched_only = TRUE),
    standalone = standalone_maize(maize, matched_only = TRUE),
    unified = unified_table(maize, matched),
    iterations = iterations, check = FALSE, filter_gc = FALSE
  )
  full <- bench::mark(standalone = standalone_maize(maize), unified = unified_table(maize),
                      iterations = iterations, check = FALSE, filter_gc = FALSE)
  save_table(profile_bench(comparators), "benchmark-matched.csv")
  save_table(profile_bench(full), "benchmark-full.csv")
  save_table(compare_preparation(function() unified_maize(maize), iterations), "preparation-maize.csv")
  save_table(compare_preparation(grouped_benchmark(), iterations), "preparation-grouped.csv")
}
