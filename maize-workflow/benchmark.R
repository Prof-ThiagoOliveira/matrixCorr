profile_bench <- function(result) {
  data.frame(
    workflow = as.character(result$expression),
    median_ms = as.numeric(result$median) * 1000,
    allocated_bytes = as.numeric(result$mem_alloc),
    iterations = result$n_itr, collections = result$n_gc
  )
}

compare_preparation <- function(fit, iterations) {
  enabled <- function(share) {
    before <- options(matrixCorr.share_preparation = share)
    on.exit(options(before))
    fit()
  }
  off <- enabled(FALSE)
  on <- enabled(TRUE)
  stopifnot(identical(off, on), identical(tidy(off), tidy(on)))
  profile_bench(bench::mark(unshared = enabled(FALSE), shared = enabled(TRUE),
                           iterations = iterations, check = FALSE, filter_gc = FALSE))
}

grouped_benchmark <- function() {
  set.seed(202656)
  values <- as.data.frame(matrix(rnorm(12000L * 16L), ncol = 16))
  values$group <- rep(seq_len(12L), each = 1000L)
  function() fit_methods(values, vars = paste0("V", 1:16), group_by = "group",
    methods = c("pearson", "spearman", "ccc", "bicor"))
}

measure_code <- function() {
  measure <- function(files) {
    parse_file <- function(file) {
      getParseData(parse(file.path("maize-workflow", file), keep.source = TRUE))
    }
    tokens <- lapply(files, parse_file)
    # Physical lines with code tokens, excluding comments and brace-only lines.
    loc <- sum(vapply(tokens, function(x) {
      length(unique(x$line1[x$terminal & !x$token %in% c("COMMENT", "'{'", "'}'")]))
    }, integer(1)))
    # Static call sites for indexing, sorting, reshaping, joining, splitting,
    # aggregating, filtering and building data frames. Includes report assembly.
    operations <- c("'['", "'[['", "split", "order", "merge", "subset", "rbind", "cbind",
                    "transform", "ave", "data.frame", "as.data.frame", "expand.grid",
                    "model.matrix", "aggregate", "table")
    shapes <- sum(vapply(tokens, function(x) {
      sum(x$text %in% operations & x$token == "SYMBOL_FUNCTION_CALL") +
        sum(x$token %in% c("'['", "LBB"))
    }, integer(1)))
    c(code_lines = loc, data_operations = shapes)
  }
  shared <- "prepare.R"
  direct <- c(shared, "common.R", "profile.R")
  counts <- rbind(
    conventional = measure(c(direct, "conventional.R")),
    standalone = measure(c(direct, "standalone.R")),
    unified = measure(c(shared, "unified.R"))
  )
  data.frame(workflow = rownames(counts), counts,
    # Non-common, family-specific extraction sites used to fill the estimate table.
    extraction_adapters = c(3L, 4L, 0L), code_edits_for_next_year = 0L, row.names = NULL)
}
