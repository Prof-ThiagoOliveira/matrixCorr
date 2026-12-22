# Admit only the ordinary one-thread, no-inference matrix calls. A partial
# argument match, unusual argument type or additional option goes through
# the public estimator and its validation.
.mc_default_point_matrix <- function(estimator, args) {
  if (!estimator %in% c("pearson", "spearman", "ccc")) return(FALSE)
  defaults <- list(ci = FALSE, na_method = "error", output = "matrix",
                   threshold = 0, diag = TRUE, n_threads = 1L)
  if (estimator == "ccc") defaults$verbose <- FALSE
  if (!all(names(args) %in% names(defaults))) return(FALSE)
  threads <- if ("n_threads" %in% names(args)) args$n_threads else getOption("matrixCorr.threads", 1L)
  if (!identical(threads, 1L) && !identical(threads, 1)) return(FALSE)
  args$n_threads <- NULL
  if (identical(args$threshold, 0L)) args$threshold <- 0
  !length(args) || identical(args, defaults[names(args)])
}

.mc_fit_point_matrix <- function(frame, estimator, cache) {
  mat <- cache$numeric
  if (is.null(mat)) {
    mat <- validate_corr_input(frame, check_na = TRUE)
    cache$numeric <- mat
  }
  colnames <- colnames(mat)
  dn <- .mc_square_dimnames(colnames)
  previous <- .mc_enter_omp_threads(1L)
  if (!is.null(previous)) on.exit(.mc_exit_omp_threads(previous), add = TRUE)

  if (estimator == "ccc") {
    diag <- matrix(nrow(mat), ncol(mat), ncol(mat), dimnames = dn)
    return(.mc_ccc_point_result(.mc_ccc_scale_input(mat), colnames, list(n_complete = diag)))
  }
  if (estimator == "pearson") {
    result <- .mc_structure_pearson_matrix_fast(pearson_matrix_cpp(mat), dn)
    class_name <- "pearson_corr"
  } else {
    class_name <- "spearman_rho"
    result <- .mc_structure_corr_matrix(.mc_constant_diag_na(spearman_matrix_cpp(mat), mat),
      class_name, "spearman",
      "Pairwise Spearman's rank correlation matrix", dimnames = dn, symmetric = TRUE)
  }
  out <- .mc_finish_gram_fit(result, class_name, "error", nrow(mat),
    list(output = "matrix", threshold = 0, diag = TRUE))
  # The same small-sample rule as the public estimators.
  .mc_small_sample_na(out, nrow(mat),
    if (estimator == "pearson") "Pearson correlation" else "Spearman correlation")
}
