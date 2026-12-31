# Shared correlation-result helpers.
#
# These helpers are used by several correlation and agreement estimators. Keep
# them outside estimator-specific files so result construction does not depend
# on latent-correlation implementation details.

.mc_square_dimnames <- function(names) {
  list(names, names)
}

.mc_set_matrix_dimnames <- function(x, row_names = NULL, col_names = row_names) {
  if (is.null(row_names) && is.null(col_names)) {
    return(x)
  }
  dimnames(x) <- list(row_names, col_names)
  x
}

.mc_resolve_corr_na <- function(na_method,
                                dots = list(),
                                na_method_missing = FALSE,
                                allowed = c("error", "pairwise", "complete"),
                                warn = TRUE) {
  if (!length(dots) && isTRUE(na_method_missing)) {
    return(list(na_method = "error", check_na = TRUE))
  }

  legacy_args <- .mc_take_deprecated_args(dots, "check_na", warn = FALSE)
  resolve_na_args(
    na_method = na_method,
    check_na = legacy_args$check_na %||% NULL,
    na_method_missing = na_method_missing,
    allowed = allowed,
    warn = warn
  )
}

.mc_prepare_corr_input <- function(data,
                                   na_cfg,
                                   min_n = 2L,
                                   arg = "data",
                                   allow_sparse = FALSE) {
  if (allow_sparse && .mc_is_sparse_input(data)) {
    data <- .mc_check_sparse_input(data, na_cfg$na_method, arg = arg)
    col_names <- colnames(data)
    return(list(
      data = data,
      colnames = col_names,
      dimnames = if (is.null(col_names)) NULL else .mc_square_dimnames(col_names),
      diagnostics = NULL
    ))
  }
  numeric_data <- validate_corr_input(data, check_na = na_cfg$check_na)
  diagnostics <- NULL

  if (identical(na_cfg$na_method, "complete")) {
    cc <- .mc_complete_case_matrix(numeric_data, min_n = min_n, arg = arg)
    numeric_data <- cc$data
    diagnostics <- cc$diagnostics
  }

  col_names <- colnames(numeric_data)
  list(
    data = numeric_data,
    colnames = col_names,
    dimnames = if (is.null(col_names)) NULL else .mc_square_dimnames(col_names),
    diagnostics = diagnostics
  )
}

# Sets the entries off the diagonal that are not among the selected triplets
# to zero, keeping the attributes.
.mc_zero_unselected <- function(x, triplets, square = TRUE) {
  keep <- matrix(FALSE, nrow(x), ncol(x))
  keep[cbind(triplets$i, triplets$j)] <- TRUE
  if (square) {
    keep <- keep | t(keep)
    diag(keep) <- TRUE
  }
  x[!keep] <- 0
  x
}

.mc_is_sparse_input <- function(data) {
  isS4(data) && inherits(data, "sparseMatrix")
}

# Sparse input is a dgCMatrix with complete data. It is never made dense.
.mc_check_sparse_input <- function(data, na_method, arg = "data") {
  if (!inherits(data, "dgCMatrix")) {
    abort_bad_arg(arg,
      message = "must be a {.cls dgCMatrix} when it is a sparse matrix, not a {.cls {class(data)[1]}}.",
      .hint = "Convert it with {.code methods::as(x, \"dMatrix\") |> methods::as(\"generalMatrix\") |> methods::as(\"CsparseMatrix\")}."
    )
  }
  if (nrow(data) < 2L || ncol(data) < 2L) {
    abort_bad_arg(arg, message = "must have at least two rows and two columns.")
  }
  if (identical(na_method, "pairwise")) {
    input <- arg
    abort_bad_arg("na_method",
      message = "cannot be {.val pairwise} because {.arg {input}} is sparse, and sparse input must have complete data."
    )
  }
  if (!all(is.finite(data@x))) {
    abort_bad_arg(arg, message = "must not contain missing or infinite values when it is sparse.")
  }
  data
}

# Passes n_threads to a threshold kernel that takes it.
.mc_threaded_kernel <- function(kernel_threshold, n_threads) {
  if (is.null(kernel_threshold) || !("n_threads" %in% names(formals(kernel_threshold)))) {
    return(kernel_threshold)
  }
  function(x, threshold, diag) {
    kernel_threshold(x, threshold = threshold, diag = diag, n_threads = as.integer(n_threads))
  }
}

.mc_with_omp_threads <- function(n_threads,
                                 code) {
  prev_threads <- .mc_prepare_omp_threads(
    n_threads
  )
  if (!is.null(prev_threads)) {
    on.exit(.mc_exit_omp_threads(prev_threads), add = TRUE)
  }
  force(code)
}

.mc_prepare_corr_output <- function(output = c("matrix", "sparse", "edge_list"),
                                    threshold = 0,
                                    diag = TRUE,
                                    thresholded = FALSE) {
  validate <- if (isTRUE(thresholded)) {
    .mc_validate_thresholded_output_request
  } else {
    .mc_validate_output_args
  }
  validate(output = output, threshold = threshold, diag = diag)
}

.mc_structure_corr_matrix <- function(mat, class_name, method, description,
                                      diagnostics = NULL, thresholds = NULL,
                                      correct = NULL, dimnames = NULL,
                                      symmetric = NULL,
                                      extra_attrs = NULL,
                                      classes = c(class_name, "matrix")) {
  if (!is.null(dimnames)) {
    dimnames(mat) <- dimnames
  }
  symmetric_flag <- symmetric
  if (is.null(symmetric_flag)) {
    symmetric_flag <- isTRUE(nrow(mat) == ncol(mat)) &&
      isTRUE(isSymmetric(mat, check.attributes = FALSE))
  }
  keep_classes <- setdiff(
    classes,
    c(class_name, "matrix", "corr_matrix", "corr_result")
  )
  .mc_new_corr_matrix(
    mat = mat,
    estimator_class = class_name,
    method = method,
    description = description,
    output = "matrix",
    threshold = 0,
    diag = TRUE,
    diagnostics = diagnostics,
    ci = attr(mat, "ci", exact = TRUE),
    conf.level = attr(mat, "conf.level", exact = TRUE),
    symmetric = symmetric_flag,
    extra_attrs = c(
      list(
        thresholds = thresholds,
        correct = correct
      ),
      extra_attrs %||% list()
    ),
    extra_classes = keep_classes
  )
}

.mc_finalize_corr_result <- function(mat,
                                     class_name,
                                     method,
                                     description,
                                     output_cfg,
                                     diagnostics = NULL,
                                     dimnames = NULL,
                                     symmetric = NULL,
                                     extra_attrs = NULL,
                                     classes = c(class_name, "matrix")) {
  out <- .mc_structure_corr_matrix(
    mat = mat,
    class_name = class_name,
    method = method,
    description = description,
    diagnostics = diagnostics,
    dimnames = dimnames,
    symmetric = symmetric,
    extra_attrs = extra_attrs,
    classes = classes
  )

  .mc_finalize_corr_output_fast(
    out,
    output = output_cfg$output,
    threshold = output_cfg$threshold,
    diag = output_cfg$diag
  )
}

.mc_finalize_edge_list_zero_threshold <- function(triplets,
                                                  estimator_class,
                                                  method,
                                                  description,
                                                  source_dim,
                                                  source_dimnames = NULL,
                                                  diag = TRUE,
                                                  diagnostics = NULL,
                                                  ci = NULL,
                                                  conf.level = NULL,
                                                  symmetric = TRUE,
                                                  package_name = "matrixCorr",
                                                  extra_attrs = list()) {
  out <- .mc_new_corr_edge_list(
    df = .mc_triplets_to_edge_list(triplets, dimnames = source_dimnames),
    estimator_class = estimator_class,
    method = method,
    description = description,
    threshold = 0,
    diag = diag,
    diagnostics = diagnostics,
    ci = ci,
    conf.level = conf.level,
    source_dim = source_dim,
    source_dimnames = source_dimnames,
    symmetric = symmetric,
    package_name = package_name,
    extra_attrs = extra_attrs
  )

  attr(out, "matrixCorr_meta") <- list(
    source_class = estimator_class,
    method = method,
    description = description,
    package = package_name,
    diagnostics = diagnostics
  )
  out
}

.mc_try_direct_triplet_output <- function(input,
                                          output_cfg,
                                          kernel_threshold,
                                          estimator_class,
                                          method,
                                          description,
                                          na_method = "error",
                                          ci = FALSE,
                                          has_inference = FALSE,
                                          pairwise = FALSE,
                                          symmetric = TRUE,
                                          diagnostics = NULL,
                                          conf.level = NULL,
                                          extra_attrs = list()) {
  # Matrix output has no direct route.
  if (identical(output_cfg$output, "matrix") || is.null(kernel_threshold)) {
    return(NULL)
  }

  source_dim <- as.integer(c(ncol(input$data), ncol(input$data)))
  can_use_error_no_ci <- identical(na_method, "error") &&
    isFALSE(ci) &&
    isFALSE(has_inference) &&
    !isTRUE(pairwise)

  if (identical(output_cfg$output, "edge_list") &&
      isTRUE(output_cfg$threshold == 0) &&
      isTRUE(can_use_error_no_ci)) {
    trip <- kernel_threshold(
      input$data,
      threshold = 0,
      diag = output_cfg$diag
    )
    return(.mc_finalize_edge_list_zero_threshold(
      triplets = trip,
      estimator_class = estimator_class,
      method = method,
      description = description,
      source_dim = source_dim,
      source_dimnames = input$dimnames,
      diag = output_cfg$diag,
      diagnostics = diagnostics,
      conf.level = conf.level,
      symmetric = symmetric,
      extra_attrs = extra_attrs
    ))
  }

  if (.mc_supports_direct_threshold_path(
    method = method,
    na_method = na_method,
    ci = ci,
    output = output_cfg$output,
    threshold = output_cfg$threshold,
    pairwise = isTRUE(pairwise),
    has_ci = ci,
    has_inference = has_inference,
    symmetric = symmetric
  )) {
    trip <- kernel_threshold(
      input$data,
      threshold = output_cfg$threshold,
      diag = output_cfg$diag
    )
    return(.mc_finalize_triplets_output(
      triplets = trip,
      output = output_cfg$output,
      estimator_class = estimator_class,
      method = method,
      description = description,
      threshold = output_cfg$threshold,
      diag = output_cfg$diag,
      source_dim = source_dim,
      source_dimnames = input$dimnames,
      diagnostics = diagnostics,
      conf.level = conf.level,
      symmetric = symmetric,
      extra_attrs = extra_attrs
    ))
  }

  NULL
}

.mc_pairwise_ci_attr <- function(result,
                                 pairwise,
                                 colnames,
                                 conf_level_name = "conf_level") {
  list(
    est = .mc_set_matrix_dimnames(unclass(result), colnames),
    lwr.ci = .mc_set_matrix_dimnames(unclass(pairwise$lwr), colnames),
    upr.ci = .mc_set_matrix_dimnames(unclass(pairwise$upr), colnames),
    conf.level = pairwise[[conf_level_name]]
  )
}

# Interval labels that take their spread from the data rather than from a
# normal theory standard error. Results with these labels report no p-value.
.mc_resampling_ci_labels <- c("jackknife_fisher_z", "subject_jackknife_fisher_z",
                              "jackknife_fisher_z_bicor", "jackknife_log_ratio", "percentile_bootstrap", "bca_bootstrap")

.mc_is_resampling_ci <- function(label) {
  is.character(label) && length(label) == 1L && label %in% .mc_resampling_ci_labels
}

.mc_printed_ci_method <- function(x, default) {
  used <- attr(x, "ci_method", exact = TRUE)
  if (.mc_is_resampling_ci(used)) used else default
}

# Checks `n_boot` and `seed` for the bootstrap interval methods. They have no
# effect on the other methods, so a value supplied for one of those gives a
# warning rather than being ignored.
.mc_bootstrap_settings <- function(ci_method, n_boot, seed, n_boot_given, seed_given) {
  bootstrap <- ci_method %in% c("percentile", "bca")
  if (!bootstrap) {
    unused <- c("n_boot", "seed")[c(n_boot_given, seed_given)]
    if (length(unused)) {
      cli::cli_warn(
        "{.arg {unused}} {?has/have} no effect unless {.arg ci_method} is {.val percentile} or {.val bca}."
      )
    }
    return(NULL)
  }
  n_boot <- check_scalar_int_pos(n_boot, arg = "n_boot")
  if (n_boot < 2L) abort_bad_arg("n_boot", message = "must be at least 2.")
  seed <- if (is.null(seed)) sample.int(.Machine$integer.max, 1L) else
    check_scalar_int_pos(seed, arg = "seed")
  list(accelerated = identical(ci_method, "bca"), n_boot = as.integer(n_boot),
       seed = as.integer(seed),
       label = if (identical(ci_method, "bca")) "bca_bootstrap" else "percentile_bootstrap")
}

.mc_bootstrap_status_levels <- c(
  "ok",
  "fewer than two finite bootstrap replicates",
  "all bootstrap replicates are equal",
  "no bootstrap replicate on one side of the estimate",
  "a jackknife value is not finite",
  "all jackknife values are equal",
  "the acceleration makes the adjustment singular",
  "too few bootstrap replicates for the adjusted level",
  "the lower limit exceeds the upper limit",
  "the estimate is not defined"
)

# Percentile or BCa limits for every pair of columns, with the bootstrap
# diagnostics. One warning summarises the pairs without limits.
.mc_pair_bootstrap <- function(mat, concordance, settings, conf_level) {
  fit <- pair_bootstrap_ci_cpp(
    mat, concordance = concordance, accelerated = settings$accelerated,
    n_boot = settings$n_boot, conf_level = conf_level, seed = settings$seed
  )
  dn <- dimnames(mat)[c(2L, 2L)]
  named <- function(m) {
    dimnames(m) <- dn
    m
  }
  # Undefined limits are NA, as for the other interval methods.
  undefined <- function(m) {
    m[is.nan(m)] <- NA_real_
    m
  }
  status <- matrix(.mc_bootstrap_status_levels[fit$status + 1L], nrow(fit$status))
  off <- row(status) != col(status)
  status[!off] <- NA_character_
  .mc_warn_bootstrap_failures(status[off & upper.tri(status)], settings$accelerated)
  valid <- fit$n_boot_valid
  valid[!off] <- NA_integer_
  diagnostics <- list(n_boot = settings$n_boot, seed = settings$seed,
                      n_boot_valid = named(valid), status = named(status))
  if (settings$accelerated) {
    diagnostics$bias_correction <- named(undefined(fit$bias_correction))
    diagnostics$acceleration <- named(undefined(fit$acceleration))
  }
  list(lwr = undefined(fit$lwr), upr = undefined(fit$upr), bootstrap = diagnostics)
}

# One warning summarises the pairs whose bootstrap limits are NA.
.mc_warn_bootstrap_failures <- function(status, accelerated) {
  failed <- status != "ok"
  if (any(failed)) {
    reasons <- table(status[failed])
    cli::cli_warn(c(
      "{if (accelerated) 'BCa' else 'Percentile'} limits are NA for {sum(failed)} pair{?s}.",
      stats::setNames(.mc_literal(paste0(names(reasons), " (", as.integer(reasons), ")")),
                      rep("i", length(reasons)))
    ))
  }
  invisible(NULL)
}

# Positions of the entries a thresholded result stores, in storage order: the
# rows of an edge list, or the stored entries of a sparse matrix.
.mc_stored_positions <- function(x) {
  if (inherits(x, "corr_edge_list")) {
    pairs <- .mc_edge_indexed_pairs(x)
    return(list(i = as.integer(pairs$i), j = as.integer(pairs$j)))
  }
  list(i = x@i + 1L, j = rep.int(seq_len(ncol(x)), diff(x@p)))
}

# Stores interval limits for the entries of a thresholded result. `lwr` and
# `upr` follow .mc_stored_positions(). An edge list gains columns lwr and upr;
# a sparse result keeps sparse matrices of limits with its own pattern. `meta`
# holds the other elements of attr(x, "ci").
.mc_set_stored_ci <- function(x, lwr, upr, meta) {
  if (inherits(x, "corr_edge_list")) {
    x$lwr <- as.numeric(lwr)
    x$upr <- as.numeric(upr)
    ci <- meta
  } else {
    pattern <- function(values) {
      out <- x
      # Slots of the Matrix sparse classes; any other attribute is dropped.
      slots <- c("i", "j", "p", "x", "Dim", "Dimnames", "factors", "uplo", "diag")
      own <- setdiff(names(attributes(out)), c(slots, "class"))
      for (name in own) attr(out, name) <- NULL
      out@x <- as.numeric(values)
      out
    }
    ci <- c(list(lwr.ci = pattern(lwr), upr.ci = pattern(upr)), meta)
  }
  attr(x, "ci") <- ci
  attr(x, "conf.level") <- meta$conf.level
  x
}

# Interval limits of a thresholded result as matrices indexed by position:
# the stored matrices of a sparse result or of a matrix result, or sparse
# matrices built from the lwr and upr columns of an edge list. NULL when the
# result carries no limits.
.mc_ci_limit_matrices <- function(x) {
  ci <- attr(x, "ci", exact = TRUE)
  if (!is.list(ci)) return(NULL)
  if (inherits(x, "corr_edge_list") && all(c("lwr", "upr") %in% names(x))) {
    pos <- .mc_stored_positions(x)
    dm <- .mc_corr_dim(x)
    dn <- .mc_corr_dimnames(x)
    # A symmetric result lists each pair once, so its limits are mirrored.
    mirror <- if (isTRUE(attr(x, "corr_symmetric", exact = TRUE))) which(pos$i != pos$j) else integer()
    limits <- function(values) {
      values <- as.numeric(values)
      Matrix::sparseMatrix(i = c(pos$i, pos$j[mirror]), j = c(pos$j, pos$i[mirror]),
                           x = c(values, values[mirror]), dims = dm, dimnames = dn)
    }
    return(list(lwr = limits(x$lwr), upr = limits(x$upr)))
  }
  lwr <- ci$lwr.ci %||% ci$lwr
  upr <- ci$upr.ci %||% ci$upr
  if (!.mc_is_limit_matrix(lwr) || !.mc_is_limit_matrix(upr)) return(NULL)
  list(lwr = lwr, upr = upr)
}

.mc_is_limit_matrix <- function(x) {
  is.matrix(x) || (isS4(x) && inherits(x, "Matrix"))
}

# Turns the dense limits of a thresholded result into the stored form of
# .mc_set_stored_ci(), keeping the limits of the retained entries.
.mc_compact_ci <- function(x) {
  ci <- attr(x, "ci", exact = TRUE)
  if (!is.list(ci) || !is.matrix(ci$lwr.ci)) return(x)
  pos <- .mc_stored_positions(x)
  at <- cbind(pos$i, pos$j)
  meta <- ci[setdiff(names(ci), c("est", "lwr.ci", "upr.ci", "bootstrap"))]
  if (is.list(ci$bootstrap)) {
    meta$bootstrap <- .mc_compact_bootstrap(ci$bootstrap, x, pos)
  }
  .mc_set_stored_ci(x, ci$lwr.ci[at], ci$upr.ci[at], meta)
}

# Bootstrap diagnostics of the retained pairs off the diagonal, one row each.
.mc_compact_bootstrap <- function(bootstrap, x, pos) {
  off <- pos$i != pos$j
  at <- cbind(pos$i[off], pos$j[off])
  dn <- .mc_corr_dimnames(x)
  label <- function(index, names) if (is.null(names)) as.character(index) else names[index]
  pairs <- data.frame(row = label(at[, 1L], dn[[1L]]), col = label(at[, 2L], dn[[2L]]),
                      stringsAsFactors = FALSE)
  for (name in c("n_boot_valid", "status", "bias_correction", "acceleration")) {
    if (is.matrix(bootstrap[[name]])) pairs[[name]] <- bootstrap[[name]][at]
  }
  list(n_boot = bootstrap$n_boot, seed = bootstrap$seed, pairs = pairs)
}

# Adds interval limits to a thresholded result of complete data, computing
# them only for the retained pairs. `pair_limits(data, i, j, r)` takes 1-based
# columns of `data` with i < j and returns list(lwr, upr, bootstrap), where
# bootstrap is NULL or a data frame of diagnostics for the pairs. Entries on
# the diagonal take `diag_limit`. `offset` maps the row and column positions of
# the result to columns of `data`.
.mc_attach_pair_ci <- function(x, data, pair_limits, meta, diag_limit = NaN,
                               offset = c(0L, 0L)) {
  pos <- .mc_stored_positions(x)
  value <- if (inherits(x, "corr_edge_list")) as.numeric(x$value) else as.numeric(x@x)
  lwr <- upr <- rep(diag_limit, length(value))
  off <- which(pos$i + offset[1L] != pos$j + offset[2L])
  if (length(off)) {
    a <- pos$i[off] + offset[1L]
    b <- pos$j[off] + offset[2L]
    fit <- pair_limits(data, pmin(a, b), pmax(a, b), value[off])
    lwr[off] <- fit$lwr
    upr[off] <- fit$upr
    if (!is.null(fit$bootstrap)) {
      dn <- .mc_corr_dimnames(x)
      label <- function(index, names) if (is.null(names)) as.character(index) else names[index]
      pairs <- data.frame(row = label(pos$i[off], dn[[1L]]), col = label(pos$j[off], dn[[2L]]),
                          stringsAsFactors = FALSE)
      meta$bootstrap$pairs <- cbind(pairs, fit$bootstrap)
    }
  } else if (!is.null(meta$bootstrap)) {
    meta$bootstrap$pairs <- data.frame(row = character(), col = character(),
                                       stringsAsFactors = FALSE)
  }
  .mc_set_stored_ci(x, lwr, upr, meta)
}

# The z transform is unbounded at one, and rounding dominates very close to it.
.mc_jackknife_z <- function(r) {
  r[!is.finite(r) | abs(r) >= 1 - 1e-12] <- NA_real_
  atanh(r)
}

# Jackknife limits on the Fisher z scale. `se` holds the standard errors on that
# scale, and `n` the number of independent units.
.mc_jackknife_limits <- function(est, se, n, conf_level) {
  est <- unclass(est)
  spread <- stats::qt((1 - conf_level) / 2, pmax(n - 1, 1), lower.tail = FALSE) * se
  # Without any spread there is no interval, as for a constant column.
  spread[is.nan(spread) | spread <= 1e-12] <- NA_real_
  centre <- est
  centre[] <- NA_real_
  inside <- is.finite(est) & abs(est) < 1
  centre[inside] <- atanh(est[inside])
  attributes(centre) <- NULL
  dim(centre) <- dim(est)
  list(lwr = tanh(centre - spread), upr = tanh(centre + spread))
}

# Delete-one-unit jackknife standard errors. `without` has one row per unit and
# one column per coefficient. A unit that does not contribute to a coefficient
# leaves it unchanged, and `n` counts the units that do contribute.
.mc_jackknife_se <- function(full, without, n) {
  change <- sweep(without, 2L, full)
  out <- sqrt(pmax((n - 1) / n * (colSums(change^2) - colSums(change)^2 / n), 0))
  out[!is.finite(out) | n <= 3] <- NA_real_
  out
}

# Jackknife limits on the log scale for positive ratios. The standard error is
# returned on the ratio scale.
.mc_log_jackknife <- function(full, without, n, conf_level) {
  positive_log <- function(x) {
    x[!is.finite(x) | x <= 0] <- NA_real_
    log(x)
  }
  centre <- positive_log(full)
  se <- .mc_jackknife_se(centre, positive_log(without), n)
  spread <- stats::qt((1 - conf_level) / 2, pmax(n - 1, 1), lower.tail = FALSE) * se
  list(lwr = exp(centre - spread), upr = exp(centre + spread), se = full * se)
}

.mc_ci_attr <- function(x) {
  attr(x, "ci", exact = TRUE)
}

.mc_inference_attr <- function(x) {
  attr(x, "inference", exact = TRUE)
}

.mc_corr_wrapper <- function(data,
                             dots,
                             na_method,
                             na_method_missing,
                             ci,
                             conf_level,
                             n_threads,
                             output,
                             threshold,
                             diag,
                             estimator_class,
                             method,
                             description,
                             kernel_matrix,
                             kernel_pairwise = NULL,
                             kernel_threshold = NULL,
                             min_n = 2L,
                             symmetric = TRUE,
                             thresholded_output = TRUE,
                             structure_matrix = NULL,
                             structure_matrix_fast = NULL,
                             ci_label = NULL,
                             threshold_rule = NULL,
                             allow_sparse = FALSE,
                             pair_ci = NULL,
                             small_sample_label = NULL) {
  output_cfg <- .mc_prepare_corr_output(
    output = output,
    threshold = threshold,
    diag = diag,
    thresholded = thresholded_output
  )

  na_cfg <- .mc_resolve_corr_na(
    na_method = na_method,
    dots = dots,
    na_method_missing = na_method_missing,
    allowed = c("error", "pairwise", "complete")
  )

  if (!isFALSE(ci)) {
    check_bool(ci, arg = "ci")
    check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  } else if (!is.logical(ci) || length(ci) != 1L || is.na(ci)) {
    check_bool(ci, arg = "ci")
  }

  input <- .mc_prepare_corr_input(data, na_cfg = na_cfg, min_n = min_n,
                                  allow_sparse = allow_sparse)
  diagnostics <- NULL
  ci_attr <- NULL

  # A rule sets the threshold from the prepared data. It may also return the
  # retained triplets, which the direct route then uses as they are.
  rule <- NULL
  if (!is.null(threshold_rule)) {
    rule <- threshold_rule(input$data, na_cfg$na_method, output_cfg$diag)
    output_cfg$threshold <- rule$threshold
    output_cfg$thresholded <- !identical(output_cfg$output, "matrix")
    if (!is.null(rule$triplets)) {
      kernel_threshold <- function(x, threshold, diag) rule$triplets
    }
  }

  # Thresholded output with `pair_ci` stores limits for the retained pairs
  # only. With complete data they are computed for those pairs alone.
  pairwise_na <- identical(na_cfg$na_method, "pairwise")
  stored_ci <- isTRUE(ci) && !is.null(pair_ci) && !identical(output_cfg$output, "matrix")
  direct_ci <- stored_ci && !pairwise_na

  out <- .mc_with_omp_threads(
    n_threads,
    {
      direct <- .mc_try_direct_triplet_output(
        input = input,
        output_cfg = output_cfg,
        kernel_threshold = .mc_threaded_kernel(kernel_threshold, n_threads),
        estimator_class = estimator_class,
        method = method,
        description = description,
        # Sparse input and listwise deletion leave complete data, so they take
        # the direct route as data without missing values do.
        na_method = if (pairwise_na) "pairwise" else "error",
        ci = if (direct_ci) FALSE else ci,
        has_inference = FALSE,
        pairwise = pairwise_na,
        symmetric = symmetric,
        diagnostics = input$diagnostics
      )
      if (!is.null(direct)) {
        if (direct_ci) {
          direct <- .mc_attach_pair_ci(direct, input$data, pair_ci$limits, pair_ci$meta,
                                       diag_limit = pair_ci$diag_limit)
        }
        direct
      } else {
        if (!identical(na_cfg$na_method, "pairwise") && !isTRUE(ci)) {
          result <- kernel_matrix(input$data)
        } else {
          if (is.null(kernel_pairwise)) {
            abort_internal("Pairwise kernel is required for pairwise missingness or confidence intervals.")
          }
          pairwise <- kernel_pairwise(
            input$data,
            return_ci = ci,
            conf_level = conf_level
          )
          if (pairwise_na && !is.null(small_sample_label)) {
            pairwise <- .mc_small_pairs_na(pairwise, small_sample_label)
          }
          result <- pairwise$est
          diagnostics <- list(
            n_complete = .mc_set_matrix_dimnames(pairwise$n_complete, input$colnames)
          )
          if (isTRUE(ci)) {
            ci_attr <- .mc_pairwise_ci_attr(result, pairwise, input$colnames)
            ci_attr$ci.method <- ci_label
            ci_attr$bootstrap <- pairwise$bootstrap
          }
        }

        diagnostics <- .mc_merge_diagnostics(diagnostics, input$diagnostics)

        if (identical(output_cfg$output, "matrix") &&
            is.null(diagnostics) &&
            is.null(ci_attr) &&
            !is.null(structure_matrix_fast)) {
          structure_matrix_fast(
            mat = result,
            dimnames = input$dimnames
          )
        } else {
          if (!is.null(structure_matrix)) {
            out <- structure_matrix(
              mat = result,
              dimnames = input$dimnames,
              diagnostics = diagnostics,
              ci_attr = ci_attr,
              conf_level = if (!is.null(ci_attr)) conf_level else NULL
            )
          } else {
            out <- .mc_structure_corr_matrix(
              result,
              class_name = estimator_class,
              method = method,
              description = description,
              symmetric = symmetric,
              diagnostics = diagnostics,
              dimnames = input$dimnames,
              extra_attrs = if (!is.null(ci_attr)) {
                list(
                  ci = ci_attr,
                  conf.level = conf_level
                )
              }
            )
          }

          filter_threshold <- output_cfg$threshold
          if (!is.null(rule$triplets) && !identical(output_cfg$output, "matrix")) {
            # Keep exactly the pairs the rule selected. The dense kernel can
            # differ from the blockwise one in the last bits, so filtering by
            # value at the cutoff could drop a selected pair.
            out <- .mc_zero_unselected(out, rule$triplets)
            filter_threshold <- .Machine$double.xmin
          }
          out <- .mc_finalize_corr_output_fast(
            out,
            output = output_cfg$output,
            threshold = filter_threshold,
            diag = output_cfg$diag
          )
          attr(out, "threshold") <- output_cfg$threshold
          if (stored_ci) out <- .mc_compact_ci(out)
          out
        }
      }
    }
  )
  out <- .mc_finish_gram_fit(out, estimator_class, na_cfg$na_method, nrow(input$data), output_cfg)
  for (name in names(rule$attrs)) attr(out, name) <- rule$attrs[[name]]
  if (!pairwise_na && !is.null(small_sample_label)) {
    out <- .mc_small_sample_na(out, nrow(input$data), small_sample_label)
  }
  out
}

.mc_finish_gram_fit <- function(out, estimator_class, na_method, n_complete, output_cfg) {
  psd_spec <- .mc_psd_gram_spec(estimator_class, na_method)
  if (!is.null(psd_spec)) {
    out <- .mc_stamp_psd(
      out,
      status = psd_spec$status,
      reason = psd_spec$reason,
      output = output_cfg$output,
      threshold = output_cfg$threshold,
      diag = output_cfg$diag
    )
  }
  attr(out, "na_method") <- na_method
  if (!identical(na_method, "pairwise")) {
    attr(out, "n_complete") <- n_complete
  }
  out
}

.mc_inference_corr_wrapper <- function(data,
                                       na_method,
                                       ci = FALSE,
                                       p_value = FALSE,
                                       conf_level = 0.95,
                                       n_threads = getOption("matrixCorr.threads", 1L),
                                       output = c("matrix", "sparse", "edge_list"),
                                       threshold = 0,
                                       diag = TRUE,
                                       estimator_class,
                                       method,
                                       description,
                                       kernel_matrix,
                                       kernel_pairwise = NULL,
                                       kernel_threshold = NULL,
                                       payload_builder = NULL,
                                       min_n = 2L,
                                       direct_method = method,
                                       symmetric = TRUE,
                                       extra_attrs = list(),
                                       n_boot = NULL,
                                       seed = NULL,
                                       arg_data = "data") {
  output_cfg <- .mc_validate_thresholded_output_request(
    output = output,
    threshold = threshold,
    diag = diag
  )
  na_method <- .mc_match_arg(na_method, c("error", "pairwise", "complete"))
  check_bool(ci, arg = "ci")
  check_bool(p_value, arg = "p_value")
  needs_ci <- isTRUE(ci)
  needs_p_value <- isTRUE(p_value)
  needs_bootstrap <- needs_ci
  if (needs_bootstrap) {
    check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
    n_boot <- check_scalar_int_pos(n_boot %||% 500L, arg = "n_boot")
    if (!is.null(seed)) {
      seed <- check_scalar_int_pos(seed, arg = "seed")
    }
  } else {
    conf_level <- 0.95
    n_boot <- n_boot %||% 500L
    seed <- NULL
  }
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")

  numeric_data <- if (identical(na_method, "error")) {
    validate_corr_input(data)
  } else {
    validate_corr_input(data, check_na = FALSE)
  }
  diagnostics_extra <- NULL
  if (identical(na_method, "complete")) {
    cc <- .mc_complete_case_matrix(numeric_data, min_n = min_n, arg = arg_data)
    numeric_data <- cc$data
    diagnostics_extra <- cc$diagnostics
  }
  colnames_data <- colnames(numeric_data)
  dn <- if (is.null(colnames_data)) NULL else .mc_square_dimnames(colnames_data)
  psd_spec <- .mc_psd_gram_spec(estimator_class, na_method)

  out <- .mc_with_omp_threads(
    n_threads,
    {
      direct <- .mc_try_direct_triplet_output(
        input = list(data = numeric_data, dimnames = dn),
        output_cfg = output_cfg,
        kernel_threshold = if (is.null(kernel_threshold)) {
          NULL
        } else {
          function(x, threshold, diag) {
            kernel_threshold(
              x,
              threshold = threshold,
              diag = diag,
              n_threads = n_threads
            )
          }
        },
        estimator_class = estimator_class,
        method = direct_method,
        description = description,
        # Listwise deletion leaves complete data, so it takes the direct
        # route as data without missing values do.
        na_method = if (identical(na_method, "complete")) "error" else na_method,
        ci = ci,
        has_inference = needs_p_value,
        pairwise = identical(na_method, "pairwise"),
        symmetric = symmetric,
        diagnostics = diagnostics_extra
      )
      if (!is.null(direct) && identical(na_method, "complete")) {
        # Listwise deletion keeps the method label of the matrix route.
        attr(direct, "method") <- method
        meta <- attr(direct, "matrixCorr_meta", exact = TRUE)
        if (is.list(meta) && !is.null(meta$method)) {
          meta$method <- method
          attr(direct, "matrixCorr_meta") <- meta
        }
      }
      if (!is.null(direct)) {
        direct
      } else {
        use_pairwise_kernel <- identical(na_method, "pairwise")
        if (!isTRUE(use_pairwise_kernel)) {
          est <- kernel_matrix(numeric_data, n_threads = n_threads)
        } else {
          if (is.null(kernel_pairwise)) {
            abort_internal("Pairwise kernel is required when {.arg na_method} is {.val pairwise}.")
          }
          est <- kernel_pairwise(numeric_data, n_threads = n_threads)
        }

        est <- .mc_set_matrix_dimnames(est, colnames_data)
        payload <- NULL
        if ((isTRUE(ci) || isTRUE(p_value)) && !is.null(payload_builder)) {
          payload <- payload_builder(
            numeric_data,
            est = est,
            ci = ci,
            p_value = p_value,
            conf_level = conf_level,
            n_boot = n_boot,
            seed = seed
          )
        }

        diagnostics <- .mc_merge_diagnostics(
          if (is.null(payload)) NULL else payload$diagnostics,
          diagnostics_extra
        )

        out <- .mc_structure_corr_matrix(
          est,
          class_name = estimator_class,
          method = method,
          description = description,
          symmetric = symmetric,
          diagnostics = diagnostics,
          dimnames = dn,
          extra_attrs = c(
            extra_attrs,
            if (!is.null(payload) && !is.null(payload$ci)) {
              list(
                ci = payload$ci,
                conf.level = conf_level,
                n_boot = n_boot
              )
            },
            if (!is.null(payload) && !is.null(payload$inference)) {
              list(inference = payload$inference)
            }
          )
        )

        .mc_finalize_corr_output_fast(
          out,
          output = output_cfg$output,
          threshold = output_cfg$threshold,
          diag = output_cfg$diag
        )
      }
    }
  )
  if (!is.null(psd_spec)) {
    out <- .mc_stamp_psd(
      out,
      status = psd_spec$status,
      reason = psd_spec$reason,
      output = output_cfg$output,
      threshold = output_cfg$threshold,
      diag = output_cfg$diag
    )
  }
  out
}

# With fewer than three observations a Pearson or rank correlation is +-1 for
# any two distinct columns and carries no information, and no interval exists.
# Off-diagonal coefficients and limits are set to NA with a warning, so a
# workflow records the problem instead of reporting a perfect correlation.
# `n_rows` counts the rows that were used, or is NULL when pairs differ.
.mc_small_sample_na <- function(res, n_rows, label) {
  if (is.null(n_rows) || is.na(n_rows) || n_rows >= 3L) return(res)
  cli::cli_warn(
    "{label} needs at least three complete observations; found {n_rows}. Off-diagonal coefficients are returned as NA."
  )
  # The columns of two different matrices have no diagonal.
  square <- !isFALSE(attr(res, "corr_symmetric", exact = TRUE))
  if (is.matrix(res)) {
    keep <- attributes(res)
    m <- unclass(res)
    off <- if (square) row(m) != col(m) else rep(TRUE, length(m))
    m[off] <- NA_real_
    attributes(m) <- keep
    res <- m
    ci <- attr(res, "ci", exact = TRUE)
    if (is.list(ci)) {
      for (k in c("est", "lwr.ci", "upr.ci")) {
        if (is.matrix(ci[[k]])) ci[[k]][off] <- NA_real_
      }
      attr(res, "ci") <- ci
    }
  } else {
    pos <- .mc_stored_positions(res)
    off <- !square | pos$i != pos$j
    if (inherits(res, "corr_edge_list")) {
      res$value[off] <- NA_real_
      for (k in intersect(c("lwr", "upr"), names(res))) res[[k]][off] <- NA_real_
    } else {
      res@x[off] <- NA_real_
    }
  }
  res
}

# The same rule for pairwise deletion, where each pair has its own rows.
.mc_small_pairs_na <- function(pairwise, label) {
  few <- pairwise$n_complete < 3
  diag(few) <- FALSE
  if (!any(few)) return(pairwise)
  n_few <- sum(few[upper.tri(few)])
  cli::cli_warn(
    "{label} needs at least three complete observations for each pair; {n_few} pair{?s} {?has/have} fewer. {?Its coefficient is/Their coefficients are} returned as NA."
  )
  for (k in c("est", "lwr", "upr")) {
    if (is.matrix(pairwise[[k]])) pairwise[[k]][few] <- NA_real_
  }
  pairwise
}

# A constant column has no defined correlation, not even with itself. The
# diagonal entry is set to NA, as for Pearson, and NaN entries become NA.
.mc_constant_diag_na <- function(mat, x) {
  x <- as.matrix(x)
  constant <- if (is.double(x)) {
    constant_columns_cpp(x)
  } else {
    vapply(seq_len(ncol(x)), function(j) {
      v <- x[, j]
      v <- v[is.finite(v)]
      length(v) < 2L || all(v == v[1L])
    }, logical(1))
  }
  if (!any(constant) && !is.object(mat) && !anyNA(mat)) return(mat)
  keep <- attributes(mat)
  m <- unclass(mat)
  m[is.nan(m)] <- NA_real_
  if (any(constant) && nrow(m) == ncol(m) && nrow(m) == length(constant)) {
    m[cbind(which(constant), which(constant))] <- NA_real_
  }
  attributes(m) <- keep
  m
}
