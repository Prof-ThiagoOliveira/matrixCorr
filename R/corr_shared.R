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
                                   arg = "data") {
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
  if (is.null(kernel_threshold)) {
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
.mc_resampling_ci_labels <- c("jackknife_fisher_z", "percentile_bootstrap", "bca_bootstrap")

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
  failed <- off & upper.tri(status) & status != "ok"
  if (any(failed)) {
    reasons <- table(status[failed])
    cli::cli_warn(c(
      "{if (settings$accelerated) 'BCa' else 'Percentile'} limits are NA for {sum(failed)} pair{?s}.",
      stats::setNames(paste0(names(reasons), " (", as.integer(reasons), ")"),
                      rep("i", length(reasons)))
    ))
  }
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
  spread[is.nan(spread)] <- NA_real_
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
                             ci_label = NULL) {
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

  input <- .mc_prepare_corr_input(data, na_cfg = na_cfg, min_n = min_n)
  diagnostics <- NULL
  ci_attr <- NULL

  out <- .mc_with_omp_threads(
    n_threads,
    {
      direct <- .mc_try_direct_triplet_output(
        input = input,
        output_cfg = output_cfg,
        kernel_threshold = kernel_threshold,
        estimator_class = estimator_class,
        method = method,
        description = description,
        na_method = na_cfg$na_method,
        ci = ci,
        has_inference = FALSE,
        pairwise = identical(na_cfg$na_method, "pairwise"),
        symmetric = symmetric
      )
      if (!is.null(direct)) {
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

          .mc_finalize_corr_output_fast(
            out,
            output = output_cfg$output,
            threshold = output_cfg$threshold,
            diag = output_cfg$diag
          )
        }
      }
    }
  )
  .mc_finish_gram_fit(out, estimator_class, na_cfg$na_method, nrow(input$data), output_cfg)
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
  na_method <- match.arg(na_method, c("error", "pairwise", "complete"))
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
        na_method = na_method,
        ci = ci,
        has_inference = needs_p_value,
        pairwise = identical(na_method, "pairwise"),
        symmetric = symmetric
      )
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
