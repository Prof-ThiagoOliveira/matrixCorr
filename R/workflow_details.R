# Report native metadata without reapplying estimator eligibility rules.
.mc_fit_field <- function(fit, name) {
  diagnostics <- attr(fit, "diagnostics", exact = TRUE) %||%
    (if (is.list(fit)) fit[["diagnostics", exact = TRUE]])
  attr(fit, name, exact = TRUE) %||%
    (if (is.list(fit)) fit[[name, exact = TRUE]]) %||%
    (if (is.list(diagnostics)) diagnostics[[name, exact = TRUE]])
}

.mc_pair_field <- function(value, rows, fit) {
  if (is.matrix(value)) {
    if (identical(dim(value), c(1L, 1L))) return(rep(value[1L, 1L], length(rows$estimate)))
    dn <- dimnames(value) %||% .mc_corr_dimnames(fit)
    i <- match(rows$item1, dn[[1L]] %||% as.character(seq_len(nrow(value))))
    j <- match(rows$item2, dn[[2L]] %||% as.character(seq_len(ncol(value))))
    result <- value[cbind(i, j)]
    # Bland-Altman is directional, but its sample and variance fields are symmetric.
    if (inherits(fit, "ba_repeated_matrix")) {
      take <- is.na(result)
      result[take] <- value[cbind(j[take], i[take])]
    }
    return(unname(result))
  }
  if (is.atomic(value) && length(value) == 1L) return(rep(unname(value), length(rows$estimate)))
  NULL
}

.mc_sample_policy <- function(fit, task) {
  policy <- .mc_fit_field(fit, "na_method")
  if (is.null(policy) && !is.null(fit)) {
    default <- formals(get(task$fun, mode = "function"))$na_method
    if (!is.null(default)) {
      choices <- eval(default, baseenv())
      given <- task$args$na_method %||% task$args$check_na %||% choices[1L]
      if (is.logical(given)) given <- if (isTRUE(given)) "error" else "pairwise"
      policy <- choices[pmatch(given[1L], choices)]
    } else if (task$estimator %in% c("ba", "ba_rm", "ccc_rm_reml", "icc_rm_reml",
                                     "ccc_rm_ustat", "agreement_rm_avg", "agreement_rm_visit")) {
      policy <- "omit_missing"
    }
  }
  policy <- policy %||% NA_character_
  scope <- if (task$estimator %in% c("ba", "ba_rm", "agreement_rm_avg", "agreement_rm_visit")) {
    "matched observations"
  } else if (task$role %in% c("repeated_wide", "repeated_long") || identical(policy, "available")) {
    "model-specific"
  } else if (identical(policy, "pairwise") && !identical(.mc_fit_field(fit, "scope"), "overall")) {
    "pairwise"
  } else if (!is.na(policy)) {
    "complete-case"
  } else {
    NA_character_
  }
  list(na_method = policy, sample_scope = scope)
}

.mc_tidy_details <- function(rows, fit, task) {
  n <- nrow(rows)
  row_names <- attr(rows, "row.names", exact = TRUE)
  rows <- unclass(rows)
  policy <- .mc_sample_policy(fit, task)
  rows$na_method <- rep(policy$na_method, n)
  rows$sample_scope <- rep(policy$sample_scope, n)
  rows$n_input <- rep(task$n_input, n)
  rows$n_prepared <- rep(task$n_prepared %||% NA_integer_, n)
  rows$prepared_layout <- rep(.mc_prepared_layout(task), n)

  for (field in c("n_complete", "n_obs", "n_subjects", "n_raters")) {
    value <- .mc_pair_field(.mc_fit_field(fit, field), rows, fit)
    column <- rows[[field, exact = TRUE]]
    if (is.null(column)) {
      column <- if (is.numeric(value)) as.numeric(value) else rep(NA_real_, n)
    }
    if (!is.null(value)) {
      missing <- is.na(column)
      if (any(missing)) column[missing] <- value[missing]
    }
    rows[[field]] <- column
  }

  if (task$estimator %in% c("pearson", "spearman", "ccc", "icc", "rmcorr")) {
    missing <- is.na(rows$n_obs)
    rows$n_obs[missing] <- rows$n_complete[missing]
    if (task$estimator == "rmcorr") {
      missing <- is.na(rows$n_complete)
      rows$n_complete[missing] <- rows$n_obs[missing]
    }
  }
  if (task$estimator == "icc" && !inherits(fit, "icc_overall")) {
    rows$n_raters <- rep(.mc_fit_field(fit, "k") %||% NA_integer_, n)
    rows$n_subjects <- rows$n_complete
  }
  if (task$estimator == "icc_rm_reml") rows$n_raters <- rep(2L, n)
  if (task$estimator %in% c("multirater_kappa", "gwet_ac", "krippendorff_alpha") &&
      "n_items" %in% names(rows)) rows$n_subjects <- rows$n_items
  raters <- .mc_fit_field(fit, "n_raters")
  if (is.list(raters)) {
    if (isTRUE(raters$min == raters$max)) rows$n_raters <- rep(raters$min, n)
    rows$n_raters_min <- rep(raters$min, n)
    rows$n_raters_max <- rep(raters$max, n)
  }

  if (inherits(fit, "rmcorr_matrix")) {
    rows$lwr <- .mc_pair_field(.mc_fit_field(fit, "conf_low"), rows, fit) %||% rows$lwr
    rows$upr <- .mc_pair_field(.mc_fit_field(fit, "conf_high"), rows, fit) %||% rows$upr
  }
  rows$ci_method <- .mc_workflow_ci_method(fit, task, rows)
  rows <- .mc_tidy_settings(rows, fit, task)

  difference <- rows$statistic %in% c("bias", "loa_lower", "loa_upper")
  rows$scale <- rep(switch(task$estimator,
    hsic = if (isFALSE(rows$normalise[1L])) "raw HSIC" else "normalised HSIC",
    xi = "Chatterjee's xi", dcor = "distance correlation",
    bcdcor = "bias-corrected distance correlation", robust_dcor = "robust distance correlation",
    lancaster = "Lancaster dependence",
    "coefficient"
  ), n)
  rows$scale[difference] <- "measurement difference"
  rows$directional <- difference | task$estimator == "xi"
  rows$measurement_unit <- rep(NA_character_, n)
  if (!is.null(task$measurement_units) && any(difference)) {
    units1 <- task$measurement_units[rows$item1[difference]]
    units2 <- task$measurement_units[rows$item2[difference]]
    rows$measurement_unit[difference] <- ifelse(units1 == units2, units1, NA_character_)
  }
  panel <- task$method_levels %||% task$vars %||% .mc_corr_dimnames(fit)[[1L]]
  rows$panel <- rep(NA_character_, n)
  if (length(panel)) rows$panel[is.na(rows$item1)] <- paste(panel, collapse = ", ")
  structure(rows, row.names = row_names, class = "data.frame")
}

.mc_prepared_layout <- function(task) {
  if (is.null(task$n_prepared)) return(NA_character_)
  if (identical(task$role, "repeated_long")) "long" else "wide"
}

.mc_workflow_ci_method <- function(fit, task, rows) {
  available <- is.finite(rows$lwr) & is.finite(rows$upr)
  if (!any(available)) return(rep(NA_character_, length(available)))
  payload <- .mc_fit_field(fit, "ci")
  method <- .mc_fit_field(fit, "ci.method") %||% .mc_fit_field(fit, "ci_method")
  if (is.null(method) && is.list(payload)) method <- payload$ci.method %||% payload$ci_method
  method <- method %||% switch(task$estimator,
    pearson = "fisher_z",
    spearman = "jackknife_euclidean_likelihood",
    rmcorr = "fisher_z",
    ba = "classical Bland-Altman",
    ba_rm = "Wald",
    NA_character_
  )
  out <- .mc_pair_field(method, rows, fit) %||% rep(NA_character_, length(rows$estimate))
  out[!available] <- NA_character_
  out
}

.mc_tidy_settings <- function(rows, fit, task) {
  settings <- c("model", "type", "unit", "scope", "normalise", "kernel", "bandwidth",
                "estimator", "residual_model", "include_slope", "loa_multiplier",
                "Dmat_type", "Dmat_weights", "vc_select", "slope", "interaction",
                "include_subj_method", "include_subj_time", "ar_rho", "decay", "ar1_rho",
                "beta_slope", "sigma2_subject", "sigma2_subject_method",
                "sigma2_subject_time", "sigma2_error", "sigma2_resid", "SB", "se_ccc",
                "se_metric", "schedule", "target", "loa_level", "level", "weight",
                "family", "link", "overdispersion", "m_reps", "converged", "fit_status",
                "convergence_code", "optimiser_message")
  # Defaults here describe the native estimand when it is not stamped on the fit.
  defaults <- switch(task$estimator,
    hsic = list(normalise = TRUE, kernel = "gaussian", bandwidth = "median", estimator = "biased"),
    rmcorr = list(estimator = "ancova"),
    icc_rm_reml = list(model = "REML variance components", type = "consistency",
                       unit = "single", Dmat_type = "time-avg",
                       vc_select = "auto", slope = "none"),
    ccc_rm_reml = list(Dmat_type = "time-avg", vc_select = "auto", slope = "none"),
    list()
  )
  diagnostics <- .mc_fit_field(fit, "diagnostics")
  available <- c(names(attributes(fit)), if (is.list(fit)) names(fit),
                 names(diagnostics), names(task$args), names(defaults))
  for (field in setdiff(intersect(settings, available), names(rows))) {
    value <- .mc_fit_field(fit, field) %||% task$args[[field]] %||% defaults[[field]]
    value <- .mc_pair_field(value, rows, fit)
    if (!is.null(value)) rows[[field]] <- value
  }
  if (task$estimator == "icc" && !inherits(fit, "icc_overall")) {
    rows$selected <- rep(TRUE, length(rows$estimate))
  }
  if (task$estimator == "icc_rm_reml") rows$selected <- rep(TRUE, length(rows$estimate))
  if (length(task$args$Dmat_weights) > 1L) {
    rows$Dmat_weights <- I(rep(list(task$args$Dmat_weights), length(rows$estimate)))
  }
  rows
}

.mc_task_diagnostics <- function(task, spec_fit) {
  fit <- .mc_fit_for_task(spec_fit, task)
  if (!identical(task$status, "success")) fit <- NULL
  policy <- .mc_sample_policy(fit, task)
  out <- data.frame(
    prepared_layout = .mc_prepared_layout(task),
    na_method = policy$na_method, sample_scope = policy$sample_scope,
    n_estimated = NA_real_, n_estimands = NA_real_, n_ci = NA_real_,
    diagnostic = "", stringsAsFactors = FALSE
  )
  stored <- !is.null(fit) && inherits(fit, c("sparseMatrix", "corr_edge_list"))
  signals <- character()
  if (!is.null(fit)) {
    rows <- .mc_tidy_task(task, spec_fit)
    if ("selected" %in% names(rows)) rows <- rows[!rows$selected %in% FALSE, , drop = FALSE]
    out$n_estimated <- sum(is.finite(rows$estimate))
    requested <- length(rows$estimate)
    if (!stored && inherits(fit, "corr_result") && identical(task$role, "matrix")) {
      mat_dim <- .mc_corr_dim(fit)
      if (length(mat_dim) == 2L && mat_dim[1L] == mat_dim[2L]) {
        requested <- choose(mat_dim[1L], 2L) * if (task$estimator == "xi") 2L else 1L
      }
    }
    out$n_estimands <- requested
    out$n_ci <- sum(is.finite(rows$lwr) & is.finite(rows$upr))
    if (out$n_estimated < requested) signals <- c(signals, "undefined estimate")
    if (stored && requested == 0L) signals <- c(signals, "empty thresholded result")
    ci_expected <- isTRUE(task$args$ci) ||
      task$estimator %in% c("ba", "ba_rm") ||
      (task$estimator == "rmcorr" && !identical(task$args$ci_method, "none"))
    if (ci_expected && out$n_ci < out$n_estimated) signals <- c(signals, "unavailable interval")
    if (any(rows$converged %in% FALSE)) signals <- c(signals, "model non-convergence")
    if (task$estimator %in% c("ba", "ba_rm") && any(rows$n_complete < 3, na.rm = TRUE)) {
      signals <- c(signals, "insufficient replication")
    }
    if (task$role == "repeated_long") {
      components <- c("sigma2_subject", "sigma2_resid", "sigma2_error",
                      if (isTRUE(task$args$include_subj_method)) "sigma2_subject_method",
                      if (isTRUE(task$args$include_subj_time)) "sigma2_subject_time")
      vc <- rows[intersect(names(rows), components)]
      if (any(vapply(vc, function(x) any(x == 0, na.rm = TRUE), logical(1)))) {
        signals <- c(signals, "variance component at zero")
      }
    }
  } else {
    rows <- NULL
  }
  for (field in c("n_complete", "n_obs", "n_subjects", "n_raters")) {
    value <- rows[[field]]
    if (!length(value)) {
      native <- .mc_fit_field(fit, field)
      if (length(native) == 1L) value <- native
    }
    value <- if (is.numeric(value) && (!is.null(rows) || length(value) == 1L)) {
      unique(as.numeric(value[is.finite(value)]))
    } else {
      numeric()
    }
    out[[field]] <- if (length(value) == 1L) value else NA_real_
    out[[paste0(field, "_min")]] <- if (length(value) > 1L) min(value) else NA_real_
    out[[paste0(field, "_max")]] <- if (length(value) > 1L) max(value) else NA_real_
  }
  messages <- paste(c(task$warnings, task$error), collapse = " ")
  patterns <- c("insufficient replication" = "at least.*(pairs|observations|subjects|replicate)|insufficient|too few",
                "potential dependence" = "independent observational pairs",
                "constant measurement" = "constant|zero variance",
                "model convergence" = "converg",
                "boundary variance" = "boundary|singular")
  signals <- c(signals, names(patterns)[vapply(patterns, grepl, logical(1), x = messages, ignore.case = TRUE)])
  out$diagnostic <- paste(unique(signals), collapse = " | ")
  out
}
