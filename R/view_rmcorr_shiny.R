#' Interactive viewer for repeated-measures correlation
#'
#' Deprecated. [view_corr_shiny()] shows repeated-measures correlation matrices,
#' with the same pair plots, so use it instead. This function will be removed on
#' 31 December 2027.
#'
#' @param x An object of class \code{"rmcorr_matrix"} or a named list of such
#'   objects, created with \code{keep_data = TRUE}.
#' @inheritParams view_corr_shiny
#'
#' @return Invisibly returns \code{NULL}. The function is called for its side
#'   effect of launching a Shiny gadget.
#'
#' @seealso [view_corr_shiny()], [rmcorr()]
#' @examples
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   fit <- rmcorr(datasets::Orange, response = c("age", "circumference"),
#'                 subject = "Tree", keep_data = TRUE)
#'   view_corr_shiny(fit)
#' }
#'
#' @author Thiago de Paula Oliveira
#' @export
view_rmcorr_shiny <- function(x, title = NULL, default_max_vars = 40L) {
  .mc_deprecate("view_rmcorr_shiny")
  if (missing(x)) {
    abort_bad_arg("x", message = "must be supplied (an rmcorr_matrix result or list).")
  }
  expr <- substitute(x)
  # It still refuses what it always refused.
  prepared <- .mc_prepare_rmcorr_inputs(x)
  if (!length(prepared)) {
    .mc_abort("{.fn view_rmcorr_shiny} did not find a usable {.cls rmcorr_matrix} object.")
  }
  # Keep the list as it was given when every element is usable, so that the
  # code of the viewer refers to it.
  if (!identical(names(prepared), "default") && length(prepared) < length(x)) {
    x <- stats::setNames(x, .mc_list_labels(x, "rmcorr"))[names(prepared)]
  }
  .mc_run_viewer(x, expr, title %||% "matrixCorr repeated-measures correlation viewer",
                 default_max_vars, data = NULL)
}

.mc_prepare_rmcorr_inputs <- function(x) {
  single <- !(is.list(x) && !is.matrix(x) && !inherits(x, "Matrix") &&
                !inherits(x, "rmcorr_matrix") && !inherits(x, "rmcorr"))
  # A single object reports why it cannot be shown.
  if (single) return(list(default = .mc_parse_rmcorr_object(x, label = "default")))
  if (!length(x)) return(list())
  labels <- .mc_list_labels(x, "rmcorr")
  out <- list()
  skipped <- character()
  for (i in seq_along(x)) {
    parsed <- try(.mc_parse_rmcorr_object(x[[i]], label = labels[[i]]), silent = TRUE)
    if (inherits(parsed, "try-error")) {
      skipped <- c(skipped, sprintf("%s (%s)", labels[[i]], .mc_try_message(parsed)))
    } else {
      out[[labels[[i]]]] <- parsed
    }
  }
  if (length(out) && length(skipped)) {
    cli::cli_warn(c("The viewer skipped {length(skipped)} element{?s} of {.arg x}:",
                    stats::setNames(.mc_literal(skipped), rep("*", length(skipped)))))
  }
  out
}

.mc_parse_rmcorr_object <- function(obj, label) {
  if (inherits(obj, "rmcorr")) {
    .mc_abort(c(
      "{.fn view_rmcorr_shiny} needs an {.cls rmcorr_matrix}, not a single {.cls rmcorr} pair.",
      "i" = "Call {.fn rmcorr} with three or more responses and {.code keep_data = TRUE}, or use {.fn plot} for one pair."
    ))
  }
  if (!inherits(obj, "rmcorr_matrix")) {
    .mc_abort("Expected an {.cls rmcorr_matrix} object, not {.cls {class(obj)[[1L]]}}.")
  }

  mat <- as.matrix(obj)
  if (!is.matrix(mat) || nrow(mat) != ncol(mat)) {
    .mc_abort("Repeated-measures correlation matrices must be square.")
  }
  if (is.null(colnames(mat))) {
    colnames(mat) <- rownames(mat) <- paste0("V", seq_len(ncol(mat)))
  }

  source_data <- attr(obj, "source_data", exact = TRUE)
  if (!is.list(source_data)) {
    .mc_abort(
      "{.cls rmcorr_matrix} objects need embedded {.field source_data} for pair plots. Refit with {.code keep_data = TRUE}."
    )
  }
  if (is.null(source_data$response) ||
      is.null(source_data$response_names) ||
      is.null(source_data$subject_code) ||
      is.null(source_data$subject_levels)) {
    .mc_abort("{.field source_data} is incomplete for rebuilding pair plots.")
  }

  response <- as.matrix(source_data$response)
  colnames(response) <- source_data$response_names
  if (!identical(colnames(response), colnames(mat))) {
    .mc_abort("{.field source_data} response columns do not match the matrix variables.")
  }
  if (nrow(response) != length(source_data$subject_code)) {
    .mc_abort("{.field source_data} subject length does not match the stored responses.")
  }

  c(
    list(
      name = label,
      matrix = mat,
      label = attr(obj, "description", exact = TRUE) %||% label,
      class = paste(class(obj), collapse = ", "),
      source_data = source_data,
      conf_level = attr(obj, "diagnostics", exact = TRUE)$conf_level %||% NA_real_,
      n_subjects = length(source_data$subject_levels),
      ci_method = attr(obj, "ci", exact = TRUE)$ci.method %||% source_data$ci_method %||% NA_character_
    ),
    .mc_viewer_metadata(obj, mat)
  )
}

.mc_rmcorr_default_pair <- function(vars) {
  if (length(vars) < 2L) {
    .mc_abort("Repeated-measures correlation viewers require at least two variables.")
  }
  vars[1:2]
}

.mc_rmcorr_view_pair_fit <- function(info, x_var, y_var) {
  source_data <- info$source_data
  response <- as.matrix(source_data$response)
  colnames(response) <- source_data$response_names
  subject <- factor(
    source_data$subject_levels[source_data$subject_code],
    levels = source_data$subject_levels
  )
  estimator <- source_data$estimator %||% "ancova"
  ci_method <- source_data$ci_method %||% "auto"
  n_boot <- source_data$n_boot %||% 999L
  seed <- .mc_rmcorr_pair_seed(source_data, x_var, y_var)

  dat <- data.frame(
    .x = response[, x_var],
    .y = response[, y_var],
    .subject = subject,
    check.names = FALSE
  )

  fit <- rmcorr(
    data = dat,
    response = c(".x", ".y"),
    subject = ".subject",
    na_method = "pairwise",
    conf_level = source_data$conf_level %||% info$conf_level %||% 0.95,
    estimator = estimator,
    ci_method = ci_method,
    n_boot = n_boot,
    seed = seed,
    keep_data = TRUE
  )
  fit$responses <- c(x_var, y_var)
  fit
}

# The seed the matrix bootstrap used for this pair. Directed estimates use the
# stored seed, and the others offset it by the position of the pair among the
# upper triangle pairs.
.mc_rmcorr_pair_seed <- function(source_data, x_var, y_var) {
  seed <- source_data$seed
  if (is.null(seed) || identical(source_data$estimator %||% "ancova", "weighted")) {
    return(seed)
  }
  vars <- source_data$response_names
  pos <- sort(match(c(x_var, y_var), vars))
  p <- length(vars)
  pairs <- which(t(upper.tri(matrix(0, p, p))), arr.ind = TRUE)
  i <- which(pairs[, 2L] == pos[[1L]] & pairs[, 1L] == pos[[2L]])
  .mc_seed_offset(seed, i - 1L)
}

# The estimate, interval and p-value stored on the matrix for cell [x, y], with
# the slope, degrees of freedom and counts of the rebuilt fit.
.mc_rmcorr_pair_summary <- function(info, x_var, y_var, fit) {
  M <- info$matrix
  inf <- info$inference
  pick <- function(m) if (is.null(m)) NA_real_ else m[x_var, y_var]
  fmt <- function(v) format(signif(v, digits = 4))
  lo <- pick(inf$lwr)
  hi <- pick(inf$upr)
  ci_text <- if (is.finite(lo) && is.finite(hi)) {
    sprintf(
      "[%s, %s] (%s%%%s)",
      fmt(lo), fmt(hi), format(100 * inf$conf_level),
      if (is.character(info$ci_method) && !is.na(info$ci_method)) paste(",", info$ci_method) else ""
    )
  } else {
    "Not stored"
  }
  out <- c(
    "Pair" = if (isTRUE(info$symmetric)) {
      sprintf("%s and %s", x_var, y_var)
    } else {
      sprintf("Row %s, column %s", x_var, y_var)
    },
    "Correlation" = fmt(M[x_var, y_var]),
    "Confidence interval" = ci_text,
    "P-value" = fmt(if (is.null(inf$p)) fit$p_value else pick(inf$p)),
    "Slope" = fmt(fit$slope),
    "Degrees of freedom" = fmt(fit$df),
    "Subjects" = as.character(fit$n_subjects),
    "Observations" = as.character(fit$n_obs)
  )
  out
}
