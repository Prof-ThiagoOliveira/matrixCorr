#' Internal validation utilities
#'
#' Centralised argument and consistency checks using cli/rlang.
#' These helpers are not exported and are intended for internal use.
#'
#' @keywords internal
#' @name matrixCorr-utils
#' @noRd
#' @importFrom cli cli_abort cli_warn cli_inform
#' @importFrom rlang is_bool is_scalar_integerish is_scalar_character arg_match
NULL

#' Null-coalescing helper
#' @keywords internal
#' @noRd
`%||%` <- function(a, b) if (!is.null(a)) a else b

#' Frame of the matrixCorr function that the user called
#'
#' The first package function on the call stack, so an error raised in an
#' internal helper is reported against the function the user knows.
#' @keywords internal
#' @noRd
.mc_user_frame <- function() {
  ns <- topenv(environment())
  for (i in seq_len(sys.nframe())) {
    if (identical(topenv(environment(sys.function(i)) %||% emptyenv()), ns)) {
      return(sys.frame(i))
    }
  }
  NULL
}

#' Escape braces so that cli shows text exactly as it is
#'
#' Names and stored messages can contain braces, which cli would evaluate.
#' @keywords internal
#' @noRd
.mc_literal <- function(x) {
  gsub("}", "}}", gsub("{", "{{", x, fixed = TRUE), fixed = TRUE)
}

#' Raise a cli error against the function the user called
#' @keywords internal
#' @noRd
.mc_abort <- function(message, ...,
                      class = character(),
                      call = .mc_user_frame(),
                      .envir = parent.frame()) {
  cli::cli_abort(
    message,
    ...,
    class = unique(c(class, "matrixCorr_error")),
    call = call,
    .envir = .envir
  )
}

#' Raise a compiled-code error as a cli error
#'
#' Calling handler of every wrapper in RcppExports.R (see zzz_cpp_errors.R).
#' @keywords internal
#' @noRd
.mc_cpp_error <- function(cnd) {
  msg <- conditionMessage(cnd)
  .mc_abort("{msg}", class = "matrixCorr_backend_error")
}

#' Collect the warnings of a loop over method pairs into one warning
#'
#' `add()` stores a cli message and `collect()` the warnings raised by an
#' expression. `flush()` raises one warning, unchanged when there is only one.
#' @keywords internal
#' @noRd
.mc_pair_warnings <- function(max_shown = 8L) {
  items <- list()
  add <- function(message, hint = NULL, .envir = parent.frame()) {
    items[[length(items) + 1L]] <<- list(
      text = cli::format_inline(message, .envir = .envir, keep_whitespace = TRUE),
      hint = hint
    )
    invisible(NULL)
  }
  collect <- function(expr, label) {
    withCallingHandlers(expr, warning = function(cnd) {
      text <- conditionMessage(cnd)
      if (!grepl(label, text, fixed = TRUE)) text <- paste0(label, ": ", text)
      items[[length(items) + 1L]] <<- list(text = text, cnd = cnd)
      invokeRestart("muffleWarning")
    })
  }
  flush <- function() {
    found <- items
    items <<- list()
    n <- length(found)
    if (!n) return(invisible(NULL))
    if (n == 1L && !is.null(found[[1L]]$cnd)) {
      rlang::cnd_signal(found[[1L]]$cnd)
      return(invisible(NULL))
    }
    text <- .mc_literal(vapply(found, `[[`, "", "text"))
    hints <- unique(unlist(lapply(found, `[[`, "hint")))
    bullets <- if (n == 1L) text else {
      shown <- utils::head(text, max_shown)
      c("The fits of the method pairs gave {n} warnings.",
        stats::setNames(shown, rep("!", length(shown))),
        if (n > max_shown) c("i" = "{n - max_shown} further warning{?s} {?is/are} not shown."))
    }
    cli::cli_warn(
      c(bullets, if (length(hints)) stats::setNames(hints, rep("i", length(hints)))),
      class = "matrixCorr_warning"
    )
    invisible(NULL)
  }
  list(add = add, collect = collect, flush = flush)
}

#' Abort for internal errors (should not happen)
#' @keywords internal
abort_internal <- function(message, ...,
                           .class = character()) {
  .mc_abort(
    message,
    ...,
    class = c(.class, "matrixCorr_error", "matrixCorr_internal_error"),
    .envir = parent.frame()
  )
}

#' Rethrow a caught condition as a cli error
#' @keywords internal
.mc_abort_condition <- function(cnd,
                                .class = character()) {
  msg <- conditionMessage(cnd)
  .mc_abort(
    "{msg}",
    msg = msg,
    parent = cnd,
    class = c(.class, "matrixCorr_error", "matrixCorr_backend_error")
  )
}

#' Abort when a requested residual covariance structure cannot be estimated
#' @keywords internal
#' @noRd
.mc_abort_covariance <- function(structure,
                                 estimator,
                                 reason,
                                 pair = NULL,
                                 parent = NULL) {
  pair_txt <- if (is.null(pair) || !length(pair) || !nzchar(pair[[1L]])) {
    "this fit"
  } else {
    paste(unique(as.character(pair)), collapse = ", ")
  }
  .mc_abort(
    c(
      paste(
        "The requested {.val {structure}} residual structure could not be fitted",
        "for {.val {pair_txt}} in {.fn {estimator}} because {.val {reason}}."
      ),
      "i" = paste(
        "Review the model specification, data structure, and convergence settings.",
        "A simpler residual structure may be requested explicitly if scientifically justified."
      )
    ),
    parent = parent,
    class = c("matrixCorr_covariance_error", "matrixCorr_error")
  )
}

#' Rethrow a covariance-structure error, otherwise use the historical handler
#' @keywords internal
#' @noRd
.mc_rethrow_fit_error <- function(cnd) {
  if (inherits(cnd, "matrixCorr_covariance_error")) {
    rlang::cnd_signal(cnd)
  }
  .mc_abort_condition(cnd)
}

#' Abort with a standardised argument error
#' @keywords internal
abort_bad_arg <- function(arg,
                          message,
                          ...,
                          .hint = NULL,
                          .class = character()) {
  env <- rlang::env_clone(rlang::caller_env())
  rlang::env_bind(env, arg = arg)
  bullets <- c(
    "Problem with {.arg {arg}}.",
    "x" = message
  )
  if (!is.null(.hint)) {
    bullets <- c(bullets, "i" = .hint)
  }

  .mc_abort(
    bullets,
    arg = arg,
    ...,
    .envir = env,
    class = c(.class, "matrixCorr_error", "matrixCorr_arg_error")
  )
}

#' Check a single logical flag
#' @keywords internal
check_bool <- function(x,
                       arg = as.character(substitute(x))) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    abort_bad_arg(arg,
      message = "must be a single TRUE or FALSE."
    )
  }
  invisible(x)
}

#' Check scalar numeric (with optional bounds)
#' @keywords internal
check_scalar_numeric <- function(x,
                                 arg = as.character(substitute(x)),
                                 finite = TRUE,
                                 lower = -Inf,
                                 upper = Inf,
                                 allow_na = FALSE,
                                 closed_lower = TRUE,
                                 closed_upper = TRUE) {
  ok_len <- length(x) == 1L
  ok_num <- is.numeric(x)
  if (!ok_len || !ok_num) {
    abort_bad_arg(arg,
      message = "must be a single numeric value."
    )
  }

  if (!allow_na && (is.na(x) || is.nan(x))) {
    abort_bad_arg(arg,
      message = "must not be NA or NaN."
    )
  }

  if (finite && !(allow_na && is.na(x)) && any(!is.finite(x))) {
    abort_bad_arg(arg,
      message = "must be finite."
    )
  }

  if (!is.na(lower)) {
    if (closed_lower && x < lower) {
      abort_bad_arg(arg,
        message = "must be >= {lower}.",
        lower = lower
      )
    } else if (!closed_lower && x <= lower) {
      abort_bad_arg(arg,
        message = "must be > {lower}.",
        lower = lower
      )
    }
  }

  if (!is.na(upper)) {
    if (closed_upper && x > upper) {
      abort_bad_arg(arg,
        message = "must be <= {upper}.",
        upper = upper
      )
    } else if (!closed_upper && x >= upper) {
      abort_bad_arg(arg,
        message = "must be < {upper}.",
        upper = upper
      )
    }
  }

  invisible(x)
}

#' Check scalar character (non-empty)
#' @keywords internal
check_scalar_character <- function(x,
                                   arg = as.character(substitute(x)),
                                   allow_empty = FALSE) {
  if (!rlang::is_scalar_character(x)) {
    abort_bad_arg(arg,
      message = "must be a single character string."
    )
  }
  if (!allow_empty && !nzchar(x)) {
    abort_bad_arg(arg,
      message = "must be a non-empty character string."
    )
  }
  invisible(x)
}

#' Check that a data frame contains required columns
#' @keywords internal
check_required_cols <- function(df,
                                cols,
                                df_arg = "data") {
  missing <- setdiff(cols, names(df))
  if (length(missing) > 0L) {
    abort_bad_arg(df_arg,
      message = "is missing required column{cli::qty(length(missing))}{?s}: {paste(missing, collapse = ', ')}.",
      .hint   = "Check spelling and ensure all required variables are present.",
      missing = missing
    )
  }
  invisible(df)
}

#' Factor with the levels that occur, as `droplevels(factor(x))` gives
#'
#' A factor whose levels all occur is returned as it is, without rebuilding it.
#' @keywords internal
#' @noRd
.mc_used_factor <- function(x) {
  if (.mc_all_levels_used(x)) x else droplevels(factor(x))
}

#' `droplevels()` that leaves a factor alone when every level occurs
#' @keywords internal
#' @noRd
.mc_drop_levels <- function(x) {
  if (.mc_all_levels_used(x)) x else droplevels(x)
}

.mc_all_levels_used <- function(x) {
  is.factor(x) && length(attributes(x)) == 2L && !anyNA(levels(x)) &&
    all(tabulate(x, nlevels(x)) > 0L)
}

#' Check that two vectors have the same length
#' @keywords internal
check_same_length <- function(x, y,
                              arg_x = as.character(substitute(x)),
                              arg_y = as.character(substitute(y))) {
  if (length(x) != length(y)) {
    .mc_abort(
      c(
        "Length mismatch: {.arg {arg_x}} and {.arg {arg_y}} must have the same length.",
        "x" = "{.arg {arg_x}} has length {length(x)}.",
        "x" = "{.arg {arg_y}} has length {length(y)}."
      ),
      arg_x = arg_x,
      arg_y = arg_y,
      class = c("matrixCorr_error", "matrixCorr_arg_error")
    )
  }
  invisible(NULL)
}

#' Check matrix dimensions
#' @keywords internal
check_matrix_dims <- function(M,
                              nrow = NULL,
                              ncol = NULL,
                              arg = as.character(substitute(M))) {
  if (!is.matrix(M)) {
    abort_bad_arg(arg,
      message = "must be a matrix."
    )
  }
  dm <- dim(M)
  if (!is.null(nrow) && dm[1L] != nrow) {
    abort_bad_arg(arg,
      message = "must have {nrow} row{?s}, not {dm[1L]}.",
      nrow = nrow, dm = dm
    )
  }
  if (!is.null(ncol) && dm[2L] != ncol) {
    abort_bad_arg(arg,
      message = "must have {ncol} column{?s}, not {dm[2L]}.",
      ncol = ncol, dm = dm
    )
  }
  invisible(M)
}

#' Check matrix symmetry
#' @keywords internal
check_symmetric_matrix <- function(M,
                                   tol = .Machine$double.eps^0.5,
                                   arg = as.character(substitute(M))) {
  check_matrix_dims(M, arg = arg)
  if (!isSymmetric(M, tol = tol)) {
    abort_bad_arg(arg,
      message = "must be symmetric within tolerance {tol}.",
      tol = tol
    )
  }
  invisible(M)
}

#' Check a non-negative scalar (>= 0)
#' @keywords internal
check_scalar_nonneg <- function(x,
                                arg = as.character(substitute(x)),
                                strict = FALSE) {
  if (strict) {
    # Strictly positive: custom message to surface "positive"
    if (!is.numeric(x) || length(x) != 1L) {
      abort_bad_arg(arg, message = "must be a single numeric value.")
    }
    if (is.na(x) || is.nan(x)) {
      abort_bad_arg(arg, message = "must not be NA or NaN.")
    }
    if (!is.finite(x)) {
      abort_bad_arg(arg, message = "must be finite.")
    }
    if (x <= 0) {
      abort_bad_arg(arg, message = "must be a positive value (> 0).")
    }
  } else {
    check_scalar_numeric(x, arg = arg, lower = 0, closed_lower = TRUE)
  }
  invisible(x)
}

#' Check strictly positive scalar integer
#' @keywords internal
check_scalar_int_pos <- function(x,
                                 arg = as.character(substitute(x))) {
  if (is.integer(x) && length(x) == 1L && !is.na(x) && x > 0L) {
    return(as.integer(x))
  }
  ok <- length(x) == 1L &&
    is.numeric(x) &&
    !is.na(x) &&
    is.finite(x) &&
    x > 0 &&
    abs(x - round(x)) <= sqrt(.Machine$double.eps)
  if (!ok) {
    abort_bad_arg(arg,
      message = "must be a positive integer."
    )
  }
  as.integer(x)
}

#' Check probability in unit interval
#' @keywords internal
check_prob_scalar <- function(x,
                              arg = as.character(substitute(x)),
                              open_ends = FALSE) {
  if (open_ends) {
    check_scalar_numeric(x, arg = arg,
                         lower = 0, closed_lower = FALSE,
                         upper = 1, closed_upper = FALSE)
  } else {
    check_scalar_numeric(x, arg = arg,
                         lower = 0, closed_lower = TRUE,
                         upper = 1, closed_upper = TRUE)
  }
  invisible(x)
}

#' Check AR(1) correlation parameter
#' @keywords internal
check_ar1_rho <- function(x,
                          arg = as.character(substitute(x)),
                          bound = 0.999) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x <= -bound || x >= bound) {
    abort_bad_arg(arg,
      message = "must be in (-{bound}, {bound}).",
      bound = bound
    )
  }
  as.numeric(x)
}

#' Check weights vector (non-negative, finite, correct length)
#' @keywords internal
check_weights <- function(w,
                          n,
                          arg = as.character(substitute(w))) {
  if (is.null(w)) return(invisible(NULL))

  w <- as.numeric(w)
  if (length(w) != n) {
    abort_bad_arg(arg,
      message = "must have length {n}, not {length(w)}.",
      n = n, w = w
    )
  }
  if (anyNA(w) || any(!is.finite(w)) || any(w < 0)) {
    abort_bad_arg(arg,
      message = "must be non-negative, finite, and contain no missing values."
    )
  }
  invisible(w)
}

#' Check object class
#' @keywords internal
check_inherits <- function(x,
                           class,
                           arg = as.character(substitute(x))) {
  if (!inherits(x, class)) {
    abort_bad_arg(arg,
      message = "must be an object of class {.or {.val {class}}}."
    )
  }
  invisible(x)
}

#' Match argument to allowed values
#' @keywords internal
match_arg <- function(arg,
                      values,
                      arg_name = as.character(substitute(arg))) {
  if (is.character(arg) &&
      length(arg) == 1L &&
      !is.na(arg) &&
      identical(match(arg, values, nomatch = 0L) > 0L, TRUE)) {
    return(arg)
  }
  # The untouched default of a formal argument is the complete set of choices.
  if (identical(arg, values)) return(arg[1L])
  tryCatch(
    rlang::arg_match(arg = arg, values = values, multiple = FALSE, error_arg = arg_name),
    error = function(cnd) .mc_abort_choice(arg, values, arg_name)
  )
}

#' Report a value that is not one of the allowed choices
#' @keywords internal
#' @noRd
.mc_abort_choice <- function(value, choices, arg_name) {
  if (is.character(value) && length(value) == 1L) {
    abort_bad_arg(arg_name,
      message = "must be one of {.or {.val {choices}}}, not {.val {value}}."
    )
  }
  abort_bad_arg(arg_name,
    message = "must be a single character string, one of {.or {.val {choices}}}."
  )
}

#' Match an argument to its choices, with cli errors
#'
#' Accepts what base match.arg() accepts, including unique abbreviations. The
#' choices default to those in the signature of the calling function.
#' @keywords internal
#' @noRd
.mc_match_arg <- function(arg, choices, several.ok = FALSE,
                          arg_name = paste(deparse(substitute(arg)), collapse = "")) {
  if (missing(choices)) {
    parent <- sys.parent()
    formal <- formals(sys.function(parent))
    choices <- eval(formal[[as.character(substitute(arg))]], envir = sys.frame(parent))
  }
  if (is.null(arg)) return(choices[1L])
  if (!is.character(arg)) .mc_abort_choice(arg, choices, arg_name)
  if (!several.ok) {
    if (identical(arg, choices)) return(arg[1L])
    if (length(arg) == 1L && arg %in% choices) return(arg)
    if (length(arg) != 1L) .mc_abort_choice(arg, choices, arg_name)
  } else if (!length(arg)) {
    .mc_abort_choice(arg, choices, arg_name)
  }
  hit <- pmatch(arg, choices, nomatch = 0L, duplicates.ok = TRUE)
  if (all(hit == 0L)) .mc_abort_choice(arg[1L], choices, arg_name)
  choices[hit[hit > 0L]]
}

#' Validate the package-wide missing-data method selector
#' @keywords internal
#' @noRd
validate_na_method <- function(na_method,
                               arg = as.character(substitute(na_method)),
                               allowed = c("error", "pairwise")) {
  if (is.logical(na_method) && length(na_method) == 1L && !is.na(na_method)) {
    resolved <- if (isTRUE(na_method)) "error" else "pairwise"
    if (resolved %in% allowed) return(resolved)
  }
  if (is.character(na_method) &&
      length(na_method) == 1L &&
      !is.na(na_method) &&
      (na_method %in% allowed)) {
    return(na_method)
  }
  match_arg(
    na_method,
    values = allowed,
    arg_name = arg
  )
}

#' Resolve canonical/deprecated missing-data arguments
#' @keywords internal
#' @noRd
resolve_na_args <- function(na_method = "error",
                            check_na = NULL,
                            na_method_missing = FALSE,
                            arg_na_method = "na_method",
                            arg_check_na = "check_na",
                            allowed = c("error", "pairwise"),
                            warn = TRUE) {
  allowed <- .mc_match_arg(allowed, c("error", "pairwise", "complete"), several.ok = TRUE)
  if (is.null(check_na) && isTRUE(na_method_missing)) {
    return(list(
      na_method = "error",
      check_na = TRUE,
      common_sample = TRUE
    ))
  }
  if (!is.null(check_na)) {
    check_bool(check_na, arg = arg_check_na)
    if (!isTRUE(na_method_missing)) {
      abort_bad_arg(
        arg_na_method,
        message = "and {.arg check_na} cannot both be supplied.",
        .hint = "Use only {.arg na_method}."
      )
    }
    if (isTRUE(warn)) {
      .mc_warn_deprecated_arg("check_na")
    }
    resolved <- if (isTRUE(check_na)) "error" else "pairwise"
    if (!resolved %in% allowed) {
      resolved <- "error"
    }
    return(list(
      na_method = resolved,
      check_na = identical(resolved, "error"),
      common_sample = !identical(resolved, "pairwise")
    ))
  }

  if (!isTRUE(na_method_missing) && rlang::is_bool(na_method)) {
    if (isTRUE(warn)) {
      .mc_warn_deprecated_arg("na_method", "A logical {.arg na_method}")
    }
  }

  resolved <- validate_na_method(na_method, arg = arg_na_method, allowed = allowed)
  list(
    na_method = resolved,
    check_na = identical(resolved, "error"),
    common_sample = !identical(resolved, "pairwise")
  )
}

#' Apply listwise finite-row deletion for na_method = "complete"
#' @keywords internal
#' @noRd
.mc_complete_case_matrix <- function(x,
                                     min_n = 2L,
                                     arg = "data") {
  x <- as.matrix(x)
  min_n <- as.integer(min_n)
  filtered <- complete_case_matrix_cpp(x)
  keep <- filtered$complete_rows

  n_original <- filtered$n_original
  n_complete <- filtered$n_complete

  if (n_complete < min_n) {
    abort_bad_arg(
      arg,
      message = "must retain at least {min_n} complete rows when {.arg na_method} is {.val complete}; retained {n_complete}.",
      min_n = min_n,
      n_complete = n_complete
    )
  }

  list(
    data = filtered$data,
    diagnostics = list(
      na_method = "complete",
      n_original = n_original,
      n_complete = n_complete,
      n_removed = n_original - n_complete,
      complete_rows = keep,
      common_sample = TRUE
    )
  )
}

#' Merge correlation diagnostics
#' @keywords internal
#' @noRd
.mc_merge_diagnostics <- function(x, y) {
  if (is.null(x)) return(y)
  if (is.null(y)) return(x)
  utils::modifyList(x, y)
}

#' Set OpenMP threads only when a change is required
#' @keywords internal
#' @noRd
.mc_enter_omp_threads <- function(n_threads) {
  current <- get_omp_threads()
  target <- as.integer(n_threads)
  if (target > 1L) .mc_note_blas_threads(target)
  if (current == target) {
    return(NULL)
  }
  set_omp_threads(target)
  current
}

#' Restore OpenMP thread count after `.mc_enter_omp_threads()`
#' @keywords internal
#' @noRd
.mc_exit_omp_threads <- function(prev_threads) {
  if (!is.null(prev_threads)) {
    set_omp_threads(as.integer(prev_threads))
  }
  invisible(NULL)
}

#' Prepare OpenMP thread state for a wrapper call
#' @keywords internal
#' @noRd
.mc_prepare_omp_threads <- function(n_threads,
                                    arg = "n_threads") {
  .mc_enter_omp_threads(check_scalar_int_pos(n_threads, arg = arg))
}

#' Reject dots other than the allowed names
#' @keywords internal
#' @noRd
.mc_extract_legacy_aliases <- function(dots,
                                       allowed = character(),
                                       dots_arg = "...") {
  dots <- if (is.null(dots)) list() else dots
  nms <- names(dots)
  if (length(dots) && (is.null(nms) || anyNA(nms) || any(!nzchar(nms)))) {
    abort_bad_arg(
      dots_arg,
      message = "does not allow unnamed extra arguments."
    )
  }
  unknown <- setdiff(nms, allowed)
  if (length(unknown)) {
    abort_bad_arg(
      dots_arg,
      message = "contains unsupported argument{cli::qty(length(unknown))}{?s}: {paste(unknown, collapse = ', ')}."
    )
  }
  dots
}

#' Inform only when verbose
#' @keywords internal
inform_if_verbose <- function(...,
                              .verbose = getOption("matrixCorr.verbose", TRUE),
                              .envir = parent.frame()) {
  if (isTRUE(.verbose)) {
    cli::cli_inform(..., .envir = .envir)
  }
  invisible(NULL)
}



#' Note BLAS oversubscription once per session
#'
#' Thresholded scans call the BLAS from each OpenMP thread. A multithreaded
#' BLAS then starts threads of its own inside every block. The BLAS guard that
#' caps it is opt in, because probing the BLAS runtime has been unstable on
#' some Linux builds, so the user is told how to avoid oversubscription.
#' @keywords internal
#' @noRd
.mc_note_blas_threads <- function(n_threads) {
  if (is.na(n_threads) || n_threads <= 1L) return(invisible(NULL))
  if (nzchar(Sys.getenv("MATRIXCORR_ENABLE_BLAS_GUARD"))) return(invisible(NULL))
  cli::cli_inform(
    c(
      "With {.code n_threads > 1}, set the BLAS to one thread to avoid oversubscription.",
      i = "For example, set OPENBLAS_NUM_THREADS=1 before starting R, or MATRIXCORR_ENABLE_BLAS_GUARD=true."
    ),
    .frequency = "once",
    .frequency_id = "matrixCorr_blas_threads"
  )
  invisible(NULL)
}
