# Every condition a user can see is raised through cli and names the function
# the user called. Names that contain braces are shown as they are.

X <- matrix(
  c(0.2, 1.4, -0.3, 0.8, 2.1, -1.2, 0.5, 0.9, -0.7, 1.1, 0.1, -0.4,
    1.0, 0.3, -0.9, 1.6, 0.7, -0.2, 1.3, -1.1, 0.4, 0.6, -0.5, 1.9),
  ncol = 3, dimnames = list(NULL, c("a", "b", "c"))
)

condition_of <- function(expr) {
  tryCatch({ expr; NULL }, error = identity)
}
called <- function(cnd) as.character(conditionCall(cnd)[[1L]])

long_data <- function(methods, n = 12L, times = 4L) {
  d <- expand.grid(id = seq_len(n), t = seq_len(times), m = methods,
                   stringsAsFactors = FALSE)
  d$y <- sin(seq_len(nrow(d)) * 1.7) + d$id / 3 + 0.1 * cos(d$t * d$id)
  d
}

test_that("package source raises conditions only through cli", {
  ns <- asNamespace("matrixCorr")
  banned <- c("stop", "warning", "message", "match.arg", "stopifnot",
              ".Deprecated", ".Defunct", "packageStartupMessage", "abort",
              "inform", "warn")
  used <- function(e) {
    if (is.function(e)) return(c(used(formals(e)), used(body(e))))
    if (is.pairlist(e) || is.expression(e)) e <- as.list(e)
    if (is.call(e)) {
      head <- e[[1L]]
      nm <- if (is.symbol(head)) as.character(head) else
        if (is.call(head) && as.character(head[[1L]]) %in% c("::", ":::")) as.character(head[[3L]])
      return(c(nm, unlist(lapply(as.list(e), function(z) if (missing(z)) NULL else used(z)))))
    }
    if (is.list(e)) return(unlist(lapply(e, function(z) if (missing(z)) NULL else used(z))))
    NULL
  }
  found <- lapply(ls(ns, all.names = TRUE), function(nm) {
    f <- get(nm, envir = ns)
    if (is.function(f) && identical(environment(f), ns)) intersect(used(f), banned)
  })
  names(found) <- ls(ns, all.names = TRUE)
  expect_length(unlist(found), 0L)
})

test_that("every compiled routine is wrapped", {
  ns <- asNamespace("matrixCorr")
  bodies <- lapply(ls(ns, all.names = TRUE), function(nm) {
    f <- get(nm, envir = ns)
    if (is.function(f)) paste(deparse(body(f)), collapse = "\n") else ""
  })
  native <- grepl(".Call(`_matrixCorr_", unlist(bodies), fixed = TRUE)
  expect_gt(sum(native), 100)
  # The two thread helpers raise no errors and are called as they are.
  plain <- ls(ns, all.names = TRUE) %in% c("get_omp_threads", "set_omp_threads")
  expect_equal(sum(native & plain), 2L)
  wrapped <- unlist(bodies)[native & !plain]
  expect_true(all(startsWith(wrapped, "withCallingHandlers(")))
  expect_true(all(grepl("`C++Error` = .mc_cpp_error)", wrapped, fixed = TRUE)))
})

test_that("input checks made in compiled code are cli errors", {
  with_na <- X
  with_na[1L] <- NA
  for (f in list(pearson_corr, spearman_rho, kendall_tau, bicor, pbcor, wincor,
                 skipped_corr, dcor, hsic, xi_corr, ccc, icc)) {
    cnd <- condition_of(f(NULL))
    expect_s3_class(cnd, "matrixCorr_arg_error")
    expect_match(conditionMessage(cnd), "`data`")
    cnd <- condition_of(f(with_na))
    expect_s3_class(cnd, "matrixCorr_arg_error")
    expect_match(conditionMessage(cnd), "issing")
  }
  cnd <- condition_of(dcor(X[1:3, ]))
  expect_s3_class(cnd, "matrixCorr_error")
  expect_match(conditionMessage(cnd), "at least 4")
  expect_identical(called(cnd), "dcor")
  cnd <- condition_of(pearson_corr(X, y = "a"))
  expect_s3_class(cnd, "matrixCorr_error")
})

test_that("choices are matched with cli errors and keep base matching", {
  cnd <- condition_of(icc(X, type = "bogus"))
  expect_s3_class(cnd, "matrixCorr_arg_error")
  expect_match(conditionMessage(cnd), "must be one of \"consistency\" or \"agreement\", not \"bogus\"")
  expect_identical(called(cnd), "icc")
  cnd <- condition_of(pearson_corr(X, na_method = "bogus"))
  expect_s3_class(cnd, "matrixCorr_arg_error")
  expect_identical(called(cnd), "pearson_corr")
  expect_s3_class(condition_of(bicor(X, na_method = 3)), "matrixCorr_arg_error")
  expect_s3_class(condition_of(tidy(pearson_corr(X), triangle = "bogus")), "matrixCorr_arg_error")

  f <- function(kind = c("alpha", "beta"), several = FALSE) {
    matrixCorr:::.mc_match_arg(kind, several.ok = several)
  }
  g <- function(kind = c("alpha", "beta"), several = FALSE) {
    match.arg(kind, several.ok = several)
  }
  for (value in list("alpha", "be", NULL, c("alpha", "beta"))) {
    expect_identical(f(value), g(value))
  }
  expect_identical(f(), "alpha")
  expect_identical(f(c("beta", "zz"), several = TRUE), g(c("beta", "zz"), several = TRUE))
  for (value in list("zz", 1, character(0), NA_character_, c("beta", "alpha", "beta"))) {
    expect_error(g(value))
    expect_error(f(value), class = "matrixCorr_arg_error")
  }
})

test_that("argument errors name the function the user called", {
  expect_identical(called(condition_of(pearson_corr(X, ci = TRUE, conf_level = 2))), "pearson_corr")
  expect_identical(called(condition_of(ba(1:5, 1:4))), "ba")
  expect_identical(called(condition_of(ba(letters, 1:4))), "ba")
})

test_that("braces in names are shown and never evaluated", {
  d <- long_data(c("A{x}", "B"))
  expect_message(
    fit <- ccc_rm_reml(d, response = "y", subject = "id", method = "m", time = "t", verbose = TRUE),
    "A{x} vs B", fixed = TRUE, class = "rlang_message"
  )
  expect_true(is.finite(fit[1L, 2L]))
  expect_error(
    ba_rm(rbind(d, d[1L, ]), response = "y", subject = "id", method = "m", time = "t"),
    "method 'A{x}' appears more than once", fixed = TRUE
  )
  expect_error(fit_methods(X, vars = c("a", "no{z}"), methods = "pearson"), "\"no{z}\"", fixed = TRUE)
  expect_error(method_spec("bogus{1}"), "\"bogus{1}\"", fixed = TRUE)
  expect_error(method_spec("pearson", `zz{y}` = 1), "zz{y}", fixed = TRUE)
  # The supported estimators are listed in full.
  expect_error(method_spec("bogus"), "prob|cia_rm")

  fits <- suppressWarnings(fit_methods(
    X, methods = list(p = method_spec("pearson", ci = TRUE, ci_method = "x{y}")),
    on_error = "continue"
  ))
  expect_error(tidy(fits), "x{y}", fixed = TRUE)
  expect_error(estimate(fits), "x{y}", fixed = TRUE)
})

test_that("a wrong class is reported", {
  expect_error(skipped_corr_masks(1:3), "must be an object of class", class = "matrixCorr_arg_error")
})

test_that("warnings of a loop over pairs are combined", {
  notes <- matrixCorr:::.mc_pair_warnings(max_shown = 2L)
  expect_silent(notes$flush())
  for (nm in c("A{x}", "B", "C")) notes$add("Pair {.val {nm}} failed.", hint = "Check it.")
  seen <- character()
  withCallingHandlers(notes$flush(), warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_length(seen, 1L)
  expect_match(seen, "gave 3 warnings")
  expect_match(seen, "A{x}", fixed = TRUE)
  expect_match(seen, "1 further warning is not shown")
  expect_match(seen, "Check it")

  value <- notes$collect(label = "A and B", { warning("odd"); 7 })
  expect_identical(value, 7)
  expect_warning(notes$flush(), "odd")
})

test_that("other messages use cli", {
  expect_warning(biweight_mid_corr(X), "deprecated; use `bicor\\(\\)`", class = "deprecatedWarning")
  expect_warning(biweight_mid_corr(X), class = "rlang_warning")
  expect_error(hsic(X, seed = "a"), class = "matrixCorr_arg_error")
  expect_error(skipped_corr(X, seed = "a"), class = "matrixCorr_arg_error")
  expect_error(robust_dcor(X, seed = "a"), class = "matrixCorr_arg_error")
})
