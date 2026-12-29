test_that("bland_altman wrapper warns and preserves `two` mapping", {
  set.seed(1)
  x <- rnorm(40)
  y <- x + rnorm(40, sd = 0.5)

  expect_warning(
    bland_altman(x, y, two = 2),
    "removed on 2027-12-31"
  )

  old_fit <- suppressWarnings(bland_altman(x, y, two = 2))
  new_fit <- ba(x, y, loa_multiplier = 2)

  expect_equal(old_fit$mean.diffs, new_fit$mean.diffs, tolerance = 1e-12)
  expect_equal(old_fit$lower.limit, new_fit$lower.limit, tolerance = 1e-12)
  expect_equal(old_fit$upper.limit, new_fit$upper.limit, tolerance = 1e-12)
  expect_equal(old_fit$loa_multiplier, new_fit$loa_multiplier)
})

test_that("repeated-measures wrappers warn and preserve outputs", {
  set.seed(2)
  n_subject <- 8L
  n_time <- 3L
  subject <- rep(seq_len(n_subject), each = n_time)
  time <- rep(seq_len(n_time), times = n_subject)
  truth <- rnorm(n_subject, 10, 1)[subject]
  mA <- truth + rnorm(length(truth), sd = 0.3)
  mB <- truth + 0.2 + rnorm(length(truth), sd = 0.4)

  dat <- rbind(
    data.frame(y = mA, subject = subject, method = "A", time = time),
    data.frame(y = mB, subject = subject, method = "B", time = time)
  )

  expect_warning(
    bland_altman_repeated(
      data = dat,
      response = "y",
      subject = "subject",
      method = "method",
      time = "time"
    ),
    "removed on 2027-12-31"
  )

  old_ba <- suppressWarnings(
    bland_altman_repeated(
      data = dat,
      response = "y",
      subject = "subject",
      method = "method",
      time = "time",
      two = 2
    )
  )
  new_ba <- ba_rm(
    mode = 2L,
    data = dat,
    response = "y",
    subject = "subject",
    method = "method",
    time = "time",
    loa_multiplier = 2
  )

  expect_equal(old_ba$mean.diffs, new_ba$mean.diffs, tolerance = 1e-12)
  expect_equal(old_ba$lower.limit, new_ba$lower.limit, tolerance = 1e-12)
  expect_equal(old_ba$upper.limit, new_ba$upper.limit, tolerance = 1e-12)

  df <- expand.grid(subject = 1:10, time = 1:2, method = c("A", "B", "C"))
  df$y <- rnorm(nrow(df), mean = match(df$method, c("A", "B", "C")), sd = 1)

  expect_warning(
    ccc_pairwise_u_stat(
      df,
      response = "y",
      method = "method",
      subject = "subject",
      time = "time"
    ),
    "removed on 2027-12-31"
  )

  old_u <- suppressWarnings(
    ccc_pairwise_u_stat(
      df,
      response = "y",
      method = "method",
      subject = "subject",
      time = "time"
    )
  )
  new_u <- ccc_rm_ustat(
    df,
    response = "y",
    subject = "subject",
    method = "method",
    time = "time"
  )

  expect_equal(unclass(old_u), unclass(new_u), tolerance = 1e-12)

  expect_warning(
    ccc_lmm_reml(
      df,
      response = "y",
      rind = "subject",
      method = "method",
      time = "time",
      ci = TRUE
    ),
    "removed on 2027-12-31"
  )

  old_reml <- suppressWarnings(
    ccc_lmm_reml(
      df,
      response = "y",
      rind = "subject",
      method = "method",
      time = "time",
      ci = TRUE
    )
  )
  new_reml <- ccc_rm_reml(
    df,
    response = "y",
    subject = "subject",
    method = "method",
    time = "time",
    ci = TRUE
  )

  expect_equal(old_reml$est, new_reml$est, tolerance = 1e-12)
})

test_that("correlation wrappers warn and preserve outputs", {
  set.seed(123)
  X <- matrix(rnorm(120), ncol = 4)
  X[1, 1] <- 8

  expect_warning(biweight_mid_corr(X), "removed on 2027-12-31")
  old_bicor <- suppressWarnings(biweight_mid_corr(X))
  new_bicor <- bicor(X)
  expect_equal(unclass(old_bicor), unclass(new_bicor), tolerance = 1e-12)

  expect_warning(distance_corr(X), "removed on 2027-12-31")
  old_dcor <- suppressWarnings(distance_corr(X))
  new_dcor <- dcor(X)
  expect_equal(unclass(old_dcor), unclass(new_dcor), tolerance = 1e-12)
})

test_that("partial_correlation wrapper preserves the old default method", {
  set.seed(42)
  X <- matrix(rnorm(100 * 5), ncol = 5)

  expect_warning(partial_correlation(X), "pre-1.0 default `method = \"oas\"`")

  old_fit <- suppressWarnings(partial_correlation(X))
  new_fit <- pcorr(X, method = "oas")

  expect_equal(estimate(old_fit), estimate(new_fit), tolerance = 1e-12)
  expect_equal(attr(old_fit, "partial_method", exact = TRUE), "oas")
})

test_that("deprecated arguments warn with the removal date", {
  d <- expand.grid(time = 1:3, method = c("A", "B"), subject = 1:12)
  set.seed(75)
  d$y <- rnorm(12)[d$subject] + rnorm(nrow(d), sd = 0.5)
  for (fun in list(ccc_rm_reml, icc_rm_reml)) {
    fit <- function(...) fun(d, "y", "subject", method = "method", time = "time", ...)
    for (args in list(list(vc_alpha = 0.1), list(vc_test_order = "subj_time"))) {
      expect_warning(old <- do.call(fit, args), "removed on 2027-12-31",
                     class = "matrixCorr_deprecated_warning")
      expect_equal(estimate(old), estimate(fit()))
    }
    expect_error(fit(vc_alfa = 0.1), "vc_alfa")
  }
  x <- matrix(rnorm(40), 10, dimnames = list(NULL, letters[1:4]))
  for (args in list(list(check_na = TRUE), list(na_method = TRUE))) {
    expect_warning(do.call(dcor, c(list(x), args)), "removed on 2027-12-31",
                   class = "matrixCorr_deprecated_warning")
  }
  fit <- shrinkage_corr(x)
  expect_warning(hidden <- plot(fit, show_values = FALSE), "removed on 2027-12-31",
                 class = "matrixCorr_deprecated_warning")
  expect_length(hidden$layers, length(plot(fit, show_value = FALSE)$layers))
})

test_that("renamed arguments warn, match the new name and refuse both", {
  set.seed(7)
  d <- expand.grid(time = 1:3, method = c("A", "B"), subject = 1:12)
  d$y <- rnorm(12)[d$subject] + 0.3 * (d$method == "B") + rnorm(nrow(d), sd = 0.5)
  x <- matrix(rnorm(80), 20, dimnames = list(NULL, letters[1:4]))
  ratings <- matrix(sample(1:3, 60, TRUE), 20, 3)
  counts <- data.frame(
    y = rpois(48, 4), subject = factor(rep(1:12, each = 4)),
    method = factor(rep(c("A", "B"), 24)), replicate = factor(rep(rep(1:2, each = 2), 12))
  )
  rm_fit <- function(fun) function(...) fun(d, "y", "subject", method = "method", time = "time", ci = TRUE, ...)
  ba_fit <- function(...) ba_rm(d, "y", "subject", "method", "time", ...)
  cases <- list(
    list(rm_fit(ccc_rm_reml), list(ci_mode = "raw"), list(ci_method = "raw")),
    list(rm_fit(icc_rm_reml), list(ci_mode = "raw"), list(ci_method = "raw")),
    list(function(...) gwet_ac(ratings, ...), list(se_method = "none"), list(ci_method = "none")),
    list(function(...) krippendorff_alpha(ratings, ci = TRUE, n_boot = 49L, seed = 1L, ...),
         list(se_method = "bootstrap"), list(ci_method = "bootstrap")),
    list(function(...) multirater_kappa(ratings, ci = TRUE, ...),
         list(se_method = "jackknife"), list(ci_method = "jackknife")),
    list(function(...) cia(d, "y", "subject", "method", "time", ci = TRUE, seed = 1L, ...),
         list(inference = "bootstrap", B = 19L), list(ci_method = "bootstrap", n_boot = 19L)),
    list(function(...) cia_rm(d, "y", "subject", "method", "time", ci = TRUE, seed = 1L, ...),
         list(inference = "bootstrap", B = 19L), list(ci_method = "bootstrap", n_boot = 19L)),
    list(function(...) { set.seed(3); dcor(x, estimator = "improved", ...) },
         list(B = 20L), list(n_boot = 20L)),
    list(function(...) hsic(x, p_value = TRUE, seed = 1L, ...), list(B = 19L), list(n_perm = 19L)),
    list(function(...) xi_corr(x, ci = TRUE, seed = 1L, ...),
         list(bootstrap_reps = 19L), list(n_boot = 19L)),
    list(function(...) pcorr(x, ...), list(return_p_value = TRUE), list(p_value = TRUE)),
    list(function(...) ccc_glmm(counts, "y", "subject", "method", replicate = "replicate", ...),
         list(include_subject_method = TRUE), list(include_subj_method = TRUE)),
    list(function(...) ba_fit(ar = "ar1", ...), list(ar1_rho = 0.3), list(ar_rho = 0.3)),
    list(ba_fit, list(use_ar1 = TRUE), list(ar = "ar1")),
    list(function(...) bicor(x, ...), list(sparse_threshold = 0.2),
         list(output = "sparse", threshold = 0.2)),
    list(function(...) robust_dcor(x, n_perm = 9L, seed = 1L, ...),
         list(inference = "permutation"), list(p_value = TRUE))
  )
  # Keeps the deprecation warnings and drops warnings about the data.
  deprecations <- function(expr) {
    found <- list()
    value <- withCallingHandlers(expr, warning = function(w) {
      if (inherits(w, "matrixCorr_deprecated_warning")) found[[length(found) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
    list(value = value, warnings = found)
  }
  for (case in cases) {
    label <- paste(names(case[[2L]]), collapse = ", ")
    old <- deprecations(do.call(case[[1L]], case[[2L]]))
    new <- deprecations(do.call(case[[1L]], case[[3L]]))
    expect_length(old$warnings, length(case[[2L]]))
    expect_true(length(old$warnings) > 0L, info = label)
    expect_match(conditionMessage(old$warnings[[1L]]), "removed on 2027-12-31", info = label)
    expect_length(new$warnings, 0L)
    expect_equal(unclass(old$value), unclass(new$value), info = label)
  }
  expect_error(suppressWarnings(rm_fit(icc_rm_reml)(ci_mode = "raw", ci_method = "raw")), "ci_mode")
  expect_error(suppressWarnings(hsic(x, B = 9L, n_perm = 9L)), "B")
  expect_error(suppressWarnings(pcorr(x, return_p_value = TRUE, p_value = TRUE)), "return_p_value")
  expect_error(suppressWarnings(ba_fit(use_ar1 = TRUE, ar = "none")), "conflicts")
  expect_warning(
    fit_methods(x, method_spec("hsic", p_value = TRUE, B = 19L), seed = 1L),
    "`B` is deprecated", fixed = TRUE
  )
})

# Starts to fail on the removal date, as a reminder to delete what is left.
test_that("nothing deprecated remains after the removal date", {
  skip_on_cran()
  expect_setequal(intersect(names(.mc_deprecated$functions), getNamespaceExports("matrixCorr")),
                  names(.mc_deprecated$functions))
  expect_lt(Sys.Date(), .mc_deprecated$removal_date)
})
