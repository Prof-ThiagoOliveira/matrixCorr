psd_of <- function(x) attr(x, "psd_status", exact = TRUE)
psd_reason <- function(x) attr(x, "psd_reason", exact = TRUE)

test_that("Pearson structural status follows the resolved sample and output", {
  X <- as.matrix(datasets::trees)
  complete <- pearson_corr(X)
  expect_identical(psd_of(complete), "guaranteed")
  expect_match(psd_reason(complete), "Gram matrix", fixed = TRUE)
  expect_equal(as.matrix(complete), stats::cor(X), tolerance = 1e-12, ignore_attr = TRUE)

  missing <- X
  missing[1L, 1L] <- NA
  common <- pearson_corr(missing, na_method = "complete")
  pairwise <- pearson_corr(missing, na_method = "pairwise")
  expect_identical(psd_of(common), "guaranteed")
  expect_identical(psd_of(pairwise), "not_guaranteed")
  expect_match(psd_reason(pairwise), "Pairwise deletion", fixed = TRUE)
  expect_equal(
    as.matrix(common),
    stats::cor(missing, use = "complete.obs"),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_equal(
    as.matrix(pairwise),
    stats::cor(missing, use = "pairwise.complete.obs"),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_true(min(eigen(as.matrix(pairwise), symmetric = TRUE, only.values = TRUE)$values) >= -1e-8)
  expect_false(grepl("indefinite", psd_reason(pairwise), fixed = TRUE))

  sparse_full <- pearson_corr(X, output = "sparse", threshold = 0)
  sparse_thr <- pearson_corr(X, output = "sparse", threshold = 0.5)
  edge <- pearson_corr(X, output = "edge_list", threshold = 0, diag = TRUE)
  edge_nodiag <- pearson_corr(X, output = "edge_list", threshold = 0, diag = FALSE)
  sparse_nodiag <- pearson_corr(X, output = "sparse", threshold = 0, diag = FALSE)
  expect_identical(psd_of(sparse_full), "guaranteed")
  expect_identical(psd_of(sparse_thr), "not_guaranteed")
  expect_match(psd_reason(sparse_thr), "Hard thresholding", fixed = TRUE)
  expect_identical(psd_of(edge), "not_applicable")
  expect_identical(psd_of(edge_nodiag), "not_applicable")
  expect_identical(psd_of(sparse_nodiag), "not_applicable")
  expect_equal(
    as.matrix(sparse_full)[upper.tri(as.matrix(sparse_full))],
    as.matrix(complete)[upper.tri(as.matrix(complete))],
    tolerance = 1e-12
  )
  expect_identical(class(complete), class(pearson_corr(X)))
})

test_that("hard thresholding can destroy positive semidefiniteness", {
  R <- matrix(
    c(
      1.0, 0.8, 0.8,
      0.8, 1.0, 0.3,
      0.8, 0.3, 1.0
    ),
    nrow = 3,
    byrow = TRUE
  )
  R_thresholded <- R
  R_thresholded[abs(R_thresholded) < 0.5] <- 0
  expect_gte(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_lt(min(eigen(R_thresholded, symmetric = TRUE, only.values = TRUE)$values), 0)

  sparse <- pearson_corr(datasets::trees, output = "sparse", threshold = 0.5)
  original <- as.matrix(pearson_corr(datasets::trees))
  stored <- as.matrix(sparse)
  dropped <- abs(original) < 0.5
  diag(dropped) <- FALSE
  expect_true(all(abs(stored[dropped]) < 1e-12))
  expect_equal(stored[!dropped], original[!dropped], tolerance = 1e-12)
})

test_that("skipped correlation records pair-specific screening and can be indefinite", {
  set.seed(12)
  X <- matrix(rep_len(rnorm(40), 60L), nrow = 20, ncol = 3)
  X[1L, ] <- c(8, -8, 0)
  X[2L, ] <- c(-8, 0, 8)
  X[3L, ] <- c(0, 8, -8)
  colnames(X) <- c("a", "b", "c")
  fit <- skipped_corr(X, return_masks = TRUE)
  expect_identical(psd_of(fit), "not_guaranteed")
  expect_identical(psd_reason(fit), "Pair-specific outlier screening.")
  expect_lt(min(eigen(as.matrix(fit), symmetric = TRUE, only.values = TRUE)$values), -1e-8)
  expect_true(is.list(attr(fit, "skipped_masks", exact = TRUE)))
  again <- skipped_corr(X, return_masks = TRUE)
  expect_equal(as.matrix(fit), as.matrix(again), tolerance = 1e-12)
  expect_identical(
    attr(fit, "diagnostics", exact = TRUE)$n_complete,
    attr(again, "diagnostics", exact = TRUE)$n_complete
  )

  checked <- check_psd(fit)
  expect_false(checked$psd)
  expect_lt(checked$min_eigenvalue, -1e-8)
  expect_identical(checked$guarantee, "not_guaranteed")
  expect_false("psd_status" %in% names(summary(fit)))
})

test_that("robust correlations are Gram matrices only for a common sample", {
  X <- as.matrix(datasets::trees)
  missing <- X
  missing[1L, 1L] <- NA
  for (fn in list(bicor, pbcor, wincor)) {
    common <- fn(X)
    pairwise <- fn(missing, na_method = "pairwise")
    expect_identical(psd_of(common), "guaranteed")
    expect_identical(psd_of(pairwise), "not_guaranteed")
    expect_equal(as.matrix(common), as.matrix(fn(X)), tolerance = 1e-12)
  }
  expect_equal(
    as.matrix(spearman_rho(X)),
    stats::cor(X, method = "spearman"),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_identical(psd_of(spearman_rho(X)), "guaranteed")
  expect_identical(psd_of(spearman_rho(missing, na_method = "pairwise")), "not_guaranteed")
})

test_that("the recorded status is not a numerical eigenvalue verdict", {
  R_indefinite <- matrix(
    c(
      1.0,  0.9,  0.9,
      0.9,  1.0, -0.9,
      0.9, -0.9,  1.0
    ),
    nrow = 3,
    byrow = TRUE
  )
  ev <- sort(eigen(R_indefinite, symmetric = TRUE, only.values = TRUE)$values)
  expect_equal(ev, c(-0.8, 1.9, 1.9), tolerance = 1e-8)
})

test_that("other estimators receive the classification justified by their construction", {
  X <- as.matrix(datasets::attitude)
  expect_identical(psd_of(kendall_tau(X)), "not_guaranteed")
  expect_identical(psd_of(shrinkage_corr(X)), "guaranteed")
  expect_identical(psd_of(dcor(X)), "not_guaranteed")
  expect_identical(psd_of(bcdcor(X)), "not_guaranteed")
  expect_identical(psd_of(pcorr(datasets::trees)), "not_guaranteed")
  expect_identical(psd_of(hsic(X)), "not_applicable")
  expect_identical(psd_of(xi_corr(X)), "not_applicable")
  expect_identical(psd_of(ccc(datasets::trees)), "not_applicable")
  expect_identical(psd_of(lancaster_corr(X)), "unknown")
  expect_equal(as.matrix(kendall_tau(X)), as.matrix(kendall_tau(X)), tolerance = 1e-12)
  expect_equal(estimate(shrinkage_corr(X)), estimate(shrinkage_corr(X)))

  binary <- matrix(c(
    0, 1, 0,
    1, 1, 0,
    0, 0, 1,
    1, 0, 1,
    1, 1, 1,
    0, 1, 1
  ), ncol = 3, byrow = TRUE)
  colnames(binary) <- c("a", "b", "c")
  expect_identical(psd_of(tetrachoric(binary)), "not_guaranteed")

  subject <- rep(1:6, each = 3)
  panel <- data.frame(
    subject = subject,
    x = rep(1:6, each = 3) + c(0, 0.4, -0.2),
    y = rep(1:6, each = 3) * 0.5 + c(0.1, 0, -0.3),
    z = rep(6:1, each = 3) + c(0, 0.2, -0.1)
  )
  expect_identical(
    psd_of(rmcorr(panel, response = c("x", "y", "z"), subject = "subject")),
    "not_guaranteed"
  )
})

test_that("legacy objects, subsetting, and replacement do not keep a stale guarantee", {
  fit <- pearson_corr(datasets::trees)
  legacy <- fit
  attr(legacy, "psd_status") <- NULL
  attr(legacy, "psd_reason") <- NULL
  expect_no_error(capture.output(print(legacy)))
  expect_identical(check_psd(legacy)$guarantee, "unknown")

  part <- fit[1:2, 1:2]
  expect_false(inherits(part, "corr_matrix"))
  expect_null(attr(part, "psd_status", exact = TRUE))
  replaced <- fit
  replaced[1L, 2L] <- 0
  expect_false(inherits(replaced, "corr_result"))
  expect_null(attr(replaced, "psd_status", exact = TRUE))
})

test_that("viewer notices follow the selected result and the linkage", {
  guaranteed <- pearson_corr(datasets::trees)
  screened <- skipped_corr({
    set.seed(12)
    X <- matrix(rep_len(rnorm(40), 60L), nrow = 20, ncol = 3)
    X[1L, ] <- c(8, -8, 0)
    X[2L, ] <- c(-8, 0, 8)
    X[3L, ] <- c(0, 8, -8)
    colnames(X) <- c("a", "b", "c")
    X
  })
  parsed_fit <- matrixCorr:::.mc_parse_corr_object(guaranteed, "pearson")
  parsed_screen <- matrixCorr:::.mc_parse_corr_object(screened, "skipped")
  parsed_plain <- matrixCorr:::.mc_parse_corr_object(
    matrix(c(1, 0.2, 0.2, 1), nrow = 2, dimnames = list(c("a", "b"), c("a", "b"))),
    "plain"
  )
  expect_identical(parsed_fit$psd_status, "guaranteed")
  expect_identical(parsed_screen$psd_status, "not_guaranteed")
  expect_identical(parsed_plain$psd_status, "unknown")
  notice_fit <- matrixCorr:::.mc_psd_viewer_notice(parsed_fit$psd_status, parsed_fit$psd_reason)
  notice_screen <- matrixCorr:::.mc_psd_viewer_notice(parsed_screen$psd_status, parsed_screen$psd_reason)
  expect_false(identical(notice_fit, notice_screen))
  expect_match(notice_screen, "not guaranteed", fixed = TRUE)
  expect_match(notice_screen, "Pair-specific outlier screening", fixed = TRUE)
  expect_match(notice_fit, "not a numerical eigenvalue check", fixed = TRUE)

  ordered <- matrixCorr:::.mc_reorder_matrix(as.matrix(guaranteed), method = "complete")
  ward <- matrixCorr:::.mc_reorder_matrix(as.matrix(guaranteed), method = "ward.D")
  expect_null(ordered$message)
  expect_match(ward$message, "Euclidean geometry", fixed = TRUE)
  expect_identical(sort(colnames(ward$matrix)), sort(colnames(as.matrix(guaranteed))))
})

test_that("print and summary leave positive semidefiniteness to check_psd()", {
  fit <- pearson_corr(datasets::trees)
  out <- capture.output(
    print(fit),
    print(summary(fit)),
    print(skipped_corr(datasets::trees)),
    print(pearson_corr(datasets::trees, output = "edge_list"))
  )
  expect_false(any(grepl("semidefinite|^Reason", out)))
})

test_that("check_psd() computes the verdict from the stored values", {
  X <- as.matrix(datasets::trees)
  fit <- pearson_corr(X)
  checked <- check_psd(fit)
  expect_true(checked$psd)
  expect_equal(checked$min_eigenvalue, min(eigen(stats::cor(X))$values), tolerance = 1e-10)
  expect_identical(checked$guarantee, "guaranteed")
  expect_identical(checked$dimension, 3L)
  expect_true(check_psd(unclass(stats::cor(X)))$psd)
  expect_identical(check_psd(stats::cor(X))$guarantee, "unknown")

  sparse <- pearson_corr(X, output = "sparse", threshold = 0.55)
  expect_identical(check_psd(sparse)$guarantee, "not_guaranteed")
  expect_equal(
    check_psd(sparse)$min_eigenvalue,
    min(eigen(as.matrix(sparse), symmetric = TRUE)$values),
    tolerance = 1e-10
  )

  # rank-deficient Gram matrices have rounding error around zero
  set.seed(3)
  expect_true(check_psd(pearson_corr(matrix(rnorm(200), 5, 40)))$psd)

  expect_identical(check_psd(ccc(datasets::trees))$guarantee, "not_applicable")
  expect_identical(
    check_psd(ccc(datasets::trees, ci = TRUE))$min_eigenvalue,
    check_psd(ccc(datasets::trees))$min_eigenvalue
  )
  expect_identical(check_psd(matrix(c(1, NA, NA, 1), 2))$psd, NA)
  expect_output(print(checked), "positive_semidefinite *: yes")
  expect_output(print(checked), "guaranteed_by_method *: yes")
})

test_that("check_psd() rejects inputs without a symmetric matrix", {
  X <- as.matrix(datasets::trees)
  expect_error(check_psd(pearson_corr(X, output = "edge_list")), "edge list")
  expect_error(check_psd(pearson_corr(X, output = "sparse", diag = FALSE)), "diagonal")
  expect_error(check_psd(pearson_corr(X, y = X[, 1:2])), "square")
  expect_error(check_psd(xi_corr(X)), "symmetric")
  expect_error(check_psd(diag(2), tol = -1), "non-negative")
})
