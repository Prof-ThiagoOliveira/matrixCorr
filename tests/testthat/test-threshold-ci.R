# Intervals on thresholded Pearson output. Limits are stored for the retained
# pairs only, and with complete data they are computed for those pairs alone.

ci_awkward_data <- function(n = 40, p = 12, seed = 81) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("V", seq_len(p))))
  X[, 2] <- X[, 1] + rnorm(n, sd = 0.5)
  X[, 3] <- X[, 1]                       # r = 1
  X[, 5] <- X[, 5] * 1e-6 + 1e8          # small spread around a large mean
  X[, 6] <- round(X[, 6])                # ties
  X[, 7] <- X[, 7] * 1e-150
  X[, 8] <- X[, 1] * 1e150 + rnorm(n) * 1e149
  X
}

# Limits of the retained pairs, read from tidy(), against the dense route.
expect_limits_match_dense <- function(thresholded, dense, label) {
  td <- tidy(thresholded)
  dd <- tidy(dense)
  k <- match(paste(td$item1, td$item2), paste(dd$item1, dd$item2))
  expect_false(anyNA(k), label = label)
  expect_equal(td$estimate, dd$estimate[k], tolerance = 1e-12, label = label)
  expect_equal(td$lwr, dd$lwr[k], tolerance = 1e-12, label = label)
  expect_equal(td$upr, dd$upr[k], tolerance = 1e-12, label = label)
}

ci_fit <- function(X, method, ...) {
  args <- list(X, ci = TRUE, ci_method = method, ...)
  if (method %in% c("percentile", "bca")) args <- c(args, list(n_boot = 199L, seed = 7L))
  suppressWarnings(do.call(pearson_corr, args))
}

test_that("pairwise Pearson kernel is exact for a small spread around a large mean", {
  set.seed(5)
  x <- rnorm(30)
  y <- x + rnorm(30)
  shifted <- cbind(x = x, y = y * 1e-6 + 1e8)
  exact <- stats::cor(x, shifted[, 2] - 1e8)
  fit <- pearson_corr(shifted, ci = TRUE)
  expect_equal(unclass(fit)[1, 2], exact, tolerance = 1e-12)
  shifted[3, 1] <- NA
  pairwise <- pearson_corr(shifted, na_method = "pairwise")
  keep <- stats::complete.cases(shifted)
  expect_equal(unclass(pairwise)[1, 2], stats::cor(x[keep], shifted[keep, 2] - 1e8),
               tolerance = 1e-12)
})

test_that("thresholded limits equal the dense limits for every interval method", {
  X <- ci_awkward_data()
  for (method in c("fisher", "jackknife", "percentile", "bca")) {
    dense <- ci_fit(X, method)
    for (output in c("edge_list", "sparse")) {
      for (diag in c(TRUE, FALSE)) {
        fit <- ci_fit(X, method, output = output, threshold = 0.15, diag = diag)
        expect_limits_match_dense(fit, dense, paste(method, output, diag))
      }
    }
  }
})

test_that("limits are stored in the documented form", {
  X <- ci_awkward_data()
  edge <- pearson_corr(X, ci = TRUE, output = "edge_list", threshold = 0.15)
  expect_identical(names(edge), c("row", "col", "value", "lwr", "upr"))
  expect_identical(names(as.data.frame(edge)), c("row", "col", "value", "lwr", "upr"))
  expect_identical(attr(edge, "ci")$conf.level, 0.95)
  expect_true(all(is.nan(edge$lwr[edge$row == edge$col])))
  limits <- ci(edge)
  expect_s4_class(limits$lwr, "sparseMatrix")
  expect_identical(limits$lwr, limits$lwr.ci)

  sp <- pearson_corr(X, ci = TRUE, ci_method = "jackknife", output = "sparse", threshold = 0.15)
  stored <- attr(sp, "ci")
  for (name in c("lwr.ci", "upr.ci")) {
    expect_identical(class(stored[[name]]), class(sp), label = name)
    expect_identical(stored[[name]]@i, sp@i, label = name)
    expect_identical(stored[[name]]@p, sp@p, label = name)
  }
  expect_identical(stored$ci.method, "jackknife_fisher_z")
  expect_null(stored$est)

  boot <- ci_fit(X, "bca", output = "edge_list", threshold = 0.15)
  pairs <- attr(boot, "ci")$bootstrap$pairs
  expect_identical(names(pairs), c("row", "col", "n_boot_valid", "status",
                                   "bias_correction", "acceleration"))
  expect_identical(nrow(pairs), sum(boot$row != boot$col))
  expect_identical(attr(boot, "ci")$bootstrap$seed, 7L)
})

test_that("dense and direct routes give limits in the same form", {
  X <- ci_awkward_data()
  X[2, 4] <- NA
  pairwise <- pearson_corr(X, na_method = "pairwise", ci = TRUE, output = "sparse",
                           threshold = 0.15)
  complete <- pearson_corr(X, na_method = "complete", ci = TRUE, output = "sparse",
                           threshold = 0.15)
  expect_identical(names(attr(pairwise, "ci")), names(attr(complete, "ci")))
  expect_identical(attr(pairwise, "ci")$lwr.ci@i, pairwise@i)
  dense <- pearson_corr(X, na_method = "pairwise", ci = TRUE)
  expect_limits_match_dense(pairwise, dense, "pairwise")
  dense <- pearson_corr(X, na_method = "complete", ci = TRUE)
  expect_limits_match_dense(complete, dense, "complete")
  expect_identical(attr(complete, "diagnostics")$n_removed, 1L)
})

test_that("thresholded limits with complete data never form the dense matrices", {
  X <- ci_awkward_data(p = 9)
  dense_ref <- list(
    fisher = pearson_corr(X, ci = TRUE),
    jackknife = pearson_corr(X, ci = TRUE, ci_method = "jackknife")
  )
  forbid <- function(...) stop("dense route used")
  testthat::local_mocked_bindings(
    pearson_matrix_pairwise_cpp = forbid,
    pearson_matrix_cpp = forbid,
    pair_jackknife_se_cpp = forbid,
    pair_bootstrap_ci_cpp = forbid,
    .package = "matrixCorr"
  )
  for (method in names(dense_ref)) {
    for (output in c("edge_list", "sparse")) {
      fit <- pearson_corr(X, ci = TRUE, ci_method = method, output = output, threshold = 0.15)
      expect_limits_match_dense(fit, dense_ref[[method]], paste(method, output))
      fdr <- pearson_corr(X, ci = TRUE, ci_method = method, output = output, threshold_fdr = 0.2)
      expect_s3_class(tidy(fdr), "data.frame")
    }
  }
  Xna <- X
  Xna[1, 2] <- NA
  expect_no_error(pearson_corr(Xna, na_method = "complete", ci = TRUE, output = "edge_list",
                               threshold = 0.15))
  expect_no_error(ci_fit(X, "bca", output = "edge_list", threshold = 0.15))
})

test_that("limits with a significance threshold use the selected pairs", {
  X <- ci_awkward_data(p = 30)
  dense <- pearson_corr(X, ci = TRUE)
  fdr <- pearson_corr(X, ci = TRUE, output = "edge_list", threshold_fdr = 0.1)
  plain <- pearson_corr(X, output = "edge_list", threshold_fdr = 0.1)
  expect_identical(as.data.frame(fdr)[, c("row", "col")], as.data.frame(plain)[, c("row", "col")])
  expect_limits_match_dense(fdr, dense, "fdr")
  sig <- pearson_corr(X, ci = TRUE, output = "sparse", threshold_p = 0.01)
  expect_limits_match_dense(sig, dense, "p")
})

test_that("limits for two sets of columns equal the square block", {
  X <- ci_awkward_data(p = 14)
  x <- X[, 1:6]
  y <- X[, 7:14]
  for (method in c("fisher", "jackknife", "bca")) {
    args <- list(cbind(x, y), ci = TRUE, ci_method = method)
    if (method == "bca") args <- c(args, list(n_boot = 199L, seed = 7L))
    square <- suppressWarnings(do.call(pearson_corr, args))
    for (output in c("edge_list", "sparse")) {
      fit <- ci_fit(x, method, y = y, output = output, threshold = 0.1)
      expect_limits_match_dense(fit, square, paste(method, output))
    }
  }
  set.seed(4)
  xs <- Matrix::rsparsematrix(60, 5, 0.3)
  ys <- Matrix::rsparsematrix(60, 4, 0.3)
  fit <- pearson_corr(xs, y = ys, ci = TRUE, output = "edge_list", threshold = 0.05)
  square <- pearson_corr(as.matrix(cbind(xs, ys)), ci = TRUE)
  td <- tidy(fit)
  k <- cbind(as.integer(td$item1), 5L + as.integer(td$item2))
  expect_equal(td$lwr, unname(attr(square, "ci")$lwr.ci[k]), tolerance = 1e-12)
})

test_that("sparse input gives Fisher limits without forming the dense matrices", {
  set.seed(9)
  S <- Matrix::rsparsematrix(80, 20, 0.2)
  dense <- pearson_corr(as.matrix(S), ci = TRUE)
  testthat::local_mocked_bindings(
    pearson_matrix_pairwise_cpp = function(...) stop("dense route used"),
    .package = "matrixCorr"
  )
  fit <- pearson_corr(S, ci = TRUE, output = "edge_list", threshold = 0.1)
  td <- tidy(fit)
  k <- cbind(as.integer(td$item1), as.integer(td$item2))
  expect_equal(td$lwr, unname(attr(dense, "ci")$lwr.ci[k]), tolerance = 1e-12)
})

test_that("accessors show the stored limits", {
  X <- ci_awkward_data()
  dense <- pearson_corr(X, ci = TRUE)
  for (output in c("edge_list", "sparse")) {
    fit <- pearson_corr(X, ci = TRUE, output = output, threshold = 0.15, diag = FALSE)
    expect_limits_match_dense(fit, dense, output)
    expect_equal(confint(fit)[, c("lwr", "upr")], tidy(fit)[, c("lwr", "upr")],
                 ignore_attr = TRUE)
    sm <- summary(fit)
    expect_true(all(c("lwr", "upr") %in% names(sm)))
    td <- tidy(fit)
    expect_equal(sm$lwr, td$lwr[match(paste(sm$item1, sm$item2), paste(td$item1, td$item2))],
                 tolerance = 1e-3)
    expect_output(print(sm), "ci_width")
    expect_output(print(fit))
    plotted <- plot(fit)$data
    expect_true(all(c("lwr", "upr") %in% names(plotted)))
  }
  fits <- fit_methods(X, method_spec("pearson", ci = TRUE, output = "edge_list",
                                     threshold = 0.15))
  rows <- tidy(fits)
  rows <- rows[rows$item1 != rows$item2, ]
  dd <- tidy(dense)
  k <- match(paste(rows$item1, rows$item2), paste(dd$item1, dd$item2))
  expect_equal(rows$lwr, dd$lwr[k], tolerance = 1e-12)
})

test_that("pair interval kernels do not depend on the thread count", {
  X <- ci_awkward_data(p = 16)
  pairs <- which(upper.tri(diag(16)), arr.ind = TRUE)
  for (type in 0:2) {
    one <- matrixCorr:::pair_list_ci_cpp(X, pairs[, 1] - 1L, pairs[, 2] - 1L, FALSE, type,
                                         99L, 0.95, 3L, 1L)
    for (threads in c(2L, 4L)) {
      many <- matrixCorr:::pair_list_ci_cpp(X, pairs[, 1] - 1L, pairs[, 2] - 1L, FALSE, type,
                                            99L, 0.95, 3L, threads)
      expect_identical(many, one, label = paste(type, threads))
    }
  }
  for (method in c("jackknife", "bca")) {
    one <- ci_fit(X, method, output = "edge_list", threshold = 0.1, n_threads = 1L)
    four <- ci_fit(X, method, output = "edge_list", threshold = 0.1, n_threads = 4L)
    expect_identical(as.data.frame(four), as.data.frame(one))
  }
})

test_that("Spearman and CCC thresholded limits equal the dense limits", {
  X <- ci_awkward_data()
  Xna <- X
  Xna[3, 4] <- NA
  for (output in c("edge_list", "sparse")) {
    for (diag in c(TRUE, FALSE)) {
      label <- paste(output, diag)
      expect_limits_match_dense(
        spearman_rho(X, ci = TRUE, output = output, threshold = 0.15, diag = diag),
        spearman_rho(X, ci = TRUE), paste("spearman", label)
      )
      for (method in c("delta", "jackknife")) {
        expect_limits_match_dense(
          ccc(X, ci = TRUE, ci_method = method, output = output, threshold = 0.1, diag = diag),
          ccc(X, ci = TRUE, ci_method = method), paste("ccc", method, label)
        )
      }
    }
    for (na in c("pairwise", "complete")) {
      expect_limits_match_dense(
        spearman_rho(Xna, ci = TRUE, na_method = na, output = output, threshold = 0.1),
        spearman_rho(Xna, ci = TRUE, na_method = na), paste("spearman", na, output)
      )
      expect_limits_match_dense(
        ccc(Xna, ci = TRUE, na_method = na, output = output, threshold = 0.1),
        ccc(Xna, ci = TRUE, na_method = na), paste("ccc", na, output)
      )
    }
  }
  forbid <- function(...) stop("dense route used")
  testthat::local_mocked_bindings(
    spearman_matrix_pairwise_cpp = forbid,
    pair_jackknife_se_cpp = forbid,
    .package = "matrixCorr"
  )
  expect_no_error(spearman_rho(X, ci = TRUE, output = "edge_list", threshold = 0.15))
  expect_no_error(ccc(X, ci = TRUE, ci_method = "jackknife", output = "sparse", threshold = 0.1))
  fit <- ccc(Xna, ci = TRUE, na_method = "complete", output = "edge_list", threshold = 0.1)
  expect_identical(attr(fit, "diagnostics")$n_complete, nrow(X) - 1L)
})

test_that("CCC of identical columns is one with limits at one on every route", {
  X <- ci_awkward_data()
  dense <- ccc(X, ci = TRUE)
  expect_identical(unclass(dense$est)["V1", "V3"], 1)
  expect_identical(c(dense$lwr.ci["V1", "V3"], dense$upr.ci["V1", "V3"]), c(1, 1))
  expect_lte(max(unclass(ccc(X))), 1)
})

test_that("Spearman pair interval kernel does not depend on the thread count", {
  X <- ci_awkward_data(p = 16)
  pairs <- which(upper.tri(diag(16)), arr.ind = TRUE)
  one <- matrixCorr:::spearman_pair_ci_cpp(X, pairs[, 1] - 1L, pairs[, 2] - 1L, 0.95, 1L)
  for (threads in c(2L, 4L)) {
    expect_identical(
      matrixCorr:::spearman_pair_ci_cpp(X, pairs[, 1] - 1L, pairs[, 2] - 1L, 0.95, threads),
      one
    )
  }
})

test_that("pairwise Pearson kernel equals stats::cor on awkward columns", {
  set.seed(31)
  n <- 50
  X <- cbind(
    a = rnorm(n),
    b = rnorm(n) * 1e-6 + 1e8,
    c = round(rnorm(n)),
    d = rnorm(n) * 1e-150,
    e = rnorm(n) * 1e150,
    f = rep(3, n),
    g = rnorm(n)
  )
  X[, "g"] <- X[, "a"] + rnorm(n)
  X[c(2, 7), "a"] <- NA
  X[c(3, 9, 11), "b"] <- NA
  X[5, "e"] <- NA
  # The offset is removed exactly before the reference is computed.
  ref_data <- X
  ref_data[, "b"] <- X[, "b"] - 1e8
  ref <- suppressWarnings(stats::cor(ref_data, use = "pairwise.complete.obs"))
  fit <- unclass(pearson_corr(X, na_method = "pairwise"))
  off <- row(ref) != col(ref) & is.finite(ref)
  expect_equal(fit[off], ref[off], tolerance = 1e-12)
  expect_true(all(is.na(fit["f", ])))
  two <- unclass(pearson_corr(X[, c("a", "b")], na_method = "pairwise"))
  expect_equal(two[1, 2], ref["a", "b"], tolerance = 1e-12)
  one <- unclass(pearson_corr(X, na_method = "pairwise", n_threads = 1L))
  four <- unclass(pearson_corr(X, na_method = "pairwise", n_threads = 4L))
  expect_identical(four, one)
})

test_that("CCC equals Lin's formula and stays in [-1, 1]", {
  lin <- function(x, y) {
    mx <- mean(x); my <- mean(y)
    sxy <- mean((x - mx) * (y - my))
    2 * sxy / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
  }
  set.seed(32)
  z <- rnorm(20)
  x <- c(z, -z)                          # mean exactly zero, so CCC(x, -x) = -1
  X <- cbind(x = x, same = x, neg = -x, shift = x + 0.5, other = rnorm(40), const = 2)
  fit <- unclass(ccc(X))
  for (b in c("same", "neg", "shift", "other")) {
    expect_equal(fit["x", b], lin(X[, "x"], X[, b]), tolerance = 1e-12, label = b)
  }
  expect_identical(fit["x", "same"], 1)
  expect_identical(fit["x", "neg"], -1)
  expect_identical(fit["x", "const"], lin(X[, "x"], X[, "const"]))
  expect_equal(unclass(ccc(X[, c("x", "shift")]))[1, 2], lin(x, x + 0.5), tolerance = 1e-12)
  limits <- ccc(X, ci = TRUE)
  expect_identical(c(limits$lwr.ci["x", "neg"], limits$upr.ci["x", "neg"]), c(-1, -1))
  expect_identical(unclass(ccc(X, n_threads = 4L)), fit)
})
