# The viewers describe each estimand by its own scale, symmetry and
# uncertainty, taken from the metadata stored on the result.

viewer_data <- function(n = 60, seed = 1) {
  set.seed(seed)
  X <- data.frame(a = stats::rnorm(n))
  X$b <- X$a + stats::rnorm(n)
  X$c <- stats::rnorm(n)
  X
}

viewer_info <- function(obj, label = "x") {
  matrixCorr:::.mc_parse_corr_object(obj, label)
}

viewer_input <- function(info, ...) {
  utils::modifyList(list(
    var_choice = colnames(info$matrix), corr_range = info$scale$bounds,
    use_abs = FALSE, cluster_mode = "none", cluster_method = "complete",
    threshold = 0, mask_diag = FALSE, show_values = TRUE
  ), list(...))
}

test_that("the scale follows the estimand, not the sign of the values", {
  positive <- pearson_corr(mtcars[, c("disp", "hp", "cyl")])
  expect_true(all(as.matrix(positive) > 0))
  s <- viewer_info(positive)$scale
  expect_identical(s$type, "signed")
  expect_identical(s$symbol, "r")
  expect_equal(s$bounds, c(-1, 1))

  K <- data.frame(a = rep(1:3, 20), b = rep(c(1:3, 3:1), 10))
  kappa <- viewer_info(cohen_kappa(K))$scale
  expect_identical(kappa$type, "signed")
  expect_identical(kappa$symbol, "\u03ba")

  X <- viewer_data()
  expect_identical(viewer_info(dcor(X))$scale$type, "unsigned")
  expect_equal(viewer_info(dcor(X))$scale$bounds, c(0, 1))
  expect_identical(viewer_info(spearman_rho(X))$scale$symbol, "\u03c1")
  expect_identical(viewer_info(kendall_tau(X))$scale$symbol, "\u03c4")
  expect_identical(viewer_info(ccc(X))$scale$symbol, "\u03c1c")
})

test_that("unsigned estimands keep slightly negative values on a one sided scale", {
  skip_if_not_installed("shiny")
  X <- viewer_data()
  info <- viewer_info(bcdcor(X))
  M <- info$matrix
  off <- M[row(M) != col(M)]
  expect_true(any(off < 0))
  expect_identical(info$scale$type, "unsigned")
  # The lower bound starts on the slider's 0.05 grid, below the smallest value.
  expect_equal(info$scale$bounds, c(floor(min(off) / 0.05) * 0.05, 1))
  res <- matrixCorr:::.mc_viewer_filter(info, viewer_input(info), use_plotly = FALSE)
  expect_true(any(grepl("no direction", res$status_messages, fixed = TRUE)))
})

test_that("an unbounded estimand takes its range from the data and is not clustered", {
  skip_if_not_installed("shiny")
  X <- viewer_data()
  info <- viewer_info(hsic(X, normalise = FALSE))
  M <- info$matrix
  off <- M[row(M) != col(M)]
  expect_identical(info$scale$type, "unbounded")
  expect_equal(info$scale$bounds, c(0, max(off)))
  expect_false(info$unit_diag)
  res <- matrixCorr:::.mc_viewer_filter(
    info, viewer_input(info, cluster_mode = "abs"), use_plotly = FALSE
  )
  expect_identical(colnames(res$matrix), colnames(M))
  expect_true(any(grepl("not available", res$status_messages, fixed = TRUE)))
})

test_that("a plain matrix is read as a correlation only when its values allow it", {
  m <- matrix(c(1, 0.3, 0.3, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_identical(viewer_info(m)$scale$type, "signed")
  big <- matrix(c(4, 2, 2, 5), 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_identical(viewer_info(big)$scale$type, "unbounded")
  expect_equal(viewer_info(big)$scale$bounds, c(0, 2))
})

test_that("the heatmap legend and limits come from the scale", {
  X <- viewer_data()
  info <- viewer_info(cohen_kappa(data.frame(a = rep(1:3, 20), b = rep(c(1:3, 3:1), 10))))
  p <- matrixCorr:::.mc_build_heatmap(
    info$matrix, signed = TRUE, show_values = FALSE, use_abs = FALSE,
    use_plotly = FALSE, scale = info$scale
  )
  fill <- p$scales$get_scales("fill")
  expect_identical(fill$name, "\u03ba")
  expect_equal(fill$limits, c(-1, 1))
  q <- matrixCorr:::.mc_build_heatmap(
    info$matrix, signed = TRUE, show_values = FALSE, use_abs = TRUE,
    use_plotly = FALSE, scale = info$scale
  )
  expect_identical(q$scales$get_scales("fill")$name, "|\u03ba|")
  expect_equal(q$scales$get_scales("fill")$limits, c(0, 1))
})

test_that("asymmetric results use every directed pair", {
  X <- viewer_data()
  info <- viewer_info(xi_corr(X))
  M <- info$matrix
  expect_false(info$symmetric)
  vals <- matrixCorr:::.mc_corr_distribution_values(M, symmetric = FALSE)
  expect_equal(sort(vals), sort(M[row(M) != col(M)]))
  tbl <- matrixCorr:::.mc_corr_summary_table(vals, directed = TRUE)
  expect_identical(tbl$Metric[[1]], "Directed pairs shown")
  expect_identical(tbl$Value[[1]], "6")
  pairs <- matrixCorr:::.mc_viewer_pair_table(M, info)
  expect_identical(nrow(pairs), 6L)
  expect_equal(pairs$estimate, M[cbind(pairs$item1, pairs$item2)])
})

test_that("clustering treats missing pairs as no association and symmetrises by the maximum", {
  m <- matrix(c(1, 0.9, NA, 0.1,
                0.9, 1, 0.2, NA,
                NA, 0.2, 1, 0.8,
                0.1, NA, 0.8, 1), 4, byrow = TRUE,
              dimnames = list(letters[1:4], letters[1:4]))
  zero <- m
  zero[is.na(zero)] <- 0
  got <- matrixCorr:::.mc_reorder_matrix(m, mode = "signed", method = "average")
  ref <- matrixCorr:::.mc_reorder_matrix(zero, mode = "signed", method = "average")
  expect_identical(got$order, ref$order)
  expect_true(any(grepl("no association", got$message, fixed = TRUE)))
  expect_true(is.na(got$matrix[match("a", rownames(got$matrix)), match("c", colnames(got$matrix))]))

  a <- matrix(c(1, 0.7, 0.1, 0.2, 1, 0.6, 0.3, 0.1, 1), 3, byrow = TRUE,
              dimnames = list(letters[1:3], letters[1:3]))
  asym <- matrixCorr:::.mc_reorder_matrix(a, mode = "abs", method = "complete", symmetric = FALSE)
  sym <- matrixCorr:::.mc_reorder_matrix(pmax(a, t(a)), mode = "abs", method = "complete")
  expect_identical(asym$order, sym$order)
  expect_true(any(grepl("maximum", asym$message, fixed = TRUE)))
  expect_equal(asym$matrix, a[asym$order, asym$order])
})

test_that("stored intervals, p-values and counts are aligned to the matrix", {
  X <- viewer_data()
  X$a[1] <- NA
  fit <- pearson_corr(X, ci = TRUE, na_method = "pairwise")
  info <- viewer_info(fit)
  inf <- info$inference
  expect_equal(inf$lwr, attr(fit, "ci")$lwr.ci, ignore_attr = TRUE)
  expect_equal(inf$upr["a", "b"], attr(fit, "ci")$upr.ci["a", "b"])
  expect_equal(inf$n["a", "b"], 59)
  expect_equal(inf$conf_level, 0.95)

  edge <- pearson_corr(viewer_data(), ci = TRUE, output = "edge_list", threshold = 0.3)
  einf <- viewer_info(edge)$inference
  ab <- edge$lwr[edge$row == "a" & edge$col == "b"]
  expect_equal(einf$lwr["a", "b"], ab)
  expect_equal(einf$lwr["b", "a"], ab)
  expect_equal(einf$conf_level, 0.95)
  expect_true(is.na(einf$lwr["a", "c"]))

  p <- viewer_info(pcorr(viewer_data(), p_value = TRUE))$inference
  expect_equal(p$p, attr(pcorr(viewer_data(), p_value = TRUE), "inference")$p_value,
               ignore_attr = TRUE)
  expect_null(viewer_info(pearson_corr(viewer_data()))$inference$lwr)
})

test_that("the hover text and pairs table carry the stored uncertainty", {
  fit <- pearson_corr(viewer_data(), ci = TRUE)
  info <- viewer_info(fit)
  hover <- matrixCorr:::.mc_hover_text(info$matrix, info)
  lwr <- attr(fit, "ci")$lwr.ci["a", "b"]
  expect_match(hover["a", "b"], "95% CI", fixed = TRUE)
  expect_match(hover["a", "b"], format(round(lwr, 3), nsmall = 3), fixed = TRUE)
  pairs <- matrixCorr:::.mc_viewer_pair_table(info$matrix, info)
  expect_identical(nrow(pairs), 3L)
  expect_equal(pairs$lwr[pairs$item1 == "a" & pairs$item2 == "b"], lwr)
  expect_true(all(pairs$conf_level == 0.95))
  expect_true(all(c("item1", "item2", "estimate", "lwr", "upr") %in% names(pairs)))
})

test_that("summaries say when they cover a selected subset", {
  skip_if_not_installed("shiny")
  fit <- pearson_corr(viewer_data(), output = "edge_list", threshold = 0.3)
  info <- viewer_info(fit)
  expect_equal(info$stored_threshold, 0.3)
  res <- matrixCorr:::.mc_viewer_filter(info, viewer_input(info), use_plotly = FALSE)
  expect_equal(res$selection_threshold, 0.3)
  res2 <- matrixCorr:::.mc_viewer_filter(
    viewer_info(pearson_corr(viewer_data())),
    viewer_input(viewer_info(pearson_corr(viewer_data())), threshold = 0.2),
    use_plotly = FALSE
  )
  expect_equal(res2$selection_threshold, 0.2)

  sig <- viewer_info(pearson_corr(viewer_data(), output = "edge_list", threshold_p = 0.05))
  expect_identical(sig$selection_rule, "p-value at most 0.05")
  items <- matrixCorr:::.mc_viewer_meta_items(list(matrix = sig$matrix, meta = sig))
  expect_match(items[["Stored selection"]], "p-value at most 0.05", fixed = TRUE)
  expect_match(items[["Stored selection"]], format(signif(sig$stored_threshold, 3)), fixed = TRUE)
})

test_that("unusable elements of a list are named in a warning", {
  K <- data.frame(a = rep(1:3, 20), b = rep(c(1:3, 3:1), 10))
  expect_warning(
    res <- matrixCorr:::.mc_prepare_corr_inputs(list(
      Pearson = pearson_corr(viewer_data()), Alpha = krippendorff_alpha(K)
    )),
    "Alpha"
  )
  expect_identical(names(res), "Pearson")
})

test_that("registering the logo leaves the random number stream untouched", {
  skip_if_not_installed("shiny")
  set.seed(5)
  before <- .Random.seed
  matrixCorr:::.mc_register_logo_resource(matrixCorr:::.mc_logo_path())
  expect_identical(.Random.seed, before)
})

test_that("the rmcorr pair summary reports the stored interval of the matrix", {
  set.seed(3)
  d <- data.frame(s = rep(1:12, each = 5))
  d$a <- stats::rnorm(60) + rep(stats::rnorm(12), each = 5)
  d$b <- d$a * 0.5 + stats::rnorm(60)
  d$c <- stats::rnorm(60)
  fit <- rmcorr(d, response = c("a", "b", "c"), subject = "s", keep_data = TRUE)
  info <- matrixCorr:::.mc_parse_rmcorr_object(fit, "fit")
  expect_identical(info$scale$type, "signed")
  pair <- matrixCorr:::.mc_rmcorr_view_pair_fit(info, "a", "b")
  out <- matrixCorr:::.mc_rmcorr_pair_summary(info, "a", "b", pair)
  ci <- attr(fit, "ci")
  expect_match(out[["Confidence interval"]],
               format(signif(ci$lwr.ci["a", "b"], 4)), fixed = TRUE)
  expect_identical(out[["Correlation"]], format(signif(unclass(fit)["a", "b"], 4)))
  expect_equal(pair$r, unclass(fit)["a", "b"], tolerance = 1e-10)
})

test_that("the rebuilt pair fit reproduces the stored bootstrap interval", {
  set.seed(3)
  d <- data.frame(s = rep(1:12, each = 5))
  d$a <- stats::rnorm(60) + rep(stats::rnorm(12), each = 5)
  d$b <- d$a * 0.5 + stats::rnorm(60)
  d$c <- stats::rnorm(60)
  for (estimator in c("ancova", "weighted")) {
    fit <- rmcorr(d, response = c("a", "b", "c"), subject = "s", keep_data = TRUE,
                  estimator = estimator, ci_method = "bootstrap", n_boot = 99, seed = 11)
    info <- matrixCorr:::.mc_parse_rmcorr_object(fit, "fit")
    ci <- attr(fit, "ci")
    for (pr in list(c("a", "b"), c("b", "c"), c("c", "a"))) {
      pair <- matrixCorr:::.mc_rmcorr_view_pair_fit(info, pr[[1]], pr[[2]])
      expect_identical(c(pair$lwr, pair$upr),
                       c(ci$lwr.ci[pr[[1]], pr[[2]]], ci$upr.ci[pr[[1]], pr[[2]]]))
    }
  }
})

test_that("the viewer server builds every output for each kind of estimand", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  X <- viewer_data()
  X$d <- stats::rnorm(nrow(X))
  app <- NULL
  local_mocked_bindings(runApp = function(appDir, ...) app <<- appDir, .package = "shiny")
  view_corr_shiny(list(P = pearson_corr(X, ci = TRUE), Xi = xi_corr(X),
                       H = hsic(X, normalise = FALSE)))
  expect_s3_class(app, "shiny.appobj")
  shiny::testServer(app, {
    session$setInputs(
      matrix_choice = "P", var_choice = names(X), corr_range = c(-1, 1),
      threshold = 0, use_abs = FALSE, mask_diag = FALSE, cluster_mode = "signed",
      cluster_method = "average", show_values = TRUE
    )
    expect_identical(dim(filtered_matrix()$matrix), c(4L, 4L))
    expect_match(output$dist_summary, "Pairs shown", fixed = TRUE)
    pairs <- utils::read.csv(output$download_pairs)
    expect_identical(nrow(pairs), 6L)
    expect_true(all(c("lwr", "upr") %in% names(pairs)))
    expect_gt(file.size(output$download_plot), 0)
    expect_gt(file.size(output$download_plot_pdf), 0)
    # Without a working cairo the PDF falls back to grDevices::pdf().
    testthat::with_mocked_bindings(
      expect_gt(file.size(output$download_plot_pdf), 0),
      .mc_cairo_pdf_works = function() FALSE
    )
    session$setInputs(matrix_choice = "Xi", corr_range = NULL, mask_diag = TRUE,
                      cluster_mode = "abs")
    expect_match(output$dist_summary, "Directed pairs shown", fixed = TRUE)
    session$setInputs(matrix_choice = "H")
    expect_true(any(grepl("not available", filtered_matrix()$status_messages, fixed = TRUE)))
  })
})
