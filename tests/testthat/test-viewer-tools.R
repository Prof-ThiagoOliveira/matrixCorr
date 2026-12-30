# Pairs table, significance filters, comparison, code export and the other
# exploration tools of the viewers.

tools_data <- function(n = 60, seed = 1) {
  set.seed(seed)
  X <- data.frame(a = stats::rnorm(n))
  X$b <- X$a + stats::rnorm(n)
  X$c <- stats::rnorm(n)
  X$d <- 0.4 * X$c + stats::rnorm(n)
  X
}

tools_info <- function(obj, label = "x") {
  matrixCorr:::.mc_parse_corr_object(obj, label)
}

tools_input <- function(info, ...) {
  utils::modifyList(list(
    var_choice = colnames(info$matrix), corr_range = info$scale$bounds,
    use_abs = FALSE, cluster_mode = "none", cluster_method = "complete",
    threshold = 0, mask_diag = FALSE, show_values = TRUE,
    sig_filter = "none", sig_alpha = 0.05, palette = "default"
  ), list(...))
}

tools_filter <- function(info, ...) {
  matrixCorr:::.mc_viewer_filter(info, tools_input(info, ...), use_plotly = FALSE)
}

test_that("adjusted p-values follow Benjamini and Hochberg over every stored pair", {
  fit <- pcorr(tools_data(), p_value = TRUE)
  info <- tools_info(fit)
  p <- attr(fit, "inference")$p_value
  up <- upper.tri(p)
  expect_equal(info$inference$q[up], stats::p.adjust(p[up], method = "BH"))
  expect_equal(info$inference$q, t(info$inference$q))
  expect_identical(info$inference$bh_family, 6L)
  expect_true("bh" %in% matrixCorr:::.mc_significance_choices(info))
  expect_false("ci" %in% matrixCorr:::.mc_significance_choices(info))
})

test_that("the adjusted p-value filter uses the whole result, not the display", {
  skip_if_not_installed("shiny")
  info <- tools_info(pcorr(tools_data(), p_value = TRUE))
  q <- info$inference$q
  res <- tools_filter(info, sig_filter = "bh", sig_alpha = 0.05)
  off <- row(q) != col(q)
  expect_identical(is.na(res$matrix)[off], (q > 0.05)[off])
  expect_true(any(grepl("all 6 pairs", res$status_messages, fixed = TRUE)))
  sub <- tools_filter(info, var_choice = c("a", "b", "c"), sig_filter = "bh", sig_alpha = 0.05)
  expect_identical(is.na(sub$matrix["a", "b"]), q["a", "b"] > 0.05)
})

test_that("the interval filter keeps only pairs whose interval excludes 0", {
  skip_if_not_installed("shiny")
  fit <- pearson_corr(tools_data(), ci = TRUE)
  info <- tools_info(fit)
  ci <- attr(fit, "ci")
  res <- tools_filter(info, sig_filter = "ci")
  excludes <- ci$lwr.ci > 0 | ci$upr.ci < 0
  off <- row(excludes) != col(excludes)
  expect_identical(is.finite(res$matrix)[off], excludes[off])
  expect_identical(diag(res$matrix), diag(info$matrix))
  expect_true(any(grepl("pointwise", res$status_messages, fixed = TRUE)))
})

test_that("a result holding only selected pairs is not adjusted", {
  fit <- pcorr(tools_data(), p_value = TRUE)
  attr(fit, "output") <- "edge_list"
  info <- matrixCorr:::.mc_viewer_metadata(fit, as.matrix(unclass(fit)))
  expect_null(info$inference$q)
  expect_match(info$inference$bh_note, "selected by a threshold", fixed = TRUE)
})

test_that("the pairs view searches, sorts and truncates", {
  fit <- pearson_corr(tools_data(), ci = TRUE)
  info <- tools_info(fit)
  tbl <- matrixCorr:::.mc_viewer_pair_table(info$matrix, info)
  top <- matrixCorr:::.mc_pairs_view(tbl, sort_by = "abs", n = 2)
  expect_identical(nrow(top), 2L)
  expect_identical(attr(top, "total"), 6L)
  expect_equal(abs(top$estimate), sort(abs(tbl$estimate), decreasing = TRUE)[1:2])
  found <- matrixCorr:::.mc_pairs_view(tbl, search = "B", sort_by = "ci_width")
  expect_true(all(found$item1 == "b" | found$item2 == "b"))
  expect_identical(attr(found, "total"), 3L)
  expect_false(is.unsorted(found$upr - found$lwr))
  shown <- matrixCorr:::.mc_format_pairs(found, info)
  expect_identical(names(shown)[1:3], c("Variable 1", "Variable 2", "r"))
  expect_true(all(c("Lower", "Upper", "n") %in% names(shown)))
})

test_that("the selected pair card gives the stored values of the cell", {
  skip_if_not_installed("shiny")
  fit <- pcorr(tools_data(), p_value = TRUE)
  info <- tools_info(fit)
  items <- matrixCorr:::.mc_pair_detail_items(info, "a", "b")
  expect_identical(items[["Estimate"]], format(signif(info$matrix["a", "b"], 4)))
  expect_identical(items[["P-value"]], matrixCorr:::.mc_format_p(info$inference$p["a", "b"]))
  expect_identical(items[["Adjusted p-value (BH)"]],
                   matrixCorr:::.mc_format_p(info$inference$q["a", "b"]))
  xi <- tools_info(xi_corr(tools_data()))
  expect_identical(matrixCorr:::.mc_pair_detail_items(xi, "a", "b")[["Pair"]], "a \u2192 b")
  p <- matrixCorr:::.mc_pair_scatter(tools_data(), "a", "b", info)
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(p$data), 60L)
})

test_that("results are compared only on a common scale", {
  X <- tools_data()
  pear <- tools_info(pearson_corr(X), "Pearson")
  spear <- tools_info(spearman_rho(X[, c("d", "c", "b")]), "Spearman")
  cmp <- matrixCorr:::.mc_compare_results(pear, spear)
  expect_true(cmp$ok)
  expect_identical(colnames(cmp$diff), c("b", "c", "d"))
  expect_equal(
    cmp$pairs$difference[cmp$pairs$item1 == "b" & cmp$pairs$item2 == "c"],
    pear$matrix["b", "c"] - spear$matrix["b", "c"]
  )
  expect_identical(nrow(cmp$pairs), 3L)
  expect_match(cmp$message, "different quantities", fixed = TRUE)
  expect_s3_class(matrixCorr:::.mc_compare_heatmap(cmp), "ggplot")
  expect_s3_class(matrixCorr:::.mc_compare_scatter(cmp), "ggplot")
  expect_identical(names(matrixCorr:::.mc_format_compare(cmp))[3:5], c("Pearson", "Spearman", "Difference"))

  expect_false(matrixCorr:::.mc_compare_results(pear, tools_info(dcor(X)))$ok)
  expect_false(matrixCorr:::.mc_compare_results(pear, tools_info(hsic(X, normalise = FALSE)))$ok)
  same <- matrixCorr:::.mc_compare_results(pear, tools_info(pearson_corr(X), "Again"))
  expect_null(same$message)
  expect_true(all(same$pairs$difference == 0))
})

test_that("the exported code rebuilds the displayed matrix", {
  skip_if_not_installed("shiny")
  X <- tools_data()
  set.seed(2)
  K <- data.frame(a = sample(1:3, 60, TRUE), b = sample(1:3, 60, TRUE), c = sample(1:3, 60, TRUE))
  rm_data <- data.frame(s = rep(1:12, each = 5), a = stats::rnorm(60), b = stats::rnorm(60), c = stats::rnorm(60))
  objects <- list(
    dense = pearson_corr(X, ci = TRUE),
    edge = pearson_corr(X, output = "edge_list", threshold = 0.2),
    sparse = spearman_rho(X, output = "sparse", threshold = 0.1),
    xi = xi_corr(X),
    partial = pcorr(X, p_value = TRUE),
    ccc_ci = ccc(X, ci = TRUE),
    kappa = cohen_kappa(K),
    plain = cor(X),
    rm = rmcorr(rm_data, response = c("a", "b", "c"), subject = "s")
  )
  settings <- list(
    list(),
    list(cluster_mode = "abs", threshold = 0.1, mask_diag = TRUE),
    list(sig_filter = "ci", use_abs = TRUE),
    list(sig_filter = "bh", sig_alpha = 0.5, var_choice = c("d", "a", "c"))
  )
  for (nm in names(objects)) {
    info <- tools_info(objects[[nm]], nm)
    for (st in settings) {
      if (!is.null(st$var_choice) && !all(st$var_choice %in% colnames(info$matrix))) next
      res <- do.call(tools_filter, c(list(info), st))
      code <- matrixCorr:::.mc_view_code(res, obj_expr = "results", element = nm)
      env <- new.env()
      env$results <- objects
      eval(parse(text = code), envir = env)
      shown <- if (res$use_abs) abs(res$matrix) else res$matrix
      expect_equal(env$m, shown, ignore_attr = TRUE, info = paste(nm, deparse(st)))
      expect_identical(dimnames(env$m), dimnames(shown), info = nm)
    }
  }
})

test_that("clustering keeps its tree for the dendrogram and the order export", {
  skip_if_not_installed("shiny")
  info <- tools_info(pearson_corr(tools_data()))
  res <- tools_filter(info, cluster_mode = "signed", cluster_method = "average")
  expect_s3_class(res$hc, "hclust")
  expect_identical(colnames(res$matrix), res$hc$labels[res$hc$order])
  p <- matrixCorr:::.mc_dendrogram_plot(res$hc)
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(p$data), 3L * 3L)
  expect_null(tools_filter(info)$hc)
})

test_that("the colour blind safe palette changes the colours, not the scale", {
  m <- matrix(c(1, -1, -1, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  scale <- matrixCorr:::.mc_default_scale(TRUE)
  fills <- function(palette, mat = m, sc = scale) {
    p <- matrixCorr:::.mc_build_heatmap(mat, signed = TRUE, show_values = FALSE,
                                        use_abs = FALSE, use_plotly = FALSE,
                                        scale = sc, palette = palette)
    stats::setNames(toupper(ggplot2::ggplot_build(p)$data[[1]]$fill),
                    matrixCorr:::.mc_heatmap_df(mat)$Value)
  }
  cvd <- fills("cvd")
  expect_identical(unname(cvd[names(cvd) == "1"][1]), "#542788")
  expect_identical(unname(cvd[names(cvd) == "-1"][1]), "#B35806")
  expect_identical(unname(fills("default")[names(cvd) == "1"][1]), "#63B8FF")
  unsigned <- list(symbol = "dCor", name = "Distance correlation", type = "unsigned", bounds = c(0, 1))
  u <- fills("cvd", abs(m), unsigned)
  expect_identical(unname(u[1]), "#440154")
  expect_equal(matrixCorr:::.mc_plotly_colorscale(TRUE, "cvd")[[3]], list(1, "#542788"))
  expect_equal(matrixCorr:::.mc_plotly_colorscale(TRUE), matrixCorr:::.mc_plotly_colorscale(TRUE, "default"))
})

test_that("the optional data are checked at the boundary", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  local_mocked_bindings(runApp = function(appDir, ...) invisible(appDir), .package = "shiny")
  fit <- pearson_corr(tools_data())
  expect_error(view_corr_shiny(fit, data = 1:3), "data")
  expect_error(view_corr_shiny(fit, data = data.frame(z = 1:3)), "columns named")
  expect_null(view_corr_shiny(fit, data = tools_data()))
})

test_that("the viewer server drives the new tabs", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  X <- tools_data()
  results <- list(P = pearson_corr(X, ci = TRUE), S = spearman_rho(X), D = dcor(X))
  app <- NULL
  local_mocked_bindings(runApp = function(appDir, ...) app <<- appDir, .package = "shiny")
  view_corr_shiny(results, data = X)
  shiny::testServer(app, {
    session$setInputs(
      matrix_choice = "P", var_choice = names(X), corr_range = c(-1, 1),
      threshold = 0, use_abs = FALSE, mask_diag = FALSE, cluster_mode = "signed",
      cluster_method = "average", show_values = TRUE, sig_filter = "ci",
      sig_alpha = 0.05, palette = "cvd", pairs_search = "a", pairs_sort = "abs",
      pairs_n = 10, compare_with = "S"
    )
    expect_match(output$pairs_table, "Variable 1", fixed = TRUE)
    expect_match(output$compare_table, "Difference", fixed = TRUE)
    expect_match(output$view_code, "results[[\"P\"]]", fixed = TRUE)
    expect_match(output$view_code, "attr(obj, \"ci\")$lwr.ci", fixed = TRUE)
    expect_gt(file.size(output$download_dendrogram), 0)
    order <- utils::read.csv(output$download_order)
    expect_identical(order$variable, colnames(filtered_matrix()$matrix))
    session$setInputs(pair_row = "a", pair_col = "b")
    expect_match(output$pair_detail$html, "Confidence interval", fixed = TRUE)
    expect_match(output$pair_scatter$src, "^data:image/png")
    session$setInputs(compare_with = "D")
    expect_error(output$compare_table, "common scale")
  })
})

test_that("pairs a sparse result did not store are shown as missing", {
  X <- tools_data()
  fit <- spearman_rho(X, output = "sparse", threshold = 0.1)
  info <- tools_info(fit)
  full <- as.matrix(spearman_rho(X))
  kept <- abs(full) >= 0.1
  expect_identical(is.finite(info$matrix), kept)
  expect_equal(info$matrix[kept], full[kept])
  edge <- tools_info(spearman_rho(X, output = "edge_list", threshold = 0.1))
  expect_identical(is.na(info$matrix), is.na(edge$matrix))
  directed <- tools_info(xi_corr(X, output = "sparse", threshold = 0.05))
  xi <- unclass(xi_corr(X))
  expect_identical(is.finite(directed$matrix), abs(xi) >= 0.05 | row(xi) == col(xi))
})

test_that("the repeated-measures viewer drives the new tabs", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  set.seed(3)
  d <- data.frame(s = rep(1:12, each = 5), a = stats::rnorm(60), b = stats::rnorm(60), c = stats::rnorm(60))
  d$b <- d$b + d$a
  fit <- rmcorr(d, response = c("a", "b", "c"), subject = "s", keep_data = TRUE)
  app <- NULL
  local_mocked_bindings(runApp = function(appDir, ...) app <<- appDir, .package = "shiny")
  suppressWarnings(view_rmcorr_shiny(fit), classes = "deprecatedWarning")
  shiny::testServer(app, {
    session$setInputs(
      matrix_choice = "default", var_choice = c("a", "b", "c"), corr_range = c(-1, 1),
      threshold = 0, use_abs = FALSE, mask_diag = FALSE, cluster_mode = "none",
      show_values = TRUE, sig_filter = "bh", sig_alpha = 1, palette = "default",
      pairs_search = "", pairs_sort = "p", pairs_n = 50, pair_x = "a", pair_y = "b",
      pair_show_legend = FALSE
    )
    expect_match(output$pairs_table, "Adjusted p", fixed = TRUE)
    expect_match(output$view_code, "obj <- fit", fixed = TRUE)
    # A single result has no Compare tab.
    expect_error(output$compare_table, "hasn't been defined")
  })
})
