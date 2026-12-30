# Behaviour of the Shiny viewers found in a review of every control.

review_data <- function() {
  set.seed(42)
  z <- rnorm(80)
  data.frame(a = z + rnorm(80), b = z + rnorm(80), c = -z + rnorm(80),
             d = rnorm(80), e = -z + rnorm(80, sd = 0.5))
}

# The viewer's app, returned instead of run, with plotly treated as missing so
# that the static heatmap and its click input are used.
capture_app <- function(viewer, ...) {
  captured <- new.env()
  testthat::local_mocked_bindings(
    runApp = function(appDir, ...) assign("app", appDir, envir = captured),
    .package = "shiny"
  )
  testthat::local_mocked_bindings(.mc_has_namespace = function(pkg) !identical(pkg, "plotly"))
  viewer(...)
  captured$app
}

test_that("a heatmap click is applied once and not repeated by other controls", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  fit <- pearson_corr(review_data())
  app <- capture_app(view_corr_shiny, fit)
  shiny::testServer(app, {
    vars <- colnames(fit)
    session$setInputs(matrix_choice = "default", var_choice = vars, threshold = 0,
                      corr_range = c(-1, 1), use_abs = FALSE, mask_diag = FALSE,
                      sig_filter = "none", palette = "default", cluster_mode = "none",
                      show_values = TRUE, pair_row = "", pair_col = "")
    # Cell (column 2, row 1 from the bottom) is row "e", column "b".
    session$setInputs(heatmap_click = list(x = 2.3, y = 1.2))
    expect_null(selected_pair())
    session$setInputs(pair_row = "e", pair_col = "b")
    expect_identical(unname(selected_pair()), c("e", "b"))
    session$setInputs(pair_row = "a", pair_col = "c")
    session$setInputs(palette = "cvd", threshold = 0.1)
    expect_identical(unname(selected_pair()), c("a", "c"))
  })
})

test_that("a click anywhere inside a cell selects it and the diagonal is ignored", {
  m <- matrix(0.5, 6, 6, dimnames = list(letters[1:6], letters[1:6]))
  df <- matrixCorr:::.mc_heatmap_df(m)
  expect_identical(matrixCorr:::.mc_static_click_pair(df, list(x = 2.4, y = 3.4)),
                   c("b", "d"))
  expect_null(matrixCorr:::.mc_static_click_pair(df, list(x = 0.2, y = 3)))
  res <- list(matrix = m)
  expect_null(matrixCorr:::.mc_click_pair(list(x = 1, y = 6), res, FALSE))
  expect_identical(matrixCorr:::.mc_click_pair(list(x = 1, y = 5), res, FALSE), c("a", "b"))
})

test_that("absolute values are used in the hover, the CSV and the range", {
  fit <- pearson_corr(review_data())
  info <- matrixCorr:::.mc_parse_corr_object(fit, "x")
  hover <- matrixCorr:::.mc_hover_text(info$matrix, info, use_abs = TRUE)
  r <- info$matrix["a", "c"]
  expect_true(r < 0)
  expect_match(hover["a", "c"], sprintf("|r| = %.3f (r = %.3f)", abs(r), r), fixed = TRUE)
  sc <- info$scale
  expect_equal(matrixCorr:::.mc_map_range(c(-1, 1), sc, TRUE), c(0, 1))
  expect_equal(matrixCorr:::.mc_map_range(c(0, 1), sc, FALSE), c(-1, 1))
  expect_equal(matrixCorr:::.mc_map_range(c(-0.8, -0.3), sc, TRUE), c(0.3, 0.8))
  expect_equal(matrixCorr:::.mc_map_range(c(0.2, 0.6), sc, FALSE), c(-1, 1))
})

test_that("the code export writes a rule for the significance filter", {
  skip_if_not_installed("shiny")
  set.seed(7)
  X <- matrix(rnorm(60 * 30), 60, dimnames = list(NULL, paste0("v", 1:30)))
  X[, 2] <- X[, 1] + rnorm(60, sd = 0.3)
  fit <- pearson_corr(X, ci = TRUE)
  info <- matrixCorr:::.mc_parse_corr_object(fit, "x")
  input <- list(var_choice = colnames(info$matrix), corr_range = c(-1, 1), use_abs = FALSE,
                cluster_mode = "none", threshold = 0, mask_diag = FALSE,
                sig_filter = "ci", show_values = FALSE)
  res <- matrixCorr:::.mc_viewer_filter(info, input)
  code <- matrixCorr:::.mc_view_code(res, obj_expr = "fit", sig_mode = "ci")
  expect_lt(length(strsplit(code, "\n")[[1L]]), 40L)
  env <- new.env()
  eval(parse(text = code), env)
  expect_equal(unname(env$m), unname(res$matrix))
  fit_p <- pcorr(X[, 1:12], p_value = TRUE)
  info_p <- matrixCorr:::.mc_parse_corr_object(fit_p, "x")
  if (!is.null(info_p$inference$q)) {
    input$var_choice <- colnames(info_p$matrix)
    input$sig_filter <- "bh"
    input$sig_alpha <- 0.1
    res_p <- matrixCorr:::.mc_viewer_filter(info_p, input)
    code_p <- matrixCorr:::.mc_view_code(res_p, obj_expr = "fit_p", sig_mode = "bh", sig_alpha = 0.1)
    env <- new.env()
    eval(parse(text = code_p), env)
    expect_equal(unname(env$m), unname(res_p$matrix))
  }
})

test_that("plain matrices get consistent names and reproducible code", {
  skip_if_not_installed("shiny")
  m <- cor(review_data())
  unnamed <- unname(m)
  info <- matrixCorr:::.mc_parse_corr_object(unnamed, "x")
  input <- list(var_choice = c("V1", "V3", "V4"), corr_range = c(-1, 1), use_abs = FALSE,
                cluster_mode = "none", threshold = 0, mask_diag = FALSE,
                sig_filter = "none", show_values = TRUE)
  res <- matrixCorr:::.mc_viewer_filter(info, input)
  env <- new.env()
  eval(parse(text = matrixCorr:::.mc_view_code(res, obj_expr = "unnamed")), env)
  expect_equal(env$m, res$matrix)
  cols_only <- m
  rownames(cols_only) <- NULL
  expect_identical(rownames(matrixCorr:::.mc_parse_corr_object(cols_only, "x")$matrix), colnames(m))
  bad <- m
  rownames(bad) <- rev(rownames(m))
  expect_error(matrixCorr:::.mc_parse_corr_object(bad, "x"), "row and column names")
})

test_that("list names are completed and made unique", {
  fit <- pearson_corr(review_data())
  out <- matrixCorr:::.mc_prepare_corr_inputs(list(A = fit, A = spearman_rho(review_data()), fit))
  expect_identical(names(out), c("A", "A 1", "Matrix 3"))
  expect_length(matrixCorr:::.mc_prepare_corr_inputs(list()), 0L)
})

test_that("viewer arguments are validated", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  fit <- pearson_corr(review_data())
  for (bad in list(0, 1, -1, NA, 2.7, c(2, 3), "3")) {
    expect_error(view_corr_shiny(fit, default_max_vars = bad), "default_max_vars")
  }
  expect_error(view_corr_shiny(fit, title = c("a", "b")), "title")
  expect_error(view_corr_shiny(fit, title = NA_character_), "title")
  expect_identical(matrixCorr:::.mc_check_max_vars(Inf), Inf)
})

test_that("an empty variable selection asks for two variables", {
  skip_if_not_installed("shiny")
  info <- matrixCorr:::.mc_parse_corr_object(pearson_corr(review_data()), "x")
  input <- list(var_choice = character(), corr_range = c(-1, 1))
  expect_error(matrixCorr:::.mc_viewer_filter(info, input), "at least two variables")
})

test_that("values without a fixed range use a scale centred on zero when needed", {
  covm <- cov(review_data())
  info <- matrixCorr:::.mc_parse_corr_object(covm, "x")
  expect_identical(info$scale$type, "unbounded")
  p <- matrixCorr:::.mc_build_heatmap(covm, signed = FALSE, show_values = TRUE, use_abs = FALSE,
                                      use_plotly = FALSE, scale = info$scale)
  lim <- p$scales$get_scales("fill")$limits
  expect_equal(lim[[1L]], -lim[[2L]])
  expect_gte(lim[[2L]], max(abs(covm)))
  near_unit <- cor(review_data()) * (1 + 1e-9)
  expect_identical(matrixCorr:::.mc_parse_corr_object(near_unit, "x")$scale$type, "signed")
})

test_that("cell labels contrast with dark fills", {
  ink <- matrixCorr:::.mc_label_colours(c(0, 1), c("#FDE725", "#21908C", "#440154"), c(0, 1))
  expect_identical(ink, c("black", "white"))
})

test_that("edge lists report variables without stored pairs separately", {
  m <- matrix(NA_real_, 4, 4, dimnames = list(letters[1:4], letters[1:4]))
  diag(m) <- 1
  m["a", "b"] <- m["b", "a"] <- 0.8
  res <- matrixCorr:::.mc_filter_matrix_by_range(m, c(-1, 1), bounds = c(-1, 1))
  expect_match(res$message, "2 of 4 variables have no stored pair", fixed = TRUE)
  expect_false(any(grepl("Range filter", res$message)))
})

test_that("the pairs download follows the search and the sort", {
  info <- matrixCorr:::.mc_parse_corr_object(pearson_corr(review_data()), "x")
  tbl <- matrixCorr:::.mc_viewer_pair_table(info$matrix, info)
  all_rows <- matrixCorr:::.mc_pairs_view(tbl, search = "a", sort_by = "estimate", n = Inf)
  expect_identical(nrow(all_rows), sum(tbl$item1 == "a" | tbl$item2 == "a"))
  expect_false(is.unsorted(rev(all_rows$estimate)))
})

test_that("the adjusted p-value cut-off is kept within [0, 1]", {
  fit <- pcorr(review_data(), p_value = TRUE)
  info <- matrixCorr:::.mc_parse_corr_object(fit, "x")
  skip_if(is.null(info$inference$q))
  low <- matrixCorr:::.mc_significance_mask(info$matrix, info, "bh", alpha = -1)
  expect_match(low$message, "at most 0 ", fixed = TRUE)
  high <- matrixCorr:::.mc_significance_mask(info$matrix, info, "bh", alpha = 2)
  expect_false(any(high$hide))
})

test_that("the slider lower bound lies on its step grid", {
  sc <- matrixCorr:::.mc_estimand_scale(structure(list(), class = "bcdcor"),
                                        matrix(c(1, -0.142, -0.142, 1), 2))
  expect_equal(sc$bounds[[1L]], -0.15)
})

test_that("a single rmcorr result explains why it cannot be viewed", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  set.seed(3)
  dat <- data.frame(id = rep(1:10, each = 4), x = rnorm(40), y = rnorm(40), z = rnorm(40))
  no_data <- rmcorr(dat, response = c("x", "y", "z"), subject = "id")
  old <- function(x) suppressWarnings(view_rmcorr_shiny(x), classes = "deprecatedWarning")
  expect_error(old(no_data), "keep_data")
  pair <- rmcorr(dat, response = c("x", "y"), subject = "id")
  expect_error(old(pair), "rmcorr_matrix")
})

test_that("a single matrix reports why it cannot be shown", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  m <- cor(review_data())
  rownames(m) <- toupper(rownames(m))
  expect_error(view_corr_shiny(m), "row and column names")
})

test_that("the pair choosers follow the displayed variables", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  fit <- pearson_corr(review_data())
  app <- capture_app(view_corr_shiny, fit)
  shiny::testServer(app, {
    session$setInputs(matrix_choice = "default", var_choice = colnames(fit), threshold = 0,
                      corr_range = c(-1, 1), use_abs = FALSE, mask_diag = FALSE,
                      sig_filter = "none", palette = "default", cluster_mode = "none",
                      show_values = TRUE, pair_row = "a", pair_col = "e")
    expect_identical(unname(selected_pair()), c("a", "e"))
    expect_true(output$mc_abs_available)
    session$setInputs(var_choice = c("a", "b", "c"))
    expect_null(selected_pair())
  })
})

test_that("p-values are formatted one by one", {
  expect_identical(matrixCorr:::.mc_format_p(c(0.5, 0.0123, NA, 1e-20)),
                   c("0.5", "0.0123", "", "<1e-16"))
})

test_that("agreement and reliability matrices record that PSD does not apply", {
  set.seed(1)
  X <- matrix(rnorm(300), 60, dimnames = list(NULL, letters[1:5]))
  for (fit in list(ccc(X), ccc(X, ci = TRUE), icc(X), icc(X, ci = TRUE))) {
    expect_identical(attr(fit, "psd_status", exact = TRUE), "not_applicable")
  }
  expect_match(attr(icc(X), "psd_reason", exact = TRUE), "reliability matrix", fixed = TRUE)
})
