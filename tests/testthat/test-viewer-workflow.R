# The single viewer on workflows, grouped fits and results without a matrix.

workflow_data <- function() {
  set.seed(11)
  subject <- rep(1:12, each = 5)
  level <- stats::rnorm(12)[subject]
  data.frame(
    site = rep(c("north", "south"), each = 30),
    subject = subject,
    a = level + stats::rnorm(60),
    b = level + stats::rnorm(60),
    c = stats::rnorm(60)
  )
}

viewer_app <- function(x, ...) {
  app <- NULL
  testthat::local_mocked_bindings(runApp = function(appDir, ...) app <<- appDir, .package = "shiny")
  testthat::local_mocked_bindings(.mc_has_namespace = function(pkg) !identical(pkg, "plotly"))
  view_corr_shiny(x, ...)
  app
}

test_that("every registered estimator gives at least one view", {
  d <- workflow_data()
  d$g1 <- factor(rep(c("x", "y", "z"), 20))
  d$g2 <- factor(rep(c("x", "y", "z"), each = 20))
  fit <- suppressWarnings(fit_methods(
    list(cont = d[, c("a", "b", "c")], cat = d[, c("g1", "g2")]),
    list(pearson = method_spec("pearson", dataset = "cont"),
         ba = method_spec("ba", dataset = "cont", vars = c("a", "b")),
         alpha = method_spec("krippendorff_alpha", dataset = "cat"))
  ))
  items <- matrixCorr:::.mc_view_items(fit, "fit")
  expect_identical(names(items), c("pearson", "ba", "alpha"))
  for (item in items) {
    expect_true(any(item$views[c("heatmap", "estimates", "plot")]), info = item$key)
  }
})

test_that("each kind of result gets the tabs that apply to it", {
  d <- workflow_data()
  fit <- fit_methods(
    d,
    list(corr = method_spec("pearson", vars = c("a", "b", "c")),
         agree = method_spec("ba", vars = c("a", "b")),
         within = method_spec("rmcorr", response = c("a", "b", "c"), subject = "subject",
                              keep_data = TRUE)),
    group_by = "site"
  )
  items <- matrixCorr:::.mc_view_items(fit, "fit")
  expect_identical(names(items), c(
    "corr [site: north]", "corr [site: south]", "agree [site: north]",
    "agree [site: south]", "within [site: north]", "within [site: south]"
  ))
  tabs <- function(key) matrixCorr:::.mc_view_tabs(items[[key]], TRUE, 4L)
  expect_identical(tabs("corr [site: north]"),
                   c("Overview", "Heatmap", "Pairs", "Distribution", "Compare", "Estimates", "Code"))
  expect_identical(tabs("agree [site: north]"), c("Overview", "Estimates", "Plot", "Code"))
  expect_true("Pair Plot" %in% tabs("within [site: south]"))

  # The code of a record returns exactly its object.
  env <- list2env(list(fit = fit))
  for (item in items) {
    expect_identical(eval(parse(text = item$code), env), item$fit, info = item$key)
  }
  # So does the code of the Code tab, for every matrix.
  for (item in Filter(function(item) item$views[["heatmap"]], items)) {
    input <- list(var_choice = colnames(item$info$matrix), corr_range = c(-1, 1),
                  use_abs = FALSE, cluster_mode = "none", threshold = 0,
                  mask_diag = FALSE, sig_filter = "none", show_values = TRUE)
    res <- matrixCorr:::.mc_viewer_filter(item$info, input)
    out <- new.env()
    out$fit <- fit
    eval(parse(text = matrixCorr:::.mc_view_code(res, "fit", obj_code = item$code)), out)
    expect_equal(out$m, res$matrix, info = item$key)
  }
  rows <- matrixCorr:::.mc_view_data(d, items[["corr [site: south]"]]$task)
  expect_identical(unique(rows$site), "south")
})

test_that("the code of a group with a decimal value finds that group", {
  d <- workflow_data()
  d$dose <- rep(c(0.1, 1 / 3), 30)
  fit <- fit_methods(d, list(corr = method_spec("pearson", vars = c("a", "b", "c"))),
                     group_by = "dose")
  items <- matrixCorr:::.mc_view_items(fit, "fit")
  for (item in items) {
    expect_identical(eval(parse(text = item$code), list2env(list(fit = fit))), item$fit)
  }
  expect_match(items[[1L]]$code, "dose = 0.1)", fixed = TRUE)
})

test_that("the server follows the selected specification and group", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  d <- workflow_data()
  workflow <- fit_methods(
    d,
    list(corr = method_spec("pearson", vars = c("a", "b", "c")),
         agree = method_spec("ba", vars = c("a", "b"))),
    group_by = "site"
  )
  shiny::testServer(viewer_app(workflow, data = d), {
    session$setInputs(
      matrix_choice = "corr", group_choice = "site: south", var_choice = c("a", "b", "c"),
      corr_range = c(-1, 1), threshold = 0, use_abs = FALSE, mask_diag = FALSE,
      cluster_mode = "none", show_values = TRUE, sig_filter = "none", palette = "default",
      pairs_search = "", pairs_sort = "abs", pairs_n = 50, pair_row = "a", pair_col = "b"
    )
    expect_identical(current()$key, "corr [site: south]")
    expect_identical(filtered_matrix()$matrix,
                     as.matrix(extract_fit(workflow, "corr", group = list(site = "south")))[1:3, 1:3],
                     ignore_attr = TRUE)
    expect_match(output$view_code, "extract_fit(x, \"corr\"", fixed = TRUE)
    expect_match(output$overview_table, "agree", fixed = TRUE)
    expect_match(output$pair_scatter$src, "^data:image/png")
    expect_identical(nrow(utils::read.csv(output$download_estimates)), 3L)
    expect_match(basename(output$download_matrix), "corr-site-south", fixed = TRUE)

    session$setInputs(matrix_choice = "agree")
    expect_identical(current()$key, "agree [site: south]")
    expect_false(output$mc_has_matrix)
    expect_match(output$estimates_table, "Lower agreement limit", fixed = TRUE)
    expect_match(output$native_plot$src, "^data:image/png")
    expect_match(output$view_code, "plot(obj)", fixed = TRUE)
  })
})

test_that("a failed task shows its error and the others still work", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  # One subject is too few for a repeated-measures correlation.
  d <- data.frame(subject = 1, x = 1:4, y = c(2, 4, 3, 5))
  workflow <- suppressWarnings(fit_methods(
    d, vars = c("x", "y"), design = list(subject = "subject"),
    methods = list(good = "pearson", within = "rmcorr"), on_error = "continue"
  ))
  shiny::testServer(viewer_app(workflow), {
    session$setInputs(matrix_choice = "within")
    expect_true(current()$views[["message"]])
    expect_match(output$item_status$html, "two distinct subjects", fixed = TRUE)
    expect_match(output$overview_failures$html, "within failed.*two distinct subjects")
    session$setInputs(matrix_choice = "good")
    expect_true(current()$views[["heatmap"]])
  })
})

test_that("a repeated-measures matrix brings its pair plot", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  d <- workflow_data()
  within <- rmcorr(d, response = c("a", "b", "c"), subject = "subject", keep_data = TRUE)
  shiny::testServer(viewer_app(within), {
    session$setInputs(pair_x = "a", pair_y = "b", pair_show_legend = FALSE)
    expect_match(output$pair_plot$src, "^data:image/png")
    expect_match(output$pair_meta$html, "Degrees of freedom", fixed = TRUE)
  })
  without <- matrixCorr:::.mc_view_items(
    rmcorr(d, response = c("a", "b", "c"), subject = "subject"))[[1L]]
  expect_false(without$views[["pair_plot"]])
})

test_that("a large result keeps the page small and the download complete", {
  skip_on_cran()
  set.seed(1)
  wide <- matrix(stats::rnorm(30 * 70), 30, 70, dimnames = list(NULL, paste0("v", 1:70)))
  workflow <- fit_methods(wide, list(big = method_spec("pearson")))
  item <- matrixCorr:::.mc_view_items(workflow, "workflow")[["big"]]
  estimates <- matrixCorr:::.mc_view_estimates(workflow, item)
  expect_identical(nrow(estimates), 2415L)
  expect_identical(nrow(matrixCorr:::.mc_view_estimate_table(estimates)), 100L)
})

test_that("the old repeated-measures viewer warns that it is deprecated", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  d <- workflow_data()
  within <- rmcorr(d, response = c("a", "b", "c"), subject = "subject", keep_data = TRUE)
  testthat::local_mocked_bindings(runApp = function(appDir, ...) invisible(appDir), .package = "shiny")
  expect_warning(view_rmcorr_shiny(within), class = "deprecatedWarning")
})

test_that("the app draws every tab of every estimator in one workflow", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  quiet <- function(expr) suppressWarnings(suppressMessages(expr))
  d <- registry_data()
  registry <- matrixCorr:::.mc_workflow_registry()
  datasets <- list()
  specs <- list()
  for (id in names(registry)) {
    case <- registry_call(id, registry[[id]], d)
    args <- registry_arguments(id, get(registry[[id]]$fun, envir = asNamespace("matrixCorr")))
    datasets[[id]] <- case$data
    specs[[id]] <- do.call(method_spec, c(list(id), args,
      list(dataset = id, vars = case$vars, design = case$design)))
  }
  # Then the awkward shapes, in the same call.
  set.seed(3)
  g <- as.data.frame(matrix(stats::rnorm(400), 100, dimnames = list(NULL, c("a", "b", "c", "d"))))
  g$g <- factor(rep(c("x", "y"), 50))
  g$day <- rep(as.Date("2026-01-01") + 0:4, 20)
  bad <- g
  bad$a[bad$g == "y"] <- NA
  wide <- as.data.frame(matrix(stats::rnorm(70 * 30), 30))
  datasets <- c(datasets, list(g = g, bad = bad, wide = wide))
  on <- function(estimator, dataset, ...) method_spec(estimator, dataset = dataset, ...)
  v <- c("a", "b", "c")
  specs <- c(specs, list(
    by_group = on("pearson", "g", vars = v,
                  group_by = list(all = character(0), by_g = "g", by_day = "day")),
    fails = on("ccc", "bad", vars = v, group_by = "g"),
    large = on("pearson", "wide"),
    cross = on("pearson", "g", vars = c("a", "b"), y = c("c", "d")),
    sparse = on("pearson", "g", vars = v, output = "sparse", threshold = 0.05, diag = FALSE),
    edges = on("pearson", "g", vars = v, output = "edge_list", threshold = 0.05, diag = FALSE),
    unbounded = on("hsic", "g", vars = v, normalise = FALSE)
  ))
  workflow <- quiet(fit_methods(datasets, specs, on_error = "continue", seed = 1))

  records <- matrixCorr:::.mc_view_items(workflow, "x")
  # An environment, so that what the server block records reaches the test.
  found <- new.env()
  quiet(shiny::testServer(viewer_app(workflow), {
    for (item in records) {
      group <- if (is.na(item$group)) "All rows" else item$group
      session$setInputs(matrix_choice = item$spec, group_choice = group)
      if (!identical(current()$key, item$key)) found$problems <- c(found$problems, paste(item$key, "not selected"))
      views <- item$views
      # A failed task has no object to extract, and no Code tab.
      env <- list2env(list(x = workflow))
      if (!views[["message"]] && !identical(eval(parse(text = item$code), env), item$fit)) {
        found$problems <- c(found$problems, paste(item$key, "code returns another object"))
      }
      wanted <- c(
        if (views[["heatmap"]]) c("heatmap", "meta", "pairs_table", "dist_summary", "dist_plot"),
        if (views[["estimates"]]) c("estimates_table", "estimates_note"),
        if (views[["pair_plot"]]) c("pair_plot", "pair_meta"),
        if (views[["plot"]]) "native_plot",
        if (views[["message"]]) "item_status" else "view_code"
      )
      if (views[["heatmap"]]) {
        info <- item$info
        session$setInputs(
          var_choice = colnames(info$matrix), corr_range = info$scale$bounds, threshold = 0,
          use_abs = FALSE, mask_diag = FALSE, cluster_mode = "none", cluster_method = "complete",
          show_values = TRUE, sig_filter = "none", sig_alpha = 0.05, palette = "default",
          pairs_search = "", pairs_sort = "abs", pairs_n = 20
        )
      }
      if (views[["pair_plot"]]) {
        vars <- colnames(item$info$matrix)
        session$setInputs(pair_x = vars[[1L]], pair_y = vars[[2L]], pair_show_legend = FALSE)
      }
      for (name in wanted) {
        error <- tryCatch({ output[[name]]; NULL }, error = conditionMessage)
        if (!is.null(error)) found$problems <- c(found$problems, paste(item$key, name, error))
      }
      found$seen <- c(found$seen, item$spec)
    }
    for (name in c("overview_table", "overview_plot")) {
      error <- tryCatch({ output[[name]]; NULL }, error = conditionMessage)
      if (!is.null(error)) found$problems <- c(found$problems, paste(name, error))
    }
  }))
  expect_null(found$problems)
  expect_setequal(found$seen, names(workflow))
})

test_that("another result starts from all its variables unless some were picked", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("shinyWidgets")
  d <- workflow_data()
  workflow <- fit_methods(d, list(
    one = method_spec("pearson", vars = c("a", "b")),
    two = method_spec("pearson", vars = c("a", "b", "c")),
    three = method_spec("spearman", vars = c("c", "a", "b"))
  ))
  sent <- NULL
  testthat::local_mocked_bindings(
    updatePickerInput = function(session, inputId, ..., selected) sent <<- selected,
    .package = "shinyWidgets"
  )
  shiny::testServer(viewer_app(workflow), {
    session$setInputs(matrix_choice = "one", var_choice = c("a", "b"))
    session$setInputs(matrix_choice = "two")
    expect_identical(sent, c("a", "b", "c"))
    session$setInputs(var_choice = c("b", "c"))
    session$setInputs(matrix_choice = "three")
    expect_identical(sent, c("b", "c"))
  })
})

test_that("the overview figure grows with its rows", {
  d <- workflow_data()
  height <- function(vars) {
    fits <- fit_methods(d, c("pearson", "ccc"), vars = vars)
    matrixCorr:::.mc_view_figure_height(plot(fits, type = "estimates"))
  }
  d[letters[4:9]] <- stats::rnorm(60 * 6)
  expect_gt(height(letters[1:9]), height(letters[1:3]) + 400L)
})

test_that("a single result lists the same estimates as in a workflow", {
  skip_on_cran()
  d <- registry_data()
  registry <- matrixCorr:::.mc_workflow_registry()
  for (id in names(registry)) {
    case <- registry_call(id, registry[[id]], d)
    args <- registry_arguments(id, get(registry[[id]]$fun, envir = asNamespace("matrixCorr")))
    spec <- do.call(method_spec, c(list(id), args, list(vars = case$vars, design = case$design)))
    fits <- suppressWarnings(suppressMessages(fit_methods(case$data, stats::setNames(list(spec), id), seed = 1)))
    shown <- function(x) {
      item <- matrixCorr:::.mc_view_items(x)[[1L]]
      matrixCorr:::.mc_view_estimate_table(matrixCorr:::.mc_view_estimates(x, item))
    }
    alone <- shown(fits[[id]])
    expect_true("Estimate" %in% names(alone), info = id)
    expect_equal(alone$Estimate, shown(fits)$Estimate, info = id)
    expect_false(anyDuplicated(alone[setdiff(names(alone), c("Estimate", "Lower", "Upper"))]) > 0L, info = id)
  }
})

test_that("a grouped fit on its own plots only the rows of the selected group", {
  d <- workflow_data()
  grouped <- fit_methods(d, "pearson", vars = c("a", "b"), group_by = "site")$pearson
  received <- NULL
  local_mocked_bindings(.mc_pair_scatter = function(data, ...) {
    received <<- data
    graphics::plot.new()
  })
  app <- viewer_app(grouped, data = d)
  shiny::testServer(app, {
    session$setInputs(group_choice = "site: south", var_choice = c("a", "b"),
                      pair_row = "a", pair_col = "b")
    try(output$pair_scatter, silent = TRUE)
  })
  expect_identical(unique(received$site), "south")
  expect_identical(nrow(received), 30L)

  # A scheme without groups uses every row.
  both <- fit_methods(d, "pearson", vars = c("a", "b"),
                      group_by = list(site = "site", all = character(0)))$pearson
  rows <- vapply(matrixCorr:::.mc_view_items(both), function(item) {
    nrow(matrixCorr:::.mc_view_data(d, item$source))
  }, integer(1))
  expect_identical(unname(rows), c(30L, 30L, 60L))
})

test_that("one data frame is not matched to a result from several datasets", {
  d <- workflow_data()
  parts <- list(first = d[1:30, ], second = d[31:50, ])
  fits <- fit_methods(parts, list(x = method_spec("pearson", dataset = "first"),
                                  y = method_spec("pearson", dataset = "second")),
                      vars = c("a", "b"))
  items <- matrixCorr:::.mc_view_items(fits)
  expect_null(matrixCorr:::.mc_view_data(parts$second, items$x$source))
  expect_identical(nrow(matrixCorr:::.mc_view_data(parts, items$y$source)), 20L)
})

test_that("every row of an estimate table can be identified", {
  shown <- function(x) {
    item <- matrixCorr:::.mc_view_items(x)[[1L]]
    suppressWarnings(matrixCorr:::.mc_view_estimate_table(matrixCorr:::.mc_view_estimates(x, item)))
  }
  labelled <- function(tbl) {
    keys <- tbl[setdiff(names(tbl), c("Estimate", "Lower", "Upper", "Test statistic",
                                      "P-value", "N", "Observations"))]
    expect_gt(ncol(keys), 0L)
    expect_identical(anyDuplicated(keys), 0L)
  }
  d <- workflow_data()

  overall <- shown(icc(d[c("a", "b", "c")], scope = "overall", ci = TRUE))
  labelled(overall)
  expect_identical(overall$Statistic[1:3], c("ICC1", "ICC2", "ICC3"))
  expect_type(overall$`Test statistic`, "double")

  parts <- data.frame(age = seq(1, 60, length.out = 120), line = rep(c("p", "q"), 60))
  set.seed(1)
  parts$pass <- stats::rbinom(120, 1, stats::plogis(2 - 0.04 * parts$age))
  curve <- shown(prob_agree(parts, response = "pass", predictor = "age", group = "line", delta = 0.1))
  labelled(curve)
  expect_true(all(c("Group 1", "Group 2", "age") %in% names(curve)))

  panel <- expand.grid(id = 1:20, visit = 1:3, method = c("r", "d"))
  panel$value <- stats::rnorm(20)[panel$id] + stats::rnorm(120, sd = 0.4)
  panel <- panel[!(panel$id <= 8 & panel$visit == 1 & panel$method == "d"), ]
  averages <- suppressWarnings(agreement_rm_avg(panel, "value", "id", "method", "visit",
                                                schedule = c("available", "matched"),
                                                vc_select = "none"))
  labelled(shown(averages))

  by_site <- suppressMessages(cluster_ci(d, "subject", function(rows) {
    fit_methods(rows, "pearson", vars = c("a", "b"), group_by = "site")
  }))
  labelled(shown(by_site))
})

test_that("results with the same label can each be selected", {
  d <- workflow_data()
  first <- pearson_corr(d[c("a", "b")])
  second <- pearson_corr(d[c("a", "c")])
  x <- list("a b" = first, a = list(b = second))
  items <- matrixCorr:::.mc_view_items(x, "x")
  expect_identical(anyDuplicated(vapply(items, `[[`, "", "spec")), 0L)
  expect_identical(items[[2L]]$fit, second)
})

test_that("the deprecated viewer gives code that finds an unnamed result", {
  d <- workflow_data()
  fit <- rmcorr(d, c("a", "b", "c"), "subject", keep_data = TRUE)
  x <- list(fit, fit)
  seen <- NULL
  local_mocked_bindings(.mc_run_viewer = function(x, ...) seen <<- x)
  suppressWarnings(view_rmcorr_shiny(x))
  expect_identical(seen, x)
})
