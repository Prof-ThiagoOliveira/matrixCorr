#' Interactive Shiny viewer for matrixCorr objects
#'
#' Launches an interactive Shiny gadget that displays correlation heatmaps with
#' filtering, clustering, and hover inspection. The viewer accepts any
#' matrixCorr result held as a square matrix (for example the outputs from
#' [pearson_corr()], [spearman_rho()], [kendall_tau()], [bicor()],
#' [pbcor()], [wincor()], [skipped_corr()], [pcorr()], [dcor()], [bcdcor()],
#' [hsic()], [xi_corr()], [ccc()], [cohen_kappa()], [gwet_ac()] or
#' [shrinkage_corr()]), a plain
#' matrix, or a named list of such objects. When a list is supplied the gadget
#' offers a picker to switch between results, and elements it cannot display
#' are named in a warning.
#' @param x A correlation result, a numeric matrix, or a named list of those
#'   objects. Each element must be square with matching row/column names.
#' @param title Optional single character string shown at the top of the app
#'   and in the browser tab.
#' @param default_max_vars Whole number of at least 2, or `Inf`; maximum
#'   number of variables pre-selected when the app opens. Defaults to 40 so very
#'   wide matrices start collapsed.
#' @param data Optional data frame or matrix holding the raw variables, with
#'   columns named like the variables of the result. When supplied, clicking a
#'   heatmap cell also shows the scatterplot of that pair.
#' @return Invisibly returns `NULL`; the function is called for its side
#'   effect of launching a Shiny gadget.
#' @details This helper lives in `Suggests`; it requires the `shiny` and
#'   `shinyWidgets` packages at runtime and will optionally convert the plot to
#'   an interactive widget when `plotly` is installed.
#'
#'   \strong{Scale of each estimand.} The colour scale, legend, hover text,
#'   sliders and summaries follow the estimand recorded on the result, not the
#'   signs of the values. Signed coefficients (Pearson, Spearman, Kendall,
#'   robust and partial correlations, CCC, kappa, AC1, ICC, latent
#'   correlations) use a diverging scale on \eqn{[-1, 1]}. Dependence measures
#'   without a direction (distance correlation, normalised HSIC, Lancaster,
#'   Chatterjee's xi) use a one sided scale; their estimates can fall slightly
#'   below 0 through sampling variation around independence, and the scale
#'   then starts at the smallest value. Estimands without a fixed range, such as
#'   [hsic()] with `normalise = FALSE`, take the colour scale and the slider
#'   ranges from the observed values, and clustering is not offered for them. A
#'   plain matrix is read as a correlation when its values lie in
#'   \eqn{[-1, 1]}, and otherwise on the scale of its values.
#'
#'   \strong{Asymmetric results.} When the result records that it is not
#'   symmetric, as for [xi_corr()], the summaries and the pairs table use every
#'   directed pair, the hover text gives the direction, and clustering uses the
#'   larger of the two directed values for each pair.
#'
#'   \strong{Uncertainty.} When the result stores confidence intervals,
#'   p-values or pairwise sample sizes, the interactive heatmap shows them on
#'   hover and the pairs table download includes them. They are pointwise and
#'   are not adjusted for the selection made by the display filters.
#'
#'   \strong{Display filters.} The threshold slider and diagonal masking hide
#'   entries for viewing. They are not estimator level hard thresholding.
#'   When a threshold applies, either stored on a sparse or edge list result or
#'   set in the viewer, the summaries describe only the pairs at or above it,
#'   so their centre and spread are pushed away from zero. Clustering treats a
#'   pair without a value as no association (0). Complete, average and single
#'   linkage are offered. The structural positive semidefiniteness
#'   classification stored on the result is shown under Matrix properties;
#'   objects without that metadata are described as unknown, and the masked
#'   display is not described as a verified positive semidefinite matrix.
#'
#'   \strong{Exploring pairs.} The Pairs tab lists the displayed pairs with
#'   their stored uncertainty, can be searched by variable name, and sorts by
#'   the size of the estimate, the width of the interval or the p-value.
#'   Clicking a heatmap cell shows the details of that pair.
#'
#'   \strong{Significance filters.} When intervals are stored, the heatmap can
#'   show only the pairs whose interval excludes 0; these intervals are
#'   pointwise. When p-values are stored, it can show only the pairs whose
#'   Benjamini and Hochberg adjusted p-value is at most a chosen level. The
#'   adjustment covers every pair of the result that has a p-value, whatever
#'   the display shows, and it is not offered for a result that stores only
#'   pairs selected by a threshold, because the adjustment would then ignore
#'   the pairs that were not kept.
#'
#'   \strong{Comparing results.} With a list of results, the Compare tab shows
#'   the difference between the selected result and another one on the
#'   displayed variables they share, as a heatmap, a scatterplot of the two
#'   estimates and a table of the largest differences. Only results on the
#'   same kind of scale are compared.
#'
#'   \strong{Reproducibility and export.} The Code tab gives R code that
#'   rebuilds the displayed matrix from the object passed to the viewer. The
#'   displayed matrix, the pairs table, the heatmap (PNG or PDF), the variable
#'   order and the clustering dendrogram can be downloaded. A colour blind safe
#'   palette is available.
#'
#' @importFrom rlang .data
#' @examples
#' if (interactive()) {
#'   data <- mtcars
#'   results <- list(
#'     Pearson = pearson_corr(data),
#'     Spearman = spearman_rho(data),
#'     Kendall = kendall_tau(data)
#'   )
#'   view_corr_shiny(results)
#' }
#'
#' @export
view_corr_shiny <- function(x, title = NULL, default_max_vars = 40L, data = NULL) {
  if (missing(x)) {
    abort_bad_arg("x", message = "must be supplied (correlation result or list).")
  }
  obj_expr <- .mc_object_label(substitute(x))

  if (!requireNamespace("shiny", quietly = TRUE)) {
    .mc_abort("Package {.pkg shiny} is required for {.fn view_corr_shiny}.")
  }
  if (!requireNamespace("shinyWidgets", quietly = TRUE)) {
    .mc_abort("Package {.pkg shinyWidgets} is required for {.fn view_corr_shiny}.")
  }

  default_max_vars <- .mc_check_max_vars(default_max_vars)
  app_title <- .mc_check_title(title, "matrixCorr correlation viewer")
  prepared <- .mc_prepare_corr_inputs(x)
  if (length(prepared) == 0L) {
    .mc_abort("{.fn view_corr_shiny} did not find a usable correlation matrix.")
  }
  data <- .mc_viewer_data(data, prepared)
  is_list <- !identical(names(prepared), "default")
  plotly_source <- "matrixcorr-heatmap"
  use_plotly <- .mc_has_namespace("plotly")
  logo_src <- .mc_register_logo_resource(.mc_logo_path())

  plot_widget <- if (use_plotly) {
    .mc_plotly_fn("plotlyOutput")("heatmap", height = "650px")
  } else {
    shiny::plotOutput("heatmap", click = "heatmap_click", height = "650px")
  }
  first <- prepared[[1L]]

  ui <- shiny::fluidPage(
    title = app_title,
    .mc_viewer_head(),
    shiny::div(
      class = "mc-app-shell",
      .mc_viewer_header(
        title = app_title,
        subtitle = "Explore matrix-style correlation outputs with searchable subsetting, responsive heatmaps, and focused visual inspection.",
        logo_src = logo_src,
        badges = list(
          .mc_header_badge("Correlation Viewer", tone = "neutral"),
          .mc_header_badge(
            if (use_plotly) "Interactive heatmap" else "Static heatmap",
            tone = if (use_plotly) "accent" else "neutral"
          )
        )
      ),
      shiny::sidebarLayout(
        shiny::sidebarPanel(
          width = 4,
          .mc_control_section(
            title = "Data",
            .mc_hide_if(!is_list, shinyWidgets::pickerInput(
              inputId = "matrix_choice",
              label = "Correlation object",
              choices = names(prepared),
              selected = names(prepared)[[1L]],
              multiple = FALSE,
              options = list(`live-search` = TRUE)
            )),
            shinyWidgets::pickerInput(
              inputId = "var_choice",
              label = "Variables (select to subset)",
              choices = colnames(first$matrix),
              selected = .mc_default_vars(first$matrix, default_max_vars),
              multiple = TRUE,
              options = list(`live-search` = TRUE, `actions-box` = TRUE)
            )
          ),
          .mc_display_controls(first),
          .mc_control_section(
            title = "Actions",
            .mc_action_buttons()
          )
        ),
        shiny::mainPanel(
          width = 8,
          shiny::div(
            class = "mc-tabset-shell",
            shiny::tabsetPanel(
              id = "corr_view",
              shiny::tabPanel(
                title = "Heatmap",
                shiny::div(
                  class = "mc-card mc-main-card",
                  .mc_card_header(
                    title = "Heatmap",
                    subtitle = "Filter, cluster, and inspect the currently displayed matrix. Click a cell for the details of that pair."
                  ),
                  plot_widget,
                  shiny::uiOutput("status_alerts")
                ),
                shiny::div(
                  class = "mc-card mc-meta-card",
                  .mc_card_header(
                    title = "Selected pair",
                    subtitle = "Click a heatmap cell or choose the two variables."
                  ),
                  .mc_pair_selectors(colnames(first$matrix)),
                  shiny::uiOutput("pair_detail"),
                  if (!is.null(data)) shiny::plotOutput("pair_scatter", height = "380px")
                ),
                shiny::div(
                  class = "mc-card mc-meta-card",
                  .mc_card_header(
                    title = "Summary",
                    subtitle = "Current object and display state."
                  ),
                  shiny::uiOutput("meta"),
                  shiny::uiOutput("matrix_properties")
                )
              ),
              .mc_pairs_tab(first),
              .mc_distribution_tab(),
              if (is_list) .mc_compare_tab(prepared),
              .mc_code_tab()
            )
          )
        )
      )
    )
  )

  server <- function(input, output, session) {
    current_matrix <- shiny::reactive({
      prepared[[input$matrix_choice %||% names(prepared)[[1L]]]]
    })
    .mc_abs_flag_output(output, current_matrix)

    # Switching result keeps the variable subset when at least two of its
    # variables are present; the reset button restores every default.
    shiny::observeEvent(input$matrix_choice, {
      info <- current_matrix()
      .mc_viewer_reset_controls(session, info, default_max_vars, use_plotly,
                                keep_vars = shiny::isolate(input$var_choice))
      .mc_viewer_update_choices(session, info, prepared, input$matrix_choice)
      .mc_update_pair_selectors(session, colnames(info$matrix))
    }, ignoreNULL = FALSE)

    shiny::observeEvent(input$reset_controls, {
      info <- current_matrix()
      .mc_viewer_reset_controls(session, info, default_max_vars, use_plotly, full = TRUE)
      .mc_viewer_update_choices(session, info, prepared, input$matrix_choice)
      .mc_update_pair_selectors(session, colnames(info$matrix))
    })

    shiny::observeEvent(input$use_abs, {
      .mc_viewer_update_sliders(session, current_matrix(), isTRUE(input$use_abs),
                                range_value = input$corr_range,
                                threshold_value = input$threshold,
                                remap = TRUE)
    }, ignoreInit = TRUE)

    filtered_matrix <- shiny::reactive({
      .mc_viewer_filter(current_matrix(), input, use_plotly = use_plotly)
    })

    output$meta <- shiny::renderUI({
      .mc_meta_grid(.mc_viewer_meta_items(filtered_matrix()))
    })

    output$matrix_properties <- shiny::renderUI({
      .mc_matrix_properties(current_matrix())
    })

    output$status_alerts <- shiny::renderUI({
      .mc_status_notices(filtered_matrix()$status_messages)
    })

    .mc_viewer_downloads(output, input, filtered_matrix,
                         default_name = if (is.na(obj_expr)) "matrixCorr" else obj_expr)
    .mc_viewer_pairs_outputs(output, input, filtered_matrix)
    if (is_list) .mc_viewer_compare_outputs(output, input, filtered_matrix, prepared)
    .mc_viewer_code_output(output, input, filtered_matrix, obj_expr, is_list)

    # A new click (not a change of the other controls) selects the pair. The
    # click gives the column first and the row second.
    click_event <- .mc_click_event(input, use_plotly, plotly_source)
    shiny::observeEvent(click_event(), {
      pair <- .mc_click_pair(click_event(), shiny::isolate(filtered_matrix()), use_plotly)
      if (!is.null(pair)) {
        shiny::updateSelectInput(session, "pair_row", selected = pair[[2L]])
        shiny::updateSelectInput(session, "pair_col", selected = pair[[1L]])
      }
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$var_choice, {
      vars <- intersect(input$var_choice, colnames(current_matrix()$matrix))
      if (length(vars) >= 2L) {
        .mc_update_pair_selectors(session, vars, shiny::isolate(input$pair_row),
                                  shiny::isolate(input$pair_col))
      }
    }, ignoreInit = TRUE)

    selected_pair <- shiny::reactive({
      vars <- intersect(input$var_choice %||% character(), colnames(current_matrix()$matrix))
      .mc_selected_pair(input$pair_row, input$pair_col, vars)
    })

    output$pair_detail <- shiny::renderUI({
      pair <- selected_pair()
      if (is.null(pair)) {
        return(shiny::tags$p(class = "mc-card-subtitle", "Click a heatmap cell or choose two different variables."))
      }
      .mc_meta_grid(.mc_pair_detail_items(current_matrix(), pair[["row"]], pair[["col"]]))
    })

    if (!is.null(data)) {
      output$pair_scatter <- shiny::renderPlot({
        pair <- selected_pair()
        shiny::validate(shiny::need(!is.null(pair), "Click a heatmap cell to plot the pair."))
        shiny::validate(shiny::need(
          all(pair %in% names(data)),
          "The data supplied have no columns for this pair."
        ))
        .mc_pair_scatter(data, pair[["row"]], pair[["col"]], current_matrix())
      }, alt = "Scatterplot of the raw data for the selected pair")
    }

    output$heatmap <- .mc_viewer_render_heatmap(filtered_matrix, input, use_plotly, plotly_source)
    .mc_viewer_distribution_outputs(output, input, filtered_matrix)
  }

  shiny::runApp(shiny::shinyApp(ui = ui, server = server))
  invisible(NULL)
}

# ---- Shared viewer building blocks -------------------------------------------

# A single whole number of at least 2, or Inf, for `default_max_vars`.
.mc_check_max_vars <- function(x) {
  ok <- is.numeric(x) && length(x) == 1L && !is.na(x) && x >= 2 &&
    (is.infinite(x) || x == round(x))
  if (!ok) {
    abort_bad_arg("default_max_vars",
                  message = "must be a single whole number of at least 2, or Inf.")
  }
  x
}

# A single non-empty title, or the default when NULL.
.mc_check_title <- function(title, default) {
  if (is.null(title)) return(default)
  if (!(is.character(title) && length(title) == 1L && !is.na(title) && nzchar(trimws(title)))) {
    abort_bad_arg("title", message = "must be NULL or a single non-empty character string.")
  }
  title
}

# Keeps an input in the page but hides it, for controls that a single result
# does not need.
.mc_hide_if <- function(hide, tag) {
  if (isTRUE(hide)) shiny::div(style = "display: none;", tag) else tag
}

# Row and column choosers for the selected pair, and their updates.
.mc_pair_selectors <- function(vars) {
  choices <- c("Choose a variable" = "", vars)
  shiny::fluidRow(
    shiny::column(6, shiny::selectInput("pair_row", "Row variable", choices = choices, selected = "")),
    shiny::column(6, shiny::selectInput("pair_col", "Column variable", choices = choices, selected = ""))
  )
}

# Offers the displayed variables, keeping a chosen variable that is still
# among them.
.mc_update_pair_selectors <- function(session, vars, row = "", col = "") {
  choices <- c("Choose a variable" = "", vars)
  keep <- function(v) if (length(v) == 1L && v %in% vars) v else ""
  shiny::updateSelectInput(session, "pair_row", choices = choices, selected = keep(row))
  shiny::updateSelectInput(session, "pair_col", choices = choices, selected = keep(col))
}

# The chosen pair as c(row, col), or NULL unless two different variables of
# the result are chosen.
.mc_selected_pair <- function(row, col, vars) {
  if (!(is.character(row) && is.character(col) && length(row) == 1L && length(col) == 1L)) {
    return(NULL)
  }
  if (!(row %in% vars && col %in% vars) || identical(row, col)) return(NULL)
  c(row = row, col = col)
}

# Hidden output that tells the page whether "Use absolute values" applies:
# it does not for estimands without direction.
.mc_abs_flag_output <- function(output, info) {
  output$mc_abs_available <- function(...) !identical(info()$scale$type, "unsigned")
  shiny::outputOptions(output, "mc_abs_available", suspendWhenHidden = FALSE)
}

# The raw click event, which changes only when the user clicks.
.mc_click_event <- function(input, use_plotly, plotly_source = NULL) {
  if (use_plotly) {
    shiny::reactive(.mc_plotly_fn("event_data")("plotly_click", source = plotly_source))
  } else {
    shiny::reactive(input$heatmap_click)
  }
}

# The clicked cell as c(column, row) of the displayed matrix, or NULL for a
# click outside the cells or on the diagonal.
.mc_click_pair <- function(event, res, use_plotly) {
  pair <- if (use_plotly) {
    .mc_plotly_click_pair(event, vars = colnames(res$matrix))
  } else {
    .mc_static_click_pair(.mc_heatmap_df(res$matrix), event)
  }
  if (length(pair) != 2L || identical(pair[[1L]], pair[[2L]])) return(NULL)
  pair
}

# Maps a range between the signed and absolute scales. A range covering the
# whole scale stays whole; a signed range becomes the range of its absolute
# values; leaving absolute values restores the whole signed scale.
.mc_map_range <- function(value, scale, use_abs) {
  new_bounds <- .mc_scale_bounds(scale, use_abs)
  old_bounds <- .mc_scale_bounds(scale, !use_abs)
  if (is.null(value) || length(value) != 2L || any(!is.finite(value))) return(new_bounds)
  value <- sort(value)
  whole <- all(abs(value - old_bounds) <= 1e-8)
  if (whole || !isTRUE(use_abs)) return(new_bounds)
  lo <- if (value[[1L]] <= 0 && value[[2L]] >= 0) 0 else min(abs(value))
  c(lo, max(abs(value)))
}

# p-values formatted the same way everywhere.
.mc_format_p <- function(x) {
  out <- rep("", length(x))
  ok <- is.finite(x)
  out[ok] <- vapply(x[ok], format.pval, character(1), digits = 3, eps = 1e-16)
  out
}

# Black or white cell labels, whichever contrasts with the fill colour.
.mc_label_colours <- function(values, colours, limits) {
  ramp <- grDevices::colorRamp(colours)
  t <- (values - limits[[1L]]) / diff(limits)
  t <- pmin(pmax(t, 0), 1)
  out <- rep("black", length(values))
  ok <- is.finite(t)
  if (any(ok)) {
    rgb <- ramp(t[ok]) / 255
    lin <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
    lum <- 0.2126 * lin[, 1L] + 0.7152 * lin[, 2L] + 0.0722 * lin[, 3L]
    out[ok] <- ifelse(lum < 0.18, "white", "black")
  }
  out
}

.mc_display_controls <- function(info, cell_label = "Show cell labels") {
  scale <- info$scale
  .mc_control_section(
    title = "Display",
    shiny::sliderInput(
      inputId = "threshold",
      label = .mc_threshold_label(scale, FALSE),
      min = 0,
      max = .mc_threshold_max(scale, FALSE),
      step = .mc_slider_step(scale, FALSE),
      value = 0
    ),
    shiny::sliderInput(
      inputId = "corr_range",
      label = .mc_range_label(scale, FALSE),
      min = scale$bounds[[1L]],
      max = scale$bounds[[2L]],
      step = .mc_slider_step(scale, FALSE),
      value = scale$bounds
    ),
    shiny::conditionalPanel(
      condition = "output.mc_abs_available",
      shiny::checkboxInput("use_abs", "Use absolute values", value = FALSE)
    ),
    shiny::checkboxInput("mask_diag", "Hide diagonal", value = !isTRUE(info$unit_diag)),
    shiny::selectInput(
      inputId = "sig_filter",
      label = "Significance filter",
      choices = .mc_significance_choices(info),
      selected = "none"
    ),
    shiny::conditionalPanel(
      condition = "input.sig_filter === 'bh'",
      shiny::numericInput("sig_alpha", "Adjusted p-value at most", value = 0.05, min = 0, max = 1, step = 0.01)
    ),
    shiny::selectInput(
      inputId = "palette",
      label = "Colour palette",
      choices = c("Red and blue" = "default", "Colour blind safe" = "cvd"),
      selected = "default"
    ),
    shiny::selectInput(
      inputId = "cluster_mode",
      label = "Cluster variables",
      choices = .mc_cluster_choices(scale),
      selected = "none"
    ),
    shiny::conditionalPanel(
      condition = "input.cluster_mode !== 'none'",
      shiny::selectInput(
        inputId = "cluster_method",
        label = "Linkage method",
        choices = c("Complete" = "complete", "Average" = "average", "Single" = "single"),
        selected = "complete"
      )
    ),
    shiny::checkboxInput("show_values", cell_label, value = TRUE)
  )
}

.mc_action_buttons <- function() {
  shiny::div(
    class = "mc-viewer-controls",
    shiny::actionButton("reset_controls", "Reset controls"),
    shiny::downloadButton("download_matrix", "Displayed matrix (CSV)"),
    shiny::downloadButton("download_pairs", "Displayed pairs (CSV)"),
    shiny::downloadButton("download_plot", "Heatmap (PNG)"),
    shiny::downloadButton("download_plot_pdf", "Heatmap (PDF)"),
    shiny::downloadButton("download_order", "Variable order (CSV)"),
    shiny::downloadButton("download_dendrogram", "Dendrogram (PNG)")
  )
}

.mc_distribution_tab <- function() {
  shiny::tabPanel(
    title = "Distribution",
    shiny::fluidRow(
      shiny::column(
        width = 7,
        shiny::div(
          class = "mc-card mc-main-card",
          .mc_card_header(
            title = "Coefficient distribution",
            subtitle = "Displayed off-diagonal values: unique pairs, or every directed pair for an asymmetric result."
          ),
          shiny::plotOutput("dist_plot", height = "430px"),
          shiny::uiOutput("dist_note")
        )
      ),
      shiny::column(
        width = 5,
        shiny::div(
          class = "mc-card mc-meta-card",
          .mc_card_header(
            title = "Summary table",
            subtitle = "Computed from the displayed values. The SD is the spread across pairs, not a standard error."
          ),
          shiny::tableOutput("dist_summary")
        )
      )
    )
  )
}

.mc_cluster_choices <- function(scale) {
  switch(scale$type,
    signed = c(
      "None" = "none",
      "Absolute value (1 - |v|)" = "abs",
      "Signed value ((1 - v) / 2)" = "signed"
    ),
    unsigned = c("None" = "none", "Dependence (1 - v)" = "abs"),
    c("None" = "none")
  )
}

.mc_scale_bounds <- function(scale, use_abs = FALSE) {
  b <- scale$bounds
  if (isTRUE(use_abs)) c(0, max(abs(b))) else b
}

.mc_threshold_max <- function(scale, use_abs = FALSE) {
  max(abs(.mc_scale_bounds(scale, use_abs)))
}

.mc_slider_step <- function(scale, use_abs = FALSE) {
  span <- diff(.mc_scale_bounds(scale, use_abs))
  if (identical(scale$type, "unbounded") && is.finite(span) && span > 0) {
    signif(span / 50, 2)
  } else {
    0.05
  }
}

.mc_threshold_label <- function(scale, use_abs = FALSE) {
  sprintf("Hide cells with |%s| below", scale$symbol)
}

.mc_range_label <- function(scale, use_abs = FALSE) {
  sym <- if (isTRUE(use_abs)) sprintf("|%s|", scale$symbol) else scale$symbol
  sprintf("Keep variables with at least one %s in range", sym)
}

.mc_viewer_update_sliders <- function(session, info, use_abs,
                                      range_value = NULL, threshold_value = 0,
                                      remap = FALSE) {
  scale <- info$scale
  bounds <- .mc_scale_bounds(scale, use_abs)
  if (isTRUE(remap)) range_value <- .mc_map_range(range_value, scale, use_abs)
  thr_max <- .mc_threshold_max(scale, use_abs)
  shiny::updateSliderInput(
    session, "threshold",
    label = .mc_threshold_label(scale, use_abs),
    min = 0, max = thr_max, step = .mc_slider_step(scale, use_abs),
    value = min(threshold_value %||% 0, thr_max)
  )
  .mc_update_corr_range_slider(
    session = session, input_id = "corr_range", use_abs = use_abs,
    value = range_value %||% bounds, bounds = bounds,
    label = .mc_range_label(scale, use_abs), step = .mc_slider_step(scale, use_abs)
  )
}

.mc_viewer_reset_controls <- function(session, info, default_max_vars, use_plotly,
                                      keep_vars = NULL, full = FALSE) {
  selected <- intersect(keep_vars %||% character(), colnames(info$matrix))
  if (length(selected) < 2L) selected <- .mc_default_vars(info$matrix, default_max_vars)
  shinyWidgets::updatePickerInput(
    session,
    inputId = "var_choice",
    choices = colnames(info$matrix),
    selected = selected
  )
  shiny::updateCheckboxInput(session, "use_abs", value = FALSE)
  .mc_viewer_update_sliders(session, info, FALSE,
                            range_value = .mc_scale_bounds(info$scale), threshold_value = 0)
  shiny::updateCheckboxInput(session, "mask_diag", value = !isTRUE(info$unit_diag))
  shiny::updateSelectInput(session, "cluster_mode",
                           choices = .mc_cluster_choices(info$scale), selected = "none")
  shiny::updateSelectInput(session, "cluster_method", selected = "complete")
  shiny::updateCheckboxInput(
    session, "show_values",
    value = length(selected)^2 <= .mc_heatmap_label_limit(use_plotly = use_plotly)
  )
  if (isTRUE(full)) {
    shiny::updateSelectInput(session, "palette", selected = "default")
    shiny::updateNumericInput(session, "sig_alpha", value = 0.05)
    shiny::updateTextInput(session, "pairs_search", value = "")
    shiny::updateNumericInput(session, "pairs_n", value = 50)
    shiny::updateCheckboxInput(session, "pair_show_legend", value = FALSE)
  }
}

# Filters, clusters and masks the selected matrix for display. `input` is the
# Shiny input object or a list with the same fields.
.mc_viewer_filter <- function(info, input, use_plotly = FALSE) {
  scale <- info$scale
  use_abs <- isTRUE(input$use_abs)
  vars <- intersect(input$var_choice %||% character(), colnames(info$matrix))
  shiny::validate(shiny::need(length(vars) >= 2L, "Select at least two variables."))
  M <- info$matrix[vars, vars, drop = FALSE]
  range_filter <- .mc_filter_matrix_by_range(
    mat = M,
    corr_range = input$corr_range,
    use_abs = use_abs,
    bounds = .mc_scale_bounds(scale, use_abs),
    symmetric = isTRUE(info$symmetric)
  )
  M <- range_filter$matrix
  shiny::validate(shiny::need(
    ncol(M) >= 2L,
    "The range filter left fewer than two variables. Widen the range or select more variables."
  ))
  diag_map <- diag(M)
  names(diag_map) <- colnames(M)
  status_messages <- range_filter$message
  hc <- NULL
  cluster_mode <- input$cluster_mode %||% "none"
  if (!identical(cluster_mode, "none")) {
    if (identical(scale$type, "unbounded")) {
      status_messages <- c(
        status_messages,
        "Clustering is not available for an estimand without a fixed range, because 1 - value is not a dissimilarity on its scale."
      )
    } else if (nrow(M) < 3L) {
      status_messages <- c(status_messages, "Clustering requires at least three variables.")
    } else {
      res <- .mc_reorder_matrix(
        M,
        mode = if (identical(scale$type, "unsigned")) "abs" else cluster_mode,
        method = input$cluster_method %||% "complete",
        symmetric = isTRUE(info$symmetric)
      )
      M <- res$matrix
      hc <- res$hc
      diag_map <- diag_map[colnames(M)]
      status_messages <- c(status_messages, res$message)
    }
  }
  sig <- .mc_significance_mask(M, info, mode = input$sig_filter, alpha = input$sig_alpha)
  M[sig$hide] <- NA_real_
  status_messages <- c(status_messages, sig$message)
  thr <- input$threshold %||% 0
  if (thr > 0) {
    M[abs(M) < thr] <- NA_real_
  }
  if (isTRUE(input$mask_diag)) {
    diag(M) <- NA_real_
  } else {
    diag(M) <- diag_map[colnames(M)]
  }
  off <- M[row(M) != col(M)]
  if (identical(scale$type, "unsigned") && !use_abs && any(off < 0, na.rm = TRUE)) {
    status_messages <- c(
      status_messages,
      sprintf(
        "Values of %s below 0 are sampling variation around independence. This estimand has no direction.",
        scale$symbol
      )
    )
  }
  if (isTRUE(thr > 0) || any(sig$hide)) {
    status_messages <- c(
      status_messages,
      "Some pairs are hidden, so the displayed matrix is not the complete result."
    )
  }
  if (isTRUE(input$show_values) && prod(dim(M)) > .mc_heatmap_label_limit(use_plotly = use_plotly)) {
    status_messages <- c(
      status_messages,
      "Cell labels are hidden automatically for larger heatmaps to keep the viewer responsive."
    )
  }
  list(
    matrix = M,
    meta = info,
    use_abs = use_abs,
    hidden = sig$hide,
    hc = hc,
    display_threshold = thr,
    mask_diag = isTRUE(input$mask_diag),
    palette = input$palette %||% "default",
    selection_threshold = max(thr, info$stored_threshold %||% 0),
    status_messages = status_messages[!is.na(status_messages) & nzchar(status_messages)]
  )
}

.mc_viewer_meta_items <- function(res, extra = NULL) {
  info <- res$meta
  dims <- dim(res$matrix)
  items <- c(
    "Result" = info$label,
    "Estimand" = sprintf("%s (%s)", info$scale$name, info$scale$symbol),
    "Scale" = .mc_scale_description(info$scale),
    "Displayed variables" = sprintf("%d of %d", dims[[1L]], ncol(info$matrix))
  )
  if (!isTRUE(info$symmetric)) {
    items <- c(items, "Symmetry" = "Asymmetric, cell [row, column] is directed row \u2192 column")
  }
  if (isTRUE((info$stored_threshold %||% 0) > 0)) {
    stored <- sprintf("|%s| at least %s", info$scale$symbol, format(signif(info$stored_threshold, 3)))
    if (!is.null(info$selection_rule)) stored <- sprintf("%s (%s)", stored, info$selection_rule)
    items <- c(items, "Stored selection" = stored)
  }
  if (!is.null(info$inference$lwr)) {
    items <- c(items, "Confidence level" = format(signif(info$inference$conf_level, 3)))
  }
  if (!is.null(info$inference$p_method)) {
    items <- c(items, "P-values from" = info$inference$p_method)
  }
  c(items, extra)
}

.mc_scale_description <- function(scale) {
  b <- vapply(scale$bounds, function(v) format(signif(v, 3), trim = TRUE), character(1))
  switch(scale$type,
    signed = sprintf("[%s, %s], signed", b[[1L]], b[[2L]]),
    unsigned = sprintf("[%s, %s], no direction", b[[1L]], b[[2L]]),
    sprintf("No fixed range; observed [%s, %s]", b[[1L]], b[[2L]])
  )
}

.mc_matrix_properties <- function(info) {
  shiny::tags$details(
    class = "mc-details",
    shiny::tags$summary("Matrix properties"),
    shiny::tags$p(.mc_psd_viewer_notice(info$psd_status, info$psd_reason))
  )
}

.mc_viewer_heatmap_plot <- function(res, input, use_plotly, plotly_source = NULL) {
  hover <- if (use_plotly) .mc_hover_text(res$matrix, res$meta, use_abs = res$use_abs) else NULL
  .mc_build_heatmap(
    mat = res$matrix,
    signed = identical(res$meta$scale$type, "signed"),
    show_values = isTRUE(input$show_values),
    use_abs = res$use_abs,
    use_plotly = use_plotly,
    plotly_source = plotly_source,
    scale = res$meta$scale,
    hover = hover,
    palette = res$palette %||% "default"
  )
}

.mc_viewer_render_heatmap <- function(filtered, input, use_plotly, plotly_source = NULL) {
  if (use_plotly) {
    .mc_plotly_fn("renderPlotly")({
      .mc_viewer_heatmap_plot(filtered(), input, TRUE, plotly_source)
    })
  } else {
    shiny::renderPlot({
      .mc_viewer_heatmap_plot(filtered(), input, FALSE)
    }, alt = "Heatmap of the displayed coefficients")
  }
}

.mc_viewer_downloads <- function(output, input, filtered, default_name) {
  stem <- function(suffix, ext) {
    name <- input$matrix_choice %||% "default"
    if (identical(name, "default")) name <- default_name
    sprintf("%s-%s.%s", .mc_sanitize_filename(name), suffix, ext)
  }
  output$download_matrix <- shiny::downloadHandler(
    filename = function() stem("displayed-matrix", "csv"),
    content = function(file) {
      res <- filtered()
      m <- if (isTRUE(res$use_abs)) abs(res$matrix) else res$matrix
      utils::write.csv(m, file = file, row.names = TRUE)
    }
  )
  # The displayed pairs in the order and with the search of the Pairs tab.
  output$download_pairs <- shiny::downloadHandler(
    filename = function() stem("pairs", "csv"),
    content = function(file) {
      res <- filtered()
      tbl <- .mc_pairs_view(.mc_viewer_pair_table(res$matrix, res$meta),
                            search = input$pairs_search, sort_by = input$pairs_sort, n = Inf)
      attr(tbl, "total") <- NULL
      utils::write.csv(tbl, file = file, row.names = FALSE)
    }
  )
  plot_handler <- function(device) {
    shiny::downloadHandler(
      filename = function() stem("heatmap", device),
      content = function(file) {
        p <- .mc_viewer_heatmap_plot(filtered(), input, use_plotly = FALSE)
        # cairo_pdf draws the Greek symbols of the legends. Fall back to pdf()
        # when cairo is reported but cannot open a device (macOS without X11).
        dev <- if (identical(device, "pdf")) {
          if (.mc_cairo_pdf_works()) grDevices::cairo_pdf else grDevices::pdf
        } else device
        ggplot2::ggsave(file, plot = p, device = dev, width = 8, height = 7, dpi = 300, bg = "white")
      }
    )
  }
  output$download_plot <- plot_handler("png")
  output$download_plot_pdf <- plot_handler("pdf")
  output$download_order <- shiny::downloadHandler(
    filename = function() stem("variable-order", "csv"),
    content = function(file) {
      vars <- colnames(filtered()$matrix)
      utils::write.csv(data.frame(position = seq_along(vars), variable = vars), file = file, row.names = FALSE)
    }
  )
  output$download_dendrogram <- shiny::downloadHandler(
    filename = function() stem("dendrogram", "png"),
    content = function(file) {
      hc <- filtered()$hc
      p <- if (is.null(hc)) {
        ggplot2::ggplot() +
          ggplot2::annotate("text", x = 0, y = 0, label = "No clustering is applied in the current view.") +
          ggplot2::theme_void()
      } else {
        .mc_dendrogram_plot(hc)
      }
      ggplot2::ggsave(file, plot = p, device = "png", width = 9, height = 6, dpi = 300, bg = "white")
    }
  )
}

.mc_viewer_distribution_outputs <- function(output, input, filtered) {
  values <- shiny::reactive({
    res <- filtered()
    .mc_corr_distribution_values(res$matrix, use_abs = res$use_abs,
                                 symmetric = isTRUE(res$meta$symmetric))
  })
  output$dist_plot <- shiny::renderPlot({
    res <- filtered()
    vals <- values()
    shiny::validate(shiny::need(length(vals) > 0L, "No off-diagonal values are visible after filtering."))
    .mc_build_corr_boxplot(vals, use_abs = res$use_abs, scale = res$meta$scale)
  }, alt = "Box plot of the displayed coefficients")
  output$dist_note <- shiny::renderUI({
    res <- filtered()
    thr <- res$selection_threshold %||% 0
    if (!isTRUE(thr > 0)) return(NULL)
    rule <- res$meta$selection_rule
    by_rule <- !is.null(rule) && thr <= (res$meta$stored_threshold %||% 0)
    .mc_status_notices(sprintf(
      "These summaries cover only pairs with |%s| of at least %s%s, so they describe a selected subset and are pushed away from zero.",
      res$meta$scale$symbol, format(signif(thr, 3)),
      if (by_rule) sprintf(", the pairs selected at a %s", rule) else ""
    ))
  })
  output$dist_summary <- shiny::renderTable(
    {
      .mc_corr_summary_table(values(), directed = !isTRUE(filtered()$meta$symmetric))
    },
    striped = TRUE,
    bordered = FALSE,
    spacing = "s",
    width = "100%",
    rownames = FALSE
  )
}

# ---- Parsing and metadata ----------------------------------------------------

.mc_default_vars <- function(mat, max_vars) {
  vars <- colnames(mat)
  if (is.null(vars)) {
    vars <- paste0("V", seq_len(ncol(mat)))
  }
  vars[seq_len(min(length(vars), max_vars))]
}

.mc_prepare_corr_inputs <- function(x) {
  # Anything but an unclassed list is a single result, which reports why it
  # cannot be shown.
  plain_list <- is.list(x) && !is.data.frame(x) &&
    (is.null(oldClass(x)) || identical(oldClass(x), "list"))
  if (!plain_list) return(list(default = .mc_parse_corr_object(x, label = "default")))
  parsed_single <- try(.mc_parse_corr_object(x, label = "default"), silent = TRUE)
  if (!inherits(parsed_single, "try-error")) {
    return(list(default = parsed_single))
  }

  if (!length(x)) return(list())
  labels <- .mc_list_labels(x, "Matrix")
  out <- list()
  skipped <- character()
  for (i in seq_along(x)) {
    parsed <- try(.mc_parse_corr_object(x[[i]], label = labels[[i]]), silent = TRUE)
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

# Unique, non-empty labels for the elements of a list.
.mc_list_labels <- function(x, prefix) {
  nm <- names(x) %||% rep("", length(x))
  empty <- is.na(nm) | !nzchar(trimws(nm))
  nm[empty] <- paste(prefix, which(empty))
  make.unique(nm, sep = " ")
}

.mc_try_message <- function(err) {
  cond <- attr(err, "condition")
  msg <- if (inherits(cond, "condition")) conditionMessage(cond) else as.character(err)
  trimws(gsub("\\s+", " ", msg))
}

.mc_is_corr_result_like <- function(x) {
  if (inherits(x, "corr_result")) {
    return(TRUE)
  }
  if (isTRUE(attr(x, "corr_result", exact = TRUE))) {
    return(TRUE)
  }
  output_class <- attr(x, "corr_output_class", exact = TRUE)
  if (is.character(output_class) && length(output_class) == 1L && nzchar(output_class)) {
    return(TRUE)
  }
  output <- attr(x, "output", exact = TRUE)
  is.character(output) && length(output) == 1L &&
    output %in% c("matrix", "sparse", "edge_list")
}

.mc_parse_corr_object <- function(obj, label) {
  mat <- NULL
  desc <- NULL
  cls <- class(obj)
  if (inherits(obj, "partial_corr")) {
    mat <- obj$pcor
    desc <- attr(obj, "method", exact = TRUE) %||% "partial correlation"
  } else if (.mc_is_corr_result_like(obj)) {
    mat <- .mc_corr_as_dense_matrix(obj)
    desc <- attr(obj, "description", exact = TRUE) %||%
      attr(obj, "method", exact = TRUE) %||%
      label
  } else if (inherits(obj, "Matrix")) {
    mat <- as.matrix(obj)
  } else if (is.matrix(obj)) {
    mat <- obj
  } else if (is.list(obj) && !is.null(obj$pcor) && is.matrix(obj$pcor)) {
    mat <- obj$pcor
    desc <- "partial correlation"
  } else if (is.list(obj) && !is.null(obj$est) && is.matrix(obj$est)) {
    mat <- obj$est
    desc <- attr(obj, "description", exact = TRUE) %||%
      attr(obj, "method", exact = TRUE) %||%
      label
  } else {
    .mc_abort("Unsupported object class.")
  }
  mat <- as.matrix(mat)
  if (nrow(mat) != ncol(mat)) {
    .mc_abort("Correlation matrices must be square.")
  }
  if (identical(attr(obj, "output", exact = TRUE), "sparse")) {
    mat <- .mc_sparse_retained(obj, mat)
  }
  names_fix <- "none"
  rn <- rownames(mat)
  cn <- colnames(mat)
  if (is.null(rn) && is.null(cn)) {
    colnames(mat) <- rownames(mat) <- paste0("V", seq_len(ncol(mat)))
    names_fix <- "generated"
  } else if (is.null(rn)) {
    rownames(mat) <- cn
    names_fix <- "rows_from_columns"
  } else if (is.null(cn)) {
    colnames(mat) <- rn
    names_fix <- "columns_from_rows"
  } else if (!identical(rn, cn)) {
    .mc_abort("The row and column names of a coefficient matrix must be the same.")
  }
  if (is.null(desc)) {
    desc <- attr(obj, "description", exact = TRUE) %||%
      attr(obj, "method", exact = TRUE) %||% label
  }
  c(
    list(
      name = label,
      matrix = mat,
      label = desc,
      class = paste(cls, collapse = ", "),
      names_fix = names_fix
    ),
    .mc_viewer_metadata(obj, mat)
  )
}

# Dense form of a sparse result with NA for the pairs it did not store, as for
# an edge list. Symmetric storage keeps one triangle, which is mirrored.
.mc_sparse_retained <- function(x, dense) {
  slots <- tryCatch(list(i = x@i, p = x@p), error = function(e) NULL)
  if (is.null(slots)) return(dense)
  i <- slots$i + 1L
  j <- rep.int(seq_len(length(slots$p) - 1L), diff(slots$p))
  out <- matrix(NA_real_, nrow(dense), ncol(dense), dimnames = dimnames(dense))
  out[cbind(i, j)] <- dense[cbind(i, j)]
  if (identical(substr(class(x)[[1L]], 2L, 2L), "s")) {
    out[cbind(j, i)] <- dense[cbind(j, i)]
  }
  out
}

# Scale, symmetry, uncertainty and structural properties of a parsed result.
.mc_viewer_metadata <- function(obj, mat) {
  scale <- .mc_estimand_scale(obj, mat)
  sym_attr <- attr(obj, "corr_symmetric", exact = TRUE)
  symmetric <- if (is.logical(sym_attr) && length(sym_attr) == 1L && !is.na(sym_attr)) {
    sym_attr
  } else {
    isTRUE(isSymmetric(unname(mat), tol = 1e-12))
  }
  d <- diag(mat)
  d <- d[is.finite(d)]
  stored <- attr(obj, "threshold", exact = TRUE)
  output <- attr(obj, "output", exact = TRUE)
  selected <- is.character(output) && !identical(output, "matrix")
  inference <- .mc_viewer_inference(obj, mat)
  selection_rule <- .mc_selection_rule(obj)
  if (selected || !is.null(selection_rule)) {
    if (!is.null(inference$p)) {
      inference$bh_note <- paste(
        "This result stores only pairs selected by a threshold, so an adjustment over",
        "them would ignore the pairs that were not kept. The adjusted p-value filter is not offered."
      )
    }
  } else {
    bh <- .mc_bh_adjust(inference$p, symmetric)
    inference$q <- bh$q
    inference$bh_family <- bh$family
  }
  list(
    signed = identical(scale$type, "signed"),
    scale = scale,
    symmetric = symmetric,
    unit_diag = length(d) > 0L && all(abs(d - 1) <= 1e-12),
    stored_threshold = if (is.numeric(stored) && length(stored) == 1L && selected) stored else 0,
    selection_rule = selection_rule,
    inference = inference,
    code_source = .mc_code_source(obj, selected),
    psd_status = .mc_psd_one(attr(obj, "psd_status", exact = TRUE)) %||% "unknown",
    psd_reason = .mc_psd_one(attr(obj, "psd_reason", exact = TRUE)) %||%
      "No structural positive semidefiniteness classification is recorded for this object."
  )
}

# How the code export rebuilds the dense matrix from the object.
.mc_code_source <- function(obj, selected) {
  if (selected) return("pairs")
  if (.mc_is_corr_result_like(obj) || inherits(obj, "partial_corr") ||
      (is.list(obj) && !is.data.frame(obj) && (is.matrix(obj$est) || is.matrix(obj$pcor)))) {
    return("estimate")
  }
  "matrix"
}

# The significance rule that selected the stored pairs, or NULL.
.mc_selection_rule <- function(obj) {
  p <- attr(obj, "threshold_p", exact = TRUE)
  q <- attr(obj, "threshold_fdr", exact = TRUE)
  if (is.numeric(p) && length(p) == 1L) {
    return(sprintf("p-value at most %s", format(signif(p, 3))))
  }
  if (is.numeric(q) && length(q) == 1L) {
    return(sprintf("false discovery rate %s", format(signif(q, 3))))
  }
  NULL
}

# Symbol, name and kind of scale for each estimand. "signed" coefficients lie
# in [-1, 1], "unsigned" ones measure dependence without a direction on
# [0, 1], and "unbounded" ones have no fixed range.
.mc_estimand_registry <- function() {
  list(
    pearson_corr = c("r", "Pearson correlation", "signed"),
    spearman_rho = c("\u03c1", "Spearman correlation", "signed"),
    kendall_matrix = c("\u03c4", "Kendall correlation", "signed"),
    bicor = c("r_bw", "Biweight midcorrelation", "signed"),
    pbcor = c("r_pb", "Percentage bend correlation", "signed"),
    wincor = c("r_w", "Winsorised correlation", "signed"),
    skipped_corr = c("r_skip", "Skipped correlation", "signed"),
    partial_corr_matrix = c("partial r", "Partial correlation", "signed"),
    partial_corr = c("partial r", "Partial correlation", "signed"),
    shrinkage_corr = c("r_shrink", "Shrinkage correlation", "signed"),
    tetrachoric_corr = c("r_tet", "Tetrachoric correlation", "signed"),
    polychoric_corr = c("r_poly", "Polychoric correlation", "signed"),
    ccc = c("\u03c1c", "Concordance correlation", "signed"),
    robust_ccc = c("\u03c1c", "Robust concordance correlation", "signed"),
    matrixCorr_ccc = c("\u03c1c", "Concordance correlation", "signed"),
    cohen_kappa = c("\u03ba", "Cohen's kappa", "signed"),
    weighted_kappa = c("\u03ba_w", "Weighted kappa", "signed"),
    gwet_ac = c("AC1", "Gwet's agreement coefficient", "signed"),
    icc = c("ICC", "Intraclass correlation", "signed"),
    rmcorr_matrix = c("r_rm", "Repeated-measures correlation", "signed"),
    dcor = c("dCor", "Distance correlation", "unsigned"),
    bcdcor = c("bcdCor", "Bias-corrected distance correlation", "unsigned"),
    robust_dcor = c("dCor_rob", "Robust distance correlation", "unsigned"),
    hsic = c("nHSIC", "Normalised HSIC", "unsigned"),
    lancaster_corr = c("\u03c1_L", "Lancaster correlation", "unsigned"),
    chatterjee_xi = c("\u03be", "Chatterjee's xi", "unsigned")
  )
}

.mc_estimand_scale <- function(obj, mat) {
  registry <- .mc_estimand_registry()
  key <- attr(obj, "corr_estimator_class", exact = TRUE)
  if (!(is.character(key) && length(key) == 1L && key %in% names(registry))) {
    key <- intersect(class(obj), names(registry))[1L]
  }
  entry <- if (!is.na(key %||% NA_character_)) registry[[key]] else NULL
  if (identical(key, "hsic") && isFALSE(attr(obj, "normalise", exact = TRUE))) {
    entry <- c("HSIC", "Hilbert-Schmidt independence criterion", "unbounded")
  }
  if (identical(key, "dcor") && isTRUE(attr(obj, "squared", exact = TRUE))) {
    entry <- c("dCor\u00b2", "Squared distance correlation", "unsigned")
  }
  off <- mat[row(mat) != col(mat)]
  off <- off[is.finite(off)]
  if (is.null(entry)) {
    finite <- mat[is.finite(mat)]
    in_unit <- !length(finite) || all(abs(finite) <= 1 + 1e-8)
    entry <- c("v", "Value", if (in_unit) "signed" else "unbounded")
  }
  type <- entry[[3L]]
  bounds <- switch(type,
    signed = c(-1, 1),
    unsigned = c(min(c(0, off)), 1),
    {
      upper <- if (length(off)) max(abs(off)) else 1
      if (!(upper > 0)) upper <- 1
      c(min(c(0, off)), upper)
    }
  )
  # A data-driven lower bound starts on the slider's grid, so that 0 and other
  # round values can be chosen.
  if (!identical(type, "signed") && bounds[[1L]] < 0) {
    step <- .mc_slider_step(list(type = type, bounds = bounds))
    bounds[[1L]] <- round(floor(bounds[[1L]] / step) * step, 10)
  }
  list(symbol = entry[[1L]], name = entry[[2L]], type = type, bounds = bounds)
}

# Confidence limits, p-values and pairwise counts stored on a result, each as a
# matrix with the dimnames of `mat`, or NULL when the result has none.
.mc_viewer_inference <- function(obj, mat) {
  align <- function(x, mask = TRUE) {
    if (is.null(x)) return(NULL)
    if (is.numeric(x) && length(x) == 1L && is.null(dim(x))) {
      return(matrix(x, nrow(mat), ncol(mat), dimnames = dimnames(mat)))
    }
    x <- tryCatch(as.matrix(x), error = function(e) NULL)
    if (is.null(x) || !is.numeric(x)) return(NULL)
    if (!is.null(rownames(x)) && all(rownames(mat) %in% rownames(x)) &&
        all(colnames(mat) %in% colnames(x))) {
      x <- x[rownames(mat), colnames(mat), drop = FALSE]
    } else if (identical(dim(x), dim(mat))) {
      dimnames(x) <- dimnames(mat)
    } else {
      return(NULL)
    }
    if (mask) x[is.na(mat)] <- NA_real_
    storage.mode(x) <- "double"
    x
  }
  ci <- attr(obj, "ci", exact = TRUE)
  lwr <- upr <- NULL
  ci_src <- NULL
  named <- FALSE
  if (is.data.frame(obj) && all(c("row", "col", "lwr", "upr") %in% names(obj))) {
    lwr <- upr <- matrix(NA_real_, nrow(mat), ncol(mat), dimnames = dimnames(mat))
    idx <- cbind(as.character(obj$row), as.character(obj$col))
    lwr[idx] <- obj$lwr
    upr[idx] <- obj$upr
    if (!isFALSE(attr(obj, "corr_symmetric", exact = TRUE))) {
      lwr[idx[, 2:1, drop = FALSE]] <- obj$lwr
      upr[idx[, 2:1, drop = FALSE]] <- obj$upr
    }
  } else if (is.list(ci) && !is.null(ci$lwr.ci)) {
    lwr <- align(ci$lwr.ci)
    upr <- align(ci$upr.ci)
    ci_src <- c('attr(obj, "ci")$lwr.ci', 'attr(obj, "ci")$upr.ci')
    named <- !is.null(rownames(ci$lwr.ci))
  } else if (is.list(obj) && !is.data.frame(obj) && !is.null(obj$lwr.ci)) {
    lwr <- align(obj$lwr.ci)
    upr <- align(obj$upr.ci)
    ci_src <- c("obj$lwr.ci", "obj$upr.ci")
    named <- !is.null(rownames(obj$lwr.ci))
  }
  if (!named) ci_src <- NULL
  diagnostics <- attr(obj, "diagnostics", exact = TRUE)
  inference <- attr(obj, "inference", exact = TRUE)
  p_raw <- inference$p_value %||% diagnostics$p_value
  p <- align(p_raw)
  p_src <- if (!is.null(p) && !is.null(rownames(p_raw))) {
    if (!is.null(inference$p_value)) 'attr(obj, "inference")$p_value' else 'attr(obj, "diagnostics")$p_value'
  }
  n <- align(diagnostics$n_complete %||% attr(obj, "n_complete", exact = TRUE), mask = FALSE)
  conf_level <- (if (is.list(ci)) ci$conf.level) %||%
    attr(obj, "conf.level", exact = TRUE) %||%
    (if (is.list(obj) && !is.data.frame(obj)) obj$conf.level) %||%
    diagnostics$conf_level
  list(
    lwr = lwr,
    upr = upr,
    p = p,
    n = n,
    conf_level = if (is.numeric(conf_level) && length(conf_level) >= 1L) conf_level[[1L]] else NA_real_,
    ci_src = ci_src,
    p_src = p_src,
    p_method = if (!is.null(p)) .mc_p_method_label(inference$method)
  )
}

# Readable name of the test behind stored p-values, or NULL when the result
# does not record one.
.mc_p_method_label <- function(method) {
  if (!(is.character(method) && length(method) == 1L && nzchar(method))) return(NULL)
  known <- c(
    bcdcor_t_test = "t-test of the bias-corrected distance correlation (independence)"
  )
  if (method %in% names(known)) known[[method]] else gsub("_", " ", method, fixed = TRUE)
}

# Hover text for each cell, giving the pair, the estimate and any stored
# uncertainty.
.mc_hover_text <- function(mat, info, use_abs = FALSE) {
  rows <- rownames(mat)
  cols <- colnames(mat)
  sym <- info$scale$symbol
  if (isTRUE(use_abs)) sym <- sprintf("|%s|", sym)
  sep <- if (isTRUE(info$symmetric)) " and " else " \u2192 "
  inf <- info$inference
  pick <- function(m) {
    if (is.null(m)) return(matrix(NA_real_, nrow(mat), ncol(mat)))
    unname(m[rows, cols, drop = FALSE])
  }
  num <- function(x) sprintf("%.3f", x)
  off <- row(mat) != col(mat)
  level <- inf$conf_level
  ci_label <- if (is.finite(level %||% NA_real_)) sprintf("%s%% CI", format(100 * level)) else "CI"
  shown <- if (isTRUE(use_abs)) abs(mat) else mat
  text <- sprintf("%s%s%s<br>%s = %s", rows[row(mat)], sep, cols[col(mat)], sym, num(shown))
  if (isTRUE(use_abs)) {
    text <- sprintf("%s (%s = %s)", text, info$scale$symbol, num(mat))
  }
  lo <- pick(inf$lwr)
  hi <- pick(inf$upr)
  has_ci <- is.finite(lo) & is.finite(hi) & off
  text <- ifelse(has_ci, sprintf("%s<br>%s [%s, %s]", text, ci_label, num(lo), num(hi)), text)
  pv <- pick(inf$p)
  has_p <- is.finite(pv) & off
  text[has_p] <- sprintf("%s<br>p = %s", text[has_p], .mc_format_p(pv[has_p]))
  qv <- pick(inf$q)
  has_q <- is.finite(qv) & off
  text[has_q] <- sprintf("%s<br>adjusted p = %s", text[has_q], .mc_format_p(qv[has_q]))
  nn <- pick(inf$n)
  has_n <- is.finite(nn)
  text[has_n] <- sprintf("%s<br>n = %s", text[has_n], format(nn[has_n], trim = TRUE))
  text[!is.finite(mat)] <- ""
  matrix(text, nrow(mat), ncol(mat), dimnames = dimnames(mat))
}

# One row per displayed pair, with any stored uncertainty. A symmetric result
# gives each unordered pair once and an asymmetric one every directed pair.
.mc_viewer_pair_table <- function(mat, info) {
  keep <- is.finite(mat) & row(mat) != col(mat)
  if (isTRUE(info$symmetric)) keep <- keep & upper.tri(mat)
  idx <- which(keep, arr.ind = TRUE)
  idx <- idx[order(idx[, 1L], idx[, 2L]), , drop = FALSE]
  item1 <- rownames(mat)[idx[, 1L]]
  item2 <- colnames(mat)[idx[, 2L]]
  cells <- cbind(item1, item2)
  out <- data.frame(
    estimand = rep(info$scale$name, length(item1)),
    item1 = item1,
    item2 = item2,
    estimate = info$matrix[cells],
    stringsAsFactors = FALSE
  )
  inf <- info$inference
  if (!is.null(inf$lwr) && !is.null(inf$upr)) {
    out$lwr <- inf$lwr[cells]
    out$upr <- inf$upr[cells]
    out$conf_level <- rep(inf$conf_level, nrow(out))
  }
  if (!is.null(inf$p)) out$p_value <- inf$p[cells]
  if (!is.null(inf$q)) out$p_adjusted <- inf$q[cells]
  if (!is.null(inf$n)) out$n_complete <- inf$n[cells]
  out
}

# ---- Matrix helpers ----------------------------------------------------------

.mc_reorder_matrix <- function(mat, mode = c("abs", "signed"), method = "complete",
                               symmetric = TRUE) {
  mode <- .mc_match_arg(mode, c("abs", "signed"))
  allowed_methods <- c(
    complete = "complete",
    average  = "average",
    single   = "single",
    ward.d   = "ward.D",
    ward.d2  = "ward.D2",
    mcquitty = "mcquitty",
    median   = "median",
    centroid = "centroid"
  )
  method_key <- .mc_match_arg(tolower(method), names(allowed_methods), arg_name = "method")
  method <- allowed_methods[[method_key]]
  messages <- if (method %in% c("ward.D", "ward.D2", "centroid", "median")) {
    paste(
      "This linkage method has Euclidean geometry requirements that are not",
      "established by the current correlation-derived dissimilarity.",
      "Interpret the resulting ordering with caution."
    )
  }

  base_mat <- pmax(pmin(mat, 1), -1)
  if (!isTRUE(symmetric)) {
    base_mat <- pmax(base_mat, t(base_mat), na.rm = TRUE)
    messages <- c(messages, "Clustering uses the larger of the two directed values for each pair (the maximum).")
  }
  off_na <- is.na(base_mat) & row(base_mat) != col(base_mat)
  if (any(off_na)) {
    base_mat[off_na] <- 0
    messages <- c(messages, "Pairs without a value are treated as no association (0) for clustering.")
  }
  dist_mat <- switch(
    mode,
    abs = 1 - abs(base_mat),
    signed = 0.5 * (1 - base_mat)
  )
  dist_mat <- (dist_mat + t(dist_mat)) / 2
  dist_mat[dist_mat < 0] <- 0
  dist_mat[dist_mat > 1] <- 1
  diag(dist_mat) <- 0

  hc <- try(stats::hclust(stats::as.dist(dist_mat), method = method), silent = TRUE)
  if (inherits(hc, "try-error")) {
    cond <- attr(hc, "condition")
    msg <- if (inherits(cond, "condition")) conditionMessage(cond) else as.character(hc)
    return(list(
      matrix = mat,
      message = c(paste("Clustering failed:", msg), messages),
      order = seq_len(nrow(mat))
    ))
  }

  ord <- hc$order
  list(matrix = mat[ord, ord, drop = FALSE], message = messages, order = ord, hc = hc)
}

.mc_filter_matrix_by_range <- function(mat, corr_range = NULL, use_abs = FALSE,
                                       bounds = NULL, symmetric = TRUE) {
  corr_range <- .mc_clamp_corr_range(corr_range, use_abs = use_abs, bounds = bounds)
  values <- if (isTRUE(use_abs)) abs(mat) else mat
  diag(values) <- NA_real_
  inside <- !is.na(values) & values >= corr_range[[1L]] & values <= corr_range[[2L]]
  keep <- colSums(inside) > 0
  stored <- colSums(!is.na(values)) > 0
  if (!isTRUE(symmetric)) {
    keep <- keep | rowSums(inside) > 0
    stored <- stored | rowSums(!is.na(values)) > 0
  }
  what <- if (isTRUE(use_abs)) "|value|" else "value"
  range_text <- sprintf(
    "[%s, %s]",
    format(signif(corr_range[[1L]], digits = 3)),
    format(signif(corr_range[[2L]], digits = 3))
  )
  if (!any(keep)) {
    return(list(
      matrix = mat[FALSE, FALSE, drop = FALSE],
      kept = character(),
      message = sprintf("No variables have a %s within %s.", what, range_text)
    ))
  }

  message <- NULL
  if (any(!stored)) {
    message <- sprintf(
      "%d of %d variables have no stored pair with the other displayed variables and are not shown.",
      sum(!stored), length(stored)
    )
  }
  if (any(!keep & stored)) {
    message <- c(message, sprintf(
      "Range filter kept %d of %d variables with at least one %s within %s.",
      sum(keep), sum(stored), what, range_text
    ))
  }

  list(
    matrix = mat[keep, keep, drop = FALSE],
    kept = colnames(mat)[keep],
    message = message
  )
}

.mc_clamp_corr_range <- function(value, use_abs = FALSE, bounds = NULL) {
  bounds <- bounds %||% (if (isTRUE(use_abs)) c(0, 1) else c(-1, 1))
  if (is.null(value) || length(value) != 2L || any(!is.finite(value))) {
    return(bounds)
  }
  value <- sort(value)
  c(
    max(bounds[[1L]], min(bounds[[2L]], value[[1L]])),
    max(bounds[[1L]], min(bounds[[2L]], value[[2L]]))
  )
}

.mc_update_corr_range_slider <- function(session, input_id, use_abs = FALSE, value = NULL,
                                         bounds = NULL, label = NULL, step = 0.05) {
  bounds <- bounds %||% (if (isTRUE(use_abs)) c(0, 1) else c(-1, 1))
  label <- label %||% (if (isTRUE(use_abs)) {
    "Keep variables with at least one |value| in range"
  } else {
    "Keep variables with at least one value in range"
  })
  shiny::updateSliderInput(
    session = session,
    inputId = input_id,
    label = label,
    min = bounds[[1L]],
    max = bounds[[2L]],
    value = .mc_clamp_corr_range(value, use_abs = use_abs, bounds = bounds),
    step = step
  )
}

# Fallback scale for callers that pass only `signed`.
.mc_default_scale <- function(signed) {
  if (isTRUE(signed)) {
    list(symbol = "r", name = "Correlation", type = "signed", bounds = c(-1, 1))
  } else {
    list(symbol = "r", name = "Correlation", type = "unsigned", bounds = c(0, 1))
  }
}

.mc_build_heatmap <- function(mat, signed, show_values, use_abs, use_plotly,
                              plotly_source = NULL, scale = NULL, hover = NULL,
                              palette = "default") {
  scale <- scale %||% .mc_default_scale(signed)
  plot_mat <- if (isTRUE(use_abs)) abs(mat) else mat
  limits <- .mc_scale_bounds(scale, use_abs)
  diverging <- identical(scale$type, "signed") && !isTRUE(use_abs)
  if (identical(scale$type, "unbounded")) {
    # Limits from the values shown, including a displayed diagonal; values of
    # both signs get a diverging scale centred on 0.
    shown <- plot_mat[is.finite(plot_mat)]
    if (length(shown)) limits <- range(c(0, shown))
    if (limits[[1L]] < 0) {
      diverging <- TRUE
      limits <- c(-1, 1) * max(abs(limits))
    }
    if (!(diff(limits) > 0)) limits <- c(0, 1)
  }
  legend <- if (isTRUE(use_abs)) sprintf("|%s|", scale$symbol) else scale$symbol
  show_values <- isTRUE(show_values) && prod(dim(plot_mat)) <= .mc_heatmap_label_limit(use_plotly = use_plotly)
  digits <- if (identical(scale$type, "unbounded")) "%.3g" else "%.2f"
  if (use_plotly) {
    return(.mc_build_heatmap_plotly(
      mat = plot_mat,
      signed = diverging,
      show_values = show_values,
      plotly_source = plotly_source,
      limits = limits,
      legend = legend,
      hover = hover,
      palette = palette,
      digits = digits
    ))
  }
  df <- .mc_heatmap_df(plot_mat)
  colours <- .mc_palette_colours(diverging, palette)
  fill_scale <- if (diverging) {
    ggplot2::scale_fill_gradient2(
      low = colours[[1L]],
      mid = colours[[2L]],
      high = colours[[3L]],
      limits = limits,
      midpoint = 0,
      na.value = "grey90",
      name = legend
    )
  } else {
    ggplot2::scale_fill_gradientn(
      colours = colours,
      limits = limits,
      na.value = "grey90",
      name = legend
    )
  }
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$Var2, y = .data$Var1, fill = .data$Value)
  ) +
    ggplot2::geom_tile(color = "white") +
    fill_scale +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = NULL, y = NULL)
  if (show_values) {
    df$label <- ifelse(is.na(df$Value), "", sprintf(digits, df$Value))
    df$ink <- .mc_label_colours(df$Value, colours, limits)
    p <- p + ggplot2::geom_text(
      data = df,
      ggplot2::aes(label = .data$label, colour = .data$ink),
      size = 3
    ) +
      ggplot2::scale_colour_identity()
  }
  p
}

# Fill colours of the heatmap: low, middle and high for a diverging scale, and
# from low to high otherwise.
.mc_palette_colours <- function(diverging, palette = "default") {
  cvd <- identical(palette, "cvd")
  if (isTRUE(diverging)) {
    if (cvd) c("#B35806", "#F7F7F7", "#542788") else c("#FF6A6A", "white", "#63B8FF")
  } else {
    if (cvd) c("#FDE725", "#21908C", "#440154") else c("white", "#63B8FF")
  }
}

.mc_heatmap_df <- function(mat) {
  row_levels <- rownames(mat)
  if (is.null(row_levels)) {
    row_levels <- sprintf("V%02d", seq_len(nrow(mat)))
    rownames(mat) <- row_levels
  }
  col_levels <- colnames(mat)
  if (is.null(col_levels)) {
    col_levels <- sprintf("V%02d", seq_len(ncol(mat)))
    colnames(mat) <- col_levels
  }
  df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  names(df) <- c("Var1", "Var2", "Value")
  df$Var1 <- factor(df$Var1, levels = rev(row_levels))
  df$Var2 <- factor(df$Var2, levels = col_levels)
  df
}

.mc_corr_distribution_values <- function(mat, use_abs = FALSE, symmetric = TRUE) {
  if (!is.matrix(mat) || nrow(mat) < 2L || ncol(mat) < 2L) {
    return(numeric())
  }
  values <- if (isTRUE(use_abs)) abs(mat) else mat
  values <- if (isTRUE(symmetric)) {
    values[upper.tri(values, diag = FALSE)]
  } else {
    values[row(values) != col(values)]
  }
  values[is.finite(values)]
}

.mc_corr_summary_table <- function(values, directed = FALSE) {
  count_label <- if (isTRUE(directed)) "Directed pairs shown" else "Pairs shown"
  if (!length(values)) {
    return(data.frame(
      Metric = c(count_label, "Status"),
      Value = c("0", "No off-diagonal values visible"),
      stringsAsFactors = FALSE
    ))
  }

  quants <- stats::quantile(values, probs = c(0.25, 0.5, 0.75), names = FALSE, na.rm = TRUE)
  data.frame(
    Metric = c(count_label, "Min", "Q1", "Median", "Mean", "Q3", "Max", "SD"),
    Value = c(
      as.character(length(values)),
      .mc_format_metric(min(values)),
      .mc_format_metric(quants[[1L]]),
      .mc_format_metric(quants[[2L]]),
      .mc_format_metric(mean(values)),
      .mc_format_metric(quants[[3L]]),
      .mc_format_metric(max(values)),
      .mc_format_metric(stats::sd(values))
    ),
    stringsAsFactors = FALSE
  )
}

.mc_format_metric <- function(x, digits = 3L) {
  if (!length(x) || anyNA(x) || !is.finite(x)) {
    return("NA")
  }
  format(signif(x, digits = digits), trim = TRUE)
}

.mc_corr_axis_limits <- function(values, use_abs = FALSE, bounds = NULL) {
  bounds <- bounds %||% (if (isTRUE(use_abs)) c(0, 1) else c(-1, 1))
  if (!length(values) || all(!is.finite(values))) {
    return(bounds)
  }

  rng <- range(values, na.rm = TRUE, finite = TRUE)
  span <- diff(rng)
  width <- diff(bounds)
  pad <- if (span <= 0) {
    max(0.02 * width, abs(rng[[1L]]) * 0.12)
  } else {
    max(0.015 * width, span * 0.12)
  }
  limits <- c(rng[[1L]] - pad, rng[[2L]] + pad)
  limits[[1L]] <- max(bounds[[1L]], limits[[1L]])
  limits[[2L]] <- min(bounds[[2L]], limits[[2L]])

  if (diff(limits) < 0.04 * width) {
    centre <- mean(limits)
    limits <- centre + c(-0.02, 0.02) * width
    limits[[1L]] <- max(bounds[[1L]], limits[[1L]])
    limits[[2L]] <- min(bounds[[2L]], limits[[2L]])
  }

  limits
}

.mc_build_corr_boxplot <- function(values, use_abs = FALSE, scale = NULL) {
  scale <- scale %||% .mc_default_scale(TRUE)
  bounds <- .mc_scale_bounds(scale, use_abs)
  df <- data.frame(Group = "Displayed pairs", Value = values)
  limits <- .mc_corr_axis_limits(values = values, use_abs = use_abs, bounds = bounds)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Group, y = .data$Value))
  if (identical(scale$type, "signed") && !isTRUE(use_abs)) {
    p <- p + ggplot2::geom_hline(
      yintercept = 0,
      colour = "#C8D2DD",
      linewidth = 0.6,
      linetype = "dashed"
    )
  }
  p <- p +
    ggplot2::geom_boxplot(
      width = 0.22,
      outlier.shape = NA,
      fill = if (isTRUE(use_abs)) "#A7D8FF" else "#C6D8FF",
      colour = "#153A5B",
      linewidth = 0.8
    ) +
    ggplot2::geom_jitter(
      width = 0.08,
      height = 0,
      size = 1.7,
      alpha = 0.3,
      colour = if (isTRUE(use_abs)) "#1874CD" else "#24557A"
    ) +
    ggplot2::coord_cartesian(ylim = limits) +
    ggplot2::labs(
      x = NULL,
      y = if (isTRUE(use_abs)) sprintf("|%s|", scale$symbol) else scale$symbol
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_text(colour = "#274055", face = "bold"),
      axis.text.y = ggplot2::element_text(colour = "#425466"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA)
    )
  p
}

.mc_plotly_click_pair <- function(event, vars = NULL) {
  if (is.null(event) || !NROW(event)) {
    return(NULL)
  }
  x <- event[["x"]][[1L]]
  y <- event[["y"]][[1L]]
  if (is.null(x) || is.null(y)) {
    return(NULL)
  }
  pair <- c(as.character(x), as.character(y))
  if (!is.null(vars) && !all(pair %in% vars)) {
    return(NULL)
  }
  pair
}

.mc_static_click_pair <- function(df, click) {
  if (is.null(click) || is.null(df) || !nrow(df)) {
    return(NULL)
  }
  if (is.character(click[["x"]]) && is.character(click[["y"]])) {
    pair <- c(as.character(click[["x"]]), as.character(click[["y"]]))
    vars <- unique(c(as.character(df$Var1), as.character(df$Var2)))
    if (all(pair %in% vars)) {
      return(pair)
    }
  }
  # On discrete axes cell k spans k - 0.5 to k + 0.5, so the nearest level
  # identifies the cell anywhere inside it.
  x <- suppressWarnings(as.numeric(click[["x"]]))
  y <- suppressWarnings(as.numeric(click[["y"]]))
  if (length(x) != 1L || length(y) != 1L || !is.finite(x) || !is.finite(y)) {
    return(NULL)
  }
  xl <- levels(df$Var2)
  yl <- levels(df$Var1)
  if (x < 0.5 || x > length(xl) + 0.5 || y < 0.5 || y > length(yl) + 0.5) {
    return(NULL)
  }
  xi <- min(max(round(x), 1L), length(xl))
  yi <- min(max(round(y), 1L), length(yl))
  c(xl[[xi]], yl[[yi]])
}

.mc_heatmap_label_limit <- function(use_plotly = FALSE) {
  if (isTRUE(use_plotly)) 196L else 400L
}

.mc_build_heatmap_plotly <- function(mat, signed, show_values, plotly_source = NULL,
                                     limits = NULL, legend = NULL, hover = NULL,
                                     palette = "default", digits = "%.2f") {
  limits <- limits %||% (if (signed) c(-1, 1) else c(0, 1))
  legend <- legend %||% (if (signed) "r" else "|r|")
  cols <- colnames(mat)
  if (is.null(cols)) {
    cols <- sprintf("V%02d", seq_len(ncol(mat)))
  }
  rows <- rownames(mat)
  if (is.null(rows)) {
    rows <- sprintf("V%02d", seq_len(nrow(mat)))
  }
  flip <- nrow(mat):1L
  z <- mat[flip, , drop = FALSE]
  y <- rev(rows)
  text_mat <- if (isTRUE(show_values)) {
    matrix(ifelse(is.na(z), "", sprintf(digits, z)), nrow = nrow(z), ncol = ncol(z))
  } else {
    NULL
  }
  plot_ly <- .mc_plotly_fn("plot_ly")
  layout_fn <- .mc_plotly_fn("layout")
  hover_args <- if (!is.null(hover)) {
    list(hovertext = unname(hover[flip, , drop = FALSE]), hoverinfo = "text")
  } else {
    list(hovertemplate = sprintf("x: %%{x}<br>y: %%{y}<br>%s: %%{z:.3f}<extra></extra>", legend))
  }
  p <- do.call(plot_ly, c(list(
    x = cols,
    y = y,
    z = z,
    type = "heatmap",
    source = plotly_source,
    colorscale = .mc_plotly_colorscale(signed, palette),
    reversescale = FALSE,
    zmin = limits[[1L]],
    zmax = limits[[2L]],
    hoverongaps = FALSE,
    text = text_mat,
    texttemplate = if (isTRUE(show_values)) "%{text}" else NULL,
    # No fixed colour, so plotly picks a label colour that contrasts with
    # each cell.
    textfont = if (isTRUE(show_values)) list(size = 11) else NULL,
    colorbar = list(title = legend)
  ), hover_args))
  layout_fn(
    p,
    margin = list(l = 70, r = 30, b = 90, t = 20),
    xaxis = list(title = NULL, tickangle = 45),
    yaxis = list(title = NULL),
    paper_bgcolor = "white",
    plot_bgcolor = "white"
  )
}

.mc_plotly_colorscale <- function(signed, palette = "default") {
  if (identical(palette, "cvd")) {
    return(if (isTRUE(signed)) {
      list(list(0.0, "#B35806"), list(0.5, "#F7F7F7"), list(1.0, "#542788"))
    } else {
      list(list(0.0, "#FDE725"), list(0.5, "#21908C"), list(1.0, "#440154"))
    })
  }
  if (isTRUE(signed)) {
    list(
      list(0.0, "#FF6A6A"),
      list(0.5, "white"),
      list(1.0, "#63B8FF")
    )
  } else {
    list(
      list(0.0, "white"),
      list(1.0, "#63B8FF")
    )
  }
}

# ---- Pairs, significance, comparison and reproducible code ------------------

.mc_significance_choices <- function(info) {
  out <- c("None" = "none")
  if (!is.null(info$inference$lwr)) {
    out <- c(out, "Show only pairs whose interval excludes 0" = "ci")
  }
  if (!is.null(info$inference$q)) {
    out <- c(out, "Show only pairs with a small adjusted p-value" = "bh")
  }
  out
}

# Benjamini and Hochberg adjustment over every pair of a result that has a
# p-value, unique pairs when symmetric and directed pairs otherwise.
.mc_bh_adjust <- function(p, symmetric) {
  if (is.null(p)) return(NULL)
  keep <- row(p) != col(p) & is.finite(p)
  if (isTRUE(symmetric)) keep <- keep & upper.tri(p)
  if (!any(keep)) return(NULL)
  q <- matrix(NA_real_, nrow(p), ncol(p), dimnames = dimnames(p))
  q[keep] <- stats::p.adjust(p[keep], method = "BH")
  if (isTRUE(symmetric)) q[lower.tri(q)] <- t(q)[lower.tri(q)]
  list(q = q, family = sum(keep))
}

# Cells hidden by the significance filter, as a logical matrix aligned to
# `mat`, with a notice describing the rule.
.mc_significance_mask <- function(mat, info, mode = "none", alpha = 0.05) {
  hide <- matrix(FALSE, nrow(mat), ncol(mat), dimnames = dimnames(mat))
  mode <- mode %||% "none"
  if (identical(mode, "none")) {
    return(list(hide = hide, message = NULL))
  }
  inf <- info$inference
  r <- rownames(mat)
  c <- colnames(mat)
  candidate <- row(mat) != col(mat) & is.finite(mat)
  pair_word <- if (isTRUE(info$symmetric)) "pairs" else "directed pairs"
  if (identical(mode, "ci")) {
    if (is.null(inf$lwr) || is.null(inf$upr)) {
      return(list(hide = hide, message = "No confidence intervals are stored for this result, so the interval filter is not applied."))
    }
    lo <- inf$lwr[r, c, drop = FALSE]
    hi <- inf$upr[r, c, drop = FALSE]
    excludes <- is.finite(lo) & is.finite(hi) & (lo > 0 | hi < 0)
    hide[] <- candidate & !excludes
    msg <- sprintf(
      "Only %s whose %s%% interval excludes 0 are shown. The intervals are pointwise and not adjusted for multiplicity.",
      pair_word, format(100 * inf$conf_level)
    )
  } else {
    if (is.null(inf$q)) {
      return(list(hide = hide, message = inf$bh_note %||%
        "No p-values are stored for this result, so the adjusted p-value filter is not applied."))
    }
    alpha <- suppressWarnings(as.numeric(alpha %||% 0.05))
    if (length(alpha) != 1L || !is.finite(alpha)) alpha <- 0.05
    alpha <- min(max(alpha, 0), 1)
    q <- inf$q[r, c, drop = FALSE]
    hide[] <- candidate & !(is.finite(q) & q <= alpha)
    msg <- sprintf(
      "Only %s with a Benjamini and Hochberg adjusted p-value of at most %s are shown. The adjustment covers all %d %s of the result with a p-value, not only those displayed.",
      pair_word, format(alpha), inf$bh_family, pair_word
    )
  }
  list(hide = hide, message = msg)
}

.mc_pairs_sort_choices <- function(info) {
  out <- c("Largest |estimate|" = "abs", "Largest estimate" = "estimate", "Smallest estimate" = "estimate_low")
  if (!is.null(info$inference$lwr)) out <- c(out, "Narrowest interval" = "ci_width")
  if (!is.null(info$inference$p)) out <- c(out, "Smallest p-value" = "p")
  out
}

# Filters and sorts a pair table and keeps its first `n` rows. The number of
# rows before truncation is stored in the attribute "total".
.mc_pairs_view <- function(tbl, search = "", sort_by = "abs", n = 50L) {
  search <- trimws(search %||% "")
  if (nzchar(search)) {
    s <- tolower(search)
    keep <- grepl(s, tolower(tbl$item1), fixed = TRUE) | grepl(s, tolower(tbl$item2), fixed = TRUE)
    tbl <- tbl[keep, , drop = FALSE]
  }
  ord <- switch(sort_by %||% "abs",
    abs = order(-abs(tbl$estimate)),
    estimate = order(-tbl$estimate),
    estimate_low = order(tbl$estimate),
    ci_width = if (all(c("lwr", "upr") %in% names(tbl))) order(tbl$upr - tbl$lwr) else seq_len(nrow(tbl)),
    p = if ("p_value" %in% names(tbl)) order(tbl$p_value) else seq_len(nrow(tbl)),
    seq_len(nrow(tbl))
  )
  tbl <- tbl[ord, , drop = FALSE]
  total <- nrow(tbl)
  n <- suppressWarnings(as.numeric(n %||% 50L))
  if (length(n) != 1L || is.na(n) || n < 1) n <- 50
  if (is.finite(n)) tbl <- utils::head(tbl, as.integer(n))
  rownames(tbl) <- NULL
  attr(tbl, "total") <- total
  tbl
}

.mc_format_pairs <- function(tbl, info) {
  num <- function(x) ifelse(is.finite(x), sprintf("%.3f", x), "")
  pv <- .mc_format_p
  sym <- isTRUE(info$symmetric)
  out <- data.frame(
    a = tbl$item1,
    b = tbl$item2,
    estimate = num(tbl$estimate),
    stringsAsFactors = FALSE
  )
  names(out) <- c(if (sym) "Variable 1" else "Row", if (sym) "Variable 2" else "Column", info$scale$symbol)
  if (all(c("lwr", "upr") %in% names(tbl))) {
    out[["Lower"]] <- num(tbl$lwr)
    out[["Upper"]] <- num(tbl$upr)
  }
  if ("p_value" %in% names(tbl)) out[["p-value"]] <- pv(tbl$p_value)
  if ("p_adjusted" %in% names(tbl)) out[["Adjusted p"]] <- pv(tbl$p_adjusted)
  if ("n_complete" %in% names(tbl)) {
    out[["n"]] <- ifelse(is.finite(tbl$n_complete), format(tbl$n_complete, trim = TRUE), "")
  }
  out
}

# Details of one cell for the selected pair card.
.mc_pair_detail_items <- function(info, row, col) {
  M <- info$matrix
  inf <- info$inference
  pick <- function(m) if (is.null(m)) NA_real_ else m[row, col]
  fmt <- function(v) if (is.finite(v)) format(signif(v, 4)) else "Not stored"
  items <- c(
    "Pair" = if (isTRUE(info$symmetric)) sprintf("%s and %s", row, col) else sprintf("%s \u2192 %s", row, col),
    "Estimand" = sprintf("%s (%s)", info$scale$name, info$scale$symbol),
    "Estimate" = fmt(M[row, col])
  )
  if (!is.null(inf$lwr) && !is.null(inf$upr)) {
    lo <- pick(inf$lwr)
    hi <- pick(inf$upr)
    items <- c(items, "Confidence interval" = if (is.finite(lo) && is.finite(hi)) {
      sprintf("[%s, %s] (%s%%)", fmt(lo), fmt(hi), format(100 * inf$conf_level))
    } else {
      "Not stored"
    })
  }
  pfmt <- function(v) if (is.finite(v)) .mc_format_p(v) else "Not stored"
  if (!is.null(inf$p)) items <- c(items, "P-value" = pfmt(pick(inf$p)))
  if (!is.null(inf$q)) items <- c(items, "Adjusted p-value (BH)" = pfmt(pick(inf$q)))
  if (!is.null(inf$n)) items <- c(items, "Complete observations" = fmt(pick(inf$n)))
  items
}

# Scatterplot of the raw data behind one pair. The row variable is on the
# horizontal axis, which for a directed estimand is the predictor.
.mc_pair_scatter <- function(data, row, col, info) {
  to_num <- function(v) if (is.factor(v)) as.integer(v) else suppressWarnings(as.numeric(v))
  df <- data.frame(x = to_num(data[[row]]), y = to_num(data[[col]]))
  df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  shiny::validate(shiny::need(nrow(df) > 0L, "The data have no complete numeric observations for this pair."))
  discrete <- length(unique(df$x)) <= 10L && length(unique(df$y)) <= 10L
  note <- if (grepl("^Partial", info$scale$name)) {
    "; raw data, while the coefficient adjusts for the other variables"
  } else if (grepl("^Shrinkage", info$scale$name)) {
    "; raw data, while the coefficient is shrunk towards its target"
  } else {
    ""
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y))
  p <- if (discrete) {
    p + ggplot2::geom_count(colour = "#24557A", alpha = 0.7)
  } else {
    p + ggplot2::geom_point(colour = "#24557A", alpha = 0.55, size = 1.8)
  }
  p +
    ggplot2::labs(
      x = row, y = col,
      title = sprintf("%s = %s", info$scale$symbol, format(signif(info$matrix[row, col], 3))),
      subtitle = sprintf("%d complete observations%s", nrow(df), note)
    ) +
    ggplot2::theme_minimal(base_size = 13)
}

# Difference between two results on the variables they share.
.mc_compare_results <- function(a, b, vars = NULL) {
  fail <- function(msg) list(ok = FALSE, message = msg)
  if (identical(a$scale$type, "unbounded") || identical(b$scale$type, "unbounded")) {
    return(fail("Results without a fixed range cannot be compared on a common scale."))
  }
  if (!identical(a$scale$type, b$scale$type)) {
    return(fail(sprintf(
      "%s is %s and %s is %s, so their values are not on a common scale.",
      a$scale$name, if (identical(a$scale$type, "signed")) "signed" else "without direction",
      b$scale$name, if (identical(b$scale$type, "signed")) "signed" else "without direction"
    )))
  }
  common <- intersect(intersect(vars %||% colnames(a$matrix), colnames(a$matrix)), colnames(b$matrix))
  if (length(common) < 2L) {
    return(fail("The two results share fewer than two of the displayed variables."))
  }
  A <- a$matrix[common, common, drop = FALSE]
  B <- b$matrix[common, common, drop = FALSE]
  D <- A - B
  symmetric <- isTRUE(a$symmetric) && isTRUE(b$symmetric)
  keep <- row(D) != col(D) & is.finite(D)
  if (symmetric) keep <- keep & upper.tri(D)
  idx <- which(keep, arr.ind = TRUE)
  pairs <- data.frame(
    item1 = rownames(D)[idx[, 1L]],
    item2 = colnames(D)[idx[, 2L]],
    a = A[idx],
    b = B[idx],
    difference = D[idx],
    stringsAsFactors = FALSE
  )
  pairs <- pairs[order(-abs(pairs$difference)), , drop = FALSE]
  rownames(pairs) <- NULL
  diag(D) <- NA_real_
  list(
    ok = TRUE,
    diff = D,
    pairs = pairs,
    symmetric = symmetric,
    a = a,
    b = b,
    message = if (!identical(a$scale$name, b$scale$name)) {
      "The two results estimate different quantities, so a difference reflects the estimands as well as the data."
    }
  )
}

.mc_compare_heatmap <- function(cmp, palette = "default") {
  m <- suppressWarnings(max(abs(cmp$diff), na.rm = TRUE))
  if (!is.finite(m) || m <= 0) m <- 1e-8
  scale <- list(symbol = "Difference", name = "Difference", type = "signed", bounds = c(-m, m))
  .mc_build_heatmap(
    cmp$diff, signed = TRUE,
    show_values = prod(dim(cmp$diff)) <= .mc_heatmap_label_limit(FALSE),
    use_abs = FALSE, use_plotly = FALSE, scale = scale, palette = palette
  ) +
    ggplot2::labs(title = sprintf("%s minus %s", cmp$a$name, cmp$b$name))
}

.mc_compare_scatter <- function(cmp) {
  lim <- range(c(cmp$a$scale$bounds, cmp$b$scale$bounds))
  ggplot2::ggplot(cmp$pairs, ggplot2::aes(x = .data$a, y = .data$b)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "#8AA0B4") +
    ggplot2::geom_point(colour = "#24557A", alpha = 0.6, size = 1.8) +
    ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(
      x = sprintf("%s (%s)", cmp$a$name, cmp$a$scale$symbol),
      y = sprintf("%s (%s)", cmp$b$name, cmp$b$scale$symbol)
    ) +
    ggplot2::theme_minimal(base_size = 13)
}

.mc_format_compare <- function(cmp, n = 15L) {
  tbl <- utils::head(cmp$pairs, n)
  num <- function(x) sprintf("%.3f", x)
  out <- data.frame(
    a = tbl$item1, b = tbl$item2,
    x = num(tbl$a), y = num(tbl$b), d = num(tbl$difference),
    stringsAsFactors = FALSE
  )
  names(out) <- c(
    if (cmp$symmetric) "Variable 1" else "Row",
    if (cmp$symmetric) "Variable 2" else "Column",
    cmp$a$name, cmp$b$name, "Difference"
  )
  out
}

# Dendrogram of an hclust tree drawn with ggplot2.
.mc_dendrogram_plot <- function(hc) {
  n <- length(hc$order)
  pos <- numeric(n)
  pos[hc$order] <- seq_len(n)
  merge <- hc$merge
  height <- hc$height
  centre <- numeric(nrow(merge))
  segments <- vector("list", nrow(merge))
  at <- function(k) if (k < 0) pos[-k] else centre[k]
  top <- function(k) if (k < 0) 0 else height[k]
  for (i in seq_len(nrow(merge))) {
    a <- merge[i, 1L]
    b <- merge[i, 2L]
    xa <- at(a)
    xb <- at(b)
    centre[i] <- (xa + xb) / 2
    segments[[i]] <- data.frame(
      x = c(xa, xb, xa), xend = c(xa, xb, xb),
      y = c(top(a), top(b), height[i]), yend = rep(height[i], 3L)
    )
  }
  df <- do.call(rbind, segments)
  labels <- hc$labels %||% as.character(seq_len(n))
  ggplot2::ggplot(df) +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend),
      colour = "#153A5B"
    ) +
    ggplot2::scale_x_continuous(breaks = seq_len(n), labels = labels[hc$order]) +
    ggplot2::labs(x = NULL, y = "Dissimilarity") +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}

# R code that rebuilds the displayed matrix from the object given to the
# viewer. `obj_expr` names that object and `element` the list element shown.
.mc_view_code <- function(res, obj_expr = "x", element = NULL, sig_mode = "none",
                          sig_alpha = 0.05) {
  info <- res$meta
  M <- res$matrix
  vars <- colnames(M)
  q <- function(v) paste0("\"", gsub("([\"\\\\])", "\\\\\\1", v), "\"")
  vec <- function(v) .mc_code_vector(q(v))
  unnamed <- is.na(obj_expr %||% NA_character_)
  if (unnamed) obj_expr <- "x"
  obj <- if (is.null(element)) obj_expr else sprintf("%s[[%s]]", obj_expr, q(element))
  lines <- c(
    "# Rebuilds the matrix shown in the viewer",
    if (unnamed) "# Replace x with the object passed to the viewer.",
    sprintf("obj <- %s", obj),
    sprintf("vars <- %s", vec(vars))
  )
  full <- switch(info$code_source %||% "matrix",
    estimate = "as.matrix(estimate(obj))",
    "as.matrix(obj)"
  )
  names_line <- switch(info$names_fix %||% "none",
    generated = "dimnames(m) <- rep(list(paste0(\"V\", seq_len(ncol(m)))), 2)",
    rows_from_columns = "rownames(m) <- colnames(m)",
    columns_from_rows = "colnames(m) <- rownames(m)",
    NULL
  )
  lines <- c(lines, switch(info$code_source %||% "matrix",
    pairs = c(
      "pairs <- as.data.frame(summary(obj))",
      "pairs <- pairs[pairs$item1 %in% vars & pairs$item2 %in% vars, ]",
      "m <- matrix(NA_real_, length(vars), length(vars), dimnames = list(vars, vars))",
      "m[cbind(pairs$item1, pairs$item2)] <- pairs$estimate",
      if (isTRUE(info$symmetric)) "m[cbind(pairs$item2, pairs$item1)] <- pairs$estimate",
      .mc_code_diagonal(diag(info$matrix[vars, vars, drop = FALSE]))
    ),
    if (is.null(names_line)) {
      sprintf("m <- %s[vars, vars]", full)
    } else {
      c(sprintf("m <- %s", full), names_line, "m <- m[vars, vars]")
    }
  ))
  hidden <- res$hidden
  if (!is.null(hidden) && any(hidden)) {
    rule <- .mc_code_sig_rule(info, sig_mode, sig_alpha, full, names_line)
    if (is.null(rule)) {
      idx <- which(hidden, arr.ind = TRUE)
      cells <- as.vector(t(cbind(rownames(M)[idx[, 1L]], colnames(M)[idx[, 2L]])))
      rule <- c(
        sprintf("hidden <- matrix(%s, ncol = 2, byrow = TRUE)", vec(cells)),
        "m[hidden] <- NA"
      )
    }
    lines <- c(lines, rule)
  }
  thr <- res$display_threshold %||% 0
  if (thr > 0) {
    lines <- c(lines, sprintf("m[abs(m) < %s] <- NA", format(thr, digits = 15)))
  }
  if (isTRUE(res$mask_diag)) lines <- c(lines, "diag(m) <- NA")
  if (isTRUE(res$use_abs)) lines <- c(lines, "m <- abs(m)")
  paste(lines, collapse = "\n")
}

# A character vector written as c(...), several elements per line. Building
# the lines directly keeps long vectors fast.
.mc_code_vector <- function(items, width = 76L) {
  if (!length(items)) return("character()")
  out <- character()
  cur <- "c("
  for (k in seq_along(items)) {
    piece <- paste0(items[[k]], if (k < length(items)) ", " else ")")
    if (nchar(cur) + nchar(piece) > width && nchar(cur) > 2L) {
      out <- c(out, sub(" $", "", cur))
      cur <- paste0("  ", piece)
    } else {
      cur <- paste0(cur, piece)
    }
  }
  paste(c(out, cur), collapse = "\n")
}

# Code for the significance filter as a rule on the stored intervals or
# p-values, or NULL when the result does not store them in a form the code can
# index by name.
.mc_code_sig_rule <- function(info, mode, alpha, full, names_line) {
  inf <- info$inference
  keep_diag <- c("diag(hide) <- FALSE", "m[hide] <- NA")
  if (identical(mode, "ci") && !is.null(inf$ci_src)) {
    return(c(
      sprintf("lo <- %s[vars, vars]", inf$ci_src[[1L]]),
      sprintf("hi <- %s[vars, vars]", inf$ci_src[[2L]]),
      "hide <- !(is.finite(lo) & is.finite(hi) & (lo > 0 | hi < 0))",
      keep_diag
    ))
  }
  if (identical(mode, "bh") && !is.null(inf$p_src) && is.null(names_line)) {
    alpha <- suppressWarnings(as.numeric(alpha %||% 0.05))
    if (length(alpha) != 1L || !is.finite(alpha)) alpha <- 0.05
    alpha <- min(max(alpha, 0), 1)
    sym <- isTRUE(info$symmetric)
    return(c(
      "# Benjamini and Hochberg adjustment over every pair with a p-value",
      sprintf("p <- %s", inf$p_src),
      sprintf("p <- p[rownames(%s), colnames(%s)]", full, full),
      sprintf("p[is.na(%s)] <- NA", full),
      sprintf("in_family <- row(p) != col(p) & is.finite(p)%s",
              if (sym) " & upper.tri(p)" else ""),
      "adj <- p",
      "adj[] <- NA",
      "adj[in_family] <- p.adjust(p[in_family], method = \"BH\")",
      if (sym) "adj[lower.tri(adj)] <- t(adj)[lower.tri(adj)]",
      sprintf("hide <- !(is.finite(adj[vars, vars]) & adj[vars, vars] <= %s)",
              format(alpha, digits = 15)),
      keep_diag
    ))
  }
  NULL
}

# Line that sets the stored diagonal, which the pair table leaves out.
.mc_code_diagonal <- function(d) {
  if (!any(is.finite(d))) return(NULL)
  if (all(is.finite(d) & d == 1)) return("diag(m) <- 1")
  vals <- ifelse(is.finite(d), format(d, digits = 17, trim = TRUE), "NA")
  sprintf("diag(m) <- c(%s)", paste(vals, collapse = ", "))
}

.mc_pairs_tab <- function(info) {
  shiny::tabPanel(
    title = "Pairs",
    shiny::div(
      class = "mc-card mc-main-card",
      .mc_card_header(
        title = "Pairs",
        subtitle = "Displayed pairs with any stored uncertainty. Search by variable and sort the rows."
      ),
      shiny::fluidRow(
        shiny::column(5, shiny::textInput("pairs_search", "Variable name contains", value = "")),
        shiny::column(4, shiny::selectInput("pairs_sort", "Sort by", choices = .mc_pairs_sort_choices(info))),
        shiny::column(3, shiny::numericInput("pairs_n", "Rows shown", value = 50, min = 1, step = 10))
      ),
      shiny::uiOutput("pairs_note"),
      shiny::tableOutput("pairs_table")
    )
  )
}

.mc_compare_tab <- function(prepared) {
  shiny::tabPanel(
    title = "Compare",
    shiny::div(
      class = "mc-card mc-main-card",
      .mc_card_header(
        title = "Compare results",
        subtitle = "Difference between the selected result and another one on the displayed variables they share."
      ),
      shiny::selectInput(
        "compare_with", "Compare the selected result with",
        choices = setdiff(names(prepared), names(prepared)[[1L]])
      ),
      shiny::uiOutput("compare_note"),
      shiny::plotOutput("compare_heatmap", height = "520px"),
      shiny::fluidRow(
        shiny::column(6, shiny::plotOutput("compare_scatter", height = "380px")),
        shiny::column(6, shiny::tableOutput("compare_table"))
      )
    )
  )
}

.mc_code_tab <- function() {
  shiny::tabPanel(
    title = "Code",
    shiny::div(
      class = "mc-card mc-main-card",
      .mc_card_header(
        title = "Reproduce this view",
        subtitle = "R code that rebuilds the displayed matrix from the object passed to the viewer."
      ),
      shiny::verbatimTextOutput("view_code")
    )
  )
}

.mc_viewer_pairs_outputs <- function(output, input, filtered) {
  view <- shiny::reactive({
    res <- filtered()
    .mc_pairs_view(
      .mc_viewer_pair_table(res$matrix, res$meta),
      search = input$pairs_search, sort_by = input$pairs_sort, n = input$pairs_n
    )
  })
  output$pairs_note <- shiny::renderUI({
    v <- view()
    shiny::tags$p(
      class = "mc-card-subtitle",
      sprintf("Showing %d of %d %s.", nrow(v), attr(v, "total"),
              if (isTRUE(filtered()$meta$symmetric)) "pairs" else "directed pairs")
    )
  })
  output$pairs_table <- shiny::renderTable(
    .mc_format_pairs(view(), filtered()$meta),
    striped = TRUE, bordered = FALSE, spacing = "s", width = "100%", rownames = FALSE
  )
}

.mc_viewer_compare_outputs <- function(output, input, filtered, prepared) {
  cmp <- shiny::reactive({
    res <- filtered()
    shiny::validate(shiny::need(length(prepared) > 1L, "Pass a named list of results to the viewer to compare them."))
    other <- input$compare_with
    shiny::validate(shiny::need(!is.null(other) && other %in% names(prepared), "Choose a result to compare with."))
    out <- .mc_compare_results(res$meta, prepared[[other]], vars = colnames(res$matrix))
    shiny::validate(shiny::need(isTRUE(out$ok), out$message))
    out
  })
  output$compare_note <- shiny::renderUI(.mc_status_notices(cmp()$message))
  output$compare_heatmap <- shiny::renderPlot(
    .mc_compare_heatmap(cmp(), palette = input$palette %||% "default"),
    alt = "Heatmap of the differences between the two results"
  )
  output$compare_scatter <- shiny::renderPlot(
    .mc_compare_scatter(cmp()),
    alt = "Scatterplot of the two results for each shared pair"
  )
  output$compare_table <- shiny::renderTable(
    .mc_format_compare(cmp()),
    striped = TRUE, bordered = FALSE, spacing = "s", width = "100%", rownames = FALSE
  )
}

.mc_viewer_code_output <- function(output, input, filtered, obj_expr, is_list) {
  output$view_code <- shiny::renderText({
    .mc_view_code(filtered(), obj_expr = obj_expr,
                  element = if (is_list) input$matrix_choice,
                  sig_mode = input$sig_filter %||% "none", sig_alpha = input$sig_alpha)
  })
}

# Updates the controls whose choices depend on the selected result.
.mc_viewer_update_choices <- function(session, info, prepared, current) {
  shiny::updateSelectInput(session, "sig_filter", choices = .mc_significance_choices(info), selected = "none")
  shiny::updateSelectInput(session, "pairs_sort", choices = .mc_pairs_sort_choices(info), selected = "abs")
  if (length(prepared) > 1L) {
    shiny::updateSelectInput(session, "compare_with", choices = setdiff(names(prepared), current))
  }
}

# Name of the object given to a viewer, or NA when it was an expression.
.mc_object_label <- function(expr) {
  if (is.name(expr)) as.character(expr) else NA_character_
}

# Validates the optional raw data given to view_corr_shiny().
.mc_viewer_data <- function(data, prepared) {
  if (is.null(data)) return(NULL)
  if (!(is.data.frame(data) || is.matrix(data)) || is.null(colnames(data))) {
    abort_bad_arg("data", message = "must be a data frame or a matrix with column names.")
  }
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  vars <- unique(unlist(lapply(prepared, function(p) colnames(p$matrix)), use.names = FALSE))
  if (!any(vars %in% names(data))) {
    abort_bad_arg("data", message = "must have columns named like the variables of the result.")
  }
  data
}

.mc_has_namespace <- function(pkg) {
  !inherits(try(getNamespace(pkg), silent = TRUE), "try-error")
}

.mc_plotly_fn <- function(name) {
  if (!.mc_has_namespace("plotly")) {
    .mc_abort("Package {.pkg plotly} is required for {.arg use_plotly} = TRUE.")
  }
  getExportedValue("plotly", name)
}

.mc_viewer_header <- function(title, subtitle = NULL, badges = NULL, logo_src = NULL) {
  shiny::tags$div(
    class = "mc-hero",
    shiny::tags$div(
      class = "mc-hero-copy",
      shiny::tags$div(
        class = "mc-hero-title-row",
        if (!is.null(logo_src) && nzchar(logo_src)) shiny::tags$img(
          class = "mc-hero-logo",
          src = logo_src,
          alt = "matrixCorr logo"
        ),
        shiny::tags$div(class = "mc-hero-title", title)
      ),
      if (!is.null(subtitle) && nzchar(subtitle)) shiny::tags$p(class = "mc-hero-subtitle", subtitle)
    ),
    if (length(badges)) shiny::tags$div(class = "mc-hero-badges", badges)
  )
}

.mc_header_badge <- function(text, tone = c("neutral", "accent")) {
  tone <- .mc_match_arg(tone)
  shiny::tags$span(class = paste("mc-header-badge", paste0("mc-header-badge-", tone)), text)
}

.mc_control_section <- function(title, ...) {
  shiny::tags$div(
    class = "mc-control-section",
    shiny::tags$div(class = "mc-section-title", title),
    ...
  )
}

.mc_card_header <- function(title, subtitle = NULL) {
  shiny::tags$div(
    class = "mc-card-header",
    shiny::tags$div(class = "mc-card-title", title),
    if (!is.null(subtitle) && nzchar(subtitle)) shiny::tags$div(class = "mc-card-subtitle", subtitle)
  )
}

.mc_meta_grid <- function(items) {
  shiny::tags$div(
    class = "mc-meta-grid",
    lapply(seq_along(items), function(i) {
      shiny::tags$div(
        class = "mc-stat-card",
        shiny::tags$div(class = "mc-stat-label", names(items)[[i]]),
        shiny::tags$div(class = "mc-stat-value", as.character(items[[i]]))
      )
    })
  )
}

.mc_status_notices <- function(msgs) {
  if (is.null(msgs) || !length(msgs)) {
    return(NULL)
  }
  shiny::tagList(lapply(msgs, function(msg) {
    shiny::tags$div(
      class = "mc-status-note",
      shiny::tags$span(class = "mc-status-dot"),
      shiny::tags$span(msg)
    )
  }))
}

.mc_viewer_head <- function() {
  shiny::tags$head(
    shiny::tags$style(shiny::HTML(
      paste(
        "body { background: linear-gradient(180deg, #F3F7FB 0%, #ECF2F8 100%); color: #162535; }",
        ".container-fluid { max-width: 1580px; padding: 24px 24px 112px; }",
        ".mc-app-shell { position: relative; }",
        ".mc-hero { display: flex; justify-content: space-between; align-items: flex-start; gap: 24px; margin-bottom: 22px; padding: 28px 30px; border-radius: 26px; background: linear-gradient(135deg, #12263F 0%, #1C4E72 58%, #2B7A8E 100%); box-shadow: 0 18px 42px rgba(17, 37, 62, 0.18); color: #FFFFFF; }",
        ".mc-hero-copy { max-width: 860px; }",
        ".mc-hero-title-row { display: flex; align-items: center; gap: 16px; margin-bottom: 8px; }",
        ".mc-hero-logo { width: 74px; height: auto; display: block; flex: 0 0 auto; filter: drop-shadow(0 8px 18px rgba(5, 14, 24, 0.22)); }",
        ".mc-hero-title { font-size: 30px; line-height: 1.15; font-weight: 700; letter-spacing: -0.02em; margin: 0; }",
        ".mc-hero-subtitle { margin: 0; max-width: 760px; font-size: 14px; line-height: 1.6; color: rgba(255,255,255,0.82); }",
        ".mc-hero-badges { display: flex; flex-wrap: wrap; gap: 10px; justify-content: flex-end; }",
        ".mc-header-badge { display: inline-flex; align-items: center; padding: 8px 12px; border-radius: 999px; font-size: 12px; font-weight: 700; letter-spacing: 0.04em; text-transform: uppercase; }",
        ".mc-header-badge-neutral { background: rgba(255,255,255,0.16); color: #FFFFFF; border: 1px solid rgba(255,255,255,0.22); }",
        ".mc-header-badge-accent { background: #E7F5FA; color: #14405E; }",
        ".well { background: rgba(255,255,255,0.94); border: 1px solid #D9E4EE; border-radius: 24px; box-shadow: 0 14px 32px rgba(21, 37, 56, 0.08); padding: 22px; }",
        ".mc-control-section + .mc-control-section { margin-top: 20px; padding-top: 18px; border-top: 1px solid #E8EEF5; }",
        ".mc-section-title { margin: 0 0 12px; font-size: 11px; font-weight: 800; letter-spacing: 0.08em; text-transform: uppercase; color: #587086; }",
        ".mc-card { margin-bottom: 18px; padding: 22px 24px; border-radius: 24px; border: 1px solid #D9E4EE; background: rgba(255,255,255,0.96); box-shadow: 0 14px 34px rgba(21, 37, 56, 0.08); }",
        ".mc-card-header { margin-bottom: 16px; }",
        ".mc-card-title { font-size: 18px; font-weight: 700; color: #15283D; }",
        ".mc-card-subtitle { margin-top: 4px; font-size: 13px; line-height: 1.5; color: #60758A; }",
        ".mc-tabset-shell .nav-tabs { border-bottom: 0; margin-bottom: 18px; display: flex; gap: 10px; }",
        ".mc-tabset-shell .nav-tabs > li { float: none; }",
        ".mc-tabset-shell .nav-tabs > li > a { margin-right: 0; border: 0; border-radius: 999px; background: rgba(255,255,255,0.72); color: #33516A; font-weight: 700; padding: 10px 16px; }",
        ".mc-tabset-shell .nav-tabs > li.active > a, .mc-tabset-shell .nav-tabs > li.active > a:focus, .mc-tabset-shell .nav-tabs > li.active > a:hover { border: 0; background: #153A5B; color: #FFFFFF; box-shadow: 0 10px 20px rgba(21, 58, 91, 0.18); }",
        ".mc-meta-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 14px; }",
        ".mc-stat-card { padding: 16px 18px; border-radius: 18px; background: linear-gradient(180deg, #F9FBFD 0%, #F1F6FA 100%); border: 1px solid #E3EBF3; }",
        ".mc-stat-label { font-size: 11px; font-weight: 800; letter-spacing: 0.08em; text-transform: uppercase; color: #6E8193; }",
        ".mc-stat-value { margin-top: 8px; font-size: 16px; line-height: 1.4; font-weight: 700; color: #17324A; word-break: break-word; }",
        ".mc-status-note { display: flex; align-items: flex-start; gap: 10px; margin-top: 12px; padding: 12px 14px; border-radius: 16px; background: #FFF8E8; border: 1px solid #F2DEAE; color: #6F5515; }",
        ".mc-status-dot { width: 9px; height: 9px; border-radius: 50%; margin-top: 5px; flex: 0 0 auto; background: #D9A321; }",
        ".mc-viewer-controls { display: flex; flex-wrap: wrap; gap: 10px; }",
        ".mc-details { margin-top: 14px; color: #3B5368; font-size: 13px; line-height: 1.5; }",
        ".mc-details > summary { cursor: pointer; font-weight: 700; color: #274055; }",
        ".mc-viewer-controls .btn, .mc-viewer-controls .btn-default { margin: 0; border-radius: 12px; border: 0; padding: 10px 14px; font-weight: 700; box-shadow: none; }",
        ".mc-viewer-controls .btn-default { background: #153A5B; color: #FFFFFF; }",
        ".mc-viewer-controls .btn-default:hover, .mc-viewer-controls .btn-default:focus { background: #1D4C77; color: #FFFFFF; }",
        ".bootstrap-select > .dropdown-toggle, .form-control { min-height: 44px; border-radius: 14px; border-color: #D8E2EC; box-shadow: none; }",
        ".bootstrap-select > .dropdown-toggle { background: #FFFFFF; }",
        ".control-label { font-size: 12px; font-weight: 700; letter-spacing: 0.02em; color: #274055; }",
        ".checkbox label { color: #274055; font-weight: 600; }",
        ".irs--shiny .irs-bar, .irs--shiny .irs-from, .irs--shiny .irs-to, .irs--shiny .irs-single { background: #1C5A7B; border-top-color: #1C5A7B; border-bottom-color: #1C5A7B; }",
        ".irs--shiny .irs-handle > i:first-child { background: #153A5B; }",
        ".table { margin-bottom: 0; }",
        ".table > thead > tr > th { border-bottom: 1px solid #D9E4EE; font-size: 11px; font-weight: 800; letter-spacing: 0.08em; text-transform: uppercase; color: #6E8193; }",
        ".table > tbody > tr > td { border-top: 1px solid #EDF2F7; color: #1C3249; font-weight: 600; }",
        "@media (max-width: 768px) {",
        "  .container-fluid { padding: 16px 14px 84px; }",
        "  .mc-hero { padding: 22px 18px; border-radius: 22px; }",
        "  .mc-hero-title-row { align-items: flex-start; }",
        "  .mc-hero-logo { width: 62px; }",
        "  .mc-hero-title { font-size: 24px; }",
        "  .mc-hero-badges { justify-content: flex-start; }",
        "  .mc-card { padding: 18px 16px; border-radius: 20px; }",
        "}",
        sep = "\n"
      )
    ))
  )
}

.mc_logo_path <- function() {
  candidates <- c(
    system.file("app-www", "logo.svg", package = "matrixCorr"),
    file.path("inst", "app-www", "logo.svg"),
    file.path("man", "figures", "logo.svg")
  )
  candidates <- candidates[nzchar(candidates)]
  existing <- candidates[file.exists(candidates)]
  if (!length(existing)) {
    return(NULL)
  }
  normalizePath(existing[[1L]], winslash = "/", mustWork = FALSE)
}

.mc_register_logo_resource <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    return(NULL)
  }
  prefix <- paste0("matrixcorr-assets-", Sys.getpid())
  shiny::addResourcePath(prefix, dirname(path))
  sprintf("%s/%s", prefix, basename(path))
}

.mc_sanitize_filename <- function(x) {
  out <- gsub("[^A-Za-z0-9_-]+", "-", x)
  out <- gsub("(^-+|-+$)", "", out)
  if (!nzchar(out)) "matrixCorr" else out
}

# TRUE when grDevices::cairo_pdf() can open a device. capabilities("cairo") can
# be TRUE while the cairo library fails to load, as on macOS without XQuartz.
.mc_cairo_pdf_works <- function() {
  if (!isTRUE(capabilities("cairo"))) return(FALSE)
  tmp <- tempfile(fileext = ".pdf")
  on.exit(unlink(tmp), add = TRUE)
  ok <- tryCatch(suppressWarnings({
    grDevices::cairo_pdf(tmp)
    grDevices::dev.off()
    TRUE
  }), error = function(e) FALSE)
  isTRUE(ok) && file.exists(tmp)
}
