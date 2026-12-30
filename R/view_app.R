# The one viewer app. It keeps the layout and building blocks of the matrix
# viewer and shows, for the selected result, the tabs that apply to it.

.mc_viewer_app <- function(x, obj_expr, obj_name, title, default_max_vars, data) {
  items <- .mc_view_items(x, obj_name)
  if (!length(items)) {
    .mc_abort("{.fn view_corr_shiny} did not find a usable result.")
  }
  workflow <- inherits(x, "matrixCorr_fitset")
  matrices <- lapply(Filter(function(item) !is.null(item$info), items), `[[`, "info")
  has_matrix <- length(matrices) > 0L
  has <- function(view) any(vapply(items, function(item) item$views[[view]], logical(1)))
  data <- .mc_viewer_data(data, matrices, by_dataset = workflow)

  specs <- unique(vapply(items, `[[`, "", "spec"))
  items_of <- function(spec) Filter(function(item) identical(item$spec, spec), items)
  # A specification can hold an ungrouped fit beside grouped ones.
  group_labels <- function(here) {
    groups <- vapply(here, `[[`, "", "group")
    unname(ifelse(is.na(groups), "All rows", groups))
  }
  groups_of <- function(spec) group_labels(items_of(spec))
  tabs_of <- function(item) .mc_view_tabs(item, workflow, length(matrices))
  all_tabs <- unique(unlist(lapply(items, tabs_of), use.names = FALSE))
  first <- items[[1L]]
  first_matrix <- if (has_matrix) matrices[[1L]]
  pair_vars <- if (has("pair_plot")) {
    colnames(Filter(function(item) item$views[["pair_plot"]], items)[[1L]]$info$matrix)
  }

  use_plotly <- .mc_has_namespace("plotly")
  logo_src <- .mc_register_logo_resource(.mc_logo_path())
  plotly_source <- "matrixcorr-heatmap"
  plot_widget <- if (use_plotly) {
    .mc_plotly_fn("plotlyOutput")("heatmap", height = "650px")
  } else {
    shiny::plotOutput("heatmap", click = "heatmap_click", height = "650px")
  }

  panels <- list(
    if (workflow) .mc_overview_tab(),
    if (has_matrix) .mc_heatmap_tab(first_matrix, plot_widget, !is.null(data)),
    if (has_matrix) .mc_pairs_tab(first_matrix),
    if (has_matrix) .mc_distribution_tab(),
    if (length(matrices) > 1L) .mc_compare_tab(matrices),
    if (has("estimates")) .mc_estimates_tab(),
    if (has("pair_plot")) .mc_pair_plot_tab(),
    if (has("plot")) .mc_plot_tab(),
    if (has("message")) .mc_status_tab(),
    .mc_code_tab()
  )
  tabset <- do.call(shiny::tabsetPanel, c(
    list(id = "corr_view", selected = tabs_of(first)[[1L]]),
    Filter(Negate(is.null), panels)
  ))

  ui <- shiny::fluidPage(
    title = title,
    .mc_viewer_head(),
    shiny::div(
      class = "mc-app-shell",
      .mc_viewer_header(
        title = title,
        subtitle = if (workflow) {
          "Explore every result of a workflow with estimates, heatmaps, pair plots and diagnostics."
        } else {
          "Explore matrix-style correlation outputs with searchable subsetting, responsive heatmaps, and focused visual inspection."
        },
        logo_src = logo_src,
        badges = list(
          .mc_header_badge(if (workflow) "Workflow Viewer" else "Correlation Viewer", tone = "neutral"),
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
            .mc_hide_if(length(specs) < 2L, shinyWidgets::pickerInput(
              inputId = "matrix_choice",
              label = if (workflow) "Specification" else "Correlation object",
              choices = specs,
              selected = specs[[1L]],
              multiple = FALSE,
              options = list(`live-search` = TRUE)
            )),
            shiny::conditionalPanel(
              condition = "output.mc_has_groups",
              shiny::selectInput("group_choice", "Group", choices = groups_of(specs[[1L]]))
            ),
            if (has_matrix) shiny::conditionalPanel(
              condition = "output.mc_has_matrix",
              shinyWidgets::pickerInput(
                inputId = "var_choice",
                label = "Variables (select to subset)",
                choices = colnames(first_matrix$matrix),
                selected = .mc_default_vars(first_matrix$matrix, default_max_vars),
                multiple = TRUE,
                options = list(`live-search` = TRUE, `actions-box` = TRUE)
              )
            )
          ),
          if (has_matrix) shiny::conditionalPanel(
            condition = "output.mc_has_matrix",
            .mc_display_controls(first_matrix)
          ),
          if (has("pair_plot")) shiny::conditionalPanel(
            condition = "output.mc_has_pair_plot",
            .mc_control_section(
              title = "Pair Plot",
              shiny::selectInput("pair_x", "Pair plot X variable", choices = pair_vars,
                                 selected = pair_vars[[1L]]),
              shiny::selectInput("pair_y", "Pair plot Y variable", choices = pair_vars,
                                 selected = pair_vars[[2L]]),
              shiny::checkboxInput("pair_show_legend", "Show subject legend", value = FALSE)
            )
          ),
          .mc_control_section(
            title = "Actions",
            .mc_action_buttons(has_matrix, has("estimates"))
          )
        ),
        shiny::mainPanel(
          width = 8,
          shiny::div(class = "mc-tabset-shell", tabset)
        )
      )
    )
  )

  server <- function(input, output, session) {
    # ---- The selected record ----
    current <- shiny::reactive({
      here <- items_of(input$matrix_choice %||% specs[[1L]])
      if (!length(here)) here <- items[1L]
      here[[match(input$group_choice %||% "", group_labels(here), nomatch = 1L)]]
    })
    # Changes only when another record is selected.
    current_key <- shiny::reactiveVal(first$key)
    shiny::observe(current_key(current()$key))
    current_info <- shiny::reactive({
      info <- current()$info
      shiny::req(!is.null(info))
      info
    })

    # Flags read by the conditional panels.
    flag <- function(name, value) {
      output[[name]] <- function(...) value()
      shiny::outputOptions(output, name, suspendWhenHidden = FALSE)
    }
    flag("mc_has_groups", function() {
      !is.na(current()$group) || length(items_of(current()$spec)) > 1L
    })
    flag("mc_has_matrix", function() !is.null(current()$info))
    flag("mc_has_pair_plot", function() current()$views[["pair_plot"]])
    flag("mc_has_estimates", function() current()$views[["estimates"]])

    shiny::observeEvent(input$matrix_choice, {
      choices <- groups_of(input$matrix_choice)
      chosen <- shiny::isolate(input$group_choice)
      shiny::updateSelectInput(
        session, "group_choice", choices = choices,
        selected = if (isTRUE(chosen %in% choices)) chosen else choices[1L]
      )
    })

    # Another result keeps the variables that the user picked. When they are
    # just the default of the previous result, it starts from its own default.
    previous_default <- if (has_matrix) .mc_default_vars(first_matrix$matrix, default_max_vars)
    reset <- function(full = FALSE) {
      item <- current()
      info <- item$info
      if (is.null(info)) return(invisible(NULL))
      picked <- shiny::isolate(input$var_choice)
      if (full || setequal(picked, previous_default)) picked <- NULL
      previous_default <<- .mc_default_vars(info$matrix, default_max_vars)
      .mc_viewer_reset_controls(session, info, default_max_vars, use_plotly,
                                keep_vars = picked, full = full)
      .mc_viewer_update_choices(session, info, matrices, item$key)
      .mc_update_pair_selectors(session, colnames(info$matrix))
      if (item$views[["pair_plot"]]) {
        vars <- colnames(info$matrix)
        pair <- .mc_rmcorr_default_pair(vars)
        shiny::updateSelectInput(session, "pair_x", choices = vars, selected = pair[[1L]])
        shiny::updateSelectInput(session, "pair_y", choices = vars, selected = pair[[2L]])
      }
    }

    shiny::observeEvent(current_key(), {
      reset()
      shown <- tabs_of(current())
      for (tab in all_tabs) {
        if (tab %in% shown) shiny::showTab("corr_view", tab) else shiny::hideTab("corr_view", tab)
      }
    })
    # Choosing a result leaves a tab that it does not have, and the overview.
    shiny::observeEvent(current_key(), {
      shown <- tabs_of(current())
      tab <- shiny::isolate(input$corr_view)
      if (is.null(tab) || identical(tab, "Overview") || !tab %in% shown) {
        shiny::updateTabsetPanel(session, "corr_view", selected = setdiff(shown, "Overview")[[1L]])
      }
    }, ignoreInit = TRUE)

    # ---- Code tab ----
    output$view_code <- shiny::renderText({
      item <- current()
      if (is.null(item$info)) return(.mc_view_object_code(item, obj_expr))
      .mc_view_code(filtered_matrix(), obj_expr = obj_expr, obj_code = item$code,
                    sig_mode = input$sig_filter %||% "none", sig_alpha = input$sig_alpha)
    })

    # ---- Matrix views, as in the matrix viewer ----
    if (has_matrix) {
      .mc_abs_flag_output(output, current_info)

      shiny::observeEvent(input$reset_controls, reset(full = TRUE))

      shiny::observeEvent(input$use_abs, {
        .mc_viewer_update_sliders(session, current_info(), isTRUE(input$use_abs),
                                  range_value = input$corr_range,
                                  threshold_value = input$threshold,
                                  remap = TRUE)
      }, ignoreInit = TRUE)

      filtered_matrix <- shiny::reactive({
        .mc_viewer_filter(current_info(), input, use_plotly = use_plotly)
      })

      output$meta <- shiny::renderUI({
        res <- filtered_matrix()
        subjects <- res$meta$n_subjects
        .mc_meta_grid(.mc_viewer_meta_items(
          res, extra = if (!is.null(subjects)) c("Subjects" = as.character(subjects))
        ))
      })
      output$matrix_properties <- shiny::renderUI(.mc_matrix_properties(current_info()))
      output$status_alerts <- shiny::renderUI({
        .mc_status_notices(c(filtered_matrix()$status_messages, .mc_view_notes(current())))
      })

      .mc_viewer_downloads(output, input, filtered_matrix,
                           default_name = if (is.na(obj_expr)) "matrixCorr" else obj_expr)
      .mc_viewer_pairs_outputs(output, input, filtered_matrix)
      if (length(matrices) > 1L) .mc_viewer_compare_outputs(output, input, filtered_matrix, matrices)

      # A new click (not a change of the other controls) selects the pair. The
      # click gives the column first and the row second.
      heatmap_drawn <- shiny::reactiveVal(FALSE)
      click_event <- .mc_click_event(input, use_plotly, plotly_source, drawn = heatmap_drawn)
      shiny::observeEvent(click_event(), {
        pair <- .mc_click_pair(click_event(), shiny::isolate(filtered_matrix()), use_plotly)
        if (is.null(pair)) return()
        shiny::updateSelectInput(session, "pair_row", selected = pair[[2L]])
        shiny::updateSelectInput(session, "pair_col", selected = pair[[1L]])
        if (shiny::isolate(current())$views[["pair_plot"]]) {
          shiny::updateSelectInput(session, "pair_x", selected = pair[[2L]])
          shiny::updateSelectInput(session, "pair_y", selected = pair[[1L]])
          shiny::updateTabsetPanel(session, "corr_view", selected = "Pair Plot")
        }
      }, ignoreInit = TRUE)

      shiny::observeEvent(input$var_choice, {
        vars <- intersect(input$var_choice, colnames(current_info()$matrix))
        if (length(vars) >= 2L) {
          .mc_update_pair_selectors(session, vars, shiny::isolate(input$pair_row),
                                    shiny::isolate(input$pair_col))
        }
      }, ignoreInit = TRUE)

      selected_pair <- shiny::reactive({
        vars <- intersect(input$var_choice %||% character(), colnames(current_info()$matrix))
        .mc_selected_pair(input$pair_row, input$pair_col, vars)
      })

      output$pair_detail <- shiny::renderUI({
        pair <- selected_pair()
        if (is.null(pair)) {
          return(shiny::tags$p(class = "mc-card-subtitle",
                               "Click a heatmap cell or choose two different variables."))
        }
        .mc_meta_grid(.mc_pair_detail_items(current_info(), pair[["row"]], pair[["col"]]))
      })

      if (!is.null(data)) {
        output$pair_scatter <- shiny::renderPlot({
          pair <- selected_pair()
          shiny::validate(shiny::need(!is.null(pair), "Click a heatmap cell to plot the pair."))
          rows <- .mc_view_data(data, current()$source)
          shiny::validate(shiny::need(
            !is.null(rows),
            "The data supplied do not match this result. Give the object passed to fit_methods()."
          ))
          shiny::validate(shiny::need(
            all(pair %in% names(rows)),
            "The data supplied have no columns for this pair."
          ))
          .mc_pair_scatter(rows, pair[["row"]], pair[["col"]], current_info())
        }, alt = "Scatterplot of the raw data for the selected pair")
      }

      output$heatmap <- .mc_viewer_render_heatmap(function() {
        heatmap_drawn(TRUE)
        filtered_matrix()
      }, input, use_plotly, plotly_source)
      .mc_viewer_distribution_outputs(output, input, filtered_matrix)
    }

    if (workflow) .mc_viewer_overview_outputs(output, x)
    if (has("estimates")) .mc_viewer_estimates_outputs(output, x, current)
    if (has("pair_plot")) .mc_viewer_pair_plot_outputs(output, input, current)
    if (has("plot")) {
      output$native_plot <- shiny::renderPlot({
        item <- current()
        shiny::req(item$views[["plot"]])
        figure <- plot(item$fit)
        if (inherits(figure, "ggplot")) print(figure)
      }, alt = "Plot of the selected result")
    }
    if (has("message")) {
      output$item_status <- shiny::renderUI({
        item <- current()
        shiny::req(item$views[["message"]])
        .mc_status_notices(item$task$error)
      })
    }
  }

  shiny::shinyApp(ui = ui, server = server)
}

# Warnings of the task, and why a tab is missing.
.mc_view_notes <- function(item) {
  c(
    item$task$warnings,
    if (inherits(item$fit, "rmcorr_matrix") && !item$views[["pair_plot"]]) {
      "Refit with keep_data = TRUE to see pair plots."
    }
  )
}

# Code for a result that is not shown as a matrix.
.mc_view_object_code <- function(item, obj_expr) {
  paste(c(
    if (is.na(obj_expr)) "# Replace x with the object passed to the viewer.",
    sprintf("obj <- %s", item$code %||% if (is.na(obj_expr)) "x" else obj_expr),
    "tidy(obj)",
    if (item$views[["plot"]]) "plot(obj)"
  ), collapse = "\n")
}

# ---- Tabs --------------------------------------------------------------------

.mc_tab <- function(value, title, subtitle, ...) {
  shiny::tabPanel(
    title = value,
    shiny::div(class = "mc-card mc-main-card", .mc_card_header(title, subtitle), ...)
  )
}

.mc_heatmap_tab <- function(info, plot_widget, has_data) {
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
      .mc_pair_selectors(colnames(info$matrix)),
      shiny::uiOutput("pair_detail"),
      if (has_data) shiny::plotOutput("pair_scatter", height = "380px")
    ),
    shiny::div(
      class = "mc-card mc-meta-card",
      .mc_card_header(title = "Summary", subtitle = "Current object and display state."),
      shiny::uiOutput("meta"),
      shiny::uiOutput("matrix_properties")
    )
  )
}

.mc_overview_tab <- function() {
  .mc_tab(
    "Overview", "Workflow overview",
    "Every task with its status, and the figure that plot() draws for the workflow.",
    shiny::div(style = "overflow-x: auto;", shiny::tableOutput("overview_table")),
    shiny::uiOutput("overview_failures"),
    shiny::uiOutput("overview_figure")
  )
}

.mc_estimates_tab <- function() {
  .mc_tab(
    "Estimates", "Estimates",
    "Estimates of the selected result. The download holds every one.",
    shiny::uiOutput("estimates_figure"),
    shiny::uiOutput("estimates_note"),
    shiny::div(style = "overflow-x: auto;", shiny::tableOutput("estimates_table"))
  )
}

.mc_pair_plot_tab <- function() {
  shiny::tabPanel(
    title = "Pair Plot",
    shiny::div(
      class = "mc-card mc-main-card",
      .mc_card_header(
        title = "Pair Plot",
        subtitle = "Repeated-measures fit for the currently selected variable pair."
      ),
      shiny::plotOutput("pair_plot", height = "650px")
    ),
    shiny::div(
      class = "mc-card mc-meta-card",
      .mc_card_header(
        title = "Pair Summary",
        subtitle = "Estimate, interval and p-value stored on the matrix, with the rebuilt fit's slope and counts."
      ),
      shiny::uiOutput("pair_meta")
    )
  )
}

.mc_plot_tab <- function() {
  .mc_tab("Plot", "Plot", "The plot() method of the selected result.",
          shiny::plotOutput("native_plot", height = "600px"))
}

.mc_status_tab <- function() {
  .mc_tab("Status", "This task failed", "The error that the estimator reported.",
          shiny::uiOutput("item_status"))
}

# ---- Outputs of the new tabs -------------------------------------------------

.mc_viewer_overview_outputs <- function(output, x) {
  output$overview_table <- shiny::renderTable(
    .mc_view_overview(x),
    striped = TRUE, bordered = FALSE, spacing = "s", width = "100%", na = ""
  )
  output$overview_failures <- shiny::renderUI(.mc_status_notices(.mc_view_failures(x)))
  figure <- shiny::reactive({
    out <- tryCatch(suppressMessages(suppressWarnings(plot(x))), error = function(e) e)
    if (inherits(out, "error")) shiny::validate(shiny::need(FALSE, conditionMessage(out)))
    out
  })
  output$overview_figure <- shiny::renderUI({
    shiny::plotOutput("overview_plot", height = paste0(.mc_view_figure_height(figure()), "px"))
  })
  output$overview_plot <- shiny::renderPlot(figure(), alt = "Figure of the whole workflow",
                                            res = 96)
}

.mc_viewer_estimates_outputs <- function(output, x, current) {
  estimates <- shiny::reactive({
    item <- current()
    shiny::req(item$views[["estimates"]])
    .mc_view_estimates(x, item)
  })
  # A forest of the task, while it is still readable.
  forest <- shiny::reactive({
    item <- current()
    tbl <- estimates()
    if (is.null(item$task) || nrow(tbl) > 40L || !any(is.finite(tbl$estimate))) return(NULL)
    tryCatch(
      .mc_plot_forest(.mc_plot_layout(.mc_plot_rows(x, list(item$task)))),
      error = function(e) NULL
    )
  })
  output$estimates_figure <- shiny::renderUI({
    if (is.null(forest())) return(NULL)
    height <- max(260L, 90L + 34L * nrow(estimates()))
    shiny::plotOutput("estimates_forest", height = paste0(height, "px"))
  })
  output$estimates_forest <- shiny::renderPlot(forest(), alt = "Estimates with their intervals",
                                               res = 96)
  output$estimates_note <- shiny::renderUI({
    total <- nrow(estimates())
    shiny::tags$p(class = "mc-card-subtitle", if (total > 100L) {
      sprintf("Showing the 100 largest in absolute value of %s estimates.",
              format(total, big.mark = ","))
    } else {
      sprintf("Showing all %d estimates.", total)
    })
  })
  output$estimates_table <- shiny::renderTable(
    .mc_view_estimate_table(estimates()),
    striped = TRUE, bordered = FALSE, spacing = "s", width = "100%", digits = 4, na = ""
  )
  output$download_estimates <- shiny::downloadHandler(
    filename = function() sprintf("%s-estimates.csv", .mc_sanitize_filename(current()$key)),
    content = function(file) utils::write.csv(estimates(), file = file, row.names = FALSE)
  )
}

.mc_viewer_pair_plot_outputs <- function(output, input, current) {
  pair_info <- shiny::reactive({
    item <- current()
    shiny::req(item$views[["pair_plot"]])
    item$info
  })
  pair_fit <- shiny::reactive({
    info <- pair_info()
    vars <- colnames(info$matrix)
    shiny::validate(shiny::need(input$pair_x %in% vars, "Choose a valid X variable."))
    shiny::validate(shiny::need(input$pair_y %in% vars, "Choose a valid Y variable."))
    shiny::validate(shiny::need(!identical(input$pair_x, input$pair_y), "Choose two distinct variables."))
    .mc_rmcorr_view_pair_fit(info, x_var = input$pair_x, y_var = input$pair_y)
  })
  output$pair_plot <- shiny::renderPlot({
    print(plot(pair_fit(), show_legend = isTRUE(input$pair_show_legend)))
  }, alt = "Repeated-measures correlation fit for the selected pair")
  output$pair_meta <- shiny::renderUI({
    # The fit checks that both variables belong to the selected result.
    fit <- pair_fit()
    .mc_meta_grid(.mc_rmcorr_pair_summary(pair_info(), input$pair_x, input$pair_y, fit))
  })
}
