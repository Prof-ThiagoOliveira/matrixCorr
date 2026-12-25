#' Interactive Shiny Viewer for Repeated-Measures Correlation
#'
#' Launches a dedicated Shiny gadget for repeated-measures correlation matrix
#' objects of class \code{"rmcorr_matrix"}. The viewer combines the correlation
#' heatmap with a pairwise scatterplot panel that rebuilds the corresponding
#' two-variable \code{"rmcorr"} fit for user-selected variables.
#'
#' @param x An object of class \code{"rmcorr_matrix"} or a named list of such
#'   objects.
#' @param title Optional single character string shown at the top of the app
#'   and in the browser tab.
#' @param default_max_vars Whole number of at least 2, or `Inf`; maximum
#'   number of variables pre-selected in the heatmap view when the app opens.
#'   Defaults to 40.
#'
#' @return Invisibly returns \code{NULL}; the function is called for its side
#'   effect of launching a Shiny gadget.
#'
#' @details This helper requires the \pkg{shiny} and \pkg{shinyWidgets}
#' packages at runtime and will optionally use \pkg{plotly} for the heatmap
#' when available. The pairwise panel reuses the package's regular
#' \code{plot.rmcorr()} method, so the Shiny scatterplot matches the standard
#' pairwise repeated-measures correlation plot. To rebuild pairwise fits from a
#' returned \code{"rmcorr_matrix"} object, the matrix must have been created
#' with \code{keep_data = TRUE}. The pair summary reports the estimate,
#' confidence interval and p-value stored on the matrix; the rebuilt fit uses
#' the stored estimator, interval method and bootstrap seed, so it reproduces
#' them. The heatmap, display and significance filters, Pairs, Compare and
#' Code tabs, summaries and downloads behave as in [view_corr_shiny()],
#' including the treatment of the directed associations given by
#' \code{estimator = "weighted"}.
#'
#' @examples
#' if (interactive()) {
#'   fit <- rmcorr(datasets::Orange, response = c("age", "circumference"),
#'                 subject = "Tree", keep_data = TRUE)
#'   view_rmcorr_shiny(fit)
#' }
#'
#' @export
view_rmcorr_shiny <- function(x, title = NULL, default_max_vars = 40L) {
  if (missing(x)) {
    abort_bad_arg("x", message = "must be supplied (an rmcorr_matrix result or list).")
  }
  obj_expr <- .mc_object_label(substitute(x))

  if (!requireNamespace("shiny", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg shiny} is required for {.fn view_rmcorr_shiny}.")
  }
  if (!requireNamespace("shinyWidgets", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg shinyWidgets} is required for {.fn view_rmcorr_shiny}.")
  }

  default_max_vars <- .mc_check_max_vars(default_max_vars)
  app_title <- .mc_check_title(title, "matrixCorr repeated-measures correlation viewer")
  prepared <- .mc_prepare_rmcorr_inputs(x)
  if (!length(prepared)) {
    cli::cli_abort("{.fn view_rmcorr_shiny} did not find a usable {.cls rmcorr_matrix} object.")
  }

  use_plotly <- .mc_has_namespace("plotly")
  logo_src <- .mc_register_logo_resource(.mc_logo_path())
  plotly_source <- "matrixcorr-rmcorr-heatmap"
  first <- prepared[[1L]]
  is_list <- !identical(names(prepared), "default")

  heatmap_widget <- if (use_plotly) {
    .mc_plotly_fn("plotlyOutput")("heatmap", height = "650px")
  } else {
    shiny::plotOutput("heatmap", click = "heatmap_click", height = "650px")
  }

  ui <- shiny::fluidPage(
    title = app_title,
    .mc_viewer_head(),
    shiny::div(
      class = "mc-app-shell",
      .mc_viewer_header(
        title = app_title,
        subtitle = "Inspect repeated-measures correlation matrices with linked heatmap, pairwise fit, and distribution summaries.",
        logo_src = logo_src,
        badges = list(
          .mc_header_badge("Repeated Measures", tone = "neutral"),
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
              label = "Repeated-measures correlation object",
              choices = names(prepared),
              selected = names(prepared)[[1L]],
              multiple = FALSE,
              options = list(`live-search` = TRUE)
            )),
            shinyWidgets::pickerInput(
              inputId = "var_choice",
              label = "Heatmap variables",
              choices = colnames(first$matrix),
              selected = .mc_default_vars(first$matrix, default_max_vars),
              multiple = TRUE,
              options = list(`live-search` = TRUE, `actions-box` = TRUE)
            )
          ),
          .mc_display_controls(first, cell_label = "Show heatmap cell labels"),
          .mc_control_section(
            title = "Pair Plot",
            shiny::selectInput(
              inputId = "pair_x",
              label = "Pair plot X variable",
              choices = colnames(first$matrix),
              selected = colnames(first$matrix)[[1L]]
            ),
            shiny::selectInput(
              inputId = "pair_y",
              label = "Pair plot Y variable",
              choices = colnames(first$matrix),
              selected = colnames(first$matrix)[[2L]]
            ),
            shiny::checkboxInput("pair_show_legend", "Show subject legend", value = FALSE)
          ),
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
              id = "rmcorr_view",
              shiny::tabPanel(
                title = "Heatmap",
                shiny::div(
                  class = "mc-card mc-main-card",
                  .mc_card_header(
                    title = "Heatmap",
                    subtitle = "Click a cell to open the corresponding repeated-measures pair plot."
                  ),
                  heatmap_widget,
                  shiny::uiOutput("status_alerts")
                ),
                shiny::div(
                  class = "mc-card mc-meta-card",
                  .mc_card_header(
                    title = "Summary",
                    subtitle = "Current repeated-measures matrix and display state."
                  ),
                  shiny::uiOutput("heatmap_meta"),
                  shiny::uiOutput("matrix_properties")
                )
              ),
              .mc_pairs_tab(first),
              .mc_distribution_tab(),
              if (is_list) .mc_compare_tab(prepared),
              .mc_code_tab(),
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
            )
          )
        )
      )
    )
  )

  server <- function(input, output, session) {
    current_info <- shiny::reactive({
      prepared[[input$matrix_choice %||% names(prepared)[[1L]]]]
    })
    .mc_abs_flag_output(output, current_info)

    reset_pair <- function(info) {
      vars <- colnames(info$matrix)
      pair_default <- .mc_rmcorr_default_pair(vars)
      shiny::updateSelectInput(session, "pair_x", choices = vars, selected = pair_default[[1L]])
      shiny::updateSelectInput(session, "pair_y", choices = vars, selected = pair_default[[2L]])
    }

    shiny::observeEvent(input$matrix_choice, {
      info <- current_info()
      .mc_viewer_reset_controls(session, info, default_max_vars, use_plotly,
                                keep_vars = shiny::isolate(input$var_choice))
      .mc_viewer_update_choices(session, info, prepared, input$matrix_choice)
      reset_pair(info)
    }, ignoreNULL = FALSE)

    shiny::observeEvent(input$reset_controls, {
      info <- current_info()
      .mc_viewer_reset_controls(session, info, default_max_vars, use_plotly, full = TRUE)
      .mc_viewer_update_choices(session, info, prepared, input$matrix_choice)
      reset_pair(info)
    })

    shiny::observeEvent(input$use_abs, {
      .mc_viewer_update_sliders(session, current_info(), isTRUE(input$use_abs),
                                range_value = input$corr_range,
                                threshold_value = input$threshold,
                                remap = TRUE)
    }, ignoreInit = TRUE)

    filtered_heatmap <- shiny::reactive({
      .mc_viewer_filter(current_info(), input, use_plotly = use_plotly)
    })

    pair_fit <- shiny::reactive({
      info <- current_info()
      vars <- colnames(info$matrix)
      x_var <- input$pair_x
      y_var <- input$pair_y
      shiny::validate(shiny::need(x_var %in% vars, "Choose a valid X variable."))
      shiny::validate(shiny::need(y_var %in% vars, "Choose a valid Y variable."))
      shiny::validate(shiny::need(!identical(x_var, y_var), "Choose two distinct variables."))
      .mc_rmcorr_view_pair_fit(info, x_var = x_var, y_var = y_var)
    })

    # A new click on cell [row, column] selects X = row and Y = column, the
    # orientation of the stored estimate. Changes of the other controls do not
    # repeat the last click.
    click_event <- .mc_click_event(input, use_plotly, plotly_source)
    shiny::observeEvent(click_event(), {
      pair <- .mc_click_pair(click_event(), shiny::isolate(filtered_heatmap()), use_plotly)
      if (is.null(pair)) return()
      shiny::updateSelectInput(session, "pair_x", selected = pair[[2L]])
      shiny::updateSelectInput(session, "pair_y", selected = pair[[1L]])
      shiny::updateTabsetPanel(session, "rmcorr_view", selected = "Pair Plot")
    }, ignoreInit = TRUE)

    output$heatmap_meta <- shiny::renderUI({
      res <- filtered_heatmap()
      .mc_meta_grid(.mc_viewer_meta_items(
        res,
        extra = c("Subjects" = as.character(res$meta$n_subjects))
      ))
    })

    output$matrix_properties <- shiny::renderUI({
      .mc_matrix_properties(current_info())
    })

    output$status_alerts <- shiny::renderUI({
      .mc_status_notices(filtered_heatmap()$status_messages)
    })

    .mc_viewer_downloads(output, input, filtered_heatmap,
                         default_name = if (is.na(obj_expr)) "matrixCorr-rmcorr" else obj_expr)
    .mc_viewer_pairs_outputs(output, input, filtered_heatmap)
    if (is_list) .mc_viewer_compare_outputs(output, input, filtered_heatmap, prepared)
    .mc_viewer_code_output(output, input, filtered_heatmap, obj_expr, is_list)

    output$heatmap <- .mc_viewer_render_heatmap(filtered_heatmap, input, use_plotly, plotly_source)
    .mc_viewer_distribution_outputs(output, input, filtered_heatmap)

    output$pair_plot <- shiny::renderPlot({
      print(plot(pair_fit(), show_legend = isTRUE(input$pair_show_legend)))
    }, alt = "Repeated-measures correlation fit for the selected pair")

    output$pair_meta <- shiny::renderUI({
      .mc_meta_grid(.mc_rmcorr_pair_summary(current_info(), input$pair_x, input$pair_y, pair_fit()))
    })
  }

  shiny::runApp(shiny::shinyApp(ui = ui, server = server))
  invisible(NULL)
}

.mc_prepare_rmcorr_inputs <- function(x) {
  single <- !(is.list(x) && !is.matrix(x) && !inherits(x, "Matrix") &&
                !inherits(x, "rmcorr_matrix") && !inherits(x, "rmcorr"))
  # A single object reports why it cannot be shown.
  if (single) return(list(default = .mc_parse_rmcorr_object(x, label = "default")))
  if (!length(x)) return(list())
  labels <- .mc_list_labels(x, "rmcorr")
  out <- list()
  skipped <- character()
  for (i in seq_along(x)) {
    parsed <- try(.mc_parse_rmcorr_object(x[[i]], label = labels[[i]]), silent = TRUE)
    if (inherits(parsed, "try-error")) {
      skipped <- c(skipped, sprintf("%s (%s)", labels[[i]], .mc_try_message(parsed)))
    } else {
      out[[labels[[i]]]] <- parsed
    }
  }
  if (length(out) && length(skipped)) {
    cli::cli_warn(c("The viewer skipped {length(skipped)} element{?s} of {.arg x}:",
                    stats::setNames(skipped, rep("*", length(skipped)))))
  }
  out
}

.mc_parse_rmcorr_object <- function(obj, label) {
  if (inherits(obj, "rmcorr")) {
    cli::cli_abort(c(
      "{.fn view_rmcorr_shiny} needs an {.cls rmcorr_matrix}, not a single {.cls rmcorr} pair.",
      "i" = "Call {.fn rmcorr} with three or more responses and {.code keep_data = TRUE}, or use {.fn plot} for one pair."
    ))
  }
  if (!inherits(obj, "rmcorr_matrix")) {
    cli::cli_abort("Expected an {.cls rmcorr_matrix} object, not {.cls {class(obj)[[1L]]}}.")
  }

  mat <- as.matrix(obj)
  if (!is.matrix(mat) || nrow(mat) != ncol(mat)) {
    cli::cli_abort("Repeated-measures correlation matrices must be square.")
  }
  if (is.null(colnames(mat))) {
    colnames(mat) <- rownames(mat) <- paste0("V", seq_len(ncol(mat)))
  }

  source_data <- attr(obj, "source_data", exact = TRUE)
  if (!is.list(source_data)) {
    cli::cli_abort(
      "{.cls rmcorr_matrix} objects need embedded {.field source_data} for pair plots. Refit with {.code keep_data = TRUE}."
    )
  }
  if (is.null(source_data$response) ||
      is.null(source_data$response_names) ||
      is.null(source_data$subject_code) ||
      is.null(source_data$subject_levels)) {
    cli::cli_abort("{.field source_data} is incomplete for rebuilding pair plots.")
  }

  response <- as.matrix(source_data$response)
  colnames(response) <- source_data$response_names
  if (!identical(colnames(response), colnames(mat))) {
    cli::cli_abort("{.field source_data} response columns do not match the matrix variables.")
  }
  if (nrow(response) != length(source_data$subject_code)) {
    cli::cli_abort("{.field source_data} subject length does not match the stored responses.")
  }

  c(
    list(
      name = label,
      matrix = mat,
      label = attr(obj, "description", exact = TRUE) %||% label,
      class = paste(class(obj), collapse = ", "),
      source_data = source_data,
      conf_level = attr(obj, "diagnostics", exact = TRUE)$conf_level %||% NA_real_,
      n_subjects = length(source_data$subject_levels),
      ci_method = attr(obj, "ci", exact = TRUE)$ci.method %||% source_data$ci_method %||% NA_character_
    ),
    .mc_viewer_metadata(obj, mat)
  )
}

.mc_rmcorr_default_pair <- function(vars) {
  if (length(vars) < 2L) {
    cli::cli_abort("Repeated-measures correlation viewers require at least two variables.")
  }
  vars[1:2]
}

.mc_rmcorr_view_pair_fit <- function(info, x_var, y_var) {
  source_data <- info$source_data
  response <- as.matrix(source_data$response)
  colnames(response) <- source_data$response_names
  subject <- factor(
    source_data$subject_levels[source_data$subject_code],
    levels = source_data$subject_levels
  )
  estimator <- source_data$estimator %||% "ancova"
  ci_method <- source_data$ci_method %||% "auto"
  n_boot <- source_data$n_boot %||% 999L
  seed <- .mc_rmcorr_pair_seed(source_data, x_var, y_var)

  dat <- data.frame(
    .x = response[, x_var],
    .y = response[, y_var],
    .subject = subject,
    check.names = FALSE
  )

  fit <- rmcorr(
    data = dat,
    response = c(".x", ".y"),
    subject = ".subject",
    na_method = "pairwise",
    conf_level = source_data$conf_level %||% info$conf_level %||% 0.95,
    estimator = estimator,
    ci_method = ci_method,
    n_boot = n_boot,
    seed = seed,
    keep_data = TRUE
  )
  fit$responses <- c(x_var, y_var)
  fit
}

# The seed the matrix bootstrap used for this pair. Directed estimates use the
# stored seed, and the others offset it by the position of the pair among the
# upper triangle pairs.
.mc_rmcorr_pair_seed <- function(source_data, x_var, y_var) {
  seed <- source_data$seed
  if (is.null(seed) || identical(source_data$estimator %||% "ancova", "weighted")) {
    return(seed)
  }
  vars <- source_data$response_names
  pos <- sort(match(c(x_var, y_var), vars))
  p <- length(vars)
  pairs <- which(t(upper.tri(matrix(0, p, p))), arr.ind = TRUE)
  i <- which(pairs[, 2L] == pos[[1L]] & pairs[, 1L] == pos[[2L]])
  .mc_seed_offset(seed, i - 1L)
}

# The estimate, interval and p-value stored on the matrix for cell [x, y], with
# the slope, degrees of freedom and counts of the rebuilt fit.
.mc_rmcorr_pair_summary <- function(info, x_var, y_var, fit) {
  M <- info$matrix
  inf <- info$inference
  pick <- function(m) if (is.null(m)) NA_real_ else m[x_var, y_var]
  fmt <- function(v) format(signif(v, digits = 4))
  lo <- pick(inf$lwr)
  hi <- pick(inf$upr)
  ci_text <- if (is.finite(lo) && is.finite(hi)) {
    sprintf(
      "[%s, %s] (%s%%%s)",
      fmt(lo), fmt(hi), format(100 * inf$conf_level),
      if (is.character(info$ci_method) && !is.na(info$ci_method)) paste(",", info$ci_method) else ""
    )
  } else {
    "Not stored"
  }
  out <- c(
    "Pair" = if (isTRUE(info$symmetric)) {
      sprintf("%s and %s", x_var, y_var)
    } else {
      sprintf("Row %s, column %s", x_var, y_var)
    },
    "Correlation" = fmt(M[x_var, y_var]),
    "Confidence interval" = ci_text,
    "P-value" = fmt(if (is.null(inf$p)) fit$p_value else pick(inf$p)),
    "Slope" = fmt(fit$slope),
    "Degrees of freedom" = fmt(fit$df),
    "Subjects" = as.character(fit$n_subjects),
    "Observations" = as.character(fit$n_obs)
  )
  out
}
