.mc_rm_avg_plot_pairs <- function(pairs, panel, subjects, contrast) {
  # One number per subject and visit selects the readings of all subjects.
  n_visits <- nlevels(panel$time)
  subject <- as.integer(panel$subject)
  key <- (subject - 1) * n_visits + as.integer(panel$time)
  id <- match(names(pairs), names(subjects))
  readings <- vapply(1:2, function(method) {
    visits <- lapply(pairs, `[[`, method)
    wanted <- (rep(id, lengths(visits)) - 1) * n_visits + unlist(visits, use.names = FALSE)
    rows <- which(as.integer(panel$method) == method & key %in% wanted)
    vapply(split(panel$response[rows], factor(subject[rows], levels = id)), mean, numeric(1L))
  }, numeric(length(pairs)))
  readings <- matrix(readings, nrow = 2L, byrow = TRUE)
  data.frame(mean = colMeans(readings), difference = drop(contrast %*% readings),
             row.names = NULL)
}

.mc_rm_visit_plot_pairs <- function(panel, time, contrast) {
  selected <- which(as.integer(panel$time) %in% time)
  keys <- paste(as.integer(panel$subject[selected]), as.integer(panel$time[selected]), sep = ":")
  first <- as.integer(panel$method[selected]) == 1L
  partner <- match(keys[first], keys[!first])
  y1 <- panel$response[selected[first][!is.na(partner)]]
  y2 <- panel$response[selected[!first][partner[!is.na(partner)]]]
  data.frame(mean = (y1 + y2) / 2, difference = contrast[1L] * y1 + contrast[2L] * y2)
}

.mc_rm_difference_label <- function(estimates, mode) {
  items <- c(estimates$item1[1L], estimates$item2[1L])
  if (mode == 2L) items <- rev(items)
  sprintf("Difference (%s - %s)", items[1L], items[2L])
}

.mc_rm_plot_dispatch <- function(x, estimates, labels, points, moments, title, type) {
  type <- .mc_match_arg(type, c("auto", "bland-altman", "difference", "ccc", "summary"))
  ci <- attr(x, "ci", exact = TRUE)
  if (type == "summary") {
    return(.mc_rm_agreement_plot(estimates, labels, x$loa_level, title, ci, x$mode))
  }

  has_pairs <- vapply(points, function(p) !is.null(p) && nrow(p) > 0L, logical(1L))
  if (type == "auto") type <- if (all(has_pairs)) "bland-altman" else "difference"
  estimates$comparison <- factor(seq_len(nrow(estimates)))
  if (!is.null(ci)) {
    ci$intervals$comparison <- factor(ci$intervals$comparison,
                                      levels = levels(estimates$comparison))
  }

  p <- if (type == "ccc") {
    .mc_rm_plot_ccc(estimates, labels, ci)
  } else {
    .mc_rm_plot_differences(x, estimates, labels, points, has_pairs, moments, ci, type)
  }
  p + ggplot2::labs(title = title) + ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0))
}

.mc_rm_plot_ccc <- function(estimates, labels, ci) {
  rows <- seq_len(nrow(estimates))
  estimates$position <- rev(rows)
  p <- ggplot2::ggplot(estimates, ggplot2::aes(x = .data$estimate, y = .data$position))
  if (!is.null(ci)) {
    bounds <- ci$intervals[ci$intervals$metric == "ccc", ]
    bounds$position <- estimates$position[match(bounds$comparison, estimates$comparison)]
    p <- p + ggplot2::geom_segment(
      data = bounds, ggplot2::aes(x = .data$lwr, xend = .data$upr, yend = .data$position),
      linewidth = 0.8, colour = "#225B6B"
    ) + ggplot2::labs(subtitle = sprintf("%g%% confidence intervals", 100 * ci$conf.level))
  }
  p + ggplot2::geom_point(size = 2.8, colour = "#225B6B") +
    ggplot2::scale_y_continuous(
      breaks = rows, labels = rev(labels), expand = ggplot2::expansion(add = 0.5)
    ) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Lin's CCC", y = NULL)
}

.mc_rm_plot_differences <- function(x, estimates, labels, points, has_pairs, moments, ci, type) {
  ba <- type == "bland-altman"
  if (ba && !any(has_pairs)) {
    .mc_abort("This result has no observed pairs for a Bland-Altman plot. Use type = \"difference\".")
  }
  difference <- .mc_rm_difference_label(estimates, x$mode)
  if (ba) {
    estimates <- estimates[has_pairs, , drop = FALSE]
    observed <- do.call(rbind, Map(function(data, comparison) {
      data$comparison <- comparison
      data
    }, points[has_pairs], estimates$comparison))
  }
  p <- ggplot2::ggplot()
  caption <- "Solid reference line shows bias. Dashed lines show limits of agreement."
  subtitle <- sprintf("%g%% limits of agreement", 100 * x$loa_level)
  if (!is.null(ci)) {
    bands <- ci$intervals[ci$intervals$metric != "ccc" &
                            ci$intervals$comparison %in% estimates$comparison, ]
    p <- if (ba) {
      p + ggplot2::geom_rect(
        data = bands, ggplot2::aes(ymin = .data$lwr, ymax = .data$upr),
        xmin = -Inf, xmax = Inf, fill = "#D8E8EA"
      )
    } else {
      p + ggplot2::geom_rect(
        data = bands, ggplot2::aes(xmin = .data$lwr, xmax = .data$upr),
        ymin = 0, ymax = Inf, fill = "#D8E8EA"
      )
    }
    subtitle <- sprintf("%s with %g%% endpoint confidence intervals", subtitle, 100 * ci$conf.level)
    caption <- "Solid reference line shows bias. Shading shows confidence intervals for the dashed limits."
  }
  if (ba) {
    visit <- inherits(x, "agreement_rm_visit")
    x_label <- if (visit) "Mean of the two readings" else "Mean of the two subject averages"
    points_note <- if (visit) {
      "Points show observed pairs. Fitted lines use the selected visit weights."
    } else "Each point shows one subject."
    caption <- paste(points_note, caption, sep = "\n")
    p <- p + ggplot2::geom_hline(yintercept = 0, colour = "grey60", linetype = "dotted") +
      ggplot2::geom_point(
        data = observed, ggplot2::aes(x = .data$mean, y = .data$difference),
        colour = "grey30", size = 1.7, alpha = 0.65
      ) +
      ggplot2::geom_hline(data = estimates, ggplot2::aes(yintercept = .data$bias),
                          colour = "#225B6B") +
      ggplot2::geom_hline(data = estimates, ggplot2::aes(yintercept = .data$lower_limit),
                          colour = "#225B6B", linetype = "dashed") +
      ggplot2::geom_hline(data = estimates, ggplot2::aes(yintercept = .data$upper_limit),
                          colour = "#225B6B", linetype = "dashed") +
      ggplot2::labs(x = x_label, y = difference)
  } else {
    density <- do.call(rbind, Map(.mc_rm_plot_density, moments, estimates$comparison))
    p <- p + ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = "dotted") +
      ggplot2::geom_line(data = density, ggplot2::aes(x = .data$value, y = .data$density),
                         colour = "grey30", linewidth = 0.8) +
      ggplot2::geom_vline(data = estimates, ggplot2::aes(xintercept = .data$bias),
                          colour = "#225B6B") +
      ggplot2::geom_vline(data = estimates, ggplot2::aes(xintercept = .data$lower_limit),
                          colour = "#225B6B", linetype = "dashed") +
      ggplot2::geom_vline(data = estimates, ggplot2::aes(xintercept = .data$upper_limit),
                          colour = "#225B6B", linetype = "dashed") +
      ggplot2::labs(x = difference, y = "Fitted density")
  }

  p + ggplot2::facet_wrap(
    ggplot2::vars(comparison = .data$comparison), ncol = if (ba) 2L else 1L,
    labeller = ggplot2::as_labeller(setNames(labels, levels(estimates$comparison)))
  ) + ggplot2::labs(subtitle = subtitle, caption = caption)
}

.mc_rm_plot_density <- function(moments, comparison) {
  moments <- moments[moments$weight > 0, , drop = FALSE]
  sd <- sqrt(moments$difference_variance)
  if (any(!is.finite(sd) | sd <= 0)) {
    .mc_abort("A fitted density requires positive difference variances.")
  }
  grid <- seq(min(moments$bias - 4 * sd), max(moments$bias + 4 * sd), length.out = 401L)
  density <- numeric(length(grid))
  for (i in seq_along(sd)) {
    density <- density + moments$weight[i] * stats::dnorm(grid, moments$bias[i], sd[i])
  }
  data.frame(value = grid, density = density, comparison = comparison)
}
