# Report the same estimands and groupings from the conventional and direct tables.
maize_profile <- function(rows, agreement = FALSE) {
  rows$panel <- with(rows, ifelse(name %in% c("pooled", "ranks"), "Pooled association",
    ifelse(name == "by_visit", "Visit association", ifelse(name == "ccc_by_visit",
      "Visit concordance", ifelse(name == "within_plot", "Within-plot association",
        ifelse(name == "repeated_ccc", "Repeated concordance",
          ifelse(name == "repeated_icc", "Repeated reliability", "Manual minus UAV (cm)")))))))
  if (agreement) rows <- rows[rows$name == "repeated_ba", ]
  visit <- !is.na(rows$visit)
  rows$panel[visit] <- paste(rows$panel[visit], " / Planting", rows$planting[visit])
  rows$series <- ifelse(rows$name == "repeated_ba", rows$statistic, rows$name)
  rows$group <- ifelse(visit, format(rows$visit),
                       ifelse(is.na(rows$planting), rows$series, paste("Planting", rows$planting)))
  dodge <- ggplot2::position_dodge(width = 0.6, preserve = "single")
  ggplot2::ggplot(rows, ggplot2::aes(group, estimate, colour = series)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lwr, ymax = upr),
                          width = 0.18, position = dodge, na.rm = TRUE) +
    ggplot2::geom_point(position = dodge) +
    ggplot2::facet_wrap(ggplot2::vars(panel), scales = "free") +
    ggplot2::labs(x = NULL, y = "Estimate", colour = NULL,
                  caption = "Intervals, where reported, are pointwise.") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom",
                   axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
}
