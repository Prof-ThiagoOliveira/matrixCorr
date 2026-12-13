maize_row <- function(name, statistic, estimate, planting = NA_integer_,
                      visit = as.Date(NA), lwr = NA_real_, upr = NA_real_) {
  data.frame(name, planting, visit, statistic, estimate = unname(estimate),
             lwr = unname(lwr), upr = unname(upr))
}

maize_groups <- function(data, variables) split(data, data[variables], drop = TRUE)

maize_long <- function(data) {
  key <- data[c("plot_id", "visit_id")]
  rbind(transform(key, method = factor("uav", c("uav", "manual")), height = data$uav),
        transform(key, method = factor("manual", c("uav", "manual")), height = data$manual))
}
