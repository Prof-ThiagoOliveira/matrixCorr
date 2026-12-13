maize_protocol <- list(
  pooled = method_spec("pearson", ci = FALSE),
  ranks = method_spec("spearman", ci = FALSE),
  by_visit = method_spec("pearson", ci = FALSE, group_by = list(visit = c("planting", "visit"))),
  ccc_by_visit = method_spec("ccc", ci = FALSE, group_by = list(visit = c("planting", "visit"))),
  within_plot = method_spec("rmcorr", ci_method = "none", group_by = "planting"),
  repeated_ccc = method_spec("ccc_rm_reml", ci = TRUE, group_by = "planting",
    Dmat_type = "typical-visit", interaction = TRUE, vc_select = "none",
    include_subj_method = TRUE, include_subj_time = TRUE),
  repeated_ba = method_spec("ba_rm", group_by = "planting"),
  repeated_icc = method_spec("icc_rm_reml", ci = TRUE, group_by = "planting",
    type = "agreement", Dmat_type = "typical-visit", interaction = TRUE,
    vc_select = "none", include_subj_method = TRUE, include_subj_time = TRUE)
)

unified_maize <- function(data, methods = maize_protocol) {
  fit_methods(data, methods, vars = c("uav", "manual"),
              design = list(subject = "plot_id", time = "visit_id"))
}

unified_table <- function(data, methods = maize_protocol) {
  fits <- unified_maize(data, methods)
  rows <- tidy(fits)
  rows[c("name", "planting", "visit", "statistic", "estimate", "lwr", "upr")]
}

unified_profile <- function(fits, agreement = FALSE) {
  plot(fits, type = if (agreement) "agreement" else "estimates")
}
