standalone_maize <- function(data, matched_only = FALSE) {
  heights <- data[c("uav", "manual")]
  pooled <- rbind(maize_row("pooled", "r", pearson_corr(heights)[1L, 2L]),
                  maize_row("ranks", "rho", spearman_rho(heights)[1L, 2L]))
  visit <- lapply(maize_groups(data, c("planting", "visit")), function(z) {
    heights <- z[c("uav", "manual")]
    rbind(maize_row("by_visit", "r", pearson_corr(heights)[1L, 2L], z$planting[1L], z$visit[1L]),
          maize_row("ccc_by_visit", "ccc", ccc(heights)[1L, 2L], z$planting[1L], z$visit[1L]))
  })
  repeated <- lapply(maize_groups(data, "planting"), function(z) {
    planting <- z$planting[1L]
    within <- rmcorr(z, c("uav", "manual"), "plot_id", ci_method = "none")
    result <- maize_row("within_plot", "rmcorr", within$estimate, planting)
    if (matched_only) return(result)
    long <- maize_long(z)
    ccc_fit <- ccc_rm_reml(long, "height", "plot_id", "method", "visit_id", ci = TRUE,
      Dmat_type = "typical-visit", interaction = TRUE, vc_select = "none",
      include_subj_method = TRUE, include_subj_time = TRUE)
    icc_fit <- icc_rm_reml(long, "height", "plot_id", "method", "visit_id", type = "agreement",
      ci = TRUE, Dmat_type = "typical-visit", interaction = TRUE, vc_select = "none",
      include_subj_method = TRUE, include_subj_time = TRUE)
    ba_fit <- ba_rm(long, "height", "plot_id", "method", "visit_id")
    ba_ci <- ci(ba_fit)
    agreement <- maize_row("repeated_ba", c("bias", "loa_lower", "loa_upper"),
      c(ba_fit$mean.diffs, ba_fit$lower.limit, ba_fit$upper.limit), planting,
      lwr = c(ba_ci$bias["lwr"], ba_ci$loa_low["lwr"], ba_ci$loa_up["lwr"]),
      upr = c(ba_ci$bias["upr"], ba_ci$loa_low["upr"], ba_ci$loa_up["upr"]))
    rbind(result, maize_row("repeated_ccc", "ccc_rm_reml", ccc_fit$est[1L, 2L], planting,
                           lwr = ccc_fit$lwr.ci[1L, 2L], upr = ccc_fit$upr.ci[1L, 2L]),
          agreement, maize_row("repeated_icc", "icc_rm_reml", icc_fit$est[1L, 2L], planting,
                              lwr = icc_fit$lwr.ci[1L, 2L], upr = icc_fit$upr.ci[1L, 2L]))
  })
  do.call(rbind, c(list(pooled), visit, repeated))
}
