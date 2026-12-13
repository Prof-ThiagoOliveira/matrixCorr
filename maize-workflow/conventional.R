# A formula-based REML comparator for the same typical-visit targets.
conventional_reml <- function(data) {
  long <- maize_long(data)
  long$occasion <- factor(long$visit_id)
  fit <- lme4::lmer(height ~ method * occasion + (1 | plot_id) +
    (1 | plot_id:method) + (1 | plot_id:occasion), data = long, REML = TRUE)
  v <- as.data.frame(lme4::VarCorr(fit))
  variance <- setNames(v$vcov, v$grp)
  grid <- expand.grid(method = levels(long$method), occasion = levels(long$occasion))
  X <- model.matrix(~ method * occasion, grid)
  contrasts <- X[grid$method == "uav", , drop = FALSE] - X[grid$method == "manual", , drop = FALSE]
  bias <- drop(contrasts %*% lme4::fixef(fit))
  bias_var <- rowSums((contrasts %*% as.matrix(vcov(fit))) * contrasts)
  SB <- max(mean(bias^2 - bias_var), 0)
  denominator <- sum(variance) + SB
  planting <- data$planting[1L]
  rbind(maize_row("repeated_ccc", "ccc_rm_reml",
                 sum(variance[c("plot_id", "plot_id:occasion")]) / denominator, planting),
        maize_row("repeated_icc", "icc_rm_reml", variance[["plot_id"]] / denominator, planting))
}

conventional_maize <- function(data, matched_only = FALSE) {
  pooled <- rbind(maize_row("pooled", "r", cor(data$uav, data$manual)),
                  maize_row("ranks", "rho", cor(data$uav, data$manual, method = "spearman")))
  visit <- lapply(maize_groups(data, c("planting", "visit")), function(z) {
    rbind(maize_row("by_visit", "r", cor(z$uav, z$manual), z$planting[1L], z$visit[1L]),
          maize_row("ccc_by_visit", "ccc", metrica::CCC(z, obs = manual, pred = uav)$CCC,
                    z$planting[1L], z$visit[1L]))
  })
  repeated <- lapply(maize_groups(data, "planting"), function(z) {
    # Pearson correlation after removing the plot means gives the common-slope r.
    within <- maize_row("within_plot", "rmcorr",
      with(z, cor(uav - ave(uav, plot_id), manual - ave(manual, plot_id))), z$planting[1L])
    if (matched_only) return(within)
    model <- lme4::lmer(I(manual - uav) ~ 1 + (1 | plot_id), data = z, REML = FALSE)
    bias <- lme4::fixef(model)[1L]
    width <- 1.96 * sqrt(sum(as.data.frame(lme4::VarCorr(model))$vcov))
    agreement <- maize_row("repeated_ba", c("bias", "loa_lower", "loa_upper"),
      bias + c(0, -width, width), z$planting[1L])
    rbind(within, conventional_reml(z), agreement)
  })
  do.call(rbind, c(list(pooled), visit, repeated))
}
