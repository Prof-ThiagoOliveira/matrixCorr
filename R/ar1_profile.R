.mc_ar1_profile_summary <- function(profile, rho, bounds, level) {
  profile <- profile[is.finite(profile$loglik), , drop = FALSE]
  profile <- profile[order(profile$rho), , drop = FALSE]
  rownames(profile) <- NULL
  profile$loglik_drop <- max(profile$loglik) - profile$loglik
  profile$supported <- profile$loglik_drop <= stats::qchisq(level, df = 1) / 2
  support <- range(profile$rho[profile$supported])
  # A flat profile has no preferred bound, whichever value rounding selects.
  interior <- profile$loglik_drop[pmin(abs(profile$rho - bounds[[1L]]),
                                       abs(profile$rho - bounds[[2L]])) > 0.005]
  at_bound <- min(abs(rho - bounds)) <= 1e-5 && (!length(interior) || min(interior) > 1e-8)
  weak <- diff(support) >= 0.5 || any(abs(support - bounds) <= 1e-5)
  status <- if (at_bound) "search bound reached" else if (weak) "weakly identified" else "ok"
  list(status = status, bounds = bounds, support = support, level = level,
       profile = profile)
}
