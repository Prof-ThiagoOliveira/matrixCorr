.mc_car1_elapsed <- function(data, elapsed, decay, ar, finite = TRUE) {
  if (length(decay) != 1L || !is.numeric(decay) || is.nan(decay) ||
      (!is.na(decay) && (!is.finite(decay) || decay <= 0))) {
    abort_bad_arg("decay", message = "must be positive and finite, or NA to estimate it.")
  }
  if (ar != "car1") {
    if (!is.null(elapsed) || !is.na(decay)) {
      abort_bad_arg("elapsed", message = "and decay apply to ar = \"car1\".")
    }
    return(NULL)
  }
  check_scalar_character(elapsed, arg = "elapsed")
  check_required_cols(data, elapsed, df_arg = "data")
  values <- data[[elapsed]]
  if (!is.numeric(values) || (finite && any(!is.finite(values)))) {
    abort_bad_arg("elapsed", message = "must name a numeric column with finite elapsed times for retained readings.")
  }
  as.double(values)
}

.mc_car1_correlation <- function(series, elapsed, decay, derivative = FALSE) {
  same <- outer(series, series, `==`)
  distance <- abs(outer(elapsed, elapsed, "-"))
  correlation <- exp(-decay * distance)
  if (derivative) {
    lag <- decay * distance
    correlation <- -lag * correlation
    correlation[is.infinite(lag)] <- 0
  }
  correlation[!same] <- 0
  correlation
}

.mc_car1_blocks <- function(X, y, subject, series, elapsed, groups, decay,
                             max_iter, tol, inference = FALSE,
                             estimator = "continuous-time repeated measures",
                             pair = NULL) {
  max_iter <- check_scalar_int_pos(max_iter, arg = "max_iter")
  check_scalar_nonneg(tol, arg = "tol", strict = TRUE)
  if (any(!is.finite(elapsed))) abort_bad_arg("elapsed", message = "must be finite for retained readings.")
  if (nrow(X) <= ncol(X) || qr(X)$rank != ncol(X)) {
    .mc_abort("The continuous-time fixed-effects design has insufficient rank or residual degrees of freedom.")
  }
  series_id <- interaction(subject, series, drop = TRUE)
  gaps <- unlist(lapply(split(elapsed, series_id), function(u) diff(sort(u))), use.names = FALSE)
  if (any(!is.finite(gaps) | gaps <= 0)) {
    abort_bad_arg("elapsed", message = "must be distinct within each continuous-time residual series.")
  }
  estimated <- is.na(decay)
  if (estimated && !length(gaps)) {
    .mc_abort("Continuous-time decay is unidentified because there are no within-series gaps.")
  }
  storage.mode(groups) <- "integer"
  cache <- mc_car1_cache_cpp(X, y, as.integer(subject), as.integer(series), elapsed, groups)
  k <- ncol(groups)
  unit <- if (estimated) stats::median(gaps) else 1
  rate_bounds <- if (estimated) c(log(1e-5) + log(unit) - log(max(gaps)),
                                 log(35) + log(unit) - log(min(gaps))) else NULL
  lower <- c(rep(0, k), rate_bounds[1L])
  upper <- c(rep(log1p(1e7), k), rate_bounds[2L])
  evaluate <- function(theta) {
    rate <- if (estimated) exp(theta[k + 1L] - log(unit)) else decay
    mc_car1_profile_cpp(cache, expm1(theta[seq_len(k)]), rate)
  }
  objective <- function(theta) {
    value <- evaluate(theta)$loglik
    if (is.null(value) || !is.finite(value)) return(1e20)
    -value / length(y)
  }
  starts <- if (estimated) log(c(0.25, 1, 4)) else list(NULL)
  candidates <- lapply(starts, function(start) {
    initial <- c(rep(log1p(0.35), k), start)
    stats::optim(initial, objective, method = "L-BFGS-B", lower = lower, upper = upper,
                 control = list(maxit = max_iter, factr = 1e3, pgtol = min(tol, 1e-7),
                                ndeps = rep(1e-5, length(initial))))
  })
  opt <- candidates[[which.min(vapply(candidates, `[[`, numeric(1L), "value"))]]
  fit <- evaluate(opt$par)
  if (!length(fit)) {
    .mc_abort_covariance(
      structure = "CAR(1)",
      estimator = estimator,
      reason = "the Gaussian restricted maximum-likelihood objective could not be evaluated",
      pair = pair
    )
  }
  score <- vapply(seq_along(opt$par), function(i) {
    left <- right <- opt$par
    left[i] <- max(lower[i], left[i] - 1e-5)
    right[i] <- min(upper[i], right[i] + 1e-5)
    gradient <- (objective(right) - objective(left)) / (right[i] - left[i])
    if (left[i] == opt$par[i]) gradient <- min(gradient, 0)
    if (right[i] == opt$par[i]) gradient <- max(gradient, 0)
    gradient
  }, 0.0)
  score_norm <- max(abs(score))
  converged <- opt$convergence == 0L && score_norm <= max(2e-5, tol)
  if (!isTRUE(converged)) {
    .mc_abort_covariance(
      structure = "CAR(1)",
      estimator = estimator,
      reason = "Gaussian restricted maximum-likelihood optimisation did not converge",
      pair = pair
    )
  }
  rate <- if (estimated) exp(opt$par[k + 1L] - log(unit)) else decay
  variances <- c(expm1(opt$par[seq_len(k)]) * fit$sigma2_error, fit$sigma2_error)
  fit$beta <- as.numeric(fit$beta)
  fit$variances <- variances
  fit$decay <- rate
  if (estimated || inference) {
    fit$inference <- .mc_car1_information(X, subject, series, elapsed, groups,
                                         variances, rate, estimated, fit$varFix)
  }
  weak <- estimated && (min(abs(opt$par[k + 1L] - rate_bounds)) < 1e-3 ||
                        !fit$inference$decay_identifiable || fit$inference$decay_se > 2)
  boundary <- any(opt$par[seq_len(k)] <= 1e-7 |
                    opt$par[seq_len(k)] >= log1p(1e7) - 1e-7)
  status <- if (!converged) "not_converged" else if (weak) {
    "weak_decay_identification"
  } else if (boundary) "variance_boundary" else "ok"
  fit$car1 <- list(decay = rate, decay_estimated = estimated, half_life = log(2) / rate,
                   criterion = "Gaussian REML", logLik = fit$loglik,
                   converged = converged, score_norm = score_norm, status = status,
                   inference = if (!inference) "not_requested" else if (status == "ok") {
                     "available"
                   } else "unavailable")
  if (!is.null(fit$inference)) {
    fit$inference$score_norm <- score_norm
    fit$inference$boundary <- boundary
  }
  if (weak) {
    cli::cli_warn("Continuous-time Gaussian REML fit status: {status}.")
  }
  fit
}

.mc_car1_bases <- function(groups, series, elapsed, decay) {
  groups <- lapply(seq_len(ncol(groups)), function(k) outer(groups[, k], groups[, k], `==`))
  c(groups, list(.mc_car1_correlation(series, elapsed, decay)))
}

.mc_car1_information <- function(X, subject, series, elapsed, groups, variances, decay,
                                 estimated, fixed_vcov) {
  k <- length(variances) + estimated
  subjects <- split(seq_len(nrow(X)), subject)
  whitened <- X
  transformed <- lapply(subjects, function(rows) {
    bases <- .mc_car1_bases(groups[rows, , drop = FALSE], series[rows], elapsed[rows], decay)
    V <- Reduce(`+`, Map(`*`, bases, variances))
    L <- t(chol(V))
    if (estimated) {
      bases[[k]] <- variances[length(variances)] *
        .mc_car1_correlation(series[rows], elapsed[rows], decay, derivative = TRUE)
    }
    whitened[rows, ] <<- forwardsolve(L, X[rows, , drop = FALSE])
    lapply(bases, function(B) forwardsolve(L, t(forwardsolve(L, B))))
  })
  info <- .mc_rm_restricted_information(
    subjects, whitened, function(rows, i) transformed[[i]]
  )$information
  scale <- sqrt(diag(info))
  scale[scale == 0] <- 1
  eig <- eigen(info / outer(scale, scale), symmetric = TRUE)
  keep <- eig$values > max(eig$values) * 1e-10
  factor <- sweep(eig$vectors[, keep, drop = FALSE], 2L, sqrt(eig$values[keep]), "/") / scale
  null <- eig$vectors[, !keep, drop = FALSE]
  list(fixed_vcov = fixed_vcov, variance_factor = factor, scale = scale, null = null,
       decay_identifiable = !estimated || all(abs(null[k, ]) < 1e-7),
       decay_se = if (estimated) sqrt(sum(factor[k, ]^2)) else NA_real_,
       score_norm = NA_real_, boundary = FALSE)
}

.mc_car1_joint <- function(X, y, subject, method, time, elapsed, decay, include_method,
                           include_time, max_iter, tol, ci,
                           estimator = "ccc_rm_reml", pair = NULL) {
  groups <- cbind(subject = rep(1L, length(y)),
                  subject_method = if (include_method) method,
                  subject_time = if (include_time) time)
  fit <- .mc_car1_blocks(X, y, subject, method, elapsed, groups, decay, max_iter, tol, ci,
                         estimator = estimator, pair = pair)
  active <- c(1L, if (include_method) 2L, if (include_time) 3L, 4L)
  v <- numeric(4L)
  v[active] <- fit$variances
  fields <- c("sigma2_subject", "sigma2_subject_method", "sigma2_subject_time", "sigma2_error")
  c(fit, as.list(setNames(v[1:3], fields[1:3])),
    list(include_subj_method = include_method, include_subj_time = include_time,
         ar1_pairs = NA_integer_))
}

.mc_car1_legacy_ccc <- function(fit, X, subject, method, time, elapsed, Laux,
                                time_weights, single, ci, conf_level, ci_mode, sb_zero_tol) {
  groups <- cbind(rep(1L, length(subject)),
                  if (fit$include_subj_method) method, if (fit$include_subj_time) time)
  blocks <- split(seq_along(subject), subject)
  series <- split(seq_along(subject), interaction(subject, method, drop = TRUE))
  weights <- lapply(series, function(rows) {
    w <- if (is.null(time_weights)) rep(1, length(rows)) else time_weights[time[rows]]
    if (sum(w) == 0) w[] <- 1
    w / sum(w)
  })
  g <- if (!length(time)) 0 else if (single) 1 else mean(vapply(weights, function(w) sum(w^2), 0.0))
  A <- Laux$L %*% Laux$Dm %*% t(Laux$L)
  # S_B averages squared differences over ordered method pairs; L holds each
  # unordered pair once.
  n_ordered <- 2 * ncol(Laux$L)
  get_ccc <- function(beta, v, rate, beta_cov = NULL) {
    if (is.null(beta_cov)) {
      precision <- lapply(blocks, function(rows) {
        Vi <- Reduce(`+`, Map(`*`, v, .mc_car1_bases(groups[rows, , drop = FALSE],
                                                     method[rows], elapsed[rows], rate)))
        Xi <- X[rows, , drop = FALSE]
        crossprod(Xi, solve(Vi, Xi))
      })
      beta_cov <- solve(Reduce(`+`, precision))
    }
    sb <- max(0, (drop(crossprod(beta, A %*% beta)) - sum(diag(A %*% beta_cov))) / n_ordered)
    if (sb <= sb_zero_tol) sb <- 0
    e <- if (single) 1 else mean(vapply(seq_along(series), function(i) {
      rows <- series[[i]]
      w <- weights[[i]]
      C <- .mc_car1_correlation(method[rows], elapsed[rows], rate)
      drop(crossprod(w, C %*% w))
    }, 0.0))
    numerator <- v[1L] + if (fit$include_subj_time) g * v[length(v) - 1L] else 0
    method_var <- if (fit$include_subj_method) v[2L] else 0
    c(ccc = numerator / (numerator + method_var + sb + e * v[length(v)]), SB = sb)
  }
  point <- get_ccc(fit$beta, fit$variances, fit$decay, fit$varFix)
  fit$ccc <- unname(point["ccc"])
  fit$SB <- unname(point["SB"])
  fit$se_ccc <- NA_real_
  if (ci && fit$car1$inference == "available") {
    p <- length(fit$beta)
    k <- length(fit$variances)
    theta <- c(fit$beta, fit$variances, if (fit$car1$decay_estimated) log(fit$decay))
    objective <- function(z, beta_cov) {
      rate <- if (fit$car1$decay_estimated) exp(z[length(z)]) else fit$decay
      get_ccc(z[seq_len(p)], z[p + seq_len(k)], rate, beta_cov)[1L]
    }
    gradient <- vapply(seq_along(theta), function(i) {
      h <- 1e-5 * max(abs(theta[i]), 0.01)
      if (i > p && i <= p + k) h <- min(h, theta[i] / 2)
      step <- numeric(length(theta))
      step[i] <- h
      beta_cov <- if (i <= p) fit$varFix
      (objective(theta + step, beta_cov) - objective(theta - step, beta_cov)) / (2 * h)
    }, 0.0)
    fit$se_ccc <- .mc_car1_delta(gradient, fit$inference)
    if (!is.finite(fit$se_ccc)) fit$car1$inference <- "unavailable"
  }
  if (ci_mode == 3L) {
    interval <- compute_ci_fisher_from_se(fit$ccc, fit$se_ccc, conf_level)
    fit$lwr <- interval[1L]
    fit$upr <- interval[2L]
    fit$ci_method <- "fisher-z"
    return(fit)
  }
  raw <- compute_ci_from_se(fit$ccc, fit$se_ccc, conf_level)
  logit <- compute_ci_logit_from_se(fit$ccc, fit$se_ccc, conf_level)
  distance <- min(fit$ccc, 1 - fit$ccc)
  use_logit <- all(is.finite(logit)) &&
    (ci_mode == 1L || (ci_mode == 2L &&
      (distance < 0.1 || raw[1L] <= 1e-6 || raw[2L] >= 1 - 1e-6 ||
        fit$se_ccc < 0.5 * distance)))
  interval <- if (use_logit) logit else raw
  fit$lwr <- interval[1L]
  fit$upr <- interval[2L]
  fit$ci_method <- if (use_logit) "wald-logit" else "wald-raw"
  fit
}

.mc_car1_delta <- function(gradient, information) {
  p <- ncol(information$fixed_vcov)
  g <- gradient[-seq_len(p)]
  scaled <- g / information$scale
  if (any(abs(crossprod(scaled, information$null)) > 1e-7 * max(1, sum(abs(scaled))))) {
    return(NA_real_)
  }
  b <- gradient[seq_len(p)]
  sqrt(drop(crossprod(b, information$fixed_vcov %*% b)) +
         sum(crossprod(g, information$variance_factor)^2))
}

.mc_car1_ba <- function(response, subject, method, time, elapsed, decay,
                        include_slope, max_iter, tol, conf_level, multiplier,
                        pair_label = NULL) {
  key <- paste(subject, time, sep = ":")
  if (anyDuplicated(data.frame(key, method))) {
    .mc_abort("Duplicate subject-method-visit rows are not supported for continuous-time Bland-Altman.")
  }
  first <- which(method == 1L)
  second <- which(method == 2L)
  partner <- match(key[first], key[second])
  keep <- !is.na(partner)
  first <- first[keep]
  second <- second[partner[keep]]
  if (length(first) < 2L) .mc_abort("At least two matched differences are required.")
  u <- elapsed[first]
  if (any(!is.finite(u) | !is.finite(elapsed[second]) | u != elapsed[second])) {
    abort_bad_arg("elapsed", message = paste(
      "must agree across the two readings in each matched pair.",
      "Supply a common pair time using `pair_elapsed` when reading timestamps differ."
    ))
  }
  pair_mean <- response[first] / 2 + response[second] / 2
  differences <- response[second] - response[first]
  mean_scale <- if (include_slope) ba_rm_slope_scale_cpp(pair_mean)$s_m_star
  X <- cbind(intercept = rep(1, length(first)),
             if (include_slope) (pair_mean - mean(pair_mean)) / mean_scale)
  group <- matrix(1L, length(first), 1L)
  fit <- .mc_car1_blocks(X, differences, subject[first], group[, 1L], u, group,
                         decay, max_iter, tol, inference = TRUE,
                         estimator = "ba_rm", pair = pair_label)
  bias <- fit$beta[1L]
  sd <- sqrt(sum(fit$variances))
  endpoints <- bias + c(-1, 0, 1) * multiplier * sd
  se <- rep(NA_real_, 3L)
  if (fit$car1$inference == "available") {
    # One future difference has marginal residual correlation one.
    db <- c(1, rep(0, ncol(X) - 1L))
    se <- vapply(c(-1, 0, 1), function(sign) {
      gradient <- c(db, rep(sign * multiplier / (2 * sd), 2L),
                    if (fit$car1$decay_estimated) 0)
      .mc_car1_delta(gradient, fit$inference)
    }, 0.0)
    if (anyNA(se)) fit$car1$inference <- "unavailable"
  }
  z <- stats::qnorm((1 - conf_level) / 2, lower.tail = FALSE)
  lwr <- endpoints - z * se
  upr <- endpoints + z * se
  list(residual_model = "car1", fit = list(
    n_pairs = length(first), n_subjects = length(unique(subject[first])),
    pairs_mean = pair_mean, pairs_diff = differences,
    bias_mu0 = bias, beta_slope = if (include_slope) fit$beta[2L] / mean_scale else NA_real_,
    beta_center_reference_mean = if (include_slope) mean(pair_mean) else NA_real_,
    sd_loa = sd, loa_lower = endpoints[1L], loa_upper = endpoints[3L],
    bias_lwr = lwr[2L], bias_upr = upr[2L], loa_lower_lwr = lwr[1L],
    loa_lower_upr = upr[1L], loa_upper_lwr = lwr[3L], loa_upper_upr = upr[3L],
    sigma2_subject = fit$variances[1L], sigma2_resid = fit$variances[2L],
    ar1_rho = NA_real_, ar1_estimated = FALSE, car1 = fit$car1
  ))
}
