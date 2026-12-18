.mc_rm_restricted_information <- function(subjects, whitened_design, bases, residual = NULL) {
  # In whitened coordinates the REML projection is I - QQ'.
  Q <- qr.Q(qr(whitened_design))
  p <- ncol(Q)
  for (i in seq_along(subjects)) {
    rows <- subjects[[i]]
    B <- bases(rows, i)
    gram <- crossprod(matrix(unlist(B, use.names = FALSE), nrow = length(rows)^2))
    block_q <- Q[rows, , drop = FALSE]
    applied <- lapply(B, function(b) b %*% block_q)
    applied_gram <- crossprod(matrix(unlist(applied, use.names = FALSE), nrow = length(block_q)))
    forms <- matrix(vapply(applied, function(a) as.numeric(crossprod(block_q, a)),
                           numeric(p^2)), nrow = p^2)
    block_info <- gram - 2 * applied_gram
    if (!is.null(residual)) {
      r <- residual[rows]
      block_score <- vapply(seq_along(B), function(j) {
        drop(crossprod(r, B[[j]] %*% r)) - sum(diag(B[[j]])) +
          sum(block_q * applied[[j]])
      }, numeric(1L))
    }
    if (i == 1L) {
      information <- block_info
      fixed_forms <- forms
      score <- if (is.null(residual)) NULL else block_score
    } else {
      information <- information + block_info
      fixed_forms <- fixed_forms + forms
      if (!is.null(residual)) score <- score + block_score
    }
  }
  list(information = (information + crossprod(fixed_forms)) / 2, score = score / 2)
}

.mc_rm_agreement_information <- function(panel, subjects, roots, whitened_design, residual,
                                         active, variances, fixed_vcov) {
  # Subjects with the same visits share their covariance root, so the
  # whitened bases are formed once per layout.
  codes <- paste(as.integer(panel$method), as.integer(panel$time))
  cache <- list()
  projected <- .mc_rm_restricted_information(subjects, whitened_design, function(rows, i) {
    layout <- paste(codes[rows], collapse = ";")
    whitened <- cache[[layout]]
    if (is.null(whitened)) {
      L <- t(roots[[i]])
      bases <- .mc_rm_avg_bases(panel$method[rows], panel$time[rows])[active]
      whitened <- lapply(bases, function(b) forwardsolve(L, t(forwardsolve(L, b))))
      cache[[layout]] <<- whitened
    }
    whitened
  }, residual)
  information <- projected$information
  score <- projected$score

  scale <- sqrt(diag(information))
  eig <- eigen(information / outer(scale, scale), symmetric = TRUE)
  identifiable <- eig$values > max(eig$values) * 1e-10
  # This factor gives the inverse information on the identifiable subspace.
  # Aliased components need no arbitrary allocation in a target variance.
  factor <- sweep(eig$vectors[, identifiable, drop = FALSE], 2L,
                  sqrt(eig$values[identifiable]), "/") / scale
  score_norm <- sqrt(sum(crossprod(factor, score)^2))
  boundary <- any(variances[active] <=
                    max(1e-10, sqrt(.Machine$double.eps) * max(variances[active])))
  if (boundary) {
    cli::cli_warn("A fitted variance component is near zero. Delta confidence intervals may be unreliable.")
  } else if (score_norm > 0.1) {
    cli::cli_warn(c(
      "The joint fit is away from a likelihood stationary point.",
      "i" = "Try increasing {.arg max_iter} or decreasing {.arg tol} for delta confidence intervals."
    ))
  }

  list(fixed_vcov = fixed_vcov, variance_factor = factor, scale = scale,
       null = eig$vectors[, !identifiable, drop = FALSE], score_norm = score_norm,
       boundary = boundary)
}

.mc_rm_agreement_gradient <- function(moments, weights, estimates, denominator, gradients) {
  db <- do.call(rbind, lapply(gradients, function(g) g["bias", ]))
  dv <- do.call(rbind, lapply(gradients, function(g) g["marginal", ]))
  dc <- do.call(rbind, lapply(gradients, function(g) g["covariance", ]))
  d_numerator <- 2 * drop(crossprod(weights, dc))
  d_denominator <- drop(crossprod(weights, dv + 2 * moments$bias * db))
  ccc <- (d_numerator - estimates$estimate * d_denominator) / denominator

  sd <- sqrt(moments$difference_variance)
  if (any(sd <= 0)) {
    cli::cli_abort("Delta confidence intervals require positive difference variances.")
  }
  d_sd <- (dv - 2 * dc) / (2 * sd)
  quantile_gradient <- function(q) {
    z <- (q - moments$bias) / sd
    density <- log(weights) + stats::dnorm(z, log = TRUE) - log(sd)
    mass <- exp(density - max(density))
    drop(crossprod(mass / sum(mass), db + z * d_sd))
  }
  rbind(ccc = ccc, lower_limit = quantile_gradient(estimates$lower_limit),
        upper_limit = quantile_gradient(estimates$upper_limit))
}

.mc_rm_agreement_ci <- function(result, inference, conf_level) {
  G <- do.call(rbind, result$estimates$.gradient)
  result$estimates$.gradient <- NULL
  p <- ncol(inference$fixed_vcov)
  fixed <- G[, seq_len(p), drop = FALSE]
  variance <- G[, -seq_len(p), drop = FALSE]

  scaled <- sweep(variance, 2L, inference$scale, "/")
  if (any(abs(scaled %*% inference$null) > 1e-8 * pmax(1, rowSums(abs(scaled))))) {
    if (!is.null(result$fit$car1)) {
      result$fit$car1$inference <- "unavailable"
      return(result)
    }
    cli::cli_abort("A confidence interval gradient is outside the identifiable covariance subspace.")
  }
  fixed_part <- fixed %*% t(chol(inference$fixed_vcov))
  variance_part <- variance %*% inference$variance_factor
  vcov <- tcrossprod(cbind(fixed_part, variance_part))
  se <- sqrt(diag(vcov))
  if (any(!is.finite(se))) {
    if (!is.null(result$fit$car1)) {
      result$fit$car1$inference <- "unavailable"
      return(result)
    }
    cli::cli_abort("The delta confidence intervals could not be estimated.")
  }

  estimates <- result$estimates
  ids <- rep(seq_len(nrow(estimates)), each = 3L)
  metrics <- rownames(G)
  values <- as.vector(t(as.matrix(estimates[c("estimate", "lower_limit", "upper_limit")])))
  half_width <- stats::qnorm((1 - conf_level) / 2, lower.tail = FALSE) * se
  lwr <- values - half_width
  upr <- values + half_width
  is_ccc <- metrics == "ccc"
  lwr[is_ccc] <- pmax(0, lwr[is_ccc])
  upr[is_ccc] <- pmin(1, upr[is_ccc])

  keys <- intersect(c("item1", "item2", "schedule", "scenario"), names(estimates))
  intervals <- data.frame(comparison = ids, estimates[ids, keys, drop = FALSE],
                          metric = metrics, estimate = values, se = se, lwr = lwr, upr = upr,
                          row.names = NULL)
  labels <- paste(ids, metrics, sep = ":")
  dimnames(vcov) <- list(labels, labels)
  attr(result, "ci") <- list(intervals = intervals, vcov = vcov, conf.level = conf_level,
                             ci.method = "wald-delta", score_norm = inference$score_norm,
                             boundary = inference$boundary)
  result
}
