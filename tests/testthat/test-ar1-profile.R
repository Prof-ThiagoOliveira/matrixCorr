ar1_profile_panel <- function(rho, n_subjects = 35L, n_visits = 30L) {
  set.seed(21)
  panel <- expand.grid(visit = seq_len(n_visits), subject = seq_len(n_subjects),
                       method = c("A", "B"))
  root <- chol(rho^abs(outer(seq_len(n_visits), seq_len(n_visits), "-")))
  panel$value <- rep(rnorm(n_subjects, sd = 0.3), each = n_visits, times = 2) +
    as.numeric(t(root) %*% matrix(rnorm(nrow(panel)), n_visits)) + (panel$method == "B") / 2
  panel
}

ar1_profile_dense_reml <- function(y, X, subject, covariance) {
  pieces <- lapply(split(seq_along(y), subject), function(rows) {
    root <- chol(covariance(rows))
    list(whitened = forwardsolve(t(root), cbind(X[rows, , drop = FALSE], y[rows])),
         logdet = 2 * sum(log(diag(root))))
  })
  design <- do.call(rbind, lapply(pieces, "[[", "whitened"))
  fixed <- design[, seq_len(ncol(X)), drop = FALSE]
  rss <- sum(qr.resid(qr(fixed), design[, ncol(design)])^2)
  -0.5 * ((length(y) - ncol(X)) * log(2 * pi) +
            sum(vapply(pieces, "[[", 0.0, "logdet")) +
            2 * sum(log(diag(chol(crossprod(fixed))))) + rss)
}

test_that("discrete AR(1) profiles can recover strong positive and negative correlation", {
  for (rho in c(-0.98, 0.98)) {
    d <- ar1_profile_panel(rho)
    ba <- ba_rm(d, "value", "subject", "method", "visit", ar = "ar1")
    expect_true(sign(rho) * ba$ar1_rho > 0.95)
    a <- subset(d, method == "A")
    differences <- subset(d, method == "B")$value - a$value
    X <- matrix(1, nrow(a), 1)
    profile <- ba$ar1_profile$profile
    edge <- profile[which.min(abs(profile$rho - sign(rho) * 0.99)), ]
    expect_equal(edge$rho, sign(rho) * 0.99)
    dense <- ar1_profile_dense_reml(differences, X, a$subject, function(rows) {
      edge$sigma2_subject + edge$sigma2_resid *
        edge$rho ^ abs(outer(a$visit[rows], a$visit[rows], "-"))
    })
    expect_equal(edge$loglik, dense, tolerance = 1e-6)

    ccc <- ccc_rm_reml(d, "value", "subject", "method", "visit", ar = "ar1",
                      vc_select = "none", include_subj_method = FALSE, include_subj_time = FALSE)
    expect_true(sign(rho) * attr(ccc, "ar_rho")[1, 2] > 0.95)
    profile <- attr(ccc, "ar1_profile")[[1, 2]]$profile
    edge <- profile[which.min(abs(profile$rho - sign(rho) * 0.99)), ]
    expect_equal(edge$rho, sign(rho) * 0.99)
    X <- model.matrix(~ method + factor(visit), d)
    dense <- ar1_profile_dense_reml(d$value, X, d$subject, function(rows) {
      same_method <- outer(d$method[rows], d$method[rows], "==")
      edge$sigma2_subject + edge$sigma2_resid * same_method *
        edge$rho ^ abs(outer(d$visit[rows], d$visit[rows], "-"))
    })
    expect_equal(edge$loglik, dense, tolerance = 1e-6)
  }
})

test_that("the sampled AR(1) likelihood distinguishes flat profiles and search bounds", {
  profile <- data.frame(rho = c(-0.99, -0.5, 0, 0.5, 0.99), loglik = c(-8, -1, 0, -1, -8))
  broad <- .mc_ar1_profile_summary(profile, 0, c(-0.99, 0.99), 0.95)
  expect_identical(broad$status, "weakly identified")
  expect_equal(broad$support, c(-0.5, 0.5))
  d <- ar1_profile_panel(0.9995)
  expect_warning(ba <- ba_rm(d, "value", "subject", "method", "visit", ar = "ar1"),
                 "search bound reached")
  expect_equal(ba$ar1_rho, 0.99)
  expect_true(all(is.na(ba$CI.lines)))
  expect_true(all(is.finite(ba$lines)))
  expect_warning(
    ccc <- ccc_rm_reml(d, "value", "subject", "method", "visit", ar = "ar1", ci = TRUE,
                      vc_select = "none", include_subj_method = FALSE, include_subj_time = FALSE),
    "search bound reached"
  )
  expect_equal(attr(ccc, "ar_rho")[1, 2], 0.99)
  expect_true(is.finite(ccc$est[1, 2]))
  expect_true(is.na(ccc$lwr.ci[1, 2]) && is.na(ccc$upr.ci[1, 2]))

  short <- ar1_profile_panel(0.5, n_subjects = 50L, n_visits = 2L)
  expect_warning(weak <- ba_rm(short, "value", "subject", "method", "visit", ar = "ar1"),
                 "weakly identified")
  expect_equal(weak$ar1_profile$status, "weakly identified")
  expect_true(all(is.finite(weak$lines)))
})
