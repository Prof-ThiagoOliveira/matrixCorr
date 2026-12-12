icc_anova_reference <- function(x, form, average = FALSE, level = .95) {
  # Centred balanced ANOVA applied to the represented observations.
  z <- x - x[1L, 1L]
  n <- nrow(z)
  k <- ncol(z)
  r <- rowMeans(z)
  c <- colMeans(z)
  g <- mean(z)
  df_r <- n - 1
  df_e <- (n - 1) * (k - 1)
  df_w <- n * (k - 1)
  ms_r <- k * sum((r - g)^2) / df_r
  ms_c <- n * sum((c - g)^2) / (k - 1)
  ms_e <- sum(sweep(sweep(z, 1L, r), 2L, c - g)^2) / df_e
  ms_w <- sum(sweep(z, 1L, r)^2) / df_w

  error <- if (form == 1L) ms_w else ms_e
  rater <- if (form == 2L) (ms_c - ms_e) / n else 0
  single <- (ms_r - error) / (ms_r + (k - 1) * error + k * rater)
  estimate <- if (average) (ms_r - error) / (ms_r + rater) else single
  tail <- (1 - level) / 2
  bounds <- c(NA_real_, NA_real_)
  if (error > 0) {
    if (form == 2L) {
      contrast <- k * single * ms_c / ms_e
      offset <- n * (1 + (k - 1) * single) - k * single
      v <- (k - 1) * df_r * (contrast + offset)^2 / (df_r * contrast^2 + offset^2)
      lo <- qf(tail, df_r, v, lower.tail = FALSE)
      hi <- qf(tail, v, df_r, lower.tail = FALSE)
      d <- k * ms_c + (k * n - k - n) * ms_e
      bounds <- c(n * (ms_r - lo * ms_e) / (lo * d + n * ms_r),
                  n * (hi * ms_r - ms_e) / (d + n * hi * ms_r))
    } else {
      df <- if (form == 1L) df_w else df_e
      f <- ms_r / error
      f <- c(f / qf(tail, df_r, df, lower.tail = FALSE),
             f * qf(tail, df, df_r, lower.tail = FALSE))
      bounds <- (f - 1) / (f + k - 1)
    }
    if (average) bounds <- k * bounds / (1 + (k - 1) * bounds)
  }
  c(estimate, bounds)
}

test_that("ICC agrees with centred ANOVA for all supported models and scopes", {
  z <- seq_len(24) / 8
  x <- cbind(manual = z + sin(z), uav = z + cos(z) + .5, sensor = z - sin(z) / 2)
  grids <- expand.grid(model = c("oneway", "twoway_random", "twoway_mixed"),
                       type = c("consistency", "agreement"),
                       unit = c("single", "average"), scope = c("pairwise", "overall"),
                       stringsAsFactors = FALSE)
  grids <- subset(grids, model != "oneway" | type != "agreement")
  samples <- lapply(c(0, 1, 1e2, 1e4, 1e6, 1e8, 1e10, 1e12), function(a) x + a)
  samples <- c(samples, lapply(c(-1e6, -1, 1e-150, 1e-12, 1e12, 1e150), function(b) x * b))
  samples <- c(samples, list(x[24:1, 3:1], x * 1e-12 + 1, x[1:3, ]))
  for (i in seq_along(samples)) {
    x_i <- samples[[i]]
    if (i %% 2L == 0L) x_i[2L, 2L] <- NA_real_
    policy <- if (i %% 2L == 0L) "pairwise" else "error"
    level <- c(.90, .95, .99)[1L + i %% 3L]
    # Similarity scaling protects reference sums of squares at extreme units.
    working <- x_i / if (i == 11L) 1e-150 else if (i == 14L) 1e150 else 1
    for (j in seq_len(nrow(grids))) {
      config <- as.list(grids[j, ])
      form <- if (config$model == "oneway") 1L else if (config$type == "agreement") 2L else 3L
      fit <- do.call(icc, c(list(data = x_i, na_method = policy, ci = TRUE,
                                 conf_level = level), config))
      avg <- config$unit == "average"
      if (config$scope == "overall") {
        actual <- fit$coefficients[fit$coefficients$selected, c("estimate", "lwr", "upr")]
        reference <- icc_anova_reference(working[complete.cases(working), ], form, avg, level)
        expect_equal(unname(unlist(actual)), reference, tolerance = 1e-10)
      } else {
        actual <- tidy(fit)
        pairs <- lapply(seq_len(nrow(actual)), function(k) {
          pair <- working[, c(actual$item1[k], actual$item2[k])]
          icc_anova_reference(pair[complete.cases(pair), ], form, avg, level)
        })
        expect_equal(unname(as.matrix(actual[c("estimate", "lwr", "upr")])),
                     do.call(rbind, pairs), tolerance = 1e-10)
      }
    }
  }
})

test_that("ICC retains undefined pairs, bounds and usable sample counts", {
  x <- cbind(a = 1:6, b = rep(1, 6), c = 2:7)
  for (with_ci in c(FALSE, TRUE)) {
    fit <- icc(x, ci = with_ci)
    table <- tidy(fit)
    expected <- c("item1", "item2", "estimate", if (with_ci) c("lwr", "upr"), "n_complete")
    expect_named(table, expected)
    expect_identical(table$n_complete, rep(6L, 3))
    expect_identical(is.na(table$estimate), c(TRUE, FALSE, TRUE))
    x[] <- 1
    undefined <- icc(x, ci = with_ci)
    expect_named(tidy(undefined), expected)
    expect_true(all(is.na(tidy(undefined)$estimate)))
    expect_no_error(summary(undefined))
    expect_no_error(capture.output(print(summary(undefined))))
    x[, 1] <- 1:6
    x[, 3] <- 2:7
  }
  expect_equal(tidy(icc(cbind(a = c(NA, 2), b = 2:3), na_method = "pairwise"))$n_complete, 1L)
  expect_equal(estimate(icc(cbind(a = 1:8, b = 1:8)))[1, 2], 1)
  expect_true(is.na(estimate(icc(cbind(a = 1:8, b = 8:1), type = "consistency",
                                 model = "twoway_mixed", unit = "average"))[1, 2]))
})

test_that("zero subject mean square leaves agreement intervals undefined", {
  x <- cbind(a = 1:60, b = -(1:60))
  for (scope in c("pairwise", "overall")) {
    expect_no_warning(fit <- icc(x, model = "twoway_random", type = "agreement",
                                 scope = scope, ci = TRUE))
    table <- tidy(fit)
    if (scope == "overall") table <- table[table$selected, ]
    expect_true(is.finite(table$estimate))
    expect_true(is.na(table$lwr))
    expect_true(is.na(table$upr))
  }
})

test_that("overall ICC ANOVA pairs each F statistic with its own p-value", {
  x <- cbind(a = 1:20, b = 1:20 + rep(c(2, 3), 10),
             c = 1:20 + rep(c(6, 7), 10))
  tbl <- icc(x, scope = "overall")$anova
  statistic <- tbl$mean_sq[1:2] / tbl$mean_sq[3]
  expect_equal(tbl$statistic[1:2], statistic, tolerance = 1e-12)
  tails <- pf(statistic, tbl$df[1:2], tbl$df[3], lower.tail = FALSE)
  expect_equal(tbl$p_value[1:2] / tails, c(1, 1), tolerance = 1e-12)
})
