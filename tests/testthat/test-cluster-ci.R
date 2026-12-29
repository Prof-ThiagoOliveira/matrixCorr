cluster_plots <- function(clusters = 8L, size = 5L, seed = 7L) {
  set.seed(seed)
  n <- clusters * size
  id <- rep(seq_len(clusters), each = size)
  d <- data.frame(hybrid = paste0("H", id), plot = paste0("P", seq_len(n)))
  d$manual <- 200 + rnorm(clusters, sd = 12)[id] + rnorm(n, sd = 8)
  d$uav <- d$manual - 10 + rnorm(clusters, sd = 8)[id] + rnorm(n, sd = 6)
  d
}
cluster_fit <- function(methods) {
  function(d) fit_methods(d, methods, vars = c("uav", "manual"))
}
quiet_cluster_ci <- function(...) suppressMessages(cluster_ci(...))

test_that("equal clusters give the t interval on the cluster means for the bias", {
  d <- cluster_plots()
  out <- tidy(quiet_cluster_ci(d, "hybrid", cluster_fit("ba"), conf_level = 0.9))
  means <- tapply(d$uav - d$manual, d$hybrid, mean)
  t <- t.test(means, conf.level = 0.9)
  bias <- out[out$statistic == "bias", ]
  expect_equal(bias$estimate, mean(means))
  expect_equal(c(bias$lwr, bias$upr), as.numeric(t$conf.int))
  expect_equal(bias$n_clusters, 8)
  expect_equal(out$interval_scale, rep("measurement", 3))
})

test_that("one row per cluster gives the jackknife intervals of the estimators", {
  d <- cluster_plots(clusters = 15L, size = 1L)
  jackknife <- list(
    pearson = method_spec("pearson", ci = TRUE, ci_method = "jackknife"),
    ccc = method_spec("ccc", ci = TRUE, ci_method = "jackknife"),
    icc = method_spec("icc", ci = TRUE, ci_method = "jackknife"),
    average = method_spec("icc", ci = TRUE, ci_method = "jackknife", unit = "average",
                          model = "twoway_random", type = "agreement"),
    overall = method_spec("icc", ci = TRUE, ci_method = "jackknife", scope = "overall")
  )
  fit <- function(data) fit_methods(data, jackknife, vars = c("uav", "manual"))
  out <- tidy(cluster_ci(d, "hybrid", fit))
  native <- tidy(fit(d))
  native <- native[!native$selected %in% FALSE, ]
  expect_equal(out$name, native$name)
  expect_equal(out$estimate, native$estimate)
  expect_equal(out$lwr, native$lwr, tolerance = 1e-8)
  expect_equal(out$upr, native$upr, tolerance = 1e-8)
})

test_that("three raters use half the log variance ratio", {
  d <- cluster_plots(clusters = 12L, size = 1L)
  set.seed(2)
  d$third <- d$manual + rnorm(12, sd = 7)
  for (unit in c("single", "average")) {
    fit <- function(data) {
      fit_methods(data, list(icc = method_spec("icc", scope = "overall", unit = unit, ci = TRUE,
                                               ci_method = "jackknife")),
                  vars = c("uav", "manual", "third"))
    }
    out <- tidy(cluster_ci(d, "hybrid", fit))
    native <- tidy(fit(d))
    native <- native[native$selected, ]
    expect_equal(c(out$lwr, out$upr), c(native$lwr, native$upr), tolerance = 1e-8)
    expect_equal(out$interval_scale, "half log variance ratio")
  }
})

test_that("repeated estimators agree with a separate loop over the clusters", {
  set.seed(5)
  base <- cluster_plots(clusters = 6L, size = 4L)
  d <- base[rep(seq_len(nrow(base)), each = 4L), ]
  d$visit <- rep(1:4, times = nrow(base))
  d$uav <- d$uav + 10 * d$visit + rnorm(nrow(d), sd = 4)
  d$manual <- d$manual + 10 * d$visit + rnorm(nrow(d), sd = 4)
  fit <- function(data) {
    fit_methods(data, c("rmcorr", "ccc_rm_ustat", "ba_rm"), vars = c("uav", "manual"),
                design = list(subject = "plot", time = "visit"))
  }
  found <- quiet_cluster_ci(d, "hybrid", fit)
  out <- tidy(found)
  loop <- function(value, z, back) {
    part <- vapply(unique(d$hybrid), function(h) z(value(d[d$hybrid != h, ])), 0)
    se <- sqrt(5 / 6 * sum((part - mean(part))^2))
    back(z(value(d)) + c(-1, 1) * qt(0.975, 5) * se)
  }
  long <- function(data) {
    data.frame(y = c(data$uav, data$manual), plot = factor(rep(data$plot, 2)), visit = rep(data$visit, 2),
               m = factor(rep(c("uav", "manual"), each = nrow(data)), levels = c("uav", "manual")))
  }
  within <- function(data) as.numeric(tidy(rmcorr(data, c("uav", "manual"), "plot"))$estimate[1L])
  trajectory <- function(data) as.numeric(ccc_rm_ustat(long(data), "y", "plot", "m", "visit")[1L, 2L])
  upper <- function(data) ba_rm(long(data), "y", "plot", "m", "visit")$upper.limit
  pick <- function(statistic) as.numeric(out[out$statistic == statistic, c("lwr", "upr")])
  expect_equal(pick("rmcorr"), loop(within, atanh, tanh), tolerance = 1e-7)
  expect_equal(pick("ccc_rm_ustat"), loop(trajectory, atanh, tanh), tolerance = 1e-7)
  expect_equal(pick("loa_upper"), loop(upper, identity, identity), tolerance = 1e-7)
  expect_equal(dim(found$without), c(5L, 6L))
  expect_equal(colnames(found$without), found$clusters)
})

test_that("a cluster counts only where it contributes", {
  d <- cluster_plots()
  d$block <- ifelse(d$hybrid %in% c("H1", "H2", "H3", "H4"), "one", "two")
  d$uav[d$hybrid == "H5"] <- NA
  fit <- function(data) {
    fit_methods(data, list(ccc = method_spec("ccc", na_method = "pairwise")),
                vars = c("uav", "manual"), group_by = "block")
  }
  out <- quiet_cluster_ci(d, "hybrid", fit)
  expect_equal(tidy(out)$n_clusters, c(4, 3))
  alone <- quiet_cluster_ci(d[d$block == "one", ], "hybrid", fit)
  expect_equal(tidy(out)[1L, c("lwr", "upr")], tidy(alone)[c("lwr", "upr")])
  # Equal estimates with a smaller sample still count as a contribution.
  same <- data.frame(g = rep(1:4, each = 2), uav = rep(c(1, 3), 4), manual = rep(0, 8))
  bias <- tidy(quiet_cluster_ci(same, "g", cluster_fit("ba")))[1L, ]
  expect_equal(c(bias$n_clusters, bias$lwr, bias$upr), c(4, 2, 2))
})

test_that("preparation inside the function is repeated without each cluster", {
  d <- cluster_plots()
  centred <- function(data) {
    data$uav <- data$uav - mean(data$uav)
    data$manual <- data$manual - mean(data$manual)
    fit_methods(data, "ccc", vars = c("uav", "manual"))
  }
  found <- quiet_cluster_ci(d, "hybrid", centred)
  rest <- d[d$hybrid != "H3", ]
  expect_equal(found$without[1L, "H3"],
               as.numeric(ccc(scale(rest[c("uav", "manual")], scale = FALSE))[1L, 2L]),
               ignore_attr = TRUE)
})

test_that("estimates without an interval are reported", {
  d <- cluster_plots()
  d$block <- ifelse(d$hybrid %in% c("H1", "H2"), "small", "large")
  fit <- function(data) fit_methods(data, "pearson", vars = c("uav", "manual"), group_by = "block")
  expect_warning(out <- quiet_cluster_ci(d, "hybrid", fit), "1 of 2 estimates")
  small <- tidy(out)[tidy(out)$block == "small", ]
  expect_true(is.finite(small$estimate) && is.na(small$lwr) && is.na(small$upr))
  expect_equal(small$n_clusters, 2)
})

test_that("few clusters give a message", {
  expect_message(cluster_ci(cluster_plots(9L), "hybrid", cluster_fit("ccc")), "only 9 clusters")
  expect_no_message(cluster_ci(cluster_plots(10L), "hybrid", cluster_fit("ccc")))
})

test_that("inputs that cannot give a cluster interval are errors", {
  d <- cluster_plots()
  fit <- cluster_fit("ccc")
  expect_error(cluster_ci(as.matrix(d), "hybrid", fit), "data frame")
  expect_error(cluster_ci(d, "none", fit), "none")
  expect_error(cluster_ci(d, "hybrid", fit(d)), "must be a function")
  expect_error(cluster_ci(d, "hybrid", function(x) 1), "must return")
  expect_error(cluster_ci(d[d$hybrid %in% c("H1", "H2"), ], "hybrid", fit), "at least three")
  expect_error(cluster_ci(transform(d, hybrid = replace(hybrid, 2, NA)), "hybrid", fit), "missing")
  for (spec in list(
    method_spec("kendall"), method_spec("ba", limits = "percentile"),
    method_spec("ba", model = "linear"), method_spec("pearson", threshold = 0.1, output = "edge_list")
  )) {
    expect_error(suppressWarnings(quiet_cluster_ci(d, "hybrid", cluster_fit(list(one = spec)))), "one")
  }
})

test_that("a subject in two clusters of one analysis is an error", {
  d <- cluster_plots()
  d$visit <- 1L
  fit <- function(group) {
    function(data) {
      fit_methods(data, "ccc", vars = c("uav", "manual"), group_by = group,
                  design = list(subject = "plot", time = "visit"))
    }
  }
  reused <- d
  reused$season <- rep(c("a", "b"), each = nrow(d) / 2)
  reused$plot <- rep(d$plot[seq_len(nrow(d) / 2)], 2)
  expect_error(quiet_cluster_ci(reused, "hybrid", fit(NULL)), "more than one cluster")
  expect_silent(quiet_cluster_ci(reused, "hybrid", fit("season")))
})

test_that("a refit that stops names the cluster", {
  d <- cluster_plots()
  fit <- function(data) {
    if (!"H2" %in% data$hybrid) stop("no H2")
    fit_methods(data, "ccc", vars = c("uav", "manual"))
  }
  expect_error(quiet_cluster_ci(d, "hybrid", fit), "without cluster.*H2")
})

test_that("printing names the clusters and hides constant labels", {
  out <- quiet_cluster_ci(cluster_plots(), "hybrid", cluster_fit(c("ccc", "ba")))
  text <- capture.output(back <- print(out))
  expect_identical(back, out)
  expect_match(text[2L], "8 values of hybrid")
  expect_false(any(grepl("grouping|ci_method", text)))
})
