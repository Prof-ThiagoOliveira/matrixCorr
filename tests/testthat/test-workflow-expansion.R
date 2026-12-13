test_that("numeric workflow shorthand preserves complete native fits", {
  set.seed(102)
  x <- cbind(a = rnorm(28), b = rnorm(28), c = rnorm(28))
  native <- list(bicor = bicor, pbcor = pbcor, wincor = wincor, dcor = dcor,
                 bcdcor = bcdcor, robust_dcor = robust_dcor, lancaster = lancaster_corr,
                 pcorr = pcorr, shrinkage = shrinkage_corr, robust_ccc = robust_ccc,
                 hsic = hsic, xi = xi_corr)
  set.seed(13)
  fits <- fit_methods(x, names(native))
  set.seed(13)
  references <- lapply(native, function(fun) fun(x))
  for (id in names(native)) {
    expect_identical(extract_fit(fits, id), references[[id]])
    expect_equal(estimate(fits, name = id), estimate(references[[id]]))
  }
  tab <- tidy(fits)
  expect_setequal(unique(tab$method), names(native))
  expect_equal(sum(tab$method == "xi"), 6L)
  expect_no_error(summary(fits))
  expect_error(fit_methods(x, c("pearson", "pearson_corr")), "same estimator")
  expect_identical(extract_fit(fit_methods(x, "distance_corr"), "distance_corr"), dcor(x))
})

test_that("shared inference is forwarded only where supported", {
  set.seed(17)
  x <- cbind(a = rnorm(30), b = rnorm(30), c = rnorm(30))
  fits <- fit_methods(x, list(conditional = method_spec("pcorr"),
                              regularised = method_spec("pcorr", method = "ridge"),
                              dependence = method_spec("hsic", B = 39L, seed = 12L)),
                      defaults = list(p_value = TRUE, ci = TRUE, conf_level = .90))
  expect_identical(extract_fit(fits, "conditional"),
                   pcorr(x, return_p_value = TRUE, ci = TRUE, conf_level = .90))
  expect_identical(extract_fit(fits, "regularised"), pcorr(x, method = "ridge", conf_level = .90))
  expect_identical(extract_fit(fits, "dependence"), hsic(x, p_value = TRUE, B = 39L, seed = 12L))
  tab <- tidy(fits)
  expect_true(all(is.finite(tab$p_value[tab$name == "conditional"])))
  expect_true(all(is.na(tab$p_value[tab$name == "regularised"])))
  expect_error(method_spec("hsic", p_values = TRUE), "not an argument")
})

test_that("categorical and latent workflows preserve native types and inference", {
  set.seed(29)
  dat <- data.frame(a = ordered(sample(1:2, 60, TRUE)),
                    b = ordered(sample(1:2, 60, TRUE)),
                    c = ordered(sample(1:2, 60, TRUE)))
  ids <- c("cohen_kappa", "weighted_kappa", "multirater_kappa", "gwet_ac",
           "krippendorff_alpha", "polychoric", "tetrachoric")
  native <- list(cohen_kappa, weighted_kappa, multirater_kappa, gwet_ac,
                 krippendorff_alpha, polychoric, tetrachoric)
  set.seed(152)
  fits <- fit_methods(dat, ids, defaults = list(ci = TRUE, p_value = TRUE))
  set.seed(152)
  for (i in seq_along(ids)) {
    a <- do.call(native[[i]], list(dat, ci = TRUE, p_value = ids[i] != "krippendorff_alpha"))
    expect_identical(extract_fit(fits, ids[i]), a)
  }
  table <- tidy(fits)
  middle <- table[table$method == "multirater_kappa", ]
  expect_identical(middle$estimate, fits$multirater_kappa$kappa)
  expect_identical(middle$p_value, fits$multirater_kappa$p_value)
  expect_true(is.na(middle$item1))
  expect_no_error(summary(fits))
  expect_match(summary(fits, type = "design")$defaults_ignored[5], "p_value")

  counts <- data.frame(low = c(3L, 1L, 2L), high = c(0L, 2L, 1L))
  expect_identical(fit_methods(counts, method_spec("multirater_kappa", input = "counts"))$multirater_kappa,
                   multirater_kappa(counts, input = "counts"))
})

workflow_panel <- function() {
  set.seed(62)
  wide <- expand.grid(time = c(1, 2, 4, 7), subject = seq_len(25))
  latent <- rnorm(25, sd = 2)[wide$subject] + .5 * wide$time + rnorm(nrow(wide), sd = .5)
  wide$uav <- latent + rnorm(nrow(wide), sd = .6)
  wide$manual <- 1 + latent + rnorm(nrow(wide), sd = .6)
  wide$sensor <- -1 + latent + rnorm(nrow(wide), sd = .6)
  vars <- c("uav", "manual", "sensor")
  long <- do.call(rbind, lapply(vars, function(m) {
    data.frame(wide[c("time", "subject")], method = m, value = wide[[m]])
  }))
  long$method <- factor(long$method, levels = vars)
  list(wide = wide, long = long, vars = vars,
       roles = list(subject = "subject", time = "time", method = "method", response = "value"))
}

test_that("one repeated dataset supports wide and long estimator roles", {
  p <- workflow_panel()
  specs <- list(pearson = method_spec("pearson", ci = TRUE),
                rmcorr = method_spec("rmcorr"),
                ccc = method_spec("ccc", ci = TRUE),
                icc = method_spec("icc", ci = TRUE),
                ba_rm = method_spec("ba_rm"),
                ccc_rm_reml = method_spec("ccc_rm_reml", ci = TRUE, use_message = FALSE),
                ccc_rm_ustat = method_spec("ccc_rm_ustat", ci = TRUE),
                icc_rm_reml = method_spec("icc_rm_reml", ci = TRUE, use_message = FALSE))
  native <- list(pearson_corr(p$wide[p$vars], ci = TRUE),
                 rmcorr(p$wide, p$vars, "subject"),
                 ccc(p$wide[p$vars], ci = TRUE),
                 icc(p$wide[p$vars], ci = TRUE),
                 ba_rm(p$long, "value", "subject", "method", "time"),
                 ccc_rm_reml(p$long, "value", "subject", "method", "time", ci = TRUE, use_message = FALSE),
                 ccc_rm_ustat(p$long, "value", "subject", "method", "time", ci = TRUE),
                 icc_rm_reml(p$long, "value", "subject", "method", "time", ci = TRUE, use_message = FALSE))
  long <- suppressWarnings(fit_methods(p$long, specs, design = p$roles))
  wide <- suppressWarnings(fit_methods(p$wide, specs, design = p$roles[c("subject", "time")],
                                        vars = p$vars))
  for (j in seq_along(native)) {
    id <- names(specs)[j]
    expect_equal(estimate(extract_fit(wide, id)), estimate(native[[j]]), tolerance = 1e-8)
    expect_equal(estimate(extract_fit(long, id)), estimate(native[[j]]), tolerance = 1e-8)
    expect_equal(ci(wide, name = id), ci(long, name = id), tolerance = 1e-8)
    if (id %in% c("ccc_rm_reml", "ccc_rm_ustat", "icc_rm_reml")) {
      expect_equal(ci(long, name = id), ci(native[[j]]), tolerance = 1e-8)
    }
  }
  expect_match(summary(long, type = "design")$preparation[1], "long to wide")
  expect_match(summary(wide, type = "design")$preparation[5], "wide to long")
  expect_no_error(tidy(long))
  expect_no_error(summary(wide))
})

test_that("long observation alignment preserves missing measurements and rejects duplicate keys", {
  p <- workflow_panel()
  incomplete <- p$long[-1L, ]
  incomplete <- incomplete[sample(nrow(incomplete)), ]
  wide <- p$wide
  wide$uav[1] <- NA
  expect_warning(q <- fit_methods(incomplete, method_spec("pearson", na_method = "pairwise", ci = TRUE),
                                  design = p$roles, vars = c("manual", "uav")),
                 "repeated observations")
  direct <- pearson_corr(wide[c("manual", "uav")], na_method = "pairwise", ci = TRUE)
  expect_equal(estimate(q$pearson), estimate(direct), tolerance = 1e-12)
  expect_equal(ci(q$pearson), ci(direct), tolerance = 1e-12)
  dup <- rbind(p$long, p$long[1, ])
  expect_error(fit_methods(dup, "pearson", design = p$roles), "duplicate observations")
  dup$rep <- c(rep(1L, nrow(p$long)), 2L)
  expect_no_error(fit_methods(dup, method_spec("pearson", na_method = "pairwise"),
                              design = c(p$roles, list(key = "rep"))))
})

test_that("specialised agreement keeps its native estimands and intervals", {
  p <- workflow_panel()
  pair <- c("manual", "uav")
  long <- p$long[p$long$method %in% pair, ]
  long$method <- factor(long$method, levels = pair)
  for (method in c("agreement_rm_avg", "agreement_rm_visit")) {
    direct <- if (method == "agreement_rm_avg") agreement_rm_avg else agreement_rm_visit
    ref <- suppressWarnings(direct(long, "value", "subject", "method", "time", ci = TRUE))
    fits <- suppressWarnings(fit_methods(p$long, method_spec(method, ci = TRUE),
                                        design = p$roles, vars = pair))
    fit <- extract_fit(fits, method)
    expect_equal(estimate(fit), estimate(ref), tolerance = 1e-10)
    expect_equal(ci(fits, name = method), ci(ref), tolerance = 1e-10)
    tbl <- tidy(fits)
    if (method == "agreement_rm_visit") {
      expect_equal(tbl$visit_schedule[[1L]], ref$visits[c("visit", "weight", "n_pairs")])
    }
    expect_equal(unname(tbl$estimate), unname(unlist(tidy(ref)[c("estimate", "bias",
                                                                "lower_limit", "upper_limit")])))
    native_ci <- ci(ref)$intervals
    expect_equal(tbl$lwr, native_ci$lwr[match(c("ccc", "bias", "lower_limit", "upper_limit"),
                                             native_ci$metric)])
  }
  replicated <- p$roles
  replicated$replicate <- "time"
  cia_fits <- fit_methods(p$long, method_spec("cia", ci = TRUE), design = replicated)
  expect_identical(cia_fits$cia, cia(p$long, "value", "subject", "method", "time", ci = TRUE))
  expect_no_error(tidy(cia_fits))

  set.seed(103)
  counts <- p$long
  counts$value <- rpois(nrow(counts), exp(.2 * counts$value + 1))
  models <- fit_methods(counts, method_spec("ccc_glmm", ci = TRUE), design = replicated)
  expect_identical(models$ccc_glmm, ccc_glmm(counts, "value", "subject", "method", "time", ci = TRUE))
  expect_true("rho_ccc_inter" %in% names(tidy(models)))
})

test_that("new workflows isolate grouped failures and preserve sparse fits and seeds", {
  set.seed(112)
  dat <- data.frame(a = rnorm(48), b = rnorm(48), c = rnorm(48), group = rep(1:2, each = 24))
  dat$c[7] <- NA_real_
  specs <- list(robust = method_spec("pbcor", ci = TRUE, p_value = TRUE, n_boot = 39L,
                                      seed = 12L, na_method = "pairwise"),
                screen = method_spec("dcor", output = "sparse", threshold = .25,
                                     na_method = "pairwise"),
                strict = method_spec("pcorr"))
  fits <- fit_methods(dat, specs, group_by = "group", on_error = "continue", seed = 11L)
  for (g in 1:2) {
    x <- dat[dat$group == g, 1:3]
    expect_identical(extract_fit(fits, "robust", group = list(group = g)),
                     pbcor(x, ci = TRUE, p_value = TRUE, n_boot = 39L, seed = 12L,
                           na_method = "pairwise"))
    expect_identical(extract_fit(fits, "screen", group = list(group = g)),
                     dcor(x, output = "sparse", threshold = .25, na_method = "pairwise"))
  }
  expect_equal(sum(summary(fits, type = "diagnostics")$status == "failed"), 1L)
  expect_warning(tidy(fits), "failed task")
  other <- fit_methods(dat, rev(specs), group_by = "group", on_error = "continue", seed = 11L)
  expect_identical(fits$robust, other$robust)
})

test_that("wide conversion preserves absent observations in unbalanced repeated fits", {
  p <- workflow_panel()
  wide <- p$wide[-c(3, 7, 22), ]
  wide$manual[c(4, 19)] <- NA_real_
  long <- do.call(rbind, lapply(p$vars, function(m) {
    present <- !is.na(wide[[m]])
    data.frame(wide[present, c("time", "subject")], method = m, value = wide[[m]][present])
  }))
  long$method <- factor(long$method, levels = p$vars)
  long <- long[sample(nrow(long)), ]
  specs <- list(ba_rm = method_spec("ba_rm"),
                ccc_rm_reml = method_spec("ccc_rm_reml", ci = TRUE, use_message = FALSE),
                icc_rm_reml = method_spec("icc_rm_reml", ci = TRUE, use_message = FALSE))
  fits <- fit_methods(wide, specs, vars = p$vars, design = p$roles[c("subject", "time")])
  direct <- list(ba_rm(long, "value", "subject", "method", "time"),
                 ccc_rm_reml(long, "value", "subject", "method", "time", ci = TRUE, use_message = FALSE),
                 icc_rm_reml(long, "value", "subject", "method", "time", ci = TRUE, use_message = FALSE))
  for (i in seq_along(direct)) {
    expect_equal(estimate(fits[[i]]), estimate(direct[[i]]), tolerance = 1e-7)
    expect_equal(ci(fits[[i]]), ci(direct[[i]]), tolerance = 1e-7)
  }
  expect_identical(summary(fits, type = "diagnostics")$n_prepared, rep(nrow(long), 3L))
})

test_that("detailed partial correlation retains native pair p-values in tidy", {
  set.seed(17)
  x <- cbind(a = rnorm(30), b = rnorm(30), c = rnorm(30))
  native <- pcorr(x, return_details = TRUE, return_p_value = TRUE, ci = TRUE)
  fitted <- fit_methods(x, method_spec("pcorr", return_details = TRUE,
                                       return_p_value = TRUE, ci = TRUE))
  expected <- native$p_value[upper.tri(native$p_value)]
  expect_equal(tidy(native)$p_value, expected, tolerance = 0)
  expect_equal(tidy(fitted)$p_value, expected, tolerance = 0)
  expect_identical(fitted$pcorr, native)
})
