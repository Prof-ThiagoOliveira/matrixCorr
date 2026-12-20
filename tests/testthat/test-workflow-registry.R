registry_data <- function() {
  set.seed(71)
  n <- 40L
  wide <- data.frame(a = stats::rnorm(n))
  wide$b <- wide$a + stats::rnorm(n)
  wide$c <- wide$a - wide$b + stats::rnorm(n)
  level <- sample(3L, n, replace = TRUE)
  rating <- function() factor(ifelse(stats::runif(n) < 0.6, level, sample(3L, n, replace = TRUE)),
                              levels = 1:3, ordered = TRUE)
  ratings <- data.frame(r1 = rating(), r2 = rating(), r3 = rating())
  binary <- as.data.frame(lapply(ratings, function(x) as.integer(x) > 1L))
  long <- expand.grid(subject = seq_len(20L), time = 1:3, method = c("A", "B"))
  long$value <- stats::rnorm(20L)[long$subject] + 0.3 * (long$method == "B") +
    stats::rnorm(nrow(long), sd = 0.5)
  long$count <- stats::rpois(nrow(long), exp(1.5 + stats::rnorm(20L, sd = 0.4)[long$subject]))
  repeated <- data.frame(subject = rep(seq_len(20L), each = 3L), x = stats::rnorm(60L))
  repeated$y <- repeated$x + stats::rnorm(60L)
  list(wide = wide, ratings = ratings, binary = binary, long = long, repeated = repeated,
       mixed = data.frame(wide[c("a", "b")], high = wide$c > 0, grade = ratings$r1))
}

# The native call, the workflow design, and the variables for one estimator.
registry_call <- function(id, entry, d) {
  long <- list(response = "value", subject = "subject", method = "method", time = "time")
  replicated <- list(response = "value", subject = "subject", method = "method", replicate = "time")
  data <- d[[switch(entry$role,
    matrix = "wide", paired = "wide", ratings = "wide", mixed = "mixed",
    categorical = if (id == "tetrachoric") "binary" else "ratings",
    repeated_wide = "repeated", repeated_long = "long"
  )]]
  design <- vars <- NULL
  if (entry$role == "repeated_long") {
    design <- if (id %in% c("cia", "ccc_glmm")) replicated else long
    if (id == "ccc_glmm") design$response <- "count"
    native <- function(x) c(list(data = x), design)
  } else if (entry$role == "repeated_wide") {
    design <- list(subject = "subject")
    vars <- c("x", "y")
    native <- function(x) list(data = x, response = vars, subject = "subject")
  } else if (entry$role == "mixed") {
    discrete <- if (id == "biserial") "high" else "grade"
    data <- data[c("a", "b", discrete)]
    native <- function(x) list(data = x[c("a", "b")], y = x[discrete])
  } else if (entry$role == "paired") {
    native <- function(x) list(group1 = x)
  } else {
    native <- function(x) list(data = x)
  }
  list(data = data, design = design, vars = vars, native = native)
}

registry_arguments <- function(id, native) {
  extra <- list(robust_dcor = list(inference = "permutation", n_perm = 50L),
                skipped = list(n_boot = 50L), weighted_kappa = list(levels = 1:3))
  extra[[id]][intersect(names(extra[[id]]), names(formals(native)))]
}

quiet_seeded <- function(expr) suppressWarnings(suppressMessages({
  set.seed(5)
  expr
}))

test_that("every registered estimator returns the same fit as a direct call", {
  d <- registry_data()
  registry <- .mc_workflow_registry()
  seen <- character()
  for (id in names(registry)) {
    entry <- registry[[id]]
    native <- get(entry$fun, mode = "function")
    case <- registry_call(id, entry, d)
    args <- registry_arguments(id, native)
    direct <- quiet_seeded(do.call(native, c(case$native(case$data), args)))
    fits <- quiet_seeded(fit_methods(
      case$data, methods = list(fit = do.call(method_spec, c(list(id), args))),
      design = case$design, vars = case$vars
    ))
    expect_equal(estimate(fits$fit), estimate(direct), info = id)
    set <- method_set(list(fit = do.call(method_spec, c(list(id), args))),
                      design = case$design, vars = case$vars)
    grouped <- quiet_seeded(fit_methods(case$data, list(panel = set)))
    expect_equal(estimate(grouped$fit), estimate(direct), info = id)
    expect_equal(tidy(grouped), tidy(fits), info = id)
    expect_identical(attr(grouped, "tasks"), attr(fits, "tasks"), info = id)
    table <- tidy(fits)
    expect_true(nrow(table) > 0L && all(is.finite(table$estimate)), info = id)
    expect_false(anyDuplicated(table[intersect(c("item1", "item2", "statistic", "scenario", "visit"),
                                               names(table))]) > 0L, info = id)
    expect_output(print(summary(fits)), info = id)
    expect_s3_class(plot(fits, type = "estimates"), "ggplot")
    seen <- c(seen, id)
  }
  expect_setequal(seen, names(registry))
})

test_that("grouped inference matches a direct call on each group for every estimator", {
  d <- registry_data()
  registry <- .mc_workflow_registry()
  fields <- c("estimate", "se", "statistic", "df", "lwr", "upr", "p_value")
  for (id in names(registry)) {
    entry <- registry[[id]]
    native <- get(entry$fun, mode = "function")
    case <- registry_call(id, entry, d)
    # Subjects stay whole when the rows are repeated measurements.
    unit <- if (is.null(case$data$subject)) seq_len(nrow(case$data)) else case$data$subject
    case$data$site <- ifelse(unit <= max(unit) / 2, "north", "south")
    args <- registry_arguments(id, native)
    available <- names(formals(native))
    args <- c(args, list(ci = TRUE, p_value = TRUE, return_p_value = TRUE,
                         n_boot = 40L, n_perm = 40L)[
      setdiff(intersect(c("ci", "p_value", "return_p_value", "n_boot", "n_perm"), available), names(args))])
    if (id == "krippendorff_alpha") args$method <- "analytical"
    vars <- case$vars
    if (is.null(vars) && entry$role != "repeated_long") vars <- setdiff(names(case$data), "site")
    for (group in c("north", "south")) {
      rows <- case$data[case$data$site == group, setdiff(names(case$data), "site"), drop = FALSE]
      direct <- tidy(quiet_seeded(do.call(native, c(case$native(rows), args))))
      # One group is fitted at a time so that both calls use the same random stream.
      fits <- quiet_seeded(fit_methods(
        case$data[case$data$site == group, ],
        methods = list(fit = do.call(method_spec, c(list(id), args))),
        design = case$design, vars = vars, group_by = "site"
      ))
      table <- tidy(fits)
      if (startsWith(id, "agreement_rm")) {
        # The workflow adds the bias and the limits, which the native table keeps as columns.
        expect_equal(table$estimate[-1L], unlist(direct[c("bias", "lower_limit", "upper_limit")]),
                     ignore_attr = TRUE, info = id)
        table <- table[1L, ]
      }
      expect_identical(unique(table$site), group, info = id)
      for (field in intersect(fields, intersect(names(direct), names(table)))) {
        if (!is.numeric(direct[[field]]) || !is.numeric(table[[field]])) next
        expect_equal(table[[field]], direct[[field]], info = paste(id, group, field),
                     ignore_attr = TRUE, tolerance = 1e-12)
      }
    }
  }
})

test_that("missing values follow each estimator's own rule inside a workflow", {
  d <- registry_data()
  registry <- .mc_workflow_registry()
  checked <- character()
  for (id in names(registry)) {
    entry <- registry[[id]]
    native <- get(entry$fun, mode = "function")
    case <- registry_call(id, entry, d)
    target <- if (is.null(case$design$response)) setdiff(names(case$data), "subject")[[1L]] else case$design$response
    case$data[[target]][c(2L, 7L)] <- NA
    rules <- eval(formals(native)$na_method)
    for (rule in if (is.null(rules)) list(NULL) else as.list(rules)) {
      args <- registry_arguments(id, native)
      args$na_method <- rule
      direct <- tryCatch(quiet_seeded(do.call(native, c(case$native(case$data), args))), error = identity)
      fits <- tryCatch(quiet_seeded(fit_methods(
        case$data, methods = list(fit = do.call(method_spec, c(list(id), args))),
        design = case$design, vars = case$vars
      )), error = identity)
      label <- paste(id, rule)
      expect_identical(inherits(fits, "error"), inherits(direct, "error"), info = label)
      if (!inherits(direct, "error") && !inherits(fits, "error")) {
        expect_equal(estimate(fits$fit), estimate(direct), info = label)
      }
      checked <- c(checked, label)
    }
  }
  expect_gt(length(checked), length(registry))
})

test_that("mixed estimators take discrete columns by type or by name", {
  d <- registry_data()$mixed
  direct <- biserial(d[c("a", "b")], d["high"], ci = TRUE, p_value = TRUE)
  typed <- fit_methods(d, "biserial", vars = c("high", "a", "b"),
                       defaults = list(ci = TRUE, p_value = TRUE))
  expect_equal(tidy(typed)$estimate, tidy(direct)$estimate)
  expect_equal(tidy(typed)$lwr, tidy(direct)$lwr)
  expect_equal(tidy(typed)$p_value, tidy(direct)$p_value)
  expect_identical(unique(tidy(typed)$item2), "high")

  coded <- transform(d, high = as.integer(high))
  named <- fit_methods(coded, method_spec("biserial", y = "high"), vars = c("a", "b"))
  expect_equal(tidy(named)$estimate, tidy(direct)$estimate)
  automatic <- fit_methods(coded[c("a", "b", "high")], method_spec("biserial", y = "high"))
  expect_equal(tidy(automatic)$estimate, tidy(direct)$estimate)

  expect_error(fit_methods(coded, "biserial", vars = c("a", "high")), "one discrete column")
  expect_error(fit_methods(d, "biserial", vars = c("high", "grade")), "one numeric")
  expect_error(fit_methods(d, method_spec("biserial", y = "absent"), vars = c("a", "b")), "absent")
})

test_that("rmcorr_weighted selects the weighted estimator", {
  # The two estimators coincide when every subject has the same number of rows.
  d <- registry_data()$repeated[-c(1, 5, 9, 10), ]
  fits <- fit_methods(d, c("rmcorr", "rmcorr_weighted"), vars = c("x", "y"),
                      design = list(subject = "subject"), defaults = list(ci_method = "none"))
  expect_equal(estimate(fits$rmcorr_weighted),
               estimate(rmcorr_weighted(d, c("x", "y"), "subject", ci_method = "none")))
  expect_false(isTRUE(all.equal(estimate(fits$rmcorr), estimate(fits$rmcorr_weighted))))
  expect_error(method_spec("rmcorr_weighted", native_args = list(estimator = "ancova")), "contradicts")
})

test_that("repeated individual agreement is reported for every pair and condition", {
  d <- registry_data()$long
  third <- subset(d, method == "A")
  third$method <- "C"
  third$value <- third$value + rep(c(-0.4, 0.4), length.out = nrow(third))
  d <- rbind(transform(d, method = as.character(method)), third)
  fit <- cia_rm(d, "value", "subject", "method", "time", ci = TRUE, homogeneous = TRUE)
  table <- tidy(fit)
  pairs <- table[!is.na(table$item1), ]
  expect_identical(nrow(pairs), 12L)
  expect_identical(nrow(table), 16L)
  each <- pairs[pairs$time != "common", ]
  position <- cbind(each$item1, each$item2, each$time)
  expect_equal(each$estimate, fit$est[position])
  expect_equal(each$lwr, fit$lwr.ci[position])
  expect_equal(confint(fit)$upr[seq_len(nrow(table))], table$upr)
  expect_equal(estimate(fit)["A", "B", "2"], fit$est["A", "B", "2"])

  fits <- fit_methods(d, "cia_rm", defaults = list(ci = TRUE),
                      design = list(response = "value", subject = "subject", method = "method", time = "time"))
  expect_setequal(unique(tidy(fits)$scenario), c("1", "2", "3"))
  expect_output(print(summary(fits)), "Condition")
})

test_that("resampling results follow the state of R's generator", {
  set.seed(12)
  x <- as.data.frame(matrix(stats::rnorm(90), 30))
  x$V2 <- x$V2 + 0.6 * x$V1
  x$V3 <- x$V3 + 0.4 * x$V2
  calls <- list(
    hsic = function() hsic(x, p_value = TRUE, n_perm = 99L),
    robust_dcor = function() robust_dcor(x, p_value = TRUE, n_perm = 99L),
    lancaster = function() lancaster_corr(x, p_value = TRUE, n_perm = 99L),
    skipped = function() skipped_corr(x, ci = TRUE, n_boot = 99L)
  )
  for (id in names(calls)) {
    repeated <- lapply(c(5, 5, 6), function(seed) {
      set.seed(seed)
      tidy(suppressWarnings(calls[[id]]()))
    })
    expect_equal(repeated[[1L]], repeated[[2L]], tolerance = 0, info = id)
    expect_false(isTRUE(all.equal(repeated[[1L]], repeated[[3L]])), info = id)
  }
  once <- lapply(1:2, function(i) tidy(fit_methods(x, method_spec("hsic", p_value = TRUE, n_perm = 99L), seed = 4L)))
  expect_equal(once[[1L]]$p_value, once[[2L]]$p_value)
})

test_that("native print, summary, and plot methods agree with the stored results", {
  d <- registry_data()
  registry <- .mc_workflow_registry()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (id in names(registry)) {
    entry <- registry[[id]]
    native <- get(entry$fun, mode = "function")
    case <- registry_call(id, entry, d)
    for (inference in c(FALSE, TRUE)) {
      args <- registry_arguments(id, native)
      if (inference) {
        options <- list(ci = TRUE, p_value = TRUE, return_p_value = TRUE, n_boot = 40L, n_perm = 40L)
        args <- c(args, options[setdiff(intersect(names(options), names(formals(native))), names(args))])
        if (id == "krippendorff_alpha") args$method <- "analytical"
      }
      if (entry$role == "repeated_wide") args$keep_data <- TRUE
      fit <- quiet_seeded(do.call(native, c(case$native(case$data), args)))
      label <- paste(id, inference)
      expect_gt(length(capture.output(returned <- withVisible(print(fit)))), 1L, label = label)
      expect_false(returned$visible, info = label)
      overview <- summary(fit)
      expect_gt(length(capture.output(print(overview))), 1L, label = label)
      table <- tidy(fit)
      if (is.data.frame(overview) && is.numeric(overview$estimate) &&
          nrow(overview) == nrow(table) && is.numeric(table$estimate)) {
        expect_equal(sort(overview$estimate), sort(table$estimate), tolerance = 1e-3, info = label)
      }
      limits <- tryCatch(as.data.frame(confint(fit)), matrixCorr_error = function(e) NULL)
      if (!is.null(limits) && !is.null(table$lwr) && nrow(limits) == nrow(table)) {
        expect_equal(limits$lwr, table$lwr, ignore_attr = TRUE, info = label)
        expect_equal(limits$upr, table$upr, ignore_attr = TRUE, info = label)
      }
      drawn <- plot(fit)
      expect_s3_class(drawn, "ggplot")
      expect_no_error(suppressWarnings(suppressMessages(ggplot2::ggplot_build(drawn))))
    }
  }
})

test_that("intraclass correlation plots show the stored coefficients", {
  x <- registry_data()$wide
  pairwise <- plot(icc(x, ci = TRUE))
  expect_setequal(round(pairwise$data$CCC, 10), round(as.vector(icc(x)), 10))
  expect_identical(pairwise$scales$get_scales("fill")$name, "ICC")
  overall <- icc(x, scope = "overall", ci = TRUE)
  drawn <- ggplot2::ggplot_build(plot(overall))$data
  expect_setequal(drawn[[1L]]$x, overall$coefficients$estimate)
  expect_setequal(drawn[[2L]]$xend, overall$coefficients$upr)
})
