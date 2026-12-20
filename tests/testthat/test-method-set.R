test_that("a saved set works alone or next to named specifications", {
  cols <- c("Sepal.Length", "Petal.Length")
  methods <- method_set(c(linear = "pearson", "spearman"), vars = cols,
                        group_by = "Species", defaults = list(ci = TRUE))
  expect_s3_class(methods, "matrixCorr_method_set")
  expect_output(print(methods), "Species")
  restored <- unserialize(serialize(methods, NULL))
  fit <- fit_methods(iris, restored)
  flat <- fit_methods(iris, list(linear = "pearson", spearman = "spearman"),
                      group_by = "Species", vars = cols, defaults = list(ci = TRUE))
  expect_identical(names(fit), c("linear", "spearman"))
  expect_equal(tidy(fit), tidy(flat))
  expect_identical(attr(fit, "tasks"), attr(flat, "tasks"))
  expect_identical(restored, methods)
  protocol <- list(within = methods, pooled = method_spec("pearson", vars = cols))
  both <- fit_methods(iris, protocol)
  expect_identical(names(both), c(names(fit), "pooled"))
  expect_identical(summary(both, type = "design")$method_set, c("within", "within", ""))
  expect_identical(summary(both, type = "diagnostics")$method_set, c(rep("within", 6), ""))
  expect_identical(summary(both["linear"], type = "design")$method_set, "within")
  expect_false("method_set" %in% names(summary(flat, type = "design")))
  expect_equal(extract_fit(both, "linear", group = list(Species = "setosa")),
               pearson_corr(iris[iris$Species == "setosa", cols], ci = TRUE))
})

test_that("columns, datasets and groups do not leak to adjacent sets", {
  a <- c("Sepal.Length", "Petal.Length")
  b <- c("Sepal.Width", "Petal.Width")
  data <- list(first = iris, second = iris[1:50, b])
  protocol <- list(
    flowers = method_set(list(
      by_species = "pearson",
      other = method_spec("pearson", dataset = "second", vars = b,
                          group_by = character(0))),
      dataset = "first", vars = a, group_by = "Species"),
    all = method_set(list(pooled = "ccc"), dataset = "first", group_by = character(0))
  )
  fit <- fit_methods(data, protocol, vars = b, group_by = "missing")
  expect_identical(summary(fit, type = "design")$n_tasks, c(3L, 1L, 1L))
  expect_equal(fit$other, pearson_corr(data$second))
  expect_equal(fit$pooled, ccc(iris[b]))
  expect_identical(summary(fit, type = "design")$dataset, c("first", "second", "first"))
  expect_identical(summary(fit, type = "design")$method_set, c("flowers", "flowers", "all"))
})

test_that("defaults are resolved once per estimator and unsupported settings are visible", {
  x <- iris[1:2]
  group <- method_set(list(r = "pearson", c = method_spec("ccc", ci = FALSE),
                           bias = method_spec("ba", vars = rev(names(x)))),
                      defaults = list(ci = TRUE, conf_level = 0.9))
  fit <- fit_methods(x, group, defaults = list(ci = FALSE, conf_level = 0.8))
  tasks <- attr(fit, "tasks")
  expect_true(tasks[[1]]$args$ci)
  expect_false(tasks[[2]]$args$ci)
  expect_equal(tasks[[1]]$args$conf_level, 0.9)
  expect_equal(fit$r, pearson_corr(x, ci = TRUE, conf_level = 0.9))
  expect_true("ci" %in% tasks[[3]]$defaults_ignored)
  expect_match(summary(fit, type = "design")$defaults_ignored[3], "ci")
  expect_equal(tasks[[3]]$vars, rev(names(x)))
})

test_that("repeated correlation resolves subject and measurements by source", {
  set.seed(871)
  d <- data.frame(id = rep(1:12, each = 4), wrong = rep(1:4, 12), visit = rep(1:4, 12),
                  x = rnorm(48), u = rnorm(48), v = rnorm(48))
  d$y <- 10 * d$id - d$x + rnorm(48)
  xy <- c("x", "y")
  uv <- c("u", "v")
  reference <- rmcorr(d, subject = "id", response = xy)
  for (selector in list(list(vars = xy), list(design = list(response = xy)),
                        list(response = xy))) {
    for (identifier in list(list(design = list(subject = "id")), list(subject = "id"))) {
      args <- c(selector, identifier)
      if (length(which(names(args) == "design")) == 2L) {
        args <- list(design = c(selector$design, identifier$design))
      }
      member <- do.call(method_spec, c(list("rmcorr"), args))
      obj <- method_set(member, vars = uv, design = list(subject = "absent"),
                        defaults = list(subject = "wrong", response = uv))
      fit <- fit_methods(d, obj, vars = uv, defaults = list(subject = "wrong"))
      task <- attr(fit, "tasks")[[1]]
      expect_equal(fit$rmcorr, reference)
      expect_identical(task$vars, xy)
      expect_identical(task$subject, "id")
      expect_identical(task$design_consumed$response, xy)
    }
  }
  for (obj in list(method_set("rmcorr", vars = xy, design = list(subject = "id")),
                   method_set("rmcorr", design = list(subject = "id", response = xy)),
                   method_set("rmcorr", defaults = list(subject = "id", response = xy)))) {
    fit <- fit_methods(d, obj, vars = uv, design = list(subject = "absent", response = uv),
                       defaults = list(subject = "wrong", response = uv))
    expect_equal(fit$rmcorr, reference)
    expect_identical(attr(fit, "tasks")[[1]]$design_consumed$subject, "id")
  }
})

test_that("the fitted long response matches the declared one and its diagnostics", {
  set.seed(154)
  d <- expand.grid(id = 1:12, visit = 1:3, device = c("A", "B"))
  d$x <- rnorm(nrow(d)) + (d$device == "A") * d$id / 4
  d$y <- d$x + 10 * (d$device == "A")
  ref <- ba_rm(d, response = "x", subject = "id", time = "visit", method = "device")
  expect_equal(estimate(ref)$bias, mean(d$x[d$device == "B"] - d$x[d$device == "A"]))
  roles <- list(subject = "id", time = "visit", method = "device", response = "y")
  for (m in list(method_spec("ba_rm", vars = "x"), method_spec("ba_rm", response = "x"),
                 method_spec("ba_rm", design = list(response = "x")))) {
    obj <- method_set(list(bias = m), design = roles)
    expect_output(print(obj), "subject=id")
    fit <- fit_methods(d, obj)
    task <- attr(fit, "tasks")[[1]]
    expect_equal(estimate(fit$bias)$bias, estimate(ref)$bias)
    expect_identical(task$response, "x")
    expect_identical(task$design_consumed$response, "x")
    expect_match(summary(fit, type = "design")$design_used, "response=x")
  }
  fit <- fit_methods(d, method_set("ba_rm", vars = "x"), design = roles)
  expect_equal(estimate(fit$ba_rm)$bias, estimate(ref)$bias)
  roles$response <- "x"
  fit <- fit_methods(d, method_set("ba_rm", vars = c("A", "B"), design = roles))
  expect_equal(estimate(fit$ba_rm)$bias, estimate(ref)$bias)
  roles$response <- NULL
  fit <- fit_methods(d, method_set("ba_rm", vars = c("A", "B"), design = roles),
                     defaults = list(response = "x"))
  expect_equal(estimate(fit$ba_rm)$bias, estimate(ref)$bias)
})

test_that("wide repeated data share a layout and match a flat protocol", {
  set.seed(882)
  d <- data.frame(id = rep(1:12, each = 4), t = rep(1:4, 12), x = rnorm(48), y = rnorm(48))
  d$y <- d$y + d$id
  ids <- c("rmcorr", "ba_rm", "ccc_rm_ustat")
  roles <- list(subject = "id", time = "t")
  xy <- c("x", "y")
  ref <- fit_methods(d, ids, vars = xy, design = roles)
  m <- method_set(ids, vars = xy, design = list(subject = "id"))
  obj <- fit_methods(d, m, design = list(subject = "absent", time = "t"))
  expect_equal(tidy(obj), tidy(ref))
  for (nm in ids) expect_equal(obj[[nm]], ref[[nm]])
})

test_that("invalid sets fail before fitting", {
  expect_error(method_set(character()), "at least one")
  expect_error(method_set("nope"), "not a supported")
  expect_error(method_set("ccc", dataset = NA_character_), "dataset")
  expect_error(method_set("ccc", vars = c("x", "x")), "duplicated")
  expect_error(method_set("ccc", defaults = list(ciz = TRUE)), "ciz")
  expect_error(method_set("ccc", design = list(thing = "x")), "thing")
  expect_error(method_set("ccc", group_by = "estimate"), "collides")
  m <- method_set("ccc")
  expect_error(method_set(m), "nest")
  expect_error(method_set(list(inner = m)), "nest")
  expect_error(fit_methods(iris, list(a = m, b = m)), "reuses")
  expect_error(fit_methods(list(a = iris), m), "dataset")
  expect_error(fit_methods(iris, method_set("ccc", dataset = "a")), "dataset")
  expect_error(fit_methods(iris, method_set("ccc", vars = "missing")), "missing")
  expect_error(fit_methods(iris, method_set("ccc", group_by = "missing")), "missing")
})

test_that("same-level contradictions stop and stale roles do not select new columns", {
  set.seed(321)
  d <- data.frame(id = rep(1:10, each = 4), visit = rep(1:4, 10),
                  x = rnorm(40), y = rnorm(40), u = rnorm(40), v = rnorm(40))
  xy <- c("x", "y")
  uv <- c("u", "v")
  roles <- list(subject = "id")
  bad <- method_set("rmcorr", vars = xy, design = roles, defaults = list(response = uv))
  expect_error(fit_methods(d, bad), "conflicts")
  bad <- method_set("ba_rm", vars = "x", design = roles, defaults = list(response = "u"))
  expect_error(fit_methods(d, bad), "conflicts")
  bad <- method_set("rmcorr", design = roles, defaults = list(subject = "visit"), vars = xy)
  expect_error(fit_methods(d, bad), "conflicting")
  obj <- method_set("rmcorr", vars = xy, design = roles)
  ref <- rmcorr(d, subject = "id", response = xy)
  for (method in c("absent", "visit")) {
    fit <- fit_methods(d, obj, design = list(method = method, response = "u"),
                       defaults = list(response = uv))
    expect_equal(fit$rmcorr, ref)
    expect_identical(attr(fit, "tasks")[[1]]$vars, xy)
  }
})

test_that("failed fits retain method set names and do not suppress successes", {
  d <- data.frame(id = rep(1, 20), x = 1:20, y = (1:20)^2)
  m <- method_set(c("rmcorr", "pearson"), vars = c("x", "y"), design = list(subject = "id"))
  fit <- suppressWarnings(fit_methods(d, list(panel = m), on_error = "continue"))
  diag <- summary(fit, type = "diagnostics")
  expect_identical(diag$status, c("failed", "success"))
  expect_identical(diag$method_set, c("panel", "panel"))
  expect_s3_class(fit$rmcorr, "matrixCorr_failed_fit")
  expect_equal(fit$pearson, pearson_corr(d[c("x", "y")]))
})

test_that("changing set labels leaves seeded fits and task identities unchanged", {
  x <- iris[1:2]
  m <- method_set(list(dependence = method_spec("hsic", p_value = TRUE, n_perm = 99L)))
  set.seed(456)
  before <- .Random.seed
  fit <- fit_methods(x, list(screen = m), seed = 123L)
  other <- fit_methods(x, list(renamed = m), seed = 123L)
  expect_identical(.Random.seed, before)
  expect_identical(fit$dependence, other$dependence)
  expect_identical(attr(fit, "tasks"), attr(other, "tasks"))
})
