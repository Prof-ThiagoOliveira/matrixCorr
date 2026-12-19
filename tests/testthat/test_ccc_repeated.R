test_that("ccc_rm_ustat: basic structure, symmetry, CI container", {
  set.seed(123)
  n_subj <- 600L
  id     <- factor(rep(seq_len(n_subj), each = 2L))
  method <- factor(rep(c("A","B"), times = n_subj))

  # model: y_A = u + e ; y_B = b + u + e
  sigA <- 1.0   # subject variance
  sigE <- 0.5   # error variance
  biasB <- 0.2  # fixed method bias for B
  u <- rnorm(n_subj, 0, sqrt(sigA))[as.integer(id)]
  e <- rnorm(n_subj * 2L, 0, sqrt(sigE))
  y <- (method == "B") * biasB + u + e
  df <- data.frame(y, id, method)

  # Theoretical CCC for 2 methods, T = 1, no AxM/AxT:
  # N = sA; D = sA + S_B + sE
  ccc_theory <- sigA / (sigA + biasB^2 / 2 + sigE)

  # estimates only
  c1 <- ccc_rm_ustat(df, response = "y", subject = "id", method = "method")
  expect_s3_class(c1, "ccc")
  expect_true(is.matrix(c1) && all(rownames(c1) == c("A","B")))
  expect_equal(as.numeric(diag(c1)), c(1,1))
  expect_equal(c1["A","B"], c1["B","A"])
  expect_true(c1["A","B"] > 0 && c1["A","B"] < 1)

  # within Monte Carlo tolerance
  expect_lt(abs(c1["A","B"] - ccc_theory), 0.05)

  # with CI container
  c2 <- ccc_rm_ustat(df, response = "y", subject = "id", method = "method", ci = TRUE, conf_level = 0.95)
  expect_s3_class(c2, "ccc_ci")
  expect_named(c2, c("est","lwr.ci","upr.ci"))
  expect_equal(dim(c2$est), c(2,2))
  expect_true(is.na(diag(c2$lwr.ci))[1] && is.na(diag(c2$upr.ci))[1])
  est <- c2$est["A","B"]; lwr <- c2$lwr.ci["A","B"]; upr <- c2$upr.ci["A","B"]
  expect_true(lwr <= est && est <= upr)
})

test_that("ccc_rm_ustat uses the aligned repeated-measures argument order", {
  set.seed(124)
  n_subj <- 80L
  n_time <- 3L
  id <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  method <- factor(rep(rep(c("A", "B"), each = n_time), times = n_subj))
  time <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  u <- rnorm(n_subj, 0, 1)[as.integer(id)]
  y <- u + 0.2 * (method == "B") + rnorm(length(id), 0, 0.4)
  df <- data.frame(y, id, method, time)

  fit_named <- ccc_rm_ustat(
    df,
    response = "y",
    subject = "id",
    method = "method",
    time = "time"
  )
  fit_positional <- ccc_rm_ustat(
    df,
    "y",
    "id",
    "method",
    "time"
  )

  expect_equal(unname(fit_named["A", "B"]), unname(fit_positional["A", "B"]))
})

test_that("ccc_rm_reml (pairwise, no time): matches simple theory and returns VCs", {
  set.seed(123)
  n_subj <- 500L
  id     <- factor(rep(seq_len(n_subj), each = 2L))
  method <- factor(rep(c("A","B"), times = n_subj))

  sigA <- 1.0
  sigE <- 0.5
  biasB <- 0.2
  u <- rnorm(n_subj, 0, sqrt(sigA))[as.integer(id)]
  e <- rnorm(n_subj * 2L, 0, sqrt(sigE))
  y <- (method == "B") * biasB + u + e
  df <- data.frame(y, id, method)

  cfit <- ccc_rm_reml(df, response = "y", subject = "id",
                       method = "method", ci = TRUE)
  expect_s3_class(cfit, "ccc_rm_reml")
  expect_named(cfit, c("est","lwr.ci","upr.ci"))
  expect_equal(rownames(cfit$est), c("A","B"))
  expect_equal(colnames(cfit$est), c("A","B"))
  expect_equal(as.numeric(diag(cfit$est)), c(1,1))

  # theory for T=1 (no AxM/AxT): sA / (sA + b^2 / 2 + sE)
  ccc_theory <- sigA / (sigA + biasB^2 / 2 + sigE)
  est <- cfit$est["A","B"]
  expect_lt(abs(est - ccc_theory), 0.05)

  # variance-component attributes exist and are numeric matrices
  for (nm in c("sigma2_subject","sigma2_subject_method","sigma2_subject_time",
               "sigma2_error","SB","se_ccc")) {
    v <- attr(cfit, nm)
    expect_true(is.matrix(v))
    expect_equal(dim(v), c(2,2))
  }

  out_print <- capture.output(print(cfit))
  expect_false(any(grepl("sigma2_subject|sigma2_subject_method|sigma2_subject_time|sigma2_error|SB|se_ccc|Variance components|AR\\(1\\) diagnostics",
                         out_print)))

  # summary data frame columns present
  sm <- summary(cfit, show_ci = "yes", digits = 4)
  expect_s3_class(sm, "summary.ccc_rm_reml")
  expect_true(all(c("item1","item2","estimate","lwr","upr","n_subjects","n_obs",
                    "sigma2_subject","sigma2_subject_method","sigma2_subject_time",
                    "sigma2_error","SB","se_ccc") %in% names(sm)))
  out <- capture.output(print(sm))
  expect_true(any(grepl("^Concordance estimates$", out)))
  expect_true(any(grepl("^Variance components$", out)))
})

test_that("ccc_rm_reml no-time auto path returns safely with fallback structure", {
  set.seed(123)
  n_subj <- 200L
  id <- factor(rep(seq_len(n_subj), each = 2L))
  method <- factor(rep(c("A", "B"), times = n_subj))

  sigA <- 1.0
  sigE <- 0.5
  biasB <- 0.2
  u <- rnorm(n_subj, 0, sqrt(sigA))[as.integer(id)]
  e <- rnorm(n_subj * 2L, 0, sqrt(sigE))
  y <- (method == "B") * biasB + u + e
  df <- data.frame(y, id, method)

  fit_auto <- ccc_rm_reml(
    df,
    response = "y",
    subject = "id",
    method = "method",
    ci = TRUE,
    vc_select = "auto"
  )
  fit_none <- ccc_rm_reml(
    df,
    response = "y",
    subject = "id",
    method = "method",
    ci = TRUE,
    vc_select = "none"
  )

  expect_s3_class(fit_auto, "ccc_rm_reml")
  expect_named(fit_auto, c("est", "lwr.ci", "upr.ci"))
  expect_equal(dim(fit_auto$est), c(2L, 2L))
  expect_equal(unname(diag(fit_auto$est)), c(1, 1))
  expect_match(attr(fit_auto, "method"), "no-time fallback", fixed = TRUE)
  expect_match(attr(fit_auto, "description"), "fallback via ccc_rm_ustat", fixed = TRUE)

  for (nm in c("sigma2_subject", "sigma2_subject_method", "sigma2_subject_time",
               "sigma2_error", "SB", "se_ccc", "n_obs", "n_subjects")) {
    v <- attr(fit_auto, nm)
    expect_true(is.matrix(v))
    expect_equal(dim(v), c(2L, 2L))
  }

  expect_equal(fit_auto$est, fit_none$est, tolerance = 1e-6)
})

test_that("ccc_vc_cpp handles absent optional method/time vectors safely", {
  set.seed(125)
  n_subj <- 20L
  id <- rep(seq_len(n_subj), each = 2L)
  method <- rep(c(1L, 2L), times = n_subj)
  y <- rnorm(length(id))
  X <- cbind("(Intercept)" = 1, method_b = as.numeric(method == 2L))

  expect_error(
    fit <- matrixCorr:::ccc_vc_cpp(
      Xr = X,
      yr = y,
      subject = id,
      method = method,
      time = integer(0),
      nm = 2L,
      nt = 0L,
      max_iter = 20L,
      tol = 1e-6,
      conf_level = 0.95,
      ci_mode = 2L,
      Lr = matrix(c(0, 1), nrow = 2L),
      auxDr = matrix(1, nrow = 1L, ncol = 1L),
      Zr = NULL,
      use_ar1 = FALSE,
      ar1_rho = 0,
      include_subj_method = FALSE,
      include_subj_time = FALSE,
      sb_zero_tol = 1e-10,
      eval_single_visit = FALSE,
      time_weights = NULL,
      metric_mode = 0L,
      ll_only = FALSE,
      need_loglik = TRUE
    ),
    NA
  )
  expect_type(fit, "list")
  expect_true("ccc" %in% names(fit))
  expect_true(is.finite(as.numeric(fit$ccc)))
  expect_true("sigma2_subject" %in% names(fit))
  expect_true(is.finite(as.numeric(fit$sigma2_subject)))
})

test_that("ccc_vc_cpp S_B is half the squared bias for two methods", {
  n_subj <- 80L
  mu <- c(10, 12)
  subject <- rep(seq_len(n_subj), each = 2L)
  method <- rep(1:2, times = n_subj)
  time <- rep(1L, length(subject))
  subject_effect <- rep(seq(-1, 1, length.out = n_subj), each = 2L)
  y <- subject_effect + mu[method]
  X <- cbind(1, as.numeric(method == 2L))
  colnames(X) <- c("(Intercept)", "methodB")

  Laux <- matrixCorr:::build_L_Dm_cpp(
    colnames_X = colnames(X),
    rmet_name = "method",
    rtime_name = NULL,
    method_levels = c("A", "B"),
    time_levels = character(0),
    has_interaction = FALSE,
    Dmat_global = NULL
  )
  expect_equal(ncol(Laux$L), 1L)

  fit <- matrixCorr:::ccc_vc_cpp(
    Xr = X,
    yr = y,
    subject = as.integer(subject),
    method = as.integer(method),
    time = as.integer(time),
    nm = 2L,
    nt = 1L,
    max_iter = 200L,
    tol = 1e-6,
    conf_level = 0.95,
    ci_mode = 2L,
    Lr = Laux$L,
    auxDr = Laux$Dm,
    Zr = NULL,
    use_ar1 = FALSE,
    ar1_rho = 0,
    include_subj_method = FALSE,
    include_subj_time = FALSE,
    sb_zero_tol = 0,
    eval_single_visit = FALSE,
    time_weights = NULL,
    metric_mode = 0L,
    ll_only = FALSE,
    need_loglik = TRUE
  )

  expected_sb <- (mu[[1L]] - mu[[2L]])^2 / 2
  expect_equal(as.numeric(fit$SB), expected_sb, tolerance = 1e-6)
})

test_that("repeated CCC and agreement ICC match Lin's definition under a large bias", {
  set.seed(128)
  n <- 400L
  visits <- 4L
  d <- expand.grid(time = factor(seq_len(visits)), method = factor(c("A", "B")),
                   id = factor(seq_len(n)))
  d$y <- 1.5 * (d$method == "B") + rnorm(n)[d$id] + rnorm(nrow(d), sd = 0.4)
  means <- tapply(d$y, list(d$id, d$method), mean)
  lin <- 2 * cov(means)[1, 2] /
    (sum(diag(cov(means))) + diff(colMeans(means))^2)
  args <- list(d, "y", "id", "method", "time", vc_select = "none",
               include_subj_method = FALSE, include_subj_time = FALSE)
  avg <- do.call(ccc_rm_reml, args)[1, 2]
  icc_avg <- do.call(icc_rm_reml, c(args, type = "agreement"))[1, 2]
  expect_equal(as.numeric(avg), unname(lin), tolerance = 5e-3)
  expect_equal(as.numeric(icc_avg), unname(lin), tolerance = 5e-3)
})

test_that("ccc_vc_cpp rejects malformed time and optional design inputs before native indexing", {
  set.seed(126)
  n_subj <- 12L
  id <- rep(seq_len(n_subj), each = 2L)
  method <- rep(c(1L, 2L), times = n_subj)
  y <- rnorm(length(id))
  X <- cbind("(Intercept)" = 1, method_b = as.numeric(method == 2L))

  expect_error(
    matrixCorr:::ccc_vc_cpp(
      Xr = X,
      yr = y,
      subject = id,
      method = method,
      time = c(rep(1L, length(id) - 1L), 3L),
      nm = 2L,
      nt = 2L,
      max_iter = 20L,
      tol = 1e-6,
      conf_level = 0.95,
      ci_mode = 2L,
      Lr = matrix(c(0, 1), nrow = 2L),
      auxDr = matrix(1, nrow = 1L, ncol = 1L),
      Zr = NULL,
      use_ar1 = FALSE,
      ar1_rho = 0,
      include_subj_method = TRUE,
      include_subj_time = FALSE,
      sb_zero_tol = 1e-10,
      eval_single_visit = FALSE,
      time_weights = NULL,
      metric_mode = 0L,
      ll_only = FALSE,
      need_loglik = TRUE
    ),
    "contiguous 1..K integer codes|maximum"
  )

  expect_error(
    matrixCorr:::ccc_vc_cpp(
      Xr = X,
      yr = y,
      subject = id,
      method = method,
      time = integer(0),
      nm = 2L,
      nt = 0L,
      max_iter = 20L,
      tol = 1e-6,
      conf_level = 0.95,
      ci_mode = 2L,
      Lr = matrix(c(0, 1), nrow = 2L),
      auxDr = matrix(1, nrow = 1L, ncol = 1L),
      Zr = matrix(numeric(0), nrow = length(id), ncol = 0L),
      use_ar1 = FALSE,
      ar1_rho = 0,
      include_subj_method = TRUE,
      include_subj_time = TRUE,
      sb_zero_tol = 1e-10,
      eval_single_visit = FALSE,
      time_weights = NULL,
      metric_mode = 0L,
      ll_only = FALSE,
      need_loglik = TRUE
    ),
    "include_subj_time=TRUE"
  )

  expect_error(
    matrixCorr:::ccc_vc_cpp(
      Xr = X,
      yr = y,
      subject = id,
      method = method,
      time = rep(1L, length(id)),
      nm = 2L,
      nt = 1L,
      max_iter = 20L,
      tol = 1e-6,
      conf_level = 0.95,
      ci_mode = 2L,
      Lr = matrix(c(0, 1), nrow = 2L),
      auxDr = matrix(1, nrow = 1L, ncol = 1L),
      Zr = NULL,
      use_ar1 = FALSE,
      ar1_rho = 0,
      include_subj_method = TRUE,
      include_subj_time = FALSE,
      sb_zero_tol = 1e-10,
      eval_single_visit = FALSE,
      time_weights = c(0.5, 0.5),
      metric_mode = 0L,
      ll_only = FALSE,
      need_loglik = TRUE
    ),
    "time_weights length"
  )
})

test_that("repeated-measures REML wrappers reject malformed optional design state cleanly", {
  bad <- data.frame(
    y = rnorm(6),
    id = factor(rep(1:3, each = 2L)),
    method = factor(rep(c("A", "B"), times = 3L)),
    time = factor(c("1", "1", "1", NA, "1", "1"))
  )
  expect_error(
    ccc_rm_reml(bad, "y", "id", method = "method", time = "time"),
    "must not contain missing values"
  )

  dat <- data.frame(
    y = rnorm(8),
    id = factor(rep(1:4, each = 2L)),
    method = factor(rep(c("A", "B"), times = 4L))
  )
  expect_error(
    ccc_rm_reml(
      dat,
      "y",
      "id",
      method = "method",
      include_subj_time = TRUE,
      vc_select = "none"
    ),
    "cannot be TRUE when"
  )

  expect_error(
    ccc_rm_reml(dat, "y", "id", method = "method", time = "time"),
    "missing required column"
  )
})

test_that("pairwise repeated-measures REML rebuilds pair-specific time/design state", {
  set.seed(130)
  ids <- factor(rep(seq_len(18L), each = 6L))
  dat <- data.frame(
    id = ids,
    method = factor(rep(c("A", "A", "B", "B", "C", "C"), times = 18L),
                    levels = c("A", "B", "C")),
    time = factor(rep(c("1", "2", "1", "3", "2", "3"), times = 18L),
                  levels = c("1", "2", "3"))
  )
  subj_eff <- rnorm(nlevels(dat$id), sd = 0.6)[dat$id]
  method_eff <- c(A = 0, B = 0.25, C = -0.15)[as.character(dat$method)]
  time_eff <- c("1" = 0.0, "2" = 0.2, "3" = -0.1)[as.character(dat$time)]
  dat$y <- subj_eff + method_eff + time_eff + rnorm(nrow(dat), sd = 0.35)

  fit <- ccc_rm_reml(
    dat,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "auto",
    ci = FALSE
  )

  expect_true(all(is.finite(fit[upper.tri(fit)])))
})

test_that("single-level time variables are handled as no-time repeated-measures fits", {
  set.seed(131)
  n_subj <- 30L
  dat <- data.frame(
    y = rnorm(n_subj * 2L),
    id = factor(rep(seq_len(n_subj), each = 2L)),
    method = factor(rep(c("A", "B"), times = n_subj)),
    time = factor(rep("visit1", n_subj * 2L))
  )

  fit <- ccc_rm_reml(
    dat,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "auto",
    ci = FALSE
  )

  expect_true(is.finite(unname(fit["A", "B"])))
  expect_equal(unname(attr(fit, "sigma2_subject_time")["A", "B"]), 0, tolerance = 1e-8)
})

test_that("native slope builders reject malformed slope state before use", {
  expect_error(
    matrixCorr:::build_L_Dm_Z_cpp(
      colnames_X = c("(Intercept)", "methodB"),
      rmet_name = "method",
      rtime_name = NULL,
      method_levels = c("A", "B"),
      time_levels = character(0),
      has_interaction = FALSE,
      Dmat_global = NULL,
      slope_mode = "method",
      slope_var = c(1, Inf),
      method_codes = c(1L, 2L),
      drop_zero_cols = TRUE
    ),
    "slope_var"
  )

  expect_error(
    matrixCorr:::build_L_Dm_Z_cpp(
      colnames_X = c("(Intercept)", "methodB"),
      rmet_name = "method",
      rtime_name = NULL,
      method_levels = c("A", "B"),
      time_levels = character(0),
      has_interaction = FALSE,
      Dmat_global = NULL,
      slope_mode = "method",
      slope_var = c(1, 2),
      method_codes = c(1L, 3L),
      drop_zero_cols = TRUE
    ),
    "method_codes"
  )
})

test_that("randomized repeated-measures REML stress cases never crash", {
  simulate_case <- function(seed) {
    set.seed(seed)
    n_subj <- sample(2:7, 1)
    n_methods <- sample(2:4, 1)
    has_time <- sample(c(TRUE, FALSE), 1)
    n_time <- if (has_time) sample(1:4, 1) else 1L
    methods <- LETTERS[seq_len(n_methods)]
    rows <- vector("list", n_subj * n_methods)
    kk <- 0L
    subj_eff <- rnorm(n_subj, sd = runif(1, 0, 0.8))
    for (s in seq_len(n_subj)) {
      for (m in seq_len(n_methods)) {
        keep_t <- if (has_time) sort(sample(seq_len(n_time), sample(seq_len(n_time), 1))) else 1L
        y <- subj_eff[s] + (m - 1) * runif(1, -0.3, 0.3) + rnorm(length(keep_t), sd = runif(1, 0, 0.6))
        if (runif(1) < 0.1) y[] <- y[1]
        kk <- kk + 1L
        rows[[kk]] <- data.frame(
          y = y,
          id = factor(s),
          method = factor(methods[m], levels = methods),
          time = factor(keep_t, levels = seq_len(n_time))
        )
      }
    }
    dat <- do.call(rbind, rows)
    if (!has_time) dat$time <- NULL
    dat
  }

  for (seed in 1:20) {
    dat <- simulate_case(900 + seed)
    fit <- tryCatch(
      ccc_rm_reml(
        dat,
        "y",
        "id",
        method = "method",
        time = if ("time" %in% names(dat)) "time" else NULL,
        ci = (seed %% 2L) == 0L,
        vc_select = if ((seed %% 3L) == 0L) "auto" else "none",
        include_subj_time = if (!("time" %in% names(dat)) && (seed %% 5L) == 0L) TRUE else NULL
      ),
      error = identity
    )
    if (inherits(fit, "error")) {
      expect_s3_class(fit, "error")
    } else {
      est <- if (is.list(fit)) fit$est else fit
      expect_true(all(is.finite(est[upper.tri(est)])))
    }
  }
})

test_that("ccc_rm_reml handles CRAN REML branch combinations without crashing", {
  set.seed(102)
  n_subj <- 60L
  n_time <- 8L

  id <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  time <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  method <- factor(rep(rep(c("A", "B"), each = n_time), times = n_subj))

  sigA <- 0.6
  sigAM <- 0.3
  sigAT <- 0.5
  sigE <- 0.4
  biasB <- 0.2

  u_i <- rnorm(n_subj, 0, sqrt(sigA))
  u <- u_i[as.integer(id)]
  sm <- interaction(id, method, drop = TRUE)
  w_im_lv <- rnorm(nlevels(sm), 0, sqrt(sigAM))
  w_im <- w_im_lv[as.integer(sm)]
  st <- interaction(id, time, drop = TRUE)
  g_it_lv <- rnorm(nlevels(st), 0, sqrt(sigAT))
  g_it <- g_it_lv[as.integer(st)]
  e <- rnorm(length(id), 0, sqrt(sigE))
  y <- (method == "B") * biasB + u + w_im + g_it + e
  dat_both <- data.frame(y, id, method, time)

  fit_auto <- ccc_rm_reml(
    dat_both,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "auto",
    ci = FALSE
  )
  fit_full <- ccc_rm_reml(
    dat_both,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "none",
    ci = FALSE
  )
  fit_no_st <- ccc_rm_reml(
    dat_both,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "none",
    include_subj_time = FALSE,
    ci = TRUE
  )
  fit_no_sm <- ccc_rm_reml(
    dat_both,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "none",
    include_subj_method = FALSE,
    ci = FALSE
  )
  fit_none <- ccc_rm_reml(
    dat_both,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "none",
    include_subj_method = FALSE,
    include_subj_time = FALSE,
    ci = FALSE
  )

  for (fit in list(fit_auto, fit_no_st, fit_no_sm, fit_none)) {
    est <- if (is.list(fit)) fit$est["A", "B"] else fit["A", "B"]
    expect_true(is.finite(unname(est)))
  }
  expect_equal(unname(fit_auto["A", "B"]), unname(fit_full["A", "B"]), tolerance = 1e-8)

  set.seed(11)
  ids <- seq_len(24L)
  methods <- c("A", "B", "C")
  rows <- vector("list", length(ids) * length(methods))
  kk <- 0L
  subj_eff <- rnorm(length(ids), 0, 0.5)
  subj_time_eff <- matrix(rnorm(length(ids) * 5L, 0, 0.7), length(ids), 5L)
  for (s in ids) {
    for (m in seq_along(methods)) {
      keep_t <- sort(sample(seq_len(5L), size = max(2L, ceiling((1 - 0.4) * 5L))))
      eps <- as.numeric(stats::arima.sim(list(ar = 0.1), n = length(keep_t), sd = 0.8))
      y_keep <- subj_eff[s] + subj_time_eff[s, keep_t] +
        (m - 1) * 0.5 + eps
      kk <- kk + 1L
      rows[[kk]] <- data.frame(
        y = y_keep,
        id = factor(s),
        method = factor(methods[m], levels = methods),
        time = factor(keep_t, levels = seq_len(5L))
      )
    }
  }
  dat_unbalanced <- do.call(rbind, rows)
  fit_unbalanced <- ccc_rm_reml(
    dat_unbalanced,
    "y",
    "id",
    method = "method",
    time = "time",
    vc_select = "auto",
    ci = FALSE
  )
  expect_true(is.finite(unname(fit_unbalanced["A", "B"])))
})

# helper to center time within subject
center_by_id <- function(x, id) ave(x, id, FUN = function(v) v - mean(v))

sim_ccc_rm_dat <- function(seed, rho = 0, n_subj = 120L, n_time = 6L,
                           sig_subject = 1, sig_error = 0.7, bias_b = 0.2) {
  set.seed(seed)
  id <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  time <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  method <- factor(rep(rep(c("A", "B"), each = n_time), times = n_subj))
  subj_eff <- rnorm(n_subj, 0, sig_subject)
  y <- numeric(length(id))

  for (s in seq_len(n_subj)) {
    for (m in c("A", "B")) {
      idx <- which(id == levels(id)[s] & method == m)
      eps <- if (abs(rho) < 1e-12) {
        rnorm(n_time, 0, sig_error)
      } else {
        as.numeric(stats::arima.sim(list(ar = rho), n = n_time, sd = sig_error))
      }
      y[idx] <- subj_eff[s] + (m == "B") * bias_b + eps
    }
  }

  data.frame(y = y, id = id, method = method, time = time)
}

sim_ccc_rm_irregular <- function(seed, rho = 0, n_subj = 30L, n_time = 6L, n_method = 3L,
                                 miss = 0.35, sig_subject = 0.5, sig_error = 0.8,
                                 bias_scale = 0.5, time_effect = 1.0,
                                 sig_subject_time = 0.7) {
  set.seed(seed)
  ids <- seq_len(n_subj)
  methods <- LETTERS[seq_len(n_method)]
  rows <- vector("list", n_subj * n_method)
  kk <- 0L
  subj_eff <- rnorm(n_subj, 0, sig_subject)
  subj_time_eff <- matrix(rnorm(n_subj * n_time, 0, sig_subject_time), n_subj, n_time)

  for (s in ids) {
    for (m in seq_along(methods)) {
      keep_t <- sort(sample(seq_len(n_time), size = max(2L, ceiling((1 - miss) * n_time))))
      eps <- if (abs(rho) < 1e-12) {
        rnorm(length(keep_t), 0, sig_error)
      } else {
        as.numeric(stats::arima.sim(list(ar = rho), n = length(keep_t), sd = sig_error))
      }
      y <- subj_eff[s] + subj_time_eff[s, keep_t] +
        time_effect * (keep_t - mean(seq_len(n_time))) / n_time +
        (m - 1) * bias_scale + eps
      kk <- kk + 1L
      rows[[kk]] <- data.frame(
        y = y,
        id = factor(s),
        method = factor(methods[m], levels = methods),
        time = factor(keep_t, levels = seq_len(n_time))
      )
    }
  }

  do.call(rbind, rows[seq_len(kk)])
}

ccc_rm_raw_ar1_recommend <- function(row) {
  scalar_or_na <- function(x) {
    if (is.null(x) || !length(x)) return(NA_real_)
    suppressWarnings(as.numeric(x[[1L]]))
  }

  sag_hat <- scalar_or_na(row[["sigma2_subject_time"]])
  se_hat  <- scalar_or_na(row[["sigma2_error"]])
  rho_hat <- scalar_or_na(row[["ar1_rho_lag1"]])
  pval    <- scalar_or_na(row[["ar1_pval"]])

  sag_share <- if (is.finite(sag_hat) && is.finite(se_hat)) {
    sag_hat / max(1e-12, sag_hat + se_hat)
  } else {
    0
  }
  thr   <- if (sag_share > 0.25) 0.20 else 0.10
  p_thr <- if (sag_share > 0.25) 0.01 else 0.05

  is.finite(rho_hat) && is.finite(pval) && rho_hat >= thr && pval < p_thr
}

find_ccc_rm_false_positive_candidate <- function() {
  param_grid <- list(
    list(n_subj = 30L, n_time = 6L, n_method = 3L, miss = 0.35, sig_subject = 0.5, sig_error = 0.8, bias_scale = 0.5, time_effect = 1.0, sig_subject_time = 0.7),
    list(n_subj = 24L, n_time = 6L, n_method = 3L, miss = 0.25, sig_subject = 0.4, sig_error = 0.9, bias_scale = 0.6, time_effect = 0.9, sig_subject_time = 0.8),
    list(n_subj = 36L, n_time = 5L, n_method = 3L, miss = 0.30, sig_subject = 0.6, sig_error = 0.7, bias_scale = 0.5, time_effect = 1.1, sig_subject_time = 0.6)
  )

  for (params in param_grid) {
    for (seed in 1:80) {
      dat <- do.call(sim_ccc_rm_irregular, c(list(seed = seed, rho = 0), params))
      fit <- suppressMessages(
        ccc_rm_reml(dat, "y", "id", method = "method", time = "time", ar = "none")
      )
      sm <- as.data.frame(summary(fit))
      raw_reco <- vapply(seq_len(nrow(sm)), function(i) ccc_rm_raw_ar1_recommend(sm[i, , drop = FALSE]), logical(1))
      final_reco <- sm$use_ar1 %in% TRUE
      hit <- which(raw_reco & !final_reco)
      if (length(hit)) {
        return(list(
          seed = seed,
          params = params,
          summary = sm[hit[1], , drop = FALSE]
        ))
      }
    }
  }

  NULL
}

test_that("Dmat_type affects CCC as expected when biases flip over time", {
  set.seed(42)
  n_subj <- 200L
  n_time <- 6L
  id     <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  time   <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))

  sigA  <- 0.8
  sigAT <- 0.3
  sigE  <- 0.4

  # time-varying bias for B: +b, -b, +b, -b, ...
  b0 <- 0.35
  tnum <- as.integer(time)
  bias_t <- ifelse(tnum %% 2L == 1L,  b0, -b0)
  bias  <- ifelse(method == "B", bias_t, 0)

  u  <- rnorm(n_subj, 0, sqrt(sigA))[as.integer(id)]
  gIT <- rnorm(n_subj * n_time, 0, sqrt(sigAT))
  g  <- gIT[(as.integer(id) - 1L) * n_time + as.integer(time)]
  y  <- bias + u + g + rnorm(length(id), 0, sqrt(sigE))
  df <- data.frame(y, id, method, time)

  fit_avg <- suppressMessages(
    ccc_rm_reml(df, "y", "id", method = "method", time = "time",
                Dmat_type = "time-avg")
  )
  fit_typ <- suppressMessages(
    ccc_rm_reml(df, "y", "id", method = "method", time = "time",
                Dmat_type = "typical-visit")
  )

  # With alternating biases, squared-average is ~0, average of squares > 0,
  # so CCC(time-avg) should be >= CCC(typical-visit)
  c_avg <- fit_avg["A","B"]; c_typ <- fit_typ["A","B"]
  expect_gte(c_avg, c_typ)
})

test_that("Supplying a wrong-sized Dmat errors clearly", {
  set.seed(1)
  n_subj <- 10L; n_time <- 3L
  id     <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  time   <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))
  y <- rnorm(length(id))
  df <- data.frame(y, id, method, time)

  badD <- diag(5L)   # wrong dimension
  expect_error(
    ccc_rm_reml(df, "y", "id", method = "method", time = "time", Dmat = badD),
    "Dmat has incompatible dimension", fixed = FALSE
  )
})

test_that("summary adds sigma2_extra* columns when slope is enabled", {
  set.seed(2)
  n_subj <- 120L; n_time <- 4L
  id     <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  time   <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))

  # Build a genuine slope effect so sigma2_extra > 0
  tnum <- as.integer(time)
  t_c  <- center_by_id(tnum, id)
  slope_subj <- rnorm(n_subj, 0, 0.15)[as.integer(id)]

  y <- 0.3 * (method == "B") +
    slope_subj * t_c +
    rnorm(length(id), 0, 0.6)

  df <- data.frame(y, id, method, time, t_c = t_c)

  fit_slope <- ccc_rm_reml(df, "y", "id", method = "method", time = "time",
                            slope = "subject", slope_var = "t_c", ci = TRUE)

  # Summary should expose sigma2_extra columns
  sm <- summary(fit_slope, show_ci = "yes")
  extra_cols <- grep("^sigma2_extra", names(sm), value = TRUE)
  expect_true(length(extra_cols) >= 1)
  expect_true(any(is.finite(sm[[extra_cols[1]]])))

  # In the no-slope case, those columns should not be present
  fit_noslope <- ccc_rm_reml(df, "y", "id", method = "method", time = "time", ci = TRUE)
  sm0 <- summary(fit_noslope, show_ci = "yes")
  expect_length(grep("^sigma2_extra", names(sm0), value = TRUE), 0)
})

test_that("AR(1) path: fixed rho is carried in attributes", {
  set.seed(10)
  n_subj <- 50L; n_time <- 6L
  id     <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  time   <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  method <- factor(rep(rep(c("A","B"), each = n_time), times = n_subj))

  rho_true <- 0.6
  # simulate AR(1) per (subject,method) run
  y <- numeric(length(id))
  for (s in seq_len(n_subj)) {
    for (m in c("A","B")) {
      idx <- which(id == levels(id)[s] & method == m)
      y[idx] <- 0.2 * (m == "B") +
        as.numeric(stats::arima.sim(list(ar = rho_true), n = n_time, sd = 0.7))
    }
  }
  df <- data.frame(y, id, method, time)

  fit_ar <- ccc_rm_reml(df, "y", "id", method = "method", time = "time",
                         ar = "ar1", ar_rho = rho_true)
  rr <- attr(fit_ar, "ar_rho")
  expect_true(is.matrix(rr))
  expect_equal(rr["A","B"], rho_true, tolerance = 1e-12)

  # summary returns AR1 diagnostics columns (may have NAs but should exist)
  sm <- summary(fit_ar)
  expect_true("ar1_rho" %in% names(sm) || "ar1_rho_lag1" %in% names(sm))
  out <- capture.output(print(sm))
  expect_true(any(grepl("^AR\\(1\\) diagnostics$", out)))
})

test_that("AR(1) recommendation distinguishes IID from positive serial correlation", {
  dat_iid <- sim_ccc_rm_dat(seed = 7, rho = 0)
  fit_iid <- expect_no_message(
    ccc_rm_reml(dat_iid, "y", "id", method = "method", time = "time", ar = "none")
  )
  sm_iid <- as.data.frame(summary(fit_iid))
  expect_false(isTRUE(sm_iid$use_ar1[1]))
  expect_lt(sm_iid$ar1_rho_lag1[1], 0)

  dat_ar1 <- sim_ccc_rm_dat(seed = 1, rho = 0.6)
  fit_ar1_diag <- suppressMessages(
    ccc_rm_reml(dat_ar1, "y", "id", method = "method", time = "time", ar = "none")
  )
  sm_ar1 <- as.data.frame(summary(fit_ar1_diag))
  expect_true(isTRUE(sm_ar1$use_ar1[1]))
  expect_gt(sm_ar1$ar1_rho_lag1[1], 0.1)
})

test_that("requested AR(1) concordance is not replaced when a pair lacks repeated times", {
  dat <- data.frame(
    y = rnorm(12),
    id = factor(rep(1:6, each = 2)),
    method = factor(rep(c("A", "B"), 6)),
    time = factor(rep("visit1", 12))
  )
  expect_error(
    ccc_rm_reml(dat, "y", "id", method = "method", time = "time", ar = "ar1", verbose = FALSE),
    "not identifiable",
    class = "matrixCorr_covariance_error"
  )
  expect_error(
    ccc_rm_reml(dat, "y", "id", method = "method", time = "time", ar = "ar1", verbose = TRUE),
    "methods A and B",
    class = "matrixCorr_covariance_error"
  )
})

test_that("AR(1) recommendation is not triggered by an IID irregular-panel false positive", {
  cand <- find_ccc_rm_false_positive_candidate()
  skip_if(is.null(cand), "No IID irregular-panel raw false-positive candidate found on this platform/configuration.")

  row <- cand$summary[1, , drop = FALSE]
  expect_true(ccc_rm_raw_ar1_recommend(row))
  expect_false(isTRUE(row$use_ar1))
})


ccc_lin <- function(x, y, na.rm = TRUE) {
  stopifnot(length(x) == length(y))
  if (na.rm) {
    keep <- is.finite(x) & is.finite(y)
    x <- x[keep]; y <- y[keep]
  }
  if (length(x) < 2L) return(NA_real_)
  mx <- mean(x); my <- mean(y)
  vx <- stats::var(x); vy <- stats::var(y)
  sxy <- stats::cov(x, y)
  den <- vx + vy + (mx - my)^2
  if (!is.finite(den) || den <= 0) return(NA_real_)
  2 * sxy / den
}

test_that("ccc_rm_ustat reduces to Lin's CCC when T = 1", {
  set.seed(123)
  n <- 1500L
  u  <- rnorm(n, 0, 1.0)
  eA <- rnorm(n, 0, 0.7)
  eB <- rnorm(n, 0, 0.7)
  bias <- 0.3
  xA <- u + eA
  xB <- bias + u + eB

  # Lin on paired data
  c_lin <- ccc_lin(xA, xB)

  df <- data.frame(
    id     = factor(rep(seq_len(n), each = 2L)),
    method = factor(rep(c("A","B"), times = n)),
    time   = factor(rep(1L, 2L * n))
  )

  # INTERLEAVE A,B per subject (A1,B1,A2,B2,...)
  df$y <- c(rbind(xA, xB))

  c_us <- ccc_rm_ustat(df, response = "y", subject = "id", method = "method")
  c_us_AB <- unname(c_us["A","B"])

  # should match Lin very closely
  expect_equal(c_us_AB, c_lin, tolerance = 5e-3)
})

test_that("ccc_rm_reml (no time) approximates Lin's CCC when T = 1", {
  set.seed(124)
  n <- 1500L
  u  <- rnorm(n, 0, 1.0)
  eA <- rnorm(n, 0, 0.7)
  eB <- rnorm(n, 0, 0.7)
  bias <- 0.25
  xA <- u + eA
  xB <- bias + u + eB
  c_lin <- ccc_lin(xA, xB)

  df <- data.frame(
    id     = factor(rep(seq_len(n), each = 2L)),
    method = factor(rep(c("A","B"), times = n)),
    y      = c(rbind(xA, xB))
  )

  fit <- ccc_rm_reml(df, response = "y", subject = "id", method = "method")
  c_reml <- unname(fit["A","B"])

  expect_equal(c_reml, c_lin, tolerance = 1e-2)
})

test_that("repeated-measures CCC uses the subject argument name", {
  set.seed(432)
  n_subj <- 40L
  n_time <- 3L
  id <- factor(rep(seq_len(n_subj), each = 2L * n_time))
  method <- factor(rep(rep(c("A", "B"), each = n_time), times = n_subj))
  time <- factor(rep(rep(seq_len(n_time), times = 2L), times = n_subj))
  u <- rnorm(n_subj, 0, 1)[as.integer(id)]
  y <- u + 0.15 * (method == "B") + rnorm(length(id), 0, 0.3)
  df <- data.frame(y, id, method, time)

  fit_named <- ccc_rm_reml(
    df,
    response = "y",
    subject = "id",
    method = "method",
    time = "time",
    ci = FALSE
  )
  fit_positional <- ccc_rm_reml(
    df,
    "y",
    "id",
    method = "method",
    time = "time",
    ci = FALSE
  )

  expect_equal(unname(fit_named["A", "B"]), unname(fit_positional["A", "B"]))
})

test_that("repeated-measures CCC honors n_threads without changing estimates", {
  set.seed(433)
  df <- sim_ccc_rm_dat(seed = 9, rho = 0.2, n_subj = 50L, n_time = 4L)

  fit1 <- ccc_rm_reml(
    df,
    response = "y",
    subject = "id",
    method = "method",
    time = "time",
    n_threads = 1L,
    ci = FALSE
  )
  fit2 <- ccc_rm_reml(
    df,
    response = "y",
    subject = "id",
    method = "method",
    time = "time",
    n_threads = 2L,
    ci = FALSE
  )

  expect_equal(unname(fit1["A", "B"]), unname(fit2["A", "B"]), tolerance = 1e-12)
})

test_that("variance-component arguments without effect give a warning", {
  set.seed(8)
  d <- expand.grid(time = 1:3, method = c("A", "B"), subject = 1:12)
  d$y <- rnorm(12)[d$subject] + rnorm(nrow(d), sd = 0.5)
  fit <- function(fun, ...) fun(d, "y", "subject", method = "method", time = "time", ...)
  unused <- "matrixCorr_unused_argument"
  expect_no_warning(reference <- fit(ccc_rm_reml), class = unused)
  for (fun in list(ccc_rm_reml, icc_rm_reml, agreement_rm_avg, agreement_rm_visit)) {
    expect_warning(fit(fun, include_subj_method = FALSE), "include_subj_method = FALSE", class = unused)
    expect_warning(fit(fun, include_subj_time = FALSE), "vc_select = \"none\"", class = unused)
    expect_no_warning(fit(fun, include_subj_time = TRUE), class = unused)
    expect_no_warning(fit(fun, vc_select = "none", include_subj_method = FALSE), class = unused)
  }
  expect_warning(ignored <- fit(ccc_rm_reml, include_subj_method = FALSE), class = unused)
  expect_equal(estimate(ignored), estimate(reference))
  expect_no_warning(
    suppressWarnings(ccc_lmm_reml(d, "y", "subject", method = "method", time = "time"),
                     classes = "deprecatedWarning"),
    class = unused
  )
})

test_that("ccc_rm_reml intervals are Fisher z limits from the delta method standard error", {
  set.seed(1)
  n <- 30
  d <- expand.grid(subj = 1:n, time = 1:4, met = c("A", "B"))
  u <- stats::rnorm(n)
  d$y <- u[d$subj] + 0.3 * (d$met == "B") + stats::rnorm(nrow(d), sd = 0.6)
  fisher_limits <- function(r, se, level = 0.95) {
    q <- stats::qnorm(1 - (1 - level) / 2)
    z <- atanh(r)
    se_z <- se / (1 - r^2)
    pmax(0, tanh(z + c(-1, 1) * q * se_z))
  }
  for (ar in c("none", "ar1")) {
    fit <- ccc_rm_reml(d, "y", "subj", "met", time = "time", ci = TRUE, ar = ar)
    r <- fit$est["A", "B"]
    se <- attr(fit, "se_ccc")["A", "B"]
    expect_equal(c(fit$lwr.ci["A", "B"], fit$upr.ci["A", "B"]),
                 fisher_limits(r, se), tolerance = 1e-10)
    expect_identical(unname(attr(fit, "ci.method")["A", "B"]), "fisher-z")
    lev <- ccc_rm_reml(d, "y", "subj", "met", time = "time", ci = TRUE,
                       ar = ar, conf_level = 0.8)
    expect_equal(c(lev$lwr.ci["A", "B"], lev$upr.ci["A", "B"]),
                 fisher_limits(r, se, 0.8), tolerance = 1e-10)
  }
  # The other scales stay available.
  raw <- ccc_rm_reml(d, "y", "subj", "met", time = "time", ci = TRUE, ci_method = "raw")
  r <- raw$est["A", "B"]
  se <- attr(raw, "se_ccc")["A", "B"]
  expect_equal(c(raw$lwr.ci["A", "B"], raw$upr.ci["A", "B"]),
               pmin(1, pmax(0, r + c(-1, 1) * stats::qnorm(0.975) * se)), tolerance = 1e-10)
})

test_that("ccc_rm_reml Fisher z limits lie inside the unit interval for a CCC near 1", {
  set.seed(2)
  n <- 12
  d <- expand.grid(subj = 1:n, time = 1:3, met = c("A", "B"))
  u <- stats::rnorm(n, sd = 3)
  d$y <- u[d$subj] + stats::rnorm(nrow(d), sd = 0.1)
  fit <- ccc_rm_reml(d, "y", "subj", "met", time = "time", ci = TRUE)
  lim <- c(fit$lwr.ci["A", "B"], fit$upr.ci["A", "B"])
  expect_true(all(lim > 0 & lim < 1))
  expect_true(lim[1] < fit$est["A", "B"] && fit$est["A", "B"] < lim[2])
})
