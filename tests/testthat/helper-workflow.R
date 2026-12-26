# Fixtures shared by the workflow registry and plot tests.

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
