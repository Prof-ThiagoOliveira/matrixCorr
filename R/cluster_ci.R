#' Confidence intervals that delete whole clusters
#'
#' Computes jackknife confidence intervals by refitting a workflow once without
#' each cluster. Use it when the rows of a table are not
#' independent because they share a higher level, such as plots of the same
#' hybrid or patients of the same clinic.
#'
#' @param data Data frame before any preparation.
#' @param cluster Character. Name of the column in `data` that identifies the
#'   clusters. Missing values are an error.
#' @param fit Function of one data frame that returns a [fit_methods()] result.
#'   Put any preparation that uses other rows inside it, such as centring, so
#'   that it is repeated without each cluster.
#' @param conf_level Numeric in \eqn{(0,1)}. Confidence level.
#'
#' @details
#' The estimates are those of `fit(data)`. Only the intervals change. The
#' supported estimators are `pearson`, `spearman`, `ccc`, `icc`, `rmcorr`,
#' `ccc_rm_ustat`, `ba` and `ba_rm`. Any other estimator is an error, as are
#' percentile or regression-based limits of agreement, `ba_rm()` with a slope,
#' and thresholded results.
#'
#' Let \eqn{g} be the estimate on the scale of the interval, \eqn{g_{(j)}} the
#' estimate without cluster \eqn{j}, and \eqn{G} the number of clusters that
#' contribute to it. The interval is
#' \deqn{g \pm t_{G-1}\left\{\frac{G-1}{G}\sum_j (g_{(j)}-\bar g_{(\cdot)})^2
#' \right\}^{1/2}.}
#' The scale is Fisher's z for correlations and the CCC, half the log variance
#' ratio for the ICC, which is Fisher's z for a single reading and two raters,
#' and the measurement scale for the bias and limits of agreement.
#'
#' A cluster contributes when its deletion changes the estimate or its sample
#' size. An estimate with fewer than three contributing clusters, or one that
#' is undefined without a contributing cluster, has no interval. A message is
#' given for fewer than ten clusters, where the intervals can be too short. They
#' are also too short with strongly skewed cluster effects.
#'
#' A subject in two clusters of the same analysis is an error. This is checked
#' when the subject column of the workflow is in `data`. Warnings and messages
#' of the refits are not repeated.
#'
#' @return A list of class `cluster_ci` with components:
#' \describe{
#'   \item{`estimates`}{One row per estimate, with `lwr`, `upr`, the standard
#'     error `se` on the scale named in `interval_scale`, and the number of
#'     contributing clusters `n_clusters`. [tidy()] returns this table.}
#'   \item{`without`}{Matrix of the estimates without each cluster, with the
#'     rows of `estimates` and one column per cluster.}
#'   \item{`cluster`, `clusters`, `conf_level`}{The column, its values and the
#'     confidence level.}
#' }
#'
#' @seealso [fit_methods()], [method_spec()]
#' @examples
#' # Eight hybrids with five plots each.
#' set.seed(7)
#' plots <- data.frame(hybrid = rep(LETTERS[1:8], each = 5))
#' plots$manual <- 200 + rep(rnorm(8, sd = 12), each = 5) + rnorm(40, sd = 8)
#' plots$uav <- plots$manual - 10 + rep(rnorm(8, sd = 8), each = 5) +
#'   rnorm(40, sd = 6)
#'
#' protocol <- function(data) {
#'   fit_methods(data, c("ccc", "ba"), vars = c("uav", "manual"))
#' }
#' by_hybrid <- cluster_ci(plots, "hybrid", protocol)
#' by_hybrid
#' tidy(by_hybrid)
#'
#' # The intervals of the workflow itself treat the plots as independent.
#' tidy(fit_methods(plots, c("ccc", "ba"), vars = c("uav", "manual"),
#'                  defaults = list(ci = TRUE)))
#'
#' # The estimates without each hybrid give an interval for a new quantity,
#' # here the width of the limits of agreement.
#' width <- by_hybrid$without[4, ] - by_hybrid$without[3, ]
#' se <- sqrt(7 / 8 * sum((width - mean(width))^2))
#' with(tidy(by_hybrid), estimate[4] - estimate[3]) + c(-1, 1) * qt(0.975, 7) * se
#'
#' @author Thiago de Paula Oliveira
#' @export
cluster_ci <- function(data, cluster, fit, conf_level = 0.95) {
  if (!is.data.frame(data)) {
    abort_bad_arg("data", message = "must be a data frame.")
  }
  check_scalar_character(cluster, arg = "cluster")
  check_required_cols(data, cluster)
  if (!is.function(fit)) {
    abort_bad_arg("fit", message = "must be a function of the data that returns a {.fn fit_methods} result.")
  }
  check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  ids <- as.character(data[[cluster]])
  if (anyNA(ids)) {
    abort_bad_arg("cluster", message = "column {.val {cluster}} has missing values.")
  }
  clusters <- unique(ids)
  if (length(clusters) < 3L) {
    abort_bad_arg("cluster", message = "needs at least three clusters (found {length(clusters)}).")
  }

  full <- .mc_cluster_rows(fit(data))
  .mc_cluster_check(full$tasks, data, ids)
  table <- full$table
  k <- length(clusters)
  without <- matrix(NA_real_, nrow(table), k, dimnames = list(NULL, clusters))
  contributes <- matrix(FALSE, nrow(table), k)
  sizes <- c("n_complete", "n_obs", "n_subjects")
  scale <- .mc_cluster_scale(table)
  # Rounding is judged against one for coefficients and the estimate otherwise.
  unit <- ifelse(scale == "identity", abs(table$estimate), 1)
  for (j in seq_len(k)) {
    part <- tryCatch(
      suppressMessages(suppressWarnings(
        .mc_cluster_rows(fit(.mc_slice_rows(data, which(ids != clusters[j]))))
      )),
      error = function(e) {
        .mc_abort(c(
          "The workflow could not be fitted without cluster {.val {clusters[j]}}.",
          "i" = "{.code on_error = \"continue\"} in {.fn fit_methods} keeps the other estimates."
        ), parent = e)
      }
    )
    rows <- match(full$key, part$key)
    without[, j] <- part$table$estimate[rows]
    changed <- abs(without[, j] - table$estimate) > 1e-10 * unit
    resized <- rowSums(part$table[rows, sizes] != table[sizes], na.rm = TRUE) > 0
    contributes[, j] <- is.na(rows) | changed %in% c(TRUE, NA) | resized
  }

  n <- rowSums(contributes)
  centre <- .mc_cluster_z(table$estimate, scale, table$n_raters)
  z <- .mc_cluster_z(without, scale, table$n_raters)
  usable <- is.finite(centre) & n >= 3 & rowSums(contributes & !is.finite(z)) == 0
  z[!contributes] <- 0
  middle <- rowSums(z) / n
  se <- sqrt((n - 1) / n * rowSums(contributes * (z - middle)^2))
  se[!usable] <- NA_real_
  half <- stats::qt((1 - conf_level) / 2, pmax(n - 1, 1), lower.tail = FALSE) * se

  keep <- c("name", "dataset", "method", "statistic", "grouping", full$groups, "item1", "item2", "estimate")
  estimates <- table[keep]
  estimates$lwr <- .mc_cluster_back(centre - half, scale, table$n_raters)
  estimates$upr <- .mc_cluster_back(centre + half, scale, table$n_raters)
  estimates$se <- se
  estimates$conf_level <- conf_level
  estimates$ci_method <- "cluster_jackknife"
  estimates$interval_scale <- unname(c(
    identity = "measurement", fisher = "Fisher z",
    single = "half log variance ratio", average = "half log variance ratio"
  )[scale])
  estimates$n_clusters <- n
  rownames(estimates) <- NULL

  if (!all(usable)) {
    cli::cli_warn(c(
      "{sum(!usable)} of {length(usable)} estimate{?s} {?has/have} no cluster interval.",
      "i" = "An interval needs three contributing clusters and an estimate without each of them."
    ))
  }
  if (any(usable & n < 10)) {
    fewest <- min(n[usable])
    cli::cli_inform("Some intervals rest on only {fewest} clusters and can be too short.")
  }
  structure(
    list(estimates = estimates, without = without, cluster = cluster,
         clusters = clusters, conf_level = conf_level),
    class = "cluster_ci"
  )
}

# The requested estimates of a workflow, with a key that identifies each of
# them in a refit.
.mc_cluster_rows <- function(fits) {
  if (!inherits(fits, "matrixCorr_fitset")) {
    abort_bad_arg("fit", message = "must return the result of {.fn fit_methods}.")
  }
  tasks <- attr(fits, "tasks")
  pieces <- lapply(tasks, function(task) .mc_tidy_task(task, fits[[task$specification]]))
  used <- vapply(pieces, function(piece) is.data.frame(piece) && nrow(piece) > 0L, logical(1))
  if (!any(used)) .mc_abort("The workflow has no successful estimate.")
  ids <- rep(vapply(tasks[used], `[[`, "", "task_id"), vapply(pieces[used], nrow, 1L))
  table <- as.data.frame(.mc_stack_frames(pieces[used]))
  if ("selected" %in% names(table)) {
    keep <- !table$selected %in% FALSE
    table <- table[keep, , drop = FALSE]
    ids <- ids[keep]
  }
  key <- paste(ids, table$statistic, table$item1, table$item2, sep = "\r")
  if (anyDuplicated(key)) abort_internal("Two estimates of the workflow share one key.")
  list(tasks = tasks, table = table, key = key,
       groups = unique(unlist(lapply(tasks, function(task) names(task$group)), use.names = FALSE)))
}

.mc_cluster_check <- function(tasks, data, ids) {
  supported <- c("pearson", "spearman", "ccc", "icc", "rmcorr", "ccc_rm_ustat", "ba", "ba_rm")
  for (task in tasks) {
    args <- task$args
    reason <- if (!task$estimator %in% supported) {
      "{.fn {task$fun}} has no cluster interval"
    } else if (identical(args$limits, "percentile") || identical(args$model, "linear")) {
      "percentile and regression-based limits of agreement have no cluster interval"
    } else if (task$estimator == "ba_rm" && isTRUE(args$include_slope)) {
      "{.fn ba_rm} with a slope has no cluster interval"
    } else if (isTRUE(args$threshold > 0) || isTRUE(args$threshold_fdr > 0)) {
      "the pairs of a thresholded result can change without a cluster"
    }
    if (!is.null(reason)) {
      abort_bad_arg("fit", message = paste0("specification {.val {task$specification}}: ", reason, "."))
    }
  }

  known <- Filter(function(task) isTRUE(task$design_supplied$subject %in% names(data)), tasks)
  columns <- unique(lapply(known, function(task) c(task$design_supplied$subject, names(task$group))))
  for (cols in columns) {
    subject <- cols[1L]
    # A subject label can be reused in another group, so groups are kept apart.
    present <- lapply(data[intersect(cols, names(data))], as.character)
    observed <- !is.na(present[[subject]])
    unit <- do.call(paste, c(present, sep = "\r"))[observed]
    first <- match(unit, unit)
    split <- ids[observed] != ids[observed][first]
    if (any(split)) {
      abort_bad_arg("cluster",
        message = "subject {.val {present[[subject]][observed][split][1L]}} is in more than one cluster.")
    }
  }
}

.mc_cluster_scale <- function(table) {
  ifelse(
    table$statistic %in% c("bias", "loa_lower", "loa_upper"), "identity",
    ifelse(table$method != "icc", "fisher",
           if ("unit" %in% names(table)) ifelse(table$unit %in% "average", "average", "single") else "single")
  )
}

.mc_cluster_z <- function(x, scale, raters) {
  bounded <- scale != "identity"
  inside <- is.finite(x) & (!bounded | x < 1 - 1e-12)
  x[!inside] <- NA_real_
  fisher <- scale == "fisher"
  single <- scale == "single"
  average <- scale == "average"
  out <- x
  pick <- function(rows) if (is.matrix(x)) x[rows, , drop = FALSE] else x[rows]
  put <- function(rows, value) {
    if (is.matrix(out)) out[rows, ] <<- value else out[rows] <<- value
  }
  if (any(fisher)) put(fisher, .mc_jackknife_z(pick(fisher)))
  if (any(single)) {
    ratio <- (1 + (raters[single] - 1) * pick(single)) / (1 - pick(single))
    ratio[!is.finite(ratio) | ratio <= 0] <- NA_real_
    put(single, log(ratio) / 2)
  }
  if (any(average)) put(average, -log1p(-pick(average)) / 2)
  out
}

.mc_cluster_back <- function(z, scale, raters) {
  out <- z
  fisher <- scale == "fisher"
  single <- scale == "single"
  average <- scale == "average"
  out[fisher] <- tanh(z[fisher])
  out[single] <- 1 - raters[single] / (exp(2 * z[single]) + raters[single] - 1)
  out[average] <- -expm1(-2 * z[average])
  out
}

#' @export
tidy.cluster_ci <- function(x, ...) x$estimates

#' @export
print.cluster_ci <- function(x, digits = 4, ...) {
  cat(sprintf("%g%% confidence intervals that delete one cluster at a time\n", 100 * x$conf_level))
  cat(sprintf("  Clusters: %d values of %s\n\n", length(x$clusters), x$cluster))
  table <- x$estimates
  constant <- vapply(table, function(column) length(unique(column)) == 1L, logical(1))
  labels <- c("dataset", "method", "grouping", "item1", "item2")
  hidden <- c(labels[constant[labels]], "se", "conf_level", "ci_method", "interval_scale")
  table <- table[setdiff(names(table), hidden)]
  numbers <- intersect(c("estimate", "lwr", "upr", "se"), names(table))
  table[numbers] <- lapply(table[numbers], round, digits = digits)
  print(table, row.names = FALSE, ...)
  invisible(x)
}
