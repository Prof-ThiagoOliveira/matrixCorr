#' @title Pairwise Pearson correlation
#'
#' @description
#' Computes pairwise Pearson correlations for the numeric columns of a matrix
#' or data frame using a high-performance 'C++' backend. Optional Fisher-z and
#' jackknife confidence intervals are available.
#'
#' @param data A numeric matrix or a data frame with at least two numeric
#' columns. All non-numeric columns will be excluded. Each column must have
#' at least two non-missing values.
#' @param na_method Character scalar controlling missing-data handling.
#'   \code{"error"} rejects missing, \code{NaN}, and infinite values.
#'   \code{"pairwise"} recomputes each correlation on its own pairwise
#'   complete-case overlap. This is permissive, but different matrix entries
#'   may be based on different rows. \code{"complete"} performs listwise
#'   deletion once across the retained numeric columns and then computes the
#'   estimator on the common complete sample.
#' @param ci Logical (default \code{FALSE}). If \code{TRUE}, attach pairwise
#' confidence intervals for the off-diagonal Pearson correlations.
#' @param conf_level Confidence level used when \code{ci = TRUE}. Default is
#' \code{0.95}.
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads. Defaults to
#'   \code{getOption("matrixCorr.threads", 1L)}.
#' @param output Output representation for the computed estimates.
#'   \itemize{
#'   \item \code{"matrix"} (default): full dense matrix; best when you need
#'   matrix algebra, dense heatmaps, or full compatibility with existing code.
#'   \item \code{"sparse"}: sparse matrix from \pkg{Matrix} containing only
#'   retained entries; best when many values are dropped by thresholding.
#'   \item \code{"edge_list"}: long-form data frame with columns
#'   \code{row}, \code{col}, \code{value}; convenient for filtering, joins,
#'   and network-style workflows.
#'   }
#' @param threshold Non-negative absolute-value filter for non-matrix outputs:
#'   keep entries with \code{abs(value) >= threshold}. Use
#'   \code{threshold > 0} when you want only stronger associations (typically
#'   with \code{output = "sparse"} or \code{"edge_list"}). Keep
#'   \code{threshold = 0} to retain all values. Must be \code{0} when
#'   \code{output = "matrix"}.
#' @param diag Logical; whether to include diagonal entries in
#'   \code{"sparse"} and \code{"edge_list"} outputs.
#' @param ci_method Character; interval used when \code{ci = TRUE}. \code{"fisher"}
#'   (default) assumes bivariate normal data. \code{"jackknife"} suits data with
#'   heavy tails or skewness. \code{"bca"} and \code{"percentile"} give bootstrap
#'   intervals. See Details.
#' @param n_boot Positive integer; number of bootstrap replicates when
#'   \code{ci_method} is \code{"bca"} or \code{"percentile"}. Supplying it
#'   with another method gives a warning.
#' @param seed Optional positive integer seed for the bootstrap. With
#'   \code{NULL}, the seed is drawn from R's random number generator, so
#'   \code{set.seed()} makes the intervals reproducible. Only used with
#'   \code{ci_method} \code{"bca"} or \code{"percentile"}.
#'
#' @return A symmetric numeric matrix where the \code{(i, j)}-th element is
#' the Pearson correlation between the \code{i}-th and \code{j}-th
#' numeric columns of the input. When \code{ci = TRUE}, the object also
#' carries a \code{ci} attribute with elements \code{est}, \code{lwr.ci},
#' \code{upr.ci}, and \code{conf.level}. When pairwise-complete evaluation is
#' used, pairwise sample sizes are stored in \code{attr(x, "diagnostics")$n_complete}.
#'
#' @details
#' Let \eqn{X \in \mathbb{R}^{n \times p}} be a
#' numeric matrix with rows as observations and columns as variables, and let
#' \eqn{\mathbf{1} \in \mathbb{R}^n} denote the all-ones vector. Define the column
#' means \eqn{\mu = (1/n)\,\mathbf{1}^\top X} and the centred cross-product
#' matrix
#' \deqn{ S \;=\; (X - \mathbf{1}\mu)^\top (X - \mathbf{1}\mu)
#'       \;=\; X^\top \!\Big(I_n - \tfrac{1}{n}\mathbf{1}\mathbf{1}^\top\Big) X
#'       \;=\; X^\top X \;-\; n\,\mu\,\mu^\top. }
#' The (unbiased) sample covariance is
#' \deqn{ \widehat{\Sigma} \;=\; \tfrac{1}{n-1}\,S, }
#' and the sample standard deviations are \eqn{s_i = \sqrt{\widehat{\Sigma}_{ii}}}.
#' The Pearson correlation matrix is obtained by standardising \eqn{\widehat{\Sigma}}, and it is given by
#' \deqn{ R \;=\; D^{-1/2}\,\widehat{\Sigma}\,D^{-1/2}, \qquad
#'       D \;=\; \mathrm{diag}(\widehat{\Sigma}_{11},\ldots,\widehat{\Sigma}_{pp}), }
#' equivalently, entrywise \eqn{R_{ij} = \widehat{\Sigma}_{ij}/(s_i s_j)} for
#' \eqn{i \neq j} and \eqn{R_{ii} = 1}. With \eqn{1/(n-1)} scaling,
#' \eqn{\widehat{\Sigma}} is unbiased for the covariance; the induced
#' correlations are biased in finite samples.
#'
#' The implementation forms \eqn{X^\top X} via a BLAS
#' symmetric rank-\eqn{k} update (SYRK) on the upper triangle, then applies the
#' rank-1 correction \eqn{-\,n\,\mu\,\mu^\top} to obtain \eqn{S} without
#' explicitly materialising \eqn{X - \mathbf{1}\mu}. After scaling by
#' \eqn{1/(n-1)}, triangular normalisation by \eqn{D^{-1/2}} yields \eqn{R},
#' which is then symmetrised to remove round-off asymmetry. Tiny negative values
#' on the covariance diagonal due to floating-point rounding are truncated to
#' zero before taking square roots.
#'
#' If a variable has zero variance (\eqn{s_i = 0}), the corresponding row and
#' column of \eqn{R} are set to \code{NA}. When
#' \code{na_method = "pairwise"}, each \eqn{(i,j)} correlation is recomputed on
#' the pairwise complete-case overlap of columns \eqn{i} and \eqn{j}.
#'
#' With \code{ci_method = "fisher"}, confidence intervals are computed from
#' the observed pairwise Pearson correlation \eqn{r_{ij}} and the pairwise
#' complete-case sample size \eqn{n_{ij}}:
#' \deqn{
#' z_{ij} = \operatorname{atanh}(r_{ij}), \qquad
#' \operatorname{SE}(z_{ij}) = \frac{1}{\sqrt{n_{ij} - 3}}.
#' }
#' With \eqn{z_{1-\alpha/2} = \Phi^{-1}(1 - \alpha/2)}, the confidence limits are
#' \deqn{
#' \tanh\!\bigl(z_{ij} - z_{1-\alpha/2}\operatorname{SE}(z_{ij})\bigr)
#' \;\;\text{and}\;\;
#' \tanh\!\bigl(z_{ij} + z_{1-\alpha/2}\operatorname{SE}(z_{ij})\bigr).
#' }
#' Confidence intervals are reported only when \eqn{n_{ij} > 3}. This standard
#' error assumes bivariate normal data. With heavy tailed or skewed dependent
#' data the intervals are too narrow, and a larger sample does not correct them.
#'
#' With \code{ci_method = "jackknife"}, the standard error comes from the data.
#' Let \eqn{z_{(k)}} be the transformed correlation without observation
#' \eqn{k}, and \eqn{\bar z} the mean of these \eqn{n} values. Then
#' \deqn{
#' \operatorname{SE}_J(z) = \sqrt{\frac{n - 1}{n}
#'   \sum_{k=1}^{n} \bigl(z_{(k)} - \bar z\bigr)^2},
#' }
#' and the limits are \eqn{\tanh\{z \pm t_{n-1,\,1-\alpha/2}
#' \operatorname{SE}_J(z)\}}. The estimate does not change. The interval needs
#' finite fourth moments and is approximate in small samples. For independent
#' skewed variables it can be too narrow, and the Fisher interval is
#' then the better choice. \code{summary()} reports no p-value with this method,
#' because its test assumes bivariate normal data. Limits are \code{NA} when the correlation equals one
#' in absolute value, or does so after one observation is removed.
#'
#' With \code{ci_method = "bca"}, the limits are bias corrected and accelerated
#' bootstrap limits (Efron, 1987). Rows are resampled with replacement
#' \code{n_boot} times, giving replicates \eqn{r^*_b}. With \eqn{r_{(k)}} the
#' correlation without observation \eqn{k}, \eqn{\bar r} their mean and
#' \eqn{d_k = \bar r - r_{(k)}}, the bias correction and acceleration are
#' \deqn{
#' \hat z_0 = \Phi^{-1}\Bigl(\frac{\#\{r^*_b < r\}}{B}\Bigr), \qquad
#' \hat a = \frac{\sum_k d_k^3}{6 \bigl(\sum_k d_k^2\bigr)^{3/2}},
#' }
#' where \eqn{B} counts the finite replicates and ties with \eqn{r} are not
#' counted. The limits are the bootstrap quantiles at levels
#' \deqn{
#' \Phi\Bigl(\hat z_0 + \frac{\hat z_0 + z_{\gamma}}
#'   {1 - \hat a (\hat z_0 + z_{\gamma})}\Bigr), \qquad
#' \gamma = \alpha/2,\ 1 - \alpha/2.
#' }
#' With \code{ci_method = "percentile"}, the levels are \eqn{\alpha/2} and
#' \eqn{1 - \alpha/2}. Quantiles interpolate the ordered replicates at rank
#' \eqn{(B + 1)\gamma} on the normal scale, as in Davison and Hinkley (1997,
#' Section 5.3) and \code{boot::boot.ci()}. Replicates that are not finite are
#' dropped and counted. The acceleration is computed on the correlation scale,
#' with the jackknife values centred on their mean as in Efron and Tibshirani
#' (1993, Section 14.3). The jackknife influence values of
#' \code{boot::empinf()} centre on the estimate instead, which changes
#' \eqn{\hat a} slightly.
#' Limits are \code{NA}, with the reason in \code{ci(x)$bootstrap$status}, when
#' no replicate lies on one side of the estimate, the jackknife values are all
#' equal or not all finite, the adjustment is singular, or the adjusted level
#' needs a rank outside \eqn{1, \ldots, B}, which means \code{n_boot} is too
#' small. Another interval is never substituted. Each pair of columns draws from
#' its own random stream, so the limits do not depend on the number of threads.
#' The bootstrap needs finite fourth moments and independent rows. In
#' simulations with 15 to 100 rows, both bootstrap intervals covered less often
#' than the nominal level, most of all with heavy tails, strong correlation or
#' few rows, and the jackknife interval came closer to it. \code{summary()}
#' reports no p-value with either bootstrap method.
#'
#' \strong{Computational complexity.} The dominant cost is \eqn{O(n p^2)} flops
#' with \eqn{O(p^2)} memory. Bootstrap intervals cost \eqn{O(B n p^2)}, with
#' \eqn{O(B)} memory for each thread.
#'
#' @note `na_method = "complete"` is useful when a common analysis sample is
#' required across all matrix entries. For covariance- or cross-product-based
#' correlations, it also avoids the non-positive-semidefinite matrices that can
#' arise from pairwise deletion. A common complete sample, including data with
#' no missing values, produces a Gram matrix of centred and scaled columns, so
#' positive semidefiniteness is guaranteed when every coefficient is defined
#' and finite. Pairwise deletion does not provide that guarantee. A positive
#' hard threshold on sparse output does not preserve it, and an edge list or a
#' result without the unit diagonal is not a complete joint correlation matrix.
#' The structural classification is recorded in \code{psd_status} and
#' \code{psd_reason}. Read them with \code{attr(result, "psd_status", exact = TRUE)}
#' and \code{attr(result, "psd_reason", exact = TRUE)}. This is not a numerical
#' eigenvalue check. Arbitrary changes to the stored entries can invalidate the
#' recorded classification.
#'
#' @references
#' Pearson, K. (1895). "Notes on regression and inheritance in the case of
#' two parents". Proceedings of the Royal Society of London, 58, 240-242.
#'
#' Efron, B. (1987). Better bootstrap confidence intervals. Journal of the
#' American Statistical Association, 82(397), 171-185.
#'
#' Efron, B. and Tibshirani, R. J. (1993). An Introduction to the Bootstrap.
#' Chapman and Hall.
#'
#' Davison, A. C. and Hinkley, D. V. (1997). Bootstrap Methods and Their
#' Application. Cambridge University Press.
#'
#' @examples
#' # How closely does timber volume increase with trunk diameter on the original scales?
#' estimate(pearson_corr(datasets::trees))["Girth", "Volume"]
#'
#' ## MVN with AR(1) correlation
#' set.seed(123)
#' p <- 6; n <- 300; rho <- 0.5
#' # true correlation
#' Sigma <- rho^abs(outer(seq_len(p), seq_len(p), "-"))
#' L <- chol(Sigma)
#' # MVN(n, 0, Sigma)
#' X <- matrix(rnorm(n * p), n, p) %*% L
#' colnames(X) <- paste0("V", seq_len(p))
#'
#' pr <- pearson_corr(X)
#' print(pr, digits = 2)
#' summary(pr)
#' estimate(pr)
#' tidy(pr)
#' plot(pr)
#'
#' ## Confidence intervals
#' pr_ci <- pearson_corr(X[, 1:3], ci = TRUE)
#' ci(pr_ci)
#' confint(pr_ci)
#' # Intervals that do not assume normal data
#' ci(pearson_corr(datasets::trees, ci = TRUE, ci_method = "jackknife"))
#' ci(pearson_corr(datasets::trees, ci = TRUE, ci_method = "bca", n_boot = 999, seed = 1))
#'
#' ## Compare pearson_corr() with base R and the population correlations
#' Rhat <- estimate(pr)
#' Rbase <- stats::cor(X)
#' # Count each variable pair once. The diagonal is always one.
#' off <- upper.tri(Sigma)
#' mae <- mean(abs(Rhat[off] - Sigma[off]))
#' # Both methods give the same sample estimates to numerical precision.
#' # Their errors relative to Sigma reflect sampling variation.
#' round(c(pearson_vs_cor = mean(abs(Rhat[off] - Rbase[off])),
#'         pearson_vs_Sigma = mae,
#'         cor_vs_Sigma = mean(abs(Rbase[off] - Sigma[off]))), 6)
#'
#' # Repeat with a larger sample from the same population.
#' n2 <- 2000
#' X2 <- matrix(rnorm(n2 * p), n2, p) %*% L
#' Rhat2 <- estimate(pearson_corr(X2))
#' # Smaller mean absolute error indicates closer agreement with Sigma.
#' c(n300 = mae, n2000 = mean(abs(Rhat2[off] - Sigma[off])))
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(pr)
#' }
#'
#' @useDynLib matrixCorr, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @seealso \code{\link{print.pearson_corr}}, \code{\link{plot.pearson_corr}}
#' @author Thiago de Paula Oliveira
#' @export
pearson_corr <- function(data,
                         na_method = c("error", "pairwise", "complete"),
                         ci = FALSE,
                         conf_level = 0.95,
                         n_threads = getOption("matrixCorr.threads", 1L),
                         output = c("matrix", "sparse", "edge_list"),
                         threshold = 0,
                         diag = TRUE,
                         ci_method = c("fisher", "jackknife", "bca", "percentile"),
                         n_boot = 1000L,
                         seed = NULL,
                         ...) {
  ci_method <- match_arg(ci_method, c("fisher", "jackknife", "bca", "percentile"),
                         arg_name = "ci_method")
  jackknife <- identical(ci_method, "jackknife")
  bootstrap <- if (isTRUE(ci)) {
    .mc_bootstrap_settings(ci_method, n_boot, seed, !missing(n_boot), !missing(seed))
  }
  .mc_corr_wrapper(
    data = data,
    dots = list(...),
    na_method = na_method,
    na_method_missing = missing(na_method),
    ci = ci,
    conf_level = conf_level,
    n_threads = n_threads,
    output = output,
    threshold = threshold,
    diag = diag,
    estimator_class = "pearson_corr",
    method = "pearson",
    description = "Pairwise Pearson correlation matrix",
    kernel_matrix = pearson_matrix_cpp,
    kernel_pairwise = if (jackknife) {
      .mc_pearson_jackknife_kernel
    } else if (!is.null(bootstrap)) {
      function(data, return_ci, conf_level) {
        .mc_pearson_bootstrap_kernel(data, return_ci, conf_level, bootstrap)
      }
    } else {
      pearson_matrix_pairwise_cpp
    },
    kernel_threshold = pearson_threshold_triplets_cpp,
    min_n = 2L,
    symmetric = TRUE,
    thresholded_output = TRUE,
    structure_matrix = .mc_structure_pearson_matrix,
    structure_matrix_fast = .mc_structure_pearson_matrix_fast,
    ci_label = if (jackknife) "jackknife_fisher_z" else bootstrap$label
  )
}

.mc_pearson_bootstrap_kernel <- function(data, return_ci, conf_level, settings) {
  out <- pearson_matrix_pairwise_cpp(data, return_ci = FALSE)
  if (isTRUE(return_ci)) {
    fit <- .mc_pair_bootstrap(data, concordance = FALSE, settings, conf_level)
    out[c("lwr", "upr", "bootstrap")] <- fit[c("lwr", "upr", "bootstrap")]
    out$conf_level <- conf_level
  }
  out
}

.mc_pearson_jackknife_kernel <- function(data, return_ci, conf_level) {
  out <- pearson_matrix_pairwise_cpp(data, return_ci = FALSE)
  if (isTRUE(return_ci)) {
    se <- pair_jackknife_se_cpp(data, concordance = FALSE)
    out[c("lwr", "upr")] <- .mc_jackknife_limits(out$est, se, out$n_complete, conf_level)
    out$conf_level <- conf_level
  }
  out
}

.mc_structure_pearson_matrix <- function(mat,
                                         dimnames = NULL,
                                         diagnostics = NULL,
                                         ci_attr = NULL,
                                         conf_level = NULL) {
  if (!is.null(dimnames)) {
    dimnames(mat) <- dimnames
  }
  .mc_new_corr_matrix(
    mat = mat,
    estimator_class = "pearson_corr",
    method = "pearson",
    description = "Pairwise Pearson correlation matrix",
    output = "matrix",
    threshold = 0,
    diag = TRUE,
    diagnostics = diagnostics,
    ci = ci_attr,
    conf.level = conf_level,
    symmetric = TRUE
  )
}

.mc_structure_pearson_matrix_fast <- function(mat,
                                              dimnames = NULL,
                                              diagnostics = NULL,
                                              ci_attr = NULL,
                                              conf_level = NULL) {
  if (!is.null(dimnames)) {
    dimnames(mat) <- dimnames
  }
  class(mat) <- c("corr_matrix", "pearson_corr", "corr_result", "matrix")
  attr(mat, "method") <- "pearson"
  attr(mat, "description") <- "Pairwise Pearson correlation matrix"
  attr(mat, "package") <- "matrixCorr"
  attr(mat, "output") <- "matrix"
  attr(mat, "threshold") <- 0
  attr(mat, "diag") <- TRUE
  attr(mat, "corr_result") <- TRUE
  attr(mat, "corr_output_class") <- "corr_matrix"
  attr(mat, "corr_estimator_class") <- "pearson_corr"
  attr(mat, "corr_dim") <- as.integer(dim(mat))
  attr(mat, "corr_dimnames") <- dimnames(mat)
  attr(mat, "corr_symmetric") <- TRUE
  if (!is.null(diagnostics)) {
    attr(mat, "diagnostics") <- diagnostics
  }
  if (!is.null(ci_attr)) {
    attr(mat, "ci") <- ci_attr
    attr(mat, "conf.level") <- conf_level
  }
  mat
}

.mc_pearson_pairwise_summary <- function(object,
                                         digits = 4,
                                         ci_digits = 3,
                                         show_ci = NULL) {
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )
  check_inherits(object, "pearson_corr")

  .mc_pairwise_matrix_summary(
    object,
    class_name = "summary.pearson_corr",
    digits = digits,
    ci_digits = ci_digits,
    show_ci = show_ci,
    include_p = NULL
  )
}


#' @rdname pearson_corr
#' @method print pearson_corr
#' @title Print Method for \code{pearson_corr} Objects
#'
#' @param x An object of class \code{pearson_corr}.
#' @param digits Integer; number of decimal places to print in the concordance
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param ci_digits Integer; digits for Pearson confidence limits.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param ... Additional arguments passed to \code{print}.
#'
#' @return Invisibly returns the \code{pearson_corr} object.
#' @author Thiago de Paula Oliveira
#' @export
print.pearson_corr <- function(x, digits = 4, n = NULL,
                               topn = NULL,
                               max_vars = NULL,
                               width = NULL,
                               ci_digits = 3,
                               show_ci = NULL,
                               ...) {
  .mc_print_corr_matrix(
    x,
    header = "Pearson correlation matrix",
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
  invisible(x)
}

#' @rdname pearson_corr
#' @method plot pearson_corr
#' @title Plot Method for \code{pearson_corr} Objects
#'
#' @param x An object of class \code{pearson_corr}.
#' @param title Plot title. Default is \code{"Pearson correlation heatmap"}.
#' @param low_color Color for the minimum correlation. Default is
#' \code{"indianred1"}.
#' @param high_color Color for the maximum correlation. Default is
#' \code{"steelblue1"}.
#' @param mid_color Color for zero correlation. Default is \code{"white"}.
#' @param value_text_size Font size for displaying correlation values. Default
#' is \code{4}.
#' @param ci_text_size Text size for confidence intervals in the heatmap.
#' @param show_value Logical; if \code{TRUE} (default), overlay numeric values
#'   on the heatmap tiles.
#' @param ... Additional arguments passed to \code{ggplot2::theme()} or other
#' \code{ggplot2} layers.
#'
#' @return A \code{ggplot} object representing the heatmap.
#' @import ggplot2
#' @author Thiago de Paula Oliveira
#' @export
plot.pearson_corr <-
  function(x, title = "Pearson correlation heatmap",
           low_color = "indianred1", high_color = "steelblue1",
           mid_color = "white", value_text_size = 4,
           ci_text_size = 3, show_value = TRUE, ...) {
  check_bool(show_value, arg = "show_value")
  ci <- .mc_ci_attr(x)
  if (is.null(ci) || is.null(ci$lwr.ci) || is.null(ci$upr.ci)) {
    return(.mc_plot_corr_matrix(
      x, class_name = "pearson_corr", fill_name = "Pearson",
      title = title, low_color = low_color, high_color = high_color,
      mid_color = mid_color, value_text_size = value_text_size,
      show_value = show_value, ...
    ))
  }

  df <- .mc_plot_ci_df(x, ci, estimate_col = "pearson")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Var2, y = Var1, fill = .data$pearson)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient2(
      low = low_color,
      high = high_color,
      mid = mid_color,
      midpoint = 0,
      limits = c(-1, 1),
      name = "Pearson"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank(),
      ...
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = NULL, y = NULL)
  p <- .mc_add_positional_axis_scales(p, attr(df, "mc_axis_labels", exact = TRUE))

  if (isTRUE(show_value)) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = label), size = value_text_size, color = "black")
  }

  if (isTRUE(show_value) && any(!is.na(df$ci_label))) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = ci_label, y = as.numeric(Var1) - 0.25),
      size = ci_text_size,
      color = "gray30",
      na.rm = TRUE
    )
  }

  p
}

#' @rdname pearson_corr
#' @method summary pearson_corr
#' @param object An object of class \code{pearson_corr}.
#' @param ci_digits Integer; digits for Pearson confidence limits in the
#'   pairwise summary.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @export
summary.pearson_corr <- function(object,
                                 n = NULL,
                                 topn = NULL,
                                 max_vars = NULL,
                                 width = NULL,
                                 ci_digits = 3,
                                 show_ci = NULL,
                                 ...) {
  check_inherits(object, "pearson_corr")
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )
  if (is.null(.mc_ci_attr(object))) {
    return(.mc_summary_corr_matrix(object, topn = topn))
  }
  .mc_pearson_pairwise_summary(
    object,
    ci_digits = ci_digits,
    show_ci = show_ci
  )
}

#' @rdname pearson_corr
#' @method print summary.pearson_corr
#' @param x An object of class \code{summary.pearson_corr}.
#' @export
print.summary.pearson_corr <- function(x, digits = NULL, n = NULL,
                                       topn = NULL, max_vars = NULL,
                                       width = NULL, show_ci = NULL, ...) {
  .mc_print_pairwise_summary_digest(
    x,
    title = "Pearson correlation summary",
    digits = .mc_coalesce(digits, 4),
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ci_method = .mc_printed_ci_method(x, "fisher_z"),
    ...
  )
  invisible(x)
}



