#' @title Pairwise Pearson correlation
#'
#' @description
#' Computes pairwise Pearson correlations for the numeric columns of a matrix
#' or data frame using a high-performance 'C++' backend. Optional Fisher-z and
#' jackknife confidence intervals are available.
#'
#' @param data A numeric matrix or a data frame with at least two numeric
#' columns. All non-numeric columns will be excluded. Each column must have
#' at least two non-missing values. A sparse \code{dgCMatrix} from
#' \pkg{Matrix} with complete data is also accepted; see Details.
#' @param y Optional second numeric matrix or data frame with the same rows as
#'   \code{data}, or a \code{dgCMatrix} when \code{data} is one. The result
#'   then holds the correlations between the columns of \code{data} (rows) and
#'   the columns of \code{y} (columns). See Details.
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
#' @param n_threads Integer \eqn{\geq 1}. Number of OpenMP threads for the
#'   package's own loops, including the block scan of thresholded output.
#'   Results do not depend on it. The BLAS keeps its own thread count, so with a
#'   multithreaded BLAS set it to one thread when \code{n_threads > 1}. Defaults
#'   to \code{getOption("matrixCorr.threads", 1L)}.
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
#'   with another method, or with \code{ci = FALSE}, gives a warning.
#' @param seed Optional positive integer seed for the bootstrap. With
#'   \code{NULL}, the seed is drawn from R's random number generator, so
#'   \code{set.seed()} makes the intervals reproducible. Only used with
#'   \code{ci_method} \code{"bca"} or \code{"percentile"}; supplying it
#'   otherwise, or with \code{ci = FALSE}, gives a warning.
#' @param threshold_p Optional significance level in \eqn{(0, 1)}. Keeps the
#'   pairs whose two sided t test p-value is at most \code{threshold_p}, by
#'   turning it into a threshold on the absolute correlation. Needs
#'   \code{output} \code{"sparse"} or \code{"edge_list"}, complete data, and
#'   \code{threshold = 0}. See Details.
#' @param threshold_fdr Optional false discovery rate in \eqn{(0, 1)}. Keeps
#'   the pairs selected by the Benjamini and Hochberg procedure at this rate.
#'   Same requirements as \code{threshold_p}, and only one of the two may be
#'   given. See Details.
#'
#' @return A symmetric numeric matrix where the \code{(i, j)}-th element is
#' the Pearson correlation between the \code{i}-th and \code{j}-th
#' numeric columns of the input. With \code{y}, a \eqn{p_x} by \eqn{p_y}
#' matrix, or sparse or edge list output whose rows index \code{data} and
#' whose columns index \code{y}. When \code{ci = TRUE}, matrix output also
#' carries a \code{ci} attribute with elements \code{est}, \code{lwr.ci},
#' \code{upr.ci}, and \code{conf.level}. Sparse output keeps \code{lwr.ci} and
#' \code{upr.ci} as sparse matrices with the pattern of the result, and an edge
#' list carries columns \code{lwr} and \code{upr}; see Details. When
#' pairwise-complete evaluation is used, pairwise sample sizes are stored in
#' \code{attr(x, "diagnostics")$n_complete}.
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
#' For complete data, the implementation forms the upper triangle of
#' \eqn{X^\top X} with a BLAS symmetric rank-\eqn{k} update (SYRK) and applies
#' the correction \eqn{-\,n\,\mu\,\mu^\top} to obtain \eqn{S} without storing
#' \eqn{X - \mathbf{1}\mu}. Each entry is divided by
#' \eqn{\sqrt{S_{ii} S_{jj}}}, limited to \eqn{[-1, 1]} and copied to the lower
#' triangle. The factor \eqn{1/(n-1)} cancels and is not applied. The difference
#' \eqn{X^\top X - n\,\mu\,\mu^\top} loses precision when a mean is large
#' relative to the spread. If the mean of any column exceeds 32 times its
#' standard deviation, the columns are therefore centred in batches of rows
#' before the products are formed.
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
#' error assumes bivariate normal data. Its accuracy depends on the kurtosis of
#' the joint distribution. With heavy tailed or skewed dependent data the
#' intervals are too narrow, and a larger sample does not correct them, whereas
#' with light tails (for example uniform margins) they can be too wide.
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
#' strongly skewed variables (for example lognormal) it is too narrow, and the
#' shortfall persists in large samples, whereas the Fisher interval is accurate
#' under independence. For dependent skewed variables the Fisher interval is
#' too narrow and the jackknife is usually closer to nominal coverage. \code{summary()} reports no p-value with this method,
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
#' (1993, Section 14.3). Limits differ from those of \code{boot::boot.ci()}
#' mainly because, by default, it takes the influence values for \eqn{\hat a}
#' from a regression on the bootstrap replicates rather than from the
#' jackknife; its jackknife influence values, from \code{boot::empinf()} with
#' \code{type = "jack"}, centre on the estimate instead of their mean, which
#' changes \eqn{\hat a} slightly.
#' Limits are \code{NA}, with the reason in \code{ci(x)$bootstrap$status}
#' (\code{ci(x)$bootstrap$pairs$status} for thresholded output), when
#' no replicate lies on one side of the estimate, the jackknife values are all
#' equal or not all finite, the adjustment is singular, or the adjusted level
#' needs a rank outside \eqn{1, \ldots, B}, which means \code{n_boot} is too
#' small. Another interval is never substituted. Each pair of columns draws from
#' its own random stream, seeded from \code{seed} and the indices of the two
#' columns, so the limits do not depend on the number of threads.
#' The bootstrap needs finite fourth moments and independent rows. In
#' simulations with 15 to 100 rows, both bootstrap intervals covered less often
#' than the nominal level, most of all with heavy tails, strong correlation or
#' few rows, and the jackknife interval came closer to it. \code{summary()}
#' reports no p-value with either bootstrap method.
#'
#' \strong{Thresholds on significance.} With complete data and \eqn{n} rows,
#' the test of zero correlation uses
#' \eqn{t = r \sqrt{(n - 2)/(1 - r^2)}} on \eqn{n - 2} degrees of freedom, and
#' its two sided p-value falls as \eqn{|r|} grows. A p-value of at most
#' \eqn{\alpha} is therefore the same as \eqn{|r| \ge \tau} with
#' \deqn{\tau = \frac{t_c}{\sqrt{n - 2 + t_c^2}}, \qquad
#'   t_c = t_{n-2,\,1-\alpha/2}.}
#' \code{threshold_p} uses this \eqn{\tau} as the threshold and stores both
#' values, as the attributes \code{threshold_p} and \code{threshold}. The test
#' assumes bivariate normal data.
#'
#' \code{threshold_fdr} applies the Benjamini and Hochberg (1995) procedure to
#' the \eqn{m} pairs off the diagonal whose correlation is defined. The false
#' discovery rate is controlled at \code{threshold_fdr} when the tests are
#' independent or positively dependent (Benjamini and Yekutieli, 2001);
#' correlations that share a column are dependent, so for other dependence the
#' rate is not guaranteed. Pairs with a
#' constant column have no p-value and are not counted, as in
#' \code{stats::p.adjust()}. Every p-value comes from the same t distribution,
#' so the selection is found without storing all coefficients, in two passes.
#' The first pass counts the absolute coefficients in 65536 cells of equal
#' width on \eqn{[0, 1]} and finds the lowest cell that can hold a selected
#' pair. The second pass keeps the coefficients from that cell upwards, and the
#' step up rule applied to them with \eqn{m} tests gives exactly the selection
#' of \code{stats::p.adjust(p, "BH") <= threshold_fdr} on all pairs. The
#' smallest selected absolute correlation is stored as the attribute
#' \code{threshold}, or 1 when no pair is selected; \code{threshold_fdr} and
#' \code{n_tests}, which holds \eqn{m}, are also stored. The diagonal is not a
#' test; \code{diag} only controls whether it is shown. Both arguments need
#' complete data, because pairwise deletion gives each pair its own \eqn{n}.
#' \code{spearman_rho()} does not offer them, because its t test is only an
#' approximation.
#'
#' \strong{Intervals in thresholded output.} With \code{output} \code{"sparse"}
#' or \code{"edge_list"} and \code{ci = TRUE}, limits are stored for the
#' retained entries only. A sparse result keeps \code{lwr.ci} and
#' \code{upr.ci} in \code{attr(x, "ci")} as sparse matrices with the same
#' pattern as the result, and an edge list gains columns \code{lwr} and
#' \code{upr}. \code{ci(x)} returns the limits as sparse matrices for both.
#' Entries on the diagonal have no interval. With complete data, listwise
#' deletion and sparse input included, the limits are computed for the
#' retained pairs alone and the dense matrices are never formed. Fisher limits
#' come from \eqn{r} and \eqn{n}, jackknife limits from the leave one out
#' values of the two columns of the pair, and bootstrap limits from the pair's
#' own stream of draws, so all equal the limits of matrix output. The
#' bootstrap diagnostics are then in \code{ci(x)$bootstrap$pairs}, one row per
#' retained pair. With \code{na_method = "pairwise"}, the matrix result is
#' computed and the limits of the retained pairs are kept. The limits are
#' pointwise. They are not adjusted for the selection of pairs by
#' \code{threshold}, \code{threshold_p} or \code{threshold_fdr}, so their
#' coverage among the retained pairs can fall below \code{conf_level}
#' (Benjamini and Yekutieli, 2005).
#' \code{spearman_rho()} and \code{ccc()} store their intervals in the same
#' way, because each of their intervals also uses only the two columns of its
#' pair. \code{bicor()}, \code{pbcor()} and \code{wincor()} compute the matrix
#' result whenever intervals are requested. Their results with intervals also
#' carry matrices of test statistics and p-values, which have no stored form
#' for thresholded output. Without \code{seed}, the \code{pbcor()} and
#' \code{wincor()} bootstraps also draw from one random stream across all
#' pairs, so the limits of a pair depend on the pairs before it.
#'
#' \strong{Two sets of columns.} With \code{y}, the result is the
#' \eqn{p_x \times p_y} block of correlations between the columns of
#' \code{data} and those of \code{y}, on the same rows. With complete data,
#' it is computed block by block from the column means and scales of both
#' matrices, and correlations within \code{data} or within \code{y} are never
#' formed; thresholded output computes its intervals for the retained pairs
#' only. Matrix output with intervals and \code{na_method = "pairwise"} use
#' the square result on the columns of both matrices and keep the
#' \eqn{p_x \times p_y} block, at the cost of the full square result.
#' \code{na_method = "complete"} drops a row missing in either matrix. The
#' result has no diagonal, so \code{diag} has no effect, and every pair is
#' kept, so with \code{y = data} thresholded output lists each pair twice,
#' once in each order, and lists each column with itself. Positive
#' semidefiniteness does not apply to a rectangular result and is not
#' recorded. \code{threshold_fdr} then counts the \eqn{p_x p_y} pairs with a
#' defined correlation, so with \code{y = data} the family holds each pair
#' twice and the \eqn{p} pairs of a column with itself.
#'
#' \strong{Sparse input.} A \code{dgCMatrix} is never made dense. Column means
#' come from the column sums, and the centred sums of squares from
#' \eqn{\sum_{x \ne 0} (x - \mu)^2 + (n - n_0)\mu^2}, with \eqn{n_0} the
#' number of stored entries, so a column of zeros is constant and gives
#' \code{NA}. For a block of columns \eqn{a} and \eqn{b}, the cross products
#' \eqn{X_a^\top X_b} are formed from the stored entries of \eqn{X_a} and a
#' dense copy of the \eqn{b} columns, and the coefficients are
#' \eqn{D_a (X_a^\top X_b - n \mu_a \mu_b^\top) D_b}, with \eqn{D} the inverse
#' square roots of the sums of squares. A column whose mean exceeds 32 times
#' its standard deviation would lose precision in that difference, so it is
#' held centred and dense instead, which only happens when nearly all its
#' entries are stored. Memory is the stored entries, one dense copy of
#' \eqn{n} rows by one block of 256 columns for each thread, and the output.
#' Sparse input needs complete data, so \code{na_method = "pairwise"} is an
#' error, and its intervals are the Fisher intervals.
#'
#' \strong{Computational complexity.} The dominant cost is \eqn{O(n p^2)} flops
#' with \eqn{O(p^2)} memory. With sparse input it is proportional to the number
#' of stored entries times \eqn{p}. Bootstrap intervals cost \eqn{O(B n p^2)}, with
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
#' Pearson, K. (1895). VII. Note on regression and inheritance in the case of
#' two parents. Proceedings of the Royal Society of London, 58, 240-242.
#' \doi{10.1098/rspl.1895.0041}
#'
#' Efron, B. (1987). Better bootstrap confidence intervals. Journal of the
#' American Statistical Association, 82(397), 171-185.
#' \doi{10.1080/01621459.1987.10478410}
#'
#' Efron, B. and Tibshirani, R. J. (1993). An Introduction to the Bootstrap.
#' Chapman and Hall.
#' \doi{10.1007/978-1-4899-4541-9}
#'
#' Davison, A. C. and Hinkley, D. V. (1997). Bootstrap Methods and Their
#' Application. Cambridge University Press.
#' \doi{10.1017/CBO9780511802843}
#'
#' Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery
#' rate: a practical and powerful approach to multiple testing. Journal of the
#' Royal Statistical Society, Series B, 57(1), 289-300.
#' \doi{10.1111/j.2517-6161.1995.tb02031.x}
#'
#' Benjamini, Y. and Yekutieli, D. (2001). The control of the false discovery
#' rate in multiple testing under dependency. The Annals of Statistics, 29(4),
#' 1165-1188.
#' \doi{10.1214/aos/1013699998}
#'
#' Benjamini, Y. and Yekutieli, D. (2005). False discovery rate adjusted
#' multiple confidence intervals for selected parameters. Journal of the
#' American Statistical Association, 100(469), 71-81.
#' \doi{10.1198/016214504000001907}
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
                         y = NULL,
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
                         threshold_p = NULL,
                         threshold_fdr = NULL,
                         ...) {
  ci_method <- match_arg(ci_method, c("fisher", "jackknife", "bca", "percentile"),
                         arg_name = "ci_method")
  unused <- c("n_boot", "seed")[c(!missing(n_boot), !missing(seed))]
  if (!isTRUE(ci) && length(unused)) {
    cli::cli_warn("{.arg {unused}} {?has/have} no effect unless {.arg ci} is {.code TRUE}.")
  }
  threshold_rule <- .mc_pearson_significance_rule(
    threshold_p, threshold_fdr, threshold, output, n_threads
  )
  sparse <- .mc_is_sparse_input(data)
  if (sparse && isTRUE(ci) && !identical(ci_method, "fisher")) {
    abort_bad_arg("ci_method",
      message = "must be {.val fisher} when {.arg data} is a sparse matrix."
    )
  }
  if (is.character(y) && length(y) == 1L) {
    abort_bad_arg("y",
      message = "must be a numeric matrix or data frame. Give {.arg na_method} by name, as in {.code na_method = \"{y}\"}."
    )
  }
  if (!is.null(y) && !(is.matrix(y) || is.data.frame(y) || inherits(y, "Matrix"))) {
    abort_bad_arg("y",
      message = "must be a numeric matrix or data frame. Give the other arguments by name."
    )
  }
  if (!is.null(y)) {
    return(.mc_pearson_cross(
      x = data, y = y, na_method = na_method, na_method_missing = missing(na_method),
      dots = list(...), ci = ci, conf_level = conf_level, n_threads = n_threads,
      output = output, threshold = threshold, diag = diag, diag_given = !missing(diag),
      ci_method = ci_method, n_boot = n_boot, seed = seed,
      n_boot_given = isTRUE(ci) && !missing(n_boot),
      seed_given = isTRUE(ci) && !missing(seed),
      threshold_rule = threshold_rule
    ))
  }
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
    kernel_matrix = if (sparse) {
      function(x) pearson_sparse_matrix_cpp(x, n_threads = as.integer(n_threads))
    } else {
      pearson_matrix_cpp
    },
    kernel_pairwise = if (sparse) {
      function(data, return_ci, conf_level) {
        .mc_pearson_sparse_fisher_kernel(data, return_ci, conf_level, n_threads)
      }
    } else if (jackknife) {
      .mc_pearson_jackknife_kernel
    } else if (!is.null(bootstrap)) {
      function(data, return_ci, conf_level) {
        .mc_pearson_bootstrap_kernel(data, return_ci, conf_level, bootstrap)
      }
    } else {
      pearson_matrix_pairwise_cpp
    },
    kernel_threshold = if (sparse) .mc_pearson_sparse_triplets else pearson_threshold_triplets_cpp,
    min_n = 2L,
    symmetric = TRUE,
    thresholded_output = TRUE,
    structure_matrix = .mc_structure_pearson_matrix,
    structure_matrix_fast = .mc_structure_pearson_matrix_fast,
    ci_label = if (jackknife) "jackknife_fisher_z" else bootstrap$label,
    threshold_rule = threshold_rule,
    allow_sparse = TRUE,
    pair_ci = if (isTRUE(ci)) .mc_pearson_pair_ci(ci_method, conf_level, bootstrap, n_threads),
    small_sample_label = "Pearson correlation"
  )
}

# Interval limits for retained pairs of complete data, as the dense route
# computes them: Fisher limits from r and n, jackknife limits from the
# pair's leave one out values, and bootstrap limits from the pair's own
# stream of draws.
.mc_pearson_pair_ci <- function(ci_method, conf_level, bootstrap, n_threads) {
  threads <- as.integer(n_threads)
  limits <- function(data, i, j, r) {
    n <- nrow(data)
    if (identical(ci_method, "fisher")) {
      return(pearson_fisher_limits_cpp(r, n, conf_level))
    }
    if (identical(ci_method, "jackknife")) {
      se <- pair_list_ci_cpp(data, i - 1L, j - 1L, concordance = FALSE, type = 0L,
                             n_boot = 0L, conf_level = conf_level, seed = 0L,
                             n_threads = threads)$se
      return(.mc_jackknife_limits(r, se, rep(n, length(r)), conf_level))
    }
    fit <- pair_list_ci_cpp(data, i - 1L, j - 1L, concordance = FALSE,
                            type = if (bootstrap$accelerated) 2L else 1L,
                            n_boot = bootstrap$n_boot, conf_level = conf_level,
                            seed = bootstrap$seed, n_threads = threads)
    undefined <- function(v) {
      v[is.nan(v)] <- NA_real_
      v
    }
    status <- .mc_bootstrap_status_levels[fit$status + 1L]
    .mc_warn_bootstrap_failures(status, bootstrap$accelerated)
    pairs <- data.frame(n_boot_valid = fit$n_boot_valid, status = status,
                        stringsAsFactors = FALSE)
    if (bootstrap$accelerated) {
      pairs$bias_correction <- undefined(fit$bias_correction)
      pairs$acceleration <- undefined(fit$acceleration)
    }
    list(lwr = undefined(fit$lwr), upr = undefined(fit$upr), bootstrap = pairs)
  }
  meta <- list(conf.level = conf_level)
  if (identical(ci_method, "jackknife")) meta$ci.method <- "jackknife_fisher_z"
  if (!is.null(bootstrap)) {
    meta$ci.method <- bootstrap$label
    meta$bootstrap <- list(n_boot = bootstrap$n_boot, seed = bootstrap$seed)
  }
  list(limits = limits, meta = meta,
       diag_limit = if (identical(ci_method, "fisher")) NaN else NA_real_)
}

# Coefficients between the columns of x and the columns of y. Complete data
# without intervals use rectangular kernels on cbind(x, y) and never form the
# coefficients within x or within y. Intervals and pairwise deletion use the
# square result on cbind(x, y) and keep its x by y block.
.mc_pearson_cross <- function(x, y, na_method, na_method_missing, dots, ci, conf_level,
                              n_threads, output, threshold, diag, diag_given, ci_method,
                              n_boot, seed, n_boot_given, seed_given, threshold_rule) {
  output_cfg <- .mc_prepare_corr_output(output, threshold, diag, thresholded = TRUE)
  check_bool(ci, arg = "ci")
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  if (diag_given) {
    cli::cli_warn("{.arg diag} has no effect when {.arg y} is given, because the result has no diagonal.")
  }
  na_cfg <- .mc_resolve_corr_na(na_method, dots = dots, na_method_missing = na_method_missing)
  sparse <- c(.mc_is_sparse_input(x), .mc_is_sparse_input(y))
  if (sparse[1L] != sparse[2L]) {
    abort_bad_arg("y", message = "must be sparse when {.arg data} is sparse, and dense otherwise.")
  }
  diagnostics <- NULL
  if (sparse[1L]) {
    x <- .mc_check_sparse_input(x, na_cfg$na_method, arg = "data")
    y <- .mc_check_sparse_input(y, na_cfg$na_method, arg = "y")
  } else {
    x <- validate_corr_input(x, check_na = na_cfg$check_na, min_cols = 1L, arg = "data")
    y <- validate_corr_input(y, check_na = na_cfg$check_na, min_cols = 1L, arg = "y")
  }
  if (nrow(x) != nrow(y)) {
    abort_bad_arg("y", message = "must have the same number of rows as {.arg data}; got {nrow(y)} and {nrow(x)}.")
  }
  p_x <- ncol(x)
  p_y <- ncol(y)
  dn <- list(colnames(x), colnames(y))
  if (is.null(dn[[1L]]) && is.null(dn[[2L]])) dn <- NULL
  z <- if (sparse[1L]) Matrix::cbind2(x, y) else cbind(x, y)
  if (identical(na_cfg$na_method, "complete") && !sparse[1L]) {
    cc <- .mc_complete_case_matrix(z, min_n = 2L)
    z <- cc$data
    diagnostics <- cc$diagnostics
  }
  # Columns are addressed by position, so names inside z do not matter.
  dimnames(z) <- NULL

  rule <- NULL
  if (!is.null(threshold_rule)) {
    rule <- threshold_rule(z, na_cfg$na_method, output_cfg$diag, p_cols = p_y)
    output_cfg$threshold <- rule$threshold
  }
  thresholded <- !identical(output_cfg$output, "matrix")
  complete <- sparse[1L] || !identical(na_cfg$na_method, "pairwise")
  # Thresholded output stores limits for the retained pairs only, and with
  # complete data computes them for those pairs alone.
  stored_ci <- isTRUE(ci) && thresholded
  direct <- complete && (!isTRUE(ci) || stored_ci)
  pair_ci <- NULL
  if (stored_ci) {
    bootstrap <- .mc_bootstrap_settings(ci_method, n_boot, seed, n_boot_given, seed_given)
    pair_ci <- .mc_pearson_pair_ci(ci_method, conf_level, bootstrap, n_threads)
    # The settings are resolved once, so the route on cbind(data, y) draws
    # with the same seed and does not warn again.
    n_boot_given <- seed_given <- !is.null(bootstrap)
    if (!is.null(bootstrap)) {
      n_boot <- bootstrap$n_boot
      seed <- bootstrap$seed
    }
  }
  description <- "Pearson correlations between two sets of columns"

  if (direct && thresholded && output_cfg$threshold > 0) {
    trip <- rule$triplets %||% if (sparse[1L]) {
      .mc_pearson_sparse_triplets(z, output_cfg$threshold, TRUE, n_threads, p_cols = p_y)
    } else {
      pearson_threshold_triplets_cpp(z, output_cfg$threshold, TRUE, n_threads = n_threads,
                                     p_cols = p_y)
    }
    out <- .mc_finalize_triplets_output(
      triplets = trip, output = output_cfg$output, estimator_class = "pearson_corr",
      method = "pearson", description = description, threshold = output_cfg$threshold,
      diag = TRUE, source_dim = c(p_x, p_y), source_dimnames = dn,
      diagnostics = diagnostics, symmetric = FALSE
    )
    if (stored_ci) {
      out <- .mc_attach_pair_ci(out, z, pair_ci$limits, pair_ci$meta,
                                diag_limit = pair_ci$diag_limit, offset = c(0L, p_x))
    }
  } else {
    ci_attr <- NULL
    if (direct) {
      est <- if (sparse[1L]) {
        pearson_sparse_matrix_cpp(z, p_cols = p_y, n_threads = n_threads)
      } else {
        pearson_cross_matrix_cpp(z, p_y, n_threads = n_threads)
      }
    } else {
      args <- list(z, na_method = na_cfg$na_method, ci = ci, conf_level = conf_level,
                   n_threads = n_threads, ci_method = ci_method)
      if (n_boot_given) args$n_boot <- n_boot
      if (seed_given) args$seed <- seed
      full <- do.call(pearson_corr, args)
      xi <- seq_len(p_x)
      yi <- p_x + seq_len(p_y)
      block <- function(m) if (is.matrix(m) && all(dim(m) == p_x + p_y)) m[xi, yi, drop = FALSE] else m
      est <- unclass(full)[xi, yi, drop = FALSE]
      attributes(est) <- list(dim = c(p_x, p_y))
      ci_attr <- attr(full, "ci", exact = TRUE)
      if (!is.null(ci_attr)) {
        ci_attr[] <- lapply(ci_attr, function(e) if (is.list(e)) lapply(e, block) else block(e))
        for (nm in c("est", "lwr.ci", "upr.ci")) dimnames(ci_attr[[nm]]) <- dn
      }
      pair_diag <- attr(full, "diagnostics", exact = TRUE)
      if (!is.null(pair_diag$n_complete)) {
        n_complete <- block(pair_diag$n_complete)
        dimnames(n_complete) <- dn
        diagnostics <- .mc_merge_diagnostics(list(n_complete = n_complete), diagnostics)
      }
    }
    dimnames(est) <- dn
    out <- .mc_new_corr_matrix(
      mat = est, estimator_class = "pearson_corr", method = "pearson",
      description = description, output = "matrix", threshold = 0, diag = TRUE,
      diagnostics = diagnostics, ci = ci_attr,
      conf.level = if (!is.null(ci_attr)) conf_level else NULL, symmetric = FALSE
    )
    filter_threshold <- output_cfg$threshold
    if (!is.null(rule$triplets) && thresholded) {
      out <- .mc_zero_unselected(out, rule$triplets, square = FALSE)
      filter_threshold <- .Machine$double.xmin
    }
    out <- .mc_finalize_corr_output_fast(out, output = output_cfg$output,
                                         threshold = filter_threshold, diag = TRUE)
    attr(out, "threshold") <- output_cfg$threshold
    if (stored_ci && direct) {
      out <- .mc_attach_pair_ci(out, z, pair_ci$limits, pair_ci$meta,
                                diag_limit = pair_ci$diag_limit, offset = c(0L, p_x))
    } else if (stored_ci) {
      out <- .mc_compact_ci(out)
    }
  }
  attr(out, "na_method") <- na_cfg$na_method
  if (complete) attr(out, "n_complete") <- nrow(z)
  for (name in names(rule$attrs)) attr(out, name) <- rule$attrs[[name]]
  # Without the direct route the call on cbind(x, y) has applied the rule.
  if (direct) out <- .mc_small_sample_na(out, nrow(z), "Pearson correlation")
  out
}

.mc_pearson_sparse_triplets <- function(x, threshold, diag, n_threads = 1L, p_cols = 0L) {
  pearson_sparse_triplets_cpp(x, threshold = threshold, diag = diag, p_cols = p_cols,
                              n_threads = n_threads)
}

# Fisher limits for sparse input, from the coefficients and the common number
# of rows, laid out as pearson_matrix_pairwise_cpp() lays them out.
.mc_pearson_sparse_fisher_kernel <- function(data, return_ci, conf_level, n_threads) {
  r <- pearson_sparse_matrix_cpp(data, n_threads = as.integer(n_threads))
  n <- nrow(data)
  undefined <- function(m) {
    m[is.na(m)] <- NaN
    m
  }
  out <- list(est = undefined(r), n_complete = matrix(as.integer(n), ncol(r), ncol(r)))
  if (isTRUE(return_ci)) {
    lwr <- upr <- matrix(NaN, nrow(r), ncol(r))
    if (n > 3) {
      half <- stats::qnorm(1 - (1 - conf_level) / 2) / sqrt(n - 3)
      z <- atanh(r)
      lwr <- undefined(tanh(z - half))
      upr <- undefined(tanh(z + half))
      diag(lwr) <- NaN
      diag(upr) <- NaN
    }
    out$lwr <- lwr
    out$upr <- upr
    out$conf_level <- conf_level
  }
  out
}

# Absolute correlation at which the two sided t test with n rows has p-value
# alpha. Coefficients at or above it have p-values at or below alpha.
.mc_pearson_critical_r <- function(alpha, n) {
  df <- n - 2
  # The upper tail keeps full precision for small alpha, where 1 - alpha / 2
  # rounds to one.
  t_crit <- stats::qt(alpha / 2, df, lower.tail = FALSE)
  1 / sqrt(1 + df / t_crit^2)
}

.mc_pearson_p_value <- function(r, n) {
  df <- n - 2
  r <- abs(r)
  2 * stats::pt(-r * sqrt(df / (1 - r^2)), df)
}

# Builds the rule that turns threshold_p or threshold_fdr into a threshold on
# the absolute coefficient, or returns NULL when neither is given.
.mc_pearson_significance_rule <- function(threshold_p, threshold_fdr, threshold,
                                          output, n_threads) {
  if (is.null(threshold_p) && is.null(threshold_fdr)) return(NULL)
  if (!is.null(threshold_p) && !is.null(threshold_fdr)) {
    .mc_abort("Use only one of {.arg threshold_p} and {.arg threshold_fdr}.")
  }
  arg <- if (is.null(threshold_p)) "threshold_fdr" else "threshold_p"
  alpha <- if (is.null(threshold_p)) threshold_fdr else threshold_p
  check_prob_scalar(alpha, arg = arg, open_ends = TRUE)
  if (!(is.numeric(threshold) && length(threshold) == 1L && identical(as.numeric(threshold), 0))) {
    abort_bad_arg(arg, message = "cannot be combined with a nonzero {.arg threshold}.")
  }
  output <- match_arg(output, c("matrix", "sparse", "edge_list"), arg_name = "output")
  if (identical(output, "matrix")) {
    abort_bad_arg(arg, message = "needs {.arg output} = {.val sparse} or {.val edge_list}.")
  }
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  fdr <- !is.null(threshold_fdr)

  function(x, na_method, diag, p_cols = 0L) {
    if (identical(na_method, "pairwise")) {
      abort_bad_arg(arg,
        message = "needs complete data, because pairwise deletion gives each pair its own number of rows.",
        .hint = "Use {.arg na_method} = {.val error} or {.val complete}."
      )
    }
    n <- nrow(x)
    if (n < 3L) abort_bad_arg(arg, message = "needs at least three complete rows.")
    if (!fdr) {
      return(list(
        threshold = .mc_pearson_critical_r(alpha, n),
        attrs = list(threshold_p = alpha)
      ))
    }
    .mc_pearson_bh_rule(x, alpha, diag, n_threads, p_cols = p_cols)
  }
}

# Benjamini and Hochberg selection over all pairs with a defined coefficient,
# in two passes over the coefficients. The first pass counts absolute
# coefficients in fine cells. A cell can hold a rejected pair only if the
# smallest p-value it can hold is at most its largest possible rank times
# alpha / m. The second pass keeps every coefficient at or above the lower edge
# of the lowest such cell. That set holds the largest coefficients, so their
# ranks among themselves are their ranks among all m, and the step up rule
# applied to it with m tests gives the full selection exactly.
.mc_pearson_bh_rule <- function(x, alpha, diag, n_threads, p_cols = 0L, cells = 65536L) {
  n <- nrow(x)
  edges <- seq(0, 1, length.out = cells + 1L)
  sparse <- .mc_is_sparse_input(x)
  counts <- if (sparse) {
    pearson_sparse_histogram_cpp(x, edges, p_cols = p_cols, n_threads = n_threads)
  } else {
    pearson_abs_histogram_cpp(x, edges, p_cols = p_cols, n_threads = n_threads)
  }
  m <- sum(counts)
  attrs <- list(threshold_fdr = alpha, n_tests = m)
  # The p-value at the edge two cells up bounds the p-values in a cell from
  # below with a margin for rounding in the p-value.
  at_or_above <- rev(cumsum(rev(counts)))
  p_low <- .mc_pearson_p_value(edges[pmin(seq_len(cells) + 2L, cells + 1L)], n)
  possible <- which(at_or_above > 0 & p_low <= at_or_above * alpha / m)
  if (!length(possible)) {
    # No pair is rejected, and a coefficient of 1 off the diagonal always is.
    return(list(threshold = 1, attrs = attrs))
  }
  screen <- if (sparse) .mc_pearson_sparse_triplets else pearson_threshold_triplets_cpp
  trip <- screen(x, threshold = edges[min(possible)], diag = diag, n_threads = n_threads,
                 p_cols = p_cols)
  off <- if (p_cols > 0L) rep(TRUE, length(trip$x)) else trip$i != trip$j
  p_values <- .mc_pearson_p_value(trip$x[off], n)
  reject <- stats::p.adjust(p_values, method = "BH", n = m) <= alpha
  keep <- !off
  keep[off] <- reject
  cutoff <- if (any(reject)) min(abs(trip$x[off][reject])) else 1
  list(
    threshold = cutoff,
    triplets = list(i = trip$i[keep], j = trip$j[keep], x = trip$x[keep]),
    attrs = attrs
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
#' @param digits Integer; number of decimal places to print.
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
#' @param low_color Colour for the minimum correlation. Default is
#' \code{"indianred1"}.
#' @param high_color Colour for the maximum correlation. Default is
#' \code{"steelblue1"}.
#' @param mid_color Colour for zero correlation. Default is \code{"white"}.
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



