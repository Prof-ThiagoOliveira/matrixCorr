#' @title Partial correlation matrix
#'
#' @description
#' Computes Gaussian partial correlations for the numeric columns of a matrix
#' or data frame. The covariance matrix is estimated by the classical sample
#' estimator, ridge regularisation, OAS shrinkage, shrinkage of the correlation
#' matrix towards the identity, or graphical lasso. Optional p-values and
#' confidence intervals (Fisher-z or jackknife) are available for the classical
#' sample estimator in the ordinary low-dimensional setting.
#'
#' @param data A numeric matrix or a data frame with at least two numeric
#'   columns. All non-numeric columns will be excluded.
#' @param method Character; one of \code{"sample"}, \code{"oas"},
#'   \code{"ridge"}, \code{"glasso"}, or \code{"shrink"}. Default
#'   \code{"sample"}.
#' @param na_method Character scalar controlling missing-data handling.
#'   \code{"error"} rejects missing, \code{NaN}, and infinite values.
#'   \code{"complete"} performs listwise deletion once across the retained
#'   numeric columns and then computes the estimator on the common complete
#'   sample. Pairwise deletion is not supported for partial correlations.
#' @param lambda Numeric \eqn{\ge 0}; regularisation strength. For
#'   \code{method = "ridge"}, this is the penalty added to the covariance
#'   diagonal. For \code{method = "glasso"}, this is the off-diagonal
#'   precision-matrix \eqn{\ell_1} penalty. Ignored otherwise; the intensity
#'   of \code{method = "shrink"} is set by \code{shrinkage}. Default
#'   \code{1e-3}.
#' @param return_cov_precision Logical; if \code{TRUE}, also return the
#'   covariance (\code{cov}) and precision (\code{precision}) matrices used to
#'   form the partial correlations. Requires \code{return_details = TRUE}.
#'   Default to \code{FALSE}.
#' @param return_details Logical; if \code{TRUE}, return the rich
#'   \code{"partial_corr"} list containing \code{pcor}, diagnostics, method
#'   metadata, and any requested covariance, precision, p-value, or CI
#'   components. If \code{FALSE} (default), \code{output = "matrix"} returns the
#'   standard matrixCorr estimate matrix, consistent with other correlation
#'   methods.
#' @param p_value Logical (default \code{FALSE}). If \code{TRUE}, compute
#'   two-sided p-values for testing whether each sample partial correlation is
#'   zero. With the default matrix result, p-values are stored in the inference
#'   metadata and exposed by \code{tidy()}. With \code{return_details = TRUE},
#'   they are also returned as the \code{p_value} matrix. This option is
#'   available only for \code{method = "sample"} and requires \eqn{n > p}.
#' @param ci Logical (default \code{FALSE}). If \code{TRUE}, attach
#'   confidence intervals for the off-diagonal partial correlations. This
#'   option is available only for the classical \code{method = "sample"}
#'   estimator in the ordinary low-dimensional setting.
#' @param conf_level Confidence level used when \code{ci = TRUE}. Default is
#'   \code{0.95}.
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
#'   (default) assumes Gaussian data. \code{"jackknife"} suits data with heavy
#'   tails or skewness. See Details.
#' @param shrinkage \code{NULL} (default) or a number in \eqn{[0, 1]}; the
#'   intensity \eqn{\lambda} of \code{method = "shrink"}. \code{NULL} estimates
#'   it from the data as described in Details. Supplying it with any other
#'   method is an error, as is supplying \code{lambda} with
#'   \code{method = "shrink"}.
#' @param n_threads Integer \eqn{\geq 1}. Number of 'OpenMP' threads for the
#'   blocks of the low rank route, used by \code{"shrink"}, \code{"ridge"} and
#'   \code{"oas"} when \eqn{p > n}. The dense route uses the default number of
#'   threads of the process. With a single threaded 'BLAS' the result does not
#'   depend on the number of threads; a multithreaded 'BLAS' can change the
#'   last digits. Builds without 'OpenMP' run on one thread. Defaults to
#'   \code{getOption("matrixCorr.threads", 1L)}.
#'
#' @return With the default \code{return_details = FALSE}, a standard
#'   matrixCorr correlation result, which is a dense \code{corr_matrix}, a sparse
#'   matrix or a \code{corr_edge_list}, depending on \code{output}. With
#'   \code{return_details = TRUE}, an object of class \code{"partial_corr"} (a
#'   list) with elements:
#'   \itemize{
#'     \item \code{pcor}: \eqn{p \times p} partial correlation matrix.
#'     \item \code{cov} (if requested): covariance matrix used.
#'     \item \code{precision} (if requested): precision matrix \eqn{\Theta}.
#'     \item \code{p_value} (if requested): matrix of two-sided p-values for
#'     the sample partial correlations.
#'     \item \code{ci} (if requested): a list with elements \code{est},
#'     \code{lwr.ci}, \code{upr.ci}, \code{conf.level}, and \code{ci.method}.
#'     \item \code{diagnostics}: metadata used for inference, including the
#'     effective complete-case sample size and number of conditioned variables.
#'     \item \code{method}: the estimator used (\code{"oas"}, \code{"ridge"},
#'     \code{"sample"}, \code{"glasso"}, or \code{"shrink"}).
#'     \item \code{lambda}: ridge or graphical-lasso penalty
#'     (or \code{NA_real_}).
#'     \item \code{rho}: OAS shrinkage weight in \eqn{[0,1]} (or \code{NA_real_}).
#'     \item \code{jitter}: the last step of the diagonal jitter schedule (0 when
#'     none was needed). The steps are \eqn{10^{-8}, 10^{-7}, \ldots}, so the
#'     total added to the diagonal is about 1.11 times this value.
#'     \item \code{shrinkage}, \code{shrinkage_estimated} (\code{"shrink"}
#'     only): the intensity \eqn{\lambda} used and whether it was estimated.
#'     \item \code{spv} (\code{"shrink"} only): the standardised partial
#'     variances \eqn{1/\omega_{ii}}, \code{NA} for constant columns.
#'     \item \code{route}: \code{"dense"} or \code{"low_rank"}, the computation
#'     used (see Details).
#'   }
#'   The matrix, sparse and edge list results carry \code{partial_method},
#'   \code{lambda}, \code{rho}, \code{jitter} and \code{route} as attributes,
#'   and \code{shrinkage} and \code{shrinkage_estimated} for
#'   \code{method = "shrink"}. The low rank \code{"sparse"} and
#'   \code{"edge_list"} results also carry \code{na_method} and
#'   \code{n_complete} as single values.
#'
#' @details
#' \strong{Statistical overview.} Given an \eqn{n \times p} data matrix \eqn{X}
#' (rows are observations, columns are variables), the routine estimates a
#' \emph{partial correlation} matrix via the precision (inverse covariance)
#' matrix. Let \eqn{\mu} be the vector of column means and
#' \deqn{S = (X - \mathbf{1}\mu)^\top (X - \mathbf{1}\mu)}
#' be the centred cross-product matrix. The dense route adds it up over batches
#' of centred rows, so large data need no complete centred copy of \eqn{X}. Two
#' conventional covariance scalings are formed:
#' \deqn{\hat\Sigma_{\mathrm{MLE}} = S/n, \qquad
#'       \hat\Sigma_{\mathrm{unb}} = S/(n-1).}
#'
#' \itemize{
#'   \item \emph{Sample:} \eqn{\Sigma = \hat\Sigma_{\mathrm{unb}}}.
#'   \item \emph{Ridge:} \eqn{\Sigma = \hat\Sigma_{\mathrm{unb}} + \lambda I_p}
#'         with user-supplied \eqn{\lambda \ge 0} (diagonal inflation).
#'         Partial correlations obtained from a precision matrix need not be
#'         positive semidefinite. Use \code{\link{check_psd}()} to check a
#'         result.
#'   \item \emph{OAS (Oracle Approximating Shrinkage):}
#'         shrink \eqn{\hat\Sigma_{\mathrm{MLE}}} towards a scaled identity
#'         target \eqn{\mu_I I_p}, where \eqn{\mu_I = \mathrm{tr}(\hat\Sigma_{\mathrm{MLE}})/p}.
#'         The data-driven weight \eqn{\rho \in [0,1]} is
#'         \deqn{\rho = \min\!\left\{1,\max\!\left(0,\;
#'         \frac{(1-\tfrac{2}{p})\,\mathrm{tr}(\hat\Sigma_{\mathrm{MLE}}^2)
#'               + \mathrm{tr}(\hat\Sigma_{\mathrm{MLE}})^2}
#'              {(n + 1 - \tfrac{2}{p})
#'               \left[\mathrm{tr}(\hat\Sigma_{\mathrm{MLE}}^2)
#'               - \tfrac{\mathrm{tr}(\hat\Sigma_{\mathrm{MLE}})^2}{p}\right]}
#'         \right)\right\},}
#'         and
#'         \deqn{\Sigma = (1-\rho)\,\hat\Sigma_{\mathrm{MLE}} + \rho\,\mu_I I_p.}
#'   \item \emph{Graphical lasso:} estimate a sparse precision matrix
#'         \eqn{\Theta} by maximising
#'         \deqn{\log\det(\Theta) - \mathrm{tr}(\hat\Sigma_{\mathrm{MLE}}\Theta)
#'         - \lambda\sum_{i \ne j} |\theta_{ij}|,}
#'         with \eqn{\lambda \ge 0}. The returned covariance matrix is
#'         \eqn{\Sigma = \Theta^{-1}}.
#'   \item \emph{Shrinkage (Schafer and Strimmer):} shrink the sample
#'         correlation matrix \eqn{R} towards the identity,
#'         \deqn{\Sigma = R_\lambda = (1-\lambda)\,R + \lambda I_p,}
#'         and take partial correlations from \eqn{\Omega = R_\lambda^{-1}}.
#'         With \code{shrinkage = NULL}, the intensity is estimated as
#'         \deqn{\hat\lambda = \min\!\left\{1,\max\!\left(0,\;
#'         \frac{\sum_{i \ne j}\widehat{\mathrm{Var}}(r_{ij})}
#'              {\sum_{i \ne j} r_{ij}^2}\right)\right\},\qquad
#'         \widehat{\mathrm{Var}}(r_{ij}) = \frac{n}{(n-1)^3}
#'         \sum_{k=1}^{n}\bigl(w_{kij} - \bar w_{ij}\bigr)^2,}
#'         where \eqn{w_{kij} = z_{ki} z_{kj}}, \eqn{z_{ki}} is observation
#'         \eqn{k} of variable \eqn{i} centred and divided by its standard
#'         deviation with divisor \eqn{n - 1}, and \eqn{\bar w_{ij}} is the
#'         mean of \eqn{w_{kij}} over \eqn{k}. This is the intensity of
#'         \code{\link{shrinkage_corr}}, which returns \eqn{R_\lambda} itself.
#'         The standardised partial variance \eqn{1/\omega_{ii}} is the share
#'         of the standardised variance of variable \eqn{i} left unexplained by
#'         the others under \eqn{R_\lambda}, and is returned as \code{spv} with
#'         \code{return_details = TRUE}.
#' }
#'
#' The method then ensures positive definiteness of \eqn{\Sigma} (adding a very
#' small diagonal \emph{jitter} only if necessary) and computes the precision
#' matrix \eqn{\Theta = \Sigma^{-1}}. Partial correlations are obtained by
#' standardising the off-diagonals of \eqn{\Theta}:
#' \deqn{\mathrm{pcor}_{ij} \;=\;
#'       -\,\frac{\theta_{ij}}{\sqrt{\theta_{ii}\,\theta_{jj}}}, \qquad
#'       \mathrm{pcor}_{ii}=1.}
#'
#' If \code{p_value = TRUE}, the function also reports the classical
#' two-sided test p-values for the sample partial correlations, using
#' \deqn{t_{ij} = \mathrm{pcor}_{ij}
#'   \sqrt{\frac{n - p}{1 - \mathrm{pcor}_{ij}^2}}}
#' with \eqn{n - p} degrees of freedom. These p-values are returned only for
#' \code{method = "sample"}, where they match the standard full-model partial
#' correlation test. Rank-deficient samples and fits requiring diagonal
#' repair are rejected when a p-value is requested.
#'
#' When \code{ci = TRUE}, the function reports Fisher-\eqn{z} confidence
#' intervals for the sample partial correlations. For a partial correlation
#' \eqn{r_{xy \cdot Z}} conditioning on \eqn{c} variables, the transformed
#' statistic is \eqn{z = \operatorname{atanh}(r_{xy \cdot Z})} with standard
#' error
#' \deqn{\operatorname{SE}(z) = \frac{1}{\sqrt{n - 3 - c}},}
#' where \eqn{n} is the effective complete-case sample size used for the
#' estimate. The two-sided normal-theory interval is formed on the transformed
#' scale using \code{conf_level} and then mapped back with \code{tanh()}. Each
#' off-diagonal entry of the matrix conditions on
#' all remaining variables, so \eqn{c = p - 2} and the classical CI requires
#' \eqn{n > p + 1}. This inference is only supported for
#' \code{method = "sample"} without positive-definiteness repair; in
#' unsupported or numerically singular settings, CI bounds are returned as
#' \code{NA} with an informative \pkg{cli} warning or the request is rejected.
#' The Fisher-\eqn{z} standard error assumes Gaussian data. With heavy tailed or
#' skewed dependent data the intervals are too narrow, and a larger sample does
#' not correct them.
#'
#' With \code{ci_method = "jackknife"}, the standard error comes from the data.
#' Let \eqn{z_{(k)}} be the transformed partial correlation without observation
#' \eqn{k}, and \eqn{\bar z} the mean of these \eqn{n} values. Then
#' \deqn{\operatorname{SE}_J(z) = \sqrt{\frac{n - 1}{n}
#'   \sum_{k=1}^{n} \bigl(z_{(k)} - \bar z\bigr)^2},}
#' and the limits are \eqn{\tanh\{z \pm t_{n-1,\,1-\alpha/2}
#' \operatorname{SE}_J(z)\}}. The estimate does not change. The limits are
#' \code{NA} when the covariance matrix is singular after one observation is
#' removed. They are conservative when \eqn{p} is close to \eqn{n}. P-values from
#' \code{p_value = TRUE} use the classical test in both cases.
#'
#' \strong{Interpretation.} For Gaussian data, \eqn{\mathrm{pcor}_{ij}} equals
#' the correlation between residuals from regressing variable \eqn{i} and
#' variable \eqn{j} on all the remaining variables; equivalently, it encodes
#' conditional dependence in a Gaussian graphical model, where
#' \eqn{\mathrm{pcor}_{ij}=0} if variables \eqn{i} and \eqn{j} are
#' conditionally independent given the others. Multiplying \eqn{\Sigma} by
#' any positive scalar leaves the partial correlations unchanged. The sample
#' and \code{"shrink"} estimates are also invariant to separate positive
#' rescalings and shifts of each variable, since \code{"shrink"} works on the
#' correlation scale. Ridge, OAS and graphical lasso act on the covariance
#' scale, so their estimates change when variables are rescaled separately.
#'
#' As the intensity grows, \code{"shrink"} values move from the partial
#' correlations towards the marginal correlations scaled by \eqn{1 - \lambda},
#' since \eqn{R_\lambda = I_p + (1-\lambda)(R - I_p)} has inverse close to
#' \eqn{I_p - (1-\lambda)(R - I_p)} when \eqn{\lambda} is near 1. A pair that is
#' conditionally independent can therefore receive a nonzero value, and the
#' order of the values can differ
#' from the order of both the partial and the marginal correlations.
#'
#' \strong{Degenerate data.} For \code{"sample"} and \code{"shrink"}, a constant
#' column has no correlation, so its row and column of the result are
#' \code{NA}. It does not affect the other columns under \code{"sample"} and
#' does not enter the shrinkage intensity. For \code{"ridge"}
#' and \code{"oas"} a constant column has zero partial correlation with every
#' other variable. The
#' shrinkage estimator needs \eqn{n \ge 3}. When \eqn{\lambda = 0}, whether
#' supplied or estimated, and the number of non constant columns is at least
#' \eqn{n}, \eqn{R} is singular and the function stops with an error rather
#' than adding jitter. With \eqn{\lambda = 0} and fewer non constant columns
#' than \eqn{n}, the correlation matrix of those columns is inverted directly,
#' which gives the sample partial correlations among them. With
#' \eqn{\lambda = 1} the result is the identity.
#' P-values and confidence intervals are not available for \code{"shrink"}.
#' Shrinkage biases these estimates, and neither the usual sampling theory nor a
#' jackknife accounts for that bias, so an interval around the shrunken value can
#' cover a nonzero partial correlation far less often than its nominal level.
#'
#' \strong{Choice of estimator.} When \eqn{p \ge n}, or when one column is a
#' linear combination of others, the sample covariance is singular and has no
#' inverse. The sample partial correlations are then not defined.
#' \code{method = "sample"} warns, and the values it returns depend on the
#' diagonal jitter and on the units of the columns, so they should not be
#' interpreted. Use a regularised method instead. Ridge and OAS both yield
#' well-conditioned \eqn{\Sigma}. Ridge adds a fixed \eqn{\lambda} on the
#' diagonal, whereas OAS shrinks adaptively towards \eqn{\mu_I I_p} with a
#' weight chosen to minimise (approximately) the Frobenius risk under a
#' Gaussian model, often improving mean-square accuracy in high dimension.
#'
#' The graphical lasso is useful when the goal is a sparse network of direct
#' relationships rather than a dense matrix of overall associations. In
#' Gaussian models, zeros in the precision matrix correspond to conditional
#' independences. The penalty sets small entries to exactly zero, which removes
#' indirect associations that are explained by the other variables. The
#' estimated precision matrix is positive definite, also when the sample
#' covariance is singular.
#'
#' \strong{Computational complexity.} The implementation forms \eqn{S} using 'BLAS'
#' \code{syrk} when available and constructs partial correlations by traversing
#' only the upper triangle with 'OpenMP' parallelism. The dense route costs
#' \eqn{O(n p^2 + p^3)}. Positive definiteness is verified via a Cholesky
#' factorisation. If it fails, a tiny diagonal jitter is increased geometrically
#' up to a small cap, at which point the routine signals an error.
#'
#' When \eqn{p > n}, \code{"shrink"}, \code{"ridge"} and \code{"oas"} use a low
#' rank route (\code{route = "low_rank"}). Each of these covariance estimates has
#' the form \eqn{\Sigma = c I_p + A^\top A} with \eqn{A} of size
#' \eqn{n \times p}: \eqn{c = \lambda} and
#' \eqn{A = \sqrt{(1-\lambda)/(n-1)}\,Z} for \code{"shrink"}, with \eqn{Z}
#' the standardised data; \eqn{c = \lambda} and \eqn{A = X_c/\sqrt{n-1}} for
#' \code{"ridge"}; and \eqn{c = \rho\mu_I} and
#' \eqn{A = \sqrt{(1-\rho)/n}\,X_c} for \code{"oas"}, with \eqn{X_c} the
#' centred data. With the Cholesky factorisation
#' \eqn{c I_n + A A^\top = C C^\top} and \eqn{B = C^{-1} A}, the Woodbury
#' identity gives \eqn{\Omega = (I_p - B^\top B)/c}, so with
#' \eqn{d_i = 1 - \lVert b_i \rVert^2},
#' \deqn{\mathrm{pcor}_{ij} = \frac{b_i^\top b_j}{\sqrt{d_i d_j}}.}
#' The factor costs \eqn{O(n^2 p)} time and \eqn{O(np)} memory. For
#' \code{"sparse"} and \code{"edge_list"} output the coefficients are computed
#' block by block and screened against \code{threshold}, so no \eqn{p \times p}
#' matrix is formed; their diagnostics hold \code{n_complete} and
#' \code{n_conditioning} as single integers. The saving needs a positive
#' \code{threshold}: with \code{threshold = 0} every one of the
#' \eqn{p(p+1)/2} entries is retained and stored. When \eqn{c = 0}, as for
#' \code{"ridge"} with \code{lambda = 0}, \eqn{\Sigma} is singular and
#' \eqn{c} is raised with the jitter schedule above, as it is when the
#' factorisation fails; the result is then the ridge estimate with that
#' penalty, not a sample partial correlation. Only the \eqn{n \times n} matrix
#' \eqn{c I_n + A A^\top} is factorised, so the partial correlations stay
#' accurate when the penalty is small relative to the variances. When
#' \eqn{p \le n}, \code{"shrink"} inverts \eqn{R_\lambda} directly.
#'
#' @examples
#' # How much of the height-volume association remains after adjusting for girth?
#' timber <- datasets::trees
#' c(marginal = estimate(pearson_corr(timber))["Height", "Volume"],
#'   partial = estimate(pcorr(timber))["Height", "Volume"])
#'
#' ## Structured MVN with known partial correlations
#' set.seed(42)
#' p <- 12; n <- 1000
#'
#' ## Build a tri-diagonal precision (Omega) so the true partial correlations
#' ## are sparse
#' phi <- 0.35
#' Omega <- diag(p)
#' for (j in 1:(p - 1)) {
#'   Omega[j, j + 1] <- Omega[j + 1, j] <- -phi
#' }
#' ## Strict diagonal dominance
#' diag(Omega) <- 1 + 2 * abs(phi) + 0.05
#' Sigma <- solve(Omega)
#'
#' ## Upper Cholesky
#' L <- chol(Sigma)
#' Z <- matrix(rnorm(n * p), n, p)
#' X <- Z %*% L
#' colnames(X) <- sprintf("V%02d", seq_len(p))
#'
#' pc <- pcorr(X)
#' print(pc, digits = 2)
#' summary(pc)
#' estimate(pc)
#' tidy(pc)
#' plot(pc)
#' check_psd(pc)
#'
#' ## Confidence intervals for sample partial correlations
#' pc_ci <- pcorr(X[, 1:5], ci = TRUE)
#' ci(pc_ci)
#' confint(pc_ci)
#' # The jackknife does not assume Gaussian data
#' ci(pcorr(timber, ci = TRUE, ci_method = "jackknife"))
#'
#' ## True partial correlation from Omega
#' pcor_true <- -Omega / sqrt(diag(Omega) %o% diag(Omega))
#' diag(pcor_true) <- 1
#'
#' ## Quick visual check (first 5x5 block)
#' round(estimate(pc)[1:5, 1:5], 2)
#' round(pcor_true[1:5, 1:5], 2)
#'
#' ## Graphical-lasso example
#' set.seed(100)
#' p <- 20; n <- 250
#' Theta_g <- diag(p)
#' Theta_g[cbind(1:5, 2:6)] <- -0.25
#' Theta_g[cbind(2:6, 1:5)] <- -0.25
#' Theta_g[cbind(8:11, 9:12)] <- -0.20
#' Theta_g[cbind(9:12, 8:11)] <- -0.20
#' diag(Theta_g) <- rowSums(abs(Theta_g)) + 0.2
#'
#' Sigma_g <- solve(Theta_g)
#' X_g <- matrix(rnorm(n * p), n, p) %*% chol(Sigma_g)
#' colnames(X_g) <- paste0("Node", seq_len(p))
#'
#' gfit_1 <- pcorr(X_g, method = "glasso", lambda = 0.02,
#'                 return_cov_precision = TRUE, return_details = TRUE)
#' gfit_2 <- pcorr(X_g, method = "glasso", lambda = 0.08,
#'                 return_cov_precision = TRUE, return_details = TRUE)
#'
#' ## Larger lambda gives a sparser conditional-dependence graph
#' edge_count <- function(M, tol = 1e-8) {
#'   sum(abs(M[upper.tri(M, diag = FALSE)]) > tol)
#' }
#'
#' c(edges_lambda_002 = edge_count(gfit_1$precision),
#'   edges_lambda_008 = edge_count(gfit_2$precision))
#'
#' ## Inspect strongest estimated conditional associations
#' pcor_g <- gfit_1$pcor
#' idx <- which(upper.tri(pcor_g), arr.ind = TRUE)
#' ord <- order(abs(pcor_g[idx]), decreasing = TRUE)
#' head(data.frame(
#'   i = rownames(pcor_g)[idx[ord, 1]],
#'   j = colnames(pcor_g)[idx[ord, 2]],
#'   pcor = round(pcor_g[idx][ord], 2)
#' ))
#'
#' ## More variables than observations
#' set.seed(7)
#' n <- 60; p <- 120
#'
#' ar_block <- function(m, rho = 0.6) rho^abs(outer(seq_len(m), seq_len(m), "-"))
#'
#' ## Two AR(1) blocks on the diagonal
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'   Sigma_hd <- as.matrix(Matrix::bdiag(ar_block(60, 0.6), ar_block(60, 0.6)))
#' } else {
#'   Sigma_hd <- rbind(
#'     cbind(ar_block(60, 0.6), matrix(0, 60, 60)),
#'     cbind(matrix(0, 60, 60), ar_block(60, 0.6))
#'   )
#' }
#'
#' L <- chol(Sigma_hd)
#' X_hd <- matrix(rnorm(n * p), n, p) %*% L
#' colnames(X_hd) <- paste0("G", seq_len(p))
#'
#' pc_oas   <-
#'  pcorr(X_hd, method = "oas",   return_cov_precision = TRUE,
#'        return_details = TRUE)
#' pc_ridge <-
#'  pcorr(X_hd, method = "ridge", lambda = 1e-2,
#'                      return_cov_precision = TRUE, return_details = TRUE)
#' pc_samp  <-
#'  pcorr(X_hd, method = "sample", return_cov_precision = TRUE,
#'        return_details = TRUE)
#' pc_glasso <-
#'  pcorr(X_hd, method = "glasso", lambda = 5e-3,
#'                      return_cov_precision = TRUE, return_details = TRUE)
#'
#' ## Show how much diagonal regularisation was used
#' c(oas_jitter = pc_oas$jitter,
#'   ridge_lambda = pc_ridge$lambda,
#'   sample_jitter = pc_samp$jitter,
#'   glasso_lambda = pc_glasso$lambda)
#'
#' ## Compare conditioning of the estimated covariance matrices
#' c(kappa_oas = kappa(pc_oas$cov),
#'   kappa_ridge = kappa(pc_ridge$cov),
#'   kappa_sample = kappa(pc_samp$cov))
#'
#' ## Simple conditional-dependence graph from partial correlations
#' pcor <- pc_oas$pcor
#' vals <- abs(pcor[upper.tri(pcor, diag = FALSE)])
#' thresh <- quantile(vals, 0.98)  # top 2%
#' edges  <- which(abs(pcor) > thresh & upper.tri(pcor), arr.ind = TRUE)
#' head(data.frame(i = colnames(pcor)[edges[,1]],
#'                 j = colnames(pcor)[edges[,2]],
#'                 pcor = round(pcor[edges], 2)))
#'
#' ## Shrinkage partial correlations with p > n, keeping the strongest edges
#' ## without forming the p x p matrix
#' pc_shrink <- pcorr(X_hd, method = "shrink", output = "edge_list",
#'                    threshold = 0.1, diag = FALSE)
#' attr(pc_shrink, "shrinkage")
#' head(pc_shrink)
#'
#' # Interactive viewing (requires shiny)
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   view_corr_shiny(pc)
#' }
#'
#' @references
#' Chen, Y., Wiesel, A., Eldar, Y. C., & Hero, A. O. (2010).
#' Shrinkage algorithms for MMSE covariance estimation.
#' \emph{IEEE Transactions on Signal Processing}, 58(10), 5016-5029.
#' \doi{10.1109/TSP.2010.2053029}
#'
#' Friedman, J., Hastie, T., & Tibshirani, R. (2008).
#' Sparse inverse covariance estimation with the graphical lasso.
#' \emph{Biostatistics}, 9(3), 432-441. \doi{10.1093/biostatistics/kxm045}
#'
#' Hager, W. W. (1989). Updating the inverse of a matrix.
#' \emph{SIAM Review}, 31(2), 221-239. \doi{10.1137/1031049}
#'
#' Ledoit, O., & Wolf, M. (2004).
#' A well-conditioned estimator for large-dimensional covariance matrices.
#' \emph{Journal of Multivariate Analysis}, 88(2), 365-411.
#' \doi{10.1016/S0047-259X(03)00096-4}
#'
#' Schäfer, J., & Strimmer, K. (2005).
#' A shrinkage approach to large-scale covariance matrix estimation and
#' implications for functional genomics.
#' \emph{Statistical Applications in Genetics and Molecular Biology}, 4(1),
#' Article 32.
#' \doi{10.2202/1544-6115.1175}
#'
#' Warton, D. I. (2008). Penalized normal likelihood and ridge regularization
#' of correlation and covariance matrices. \emph{Journal of the American
#' Statistical Association}, 103(481), 340-349. \doi{10.1198/016214508000000021}
#'
#' Zuber, V., & Strimmer, K. (2009). Gene ranking and biomarker discovery
#' under correlation. \emph{Bioinformatics}, 25(20), 2700-2707.
#' \doi{10.1093/bioinformatics/btp460}
#'
#' @seealso [fit_methods()], [workflow_methods()]
#' @seealso [pearson_corr()], [shrinkage_corr()]
#' @author Thiago de Paula Oliveira
#' @export
pcorr <- function(data, method = c("sample","oas","ridge","glasso","shrink"),
                                na_method = c("error", "complete"),
                                ci = FALSE, conf_level = 0.95,
                                return_cov_precision = FALSE,
                                return_details = FALSE,
                                p_value = FALSE, lambda = 1e-3,
                                output = c("matrix", "sparse", "edge_list"),
                                threshold = 0,
                                diag = TRUE,
                                ci_method = c("fisher", "jackknife"),
                                shrinkage = NULL,
                                n_threads = getOption("matrixCorr.threads", 1L),
                                ...) {
  renamed_args <- .mc_take_renamed_args("pcorr", list(...), given = c(if (!missing(p_value)) "p_value"))
  if ("p_value" %in% names(renamed_args$values)) p_value <- renamed_args$values$p_value
  .mc_extract_legacy_aliases(renamed_args$dots, allowed = character())
  ci_method <- match_arg(ci_method, c("fisher", "jackknife"), arg_name = "ci_method")
  output_cfg <- .mc_validate_output_args(
    output = output,
    threshold = threshold,
    diag = diag
  )
  method <- .mc_match_arg(method)
  na_method <- .mc_match_arg(na_method)
  if (identical(method, "shrink") && !missing(lambda)) {
    abort_bad_arg(
      "lambda",
      message = "is not used with {.code method = \"shrink\"}.",
      .hint = "Set the intensity with {.arg shrinkage}."
    )
  }
  lambda <- check_scalar_numeric(lambda, arg = "lambda", lower = 0, closed_lower = TRUE)
  lambda <- as.numeric(lambda)
  if (!is.null(shrinkage)) {
    if (!identical(method, "shrink")) {
      abort_bad_arg(
        "shrinkage",
        message = "is used only with {.code method = \"shrink\"}.",
        .hint = "Use {.arg lambda} to set the penalty of {.code method = \"ridge\"} or {.code method = \"glasso\"}."
      )
    }
    shrinkage <- check_scalar_numeric(
      shrinkage, arg = "shrinkage", lower = 0, upper = 1,
      closed_lower = TRUE, closed_upper = TRUE
    )
  }
  n_threads <- check_scalar_int_pos(n_threads, arg = "n_threads")
  check_bool(return_cov_precision, arg = "return_cov_precision")
  check_bool(return_details, arg = "return_details")
  check_bool(p_value, arg = "p_value")
  check_bool(ci, arg = "ci")
  if (isTRUE(ci)) {
    check_prob_scalar(conf_level, arg = "conf_level", open_ends = TRUE)
  }
  if (isTRUE(return_cov_precision) && !isTRUE(return_details)) {
    abort_bad_arg(
      "return_details",
      message = "must be TRUE when `return_cov_precision = TRUE`."
    )
  }
  if (!identical(output_cfg$output, "matrix") &&
      (isTRUE(return_cov_precision) || isTRUE(return_details) ||
       isTRUE(p_value) || isTRUE(ci))) {
    abort_bad_arg(
      "output",
      message = "non-matrix outputs currently support point estimates only.",
      .hint = "Set `.arg return_cov_precision = FALSE`, `.arg return_details = FALSE`, `.arg p_value = FALSE`, and `.arg ci = FALSE`."
    )
  }

  numeric_data <- validate_corr_input(
    data,
    check_na = identical(na_method, "error")
  )
  diagnostics_extra <- NULL
  if (identical(na_method, "complete")) {
    cc <- .mc_complete_case_matrix(numeric_data, min_n = 2L, arg = "data")
    numeric_data <- cc$data
    diagnostics_extra <- cc$diagnostics
  }

  if (identical(method, "shrink") && nrow(numeric_data) < 3L) {
    abort_bad_arg(
      "data",
      message = "must have at least 3 rows for {.code method = \"shrink\"}."
    )
  }
  lowrank <- method %in% c("shrink", "oas", "ridge") &&
    ncol(numeric_data) > nrow(numeric_data)
  if (lowrank && !identical(output_cfg$output, "matrix")) {
    return(.mc_pcorr_lowrank_threshold(
      numeric_data, method, lambda, shrinkage, output_cfg, n_threads,
      diagnostics_extra, na_method
    ))
  }

  if (isTRUE(p_value) && !identical(method, "sample")) {
    .mc_abort(
      "{.arg p_value} is available only for {.code method = \"sample\"}."
    )
  }
  if (isTRUE(p_value) && nrow(numeric_data) <= ncol(numeric_data)) {
    .mc_abort(
      "{.arg p_value} requires {.code n > p} so that the sample partial-correlation test has positive degrees of freedom."
    )
  }
  if (isTRUE(ci) && !identical(method, "sample")) {
    .mc_abort(
      "{.arg ci} is available only for the classical {.code method = \"sample\"} partial correlation."
    )
  }
  if (isTRUE(ci) && nrow(numeric_data) <= (ncol(numeric_data) + 1L)) {
    .mc_abort(
      "{.arg ci} requires {.code n > p + 1} so that the Fisher-z partial-correlation interval has positive degrees of freedom."
    )
  }

  needs_repair <- (isTRUE(ci) || isTRUE(p_value)) &&
    .mc_sample_covariance_needs_ci_repair(numeric_data)
  if (isTRUE(p_value) && needs_repair) {
    .mc_abort("Sample partial-correlation p-values are not identified for rank-deficient data.")
  }

  # A constant column has no partial correlation. The sample estimate leaves it
  # out, so it does not make the covariance of the other columns singular.
  constant <- if (identical(method, "sample")) constant_columns_cpp(numeric_data) else FALSE
  drop_constant <- any(constant) && sum(!constant) >= 2L

  res <- partial_correlation_cpp(
    if (drop_constant) numeric_data[, !constant, drop = FALSE] else numeric_data,
    method,
    lambda,
    return_cov_precision,
    p_value,
    shrinkage %||% NA_real_,
    as.integer(n_threads)
  )

  if (isTRUE(p_value) && isTRUE(res$jitter > 0)) {
    .mc_abort("Sample partial-correlation p-values are not identified after covariance repair.")
  }

  if (identical(method, "sample") && sum(!constant) >= 2L) {
    .mc_warn_singular_pcorr(res, nrow(numeric_data), sum(!constant))
  }
  res$max_vif <- NULL
  if (drop_constant) {
    expand <- function(m, fill) {
      out <- matrix(fill, length(constant), length(constant))
      out[!constant, !constant] <- m
      out
    }
    res$pcor <- expand(res$pcor, NA_real_)
    if (!is.null(res$cov)) res$cov <- expand(res$cov, 0)
    if (!is.null(res$precision)) res$precision <- expand(res$precision, NA_real_)
  }

  # set dimnames (cheap; attributes only)
  dn <- list(colnames(numeric_data), colnames(numeric_data))
  if (!is.null(res$pcor)) {
    res$pcor <- structure(res$pcor, dimnames = dn)
    if (!is.null(res$spv))       res$spv <- stats::setNames(res$spv, dn[[1L]])
    if (!is.null(res$p_value))   res$p_value <- structure(res$p_value, dimnames = dn)
    if (!is.null(res$cov))       res$cov <- structure(res$cov, dimnames = dn)
    if (!is.null(res$precision)) res$precision <- structure(res$precision, dimnames = dn)
  } else {
    res <- list(pcor = structure(res[[1L]], dimnames = dn))
  }

  if (any(constant)) {
    res$pcor[constant, ] <- NA_real_
    res$pcor[, constant] <- NA_real_
  }

  diagnostics <- list(
    n_complete = matrix(
      as.integer(nrow(numeric_data)),
      nrow = ncol(numeric_data),
      ncol = ncol(numeric_data),
      dimnames = dn
    ),
    n_conditioning = matrix(
      as.integer(ncol(numeric_data) - 2L),
      nrow = ncol(numeric_data),
      ncol = ncol(numeric_data),
      dimnames = dn
    )
  )
  diagnostics <- .mc_merge_diagnostics(diagnostics, diagnostics_extra)
  diag(diagnostics$n_conditioning) <- 0L
  ci_attr <- NULL
  if (isTRUE(ci)) {
    ci_attr <- .mc_partial_corr_fisher_ci(
      pcor = res$pcor,
      n_complete = nrow(numeric_data),
      n_conditioning = ncol(numeric_data) - 2L,
      conf_level = conf_level,
      jitter = res$jitter %||% NA_real_,
      needs_repair = needs_repair
    )
    if (identical(ci_method, "jackknife")) {
      ci_attr$ci.method <- "jackknife_fisher_z"
      if (!needs_repair && !isTRUE(res$jitter > 0)) {
        limits <- .mc_jackknife_limits(
          res$pcor, partial_jackknife_se_cpp(numeric_data), nrow(numeric_data), conf_level
        )
        off <- row(res$pcor) != col(res$pcor)
        ci_attr$lwr.ci[off] <- limits$lwr[off]
        ci_attr$upr.ci[off] <- limits$upr[off]
      }
    }
  }

  res$method <- method
  res$lambda <- if (method %in% c("ridge", "glasso")) lambda else NA_real_
  res$rho    <- if (identical(method, "oas"))   res$rho %||% NA_real_ else NA_real_
  res$jitter <- res$jitter %||% NA_real_
  shrink <- identical(method, "shrink")
  res$shrinkage <- if (shrink) res$shrinkage else NULL
  res$shrinkage_estimated <- if (shrink) isTRUE(res$shrinkage_estimated) else NULL
  res$route <- res$route %||% "dense"
  res$diagnostics <- diagnostics
  if (!is.null(ci_attr)) {
    res$ci <- ci_attr
  }
  out <- structure(
    res,
    class = c("partial_corr", "list"),
    method = method,
    ci = ci_attr,
    conf.level = if (!is.null(ci_attr)) conf_level else NULL,
    ci.method = if (!is.null(ci_attr)) ci_attr$ci.method else NULL
  )
  if (isTRUE(return_details)) {
    return(out)
  }

  inference <- NULL
  if (isTRUE(p_value)) {
    inference <- list(
      method = "partial_correlation_t_test",
      p.value = res$p_value,
      p_value = res$p_value,
      statistic = NULL,
      parameter = matrix(
        as.integer(nrow(numeric_data) - ncol(numeric_data)),
        nrow = ncol(numeric_data),
        ncol = ncol(numeric_data),
        dimnames = dn
      )
    )
  }
  pcor_obj <- .mc_structure_corr_matrix(
    out$pcor,
    class_name = "partial_corr_matrix",
    method = paste0("partial_correlation_", method),
    description = "Partial correlation matrix",
    symmetric = TRUE,
    diagnostics = diagnostics,
    dimnames = dn,
    classes = c("partial_corr_matrix", "matrix"),
    extra_attrs = c(
      list(
        partial_method = method,
        lambda = out$lambda,
        rho = out$rho,
        jitter = out$jitter
      ),
      .mc_pcorr_shrink_attrs(method, out$shrinkage, out$shrinkage_estimated),
      list(route = out$route),
      if (!is.null(ci_attr)) {
        list(
          ci = ci_attr,
          conf.level = conf_level,
          ci.method = ci_attr$ci.method
        )
      } else {
        list()
      },
      if (!is.null(inference)) list(inference = inference) else list()
    )
  )
  .mc_finalize_corr_output_fast(
    pcor_obj,
    output = output_cfg$output,
    threshold = output_cfg$threshold,
    diag = output_cfg$diag
  )
}

.mc_pcorr_shrink_attrs <- function(method, shrinkage, estimated) {
  if (!identical(method, "shrink")) {
    return(list())
  }
  list(shrinkage = shrinkage, shrinkage_estimated = isTRUE(estimated))
}

# Thresholded partial correlations of the shrinkage, ridge and OAS estimators
# when p > n, computed through the low-rank factor without a p x p matrix.
.mc_pcorr_lowrank_threshold <- function(x, method, lambda, shrinkage, output_cfg,
                                        n_threads, diagnostics_extra, na_method) {
  trip <- pcorr_lowrank_threshold_triplets_cpp(
    x, method, lambda, shrinkage %||% NA_real_,
    threshold = output_cfg$threshold, diag = output_cfg$diag,
    n_threads = as.integer(n_threads)
  )
  p <- ncol(x)
  dn <- list(colnames(x), colnames(x))
  diagnostics <- .mc_merge_diagnostics(
    list(
      n_complete = as.integer(nrow(x)),
      n_conditioning = as.integer(p - 2L)
    ),
    diagnostics_extra
  )
  .mc_finalize_triplets_output(
    triplets = trip[c("i", "j", "x")],
    output = output_cfg$output,
    estimator_class = "partial_corr_matrix",
    method = paste0("partial_correlation_", method),
    description = "Partial correlation matrix",
    threshold = output_cfg$threshold,
    diag = output_cfg$diag,
    source_dim = c(p, p),
    source_dimnames = dn,
    diagnostics = diagnostics,
    extra_attrs = c(
      list(
        partial_method = method,
        lambda = if (identical(method, "ridge")) lambda else NA_real_,
        rho = if (identical(method, "oas")) trip$rho else NA_real_,
        jitter = trip$jitter
      ),
      .mc_pcorr_shrink_attrs(method, trip$shrinkage, trip$shrinkage_estimated),
      list(
        route = "low_rank",
        na_method = na_method,
        n_complete = as.integer(nrow(x))
      )
    )
  )
}

# The sample estimate needs an inverse that does not exist when the covariance
# is singular. Without jitter, rounding can still let the factorisation pass,
# with variance inflation factors near the reciprocal of machine precision.
.mc_warn_singular_pcorr <- function(res, n, p) {
  if (n > p && !isTRUE(res$jitter > 0) && !isTRUE(res$max_vif > 1e12)) return(invisible())
  cli::cli_warn(
    c(
      "The sample covariance matrix is singular, so the sample partial correlations are not defined.",
      "i" = "The returned values depend on a small constant added to the diagonal or on rounding, and on the units of the columns. Do not interpret them.",
      "i" = "Use a regularised method, {.code method = \"shrink\"}, {.val oas}, {.val ridge} or {.val glasso}."
    ),
    class = "matrixCorr_warning"
  )
}

.mc_sample_covariance_needs_ci_repair <- function(x) {
  centered <- scale(as.matrix(x), center = TRUE, scale = FALSE)
  qr(centered)$rank < ncol(centered)
}

.mc_partial_corr_ci_attr <- function(x) {
  if (inherits(x, "partial_corr") && !is.null(x$ci)) {
    return(x$ci)
  }
  attr(x, "ci", exact = TRUE)
}

.mc_partial_corr_pairwise_summary <- function(object,
                                              digits = 4,
                                              ci_digits = 3,
                                              show_ci = NULL) {
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )
  check_inherits(object, "partial_corr")

  ci <- object$ci %||% attr(object, "ci", exact = TRUE)
  diag_attr <- object$diagnostics %||% attr(object, "diagnostics", exact = TRUE)
  p_value <- object$p_value %||% NULL
  out <- .mc_pairwise_matrix_summary(
    object$pcor,
    class_name = "summary.partial_corr",
    digits = digits,
    ci_digits = ci_digits,
    show_ci = show_ci,
    ci_attr = ci,
    diagnostics_attr = diag_attr,
    include_p = NULL,
    extra_columns = if (!is.null(p_value) && is.matrix(p_value) &&
      identical(dim(p_value), dim(as.matrix(object$pcor)))) {
      list(p_value = list(matrix = p_value, digits = NULL))
    },
    overview = .mc_summary_corr_matrix(object$pcor)
  )
  if (identical(ci$ci.method, "jackknife_fisher_z")) attr(out, "ci_method") <- ci$ci.method
  out
}

.mc_partial_corr_fisher_ci <- function(pcor,
                                       n_complete,
                                       n_conditioning,
                                       conf_level = 0.95,
                                       jitter = NA_real_,
                                       needs_repair = FALSE) {
  pcor <- as.matrix(pcor)
  p <- ncol(pcor)
  dn <- dimnames(pcor)
  lwr <- matrix(NA_real_, p, p, dimnames = dn)
  upr <- matrix(NA_real_, p, p, dimnames = dn)
  diag(lwr) <- 1
  diag(upr) <- 1

  out <- list(
    est = unclass(pcor),
    lwr.ci = lwr,
    upr.ci = upr,
    conf.level = conf_level,
    ci.method = "fisher_z_partial"
  )

  if (isTRUE(needs_repair) || (!is.na(jitter) && is.finite(jitter) && jitter > 0)) {
    cli::cli_warn(
      c(
        "Partial-correlation confidence intervals are unavailable for this fit.",
        "i" = "The sample covariance was rank-deficient or required positive-definiteness repair, so the classical Fisher-z partial-correlation interval is not identified.",
        "i" = "Returning {.code NA} confidence bounds."
      ),
      class = c("matrixCorr_warning", "matrixCorr_ci_warning")
    )
    return(out)
  }

  se_denom <- as.numeric(n_complete - 3L - n_conditioning)
  if (!is.finite(se_denom) || se_denom <= 0) {
    .mc_abort(
      "{.arg ci} requires positive Fisher-z residual degrees of freedom; got {.code n_complete - 3 - c = {se_denom}}."
    )
  }

  upper <- 0.5 * (1 + conf_level)
  crit <- if (upper < 1) stats::qnorm(upper) else {
    stats::qnorm((1 - conf_level) / 2, lower.tail = FALSE)
  }
  se <- 1 / sqrt(se_denom)
  eps <- sqrt(.Machine$double.eps)
  boundary_pairs <- 0L

  for (j in seq_len(p - 1L)) {
    for (i in (j + 1L):p) {
      r <- pcor[j, i]
      if (!is.finite(r)) next
      if (abs(r) >= 1) {
        boundary_pairs <- boundary_pairs + 1L
        next
      }
      r_safe <- max(min(r, 1 - eps), -1 + eps)
      z <- atanh(r_safe)
      lo <- tanh(z - crit * se)
      hi <- tanh(z + crit * se)
      lwr[j, i] <- lwr[i, j] <- max(-1, lo)
      upr[j, i] <- upr[i, j] <- min(1, hi)
    }
  }

  out$lwr.ci <- lwr
  out$upr.ci <- upr
  if (boundary_pairs > 0L) {
    cli::cli_warn(
      "{boundary_pairs} partial-correlation pair{?s} were at the boundary +/-1; returning {.code NA} confidence bounds for those pair{?s}.",
      boundary_pairs = boundary_pairs,
      class = c("matrixCorr_warning", "matrixCorr_ci_warning")
    )
  }
  out
}

#' @rdname pcorr
#' @title Print method for \code{partial_corr}
#'
#' @param x An object of class \code{partial_corr}.
#' @param digits Integer; number of decimal places for display (default 3).
#' @param show_method Logical; print a one-line header with \code{method}
#'   (and \code{lambda}/\code{rho} if available). Default \code{TRUE}.
#' @param n Optional row threshold for compact preview output.
#' @param topn Optional number of leading/trailing rows to show when truncated.
#' @param max_vars Optional maximum number of visible columns; `NULL` derives this
#'   from console width.
#' @param width Optional display width; defaults to \code{getOption("width")}.
#' @param show_ci One of \code{"yes"} or \code{"no"}.
#' @param ... Further arguments passed to \code{print.matrix()}.
#' @return Invisibly returns \code{x}.
#' @method print partial_corr
#' @importFrom utils capture.output
#' @export
print.partial_corr <- function(
    x,
    digits = 3,
    show_method = TRUE,
    n = NULL,
    topn = NULL,
    max_vars = NULL,
    width = NULL,
    show_ci = NULL,
    ...
) {
  check_inherits(x, "partial_corr")
  M <- x$pcor
  check_matrix_dims(M, arg = "x$pcor")
  M <- as.matrix(M)

  lines <- character()
  if (isTRUE(show_method)) {
    meth <- if (!is.null(x$method)) as.character(x$method) else NA_character_
    hdr <- switch(
      tolower(meth),
      "oas"   = {
        rho <- if (!is.null(x$rho) && is.finite(x$rho)) sprintf(", OAS rho=%.3f", x$rho) else ""
        paste0("Partial correlation (OAS", rho, ")")
      },
      "ridge" = {
        lam <- if (!is.null(x$lambda) && is.finite(x$lambda)) sprintf(", lambda=%.3g", x$lambda) else ""
        paste0("Partial correlation (ridge", lam, ")")
      },
      "glasso" = {
        lam <- if (!is.null(x$lambda) && is.finite(x$lambda)) sprintf(", lambda=%.3g", x$lambda) else ""
        paste0("Partial correlation (glasso", lam, ")")
      },
      "shrink" = {
        lam <- if (!is.null(x$shrinkage) && is.finite(x$shrinkage)) sprintf(", lambda=%.3g", x$shrinkage) else ""
        paste0("Partial correlation (shrinkage", lam, ")")
      },
      "sample" = "Partial correlation (sample covariance)",
      "Partial correlation"
    )
    lines <- c(lines, hdr)
  } else {
    lines <- c(lines, "Partial correlation matrix:")
  }

  if (length(lines)) writeLines(lines)
  cat("\n")
  .mc_print_corr_matrix(
    x,
    header = "Partial correlation matrix",
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    mat = M,
    ...
  )

  invisible(x)
}

#' @rdname pcorr
#' @method summary partial_corr
#' @title Summary Method for \code{partial_corr} Objects
#'
#' @param object An object of class \code{partial_corr}.
#' @param ... Unused.
#'
#' @return A compact summary object of class \code{summary.partial_corr}.
#' @export
summary.partial_corr <- function(object, n = NULL, topn = NULL,
                                 max_vars = NULL, width = NULL,
                                 show_ci = NULL, ...) {
  check_inherits(object, "partial_corr")
  show_ci <- .mc_validate_yes_no(
    show_ci,
    arg = "show_ci",
    default = .mc_display_option("summary_show_ci", "yes")
  )
  if (!is.null(.mc_partial_corr_ci_attr(object))) {
    return(.mc_partial_corr_pairwise_summary(
      object,
      show_ci = show_ci
    ))
  }
  out <- .mc_summary_corr_matrix(object$pcor, topn = topn)
  out$class <- "partial_corr"
  out$method <- object$method %||% attr(object, "method")
  out$lambda <- object$lambda %||% NA_real_
  out$rho <- object$rho %||% NA_real_
  out$jitter <- object$jitter %||% NA_real_
  out$header <- "Correlation summary"
  class(out) <- c("summary.partial_corr", "summary.matrixCorr", "summary.corr_matrix")
  out
}

#' @rdname pcorr
#' @method print summary.partial_corr
#' @export
print.summary.partial_corr <- function(x, digits = 4, n = NULL, topn = NULL,
                                       max_vars = NULL, width = NULL,
                                       show_ci = NULL, ...) {
  if (inherits(x, "data.frame")) {
    .mc_print_pairwise_summary_digest(
      x,
      title = "Partial correlation summary",
      digits = .mc_coalesce(digits, 4),
      n = n,
      topn = topn,
      max_vars = max_vars,
      width = width,
      show_ci = show_ci,
      ci_method = .mc_printed_ci_method(x, "fisher_z_partial"),
      ...
    )
    return(invisible(x))
  }
  print.summary.matrixCorr(
    x,
    digits = digits,
    n = n,
    topn = topn,
    max_vars = max_vars,
    width = width,
    show_ci = show_ci,
    ...
  )
}

print.summary_partial_corr <- print.summary.partial_corr


#' @rdname pcorr
#' @method plot partial_corr
#' @title Plot Method for \code{partial_corr} Objects
#'
#' @param x An object of class \code{partial_corr}.
#' @param title Plot title. By default, constructed from the estimator in
#' \code{x$method}.
#' @param low_color Colour for low (negative) values. Default
#' \code{"indianred1"}.
#' @param high_color Colour for high (positive) values. Default
#' \code{"steelblue1"}.
#' @param mid_color Colour for zero. Default \code{"white"}.
#' @param value_text_size Font size for cell labels. Default \code{4}.
#' @param show_value Logical; if \code{TRUE} (default), overlay numeric values
#'   on the heatmap tiles.
#' @param mask_diag Logical; if \code{TRUE}, the diagonal is masked
#' (set to \code{NA}) and not labelled. Default \code{TRUE}.
#' @param reorder Logical; if \code{TRUE}, variables are reordered by
#' hierarchical clustering of \eqn{1 - |pcor|}. Default \code{FALSE}.
#' @param ... Additional arguments passed to \code{ggplot2::theme()} or other
#'   \pkg{ggplot2} layers.
#'
#' @return A \code{ggplot} object.
#' @import ggplot2
#' @importFrom stats as.dist hclust
#' @export
plot.partial_corr <- function(
    x,
    title = NULL,
    low_color  = "indianred1",
    high_color = "steelblue1",
    mid_color  = "white",
    value_text_size = 4,
    show_value = TRUE,
    mask_diag = TRUE,
    reorder   = FALSE,
    ...
) {
  check_inherits(x, "partial_corr")
  check_bool(show_value, arg = "show_value")
  check_bool(mask_diag, arg = "mask_diag")
  check_bool(reorder,   arg = "reorder")
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .mc_abort("Package {.pkg ggplot2} is required for plotting.")
  }

  M <- x$pcor
  check_matrix_dims(M, arg = "x$pcor")

  # Ensure dimnames for labelling
  if (is.null(colnames(M))) colnames(M) <- paste0("V", seq_len(ncol(M)))
  if (is.null(rownames(M))) rownames(M) <- colnames(M)

  # Optional reordering by hierarchical clustering of 1 - |pcor|
  if (isTRUE(reorder) && nrow(M) >= 2L) {
    if (nrow(M) == ncol(M)) {
      dist_mat <- 1 - pmin(1, abs(M))
      dist_mat <- (dist_mat + t(dist_mat)) / 2
      diag(dist_mat) <- 0
      dist_mat[!is.finite(dist_mat)] <- 0
      dist_mat <- as.matrix(dist_mat)
      if (nrow(dist_mat) == ncol(dist_mat)) {
        D <- tryCatch(
          stats::as.dist(dist_mat),
          warning = function(w) {
            if (grepl("non-square matrix", conditionMessage(w), fixed = TRUE)) {
              return(NULL)
            }
            msg <- conditionMessage(w)
            cli::cli_warn("{msg}", msg = msg)
            NULL
          }
        )
        if (!is.null(D) && isTRUE(attr(D, "Size") >= 2)) {
          hc <- stats::hclust(D, method = "average")
          ord <- hc$order
          M <- M[ord, ord, drop = FALSE]
        }
      }
    }
  }

  # Default title constructed from x$method (+ tuning, if present)
  if (is.null(title)) {
    method <- tolower(as.character(x$method %||% ""))
    extra <- switch(
      method,
      "oas"   = if (is.finite(x$rho %||% NA_real_)) sprintf(" (OAS, rho=%.3f)", x$rho) else " (OAS)",
      "ridge" = if (is.finite(x$lambda %||% NA_real_)) sprintf(" (ridge, lambda=%.3g)", x$lambda) else " (ridge)",
      "glasso" = if (is.finite(x$lambda %||% NA_real_)) sprintf(" (glasso, lambda=%.3g)", x$lambda) else " (glasso)",
      "shrink" = if (is.finite(x$shrinkage %||% NA_real_)) sprintf(" (shrinkage, lambda=%.3g)", x$shrinkage) else " (shrinkage)",
      "sample" = " (sample)",
      ""
    )
    title <- paste0("Partial correlation heatmap", extra)
  }

  # Build plotting frame
  df <- as.data.frame(as.table(M))
  names(df) <- c("Var1", "Var2", "PCor")

  # Mask diagonal if requested
  if (isTRUE(mask_diag)) {
    df$PCor[df$Var1 == df$Var2] <- NA_real_
  }

  # Reverse y-axis order for a tidy heatmap
  df$Var1 <- factor(df$Var1, levels = rev(unique(df$Var1)))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Var2, y = Var1, fill = PCor)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient2(
      low = low_color, high = high_color, mid = mid_color,
      midpoint = 0, limits = c(-1, 1), name = "Partial r",
      na.value = "grey95"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid  = ggplot2::element_blank(),
      ...
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = NULL, y = NULL)

  if (isTRUE(show_value) && !is.null(value_text_size) && is.finite(value_text_size)) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = ifelse(is.na(PCor), "", sprintf("%.2f", PCor))),
      size = value_text_size, colour = "black"
    )
  }

  p
}


