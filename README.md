
<!-- README.md is generated from README.Rmd. Please edit that file -->

# matrixCorr <img src="man/figures/logo.png" align="right" height="160" />

<!-- badges: start -->

[![CRAN
version](https://www.r-pkg.org/badges/version/matrixCorr)](https://CRAN.R-project.org/package=matrixCorr)
![CRAN
downloads](https://cranlogs.r-pkg.org/badges/grand-total/matrixCorr)
[![R-CMD-check.yaml](https://github.com/Prof-ThiagoOliveira/matrixCorr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Prof-ThiagoOliveira/matrixCorr/actions/workflows/R-CMD-check.yaml)
[![test-coverage.yaml](https://github.com/Prof-ThiagoOliveira/matrixCorr/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/Prof-ThiagoOliveira/matrixCorr/actions/workflows/test-coverage.yaml)
<!-- badges: end -->

`matrixCorr` provides a consistent R interface for correlation,
dependence, agreement and reliability estimation, from small datasets to
high-dimensional applications. It supports wide and repeated-measures
data, robust estimators, and shrinkage for settings where the number of
variables exceeds the sample size.

Estimators can be used individually or combined in a unified statistical
workflow with `fit_methods()` and `method_spec()`. Results follow a
common S3 interface with inspection, extraction and visualisation
methods. Errors, warnings and messages are formatted with `cli`, and an
error names the function that was called and the argument to correct.

Performance-critical paths are implemented in C++ with BLAS and OpenMP.
For large matrices, thresholded results are filtered block by block as
they are computed, so a screen of many variables never stores the full
matrix. The package accepts base matrices, data frames and sparse
`Matrix` input.

Version 1.0.0 renames several arguments and changes some defaults; see
[NEWS](NEWS.md) before upgrading from an earlier release.

## Installation

``` r
# Install from CRAN
install.packages("matrixCorr")

# Development version from GitHub
# install.packages("remotes")
remotes::install_github("Prof-ThiagoOliveira/matrixCorr")
```

## Quick start

### 1. Correlation with wide data

``` r
library(matrixCorr)

set.seed(1)
X <- as.data.frame(matrix(rnorm(300 * 6), ncol = 6))
names(X) <- paste0("V", 1:6)

R_pear <- pearson_corr(X, ci = TRUE)
R_bicor <- bicor(X)

print(R_pear, digits = 2)
#> Pearson correlation matrix
#>   method      : pearson
#>   dimensions  : 6 x 6
#>   ci          : yes
#> Positive semidefiniteness: guaranteed when every coefficient is defined and finite
#> Reason: Gram matrix of one common set of transformed columns, provided every coefficient is defined and finite.
#> 
#>       V1    V2    V3    V4    V5    V6
#> V1  1.00  0.02  0.04 -0.02 -0.07  0.01
#> V2  0.02  1.00  0.04  0.03 -0.05  0.13
#> V3  0.04  0.04  1.00 -0.06  0.08 -0.14
#> V4 -0.02  0.03 -0.06  1.00  0.07  0.03
#> V5 -0.07 -0.05  0.08  0.07  1.00  0.04
#> V6  0.01  0.13 -0.14  0.03  0.04  1.00
summary(R_pear)
#> Pearson correlation summary
#>   output      : matrix
#>   dimensions  : 6 x 6
#>   retained_pairs: 15
#>   threshold   : 0.0000
#>   diag        : included
#>   estimate    : -0.1410 to 0.1272
#>   ci          : 95%
#>   ci_method   : fisher_z
#>   ci_width    : 0.222 to 0.226
#>   cross_zero  : 13 pair(s)
#> Positive semidefiniteness: guaranteed when every coefficient is defined and finite
#> Reason: Gram matrix of one common set of transformed columns, provided every coefficient is defined and finite.
#> 
#>  item1 item2 estimate n   95% CI             p_value
#>  V3    V6    -0.1410  300 [-0.2502, -0.0282] 0.0144 
#>  V2    V6     0.1272  300 [0.0142, 0.2371]   0.0275 
#>  V3    V5     0.0776  300 [-0.0360, 0.1892]  0.1802 
#>  V4    V5     0.0724  300 [-0.0412, 0.1841]  0.2116 
#>  V1    V5    -0.0650  300 [-0.1770, 0.0486]  0.2618 
#>  ...   ...   ...      ... ...                ...    
#>  V2    V4     0.0335  300 [-0.0801, 0.1462]  0.5638 
#>  V4    V6     0.0324  300 [-0.0811, 0.1451]  0.5766 
#>  V1    V2     0.0236  300 [-0.0899, 0.1365]  0.6845 
#>  V1    V4    -0.0185  300 [-0.1315, 0.0949]  0.7500 
#>  V1    V6     0.0130  300 [-0.1004, 0.1261]  0.8225 
#> ... 5 more rows not shown (omitted)
#> Use as.data.frame()/tidy()/as.matrix() to inspect the full result.
plot(R_bicor)
```

<img src="man/figures/README-unnamed-chunk-3-1.png" alt="" width="100%" />

The same matrix-style workflow extends to Spearman, Kendall, distance
correlation, HSIC/kernel dependence, partial correlation, shrinkage
correlation, latent correlation, and the robust estimators `pbcor()`,
`wincor()`, and `skipped_corr()`.

Confidence intervals use the shared `ci_method` argument. Besides the
default analytical intervals, Pearson, CCC, partial, biweight and
repeated-measures correlations and the ICC offer a jackknife interval
that deletes one independent unit at a time (`ci_method = "jackknife"`).

`hsic()` computes pairwise kernel dependence matrices with Gaussian,
linear, Laplace, and polynomial kernels. It defaults to the package’s
normalised kCor-style output; use `normalise = FALSE` to return raw HSIC
estimates, and `p_value = TRUE` for permutation-based independence
tests.

### 2. Large matrices

With many variables, keep only the pairs you need.
`output = "edge_list"` or `"sparse"` with a `threshold` returns the
retained coefficients without storing the full matrix; `threshold_p` and
`threshold_fdr` select pairs by significance instead of size.

``` r
set.seed(2)
G <- matrix(rnorm(100 * 200), 100, 200)
G[, 1:5] <- G[, 1:5] + rnorm(100)
edges <- pearson_corr(G, output = "edge_list", threshold = 0.4, diag = FALSE)
nrow(edges)
#> [1] 10
head(edges)
#> Pearson correlation edge list
#>   method      : pearson
#>   dimensions  : 6 x 3
#> Positive semidefiniteness: not applicable
#> Reason: An edge list is not a complete joint correlation matrix.
#> 
#>  row col value 
#>  1   2   0.4229
#>  1   3   0.4321
#>  1   4   0.4394
#>  1   5   0.4509
#>  2   3   0.5068
#>  2   4   0.5301
```

The [large matrices
vignette](vignettes/v03-large-correlation-matrices.Rmd) explains the
three selection rules, correlations between two sets of columns, sparse
input and shrinkage partial correlations when variables outnumber rows.

### 3. Agreement with wide data

For wide data with discordant outliers, `robust_ccc()` replaces the
classical means, variances, and covariance in Lin’s coefficient with
joint, reweighted minimum covariance determinant estimates. Set `seed`
for reproducible FastMCD searches; percentile bootstrap intervals are
available with `ci = TRUE`.

``` r
set.seed(42)
reference <- rnorm(40)
method <- reference + rnorm(40, sd = 0.2)
method[1] <- -8
reference[1] <- 9

wide_agreement <- data.frame(reference, method)

fit_ccc <- ccc(wide_agreement)
fit_robust_ccc <- robust_ccc(wide_agreement, seed = 42)

c(
  classical = estimate(fit_ccc)[1, 2],
  robust = estimate(fit_robust_ccc)[1, 2]
)
#>  classical     robust 
#> -0.1085298  0.9892595
```

Use `robust_ccc()` when an approximately elliptical, unimodal core is a
reasonable model and resistance to contamination is required. It is not
a distribution-free replacement for `ccc()`; `alpha` controls the
robustness and efficiency trade-off.

### 4. Unified statistical workflows

Use `fit_methods()` to run several estimators under a shared protocol.
Use `method_set()` to share settings across part of that protocol. For
example, these correlations share a grouping while the pooled estimate
uses all rows.

``` r
protocol <- list(
  within = method_set(c("pearson", "spearman"), group_by = "Species"),
  pooled = method_spec("pearson")
)
fit_methods(iris, protocol, vars = c("Sepal.Length", "Petal.Length"))
```

The following example uses the wide dataset from the previous section to
estimate both association and concordance with confidence intervals:

``` r
fits <- fit_methods(
  wide_agreement,
  methods = c("pearson", "spearman", "ccc"),
  vars = c("reference", "method"),
  defaults = list(ci = TRUE)
)

summary(fits)
#> 95% confidence intervals
#> 
#> Estimator  Variable 1  Variable 2  Estimate  Lower CI  Upper CI
#> Pearson    reference   method      -0.1117   -0.4090   0.2070  
#> Spearman   reference   method      0.8362    0.5403    1.0000  
#> CCC        reference   method      -0.1085   -0.3953   0.1975
```

Use the diagnostic summary to inspect the analytical sample. The plot
puts every coefficient on one axis, grouped by family, and prints each
estimate beside its 95% confidence interval.

``` r
results <- tidy(fits)
summary(fits, type = "diagnostics")
#> Workflow diagnostics
#> 
#>      name estimator  grouping group  status n_warnings n_input n_prepared
#>   pearson   pearson ungrouped   all success          0      40         40
#>  spearman  spearman ungrouped   all success          0      40         40
#>       ccc       ccc ungrouped   all success          0      40         40
#>                                        call n_complete prepared_layout
#>  pearson_corr(data[, c(reference, method)])         40            wide
#>  spearman_rho(data[, c(reference, method)])         40            wide
#>           ccc(data[, c(reference, method)])         40            wide
#>  na_method  sample_scope n_estimated n_estimands n_ci n_obs
#>      error complete-case           1           1    1    40
#>      error complete-case           1           1    1    40
#>      error complete-case           1           1    1    40
plot(fits)
```

<img src="man/figures/README-unified-workflow-plot-1.png" alt="" width="100%" />

The [unified workflow
vignette](vignettes/v08-unified-statistical-workflows.Rmd) applies one
protocol to two years of UAV and hand measurements of maize height. It
combines within-plot and visit-specific association, concordance,
reliability, and limits of agreement.

### 5. Agreement with repeated measures

``` r
set.seed(6)
S <- 24
Tm <- 4
id <- factor(rep(seq_len(S), each = 2 * Tm))
method <- factor(rep(rep(c("A", "B"), each = Tm), times = S))
time <- rep(rep(seq_len(Tm), times = 2), times = S)

u <- rnorm(S, 0, 0.9)[as.integer(id)]
um <- rnorm(S * 2, 0, 0.25)
um <- um[(as.integer(id) - 1L) * 2L + as.integer(method)]
y <- u + um + (method == "B") * 0.2 + rnorm(length(id), 0, 0.35)

dat_rm <- data.frame(y, id, method, time)

fit_ccc_rm <- ccc_rm_reml(
  dat_rm,
  response = "y",
  subject = "id",
  method = "method",
  time = "time"
)

summary(fit_ccc_rm)
#> 
#> Repeated-measures concordance (REML)
#> 
#> Concordance estimates
#> 
#>  item1 item2 estimate n_subjects n_obs SB     se_ccc
#>  A     B     0.8865   24         192   0.0547 0.0401
#> 
#> Variance components
#> 
#>  sigma2_subject sigma2_subject_method sigma2_subject_time sigma2_error
#>  0.8205         0.0193                0.0012              0.1243      
#> 
#> AR(1) diagnostics
#> 
#>  ar1_rho ar1_rho_lag1 ar1_rho_mom ar1_pairs ar1_pval use_ar1 ar1_recommend
#>  -0.1272 -0.1272      -0.1272     144       0.1269   FALSE   FALSE
```

Use `agreement_rm_avg()` when each method reports an average over
several visits. A named list of planned comparisons lets you specify the
visits and optional weights for each method. Both comparisons below use
the same fit.

``` r
plans <- list(
  same_visits = list(visits = list(A = 1:2, B = 1:2)),
  later_B = list(visits = list(A = 1:2, B = 3:4),
                 weights = list(B = c(1, 2)))
)

fit_avg <- agreement_rm_avg(dat_rm, "y", "id", "method", "time", planned = plans)
estimate(fit_avg)
#>   item1 item2 schedule  estimate       bias lower_limit upper_limit n_subjects
#> 1     A     B  planned 0.8558919 -0.3370413   -1.128087   0.4540040         NA
#> 2     A     B  planned 0.8528902 -0.3346495   -1.145255   0.4759559         NA
#>   n_obs    scenario
#> 1    NA same_visits
#> 2    NA     later_B
```

Use `agreement_rm_visit()` when each method reports a single reading at
the same visit. By default, the function gives equal weight to visits
with at least one complete pair. Supply `visits` to select specific
visits. For both functions, bias and limits of agreement are for method
1 minus method 2 in factor-level order, as in `ba()` and `ba_rm()`.

``` r
fit_visit <- agreement_rm_visit(dat_rm, "y", "id", "method", "time", visits = 1:2)
estimate(fit_visit)
#>   item1 item2  estimate       bias lower_limit upper_limit
#> 1     A     B 0.8039123 -0.3370413   -1.387477   0.7133949
```

For measurements at irregular times, use `ar = "car1"` and pass an
elapsed-time column, for example `elapsed = "minutes"`. The visit column
still determines which readings match. This option is available in
`ccc_rm_reml()`, `agreement_rm_avg()`, `agreement_rm_visit()`, and
`ba_rm()`. Supply a positive `decay` to fix it, or leave it at
`NA_real_` to estimate it by Gaussian maximum likelihood. Failure to
estimate a requested AR(1) or CAR(1) residual structure produces an
informative error. A simpler residual structure, including independent
residuals (`ar = "none"`), must be requested explicitly.

## Supported estimators and tools

| Area | Functions and tools |
|----|----|
| General correlations | `pearson_corr()`, `spearman_rho()`, `kendall_tau()` |
| Robust correlations | `bicor()`, `pbcor()`, `wincor()`, `skipped_corr()`, with `skipped_corr_masks()` to see which points each pair excluded |
| Lancaster correlation | `lancaster_corr()` for rank- and moment-based dependence, confidence intervals, and permutation tests |
| Distance correlation | `dcor()`, `bcdcor()`, `robust_dcor()` |
| Kernel dependence | `hsic()` for raw biased/unbiased HSIC, normalised kCor-style dependence, kernel bandwidth rules, and permutation p-values |
| Partial correlation | `pcorr()` with sample, OAS, ridge, graphical lasso or shrinkage (`method = "shrink"`) estimates |
| Directed dependence | `xi_corr()` for Chatterjee rank correlation, with directed/asymmetric matrices and m-out-of-n bootstrap confidence intervals |
| Latent categorical/ordinal correlations | `tetrachoric()`, `polychoric()`, `polyserial()`, `biserial()` |
| Repeated-measures correlation | `rmcorr()`, with the weighted form for unbalanced data (`estimator = "weighted"` or `rmcorr_weighted()`) |
| Shrinkage for $p >> n$ | `shrinkage_corr()` |
| Agreement: two-rater categorical ratings | `cohen_kappa()` and `gwet_ac()` for nominal AC1/AC2 agreement, `weighted_kappa()` for ordered categories |
| Agreement: multi-rater and panel reliability | `multirater_kappa()`, `gwet_ac()` for panel AC1/AC2 agreement, `krippendorff_alpha()` |
| Agreement: Bland-Altman | Two-method or pairwise wide-input `ba()`, regression-based limits with `ba(model = "linear")`, percentile limits with `ba(limits = "percentile")`, repeated-measures `ba_rm()` |
| Agreement: individual agreement | Replicated long-format `cia()`, repeated-measures `cia_rm()` |
| Agreement: probability of agreement | `prob_agree()` |
| Agreement: concordance | Pairwise Lin’s CCC `ccc()`, MCD-based robust CCC `robust_ccc()`, repeated-measures LMM/REML `ccc_rm_reml()`, Poisson GLMM count-data CCC `ccc_glmm()`, non-parametric `ccc_rm_ustat()` |
| Agreement: repeated-measures CCC and limits of agreement | Subject averages `agreement_rm_avg()`, single readings at matched visits `agreement_rm_visit()` |
| Agreement: intraclass correlation | Wide-data `icc()` with pairwise and overall scope, repeated-measures REML `icc_rm_reml()` |
| Unified statistical workflows | `method_spec()`, `method_set()`, `fit_methods()`, and `workflow_methods()` to list the estimator identifiers, for multiple estimators, datasets, and grouping schemes, with common result inspection, and `cluster_ci()` for intervals that delete whole clusters |
| Interactive viewers | `view_corr_shiny()` for any matrix estimator, each estimand on its own scale, and `view_rmcorr_shiny()` for repeated-measures correlation |

## Computational settings

Most computational functions expose an `n_threads` argument and default
to:

``` r
getOption("matrixCorr.threads", 1L)
```

To define a package-wide default once per session:

``` r
options(matrixCorr.threads = parallel::detectCores(logical = FALSE))
```

## Vignettes

The package documentation is organised as a set of workflow vignettes.
The README is intentionally brief; the vignettes are the main user
guide.

- `vignette("v01-matrixCorr-introduction", package = "matrixCorr")`
  introduces the package structure, common object behaviour, and shared
  display conventions.
- `vignette("v02-wide-correlation-workflows", package = "matrixCorr")`
  covers Pearson, Spearman, Kendall, distance correlation, and the
  general wide-data matrix workflow.
- `vignette("v03-large-correlation-matrices", package = "matrixCorr")`
  covers sparse and edge-list output, selection by size or significance,
  correlations between two sets of columns, and sparse input.
- `vignette("v04-robust-and-highdim-correlation", package = "matrixCorr")`
  covers robust estimators, shrinkage, and high-dimensional settings.
- `vignette("v05-latent-and-mixed-scale-correlation", package = "matrixCorr")`
  covers tetrachoric, polychoric, polyserial, and biserial correlation.
- `vignette("v06-agreement-and-icc-wide", package = "matrixCorr")`
  covers Bland-Altman analysis, concordance, and intraclass correlation
  for wide data.
- `vignette("v07-repeated-measures-workflows", package = "matrixCorr")`
  covers repeated-measures correlation, repeated agreement, and repeated
  reliability workflows.
- `vignette("v08-unified-statistical-workflows", package = "matrixCorr")`
  covers reusable protocols combining multiple estimators, datasets,
  design roles, and grouping schemes.

If you want a compact overview of the available estimators, start with
the introduction vignette and then move to the workflow family that
matches your data layout and scientific question.

## Contributing

Contributions from researchers wishing to extend the available
estimators are welcome, as are issues and pull requests. Please see
[CONTRIBUTING](CONTRIBUTING.md) for the development setup, the pull
request checklist and the conventions for errors and warnings.

## License

GPL (\>= 3) [Thiago de Paula
Oliveira](https://orcid.org/0000-0002-4555-2584)

This is a copyleft license: modified versions distributed to others must
be distributed under the same GPL terms.
