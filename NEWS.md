# matrixCorr 1.0.0

## Breaking changes

* `ba_rm()` now subtracts the second method from the first, as `ba()` does.
  Earlier versions subtracted the first from the second, so the bias, limits of
  agreement and slope change sign. Use the new argument `mode = 2` for the
  earlier direction. The deprecated `bland_altman_repeated()` keeps it.
* `ba_rm()`, `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`, and
  `agreement_rm_visit()` stop with an error when the requested AR(1) or CAR(1)
  model cannot be fitted. They do not switch to a simpler model.
* `ba_rm()` rejects duplicate `subject`, `time`, and `method` rows. Use
  `duplicates = "first"`, `"last"`, or `"mean"` to accept them.
* `tidy()`, `estimate()`, `confint()`, and `ci()` return full precision. Pass
  `digits` to round Bland-Altman results. Results of `ci()` always have elements
  named `lwr` and `upr`.
* Arguments share one name across all estimators. `ci_method` sets the
  interval method, `n_boot` the bootstrap replicates, `n_perm` the
  permutations and `p_value` requests p-values. The old names give a warning
  and will be removed on 31 December 2027; `?"deprecated-matrixCorr"` lists
  them. The `tidy()` settings of `ccc_rm_reml()` and `icc_rm_reml()` report the
  interval method in `ci_method` only.
* `y` is the second argument of `pearson_corr()`. Give the later arguments by
  name.
* `ccc_rm_reml()` and `icc_rm_reml()` have `sb_zero_tol = 0` by default, so
  the fixed-effect dispersion is set to zero only when it is not positive and
  results do not depend on the response units. Give `sb_zero_tol` to use a
  tolerance.
* `ccc_rm_ustat()` now uses the subject jackknife (`ci_method = "jackknife"`)
  by default. The U-statistic delta interval of Carrasco et al. (2013)
  undercovers in finite samples, even for Gaussian data (about 93% for a
  nominal 95% interval with 60 subjects); it remains available as
  `ci_method = "delta"`. Interval labels are now `"subject_jackknife_fisher_z"`
  and `"ustat_delta_fisher_z"` (previously the delta interval was labelled
  `"lin_delta_fisher_z"`).
* `pearson_corr()` and `spearman_rho()` return `NA` off-diagonal coefficients,
  with a warning, when fewer than three observations are available, instead of
  a meaningless +-1.
* `estimate()` and `coef()` on an overall ICC table (`icc(scope = "overall")`)
  return a named vector of the six coefficients, with the coefficient selected
  by `model`, `type` and `unit` in the `"selected"` attribute. Previously the
  vector was unnamed.
* A constant column now has an `NA` diagonal entry in `kendall_tau()`,
  `spearman_rho()` and `bicor()`, in matrix and thresholded output, as in
  `pearson_corr()`.

* `ccc_rm_reml()` stops when `time` is missing. It previously returned the
  estimate of `ccc_rm_ustat()` without fitting its own model. Use `ccc()` for
  one reading per subject and method.
* `print()`, `summary()` and `tidy()` of `ba_rm()` with three or more methods
  name the methods so that every difference is `item1` minus `item2`, as for
  two methods. `ba(mode = 2)` on a wide table follows the same rule.

## New features

* `ba(limits = "percentile")` gives limits of agreement at percentiles of the
  differences, for differences that are not normal, with the order-statistic
  intervals of Hutson (1999).
* `ba(model = "linear")` fits regression-based limits of agreement (Bland and
  Altman 1999, section 3.2) by maximum likelihood in C++: the mean difference
  and the log SD are linear in the paired mean. It reports conditional bias and
  limits at chosen paired means (`at`), delta-method intervals, Wald tests for
  both slopes and a likelihood-ratio test against constant limits. `print()`,
  `summary()`, `plot()`, `tidy()`, `estimate()`, `confint()`, `ci()` and
  protocols (`method_spec("ba", model = "linear")`) support it. Estimates agree
  with `nlme::gls()` using `varExp()`, `gamlss::gamlss()` and
  `glmmTMB::glmmTMB()` with a dispersion formula.

* `method_set()` shares a dataset, measurement columns, grouping, design
  roles and estimator defaults across selected methods in `fit_methods()`.
  Each method can override the shared settings. Individual fit names stay
  available to `extract_fit()`. Named sets appear in design and diagnostic
  summaries.

* `method_spec()` and `fit_methods()` fit several estimators in one call, with
  grouping and several datasets. `summary()`, `tidy()`, `estimate()`, `ci()`,
  and `plot()` inspect the results. See the vignette "Unified statistical
  workflows with matrixCorr".
* `plot()` of a workflow chooses a figure suited to the results. Estimates
  grouped by an ordered column such as visit dates are drawn against it
  (`type = "profile"`), Bland-Altman fits that keep their pairs are drawn as
  differences against means (`type = "bland_altman"`), and other selections
  form a forest table in which all unit-free coefficients share one axis,
  agreement differences have one panel per measurement unit and each
  estimate is printed beside its interval. More than `max_rows` pairwise
  coefficients give heatmaps (`type = "matrix"`). Failed and undefined
  estimates are written in their row and named in the caption.
* The new vignette "Large correlation matrices" shows sparse and edge-list
  output, selection of pairs by size or significance, correlations between
  two sets of columns, sparse input, and shrinkage partial correlations when
  variables outnumber rows.
* `agreement_rm_avg()` and `agreement_rm_visit()` estimate the CCC, bias, and
  limits of agreement for subject averages and for single visits. Differences
  are first method minus second, as in `ba()`, or the reverse with `mode = 2`.
* `cluster_ci()` gives confidence intervals for a workflow whose rows share a
  higher level, such as plots of one hybrid. It refits the workflow without
  each cluster and returns those estimates for intervals of other quantities.
* `ba_rm()` accepts `subject` as text.
* `as.matrix()` returns the matrix of estimates for concordance and intraclass
  correlation results with confidence limits, as for correlations.
* `ccc(ci = TRUE)` returns the estimates of pairs with only two observations,
  with missing limits and a warning. It previously stopped or, with
  `na_method = "pairwise"`, returned a missing estimate.
* Agreement and reliability results no longer print a note on positive
  semidefiniteness, which does not apply to them.
* `ba()` warns when the limits of agreement rest on two pairs, and the
  diagnostics of `fit_methods()` report them as insufficient replication.
* `ccc_rm_reml()`, `agreement_rm_avg()`, `agreement_rm_visit()`, and `ba_rm()`
  support continuous-time AR(1) residuals.
* `pearson_corr()`, `ccc()`, `pcorr()`, `rmcorr()`, `icc()`, and
  `ccc_rm_ustat()` accept `ci_method = "jackknife"` for confidence intervals
  that do not assume normal data. `cia()` and `cia_rm()` accept `inference = "jackknife"`, which improves
  coverage with few subjects.
* `pearson_corr()` accepts `ci_method = "bca"` and `ci_method = "percentile"`
  for bootstrap intervals, with `n_boot` and `seed`.
* `pearson_corr()` keeps the pairs significant at a p-value threshold with
  `threshold_p`, or at a false discovery rate with `threshold_fdr`. With
  complete data, neither forms the dense matrix.
* `pearson_corr()` accepts a sparse `dgCMatrix` with complete data and never
  makes it dense.
* `pearson_corr()` computes the correlations between the columns of two
  matrices with `y`. In `method_spec("pearson", y = ...)`, `y` names the
  second set of columns.
* Thresholded output from `pearson_corr()`, `spearman_rho()`, and `ccc()` with
  `ci = TRUE` stores limits for the retained pairs only, as columns `lwr` and
  `upr` of an edge list or as sparse matrices with the pattern of a sparse
  result. With complete data, the limits are computed for those pairs alone.
* `pcorr()` accepts `method = "shrink"` for partial correlations from the
  correlation matrix shrunk towards the identity. The intensity is estimated
  from the data or set with `shrinkage`. When there are more variables than
  observations, `"sparse"` and `"edge_list"` output for `"shrink"`, `"ridge"`,
  and `"oas"` never forms the full matrix, and `n_threads` sets the threads.
* `plot()` supports `icc()` and `icc_rm_reml()` results.
* `view_corr_shiny()` and `view_rmcorr_shiny()` show each estimand on its own
  scale, with its symbol in the legend, hover text, sliders, and summaries.
  Measures of dependence without a direction use a one sided scale, and
  estimands without a fixed range, such as `hsic(normalise = FALSE)`, take the
  scale from the data. Asymmetric results such as `xi_corr()` are summarised
  over directed pairs. The hover text shows stored confidence limits,
  p-values, and pair counts. A Pairs tab searches and sorts the displayed
  pairs, a Compare tab shows the difference between two results on a common
  scale, and a Code tab gives R code that rebuilds the displayed matrix. The
  heatmap can show only pairs whose interval excludes 0 or whose Benjamini and
  Hochberg adjusted p-value is small, and offers a colour blind safe palette.
  The pairs table, heatmap, variable order, and dendrogram can be downloaded.
  `view_corr_shiny()` accepts `data` to plot the pair behind a clicked cell,
  shows pairs not stored in sparse output as missing, and warns when it skips
  elements of a list.
* Correlation results report whether the matrix is guaranteed to be positive
  semidefinite.
* `bicor()` gains `ci_method = "jackknife"`, a row-deletion jackknife interval
  on the Fisher scale. The default Fisher interval uses the Pearson variance and
  is too narrow for heavy-tailed data.
* `ccc_rm_ustat()` records in the `"pairwise_rows"` attribute how many subjects
  were evaluated pair by pair by the precision fallback.
* `workflow_methods()` lists the estimator identifiers accepted by
  `method_spec()` and `method_set()`.

## Changes to results

* The packaged 2018 maize heights have corrected UAV plot names and leave out
  the early planting on 9 August, when the hand heights repeat the visit
  before. The table has 752 pairs. See `extdata/SOURCES.md`.

* Repeated-measures REML and Poisson agreement fits warn and return missing
  coefficients for non-identifiable comparisons. `ccc_glmm()` also flags
  all-zero methods and reports the correct intercept for reversed pairs.
* `ba_rm()` centres paired differences to stabilise limits of agreement
  and their confidence intervals with large method offsets.
* `agreement_rm_avg()`, `agreement_rm_visit()`, `ccc_rm_reml()` and
  `icc_rm_reml()` reject factor responses before conversion to level codes.
* `ccc_rm_ustat()` retains generalised agreement ratios outside the Fisher
  transformation domain and returns two missing confidence limits.

* `tetrachoric()` and `polychoric()` resolve interior binary correlations
  close to either endpoint and include estimated marginal thresholds in
  Wald standard errors. `polyserial()` includes uncertainty in the observed
  predictor scale. These changes affect confidence intervals and p-values.

* `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`,
  `agreement_rm_visit()`, and `ba_rm()` estimate variance components by REML.
  Estimates and standard errors can differ from earlier versions.
* The between-method variance of `ccc_rm_reml()` and `icc_rm_reml()` was twice
  too large in versions 0.12.2 to 0.13.1 and in the earlier GitHub tag `v.1.0.0`,
  which made the CCC and the agreement ICC too small. Versions up to 0.11.2
  were not affected.
* `ccc_rm_reml()` forms confidence intervals on the Fisher z scale by default
  (`ci_method = "fisher"`), so the limits stay inside the parameter space.
  `ci_method = "auto"`, `"raw"` and `"logit"` remain available.
* `ccc_rm_ustat()` has corrected standard errors, which are larger and give
  wider confidence intervals.
* `ccc_glmm()` uses adaptive quadrature, which is accurate for large counts.
* `biserial()` has corrected p-values and confidence intervals.
* `pearson_corr()` with `ci = TRUE` or `na_method = "pairwise"` is accurate for
  a column with a small spread around a large mean.
* `ccc()` reports a concordance of exactly one for identical columns, with
  both delta method limits at one.
* Jackknife intervals of `pearson_corr()`, `pcorr()`, and `ccc()`, and the
  shrinkage intensity of `shrinkage_corr()`, are accurate for a column with a
  small spread around a large mean.
* `pcorr()` with `method = "ridge"` or `"oas"` and more variables than
  observations computes the partial correlations through a factor of rank
  below the number of observations. Results are more accurate, and differ
  from earlier versions when `lambda` is small relative to the variances.
* `multirater_kappa()` has corrected asymptotic standard errors and tests for
  Fleiss' kappa.
* `plot()` applies the `triangle` option and the other estimator options to
  `shrinkage_corr()` and `bicor()` results.
* `skipped_corr(outlier_rule = "mad")` uses the usual 1.4826 scaling.
* `rmcorr_weighted()` reports both directions in matrix mode, with rows as
  explanatory variables and columns as responses.
* `hsic()` and `robust_dcor()` permutation p-values are reproducible with
  `set.seed()`.
* `ba()` confidence intervals for the limits of agreement use the standard
  error `sd * sqrt(1 / n + z^2 / (2 * (n - 1)))`, where `z` is
  `loa_multiplier`.
* `tetrachoric()` and `polychoric()` estimate each pair from its own table,
  with thresholds from the table after any continuity correction, so results
  agree with and without `ci` or `p_value` and between pair and matrix input.
  The 2 by 2 tetrachoric likelihood matches the cell probabilities to the
  correct margins. With `correct = 0`, a 2 by 2 table with nonempty margins
  and an empty cell now returns the exact boundary limit of -1 or +1 and
  no Wald inference.
* `polyserial()` standardises the continuous variable more accurately for
  large offsets and extreme scales. It retries capped fits from an interior
  starting point and keeps the better likelihood. If the estimate remains at the
  limit of -0.9999 or +0.9999, requested inference flags the boundary and
  returns `NA` for the Wald statistic, p-value and confidence limits.
* `krippendorff_alpha(level = "ordinal")` recomputes the category margins in
  each bootstrap and jackknife sample, so its intervals agree with full refits.
* `pcorr(method = "glasso")` returns a positive definite precision matrix that
  inverts the returned covariance, also when there are more variables than
  observations.
* Average-measure `icc()` is `NA` where the average-measure transformation is
  undefined.
* `ccc_rm_reml()`, `icc_rm_reml()`, and `cia_rm()` estimates and intervals do
  not depend on the response units.
* `dcor()`, `bcdcor()`, `skipped_corr()`, and linear-kernel `hsic()` give the
  same estimates and p-values for very large or very small data values.
  `prob_agree()` does not depend on the origin of the predictor.

## Speed and memory

* Spearman ranks of 512 or more values use a radix sort, which gives the same
  ranks and makes `spearman_rho()` about 1.3 to 2 times faster on complete and
  pairwise data and in its intervals. `spearman_rho()`, `kendall_tau()` and
  `bicor()` also check for constant columns in C++.
* `lancaster_corr()` scales values by an exact power of two without a library
  call per value, which makes the C++ part about 15% faster with identical
  results.

* `dcor()` and `bcdcor()` reuse sorted column orders for distance sums and
  cross-products and accumulate four moments in one Fenwick tree. The cache
  for complete matrices is limited to 64 MiB. Larger inputs use thread-local
  workspaces. Default dense calls also centre columns in compiled code.

* For complete matrices with at least three columns, `kendall_tau()` now
  reuses each column's order, dense ranks and tie counts across pairs.
  A Fenwick tree counts concordant and discordant pairs without re-sorting
  each response. Two-column, pairwise-deletion and interval paths are unchanged.

* `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`, and
  `agreement_rm_visit()` are faster, most of all with AR(1) residuals.
* With diagonal time weights, `ccc_rm_ustat()` takes time proportional to
  `s log s` in the number of subjects `s` for `delta = 0`, and linear in `s`
  for `delta` 1 and 2. It rejects infinite readings.
* `hsic()` computes permutation p-values faster, and very large inputs keep
  memory bounded. Loading the package no longer loads Matrix.
* Thresholded output from `pearson_corr()`, `spearman_rho()`, `ccc()`,
  `bicor()`, `pbcor()`, and `wincor()` runs on `n_threads` threads and does not
  depend on the thread count.
* Thresholded output from `ccc()`, `cohen_kappa()`, `weighted_kappa()`, and
  `gwet_ac()` forms no p by p matrix. Its `diagnostics$n_complete` is the
  single number of complete rows.
* Thresholded output with `na_method = "complete"` no longer forms the dense
  matrix in `pearson_corr()`, `spearman_rho()`, `ccc()`, `cohen_kappa()`, and
  `weighted_kappa()`, and in `bicor()`, `pbcor()`, and `wincor()` without
  intervals.
* Linear-kernel `hsic()` takes time and memory linear in the number of
  observations.
* `krippendorff_alpha()` with ordinal or interval data and `prob_agree()` with
  several groups are faster.
* `robust_dcor()` computes large inputs in column blocks, which keeps memory
  bounded.

## Warnings and errors

* `gwet_ac()` with `se_method = "jackknife"` and 32 or more items no longer
  stops R on builds with OpenMP.
* `pearson_corr()` warns when `n_boot` or `seed` is given with `ci = FALSE`.

* `ccc_rm_reml()` and `icc_rm_reml()` warn when `include_subj_method = FALSE` or
  `include_subj_time = FALSE` has no effect on the fit.
* Deprecated functions and arguments give a warning and will be removed on
  31 December 2027.
* `prob_agree()` stops when the predictor separates the two outcomes, because
  the reliability curve has no finite estimate.
* `pcorr()` rejects classical p-values for rank-deficient samples.
* `prob_agree()` stops when the predictor is constant within a group or the
  information matrix of a reliability curve is singular.
* All errors, warnings, and messages are raised through cli, including those
  from compiled code and those for an invalid choice of an argument. Errors
  name the function that was called and have class `matrixCorr_error`.
* Names of methods, columns, or specifications that contain braces are shown
  as they are. They stopped some calls before, such as
  `ccc_rm_reml(verbose = TRUE)`.
* Functions that fit every pair of methods combine the warnings of the pairs
  into one.
* `use_message` has no effect in `ccc_rm_reml()`, `icc_rm_reml()`, and
  `cia_rm()`. Verbose output always uses cli.

## Bug fixes

* The input check of the matrix estimators ignored `n_threads` and used every
  core. Calls with the default `n_threads = 1` now use one thread throughout.
* `tidy()` keeps working for `ccc()`, `icc()`, the kappa functions and other
  results after broom is loaded. broom replaced the default method on which
  they relied, so each class now has its own method.
* `print()` of `ba()` and `ba_rm()` with three or more methods shows which pair
  each row describes.
* `pcorr()` with `method = "sample"` returns `NA` for a constant column, as
  the other correlations do, instead of zero.
* `ccc_rm_ustat()` reports how many subjects it leaves out because a reading is
  missing.
* `print()` of a grouped fit from `extract_fit()` no longer shows internal task
  codes.

* `icc()` and `ccc(ci = TRUE)` record, like `ccc()`, that positive
  semidefiniteness does not apply to them (`psd_status = "not_applicable"`),
  and print it.

* `view_corr_shiny()` and `view_rmcorr_shiny()`:
  - The PDF download falls back to `grDevices::pdf()` when cairo is reported
    but cannot open a device, as on macOS without XQuartz.
  - A heatmap click selects its pair once. Changing other controls no longer
    repeats the last click, and clicks on the diagonal are ignored. Without
    plotly, a click anywhere inside a cell selects it.
  - With "Use absolute values", the hover and the matrix download show
    absolute values, and the range slider maps between the signed and absolute
    scales. The option is not offered for estimands without direction.
  - The Code tab writes the significance filter as a rule on the stored
    intervals or p-values, so it stays short for wide matrices, and it rebuilds
    plain matrices without dimnames.
  - Heatmap PDFs use `cairo_pdf()` when available, so Greek symbols are drawn.
  - Values without a fixed range, such as covariances, use a colour scale
    centred on zero when they take both signs, and cell labels switch to white
    on dark fills.
  - `default_max_vars` must be a whole number of at least 2 (or `Inf`) and
    `title` a single string, which also names the browser tab. Selecting no
    variables asks for two instead of showing all of them.
  - Matrices whose row names differ from their column names are rejected, a
    list's empty or repeated names are completed and made unique, and skipped
    elements are reported with the reason. `view_rmcorr_shiny()` reports why a
    single object cannot be shown, such as a fit without `keep_data = TRUE`.
  - `view_corr_shiny()` has row and column choosers for the selected pair,
    keeps the variable subset when switching between results, and hides the
    result picker and the Compare tab for a single result.
  - The pair download follows the search and sort of the Pairs tab, the reset
    button also resets the palette and the Pairs settings, variables without a
    stored pair are reported separately from the range filter, the slider of a
    data-driven range starts on its step grid, and p-values are formatted the
    same way throughout. Scatterplots of partial correlations note that they
    show the raw data, and the meta panel names the test behind stored
    p-values.

* A two-method `ba_rm()` result stores the method levels in `methods`.
  `summary()`, `tidy()` and `plot()` name the methods and show the difference
  in the order of the subtraction, instead of "method 1" and "method 2".
* `print()` of a `fit_methods()` `tidy()` table shows the `at` column of
  regression-based limits, so the rows at each paired mean can be told apart.
* `ci()` reports `ci.method` for `ba()` (`"student_t"`), `ba_rm()`
  (`"wald"`) and a two-variable `rmcorr()` (`"fisher_z"` by default).
* A 2 x 2 result with unit diagonal, such as `ccc_rm_ustat()` for two methods,
  prints as positive semidefinite instead of "unknown".

* `rmcorr(ci = TRUE)` now says that `rmcorr()` has no `ci` argument. R
  previously matched `ci` to `ci_method` and gave an unhelpful error.
* The unused C++ default of the outlier cut-off in `skipped_corr()` is now
  `sqrt(qchisq(0.975, 2))`, the value the R function passes.
* The help pages say that the default Fieller interval of `kendall_tau()`
  assumes no ties, cite the variances behind the `multirater_kappa()` test and
  interval, and give the exact `cccrm` source lines for the `ccc_rm_ustat()`
  comparison.
* Objects from `ccc()`, `ccc_rm_ustat()` and `pbcor()` carry a first class
  `"mc_ccc"` or `"mc_pbcor"`. Loading `cccrm` or `WRS2`, which register methods
  for the classes `"ccc"` and `"pbcor"`, no longer breaks `print()` and
  `summary()` for matrixCorr objects. matrixCorr now registers its `print()`
  and `summary()` methods for the prefixed classes only, so loading matrixCorr
  no longer replaces the `cccrm` and `WRS2` methods either.
* A note, shown once per session, says that BLAS threads are not limited unless
  `MATRIXCORR_ENABLE_BLAS_GUARD` is set, when more than one OpenMP thread is
  requested.
* `print()` for `ba()` and `ba_rm()` results no longer fails for fewer than six
  pairs (the sample size overwrote the preview row limit).
* `ba()` reports how many pairs with a missing value it removed.
* With `n_threads > 1`, a once-per-session message explains how to avoid BLAS
  oversubscription.
