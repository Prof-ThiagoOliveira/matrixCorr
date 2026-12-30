# matrixCorr 1.0.0

## Breaking changes

* Arguments share one name across all estimators. `ci_method` sets the interval
  method, `n_boot` the bootstrap replicates, `n_perm` the permutations and
  `p_value` requests p-values. The old names give a warning and will be removed
  on 31 December 2027; `?"deprecated-matrixCorr"` lists them.
* `ba_rm()` subtracts the second method from the first, as `ba()` does, so the
  bias and limits of agreement change sign. Use `mode = 2` for the earlier
  direction.
* `ba_rm()` rejects duplicate `subject`, `time` and `method` rows. Use
  `duplicates = "first"`, `"last"` or `"mean"` to accept them.
* `ccc_rm_ustat()` uses the subject jackknife by default. The earlier interval
  is too narrow with few subjects and remains available as
  `ci_method = "delta"`.
* `ccc_rm_reml()` stops when `time` is missing. Use `ccc()` for one reading per
  subject and method.
* Repeated-measures models stop with an error when the requested AR(1) or
  CAR(1) correlation cannot be fitted. They do not switch to a simpler model.
* `y` is the second argument of `pearson_corr()`. Give the later arguments by
  name.
* `tidy()`, `estimate()`, `confint()` and `ci()` return full precision, and
  results of `ci()` always have elements named `lwr` and `upr`.
* `pearson_corr()` and `spearman_rho()` return `NA` when fewer than three
  observations are available. `kendall_tau()`, `spearman_rho()` and `bicor()`
  return an `NA` diagonal entry for a constant column.

## Changes to results

* The between-method variance of `ccc_rm_reml()` and `icc_rm_reml()` was twice
  too large in versions 0.12.2 to 0.13.1 and in early builds of 1.0.0, which
  made the CCC and the agreement ICC too small. Versions up to 0.11.2 were not
  affected.
* `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`, `agreement_rm_visit()`
  and `ba_rm()` estimate variance components by REML, and results do not depend
  on the response units. `ccc_rm_reml()` forms intervals on the Fisher z scale.
* `ccc_rm_ustat()`, `biserial()` and `multirater_kappa()` have corrected
  standard errors, which change intervals and p-values.
* `tetrachoric()`, `polychoric()` and `polyserial()` are accurate close to -1
  and +1, and their standard errors include the estimated thresholds or scale.
* `ba()` uses `sd * sqrt(1 / n + z^2 / (2 * (n - 1)))` as the standard error of
  the limits of agreement.
* `ccc_glmm()` uses adaptive quadrature, which is accurate for large counts.
* `skipped_corr(outlier_rule = "mad")` uses the usual 1.4826 scaling.
* `krippendorff_alpha(level = "ordinal")` recomputes the category margins in
  each bootstrap and jackknife sample.
* `pcorr()` is more accurate when there are more variables than observations,
  and returns `NA` for a constant column.
* Estimates and intervals are accurate for columns with a small spread around a
  large mean.
* The packaged 2018 maize heights have corrected UAV plot names. See
  `extdata/SOURCES.md`.

## New features

* `fit_methods()` fits several estimators in one call, with grouping and several
  datasets, and `summary()`, `tidy()`, `estimate()`, `ci()` and `plot()` inspect
  the results. `method_spec()` and `method_set()` describe the analysis. See the
  vignette "Unified statistical workflows with matrixCorr".
* `cluster_ci()` gives confidence intervals for a workflow whose rows share a
  higher level, such as plots of one hybrid.
* `agreement_rm_avg()` and `agreement_rm_visit()` estimate the CCC, bias and
  limits of agreement for subject averages and for single visits.
* `ba(model = "linear")` fits limits of agreement that change with the size of
  the measurement, and `ba(limits = "percentile")` gives limits for differences
  that are not normal.
* `ci_method = "jackknife"` gives intervals that do not assume normal data in
  `pearson_corr()`, `ccc()`, `ccc_rm_ustat()`, `icc()`, `bicor()`, `pcorr()`,
  `rmcorr()`, `cia()` and `cia_rm()`. `pearson_corr()` also has bootstrap
  intervals.
* `pearson_corr()` selects pairs by p-value (`threshold_p`) or false discovery
  rate (`threshold_fdr`), accepts sparse `dgCMatrix` input, and correlates the
  columns of two matrices with `y`. See the vignette "Large correlation
  matrices".
* Thresholded output with `ci = TRUE` stores limits for the retained pairs only.
* `pcorr(method = "shrink")` gives shrinkage partial correlations, also when
  there are more variables than observations.
* `ccc_rm_reml()`, `agreement_rm_avg()`, `agreement_rm_visit()` and `ba_rm()`
  support continuous-time AR(1) residuals.
* `plot()` supports `icc()` and `icc_rm_reml()` results.
* The Shiny viewers show each estimand on its own scale, search, sort and
  download pairs, compare two results, and give the R code of the display.
* `view_corr_shiny()` opens anything the package returns, including grouped
  fits and `fit_methods()` workflows, and shows the views that apply to the
  selected result. It includes the pair plots of `view_rmcorr_shiny()`, which is
  deprecated and will be removed on 31 December 2027.

## Speed and memory

* Most estimators are faster than in 0.13.1, above all `kendall_tau()`,
  `spearman_rho()`, `ccc_rm_ustat()`, the REML functions, and the bootstrap and
  jackknife intervals. Dense results need about half the working memory.
* With complete data, thresholded output from `pearson_corr()`,
  `spearman_rho()`, `ccc()`, `cohen_kappa()`, `weighted_kappa()` and `gwet_ac()`
  never forms the full matrix. This also holds for `bicor()`, `pbcor()` and
  `wincor()` without intervals.
* Calls with the default `n_threads = 1` use one thread throughout. The input
  check previously used every core.

## Bug fixes

* `tidy()` on a `fit_methods()` result returns every pair. It no longer stops
  when a specification has more than 2000 pairs.
* `summary(type = "diagnostics")` counts estimates and intervals for results
  with more than 2000 pairs instead of reporting them as missing.
* `plot()` on a `fit_methods()` result no longer stops when one of several
  specifications has more than 2000 pairs. It draws the others, warns with class
  `matrixCorr_large_omitted` and names the omission in the caption.
* `summary()` on a `fit_methods()` result describes concordance and reliability
  matrices with intervals in one line when they have more than 15 pairs, as it
  does for the other coefficients. It previously listed every pair. A closing
  line points to `tidy()` for the estimates.
* `confint()` keeps the visit of a `cia_rm()` result, the coefficient of an
  overall `icc()` and the predictor value of a `prob_agree()` result.
* `print()` shows `robust_ccc()` results as a matrix, without the internal
  attributes. `ci()` also returns a plain estimate matrix for the latent
  correlations.
* All errors, warnings and messages are raised through cli and name the
  function that was called. Column and method names may contain braces.
* Loading matrixCorr no longer interferes with the `print()` and `summary()`
  methods of cccrm and WRS2, or with `tidy()` from broom.
* `gwet_ac(ci_method = "jackknife")` with 32 or more items no longer stops R on
  builds with OpenMP.
* Several estimators no longer risk stopping R on Windows with `n_threads` above
  1.
* `prob_agree()` stops when the predictor is constant within a group or
  separates the two outcomes, because the curve has no finite estimate.
* `ba()` reports how many pairs with a missing value it removed, and
  `ccc_rm_ustat()` how many subjects.
* `$`, `[[` and `names()` give the columns of a `skipped_corr()` edge list.
* `bicor()`, `wincor()` and `robust_ccc()` return `NA` for every constant
  column. Rounding could give a value for constants such as 0.1.
