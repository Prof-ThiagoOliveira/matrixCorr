# matrixCorr 1.0.0

## Breaking changes

* Model-based repeated-measures estimators (`ba_rm()`, `ccc_rm_reml()`,
  `icc_rm_reml()`, `agreement_rm_avg()`, and `agreement_rm_visit()`) no
  longer substitute a simpler residual covariance structure after estimation
  failure. Failure to fit a requested AR(1) or CAR(1) model now produces an
  informative error, leaving model simplification to the analyst. Existing
  numerical estimation strategies, including an independent-residual fit used
  only to initialise AR(1) estimation, are retained. Analyses previously
  completed under an automatically simplified model may now terminate with
  an error.
* `ba_rm()` now rejects duplicate `subject`-`time`-`method` rows by default for
  independent and discrete AR(1) residuals instead of silently retaining the
  last row. The new `duplicates` argument accepts `"error"` (default),
  `"last"`, `"first"`, or `"mean"`. Continuous-time CAR(1) requires unique
  keys. Previously silent last-row selection made estimates depend on row
  order.

## Bug fixes

* Permutation p-values from `hsic()` and `robust_dcor()` are reproducible with
  `set.seed()` and with the `seed` argument of `fit_methods()`.
* The repeated-measures Gaussian models in `ccc_rm_reml()`, `icc_rm_reml()`,
  `agreement_rm_avg()`, `agreement_rm_visit()`, and `ba_rm()` estimate
  variance components by REML, including discrete and continuous-time AR(1)
  residual models.
* `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`, and
  `agreement_rm_visit()` maximise the restricted likelihood by Fisher scoring.
  Delta standard errors use the inverse expected information of all variance
  components. Estimates do not depend on the measurement scale, and a fit that
  has not converged gives a warning.
* The method dispersion in `ccc_rm_reml()` and agreement `icc_rm_reml()` is the
  sum of squared differences between method means divided by the number of
  ordered method pairs. For two methods it is half the squared bias, as in the
  definition of Lin.
* A discrete AR(1) profile that is flat up to rounding is reported as weakly
  identified, whichever value of the correlation is selected.
* `ba_rm()` maximises the restricted likelihood over the ratio of the subject
  to the residual variance. Estimates do not depend on the measurement scale.
* `ccc_rm_ustat()` standard errors use the variance of a U-statistic with
  kernels of degree two, and agree with the jackknife.
* `ccc_glmm()` integrates the random effects by adaptive Gauss-Hermite
  quadrature centred at the conditional mode of each subject.
* `biserial()` tests a zero coefficient with the pooled two-sample statistic.
  Its confidence limits solve the large-sample equation with the variance of
  Tate (1955) evaluated at each limit.
* `multirater_kappa()` with Fleiss' method and asymptotic inference uses the
  variance under no agreement for the test statistic, and the variance of the
  item contributions for the standard error and confidence interval.
* `skipped_corr(outlier_rule = "mad")` scales the median absolute deviation by
  1.4826. Pairs with a constant column return `NaN`.
* `kendall_tau()` matrices rank the observed values directly, so the result
  does not depend on the measurement unit.
* `dcor()`, `bcdcor()`, `shrinkage_corr()`, and `pcorr()` centre the columns
  before forming products, which keeps precision when means are large relative
  to the standard deviations.
* `tidy()`, `estimate()`, `confint()`, and `ci()` return stored precision. Pass
  `digits` to round Bland-Altman results. For `cia_rm()`, `tidy()` and
  `confint()` return one row per method pair and condition, and `estimate()`
  returns one matrix per condition.
* `prob_agree()` stops when the predictor separates the two outcomes in a
  group, because the reliability curve then has no finite estimate, and warns
  when a curve does not converge.
* `rmcorr_weighted()` reports both directions in matrix mode. Rows identify
  explanatory variables and columns identify responses. Undefined coefficients
  retain their weighted sums of squares, and each direction has its own interval.
* The help for `robust_dcor()` defines its clipped squared scale, and the help
  for `polyserial()` describes the joint maximum-likelihood fit.

* ICC computes ANOVA sums of squares in centred coordinates and uses common
  binary scaling at extreme finite measurement scales. Pairwise tidy output
  retains undefined estimates, requested interval columns and sample counts.
* Workflow diagnostics distinguish the number of finite ICC estimates from
  the number requested. Workflow tables retain the overall ICC test statistics
  and p-values and accept unnamed specification entries with explicit names.


* `pcorr()` rejects classical p-value requests for rank-deficient samples or
  fits requiring covariance repair. Point estimation and standalone interval
  requests keep their existing behaviour for these inputs.
* Pearson correlation and Lin concordance preserve their respective scale
  invariances for extreme finite units in the tested ranges. Repeated-measures
  correlation rescales cross-products when their products fall outside normal
  floating-point range. Confidence intervals for Pearson, Lin concordance,
  repeated-measures correlation, sample partial correlation, normal-based
  Kendall, Cohen and weighted kappa, and Chatterjee’s xi handle
  confidence levels close to one. Bland–Altman and classical ICC also
  evaluate the small upper tail directly when needed. Multi-rater kappa
  uses stable upper tails for extreme Wald intervals and p-values.
* Lin concordance uses pair-specific scaling when columns of very different
  magnitudes make matrix-wide scaling unsuitable.
* Off-diagonal Lin concordance can be zero when one measurement is constant
  and the denominator is positive. The delta interval is undefined in this
  case. When both variances are positive, the delta interval uses the
  continuous limit at zero correlation.
* The two-vector interface of `kendall_tau()` rejects matrix operands.


* The `ba_rm()` continuous-time example is now a short panel simulated from
  the CAR(1) model it fits. The previous example reused a long discrete AR(1)
  series, whose Gaussian likelihood did not converge.

## New features

* `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`, and
  `agreement_rm_visit()` warn when `include_subj_method = FALSE` or
  `include_subj_time = FALSE` is combined with `vc_select = "auto"`, which fits
  every component that the design supports. `ccc_rm_reml()` and `icc_rm_reml()`
  warn when `vc_alpha` or `vc_test_order` is supplied.
* `plot()` supports `icc()` and `icc_rm_reml()` results. Pairwise fits give a
  heatmap with the stored intervals, and overall fits give one point per
  coefficient.
* `method_spec()` and `fit_methods()` support `skipped_corr()`, `cia_rm()`,
  `biserial()`, and `polyserial()`, and accept `"rmcorr_weighted"` for the
  weighted repeated-measures correlation. Biserial and polyserial
  specifications pair every numeric column with every discrete column. The
  discrete columns are those that are not numeric, or those named in `y`.
* Workflow summaries show a `Condition` column when an estimator reports
  several conditions or schedules for the same pair.

* Workflow tables use full precision for Bland-Altman bias and agreement
  limits.
  Workflow summaries print four decimal places, keep grouping identifiers in
  their own format, and point warnings at
  `summary(fits, type = "diagnostics")`.

* Grouping no longer merges distinct numeric values that share a printed
  form, and a character grouping value is not replaced by a missing value
  when another dataset stores the same column as a factor. A specification
  with one observed group stays grouped. Preparation failures and failed
  tasks remain visible when `on_error = "continue"`. Shared preparation
  keys cannot collide through a delimiter inside a name.

* Automatic measurement selection now uses the same columns for every
  grouping scheme of a specification. A numeric column that stratifies one
  scheme is not added to the other schemes.

* `print()`, `summary()`, `tidy()`, `estimate()`, and `ci()` for a fitted
  workflow now lead with the estimates. `summary(fits)` reports estimates
  and intervals. `summary(fits, type = "design")` reports the resolved
  specifications, and `type = "diagnostics"` reports warnings and failures.
  The same selectors (`name`, `estimator`, `domain`, `dataset`, `grouping`)
  apply to each accessor. A large or sparse correlation is described by its
  dimensions. It is not expanded into every pair.

* `fit_methods()` reuses group membership indices and, within one call, a
  measurement-column selection that later estimators request for the same
  rows. Estimators keep their own validation, missing-data rules, and
  numerical methods. `options(matrixCorr.share_preparation = FALSE)` restores
  a private copy for every task. Centred cross-products are not shared.

* `method_spec()` and `fit_methods()` run several existing estimators from one
  protocol. A specification chooses the estimator, the dataset, the measurement
  columns, the design roles, and the grouping. `fit_methods()` expands that
  protocol into one task per observed group and calls the existing functions.
  Pearson correlation is not replaced by a repeated-measures correlation, and
  grouping does not adjust for the grouping columns. The original fitted
  objects are retained. `tidy()`, `estimate()`, `ci()`, and `plot()` provide a
  common way to inspect them. See the vignette
  "Unified statistical workflows with matrixCorr".
* Correlation results record a structural positive semidefiniteness
  classification in `psd_status` and `psd_reason`. The classification follows
  from the estimator construction and the output representation. It does not
  eigen-decompose the matrix or change any coefficient. Inspection methods and
  `view_corr_shiny()` report it. A guarantee is conditional on every
  coefficient being defined and finite.
* Discrete AR(1) estimation searches from -0.99 to 0.99 on the Fisher scale.
  Repeated-measures CCC, ICC, and Bland–Altman fits expose the sampled
  likelihood and flag search-bound and weakly identified estimates.
* Discrete AR(1) in repeated-measures CCC and ICC now forms contiguous
  runs by visit within method when readings from different methods interleave.
* `ccc_rm_reml()`, `agreement_rm_avg()`, `agreement_rm_visit()`, and `ba_rm()`
  support continuous-time AR(1) residuals. Supply elapsed times separately
  from visit identifiers and fix or estimate the decay rate.

* `agreement_rm_avg()` estimates schedule-conditioned CCC, bias, and limits of
  agreement for two methods' subject averages. Compare averages over
  available, matched, or prespecified visits at the same joint fit.
* `agreement_rm_visit()` estimates exact Lin CCC and limits of agreement
  for two methods' single readings at selected matched visits.
* `plot()` for `agreement_rm_avg()` and `agreement_rm_visit()` provides
  Bland-Altman plots, fitted difference densities, and a companion CCC plot.
  Confidence intervals are displayed when available.
* Both functions support opt-in delta-method confidence intervals for CCC
  and each limit of agreement.

# matrixCorr 0.13.0

## New features

* `robust_ccc()` supports the package's standard matrix, sparse, and edge-list
  outputs; `error`, `complete`, and `pairwise` missing-data modes; and the
  shared `print()`, `summary()`, `plot()`, `estimate()`, `coef()`, `tidy()`,
  `ci()`, and `confint()` interfaces.
* Optional paired percentile-bootstrap confidence intervals are available via
  `ci = TRUE`, with bootstrap success counts retained in result diagnostics.

## Bug fixes and result-schema changes

* Native pair coordinates are authoritative. Duplicate-named edges carry a
  row-keyed `corr_pair_pos` map.
* Summary metadata now keeps the output filter threshold separate from latent
  correlation cutpoints. 
* Seed offsets use overflow-safe arithmetic that preserves the previously
  valid mapping and RNG streams.
* Only a Pearson summary without stored inference adds the normal
  approximation, and only for pairs with `n_complete > 3`. Rank, robust, and
  other estimators do not gain a Fisher column from that fallback.
* Summary and tidy append stored adjusted p-values, rejection decisions, and
  skipped-correlation counts and proportions when those matrices are present.
  Unadjusted p-values stay as stored.
* Unnamed matrix edge accessors use source coordinates rather than the edge
  frame's column names. Stored edge values and the `corr_dimnames` attribute
  are unchanged.
* Empty edge and dense accessor tables no longer fail when a scalar bootstrap
  count is attached. The count is repeated once per row, including zero rows.
  `confint()` on an empty edge result reports that no confidence limits are
  stored. Thin edge lists avoid allocating the estimate matrix. Denser edge
  lists reuse the existing dense path when that cost is preferable. Stored
  inference payloads retain their representation.
