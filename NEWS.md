# matrixCorr 1.0.0

## Breaking changes

* `ba_rm()`, `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`, and
  `agreement_rm_visit()` stop with an error when the requested AR(1) or CAR(1)
  model cannot be fitted. They do not switch to a simpler model.
* `ba_rm()` rejects duplicate `subject`, `time`, and `method` rows. Use
  `duplicates = "first"`, `"last"`, or `"mean"` to accept them.
* `tidy()`, `estimate()`, `confint()`, and `ci()` return full precision. Pass
  `digits` to round Bland-Altman results. Results of `ci()` always have elements
  named `lwr` and `upr`.

## New features

* `method_spec()` and `fit_methods()` fit several estimators in one call, with
  grouping and several datasets. `summary()`, `tidy()`, `estimate()`, `ci()`,
  and `plot()` inspect the results. See the vignette "Unified statistical
  workflows with matrixCorr".
* `agreement_rm_avg()` and `agreement_rm_visit()` estimate the CCC, bias, and
  limits of agreement for subject averages and for single visits.
* `ccc_rm_reml()`, `agreement_rm_avg()`, `agreement_rm_visit()`, and `ba_rm()`
  support continuous-time AR(1) residuals.
* `pearson_corr()`, `ccc()`, `pcorr()`, `rmcorr()`, and `ccc_rm_ustat()` accept
  `ci_method = "jackknife"` for confidence intervals that do not assume normal
  data. `cia()` and `cia_rm()` accept `inference = "jackknife"`, which improves
  coverage with few subjects.
* `pearson_corr()` accepts `ci_method = "bca"` and `ci_method = "percentile"`
  for bootstrap intervals, with `n_boot` and `seed`.
* `plot()` supports `icc()` and `icc_rm_reml()` results.
* Correlation results report whether the matrix is guaranteed to be positive
  semidefinite.

## Changes to results

* `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`,
  `agreement_rm_visit()`, and `ba_rm()` estimate variance components by REML.
  Estimates and standard errors can differ from earlier versions.
* `ccc_rm_ustat()` has corrected standard errors, which are larger and give
  wider confidence intervals.
* `ccc_glmm()` uses adaptive quadrature, which is accurate for large counts.
* `biserial()` has corrected p-values and confidence intervals.
* `multirater_kappa()` has corrected asymptotic standard errors and tests for
  Fleiss' kappa.
* `plot()` applies the `triangle` option and the other estimator options to
  `shrinkage_corr()` and `bicor()` results.
* `skipped_corr(outlier_rule = "mad")` uses the usual 1.4826 scaling.
* `rmcorr_weighted()` reports both directions in matrix mode, with rows as
  explanatory variables and columns as responses.
* `hsic()` and `robust_dcor()` permutation p-values are reproducible with
  `set.seed()`.

## Speed and memory

* `ccc_rm_reml()`, `icc_rm_reml()`, `agreement_rm_avg()`, and
  `agreement_rm_visit()` are faster, most of all with AR(1) residuals.
* `ccc_rm_ustat()` runs in time linear in the number of subjects when `delta`
  is 0, 1, or 2 and the time weights are diagonal.
* `hsic()` computes permutation p-values faster, and very large inputs keep
  memory bounded. Loading the package no longer loads Matrix.

## Warnings and errors

* `ccc_rm_reml()` and `icc_rm_reml()` warn when `include_subj_method = FALSE` or
  `include_subj_time = FALSE` has no effect on the fit.
* Deprecated functions and arguments give a warning and will be removed on
  31 December 2027.
* `prob_agree()` stops when the predictor separates the two outcomes, because
  the reliability curve has no finite estimate.
* `pcorr()` rejects classical p-values for rank-deficient samples.
