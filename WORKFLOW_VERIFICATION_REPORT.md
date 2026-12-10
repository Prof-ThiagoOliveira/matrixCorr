# Workflow verification report

## 1. Executive summary

The workflow dispatches the eight registered estimators and, on the cases compared here, returns objects identical to the direct native calls. Two defects could change what a user believes was estimated without an error.

Automatic measurement selection used only the grouping columns of the current scheme. With `vars` left unset, a numeric `time` column entered the overall and gender analyses and was dropped only in the time analysis. Those fits were therefore different estimands. Selection now excludes the union of that specification's grouping columns, so every scheme of one specification uses the same measurements.

`extract_fit()` built a logical mask that contained `NA` for grouping columns that do not apply to other schemes. Subsetting then failed, or could not be trusted. Non-matches are now `FALSE`.

Printed tidy tables also chose grouping columns by searching the scheme name for the column name. A scheme called `demographic` hid `gender`. Display now uses the column names stored on the task.

The release assessment is **ready for release**. The corrected paths have regression tests, match the native objects, and `R CMD check --no-manual` of this tree is Status OK. Preparation sharing did not make the measured workloads faster, and several large benchmarks were not repeated.

## 2. Package version and Git commit

| Item | Value |
|---|---|
| Package | matrixCorr 0.13.1 |
| Commit reviewed | `3f7534f1a630d4dbb51f8196744c34fa23bbcff4` (`tidy corr fit`) |
| Parent history | `dedaa6d`, `07fb0eb`, on `57d7d5f` |
| Corrections | Uncommitted working-tree changes described in section 17 |

## 3. Architecture reviewed

Public entry points remain `method_spec()`, `fit_methods()`, and `extract_fit()`, with `print()`, `summary()`, `tidy()`, `estimate()`, `ci()`, and `plot()`.

| Stage | Implementation |
|---|---|
| Specification | `R/method_spec.R`, `.mc_workflow_registry()` |
| Dataset and design resolution | `R/fit_methods.R`, `.mc_expand_tasks()`, `.mc_resolve_measurements()` |
| Group expansion | `.mc_grouping_schemes()`, `.mc_cached_groups()` |
| Preparation cache | `.mc_structural_facts()`, one measurement-frame slot, `options(matrixCorr.share_preparation)` |
| Native call | `.mc_run_task()` calls the registered function |
| Reporting | `R/fit_report.R` |
| Native extraction | `R/accessors.R` |

The workflow does not implement a second correlation, concordance, agreement, or ICC formula. Shared preparation stores dimensions, names, numeric columns, and group indices. It does not share ranks, covariances, or confidence intervals.

## 4. Native estimator inventory

Verified against `.mc_workflow_registry()`.

| Workflow id | Native function | Domain | Role | Consumed design | Interval |
|---|---|---|---|---|---|
| pearson | `pearson_corr` | association | matrix | none | when `ci = TRUE` |
| spearman | `spearman_rho` | association | matrix | none | when `ci = TRUE` |
| kendall | `kendall_tau` | association | matrix | none | when requested |
| ccc | `ccc` | concordance | matrix | none | when `ci = TRUE` |
| ba | `ba` | agreement | paired | none | Bland–Altman intervals are part of `ba()` |
| rmcorr | `rmcorr` | association | repeated wide | subject | estimator-specific |
| icc | `icc` | reliability | ratings | none | when `ci = TRUE` |
| ba_rm | `ba_rm` | agreement | repeated long | response, subject, method, time | estimator-specific |

`bland_altman` is an alias of `ba`. Pearson, Spearman, Kendall, CCC, and ordinary Bland–Altman do not consume `subject` or `time`. Supplying those columns does not turn Pearson into repeated-measures correlation.

## 5. Test environment

| Item | Value |
|---|---|
| R | 4.6.1 (2026-06-24) |
| OS | Linux 7.0.0-43-generic |
| BLAS | `/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3` |
| Threads | `options(matrixCorr.threads = 1)` |
| Installed package at review start | 0.13.1, built 2026-12-10 15:14:21 UTC |

## 6. Baseline results

The tree at `3f7534f` was clean. A previous `R CMD check --no-manual` of that revision, including vignettes, was Status OK, with notes for C++17 and installed size.

The corrected tree was checked again from `/tmp` with `R CMD check --no-manual` (R 4.6.1, 2026-12-10 15:29–15:44 UTC). Status: OK. Tests (`sparse-summary.R`, `testthat.R`), examples, and vignette rebuild were OK. The same two INFO notes remain: C++17, and an installed size of 47.9 Mb. There were no new errors, warnings, or notes.

## 7. Confirmed defects

| ID | Severity | Status | Component |
|---|---|---|---|
| W1 | Critical | Corrected | `.mc_resolve_measurements()` |
| W2 | High | Corrected | `extract_fit()` |
| W3 | High | Corrected | `print.matrixCorr_tidy()` |
| W4 | Medium | Corrected | `.mc_reported_pairs()` |
| W5 | Medium | Corrected | sparse overview wording |
| W6 | Medium | Corrected | `.mc_fmt_num()` |
| W7 | Medium | Corrected | `estimate()` / `ci()` on a fit set |
| W8 | Low | Corrected | task validation message |

### W1. Measurement set changed with the grouping scheme

Reproduction: a data frame with numeric `subject`, `time`, and `year`, plus `uav` and `manual`, fitted with `methods = "pearson"` and

```r
group_by = list(overall = character(0), gender = "gender", time = "time")
```

and `design = list(subject = "subject")`, with `vars` unset.

Expected: every scheme estimates the same columns. `time` is a grouping column of the specification, so it is not a measurement.

Observed before the correction: overall and gender used `subject, time, year, uav, manual` when subject was not in the design, and still included `time` when subject was declared. The time scheme dropped `time`. The overall Pearson matrix was not the correlation of the intended measurements.

Root cause: automatic selection subtracted only `group_cols` of the scheme being expanded.

Correction: subtract `specification_groups`, the union of grouping columns for that specification, together with design columns. Explicit `vars` is unchanged. A numeric column that is neither a design column nor a grouping column of the specification, such as `year` in the example, remains a measurement. That is the documented rule.

Regression test: `tests/testthat/test-workflow-verification.R`, "automatic measurements stay the same across grouping schemes".

Risk: a user who relied on a numeric stratifier being correlated in the ungrouped scheme, while also grouping by it, will now see that column excluded everywhere. The previous behaviour estimated different variables under one specification name.

### W2. Group extraction mask contained NA

`extract_fit(fits, "pearson", group = list(time = 1))` compared `time` on rows whose scheme does not use `time`. Those keys are missing, so the comparison was `NA`. `[.matrixCorr_grouped_fit` then aborted with "does not match the grouped fits."

Expected: schemes that do not use the named column do not match, and the time stratum that does match is returned.

Correction: `NA` comparisons are treated as non-matches, and an empty selection is tested with `isTRUE(any(keep))`.

Regression test: the same verification file extracts `time = 1` and compares it with `pearson_corr()` on that slice.

### W3. Printed groups were inferred from the scheme name

`summary()` already used `names(task$group)`. `print.matrixCorr_tidy()` kept an extra column only when `grepl(column, scheme)` was true. For `group_by = list(demographic = "gender")` the printed table showed the scheme name and omitted F and M. The data frame itself still contained `gender`.

Correction: `tidy()` stores `attr(out, "group_columns")` from the task metadata. Print and the estimate plot use that attribute.

### W4. Pair counts used 32-bit integer arithmetic

`as.integer(p * (p - 1L) / 2L)` overflows once `p * (p - 1)` exceeds `.Machine$integer.max` (around 46,340 variables). The count would become `NA`, `is.finite(NA)` is false, and a summary could attempt to expand a matrix that should have been treated as large. `p = 30000` still fits (`449,985,000`). The helper `.mc_offdiag_pairs()` now uses double precision. `p = 50000` returns `1,249,975,000` and is finite.

### W5. Sparse size was described as retained pairs

`Matrix::nnzero()` counts stored entries, including a stored diagonal. It is not the number of unique off-diagonal pairs. The overview now says "stored entries" for sparse matrices and edge lists, and "off-diagonal pairs" for a square dense matrix.

### W6. Small estimates printed as zero

`formatC(1.23e-7, format = "f", digits = 3)` is `"0.000"`. Display of a non-zero value with absolute value below `5e-4` now uses three significant digits (`"1.23e-07"`). The stored estimate is unchanged. Values such as `0.9996` still print as `1.000` at three decimal places.

### W7. Extraction errors became NULL

`estimate()` and `ci()` on a fit set caught every error. A genuine failure could be replaced by `$estimate`, by a tidy interval, or by the whole object. The catch now accepts only the documented messages "does not expose a matrixCorr estimate" and "No confidence intervals are available". Any other error is rethrown. The tidy fallback used by `ci()` likewise rethrows errors other than "does not expose a tidy matrixCorr representation".

### W8. Too-few-columns message named Bland–Altman

The validation text said the specification needed two columns "for ba" for every estimator. It now says "at least two measurement columns".

## 8. Suspected but unconfirmed issues

These were examined and are not recorded as defects.

- Undeclared numeric identifiers. `year` stays in the measurement set when it is not a design or grouping column. The fit then matches `pearson_corr()` on that set, including the undefined correlations of a constant year. The documentation states this rule.
- One-slot preparation cache. Grouped tasks usually miss it because execution is specification-major and the slot keeps only the previous key. That is a performance limit, and the statistical objects still matched.
- `max_rows` truncation. Results under the 2,000-pair tidy limit are stacked and then shortened. The limit is documented. It was not changed, because a pre-count that is wrong would hide rows.
- Replacing `fits$pearson` still aborts. Subsetting alignment is covered by the existing fit-set tests.

## 9. Statistical equivalence results

`scripts/workflow_equivalence.csv` records one direct call and one workflow call for every registered estimator. `identical()` was `TRUE` in each row. Classes matched. No tolerance was introduced.

The scenarios were complete numeric data, `n = 24` for the association and agreement calls, a six-subject repeated panel for `rmcorr`, a long method-by-time panel for `ba_rm`, and a three-column rating matrix for overall ICC with `model = "twoway_mixed"`, `type = "consistency"`, `unit = "single"`, `scope = "overall"`, and `ci = TRUE`.

Additional identities checked in tests:

- Bland–Altman with `vars = c("uav", "manual")` matches `ba(uav, manual)`, and the reversed order matches `ba(manual, uav)`. Bias changed sign.
- Pearson and repeated-measures correlation on a panel with positive pooled association and negative within-subject association stayed on their own native values (`0.973` and `-0.999` in that draw). The workflow did not substitute one for the other.
- Two Pearson specifications at confidence levels 0.90 and 0.95 matched the two native calls and kept both names in the summary.
- Pearson and CCC with preparation sharing on and off matched the native objects.

## 10. Grouping verification

A character vector is one joint scheme. A named list is several schemes. `character(0)` inside that list is an ungrouped scheme. The measurement correction in W1 is the grouping result that changed estimates. Arbitrary scheme names are covered by W3. Extracting one numeric time value from a multi-scheme fit is covered by W2.

## 11. Missing-data verification

No workflow-level complete-case filter was added. Shared preparation does not drop rows. Estimators still apply their own `na_method`. This review did not add a new missingness grid beyond the existing tests and the complete-data identities above.

## 12. Reproducibility verification

Task seeds are a function of the workflow seed and the task id, not of execution position. This review did not repeat the seed suite. The existing tests remain the evidence for seed restoration. Deterministic estimators compared here do not use the generator.

## 13. Reporting verification

`summary()` for two Pearson confidence levels shows `pearson_90` and `pearson_95`, with different intervals. Agreement stays in long form (bias, lower agreement limit, upper agreement limit). Overall ICC reporting still prints the selected coefficient and says the other ANOVA coefficients remain on the fitted object. Group columns in the printed tidy table come from task metadata.

## 14. Sparse-output verification

The reporting threshold now uses a double-precision off-diagonal count for dense square matrices and `nnzero()` labelled as stored entries for sparse matrices. A 30,000-column matrix was not materialised. The overflow case was checked as arithmetic: 50,000 variables give a finite pair count.

## 15. Cache verification

With sharing enabled and disabled, Pearson and CCC on the same three columns were identical to `pearson_corr()` and `ccc()`. The cache key includes the group id and the variable order. This review did not instrument cache-hit counters beyond that identity.

## 16. Computational benchmarks

Script: `scripts/benchmark_workflow.R`. Recorded run: `scripts/workflow_benchmark.csv`.

Workload: 5,000 rows, three variables, Pearson, CCC, and Bland–Altman, three repetitions, one matrixCorr thread, OpenBLAS pthread. Medians of elapsed seconds:

| Implementation | Median seconds |
|---|---:|
| Direct native calls | 0.119 |
| Workflow, sharing on | 0.131 |
| Workflow, sharing off | 0.021 |

The three native repetitions were 0.119, 0.273, and 0.016. That spread is larger than the gap between implementations, so the run does not support a speed-up claim. Sharing was not faster than private preparation. On a separate 24-row timing, sharing was the slowest of the three (0.084 s against 0.019 s private and 0.008 s native).

Excluded, and why:

- Spearman and Kendall at this size. An earlier profile put almost all of a six-estimator run inside Spearman.
- 100,000 by 10 and wide sparse matrices. They were not repeated in this review.
- A dplyr/purrr baseline. It was not rebuilt here. The native calls are the statistical reference. They return the same objects the workflow returns, so the comparison is not against a scalar-only baseline.

`object.size()` was not used as a peak-memory measure. Peak resident memory was not recorded.

## 17. Corrections implemented

1. Automatic measurements use the union of the specification's grouping columns.
2. `extract_fit()` treats missing group comparisons as non-matches.
3. Tidy printing and estimate plots use stored group-column names.
4. Pair counts use double precision.
5. Sparse overviews say "stored entries".
6. Non-zero values below `5e-4` in absolute value are not printed as `0.000`.
7. Unexpected `estimate()` and `ci()` errors propagate.
8. The two-column validation message no longer names Bland–Altman for every estimator.

`NEWS.md` and the `fit_methods()` details document the measurement rule.

## 18. Files modified

- `R/fit_methods.R`
- `R/fit_report.R`
- `man/fit_methods.Rd`
- `NEWS.md`
- `tests/testthat/test-workflow-verification.R`
- `scripts/benchmark_workflow.R`
- `scripts/workflow_equivalence.csv`
- `scripts/workflow_benchmark.csv`
- `WORKFLOW_VERIFICATION_REPORT.md`

Native C++ and the R Journal manuscript were not modified.

## 19. Regression tests added

`tests/testthat/test-workflow-verification.R`:

- one measurement set across overall, gender, and time, with the time stratum identical to the native call on that slice
- printed `gender` values when the scheme is named `demographic`
- formatting of `1.23e-7` and the 50,000-variable pair count
- Pearson and CCC identical with sharing on and off
- two Pearson confidence levels kept as separate specifications

Targeted reruns after the corrections: this file 25 expectations, `test-workflow-reporting.R` 67, `test-fit-methods.R` 95. No failures.

## 20. Remaining limitations

- A numeric column is a measurement until it is named in `design` or `group_by`.
- Preparation sharing is a one-slot cache. It does not reorder tasks and did not reduce time in the runs above.
- Sufficient statistics are not shared across Pearson, CCC, and Bland–Altman.
- Display rounding at three decimal places remains for ordinary magnitudes.
- `tidy(max_rows = ...)` shortens a table after the rows under the 2,000-pair guard have been built.
- High-dimensional and rank-correlation benchmarks were not repeated.

## 21. Final acceptance assessment

### Ready for release

Every registered estimator matched its native object exactly on the comparisons in section 9. The measurement-set bug, which could report a correlation that included a stratifying variable, is corrected and tested. Group extraction no longer builds an `NA` mask. Reporting uses task metadata for group columns.

`R CMD check --no-manual` of this corrected tree is Status OK. Tests, examples, and vignettes passed. The only notes are the pre-existing C++17 and installed-size notes.

The remaining items in section 20 are limitations of scope and of display, not known incorrect results. Preparation sharing is safe on the identities that were compared. It is not a demonstrated speed-up.
