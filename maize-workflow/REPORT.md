# Unified workflow technical report

## Maize height at two scales

The analysis reproduces the manuscript's 804 exact-date pairs from 127 plots
in 2018. It applies the same eight specifications to 622 pairs from 144 plots
in 2019. The deposited trial identifies plots by year, uses two planting
cohorts and two replicate blocks within each cohort, and crosses three target
densities with hybrids. The raw-data runner checks the plot and design keys
and writes a reason for each excluded plot-date. The [trial article](https://doi.org/10.1002/pld3.230)
and [data deposit](https://doi.org/10.13020/j01t-wq81) describe the design and
measurement protocols.

| 2018 result | Estimate |
| --- | --- |
| Pooled Pearson / Spearman | 0.977 / 0.893 |
| Within-plot correlation by planting cohort | 0.984 / 0.991 |
| Visit × planting Pearson | 0.183 to 0.568 |
| Visit × planting CCC | 0.026 to 0.419 |
| Typical-visit repeated CCC by planting cohort | 0.151 / 0.151 |
| Typical-visit absolute-agreement ICC by planting cohort | 0.086 / 0.118 |
| Manual minus UAV bias by planting cohort | 23.6 / 16.9 cm |
| Manual minus UAV limits by planting cohort | −21.4 to 68.6 / −15.5 to 49.2 cm |

High pooled and within-plot association were compatible with low typical-visit
concordance and wide limits of agreement. The visit profiles address
discrimination among plots during development, while the repeated agreement
model addresses the discrepancy expected for an individual plot-date pair.
The sample report distinguishes 373 early-planting paired observations from
the 746 long readings used by the joint repeated CCC and ICC models. The
repeat year retained a strong pooled Pearson coefficient (0.987) and showed
manual-minus-UAV biases of −38.0 and −31.8 cm under its observed schedule.

The associations and visit-specific CCC are descriptive. Repeated model
intervals are pointwise and conditional on the specified covariance models.
The field-design sensitivity table reports the differences within observed
planting, block, density and visit cells. In 2018 those cells held 5 to 12
pairs, with mean manual-minus-UAV differences from 2.4 to 44.0 cm. Grouping
leaves the original measurements and target difference intact. The field
layout, common flight effects, genotype and residual time dependence limit
inference beyond the trial. Different date schedules also limit comparisons
of typical-visit summaries between years.

## Workflow changes

The common tidy table now records sample counts, policy, layout, statistical
scale and available native model settings. The diagnostic summary gives
task status with count ranges when analytical samples differ among its
estimates. It distinguishes an undefined coefficient or an empty threshold
result from estimator failure. The fitset keeps the native objects. Its
comparative plots show domain and scale in facets and can display bias and
both limits of agreement by group, with the interval for each estimand.

## Comparison design

The conventional route uses base R for Pearson, Spearman and the within-plot
coefficient, metrica for ordinary Lin CCC, and lme4 for mixed models on the
same plot-date cohort. The standalone route calls the matrixCorr estimators
directly and assembles the reports. The unified route declares the protocol
once and uses the fitset accessors. All routes accept the next year's aligned
table through the same input interface. Raw input preparation includes the
year-specific eligibility rules.

| Route | Code lines | Data operation sites | Extraction adapters | Code edits for 2019 |
| --- | ---: | ---: | ---: | ---: |
| Conventional | 125 | 59 | 3 | 0 |
| Standalone | 120 | 63 | 4 | 0 |
| Unified | 78 | 27 | 0 | 0 |

Counts include the raw preparation, helpers and plot code for each route.
Data operation sites include indexing, splitting, joining, reshaping and
report assembly. The standalone and unified estimates and interval bounds
were checked for equality in both years. The all-route timing uses the
descriptive rows that agree numerically and have matching interval settings.
The full protocol timing compares the two matrixCorr routes.

The standalone and unified numerical differences were zero in both years.
Across the descriptive rows, the largest conventional difference was
1.21 × 10⁻¹³. The largest conventional repeated CCC and ICC
differences were 0.00231 and 0.00104, respectively, under independently
fitted variance components. The models used the same fixed and random
effects. The conventional route reports only points for these joint REML
models. For Bland–Altman, the conventional maximum-likelihood difference
model agreed within 0.000001 cm in 2018. Both packages reached the plot
variance boundary in 2019. The conventional ML scale and the native
constrained scale with a residual degrees-of-freedom correction yielded
limits up to 0.0804 cm apart. All these repeated results are outside the
all-route benchmark. [metrica CCC](https://adriancorrendo.github.io/metrica/reference/CCC.html)
and [lme4 mixed models](https://lme4.github.io/lme4/reference/lmer.html).

## Execution time and memory

These measurements use 15 iterations of the installed build on one logical
core of an Intel Core i7-10510U, with one BLAS and one OpenMP thread. Timings
include computation and assembly of the comparison table. R allocations do
not capture all native allocations.

| Workload | Route | Median ms | R allocation MB |
| --- | --- | ---: | ---: |
| Matched descriptive protocol | Conventional | 32.9 | 0.78 |
| Matched descriptive protocol | Standalone | 38.7 | 1.03 |
| Matched descriptive protocol | Unified | 117.7 | 2.37 |
| Full maize protocol | Standalone | 237.3 | 4.55 |
| Full maize protocol | Unified | 343.0 | 7.57 |

The unified workflow uses 35% fewer code lines than the direct matrixCorr
route and 38% fewer than the conventional route. It took longer and allocated
more R memory on these workloads. Its richer reporting provides sample,
design and model information through the common interface.

| Shared preparation workload, fit only | Unshared ms / MB | Shared ms / MB |
| --- | ---: | ---: |
| Full 2018 maize protocol | 219.9 / 5.72 | 228.7 / 5.72 |
| 12 groups, 16 measures, 12,000 rows and four estimators | 68.9 / 20.78 | 77.5 / 20.82 |

Sharing gave identical fitsets and tidy tables. These runs showed no
allocation savings or speedup from the preparation option.

Fresh-process peak RSS was 271.5 MiB for the loaded baseline, 271.6 MiB for
the conventional descriptive route, 272.8 MiB for standalone and 272.9 MiB
for unified. The grouped preparation peaks were 287.2 MiB unshared and
287.6 MiB shared. These whole-process measurements include the R runtime,
the dependencies and input data. They are single-run observations and are
less informative about workflow allocation than the R profiling results.

## Verification

`R CMD build` and the full `R CMD check` completed on Linux with R 4.6.1,
including the examples, rebuilt vignettes and PDF manual. Package check
reported `Status: OK`. The installed test suite recorded 7,538 passes,
zero failures, zero warnings and three skips. Two existing tests are skipped
under CRAN checks. The remaining existing test needs a platform-specific
false-positive candidate. The local suite also ran outside CRAN mode.
The check could not reach the CRAN index, and verified the installed
dependencies locally. No package warning or note was recorded.
