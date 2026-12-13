# Maize height workflow reproduction

The scripts reproduce the 2018 manuscript cohort and apply the same
measurement protocol to the 2019 sensitivity cohort. Data come from the
Tirado, Hirsch and Springer
[CC0 deposit](https://doi.org/10.13020/j01t-wq81) and experimental design
described in the [study](https://doi.org/10.1002/pld3.230).

Run from the repository root. Install this checkout and the analysis
dependencies `metrica`, `lme4`, `bench`, and `RhpcBLASctl`. The scripts
take the directory containing `HandHeight_*.csv`, `UAVHeight_*.csv`, and
`PlotInfo_*.csv` for both years. The original manuscript companion already
contains those six files under `Revised paper/scripts/maize/maize`.

```sh
mkdir -p /tmp/matrixcorr-maize-library
R CMD INSTALL --preclean --library=/tmp/matrixcorr-maize-library .
R_LIBS=/tmp/matrixcorr-maize-library OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript maize-workflow/run.R /path/to/deposited/csvs /tmp/maize-workflow-results 15
```

Use `-` for the input directory to start from the compressed matched cohorts
shipped with the vignette. Use `0` iterations to run the analysis, reference
checks and figures without timing. With raw inputs, the runner verifies that
preparation reproduces both prepared cohorts and saves the exclusion audit.
Its outputs include all three estimate tables, coefficient and agreement
figures, design and sample summaries, and comparison tables.

The descriptive benchmark measures the common grouped report from stats,
metrica, and matrixCorr under matching settings. The full comparison between
the two matrixCorr routes also fits the repeated models and returns their
intervals. It verifies equality before timing. The conventional repeated
fits give estimates for the same scientific questions through explicit
mixed models and variance-component extraction. Their intervals and the
small repeated CCC and ICC differences are outside the matched benchmark.
Group membership, data layout, and common outputs are part of the timed
work. Reading data from disk and rendering figures are outside the elapsed
and allocation timings.

The code counts include raw-data preparation, report plotting and every
required route helper. The code counted for each route is enumerated in
`measure_code()`. The common runner handles file I/O, numerical checks and
benchmark setup for all routes. It does not contribute estimator-specific
analysis steps.

To collect optional process peak RSS in KiB on Linux, run each route in a
fresh single-threaded process. The baseline loads the same packages and data
without fitting.

```sh
for route in baseline conventional standalone unified unshared shared; do
  R_LIBS=/tmp/matrixcorr-maize-library OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /usr/bin/time -f "$route %M" Rscript maize-workflow/peak.R "$route"
done
```

See [the technical report](REPORT.md) for the measured results and
interpretation.
