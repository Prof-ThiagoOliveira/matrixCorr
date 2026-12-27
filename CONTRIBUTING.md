# Contributing to matrixCorr

Thank you for taking the time to contribute. Bug reports, feature requests,
documentation fixes, and pull requests are welcome.

## 1. Report a bug or request a feature

Open an issue at
<https://github.com/Prof-ThiagoOliveira/matrixCorr/issues/new/choose> and
choose a template.

* **Bug report** for an error or unexpected result. Please include a small
  reproducible example and the output of `sessionInfo()`.
* **Feature request** for an enhancement or a new estimator. Please cite the
  reference that defines the method.

Questions about using the package are welcome in
[Discussions](https://github.com/Prof-ThiagoOliveira/matrixCorr/discussions).

## 2. Set up your development environment

You need R 4.4.0 or later and a C++ compiler (Rtools on Windows, the Xcode
command line tools on macOS).

```r
# clone your fork, open R in its folder, then:
install.packages(c("devtools", "roxygen2", "testthat"))
devtools::install_deps(dependencies = TRUE)
devtools::load_all()   # compile and load the package
devtools::test()       # run the full test suite
```

After changing an exported C++ function, run `Rcpp::compileAttributes()`.
After changing a roxygen comment, run `devtools::document()`. Do not edit
`R/RcppExports.R`, `src/RcppExports.cpp`, `NAMESPACE`, or `man/` by hand.

`devtools::load_all()` can leave object files compiled without optimisation in
`src/`. Remove `src/*.o` and `src/*.so` before you install the package or time
it.

## 3. Pull request checklist

- [ ] `R CMD check` passes with 0 errors and 0 warnings. GitHub Actions also
      runs it on Linux, Windows, and macOS.
- [ ] New functions and arguments are documented, with runnable examples.
- [ ] Unit tests cover the new behaviour. A new estimator is checked against a
      published result, an independent implementation, or a direct formula.
- [ ] `NEWS.md` describes the changes that users will notice.
- [ ] `README.Rmd` is edited and knitted again if the README changes.

Please keep pull requests focused, and open an issue first for a large
redesign.

## 4. Code style

* Use base R in `R/` and Rcpp with RcppArmadillo in `src/`. Please discuss a
  new package dependency in an issue first.
* Follow the tidyverse style guide for naming and spacing.
* Leave no trailing whitespace, and keep new lines to 100 characters.
* Estimators share argument names, such as `na_method`, `ci`, `ci_method`,
  `conf_level`, `n_threads`, `output`, and `threshold`. Reuse them.

## 5. Errors, warnings, and messages

Every condition that a user can see goes through cli.

* Use `abort_bad_arg()` or a `check_*()` helper from `R/utils.R` for a problem
  with an argument, and `.mc_abort()` for any other error. Both report the
  function that the user called.
* Use `.mc_match_arg()` for an argument with fixed choices.
* Use `cli::cli_warn()` for warnings and `cli::cli_inform()` for messages. In
  a loop over method pairs, collect the warnings with `.mc_pair_warnings()`.
* Interpolate values, as in `"{.val {name}}"`. Do not paste them into the
  text, because cli evaluates braces.
* `Rcpp::stop()` is fine in C++. The R wrappers turn it into a cli error.

`tests/testthat/test-cli-conditions.R` fails when base `stop()`, `warning()`,
`message()`, or `match.arg()` is used in the package.

## 6. License

By contributing, you agree that your code will be released under the GPL
(>= 3) license of the package.

## Internal result infrastructure

`R/corr_output.R` owns output validation, construction, conversion, and
pair extraction. `R/corr_shared.R` orchestrates shared estimator output
and inference attachment. `R/corr_result_s3.R` owns representation
methods and summaries. `R/display_utils.R` owns presentation.
`R/accessors.R` owns accessors.

`.mc_robust_corr_pairwise_payload` shares only PB and Winsor payload
assembly, with statistical inference kept separate and pair and RNG
order unchanged. Specialised estimators and S4 Matrix support stay
distinct, as do summary inference and tidy inference.

Native coordinates are authoritative. Duplicate-named edges carry a
row-keyed `corr_pair_pos` map. Unambiguous legacy labels can still resolve
positions, and an old ambiguous edge list without that map fails clearly.
Original display labels are preserved; missing or blank labels are rendered
from positions. Sparse symmetric storage may contain either triangle. Thin edge
lists select native coordinates and avoid allocating the estimate matrix.
Denser edge lists reuse the existing dense path when that cost is preferable.
Stored inference payloads retain their representation.
`tidy()` asks `.mc_extract_pair_matrix` for each selected pair. That
reader uses the selected cell and, for a symmetric tidy result, the
opposite cell only when the selected cell is missing. Summary lookup
does not mirror. Neither path completes a dense payload matrix.
