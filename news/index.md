# Changelog

## adjustedCurves 0.12.1

Enhancements

- Added the `paired_boot` argument to
  [`adjusted_curve_diff()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_diff.md)
  and
  [`adjusted_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_diff.md).
  With `use_boot=TRUE` and the new default `paired_boot=TRUE`, the
  variances of the two curves and their covariance are now estimated
  from the paired bootstrap estimates, so the standard errors,
  confidence intervals and p-values no longer assume that the two curves
  are independent. This mainly affects methods in which both curves are
  estimated using the same model, such as `method="direct"`, where the
  previous intervals were conservative. `paired_boot=FALSE` gives the
  previous behavior. The bootstrap confidence intervals of
  [`plot_curve_diff()`](https://robindenz1.github.io/adjustedCurves/reference/plot_curve_diff.md)
  and
  [`plot_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/plot_curve_diff.md)
  change accordingly, as suggested by
  [@HUI950319](https://github.com/HUI950319)
  ([\#63](https://github.com/RobinDenz1/adjustedCurves/issues/63))
- Added the same `paired_boot` argument as described in the previous
  point to
  [`adjusted_rmst()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmst.md),
  [`adjusted_rmtl()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmtl.md),
  [`plot_rmst_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmst_curve.md)
  and
  [`plot_rmtl_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmtl_curve.md).
- Treatments with \> 2 categories are now supported for
  `method = "aiptw"` in both
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  and
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md).
  The underlying estimation in both cases is still performed using
  [`ate()`](https://rdrr.io/pkg/riskRegression/man/ate.html) from the
  `riskRegression` package.

Bug Fixes

- Fixed a bug in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  with `method="km"` and `conf_int=TRUE`, where the `se` column
  contained the standard error of the cumulative hazard returned by
  [`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html) instead
  of the standard error of the survival probability. The survival curves
  and their confidence intervals were not affected, but the confidence
  intervals and p-values of
  [`adjusted_curve_diff()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_diff.md),
  [`adjusted_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_diff.md),
  [`plot_curve_diff()`](https://robindenz1.github.io/adjustedCurves/reference/plot_curve_diff.md)
  and
  [`plot_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/plot_curve_diff.md),
  and the confidence intervals pooled over multiply imputed datasets,
  were based on a standard error that was too large by a factor of 1/S
  ([\#61](https://github.com/RobinDenz1/adjustedCurves/issues/61))
- Fixed the same bug in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  with `method="strat_nieto"` and `conf_int=TRUE`, where the `se` column
  contained the standard error of the log survival probability (equation
  7 of Nieto & Coresh 1996) instead of the standard error of the
  survival probability. As with `method="km"`, the survival curves and
  their confidence intervals were not affected, but the confidence
  intervals and p-values of
  [`adjusted_curve_diff()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_diff.md),
  [`adjusted_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_diff.md),
  [`plot_curve_diff()`](https://robindenz1.github.io/adjustedCurves/reference/plot_curve_diff.md)
  and
  [`plot_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/plot_curve_diff.md),
  and the confidence intervals pooled over multiply imputed datasets,
  were based on a standard error that was too large by a factor of 1/S
  ([\#66](https://github.com/RobinDenz1/adjustedCurves/issues/66))
- [`adjusted_surv_quantile()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_surv_quantile.md),
  [`adjusted_rmst()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmst.md)
  and
  [`adjusted_rmtl()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmtl.md)
  with `conf_int=TRUE`, as well as
  [`adjusted_curve_test()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_test.md),
  with multiply imputed data now pool the bootstrap standard errors
  using Rubins Rule, as described in their documentation and as already
  done in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  and
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md).
  Previously the standard errors were simply averaged over the imputed
  datasets, which ignored the between-imputation variance and made the
  confidence intervals too narrow.

## adjustedCurves 0.12.0

CRAN release: 2026-10-07

New features

- Added the `"iptw_cens"` method to the
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  function, which is a weighting based method that simultaneously allows
  adjustment for confounding via IPTW and adjustment for dependent
  censoring via IPCW.

Enhancements

- Added the `parallel_backend` argument to
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  and
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md)
  to allow usage of FORK based parallel backends on Linux and MacOS, as
  suggested by [@HUI950319](https://github.com/HUI950319)
- [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md)
  with `method="direct"` now directly supports Fine & Gray models fit
  using
  [`mets::cifregFG()`](http://kkholst.github.io/mets/reference/cifregFG.md)
  (or other models fit using
  [`mets::cifreg()`](http://kkholst.github.io/mets/reference/cifreg.md))
  in the `outcome_model` argument. The adjusted CIFs are then estimated
  using
  [`mets::survivalG()`](http://kkholst.github.io/mets/reference/survivalG.md),
  which also provides influence function based standard errors, so that
  confidence intervals can be obtained without bootstrapping, as
  suggested by [@HUI950319](https://github.com/HUI950319)
  ([\#59](https://github.com/RobinDenz1/adjustedCurves/issues/59))

Bug Fixes

- Fixed a small bug that occurred in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  with `method="iptw_km"`, when one or more rows of the supplied `data`
  contained an event exactly at time 0.
- Fixed a small bug where using the `times` argument in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  sometimes produced errors with `method="km"` when a value in `times`
  was beyond `surv = 0` for one or more groups.

Refactored

- No longer exports the underlying `surv_()` and `cif_()` functions, as
  they are not meant to be called outside
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  or
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md).

## adjustedCurves 0.11.4

CRAN release: 2026-02-05

Enhancements

- Numbers at risk and number of events are now included in the output of
  [`as_ggsurvplot_df()`](https://robindenz1.github.io/adjustedCurves/reference/as_ggsurvplot_df.md),
  even when `method = "km"` was used. Additionally, with multiple
  imputation, the correctly pooled values are now included, instead of
  nothing.
- Updated all `ggplot2` based functions, so that the weird messages
  about unused labels no longer appear with newer versions of `ggplot2`.

Bug Fixes

- Fixed a bug that occurred when using
  [`plot.adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/plot.adjustedsurv.md)
  with the `times` argument in case a dataset with multiple imputation
  was supplied.
- Fixed a bug in which the estimates of the cumulative incidence
  function were incorrectly extracted from the
  [`cuminc()`](https://rdrr.io/pkg/cmprsk/man/cuminc.html) function when
  using
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md)
  with `method="aalen_johansen"`. Essentially, the step functions were
  evaluated at the time before the actual step, so that any results
  obtained by using the previous versions were off by one time step.
  With many points in time the changes should be small, but with only a
  few events there might be substantial differences.
- Fixed a bug where survival estimates were returned if
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md)
  was used with non-competing risks data and `method="iptw_pseudo"`,
  `method="aiptw_pseudo"` or `method="direct_pseudo"`.

## adjustedCurves 0.11.3

CRAN release: 2025-07-13

New features

- Added the `extend_to_last` argument to `method="iptw_km"` in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md),
  which allows users to draw the IPTW survival curves up to the last
  observed point in time per group whether that time was censored or
  not. Unpublished simulation studies have shown that estimates beyond
  the last event time are very unstable, which is why in previous
  versions of this package (\<= 0.11.2), this argument did not exist,
  but was essentially set to `FALSE`. To get the same results as with
  old versions, set this argument to `FALSE`.

Refactor:

- Now uses README.Rmd instead of the regular README.md
- Removed the already deprecated `difference` and `ratio` argument from
  [`adjusted_rmst()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmst.md)
  and
  [`adjusted_rmtl()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmtl.md)

Bug Fixes

- The correct way to pool standard errors when using multiple imputation
  is now also used when using bootstrapping + multiple imputation
- Corrected a typo that lead to the `censoring_model` argument being
  ignored when using `method="aiptw"` in
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md).
- When using `risk_table=TRUE` with `risk_table_type="n_events"` or
  `risk_table_type="n_cens"`, events or censored observations at the
  same point in time were mistakenly excluded (a `<` was used internally
  instead of `<=`). This has been fixed, potentially leading to
  different results than earlier with discrete values of time.

## adjustedCurves 0.11.2

CRAN release: 2024-07-29

Bug Fixes

- Fixed a bug that resulted in additional arguments passed by the user
  through the three-dot (`...`) syntax not being correctly evaluated.
  For example, supplying `estimand="ATT"` to
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  with `method="iptw_km"` and a formula in the `treatment_model`
  argument would result in the `estimand` argument not being passed to
  [`weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html).
- Fixed issues that ocurred with
  [`plot.adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/plot.adjustedsurv.md)
  when the `adjustedsurv` object was created in a function or loop
- In previous versions the formula to pool standard errors when using
  multiple imputation was not implemented correctly. Fixed now, might
  lead to slightly different results when using multiply imputed data in
  the new and earlier versions. Many thanks to Dr. Jack M Wolf for
  finding and fixing this issue.

## adjustedCurves 0.11.1

CRAN release: 2024-04-10

Enhancements

- Re-factored internal code to vastly increase speed of bootstrapping
  related computations

New features

- Added risk table functionality for
  [`plot.adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/plot.adjustedsurv.md)
  (all arguments starting with `risk_table`)
- Allow estimation of difference and ratios in
  [`plot_rmst_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmst_curve.md)
  function
- Allow estimation of difference and ratios in
  [`plot_rmtl_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmtl_curve.md)
  function
- Allow estimation of difference and ratios in
  [`adjusted_surv_quantile()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_surv_quantile.md)
  function

Refactored

- Re-factored examples to only be executed if suggested packages are
  installed
- Renamed `adjsurv` and `adjcif` output objects of
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  and `adjsutedcif()` respectively to `adj`
- Put functionality of `difference` and `ratio` arguments into one
  `contrast` argument in
  [`adjusted_rmst()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmst.md),
  [`adjusted_rmtl()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmtl.md),
  [`adjusted_surv_quantile()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_surv_quantile.md),
  [`plot_rmst_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmst_curve.md)
  and
  [`plot_rmtl_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmtl_curve.md)
  functions
- Temporarily removed support for `tmle` in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  and
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md)
  due to `concrete` being removed from CRAN

Documentation

- Re-worked introduction vignette
- Added FAQ vignette
- Added Group Comparison vignette

## adjustedCurves 0.11.0

CRAN release: 2024-02-13

Enhancements

- Added arguments `iso_reg` and `force_bounds` to
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  and
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md)
  functions to allow applying correction techniques outside plotting as
  well
- Added better support for multiple imputation when `variable`,
  `ev_time` or `event` contain missings, includes the new
  `mi_extrapolation` argument in
  [`adjustedsurv()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedsurv.md)
  and
  [`adjustedcif()`](https://robindenz1.github.io/adjustedCurves/reference/adjustedcif.md)
- Added the `ratio` argument to
  [`adjusted_rmst()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmst.md)
  and
  [`adjusted_rmtl()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmtl.md)
  functions
- Added support for multiple `to` values in
  [`adjusted_rmst()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmst.md)
  and
  [`adjusted_rmtl()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmtl.md),
  which speeds up
  [`plot_rmst_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmst_curve.md)
  and
  [`plot_rmtl_curve()`](https://robindenz1.github.io/adjustedCurves/reference/plot_rmtl_curve.md)
  considerably

Bug Fixes

- There was a small bug in internal functions used to calculate
  integrals, which lead to slightly incorrect results whenever a
  survival curve reached 0 (or a CIF reached 1) and the “to” value was
  greater than the last observed time point. This may have impacted
  standard error estimates in
  [`adjusted_rmst()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmst.md),
  [`adjusted_rmtl()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_rmtl.md)
  and output of
  [`adjusted_curve_test()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_test.md)
  and functions that rely on those functions. This is fixed now, but may
  lead to slightly different estimates than in previous versions.

New Features

- Added the new methods `surv_tmle` and `cif_tmle`, based on the
  `concrete` package
- Added new instrumental variable based method `surv_iv_2SRIF`
- Added new methods `surv_prox_iptw`, `surv_prox_aiptw` based on code
  from Andrew Ying
- Added the
  [`adjusted_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/adjusted_curve_diff.md)
  function
- Added the
  [`plot_curve_ratio()`](https://robindenz1.github.io/adjustedCurves/reference/plot_curve_diff.md)
  function

Documentation

- Changed examples for the usage of `WeightIt` as suggested by Noah
  Greifer
- Added a new vignette with an overview of implemented features of each
  method
- Small changes to formulations

## adjustedCurves 0.10.1

CRAN release: 2023-04-20

- Fixed small issues in unit tests caused by changes in the `WeightIt`
  package
- Made some small documentation updates

## adjustedCurves 0.10.0

CRAN release: 2023-02-16

- Removed support for tmle, ostmle methods
- Changed citation information because manuscript was published
- Changed `print` method to be equal to `summary` method
- Fixed issues with unit-tests that require packages under “Suggests”
  only

## adjustedCurves 0.9.1

CRAN release: 2022-11-22

- Include CRAN in installation instructions
- Updated code and tests to run with updated versions of the mice and
  ggplot2 packages
- Updated documentation of package man page to include features not
  supported at the moment

## adjustedCurves 0.9.0

CRAN release: 2022-09-22

- This is the first release of this package
