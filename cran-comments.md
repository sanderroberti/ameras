## R CMD check results

0 errors ✔ | 0 warnings ✔ | 0 notes ✔

## Reverse dependencies

The [CRAN package page](https://CRAN.R-project.org/package=ameras) lists no
reverse dependencies as of 2026-12-18.


## Submission notes

This major update to CRAN version 0.5.2 makes previously deprecated
interfaces defunct, retaining explicit migration errors. In addition, it
introduces the following new, intentional breaking changes:

* For Gaussian fits, specifying `model="EXP"` or `model="LINEXP"` now
  raises an error, while explicitly specifying `model="ERR"` generates a
  warning. `model` should now be omitted from `dose()` for Gaussian fits.
* `confint()` returns interval bounds instead of an amended fit. Existing
  `fit <- confint(fit, ...)` workflows should use `fit <- add_confint(fit, ...)`.
  The `force`, `print`, and `digits` arguments have been removed.
* `coef(fit)` returns a named numeric vector for a single fitted method,
  instead of a one-column data frame.
* `summary(fit)$summary_table` is now `summary(fit)$coefficients`.
  The `summary_table()` accessor is removed; use `coef(summary(fit))`.
* The redundant `CI.computed` component is removed from new fits and summaries.
  The proportional hazards BMA component `prophaz_timepoints` is renamed to
  `prophaz.timepoints`.
* The example dataset `data` is renamed to `ameras_simulated`.
* User-supplied transformations must be componentwise and strictly monotone;
  coupled transformations are rejected.

Full details of the breaking changes, migration guidance, and numerical fixes
are provided in `NEWS.md`.
