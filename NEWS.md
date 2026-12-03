# dfResample 0.2.0

## Fixed

* Student t: values were drawn as `mean + sd * rt(df)`, whose standard
  deviation is `sd * sqrt(df / (df - 2))` (+29 % with df = 5). The scale is
  now chosen so that the sampled values keep the observed standard deviation.
* `campionamento_stratificato_semplice(proportional = TRUE)` stopped with an
  error.
* Proportional allocation reduced the largest group to fix rounding (e.g.
  11/7/12 instead of 10/7/13 for groups of 11, 7 and 14): now largest
  remainder method, at least one value per group.
* `campionamento_avanzato(method = "parametric")` was identical to
  `"moment"`: it is now a maximum-likelihood fit with `MASS::fitdistr()`
  (for the t, location, scale and degrees of freedom are estimated).
* `campionamento_avanzato()` accepted any value of `handle_small_groups`
  and ignored `"global"`.
* `campionamento_multivariato(n_per_group = 1)` failed.
* Missing values in a stratification variable produced rows of `NA`; they
  now form a group of their own.
* `diagnose_sampling_issues()` returned a spurious `.groups` column, gave
  warnings on groups with only `NA`, and did not set the class used by its
  `print()` and `summary()` methods.
* `visualizza_distribuzioni()` density plots failed to draw when a group had
  a single value.
* Non-ASCII characters in the R code; maintainer e-mail.

## New

* `campionamento_multivariato()` keeps correlations also for the Student t
  (multivariate t) and the uniform (Gaussian copula); new argument `df`.
* `campionamento_avanzato()`: argument `df`; `print()` method for the
  result with `return_fits = TRUE`.
* `visualizza_distribuzioni()`: argument `scales` for the facets.
* Full documentation of all arguments, runnable examples, unit tests.
* Hex logo.

## Changed

* Dependencies reduced: tidyr, purrr, fitdistrplus and moments are no longer
  needed; dplyr is only used by the vignette.
* Unused internal helpers removed (including one that installed packages).
