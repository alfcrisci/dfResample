# dfResample <img src="man/figures/logo.png" align="right" height="139" alt="dfResample logo" />

Stratified resampling for data frames in R: for every group defined by one
or more stratification variables, new values are drawn from a normal,
Student t or uniform distribution (parameters by moments, maximum
likelihood or Bayesian posterior predictive), by bootstrap or Bayesian
bootstrap of the observed rows, or from a hierarchical model that pools
information across groups. Multivariate sampling can
keep the correlation between variables.

## Installation

```r
# install.packages("remotes")
remotes::install_github("alfcrisci/dfResample", build_vignettes = TRUE)
```

## Functions

| function | what it does |
|---|---|
| `campionamento_stratificato()` | one variable, normal / t / uniform by group; proportional allocation; small-group handling |
| `campionamento_multivariato()` | all numeric variables, keeping correlations (multivariate normal, multivariate t, Gaussian copula for the uniform) |
| `campionamento_avanzato()` | several variables, method of moments, maximum likelihood (`MASS::fitdistr`) or bootstrap; returns the fitted parameters |
| `campionamento_stratificato_semplice()`, `bootstrap_stratificato()` | stratified bootstrap of rows |
| `campionamento_gerarchico()` | hierarchical Bayesian resampling: partial pooling across groups, empirical Bayes (fast) or Stan |
| `diagnose_sampling_issues()` | groups too small, with zero variance or only missing values |
| `visualizza_distribuzioni()` | original vs resampled distributions by group (density, histogram, boxplot) |

## Example

```r
library(dfResample)
diagnose_sampling_issues(mtcars, "mpg", c("cyl", "am"))
res <- campionamento_stratificato(mtcars, "mpg", c("cyl", "am"),
                                  distribution = "t-student",
                                  n_per_group = 50, seed = 1)
visualizza_distribuzioni(mtcars, res, "mpg", scales = "free_y")

mv <- campionamento_multivariato(mtcars[, c("mpg", "hp", "wt", "am")], "am",
                                 n_per_group = 100, seed = 1)
```

## Bayesian resampling

```r
# posterior predictive (Jeffreys prior): wider spread in small groups
campionamento_avanzato(mtcars, "mpg", c("cyl", "am"), method = "bayes")
# Bayesian bootstrap
campionamento_stratificato_semplice(mtcars, "mpg", "cyl", bayesian = TRUE)
# hierarchical model: small groups borrow strength from the others
campionamento_gerarchico(mtcars, "mpg", c("cyl", "am"))                 # empirical Bayes
campionamento_gerarchico(mtcars, "mpg", c("cyl", "am"), engine = "stan") # needs cmdstanr or rstan
```

See `vignette("bayesiano", package = "dfResample")` and, for an applied
example on real data (ozone in New York, `airquality`: exceedance
probabilities by month and hot days, synthetic data that keep the
ozone-temperature-wind relations), `vignette("esempio-airquality", package = "dfResample")`.

## Authors

Alfonso Crisci (CNR-IBE), Stefania Truschi.
