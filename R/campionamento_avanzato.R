#' Advanced Stratified Resampling with Multiple Options
#'
#' Resamples one or more numeric variables within each stratification group,
#' variable by variable, with three methods:
#' \describe{
#'   \item{`"moment"`}{parameters by the method of moments (mean and standard
#'     deviation; min and max for the uniform). For the Student t the degrees
#'     of freedom are `df` and the scale keeps the observed standard
#'     deviation.}
#'   \item{`"parametric"`}{maximum-likelihood fit with [MASS::fitdistr()]:
#'     normal (mean, sd), Student t (location, scale and degrees of
#'     freedom all estimated), uniform (min, max). If the fit fails the
#'     method of moments is used with a warning.}
#'   \item{`"bootstrap"`}{resampling of the observed values with
#'     replacement (`distribution` is ignored).}
#'   \item{`"bayes"`}{posterior predictive distribution under the Jeffreys
#'     prior, which includes the uncertainty on the parameters (wider in
#'     small groups). Normal: Student t with n - 1 degrees of freedom,
#'     location the group mean, scale `sd * sqrt(1 + 1/n)`. Student t:
#'     mean and standard deviation drawn from their normal-Jeffreys posterior,
#'     then a t with `df` degrees of freedom (approximation; see
#'     [campionamento_gerarchico()] with `engine = "stan"` for the exact
#'     model). Uniform: prior proportional to 1 / (max - min), closed-form
#'     posterior of the range. Needs at least 2 values per group.}
#'   \item{`"bayesian_bootstrap"`}{Bayesian bootstrap (Rubin 1981): observed
#'     values resampled with Dirichlet(1, ..., 1) weights.}
#' }
#'
#' @param data A data frame.
#' @param target_variables Names of the numeric variables to resample;
#'   default all numeric variables except the stratification ones.
#' @param stratifications Character vector of column names defining the groups.
#' @param distribution One of `"normal"`, `"t-student"`, `"uniform"`.
#' @param method One of `"moment"` (default), `"parametric"`, `"bootstrap"`,
#'   `"bayes"`, `"bayesian_bootstrap"`.
#' @param n_per_group Number of values drawn per group (default 20).
#' @param seed Random seed (default `NULL`).
#' @param return_fits If `TRUE` returns a list with the samples and the
#'   fitted parameters of every group and variable.
#' @param min_group_size Minimum number of non-missing values in a group
#'   (default 2).
#' @param handle_small_groups `"skip"` (values set to `NA`), `"pool"` or
#'   `"global"` (use all the values of the variable).
#' @param df Degrees of freedom of the Student t for method `"moment"`
#'   (default 5).
#' @return A data frame (or, with `return_fits = TRUE`, an object of class
#'   `dfResample_result`: list with `samples`, `fits`, `sampling_info`).
#' @examples
#' res <- campionamento_avanzato(mtcars, c("mpg", "hp"), "cyl",
#'                               distribution = "t-student",
#'                               method = "parametric", return_fits = TRUE,
#'                               seed = 1)
#' res$fits[["4"]]$mpg
#' # posterior predictive: wider spread in the small groups
#' b <- campionamento_avanzato(mtcars, "mpg", c("cyl", "am"), method = "bayes",
#'                             n_per_group = 500, seed = 1)
#' tapply(b$mpg, paste(b$cyl, b$am), sd)
#' @export
campionamento_avanzato <- function(data,
                                   target_variables = NULL,
                                   stratifications,
                                   distribution = "normal",
                                   method = "moment",
                                   n_per_group = 20,
                                   seed = NULL,
                                   return_fits = FALSE,
                                   min_group_size = 2,
                                   handle_small_groups = "skip",
                                   df = 5) {
  .validate_inputs(data, NULL, stratifications, distribution, n_per_group)
  .check_choice(method, c("parametric", "moment", "bootstrap", "bayes",
                         "bayesian_bootstrap"), "method")
  if (method == "bayes") min_group_size <- max(min_group_size, 2)
  .check_choice(handle_small_groups, c("skip", "pool", "global"), "handle_small_groups")
  if (!is.null(seed)) set.seed(seed)
  if (is.null(target_variables)) target_variables <- .numeric_vars(data, stratifications)
  for (v in target_variables) .validate_inputs(data, v)
  n <- as.integer(n_per_group)

  fit_fun <- function(x) {
    switch(method,
           moment = .moment_params(x, distribution, df),
           parametric = .mle_params(x, distribution, df),
           bayes = .bayes_params(x, distribution, df),
           NULL)
  }
  draw_fun <- function(x, par) {
    switch(method,
           bootstrap = x[sample.int(length(x), n, replace = TRUE)],
           bayesian_bootstrap = x[.bayes_boot_index(length(x), n)],
           bayes = .bayes_draw(n, par),
           .draw(n, distribution, par))
  }

  gr <- .make_groups(data, stratifications)
  result_list <- vector("list", length(gr$rows))
  fits_list <- list()
  heavy <- character(0)
  for (i in seq_along(gr$rows)) {
    group_id <- paste(unlist(gr$keys[i, ]), collapse = "_")
    samples <- as.data.frame(matrix(NA_real_, n, length(target_variables),
                                    dimnames = list(NULL, target_variables)))
    group_fits <- list()
    for (var in target_variables) {
      x <- data[[var]][gr$rows[[i]]]
      x <- x[!is.na(x)]
      if (length(x) < min_group_size) {
        if (handle_small_groups == "skip") next
        x <- data[[var]][!is.na(data[[var]])]
        if (length(x) < min_group_size) next
      }
      par <- fit_fun(x)
      if (method == "bayes" && distribution != "uniform" && length(x) <= 3) {
        heavy <- c(heavy, paste0(group_id, ":", var))
      }
      samples[[var]] <- draw_fun(x, par)
      group_fits[[var]] <- par
    }
    result_list[[i]] <- cbind(samples, gr$keys[rep(i, n), , drop = FALSE])
    if (return_fits && length(group_fits)) fits_list[[group_id]] <- group_fits
  }
  if (length(heavy)) {
    warning("Gruppi con 2-3 valori (", paste(heavy, collapse = ", "), "): la predittiva ",
            "a posteriori ha varianza infinita (t con 1-2 gradi di liberta'). ",
            "Valuta campionamento_gerarchico() per prendere informazione dagli altri gruppi.",
            call. = FALSE)
  }
  result <- do.call(rbind, result_list)
  rownames(result) <- NULL
  info <- list(target_variables = target_variables, stratifications = stratifications,
               distribution = distribution, method = method, n_per_group = n_per_group,
               min_group_size = min_group_size, handle_small_groups = handle_small_groups,
               df = df, seed = seed, timestamp = Sys.time())
  if (return_fits) {
    return(structure(list(samples = result, fits = fits_list, sampling_info = info),
                     class = "dfResample_result"))
  }
  attr(result, "sampling_info") <- info
  result
}

#' @export
print.dfResample_result <- function(x, ...) {
  i <- x$sampling_info
  cat("dfResample: ", nrow(x$samples), " valori ricampionati (metodo ", i$method,
      ", distribuzione ", i$distribution, ")\n", sep = "")
  cat("Gruppi:", length(x$fits), " - Variabili:", paste(i$target_variables, collapse = ", "), "\n")
  print(utils::head(x$samples))
  invisible(x)
}
