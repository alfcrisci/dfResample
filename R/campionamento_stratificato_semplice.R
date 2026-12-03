#' Simple Stratified Bootstrap Resampling
#'
#' A simplified version of stratified resampling that performs bootstrap
#' resampling within each stratification group. This function is easier to use
#' than \code{\link{campionamento_stratificato}} for basic bootstrap applications.
#'
#' @param data A data frame containing the data to resample.
#' @param variables The name(s) of the numeric variable(s) to resample.
#'   Can be a single string or a character vector. Default is all numeric
#'   variables excluding stratification variables.
#' @param stratifications A character vector of column names to use for stratification.
#' @param n_per_group Number of samples to generate per stratification group.
#'   Default is 20.
#' @param seed Random seed for reproducibility. Default is NULL.
#' @param replace Logical indicating whether to sample with replacement.
#'   Default is TRUE (bootstrap sampling).
#' @param ignore_small_groups Logical indicating whether to ignore groups with
#'   insufficient data (TRUE) or stop with an error (FALSE). Default is TRUE.
#' @param min_group_size Minimum number of observations required in a group
#'   to perform resampling. Default is 2.
#' @param proportional Logical indicating whether to use proportional sampling:
#'   the total `n_per_group * number of groups` is shared among groups in
#'   proportion to their size (largest remainder method). Default is FALSE.
#' @param bayesian If `TRUE`, Bayesian bootstrap (Rubin 1981): for every
#'   group one vector of Dirichlet(1, ..., 1) weights is drawn and rows are
#'   sampled with those probabilities. Implies sampling with replacement.
#'
#' @return A data frame with the resampled values, stratified by the specified
#'   variables. The result contains the stratification columns and the resampled
#'   variable(s).
#'
#' @examples
#' data(mtcars)
#' # Simple stratified bootstrap of mpg
#' result <- campionamento_stratificato_semplice(
#'   data = mtcars,
#'   variables = "mpg",
#'   stratifications = c("cyl", "gear"),
#'   n_per_group = 10,
#'   seed = 123
#' )
#'
#' # Bootstrap multiple variables
#' result2 <- campionamento_stratificato_semplice(
#'   data = mtcars,
#'   variables = c("mpg", "hp", "wt"),
#'   stratifications = "cyl",
#'   n_per_group = 15,
#'   seed = 456
#' )
#'
#' @export
campionamento_stratificato_semplice <- function(data,
                                                variables = NULL,
                                                stratifications,
                                                n_per_group = 20,
                                                seed = NULL,
                                                replace = TRUE,
                                                ignore_small_groups = TRUE,
                                                min_group_size = 2,
                                                proportional = FALSE,
                                                bayesian = FALSE) {
  .validate_inputs(data, stratifications = stratifications, n_per_group = n_per_group)
  if (!is.null(seed)) set.seed(seed)
  if (is.null(variables)) variables <- .numeric_vars(data, stratifications)
  if (length(variables) == 0) stop("Nessuna variabile numerica specificata o trovata.", call. = FALSE)
  for (var in variables) {
    if (!var %in% names(data)) stop("Variabile ", var, " non trovata nel data frame.", call. = FALSE)
    if (!is.numeric(data[[var]])) stop("La variabile ", var, " deve essere numerica.", call. = FALSE)
  }

  gr <- .make_groups(data, stratifications)
  sizes <- .sizes_for_groups(gr, n_per_group, proportional)
  out <- vector("list", length(gr$rows))
  for (i in seq_along(gr$rows)) {
    rows <- gr$rows[[i]]
    if (length(rows) < min_group_size) {
      msg <- paste0("Gruppo ", paste(unlist(gr$keys[i, ]), collapse = "/"), " con solo ",
                    length(rows), " osservazioni (minimo richiesto: ", min_group_size, ")")
      if (ignore_small_groups) { warning(msg, ". Saltato.", call. = FALSE); next }
      stop(msg, ".", call. = FALSE)
    }
    if (!replace && !bayesian && sizes[i] > length(rows)) {
      stop("Senza reinserimento non si possono estrarre ", sizes[i], " righe da un gruppo di ",
           length(rows), ".", call. = FALSE)
    }
    idx <- if (bayesian) rows[.bayes_boot_index(length(rows), sizes[i])] else
      rows[sample.int(length(rows), sizes[i], replace = replace)]
    out[[i]] <- cbind(gr$keys[rep(i, sizes[i]), , drop = FALSE],
                      data[idx, variables, drop = FALSE])
  }
  data_boot <- do.call(rbind, out)
  if (is.null(data_boot)) {
    warning("Nessun gruppo aveva abbastanza osservazioni. Restituito data frame vuoto.", call. = FALSE)
    data_boot <- data[0, c(stratifications, variables), drop = FALSE]
  }
  rownames(data_boot) <- NULL
  attr(data_boot, "sampling_info") <- list(
    variables = variables, stratifications = stratifications,
    method = if (bayesian) "bayesian bootstrap" else "bootstrap",
    n_per_group = n_per_group, replace = replace,
    ignore_small_groups = ignore_small_groups, min_group_size = min_group_size,
    proportional = proportional, seed = seed, timestamp = Sys.time())
  data_boot
}

#' Stratified Bootstrap Resampling (Alias)
#'
#' Alias for \code{\link{campionamento_stratificato_semplice}} for backward
#' compatibility. Performs simple stratified bootstrap resampling.
#'
#' @inheritParams campionamento_stratificato_semplice
#' @param var_boot The name(s) of the numeric variable(s) to resample.
#'   Default is all numeric variables.
#' @param var_strat A character vector of column names to use for stratification.
#' @param n_group Number of samples to generate per stratification group.
#'   Default is 18.
#' @param replacing_data Logical indicating whether to sample with replacement.
#'   Default is TRUE.
#'
#' @return A data frame with the resampled values.
#'
#' @examples
#' data(mtcars)
#' result <- bootstrap_stratificato(
#'   data = mtcars,
#'   var_boot = "mpg",
#'   var_strat = c("cyl", "gear"),
#'   n_group = 10
#' )
#'
#' @export
bootstrap_stratificato <- function(data,
                                   var_boot = NULL,
                                   var_strat,
                                   n_group = 18,
                                   replacing_data = TRUE) {

  result <- campionamento_stratificato_semplice(
    data = data,
    variables = var_boot,
    stratifications = var_strat,
    n_per_group = n_group,
    replace = replacing_data,
    seed = NULL,
    ignore_small_groups = TRUE,
    min_group_size = 1,
    proportional = FALSE
  )

  return(result)
}
