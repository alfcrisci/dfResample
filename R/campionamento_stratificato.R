#' Stratified Resampling with Custom Distributions
#'
#' For every group defined by the stratification variables, estimates the
#' parameters of a distribution from the observed values of `variable` and
#' draws `n_per_group` new values from it.
#'
#' @param data A data frame.
#' @param variable Name of the numeric variable to resample.
#' @param stratifications Character vector of column names defining the
#'   groups. Missing values form a group of their own.
#' @param distribution One of `"normal"`, `"t-student"`, `"uniform"`.
#'   Normal: mean and standard deviation of the group. Student t: same mean
#'   and standard deviation, with `params$df` degrees of freedom (default 5);
#'   the scale is set so that the sampled values keep the observed standard
#'   deviation. Uniform: between the group minimum and maximum.
#' @param params List of options: `df` (degrees of freedom of the t, default
#'   5), `min_sd` (standard deviation used when the group has zero variance,
#'   default 0.01).
#' @param n_per_group Number of values drawn per group (default 20).
#' @param seed Random seed (default `NULL`).
#' @param proportional If `TRUE` the total `n_per_group * number of groups`
#'   is shared among groups in proportion to their size (largest remainder
#'   method, at least one value per group).
#' @param min_group_size Minimum number of non-missing values needed to
#'   estimate the parameters of a group (default 2).
#' @param handle_small_groups What to do with smaller groups: `"skip"`
#'   (drop them), `"pool"` or `"global"` (use the parameters estimated on the
#'   whole variable).
#' @return A data frame with the resampled `variable` and the stratification
#'   columns, ordered by group; attribute `sampling_info` describes the call.
#' @examples
#' res <- campionamento_stratificato(mtcars, "mpg", c("cyl", "am"),
#'                                   distribution = "normal", n_per_group = 10,
#'                                   seed = 1)
#' head(res)
#' @export
campionamento_stratificato <- function(data,
                                       variable,
                                       stratifications,
                                       distribution = "normal",
                                       params = list(),
                                       n_per_group = 20,
                                       seed = NULL,
                                       proportional = FALSE,
                                       min_group_size = 2,
                                       handle_small_groups = "skip") {
  .validate_inputs(data, variable, stratifications, distribution, n_per_group)
  .check_choice(handle_small_groups, c("skip", "pool", "global"), "handle_small_groups")
  if (!is.null(seed)) set.seed(seed)
  df <- if (is.null(params$df)) 5 else params$df
  min_sd <- if (is.null(params$min_sd)) 0.01 else params$min_sd

  all_values <- data[[variable]][!is.na(data[[variable]])]
  global_par <- if (length(all_values) >= min_group_size)
    .moment_params(all_values, distribution, df, min_sd) else NULL

  gr <- .make_groups(data, stratifications)
  sizes <- .sizes_for_groups(gr, n_per_group, proportional)
  out <- vector("list", length(gr$rows))
  for (i in seq_along(gr$rows)) {
    x <- data[[variable]][gr$rows[[i]]]
    x <- x[!is.na(x)]
    par <- if (length(x) >= min_group_size) {
      .moment_params(x, distribution, df, min_sd)
    } else if (handle_small_groups != "skip") global_par else NULL
    if (is.null(par)) next
    res <- gr$keys[rep(i, sizes[i]), , drop = FALSE]
    res[[variable]] <- .draw(sizes[i], distribution, par)
    out[[i]] <- res[, c(variable, stratifications), drop = FALSE]
  }
  result <- do.call(rbind, out)
  if (is.null(result)) {
    warning("Nessun gruppo con abbastanza osservazioni.", call. = FALSE)
    result <- data[0, c(variable, stratifications), drop = FALSE]
  }
  rownames(result) <- NULL
  attr(result, "sampling_info") <- list(
    variable = variable, stratifications = stratifications,
    distribution = distribution, params = params, n_per_group = n_per_group,
    proportional = proportional, min_group_size = min_group_size,
    handle_small_groups = handle_small_groups, seed = seed,
    timestamp = Sys.time())
  result
}
