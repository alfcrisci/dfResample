#' Utility Functions for dfResample Package
#'
#' Internal utility functions used by the main resampling functions.
#'
#' @name dfResample_utilities
#' @keywords internal
NULL

# ---- input checks -------------------------------------------------------------

.validate_inputs <- function(data, variable = NULL, stratifications = NULL,
                             distribution = NULL, n_per_group = NULL) {
  if (!is.data.frame(data)) stop("Il parametro 'data' deve essere un data frame.", call. = FALSE)
  if (nrow(data) == 0) stop("Il data frame non contiene righe.", call. = FALSE)
  if (!is.null(variable)) {
    if (!is.character(variable) || length(variable) != 1) {
      stop("Il parametro 'variable' deve essere una stringa singola.", call. = FALSE)
    }
    if (!variable %in% names(data)) stop("Variabile ", variable, " non trovata nel data frame.", call. = FALSE)
    if (!is.numeric(data[[variable]])) stop("La variabile ", variable, " deve essere numerica.", call. = FALSE)
  }
  if (!is.null(stratifications)) .check_strata(data, stratifications)
  if (!is.null(distribution)) .check_choice(distribution, .distributions, "distribution")
  if (!is.null(n_per_group)) .check_n(n_per_group)
  invisible(TRUE)
}

.distributions <- c("normal", "t-student", "uniform")

.check_strata <- function(data, stratifications) {
  if (!is.character(stratifications) || !length(stratifications)) {
    stop("Il parametro 'stratifications' deve essere un vettore di stringhe.", call. = FALSE)
  }
  miss <- setdiff(stratifications, names(data))
  if (length(miss)) {
    stop("Variabile di stratificazione non trovata: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

.check_choice <- function(x, choices, name) {
  if (length(x) != 1 || !x %in% choices) {
    stop("'", name, "' deve essere uno tra: ", paste(choices, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

.check_n <- function(n) {
  if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || n < 1 || n != round(n)) {
    stop("'n_per_group' deve essere un intero positivo.", call. = FALSE)
  }
  invisible(TRUE)
}

.numeric_vars <- function(data, exclude) {
  v <- setdiff(names(data), exclude)
  v[vapply(data[v], is.numeric, logical(1))]
}

# ---- grouping ---------------------------------------------------------------

# Groups of rows defined by the stratification variables. Missing values in a
# stratification variable form their own group (instead of silently dropping
# rows or producing rows of NA). Groups are ordered as dplyr::arrange() would.
.make_groups <- function(data, stratifications) {
  key_cols <- lapply(data[stratifications], function(x) {
    k <- as.character(x); k[is.na(x)] <- "\001NA"; k
  })
  key <- do.call(paste, c(key_cols, sep = "\r"))
  first <- !duplicated(key)
  keys <- data[first, stratifications, drop = FALSE]
  ord <- do.call(order, c(unname(as.list(keys)), list(na.last = TRUE)))
  keys <- keys[ord, , drop = FALSE]
  rownames(keys) <- NULL
  rows <- split(seq_len(nrow(data)), factor(key, levels = key[first][ord]))
  list(keys = keys, rows = unname(rows))
}

# readable label of group i (factor labels, not codes; NA as "NA")
.group_label <- function(keys, i, sep = "_") {
  paste(vapply(keys[i, , drop = FALSE], function(z) {
    if (is.na(z)) "NA" else as.character(z)
  }, ""), collapse = sep)
}

# Proportional allocation of `total` samples among groups of size `sizes`
# (largest remainder method, at least one sample per group when possible).
.alloc_proportional <- function(sizes, total) {
  if (!length(sizes)) return(integer(0))
  q <- sizes / sum(sizes) * total
  n <- floor(q)
  if (total >= length(sizes)) n <- pmax(n, 1)
  diff <- total - sum(n)
  if (diff > 0) {
    o <- order(q - floor(q), decreasing = TRUE)
    n[o[seq_len(diff)]] <- n[o[seq_len(diff)]] + 1
  } else if (diff < 0) {
    o <- order(q - n)               # most over-allocated first
    for (i in o) {
      if (diff == 0) break
      if (n[i] > 1) { n[i] <- n[i] - 1; diff <- diff + 1 }
    }
  }
  as.integer(n)
}

.sizes_for_groups <- function(gr, n_per_group, proportional) {
  if (!proportional) return(rep(as.integer(n_per_group), length(gr$rows)))
  .alloc_proportional(lengths(gr$rows), n_per_group * length(gr$rows))
}

# ---- drawing from distributions ---------------------------------------------------

# Parameters by the method of moments. For the Student t the scale is chosen
# so that the sampled values have the observed standard deviation
# (Var[t_df] = df / (df - 2)).
.moment_params <- function(x, distribution, df = 5, min_sd = 0.01) {
  m <- mean(x); s <- stats::sd(x)
  if (is.na(s) || s == 0) s <- min_sd
  switch(distribution,
         normal = list(mean = m, sd = s),
         "t-student" = {
           scale <- if (df > 2) s * sqrt((df - 2) / df) else s
           list(mean = m, sd = s, df = df, scale = scale)
         },
         uniform = {
           lo <- min(x); hi <- max(x)
           if (lo == hi) { lo <- lo - s; hi <- hi + s }
           list(min = lo, max = hi)
         })
}

# Maximum-likelihood parameters (MASS::fitdistr); falls back to moments.
.mle_params <- function(x, distribution, df = 5, min_sd = 0.01) {
  if (distribution == "uniform") return(.moment_params(x, "uniform", min_sd = min_sd))
  if (length(unique(x)) < 3) return(.moment_params(x, distribution, df, min_sd))
  fit <- tryCatch(suppressWarnings(
    if (distribution == "normal") MASS::fitdistr(x, "normal") else MASS::fitdistr(x, "t")
  ), error = function(e) NULL)
  if (is.null(fit)) {
    warning("Stima di massima verosimiglianza non riuscita: uso il metodo dei momenti.",
            call. = FALSE)
    return(.moment_params(x, distribution, df, min_sd))
  }
  e <- fit$estimate
  if (distribution == "normal") {
    list(mean = unname(e["mean"]), sd = unname(e["sd"]))
  } else {
    list(mean = unname(e["m"]), scale = unname(e["s"]), df = unname(e["df"]),
         sd = if (e["df"] > 2) unname(e["s"] * sqrt(e["df"] / (e["df"] - 2))) else NA_real_)
  }
}

.draw <- function(n, distribution, p) {
  switch(distribution,
         normal = stats::rnorm(n, p$mean, p$sd),
         "t-student" = p$mean + p$scale * stats::rt(n, df = p$df),
         uniform = stats::runif(n, p$min, p$max))
}
