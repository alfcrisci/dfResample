#' Multivariate Stratified Resampling
#'
#' Resamples all the numeric variables of `data` within each stratification
#' group, optionally keeping the correlation between them.
#'
#' With `preserve_correlation = TRUE` the values are drawn jointly:
#' \itemize{
#'   \item `"normal"`: multivariate normal with the group mean vector and
#'     covariance matrix;
#'   \item `"t-student"`: multivariate t with `df` degrees of freedom, scaled
#'     to have the group covariance matrix;
#'   \item `"uniform"`: Gaussian copula with the group correlation matrix,
#'     each margin uniform between the group minimum and maximum.
#' }
#' Groups with fewer complete rows than `min_group_size` (or than the number
#' of variables + 1, needed for a covariance matrix) are sampled variable by
#' variable.
#'
#' @param data A data frame.
#' @param stratifications Character vector of column names defining the groups.
#' @param distribution One of `"normal"`, `"t-student"`, `"uniform"`.
#' @param n_per_group Number of rows drawn per group (default 20).
#' @param preserve_correlation Logical, keep the correlation between the
#'   numeric variables (default `TRUE`).
#' @param seed Random seed (default `NULL`).
#' @param min_group_size Minimum number of non-missing values needed to
#'   sample a variable in a group (default 2); otherwise `NA`.
#' @param df Degrees of freedom of the Student t (default 5).
#' @param bayes If `TRUE` (normal distribution with `preserve_correlation`)
#'   rows are drawn from the multivariate posterior predictive under the
#'   Jeffreys prior: a multivariate t with n - p degrees of freedom and scale
#'   `S (n + 1) / (n (n - p))` (S = scatter matrix), which includes the
#'   uncertainty on the mean vector and covariance matrix. Groups need more
#'   complete rows than variables.
#' @return A data frame with the numeric variables and the stratification
#'   columns; attribute `sampling_info`.
#' @examples
#' res <- campionamento_multivariato(mtcars[, c("mpg", "hp", "wt", "am")], "am",
#'                                   n_per_group = 200, seed = 1)
#' cor(res$mpg[res$am == 0], res$hp[res$am == 0])
#' cor(mtcars$mpg[mtcars$am == 0], mtcars$hp[mtcars$am == 0])
#' @export
campionamento_multivariato <- function(data,
                                       stratifications,
                                       distribution = "normal",
                                       n_per_group = 20,
                                       preserve_correlation = TRUE,
                                       seed = NULL,
                                       min_group_size = 2,
                                       df = 5,
                                       bayes = FALSE) {
  .validate_inputs(data, NULL, stratifications, distribution, n_per_group)
  if (bayes && distribution != "normal") {
    stop("bayes = TRUE e' disponibile per distribution = 'normal'; per le altre usa ",
         "campionamento_avanzato(method = 'bayes').", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  numeric_vars <- .numeric_vars(data, stratifications)
  if (length(numeric_vars) == 0) stop("Nessuna variabile numerica trovata.", call. = FALSE)
  nv <- length(numeric_vars)
  n <- as.integer(n_per_group)

  gr <- .make_groups(data, stratifications)
  out <- vector("list", length(gr$rows))
  for (i in seq_along(gr$rows)) {
    X <- as.matrix(data[gr$rows[[i]], numeric_vars, drop = FALSE])
    cc <- X[stats::complete.cases(X), , drop = FALSE]
    joint <- preserve_correlation && nrow(cc) >= max(min_group_size, nv + 1)
    S <- matrix(NA_real_, n, nv)
    if (joint && bayes && nrow(cc) > nv) {
      S <- .bayes_draw_mvn(cc, n)
    } else if (joint) {
      S <- .draw_joint(cc, n, distribution, df)
    } else {
      for (j in seq_len(nv)) {
        x <- X[, j][!is.na(X[, j])]
        if (length(x) < min_group_size) next
        S[, j] <- if (bayes) .bayes_draw(n, .bayes_params(x, distribution, df)) else
          .draw(n, distribution, .moment_params(x, distribution, df))
      }
    }
    res <- as.data.frame(S)
    names(res) <- numeric_vars
    out[[i]] <- cbind(res, gr$keys[rep(i, n), , drop = FALSE])
  }
  result <- do.call(rbind, out)
  rownames(result) <- NULL
  attr(result, "sampling_info") <- list(
    stratifications = stratifications, distribution = distribution,
    n_per_group = n_per_group, preserve_correlation = preserve_correlation,
    numeric_variables = numeric_vars, min_group_size = min_group_size,
    df = df, bayes = bayes, seed = seed, timestamp = Sys.time())
  result
}

# joint draw keeping the covariance / correlation of the complete rows `cc`
.draw_joint <- function(cc, n, distribution, df) {
  mu <- colMeans(cc)
  Sigma <- stats::cov(cc)
  sds <- sqrt(diag(Sigma))
  sds[sds == 0 | is.na(sds)] <- 0.01
  R <- stats::cov2cor(Sigma + diag(1e-10, ncol(cc)))
  R[is.na(R)] <- 0; diag(R) <- 1
  Z <- matrix(MASS::mvrnorm(n, rep(0, ncol(cc)), R), nrow = n)
  switch(distribution,
         normal = sweep(Z %*% diag(sds, length(sds)), 2, mu, "+"),
         "t-student" = {
           w <- sqrt(df / stats::rchisq(n, df))
           k <- if (df > 2) sqrt((df - 2) / df) else 1
           sweep((Z * (w * k)) %*% diag(sds, length(sds)), 2, mu, "+")
         },
         uniform = {
           U <- stats::pnorm(Z)
           lo <- apply(cc, 2, min); hi <- apply(cc, 2, max)
           same <- lo == hi
           lo[same] <- lo[same] - sds[same]; hi[same] <- hi[same] + sds[same]
           sweep(sweep(U, 2, hi - lo, "*"), 2, lo, "+")
         })
}
