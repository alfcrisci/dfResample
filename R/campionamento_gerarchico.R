#' Hierarchical (partial pooling) Bayesian Stratified Resampling
#'
#' Resamples a numeric variable within each stratification group from a
#' hierarchical model in which group means and group standard deviations
#' are partially pooled: small or noisy groups borrow strength from the
#' others instead of being skipped or replaced by the global distribution.
#'
#' The model (groups are the cells of `stratifications`) is
#' \deqn{y_{ij} \sim N(\theta_j, \sigma_j^2) \;\textrm{or}\; t_\nu(\theta_j, \sigma_j)}
#' \deqn{\theta_j \sim N(\mu, \tau^2), \quad \log\sigma_j \sim N(\mu_\sigma, \tau_\sigma^2)}
#' and new values are drawn from the posterior predictive distribution of
#' each group.
#'
#' Two engines are available:
#' \describe{
#'   \item{`"eb"`}{empirical Bayes, closed form and fast. Group means are
#'     shrunk towards the overall mean with the between-group variance
#'     \eqn{\tau^2} estimated by the DerSimonian-Laird method; group variances
#'     are shrunk with an inverse-gamma prior fitted by moments to the group
#'     variances. Uncertainty on the hyperparameters is ignored, so the
#'     spread is slightly underestimated when there are few groups.}
#'   \item{`"stan"`}{full Bayesian model fitted with Stan (via cmdstanr if
#'     installed, otherwise rstan), with weakly informative priors on the
#'     standardised scale. With `likelihood = "t-student"` and `df = NULL`
#'     the degrees of freedom are estimated. Posterior predictive values use
#'     a different posterior draw for each sampled value.}
#' }
#'
#' @param data A data frame.
#' @param variable Name of the numeric variable to resample.
#' @param stratifications Character vector of column names defining the
#'   groups (missing values form a group of their own).
#' @param n_per_group Number of values drawn per group (default 20).
#' @param engine `"eb"` (default) or `"stan"`.
#' @param likelihood `"normal"` (default) or `"t-student"`.
#' @param df Degrees of freedom of the Student t (default 5). With
#'   `engine = "stan"`, `df = NULL` estimates them.
#' @param proportional If `TRUE`, `n_per_group * number of groups` values are
#'   shared among groups in proportion to their size.
#' @param seed Random seed (default `NULL`).
#' @param chains,iter,warmup Stan sampler settings (default 4 chains, 1000
#'   iterations after 1000 warmup).
#' @param adapt_delta Target acceptance rate of the Stan sampler (default
#'   0.95, higher than Stan's 0.8 to avoid divergent transitions with few
#'   groups).
#' @param backend `"auto"`, `"cmdstanr"` or `"rstan"` (engine `"stan"`).
#' @param return_fit If `TRUE` also returns the Stan fit (or the empirical
#'   Bayes estimates) in the `sampling_info` attribute.
#' @param ... Further arguments passed to the Stan sampler.
#' @return A data frame with the resampled `variable` and the stratification
#'   columns. The attribute `sampling_info` contains `groups`, a table with,
#'   for every group, the number of observations, observed mean and standard
#'   deviation and the posterior (shrunk) mean and standard deviation, plus
#'   the hyperparameters.
#' @references DerSimonian R., Laird N. (1986) Meta-analysis in clinical
#'   trials. Controlled Clinical Trials 7, 177-188.
#'   Gelman A. et al. (2013) Bayesian Data Analysis, 3rd ed., ch. 5.
#' @examples
#' set.seed(1)
#' d <- data.frame(g = rep(c("a", "b", "c", "d"), c(40, 20, 3, 1)),
#'                 x = c(rnorm(40, 10, 2), rnorm(20, 12, 2), c(30, 31, 29), 5))
#' r <- campionamento_gerarchico(d, "x", "g", n_per_group = 200, seed = 1)
#' attr(r, "sampling_info")$groups
#' \donttest{
#' if (requireNamespace("rstan", quietly = TRUE)) {
#'   rs <- campionamento_gerarchico(d, "x", "g", engine = "stan", chains = 2,
#'                                  iter = 500, warmup = 500, seed = 1)
#'   attr(rs, "sampling_info")$groups
#' }
#' }
#' @export
campionamento_gerarchico <- function(data,
                                     variable,
                                     stratifications,
                                     n_per_group = 20,
                                     engine = "eb",
                                     likelihood = "normal",
                                     df = 5,
                                     proportional = FALSE,
                                     seed = NULL,
                                     chains = 4,
                                     iter = 1000,
                                     warmup = 1000,
                                     adapt_delta = 0.95,
                                     backend = "auto",
                                     return_fit = FALSE,
                                     ...) {
  .validate_inputs(data, variable, stratifications, NULL, n_per_group)
  .check_choice(engine, c("eb", "stan"), "engine")
  .check_choice(likelihood, c("normal", "t-student"), "likelihood")
  if (engine == "eb" && is.null(df)) stop("Con engine = 'eb' indica df.", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)

  gr <- .make_groups(data, stratifications)
  ys <- lapply(gr$rows, function(r) { x <- data[[variable]][r]; x[!is.na(x)] })
  if (sum(lengths(ys)) < 3) stop("Servono almeno 3 valori non mancanti.", call. = FALSE)
  sizes <- .sizes_for_groups(gr, n_per_group, proportional)

  post <- if (engine == "eb") .eb_fit(ys) else
    .stan_fit(ys, likelihood, df, chains, iter, warmup, backend, seed, adapt_delta, ...)

  out <- vector("list", length(ys))
  for (j in seq_along(ys)) {
    v <- post$draw(j, sizes[j], likelihood, df)
    res <- gr$keys[rep(j, sizes[j]), , drop = FALSE]
    res[[variable]] <- v
    out[[j]] <- res[, c(variable, stratifications), drop = FALSE]
  }
  result <- do.call(rbind, out)
  rownames(result) <- NULL
  groups <- cbind(gr$keys,
                  data.frame(n = lengths(ys),
                             mean_obs = vapply(ys, function(x) if (length(x)) mean(x) else NA_real_, 0),
                             sd_obs = vapply(ys, function(x) if (length(x) > 1) stats::sd(x) else NA_real_, 0),
                             mean_post = post$theta, sd_post = post$sigma))
  info <- list(variable = variable, stratifications = stratifications, engine = engine,
               likelihood = likelihood, df = df, n_per_group = n_per_group,
               proportional = proportional, seed = seed, groups = groups,
               hyper = post$hyper, timestamp = Sys.time())
  if (return_fit) info$fit <- post$fit
  attr(result, "sampling_info") <- info
  result
}

# ---- empirical Bayes ----------------------------------------------------------

.eb_fit <- function(ys) {
  n <- lengths(ys)
  m <- vapply(ys, function(x) if (length(x)) mean(x) else NA_real_, 0)
  s2 <- vapply(ys, function(x) if (length(x) > 1) stats::var(x) else NA_real_, 0)
  all_y <- unlist(ys)
  # inverse-gamma prior for the group variances, fitted by moments
  ok <- !is.na(s2) & s2 > 0
  pooled <- if (any(n > 1)) sum((n[n > 1] - 1) * s2[n > 1], na.rm = TRUE) / sum(n[n > 1] - 1) else
    stats::var(all_y)
  if (!is.finite(pooled) || pooled <= 0) pooled <- max(stats::var(all_y), 1e-8)
  if (sum(ok) >= 3 && stats::var(s2[ok]) > 0) {
    a0 <- mean(s2[ok])^2 / stats::var(s2[ok]) + 2
    b0 <- mean(s2[ok]) * (a0 - 1)
  } else {
    a0 <- 3; b0 <- pooled * (a0 - 1)        # weak prior centred on pooled variance
  }
  a_post <- a0 + pmax(n - 1, 0) / 2
  b_post <- b0 + ifelse(n > 1, (n - 1) * s2, 0) / 2
  sig2 <- b_post / (a_post - 1)             # posterior mean of sigma_j^2
  # DerSimonian-Laird between-group variance of the means
  has <- n > 0
  v <- sig2 / pmax(n, 1)
  w <- 1 / v[has]
  k <- sum(has)
  mu_fe <- sum(w * m[has]) / sum(w)
  Q <- sum(w * (m[has] - mu_fe)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  ws <- 1 / (v[has] + tau2)
  mu <- sum(ws * m[has]) / sum(ws)
  var_mu <- 1 / sum(ws)
  B <- ifelse(has, v / (v + tau2), 1)
  theta <- ifelse(has, B * mu + (1 - B) * m, mu)
  theta_var <- ifelse(has, (1 - B) * v + B^2 * var_mu, tau2 + var_mu)
  draw <- function(j, size, likelihood, df) {
    s2j <- 1 / stats::rgamma(size, shape = a_post[j], rate = b_post[j])
    th <- stats::rnorm(size, theta[j], sqrt(theta_var[j]))
    if (likelihood == "normal") stats::rnorm(size, th, sqrt(s2j)) else {
      k <- if (df > 2) sqrt((df - 2) / df) else 1
      th + sqrt(s2j) * k * stats::rt(size, df)
    }
  }
  list(theta = theta, sigma = sqrt(sig2), draw = draw,
       hyper = list(mu = mu, tau = sqrt(tau2), var_prior_shape = a0, var_prior_rate = b0),
       fit = list(theta = theta, theta_var = theta_var, a_post = a_post, b_post = b_post))
}

# ---- Stan ---------------------------------------------------------------------

.stan_code <- "
data {
  int<lower=1> N;
  int<lower=1> J;
  array[N] int<lower=1, upper=J> g;
  vector[N] y;
  int<lower=0, upper=1> student;
  int<lower=0, upper=1> estimate_nu;
  real<lower=0> nu_fixed;
}
parameters {
  real mu;
  real<lower=0> tau;
  vector[J] z;
  real mu_ls;
  real<lower=0> tau_ls;
  vector[J] z_ls;
  array[estimate_nu] real<lower=2.1> nu_est;
}
transformed parameters {
  vector[J] theta = mu + tau * z;
  vector[J] sigma = exp(mu_ls + tau_ls * z_ls);
  real nu = estimate_nu ? nu_est[1] : nu_fixed;
}
model {
  mu ~ normal(0, 1);
  tau ~ normal(0, 1);
  z ~ std_normal();
  mu_ls ~ normal(0, 1);
  tau_ls ~ normal(0, 0.5);
  z_ls ~ std_normal();
  if (estimate_nu) nu_est ~ gamma(2, 0.1);
  if (student) {
    y ~ student_t(nu, theta[g], sigma[g] * sqrt((nu - 2) / nu));
  } else {
    y ~ normal(theta[g], sigma[g]);
  }
}
"

.stan_cache <- new.env(parent = emptyenv())

.stan_backend <- function(backend) {
  if (backend == "auto") {
    if (requireNamespace("cmdstanr", quietly = TRUE) &&
        !inherits(try(cmdstanr::cmdstan_version(), silent = TRUE), "try-error")) return("cmdstanr")
    if (requireNamespace("rstan", quietly = TRUE)) return("rstan")
    stop("engine = 'stan' richiede cmdstanr (con CmdStan installato) oppure rstan.", call. = FALSE)
  }
  .check_choice(backend, c("cmdstanr", "rstan"), "backend")
  if (!requireNamespace(backend, quietly = TRUE)) stop("Pacchetto ", backend, " non installato.", call. = FALSE)
  backend
}

.stan_fit <- function(ys, likelihood, df, chains, iter, warmup, backend, seed,
                      adapt_delta = 0.95, ...) {
  backend <- .stan_backend(backend)
  y <- unlist(ys)
  g <- rep(seq_along(ys), lengths(ys))
  loc <- mean(y); sc <- stats::sd(y); if (!is.finite(sc) || sc == 0) sc <- 1
  student <- likelihood == "t-student"
  sdata <- list(N = length(y), J = length(ys), g = g, y = (y - loc) / sc,
                student = as.integer(student),
                estimate_nu = as.integer(student && is.null(df)),
                nu_fixed = if (is.null(df)) 5 else df)
  sd_seed <- if (is.null(seed)) sample.int(.Machine$integer.max, 1) else seed
  if (backend == "cmdstanr") {
    if (is.null(.stan_cache$cmdstan)) {
      .stan_cache$cmdstan <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(.stan_code))
    }
    fit <- .stan_cache$cmdstan$sample(data = sdata, chains = chains, parallel_chains = chains,
                                      iter_warmup = warmup, iter_sampling = iter,
                                      seed = sd_seed, refresh = 0,
                                      adapt_delta = adapt_delta, ...)
    dr <- fit$draws(c("theta", "sigma", "nu", "mu", "tau"), format = "draws_matrix")
    get <- function(name) unclass(dr[, grep(paste0("^", name, "(\\[|$)"), colnames(dr)), drop = FALSE])
  } else {
    if (is.null(.stan_cache$rstan)) {
      .stan_cache$rstan <- rstan::stan_model(model_code = .stan_code, model_name = "dfResample_hier")
    }
    fit <- rstan::sampling(.stan_cache$rstan, data = sdata, chains = chains,
                           iter = warmup + iter, warmup = warmup, seed = sd_seed,
                           refresh = 0, control = list(adapt_delta = adapt_delta), ...)
    ex <- rstan::extract(fit, pars = c("theta", "sigma", "nu", "mu", "tau"))
    get <- function(name) as.matrix(ex[[name]])
  }
  theta <- get("theta"); sigma <- get("sigma"); nu <- as.vector(get("nu"))
  nd <- nrow(theta)
  draw <- function(j, size, likelihood, df) {
    s <- sample.int(nd, size, replace = TRUE)
    e <- if (likelihood == "normal") stats::rnorm(size) else
      stats::rt(size, nu[s]) * sqrt((nu[s] - 2) / nu[s])
    loc + sc * (theta[s, j] + sigma[s, j] * e)
  }
  list(theta = loc + sc * colMeans(theta), sigma = sc * colMeans(sigma), draw = draw,
       hyper = list(mu = loc + sc * mean(get("mu")), tau = sc * mean(get("tau")),
                    nu = if (student) mean(nu) else NULL, backend = backend),
       fit = fit)
}
