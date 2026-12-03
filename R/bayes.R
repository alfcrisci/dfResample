# Bayesian helpers -------------------------------------------------------------

# Posterior predictive parameters under the Jeffreys prior.
#  normal:    y_new ~ t_{n-1}(mean, s * sqrt(1 + 1/n))
#  t-student: (mu, sigma) from the normal-Jeffreys posterior, then a Student t
#             with `df` degrees of freedom and standard deviation sigma
#             (approximation: the likelihood used for the posterior is normal)
#  uniform:   prior p(a, b) ~ 1 / (b - a); with r0 = max - min, the range R
#             satisfies r0 / R ~ Beta(n - 1, 2), a | R ~ U(max - R, min)
.bayes_params <- function(x, distribution, df = 5, min_sd = 0.01) {
  n <- length(x)
  if (n < 2) stop("Servono almeno 2 osservazioni per la predittiva bayesiana.", call. = FALSE)
  s <- stats::sd(x); if (is.na(s) || s == 0) s <- min_sd
  list(type = "posterior predictive (Jeffreys prior)", distribution = distribution,
       n = n, mean = mean(x), sd = s, min = min(x), max = max(x), df = df,
       pred_df = n - 1, pred_scale = s * sqrt(1 + 1 / n))
}

.bayes_draw <- function(n, p) {
  switch(p$distribution,
         normal = p$mean + p$pred_scale * stats::rt(n, df = p$pred_df),
         "t-student" = {
           sigma <- p$sd * sqrt((p$n - 1) / stats::rchisq(n, p$n - 1))
           mu <- stats::rnorm(n, p$mean, sigma / sqrt(p$n))
           k <- if (p$df > 2) sqrt((p$df - 2) / p$df) else 1
           mu + sigma * k * stats::rt(n, df = p$df)
         },
         uniform = {
           r0 <- p$max - p$min
           if (r0 == 0) r0 <- 2 * p$sd
           R <- r0 / stats::rbeta(n, p$n - 1, 2)
           a <- stats::runif(n, p$max - R, p$min)
           a + R * stats::runif(n)
         })
}

# Multivariate posterior predictive, normal likelihood, Jeffreys prior:
# y_new ~ t_{n-p}(mean, S (n + 1) / (n (n - p))), S = scatter matrix.
.bayes_draw_mvn <- function(cc, n) {
  m <- nrow(cc); p <- ncol(cc)
  if (m <= p) stop("Servono piu' righe complete che variabili.", call. = FALSE)
  S <- stats::cov(cc) * (m - 1)
  Lambda <- S * (m + 1) / (m * (m - p))
  diag(Lambda) <- pmax(diag(Lambda), 1e-10)
  Z <- matrix(MASS::mvrnorm(n, rep(0, p), Lambda), nrow = n)
  w <- sqrt((m - p) / stats::rchisq(n, m - p))
  sweep(Z * w, 2, colMeans(cc), "+")
}

# Bayesian bootstrap (Rubin 1981): one draw of Dirichlet(1, ..., 1) weights,
# then n values drawn with those probabilities.
.bayes_boot_index <- function(m, n) {
  g <- stats::rexp(m)
  sample.int(m, n, replace = TRUE, prob = g / sum(g))
}
