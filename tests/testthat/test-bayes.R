test_that("Bayesian posterior predictive has the theoretical spread", {
  set.seed(1)
  d <- data.frame(g = rep(c("a", "b"), c(8, 30)), x = c(rnorm(8, 0, 1), rnorm(30, 5, 2)))
  r <- campionamento_avanzato(d, "x", "g", method = "bayes", n_per_group = 60000, seed = 2)
  for (k in c("a", "b")) {
    x <- d$x[d$g == k]; n <- length(x)
    expected <- sd(x) * sqrt(1 + 1 / n) * sqrt((n - 1) / (n - 3))
    expect_equal(sd(r$x[r$g == k]), expected, tolerance = 0.05)
    expect_equal(mean(r$x[r$g == k]), mean(x), tolerance = 0.05)
  }
  # wider than the plug-in method in the small group
  m <- campionamento_avanzato(d, "x", "g", method = "moment", n_per_group = 60000, seed = 2)
  expect_gt(sd(r$x[r$g == "a"]), 1.2 * sd(m$x[m$g == "a"]))
})

test_that("Bayesian uniform and t predictive are sensible", {
  set.seed(3)
  d <- data.frame(g = "a", x = runif(10, 2, 4))
  u <- campionamento_avanzato(d, "x", "g", "uniform", method = "bayes", n_per_group = 50000, seed = 1)
  expect_lt(min(u$x), min(d$x))           # posterior range wider than observed
  expect_gt(max(u$x), max(d$x))
  expect_gt(mean(u$x >= min(d$x) & u$x <= max(d$x)), 0.6)
  t <- campionamento_avanzato(d, "x", "g", "t-student", method = "bayes", n_per_group = 50000, seed = 1)
  expect_equal(mean(t$x), mean(d$x), tolerance = 0.05)
  expect_warning(campionamento_avanzato(data.frame(g = "a", x = c(1, 2, 3)), "x", "g",
                                        method = "bayes"), "varianza infinita")
})

test_that("multivariate Bayesian predictive matches the multivariate t", {
  d <- mtcars[, c("mpg", "hp", "am")]
  mv <- campionamento_multivariato(d, "am", n_per_group = 60000, bayes = TRUE, seed = 1)
  x <- d$mpg[d$am == 1]; n <- length(x); p <- 2
  expected <- sd(x) * sqrt((n - 1) * (n + 1) / (n * (n - p - 2)))
  expect_equal(sd(mv$mpg[mv$am == 1]), expected, tolerance = 0.05)
  expect_equal(cor(mv$mpg[mv$am == 1], mv$hp[mv$am == 1]), cor(x, d$hp[d$am == 1]), tolerance = 0.05)
  expect_error(campionamento_multivariato(d, "am", "uniform", bayes = TRUE), "normal")
})

test_that("Bayesian bootstrap draws observed values with Dirichlet weights", {
  r <- campionamento_stratificato_semplice(mtcars, "mpg", "cyl", n_per_group = 200,
                                           bayesian = TRUE, seed = 1)
  expect_true(all(r$mpg %in% mtcars$mpg))
  expect_equal(attr(r, "sampling_info")$method, "bayesian bootstrap")
  a <- campionamento_avanzato(mtcars, "mpg", "cyl", method = "bayesian_bootstrap", seed = 1)
  expect_true(all(a$mpg %in% mtcars$mpg))
  # weights vary: frequencies far from uniform more often than with the bootstrap
  set.seed(5)
  spread <- replicate(300, var(tabulate(dfResample:::.bayes_boot_index(10, 1000), 10)))
  set.seed(5)
  spread0 <- replicate(300, var(tabulate(sample.int(10, 1000, replace = TRUE), 10)))
  expect_gt(mean(spread), 5 * mean(spread0))
})

test_that("empirical Bayes hierarchical model shrinks small groups", {
  set.seed(1)
  d <- data.frame(g = rep(c("a", "b", "c", "d", "e"), c(50, 50, 50, 50, 2)),
                  x = c(rnorm(200, 10, 2), c(20, 22)))
  r <- campionamento_gerarchico(d, "x", "g", n_per_group = 20000, seed = 1)
  gtab <- attr(r, "sampling_info")$groups
  big <- gtab$g != "e"
  expect_lt(max(abs(gtab$mean_post[big] - gtab$mean_obs[big])), 0.3)
  # the 2-value group is pulled towards the others
  expect_lt(gtab$mean_post[!big], gtab$mean_obs[!big])
  expect_gt(gtab$mean_post[!big], 10)
  expect_equal(as.vector(table(r$g)), rep(20000, 5))
  # a group with a single value is still resampled, with borrowed variance
  d2 <- rbind(d, data.frame(g = "f", x = 11))
  r2 <- campionamento_gerarchico(d2, "x", "g", n_per_group = 5000, seed = 1)
  expect_gt(sd(r2$x[r2$g == "f"]), 1)
  expect_error(campionamento_gerarchico(d, "x", "g", engine = "x"), "engine")
})

test_that("Stan hierarchical model agrees with empirical Bayes", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  skip_if(inherits(try(rstan::stan_version(), silent = TRUE), "try-error"))
  set.seed(1)
  d <- data.frame(g = rep(c("a", "b", "c", "d"), c(40, 20, 3, 1)),
                  x = c(rnorm(40, 10, 2), rnorm(20, 12, 2), c(30, 31, 29), 5))
  rs <- suppressWarnings(campionamento_gerarchico(d, "x", "g", engine = "stan", backend = "rstan",
                                                  chains = 2, iter = 500, warmup = 500, seed = 1))
  re <- campionamento_gerarchico(d, "x", "g", seed = 1)
  s <- attr(rs, "sampling_info")$groups; e <- attr(re, "sampling_info")$groups
  expect_equal(s$mean_post, e$mean_post, tolerance = 0.05)
  expect_equal(nrow(rs), 80)
})
