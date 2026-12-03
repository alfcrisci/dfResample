big <- data.frame(g = rep(c("a", "b"), each = 4000),
                  x = c(rnorm(4000, 10, 2), rnorm(4000, 20, 3)))

test_that("Student t keeps the observed mean and standard deviation", {
  r <- campionamento_stratificato(big, "x", "g", "t-student", n_per_group = 40000, seed = 1)
  s <- tapply(r$x, r$g, sd)
  expect_equal(unname(s), unname(tapply(big$x, big$g, sd)), tolerance = 0.05)
  expect_equal(unname(tapply(r$x, r$g, mean)), unname(tapply(big$x, big$g, mean)),
               tolerance = 0.01)
})

test_that("proportional allocation uses the largest remainder", {
  expect_equal(dfResample:::.alloc_proportional(c(11, 7, 14), 30), c(10L, 7L, 13L))
  expect_equal(sum(dfResample:::.alloc_proportional(c(1, 1, 50), 9)), 9)
  expect_true(all(dfResample:::.alloc_proportional(c(1, 1, 50), 9) >= 1))
  r <- campionamento_stratificato(mtcars, "mpg", "cyl", n_per_group = 10,
                                  proportional = TRUE, seed = 1)
  expect_equal(as.vector(table(r$cyl)), c(10, 7, 13))
  r2 <- campionamento_stratificato_semplice(mtcars, "mpg", "cyl", n_per_group = 10,
                                            proportional = TRUE, seed = 1)
  expect_equal(as.vector(table(r2$cyl)), c(10, 7, 13))
})

test_that("bootstrap draws only observed values and respects replace", {
  r <- campionamento_stratificato_semplice(mtcars, c("mpg", "hp"), c("cyl", "am"),
                                           n_per_group = 5, seed = 2)
  expect_true(all(paste(r$mpg, r$hp) %in% paste(mtcars$mpg, mtcars$hp)))
  expect_equal(names(r), c("cyl", "am", "mpg", "hp"))
  expect_error(campionamento_stratificato_semplice(mtcars, "mpg", "cyl", n_per_group = 50,
                                                   replace = FALSE), "reinserimento")
  b <- bootstrap_stratificato(mtcars, "mpg", c("cyl", "gear"), n_group = 4)
  expect_equal(nrow(b), 4 * nrow(unique(mtcars[c("cyl", "gear")])))
})

test_that("missing values in a stratification variable form their own group", {
  m <- mtcars; m$grp <- rep(c("x", "y", NA), length.out = 32)
  r <- campionamento_stratificato(m, "mpg", "grp", n_per_group = 5, seed = 1)
  expect_equal(as.vector(table(r$grp, useNA = "always")), c(5, 5, 5))
  expect_false(anyNA(r$mpg))
})

test_that("small groups: skip, pool, invalid option", {
  m <- data.frame(g = c("a", "a", "a", "b"), x = c(1, 2, 3, 10))
  expect_equal(unique(campionamento_stratificato(m, "x", "g", n_per_group = 3)$g), "a")
  expect_equal(nrow(campionamento_stratificato(m, "x", "g", n_per_group = 3,
                                               handle_small_groups = "pool")), 6)
  expect_error(campionamento_avanzato(m, "x", "g", handle_small_groups = "boh"),
               "handle_small_groups")
  expect_error(campionamento_avanzato(m, "x", "g", method = "boh"), "method")
})

test_that("multivariate sampling keeps correlation for every distribution", {
  d <- mtcars[, c("mpg", "hp", "wt", "am")]
  for (dist in c("normal", "t-student", "uniform")) {
    s <- campionamento_multivariato(d, "am", dist, n_per_group = 20000, seed = 3)
    for (a in 0:1) {
      expect_equal(cor(s$mpg[s$am == a], s$hp[s$am == a]),
                   cor(d$mpg[d$am == a], d$hp[d$am == a]), tolerance = 0.08,
                   label = paste(dist, a))
    }
  }
  s1 <- campionamento_multivariato(d, "am", n_per_group = 1, seed = 1)
  expect_equal(dim(s1), c(2, 4))
  sn <- campionamento_multivariato(d, "am", "t-student", n_per_group = 40000, seed = 4)
  expect_equal(sd(sn$mpg[sn$am == 0]), sd(d$mpg[d$am == 0]), tolerance = 0.05)
})

test_that("parametric method is a real maximum-likelihood fit", {
  set.seed(9)
  d <- data.frame(g = "a", x = 5 + 2 * rt(3000, df = 4))
  r <- campionamento_avanzato(d, "x", "g", "t-student", method = "parametric",
                              return_fits = TRUE, seed = 1)
  f <- r$fits$a$x
  expect_equal(f$df, 4, tolerance = 0.3)
  expect_equal(f$scale, 2, tolerance = 0.1)
  r2 <- campionamento_avanzato(d, "x", "g", "t-student", method = "moment",
                               return_fits = TRUE, seed = 1)
  expect_false(identical(r$samples$x, r2$samples$x))
  expect_s3_class(r, "dfResample_result")
  bt <- campionamento_avanzato(mtcars, "mpg", "cyl", method = "bootstrap", seed = 1)
  expect_true(all(bt$mpg %in% mtcars$mpg))
})

test_that("seed makes results reproducible", {
  a <- campionamento_stratificato(mtcars, "mpg", "cyl", seed = 3)
  b <- campionamento_stratificato(mtcars, "mpg", "cyl", seed = 3)
  expect_identical(a$mpg, b$mpg)
  expect_identical(a$cyl, b$cyl)
})

test_that("diagnostics flag the right groups without warnings", {
  m <- data.frame(g = c("a", "a", "a", "b", "c", "c"), x = c(1, 2, 3, NA, 4, 4))
  expect_no_warning(out <- capture.output(d <- diagnose_sampling_issues(m, "x", "g")))
  expect_true(any(grepl("GRUPPI CON PROBLEMI", out)))
  expect_s3_class(d, "dfResample_diagnostics")
  expect_false(".groups" %in% names(d))
  expect_equal(d$issues, c("Nessun problema", "Solo valori NA", "Deviazione standard zero o NA"))
  expect_equal(summary(d)$n_problems, 2)
})

test_that("visualizza_distribuzioni returns a ggplot for every type", {
  r <- campionamento_stratificato(mtcars, "mpg", c("cyl", "am"), seed = 1)
  for (t in c("density", "histogram", "boxplot")) {
    expect_s3_class(visualizza_distribuzioni(mtcars, r, "mpg", plot_type = t), "ggplot")
  }
  expect_error(visualizza_distribuzioni(mtcars, r, "mpg", plot_type = "x"), "non supportato")
})

test_that("density plot can be drawn when some groups have one value", {
  r <- campionamento_stratificato(mtcars, "mpg", c("cyl", "gear"), n_per_group = 10, seed = 1)
  expect_message(p <- visualizza_distribuzioni(mtcars, r, "mpg"), "meno di due valori")
  f <- tempfile(fileext = ".png"); grDevices::png(f)
  expect_no_error(print(p)); grDevices::dev.off()
})

test_that("group labels use factor levels, not codes", {
  aq <- airquality
  aq$mese <- factor(month.abb[aq$Month], levels = month.abb[5:9])
  r <- campionamento_avanzato(aq, "Temp", "mese", return_fits = TRUE, seed = 1)
  expect_equal(names(r$fits), month.abb[5:9])
  expect_equal(levels(r$samples$mese), month.abb[5:9])
})
