## estfun() and bread(): sandwich's covariance functions on a fit give the covariance the fit computes
## itself with se = "robust" or "cluster", and glm's for the Poisson.

test_that("sandwich on a Poisson fit is sandwich on glm (quick)", {
  skip_if_not_installed("sandwich")
  set.seed(41); n <- 500; x <- rnorm(n); cl <- sample(25, n, replace = TRUE)
  d <- data.frame(y = rpois(n, exp(0.6 + 0.5 * x)), x = x)
  g <- glm(y ~ x, d, family = poisson())
  f <- count_reg(y ~ x, d, family = "poisson", se = "none")
  S <- sandwich::estfun(f)
  expect_equal(dim(S), c(n, 2L))
  expect_identical(colnames(S), names(f$coefficients))
  expect_lt(max(abs(colSums(S))), 1e-3)                               # the scores sum to zero at the estimate
  expect_equal(unname(S), unname(sandwich::estfun(g)), tolerance = 1e-5)
  expect_equal(unname(sandwich::bread(f)), unname(sandwich::bread(g)), tolerance = 1e-4)
  expect_equal(unname(sandwich::sandwich(f)), unname(sandwich::sandwich(g)), tolerance = 1e-4)
  expect_equal(unname(sandwich::vcovCL(f, cluster = cl)), unname(sandwich::vcovCL(g, cluster = cl)), tolerance = 1e-4)
})

test_that("sandwich on a fit reproduces the fit's own robust and clustered covariance", {
  skip_if_not_installed("sandwich")
  skip_on_cran()
  set.seed(42); n <- 500; x <- rnorm(n); z <- rnorm(n); cl <- sample(25, n, replace = TRUE)
  d <- data.frame(y = rnbinom(n, mu = exp(0.8 + 0.4 * x), size = 2), x = x, z = z, cl = cl)
  for (fam in c("negbin", "genpois")) {
    f0 <- count_reg(y ~ x, d, family = fam, se = "analytic")
    fr <- count_reg(y ~ x, d, family = fam, se = "robust")
    fc <- suppressWarnings(count_reg(y ~ x, d, family = fam, se = "cluster", cluster = "cl"))   # few clusters
    expect_identical(colnames(sandwich::estfun(f0)), rownames(f0$vcov_full))     # the dispersion parameter included
    expect_equal(sandwich::bread(f0) / n, f0$vcov_full, tolerance = 1e-5)
    expect_equal(sandwich::sandwich(f0), fr$vcov_full, tolerance = 1e-4)
    expect_equal(sandwich::vcovCL(f0, cluster = d$cl, type = "HC0", cadjust = TRUE), fc$vcov_full, tolerance = 1e-4)
  }
  dz <- data.frame(y = ifelse(rbinom(n, 1, plogis(-0.5 + 0.8 * z)) == 1, 0L, rpois(n, exp(0.6 + 0.5 * x))), x = x, z = z)
  z0 <- zi_count(y ~ x, dz, family = "poisson", zero = ~ z)
  zr <- zi_count(y ~ x, dz, family = "poisson", zero = ~ z, se = "robust")
  expect_identical(colnames(sandwich::estfun(z0)), rownames(z0$vcov_full))
  expect_equal(nrow(sandwich::estfun(z0)), n)
  expect_equal(sandwich::sandwich(z0), zr$vcov_full, tolerance = 1e-4, ignore_attr = "model")
  ## a zero-truncated fit and an offset
  dt <- d[d$y > 0, ]; dt$lexp <- log(runif(nrow(dt), 0.5, 2))
  t0 <- count_reg(y ~ x, dt, family = "poisson", truncated = TRUE, offset = "lexp", se = "none")
  tr <- count_reg(y ~ x, dt, family = "poisson", truncated = TRUE, offset = "lexp", se = "robust")
  expect_equal(sandwich::sandwich(t0), tr$vcov_full, tolerance = 1e-4)
})

test_that("estfun() stops for a family whose likelihood is kinked", {
  skip_if_not_installed("sandwich")
  skip_on_cran()
  set.seed(43); d <- data.frame(y = rpois(200, 3), x = rnorm(200))
  f <- count_reg(y ~ x, d, family = "ewp2", se = "none")
  expect_error(sandwich::estfun(f), "smooth")
  expect_error(sandwich::bread(f), "smooth")
})
