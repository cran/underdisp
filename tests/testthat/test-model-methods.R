## formula(), terms(), model.frame(), model.matrix() and update() on every fit class.

mm_data <- function(n = 240, seed = 21) {
  set.seed(seed); x <- rnorm(n); z <- rnorm(n); u <- factor(sample(8, n, replace = TRUE))
  yc <- rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE)
  yh <- ifelse(rbinom(n, 1, plogis(0.3 + 0.6 * z)) == 1, 0L, 1L + rpois(n, exp(0.6 + 0.4 * x)))
  list(d = data.frame(y = yc, x = x, z = z, u = u), dh = data.frame(y = yh, x = x, z = z, u = u))
}

## the checks every class has to pass on its count equation
check_count <- function(fit, dat, has_fe = FALSE) {
  expect_s3_class(formula(fit), "formula")
  expect_identical(all.vars(formula(fit))[1L], "y")
  tm <- terms(fit)
  expect_s3_class(tm, "terms")
  expect_true("x" %in% attr(tm, "term.labels"))
  mf <- model.frame(fit)
  expect_equal(nrow(mf), nrow(dat))
  expect_equal(as.numeric(stats::model.response(mf)), as.numeric(dat$y))
  X <- model.matrix(fit)
  expect_equal(nrow(X), nrow(dat))
  expect_true("x" %in% colnames(X))
}

test_that("single-equation fits have the standard accessors (quick)", {
  dd <- mm_data(); d <- dd$d
  f <- cpb(y ~ x, d, truncated = FALSE, se = "none")
  check_count(f, d)
  g <- count_reg(y ~ x, d, "poisson", se = "none")
  check_count(g, d)
})

test_that("update() refits from the stored call", {
  skip_on_cran()
  dd <- mm_data(); d <- dd$d
  f  <- cpb(y ~ x, d, truncated = FALSE, se = "none")
  f0 <- update(f, . ~ 1)
  expect_s3_class(f0, "cpb")
  expect_equal(length(f0$coefficients), 1L)
  expect_lt(as.numeric(logLik(f0)), as.numeric(logLik(f)))
  f2 <- update(f, . ~ . + z)
  expect_true("z" %in% names(f2$coefficients))
  g  <- count_reg(y ~ x, d, "poisson", se = "none")
  g2 <- update(g, family = "negbin")
  expect_identical(g2$family, "negbin")
})

test_that("two-part fits give each equation (quick)", {
  dd <- mm_data(); dh <- dd$dh
  h <- hurdle_cpb(y ~ x, dh, participation = ~ z, se = "none")
  check_count(h, dh)
  expect_identical(all.vars(formula(h, model = "participation")), "z")
  expect_identical(length(formula(h, model = "participation")), 2L)          # one-sided
  expect_identical(attr(terms(h, model = "participation"), "term.labels"), "z")
  expect_equal(dim(model.matrix(h, model = "participation")), c(nrow(dh), 2L))
  expect_identical(names(model.frame(h, model = "participation")), "z")
  expect_error(formula(h, model = "zero"), "participation")

  zc <- zi_count(y ~ x, dh, "poisson", zero = ~ z)
  check_count(zc, dh)
  expect_identical(all.vars(formula(zc, model = "zero")), "z")
  expect_equal(dim(model.matrix(zc, model = "zero")), c(nrow(dh), 2L))
  expect_identical(names(model.frame(zc, model = "zero")), "z")
  expect_error(formula(zc, model = "participation"), "zero")
  ## update() changes the second equation through its own argument
  zc1 <- update(zc, zero = ~ 1)
  expect_equal(ncol(model.matrix(zc1, model = "zero")), 1L)
})

test_that("every class has the standard accessors", {
  skip_on_cran()
  dd <- mm_data(); d <- dd$d; dh <- dd$dh
  check_count(cpb_fe(y ~ x, d, fe = "u", se = "none"), d, has_fe = TRUE)
  check_count(gec(y ~ x, d, se = "none"), d)
  check_count(gec_fe(y ~ x, d, fe = "u", se = "none"), d, has_fe = TRUE)
  check_count(count_reg(y ~ x, d, "negbin", fe = "u", se = "none"), d, has_fe = TRUE)
  two <- list(hurdle_cpb(y ~ x, dh, participation = ~ z, fe = "u", se = "none"),
              hurdle_gec(y ~ x, dh, participation = ~ z, se = "none"),
              hurdle_count(y ~ x, dh, "negbin", participation = ~ z),
              zi_cpb(y ~ x, dh, zero = ~ z, se = "none"),
              zi_gec(y ~ x, dh, zero = ~ z, se = "none"),
              zi_count(y ~ x, dh, "negbin", zero = ~ z))
  for (m in two) {
    check_count(m, dh)
    eq <- if (inherits(m, c("hurdle_cpb", "hurdle_gec", "hurdle_count"))) "participation" else "zero"
    expect_identical(all.vars(formula(m, model = eq)), "z")
    expect_equal(nrow(model.matrix(m, model = eq)), nrow(dh))
    expect_true("z" %in% colnames(model.matrix(m, model = eq)))
    expect_equal(nrow(model.frame(m, model = eq)), nrow(dh))
  }
})

test_that("model.frame() takes the rows the fit used and refuses changed data", {
  dd <- mm_data(); d <- dd$d
  d$x[c(3, 17)] <- NA
  f <- cpb(y ~ x, d, truncated = FALSE, se = "none")
  mf <- model.frame(f)
  expect_equal(nrow(mf), nrow(d) - 2L)
  expect_false(anyNA(mf$x))
  g <- count_reg(y ~ x, d, "poisson", se = "none")
  expect_equal(nrow(model.frame(g)), nrow(d) - 2L)
  ## the data replaced after the fit
  d <- d[sample(nrow(d)), ]
  expect_error(model.frame(g), "changed")
  rm(d)
  expect_error(model.frame(g), "cannot be found")
})
