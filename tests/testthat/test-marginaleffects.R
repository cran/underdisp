## The marginaleffects methods: estimates equal the package's own (predict(), ame()), the delta method
## carries the dispersion parameter, and fits without a usable covariance get no standard errors.

me_data <- function(n = 300, seed = 31) {
  set.seed(seed); x <- rnorm(n); z <- rnorm(n); u <- factor(sample(15, n, replace = TRUE))
  g <- factor(sample(c("a", "b"), n, replace = TRUE))
  list(d  = data.frame(y = rcpb(n, exp(1 + 0.4 * x + 0.2 * (g == "b")), 0.5, truncated = FALSE), x = x, z = z, u = u, g = g),
       dh = data.frame(y = ifelse(rbinom(n, 1, plogis(0.3 + 0.6 * z)) == 1, 0L, 1L + rpois(n, exp(0.6 + 0.4 * x))),
                       x = x, z = z, u = u, g = g))
}
gp <- function(m) marginaleffects::get_coef(m)

test_that("loading the package tells marginaleffects about its classes", {
  expect_true(all(c("cpb", "gec", "count_reg", "zi_count") %in% getOption("marginaleffects_model_classes")))
})

test_that("the count families: slopes, contrasts and predictions equal ame() and predict() (quick)", {
  skip_if_not_installed("marginaleffects")
  dd <- me_data(); d <- dd$d
  f <- count_reg(y ~ x + g, d, family = "genpois")
  ## the parameter vector carries the dispersion parameter, on the scale of the covariance
  expect_identical(names(gp(f)), rownames(f$vcov_full))
  expect_equal(dim(marginaleffects::get_vcov(f)), rep(length(gp(f)), 2L))
  s <- marginaleffects::avg_slopes(f, variables = "x")
  a <- ame(f, "x", d)
  expect_equal(s$estimate, a$estimate, tolerance = 1e-5)
  expect_equal(c(s$conf.low, s$conf.high), c(a$lower, a$upper), tolerance = 1e-3)
  ## a factor's contrast
  cg <- marginaleffects::avg_comparisons(f, variables = "g")
  ag <- ame(f, "g", d, from = "a", to = "b")
  expect_equal(cg$estimate, ag$estimate, tolerance = 1e-8)
  expect_equal(c(cg$conf.low, cg$conf.high), c(ag$lower, ag$upper), tolerance = 1e-4)
  ## predictions and their standard errors
  p <- marginaleffects::predictions(f, newdata = d[1:5, ])
  pr <- predict(f, newdata = d[1:5, ], se.fit = TRUE)
  expect_equal(p$estimate, as.numeric(pr$fit), tolerance = 1e-10)
  expect_equal(p$std.error, as.numeric(pr$se.fit), tolerance = 1e-4)
  ## leaving the dispersion parameter out of the delta method changes the standard error of a probability
  expect_true(".disp" %in% names(gp(f)) || length(gp(f)) > length(f$coefficients))
})

test_that("set_coef() replaces every parameter, the dispersion included", {
  skip_if_not_installed("marginaleffects")
  dd <- me_data(); d <- dd$d
  f <- count_reg(y ~ x, d, family = "negbin")
  th <- gp(f); th2 <- th; th2[] <- th + 0.1
  f2 <- marginaleffects::set_coef(f, th2)
  expect_equal(unname(gp(f2)), unname(th2), tolerance = 1e-12)
  expect_equal(unname(gp(marginaleffects::set_coef(f, th))), unname(th), tolerance = 1e-12)
  expect_error(marginaleffects::set_coef(f, c(nope = 1)), "named")
  cb <- cpb(y ~ x, d, truncated = FALSE, se = "none")
  tc <- gp(cb); tc[[".disp"]] <- 0.7
  expect_equal(marginaleffects::set_coef(cb, tc)$alpha, 0.7)
})

test_that("a bootstrap fit uses the covariance of its draws; a fit without one has no standard errors", {
  skip_if_not_installed("marginaleffects")
  skip_on_cran()
  dd <- me_data(); d <- dd$d
  ## a Katz fit above delta = 1 has a smooth mean: the covariance of its draws, and a delta-method interval
  set.seed(71); n <- 400; xo <- rnorm(n); dg <- data.frame(x = xo, y = rnbinom(n, mu = exp(0.8 + 0.3 * xo), size = 2))
  fg <- suppressWarnings(suppressMessages(gec(y ~ x, dg, truncated = FALSE, se = "bootstrap", B = 60)))
  expect_gt(fg$delta, 1)
  V <- marginaleffects::get_vcov(fg)
  expect_identical(rownames(V), names(gp(fg)))
  expect_equal(unname(V[names(fg$coefficients), names(fg$coefficients)]), unname(vcov(fg)), tolerance = 1e-10)
  expect_gt(V[".disp", ".disp"], 0)
  sg <- marginaleffects::avg_slopes(fg, variables = "x"); ag <- suppressMessages(ame(fg, "x", dg))
  expect_equal(sg$estimate, ag$estimate, tolerance = 1e-5)
  expect_true(is.finite(sg$std.error) && sg$std.error > 0)
  expect_lt(abs((sg$conf.high - sg$conf.low) / (ag$upper - ag$lower) - 1), 0.35)
  ## a CPB fit's mean is kinked at integer ceilings: estimates, no standard errors; ame() has the draws' interval
  fb <- suppressMessages(cpb(y ~ x, d, truncated = FALSE, se = "bootstrap", B = 60))
  expect_null(suppressMessages(marginaleffects::get_vcov(fb)))
  s <- suppressWarnings(suppressMessages(marginaleffects::avg_slopes(fb, variables = "x")))
  a <- suppressMessages(ame(fb, "x", d))
  expect_equal(s$estimate, a$estimate, tolerance = 1e-5)
  expect_true(is.null(s$std.error) || all(is.na(s$std.error)))
  expect_true(is.finite(a$lower) && is.finite(a$upper) && a$lower < a$upper)
  ## no bootstrap, no covariance
  f0 <- cpb(y ~ x, d, truncated = FALSE, se = "none")
  expect_null(suppressMessages(marginaleffects::get_vcov(f0)))
  s0 <- suppressWarnings(suppressMessages(marginaleffects::avg_slopes(f0, variables = "x")))
  expect_equal(s0$estimate, a$estimate, tolerance = 1e-5)
  expect_true(is.null(s0$std.error) || all(is.na(s0$std.error)))
  expect_null(marginaleffects::get_vcov(fb, vcov = FALSE))
  expect_error(marginaleffects::get_vcov(fb, vcov = "HC3"), "own covariance")
  M <- diag(length(gp(fg))); expect_equal(unname(marginaleffects::get_vcov(fg, vcov = M)), M)
  expect_null(suppressMessages(marginaleffects::get_vcov(fb, vcov = diag(length(gp(fb))))))
  expect_error(marginaleffects::get_vcov(fb, vcov = diag(2)), "one row and column")
})

test_that("the two-part models give their equations' quantities", {
  skip_if_not_installed("marginaleffects")
  skip_on_cran()
  dd <- me_data(); dh <- dd$dh
  for (m in list(hurdle_count(y ~ x, dh, "negbin", participation = ~ z),
                 zi_count(y ~ x, dh, "poisson", zero = ~ z))) {
    for (v in c("x", "z")) {
      s <- marginaleffects::avg_slopes(m, variables = v)
      a <- ame(m, v, dh)
      expect_equal(s$estimate, a$estimate, tolerance = 1e-5)
      expect_equal(c(s$conf.low, s$conf.high), c(a$lower, a$upper), tolerance = 2e-3)
    }
    ty <- if (inherits(m, "zi_count")) "zero" else "participation"
    s <- marginaleffects::avg_slopes(m, variables = "z", type = ty)
    a <- ame(m, "z", dh, type = ty)
    expect_equal(s$estimate, a$estimate, tolerance = 1e-5)
    expect_equal(marginaleffects::avg_predictions(m)$estimate, mean(predict(m, newdata = dh)), tolerance = 1e-8)
  }
})

test_that("fits with concentrated unit effects get estimates without standard errors; the floor support is refused", {
  skip_if_not_installed("marginaleffects")
  skip_on_cran()
  dd <- me_data(); d <- dd$d
  fe <- cpb_fe(y ~ x, d, fe = "u", se = "none")
  expect_null(suppressMessages(marginaleffects::get_vcov(fe)))
  s <- suppressWarnings(suppressMessages(marginaleffects::avg_slopes(fe, variables = "x")))
  a <- suppressMessages(ame(fe, "x", d))
  expect_equal(s$estimate, a$estimate, tolerance = 1e-5)
  ## a count family with unit dummies carries them in its covariance
  cf <- count_reg(y ~ x, d, "poisson", fe = "u")
  sc <- marginaleffects::avg_slopes(cf, variables = "x")
  ac <- ame(cf, "x", d)
  expect_equal(sc$estimate, ac$estimate, tolerance = 1e-5)
  expect_equal(c(sc$conf.low, sc$conf.high), c(ac$lower, ac$upper), tolerance = 2e-3)
  fl <- cpb(y ~ x, d, truncated = FALSE, se = "none", support = "floor")
  expect_error(marginaleffects::get_coef(fl), "floor support")
  expect_error(marginaleffects::avg_slopes(fl, variables = "x"), "floor support")
})
