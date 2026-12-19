## wald_test() and anova(): tests between nested specifications.

nt_data <- function(n = 400, seed = 81) {
  set.seed(seed); x <- rnorm(n); z <- rnorm(n); g <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  data.frame(y = rpois(n, exp(0.8 + 0.4 * x)), x = x, z = z, g = g, cl = sample(30, n, replace = TRUE))
}

test_that("the Wald and likelihood-ratio tests of a Poisson fit are glm's (quick)", {
  d <- nt_data()
  f0 <- count_reg(y ~ x, d, family = "poisson", se = "analytic")
  f1 <- count_reg(y ~ x + z + g, d, family = "poisson", se = "analytic")
  g0 <- glm(y ~ x, d, family = poisson()); g1 <- glm(y ~ x + z + g, d, family = poisson())
  a <- anova(f0, f1); ag <- anova(g0, g1, test = "Chisq")
  expect_s3_class(a, "anova")
  expect_equal(a$Chisq[2L], ag$Deviance[2L], tolerance = 1e-6)
  expect_equal(a$`Chi Df`[2L], 3)
  expect_equal(a$`Pr(>Chisq)`[2L], ag$`Pr(>Chi)`[2L], tolerance = 1e-6)
  expect_equal(anova(f1, f0)$Chisq[2L], a$Chisq[2L])                     # ordered by size, whatever the order given
  w <- wald_test(f1, terms = c("z", "g"))
  k <- c("z", "gb", "gc"); bg <- coef(g1)[k]
  expect_equal(w$statistic, drop(bg %*% solve(vcov(g1)[k, k], bg)), tolerance = 1e-4)
  expect_identical(w$df, 3L)
  expect_identical(names(w$coefficients), k)
  expect_equal(wald_test(f1, coefs = k)$statistic, w$statistic)
  ## one coefficient: the squared z statistic
  expect_equal(wald_test(f1, terms = "z")$statistic, unname((f1$coefficients["z"] / f1$se.beta["z"])^2), tolerance = 1e-8)
  expect_output(print(w), "chi-squared")
  expect_error(wald_test(f1, terms = "nope"), "Not a term")
  expect_error(wald_test(f1, coefs = "nope"), "must name parameters")
  expect_error(wald_test(count_reg(y ~ x + z, d, family = "poisson", se = "none"), terms = "z"), "no covariance")
})

test_that("anova() refuses fits that are not nested or not comparable", {
  d <- nt_data()
  f0 <- count_reg(y ~ x, d, family = "poisson", se = "none")
  fz <- count_reg(y ~ z, d, family = "poisson", se = "none")
  expect_error(anova(f0, fz), "not nested")
  expect_error(anova(f0), "two or more")
  expect_error(anova(f0, count_reg(y ~ x + z, d, family = "negbin", se = "none")), "same class, family")
  expect_error(anova(f0, count_reg(y ~ x + z, d[-1, ], family = "poisson", se = "none")), "same counts")
  expect_message(anova(count_reg(y ~ x, d, family = "poisson", se = "robust"),
                       count_reg(y ~ x + z, d, family = "poisson", se = "robust")), "robust")
})

test_that("the two-part count fits and the other classes", {
  skip_on_cran()
  d <- nt_data()
  d$y0 <- ifelse(rbinom(nrow(d), 1, plogis(-0.5 + 0.8 * d$z)) == 1, 0L, d$y)
  z0 <- zi_count(y0 ~ x, d, family = "poisson", zero = ~ 1); z1 <- zi_count(y0 ~ x, d, family = "poisson", zero = ~ z)
  z2 <- zi_count(y0 ~ x + g, d, family = "poisson", zero = ~ z)
  a <- anova(z0, z1, z2)
  expect_equal(a$`Chi Df`[-1L], c(1, 2))
  expect_equal(a$Chisq[2L], 2 * (z1$loglik - z0$loglik), tolerance = 1e-10)
  expect_lt(a$`Pr(>Chisq)`[2L], 0.01)                                    # z belongs in the zero equation
  w <- wald_test(z1, coefs = "zero:z")
  expect_equal(w$statistic, unname(z1$zero.coefficients["z"]^2 / z1$vcov_full["zero:z", "zero:z"]), tolerance = 1e-8)
  expect_identical(names(wald_test(z2, terms = "g")$coefficients), c("count:gb", "count:gc"))
  h0 <- hurdle_count(y0 ~ x, d, family = "negbin", participation = ~ 1)
  h1 <- hurdle_count(y0 ~ x + g, d, family = "negbin", participation = ~ z)
  ah <- anova(h0, h1)
  expect_equal(ah$`Chi Df`[2L], 3)
  expect_equal(ah$Chisq[2L], 2 * (as.numeric(logLik(h1)) - as.numeric(logLik(h0))), tolerance = 1e-10)
  expect_identical(wald_test(h1, terms = "g")$df, 2L)
  ## a clustered covariance enters the Wald test
  fc <- suppressWarnings(count_reg(y ~ x + z + g, d, family = "poisson", se = "cluster", cluster = "cl"))
  k <- c("z", "gb", "gc")
  expect_equal(wald_test(fc, terms = c("z", "g"))$statistic,
               drop(fc$coefficients[k] %*% solve(fc$vcov[k, k], fc$coefficients[k])), tolerance = 1e-8)
  ## a bootstrap fit uses the covariance of its draws; anova() between nested cpb() fits
  set.seed(82); dc <- data.frame(y = rcpb(250, exp(1 + 0.4 * d$x[1:250]), 0.5, truncated = FALSE), x = d$x[1:250], z = d$z[1:250])
  cb <- suppressMessages(cpb(y ~ x + z, dc, truncated = FALSE, se = "bootstrap", B = 60))
  wc <- wald_test(cb, terms = "z")
  expect_equal(wc$statistic, unname(cb$coefficients["z"]^2 / vcov(cb)["z", "z"]), tolerance = 1e-8)
  expect_error(wald_test(cpb(y ~ x + z, dc, truncated = FALSE, se = "none"), terms = "z"), "no covariance")
  expect_error(anova(cb, cb), "not nested")
  c0 <- cpb(y ~ x, dc, truncated = FALSE); c1 <- cpb(y ~ x + z, dc, truncated = FALSE)
  ac <- anova(c1, c0)
  expect_s3_class(ac, "anova")
  expect_equal(ac$Chisq[2L], 2 * (c1$loglik - c0$loglik), tolerance = 1e-10)
  expect_identical(ac$`Chi Df`[2L], 1)
  expect_equal(ac$`Pr(>Chisq)`[2L], pchisq(ac$Chisq[2L], 1, lower.tail = FALSE))
  expect_error(anova(c0, cpb(y ~ x + z, dc, truncated = FALSE, offset = rep(0.1, 250))), "share their support, offset")
  expect_error(anova(c0, suppressWarnings(cpb(y ~ x + z, dc, truncated = FALSE, support = "floor"))), "King's support")
  expect_error(anova(c0, count_reg(y ~ x + z, dc, family = "poisson", se = "none")), "same class, family")
})
