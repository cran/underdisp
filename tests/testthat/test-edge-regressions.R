## Edge cases of the count families, the nested tests, the model methods and the scoring tables.

test_that("anova() refuses fits with different offsets, and terms of one name with different values", {
  set.seed(41); n <- 300
  d <- data.frame(x = rnorm(n), z = rnorm(n), e = runif(n, 0.5, 4)); d$y <- rpois(n, d$e * exp(0.2 + 0.3 * d$x))
  d$le <- log(d$e)
  a <- count_reg(y ~ x, d, family = "poisson", offset = "le"); b <- count_reg(y ~ x + z, d, family = "poisson", offset = "le")
  b0 <- count_reg(y ~ x + z, d, family = "poisson")
  expect_error(anova(a, b0), "different offsets")
  g1 <- stats::glm(y ~ x + offset(le), poisson(), d); g2 <- stats::glm(y ~ x + z + offset(le), poisson(), d)
  expect_equal(anova(a, b)$Chisq[2], as.numeric(2 * (logLik(g2) - logLik(g1))), tolerance = 1e-6)
  d2 <- d; d2$x <- d2$x^2
  expect_error(anova(a, count_reg(y ~ x + z, d2, family = "poisson", offset = "le")), "different values")
  for (fm in c("negbin", "genpois"))
    expect_error(anova(count_reg(y ~ x, d, family = fm, offset = "le", se = "none"),
                       count_reg(y ~ x + z, d, family = fm, se = "none")), "different offsets")
})

test_that("wald_test(terms = ) works on a fixed-effects CPB fit, and refuses 'terms' with 'coefs'", {
  skip_on_cran()
  set.seed(42); G <- 30; Tt <- 6
  d <- data.frame(id = rep(seq_len(G), each = Tt), x = rnorm(G * Tt), z = rnorm(G * Tt))
  d$y <- rbinom(G * Tt, 6, plogis(-0.3 + 0.4 * d$x + rnorm(G)[d$id] * 0.3))
  f <- suppressWarnings(cpb_fe(y ~ x + z, data = d, fe = "id", truncated = FALSE, se = "bootstrap", B = 30))
  w1 <- wald_test(f, terms = "z"); w2 <- wald_test(f, coefs = "z")
  expect_equal(w1$statistic, w2$statistic)
  expect_error(wald_test(f, terms = "x", coefs = "z"), "not both")
})

test_that("the RPS of a Katz fit above delta = 1 is a number when the sum passes max.support", {
  P <- underdisp:::.gec_pmf_k(c(0.2, 0.4), 1.6, 200L, 60L)
  expect_equal(dim(P), c(2L, 201L)); expect_false(anyNA(P)); expect_true(all(P[, 62:201] == 0))
  expect_equal(P[, 1:61], underdisp:::gec_pmf_cpp(c(0.2, 0.4), 1.6, 60L, 60L))
  skip_on_cran()
  ## held-out rows with a larger mean than the training rows: the Katz forecast above delta = 1 is a negative binomial
  set.seed(61); n <- 400; x <- runif(n, -1, 1)
  d <- data.frame(x = x, y = rnbinom(n, mu = exp(0.5 + 1.2 * x), size = exp(0.5 + 1.2 * x) / 0.6))
  g <- suppressWarnings(gec(y ~ x, d, truncated = FALSE, se = "none"))
  expect_gt(g$delta, 1)
  rps_nb <- function(y, mu, delta, K = 2e5) { k <- 0:K
    lo <- stats::pnbinom(k, mu = mu, size = mu / (delta - 1)); up <- stats::pnbinom(k, mu = mu, size = mu / (delta - 1), lower.tail = FALSE)
    sum(lo[k < y]^2) + sum(up[k >= y]^2) }
  for (xm in c(2.5, 3.2, 3.6)) {
    nd <- data.frame(x = c(0, 0.5, xm)); mus <- as.numeric(exp(coef(g)[1] + coef(g)[2] * nd$x)); nd$y <- c(1, 3, round(mus[3]))
    s <- suppressWarnings(score(g, newdata = nd, detail = TRUE))
    expect_equal(s$rows$rps, mapply(rps_nb, nd$y, mus, g$delta), tolerance = 1e-5, info = xm)
  }
})

test_that("model.frame() takes the rows of a two-part fit with a missing value in its second equation", {
  set.seed(44); n <- 250
  d <- data.frame(x = rnorm(n), z = rnorm(n)); d$y <- rbinom(n, 1, plogis(0.5 + 0.6 * d$z)) * (1 + rpois(n, exp(0.2 + 0.3 * d$x)))
  d$z[c(3, 40)] <- NA
  h <- hurdle_count(y ~ x, d, family = "poisson", participation = ~ z, se = "none")
  mf <- model.frame(h)
  expect_equal(nrow(mf), n - 2L)
  expect_equal(nrow(model.matrix(h)), n - 2L)
  zc <- suppressWarnings(zi_count(y ~ x, d, family = "poisson", zero = ~ z, se = "none"))
  expect_equal(nrow(model.frame(zc, "zero")), n - 2L)
})

test_that("the gamma-count's support reaches its tail at a small alpha", {
  skip_on_cran()
  fam <- underdisp:::.count_fam("gammacount")
  for (a in c(0.005, 0.01, 0.02, 0.1)) for (mu in c(0.5, 3)) {
    K <- fam$kmax(mu, a)
    expect_equal(sum(fam$pvec(mu, a, K)), 1, tolerance = 1e-10, info = paste(a, mu))
    ## E(Y) = sum over k >= 1 of P(Y >= k), each a gamma probability
    expect_equal(unname(fam$meanfun(mu, a)), sum(stats::pgamma(a * mu, shape = a * seq_len(200000))), tolerance = 1e-8,
                 info = paste(a, mu))
  }
  expect_equal(sum(dgammacount(0:5000, 2, alpha = 0.01)), 1, tolerance = 1e-10)
})

test_that("the mean-parameterized COM-Poisson and hyper-Poisson have the mean they are given at small means", {
  for (f in c("mpcmp", "hyperpois")) {
    fam <- underdisp:::.count_fam(f)
    for (mu in c(1e-4, 1e-7, 1e-10)) for (th in c(0.5, 2))
      expect_equal(sum(0:60 * fam$pvec(mu, th, 60L)) / mu, 1, tolerance = 1e-7, info = paste(f, mu, th))
  }
})

test_that("counts above the fitted range are refused by name", {
  d <- data.frame(y = c(2e8, 3e8, 1e8, 5e8), x = 1:4)
  expect_error(count_reg(y ~ x, d, family = "poisson"), "above 1e8")
})

test_that("a hurdle CPB or Katz fit drops an unused factor level and names a level without positive counts", {
  skip_on_cran()
  set.seed(45); n <- 300
  d <- data.frame(x = rnorm(n), f = factor(sample(c("a", "b"), n, TRUE), levels = c("a", "b", "unused")))
  d$y <- rbinom(n, 1, 0.7) * (1 + rpois(n, exp(0.2 + 0.2 * d$x)))
  expect_no_error(h <- suppressWarnings(hurdle_gec(y ~ x + f, data = d, se = "none")))
  expect_length(fitted(h), n)
  expect_no_error(suppressWarnings(hurdle_cpb(y ~ x + f, data = d, se = "none")))
  d$f <- as.character(d$f); d$f[which(d$y == 0)[1:5]] <- "c"; d$f <- factor(d$f)
  expect_error(suppressWarnings(hurdle_gec(y ~ x + f, data = d, se = "none")), "no row with a positive count")
})

test_that("ceiling_influence() refuses missing values in 'by'", {
  skip_on_cran()
  set.seed(46); n <- 120; x <- rnorm(n)
  d <- data.frame(y = rbinom(n, 5, plogis(0.3 + 0.4 * x)), x = x, g = rep(1:20, 6)); d$g[7] <- NA
  f <- suppressWarnings(cpb(y ~ x, data = d, truncated = FALSE, se = "none"))
  expect_error(ceiling_influence(f, d, by = "g"), "missing values")
})

test_that("a unit with no positive count has a small standard error of its predictions, and the dropped rows are counted", {
  set.seed(4); G <- 25; Tt <- 6
  d <- data.frame(id = factor(rep(seq_len(G), each = Tt)), x = rnorm(G * Tt))
  d$y <- rpois(G * Tt, exp(0.3 + 0.4 * d$x)); d$y[d$id %in% c(3, 11)] <- 0L
  m <- count_reg(y ~ x, d, family = "poisson", fe = "id")
  p <- predict(m, newdata = d, se.fit = TRUE)
  expect_true(all(is.finite(p$se.fit)))
  expect_lt(max(p$se.fit[d$id %in% c(3, 11)]), 1e-3)
  g <- suppressWarnings(stats::glm(y ~ x + id, poisson(), d[!d$id %in% c(3, 11), ]))
  pg <- predict(g, type = "response", se.fit = TRUE)
  expect_equal(unname(p$se.fit[!d$id %in% c(3, 11)]), unname(pg$se.fit), tolerance = 1e-3)
  d$id[c(1, 2)] <- NA
  expect_equal(count_reg(y ~ x, d, family = "poisson", fe = "id")$n_dropped, 2L)
})

test_that("held-out rows with a missing model variable are left out and counted, not a reason to drop a fold", {
  set.seed(61); n <- 400
  d <- data.frame(x = rnorm(n), z = rnorm(n)); d$y <- rpois(n, exp(0.5 + 0.3 * d$x + 0.1 * d$z))
  tr <- d[1:250, ]; te <- d[251:400, ]; te2 <- te; te2$z[c(4, 90)] <- NA
  fit <- count_reg(y ~ x + z, tr, family = "poisson")
  expect_message(s2 <- score(fit, newdata = te2), "2 rows of 'newdata'")
  expect_equal(s2, score(fit, newdata = te[-c(4, 90), ]))
  f2 <- suppressMessages(score(fit, newdata = te2, detail = TRUE))
  expect_identical(f2$kept, setdiff(1:150, c(4, 90))); expect_identical(f2$n_incomplete, 2L)
  ## the calibration tools score the same rows, with or without the incomplete ones in newdata
  c1 <- suppressWarnings(calibration_test(fit, newdata = te[-c(4, 90), ]))
  c2 <- suppressWarnings(suppressMessages(calibration_test(fit, newdata = te2)))
  expect_equal(c2$statistic, c1$statistic); expect_equal(c2$p.value, c1$p.value)
  cl <- rep(1:30, 5)
  c3 <- suppressWarnings(suppressMessages(calibration_test(fit, newdata = te2, cluster = cl)))
  expect_equal(c3$statistic, suppressWarnings(calibration_test(fit, newdata = te[-c(4, 90), ], cluster = cl[-c(4, 90)]))$statistic)
  expect_equal(suppressMessages(pit(fit, newdata = te2))$pit, pit(fit, newdata = te[-c(4, 90), ])$pit)
  ## cv_score(): the folds are kept, the rows counted
  d2 <- d; d2$z[c(10, 200)] <- NA; fo <- rep(1:5, length.out = n)
  expect_warning(cv <- cv_score(function(a) count_reg(y ~ x + z, a, family = "poisson", se = "none"), d2, folds = fo),
                 "2 held-out row")
  expect_identical(cv$n_scored, 398L); expect_identical(cv$n_incomplete, 2L)
  cvc <- cv_score(function(a) count_reg(y ~ x + z, a, family = "poisson", se = "none"), d2[-c(10, 200), ], folds = fo[-c(10, 200)])
  expect_equal(cv$rps, cvc$rps, tolerance = 1e-12); expect_equal(cv$logscore, cvc$logscore, tolerance = 1e-12)
  expect_output(print(cv), "2 held-out rows with a missing value")
  ## a model without z scores every row
  expect_no_warning(cv0 <- cv_score(function(a) count_reg(y ~ x, a, family = "poisson", se = "none"), d2, folds = fo))
  expect_identical(cv0$n_scored, 400L)
})

test_that("a hurdle CPB fit's average effect takes its interval from draws, not from a derivative", {
  skip_on_cran()
  set.seed(62); n <- 300; x <- rnorm(n); z <- rnorm(n)
  d <- data.frame(y = rhurdle_cpb(n, exp(1.2 + 0.4 * x), 0.5, plogis(-0.2 + 0.8 * z)), x = x, z = z)
  h <- suppressMessages(suppressWarnings(hurdle_cpb(y ~ x, d, participation = ~ z, se = "bootstrap", B = 40)))
  a <- suppressMessages(ame(h, "x", d))
  expect_match(a$method, "bootstrap")
  expect_true(is.finite(a$lower) && is.finite(a$upper) && a$lower < a$estimate && a$estimate < a$upper)
  expect_identical(suppressMessages(ame(h, "x", d))$lower, a$lower)       # the same draws every time
  s0 <- .Random.seed; invisible(suppressMessages(ame(h, "x", d))); expect_identical(.Random.seed, s0)
})
