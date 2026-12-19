## Conditioning on a positive count when the rate is near zero. A unit whose positive counts are
## all ones drives its rate toward zero, where 1 - P(0) cannot be had by subtraction.

test_that("the zero-truncated distribution of every family is a distribution at rates near zero", {
  th <- list(poisson = NA_real_, negbin = 2, compois = 11, mpcmp = 2, genpois = -0.2, gammacount = 2,
             doublepois = 2, hyperpois = 0.5, ewp3 = c(0.5, 0.5), ewp2 = 0.5)
  for (f in names(th)) for (mu in c(1e-4, 1e-9, 1e-14)) {
    fam <- underdisp:::.count_fam(f)
    v <- underdisp:::.zt_vec(fam, mu, th[[f]], 20L)
    expect_equal(sum(v), 1, tolerance = 1e-8, info = paste(f, mu))
    expect_equal(v[1], 0, info = paste(f, mu))
    expect_gt(v[2], 0.9999)
    m <- underdisp:::.zt_mean(fam, mu, th[[f]])
    expect_equal(m, sum(0:20 * v), tolerance = 1e-6, info = paste(f, mu))
    expect_equal(underdisp:::.zt_logq(fam, mu, th[[f]]), log(underdisp:::.zt_q(fam, mu, th[[f]])), tolerance = 1e-6, info = paste(f, mu))
  }
})

test_that("away from the limit the conditioning is the plain division", {
  for (f in c("poisson", "negbin", "compois")) {
    fam <- underdisp:::.count_fam(f); th <- if (f == "poisson") NA_real_ else 2
    for (mu in c(0.01, 0.7, 4)) {
      p <- fam$pvec(mu, th, 30L)
      expect_equal(underdisp:::.zt_vec(fam, mu, th, 30L)[-1], p[-1] / (1 - p[1]), tolerance = 1e-12)
      expect_equal(underdisp:::.zt_logq(fam, mu, th), log1p(-fam$p0(mu, th)), tolerance = 1e-12)
      expect_equal(underdisp:::.zt_mean(fam, mu, th), fam$meanfun(mu, th) / (1 - fam$p0(mu, th)), tolerance = 1e-12)
    }
  }
})

test_that("a zero-truncated row of a pmf matrix at a rate near zero keeps its distribution", {
  P <- rbind(c(1 - 3e-15, 3e-15, 0, 0), c(0.5, 0.3, 0.15, 0.05), c(1, 0, 0, 0))
  Z <- underdisp:::.zt_rows(P)
  expect_equal(Z[1, ], c(0, 1, 0, 0), tolerance = 1e-10)
  expect_equal(Z[2, ], c(0, 0.6, 0.3, 0.1), tolerance = 1e-12)
  expect_true(all(is.na(Z[3, ])))                 # no positive probability left: no distribution
})

test_that("the in-sample log score of a fixed-effects hurdle COM-Poisson is its log-likelihood per row", {
  skip_on_cran()
  set.seed(11); G <- 14; Tt <- 12
  d <- data.frame(id = factor(rep(seq_len(G), each = Tt)), x = rnorm(G * Tt))
  d$y <- rpois(G * Tt, exp(0.6 + 0.3 * d$x)) * rbinom(G * Tt, 1, 0.7)
  for (u in 1:3) { i <- d$id == u; d$y[i] <- rep(c(1L, 0L), length.out = sum(i)) }   # three units whose positive counts are all ones
  h <- suppressWarnings(hurdle_count(y ~ x, data = d, family = "compois", participation = ~ x, fe = "id", part_fe = "id", se = "none"))
  s <- suppressWarnings(score(h))
  expect_equal(unname(s["logscore"]), -h$loglik / nrow(d), tolerance = 1e-6)
  it <- predict(h, type = "intensity")
  expect_true(all(it[d$id %in% 1:3] >= 1 - 1e-8))
  expect_true(all(it >= 1 - 1e-8))
})

test_that("the Katz family's mean of the positive counts holds at rates near zero", {
  for (delta in c(0.5, 1, 1.5, 5)) for (lam in c(1e-4, 1e-7, 1e-9, 1e-11, 1e-13, 1e-15)) {
    P <- underdisp:::gec_pmf_cpp(lam, delta, 400L, 500L)[1, ]
    exact <- sum(0:400 * P) / sum(P[-1])
    expect_equal(underdisp:::.gec_zt_mean(lam, delta, 500L), exact, tolerance = 1e-7, info = paste(delta, lam))
    expect_gte(underdisp:::.gec_zt_mean(lam, delta, 500L), 1 - 1e-10)
  }
  ## away from the limit it is the plain division
  for (lam in c(0.05, 1, 6)) {
    p0 <- underdisp:::gec_pmf_cpp(lam, 0.7, 0L, 500L)[, 1]
    expect_identical(underdisp:::.gec_zt_mean(lam, 0.7, 500L), underdisp:::gec_mean_cpp(lam, 0.7, 500L) / (1 - p0))
  }
})

test_that("a hurdle Katz fit with units whose positive counts are all ones predicts positive-count means of at least one", {
  skip_on_cran()
  set.seed(12); G <- 10; Tt <- 12
  d <- data.frame(id = factor(rep(seq_len(G), each = Tt)), x = rnorm(G * Tt))
  d$y <- rpois(G * Tt, exp(0.8 + 0.3 * d$x)) * rbinom(G * Tt, 1, 0.7)
  for (u in 1:3) { i <- d$id == u; d$y[i] <- rep(c(1L, 0L), length.out = sum(i)) }
  h <- suppressWarnings(hurdle_gec(y ~ x + id, data = d, participation = ~ x))
  it <- suppressWarnings(predict(h, type = "intensity"))
  expect_true(all(is.finite(it)))
  expect_true(all(it >= 1 - 1e-8))
  s <- suppressWarnings(score(h))
  expect_true(all(is.finite(s)))
})

## A small 1 - P(0) does not mean a small rate. The negative binomial at a size near zero, the generalized
## Poisson at a small rate and the Katz family above delta = 1 keep their positive counts spread out.

test_that("1 - P(0) of the negative binomial is pnbinom's upper tail at every size", {
  fam <- underdisp:::.count_fam("negbin")
  for (size in c(1e-100, 1e-12, 1e-8, 1e-3, 0.5, 2, 1e6)) for (mu in c(1e-9, 1e-3, 0.5, 2, 50, 1e4)) {
    ref <- stats::pnbinom(0, size = size, mu = mu, lower.tail = FALSE, log.p = TRUE)
    expect_equal(underdisp:::.zt_logq(fam, mu, size), ref, tolerance = 1e-10, info = paste(size, mu))
    expect_equal(underdisp:::.zt_mean(fam, mu, size), mu / exp(ref), tolerance = 1e-10, info = paste(size, mu))
  }
  ## the positive counts at a size near zero: the logarithmic series with p = mu / (mu + size), not a point mass
  v <- underdisp:::.zt_vec(fam, 2, 1e-8, 2000L); k <- 1:2000; p <- 2 / (2 + 1e-8)
  expect_equal(v[-1], stats::dnbinom(k, size = 1e-8, mu = 2) / stats::pnbinom(0, size = 1e-8, mu = 2, lower.tail = FALSE),
               tolerance = 1e-10)
  expect_lt(v[2], 0.1)
})

test_that("a zero-truncated negative binomial fit is the maximum of the dnbinom / pnbinom likelihood", {
  skip_on_cran()
  for (seed in 1:4) {
    set.seed(seed); n <- 300; x <- rnorm(n)
    y <- rnbinom(4 * n, size = 0.4, mu = exp(0.5 + 0.4 * rep(x, 4))); keep <- which(y > 0)[seq_len(n)]
    d <- data.frame(y = y[keep], x = rep(x, 4)[keep])
    nll <- function(p) { mu <- exp(p[1] + p[2] * d$x); s <- exp(p[3])
      -sum(stats::dnbinom(d$y, size = s, mu = mu, log = TRUE) -
           stats::pnbinom(0, size = s, mu = mu, lower.tail = FALSE, log.p = TRUE)) }
    ref <- suppressWarnings(stats::optim(c(0, 0, 0), nll, method = "BFGS", control = list(reltol = 1e-12, maxit = 1000)))
    f <- suppressWarnings(count_reg(y ~ x, data = d, family = "negbin", truncated = TRUE, se = "none"))
    expect_equal(f$loglik, -nll(c(coef(f), log(f$theta))), tolerance = 1e-8, info = seed)   # the reported value is the likelihood
    expect_lte(f$loglik, -ref$value + 1e-4 * abs(ref$value))                                # and not above its maximum
    expect_gte(f$loglik, -ref$value - 1e-4)
  }
})

test_that("the positive counts of a generalized Poisson at a small rate follow the Borel law", {
  fam <- underdisp:::.count_fam("genpois")
  for (lam in c(0.5, 0.9, 0.95)) for (mu in c(1e-5, 1e-8, 1e-12)) {
    expect_equal(unname(underdisp:::.zt_mean(fam, mu, lam)), 1 / (1 - lam), tolerance = 1e-4, info = paste(lam, mu))
    expect_equal(underdisp:::.zt_vec(fam, mu, lam, 200L), underdisp:::.borel_pmf(lam, 200L), tolerance = 1e-4)
  }
  expect_equal(sum(underdisp:::.borel_pmf(0.5, 5000L)), 1, tolerance = 1e-8)
  ## no jump across the old switch at 1 - P(0) = 1e-6
  m <- unname(underdisp:::.zt_mean(fam, c(0.9e-5, 1.1e-5), 0.9))
  expect_equal(m[1], m[2], tolerance = 1e-4)
})

test_that("1 - P(0) of the gamma-count is the sum of its positive probabilities", {
  fam <- underdisp:::.count_fam("gammacount")
  for (a in c(0.3, 1, 2.5)) for (mu in c(1e-9, 1e-4, 0.3, 3)) {
    K <- 400L
    expect_equal(exp(underdisp:::.zt_logq(fam, mu, a)), sum(fam$pvec(mu, a, K)[-1]), tolerance = 1e-9, info = paste(a, mu))
  }
})

test_that("fitted() of a hurdle fit is its predicted response", {
  skip_on_cran()
  set.seed(13); G <- 10; Tt <- 12
  d <- data.frame(id = factor(rep(seq_len(G), each = Tt)), x = rnorm(G * Tt))
  d$y <- rpois(G * Tt, exp(0.6 + 0.3 * d$x)) * rbinom(G * Tt, 1, 0.7)
  for (u in 1:3) { i <- d$id == u; d$y[i] <- rep(c(1L, 0L), length.out = sum(i)) }
  for (fm in c("poisson", "genpois", "negbin")) {
    h <- suppressWarnings(hurdle_count(y ~ x, data = d, family = fm, participation = ~ x, fe = "id", se = "none"))
    expect_equal(unname(fitted(h)), unname(suppressWarnings(predict(h, type = "response"))), tolerance = 1e-8, info = fm)
  }
  h <- suppressWarnings(hurdle_gec(y ~ x + id, data = d, participation = ~ x))
  expect_equal(unname(fitted(h)), unname(suppressWarnings(predict(h, type = "response"))), tolerance = 1e-8)
})

test_that("the Katz family above delta = 1 at a small rate: mean, 1 - P(0) and a cut table", {
  for (delta in c(1, 1.5, 5, 20)) for (lam in c(1e-4, 1e-9, 1e-12)) {
    expect_equal(underdisp:::gec_mean_cpp(lam, delta, 5000L), lam, tolerance = 1e-12, info = paste(delta, lam))
    q <- underdisp:::.gec_ztq(lam, delta, 5000L)
    ref <- if (delta == 1) stats::ppois(0, lam, lower.tail = FALSE) else
      stats::pnbinom(0, size = lam / (delta - 1), mu = lam, lower.tail = FALSE)
    expect_equal(q, ref, tolerance = 1e-10, info = paste(delta, lam))
    expect_equal(underdisp:::.gec_zt_mean(lam, delta, 5000L), lam / ref, tolerance = 1e-10, info = paste(delta, lam))
    ## a table cut at three counts holds the conditional probabilities of those counts, not a renormalized row
    Z <- underdisp:::.zt_rows(underdisp:::gec_pmf_cpp(lam, delta, 3L, 5000L), q)
    full <- if (delta == 1) stats::dpois(1:3, lam) / ref else stats::dnbinom(1:3, size = lam / (delta - 1), mu = lam) / ref
    expect_equal(Z[1, -1], full, tolerance = 1e-8, info = paste(delta, lam))
  }
})
