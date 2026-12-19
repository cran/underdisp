## The ranked probability score over the whole support (score(), cv_score(),
## compare_models(), compare_dispersion()), and the cut sum that `kmax` gives.

## the RPS of counts y under a Poisson with mean mu, summed to K
rps_pois <- function(y, mu, K) {
  Fk <- stats::ppois(0:K, mu)
  mean(vapply(y, function(v) sum((Fk - (v <= 0:K))^2), numeric(1)))
}

test_that("the default RPS sums over the whole support (Poisson, by hand)", {
  set.seed(11); d <- data.frame(y = rpois(150, 2.5))
  f <- count_reg(y ~ 1, d, family = "poisson", se = "none")
  mu <- mean(d$y)
  full <- rps_pois(d$y, mu, 400)
  cut  <- rps_pois(d$y, mu, max(d$y))
  expect_gt(full, cut)                                   # the tail beyond the largest count has mass
  expect_equal(score(f)[["rps"]], full, tolerance = 1e-9)
  ## a number stops the sum there: the rule before 0.3.0 at the largest count
  expect_equal(score(f, kmax = max(d$y))[["rps"]], cut, tolerance = 1e-9)
  ## the log score does not depend on kmax
  expect_identical(score(f)[["logscore"]], score(f, kmax = max(d$y))[["logscore"]])
  expect_equal(score(f)[["logscore"]], -mean(stats::dpois(d$y, mu, log = TRUE)), tolerance = 1e-10)
})

test_that("the default RPS is the CRPS of the forecast (scoringRules)", {
  skip_if_not_installed("scoringRules")
  set.seed(12); d <- data.frame(y = rpois(120, 4), x = rnorm(120))
  fp <- count_reg(y ~ x, d, family = "poisson", se = "none")
  expect_equal(score(fp)[["rps"]], mean(scoringRules::crps_pois(d$y, fp$mu)), tolerance = 1e-7)
  d$y2 <- stats::rnbinom(120, mu = 4, size = 1.5)
  fn <- count_reg(y2 ~ x, d, family = "negbin", se = "none")
  ## scoringRules' negative binomial CRPS needs the hypergeo package: the sum by hand here
  by_hand <- mean(mapply(function(v, m) sum((stats::pnbinom(0:5000, mu = m, size = fn$theta) - (v <= 0:5000))^2),
                         d$y2, fn$mu))
  expect_equal(score(fn)[["rps"]], by_hand, tolerance = 1e-7)
})

test_that("a kmax far above the support's bulk gives the default RPS in every class (quick)", {
  set.seed(13); n <- 200; x <- rnorm(n)
  d <- data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
  same <- function(fit) {
    a <- score(fit); b <- score(fit, kmax = 600)
    expect_equal(a[["rps"]], b[["rps"]], tolerance = 1e-8)
    expect_identical(a[["logscore"]], b[["logscore"]])
    expect_gte(a[["rps"]], score(fit, kmax = max(d$y))[["rps"]] - 1e-12)   # the tail only adds
  }
  same(cpb(y ~ x, d, truncated = FALSE, se = "none"))
  same(count_reg(y ~ x, d, "negbin", se = "none"))
  same(gec(y ~ x, d, se = "none"))
})

test_that("a kmax far above the support's bulk gives the default RPS in every class", {
  skip_on_cran()
  set.seed(14); n <- 300; x <- rnorm(n); z <- rnorm(n); u <- factor(sample(10, n, replace = TRUE))
  d  <- data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x, z = z, u = u)
  yh <- ifelse(rbinom(n, 1, plogis(0.3 + 0.6 * z)) == 1, 0L, 1L + rpois(n, exp(0.6 + 0.4 * x)))
  dh <- data.frame(y = yh, x = x, z = z, u = u)
  same <- function(fit) expect_equal(score(fit)[["rps"]], score(fit, kmax = 600)[["rps"]], tolerance = 1e-8)
  same(cpb_fe(y ~ x, d, fe = "u", se = "none"))
  same(hurdle_cpb(y ~ x, dh, participation = ~ z, se = "none"))
  same(zi_cpb(y ~ x, dh, zero = ~ z, se = "none"))
  same(hurdle_count(y ~ x, dh, "negbin", participation = ~ z))
  same(zi_count(y ~ x, dh, "poisson", zero = ~ z))
  same(hurdle_gec(y ~ x, dh, participation = ~ z, se = "none"))
  for (fam in c("compois", "genpois", "gammacount", "hyperpois"))
    same(count_reg(y ~ x, d, fam, se = "none"))
})

test_that("a CPB's RPS ends at its ceiling", {
  set.seed(15); d <- data.frame(y = rcpb(300, 3, 0.5, truncated = FALSE))
  f <- cpb(y ~ 1, d, truncated = FALSE, se = "none")
  top <- ceiling(max(underdisp:::.cpb_rate(f)) / (1 - f$alpha))
  ## the sum to the ceiling is the whole sum, and nothing lies beyond it
  expect_equal(score(f)[["rps"]], score(f, kmax = top)[["rps"]], tolerance = 1e-12)
  expect_equal(score(f)[["rps"]], score(f, kmax = top + 50)[["rps"]], tolerance = 1e-12)
})

test_that("held-out and cross-validated scores use the whole support", {
  set.seed(16); n <- 240; x <- rnorm(n)
  d <- data.frame(y = rpois(n, exp(0.8 + 0.3 * x)), x = x)
  tr <- d[1:160, ]; te <- d[161:240, ]
  f <- count_reg(y ~ x, tr, "poisson", se = "none")
  mu <- as.numeric(exp(cbind(1, te$x) %*% f$coefficients))
  Fk <- function(m) stats::ppois(0:400, m)
  by_hand <- mean(mapply(function(v, m) sum((Fk(m) - (v <= 0:400))^2), te$y, mu))
  expect_equal(score(f, newdata = te)[["rps"]], by_hand, tolerance = 1e-9)

  folds <- rep(1:4, length.out = n)
  fitfun <- function(dd) count_reg(y ~ x, dd, "poisson", se = "none")
  cv  <- cv_score(fitfun, d, folds = folds)
  cvk <- cv_score(fitfun, d, folds = folds, kmax = 600)
  expect_equal(cv$rps_i, cvk$rps_i, tolerance = 1e-8)
  expect_identical(cv$logscore_i, cvk$logscore_i)
  ## a fold's rows score as score(newdata = ) scores them
  f1 <- fitfun(d[folds != 1, ])
  expect_equal(mean(cv$rps_i[folds == 1]), score(f1, newdata = d[folds == 1, ])[["rps"]], tolerance = 1e-10)
})

test_that("cv_score() scores no row when no fold can be fitted", {
  d <- data.frame(y = rpois(40, 2))
  expect_warning(expect_warning(cv <- cv_score(function(dd) stop("no fit"), d, k = 2), "no fit"), "no fit")
  expect_identical(cv$n_scored, 0L)
})

test_that("the comparison tables report the whole-support RPS", {
  skip_on_cran()
  set.seed(17); n <- 150; x <- rnorm(n)
  d <- data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
  fp <- count_reg(y ~ x, d, "poisson", se = "none")
  fn <- count_reg(y ~ x, d, "negbin", se = "none")
  cm <- suppressWarnings(compare_models(poisson = fp, negbin = fn))
  expect_equal(cm[["rps"]], c(score(fp)[["rps"]], score(fn)[["rps"]]), tolerance = 1e-12)
  cd <- suppressWarnings(compare_dispersion(y ~ x, d))$table
  expect_equal(cd["Poisson", "rps"], score(fp)[["rps"]], tolerance = 1e-6)      # glm's fit against count_reg's
  expect_equal(cd["Poisson", "logscore"], score(fp)[["logscore"]], tolerance = 1e-6)
})

test_that("a sum stopped by the size cap is reported", {
  ## a long-tailed negative binomial and a cap of 60 cells per row
  y <- c(0L, 3L, 9L); n <- length(y)
  pmf <- function(K) list(y = y, P = t(vapply(c(5, 20, 60), function(m) stats::dnbinom(0:K, mu = m, size = 0.4),
                                             numeric(K + 1))))
  s <- underdisp:::.ud_scores(pmf, max(y), cells = 60 * n)
  expect_gt(s$left, 1e-9)
  expect_lte(s$K, 59L)
  expect_warning(underdisp:::.ud_scores_warn(s), "summed to the count")
  ## without the cap the sum runs out, and it is larger
  s0 <- underdisp:::.ud_scores(pmf, max(y))
  expect_identical(s0$left, 0)
  expect_true(all(s0$rps_i >= s$rps_i))
  ## full = FALSE is the sum to the largest count
  cut <- underdisp:::.ud_scores(pmf, max(y), full = FALSE)
  expect_identical(cut$K, 9L)
  expect_true(all(cut$rps_i <= s0$rps_i))
})
