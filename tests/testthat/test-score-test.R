## score_test(): the paired test of two forecasts' mean scores.

st_data <- function(units = 30, periods = 8, seed = 91) {
  set.seed(seed)
  d <- expand.grid(year = 2001:(2000 + periods), id = seq_len(units))
  d$x <- rnorm(nrow(d)); d$y <- rnbinom(nrow(d), mu = exp(0.9 + 0.4 * d$x + rnorm(units, 0, 0.4)[d$id]), size = 2)
  d
}
st_fits <- function(d, ...) {
  folds <- rep(1:4, length.out = nrow(d))
  list(a = cv_score(function(tr) count_reg(y ~ x, tr, "negbin", se = "none"), d, folds = folds, unit = "id", time = "year", ...),
       b = cv_score(function(tr) count_reg(y ~ x, tr, "poisson", se = "none"), d, folds = folds, unit = "id", time = "year", ...))
}

test_that("the test's variances are the standard ones", {
  skip_on_cran()
  skip_if_not_installed("sandwich")
  d <- st_data(); f <- st_fits(d); dd <- f$a$rps_i - f$b$rps_i; m <- lm(dd ~ 1); n <- nrow(d)
  t0 <- score_test(f$a, f$b)
  expect_s3_class(t0, "ud_score_test")
  tt <- t.test(dd)
  expect_equal(t0$statistic, unname(tt$statistic), tolerance = 1e-10); expect_equal(t0$p.value, tt$p.value, tolerance = 1e-10)
  expect_equal(t0$difference, mean(dd)); expect_equal(t0$mean_a, f$a$rps); expect_equal(t0$mean_b, f$b$rps)
  cl <- function(...) sqrt(sandwich::vcovCL(m, ..., type = "HC0", cadjust = TRUE)[1, 1])
  tu <- score_test(f$a, f$b, vcov = "unit")
  expect_equal(tu$se, cl(cluster = d$id), tolerance = 1e-10); expect_identical(tu$n_clusters, 30L); expect_identical(tu$df, 29)
  expect_equal(tu$p.value, 2 * pt(-abs(mean(dd) / tu$se), 29), tolerance = 1e-10)
  ty <- score_test(f$a, f$b, vcov = "time")
  expect_equal(ty$se, cl(cluster = d$year), tolerance = 1e-10); expect_identical(ty$n_clusters, 8L)
  t2 <- score_test(f$a, f$b, vcov = "twoway")
  expect_equal(t2$se, cl(cluster = d[, c("id", "year")], multi0 = FALSE), tolerance = 1e-10); expect_identical(t2$df, 7)
  ## HAC: the equal-weight (truncated-kernel) long-run variance of the mean of the period means (a balanced panel),
  ## times the Harvey-Leybourne-Newbold factor; the declining Newey-West weights where that is not positive
  ## (on a panel of 14 periods: a variance with lags needs four periods for each lag and one more)
  d14 <- st_data(20, 14, 93); f14 <- st_fits(d14); dd14 <- f14$a$rps_i - f14$b$rps_i
  pm <- as.numeric(tapply(dd14, d14$year, mean)); mp <- lm(pm ~ 1)
  for (L in 1:2) {
    th <- score_test(f14$a, f14$b, vcov = "hac", lag = L)
    v <- sandwich::kernHAC(mp, kernel = "Truncated", bw = L, prewhite = FALSE, adjust = FALSE)[1, 1]
    if (v <= 0) v <- sandwich::NeweyWest(mp, lag = L, prewhite = FALSE, adjust = FALSE)[1, 1]
    ## the factor of Harvey, Leybourne and Newbold (1997) for h = L + 1 steps: n / (n + 1 - 2h + h(h - 1) / n)
    h <- L + 1
    expect_equal(th$se, sqrt(v * 14 / (14 + 1 - 2 * h + h * (h - 1) / 14)), tolerance = 1e-10)
    expect_identical(th$df, 13); expect_equal(th$p.value, 2 * pt(-abs(th$statistic), 13))
  }
  ## without lags it is the variance clustered by period
  expect_equal(score_test(f$a, f$b, vcov = "hac", lag = 0)[c("se", "df", "p.value")], ty[c("se", "df", "p.value")])
  expect_identical(score_test(f$a, f$b, vcov = "hac")$lag, 0L)
  ## groupings passed by hand, per row of the data, give the same
  expect_equal(score_test(f$a, f$b, vcov = "unit", unit = d$id)$se, tu$se)
  expect_output(print(tu), "clustered by unit, 30 clusters"); expect_output(print(tu), "K-fold")
  ## other scores, where both forecasts hold them
  g <- st_fits(d, scores = c("dss", "brier"), event = "zero")
  expect_equal(score_test(g$a, g$b, score = "logscore")$difference, mean(g$a$logscore_i - g$b$logscore_i))
  expect_equal(score_test(g$a, g$b, score = "brier")$difference, mean(g$a$forecast$rows$brier - g$b$forecast$rows$brier))
  expect_error(score_test(f$a, f$b, score = "dss"), "does not hold the score")
})

test_that("rolling-origin results, forecast tables, weights and the refusals", {
  d <- st_data(20, 8, 92)
  ra <- cv_score(function(tr) count_reg(y ~ x, tr, "negbin", se = "none"), d, design = "rolling", time = "year", initial = 4, horizon = 2, unit = "id")
  rb <- cv_score(function(tr) count_reg(y ~ x, tr, "poisson", se = "none"), d, design = "rolling", time = "year", initial = 4, horizon = 2, unit = "id")
  ## two periods ahead: one lag by default, which three scored periods cannot support
  expect_error(score_test(ra, rb, vcov = "hac"), "needs 8 scored periods or more")
  th <- score_test(ra, rb, vcov = "hac", lag = 0)
  expect_identical(th$lag, 0L); expect_identical(th$n_clusters, 3L); expect_equal(th$n, 60); expect_false(th$kfold)
  expect_output(print(th), "HAC over 3 periods, 0 lags")
  ## two held-out forecast tables
  tr <- d[d$year <= 2006, ]; te <- d[d$year > 2006, ]
  fa <- score(count_reg(y ~ x, tr, "negbin", se = "none"), newdata = te, detail = TRUE)
  fb <- score(count_reg(y ~ x, tr, "poisson", se = "none"), newdata = te, detail = TRUE)
  tt <- score_test(fa, fb, vcov = "unit", unit = te$id)
  expect_equal(tt$difference, mean(fa$rows$rps - fb$rows$rps)); expect_identical(tt$n_clusters, 20L)
  ## a weight of w is w copies of the row
  w <- rep(1:2, length.out = nrow(te)); rep_te <- te[rep(seq_len(nrow(te)), w), ]
  wa <- score(count_reg(y ~ x, tr, "negbin", se = "none"), newdata = te, weights = w, detail = TRUE)
  wb <- score(count_reg(y ~ x, tr, "poisson", se = "none"), newdata = te, weights = w, detail = TRUE)
  ca <- score(count_reg(y ~ x, tr, "negbin", se = "none"), newdata = rep_te, detail = TRUE)
  cb <- score(count_reg(y ~ x, tr, "poisson", se = "none"), newdata = rep_te, detail = TRUE)
  expect_equal(score_test(wa, wb)[c("difference", "se", "statistic")], score_test(ca, cb)[c("difference", "se", "statistic")], tolerance = 1e-10)
  expect_equal(score_test(wa, wb, vcov = "unit", unit = te$id)$se, score_test(ca, cb, vcov = "unit", unit = rep_te$id)$se, tolerance = 1e-10)
  ## refusals
  expect_error(score_test(fa, score(count_reg(y ~ x, tr, "poisson", se = "none"), newdata = te[-1, ], detail = TRUE)), "not of the same rows")
  expect_error(score_test(score(count_reg(y ~ x, tr, "poisson", se = "none"), detail = TRUE), fb), "in-sample forecast table")
  expect_error(score_test(fa, fb, vcov = "unit"), "needs 'unit'")
  expect_error(score_test(fa, fb, vcov = "hac", time = te$year, lag = 5), "scored periods or more")
  expect_error(score_test(fa, 1), "must be a cv_score")
  expect_error(score_test(wa, fb), "different frequency weights")
  te2 <- te; te2$y <- rev(te2$y)
  expect_error(score_test(fa, score(count_reg(y ~ x, tr, "poisson", se = "none"), newdata = te2, detail = TRUE)), "different counts")
})
