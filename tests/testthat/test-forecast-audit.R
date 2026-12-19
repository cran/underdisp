## Regression tests for the findings of the first audit round of the forecasting tools.

fa_panel <- function(seed = 2) {
  set.seed(seed); pan <- expand.grid(t = c(1990, 1995, 1996, 2001, 2002, 2003, 2010), id = 1:25)
  pan$x <- rnorm(nrow(pan)); pan$y <- rpois(nrow(pan), exp(0.7 + 0.3 * pan$x)); pan
}
fa_pois <- function(tr) count_reg(y ~ x, tr, "poisson", se = "none")

test_that("scores and events that need the whole support are refused with 'kmax'", {
  d <- fa_panel(); f <- fa_pois(d[1:120, ]); te <- d[121:175, ]
  expect_error(score(f, newdata = te, kmax = 12, scores = "dss"), "whole support")
  expect_error(score(f, newdata = te, kmax = 12, scores = "interval"), "whole support")
  expect_error(score(f, newdata = te, kmax = 12, event = "zero"), "whole support")
  expect_error(event_prob(f, ">= 1e2", newdata = te), "'event' must be")
  expect_identical(attr(event_prob(f, ">= 100000", newdata = te), "event"), "y >= 100000")
})

test_that("a forecast that is certain: counted, and kept in the calibration statistic when it missed", {
  ## a table by hand: two ordinary rows and one with all its probability on zero, whose count was 2
  P <- rbind(dpois(0:30, 2), dpois(0:30, 3), c(1, rep(0, 30)))
  s <- list(y = c(1L, 4L, 2L), P = P, logscore_i = -log(pmax(P[cbind(1:3, c(2, 5, 3))], 1e-12)),
            rps_i = rowSums((t(apply(P, 1, cumsum)) - outer(c(1, 4, 2), 0:30, "<="))^2), left = 0)
  fc <- underdisp:::.fc_make(s, c(1, 1, 3), NULL, "dss", heldout = TRUE)
  expect_equal(fc$n_degenerate, 3); expect_equal(fc$n_degenerate_missed, 3); expect_equal(fc$n_outside, 3)   # weighted counts
  expect_true(is.na(fc$rows$dss[3L])); expect_equal(fc$means[["dss"]], mean(fc$rows$dss[1:2]))
  expect_output(print(fc), "missed their count")
  tz <- calibration_test(fc)                                             # Z of the ranked probability score keeps the miss
  mo <- underdisp:::.fc_score_moments(P, "rps")
  expect_equal(tz$statistic, sum(c(1, 1, 3) * (fc$rows$rps - mo$E)) / sqrt(sum(c(1, 1, 3) * mo$V)))
  expect_equal(tz$n, 5); expect_equal(tz$n_dropped, 0)
  ts <- calibration_test(fc, statistic = "Zstar")                        # the standardized form cannot use it
  expect_equal(ts$n, 2); expect_equal(ts$n_dropped, 3); expect_equal(ts$n_missed, 3)
  expect_output(print(ts), "forecasts on one count other than the one observed")
})

test_that("the validation designs' refusals and records", {
  pan <- fa_panel(); pan$tc <- as.character(pan$t)
  expect_error(cv_score(fa_pois, pan, design = "rolling", time = "tc", initial = 3), "sorts as text")
  expect_error(cv_score(fa_pois, pan, time = "nope"), "must name one column")
  expect_error(cv_score(fa_pois, pan, folds = c(NA, rep(1:2, length.out = nrow(pan) - 1))), "missing values")
  r <- cv_score(fa_pois, pan, folds = rep(c(1, 3, 7), length.out = nrow(pan)))
  expect_equal(r$k, 3); expect_output(print(r), "3-fold")               # the folds given, not the default of 'k'
  expect_true(is.finite(cv_score(fa_pois, pan, k = 1, design = "rolling", time = "t", initial = 3)$rps))   # 'k' is unused there
  ## a factor is taken in the order of its levels
  pan$tf <- factor(pan$t)
  expect_equal(cv_score(fa_pois, pan, design = "rolling", time = "tf", initial = 3)$logscore_i,
               cv_score(fa_pois, pan, design = "rolling", time = "t", initial = 3)$logscore_i)
  ## new units are judged by the rows the fit used: a unit whose training rows all lack a covariate is new
  p2 <- pan; p2$x[p2$id == 7 & p2$t < 2001] <- NA
  r2 <- suppressWarnings(cv_score(function(tr) count_reg(y ~ x, tr, "poisson", fe = "id", se = "none"), p2, design = "rolling",
                                  time = "t", initial = 3, unit = "id"))
  expect_true(all(r2$new_unit[p2$id == 7 & p2$t == 2001])); expect_false(any(r2$new_unit[p2$id == 7 & p2$t > 2001]))
  ## a formula written with a dot
  d3 <- transform(pan[, c("y", "x")], reg = factor(pan$id %% 5))
  r3 <- cv_score(function(tr) count_reg(y ~ ., tr, "poisson", se = "none"), d3, folds = ifelse(d3$reg == "0", 1L, ifelse(d3$reg == "1", 2L, 3L)))
  expect_true(all(r3$new_level))
})

test_that("score_test() and the tools refuse what they cannot compare", {
  skip_on_cran()
  pan <- fa_panel(); f3 <- rep(1:3, length.out = nrow(pan))
  a <- cv_score(fa_pois, pan, folds = f3, scores = "brier", event = "zero", unit = "id", time = "t")
  b <- cv_score(function(tr) count_reg(y ~ 1, tr, "poisson", se = "none"), pan, folds = f3, scores = "brier", event = ">= 2", unit = "id", time = "t")
  expect_error(score_test(a, b, score = "brier"), "different events")
  expect_error(score_test(a, b, score = "mean"), "must be one of")
  expect_error(score_test(a, a), "no variance")
  expect_error(score_test(a, cv_score(fa_pois, pan, folds = rev(f3))), "same folds")
  expect_output(print(score_test(a, b)), "takes the differences as independent")
  expect_equal(unlist(score_test(a, b, vcov = "hac", lag = 0)[c("se", "df")]), unlist(score_test(a, b, vcov = "time")[c("se", "df")]))
  ## the forecast tables of a rolling result keep its horizon and step: three periods ahead is two lags, and one
  ## lag when only every second period is scored
  set.seed(4); p20 <- expand.grid(t = 1:30, id = 1:8); p20$x <- rnorm(240); p20$y <- rpois(240, exp(0.7 + 0.3 * p20$x))
  f0 <- function(tr) count_reg(y ~ 1, tr, "poisson", se = "none")
  ra <- cv_score(fa_pois, p20, design = "rolling", time = "t", initial = 2, horizon = 3)
  rb <- cv_score(f0, p20, design = "rolling", time = "t", initial = 2, horizon = 3)
  expect_identical(score_test(ra$forecast, rb$forecast, vcov = "hac")$lag, 2L)
  expect_identical(score_test(ra, rb, vcov = "hac")$lag, 2L)
  r2 <- cv_score(fa_pois, p20, design = "rolling", time = "t", initial = 2, horizon = 3, step = 2)
  expect_identical(score_test(r2, cv_score(f0, p20, design = "rolling", time = "t", initial = 2, horizon = 3, step = 2), vcov = "hac")$lag, 1L)
  ## forecasts of different horizons are not compared, though they score the same rows
  expect_error(score_test(ra, cv_score(f0, p20, design = "rolling", time = "t", initial = 3, horizon = 2)), "same design")
  ## nor folds given as text in another order
  fc3 <- rep(c("a", "b", "c"), length.out = nrow(pan))
  expect_error(score_test(cv_score(fa_pois, pan, folds = fc3), cv_score(f0, pan, folds = rev(fc3))), "same folds")
  ## a variance between clusters that is zero is refused, not divided by
  two <- function(d) structure(list(rows = data.frame(y = 1:4, rps = d), weights = rep(1, 4), heldout = TRUE), class = "ud_forecast")
  expect_error(score_test(two(c(2, 0, 2, 0)), two(rep(0, 4)), vcov = "unit", unit = c(1, 1, 2, 2)), "no variance")
  ## a fixed-effects fit of cpb_fe() names its variable in `fe_var`: new units are new levels there too
  set.seed(5); dc <- data.frame(id = rep(1:12, each = 10), x = rnorm(120)); dc$y <- rcpb(120, exp(1 + 0.3 * dc$x), 0.5, truncated = FALSE)
  cu <- cv_score(function(tr) cpb_fe(y ~ x, tr, fe = "id", se = "none"), dc, k = 3, design = "unit", unit = "id")
  expect_true(all(cu$new_level) && all(cu$new_unit))
  ## tables hold their own rows and weights
  tab <- score(fa_pois(pan[1:120, ]), newdata = pan[121:175, ], detail = TRUE)
  expect_error(pit(tab, newdata = pan), "already")
  expect_error(calibration_test(a, cluster = rep(1, nrow(pan) - 3)), "one value per scored row")
  expect_error(reliability(event_prob(tab, "zero"), event = ">= 2"), "already holds")
  expect_error(reliability(tab, "zero", B = 20, level = 0.99), "cannot place")
})

test_that("rows of weight zero, and counts the model gives no probability", {
  pan <- fa_panel(); f <- fa_pois(pan[1:120, ]); te <- pan[121:175, ]; w0 <- c(0, rep(1, 54))
  expect_equal(calibration_test(f, newdata = te, weights = w0, estimation = FALSE)$statistic, calibration_test(f, newdata = te[-1, ], estimation = FALSE)$statistic)
  expect_equal(reliability(f, "zero", newdata = te, weights = w0, bands = FALSE)$decomposition,
               reliability(f, "zero", newdata = te[-1, ], bands = FALSE)$decomposition)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  tab <- score(f, newdata = te, detail = TRUE); tab$rows$F_lower[1L] <- 0; tab$rows$F_upper[1L] <- 0     # a count below the support
  expect_equal(mean(pit_hist(tab)), 1)                                   # its point mass at zero stays in the first bin
  w <- rep(1:2, length.out = 55)
  expect_equal(pit_hist(f, newdata = te, weights = w), pit_hist(f, newdata = te[rep(1:55, w), ]))
  expect_silent(plot(pit(f, newdata = te), ylim = c(0, 1.1)))
  expect_silent(plot(reliability(count_reg(y ~ 1, pan[1:120, ], "poisson", se = "none"), "zero", newdata = te, B = 40)))   # one probability
})

test_that("score_test(): results without a forecast table, windows, and the scale of the variance guard", {
  pan <- fa_panel(); f3 <- rep(1:3, length.out = nrow(pan)); f0 <- function(tr) count_reg(y ~ 1, tr, "poisson", se = "none")
  ## results made with 'kmax' hold no table, but they hold their counts: other data are refused
  p2 <- pan; set.seed(9); p2$y <- rpois(nrow(p2), 2)
  a <- cv_score(fa_pois, pan, folds = f3, kmax = 30); b <- cv_score(f0, p2, folds = f3, kmax = 30)
  expect_error(score_test(a, b), "different counts")
  expect_true(is.finite(score_test(a, cv_score(f0, pan, folds = f3, kmax = 30))$statistic))
  expect_error(score_test(a, cv_score(f0, pan, folds = f3, kmax = 40)), "summed to different counts")
  expect_error(score_test(a, cv_score(f0, pan, folds = f3)), "summed to different counts")
  ## a window given as 3 and as 3L is the same window
  wa <- cv_score(fa_pois, pan, design = "rolling", time = "t", initial = 3, window = 3)
  wb <- cv_score(f0, pan, design = "rolling", time = "t", initial = 3, window = 3L)
  expect_true(is.finite(score_test(wa, wb)$statistic))
  ## small scores with real differences are tested; differences of rounding size beside large scores are not
  tab <- function(s) structure(list(rows = data.frame(y = 1:6, brier = s), weights = rep(1, 6), heldout = TRUE, event = list(label = "y = 0")),
                               class = "ud_forecast")
  expect_true(is.finite(score_test(tab(c(1, 2, 3, 4, 5, 6) * 1e-13), tab(c(2, 1, 4, 3, 6, 6) * 1e-13), score = "brier")$statistic))
  big <- c(1, 2, 3, 4, 5, 6) * 1e5
  expect_error(score_test(structure(list(rows = data.frame(y = 1:6, rps = big), weights = rep(1, 6), heldout = TRUE), class = "ud_forecast"),
                          structure(list(rows = data.frame(y = 1:6, rps = big - 0.1), weights = rep(1, 6), heldout = TRUE), class = "ud_forecast")),
               "no variance")
})
