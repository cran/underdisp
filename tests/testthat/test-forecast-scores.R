## The forecast table and the further scores of score() and cv_score().

fs_data <- function(n = 300, seed = 61) {
  set.seed(seed); x <- rnorm(n)
  data.frame(y = rnbinom(n, mu = exp(1 + 0.4 * x), size = 2), x = x)
}

test_that("score() and cv_score() without the new arguments are as before (quick)", {
  d <- fs_data(); f <- count_reg(y ~ x, d, "negbin", se = "none")
  s <- score(f)
  expect_identical(names(s), c("logscore", "rps")); expect_null(attributes(s)$n_degenerate)
  expect_identical(score(f, scores = NULL, detail = FALSE), s)
  a <- score(f, scores = "all", event = "zero")
  expect_identical(names(a), c("logscore", "rps", "ign", "crps", "dss", "brier", "interval", "coverage", "coverage_claimed"))
  expect_identical(unname(a[1:2]), unname(s))
  folds <- rep(1:4, length.out = nrow(d)); ff <- function(tr) count_reg(y ~ x, tr, "negbin", se = "none")
  c0 <- cv_score(ff, d, folds = folds); c1 <- cv_score(ff, d, folds = folds, scores = "dss", keep_prob = FALSE)
  for (nm in c("logscore", "rps", "logscore_i", "rps_i", "folds", "k", "n_scored")) expect_identical(c0[[nm]], c1[[nm]])
  expect_identical(utils::capture.output(print(c0)), utils::capture.output(print(c1))[1:3])
  expect_null(c1$forecast$P); expect_false(is.null(c0$forecast$P))
})

test_that("the further scores are the ones their definitions give", {
  d <- fs_data(); f <- count_reg(y ~ x, d, "negbin", se = "none")
  fc <- score(f, scores = "all", event = ">= 3", level = 0.8, detail = TRUE)
  expect_s3_class(fc, "ud_forecast")
  mu <- f$fitted.values; th <- f$theta; y <- d$y; r <- fc$rows
  ## the table: negative binomial probabilities, mean and variance
  expect_equal(fc$P[, 1:6], t(sapply(mu, function(m) dnbinom(0:5, mu = m, size = th))), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(r$mean, as.numeric(mu), tolerance = 1e-7); expect_equal(r$var, as.numeric(mu + mu^2 / th), tolerance = 1e-6)
  expect_equal(r$F_upper, pnbinom(y, mu = mu, size = th), tolerance = 1e-10)
  expect_equal(r$F_lower, pnbinom(y - 1, mu = mu, size = th), tolerance = 1e-10)
  expect_equal(r$p_y, dnbinom(y, mu = mu, size = th), tolerance = 1e-10)
  ## scores
  expect_equal(r$logscore, -dnbinom(y, mu = mu, size = th, log = TRUE), tolerance = 1e-10)
  expect_equal(r$ign, r$logscore / log(2)); expect_identical(r$crps, r$rps)
  v <- mu + mu^2 / th
  expect_equal(r$dss, as.numeric((y - mu)^2 / v + log(v)), tolerance = 1e-6)
  p3 <- pnbinom(2, mu = mu, size = th, lower.tail = FALSE)
  expect_equal(r$p_event, as.numeric(p3), tolerance = 1e-9); expect_identical(r$event, as.numeric(y >= 3))
  expect_equal(r$brier, as.numeric((p3 - (y >= 3))^2), tolerance = 1e-9)
  l <- qnbinom(0.1, mu = mu, size = th); u <- qnbinom(0.9, mu = mu, size = th)
  expect_equal(r$lower, as.numeric(l)); expect_equal(r$upper, as.numeric(u))
  expect_equal(r$interval, as.numeric((u - l) + 10 * pmax(l - y, 0) + 10 * pmax(y - u, 0)))
  expect_equal(r$claimed, as.numeric(pnbinom(u, mu = mu, size = th) - pnbinom(l - 1, mu = mu, size = th)), tolerance = 1e-9)
  expect_true(all(r$claimed >= 0.8 - 1e-9))
  ## the means score() reports
  s <- score(f, scores = "all", event = ">= 3", level = 0.8)
  expect_equal(s[["dss"]], mean(r$dss)); expect_equal(s[["brier"]], mean(r$brier)); expect_equal(s[["interval"]], mean(r$interval))
  expect_equal(s[["coverage"]], mean(y >= l & y <= u)); expect_equal(s[["coverage_claimed"]], mean(r$claimed))
  expect_equal(fc$means[["sd"]], mean(sqrt(r$var)))
  expect_output(print(fc), "Dawid-Sebastiani")
  ## the other events
  expect_equal(score(f, event = "zero", detail = TRUE)$rows$p_event, dnbinom(0, mu = mu, size = th), tolerance = 1e-10)
  expect_equal(score(f, event = "> 2", detail = TRUE)$rows$p_event, as.numeric(p3), tolerance = 1e-9)
  expect_equal(score(f, event = ">=0", detail = TRUE)$rows$p_event, rep(1, nrow(d)))
})

test_that("the CRPS and the Dawid-Sebastiani score agree with scoringRules", {
  skip_if_not_installed("scoringRules")
  set.seed(62); n <- 200; x <- rnorm(n); d <- data.frame(y = rpois(n, exp(1 + 0.3 * x)), x = x)
  f <- count_reg(y ~ x, d, "poisson", se = "none"); r <- score(f, scores = c("crps", "dss"), detail = TRUE)$rows
  mu <- as.numeric(f$fitted.values)
  expect_equal(r$crps, scoringRules::crps_pois(d$y, mu), tolerance = 1e-7)
  expect_equal(r$logscore, scoringRules::logs_pois(d$y, mu), tolerance = 1e-10)
  expect_equal(r$dss, scoringRules::dss_norm(d$y, mean = mu, sd = sqrt(mu)), tolerance = 1e-6)
})

test_that("frequency weights, held-out rows, the CPB's ceiling and the refusals", {
  skip_on_cran()
  d <- fs_data(200, 63); w <- rep(1:2, 100)
  f <- count_reg(y ~ x, d, "poisson", se = "none")
  tr <- d[1:150, ]; te <- d[151:200, ]; ft <- count_reg(y ~ x, tr, "poisson", se = "none")
  a <- score(ft, newdata = te, weights = w[151:200], scores = "all", event = "zero")
  b <- score(ft, newdata = te[rep(1:50, w[151:200]), ], scores = "all", event = "zero")
  expect_equal(a, b, tolerance = 1e-12)                                  # a weight of w is w copies of the row
  fc <- score(ft, newdata = te, detail = TRUE)
  expect_true(fc$heldout); expect_identical(fc$id, rownames(te)); expect_equal(unname(fc$means[1:2]), unname(score(ft, newdata = te)))
  ## a held-out count above a CPB ceiling is counted, and a degenerate distribution is left out of the DSS
  set.seed(64); x <- rnorm(150); dc <- data.frame(y = rcpb(150, exp(1 + 0.3 * x), 0.4, truncated = FALSE), x = x)
  fcpb <- cpb(y ~ x, dc, truncated = FALSE, se = "none")
  out <- data.frame(y = 60L, x = 0)
  o <- score(fcpb, newdata = out, detail = TRUE)
  expect_equal(o$n_outside, 1); expect_equal(o$rows$logscore, -log(1e-12)); expect_identical(o$rows$F_lower, 1)
  expect_output(print(o), "outside the model's support")
  cvs <- cv_score(function(t) cpb(y ~ x, t, truncated = FALSE, se = "none"), dc, folds = rep(1:3, 50), scores = c("dss", "interval"))
  expect_named(cvs$scores, c("dss", "interval", "coverage", "coverage_claimed"))
  expect_identical(cvs$forecast$index, seq_len(150)); expect_identical(cvs$forecast$fold, rep(1:3, 50))
  expect_equal(cvs$forecast$rows$rps, cvs$rps_i); expect_equal(rowSums(cvs$forecast$P), rep(1, 150), tolerance = 1e-8)
  expect_output(print(cvs), "held-out Dawid-Sebastiani")
  ## refusals
  expect_error(score(f, scores = "brier"), "give 'event'")
  expect_error(score(f, scores = "nope"), "Unknown score")
  expect_error(score(f, scores = "crps", kmax = 5), "whole support")
  expect_error(score(f, detail = TRUE, kmax = 5), "whole support")
  expect_error(score(f, event = "<= 2", detail = TRUE), "'event' must be")
  expect_error(score(f, scores = "interval", level = 1.2), "'level' must be")
  ffl <- suppressWarnings(cpb(y ~ x, dc, truncated = FALSE, se = "none", support = "floor"))
  expect_identical(names(score(ffl)), c("logscore", "rps"))
  expect_error(score(ffl, scores = "dss"), "King's support")
  expect_error(score(ffl, detail = TRUE), "King's support")
})
