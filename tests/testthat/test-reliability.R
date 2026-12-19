## event_prob() and reliability(): event forecasts and their CORP reliability diagram.

rl_data <- function(n = 800, seed = 95) {
  set.seed(seed); x <- rnorm(n)
  data.frame(y = rpois(n, exp(0.2 + 0.5 * x)), x = x)
}

test_that("event probabilities, the isotonic fit and the decomposition are what their definitions give", {
  d <- rl_data(); tr <- d[1:400, ]; te <- d[401:800, ]
  f <- count_reg(y ~ x, tr, "poisson", se = "none"); mu <- exp(cbind(1, te$x) %*% f$coefficients)[, 1]
  e0 <- event_prob(f, "zero", newdata = te)
  expect_s3_class(e0, "ud_event_prob")
  expect_equal(e0$p, dpois(0, mu), tolerance = 1e-10); expect_identical(e0$outcome, as.numeric(te$y == 0))
  expect_equal(event_prob(f, ">= 2", newdata = te)$p, ppois(1, mu, lower.tail = FALSE), tolerance = 1e-9)
  expect_equal(event_prob(f, "> 2", newdata = te)$p, ppois(2, mu, lower.tail = FALSE), tolerance = 1e-9)
  expect_equal(event_prob(score(f, newdata = te, detail = TRUE), "zero")$p, e0$p)
  ## pooling adjacent violators against isoreg(), which takes distinct regressor values in order
  set.seed(1); yy <- rnorm(60) + (1:60) / 20
  expect_equal(underdisp:::.pav(yy, rep(1, 60)), isoreg(yy)$yf, tolerance = 1e-12)
  expect_equal(underdisp:::.pav(c(1, 3, 2, 4), c(1, 1, 3, 1)), c(1, 2.25, 2.25, 4))               # weights enter the pooled mean
  r <- reliability(e0, bands = FALSE)
  expect_s3_class(r, "ud_reliability")
  o <- order(e0$p)
  expect_equal(r$curve$recalibrated, isoreg(e0$p[o], e0$outcome[o])$yf, tolerance = 1e-12)       # no ties in these forecasts
  rc <- r$curve$recalibrated[match(e0$p, r$curve$p)]; br <- function(q) mean((q - e0$outcome)^2)
  expect_equal(r$brier, br(e0$p)); expect_equal(r$base_rate, mean(te$y == 0))
  expect_equal(unname(r$decomposition), c(br(e0$p) - br(rc), br(mean(e0$outcome)) - br(rc), br(mean(e0$outcome))))
  expect_equal(r$brier, r$decomposition[["MCB"]] - r$decomposition[["DSC"]] + r$decomposition[["UNC"]])
  expect_true(all(r$decomposition >= -1e-12)); expect_true(all(diff(r$curve$recalibrated) >= -1e-12))
  expect_equal(r$brier, score(f, newdata = te, scores = "brier", event = "zero")[["brier"]])
  expect_output(print(r), "miscalibration")
  ## the same from a fit, a forecast table and a cv_score() result
  expect_equal(reliability(f, "zero", newdata = te, bands = FALSE)$decomposition, r$decomposition)
  cv <- cv_score(function(t) count_reg(y ~ x, t, "poisson", se = "none"), d, folds = rep(1:4, 200))
  expect_equal(reliability(cv, "zero", bands = FALSE)$n, 800)
  expect_error(reliability(f, newdata = te), "Give 'event'")
  expect_error(event_prob(f, "<= 1", newdata = te), "'event' must be")
})

test_that("the decomposition agrees with reliabilitydiag, ties included", {
  skip_if_not_installed("reliabilitydiag")
  d <- rl_data(); d$x <- round(d$x, 1)                                  # rounding makes tied forecasts
  tr <- d[1:400, ]; te <- d[401:800, ]
  f <- count_reg(y ~ x, tr, "poisson", se = "none")
  e <- event_prob(f, ">= 2", newdata = te); r <- reliability(e, bands = FALSE)
  expect_lt(nrow(r$curve), 400L)
  rd <- reliabilitydiag::reliabilitydiag(x = e$p, y = e$outcome, region.level = NA)
  s <- summary(rd)
  expect_equal(r$brier, s$mean_score, tolerance = 1e-10)
  expect_equal(unname(r$decomposition), c(s$miscalibration, s$discrimination, s$uncertainty), tolerance = 1e-10)
  cases <- rd[[1L]]$cases
  expect_equal(r$curve$recalibrated[match(cases$x, r$curve$p)], cases$CEP_pav, tolerance = 1e-10)
})

test_that("the consistency band, frequency weights and the plot", {
  d <- rl_data(); tr <- d[1:400, ]; te <- d[401:800, ]
  f <- count_reg(y ~ x, tr, "poisson", se = "none")
  set.seed(4); before <- runif(1); set.seed(4)
  r <- reliability(f, "zero", newdata = te, B = 60)
  expect_identical(runif(1), before)                                     # the random-number state is restored
  expect_true(all(r$curve$lower <= r$curve$upper)); expect_true(all(r$curve$lower >= 0 & r$curve$upper <= 1))
  expect_identical(reliability(f, "zero", newdata = te, B = 60)$curve, r$curve)                  # the same seed, the same band
  ## for forecasts that are calibrated by construction the curve stays inside the band almost everywhere
  set.seed(5); p <- runif(2000, 0.05, 0.95)
  ep <- structure(data.frame(p = p, outcome = rbinom(2000, 1, p), weight = 1), event = "y = 0", heldout = TRUE,
                  class = c("ud_event_prob", "data.frame"))
  rcal <- reliability(ep, B = 200)
  expect_lt(with(rcal$curve, mean(recalibrated < lower | recalibrated > upper)), 0.25)
  expect_lt(rcal$decomposition[["MCB"]], 0.005)
  ## a weight of w is w copies of the row
  w <- rep(1:3, length.out = 400)
  rw <- reliability(f, "zero", newdata = te, weights = w, bands = FALSE)
  rr <- reliability(f, "zero", newdata = te[rep(1:400, w), ], bands = FALSE)
  expect_equal(rw$decomposition, rr$decomposition, tolerance = 1e-12); expect_equal(rw$curve$recalibrated, rr$curve$recalibrated, tolerance = 1e-12)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(r)); expect_output(print(r), "consistency band")
  expect_error(reliability(f, "zero", newdata = te, level = 2), "'level' must be")
})
