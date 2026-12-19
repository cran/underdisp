## pit(), pit_hist() on held-out counts, marginal_calibration() and calibration_test().

ct_data <- function(n = 600, seed = 81) {
  set.seed(seed); x <- rnorm(n)
  data.frame(y = rpois(n, exp(1 + 0.4 * x)), x = x, g = rep(1:30, length.out = n))
}

test_that("the PIT and the marginal calibration diagram are what their definitions give", {
  skip_on_cran()
  d <- ct_data(); tr <- d[1:300, ]; te <- d[301:600, ]
  f <- count_reg(y ~ x, tr, "poisson", se = "none"); mu <- exp(cbind(1, te$x) %*% f$coefficients)[, 1]
  p <- pit(f, newdata = te)
  expect_s3_class(p, "ud_pit"); expect_true(p$heldout)
  expect_equal(p$upper, ppois(te$y, mu), tolerance = 1e-10); expect_equal(p$lower, ppois(te$y - 1, mu), tolerance = 1e-10)
  u <- 0.37; byhand <- mean(pmin(pmax((u - p$lower) / (p$upper - p$lower), 0), 1))
  expect_equal(approx(p$u, p$cdf, u)$y, byhand, tolerance = 2e-3)
  expect_equal(p$cdf[c(1L, 101L)], c(0, 1)); expect_true(all(diff(p$cdf) >= -1e-12))
  expect_output(print(p), "distance of the mean PIT")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(p))
  h <- pit_hist(f, newdata = te, bins = 8)
  expect_length(h, 8L); expect_equal(mean(h), 1)
  expect_equal(h, diff(pit(f, newdata = te, points = 9L)$cdf) * 8)
  ## in sample, pit_hist() of a forecast table equals the histogram of the fit
  expect_equal(pit_hist(score(f, detail = TRUE)), pit_hist(f), tolerance = 1e-10)
  ## a held-out count above a CPB ceiling is a point mass at one, in the last bin
  set.seed(82); xc <- rnorm(150); dc <- data.frame(y = rcpb(150, exp(1 + 0.3 * xc), 0.4, truncated = FALSE), x = xc)
  fcpb <- cpb(y ~ x, dc, truncated = FALSE, se = "none")
  po <- pit(fcpb, newdata = data.frame(y = c(60L, 2L), x = c(0, 0)))
  expect_equal(po$n_outside, 1); expect_equal(po$cdf[101L], 1); expect_lte(po$cdf[100L], 0.5 + 1e-12)
  ## marginal calibration
  mc <- marginal_calibration(f, newdata = te)
  expect_s3_class(mc, "ud_marcal")
  k <- 0:max(te$y); pred <- sapply(k, function(j) mean(dpois(j, mu)))
  expect_equal(mc$table$predicted[seq_along(k)], pred, tolerance = 1e-10)
  expect_equal(mc$table$observed[seq_along(k)], as.numeric(table(factor(te$y, k))) / 300)
  expect_equal(sum(mc$table$predicted), 1, tolerance = 1e-8); expect_equal(sum(mc$table$observed), 1)
  expect_equal(mc$sharpness, mean(sqrt(mu)), tolerance = 1e-7)
  m3 <- marginal_calibration(f, newdata = te, kmax = 3)
  expect_identical(m3$table$count, c("0", "1", "2", "3", "4+"))
  expect_equal(m3$table$observed[5L], mean(te$y > 3)); expect_equal(m3$table$predicted[5L], mean(ppois(3, mu, lower.tail = FALSE)), tolerance = 1e-8)
  expect_output(print(mc), "largest difference"); expect_silent(plot(mc))
})

test_that("the calibration test's moments and statistic are the ones the definition gives", {
  skip_on_cran()
  d <- ct_data(); tr <- d[1:300, ]; te <- d[301:600, ]
  f <- count_reg(y ~ x, tr, "poisson", se = "none"); mu <- exp(cbind(1, te$x) %*% f$coefficients)[, 1]
  fc <- score(f, newdata = te, detail = TRUE)
  ## brute force: the score of every count, weighted by its predicted probability
  rps1 <- function(k, m, K = 80) sum((ppois(0:K, m) - (k <= 0:K))^2)
  E <- V <- numeric(300)
  for (i in 1:300) { s <- sapply(0:80, rps1, m = mu[i]); p <- dpois(0:80, mu[i]); E[i] <- sum(p * s); V[i] <- sum(p * s^2) - E[i]^2 }
  mo <- underdisp:::.fc_score_moments(fc$P, "rps")
  expect_equal(mo$E, E, tolerance = 1e-7); expect_equal(mo$V, V, tolerance = 1e-6)
  t1 <- calibration_test(f, newdata = te, estimation = FALSE)
  expect_s3_class(t1, "ud_calibration_test")
  z <- sum(fc$rows$rps - E) / sqrt(sum(V))
  expect_equal(t1$statistic, z, tolerance = 1e-6); expect_equal(t1$p.value, 2 * pnorm(-abs(z)), tolerance = 1e-6)
  expect_equal(calibration_test(f, newdata = te, estimation = FALSE, statistic = "Zstar")$statistic, sum((fc$rows$rps - E) / sqrt(V)) / sqrt(300), tolerance = 1e-6)
  ## Dawid-Sebastiani: E = 1 + log v, V = (m4 - v^2) / v^2, with the Poisson's fourth central moment m + 3 m^2
  mo2 <- underdisp:::.fc_score_moments(fc$P, "dss")
  expect_equal(mo2$E, 1 + log(mu), tolerance = 1e-7); expect_equal(mo2$V, (mu + 2 * mu^2) / mu^2, tolerance = 1e-6)
  t2 <- calibration_test(f, newdata = te, estimation = FALSE, score = "dss")
  expect_equal(t2$statistic, sum((te$y - mu)^2 / mu + log(mu) - 1 - log(mu)) / sqrt(sum((mu + 2 * mu^2) / mu^2)), tolerance = 1e-6)
  ## clusters: the t statistic of the cluster sums
  t3 <- calibration_test(f, newdata = te, estimation = FALSE, cluster = "g")
  Tg <- tapply(fc$rows$rps - E, te$g, sum)
  expect_equal(t3$statistic, sum(Tg) / sqrt(30 / 29 * sum((Tg - mean(Tg))^2)), tolerance = 1e-6)
  expect_identical(t3$n_clusters, 30L); expect_equal(t3$p.value, 2 * pt(-abs(t3$statistic), 29), tolerance = 1e-8)
  expect_equal(calibration_test(f, newdata = te, estimation = FALSE, cluster = te$g)$statistic, t3$statistic)
  expect_output(print(t3), "30 clusters")
  ## from a cv_score() result, and its refusals
  cv <- cv_score(function(t) count_reg(y ~ x, t, "poisson", se = "none"), d, folds = rep(1:3, 200), unit = "g")
  tc <- calibration_test(cv); expect_equal(tc$n, 600)
  expect_identical(calibration_test(cv, cluster = "unit")$n_clusters, 30L)
  expect_equal(calibration_test(cv, cluster = d$g)$statistic, calibration_test(cv, cluster = "unit")$statistic)
  expect_error(calibration_test(f), "held-out counts")
  expect_error(calibration_test(score(f, detail = TRUE)), "held-out counts")
  expect_error(calibration_test(f, newdata = te, cluster = 1:5), "one value per scored row")
  expect_error(calibration_test(cv_score(function(t) count_reg(y ~ x, t, "poisson", se = "none"), d, folds = rep(1:3, 200), kmax = 20)),
               "does not hold")
  expect_error(marginal_calibration(cv_score(function(t) count_reg(y ~ x, t, "poisson", se = "none"), d, folds = rep(1:3, 200), keep_prob = FALSE)),
               "keep_prob = TRUE")
})

test_that("the test separates a Poisson forecast of underdispersed counts from a calibrated one", {
  skip_on_cran()
  set.seed(83); n <- 1200; x <- rnorm(n)
  d <- data.frame(y = rcpb(n, exp(1.2 + 0.3 * x), 0.4, truncated = FALSE), x = x); tr <- d[1:600, ]; te <- d[601:1200, ]
  tp <- calibration_test(count_reg(y ~ x, tr, "poisson", se = "none"), newdata = te, estimation = FALSE)
  expect_lt(tp$statistic, -3); expect_lt(tp$mean_score, tp$expected)              # sharper outcomes than the forecast claims
  tc <- calibration_test(cpb(y ~ x, tr, truncated = FALSE, se = "none"), newdata = te, estimation = FALSE)
  expect_lt(abs(tc$statistic), 3)
})

test_that("the variance carries the estimation error of a fit that holds a covariance matrix", {
  skip_on_cran()
  d <- ct_data(); tr <- d[1:300, ]; te <- d[301:600, ]
  f0 <- count_reg(y ~ x, tr, "poisson", se = "none"); f <- count_reg(y ~ x, tr, "poisson")
  X <- cbind(1, te$x); mu <- exp(X %*% f$coefficients)[, 1]; V <- (mu + 2 * mu^2) / mu^2
  ## Dawid-Sebastiani score of a Poisson forecast: E_i = 1 + log(mu_i), whose derivative in the coefficients is x_i
  expect_warning(t0 <- calibration_test(f0, newdata = te, score = "dss"), "Fit the model with standard errors"); t1 <- calibration_test(f, newdata = te, score = "dss")
  g <- colSums(X); add <- drop(g %*% f$vcov_full %*% g)
  expect_equal(t1$statistic, t0$statistic * sqrt(sum(V) / (sum(V) + add)), tolerance = 1e-6)
  expect_equal(t1$estimation_share, add / (sum(V) + add), tolerance = 1e-6); expect_identical(t1$estimation, "delta")
  expect_identical(t0$estimation, "none"); expect_identical(t0$estimation_why, "no covariance")
  expect_output(print(t1), "includes the estimation error"); expect_output(print(t0), "no covariance matrix")
  expect_equal(calibration_test(f, newdata = te, score = "dss", estimation = FALSE)$statistic, t0$statistic)
  ## the standardized form: the derivative of the sum of E_i / sqrt(V_i), V_i held at the estimate
  gs <- colSums(X / sqrt(V)); adds <- drop(gs %*% f$vcov_full %*% gs)
  expect_equal(calibration_test(f, newdata = te, score = "dss", statistic = "Zstar")$statistic,
               calibration_test(f0, newdata = te, score = "dss", statistic = "Zstar", estimation = FALSE)$statistic * sqrt(300 / (300 + adds)), tolerance = 1e-6)
  ## clusters: the same term joins the variance between the cluster sums
  Tg <- tapply((te$y - mu)^2 / mu - 1, te$g, sum); vb <- 30 / 29 * sum((Tg - mean(Tg))^2)
  expect_equal(calibration_test(f, newdata = te, score = "dss", cluster = "g")$statistic, sum(Tg) / sqrt(vb + add), tolerance = 1e-6)
  ## weights: frequency weights are copies of the rows
  w <- rep(1:2, 150)
  expect_equal(calibration_test(f, newdata = te, weights = w)$statistic,
               calibration_test(f, newdata = te[rep(1:300, w), ])$statistic, tolerance = 1e-6)
  ## a forecast table does not hold the fit
  expect_warning(tt <- calibration_test(score(f, newdata = te, detail = TRUE)), "in place of the forecast table"); expect_identical(tt$estimation, "none")
  expect_silent(calibration_test(f0, newdata = te[1:60, ]))                       # 0.2 scored counts per training count
  expect_error(calibration_test(f, newdata = te, estimation = NA), "TRUE or FALSE")
})

test_that("with bootstrap draws the added variance is that of the expected scores over the draws", {
  skip_on_cran()
  d <- ct_data(); tr <- d[1:300, ]; te <- d[301:600, ]
  set.seed(5); fb <- suppressMessages(cpb(y ~ x, tr, truncated = FALSE, se = "bootstrap", B = 25))
  tb <- calibration_test(fb, newdata = te); expect_identical(tb$estimation, "bootstrap (stored)")
  D <- underdisp:::.ud_draws(fb)
  S <- apply(D, 1, function(r) { g <- fb; g$coefficients[] <- r[1:2]; g$alpha <- r[[3]]
    sum(underdisp:::.fc_score_moments(score(g, newdata = te, detail = TRUE)$P, "rps")$E) })
  t0 <- calibration_test(fb, newdata = te, estimation = FALSE)
  v0 <- sum(underdisp:::.fc_score_moments(score(fb, newdata = te, detail = TRUE)$P, "rps")$V)
  expect_equal(tb$statistic, t0$statistic * sqrt(v0 / (v0 + var(S))), tolerance = 1e-6)
  expect_output(print(tb), "bootstrap draws")
})

test_that("the test reports the shift of its centre and warns when the fit has many parameters for its training counts", {
  skip_on_cran()
  set.seed(11); n <- 2200; X <- matrix(rnorm(n * 8), n, dimnames = list(NULL, paste0("x", 1:8)))
  d <- data.frame(y = rpois(n, exp(1 + 0.4 * X[, 1])), X)
  f8 <- count_reg(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8, d[1:200, ], "poisson")
  expect_warning(t8 <- calibration_test(f8, newdata = d[201:2200, ]), "moves the statistic by up to 2.0 standard deviations")
  expect_equal(t8$shift, 9 * sqrt(2000) / 200)                          # nine parameters, 2,000 scored, 200 training counts
  f1 <- count_reg(y ~ x1, d[1:2000, ], "poisson")
  expect_silent(t1 <- calibration_test(f1, newdata = d[2001:2200, ]))
  expect_equal(t1$shift, 2 * sqrt(200) / 2000)
  expect_true(is.na(calibration_test(f1, newdata = d[2001:2200, ], estimation = FALSE)$shift))
  expect_true(is.na(suppressWarnings(calibration_test(score(f1, newdata = d[2001:2200, ], detail = TRUE)))$shift))
})
