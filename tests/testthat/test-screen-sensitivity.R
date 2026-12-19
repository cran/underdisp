## screen_sensitivity(): the deepest limit of the at-risk statistic under an equidispersed truth with a
## misspecified mean (the search of the companion paper's Appendix A).

fake_screen <- function(T, thr, lo, hi, ones, n_pos = 1000L)
  structure(list(pearson_ztp = T, ztp_threshold = thr, ztp_threshold_method = "bootstrap", n_pos = n_pos,
                 atrisk_rates = c(lo, hi), atrisk_ones = ones), class = "ud_screen")

test_that("the probability limit of a given design is the paper's (quick)", {
  ## Appendix A's three-point example: design (0, 1, 2.358), weights (.048, .245, .708), rates (148, 22, 1)
  ex <- underdisp:::.sens_plim(c(0, 1, 2.358), c(.048, .245, .708) / 1.001, c(148, 22, 1))
  expect_equal(ex[["plim"]], 0.8788316323, tolerance = 1e-9)
  expect_lt(ex[["gn"]], 1e-9)
  expect_equal(ex[["ones"]], 0.4116279, tolerance = 1e-6)
  ## a correctly specified mean (rates log-linear in the design variable) has limit one
  u <- c(0, 1, 2); r <- underdisp:::.sens_plim(u, c(.3, .4, .3), exp(0.2 + 0.5 * u))
  expect_equal(r[["plim"]], 1, tolerance = 1e-10)
})

test_that("ud_screen() stores what the check needs, and the check runs on it (quick)", {
  set.seed(61); n <- 400; x <- rnorm(n)
  d <- data.frame(y = rcpb(n, exp(1.2 + 0.4 * x), 0.5, truncated = FALSE), x = x)
  s <- ud_screen(y ~ x, d, run_cpb = FALSE, run_gp = FALSE, run_comp = FALSE)
  expect_length(s$atrisk_rates, 2L); expect_true(s$atrisk_rates[1] < s$atrisk_rates[2])
  expect_equal(s$atrisk_ones, mean(d$y[d$y > 0] == 1))
  set.seed(7); before <- .Random.seed
  o <- screen_sensitivity(s, starts = 2, n_val = 4000)
  expect_identical(.Random.seed, before)                              # the stream is restored
  expect_s3_class(o, "ud_screen_sensitivity")
  for (r in list(o$rates_only, o$rates_ones)) {
    expect_lte(r$plim, 1 + 1e-6)                                       # a constant rate gives one, so the deepest is no higher
    expect_true(all(r$design$w >= 0.02 - 1e-12)); expect_equal(sum(r$design$w), 1, tolerance = 1e-10)
    expect_true(all(r$design$lam >= o$rates[1] - 1e-9 & r$design$lam <= o$rates[2] + 1e-9))
    expect_lt(abs(r$sim - r$plim), 0.06)                               # 3 samples of 4000
  }
  expect_lte(abs(o$rates_ones$ones - s$atrisk_ones), 0.02 + 1e-6)
  expect_gte(o$rates_ones$plim, o$rates_only$plim - 1e-6)              # the constrained search is no deeper
  expect_identical(o$accounted, s$pearson_ztp >= o$rates_ones$plim)
  expect_identical(screen_sensitivity(s, starts = 2, validate = FALSE)$rates_only$plim, o$rates_only$plim)   # seeded
  expect_output(print(o), "deepest limit")
  expect_error(screen_sensitivity(d), "ud_screen")
  s0 <- s; s0$atrisk_rates <- NULL
  expect_error(screen_sensitivity(s0), "at-risk")
})

test_that("the search reproduces the companion paper's peacekeeping row", {
  skip_on_cran()
  ## Table A.1: n+ = 2793, T = 0.7644, rates 0.001 to 12.697, share of ones 0.1855, bootstrap 5th percentile 0.91
  s <- fake_screen(0.7643943, 0.91, 0.001, 12.6968754041, 0.1854636591, 2793L)
  o <- screen_sensitivity(s, seed = 101L)
  ## the limit with the share of ones matched is stable across starts (0.808 from six further seeds); the
  ## rates-only limit is not (0.52 to 0.61), so only its range is checked
  expect_equal(o$rates_ones$plim, 0.807973, tolerance = 2e-3)
  expect_equal(o$rates_ones$sim, 0.807242, tolerance = 5e-3)
  expect_lt(o$rates_only$plim, 0.65); expect_gt(o$rates_only$plim, 0.45)
  expect_lt(abs(o$rates_only$sim - o$rates_only$plim), 0.02)
  expect_equal(o$gap, 0.797, tolerance = 0.05)
  expect_false(o$accounted)
})

test_that("a share of ones that no truth in the range has is reported, not printed as matched", {
  skip_on_cran()
  set.seed(51); n <- 400; x <- rnorm(n)
  d <- data.frame(y = 2L + rbinom(n, 1, plogis(-2 + 0.3 * x)), x = x)        # counts on 2 and 3: no ones
  s <- suppressWarnings(ud_screen(y ~ x, data = d, run_cpb = FALSE, run_gp = FALSE, run_comp = FALSE))
  expect_no_error(r <- screen_sensitivity(s, starts = 3, validate = FALSE))
  expect_false(r$matched); expect_false(r$accounted)
  expect_true(is.na(r$rates_ones$plim))
  expect_lt(r$ones, r$ones_attainable[1])
  expect_output(print(r), "No equidispersed truth")
})
