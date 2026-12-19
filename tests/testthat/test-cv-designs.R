## cv_score(): validation by unit, by block of periods and by rolling origin.

cvd_data <- function(units = 12, periods = 10, seed = 71) {
  set.seed(seed)
  d <- expand.grid(year = 2001:(2000 + periods), id = sprintf("u%02d", seq_len(units)), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d)); d$y <- rpois(nrow(d), exp(0.8 + 0.4 * d$x + rnorm(units, 0, 0.3)[match(d$id, unique(d$id))]))
  d[sample(nrow(d)), ]                                         # rows in no particular order
}
pois <- function(tr) count_reg(y ~ x, tr, "poisson", se = "none")
by_hand <- function(train, test) {                             # held-out Poisson log scores with glm() and dpois()
  g <- glm(y ~ x, poisson, train)
  -dpois(test$y, predict(g, test, type = "response"), log = TRUE)
}

test_that("rolling origin trains on the past only and scores the period ahead", {
  d <- cvd_data()
  cv <- cv_score(pois, d, design = "rolling", time = "year", initial = 5, horizon = 2)
  expect_identical(cv$design, "rolling"); expect_identical(cv$k, 4L); expect_identical(cv$origin, 2005:2008)
  expect_true(all(is.na(cv$logscore_i[d$year <= 2006]))); expect_true(all(is.finite(cv$logscore_i[d$year >= 2007])))
  expect_identical(cv$n_scored, sum(d$year >= 2007))
  for (o in 2005:2008) {
    te <- d$year == o + 2
    expect_equal(cv$logscore_i[te], by_hand(d[d$year <= o, ], d[te, ]), tolerance = 1e-7)
    expect_true(all(cv$folds[te] == o - 2004L))
  }
  expect_equal(cv$logscore, mean(cv$logscore_i, na.rm = TRUE))
  expect_false(any(cv$new_level, na.rm = TRUE)); expect_true(all(is.na(cv$new_unit)))
  expect_output(print(cv), "Rolling-origin scores, 4 origins, 2 periods ahead")
  expect_identical(cv$forecast$time, d$year[cv$forecast$index]); expect_true(all(cv$forecast$time >= 2007))
  ## a sliding window and a longer step
  cw <- cv_score(pois, d, design = "rolling", time = "year", initial = 5, window = 3, step = 2)
  expect_identical(cw$origin, c(2005L, 2007L, 2009L))
  for (o in c(2005, 2007, 2009)) {
    te <- d$year == o + 1
    expect_equal(cw$logscore_i[te], by_hand(d[d$year <= o & d$year >= o - 2, ], d[te, ]), tolerance = 1e-7)
  }
  expect_true(all(is.na(cw$logscore_i[!d$year %in% c(2006, 2008, 2010)])))
  ## year dummies: every scored row has a year the training rows lack
  cy <- cv_score(function(tr) count_reg(y ~ x + factor(year), tr, "poisson", se = "none"), d, design = "rolling", time = "year",
                 initial = 8, unit = "id")
  expect_true(all(cy$new_level[is.finite(cy$logscore_i)])); expect_false(any(cy$new_unit, na.rm = TRUE))
  expect_output(print(cy), "value of a categorical variable that no training row has")
})

test_that("whole units and whole blocks of periods are held out", {
  d <- cvd_data()
  seen <- list(); f <- function(tr) { seen[[length(seen) + 1L]] <<- tr; pois(tr) }
  set.seed(3); cu <- cv_score(f, d, k = 4, design = "unit", unit = "id")
  expect_identical(cu$design, "unit"); expect_identical(cu$n_scored, nrow(d))
  expect_true(all(tapply(cu$folds, d$id, function(v) length(unique(v))) == 1L))      # a unit is in one fold
  expect_identical(as.integer(table(tapply(cu$folds, d$id, `[`, 1L))), rep(3L, 4))    # twelve units, four folds
  for (j in 1:4) {
    te <- cu$folds == j
    expect_false(any(d$id[te] %in% seen[[j]]$id))                                    # no unit on both sides
    expect_equal(cu$logscore_i[te], by_hand(d[!te, ], d[te, ]), tolerance = 1e-7)
  }
  expect_true(all(cu$new_unit)); expect_false(any(cu$new_level))
  expect_output(print(cu), "whole units of 'id' held out")
  ## a fixed-effects fit scores a new unit at the reference unit, and the result says how many rows that is
  cf <- cv_score(function(tr) count_reg(y ~ x, tr, "poisson", fe = "id", se = "none"), d, folds = cu$folds, unit = "id")
  expect_true(all(cf$new_unit) && all(cf$new_level)); expect_true(all(is.finite(cf$logscore_i)))
  ## blocks of periods are contiguous and cover every period
  cp <- cv_score(pois, d, k = 3, design = "period", time = "year")
  blk <- tapply(cp$folds, d$year, function(v) unique(v))
  expect_identical(as.integer(unlist(blk)), c(1L, 1L, 1L, 2L, 2L, 2L, 2L, 3L, 3L, 3L))
  te <- cp$folds == 2
  expect_equal(cp$logscore_i[te], by_hand(d[!te, ], d[te, ]), tolerance = 1e-7)
  expect_output(print(cp), "blocks of periods of 'year' held out")
})

test_that("the designs' refusals, and the default left as it was", {
  d <- cvd_data(6, 6, 72)
  expect_error(cv_score(pois, d, design = "unit"), "must name one column")
  expect_error(cv_score(pois, d, design = "rolling"), "must name one column")
  expect_error(cv_score(pois, d, design = "rolling", time = "year", initial = 6), "No period is left")
  expect_error(cv_score(pois, d, k = 9, design = "unit", unit = "id"), "fewer units")
  expect_error(cv_score(pois, d, k = 9, design = "period", time = "year"), "fewer periods")
  expect_error(cv_score(pois, d, design = "rolling", time = "year", horizon = 0), "'horizon' must be")
  expect_error(cv_score(pois, d, unit = "nope"), "'unit' must name")
  d$year[1] <- NA
  expect_error(cv_score(pois, d, design = "period", time = "year"), "missing values")
  d <- cvd_data(6, 6, 72)
  set.seed(9); a <- cv_score(pois, d, k = 3); set.seed(9); f <- sample(rep(1:3, length.out = nrow(d)))
  expect_identical(a$folds, f); expect_identical(a$design, "random"); expect_true(all(is.na(a$new_unit))); expect_false(any(a$new_level))
  expect_identical(utils::capture.output(print(a))[1L], sprintf("3-fold cross-validated scores (%d of %d obs scored)", nrow(d), nrow(d)))
})

test_that("worker processes receive a fitting function passed by name", {
  skip_on_cran()
  ## the argument used to reach the workers as an unevaluated promise, so a function passed by name was looked up
  ## there: not found, or (as with the name pf) found as another function
  d <- cvd_data(8, 6, 73)
  pf <- function(tr) count_reg(y ~ x, tr, "poisson", se = "none")
  a <- cv_score(pf, d, folds = rep(1:3, length.out = nrow(d)))
  b <- cv_score(pf, d, folds = rep(1:3, length.out = nrow(d)), cores = 2)
  expect_equal(b$logscore_i, a$logscore_i); expect_equal(b$forecast$P, a$forecast$P)
})
