## The Poisson with unit dummies in closed form, and the check that the count equation's estimates exist.

pfe_data <- function(G = 40, Tt = 6, seed = 51) {
  set.seed(seed); n <- G * Tt; id <- rep(seq_len(G), each = Tt); a <- rnorm(G, 0.5, 0.6)
  x <- rnorm(n) + 0.4 * a[id]; z <- rnorm(n)
  data.frame(y = rpois(n, exp(a[id] + 0.4 * x - 0.2 * z)), x = x, z = z, id = id,
             w = sample(1:3, n, replace = TRUE), lexp = log(runif(n, 0.5, 2)), cl = sample(12, n, replace = TRUE))
}

test_that("the Poisson with unit dummies equals glm (quick)", {
  d <- pfe_data()
  f <- count_reg(y ~ x + z, d, family = "poisson", fe = "id", se = "analytic")
  g <- glm(y ~ x + z + factor(id), d, family = poisson())
  expect_equal(f$coefficients[c("x", "z")], coef(g)[c("x", "z")], tolerance = 1e-7)
  expect_equal(f$loglik, as.numeric(logLik(g)), tolerance = 1e-9)
  expect_equal(unname(f$se.beta[c("x", "z")]), unname(sqrt(diag(vcov(g)))[c("x", "z")]), tolerance = 1e-5)
  expect_true(f$converged)
  ## weights and an offset
  fw <- count_reg(y ~ x + z, d, family = "poisson", fe = "id", se = "analytic", weights = "w", offset = "lexp")
  gw <- glm(y ~ x + z + factor(id) + offset(lexp), d, family = poisson(), weights = w)
  expect_equal(fw$coefficients[c("x", "z")], coef(gw)[c("x", "z")], tolerance = 1e-7)
  expect_equal(unname(fw$se.beta[c("x", "z")]), unname(sqrt(diag(vcov(gw)))[c("x", "z")]), tolerance = 1e-5)
})

test_that("its robust and clustered covariances equal sandwich's on glm", {
  skip_if_not_installed("sandwich")
  d <- pfe_data()
  g <- glm(y ~ x + z + factor(id), d, family = poisson())
  fr <- count_reg(y ~ x + z, d, family = "poisson", fe = "id", se = "robust")
  expect_equal(unname(fr$se.beta[c("x", "z")]), unname(sqrt(diag(sandwich::vcovHC(g, "HC0")))[c("x", "z")]), tolerance = 1e-5)
  fc <- suppressWarnings(count_reg(y ~ x + z, d, family = "poisson", fe = "id", se = "cluster", cluster = "cl"))
  expect_equal(unname(fc$se.beta[c("x", "z")]),
               unname(sqrt(diag(sandwich::vcovCL(g, cluster = d$cl, type = "HC0")))[c("x", "z")]), tolerance = 1e-5)
  ## clustering by the unit is a note, not a warning
  expect_message(fu <- count_reg(y ~ x + z, d, family = "poisson", fe = "id", cluster = "id"), "fixed-effects variable")
  expect_equal(unname(fu$se.beta[c("x", "z")]),
               unname(sqrt(diag(sandwich::vcovCL(g, cluster = d$id, type = "HC0")))[c("x", "z")]), tolerance = 1e-5)
})

test_that("the closed form gives the search's fit (the same model without the closed form)", {
  skip_on_cran()
  d <- pfe_data(G = 15)
  f <- count_reg(y ~ x + z, d, family = "poisson", fe = "id", se = "robust")
  s <- count_reg(y ~ x + z + factor(id), d, family = "poisson", se = "robust")     # dummies by hand: the search
  expect_equal(unname(f$coefficients), unname(s$coefficients), tolerance = 1e-5)
  expect_equal(f$loglik, s$loglik, tolerance = 1e-8)
  expect_equal(unname(f$vcov_full), unname(s$vcov_full), tolerance = 1e-4)
})

test_that("a covariate that predicts zeros perfectly is reported (quick)", {
  set.seed(52); n <- 300; x <- rnorm(n); k <- rbinom(n, 1, 0.1)
  d <- data.frame(y = rpois(n, exp(0.5 + 0.3 * x)), x = x, k = k); d$y[d$k == 1] <- 0L
  expect_warning(f <- count_reg(y ~ x + k, d, family = "poisson", se = "none"), "do not exist: k predicts")
  expect_identical(f$separation$terms, "k")
  expect_identical(sort(f$separation$rows), which(d$k == 1))
  expect_true(f$separation$converged)
  ## a nonnegative covariate that is zero on every positive count
  d$v <- ifelse(d$k == 1, runif(n, 0.5, 2), 0)
  fv <- suppressWarnings(count_reg(y ~ x + v, d, family = "negbin", se = "none"))    # the search also warns: no finite optimum
  expect_identical(fv$separation$terms, "v")
  ## a covariate of both signs on the zero rows separates nothing
  d$s <- ifelse(d$k == 1, rnorm(n), 0)
  f2 <- count_reg(y ~ x + s, d, family = "poisson", se = "none")
  expect_length(f2$separation$rows, 0L)
  ## no separation in ordinary data, and none looked for in a zero-truncated fit
  f3 <- count_reg(y ~ x, d[d$k == 0, ], family = "poisson", se = "none")
  expect_length(f3$separation$rows, 0L); expect_length(f3$separation$terms, 0L)
  expect_null(count_reg(y ~ x, d[d$y > 0, ], family = "poisson", truncated = TRUE, se = "none")$separation)
})

test_that("a unit with no positive count is recorded without a warning", {
  d <- pfe_data(); d$y[d$id %in% c(3, 17)] <- 0L
  expect_no_warning(f <- count_reg(y ~ x + z, d, family = "poisson", fe = "id", se = "analytic"))
  expect_setequal(f$separation$unit_dummies, c("factor(id)3", "factor(id)17"))
  expect_length(f$separation$terms, 0L)
  expect_setequal(f$separation$rows, which(d$id %in% c(3, 17)))
  g <- suppressWarnings(glm(y ~ x + z + factor(id), d, family = poisson()))
  expect_equal(f$coefficients[c("x", "z")], coef(g)[c("x", "z")], tolerance = 1e-6)
  expect_true(all(is.finite(f$se.beta[c("x", "z")])))
})

## ---- conditioning of the closed-form covariance, and the existence check's rows -------------------------

test_that("the covariance holds with an uncentred covariate and a unit with no positive count", {
  set.seed(31); G <- 30; Tt <- 12
  d <- data.frame(country = factor(rep(sprintf("c%02d", seq_len(G)), each = Tt)), year = rep(2001:2012, G))
  d$gdp <- exp(rnorm(G * Tt, 10, 1))
  d$y <- rpois(G * Tt, exp(rnorm(G)[as.integer(d$country)] + 0.05 * (d$year - 2006) + 4e-6 * d$gdp))
  d$y[d$country %in% c("c01", "c15")] <- 0L                   # the reference unit and one other: no events
  for (f in list(y ~ year, y ~ year + gdp)) {
    m <- suppressWarnings(count_reg(f, data = d, family = "poisson", fe = "country"))
    g <- suppressWarnings(stats::glm(update(f, . ~ . + country), data = d, family = stats::poisson(),
                                     control = stats::glm.control(epsilon = 1e-12, maxit = 200)))
    v <- all.vars(f)[-1]
    expect_equal(unname(coef(m)[v]), unname(coef(g)[v]), tolerance = 1e-7)
    expect_equal(unname(m$se.beta[v]), unname(sqrt(diag(vcov(g)))[v]), tolerance = 1e-5)
    expect_true(is.finite(m$loglik)); expect_true(m$converged)
    expect_equal(m$loglik, as.numeric(logLik(g)), tolerance = 1e-8)
  }
  skip_if_not_installed("sandwich")
  m <- suppressWarnings(count_reg(y ~ year, data = d, family = "poisson", fe = "country", se = "robust"))
  g <- suppressWarnings(stats::glm(y ~ year + country, data = d[!d$country %in% c("c01", "c15"), ], family = stats::poisson()))
  expect_equal(unname(m$se.beta["year"]), unname(sqrt(diag(sandwich::sandwich(g)))["year"]), tolerance = 1e-5)
})

test_that("the units of a covariate do not create a separation", {
  set.seed(32); n <- 500
  d <- data.frame(pop = exp(rnorm(n, 15, 2))); d$y <- rpois(n, exp(-0.4 + 2e-9 * pmin(d$pop, 5e8)))
  expect_no_warning(m <- count_reg(y ~ pop, data = d, family = "poisson"))
  expect_length(m$separation$rows, 0)
  d$z <- as.numeric(seq_len(n) %in% which(d$y == 0)[1:10]) * 1e7       # separates ten rows, on a large scale
  m <- suppressWarnings(count_reg(y ~ pop + z, data = d, family = "poisson"))
  expect_identical(m$separation$rows, which(d$y == 0)[1:10])
  expect_identical(m$separation$terms, "z")
})

test_that("a reference unit with no positive count is recorded as the other empty units are", {
  skip_on_cran()
  set.seed(33); G <- 12; Tt <- 8
  d <- data.frame(id = factor(rep(seq_len(G), each = Tt)), x = rnorm(G * Tt))
  d$y <- rpois(G * Tt, exp(0.2 + 0.4 * d$x)); d$y[d$id %in% c(1, 7)] <- 0L
  expect_no_warning(m <- count_reg(y ~ x, data = d, family = "poisson", fe = "id"))
  expect_setequal(m$separation$unit_dummies, c("factor(id)1", "factor(id)7"))
  expect_length(m$separation$terms, 0)
  expect_setequal(m$separation$rows, which(d$id %in% c(1, 7)))
  d2 <- d; d2$id <- stats::relevel(d2$id, "3")                  # a unit with events as the reference
  m2 <- count_reg(y ~ x, data = d2, family = "poisson", fe = "id")
  expect_setequal(m2$separation$unit_dummies, m$separation$unit_dummies)
  expect_equal(unname(coef(m)["x"]), unname(coef(m2)["x"]), tolerance = 1e-8)
  expect_equal(m$loglik, m2$loglik, tolerance = 1e-8)
  for (fm in c("negbin", "genpois")) {
    expect_no_warning(k <- count_reg(y ~ x, data = d, family = fm, fe = "id", se = "none"))
    expect_setequal(k$separation$unit_dummies, c("factor(id)1", "factor(id)7"))
  }
})

test_that("the log-likelihood is finite at the supremum when rows are separated", {
  set.seed(34); G <- 25; Tt <- 8
  d <- data.frame(unit = factor(rep(seq_len(G), each = Tt)), t = factor(rep(seq_len(Tt), G)), x = rnorm(G * Tt))
  d$y <- rpois(G * Tt, exp(-0.3 + 0.4 * d$x)); d$y[d$t == 3 | d$unit %in% c(2, 9)] <- 0L
  inf <- !(d$t == 3 | d$unit %in% c(2, 9))                      # the rows that carry information
  g <- stats::glm(y ~ x + unit + t, data = droplevels(d[inf, ]), family = stats::poisson())
  expect_no_warning(m <- count_reg(y ~ x, data = d, family = "poisson", fe = c("unit", "t")))
  expect_true(m$converged)
  expect_equal(m$loglik, as.numeric(logLik(g)), tolerance = 1e-7)
  expect_equal(unname(coef(m)["x"]), unname(coef(g)["x"]), tolerance = 1e-6)
  expect_equal(unname(m$se.beta["x"]), unname(sqrt(diag(vcov(g)))["x"]), tolerance = 1e-5)
  expect_true(is.finite(AIC(m)))
  ## no fixed effects: two dummies, each one only on zero counts, overlapping
  set.seed(35); n <- 400; e <- data.frame(x = rnorm(n)); e$y <- rpois(n, exp(0.1 + 0.3 * e$x))
  z0 <- which(e$y == 0); e$z1 <- as.numeric(seq_len(n) %in% z0[1:40]); e$z2 <- as.numeric(seq_len(n) %in% z0[25:70])
  g <- stats::glm(y ~ x, data = e[-z0[1:70], ], family = stats::poisson())
  for (fm in c("poisson", "negbin")) {
    expect_warning(k <- count_reg(y ~ x + z1 + z2, data = e, family = fm, se = "none"), "z1, z2 together predict")
    expect_true(is.finite(k$loglik))
    expect_identical(k$separation$rows, z0[1:70])
    if (fm == "poisson") expect_equal(k$loglik, as.numeric(logLik(g)), tolerance = 1e-6)
  }
  ## a separating covariate beside an empty unit: the warning names the covariate and counts its rows
  d3 <- d[d$t != 3, ]; z0 <- which(d3$y == 0 & !d3$unit %in% c(2, 9)); d3$z <- as.numeric(seq_len(nrow(d3)) %in% z0[1:6])
  expect_warning(k <- count_reg(y ~ x + z, data = d3, family = "poisson", fe = "unit"), "z predicts a zero count perfectly on 6 row")
  expect_identical(k$separation$terms, "z")
  expect_true(is.finite(k$loglik))
})

test_that("the separated rows are rows of the data as supplied, and rows of weight zero are left out of the check", {
  set.seed(36); G <- 10; Tt <- 6
  d <- data.frame(id = factor(rep(seq_len(G), each = Tt)), x = rnorm(G * Tt))
  d$y <- rpois(G * Tt, exp(0.3 + 0.3 * d$x)) + 1L; d$y[d$id == 4] <- 0L
  d$id[c(2, 5, 11)] <- NA
  m <- count_reg(y ~ x, data = d, family = "poisson", fe = "id")
  expect_setequal(m$separation$rows, which(d$id == 4))
  ## the only positive count where z = 1 has weight zero
  set.seed(37); n <- 200; e <- data.frame(x = rnorm(n)); e$y <- rpois(n, exp(0.2 + 0.3 * e$x))
  z0 <- which(e$y == 0)[1:8]; p1 <- which(e$y > 0)[1]; e$z <- as.numeric(seq_len(n) %in% c(z0, p1)); e$w <- 1; e$w[p1] <- 0
  expect_no_warning(count_reg(y ~ x + z, data = e, family = "poisson", se = "none"))
  expect_warning(k <- count_reg(y ~ x + z, data = e, family = "poisson", weights = "w", se = "none"), "z predicts")
  expect_identical(k$separation$rows, z0)
})

test_that("the separated rows are those of a linear program", {
  skip_on_cran(); skip_if_not_installed("lpSolve")
  lp_rows <- function(X, Y) {                                   # maximal set: max sum t, Xpos g = 0, Xzero g >= t, 0 <= t <= 1
    pos <- Y > 0; A <- X[pos, , drop = FALSE]; B <- X[!pos, , drop = FALSE]; p <- ncol(X); n0 <- nrow(B)
    con <- rbind(cbind(A, -A, matrix(0, nrow(A), n0)), cbind(B, -B, -diag(n0)), cbind(matrix(0, n0, 2 * p), diag(n0)))
    r <- lpSolve::lp("max", c(rep(0, 2 * p), rep(1, n0)), con, c(rep("=", nrow(A)), rep(">=", n0), rep("<=", n0)),
                     c(rep(0, nrow(A) + n0), rep(1, n0)))
    which(!pos)[r$solution[2 * p + seq_len(n0)] > 1e-7]
  }
  nd <- 0L; nsep <- 0L
  for (s in 1:120) {
    set.seed(1000 + s); G <- sample(4:9, 1); Tt <- sample(3:6, 1); n <- G * Tt
    X <- cbind(1, stats::model.matrix(~ factor(rep(seq_len(G), each = Tt)))[, -1], x = rnorm(n) * 10^sample(-3:6, 1),
               d1 = rbinom(n, 1, 0.25), d2 = rbinom(n, 1, 0.2), d3 = rbinom(n, 1, 0.15) * rbinom(n, 1, 0.5))
    if (qr(X)$rank < ncol(X)) next
    Y <- rpois(n, 0.5) * rbinom(n, 1, 0.6)
    if (!any(Y > 0) || all(Y > 0)) next
    r <- underdisp:::.count_separation(X, Y)
    if (!r$converged) nd <- nd + 1L
    ref <- lp_rows(X, Y); nsep <- nsep + (length(ref) > 0)
    if (r$converged) expect_identical(as.integer(r$rows), as.integer(ref), info = paste("seed", 1000 + s))
    else expect_true(all(r$rows %in% ref), info = paste("seed", 1000 + s))    # undetermined: the rows reported are separated
  }
  expect_lte(nd, 3L)                                            # undetermined designs are rare
  expect_gte(nsep, 30L)                                         # and the designs do separate
})
