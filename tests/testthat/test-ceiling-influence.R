## ceiling_influence(): the cases that bind the CPB's ceiling, and the fit without each of them.

ci_data <- function(n = 120, seed = 71) {
  set.seed(seed); x <- rnorm(n)
  data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x, g = sample(letters[1:8], n, replace = TRUE))
}

test_that("the binding cases are those at the largest count their ceiling admits", {
  skip_on_cran()
  d <- ci_data()
  f <- cpb(y ~ x, d, truncated = FALSE, se = "none")
  ci <- ceiling_influence(f, d)
  expect_s3_class(ci, "ceiling_influence")
  ic <- implied_ceiling(f, newdata = d)
  expect_identical(ci$binding$row, which(d$y == ic$max_count))
  expect_gte(nrow(ci$binding), 1L)                       # these data have a binding case; not every fit does
  expect_equal(ci$binding$ceiling, ic$ceiling[ci$binding$row], tolerance = 1e-10)
  expect_equal(ci$full$alpha, as.numeric(f$alpha))
  expect_identical(ci$drops$dropped, ci$binding$row)
  expect_true(all(ci$drops$n_dropped == 1L))
  ## a refit is the model fitted without the case
  i <- ci$binding$row[1L]
  f1 <- cpb(y ~ x, d[-i, ], truncated = FALSE, se = "none")
  expect_equal(ci$drops$alpha[1L], as.numeric(f1$alpha), tolerance = 1e-8)
  expect_equal(unlist(ci$drops[1L, names(f$coefficients)], use.names = FALSE), unname(f1$coefficients), tolerance = 1e-8)
  expect_equal(ci$drops$d_alpha[1L], as.numeric(f1$alpha - f$alpha), tolerance = 1e-8)
  expect_equal(ci$drops$max_ceiling[1L], max(f1$rate / (1 - f1$alpha)), tolerance = 1e-8)
  expect_output(print(ci), "bind it")
  ## a wider definition of binding takes more cases
  expect_gte(nrow(ceiling_influence(f, d, slack = 1, drop = "binding")$binding), nrow(ci$binding))
})

test_that("clusters, every case, and the refused inputs", {
  skip_on_cran()
  d <- ci_data()
  f <- cpb(y ~ x, d, truncated = FALSE, se = "none")
  cg <- ceiling_influence(f, d, by = "g")
  expect_true(all(cg$drops$dropped %in% unique(d$g[cg$binding$row])))
  expect_identical(cg$drops$n_dropped, as.integer(table(d$g)[cg$drops$dropped]))
  u <- cg$drops$dropped[1L]
  expect_equal(cg$drops$alpha[1L], as.numeric(cpb(y ~ x, d[d$g != u, ], truncated = FALSE, se = "none")$alpha), tolerance = 1e-8)
  ca <- ceiling_influence(f, d, by = "g", drop = "all")
  expect_setequal(ca$drops$dropped, unique(d$g))
  expect_error(ceiling_influence(f, d[-1, ]), "rows the model was fit to")
  expect_error(ceiling_influence(f, d, by = "nope"), "'by'")
  fl <- cpb(y ~ x, d, truncated = FALSE, se = "none", support = "floor")
  expect_error(ceiling_influence(fl, d), "King's support")
  expect_error(ceiling_influence(count_reg(y ~ x, d, "poisson", se = "none"), d), "cpb")
  ## a weighted fit: the weights follow the rows
  w <- sample(1:2, nrow(d), replace = TRUE)
  fw <- cpb(y ~ x, d, truncated = FALSE, se = "none", weights = w)
  cw <- ceiling_influence(fw, d)
  i <- cw$binding$row[1L]
  expect_equal(cw$drops$alpha[1L], as.numeric(cpb(y ~ x, d[-i, ], truncated = FALSE, se = "none", weights = w[-i])$alpha), tolerance = 1e-8)
})

test_that("a fixed-effects fit, by unit", {
  skip_on_cran()
  set.seed(72); G <- 12; Tt <- 8; id <- rep(seq_len(G), each = Tt); x <- rnorm(G * Tt)
  d <- data.frame(y = rcpb(G * Tt, exp(1 + rnorm(G, 0, 0.3)[id] + 0.3 * x), 0.5), x = x, id = id)
  f <- cpb_fe(y ~ x, d, fe = "id", se = "none")
  ci <- ceiling_influence(f, d, by = "id")
  expect_gte(nrow(ci$binding), 1L)
  expect_true(all(ci$drops$n_dropped == Tt))
  u <- ci$drops$dropped[1L]
  expect_equal(ci$drops$alpha[1L], as.numeric(cpb_fe(y ~ x, d[d$id != u, ], fe = "id", se = "none")$alpha), tolerance = 1e-6)
})
