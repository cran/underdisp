## screen_influence(): the at-risk statistic of ud_screen() without each case or cluster.

si_data <- function(n = 400, seed = 91) {
  set.seed(seed); x <- rnorm(n); g <- sample(letters[1:10], n, replace = TRUE)
  N <- pmax(round(exp(1.4 + 0.4 * x) / 0.6), 1)
  data.frame(y = rbinom(n, N, 0.6), x = x, g = g, stringsAsFactors = FALSE)
}
si_screen <- function(f, d, ...) ud_screen(f, d, run_cpb = FALSE, run_gp = FALSE, run_comp = FALSE, ...)

test_that("a leave-out statistic is the screen's statistic on the data without that cluster", {
  d <- si_data(); s <- si_screen(y ~ x, d)
  si <- screen_influence(s, d, by = "g")
  expect_s3_class(si, "screen_influence")
  expect_equal(si$full$statistic, s$pearson_ztp, tolerance = 1e-5)
  expect_identical(nrow(si$drops), 10L)
  expect_setequal(si$drops$dropped, letters[1:10])
  for (u in si$drops$dropped[1:3]) {
    s1 <- si_screen(y ~ x, d[d$g != u, ])
    r <- si$drops[si$drops$dropped == u, ]
    expect_equal(r$statistic, s1$pearson_ztp, tolerance = 1e-5)
    expect_equal(r$threshold, s1$ztp_threshold, tolerance = 1e-12)        # the calibrated rule at the refit's positives
    expect_identical(r$n_dropped, sum(d$g == u & d$y > 0))
    expect_equal(r$d_statistic, r$statistic - si$full$statistic)
  }
  expect_equal(sum(si$contributions$share), 1); expect_equal(sum(si$contributions$share_counts), 1)
  expect_identical(sum(si$contributions$n_pos), s$n_pos)
  expect_false(any(si$drops$changed))
  expect_output(print(si), "no single omission changes the verdict")
})

test_that("a cluster that carries the verdict is named", {
  d <- si_data()
  set.seed(92); w <- data.frame(y = rnbinom(40, mu = 6, size = 0.6) + 1L, x = rnorm(40), g = "wild", stringsAsFactors = FALSE)
  dd <- rbind(d, w); s <- si_screen(y ~ x, dd)
  expect_false(identical(s$verdict_atrisk, "UNDERDISPERSED"))
  si <- screen_influence(s, dd, by = "g")
  r <- si$drops[si$drops$dropped == "wild", ]
  expect_identical(r$verdict, "under"); expect_true(r$changed)
  expect_identical(si$drops$dropped[si$drops$changed], "wild")
  expect_lt(r$d_statistic, 0)
  cw <- si$contributions[si$contributions$unit == "wild", ]
  expect_gt(cw$share, cw$share_counts)                    # it holds more of the statistic than of the counts
  expect_output(print(si), "the verdict changes without: wild")
})

test_that("cases, the cap on refits, the bootstrap threshold and the refusals", {
  d <- si_data(150, 93); s <- si_screen(y ~ x, d)
  si <- screen_influence(s, d, max_refits = 6L)
  expect_identical(nrow(si$drops), 6L); expect_identical(nrow(si$contributions), s$n_pos)
  expect_true(all(si$drops$n_dropped == 1L))
  i <- si$drops$dropped[1L]
  expect_equal(si$drops$statistic[1L], si_screen(y ~ x, d[rownames(d) != i, ])$pearson_ztp, tolerance = 1e-5)
  expect_output(print(si), "those that move the statistic most")
  set.seed(5); sb <- si_screen(y ~ x, d, ztp_threshold = "bootstrap", ztp_boot_B = 60L, nb_boot = FALSE)
  d$g2 <- rep(1:5, 30)
  b0 <- screen_influence(sb, d, by = "g2")
  expect_true(all(b0$drops$threshold == sb$ztp_threshold))               # the full data's threshold by default
  set.seed(6); b1 <- screen_influence(sb, d, by = "g2", rethreshold = TRUE, B = 40L)
  expect_true(all(is.finite(b1$drops$threshold))); expect_false(all(b1$drops$threshold == sb$ztp_threshold))
  expect_equal(b1$drops$statistic, b0$drops$statistic)
  expect_error(screen_influence(s, d, rethreshold = TRUE), "applies to a screen with ztp_threshold")
  expect_error(screen_influence(s, d[-1, ]), "does not reproduce")
  expect_error(screen_influence(s, d, by = "nope"), "must name one column")
  expect_error(screen_influence(1, d), "must be a ud_screen")
  tiny <- data.frame(y = c(1, 2, 0, 0, 3, 0, 1, 0), x = rnorm(8))
  expect_error(screen_influence(suppressWarnings(si_screen(y ~ x, tiny)), tiny), "no at-risk statistic")
})
