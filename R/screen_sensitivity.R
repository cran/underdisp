## ---------------------------------------------------------------------------
## The at-risk statistic under a misspecified mean. With an equidispersed
## (zero-truncated Poisson) truth whose mean the fitted model misspecifies, the
## statistic's probability limit is E[v_F / v*] + E[(m_F - m*)^2 / v*] (true
## moments m_F, v_F; pseudo-true fitted moments m*, v*), which can lie below
## one when the true rates are spread. screen_sensitivity() searches three- and
## four-point covariate designs, the fitted mean log-linear in the design
## variable, for the deepest limit when every true rate lies in the screen's
## fitted range, and again with the implied share of ones among the positives
## held near the observed share.
## ---------------------------------------------------------------------------

.zt_m <- function(l) l / (-expm1(-l))                          # zero-truncated Poisson mean
.zt_v <- function(l) { m <- .zt_m(l); m * (1 + l - m) }        # and variance
.zt_p1 <- function(l) l * exp(-l) / (-expm1(-l))               # P(Y = 1 | Y > 0)

## the pseudo-true log-linear fit to a truth with rates `lam` at design points `u` with weights `w` (Newton on
## the concave expected log-likelihood), and the statistic's probability limit there
.sens_plim <- function(u, w, lam) {
  m <- .zt_m(lam); X <- cbind(1, u); b <- c(sum(w * log(lam)), 0)
  for (it in 1:200) {
    l <- exp(drop(X %*% b)); g <- colSums(w * (m - .zt_m(l)) * X)
    b <- b + solve(crossprod(X * sqrt(w * .zt_v(l))), g)
    if (max(abs(g)) < 1e-12) break
  }
  l <- exp(drop(X %*% b)); v <- .zt_v(lam); ms <- .zt_m(l); vs <- .zt_v(l)
  c(plim = sum(w * (v / vs + (m - ms)^2 / vs)), gn = max(abs(colSums(w * (m - ms) * X))), ones = sum(w * .zt_p1(lam)))
}

## the statistic on `n` draws from a design, averaged over `reps` samples
.sens_sim <- function(d, n, reps, seed) mean(vapply(seq_len(reps), function(s) {
  if (!is.null(seed)) set.seed(7000L + s)
  g <- sample(seq_along(d$u), n, replace = TRUE, prob = d$w); l <- d$lam[g]
  y <- stats::qpois(stats::runif(n, stats::ppois(0, l), 1), l)          # zero-truncated Poisson draws
  f <- .ztp_fisher_fit(cbind(1, d$u[g]), y); lh <- f$lam
  sum((y - .zt_m(lh))^2 / .zt_v(lh)) / (n - f$rank)
}, 0))

## the deepest limit over three- and four-point designs: design points in [0, 4], every weight at least `w_min`,
## every rate in [lo, hi]; a design counts only where the pseudo-true fit's gradient is below 1e-9. `ones_obs`,
## when given, holds the implied share of ones within `ones_tol` of it by a penalty.
.sens_worst <- function(lo, hi, ones_obs = NA, starts = 30L, seed = NULL, w_min = 0.02, ones_tol = 0.02) {
  best <- Inf; bestd <- NULL
  if (!is.null(seed)) set.seed(seed)
  for (K in 3:4) {
    dec <- function(th) {
      e <- exp(th[(K + 1):(2 * K)] - max(th[(K + 1):(2 * K)]))
      list(u = 4 * stats::plogis(th[1:K]), w = w_min + (1 - K * w_min) * e / sum(e),
           lam = lo + (hi - lo) * stats::plogis(th[(2 * K + 1):(3 * K)]))
    }
    obj <- function(th) {
      d <- dec(th)
      r <- tryCatch(.sens_plim(d$u, d$w, d$lam), error = function(e) c(plim = 9, gn = 1, ones = 0))
      if (!is.finite(r[["plim"]]) || r[["gn"]] > 1e-9) return(9)
      r[["plim"]] + if (is.na(ones_obs)) 0 else 50 * max(0, abs(r[["ones"]] - ones_obs) - ones_tol)
    }
    for (s in seq_len(starts)) {
      o <- tryCatch(stats::optim(stats::rnorm(3 * K, 0, 1.5), obj, control = list(maxit = 3000)), error = function(e) NULL)
      if (!is.null(o) && o$value < best) { best <- o$value; bestd <- dec(o$par) }
    }
  }
  if (is.null(bestd)) return(NULL)
  r <- tryCatch(.sens_plim(bestd$u, bestd$w, bestd$lam), error = function(e) NULL)   # the search kept a design without a fit
  if (is.null(r)) return(NULL)
  list(plim = r[["plim"]], ones = r[["ones"]], design = as.data.frame(bestd))
}

#' Sensitivity of the at-risk screen to a misspecified mean
#'
#' The at-risk statistic of [ud_screen()] compares the positive counts with a
#' zero-truncated Poisson at the fitted means, so a value below one can come
#' from underdispersion or, when the true rates are widely spread, from a
#' misspecified mean under an equidispersed truth. `screen_sensitivity()` asks
#' how far below one a misspecified mean alone could put the statistic in the
#' data at hand.
#'
#' Under a zero-truncated Poisson truth with rates the fitted model
#' misspecifies, the statistic converges to
#' \eqn{E[v_F / v^*] + E[(m_F - m^*)^2 / v^*]}, with \eqn{m_F, v_F} the true
#' mean and variance and \eqn{m^*, v^*} those of the pseudo-true fit. The
#' function searches covariate designs of three and four points, the fitted
#' mean log-linear in the design variable, for the lowest such limit when
#' every true rate lies between the 1st and 99th percentiles of the screen's
#' fitted at-risk rates. It searches a second time with the design's implied
#' share of ones among the positive counts held within `ones_tol` of the
#' observed share, which restricts the search to truths that agree with the
#' data on that margin. Every design point carries at least `w_min` of the
#' weight, since a limit driven by a point too light to appear in a sample
#' says nothing about one, and with `validate = TRUE` each reported design is
#' checked by computing the statistic on `n_val` simulated counts.
#'
#' Read the result against the observed statistic. If the observed statistic
#' lies below the deepest limit found with the share of ones matched, a
#' misspecified mean of this kind does not account for it, and `gap` gives the
#' distance in standard deviations of the screen's null. If it lies above,
#' the screen's verdict rests on the mean model being right. The searches are
#' not exhaustive: they report the deepest limit found among three- and
#' four-point designs, from `starts` random starts each.
#' In the companion paper's applications the limit with the share of ones
#' matched was the same from every seed tried, while the limit with the rates
#' alone moved with the seed (0.52 to 0.61 in one screen), so read the latter
#' as an upper bound on the deepest limit and raise `starts` to tighten it.
#'
#' The run takes about a minute at the defaults.
#'
#' @param x A `"ud_screen"` object whose at-risk arm ran.
#' @param starts Random starts of each search.
#' @param validate Logical; simulate the statistic on each reported design.
#' @param n_val Simulated positive counts per validation sample (three samples
#'   are averaged).
#' @param w_min The smallest weight of a design point.
#' @param ones_tol The tolerance on the share of ones in the second search.
#' @param seed A seed for the searches and the validation, so that a result
#'   can be reproduced; the random-number stream is restored afterwards.
#'   `NULL` uses the current stream.
#' @return An object of class `"ud_screen_sensitivity"`: the observed
#'   statistic, its threshold, the rate range and share of ones, and for each
#'   search (`rates_only`, `rates_ones`) the deepest limit (`plim`), its simulated
#'   value (`sim`), the implied share of ones and the design; `gap`, the
#'   deepest matched limit minus the observed statistic in null standard
#'   deviations (the null's standard deviation taken from the threshold as a
#'   5th percentile); `accounted`, `TRUE` when the observed statistic is
#'   not below that limit; and `matched`, `FALSE` when no design has the
#'   observed share of ones. The share of ones of a zero-truncated Poisson
#'   falls as its rate rises, so truths with rates in the searched range have
#'   a share within `ones_attainable`; an observed share outside it cannot be
#'   matched, the second search is not made, and `accounted` is `FALSE`. The
#'   range searched (`rates`) is the fitted 1st to 99th percentile, with the
#'   lower end at least 0.001 and the upper at least 1.5 times the lower.
#' @references Bagozzi, B. E. (2026). Revisiting Underdispersion in Political
#'   Science: Diagnostics and a Typology for Count Data. Companion manuscript,
#'   Appendix A.
#' @seealso [ud_screen()]
#' @examples
#' \donttest{
#' data("peacekeeping", package = "underdisp")
#' s <- ud_screen(contributions ~ factor(iso3), data = peacekeeping, run_cpb = FALSE,
#'                run_gp = FALSE, run_comp = FALSE)
#' screen_sensitivity(s, starts = 5, n_val = 20000)
#' }
#' @export
screen_sensitivity <- function(x, starts = 30L, validate = TRUE, n_val = 200000L, w_min = 0.02, ones_tol = 0.02,
                               seed = 1L) {
  if (!inherits(x, "ud_screen")) stop("'x' must be a ud_screen() result.", call. = FALSE)
  if (is.null(x[["atrisk_rates"]]) || !is.finite(x[["pearson_ztp"]]))
    stop("The screen has no at-risk statistic (its at-risk arm did not run), so there is nothing to check.",
         call. = FALSE)
  .ud_check_whole(starts, "starts"); .ud_check_whole(n_val, "n_val")
  if (!is.numeric(w_min) || length(w_min) != 1L || !is.finite(w_min) || w_min <= 0 || w_min >= 0.25)
    stop("'w_min' must be a single number above 0 and below 0.25.", call. = FALSE)
  if (!is.numeric(ones_tol) || length(ones_tol) != 1L || !is.finite(ones_tol) || ones_tol <= 0)
    stop("'ones_tol' must be a single positive number.", call. = FALSE)
  if (!is.null(seed)) {
    .ud_check_whole(seed, "seed", lower = 0)
    old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv())
    on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv()))
            else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  }
  q <- x[["atrisk_rates"]]; ones <- x[["atrisk_ones"]]
  lo <- max(q[[1L]], 1e-3); hi <- max(q[[2L]], 1.5 * lo)
  one <- function(ones_obs, sd) {
    w <- .sens_worst(lo, hi, ones_obs, starts, if (is.null(seed)) NULL else seed + sd, w_min, ones_tol)
    if (is.null(w)) stop("The search found no design with a converged pseudo-true fit.", call. = FALSE)
    w$sim <- if (validate) .sens_sim(w$design, as.integer(n_val), 3L, seed) else NA_real_
    w[c("plim", "sim", "ones", "design")]
  }
  r1 <- one(NA, 0L)
  ## The share of ones of a zero-truncated Poisson falls as its rate rises, so truths with rates in [lo, hi] have a
  ## share between those of hi and lo. An observed share outside that interval cannot be matched: no equidispersed
  ## truth in the fitted range is like the data in this respect, and no search is made.
  att <- c(.zt_p1(hi), .zt_p1(lo))
  attainable <- is.finite(ones) && ones >= att[1L] - ones_tol && ones <= att[2L] + ones_tol
  r2 <- if (attainable) tryCatch(one(ones, 100L), error = function(e) NULL)
  matched <- !is.null(r2) && abs(r2$ones - ones) <= ones_tol + 1e-6
  if (attainable && !matched)
    warning("The search found no design whose share of ones is within 'ones_tol' of the observed share; the matched ",
            "limit is not reported. Raise 'starts'.", call. = FALSE)
  if (!matched) r2 <- list(plim = NA_real_, sim = NA_real_, ones = if (is.null(r2)) NA_real_ else r2$ones, design = NULL)
  Tst <- x[["pearson_ztp"]]; thr <- x[["ztp_threshold"]]
  sd0 <- if (is.finite(thr) && thr < 1) (1 - thr) / stats::qnorm(0.95) else NA_real_
  structure(list(statistic = Tst, threshold = thr, threshold_method = x[["ztp_threshold_method"]], n_pos = x[["n_pos"]],
                 rates = c(lo, hi), ones = ones, rates_only = r1, rates_ones = r2,
                 ones_attainable = att, matched = matched,
                 gap = (r2$plim - Tst) / sd0, accounted = if (matched) Tst >= r2$plim else if (attainable) NA else FALSE,
                 starts = starts, n_val = if (validate) n_val else NA, w_min = w_min, ones_tol = ones_tol),
            class = "ud_screen_sensitivity")
}

#' @export
print.ud_screen_sensitivity <- function(x, digits = 3, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  cat("Sensitivity of the at-risk statistic to a misspecified mean\n")
  cat(sprintf("  observed statistic %s on %d positive counts (%s threshold %s)\n", f(x$statistic), x$n_pos,
              x$threshold_method, f(x$threshold)))
  cat(sprintf("  fitted at-risk rates, 1st to 99th percentile: %s to %s; share of ones %s\n",
              formatC(x$rates[1L], format = "f", digits = 2), formatC(x$rates[2L], format = "f", digits = 2), f(x$ones)))
  cat("  deepest limit of the statistic found under an equidispersed truth:\n")
  row <- function(lab, r) cat(sprintf("    %-34s %s%s  (implied share of ones %s)\n", lab, f(r$plim),
                                      if (is.finite(r$sim)) paste0(", simulated ", f(r$sim)) else "", f(r$ones)))
  row("rates in the fitted range", x$rates_only)
  if (isFALSE(x$matched)) {
    if (isTRUE(is.na(x$accounted)))
      cat("    and the share of ones matched       not found (see the warning)
")
    else cat(sprintf(paste0("  No equidispersed truth with rates in the fitted range has the observed share of ones (such truths
",
                            "  have a share between %s and %s): a misspecified mean of this kind does not account for the data.
"),
                     f(x$ones_attainable[1L]), f(x$ones_attainable[2L])))
    cat(sprintf("  (three- and four-point designs, %d starts each; the search is not exhaustive)
", x$starts))
    return(invisible(x))
  }
  row("and the share of ones matched", x$rates_ones)
  if (isTRUE(x$accounted)) {
    cat("  The observed statistic is not below the deepest limit with the share of ones matched: a misspecified\n",
        "  mean with equidispersed counts could produce it, so the verdict rests on the mean model.\n", sep = "")
  } else {
    cat(sprintf("  The observed statistic lies below that limit%s: a misspecified mean of this kind does not\n  account for it.\n",
                if (is.finite(x$gap)) sprintf(", by %s null standard deviations", formatC(x$gap, format = "f", digits = 1)) else ""))
  }
  cat(sprintf("  (three- and four-point designs, %d starts each; the search is not exhaustive)\n", x$starts))
  invisible(x)
}
