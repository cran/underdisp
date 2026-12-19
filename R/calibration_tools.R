## ---------------------------------------------------------------------------
## Calibration of held-out forecasts, from the forecast table: the
## non-randomized PIT, the marginal calibration diagram, and the score-based
## calibration test.
## ---------------------------------------------------------------------------

## the forecast table behind `x`: a "ud_forecast", a "cv_score" (its held-out rows), or a fit with `newdata`
.fc_get <- function(x, newdata = NULL, weights = NULL, offset = NULL, what, need_P = FALSE, heldout = FALSE) {
  if (inherits(x, c("ud_forecast", "cv_score")) && (!is.null(newdata) || !is.null(weights) || !is.null(offset)))
    stop("'newdata', 'weights' and 'offset' are for a fitted model; a forecast table or a cv_score() result already ",
         "holds its rows and their weights.", call. = FALSE)
  fc <- if (inherits(x, "ud_forecast")) x
        else if (inherits(x, "cv_score")) {
          if (is.null(x$forecast))
            stop(what, " needs the held-out forecast table, which this cv_score() result does not hold (it was made ",
                 "with 'kmax', or on the floor support, or every fold failed).", call. = FALSE)
          x$forecast
        } else {
          .fc_no_floor(x, what)
          score(x, newdata = newdata, weights = weights, offset = offset, detail = TRUE)
        }
  if (heldout && !isTRUE(fc$heldout))
    stop(what, " is for held-out counts: give 'newdata', or a cv_score() result. In sample the fitted parameters ",
         "have been tuned to the same counts, and the test's reference distribution does not hold.", call. = FALSE)
  if (need_P && is.null(fc$P))
    stop(what, " needs the table of predicted probabilities; run cv_score() with keep_prob = TRUE.", call. = FALSE)
  fc
}

## a vector with one value per scored row: a column of `newdata`, values for the scored rows, or (for a
## cv_score() result) "unit" or "time" as recorded there, or values for all rows of its data
.fc_rowvec <- function(v, fc, newdata, name) {
  n <- nrow(fc$rows)
  if (is.character(v) && length(v) == 1L && !is.null(newdata) && v %in% names(newdata)) v <- newdata[[v]]
  else if (is.character(v) && length(v) == 1L && n != 1L) {
    if (identical(v, "unit") && !is.null(fc$unit)) v <- fc$unit
    else if (identical(v, "time") && !is.null(fc$time)) v <- fc$time
    else stop("'", name, "' must be a column name of 'newdata' or one value per scored row.", call. = FALSE)
  }
  if (length(v) != n && !is.null(fc$n_data) && length(v) == fc$n_data) v <- v[fc$index]
  if (length(v) != n && !is.null(fc$kept) && length(v) == fc$n_newdata) v <- v[fc$kept]   # rows of newdata left unscored
  if (length(v) != n)
    stop("'", name, "' must have one value per scored row (", n, ")",
         if (!is.null(fc$n_data)) paste0(" or per row of the cross-validated data (", fc$n_data, ")"), ".", call. = FALSE)
  if (anyNA(v)) stop("'", name, "' has missing values.", call. = FALSE)
  v
}

#' The non-randomized probability integral transform of count forecasts
#'
#' For a count y with predicted distribution function F, the probability
#' integral transform is not one number but the interval from F(y - 1) to
#' F(y). `pit()` returns those two values for every scored count and the mean
#' PIT distribution function of Czado, Gneiting and Held (2009), which for
#' calibrated forecasts is the diagonal in expectation. [pit_hist()] draws
#' its histogram.
#'
#' A count to which the model gives no probability has a transform that is a
#' point, not an interval: at one for a count above the model's support (above
#' a CPB's ceiling), where F(y - 1) = F(y) = 1, and at zero for a count below
#' it (a zero of a unit a hurdle holds at certain participation), where both
#' are 0. `n_outside` counts the scored counts whose predicted probability is
#' at or below 1e-12, which are these and any count far in a tail.
#'
#' @param x A fitted model of the package, a forecast table
#'   (`score(..., detail = TRUE)`), or a [cv_score()] result (its held-out
#'   rows). The held-out tools are for fits on King's support.
#' @param newdata,weights,offset For a fitted model: held-out rows and their
#'   frequency weights and offset, as in [score()]. The rows must not be among
#'   those the model was fit to. Without `newdata` the transform is in sample,
#'   where a model looks better calibrated than it is.
#' @param points Number of points of the unit interval at which the mean
#'   distribution function is given (default 101).
#' @return An object of class `"ud_pit"`: `lower` and `upper`, F(y - 1) and
#'   F(y) for each count; `u` and `cdf`, the mean PIT distribution function;
#'   and `n_outside`. Its `plot()` method draws `cdf` against the diagonal.
#' @references Czado, C., Gneiting, T. and Held, L. (2009). Predictive model
#'   assessment for count data. *Biometrics* 65(4), 1254-1261.
#' @seealso [pit_hist()], [marginal_calibration()], [calibration_test()]
#' @examples
#' set.seed(1); n <- 400; x <- rnorm(n)
#' d <- data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
#' fit <- count_reg(y ~ x, d[1:300, ], "poisson", se = "none")
#' p <- pit(fit, newdata = d[301:400, ])
#' plot(p)
#' @export
pit <- function(x, newdata = NULL, weights = NULL, offset = NULL, points = 101L) {
  fc <- .fc_get(x, newdata, weights, offset, "pit()")
  .ud_check_whole(points, "points", lower = 2)
  ok <- is.finite(fc$rows$F_lower) & is.finite(fc$rows$F_upper)
  ## a cumulated distribution can end a rounding step above one; a point mass at one must stay at one
  lo <- pmin(pmax(fc$rows$F_lower[ok], 0), 1); up <- pmin(pmax(fc$rows$F_upper[ok], 0), 1); w <- fc$weights[ok]
  u <- seq(0, 1, length.out = points); den <- pmax(up - lo, 1e-12)
  ## a count with no probability has lower = upper: a point mass there (at one above the support, at zero below)
  cdf <- vapply(u, function(uu) sum(w * ifelse(uu >= up, 1, pmin(pmax((uu - lo) / den, 0), 1))) / sum(w), 0)
  structure(list(lower = fc$rows$F_lower, upper = fc$rows$F_upper, u = u, cdf = cdf, weights = fc$weights, n = sum(w),
                 n_outside = fc$n_outside, heldout = isTRUE(fc$heldout)), class = "ud_pit")
}

#' @export
print.ud_pit <- function(x, digits = 3, ...) {
  cat(sprintf("Non-randomized PIT of %s %s counts\n", format(x$n, scientific = FALSE), if (x$heldout) "held-out" else "in-sample"))
  cat(sprintf("  largest distance of the mean PIT distribution function from the diagonal: %s\n",
              formatC(max(abs(x$cdf - x$u)), format = "f", digits = digits)))
  if (x$n_outside) cat(sprintf("  %s count%s with predicted probability at or below 1e-12 (outside the model's support, or far in its tail)\n",
                               format(x$n_outside, scientific = FALSE), if (x$n_outside == 1) "" else "s"))
  invisible(x)
}

#' @method plot ud_pit
#' @export
plot.ud_pit <- function(x, main = "PIT distribution function", xlab = "u", ylab = "Mean PIT distribution function",
                        xlim = c(0, 1), ylim = c(0, 1), ...) {
  graphics::plot(x$u, x$cdf, type = "l", lwd = 2, xlim = xlim, ylim = ylim, main = main, xlab = xlab, ylab = ylab, ...)
  graphics::abline(0, 1, col = "firebrick", lty = 2, lwd = 2)
  invisible(x)
}

#' Marginal calibration of count forecasts
#'
#' Sets the average predicted probability of each count beside the share of
#' the scored counts that took that value. Forecasts are marginally
#' calibrated when the two agree (Gneiting, Balabdaoui and Raftery 2007); the
#' differences show which counts the model predicts too often or too rarely.
#' The mean predictive standard deviation is returned as a measure of
#' sharpness, which among calibrated forecasts should be as small as
#' possible.
#'
#' A model has been tuned to the counts it was fit to, so in sample the
#' diagram flatters it. It is meant for held-out counts.
#'
#' @inheritParams pit
#' @param kmax Largest count shown on its own; larger counts are pooled into
#'   a last row. The default is the largest scored count.
#' @return An object of class `"ud_marcal"`: `table`, a data frame of `count`,
#'   `predicted`, `observed` and their `difference` (predicted minus
#'   observed); and `sharpness`. Its `plot()` method draws the differences.
#' @references Gneiting, T., Balabdaoui, F. and Raftery, A. E. (2007).
#'   Probabilistic forecasts, calibration and sharpness. *Journal of the Royal
#'   Statistical Society B* 69(2), 243-268.
#'
#'   Czado, C., Gneiting, T. and Held, L. (2009). Predictive model assessment
#'   for count data. *Biometrics* 65(4), 1254-1261.
#' @seealso [pit()], [calibration_test()], [rootogram()]
#' @examples
#' set.seed(1); n <- 400; x <- rnorm(n)
#' d <- data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
#' fit <- count_reg(y ~ x, d[1:300, ], "poisson", se = "none")
#' marginal_calibration(fit, newdata = d[301:400, ])
#' @export
marginal_calibration <- function(x, newdata = NULL, weights = NULL, offset = NULL, kmax = NULL) {
  fc <- .fc_get(x, newdata, weights, offset, "marginal_calibration()", need_P = TRUE)
  ok <- stats::complete.cases(fc$P) & fc$weights > 0                    # a row of weight zero is no row
  y <- fc$rows$y[ok]; w <- fc$weights[ok]; P <- fc$P[ok, , drop = FALSE]; K <- fc$K
  if (is.null(kmax)) kmax <- max(y) else .ud_check_whole(kmax, "kmax", lower = 0)
  kmax <- min(as.integer(kmax), K)
  pred <- colSums(P * w) / sum(w)
  pk <- pred[seq_len(kmax + 1L)]; obs <- vapply(0:kmax, function(k) sum(w[y == k]), 0) / sum(w)
  lab <- as.character(0:kmax)
  if (kmax < K || any(y > kmax)) {                              # the counts above kmax, pooled
    pk <- c(pk, max(1 - sum(pk), 0)); obs <- c(obs, sum(w[y > kmax]) / sum(w)); lab <- c(lab, paste0(kmax + 1L, "+"))
  }
  structure(list(table = data.frame(count = lab, predicted = pk, observed = obs, difference = pk - obs, stringsAsFactors = FALSE),
                 sharpness = fc$means[["sd"]], n = sum(w), heldout = isTRUE(fc$heldout)), class = "ud_marcal")
}

#' @export
print.ud_marcal <- function(x, digits = 3, ...) {
  cat(sprintf("Marginal calibration of %s %s counts: average predicted probability and observed share of each count\n",
              format(x$n, scientific = FALSE), if (x$heldout) "held-out" else "in-sample"))
  print(format(x$table, digits = digits, nsmall = digits), row.names = FALSE)
  cat(sprintf("  largest difference %s; sharpness (mean predictive standard deviation) %s\n",
              formatC(max(abs(x$table$difference)), format = "f", digits = digits), formatC(x$sharpness, format = "f", digits = digits)))
  invisible(x)
}

#' @method plot ud_marcal
#' @export
plot.ud_marcal <- function(x, main = "Marginal calibration", xlab = "Count", ylab = "Predicted minus observed share",
                           ylim = range(0, x$table$difference), ...) {
  t <- x$table; k <- seq_len(nrow(t))
  graphics::plot(k, t$difference, type = "h", lwd = 3, col = "grey55", xaxt = "n", main = main, xlab = xlab, ylab = ylab,
                 ylim = ylim, ...)
  graphics::axis(1, at = k, labels = t$count); graphics::points(k, t$difference, pch = 19, col = "firebrick")
  graphics::abline(h = 0, col = "grey40")
  invisible(x)
}

## for every row, the mean and variance of the score of a count drawn from the row's own predicted distribution
.fc_score_moments <- function(P, which) {
  K <- ncol(P) - 1L; ks <- 0:K
  if (which == "dss") {
    m <- as.numeric(P %*% ks); dev <- outer(m, ks, function(a, b) (b - a)^2)
    v <- rowSums(P * dev); m4 <- rowSums(P * dev^2)
    return(list(E = 1 + log(v), V = pmax((m4 - v^2) / v^2, 0), ok = !is.na(v) & v >= 1e-12))
  }
  ## the RPS of the count k: the sum over j < k of F(j)^2 plus the sum over j >= k of (1 - F(j))^2
  cdf <- .row_cdf(P)
  A <- cbind(0, t(apply(cdf^2, 1, cumsum))[, seq_len(K), drop = FALSE])               # sum over j < k
  B <- t(apply((1 - cdf)^2, 1, function(r) rev(cumsum(rev(r)))))                      # sum over j >= k
  if (K == 0L) { A <- matrix(0, nrow(P), 1L); B <- matrix((1 - cdf)^2, ncol = 1L) }
  S <- A + B
  E <- rowSums(P * S)
  list(E = E, V = pmax(rowSums(P * S^2) - E^2, 0), ok = !is.na(E))
}

## The variance that the estimation error of a fit's parameters adds to the sum, over the held-out rows `use`, of
## scale_i * (s_i - E_i). The score is proper, so at the true parameters the expected derivative of s_i is zero, and
## sum_i scale_i d_i(theta_hat) = sum_i scale_i d_i(theta_0) - (theta_hat - theta_0)' sum_i scale_i dE_i/dtheta to
## first order. The held-out rows are independent of the fitted ones, so the two terms' variances add, and the
## second is the variance of sum_i scale_i E_i(theta) over the fit's bootstrap draws or, by the delta method, over
## its covariance matrix: the rule of .qoi_ci(). `scale` is the rows' weights (Z) or the weights over the square
## root of V_i at the estimate (Zstar). No variance is added (`why`) for a forecast table, which does not hold the
## fit; for a fit without draws or a covariance of all its parameters; and for rows that enter at a parameter the
## draws do not carry (.qoi_par()'s `own`). The predicted distributions are evaluated on the counts 0..K of the
## forecast table, and the derivative is taken with two Richardson iterations: the sum is smooth in the parameters,
## and every evaluation is the predicted distribution of every held-out row.
.fc_est_var <- function(x, newdata, weights, offset, which, use, scale, K) {
  none <- function(why) list(add = 0, method = "none", why = why)
  if (inherits(x, c("ud_forecast", "cv_score"))) return(none("table"))
  p <- tryCatch(.qoi_par(x), error = function(e) NULL)
  if (is.null(p) || (is.null(p$draws) && is.null(p$vc))) return(none("no covariance"))
  if (any(p$own(newdata))) return(none("own"))
  qfun <- function(th) {
    P <- suppressWarnings(suppressMessages(.pmf_and_y_newdata(p$set(th), newdata, K, offset)))$P
    sum(scale * .fc_score_moments(P, which)$E[use])
  }
  ci <- tryCatch(.qoi_ci(qfun, p$theta, p$draws, p$vc, recenter = isTRUE(p$recenter),
                         hold = if (is.null(p$hold)) character(0) else p$hold, bounds = p$bounds, rich = 2L),
                 error = function(e) NULL)
  if (is.null(ci) || !is.finite(ci$se)) return(none("no covariance"))
  list(add = ci$se^2, method = ci$method, why = "", k = length(p$theta))
}

#' Test of the calibration of held-out count forecasts
#'
#' Tests whether held-out counts behave as draws from their predicted
#' distributions, by the score-based test of Wei and Held (2014). If each
#' count were drawn from its own predicted distribution, its score would
#' have a mean and a variance that the distribution itself gives; the test
#' compares the scores realized with those means.
#'
#' With s_i the score of count i and E_i, V_i the mean and variance of the
#' score of a draw from the i-th predicted distribution, the statistic is
#' \deqn{Z = \sum_i (s_i - E_i) / \sqrt{\sum_i V_i},}
#' and `statistic = "Zstar"` gives the standardized form,
#' \eqn{n^{-1/2} \sum_i (s_i - E_i) / \sqrt{V_i}}, which the authors recommend
#' for forecasts with small rates (in their simulations the gain is for the
#' Dawid-Sebastiani score). Both are referred to the standard normal,
#' two-sided. A positive value says the realized scores are worse than
#' these forecasts would earn if the counts were drawn from them; a negative
#' value that they are better, as happens when the predicted distributions
#' are too wide (a Poisson forecast of underdispersed counts). The scores are
#' the ranked probability score over the whole support (`"rps"`) and the
#' Dawid-Sebastiani score (`"dss"`).
#'
#' Wei and Held derive the test for predicted distributions that are known
#' and counts that are independent, and name dependent forecasts as an open
#' extension. Two things depart from those conditions here.
#'
#' The forecasts come from estimated parameters. The scores are proper, so
#' the estimation error does not shift their mean to first order, but it does
#' shift the means E_i that are subtracted, and the sum of the differences
#' then has a variance above the sum of the V_i, by a term that grows with
#' the number of scored rows relative to the training rows. For a fitted
#' model with `newdata` the test adds that term (`estimation = TRUE`): the
#' variance of the sum of the E_i over the fit's bootstrap draws or, by the
#' delta method, over the covariance matrix the fit reports, by the rule of
#' the package's intervals. It takes the held-out rows as independent of the
#' rows the model was fit to. The term cannot be added for a fit without
#' standard errors (a `cpb()` fit needs its bootstrap), for a forecast
#' table, which does not hold the fit, or for rows that enter at a unit's own
#' fixed effect, which the bootstrap draws do not carry; the result says
#' which, and the test warns when such a fit scores more than 0.25 counts
#' per training count.
#'
#' Simulations with calibrated forecasts from estimated Poisson, negative
#' binomial and CPB regressions show what the term is worth (rejection rates
#' at the 5 percent level, 1,000 replications, much the same for both scores
#' and both statistics; 400 for the CPB, whose fits carry 100 bootstrap
#' draws). Without it, the test rejects in 4 to 7 percent of samples with
#' 0.05 scored counts per training count and in 5 to 9 percent with 0.25.
#' With as many scored as training counts it rejects in 6 to 8 percent for
#' the Poisson and 9 to 19 percent for the two models with a dispersion
#' parameter, and with ten times as many in 25 to 28 and 50 to 55 percent.
#' With it, a model with one covariate rejects in 4 to 7 percent of samples
#' for the Poisson and 5 to 8 percent for the negative binomial at every
#' ratio from 0.05 to 10, and the CPB in 4 to 6 percent on 2,000 training
#' counts, 5 to 9 percent on 500 and 7 to 12 percent on 200. Against a
#' Poisson forecast of negative binomial or CPB counts the test with the
#' term rejects in 77 to 96 percent of samples on 50 scored counts and in
#' more than 99 percent on 100.
#'
#' The term corrects the variance of the statistic and not its centre. A
#' fitted model scores a little worse on new counts than its own forecasts
#' expect, which moves the statistic by a multiple of k sqrt(n) / m standard
#' deviations, for k estimated parameters (the intercept and any dispersion
#' parameter among them), n scored counts and m training counts. The
#' multiple is not a constant. In simulations of Poisson regressions with
#' eight covariates it was about 0.5 at ten scored counts per training count,
#' 0.66 to 0.85 at up to 2.5, and 0.97 for the Dawid-Sebastiani score at a
#' mean near one; it is larger for that score than for the ranked probability
#' score and at small means. With one covariate the shift is small
#' throughout. With eight covariates the test with the term rejects in 6
#' percent of samples on 2,000 training counts; on 400 training and 400
#' scored counts in 7 to 9 percent; and on 200 training counts in 13 to 14
#' percent with 500 scored counts and 20 to 23 percent with 2,000 (38 to 42
#' percent without the term). The result holds k sqrt(n) / m as `shift`, an
#' upper bound of the move in these simulations, and the test warns when it
#' is above a quarter of a standard deviation.
#'
#' The forecasts of a [cv_score()] result come from several fits, and the
#' term is not added. With a rolling origin and an expanding window the
#' result reports the scored counts per training count, fit by fit, and the
#' test behaves much as for one fit without the term at that ratio: over
#' ten origins from 200 training counts it rejects in 5 to 7 percent of
#' samples for the Poisson and 8 to 11 percent for the negative binomial.
#' K-fold forecasts and those of a sliding window are another case: the
#' scored counts are also among the counts that other fits were trained on,
#' and the test then tends to reject too rarely. On 5-fold forecasts it
#' rejects in 3 to 5 percent of samples for a Poisson with a mean near 3,
#' and almost never for a Poisson with a mean below 1 or for a negative
#' binomial, whose fitted dispersion absorbs what the test looks for. With
#' a sliding window it rejects in 4 to 7 percent for the Poisson, and for
#' the negative binomial anywhere from under 1 to 11 percent by score and
#' statistic. A rejection on K-fold forecasts stands, and a result that
#' does not reject is no evidence of calibration. On sliding-window
#' forecasts neither a rejection nor its absence is firm evidence. The
#' printed result says which case applies.
#'
#' The rows of a panel are dependent within units. For that, `cluster` gives a
#' form that is this package's and not the paper's: the differences are summed
#' within clusters and their variance is estimated between clusters, with a t
#' reference on the clusters less one, which is approximate with few clusters
#' or clusters of very unequal size. In simulations with calibrated forecasts
#' and clusters of ten counts correlated at 0.5, the test without `cluster`
#' rejects in 23 to 34 percent of samples; with it, in 9 to 12 percent on 20
#' clusters and 6 to 7 percent on 100 for the ranked probability score, and
#' in 11 to 18 and 6 to 8 percent for the Dawid-Sebastiani score.
#'
#' In the paper's simulations, with means near 20, the test finds forecasts
#' that are too narrow from a few dozen counts and forecasts that are too wide
#' from about a hundred. With low counts (means near 2) the power in the
#' harder of their two cases stays low: at 500 counts, 0.34 for Z and 0.57 for
#' Zstar with the ranked probability score (their Table 5).
#'
#' The test is not given in sample. The paper also gives it for the log
#' score; it is not given here, where a count outside a bounded support has
#' no log score but the floor of 1e-12.
#'
#' @inheritParams pit
#' @param score `"rps"` (the default) or `"dss"`.
#' @param statistic `"Z"` (the default) or `"Zstar"`.
#' @param cluster Optional clusters of dependent rows: a column name of
#'   `newdata`, or one value per scored row; for a [cv_score()] result made
#'   with `unit` or `time`, `"unit"` or `"time"`, or one value per row of its
#'   data.
#' @param estimation Whether the variance includes the estimation error of
#'   the forecasts of a fitted model (the default); `FALSE` gives the paper's
#'   statistic, which takes the forecasts as known.
#' @return An object of class `"ud_calibration_test"`: the `statistic`, its
#'   `p.value`, the mean realized score `mean_score` and the mean the scores
#'   would have if the counts were drawn from the forecasts `expected`, the
#'   number of counts `n` and of clusters `n_clusters`, the scored counts per
#'   training count `ratio` (taken fit by fit and averaged over the scored
#'   counts), and `n_dropped`, the counts left out because their score has no
#'   variance under their predicted distribution (`n_missed` of them forecasts
#'   with all their probability on a count other than the one observed). `estimation` is how the estimation error entered
#'   the variance (`"delta"`, `"bootstrap (stored)"` or `"none"`) and
#'   `estimation_share` its share of the variance. `shift` is an upper bound of the
#'   move of the statistic's centre, in standard deviations, that estimating
#'   the forecasts causes (for one fit with the term in the variance; `NA`
#'   otherwise).
#' @references Wei, W. and Held, L. (2014). Calibration tests for count data.
#'   *TEST* 23(4), 787-805.
#' @seealso [pit()], [marginal_calibration()], [score_test()]
#' @examples
#' set.seed(1); n <- 2200; x <- rnorm(n)
#' d <- data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
#' fit <- count_reg(y ~ x, d[1:2000, ], "poisson", se = "none")
#' calibration_test(fit, newdata = d[2001:2200, ])
#' @export
calibration_test <- function(x, newdata = NULL, weights = NULL, offset = NULL, score = c("rps", "dss"),
                             statistic = c("Z", "Zstar"), cluster = NULL, estimation = TRUE) {
  score <- match.arg(score); statistic <- match.arg(statistic)
  if (!is.logical(estimation) || length(estimation) != 1L || is.na(estimation))
    stop("'estimation' must be TRUE or FALSE.", call. = FALSE)
  fc <- .fc_get(x, newdata, weights, offset, "calibration_test()", need_P = TRUE, heldout = TRUE)
  if (!is.null(fc$kept)) {                                    # the estimation term works on the scored rows
    n_new <- fc$n_newdata
    if (is.numeric(weights) && length(weights) == n_new) weights <- weights[fc$kept]
    if (is.numeric(offset) && length(offset) == n_new) offset <- offset[fc$kept]
    if (!is.null(cluster) && !(is.character(cluster) && length(cluster) == 1L) && length(cluster) == n_new) cluster <- cluster[fc$kept]
    newdata <- newdata[fc$kept, , drop = FALSE]
  }
  y <- fc$rows$y; w <- fc$weights
  mo <- .fc_score_moments(fc$P, score)
  s <- if (score == "rps") fc$rows$rps else { m <- fc$rows$mean; v <- fc$rows$var; ifelse(mo$ok, (y - m)^2 / v + log(v), NA_real_) }
  ## a predicted distribution on one count has a score without variance. The ranked probability score of such a
  ## count still enters Z (its miss adds to the sum and nothing to the variance); Zstar and the Dawid-Sebastiani
  ## score cannot use it.
  need_v <- statistic == "Zstar" || score == "dss"
  use <- w > 0 & mo$ok & is.finite(s) & is.finite(mo$V) & (if (need_v) mo$V > 1e-12 else TRUE)
  zero_v <- w > 0 & !is.na(fc$rows$var) & fc$rows$var < 1e-12
  n_dropped <- sum(w[w > 0 & !use]); n_missed <- sum(w[zero_v & !use & abs(y - fc$rows$mean) > 1e-6])
  if (sum(w[use]) < 2) stop("Fewer than two counts have a score with a variance under their predicted distribution.", call. = FALSE)
  d <- (s - mo$E)[use]; V <- mo$V[use]; wk <- w[use]
  cl <- if (is.null(cluster)) NULL else .fc_rowvec(cluster, fc, newdata, "cluster")[use]
  est <- if (estimation) .fc_est_var(x, newdata, weights, offset, score, use, if (statistic == "Zstar") wk / sqrt(V) else wk, ncol(fc$P) - 1L)
         else list(add = 0, method = "none", why = "off")
  if (statistic == "Zstar") { d <- d / sqrt(V); V <- rep(1, length(V)) }
  if (is.null(cl)) {
    if (sum(wk * V) <= 0) stop("Every predicted distribution has all its probability on one count.", call. = FALSE)
    v0 <- sum(wk * V); z <- sum(wk * d) / sqrt(v0 + est$add); G <- NA_integer_
    p <- 2 * stats::pnorm(-abs(z))
  } else {
    Tg <- as.numeric(rowsum(wk * d, as.character(cl))); G <- length(Tg)
    if (G < 2L) stop("'cluster' has one cluster only.", call. = FALSE)
    v0 <- G / (G - 1) * sum((Tg - mean(Tg))^2); z <- sum(Tg) / sqrt(v0 + est$add)
    p <- 2 * stats::pt(-abs(z), G - 1L)
  }
  ## scored counts per training count, fit by fit (a rolling design has one fit for each origin), averaged over the scored counts
  ntr <- fc$n_train
  ratio <- if (is.null(ntr)) NA_real_ else {
    fo <- if (is.null(fc$fold)) rep(1L, length(use)) else match(fc$fold, unique(fc$fold))
    sc <- as.numeric(rowsum(wk, fo[use])); tr <- as.numeric(tapply(rep_len(ntr, length(use))[use], fo[use], function(v) v[1L]))
    sum(sc * (sc / tr)) / sum(sc)
  }
  ## one fit whose estimation error is not in the variance, on many scored counts: the test rejects too often
  if (estimation && is.null(fc$design) && est$why %in% c("table", "no covariance") && is.finite(ratio) && ratio > 0.25)
    warning(sprintf("calibration_test(): %s scored counts per training count, and the estimation error of the forecasts is not in the variance, so the test rejects calibrated forecasts too often (see its help page). ",
                    formatC(ratio, format = "f", digits = 2)),
            if (est$why == "table") "Give the fitted model and 'newdata' in place of the forecast table."
            else "Fit the model with standard errors (for cpb() and the other models without an analytic covariance matrix, a bootstrap).",
            call. = FALSE)
  ## one fit with the term in the variance: the term does not correct the centre of the statistic, which estimating k
  ## parameters on m counts moves by 0.5 to 1 times k sqrt(n) / m standard deviations on n scored counts (the simulations
  ## of the help page); the bound is reported; m = n / ratio
  shift <- if (!identical(est$method, "none") && is.null(fc$design) && !is.null(est$k) && is.finite(ratio))
    est$k * ratio / sqrt(sum(wk)) else NA_real_
  if (is.finite(shift) && shift > 0.25)
    warning(sprintf("calibration_test(): with %d estimated parameters, %s scored counts and %s training counts, estimating the forecasts moves the statistic by up to %s standard deviations. The variance term does not correct this, so the test rejects calibrated forecasts too often (see its help page).",
                    est$k, format(sum(wk), scientific = FALSE), format(round(sum(wk) / ratio), scientific = FALSE),
                    formatC(shift, format = "f", digits = 1)), call. = FALSE)
  structure(list(statistic = z, p.value = p, score = score, form = statistic, mean_score = sum(wk * s[use]) / sum(wk),
                 expected = sum(wk * mo$E[use]) / sum(wk), n = sum(wk), n_dropped = n_dropped, n_missed = n_missed, n_clusters = G,
                 ratio = ratio, kfold = !is.null(fc$design) && !identical(fc$design, "rolling"),
                 sliding = identical(fc$design, "rolling") && !is.null(fc$window),
                 estimation = est$method, estimation_share = est$add / (v0 + est$add), estimation_why = est$why, shift = shift),
            class = "ud_calibration_test")
}

#' @export
print.ud_calibration_test <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  cat(sprintf("Calibration test of %s held-out counts (%s, statistic %s%s)\n", format(x$n, scientific = FALSE),
              if (x$score == "rps") "ranked probability score" else "Dawid-Sebastiani score", x$form,
              if (is.na(x$n_clusters)) "" else sprintf(", %d clusters", x$n_clusters)))
  cat(sprintf("  mean score %s; %s if the counts were drawn from the forecasts\n", f(x$mean_score), f(x$expected)))
  cat(sprintf("  %s = %s, p = %s (two-sided)\n", if (is.na(x$n_clusters)) "z" else "t", formatC(x$statistic, format = "f", digits = 3),
              format.pval(x$p.value, digits = digits)))
  if (x$n_dropped) cat(sprintf("  %s count%s left out (a score without variance under the predicted distribution%s)\n", format(x$n_dropped, scientific = FALSE),
                               if (x$n_dropped == 1) "" else "s",
                               if (x$n_missed) sprintf("; %s of them forecasts on one count other than the one observed", format(x$n_missed)) else ""))
  if (!identical(x$estimation, "none") && !is.null(x$estimation)) {
    cat(sprintf("  the variance includes the estimation error of the forecasts (%s; %s of the variance)\n",
                if (x$estimation == "delta") "delta method over the fit's covariance matrix" else "the fit's bootstrap draws",
                formatC(x$estimation_share, format = "f", digits = 2)))
    return(invisible(x))
  }
  if (identical(x$estimation_why, "no covariance"))
    cat("  the fit holds no covariance matrix or bootstrap draws of all its parameters, so their estimation error is not in the variance\n")
  if (identical(x$estimation_why, "own"))
    cat("  some rows enter at a unit's own fixed effect, which the fit's bootstrap draws do not carry, so the estimation\n",
        "  error is not in the variance\n", sep = "")
  if (isTRUE(x$kfold))
    cat("  the forecasts are K-fold: the scored counts are also among the counts that other fits were trained on, which\n",
        "  makes the test reject too rarely. A rejection stands; a result that does not reject is no evidence of calibration\n", sep = "")
  else if (isTRUE(x$sliding))
    cat("  the forecasts are from a sliding window: the scored counts are also among the counts that later fits were\n",
        "  trained on, and every fit is on a short window. In simulations the test then rejected too rarely in some\n",
        "  settings and too often in others, so neither a rejection nor its absence is firm evidence of calibration\n", sep = "")
  else if (is.finite(x$ratio))
    cat(sprintf("  %s scored counts per training count, fit by fit; the reference distribution takes the forecasts as known,\n  which holds the better the smaller this ratio\n",
                formatC(x$ratio, format = "f", digits = 2)))
  invisible(x)
}
