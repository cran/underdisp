## ---------------------------------------------------------------------------
## Comparing two forecasts of the same counts: a paired test that their mean
## scores are equal, with variances that allow for dependence within units,
## within periods, both, or over time.
## ---------------------------------------------------------------------------

.st_scores <- c("logscore", "rps", "ign", "crps", "dss", "brier", "interval")

## the scored rows of a forecast: their positions, counts, weights, folds and the per-row score asked for
.st_get <- function(x, score, arg) {
  if (inherits(x, "cv_score")) {
    kfold <- !identical(x$design, "rolling")
    if (!is.null(x$forecast)) {
      fc <- x$forecast
      if (!score %in% names(fc$rows))
        stop("'", arg, "' does not hold the score \"", score, "\"; ask for it in cv_score(scores = ).", call. = FALSE)
      return(list(rows = fc$index, n_all = length(x$folds), y = fc$rows$y, w = fc$weights, s = fc$rows[[score]], unit = fc$unit,
                  time = fc$time, fold = fc$fold, horizon = x$horizon, step = x$step, kfold = kfold,
                  event = fc$event$label, level = fc$level, window = x$window, id = fc$id, kmax = NULL))
    }
    if (!score %in% c("logscore", "rps"))
      stop("'", arg, "' holds the log score and the RPS only (it was made with 'kmax', or on the floor support).", call. = FALSE)
    rows <- if (is.null(x$y)) which(!is.na(x$logscore_i)) else which(!is.na(x$y))
    return(list(rows = rows, n_all = length(x$folds), y = if (is.null(x$y)) NULL else x$y[rows], kmax = x$kmax, w = if (is.null(x$weights)) rep(1, length(rows)) else x$weights[rows],
                s = x[[paste0(score, "_i")]][rows], unit = NULL, time = NULL, fold = x$folds[rows], horizon = x$horizon,
                step = x$step, kfold = kfold, event = NULL, level = NULL, window = x$window, id = NULL))
  }
  if (inherits(x, "ud_forecast")) {
    if (!isTRUE(x$heldout))
      stop("score_test() compares held-out forecasts: '", arg, "' is an in-sample forecast table. In sample the larger ",
           "model always scores at least as well on the log score.", call. = FALSE)
    if (!score %in% names(x$rows))
      stop("'", arg, "' does not hold the score \"", score, "\"; ask for it in score(scores = , detail = TRUE).", call. = FALSE)
    n <- nrow(x$rows)
    return(list(rows = if (is.null(x$index)) seq_len(n) else x$index, n_all = if (is.null(x$n_data)) n else x$n_data, y = x$rows$y,
                w = x$weights, s = x$rows[[score]], unit = x$unit, time = x$time, fold = x$fold, horizon = x$horizon, step = x$step,
                kfold = !is.null(x$design) && !identical(x$design, "rolling"), event = x$event$label, level = x$level,
                window = x$window, id = x$id, kmax = NULL))
  }
  stop("'", arg, "' must be a cv_score() result or a held-out forecast table (score(fit, newdata, detail = TRUE)).", call. = FALSE)
}

## are two vectors the same values: numbers as numbers (1e5 and 100000L are), anything else as text
.st_same <- function(a, b) {
  if (length(a) != length(b)) return(FALSE)
  if (is.numeric(a) && is.numeric(b)) return(isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 0)))
  identical(as.character(a), as.character(b))
}

## a grouping with one value per compared row: given as such, as one value per row of the cross-validated data, or
## (NULL) taken from the forecasts where cv_score() recorded it
.st_group <- function(v, stored, rows, n_all, name) {
  if (is.null(v)) v <- stored
  else if (length(v) == n_all && n_all != length(rows)) v <- v[rows]
  if (is.null(v)) stop("vcov = \"", name, "\" needs '", if (name == "unit") "unit" else "time",
                       "': one value per scored row (or per row of the cross-validated data).", call. = FALSE)
  if (length(v) != length(rows)) stop("'", name, "' must have one value per scored row (", length(rows), ").", call. = FALSE)
  if (anyNA(v)) stop("'", name, "' has missing values.", call. = FALSE)
  v
}

## the variance of the sum of `e` (weighted, centred differences) allowing dependence within the clusters `g`
.st_cl <- function(e, g) { S <- as.numeric(rowsum(e, match(g, unique(g)))); G <- length(S); list(V = G / (G - 1) * sum(S^2), G = G) }

#' Test that two forecasts of the same counts score equally
#'
#' A paired test of the hypothesis that two models' held-out scores have the
#' same mean (Diebold and Mariano 1995): the mean of the per-count score
#' differences over its standard error. The differences come from two
#' [cv_score()] results made on the same folds or origins, or from two
#' held-out forecast tables of the same rows. Scores are negatively oriented,
#' so a negative difference favours the first forecast.
#'
#' The variance of the mean difference allows for the dependence the design
#' leaves in the differences:
#' \describe{
#'   \item{`"iid"`}{Independent differences; a t reference on the counts less
#'     one.}
#'   \item{`"unit"`, `"time"`}{Dependence within units, or within periods:
#'     the variance between the clusters' sums, with a t reference on the
#'     clusters less one.}
#'   \item{`"twoway"`}{Dependence within units and within periods: the two
#'     one-way variances less the variance of their intersection (Cameron,
#'     Gelbach and Miller 2011), with a t reference on the smaller number of
#'     clusters less one. If that combination is not positive, the larger
#'     one-way variance is used and the result says so.}
#'   \item{`"hac"`}{Dependence within periods and between periods up to `lag`
#'     apart: the variance of the period sums plus twice their autocovariances
#'     to `lag`, with equal weights, as Diebold and Mariano take them for a
#'     forecast `lag + 1` periods ahead. Should that sum not be positive, the
#'     autocovariances are given the declining weights of Newey and West
#'     (1987) and the result says so. The variance carries the small-sample
#'     factor of Harvey, Leybourne and Newbold (1997) and the reference is a
#'     t on the periods less one. With `lag = 0` this is `"time"`.}
#' }
#'
#' Three limits apply. When one model nests the other, the two forecasts
#' converge on each other under the hypothesis as their estimation samples
#' grow, and the reference distribution above no longer holds (Clark and
#' McCracken 2001, for point forecasts under squared error). With estimation
#' windows of a fixed length, `cv_score(window = )`, it does hold (Giacomini
#' and White 2006). K-fold
#' scores come from fits whose training rows overlap, so their differences
#' are dependent across folds, and no unbiased estimator of the variance of
#' a K-fold mean exists (Bengio and Grandvalet 2004). And a variance
#' estimated between few clusters or periods is itself noisy. The result
#' reports the number of clusters, and says when the scores are K-fold.
#'
#' Simulations on panels of 20 to 200 units show what these limits amount to
#' (rejection rates at the 5 percent level under the hypothesis, 1,000
#' replications, the ranked probability score). For two models of which
#' neither nests the other, with a unit effect that both leave out,
#' `"unit"` rejects in 4 to 6 percent of samples in every design, and
#' `"iid"` and `"time"` in 6 to 13 percent; `"twoway"` is at or somewhat
#' below 5 percent. A unit effect is as persistent over periods as anything
#' can be, and the variances over periods do not allow for it: `"time"` and
#' `"hac"` reject in 12 to 23 percent of samples on 30 to 60 periods, more with more
#' periods, so a panel whose units differ needs `"unit"` or `"twoway"`. For
#' nested models (an irrelevant covariate, or a negative binomial for Poisson
#' counts) the test rejects in 10 to 18 percent of samples on K-fold scores
#' with every variance and in 13 to 17 percent on held-out units with
#' `"unit"` or `"twoway"` (more with the others), and does not improve with
#' more units; on a rolling origin it rejects in 4 to 8 percent
#' with `"unit"` and in 1 to 3 percent with `"time"`. A variance with one lag
#' rejects in 9 to 11 percent of samples on 10 to 14 periods of independent
#' differences and in 6 percent on 29.
#'
#' @param a,b Two [cv_score()] results, or two held-out forecast tables
#'   (`score(fit, newdata, detail = TRUE)`), of the same rows.
#' @param score The score to compare: `"rps"` (the default), `"logscore"`, or
#'   a further score both forecasts hold (`"ign"`, `"crps"`, `"dss"`,
#'   `"brier"`, `"interval"`).
#' @param vcov The variance of the mean difference; see Details.
#' @param unit,time Units and periods of the scored rows, for the clustered
#'   and HAC variances: one value per scored row, or per row of the
#'   cross-validated data. Not needed when [cv_score()] was given `unit` or
#'   `time` and holds its forecast table. Periods must be numbers, dates or a
#'   factor whose levels are in the periods' order.
#' @param lag For `vcov = "hac"`: the number of lags, counted in scored
#'   periods. The default for a rolling-origin result is the horizon less
#'   one, divided by the step between origins and rounded down; otherwise
#'   zero. A variance with lags needs at least `4 * (lag + 1)` scored
#'   periods, and is refused with fewer.
#' @return An object of class `"ud_score_test"`: the mean scores of the two
#'   forecasts (`mean_a`, `mean_b`), their `difference`, its standard error
#'   `se`, the `statistic`, its degrees of freedom `df`, the two-sided
#'   `p.value`, the number of counts `n` and of clusters `n_clusters`.
#' @references Diebold, F. X. and Mariano, R. S. (1995). Comparing predictive
#'   accuracy. *Journal of Business & Economic Statistics* 13(3), 253-263.
#'
#'   Cameron, A. C., Gelbach, J. B. and Miller, D. L. (2011). Robust inference
#'   with multiway clustering. *Journal of Business & Economic Statistics*
#'   29(2), 238-249.
#'
#'   Newey, W. K. and West, K. D. (1987). A simple, positive semi-definite,
#'   heteroskedasticity and autocorrelation consistent covariance matrix.
#'   *Econometrica* 55(3), 703-708.
#'
#'   Harvey, D., Leybourne, S. and Newbold, P. (1997). Testing the equality of
#'   prediction mean squared errors. *International Journal of Forecasting*
#'   13(2), 281-291.
#'
#'   Clark, T. E. and McCracken, M. W. (2001). Tests of equal forecast accuracy
#'   and encompassing for nested models. *Journal of Econometrics* 105(1),
#'   85-110.
#'
#'   Giacomini, R. and White, H. (2006). Tests of conditional predictive
#'   ability. *Econometrica* 74(6), 1545-1578.
#'
#'   Bengio, Y. and Grandvalet, Y. (2004). No unbiased estimator of the
#'   variance of K-fold cross-validation. *Journal of Machine Learning
#'   Research* 5, 1089-1105.
#' @seealso [cv_score()], [calibration_test()], [compare_models()]
#' @examples
#' \donttest{
#' set.seed(1); n <- 600; x <- rnorm(n); id <- rep(1:60, each = 10)
#' d <- data.frame(y = rcpb(n, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x, id = id)
#' folds <- sample(rep(1:5, length.out = n))
#' fit_a <- function(tr) cpb(y ~ x, tr, truncated = FALSE, se = "none")
#' fit_b <- function(tr) count_reg(y ~ x, tr, "genpois", se = "none")
#' a <- cv_score(fit_a, d, folds = folds, unit = "id")
#' b <- cv_score(fit_b, d, folds = folds, unit = "id")
#' score_test(a, b, vcov = "unit")
#' }
#' @export
score_test <- function(a, b, score = "rps", vcov = c("iid", "unit", "time", "twoway", "hac"), unit = NULL, time = NULL,
                       lag = NULL) {
  vcov <- match.arg(vcov)
  if (!is.character(score) || length(score) != 1L || !score %in% .st_scores)
    stop("'score' must be one of ", paste(.st_scores, collapse = ", "), ".", call. = FALSE)
  A <- .st_get(a, score, "a"); B <- .st_get(b, score, "b")
  if (!identical(as.integer(A$rows), as.integer(B$rows)))
    stop("The two forecasts are not of the same rows (", length(A$rows), " and ", length(B$rows),
         " scored); compare forecasts made on the same folds or origins.", call. = FALSE)
  if (!is.null(A$y) && !is.null(B$y) && !isTRUE(all.equal(as.numeric(A$y), as.numeric(B$y))))
    stop("The two forecasts are of different counts.", call. = FALSE)
  if (!is.null(A$fold) && !is.null(B$fold) && !.st_same(A$fold, B$fold))
    stop("The two forecasts were not made on the same folds or origins; give both cv_score() calls the same 'folds', ",
         "or the same design.", call. = FALSE)
  if (!identical(A$horizon, B$horizon) || !identical(A$step, B$step) || !identical(A$window, B$window) || !identical(A$kfold, B$kfold))
    stop("The two forecasts were not made by the same design (K-fold or rolling, horizon, step and window).", call. = FALSE)
  if (score == "rps" && !identical(A$kmax, B$kmax))
    stop("The two ranked probability scores are summed to different counts ('kmax'), so they are not the same score.", call. = FALSE)
  if (!is.null(A$id) && !is.null(B$id) && !.st_same(A$id, B$id))
    stop("The two forecasts are of rows with different names.", call. = FALSE)
  for (g in c("unit", "time"))
    if (!is.null(A[[g]]) && !is.null(B[[g]]) && !.st_same(A[[g]], B[[g]]))
      stop("The two forecasts record different ", g, "s for their rows.", call. = FALSE)
  if (!isTRUE(all.equal(A$w, B$w))) stop("The two forecasts carry different frequency weights.", call. = FALSE)
  if (score == "brier" && !identical(A$event, B$event))
    stop("The two Brier scores are of different events (", A$event, " and ", B$event, ").", call. = FALSE)
  if (score == "interval" && !isTRUE(all.equal(A$level, B$level)))
    stop("The two interval scores are of different levels.", call. = FALSE)
  w <- if (is.null(A$w)) rep(1, length(A$rows)) else A$w
  d <- A$s - B$s; ok <- is.finite(d) & w > 0                           # a row of weight zero is no row
  rows <- A$rows
  ug <- if (vcov %in% c("unit", "twoway")) .st_group(unit, if (is.null(A$unit)) B$unit else A$unit, rows, A$n_all, "unit")[ok]
  tg <- if (vcov %in% c("time", "twoway", "hac")) .st_group(time, if (is.null(A$time)) B$time else A$time, rows, A$n_all, "time")[ok]
  n_dropped <- sum(!is.finite(d) & w > 0)
  d <- d[ok]; w <- w[ok]; N <- sum(w)
  if (N < 3) stop("Fewer than three counts have both scores.", call. = FALSE)
  dbar <- sum(w * d) / N; e <- w * (d - dbar)
  novar <- function() stop("The two forecasts' scores differ by a constant (within the units of the variance asked for), so the ",
                           "difference has no variance to test.", call. = FALSE)
  ## relative to the size of the scores subtracted: differences of rounding size are no variance, small scores are
  sc <- max(abs(A$s[ok]), abs(B$s[ok]))
  if (max(abs(d - dbar)) <= 1e-9 * sc) novar()
  note <- NULL; G <- NA_integer_
  if (vcov == "iid") { V <- sum(w * (d - dbar)^2) / (N - 1) * N; df <- N - 1 }
  else if (vcov == "unit") { r <- .st_cl(e, ug); V <- r$V; G <- r$G; df <- G - 1 }
  else if (vcov == "time") { r <- .st_cl(e, tg); V <- r$V; G <- r$G; df <- G - 1 }
  else if (vcov == "twoway") {
    ru <- .st_cl(e, ug); rt <- .st_cl(e, tg); ri <- .st_cl(e, paste(match(ug, unique(ug)), match(tg, unique(tg))))
    V <- ru$V + rt$V - ri$V; G <- min(ru$G, rt$G); df <- G - 1
    if (!is.finite(V) || V <= 0) { V <- max(ru$V, rt$V); note <- "the two-way variance was not positive; the larger one-way variance is used" }
  } else {
    if (is.character(tg))
      stop("The periods are text, which sorts as text (\"10\" before \"2\"); give a number, a date, or a factor whose levels ",
           "are in the periods' order.", call. = FALSE)
    per <- sort(unique(tg)); D <- as.numeric(rowsum(e, match(tg, per))); Tn <- length(D); G <- Tn; df <- Tn - 1
    ## errors of a forecast h periods ahead are dependent to h - 1 periods apart; scored periods are `step` apart
    if (is.null(lag)) lag <- if (!is.null(A$horizon)) floor((A$horizon - 1) / max(1, A$step)) else 0L
    .ud_check_whole(lag, "lag", lower = 0); lag <- as.integer(lag)
    ## the centred period sums add to zero, so their autocovariances to a lag near the number of periods cancel the
    ## variance; the estimate means something only with many more periods than lags
    if (lag > 0L && Tn < 4 * (lag + 1))
      stop("A variance with ", lag, " lag", if (lag == 1L) "" else "s", " needs ", format(4 * (lag + 1), scientific = FALSE), " scored periods or more; there are ", Tn,
           ". Use vcov = \"time\" (no dependence between periods) or score more periods.", call. = FALSE)
    acov <- vapply(seq_len(lag), function(l) sum(D[(l + 1L):Tn] * D[seq_len(Tn - l)]), 0)
    V <- sum(D^2) + 2 * sum(acov)                                     # equal weights to the lag (Diebold and Mariano)
    if (lag > 0L && V <= 0) {                                         # declining weights, which cannot go negative
      V <- sum(D^2) + 2 * sum((1 - seq_len(lag) / (lag + 1)) * acov)
      note <- "the equal-weight variance was not positive; Newey-West weights are used"
    }
    ## the small-sample factor of Harvey, Leybourne and Newbold (1997) for h = lag + 1; without lags it is T / (T - 1)
    V <- V * Tn / (Tn + 1 - 2 * (lag + 1) + lag * (lag + 1) / Tn)
  }
  if (!is.na(G) && G < 2L) stop("The variance needs two clusters or more.", call. = FALSE)
  if (!is.finite(V) || sqrt(V) / N <= 1e-10 * sc) novar()
  se <- sqrt(V) / N; z <- dbar / se
  p <- 2 * stats::pt(-abs(z), df)
  panel <- !is.null(A$unit) || !is.null(B$unit) || !is.null(A$time) || !is.null(B$time)
  structure(list(score = score, vcov = vcov, mean_a = sum(w * A$s[ok]) / N, mean_b = sum(w * B$s[ok]) / N, difference = dbar, se = se,
                 statistic = z, df = df, p.value = p, n = N, n_dropped = n_dropped, n_clusters = G,
                 lag = if (vcov == "hac") lag else NULL, kfold = isTRUE(A$kfold) || isTRUE(B$kfold), note = note,
                 panel_iid = panel && vcov == "iid"),
            class = "ud_score_test")
}

#' @export
print.ud_score_test <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  lab <- c(logscore = "log score", rps = "ranked probability score", ign = "ignorance score", crps = "CRPS",
           dss = "Dawid-Sebastiani score", brier = "Brier score", interval = "interval score")
  cat(sprintf("Test that two forecasts have the same mean %s (%s held-out counts)\n", lab[[x$score]], format(x$n, scientific = FALSE)))
  cat(sprintf("  first %s, second %s; difference %s (se %s)\n", f(x$mean_a), f(x$mean_b), f(x$difference), f(x$se)))
  how <- switch(x$vcov, iid = "independent differences", unit = sprintf("clustered by unit, %d clusters", x$n_clusters),
                time = sprintf("clustered by period, %d clusters", x$n_clusters),
                twoway = sprintf("clustered by unit and period, %d clusters in the smaller", x$n_clusters),
                hac = sprintf("HAC over %d periods, %d lag%s", x$n_clusters, x$lag, if (x$lag == 1L) "" else "s"))
  cat(sprintf("  t = %s on %s df, p = %s (two-sided; %s)\n", formatC(x$statistic, format = "f", digits = 3), format(x$df),
              format.pval(x$p.value, digits = digits), how))
  if (!is.null(x$note)) cat("  note:", x$note, "\n")
  if (isTRUE(x$panel_iid)) cat("  the forecasts record units or periods; vcov = \"iid\" takes the differences as independent across them\n")
  if (x$kfold) cat("  the scores are K-fold: their training rows overlap across folds, so the test is approximate\n")
  if (x$n_dropped) cat(sprintf("  %s count%s without both scores left out\n", format(x$n_dropped, scientific = FALSE), if (x$n_dropped == 1) "" else "s"))
  invisible(x)
}
