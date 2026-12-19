## ---------------------------------------------------------------------------
## Forecasts of an event of the count (a zero, a count of k or more): the
## event's predicted probabilities, and their reliability diagram by isotonic
## regression (the CORP approach of Dimitriadis, Gneiting and Jordan 2021).
## ---------------------------------------------------------------------------

#' Predicted probabilities of an event of the count
#'
#' The probability each predicted distribution gives to an event of the
#' count, and whether the event occurred: a count of zero, a count of k or
#' more, or a count above k. These are the forecasts that [reliability()]
#' assesses and that the Brier score of [score()] scores.
#'
#' @inheritParams pit
#' @param event `"zero"`, `">= k"` or `"> k"` for a whole number k, as in
#'   `">= 3"`.
#' @return A data frame of class `"ud_event_prob"` with one row per scored
#'   count: the event's predicted probability `p`, whether it occurred
#'   `outcome` (0 or 1), and the row's frequency weight `weight`.
#' @seealso [reliability()], [score()]
#' @examples
#' set.seed(1); n <- 400; x <- rnorm(n)
#' d <- data.frame(y = rpois(n, exp(0.2 + 0.5 * x)), x = x)
#' fit <- count_reg(y ~ x, d[1:300, ], "poisson", se = "none")
#' head(event_prob(fit, "zero", newdata = d[301:400, ]))
#' @export
event_prob <- function(x, event, newdata = NULL, weights = NULL, offset = NULL) {
  ev <- .fc_event(event)
  fc <- .fc_get(x, newdata, weights, offset, "event_prob()", need_P = TRUE)
  e <- .fc_event_prob(ev, .row_cdf(fc$P), fc$rows$y)
  structure(data.frame(p = e$p, outcome = e$o, weight = fc$weights), event = ev$label, heldout = isTRUE(fc$heldout),
            class = c("ud_event_prob", "data.frame"))
}

## isotonic (non-decreasing) weighted least squares of y, given in the order of its regressor, by pooling
## adjacent violators
.pav <- function(y, w) {
  n <- length(y); val <- numeric(n); wt <- numeric(n); len <- integer(n); m <- 0L
  for (i in seq_len(n)) {
    m <- m + 1L; val[m] <- y[i]; wt[m] <- w[i]; len[m] <- 1L
    while (m > 1L && val[m - 1L] > val[m]) {
      val[m - 1L] <- (wt[m - 1L] * val[m - 1L] + wt[m] * val[m]) / (wt[m - 1L] + wt[m])
      wt[m - 1L] <- wt[m - 1L] + wt[m]; len[m - 1L] <- len[m - 1L] + len[m]; m <- m - 1L
    }
  }
  rep(val[seq_len(m)], len[seq_len(m)])
}

#' Reliability diagram of event forecasts
#'
#' Assesses the predicted probabilities of an event of the count against
#' what happened, by the CORP approach of Dimitriadis, Gneiting and Jordan
#' (2021): the recalibrated probabilities are the isotonic regression of the
#' outcomes on the predicted probabilities, which needs no choice of bins.
#' For calibrated forecasts the recalibrated probabilities are close to the
#' predicted ones, the diagonal of the diagram.
#'
#' The mean Brier score splits exactly into three parts,
#' \deqn{S = MCB - DSC + UNC:}
#' the miscalibration `MCB`, by how much the score would fall if the
#' forecasts were recalibrated; the discrimination `DSC`, by how much the
#' recalibrated forecasts beat the constant forecast at the event's observed
#' share; and the uncertainty `UNC`, the score of that constant forecast.
#'
#' The consistency band shows where the recalibration curve of calibrated
#' forecasts would fall. The predicted probabilities are kept as they are,
#' the outcomes are redrawn from them `B` times and the curve refitted, and
#' the band holds the central `level` of the redrawn curves at each predicted
#' probability, one probability at a time (the band of the paper's software
#' also redraws the forecasts). The redraws are independent across rows, so
#' the band does not allow for the dependence of a panel's rows. In
#' simulations with calibrated forecasts of independent counts, 8 to 10
#' percent of the forecasts fall outside a 90 percent band, as they should;
#' with counts correlated within clusters of ten, 12 to 15 percent do, so on
#' a panel the band is too narrow. Frequency
#' weights that are whole numbers are redrawn as that many counts; with other
#' weights each row is redrawn once.
#'
#' Fix the event before looking at the forecasts. In sample the diagram
#' flatters a model; it is meant for held-out counts. With very many distinct
#' probabilities the band takes time; `bands = FALSE` leaves it out.
#'
#' @param x Event forecasts from [event_prob()], or anything it takes (a
#'   fitted model with `newdata`, a forecast table, a [cv_score()] result)
#'   together with `event`.
#' @param event The event, when `x` is not already an [event_prob()] result.
#' @param newdata,weights,offset As in [event_prob()].
#' @param bands Whether to compute the consistency band (default `TRUE`).
#' @param B Redraws for the band (default 400); at least `2 / (1 - level)`.
#' @param level Coverage of the band at each predicted probability (default
#'   0.9).
#' @param seed Seed of the redraws; the random-number state is restored
#'   afterwards.
#' @return An object of class `"ud_reliability"`: `curve`, a data frame of
#'   the distinct predicted probabilities `p`, their recalibrated
#'   probabilities `recalibrated`, the weight at each `weight`, and the band
#'   `lower`, `upper`; `brier`, the mean Brier score; `decomposition`, the
#'   named vector `c(MCB, DSC, UNC)`; the event's observed share `base_rate`;
#'   and the number of counts `n`. Its `plot()` method draws the diagram.
#' @references Dimitriadis, T., Gneiting, T. and Jordan, A. I. (2021). Stable
#'   reliability diagrams for probabilistic classifiers. *Proceedings of the
#'   National Academy of Sciences* 118(8), e2016191118.
#' @seealso [event_prob()], [score()], [pit()]
#' @examples
#' set.seed(1); n <- 800; x <- rnorm(n)
#' d <- data.frame(y = rpois(n, exp(0.2 + 0.5 * x)), x = x)
#' fit <- count_reg(y ~ x, d[1:400, ], "poisson", se = "none")
#' r <- reliability(fit, "zero", newdata = d[401:800, ])
#' r
#' plot(r)
#' @export
reliability <- function(x, event = NULL, newdata = NULL, weights = NULL, offset = NULL, bands = TRUE, B = 400L, level = 0.9,
                        seed = 1L) {
  if (inherits(x, "ud_event_prob")) {
    if (!is.null(event) || !is.null(newdata) || !is.null(weights) || !is.null(offset))
      stop("'x' already holds the forecasts of an event; 'event', 'newdata', 'weights' and 'offset' go to event_prob().", call. = FALSE)
  } else {
    if (is.null(event)) stop("Give 'event' (\"zero\", \">= k\" or \"> k\"), or event forecasts from event_prob().", call. = FALSE)
    x <- event_prob(x, event, newdata, weights, offset)
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("'level' must be one number between 0 and 1.", call. = FALSE)
  keep <- is.finite(x$p) & is.finite(x$outcome) & is.finite(x$weight) & x$weight > 0     # a row of weight zero is no row
  p <- x$p[keep]; o <- x$outcome[keep]; w <- x$weight[keep]; W <- sum(w)
  if (!length(p)) stop("No row has a predicted probability and a positive weight.", call. = FALSE)
  ## tied predicted probabilities are pooled first, so the fit does not depend on the order of the rows
  up <- sort(unique(p)); j <- match(p, up)
  wj <- as.numeric(rowsum(w, j)); oj <- as.numeric(rowsum(w * o, j)) / wj
  rc <- .pav(oj, wj)
  base <- sum(w * o) / W
  brier <- function(q) sum(w * (q - o)^2) / W
  S <- brier(p); Sc <- brier(rc[j]); Sr <- brier(base)
  lower <- upper <- rep(NA_real_, length(up))
  if (isTRUE(bands)) {
    .ud_check_whole(B, "B", lower = 2)
    if (B * (1 - level) / 2 < 1 - 1e-9)
      stop("'B' = ", B, " redraws cannot place the ends of a ", format(100 * level), "% band; use at least ",
           ceiling(2 / (1 - level) - 1e-9), ".", call. = FALSE)
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
            else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
    set.seed(seed)
    ## whole-number weights: a row of weight w is w counts with the same predicted probability, so a group of tied
    ## rows is a binomial on its total weight. Other weights have no such reading, and each row is redrawn once.
    whole <- all(w == round(w))
    R <- matrix(vapply(seq_len(B), function(b) {
      ob <- if (whole) stats::rbinom(length(up), wj, up) / wj
            else as.numeric(rowsum(w * stats::rbinom(length(p), 1L, p), j)) / wj
      .pav(ob, wj)
    }, numeric(length(up))), nrow = length(up))
    a <- (1 - level) / 2
    lower <- apply(R, 1L, stats::quantile, probs = a, names = FALSE); upper <- apply(R, 1L, stats::quantile, probs = 1 - a, names = FALSE)
  }
  ev <- attr(x, "event")
  structure(list(curve = data.frame(p = up, recalibrated = rc, weight = wj, lower = lower, upper = upper),
                 brier = S, decomposition = c(MCB = max(S - Sc, 0), DSC = max(Sr - Sc, 0), UNC = Sr), base_rate = base, n = W,
                 event = if (is.null(ev)) "the event" else ev, heldout = isTRUE(attr(x, "heldout")),
                 level = if (isTRUE(bands)) level else NULL),
            class = "ud_reliability")
}

#' @export
print.ud_reliability <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  cat(sprintf("Reliability of the forecasts of the event %s (%s %s counts; the event occurred in %s)\n", x$event, format(x$n, scientific = FALSE),
              if (x$heldout) "held-out" else "in-sample", f(x$base_rate)))
  d <- x$decomposition
  cat(sprintf("  mean Brier score %s = miscalibration %s - discrimination %s + uncertainty %s\n", f(x$brier), f(d[["MCB"]]),
              f(d[["DSC"]]), f(d[["UNC"]])))
  if (!is.null(x$level)) {
    out <- with(x$curve, sum(weight[recalibrated < lower - 1e-12 | recalibrated > upper + 1e-12]) / sum(weight))
    cat(sprintf("  share of the forecasts whose recalibrated probability lies outside the %s%% consistency band: %s\n",
                format(100 * x$level), f(out)))
    cat("  (the band takes the rows as independent, and holds at each probability taken alone)\n")
  }
  invisible(x)
}

#' @method plot ud_reliability
#' @export
plot.ud_reliability <- function(x, main = paste("Reliability:", x$event), xlab = "Predicted probability",
                                ylab = "Recalibrated probability", xlim = c(0, 1), ylim = c(0, 1), ...) {
  cv <- x$curve
  graphics::plot(xlim, ylim, type = "n", main = main, xlab = xlab, ylab = ylab, ...)
  if (!is.null(x$level)) {
    if (nrow(cv) > 1L) graphics::polygon(c(cv$p, rev(cv$p)), c(cv$lower, rev(cv$upper)), col = "grey88", border = NA)
    else graphics::segments(cv$p, cv$lower, cv$p, cv$upper, col = "grey70", lwd = 6)
  }
  graphics::abline(0, 1, col = "grey40", lty = 2)
  ## the curve joins the recalibrated probabilities linearly, as the band does
  graphics::lines(cv$p, cv$recalibrated, col = "firebrick", lwd = 2)
  if (nrow(cv) <= 20L) graphics::points(cv$p, cv$recalibrated, col = "firebrick", pch = 19, cex = 0.7)
  graphics::rug(cv$p, col = "grey55")
  graphics::legend("topleft", bty = "n", cex = 0.85, legend = sprintf("%s %.4f", names(x$decomposition), x$decomposition))
  invisible(x)
}
