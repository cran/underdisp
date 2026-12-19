## ---------------------------------------------------------------------------
## The forecast table and the scores computed from it. A forecast table holds,
## for each scored row, the observed count and the predicted probabilities of
## the counts 0, ..., K, built by .ud_scores() (the single source of the
## package's predicted distributions for scoring). Every forecasting tool is a
## function of that table.
## ---------------------------------------------------------------------------

.fc_names <- c("ign", "crps", "dss", "brier", "interval")

## new tools are written for King's support; a floor fit keeps score() and cv_score() as they were
.fc_no_floor <- function(fit, what) {
  if (inherits(fit, c("cpb", "cpb_fe", "hurdle_cpb", "zi_cpb")) && .cpb_fl(.cpb_support(fit)))
    stop(what, " takes fits on King's support (support = \"ceiling\"); the floor support is a legacy option ",
         "without the newer forecasting tools.", call. = FALSE)
  invisible(NULL)
}

## an event of a count: "zero" (y = 0), ">= k" or "> k"
.fc_event <- function(event) {
  bad <- function() stop("'event' must be \"zero\", \">= k\" or \"> k\" with k a whole number, 0 or more ",
                         "(for example \">= 3\").", call. = FALSE)
  if (!is.character(event) || length(event) != 1L || is.na(event)) bad()
  e <- gsub("[[:space:]]", "", event)
  if (identical(e, "zero")) return(list(type = "zero", k = 0L, label = "y = 0"))
  op <- if (startsWith(e, ">=")) ">=" else if (startsWith(e, ">")) ">" else bad()
  ks <- substring(e, nchar(op) + 1L)
  if (!grepl("^[0-9]+$", ks)) bad()
  k <- as.numeric(ks)
  if (k > .Machine$integer.max - 1) bad()
  list(type = op, k = as.integer(k), label = paste("y", op, format(k, scientific = FALSE)))
}

## the event's predicted probability from the distribution functions `cdf` (n x (K + 1)), and whether it occurred
.fc_event_prob <- function(ev, cdf, y) {
  K <- ncol(cdf) - 1L
  below <- function(k) if (k < 0L) rep(0, nrow(cdf)) else cdf[, min(k, K) + 1L]        # F(k)
  switch(ev$type,
         zero = list(p = cdf[, 1L], o = as.numeric(y == 0)),
         ">=" = list(p = pmin(pmax(1 - below(ev$k - 1L), 0), 1), o = as.numeric(y >= ev$k)),
         ">"  = list(p = pmin(pmax(1 - below(ev$k), 0), 1), o = as.numeric(y > ev$k)))
}

## which further scores are asked for, checked
.fc_check <- function(scores, event, level, full) {
  if (!is.null(event)) .fc_event(event)
  if (!full && (!is.null(scores) || !is.null(event)))
    stop("The further scores and events are computed from the predicted distributions over the whole support; ",
         "leave 'kmax' at NULL for them.", call. = FALSE)
  if (is.null(scores)) return(character(0))
  if (!is.character(scores)) stop("'scores' must name scores: ", paste(.fc_names, collapse = ", "), ", or \"all\".", call. = FALSE)
  if ("all" %in% scores) scores <- c(setdiff(.fc_names, if (is.null(event)) "brier"), setdiff(scores, "all"))
  scores <- unique(setdiff(scores, c("logscore", "rps")))
  bad <- setdiff(scores, .fc_names)
  if (length(bad)) stop("Unknown score: ", paste(bad, collapse = ", "), " (the scores are logscore, rps, ",
                        paste(.fc_names, collapse = ", "), ").", call. = FALSE)
  if ("brier" %in% scores && is.null(event))
    stop("The Brier score is the score of an event's probability: give 'event' (\"zero\", \">= k\" or \"> k\").", call. = FALSE)
  if ("interval" %in% scores && (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1))
    stop("'level' must be one number between 0 and 1 (the coverage of the central interval).", call. = FALSE)
  ## the distributions are tabulated until 1e-9 of their probability is left, so an interval cannot reach further
  if ("interval" %in% scores && level > 1 - 1e-6)
    stop("'level' is too close to one for the tabulated distributions; use a level of 0.999999 or less.", call. = FALSE)
  .fc_names[.fc_names %in% scores]
}

## the forecast table of the rows scored in `s` (.ud_scores(keep = TRUE)), with frequency weights `w` and the rows'
## names `id`: per-row scores and summaries of each predicted distribution, and their weighted means
.fc_make <- function(s, w, id, extra = character(0), event = NULL, level = 0.9, heldout = FALSE) {
  y <- s$y; P <- s$P; n <- length(y); K <- ncol(P) - 1L; ks <- 0:K
  if (is.null(w)) w <- rep(1, n)
  cdf <- .row_cdf(P)
  m <- as.numeric(P %*% ks)
  v <- rowSums(P * outer(m, ks, function(a, b) (b - a)^2))
  Fy <- cdf[cbind(seq_len(n), y + 1L)]; Fl <- numeric(n); pos <- y > 0
  Fl[pos] <- cdf[cbind(which(pos), y[pos])]
  py <- P[cbind(seq_len(n), y + 1L)]
  rows <- data.frame(y = y, logscore = s$logscore_i, rps = s$rps_i, mean = m, var = v, F_lower = Fl, F_upper = Fy, p_y = py)
  if ("ign" %in% extra) rows$ign <- s$logscore_i / log(2)
  if ("crps" %in% extra) rows$crps <- s$rps_i
  degenerate <- v < 1e-12
  if ("dss" %in% extra) rows$dss <- ifelse(degenerate, NA_real_, (y - m)^2 / v + log(v))
  ev <- NULL
  if (!is.null(event)) {
    ev <- .fc_event(event); e <- .fc_event_prob(ev, cdf, y)
    rows$p_event <- e$p; rows$event <- e$o
    if ("brier" %in% extra) rows$brier <- (e$p - e$o)^2
  }
  if ("interval" %in% extra) {
    a <- 1 - level
    ## the a/2 and 1 - a/2 quantiles: the smallest count whose distribution function reaches the level
    q <- function(p) pmin(rowSums(cdf < p - 1e-12), K)
    l <- q(a / 2); u <- q(1 - a / 2)
    rows$lower <- l; rows$upper <- u
    rows$interval <- (u - l) + (2 / a) * pmax(l - y, 0) + (2 / a) * pmax(y - u, 0)
    rows$covered <- as.numeric(y >= l & y <= u)
    Fu <- cdf[cbind(seq_len(n), u + 1L)]; Fb <- numeric(n); lp <- which(l > 0)      # which(): a row without a table is NA
    Fb[lp] <- cdf[cbind(lp, l[lp])]; Fb[is.na(l)] <- NA_real_
    rows$claimed <- Fu - Fb
  }
  rownames(rows) <- NULL
  ok <- is.finite(rows$logscore)
  wm <- function(x) { k <- ok & !is.na(x); if (any(k)) sum(w[k] * x[k]) / sum(w[k]) else NA_real_ }
  means <- c(logscore = wm(rows$logscore), rps = wm(rows$rps))
  for (nm in intersect(c("ign", "crps", "dss", "brier", "interval"), names(rows))) means[nm] <- wm(rows[[nm]])
  if ("interval" %in% extra) means <- c(means, coverage = wm(rows$covered), coverage_claimed = wm(rows$claimed),
                                        width = wm(rows$upper - rows$lower))
  means["sd"] <- wm(sqrt(rows$var))
  ## a table that could not be carried to the end of the distributions (the cap on its size): what is computed
  ## from it leaves out the probability beyond K
  cut <- max(s$left, s$short, 0, na.rm = TRUE)          # probability beyond the table: its size cap, or a tail that would not end
  if (cut > 1e-6)
    warning(sprintf(paste0("The predicted distributions are tabulated to the count %d and have up to %.2g of their probability ",
                           "beyond it; means, variances, intervals, events above %d and the scores that use them are computed ",
                           "without that probability."), K, cut, K),
            call. = FALSE)
  deg <- ok & !is.na(degenerate) & degenerate
  miss <- deg & abs(y - m) > 1e-6                          # all the probability on one count, and not the one observed
  structure(list(rows = rows, P = P, K = K, left = s$left, weights = w, id = id, means = means,
                 n_outside = sum(w[ok & !is.na(py) & py <= 1e-12]), n_degenerate = sum(w[deg]), n_degenerate_missed = sum(w[miss]),
                 event = ev, level = if ("interval" %in% extra) level else NULL, heldout = heldout),
            class = "ud_forecast")
}

## the entries score() and cv_score() add after the log score and the RPS
.fc_report <- function(fc, extra) {
  nm <- c(setdiff(extra, "interval"), if ("interval" %in% extra) c("interval", "coverage", "coverage_claimed"))
  fc$means[nm]
}

#' @export
print.ud_forecast <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  n <- sum(x$weights[is.finite(x$rows$logscore)])
  cat(sprintf("Forecasts of %s %s counts, predicted probabilities of the counts 0 to %d\n", format(n, scientific = FALSE),
              if (isTRUE(x$heldout)) "held-out" else "in-sample", x$K))
  m <- x$means
  lab <- c(logscore = "log score", rps = "ranked probability score (CRPS)", ign = "ignorance score (bits)",
           crps = "CRPS", dss = "Dawid-Sebastiani score", brier = "Brier score", interval = "interval score")
  for (nm in intersect(names(lab), names(m))) {
    extra <- if (nm == "brier") sprintf(" of the event %s", x$event$label)
             else if (nm == "interval") sprintf(" of the central %s%% interval", format(100 * x$level))
             else if (nm == "dss" && x$n_degenerate)
               sprintf(" (%s rows with zero predicted variance left out%s)", format(x$n_degenerate),
                       if (x$n_degenerate_missed) sprintf("; %s of them missed their count, which this score then does not penalize",
                                                          format(x$n_degenerate_missed)) else "")
             else ""
    cat(sprintf("  %-34s %s%s\n", lab[[nm]], f(m[[nm]]), extra))
  }
  if (!is.null(x$level))
    cat(sprintf("  interval coverage %s, against %s claimed by the intervals (a discrete central interval covers at least %s%%);\n  mean width %s\n",
                f(m[["coverage"]]), f(m[["coverage_claimed"]]), format(100 * x$level), f(m[["width"]])))
  cat(sprintf("  sharpness: mean predictive standard deviation %s\n", f(m[["sd"]])))
  if (x$n_outside)
    cat(sprintf("  %s count%s with predicted probability at or below 1e-12 (outside the model's support, or far in its tail); each adds 27.6 to the log score's sum\n",
                format(x$n_outside, scientific = FALSE), if (x$n_outside == 1) "" else "s"))
  invisible(x)
}
