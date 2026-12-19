## ---------------------------------------------------------------------------
## Influence on the screen's at-risk statistic. The at-risk verdict of
## ud_screen() compares one number, the zero-truncated-Poisson Pearson
## statistic of the positive counts, with a threshold. screen_influence()
## recomputes that number without each case, or without each cluster, so the
## reader can see whether the verdict rests on one of them.
## ---------------------------------------------------------------------------

## the at-risk fit on the positive rows `dpos`: the zero-truncated Poisson by the package's Fisher scoring (the
## same maximum ud_screen() reaches), its Pearson terms, and what a parametric bootstrap of its null needs
.si_fit <- function(formula, dpos) {
  mf <- tryCatch(stats::model.frame(formula, dpos, drop.unused.levels = TRUE), error = function(e) NULL)
  if (is.null(mf)) return(NULL)
  X <- stats::model.matrix(attr(mf, "terms"), mf); y <- as.numeric(stats::model.response(mf))
  if (length(y) <= ncol(X) + 2L || length(y) < 10L) return(NULL)        # ud_screen()'s guard against saturation
  f <- .ztp_fisher_fit(X, y, maxit = 500L)
  if (is.null(f) || !isTRUE(f$converged) || max(f$lam) > 20 * max(y)) return(NULL)
  m <- f$lam / (1 - exp(-f$lam)); v <- m * (1 + f$lam - m)
  list(terms = (y - m)^2 / v, df = length(y) - f$rank, lam = f$lam, X = X, rank = f$rank)
}

## the 5th and 95th percentiles of the statistic under the fitted zero-truncated Poisson, as ud_screen() draws them
.si_boot <- function(fit, B, cores) {
  lam <- fit$lam; n <- length(lam); p0 <- exp(-lam)
  Tb <- unlist(.ud_run_reps(B, function(b) {
    yb <- stats::qpois(p0 + stats::runif(n) * (1 - p0), lam)
    fb <- .ztp_fisher_fit(fit$X, yb, maxit = 500L)
    if (is.null(fb) || !isTRUE(fb$converged) || max(fb$lam) > 20 * max(yb)) return(NA_real_)
    mb <- fb$lam / (1 - exp(-fb$lam)); vb <- mb * (1 + fb$lam - mb)
    sum((yb - mb)^2 / vb) / (n - fb$rank)
  }, cores, what = "screen_influence"), use.names = FALSE)
  if (sum(is.finite(Tb)) < 0.8 * B) return(c(NA_real_, NA_real_))
  as.numeric(stats::quantile(Tb, c(0.05, 0.95), na.rm = TRUE))
}

.si_verdict <- function(stat, lo, hi) ifelse(!is.finite(stat) | !is.finite(lo), NA_character_,
                                             ifelse(stat < lo, "under", ifelse(stat > hi, "over", "equi")))

#' Influence of single cases or clusters on the screen's at-risk statistic
#'
#' The at-risk verdict of [ud_screen()] compares one number with a threshold:
#' the Pearson statistic of the positive counts against the fitted
#' zero-truncated Poisson. `screen_influence()` recomputes that statistic
#' without each case, or without each cluster of `by` (a country, a
#' legislator), refitting the zero-truncated Poisson each time, and reports
#' how far the statistic moves and whether any single omission changes the
#' verdict.
#'
#' `contributions` needs no refit: it splits the full fit's statistic into
#' the shares of the cases or clusters, next to the share their number of
#' positive counts would give under equal contributions. A cluster whose
#' share is far below its share of the counts pulls the statistic down.
#'
#' The threshold each refit is judged by follows the screen. Under the
#' calibrated rule it is that rule at the refit's number of positive counts.
#' Under a bootstrap threshold it is the screen's own threshold, drawn on the
#' full data, unless `rethreshold = TRUE`, which draws a new parametric
#' bootstrap of `B` replicates for every refit and multiplies the run time
#' by about `B`.
#'
#' With more cases or clusters than `max_refits`, the refits are made for the
#' `max_refits` whose omission moves the statistic most by the shares alone
#' (no refit), and the result says so.
#'
#' A leave-out statistic is not computed (`NA`) when the refit fails or its
#' mean model nearly saturates the remaining positive counts, the condition
#' under which [ud_screen()] itself gives no at-risk verdict.
#'
#' @param x A `"ud_screen"` object with an at-risk verdict.
#' @param data The data the screen was run on.
#' @param by Optional name of a column of `data`: leave out whole clusters
#'   instead of single cases.
#' @param rethreshold Draw a new bootstrap threshold for every refit (only
#'   for a screen with `ztp_threshold = "bootstrap"`); default `FALSE`.
#' @param B Bootstrap replicates per refit when `rethreshold = TRUE`.
#' @param max_refits The largest number of refits (default 500).
#' @param cores Worker processes: for the refits, or with
#'   `rethreshold = TRUE` for each refit's bootstrap; see [cpb()].
#' @return An object of class `"screen_influence"`: `full` (the screen's
#'   statistic, thresholds, verdict and number of positive counts);
#'   `contributions`, one row per case or cluster with its positive counts
#'   `n_pos`, its `share` of the statistic's sum and its `share_counts`; and
#'   `drops`, one row per refit with the `statistic`, its change
#'   `d_statistic`, the `threshold` it is judged by, the `verdict`
#'   (`"under"`, `"equi"`, `"over"`) and whether that verdict differs from the
#'   screen's (`changed`).
#' @seealso [ud_screen()], [screen_sensitivity()], [ceiling_influence()]
#' @examples
#' set.seed(1); n <- 400; g <- sample(letters[1:10], n, replace = TRUE); x <- rnorm(n)
#' N <- pmax(round(exp(1.4 + 0.4 * x) / 0.6), 1)
#' d <- data.frame(y = rbinom(n, N, 0.6), x = x, g = g)
#' s <- ud_screen(y ~ x, d, run_cpb = FALSE, run_gp = FALSE, run_comp = FALSE)
#' screen_influence(s, d, by = "g")
#' @export
screen_influence <- function(x, data, by = NULL, rethreshold = FALSE, B = 199L, max_refits = 500L, cores = 1L) {
  if (!inherits(x, "ud_screen")) stop("'x' must be a ud_screen() result.", call. = FALSE)
  if (isTRUE(x[["atrisk_skipped"]]) || !is.finite(x[["pearson_ztp"]]))
    stop("The screen has no at-risk statistic (its mean model nearly saturates the positive counts, or the at-risk ",
         "fit failed), so there is nothing to leave cases out of.", call. = FALSE)
  if (!is.data.frame(data)) stop("'data' must be the data frame the screen was run on.", call. = FALSE)
  if (!is.null(by) && (!is.character(by) || length(by) != 1L || !by %in% names(data)))
    stop("'by' must name one column of 'data'.", call. = FALSE)
  boot <- identical(x[["ztp_threshold_method"]], "bootstrap")
  if (isTRUE(rethreshold) && !boot)
    stop("'rethreshold' applies to a screen with ztp_threshold = \"bootstrap\"; the calibrated rule is recomputed ",
         "for every refit as it is.", call. = FALSE)
  formula <- x[["formula"]]
  mf <- stats::model.frame(formula, data, na.action = stats::na.omit, drop.unused.levels = TRUE)
  yv <- as.numeric(stats::model.response(mf)); pos <- yv > 0
  dpos <- data[rownames(mf)[pos], , drop = FALSE]
  full <- if (length(yv) == x[["n"]] && sum(pos) == x[["n_pos"]]) .si_fit(formula, dpos)
  T0 <- if (is.null(full)) NA_real_ else sum(full$terms) / full$df
  if (!is.finite(T0) || abs(T0 - x[["pearson_ztp"]]) > 1e-4 * max(1, abs(T0)))
    stop("'data' does not reproduce the screen's at-risk statistic; give the data frame the screen was run on.",
         call. = FALSE)
  grp <- if (is.null(by)) rownames(dpos) else as.character(dpos[[by]])
  if (anyNA(grp)) stop("'by' has missing values among the positive counts.", call. = FALSE)
  units <- unique(grp); gi <- match(grp, units)
  if (length(units) < 2L) stop("There is one cluster only, so none can be left out.", call. = FALSE)

  S <- sum(full$terms); s_u <- as.numeric(rowsum(full$terms, gi)); n_u <- tabulate(gi, length(units))
  contributions <- data.frame(unit = units, n_pos = n_u, share = s_u / S, share_counts = n_u / length(grp),
                              stringsAsFactors = FALSE)
  ## without a refit: the statistic of the remaining cases at the full fit's rates and parameter count
  approx <- (S - s_u) / pmax(full$df - n_u, 1) - T0
  refit <- seq_along(units)
  if (length(units) > max_refits) refit <- sort(order(abs(approx), decreasing = TRUE)[seq_len(max_refits)])

  thr0 <- x[["ztp_threshold"]]; hi0 <- x[["ztp_threshold_hi"]]
  one <- function(j) {
    f <- .si_fit(formula, dpos[gi != j, , drop = FALSE])
    if (is.null(f)) return(c(NA_real_, NA_real_, NA_real_))
    n1 <- length(f$terms)
    th <- if (!boot) c(.ud_ztp_threshold(n1), 1.15) else if (isTRUE(rethreshold)) .si_boot(f, B, cores) else c(thr0, hi0)
    c(sum(f$terms) / f$df, th)
  }
  res <- do.call(rbind, if (isTRUE(rethreshold)) lapply(refit, one) else .ud_lapply(refit, one, cores))
  v0 <- .si_verdict(T0, thr0, hi0); v <- .si_verdict(res[, 1L], res[, 2L], res[, 3L])
  drops <- data.frame(dropped = units[refit], n_dropped = n_u[refit], statistic = res[, 1L], d_statistic = res[, 1L] - T0,
                      threshold = res[, 2L], verdict = v, changed = !is.na(v) & v != v0, stringsAsFactors = FALSE)
  structure(list(full = list(statistic = T0, threshold = thr0, threshold_hi = hi0, verdict = v0, n_pos = length(grp),
                             method = x[["ztp_threshold_method"]]),
                 contributions = contributions, drops = drops, by = by, rethreshold = isTRUE(rethreshold),
                 n_units = length(units)), class = "screen_influence")
}

#' @export
print.screen_influence <- function(x, digits = 3, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  what <- if (is.null(x$by)) "case" else paste0("cluster of '", x$by, "'")
  word <- c(under = "underdispersed", equi = "not distinguished from the truncated Poisson", over = "overdispersed")
  cat(sprintf("Influence on the at-risk screen: each %s left out in turn\n", what))
  cat(sprintf("  full data: statistic %s against a threshold of %s (%s), %s; %d positive counts\n", f(x$full$statistic),
              f(x$full$threshold), x$full$method, word[[x$full$verdict]], x$full$n_pos))
  d <- x$drops; ok <- d[is.finite(d$statistic), , drop = FALSE]
  cat(sprintf("  refits: %d of %d%s%s\n", nrow(d), x$n_units,
              if (nrow(d) < x$n_units) " (those that move the statistic most by their shares)" else "",
              if (nrow(ok) < nrow(d)) sprintf("; %d not computed (failed or saturated)", nrow(d) - nrow(ok)) else ""))
  if (!nrow(ok)) return(invisible(x))
  j <- which.max(ok$statistic); k <- which.min(ok$statistic)
  cat(sprintf("  statistic across the refits: %s (without %s) to %s (without %s)\n", f(ok$statistic[k]), ok$dropped[k],
              f(ok$statistic[j]), ok$dropped[j]))
  ch <- ok[ok$changed, , drop = FALSE]
  if (nrow(ch)) {
    cat(sprintf("  the verdict changes without: %s\n", paste(utils::head(ch$dropped, 10L), collapse = ", ")))
    if (nrow(ch) > 10L) cat("  ... and", nrow(ch) - 10L, "more ($drops)\n")
  } else cat(sprintf("  no single omission changes the verdict%s\n",
                     if (x$full$method == "bootstrap" && !x$rethreshold) " (judged by the full data's threshold)" else ""))
  invisible(x)
}
