## ---------------------------------------------------------------------------
## Influence on the CPB's ceiling. The support of King's CPB ends at
## lambda_i / (1 - alpha), so the cases whose counts sit at their largest
## admissible value bound alpha from below, and one of them can move the
## ceiling and the fit. ceiling_influence() names those cases and refits the
## model without each of them (or without each cluster that holds one).
## ---------------------------------------------------------------------------

## the fit's call evaluated again on `d` (rows `idx` of the data), standard errors off: the model's own
## deterministic multistart, so a refit without a binding case searches the support that case had closed
.ci_refit <- function(object, d, idx, args, rowvec, fun) {
  a <- args; for (v in rowvec) a[[v]] <- a[[v]][idx]
  tryCatch(.ud_quiet_guard(do.call(fun, c(list(data = d, se = "none"), a))), error = function(e) NULL)
}

#' Influence of single cases on the CPB's ceiling
#'
#' The support of the continuous parameter binomial ends at the implied
#' ceiling \eqn{\lambda_i / (1 - \alpha)}, and the likelihood admits no count
#' above it. The cases whose counts equal the largest count their ceiling
#' admits therefore bound \eqn{\alpha} from below: they bind the ceiling, and
#' one of them can move the dispersion estimate, the ceiling and the fit.
#' `ceiling_influence()` lists the binding cases and refits the model without
#' each of them, or without each cluster of `by` that holds one, and reports
#' how the dispersion parameter, the coefficients and the largest implied
#' ceiling move.
#'
#' Each refit is the fit's own call on the remaining rows, with standard
#' errors off and the model's full search, since leaving out a binding case
#' opens a part of the support that the case had closed. The run therefore
#' takes about one fit for each case or cluster left out (see `cores`).
#' `drop = "all"` leaves out every case or cluster in turn.
#'
#' A fit whose results change little when its binding cases are left out does
#' not rest on them. Where one case moves \eqn{\alpha} substantially, or moves
#' it to one (the Poisson limit, no underdispersion), the ceiling and the
#' dispersion verdict rest on that case, and it should be examined.
#'
#' @param object A `"cpb"` or `"cpb_fe"` fit on King's support (the default).
#' @param data The data the model was fit to: the rows the fit used, in their
#'   order (rows with missing values removed).
#' @param by Optional name of a column of `data`: leave out whole clusters
#'   (for a `"cpb_fe"` fit, usually its unit) instead of single cases.
#' @param drop `"binding"` (the default) leaves out the binding cases, or the
#'   clusters that hold one; `"all"` every case or cluster.
#' @param slack Cases whose count is within `slack` of the largest count
#'   their ceiling admits are treated as binding; the default `0` takes those
#'   at it.
#' @param cores Worker processes for the refits; see [cpb()].
#' @return An object of class `"ceiling_influence"`: `binding`, a data frame
#'   of the binding cases (`row`, the count `y`, the fitted `rate`, the
#'   `ceiling`, the largest admissible count `max_count`, and `by`'s value);
#'   `full`, the fit's dispersion parameter, coefficients and largest
#'   ceiling; and `drops`, one row for each case or cluster left out, with
#'   the refit's `alpha`, its change `d_alpha`, the coefficients, the largest
#'   ceiling among the remaining rows (`max_ceiling`), and `converged`.
#' @seealso [implied_ceiling()], [ceiling_exceedance()]
#' @examples
#' \donttest{
#' set.seed(1); x <- rnorm(150)
#' d <- data.frame(y = rcpb(150, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
#' fit <- cpb(y ~ x, d, truncated = FALSE, se = "none")
#' ceiling_influence(fit, d)
#' }
#' @export
ceiling_influence <- function(object, data, by = NULL, drop = c("binding", "all"), slack = 0, cores = 1L) {
  drop <- match.arg(drop)
  if (!inherits(object, c("cpb", "cpb_fe")))
    stop("'object' must be a cpb() or cpb_fe() fit.", call. = FALSE)
  sup <- .cpb_support(object)
  if (.cpb_fl(sup))
    stop("ceiling_influence() takes a fit on King's support (support = \"ceiling\"); the floor support is a legacy ",
         "option without the newer diagnostics.", call. = FALSE)
  if (!is.numeric(slack) || length(slack) != 1L || !is.finite(slack) || slack < 0)
    stop("'slack' must be a single number, 0 or more.", call. = FALSE)
  y <- as.numeric(.obs_counts(object)); n <- length(y)
  if (!is.data.frame(data) || nrow(data) != n ||
      !isTRUE(all.equal(as.numeric(stats::model.response(stats::model.frame(object[["formula"]], data, na.action = stats::na.pass))), y)))
    stop("'data' must be the rows the model was fit to, in their order (", n, " rows; remove the rows with ",
         "missing values that the fit left out).", call. = FALSE)
  if (!is.null(by) && (!is.character(by) || length(by) != 1L || !by %in% names(data)))
    stop("'by' must name one column of 'data'.", call. = FALSE)
  cl <- object[["call"]]
  if (is.null(cl)) stop("The fit does not store its call, which the refits need.", call. = FALSE)
  env <- parent.frame()
  args <- as.list(cl)[-1L]; args <- args[setdiff(names(args), c("data", "se", "B", "cores"))]
  args <- lapply(args, function(a) tryCatch(eval(a, env), error = function(e)
    stop("ceiling_influence() refits the model from its call, whose arguments must still be available where it is ",
         "called: ", conditionMessage(e), call. = FALSE)))
  args$support <- sup
  rowvec <- character(0)
  for (v in intersect(c("offset", "weights", "cluster"), names(args))) {
    a <- args[[v]]
    if (is.null(a) || (is.character(a) && length(a) == 1L)) next
    if (length(a) != n) stop("The fit's '", v, "' must be a column of 'data' or one value per row of it.", call. = FALSE)
    rowvec <- c(rowvec, v)
  }
  fun <- get(if (inherits(object, "cpb_fe")) "cpb_fe" else "cpb", envir = asNamespace("underdisp"), mode = "function")

  rate <- as.numeric(.cpb_rate(object)); alpha <- as.numeric(object[["alpha"]])
  ceil <- rate / (1 - alpha); top <- .cpb_top(ceil, sup)
  bind <- which(top - y <= slack)
  grp <- if (is.null(by)) seq_len(n) else as.character(data[[by]])
  if (anyNA(grp)) stop("'by' has missing values on the rows of the fit.", call. = FALSE)
  binding <- data.frame(row = bind, y = y[bind], rate = rate[bind], ceiling = ceil[bind], max_count = top[bind])
  if (!is.null(by)) binding[[by]] <- grp[bind]
  units <- if (drop == "all") unique(grp) else unique(grp[bind])
  b0 <- object[["coefficients"]]
  one <- function(u) {
    idx <- which(grp != u)
    f <- .ci_refit(object, data[idx, , drop = FALSE], idx, args, rowvec, fun)
    if (is.null(f)) return(c(alpha = NA_real_, stats::setNames(rep(NA_real_, length(b0)), names(b0)), max_ceiling = NA_real_,
                             converged = 0))
    b <- f[["coefficients"]][names(b0)]
    c(alpha = as.numeric(f[["alpha"]]), stats::setNames(as.numeric(b), names(b0)),
      max_ceiling = max(as.numeric(.cpb_rate(f)) / (1 - f[["alpha"]])), converged = as.numeric(isTRUE(f[["converged"]])))
  }
  res <- if (length(units)) do.call(rbind, .ud_lapply(units, one, cores)) else NULL
  drops <- if (is.null(res)) NULL else {
    out <- data.frame(dropped = if (is.null(by)) as.integer(units) else as.character(units),
                      n_dropped = as.integer(vapply(units, function(u) sum(grp == u), 0)),
                      alpha = res[, "alpha"], d_alpha = res[, "alpha"] - alpha, stringsAsFactors = FALSE)
    out <- cbind(out, as.data.frame(res[, names(b0), drop = FALSE], optional = TRUE),
                 max_ceiling = res[, "max_ceiling"], converged = res[, "converged"] == 1)
    rownames(out) <- NULL; out
  }
  structure(list(binding = binding, full = list(alpha = alpha, coefficients = b0, max_ceiling = max(ceil)),
                 drops = drops, by = by, drop = drop, n = n), class = "ceiling_influence")
}

#' @export
print.ceiling_influence <- function(x, digits = 3, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  nb <- nrow(x$binding)
  cat(sprintf("Influence on the CPB ceiling: %d of %d cases bind it (count at the largest their ceiling admits)\n", nb, x$n))
  cat(sprintf("  full fit: alpha %s, largest ceiling %s\n", f(x$full$alpha), formatC(x$full$max_ceiling, format = "f", digits = 1)))
  if (nb) { cat("  binding cases:\n"); print(utils::head(x$binding, 10L), digits = digits, row.names = FALSE)
            if (nb > 10L) cat("  ... and", nb - 10L, "more ($binding)\n") }
  d <- x$drops
  if (is.null(d) || !nrow(d)) { cat("  no case binds the ceiling, so none was left out\n"); return(invisible(x)) }
  ok <- d[is.finite(d$alpha), , drop = FALSE]
  cat(sprintf("  left out in turn: %d %s%s\n", nrow(d), if (is.null(x$by)) "case(s)" else paste0("cluster(s) of '", x$by, "'"),
              if (nrow(ok) < nrow(d)) sprintf(" (%d refits failed)", nrow(d) - nrow(ok)) else ""))
  if (nrow(ok)) {
    j <- which.max(abs(ok$d_alpha))
    cat(sprintf("  alpha across the refits: %s to %s; largest change %s (without %s)\n", f(min(ok$alpha)), f(max(ok$alpha)),
                formatC(ok$d_alpha[j], format = "f", digits = digits, flag = "+"), as.character(ok$dropped[j])))
    if (any(ok$alpha >= 1 - 1e-8))
      cat(sprintf("  alpha reaches 1 (the Poisson limit, no underdispersion) without: %s\n",
                  paste(ok$dropped[ok$alpha >= 1 - 1e-8], collapse = ", ")))
  }
  invisible(x)
}
