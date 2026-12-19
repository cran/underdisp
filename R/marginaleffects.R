## ---------------------------------------------------------------------------
## marginaleffects methods (the package is in Suggests; the methods are
## registered when it is loaded). They rest on .qoi_par(), the parameters of a
## class's quantities of interest (qoi_predict.R): get_coef() is its `theta`,
## the coefficients of every equation and the dispersion parameter; set_coef()
## is its `set`; get_vcov() is the covariance .qoi_ci() would use, or the
## covariance of the stored bootstrap draws; get_predict() is predict(). So a
## marginaleffects estimate equals the package's own (predict(), ame()), and
## its delta method carries the dispersion parameter.
## ---------------------------------------------------------------------------

## the classes marginaleffects is told to accept (gec_fe inherits gec)
.ud_me_classes <- c("cpb", "cpb_fe", "gec", "count_reg", "hurdle_cpb", "hurdle_gec", "hurdle_count",
                    "zi_cpb", "zi_gec", "zi_count")

## marginaleffects accepts a class outside its own list only if the option names it: add the package's classes
.ud_me_register <- function() {
  old <- getOption("marginaleffects_model_classes")
  if (is.null(old) || is.character(old)) options(marginaleffects_model_classes = union(old, .ud_me_classes))
  invisible()
}

.ud_me_once <- function(key, ...) {
  if (isTRUE(.ud_state[[key]])) return(invisible())
  assign(key, TRUE, envir = .ud_state)
  message(...)
}

## the floor support is a frozen option: its mean jumps at integer ceilings, so a numerical slope depends on the step
.ud_me_check <- function(model) {
  if (inherits(model, c("cpb", "cpb_fe", "hurdle_cpb", "zi_cpb")) && .cpb_fl(.cpb_support(model)))
    stop("The marginaleffects methods do not take a CPB fit on the floor support (support = \"floor\"), whose mean ",
         "jumps at integer ceilings; fit King's CPB (support = \"ceiling\"), or use ame() with 'from' and 'to'.",
         call. = FALSE)
  invisible(model)
}

## TRUE for a fit with unit effects that neither its covariance nor its bootstrap draws carry (a concentrated
## fixed-effects fit, or a zero-inflated fit's zero-equation unit dummies)
.ud_me_own_units <- function(model)
  inherits(model, c("cpb_fe", "gec_fe")) ||
    (inherits(model, "hurdle_cpb") && inherits(model[["intensity"]], "cpb_fe")) ||
    (inherits(model, "zi_cpb") && (!is.null(model[["fe"]]) || !is.null(model[["refit_args"]][["zero_fe"]]))) ||
    (inherits(model, "zi_gec") && !is.null(model[["zero_fe"]]))

.ud_me_coef <- function(model, ...) .qoi_par(.ud_me_check(model))$theta

.ud_me_set_coef <- function(model, coefs, ...) {
  p <- .qoi_par(model); th <- p$theta
  if (is.null(names(coefs)) || !all(names(coefs) %in% names(th)))
    stop("set_coef(): 'coefs' must be named as get_coef() names the fit's parameters.", call. = FALSE)
  th[names(coefs)] <- coefs
  p$set(th)
}

.ud_me_vcov <- function(model, vcov = NULL, ...) {
  if (isFALSE(vcov)) return(NULL)
  ## The mean of a CPB, and of a Katz fit below delta = 1, is kinked in its parameters where a ceiling crosses an
  ## integer, so a delta-method standard error depends on the differencing step (and at alpha-hat = 1 the step
  ## leaves the parameter space). marginaleffects gets estimates and no standard errors for these fits.
  kink <- inherits(model, c("cpb", "hurdle_cpb", "zi_cpb")) ||
    (inherits(model, c("gec", "hurdle_gec", "zi_gec")) && isTRUE(model[["delta"]] < 1))
  no_se <- function() {
    .ud_me_check(model)
    .ud_me_once("me_kink", "underdisp: a CPB fit, or a Katz fit with delta below one, gets estimates but no standard ",
                "errors from marginaleffects: its mean is kinked in the parameters where a ceiling crosses an integer, ",
                "so a delta-method standard error depends on the differencing step. ame(), first_difference() and ",
                "predict(interval = ) give intervals from the fit's bootstrap draws.")
    return(NULL)
  }
  p <- .qoi_par(.ud_me_check(model)); nm <- names(p$theta)
  if (is.matrix(vcov)) {
    if (!identical(dim(vcov), c(length(nm), length(nm))))
      stop("A 'vcov' matrix must have one row and column for each of the fit's ", length(nm), " parameters (",
           paste(nm, collapse = ", "), ").", call. = FALSE)
    if (is.null(rownames(vcov))) dimnames(vcov) <- list(nm, nm)
    if (!setequal(rownames(vcov), nm)) stop("A 'vcov' matrix must be named as get_coef() names the fit's parameters.",
                                           call. = FALSE)
    if (kink) return(no_se())
    return(vcov[nm, nm, drop = FALSE])
  }
  if (!is.null(vcov) && !isTRUE(vcov))
    stop("The marginaleffects methods use the fit's own covariance, or a matrix given as 'vcov'; choose the kind ",
         "of standard error when fitting (the 'se' and 'cluster' arguments).", call. = FALSE)
  if (kink) return(no_se())
  if (.ud_me_own_units(model)) {
    .ud_me_once("me_own", "underdisp: a fit with concentrated unit effects, or zero-equation unit dummies, gets no ",
                "standard errors from marginaleffects: the fit's bootstrap resamples units, so its draws do not carry ",
                "a unit's own effect. ame(B = ) gives the average effect an interval by refitting.")
    return(NULL)
  }
  V <- p$vc
  if (is.null(V) && !is.null(p$draws)) {
    D <- p$draws
    for (h in setdiff(intersect(p$hold, nm), colnames(D)))                     # held at the estimate in every draw
      D <- cbind(D, matrix(p$theta[[h]], nrow(D), 1L, dimnames = list(NULL, h)))
    if (all(nm %in% colnames(D)) && nrow(D) > 1L) V <- stats::cov(D[, nm, drop = FALSE])
  }
  if (is.null(V) || !all(nm %in% rownames(V)) || anyNA(V[nm, nm])) {
    .ud_me_once("me_novc", "underdisp: this fit has no covariance for all of its parameters, so marginaleffects ",
                "reports no standard errors; fit with standard errors (for cpb() and gec(), se = \"bootstrap\").")
    return(NULL)
  }
  V[nm, nm, drop = FALSE]
}

.ud_me_predict <- function(model, newdata = NULL, type = "response", ...) {
  .ud_me_check(model)
  if (is.null(newdata)) newdata <- stats::model.frame(model)
  if (is.null(type)) type <- "response"
  pr <- stats::predict(model, newdata = newdata, type = type)
  if (!is.numeric(pr) || !is.null(dim(pr)) || length(pr) != nrow(newdata))
    stop("predict(type = \"", type, "\") does not give one number per row, which marginaleffects needs.", call. = FALSE)
  out <- data.frame(rowid = if ("rowid" %in% names(newdata)) newdata[["rowid"]] else seq_len(nrow(newdata)),
                    estimate = as.numeric(pr))
  out
}

#' marginaleffects methods
#'
#' Methods that let the \pkg{marginaleffects} package (Arel-Bundock, Greifer
#' and Heiss 2024) work on a fit of any class of this package: `predictions()`,
#' `comparisons()`, `slopes()`, `hypotheses()` and their averages.
#'
#' The parameter vector holds the coefficients of every equation and the
#' dispersion parameter, so the delta method carries the dispersion parameter.
#' An estimate is the package's own: a slope from `avg_slopes()` equals the one
#' [ame()] reports. `type` is the `type` of the class's `predict()` method, so
#' the two-part models give their equation-specific quantities.
#'
#' The covariance is the fit's own. For the count families ([count_reg()],
#' [hurdle_count()], [zi_count()]) it is the analytic, robust or clustered
#' covariance chosen at the fit. For a Katz fit with `delta` above one
#' ([gec()] and its two-part models with `se = "bootstrap"`) it is the
#' covariance of the stored draws; the interval is then the delta method's
#' normal interval, where [ame()] and [first_difference()] take the percentile
#' interval of the draws, and the two differ when the draws are skewed. A
#' matrix can be given as `vcov`; the other choices of \pkg{marginaleffects}'
#' `vcov` argument are refused, since the kind of standard error is chosen at
#' the fit.
#'
#' A CPB fit ([cpb()], [hurdle_cpb()], [zi_cpb()]) and a Katz fit with `delta`
#' below one get estimates but no standard errors. Their mean is kinked in the
#' parameters wherever a ceiling \eqn{\lambda/(1-\alpha)} crosses an integer,
#' so a delta-method standard error depends on the step of the numerical
#' derivative: for the average slope of one simulated fit it ran from 0.020 to
#' 0.026 over step sizes where the standard deviation over the bootstrap draws
#' was 0.022, and for a single row near a ceiling it was about fifty times too
#' large. [ame()], [first_difference()] and `predict(interval = )` give these
#' fits intervals from the bootstrap draws, which involve no derivative; for a
#' hurdle each intensity draw is paired with a normal draw of the
#' participation coefficients.
#'
#' For a two-part fit \pkg{marginaleffects} finds the variables of the count
#' equation only: `avg_slopes()` without `variables` leaves out a covariate
#' that enters only the second equation, and `datagrid()` and
#' `newdata = "mean"` do not work. Name the variable (`variables = "z"`) and
#' give `newdata` as a data frame.
#'
#' A fit with concentrated unit effects ([cpb_fe()], [gec_fe()], a two-part CPB
#' with `fe`) or zero-equation unit dummies gets estimates but no standard
#' errors, because its bootstrap draws do not carry a unit's own effect;
#' `ame(B = )` gives its average effect an interval. A CPB fit on the floor
#' support is refused.
#'
#' The methods are registered when \pkg{marginaleffects} is loaded, and loading
#' this package adds its classes to the option
#' `marginaleffects_model_classes`.
#'
#' @param model A fitted `underdisp` model.
#' @param coefs A named vector of parameter values.
#' @param vcov `NULL` or `TRUE` for the fit's covariance, `FALSE` for none, or
#'   a matrix.
#' @param newdata The rows to predict; by default the data of the fit.
#' @param type The `type` of the class's `predict()` method.
#' @param ... Unused.
#' @return `get_coef()` a named vector, `set_coef()` the fit with its
#'   parameters replaced, `get_vcov()` a matrix or `NULL`, and `get_predict()`
#'   a data frame with `rowid` and `estimate`.
#' @references Arel-Bundock, V., Greifer, N. and Heiss, A. (2024). How to
#'   interpret statistical models using marginaleffects for R and Python.
#'   *Journal of Statistical Software*, 111(9), 1-32.
#' @examplesIf requireNamespace("marginaleffects", quietly = TRUE)
#' set.seed(1); x <- rnorm(300)
#' d <- data.frame(y = rcpb(300, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
#' fit <- count_reg(y ~ x, d, family = "genpois")
#' marginaleffects::avg_slopes(fit)
#' ame(fit, "x", d)
#' @name marginaleffects_methods
NULL

#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.cpb <- function(model, ...) .ud_me_coef(model, ...)
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.cpb_fe <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.gec <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.count_reg <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.hurdle_cpb <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.hurdle_gec <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.hurdle_count <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.zi_cpb <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.zi_gec <- get_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_coef
get_coef.zi_count <- get_coef.cpb

#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.cpb <- function(model, coefs, ...) .ud_me_set_coef(model, coefs, ...)
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.cpb_fe <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.gec <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.count_reg <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.hurdle_cpb <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.hurdle_gec <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.hurdle_count <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.zi_cpb <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.zi_gec <- set_coef.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::set_coef
set_coef.zi_count <- set_coef.cpb

#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.cpb <- function(model, vcov = NULL, ...) .ud_me_vcov(model, vcov, ...)
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.cpb_fe <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.gec <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.count_reg <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.hurdle_cpb <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.hurdle_gec <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.hurdle_count <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.zi_cpb <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.zi_gec <- get_vcov.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_vcov
get_vcov.zi_count <- get_vcov.cpb

#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.cpb <- function(model, newdata = NULL, type = "response", ...) .ud_me_predict(model, newdata, type, ...)
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.cpb_fe <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.gec <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.count_reg <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.hurdle_cpb <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.hurdle_gec <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.hurdle_count <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.zi_cpb <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.zi_gec <- get_predict.cpb
#' @rdname marginaleffects_methods
#' @exportS3Method marginaleffects::get_predict
get_predict.zi_count <- get_predict.cpb
