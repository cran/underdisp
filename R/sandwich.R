## ---------------------------------------------------------------------------
## estfun() and bread() for the count families whose likelihood is smooth in
## its parameters (count_reg() and zi_count()), so that the covariance
## functions of the sandwich package work on a fit. The parameters are the
## fit's full vector, the coefficients and the dispersion on its link scale
## (the dimnames of the fit's full covariance). The derivatives are those of
## .count_vcov(): numerical, in the fit's scaled parameterization.
## ---------------------------------------------------------------------------

## the per-observation log-likelihood of a fit, its parameters, weights and derivative scale
.ud_sw_parts <- function(x) {
  fam <- .count_fam(x[["family"]])
  if (isTRUE(fam$kinked))
    stop("estfun() and bread() need a likelihood that is smooth in its parameters, which the ", fam$label,
         "'s is not; the fit's own standard errors use its expected information.", call. = FALSE)
  n <- x[["n"]]; w <- .ud_w1(x[["weights"]], n); off <- rep_len(x[["offset"]], n)
  sh <- if (fam$nshape) stats::setNames(fam$shape_link(x[["theta"]]), fam$shape_name)
  if (inherits(x, "zi_count")) {
    Xc <- x[["Xc"]]; Zz <- x[["Zz"]]; Y <- x[["y"]]; linkinv <- stats::make.link(x[["link"]])$linkinv
    b <- x[["coefficients"]]; g <- x[["zero.coefficients"]]
    list(par = c(stats::setNames(b, paste0("count:", names(b))), stats::setNames(g, paste0("zero:", names(g))), sh),
         ll_i = function(th) .zi_llik_i(th, Xc, Zz, Y, fam, linkinv, off),
         w = w, n = n, scale = c(.ud_colscale(Xc, w), .ud_colscale(Zz, w), rep(1, fam$nshape)))
  } else {
    X <- x[["X"]]; Y <- x[["Y"]]; tr <- isTRUE(x[["truncated"]])
    list(par = c(x[["coefficients"]], sh),
         ll_i = function(th) .count_llik_i(th, X, Y, fam, tr, off),
         w = w, n = n, scale = c(.ud_colscale(X, w), rep(1, fam$nshape)))
  }
}

.ud_estfun <- function(x, ...) {
  p <- .ud_sw_parts(x); sc <- p$scale; ps <- p$par * sc; k <- length(ps)
  ma <- list(eps = 1e-3, d = 0.1, zero.tol = 1e-8, r = 4, v = 2, show.details = FALSE)   # as .count_vcov()
  S <- numDeriv::jacobian(function(u) p$ll_i((ps + u) / sc), rep(0, k), method.args = ma)
  S <- sweep(S, 2, sc, "*") * p$w                             # to the parameters' own scale; weighted rows
  colnames(S) <- names(p$par)
  S
}

.ud_bread <- function(x, ...) {
  p <- .ud_sw_parts(x)
  p$n * .count_vcov(p$par, p$ll_i, "analytic", nm = names(p$par), w = p$w, scale = p$scale)
}

#' Score contributions and bread for the sandwich package
#'
#' `estfun()` and `bread()` methods for [count_reg()] and [zi_count()] fits,
#' so that the covariance functions of the \pkg{sandwich} package
#' that work from these two methods (`sandwich()`, `vcovCL()`, `vcovOPG()`,
#' `vcovPL()`) can be applied to a fit after it is made. `vcovHC()` and
#' `vcovBS()` are not among them: `vcovHC()` builds its corrections from a
#' generalized linear model's working residuals and leverages, which a family
#' with a dispersion parameter does not have (`sandwich()` gives its HC0
#' covariance, and `se = "robust"` at the fit the same), and `vcovBS()` refits
#' through a `subset` argument the fitting functions do not take.
#'
#' The parameters are the fit's full vector: the coefficients (of both
#' equations for a zero-inflated fit) and the dispersion parameter on its link
#' scale, as the dimnames show. `estfun()` gives one row per observation, the
#' derivative of its log-likelihood, multiplied by its weight; `bread()` is
#' the number of observations times the inverse of the observed information.
#' With frequency weights \pkg{sandwich} squares the weights in the meat,
#' where the fit's own robust covariance (`se = "robust"`) counts a row of
#' weight `w` as `w` rows, so the two differ for a weighted fit.
#'
#' The methods need a likelihood that is smooth in its parameters. They are
#' not given for the CPB and the generalized event count, whose inference is a
#' bootstrap, and they stop for the exponentially weighted Poisson families.
#' A hurdle fit is two separate fits: apply the functions to its parts.
#'
#' @param x A `"count_reg"` or `"zi_count"` fit.
#' @param ... Unused.
#' @return `estfun()` an observations-by-parameters matrix; `bread()` a square
#'   matrix over the parameters.
#' @examplesIf requireNamespace("sandwich", quietly = TRUE)
#' set.seed(1); x <- rnorm(300)
#' d <- data.frame(y = rnbinom(300, mu = exp(1 + 0.4 * x), size = 2), x = x,
#'                 g = sample(30, 300, replace = TRUE))
#' fit <- count_reg(y ~ x, d, family = "negbin")
#' sqrt(diag(sandwich::sandwich(fit)))
#' sqrt(diag(sandwich::vcovCL(fit, cluster = d$g)))
#' @name sandwich_methods
NULL

#' @rdname sandwich_methods
#' @exportS3Method sandwich::estfun
estfun.count_reg <- function(x, ...) .ud_estfun(x, ...)
#' @rdname sandwich_methods
#' @exportS3Method sandwich::estfun
estfun.zi_count <- function(x, ...) .ud_estfun(x, ...)
#' @rdname sandwich_methods
#' @exportS3Method sandwich::bread
bread.count_reg <- function(x, ...) .ud_bread(x, ...)
#' @rdname sandwich_methods
#' @exportS3Method sandwich::bread
bread.zi_count <- function(x, ...) .ud_bread(x, ...)
