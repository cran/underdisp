## ---------------------------------------------------------------------------
## Tests between nested specifications: a joint Wald test that a set of
## parameters is zero (wald_test(), any class with a covariance), and
## likelihood-ratio tests between nested fits of one count family (anova(),
## the classes whose likelihood is smooth in its parameters).
## ---------------------------------------------------------------------------

## the parameters of a fit and their covariance, as the quantities of interest use them (.qoi_par()); a bootstrap
## fit's covariance is that of its stored draws
.nt_par <- function(object) {
  p <- .qoi_par(object); nm <- names(p$theta); V <- p$vc
  if (is.null(V) && !is.null(p$draws)) {
    D <- p$draws
    k <- intersect(nm, colnames(D))
    if (length(k) && nrow(D) > 1L) V <- stats::cov(D[, k, drop = FALSE])
  }
  list(theta = p$theta, V = V)
}

## the names of the parameters that `terms` (term labels of the count equation) or `coefs` (parameter names) select
.nt_select <- function(object, theta, terms, coefs) {
  nm <- names(theta)
  if (!is.null(coefs) && !is.null(terms)) stop("Give 'terms' or 'coefs', not both.", call. = FALSE)
  if (!is.null(coefs)) {
    if (!is.character(coefs) || !all(coefs %in% nm))
      stop("'coefs' must name parameters of the fit: ", paste(nm, collapse = ", "), ".", call. = FALSE)
    return(unique(coefs))
  }
  if (is.null(terms) || !is.character(terms)) stop("Give 'terms' (term labels of the count equation) or 'coefs'.", call. = FALSE)
  X <- stats::model.matrix(object); tl <- attr(stats::terms(object), "term.labels"); as <- attr(X, "assign")
  if (is.null(as)) {                                          # a fixed-effects fit's matrix of covariates: rebuilt from its terms
    mm <- tryCatch(stats::model.matrix(stats::delete.response(stats::terms(object)), stats::model.frame(object)),
                   error = function(e) NULL)
    if (!is.null(mm) && all(colnames(X) %in% colnames(mm))) {
      k <- match(colnames(X), colnames(mm)); as <- attr(mm, "assign")[k]
    }
  }
  if (is.null(as)) stop("The count equation's design matrix does not record its terms; give 'coefs' instead.", call. = FALSE)
  bad <- setdiff(terms, tl)
  if (length(bad)) stop("Not a term of the count equation: ", paste(bad, collapse = ", "), " (its terms: ",
                        paste(tl, collapse = ", "), ").", call. = FALSE)
  cols <- colnames(X)[as %in% match(terms, tl)]
  hit <- vapply(cols, function(cn) { k <- nm[nm %in% c(cn, paste0("count:", cn), paste0("intensity:", cn))]
                                     if (length(k) == 1L) k else NA_character_ }, "")
  if (anyNA(hit)) stop("The terms' coefficients could not be matched to the fit's parameters; give 'coefs' instead.",
                       call. = FALSE)
  unname(hit)
}

#' Joint Wald test that a set of coefficients is zero
#'
#' Tests whether a block of covariates belongs in a model: the hypothesis that
#' the coefficients of the given terms are all zero, by the Wald statistic
#' \eqn{\hat\theta_S' V_{SS}^{-1} \hat\theta_S} against a chi-squared
#' distribution with as many degrees of freedom as coefficients tested.
#'
#' The covariance is the fit's own: analytic, robust or clustered for the
#' count families as chosen at the fit, and the covariance of the stored
#' bootstrap draws for a fit whose inference is a bootstrap ([cpb()], [gec()]
#' and their two-part models, which then need `se = "bootstrap"`). A test
#' from a clustered covariance is valid with many clusters; with as many
#' coefficients tested as clusters, or more, the covariance of the block is
#' singular and the test stops.
#'
#' `terms` names terms of the count equation (a factor's term tests all of its
#' dummies together). `coefs` names parameters directly, as `names()` of the
#' result's `coefficients` show them, and reaches the second equation of a
#' two-part fit (`"zero:z"`, `"participation:z"`).
#'
#' @param object A fitted model of any class of the package.
#' @param terms Term labels of the count equation.
#' @param coefs Parameter names, instead of `terms`.
#' @return An object of class `"ud_wald"`: the `statistic`, its degrees of
#'   freedom `df`, the `p.value`, and the tested `coefficients`.
#' @seealso [anova.count_reg()] for likelihood-ratio tests between nested
#'   fits; [dispersion_test()] and [zi_test()] for the dispersion parameter
#'   and zero inflation.
#' @examples
#' set.seed(1); n <- 300; x <- rnorm(n); z <- rnorm(n)
#' g <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
#' d <- data.frame(y = rnbinom(n, mu = exp(1 + 0.4 * x), size = 2), x = x, z = z, g = g)
#' fit <- count_reg(y ~ x + z + g, d, family = "negbin")
#' wald_test(fit, terms = c("z", "g"))
#' @export
wald_test <- function(object, terms = NULL, coefs = NULL) {
  if (!inherits(object, c("cpb", "cpb_fe", "gec", "count_reg", "hurdle_cpb", "hurdle_gec", "hurdle_count", "zi_cpb",
                          "zi_gec", "zi_count")))
    stop("'object' must be a fitted model of this package.", call. = FALSE)
  p <- .nt_par(object)
  sel <- .nt_select(object, p$theta, terms, coefs)
  V <- p$V
  if (is.null(V) || !all(sel %in% rownames(V)) || anyNA(V[sel, sel]))
    stop("The fit has no covariance for these coefficients; fit with standard errors (for cpb() and gec(), ",
         "se = \"bootstrap\").", call. = FALSE)
  b <- p$theta[sel]; Vs <- V[sel, sel, drop = FALSE]
  if (anyNA(b)) stop("A tested coefficient is not estimated (NA).", call. = FALSE)
  if (rcond(Vs) < 1e-12)
    stop("The covariance of the tested coefficients is singular (with a clustered covariance, more coefficients ",
         "than clusters can support), so they cannot be tested jointly.", call. = FALSE)
  W <- drop(crossprod(b, solve(Vs, b))); df <- length(sel)
  structure(list(statistic = W, df = df, p.value = stats::pchisq(W, df, lower.tail = FALSE), coefficients = b,
                 se.type = if (is.null(object[["se.type"]])) NA_character_ else object[["se.type"]]),
            class = "ud_wald")
}

#' @export
print.ud_wald <- function(x, digits = 4, ...) {
  cat("Joint Wald test that ", x$df, if (x$df == 1L) " coefficient is" else " coefficients are", " zero\n", sep = "")
  cat("  ", paste(names(x$coefficients), collapse = ", "), "\n", sep = "")
  cat(sprintf("  chi-squared = %s on %d df, p = %s\n", formatC(x$statistic, format = "f", digits = 3), x$df,
              format.pval(x$p.value, digits = digits)))
  invisible(x)
}

## what must agree between two fits for a likelihood-ratio comparison, and the columns of every equation
.nt_signature <- function(f) {
  cols <- if (inherits(f, "zi_count")) list(count = colnames(f[["Xc"]]), zero = colnames(f[["Zz"]]))
          else if (inherits(f, "hurdle_count")) list(count = names(f[["int_beta"]]), participation = names(f[["part_beta"]]))
          else list(count = colnames(f[["X"]]))
  ## the CPB's support and offset fix the set of counts each case admits, so nested fits must share them
  cpb <- if (inherits(f, "cpb")) list(support = .cpb_support(f), offset = as.numeric(f[["offset"]]),
                                      max.support = f[["max.support"]]) else NULL
  list(class = class(f)[1L], family = f[["family"]], truncated = isTRUE(f[["truncated"]]),
       link = if (is.null(f[["link"]])) NA_character_ else f[["link"]], y = as.numeric(.obs_counts(f)),
       w = f[["weights"]], cols = cols, cpb = cpb, off = .nt_offset(f),
       mats = if (inherits(f, "zi_count")) list(count = f[["Xc"]], zero = f[["Zz"]])
              else if (inherits(f, "hurdle_count")) list(count = NULL, participation = NULL) else list(count = f[["X"]]))
}

## the offset of a fit's count equation on its estimation rows; 0 when it has none
.nt_offset <- function(f) {
  o <- f[["offset"]]; if (is.null(o)) o <- f[["intensity"]][["offset"]]
  o <- as.numeric(o)
  if (!length(o) || anyNA(o) || all(o == 0)) 0 else o
}

.nt_anova <- function(object, ...) {
  fits <- c(list(object), list(...))
  if (length(fits) < 2L) stop("anova() compares two or more nested fits; give at least one more.", call. = FALSE)
  sg <- lapply(fits, .nt_signature)
  for (k in seq_along(sg)[-1L]) {
    a <- sg[[1L]]; b <- sg[[k]]
    if (!identical(a$class, b$class) || !identical(a$family, b$family) || !identical(a$truncated, b$truncated) ||
        !identical(a$link, b$link))
      stop("anova() compares nested fits of one model: the fits must have the same class, family, truncation and ",
           "link. compare_models() compares fits of different models.", call. = FALSE)
    if (!isTRUE(all.equal(a$y, b$y)) || !isTRUE(all.equal(a$w, b$w)))
      stop("The fits were not made to the same counts (or weights), so their likelihoods cannot be compared.", call. = FALSE)
    if (!isTRUE(all.equal(a$cpb, b$cpb)))
      stop("The CPB fits must share their support, offset and 'max.support' to be nested.", call. = FALSE)
    if (!isTRUE(all.equal(a$off, b$off)))
      stop("The fits have different offsets, so they are not nested: a likelihood-ratio test compares fits that ",
           "differ only in the terms of their equations.", call. = FALSE)
  }
  ll <- vapply(fits, function(f) as.numeric(stats::logLik(f)), 0); df <- vapply(fits, function(f) as.numeric(f[["df"]]), 0)
  o <- order(df, ll); fits <- fits[o]; sg <- sg[o]; ll <- ll[o]; df <- df[o]
  for (k in seq_along(fits)[-1L]) {
    a <- sg[[k - 1L]]$cols; b <- sg[[k]]$cols
    if (!all(mapply(function(u, v) all(u %in% v), a, b)) || df[k] == df[k - 1L])
      stop("The fits are not nested: each must contain the columns of the one before it in every equation, and add ",
           "at least one.", call. = FALSE)
    ma <- sg[[k - 1L]]$mats; mb <- sg[[k]]$mats
    for (e in names(a)) if (is.matrix(ma[[e]]) && is.matrix(mb[[e]]) && nrow(ma[[e]]) == nrow(mb[[e]]) &&
                            !isTRUE(all.equal(unname(ma[[e]][, a[[e]], drop = FALSE]), unname(mb[[e]][, a[[e]], drop = FALSE]))))
      stop("The fits are not nested: a term of the same name holds different values in the two fits (the ", e,
           " equation).", call. = FALSE)
    if (ll[k] < ll[k - 1L] - 1e-6 * max(1, abs(ll[k])))
      warning("A larger fit has a lower log-likelihood than the fit nested in it, so one of them did not reach its ",
              "maximum; the statistic is set to zero.", call. = FALSE)
  }
  if (any(vapply(fits, function(f) isTRUE(f[["se.type"]] %in% c("robust", "cluster")), NA)))
    message("anova(): the likelihood-ratio test takes the model's likelihood as correct; the fits' robust or ",
            "clustered standard errors do not enter it. wald_test() uses them.")
  chi <- c(NA, pmax(2 * diff(ll), 0)); ddf <- c(NA, diff(df))
  out <- data.frame(Df = df, logLik = ll, `Chi Df` = ddf, Chisq = chi,
                    `Pr(>Chisq)` = stats::pchisq(chi, ddf, lower.tail = FALSE), check.names = FALSE)
  rownames(out) <- paste0("Model ", seq_along(fits))
  forms <- vapply(fits, function(f) {
    s <- paste(deparse(f[["formula"]]), collapse = " ")
    z <- if (inherits(f, "zi_count")) f[["zero.formula"]] else if (inherits(f, "hurdle_count")) stats::formula(f, model = "participation")
    if (!is.null(z)) paste0(s, " | ", paste(deparse(z[[length(z)]]), collapse = " ")) else s }, "")
  structure(out, heading = c("Likelihood-ratio tests of nested fits\n",
                             paste0("Model ", seq_along(fits), ": ", forms, collapse = "\n"), ""),
            class = c("anova", "data.frame"))
}

#' Likelihood-ratio tests between nested fits
#'
#' Compares two or more nested fits of one count family, or of the CPB, by the likelihood
#' ratio: twice the gain in log-likelihood of each fit over the one nested in
#' it, against a chi-squared distribution with the difference in parameters
#' as degrees of freedom.
#'
#' The fits must be of the same class, family, truncation and link, made to
#' the same counts, and nested: each contains the columns of the one before
#' it in every equation. They are ordered by their number of parameters. The
#' dispersion parameter is free in every fit, so it is not on a boundary
#' under the hypothesis; [dispersion_test()] tests the dispersion parameter
#' itself and [zi_test()] zero inflation.
#'
#' The likelihood of the count families is smooth in the coefficients, and
#' the chi-squared reference is the standard one. For [cpb()] a restriction on
#' the coefficients moves each case's ceiling, and with it the support, so
#' the standard theory does not give the reference distribution. The method
#' for `"cpb"` fits rests on a simulation study of the test's size instead:
#' 18 designs (200, 500 and 2,000 cases; \eqn{\alpha} of 0.3, 0.5 and 0.8;
#' zero-truncated and not), 1,000 replications each, testing one and two
#' coefficients that are zero. At the 5 percent level the test rejected in
#' 5.1 percent of the replications with one coefficient and 4.9 percent with
#' two, and between 4.0 and 6.2 percent in every design. The study covers
#' independent cases without weights. No method is given for [cpb_fe()], the
#' two-part CPB models or the GEC, which the study did not cover;
#' [wald_test()] with a bootstrap covariance is available there. Fits on the
#' floor support are refused.
#'
#' @param object A `"count_reg"`, `"zi_count"`, `"hurdle_count"` or `"cpb"` fit.
#' @param ... Further fits of the same model, nested with `object`.
#' @return An `"anova"` data frame with one row per fit: its parameters `Df`,
#'   `logLik`, and against the fit before it the difference in parameters,
#'   the statistic `Chisq` and its p-value.
#' @seealso [wald_test()], [compare_models()]
#' @examples
#' set.seed(1); n <- 300; x <- rnorm(n); z <- rnorm(n)
#' d <- data.frame(y = rnbinom(n, mu = exp(1 + 0.4 * x), size = 2), x = x, z = z)
#' f0 <- count_reg(y ~ x, d, family = "negbin", se = "none")
#' f1 <- count_reg(y ~ x + z, d, family = "negbin", se = "none")
#' anova(f0, f1)
#' @name anova.count_reg
#' @method anova count_reg
#' @export
anova.count_reg <- function(object, ...) .nt_anova(object, ...)
#' @rdname anova.count_reg
#' @method anova zi_count
#' @export
anova.zi_count <- function(object, ...) .nt_anova(object, ...)
#' @rdname anova.count_reg
#' @method anova hurdle_count
#' @export
anova.hurdle_count <- function(object, ...) .nt_anova(object, ...)
#' @rdname anova.count_reg
#' @method anova cpb
#' @export
anova.cpb <- function(object, ...) {
  if (any(vapply(c(list(object), list(...)), function(f) inherits(f, "cpb") && .cpb_fl(.cpb_support(f)), NA)))
    stop("anova() takes cpb() fits on King's support (support = \"ceiling\"); the floor support is a legacy option ",
         "without the newer tests.", call. = FALSE)
  .nt_anova(object, ...)
}
