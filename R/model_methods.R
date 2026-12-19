## ---------------------------------------------------------------------------
## Standard model methods: formula(), terms(), model.frame(), model.matrix()
## for every fit class. update() needs no method: stats::update.default()
## works from the stored call and formula().
##
## A two-part fit has two equations. `model = "count"` (the default) is the
## count equation of every class; the second is "participation" for the
## hurdles and "zero" for the zero-inflated mixtures, the names predict() and
## the fitting functions use.
##
## No fit stores its model frame. model.frame() evaluates the call's `data`
## again, as stats::model.frame() does for a fit made with model = FALSE,
## takes the rows the fit used and checks them against the stored response.
## ---------------------------------------------------------------------------

## the name of a two-part fit's second equation; NULL for a single equation
.ud_second_eq <- function(x) {
  if (inherits(x, c("hurdle_cpb", "hurdle_gec", "hurdle_count"))) "participation"
  else if (inherits(x, c("zi_cpb", "zi_gec", "zi_count"))) "zero"
}

.ud_eq <- function(x, model) {
  ok <- c("count", .ud_second_eq(x))
  if (!is.character(model) || length(model) != 1L || !model %in% ok)
    stop("'model' must be ", paste0("\"", ok, "\"", collapse = " or "), " for a ", class(x)[1L], " fit.", call. = FALSE)
  model
}

## [[ ]] throughout: $ would partial-match (X to Xc, Z to Zz)
.ud_eq_terms <- function(x, model)
  switch(model,
         count = if (!is.null(x[["terms"]])) x[["terms"]] else stats::terms(x[["formula"]]),
         participation = stats::delete.response(stats::terms(x[["participation"]])),
         zero = x[["zero_terms"]])

.ud_eq_formula <- function(x, model) {
  if (model == "count") return(x[["formula"]])
  f <- stats::formula(.ud_eq_terms(x, model))
  environment(f) <- environment(x[["formula"]])
  f
}

.ud_eq_contrasts <- function(x, model)
  switch(model,
         count = if (!is.null(x[["contrasts"]])) x[["contrasts"]]
                 else if (!is.null(x[["int_contrasts"]])) x[["int_contrasts"]]
                 else if (is.list(x[["intensity"]])) x[["intensity"]][["contrasts"]],
         participation = x[["participation"]][["contrasts"]],
         zero = x[["zero_contrasts"]])

## the data frame of the fit's call, evaluated where the formula was written
.ud_fit_data <- function(x) {
  d <- tryCatch(eval(x[["call"]][["data"]], environment(x[["formula"]])), error = function(e) NULL)
  if (!is.data.frame(d))
    stop("The data of this fit cannot be found: model.frame() evaluates the fit's 'data' argument again, ",
         "where its formula was written.", call. = FALSE)
  d
}

.ud_model_frame <- function(x, model) {
  model <- .ud_eq(x, model)
  d <- .ud_fit_data(x)
  changed <- function() stop("The fit's 'data' has changed since the model was fit.", call. = FALSE)
  rows <- if (!is.null(x[["rows"]])) x[["rows"]]
          else {
            r <- .ud_kept_rows(stats::model.frame(x[["formula"]], d, na.action = stats::na.omit), d)
            ## a fit drops a row with a missing value in any of its variables: the second equation's and the
            ## fixed-effects columns as well as the count equation's
            v <- c(x[["fe"]], x[["part_fe"]], x[["zero_fe"]], x[["fe_var"]])
            s <- .ud_second_eq(x)
            if (!is.null(s)) v <- c(v, tryCatch(all.vars(.ud_eq_terms(x, s)), error = function(e) NULL))
            v <- intersect(unique(unlist(v)), names(d))
            if (length(v)) r <- r[stats::complete.cases(d[r, v, drop = FALSE])]
            r
          }
  y <- .obs_counts(x)
  if (length(rows) != length(y) || (length(rows) && max(rows) > nrow(d))) changed()
  dr <- d[rows, , drop = FALSE]
  if (!isTRUE(all.equal(as.numeric(stats::model.response(stats::model.frame(x[["formula"]], dr, na.action = stats::na.pass))),
                        as.numeric(y))))
    changed()
  stats::model.frame(.ud_eq_terms(x, model), dr, na.action = stats::na.pass, drop.unused.levels = TRUE)
}

.ud_model_matrix <- function(x, model) {
  model <- .ud_eq(x, model)
  M <- switch(model,
              count = if (!is.null(x[["X"]])) x[["X"]] else x[["Xc"]],
              participation = stats::model.matrix(x[["participation"]]),
              zero = if (!is.null(x[["Z"]])) x[["Z"]] else x[["Zz"]])
  if (!is.null(M)) return(M)
  ## a hurdle stores its count equation's matrix for the positive counts only: rebuild it for every row
  stats::model.matrix(.ud_eq_terms(x, model), .ud_model_frame(x, model), contrasts.arg = .ud_eq_contrasts(x, model))
}

#' Formula, terms, model frame and design matrix of a fitted model
#'
#' The standard accessors for every fit class of the package, so that
#' [stats::update()] and packages that work from these methods can use a fit.
#'
#' A two-part fit has two equations, chosen by `model`: `"count"` is the count
#' equation, `"participation"` the hurdles' binary equation, and `"zero"` the
#' zero-inflation equation of the mixtures. The second equation's formula is
#' one-sided.
#'
#' The fits do not store their model frame. `model.frame()` evaluates the
#' fit's `data` argument again, in the environment of its formula, and returns
#' the rows the fit used; it stops if the data cannot be found or no longer
#' match the fitted response. The frame holds the equation's variables, not
#' the offset, the weights, or a fixed-effects or clustering variable given by
#' name.
#'
#' `model.matrix()` returns the design matrix the fit used. With unit fixed
#' effects given through `fe`, `part_fe` or `zero_fe`, the unit effects are
#' estimated apart from the matrix where the fit concentrates them out, so
#' they are not among its columns there. For a hurdle's count equation the
#' matrix covers every row, zeros included, although the count equation is
#' fitted to the positive counts.
#'
#' [stats::update()] refits from the stored call; its formula argument changes
#' the count equation, and the second equation changes through the
#' `participation` or `zero` argument.
#'
#' @param x,formula,object A fitted `underdisp` model.
#' @param model The equation: `"count"` (the default), or `"participation"`
#'   (hurdles) or `"zero"` (zero-inflated mixtures).
#' @param ... Unused.
#' @return A formula, a `terms` object, a data frame, or a matrix.
#' @examples
#' set.seed(1); x <- rnorm(200)
#' d <- data.frame(y = rcpb(200, exp(1 + 0.4 * x), 0.5, truncated = FALSE), x = x)
#' fit <- cpb(y ~ x, d, truncated = FALSE, se = "none")
#' formula(fit)
#' head(model.matrix(fit))
#' head(model.frame(fit))
#' update(fit, . ~ 1)
#' @name model_methods
NULL

#' @rdname model_methods
#' @method terms cpb
#' @export
terms.cpb <- function(x, ...) .ud_eq_terms(x, "count")
#' @rdname model_methods
#' @method terms cpb_fe
#' @export
terms.cpb_fe <- terms.cpb
#' @rdname model_methods
#' @method terms gec
#' @export
terms.gec <- terms.cpb
#' @rdname model_methods
#' @method terms count_reg
#' @export
terms.count_reg <- terms.cpb
#' @rdname model_methods
#' @method terms hurdle_cpb
#' @export
terms.hurdle_cpb <- function(x, model = "count", ...) .ud_eq_terms(x, .ud_eq(x, model))
#' @rdname model_methods
#' @method terms hurdle_gec
#' @export
terms.hurdle_gec <- terms.hurdle_cpb
#' @rdname model_methods
#' @method terms hurdle_count
#' @export
terms.hurdle_count <- terms.hurdle_cpb
#' @rdname model_methods
#' @method terms zi_cpb
#' @export
terms.zi_cpb <- terms.hurdle_cpb
#' @rdname model_methods
#' @method terms zi_gec
#' @export
terms.zi_gec <- terms.hurdle_cpb
#' @rdname model_methods
#' @method terms zi_count
#' @export
terms.zi_count <- terms.hurdle_cpb

#' @rdname model_methods
#' @method formula hurdle_cpb
#' @export
formula.hurdle_cpb <- function(x, model = "count", ...) .ud_eq_formula(x, .ud_eq(x, model))
#' @rdname model_methods
#' @method formula hurdle_gec
#' @export
formula.hurdle_gec <- formula.hurdle_cpb
#' @rdname model_methods
#' @method formula hurdle_count
#' @export
formula.hurdle_count <- formula.hurdle_cpb
#' @rdname model_methods
#' @method formula zi_cpb
#' @export
formula.zi_cpb <- formula.hurdle_cpb
#' @rdname model_methods
#' @method formula zi_gec
#' @export
formula.zi_gec <- formula.hurdle_cpb
#' @rdname model_methods
#' @method formula zi_count
#' @export
formula.zi_count <- formula.hurdle_cpb

#' @rdname model_methods
#' @method model.frame cpb
#' @export
model.frame.cpb <- function(formula, ...) .ud_model_frame(formula, "count")
#' @rdname model_methods
#' @method model.frame cpb_fe
#' @export
model.frame.cpb_fe <- model.frame.cpb
#' @rdname model_methods
#' @method model.frame gec
#' @export
model.frame.gec <- model.frame.cpb
#' @rdname model_methods
#' @method model.frame count_reg
#' @export
model.frame.count_reg <- model.frame.cpb
#' @rdname model_methods
#' @method model.frame hurdle_cpb
#' @export
model.frame.hurdle_cpb <- function(formula, model = "count", ...) .ud_model_frame(formula, model)
#' @rdname model_methods
#' @method model.frame hurdle_gec
#' @export
model.frame.hurdle_gec <- model.frame.hurdle_cpb
#' @rdname model_methods
#' @method model.frame hurdle_count
#' @export
model.frame.hurdle_count <- model.frame.hurdle_cpb
#' @rdname model_methods
#' @method model.frame zi_cpb
#' @export
model.frame.zi_cpb <- model.frame.hurdle_cpb
#' @rdname model_methods
#' @method model.frame zi_gec
#' @export
model.frame.zi_gec <- model.frame.hurdle_cpb
#' @rdname model_methods
#' @method model.frame zi_count
#' @export
model.frame.zi_count <- model.frame.hurdle_cpb

#' @rdname model_methods
#' @method model.matrix cpb
#' @export
model.matrix.cpb <- function(object, ...) .ud_model_matrix(object, "count")
#' @rdname model_methods
#' @method model.matrix cpb_fe
#' @export
model.matrix.cpb_fe <- model.matrix.cpb
#' @rdname model_methods
#' @method model.matrix gec
#' @export
model.matrix.gec <- model.matrix.cpb
#' @rdname model_methods
#' @method model.matrix count_reg
#' @export
model.matrix.count_reg <- model.matrix.cpb
#' @rdname model_methods
#' @method model.matrix hurdle_cpb
#' @export
model.matrix.hurdle_cpb <- function(object, model = "count", ...) .ud_model_matrix(object, model)
#' @rdname model_methods
#' @method model.matrix hurdle_gec
#' @export
model.matrix.hurdle_gec <- model.matrix.hurdle_cpb
#' @rdname model_methods
#' @method model.matrix hurdle_count
#' @export
model.matrix.hurdle_count <- model.matrix.hurdle_cpb
#' @rdname model_methods
#' @method model.matrix zi_cpb
#' @export
model.matrix.zi_cpb <- model.matrix.hurdle_cpb
#' @rdname model_methods
#' @method model.matrix zi_gec
#' @export
model.matrix.zi_gec <- model.matrix.hurdle_cpb
#' @rdname model_methods
#' @method model.matrix zi_count
#' @export
model.matrix.zi_count <- model.matrix.hurdle_cpb
