## ---------------------------------------------------------------------------
## Validation designs of cv_score(): which rows train each fit and which rows
## it is scored on. "random" is K-fold over rows; "unit" and "period" hold out
## whole units and whole blocks of periods; "rolling" trains on the periods up
## to an origin and scores the period `horizon` periods after it.
## ---------------------------------------------------------------------------

## the column of `data` that `name` (the argument `arg`) names, without missing values
.cv_col <- function(name, data, arg) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !name %in% names(data))
    stop("'", arg, "' must name one column of 'data'.", call. = FALSE)
  v <- data[[name]]
  if (anyNA(v)) stop("The column '", name, "' ('", arg, "') has missing values.", call. = FALSE)
  v
}

## the periods in their order. Text has no order of its own ("10" sorts before "2"), so a character column is
## refused; a factor's periods are taken in the order of its levels
.cv_periods <- function(tt, name) {
  if (is.character(tt))
    stop("The periods in '", name, "' are text, which sorts as text (\"10\" before \"2\"); give a number, a date, or a ",
         "factor whose levels are in the periods' order.", call. = FALSE)
  sort(unique(tt))
}

## the splits: for each, the rows scored (`test`) and the rows trained on (`train`; NULL for all other rows), and
## for every row the fold or origin that scores it (NA for a row no split scores)
.cv_splits <- function(design, data, k, folds, unit, time, horizon, initial, step, window) {
  n <- nrow(data)
  by_fold <- function(folds, k_used = k, what = "fold") {
    lab <- sort(unique(folds))
    list(folds = folds, what = what, k = k_used, origin = NULL,
         splits = lapply(lab, function(kk) list(label = kk, test = which(folds == kk), train = NULL)))
  }
  if (!is.null(folds)) {
    if (length(folds) != n) stop("'folds' must have length nrow(data).")
    if (anyNA(folds)) stop("'folds' has missing values; every row needs a fold.", call. = FALSE)
    return(c(by_fold(folds, as.numeric(length(unique(folds)))), design = "folds"))        # the folds given, however many 'k' says
  }
  if (design == "random") {
    .ud_check_whole(k, "k", lower = 2)
    return(c(by_fold(sample(rep(seq_len(k), length.out = n))), design = "random"))
  }
  if (design == "unit") {
    .ud_check_whole(k, "k", lower = 2)
    u <- .cv_col(unit, data, "unit"); lev <- unique(u)
    if (length(lev) < k) stop("There are fewer units (", length(lev), ") than folds (k = ", k, ").", call. = FALSE)
    g <- sample(rep(seq_len(k), length.out = length(lev)))                 # whole units to folds, at random
    return(c(by_fold(g[match(u, lev)]), design = "unit"))
  }
  tt <- .cv_col(time, data, "time"); per <- .cv_periods(tt, time); pos <- match(tt, per); Tn <- length(per)
  if (design == "period") {
    .ud_check_whole(k, "k", lower = 2)
    if (Tn < k) stop("There are fewer periods (", Tn, ") than folds (k = ", k, ").", call. = FALSE)
    blk <- rep(seq_len(k), times = diff(round(seq(0, Tn, length.out = k + 1L))))   # k contiguous blocks of periods
    return(c(by_fold(blk[pos]), design = "period"))
  }
  ## rolling origin
  .ud_check_whole(horizon, "horizon", lower = 1); .ud_check_whole(step, "step", lower = 1)
  if (is.null(initial)) initial <- ceiling(Tn / 2)
  .ud_check_whole(initial, "initial", lower = 1)
  .ud_check_whole(window, "window", lower = 1, null_ok = TRUE)
  if (initial + horizon > Tn)
    stop("No period is left to score: 'initial' (", initial, ") plus 'horizon' (", horizon, ") exceeds the ", Tn,
         " periods of '", time, "'.", call. = FALSE)
  origins <- seq(initial, Tn - horizon, by = step)
  fo <- rep(NA_integer_, n)
  splits <- lapply(seq_along(origins), function(j) {
    o <- origins[j]; first <- if (is.null(window)) 1L else max(1L, o - window + 1L)
    list(label = per[o], test = which(pos == o + horizon), train = which(pos >= first & pos <= o))
  })
  for (j in seq_along(splits)) fo[splits[[j]]$test] <- j
  list(folds = fo, what = "origin", k = length(origins), origin = per[origins], splits = splits, design = "rolling",
       horizon = as.integer(horizon), step = as.integer(step), window = if (is.null(window)) NULL else as.integer(window))
}

## the model's variables (response and covariates of every equation, and its fixed-effects variables), and which
## of them are categorical: those a formula wraps in factor(), the fixed-effects variables, and factor or
## character columns. A formula written with a dot is expanded against `data`.
.cv_model_vars <- function(fit, data) {
  fs <- list(tryCatch(stats::formula(fit), error = function(e) NULL))
  for (m in c("participation", "zero")) fs[[length(fs) + 1L]] <- tryCatch(stats::formula(fit, model = m), error = function(e) NULL)
  fs <- Filter(function(f) inherits(f, "formula"), fs)
  vars <- unique(unlist(lapply(fs, function(f) tryCatch(all.vars(stats::terms(f, data = data)), error = function(e) all.vars(f)))))
  txt <- paste(unlist(lapply(fs, function(f) paste(deparse(tryCatch(stats::formula(stats::terms(f, data = data)), error = function(e) f)),
                                                    collapse = ""))), collapse = " ")
  ## the fixed-effects variables: cpb_fe() and gec_fe() keep the name in `fe_var` (their `fe` holds the effects)
  fe <- unlist(lapply(fit[c("fe", "part_fe", "zero_fe", "fe_var")], function(v) if (is.character(v)) v), use.names = FALSE)
  all <- intersect(unique(c(vars, fe)), names(data))
  resp <- unique(unlist(lapply(fs, function(f) if (length(f) == 3L) all.vars(f[[2L]]))))
  rhs <- setdiff(all, resp)
  cat <- rhs[vapply(rhs, function(s) s %in% fe || is.factor(data[[s]]) || is.character(data[[s]]) ||
                                     grepl(paste0("factor(", s, ")"), txt, fixed = TRUE) ||
                                     grepl(paste0("factor(", s, ","), txt, fixed = TRUE), NA)]
  list(all = all, categorical = cat)
}

## for the scored rows: is the row's unit absent from the rows the fit was estimated on, and does any categorical
## variable of the model take a value there that those rows lack. The fit's rows are the training rows without
## missing values in the model's variables.
.cv_new <- function(fit, train, test, unit) {
  mv <- .cv_model_vars(fit, train)
  used <- if (length(mv$all)) stats::complete.cases(train[, mv$all, drop = FALSE]) else rep(TRUE, nrow(train))
  tr <- train[used, , drop = FALSE]
  nu <- if (is.null(unit)) rep(NA, nrow(test)) else !(test[[unit]] %in% tr[[unit]])
  nl <- rep(FALSE, nrow(test))
  for (v in mv$categorical) nl <- nl | !(as.character(test[[v]]) %in% as.character(tr[[v]]))
  list(new_unit = nu, new_level = nl, n_train = tryCatch(as.numeric(stats::nobs(fit)), error = function(e) sum(used)))
}
