## ---------------------------------------------------------------------------
## Calibration tooling: predicted pmf, rootogram, PIT, proper scores
## ---------------------------------------------------------------------------

## The CPB's support. "ceiling" is King's CPB (King 1989; Winkelmann, Signorino
## and King 1995), k = 0..ceiling(n), n = lambda/(1-alpha), the default from
## 0.2.0; "floor" is the package's earlier definition, k = 0..floor(n). A fit
## stores its support; an object fitted before 0.2.0 carries none and was fitted
## on the floor support.
.cpb_support <- function(obj) {
  ## [[ ]], not $: a 0.1.x object has no $support, and $ would partial-match its $support_binding
  s <- if (is.list(obj)) obj[["support"]] else NULL
  if (is.null(s) && is.list(obj) && is.list(obj[["intensity"]])) s <- obj[["intensity"]][["support"]]
  if (is.null(s)) "floor" else s
}
.cpb_fl <- function(support) identical(support, "floor")      # the C++ flag
## the largest count the support admits at ceiling nn = lambda/(1-alpha)
.cpb_top <- function(nn, support) if (.cpb_fl(support)) floor(nn + 1e-9) else ceiling(nn - 1e-9)

## internal SINGLE SOURCE for the CPB pmf: the normalized untruncated pmf from
## zero, computed in log space. Every CPB pmf consumer (.cpb_pmf1 here,
## .cpb_pmf_row in qoi.R, rcpb in hurdle.R) goes through this core, so the
## numerics cannot drift apart. kcap bounds the allocation.
## Floor support: the lgamma form summed over 0..min(floor(n), kcap), as before
## 0.2.0. King's support: the Katz ratio t_k/t_{k-1} = (lambda - (k-1)(1-alpha))
## / (alpha k), cumulated from k = 0, which never forms n and so stays exact as
## alpha approaches one; the vector stops at ceiling(n) or 40 standard
## deviations above the rate (lambda + 40 sqrt(lambda + 1) + 40), beyond which
## the omitted mass is below exp(-30). Where that end lies past kcap (a rate of
## order 1e5) the pmf is refused, NA, as the other families refuse at their cap,
## rather than renormalized over a cut support. The tolerance 1e-9 matches the
## C++ core.
.cpb_pmf_core <- function(lambda, alpha, support, kcap = 100000L) {
  if (.cpb_fl(support)) {
    nn <- lambda / (1 - alpha); K <- min(floor(nn + 1e-9), kcap); k <- 0:K
    lw <- lgamma(nn + 1) - lgamma(k + 1) - lgamma(nn - k + 1) +
          k * log(1 - alpha) + (nn - k) * log(alpha)
  } else {
    om <- 1 - alpha
    K <- min(ceiling(lambda / om - 1e-9), ceiling(lambda + 40 * sqrt(lambda + 1) + 40))
    if (!is.finite(K) || K > kcap) return(NA_real_)
    k <- seq_len(max(K, 0))
    lw <- c(0, cumsum(log((lambda - (k - 1) * om) / (alpha * k))))
  }
  pr <- exp(lw - max(lw))
  pr / sum(pr)
}

## zero-truncation of a pmf matrix: the zero column is removed and each row divided by 1 - P(Y = 0)
## (the predictive distribution of every zero-truncated fit and of every hurdle intensity). `q` is
## 1 - P(0) of each row, computed without subtraction by the caller (.gec_ztq), so that a table cut at
## `kmax` is not renormalized over the cut; without it, 1 - P(0) is the row's own, and below 1e-6 the
## sum of its positive probabilities (right only for a table that holds the whole support).
.zt_rows <- function(P, q = NULL) {
  if (is.null(q)) {
    q <- 1 - P[, 1]
    s <- which(is.finite(q) & q < 1e-6)
    if (length(s)) q[s] <- rowSums(P[s, -1L, drop = FALSE])
  }
  P[, 1] <- 0
  z <- which(!is.na(q) & q <= 0)                             # every positive probability underflows: no distribution
  P <- P / q
  if (length(z)) P[z, ] <- NA_real_
  P
}

## internal: pmf of the (possibly truncated) CPB for one lambda, over 0..kmax.
## Normalized over the FULL support then cut to kmax (rows may sum to < 1 when
## the ceiling exceeds kmax) -- calibration consumers rely on this semantics.
.cpb_pmf1 <- function(lambda, alpha, kmax, truncated = FALSE, support) {
  pr <- .cpb_pmf_core(lambda, alpha, support)
  if (anyNA(pr)) return(rep(NA_real_, kmax + 1))             # refused at the cap
  K  <- length(pr) - 1L
  if (truncated) {
    if (K < 1) { out <- numeric(kmax + 1); if (kmax >= 1) out[2L] <- 1; return(out) }   # floor support, ceiling below 1: the point mass at 1
    pr[1] <- 0; pr <- pr / sum(pr)
  }
  out <- numeric(kmax + 1); m <- min(K + 1, kmax + 1); out[seq_len(m)] <- pr[seq_len(m)]
  out
}

## Exact moments of the (possibly zero-truncated) CPB at rate lambda from its
## normalized pmf. The CPB is a binomial with non-integer N = lambda/(1-alpha)
## renormalized over its support, so its mean equals lambda and its variance
## alpha*lambda only when N is an integer (otherwise, on King's support the mean is
## above lambda, on the floor support below it); the fitted mean, the
## residuals, the first differences, and the dispersion profile all use the
## exact values.
.cpb_moments <- function(lambda, alpha, truncated = FALSE, support) {
  out <- vapply(lambda, function(l) {
    pr <- .cpb_pmf_core(l, alpha, support); k <- seq_along(pr) - 1
    if (anyNA(pr)) return(c(NA_real_, NA_real_))              # refused at the cap
    if (truncated) { if (length(pr) < 2L) return(c(1, 0)); pr[1] <- 0; pr <- pr / sum(pr) }   # ceiling below 1: the point mass at 1
    m <- sum(k * pr); c(m, max(sum(k * k * pr) - m * m, 0))
  }, numeric(2))
  list(mean = out[1, ], var = out[2, ])
}
.cpb_mean <- function(lambda, alpha, truncated = FALSE, support) .cpb_moments(lambda, alpha, truncated, support)$mean
## conditional mean E(Y | Y >= 1) at rate lambda
.cpb_ztmean <- function(lambda, alpha, support) .cpb_mean(lambda, alpha, TRUE, support)

## the CPB rate of a fit: stored as $rate; older objects carry it in fitted.values
.cpb_rate <- function(fit) if (!is.null(fit$rate)) fit$rate else fit$fitted.values

## internal: observed y and an n x (kmax+1) predicted-pmf matrix for a fit
.pmf_and_y <- function(fit, kmax) {
  sup <- .cpb_support(fit)
  if (inherits(fit, "hurdle_cpb")) {
    alpha <- fit$intensity$alpha
    P <- t(mapply(function(pi, li) {
      row <- pi * .cpb_pmf1(li, alpha, kmax, truncated = TRUE, support = sup)
      row[1] <- 1 - pi
      row
    }, fit$p_full, fit$lambda_full))
    y <- fit$y
  } else if (inherits(fit, "zi_cpb")) {
    alpha <- fit$alpha
    P <- t(mapply(function(pi, li) {
      cpb0 <- .cpb_pmf1(li, alpha, kmax, truncated = FALSE, support = sup)
      row <- (1 - pi) * cpb0
      row[1] <- pi + (1 - pi) * cpb0[1]
      row
    }, .zi_pi0(fit$pi_full), fit$lambda_full))
    y <- fit$y
  } else if (inherits(fit, "hurdle_gec")) {
    U <- .zt_rows(.gec_pmf_k(fit$lambda_full, fit$delta, kmax, fit$max.support),
                  .gec_ztq(fit$lambda_full, fit$delta, fit$max.support))
    P <- U * fit$p_full; P[, 1] <- 1 - fit$p_full
    y <- fit$y
  } else if (inherits(fit, "zi_gec")) {
    U <- .gec_pmf_k(fit$lambda_full, fit$delta, kmax, fit$max.support)
    P <- U * (1 - fit$pi_full); P[, 1] <- fit$pi_full + (1 - fit$pi_full) * U[, 1]
    y <- fit$y
  } else if (inherits(fit, "cpb")) {
    y <- fit$Y                                   # the stored rate carries the offset
    P <- t(vapply(.cpb_rate(fit), .cpb_pmf1, numeric(kmax + 1),
                  alpha = fit$alpha, kmax = kmax, truncated = isTRUE(fit$truncated), support = sup))
  } else if (inherits(fit, "cpb_fe")) {
    y <- fit$Y                                   # the rate already carries the fixed effects
    P <- t(vapply(.cpb_rate(fit), .cpb_pmf1, numeric(kmax + 1),
                  alpha = fit$alpha, kmax = kmax, truncated = isTRUE(fit$truncated), support = sup))
  } else if (inherits(fit, "gec_fe")) {
    y <- fit$Y                                   # rate already carries the fixed effects
    P <- .gec_pmf_k(fit$rate, fit$delta, kmax, fit$max.support)
  } else if (inherits(fit, "gec")) {
    y <- fit$Y                                   # the linear predictor carries the offset
    P <- .gec_pmf_k(as.numeric(exp(fit$linear.predictors)), fit$delta, kmax, fit$max.support)
    if (isTRUE(fit$truncated)) P <- .zt_rows(P, .gec_ztq(as.numeric(exp(fit$linear.predictors)), fit$delta, fit$max.support))
  } else if (inherits(fit, "hurdle_count")) {
    fam <- .count_fam(fit$family)
    P <- t(mapply(function(pi, li) {
      zt <- .zt_vec(fam, li, fit$theta, kmax)
      row <- pi * zt; row[1] <- 1 - pi; row
    }, fit$p_full, fit$lambda_full))
    y <- fit$y
  } else if (inherits(fit, "zi_count")) {
    fam <- .count_fam(fit$family)
    P <- t(mapply(function(pi, li) {
      f0 <- fam$pvec(li, fit$theta, kmax)
      row <- (1 - pi) * f0; row[1] <- pi + (1 - pi) * f0[1]; row
    }, fit$pi_full, fit$lambda_full))
    y <- fit$y
  } else if (inherits(fit, "count_reg")) {
    fam <- .count_fam(fit$family); y <- fit$Y
    P <- t(vapply(fit$mu, function(mu) {
      v <- fam$pvec(mu, fit$theta, kmax)
      if (isTRUE(fit$truncated)) v <- .zt_vec(fam, mu, fit$theta, kmax)      # full support
      v
    }, numeric(kmax + 1)))
  } else {
    stop("Unsupported model class: ", paste(class(fit), collapse = "/"))
  }
  list(y = as.integer(y), P = P)
}

.obs_counts <- function(fit)
  if (inherits(fit, c("hurdle_cpb", "zi_cpb", "hurdle_gec", "zi_gec", "hurdle_count", "zi_count"))) fit$y else fit$Y

## internal: linear predictor for a dummy-coded binary equation that tolerates
## factor levels unseen in training (e.g. fixed-effect units present only in a
## held-out fold), scoring them at the average estimated effect of that factor's
## levels (reference level included at zero). This is the rule of versions before
## 0.2.0, kept for CPB fits on the floor support; every other fit scores such a
## level at the identified units' reference (.ud_dummy_eta()), which leaves out
## the units whose dummies sit at a limit.
.binary_eta_newdata <- function(terms_obj, xlev, coefs, newdata, contrasts = NULL) {
  coefs[is.na(coefs)] <- 0
  extra <- rep(0, nrow(newdata))
  for (fv in names(xlev)) {
    v <- if (grepl("^factor\\(.*\\)$", fv)) sub("^factor\\((.*)\\)$", "\\1", fv) else fv
    if (!v %in% names(newdata)) next
    vals <- as.character(newdata[[v]])
    seen <- vals %in% xlev[[fv]]
    if (all(seen)) next
    dcoef <- coefs[startsWith(names(coefs), fv)]
    extra[!seen] <- extra[!seen] + (if (length(dcoef)) mean(c(0, unname(dcoef))) else 0)
    vals[!seen] <- xlev[[fv]][1L]                    # reference level for the design
    newdata[[v]] <- vals
  }
  MM <- .ud_newdata_matrix(terms_obj, newdata, xlev, contrasts, names(coefs))
  as.numeric(MM %*% coefs) + extra
}

## internal: observed y and an n x (kmax+1) predicted-pmf matrix for a fit evaluated
## on NEW data (held-out scoring). The dispersion (alpha / theta / delta) is taken
## from the fit; the per-observation rate lambda and, for two-part models, the
## participation/inflation probability, are recomputed from the fitted coefficients
## applied to newdata's design matrices. A fixed-effects unit unseen in training,
## or a level of any factor the training rows lack, enters at the reference unit:
## the effect, or the dummies' average, of the units the data identify (on the
## floor support, the hurdle's and mixture's binary equations keep the mean dummy
## of versions before 0.2.0). The hurdles' and mixtures' units at a limit (no
## positive count, or no zero) are scored at that limit. The rows' offset is
## `offset` when given, and otherwise a fit made with an offset reads it from the
## same column of newdata (.ud_newdata_offset).
.pmf_and_y_newdata <- function(fit, newdata, kmax, offset = NULL) {
  sup <- .cpb_support(fit)
  off <- function(obj) .ud_newdata_offset(obj, newdata, offset)
  cpbmat <- function(lam, alpha, trunc)
    t(vapply(lam, .cpb_pmf1, numeric(kmax + 1), alpha = alpha, kmax = kmax, truncated = trunc, support = sup))
  yof <- function(tf) as.integer(stats::model.response(stats::model.frame(tf, newdata)))

  if (inherits(fit, "cpb")) {
    Tm <- stats::delete.response(fit$terms)
    X  <- .ud_newdata_matrix(Tm, newdata, fit$levels, fit$contrasts, names(fit$coefficients))
    P  <- cpbmat(as.numeric(exp(off(fit) + X %*% fit$coefficients)), fit$alpha, isTRUE(fit$truncated))
    y  <- yof(fit$terms)
  } else if (inherits(fit, "cpb_fe")) {
    X  <- .ud_newdata_matrix(stats::terms(fit$formula), newdata, fit$levels, fit$contrasts, names(fit$coefficients))
    fe <- fit$fe[as.character(newdata[[fit$fe_var]])]; fe[is.na(fe)] <- .fe_ref(fit)
    P  <- cpbmat(as.numeric(exp(fe + off(fit) + X %*% fit$coefficients)), fit$alpha, isTRUE(fit$truncated))
    y  <- yof(fit$formula)
  } else if (inherits(fit, "hurdle_cpb")) {
    pg   <- fit$participation
    ## a unit unseen in training: the identified units' reference (floor support: the mean dummy, as before 0.2.0)
    peta <- if (.cpb_fl(sup) || !.ud_has_unseen(pg$xlevels, newdata, fit$part_fe, TRUE))
              .binary_eta_newdata(stats::delete.response(stats::terms(pg)), pg$xlevels,
                                  stats::coef(pg), newdata, contrasts = pg$contrasts)
            else .ud_dummy_eta(stats::delete.response(stats::terms(pg)), pg$xlevels, stats::coef(pg), newdata,
                               pg$contrasts, fit$part_xref, fit$part_fe, TRUE)
    p    <- .part_at_limit(as.numeric(stats::family(pg)$linkinv(peta)), fit, newdata)
    b    <- fit$int_beta
    Xb   <- .ud_newdata_matrix(stats::terms(fit$formula), newdata, fit$intensity$levels, fit$intensity$contrasts, names(b)) %*% b
    Xb   <- Xb + off(fit$intensity)
    lam  <- if (is.null(fit$fe)) as.numeric(exp(Xb))
            else { fe <- fit$intensity$fe[as.character(newdata[[fit$fe]])]; fe[is.na(fe)] <- .fe_ref(fit$intensity)
                   as.numeric(exp(fe + Xb)) }
    a <- fit$intensity$alpha
    P <- t(mapply(function(pi, li) { row <- pi * .cpb_pmf1(li, a, kmax, truncated = TRUE, support = sup); row[1] <- 1 - pi; row },
                  p, lam))
    y <- as.integer(stats::model.response(stats::model.frame(fit$formula, newdata)))
  } else if (inherits(fit, "zi_cpb")) {
    b  <- fit$coefficients
    Xb <- .ud_newdata_matrix(fit$int_terms, newdata, fit$int_xlev, fit$int_contrasts, names(b)) %*% b
    lam <- if (is.null(fit$fe)) as.numeric(exp(off(fit) + Xb))
           else { fe <- fit$fe_hat[as.character(newdata[[fit$fe]])]; fe[is.na(fe)] <- fit$int_fe_ref
                  as.numeric(exp(fe + Xb)) }
    pit <- if (.cpb_fl(sup)) as.numeric(stats::plogis(.binary_eta_newdata(fit$zero_terms, fit$zero_xlev,
                                                        fit$zero_coef, newdata, contrasts = fit$zero_contrasts)))
           else .zero_at_limit(as.numeric(stats::plogis(.zi_cpb_newdata_zero(fit, newdata, TRUE)$eta)), fit, newdata)
    a <- fit$alpha
    P <- t(mapply(function(pi, li) { c0 <- .cpb_pmf1(li, a, kmax, truncated = FALSE, support = sup)
                                     row <- (1 - pi) * c0; row[1] <- pi + (1 - pi) * c0[1]; row }, pit, lam))
    at0 <- .count_at_limit(fit, newdata)                 # a unit left out for having no positive count: P(0) = 1
    if (any(at0)) P[at0, ] <- rep(c(1, numeric(kmax)), each = sum(at0))
    y <- as.integer(stats::model.response(stats::model.frame(fit$formula, newdata)))
  } else if (inherits(fit, "count_reg")) {
    fam <- .count_fam(fit$family)
    lam <- if (!.ud_has_unseen(fit$levels, newdata, fit$fe, TRUE)) {
             X <- .ud_newdata_matrix(fit$terms, newdata, fit$levels, fit$contrasts, names(fit$coefficients))
             as.numeric(exp(off(fit) + X %*% fit$coefficients))
           } else as.numeric(exp(.count_reg_eta(fit, newdata, offset, all_factors = TRUE)))
    P   <- t(vapply(lam, function(mu) { v <- fam$pvec(mu, fit$theta, kmax)
                                        if (isTRUE(fit$truncated)) v <- .zt_vec(fam, mu, fit$theta, kmax); v },
                    numeric(kmax + 1)))
    y <- yof(fit$terms)
  } else if (inherits(fit, "hurdle_count")) {
    fam  <- .count_fam(fit$family)
    p    <- .part_at_limit(.ud_part_prob(fit, newdata, TRUE), fit, newdata)
    ## natural parameter; a unit the intensity never saw (one with no positive count, say) at its reference unit
    lam  <- exp(as.numeric(.count_reg_eta(fit$intensity, newdata, offset, xref = fit$int_xref, all_factors = TRUE)))
    P <- t(mapply(function(pi, li) { zt <- .zt_vec(fam, li, fit$theta, kmax)
                                     row <- pi * zt; row[1] <- 1 - pi; row }, p, lam))
    y <- as.integer(stats::model.response(stats::model.frame(fit$formula, newdata)))
  } else if (inherits(fit, "zi_count")) {
    fam <- .count_fam(fit$family); linkinv <- stats::make.link(fit$link)$linkinv
    ez  <- .zi_count_etas(fit, newdata, offset, all_factors = TRUE)
    lam <- as.numeric(exp(ez$count))
    pit <- .zero_at_limit(as.numeric(linkinv(ez$zero)), fit, newdata)
    P <- t(mapply(function(pi, li) { f0 <- fam$pvec(li, fit$theta, kmax)
                                     row <- (1 - pi) * f0; row[1] <- pi + (1 - pi) * f0[1]; row }, pit, lam))
    at0 <- .count_at_limit(fit, newdata)                 # a count-equation unit with no positive count: P(0) = 1
    if (any(at0)) P[at0, ] <- rep(c(1, numeric(kmax)), each = sum(at0))
    y <- as.integer(stats::model.response(stats::model.frame(fit$formula, newdata)))
  } else if (inherits(fit, "gec_fe")) {                  # check before "gec": gec_fe inherits gec
    Tm  <- stats::delete.response(stats::terms(fit$formula))
    X   <- .ud_newdata_matrix(Tm, newdata, fit$levels, fit$contrasts, names(fit$coefficients))
    fe  <- fit$fe[as.character(newdata[[fit$fe_var]])]; fe[is.na(fe)] <- .fe_ref(fit)
    P   <- .gec_pmf_k(as.numeric(exp(fe + off(fit) + X %*% fit$coefficients)), fit$delta, kmax, fit$max.support)
    y   <- yof(fit$formula)
  } else if (inherits(fit, "gec")) {
    X   <- .ud_newdata_matrix(fit$terms, newdata, fit$levels, fit$contrasts, names(fit$coefficients))
    lam <- as.numeric(exp(off(fit) + X %*% fit$coefficients))
    P   <- .gec_pmf_k(lam, fit$delta, kmax, fit$max.support)
    if (isTRUE(fit$truncated)) P <- .zt_rows(P, .gec_ztq(lam, fit$delta, fit$max.support))
    y   <- yof(fit$terms)
  } else if (inherits(fit, "hurdle_gec")) {
    p    <- .part_at_limit(.ud_part_prob(fit, newdata, TRUE), fit, newdata)
    lam  <- if (!.ud_has_unseen(fit$intensity$levels, newdata, NULL, TRUE)) {
              Xall <- .ud_newdata_matrix(stats::terms(fit$formula), newdata, fit$intensity$levels, fit$intensity$contrasts)
              as.numeric(exp(off(fit$intensity) + Xall[, names(fit$int_beta), drop = FALSE] %*% fit$int_beta))
            } else as.numeric(exp(off(fit$intensity) +
                                  .ud_dummy_eta(stats::terms(fit$formula), fit$intensity$levels, fit$int_beta, newdata,
                                                fit$intensity$contrasts, fit$int_xref, NULL, TRUE)))
    U <- .zt_rows(.gec_pmf_k(lam, fit$delta, kmax, fit$max.support), .gec_ztq(lam, fit$delta, fit$max.support))
    P <- U * p; P[, 1] <- 1 - p
    y <- as.integer(stats::model.response(stats::model.frame(fit$formula, newdata)))
  } else if (inherits(fit, "zi_gec")) {
    Ti  <- stats::delete.response(fit$int_terms)
    lam <- if (!.ud_has_unseen(fit$int_xlev, newdata, NULL, TRUE)) {
             Xn <- .ud_newdata_matrix(Ti, newdata, fit$int_xlev, fit$int_contrasts, names(fit$coefficients))
             as.numeric(exp(off(fit) + Xn[, names(fit$coefficients), drop = FALSE] %*% fit$coefficients))
           } else as.numeric(exp(off(fit) + .ud_dummy_eta(Ti, fit$int_xlev, fit$coefficients, newdata, fit$int_contrasts,
                                                          fit$xref, NULL, TRUE)))
    pit <- .zero_at_limit(as.numeric(stats::plogis(.zi_gec_zero_eta(fit, newdata, TRUE))), fit, newdata)
    U <- .gec_pmf_k(lam, fit$delta, kmax, fit$max.support)
    P <- U * (1 - pit); P[, 1] <- pit + (1 - pit) * U[, 1]
    y <- as.integer(stats::model.response(stats::model.frame(fit$formula, newdata)))
  } else {
    stop("Held-out scoring not supported for model class: ", paste(class(fit), collapse = "/"))
  }
  list(y = as.integer(y), P = P)
}

## row-wise distribution function of a pmf matrix
.row_cdf <- function(P) if (ncol(P) == 1L) P else t(apply(P, 1, cumsum))

## internal SINGLE SOURCE for the per-observation scores: the log score and the
## ranked probability score, sum over k >= 0 of (F(k) - 1{y <= k})^2.
## `pmf` is a function of the highest count K that returns list(y, P), P the
## n x (K + 1) predicted-pmf matrix, each row normalized over its FULL support
## and cut at K (the semantics of .pmf_and_y() and of every family's pvec).
## `K` is where the sum starts out: the largest observed count, raised to the
## largest scored count.
## full = TRUE sums over the whole support. Beyond the largest scored count the
## indicator is one, so the terms left are (1 - F(k))^2: K is doubled and those
## terms added until no row has more than `tol` of its probability beyond K.
## The sum left out for a row is then below tol times the row's expected excess
## over K. A CPB row ends at its ceiling, where the sum is exact. `cells` caps
## the pmf matrix (rows times columns); a sum stopped there is reported in
## `left`, the largest probability any row still has beyond K. A row whose
## probabilities do not sum to one within `tol` (a family's own truncation of
## its normalizing sum) stops the doubling once K no longer lowers the
## shortfall.
## full = FALSE cuts the sum at K, the rule of versions before 0.3.0.
.ud_scores <- function(pmf, K, full = TRUE, tol = 1e-9, cells = 2e7, keep = FALSE) {
  K <- as.integer(K)
  pu <- pmf(K)
  if (max(pu$y) > K) { K <- as.integer(max(pu$y)); pu <- pmf(K) }
  y <- pu$y; P <- pu$P; n <- length(y)
  ls_i <- -log(pmax(P[cbind(seq_len(n), y + 1L)], 1e-12))
  cdf <- .row_cdf(P)
  ind <- outer(y, 0:K, function(a, b) as.numeric(a <= b))
  rps_i <- rowSums((cdf - ind)^2)
  left <- 0
  if (full) {
    d <- pmax(1 - cdf[, K + 1L], 0)
    while (isTRUE(max(d, na.rm = TRUE) > tol)) {
      K2 <- min(2L * K + 8L, as.integer(cells %/% n) - 1L)
      if (K2 <= K) { left <- max(d, na.rm = TRUE); break }
      P2 <- pmf(K2)$P; if (keep) P <- P2
      c2 <- .row_cdf(P2)[, (K + 2L):(K2 + 1L), drop = FALSE]
      rps_i <- rps_i + rowSums(pmax(1 - c2, 0)^2)
      d2 <- pmax(1 - c2[, ncol(c2)], 0)
      stalled <- isTRUE(max(d2, na.rm = TRUE) > 0.999 * max(d, na.rm = TRUE))
      K <- K2; d <- d2
      if (stalled) break
    }
  }
  list(y = y, logscore_i = ls_i, rps_i = rps_i, p0 = P[, 1L], K = K, left = left, P = if (keep) P,
       short = if (full) suppressWarnings(max(d, na.rm = TRUE)) else 0)
}
.ud_scores_warn <- function(s)
  if (s$left > 0)
    warning(sprintf(paste0("The ranked probability score is summed to the count %d; a predicted distribution has ",
                           "probability %.2g beyond it. Pass 'kmax' to set where the sum stops."), s$K, s$left),
            call. = FALSE)

#' Proper scoring rules for a fitted count model
#'
#' Computes the mean logarithmic score and the ranked probability score (RPS) of
#' a fitted model's predicted distribution against observed counts. Lower is
#' better for both, and both are proper, so they are the natural way to compare
#' the calibration of competing count models.
#'
#' The RPS of an observation is the sum over the counts k = 0, 1, ... of
#' (F(k) - 1(y <= k))^2, with F the predicted distribution function. Summed over
#' the whole support, as it is by default, it is the continuous ranked
#' probability score of a count forecast (Gneiting and Raftery 2007). Versions
#' before 0.3.0 stopped the sum at the largest observed count, which left out
#' the forecast's probability beyond it and so favoured a model with a heavy
#' upper tail by a small amount; `kmax` set to the largest count gives that
#' sum. The log score does not depend on `kmax`.
#'
#' By default the scores are computed **in sample** (against the data the model
#' was fit to, as means weighted by its frequency weights). Supply `newdata` to
#' score a fitted model on **held-out**
#' observations, or use [cv_score()] for a cross-validated score; an in-sample
#' log score equals `-logLik/n` and does not penalize model complexity, so
#' models of different size are better compared on the held-out or
#' cross-validated score.
#'
#' @param fit A fitted `underdisp` count model (`cpb`, `cpb_fe`, `hurdle_cpb`,
#'   `zi_cpb`, `count_reg`, `hurdle_count`, `zi_count`, `gec`, `gec_fe`,
#'   `hurdle_gec`, or `zi_gec`).
#' @param newdata Optional data frame of held-out observations (including the
#'   response). When supplied, the fitted model's predicted distribution is
#'   evaluated on these rows. A row with a missing value in a variable of the
#'   model (either equation's, a fixed-effects column, the offset or the
#'   weights) is not scored, and a message gives their number. A fixed-effects unit the fit has not seen, or a
#'   level of any factor its training rows lack (a held-out block's own units
#'   or years), enters at the reference unit: the effect, or the dummies'
#'   average, of the units the data identify, the reference that
#'   [first_difference()] uses (on the floor support, the participation and
#'   zero equations of [hurdle_cpb()] and [zi_cpb()] enter such a unit at the
#'   mean of all their unit dummies). A unit the hurdles or mixtures hold at a limit is
#'   scored at that limit: a positive count of a unit with no positive count in
#'   the fitted data, and a hurdle's zero of a unit whose every count was
#'   positive, are impossible (see [compare_models()], Degrees of freedom). A
#'   fit made with an offset reads the rows' offset
#'   from its own offset column in `newdata`, or from `offset`.
#' @param kmax Highest count in the RPS's sum. The default, `NULL`, sums over
#'   the whole support: the sum runs until no predicted distribution has more
#'   than 1e-9 of its probability left, and to the ceiling of a CPB. A number
#'   stops the sum there (raised to the largest scored count if that is
#'   higher). A warning reports a sum that had to stop early because the
#'   distributions' tails were too long to tabulate. Predicted probabilities
#'   are floored at 1e-12 in the log score, so an observation outside a
#'   hard-ceiling model's support contributes 27.6 to it.
#' @param weights Frequency weights for the rows of `newdata`: a column name of
#'   `newdata` or a numeric vector with one value per row. The held-out scores
#'   are then weighted means, as the in-sample scores of a weighted fit are.
#' @param offset Optional offset (log scale) for the rows of `newdata`: a column
#'   name of `newdata` or a numeric vector with one value per row. A fit whose
#'   offset was given as a vector needs it here; one given as a column name
#'   reads that column of `newdata` by default.
#' @param scores Further scores to report after the log score and the RPS, any
#'   of `"ign"`, `"crps"`, `"dss"`, `"brier"` and `"interval"`, or `"all"`; see
#'   Further scores. The default, `NULL`, reports none.
#' @param event An event of the count for the Brier score: `"zero"` (a count
#'   of zero), `">= k"` or `"> k"` for a whole number k, as in `">= 3"`. Choose
#'   it before looking at the scores.
#' @param level Coverage of the central prediction interval for the interval
#'   score (default 0.9).
#' @param detail `TRUE` returns the forecast table instead of the mean scores:
#'   an object of class `"ud_forecast"` with one row per scored count (`rows`:
#'   the count, its scores, the mean and variance of its predicted
#'   distribution, the distribution function below and at the count, and the
#'   probability of the count), the predicted probabilities of the counts 0 to
#'   `K` (`P`), the mean scores (`means`, with the mean predictive standard
#'   deviation `sd` as a measure of sharpness), and the number of counts
#'   outside the model's support (`n_outside`).
#' @section Further scores:
#' For a count y with predicted distribution function F, mean m and variance v:
#' \describe{
#'   \item{`ign`}{The ignorance score, the log score in bits (divided by
#'     log 2).}
#'   \item{`crps`}{The continuous ranked probability score, which for a count
#'     is the RPS over the whole support; the same number as `rps`.}
#'   \item{`dss`}{The Dawid-Sebastiani score, (y - m)^2 / v + log v, which uses
#'     the forecast's mean and variance only. A predicted distribution with
#'     all its probability on one count has no finite score; such rows are
#'     left out of the mean and counted in the attribute `n_degenerate`, and
#'     those among them whose count was another one in `n_degenerate_missed`.
#'     The score does not penalize such a miss, which the log score does, so
#'     compare two models' means of this score only when neither has one.}
#'   \item{`brier`}{The Brier score of `event`, the squared difference between
#'     the event's predicted probability and whether it occurred.}
#'   \item{`interval`}{The interval score of the central `level` interval
#'     \[l, u\], with l and u the lower and upper `(1 - level) / 2` quantiles
#'     (the smallest counts whose distribution function reaches them):
#'     (u - l), plus `2 / (1 - level)` times the distance by which the count
#'     falls outside the interval. It is followed by `coverage`, the share of
#'     counts inside their intervals, and `coverage_claimed`, the mean
#'     probability the forecasts give their own intervals. A central interval
#'     of a count covers at least `level` by construction, so the achieved
#'     coverage is to be set against the claimed one, not against `level`.}
#' }
#' All are negatively oriented (lower is better) and proper. The further
#' scores are for fits on King's support, and are computed from the predicted
#' distributions over the whole support, so they are not given with `kmax`.
#' @return A named numeric vector `c(logscore, rps)`, followed by the scores
#'   asked for in `scores`; with `detail = TRUE`, the forecast table.
#' @references Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring
#'   rules, prediction, and estimation. *Journal of the American Statistical
#'   Association* 102(477), 359-378.
#'
#'   Dawid, A. P. and Sebastiani, P. (1999). Coherent dispersion criteria for
#'   optimal experimental design. *The Annals of Statistics* 27(1), 65-81.
#'
#'   Czado, C., Gneiting, T. and Held, L. (2009). Predictive model assessment
#'   for count data. *Biometrics* 65(4), 1254-1261.
#' @seealso [cv_score()]
#' @examples
#' set.seed(1)
#' y <- rcpb(400, lambda = 3, alpha = 0.5)
#' fit <- cpb(y ~ 1, data = data.frame(y = y), truncated = FALSE, se = "none")
#' score(fit)
#' @export
score <- function(fit, newdata = NULL, kmax = NULL, weights = NULL, offset = NULL, scores = NULL, event = NULL,
                  level = 0.9, detail = FALSE) {
  if (!is.null(weights) && is.null(newdata))
    stop("'weights' weights the rows of 'newdata'; in sample, the fit's own frequency weights apply.")
  if (!is.null(offset) && is.null(newdata))
    stop("'offset' gives the offset of the rows of 'newdata'; in sample, the fit's own offset applies.")
  if (!is.null(newdata) && !nrow(newdata)) stop("'newdata' has no rows.", call. = FALSE)
  red <- NULL
  if (!is.null(newdata)) {                                    # rows with a missing model variable are not scored
    red <- .ud_newdata_reduce(fit, newdata, weights, offset)
    if (red$n_incomplete) {
      if (!nrow(red$newdata)) stop("Every row of 'newdata' has a missing value in a variable of the model.", call. = FALSE)
      .ud_incomplete_note(red$n_incomplete)
      n_new <- nrow(newdata); newdata <- red$newdata; weights <- red$weights; offset <- red$offset
    }
  }
  full <- is.null(kmax)
  if (!full) .ud_check_whole(kmax, "kmax", lower = 0)
  extra <- .fc_check(scores, event, level, full)
  if (!is.null(event) && !isTRUE(detail) && !"brier" %in% extra)
    stop("'event' is for the Brier score (scores = \"brier\") or the forecast table (detail = TRUE); neither is asked for.", call. = FALSE)
  more <- length(extra) > 0L || !is.null(event) || isTRUE(detail)       # anything beyond the two scores of old
  if (more) .fc_no_floor(fit, "score() with 'scores', 'event' or 'detail'")
  if (isTRUE(detail) && !full)
    stop("'detail' returns the predicted distributions over the whole support; leave 'kmax' at NULL for it.", call. = FALSE)
  ## the sum starts at the largest observed count (held-out counts above it raise it)
  s <- .ud_scores(function(K) if (is.null(newdata)) .pmf_and_y(fit, K) else .pmf_and_y_newdata(fit, newdata, K, offset),
                  if (full) max(.obs_counts(fit)) else kmax, full, keep = more)
  .ud_scores_warn(s)
  y <- s$y
  ## frequency-weighted means: in sample by the fit's own weights, as the
  ## likelihood is; held out by the weights given for the rows of newdata
  w <- if (is.null(newdata)) .ud_fit_w(fit, length(y)) else .ud_weights(weights, newdata, seq_len(nrow(newdata)))
  if (!is.null(w) && length(w) != length(y))
    stop("'weights' must have one value per scored row of 'newdata' (", length(y), ").")
  if (is.null(w)) w <- rep(1, length(y))
  base <- c(logscore = sum(w * s$logscore_i) / sum(w), rps = sum(w * s$rps_i) / sum(w))
  if (!more) return(base)
  id <- if (is.null(newdata)) NULL else rownames(newdata)
  fc <- .fc_make(s, w, if (length(id) == length(y)) id else NULL, extra, event, level, heldout = !is.null(newdata))
  fc$means[c("logscore", "rps")] <- base              # the two means as score() gives them
  if (anyNA(base)) fc$means[] <- NA_real_             # a row without a predicted distribution: no mean, as for the two
  fc$n_train <- tryCatch(as.numeric(stats::nobs(fit)), error = function(e) length(.obs_counts(fit)))
  if (!is.null(red) && red$n_incomplete) { fc$kept <- red$kept; fc$n_newdata <- n_new; fc$n_incomplete <- red$n_incomplete }
  if (isTRUE(detail)) return(fc)
  out <- c(base, .fc_report(fc, extra))
  if (fc$n_degenerate && "dss" %in% extra) {
    attr(out, "n_degenerate") <- fc$n_degenerate; attr(out, "n_degenerate_missed") <- fc$n_degenerate_missed
  }
  out
}

#' Cross-validated proper scores for a count model
#'
#' K-fold cross-validated log score and RPS: the data are split into `k` folds,
#' the model is refit on each training set via `fitfun`, and its predicted
#' distribution is scored on the held-out fold. Because the score is out of
#' sample it penalizes over-parameterization, so it is the appropriate
#' criterion for comparing models that differ in the number of parameters (for
#' example a hurdle with per-unit participation fixed effects against a
#' zero-inflated model). Per-observation held-out scores are returned so two
#' models fit on the *same* folds can be compared with a paired, cluster-robust
#' test. A held-out row with a missing value in a variable of the model is not
#' scored; the result counts such rows (`n_incomplete`) and a warning gives
#' their number, since two models with different variables are then scored on
#' different rows. Each fold is scored as [score()] scores `newdata`: a unit, or a level
#' of any factor, that the training folds lack enters at the reference unit,
#' and a unit a two-part fit holds at a limit is scored at that limit.
#'
#' @param fitfun A function of one argument (a training data frame) returning a
#'   fitted `underdisp` model, e.g.
#'   `function(d) hurdle_cpb(y ~ x, d, participation = ~ z, fe = "unit", se = "none")`.
#' @param data The full data frame.
#' @param k Number of folds (default 5).
#' @param kmax Highest count in the RPS's sum, as in [score()]: `NULL` (the
#'   default) sums over the whole support, and a number stops the sum there.
#' @param folds Optional integer vector of length `nrow(data)` giving a fixed
#'   fold assignment (so two models can be scored on identical folds). If `NULL`,
#'   folds are drawn at random.
#' @param cores Worker processes for the fold refits (default 1); see [cpb()].
#' @param weights Optional frequency weights for the held-out scores: a column
#'   name of `data` or a numeric vector with one value per row. The mean scores
#'   are then weighted means, so a row of weight w counts as w held-out
#'   observations (the folds assign whole rows). The fold fits see the weights
#'   only through `fitfun`, so pass them there as well.
#' @param offset Optional offset (log scale) of the held-out rows: a column name
#'   of `data` or a numeric vector with one value per row, split with the folds.
#'   It is needed when `fitfun` gives its fit the offset as a vector. The fold
#'   fits see the offset only through `fitfun`.
#' @param scores,event,level Further scores of the held-out rows, as in
#'   [score()].
#' @param keep_prob Whether the result keeps the table of held-out predicted
#'   probabilities. The default, `NULL`, keeps it up to five million cells
#'   (rows times counts) and says so when it does not; `TRUE` and `FALSE`
#'   decide it.
#' @param design Which rows train each fit and which it is scored on; see
#'   Validation designs. `folds`, when given, takes precedence.
#' @param unit,time Names of the columns of `data` that hold the unit and
#'   the period: `unit` for `design = "unit"`, `time` for `"period"` and
#'   `"rolling"`. With `unit` given, any design also records which scored rows
#'   are of units that have no training row.
#' @param horizon For `design = "rolling"`: how many periods after the origin
#'   the scored period lies (default 1).
#' @param initial For `design = "rolling"`: the position of the first origin,
#'   the number of periods up to and including it (default: half of the
#'   periods, rounded up). The first training set holds these periods, or
#'   the last `window` of them.
#' @param step For `design = "rolling"`: how many periods the origin advances
#'   between fits (default 1).
#' @param window For `design = "rolling"`: train on the last `window` periods
#'   up to the origin (a sliding window); `NULL`, the default, trains on all
#'   periods up to the origin (an expanding window).
#' @section Validation designs:
#' \describe{
#'   \item{`"random"`}{K-fold over rows, the default. On a panel a row's
#'     training set then holds later rows of its own unit, so the score is
#'     not that of a forecast.}
#'   \item{`"unit"`}{Whole units are held out, in `k` groups drawn at random:
#'     the score of predicting a unit that was not observed. A fixed-effects
#'     fit has no effect for such a unit and scores it at the reference unit
#'     (see [score()]); [mundlak()] is the alternative that carries the unit's
#'     covariate means to new units.}
#'   \item{`"period"`}{Whole periods are held out, in `k` contiguous blocks.
#'     Each block is predicted from the periods before and after it, which
#'     measures filling in periods, not forecasting them.}
#'   \item{`"rolling"`}{Rolling origin: each fit is trained on the periods up
#'     to an origin and scored on the period `horizon` periods after it; the
#'     origin then advances by `step`. No scored row is in its own training
#'     set or earlier than it, which is the design of a forecast. Periods are
#'     counted in the order of the distinct values of `time`, which must be a
#'     number, a date, or a factor whose levels are in the periods' order
#'     (text is refused: it sorts "10" before "2"). A period is scored only if
#'     it lies `horizon` periods after an origin: the periods before the first
#'     such one are not scored, nor, with `step` above one, those between and
#'     after. `k` is not used.}
#' }
#' The result's `new_unit` and `new_level` mark the scored rows whose unit, or
#' whose value of a categorical variable of the model (a year dummy under
#' `"rolling"`), is absent from the rows the fit was estimated on (the
#' training rows without missing values in the model's variables). A
#' categorical variable is a fixed-effects variable, a factor or character
#' column, or a variable a formula wraps in `factor()`; other codings
#' (`cut()`, `interaction()`) are not detected. Rows with a new level of a
#' dummy-coded variable are scored by the reference-unit rule of [score()],
#' and the print method gives the number of marked rows.
#' @return An object of class `"cv_score"`: a list with the mean held-out
#'   `logscore` and `rps`, the per-observation vectors `logscore_i`/`rps_i`, and
#'   the `folds` used (under `"rolling"`, the number of the origin that scores
#'   each row, with the origins' periods in `origin`). With the sum over the whole support (the default) and
#'   fits on King's support it also holds `forecast`, the forecast table of
#'   the held-out rows (class `"ud_forecast"`, see [score()]; `index` and `fold`
#'   give each row's position in `data` and its fold), and `scores`, the means
#'   of the further scores asked for.
#' @seealso [score()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- data.frame(y = rcpb(500, lambda = 3, alpha = 0.5))
#' cv <- cv_score(function(tr) cpb(y ~ 1, tr, truncated = FALSE, se = "none"), d, k = 5)
#' cv$logscore
#' }
#' @export
cv_score <- function(fitfun, data, k = 5, kmax = NULL, folds = NULL, cores = 1L, weights = NULL, offset = NULL,
                     scores = NULL, event = NULL, level = 0.9, keep_prob = NULL,
                     design = c("random", "unit", "period", "rolling"), unit = NULL, time = NULL, horizon = 1L,
                     initial = NULL, step = 1L, window = NULL) {
  n <- nrow(data); design <- match.arg(design)
  force(fitfun)                                    # a worker process must receive the function, not the promise of it
  wt <- .ud_weights(weights, data, seq_len(n))
  off_col <- is.character(offset) && length(offset) == 1L
  if (!is.null(offset) && !off_col && length(offset) != n)
    stop("'offset' must be a column name of 'data' or have one value per row.")
  if (!is.null(unit)) .cv_col(unit, data, "unit")
  if (!is.null(time)) .cv_col(time, data, "time")
  sp <- .cv_splits(design, data, k, folds, unit, time, horizon, initial, step, window)
  folds <- sp$folds
  full <- is.null(kmax)
  if (!full) .ud_check_whole(kmax, "kmax", lower = 0)
  extra <- .fc_check(scores, event, level, full)
  if (!is.null(event)) .fc_event(event)
  ls_i <- rps_i <- rep(NA_real_, n); y_i <- rep(NA_integer_, n)
  one <- function(j) {
    idx <- sp$splits[[j]]$test; kk <- sp$splits[[j]]$label
    train <- if (is.null(sp$splits[[j]]$train)) data[-idx, , drop = FALSE] else data[sp$splits[[j]]$train, , drop = FALSE]
    fit <- tryCatch(fitfun(train), error = function(e) conditionMessage(e))
    if (is.character(fit))
      return(list(idx = idx, msg = paste0(sp$what, " ", kk, " fit failed (", fit, "); its rows are dropped.")))
    off_k <- if (is.null(offset) || off_col) offset else offset[idx]
    ## held-out rows with a missing value in a variable of the model are not scored, as score() treats newdata
    red <- .ud_newdata_reduce(fit, data[idx, , drop = FALSE], NULL, off_k); n_inc <- red$n_incomplete
    if (n_inc) {
      if (!nrow(red$newdata))
        return(list(idx = idx, n_inc = n_inc, msg = paste0(sp$what, " ", kk, ": every held-out row has a missing value in a ",
                                                           "variable of the model; none is scored.")))
      idx <- idx[red$kept]; off_k <- red$offset
    }
    ## the predicted distributions are kept for the forecast table where the sum runs over the whole support and
    ## the fit is on King's support (a floor fit keeps the two scores of old and no table)
    tab <- full && !(inherits(fit, c("cpb", "cpb_fe", "hurdle_cpb", "zi_cpb")) && .cpb_fl(.cpb_support(fit)))
    s <- tryCatch(.ud_scores(function(K) .pmf_and_y_newdata(fit, data[idx, , drop = FALSE], K, off_k),
                             if (full) max(.obs_counts(fit)) else kmax, full, keep = tab),
                  error = function(e) conditionMessage(e))
    if (is.character(s))
      return(list(idx = idx, msg = paste0(sp$what, " ", kk, " scoring failed (", s, "); its rows are dropped.")))
    list(idx = idx, n_inc = n_inc, ls = s$logscore_i, rps = s$rps_i, K = s$K, left = s$left, y = s$y, P = s$P,
         new = tryCatch(.cv_new(fit, train, data[idx, , drop = FALSE], unit),
                        error = function(e) list(new_unit = rep(NA, length(idx)), new_level = rep(NA, length(idx)),
                                                 n_train = nrow(train), failed = conditionMessage(e))))
  }
  left <- list(K = 0L, left = 0); parts <- list(); new_unit <- new_level <- rep(NA, n); n_train <- rep(NA_real_, n)
  flag_fail <- NULL; n_incomplete <- 0L
  for (r in .ud_lapply(seq_along(sp$splits), one, cores)) {
    if (!is.null(r$n_inc)) n_incomplete <- n_incomplete + r$n_inc
    if (!is.null(r$msg)) { warning(r$msg); next }
    ls_i[r$idx] <- r$ls; rps_i[r$idx] <- r$rps; y_i[r$idx] <- as.integer(r$y)
    new_unit[r$idx] <- r$new$new_unit; new_level[r$idx] <- r$new$new_level; n_train[r$idx] <- r$new$n_train
    if (!is.null(r$new$failed)) flag_fail <- r$new$failed
    if (r$left > left$left) left <- r[c("K", "left")]
    parts[[length(parts) + 1L]] <- r
  }
  .ud_scores_warn(left)
  if (n_incomplete)
    warning(n_incomplete, " held-out row(s) have a missing value in a variable of the model and are not scored. Two models ",
            "with different variables are then scored on different rows; compare them on the rows both score ",
            "(score_test() requires it), or drop the incomplete rows from 'data' first.", call. = FALSE)
  if (!is.null(flag_fail))
    warning("The scored rows' new units and new factor levels could not be determined (", flag_fail, "); 'new_unit' and ",
            "'new_level' are NA.", call. = FALSE)
  ok <- is.finite(ls_i)
  avg <- function(v) if (is.null(wt)) mean(v[ok]) else sum(wt[ok] * v[ok]) / sum(wt[ok])
  out <- list(logscore = avg(ls_i), rps = avg(rps_i),
              logscore_i = ls_i, rps_i = rps_i, folds = folds, k = sp$k, n_scored = sum(ok), n_incomplete = n_incomplete)
  if (!is.null(wt)) out$weights <- wt
  out$y <- y_i; out$kmax <- kmax                      # the scored counts, and where the RPS's sum was cut (NULL: nowhere)
  out <- c(out, list(design = sp$design, origin = sp$origin, horizon = sp$horizon, step = sp$step, window = sp$window,
                     unit = unit, time = time, new_unit = new_unit, new_level = new_level))
  ## the forecast table of the held-out rows, in the rows' order: the folds' tables side by side, each padded
  ## with zeros to the longest (a fold's probability beyond its own cut-off is below the tolerance)
  if (length(parts) && all(vapply(parts, function(r) !is.null(r$P), NA))) {
    Kc <- max(vapply(parts, function(r) ncol(r$P), 0L)) - 1L
    idx <- unlist(lapply(parts, `[[`, "idx")); o <- order(idx)
    P <- do.call(rbind, lapply(parts, function(r) cbind(r$P, matrix(0, nrow(r$P), Kc + 1L - ncol(r$P)))))[o, , drop = FALSE]
    s <- list(y = unlist(lapply(parts, `[[`, "y"))[o], P = P, logscore_i = ls_i[idx[o]], rps_i = rps_i[idx[o]],
              left = left$left)
    fc <- .fc_make(s, if (is.null(wt)) NULL else wt[idx[o]], rownames(data)[idx[o]], extra, event, level, heldout = TRUE)
    fc$index <- idx[o]; fc$fold <- folds[idx[o]]; fc$n_data <- n; fc$n_train <- n_train[idx[o]]
    fc$design <- sp$design; fc$horizon <- sp$horizon; fc$step <- sp$step; fc$window <- sp$window
    if (!is.null(unit)) fc$unit <- data[[unit]][idx[o]]
    if (!is.null(time)) fc$time <- data[[time]][idx[o]]
    if (length(extra)) out$scores <- .fc_report(fc, extra)
    if ("dss" %in% extra && fc$n_degenerate) out$n_degenerate <- c(left_out = fc$n_degenerate, missed = fc$n_degenerate_missed)
    big <- as.numeric(nrow(P)) * ncol(P) > 5e6
    if (isFALSE(keep_prob) || (is.null(keep_prob) && big)) {
      fc$P <- NULL
      if (is.null(keep_prob))
        message("cv_score(): the table of held-out predicted probabilities (", nrow(P), " rows by ", ncol(P),
                " counts) is not kept; keep_prob = TRUE keeps it.")
    }
    out$forecast <- fc
  } else if (length(parts) && (length(extra) || !is.null(event))) {
    stop("The further scores need the predicted distributions of fits on King's support (support = \"ceiling\").", call. = FALSE)
  }
  structure(out, class = "cv_score")
}
#' @export
print.cv_score <- function(x, ...) {
  des <- if (is.null(x$design) || identical(x$design, "folds")) "random" else x$design
  if (des == "rolling")
    cat(sprintf("Rolling-origin scores, %d origin%s, %d period%s ahead (%d of %d obs scored)\n", x$k, if (x$k == 1L) "" else "s",
                x$horizon, if (x$horizon == 1L) "" else "s", x$n_scored, length(x$folds)))
  else
    cat(sprintf("%d-fold cross-validated scores%s (%d of %d obs scored)\n", x$k,
                switch(des, unit = paste0(", whole units of '", x$unit, "' held out"),
                       period = paste0(", blocks of periods of '", x$time, "' held out"), ""), x$n_scored, length(x$folds)))
  cat(sprintf("  held-out log score: %.4f\n  held-out RPS:       %.4f\n", x$logscore, x$rps))
  if (isTRUE(x$n_incomplete > 0))
    cat(sprintf("  %d held-out rows with a missing value in a variable of the model are not scored\n", x$n_incomplete))
  if (!is.null(x$new_level) && (des != "random" || !is.null(x$unit))) {     # said for the panel designs, or where units are named
    sc <- is.finite(x$logscore_i); nu <- sum(x$new_unit[sc], na.rm = TRUE); nl <- sum(x$new_level[sc], na.rm = TRUE)
    if (nu) cat(sprintf("  %d scored rows are of units with no training row%s\n", nu,
                        if (des == "unit") " (a fixed-effects fit scores them at the reference unit; see mundlak())" else ""))
    if (nl) cat(sprintf("  %d scored rows have a value of a categorical variable that no training row has\n", nl))
  }
  if (!is.null(x$scores)) {
    lab <- c(ign = "ignorance (bits)", crps = "CRPS", dss = "Dawid-Sebastiani", brier = "Brier", interval = "interval score",
             coverage = "interval coverage", coverage_claimed = "coverage claimed")
    for (nm in names(x$scores)) cat(sprintf("  held-out %s: %.4f\n", lab[[nm]], x$scores[[nm]]))
  }
  invisible(x)
}

#' Hanging rootogram for a fitted count model
#'
#' Draws a Tukey hanging rootogram: bars for the observed frequencies hang from
#' the curve of expected frequencies, both on the square-root scale. Bars that
#' hang below the zero line mark counts the model under-predicts; bars that stop
#' short mark counts it over-predicts. A fit with frequency weights counts each
#' row as many times as its weight in both the observed and the expected
#' frequencies.
#'
#' @param fit A fitted `underdisp` count model (any class [score()] takes).
#' @param kmax Highest count to display; defaults to the maximum observed count.
#' @param main,xlab,ylab Plot labels.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly, a data frame of `count`, `observed`, and `expected`
#'   frequencies.
#' @examples
#' set.seed(1)
#' y <- rcpb(400, lambda = 3, alpha = 0.5)
#' fit <- cpb(y ~ 1, data = data.frame(y = y), truncated = FALSE, se = "none")
#' rootogram(fit)
#' @export
rootogram <- function(fit, kmax = NULL, main = "Rootogram", xlab = "Count",
                      ylab = "sqrt(frequency)", ...) {
  y0 <- .obs_counts(fit)
  if (is.null(kmax)) kmax <- max(y0)
  pu <- .pmf_and_y(fit, kmax); y <- pu$y; P <- pu$P
  ks  <- 0:kmax; wt <- .ud_fit_w(fit, length(y))
  if (is.null(wt)) {
    obs  <- as.numeric(tabulate(factor(pmin(y, kmax), levels = ks), nbins = length(ks)))
    expf <- colSums(P)
  } else {                                      # frequency weights: w copies of a row
    obs  <- vapply(ks, function(k) sum(wt[pmin(y, kmax) == k]), numeric(1))
    expf <- colSums(P * wt)
  }
  ro <- sqrt(obs); re <- sqrt(expf)
  graphics::plot(ks, re, type = "n", ylim = range(0, re, re - ro),
                 xlab = xlab, ylab = ylab, main = main, ...)
  graphics::rect(ks - 0.4, re - ro, ks + 0.4, re, col = "grey85", border = "grey55")
  graphics::lines(ks, re, col = "firebrick", lwd = 2)
  graphics::points(ks, re, col = "firebrick", pch = 19, cex = 0.6)
  graphics::abline(h = 0, col = "grey40")
  invisible(data.frame(count = ks, observed = obs, expected = expf))
}

#' Non-randomized PIT histogram for a fitted count model
#'
#' Draws the non-randomized probability integral transform histogram of
#' Czado, Gneiting, and Held (2009). A well-calibrated model yields a flat
#' histogram at height one (the reference line). A hump means the data are
#' less dispersed than the fitted model predicts (underdispersed relative to it,
#' as a Poisson fit to underdispersed counts shows), and a U shape means they are
#' more dispersed.
#'
#' In sample a model looks better calibrated than it is, since its parameters
#' were tuned to the counts shown. Give `newdata`, or a [cv_score()] result,
#' for the histogram of held-out counts. A held-out count to which the model
#' gives no probability falls in the last bin if it is above the model's
#' support (above a CPB's ceiling) and in the first if it is below it.
#'
#' @param fit A fitted `underdisp` count model (any class [score()] takes); a
#'   fit with frequency weights counts each row as many times as its weight.
#'   Also a forecast table (`score(..., detail = TRUE)`) or a [cv_score()]
#'   result, for the histogram of its held-out counts.
#' @param bins Number of histogram bins.
#' @param main,xlab,ylab Plot labels.
#' @param ... Passed to [graphics::barplot()].
#' @param newdata,weights,offset Optional held-out rows for a fitted model, with
#'   their frequency weights and offset, as in [score()]; for fits on King's
#'   support.
#' @return Invisibly, the vector of bin heights (normalized so that a calibrated
#'   model gives heights near one).
#' @examples
#' set.seed(1)
#' y <- rcpb(400, lambda = 3, alpha = 0.5)
#' fit <- cpb(y ~ 1, data = data.frame(y = y), truncated = FALSE, se = "none")
#' pit_hist(fit)
#' @export
pit_hist <- function(fit, bins = 10, main = "PIT histogram", xlab = "PIT",
                     ylab = "Relative frequency", ..., newdata = NULL, weights = NULL, offset = NULL) {
  if (!is.null(newdata) || inherits(fit, c("ud_forecast", "cv_score"))) {            # held-out counts, from the forecast table
    .ud_check_whole(bins, "bins", lower = 1)
    p <- pit(fit, newdata = newdata, weights = weights, offset = offset, points = bins + 1L)
    ## the first bin takes a point mass at zero (a count below the model's support)
    h <- diff(c(0, p$cdf[-1L])) * bins; mids <- (p$u[-1] + p$u[-(bins + 1)]) / 2
    graphics::barplot(h, names.arg = round(mids, 2), space = 0, main = main,
                      xlab = xlab, ylab = ylab, col = "grey85", border = "grey55", ...)
    graphics::abline(h = 1, col = "firebrick", lwd = 2, lty = 2)
    return(invisible(h))
  }
  if (!is.null(weights) || !is.null(offset))
    stop("'weights' and 'offset' are for the rows of 'newdata'; in sample, the fit's own apply.", call. = FALSE)
  y0 <- .obs_counts(fit); kmax <- max(y0)
  pu <- .pmf_and_y(fit, kmax); y <- pu$y; P <- pu$P
  cdf <- t(apply(P, 1, cumsum)); n <- length(y)
  yk <- pmin(y, kmax)
  Fy   <- cdf[cbind(seq_len(n), yk + 1L)]
  ## F(y - 1), zero at y = 0; an index-matrix row with a zero is dropped from the
  ## result, so the lookup runs over the positive counts only
  Fym1 <- numeric(n); pos <- yk > 0
  Fym1[pos] <- cdf[cbind(which(pos), yk[pos])]
  denom <- pmax(Fy - Fym1, 1e-12)
  u <- seq(0, 1, length.out = bins + 1)
  wt <- .ud_fit_w(fit, n)
  Fbar <- vapply(u, function(uu) { v <- pmin(pmax((uu - Fym1) / denom, 0), 1)
                                   if (is.null(wt)) mean(v) else sum(wt * v) / sum(wt) }, numeric(1))
  h <- diff(Fbar) * bins
  mids <- (u[-1] + u[-(bins + 1)]) / 2
  graphics::barplot(h, names.arg = round(mids, 2), space = 0, main = main,
                    xlab = xlab, ylab = ylab, col = "grey85", border = "grey55", ...)
  graphics::abline(h = 1, col = "firebrick", lwd = 2, lty = 2)
  invisible(h)
}
