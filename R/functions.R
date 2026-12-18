

##################################################### HELPER FUNCTIONS ######################################

## helper: all subsets of Y support
all_subsets <- function(vals, min_size = 1L, max_size = length(vals)) {
  out <- vector("list", 0L)
  for (k in min_size:max_size) {
    out <- c(out, combn(vals, k, simplify = FALSE))
  }
  out
}

append_to_main_rhs <- function(fml, y_name) {
  fml <- if (inherits(fml, "formula")) fml else stats::as.formula(fml)

  split_top_pipe <- function(expr) {
    if (is.call(expr) && identical(expr[[1L]], as.name("|"))) {
      c(split_top_pipe(expr[[2L]]), list(expr[[3L]]))
    } else {
      list(expr)
    }
  }

  rebuild_pipe <- function(parts) {
    if (length(parts) == 1L) return(parts[[1L]])
    Reduce(function(a, b) call("|", a, b), parts)
  }

  has_lhs <- length(fml) == 3L
  lhs <- if (has_lhs) fml[[2L]] else NULL
  rhs <- if (has_lhs) fml[[3L]] else fml[[2L]]

  parts <- split_top_pipe(rhs)

  parts[[1L]] <- if (identical(parts[[1L]], quote(1))) {
    as.name(y_name)
  } else {
    call("+", parts[[1L]], as.name(y_name))
  }

  new_rhs <- rebuild_pipe(parts)

  if (has_lhs) {
    stats::as.formula(call("~", lhs, new_rhs), env = environment(fml))
  } else {
    stats::as.formula(call("~", new_rhs), env = environment(fml))
  }
}

append_to_x_expr <- function(x_expr, y_name, env = parent.frame()) {
  fml <- if (is.null(x_expr) || identical(x_expr, quote(1))) {
    stats::as.formula(~ 1, env = env)
  } else {
    stats::as.formula(call("~", x_expr), env = env)
  }

  fml2 <- append_to_main_rhs(fml, y_name)
  fml2[[2L]]
}

shrink_te_crossfit <- function(data,
                               pred,
                               pred_var,
                               pred_out,
                               pred_out_var,
                               margins = NULL,
                               sample = "sample",
                               weight = NULL,
                               gamma = 1,
                               out_pred = pred,
                               out_pred_out = pred_out) {

  stopifnot(data.table::is.data.table(data))

  pred_col         <- as.character(pred)
  pred_var_col     <- as.character(pred_var)
  pred_out_col     <- as.character(pred_out)
  pred_out_var_col <- as.character(pred_out_var)
  sample_col       <- as.character(sample)
  margins          <- as.character(margins)
  out_pred_col     <- as.character(out_pred)
  out_pred_out_col <- as.character(out_pred_out)
  if (!is.null(weight)) weight_col <- as.character(weight) else weight_col <- NULL

  stopifnot(length(pred_col) == 1L, pred_col %in% names(data))
  stopifnot(length(pred_var_col) == 1L, pred_var_col %in% names(data))
  stopifnot(length(pred_out_col) == 1L, pred_out_col %in% names(data))
  stopifnot(length(pred_out_var_col) == 1L, pred_out_var_col %in% names(data))
  stopifnot(length(sample_col) == 1L, sample_col %in% names(data))
  if (length(margins) > 0L) stopifnot(all(margins %in% names(data)))
  if (!is.null(weight_col)) stopifnot(length(weight_col) == 1L, weight_col %in% names(data))

  stopifnot(is.numeric(gamma), length(gamma) == 1L, is.finite(gamma), gamma >= 0, gamma <= 1)

  if (!all(data[[sample_col]] %in% c(1L, 2L, 1, 2))) {
    stop("sample indicator must take values 1 and 2.")
  }

  DT <- data
  byvars <- c(margins, sample_col)

  wmean <- function(x, w) ksum(w * x) / ksum(w)

  wvar_pop <- function(x, w) {
    mu <- wmean(x, w)
    ksum(w * (x - mu)^2) / ksum(w)
  }

  eb_pars <- DT[, {
    y <- get(pred_col)
    v <- get(pred_var_col)
    ww <- if (is.null(weight_col)) rep(1, .N) else get(weight_col)

    ok <- is.finite(y) & is.finite(v) & v >= 0 & is.finite(ww) & ww > 0
    y  <- y[ok]
    v  <- v[ok]
    ww <- ww[ok]

    if (length(y) == 0L) {
      .(eb_mu = NA_real_, eb_tau2 = NA_real_)
    } else if (length(y) == 1L) {
      .(eb_mu = y[1L], eb_tau2 = 0)
    } else {
      mu_hat <- wmean(y, ww)
      v_y    <- wvar_pop(y, ww)
      m_v    <- wmean(v, ww)
      tau2   <- max(0, v_y - m_v)
      .(eb_mu = mu_hat, eb_tau2 = tau2)
    }
  }, by = byvars]

  DT[eb_pars, c("..eb_mu", "..eb_tau2") := .(i.eb_mu, i.eb_tau2), on = byvars]

  DT[, (out_pred_col) := {
    y  <- get(pred_col)
    v  <- get(pred_var_col)
    mu <- ..eb_mu
    t2 <- ..eb_tau2

    out <- y
    ok <- is.finite(y) & is.finite(v) & v >= 0 & is.finite(mu) & is.finite(t2)

    if (any(ok)) {
      B  <- t2[ok] / (t2[ok] + v[ok])
      eb <- mu[ok] + B * (y[ok] - mu[ok])
      out[ok] <- (1 - gamma) * y[ok] + gamma * eb
    }
    out
  }]

  eb_pars_out <- data.table::copy(eb_pars)
  eb_pars_out[, (sample_col) := ifelse(get(sample_col) == 1L, 2L, 1L)]

  DT[eb_pars_out, c("..eb_mu_out", "..eb_tau2_out") := .(i.eb_mu, i.eb_tau2), on = byvars]

  DT[, (out_pred_out_col) := {
    y  <- get(pred_out_col)
    v  <- get(pred_out_var_col)
    mu <- ..eb_mu_out
    t2 <- ..eb_tau2_out

    out <- y
    ok <- is.finite(y) & is.finite(v) & v >= 0 & is.finite(mu) & is.finite(t2)

    if (any(ok)) {
      B  <- t2[ok] / (t2[ok] + v[ok])
      eb <- mu[ok] + B * (y[ok] - mu[ok])
      out[ok] <- (1 - gamma) * y[ok] + gamma * eb
    }
    out
  }]

  DT[, c("..eb_mu", "..eb_tau2", "..eb_mu_out", "..eb_tau2_out") := NULL]

  invisible(DT)
}

## Closed-form centered-score variance Var(S - tau | X) for a binary instrument and a two-point
## outcome Q in {a, b}, from the nuisances alone. With e = P(Z=1|X), m = E[Q|X], tau = E[Q|X,Z=1] -
## E[Q|X,Z=0] (the working model E[Q|X,Z] = m + tau (Z - e) is automatic for binary Z), the
## arm means are m1 = m + tau (1-e), m0 = m - tau e and the arm variances are D^2 p_z (1-p_z) with
## p_z = (m_z - a) / D, D = b - a. The centered score is (Z-e)/v * eps with v = e(1-e) and
## eps = Q - m_Z, so Var = s2_1 / e + s2_0 / (1-e). This holds for the doubly robust score and for the
## singly robust one, which is tested as a with-intercept slope: its moment (Z-e)(Q - m - tau (Z-e)) is
## free of the effect. Zero if both p_z fall outside (0, 1). `e` must already be clipped away from 0 and 1.
score_var_binary <- function(e, m, tau, a, b) {
  D <- b - a
  p1 <- pmin(pmax((m + tau * (1 - e) - a) / D, 0), 1)
  p0 <- pmin(pmax((m - tau * e - a) / D, 0), 1)
  D^2 * (p1 * (1 - p1) / e + p0 * (1 - p0) / (1 - e))
}

## Fills `out_v` (key for the row's own half; uses `pred`) and `out_vo` (key used on the other half;
## same nuisances, `pred_o` in place of `pred`) with score_var_binary() for the rows in `rows` that
## qualify: raw-binary Z (z_is_linear_raw is FALSE; fixed-effect rows also qualify, `e` then only
## weights the two arms), a margin cell whose Q takes exactly two values, and finite Q.hat, Z.hat and
## pred. Qualification is decided per margin cell, so a cell is never split between this and the
## forest. Columns are created (NA) if missing. Returns the row indices that were filled; the others
## are left for the caller (ivtest() fits the score-variance forest on them).
priority_var_closed <- function(data, rows, margins, zhat, out_v, out_vo,
                                qcol = "Q", qhat = "Q.hat", pred = "pred", pred_o = "pred_o",
                                clip = 1e-3) {
  stopifnot(data.table::is.data.table(data))
  for (cc in c(out_v, out_vo)) if (!(cc %in% names(data))) data.table::set(data, j = cc, value = NA_real_)
  rows <- as.integer(rows)
  if (!length(rows)) return(integer())
  margins <- intersect(as.character(margins), names(data))
  cl <- max(if (is.null(clip)) 1e-3 else clip, 1e-6)

  q <- as.numeric(data[[qcol]][rows])
  key <- if (length(margins)) {
    data.table::frankv(data[rows, margins, with = FALSE], ties.method = "dense")
  } else {
    rep.int(1L, length(rows))
  }
  st <- data.table::data.table(cell_id = key, q = q)[
    , .(a = min(q, na.rm = TRUE), b = max(q, na.rm = TRUE), n = data.table::uniqueN(q, na.rm = TRUE)),
    by = cell_id
  ]
  j <- match(key, st$cell_id)
  a <- st$a[j]
  b <- st$b[j]

  e <- pmin(pmax(as.numeric(data[[zhat]][rows]), cl), 1 - cl)
  m <- as.numeric(data[[qhat]][rows])
  tau <- as.numeric(data[[pred]][rows])
  tau_o <- as.numeric(data[[pred_o]][rows])
  zl <- data[["z_is_linear_raw"]][rows]

  ok <- st$n[j] == 2L & b > a & !(zl %in% TRUE) & is.finite(m) & is.finite(e) & is.finite(tau)
  if (!any(ok)) return(integer())

  v <- rep(NA_real_, length(rows))
  vo <- rep(NA_real_, length(rows))
  v[ok] <- score_var_binary(e[ok], m[ok], tau[ok], a[ok], b[ok])
  vo[ok] <- score_var_binary(e[ok], m[ok], tau_o[ok], a[ok], b[ok])
  data.table::set(data, i = rows[ok], j = out_v, value = v[ok])
  data.table::set(data, i = rows[ok], j = out_vo, value = vo[ok])
  rows[ok]
}

## Under parametric = TRUE no score-variance forest is fitted for the non-"MW" rows. `rows`: all of them with a
## finite score and prediction; `rest`: those priority_var_closed() left. For a continuous instrument and a Q taking
## two values {a, b} within the margin cell, the outcome variance s2 = (m - a)(b - m), m = Q.hat kept inside (a, b), is
## the small-effect value of Var((Z - e) u) / v, with u the outcome residual and v = Var(Z|X) (`vcol`). The centered-score
## variance is s2 / v, which is written to `out_v` and `out_vo`. Singly robust under target = "overlap" the key's
## weight w v and that variance multiply to w s2 and v is not fitted: there `out_v` is s2 and the caller's weight is w.
## Cells without such a variance switch priority off. Keys are compared across the margins in `pooled`, so every row of
## a pooling group (margins not in `pooled`) with such a cell is switched off, with variance 1 (the caller sets weight 1).
## Returns the row indices given the variance (`filled`) and switched off (`off`).
priority_var_parametric <- function(data, rows, rest, margins, pooled, out_v, out_vo, doubly.robust, target,
                                    vcol = "scores_v", qcol = "Q", qhat = "Q.hat", clip = 1e-3) {
  stopifnot(data.table::is.data.table(data))
  none <- list(filled = integer(), off = integer())
  rows <- as.integer(rows)
  rest <- intersect(rows, as.integer(rest))
  if (!length(rest)) return(none)
  margins <- intersect(as.character(margins), names(data))
  rank_by <- function(cols) {
    if (length(cols)) data.table::frankv(data[rows, cols, with = FALSE], ties.method = "dense")
    else rep.int(1L, length(rows))
  }
  cell <- rank_by(margins)
  group <- rank_by(setdiff(margins, pooled))

  q <- as.numeric(data[[qcol]][rows])
  st <- data.table::data.table(cell_id = cell, q = q)[
    , .(a = min(q, na.rm = TRUE), b = max(q, na.rm = TRUE), n = data.table::uniqueN(q, na.rm = TRUE)),
    by = cell_id
  ]
  j <- match(cell, st$cell_id)
  a <- st$a[j]
  b <- st$b[j]

  by_row <- !isTRUE(doubly.robust) && identical(target, "overlap")
  m <- as.numeric(data[[qhat]][rows])
  v <- if (by_row) rep(1, length(rows)) else as.numeric(data[[vcol]][rows])
  zl <- data[["z_is_linear_raw"]][rows]

  left <- rows %in% rest
  ok <- left & st$n[j] == 2L & b > a & zl %in% TRUE & is.finite(m) & is.finite(v) & v > 0
  off <- group %in% group[left & !ok]
  fill <- ok & !off

  cl <- max(if (is.null(clip)) 1e-3 else clip, 1e-6)
  p <- pmin(pmax((m[fill] - a[fill]) / (b[fill] - a[fill]), cl), 1 - cl)
  val <- (b[fill] - a[fill])^2 * p * (1 - p) / v[fill]
  for (cc in c(out_v, out_vo)) {
    if (any(fill)) data.table::set(data, i = rows[fill], j = cc, value = val)
    if (any(off)) data.table::set(data, i = rows[off], j = cc, value = 1)
  }
  list(filled = rows[fill], off = rows[off])
}

## Sort-key variance for the singly robust score under target = "overlap". The tested statistic is a with-intercept
## slope that never divides by the propensity, and neither does its key: a row adds w v tau to the numerator and
## w^2 v s2 to its variance, with v = Var(Z|X), so the priority is tau / (w s2) whatever v is. For the rows in `rows`
## (`Q` two-valued, {a, b}, within the margin cell) writes s2 = (m - a)(b - m), m = Q.hat, to `out_v` and `out_vo`;
## the caller's weight is the user weight. NA where m is outside (a, b): priority_var_product() then gives the row
## the median of its margin cell x sample.
priority_var_outcome <- function(data, rows, margins, out_v, out_vo, qcol = "Q", qhat = "Q.hat") {
  stopifnot(data.table::is.data.table(data))
  rows <- as.integer(rows)
  if (!length(rows)) return(invisible(data))
  margins <- intersect(as.character(margins), names(data))
  cell <- if (length(margins)) {
    data.table::frankv(data[rows, margins, with = FALSE], ties.method = "dense")
  } else {
    rep.int(1L, length(rows))
  }
  q <- as.numeric(data[[qcol]][rows])
  st <- data.table::data.table(cell_id = cell, q = q)[
    , .(a = min(q, na.rm = TRUE), b = max(q, na.rm = TRUE)), keyby = cell_id
  ]
  m <- as.numeric(data[[qhat]][rows])
  s2 <- (m - st$a[cell]) * (st$b[cell] - m)
  s2[!is.finite(s2) | s2 <= 0] <- NA_real_
  for (cc in c(out_v, out_vo)) data.table::set(data, i = rows, j = cc, value = s2)
  invisible(data)
}

## Target and weights of the score-variance forest, for the rows in `rows`; writes `out_y` and returns the name of the
## weight column to fit with. Rows with a doubly robust or "MW" score: target (scores - pred)^2, the user weight u.
## Rows on the centered (doubly.robust = FALSE) path are tested as a with-intercept slope, a row adding w (V - Vbar) eps
## to its moment, with V = Z - Z.hat (`resid_treat`) and eps = Q - m - pred V (m = Q.hat, from `resid_outcome`); their
## per-row score is a ratio the test never uses. The forest estimates the s in their key pred / (u s):
## - target = "all" (w = u / v, `v` = Var(Z|X)): target (V eps / v)^2, weight u, so s = E[V^2 eps^2] / v^2.
## - target = "overlap" (w = u, key pred v / (u E[V^2 eps^2])): target eps^2, weight u V^2 (written to `out_w`), so
##   s = E[V^2 eps^2] / E[V^2] without a model of v and without dividing by V. The weight is floored away from zero,
##   which would drop rows from the fixed-effect partialling.
## Without such rows under "overlap" the user's `weight` is returned unchanged and `out_w` is not created.
priority_forest_target <- function(data, rows, target, out_y, out_w, weight = NULL, scores = "scores",
                                   pred = "pred", center = "use_centered_test", resid_treat = ".resid_treat",
                                   resid_outcome = ".resid_outcome", v = "scores_v") {
  stopifnot(data.table::is.data.table(data))
  rows <- as.integer(rows)
  data.table::set(data, j = out_y, value = NA_real_)
  if (!length(rows)) return(weight)
  cen <- data[[center]][rows] %in% TRUE
  y <- (as.numeric(data[[scores]][rows]) - as.numeric(data[[pred]][rows]))^2
  if (any(cen)) {
    ic <- rows[cen]
    V <- as.numeric(data[[resid_treat]][ic])
    eps <- as.numeric(data[[resid_outcome]][ic]) - as.numeric(data[[pred]][ic]) * V
    y[cen] <- if (identical(target, "overlap")) eps^2 else (V * eps / as.numeric(data[[v]][ic]))^2
  }
  data.table::set(data, i = rows, j = out_y, value = y)
  if (!any(cen) || !identical(target, "overlap")) return(weight)
  w <- if (is.null(weight)) rep(1, length(rows)) else as.numeric(data[[weight]][rows])
  w[cen] <- w[cen] * pmax(V^2, 1e-8 * mean(V^2, na.rm = TRUE))
  w[!is.finite(w)] <- 0
  data.table::set(data, j = out_w, value = if (is.null(weight)) 1 else as.numeric(data[[weight]]))
  data.table::set(data, i = rows, j = out_w, value = w)
  out_w
}

## For the rows in `rows`, whose score variance is analytic: replaces the pair (variance, weight) of the sort key by
## their product, so that priority_te() applies one floor to it. The product V w is split into the noise part
## P = V w / u, with u the user weight (`weight`; 1 if NULL), and u; a factor e(1-e) of the weight cancels that of
## the closed-form V. A row without a positive finite P (a fitted outcome probability outside (0, 1): both arms for
## the closed form, Q.hat for priority_var_outcome(); or u = 0) takes the median of the positive P in its margin cell
## x sample; a cell without any keeps NA, and
## priority_te() then ranks it on the prediction. Overwrites the columns `v` and `vo` with P u and `w` with 1.
priority_var_product <- function(data, rows, v, vo, w, weight = NULL, margins = NULL, sample = "sample") {
  stopifnot(data.table::is.data.table(data))
  rows <- as.integer(rows)
  if (!length(rows)) return(invisible(data))
  u <- if (is.null(weight)) rep(1, length(rows)) else as.numeric(data[[weight]][rows])
  wr <- as.numeric(data[[w]][rows])
  byvars <- c(intersect(as.character(margins), names(data)), as.character(sample))
  cell <- data.table::frankv(data[rows, byvars, with = FALSE], ties.method = "dense")
  for (cc in c(v, vo)) {
    P <- as.numeric(data[[cc]][rows]) * wr / u
    P[!is.finite(P) | P <= 0] <- NA_real_
    med <- data.table::data.table(cell = cell, P = P)[, .(med = kmedian(P)), keyby = cell]$med
    P[is.na(P)] <- med[cell[is.na(P)]]
    data.table::set(data, i = rows, j = cc, value = P * u)
  }
  data.table::set(data, i = rows, j = w, value = 1)
  invisible(data)
}

## Priority sort keys (Neill 2012, JRSS-B): pred / v and pred_o / v_o, where v (own-half OOB)
## and v_o (fitted on the opposite half) estimate the centered score variance. Written to
## `out_pred` / `out_pred_o`. Variances are floored at `floor_frac` times the positive median
## within each margin cell x sample (non-finite -> that median; non-positive -> the floor);
## cells with no positive variance fall back to the raw prediction.
## `w` (optional column name): the weight of the weighted mean that the search and the test use
## (`w_eff`, which carries `target`). That statistic, sum(w s) / sqrt(sum(w^2 v)), is a function of
## the additive statistics sum(w tau) and sum(w^2 v), so the Neill (2012) priority is tau / (w v).
## The weight is floored at `floor_frac` times its positive median, like the variance. With `w`
## NULL or constant the key is the unweighted pred / v.
priority_te <- function(data, pred, pred_v, pred_o, pred_o_v,
                        margins = NULL, sample = "sample",
                        out_pred = "pred_p", out_pred_o = "pred_o_p",
                        floor_frac = 0.01, w = NULL) {
  stopifnot(data.table::is.data.table(data))
  byvars <- c(as.character(margins), as.character(sample))
  floor_med <- function(v) {
    ok <- is.finite(v) & v > 0
    if (!any(ok)) return(NULL)
    med <- kmedian(v[ok])
    v[!is.finite(v)] <- med
    pmax(v, floor_frac * med)
  }
  scale_by <- function(y, v, ww = NULL) {
    vf <- floor_med(v)
    if (is.null(vf)) return(y)
    if (!is.null(ww)) {
      wf <- floor_med(ww)
      if (!is.null(wf)) vf <- vf * wf
    }
    y / vf
  }
  cy <- as.character(pred); cv <- as.character(pred_v)
  cyo <- as.character(pred_o); cvo <- as.character(pred_o_v)
  cw <- if (is.null(w)) NULL else as.character(w)
  data[, (out_pred) := scale_by(.SD[[cy]], .SD[[cv]], if (!is.null(cw)) .SD[[cw]]), by = byvars, .SDcols = c(cy, cv, cw)]
  data[, (out_pred_o) := scale_by(.SD[[cyo]], .SD[[cvo]], if (!is.null(cw)) .SD[[cw]]), by = byvars, .SDcols = c(cyo, cvo, cw)]
  invisible(data)
}

## CART choice among candidate leaves of one choice group (shared by CART_test() and the
## stack = FALSE post-hoc selection). Extracted unchanged from CART_test().
cart_choose_group_selection <- function(dt_grp, screen, alpha) {
  dtf <- dt_grp[is.finite(t)]

  empty_out <- data.table::data.table(
    best_fit_id = NA_integer_,
    best_train_s = NA_integer_,
    sel_leaves = list(integer())
  )

  if (nrow(dtf) == 0L) return(empty_out)

  if (screen == "minimum") {
    j <- which.min(dtf$t)
    return(data.table::data.table(
      best_fit_id = as.integer(dtf$fit_id[j]),
      best_train_s = as.integer(dtf$train_s[j]),
      sel_leaves = list(as.integer(dtf$leaf[j]))
    ))
  }

  if (screen == "stepdown") {
    data.table::setorder(dtf, t)
    p <- p_from_t(dtf$t, if ("df" %in% names(dtf)) dtf$df else NULL)

    m_keep <- 1L

    if (length(p) >= 2L) {
      for (m in 2L:length(p)) {
        holm_ok <- all(p[seq_len(m)] <= alpha / rev(seq_len(m)))
        if (!holm_ok) break
        m_keep <- m
      }
    }

    keep <- dtf[seq_len(m_keep)]

    return(keep[, .(
      sel_leaves = list(as.integer(leaf))
    ), by = .(
      best_fit_id = fit_id,
      best_train_s = train_s
    )])
  }

  if (screen == "none") {
    j <- which.min(dtf$t)
    bf <- as.integer(dtf$fit_id[j])
    bt <- as.integer(dtf$train_s[j])
    return(data.table::data.table(
      best_fit_id = bf,
      best_train_s = bt,
      sel_leaves = list(as.integer(dtf[fit_id == bf & train_s == bt, leaf]))
    ))
  }

  if (screen == "negative") {
    thr <- stats::qnorm(alpha / nrow(dtf))
    keep <- dtf[t <= thr]
    if (nrow(keep) == 0L) {
      j <- which.min(dtf$t)
      return(data.table::data.table(
        best_fit_id = as.integer(dtf$fit_id[j]),
        best_train_s = as.integer(dtf$train_s[j]),
        sel_leaves = list(as.integer(dtf$leaf[j]))
      ))
    }

    j <- which.min(keep$t)
    bf <- as.integer(keep$fit_id[j])
    bt <- as.integer(keep$train_s[j])
    return(data.table::data.table(
      best_fit_id = bf,
      best_train_s = bt,
      sel_leaves = list(as.integer(keep[fit_id == bf & train_s == bt, leaf]))
    ))
  }

  if (screen == "nonpositive") {
    thr <- stats::qnorm(1 - alpha / nrow(dtf))
    keep <- dtf[t < thr]
    if (nrow(keep) == 0L) {
      j <- which.min(dtf$t)
      return(data.table::data.table(
        best_fit_id = as.integer(dtf$fit_id[j]),
        best_train_s = as.integer(dtf$train_s[j]),
        sel_leaves = list(as.integer(dtf$leaf[j]))
      ))
    }

    j <- which.min(keep$t)
    bf <- as.integer(keep$fit_id[j])
    bt <- as.integer(keep$train_s[j])
    return(data.table::data.table(
      best_fit_id = bf,
      best_train_s = bt,
      sel_leaves = list(as.integer(keep[fit_id == bf & train_s == bt, leaf]))
    ))
  }

  if (screen == "fgk_relevant") {
    if ("fgk_keep" %in% names(dtf)) {
      keep <- dtf[fgk_keep == TRUE]

      if (nrow(keep) > 0L) {
        return(keep[, .(
          sel_leaves = list(as.integer(leaf))
        ), by = .(
          best_fit_id = fit_id,
          best_train_s = train_s
        )])
      }
    }

    ## Fallback only within the final choice group.
    ## Therefore if sample/yval/dval are in select, this can become one
    ## global fallback instead of one fallback per local tree.
    j <- which.min(dtf$t)
    data.table::data.table(
      best_fit_id = as.integer(dtf$fit_id[j]),
      best_train_s = as.integer(dtf$train_s[j]),
      sel_leaves = list(as.integer(dtf$leaf[j]))
    )
  }

  j <- which.min(dtf$t)
  data.table::data.table(
    best_fit_id = as.integer(dtf$fit_id[j]),
    best_train_s = as.integer(dtf$train_s[j]),
    sel_leaves = list(as.integer(dtf$leaf[j]))
  )
}

CART_test <- function(
    data,
    sample  = "sample",
    scores  = "scores",
    x_names,
    margins = NULL,
    weight  = NULL,
    cluster = NULL,
    select  = NULL,
    cp = 0.0,
    maxrankcp = 10L,
    alpha = 0.05,
    prune = TRUE,
    minsize = 50L,
    arm = NULL,
    arm_weight = NULL,
    miness = 10,
    infoz = NULL,
    infod = NULL,
    minvar = 0,
    screen = c("stepdown","none", "minimum", "negative", "nonpositive", "fgk_relevant"),
    store_trees = FALSE,
    verbose = FALSE,
    xval = 10,
    rpart_options = NULL,
    fe_expr = NULL,
    fe_rank_adj = TRUE,
    x_rank_vars = character(0),
    sandwich = NULL,
    center = NULL,
    resid_treat = NULL,
    resid_outcome = NULL,
    sample_weight = NULL,
    recenter_propensity = FALSE,
    recenter_binary = FALSE,
    tau = NULL,
    v = NULL,
    defer_selection = FALSE
) {
  stopifnot(data.table::is.data.table(data))
  screen <- match.arg(screen)

  `%||%` <- function(x, y) if (is.null(x)) y else x

  sample_col <- as.character(sample)
  scores_col <- as.character(scores)
  stopifnot(length(sample_col) == 1L, sample_col %in% names(data))
  stopifnot(length(scores_col) == 1L, scores_col %in% names(data))

  ## `center`/`resid_treat`/`resid_outcome`/`sample_weight` are optional
  ## column names: when all four are supplied and every row of a given
  ## held-out test job has `center[row]==TRUE`, the FINAL test-side
  ## crv1_mean() call for that job uses crv1_mean(..., center=TRUE) --
  ## refitting the with-intercept coefficient locally on that job's own
  ## rows -- instead of the through-origin score/weight. `sample_weight` is
  ## the plain (pre-`w_eff`/pre-v-scaling) sampling weight -- NOT the same
  ## column as `weight` above, which by the time it reaches CART_test() is
  ## already weight*v (see ivtest.R's w_eff). Centering is never applied
  ## to the search/screening phase (the training-sample crv1_mean() calls
  ## above), only to the final evaluation in the opposite/held-out sample.
  ## See ivtest.R's need_ols_v for which rows set `center=TRUE`.
  center_col <- if (is.null(center)) NULL else as.character(center)
  resid_treat_col <- if (is.null(resid_treat)) NULL else as.character(resid_treat)
  resid_outcome_col <- if (is.null(resid_outcome)) NULL else as.character(resid_outcome)
  sample_weight_col <- if (is.null(sample_weight)) NULL else as.character(sample_weight)
  use_centering <- !is.null(center_col) && !is.null(resid_treat_col) && !is.null(resid_outcome_col)
  if (use_centering) {
    stopifnot(
      center_col %in% names(data),
      resid_treat_col %in% names(data),
      resid_outcome_col %in% names(data),
      is.null(sample_weight_col) || sample_weight_col %in% names(data)
    )
  }

  ## `recenter_propensity`/`tau`/`v`: the narrower test-side fix for jobs
  ## that are NOT centered (see crv1_mean()'s own docs for the full
  ## rationale) -- re-normalizes only the instrument weight (Hajek, see
  ## hajek_score()) while keeping
  ## the AIPW/FWL plug-in tau baseline as-is. Reuses `resid_treat_col`/
  ## `resid_outcome_col` from the centering machinery above (same columns,
  ## different formula), plus two new column names: `tau` (the causal
  ## forest's own per-row CATE prediction, i.e. `pred`) and `v` (the per-row
  ## fitted/closed-form conditional variance, i.e. `scores_v`).
  tau_col <- if (is.null(tau)) NULL else as.character(tau)
  v_col <- if (is.null(v)) NULL else as.character(v)
  can_recenter <- rp_active(recenter_propensity) &&
    !is.null(resid_treat_col) && !is.null(resid_outcome_col) &&
    !is.null(tau_col) && !is.null(v_col)
  rp_mode <- recenter_propensity
  if (can_recenter) {
    stopifnot(
      tau_col %in% names(data),
      v_col %in% names(data)
    )
  }

  x_names <- as.character(x_names)
  stopifnot(length(x_names) >= 1L, all(x_names %in% names(data)))

  if (is.null(margins)) margins <- character()
  margins <- unique(as.character(margins))
  if (length(margins) > 0L) stopifnot(all(margins %in% names(data)))

  weight_col <- if (is.null(weight)) NULL else as.character(weight)
  if (!is.null(weight_col)) stopifnot(length(weight_col) == 1L, weight_col %in% names(data))

  sandwich_col <- if (is.null(sandwich)) NULL else as.character(sandwich)
  if (!is.null(sandwich_col)) stopifnot(length(sandwich_col) == 1L, sandwich_col %in% names(data))

  cluster_col <- if (is.null(cluster)) NULL else as.character(cluster)
  if (!is.null(cluster_col)) stopifnot(length(cluster_col) == 1L, cluster_col %in% names(data))

  stopifnot(is.numeric(minsize), length(minsize) == 1L, is.finite(minsize), minsize >= 1)
  minsize <- as.integer(minsize)

  stopifnot(is.numeric(alpha), length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1)
  stopifnot(is.numeric(cp), length(cp) == 1L, is.finite(cp), cp >= 0)
  stopifnot(is.numeric(maxrankcp), length(maxrankcp) == 1L, is.finite(maxrankcp), maxrankcp >= 1)
  maxrankcp <- as.integer(maxrankcp)

  svec <- as.integer(data[[sample_col]])
  stopifnot(all(svec %in% c(1L, 2L)))

  dfcost__ <- fit_df_cost(
    data, cells = margins, fe_expr = fe_expr, x_vars = x_rank_vars, weight_col = weight_col,
    cluster_vals = if (!is.null(cluster_col)) data[[cluster_col]] else NULL, fe_rank_adj = fe_rank_adj
  )

  # ---------------- validate select ----------------

  if (is.null(select)) select <- character()
  select <- unique(as.character(select))

  allowed_select <- c(sample_col, margins)

  bad_select <- setdiff(select, allowed_select)
  if (length(bad_select) > 0L) {
    stop(
      "`select` may only contain the sample column and variables in `margins`. Invalid entries: ",
      paste(bad_select, collapse = ", ")
    )
  }

  select_sample <- sample_col %in% select
  select_margins <- intersect(select, margins)

  # CART_test does not pool across sample halves.
  pool_sample <- FALSE
  pool_margins <- character()

  # Margins are always fit separately. There is no margin pooling in CART_test.
  sep_margins <- margins

  # Margins selected over are not final reporting strata.
  final_keep_margins <- setdiff(margins, select_margins)

  # ---------------- helpers ----------------

  select_leaves_local <- function(dt_train_leaf) {
    L <- nrow(dt_train_leaf)
    if (L == 0L) return(integer())

    if (screen == "none") {
      return(as.integer(dt_train_leaf$leaf))
    }

    if (screen == "minimum") {
      return(as.integer(dt_train_leaf[which.min(t), leaf]))
    }

    if (screen == "stepdown") {
      dtf <- dt_train_leaf[is.finite(t)]
      if (nrow(dtf) == 0L) return(integer())

      data.table::setorder(dtf, t)
      p <- p_from_t(dtf$t, if ("df" %in% names(dtf)) dtf$df else NULL)

      m_keep <- 1L

      if (length(p) >= 2L) {
        for (m in 2L:length(p)) {
          # Holm on the current prefix of length m
          holm_ok <- all(p[seq_len(m)] <= alpha / rev(seq_len(m)))
          if (!holm_ok) break
          m_keep <- m
        }
      }

      return(as.integer(dtf$leaf[seq_len(m_keep)]))
    }

    if (screen == "negative") {
      thr <- stats::qnorm(alpha / L)
      keep <- dt_train_leaf[t <= thr, leaf]
      if (length(keep) == 0L) keep <- dt_train_leaf[which.min(t), leaf]
      return(as.integer(keep))
    }

    if (screen == "nonpositive") {
      thr <- stats::qnorm(1 - alpha / L)
      keep <- dt_train_leaf[t < thr, leaf]
      if (length(keep) == 0L) keep <- dt_train_leaf[which.min(t), leaf]
      return(as.integer(keep))
    }

    if (screen == "fgk_relevant") {
      dtf <- dt_train_leaf[is.finite(t)]
      if (nrow(dtf) == 0L) return(integer())

      L <- nrow(dtf)
      thr <- stats::qnorm(1 - alpha / L)

      keep <- dtf[t < thr, leaf]

      ## No local fallback. Fallback is handled later at the final
      ## non-selected margin/sample grouping level.
      return(as.integer(keep))
    }

    as.integer(dt_train_leaf$leaf)
  }

  choose_group_selection <- function(dt_grp) cart_choose_group_selection(dt_grp, screen, alpha)

  add_key_cols <- function(dt, key_dt, all_margin_names) {
    if (length(all_margin_names) == 0L) return(dt)

    if (is.null(key_dt) || ncol(key_dt) == 0L) {
      stop("add_key_cols(): key_dt is empty although margins are required: ",
           paste(all_margin_names, collapse = ", "))
    }

    missing_from_key <- setdiff(all_margin_names, names(key_dt))
    if (length(missing_from_key) > 0L) {
      stop("add_key_cols(): key_dt is missing margin columns: ",
           paste(missing_from_key, collapse = ", "))
    }

    for (cc in all_margin_names) {
      ## NA is a legitimate level of a margin (e.g. yval is NA for the condition rows that
      ## have no outcome sets when "simple" is stacked with "KR"); it is carried as such.
      val <- key_dt[[cc]][1]
      dt[, (cc) := val]
    }

    dt
  }
  build_tree_design <- function(df) {
    as.data.frame(df[, ..x_names])
  }

  fit_one_tree_group <- function(df_group, train_sample) {
    dtr <- df_group[df_group[[sample_col]] == train_sample]
    if (nrow(dtr) < 2L) return(NULL)

    Xtr <- build_tree_design(dtr)
    df_tr <- data.frame(.y = as.numeric(dtr[[scores_col]]), Xtr, check.names = FALSE)
    w_tr <- if (!is.null(weight_col)) as.numeric(dtr[[weight_col]]) else NULL

    ## Forest/FE-residualized feature columns are prefixed "__..." (see
    ## make_X_residualized_from_FE()), which isn't a syntactically valid bare
    ## R identifier start -- data.frame(..., check.names=FALSE) above
    ## preserves the literal name instead of sanitizing it, so the formula
    ## must backtick-quote each term or as.formula() fails to parse it.
    fml <- stats::as.formula(
      paste(".y ~", paste(sprintf("`%s`", colnames(Xtr)), collapse = " + "))
    )

    tree <- rpart::rpart(
      formula = fml,
      data = df_tr,
      method = "anova",
      weights = w_tr,
      control = do.call(
        rpart::rpart.control,
        modifyList(
          rpart_options %||% list(),
          list(cp = cp, minbucket = minsize, xval = xval)
        )
      )
    )

    if (!is.null(tree$cptable) && nrow(tree$cptable) > 0L) {
      maxrankcp2 <- min(maxrankcp, nrow(tree$cptable))
      maxcp <- tree$cptable[maxrankcp2, 1]
      if (isTRUE(prune)) {
        opcpid <- which.min(tree$cptable[, 4])
        opcp <- tree$cptable[opcpid, 1]
        tree <- rpart::prune(tree, cp = opcp)
      } else {
        tree <- rpart::prune(tree, cp = maxcp)
      }
    }

    Xall <- build_tree_design(df_group)
    leaf_all <- as.integer(rpart:::pred.rpart(tree, as.matrix(Xall)))
    list(tree = tree, leaf_all = leaf_all)
  }

  global_means_one_cell <- function(df_cell, key_dt , idx) {
    dtg <- data.table::data.table(
      rowid  = idx,
      sample = as.integer(df_cell[[sample_col]]),
      score  = as.numeric(df_cell[[scores_col]]),
      w      = if (!is.null(weight_col)) as.numeric(df_cell[[weight_col]]) else rep(1.0, nrow(df_cell)),
      w_sandwich = if (!is.null(sandwich_col)) as.numeric(df_cell[[sandwich_col]]) else NA_real_
    )
    dtg$w[!is.finite(dtg$w)] <- 0
    if (!is.null(cluster_col)) {
      dtg[, cl := as.integer(factor(df_cell[[cluster_col]], exclude = NULL))]
    } else {
      dtg[, cl := .I]
    }

    ## Centered cells use the same with-intercept crv1_mean(center=TRUE) as
    ## the test side (CART's test side uses no 1/v reweighting either).
    ## `recenter_propensity` only ever applies to cells that are NOT
    ## eligible for centering, so it never displaces that path.
    if (isTRUE(can_recenter) || isTRUE(use_centering)) {
      dtg[, `:=`(
        rp_resid_treat = as.numeric(df_cell[[resid_treat_col]]),
        rp_resid_outcome = as.numeric(df_cell[[resid_outcome_col]]),
        rp_tau = if (isTRUE(can_recenter)) as.numeric(df_cell[[tau_col]]) else NA_real_,
        rp_v = if (isTRUE(can_recenter)) as.numeric(df_cell[[v_col]]) else NA_real_,
        rp_sw = if (!is.null(sample_weight_col)) as.numeric(df_cell[[sample_weight_col]]) else 1.0,
        rp_center = if (use_centering) as.logical(df_cell[[center_col]]) else FALSE,
        rp_not_centered = if (use_centering) !as.logical(df_cell[[center_col]]) else TRUE
      )]
    }

    out <- dtg[, {
      rank_adj <- df_charge(dfcost__, rowid)

      if (isTRUE(use_centering) && all(rp_center, na.rm = FALSE)) {
        o <- crv1_mean(
          rp_resid_outcome, cl = cl, rank_adj = rank_adj,
          center = TRUE, resid_treat = rp_resid_treat, sample_weight = rp_sw
        )
      } else if (isTRUE(can_recenter) && all(rp_not_centered, na.rm = FALSE)) {
        o <- crv1_mean(
          score, w, cl, rank_adj = rank_adj, w_sandwich = if (!is.null(sandwich_col)) w_sandwich else NULL,
          recenter_propensity = rp_mode, recenter_binary = recenter_binary,
          resid_treat = rp_resid_treat, resid_outcome = rp_resid_outcome,
          tau = rp_tau, v = rp_v
        )
      } else {
        o <- crv1_mean(score, w, cl, rank_adj = rank_adj, w_sandwich = if (!is.null(sandwich_col)) w_sandwich else NULL)
      }

      data.table::data.table(
        train = FALSE,
        G = o$G,
        N = o$N,
        dof_rank = rank_adj,
        df = o$df,
        coef = o$coef,
        stderr = o$se,
        t = o$t,
        p.raw = p_from_t(o$t, o$df)
      )
    }, by = "sample"]

    if (!is.null(key_dt) && ncol(key_dt) > 0L) {
      for (cc in names(key_dt)) out[, (cc) := key_dt[[cc]][1]]
      data.table::setcolorder(out, c(names(key_dt), "train", "sample"))
    }
    out
  }

  # ---------------- global output on fully separated cells ----------------
  n <- nrow(data)
  gid_full <- if (length(margins) == 0L) {
    rep(1L, n)
  } else {
    data.table::frankv(data[, ..margins], ties.method = "dense")
  }
  idx_full_list <- split(seq_len(n), gid_full)
  n_full_cells <- length(idx_full_list)

  global_list <- vector("list", n_full_cells)
  for (g in seq_len(n_full_cells)) {
    idx <- idx_full_list[[g]]
    key_dt <- if (length(margins) > 0L) data[idx[1L], ..margins] else NULL
    df_cell <- data[idx]
    global_list[[g]] <- global_means_one_cell(df_cell, key_dt, idx)
  }
  global_out <- data.table::rbindlist(global_list, use.names = TRUE, fill = TRUE)

  # ---------------- fit-groups for trees ----------------
  gid_fit <- if (length(sep_margins) == 0L) {
    rep(1L, n)
  } else {
    data.table::frankv(data[, ..sep_margins], ties.method = "dense")
  }
  idx_fit_list <- split(seq_len(n), gid_fit)
  n_fit <- length(idx_fit_list)

  fit_objs   <- vector("list", n_fit)
  trees_list <- if (store_trees) vector("list", n_fit) else NULL

  for (g in seq_len(n_fit)) {
    idx <- idx_fit_list[[g]]
    df_group <- data[idx]
    key_dt <- if (length(sep_margins) > 0L) data[idx[1L], ..sep_margins] else NULL

    dirs <- vector("list", 2L)
    if (store_trees) trees_list[[g]] <- vector("list", 2L)

    for (train_s in c(1L, 2L)) {
      est_s <- if (train_s == 1L) 2L else 1L

      fit <- fit_one_tree_group(df_group, train_s)
      if (is.null(fit)) {
        dirs[[train_s]] <- NULL
        next
      }
      if (store_trees) trees_list[[g]][[train_s]] <- fit$tree

      leaf_all <- fit$leaf_all
      s_group <- as.integer(df_group[[sample_col]])
      score_group <- as.numeric(df_group[[scores_col]])
      w_group <- if (!is.null(weight_col)) as.numeric(df_group[[weight_col]]) else rep(1.0, nrow(df_group))
      w_group[!is.finite(w_group)] <- 0
      w_sandwich_group <- if (!is.null(sandwich_col)) as.numeric(df_group[[sandwich_col]]) else NA_real_
      cl_group <- if (!is.null(cluster_col)) df_group[[cluster_col]] else NULL

      dt0 <- data.table::data.table(
        rowid  = idx,
        leaf   = leaf_all,
        sample = s_group,
        score  = score_group,
        w      = w_group,
        w_sandwich = w_sandwich_group,
        arm    = if (!is.null(arm)) as.integer(df_group[[as.character(arm)]]) else NA_integer_,
        armw   = if (!is.null(arm_weight)) as.numeric(df_group[[as.character(arm_weight)]]) else NA_real_,
        infoz  = if (!is.null(infoz)) as.numeric(df_group[[as.character(infoz)]]) else NA_real_,
        infod  = if (!is.null(infod)) as.numeric(df_group[[as.character(infod)]]) else NA_real_
      )
      if (!is.null(cluster_col)) {
        dt0[, cl := as.integer(factor(cl_group, exclude = NULL))]
      } else {
        dt0[, cl := .I]
      }

      dt_train <- dt0[sample == train_s & !is.na(leaf)]

      train_leaf <- dt_train[, {
        G_here <- data.table::uniqueN(cl)
        N_here <- .N

        if (G_here < minsize || !utils::tail(arm_ok_prefix(arm, cl, armw, miness, infoz, infod, minvar), 1L)) {
          list(
            G = G_here,
            N = N_here,
            dof_rank = NA_real_,
            df = NA_real_,
            coef = NA_real_,
            stderr = NA_real_,
            t = NA_real_
          )
        } else {
          rank_adj <- df_charge(dfcost__, rowid)

          o <- crv1_mean(
            score = score,
            w = w,
            cl = cl,
            rank_adj = rank_adj,
            w_sandwich = if (!is.null(sandwich_col)) w_sandwich else NULL
          )

          list(
            G = o$G,
            N = o$N,
            dof_rank = rank_adj,
            df = o$df,
            coef = o$coef,
            stderr = o$se,
            t = o$t
          )
        }
      }, by = leaf]

      train_leaf[, `:=`(train = TRUE, sample = train_s)]
      train_leaf[, p.raw := p_from_t(t, df)]

      prom <- select_leaves_local(train_leaf[is.finite(t), .(leaf, t)])
      train_leaf <- add_key_cols(train_leaf, key_dt, margins)

      dirs[[train_s]] <- list(
        idx = idx,
        key_dt = key_dt,
        leaf_all = leaf_all,
        train_leaf = train_leaf,
        prom = as.integer(prom),
        fit_id = g,
        train_s = train_s,
        est_s = est_s
      )
    }

    fit_objs[[g]] <- dirs

    if (verbose && (g %% 25L == 0L)) {
      message(sprintf("CART_test: processed %d/%d fit groups", g, n_fit))
    }
  }

  # ---------------- collect locally screened candidate leaves ----------------
  leaf_rows <- list()
  all_leaf_rows <- list()
  lr <- 0L
  alr <- 0L

  for (g in seq_len(n_fit)) {
    for (train_s in c(1L, 2L)) {
      obj <- fit_objs[[g]][[train_s]]
      if (is.null(obj)) next

      tl_all <- data.table::copy(obj$train_leaf[is.finite(t)])
      if (nrow(tl_all) == 0L) next

      tl_all[, `:=`(
        fit_id = g,
        train_s = train_s,
        est_s = obj$est_s,
        fgk_keep = leaf %in% obj$prom
      )]

      all_leaf_rows[[alr <- alr + 1L]] <- tl_all

      if (length(obj$prom) == 0L) next

      tl <- data.table::copy(
        obj$train_leaf[leaf %in% obj$prom & is.finite(t)]
      )
      if (nrow(tl) == 0L) next

      tl[, `:=`(
        fit_id = g,
        train_s = train_s,
        est_s = obj$est_s,
        fgk_keep = TRUE
      )]

      leaf_rows[[lr <- lr + 1L]] <- tl
    }
  }

  if (length(all_leaf_rows) == 0L) {
    stop("Testing subset is empty: no finite training leaf statistics.")
  }

  leaf_tbl_all <- data.table::rbindlist(
    all_leaf_rows,
    use.names = TRUE,
    fill = TRUE
  )

  leaf_tbl_use <- if (screen == "fgk_relevant") {
    leaf_tbl_all
  } else {
    if (length(leaf_rows) == 0L) {
      stop("Testing subset is empty (after local screening).")
    }
    data.table::rbindlist(leaf_rows, use.names = TRUE, fill = TRUE)
  }

  if (nrow(leaf_tbl_use) == 0L) {
    stop("Testing subset is empty (after local screening).")
  }
  # ---------------- choose among selected margins ----------------
  choice_group_cols <- c(final_keep_margins)
  if (!select_sample) choice_group_cols <- c(choice_group_cols, "train_s")
  choice_group_cols <- unique(choice_group_cols)

  if (length(choice_group_cols) == 0L) {

    sel_tbl <- choose_group_selection(
      leaf_tbl_use[, .(fit_id, train_s, leaf, t, fgk_keep)]
    )[, .(
      best_fit_id,
      best_train_s,
      sel_leaves
    )]

  } else {

    sel_tbl <- leaf_tbl_use[
      ,
      choose_group_selection(.SD[, .(fit_id, train_s, leaf, t, fgk_keep)]),
      by = choice_group_cols
    ]

    key_row <- unique(leaf_tbl_use[, ..choice_group_cols])

    sel_tbl <- merge.data.table(
      key_row,
      sel_tbl,
      by = choice_group_cols,
      all.x = TRUE
    )
  }

  # ---------------- mark relevant train rows and build testing jobs ----------------
  train_rows <- list()
  tr_k <- 0L
  test_jobs <- list()
  tj_k <- 0L

  for (g in seq_len(n_fit)) {
    for (train_s in c(1L, 2L)) {
      obj <- fit_objs[[g]][[train_s]]
      if (is.null(obj)) next

      key_row <- data.table::data.table()
      if (length(final_keep_margins) > 0L && !is.null(obj$key_dt) && ncol(obj$key_dt) > 0L) {
        for (cc in final_keep_margins) {
          if (cc %in% names(obj$key_dt)) key_row[, (cc) := obj$key_dt[[cc]][1]]
        }
      }
      if (!select_sample) key_row[, train_s := train_s]

      if (length(choice_group_cols) == 0L) {
        sel_here <- sel_tbl
      } else {
        sel_here <- merge(
          key_row,
          sel_tbl,
          by = choice_group_cols,
          all.x = TRUE
        )
      }

      sel_leaves <- integer()
      chosen <- FALSE

      if (nrow(sel_here) > 0L) {
        sel_match <- sel_here[
          is.finite(best_fit_id) &
            is.finite(best_train_s) &
            best_fit_id == g &
            best_train_s == train_s
        ]

        if (nrow(sel_match) > 0L) {
          sel_leaves <- as.integer(unlist(sel_match$sel_leaves, use.names = FALSE))
          sel_leaves <- unique(sel_leaves)
          chosen <- length(sel_leaves) > 0L
        }
      }

      ## Deferred selection (ivtest(stack = FALSE)): test every locally screened candidate
      ## leaf; the choice among fit groups is made after all blocks are appended
      ## (finalize_deferred_selection_cart()).
      if (isTRUE(defer_selection)) {
        ts__ <- train_s
        sel_leaves <- unique(as.integer(leaf_tbl_use[fit_id == g & train_s == ts__, leaf]))
        chosen <- length(sel_leaves) > 0L
      }

      tl <- data.table::copy(obj$train_leaf)
      tl[, relevant := as.integer(leaf %in% sel_leaves)]
      train_rows[[tr_k <- tr_k + 1L]] <- tl

      if (chosen) {
        for (lf in sel_leaves) {
          job_dt <- data.table::data.table(
            fit_id   = g,
            train_s  = train_s,
            est_s    = obj$est_s,
            leaf     = as.integer(lf)
          )

          # margins kept in reported output
          for (cc in margins) {
            val <- NA
            if (!is.null(obj$key_dt) && cc %in% names(obj$key_dt)) val <- obj$key_dt[[cc]][1]
            job_dt[, (cc) := val]
          }

          # pooling key for final testing
          for (cc in final_keep_margins) {
            val <- NA
            if (!is.null(obj$key_dt) && cc %in% names(obj$key_dt)) {
              val <- obj$key_dt[[cc]][1]
            }
            job_dt[, (paste0(".pool_", cc)) := val]
          }

          # Leaf IDs are only meaningful within a fitted tree and training direction.
          # Never pool numeric leaf IDs across different trees.
          job_dt[, .pool_leaf := paste(g, train_s, as.integer(lf), sep = "_")]

          # CART_test never pools across sample halves.
          job_dt[, .pool_est_s := obj$est_s]

          test_jobs[[tj_k <- tj_k + 1L]] <- job_dt
        }
      }
    }
  }

  train_out <- data.table::rbindlist(train_rows, use.names = TRUE, fill = TRUE)

  jobs_dt <- data.table::rbindlist(test_jobs, use.names = TRUE, fill = TRUE)

  # ---------------- collapse testing jobs by selected tree/leaf/sample direction ----------------
  pool_cols <- grep("^\\.pool_", names(jobs_dt), value = TRUE)

  # ---------------- testing: one test per pooled job-group ----------------
  test_rows <- list()
  tt_k <- 0L

  if (length(pool_cols) == 0L) {
    unique_job_groups <- data.table::data.table(.dummy = 1L)
    jobs_dt[, .dummy := 1L]
    pool_cols <- ".dummy"
  } else {
    unique_job_groups <- unique(jobs_dt[, ..pool_cols])
  }

  for (jj in seq_len(nrow(unique_job_groups))) {
    key <- unique_job_groups[jj]

    sel_expr <- rep(TRUE, nrow(jobs_dt))
    for (cc in pool_cols) {
      v <- key[[cc]][1]
      if (is.na(v)) {
        sel_expr <- sel_expr & is.na(jobs_dt[[cc]])
      } else {
        sel_expr <- sel_expr & (jobs_dt[[cc]] == v)
      }
    }
    jobs_here <- jobs_dt[sel_expr]
    if (nrow(jobs_here) == 0L) next

    idx_keep_all <- integer()

    for (kk in seq_len(nrow(jobs_here))) {
      job <- jobs_here[kk]
      obj <- fit_objs[[job$fit_id]][[job$train_s]]

      idx <- obj$idx
      leaf_all <- obj$leaf_all

      keep_local <- which(
        svec[idx] == job$est_s &
          !is.na(leaf_all) &
          leaf_all == job$leaf
      )
      if (length(keep_local) == 0L) next

      idx_keep_all <- c(idx_keep_all, idx[keep_local])
    }

    idx_keep_all <- sort(unique(idx_keep_all))
    if (length(idx_keep_all) == 0L) next

    cl <- if (!is.null(cluster_col)) data[[cluster_col]][idx_keep_all] else NULL

    rank_adj <- df_charge(dfcost__, idx_keep_all)

    job_centered <- use_centering && all(as.logical(data[[center_col]][idx_keep_all]), na.rm = FALSE)

    if (isTRUE(job_centered)) {
      u <- as.numeric(data[[resid_outcome_col]])[idx_keep_all]
      v <- as.numeric(data[[resid_treat_col]])[idx_keep_all]
      sw <- if (!is.null(sample_weight_col)) as.numeric(data[[sample_weight_col]])[idx_keep_all] else rep(1.0, length(idx_keep_all))
      sw[!is.finite(sw)] <- 0

      o <- crv1_mean(
        u, cl = cl, rank_adj = rank_adj,
        center = TRUE, resid_treat = v, sample_weight = sw
      )
    } else {
      y <- as.numeric(data[[scores_col]])[idx_keep_all]
      w <- if (!is.null(weight_col)) as.numeric(data[[weight_col]])[idx_keep_all] else rep(1.0, length(idx_keep_all))
      w[!is.finite(w)] <- 0
      w_sandwich <- if (!is.null(sandwich_col)) as.numeric(data[[sandwich_col]])[idx_keep_all] else NULL

      if (isTRUE(can_recenter)) {
        o <- crv1_mean(
          y, w, cl, rank_adj = rank_adj, w_sandwich = w_sandwich,
          recenter_propensity = rp_mode, recenter_binary = recenter_binary,
          resid_treat = as.numeric(data[[resid_treat_col]])[idx_keep_all],
          resid_outcome = as.numeric(data[[resid_outcome_col]])[idx_keep_all],
          tau = as.numeric(data[[tau_col]])[idx_keep_all],
          v = as.numeric(data[[v_col]])[idx_keep_all]
        )
      } else {
        o <- crv1_mean(y, w, cl, rank_adj = rank_adj, w_sandwich = w_sandwich)
      }
    }

    sample_here <- unique(jobs_here$est_s)
    leaf_here   <- unique(jobs_here$leaf)

    rr <- data.table::data.table(
      train = FALSE,
      sample = if (length(sample_here) == 1L) as.integer(sample_here) else NA_integer_,
      leaf = if (length(leaf_here) == 1L) as.integer(leaf_here) else NA_integer_,
      G = o$G,
      N = o$N,
      dof_rank = rank_adj,
      df = o$df,
      coef = o$coef,
      stderr = o$se,
      t = o$t,
      p.raw = p_from_t(o$t, o$df),
      relevant = NA_integer_
    )

    # carry reported margins forward
    for (cc in margins) {
      vals <- unique(jobs_here[[cc]])
      vals <- vals[!is.na(vals)]
      rr[, (cc) := if (length(vals) == 1L) vals else NA]
    }

    test_rows[[tt_k <- tt_k + 1L]] <- rr
  }

  if (".dummy" %in% names(jobs_dt)) jobs_dt[, .dummy := NULL]

  if (length(test_rows) == 0L) stop("Testing subset is empty (after selection).")
  test_out <- data.table::rbindlist(test_rows, use.names = TRUE, fill = TRUE)

  results_out <- data.table::rbindlist(list(train_out, test_out), use.names = TRUE, fill = TRUE)
  if (!("relevant" %in% names(results_out))) results_out[, relevant := NA_integer_]
  results_out[train == FALSE, relevant := NA_integer_]
  data.table::setorder(results_out, train)
  if ("selected_local" %in% names(results_out)) {
    results_out[, selected_local := NULL]
  }

  front_cols <- c(
    intersect(margins, names(results_out)),
    intersect(sample_col, names(results_out)),
    intersect("leaf", names(results_out)),
    intersect("train", names(results_out))
  )

  other_cols <- setdiff(names(results_out), front_cols)
  data.table::setcolorder(results_out, c(front_cols, other_cols))

  out <- list(
    results = results_out,
    global  = global_out
  )
  if (store_trees) out$trees <- trees_list
  if (isTRUE(defer_selection)) out$leaf_candidates <- leaf_tbl_use
  out
}

weighted_quantile <- function(x, w = NULL, probs = c(0.25, 0.5, 0.75),
                              na.rm = TRUE,
                              interpolation = c("linear", "left", "right", "midpoint")) {
  interpolation <- match.arg(interpolation)

  # default: no weights -> equal weights
  if (is.null(w)) w <- rep(1, length(x))

  # basic checks
  if (length(x) != length(w)) stop("x and w must have the same length.")
  if (na.rm) {
    keep <- is.finite(x) & is.finite(w)
    x <- x[keep]; w <- w[keep]
  }
  if (any(w < 0)) stop("weights must be nonnegative.")
  if (!length(x)) return(rep(NA_real_, length(probs)))
  s <- ksum(w)
  if (s == 0) return(rep(NA_real_, length(probs)))

  # sort by x
  o <- order(x, na.last = NA)
  x <- x[o]; w <- w[o]

  # cumulative weight share in [0,1]
  cw <- kcumsum(w) / s

  # helper to get quantile for a single p
  get_q <- function(p) {
    if (p <= 0) return(x[1L])
    if (p >= 1) return(x[length(x)])

    # first index where cw >= p
    k <- which.max(cw >= p)  # same as min(which(cw >= p)) but faster
    if (cw[k] == p) {
      # exact hit: handle by interpolation rule
      if (interpolation == "left")      return(x[k])
      if (interpolation == "right")     return(x[k])
      if (interpolation == "midpoint") {
        j <- k
        while (j > 1L && cw[j - 1L] == cw[k]) j <- j - 1L
        i <- k
        while (i < length(x) && cw[i + 1L] == cw[k]) i <- i + 1L
        return((x[j] + x[i]) / 2)
      }
      return(x[k]) # linear or default on exact hit
    } else {
      # cw[k-1] < p < cw[k]
      if (k == 1L) return(x[1L])
      if (interpolation == "left")      return(x[k - 1L])
      if (interpolation == "right")     return(x[k])
      if (interpolation == "midpoint")  return((x[k - 1L] + x[k]) / 2)

      # linear interpolation in cumulative weight space
      w_below <- cw[k - 1L]
      w_above <- cw[k]
      t <- (p - w_below) / (w_above - w_below)
      return(x[k - 1L] + t * (x[k] - x[k - 1L]))
    }
  }

  # vectorize over probs
  res <- vapply(probs, get_q, numeric(1))
  names(res) <- paste0(probs)
  res
}

w_sd <- function(x, w = NULL, na.rm = TRUE, unbiased = FALSE) {
  if (is.null(w)) return(sd(x, na.rm = na.rm))

  if (na.rm) {
    keep <- is.finite(x) & is.finite(w)
    x <- x[keep]; w <- w[keep]
  }
  if (!length(x)) return(NA_real_)

  mu <- kwmean(x, w)
  sw_ <- ksum(w)
  v  <- ksum(w * (x - mu)^2) / sw_

  if (unbiased && sw_ > 1)
    v <- v * sw_ / (sw_ - 1)

  sqrt(v)
}




######### MAIN FOREST HELPERS ###############

# ========= Helper: Randomize into K folds =========
make_group_folds <- function(DT,
                             K = 10L,
                             cluster_name = NULL,
                             fold_col = "fold",
                             by_col = NULL,        # NULL = global; else within groups
                             strat_col = NULL,     # NULL = no stratification
                             diag_prefix = "cf_",
                             verbose = TRUE) {
  stopifnot(data.table::is.data.table(DT))
  stopifnot(is.numeric(K), length(K) == 1L, K >= 2)
  stopifnot(is.character(fold_col), length(fold_col) == 1L)

  if (!is.null(by_col)) {
    stopifnot(is.character(by_col), length(by_col) == 1L, by_col %in% names(DT))
  }
  if (!is.null(strat_col)) {
    stopifnot(is.character(strat_col), length(strat_col) == 1L, strat_col %in% names(DT))
  }
  if (!is.null(cluster_name)) {
    stopifnot(is.character(cluster_name), length(cluster_name) == 1L, cluster_name %in% names(DT))
  }

  if (!is.null(cluster_name) && !is.null(strat_col)) {
    stop("make_group_folds(): stratification and clustering cannot currently be used together.")
  }

  has_diag <- !is.null(diag_prefix)
  if (has_diag) {
    k_col <- paste0(diag_prefix, "K")
    g_col <- paste0(diag_prefix, "G")
    n_col <- paste0(diag_prefix, "n_ok")
  }

  # helper: create folds for one group
  make_one <- function(n, cl = NULL) {
    ok <- rep(TRUE, n)
    n_ok <- n
    fold <- rep(NA_integer_, n)

    if (!is.null(cl)) {
      ok <- ok & !is.na(cl)
      n_ok <- sum(ok)

      if (n_ok == 0L) {
        if (has_diag) return(list(fold, 0L, 0L, 0L))
        return(fold)
      }

      cl_ok <- cl[ok]
      ucl <- unique(cl_ok)
      G <- length(ucl)
      Kg <- as.integer(min(K, G))

      if (Kg < 2L) {
        fold[ok] <- 1L
        if (has_diag) return(list(fold, Kg, G, n_ok))
        return(fold)
      }

      fold_cl <- sample(rep_len(seq_len(Kg), G))
      fold[ok] <- as.integer(fold_cl[match(cl_ok, ucl)])

      if (has_diag) return(list(fold, Kg, G, n_ok))
      return(fold)
    }

    # no clustering
    if (n_ok == 0L) {
      if (has_diag) return(list(fold, 0L, NA_integer_, 0L))
      return(fold)
    }

    Kg <- as.integer(min(K, n_ok))
    if (Kg < 2L) {
      fold[ok] <- 1L
      if (has_diag) return(list(fold, Kg, NA_integer_, n_ok))
      return(fold)
    }

    fold[ok] <- as.integer(sample(rep_len(seq_len(Kg), n_ok)))

    if (has_diag) return(list(fold, Kg, NA_integer_, n_ok))
    fold
  }

  split_by <- c(by_col, strat_col)

  if (length(split_by) == 0L) {
    # ---------- GLOBAL SPLIT ----------
    n <- nrow(DT)
    cl <- if (!is.null(cluster_name)) DT[[cluster_name]] else NULL

    if (has_diag) {
      DT[, c(fold_col, k_col, g_col, n_col) := make_one(n, cl)]
    } else {
      DT[, (fold_col) := make_one(n, cl)]
    }

    if (verbose) {
      message(sprintf(
        "Cross-fitting folds: created '%s' with up to %d folds (global).",
        fold_col, K
      ))
    }

  } else {
    # ---------- WITHIN-BLOCK SPLIT ----------
    if (has_diag) {
      DT[, c(fold_col, k_col, g_col, n_col) := {
        cl <- if (!is.null(cluster_name)) get(cluster_name) else NULL
        make_one(.N, cl)
      }, by = split_by]
    } else {
      DT[, (fold_col) := {
        cl <- if (!is.null(cluster_name)) get(cluster_name) else NULL
        make_one(.N, cl)
      }, by = split_by]
    }

    if (verbose) {
      if (!is.null(by_col) && !is.null(strat_col)) {
        message(sprintf(
          "Cross-fitting folds: created '%s' with up to %d folds within '%s', stratified by '%s'.",
          fold_col, K, by_col, strat_col
        ))
      } else if (!is.null(by_col)) {
        message(sprintf(
          "Cross-fitting folds: created '%s' with up to %d folds within '%s'.",
          fold_col, K, by_col
        ))
      } else {
        message(sprintf(
          "Cross-fitting folds: created '%s' with up to %d folds stratified by '%s'.",
          fold_col, K, strat_col
        ))
      }
    }
  }

  invisible(DT)
}


# ========= Helper: Predict nuissance using regression-forest - cross-fit across sample parts =========
## Text progress bar over `n` steps with a title line; a no-op unless a title is
## given and there is more than one step.
make_progress <- function(title, n) {
  if (is.null(title) || n < 2L) {
    return(list(tick = function(k) invisible(NULL), close = function() invisible(NULL)))
  }
  cat(title, "\n", sep = "")
  pb <- utils::txtProgressBar(min = 0, max = n, style = 3)
  list(tick = function(k) utils::setTxtProgressBar(pb, k), close = function() close(pb))
}

crossfit_hat <- function(DT,
                         i = NULL,
                         y_name,
                         x_names,
                         margins = NULL,
                         weight_name = NULL,
                         cluster_name = NULL,       # forests subsample, and predict out-of-bag, by cluster
                         folds = NULL,              # NULL => OOB if mode = "within"
                         sample_name = "sample",
                         forest_opts = list(),
                         hat_suffix = ".hat",
                         hat_suffix_o = NULL,       # mode = "both" only: column for the other-half prediction
                         mode = c("within", "across", "both"),
                         verbose = FALSE,
                         progress_title = NULL) {

  stopifnot(data.table::is.data.table(DT))
  stopifnot(is.character(y_name), length(y_name) == 1L)
  stopifnot(is.character(x_names), length(x_names) >= 1L)
  stopifnot(is.character(sample_name), length(sample_name) == 1L)
  stopifnot(sample_name %in% names(DT))
  stopifnot(all(DT[[sample_name]] %in% c(1L, 2L)))

  mode <- match.arg(mode)
  ## predict() has its own `num.threads` (default: every core), so it gets the forests' setting
  n_threads <- forest_opts[["num.threads"]]

  if (!is.null(folds)) {
    stopifnot(is.character(folds), length(folds) == 1L, folds %in% names(DT))
  }

  if (is.null(i)) i <- DT[, .I]
  stopifnot(is.integer(i) || is.numeric(i))
  i <- as.integer(i)
  n_i <- length(i)
  if (n_i == 0L) return(invisible(DT))

  if (is.null(margins)) margins <- character()
  grp_cols <- as.character(margins)

  missing_cols <- setdiff(
    c(sample_name, y_name, x_names, grp_cols,
      if (!is.null(weight_name)) weight_name,
      if (!is.null(cluster_name)) cluster_name,
      if (!is.null(folds)) folds),
    names(DT)
  )
  if (length(missing_cols)) {
    stop("Missing columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  hat_col <- paste0(y_name, hat_suffix)
  if (!(hat_col %in% names(DT))) DT[, (hat_col) := NA_real_]

  ## mode = "both": ONE forest per outer half gives that half's own out-of-bag predictions
  ## (-> `hat_col`) and the predictions for the opposite half's rows (-> `hat_col_o`, i.e.
  ## what mode = "across" returns), instead of fitting each half's forest twice. Needs
  ## folds = NULL (out-of-bag). With `folds`, as in fit_models(): the own-half prediction
  ## comes from the inner folds within the half, the other-half prediction from the
  ## full-half forest.
  hat_col_o <- NULL
  if (mode == "both") {
    stopifnot(is.character(hat_suffix_o), length(hat_suffix_o) == 1L)
    hat_col_o <- paste0(y_name, hat_suffix_o)
    if (!(hat_col_o %in% names(DT))) DT[, (hat_col_o) := NA_real_]
  }

  X_all <- as.matrix(DT[i, ..x_names])

  rid_col <- ".__rid__"
  DT[i, (rid_col) := seq_len(n_i)]
  rid <- DT[[rid_col]]

  sample_all <- DT[[sample_name]]
  y_all <- as.numeric(DT[[y_name]])
  w_all <- if (!is.null(weight_name)) as.numeric(DT[[weight_name]]) else NULL
  f_all <- if (!is.null(folds)) DT[[folds]] else NULL
  ## Integer cluster ids, as in fit_models(): grf's `clusters=` requires numeric mode.
  cl_all <- if (!is.null(cluster_name)) as.integer(factor(DT[[cluster_name]], exclude = NULL)) else NULL
  one_cluster_fit <- FALSE

  ## `clusters=` of a forest trained on `idx`. With a single cluster grf returns no out-of-bag
  ## predictions; such a forest is fitted without clusters, with a warning.
  clusters_for <- function(idx) {
    if (is.null(cl_all)) return(NULL)
    cl <- cl_all[idx]
    if (data.table::uniqueN(cl) < 2L) {
      one_cluster_fit <<- TRUE
      return(NULL)
    }
    cl
  }

  preds_buf <- rep(NA_real_, n_i)
  preds_o_buf <- rep(NA_real_, n_i)

  fit_predict_idx <- function(idx_tr, idx_te) {
    n_te <- length(idx_te)
    preds <- rep(NA_real_, n_te)
    if (n_te == 0L) return(preds)

    n_tr <- length(idx_tr)
    if (n_tr == 0L) return(preds)

    y_tr <- y_all[idx_tr]
    w_tr <- if (is.null(w_all)) NULL else w_all[idx_tr]

    if (n_tr < 2L) {
      mu <- if (is.null(w_tr)) kmean(y_tr) else kwmean(y_tr, w_tr)
      preds[] <- mu
      return(preds)
    }

    y_fin <- y_tr[is.finite(y_tr)]
    if (length(y_fin) == 0L) return(preds)
    if (!any(y_fin != y_fin[1L])) {
      preds[] <- y_fin[1L]
      return(preds)
    }

    X_tr <- X_all[rid[idx_tr], , drop = FALSE]

    rf <- do.call(
      grf::regression_forest,
      c(
        list(
          X = X_tr,
          Y = y_tr,
          sample.weights = w_tr,
          clusters = clusters_for(idx_tr),
          compute.oob.predictions = FALSE
        ),
        forest_opts
      )
    )

    X_te <- X_all[rid[idx_te], , drop = FALSE]
    preds[] <- as.numeric(predict(rf, X_te, num.threads = n_threads)$predictions)
    preds
  }

  within_oob_idx <- function(idx_s) {
    n <- length(idx_s)
    p <- rep(NA_real_, n)
    if (n == 0L) return(p)

    y_s <- y_all[idx_s]
    w_s <- if (is.null(w_all)) NULL else w_all[idx_s]

    if (n < 2L) {
      mu <- if (is.null(w_s)) kmean(y_s) else kwmean(y_s, w_s)
      p[] <- mu
      return(p)
    }

    y_fin <- y_s[is.finite(y_s)]
    if (length(y_fin) == 0L) return(p)
    if (!any(y_fin != y_fin[1L])) {
      p[] <- y_fin[1L]
      return(p)
    }

    fit <- do.call(
      grf::regression_forest,
      c(
        list(
          X = X_all[rid[idx_s], , drop = FALSE],
          Y = y_s,
          sample.weights = w_s,
          clusters = clusters_for(idx_s),
          compute.oob.predictions = TRUE
        ),
        forest_opts
      )
    )

    p[] <- as.numeric(predict(fit, num.threads = n_threads)$predictions)
    p
  }

  ## One forest on `idx_s`: out-of-bag predictions for `idx_s` and predictions for `idx_te`.
  ## Degenerate cases follow within_oob_idx() / fit_predict_idx().
  fit_both_idx <- function(idx_s, idx_te) {
    n <- length(idx_s)
    oob <- rep(NA_real_, n)
    te <- rep(NA_real_, length(idx_te))
    if (n == 0L) return(list(oob = oob, te = te))

    y_s <- y_all[idx_s]
    w_s <- if (is.null(w_all)) NULL else w_all[idx_s]

    if (n < 2L) {
      mu <- if (is.null(w_s)) kmean(y_s) else kwmean(y_s, w_s)
      oob[] <- mu; te[] <- mu
      return(list(oob = oob, te = te))
    }

    y_fin <- y_s[is.finite(y_s)]
    if (length(y_fin) == 0L) return(list(oob = oob, te = te))
    if (!any(y_fin != y_fin[1L])) {
      oob[] <- y_fin[1L]; te[] <- y_fin[1L]
      return(list(oob = oob, te = te))
    }

    fit <- do.call(
      grf::regression_forest,
      c(
        list(
          X = X_all[rid[idx_s], , drop = FALSE],
          Y = y_s,
          sample.weights = w_s,
          clusters = clusters_for(idx_s),
          compute.oob.predictions = is.null(folds)
        ),
        forest_opts
      )
    )

    oob[] <- if (is.null(folds)) {
      as.numeric(predict(fit, num.threads = n_threads)$predictions)
    } else {
      within_pred_idx(idx_s)
    }
    if (length(idx_te)) {
      te[] <- as.numeric(predict(fit, X_all[rid[idx_te], , drop = FALSE],
                                num.threads = n_threads)$predictions)
    }
    list(oob = oob, te = te)
  }

  within_pred_idx <- function(idx_s) {
    n <- length(idx_s)
    if (n == 0L) return(numeric())

    f <- f_all[idx_s]

    if (data.table::uniqueN(f) < 2L) {
      return(within_oob_idx(idx_s))
    }

    pos_by_fold <- split(seq_len(n), f)

    p <- rep(NA_real_, n)
    tr_mask <- rep.int(TRUE, n)

    for (k in names(pos_by_fold)) {
      te_pos <- pos_by_fold[[k]]

      tr_mask[te_pos] <- FALSE
      tr_pos <- which(tr_mask)
      tr_mask[te_pos] <- TRUE

      idx_tr <- idx_s[tr_pos]
      idx_te <- idx_s[te_pos]

      if (length(idx_tr) < 2L) {
        y_tr <- y_all[idx_tr]
        w_tr <- if (is.null(w_all)) NULL else w_all[idx_tr]

        mu <- if (length(y_tr) == 0L) {
          NA_real_
        } else {
          if (is.null(w_tr)) kmean(y_tr) else kwmean(y_tr, w_tr)
        }

        p[te_pos] <- mu
      } else {
        p[te_pos] <- fit_predict_idx(idx_tr, idx_te)
      }
    }

    p
  }

  idx_all <- i

  if (length(grp_cols) == 0L) {
    group_list <- list(idx_all)
  } else {
    group_dt <- DT[i, ..grp_cols]
    gid <- data.table::frankv(group_dt, ties.method = "dense")
    group_list <- split(idx_all, gid)
  }

  pbar <- make_progress(progress_title, length(group_list))

  for (g in seq_along(group_list)) {
    idx_g <- group_list[[g]]
    if (length(idx_g) == 0L) next

    idx1 <- idx_g[sample_all[idx_g] == 1L]
    idx2 <- idx_g[sample_all[idx_g] == 2L]

    if (mode == "both") {
      if (length(idx1) > 0L) {
        b1 <- fit_both_idx(idx1, idx2)
        preds_buf[rid[idx1]] <- b1$oob
        if (length(idx2)) preds_o_buf[rid[idx2]] <- b1$te
      }
      if (length(idx2) > 0L) {
        b2 <- fit_both_idx(idx2, idx1)
        preds_buf[rid[idx2]] <- b2$oob
        if (length(idx1)) preds_o_buf[rid[idx1]] <- b2$te
      }

    } else if (mode == "across") {
      if (length(idx1) > 1L && length(idx2) > 0L) {
        preds_buf[rid[idx2]] <- fit_predict_idx(idx1, idx2)
      } else if (length(idx1) == 1L && length(idx2) > 0L) {
        preds_buf[rid[idx2]] <- y_all[idx1]
      }

      if (length(idx2) > 1L && length(idx1) > 0L) {
        preds_buf[rid[idx1]] <- fit_predict_idx(idx2, idx1)
      } else if (length(idx2) == 1L && length(idx1) > 0L) {
        preds_buf[rid[idx1]] <- y_all[idx2]
      }

    } else {
      if (is.null(folds)) {
        if (length(idx1) > 0L) preds_buf[rid[idx1]] <- within_oob_idx(idx1)
        if (length(idx2) > 0L) preds_buf[rid[idx2]] <- within_oob_idx(idx2)
      } else {
        if (length(idx1) > 0L) preds_buf[rid[idx1]] <- within_pred_idx(idx1)
        if (length(idx2) > 0L) preds_buf[rid[idx2]] <- within_pred_idx(idx2)
      }
    }

    if (verbose && (g %% 25L == 0L)) {
      message(sprintf("crossfit_hat: processed %d/%d groups", g, length(group_list)))
    }
    pbar$tick(g)
  }
  pbar$close()

  if (one_cluster_fit) {
    warning("A nuisance forest for '", y_name, "' had a single cluster to train on and was fitted without clusters: ",
            "its predictions use other rows of the same cluster.", call. = FALSE)
  }

  DT[i, (hat_col) := preds_buf]
  if (!is.null(hat_col_o)) DT[i, (hat_col_o) := preds_o_buf]
  DT[, (rid_col) := NULL]

  invisible(DT)
}

# ========= Helper: nuisance forest on one row per cell =========

## Weighted mean of `v` by group `g` (integer 1..G) with weights `w`; a group whose values are all equal
## gets that value exactly, and a group with zero total weight the unweighted mean. Non-finite values are
## left out; a group without any gets NA. Returns list(mean, differs).
cell_means <- function(v, w, g, G) {
  ok <- is.finite(v)
  gk <- g[ok]
  vk <- v[ok]
  wk <- w[ok]
  out <- rep(NA_real_, G)
  differs <- logical(G)
  if (!length(vk)) return(list(mean = out, differs = differs))
  first <- !duplicated(gk)
  present <- gk[first]
  firstval <- rep(NA_real_, G)
  firstval[present] <- vk[first]
  differs[unique(gk[vk != firstval[gk]])] <- TRUE
  sums <- rowsum(cbind(wk * vk, wk, vk, 1), gk, reorder = TRUE)
  idx <- as.integer(rownames(sums))
  wm <- ifelse(sums[, 2L] > 0, sums[, 1L] / sums[, 2L], sums[, 3L] / sums[, 4L])
  out[idx] <- wm
  const <- present[!differs[present]]
  out[const] <- firstval[const]
  list(mean = out, differs = differs)
}

## crossfit_hat() on one row per cell: cell of `level_name` x `margins` x sample half. The target and every
## feature enter as weighted cell means (row weights `weight_name`, 1 without), and the forest weights each
## cell by the sum of its row weights (rows with a finite target). For features that are constant within
## cells this is the same weighted least-squares problem as on the rows, while minimum node sizes count cells.
## Predictions are copied back to the rows. Folds and clusters must be constant within a cell. Returns a
## description of the cell table: `cells` (by margin) and `within` (share of each variable's weighted
## variation that is within cells, by margin).
crossfit_hat_level <- function(DT,
                               i = NULL,
                               y_name,
                               x_names,
                               level_name,
                               margins = NULL,
                               weight_name = NULL,
                               cluster_name = NULL,
                               folds = NULL,
                               sample_name = "sample",
                               forest_opts = list(),
                               hat_suffix = ".hat",
                               hat_suffix_o = NULL,
                               mode = c("within", "across", "both"),
                               progress_title = NULL) {
  stopifnot(data.table::is.data.table(DT), is.character(level_name), length(level_name) == 1L)
  mode <- match.arg(mode)
  if (is.null(i)) i <- DT[, .I]
  i <- as.integer(i)
  n_i <- length(i)
  if (n_i == 0L) return(invisible(NULL))
  margins <- as.character(margins %||% character())
  keys <- unique(c(level_name, margins, sample_name))

  key_dt <- DT[i, keys, with = FALSE]
  g <- data.table::frankv(key_dt, ties.method = "dense")
  g <- match(g, unique(g))                 # cells numbered by first appearance
  first <- !duplicated(g)
  G <- sum(first)
  w <- if (!is.null(weight_name)) as.numeric(DT[[weight_name]][i]) else rep(1, n_i)

  constant_in_cell <- function(col) {
    v <- DT[[col]][i]
    if (any(v != v[first][g], na.rm = TRUE)) {
      stop("`", col, "` varies within a cell of `Zlevel`.", call. = FALSE)
    }
  }
  for (col in c(cluster_name, folds)) constant_in_cell(col)

  cells <- key_dt[first]
  for (col in setdiff(c(cluster_name, folds), keys)) data.table::set(cells, j = col, value = DT[[col]][i][first])

  y <- as.numeric(DT[[y_name]][i])
  ym <- cell_means(y, w, g, G)
  W <- as.numeric(rowsum(w * is.finite(y), g, reorder = TRUE))
  data.table::set(cells, j = y_name, value = ym$mean)
  data.table::set(cells, j = "level_w__", value = W)

  W_all <- as.numeric(rowsum(w, g, reorder = TRUE))
  cell_margin <- if (length(margins)) data.table::frankv(cells[, margins, with = FALSE], ties.method = "dense") else rep(1L, G)
  row_margin <- cell_margin[g]
  n_margins <- max(cell_margin)
  ## share of the weighted variation of `v` (around its mean within the margin cell) that is within cells
  within_share <- function(v, vm) {
    ok <- is.finite(v)
    vapply(split(which(ok), factor(row_margin[ok], levels = seq_len(n_margins))), function(r) {
      total <- sum(w[r] * (v[r] - sum(w[r] * v[r]) / sum(w[r]))^2)
      if (!is.finite(total) || total <= 0) return(0)
      sum(w[r] * (v[r] - vm[g[r]])^2) / total
    }, numeric(1L))
  }
  within <- list(within_share(y, ym$mean))
  differs <- c(any(ym$differs))
  for (col in x_names) {
    v <- as.numeric(DT[[col]][i])
    xm <- cell_means(v, w, g, G)
    data.table::set(cells, j = col, value = xm$mean)
    within <- c(within, list(if (any(xm$differs)) within_share(v, xm$mean) else numeric(n_margins)))
  }

  crossfit_hat(cells, y_name = y_name, x_names = x_names, margins = if (length(margins)) margins else NULL,
               weight_name = "level_w__", cluster_name = cluster_name, folds = folds, sample_name = sample_name,
               forest_opts = forest_opts, hat_suffix = hat_suffix, hat_suffix_o = hat_suffix_o, mode = mode,
               progress_title = progress_title)

  for (suffix in c(hat_suffix, hat_suffix_o)) {
    col <- paste0(y_name, suffix)
    if (!(col %in% names(DT))) DT[, (col) := NA_real_]
    data.table::set(DT, i = i, j = col, value = cells[[col]][g])
  }

  rows_per_cell <- tabulate(g, G)
  margin_values <- if (length(margins)) cells[match(seq_len(n_margins), cell_margin), margins, with = FALSE] else NULL
  with_margins <- function(tab, id) if (is.null(margin_values)) tab else cbind(margin_values[id], tab)
  invisible(list(
    cells = data.table::rbindlist(lapply(seq_len(n_margins), function(m) {
      k <- cell_margin == m
      with_margins(data.table::data.table(cells = sum(k), effective_cells = sum(W_all[k])^2 / sum(W_all[k]^2),
                                          rows_min = min(rows_per_cell[k]), rows_median = as.numeric(stats::median(rows_per_cell[k])),
                                          rows_max = max(rows_per_cell[k])), m)
    })),
    within = data.table::rbindlist(Map(function(variable, share) {
      with_margins(data.table::data.table(variable = variable, within_share = as.numeric(share)), seq_len(n_margins))
    }, c("(target)", x_names), within))
  ))
}

leave_cluster_out_mean <- function(DT,
                                   y_name,
                                   cluster_name = NULL,
                                   by = NULL,
                                   out_name = paste0(y_name, ".hat"),
                                   weight_name = NULL) {
  stopifnot(data.table::is.data.table(DT))
  stopifnot(is.character(y_name), length(y_name) == 1L, y_name %in% names(DT))
  stopifnot(is.character(out_name), length(out_name) == 1L)

  by <- unique(as.character(by %||% character()))
  by <- by[by %in% names(DT)]

  if (!is.null(cluster_name)) {
    stopifnot(is.character(cluster_name), length(cluster_name) == 1L)
    stopifnot(cluster_name %in% names(DT))
  }

  if (!is.null(weight_name)) {
    stopifnot(is.character(weight_name), length(weight_name) == 1L)
    stopifnot(weight_name %in% names(DT))
  }

  if (!(out_name %in% names(DT))) {
    DT[, (out_name) := NA_real_]
  }

  cols <- unique(c(y_name, cluster_name, weight_name))

  DT[
    ,
    (out_name) := {
      y <- .SD[[y_name]]
      w <- if (!is.null(weight_name)) .SD[[weight_name]] else rep(1, .N)

      ok <- is.finite(y) & is.finite(w) & w > 0

      if (!any(ok)) {
        rep(NA_real_, .N)

      } else if (is.null(cluster_name)) {
        ## Leave-one-observation-out weighted mean.
        wy <- ifelse(ok, w * y, 0)
        ww <- ifelse(ok, w, 0)

        total_wy <- ksum(wy)
        total_w  <- ksum(ww)

        denom <- total_w - ww
        out <- (total_wy - wy) / denom
        out[!is.finite(out) | denom <= 0] <- total_wy / total_w
        out

      } else {
        ## Leave-one-cluster-out weighted mean.
        cl <- .SD[[cluster_name]]

        wy <- ifelse(ok, w * y, 0)
        ww <- ifelse(ok, w, 0)

        total_wy <- ksum(wy)
        total_w  <- ksum(ww)

        cluster_wy <- rowsum(wy, cl, reorder = FALSE)
        cluster_w  <- rowsum(ww, cl, reorder = FALSE)

        cl_key <- as.character(cl)
        denom <- total_w - as.numeric(cluster_w[cl_key, 1L])
        numer <- total_wy - as.numeric(cluster_wy[cl_key, 1L])

        out <- numer / denom
        out[!is.finite(out) | denom <= 0] <- total_wy / total_w
        out
      }
    },
    by = by,
    .SDcols = cols
  ]

  invisible(DT)
}


##VALIDATE IV FORMULA
split_top_pipe <- function(expr) {
  if (is.call(expr) && identical(expr[[1L]], as.name("|"))) {
    c(split_top_pipe(expr[[2L]]), list(expr[[3L]]))
  } else {
    list(expr)
  }
}

rebuild_pipe <- function(parts) {
  if (length(parts) == 0L) return(NULL)
  if (length(parts) == 1L) return(parts[[1L]])
  Reduce(function(a, b) call("|", a, b), parts)
}

parse_iv_formula <- function(fml) {
  fml <- if (inherits(fml, "formula")) {
    fml
  } else {
    stats::as.formula(fml, env = parent.frame())
  }

  env <- environment(fml)

  ## Handles R's nested parse of:
  ##   Y ~ X | D ~ Z
  ##   Y ~ X | fe | D ~ Z
  ## and one-sided versions:
  ##   ~ X | D ~ Z
  ##   ~ X | fe | D ~ Z
  ##
  ## R parses these roughly as:
  ##   (Y ~ X | D) ~ Z
  ##   (Y ~ X | fe | D) ~ Z
  if (length(fml) == 3L &&
      is.call(fml[[2L]]) &&
      identical(fml[[2L]][[1L]], as.name("~"))) {

    left_fml <- fml[[2L]]

    if (length(left_fml) == 3L) {
      has_lhs <- TRUE
      lhs <- left_fml[[2L]]
      left_rhs <- left_fml[[3L]]
    } else if (length(left_fml) == 2L) {
      has_lhs <- FALSE
      lhs <- NULL
      left_rhs <- left_fml[[2L]]
    } else {
      stop("Malformed nested formula.", call. = FALSE)
    }

    z_expr <- fml[[3L]]
    left_parts <- split_top_pipe(left_rhs)

    ## Last left part is endogenous variable D.
    ## Everything before it is the reduced-form RHS,
    ## including fixed effects if present.
    d_expr <- left_parts[[length(left_parts)]]
    rf_parts <- left_parts[-length(left_parts)]

    iv <- call("~", d_expr, z_expr)

    return(list(
      formula = fml,
      env = env,
      has_lhs = has_lhs,
      lhs = lhs,
      rf_parts = rf_parts,
      iv = iv
    ))
  }

  ## Normal parse, e.g. with parenthesized IV part:
  ##   Y ~ X | fe | (D ~ Z)
  has_lhs <- length(fml) == 3L

  lhs <- if (has_lhs) fml[[2L]] else NULL
  rhs <- if (has_lhs) fml[[3L]] else fml[[2L]]

  parts <- split_top_pipe(rhs)

  iv_flags <- vapply(
    parts,
    function(x) is.call(x) && identical(x[[1L]], as.name("~")),
    logical(1L)
  )

  iv <- if (any(iv_flags)) {
    parts[[tail(which(iv_flags), 1L)]]
  } else {
    NULL
  }

  rf_parts <- if (any(iv_flags)) {
    parts[!iv_flags]
  } else {
    parts
  }

  list(
    formula = fml,
    env = env,
    has_lhs = has_lhs,
    lhs = lhs,
    rf_parts = rf_parts,
    iv = iv
  )
}

validate_iv <- function(fml, data) {
  parsed <- parse_iv_formula(fml)

  errors <- character()

  lhs <- parsed$lhs
  rf_parts <- parsed$rf_parts
  iv <- parsed$iv
  env <- parsed$env
  has_lhs <- parsed$has_lhs

  Y <- if (has_lhs) all.vars(lhs) else NULL

  ## Several outcomes may be given as Y1 + Y2 (plain variable names only).
  if (has_lhs) {
    lhs_terms <- attr(stats::terms(stats::as.formula(call("~", lhs))), "term.labels")
    if (length(Y) < 1L || !identical(sort(unique(lhs_terms)), sort(unique(Y))) ||
        anyDuplicated(Y)) {
      errors <- c(errors, "If supplied, the outcome side must be one variable or several plain variables joined by +, e.g. Y1 + Y2.")
    }
  }

  if (is.null(iv)) {
    errors <- c(errors, "No IV part found. Expected an endogenous variable with instrument, e.g. D ~ Z.")
    D <- NULL
    Z <- NULL
  } else {
    D <- all.vars(iv[[2L]])
    Z <- all.vars(iv[[3L]])

    if (length(D) != 1L) {
      errors <- c(errors, "Exactly one endogenous variable is required.")
    }

    if (!is.symbol(iv[[2L]])) {
      errors <- c(errors, "The endogenous variable must be a bare non-empty variable name, e.g. D ~ Z.")
    }

    if (length(Z) < 1L) {
      errors <- c(errors, "At least one instrument is required.")
    }
  }

  if (length(rf_parts) == 0L) {
    errors <- c(errors, "No reduced-form RHS found before the IV part.")
    covars_expr <- NULL
    fe_expr <- NULL
  } else {
    covars_expr <- rf_parts[[1L]]
    fe_expr <- if (length(rf_parts) >= 2L) rf_parts[[2L]] else NULL
  }

  X <- if (!is.null(covars_expr)) {
    unique(all.vars(covars_expr))
  } else {
    character()
  }

  FE <- if (!is.null(fe_expr)) {
    unique(all.vars(fe_expr))
  } else {
    character()
  }

  variables <- unique(c(Y, X, FE, D, Z))
  missing <- setdiff(variables, names(data))

  if (length(missing)) {
    errors <- c(errors, paste("Missing variables:", paste(missing, collapse = ", ")))
  }

  if (length(errors)) {
    stop(paste(errors, collapse = "\n"), call. = FALSE)
  }

  rf_rhs_expr <- rebuild_pipe(rf_parts)

  reduced_form_rhs <- stats::as.formula(
    call("~", rf_rhs_expr),
    env = env
  )

  reduced_form_formula <- if (has_lhs) {
    stats::as.formula(
      call("~", lhs, rf_rhs_expr),
      env = env
    )
  } else {
    NULL
  }

  # New: formula containing only the main X part before the first pipe.
  # This is useful as the default for fml.Z/fml.Q and for forest features.
  X_formula <- if (!is.null(covars_expr)) {
    stats::as.formula(
      call("~", covars_expr),
      env = env
    )
  } else {
    NULL
  }

  # New: formula containing only the FE part, if present.
  FE_formula <- if (!is.null(fe_expr)) {
    stats::as.formula(
      call("~", fe_expr),
      env = env
    )
  } else {
    NULL
  }

  null_if_empty <- function(x) {
    if (is.null(x) || length(x) == 0L) NULL else x
  }

  list(
    ok = TRUE,
    errors = NULL,
    formula = parsed$formula,

    reduced_form_rhs = reduced_form_rhs,
    reduced_form_formula = reduced_form_formula,

    # New / important for the refactor
    X_expr = covars_expr,
    X_formula = X_formula,
    FE_expr = fe_expr,
    FE_formula = FE_formula,

    variables = null_if_empty(variables),
    X = null_if_empty(X),
    Y = null_if_empty(Y),
    D = null_if_empty(D),
    Z = null_if_empty(Z),
    FE = null_if_empty(FE),

    has_lhs = has_lhs,
    iv = iv
  )
}

feols_partial_out <- function(DT,
                              y,
                              rhs_expr = quote(1),
                              fe_expr = NULL,
                              by = NULL,
                              weight = NULL,
                              prefix = NULL,
                              keep = c("resid", "fitted", "both"),
                              fixest_opts = list()) {
  stopifnot(data.table::is.data.table(DT))
  stopifnot(all(y %in% names(DT)))

  keep <- match.arg(keep)

  by <- unique(as.character(by %||% character()))
  by <- by[by %in% names(DT)]

  ## Singleton/perfect-fit FE removal only affects reported SEs, not the
  ## fitted/residual values we actually use here ??? but it does silently
  ## shrink the row count `residuals()`/`fitted()` come back with. We only
  ## ever consume residuals/fitted from this fit, so default to keeping
  ## every row unless the caller explicitly asked for something else.
  fixest_opts <- utils::modifyList(list(fixef.rm = "none"), fixest_opts)

  rhs_txt <- if (is.null(rhs_expr) || identical(rhs_expr, quote(1))) {
    "1"
  } else {
    deparse1(rhs_expr)
  }

  has_fe <- !is.null(fe_expr)

  out <- data.table::data.table(
    y = y,
    resid = paste0(prefix %||% y, "_resid"),
    fitted = paste0(prefix %||% y, "_fitted")
  )

  if (keep %in% c("resid", "both")) {
    for (v in out$resid) DT[, (v) := NA_real_]
  }
  if (keep %in% c("fitted", "both")) {
    for (v in out$fitted) DT[, (v) := NA_real_]
  }

  # No FE and no RHS means residual = original, fitted = 0.
  # This is useful for the FWL path where there is nothing to partial out.
  if (!has_fe && rhs_txt == "1") {
    if (keep %in% c("resid", "both")) {
      for (j in seq_along(y)) {
        data.table::set(DT, j = out$resid[j], value = DT[[y[j]]])
      }
    }
    if (keep %in% c("fitted", "both")) {
      for (j in seq_along(y)) {
        DT[, (out$fitted[j]) := 0]
      }
    }

    return(list(
      resid = if (keep %in% c("resid", "both")) out$resid else NULL,
      fitted = if (keep %in% c("fitted", "both")) out$fitted else NULL,
      map = out
    ))
  }

  ## fixest >= 0.12 re-parses the formula LHS internally via str2lang(), which
  ## chokes on a non-syntactic name (e.g. the "__xf_raw_*" residualization
  ## columns) even when it is backtick-quoted in the formula text. Fit against
  ## a syntactic alias column instead, and copy the target values into it per
  ## fit. `alias_lhs` is chosen not to collide with any existing column or any
  ## variable entering the RHS / FE part.
  rhs_fe_vars <- unique(c(
    all.vars(rhs_expr),
    if (has_fe) all.vars(fe_expr) else character()
  ))
  alias_lhs <- "po_lhs_alias"
  while (alias_lhs %in% names(DT) || alias_lhs %in% rhs_fe_vars) {
    alias_lhs <- paste0(alias_lhs, "_")
  }

  fml_alias <- if (has_fe) {
    stats::as.formula(paste0(alias_lhs, " ~ ", rhs_txt, " | ", deparse1(fe_expr)))
  } else {
    stats::as.formula(paste0(alias_lhs, " ~ ", rhs_txt))
  }

  idx_list <- if (!length(by)) {
    list(seq_len(nrow(DT)))
  } else {
    DT[, .(idx = list(.I)), by = by]$idx
  }

  for (ii in idx_list) {
    dsub <- DT[ii]

    for (j in seq_along(y)) {
      lhs <- y[j]

      ## feols() drops any row with NA in a variable entering the formula
      ## (or a NA/non-positive weight) and returns residuals()/fitted()
      ## only for the rows it kept. Filter to those rows up front so the
      ## length lines up with what we assign back into DT.
      vars_needed <- intersect(c(lhs, rhs_fe_vars), names(dsub))
      keep_row <- stats::complete.cases(dsub[, ..vars_needed])
      if (!is.null(weight)) {
        keep_row <- keep_row & !is.na(dsub[[weight]]) & dsub[[weight]] > 0
      }

      dsub_j <- dsub[keep_row]
      ii_j   <- ii[keep_row]

      ## A constant outcome in this group (e.g. the constant outcome column in
      ## one block of seqtest's MWDY2) makes feols() stop with an error. Its
      ## fit is the constant itself and the residual is exactly 0 (all RHS
      ## and FE specifications here include an intercept).
      lhs_vals <- dsub_j[[lhs]]
      if (length(lhs_vals) > 0L && !anyNA(lhs_vals) && all(lhs_vals == lhs_vals[1L])) {
        if (keep %in% c("resid", "both")) DT[ii_j, (out$resid[j]) := 0]
        if (keep %in% c("fitted", "both")) DT[ii_j, (out$fitted[j]) := as.numeric(lhs_vals[1L])]
        next
      }

      data.table::set(dsub_j, j = alias_lhs, value = lhs_vals)

      args <- c(
        list(fml = fml_alias, data = dsub_j, notes = FALSE, warn = FALSE),
        fixest_opts
      )

      if (!is.null(weight)) {
        args$weights <- stats::as.formula(paste0("~", weight))
      }

      fit <- do.call(fixest::feols, args)

      ## With every regressor absorbed by the fixed effects (e.g. only a covariate that is constant
      ## within them) fixest returns a fit without coefficients or fitted values: the fit is then
      ## that of the fixed effects alone.
      if (has_fe && rhs_txt != "1" && is.null(fit$coefficients)) {
        args$fml <- stats::as.formula(paste0(alias_lhs, " ~ 1 | ", deparse1(fe_expr)))
        fit <- do.call(fixest::feols, args)
      }

      if (keep %in% c("resid", "both")) {
        DT[ii_j, (out$resid[j]) := as.numeric(stats::residuals(fit))]
      }

      if (keep %in% c("fitted", "both")) {
        DT[ii_j, (out$fitted[j]) := as.numeric(stats::fitted(fit))]
      }
    }
  }

  list(
    resid = if (keep %in% c("resid", "both")) out$resid else NULL,
    fitted = if (keep %in% c("fitted", "both")) out$fitted else NULL,
    map = out
  )
}

## ========= Helper: drop true FE singletons (reghdfe-style) =========
## An FE level with exactly one observation is perfectly explained by its
## own FE dummy, so it contributes nothing to ANY regressor's FE-adjusted
## coefficient -- this is regressor-agnostic, unlike drop_novar_Z_rows()
## below. Correia (2016) shows leaving these in (without a matching degrees-
## of-freedom correction) biases cluster-robust SEs downward; reghdfe's
## default (`keepsingletons = FALSE`) is to drop them, iterating under
## multiple FE dimensions since removing a singleton in one FE can create a
## new singleton in another.
##
## fixest already implements exactly this (iterative, multi-way-aware)
## algorithm via `fixef.rm = "singleton"`, so it is reused here rather than
## re-implemented: fit a throwaway regression of `placeholder_y` (any real
## numeric column already in `data` -- singleton status depends only on FE
## structure, never on the LHS values) on the FE alone, and read off which
## rows fixest itself decided to remove. Per fixest's own docs, "the
## coefficient estimates will remain the same [with or without this
## removal]; it only affects inference" -- so this is purely a degrees-of-
## freedom correction, dropped upfront here rather than left for downstream
## df logic (fe_rank()/fe_rank_adj) to infer on its own.
## No `weight` parameter: singleton status (fixef.rm = "singleton") is a
## purely structural property -- how many rows share a given FE level --
## and is unaffected by weights, confirmed empirically (identical output
## with weight = NULL, arbitrary positive weights, and near-zero weights on
## individual rows). Unlike drop_novar_Z_rows() below, which genuinely
## needs `weight` because feols_partial_out()'s residuals depend on it.
drop_fe_singletons <- function(data, fe_expr, placeholder_y) {
  lhs_q <- paste0("`", gsub("`", "``", placeholder_y), "`")
  fml <- stats::as.formula(paste0(lhs_q, " ~ 1 | ", deparse1(fe_expr)))

  ## fixest's documented value is the singular "singleton" (plural "singletons"
  ## is rejected outright by fixest >= 0.12).
  fit <- fixest::feols(fml, data = data, fixef.rm = "singleton", notes = FALSE, warn = FALSE)

  removed <- fit$obs_selection$obsRemoved
  if (is.null(removed)) integer() else -removed
}

## ========= Helper: drop rows with no within-FE variation in Z =========
## A row whose FE cell has zero residual Z variation is exactly zero-
## information for identifying gamma: in the classical FWL estimator its
## residualized Z is exactly 0, contributing nothing to either the
## numerator or denominator of the coefficient (or its variance) -- see
## ivtest()'s `drop_novar_Z` docs. In the semiparametric pipeline these
## rows are additionally the primary source of "conditional variance v(X)
## for continuous-Z rows" clip warnings (make_scores_vec()'s idx_linear
## branch): a variance model fit by pooling across FE cells inevitably
## leaks a small nonzero fitted deviation into a cell whose true variance is
## exactly zero, pushing the FE-mean-plus-forest-residual recombination
## across zero.
##
## Detected via feols_partial_out() -- the same residualization the rest of
## the pipeline already uses for Z -- rather than a raw per-group
## tabulation, so it generalizes to multi-way/interacted FE for free instead
## of only handling a single FE dimension. `tol` is a numerical-noise
## tolerance, not a magnitude threshold: a truly FE-constant Z has residual
## exactly 0 up to floating point, so this does not touch genuinely
## low-but-nonzero-variance cells (those are what `target = "overlap"`
## weighting is for, not a hard drop).
drop_novar_Z_rows <- function(data, Z, fe_expr, weight = NULL, tol = 1e-8) {
  po <- feols_partial_out(
    DT = data,
    y = Z,
    rhs_expr = quote(1),
    fe_expr = fe_expr,
    weight = weight,
    prefix = "__novarZ",
    keep = "resid"
  )

  ztilde <- data[[po$resid]]
  data[, (po$resid) := NULL]

  scale <- stats::sd(data[[Z]], na.rm = TRUE)
  if (!is.finite(scale) || scale <= 0) scale <- 1

  which(abs(ztilde) <= tol * scale)
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}


parse_one_sided_rhs <- function(fml, name) {
  if (is.null(fml)) return(NULL)

  if (!inherits(fml, "formula") || length(fml) != 2L) {
    stop(name, " must be a one-sided formula, e.g. ~ X1 + X2.", call. = FALSE)
  }

  fml[[2L]]
}

null_if_empty <- function(x) {
  if (is.null(x) || length(x) == 0L) NULL else x
}

make_safe_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}


## Nuisance with additive fixed effects, E[y | X, FE] = m(X) + effects with m a forest on X as it is
## (`FE.method = "iterate"`): the effects are fitted to y, then in each of `rounds` rounds the forest to y minus the
## effects and the effects again to y minus the forest prediction. The forest is the one used otherwise
## (crossfit_hat(), or crossfit_hat_level() with `level`); the effects are fitted within `by_fe` on the rows `i`,
## both sample halves together. Returns the fitted values on the rows `i`, the root weighted mean squared change in
## them in the last round relative to the standard deviation of the residual, and the cell table of the last round.
fe_forest_iterate <- function(DT, i, y_name, x_names, fe_expr, rounds, by_fe = NULL, weight = NULL,
                              fixest_opts = list(), level = NULL, margins = NULL, cluster = NULL, folds = NULL,
                              mode = "within", forest_opts = list(), progress_title = NULL) {
  i <- as.integer(i)
  n_i <- length(i)
  res_col <- paste0(y_name, ".it_res")
  hat_col <- paste0(res_col, ".sp_hat")
  w <- if (!is.null(weight)) as.numeric(DT[[weight]][i]) else rep(1, n_i)

  ## The fixed-effect step works on its own table of the rows `i`.
  cols <- unique(c(all.vars(fe_expr), by_fe, weight))
  cols <- cols[cols %in% names(DT)]
  sub <- DT[i, cols, with = FALSE]
  fe_fit <- function(v) {
    out <- rep(NA_real_, n_i)
    ok <- which(is.finite(v) & is.finite(w) & w > 0)
    if (!length(ok)) return(out)
    s <- sub[ok]
    data.table::set(s, j = "it_target__", value = v[ok])
    po <- feols_partial_out(DT = s, y = "it_target__", fe_expr = fe_expr, by = by_fe, weight = weight,
                            prefix = "it__", keep = "fitted", fixest_opts = fixest_opts)
    out[ok] <- s[[po$fitted]]
    out
  }

  y <- as.numeric(DT[[y_name]][i])
  effects <- fe_fit(y)
  hat <- effects
  change <- NA_real_
  level_info <- NULL
  data.table::set(DT, j = res_col, value = NA_real_)

  for (r in seq_len(rounds)) {
    data.table::set(DT, i = i, j = res_col, value = y - effects)
    data.table::set(DT, j = hat_col, value = NA_real_)
    rows <- i[is.finite(y - effects)]
    title <- if (!is.null(progress_title)) sprintf("%s (round %d of %d)", progress_title, r, rounds)
    if (is.null(level)) {
      crossfit_hat(DT, i = rows, y_name = res_col, x_names = x_names, folds = folds, margins = margins,
                   weight_name = weight, cluster_name = cluster, mode = mode, forest_opts = forest_opts,
                   hat_suffix = ".sp_hat", progress_title = title)
    } else {
      level_info <- crossfit_hat_level(DT, i = rows, y_name = res_col, x_names = x_names, level_name = level,
                                       folds = folds, margins = margins, weight_name = weight,
                                       cluster_name = cluster, mode = mode, forest_opts = forest_opts,
                                       hat_suffix = ".sp_hat", progress_title = title)
    }
    m <- DT[[hat_col]][i]
    effects <- fe_fit(y - m)
    new <- m + effects
    ok <- is.finite(new) & is.finite(hat) & is.finite(y) & w > 0
    if (any(ok)) {
      e <- y[ok] - new[ok]
      s <- sqrt(kwmean((e - kwmean(e, w[ok]))^2, w[ok]))
      change <- if (s > 0) sqrt(kwmean((new[ok] - hat[ok])^2, w[ok])) / s else NA_real_
    }
    hat <- new
  }

  for (cc in intersect(c(res_col, hat_col), names(DT))) data.table::set(DT, j = cc, value = NULL)
  list(hat = hat, change = change, level = level_info)
}

estimate_conditional_mean <- function(DT,
                                      y_name,
                                      x_expr,
                                      fe_expr = NULL,
                                      out_hat = paste0(y_name, ".hat"),
                                      out_hat_o = NULL,
                                      out_resid = NULL,
                                      by = NULL,
                                      sample_var = "sample",
                                      weight = NULL,
                                      cluster = NULL,
                                      parametric = FALSE,
                                      foldname = NULL,
                                      crossfit = NULL,
                                      crossfit_label = NULL,
                                      forest_opts = list(),
                                      fixest_opts = list(),
                                      x_names = NULL,
                                      x_prefix = "__x",
                                      keep_x = FALSE,
                                      return_residual = FALSE,
                                      partial_out_y_fe = TRUE,
                                      i = NULL,
                                      progress_title = NULL,
                                      level = NULL,
                                      fe_method = c("demean", "iterate"),
                                      fe_rounds = 5L) {
  stopifnot(data.table::is.data.table(DT))
  stopifnot(y_name %in% names(DT))
  fe_method <- match.arg(fe_method)

  by <- unique(as.character(by %||% character()))
  by <- by[by %in% names(DT)]

  if (!is.null(sample_var)) {
    stopifnot(is.character(sample_var), length(sample_var) == 1L)
    if (!(sample_var %in% names(DT))) {
      stop("`sample_var` not found in `DT`: ", sample_var, call. = FALSE)
    }
  }

  by_fe <- by
  by_sp <- unique(c(sample_var, by))
  by_sp <- by_sp[by_sp %in% names(DT)]

  has_FE <- !is.null(fe_expr)
  has_X_expr <- !is.null(x_expr) && !identical(x_expr, quote(1))

  if (is.null(i)) {
    i <- seq_len(nrow(DT))
  }

  X_info <- NULL
  level_info <- NULL
  iteration <- NULL
  ## `iterate`: the forest takes X as it is, so `x_names`, when given, must name such columns.
  iterate <- fe_method == "iterate" && !isTRUE(parametric) && has_FE && isTRUE(partial_out_y_fe)

  ## X residualization is full-sample within by_fe, not by sample half.
  if (!isTRUE(parametric) && has_X_expr && is.null(x_names)) {
    X_info <- make_X_residualized_from_FE(
      DT = DT,
      x_expr = x_expr,
      fe_expr = fe_expr,
      prefix = x_prefix,
      by = by_fe,
      weight = weight,
      fixest_opts = fixest_opts,
      features = if (iterate) "levels" else "nuisance"
    )

    x_names <- X_info$x_names
  }

  has_X <- !is.null(x_names) && length(x_names) > 0L

  ## `out_hat_o`: additionally return, for each row, the prediction from the forest trained on
  ## the OPPOSITE outer sample half (what crossfit "across" gives), from the same single forest
  ## per half that yields the out-of-bag `out_hat`. Forest path with covariates, out-of-bag only.
  if (!is.null(out_hat_o)) {
    if (isTRUE(parametric) || !(has_X || (has_X_expr && has_FE))) {
      stop("`out_hat_o` requires parametric = FALSE and covariates.", call. = FALSE)
    }
    if (iterate) stop("`out_hat_o` is not available with `fe_method = \"iterate\"`.", call. = FALSE)
  }
  iterate <- iterate && has_X

  if (isTRUE(parametric)) {

    ## ivtest documents that X may contain the same variable(s) as FE
    ## (heterogeneity search on an FE dimension, e.g. an "ordered" FE offered
    ## to fml.C/fml.Q) -- make_X_residualized_from_FE() handles this for the
    ## parametric = FALSE / forest path (raw search features), but a linear fit has
    ## no analogous role for such a term: a covariate identical to (or built
    ## only from) an FE variable is exactly collinear with that FE's own
    ## dummies, has a structurally unidentified coefficient, and feols() can
    ## return a fit with coef(fit) = NULL and 0-length fitted()/residuals()
    ## for it instead of erroring (observed with a bare FE-dimension name,
    ## e.g. `year`, entered as X while `year` is also in `fml`'s FE term) --
    ## breaking the DT[ii_j, ...] assignment below. Drop any top-level
    ## additive term of x_expr whose variables are entirely FE variables
    ## before fitting; this changes nothing about the fit (the term's whole
    ## linear contribution is already exactly absorbed by the FE).
    x_expr_lin <- x_expr
    if (has_X_expr && has_FE) {
      fe_vars <- all.vars(fe_expr)
      term_labels <- attr(stats::terms(stats::as.formula(call("~", x_expr))), "term.labels")
      keep_labels <- term_labels[vapply(term_labels, function(tl) {
        tv <- all.vars(str2lang(tl))
        length(tv) == 0L || !all(tv %in% fe_vars)
      }, logical(1L))]
      x_expr_lin <- if (length(keep_labels) == 0L) quote(1) else str2lang(paste(keep_labels, collapse = " + "))
    }
    has_X_expr_lin <- has_X_expr && !identical(x_expr_lin, quote(1))

    if (has_X_expr_lin || has_FE) {
      po <- feols_partial_out(
        DT = DT,
        y = y_name,
        rhs_expr = if (has_X_expr_lin) x_expr_lin else quote(1),
        fe_expr = fe_expr,
        by = by_fe,
        weight = weight,
        prefix = y_name,
        keep = "fitted",
        fixest_opts = fixest_opts
      )

      DT[i, (out_hat) := .SD[[po$fitted]], .SDcols = po$fitted]

    } else {
      leave_cluster_out_mean(
        DT = DT,
        y_name = y_name,
        cluster_name = cluster,
        by = by_sp,
        out_name = out_hat,
        weight_name = weight
      )
    }

  } else if (iterate) {

    across <- !is.null(crossfit_label) && crossfit_label %in% crossfit && is.null(foldname)
    it <- fe_forest_iterate(
      DT, i = i, y_name = y_name, x_names = x_names, fe_expr = fe_expr, rounds = fe_rounds, by_fe = by_fe,
      weight = weight, fixest_opts = fixest_opts, level = level, margins = if (across) by else by_sp,
      cluster = cluster, folds = foldname, mode = if (across) "across" else "within", forest_opts = forest_opts,
      progress_title = progress_title
    )
    val <- it$hat
    DT[i, (out_hat) := val]
    level_info <- it$level
    iteration <- data.table::data.table(rounds = as.integer(fe_rounds), change = it$change)

  } else {

    if (isTRUE(partial_out_y_fe)) {
      po <- feols_partial_out(
        DT = DT,
        y = y_name,
        rhs_expr = quote(1),
        fe_expr = fe_expr,
        by = by_fe,
        weight = weight,
        prefix = y_name,
        keep = "both",
        fixest_opts = fixest_opts
      )

      y_for_rf <- po$resid
      y_fehat <- po$fitted

    } else {
      y_for_rf <- y_name
      y_fehat <- NULL
    }

    y_sp_hat <- paste0(y_name, ".sp_hat")

    if (has_X) {
      ## crossfit_hat()'s `margins` controls how it groups its internal
      ## computation. For mode = "within" that should include sample_var
      ## (the OOB/inner-fold fit is legitimately done separately per sample
      ## half). For mode = "across" it must NOT include sample_var: the
      ## across-mode logic itself needs both halves visible in the same
      ## group to fit on one and predict the other -- pre-splitting by
      ## sample_var here means every group only ever contains one side of
      ## that split, so neither the "fit half 1, predict half 2" branch nor
      ## its reverse can ever fire, and the resulting hat column comes back
      ## entirely NA.
      xfit_mode <- ifelse(
        (!is.null(crossfit_label) &&
           crossfit_label %in% crossfit &&
           is.null(foldname)),
        "across",
        "within"
      )
      ## "both" (out_hat_o) also needs both halves in the same group, like "across".
      if (!is.null(out_hat_o)) xfit_mode <- "both"

      margins_xfit <- if (xfit_mode %in% c("across", "both")) by else by_sp
      suffix_o <- if (!is.null(out_hat_o)) ".sp_hat_o" else NULL

      ## `level`: the same forests on one row per cell (see crossfit_hat_level()).
      if (is.null(level)) {
        crossfit_hat(
          DT,
          i = i,
          y_name = y_for_rf,
          x_names = x_names,
          folds = foldname,
          margins = margins_xfit,
          weight_name = weight,
          cluster_name = cluster,
          mode = xfit_mode,
          forest_opts = forest_opts,
          hat_suffix = ".sp_hat",
          hat_suffix_o = suffix_o,
          progress_title = progress_title
        )
      } else {
        level_info <- crossfit_hat_level(
          DT,
          i = i,
          y_name = y_for_rf,
          x_names = x_names,
          level_name = level,
          folds = foldname,
          margins = margins_xfit,
          weight_name = weight,
          cluster_name = cluster,
          mode = xfit_mode,
          forest_opts = forest_opts,
          hat_suffix = ".sp_hat",
          hat_suffix_o = suffix_o,
          progress_title = progress_title
        )
      }

      DT[i, (y_sp_hat) := .SD[[paste0(y_for_rf, ".sp_hat")]],
         .SDcols = paste0(y_for_rf, ".sp_hat")]
      if (!is.null(out_hat_o)) {
        y_sp_hat_o <- paste0(y_name, ".sp_hat_o")
        DT[i, (y_sp_hat_o) := .SD[[paste0(y_for_rf, ".sp_hat_o")]],
           .SDcols = paste0(y_for_rf, ".sp_hat_o")]
      }

    } else if (has_FE && isTRUE(partial_out_y_fe)) {
      DT[i, (y_sp_hat) := 0]

    } else if (has_FE && !isTRUE(partial_out_y_fe)) {
      po_fe <- feols_partial_out(
        DT = DT,
        y = y_name,
        rhs_expr = quote(1),
        fe_expr = fe_expr,
        by = by_fe,
        weight = weight,
        prefix = paste0(y_name, "_feonly"),
        keep = "fitted",
        fixest_opts = fixest_opts
      )

      DT[i, (y_sp_hat) := .SD[[po_fe$fitted]], .SDcols = po_fe$fitted]

    } else {
      leave_cluster_out_mean(
        DT = DT,
        y_name = y_for_rf,
        cluster_name = cluster,
        by = by_sp,
        out_name = y_sp_hat,
        weight_name = weight
      )
    }

    if (isTRUE(partial_out_y_fe)) {
      DT[i, (out_hat) := .SD[[y_fehat]] + .SD[[y_sp_hat]],
         .SDcols = c(y_fehat, y_sp_hat)]
      if (!is.null(out_hat_o) && has_X) {
        DT[i, (out_hat_o) := .SD[[y_fehat]] + .SD[[y_sp_hat_o]],
           .SDcols = c(y_fehat, y_sp_hat_o)]
      }
    } else {
      DT[i, (out_hat) := .SD[[y_sp_hat]], .SDcols = y_sp_hat]
      if (!is.null(out_hat_o) && has_X) DT[i, (out_hat_o) := .SD[[y_sp_hat_o]], .SDcols = y_sp_hat_o]
    }
    ## No covariate left after the fixed effects absorbed them all: the fit is that of the fixed
    ## effects, the same for both sample halves.
    if (!is.null(out_hat_o) && !has_X) DT[i, (out_hat_o) := .SD[[out_hat]], .SDcols = out_hat]
  }

  if (isTRUE(return_residual)) {
    if (is.null(out_resid)) {
      out_resid <- paste0(y_name, ".res")
    }

    DT[i, (out_resid) := .SD[[y_name]] - .SD[[out_hat]],
       .SDcols = c(y_name, out_hat)]
  }

  if (!isTRUE(keep_x) && !is.null(X_info$x_names)) {
    drop_x <- X_info$x_names[X_info$x_names %in% names(DT)]
    if (length(drop_x)) DT[, (drop_x) := NULL]
  }

  list(
    hat = out_hat,
    resid = if (isTRUE(return_residual)) out_resid else NULL,
    x_names = x_names,
    x_info = X_info,
    level = level_info,
    iteration = iteration
  )
}

## data.table gives a table a fixed number of spare column slots (option datatable.alloccol, 1024). A function that
## adds a column to a table with none left works on a new table, and its caller never sees the column. The nuisance
## steps add model-matrix and residualized covariate columns to ivtest()'s table from inside other functions, so
## ivtest() reserves slots according to the width of the covariate formulas. Returns the number of columns the
## right-hand sides in the list `x_exprs` expand to.
count_model_columns <- function(data, x_exprs, env = parent.frame()) {
  x_exprs <- unique(Filter(function(x) !is.null(x) && !identical(x, quote(1)), x_exprs))
  sum(vapply(x_exprs, function(x) ncol(stats::model.matrix(stats::as.formula(call("~", x), env = env), data = data)),
             integer(1L)))
}

## TRUE if the fixed effects absorb the column `col` on the rows `idx`, i.e. its residual `resid` on
## them is numerical noise: a covariate that is constant within a fixed effect (a state characteristic
## with state effects) or a sum of such parts. The residual of such a column is not exactly zero, and
## a forest, which only uses the ordering of a feature, would split on the noise. Constancy within one
## fixed-effect term is checked exactly. Sums over several terms and varying slopes show up as a small
## residual, which is recomputed with a tight convergence tolerance because fixest's default can
## leave a residual of order 1e-5 of the column's variation when the fixed effects are weakly
## connected.
fe_absorbs <- function(DT, col, resid, idx, fe_expr, weight = NULL, fixest_opts = list()) {
  if (!is.null(weight)) idx <- idx[which(DT[[weight]][idx] > 0)]
  x <- DT[[col]][idx]
  r <- DT[[resid]][idx]
  ok <- is.finite(x) & is.finite(r)
  idx <- idx[ok]; x <- x[ok]; r <- r[ok]
  if (!length(x) || all(x == x[1L])) return(TRUE)

  fe_terms <- list()
  rest <- fe_expr
  while (is.call(rest) && identical(rest[[1L]], as.name("+")) && length(rest) == 3L) {
    fe_terms <- c(fe_terms, rest[[3L]])
    rest <- rest[[2L]]
  }
  for (tm in c(fe_terms, rest)) {
    ## Only plain variables and `^` interactions: a function of a variable may group more coarsely.
    if (!all(all.names(tm) %in% c("^", all.vars(tm)))) next
    fe_vars <- all.vars(tm)
    grp <- data.table::frankv(DT[idx, fe_vars, with = FALSE], ties.method = "dense")
    if (all(x == x[match(grp, grp)])) return(TRUE)
  }

  total <- sum((x - mean(x))^2)
  if (!(sum(r^2) < 1e-6 * total)) return(FALSE)
  tight <- data.table::copy(DT[idx, unique(c(col, all.vars(fe_expr), weight)), with = FALSE])
  po <- feols_partial_out(
    DT = tight, y = col, fe_expr = fe_expr, weight = weight, prefix = "__absorbed", keep = "resid",
    fixest_opts = utils::modifyList(fixest_opts, list(fixef.tol = 1e-11, fixef.iter = 100000L))
  )
  sum(tight[[po$resid]]^2, na.rm = TRUE) < 1e-12 * total
}

make_X_residualized_from_FE <- function(DT,
                                        x_expr,
                                        fe_expr = NULL,
                                        prefix = "__x",
                                        by = NULL,
                                        weight = NULL,
                                        fixest_opts = list(),
                                        features = c("nuisance", "raw", "residualized", "both", "levels")) {
  stopifnot(data.table::is.data.table(DT))
  features <- match.arg(features)

  empty_ret <- function() list(
    x_names = NULL, raw_names = NULL, resid_names = NULL,
    clean_names = NULL, has_FE = !is.null(fe_expr), n_raw = 0L
  )

  if (is.null(x_expr) || identical(x_expr, quote(1))) return(empty_ret())

  by <- unique(as.character(by %||% character()))
  by <- by[by %in% names(DT)]

  ## 1. Build raw model matrix from formula RHS. Keep the term -> column map
  ## (`assign`) so we can tell which columns come from a variable that is
  ## also in the FE part.
  fml_x <- stats::as.formula(
    call("~", x_expr),
    env = parent.frame()
  )

  mm_full     <- stats::model.matrix(fml_x, data = DT)
  assign_full <- attr(mm_full, "assign")
  term_labels <- attr(stats::terms(fml_x), "term.labels")

  keep_col <- colnames(mm_full) != "(Intercept)"
  mm       <- mm_full[, keep_col, drop = FALSE]
  col_term <- assign_full[keep_col]     # 1-based index into term_labels, per column

  if (ncol(mm) == 0L) return(empty_ret())

  ## `clean_names` is the un-prefixed, human-readable counterpart of
  ## raw_names/resid_names below (same make.names() call, so always aligned
  ## 1-1 with x_names regardless of which of the two is in effect) -- kept
  ## around so callers can label output (e.g. Xmeans/Xmeans_all/XSD) with
  ## the original covariate names instead of the internal `__xf_*` ones.
  ## model.matrix() column names for a factor term include the factor's own
  ## levels verbatim (e.g. a town or region name), which can contain non-ASCII
  ## characters; make.names() calls into the C-level multibyte-string decoder,
  ## which errors ("invalid multibyte string") whenever the session locale's
  ## character encoding (LC_CTYPE) doesn't match how those bytes were encoded
  ## -- observed with accented Italian place names under a "C" locale session.
  ## Transliterating to plain ASCII first sidesteps the encoding mismatch
  ## entirely (these are internal column labels, not user-facing output, so
  ## losing diacritics here is harmless) instead of requiring every caller's
  ## process locale to agree with the data's encoding.
  mm_colnames <- tryCatch({
    nm <- enc2utf8(colnames(mm))
    iconv(nm, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "byte")
  }, error = function(e) colnames(mm))
  mm_colnames[is.na(mm_colnames)] <- colnames(mm)[is.na(mm_colnames)]
  clean_names <- make.names(mm_colnames, unique = TRUE)

  raw_names <- paste0(prefix, "_raw_", clean_names)
  mm_dt <- data.table::as.data.table(mm)
  data.table::setnames(mm_dt, raw_names)
  DT[, (raw_names) := mm_dt]

  ## 2. If no FE, raw model-matrix columns ARE the forest features.
  if (is.null(fe_expr)) {
    return(list(
      x_names = raw_names,
      raw_names = raw_names,
      resid_names = raw_names,
      clean_names = clean_names,
      has_FE = FALSE,
      n_raw = 0L
    ))
  }

  ## The raw columns as they are, for a heterogeneity search on the covariates' own values.
  if (features == "raw") {
    return(list(
      x_names = raw_names,
      raw_names = raw_names,
      resid_names = raw_names,
      clean_names = clean_names,
      has_FE = TRUE,
      n_raw = length(raw_names)
    ))
  }

  ## Which columns come from a term whose variables are ALL fixed effects?
  ## Residualizing an FE indicator (or the FE itself) on its own FE gives
  ## exactly zero, so such a column cannot be residualized. A search
  ## (`features` other than "nuisance") keeps it raw: the causal forest can
  ## then split on FE level while Y, D and Z are still fully residualized on
  ## the whole FE elsewhere for identification. Nuisance forests should not
  ## see the raw FE (already handled by the FE-mean construction), and the
  ## column is dropped for them.
  fe_vars <- all.vars(fe_expr)
  is_fe_col <- vapply(col_term, function(ti) {
    if (is.na(ti) || ti < 1L || ti > length(term_labels)) return(FALSE)
    tv <- all.vars(str2lang(term_labels[ti]))
    length(tv) > 0L && all(tv %in% fe_vars)
  }, logical(1L))

  ## 3. Residualize the non-FE columns. With "both" the search gets every
  ## column raw as well, and the residualized one is labelled `<name>.res`.
  res_labels <- if (features == "both") {
    utils::tail(make.unique(c(clean_names, paste0(clean_names, ".res"))), length(clean_names))
  } else {
    clean_names
  }
  resid_names <- paste0(prefix, "_res_", res_labels)
  x_names <- character(0)
  x_labels <- character(0)
  groups <- if (!length(by)) list(seq_len(nrow(DT))) else DT[, .(idx = list(.I)), by = by]$idx

  for (jj in seq_along(raw_names)) {
    if (features == "both") {
      x_names <- c(x_names, raw_names[jj])
      x_labels <- c(x_labels, clean_names[jj])
    }

    absorbed <- is_fe_col[jj]
    if (!absorbed) {
      out_j <- resid_names[jj]
      po <- feols_partial_out(
        DT = DT,
        y = raw_names[jj],
        rhs_expr = quote(1),
        fe_expr = fe_expr,
        by = by,
        weight = weight,
        prefix = out_j,
        keep = "resid",
        fixest_opts = fixest_opts
      )
      if (!identical(po$resid, out_j)) {
        DT[, (out_j) := get(po$resid)]
      }

      ## A column the fixed effects absorb is treated like a column built from
      ## fixed effects only. If they absorb it in some `by` groups only, its
      ## residual there is set to exactly zero.
      in_group <- vapply(groups, function(ii) {
        fe_absorbs(DT, raw_names[jj], out_j, ii, fe_expr, weight, fixest_opts)
      }, logical(1L))
      absorbed <- all(in_group)
      if (features == "levels") {
        ## The residual only served to find absorbed columns; the nuisance forest of
        ## `FE.method = "iterate"` takes the column as it is.
        for (cc in intersect(unique(c(out_j, po$resid)), names(DT))) data.table::set(DT, j = cc, value = NULL)
        if (!absorbed) {
          x_names <- c(x_names, raw_names[jj])
          x_labels <- c(x_labels, clean_names[jj])
        }
      } else if (absorbed) {
        DT[, (out_j) := NULL]
      } else {
        if (any(in_group)) data.table::set(DT, i = unlist(groups[in_group]), j = out_j, value = 0)
        x_names <- c(x_names, out_j)
        x_labels <- c(x_labels, res_labels[jj])
      }
    }

    if (absorbed && features == "residualized") {
      x_names <- c(x_names, raw_names[jj])
      x_labels <- c(x_labels, clean_names[jj])
    }
  }

  ## Drop the raw model-matrix columns that are not used as features.
  drop_raw <- setdiff(raw_names, x_names)
  drop_raw <- drop_raw[drop_raw %in% names(DT)]
  if (length(drop_raw)) DT[, (drop_raw) := NULL]

  ## `clean_names` is aligned 1-1 with x_names, for the rename-back in
  ## ivtest().
  list(
    x_names = x_names,
    raw_names = raw_names,
    resid_names = resid_names,
    clean_names = x_labels,
    has_FE = TRUE,
    n_raw = sum(x_names %in% raw_names)
  )
}

## Validate a nuisance quantity used as a denominator/probability, then clip.
## Structurally invalid values (propensity outside [0,1], variance below 0)
## indicate nuisance misspecification -- these warn distinctly (naming the
## hard bound crossed) rather than failing outright, since a handful of
## boundary-crossing rows out of many is often finite-sample/extreme-draw
## noise rather than a systematically broken model, and a hard stop discards
## every other row's valid result along with the bad ones. Values merely
## close to a valid boundary (inside [hard_lower, hard_upper] but outside
## [floor, ceiling]) get their own, separately-worded warning, so the two
## severities are never conflated in the message.
validate_and_clip <- function(x, floor = NULL, ceiling = NULL,
                              hard_lower = NULL, hard_upper = NULL,
                              label = "value") {
  invalid <- rep(FALSE, length(x))

  if (!is.null(hard_lower)) {
    bad <- is.finite(x) & x < hard_lower
    n_bad <- sum(bad, na.rm = TRUE)
    if (n_bad > 0L) {
      warning(sprintf(
        paste0(
          "%s: %d value(s) below %g -- outside the valid range, not merely ",
          "close to it -- likely a nuisance misspecification. Clipped to %g."
        ),
        label, n_bad, hard_lower, if (!is.null(floor)) floor else hard_lower
      ), call. = FALSE)
      invalid <- invalid | bad
    }
  }
  if (!is.null(hard_upper)) {
    bad <- is.finite(x) & x > hard_upper
    n_bad <- sum(bad, na.rm = TRUE)
    if (n_bad > 0L) {
      warning(sprintf(
        paste0(
          "%s: %d value(s) above %g -- outside the valid range, not merely ",
          "close to it -- likely a nuisance misspecification. Clipped to %g."
        ),
        label, n_bad, hard_upper, if (!is.null(ceiling)) ceiling else hard_upper
      ), call. = FALSE)
      invalid <- invalid | bad
    }
  }

  out <- x
  if (!is.null(floor))   out <- pmax(out, floor)
  if (!is.null(ceiling)) out <- pmin(out, ceiling)
  if (!is.null(hard_lower) && is.null(floor))   out <- pmax(out, hard_lower)
  if (!is.null(hard_upper) && is.null(ceiling)) out <- pmin(out, hard_upper)

  n_near_boundary <- sum(out != x & !invalid, na.rm = TRUE)
  if (n_near_boundary > 0L) {
    warning(sprintf(
      "%s: clipped %d value(s) close to the boundary (already within the valid range).",
      label, n_near_boundary
    ), call. = FALSE)
  }

  out
}

## `check_zhat_ols_v()`: design-side sanity check of `Z.hat` for the
## need_ols_v rows (doubly.robust = FALSE & target = "overlap"), which use
## their own row-level empirical (Z-Z.hat)^2 as v and so need Z.hat UNCLIPPED to
## reproduce the classical FWL/OLS coefficient exactly. It warns (never clips)
## when Z.hat strays outside (0,1) for binary-Z rows. Modifies nothing.
## Requires `z_is_linear_raw` and `paste0(Z,".hat")` in `data`.
##
## (Historically this function also applied an additive mean-shift of Z.hat
## within each sample/margin group; that option was removed in favour of the
## Hajek normalization below, which has a valid ratio-estimator interpretation.)
## ---------------------------------------------------------------------
## Hajek (self-normalized) instrument weights -- the alternative to the
## additive mean-shift of Z.hat (`stabilize.scores = "hajek"`).
##
## The AIPW/FWL score is  score_i = tau_i + h_i * U_i,  U_i = Y_i-m_i-tau_i*V_i,
## V_i = Z_i-e_i, with instrument weight h_i = V_i/v_i. For binary Z with
## v = e(1-e), h_i = Z/e - (1-Z)/(1-e): an inverse-probability weight per arm.
## Estimated e makes the realized arm weights drift away from their population
## mean of 1. The Hajek fix normalizes the weights themselves, within a
## group g (the sample x margin cell the nuisances were fit on):
##   binary:     h^H = Z/(e*a1) - (1-Z)/((1-e)*a0),  a1 = mean_g(Z/e), a0 = mean_g((1-Z)/(1-e))
##               (each arm's weights average exactly 1; two estimated moments)
##   continuous: h^H = h / s,  s = mean_g(h*V)  (one estimated moment, the FWL
##               denominator; equals 1 in population)
## Only the weight is rescaled; U keeps the original nuisances. (An earlier
## version rescaled only v, which is invalid: it moves the variance of the
## score without moving its mean.) Arm and e are recovered from V and v alone
## for the binary case (V > 0 <=> Z = 1, h = 1/e or -1/(1-e)), so test-side
## callers need no extra columns.
##
## `infl = TRUE` additionally replaces the score by its linearized influence
## function, psi_i = score_i - B1*(g1_i-1) + B0*(g0_i-1) (binary) or
## score_i - B*(g_i-1) (continuous), with B = weighted mean of g*U. Its
## weighted mean equals that of `score` exactly (the g's average to 1), but a
## cluster-robust SE of psi accounts for the estimated normalizers.
## Returns NULL if a normalizer is not strictly positive/finite (caller falls
## back to the unnormalized score); otherwise list(score, h, npar), where `npar`
## is the number of estimated moments (for the df correction).
rp_active <- function(x) identical(x, "hajek")

hajek_score <- function(tau, V, U, v, wt = NULL, binary = TRUE, infl = FALSE) {
  n <- length(V)
  if (is.null(wt)) wt <- rep(1, n)
  h0 <- V / v
  ok <- is.finite(h0) & is.finite(U) & is.finite(tau) & is.finite(wt) & wt >= 0
  sw <- ksum(wt[ok])
  if (!any(ok) || !is.finite(sw) || sw <= 0) return(NULL)
  wm <- function(x) ksum(wt[ok] * x[ok]) / sw
  if (binary) {
    arm1 <- V > 0
    r1 <- ifelse(arm1, h0, 0)
    r0 <- ifelse(!arm1, -h0, 0)
    a1 <- wm(r1); a0 <- wm(r0)
    if (!is.finite(a1) || !is.finite(a0) || a1 <= 0 || a0 <= 0) return(NULL)
    g1 <- r1 / a1; g0 <- r0 / a0
    h <- g1 - g0
    score <- tau + h * U
    if (infl) score <- score - wm(g1 * U) * (g1 - 1) + wm(g0 * U) * (g0 - 1)
    npar <- 2
  } else {
    s <- wm(h0 * V)
    if (!is.finite(s) || s <= 0) return(NULL)
    h <- h0 / s
    g <- h0 * V / s
    score <- tau + h * U
    if (infl) score <- score - wm(h * U) * (g - 1)
    npar <- 1
  }
  score[!ok] <- NA_real_
  list(score = score, h = h, npar = npar)
}

check_zhat_ols_v <- function(data,
                            Z,
                            need_ols_v = FALSE) {
  stopifnot(data.table::is.data.table(data))

  z_col <- as.character(Z)[1L]
  zhat_col <- paste0(z_col, ".hat")

  stopifnot(
    z_col %in% names(data),
    zhat_col %in% names(data),
    "z_is_linear_raw" %in% names(data)
  )

  ## `need_ols_v` rows deliberately leave the binary-Z propensity unclipped
  ## and unstabilized (see above) -- clipping/stabilizing it would distort
  ## the point estimate away from the exact classical FWL/OLS coefficient
  ## this path exists to reproduce, and the score only ever uses it
  ## additively, so nothing numerically requires it. But doubly.robust=FALSE's
  ## consistency argument still requires Z.hat to be the TRUE conditional
  ## mean of Z given X, and a value outside (0,1) is direct proof that fails
  ## for that row -- a real risk of bias in the resulting estimate, not just
  ## a numerical curiosity. So: warn (never clip, never error) whenever this
  ## happens, independent of `stabilize.scores`/`has_FE`, since the concern
  ## is unrelated to either.
  if (need_ols_v) {
    zhat_vals <- data[[zhat_col]]
    is_binary_row <- data[["z_is_linear_raw"]] != TRUE
    n_bad <- sum(is_binary_row & (zhat_vals < 0 | zhat_vals > 1), na.rm = TRUE)

    if (n_bad > 0L) {
      warning(sprintf(
        paste0(
          "propensity e(X) for binary-Z rows: %d value(s) outside (0,1). ",
          "These are left unclipped by design (target=\"overlap\" & ",
          "doubly.robust=FALSE reproduces the classical FWL/OLS coefficient ",
          "exactly, which needs Z.hat unclipped), but this is direct evidence ",
          "the propensity model is misspecified for those rows, which can ",
          "bias the resulting singly-robust estimate."
        ),
        n_bad
      ), call. = FALSE)
    }
  }

  invisible(data)
}

## The variance of a row on the doubly.robust = FALSE, target = "overlap" path: its own (Z - Z.hat)^2, `v`. The
## score (Z - Z.hat)(Y - m)/v enters every weighted sum with weight w v, so that the product is w (Z - Z.hat)(Y - m)
## whatever v is, and CART's least-squares splits of the score under these weights are those of the through-origin
## regression of Y - m on Z - Z.hat. A floor on v would break both, so v is kept as it is: values below 1e-8 times
## their weighted mean are raised to that, silently, only so that no score divides by zero.
row_variance <- function(v, wt) {
  pmax(v, 1e-8 * kwmean(v, wt, na.rm = TRUE), .Machine$double.xmin)
}

##SCORES computation
## Unified doubly-robust/FWL score:
##   score_i = t_i + (W_i-e_i)/v_i * [Y_i - m_i - t_i*(W_i-e_i)]
## `doubly.robust = FALSE` sets t_i := 0, which algebraically collapses this
## to the FWL/partialling-out score (W_i-e_i)(Y_i-m_i)/v_i. `target` no
## longer changes this formula at all -- see `ivtest()`'s `w_eff`
## construction, which instead reweights by the returned `v` when
## `target == "overlap"`.
##
## v_i's source: continuous-Z rows always require a supplied `Z.var.hat`
## (a fitted per-row v(X_i), or the raw empirical (Z_i-Z.hat_i)^2 --
## ivtest() decides which). Binary-Z rows normally use the closed-form
## v_i = e_i*(1-e_i), with e_i validated/clipped to [0,1] (needed for
## e_i*(1-e_i) to be a valid, nonnegative variance at all). BUT if a
## (non-NA) `Z.var.hat` is supplied for binary rows too -- ivtest() does
## this whenever doubly.robust=FALSE & target=="overlap", supplying the raw
## (Z_i-Z.hat_i)^2 -- that value is used instead, and e_i is left UNCLIPPED
## in the (W_i-e_i) numerator: e_i is only ever used additively there, so
## clipping it would introduce a real divergence from the classical
## FWL/OLS coefficient this combination is meant to reproduce (which never
## bounds its residualized-W term either), whereas the closed form
## genuinely needs e_i in [0,1] to be well-defined.
##
## `row_v = TRUE`: `Z.var.hat` of the continuous rows is likewise the row's own
## (Z_i-Z.hat_i)^2, not a fitted v(X_i). Such a row-level value is not floored
## at `clip_v` (see row_variance()) and not Hajek-normalized.
make_scores_vec <- function(Y,
                            Z,
                            Y.hat,
                            Z.hat,
                            Z.var.hat = NULL,
                            tau = NULL,
                            doubly.robust = TRUE,
                            z_is_linear = FALSE,
                            weight = NULL,
                            clip = 1e-3,
                            clip_v = clip,
                            hajek = FALSE,
                            row_v = FALSE) {
  n <- length(Y)

  if (length(z_is_linear) == 1L) {
    z_is_linear <- rep(z_is_linear, n)
  }

  if (is.null(weight)) {
    weight <- rep(1, n)
  } else if (length(weight) != n) {
    stop("`weight` must have length equal to `Y`.", call. = FALSE)
  }

  idx_binary <- which(!z_is_linear)
  idx_linear <- which(z_is_linear)

  if (isTRUE(doubly.robust) && is.null(tau)) {
    stop("`tau` is required when `doubly.robust = TRUE`.", call. = FALSE)
  }
  if (!is.null(tau) && length(tau) != n) {
    stop("`tau` must have length equal to `Y`.", call. = FALSE)
  }
  if (length(idx_linear) > 0L && is.null(Z.var.hat)) {
    stop("`Z.var.hat` is required when continuous-Z (linear) rows are present.",
         call. = FALSE)
  }

  y  <- as.numeric(Y)
  z  <- as.numeric(Z)
  m  <- as.numeric(Y.hat)
  e  <- as.numeric(Z.hat)
  wt <- as.numeric(weight)
  t  <- if (isTRUE(doubly.robust)) as.numeric(tau) else rep(0, n)

  w_use <- z
  v <- rep(NA_real_, n)

  if (length(idx_binary)) {
    ii <- idx_binary
    w_use[ii] <- as.numeric(z[ii] > 0.5)

    has_ols_v <- !is.null(Z.var.hat) && !all(is.na(as.numeric(Z.var.hat)[ii]))

    if (has_ols_v) {
      ## Empirical (Z-Z.hat)^2 supplied -- e is used only additively in
      ## the score (w_use - e), never as a divisor, so it is left unclipped,
      ## and so is the row's variance (see row_variance()).
      v[ii] <- row_variance(as.numeric(Z.var.hat)[ii], wt[ii])
    } else {
      e[ii] <- validate_and_clip(
        e[ii],
        hard_lower = 0, hard_upper = 1,
        floor = clip, ceiling = if (!is.null(clip)) 1 - clip else NULL,
        label = "propensity e(X) for binary-Z rows"
      )
      ## v = e(1-e), the closed-form conditional variance of a Bernoulli(e)
      ## instrument -- the AIPW/FWL score denominator. `e` here already
      ## reflects the design-level Hajek normalization (when
      ## stabilize.scores = "hajek") upstream, so this is automatically
      ## consistent with that correction; no separate rescaling of v itself
      ## is needed or applied.
      v[ii] <- e[ii] * (1 - e[ii])
    }
  }

  if (length(idx_linear) && isTRUE(row_v)) {
    v[idx_linear] <- row_variance(as.numeric(Z.var.hat)[idx_linear], wt[idx_linear])
  } else if (length(idx_linear)) {
    ii <- idx_linear

    zres <- z[ii] - e[ii]
    zres_c <- zres - kwmean(zres, wt[ii], na.rm = TRUE)
    v_scale <- kwmean(zres_c^2, wt[ii], na.rm = TRUE)

    ## No `hard_lower` here (unlike the propensity checks above/below): this
    ## Z.var.hat is a FITTED conditional-variance nuisance -- estimate_conditional_mean()
    ## builds it the same way it builds Z.hat, an FE-specific mean (itself an
    ## average of the nonnegative-by-construction (Z-Z.hat)^2, so >= 0) plus an
    ## unconstrained ML fit of the FE-residual on X. That recombination has no
    ## built-in floor, so small negative excursions near a genuine near-zero-
    ## variance boundary (a near-degenerate FE cell, e.g.) are expected
    ## estimation noise from the functional form, not evidence the model is
    ## nonsensical the way a propensity outside [0,1] would be -- there is no
    ## interpretable "impossible value" threshold for variance the way there is
    ## for a probability. So these are always floored (with a warning) rather
    ## than erroring, same as small propensity excursions near 0/1 already are.
    v[ii] <- validate_and_clip(
      as.numeric(Z.var.hat)[ii],
      floor = if (!is.null(clip_v)) clip_v * v_scale else NULL,
      label = "conditional variance v(X) for continuous-Z rows"
    )
  }

  score <- t + (w_use - e) / v * (y - m - t * (w_use - e))

  ## Hajek normalization of the instrument weight (see hajek_score()), within
  ## this call's rows (one sample x margin cell in fit_models()). Binary rows
  ## on the closed-form v = e(1-e) get per-arm normalization, continuous rows
  ## the scalar one; rows using the empirical (Z-e)^2 as v (target="overlap",
  ## doubly.robust=FALSE) keep the exact classical FWL/OLS score.
  if (isTRUE(hajek)) {
    ro_all <- y - m - t * (w_use - e)
    haj_sets <- list()
    if (length(idx_binary)) {
      ii <- idx_binary
      if (!has_ols_v) haj_sets <- c(haj_sets, list(list(ii = ii, binary = TRUE)))
    }
    if (length(idx_linear) && !isTRUE(row_v)) {
      haj_sets <- c(haj_sets, list(list(ii = idx_linear, binary = FALSE)))
    }
    for (hs_set in haj_sets) {
      ii <- hs_set$ii
      hs <- hajek_score(t[ii], w_use[ii] - e[ii], ro_all[ii], v[ii], wt[ii], binary = hs_set$binary)
      if (is.null(hs)) {
        warning("Hajek normalization skipped for a group (non-positive or non-finite normalizer); using the unnormalized score.", call. = FALSE)
      } else {
        score[ii] <- hs$score
      }
    }
  }

  ## Raw residualized regressor/outcome (V_i, U_i), exposed so a caller can
  ## re-fit a with-intercept (rather than through-origin) version of the
  ## through-origin SR/overlap score against whatever subgroup it ends up
  ## being tested on -- see crv1_mean()'s `center` argument. Harmless to
  ## compute unconditionally; only meaningful/used for doubly.robust=FALSE
  ## rows, where t=0 makes `resid_outcome` reduce to the plain y-m residual.
  list(
    score = score,
    v = v,
    resid_treat = w_use - e,
    resid_outcome = y - m - t * (w_use - e)
  )
}

# ========= Helper: Estimate causal/regression/instrumental forests =========
fit_models <- function(DT,
                       i = NULL,
                       forest_type = c("causal", "regression"),
                       y_name,
                       x_names,
                       margins = NULL,
                       w_name = NULL,
                       folds = NULL,
                       weight_name = NULL,
                       cluster_name = NULL,
                       forest_opts = NULL,
                       aipw.clip = 1e-3,
                       aipw.clip.v = aipw.clip,
                       hajek = FALSE,
                       hajek_pool = FALSE,
                       shrink = FALSE,
                       verbose = FALSE,
                       doubly.robust = TRUE,
                       z_linear_score_name = "z_use_linear_score",
                       fit_forest = TRUE,
                       progress_title = NULL,
                       row_v = FALSE) {

  stopifnot(is.logical(doubly.robust), length(doubly.robust) == 1L, !is.na(doubly.robust))
  stopifnot(is.logical(fit_forest), length(fit_forest) == 1L, !is.na(fit_forest))
  ## The forest only supplies the CATE baseline `tau`, which the
  ## doubly.robust=FALSE score does not use (make_scores_vec sets t=0).
  if (!fit_forest && (isTRUE(doubly.robust) || identical(forest_type, "regression"))) {
    stop("`fit_forest = FALSE` requires doubly.robust = FALSE and forest_type = \"causal\".",
         call. = FALSE)
  }

  stopifnot(data.table::is.data.table(DT))
  forest_type <- match.arg(forest_type)

  do_scores <- identical(forest_type, "causal")

  stopifnot("sample" %in% names(DT))
  stopifnot(all(DT[["sample"]] %in% c(1L, 2L)))

  if (!is.null(folds)) {
    stopifnot(is.character(folds), length(folds) == 1L, folds %in% names(DT))
  }

  if (!is.null(aipw.clip)) {
    stopifnot(
      is.numeric(aipw.clip),
      length(aipw.clip) == 1L,
      is.finite(aipw.clip),
      aipw.clip >= 0,
      aipw.clip < 1
    )
  }

  stopifnot(is.logical(shrink), length(shrink) == 1L, !is.na(shrink))

  if (is.null(i)) i <- DT[, .I]
  i <- as.integer(i)
  n_i <- length(i)
  if (n_i == 0L) return(invisible(DT))

  if (is.null(margins)) margins <- character()
  grp_cols <- as.character(margins)

  if (is.null(forest_opts)) forest_opts <- list()
  n_threads <- forest_opts[["num.threads"]] ## also passed to predict(), see crossfit_hat()

  if (!("pred"   %in% names(DT))) DT[, pred   := NA_real_]
  if (!("pred_o" %in% names(DT))) DT[, pred_o := NA_real_]

  if (do_scores && !("scores" %in% names(DT))) {
    DT[, scores := NA_real_]
  }
  if (do_scores && !("scores_v" %in% names(DT))) {
    DT[, scores_v := NA_real_]
  }
  if (do_scores && !(".resid_treat" %in% names(DT))) {
    DT[, .resid_treat := NA_real_]
  }
  if (do_scores && !(".resid_outcome" %in% names(DT))) {
    DT[, .resid_outcome := NA_real_]
  }

  if (shrink) {
    if (!("pred_var"   %in% names(DT))) DT[, pred_var   := NA_real_]
    if (!("pred_o_var" %in% names(DT))) DT[, pred_o_var := NA_real_]
  }

  y_hat <- paste0(y_name, ".hat")
  w_hat <- if (!is.null(w_name)) paste0(w_name, ".hat") else NULL
  w_var_hat <- if (!is.null(w_name)) paste0(w_name, ".var.hat") else NULL

  if (forest_type == "causal") {
    stopifnot(!is.null(w_name), w_name %in% names(DT))
    stopifnot(y_hat %in% names(DT), w_hat %in% names(DT))
  }

  if (is.null(x_names) || length(x_names) == 0L) {
    stop(
      "`fit_models()` requires non-empty `x_names`. ",
      "The main X part of the formula produced no forest features.",
      call. = FALSE
    )
  }

  missing_x <- setdiff(x_names, names(DT))
  if (length(missing_x)) {
    stop("Missing `x_names` columns in `DT`: ",
         paste(missing_x, collapse = ", "),
         call. = FALSE)
  }

  X_all <- as.matrix(DT[i, ..x_names])

  rid_col <- ".__rid__"
  DT[i, (rid_col) := seq_len(n_i)]
  rid <- DT[[rid_col]]

  sample_all <- DT[["sample"]]
  folds_all  <- if (!is.null(folds)) DT[[folds]] else NULL
  wgt_all    <- if (!is.null(weight_name)) as.numeric(DT[[weight_name]]) else NULL
  ## Coerce to integer cluster ids (grf::causal_forest/regression_forest's `clusters=`
  ## requires numeric mode; every other cluster-touching path in the package already
  ## does this -- see forest_test() and CART_test's identical `as.integer(factor(...))`
  ## idiom -- this one was missing it, which broke on any non-numeric cluster identifier
  ## (e.g. a string country code) only when the forest-fitting path ran.
  cl_all     <- if (!is.null(cluster_name)) as.integer(factor(DT[[cluster_name]], exclude = NULL)) else NULL

  z_is_linear_all <- if (!is.null(z_linear_score_name) &&
                         z_linear_score_name %in% names(DT)) {
    as.logical(DT[[z_linear_score_name]])
  } else if ("z_is_linear" %in% names(DT)) {
    as.logical(DT[["z_is_linear"]])
  } else {
    rep(FALSE, nrow(DT))
  }

  y_all <- as.numeric(DT[[y_name]])

  if (forest_type == "causal") {
    w_all    <- as.numeric(DT[[w_name]])
    yhat_all <- as.numeric(DT[[y_hat]])
    what_all <- as.numeric(DT[[w_hat]])

    bad_nuis <- !is.finite(yhat_all[i]) | !is.finite(what_all[i])
    if (any(bad_nuis, na.rm = TRUE)) {
      stop(
        "Non-finite nuisance predictions in `", y_hat,
        "` or `", w_hat, "` for rows passed to `fit_models()`.",
        call. = FALSE
      )
    }
  }

  wvarhat_all <- if (!is.null(w_var_hat) && w_var_hat %in% names(DT)) {
    as.numeric(DT[[w_var_hat]])
  } else {
    NULL
  }

  if (do_scores && any(z_is_linear_all[i], na.rm = TRUE) && is.null(wvarhat_all)) {
    stop(
      "Continuous-Z (linear) rows are present but `", w_var_hat,
      "` was not found in `DT`. `ivtest()` should have populated it ",
      "before calling `fit_models()`.",
      call. = FALSE
    )
  }

  build_forest_idx <- function(type, idx, compute.oob.predictions = FALSE) {
    X <- X_all[rid[idx], , drop = FALSE]
    Y <- y_all[idx]
    sw <- if (is.null(wgt_all)) NULL else wgt_all[idx]
    cl <- if (is.null(cl_all)) NULL else cl_all[idx]

    if (type == "regression") {
      do.call(
        grf::regression_forest,
        c(
          list(
            X = X,
            Y = Y,
            sample.weights = sw,
            clusters = cl,
            compute.oob.predictions = compute.oob.predictions
          ),
          forest_opts
        )
      )
    } else {
      W <- w_all[idx]

      do.call(
        grf::causal_forest,
        c(
          list(
            X = X,
            Y = Y,
            W = W,
            Y.hat = yhat_all[idx],
            W.hat = what_all[idx],
            sample.weights = sw,
            clusters = cl,
            compute.oob.predictions = compute.oob.predictions
          ),
          forest_opts
        )
      )
    }
  }

  predict_with_optional_var <- function(fit, X) {
    if (!shrink) {
      p <- predict(fit, X, num.threads = n_threads)
      return(list(pred = as.numeric(p$predictions), var = NULL))
    }

    p <- predict(fit, X, num.threads = n_threads, estimate.variance = TRUE)

    v <- if (!is.null(p$variance.estimates)) {
      pmax(as.numeric(p$variance.estimates), 0)
    } else {
      rep(NA_real_, nrow(X))
    }

    list(pred = as.numeric(p$predictions), var = v)
  }

  predict_oob_with_optional_var <- function(fit, n) {
    if (!shrink) {
      p <- predict(fit, num.threads = n_threads)
      return(list(pred = as.numeric(p$predictions), var = NULL))
    }

    p <- predict(fit, num.threads = n_threads, estimate.variance = TRUE)

    v <- if (!is.null(p$variance.estimates)) {
      pmax(as.numeric(p$variance.estimates), 0)
    } else {
      rep(NA_real_, n)
    }

    list(pred = as.numeric(p$predictions), var = v)
  }

  within_pred_idx <- function(idx_s) {
    n <- length(idx_s)

    if (n == 0L) {
      return(list(pred = numeric(), var = if (shrink) numeric() else NULL))
    }

    Xs <- X_all[rid[idx_s], , drop = FALSE]

    f <- folds_all[idx_s]

    if (data.table::uniqueN(f) < 2L) {
      fit <- build_forest_idx(forest_type, idx_s, compute.oob.predictions = TRUE)
      return(predict_oob_with_optional_var(fit, n))
    }

    pos_by_fold <- split(seq_len(n), f)

    p  <- rep(NA_real_, n)
    vv <- if (shrink) rep(NA_real_, n) else NULL
    tr_mask <- rep.int(TRUE, n)

    for (k in names(pos_by_fold)) {
      te_pos <- pos_by_fold[[k]]
      tr_mask[te_pos] <- FALSE
      tr_pos <- which(tr_mask)
      tr_mask[te_pos] <- TRUE

      if (length(tr_pos) < 2L) {
        idx_tr <- idx_s[tr_pos]
        y_tr <- y_all[idx_tr]
        w_tr <- if (is.null(wgt_all)) NULL else wgt_all[idx_tr]

        mu <- if (length(y_tr) == 0L) {
          NA_real_
        } else {
          if (is.null(w_tr)) kmean(y_tr) else kwmean(y_tr, w_tr)
        }

        p[te_pos] <- mu
        if (shrink) vv[te_pos] <- NA_real_

      } else {
        fit_k <- build_forest_idx(
          forest_type,
          idx_s[tr_pos],
          compute.oob.predictions = FALSE
        )

        out_k <- predict_with_optional_var(fit_k, Xs[te_pos, , drop = FALSE])
        p[te_pos] <- out_k$pred

        if (shrink) vv[te_pos] <- out_k$var
      }
    }

    list(pred = p, var = vv)
  }

  idx_all <- i

  if (length(grp_cols) == 0L) {
    group_list <- list(idx_all)
  } else {
    group_dt <- DT[i, ..grp_cols]
    gid <- data.table::frankv(group_dt, ties.method = "dense")
    group_list <- split(idx_all, gid)
  }

  pbar <- make_progress(progress_title, length(group_list))

  pred_buf   <- rep(NA_real_, n_i)
  pred_o_buf <- rep(NA_real_, n_i)
  score_buf  <- if (do_scores) rep(NA_real_, n_i) else NULL
  score_v_buf <- if (do_scores) rep(NA_real_, n_i) else NULL
  resid_treat_buf <- if (do_scores) rep(NA_real_, n_i) else NULL
  resid_outcome_buf <- if (do_scores) rep(NA_real_, n_i) else NULL

  if (shrink) {
    pred_var_buf   <- rep(NA_real_, n_i)
    pred_o_var_buf <- rep(NA_real_, n_i)
  }

  for (g in seq_along(group_list)) {
    idx_g <- group_list[[g]]
    if (length(idx_g) == 0L) next

    idx1 <- idx_g[sample_all[idx_g] == 1L]
    idx2 <- idx_g[sample_all[idx_g] == 2L]

    fit1 <- if (fit_forest && length(idx1)) {
      build_forest_idx(
        forest_type,
        idx1,
        compute.oob.predictions = is.null(folds_all)
      )
    } else {
      NULL
    }

    fit2 <- if (fit_forest && length(idx2)) {
      build_forest_idx(
        forest_type,
        idx2,
        compute.oob.predictions = is.null(folds_all)
      )
    } else {
      NULL
    }

    na_res <- function(n) list(
      pred = rep(NA_real_, n), var = if (shrink) rep(NA_real_, n) else NULL
    )

    if (!fit_forest) {
      ## No forest: CATE predictions stay NA (and are unused downstream).
      res1 <- na_res(length(idx1))
      res2 <- na_res(length(idx2))
    } else if (is.null(folds_all)) {
      res1 <- if (!is.null(fit1) && length(idx1)) {
        predict_oob_with_optional_var(fit1, length(idx1))
      } else {
        list(pred = numeric(), var = if (shrink) numeric() else NULL)
      }

      res2 <- if (!is.null(fit2) && length(idx2)) {
        predict_oob_with_optional_var(fit2, length(idx2))
      } else {
        list(pred = numeric(), var = if (shrink) numeric() else NULL)
      }

    } else {
      res1 <- if (length(idx1)) {
        within_pred_idx(idx1)
      } else {
        list(pred = numeric(), var = if (shrink) numeric() else NULL)
      }

      res2 <- if (length(idx2)) {
        within_pred_idx(idx2)
      } else {
        list(pred = numeric(), var = if (shrink) numeric() else NULL)
      }
    }

    res1_o <- if (!is.null(fit2) && length(idx1)) {
      predict_with_optional_var(fit2, X_all[rid[idx1], , drop = FALSE])
    } else {
      ## Opposite sample empty (no search) or no forest: NA, unused.
      na_res(length(idx1))
    }

    res2_o <- if (!is.null(fit1) && length(idx2)) {
      predict_with_optional_var(fit1, X_all[rid[idx2], , drop = FALSE])
    } else {
      na_res(length(idx2))
    }

    p1   <- res1$pred
    p2   <- res2$pred
    p1_o <- res1_o$pred
    p2_o <- res2_o$pred

    if (shrink) {
      v1   <- res1$var
      v2   <- res2$var
      v1_o <- res1_o$var
      v2_o <- res2_o$var
    }

    ## Scores for one set of rows. `tau_i` is the matching CATE vector (or NULL).
    score_rows <- function(ix, tau_i, hajek_i) {
      make_scores_vec(
        Y = y_all[ix],
        Z = w_all[ix],
        Y.hat = yhat_all[ix],
        Z.hat = what_all[ix],
        Z.var.hat = if (is.null(wvarhat_all)) NULL else wvarhat_all[ix],
        tau = tau_i,
        doubly.robust = doubly.robust,
        z_is_linear = z_is_linear_all[ix],
        weight = if (is.null(wgt_all)) NULL else wgt_all[ix],
        clip = aipw.clip,
        clip_v = aipw.clip.v,
        hajek = hajek_i,
        row_v = row_v
      )
    }

    if (do_scores && isTRUE(hajek) && isTRUE(hajek_pool) && length(idx1) && length(idx2)) {
      ## Hajek normalizers pooled across the two sample halves of this margin
      ## cell (parametric = TRUE: nuisances are a pre-specified in-sample fit
      ## pooled over halves, matching the pooled Hajek normalizers).
      n1_ <- length(idx1)
      res_b <- score_rows(c(idx1, idx2), if (fit_forest) c(p1, p2) else NULL, TRUE)
      take <- function(k) lapply(res_b, function(v_) v_[k])
      res_sc1 <- take(seq_len(n1_))
      res_sc2 <- take(n1_ + seq_along(idx2))
      sc1 <- res_sc1$score; scv1 <- res_sc1$v; rt1 <- res_sc1$resid_treat; ro1 <- res_sc1$resid_outcome
      sc2 <- res_sc2$score; scv2 <- res_sc2$v; rt2 <- res_sc2$resid_treat; ro2 <- res_sc2$resid_outcome
    } else {
      if (do_scores && length(idx1)) {
        res_sc1 <- score_rows(idx1, if (fit_forest) p1 else NULL, hajek)
        sc1 <- res_sc1$score
        scv1 <- res_sc1$v
        rt1 <- res_sc1$resid_treat
        ro1 <- res_sc1$resid_outcome
      }
      if (do_scores && length(idx2)) {
        res_sc2 <- score_rows(idx2, if (fit_forest) p2 else NULL, hajek)
        sc2 <- res_sc2$score
        scv2 <- res_sc2$v
        rt2 <- res_sc2$resid_treat
        ro2 <- res_sc2$resid_outcome
      }
    }

    if (length(idx1)) {
      r1 <- rid[idx1]
      pred_buf[r1]   <- p1
      pred_o_buf[r1] <- p1_o

      if (do_scores) {
        score_buf[r1] <- sc1
        score_v_buf[r1] <- scv1
        resid_treat_buf[r1] <- rt1
        resid_outcome_buf[r1] <- ro1
      }

      if (shrink) {
        pred_var_buf[r1]   <- v1
        pred_o_var_buf[r1] <- v1_o
      }
    }

    if (length(idx2)) {
      r2 <- rid[idx2]
      pred_buf[r2]   <- p2
      pred_o_buf[r2] <- p2_o

      if (do_scores) {
        score_buf[r2] <- sc2
        score_v_buf[r2] <- scv2
        resid_treat_buf[r2] <- rt2
        resid_outcome_buf[r2] <- ro2
      }

      if (shrink) {
        pred_var_buf[r2]   <- v2
        pred_o_var_buf[r2] <- v2_o
      }
    }

    if (verbose && (g %% 25L == 0L)) {
      message(sprintf("fit_models: processed %d/%d groups", g, length(group_list)))
    }
    pbar$tick(g)
  }
  pbar$close()

  if (shrink) {
    if (do_scores) {
      DT[i, `:=`(
        pred = pred_buf,
        pred_var = pred_var_buf,
        pred_o = pred_o_buf,
        pred_o_var = pred_o_var_buf,
        scores = score_buf,
        scores_v = score_v_buf,
        .resid_treat = resid_treat_buf,
        .resid_outcome = resid_outcome_buf
      )]
    } else {
      DT[i, `:=`(
        pred = pred_buf,
        pred_var = pred_var_buf,
        pred_o = pred_o_buf,
        pred_o_var = pred_o_var_buf
      )]
    }
  } else {
    if (do_scores) {
      DT[i, `:=`(
        pred = pred_buf,
        pred_o = pred_o_buf,
        scores = score_buf,
        scores_v = score_v_buf,
        .resid_treat = resid_treat_buf,
        .resid_outcome = resid_outcome_buf
      )]
    } else {
      DT[i, `:=`(
        pred = pred_buf,
        pred_o = pred_o_buf
      )]
    }
  }

  DT[, (rid_col) := NULL]

  invisible(DT)
}

############
## ---------------------------------------------------------------------
## FE terms nested within the clustering variable are excluded from the
## FE-rank penalty in fe_rank().
##
## WHY: clustering SEs on the same variable you absorb as an FE (or on a
## coarser variable that contains it, e.g. cluster = state, FE = county)
## is common and valid, but the FE's rank must NOT also be subtracted
## from `G - 1` (G = running/static cluster count) on top of that -- each
## cluster already "costs" exactly one FE parameter, so that cost is
## already implicit in G. Subtracting rank(FE) again double-penalizes df
## and drives it to <= 0 by construction, for ANY data, whenever the FE
## is (fully) nested within the cluster. This mirrors how reghdfe and
## fixest both special-case "FE nested within cluster": they explicitly
## avoid applying that second penalty.
## ---------------------------------------------------------------------

## ===== 1. fe_rank() ====================================================
## Add a `cluster_vals` argument (a vector of raw cluster values aligned
## to `idx`/`data`, NOT a column name -- every call site already has such
## a vector in scope, e.g. `clv[idx]` or a `cl` column, so no new lookups
## are needed at the call sites). When supplied, any FE term whose levels
## are each contained within a single cluster value is excluded from the
## rank penalty (contributes 0), and is still reported in `detail` for
## transparency, labeled as nested/excluded.

fe_rank <- function(data,
                    idx = NULL,
                    fe_expr,
                    weight_col = NULL,
                    verbose = FALSE,
                    ssc = NULL,
                    cluster_vals = NULL) {

  empty_result <- function() {
    list(rank = 0L, detail = data.table::data.table(
      label = character(0), K = integer(0), M = integer(0), contribution = integer(0)
    ))
  }

  if (is.null(fe_expr)) return(empty_result())

  dsub <- if (!is.null(idx)) {
    if (!length(idx)) return(empty_result())
    data[idx]
  } else {
    data
  }
  if (!nrow(dsub)) return(empty_result())

  cl_sub <- if (!is.null(cluster_vals)) {
    if (!is.null(idx)) cluster_vals[idx] else cluster_vals
  } else {
    NULL
  }
  if (!is.null(cl_sub) && length(cl_sub) != nrow(dsub)) {
    stop(
      "fe_rank: `cluster_vals` must align with `idx`/`data` -- ",
      "expected length ", nrow(dsub), ", got ", length(cl_sub), ".",
      call. = FALSE
    )
  }

  .nested_in_cluster <- function(fe_vals) {
    if (is.null(cl_sub) || !length(fe_vals)) return(FALSE)
    chk <- data.table::data.table(a = fe_vals, b = cl_sub)
    data.table::uniqueN(chk) == data.table::uniqueN(fe_vals)
  }

  ## ---- language-tree helpers -------------------------------------------

  .split_top <- function(expr, op_name) {
    op_sym <- as.name(op_name)
    if (is.call(expr) && length(expr) == 3L && identical(expr[[1]], op_sym)) {
      c(.split_top(expr[[2]], op_name), .split_top(expr[[3]], op_name))
    } else {
      list(expr)
    }
  }

  .classify_fe_term <- function(term) {
    if (is.symbol(term)) {
      return(list(kind = "fe", vars = deparse(term)))
    }
    if (is.call(term) && length(term) == 3L) {
      if (identical(term[[1]], as.name("^"))) {
        parts <- .split_top(term, "^")
        vars <- vapply(parts, deparse, character(1))
        return(list(kind = "fe_interaction", vars = vars))
      }
      if (identical(term[[1]], quote(`[`))) {
        if (is.symbol(term[[3]])) {
          return(list(kind = "slope_bundled", group = deparse(term[[2]]), xvar = deparse(term[[3]])))
        }
      }
      if (identical(term[[1]], quote(`[[`))) {
        if (is.symbol(term[[3]])) {
          return(list(kind = "slope_only", group = deparse(term[[2]]), xvar = deparse(term[[3]])))
        }
      }
    }
    list(kind = "fe", vars = paste(all.vars(term), collapse = "."), fallback = TRUE)
  }

  ## ---- union-find (path compression + union by rank) --------------------

  .uf_make <- function(n) list(parent = seq_len(n), rank = integer(n))

  .uf_find <- function(uf, x) {
    parent <- uf$parent
    root <- x
    while (parent[root] != root) root <- parent[root]
    while (parent[x] != root) {
      nxt <- parent[x]
      parent[x] <- root
      x <- nxt
    }
    uf$parent <- parent
    list(uf = uf, root = root)
  }

  .uf_union <- function(uf, x, y) {
    fx <- .uf_find(uf, x); uf <- fx$uf; rx <- fx$root
    fy <- .uf_find(uf, y); uf <- fy$uf; ry <- fy$root
    if (rx == ry) return(uf)
    if (uf$rank[rx] < uf$rank[ry]) { tmp <- rx; rx <- ry; ry <- tmp }
    uf$parent[ry] <- rx
    if (uf$rank[rx] == uf$rank[ry]) uf$rank[rx] <- uf$rank[rx] + 1L
    uf
  }

  .n_connected_components <- function(a, b) {
    fa <- factor(a); fb <- factor(b)
    n_a <- nlevels(fa); n_b <- nlevels(fb)
    ia <- as.integer(fa); ib <- as.integer(fb) + n_a
    pairs <- unique(data.table::data.table(x = ia, y = ib))
    n_nodes <- n_a + n_b
    uf <- .uf_make(n_nodes)
    if (nrow(pairs)) {
      for (k in seq_len(nrow(pairs))) uf <- .uf_union(uf, pairs$x[k], pairs$y[k])
    }
    roots <- vapply(seq_len(n_nodes), function(v) .uf_find(uf, v)$root, integer(1))
    data.table::uniqueN(roots)
  }

  ## ---- parse the FE formula into terms -----------------------------------

  ## Several slope variables in one term, `f[x, z]` or `f[[x, z]]`, are one term per variable; only the first of
  ## `f[x, z]` carries the intercept of f.
  .split_slopes <- function(term) {
    if (!is.call(term) || length(term) <= 3L ||
        !(identical(term[[1L]], as.name("[")) || identical(term[[1L]], as.name("[["))) ||
        !all(vapply(as.list(term)[-1L], is.symbol, logical(1L)))) {
      return(list(term))
    }
    c(list(call(as.character(term[[1L]]), term[[2L]], term[[3L]])),
      lapply(as.list(term)[-(1:3)], function(x) call("[[", term[[2L]], x)))
  }

  rhs <- if (inherits(fe_expr, "formula")) fe_expr[[length(fe_expr)]] else fe_expr
  parsed <- lapply(unlist(lapply(.split_top(rhs, "+"), .split_slopes), recursive = FALSE), .classify_fe_term)

  cat_terms <- list()    # categorical / interacted-categorical terms, in order
  slope_rows <- list()   # locally-adjusted slope-term contributions
  nested_rows <- list()  # terms excluded because they're nested within cluster_vals

  for (p in parsed) {

    if (p$kind %in% c("fe", "fe_interaction")) {
      vars <- p$vars
      missing_vars <- setdiff(vars, names(dsub))
      if (length(missing_vars)) {
        if (verbose) message("fe_rank: skipping term, missing column(s): ",
                             paste(missing_vars, collapse = ", "))
        next
      }
      if (length(vars) == 1L) {
        combined <- dsub[[vars]]
        label <- vars
      } else {
        combined <- do.call(paste, c(lapply(vars, function(v) dsub[[v]]), sep = "\r"))
        label <- paste(vars, collapse = "^")
      }

      if (.nested_in_cluster(combined)) {
        k_here <- data.table::uniqueN(combined)
        nested_rows[[length(nested_rows) + 1L]] <- data.table::data.table(
          label = paste0(label, " (nested in cluster -- excluded from FE-rank penalty)"),
          K = k_here, M = k_here, contribution = 0L
        )
        next
      }

      cat_terms[[length(cat_terms) + 1L]] <- list(label = label, values = combined)

    } else if (p$kind %in% c("slope_bundled", "slope_only")) {
      grp <- p$group; xv <- p$xvar
      if (!(grp %in% names(dsub)) || !(xv %in% names(dsub))) {
        if (verbose) message("fe_rank: skipping slope term, missing column(s): ", grp, ", ", xv)
        next
      }
      grp_vals <- dsub[[grp]]
      k_raw <- data.table::uniqueN(grp_vals)

      if (.nested_in_cluster(grp_vals)) {
        label <- if (p$kind == "slope_bundled") {
          sprintf("%s[%s] (nested in cluster -- excluded from FE-rank penalty)", grp, xv)
        } else {
          sprintf("%s[[%s]] (nested in cluster -- excluded from FE-rank penalty)", grp, xv)
        }
        nested_rows[[length(nested_rows) + 1L]] <- data.table::data.table(
          label = label, K = k_raw, M = k_raw, contribution = 0L
        )
        next  ## also skip registering the plain-intercept companion term below
      }

      if (p$kind == "slope_bundled") {
        cat_terms[[length(cat_terms) + 1L]] <- list(label = grp, values = grp_vals)
        ## `.deg`, not a plain name: a result column named like the grouping variable (e.g. the usual
        ## `const[x]`) would be shadowed by the group values.
        degenerate <- dsub[, .(.deg = data.table::uniqueN(get(xv)) <= 1L), by = grp]$.deg
        n_degenerate <- sum(degenerate)
        label <- sprintf("%s[%s] (slope, bundled intercept)", grp, xv)
      } else {
        degenerate <- dsub[, .(.deg = all(get(xv) == 0)), by = grp]$.deg
        n_degenerate <- sum(degenerate)
        label <- sprintf("%s[[%s]] (slope only)", grp, xv)
      }

      k_eff <- k_raw - n_degenerate
      slope_rows[[length(slope_rows) + 1L]] <- data.table::data.table(
        label = label, K = k_raw, M = n_degenerate, contribution = k_eff
      )
    }
  }

  ## ---- combine categorical terms: exact for the first pair, conservative
  ##      pairwise-min approximation for term 3+ --------------------------

  cat_rows <- list()
  running_total <- 0L

  if (length(cat_terms)) {
    K1 <- data.table::uniqueN(cat_terms[[1]]$values)
    cat_rows[[1]] <- data.table::data.table(label = cat_terms[[1]]$label, K = K1, M = 0L, contribution = K1)
    running_total <- K1

    if (length(cat_terms) >= 2L) {
      for (j in 2:length(cat_terms)) {
        Kj <- data.table::uniqueN(cat_terms[[j]]$values)
        pairwise_C <- vapply(
          seq_len(j - 1L),
          function(i) .n_connected_components(cat_terms[[i]]$values, cat_terms[[j]]$values),
          numeric(1)
        )
        Mj <- min(pairwise_C)
        contribution <- Kj - Mj
        running_total <- running_total + contribution
        cat_rows[[length(cat_rows) + 1L]] <- data.table::data.table(
          label = cat_terms[[j]]$label, K = Kj, M = Mj, contribution = contribution
        )
      }
    }
  }

  detail <- data.table::rbindlist(c(cat_rows, slope_rows, nested_rows), use.names = TRUE, fill = TRUE)
  total <- running_total + sum(vapply(slope_rows, function(r) r$contribution, numeric(1)))

  if (isTRUE(verbose) && nrow(detail)) {
    print(detail)
    message(sprintf("fe_rank: total rank / DoF lost to FEs = %d", as.integer(total)))
  }

  list(rank = as.integer(total), detail = detail)
}


## ===== 2. x_rank() ========================================================
## Rank of the design matrix implied by the parametric-nuisance covariates
## (the union of X_expr_Z's and X_expr_Q's variables, passed in as
## `x_vars` -- empty whenever `parametric = FALSE`, since X is genuinely
## cross-fit in that case and no penalty applies). Recomputed within the
## given row subset, mirroring fe_rank()'s per-idx recomputation: a small
## test cell can have a lower local rank than the full sample (near-constant
## covariates, collinearity). The intercept is included only when there is
## no FE to absorb it, matching the RHS formula feols_partial_out() actually
## fits (`y ~ x_expr | fe_expr` vs. plain `y ~ x_expr`).
x_rank <- function(data, idx = NULL, x_vars = NULL, has_FE = FALSE) {
  x_vars <- x_vars[x_vars %in% names(data)]
  if (!length(x_vars)) return(0L)

  dsub <- if (!is.null(idx)) {
    if (!length(idx)) return(0L)
    data[idx]
  } else {
    data
  }
  if (!nrow(dsub)) return(0L)

  ## MW rows never go through the parametric Q.hat/x_expr machinery this
  ## rank is meant to charge for (MW's score comes straight from Z.hat, see
  ## ivtest.R) -- exclude them so a cell that happens to include MW rows
  ## isn't charged a penalty for a fit that was never done on their account.
  if ("condition" %in% names(dsub)) {
    dsub <- dsub[dsub$condition != "MW", ]
  }
  if (!nrow(dsub)) return(0L)

  fml <- stats::reformulate(x_vars, intercept = !has_FE)
  mm <- tryCatch(stats::model.matrix(fml, data = dsub), error = function(e) NULL)
  if (is.null(mm) || !ncol(mm)) return(0L)

  as.integer(qr(mm)$rank)
}

## ===== 3. rank_adj_total() =================================================
## Combines fe_rank() and x_rank() into the single `rank_adj` value consumed
## by crv1_mean(), gated by the shared `fe_rank_adj` switch. `x_vars` is
## already empty whenever `parametric = FALSE`, so this is a no-op then.
rank_adj_total <- function(data, idx, fe_expr, x_vars = NULL, weight_col = NULL,
                            cluster_vals = NULL, fe_rank_adj = TRUE) {
  if (!isTRUE(fe_rank_adj)) return(0L)

  fe_r <- if (!is.null(fe_expr)) {
    fe_rank(
      data = data, idx = idx, fe_expr = fe_expr,
      weight_col = weight_col, cluster_vals = cluster_vals
    )$rank
  } else {
    0L
  }

  x_r <- x_rank(data = data, idx = idx, x_vars = x_vars, has_FE = !is.null(fe_expr))

  as.integer(fe_r + x_r)
}

## ===== 4. fit_df_cost() and df_charge() ====================================
## The fixed effects and, under parametric = TRUE, the covariates are fitted once on every row of a cell (the
## margins in `cells`), never again within a tested subgroup. A row therefore costs the rank of that fit divided
## by the rows of its cell, and a set of rows is charged the sum over them: a whole cell costs its rank K, a
## subgroup the same K/n per row, so that its variance gets the factor n/(n - K) of the fit that was run. That
## factor is exact for subgroups made of whole fixed-effect levels and slightly conservative for subgroups that
## cut across levels. Charging the levels present in a subgroup against its rows would be right only if the
## nuisances were refit within it.
fit_df_cost <- function(data, cells = character(), fe_expr = NULL, x_vars = NULL, weight_col = NULL,
                        cluster_vals = NULL, fe_rank_adj = TRUE) {
  cost <- numeric(nrow(data))
  if (!isTRUE(fe_rank_adj) || (is.null(fe_expr) && !length(x_vars)) || !nrow(data)) return(cost)
  cells <- intersect(as.character(cells), names(data))
  rows <- if (length(cells)) {
    split(seq_len(nrow(data)), data.table::frankv(data, cols = cells, ties.method = "dense"))
  } else {
    list(seq_len(nrow(data)))
  }
  for (idx in rows) {
    cost[idx] <- rank_adj_total(
      data = data, idx = idx, fe_expr = fe_expr, x_vars = x_vars, weight_col = weight_col,
      cluster_vals = cluster_vals, fe_rank_adj = fe_rank_adj
    ) / length(idx)
  }
  cost
}

## Degrees of freedom of the rows `rows` (rounded so that a whole cell is charged exactly its rank).
df_charge <- function(cost, rows) round(sum(cost[rows]), 8)

## One-sided p-value of a t-statistic against the null that the mean is nonnegative. A test whose
## numerator and standard error are both exactly 0 (every score in the tested subset is zero, so the
## data carry no evidence either way) has t = 0/0 = NaN and gets p = 1 (never a rejection), instead of
## NaN, which the callers would drop silently. An NA t (test not run) stays NA.
p_from_t <- function(t, df = NULL) {
  ## Default: Student t with the test's own degrees of freedom `df` (the cluster/rank-based df the
  ## standard error uses). Rows with a missing, non-positive or infinite df, or the option
  ## `ivtest.pvalue = "normal"` (set by ivtest(pvalue = "normal")), use the standard normal.
  p <- stats::pnorm(t)
  if (!identical(ivt_getOption("ivtest.pvalue", "t"), "normal") && !is.null(df)) {
    ok <- is.finite(df) & df > 0 & is.finite(t)
    if (any(ok)) p[ok] <- stats::pt(t[ok], df = df[ok])
  }
  p[is.nan(t)] <- 1
  p
}

## Running (prefix) eligibility on the instrument arms: TRUE where, among the rows up to and including
## this position, the effective sample size of the inverse probability weights in the arm
## arm == 1 AND in the arm arm == 0 is at least `miness`. `armw` is each row's weight in its own arm
## (1/e for arm 1, 1/(1-e) for arm 0). The effective size is (sum of the weights)^2 over the sum of squared
## cluster totals of the weights (rows are their own clusters without clustering), i.e. the number of
## equally weighted observations the arm is worth: it equals the row count when the weights are equal and
## is close to 1 when a few rows carry almost all of the weight. `arm` is a 1/0 vector in sort order; an
## all-NA arm (continuous Z, or no arm supplied) imposes no constraint, and without weights the rows count
## equally. A leaf without instrument variation identifies nothing.
## `minvar` is the information guard: the running means of `infoz` (instrument residual) and `infod` (residual of
## `Q`, see info_resid_q()), both squared and scaled so that 1 is typical, must be at least `minvar`.
arm_ok_prefix <- function(arm, cl, armw = NULL, miness = 10, infoz = NULL, infod = NULL, minvar = 0) {
  n <- length(arm)
  ok <- rep(TRUE, n)
  if (n && !all(is.na(arm))) {
    if (is.null(armw) || !any(is.finite(armw))) armw <- rep(1, n)
    ok_arm <- function(a) {
      w <- ifelse(arm == a & is.finite(armw), armw, 0)
      s_before <- stats::ave(w, cl, FUN = kcumsum) - w
      ss <- kcumsum(2 * s_before * w + w^2)
      ifelse(ss > 0, kcumsum(w)^2 / ss, 0) >= miness
    }
    ok <- ok_arm(1L) & ok_arm(0L)
  }
  ## Information guard (`minvar`): the running mean of the squared instrument residual (infoz, scaled by its
  ## pooled mean) and of the squared residual of `Q` (infod, see info_resid_q()), 1 = typical, must be at
  ## least `minvar`. A leaf in which the covariates all but determine the instrument or the treatment
  ## (e.g. a cell-level covariate identifying Z) carries no information; dividing by its tiny conditional
  ## variance would otherwise turn numerical noise into an arbitrarily large t-statistic.
  if (n && is.finite(minvar) && minvar > 0) {
    for (inf in list(infoz, infod)) {
      if (is.null(inf) || !any(is.finite(inf))) next
      inf <- ifelse(is.finite(inf), inf, 1)
      ok <- ok & (kcumsum(inf) / seq_len(n) >= minvar)
    }
  }
  ok
}

## Treatment part of the information guard (`minvar`): writes to `out`, for the rows `rows`, the squared residual
## of the tested variable `Q` (the treatment indicator, or for "KR" the joint outcome-treatment indicator),
## (Q - Q.hat)^2, divided by its mean in the row's margin cell and sample half. The cells differ widely in the
## variance of `Q` (extreme treatment margins, rare outcome sets), so a pooled mean would rule out whole cells; and
## the scaling of a half uses that half only. Other rows, and cells without a positive mean, get NA (no constraint).
info_resid_q <- function(data, rows, margins = NULL, sample = "sample", out = ".infod",
                         qcol = "Q", qhat = "Q.hat") {
  stopifnot(data.table::is.data.table(data))
  data.table::set(data, j = out, value = NA_real_)
  rows <- as.integer(rows)
  if (!length(rows)) return(invisible(data))
  byvars <- c(intersect(as.character(margins), names(data)), as.character(sample))
  cell <- data.table::frankv(data[rows, unique(byvars), with = FALSE], ties.method = "dense")
  r2 <- (as.numeric(data[[qcol]][rows]) - as.numeric(data[[qhat]][rows]))^2
  r2[!is.finite(r2)] <- NA_real_
  s <- r2 / stats::ave(r2, cell, FUN = function(u) mean(u, na.rm = TRUE))
  s[!is.finite(s)] <- NA_real_
  data.table::set(data, i = rows, j = out, value = s)
  invisible(data)
}

crv1_mean <- function(score,
                      w = NULL,
                      cl = NULL,
                      rank_adj = 0,
                      w_sandwich = NULL,
                      center = FALSE,
                      resid_treat = NULL,
                      sample_weight = NULL,
                      recenter_propensity = FALSE,
                      recenter_binary = FALSE,
                      resid_outcome = NULL,
                      tau = NULL,
                      v = NULL,
                      return_infl = FALSE) {
  ## `return_infl`: also return `infl`, the influence of every cluster on `coef` (columns `cl`, the labels
  ## given in `cl`, and `m`), whose sum of squares is the sandwich of `se` before the small-sample factor.
  stopifnot(
    "center must be a single non-missing logical" =
      is.logical(center) && length(center) == 1L && !is.na(center),
    "recenter_propensity must be FALSE or \"hajek\"" =
      length(recenter_propensity) == 1L && !is.na(recenter_propensity) &&
      (isFALSE(recenter_propensity) || identical(recenter_propensity, "hajek")),
    "recenter_binary must be a single non-missing logical" =
      is.logical(recenter_binary) && length(recenter_binary) == 1L &&
      !is.na(recenter_binary),
    "`center` and `recenter_propensity` cannot both be TRUE -- `center` already re-centers both the treatment and outcome residual (and drops the tau baseline entirely); `recenter_propensity` is the narrower AIPW/FWL-preserving fix for when a plug-in tau baseline is still wanted" =
      !(isTRUE(center) && rp_active(recenter_propensity))
  )

  ## `recenter_propensity = "hajek"`: for the uncentered (through-origin) score
  ## path only -- AIPW (doubly.robust=TRUE) or the singly-robust score under
  ## target="all". The design-level Hajek normalization (`stabilize.scores`) is
  ## computed once, at whatever `sample`/`margins` level the nuisances were fit
  ## on, not within an adaptively-selected leaf or a finer global/margin cell.
  ## This re-estimates the normalizers within exactly the rows of this call,
  ## WITHOUT dropping the tau baseline the way `center=TRUE` does (see
  ## hajek_score()). The normalizers are extra estimated parameters, so
  ## rank_adj is bumped by 1 (continuous) or 2 (binary). Known limitation: the
  ## `tau` baseline itself is not locally re-estimated.

  if (rp_active(recenter_propensity)) {
    stopifnot(
      "`resid_treat`, `resid_outcome`, `tau`, and `v` are all required when `recenter_propensity = \"hajek\"`" =
        !is.null(resid_treat) && !is.null(resid_outcome) && !is.null(tau) && !is.null(v)
    )

    n_rp <- length(score)
    V_rp <- as.numeric(resid_treat)
    U_rp <- as.numeric(resid_outcome)
    tau_rp <- as.numeric(tau)
    v_rp <- as.numeric(v)

    if (length(V_rp) != n_rp || length(U_rp) != n_rp ||
        length(tau_rp) != n_rp || length(v_rp) != n_rp) {
      stop(
        "`resid_treat`, `resid_outcome`, `tau`, and `v` must all have the ",
        "same length as `score`.",
        call. = FALSE
      )
    }

    w_rp <- if (is.null(w)) rep(1.0, n_rp) else as.numeric(w)
    ok_rp <- is.finite(V_rp) & is.finite(w_rp) & w_rp >= 0

    ## Rows that never went through make_scores_vec() (condition "MW", whose score is the plain
    ## indicator-weighted Q) carry no treatment residual, outcome residual or variance term. They
    ## have nothing to recenter and keep their own score; only rows with FWL/AIPW components are
    ## recentered. (Mixed calls such as condition = "all" pass both kinds of rows.)
    no_fwl_rp <- !is.finite(V_rp) & !is.finite(U_rp) & !is.finite(v_rp)

    ## Hajek: renormalize the instrument weights within exactly the rows of
    ## this call (see hajek_score()), with the influence-function adjustment so
    ## the cluster-robust SE reflects the estimated normalizers (2 moments for
    ## binary Z, 1 for continuous).
    use_h <- !no_fwl_rp & ok_rp
    hs <- if (any(use_h)) {
      hajek_score(tau_rp[use_h], V_rp[use_h], U_rp[use_h], v_rp[use_h], w_rp[use_h],
                  binary = isTRUE(recenter_binary), infl = TRUE)
    } else NULL
    if (!is.null(hs)) {
      score_h <- as.numeric(score)
      score_h[use_h] <- hs$score
      score <- score_h
      rank_adj <- rank_adj + hs$npar
    } else if (any(use_h)) {
      warning("Hajek normalization skipped for a cell (non-positive or non-finite normalizer); using the unnormalized score.", call. = FALSE)
    }
  }

  if (isTRUE(center)) {
    ## Centered/with-intercept mode: `score`/`w`/`w_sandwich` are not used
    ## directly. Instead `score` is reinterpreted as the raw residualized
    ## outcome U_i (e.g. Y_i-m_i), `resid_treat` as the raw residualized
    ## regressor V_i (e.g. W_i-e_i), and `sample_weight` as the plain
    ## sampling weight -- i.e. the ingredients of a weighted OLS-with-
    ## intercept of U on V, NOT the pre-combined through-origin moment.
    ##
    ## theta = sum(w*score)/sum(w) is only the classical FWL/OLS
    ## coefficient when the residualized regressor has zero (weighted) mean
    ## within whatever group it's summed over -- true in population when the
    ## nuisance V is fit on, but not guaranteed to hold empirically within
    ## an adaptively-selected subgroup nested inside that fitting group (see
    ## ivtest.R's need_ols_v comments). Demeaning V (and, for the residual
    ## used in the sandwich, U too) by THIS call's own weighted mean before
    ## forming the through-origin ratio recovers exactly the with-intercept
    ## coefficient and its cluster-robust SE -- i.e. re-fits the regression
    ## fresh on whatever rows this call was given, mirroring how
    ## grf::average_treatment_effect(target.sample="overlap") always reruns
    ## its lm() on whichever `subset` it's asked about rather than reusing
    ## an externally-fit variance. One extra parameter (the local intercept)
    ## is estimated here, so `rank_adj` is bumped by 1 accordingly.
    if (is.null(w) && is.null(w_sandwich)) {
      # allowed: caller only supplied the centered-mode arguments
    } else {
      stop(
        "`w`/`w_sandwich` must not be supplied when `center = TRUE`; use ",
        "`sample_weight` instead.",
        call. = FALSE
      )
    }

    stopifnot(
      "`resid_treat` is required when `center = TRUE`" = !is.null(resid_treat)
    )

    u_raw <- as.numeric(score)
    v_raw <- as.numeric(resid_treat)
    n0 <- length(u_raw)

    if (length(v_raw) != n0) {
      stop("`resid_treat` must have the same length as `score`.", call. = FALSE)
    }

    sw <- if (is.null(sample_weight)) rep(1.0, n0) else as.numeric(sample_weight)
    if (length(sw) != n0) {
      stop("`sample_weight` must be NULL or have the same length as `score`.", call. = FALSE)
    }

    if (!is.null(cl) && length(cl) != n0) {
      stop("`cl` must be NULL or have the same length as `score`.", call. = FALSE)
    }

    ok0 <- is.finite(u_raw) & is.finite(v_raw) & is.finite(sw) & sw >= 0
    if (!is.null(cl)) ok0 <- ok0 & !is.na(cl)

    if (!any(ok0)) {
      return(list(
        coef = NA_real_, se = NA_real_, t = NA_real_,
        N = 0L, G = 0L, rank_adj = rank_adj + 1, df = NA_real_
      ))
    }

    u_raw <- u_raw[ok0]
    v_raw <- v_raw[ok0]
    sw <- sw[ok0]
    cl_kept <- if (is.null(cl)) seq_along(u_raw) else as.integer(factor(cl[ok0], exclude = NULL))

    v_bar <- kwmean(v_raw, sw)
    u_bar <- kwmean(u_raw, sw)
    v_dm <- v_raw - v_bar
    u_dm <- u_raw - u_bar

    ## Optional inverse-conditional-variance weighting (`v`, e.g. Z.hat*(1-
    ## Z.hat) or the fitted Z.var.hat), for target=="all" under
    ## doubly.robust=FALSE. Without it (the target=="overlap" case, `v =
    ## NULL`), this reproduces the plain weighted-OLS/FWL coefficient, which
    ## is *already* the variance-weighted average of a heterogeneous local
    ## effect -- that weighting is intrinsic to what a covariance/variance
    ## ratio computes, not a separate choice. Inserting 1/v as an additional
    ## per-row weight on the ratio (not on the demeaning step -- v_bar/u_bar
    ## above still use `sw` alone) algebraically cancels that intrinsic
    ## Var(Z|X) weighting, recovering the plain (unweighted) average of the
    ## local effect instead: at the population level, (1/v(X))*v(X) = 1
    ## identically, so E[(1/v)*Cov(Z,D|X)] = E[delta(X)]. Confirmed by
    ## simulation to be unbiased and correctly sized with forest-estimated
    ## nuisances (unlike a per-row score_i = num_i/v_i, plain-averaged --
    ## see stabilize.scores docs -- this keeps the ratio-of-SUMS structure
    ## that lets forest regularization bias in v/V/U wash out across rows,
    ## dividing only once, after summing).
    if (!is.null(v)) {
      v_num <- as.numeric(v)
      if (length(v_num) != length(ok0)) {
        stop("`v` must be NULL or have the same length as `score`.", call. = FALSE)
      }
      v_num <- v_num[ok0]
      if (any(!is.finite(v_num) | v_num <= 0)) {
        stop("`v` must be finite and strictly positive wherever supplied.", call. = FALSE)
      }
      ratio_w <- sw / v_num
    } else {
      ratio_w <- sw
    }

    ## Computed directly from sums of PRODUCTS (v_dm*u_dm, v_dm^2, and the
    ## regression residual v_dm*resid) -- exactly how a real weighted
    ## OLS-with-intercept fit (lm(U~V, weights=ratio_w)) computes its slope
    ## and cluster-robust SE, and exactly why "pure" residual-on-residual
    ## FWL never needs clipping: a row with v_dm_i == 0 contributes exactly
    ## zero to every sum below, harmlessly. This deliberately does NOT reuse
    ## the through-origin score/weight machinery below (which forms a
    ## per-row score_i = U_i/V_i, dividing by that row's own possibly-near-
    ## zero demeaned regressor) -- that per-row division is what the
    ## through-origin SR/overlap score's design genuinely needs (it IS a
    ## per-unit pseudo-outcome elsewhere), but the centered estimator has no
    ## per-row pseudo-outcome to preserve, so there is nothing division
    ## would buy it.
    dt0 <- data.table::data.table(
      num = ratio_w * v_dm * u_dm,
      den = ratio_w * v_dm^2,
      cl = cl_kept
    )
    gb <- data.table::data.table(cl = unique(cl_kept),
                                 num = gsum(dt0$num, cl_kept), den = gsum(dt0$den, cl_kept))

    G <- nrow(gb)
    Wden <- ksum(gb$den)

    if (!is.finite(Wden) || Wden <= 0) {
      return(list(
        coef = NA_real_, se = NA_real_, t = NA_real_,
        N = length(u_raw), G = G, rank_adj = rank_adj + 1, df = NA_real_
      ))
    }

    theta_c <- ksum(gb$num) / Wden
    resid <- u_dm - theta_c * v_dm
    meat <- ratio_w * v_dm * resid

    dt1 <- data.table::data.table(meat = meat, cl = cl_kept)
    gm <- data.table::data.table(cl = unique(cl_kept), m = gsum(dt1$meat, cl_kept))

    rank_adj_c <- rank_adj + 1
    ## Match fixest/Stata's default cluster-robust small-sample correction
    ## (ssc(adj=TRUE, cluster.adj=TRUE)): the covariate-rank penalty is
    ## charged against the ROW count N, not the cluster count G -- G/(G-1)
    ## times (N-1)/(N-1-K), standard practice for K estimated regressors
    ## that vary within cluster. Framed as an "effective df" below only so
    ## the downstream G/df usage (here and in cell_corr_from_u()) stays
    ## unchanged: df_c = (G-1)*(N-1-rank_adj_c)/(N-1) reduces to the
    ## familiar G-1 whenever rank_adj_c is negligible relative to N (the
    ## usual case), instead of cratering once rank_adj_c approaches G (see
    ## git commit 4027872 for why this correction exists at all: Z.hat/
    ## Q.hat's linear nuisances are fit in-sample under parametric=TRUE, so
    ## their own estimation uncertainty must be charged somewhere).
    N_c <- length(u_raw)
    df_c <- (G - 1) * (N_c - 1 - rank_adj_c) / (N_c - 1)

    se_c <- if (G < 2L || df_c <= 0 || !is.finite(df_c)) {
      NA_real_
    } else {
      s <- sqrt((G / df_c) * ksum(gm$m^2)) / abs(Wden)
      if (!is.finite(s)) NA_real_ else s
    }

    out_c <- list(
      coef = theta_c,
      se = se_c,
      t = theta_c / se_c,
      N = length(u_raw),
      G = G,
      rank_adj = rank_adj_c,
      df = df_c
    )
    if (return_infl) {
      cl_lab <- if (is.null(cl)) which(ok0) else cl[ok0]
      out_c$infl <- data.table::data.table(cl = cl_lab, m = meat / Wden)[, list(m = sum(m)), by = "cl"]
    }
    return(out_c)
  }

  score <- as.numeric(score)
  n0 <- length(score)

  if (n0 == 0L) {
    return(list(
      coef = NA_real_, se = NA_real_, t = NA_real_,
      N = 0L, G = 0L, rank_adj = rank_adj, df = NA_real_
    ))
  }

  if (is.null(w)) {
    w <- rep(1.0, n0)
  } else {
    w <- as.numeric(w)
  }

  if (length(w) != n0) {
    stop("`w` must be NULL or have the same length as `score`.", call. = FALSE)
  }

  ## `w_sandwich` lets the caller use a different (typically row-level, not
  ## pooled/broadcast) weight inside the cluster sandwich than the one used
  ## to compute `theta` itself. This matters if `w` were ever pooled to a
  ## constant within some group: using that same constant inside the
  ## sandwich would erase real per-cluster heterogeneity in the underlying
  ## quantity and inflate the reported SE. Defaults to `w`, reproducing the
  ## original single-weight formula exactly. A row with an
  ## invalid (non-finite/negative) `w_sandwich` -- e.g. weight = 0 leaving a
  ## row's nuisance fit unpopulated upstream -- falls back to that row's own
  ## `w` instead of being dropped from `ok`: `w_sandwich` must only affect
  ## the sandwich term, never silently shrink the sample `theta` is computed
  ## from.
  if (is.null(w_sandwich)) {
    w_sandwich <- w
  } else {
    w_sandwich <- as.numeric(w_sandwich)
    if (length(w_sandwich) != n0) {
      stop("`w_sandwich` must be NULL or have the same length as `score`.", call. = FALSE)
    }
    bad_ws <- !is.finite(w_sandwich) | w_sandwich < 0
    w_sandwich[bad_ws] <- w[bad_ws]
  }

  if (is.null(cl)) {
    cl <- seq_len(n0)
  } else {
    if (length(cl) != n0) {
      stop("`cl` must be NULL or have the same length as `score`.", call. = FALSE)
    }
  }

  ok <- is.finite(score) & is.finite(w) & w >= 0 &
    is.finite(w_sandwich) & w_sandwich >= 0 & !is.na(cl)

  if (!any(ok)) {
    return(list(
      coef = NA_real_, se = NA_real_, t = NA_real_,
      N = 0L, G = 0L, rank_adj = rank_adj, df = NA_real_
    ))
  }

  score <- score[ok]
  w <- w[ok]
  w_sandwich <- w_sandwich[ok]
  cl <- cl[ok]
  cl_lab <- cl

  cl <- as.integer(factor(cl, exclude = NULL))

  rank_adj <- as.numeric(rank_adj)
  if (length(rank_adj) != 1L || !is.finite(rank_adj) || rank_adj < 0) {
    stop("`rank_adj` must be a single nonnegative finite number.", call. = FALSE)
  }

  dt0 <- data.table::data.table(score = score, w = w, w_sandwich = w_sandwich, cl = cl)

  gb <- data.table::data.table(
    cl = unique(cl),
    U = gsum(w * score, cl),
    W = gsum(w, cl),
    Wsand = gsum(w_sandwich, cl)
  )

  G <- nrow(gb)
  U <- ksum(gb$U)
  W <- ksum(gb$W)

  if (!is.finite(W) || W <= 0) {
    return(list(
      coef = NA_real_, se = NA_real_, t = NA_real_,
      N = length(score), G = G, rank_adj = rank_adj, df = NA_real_
    ))
  }

  theta <- U / W
  ug <- gb$U - theta * gb$Wsand

  ## Same fixest/Stata-style ssc correction as the centered branch above --
  ## see the comment there. N is the row count, not the cluster count.
  N <- length(score)
  df <- (G - 1) * (N - 1 - rank_adj) / (N - 1)

  if (G < 2L || df <= 0 || !is.finite(df)) {
    se <- NA_real_
  } else {
    se <- sqrt((G / df) * ksum(ug^2)) / abs(W)
    if (!is.finite(se)) se <- NA_real_
  }

  out <- list(
    coef = theta,
    se = se,
    t = theta / se,
    N = length(score),
    G = G,
    rank_adj = rank_adj,
    df = df
  )
  if (return_infl) {
    out$infl <- data.table::data.table(cl = cl_lab, m = (score * w - theta * w_sandwich) / W)[
      , list(m = sum(m)), by = "cl"]
  }
  out
}


## Correlation of the chosen train statistics of K cells from their cluster-level influence
## vectors (see run_one_cell_idx(): sum_g infl_g^2 * G/df == se^2). Cells share a cluster when
## the same unit appears in several stacked rows. Returns NULL (caller falls back to identity)
## if influence vectors are missing or do not reproduce the reported standard errors.
cell_corr_from_u <- function(u_list) {
  K <- length(u_list)
  if (K == 0L || any(vapply(u_list, is.null, logical(1)))) return(NULL)
  cl <- sort(unique(unlist(lapply(u_list, function(z) names(z$u)))))
  M <- matrix(0, length(cl), K)
  for (i in seq_len(K)) M[match(names(u_list[[i]]$u), cl), i] <- u_list[[i]]$u
  sc <- vapply(u_list, function(z) sqrt(z$G / z$df), numeric(1))
  V <- crossprod(M) * outer(sc, sc)
  se <- vapply(u_list, function(z) z$se, numeric(1))
  if (!all(is.finite(V)) || !all(is.finite(se)) || any(abs(sqrt(diag(V)) / se - 1) > 1e-4)) {
    warning("screen = \"power\": influence-based standard errors do not match the reported ones; ",
            "ignoring correlations between cells in a group.", call. = FALSE)
    return(NULL)
  }
  stats::cov2cor(V + diag(1e-10, K))
}

## P(at least one rejection) when U = -T ~ N(a, Sigma) and cell k is rejected if U_k >= qnorm(1 - alpha_j).
## Genz-Bretz is randomized: the seed is fixed per call and the caller's RNG state restored.
power_union <- function(a, Sigma, alpha_j) {
  cc <- stats::qnorm(1 - alpha_j)
  if (length(a) == 1L) return(1 - stats::pnorm(cc, a, sqrt(Sigma[1L, 1L])))
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(20240101L)
  pr <- tryCatch(
    mvtnorm::pmvnorm(upper = rep(cc, length(a)), mean = a, sigma = Sigma,
                     algorithm = mvtnorm::GenzBretz(abseps = 1e-5, maxpts = 50000L))[1L],
    error = function(e) prod(stats::pnorm(cc, a, sqrt(diag(Sigma))))
  )
  1 - pr
}

## Training-side screen over candidate groups ordered by their training t-statistic
## (smallest = most negative = most promising). Shared by forest_test() and the
## stack = FALSE post-hoc selection.
##
## screen = "power": keep the set of candidates that maximizes the predicted
## probability that at least one of them is rejected by a Holm test on the held-out half.
## The held-out statistics are predicted as N(-t, (1 + phi) R) (plug-in with prediction
## variance, no prior; R = training-side correlation of the estimators, from `u`, the
## cluster-level influence vectors indexed by `train_row_id`; identity if unavailable).
## The set is found by greedy forward search (options(ivtest.power_search = "prefix") restricts
## it to nested sets of the t-ranked cells). The model only affects which cells are carried
## forward, never the validity of the test.
## The final Holm runs over all selected rows of all groups (including the other sample
## direction when sample is not pooled): assuming every group selects as many cells as this one,
## the family has n_groups * j members and the level is alpha / (n_groups * j).
select_groups_screen <- function(dt_grp, t_col = "sel_t", alpha = 0.05, screen = "stepdown",
                                 u = NULL, phi = ivt_getOption("ivtest.power_phi", 1), n_groups = 1L) {
  tt <- dt_grp[[t_col]]
  ok <- is.finite(tt)
  if (!any(ok)) return(dt_grp[0])

  d <- data.table::copy(dt_grp[ok])
  data.table::setorderv(d, t_col)

  if (screen == "none") return(d)
  if (screen == "minimum") return(d[1L])

  if (screen == "power") {
    Kmax <- min(nrow(d), 10L)
    a <- -d[[t_col]][seq_len(Kmax)]
    if (Kmax == 1L || a[1L] <= 0) return(d[1L])
    R <- NULL
    if (!is.null(u) && "train_row_id" %in% names(d)) R <- cell_corr_from_u(u[d$train_row_id[seq_len(Kmax)]])
    if (is.null(R)) R <- diag(Kmax)
    ## drop candidates that are (numerically) identical to a stronger one: a singular covariance
    ## would make a duplicate look like a second independent chance
    keep <- rep(TRUE, Kmax)
    for (i in seq_len(Kmax)) if (keep[i]) keep[seq_len(Kmax) > i & abs(R[i, ]) > 0.9999] <- FALSE
    pos <- which(keep)
    a <- a[pos]; R <- R[pos, pos, drop = FALSE]
    pw_set <- function(S) {
      power_union(a[S], (1 + phi) * R[S, S, drop = FALSE], alpha / (n_groups * length(S)))
    }
    if (identical(ivt_getOption("ivtest.power_search", "greedy"), "prefix")) {
      ## nested sets of the t-ranked cells
      pw <- vapply(seq_along(a), function(j) pw_set(seq_len(j)), numeric(1))
      S <- seq_len(which(pw >= max(pw) - 1e-9)[1L])
    } else {
      ## greedy forward search: start from the strongest cell, add the cell with the largest gain
      ## in predicted power given the correlation with the set, stop when none improves it
      S <- 1L
      cur <- pw_set(S)
      repeat {
        cand <- setdiff(seq_along(a), S)
        if (!length(cand)) break
        gains <- vapply(cand, function(k) pw_set(c(S, k)), numeric(1))
        b <- which.max(gains)
        if (gains[b] <= cur + 1e-9) break
        S <- c(S, cand[b]); cur <- gains[b]
      }
    }
    return(d[pos[sort(S)]])
  }

  if (screen == "negative") {
    thr <- stats::qnorm(alpha / nrow(d))
    keep <- d[get(t_col) <= thr]
    if (nrow(keep) == 0L) keep <- d[1L]
    return(keep)
  }

  if (screen == "nonpositive") {
    thr <- stats::qnorm(1 - alpha / nrow(d))
    keep <- d[get(t_col) < thr]
    if (nrow(keep) == 0L) keep <- d[1L]
    return(keep)
  }

  if (screen == "stepdown") {
    keep_n <- 1L
    if (nrow(d) >= 2L) {
      p <- p_from_t(d[[t_col]], if ("df" %in% names(d)) d[["df"]] else NULL)
      for (r in 2:nrow(d)) {
        p_top <- p[seq_len(r)]
        p_holm <- stats::p.adjust(p_top, method = "holm")
        if (p_holm[r] <= alpha) keep_n <- r else break
      }
    }
    return(d[seq_len(keep_n)])
  }

  if (screen == "fgk_relevant") {
    thr <- stats::qnorm(1 - alpha / nrow(d))
    keep <- d[get(t_col) < thr]

    ## Fallback at the level at which select_groups_screen()
    ## is called. Therefore if select includes yval/dval/sample,
    ## this fallback is global over those dimensions.
    if (nrow(keep) == 0L) keep <- d[1L]

    return(keep)
  }

  d[1L]
}

## Selection among the training cells in `train_all` (needs columns cell_id, sample, t,
## train_row_id and all margin columns). Returns the selected rows of `train_all`.
## Extracted unchanged from forest_test() so that stack = FALSE can apply the
## identical rule after the per-block fits have been appended.
select_train_cells <- function(train_all,
                               select_margins,
                               select_sample,
                               pool_sample,
                               adjust_cols,
                               sample_col,
                               alpha,
                               screen,
                               sample_pool_after_margin_select,
                               train_u = NULL) {

  select_keep_ids <- function(cand, choose_by, id_by, alpha) {
    choose_by <- intersect(choose_by, names(cand))
    id_by <- intersect(id_by, names(cand))

    if (length(id_by) == 0L) {
      stop("No valid id columns found in cand.")
    }

    n_groups <- if (length(choose_by) == 0L) 1L else nrow(unique(cand[, .SD, .SDcols = choose_by]))

    if (length(choose_by) == 0L) {
      out <- select_groups_screen(cand, alpha = alpha, screen = screen, u = train_u, n_groups = n_groups)
      return(unique(out[, .SD, .SDcols = id_by]))
    }

    ## Columns in choose_by are excluded from .SD by data.table.
    ## Therefore only ask .SD for id columns that are not also by-columns.
    id_nonby <- setdiff(id_by, choose_by)

    out <- cand[
      ,
      {
        sel <- select_groups_screen(.SD, alpha = alpha, screen = screen, u = train_u, n_groups = n_groups)

        if (length(id_nonby) > 0L) {
          sel[, .SD, .SDcols = id_nonby]
        } else {
          ## Needed when all id_by columns are in choose_by.
          ## Return one row per selected candidate; data.table will add choose_by.
          data.table::data.table(.selected_row__ = seq_len(nrow(sel)))
        }
      },
      by = choose_by
    ]

    if (".selected_row__" %in% names(out)) {
      out[, .selected_row__ := NULL]
    }

    unique(out[, .SD, .SDcols = id_by])
  }

  if (sample_pool_after_margin_select) {

    ## Do NOT select margins using sample-pooled training statistics.
    ## Select separately by training sample.
    cand_by <- unique(c(
      adjust_cols,
      sample_col,
      select_margins,
      "cell_id"
    ))

    cand <- train_all[
      ,
      .(sel_t = kmean(t, na.rm = TRUE), train_row_id = train_row_id[1L]),
      by = cand_by
    ]

    choose_by <- unique(c(
      adjust_cols,
      sample_col
    ))

    id_by <- cand_by

    keep_ids <- select_keep_ids(
      cand = cand,
      choose_by = choose_by,
      id_by = id_by,
      alpha = alpha
    )

    selected_train <- merge(
      train_all,
      unique(keep_ids),
      by = id_by,
      all = FALSE,
      sort = FALSE
    )

  } else {

    agg_by <- unique(c(
      adjust_cols,
      sample_col,
      select_margins,
      "cell_id"
    ))

    cand <- train_all[
      ,
      .(sel_t = kmean(t, na.rm = TRUE), train_row_id = train_row_id[1L]),
      by = agg_by
    ]

    choose_by <- c(
      adjust_cols,
      if (!select_sample && !pool_sample) sample_col else character()
    )

    id_by <- unique(c(
      adjust_cols,
      sample_col,
      select_margins,
      "cell_id"
    ))

    n_groups <- if (length(choose_by) == 0L) 1L else nrow(unique(cand[, .SD, .SDcols = choose_by]))

    if (length(choose_by) == 0L) {
      keep_ids <- select_groups_screen(
        cand,
        alpha = alpha,
        screen = screen,
        u = train_u,
        n_groups = n_groups
      )[, .SD, .SDcols = id_by]
    } else {
      keep_ids <- cand[
        ,
        select_groups_screen(.SD, alpha = alpha, screen = screen, u = train_u, n_groups = n_groups),
        by = choose_by
      ][, .SD, .SDcols = id_by]
    }

    selected_train <- merge(
      train_all,
      unique(keep_ids),
      by = id_by,
      all = FALSE,
      sort = FALSE
    )
  }

  selected_train
}

## CART version of finalize_deferred_selection(): `res` holds the appended output of every
## block run with CART_test(defer_selection = TRUE), i.e. all locally screened candidate
## leaves tested and `leaf_candidates` (the stacked code's leaf_tbl_use) returned. Applies
## CART_test()'s choice among fit groups jointly over all blocks and keeps the matching
## train relevance flags / held-out test rows. A training leaf is identified by
## (margins, sample = training sample, leaf); its test row by (margins, sample = other
## sample, leaf).
finalize_deferred_selection_cart <- function(res, margins, select, alpha, screen,
                                             sample_col = "sample") {
  select_sample  <- sample_col %in% select
  select_margins <- intersect(select, margins)
  final_keep_margins <- setdiff(margins, select_margins)

  lt <- data.table::copy(res$leaf_candidates)
  lt[, fit_id := if (length(margins) > 0L) {
    data.table::frankv(lt[, .SD, .SDcols = margins], ties.method = "dense")
  } else {
    1L
  }]

  choice_group_cols <- unique(c(final_keep_margins, if (!select_sample) "train_s"))

  if (length(choice_group_cols) == 0L) {
    sel_tbl <- cart_choose_group_selection(
      lt[, .(fit_id, train_s, leaf, t, fgk_keep)], screen, alpha
    )[, .(best_fit_id, best_train_s, sel_leaves)]
  } else {
    sel_tbl <- lt[
      ,
      cart_choose_group_selection(.SD[, .(fit_id, train_s, leaf, t, fgk_keep)], screen, alpha),
      by = choice_group_cols
    ]
  }

  sel_tbl <- sel_tbl[is.finite(best_fit_id) & is.finite(best_train_s)]
  selected <- sel_tbl[, .(leaf = unique(as.integer(unlist(sel_leaves, use.names = FALSE)))),
                      by = .(fit_id = best_fit_id, train_s = best_train_s)]

  keys <- unique(lt[, .SD, .SDcols = unique(c("fit_id", "train_s", "leaf", margins))])
  selected <- merge(selected, keys, by = c("fit_id", "train_s", "leaf"), sort = FALSE)

  tr_keys <- selected[, .SD, .SDcols = c(margins, "train_s", "leaf")]
  data.table::setnames(tr_keys, "train_s", sample_col)
  te_keys <- data.table::copy(tr_keys)
  te_keys[, (sample_col) := data.table::fifelse(get(sample_col) == 1L, 2L, 1L)]
  key_cols <- c(margins, sample_col, "leaf")

  R <- res$results
  tr <- R[train == TRUE]
  te <- R[train == FALSE]
  tr[, relevant := 0L]
  tr[tr_keys, on = key_cols, relevant := 1L]
  te_idx <- unique(te[te_keys, on = key_cols, which = TRUE, nomatch = NULL])
  te <- te[sort(te_idx)]

  if (nrow(te) == 0L) stop("Testing subset is empty (after selection).")

  ## CART_test() returns the test rows first (setorder(results, train)).
  res$results <- data.table::rbindlist(list(te, tr), use.names = TRUE, fill = TRUE)
  res$leaf_candidates <- NULL
  res
}

## ivtest(stack = FALSE): `res` holds the appended output of every block, each run with
## defer_selection = TRUE (all training cells kept, all test rows computed, `train_cells`
## returned with globally unique cell_id/train_row_id and the global margin columns).
## Applies the training-side selection jointly over all blocks, exactly as the stacked
## forest_test() would have, and drops the test rows (and Xmeans/shares rows) of
## everything that was not selected.
finalize_deferred_selection <- function(res, margins, pool, select, alpha, screen,
                                        sample_col = "sample") {
  pool_sample   <- sample_col %in% pool
  select_sample <- sample_col %in% select
  pool_margins   <- intersect(pool, margins)
  select_margins <- intersect(select, margins)
  cell_cols   <- setdiff(margins, pool_margins)
  adjust_cols <- setdiff(cell_cols, select_margins)

  sample_pool_after_margin_select <-
    pool_sample && length(select_margins) > 0L && !select_sample

  tc <- data.table::copy(res$train_cells)
  tc[, train_row_id := .I]

  selected_train <- select_train_cells(
    train_all = tc,
    select_margins = select_margins,
    select_sample = select_sample,
    pool_sample = pool_sample,
    adjust_cols = adjust_cols,
    sample_col = sample_col,
    alpha = alpha,
    screen = screen,
    sample_pool_after_margin_select = sample_pool_after_margin_select
  )

  train_out <- data.table::copy(tc)
  train_out[, relevant := as.integer(train_row_id %in% selected_train$train_row_id)]
  train_out[, c("cell_id", "train_row_id") := NULL]

  ## Test keys: the opposite sample of each selected training cell.
  key_cols <- intersect(
    unique(c(
      adjust_cols,
      if (!pool_sample || sample_pool_after_margin_select) sample_col else character(),
      select_margins
    )),
    names(selected_train)
  )
  keys <- unique(selected_train[, .SD, .SDcols = key_cols])
  if (sample_col %in% names(keys)) {
    keys[, (sample_col) := data.table::fifelse(get(sample_col) == 1L, 2L, 1L)]
  }

  semi_join <- function(tbl, by) {
    if (is.null(tbl)) return(NULL)
    by <- intersect(by, names(tbl))
    if (length(by) == 0L) return(tbl)
    idx <- unique(tbl[keys, on = by, which = TRUE, nomatch = NULL])
    tbl[sort(idx)]
  }

  test_all <- res$results[train == FALSE]

  if (sample_pool_after_margin_select) {
    nonsample_key <- setdiff(key_cols, sample_col)
    common <- if (length(nonsample_key) > 0L) {
      keys[, .(n = data.table::uniqueN(get(sample_col))), by = nonsample_key][n == 2L, .SD, .SDcols = nonsample_key]
    } else {
      NULL
    }
    is_common <- function(tbl) {
      if (is.null(common) || nrow(common) == 0L) return(rep(FALSE, nrow(tbl)))
      seq_len(nrow(tbl)) %in% tbl[common, on = nonsample_key, which = TRUE, nomatch = NULL]
    }
    pooled <- test_all[.test_kind == "pooled"]
    pooled <- pooled[is_common(pooled)]
    single <- test_all[.test_kind == "sample"]
    single <- single[!is_common(single)]
    single <- semi_join(single, key_cols)
    test_kept <- data.table::rbindlist(list(pooled, single), use.names = TRUE, fill = TRUE)
  } else {
    test_kept <- semi_join(test_all, key_cols)
  }
  if (".test_kind" %in% names(test_kept)) test_kept[, .test_kind := NULL]

  if (nrow(test_kept) == 0L) stop("Testing subset is empty (after selection).")

  res$results <- data.table::rbindlist(list(train_out, test_kept), use.names = TRUE, fill = TRUE)
  res$Xmeans  <- semi_join(res$Xmeans, key_cols)
  ## shares keeps a row for every key (share_all), with share = 0 where nothing was tested.
  if (!is.null(res$shares)) {
    by_sh <- intersect(key_cols, names(res$shares))
    if (length(by_sh) > 0L) {
      hit <- unique(res$shares[keys, on = by_sh, which = TRUE, nomatch = NULL])
      res$shares[setdiff(seq_len(nrow(res$shares)), hit), share := 0]
    }
  }

  res$train_cells <- NULL
  res$sample_pool_after_margin_select <- sample_pool_after_margin_select
  res$sample_design <- if (sample_pool_after_margin_select) {
    "pooled_matching_after_sample_specific_margin_selection"
  } else if (pool_sample) {
    "pooled"
  } else if (select_sample) {
    "selected_then_separate"
  } else {
    "separate"
  }
  res
}

####### FIND OPTIMAL CUTOFF AND TEST #############
forest_test <- function(
    data,
    cluster = NULL,
    weight  = NULL,
    sample  = "sample",
    pred    = "pred",
    pred_o  = "pred_o",
    sort_pred = NULL,
    sort_pred_o = NULL,
    scores  = "scores",
    scores_test = NULL,
    resid_outcome_test = NULL,
    tau_test = NULL,
    x_names = NULL,
    minsize = 50L,
    arm = NULL,
    arm_weight = NULL,
    miness = 10,
    infoz = NULL,
    infod = NULL,
    minvar = 0,
    margins = NULL,
    pool = NULL,
    select = NULL,
    gridpoints = NULL,
    store_grid = TRUE,
    verbose = FALSE,
    screen = c("stepdown", "none", "minimum", "negative", "nonpositive", "fgk_relevant", "power"),
    alpha = 0.05,
    fe_expr = NULL,
    fe_rank_adj = !is.null(fe_expr),
    x_rank_vars = character(0),
    sandwich = NULL,
    center = NULL,
    resid_treat = NULL,
    resid_outcome = NULL,
    sample_weight = NULL,
    recenter_propensity = FALSE,
    recenter_binary = FALSE,
    v = NULL,
    center_inv_v = FALSE,
    defer_selection = FALSE,
    return_u = FALSE
) {

  stopifnot(data.table::is.data.table(data))
  screen <- match.arg(screen)
  ## influence vectors of the chosen train statistics: needed by screen = "power" (cross-cell correlations)
  need_u <- isTRUE(return_u) || screen == "power"

  sample_col <- as.character(sample)
  pred_col   <- as.character(pred)
  pred_o_col <- as.character(pred_o)
  scores_col <- as.character(scores)
  weight_col <- if (is.null(weight)) NULL else as.character(weight)
  sandwich_col <- if (is.null(sandwich)) NULL else as.character(sandwich)

  ## See CART_test() for the meaning of `center`/`resid_treat`/
  ## `resid_outcome`/`sample_weight` -- same opt-in with-intercept test-side
  ## evaluation, applied only to the final held-out-sample crv1_mean() calls
  ## below, never to the training-side search/screening calls above them.
  center_col <- if (is.null(center)) NULL else as.character(center)
  resid_treat_col <- if (is.null(resid_treat)) NULL else as.character(resid_treat)
  resid_outcome_col <- if (is.null(resid_outcome)) NULL else as.character(resid_outcome)
  sample_weight_col <- if (is.null(sample_weight)) NULL else as.character(sample_weight)
  use_centering <- !is.null(center_col) && !is.null(resid_treat_col) && !is.null(resid_outcome_col)

  ## `recenter_propensity`/`v`: the narrower test-side/global-side fix for
  ## rows that are NOT centered -- see crv1_mean()'s own docs for the
  ## rationale. Reuses `resid_treat_col`/`resid_outcome_col` from the
  ## centering machinery above (same columns, different formula) and the
  ## already-existing `pred_col` (the causal forest's own per-row CATE
  ## prediction, used as tau) plus one new column, `v` (the per-row
  ## fitted/closed-form conditional variance, i.e. `scores_v`).
  v_col <- if (is.null(v)) NULL else as.character(v)
  can_recenter <- rp_active(recenter_propensity) &&
    !is.null(resid_treat_col) && !is.null(resid_outcome_col) && !is.null(v_col)
  rp_mode <- recenter_propensity

  stopifnot(length(sample_col) == 1L, sample_col %in% names(data))
  stopifnot(length(pred_col)   == 1L, pred_col   %in% names(data))
  stopifnot(length(pred_o_col) == 1L, pred_o_col %in% names(data))
  stopifnot(length(scores_col) == 1L, scores_col %in% names(data))
  stopifnot(is.numeric(minsize), length(minsize) == 1L, is.finite(minsize), minsize >= 1L)

  if (!is.null(weight_col)) stopifnot(weight_col %in% names(data))
  if (!is.null(sandwich_col)) stopifnot(sandwich_col %in% names(data))
  if (use_centering) {
    stopifnot(
      center_col %in% names(data),
      resid_treat_col %in% names(data),
      resid_outcome_col %in% names(data),
      is.null(sample_weight_col) || sample_weight_col %in% names(data)
    )
  }
  if (can_recenter || (use_centering && isTRUE(center_inv_v))) stopifnot(v_col %in% names(data))

  if (!is.null(cluster)) {
    cluster_col <- as.character(cluster)
    stopifnot(length(cluster_col) == 1L, cluster_col %in% names(data))
  } else {
    cluster_col <- NULL
  }

  if (is.null(margins)) margins <- character()
  margins <- as.character(margins)
  if (length(margins) > 0L) stopifnot(all(margins %in% names(data)))

  if (!is.null(x_names)) {
    x_names <- as.character(x_names)
    stopifnot(length(x_names) >= 1L, all(x_names %in% names(data)))
  }

  allowed_dim <- unique(c(margins, sample_col))

  if (is.null(pool)) pool <- character()
  pool <- unique(as.character(pool))
  bad_pool <- setdiff(pool, allowed_dim)
  if (length(bad_pool) > 0L) {
    stop("pool contains invalid names: ", paste(bad_pool, collapse = ", "))
  }

  if (is.null(select)) select <- character()
  select <- unique(as.character(select))
  bad_select <- setdiff(select, allowed_dim)
  if (length(bad_select) > 0L) {
    stop("select contains invalid names: ", paste(bad_select, collapse = ", "))
  }

  pool_sample   <- sample_col %in% pool
  select_sample <- sample_col %in% select

  if (pool_sample && select_sample) {
    stop("`sample` cannot appear in both `pool` and `select`.")
  }

  pool_margins   <- intersect(pool, margins)
  select_margins <- intersect(select, margins)

  overlap_margins <- intersect(pool_margins, select_margins)

  if (length(overlap_margins) > 0L) {
    stop(
      "forest_test() does not allow any margin or sample in both `pool` and `select`: ",
      paste(overlap_margins, collapse = ", ")
    )
  }

  ## Special valid version of pool="sample" with margin selection:
  ## select margins separately by training sample, test separately by holdout sample,
  ## then raw-pool only margin keys selected by both sample directions.
  sample_pool_after_margin_select <-
    pool_sample &&
    length(select_margins) > 0L &&
    !select_sample

  ## Deferred selection with pooled samples: test sample-specifically AND pooled, so the
  ## post-hoc screen can pick whichever matches (see the defer branch further below).
  if (isTRUE(defer_selection) && pool_sample) sample_pool_after_margin_select <- TRUE

  pool_before_margins <- pool_margins
  separate_select_margins <- select_margins
  cell_cols <- setdiff(margins, pool_before_margins)
  adjust_cols <- setdiff(cell_cols, select_margins)

  test_by <- unique(c(
    adjust_cols,
    separate_select_margins,
    if (!pool_sample || sample_pool_after_margin_select) sample_col else character()
  ))

  do_shares <- (length(pool_margins) > 0L)

  search_grid_on <- !is.null(gridpoints)
  if (search_grid_on) {
    stopifnot(is.numeric(gridpoints), length(gridpoints) == 1L,
              is.finite(gridpoints), gridpoints >= 2)
    gridpoints <- as.integer(gridpoints)
  }

  n <- nrow(data)
  samp <- as.integer(data[[sample_col]])
  stopifnot(all(samp %in% c(1L, 2L)))

  predv   <- as.numeric(data[[pred_col]])
  predov  <- as.numeric(data[[pred_o_col]])
  ## Sort key for the subgroup search (cutoffs live on this scale). Defaults to
  ## the raw predictions; `predv` stays the tau baseline for recentering.
  sortv   <- if (is.null(sort_pred)) predv else as.numeric(data[[as.character(sort_pred)]])
  sortov  <- if (is.null(sort_pred_o)) predov else as.numeric(data[[as.character(sort_pred_o)]])
  scorev  <- as.numeric(data[[scores_col]])
  ## Held-out-stage scores. Differ from `scorev` only when the score depends on
  ## a data-driven object learned within a sample half (ivtest's multivalued
  ## MW sets): the search above uses each half's own scores, the final test on
  ## the held-out half uses scores built from the OTHER half's fit.
  scorev_test <- scorev
  if (!is.null(scores_test)) {
    st__ <- as.numeric(data[[as.character(scores_test)]])
    scorev_test[!is.na(st__)] <- st__[!is.na(st__)]
  }

  wv <- if (!is.null(weight_col)) as.numeric(data[[weight_col]]) else rep(1.0, n)
  wv[!is.finite(wv)] <- 0

  wv_sandwich <- if (!is.null(sandwich_col)) as.numeric(data[[sandwich_col]]) else NULL

  resid_treat_v <- if (use_centering || can_recenter) as.numeric(data[[resid_treat_col]]) else NULL
  resid_outcome_v <- if (use_centering || can_recenter) as.numeric(data[[resid_outcome_col]]) else NULL
  ## Held-out-stage outcome residuals: as `scores_test`, differ from `resid_outcome_v` only for rows whose
  ## pseudo-outcome depends on a set learned within a sample half (KR with sets = "learned").
  resid_outcome_v_test <- resid_outcome_v
  if (!is.null(resid_outcome_v) && !is.null(resid_outcome_test)) {
    ro__ <- as.numeric(data[[as.character(resid_outcome_test)]])
    resid_outcome_v_test[!is.na(ro__)] <- ro__[!is.na(ro__)]
  }
  ## Held-out-stage effect predictions, likewise: the recentring must use the prediction for the set that is tested.
  predv_test <- predv
  if (!is.null(tau_test)) {
    pt__ <- as.numeric(data[[as.character(tau_test)]])
    predv_test[!is.na(pt__)] <- pt__[!is.na(pt__)]
  }
  sample_weight_v <- if (use_centering) {
    if (!is.null(sample_weight_col)) as.numeric(data[[sample_weight_col]]) else rep(1.0, n)
  } else {
    NULL
  }
  center_v <- if (use_centering) as.logical(data[[center_col]]) else NULL
  ## Also needed (beyond can_recenter's own use) whenever the centered
  ## training-side search should weight its ratio by 1/v -- see
  ## `center_inv_v` below -- independently of whether recenter_propensity
  ## happens to also be in play.
  v_v <- if (can_recenter || (use_centering && isTRUE(center_inv_v))) {
    as.numeric(data[[v_col]])
  } else {
    NULL
  }

  clv <- if (!is.null(cluster_col)) {
    as.integer(factor(data[[cluster_col]], exclude = NULL))
  } else {
    seq_len(n)
  }

  dfcost__ <- fit_df_cost(
    data, cells = margins, fe_expr = fe_expr, x_vars = x_rank_vars, weight_col = weight_col,
    cluster_vals = clv, fe_rank_adj = fe_rank_adj
  )

  if (!is.null(arm)) stopifnot(as.character(arm) %in% names(data))
  armv <- if (!is.null(arm)) as.integer(data[[as.character(arm)]]) else rep(NA_integer_, n)
  armwv <- if (!is.null(arm_weight)) as.numeric(data[[as.character(arm_weight)]]) else rep(NA_real_, n)
  infozv <- if (!is.null(infoz)) as.numeric(data[[as.character(infoz)]]) else rep(NA_real_, n)
  infodv <- if (!is.null(infod)) as.numeric(data[[as.character(infod)]]) else rep(NA_real_, n)



  percentile_indices <- function(w, k) {
    n0 <- length(w)
    if (n0 == 0L) return(integer())
    if (n0 <= k) return(seq_len(n0))
    w2 <- w
    w2[!is.finite(w2)] <- 0
    w2[w2 < 0] <- 0
    totw <- ksum(w2)
    if (!is.finite(totw) || totw <= 0) {
      return(unique(as.integer(round(seq(1, n0, length.out = k)))))
    }
    cw <- kcumsum(w2)
    probs <- (seq_len(k)) / (k + 1)
    targets <- probs * cw[n0]
    idx <- vapply(targets, function(tt) which(cw >= tt)[1L], integer(1))
    unique(pmin(pmax(idx, 1L), n0))
  }

  w_mean <- function(x, w) {
    ok <- is.finite(x) & is.finite(w)
    if (!any(ok)) return(NA_real_)
    ksum(w[ok] * x[ok]) / ksum(w[ok])
  }

  w_sd <- function(x, w) {
    ok <- is.finite(x) & is.finite(w)
    if (sum(ok) < 2L) return(NA_real_)
    mu <- ksum(w[ok] * x[ok]) / ksum(w[ok])
    sqrt(ksum(w[ok] * (x[ok] - mu)^2) / ksum(w[ok]))
  }

  cutoff_index <- function(pred_local, cutoff) {
    if (!is.finite(cutoff) || length(pred_local) == 0L) return(NA_integer_)
    ## Check length() on the raw which() result, not which(...)[1L] --
    ## indexing an empty match with [1L] turns integer(0) into NA_integer_
    ## (length 1), which would make the length(j)==0L fallback unreachable.
    j <- which(pred_local >= cutoff)
    if (length(j) == 0L) length(pred_local) else j[1L]
  }

  if (length(cell_cols) == 0L) {
    idx_list <- list(seq_len(n))
    keys_list <- list(NULL)
  } else {
    gid <- data.table::frankv(data[, .SD, .SDcols = cell_cols], ties.method = "dense")
    idx_list <- split(seq_len(n), gid)
    keys_list <- lapply(idx_list, function(idx) data[idx[1L], .SD, .SDcols = cell_cols])
  }

  run_one_cell_idx <- function(idx, key_dt = NULL, cell_id = NA_integer_) {
    s  <- samp[idx]
    pr <- sortv[idx]
    po <- sortov[idx]
    sc <- scorev[idx]
    w  <- wv[idx]
    wsand <- if (!is.null(wv_sandwich)) wv_sandwich[idx] else w
    cl <- clv[idx]

    ## Centered/with-intercept training-side path (need_ols_v rows only):
    ## a completely separate branch built from the raw residualized
    ## regressor/outcome (V/U), never from `score`/`w` at all -- unlike the
    ## uncentered path, this isn't a stabilized version of the same
    ## quantity, it targets a genuinely different (locally re-centered)
    ## object, so it earns its own branch rather than a patch on the
    ## existing one. See the computation block below for why.
    V  <- if (use_centering) resid_treat_v[idx] else NULL
    U  <- if (use_centering) resid_outcome_v[idx] else NULL
    sw <- if (use_centering) sample_weight_v[idx] else NULL
    ctr <- if (use_centering) center_v[idx] else NULL
    cell_centered <- use_centering && length(ctr) > 0L && all(ctr)
    v_local <- if (isTRUE(cell_centered) && isTRUE(center_inv_v)) v_v[idx] else NULL

    dt <- data.table::data.table(
      sample = s,
      pred   = pr,
      pred_o = po,
      score  = sc,
      w      = w,
      wsand  = wsand,
      cl     = cl,
      arm    = armv[idx],
      armw   = armwv[idx],
      infoz  = infozv[idx],
      infod  = infodv[idx],
      rid    = seq_along(idx),
      dfcost = dfcost__[idx]
    )
    if (isTRUE(cell_centered)) {
      dt[, `:=`(V = V, U = U, sw = sw)]
      if (isTRUE(center_inv_v)) {
        if (any(!is.finite(v_local) | v_local <= 0)) {
          stop("`v` must be finite and strictly positive wherever supplied (center_inv_v training-side weighting).", call. = FALSE)
        }
        dt[, rw := sw / v_local]
      } else {
        dt[, rw := sw]
      }
    }

    data.table::setorder(dt, sample, pred)

    ## Degrees of freedom of every candidate prefix (see fit_df_cost()), as on the test side.
    dt[, .df_running := round(kcumsum(dfcost), 8), by = sample]

    dt[, N := seq_len(.N), by = sample]
    dt[, arm_ok := arm_ok_prefix(arm, cl, armw, miness, infoz, infod, minvar), by = sample]

    if (isTRUE(cell_centered)) {
      ## Centered/with-intercept theta(k) and its cluster-robust SE, at
      ## EVERY candidate cutoff k along the sorted `pred` grid, computed
      ## purely from running sums of 5 basic per-row products -- q1..q5
      ## below -- never a per-row division. Mirrors crv1_mean(center=TRUE)
      ## exactly (see ivtest.R's need_ols_v comments for why this,
      ## rather than the through-origin ratio, is the right target): a
      ## through-origin ratio using externally normalized weights only
      ## reproduces classical FWL/OLS for the group it was normalized at,
      ## not for an arbitrary adaptively-chosen candidate cutoff's own
      ## rows.
      ##
      ## theta(k) = Cov_k(V,U) / Var_k(V), both unnormalized (sums, not
      ## divided by Sw), via the standard streaming/weighted-covariance
      ## identity, where S1..S5 are the running (as-of-k) totals of q1..q5.
      ## Still a pure ratio of sums -- exactly like the through-origin
      ## `m := SWY/SW` below -- so no per-row division ever occurs here
      ## either.
      ##
      ## q1..q5 (and hence S1..S5, Wg1..Wg5, and the T_pq sandwich terms
      ## below) are weighted by `rw`, not `sw` directly: rw = sw (target==
      ## "overlap", the original behavior) or rw = sw/v (target=="all",
      ## when center_inv_v is set -- see crv1_mean()'s own docs for why
      ## this reweighting recovers the plain/unweighted-average estimand
      ## instead of the variance-weighted one). Demeaning, however, must
      ## stay `sw`-weighted regardless -- matching what the test-side
      ## crv1_mean(center=TRUE) call does -- so Vbar/Ubar are built from a
      ## separate, always-sw-weighted Sd1/Sd2/Sd3, not from S1/S2/S3.  With
      ## Vbar/Ubar no longer equal to S2/S1, S3/S1, the covariance/variance
      ## identity needs the full (not the S1/S2/S3-collapsed) expansion:
      ##   Cov_k = S4 - Vbar*S3 - Ubar*S2 + Vbar*Ubar*S1
      ##   Var_k = S5 - 2*Vbar*S2 + Vbar^2*S1
      ## which reduces to the original S4-S2*S3/S1, S5-S2^2/S1 exactly when
      ## rw==sw (Vbar=S2/S1, Ubar=S3/S1 in that case). The downstream T_pq/
      ## c1..c5 sandwich construction is unchanged either way -- it only
      ## ever consumes q1..q5, Vbar, Ubar, and m as already-computed inputs,
      ## regardless of which weight built them.
      dt[, `:=`(
        q1 = rw,
        q2 = rw * V,
        q3 = rw * U,
        q4 = rw * V * U,
        q5 = rw * V^2
      )]

      ## Per-cluster running sums of each basic quantity -- same pattern as
      ## WgY/Wg in the uncentered branch, generalized from 2 quantities to
      ## 5 (one per basic product needed to reconstruct the with-intercept
      ## moment below).
      dt[, `:=`(
        Wg1 = kcumsum(q1), Wg2 = kcumsum(q2), Wg3 = kcumsum(q3),
        Wg4 = kcumsum(q4), Wg5 = kcumsum(q5)
      ), by = .(sample, cl)]

      ## Global (within-sample) running sums -- rw-weighted (S1..S5) plus
      ## the always-sw-weighted demeaning sums (Sd1..Sd3).
      dt[, `:=`(
        S1 = kcumsum(q1), S2 = kcumsum(q2), S3 = kcumsum(q3),
        S4 = kcumsum(q4), S5 = kcumsum(q5),
        Sd1 = kcumsum(sw), Sd2 = kcumsum(sw * V), Sd3 = kcumsum(sw * U)
      ), by = sample]

      dt[, `:=`(Vbar = Sd2 / Sd1, Ubar = Sd3 / Sd1)]
      dt[, `:=`(
        covnum = S4 - Vbar * S3 - Ubar * S2 + Vbar * Ubar * S1,
        varden = S5 - 2 * Vbar * S2 + Vbar^2 * S1
      )]
      dt[, m := covnum / varden]

      ## Sandwich "meat": Sigma_g M_g(k)^2, where cluster g's with-
      ## intercept moment contribution M_g(k) = weight*(V-Vbar)*resid,
      ## resid = (U-Ubar) - theta*(V-Vbar), expands into a LINEAR
      ## combination of cluster g's own 5 running sums (Wg1..Wg5) with
      ## coefficients c1..c5 that depend only on the current cutoff's
      ## (Vbar, Ubar, theta) -- so Sigma_g M_g(k)^2 is a quadratic form
      ## using the 15 pairwise telescoped sums T_pq(k) = Sigma_g [cluster
      ## g's running sum of p]*[cluster g's running sum of q], each built
      ## with the exact same squared-difference telescoping trick the
      ## uncentered branch's TA2/TB2/TAB use (generalized from 1 pair to
      ## all 5-choose-2 + 5 = 15 pairs).
      tel <- function(Wp, qp, Wq, qq) Wp * Wq - (Wp - qp) * (Wq - qq)

      dt[, `:=`(
        T11 = kcumsum(tel(Wg1, q1, Wg1, q1)),
        T12 = kcumsum(tel(Wg1, q1, Wg2, q2)),
        T13 = kcumsum(tel(Wg1, q1, Wg3, q3)),
        T14 = kcumsum(tel(Wg1, q1, Wg4, q4)),
        T15 = kcumsum(tel(Wg1, q1, Wg5, q5)),
        T22 = kcumsum(tel(Wg2, q2, Wg2, q2)),
        T23 = kcumsum(tel(Wg2, q2, Wg3, q3)),
        T24 = kcumsum(tel(Wg2, q2, Wg4, q4)),
        T25 = kcumsum(tel(Wg2, q2, Wg5, q5)),
        T33 = kcumsum(tel(Wg3, q3, Wg3, q3)),
        T34 = kcumsum(tel(Wg3, q3, Wg4, q4)),
        T35 = kcumsum(tel(Wg3, q3, Wg5, q5)),
        T44 = kcumsum(tel(Wg4, q4, Wg4, q4)),
        T45 = kcumsum(tel(Wg4, q4, Wg5, q5)),
        T55 = kcumsum(tel(Wg5, q5, Wg5, q5))
      ), by = sample]

      dt[, `:=`(
        c1 = Vbar * Ubar - m * Vbar^2,  # coefficient on q1 (weight)
        c2 = -Ubar + 2 * m * Vbar,      # coefficient on q2 (weight*V)
        c3 = -Vbar,                     # coefficient on q3 (weight*U)
        c4 = 1,                         # coefficient on q4 (weight*V*U)
        c5 = -m                         # coefficient on q5 (weight*V^2)
      )]

      dt[, sumS2 :=
        c1^2 * T11 + c2^2 * T22 + c3^2 * T33 + c4^2 * T44 + c5^2 * T55 +
        2 * (
          c1 * c2 * T12 + c1 * c3 * T13 + c1 * c4 * T14 + c1 * c5 * T15 +
          c2 * c3 * T23 + c2 * c4 * T24 + c2 * c5 * T25 +
          c3 * c4 * T34 + c3 * c5 * T35 +
          c4 * c5 * T45
        )
      ]

      dt[, G := cumsum(!duplicated(cl)), by = sample]

      ## `sumS2` here is an algebraic EXPANSION of a sum-of-squares (same
      ## risk as the uncentered branch's TA2-2m*TAB+m^2*TB2), so floating-
      ## point rounding can push a true-zero value slightly negative --
      ## tolerance scaled by varden^2 since, unlike the uncentered branch,
      ## `sumS2` here is not pre-normalized to an O(1) scale.
      dt[, tol_var := 1e-12 * varden^2]

      if (any(dt$sumS2 < -dt$tol_var & dt$G >= minsize, na.rm = TRUE)) {
        warning(
          "Negative cluster variance encountered in an eligible-size prefix (centered). ",
          "This may indicate numerical instability or problematic weights."
        )
      }

      dt[
        is.finite(sumS2) & sumS2 < 0 & sumS2 >= -tol_var,
        sumS2 := 0
      ]

      ## One extra parameter (the local intercept) is estimated at every
      ## cutoff here, matching crv1_mean(center=TRUE)'s rank_adj + 1. The
      ## nuisance-rank penalty (.df_running) is charged against the running
      ## row count N, not
      ## the running cluster count G -- see crv1_mean()'s matching comment
      ## for why (matches fixest/Stata's default ssc(adj=TRUE,
      ## cluster.adj=TRUE) cluster-robust correction).
      dt[, df := (G - 1) * (N - 1 - .df_running - 1L) / (N - 1)]

      dt[, se := NA_real_]
      dt[
        G >= 2L &
          df > 0 &
          is.finite(varden) & varden != 0 &
          is.finite(sumS2) &
          sumS2 >= 0,
        se := sqrt((G / df) * sumS2) / abs(varden)
      ]
      dt[!is.finite(se) | se <= 0, se := NA_real_]

      dt[, t_stat := NA_real_]
      dt[is.finite(se), t_stat := m / se]

      ## `w` still feeds percentile_indices() below (store_grid); use the
      ## plain sampling weight here, matching what centered mode's `w`
      ## conceptually represents (see crv1_mean(center=TRUE)).
      dt[, w := sw]

    } else {
      ## `a`/`b` (and their cumulative sums WgY/Wg) drive `theta`/`m` -- using
      ## `w`, exactly as before. The per-cluster "meat" terms (dTB2/dTAB) use
      ## `wsand` (via WgSand) instead of `w`, mirroring crv1_mean()'s own
      ## `w_sandwich` argument: using the pooled/broadcast `w` there instead of
      ## the row-level (Z-Z.hat)^2 weight erases real per-cluster heterogeneity
      ## and inflates the reported statistic.
      dt[, `:=`(a = w * score, b = w, bsand = wsand)]
      dt[, `:=`(WgY = kcumsum(a), Wg = kcumsum(b), WgSand = kcumsum(bsand)), by = .(sample, cl)]
      dt[, `:=`(SW = kcumsum(b), SWY = kcumsum(a)), by = sample]
      dt[, m := SWY / SW, by = sample]

      dt[, `:=`(
        dTA2 =  WgY^2 - (WgY - a)^2,
        dTB2 =  WgSand^2  - (WgSand  - bsand)^2,
        dTAB =  WgY * WgSand - (WgY - a) * (WgSand - bsand)
      )]

      dt[, `:=`(
        TA2 = kcumsum(dTA2),
        TB2 = kcumsum(dTB2),
        TAB = kcumsum(dTAB)
      ), by = sample]

      dt[, G := cumsum(!duplicated(cl)), by = sample]

      dt[, sumS2 := (TA2 - 2 * m * TAB + (m^2) * TB2) / (SW^2)]

      tol_var <- 1e-12

      if (any(dt$sumS2 < -tol_var & dt$G >= minsize, na.rm = TRUE)) {
        warning(
          "Negative cluster variance encountered in an eligible-size prefix. ",
          "This may indicate numerical instability or problematic weights."
        )
      }

      dt[
        is.finite(sumS2) & sumS2 < 0 & sumS2 >= -tol_var,
        sumS2 := 0
      ]

      ## Same fixest/Stata-style ssc correction as the centered branch
      ## above -- the rank penalty is charged against N, not G.
      dt[, df := (G - 1) * (N - 1 - .df_running) / (N - 1)]

      dt[, se := NA_real_]

      dt[
        G >= 2L &
          df > 0 &
          SW > 0 &
          is.finite(sumS2) &
          sumS2 >= 0,
        se := sqrt((G / df) * sumS2)
      ]

      dt[
        !is.finite(se) | se <= 0,
        se := NA_real_
      ]

      dt[, t_stat := NA_real_]
      dt[
        is.finite(se),
        t_stat := m / se
      ]
    }

    tau_tr <- dt[G >= minsize & arm_ok, .(tau_tr = min(pred, na.rm = TRUE)), by = sample]

    ## The held-out order is constrained by the instrument parts of the guard only: `infod` is built from `Q`, and
    ## the outcomes of the rows a cutoff is tested on must not enter the choice of that cutoff.
    dt_est <- dt[, .(sample, pred_o, cl, w, arm, armw, infoz)]
    data.table::setorder(dt_est, sample, pred_o)
    dt_est[, G_est := cumsum(!duplicated(cl)), by = sample]
    dt_est[, arm_ok_est := arm_ok_prefix(arm, cl, armw, miness, infoz, NULL, minvar), by = sample]
    tau_est <- dt_est[G_est >= minsize & arm_ok_est, .(tau_est = min(pred_o, na.rm = TRUE)), by = sample]

    if (nrow(tau_tr) < 2L || nrow(tau_est) < 2L) {
      ## Infeasible cell (cannot reach minsize clusters and effective size miness in
      ## each instrument arm in the train or est order of both samples): skipped; the caller warns.
      return(list(skipped = if (!is.null(key_dt) && ncol(key_dt) > 0L) {
        paste(paste(names(key_dt), as.character(key_dt[1, ]), sep = "="), collapse = ", ")
      } else {
        "(all rows)"
      }))
    }

    tau_vec <- c(
      max(as.numeric(c(tau_tr[sample == 1L, tau_tr], tau_est[sample == 2L, tau_est]))),
      max(as.numeric(c(tau_tr[sample == 2L, tau_tr], tau_est[sample == 1L, tau_est])))
    )

    dt[, tau_constraint := data.table::fifelse(sample == 1L, tau_vec[1], tau_vec[2])]

    if (!search_grid_on) {
      dt[, cand_search := TRUE]
    } else {
      dt[, cand_search := {
        idxq <- percentile_indices(w, gridpoints)
        cand <- rep(FALSE, .N)
        cand[idxq] <- TRUE
        cand
      }, by = sample]
    }

    elig <- (dt$pred >= dt$tau_constraint) &
      (dt$G >= minsize) &
      dt$arm_ok &
      dt$cand_search &
      is.finite(dt$t_stat)

    res <- dt[elig, .SD[which.min(t_stat)], by = sample,
              .SDcols = c("G", "N", "m", "se", "t_stat", "pred",
                          ".df_running", "df")]
    ## Cluster-level influence of each chosen train statistic (for cross-cell covariances).
    ## infl_g = (sum over g's rows up to the cutoff of a - m*bsand) / SW  (uncentered), or
    ## M_g / varden (centered); sum_g infl_g^2 * G/df == se^2.
    u_out <- NULL
    if (isTRUE(need_u)) {
      u_out <- lapply(seq_len(nrow(res)), function(i) {
        s_i <- res$sample[i]; N_i <- res$N[i]
        rows <- dt[sample == s_i & N <= N_i]
        last <- rows[.N]
        infl <- if (isTRUE(cell_centered)) {
          M <- rows$rw * (rows$V - last$Vbar) * ((rows$U - last$Ubar) - last$m * (rows$V - last$Vbar))
          ksum_by(M, rows$cl) / last$varden
        } else {
          ksum_by(rows$a - last$m * rows$bsand, rows$cl) / last$SW
        }
        list(sample = s_i, G = res$G[i], df = res$df[i], se = res$se[i], u = infl)
      })
    }
    cut1 <- res[sample == 1L, pred]
    cut2 <- res[sample == 2L, pred]

    if (length(cut1) == 0L || !is.finite(cut1)) cut1 <- tau_vec[1]
    if (length(cut2) == 0L || !is.finite(cut2)) cut2 <- tau_vec[2]

    grid_out <- NULL

    if (store_grid) {
      k_store <- 100L

      grid_out <- dt[, {
        idx_q <- percentile_indices(w, k_store)
        cut_s <- if (.BY$sample == 1L) cut1 else cut2
        idx_c <- cutoff_index(pred, cut_s)
        idx_all <- unique(c(idx_q, idx_c))
        idx_all <- idx_all[is.finite(idx_all)]
        idx_all <- sort(idx_all)

        data.table::data.table(
          tau = pred[idx_all],
          t = t_stat[idx_all]
        )
      }, by = "sample"]

      if (!is.null(key_dt) && ncol(key_dt) > 0L) {
        for (cc in names(key_dt)) grid_out[, (cc) := key_dt[[cc]][1]]
        data.table::setcolorder(grid_out, c(names(key_dt), "sample", "t", "tau"))
      }
    }

    idx_test_by_sample <- list(
      `1` = idx[dt$rid[dt$sample == 2L & dt$pred_o <= cut1]],
      `2` = idx[dt$rid[dt$sample == 1L & dt$pred_o <= cut2]]
    )

    train_out <- data.table::data.table(
      cell_id = cell_id,
      train = TRUE,
      relevant = 0L,
      sample = res$sample,
      G = res$G,
      N = res$N,
      dof_rank = res$.df_running,
      df = res$df,
      coef = res$m,
      stderr = res$se,
      t = res$t_stat,
      tau_cutoff = res$pred,
      p.raw = p_from_t(res$t_stat, res$df)
    )

    if (!is.null(key_dt) && ncol(key_dt) > 0L) {
      for (cc in names(key_dt)) train_out[, (cc) := key_dt[[cc]][1]]
      data.table::setcolorder(train_out, c("cell_id", names(key_dt), "train", "relevant", "sample"))
    }

    list(
      train = train_out,
      grid = grid_out,
      idx_test = idx_test_by_sample,
      u = u_out
    )
  }

  n_cells <- length(idx_list)

  train_list <- vector("list", n_cells)
  grid_list  <- if (store_grid) vector("list", n_cells) else NULL
  idx_test_list <- vector("list", n_cells)
  u_list <- vector("list", n_cells)

  skipped_cells <- character()

  for (g in seq_len(n_cells)) {
    ans <- run_one_cell_idx(idx_list[[g]], keys_list[[g]], cell_id = g)
    if (!is.null(ans$skipped)) {
      skipped_cells <- c(skipped_cells, ans$skipped)
      next
    }
    train_list[[g]] <- ans$train
    idx_test_list[[g]] <- ans$idx_test
    u_list[[g]] <- ans$u
    if (store_grid) grid_list[[g]] <- ans$grid

    if (verbose && (g %% 25L == 0L)) {
      message(sprintf("forest_test: processed %d/%d cells", g, n_cells))
    }
  }

  if (length(skipped_cells) > 0L) {
    if (length(skipped_cells) == n_cells) {
      stop("minsize/miness too large: no cell can reach minsize clusters and effective size miness in each instrument arm in the train and est order of both samples. If the instrument weights are concentrated on a few rows (propensities near 0 or 1), a larger `aipw.clip` helps.")
    }
    warning(
      length(skipped_cells), " of ", n_cells, " cells skipped: they cannot reach minsize clusters and effective size miness ",
      "in each instrument arm in the train or est order of both samples. Skipped: ",
      paste(utils::head(skipped_cells, 5L), collapse = " | "),
      if (length(skipped_cells) > 5L) " | ..." else "",
      call. = FALSE
    )
  }

  train_all <- data.table::rbindlist(train_list, use.names = TRUE, fill = TRUE)
  train_all[, train_row_id := .I]

  train_u_all <- NULL
  if (isTRUE(need_u)) {
    train_u_all <- unlist(u_list, recursive = FALSE)
    if (length(train_u_all) != nrow(train_all)) stop("Internal error: train_u does not align with train_all.")
  }



  grid_out <- if (store_grid) {
    data.table::rbindlist(grid_list, use.names = TRUE, fill = TRUE)
  } else {
    NULL
  }


  selected_train <- train_all
  ## defer_selection (ivtest(stack = FALSE)): keep every training cell; the screen is
  ## applied across all appended blocks afterwards (see finalize_deferred_selection()).
  has_selection <- !isTRUE(defer_selection) &&
    ((length(select_margins) > 0L) || select_sample)

  if (has_selection) {
    selected_train <- select_train_cells(
      train_all = train_all,
      select_margins = select_margins,
      select_sample = select_sample,
      pool_sample = pool_sample,
      adjust_cols = adjust_cols,
      sample_col = sample_col,
      alpha = alpha,
      screen = screen,
      sample_pool_after_margin_select = sample_pool_after_margin_select,
      train_u = train_u_all
    )
  }

  sample_design <- if (sample_pool_after_margin_select) {
    "pooled_matching_after_sample_specific_margin_selection"
  } else if (pool_sample) {
    "pooled"
  } else if (select_sample) {
    "selected_then_separate"
  } else {
    "separate"
  }

  train_out <- data.table::copy(train_all)
  train_out[train_row_id %in% selected_train$train_row_id, relevant := 1L]

  train_out[, c("cell_id", "train_row_id") := NULL]

  idx_test_all <- integer()

  if (nrow(selected_train) > 0L) {
    for (i in seq_len(nrow(selected_train))) {
      cid <- selected_train$cell_id[i]
      s_i <- as.character(selected_train[[sample_col]][i])
      idx_test_all <- c(idx_test_all, idx_test_list[[cid]][[s_i]])
    }
  }

  idx_test_all <- unique(idx_test_all)

  in_test <- rep(FALSE, n)
  if (length(idx_test_all) > 0L) in_test[idx_test_all] <- TRUE
  if (!any(in_test)) stop("Testing subset is empty.")

  selected_test_keys <- NULL

  if (length(separate_select_margins) > 0L) {
    key_cols <- intersect(
      unique(c(
        adjust_cols,
        if (!pool_sample || sample_pool_after_margin_select) sample_col else character(),
        separate_select_margins
      )),
      names(selected_train)
    )

    selected_test_keys <- unique(selected_train[, .SD, .SDcols = key_cols])

    ## selected_train$sample is the training sample.
    ## The final test row lives in the opposite holdout sample.
    if (sample_col %in% names(selected_test_keys)) {
      selected_test_keys[
        ,
        (sample_col) := data.table::fifelse(
          get(sample_col) == 1L,
          2L,
          1L
        )
      ]
    }

  } else {
    selected_test_keys <- NULL
  }

  dt_test <- data.table::data.table(
    rowid = seq_len(n),
    score = scorev_test,
    w = wv,
    w_sandwich = if (!is.null(wv_sandwich)) wv_sandwich else NA_real_,
    cl = clv,
    resid_treat = if (use_centering || can_recenter) resid_treat_v else NA_real_,
    resid_outcome = if (use_centering || can_recenter) resid_outcome_v_test else NA_real_,
    sample_weight = if (use_centering) sample_weight_v else NA_real_,
    center = if (use_centering) center_v else FALSE,
    tau = if (can_recenter) predv_test else NA_real_,
    ## `v_v` is also needed by the centered test when center_inv_v is set (KR/MW with
    ## doubly.robust = FALSE, target = "all"), independently of can_recenter -- it is NULL
    ## otherwise. (Previously gated on can_recenter alone, so stabilize.scores = FALSE gave
    ## v = NA there and crv1_mean() stopped with "`v` must be finite and strictly positive".)
    v = if (!is.null(v_v)) v_v else NA_real_
  )

  if (length(test_by) > 0L) {
    dt_test[, (test_by) := data[, .SD, .SDcols = test_by]]
  }

  dt_test <- dt_test[in_test]

  ## Shared final test-side moment: through-origin by default, or
  ## crv1_mean(..., center=TRUE) -- a fresh with-intercept fit local to
  ## exactly this group's own rows -- whenever centering is requested and
  ## every row of this group is eligible for it. See CART_test() for the
  ## same logic and ivtest.R's need_ols_v for eligibility. Otherwise, when
  ## `recenter_propensity` is on, falls back to crv1_mean(...,
  ## recenter_propensity="hajek") -- the narrower AIPW/FWL-preserving fix (see
  ## crv1_mean()'s own docs) -- rather than the fully uncentered moment.
  run_test_moment <- function(score, w, w_sandwich, cl,
                               resid_treat, resid_outcome, sample_weight, center,
                               tau, v, rank_adj) {
    job_centered <- use_centering && all(as.logical(center), na.rm = FALSE)
    if (isTRUE(job_centered)) {
      crv1_mean(
        resid_outcome, cl = cl, rank_adj = rank_adj,
        center = TRUE, resid_treat = resid_treat, sample_weight = sample_weight,
        v = if (isTRUE(center_inv_v)) v else NULL
      )
    } else if (isTRUE(can_recenter)) {
      crv1_mean(
        score, w, cl, rank_adj = rank_adj,
        w_sandwich = if (!is.null(wv_sandwich)) w_sandwich else NULL,
        recenter_propensity = rp_mode, recenter_binary = recenter_binary,
        resid_treat = resid_treat, resid_outcome = resid_outcome, tau = tau, v = v
      )
    } else {
      crv1_mean(
        score, w, cl, rank_adj = rank_adj,
        w_sandwich = if (!is.null(wv_sandwich)) w_sandwich else NULL
      )
    }
  }

  ## First build the valid final tests.
  ## In sample_pool_after_margin_select mode this is intentionally sample-specific.
  if (length(test_by) == 0L) {
    rank_adj <- df_charge(dfcost__, dt_test$rowid)

    o <- run_test_moment(
      score = dt_test$score, w = dt_test$w, w_sandwich = dt_test$w_sandwich, cl = dt_test$cl,
      resid_treat = dt_test$resid_treat, resid_outcome = dt_test$resid_outcome,
      sample_weight = dt_test$sample_weight, center = dt_test$center,
      tau = dt_test$tau, v = dt_test$v,
      rank_adj = rank_adj
    )

    test_out <- data.table::data.table(
      train = FALSE,
      relevant = 1L,
      sample = NA_integer_,
      G = o$G,
      N = o$N,
      dof_rank = rank_adj,
      df = o$df,
      coef = o$coef,
      stderr = o$se,
      t = o$t,
      tau_cutoff = NA_real_,
      p.raw = p_from_t(o$t, o$df)
    )

    if (!is.null(selected_test_keys) && nrow(selected_test_keys) == 1L) {
      for (cc in separate_select_margins) {
        test_out[, (cc) := selected_test_keys[[cc]][1L]]
      }
    } else if (length(separate_select_margins) > 0L) {
      for (cc in separate_select_margins) test_out[, (cc) := NA]
    }

  } else {
    test_out <- dt_test[, {
      rank_adj <- df_charge(dfcost__, rowid)

      o <- run_test_moment(
        score = score, w = w, w_sandwich = w_sandwich, cl = cl,
        resid_treat = resid_treat, resid_outcome = resid_outcome,
        sample_weight = sample_weight, center = center,
        tau = tau, v = v,
        rank_adj = rank_adj
      )

      data.table::data.table(
        train = FALSE,
        relevant = 1L,
        G = o$G,
        N = o$N,
        dof_rank = rank_adj,
        df = o$df,
        coef = o$coef,
        stderr = o$se,
        t = o$t,
        tau_cutoff = NA_real_,
        p.raw = p_from_t(o$t, o$df)
      )
    }, by = test_by]

    if (!(sample_col %in% names(test_out))) {
      test_out[, (sample_col) := NA_integer_]
    }

    if (!is.null(selected_test_keys)) {
      merge_by <- intersect(
        unique(c(
          adjust_cols,
          if (!pool_sample || sample_pool_after_margin_select) sample_col else character(),
          separate_select_margins
        )),
        names(test_out)
      )
      merge_by <- intersect(merge_by, names(selected_test_keys))

      if (length(merge_by) == 0L) {
        if (nrow(selected_test_keys) == 1L) {
          for (cc in separate_select_margins) {
            test_out[, (cc) := selected_test_keys[[cc]][1L]]
          }
        } else {
          for (cc in separate_select_margins) test_out[, (cc) := NA]
        }
      } else {
        selected_test_keys_u <- unique(selected_test_keys)

        test_out <- merge(
          test_out,
          selected_test_keys_u,
          by = merge_by,
          all.x = TRUE,
          sort = FALSE
        )
      }
    }
  }

  ## Deferred selection with pooled samples: emit both the sample-specific rows and, per
  ## non-sample key, the raw-pooled row. finalize_deferred_selection() keeps the pooled row
  ## when both sample directions are selected for the key and the sample-specific
  ## rows otherwise (same "option 2" rule as below).
  if (isTRUE(defer_selection) && pool_sample) {
    pool_key <- intersect(setdiff(test_by, sample_col), names(test_out))

    test_out_pool <- dt_test[, {
      rank_adj <- df_charge(dfcost__, rowid)

      o <- run_test_moment(
        score = score, w = w, w_sandwich = w_sandwich, cl = cl,
        resid_treat = resid_treat, resid_outcome = resid_outcome,
        sample_weight = sample_weight, center = center,
        tau = tau, v = v,
        rank_adj = rank_adj
      )

      data.table::data.table(
        train = FALSE,
        relevant = 1L,
        G = o$G,
        N = o$N,
        dof_rank = rank_adj,
        df = o$df,
        coef = o$coef,
        stderr = o$se,
        t = o$t,
        tau_cutoff = NA_real_,
        p.raw = p_from_t(o$t, o$df)
      )
    }, by = eval(if (length(pool_key) > 0L) pool_key else NULL)]

    test_out_pool[, (sample_col) := NA_integer_]
    test_out_pool[, .test_kind := "pooled"]
    test_out[, .test_kind := "sample"]

    test_out <- data.table::rbindlist(
      list(test_out, test_out_pool),
      use.names = TRUE,
      fill = TRUE
    )
  }

  ## Now implement option 2:
  ## if both holdout sample directions selected the same non-sample key,
  ## raw-pool those observations; otherwise keep sample-specific rows.
  if (sample_pool_after_margin_select && !isTRUE(defer_selection)) {
    pool_key <- setdiff(test_by, sample_col)
    pool_key <- intersect(pool_key, names(test_out))

    if (length(pool_key) > 0L) {
      common_keys <- test_out[
        ,
        .(n_sample = data.table::uniqueN(get(sample_col))),
        by = pool_key
      ][
        n_sample == 2L,
        .SD,
        .SDcols = pool_key
      ]

      if (nrow(common_keys) > 0L) {
        dt_common <- merge(
          dt_test,
          common_keys,
          by = pool_key,
          all = FALSE,
          sort = FALSE
        )

        test_out_pool <- dt_common[, {
          rank_adj <- df_charge(dfcost__, rowid)

          o <- run_test_moment(
            score = score, w = w, w_sandwich = w_sandwich, cl = cl,
            resid_treat = resid_treat, resid_outcome = resid_outcome,
            sample_weight = sample_weight, center = center,
            tau = tau, v = v,
            rank_adj = rank_adj
          )

          data.table::data.table(
            train = FALSE,
            relevant = 1L,
            G = o$G,
            N = o$N,
            dof_rank = rank_adj,
            df = o$df,
            coef = o$coef,
            stderr = o$se,
            t = o$t,
            tau_cutoff = NA_real_,
            p.raw = p_from_t(o$t, o$df)
          )
        }, by = pool_key]

        test_out_pool[, (sample_col) := NA_integer_]


        test_out_single <- test_out[
          !common_keys,
          on = pool_key
        ]

        test_out <- data.table::rbindlist(
          list(test_out_pool, test_out_single),
          use.names = TRUE,
          fill = TRUE
        )

      }

    } else {
      ## Degenerate case: no non-sample key.
      ## There is nothing meaningful to selectively match on.
      test_out[, sample_pool_status := "separate_unmatched"]
    }
  }

  results_out <- data.table::rbindlist(
    list(train_out, test_out),
    use.names = TRUE,
    fill = TRUE
  )

  global <- global_means_crv1(
    data = data,
    scorev = scorev,
    wv = wv,
    clv = clv,
    by_cols = test_by,
    sample_col = sample_col,
    crv1_mean_fun = crv1_mean,
    dfcost = dfcost__,
    weight_col = weight_col,
    wv_sandwich = wv_sandwich,
    resid_treat_v = if (can_recenter || use_centering) resid_treat_v else NULL,
    resid_outcome_v = if (can_recenter || use_centering) resid_outcome_v else NULL,
    tau_v = if (can_recenter) predv else NULL,
    v_v = v_v,
    center_v = center_v,
    use_centering = use_centering,
    can_recenter = can_recenter,
    recenter_binary = recenter_binary,
    rp_mode = rp_mode,
    sample_weight_v = sample_weight_v,
    center_inv_v = center_inv_v
  )

  Xmeans <- Xmeans_all <- XSD <- NULL

  if (!is.null(x_names)) {
    cols_need <- unique(c(test_by, x_names))
    df_all <- data[, .SD, .SDcols = cols_need]
    df_tst <- data[in_test, .SD, .SDcols = cols_need]

    ## x_names carry an internal "__xf_raw_"/"__xf_res_" namespacing prefix
    ## (added by make_X_residualized_from_FE() to avoid colliding with real
    ## data columns, and to distinguish raw vs. FE-residualized versions of
    ## the same covariate) that is meaningless to a reader of the output --
    ## strip it for display, leaving just the original covariate name. A
    ## covariate that enters both raw and residualized has `.res` in the name
    ## of the residualized column, so this can't introduce duplicate display
    ## names.
    x_names_display <- sub("^__xf_(raw|res)_", "", x_names)

    wmeans_dt <- function(df, w, by_cols) {
      DTtmp <- data.table::as.data.table(df)
      DTtmp[, w__ := w]

      out <- if (length(by_cols) > 0L) {
        DTtmp[, lapply(.SD, function(x) w_mean(as.numeric(x), w__)),
              by = by_cols, .SDcols = x_names]
      } else {
        DTtmp[, lapply(.SD, function(x) w_mean(as.numeric(x), w__)),
              .SDcols = x_names]
      }
      data.table::setnames(out, x_names, x_names_display)
      out
    }

    wsds_dt <- function(df, w, by_cols) {
      DTtmp <- data.table::as.data.table(df)
      DTtmp[, w__ := w]

      out <- if (length(by_cols) > 0L) {
        DTtmp[, lapply(.SD, function(x) w_sd(as.numeric(x), w__)),
              by = by_cols, .SDcols = x_names]
      } else {
        DTtmp[, lapply(.SD, function(x) w_sd(as.numeric(x), w__)),
              .SDcols = x_names]
      }
      data.table::setnames(out, x_names, x_names_display)
      out
    }

    Xmeans <- wmeans_dt(df_tst, wv[in_test], test_by)
    Xmeans_all <- wmeans_dt(df_all, wv, test_by)
    XSD <- wsds_dt(df_all, wv, test_by)
  }

  shares <- NULL

  if (do_shares) {
    denom_by <- c(
      adjust_cols,
      separate_select_margins,
      if (!pool_sample || sample_pool_after_margin_select) sample_col else character()
    )

    denom_by <- intersect(denom_by, names(data))
    cols_need <- intersect(unique(c(denom_by, pool_margins)), names(data))

    DT_all <- data[, .SD, .SDcols = cols_need]
    DT_tst <- data[in_test, .SD, .SDcols = cols_need]

    make_share_combo <- function(DTsub, wsub) {
      DTsub <- data.table::as.data.table(DTsub)
      DTsub[, w := wsub]

      by_num <- intersect(unique(c(denom_by, pool_margins)), names(DTsub))

      if (length(by_num) == 0L) {
        num <- DTsub[, .(w_sum = sum(w))]
      } else {
        num <- DTsub[, .(w_sum = sum(w)), by = by_num]
      }

      if (length(denom_by) == 0L) {
        num[, den_w := sum(DTsub$w)]
      } else {
        den <- DTsub[, .(den_w = sum(w)), by = denom_by]
        num <- num[den, on = denom_by]
      }

      num[, share := ifelse(is.finite(den_w) & den_w > 0, w_sum / den_w, NA_real_)]
      num[, c("w_sum", "den_w") := NULL]
      num
    }

    sh <- make_share_combo(DT_tst, wv[in_test])
    sh_all <- make_share_combo(DT_all, wv)

    data.table::setnames(sh, "share", "share")
    data.table::setnames(sh_all, "share", "share_all")

    by_merge <- intersect(
      unique(c(denom_by, pool_margins)),
      intersect(names(sh), names(sh_all))
    )

    if (length(by_merge) == 0L) {
      shares <- cbind(sh, share_all = sh_all$share_all[1L])
    } else {
      shares <- merge(sh, sh_all, by = by_merge, all = TRUE)
    }

    shares[is.na(share), share := 0.0]
    shares[is.na(share_all), share_all := 0.0]

    data.table::setcolorder(shares, c(denom_by, pool_margins, "share", "share_all"))
  }

  out <- list(
    results = results_out,
    grid = grid_out,
    global = global,
    Xmeans = Xmeans,
    Xmeans_all = Xmeans_all,
    XSD = XSD,
    sample_design = sample_design,
    sample_pool_after_margin_select = sample_pool_after_margin_select
  )

  if (!is.null(shares)) out$shares <- shares
  if (!store_grid) out$grid <- NULL
  if (isTRUE(defer_selection)) out$train_cells <- train_all
  if (isTRUE(return_u)) out$train_u <- train_u_all

  out
}

##USED by overlap and forest_test to estimate global means.
global_means_crv1 <- function(
    data,
    scorev,
    wv,
    clv,
    by_cols = character(),
    sample_col = "sample",
    crv1_mean_fun,
    dfcost,
    weight_col = NULL,
    wv_sandwich = NULL,
    resid_treat_v = NULL,
    resid_outcome_v = NULL,
    tau_v = NULL,
    v_v = NULL,
    center_v = NULL,
    use_centering = FALSE,
    can_recenter = FALSE,
    recenter_binary = FALSE,
    rp_mode = "hajek",
    sample_weight_v = NULL,
    center_inv_v = FALSE,
    infl_cl = NULL
) {
  ## `infl_cl`: cluster labels. When given, the result carries the attribute "infl": for every cell the
  ## influence of each cluster on its coefficient (see crv1_mean(return_infl = TRUE)).
  stopifnot(data.table::is.data.table(data))
  stopifnot(
    is.numeric(scorev),
    is.numeric(wv),
    length(scorev) == length(wv),
    length(wv) == length(clv),
    length(scorev) == nrow(data)
  )
  stopifnot(is.character(by_cols))
  stopifnot(is.character(sample_col), length(sample_col) == 1L)
  stopifnot(is.function(crv1_mean_fun))

  by_cols <- unique(by_cols)

  if (length(by_cols) > 0L) {
    missing <- setdiff(by_cols, names(data))
    if (length(missing)) {
      stop(
        "global_means_crv1: missing grouping columns in data: ",
        paste(missing, collapse = ", "),
        call. = FALSE
      )
    }
  }

  if (!is.null(weight_col)) {
    stopifnot(is.character(weight_col), length(weight_col) == 1L)
    stopifnot(weight_col %in% names(data))
  }

  dt_all <- data.table::data.table(
    rowid = seq_len(nrow(data)),
    score = scorev,
    w = wv,
    w_sandwich = if (!is.null(wv_sandwich)) as.numeric(wv_sandwich) else NA_real_,
    cl = clv
  )

  infl_cells <- list()
  ## crv1_mean() on the cluster labels `infl_cl` when the influence is wanted.
  moment_fun <- crv1_mean_fun
  if (!is.null(infl_cl)) {
    dt_all[, cl := infl_cl]
    moment_fun <- function(...) crv1_mean_fun(..., return_infl = TRUE)
  }

  if (length(by_cols) > 0L) {
    dt_all[, (by_cols) := data[, .SD, .SDcols = by_cols]]
  }

  ## Same final-moment logic as forest_test()'s run_test_moment():
  ## centered (with-intercept) fit when every row of the group is eligible,
  ## else the narrower recenter_propensity fix (only for cells NOT eligible
  ## for centering), else the plain through-origin moment.
  has_aux <- isTRUE(can_recenter) || isTRUE(use_centering)
  dt_all[, `:=`(
    rp_resid_treat = if (has_aux) resid_treat_v else NA_real_,
    rp_resid_outcome = if (has_aux) resid_outcome_v else NA_real_,
    rp_tau = if (isTRUE(can_recenter)) tau_v else NA_real_,
    rp_v = if (!is.null(v_v)) v_v else NA_real_,
    rp_sw = if (!is.null(sample_weight_v)) sample_weight_v else 1.0,
    rp_center = if (isTRUE(use_centering)) as.logical(center_v) else FALSE
  )]


  run_moment <- function(score, w, w_sandwich, cl, rank_adj,
                         rp_resid_treat, rp_resid_outcome, rp_tau, rp_v, rp_sw, rp_center) {
    if (isTRUE(use_centering) && all(rp_center, na.rm = FALSE)) {
      moment_fun(
        rp_resid_outcome, cl = cl, rank_adj = rank_adj,
        center = TRUE, resid_treat = rp_resid_treat, sample_weight = rp_sw,
        v = if (isTRUE(center_inv_v)) rp_v else NULL
      )
    } else if (isTRUE(can_recenter)) {
      moment_fun(
        score = score, w = w, cl = cl, rank_adj = rank_adj,
        w_sandwich = if (!is.null(wv_sandwich)) w_sandwich else NULL,
        recenter_propensity = rp_mode, recenter_binary = recenter_binary,
        resid_treat = rp_resid_treat, resid_outcome = rp_resid_outcome,
        tau = rp_tau, v = rp_v
      )
    } else {
      moment_fun(
        score = score, w = w, cl = cl, rank_adj = rank_adj,
        w_sandwich = if (!is.null(wv_sandwich)) w_sandwich else NULL
      )
    }
  }

  if (length(by_cols) == 0L) {
    rank_adj <- df_charge(dfcost, dt_all$rowid)

    o <- run_moment(
      dt_all$score, dt_all$w, dt_all$w_sandwich, dt_all$cl, rank_adj,
      dt_all$rp_resid_treat, dt_all$rp_resid_outcome, dt_all$rp_tau,
      dt_all$rp_v, dt_all$rp_sw, dt_all$rp_center
    )

    global_dt <- data.table::data.table(
      train = FALSE,
      sample = NA_integer_,
      G = o$G,
      N = o$N,
      dof_rank = rank_adj,
      df = o$df,
      coef = o$coef,
      stderr = o$se,
      t = o$t,
      tau_cutoff = NA_real_,
      p.raw = p_from_t(o$t, o$df)
    )
    if (!is.null(infl_cl)) infl_cells[[1L]] <- o$infl

  } else {
    global_dt <- dt_all[, {
      rank_adj <- df_charge(dfcost, rowid)

      o <- run_moment(
        score, w, w_sandwich, cl, rank_adj,
        rp_resid_treat, rp_resid_outcome, rp_tau, rp_v, rp_sw, rp_center
      )
      if (!is.null(infl_cl)) {
        infl_cells[[length(infl_cells) + 1L]] <<- data.table::data.table(data.table::as.data.table(.BY), o$infl)
      }

      data.table::data.table(
        train = FALSE,
        G = o$G,
        N = o$N,
        dof_rank = rank_adj,
        df = o$df,
        coef = o$coef,
        stderr = o$se,
        t = o$t,
        tau_cutoff = NA_real_,
        p.raw = p_from_t(o$t, o$df)
      )
    }, by = by_cols]

    if (!(sample_col %in% names(global_dt))) {
      global_dt[, (sample_col) := NA_integer_]
    }
  }

  if (!is.null(infl_cl)) data.table::setattr(global_dt, "infl", data.table::rbindlist(infl_cells))
  global_dt
}

## local = FALSE: no sample split and no subgroup search -- just the global
## (per margin-cell) estimates, via the same final-moment logic
## (centered / recenter_propensity / plain) forest_test() uses on the
## test side. Returns the same list shape as forest_test()/CART_test(), with
## the global table as `results` (and no grid/Xmeans/shares/global).
global_test <- function(
    data,
    cluster = NULL,
    weight = NULL,
    scores = "scores",
    pred = "pred",
    margins = NULL,
    pool = NULL,
    fe_expr = NULL,
    fe_rank_adj = !is.null(fe_expr),
    x_rank_vars = character(0),
    sandwich = NULL,
    center = NULL,
    resid_treat = NULL,
    resid_outcome = NULL,
    sample_weight = NULL,
    recenter_propensity = FALSE,
    recenter_binary = FALSE,
    v = NULL,
    center_inv_v = FALSE,
    return_infl = FALSE
) {
  stopifnot(data.table::is.data.table(data))
  if (is.null(margins)) margins <- character()
  if (is.null(pool)) pool <- character()
  margins <- as.character(margins)
  by_cols <- setdiff(margins, as.character(pool))

  n <- nrow(data)
  weight_col <- if (is.null(weight)) NULL else as.character(weight)
  center_col <- if (is.null(center)) NULL else as.character(center)
  use_centering <- !is.null(center_col) && !is.null(resid_treat) && !is.null(resid_outcome)
  can_recenter <- rp_active(recenter_propensity) && !is.null(resid_treat) &&
    !is.null(resid_outcome) && !is.null(v)
  need_v <- can_recenter || (use_centering && isTRUE(center_inv_v))

  wv <- if (!is.null(weight_col)) as.numeric(data[[weight_col]]) else rep(1.0, n)
  wv[!is.finite(wv)] <- 0

  clv <- if (!is.null(cluster)) {
    as.integer(factor(data[[cluster]], exclude = NULL))
  } else {
    seq_len(n)
  }

  global <- global_means_crv1(
    data = data,
    scorev = as.numeric(data[[scores]]),
    wv = wv,
    clv = clv,
    by_cols = by_cols,
    crv1_mean_fun = crv1_mean,
    dfcost = fit_df_cost(data, cells = margins, fe_expr = fe_expr, x_vars = x_rank_vars, weight_col = weight_col,
                         cluster_vals = clv, fe_rank_adj = fe_rank_adj),
    weight_col = weight_col,
    wv_sandwich = if (!is.null(sandwich)) as.numeric(data[[sandwich]]) else NULL,
    resid_treat_v = if (can_recenter || use_centering) as.numeric(data[[resid_treat]]) else NULL,
    resid_outcome_v = if (can_recenter || use_centering) as.numeric(data[[resid_outcome]]) else NULL,
    tau_v = if (can_recenter) as.numeric(data[[pred]]) else NULL,
    v_v = if (need_v) as.numeric(data[[v]]) else NULL,
    center_v = if (use_centering) as.logical(data[[center_col]]) else NULL,
    use_centering = use_centering,
    can_recenter = can_recenter,
    recenter_binary = recenter_binary,
    rp_mode = recenter_propensity,
    sample_weight_v = if (use_centering) {
      if (!is.null(sample_weight)) as.numeric(data[[sample_weight]]) else rep(1.0, n)
    } else NULL,
    center_inv_v = center_inv_v,
    ## Labels that mean the same unit in every block (the raw cluster values, or the original row).
    infl_cl = if (return_infl) {
      if (!is.null(cluster)) data[[cluster]] else seq_len(n)
    }
  )

  infl <- attr(global, "infl")
  data.table::setattr(global, "infl", NULL)
  global[, relevant := 1L]
  global[, sample := NULL]

  list(
    results = global, grid = NULL, global = NULL,
    Xmeans = NULL, Xmeans_all = NULL, XSD = NULL, infl = infl
  )
}

## Joint (two-sided) Wald test that the global coefficients of all instrument blocks are zero. `results` is the
## global table with one row per block, `infl` the cluster influences by block. The covariance is
## diag(se) R diag(se) with R the correlation of the influences across blocks (a cluster absent from a block
## contributes 0), so its diagonal equals the reported squared standard errors. Returns NULL unless every block
## has exactly one cell.
joint_wald <- function(results, infl, blocks, labels) {
  if (is.null(infl) || !"block" %in% names(results) || !"block" %in% names(infl)) return(NULL)
  r <- results[match(blocks, results$block)]
  if (nrow(results) != length(blocks) || anyNA(r$block) || any(!is.finite(r$coef)) ||
      any(!is.finite(r$stderr) | r$stderr <= 0)) return(NULL)
  cls <- unique(infl$cl)
  m <- matrix(0, length(cls), length(blocks))
  m[cbind(match(infl$cl, cls), match(infl$block, blocks))] <- infl$m
  s <- crossprod(m)
  if (any(diag(s) <= 0)) return(NULL)
  R <- s / sqrt(outer(diag(s), diag(s)))
  V <- outer(r$stderr, r$stderr) * R
  dimnames(V) <- list(labels, labels)
  b <- stats::setNames(r$coef, labels)
  K <- length(b)
  df2 <- min(r$df)
  ## Singularity is judged on the correlation matrix, which does not depend on the instruments' scales.
  Fstat <- if (rcond(R) > 1e-10) sum(b * solve(V, b)) / K else NA_real_
  if (is.na(Fstat)) warning("Joint first stage: the covariance matrix of the instruments' coefficients is singular.", call. = FALSE)
  list(coef = b, vcov = V, F = Fstat, df1 = K, df2 = df2,
       p = stats::pf(Fstat, K, df2, lower.tail = FALSE), N = max(r$N), G = length(cls))
}


## Joint first stage with `Zcontrol = FALSE`: every block holds the residuals of one instrument and of D after the
## covariates and fixed effects only, so (Frisch-Waugh-Lovell) the first-stage coefficients are those of ONE
## weighted regression (with intercept) of the D residual on all instrument residuals. `resid` has one row per unit
## and block (columns block, unit, cl, u, v, w). A unit that a block dropped (fixed effect singleton or no
## variation in that instrument) has residual 0 for that instrument; the D residual is averaged over the blocks that
## hold the unit. Cluster-robust Wald test that all coefficients are zero, with the same small-sample factor as the
## one-instrument estimates (the rank of `results` plus the K - 1 further regressors). NULL if a block has no cell.
joint_ols <- function(results, resid, blocks, labels) {
  if (is.null(resid) || !"block" %in% names(results) || nrow(results) != length(blocks) ||
      anyNA(match(blocks, results$block))) return(NULL)
  K <- length(blocks)
  resid <- resid[is.finite(u) & is.finite(v) & is.finite(w) & w >= 0 & !is.na(cl)]
  units <- unique(resid$unit)
  i <- match(resid$unit, units)
  n <- length(units)
  V <- matrix(0, n, K)
  V[cbind(i, match(resid$block, blocks))] <- resid$v
  first <- match(seq_len(n), i)
  w <- resid$w[first]
  cl <- resid$cl[first]
  u <- as.vector(rowsum(resid$u, i)) / tabulate(i, n)
  V <- sweep(V, 2L, colSums(V * w) / sum(w))
  u <- u - sum(u * w) / sum(w)
  A <- crossprod(V, V * w)
  if (any(diag(A) <= 0) || rcond(stats::cov2cor(A)) <= 1e-10) {
    warning("Joint first stage: the instrument residuals are collinear.", call. = FALSE)
    return(NULL)
  }
  Ai <- solve(A)
  b <- as.vector(Ai %*% crossprod(V, w * u))
  e <- u - as.vector(V %*% b)
  S <- rowsum(V * (w * e), cl)
  G <- nrow(S)
  r <- max((results$N - 1) * (1 - results$df / (results$G - 1)))
  df <- (G - 1) * (n - 1 - (r + K - 1)) / (n - 1)
  if (G < 2L || !is.finite(df) || df <= 0) return(NULL)
  Vb <- (G / df) * Ai %*% crossprod(S) %*% Ai
  dimnames(Vb) <- list(labels, labels)
  b <- stats::setNames(b, labels)
  Fstat <- if (rcond(stats::cov2cor(Vb)) > 1e-10) sum(b * solve(Vb, b)) / K else NA_real_
  if (is.na(Fstat)) warning("Joint first stage: the covariance matrix of the instruments' coefficients is singular.", call. = FALSE)
  list(coef = b, vcov = Vb, F = Fstat, df1 = K, df2 = df,
       p = stats::pf(Fstat, K, df, lower.tail = FALSE), N = n, G = G)
}


#######ONE SIDED NONCOMPLIANCE HELPERS #######
test_one_sided_noncompliance <- function(
    data,
    D,
    Z,
    zmargin_var = NULL
) {
  dt <- data.table::as.data.table(data)

  stopifnot(is.character(D), length(D) == 1, D %in% names(dt))
  stopifnot(is.character(Z), length(Z) == 1, Z %in% names(dt))

  has_zmargin <- !is.null(zmargin_var)
  if (has_zmargin) {
    stopifnot(is.character(zmargin_var), length(zmargin_var) == 1, zmargin_var %in% names(dt))
  }

  Dcol <- D
  Zcol <- Z
  Zmcol <- zmargin_var

  if (!is.numeric(dt[[Dcol]]) && !is.integer(dt[[Dcol]])) {
    stop("D must be numeric/integer ordered treatment values.")
  }

  zvals <- sort(unique(dt[[Zcol]][!is.na(dt[[Zcol]])]))
  if (!all(zvals %in% c(0, 1))) {
    stop("Z must already be binary 0/1 within each zmargin slice.")
  }

  d_support <- sort(unique(dt[[Dcol]][!is.na(dt[[Dcol]])]))
  if (length(d_support) < 2L) stop("D must have at least two support values.")
  dmargin_vals <- d_support[-1L]

  keep_vars <- unique(c(Dcol, Zcol, if (has_zmargin) Zmcol else character(0)))
  dt2 <- dt[stats::complete.cases(dt[, ..keep_vars])]

  if (!has_zmargin) {
    z_support <- sort(unique(dt2[[Zcol]]))
    if (!all(z_support %in% c(0, 1)) || length(z_support) != 2L) {
      stop("When zmargin_var is NULL, Z must be binary 0/1.")
    }
  }

  d_index <- data.table::data.table(dmargin = dmargin_vals, dummy__ = 1L)
  dt2[, dummy__ := 1L]
  tmp <- d_index[dt2, on = "dummy__", allow.cartesian = TRUE][, dummy__ := NULL]
  dt2[, dummy__ := NULL]

  tmp[, Z_thr__ := as.integer(get(Zcol))]
  tmp[, D_thr__ := as.integer(get(Dcol) >= dmargin)]

  by_threshold <- if (has_zmargin) {
    tmp[, zmargin := get(Zmcol)]
    c("zmargin", "dmargin")
  } else {
    "dmargin"
  }

  core <- function(.SD) {
    z <- .SD[["Z_thr__"]]
    d <- .SD[["D_thr__"]]

    n_z0 <- sum(z == 0L)
    n_z1 <- sum(z == 1L)

    p_always <- if (n_z0 > 0L) mean(d[z == 0L] == 1L) else NA_real_
    p_never  <- if (n_z1 > 0L) mean(d[z == 1L] == 0L) else NA_real_

    only_always <- is.finite(p_always) && is.finite(p_never) && (p_always > 0) && (p_never == 0)
    only_never  <- is.finite(p_always) && is.finite(p_never) && (p_never > 0) && (p_always == 0)

    one_sided <- only_always || only_never

    direction <- if (only_never) {
      "Never-takers only"
    } else if (only_always) {
      "Always-takers only"
    } else if (is.finite(p_always) && is.finite(p_never) && p_always > 0 && p_never > 0) {
      "Two-sided noncompliance"
    } else {
      "Perfect compliance"
    }

    list(
      n_z0 = n_z0,
      n_z1 = n_z1,
      p_always = p_always,
      p_never = p_never,
      one_sided = one_sided,
      direction = direction
    )
  }

  threshold_res <- tmp[, core(.SD), by = by_threshold]

  if (has_zmargin) {
    margin_cells <- unique(tmp[, .(zmargin)])
    margin_cells[, dummy__ := 1L]
    exact_index <- data.table::data.table(dval = d_support, dummy__ = 1L)
    exact_res <- exact_index[margin_cells, on = "dummy__", allow.cartesian = TRUE][, dummy__ := NULL]

    d_map <- data.table::data.table(
      dval = d_support,
      next_d = c(d_support[-1L], NA)
    )
    exact_res <- d_map[exact_res, on = "dval"]

    below <- threshold_res[
      direction == "Never-takers only",
      .(zmargin, dval = dmargin, trivial_from_below = TRUE)
    ]

    above <- threshold_res[
      direction == "Always-takers only",
      .(zmargin, next_d = dmargin, trivial_from_above = TRUE)
    ]

    exact_res <- merge(exact_res, below, by = c("zmargin", "dval"), all.x = TRUE)
    exact_res <- merge(exact_res, above, by = c("zmargin", "next_d"), all.x = TRUE)
  } else {
    exact_res <- data.table::data.table(dval = d_support)

    d_map <- data.table::data.table(
      dval = d_support,
      next_d = c(d_support[-1L], NA)
    )
    exact_res <- d_map[exact_res, on = "dval"]

    below <- threshold_res[
      direction == "Never-takers only",
      .(dval = dmargin, trivial_from_below = TRUE)
    ]

    above <- threshold_res[
      direction == "Always-takers only",
      .(next_d = dmargin, trivial_from_above = TRUE)
    ]

    exact_res <- merge(exact_res, below, by = "dval", all.x = TRUE)
    exact_res <- merge(exact_res, above, by = "next_d", all.x = TRUE)
  }

  exact_res[is.na(trivial_from_below), trivial_from_below := FALSE]
  exact_res[is.na(trivial_from_above), trivial_from_above := FALSE]
  exact_res[, trivial_exact := trivial_from_below | trivial_from_above]
  exact_res[, next_d := NULL]

  if (length(d_support) == 2L && "dmargin" %in% names(threshold_res)) {
    threshold_res[, dmargin := NULL]
  }

  os <- threshold_res[one_sided == TRUE]
  if (nrow(os) != 0L) {
    message("One-sided noncompliance detected in the following threshold-margin cells:")
    print(os)
  }

  invisible(list(
    threshold = threshold_res,
    exact = exact_res
  ))
}
#####binarize var #######

## Discretize `var` into `ngroups` bins coded 0, 1, ...; a variable with at most `ngroups` distinct values is left as
## it is. "equisized": left-open, right-closed bins at the (weighted) 1/ngroups, ... quantiles. When a value is so
## common that quantiles coincide and fewer than `ngroups` bins remain, a cut is added just below every value holding
## at least 1/ngroups of the (weighted) sample, so that such a value is not lumped with the values below it (without
## this, a mass point at the maximum gives a single bin). "equidistant": equal-width bins. In both, empty bins are
## dropped and the codes renumbered, and a number of bins other than `ngroups` gives a warning naming `label`.
binarize_var <- function(data,
                         var,
                         ngroups,
                         gridtype = c("equisized", "equidistant"),
                         wvar = NA_character_,
                         newvar = NULL,
                         label = var) {

  gridtype <- match.arg(gridtype)

  dt <- data.table::as.data.table(data)
  dt <- data.table::copy(dt)

  if (!var %in% names(dt)) {
    stop("`var` not found in `data`.")
  }

  if (!is.na(wvar) && !wvar %in% names(dt)) {
    stop("`wvar` not found in `data`.")
  }

  # decide output variable
  outvar <- if (is.null(newvar)) var else newvar

  x <- dt[[var]]
  vals_nonmiss <- x[!is.na(x)]

  if (length(unique(vals_nonmiss)) <= ngroups) {
    if (!identical(outvar, var)) {
      data.table::set(dt, j = outvar, value = x)
    }
    return(dt)
  }

  w <- if (is.na(wvar)) NULL else dt[[wvar]]
  renumber <- function(b) match(b, sort(unique(b[!is.na(b)]))) - 1L
  n_bins <- function(b) length(unique(b[!is.na(b)]))
  heavy_share <- NULL

  if (gridtype == "equidistant") {

    rng <- range(x, na.rm = TRUE)

    breaks <- seq(
      from = rng[1] - 0.001,
      to   = rng[2] + 0.001,
      length.out = ngroups + 1
    )

    bins <- renumber(as.integer(cut(x, breaks = breaks)))

  } else {

    cuts <- unique(
      weighted_quantile(
        x     = x,
        w     = w,
        probs = (1:(ngroups - 1)) / ngroups
      )
    )
    code <- function(cc) renumber(findInterval(x, cc, left.open = TRUE))
    bins <- code(cuts)

    if (n_bins(bins) < ngroups) {
      keep <- !is.na(x) & (if (is.null(w)) TRUE else is.finite(w))
      sh <- data.table::data.table(v = x[keep], w = if (is.null(w)) 1 else as.numeric(w[keep]))[
        , .(s = sum(w)), keyby = v]
      sh[, s := s / sum(s)]
      heavy <- which(sh$s >= 1 / ngroups)
      if (length(heavy)) {
        bins <- code(sort(unique(c(cuts, sh$v[heavy[heavy > 1L] - 1L]))))
        top <- which.max(sh$s)
        heavy_share <- list(value = sh$v[top], share = sh$s[top])
      }
    }
  }

  if (n_bins(bins) != ngroups) {
    keep <- !is.na(bins)
    tab <- data.table::data.table(b = bins[keep], v = x[keep], w = if (is.null(w)) 1 else as.numeric(w[keep]))[
      , .(from = min(v), to = max(v), s = sum(w, na.rm = TRUE)), keyby = b]
    tab[, s := s / sum(s)]
    why <- if (gridtype == "equidistant") {
      "the other equal-width bins are empty"
    } else if (!is.null(heavy_share)) {
      sprintf("%.1f%% of the %ssample has `%s` = %s", 100 * heavy_share$share, if (is.null(w)) "" else "weighted ",
              label, format(signif(heavy_share$value, 6)))
    } else {
      "of ties"
    }
    txt <- paste0(bin_intervals(tab$from, tab$to), " (", sprintf("%.1f%%", 100 * tab$s), ")")
    warning(sprintf("`%s`: \"%s:%d\" gives %d bin%s instead of %d, since %s. Bins (observed range, %sshare): %s.",
                    label, gridtype, as.integer(ngroups), nrow(tab), if (nrow(tab) == 1L) "" else "s",
                    as.integer(ngroups), why, if (is.null(w)) "" else "weighted ",
                    paste(paste0(tab$b, " = ", txt), collapse = "; ")), call. = FALSE)
  }

  data.table::set(dt, j = outvar, value = bins)

  dt
}

## "[from, to]" (or the single value) of each bin.
bin_intervals <- function(from, to) {
  f <- function(v) vapply(v, function(u) format(signif(u, 6)), character(1L))
  ifelse(from == to, f(from), paste0("[", f(from), ", ", f(to), "]"))
}
#####binning specs (Zcut, Dcut, Ycut, D1cut, D2cut, D2Tcut) #######

## Bin spec: NULL (caller's default), "none", "equisized:K" / "equidistant:K" (K >= 2 bins via
## binarize_var), or a strictly increasing numeric vector of finite cut points (left-open,
## right-closed bins: c(0, 1) gives <= 0 | (0, 1] | > 1). Returns NULL or
## list(type = "none") / list(type = "count", n, grid) / list(type = "cuts", cuts).
parse_bin_spec <- function(spec, arg) {
  if (is.null(spec)) return(NULL)
  bad <- function() {
    stop("`", arg, "` must be NULL, \"none\", \"equisized:K\" or \"equidistant:K\" (K >= 2), or a strictly ",
         "increasing numeric vector of finite cut points.", call. = FALSE)
  }
  if (is.character(spec)) {
    if (length(spec) != 1L || is.na(spec)) bad()
    if (identical(spec, "none")) return(list(type = "none"))
    m <- regmatches(spec, regexec("^(equisized|equidistant):([0-9]+)$", spec))[[1L]]
    if (length(m) != 3L || as.integer(m[3L]) < 2L) bad()
    return(list(type = "count", n = as.integer(m[3L]), grid = m[2L]))
  }
  if (is.numeric(spec) && length(spec) >= 1L && all(is.finite(spec)) && !is.unsorted(spec, strictly = TRUE)) {
    return(list(type = "cuts", cuts = as.numeric(spec)))
  }
  bad()
}

## Session-wide switch so that the deprecation of the *subsets / gridtype* arguments warns once.
.bin_env <- new.env(parent = emptyenv())

## Resolve one variable's spec from the new argument (`cut`) and the deprecated pair
## (`subsets`, `gridtype`; `*_given` says whether the caller passed them). Default: equisized:4.
resolve_bin_spec <- function(cut, subsets, gridtype, subsets_given, gridtype_given, arg, legacy) {
  if (!is.null(cut)) {
    if (subsets_given || gridtype_given) {
      stop("Pass either `", arg, "` or the deprecated ", legacy, ", not both.", call. = FALSE)
    }
    return(parse_bin_spec(cut, arg))
  }
  if (!subsets_given && !gridtype_given) return(list(type = "count", n = 4L, grid = "equisized"))
  if (!isTRUE(.bin_env$warned)) {
    .bin_env$warned <- TRUE
    warning("`Zsubsets`, `Dsubsets`, `Ysubsets` and `gridtypeZ`, `gridtypeD`, `gridtypeY` are deprecated; use ",
            "`Zcut`, `Dcut`, `Ycut` (e.g. `Dcut = \"equisized:4\"`, `Dcut = \"none\"` or `Dcut = c(0, 1)`).",
            call. = FALSE)
  }
  n <- subsets
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n != as.integer(n) || n <= 1L) {
    stop(legacy, " must be a single integer larger than 1. Use e.g. 4L.", call. = FALSE)
  }
  list(type = "count", n = as.integer(n), grid = match.arg(gridtype, c("equisized", "equidistant")))
}

## Apply a spec to a vector. Counts use binarize_var (no change if x has at most n distinct values),
## cuts use findInterval with left-open bins (always coded 0, 1, ...), "none" returns x. `label` names the variable
## in binarize_var()'s warnings.
bin_vec <- function(x, spec, w = NULL, label = "x") {
  switch(spec$type,
         none = x,
         cuts = findInterval(x, spec$cuts, left.open = TRUE),
         count = {
           tmp <- data.table::data.table(v = x)
           if (!is.null(w)) data.table::set(tmp, j = "w", value = w)
           binarize_var(tmp, "v", ngroups = spec$n, gridtype = spec$grid,
                        wvar = if (is.null(w)) NA_character_ else "w", newvar = "b",
                        label = sub("^\\.mt_", "", label))[["b"]]
         })
}

## ivtest()'s binning step: adds column `newvar` to a copy of `data`. "none" is refused for a
## variable with more than `max_none` distinct values (every value would become a margin cell).
bin_col <- function(data, var, spec, wvar, newvar, arg, max_none = 100L) {
  if (spec$type == "none") {
    nu <- data.table::uniqueN(data[[var]], na.rm = TRUE)
    if (nu > max_none) {
      stop("`", arg, " = \"none\"` needs at most ", max_none, " distinct values, but `", var, "` has ", nu,
           ". Use e.g. `", arg, " = \"equisized:4\"` or cut points.", call. = FALSE)
    }
  }
  v <- bin_vec(data[[var]], spec, if (is.na(wvar)) NULL else data[[wvar]], label = var)
  dt <- data.table::copy(data)
  data.table::set(dt, j = newvar, value = v)
  dt
}

#####coarsening slack for KR (Dcut.slack) #######
## Reference partition of the treatment for the coarsening-robust KR test: the common refinement of the
## coarse bins `coarse` (the codes ivtest() tests with) and the bins of `x` (raw D) under `spec`. Both
## partitions are intervals in x, so ordering the (coarse, fine) pairs lexicographically orders the
## refinement in x; the reference codes are 0, 1, ... in that order. Returns the code per element (NA where
## x or coarse is NA) and, per reference code, the observed range of x.
dslack_ref <- function(x, coarse, spec, w = NULL, label = "D") {
  fine <- bin_vec(x, spec, w, label = label)
  ok <- !is.na(x) & !is.na(coarse) & !is.na(fine)
  pairs <- unique(data.table::data.table(c = coarse[ok], f = fine[ok]))
  data.table::setorderv(pairs, c("c", "f"))
  pairs[, r := seq_len(.N) - 1L]
  ref <- rep(NA_integer_, length(x))
  ref[ok] <- pairs$r[match(paste(coarse[ok], fine[ok]), paste(pairs$c, pairs$f))]
  rng <- data.table::data.table(r = ref[ok], v = x[ok])[, .(from = min(v), to = max(v)), keyby = r]
  list(ref = ref, intervals = bin_intervals(rng$from, rng$to))
}

## Spec of the reference partition from `Dcut.slack`: a single whole number L means L bins of the same type as
## the treatment's own spec `spec_D`; otherwise any spec parse_bin_spec() accepts ("none", "equisized:L", cuts).
resolve_slack_spec <- function(slack, spec_D) {
  ## A single number is a bin count here (unlike `Dcut`, where it is one cut point).
  if (is.numeric(slack) && length(slack) == 1L && is.finite(slack) && slack == round(slack)) {
    if (slack < 2) stop("`Dcut.slack` must be at least 2.", call. = FALSE)
    if (spec_D$type != "count") {
      stop("`Dcut.slack = ", slack, "` takes its bin type from `Dcut`, which is not \"equisized:K\" or ",
           "\"equidistant:K\". Give a full spec instead, e.g. `Dcut.slack = \"equisized:", slack,
           "\"`, `\"none\"` or cut points.", call. = FALSE)
    }
    return(list(type = "count", n = as.integer(slack), grid = spec_D$grid))
  }
  parse_bin_spec(slack, "Dcut.slack")
}

## Lowest and highest reference code within each coarse bin (`dval`).
dslack_lut <- function(coarse, ref) {
  ok <- !is.na(coarse) & !is.na(ref)
  data.table::data.table(dval = coarse[ok], r = ref[ok])[, .(lo = min(r), hi = max(r)), keyby = dval]
}

## Slack pseudo-outcome of a KR row in coarse bin `dval`: the number of interior reference thresholds of the
## bin that D lies at or above, clip(r - lo, 0, hi - lo). Its instrument contrast is the sum of the fine
## first stages at the interior thresholds, an upper bound (under fine monotonicity) on the mass of units the
## instrument moves within the bin, which bounds the coarsening bias of every KR inequality in that bin.
dslack_S <- function(ref, dval, lut) {
  i <- match(dval, lut$dval)
  lo <- lut$lo[i]; hi <- lut$hi[i]
  s <- pmin(pmax(ref - lo, 0), hi - lo)
  s[is.na(s)] <- 0
  as.numeric(s)
}

## What ivtest() reports in `$binning` for one variable: the spec as text and the intervals the codes stand for,
## for cuts those of the cut points and for a count, given the values `x` and their codes `b`, the observed range of
## each bin (NULL when the count left the values as they are).
bin_info <- function(spec, x = NULL, b = NULL) {
  switch(spec$type,
         none = list(spec = "none", intervals = NULL),
         count = list(spec = paste0(spec$grid, ":", spec$n), intervals = if (!is.null(x) && !is.null(b) &&
           data.table::uniqueN(x, na.rm = TRUE) > spec$n) {
           tab <- data.table::data.table(b = b, v = x)[!is.na(b), .(from = min(v), to = max(v)), keyby = b]
           bin_intervals(tab$from, tab$to)
         }),
         cuts = {
           ct <- spec$cuts
           list(spec = paste0("cuts: ", paste(ct, collapse = ", ")),
                intervals = c(paste0("(-Inf,", ct, "]")[1L], if (length(ct) > 1L) paste0("(", ct[-length(ct)], ",", ct[-1L], "]"),
                              paste0("(", ct[length(ct)], ",Inf)")))
         })
}

#####drop margin cells with no usable Q variation #######
## Shared by ivtest()'s pre-nuisance-fit check (on raw Q) and its
## post-nuisance-fit check (on residual Q - Q.hat): given a logical column
## flagging bad rows, drops every row belonging to a margin cell (or sample
## part, if there are no margins) where the flag is ever TRUE, and mirrors
## the flag onto margin_index so downstream margin bookkeeping stays in
## sync. `context` is spliced into the user-facing message (e.g.
## ", before nuisance fitting") to distinguish which check fired.
drop_bad_margin_cells <- function(data,
                                   margins,
                                   bad_col,
                                   context = "",
                                   margin_index = NULL) {

  has_margin_index <- !is.null(margin_index)

  if (length(margins) == 0L) {

    drop_all <- data[, any(get(bad_col), na.rm = TRUE)]

    if (isTRUE(drop_all)) {
      message(
        "Dropping all rows because at least one sample part has no usable variation in Q",
        context, "."
      )
      data <- data[0]

      if (has_margin_index) {
        margin_index <- margin_index[0]
      }
    }

  } else {

    bad_cells <- unique(data[get(bad_col) == TRUE, ..margins])

    if (nrow(bad_cells) > 0L) {
      if (length(margins) == 1L) {
        msg <- paste(bad_cells[[margins]], collapse = ", ")
        message(
          "Dropping ", nrow(bad_cells),
          " margin cell(s) because at least one sample part has no usable variation in Q",
          context, ": ", msg
        )
      } else {
        bad_labels <- apply(bad_cells, 1, function(r) {
          paste(paste(names(r), r, sep = "="), collapse = ", ")
        })
        message(
          "Dropping ", nrow(bad_cells),
          " margin cell(s) because at least one sample part has no usable variation in Q",
          context, ":\n",
          paste("  -", bad_labels, collapse = "\n")
        )
      }

      bad_cells[, drop__ := TRUE]

      data <- bad_cells[data, on = margins]
      data <- data[is.na(drop__)][, drop__ := NULL]

      if (has_margin_index) {
        margin_index <- bad_cells[margin_index, on = margins]
        margin_index <- margin_index[is.na(drop__)][, drop__ := NULL]
      }
    }
  }

  list(data = data, margin_index = margin_index)
}
#============ Liu and Xie (2019, JASA) cauchy combination test p-value ============#
#https://pubmed.ncbi.nlm.nih.gov/33012899/
cct_pvalue <- function(p, w = NULL,eps=1e-15) {
  p <- as.numeric(p)
  stopifnot(all(is.finite(p)), all(p >= 0), all(p <= 1))

  d <- length(p)
  if (is.null(w)) w <- rep(1 / d, d)
  w <- as.numeric(w)
  stopifnot(length(w) == d, all(w >= 0))
  w <- w / sum(w)

  # Stabilize extreme values (tan() blows up at p=0 or p=1)
  p2 <- pmin(pmax(p, eps), 1 - eps)

  Tstat <- sum(w * tan((0.5 - p2) * pi))
  p_cct <- 0.5 - atan(Tstat) / pi   # Eq. (3)
  pmin(pmax(p_cct, 0), 1)
}


## ============ Protection against columns that share a name with package internals ============
## Inside data.table's `[`, a bare symbol is looked up among the columns first, so a user column
## that happens to be called e.g. `y`, `weight`, `cluster` or `pred_buf` would silently replace
## the variable of that name used by the package's code (or be overwritten by an internal column).
## ivtest() therefore renames any user column whose name is in `.mt_reserved` (R/reserved.R,
## regenerated by data-raw/reserved_names.R) to a dot-prefixed alias before doing anything else,
## rewrites the formulas and column-name arguments accordingly, and maps the names back in
## everything it returns.

## Named character vector original -> alias for the columns of `data_names` that collide.
alias_collisions <- function(data_names, reserved = .mt_reserved) {
  hit <- intersect(data_names, reserved)
  ## Names ending in .hat keep their dedicated 'reserved for internal use' error in ivtest().
  hit <- hit[!grepl("[.]hat$", hit)]
  if (!length(hit)) return(character())
  alias <- paste0(".mt_", hit)
  while (any(alias %in% data_names)) alias[alias %in% data_names] <- paste0(alias[alias %in% data_names], "_")
  stats::setNames(alias, hit)
}

## Replaces variable symbols (never function heads) according to `map` in a call/formula.
rename_symbols <- function(e, map) {
  if (!length(map) || is.null(e)) return(e)
  if (is.symbol(e)) {
    nm <- as.character(e)
    return(if (nm %in% names(map)) as.name(map[[nm]]) else e)
  }
  if (is.call(e)) {
    n <- length(e)
    start <- if (is.symbol(e[[1L]])) 2L else 1L      # keep the function name itself
    if (n >= start) for (k in start:n) if (!identical(e[[k]], quote(expr = ))) e[[k]] <- rename_symbols(e[[k]], map)
    return(e)
  }
  e
}

## A formula keeps the environment it was written in, which would be saved along with a returned object, data and
## all. For ivtest()'s `options`: every formula, also one inside a list, as its text.
formulas_as_text <- function(x) {
  if (inherits(x, "formula")) return(deparse1(x))
  if (is.list(x) && !is.object(x)) x[] <- lapply(x, formulas_as_text)
  x
}

rename_formula <- function(f, map) {
  if (is.null(f) || !length(map) || !inherits(f, "formula")) return(f)
  env <- environment(f)
  out <- rename_symbols(f, map)
  environment(out) <- env
  out
}

## Single column name (string) or NULL through the map.
alias_name <- function(x, map) {
  if (is.null(x) || length(map) == 0L) return(x)
  hit <- x %in% names(map)
  x[hit] <- unname(map[x[hit]])
  x
}

## Replaces aliases by the original names inside strings (longest alias first).
restore_aliases <- function(x, map) {
  if (!length(map) || is.null(x)) return(x)
  ord <- order(-nchar(map))
  for (k in ord) x <- gsub(map[[k]], names(map)[k], x, fixed = TRUE)
  x
}


## Free physical memory in bytes (NA if it cannot be determined).
free_ram_bytes <- function() {
  out <- tryCatch({
    if (.Platform$OS.type == "windows") {
      x <- system2("powershell",
                   c("-NoProfile", "-Command", shQuote("(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory")),
                   stdout = TRUE, stderr = FALSE)
      as.numeric(x[1L]) * 1024
    } else if (file.exists("/proc/meminfo")) {
      x <- grep("^MemAvailable:", readLines("/proc/meminfo"), value = TRUE)
      as.numeric(gsub("[^0-9]", "", x)) * 1024
    } else {
      NA_real_
    }
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
  if (length(out) != 1L || !is.finite(out) || out <= 0) NA_real_ else out
}

## Stops before `mi` is crossed with `data` (joined on `keys`) if the crossed data would
## not fit in free memory. Rows are counted exactly from the key counts; memory is
## rows * columns * 8 bytes, times 3 for the working copies made later.
check_cross_memory <- function(data, mi, mc_keys__, stack) {
  if (length(mc_keys__)) {
    dk <- data[, .N, by = mc_keys__]
    mk <- mi[, .N, by = mc_keys__]
    if ("zmargin" %in% mc_keys__) {
      dk[, zmargin := as.numeric(zmargin)]
      mk[, zmargin := as.numeric(zmargin)]
    }
    m <- merge(dk, mk, by = mc_keys__)
    n_rows <- sum(as.numeric(m$N.x) * as.numeric(m$N.y))
  } else {
    n_rows <- as.numeric(nrow(data)) * as.numeric(nrow(mi))
  }
  est <- n_rows * (ncol(data) + ncol(mi)) * 8 * 3
  if (est < 2^30) return(invisible(NULL))
  avail <- free_ram_bytes()
  if (is.finite(avail) && est > 0.8 * avail) {
    stop("The data crossed with the margin index would have about ", format(round(n_rows), big.mark = ","),
         " rows, needing roughly ", round(est / 2^30, 1), " GB, but only ", round(avail / 2^30, 1),
         " GB of memory are free. ",
         if (isTRUE(stack)) "Try stack = FALSE, or " else "Try ",
         "fewer margins (e.g. fewer bins in Dcut/Ycut, sets = \"minimal\" or \"singletons\"), or set memcheck = FALSE to skip this check.",
         call. = FALSE)
  }
  invisible(NULL)
}


## ---------------------------------------------------------------------------
## Overlap diagnostics (see ivtest(overlap.check=)).
##
## `overlap_separation()`: for a BINARY instrument, finds the numeric variable
## (among `vars`) whose best single-threshold rule classifies Z with the highest
## weighted accuracy. Accuracy near 1 means Z is (almost) a deterministic
## threshold function of that variable -- the sharp-cutoff structure of a
## (fuzzy) regression discontinuity, with the variable as the running variable --
## so there is no overlap in it and any flexible nuisance that can reconstruct
## the variable can predict Z almost perfectly. Rows with zero weight are ignored
## (kernel-weighted RD windows). Returns NULL when Z is not binary or nothing
## qualifies, else list(var, acc, thr_dir).
overlap_separation <- function(data, Z, vars, weight = NULL, tol = 0.99, max_vars = 40L) {
  z <- data[[Z]]
  zu <- sort(unique(z[is.finite(z)]))
  if (length(zu) != 2L) return(NULL)
  w <- if (is.null(weight)) rep(1, nrow(data)) else as.numeric(data[[weight]])
  ok <- is.finite(z) & is.finite(w) & w > 0
  zb <- as.numeric(z == zu[2L])
  maj <- {tw <- sum(w[ok]); max(sum(w[ok] * zb[ok]), sum(w[ok] * (1 - zb[ok]))) / tw}
  if (!is.finite(maj) || maj >= tol) return(NULL)
  vars <- setdiff(unique(vars), c(Z, "const"))
  vars <- vars[vars %in% names(data)]
  best <- list(var = NA_character_, acc = 0)
  for (v in utils::head(vars, max_vars)) {
    x <- data[[v]]
    if (!is.numeric(x)) next
    okv <- ok & is.finite(x)
    if (sum(okv) < 20L) next
    xs <- x[okv]; o <- order(xs); xs <- xs[o]; zz <- zb[okv][o]; ww <- w[okv][o]
    n <- length(xs)
    if (xs[1L] == xs[n]) next
    c1 <- cumsum(ww * zz); c0 <- cumsum(ww * (1 - zz)); T1 <- c1[n]; T0 <- c0[n]
    cut_ok <- c(xs[-1L] != xs[-n], FALSE)
    acc <- pmax((c0 + (T1 - c1)), (c1 + (T0 - c0))) / (T0 + T1)
    a <- max(acc[cut_ok])
    if (is.finite(a) && a > best$acc) best <- list(var = v, acc = a)
  }
  if (is.na(best$var) || best$acc < tol) return(NULL)
  best
}

## `overlap_residual_share()`: the share of the fixed-effect-adjusted variation in Z
## that the (cross-fitted) nuisance Z.hat leaves unexplained, per Z margin:
## rho_X = sum(w (Z - Z.hat)^2) / sum(w Zt_FE^2), with Zt_FE the residual of Z on the
## fixed effects alone (on the plain weighted mean when there are none). A value near 0
## means the covariates (or a flexible function of them / of the partialled-out
## fixed effects) nearly determine Z. rho_FE = sum(w Zt_FE^2) / sum(w (Z-mean)^2) is
## returned for information. All sums run over the same rows, those the regression on
## the fixed effects keeps (`n` counts them): it leaves out singletons, which carry no
## fixed-effect-adjusted variation, and rows with a missing fixed effect. Returns one
## row per Z margin.
overlap_residual_share <- function(data, Z, zhat, weight = NULL, fe_expr = NULL,
                                   by = "zmargin") {
  zhat_col <- zhat
  if (!all(c(Z, zhat_col) %in% names(data))) return(NULL)
  grp <- if (by %in% names(data)) as.character(data[[by]]) else rep("all", nrow(data))
  grp[is.na(grp)] <- "all"
  w_all <- if (is.null(weight)) rep(1, nrow(data)) else as.numeric(data[[weight]])
  zv <- as.numeric(data[[Z]]); zh <- as.numeric(data[[zhat_col]])
  out <- lapply(unique(grp), function(g) {
    i <- which(grp == g & is.finite(zv) & is.finite(zh) & is.finite(w_all) & w_all > 0)
    if (length(i) < 20L) return(NULL)
    w <- w_all[i]; z <- zv[i]; zhi <- zh[i]
    zt <- NULL
    if (!is.null(fe_expr)) {
      sub <- data.table::data.table(.z = z, .w = w)
      fe_vars <- all.vars(fe_expr)
      for (fv in fe_vars) if (fv %in% names(data)) sub[[fv]] <- data[[fv]][i]
      fml <- eval(bquote(.z ~ 1 | .(fe_expr)))
      m <- tryCatch(fixest::feols(fml, data = sub, weights = sub$.w, nthreads = 1L, notes = FALSE, warn = FALSE),
                    error = function(e) NULL)
      ## One entry per row, NA for the rows the regression leaves out.
      if (!is.null(m)) zt <- as.numeric(stats::resid(m, na.rm = FALSE))
    }
    if (!is.null(zt)) {
      kept <- is.finite(zt)
      w <- w[kept]; z <- z[kept]; zhi <- zhi[kept]; zt <- zt[kept]
      if (!length(z)) return(NULL)
    }
    zc <- z - stats::weighted.mean(z, w)
    tot <- sum(w * zc^2)
    if (is.null(zt)) zt <- zc
    den <- sum(w * zt^2)
    num <- sum(w * (z - zhi)^2)
    if (!is.finite(den) || den <= 0 || !is.finite(tot) || tot <= 0) return(NULL)
    data.table::data.table(margin = g, rho_X = num / den, rho_FE = den / tot, n = length(z))
  })
  out <- data.table::rbindlist(out)
  if (nrow(out) == 0L) NULL else out
}


################ Multiple instruments: stack one block per instrument ################

## Adds the terms `ctrl` (character names) to the expression `x` (NULL or 1 counts as empty).
add_terms_expr <- function(x, ctrl) {
  if (!length(ctrl)) return(x)
  sm <- Reduce(function(a, b) call("+", a, b), lapply(ctrl, as.name))
  if (is.null(x) || identical(x, 1) || identical(x, quote(1))) sm else call("+", x, sm)
}

## One-sided formula `~ x + ctrl` (or NULL if f is NULL).
add_terms_onesided <- function(f, ctrl) {
  if (is.null(f) || !length(ctrl)) return(f)
  stats::as.formula(call("~", add_terms_expr(f[[2L]], ctrl)), env = environment(f))
}

## Interacts every fixed effect with the block column: `a + b^c` -> `a^inst__ + b^c^inst__`. Every instrument
## block then has its own fixed effects, so singletons, cells without instrument variation and the absorbed rank
## are all determined block by block, as in separate calls.
interact_fe_expr <- function(fe, by) {
  if (is.call(fe) && identical(fe[[1L]], as.name("+")) && length(fe) == 3L) {
    return(call("+", interact_fe_expr(fe[[2L]], by), interact_fe_expr(fe[[3L]], by)))
  }
  if (is.call(fe) && (identical(fe[[1L]], as.name("factor")) || identical(fe[[1L]], as.name("as.factor"))) &&
      length(fe) == 2L) {
    fe <- fe[[2L]]
  }
  if (is.call(fe) && !identical(fe[[1L]], as.name("^"))) {
    stop("With several instruments each fixed effect must be a variable or an interaction `a^b` ",
         "(varying slopes and other functions are not supported); got `", deparse1(fe), "`.", call. = FALSE)
  }
  if (identical(fe, 1) || identical(fe, 0)) return(fe)
  str2lang(paste0(deparse1(fe), "^", by))
}

## `Y ~ X | FE | D ~ Z1 + Z2` -> `Y ~ X + ctrl | FE^fe_by | D ~ newZ`
rewrite_iv_formula <- function(fml, newZ, ctrl, fe_by = NULL) {
  p <- parse_iv_formula(fml)
  parts <- p$rf_parts
  parts[[1L]] <- add_terms_expr(parts[[1L]], ctrl)
  if (!is.null(fe_by) && length(parts) >= 2L) parts[[2L]] <- interact_fe_expr(parts[[2L]], fe_by)
  left_rhs <- rebuild_pipe(c(parts, list(p$iv[[2L]])))
  left <- if (p$has_lhs) call("~", p$lhs, left_rhs) else call("~", left_rhs)
  stats::as.formula(call("~", left, as.name(newZ)), env = p$env)
}

## Stops if an instrument takes a single value within every combination of the others (e.g. an interaction
## of other instruments, or one of a complete set of dummies): with the others as controls it has no variation of
## its own, and the tests would be run on nuisance estimation error. `codes` is a list with one vector per
## instrument. Not checked with more than `max_levels` values, or when the combinations average fewer than
## `min_cell` rows, where a constant value within a combination says nothing.
check_redundant_instruments <- function(codes, Z, max_levels = 100L, min_cell = 5) {
  dt <- data.table::as.data.table(stats::setNames(codes, paste0("z", seq_along(codes))))
  dt <- dt[stats::complete.cases(dt)]
  if (!nrow(dt) || any(vapply(dt, data.table::uniqueN, integer(1L)) > max_levels)) return(invisible(NULL))
  redundant <- vapply(seq_along(codes), function(j) {
    zj <- names(dt)[j]
    cells <- dt[, list(nval = data.table::uniqueN(.SD[[1L]])), by = c(names(dt)[-j]), .SDcols = zj]
    nrow(dt) / nrow(cells) >= min_cell && all(cells$nval == 1L)
  }, logical(1L))
  if (any(redundant)) {
    stop("No variation in instrument(s) ", paste0("`", Z[redundant], "`", collapse = ", "),
         " given the other instruments: each takes a single value within every combination of the others, so ",
         "there is nothing to test once they are controlled for. List only instruments with variation of their ",
         "own, not interactions or other functions of them (or set `Zcontrol = FALSE`).", call. = FALSE)
  }
  invisible(NULL)
}

## ivtest()'s `linearZ = NULL`: Z on its linear scale if the nuisances are parametric, only "simple"/"AHS" are tested,
## the caller asked for neither a binning of Z (`bins_given`) nor its margins (`pool`/`select`), and Z would be binned,
## i.e. it is numeric with more distinct values than the default four bins. With several instruments `linearZ` applies to
## all of them, so each must be numeric and either two-valued (the same in both representations) or one that would be
## binned, and at least one the latter.
default_linearZ <- function(data, Z, condition, parametric, pool, select, bins_given) {
  if (!isTRUE(parametric) || bins_given || !all(condition %in% c("simple", "AHS")) ||
      "zmargin" %in% c(pool, select)) {
    return(FALSE)
  }
  if (!all(vapply(Z, function(z) is.numeric(data[[z]]), logical(1L)))) return(FALSE)
  nval <- vapply(Z, function(z) data.table::uniqueN(data[[z]], na.rm = TRUE), integer(1L))
  binned <- nval > 4L
  any(binned) && all(binned | nval <= 2L)
}

## Stacks one copy of `data` per instrument (block = instrument name). In block j the column `Zstack__`
## holds instrument j, binned with its own spec and coded 0..k-1 (with `linear`: on its own scale, a
## two-valued one coded 0/1), and `Zc1__`... hold the other instruments (raw) when `control`. The numbers of levels may differ: ivtest() builds `zmargin` per block.
stack_instruments <- function(data, Z, control, specs, weight, cluster, linear = FALSE) {
  k <- length(Z)
  wv <- if (is.null(weight)) NA_character_ else weight
  binfo <- vector("list", k)
  codes <- lapply(seq_len(k), function(j) {
    if (linear) {
      x <- data[[Z[j]]]
      if (!is.numeric(x) && !is.logical(x)) {
        stop("`linearZ = TRUE` needs numeric instruments; `", Z[j], "` is not.", call. = FALSE)
      }
      r <- sort(unique(x[!is.na(x)]))
      return(if (length(r) == 2L) match(x, r) - 1L else as.numeric(x))
    }
    tmp <- data[, unique(c(Z[j], weight)), with = FALSE]
    b <- bin_col(tmp, Z[j], specs[[j]], wv, "..zb", "Zcut")[["..zb"]]
    binfo[[j]] <<- bin_info(specs[[j]], data[[Z[j]]], b)
    r <- sort(unique(b[!is.na(b)]))
    match(b, r) - 1L
  })
  nlev <- vapply(codes, function(x) length(unique(x[!is.na(x)])), integer(1L))
  if (any(nlev < 2L)) {
    stop("Instrument `", Z[which(nlev < 2L)[1L]], "` has fewer than two values after binning.", call. = FALSE)
  }
  if (control) check_redundant_instruments(codes, Z)
  ctrl <- if (control && k > 1L) paste0("Zc", seq_len(k - 1L), "__") else character()
  taken <- intersect(c("unit__", "Zstack__", ctrl, "inst__"), names(data))
  if (length(taken)) {
    stop("With several instruments ivtest() creates the column(s) ", paste0("`", taken, "`", collapse = ", "),
         " itself and would overwrite yours. Please rename them in `data`.", call. = FALSE)
  }
  ## `unit__` identifies a unit across the blocks (also the cluster when none is given).
  data <- data.table::copy(data)
  data[, unit__ := .I]
  if (is.null(cluster)) cluster <- "unit__"
  parts <- lapply(seq_len(k), function(j) {
    d <- data.table::copy(data)
    data.table::set(d, j = "Zstack__", value = codes[[j]])
    others <- setdiff(seq_len(k), j)
    for (m in seq_along(ctrl)) data.table::set(d, j = ctrl[m], value = data[[Z[others[m]]]])
    data.table::set(d, j = "inst__", value = Z[j])
    d
  })
  list(data = data.table::rbindlist(parts, use.names = TRUE), cluster = cluster, ctrl = ctrl,
       binning = if (!linear) stats::setNames(binfo, Z))
}

## getOption() for the package's options: `x` is an "ivtest." name; the former "montest." name is read when the
## new one is not set. Kept here, not in zz_aliases.R, so that scripts that
## source the package files rather than load the package have it.
ivt_getOption <- function(x, default = NULL) {
  v <- getOption(x)
  if (is.null(v)) v <- getOption(sub("^ivtest[.]", "montest.", x))
  if (is.null(v)) default else v
}
