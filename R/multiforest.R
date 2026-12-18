## Opt-in multi-output forests (argument `multiforest` of ivtest()).
##
## The default is one forest per margin cell and sample half. With `multiforest = "Q"` the nuisance forests of the
## pseudo-outcome Q, and with `"C"` the causal forests, are fitted once per instrument arm structure instead:
## the cells that share their units (the treatment thresholds, outcome sets, conditions of one instrument contrast)
## become the outputs of one forest. Both helpers return `done`, the rows they handled; every other group is left to
## the one-forest-per-cell code, which is also the fallback whenever the layout is not exactly as assumed.

## grf arguments that `fun` understands (the lists of forest options are written for regression_forest()/causal_forest())
mf_args <- function(fun, opts) {
  opts <- opts[setdiff(names(opts), c("X", "Y", "W", "Y.hat", "W.hat", "sample.weights", "clusters", "compute.oob.predictions"))]
  opts[intersect(names(opts), names(formals(fun)))]
}

## One key per row from the columns `cols` of DT at the rows `idx`.
mf_key <- function(DT, cols, idx) {
  if (!length(cols)) return(rep("", length(idx)))
  do.call(paste, c(lapply(cols, function(cc) as.character(DT[[cc]][idx])), sep = "\r"))
}

## TRUE when `v` takes one value per unit position `pu` (first occurrence).
mf_constant_by <- function(v, pu, nu) {
  first <- match(seq_len(nu), pu)
  v0 <- v[first][pu]
  all(is.na(v) == is.na(v0)) && all(v[!is.na(v)] == v0[!is.na(v)])
}

## Rows idx_s (units u, outputs o) as a complete unit x output layout; NULL if some unit lacks an output or has one twice.
mf_layout <- function(u, o) {
  nu <- unique(u); ou <- unique(o)
  pu <- match(u, nu); po <- match(o, ou)
  if (length(u) != length(nu) * length(ou) || anyDuplicated(pu + (po - 1L) * length(nu))) return(mf_fail("units do not appear exactly once in every output"))
  list(nu = nu, ou = ou, pu = pu, po = po)
}

## ------------------------------------------------------------------------------------------------------------
## Q nuisance: one multi_regression_forest per instrument cell and sample half, with the other margins as outputs.
## Returns the values for `mode` as crossfit_hat() defines them: "within" the own-half out-of-bag prediction, "across"
## the prediction from the opposite half's forest, "both" the out-of-bag prediction (`val`) and the opposite half's (`val_o`).
mf_regression_pass <- function(DT, i, rid, X_all, y_all, w_all, cl_all, unit_all, sample_all, grp_cols, multi_by,
                               mode, forest_opts, n_threads, clusters_for, f_all = NULL) {
  mf_reset()
  n_i <- length(i)
  val <- val_o <- rep(NA_real_, n_i)
  done <- rep(FALSE, n_i)
  multi_by <- intersect(multi_by, grp_cols)
  if (!length(multi_by)) return(list(done = done, val = val, val_o = val_o))
  if (anyNA(unit_all[i])) { mf_fail("rows lack a unit id"); return(list(done = done, val = val, val_o = val_o)) }
  coarse <- setdiff(grp_cols, multi_by)
  gid <- if (length(coarse)) data.table::frankv(DT[i, ..coarse], ties.method = "dense") else rep(1L, n_i)
  okey <- mf_key(DT, multi_by, i)
  fopts <- mf_args(grf::multi_regression_forest, forest_opts)

  ## Fit on the rows idx_s; own-half predictions (want_oob: out-of-bag, or from the inner folds when `f_all` is given) and/or
  ## opposite-half predictions for the rows idx_te.
  fit_half <- function(idx_s, idx_te, want_oob, want_te) {
    u <- unit_all[idx_s]; o <- okey[rid[idx_s]]
    L <- mf_layout(u, o)
    if (is.null(L) || length(L$nu) < 2L) return(mf_fail("fewer than two units in a cell group"))
    nu <- length(L$nu)
    ys <- y_all[idx_s]
    if (any(!is.finite(ys))) return(mf_fail("non-finite pseudo-outcomes"))
    Y <- matrix(NA_real_, nu, length(L$ou)); Y[cbind(L$pu, L$po)] <- ys
    Xs <- X_all[rid[idx_s], , drop = FALSE]
    if (!all(vapply(seq_len(ncol(Xs)), function(k) mf_constant_by(Xs[, k], L$pu, nu), logical(1)))) return(mf_fail("covariates differ between cells of the same unit"))
    first <- idx_s[match(seq_along(L$nu), L$pu)]
    Xu <- X_all[rid[first], , drop = FALSE]
    wu <- if (is.null(w_all)) NULL else w_all[first]
    if (!is.null(w_all) && !mf_constant_by(w_all[idx_s], L$pu, nu)) return(mf_fail("weights differ between cells of the same unit"))
    if (!is.null(cl_all) && !mf_constant_by(cl_all[idx_s], L$pu, nu)) return(mf_fail("clusters differ between cells of the same unit"))
    fold_u <- NULL
    if (want_oob && !is.null(f_all)) {
      if (anyNA(f_all[idx_s])) return(mf_fail("inner fold ids are missing"))
      if (!mf_constant_by(f_all[idx_s], L$pu, nu)) return(mf_fail("inner folds differ between cells of the same unit"))
      fold_u <- f_all[first]
      if (length(unique(fold_u)) < 2L) fold_u <- NULL                      # as crossfit_hat(): one fold is out-of-bag
    }
    const <- apply(Y, 2L, function(v) !any(v != v[1L]))
    nc <- which(!const)

    ## Fit on the units `tr` (logical); out-of-bag predictions for them (oob) and predictions at the rows of Xnew.
    fitpred <- function(tr, Xnew = NULL, oob = FALSE) {
      mk <- function(n) matrix(rep(Y[1L, ], each = n), n, length(L$ou))     # constant outputs are their value
      M_oob <- if (oob) mk(sum(tr)); M_new <- if (!is.null(Xnew)) mk(nrow(Xnew))
      if (length(nc)) {
        if (sum(tr) < 2L) {                                                 # too few units for a forest: the (weighted) mean
          mu <- vapply(nc, function(k) if (!any(tr)) NA_real_ else if (is.null(wu)) mean(Y[tr, k]) else stats::weighted.mean(Y[tr, k], wu[tr]), numeric(1))
          if (oob) M_oob[, nc] <- rep(mu, each = nrow(M_oob))
          if (!is.null(Xnew)) M_new[, nc] <- rep(mu, each = nrow(M_new))
        } else {
          Ytr <- Y[tr, nc, drop = FALSE]
          wtr <- if (is.null(wu)) NULL else wu[tr]
          ctr <- clusters_for(first[tr])
          fit <- if (length(nc) >= 2L) {
            do.call(grf::multi_regression_forest, c(list(X = Xu[tr, , drop = FALSE], Y = Ytr, sample.weights = wtr, clusters = ctr,
                                                        compute.oob.predictions = oob), fopts))
          } else {
            do.call(grf::regression_forest, c(list(X = Xu[tr, , drop = FALSE], Y = Ytr[, 1L], sample.weights = wtr, clusters = ctr,
                                                   compute.oob.predictions = oob), mf_args(grf::regression_forest, forest_opts)))
          }
          if (oob) M_oob[, nc] <- as.matrix(predict(fit, num.threads = n_threads)$predictions)
          if (!is.null(Xnew)) M_new[, nc] <- as.matrix(predict(fit, Xnew, num.threads = n_threads)$predictions)
        }
      }
      list(oob = M_oob, new = M_new)
    }

    Xtu <- NULL; te_pos <- NULL
    if (want_te && length(idx_te)) {
      u2 <- unit_all[idx_te]; o2 <- okey[rid[idx_te]]
      pu2 <- match(u2, unique(u2)); po2 <- match(o2, L$ou)
      if (anyNA(po2) || anyDuplicated(pu2 + (po2 - 1L) * length(unique(u2)))) return(mf_fail("held-out units do not match the outputs"))
      Xt <- X_all[rid[idx_te], , drop = FALSE]
      if (!all(vapply(seq_len(ncol(Xt)), function(k) mf_constant_by(Xt[, k], pu2, length(unique(u2))), logical(1)))) return(mf_fail("held-out covariates differ between cells of the same unit"))
      first2 <- idx_te[match(seq_along(unique(u2)), pu2)]
      Xtu <- X_all[rid[first2], , drop = FALSE]
      te_pos <- list(pu = pu2, po = po2)
    }

    all_u <- rep(TRUE, nu)
    P <- Pte <- NULL
    if (is.null(fold_u)) {
      r <- fitpred(all_u, Xtu, oob = want_oob)
      P <- r$oob; Pte <- r$new
    } else {
      P <- matrix(NA_real_, nu, length(L$ou))
      for (k in unique(fold_u)) {
        te_u <- fold_u == k
        P[te_u, ] <- fitpred(!te_u, Xu[te_u, , drop = FALSE])$new
      }
      if (!is.null(Xtu)) Pte <- fitpred(all_u, Xtu)$new
    }
    list(oob = if (want_oob) P[cbind(L$pu, L$po)] else NULL,
         te = if (!is.null(te_pos)) Pte[cbind(te_pos$pu, te_pos$po)] else NULL)
  }

  for (idx_g in split(i, gid)) {
    idx1 <- idx_g[sample_all[idx_g] == 1L]; idx2 <- idx_g[sample_all[idx_g] == 2L]
    r1 <- r2 <- NULL; ok <- TRUE
    if (mode == "within") {
      if (length(idx1)) { r1 <- fit_half(idx1, integer(), TRUE, FALSE); ok <- ok && !is.null(r1) }
      if (length(idx2)) { r2 <- fit_half(idx2, integer(), TRUE, FALSE); ok <- ok && !is.null(r2) }
    } else if (mode == "both") {
      if (length(idx1)) { r1 <- fit_half(idx1, idx2, TRUE, TRUE); ok <- ok && !is.null(r1) }
      if (length(idx2)) { r2 <- fit_half(idx2, idx1, TRUE, TRUE); ok <- ok && !is.null(r2) }
    } else {
      if (length(idx1) && length(idx2)) {
        r1 <- fit_half(idx1, idx2, FALSE, TRUE); r2 <- fit_half(idx2, idx1, FALSE, TRUE)
        ok <- !is.null(r1) && !is.null(r2)
      } else ok <- FALSE
    }
    if (!ok) next
    if (mode == "across") {
      val[rid[idx2]] <- r1$te; val[rid[idx1]] <- r2$te
    } else {
      if (!is.null(r1)) val[rid[idx1]] <- r1$oob
      if (!is.null(r2)) val[rid[idx2]] <- r2$oob
      if (mode == "both") {
        if (!is.null(r1) && length(idx2)) val_o[rid[idx2]] <- r1$te
        if (!is.null(r2) && length(idx1)) val_o[rid[idx1]] <- r2$te
      }
    }
    done[rid[idx_g]] <- TRUE
  }
  list(done = done, val = val, val_o = val_o)
}

## ------------------------------------------------------------------------------------------------------------
## Causal forests: one multi_arm_causal_forest per sample half with the instrument bins as arms and the other margins
## (treatment thresholds, outcome sets, conditions) as outcomes. The effect of a cell (zmargin m = bin m against the bin
## below it) is the difference of the two arms' effects against the lowest bin. Out-of-bag predictions for the own half,
## the opposite half's forest for the other half (`te`), as fit_models() returns them.
## `unit_all`: the original row of each stacked row; `zm_all`: the cell's upper bin; `w_all` the cell's binary instrument,
## `arm_levels` the sorted bin values of the instrument.
## Reasons why groups fell back to separate forests, collected over one pass (reported by the caller as a warning).
.mf_state <- new.env(parent = emptyenv())
mf_fail <- function(why) {
  .mf_state$why <- c(.mf_state$why, why)
  if (isTRUE(getOption("ivtest.mf_debug"))) message("multiforest: group falls back (", why, ")")
  NULL
}
mf_reset <- function() .mf_state$why <- character()
mf_reasons <- function() unique(.mf_state$why)

## The warning for an explicitly requested multi-output step that is not (fully) used.
mf_warn <- function(step, reasons, n_fallback = NULL, n_groups = NULL) {
  what <- switch(step, Q = "the nuisance forests for Q", Z = "the instrument propensities", "the causal forests")
  part <- if (!is.null(n_fallback)) sprintf(" for %d of %d groups", n_fallback, n_groups) else ""
  warning("multiforest = \"", step, "\": using separate forests instead of multi-output forests for ", what, part,
          " because ", paste(reasons, collapse = "; "), ".", call. = FALSE)
}

mf_arm_pass <- function(DT, i, rid, X_all, y_all, w_all, cl_all, wgt_all, unit_all, zm_all, z_lin, sample_all, grp_cols,
                        arm_col, arm_levels, forest_opts, n_threads, clusters_for, f_all = NULL) {
  mf_reset()
  n_i <- length(i)
  oob <- te <- rep(NA_real_, n_i)
  done <- rep(FALSE, n_i)
  res0 <- list(done = done, oob = oob, te = te)
  if ("block" %in% grp_cols || anyNA(unit_all[i]) || any(z_lin[i], na.rm = TRUE)) {
    mf_fail(c(if ("block" %in% grp_cols) "instruments are stacked in blocks", if (anyNA(unit_all[i])) "rows lack a unit id", if (any(z_lin[i], na.rm = TRUE)) "the instrument enters linearly"))
    return(res0)
  }
  has_arm <- arm_col %in% grp_cols
  if (has_arm && (is.null(arm_levels) || anyNA(zm_all[i]))) {
    mf_fail("the instrument bins are not known")
    return(res0)
  }
  fixed <- intersect(grp_cols, "linear")
  outc <- setdiff(grp_cols, c(arm_col, fixed))
  gid <- if (length(fixed)) data.table::frankv(DT[i, ..fixed], ties.method = "dense") else rep(1L, n_i)
  okey <- mf_key(DT, outc, i)
  fopts <- mf_args(grf::multi_arm_causal_forest, forest_opts)
  below <- function(m) arm_levels[match(m, arm_levels) - 1L]   # the bin under cell m (NA for the lowest bin)

  ## the arm (bin) of each row's unit, and the cell's upper and lower arm
  rows_arm <- function(idx) {
    if (has_arm) {
      zm <- zm_all[idx]; up <- zm; lo <- below(zm)
      list(arm = ifelse(w_all[idx] == 1, up, lo), up = up, lo = lo)
    } else {
      list(arm = w_all[idx], up = rep(1, length(idx)), lo = rep(0, length(idx)))
    }
  }

  fit_half <- function(idx_s, idx_te, want_te) {
    u <- unit_all[idx_s]; o <- okey[rid[idx_s]]
    nu <- unique(u); pu <- match(u, nu); ou <- unique(o); po <- match(o, ou)
    if (length(nu) < 2L) return(mf_fail("fewer than two units"))
    ra <- rows_arm(idx_s)
    if (anyNA(ra$arm) || anyNA(ra$up) || anyNA(ra$lo)) return(mf_fail("missing instrument bins"))
    if (!mf_constant_by(ra$arm, pu, length(nu))) return(mf_fail("a unit appears in different instrument arms across cells"))
    ys <- y_all[idx_s]
    if (any(!is.finite(ys))) return(mf_fail("non-finite pseudo-outcomes"))
    Y <- matrix(NA_real_, length(nu), length(ou)); Y[cbind(pu, po)] <- ys
    if (anyNA(Y) || any(abs(ys - Y[cbind(pu, po)]) > 1e-12)) return(mf_fail("a unit's pseudo-outcome differs between cells of the same output"))     # the outcome of a unit must not depend on the cell
    Xs <- X_all[rid[idx_s], , drop = FALSE]
    if (!all(vapply(seq_len(ncol(Xs)), function(k) mf_constant_by(Xs[, k], pu, length(nu)), logical(1)))) return(mf_fail("covariates differ between cells of the same unit"))
    if (!is.null(wgt_all) && !mf_constant_by(wgt_all[idx_s], pu, length(nu))) return(mf_fail("weights differ between cells of the same unit"))
    if (!is.null(cl_all) && !mf_constant_by(cl_all[idx_s], pu, length(nu))) return(mf_fail("clusters differ between cells of the same unit"))
    first <- idx_s[match(seq_along(nu), pu)]
    Xu <- X_all[rid[first], , drop = FALSE]
    arm_u <- ra$arm[match(seq_along(nu), pu)]
    lv <- sort(unique(arm_u))
    if (length(lv) < 2L) return(mf_fail("fewer than two instrument arms in a sample half"))
    W <- factor(arm_u, levels = lv)
    if (any(table(W) < 2L)) return(mf_fail("an instrument arm has fewer than two units"))
    if (!all(c(ra$up, ra$lo) %in% lv)) return(mf_fail("a cell's instrument bins are missing from the arms"))
    fold_u <- NULL
    if (!is.null(f_all)) {
      if (anyNA(f_all[idx_s])) return(mf_fail("inner fold ids are missing"))
      if (!mf_constant_by(f_all[idx_s], pu, length(nu))) return(mf_fail("inner folds differ between cells of the same unit"))
      fold_u <- f_all[first]
      if (length(unique(fold_u)) < 2L) fold_u <- NULL                      # as fit_models(): one fold is out-of-bag
    }
    fit_arm <- function(tr, oob) {
      if (any(table(W[tr]) < 2L)) return(NULL)
      do.call(grf::multi_arm_causal_forest,
              c(list(X = Xu[tr, , drop = FALSE], Y = Y[tr, , drop = FALSE], W = W[tr], sample.weights = if (is.null(wgt_all)) NULL else wgt_all[first[tr]],
                     clusters = clusters_for(first[tr]), compute.oob.predictions = oob), fopts))
    }
    tau_at <- function(P, uidx, aidx, oidx) {       # P: n x (arms - 1) x outcomes, the baseline arm has effect 0
      r <- numeric(length(uidx)); nz <- aidx > 1L
      r[nz] <- P[cbind(uidx[nz], aidx[nz] - 1L, oidx[nz])]
      r
    }
    shape <- function(p, n) { dim(p) <- c(n, length(lv) - 1L, length(ou)); p }
    all_u <- rep(TRUE, length(nu))
    need_te <- want_te && length(idx_te)
    fit <- NULL
    if (is.null(fold_u)) {
      fit <- fit_arm(all_u, TRUE)
      P <- shape(predict(fit, num.threads = n_threads)$predictions, length(nu))
    } else {
      P <- array(NA_real_, c(length(nu), length(lv) - 1L, length(ou)))
      for (k in unique(fold_u)) {
        te_u <- fold_u == k
        fk <- fit_arm(!te_u, FALSE)
        if (is.null(fk)) return(mf_fail("an instrument arm has fewer than two units outside an inner fold"))
        P[te_u, , ] <- shape(predict(fk, Xu[te_u, , drop = FALSE], num.threads = n_threads)$predictions, sum(te_u))
      }
      if (need_te) fit <- fit_arm(all_u, FALSE)
    }
    oob_rows <- tau_at(P, pu, match(ra$up, lv), po) - tau_at(P, pu, match(ra$lo, lv), po)
    te_rows <- NULL
    if (need_te) {
      u2 <- unit_all[idx_te]; nu2 <- unique(u2); pu2 <- match(u2, nu2); po2 <- match(okey[rid[idx_te]], ou)
      ra2 <- rows_arm(idx_te)
      if (anyNA(po2) || anyNA(ra2$up) || anyNA(ra2$lo) || !all(c(ra2$up, ra2$lo) %in% lv)) return(mf_fail("held-out cells do not match the fitted arms"))
      Xt <- X_all[rid[idx_te], , drop = FALSE]
      if (!all(vapply(seq_len(ncol(Xt)), function(k) mf_constant_by(Xt[, k], pu2, length(nu2)), logical(1)))) return(mf_fail("held-out covariates differ between cells of the same unit"))
      Xtu <- X_all[rid[idx_te[match(seq_along(nu2), pu2)]], , drop = FALSE]
      P2 <- shape(predict(fit, Xtu, num.threads = n_threads)$predictions, length(nu2))
      te_rows <- tau_at(P2, pu2, match(ra2$up, lv), po2) - tau_at(P2, pu2, match(ra2$lo, lv), po2)
    }
    list(oob = oob_rows, te = te_rows)
  }

  for (idx_g in split(i, gid)) {
    idx1 <- idx_g[sample_all[idx_g] == 1L]; idx2 <- idx_g[sample_all[idx_g] == 2L]
    r1 <- r2 <- NULL; ok <- TRUE
    if (length(idx1)) { r1 <- fit_half(idx1, idx2, TRUE); ok <- ok && !is.null(r1) }
    if (ok && length(idx2)) { r2 <- fit_half(idx2, idx1, TRUE); ok <- ok && !is.null(r2) }
    if (!ok) next
    if (!is.null(r1)) { oob[rid[idx1]] <- r1$oob; if (length(idx2)) te[rid[idx2]] <- r1$te }
    if (!is.null(r2)) { oob[rid[idx2]] <- r2$oob; if (length(idx1)) te[rid[idx1]] <- r2$te }
    done[rid[idx_g]] <- TRUE
  }
  list(done = done, oob = oob, te = te)
}

## ------------------------------------------------------------------------------------------------------------
## Instrument propensities: one grf::probability_forest per sample half on the binned instrument gives P(bin = k | x) for
## every bin; the propensity of a cell (threshold m, holding the units in the bins below m and at m) follows by Bayes:
## P(bin = m | x, bin in {below m, m}) = p_m / (p_below + p_m). Same arguments and result as mf_regression_pass() (the
## cell's indicator `y_all` is the instrument 1{bin >= m}); `zm_all` is the cell's threshold m.
mf_prob_pass <- function(DT, i, rid, X_all, y_all, w_all, cl_all, unit_all, zm_all, sample_all, grp_cols, arm_levels,
                         mode, forest_opts, n_threads, clusters_for, f_all = NULL) {
  mf_reset()
  n_i <- length(i)
  val <- val_o <- rep(NA_real_, n_i)
  done <- rep(FALSE, n_i)
  res0 <- list(done = done, val = val, val_o = val_o)
  if (!("zmargin" %in% grp_cols)) return(res0)
  if ("block" %in% grp_cols) { mf_fail("instruments are stacked in blocks"); return(res0) }
  if (is.null(arm_levels) || anyNA(zm_all[i]) || anyNA(unit_all[i])) { mf_fail("the instrument bins or unit ids are not known"); return(res0) }
  coarse <- setdiff(grp_cols, "zmargin")
  gid <- if (length(coarse)) data.table::frankv(DT[i, ..coarse], ties.method = "dense") else rep(1L, n_i)
  fopts <- mf_args(grf::probability_forest, forest_opts)
  below <- function(m) arm_levels[match(m, arm_levels) - 1L]
  eps <- 1e-8

  rows_bin <- function(idx) ifelse(y_all[idx] == 1, zm_all[idx], below(zm_all[idx]))

  ## Class probabilities of the units `tr` (logical) for the rows of Xnew (and out-of-bag for tr itself if oob),
  ## as a matrix with one column per bin, zero for a bin absent from the training units.
  fit_half <- function(idx_s, idx_te, want_oob, want_te) {
    u <- unit_all[idx_s]; nu <- unique(u); pu <- match(u, nu)
    if (length(nu) < 2L) return(mf_fail("fewer than two units"))
    b <- rows_bin(idx_s)
    if (anyNA(b) || !mf_constant_by(b, pu, length(nu))) return(mf_fail("a unit's instrument bin differs between its cells"))
    Xs <- X_all[rid[idx_s], , drop = FALSE]
    if (!all(vapply(seq_len(ncol(Xs)), function(k) mf_constant_by(Xs[, k], pu, length(nu)), logical(1)))) return(mf_fail("covariates differ between cells of the same unit"))
    if (!is.null(w_all) && !mf_constant_by(w_all[idx_s], pu, length(nu))) return(mf_fail("weights differ between cells of the same unit"))
    if (!is.null(cl_all) && !mf_constant_by(cl_all[idx_s], pu, length(nu))) return(mf_fail("clusters differ between cells of the same unit"))
    first <- idx_s[match(seq_along(nu), pu)]
    Xu <- X_all[rid[first], , drop = FALSE]
    wu <- if (is.null(w_all)) NULL else w_all[first]
    bu <- b[match(seq_along(nu), pu)]
    lv <- sort(unique(bu))
    if (length(lv) < 2L) return(mf_fail("fewer than two instrument bins in a sample half"))
    fold_u <- NULL
    if (want_oob && !is.null(f_all)) {
      if (anyNA(f_all[idx_s])) return(mf_fail("inner fold ids are missing"))
      if (!mf_constant_by(f_all[idx_s], pu, length(nu))) return(mf_fail("inner folds differ between cells of the same unit"))
      fold_u <- f_all[first]
      if (length(unique(fold_u)) < 2L) fold_u <- NULL
    }
    bins <- as.character(arm_levels)
    fitpred <- function(tr, Xnew = NULL, oob = FALSE) {
      fac <- factor(bu[tr], levels = lv)
      if (sum(tr) < 2L || length(unique(bu[tr])) < 2L) {                    # one bin only: its class probability is 1
        full <- function(n) { M <- matrix(0, n, length(arm_levels), dimnames = list(NULL, bins)); if (sum(tr)) M[, as.character(bu[tr][1L])] <- 1; M }
        return(list(oob = if (oob) full(sum(tr)), new = if (!is.null(Xnew)) full(nrow(Xnew))))
      }
      fit <- do.call(grf::probability_forest,
                     c(list(X = Xu[tr, , drop = FALSE], Y = droplevels(fac), sample.weights = if (is.null(wu)) NULL else wu[tr],
                            clusters = clusters_for(first[tr]), compute.oob.predictions = oob), fopts))
      place <- function(pr) {
        M <- matrix(0, nrow(pr), length(arm_levels), dimnames = list(NULL, bins))
        cn <- as.character(as.numeric(colnames(pr))); M[, cn] <- pr; M
      }
      list(oob = if (oob) place(predict(fit, num.threads = n_threads)$predictions),
           new = if (!is.null(Xnew)) place(predict(fit, Xnew, num.threads = n_threads)$predictions))
    }
    Xtu <- NULL
    if (want_te && length(idx_te)) {
      u2 <- unit_all[idx_te]; nu2 <- unique(u2); pu2 <- match(u2, nu2)
      Xt <- X_all[rid[idx_te], , drop = FALSE]
      if (!all(vapply(seq_len(ncol(Xt)), function(k) mf_constant_by(Xt[, k], pu2, length(nu2)), logical(1)))) return(mf_fail("held-out covariates differ between cells of the same unit"))
      Xtu <- X_all[rid[idx_te[match(seq_along(nu2), pu2)]], , drop = FALSE]
    }
    all_u <- rep(TRUE, length(nu))
    P <- Pte <- NULL
    if (is.null(fold_u)) {
      r <- fitpred(all_u, Xtu, oob = want_oob); P <- r$oob; Pte <- r$new
    } else {
      P <- matrix(NA_real_, length(nu), length(arm_levels))
      for (k in unique(fold_u)) {
        te_u <- fold_u == k
        P[te_u, ] <- fitpred(!te_u, Xu[te_u, , drop = FALSE])$new
      }
      if (!is.null(Xtu)) Pte <- fitpred(all_u, Xtu)$new
    }
    ## the cell propensity of a row: p_m / (p_below + p_m)
    prop <- function(Pm, pu_rows, idx) {
      up <- match(zm_all[idx], arm_levels); lo <- up - 1L
      pm <- Pm[cbind(pu_rows, up)]; pl <- Pm[cbind(pu_rows, lo)]
      pmin(pmax(pm / pmax(pm + pl, eps), 0), 1)
    }
    list(oob = if (want_oob) prop(P, pu, idx_s) else NULL,
         te = if (!is.null(Xtu)) prop(Pte, pu2, idx_te) else NULL)
  }

  for (idx_g in split(i, gid)) {
    idx1 <- idx_g[sample_all[idx_g] == 1L]; idx2 <- idx_g[sample_all[idx_g] == 2L]
    r1 <- r2 <- NULL; ok <- TRUE
    if (mode == "within") {
      if (length(idx1)) { r1 <- fit_half(idx1, integer(), TRUE, FALSE); ok <- ok && !is.null(r1) }
      if (length(idx2)) { r2 <- fit_half(idx2, integer(), TRUE, FALSE); ok <- ok && !is.null(r2) }
    } else if (mode == "both") {
      if (length(idx1)) { r1 <- fit_half(idx1, idx2, TRUE, TRUE); ok <- ok && !is.null(r1) }
      if (length(idx2)) { r2 <- fit_half(idx2, idx1, TRUE, TRUE); ok <- ok && !is.null(r2) }
    } else {
      if (length(idx1) && length(idx2)) {
        r1 <- fit_half(idx1, idx2, FALSE, TRUE); r2 <- fit_half(idx2, idx1, FALSE, TRUE)
        ok <- !is.null(r1) && !is.null(r2)
      } else ok <- FALSE
    }
    if (!ok) next
    if (mode == "across") {
      val[rid[idx2]] <- r1$te; val[rid[idx1]] <- r2$te
    } else {
      if (!is.null(r1)) val[rid[idx1]] <- r1$oob
      if (!is.null(r2)) val[rid[idx2]] <- r2$oob
      if (mode == "both") {
        if (!is.null(r1) && length(idx2)) val_o[rid[idx2]] <- r1$te
        if (!is.null(r2) && length(idx1)) val_o[rid[idx1]] <- r2$te
      }
    }
    done[rid[idx_g]] <- TRUE
  }
  list(done = done, val = val, val_o = val_o)
}
