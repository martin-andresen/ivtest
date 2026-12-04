## reserved_scan(): every name that the package code uses inside a data.table `[ ]` call (i, j, by) or as a `:=`
## target, plus the internal column names below. A user column with one of these names would be resolved instead of
## (or be overwritten by) the package's own variable/column, so ivtest() aliases such columns internally (see
## alias_collisions()). Used by data-raw/reserved_names.R, which writes R/reserved.R, and by
## tests/testthat/test-reserved.R, which checks that R/reserved.R is current.
reserved_scan <- function(ns = asNamespace("ivtest")) {
  fns <- Filter(is.function, mget(setdiff(ls(ns, all.names = TRUE), ".mt_reserved"), envir = ns))
  hits <- character()
  walk <- function(e) {
    if (is.call(e)) {
      h <- e[[1L]]
      if (is.symbol(h) && as.character(h) == "[" && length(e) >= 4L) {
        for (a in as.list(e)[-(1:2)]) if (!missing(a)) hits <<- c(hits, all.vars(a))
      }
      if (is.symbol(h) && as.character(h) == ":=" && length(e) == 3L) {
        lhs <- e[[2L]]
        hits <<- c(hits, all.vars(lhs), if (is.character(lhs)) lhs)
        if (is.call(lhs)) for (a in as.list(lhs)) if (is.character(a)) hits <<- c(hits, a)
      }
      for (a in as.list(e)) if (!missing(a)) walk(a)
    }
  }
  for (f in fns) walk(body(f))
  internal_cols <- c("Q", "Q.hat", "sample", "zmargin", "dval", "yval", "condition", "equation", "block", "id_",
                     "scores", "scores_v", "pred", "pred_o", "w_eff", "linear", "Avals", "cf_fold", "zcell__", "level_w__")
  nm <- sort(unique(c(hits, internal_cols)))
  nm[!grepl("^[.]", nm) & nzchar(nm) & make.names(nm) == nm]
}
