#' Test whether the instrument moves the treatment within its bins
#'
#' Binning a multivalued treatment for \code{ivtest(condition = "KR")} adds to the tested assumptions that the
#' instrument moves no unit within a bin (such a move changes Y without changing the binned treatment, which violates
#' exclusion for it). \code{bintest()} tests this directly: the null hypothesis is monotonicity in the finer reference
#' treatment together with no unit moved within a bin of \code{Dcut}, i.e. that the instrument either leaves a unit's
#' (reference) treatment unchanged or moves it to a higher bin.
#'
#' By Hall's theorem such a joint distribution of potential treatments exists if and only if, for every bin b and every
#' nonempty set A of its reference values, \eqn{P(D \in A \cup \{D > b\} | z') \ge P(D \in A \cup \{D > b\} | z)}
#' for the higher instrument value z'. These are the Kwon-Roth/Sun KR conditions with the bin of D as the treatment
#' and the position of D within its bin as the outcome ("the outcome depends on the instrument only through the
#' treatment" is "no unit moves within a bin"), so \code{bintest()} builds these two variables and runs
#' \code{ivtest(condition = "KR")} on them, with all of its options (covariates, fixed effects, several instruments,
#' localization). The test is sharp for this null.
#'
#' A rejection shows that the instrument moves the treatment within bins (or that monotonicity fails in the
#' reference treatment), so a rejection of \code{"KR"} with these bins may be due to the binning: use
#' \code{ivtest()}'s \code{Dcut.slack} or finer bins. A non-rejection does not show that nobody moves within a bin:
#' some such moves are observationally equivalent to none (when they are offset by units entering and leaving the bin).
#' The test does not use the outcome. There are about \eqn{2^{n_b}} sets per bin with \eqn{n_b} reference values in it.
#'
#' @param fml Formula as in \code{\link{ivtest}}, \code{Y ~ X | D ~ Z} (or \code{~ X | D ~ Z}); an outcome on the
#'   left is ignored. One treatment.
#' @param data Data frame.
#' @param Dcut The bins of the treatment whose use is checked, as in \code{ivtest()} (default \code{"equisized:4"}).
#' @param Dref The finer reference treatment, as \code{Dcut.slack} in \code{ivtest()}: \code{"none"} (default) for
#'   D as it is, a single whole number L for L bins of the type of \code{Dcut}, or any \code{Dcut}-type spec. The
#'   reference is the common refinement of these bins and those of \code{Dcut}.
#' @param ... Further arguments to \code{ivtest()}, except \code{condition}, \code{Ycut}, \code{Dcut.slack},
#'   \code{block}, \code{kr_sums}, \code{joint} and the deprecated \code{Dsubsets}/\code{gridtypeD}.
#'
#' @param file,keep_fits Only with several seeds (\code{seed}, passed on to \code{ivtest()}, with several values):
#'   see \code{\link{ivtest}} and \link{ivtest-seeds}.
#'
#' @return With several seeds, an object of class \code{"ivtest_seeds"}, see \link{ivtest-seeds}. Otherwise the
#'   \code{ivtest} object of the KR call, of class \code{"bintest"}, plus \code{within}, a table giving for
#'   each bin (\code{dval}) and position (\code{pos}, the values in the \code{yval} labels) the treatment values it
#'   stands for, \code{binning$D} and \code{binning$Dref} (the bins and the reference intervals), and \code{call}.
#'
#' @seealso ivtest
#' @export
bintest <- function(fml, data, Dcut = NULL, Dref = "none", ..., file = NULL, keep_fits = FALSE) {
  mc <- match.call()
  dots <- list(...)
  bad <- intersect(c("condition", "Ycut", "Ysubsets", "gridtypeY", "Dcut.slack", "block", "kr_sums", "joint",
                     "Dsubsets", "gridtypeD", "fml"), names(dots))
  if (length(bad)) {
    stop("bintest() sets `", paste(bad, collapse = "`, `"), "` itself.", call. = FALSE)
  }
  ## Several seeds: run this call once per seed and combine (see R/seeds.R).
  if (length(dots[["seed"]]) > 1L) {
    return(mts_dispatch("bintest", mc, environment(), names(formals(sys.function())), dots,
                        dots[["seed"]], file, keep_fits))
  }
  mts_single_seed(file, keep_fits)
  data <- data.table::as.data.table(data.table::copy(data))

  p <- parse_iv_formula(fml)
  if (is.null(p$iv)) stop("No IV part found. Expected a formula like Y ~ X | D ~ Z.", call. = FALSE)
  d_terms <- attr(stats::terms(stats::as.formula(call("~", p$iv[[2L]]))), "term.labels")
  if (length(d_terms) != 1L || !d_terms %in% names(data)) {
    stop("bintest() requires exactly one treatment variable in the IV part, present in `data`.", call. = FALSE)
  }
  D <- d_terms
  if (isTRUE(p$has_lhs)) message("bintest(): the outcome on the left of `fml` is not used.")

  spec_D <- parse_bin_spec(Dcut, "Dcut")
  if (is.null(spec_D)) spec_D <- list(type = "count", n = 4L, grid = "equisized")
  spec_ref <- resolve_slack_spec(Dref, spec_D)
  w <- if (is.null(dots$weight)) NULL else data[[dots$weight]]

  coarse <- bin_vec(data[[D]], spec_D, w, D)
  ds <- dslack_ref(data[[D]], coarse, spec_ref, w, label = D)
  lut <- dslack_lut(coarse, ds$ref)
  pos <- ds$ref - lut$lo[match(coarse, lut$dval)]
  if (all(lut$hi == lut$lo)) {
    stop("Every bin of `Dcut` holds a single reference value of `", D, "`: nothing can move within a bin.",
         call. = FALSE)
  }

  newname <- function(base) {
    while (base %in% names(data)) base <- paste0(base, "_")
    base
  }
  Dbin <- newname("Dbin__")
  Dpos <- newname("Dpos__")
  data.table::set(data, j = Dbin, value = coarse)
  data.table::set(data, j = Dpos, value = pos)

  pipe <- rebuild_pipe(c(p$rf_parts, list(as.name(Dbin))))
  f <- stats::as.formula(call("~", call("~", as.name(Dpos), pipe), p$iv[[3L]]), env = p$env)

  fit <- do.call(ivtest, c(list(fml = f, data = data, condition = "KR", Dcut = "none", Ycut = "none"), dots))

  ## What each (bin, position) stands for.
  within <- data.table::data.table(dval = coarse, pos = pos, ref = ds$ref)[!is.na(ref)]
  within <- unique(within)[order(dval, pos)]
  within[, values := ds$intervals[ref + 1L]]
  within[, ref := NULL]

  fit$within <- within
  fit$binning$D <- bin_info(spec_D, data[[D]], coarse)
  fit$binning$Dref <- list(spec = bin_info(spec_ref)$spec, intervals = ds$intervals)
  fit$binning$Y <- NULL
  names(fit)[names(fit) == "call"] <- "ivtest_call"
  fit$call <- mc
  structure(fit, class = "bintest")
}

#' @export
print.bintest <- function(x, ...) {
  cat("bintest: no instrument-induced moves within the treatment bins; minimum p-values\n")
  print(signif(x$minp, 4))
  cat("\nPositions within bins (the yval labels):\n")
  print(x$within)
  invisible(x)
}
