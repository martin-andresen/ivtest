## Loaded last (file name), after the functions it aliases. Former names, from when the package was called montest. They remain available so that older scripts run
## unchanged after replacing library(montest) with library(ivtest).

#' Former names of ivtest functions
#'
#' The package was called \pkg{montest} until December 2026. The old function names remain available as aliases:
#' \code{montest()} is \code{\link{ivtest}()}, \code{montestplot()} is \code{\link{ivtestplot}()},
#' \code{montest_seeds()} is \code{\link{ivtest_seeds}()} and \code{montest_version()} is
#' \code{\link{ivtest_version}()}. Options named \code{montest.*} are read when the corresponding
#' \code{ivtest.*} option is not set, and objects of the old class \code{"montest_seeds"} still print.
#'
#' @param ... Arguments passed to the new function.
#' @return The value of the new function.
#' @name montest-aliases
NULL

#' @rdname montest-aliases
#' @export
montest <- ivtest

#' @rdname montest-aliases
#' @export
montestplot <- ivtestplot

#' @rdname montest-aliases
#' @export
montest_seeds <- ivtest_seeds

#' @rdname montest-aliases
#' @export
montest_version <- ivtest_version

## Results of montest_seeds() saved before the rename have class "montest_seeds".
#' @export
print.montest_seeds <- function(x, ...) print.ivtest_seeds(x, ...)
