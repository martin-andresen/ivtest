# ivtest

Tools for detecting violations of instrument validity (monotonicity, exclusion and other LATE assumptions) using machine learning.

The package was formerly called `montest`. The old function names `montest()`, `montestplot()` and `montest_version()` remain available as aliases (`montest_seeds()` is replaced by `ivtest(..., seed = 1:51)`), so older scripts only need `library(montest)` replaced by `library(ivtest)`.

## Installation

You can install the development version from GitHub:

```r
install.packages("devtools")
pak::pak("martin-andresen/ivtest")
```

**Version 1.0.0.** The version number does not identify the exact code; the GitHub commit ID does. Find it in `ivtest_version()$sha`, in `$version$sha` of the results of `ivtest()`, `seqtest()` and `bintest()`, also with several seeds, or in the `RemoteSha` field of `packageDescription("ivtest")`. The commit ID is recorded when installing from GitHub as above, not when installing from a local folder. Look up a commit at `https://github.com/martin-andresen/ivtest/commit/<ID>`.

## Overview

`ivtest` searches for violations of monotonicity and LATE assumptions in subsets of the data and over margins using sample splitting and machine learning methods.

`ivtestplot` provides visualization tools for the detected violations.

## Example

```r
library(ivtest)
data <- fct_datasim(setup = "A", n = 3000, J = 1, K = 1)

# fml is a fixest-style formula: Y ~ X | FE | D ~ Z
# (the FE part is optional and can be omitted)
# (fixed effects currently require parametric = TRUE)
fml <- Y ~ Xvar1 + Xvar2 + Xvar3 | D ~ Z

# Simple monotonicity test
out <- ivtest(
   fml = fml,
   data = data,
   condition = "simple")

# Test multiple conditions, pooling evidence
out2 <- ivtest(
   fml = fml,
   data = data,
   condition = c("simple", "KR", "MW"))
```

## Main functions

- `ivtest()` — detects violations of monotonicity / LATE assumptions
- `seqtest()` — wrapper for ivtest(), to test violations of instrument validity with multiple treatment parts with a sequential structure
- `bintest()` — wrapper for ivtest(), to test whether the instrument affects a finer treatment inside coarser bins
- `ivtestplot()` — visualizes results

## Status

This is a research package under active development. Beware that with large data,
estimation may be computationally heavy. Reduce computation time by reducing Dsubsets,
Zsubsets, Ysubsets, using conditions that are simpler to test (e.g. condition="simple" or 
condition="MW" rather than condition="KR"), or reduce the number of inner folds.

The package is developed as part of the paper "Testing Monotonicity and instrument validity: Methods and Evidence from the Applied IV Literature", joint with Tymon Słoczyński and Martin Huber

## Author
Martin Eckhoff Andresen, Department of Economics, University of Oslo

Please get in touch with comments or feedback m.e.andresen@econ.uio.no
