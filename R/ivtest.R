#' Tests of instrument validity (monotonicity and LATE assumptions) using sample splitting and machine learning
#'
#' \code{ivtest()} searches for violations of monotonicity and LATE assumptions in
#' data-adaptive subsets of the sample and across various margins using parametric and semiparametric methods. It combines sample splitting,
#' cross-fitting, and generalized random forest (or CART-based subset search) to identify
#' regions of the covariate space or margins of the instrument or treatment where test
#' statistics are most negative, and then evaluates those regions in the held-out sample.
#' The function supports several testable conditions, including a simple test of whether
#' the first stage is negative \code{"simple"}, the Kwon and Roth (2026)/Sun (2023) conditions \code{"KR"} (collapsing to Balke and Pearl (1997) in the case of binary instrument and treatment),
#' the Mourifie and Wan (2017) conditions  \code{"MW"}, and the first stage conditional on Y-test from
#' Andresen, Huber and Sloczynski (2026) \code{"AHS"}. Multivalued instruments, treatments and outcomes
#' are expanded across margins and discretized into bins before estimation or treated continuously, depending on options. See Details.
#'
#' @param data A \code{data.frame} or \code{data.table} containing the analysis sample.
#'   Observations with missing values in any variables used by the call are dropped.
#' @param fml A fixest-style formula on the form Y~X|fe|D~Z that specifies the IV call to be tested. Importantly, the instrument Z should be coded so that higher values of Z imply weakly higher values of D for everyone - positive monotonicity. By default, the X part of the formula is used for both nuisance estimation and heterogeneous effects. X may contain the same variables as FE, indicating that some FE variables should also be used for heterogeneity.
#' @param fml.Z Optional: A one-sided formula for the nuisance of the instrument. Defaults to the same as the the general formula in fml
#' @param fml.varZ Optional: A one-sided formula for the conditional-variance nuisance
#'   \eqn{v(X)=Var(Z|X,FE)} alone (see \code{doubly.robust}/\code{target} for when this is
#'   estimated), separately from \code{fml.Z}'s covariates for \code{Z}'s own conditional
#'   mean -- the two need not use the same covariates (e.g. a more parsimonious variance
#'   model for stability). Defaults to \code{fml.Z} (which itself defaults to \code{fml}'s
#'   main X part), i.e. the same covariates used for \code{Z}'s conditional mean. This variance is always estimated with a
#'   regression forest, whatever \code{parametric} says (a linear model for a squared residual
#'   can go negative and misspecification enters the score through a denominator); any fixed
#'   effects are still partialled out linearly (\code{feols}) before the forest.
#' @param fml.C Optional: A one-sided formula for the covariates of the causal forest and the subgroup search. Defaults to the X part of the general formula in fml. With fixed effects, see \code{C.features} for how they enter the search.
#' @param C.features With fixed effects, what the causal forest and the subgroup search split on: \code{"raw"} (default), the covariates as they are, so that cutoffs and \code{Xmeans} are in the units of the data; \code{"residualized"}, the covariates residualized on the fixed effects (position within the fixed-effect cells), except terms built from fixed-effect variables only and covariates the fixed effects absorb (e.g. a state characteristic with state fixed effects), which enter as they are; \code{"both"}, each covariate raw and, unless absorbed, also residualized (named \code{<name>.res}). It affects only which subsets are searched: the score-variance model uses residualized covariates in every case, and the nuisances of Z and Q do under \code{FE.method = "demean"} (see there). Without fixed effects the three are the same.
#' @param fml.varS Optional: A one-sided formula for the covariates of the score-variance model used when \code{priority = TRUE}. Defaults to \code{fml.C}.
#' @param fml.Q Optional: A one-sided formula used for the nuisance of the pseudo-outcome. Defaults to the same as the the general formula in fml
#' The formula may be one-sided and omit Y if testing only the simple first stage condition. Note that the exact functional form does not matter in the default case when \code{parametric=FALSE} because the command uses semiparametric methods.
#' @param parametric A boolean indicating whether nuisances should be estimated using the parametric functional form specified or using semiparametric methods (the default). In the latter case,
#' all fixed effects are residualized as specified in the FE part of the formula, while the functional form in the main part of the formula is ignored and determined by the corresponding regression forests for the nuisance parameters.
#' Fixed effects are currently not supported with \code{parametric=FALSE}: a formula with a fixed-effect part is an error, since the test can then over-reject badly. Use \code{parametric=TRUE}.
#' With fixed effects, \code{parametric=TRUE} in turn supports only \code{doubly.robust=FALSE} with \code{target="overlap"} (its defaults); \code{doubly.robust=TRUE} and \code{target="all"} are errors, since they need a forest model of the instrument's conditional variance with the fixed effects. So is \code{priority.var="scores"} (with \code{priority = TRUE}), which fits a forest model of the score variance.
#' \code{parametric} governs the conditional-mean nuisances (\code{Z}, \code{Q}, \code{Y}) only; the variance nuisances
#' (\code{fml.varZ}, and \code{fml.varS} for \code{priority}) are forest-based when they are fitted; under \code{parametric=TRUE} no
#' score-variance forest is fitted by default (see \code{priority.var}).
#' Nuisance fragility that can arise under \code{parametric=TRUE} (e.g. a linear-probability-model propensity falling outside \eqn{[0,1]}) is caught at score-construction time by the validity checks
#' described under \code{aipw.clip}.
#' @param condition Character vector selecting which tests to run. Allowed values are any combination of
#'   \code{"simple"}, \code{"KR"} (Kwon-Roth conditions), \code{"MW"} (Mourifie and Wan), \code{"AHS"} (Andresen-Huber-Sloczynski), or \code{"all"}.
#'   If \code{Y} is omitted from the formula, only \code{"simple"} is allowed.
#' @param target \code{NULL} (default: \code{"all"} with \code{doubly.robust = TRUE}, \code{"overlap"} with \code{doubly.robust = FALSE}; so, at the default of \code{doubly.robust}, \code{"all"} with \code{parametric = FALSE} and \code{"overlap"} with \code{parametric = TRUE}), \code{"all"} or \code{"overlap"}, to determine whether the function should target the average treatment effect (all) in the relevant subsample, or the overlap-adjusted / weighted ATE ("overlap").
#'   Applies to \code{"simple"}, \code{"KR"}, \code{"AHS"} and \code{"MW"} (for \code{"MW"}, whose scores are inverse probability weighted contrasts, \code{"overlap"} weights each row by \eqn{e(1-e)} with \eqn{e} the estimated instrument propensity; see \code{doubly.robust}), across both instrument representations (binary or
#'   continuous). These are genuinely different estimands whenever the underlying effect is heterogeneous in X: each row's score has conditional expectation equal to the *local* effect at that row's X, so
#'   \code{"all"} targets the plain (unweighted) average of those local effects, while \code{"overlap"} targets their variance-weighted average. When \code{doubly.robust=TRUE}, \code{target} changes only the
#'   weight used when aggregating scores into the final test statistic, not the per-row score formula itself. When \code{doubly.robust=FALSE}, \code{target} additionally selects which conditional-variance
#'   estimator normalizes each row's score (a fitted per-observation model for \code{"all"}, versus the raw empirical \eqn{(Z-\hat Z)^2} for \code{"overlap"}), so the per-row scores themselves differ between the two
#'   settings, not just their aggregation weight; \code{"overlap"} in that case coincides exactly with the classical Frisch-Waugh-Lovell / OLS partialling-out coefficient, at any level of aggregation (the full sample, or any subgroup subsequently averaged over).
#' @param doubly.robust Logical, default \code{NULL} (resolved from \code{parametric}: \code{TRUE}
#'   whenever \code{parametric = FALSE}, the overall default; \code{FALSE} whenever
#'   \code{parametric = TRUE}). If \code{TRUE}, scores are constructed using the doubly-robust
#'   (AIPW-style) moments, augmenting the residual term with the causal forest's predicted CATE.
#'   If \code{FALSE}, scores use the singly-robust/partialling-out (FWL) moment. "Singly robust" here means robust specifically to misspecification of the outcome nuisance
#'   \code{Q.hat}: the FWL score is consistent whenever the instrument's conditional mean \code{Z.hat} is correctly specified, for *any* \code{Q.hat} (which then only affects efficiency, not consistency) --
#'   but, unlike AIPW, offers no protection in the other direction. AIPW (\code{doubly.robust=TRUE}) is robust to
#'   misspecification of *either* nuisance, as long as the other is correct. AIPW's orthogonality protection matters most
#'   when nuisances are flexibly/ML-estimated (\code{parametric = FALSE}) -- under \code{parametric = TRUE} the nuisance
#'   functional form is trusted by construction, so AIPW buys comparatively little while still adding a second nuisance
#'   function's estimation noise, hence the conditional default above. Passing \code{doubly.robust} explicitly always
#'   overrides this regardless of \code{parametric}; see \code{target} for how the two interact when \code{doubly.robust=FALSE}.
#'   Applies to \code{"simple"}, \code{"KR"}, and \code{"AHS"}. \code{"MW"} does not use this scoring machinery (its
#'   scores are inverse probability weighted), and passing \code{doubly.robust = TRUE} with it is an error. Its value,
#'   including the default taken from \code{parametric}, still sets the default of \code{target}.
#' @param linearD Logical, default FALSE. If TRUE, the treatment D is scored on its raw/linear scale
#'   instead of being margin-stacked and binarized -- i.e. estimated with a linear, continuous,
#'   multivalued D rather than cut-and-stack. Only meaningful for \code{"simple"} and \code{"AHS"}, whose moment
#'   conditions support a slope-based representation; \code{"KR"} and \code{"MW"} are always indicator-based and
#'   always use the binarized representation, so \code{linearD = TRUE} is disallowed in combination with them. Downgraded to
#'   FALSE with a warning if D is binary in the data (no meaningful linear scoring in that case).
#' @param linearZ Logical or \code{NULL} (the default). If TRUE, the instrument Z is scored on its raw/linear scale
#'   instead of being margin-stacked and binarized -- i.e. estimated with a linear, continuous,
#'   multivalued Z rather than cut-and-stack. Only meaningful for \code{"simple"} and \code{"AHS"}; \code{"KR"}/
#'   \code{"MW"} always use the binarized representation, so \code{linearZ = TRUE} is disallowed in combination
#'   with them. Downgraded to FALSE with a warning if Z is binary in the data.
#'
#'   \code{NULL} resolves to TRUE only if all of the following hold, and to FALSE otherwise: \code{parametric = TRUE};
#'   every condition tested is \code{"simple"} or \code{"AHS"}; \code{Z} is numeric with more than four distinct values,
#'   so that it would be binned; none of \code{Zcut}, \code{Zsubsets} and \code{gridtypeZ} is given; and
#'   \code{"zmargin"} is not named in \code{pool} or \code{select}. With several instruments, every one of them must
#'   in addition be numeric and either two-valued or have more than four distinct values (at least one the latter).
#'   Binning such an instrument needs a model of each binned indicator, which the specification in \code{fml} does not
#'   imply. The linear scale tests a weaker implication, a weighted average across the margins of \code{Z}, so a
#'   violation at some values of \code{Z} can be offset by the others and the search cannot isolate them; set
#'   \code{linearZ = FALSE} to test the margins.
#' @param inner.folds Optional integer giving the number of within-sample folds used for
#'   cross-fitting nuisance functions and, optionally, forest predictions. Set to
#'   \code{NULL} to disable the inner split. Defaults to NULL - nuisances and predictions from causal forests are fit out-of-bag. See option crossfit, which decides which parts this applies to.
#' @param crossfit Character vector of what parts of the procedure to cross-fit. Accepts "Z","Q","Y","C". If e.g. "Z" appears in crossfit, nuissances for Z are cross fit, either across outer sample part (if inner.folds==NULL), or within outer sample part across inner folds. If "Z" does not appear, OOB predictions are used. "C" is for the causal forest fit.
#' @param stabilize.scores \code{"hajek"} (default, also \code{TRUE}) or \code{FALSE} (\code{"none"}).
#'   \code{"hajek"} normalizes the instrument weights (Hajek, self-normalized): for a binary instrument the arm weights
#'   \eqn{Z/e} and \eqn{(1-Z)/(1-e)} are each divided by their own (weighted) sample mean within every
#'   sample/margin cell, so each arm's weights average exactly one; for a continuous instrument (or a binary one
#'   estimated with fixed effects) the weight \eqn{(Z-e)/v} is divided by the cell mean of \eqn{(Z-e)^2/v}.
#'   This corrects finite-sample/cross-fitting drift in the estimated instrument nuisance \code{Z.hat}. Only the
#'   weight is normalized, the outcome residual keeps the original nuisances. Under \code{parametric=TRUE} the
#'   normalizers are pooled across the two sample halves. The design-level normalization is computed once, at
#'   whatever \code{sample}/\code{margins} level the nuisances were fit on. On the test side (final evaluation of
#'   AIPW with \code{doubly.robust=TRUE}, and the singly-robust score under \code{target="all"}) the normalizers are
#'   re-estimated within the tested cell and the standard error uses the linearized influence function, so it
#'   accounts for them (degrees of freedom reduced by the number of estimated normalizers). This does not
#'   re-estimate the causal forest's plug-in CATE prediction (\code{tau}) for that cell. It is never applied to the
#'   training-side adaptive search itself, and not to \code{doubly.robust=FALSE} with \code{target="overlap"},
#'   which uses its own centered/with-intercept construction (see \code{target}) and needs \code{Z.hat}
#'   untouched to reproduce the classical FWL/OLS coefficient exactly. Also applied to the MW inverse
#'   probability contrast. The additive mean-shift of \code{Z.hat} that was available as \code{"shift"} has been
#'   removed.
#' @param aipw.clip Positive scalar in \code{(0,1)} or \code{"auto"} (the default), used to trim estimated propensity
#'   scores when augmented inverse-probability weighted scores are constructed and when stabilizing
#'   binary-instrument scores (see \code{stabilize.scores}).
#'   Also used, for the continuous representation (a genuinely multivalued instrument, \code{linearZ=TRUE}, or any
#'   binary instrument estimated with fixed effects), to floor the fitted conditional-variance nuisance \eqn{v(X)}
#'   at a relative floor times the (weighted) mean variance of the group. That relative floor is a
#'   numeric \code{aipw.clip} itself, and 0.05 under \code{"auto"}. In both cases a structurally invalid value (a propensity
#'   outside \eqn{[0,1]}, or a variance below 0) is clipped to \code{[aipw.clip, 1-aipw.clip]} (or raised to the
#'   variance floor) and triggers its own warning distinguishing it from an ordinary near-boundary
#'   clip, since a value actually outside the valid range indicates nuisance misspecification for that row
#'   specifically -- rather than stopping outright, which would discard every other row's valid result along with
#'   it. Values merely close to the boundary (already inside the valid range) are clipped with a separate,
#'   less severe warning.
#'   Exception: when \code{doubly.robust=FALSE} and \code{target=="overlap"}, the fitted instrument (a propensity
#'   for a binary instrument, \eqn{E[Z|X]} otherwise) is used only additively in the score and is deliberately left
#'   unclipped, so that the resulting estimate reproduces the classical Frisch-Waugh-Lovell / OLS coefficient exactly
#'   -- see \code{target}. There is no variance floor either: each row's \eqn{(Z-\hat Z)^2} cancels between the
#'   score and its weight, and is only kept at least 1e-8 times its mean so that no score divides by zero. Neither the
#'   \code{priority} sort key nor the \code{miness} check uses the propensity there, so \code{aipw.clip} has no
#'   effect on the \code{"simple"}, \code{"KR"} and \code{"AHS"} results of such calls (\code{"MW"} still clips its
#'   propensity). The variation these tests need is required by \code{minvar}.
#'   With \code{"auto"} the clip is \eqn{0.5/\sqrt{n/2}} for \eqn{n} complete rows, between 1e-3 and 0.2 (about 0.022 at n = 1000): an
#'   estimated propensity closer to 0 or 1 than that is mostly estimation noise at half-sample size, and its inverse
#'   would dominate the inverse probability weighted scores. The relative floor on the variance is 0.05 in that case,
#'   whatever the sample size; a numeric value sets both.
#' @param drop_singletons Logical, default TRUE. If \code{TRUE} and fixed effects are
#'   present, observations belonging to a fixed-effect "singleton" (an FE level with only
#'   one observation -- possibly only after removing other singletons in a different FE
#'   dimension, under multiple FE) are dropped before any nuisance estimation. These
#'   observations are perfectly explained by their own FE dummy and contribute nothing to
#'   any regressor's FE-adjusted coefficient; per Correia (2016) and reghdfe's own default
#'   (\code{keepsingletons = FALSE}), leaving them in without a matching degrees-of-freedom
#'   correction biases cluster-robust standard errors downward. Coefficient point estimates
#'   are unaffected either way -- this only corrects inference. Implemented via fixest's own
#'   \code{fixef.rm = "singletons"} (iterative, multi-way-FE-aware) rather than a hand-rolled
#'   version.
#' @param drop_novar_Z Logical, default TRUE. If \code{TRUE} and fixed effects are present,
#'   observations in fixed-effect cells with no within-cell variation in the instrument
#'   \code{Z} are dropped before any nuisance estimation. Such a cell's residualized
#'   \code{Z} is exactly 0, so -- in the classical Frisch-Waugh-Lovell sense -- it
#'   contributes nothing to identifying the coefficient on \code{Z} or its variance; in the
#'   semiparametric pipeline these cells are additionally the primary source of the
#'   "conditional variance v(X) for continuous-Z rows" clip warnings described under
#'   \code{aipw.clip} (a variance model fit by pooling across FE cells inevitably leaks a
#'   small nonzero fitted deviation into a cell whose true variance is exactly zero). Unlike
#'   \code{drop_singletons}, this is specific to \code{Z} -- an analogous lack of variation
#'   in \code{D} (or \code{Y}) is not dropped, since such a cell still contributes a genuine
#'   zero-covariance data point to the classical estimator (correctly diluting a
#'   heterogeneous effect toward its population average) rather than being uninformative.
#' @param weight Optional character scalar naming a nonnegative weight variable.
#' @param cluster Optional character scalar naming a cluster identifier. Whole clusters are assigned to the sample
#'   halves and inner folds, the nuisance and causal forests subsample clusters (so an out-of-bag prediction uses no
#'   row of the predicted row's own cluster), and inference in forest-based testing is cluster-robust.
#'   CART testing cannot be combined with cluster.
#' @param seed Integer random seed, default 10101; \code{NULL} leaves the random number generator as it is. A vector of
#'   several distinct integers runs the call once for every seed and combines the minimum p-values into
#'   \code{p_agg = min(1, 2 * median(p))}, see \link{ivtest-seeds}.
#' @param file Only with several seeds: optional path of an rds file in which the runs are saved after every seed, so
#'   that an interrupted call resumes, see \link{ivtest-seeds}.
#' @param keep_fits Only with several seeds: logical, also keep the full output of every seed (default \code{FALSE}).
#' @param miness Positive number, default 10. For the local (forest/CART) tests with a binary instrument: the
#'   minimum effective sample size of the inverse probability weights (\eqn{1/e} for \eqn{Z=1}, \eqn{1/(1-e)} for
#'   \eqn{Z=0}) in each instrument arm of every candidate subgroup, \eqn{(\sum w)^2 / \sum_c (\sum_{i\in c} w_i)^2} with
#'   \eqn{c} the clusters. It is the number of equally weighted observations the arm is worth: it equals the row count
#'   when the propensity is flat and is close to 1 when a few rows carry most of the weight. With
#'   \code{doubly.robust=FALSE} and \code{target="overlap"}, whose score never divides by the propensity, every row has
#'   weight 1, so the number counts the rows of the arm, adjusted for clustering. Subgroups without
#'   instrument variation identify nothing and a subgroup whose weight sits on a few rows makes the t-test
#'   unreliable (it over-rejects), so neither is considered. Replaces the former row and cluster counts
#'   \code{minarm} and \code{minarm_clusters}.
#' @param minsize Integer minimum effective sample size or minimum cluster count required
#'   for subset search and testing. Default 50.
#' @param shrink Shrink predicted treatment effects using empirical bayes before sorting. Default 0: No shrinkage. 1: Full shrinkage. The prior mean and variance of the effects, per margin cell and sample half, are weighted by the user weights (not by the target weights). Only the sort order of the search changes: the scores and the held-out test use the unshrunk predictions.
#' @param priority Logical, default \code{TRUE}. If \code{TRUE}, the subgroup search sorts on the priority
#'   \code{pred / (w v(X))} (Neill, 2012, JRSS-B) instead of on the raw prediction, where \code{w} is the weight of the row's
#'   effect in the weighted mean that the search and the test use: the user weight, times \eqn{e(1-e)} under
#'   \code{target = "overlap"} with \code{doubly.robust = TRUE} (\code{w = 1} without weights and with
#'   \code{target = "all"}, in which case the key is \code{pred / v(X)}). \code{v(X)} is the conditional variance
#'   of the centered score. It is analytic for a binary instrument (or instrument margin) with a two-valued \code{Q} and,
#'   under \code{parametric = TRUE}, for a continuous instrument with a two-valued \code{Q}; otherwise it is
#'   \eqn{E[(S-\tau(X))^2|X]}, estimated by a regression forest (covariates
#'   \code{fml.varS}, options \code{Sparameters}). With \code{doubly.robust = FALSE} and \code{target = "overlap"} the
#'   instrument variance cancels from the key, which uses no propensity: for rows with an analytic variance it is
#'   \code{pred / (w m(1-m))}, with \code{w} the user weight and \eqn{m(1-m)} the outcome variance at the fitted
#'   \code{Q.hat} (on the range of \code{Q}). Under \code{doubly.robust = FALSE} the forest, too, targets the variance of
#'   the with-intercept slope that is tested instead of the row-level score. With \eqn{V = Z - \hat Z},
#'   \eqn{\epsilon} the outcome residual net of \eqn{\tau(X) V} and \code{w} the user weight, the key is
#'   \code{pred / (w s(X))}: under \code{target = "overlap"} the forest regresses \eqn{\epsilon^2} with weights
#'   \eqn{w V^2}, so \eqn{s = E[V^2\epsilon^2|X] / E[V^2|X]}; under \code{target = "all"} it regresses
#'   \eqn{(V\epsilon / v)^2}, with \eqn{v = Var(Z|X)}. An analytic \code{v(X)} without a positive value (fitted outcome probabilities outside
#'   (0, 1): \code{Q.hat} in the case just described, otherwise both instrument arms) takes the median of the rest of its
#'   margin cell and sample half (before the user weight). \code{v(X)} is fit on the unshrunk predictions; \code{shrink} then applies
#'   to \code{pred} before dividing. Each outer sample half's own key uses an out-of-bag \code{v(X)} fit on that half only,
#'   and the key used in the other half uses the \code{v(X)} fit on the search half only. Reported cutoffs
#'   (\code{tau_cutoff}, grid \code{tau}) are in units of \code{pred / v}. Fixed effects in the formula are partialled out
#'   linearly before the forest (as for the variance of \code{Z}), so the fitted \code{v} can be non-positive; see
#'   \code{priority.floor}.
#'   Only with covariates and \code{testtype = "forest"}.
#' @param priority.floor Numeric in (0, 1], default 0.01. With \code{priority = TRUE}, the estimated score variance is floored
#'   at this fraction of its median (positive values, within each margin cell and sample half) before dividing, so that
#'   non-positive or tiny fitted variances cannot produce infinite or sign-flipped sort keys. Non-finite values are set to the median.
#'   Forest variances and the weight \code{w} are floored separately; for an analytic \code{v(X)} the floor applies to the
#'   product \code{w v(X)}.
#' @param overlap.check One of \code{"error"} (default), \code{"warn"}, \code{"off"}. Two overlap diagnostics are run (see \code{$overlap} in the result). (1) If the instrument is binary and a single cutoff in one numeric covariate or fixed-effect slope variable classifies it with accuracy of at least \code{overlap.sep} (default 0.99), the design has the sharp-cutoff structure of a (fuzzy) regression discontinuity: there is no overlap in the running variable. With \code{parametric = FALSE} this is an error under \code{"error"} (use \code{"warn"} to run anyway); with \code{parametric = TRUE} it is a warning, since the parametric test is a local-linear jump test. (2) The share of fixed-effect-adjusted variation in the instrument left after the nuisance (\eqn{\rho}) is computed per instrument margin; below \code{overlap.rho[2]} (default 0.05) is a warning and below \code{overlap.rho[1]} (default 0.01) an error for \code{parametric = FALSE} (a warning otherwise).
#' @param overlap.rho Length-2 numeric, the error and warning thresholds for the residual instrument-variation share (see \code{overlap.check}).
#' @param overlap.sep Threshold in (0.5, 1] for the cutoff-classification accuracy that flags a deterministic threshold structure (see \code{overlap.check}).
#' @param minvar Numeric in [0, 1), default 0.05. Information guard of the subgroup search (local tests only): a candidate subgroup is eligible only if, within it, the mean squared instrument residual \code{(Z - Z.hat)^2} is at least \code{minvar} times its pooled mean and the mean squared residual of the tested variable \code{(Q - Q.hat)^2} (\code{Q} is the treatment indicator or, for \code{"KR"}, the joint outcome-treatment indicator; not applied to \code{"MW"}) is at least \code{minvar} times its mean in the margin cell and sample half. It rules out leaves in which the covariates all but determine the instrument or the treatment (for example a cell-level covariate identifying a cell-level instrument), where dividing by a near-zero conditional variance turns numerical noise into an arbitrarily large t-statistic. The \code{Q} part applies to the half in which the cutoff or leaf is searched only: the outcomes of the held-out rows never restrict that choice. \code{0} switches the guard off.
#' @param pvalue Character, \code{"t"} (default) or \code{"normal"}. How raw p-values are computed from the t-statistics: Student t with the test's own degrees of freedom (the cluster/rank-based \code{df} reported in the results; rows without a finite df fall back to the normal), or the standard normal.
#' @param priority.var Character, \code{"model"} (default) or \code{"scores"}. With \code{priority = TRUE}, how the score
#'   variance \code{v(X)} is obtained. \code{"scores"} always uses the regression forest
#'   described under \code{priority} (on the squared centered scores, or its \code{doubly.robust = FALSE} form); it is
#'   an error with fixed effects. \code{"model"} instead computes \code{v(X)} in closed form, without a forest, for
#'   rows with a binary instrument and an outcome \code{Q} that takes exactly two values within the margin cell (the
#'   binarized-treatment cells of \code{"simple"} and \code{"AHS"}, and \code{"KR"}): from \code{Z.hat}, \code{Q.hat}
#'   and the predicted effect, \eqn{v = \sigma_1^2/e + \sigma_0^2/(1-e)} with arm variances \eqn{\sigma_z^2 = D^2 p_z(1-p_z)}
#'   (with \code{doubly.robust = FALSE} and \code{target = "overlap"} the key needs only the outcome variance, from
#'   \code{Q.hat}; see \code{priority}). This avoids the heavy-tailed target of the forest and, with
#'   fixed effects, the full-sample fixed-effect means of the squared scores. What the other rows get depends on
#'   \code{parametric}. With \code{parametric = FALSE}, and always for \code{"MW"}, they keep the forest. With
#'   \code{parametric = TRUE} no forest is fitted: for a continuous instrument and a two-valued \code{Q} (e.g.
#'   \code{linearZ} with a binary treatment) \code{v(X)} is the outcome variance \eqn{m(1-m)}, with \eqn{m} the
#'   fitted \code{Q.hat} (rescaled and clipped if needed), divided by the fitted instrument variance; under
#'   \code{doubly.robust = FALSE} with \code{target = "overlap"} the instrument variance cancels against the weight
#'   and the key is \code{pred / (w m(1-m))}. This is exact only for a small effect. In all other cases (\code{Q} with
#'   more than two values, e.g. \code{linearD} or the summed cells of \code{seqtest()}) priority is switched off, with a
#'   message: those cells, and every cell pooled with them, are ranked on \code{pred} alone. Ignored if
#'   \code{priority = FALSE}.
#' @param Zcut,Dcut,Ycut How the instrument, the treatment and (for \code{"KR"}) the outcome are discretized
#'   before stacking. Each is \code{NULL} (default: \code{"equisized:4"}), \code{"none"} (use the variable as it
#'   is; refused above 100 distinct values), \code{"equisized:K"} (K >= 2 equal-count quantile bins) or
#'   \code{"equidistant:K"} (K equal-width bins), or a strictly increasing numeric vector of cut points giving
#'   left-open, right-closed bins, so \code{Dcut = 0} codes D as 0 | above 0 and \code{c(0, 1)} as 0 | 1 | above 1.
#'   A count is a no-op for a variable with at most K distinct values (the values stay as they are); cut points always
#'   recode to 0, 1, .... A count can give another number of bins than K, with a warning that lists them: when one value
#'   is so common that quantiles coincide, \code{"equisized:K"} adds a cut just below every value holding at least 1/K
#'   of the (weighted) sample, so that it gets a bin apart from the values below it (e.g. with 94 percent zeros and the
#'   rest positive, the bins are 0 and above 0); empty bins are dropped and the codes renumbered. A bin may be small.
#'   Only \code{"equisized:K"} uses the weights. The bins and their intervals are returned in
#'   \code{$binning}. Binning a treatment or instrument changes what the assumptions refer to (they are then stated for
#'   the binned variable). Conditions that need a binary treatment (\code{"AHS"}) or restrict a multivalued one still
#'   check the variable before binning, so cutting a three-valued D to two values does not make \code{"AHS"} run:
#'   binarize D outside \code{ivtest()} for that. With \code{block}, D and Y may not need binning
#'   (\code{"none"} or a count at least as large as the number of distinct values).
#'   With \code{"equisized:K"} or \code{"equidistant:K"} the cut points are computed from the full sample, that is
#'   from both sample halves, although everything else up to the final test is estimated within a half. They use only
#'   the variable's own distribution, so the effect on size should be negligible; give cut points to avoid it.
#' @param Dcut.slack Optional, for \code{condition = "KR"} only: makes the KR test robust to coarsening of the treatment.
#'   Binning D into the bins of \code{Dcut} adds to the tested assumptions that the instrument moves no unit within a
#'   bin (such moves change Y without changing the binned treatment, a violation of exclusion for it). With
#'   \code{Dcut.slack} every KR inequality in bin b is relaxed by an upper bound on the mass of units the instrument
#'   moves within b: the sum of the first stages \eqn{P(D \ge d | z') - P(D \ge d | z)} over the interior thresholds
#'   d of b in a finer reference partition of D. This is implemented by adding the number of such thresholds at or
#'   below D to each row's pseudo-outcome, so localization and inference are unchanged and the bound holds
#'   conditional on the covariates. A rejection then rejects instrument validity for the reference-binned treatment,
#'   whatever the instrument does within the bins of \code{Dcut}. A single whole number L gives L bins of the same type
#'   as \code{Dcut} (which must then be a count); otherwise any spec of \code{Dcut}'s form (\code{"none"} for D as it
#'   is, \code{"equisized:L"}, \code{"equidistant:L"}, or cut points). The reference partition is the common refinement
#'   of these bins and those of \code{Dcut}, so it may have a few more than L values. Meant for a discrete treatment of
#'   modest support: the slack grows with the number of reference values per bin, and so does the loss of power.
#'   The fine first stages that make up the slack are those of \code{condition = "simple"} with \code{Dcut} set to the
#'   reference bins. The reference intervals and the lowest and highest reference code per bin are returned in
#'   \code{$binning$Dslack}. Not with \code{block}; not supported by \code{seqtest()}. \code{\link{bintest}} tests whether the instrument moves D within the bins at all.
#' @param .Dref Internal: the reference codes of \code{Dcut.slack}, passed on by the call for several instruments.
#' @param Zlevel Optional character vector naming columns whose combinations are the cells at which the instrument is
#'   set (for example \code{c("state", "cohort")}). The forest model of the instrument, and of its conditional variance
#'   where one is fitted, is then estimated on one row per cell (and margin, block and sample half): the target (the
#'   instrument after fixed effects) and every covariate enter as cell means weighted by \code{weight}, and the forest
#'   weights each cell by its total weight, so that for covariates constant within cells the weighted least-squares
#'   problem is that of the rows. Minimum node sizes (\code{min.node.size} in \code{Zparameters}) then count cells,
#'   not rows; \code{Zparameters = list(tune.parameters = "min.node.size")} lets \code{grf} tune it. Fixed effects are
#'   still removed row by row; covariates that vary within cells enter as cell means, with a message. The instrument
#'   must be constant within every cell, and every cell must lie within one cluster, so \code{cluster} is required when
#'   cells have several rows (it is never set automatically). All other models (outcome, treatment, score variance,
#'   causal forests), the scores, tests and overlap diagnostics use the rows. Under \code{parametric = TRUE} only a
#'   forest variance model is affected. \code{$overlap$level} describes the cell table: number of cells, effective
#'   number given unequal weights, rows per cell and the share of each variable's variation that is within cells.
#' @param FE.method Currently without effect on any supported call: fixed effects require \code{parametric = TRUE} with
#'   \code{doubly.robust = FALSE} and \code{target = "overlap"}, which fit none of the models it governs. With fixed effects, how the forest models of the instrument, its conditional variance, \code{Q}
#'   and the outcome residual combine the covariates with the fixed effects. \code{"demean"} (default): the target
#'   and the covariates are residualized on the fixed effects and a forest is fitted to the residuals. This is exact
#'   only if the target is linear in the covariates (or the fixed effects do not move their distribution), since a
#'   nonlinear function of the covariates is not a function of the residualized covariates. \code{"iterate"}: a model
#'   \eqn{m(X)} plus additive effects, where the forest takes the covariates as they are: the effects are fitted to
#'   the target, then \code{FE.rounds} times the forest to the target minus the effects and the effects again to the
#'   target minus the forest prediction. Covariates that the fixed effects absorb, and terms built from fixed-effect
#'   variables only, are left out, as under \code{"demean"}. The conditional variance of a binary instrument is not
#'   additive even if its mean is, so that model remains an approximation. The score-variance model behind
#'   \code{priority}, the causal forests and the search are unaffected. Needs fixed effects, covariates and a forest
#'   nuisance (under \code{parametric = TRUE} only a forest variance model is affected); otherwise there is a warning.
#'   Each affected model fits \code{FE.rounds} forests instead of one. \code{$fe.iteration} gives, for each of
#'   them, the number of rounds and the change in the fitted values in the last round (root weighted mean square,
#'   relative to the standard deviation of the residual; part of it is the forest's own randomness).
#' @param FE.rounds Number of rounds under \code{FE.method = "iterate"}, default 5.
#' @param Zcontrol Logical, default TRUE; used only with several instruments (\code{D ~ Z1 + Z2}). Each instrument
#'   is then tested as a separate block of one stacked problem (the block label is the instrument name) with the
#'   other instruments as additional covariates (in \code{fml}, \code{fml.Z}, \code{fml.Q}, \code{fml.C},
#'   \code{fml.varZ}, \code{fml.varS} when given), so the assumptions are stated for each instrument given the others.
#'   \code{Zcontrol = FALSE} tests each instrument without the others. \code{pool = "instrument"} (alias of
#'   \code{"block"}) pools over the instruments and \code{select = "instrument"} selects among them; by default
#'   each instrument is tested on its own and all tests are corrected as one family. The null is that every
#'   instrument is valid given its controls, so a rejection of a pooled test says that at least one fails, and
#'   conditioning on an instrument that is itself invalid can distort the test of another. Instruments may have
#'   different numbers of levels (\code{Zcut} may be a named list with one spec per instrument).
#'
#'   What is tested with several instruments is \emph{vector monotonicity}, conditional on the covariates: each
#'   instrument, in its coded order, weakly raises D for everyone at every value of the other instruments and of X.
#'   Code every instrument in the positive direction first. This is neither partial monotonicity (where the
#'   direction of one instrument may depend on the others) nor Imbens-Angrist monotonicity (one ordering of all
#'   instrument vectors). List only instruments with variation of their own: do not add interactions or other
#'   functions of instruments, which leave some cells untested; an instrument that is constant within every
#'   combination of the others is an error. \code{Zcontrol = FALSE} compares the values of each instrument without
#'   holding the others fixed, which the assumptions imply only if the instruments are independent given X, so
#'   with dependent instruments it can reject a valid design. Margins are pooled by default, so a violation
#'   confined to few margins can be averaged away; \code{pool = "none"} tests them separately.
#'
#'   Each instrument is coded
#'   0, 1, ... and has its own margins \code{zmargin}; if any instrument has more than two levels, a two-valued one
#'   shows up with \code{zmargin = 1}. Pooling over \code{"instrument"} without \code{"zmargin"} pools the
#'   instruments within each margin number. A constant \code{fml.C = ~1} (no search, the global estimates) gets no
#'   controls added and stays constant. Several instruments need one of \code{"simple"}, \code{"KR"} or \code{"MW"}
#'   per call (Y only for \code{"KR"} and \code{"MW"}) and no \code{block}; \code{linearZ} and \code{linearD} work as
#'   usual with \code{"simple"} (a two-valued instrument is coded 0/1, others keep their scale). Fixed effects are
#'   interacted with the instrument block, so singletons, cells without instrument variation and the absorbed rank are
#'   determined block by block (varying slopes are not supported). D and Y are binned once before stacking, on all
#'   rows, so quantile cut points can differ slightly from those of a one-instrument call that drops rows. The result
#'   gains \code{$instruments} (instruments, \code{control} and the binning of each) and, for the global
#'   \code{"simple"} test, \code{$joint}.
#' @param .z_by_block Internal; set by \code{ivtest()} when it stacks several instruments. Do not use.
#' @param gridtypeY,gridtypeD,gridtypeZ,Ysubsets,Dsubsets,Zsubsets Deprecated; use \code{Ycut}, \code{Dcut},
#'   \code{Zcut}. \code{Dsubsets = K} with \code{gridtypeD = g} is \code{Dcut = "g:K"}. Passing one of them gives a
#'   warning (once per session), and passing it together with the new argument is an error.
#' @param Y.res Logical, default \code{FALSE}; if \code{TRUE}, outcomes are residualized from X before tests that use
#'   outcome on the right hand side \code{MW,AHS}.
#' @param testtype Character string selecting the subset-search routine. Must be
#'   \code{"forest"} or \code{"CART"}. Default: Forest.
#' @param fe_rank_adj Logical; if \code{TRUE} (default), degrees of freedom of the
#'   cluster-robust test statistics are reduced for the nuisances fitted on the rows tested: the fixed effects
#'   and, under \code{parametric = TRUE}, the parametric nuisance covariates. These are fitted once on all rows
#'   of a margin cell, so with rank \eqn{K} and \eqn{n} rows in the cell, every row costs \eqn{K/n}. A test of
#'   the whole cell is charged \eqn{K}, and a subgroup \eqn{K/n} times its rows, in the subgroup search as well
#'   as in the reported statistics (column \code{dof_rank}). Fixed effects nested in the clusters are not charged.
#' @param fe_rank_conservative Deprecated and ignored: the subgroup search and the reported statistics charge the
#'   same degrees of freedom (see \code{fe_rank_adj}).
#' @param gridpoints Optional integer controlling the number of candidate cutoffs searched
#'   by the forest-based test. If \code{NULL}, all eligible cutoffs are considered.
#' @param min_n Integer minimum number of treated and untreated instrument observations
#'   required within each sample half and margin cell considered for residual variation.
#' @param pool Character vector controlling which dimensions are pooled when finding testing subsets
#'   testing subsets. Allowed values are \code{"zmargin"}, \code{"dval"},
#'   \code{"yval"}, \code{"condition"}, \code{"equation"},
#'   \code{"all"}, and \code{"none"}. The default is \code{c("zmargin", "dval", "yval", "equation")}
#'   (margins that do not exist for the requested conditions are ignored), minus anything the user specifies in \code{select}. Without a search (no covariates in \code{fml} or \code{fml.C}, e.g. \code{fml.C = ~1}, and neither \code{"MW"} nor \code{"AHS"}) the default is \code{"none"}: every margin cell is tested on its own, with a multiple-testing correction. A margin cannot appear in both \code{pool} and \code{select}. Relevant margins that appear in neither are all tested, and tests are corrected for multiple hypothesis testing.
#' @param select Character vector controlling which dimensions are selected over when finding testing subsets
#'   testing subsets. Allowed values are \code{"zmargin"}, \code{"dval"},
#'   \code{"yval"}, \code{"condition"}, \code{"equation"},
#'   \code{"block"} (seqtest), \code{"all"} and \code{"none"}. The default is no selection: \code{condition} and \code{block} appear in neither \code{pool} nor \code{select}, so each condition and block is tested on its own and the tests are corrected as one family (Holm). A margin cannot appear in both \code{pool} and \code{select}. Relevant margins that appear in neither are all tested, and tests are corrected for multiple testing.
#' @param local Removed; supplying it is an error. Whether the sample is split and the subgroup search is run is now
#'   inferred. The search (causal forest plus \code{forest_test}/CART) runs whenever the forest covariates (the X part of
#'   \code{fml}, or \code{fml.C}) are non-empty or \code{condition} includes \code{"MW"} or \code{"AHS"}, which use \code{Y}
#'   as a feature. Without covariates (only \code{"simple"}/\code{"KR"}) there is no heterogeneity to search over:
#'   \itemize{
#'   \item If \code{select} selects over margin cells (the default whenever zmargin, dval, yval or condition margins
#'   exist), the sample is still split, cells are selected on one half and reported on the other (the causal forest
#'   then uses a constant feature, so \code{shrink}, \code{priority} and \code{testtype = "CART"} have no role).
#'   \item Otherwise (e.g. \code{select = "none"}) there is no model selection and hence no sample split: the
#'   estimates are computed globally within each margin cell, using the same centering / re-centering as the local
#'   test-side moment. These are stored in \code{$results} (with \code{train = FALSE}) and feed \code{$minp};
#'   \code{$global}, \code{$grid}, \code{$Xmeans}, \code{$shares} are \code{NULL}. Nuisances use out-of-bag predictions
#'   (or \code{inner.folds}); \code{crossfit} has no effect, and \code{ivtestplot()} is unavailable.
#'   }
#' @param kr_sums Internal, used by \code{\link{seqtest}} for \code{"FSDY"}/\code{"FSSY"}. A data frame with columns
#'   \code{label}, \code{w_hi} and \code{w_lo}; only for \code{condition = "KR"} with a binary treatment and no \code{block}.
#'   Replaces the KR sets A by one cell per row, with \code{yval = label} and pseudo-outcome
#'   \eqn{Q = 1\{D = d_{max}, W = w_{hi}\} - 1\{D = d_{min}, W = w_{lo}\}}, the sum of two KR cells' pseudo-outcomes
#'   (\code{W} is the binned outcome code; use a code not in the data for an empty cell).
#' @param stack Logical, default \code{TRUE}. If \code{TRUE} the margin index (condition, dval, yval, equation) is
#'   crossed with the data and everything is estimated on the stacked data. If \code{FALSE}, the tests are run
#'   sequentially, one block of the margin index at a time (still stacked across \code{zmargin}), and all train and
#'   test estimates are appended. Afterwards the selection rule given by \code{select} and \code{screen} is applied
#'   jointly over all blocks on the training side, and test-sample rows that were not selected are removed, so that
#'   only pre-selected estimates are reported. This uses much less memory with many margins. With
#'   \code{stack = FALSE}, \code{pool} may only contain \code{"zmargin"} (the default, and
#'   \code{"all"}, resolve to this), \code{"zmargin"} cannot be in both \code{pool} and \code{select}, and
#'   \code{testtype = "CART"} still requires \code{pool = "none"}. Works when there is no subgroup search. Results are not numerically identical to \code{stack = TRUE}
#'   because the random number stream differs.
#' @param memcheck Logical, default \code{TRUE}. Before crossing the margin index with the data, the number of rows
#'   and the memory of the crossed data are estimated (rows times columns times 8 bytes, times 3 for working copies).
#'   If the estimate exceeds 80\% of the free physical memory, \code{ivtest()} stops with an error suggesting
#'   \code{stack = FALSE} or fewer margins. Set \code{memcheck = FALSE} to skip the check. The check is silently
#'   skipped if free memory cannot be determined.
#' @param block Optional name of a column in \code{data} indexing independent testing problems that have been stacked
#'   in one dataset (used by \code{\link{seqtest}} for the \code{"KRDY2"} and \code{"MWDY2"} conditions). Only for
#'   \code{condition = "KR"} or \code{"MW"} (for \code{"MW"}, outcomes are residualized and the nuisances fitted
#'   within each block, and Y is not binned). \code{block} becomes a margin like \code{dval} and \code{yval}: the supports of D and
#'   the outcome, the sets A, the one-sided noncompliance screen and the \code{Q} construction are determined within
#'   each block, and every cell only uses its own block's rows. \code{pool = "block"} and \code{select = "block"}
#'   then pool or select across blocks (valid because each cell is a weakly positive implication of the joint null).
#'   Requires \code{cluster} (a unit identifier shared by a unit's rows in all blocks, so that sample splitting
#'   keeps them together and standard errors of pooled moments account for the duplication), hence
#'   \code{testtype = "forest"}. D and Y must not need binning (at most \code{Dsubsets}/\code{Ysubsets} distinct
#'   values in the stacked data) and two-valued treatments should be coded 0/1 in every block. If the blocks are
#'   row-aligned copies of each other (same Z, X, sample, cluster and weight in the same row order), \code{Z.hat}
#'   and the variance nuisance are fitted once, on the first block, and copied to the other blocks; otherwise
#'   they are fitted on the stacked data (with a message).
#' @param progress Logical, default \code{interactive()}. Show text progress bars for the time-consuming steps. With
#'   \code{stack = TRUE} there is one bar per step (titled like the entries of \code{$time}): the nuisance fits and the
#'   causal forests, each running over margin cells and sample halves (the Z step only with a multivalued instrument).
#'   With \code{stack = FALSE} a single bar runs over the margin blocks, covering all steps of each block.
#' @param screen Screening rule for deciding what determines a "promising" leaf or cell to carry forward to testing. May be "minimum","negative","nonpositive","stepdown","fg_relevant","none","power". Defaults to \code{"power"} (\code{"stepdown"} with \code{testtype = "CART"} or \code{stack = FALSE}, where \code{"power"} is not available), described below. \code{"stepdown"} is the Holm stepdown screen on the training t-statistics. \code{"power"} (forest search with \code{stack = TRUE} only) keeps, within each group of cells that differ only in the margins in \code{select}, the top-j cells by training t-statistic that maximize the predicted probability that at least one is rejected by a Holm test on the held-out half. The held-out statistics are predicted from the training t-statistics with variance inflated by \code{1 + phi} (\code{options(ivtest.power_phi = 1)}, \code{0} is a pure plug-in) and the training-side correlation between the cells; no prior is used. The rule only affects which cells are carried forward, not the validity of the held-out test. The final Holm runs over all selected cells of all groups; the rule assumes every group selects as many cells as the one being screened, i.e. the Holm level alpha/(G*j) with G the number of groups, an approximation.
#' @param cp,maxrankcp,alpha,prune Tuning parameters for the CART-based search
#'   routine. See Details.
#' @param Zparameters,Yparameters,Qparameters,Cparameters,Sparameters,Gparameters,Rparameters Named lists of
#'   additional arguments passed to the underlying estimation routines for different
#'   nuisance or target models. See regression_forest, causal_forest, feols and rpart for for details.
#'   Unless \code{num.trees} is supplied, the nuisance forests (\code{Zparameters}, \code{Yparameters},
#'   \code{Qparameters}, \code{Sparameters}) use 500 trees and the causal/outcome forests (\code{Cparameters}) use 2000.
#'   If \code{Sparameters} is empty, the score-variance forest of \code{priority} uses \code{Cparameters} (so it must then
#'   only contain arguments \code{regression_forest} accepts). \code{Gparameters} is for the regression forest of the learned
#'   sets (\code{sets = "learned"}, 2000 trees by default); it does not fall back to \code{Cparameters}.
#' @param grfparameters Named list of arguments for every \pkg{grf} forest, e.g. \code{list(num.threads = 16)}. An
#'   argument set in a forest's own list (\code{Zparameters}, \code{Yparameters}, \code{Qparameters}, \code{Cparameters},
#'   \code{Sparameters}, \code{Gparameters}) takes precedence, argument by argument, and \code{num.trees} here replaces both defaults.
#'   It is not passed to \pkg{fixest} or \pkg{rpart}, so it has no effect on parametric nuisance models or the CART
#'   search. It reaches regression and causal forests alike, so arguments only one of them accepts belong in the
#'   forest's own list. \code{num.threads} applies to both fitting and predicting; without it \pkg{grf} uses every
#'   core.
#' @param sets Character, \code{"all"} (the default), \code{"minimal"}, \code{"singletons"} or \code{"learned"}. Only for \code{condition = "KR"}: which sets A of outcome values enter the Kwon-Roth conditions. \code{"learned"} uses one set per treatment value, learned from the data on the training half, so the outcome is not discretized (\code{Ycut}, \code{Ysubsets} and \code{gridtypeY} are not used) and the number of conditions is J (plus J-1 first-stage conditions with \code{include.firststage = TRUE}, not the default here), independent of the number of outcome values. The set at treatment value m is the set of (Y, X) where a regression forest estimates the instrument-induced change in the mass at (D = m, Y) to be positive (above \code{set_cutoff}); it is estimated within each sample half, used out of bag on the training half and applied to the other half for the held-out test. Any such set gives a valid condition, so the quality of the estimate only affects power. Not available with \code{testtype = "CART"}. \code{"all"} uses every proper subset of the outcome values at every treatment value. \code{"minimal"} uses the smallest family that is still sharp: each outcome value as a singleton set at the lowest treatment value, the complement of each at the highest, and all proper subsets at the interior values (where they are needed for sharpness). \code{"singletons"} uses only the cellwise conditions: as \code{"minimal"} at the lowest and highest value and each singleton and its complement at interior values (both bounds for each outcome value; duplicate sets are dropped, so for at most three outcome values this equals \code{"minimal"}). It has the fewest conditions, but is sharp only for a binary treatment or for at most three outcome values; with a multivalued treatment and four or more outcome values it omits 2^L-2-2L interior sets per value, which are neither a singleton nor the complement of one. \code{"all"} is not minimal: at the lowest and highest treatment value its extra sets (unions of outcome values, 2^L-2-L per end value) are implied by the singleton conditions, since the conditions are additive over outcome values there, so they add nothing in the population and \code{"all"} is \code{"minimal"} plus these redundant conditions. They are kept as a deliberate superset, not as a recommendation: they can raise power when a violation is spread over several values and lower it when it is concentrated (more conditions to correct for); no simulation has compared them. At interior values there are no redundant sets under any option, as a set and its complement are different conditions. \code{"minimal"} or \code{"singletons"} also run where \code{"all"} needs too much memory. With \code{include.firststage = TRUE} the first stages are tested under all three values.
#' @param set_cutoff Nonnegative number, default 0. With \code{sets = "learned"}: the learned set at each treatment value contains the (Y, X) where the estimated instrument-induced mass change exceeds this cutoff. \code{mw_cutoff} is a deprecated name.
#' @param set_quantiles Numeric vector in [0, 1), default \code{NULL}. With \code{sets = "learned"}: scale-free alternative to \code{set_cutoff} (give one of the two). A level q cuts the learned sets at the q-quantile of the positive estimated mass changes (and, on the outflow side, of the absolute value of the negative ones), separately by treatment value, instrument margin and sample half; the held-out half uses the cutoff of the other half. With a positive level or cutoff, interior treatment values get a second condition for the outflow side. Several levels make the level a margin \code{"cutoff"} that is selected over on the training half. Not with \code{stack = FALSE}.
#' @param mw_cutoff,mw_sets Deprecated. They belonged to the multivalued-treatment version of \code{condition = "MW"}, which is replaced by \code{condition = "KR"} with \code{sets = "learned"}; \code{mw_cutoff} is the old name of \code{set_cutoff}, and \code{mw_sets} is an error if set.
#' @param joint Deprecated; use \code{sets}. \code{joint = TRUE} is \code{sets = "all"} and \code{joint = FALSE} is \code{sets = "singletons"}. Passing it gives a warning, and passing it together with \code{sets} is an error.
#'
#' @param include.firststage Logical, default TRUE, except FALSE with \code{sets = "learned"} (the learned set at each treatment value minimizes the condition over all sets, so the first stages are implied in the population, and in the simulations leaving them out lost no power). Only for \code{condition = "KR"}: whether the KR conditions include the first-stage condition at every treatment threshold, that is, the set A holding all outcome values, at every treatment value but the highest (the full set at value m gives the first stage at the next threshold). Each threshold then enters exactly once, whatever \code{joint} and the number of treatment values. The first and last of these are implied by the other KR conditions, the interior ones (four or more treatment values) are not: with FALSE, KR holds no first-stage condition and is not sharp with four or more treatment values unless they are tested through \code{"simple"}. Combining \code{"simple"} and \code{"KR"} with TRUE tests the first stages twice and gives a warning. These rows get no \code{Dcut.slack} term, since a first stage of the binned treatment needs none.
#'
#' @details
#' The rough steps of the ivtest algorithm is as follows
#'
#' \enumerate{
#'   \item Data is restricted to complete cases of the variables used, and the sample is split into two halves (optionally respecting clusters).
#'   \item Continuous or multivalued instruments, treatments and outcomes discretized into bins.
#'   \item The data is stacked across instrument margins, treatment margins, outcomes,
#'   equations, and test conditions. The outcome variable Q is defined, depending on condition and margins.
#'   \item Nuisance functions for as \code{Z.hat}, and the outcome \code{Q.hat} are estimated
#'   \item Separate causal forests of the outcome \code{Q}, on
#'   the instrument \code{Z} using features \code{X} (and optionally \code{Y} for MW and AHS conditions; for MW, \code{Y} and \code{X} enter jointly as forest features, see below),
#'   treatment effects are predicted in and out of sample and scores constructed
#'   \item Each sample part (optionally within margins, depending on the options in \code{pool}) is sorted
#'   according to treatment effects, and the mean of scores is estimated numerically for all possible cutoffs
#'   in predicted treatment effects. Select the cutoff with the smallest t-statistic on the mean of scores
#'   Alternatively, subset selection can be done using a CART algorithm.
#'   \item Depending on the choices in \code{select}, promising subsets (using selection rules in \code{screen}) are evaluated  in the opposite sample half. If performing multiple tests,
#'   depending on the option \code{pool} and \code{select}, p-values are adjusted for multiple testing.
#' }
#'
#' \code{ivtest} supports weights, clustering, and fixed effects and allow for multivalued treatments and instruments
#' by binarizing instruments and treatments into quantile or equisized bins or treating them continuously. The command also tests for
#' one-sided monotonicity (within margins of the treatment and instrument) and if found, warns the user
#' and skips testing any trivially satisfied conditions.
#'
#' Consider a multivalued instrument with K values, a multivalued treatment with J values, a multivalued outcome with L values. \code{ivtest} can test the following families of conditions:
#' \enumerate{
#'  \item \code{condition="simple"} tests the sharp condition of a nonnegative first stage everywhere, which tests monotonicity,
#'   but not exclusion in addition to instrument exogeneity. There are a total of (J-1)(K-1) such conditions.
#'  \item \code{condition="KR"} tests the sharp Kwon-Roth (2026) / Sun (2023) conditions for instrument validity,
#'  which require exclusion and monotonicity in addition to instrument exogeneity. With sets="all" there are in total (K-1)J(2^L-2)
#'   such conditions (all proper subsets of the outcome support at every treatment value). With sets="minimal" there are (K-1)(2L + (J-2)(2^L-2)): L singleton sets at the lowest value, the L complements of singletons at the highest, and all 2^L-2 proper subsets at each interior value, which Kwon and Roth show are needed for sharpness. With sets="singletons" there are (K-1)(2L + (J-2)min(2L, 2^L-2)): as "minimal" at the ends and each singleton and its complement at interior values (both bounds for each outcome value), with duplicates dropped (for L=2 the complement of a singleton is a singleton, so there are 2 interior sets, not 4; for L<=3 the interior sets are the same as under "minimal"), not sharp for J>2 and L>=4. The counts exclude the first-stage conditions: with \code{include.firststage = TRUE} (the default) the full outcome set is added at every treatment value but the highest, under all values of \code{sets}, so that each of the J-1 first stages is one of the KR conditions (see \code{include.firststage}).
#'   With a binary treatment and instrument, these conditions collapse to the conditions from Balke and Pearl (1997). Outcome variable Y must be specified.
#'   \item \code{condition="AHS"} tests the non-sharp condition from Andresen-Huber-Sloczynski of a nonnegative
#'   first stage conditional on Y, which require monotonicity and exclusion in addition to instrument exogeneity.
#'   This is only allowed for a binary treatment (D with at most 2 support points in the data); an error is
#'   thrown otherwise. There are a total of (K-1) such conditions.
#'   \item \code{condition = "MW"} tests the sharp conditions from Mourifie and Wan (2017), which test monotonicity
#'   and exclusion conditional on instrument validity. A multivalued instrument is handled by stacking adjacent
#'   contrasts (see \code{zmargin}), each of which is a binary-instrument MW problem. With a multivalued treatment, MW tests only the two endpoint inequalities, the Mourifie-Wan inequality for \eqn{D} = its highest value and for \eqn{D} = its lowest value (the other values are not pooled into the event, since that would mix potential outcomes), and warns: the test is valid but not sharp, because it ignores the restrictions at interior treatment values; use \code{condition = "KR"} (with \code{sets = "learned"}) for the sharp test. If \code{D} is binned, the endpoints are those of the binned treatment. With a binary instrument, \code{parametric = TRUE} and \code{target = "overlap"}, the score is
#'   computed as the pseudo-outcome times \eqn{Z - e}, which never divides by the propensity \eqn{e}: \eqn{e} is not
#'   clipped, may fall outside [0,1], and \code{fml} may include fixed effects. This is singly robust: it requires a
#'   correct model of \eqn{E[Z|X]}. In all other cases the score is inverse probability weighted and \code{fml} may not
#'   include fixed effects. \code{linearZ}/\code{linearD} are disallowed because
#'   the MW moment conditions are always indicator-based, never slope-based. \code{"KR"} localizes in the outcome through
#'   margin cells (the sets A) and in \code{X} through the subgroup search, and \code{"simple"} has no outcome (it localizes
#'   in \code{X} only). Unlike these, \code{"MW"} and \code{"AHS"} have no outcome cells: \code{Y} (if any) and \code{X} are both
#'   features of the forest, so the search itself localizes jointly in \code{(Y, X)}. MW and AHS therefore always run the search, also
#'   without covariates in \code{fml} (the search then localizes in \code{Y} only).
#' }
#'
#' \code{parametric} and \code{doubly.robust} are orthogonal arguments (see their own entries above),
#' but not every combination is equally well-justified statistically:
#' \enumerate{
#'   \item \code{parametric=FALSE}, \code{doubly.robust=TRUE} (the default for both): the best-justified
#'   pairing for flexible nuisances. Cross-fit forests converge slower than \eqn{\sqrt{n}} and can be
#'   locally misspecified; a Neyman-orthogonal (doubly-robust) score is what keeps that first-order
#'   nuisance-estimation error out of the final estimate, letting it enter only at second order instead
#'   of biasing the result. Recommended unless there is a specific reason to deviate.
#'   \item \code{parametric=TRUE}, \code{doubly.robust=FALSE}: sensible when the nuisance functional form
#'   is genuinely trusted to be (close to) linear. A correctly-specified linear model does not have the
#'   slow-convergence problem doubly-robust scoring exists to protect against, so the AIPW correction adds
#'   little while a doubly-robust score built on in-sample, non-cross-fit nuisances loses the finite-sample
#'   protection cross-fitting would otherwise provide.
#'   \item \code{parametric=FALSE}, \code{doubly.robust=FALSE}: still consistent (the FWL score only
#'   requires \code{Z.hat} to be correctly specified, for any \code{Q.hat} -- see \code{doubly.robust}),
#'   but gives up both the orthogonality protection and the efficiency gain from using the causal forest's
#'   predicted CATE as a control variate, for no compensating benefit. Rarely worth choosing deliberately.
#'   \item \code{parametric=TRUE}, \code{doubly.robust=TRUE}: the most fragile combination. Nuisances are
#'   fit in-sample without cross-fitting, so the doubly-robust correction loses much of its usual
#'   theoretical justification (no sample-splitting protects against the same-sample fit's own overfitting),
#'   while keeping the fragility risk of an unconstrained parametric propensity (e.g. a linear-probability-
#'   model prediction outside \eqn{[0,1]}). This combination is not disallowed -- the concrete failure mode
#'   is caught by the validity checks described under \code{aipw.clip} (a hard stop on structurally invalid
#'   nuisance values, or a clip-and-warn near the boundary) -- but it is the pairing to reach for last, and
#'   only when the linear nuisance model is trusted to be well-specified with propensities safely bounded
#'   away from 0 and 1.
#' }
#' With fixed effects in \code{fml}, only the second combination is supported, with \code{target="overlap"}.
#'
#'
#' @return
#' With several seeds, an object of class \code{"ivtest_seeds"}, see \link{ivtest-seeds}. Otherwise a named list:
#'
#' \describe{
#'   \item{\code{results}}{A Matrix of train and test results by sample and margin cell.}
#'   \item{\code{margins}}{A Matrix of margins of condition, zmargin, dval, yval, equation that characterizes the cells used for testing.}
#'   \item{\code{version}}{The ivtest code that produced the result, see \code{\link{ivtest_version}}.}
#'   \item{\code{binning}}{For each binned variable (\code{Z}, \code{D}, and \code{Y} for \code{"KR"}), a list with the
#'     spec used and the intervals that the codes 0, 1, ... stand for: those of the cut points, or, for a count that
#'     recoded the variable, the observed range of each bin (with several outcomes, a list with one entry per outcome).}
#'   \item{\code{global}}{Global mean test statistics over the same stratification.}
#'   \item{\code{joint}}{Only with several instruments, \code{condition = "simple"}, no search (no covariates in
#'     \code{fml.C} and nothing selected over), binary or linear D and Z and instruments not pooled; otherwise absent.
#'     The joint first stage: a two-sided Wald test that all instruments' coefficients are zero, as a list with
#'     \code{coef}, \code{vcov} (cluster-robust), \code{F}, \code{df1} (number of instruments), \code{df2},
#'     \code{p}, \code{N}, \code{G} and \code{control}. With \code{Zcontrol = TRUE} the coefficients are those of
#'     \code{results} (each instrument's, with the other instruments partialled out together with the covariates, by
#'     the same nuisance learner), \code{vcov} is their covariance across the blocks and its diagonal is
#'     \code{results$stderr^2}. With \code{Zcontrol = FALSE} only the covariates and fixed effects are partialled
#'     out and \code{coef} comes from one regression of the D residual on all instrument residuals, the analogue of
#'     the 2SLS first stage with flexible covariates; \code{results} then holds the marginal one-instrument
#'     estimates, which differ from \code{coef}. With parametric linear nuisances both give the 2SLS first stage
#'     (unless blocks drop different rows); with forests and correlated instruments \code{Zcontrol = FALSE} loses
#'     less power. This is a relevance test, not the monotonicity test, which is in \code{results} and
#'     \code{minp}. The F statistic is the ordinary robust Wald F, not the effective F of
#'     Montiel Olea and Pflueger.}
#'   \item{\code{grid}}{Stored cutoff grid evaluated by the forest test.}
#'   \item{\code{Xmeans}}{Weighted covariate means in the selected testing subset.}
#'   \item{\code{Xmeans_all}}{Weighted covariate means in the full sample.}
#'   \item{\code{XSD}}{Weighted covariate standard deviations in the full sample.}
#'   \item{\code{shares}}{Shares of the testing subset and full sample across pooled
#'   margins, when applicable.}
#'   \item{\code{minp}}{Minimum adjusted p-values and the Cauchy combination p-value when
#'   multiple hypotheses are tested.}
#'    \item{\code{time}}{A matrix of elapsed user, system, and total time by stage.}
#'   \item{\code{options}}{The value of every argument except \code{data}, after defaults are resolved. Formulas are
#'     stored as text, so that the object does not carry the environment they were written in.}
#'   \item{\code{obs}}{A vector containing the number of observations \code{N} and, when
#'   clustering is used, the number of clusters \code{G}.}
#'   \item{\code{log}}{Everything the call emitted: a data.frame with columns \code{type} (\code{"warning"},
#'     \code{"message"}, \code{"output"} for printed text, or \code{"error"}) and \code{text}, one row per condition
#'     or chunk of output, in order; no rows if nothing was emitted. Warnings and messages are also signalled as
#'     usual. If the call fails there is no return value, and the same data.frame, ending with the error, is
#'     attached to the error condition: \code{tryCatch(ivtest(...), error = function(e) e$log)}.}
#' }
#'

#'
#' @examples
#' \dontrun{
#'
#' #Generate data - Simulation DGP from Farbmacher et. al.
#' data=fct_datasim(setup="A",dgp=2,n=3000)
#'
#' # Simple monotonicity-style test
#' out <- ivtest(
#'   Y~Xvar1+Xvar2+Xvar3|D~Z,
#'   data = data,
#'   condition = "simple")
#'
#' # Test multiple conditions, pooling evidence
#' out2 <- ivtest(
#'   Y~Xvar1+Xvar2+Xvar3|D~Z,
#'   data = data,
#'   condition = c("simple","KR","MW"))
#' }
#'
#' @seealso \code{\link{ivtestplot}}, \code{\link{seqtest}}
#' @export

ivtest=function(fml,data,fml.Z=NULL,fml.Q=NULL,fml.varZ=NULL,fml.C=NULL,fml.varS=NULL,condition=NULL,inner.folds=NULL,crossfit=NULL,
                 stabilize.scores="hajek",aipw.clip="auto",drop_singletons=TRUE,drop_novar_Z=TRUE,weight=NULL,cluster=NULL,seed=10101,minsize=50L,miness=10,
                 gridtypeY="equisized",gridtypeD="equisized",gridtypeZ="equisized",stratify=TRUE,sets=c("all","minimal","singletons","learned"),joint=NULL,include.firststage=NULL,
                 Ysubsets = 4L, Dsubsets = 4L,Zsubsets=4L,Zcut=NULL,Dcut=NULL,Ycut=NULL,Zcontrol=TRUE,.z_by_block=FALSE,Y.res=FALSE,C.features=c("raw","residualized","both"),testtype="forest",fe_rank_conservative=TRUE,fe_rank_adj=TRUE,
                 gridpoints=NULL,min_n=1L,pool=NULL,select=NULL,shrink=0,priority=TRUE,priority.floor=0.01,priority.var=c("model","scores"),pvalue=c("t","normal"),minvar=0.05,overlap.check=c("error","warn","off"),overlap.rho=c(0.01,0.05),overlap.sep=0.99,linearD=FALSE,linearZ=NULL,target=NULL,
                 doubly.robust=NULL,local=NULL,stack=TRUE,memcheck=TRUE,block=NULL,kr_sums=NULL,Dcut.slack=NULL,.Dref=NULL,mw_sets=NULL,mw_cutoff=NULL,set_cutoff=0,set_quantiles=NULL,progress=interactive(),
                 cp=0,maxrankcp=10L,Rparameters=list(),alpha=0.05,prune=TRUE,screen="power",parametric=FALSE,
                 Zparameters=list(),Yparameters=list(),Qparameters=list(),Cparameters=list(),Sparameters=list(),Gparameters=list(),grfparameters=list(),
                 Zlevel=NULL,FE.method=c("demean","iterate"),FE.rounds=5L,file=NULL,keep_fits=FALSE
){

  ## `joint` is the former name of `sets`.
  if (!is.null(joint)) {
    if (!missing(sets)) stop("Pass either `sets` or the deprecated `joint`, not both.", call. = FALSE)
    if (!isTRUE(joint) && !isFALSE(joint)) stop("`joint` must be TRUE or FALSE.", call. = FALSE)
    warning("`joint` is deprecated; use sets = \"all\" (joint = TRUE) or sets = \"singletons\" (joint = FALSE).", call. = FALSE)
    sets <- if (joint) "all" else "singletons"
  }
  sets <- match.arg(sets, c("all", "minimal", "singletons", "learned"))

  ## Several seeds: run this call once per seed and combine (see R/seeds.R).
  if (length(seed) > 1L) {
    return(mts_dispatch("ivtest", match.call(), environment(), names(formals(sys.function())), list(),
                        seed, file, keep_fits))
  }
  mts_single_seed(file, keep_fits)

  ## Run the call once more under capture_log(), which records its output in the `log` element.
  if (!isTRUE(.mt_log_state$entering)) return(capture_log(sys.call(), parent.frame()))
  .mt_log_state$entering <- FALSE

  ## Captured first, before any argument gets reassigned/resolved below, so
  ## it reflects exactly what the caller typed (standard R idiom, as in
  ## lm()/glm(): supports print()/update() on the returned object). See
  ## `options` in the return value for the resolved (post-default) values
  ## instead.
  mc <- match.call()

  ## Normalize `stabilize.scores` to "hajek" (self-normalized instrument
  ## weights, see hajek_score()) or "none". TRUE is an alias for "hajek".
  stab_mode <- if (isTRUE(stabilize.scores) || identical(stabilize.scores, "hajek")) {
    "hajek"
  } else if (isFALSE(stabilize.scores) || identical(stabilize.scores, "none")) {
    "none"
  } else if (identical(stabilize.scores, "shift")) {
    stop("`stabilize.scores = \"shift\"` has been removed; use \"hajek\" (the default) or FALSE.", call. = FALSE)
  } else {
    stop("`stabilize.scores` must be \"hajek\", TRUE, or FALSE.", call. = FALSE)
  }

  time=rbind(start=proc.time())
  if (!is.null(seed)) set.seed(seed)

  ## Labels of the timed steps that also title their progress bars.
  lbl_Z <- "Stack data for Z margins and estimate nuisance for Z"
  lbl_Q <- "Estimate nuisance for pseudo-outcomes Q"
  lbl_C <- "Estimate causal forests"
  add_time <- function(time, label) {
    tt <- rbind(proc.time())
    rownames(tt) <- label
    rbind(time, tt)
  }
  ## Per-step bars only with stack = TRUE; with stack = FALSE one bar runs over the blocks.
  step_bar <- function(label, always = FALSE) {
    if (isTRUE(progress) && (always || isTRUE(stack))) label else NULL
  }


  ################### 1 CHECK INPUT #####################
  data <- data.table::as.data.table(data.table::copy(data))

  ## ---- Several instruments (`D ~ Z1 + Z2`): one block per instrument, the others as controls ----
  v_z <- validate_iv(fml, data)
  if (length(v_z$Z) > 1L) {
    if (isTRUE(.z_by_block)) stop("Internal error: nested multi-instrument call.", call. = FALSE)
    Zs <- as.character(v_z$Z)
    if (!is.null(block)) stop("`block` cannot be combined with several instruments (each instrument is a block).", call. = FALSE)
    ## Same default as below: "simple" without an outcome, "KR" with one.
    cond_z <- if (!is.null(condition)) condition else if (is.null(v_z$Y)) "simple" else "KR"
    if (!all(cond_z %in% c("simple", "KR", "MW"))) {
      stop("Several instruments are only supported for condition = \"simple\", \"KR\" or \"MW\".", call. = FALSE)
    }
    if (length(unique(cond_z)) > 1L) {
      stop("With several instruments run the conditions in separate calls (one of \"simple\", \"KR\", \"MW\").",
           call. = FALSE)
    }
    cond_z <- cond_z[1L]
    if (is.null(v_z$Y) && cond_z != "simple") {
      stop("condition = \"", cond_z, "\" needs an outcome Y.", call. = FALSE)
    }
    linz_default <- is.null(linearZ)
    if (linz_default) {
      linearZ <- default_linearZ(data, Zs, cond_z, parametric, pool, select,
                                 bins_given = !is.null(Zcut) || !missing(Zsubsets) || !missing(gridtypeZ))
    }
    lin_z <- isTRUE(linearZ) && cond_z == "simple"
    lin_d <- isTRUE(linearD) && cond_z == "simple"
    if (is.list(Zcut) && !is.null(names(Zcut)) && !all(names(Zcut) %in% Zs)) {
      stop("Names of the list `Zcut` must be instrument names.", call. = FALSE)
    }
    zs_given <- !missing(Zsubsets); gz_given <- !missing(gridtypeZ)
    specs_z <- lapply(Zs, function(z) {
      cz <- if (is.list(Zcut)) Zcut[[z]] else Zcut
      resolve_bin_spec(cz, Zsubsets, gridtypeZ, zs_given, gz_given, "Zcut", "`Zsubsets`/`gridtypeZ`")
    })
    ## `block` needs D and Y as they are, so they are binned once here (the blocks share D and Y).
    spec_Dz <- resolve_bin_spec(Dcut, Dsubsets, gridtypeD, !missing(Dsubsets), !missing(gridtypeD), "Dcut", "`Dsubsets`/`gridtypeD`")
    spec_Yz <- resolve_bin_spec(Ycut, Ysubsets, gridtypeY, !missing(Ysubsets), !missing(gridtypeY), "Ycut", "`Ysubsets`/`gridtypeY`")
    prebin <- function(var, spec, arg) {
      tmp <- data[, unique(c(var, weight)), with = FALSE]
      bin_col(tmp, var, spec, if (is.null(weight)) NA_character_ else weight, "..pb", arg)[["..pb"]]
    }
    data <- data.table::copy(data)
    Dv <- as.character(v_z$D)[1L]
    D_raw <- data[[Dv]]
    if (!lin_d && (data.table::uniqueN(data[[Dv]], na.rm = TRUE) > 2L || spec_Dz$type != "count")) {
      data.table::set(data, j = Dv, value = prebin(Dv, spec_Dz, "Dcut"))
    }
    ## Dcut.slack: the reference partition is built here from the raw treatment, since the stacked call only sees
    ## the binned one; it is handed on as the column `.mt_Dref`.
    binning_Dslack_z <- NULL
    if (!is.null(Dcut.slack)) {
      if (cond_z != "KR") stop("`Dcut.slack` is only used by condition = \"KR\".", call. = FALSE)
      ds <- dslack_ref(D_raw, data[[Dv]], resolve_slack_spec(Dcut.slack, spec_Dz),
                       if (is.null(weight)) NULL else data[[weight]], label = Dv)
      data.table::set(data, j = ".mt_Dref", value = ds$ref)
      binning_Dslack_z <- list(spec = bin_info(resolve_slack_spec(Dcut.slack, spec_Dz))$spec, intervals = ds$intervals)
    }
    Dsup0 <- sort(unique(stats::na.omit(data[[Dv]])))
    if (length(Dsup0) == 2L && !all(Dsup0 == c(0, 1))) data.table::set(data, j = Dv, value = as.integer(data[[Dv]] == Dsup0[2L]))
    if (cond_z == "KR") {
      for (yy in as.character(v_z$Y)) data.table::set(data, j = yy, value = prebin(yy, spec_Yz, "Ycut"))
    }
    stk <- stack_instruments(data, Zs, isTRUE(Zcontrol), specs_z, weight, cluster, linear = lin_z)
    ctrl <- stk$ctrl
    mc2 <- mc
    mc2$fml <- rewrite_iv_formula(fml, "Zstack__", ctrl, fe_by = "inst__")
    for (nm in c("fml.Z", "fml.Q", "fml.varZ", "fml.C", "fml.varS")) {
      f_nm <- get(nm)
      ## A constant `fml.C = ~1` asks for no search (the global test) and stays constant.
      if (!is.null(f_nm) && !(nm == "fml.C" && identical(f_nm[[2L]], 1))) mc2[[nm]] <- add_terms_onesided(f_nm, ctrl)
    }
    mc2$data <- stk$data
    mc2$block <- "inst__"
    mc2$cluster <- stk$cluster
    mc2$Zcut <- "none"; mc2$Ycut <- "none"
    for (nm in intersect(c("Ysubsets", "gridtypeY"), names(mc2))) mc2[[nm]] <- NULL
    ## A linear D keeps its own binning spec: it is only binned for the one-sided noncompliance screen.
    if (!lin_d) {
      mc2$Dcut <- "none"
      for (nm in intersect(c("Dsubsets", "gridtypeD"), names(mc2))) mc2[[nm]] <- NULL
    }
    for (nm in intersect(c("Zsubsets", "gridtypeZ"), names(mc2))) mc2[[nm]] <- NULL
    mc2$.z_by_block <- TRUE
    if (!is.null(Dcut.slack)) {
      mc2$Dcut.slack <- NULL
      mc2$.Dref <- ".mt_Dref"
    }
    ## The default is resolved here, on the instruments as they are; the stacked call must not resolve it again.
    if (linz_default) mc2$linearZ <- lin_z
    for (nm in c("pool", "select")) {
      val <- get(nm)
      if (!is.null(val)) mc2[[nm]] <- sub("^instrument$", "block", val)
    }
    res <- eval(mc2, parent.frame())
    res$call <- mc
    res$instruments <- list(instruments = Zs, control = isTRUE(Zcontrol), binning = stk$binning)
    res$binning$Z <- NULL
    if (!is.null(binning_Dslack_z)) res$binning$Dslack[c("spec", "intervals")] <- binning_Dslack_z
    if (!is.null(res$joint)) {
      ## Instruments in the order of the formula.
      o <- match(Zs, names(res$joint$coef))
      res$joint$coef <- res$joint$coef[o]
      res$joint$vcov <- res$joint$vcov[o, o]
      res$joint$control <- isTRUE(Zcontrol)
    }
    return(res)
  }

  ## Columns whose names coincide with names the package's own code uses inside data.table calls
  ## are renamed to dot-prefixed aliases for the duration of the call (and mapped back in the
  ## output); formulas and column-name arguments are rewritten accordingly. See alias_collisions().
  args_orig <- list(fml = fml, fml.Z = fml.Z, fml.Q = fml.Q, fml.varZ = fml.varZ,
                    fml.C = fml.C, fml.varS = fml.varS,
                    weight = weight, cluster = cluster, block = block, Zlevel = Zlevel)
  ## In the stacked call for several instruments, `unit__` is the package's own column (see stack_instruments()).
  reserved <- if (isTRUE(.z_by_block)) setdiff(.mt_reserved, "unit__") else .mt_reserved
  alias_map <- alias_collisions(names(data), reserved)
  if (length(alias_map)) {
    data.table::setnames(data, names(alias_map), unname(alias_map))
    fml <- rename_formula(fml, alias_map)
    fml.Z <- rename_formula(fml.Z, alias_map)
    fml.Q <- rename_formula(fml.Q, alias_map)
    fml.varZ <- rename_formula(fml.varZ, alias_map)
    fml.C <- rename_formula(fml.C, alias_map)
    fml.varS <- rename_formula(fml.varS, alias_map)
    weight <- alias_name(weight, alias_map)
    cluster <- alias_name(cluster, alias_map)
    block <- alias_name(block, alias_map)
    Zlevel <- alias_name(Zlevel, alias_map)
  }

  ## `doubly.robust`'s default depends on `parametric`: AIPW's orthogonality
  ## protection (robust to misspecification of *either* nuisance) matters
  ## most when nuisances are flexibly/ML-estimated (parametric = FALSE, the
  ## overall default) -- so that case defaults to doubly.robust = TRUE. Under
  ## parametric = TRUE, the nuisance functional form is taken as given/
  ## trusted by construction, so AIPW is buying comparatively little (no
  ## protection against misspecification you've already assumed away) while
  ## still adding a second nuisance function's estimation noise on top of
  ## the singly-robust/FWL score -- so that case defaults to
  ## doubly.robust = FALSE instead, matching the classical parametric
  ## FWL/2SLS-style coefficient more directly. An explicit doubly.robust=
  ## TRUE/FALSE always overrides this regardless of `parametric`.
  dr_requested <- isTRUE(doubly.robust) ## passed by the caller, not the default; refused with "MW" below
  doubly.robust <- if (is.null(doubly.robust)) !isTRUE(parametric) else doubly.robust

  ## `target`'s default follows the score: each score type gets the mean it estimates without an extra weight.
  ## The average of the doubly-robust scores is the unweighted one ("all"); the singly-robust ratio is the
  ## variance-weighted one ("overlap"), which needs no model of Var(Z|X).
  target <- if (is.null(target)) {
    if (isTRUE(doubly.robust)) "all" else "overlap"
  } else match.arg(target, c("all", "overlap"))

  ##Check formula and validate
  v <- validate_iv(fml, data)

  Y <- if (is.null(v$Y)) NULL else as.character(v$Y)
  D <- as.character(v$D)[1L]
  Z <- as.character(v$Z)[1L]
  X_forest <- v$X
  X=v$X

  FE <- v$FE

  ## `X_expr_main` is the X part of `fml` (default for the nuisance formulas); `X_expr_forest`
  ## is the covariate set of the causal forest / subgroup search, which `fml.C` can override.
  X_expr_main <- v$X_expr
  X_expr_forest <- parse_one_sided_rhs(fml.C, "fml.C")
  if (is.null(X_expr_forest)) X_expr_forest <- X_expr_main
  FE_expr <- v$FE_expr
  has_FE <- !is.null(FE_expr)
  ## Fixed effects with forest nuisances are blocked for now: the forests can miss nonlinear effects of the covariates
  ## within the fixed effects, and the test then over-rejects. The code for the combination is kept; the undocumented
  ## option `ivtest.allow_fe_nonparametric` runs it (tests and development).
  if (has_FE && !isTRUE(parametric) && !isTRUE(ivt_getOption("ivtest.allow_fe_nonparametric"))) {
    stop("Fixed effects are not supported with `parametric = FALSE` for now, since the test can over-reject badly. ",
         "Use `parametric = TRUE`.", call. = FALSE)
  }
  ## With fixed effects, `doubly.robust = TRUE` and `target = "all"` also need a forest model of the instrument's
  ## conditional variance with the fixed effects, so only the singly-robust "overlap" score is allowed. The code is
  ## kept; the undocumented option `ivtest.allow_fe_variance_forest` runs the others (tests and development).
  if (has_FE && isTRUE(parametric) && (isTRUE(doubly.robust) || identical(target, "all")) &&
      !isTRUE(ivt_getOption("ivtest.allow_fe_variance_forest"))) {
    stop("With fixed effects, only `doubly.robust = FALSE` with `target = \"overlap\"` is supported for now ",
         "(the defaults under `parametric = TRUE`): the alternatives need a forest model of the instrument's ",
         "variance, which is not reliable with fixed effects.", call. = FALSE)
  }

  ## Whether the causal forest / subgroup search has covariates. Without them (and without
  ## MW/AHS, which use Y as a feature) the test reduces to the global estimates in each margin
  ## cell (see `local` below).
  has_X_expr_forest <- !is.null(X_expr_forest) &&
    !identical(X_expr_forest, quote(1)) &&
    length(all.vars(X_expr_forest)) > 0L

  X_expr_Z <- parse_one_sided_rhs(fml.Z, "fml.Z")
  X_expr_Q <- parse_one_sided_rhs(fml.Q, "fml.Q")

  if (is.null(X_expr_Z)) X_expr_Z <- X_expr_main
  if (is.null(X_expr_Q)) X_expr_Q <- X_expr_main

  has_X_expr_Z <- !is.null(X_expr_Z) && !identical(X_expr_Z, quote(1))
  has_X_expr_Q <- !is.null(X_expr_Q) && !identical(X_expr_Q, quote(1))

  ## `fml.varS` (covariates of the score-variance model behind `priority`) falls back to
  ## `fml.C`'s covariates when unset -- resolved at its point of use, since `X_expr_forest`
  ## can still be trimmed below.
  X_expr_varS <- parse_one_sided_rhs(fml.varS, "fml.varS")

  ## `fml.varZ` controls the covariates used for the conditional-variance
  ## nuisance v(X) = Var(Z|X,FE) alone (see the `need_v_hat` block below),
  ## separately from `fml.Z`'s covariates for Z's own conditional mean --
  ## the two need not be the same set (e.g. a more parsimonious variance
  ## model for stability). Defaults to `fml.Z` (which itself already
  ## defaults to `fml`'s main X part), so leaving it unset reproduces
  ## exactly the previous behavior of reusing Z.hat's own covariates.
  X_expr_varZ <- parse_one_sided_rhs(fml.varZ, "fml.varZ")
  if (is.null(X_expr_varZ)) X_expr_varZ <- X_expr_Z

  ## Under parametric = TRUE, Z.hat/Q.hat's linear nuisance models are fit
  ## on the same rows used for testing (no cross-fitting), so the degrees-
  ## of-freedom correction must also account for X's rank, alongside the
  ## existing FE-rank correction (fe_rank_adj). Under parametric = FALSE,
  ## X is genuinely cross-fit, so no such penalty applies.
  x_rank_vars <- if (isTRUE(parametric)) {
    ## The variance nuisances (`fml.varZ`, `fml.varS`) are always forests, so they add no X rank.
    unique(c(all.vars(X_expr_Z), all.vars(X_expr_Q)))
  } else {
    character(0)
  }

  if (!is.null(inner.folds)) {
    if (!is.numeric(inner.folds) ||
        length(inner.folds) != 1L ||
        !is.finite(inner.folds) ||
        inner.folds != as.integer(inner.folds) ||
        inner.folds < 2L) {
      stop("inner.folds must be NULL or a single integer >= 2.", call. = FALSE)
    }
    inner.folds <- as.integer(inner.folds)
  }

  stopifnot(
    "linearD must be a single non-missing logical" =
      is.logical(linearD) && length(linearD) == 1L && !is.na(linearD),
    "linearZ must be NULL or a single non-missing logical" =
      is.null(linearZ) || (is.logical(linearZ) && length(linearZ) == 1L && !is.na(linearZ)),
    "doubly.robust must be a single non-missing logical" =
      is.logical(doubly.robust) && length(doubly.robust) == 1L && !is.na(doubly.robust)
  )

  ## Computed early (needs only doubly.robust/target, both already resolved)
  ## because it also gates the propensity clip/stabilization in the
  ## stabilize.scores block below, in addition to the v(X) block further
  ## down: whenever
  ## doubly.robust = FALSE & target == "overlap", binary-Z rows use the
  ## row-level empirical (Z-Z.hat)^2 instead of the closed-form e*(1-e),
  ## and that path needs an UNCLIPPED Z.hat to actually reproduce the
  ## classical FWL/OLS coefficient it's meant to match -- see
  ## make_scores_vec().
  need_ols_v <- !isTRUE(doubly.robust) && identical(target, "overlap")

  screen_given <- !missing(screen)
  screen=match.arg(screen,c("stepdown","negative","nonpositive","minimum","none","fgk_relevant","power"))
  ## Binning specs: Ycut/Dcut/Zcut, or the deprecated *subsets/gridtype* pairs (see resolve_bin_spec()).
  spec_Y <- resolve_bin_spec(Ycut, Ysubsets, gridtypeY, !missing(Ysubsets), !missing(gridtypeY), "Ycut", "`Ysubsets`/`gridtypeY`")
  spec_D <- resolve_bin_spec(Dcut, Dsubsets, gridtypeD, !missing(Dsubsets), !missing(gridtypeD), "Dcut", "`Dsubsets`/`gridtypeD`")
  spec_Z <- resolve_bin_spec(Zcut, Zsubsets, gridtypeZ, !missing(Zsubsets), !missing(gridtypeZ), "Zcut", "`Zsubsets`/`gridtypeZ`")
  spec_slack <- if (!is.null(Dcut.slack)) resolve_slack_spec(Dcut.slack, spec_D) else NULL
  slack_on <- !is.null(spec_slack) || !is.null(.Dref)
  if (!is.list(grfparameters) ||
      (length(grfparameters) && (is.null(names(grfparameters)) || !all(nzchar(names(grfparameters)))))) {
    stop("`grfparameters` must be a named list of grf arguments.", call. = FALSE)
  }
  ## Arguments of one forest: the default number of trees < `grfparameters` (every grf forest) < the forest's
  ## own list. Nothing from `grfparameters` goes to fixest or rpart.
  forest_args <- function(num.trees, own) {
    utils::modifyList(list(num.trees = num.trees), utils::modifyList(grfparameters, own))
  }
  if (isFALSE(fe_rank_conservative)) {
    warning("`fe_rank_conservative` is deprecated and ignored; see `fe_rank_adj`.", call. = FALSE)
  }
  if (is.null(crossfit)) {
    crossfit <- character()
  } else {
    crossfit <- match.arg(crossfit, c("Z", "Q", "C", "Y"), several.ok = TRUE)
  }
  if (!is.null(local)) {
    stop("The `local` argument has been removed. The subgroup search is now run automatically whenever the forest ",
         "covariates (`fml`, `fml.C`) are non-empty or `condition` includes \"MW\"/\"AHS\" (which use Y as a feature); ",
         "with no covariates, the sample is split only if `select` selects over margins, and otherwise the global ",
         "estimates in each margin cell are reported.", call. = FALSE)
  }
  stopifnot(is.logical(stack), length(stack) == 1L, !is.na(stack))
  stopifnot(is.logical(progress), length(progress) == 1L, !is.na(progress))
  select_given <- !missing(select)
  stopifnot(shrink >= 0, shrink <= 1)
  testtype=match.arg(testtype,c("forest","CART"))
  ## screen = "power" needs the cross-cell covariances of the forest search: the default falls back to
  ## the stepdown screen where they are not available, an explicit request is an error.
  if (screen == "power" && (testtype == "CART" || !isTRUE(stack))) {
    if (screen_given) {
      stop("`screen = \"power\"` needs the cross-cell covariances of the forest search; it is not available with `testtype = \"CART\"` or `stack = FALSE`.", call. = FALSE)
    }
    screen <- "stepdown"
  }
  if (testtype=="CART") shrink=0
  stopifnot(is.logical(priority), length(priority) == 1L, !is.na(priority))
  stopifnot(is.numeric(priority.floor), length(priority.floor) == 1L,
            is.finite(priority.floor), priority.floor > 0, priority.floor <= 1)
  priority.var <- match.arg(priority.var)
  C.features <- match.arg(C.features)
  FE.method <- match.arg(FE.method)
  if (!is.numeric(FE.rounds) || length(FE.rounds) != 1L || !is.finite(FE.rounds) || FE.rounds < 1 ||
      FE.rounds != round(FE.rounds)) {
    stop("Argument FE.rounds must be a positive integer.", call. = FALSE)
  }
  pvalue <- match.arg(pvalue)
  stopifnot(is.numeric(minvar), length(minvar) == 1L, is.finite(minvar), minvar >= 0, minvar < 1)
  overlap.check <- match.arg(overlap.check)
  stopifnot(is.numeric(overlap.rho), length(overlap.rho) == 2L, all(is.finite(overlap.rho)),
            overlap.rho[1L] >= 0, overlap.rho[1L] <= overlap.rho[2L], overlap.rho[2L] < 1,
            is.numeric(overlap.sep), length(overlap.sep) == 1L, overlap.sep > 0.5, overlap.sep <= 1)
  ovl <- new.env(parent = emptyenv()); ovl$sep <- NULL; ovl$rho <- list()
  old_pv_opt <- options(ivtest.pvalue = pvalue)
  on.exit(options(old_pv_opt), add = TRUE)
  if (priority && testtype != "forest") {
    warning("`priority` only applies with testtype = \"forest\"; ignoring.", call. = FALSE)
    priority <- FALSE
  }
  need_pvar <- (shrink > 0)
  if ((is.null(cluster)==FALSE)&("CART" %in% testtype)) stop("Clustering not supported with testtype = CART.")
  if (testtype=="CART" && !is.null(gridpoints)) {
    warning(
      "`gridpoints` only applies to testtype = \"forest\"; it has no effect ",
      "with testtype = \"CART\" and will be ignored.",
      call. = FALSE
    )
  }

  aipw.clip_auto <- identical(aipw.clip, "auto")
  if (!aipw.clip_auto && !is.null(aipw.clip)) {
    stopifnot(
      is.numeric(aipw.clip),
      length(aipw.clip) == 1L,
      is.finite(aipw.clip),
      aipw.clip >= 0,
      aipw.clip < 1
    )
  }

  if (!is.numeric(minsize) || length(minsize) != 1L ||
      !is.finite(minsize) || minsize <= 0 || minsize != as.integer(minsize)) {
    stop("minsize must be a positive integer.")
  }

  minsize <- as.integer(minsize)
  if (is.null(condition)==TRUE) {
    if (is.null(Y)==TRUE) {
      condition="simple"
    } else condition="KR"
  }

  ## `mw_sets` and `mw_cutoff` belonged to the multivalued-treatment MW, which is now KR with sets = "learned".
  if (!is.null(mw_sets)) stop("`mw_sets` is defunct: condition = \"MW\" with a multivalued treatment tests the endpoints only; use condition = \"KR\" with sets = \"learned\" for the sharp test.", call. = FALSE)
  if (!is.null(mw_cutoff)) {
    warning("`mw_cutoff` is deprecated; use `set_cutoff`.", call. = FALSE)
    set_cutoff <- mw_cutoff
  }
  stopifnot(is.numeric(set_cutoff), length(set_cutoff) == 1L, set_cutoff >= 0)
  mw_cutoff <- set_cutoff
  if (!is.null(set_quantiles)) {
    stopifnot(is.numeric(set_quantiles), length(set_quantiles) >= 1L, !anyNA(set_quantiles), set_quantiles >= 0, set_quantiles < 1)
    if (set_cutoff > 0) stop("Give `set_cutoff` or `set_quantiles`, not both.", call. = FALSE)
    set_quantiles <- sort(unique(set_quantiles))
  }
  condition=match.arg(condition,c("simple","KR","MW","AHS","all"),several.ok=TRUE)
  if ("all" %in% condition) {
    condition=c("simple","KR","MW","AHS")
  }
  ## sets = "learned": outcome sets are learned on the training half, so the outcome is not discretized.
  learned_kr <- ("KR" %in% condition) && identical(sets, "learned")
  ## Experimental: also test the outflow side 1{D > m} + 1{D = m} 1{ghat < -cutoff} at every treatment value above the lowest.
  if (!is.null(set_quantiles) && !learned_kr) stop("`set_quantiles` requires sets = \"learned\".", call. = FALSE)
  if (!is.null(set_quantiles) && !stack) stop("`set_quantiles` is not supported with stack = FALSE.", call. = FALSE)
  ## With a positive cutoff the inflow and outflow sets are no longer complements, so interior values need both rows.
  cut_levels <- if (is.null(set_quantiles)) 0 else set_quantiles
  learned_two <- learned_kr && (set_cutoff > 0 || any(cut_levels > 0))
  select_cut <- learned_kr && length(cut_levels) > 1L
  if (slack_on && !identical(condition, "KR")) {
    stop("`Dcut.slack` is only used by condition = \"KR\"; run other conditions in a separate call.", call. = FALSE)
  }
  if (!is.null(spec_slack) && !is.null(block)) {
    stop("`Dcut.slack` cannot be combined with `block`, where the treatment is not binned.", call. = FALSE)
  }
  if (dr_requested && "MW" %in% condition) {
    stop("`doubly.robust = TRUE` is not available for `condition = \"MW\"`, whose scores are inverse probability ",
         "weighted. Leave `doubly.robust` unset, or run \"MW\" in a separate call.", call. = FALSE)
  }
  if (is.null(Y)==TRUE) {
    if (any(condition %in% c("KR","AHS","MW"))) {
      stop("Other conditions than (variants of) simple may not be used when Y is not specified. Specify the Y argument or use condition=simple")
    }
  }

  ## AHS's Q.hat fit (its i_yres rows, see the Q.hat-estimation block below)
  ## uses one extra regressor beyond X_expr_Q -- either Y itself or its FE/X-
  ## residualized version Y.res (y_name_rhs, built later from Y.res), which
  ## x_rank_vars otherwise has no way to know about. Folding Y itself into
  ## x_rank_vars adds exactly the +1 that extra regressor is worth (Y is
  ## virtually never collinear with the X's used for nuisance fitting, and
  ## its own rank contribution doesn't depend on whether the fitted model
  ## ends up using raw Y or Y.res), without needing to track the exact
  ## column name AHS's fit will end up using.
  if (isTRUE(parametric) && "AHS" %in% condition) {
    x_rank_vars <- unique(c(x_rank_vars, Y))
  }

  ## `linearZ = NULL`: the representation of Z follows from `parametric`, the conditions and Z itself.
  if (is.null(linearZ)) {
    linearZ <- default_linearZ(data, Z, condition, parametric, pool, select,
                               bins_given = !is.null(Zcut) || !missing(Zsubsets) || !missing(gridtypeZ))
  }

  ## linearD/linearZ have no meaning for KR/MW -- their moment conditions are
  ## indicator-based, not slope-based, so they always use the margin/
  ## binarized representation regardless. Rather than silently ignoring an
  ## explicit linearD/linearZ = TRUE request for those conditions, fail
  ## loudly: an unmet explicit request should error, not be a no-op.
  if (isTRUE(linearD) && any(c("KR", "MW") %in% condition)) {
    stop(
      "linearD = TRUE has no effect for condition \"KR\"/\"MW\" (they always ",
      "use the binarized representation of D) and is disallowed in ",
      "combination with them. Drop \"KR\"/\"MW\" from `condition`, or set ",
      "linearD = FALSE.",
      call. = FALSE
    )
  }
  if (isTRUE(linearZ) && any(c("KR", "MW") %in% condition)) {
    stop(
      "linearZ = TRUE has no effect for condition \"KR\"/\"MW\" (they always ",
      "use the binarized representation of Z) and is disallowed in ",
      "combination with them. Drop \"KR\"/\"MW\" from `condition`, or set ",
      "linearZ = FALSE.",
      call. = FALSE
    )
  }

  ## kr_sums: seqtest()'s FSDY/FSSY. Replaces the KR sets A by one summed cell per row of `kr_sums`.
  if (!is.null(kr_sums)) {
    if (!identical(condition, "KR") || !is.null(block)) {
      stop("`kr_sums` is only supported for condition = \"KR\" without `block`.", call. = FALSE)
    }
    if (!is.data.frame(kr_sums) || !all(c("label", "w_hi", "w_lo") %in% names(kr_sums)) || nrow(kr_sums) == 0L) {
      stop("`kr_sums` must be a data.frame with columns `label`, `w_hi` and `w_lo`.", call. = FALSE)
    }
    kr_sums <- data.table::as.data.table(kr_sums)
  }

  ##VALIDATE block
  has_block <- !is.null(block)
  if (has_block) {
    if (!is.character(block) || length(block) != 1L || !(block %in% colnames(data))) {
      stop("Argument block must be the name of a single column in data.", call. = FALSE)
    }
    if (!(identical(condition, "KR") || identical(condition, "MW") ||
          (isTRUE(.z_by_block) && identical(condition, "simple")))) {
      stop("`block` is only supported for condition = \"KR\" or \"MW\".", call. = FALSE)
    }
    if (is.null(cluster)) {
      stop("`block` requires `cluster`: a unit identifier shared by a unit's rows in all blocks.", call. = FALSE)
    }
    if (anyNA(data[[block]])) stop("The block column may not contain missing values.", call. = FALSE)
    ## Character/factor blocks keep their labels in the output (factor level order, or sorted
    ## for character); the internal code is the integer position in that order.
    blk_src <- data[[block]]
    block_labels <- if (is.character(blk_src) || is.factor(blk_src)) levels(factor(blk_src)) else NULL
    if (!identical(block, "block")) {
      if ("block" %in% colnames(data)) {
        stop("`data` has a column named `block` that is not the `block` argument; please rename it.", call. = FALSE)
      }
      data[, block := as.integer(factor(get(block)))]
    } else {
      data[, block := as.integer(factor(block))]
    }
    blk_vals <- sort(unique(data$block))
  }

  ##VALIDATE POOL/SELECT
  pool_vocab <- c("zmargin", "dval", "yval", "condition", "equation", "sample", if (has_block) "block", "cutoff")
  pool_input <- pool
  if ((sum(pool=="none")==1)&(sum(pool=="all")==1)) stop("Do not specify both none and all in pool().")
  else if (sum(pool=="all")==1) pool=setdiff(pool_vocab,"sample")
  else if (sum(pool=="none")==1) pool=character()
  else if (is.null(pool)==FALSE) pool <- match.arg(
    pool,
    pool_vocab,
    several.ok = TRUE
  )

  if ((sum(select=="none")==1)&(sum(select=="all")==1)) stop("Do not specify both none and all in select().")
  else if (sum(select=="all")==1) select=setdiff(pool_vocab,"sample")
  else if (sum(select=="none")==1) select=character()
  else if (is.null(select)==FALSE) select=match.arg(select,pool_vocab,several.ok=TRUE)
  ## Pooling/selecting across the sample halves is blocked: naively combining the two directions
  ## invalidates the sample splitting. Internal switch kept for possible reintroduction.
  if (!isTRUE(ivt_getOption("ivtest.allow_sample_pool")) && any(c(pool, select) %in% "sample")) {
    stop("`sample` cannot be in `pool` or `select`: pooling or selecting across the sample halves invalidates the sample splitting. ",
         "Leave it out; the two sample directions are tested separately.", call. = FALSE)
  }

  ## Defaults: whatever the user specifies in one of pool/select is left out of the other's default.
  ## No adaptivity over margins by default: pool across dval, zmargin, yval and equation,
  ## select nothing; condition and block are in neither, so each is tested on its own (Holm across them)
  ## (a margin cannot be in both pool and select). The sample directions are always tested separately.
  pool_default <- intersect(c("zmargin", "dval", "yval", "equation"), pool_vocab)
  select_default <- character()
  if (is.null(pool)) pool <- setdiff(pool_default, if (is.null(select)) character() else select)
  if (is.null(select)) select <- setdiff(select_default, if (is.null(pool_input)) character() else pool)
  select <- intersect(select, pool_vocab)
  ## The set cutoff is chosen on the training half unless the user pools over it.
  if (select_cut && !"cutoff" %in% pool) select <- union(select, "cutoff")

  ## Default: the first-stage conditions are in, except with sets = "learned", where the learned set at each value is the
  ## minimizer over all sets and so implies them in the population.
  if (is.null(include.firststage)) include.firststage <- !identical(sets, "learned")
  if (!isTRUE(include.firststage) && !isFALSE(include.firststage)) {
    stop("`include.firststage` must be TRUE or FALSE.", call. = FALSE)
  }
  if (include.firststage && all(c("simple", "KR") %in% condition)) {
    warning("`condition` contains both \"simple\" and \"KR\", but the KR conditions already include the first stage at every ",
            "treatment threshold, so these moments are tested twice",
            if ("condition" %in% c(pool, select)) " and enter the test over conditions twice" else " and add to the multiple-testing correction",
            ". Drop \"simple\", or set include.firststage = FALSE to keep the first stages out of KR.", call. = FALSE)
  }

  ## Whether to split the sample and search (`local`) or to report the global estimates in each
  ## margin cell. The search needs features for the causal forest: the covariates in `fml`/`fml.C`,
  ## or Y itself for "MW"/"AHS". Without features there is nothing to search over, but if `select`
  ## selects among margin cells (which exist: zmargin, dval, yval, condition) the sample is still
  ## split, selecting cells on one half and reporting the other (forest on a constant feature).
  ## Otherwise there is no model selection, hence no split.
  has_feat <- has_X_expr_forest || any(condition %in% c("MW", "AHS"))
  possible_sel <- c(
    if (!isTRUE(linearZ) && data.table::uniqueN(data[[Z]], na.rm = TRUE) > 2L) "zmargin",
    if (("KR" %in% condition) || (!isTRUE(linearD) && data.table::uniqueN(data[[D]], na.rm = TRUE) > 2L)) "dval",
    if ("KR" %in% condition) "yval",
    if (length(condition) > 1L) "condition",
    if (has_block) "block",
    if (select_cut) "cutoff"
  )
  local <- has_feat || learned_kr || length(intersect(select, possible_sel)) > 0L
  ## Without features there is no search to concentrate power, and pooling would only average the
  ## margin cells (diluting a violation in one of them): by default every cell is tested on its own.
  if (!has_feat && is.null(pool_input)) pool <- character()

  ## Pooling the sample halves is only valid when no data-driven choice of cells determines the
  ## tests: the cells selected by both sample directions would be pooled, and that choice uses
  ## both halves' outcomes (each half is the held-out half of the other direction). With
  ## effective selection (a selected margin with at least two cells) `sample` is therefore tested
  ## separately by direction instead of pooled.
  eff_select <- intersect(select, c(possible_sel, if (any(condition %in% c("KR", "MW"))) "equation"))
  if (length(eff_select) > 0L && "sample" %in% pool) {
    pool <- setdiff(pool, "sample")
    message("`sample` removed from `pool`: pooling the sample halves is not valid when cells are selected over (",
            paste(eff_select, collapse = ", "), "); each sample direction is tested separately.")
  }

  if (!local) {
    ## No model selection: `select` has no role and `sample` is moot.
    if (select_given && length(select) > 0L) warning("`select` has no effect without covariates when there are no margins to select over; ignoring.", call. = FALSE)
    select <- character()
    pool <- setdiff(pool, "sample")
    ## No outer sample split: cross-fitting across the two outer halves is not
    ## possible, so nuisances fall back to OOB predictions (or to the inner
    ## folds if `inner.folds` is given, which are unaffected by the split).
    if (is.null(inner.folds) && length(crossfit)) {
      message("No outer sample split (no covariates and nothing to select over): `crossfit` has no effect without `inner.folds`; out-of-bag predictions are used.")
      crossfit <- character()
    }
  }
  if (!has_feat) {
    ## Forest on a constant feature: shrinkage and priority have no content.
    if (shrink > 0) {
      warning("`shrink` has no effect without covariates; ignoring.", call. = FALSE)
      shrink <- 0
    }
    if (local && testtype == "CART") {
      warning("`testtype = \"CART\"` needs covariates; using \"forest\".", call. = FALSE)
      testtype <- "forest"
    }
  }
  ## CART_test() has no way to use the sets learned on the other half, so each half would be tested with sets
  ## learned from its own data.
  if (learned_kr && testtype == "CART") {
    stop("`sets = \"learned\"` is not available with `testtype = \"CART\"`; use `testtype = \"forest\"`.", call. = FALSE)
  }
  ## The score-variance model behind `priority` needs covariates.
  if (!has_X_expr_forest) priority <- FALSE
  need_pvar <- (shrink > 0)
  ## With fixed effects the score-variance forest adds fixed-effect means of the squared scores, fitted on both
  ## sample halves, to the variance in a row's sort key, so the key depends on the row's own outcome. Blocked like the
  ## other variance forests with fixed effects (same option); the default priority.var = "model" fits none.
  if (priority && has_FE && isTRUE(parametric) && identical(priority.var, "scores") &&
      !isTRUE(ivt_getOption("ivtest.allow_fe_variance_forest"))) {
    stop("`priority.var = \"scores\"` is not supported with fixed effects for now: the score-variance forest is not ",
         "reliable with them. Use `priority.var = \"model\"` (the default).", call. = FALSE)
  }

  ## A margin is pooled, selected over, or neither; the defaults never overlap, so any overlap
  ## comes from what the user specified.
  if (length(intersect(pool, select)) > 0L) {
    stop("`pool` and `select` must not share margins; found in both: ",
         paste(intersect(pool, select), collapse = ", "), ".", call. = FALSE)
  }

  if (!stack) {
    ## Margins other than zmargin are tested one block at a time, so they cannot be pooled.
    ## The default and "all" resolve to the poolable dimensions.
    if (is.null(pool_input) || any(pool_input == "all")) {
      pool <- intersect(pool, c("zmargin", "sample"))
    } else if (length(setdiff(pool, c("zmargin", "sample"))) > 0L) {
      stop("With stack = FALSE, `pool` may only contain \"zmargin\" and \"sample\"; got: ",
           paste(setdiff(pool, c("zmargin", "sample")), collapse = ", "), ".", call. = FALSE)
    }
  }

  hat_vars <- grep("\\.hat$", names(data), value = TRUE)

  if (length(hat_vars)) {
    stop(
      "Variable names ending in '.hat' are reserved for internal use. ",
      "Please rename: ",
      paste(hat_vars, collapse = ", "),
      call. = FALSE
    )
  }
  if ("Q" %in% colnames(data)) stop("Data contains variable named Q, which is reserved for internal use. Please rename.")

  if ((length(D)!=1)|(!(D %in% colnames(data)))) {
    stop("Argument D must be the name of a single column in data")
  }

  if (is.null(weight)==FALSE) {
    wvar=weight
    if ((length(weight)!=1)|(!(weight %in% colnames(data)))) {
      stop("Argument weight must be the name of a single column in data")
    }
  } else wvar=NA_character_

  if (is.null(cluster)==FALSE) {
    clvar=cluster
    if ((length(cluster)!=1)|(!(cluster %in% colnames(data)))) {
      stop("Argument cluster must be the name of a single column in data")
    }

    ## Clustering on a fixed effect that is ALSO used as a heterogeneity-
    ## search feature (e.g. `Y ~ X + factor(FE1) | FE1 | D ~ Z` with
    ## cluster = "FE1"): the cluster-respecting sample split puts every level
    ## of that FE entirely in one half. A term that keys on individual levels
    ## (factor(FE1), or FE1 itself when it is a factor or character) has
    ## nothing to predict on in the held-out half, so such terms are dropped
    ## from the search (the FE stays absorbed for identification), with a
    ## warning. A numeric FE1 is kept: a threshold split "FE1 <= c" learned on
    ## the training levels applies to the held-out levels, so the held-out half
    ## still validates it. It treats the level codes as ordered.
    fe_search_vars <- if (has_FE) {
      intersect(all.vars(X_expr_forest), all.vars(FE_expr))
    } else character(0)
    if (cluster %in% fe_search_vars) {
      tl <- attr(
        stats::terms(stats::as.formula(call("~", X_expr_forest))),
        "term.labels"
      )
      cl_numeric <- is.numeric(data[[cluster]])
      level_fns <- c("factor", "as.factor", "ordered", "as.ordered", "as.character", "interaction", "i")
      keys_on_levels <- function(s) {
        e <- str2lang(s)
        cluster %in% all.vars(e) && (!cl_numeric || any(level_fns %in% all.names(e)))
      }
      tl_drop <- tl[vapply(tl, keys_on_levels, logical(1L))]
      if (length(tl_drop)) {
        tl_keep <- setdiff(tl, tl_drop)
        X_expr_forest <- if (length(tl_keep)) {
          str2lang(paste(tl_keep, collapse = " + "))
        } else {
          quote(1)
        }
        has_X_expr_forest <- !is.null(X_expr_forest) &&
          !identical(X_expr_forest, quote(1)) &&
          length(all.vars(X_expr_forest)) > 0L
        warning(
          "`cluster` = \"", cluster, "\" is also used as a heterogeneity-search ",
          "feature in the X part of `fml`. Clustering on a fixed effect puts each ",
          "of its levels wholly in one sample half, so a forest that splits on ",
          "individual levels cannot be validated on the held-out half. Dropping ",
          paste(tl_drop, collapse = ", "), " from the search (it remains absorbed ",
          "for identification). A numeric ", cluster, " can stay in the search, ",
          "as threshold splits on its codes; to search within its levels, do not ",
          "cluster on it.",
          call. = FALSE
        )
        if (!has_X_expr_forest) {
          stop(
            "After removing the clustered fixed effect from the search, `fml` has ",
            "no covariates left for the forest/CART subset search. Add at least ",
            "one non-FE covariate to the X part, or do not cluster on the FE you ",
            "want to search within.",
            call. = FALSE
          )
        }
      }
    }
  } else clvar=NA_character_

  if ((length(Z)!=1)|(!(Z %in% colnames(data)))) {
    stop("Argument Z must be the name of a single column in data")
  }

  if (length(X)!=sum(X %in% colnames(data))) {
    stop("All variables in argument X must exist in data")
  }

  if (is.null(Y)==FALSE) {
    if (sum(!(Y %in% colnames(data)))>0) {
      stop("All entries in argument Y must be the name of a column in data")
    }
  }

  if (!any(condition %in% c("AHS", "MW", "KR")) && !is.null(Y)) {
    Y <- NULL
  }

  ## Downgrade linearD/linearZ if D or Z is binary in the data.
  ## Number of support points in original D and Z
  Zname=Z
  Dname=D

  ## na.rm: rows with missing values are only dropped further down, and a
  ## missing value must not count as an extra support point (a binary Z with
  ## some NAs would otherwise look multivalued).
  J <- data.table::uniqueN(data[[D]], na.rm = TRUE)
  K <- data.table::uniqueN(data[[Z]], na.rm = TRUE)

  ## J/K get reassigned below to post-binning bin counts (length(Dsup)/
  ## length(Zsup)) once binarize_var() runs -- keep the TRUE support-point
  ## counts around under different names for checks that must reflect the
  ## original data, not how coarsely it happens to have been binned (e.g.
  ## the MW binary-instrument/treatment guards further down).
  J_true <- J
  K_true <- K

  if (isTRUE(linearZ) && K <= 2L) {
    warning(
      "linearZ = TRUE requested, but Z has only ", K, " support point(s) in ",
      "the data; using linearZ = FALSE (a binary/near-constant instrument ",
      "has no meaningful linear scoring).",
      call. = FALSE
    )
    linearZ <- FALSE
  }
  if (isTRUE(linearD) && J <= 2L) {
    warning(
      "linearD = TRUE requested, but D has only ", J, " support point(s) in ",
      "the data; using linearD = FALSE (a binary/near-constant treatment ",
      "has no meaningful linear scoring).",
      call. = FALSE
    )
    linearD <- FALSE
  }

  ## Conditions for which linearD/linearZ have an effect. KR/MW always use
  ## the margin/binarized representation of D and Z regardless of these
  ## flags -- their moment conditions are indicator-based, not slope-based.
  linear_conditions <- c("simple", "AHS")

  has_linear_conditions <- any(condition %in% linear_conditions)

  ## Conditions that always need margin/binary versions
  nonlinear_conditions <- setdiff(condition, linear_conditions)

  ## Need binarized Z if:
  ## - any non-linear-aware condition (KR/MW) is requested, or
  ## - simple/AHS are requested with linearZ = FALSE
  need_binarized_Z <-
    length(nonlinear_conditions) > 0L ||
    (has_linear_conditions && !linearZ)

  ## Need original/linear Z if simple/AHS are requested with linearZ = TRUE
  need_linear_Z <- has_linear_conditions && linearZ


  ## Need margin conditions if:
  ## - simple/AHS are requested with linearZ = FALSE (i.e. margin-Z rows exist)
  ## - KR/MW are requested (always margin-Z)
  ##
  ## These rows require the one-sided monotonicity pre-check (run on
  ## margin-Z rows only, i.e. data[z_is_linear == FALSE]), which itself
  ## needs the binarized treatment margin variable D.bin.
  has_margin_conditions <-
    (has_linear_conditions && !linearZ) ||
    any(c("KR", "MW") %in% condition)

  ## Need binarized D for Q construction if:
  ## - any non-linear-aware condition (KR/MW) is requested, or
  ## - simple/AHS are requested with linearD = FALSE
  need_binarized_D_for_Q <-
    length(nonlinear_conditions) > 0L ||
    (has_linear_conditions && !linearD)

  ## Need binarized D for the one-sided monotonicity screen.
  need_binarized_D_for_os <- has_margin_conditions

  ## Actually create D.bin if either Q construction or the one-sided screen needs it.
  need_binarized_D <- need_binarized_D_for_Q || need_binarized_D_for_os

  ## Need original/linear D if simple/AHS are requested with linearD = TRUE
  need_linear_D <- has_linear_conditions && linearD

  ##Validate select/pool choices for CART
  if (identical(testtype, "CART") && local) {
    if (is.null(pool)) pool <- character()
    if (is.null(select)) select <- character()

    pool <- unique(as.character(pool))
    select <- unique(as.character(select))

    if (length(pool) > 0L) {
      stop(
        "Pooling margins/sample incompatible with testtype = \"CART\". "
      )
    }

    allowed_select <- c("zmargin","dval","yval","condition","equation","cutoff")
    bad_select <- setdiff(select, allowed_select)
    if (length(bad_select) > 0L) {
      stop(
        "Invalid `select` for testtype = \"CART\". ",
        "For CART, `select` may only contain \"zmargin\",\"dval\",\"yval\",\"condition\",\"equation\". ",
        "Invalid entries: ",
        paste(bad_select, collapse = ", "),
        call. = FALSE
      )
    }

    overlap <- intersect(pool, select)
    if (length(overlap) > 0L) {
      stop(
        "Invalid `pool`/`select` combination for testtype = \"CART\". ",
        "CART does not allow overlap between `pool` and `select`. ",
        "Overlapping entries: ",
        paste(overlap, collapse = ", "),
        call. = FALSE
      )
    }

  }

  if (!is.null(Zlevel) &&
      (!is.character(Zlevel) || !length(Zlevel) || anyNA(Zlevel) || !all(Zlevel %in% colnames(data)))) {
    stop("Argument Zlevel must name one or more columns in data.", call. = FALSE)
  }

  time <- rbind(time, "Check input" = proc.time())

  ###################### 2 Prepare data #########################3


  vars_forest <- all.vars(X_expr_forest)
  vars_Z      <- all.vars(X_expr_Z)
  vars_varZ   <- all.vars(X_expr_varZ)
  vars_Q      <- all.vars(X_expr_Q)
  vars_varS   <- all.vars(X_expr_varS)
  vars_FE    <- if (has_FE) all.vars(FE_expr) else character()

  allvars <- unique(c(
    vars_forest,
    vars_Z,
    vars_varZ,
    vars_Q,
    vars_varS,
    vars_FE,
    Y, D, Z,
    weight,
    cluster,
    Zlevel,
    if (has_block) "block",
    if (isTRUE(.z_by_block)) "unit__",
    .Dref
  ))
  allvars <- allvars[!is.na(allvars)]

  data <- data[, ..allvars]
  dropped <- sum(!complete.cases(data))

  if (dropped > 0L) {
    message("Note: dropped ", dropped,
            " observations with missing data on one or more input variables.")
  }

  data <- data[complete.cases(data)]

  ## Propensity clip. "auto": 0.5 / sqrt(n / 2), n = complete rows, at least 1e-3 and at most 0.2 -- an
  ## estimated propensity closer to 0 or 1 than about that is mostly noise at half-sample size n / 2, and its
  ## inverse would dominate the IPW scores. The floor on the variance nuisance, relative to its mean
  ## (see make_scores_vec()), is 0.05 whatever the sample size.
  aipw.clip.v <- if (aipw.clip_auto) 0.05 else aipw.clip
  if (aipw.clip_auto) aipw.clip <- min(0.2, max(1e-3, 0.5 / sqrt(nrow(data) / 2)))

  if (!is.null(weight)) {
    bad_w <- data[[weight]] <= 0
    n_bad_w <- sum(bad_w)
    if (n_bad_w > 0L) {
      message(
        "Note: dropped ", n_bad_w,
        " observation(s) with zero or negative `weight`. A zero weight leaves ",
        "that row's nuisance fit unpopulated downstream; keeping it around would ",
        "either silently drop it again later or (once a sandwich weight is added ",
        "on top of a zero base weight) corrupt aggregate statistics instead of ",
        "being simply excluded."
      )
      data <- data[!bad_w]
    }
  }

  ## Two distinct FE-driven exclusions, run in this order (see drop_singletons/
  ## drop_novar_Z docs): (1) true singletons (FE levels with a single
  ## observation) are regressor-agnostic and affect degrees of freedom for
  ## every nuisance, not just Z's; (2) no-within-FE-variation-in-Z rows are
  ## specific to identifying gamma and to the numerical stability of the
  ## Z-variance nuisance. A true singleton is trivially also a no-variation-
  ## in-Z row, so running (1) first just avoids (2) rediscovering the same
  ## rows -- it is not required for correctness either way.
  n_dropped_singletons <- 0L
  n_dropped_novar_Z <- 0L

  if (has_FE && isTRUE(drop_singletons)) {
    idx_singleton <- drop_fe_singletons(data, FE_expr, placeholder_y = D)
    n_dropped_singletons <- length(idx_singleton)

    if (n_dropped_singletons > 0L) {
      message(
        "Note: dropped ", n_dropped_singletons,
        " observation(s) belonging to a fixed-effect singleton (an FE level ",
        "with only one observation, possibly only after removing other ",
        "singletons in a different FE dimension). These are perfectly ",
        "explained by their own FE dummy and contribute nothing to any ",
        "regressor's FE-adjusted coefficient or its standard error -- see ",
        "`drop_singletons`. Set `drop_singletons = FALSE` to keep them."
      )
      data <- data[-idx_singleton]
    }
  }

  if (has_FE && isTRUE(drop_novar_Z)) {
    idx_novar_Z <- drop_novar_Z_rows(data, Z, FE_expr, weight = weight)
    n_dropped_novar_Z <- length(idx_novar_Z)

    if (n_dropped_novar_Z > 0L) {
      message(
        "Note: dropped ", n_dropped_novar_Z,
        " observation(s) in fixed-effect cells with no within-cell variation ",
        "in `", Z, "`. Their residualized `", Z, "` is exactly 0, so they ",
        "contribute nothing to identifying the coefficient on `", Z, "` (or ",
        "its variance) in the classical FWL sense, and are the primary ",
        "source of the \"conditional variance v(X) for continuous-Z rows\" ",
        "clip warnings this option exists to avoid -- see `drop_novar_Z`. ",
        "Set `drop_novar_Z = FALSE` to keep them."
      )
      data <- data[-idx_novar_Z]
    }
  }

  n=nrow(data)
  if (is.null(cluster)==FALSE) {
    G <- data.table::uniqueN(data[[cluster]])
    if (G<=(if (local) 2 else 1)*minsize) stop("Number of clusters is smaller than 2x minsize. There is not enough data to split the sample and test in a large enough sample. Reconsider specification or reduce minsize.")
  } else {
    if (n<=(if (local) 2 else 1)*minsize) stop("Number of observations is smaller than 2x minsize. There is not enough data to split the sample and test in a large enough sample. Reconsider specification or reduce minsize.")
    G=NA
    }
  obs=c(N=n,G=G)
  data[, id_ := .I]

  ## `Zlevel`: the cells at which the instrument is set. The forest models of the instrument are fitted on one
  ## row per cell, which needs the instrument to be constant within cells and every cell to belong to one
  ## cluster (sample halves, folds and forest subsamples are drawn by cluster).
  if (!is.null(Zlevel)) {
    data[, zcell__ := .GRP, by = Zlevel]
    z_by_cell <- data[, .(n_values = data.table::uniqueN(.SD[[1L]])),
                      by = c("zcell__", if (isTRUE(.z_by_block)) "block"), .SDcols = Z]
    if (any(z_by_cell$n_values > 1L)) {
      stop(sprintf("Zlevel: the instrument `%s` varies within %d of %d cells. `Zlevel` must name the cells at which the instrument is set.",
                   restore_aliases(Z, alias_map), sum(z_by_cell$n_values > 1L), nrow(z_by_cell)), call. = FALSE)
    }
    n_cl <- if (is.null(cluster)) data[, .(n = .N), by = "zcell__"]$n else
      data[, .(n = data.table::uniqueN(.SD[[1L]])), by = "zcell__", .SDcols = cluster]$n
    if (any(n_cl > 1L)) {
      stop("Zlevel: cells are spread over several ", if (is.null(cluster)) "rows without `cluster`" else "clusters",
           ". Set `cluster` to the `Zlevel` cells or to a variable that groups whole cells.", call. = FALSE)
    }
  }

  ## ---- Overlap check 1: is a binary Z a deterministic threshold function of a covariate / FE-slope
  ## variable (sharp-cutoff, regression-discontinuity structure)? See `overlap.check`. Run here on the
  ## raw Z, and again per margin on the binarized stacked Z (continuous / multivalued Z) once it exists.
  sep_cand <- setdiff(unique(c(vars_Z, vars_forest, vars_Q, vars_FE)), c(Y, D, Z, weight, cluster))
  handle_separation <- function(sep) {
    if (is.null(sep) || !is.null(ovl$sep)) return(invisible(NULL))
    sep$var <- sub("^\\.mt_", "", sep$var)
    ovl$sep <- sep
    Z_lab <- sub("^\\.mt_", "", Z)
    msg <- sprintf(paste0(
      "No overlap: the binary instrument `%s` is (almost) a deterministic threshold function of `%s` ",
      "(best single cutoff classifies it with %.1f%% accuracy). This is the structure of a sharp-cutoff ",
      "(fuzzy regression-discontinuity) design with `%s` as the running variable. Overlap-based nonparametric ",
      "nuisances (propensity/outcome forests, overlap weights) are not valid here: a flexible function of ",
      "`%s` -- or of anything partialled out on it -- predicts `%s` almost perfectly. Use `parametric = TRUE` ",
      "(a local-linear jump test at a fixed bandwidth) or remove `%s` from the covariates. To run anyway, set ",
      "overlap.check = \"warn\" (or \"off\")."),
      Z_lab, sep$var, 100 * sep$acc, sep$var, sep$var, Z_lab, sep$var)
    if (!isTRUE(parametric) && identical(overlap.check, "error")) stop(msg, call. = FALSE)
    warning(if (isTRUE(parametric)) sub(" Use `parametric = TRUE`.*$", " The parametric test is a local-linear jump test at a fixed bandwidth.", msg) else msg, call. = FALSE)
    invisible(NULL)
  }
  if (!identical(overlap.check, "off")) {
    if (isTRUE(.z_by_block)) {
      ## Instrument stack: Z is a different variable in every block.
      for (b in blk_vals) handle_separation(overlap_separation(data[block == b], Z, sep_cand, weight = weight, tol = overlap.sep))
    } else {
      handle_separation(overlap_separation(data, Z, sep_cand, weight = weight, tol = overlap.sep))
    }
  }


  ##OUTER SPLIT
  stopifnot(is.logical(stratify), length(stratify) == 1L, !is.na(stratify))
  stratify_explicit <- !missing(stratify)

  strat <- NULL

  if (isTRUE(stratify) && is.null(cluster)) {
    ## Stratifying a 2-fold split by Z's raw value only makes sense for a
    ## small number of support points -- make_group_folds() groups by exact
    ## value (by = Z), and its fallback for a too-small stratum
    ## (fold[ok] <- 1L, since a stratum of size 1 can't be split into 2
    ## non-empty folds) fires almost everywhere for a genuinely continuous/
    ## high-cardinality Z, collapsing the whole sample split into one
    ## degenerate all-in-one-fold assignment -- which then crashes
    ## fit_models() downstream once the opposite sample turns out empty.
    ## K_true <= 2 mirrors the same binary/continuous threshold used for the
    ## has_FE/linearZ representation choice elsewhere in this file.
    if (K_true <= 2L) {
      strat <- Z
    } else if (isTRUE(stratify_explicit)) {
      warning(
        "stratify = TRUE was requested, but Z has ", K_true, " support ",
        "point(s) in the data (not binary). Stratifying the sample split ",
        "by a continuous/high-cardinality Z can collapse it into a ",
        "degenerate, all-in-one-fold split, so an unstratified split is ",
        "used instead.",
        call. = FALSE
      )
    }
  }
  if (local) {
    make_group_folds(data,K = 2,cluster_name = cluster, fold_col = "sample",verbose = FALSE,diag_prefix=NULL,strat_col=strat)
  } else {
    ## No sample split: every observation is in sample 1.
    data[, sample := 1L]
  }

  ##OPTIONAL INNER SPLIT
  if (is.null(inner.folds)==FALSE) {
    make_group_folds(data,K = inner.folds,cluster_name = cluster,fold_col = "cf_fold",verbose = FALSE,by_col="sample",diag_prefix=NULL,strat_col=strat)
    foldname="cf_fold"
  } else {
    foldname=NULL
  }

  if (is.null(cluster)==TRUE) cluster="id_"

  time=rbind(time,"Prepare data"=proc.time())

  ############### 3 Discretize Z, D and Y into subsets ###############

  if (has_block) {
    ## Binning pools all blocks, which is wrong when they have different D/Y
    ## distributions, so D and Y must be used as they are.
    ## Cut points always recode, a count only changes data with more than that many distinct values.
    changes_data <- function(spec, v) switch(spec$type, none = FALSE, cuts = TRUE,
                                             count = data.table::uniqueN(data[[v]], na.rm = TRUE) > spec$n)
    ## A linear D (only with an instrument stack, "simple") enters on its own scale, so its bins do not matter.
    if ((!linearD && changes_data(spec_D, D)) ||
        ("KR" %in% condition && !is.null(Y) && any(vapply(Y, function(yy) changes_data(spec_Y, yy), logical(1L))))) {
      stop("With `block`, D and Y must not need binning: use Dcut/Ycut = \"none\" (or a bin count of at least the ",
           "number of distinct values of D/Y in the stacked data).", call. = FALSE)
    }
    for (b in blk_vals) {
      dsb <- sort(unique(stats::na.omit(data[block == b][[D]])))
      if (length(dsb) == 2L && !all(dsb == c(0, 1))) {
        stop("With `block`, a two-valued treatment must be coded 0/1 within every block (block ", b, ").", call. = FALSE)
      }
    }
  }

  if (need_binarized_D) {
    ##bin treatment
    data <- bin_col(data, D, spec_D, wvar, paste0(D,".bin"), "Dcut")
    Dbincol=paste0(D,".bin")
    binning_D <- bin_info(spec_D, data[[D]], data[[Dbincol]])
    ## A two-valued D coded other than 0/1 (e.g. 1/2, or c(-1, 1)) is recoded
    ## to {0, 1} preserving order: the Q construction and the one-sided
    ## screen assume a binary bin column is coded 0/1 (D_is_binary__ below).
    Dsup_raw <- sort(unique(stats::na.omit(data[[Dbincol]])))
    if (length(Dsup_raw) == 2L && !all(Dsup_raw == c(0, 1))) {
      data[, (Dbincol) := as.integer(get(Dbincol) == Dsup_raw[2L])]
    }
    Dsup=sort(unique(data[,get(Dbincol)]));J=length(Dsup)
    ## Dcut.slack: reference code of each row (common refinement of the bins and the reference cut, or handed
    ## in by the stacked-instrument call as `.Dref`) and its lowest/highest code per bin.
    if (slack_on) {
      if (is.null(.Dref)) {
        ds <- dslack_ref(data[[D]], data[[Dbincol]], spec_slack, if (is.na(wvar)) NULL else data[[wvar]], label = D)
        data.table::set(data, j = "D.ref__", value = ds$ref)
        binning_Dslack <- list(spec = bin_info(spec_slack)$spec, intervals = ds$intervals)
      } else {
        data.table::set(data, j = "D.ref__", value = as.integer(data[[.Dref]]))
        binning_Dslack <- list(spec = NULL, intervals = NULL)
      }
      slack_lut <- dslack_lut(data[[Dbincol]], data[["D.ref__"]])
      binning_Dslack$lut <- slack_lut
    }
  } else {
    J=Inf;Dbincol=NULL
  }

  if (need_binarized_Z){
    ##bin instrument
    data <- bin_col(data, Z, spec_Z, wvar, paste0(Z,".bin"), "Zcut")
    Zbincol=paste0(Z,".bin")
    binning_Z <- bin_info(spec_Z, data[[Z]], data[[Zbincol]])
    ## Same as for D: recode a two-valued Z to {0, 1}, preserving order. The
    ## binary-Z branch below copies Z.bin into Z, and the MW scores and the
    ## propensity fit assume 0/1.
    Zsup_raw <- sort(unique(stats::na.omit(data[[Zbincol]])))
    if (length(Zsup_raw) == 2L && !all(Zsup_raw == c(0, 1))) {
      data[, (Zbincol) := as.integer(get(Zbincol) == Zsup_raw[2L])]
    }
    Zsup=sort(unique(data[,get(Zbincol)]));K=length(Zsup)
  } else {
    K=Inf;Zbincol=NULL
  }

  Ybincol <- NULL
  Ylookup <- NULL
  Ylabels <- NULL
  binning_Y <- NULL
  Ysup <- NULL
  if (learned_kr && !is.null(kr_sums)) stop("`sets = \"learned\"` is not available with `kr_sums`.", call. = FALSE)
  if ("KR" %in% condition && !learned_kr) { ##bin outcome(s)
    Ybincols <- paste0(Y, ".bin")
    for (k in seq_along(Y)) {
      data <- bin_col(data, Y[k], spec_Y, wvar, Ybincols[k], "Ycut")
    }
    ## With several outcomes the intervals are a list with one entry per outcome.
    binning_Y <- lapply(seq_along(Y), function(k) bin_info(spec_Y, data[[Y[k]]], data[[Ybincols[k]]]))
    binning_Y <- if (length(Y) == 1L) binning_Y[[1L]] else
      list(spec = binning_Y[[1L]]$spec, intervals = if (spec_Y$type == "cuts") binning_Y[[1L]]$intervals else
        stats::setNames(lapply(binning_Y, `[[`, "intervals"), sub("^\\.mt_", "", Y)))

    if (length(Y) == 1L) {
      Ybincol <- Ybincols
    } else {
      ## Several outcomes: KR's sets A range over the JOINT support of the
      ## binned outcomes, so each observed combination gets one integer code
      ## (stored in a single column used exactly like a single binned Y).
      ## Ylookup maps code -> component values; Ylabels maps code -> printable
      ## tuple, e.g. "(D2=0,Y=1)", used for the yval labels of the A-sets.
      Ybincol <- paste0(paste(Y, collapse = "_"), ".bin")
      Ylookup <- unique(data[, Ybincols, with = FALSE])
      data.table::setorderv(Ylookup, Ybincols)
      Ylookup[, code := seq_len(.N) - 1L]
      data[Ylookup, (Ybincol) := i.code, on = Ybincols]
      Ylabels <- stats::setNames(
        vapply(seq_len(nrow(Ylookup)), function(r) {
          paste0("(", paste0(restore_aliases(Y, alias_map), "=", unlist(Ylookup[r, Ybincols, with = FALSE]),
                             collapse = ","), ")")
        }, character(1L)),
        as.character(Ylookup$code)
      )
    }
    Ysup=sort(unique(data[,get(Ybincol)]));L=length(Ysup)
  }

  n=nrow(data)

  ## Use the TRUE support-point counts (J_true/K_true, captured before
  ## binarize_var() overwrote J/K with post-binning bin counts) -- checking
  ## the post-binning counts here would let e.g. Zsubsets=2 mask a genuinely
  ## multivalued Z and defeat this guard entirely.
  ## MW is defined for a binary treatment only.
  if (J > 2L && ("MW" %in% condition)) {
    warning("condition = \"MW\" with a multivalued treatment (D has ", J, " values here) tests only the two endpoint conditions, ",
            "the Mourifie-Wan inequality for D = ", "the highest value and for D = the lowest value, each with the others pooled out of the event. ",
            "It is valid but not sharp: it ignores the restrictions at interior treatment values. ",
            "Use condition = \"KR\" (with sets = \"learned\") for the sharp test.",
            if (J_true > J) " D is binned here, so the endpoints are those of the binned treatment; they are valid only if the extreme bins are single values of D." else "",
            call. = FALSE)
  }
  if (J_true>2&("AHS" %in% condition)) {
    stop(
      "condition = \"AHS\" requires a genuinely binary treatment D (J <= 2 ",
      "support points in the data); D has ", J_true, " here. Use \"simple\" or ",
      "\"KR\" for a multivalued treatment.",
      call. = FALSE
    )
  }
  ## MW with a binary instrument, parametric nuisances and target = "overlap": the IPW score times its overlap weight
  ## e(1-e) is (pseudo-outcome) x (Z - e), which never divides by e. It is computed in that form, so that e needs no
  ## clipping and may fall outside [0,1], as a linear model's predictions can. This is the only form of MW that allows
  ## fixed effects. It is valid if the model of E[Z|X] is correct.
  mw_fwl <- "MW" %in% condition && isTRUE(parametric) && identical(target, "overlap") && K_true == 2L
  if (has_FE && "MW" %in% condition && !mw_fwl) {
    stop("With fixed effects, condition = \"MW\" needs a binary instrument, `parametric = TRUE` and ",
         "`target = \"overlap\"`; the inverse probability weighted score is not reliable with fixed effects.",
         call. = FALSE)
  }
  ## With a binary treatment, a binary instrument, the simple condition and nothing to search over
  ## (no covariates in `fml.C`), the test is just the global first-stage estimate (no split, no
  ## selection), which is still a well-defined result, so it is run rather than rejected.

  time=rbind(time,"Binarize treatment, instrument and outcome"=proc.time())

  ######################## 6a STACK DATA AND ESTIMATE Z.HAT / D.HAT / Q.HAT as early as possible #####
  margins=c()

  ## Z's representation is a single global choice for the whole call, not a
  ## per-row one: need_binarized_Z == !linearZ and need_linear_Z == linearZ
  ## always hold here (linearZ = TRUE is disallowed together with "KR"/"MW"
  ## earlier in this function, which is exactly what would otherwise let
  ## the two representations coexist in one stacked dataset). So there are
  ## only three cases -- linear, margin-stacked, or plain binary -- never a
  ## mix, and z_is_linear ends up the same value for every row.
  if (linearZ) {

    ## No margin stacking: Z used on its raw/linear scale throughout.
    data[, (Z) := get(Zname)]
    data[, zmargin := NA_real_]
    data[, z_is_linear := TRUE]

    if (!is.null(Zbincol) && Zbincol %in% names(data)) {
      data[, (Zbincol) := NULL]
    }

  } else if (K > 2L) {

    ## Margin-specific expansion: one row per (original observation,
    ## candidate zmargin threshold).
    ##
    ## - lowest Z gets second-lowest margin, so Zbin >= zmargin gives 0
    ## - highest Z gets highest margin, so Zbin >= zmargin gives 1
    ## - intermediate Z gets current and next-higher margins, giving one 1 and one 0
    stopifnot(!is.null(Zbincol), Zbincol %in% names(data))

    zvals <- sort(unique(data[[Zbincol]]))
    zvals <- zvals[!is.na(zvals)]

    if (length(zvals) < 2L) {
      stop("Need at least two non-missing Z values to construct zmargin.")
    }

    ## Instrument stack: every block is a different instrument with its own support, so its margins are built
    ## from its own values. A two-valued instrument gets the single margin at its upper value, i.e. itself.
    zsets <- if (isTRUE(.z_by_block)) {
      lapply(split(data[[Zbincol]], data$block), function(x) sort(unique(x[!is.na(x)])))
    }

    zmap <- data[, {
      zv <- if (is.null(zsets)) zvals else zsets[[as.character(.BY$block)]]
      z0 <- get(Zbincol)
      k0 <- match(z0, zv)

      if (is.na(z0) || is.na(k0)) {
        zm <- NA_real_
      } else if (k0 == 1L) {
        zm <- zv[2L]
      } else if (k0 == length(zv)) {
        zm <- zv[length(zv)]
      } else {
        zm <- c(z0, zv[k0 + 1L])
      }

      .(rowid = .I, zmargin = zm)
    }, by = c("id_", if (isTRUE(.z_by_block)) "block")]

    data <- data[zmap$rowid]
    data[, zmargin := zmap$zmargin]
    data[, z_is_linear := FALSE]

    margins <- unique(c(margins, "zmargin"))

    data[, (Z) := as.integer(get(Zbincol) >= zmargin)]

    if (!is.null(Zbincol) && Zbincol %in% names(data)) {
      data[, (Zbincol) := NULL]
    }

  } else {

    ## Binary-Z case (K <= 2): a single cutpoint, no margin stacking needed.
    if (!is.null(Zbincol) && Zbincol %in% names(data)) {
      data[, (Z) := get(Zbincol)]
      data[, (Zbincol) := NULL]
    }

    data[, zmargin := NA_real_]
    data[, z_is_linear := FALSE]
  }

  data[, z_is_linear_raw := z_is_linear]
  data[, z_use_linear_score := z_is_linear]

  ## Continuous-Z rows (FWL, or AIPW with a fitted variance nuisance) are
  ## chosen whenever:
  ##   - has_FE: under FE, Z.hat is never a directly-fitted probability --
  ##     estimate_conditional_mean() always builds it as an FE mean
  ##     (Zbar_g) plus an ML fit of the FE-residual on Xtilde, recombined
  ##     additively. That recombination is unconstrained: nothing about it
  ##     guarantees Z.hat in [0,1], for a multivalued Z OR a genuinely
  ##     binary one. For binary Z it is *true* that Var(Z|X,FE) =
  ##     e(X,FE)*(1-e(X,FE)) exactly, as an identity about the estimand --
  ##     but that identity is no protection when the ESTIMATE of e(X,FE)
  ##     itself can land outside [0,1] (small/unbalanced FE cells are
  ##     exactly where this happens, and exactly where you have the least
  ##     evidence to fall back on). Using the closed form there means the
  ##     score construction needs a bound the nuisance estimator cannot
  ##     promise, and fails hard (validate_and_clip()'s hard_lower/
  ##     hard_upper) rather than merely losing precision.
  ##
  ##     The fitted-v(X) alternative targets the exact same Var(Z|X,FE) --
  ##     (Z-Z.hat)^2 has conditional expectation e(X,FE)*(1-e(X,FE)) under
  ##     correct specification, so this is not a different estimand, just a
  ##     different estimator of it -- but it only ever needs v(X) floored
  ##     near 0 (small negative excursions near a genuine near-zero-variance
  ##     boundary are treated as estimation noise, not misspecification --
  ##     see make_scores_vec()'s idx_linear branch), and Z.hat itself is
  ##     then used solely additively in (Z-Z.hat), never as a multiplicative/
  ##     bounded quantity. A one-sided, wide-slack requirement instead of a
  ##     two-sided one that typically sits close to a boundary in exactly
  ##     the low-overlap cells FE identification relies on.
  ##
  ##     Without FE, this tradeoff reverses: e(X) is fit directly (no FE
  ##     recombination), so it already has whatever bound its own model
  ##     provides (a closed-form logit/forest classifier stays in [0,1] by
  ##     construction), and e(X)*(1-e(X)) is then genuinely the cheaper,
  ##     lower-noise choice with no offsetting robustness benefit. So the
  ##     binary/closed-form path remains the default whenever !has_FE.
  ##   - linearZ = TRUE: the user explicitly asked for Z on its raw/linear
  ##     scale (see `linearZ` docs); already implies K_true > 2, since
  ##     linearZ is downgraded to FALSE above whenever Z is binary.
  ## `parametric` is deliberately NOT a trigger here: nuisance fragility
  ## (e.g. an LPM-based Z.hat falling outside [0,1]) is instead caught by
  ## `validate_and_clip()` at score-construction time, fully decoupling the
  ## parametric/semiparametric choice from the binary/continuous
  ## representation choice. `doubly.robust` (AIPW vs. FWL) is likewise an
  ## independent choice -- see the `fit_models()` calls below.
  if (has_FE || isTRUE(linearZ)) {
    data[, z_use_linear_score := TRUE]
  }

  ## ----------------------
  ## CREATE X tilde/forest matrix
  ## -----------------------

  X_forest <- NULL
  X_forest_info <- NULL

  ## Spare column slots for the covariate columns added below, see count_model_columns(). Every nuisance step adds at
  ## most twice the columns of its formula, and there are fewer than five such steps per formula.
  n_x_cols <- count_model_columns(data, list(X_expr_forest, X_expr_Z, X_expr_Q, X_expr_varZ, X_expr_varS))
  spare_cols <- 1024L + 10L * n_x_cols
  if (spare_cols > getOption("datatable.alloccol", 1024L) && 10L * n_x_cols > 512L) {
    old_alloc_opt <- options(datatable.alloccol = spare_cols)
    on.exit(options(old_alloc_opt), add = TRUE)
    data.table::setalloccol(data, spare_cols)
  }

  if (has_X_expr_forest) {

    ## With fixed effects, `C.features` decides whether the search splits on the
    ## covariates as they are, on their FE residuals, or on both. Identification
    ## is the same: Y, D and Z are residualized on the whole FE; only the
    ## forest's *split features* differ.
    zby <- c(margins, if (isTRUE(.z_by_block)) "block")
    X_forest_info <- make_X_residualized_from_FE(
      DT            = data,
      x_expr        = X_expr_forest,
      fe_expr       = FE_expr,
      prefix        = "__xf",
      by            = zby,
      weight        = weight,
      fixest_opts   = Rparameters,
      features      = C.features
    )

    X_forest <- X_forest_info$x_names

    if (is.null(X_forest) || length(X_forest) == 0L) {
      stop(
        "Internal error: the main X formula is non-empty, but no forest feature ",
        "columns were created. This likely means `make_X_residualized_from_FE()` ",
        "does not handle the no-FE case correctly.",
        call. = FALSE
      )
    }
  }

  ## No covariates: the causal forest of "simple"/"KR" rows runs on a constant feature (its
  ## prediction is then the global effect estimate); "AHS"/"MW" rows have Y as a feature.
  X_forest_cf <- X_forest
  if (is.null(X_forest_cf)) {
    data[, xconst__ := 0]
    X_forest_cf <- "xconst__"
  }

  ## Under parametric = FALSE, estimate_conditional_mean() re-derives its own
  ## FE-residualized X (one feols() fit per covariate per margin group) via
  ## make_X_residualized_from_FE() whenever x_names is NULL. When Z.hat's/
  ## Q.hat's covariate formula is literally the same as the main formula's
  ## (fml.Z/fml.Q left at their default), that work exactly duplicates what
  ## X_forest_info just computed above -- reuse its columns instead of
  ## refitting. Gated on `fixest_opts` also matching: it doesn't affect the
  ## residualized *values* (feols_partial_out() only ever extracts residuals/
  ## fitted, never SEs), but there's no need to assume that here when it can
  ## just be checked.
  ## ...but only when the forest feature set is the plain FE-residualized X.
  ## If the search has raw columns next to fixed effects (see `C.features`),
  ## those must NOT leak into the nuisance forests -- the FE is already handled
  ## there by the FE-mean construction -- so the nuisances build their own X.
  forest_has_raw <- !is.null(X_forest_info) &&
    isTRUE(X_forest_info$n_raw > 0L)

  ## Under FE.method = "iterate" the nuisance forests take X as it is, so the search's columns are not reused.
  fe_iterate <- FE.method == "iterate" && has_FE
  fe_log <- list()
  note_iteration <- function(info, label) {
    if (!is.null(info$iteration)) {
      fe_log[[length(fe_log) + 1L]] <<- data.table::data.table(nuisance = label, info$iteration)
    }
    invisible(NULL)
  }

  X_names_reuse_for_Z <- if (
    !isTRUE(parametric) && !fe_iterate &&
      !forest_has_raw &&
      identical(X_expr_Z, X_expr_forest) &&
      identical(Rparameters, Zparameters)
  ) X_forest_info$x_names else NULL

  X_names_reuse_for_Q <- if (
    !isTRUE(parametric) && !fe_iterate &&
      !forest_has_raw &&
      identical(X_expr_Q, X_expr_forest) &&
      identical(Rparameters, Qparameters)
  ) X_forest_info$x_names else NULL

  ## ---------------------------------------------------------------------
  ## Estimate Z.hat for each Z margin in stacked data
  ## ---------------------------------------------------------------------

  zhat <- paste0(Z, ".hat")

  ## With `block` the nuisances that do not depend on the block (Z.hat, v(X)) are
  ## fit on the first block only and copied to the same unit's rows in the other
  ## blocks, instead of on the stacked data: it saves the time and, with
  ## out-of-bag predictions, avoids a unit's own copy being in-bag when its
  ## prediction is formed. Requires the blocks to be row-aligned copies of each
  ## other as far as Z, X, sample, cluster and weight are concerned.
  rows_est <- NULL
  ## Instrument stack (see below): Z differs between the blocks, so Z-side nuisances are fitted per block.
  zby <- c(margins, if (isTRUE(.z_by_block)) "block")
  if (has_block && length(blk_vals) > 1L && !isTRUE(.z_by_block)) {
    data[, unit_pos__ := seq_len(.N), by = c("block", "zmargin")]
    chk_cols <- unique(c("zmargin", "unit_pos__", Z, "sample", cluster, weight, X_forest))
    chk_cols <- chk_cols[chk_cols %in% names(data)]
    ref_b <- blk_vals[1L]
    ref_dt <- data[block == ref_b][order(zmargin, unit_pos__), ..chk_cols]
    aligned <- all(vapply(blk_vals[-1L], function(b) {
      ob <- data[block == b][order(zmargin, unit_pos__), ..chk_cols]
      nrow(ob) == nrow(ref_dt) &&
        all(vapply(chk_cols, function(cc) isTRUE(all.equal(ob[[cc]], ref_dt[[cc]])), logical(1L)))
    }, logical(1L)))
    if (aligned) {
      rows_est <- which(data$block == ref_b)
    } else {
      message("`block`: the blocks are not row-aligned copies of each other (Z, X, sample, cluster, weight); ",
              "Z.hat and v(X) are estimated on the stacked data.")
      data[, unit_pos__ := NULL]
    }
  }
  copy_from_ref <- function(col) {
    ref <- data[rows_est, c("zmargin", "unit_pos__", col), with = FALSE]
    data.table::setnames(ref, col, "ref__")
    data[ref, (col) := i.ref__, on = c("zmargin", "unit_pos__")]
    invisible(NULL)
  }

  Z_hat_info <- estimate_conditional_mean(
    i = rows_est,
    DT = data,
    y_name = Z,
    x_expr = X_expr_Z,
    fe_expr = FE_expr,
    out_hat = zhat,
    by = zby,
    sample_var = "sample",
    weight = weight,
    cluster = cluster,
    parametric = parametric,
    foldname = foldname,
    crossfit = crossfit,
    crossfit_label = "Z",
    forest_opts = forest_args(500L, Zparameters),
    fixest_opts = Zparameters,
    x_names = X_names_reuse_for_Z,
    x_prefix = "__xz",
    keep_x = TRUE,
    return_residual = FALSE,
    partial_out_y_fe = TRUE,
    progress_title = if (length(margins) > 0L) step_bar(lbl_Z, always = TRUE),
    level = if (!is.null(Zlevel)) "zcell__",
    fe_method = FE.method,
    fe_rounds = FE.rounds
  )
  note_iteration(Z_hat_info, "instrument")
  if (!is.null(rows_est)) copy_from_ref(zhat)
  v_level <- NULL

  ## Same covariates for Q.hat as for Z.hat: reuse the columns just built (not with an instrument
  ## stack, where Z's are residualized within each block).
  if (is.null(X_names_reuse_for_Q) && !isTRUE(parametric) && !isTRUE(.z_by_block) &&
      identical(X_expr_Q, X_expr_Z) && identical(Zparameters, Qparameters)) {
    X_names_reuse_for_Q <- Z_hat_info$x_names
  }




  ## ---------------------------------------------------------------------
  ## Design-side check of Z.hat for need_ols_v rows (warn only). The Hajek
  ## normalization itself happens in make_scores_vec()/crv1_mean() -- see
  ## hajek_score() in functions.R.
  ## ---------------------------------------------------------------------
  check_zhat_ols_v(data = data, Z = Z, need_ols_v = need_ols_v)

  if (!identical(overlap.check, "off") && is.null(ovl$sep)) {
    grp_sep <- if ("zmargin" %in% names(data)) unique(stats::na.omit(data$zmargin)) else NULL
    for (g in grp_sep) {
      for (b in (if (isTRUE(.z_by_block)) blk_vals else NA)) {
        rows_g <- if (is.na(b)) which(data$zmargin == g) else which(data$zmargin == g & data$block == b)
        if (length(rows_g) == 0L) next  ## an instrument with fewer levels than others
        handle_separation(overlap_separation(data[rows_g], Z, sep_cand, weight = weight, tol = overlap.sep))
        if (!is.null(ovl$sep)) break
      }
      if (!is.null(ovl$sep)) break
    }
  }

  ## ---- Overlap check 2: how much FE-adjusted variation in Z is left after the nuisance? See `overlap.check`.
  if (!identical(overlap.check, "off")) {
    ovr <- if (isTRUE(.z_by_block)) {
      data.table::rbindlist(lapply(blk_vals, function(b) {
        o <- overlap_residual_share(data[block == b], Z, zhat, weight = weight, fe_expr = if (has_FE) FE_expr else NULL)
        if (!is.null(o)) o[, margin := paste0(if (is.null(block_labels)) b else block_labels[b], ":", margin)]
        o
      }), use.names = TRUE, fill = TRUE)
    } else overlap_residual_share(data, Z, zhat, weight = weight, fe_expr = if (has_FE) FE_expr else NULL)
    if (!is.null(ovr) && nrow(ovr) == 0L) ovr <- NULL
    if (!is.null(ovr)) {
      ovl$rho[[length(ovl$rho) + 1L]] <- ovr
      worst <- ovr[which.min(rho_X)]
      if (worst$rho_X < overlap.rho[1L] || worst$rho_X < overlap.rho[2L]) {
        severe <- worst$rho_X < overlap.rho[1L]
        msg <- sprintf(paste0(
          "Near-degenerate overlap: after conditioning on the covariates and fixed effects only %.2f%% of the ",
          "fixed-effect-adjusted variation in the instrument `%s` remains (margin %s; below %.0f%%). The covariates%s ",
          "(almost) determine the instrument, so the nuisance residual -- the denominator of every test statistic -- ",
          "is close to zero and estimates and p-values are unreliable.%s"),
          100 * worst$rho_X, sub("^\\.mt_", "", Z), worst$margin, 100 * (if (severe) overlap.rho[1L] else overlap.rho[2L]),
          if (isTRUE(parametric)) "" else " (or a flexible function of them / of the partialled-out fixed effects)",
          if (severe && !isTRUE(parametric) && identical(overlap.check, "error"))
            " To run anyway, set overlap.check = \"warn\" (or \"off\")." else "")
        if (severe && !isTRUE(parametric) && identical(overlap.check, "error")) stop(msg, call. = FALSE)
        warning(msg, call. = FALSE)
      }
    }
  }

  ## ---------------------------------------------------------------------
  ## Conditional-variance nuisance v(X) = Var(Z|X). Continuous-Z rows always
  ## need this from an external source (there is no closed form). Binary-Z
  ## rows have a closed form (v = Z.hat*(1-Z.hat)) available for free, but
  ## whether that closed form is actually USED depends on the same
  ## doubly.robust/target logic as the continuous case -- see below.
  ##
  ## A genuine per-observation fit (`need_v_hat`, continuous rows only) is
  ## needed when doubly.robust = TRUE (the AIPW orthogonality argument
  ## requires a genuinely local v(X)) or target == "all" (a constant v
  ## would silently collapse "all" and "overlap" into the same estimand,
  ## since dividing every row by the same number doesn't change relative
  ## weighting). Binary rows never need a fitted model for this case: the
  ## closed form e*(1-e) already varies by X for free.
  ##
  ## Otherwise (doubly.robust = FALSE & target == "overlap", `need_ols_v`)
  ## every row -- binary and continuous alike -- gets its OWN raw
  ## (Z_i - Z.hat_i)^2 as v_i, not a value averaged/pooled across a group.
  ## This is exactly what classical FWL/OLS uses (its coefficient is a sum
  ## divided by a sum, never a per-row division by a pre-averaged variance),
  ## so `crv1_mean()`'s theta = sum(w*score)/sum(w) reproduces the FWL/OLS
  ## coefficient at whatever level it is later summed over: the full
  ## sample, one margins/sample block, or a leaf found afterwards by
  ## forest_test()/CART_test()'s own subgroup search. A pooled/broadcast
  ## constant would only match FWL/OLS at the specific group it was pooled
  ## over -- any finer subgroup nested inside that group (which is exactly
  ## what the search is built to find) would then be normalized by a
  ## variance that isn't its own, contaminating the effect-heterogeneity
  ## test with unrelated heterogeneity in Var(Z|X). This also means the
  ## row-level value never requires Z.hat to represent a valid probability,
  ## so it is robust to Z.hat straying outside [0,1] (e.g. an LPM fit on a
  ## rare/near-degenerate binary Z) in exactly the situation where the
  ## classical FWL/OLS coefficient this is meant to reproduce would also be
  ## robust to it -- see `make_scores_vec()`.
  ## ---------------------------------------------------------------------

  zvarhat <- paste0(Z, ".var.hat")
  z_use_lin_any <- any(data$z_use_linear_score, na.rm = TRUE)
  need_v_hat <- z_use_lin_any &&
    (isTRUE(doubly.robust) || identical(target, "all"))
  ## need_ols_v was already computed early (before the stabilize.scores
  ## block), since it also gates the propensity clip/stabilization there.

  if (need_v_hat || need_ols_v) {
    ## `data[[Z]]`/`data[[zhat]]` (plain `[[`, evaluated here, not inside a
    ## `data[i, j]` call) sidestep data.table's column-name masking of `j` --
    ## masking would otherwise silently resolve the bare symbol `Z` to the
    ## *column* named "Z" instead of the R variable holding that name,
    ## whenever the instrument column happens to literally be called "Z".
    z_resid_sq <- paste0(Z, "__resid_sq__")
    z_vals <- data[[Z]]
    zhat_vals <- data[[zhat]]
    data[, (z_resid_sq) := (z_vals - zhat_vals)^2]
  }

  if (need_v_hat) {
    ## `X_expr_varZ` (from `fml.varZ`) may name a different covariate set
    ## than `X_expr_Z`. Reuse Z_hat_info's already-residualized columns only
    ## when the two formulas actually agree (the default, `fml.varZ` unset)
    ## -- otherwise let estimate_conditional_mean() residualize `X_expr_varZ`
    ## itself fresh (x_names = NULL triggers this internally).
    X_names_reuse_for_varZ <- if (
      !isTRUE(parametric) && identical(X_expr_varZ, X_expr_Z)
    ) Z_hat_info$x_names else NULL

    ## Restricted to continuous-representation rows: binary rows never need
    ## a fitted model here (see comment block above).
    v_info <- estimate_conditional_mean(
      DT = data,
      y_name = z_resid_sq,
      x_expr = X_expr_varZ,
      fe_expr = FE_expr,
      out_hat = zvarhat,
      by = zby,
      sample_var = "sample",
      weight = weight,
      cluster = cluster,
      parametric = FALSE, ## variance nuisance: always a forest, whatever `parametric` says
      foldname = foldname,
      crossfit = crossfit,
      crossfit_label = "Z",
      forest_opts = forest_args(500L, Zparameters),
      fixest_opts = Zparameters,
      x_names = X_names_reuse_for_varZ,
      x_prefix = "__xzv",
      keep_x = FALSE,
      return_residual = FALSE,
      partial_out_y_fe = TRUE,
      i = if (is.null(rows_est)) which(data$z_use_linear_score) else intersect(rows_est, which(data$z_use_linear_score)),
      progress_title = if (length(margins) > 0L) step_bar(paste0(lbl_Z, " (variance)"), always = TRUE),
      level = if (!is.null(Zlevel)) "zcell__",
      fe_method = FE.method,
      fe_rounds = FE.rounds
    )
    v_level <- v_info$level
    note_iteration(v_info, "instrument variance")
    if (!is.null(rows_est)) copy_from_ref(zvarhat)
  }

  ## What `Zlevel` did: the cell table of the instrument model (else of the variance model).
  level_out <- NULL
  if (!is.null(Zlevel)) {
    info <- if (!is.null(Z_hat_info$level)) Z_hat_info$level else v_level
    if (is.null(info)) {
      warning("`Zlevel` had no effect: the call fits no forest model of the instrument or its variance ",
              "(parametric = TRUE without a variance forest, or no covariates).", call. = FALSE)
    } else {
      within <- data.table::copy(info$within)
      clean <- gsub("^__[A-Za-z]+_(raw|res|resid)_|_resid$|_res$", "", within$variable)
      data.table::set(within, j = "variable",
                      value = ifelse(within$variable == "(target)",
                                     if (!is.null(Z_hat_info$level)) "instrument" else "instrument variance",
                                     restore_aliases(clean, alias_map)))
      level_out <- list(columns = restore_aliases(Zlevel, alias_map), cells = info$cells, within = within)
      inside <- within[within$within_share > 1e-8 & !grepl("^instrument", within$variable), ]
      if (nrow(inside)) {
        top <- tapply(inside$within_share, inside$variable, max)
        top <- sort(top, decreasing = TRUE)
        message("Zlevel: covariates that vary within cells enter the instrument model as weighted cell means (share of ",
                "variation within cells): ", paste0(names(top), " (", sprintf("%.1f%%", 100 * top), ")", collapse = ", "), ".")
      }
    }
  }

  if (need_ols_v) {
    ## Every row -- binary and continuous alike -- gets its own raw
    ## (Z_i-Z.hat_i)^2, no group averaging. See the comment block above for
    ## why this (rather than a pooled/broadcast constant) is what makes the
    ## resulting coefficient reproduce classical FWL/OLS at any level of
    ## aggregation, not just the level it would have been pooled at.
    data[, (zvarhat) := get(z_resid_sq)]
  }

  if (need_v_hat || need_ols_v) {
    data[, (z_resid_sq) := NULL]
  }
  if ("unit_pos__" %in% names(data)) data[, unit_pos__ := NULL]

  ##RESIDUALIZE Y in stacked data if testing MW or AHS and using Y.res=TRUE
  if ((any(condition %in% c("MW", "AHS")) || learned_kr) && isTRUE(Y.res)) {

    ## With several outcomes each Y is residualized separately; all residuals
    ## then enter the forest/Q.hat as regressors.
    y_name_rhs <- paste0(Y, ".res")

    for (k in seq_along(Y)) {
      yhat <- paste0(Y[k], ".hat")

      Y_res_info <- estimate_conditional_mean(
        DT = data,
        y_name = Y[k],
        x_expr = X_expr_Q,
        fe_expr = FE_expr,
        out_hat = yhat,
        out_resid = y_name_rhs[k],
        by = c(margins, if (has_block) "block"),
        sample_var = "sample",
        weight = weight,
        cluster = cluster,
        parametric = parametric,
        foldname = foldname,
        crossfit = crossfit,
        crossfit_label = "Y",
        forest_opts = forest_args(500L, Yparameters),
        fixest_opts = Yparameters,
        x_names = NULL,
        x_prefix = "__xy",
        keep_x = FALSE,
        return_residual = TRUE,
        partial_out_y_fe = TRUE,
        fe_method = FE.method,
        fe_rounds = FE.rounds
      )
      note_iteration(Y_res_info, paste("outcome", restore_aliases(Y[k], alias_map)))

      ## Optional cleanup: keep Y.res, drop nuisance fitted value.
      data[, (yhat) := NULL]
    }

  } else {
    y_name_rhs <- Y
  }

  ##Check for onesided noncompliance
  ## Skipped entirely when has_FE = TRUE: this is a pooled/unconditional
  ## check (no FE, no X, no fitted quantities at all -- see
  ## test_one_sided_noncompliance()), so it can't see FE-localized
  ## noncompliance patterns and can misjudge a margin as trivially
  ## satisfied purely from cross-FE-group composition effects (a
  ## Simpson's-paradox-style aggregation bias), even though the surviving
  ## margins get scored by FE-aware machinery regardless. Below, both
  ## make_linear_blocks() and the KR block fall back to testing every
  ## margin directly (built from Zsup/Dsup) instead of filtering by os_res.
  if (has_margin_conditions && !has_FE) {
    if (is.null(Dbincol) || !(Dbincol %in% names(data))) {
      stop(
        "Internal error: one-sided margin conditions require `", paste0(D, ".bin"),
        "`, but binarized D was not created.",
        call. = FALSE
      )
    }

    if (has_block) {
      ## D differs between blocks, so the screen is run within each block.
      os_list <- lapply(blk_vals, function(b) {
        r <- test_one_sided_noncompliance(
          data = data[z_is_linear == FALSE & block == b],
          D = Dbincol,
          Z = Z,
          zmargin_var = margins
        )
        r$threshold[, block := b]
        r$exact[, block := b]
        r
      })
      os_res <- list(
        threshold = data.table::rbindlist(lapply(os_list, `[[`, "threshold"), use.names = TRUE, fill = TRUE),
        exact = data.table::rbindlist(lapply(os_list, `[[`, "exact"), use.names = TRUE, fill = TRUE)
      )
    } else {
      os_res <- test_one_sided_noncompliance(
        data = data[z_is_linear == FALSE],
        D = Dbincol,
        Z = Z,
        zmargin_var = margins
      )
    }

    osmargins <- margins

    ## KR and MW are exempt: under one-sided noncompliance some of their
    ## inequalities remain informative (KR screens os_res$exact; MW drops only
    ## the trivial equation, see the MW block below).
    if (
      nrow(os_res$threshold[one_sided == FALSE]) == 0 &&
      !any(c("KR", "MW") %in% condition)
    ) {
      stop(
        "One-sided noncompliance for all margins of Z and D - ",
        "all specified conditions are trivially satisfied."
      )
    }
  }

  ### ---------------------------------- #####
  ## Check for residual variation in Z
  ### ---------------------------------- #####

  byvars <- unique(c("sample", margins))
  byvars <- byvars[byvars %in% names(data)]

  z_col_work <- Z
  zhat_col <- zhat

  stopifnot(z_col_work %in% names(data))
  stopifnot(zhat_col %in% names(data))

  ## Common summaries
  data[, n_group := .N, by = byvars]

  data[
    ,
    nZ := data.table::uniqueN(.SD[[z_col_work]], na.rm = TRUE),
    by = byvars,
    .SDcols = z_col_work
  ]

  data[
    ,
    sdZ := stats::sd(.SD[[z_col_work]], na.rm = TRUE),
    by = byvars,
    .SDcols = z_col_work
  ]

  data[
    ,
    sd_res := stats::sd(.SD[[z_col_work]] - .SD[[zhat_col]], na.rm = TRUE),
    by = byvars,
    .SDcols = c(z_col_work, zhat_col)
  ]

  ## Initialize helper columns
  if (!("min_cell_Z" %in% names(data))) {
    data[, min_cell_Z := NA_integer_]
  }

  data[, bad_Z := FALSE]

  ## Continuous / linear raw-Z rows.
  ##
  ## Use raw z_is_linear here, not z_use_linear_score.
  ## z_use_linear_score is for score construction. This diagnostic is about
  ## whether the working Z has usable variation in the relevant sample ?? margin cell.
  if ("z_is_linear" %in% names(data)) {
    data[
      z_is_linear == TRUE,
      bad_Z := (
        n_group < min_n |
          is.na(sdZ) | sdZ == 0 |
          is.na(sd_res) | sd_res == 0
      ),
      by = byvars
    ]
  }

  ## Discrete / margin-Z rows.
  if (has_margin_conditions) {
    data[
      z_is_linear == FALSE,
      min_cell_Z := {
        ztab <- table(.SD[[z_col_work]], useNA = "no")
        if (length(ztab) == 0L) NA_integer_ else min(ztab)
      },
      by = byvars,
      .SDcols = z_col_work
    ]

    data[
      z_is_linear == FALSE,
      bad_Z := (
        n_group < min_n |
          nZ < 2 |
          is.na(min_cell_Z) | min_cell_Z < min_n |
          is.na(sd_res) | sd_res == 0
      ),
      by = byvars
    ]
  }

  ## If z_is_linear is absent for some reason, fall back to a generic residual-variation check.
  if (!("z_is_linear" %in% names(data))) {
    data[
      ,
      bad_Z := (
        n_group < min_n |
          is.na(sdZ) | sdZ == 0 |
          is.na(sd_res) | sd_res == 0
      ),
      by = byvars
    ]
  }

  if (length(margins) == 0L) {
    ## No margins: if any sample part fails, drop everything.
    drop_all <- data[, any(bad_Z, na.rm = TRUE)]

    if (isTRUE(drop_all)) {
      stop("At least one sample part has no residual variation in Z.")
    }

  } else {
    ## Identify margin cells where at least one sample part fails.
    bad_margins <- unique(
      data[bad_Z == TRUE, ..margins]
    )

    if (nrow(bad_margins) > 0L) {
      if (length(margins) == 1L) {
        msg <- paste(bad_margins[[margins]], collapse = ", ")
        message(
          "Dropping ", nrow(bad_margins),
          " margin cell(s) because at least one sample part has no usable variation in Z: ",
          msg
        )
      } else {
        bad_labels <- apply(bad_margins, 1L, function(r) {
          paste(paste(names(r), r, sep = "="), collapse = ", ")
        })

        message(
          "Dropping ", nrow(bad_margins),
          " margin cell(s) because at least one sample part has no usable variation in Z:\n",
          paste("  -", bad_labels, collapse = "\n")
        )
      }

      ## Anti-join on margins only: removes both sample parts.
      bad_margins[, drop_bad_Z__ := TRUE]

      data <- bad_margins[data, on = margins]
      data <- data[is.na(drop_bad_Z__)][, drop_bad_Z__ := NULL]
    }
  }

  helper_cols_Z <- intersect(
    c("n_group", "nZ", "sdZ", "sd_res", "min_cell_Z", "bad_Z"),
    names(data)
  )

  if (length(helper_cols_Z) > 0L) {
    data[, (helper_cols_Z) := NULL]
  }

  time=add_time(time, lbl_Z)

  #######STACK ACROSS MARGINS ##########


  # --------------------------------------------------
  # Build one unified condition index
  #   Generic columns:
  #     condition, linear, equation, zmargin, dval, yval, Avals
  # --------------------------------------------------

  idx_blocks <- list()

  ## helper for simple / AHS: builds exactly one representation of D/Z,
  ## selected by linearD/linearZ (no more mixing multiple representations
  ## of the same condition-type within one call).
  ## Z thresholds of one problem: with several instruments every block has its own.
  zm_of <- function(b = NULL) {
    if (is.null(b) || !isTRUE(.z_by_block)) return(Zsup[-1L])
    sort(unique(stats::na.omit(data[block == b][["zmargin"]])))
  }
  ## Applies the cell constructor `f(b)` once, or once per block with a `block` column.
  per_block <- function(f) {
    if (!has_block) return(f(NULL))
    data.table::rbindlist(lapply(blk_vals, function(b) {
      t_b <- f(b)
      if (ncol(t_b) == 0L) data.table::data.table(block = b) else t_b[, block := b]
    }), use.names = TRUE, fill = TRUE)
  }

  make_linear_blocks <- function(cond_name) {
    if (!linearD && !linearZ) {
      ## ordinary margins: binarized Z and binarized D
      if (has_FE) {
        ## os_res is not computed under FE (see the one-sided-noncompliance
        ## block above) -- test every margin directly instead of filtering.
        tmp <- per_block(function(b) {
          if (K > 2L && J > 2L) {
            data.table::CJ(zmargin = zm_of(b), dval = Dsup[-1L])
          } else if (K > 2L) {
            data.table::data.table(zmargin = zm_of(b))
          } else if (J > 2L) {
            data.table::data.table(dval = Dsup[-1L])
          } else {
            data.table::data.table()
          }
        })

      } else {
        if (!exists("os_res")) {
          stop("Internal error: ordinary margin rows require `os_res`, but it was not computed.",
               call. = FALSE)
        }

        tmp <- os_res$threshold[one_sided == FALSE]

        ## Every cell trivially satisfied (only reachable next to KR or MW):
        ## add no rows. Assigning `condition` to a table without columns
        ## below would otherwise create one.
        if (nrow(tmp) == 0L) return(NULL)

        keep <- intersect(c("zmargin", "dmargin", "block"), names(tmp))
        tmp <- tmp[, ..keep]

        if ("dmargin" %in% names(tmp)) {
          data.table::setnames(tmp, "dmargin", "dval")
        }

        ## If D is binary, dval is not a meaningful margin for simple/AHS-none.
        ## Missing dval will later be treated as threshold 1 only inside Q construction.
        if (J == 2L && "dval" %in% names(tmp)) {
          tmp[, dval := NULL]
        }

        ## If Z is binary, zmargin is not a meaningful margin.
        if (K == 2L && "zmargin" %in% names(tmp)) {
          tmp[, zmargin := NULL]
        }
      }

      tmp[, condition := cond_name]
      tmp[, linear := "none"]

    } else if (linearD && !linearZ) {
      ## linear in D, margin in Z
      tmp <- per_block(function(b) {
        if (K > 2L) data.table::data.table(zmargin = zm_of(b)) else data.table::data.table()
      })

      tmp[, condition := cond_name]
      tmp[, linear := "D"]

    } else if (!linearD && linearZ) {
      ## linear in Z, margin in D
      tmp <- per_block(function(b) {
        if (J > 2L) data.table::data.table(dval = Dsup[-1L]) else data.table::data.table()
      })

      tmp[, condition := cond_name]
      tmp[, linear := "Z"]

    } else {
      ## linear in both Z and D
      tmp <- per_block(function(b) data.table::data.table())

      tmp[, condition := cond_name]
      tmp[, linear := "DZ"]
    }

    tmp
  }

  # simple
  if ("simple" %in% condition) {
    idx_blocks[["simple"]] <- make_linear_blocks("simple")
  }

  # AHS
  if ("AHS" %in% condition) {
    idx_blocks[["AHS"]] <- make_linear_blocks("AHS")
  }

  # MW
  if ("MW" %in% condition) {
    ## Under fixed effects there is no one-sided screen (`os_res`), as for "KR": every cell is tested.
    if (!has_FE && !exists("os_res")) {
      stop("Internal error: MW margin rows require `os_res`, but it was not computed.", call. = FALSE)
    }

    {

    ## All cells, including one-sided ones: there only one equation is trivial.
    tmp <- if (has_FE) per_block(function(b) data.table::data.table(direction = "")) else os_res$threshold

    keep <- intersect(c("zmargin", "dmargin", "direction", "block"), names(tmp))
    tmp <- tmp[, ..keep]

    if ("dmargin" %in% names(tmp)) {
      data.table::setnames(tmp, "dmargin", "dval")
    }

    ## MW uses D.bin directly below. If D is binary, dval is not a meaningful
    ## MW margin and should not enter margin_index. With a multivalued D only the endpoint inequalities are
    ## tested: equation 1 is the one for D = the highest value (the cut D >= max of the one-sided screen),
    ## equation 0 the one for D = the lowest value (the cut D >= the second value), within block.
    mw_eq_done <- FALSE
    if (J == 2L && "dval" %in% names(tmp)) {
      tmp[, dval := NULL]
    } else if (J > 2L && "dval" %in% names(tmp)) {
      bl_ <- intersect("block", names(tmp))
      ## A block with a binary treatment has no dval (NA after the stacking of the blocks): both equations, as for binary D.
      tmp[, `:=`(dtop__ = suppressWarnings(max(dval, na.rm = TRUE)), dbot__ = suppressWarnings(min(dval, na.rm = TRUE))),
          by = eval(if (length(bl_)) bl_)]
      tmp <- data.table::rbindlist(list(
        tmp[is.na(dval) | dval == dtop__][, equation := 1L],
        tmp[is.na(dval) | dval == dbot__][, equation := 0L]
      ), use.names = TRUE)
      tmp[, c("dval", "dtop__", "dbot__") := NULL]
      mw_eq_done <- TRUE
    }

    ## If Z is binary, zmargin is not a meaningful MW margin.
    if (K == 2L && "zmargin" %in% names(tmp)) {
      tmp[, zmargin := NULL]
    }

    tmp[, condition := "MW"]

    if (!mw_eq_done) {
      eq_idx <- data.table::data.table(equation = 0:1, dummy__ = 1L)
      tmp[, dummy__ := 1L]

      tmp <- eq_idx[tmp, on = "dummy__", allow.cartesian = TRUE][
        , dummy__ := NULL
      ]
    }

    ## Without always-takers (D = 0 whenever Z = 0) the D = 1 inequality
    ## (equation 1) holds by construction; without never-takers the D = 0
    ## inequality (equation 0) does. The other one remains testable.
    tmp <- tmp[
      !(
        (direction == "Never-takers only"  & equation == 1L) |
          (direction == "Always-takers only" & equation == 0L)
      )
    ]
    tmp[, direction := NULL]

    idx_blocks[["MW"]] <- tmp
    } ## end binary D
  }

  # KR
  if ("KR" %in% condition) {
    if (has_FE) {
      ## os_res is not computed under FE (see the one-sided-noncompliance
      ## block above) -- test every margin directly instead of filtering.
      mk_tmp <- function(Ds, b = NULL) {
        if (K > 2L) data.table::CJ(zmargin = zm_of(b), dval = Ds) else data.table::data.table(dval = Ds)
      }
      tmp <- if (has_block) {
        data.table::rbindlist(lapply(blk_vals, function(b) {
          mk_tmp(sort(unique(data[block == b][[Dbincol]])), b)[, block := b]
        }))
      } else {
        mk_tmp(Dsup)
      }

    } else {
      tmp <- os_res$exact[trivial_exact == FALSE]

      keep <- intersect(c("zmargin", "dval", "dmargin", "block"), names(tmp))
      tmp <- tmp[, ..keep]

      if ("dmargin" %in% names(tmp)) {
        data.table::setnames(tmp, "dmargin", "dval")
      }

      ## If Z is binary, zmargin is not a meaningful KR margin.
      if (K == 2L && "zmargin" %in% names(tmp)) {
        tmp[, zmargin := NULL]
      }
    }

    tmp[, condition := "KR"]

    ## The sets A for the support (Dsup, Ysup) of one problem; with `block` it is
    ## run once per block on that block's own supports.
    make_A_idx <- function(Dsup, Ysup) {
    if (learned_kr) {
      ## One learned set per treatment value (see the KR Q block): `learned` builds Q from the row's own-half
      ## out-of-bag set, `learned_test` from the opposite half's, for the held-out stage; `fs` is the full-outcome-set
      ## first-stage row.
      ## The outflow rows are needed only at interior values and positive cutoffs; the endpoints have one side each.
      return(data.table::rbindlist(lapply(Dsup, function(dv) data.table::rbindlist(lapply(cut_levels, function(q) {
        two_here <- learned_two && dv != min(Dsup) && dv != max(Dsup) && (set_cutoff > 0 || q > 0)
        yv <- c("learned", "learned_test", if (two_here) c("learned_out", "learned_out_test"),
                if (include.firststage && dv != max(Dsup)) "fs")
        out <- data.table::data.table(dval = dv, yval = yv, Avals = rep(list(NA_integer_), length(yv)))
        if (!is.null(set_quantiles)) out[, cutoff := q]
        out
      })))))
    }
    L <- length(Ysup)
    A_specs <- list()

    for (dv in Dsup) {
      is_lo <- dv == min(Dsup)
      is_hi <- dv == max(Dsup)
      singles <- all_subsets(Ysup, min_size = 1L, max_size = 1L)
      compls  <- if (L >= 2L) lapply(Ysup, function(y) setdiff(Ysup, y)) else list()

      if (sets == "all") {
        ## every proper subset at every treatment value
        A_list <- if (is_hi && L < 2L) list() else all_subsets(Ysup, min_size = 1L, max_size = L)

      } else if (is_lo) {
        ## "minimal" and "singletons": Q = -1(Y in {y}, D = dmin), as in LATEtest Q0
        A_list <- singles

      } else if (is_hi) {
        ## "minimal" and "singletons": complements of singletons, as in LATEtest Q1
        ## (Q = D - 1(Y in A, D = dmax) = 1(D = dmax, Y notin A))
        A_list <- compls

      } else if (sets == "minimal") {
        ## interior values: every subset is needed for sharpness
        A_list <- all_subsets(Ysup, min_size = 1L, max_size = L)

      } else {
        ## "singletons", interior values: each singleton and its complement
        A_list <- unique(c(singles, compls))
      }

      ## The full outcome set at dv is the first-stage condition at the next
      ## threshold: one per threshold, at every value but the highest, and only
      ## here, so that `sets` does not change which first stages are tested.
      if (L > 1L) {
        A_list <- A_list[lengths(A_list) < L]
        if (include.firststage && dv != max(Dsup)) A_list <- c(A_list, list(Ysup))
      }

      if (length(A_list)) {
        A_specs[[as.character(dv)]] <- data.table::rbindlist(
          lapply(A_list, function(a) {
            lbl <- paste0("{", paste(if (is.null(Ylabels)) a else Ylabels[as.character(a)], collapse = ","), "}")
            data.table::data.table(
              dval = dv,
              yval = lbl,
              Avals = list(a)
            )
          }),
          use.names = TRUE,
          fill = TRUE
        )
      }
    }

    data.table::rbindlist(A_specs, use.names = TRUE, fill = TRUE)
    } ## end make_A_idx()

    if (!include.firststage && !"simple" %in% condition && is.null(kr_sums) && !learned_kr) {
      kr_values <- if (has_block) {
        max(vapply(blk_vals, function(b) data.table::uniqueN(data[block == b][[Dbincol]]), integer(1L)))
      } else data.table::uniqueN(data[[Dbincol]])
      if (kr_values >= 4L) {
        warning("include.firststage = FALSE and `condition` does not contain \"simple\": with four or more treatment values ",
                "the first stages at the interior thresholds are then not tested, and the KR conditions are not sharp.", call. = FALSE)
      }
    }

    ## sets = "singletons" omits the interior sets that are neither a singleton nor the complement of one, which are
    ## needed for sharpness with a multivalued treatment (an interior value) and four or more outcome values.
    if (identical(sets, "singletons") && !learned_kr && is.null(kr_sums)) {
      nuniq <- function(col) if (has_block) max(vapply(blk_vals, function(b) data.table::uniqueN(data[block == b][[col]]), integer(1L))) else data.table::uniqueN(data[[col]])
      if (nuniq(Dbincol) >= 3L && nuniq(Ybincol) >= 4L) {
        warning("sets = \"singletons\" with a multivalued treatment and four or more outcome values omits the interior sets that ",
                "are neither a singleton nor the complement of one, so the KR conditions are not sharp; use sets = \"minimal\" or \"all\" ",
                "or \"learned\" for a sharp test.", call. = FALSE)
      }
    }

    if (!is.null(kr_sums)) {
      ## seqtest()'s FSDY/FSSY: one summed cell per row of kr_sums, Q = 1{D = max, W = w_hi} - 1{D = min, W = w_lo}.
      ## Every row gets the constant dval = max(Dsup), so dval is not a margin; yval is the label.
      if (length(Dsup) != 2L) stop("`kr_sums` requires a binary treatment.", call. = FALSE)
      tmp <- unique(data.table::copy(tmp)[, dval := max(Dsup)])
      A_idx <- data.table::data.table(dval = max(Dsup), yval = as.character(kr_sums$label),
                                      Avals = as.list(seq_len(nrow(kr_sums))),
                                      sum_hi = kr_sums$w_hi, sum_lo = kr_sums$w_lo)
      tmp <- A_idx[tmp, on = "dval", allow.cartesian = TRUE]
    } else if (has_block) {
      A_idx <- data.table::rbindlist(lapply(blk_vals, function(b) {
        db <- data[block == b]
        a <- make_A_idx(sort(unique(db[[Dbincol]])), if (learned_kr) NULL else sort(unique(db[[Ybincol]])))
        if (nrow(a) > 0L) a[, block := b]
        a
      }), use.names = TRUE, fill = TRUE)
      tmp <- A_idx[tmp, on = c("block", "dval"), allow.cartesian = TRUE]
    } else {
      A_idx <- make_A_idx(Dsup, Ysup)
      tmp <- A_idx[tmp, on = "dval", allow.cartesian = TRUE]
    }

    idx_blocks[["KR"]] <- tmp
  }

  margin_index <- data.table::rbindlist(idx_blocks, use.names = TRUE, fill = TRUE)

  # Drop columns with no substantive variation in the margin index itself.
  # This prevents variables like linear = "none" only from becoming margins
  # later. `dval` is excluded unconditionally (not just when kr_sums is set):
  # whenever it exists in margin_index at all, the KR/MW Q-construction code
  # below references data[["dval"]] by name unconditionally (e.g. dval ==
  # dmin__), even for a margin_index with only one surviving dval value --
  # which happens whenever the one-sided-noncompliance screen leaves only a
  # single non-trivial treatment margin (observed with Bergquist2020: all
  # interior thresholds one-sided, only the minimum D value survives).
  # Dropping it there would silently remove a column the rest of the function
  # still assumes exists, instead of a harmless margin-dimension prune. The
  # same holds for `equation`, which the MW Q construction reads even when
  # one-sided noncompliance leaves a single equation.
  drop_nonvarying_index_cols <- function(mi,
                                         always_keep = "condition",
                                         exclude = c("Avals", "sum_hi", "sum_lo", "dval", "equation")) {
    drop_cols <- setdiff(names(mi), c(always_keep, exclude))

    for (cc in drop_cols) {
      x <- mi[[cc]]
      n_nonmiss <- data.table::uniqueN(x, na.rm = TRUE)

      ## Drop if zero or one actual non-missing value.
      ## NA versus one real value is not treated as meaningful margin variation.
      ## `zmargin` is also the key that restricts a cell to the rows of its own
      ## instrument contrast, so a single value is kept: the other contrasts may
      ## have been screened out as trivially satisfied.
      if (n_nonmiss == 0L || (n_nonmiss == 1L && cc != "zmargin")) {
        mi[, (cc) := NULL]
      }
    }

    mi
  }

  margin_index <- drop_nonvarying_index_cols(margin_index, always_keep = c("condition", if (has_block) "block"))



  nonredundant_margin_cols <- function(margin_index,
                                       data,
                                       exclude = c("Avals", "sum_hi", "sum_lo", "rowid", "join_dummy__")) {
    cand <- intersect(names(margin_index), names(data))
    cand <- setdiff(cand, exclude)

    cand[vapply(cand, function(cc) {
      x <- data[[cc]]

      ## Keep only if there are at least two actual non-missing values.
      ## NA versus one real value is not treated as meaningful variation.
      data.table::uniqueN(x, na.rm = TRUE) >= 2L
    }, logical(1))]
  }

  ## A block that ends up with no usable cells signals this condition. With
  ## stack = TRUE it is an ordinary error (as before); with stack = FALSE the
  ## block is skipped with a warning and ivtest() only stops if no block survives.
  stop_empty_block <- function(..., call. = FALSE) {
    stop(structure(
      class = c("ivtest_empty_block", "error", "condition"),
      list(message = paste0(...), call = NULL)
    ))
  }

  ## ------------------------------------------------------------------
  ## Everything from here to the end of the forest/CART/global test is run on
  ## (data, margin_index) as a unit. stack = TRUE: once, on the full margin
  ## index crossed with the data. stack = FALSE: once per block of
  ## margin_index rows (see the loop after the function).
  ## ------------------------------------------------------------------
  run_block <- function(data, margin_index, defer_selection = FALSE) {

  # --------------------------------------------------
  # Cross with zmargin-stacked data
  # --------------------------------------------------

  mi <- data.table::copy(margin_index)

  ## With `block`, each cell only uses the rows of its own block.
  blk_key <- if (has_block) "block" else NULL

  if (isTRUE(memcheck)) check_cross_memory(data, mi, c(if ("zmargin" %in% names(data) && "zmargin" %in% names(mi)) "zmargin", blk_key), stack)

  if ("zmargin" %in% names(data) && "zmargin" %in% names(mi)) {
    ## Make sure both join columns have the same type.
    data[, zmargin := as.numeric(zmargin)]
    mi[, zmargin := as.numeric(zmargin)]

    data <- mi[
      data,
      on = c("zmargin", blk_key),
      allow.cartesian = TRUE
    ]

  } else {
    data[, join_dummy__ := 1L]
    mi[, join_dummy__ := 1L]

    data <- mi[
      data,
      on = c("join_dummy__", blk_key),
      allow.cartesian = TRUE
    ]

    data[, join_dummy__ := NULL]
  }

  ## Rows without any cell (all cells of their instrument contrast or block
  ## screened out) are dropped.
  data <- data[!is.na(condition)]

  # --------------------------------------------------
  # Define margin variables
  # --------------------------------------------------

  margins <- nonredundant_margin_cols(margin_index, data)

  ## ------------------------------------------------------------
  ## Drop margin cells with too few observations/clusters
  ## in either sample half
  ## ------------------------------------------------------------

  byvars <- c("sample", margins)

  if (!is.null(cluster)) {
    cell_size <- data[, .(
      n_obs = .N,
      n_clusters = data.table::uniqueN(.SD[[cluster]], na.rm = TRUE)
    ), by = byvars, .SDcols = cluster]
  } else {
    cell_size <- data[, .(
      n_obs = .N,
      n_clusters = .N
    ), by = byvars]
  }

  cell_size[, bad_size := n_obs < minsize | n_clusters < minsize]

  if (length(margins) == 0L) {
    if (cell_size[, any(bad_size)]) {
      warning(
        "Dropping all rows because at least one sample half has ",
        "fewer than minsize observations or clusters. ",
        "minsize = ", minsize,
        call. = FALSE
      )

      data <- data[0]

      if (exists("margin_index")) {
        margin_index <- margin_index[0]
      }
    }

  } else {
    bad_margins <- unique(cell_size[bad_size == TRUE, ..margins])

    if (nrow(bad_margins) > 0L) {
      bad_labels <- apply(bad_margins, 1L, function(r) {
        paste(paste(names(r), r, sep = "="), collapse = ", ")
      })

      warning(
        "Dropping ", nrow(bad_margins),
        " margin cell(s) because at least one sample half has ",
        "fewer than minsize observations or clusters. ",
        "minsize = ", minsize, ".\n",
        paste("  -", bad_labels, collapse = "\n"),
        call. = FALSE
      )

      bad_margins[, drop_bad_size__ := TRUE]

      data <- bad_margins[data, on = margins]
      data <- data[is.na(drop_bad_size__)][, drop_bad_size__ := NULL]

      if (exists("margin_index")) {
        margin_index <- bad_margins[margin_index, on = margins]
        margin_index <- margin_index[is.na(drop_bad_size__)][, drop_bad_size__ := NULL]
      }
    }
  }

  if (nrow(data) == 0L) {
    stop_empty_block(
      "No remaining margin cells after minsize screening. ",
      "At least one sample half had fewer than minsize observations or clusters.",
      call. = FALSE
    )
  }


  # --------------------------------------------------
  # Create Q by condition
  # --------------------------------------------------

  Dcol <- Dbincol
  Ycol <- Ybincol
  Zcol <- Z

  data[, Q := NA_real_]

  linear_conditions <- c("simple", "AHS")

  is_linear_condition <- data[["condition"]] %in% linear_conditions
  is_MW <- data[["condition"]] == "MW"
  is_KR <- data[["condition"]] == "KR"

  if (!is.null(Dcol) && Dcol %in% names(data)) {
    Dvals__ <- sort(unique(stats::na.omit(data[[Dcol]])))
    D_is_binary__ <- length(Dvals__) <= 2L && all(Dvals__ %in% c(0, 1))
  } else {
    D_is_binary__ <- FALSE
  }


  # ---------------- simple / AHS: linear-D Q ----------------
  # Rows from a linear-eligible condition get raw D iff linearD = TRUE
  # (a single global choice -- no more per-row reconciliation needed).

  linear_D_rows <- is_linear_condition & linearD

  if (any(linear_D_rows)) {
    stopifnot(!is.null(Dname), Dname %in% names(data))

    data[
      linear_D_rows,
      Q := as.numeric(get(Dname))
    ]
  }


  # ---------------- simple / AHS: binarized-D Q ----------------
  # These are rows where Q should be 1(D >= dval).

  binarized_rows <- is_linear_condition & !linearD

  if (any(binarized_rows)) {
    stopifnot(!is.null(Dcol), Dcol %in% names(data))
    data[, dval_Q__ := NA_real_]

    if ("dval" %in% names(data)) {
      data[
        binarized_rows,
        dval_Q__ := as.numeric(dval)
      ]
    }

    if (D_is_binary__) {
      data[
        binarized_rows & is.na(dval_Q__),
        dval_Q__ := 1
      ]
    }

    if (any(is.na(data[binarized_rows, dval_Q__]))) {
      bad <- data[
        binarized_rows & is.na(dval_Q__),
        .N,
        by = intersect(
          c("condition", "linear", "dval", "zmargin", "yval", "equation"),
          names(data)
        )
      ]

      print(bad)

      stop(
        "dval is missing in rows that need binarized Q. ",
        "Because D is not binary, the margin index must provide dval for ",
        "ordinary simple/AHS rows with linearD = FALSE.",
        call. = FALSE
      )
    }

    data[
      binarized_rows,
      Q := as.numeric(get(Dcol) >= dval_Q__)
    ]

    data[, dval_Q__ := NULL]
  }

  # ---------------- MW ----------------

  if (any(is_MW)) {
    stopifnot(!is.null(Dcol), Dcol %in% names(data))
    stopifnot(!is.null(Zcol), Zcol %in% names(data))
    stopifnot(zhat %in% names(data))
    stopifnot("equation" %in% names(data))

    ## MW's Q statistic uses Z.hat directly as a propensity weight, with no
    ## other route through make_scores_vec()'s AIPW-branch clip/validation
    ## (simple/KR/AHS get that protection; MW previously had none at all).
    ## Apply the same hard-stop/clip-and-warn helper here.
    if (!mw_fwl) data[
      condition == "MW",
      (zhat) := validate_and_clip(
        get(zhat),
        hard_lower = 0, hard_upper = 1,
        floor = aipw.clip, ceiling = 1 - aipw.clip,
        label = "propensity e(X) for MW rows"
      )
    ]

    ## Binary D only: the pointwise MW scores.
    is_MW_bin <- is_MW

    ## Scores are the plain IPW contrast ipw = Z/e - (1-Z)/(1-e) times a pseudo-outcome,
    ## so E[score | X, W] is the local (Z-induced) density change and `target` applies as
    ## for the other conditions: target = "all" averages the local effects with equal
    ## weights, target = "overlap" weights them by e(1-e) (see w_eff below).
    ipw__ <- if (!mw_fwl) data[[Zcol]] / data[[zhat]] - (1 - data[[Zcol]]) / (1 - data[[zhat]])

    ## mw_fwl: (Z - e), divided by the cell's mean squared instrument residual, a positive constant that puts the
    ## estimate on the scale of the overlap-weighted contrast (the slope of the pseudo-outcome on Z).
    if (mw_fwl) {
      by_h <- unique(c("sample", margins))
      dt_h <- data[, by_h, with = FALSE]
      dt_h[, `:=`(
        r_ = data[[Zcol]] - data[[zhat]],
        w_ = if (!is.null(weight)) as.numeric(data[[weight]]) else 1,
        mw_ = is_MW,
        i_ = .I
      )]
      dt_h[!is.finite(w_) | w_ < 0 | !is.finite(r_), `:=`(w_ = 0, r_ = 0)]
      nrm <- dt_h[mw_ == TRUE, .(v = ksum(w_ * r_^2) / ksum(w_), i_ = i_), by = by_h]
      ipw__ <- rep(NA_real_, nrow(data))
      ipw__[nrm$i_] <- (data[[Zcol]][nrm$i_] - data[[zhat]][nrm$i_]) / ifelse(is.finite(nrm$v) & nrm$v > 0, nrm$v, 1)
    }

    ## Hajek: normalize each arm's inverse-probability weight to average 1
    ## within sample x margin cell (MW rows only), i.e.
    ## Z/(e*a1) - (1-Z)/((1-e)*a0). Cells with a non-positive normalizer keep
    ## the raw weights.
    if (!mw_fwl && identical(stab_mode, "hajek")) {
      by_h <- unique(c("sample", margins))
      dt_h <- data[, by_h, with = FALSE]
      dt_h[, `:=`(
        r1_ = data[[Zcol]] / data[[zhat]],
        r0_ = (1 - data[[Zcol]]) / (1 - data[[zhat]]),
        w_ = if (!is.null(weight)) as.numeric(data[[weight]]) else 1,
        mw_ = is_MW,
        i_ = .I
      )]
      dt_h[!is.finite(w_) | w_ < 0, w_ := 0]
      nrm <- dt_h[mw_ == TRUE, .(
        a1 = ksum(w_ * r1_) / ksum(w_), a0 = ksum(w_ * r0_) / ksum(w_), i_ = i_
      ), by = by_h]
      nrm <- nrm[is.finite(a1) & is.finite(a0) & a1 > 0 & a0 > 0]
      ipw__[nrm$i_] <- (data[[Zcol]][nrm$i_] / data[[zhat]][nrm$i_]) / nrm$a1 -
        ((1 - data[[Zcol]][nrm$i_]) / (1 - data[[zhat]][nrm$i_])) / nrm$a0
    }

    ## Equation 1 is the inequality for D = the highest value, equation 0 the one for D = the lowest value (within block).
    ## For a binary D these are D and 1 - D; for a multivalued D only the endpoints are tested.
    d_ <- as.numeric(data[[Dcol]])
    if (has_block) {
      d_hi_ <- stats::ave(d_, data[["block"]], FUN = function(x) max(x, na.rm = TRUE))
      d_lo_ <- stats::ave(d_, data[["block"]], FUN = function(x) min(x, na.rm = TRUE))
    } else {
      d_hi_ <- max(d_, na.rm = TRUE)
      d_lo_ <- min(d_, na.rm = TRUE)
    }
    d_top_ <- as.numeric(d_ == d_hi_)
    d_bot_ <- as.numeric(d_ == d_lo_)
    data[
      is_MW_bin,
      Q := (equation * d_top_[is_MW_bin] - (1 - equation) * d_bot_[is_MW_bin]) * ipw__[is_MW_bin]
    ]

  }

  # ---------------- KR ----------------

  if (any(is_KR)) {
    stopifnot("dval" %in% names(data))
    stopifnot("yval" %in% names(data))
    stopifnot("Avals" %in% names(data))
    stopifnot(!is.null(Dcol), Dcol %in% names(data))
    stopifnot(Ycol %in% names(data))

    ## With `block`, the lowest treatment value is that of the row's own block.
    data[, dmin__ := min(get(Dcol), na.rm = TRUE), by = eval(if (has_block) "block")]
    kr_by <- c("dval", "yval", if (has_block) "block")

    if (learned_kr) {
      ## sets = "learned": for each treatment value m the outcome set is A_m = {ghat_m(Y, X) > mw_cutoff}, where
      ## ghat_m(y, x) estimates the Z-induced change in the mass at (D = m, Y = y) given x: a regression forest of
      ## 1{D = m} (Z - e)/v on (Y, X), fitted within each sample half. Q is the usual KR pseudo-outcome with 1{Y in A}
      ## replaced by 1{ghat > cutoff}. Rows `learned` use the row's own-half out-of-bag ghat (sorting/search stage),
      ## rows `learned_test` the opposite half's ghat (held-out stage); `fs` is the first stage (full set). Any
      ## set learned on the other half gives a valid KR moment, so ghat only affects power.
      e_ <- as.numeric(data[[zhat]]); z_ <- as.numeric(data[[Zcol]])
      v_pt <- e_ * (1 - e_)
      if (has_FE || any(!is.finite(v_pt) | e_ <= 0 | e_ >= 1)) {
        by_v <- unique(c("sample", margins))
        dv_ <- data[, by_v, with = FALSE]
        dv_[, r2_ := (z_ - e_)^2]
        v_pt <- dv_[, r2_ := mean(r2_[is.finite(r2_)]), by = by_v][["r2_"]]
      }
      ipw_kr <- (z_ - e_) / pmax(v_pt, 0.01)
      ## experimental (sim): under target = "overlap" regress the undivided instrument residual
      if (identical(target, "overlap") && isTRUE(ivt_getOption("ivtest.learned_overlap_target"))) ipw_kr <- z_ - e_

      i_lrn <- which(data$condition == "KR" & data$yval == "learned")
      i_tst <- which(data$condition == "KR" & data$yval == "learned_test")
      data[, s_m__ := NA_real_]
      ## experimental (sim): pool the target over the treatment values within `w` ranks of m (smooths g_m across thin cells;
      ## the set stays valid, only its estimate changes)
      w_pool <- as.integer(ivt_getOption("ivtest.learned_window", 0L))
      if (w_pool > 0L) {
        rk_D <- match(data[[Dcol]][i_lrn], Dsup); rk_m <- match(data$dval[i_lrn], Dsup)
        s_ind <- as.numeric(abs(rk_D - rk_m) <= w_pool)
      } else s_ind <- as.numeric(data[[Dcol]][i_lrn] == data$dval[i_lrn])
      data.table::set(data, i = i_lrn, j = "s_m__", value = s_ind * ipw_kr[i_lrn])
      ## one ghat forest per treatment value: fit on the rows of the first cutoff level and copy to the others
      i_fit <- if (!"cutoff" %in% names(data)) i_lrn else i_lrn[data$cutoff[i_lrn] == cut_levels[1L]]
      ## experimental (sim): one forest per margin cell with the treatment value (its rank) as a feature, instead of
      ## one forest per treatment value; the forest chooses where to pool neighbouring values. A unit appears once per
      ## value, so its rows are clustered (own id unless the user clusters) to keep out-of-bag predictions honest.
      stack_g <- isTRUE(ivt_getOption("ivtest.learned_stack"))
      if (stack_g) {
        data[, dval_rk__ := match(dval, Dsup)]
        if (is.null(cluster)) data[, cl_id__ := id_]
      }
      fit_models(
        DT = data,
        i = i_fit,
        forest_type = "regression",
        y_name = "s_m__",
        x_names = null_if_empty(c(X_forest, y_name_rhs, if (stack_g) "dval_rk__")),
        folds = if ("C" %in% crossfit) foldname else NULL,
        margins = if (stack_g) setdiff(margins, c("dval", "yval", "cutoff")) else setdiff(margins, "cutoff"),
        weight_name = weight,
        cluster_name = if (stack_g && is.null(cluster)) "cl_id__" else cluster,
        forest_opts = forest_args(2000L, Gparameters),
        shrink = FALSE
      )
      if (stack_g) data[, c("dval_rk__", if (is.null(cluster)) "cl_id__") := NULL]
      g_ <- rep(NA_real_, nrow(data))
      keycols <- intersect(c("id_", "dval", "zmargin", "block"), names(data))
      kk <- do.call(paste, c(lapply(keycols, function(cc) data[[cc]]), sep = "\r"))
      m_fit <- i_fit[match(kk[i_lrn], kk[i_fit])]
      g_[i_lrn] <- data[["pred"]][m_fit]
      lvl <- if (is.null(set_quantiles)) rep(0, nrow(data)) else if ("cutoff" %in% names(data)) data[["cutoff"]] else rep(cut_levels[1L], nrow(data))
      kl <- paste(kk, lvl, sep = "\r")
      g_[i_tst] <- data[["pred_o"]][m_fit][match(kl[i_tst], kl[i_lrn])]
      data[, s_m__ := NULL]

      ## Thresholds. Rows of one half are used with their own ghat when that half is searched, and with the other
      ## half's ghat when it is held out, so the latter take their threshold from the other half. No held-out data
      ## enter a threshold.
      thr_in <- thr_out <- rep(mw_cutoff, nrow(data))
      if (!is.null(set_quantiles)) {
        cell <- do.call(paste, c(lapply(intersect(c("dval", "zmargin", "block"), names(data)), function(cc) data[[cc]]), sep = "\r"))
        smp <- as.character(data[["sample"]])
        halves <- unique(smp[i_lrn])
        stopifnot(length(halves) == 2L)
        tr <- data.table::data.table(cell = cell[i_lrn], smp = smp[i_lrn], lvl = lvl[i_lrn], g = g_[i_lrn])
        qpos <- function(x, q) { x <- x[is.finite(x) & x > 0]; if (q == 0 || !length(x)) 0 else unname(stats::quantile(x, q)) }
        th <- tr[, list(tin = qpos(g, lvl[1L]), tout = qpos(-g, lvl[1L])), by = list(cell, smp, lvl)]
        key_th <- paste(th$cell, th$smp, th$lvl, sep = "\r")
        set_thr <- function(i, from) {
          m <- match(paste(cell[i], from, lvl[i], sep = "\r"), key_th)
          thr_in[i] <<- th$tin[m]
          thr_out[i] <<- th$tout[m]
        }
        other <- ifelse(smp == halves[1L], halves[2L], halves[1L])
        set_thr(i_lrn, smp[i_lrn])
        set_thr(i_tst, other[i_tst])
      }

      Dv <- data[[Dcol]]; dvv <- data[["dval"]]
      inset <- as.numeric(g_ > thr_in)
      q_set <- ifelse(dvv == data$dmin__, -as.numeric(Dv == dvv) * inset,
                      as.numeric(Dv >= dvv) - as.numeric(Dv == dvv) * inset)
      q_out <- as.numeric(Dv > dvv) + as.numeric(Dv == dvv) * as.numeric(g_ < -thr_out)
      if (learned_two) {
        ## at a positive cutoff the top value's single row is the outflow form
        top__ <- which(dvv == max(Dv, na.rm = TRUE) & (thr_out > 0 | (lvl > 0)))
        q_set[top__] <- q_out[top__]
        i_out <- which(data$condition == "KR" & data$yval == "learned_out")
        i_outt <- which(data$condition == "KR" & data$yval == "learned_out_test")
        if (length(i_out)) {
          g_[i_out] <- g_[i_lrn][match(kl[i_out], kl[i_lrn])]
          g_[i_outt] <- g_[i_tst][match(kl[i_outt], kl[i_tst])]
          set_thr_ok <- !is.null(set_quantiles)
          if (set_thr_ok) { set_thr(i_out, smp[i_out]); set_thr(i_outt, other[i_outt]) }
          q_out <- as.numeric(Dv > dvv) + as.numeric(Dv == dvv) * as.numeric(g_ < -thr_out)
          data.table::set(data, i = c(i_out, i_outt), j = "Q", value = q_out[c(i_out, i_outt)])
        }
      }
      q_fs <- ifelse(dvv == data$dmin__, -as.numeric(Dv == dvv), as.numeric(Dv > dvv))
      data.table::set(data, i = c(i_lrn, i_tst), j = "Q", value = q_set[c(i_lrn, i_tst)])
      i_fs <- which(data$condition == "KR" & data$yval == "fs")
      if (length(i_fs)) data.table::set(data, i = i_fs, j = "Q", value = q_fs[i_fs])
    } else if (!is.null(kr_sums)) {
      ## summed cells (FSDY/FSSY): sum of the Q of two KR rows
      data[
        condition == "KR",
        Q := as.numeric(get(Dcol) == dval & get(Ycol) == sum_hi[1L]) -
          as.numeric(get(Dcol) == dmin__ & get(Ycol) == sum_lo[1L]),
        by = kr_by
      ]
    } else {
      data[
        condition == "KR" & dval == dmin__,
        Q := -as.numeric(get(Ycol) %in% Avals[[1L]] & get(Dcol) == dval),
        by = kr_by
      ]

      data[
        condition == "KR" & dval > dmin__,
        Q := as.numeric(get(Dcol) >= dval) -
          as.numeric(get(Ycol) %in% Avals[[1L]] & get(Dcol) == dval),
        by = kr_by
      ]
    }
    ## Dcut.slack: add each row's slack pseudo-outcome (that of both cells for summed rows), which relaxes the
    ## inequality by the most coarsening bias that the reference first stages allow (see dslack_S()).
    if (slack_on) {
      ## First-stage rows (the set holds every outcome value) need no slack: the
      ## binned first stage is nonnegative under monotonicity in the reference bins.
      if (is.null(kr_sums)) {
        if (learned_kr) data[, first_stage__ := (condition == "KR" & yval == "fs")]
        else data[condition == "KR", first_stage__ := all(get(Ycol) %in% Avals[[1L]]), by = kr_by]
        data[condition == "KR" & first_stage__ == FALSE, Q := Q + dslack_S(D.ref__, dval, slack_lut)]
        data[, first_stage__ := NULL]
      } else {
        data[condition == "KR", Q := Q + dslack_S(D.ref__, dval, slack_lut)]
      }
      if (!is.null(kr_sums)) data[condition == "KR", Q := Q + dslack_S(D.ref__, dmin__, slack_lut)]
    }
    data[, dmin__ := NULL]
  }

  # ---------------- sanity check ----------------

  if (any(is.na(data$Q))) {
    bad_Q <- unique(data[
      is.na(Q),
      intersect(
        c("condition", "linear", "equation", "zmargin", "dval", "yval"),
        names(data)
      ),
      with = FALSE
    ])

    print(bad_Q)

    stop("Some rows still have missing Q.", call. = FALSE)
  }

  ## ---------------- pre-check: drop cells with no variation in Q ----------------
  ## Checked here, before Q.hat is ever fit -- not just later, on the
  ## residual Q - Q.hat (see the bad_Q block further below). A cell with a
  ## completely constant Q carries no information for any downstream test,
  ## parametric or not, but under parametric = TRUE specifically feols()
  ## hard-errors trying to fit Q ~ X against a constant dependent variable,
  ## instead of the (still uninformative, but non-crashing) fit a forest
  ## would produce under parametric = FALSE. Screening it out up front makes
  ## both paths behave the same way instead of one of them crashing. Mirrors
  ## the later bad_Q block's own convention exactly (same "at least one
  ## sample part" grouping/wording, same drop-the-whole-margin-cell
  ## behavior), just applied to Q itself instead of its residual, before
  ## nuisance fitting instead of after.
  byvars_preQ <- c("sample", margins)
  data[, nQ_preQ := data.table::uniqueN(Q, na.rm = TRUE), by = byvars_preQ]
  data[, bad_preQ__ := nQ_preQ < 2L]

  res_preQ <- drop_bad_margin_cells(
    data = data,
    margins = margins,
    bad_col = "bad_preQ__",
    context = ", before nuisance fitting",
    margin_index = if (exists("margin_index")) margin_index else NULL
  )
  data <- res_preQ$data
  if (exists("margin_index")) margin_index <- res_preQ$margin_index

  data[, c("nQ_preQ", "bad_preQ__") := NULL]

  if (nrow(data) == 0L) {
    stop_empty_block(
      "No remaining variation in Q for any margins. ",
      "Likely identification issue -- does X perfectly explain Z or D?",
      call. = FALSE
    )
  }

  time=rbind(time,"Stack data across margins"=proc.time())

  ## Estimate Q.hat after Q has been constructed
  data[, Q.hat := NA_real_]

  ## MW rows get no Q.hat fit at all -- MW's own score is assigned directly
  ## from Z.hat (see the MW Q block above) and never reads Q.hat, so fitting
  ## one would be pure wasted computation, and it would wrongly cost MW's
  ## test statistic degrees of freedom via x_rank_vars for a fit it never
  ## uses. Q.hat stays NA_real_ for MW rows (never consumed downstream:
  ## Q_needs_resid excludes MW from the sd_resQ check below, and MW's own
  ## scoring doesn't touch Q.hat).
  i_base <- which(!data$condition %in% c("MW", "AHS"))
  i_yres <- which(data$condition %in% c("AHS"))

  ## Rows with ordinary Q nuisance: Q ~ fml.Q | FE
  if (length(i_base)) {
    Q_hat_base <- estimate_conditional_mean(
      DT = data,
      y_name = "Q",
      x_expr = X_expr_Q,
      fe_expr = FE_expr,
      out_hat = "Q.hat",

      by = margins,
      sample_var = "sample",

      weight = weight,
      cluster = cluster,
      parametric = parametric,
      foldname = foldname,
      crossfit = crossfit,
      crossfit_label = "Q",

      forest_opts = forest_args(500L, Qparameters),
      fixest_opts = Qparameters,

      ## Reuse X_forest_info's FE-residualized columns when X_expr_Q is the
      ## same formula (and fixest_opts) as the main one -- see
      ## X_names_reuse_for_Q above. Otherwise let the wrapper build its own.
      x_names = X_names_reuse_for_Q,
      x_prefix = "__xq",

      keep_x = TRUE,
      return_residual = FALSE,
      partial_out_y_fe = TRUE,
      i = i_base,
      progress_title = step_bar(lbl_Q),
      fe_method = FE.method,
      fe_rounds = FE.rounds
    )
    note_iteration(Q_hat_base, "Q")
  }

  if (length(i_yres)) {
    X_expr_Q_yres <- Reduce(append_to_x_expr, y_name_rhs, X_expr_Q)

    ## If parametric = FALSE and you already have X_Q, you can pass
    ## c(X_Q, y_name_rhs). If not, let wrapper build from X_expr_Q_yres.
    x_names_yres <- NULL
    if (!isTRUE(parametric) && exists("X_Q", inherits = FALSE) && !is.null(X_Q)) {
      x_names_yres <- null_if_empty(c(X_Q, y_name_rhs))
    }

    Q_hat_yres <- estimate_conditional_mean(
      DT = data,
      y_name = "Q",
      x_expr = X_expr_Q_yres,
      fe_expr = FE_expr,
      out_hat = "Q.hat",

      by = margins,
      sample_var = "sample",

      weight = weight,
      cluster = cluster,
      parametric = parametric,
      foldname = foldname,
      crossfit = crossfit,
      crossfit_label = "Q",

      forest_opts = forest_args(500L, Qparameters),
      fixest_opts = Qparameters,

      x_names = x_names_yres,
      x_prefix = "__xq_yres",

      keep_x = TRUE,
      return_residual = FALSE,
      partial_out_y_fe = TRUE,
      i = i_yres,
      progress_title = step_bar(lbl_Q),
      fe_method = FE.method,
      fe_rounds = FE.rounds
    )
    note_iteration(Q_hat_yres, "Q (AHS)")
  }
  if (FE.method == "iterate" && !length(fe_log)) {
    warning("`FE.method = \"iterate\"` had no effect: it needs fixed effects, covariates that they do not absorb ",
            "and a forest nuisance (under `parametric = TRUE` only a forest variance model is affected).", call. = FALSE)
  }

  ## Check for usable (residual) variation in Q
  byvars <- c("sample", margins)

  # common summaries
  data[, n_group := .N, by = byvars]
  data[, nQ      := data.table::uniqueN(Q, na.rm = TRUE), by = byvars]
  data[, sdQ     := stats::sd(Q, na.rm = TRUE), by = byvars]

  # family/type flags
  data[, Q_continuous :=
         condition == "MW" |
         (condition %in% c("simple", "AHS") & linearD)]
  data[, Q_needs_resid :=
         condition != "MW"]

  # residual variation for rows that need Q.hat
  data[, sd_resQ := NA_real_]
  if ("Q.hat" %in% names(data)) {
    data[Q_needs_resid == TRUE,
         sd_resQ := stats::sd(Q - `Q.hat`, na.rm = TRUE),
         by = byvars]
  }

  # discrete-support helper only where relevant
  data[, min_cell_Q := NA_integer_]
  data[Q_continuous == FALSE,
       min_cell_Q := {
         qtab <- table(Q, useNA = "no")
         if (length(qtab) == 0L) NA_integer_ else min(qtab)
       },
       by = byvars]

  # initialize
  data[, bad_Q := FALSE]

  # MW: continuous, no conditioning on Q.hat
  data[condition == "MW",
       bad_Q := (
         n_group < min_n |
           is.na(sdQ) | sdQ == 0
       ),
       by = byvars]

  # linear-D / linear-DZ: continuous and residualized
  data[Q_continuous == TRUE & Q_needs_resid == TRUE,
       bad_Q := (
         n_group < min_n |
           is.na(sd_resQ) | sd_resQ == 0
       ),
       by = byvars]

  # KR / simple / AHS / simple_linearZ: discrete and residualized
  data[Q_continuous == FALSE,
       bad_Q := (
         n_group < min_n |
           nQ < 2 |
           is.na(min_cell_Q) | min_cell_Q < min_n |
           is.na(sd_resQ) | sd_resQ == 0
       ),
       by = byvars]

  ## ------------------------------------------------------------
  ## Drop entire margin cells if any sample part / condition cell fails
  ## ------------------------------------------------------------

  res_Q <- drop_bad_margin_cells(
    data = data,
    margins = margins,
    bad_col = "bad_Q",
    context = "",
    margin_index = if (exists("margin_index")) margin_index else NULL
  )
  data <- res_Q$data
  if (exists("margin_index")) margin_index <- res_Q$margin_index

  if (nrow(data) == 0L) {
    stop_empty_block(
      "No remaining residual variation for any margins. ",
      "Likely identification issue - does X perfectly explain Z or D?",
      call. = FALSE
    )
  }
  ## ------------------------------------------------------------
  ## Cleanup helper columns
  ## ------------------------------------------------------------

  helper_cols_Q <- intersect(
    c("n_group", "nQ", "sdQ", "Q_continuous", "Q_needs_resid",
      "sd_resQ", "min_cell_Q", "bad_Q"),
    names(data)
  )

  if (length(helper_cols_Q) > 0L) {
    data[, (helper_cols_Q) := NULL]
  }

  time=add_time(time, lbl_Q)

  ########## ESTIMATE ALL CAUSAL/REGRESSION/IV FORESTS AND  predict in/out of sample ##########
  if (!"C" %in% crossfit) foldname=NULL #Do not crossfit causal forest, just the nuisances - use OOB for forest.


  ### SIMPLE, KR ###

  i_simple_kr <- which(data$condition %in% c("simple", "KR"))

  if (length(i_simple_kr)) {
    fit_models(
      DT = data,
      i = i_simple_kr,

      forest_type = "causal",
      y_name = "Q",
      x_names = X_forest_cf,

      margins = margins,

      w_name = Z,

      folds = foldname,
      weight_name = weight,
      cluster_name = cluster,

      forest_opts = forest_args(2000L, Cparameters),
      aipw.clip = aipw.clip,
      aipw.clip.v = aipw.clip.v,
      hajek = identical(stab_mode, "hajek"),
      hajek_pool = isTRUE(parametric) && !isFALSE(ivt_getOption("ivtest.hajek_pool")),
      shrink = need_pvar,
      verbose = FALSE,

      doubly.robust = doubly.robust,
      row_v = need_ols_v,
      z_linear_score_name = "z_use_linear_score",
      fit_forest = isTRUE(local) || isTRUE(doubly.robust),
      progress_title = step_bar(lbl_C)
    )
  }

  ##AHS

  i_ahs <- which(data$condition == "AHS")

  if (length(i_ahs)) {
    fit_models(
      DT = data,
      i = i_ahs,

      forest_type = "causal",
      y_name = "Q",
      x_names = null_if_empty(c(X_forest, y_name_rhs)),

      margins = margins,

      w_name = Z,

      folds = foldname,
      weight_name = weight,
      cluster_name = cluster,

      forest_opts = forest_args(2000L, Cparameters),
      aipw.clip = aipw.clip,
      aipw.clip.v = aipw.clip.v,
      hajek = identical(stab_mode, "hajek"),
      hajek_pool = isTRUE(parametric) && !isFALSE(ivt_getOption("ivtest.hajek_pool")),
      shrink = need_pvar,
      verbose = FALSE,

      doubly.robust = doubly.robust,
      row_v = need_ols_v,
      z_linear_score_name = "z_use_linear_score",
      fit_forest = isTRUE(local) || isTRUE(doubly.robust),
      progress_title = step_bar(lbl_C)
    )
  }

  ## ------------------------------------------------------------
  ## MW: no target; conditional mean E[Q | X]
  ## ------------------------------------------------------------
  data[, scores_test := NA_real_]
  if (any(data$condition == "MW")) {
    i_mw <- which(data$condition == "MW")
    data[i_mw, scores := Q]

    i_mw_pt <- i_mw

    if (testtype == "forest" && local) {
      if (length(i_mw_pt) > 0L) {
        fit_models(
          DT = data,
          i = i_mw_pt,
          forest_type = "regression",
          y_name = "Q",
          x_names = null_if_empty(c(X_forest, y_name_rhs)),
          folds = foldname,
          margins = margins,
          weight_name = weight,
          cluster_name = cluster,
          forest_opts = forest_args(2000L, Cparameters),
          shrink = need_pvar,
          progress_title = step_bar(lbl_C)
        )
      }
    }
  }

  ## ------------------------------------------------------------
  ## Target-weighting: `target` no longer changes the score formula (see
  ## make_scores_vec()) -- it only changes the weight fed into the final
  ## forest_test()/CART_test() moment, and only for doubly.robust=TRUE
  ## (AIPW). There, each row's score already has a valid stand-alone
  ## interpretation as a local-effect estimate (the plug-in `tau` baseline
  ## plus an orthogonal correction), so target=="all" can legitimately leave
  ## the weight untouched -- a plain average of those local effects -- while
  ## target=="overlap" reweights by the per-row conditional variance
  ## `scores_v` for the variance-weighted average instead.
  ##
  ## For doubly.robust=FALSE (the singly-robust/FWL score), there is no such
  ## baseline: the per-row score is purely (Z-Z.hat)/v*(Y-m), a variance-
  ## normalized ratio with no meaning as a standalone local effect. Averaging
  ## it without weighting by v (its own denominator) does not recover any
  ## valid estimand and is severely anti-conservative in finite samples
  ## whenever v varies across the tested rows (invisible when Z's propensity
  ## is flat, real whenever it has genuine covariate-dependent curvature) --
  ## confirmed by simulation: an otherwise-correct null design showed ~17%
  ## rejection at a nominal 5% level under target=="all" here, dropping to
  ## ~5% once weighted by scores_v as target=="overlap" already was. So for
  ## doubly.robust=FALSE, this reweighting is not a `target` preference at
  ## all -- it is required for validity regardless of `target`, which is why
  ## the gate below is on `!isTRUE(doubly.robust)`, not on `target`. MW's scores
  ## are plain IPW contrasts (valid local estimates whatever `doubly.robust` is),
  ## so MW follows `target` only: "overlap" weights by e(1-e), computed directly
  ## from the clipped propensity (MW rows have no `scores_v`, which must stay NA
  ## for them -- see crv1_mean()'s recentering).
  ## ------------------------------------------------------------

  ## sets = "learned": the held-out stage uses the scores (and outcome residuals and effect predictions) of the `learned_test` copy of each row,
  ## built from the opposite half's ghat; the copies are then dropped (each half is the held-out half of the other direction).
  if (learned_kr) {
    keycols <- intersect(c("id_", "dval", "zmargin", "block", "cutoff"), names(data))
    kk <- do.call(paste, c(lapply(keycols, function(cc) data[[cc]]), sep = "\r"))
    data[, resid_outcome_test__ := NA_real_]
    data[, pred_test__ := NA_real_]
    drop_rows <- integer()
    for (own_nm in c("learned", "learned_out")) {
      i_own <- which(data$condition == "KR" & data$yval == own_nm)
      i_tst <- which(data$condition == "KR" & data$yval == paste0(own_nm, "_test"))
      if (!length(i_own)) next
      mt <- match(kk[i_own], kk[i_tst])
      data.table::set(data, i = i_own, j = "scores_test", value = data[["scores"]][i_tst][mt])
      if (".resid_outcome" %in% names(data)) {
        data.table::set(data, i = i_own, j = "resid_outcome_test__", value = data[[".resid_outcome"]][i_tst][mt])
      }
      if ("pred" %in% names(data)) data.table::set(data, i = i_own, j = "pred_test__", value = data[["pred"]][i_tst][mt])
      drop_rows <- c(drop_rows, i_tst)
    }
    if (length(drop_rows)) data <- data[-drop_rows]
  }

  data[, w_eff := if (is.null(weight)) 1 else get(weight)]

  if ((identical(target, "overlap") || !isTRUE(doubly.robust)) && "scores_v" %in% names(data)) {
    data[
      condition %in% c("simple", "KR", "AHS"),
      w_eff := w_eff * scores_v
    ]
  }

  if (!mw_fwl && identical(target, "overlap") && any(data$condition == "MW")) {
    data[condition == "MW", w_eff := w_eff * get(zhat) * (1 - get(zhat))]
  }

  ## ------------------------------------------------------------
  ## Test-side centering: for any doubly.robust=FALSE row -- not just
  ## need_ols_v's target=="overlap" subset -- the through-origin score's
  ## ratio structure only reproduces the intended estimand at the level
  ## `Z.hat` was normalized at: an adaptively-found leaf nested inside that
  ## level isn't guaranteed to have zero mean(Z-Z.hat), so forest_test()/
  ## CART_test()'s final held-out test uses crv1_mean(..., center=TRUE)
  ## instead, re-fitting a with-intercept coefficient fresh on each
  ## candidate leaf's own rows. See crv1_mean()'s `center` argument.
  ##
  ## Originally gated on `need_ols_v` (doubly.robust=FALSE & target==
  ## "overlap" specifically), matching target=="overlap"'s row-level
  ## empirical-variance score, which needs exactly this treatment to
  ## reproduce the classical FWL/OLS coefficient. But target=="all"'s
  ## singly-robust score (Z-Z.hat)/v*(Y-m) has no doubly-robust `tau`
  ## baseline either, so it has the identical "not guaranteed zero mean in
  ## a nested subgroup" exposure -- confirmed by simulation: an otherwise-
  ## correct null design showed ~14-17% rejection at a nominal 5% level
  ## under target=="all" here (recenter_propensity's narrower correction,
  ## the fallback below, is not a substitute -- it neither demeans the
  ## outcome residual nor uses the empirical variance of the demeaned
  ## regressor as its denominator, so it does not reproduce the same
  ## estimator), dropping to ~5% once centering was extended to cover it.
  ## AIPW (doubly.robust=TRUE) does not need this: its `tau` baseline is
  ## already a valid stand-alone local-effect estimate, confirmed correctly
  ## sized under both targets without centering.
  ##
  ## Applies only to the final test-side moment, never to the search/
  ## screening phase; and only to conditions that actually route through
  ## make_scores_vec() (excludes MW, matching the w_eff gate above), and
  ## only when those conditions' raw residual columns were populated.
  ## ------------------------------------------------------------

  resid_cols_exist <- all(c(".resid_treat", ".resid_outcome") %in% names(data))

  data[, use_centered_test := FALSE]
  if (!isTRUE(doubly.robust) && resid_cols_exist) {
    data[
      condition %in% c("simple", "KR", "AHS"),
      use_centered_test := TRUE
    ]
  }

  ## Only pass the centering column names through to forest_test()/
  ## CART_test() when they actually exist (e.g. not for an MW-only run,
  ## which never populates `.resid_treat`/`.resid_outcome`) -- otherwise
  ## `use_centered_test` is all-FALSE and these arguments would be dead
  ## weight, but forest_test()/CART_test() validate any non-NULL
  ## `resid_treat`/`resid_outcome` column name actually exists in `data`.
  center_arg <- if (resid_cols_exist) "use_centered_test" else NULL
  resid_treat_arg <- if (resid_cols_exist) ".resid_treat" else NULL
  resid_outcome_arg <- if (resid_cols_exist) ".resid_outcome" else NULL

  ## `stabilize.scores`'s narrower test-side fix (see its own docs): reuses
  ## the same `.resid_treat`/`.resid_outcome` columns above, plus `scores_v`
  ## (`v`, always populated alongside them by the same make_scores_vec()
  ## call) and, for CART_test() only, `pred` as the tau source (forest_test()
  ## already defaults its own `pred` argument to "pred", so no separate
  ## argument is needed there). `recenter_binary_arg` picks which of the two
  ## corrections gets redone locally, matching whichever one is actually in
  ## use for these rows -- reuses `z_use_lin_any` (see `need_v_hat` above),
  ## since the continuous/binary representation choice is a single
  ## ivtest()-call-level constant, never a per-row one (see
  ## `stabilize.scores`'s docs).
  v_arg <- if (resid_cols_exist) "scores_v" else NULL
  tau_arg <- if (resid_cols_exist) "pred" else NULL
  recenter_propensity_arg <- if (identical(stab_mode, "hajek")) "hajek" else FALSE
  recenter_binary_arg <- !z_use_lin_any

  ## For doubly.robust=FALSE, the centered (with-intercept OLS/FWL)
  ## estimator is intrinsically the variance-weighted ("overlap") average of
  ## a heterogeneous local effect -- that's not a choice, it's what a
  ## covariance/variance ratio computes. target=="all" instead wants the
  ## plain (unweighted) average; reweighting the ratio by 1/v (not the
  ## demeaning step) algebraically cancels that intrinsic weighting -- see
  ## crv1_mean()'s own docs for the derivation and the simulation evidence
  ## that this stays correctly sized with forest-estimated nuisances, unlike
  ## a per-row score-then-plain-average construction. Only meaningful when
  ## centering is actually in play; harmless (never consulted) otherwise.
  center_inv_v_arg <- identical(target, "all")

  ###SCORE-VARIANCE MODEL FOR `priority` (before shrinkage: fit on the unshrunk tau) #######
  ## v(X) = E[(S - tau(X))^2 | X], estimated within each outer sample half for the half's own
  ## sort key (OOB) and from the opposite half's data for the other half's key (`across`),
  ## mirroring pred / pred_o, so the cutoff found in one half never sees the other half's rows.
  if (priority) {
    pr_target <- "priority_sq__"
    pr_v  <- "priority_v__"
    pr_vo <- "priority_vo__"
    pr_rows <- which(is.finite(data$scores) & is.finite(data$pred))
    ## priority.var = "model": rows with a binary instrument and a two-point Q get v(X) in closed form
    ## from Z.hat, Q.hat and pred (no forest); only the remaining rows go to the forest below.
    ## Under parametric = TRUE the rows left (except "MW") get no forest either: see priority_var_parametric().
    pr_all <- pr_rows
    data[, c("pr_closed__", "pr_off__") := FALSE]
    pr_filled <- integer() ## rows with the analytic variance of priority_var_parametric()
    if (identical(priority.var, "model")) {
      pr_closed <- priority_var_closed(
        data, rows = pr_rows, margins = margins, zhat = zhat, out_v = pr_v, out_vo = pr_vo, clip = aipw.clip
      )
      pr_rows <- setdiff(pr_rows, pr_closed)
      data[pr_closed, pr_closed__ := TRUE]
      if (isTRUE(parametric)) {
        not_mw <- which(data$condition != "MW")
        pr_par <- priority_var_parametric(
          data, rows = intersect(pr_all, not_mw), rest = intersect(pr_rows, not_mw), margins = margins,
          pooled = pool, out_v = pr_v, out_vo = pr_vo, doubly.robust = isTRUE(doubly.robust), target = target,
          clip = aipw.clip
        )
        pr_rows <- setdiff(pr_rows, c(pr_par$filled, pr_par$off))
        pr_filled <- pr_par$filled
        if (length(pr_par$off)) {
          data[pr_par$off, `:=`(pr_off__ = TRUE, pr_closed__ = FALSE)]
          message("priority: no closed-form score variance for some margin cells (the outcome `Q` takes more than ",
                  "two values); they, and the cells pooled with them, are ranked on the predicted effect alone.")
        }
      }
    }
    ## Squared centered score, or for rows tested as a with-intercept slope (doubly.robust = FALSE) the
    ## target and weights that give the variance of their key, see priority_forest_target().
    pr_weight <- priority_forest_target(
      data, rows = pr_rows, target = target, out_y = pr_target, out_w = "priority_forest_w__", weight = weight
    )
    X_expr_pr <- if (is.null(X_expr_varS)) X_expr_forest else X_expr_varS
    ## Same covariates as the causal forest (the default) and no fixed effects, or a search on
    ## residualized covariates: reuse its columns. Otherwise the variance model residualizes its own,
    ## whatever `C.features` says, since its target is partialled out on the fixed effects.
    X_names_pr <- if ((is.null(X_expr_varS) || identical(X_expr_varS, X_expr_forest)) &&
                      (!has_FE || C.features == "residualized")) X_forest else NULL
    S_opts <- if (length(Sparameters)) Sparameters else Cparameters
    ## One forest per half: out-of-bag `pr_v` for its own rows, `pr_vo` for the other half's rows.
    if (length(pr_rows)) estimate_conditional_mean(
      DT = data, y_name = pr_target, x_expr = X_expr_pr, fe_expr = FE_expr,
      out_hat = pr_v, out_hat_o = pr_vo, by = margins, sample_var = "sample", weight = pr_weight,
      cluster = cluster, parametric = FALSE, foldname = NULL,
      crossfit = character(), crossfit_label = "S",
      forest_opts = forest_args(500L, S_opts),
      fixest_opts = S_opts, x_names = X_names_pr, x_prefix = "__xs",
      keep_x = FALSE, return_residual = FALSE, partial_out_y_fe = TRUE,
      i = pr_rows
    )
    for (cc in c(pr_v, pr_vo)) if (!(cc %in% names(data))) data[, (cc) := NA_real_]
    pr_tmp <- intersect(c(pr_target, paste0(pr_target, c(".sp_hat", ".sp_hat_o")), "priority_forest_w__"),
                        names(data))
    data[, (pr_tmp) := NULL]
  }

  ###EMPIRICAL BAYES SHRINKAGE IF SHRINK>0 #######
  ## The shrunk predictions only order the search, so they go to their own columns: `pred` stays the tau
  ## inside the scores and `.resid_outcome`, which the test-side recentering combines it with again.

  ## Sort key for the subgroup search: raw prediction (NULL), shrunk prediction, or the priority.
  pred_arg <- NULL
  pred_o_arg <- NULL
  key_pred <- "pred"
  key_pred_o <- "pred_o"
  if (shrink>0&testtype=="forest"&local) {
    key_pred <- pred_arg <- "pred_shrunk__"
    key_pred_o <- pred_o_arg <- "pred_o_shrunk__"
    shrink_te_crossfit(
      data         = data,
      pred         = "pred",
      pred_var     = "pred_var",
      pred_out     = "pred_o",
      pred_out_var = "pred_o_var",
      margins      = margins,
      sample       = "sample",
      weight       = weight,
      gamma        = shrink,
      out_pred     = key_pred,
      out_pred_out = key_pred_o
    )
  }

  ## `priority`: shrunk (if `shrink`) prediction over the score variance fitted above.
  if (priority) {
    ## The key is pred / (w * v). Elsewhere w is w_eff. Rows on the centered (doubly.robust = FALSE) path
    ## take the user weight: their w_eff holds the row's own (Z - e)^2 or a second factor v(X) and is not
    ## used. Under target = "overlap" their analytic variance is replaced by the outcome variance, since
    ## the instrument variance cancels from the key (see priority_var_outcome()); the variance forest of
    ## the other rows is fitted to the matching quantity (see priority_forest_target()).
    w_pr <- as.numeric(data$w_eff)
    cen <- which(data$use_centered_test)
    if (length(cen)) {
      w_user <- if (is.null(weight)) rep(1, nrow(data)) else as.numeric(data[[weight]])
      w_pr[cen] <- w_user[cen]
      if (identical(target, "overlap")) {
        priority_var_outcome(data, rows = intersect(cen, c(which(data$pr_closed__), pr_filled)), margins = margins,
                             out_v = pr_v, out_vo = pr_vo)
      }
    }
    w_pr[data$pr_off__] <- 1
    data[, w_pr__ := w_pr]
    ## Analytic variances: floor the product w v once, not its factors (see priority_var_product()).
    priority_var_product(data, rows = c(which(data$pr_closed__), pr_filled), v = pr_v, vo = pr_vo, w = "w_pr__",
                         weight = weight, margins = margins, sample = "sample")
    priority_te(data, pred = key_pred, pred_v = pr_v, pred_o = key_pred_o, pred_o_v = pr_vo,
                margins = margins, sample = "sample",
                out_pred = "pred_p", out_pred_o = "pred_o_p", floor_frac = priority.floor,
                w = "w_pr__")
    data[, c(pr_v, pr_vo, "w_pr__", "pr_closed__", "pr_off__") := NULL]
    pred_arg <- "pred_p"
    pred_o_arg <- "pred_o_p"
  }

  time=add_time(time, lbl_C)

  ######################################## FIND OPTIMAL SUBSET TO TEST AND TEST IN OPPOSITE SAMPLE #####################
  poolmargins=pool[pool %in% c(margins,"sample")]
  selectmargins=select[select %in% c(margins,"sample")]
  ## Binary instrument arm (1/0; NA for continuous-Z rows, which get no arm guard) and each row's inverse
  ## probability weight in its own arm (1/e for Z = 1, 1/(1-e) for Z = 0): forest_test()/CART_test() only
  ## consider leaves in which the weights of each arm have effective sample size at least `miness`, since a
  ## leaf without instrument variation identifies nothing and a leaf whose weight sits on a few rows makes
  ## the IPW t-test unreliable. The singly robust score under target = "overlap" is a regression slope that
  ## never divides by the propensity: its rows count equally (the information guard `minvar` below still
  ## requires instrument variation).
  arm_arg <- NULL
  armw_arg <- NULL
  if (local) {
    data[, .arm := data.table::fifelse(z_use_linear_score %in% TRUE, NA_integer_, as.integer(get(Z) > 0.5))]
    ee__ <- pmin(pmax(as.numeric(data[[zhat]]), aipw.clip), 1 - aipw.clip)
    data[, .armw := data.table::fifelse(.arm == 1L, 1 / ee__, 1 / (1 - ee__))]
    if (identical(target, "overlap")) data[use_centered_test == TRUE, .armw := 1]
    if (mw_fwl) data[condition == "MW", `:=`(.arm = NA_integer_, .armw = 1)]
    arm_arg <- ".arm"
    armw_arg <- ".armw"
  }
  ## stack = FALSE with a selection rule: no selection inside the block; it is applied
  ## jointly over all blocks afterwards (finalize_deferred_selection()).
  if (defer_selection) selectmargins <- character()
  ## Information guard (`minvar`): per-row squared instrument residual (Z - Z.hat)^2, divided by its pooled
  ## mean, and, for the rows with an instrument score (all but "MW"), the squared residual (Q - Q.hat)^2, divided
  ## by its mean in the margin cell and sample half; forest_test()/CART_test() only consider leaves in which the
  ## running means of both are at least `minvar` (the second in the search half only).
  infoz_arg <- NULL
  infod_arg <- NULL
  if (local && minvar > 0) {
    zh__ <- if (zhat %in% names(data)) as.numeric(data[[zhat]]) else rep(NA_real_, nrow(data))
    iz__ <- (as.numeric(data[[Z]]) - zh__)^2
    if (any(is.finite(iz__)) && mean(iz__, na.rm = TRUE) > 0) {
      data[, .infoz := iz__ / mean(iz__, na.rm = TRUE)]
      infoz_arg <- ".infoz"
    }
    ## `.resid_treat` is the instrument residual (grf's "treatment" is Z); it only marks the scored rows here.
    if (all(c(".resid_treat", "Q.hat") %in% names(data))) {
      info_resid_q(data, rows = which(is.finite(data[[".resid_treat"]])), margins = margins)
      if (any(is.finite(data[[".infod"]]))) infod_arg <- ".infod"
    }
  }

  if (!local) res=global_test(data,cluster=cluster,weight="w_eff",scores="scores",margins=margins,pool=poolmargins,fe_expr=FE_expr,fe_rank_adj=fe_rank_adj,x_rank_vars=x_rank_vars,center=center_arg,resid_treat=resid_treat_arg,resid_outcome=resid_outcome_arg,sample_weight=weight,recenter_propensity=recenter_propensity_arg,recenter_binary=recenter_binary_arg,v=v_arg,center_inv_v=center_inv_v_arg,return_infl=want_joint)
  if (local && "forest" == testtype) res=forest_test(data,cluster=cluster,weight="w_eff",scores_test=if ("scores_test" %in% names(data)) "scores_test" else NULL,resid_outcome_test=if (learned_kr) "resid_outcome_test__" else NULL,tau_test=if (learned_kr) "pred_test__" else NULL,sort_pred=pred_arg,sort_pred_o=pred_o_arg,minsize=minsize,arm=arm_arg,arm_weight=armw_arg,miness=miness,infoz=infoz_arg,infod=infod_arg,minvar=minvar,x_names=X_forest,pool=poolmargins,select=selectmargins,gridpoints=gridpoints,margins=margins,screen=screen,alpha=alpha,fe_expr=FE_expr,fe_rank_adj=fe_rank_adj,x_rank_vars=x_rank_vars,center=center_arg,resid_treat=resid_treat_arg,resid_outcome=resid_outcome_arg,sample_weight=weight,recenter_propensity=recenter_propensity_arg,recenter_binary=recenter_binary_arg,v=v_arg,center_inv_v=center_inv_v_arg,defer_selection=defer_selection)
  if (local && "CART" == testtype) res=CART_test(data, x_names=X_forest,margins=margins,weight="w_eff",cp = cp,maxrankcp = maxrankcp,alpha = alpha,prune = prune,  minsize = minsize,arm=arm_arg,arm_weight=armw_arg,miness=miness,infoz=infoz_arg,infod=infod_arg,minvar=minvar,screen=screen,cluster=cluster,select=selectmargins,rpart_options=Rparameters,fe_expr=FE_expr,fe_rank_adj=fe_rank_adj,x_rank_vars=x_rank_vars,center=center_arg,resid_treat=resid_treat_arg,resid_outcome=resid_outcome_arg,sample_weight=weight,recenter_propensity=recenter_propensity_arg,recenter_binary=recenter_binary_arg,tau=tau_arg,v=v_arg,defer_selection=defer_selection)

  ## Residuals per unit and block for the joint first stage without instrument controls (see joint_ols()).
  if (want_joint && !isTRUE(Zcontrol)) {
    res$resid <- data.table::data.table(
      block = data$block, unit = data$unit__, cl = data[[cluster]], u = data$Q - data$Q.hat,
      v = data$.resid_treat, w = if (is.null(weight)) 1 else as.numeric(data[[weight]]))
  }

  time=rbind(time,"Find promising subset and test"=proc.time())
  if (!local) rownames(time)[nrow(time)] <- "Construct test results"

  list(res = res, margin_index = margin_index, margins = margins, time = time)
  } ## end run_block()

  ## Joint first stage across instruments: only the global "simple" test of an instrument stack in which the
  ## instruments are not pooled (it needs one coefficient per instrument).
  ## D and Z must be linear or binary: pooled margin cells are not first-stage coefficients.
  want_joint <- isTRUE(.z_by_block) && !local && identical(condition, "simple") && !"block" %in% pool &&
    (linearZ || K <= 2L) && (linearD || J <= 2L)

  ################ RUN: stacked (once) or block by block #####################
  if (stack) {

    blk <- tryCatch(
      run_block(data, margin_index),
      ivtest_empty_block = function(e) {
        if (!learned_kr) stop(e)
        ## sets = "learned": every learned set is empty (lowest treatment value) or full (highest), so each condition holds
        ## trivially and Q is constant in every cell. That is no evidence of a violation, not an identification problem.
        warning("sets = \"learned\": no violating set was learned (every learned set is empty or full, so every condition ",
                "holds trivially); returning p = 1.", call. = FALSE)
        NULL
      }
    )
    if (is.null(blk)) {
      res <- list(results = data.table::data.table(train = FALSE, estimate = 0, se = NA_real_, t = NA_real_,
                                                   p.raw = 1, relevant = 1L))
    } else {
      res <- blk$res
      margin_index <- blk$margin_index
      margins <- blk$margins
      time <- blk$time
    }

  } else {

    ## Blocks: margin_index rows that share every column except zmargin (and the
    ## list column Avals, which is determined by yval). zmargin stays stacked inside a
    ## block (Z.hat was estimated per zmargin above), restricted to the zmargins that
    ## are valid for the block.
    ## With learned sets the rows of one treatment value (set, held-out copy, first stage) share ghat, so they stay in one block.
    block_cols <- setdiff(names(margin_index), c("zmargin", "Avals", if (learned_kr) "yval"))
    margin_index[, block__ := if (length(block_cols) > 0L) .GRP else 1L, by = eval(if (length(block_cols) > 0L) block_cols else NULL)]
    block_ids <- sort(unique(margin_index$block__))

    ## Margins of the whole call, as the stacked data would have them.
    margins_all <- nonredundant_margin_cols(margin_index, margin_index,
                                          exclude = c("Avals", "rowid", "join_dummy__", "block__"))

    poolmargins_all <- pool[pool %in% c(margins_all, "sample")]
    selectmargins_all <- if (local) select[select %in% c(margins_all, "sample")] else character()
    defer <- local && length(selectmargins_all) > 0L

    use_bar <- isTRUE(progress) && length(block_ids) > 1L
    if (use_bar) {
      cat("Estimate nuisances, causal forests and test, by margin block\n")
      pb <- utils::txtProgressBar(min = 0, max = length(block_ids), style = 3)
    }

    t0 <- time
    inc <- NULL
    prev <- proc.time()
    blocks <- list()
    kept_mi <- list()
    cell_offset <- 0L

    for (bi in seq_along(block_ids)) {
      mi_b <- data.table::copy(margin_index[block__ == block_ids[bi]])
      mi_b[, block__ := NULL]

      data_b <- if ("zmargin" %in% names(data) && "zmargin" %in% names(mi_b)) {
        data[as.numeric(zmargin) %in% as.numeric(mi_b$zmargin)]
      } else {
        data.table::copy(data)
      }

      blk <- tryCatch(
        run_block(data_b, mi_b, defer_selection = defer),
        ivtest_empty_block = function(e) {
          warning("Skipping margin block (",
                  paste(block_cols, vapply(block_cols, function(cc) as.character(mi_b[[cc]][1L]), ""), sep = "=", collapse = ", "),
                  "): ", conditionMessage(e), call. = FALSE)
          NULL
        }
      )

      now <- proc.time()
      if (!is.null(blk)) {
        tb <- blk$time
        new <- tb[(nrow(t0) + 1L):nrow(tb), , drop = FALSE]
        base <- rbind(prev, new)
        d <- new - base[-nrow(base), , drop = FALSE]
        inc <- if (is.null(inc)) d else inc + d
        now <- tb[nrow(tb), ]
      }
      prev <- now

      if (!is.null(blk)) {
        res_b <- blk$res

        ## Constant (block-level) margin columns that the block's tables lack.
        consts <- list()
        for (cc in margins_all) {
          if (data.table::uniqueN(mi_b[[cc]]) == 1L) consts[[cc]] <- mi_b[[cc]][1L]
        }
        attach_consts <- function(tbl) {
          if (is.null(tbl) || !data.table::is.data.table(tbl)) return(tbl)
          tbl <- data.table::copy(tbl)
          for (cc in setdiff(names(consts), names(tbl))) tbl[, (cc) := consts[[cc]]]
          tbl
        }
        for (nm in c("results", "grid", "global", "infl", "resid", "Xmeans", "Xmeans_all", "XSD", "shares", "train_cells", "leaf_candidates")) {
          if (!is.null(res_b[[nm]])) res_b[[nm]] <- attach_consts(res_b[[nm]])
        }
        if (!is.null(res_b$train_cells)) {
          res_b$train_cells[, cell_id := cell_id + cell_offset]
          cell_offset <- max(res_b$train_cells$cell_id)
        }

        blocks[[length(blocks) + 1L]] <- res_b
        kept_mi[[length(kept_mi) + 1L]] <- blk$margin_index
      }

      if (use_bar) utils::setTxtProgressBar(pb, bi)
    }
    if (use_bar) close(pb)

    if (length(blocks) == 0L) {
      stop("No margin block had enough usable observations to test.", call. = FALSE)
    }

    ## Append the blocks' outputs.
    bind_all <- function(nm) {
      parts <- lapply(blocks, function(b) b[[nm]])
      parts <- parts[!vapply(parts, is.null, logical(1))]
      if (length(parts) == 0L) NULL else data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    }
    res <- list(
      results = bind_all("results"),
      grid = bind_all("grid"),
      infl = bind_all("infl"),
      resid = bind_all("resid"),
      global = bind_all("global"),
      Xmeans = bind_all("Xmeans"),
      Xmeans_all = bind_all("Xmeans_all"),
      XSD = bind_all("XSD")
    )
    if (!is.null(blocks[[1L]]$shares)) res$shares <- bind_all("shares")
    if (!is.null(blocks[[1L]]$sample_design)) {
      res$sample_design <- blocks[[1L]]$sample_design
      res$sample_pool_after_margin_select <- blocks[[1L]]$sample_pool_after_margin_select
    }
    if (defer && testtype == "CART") {
      res$leaf_candidates <- bind_all("leaf_candidates")
      res <- finalize_deferred_selection_cart(
        res, margins = margins_all, select = selectmargins_all, alpha = alpha, screen = screen
      )
    } else if (defer) {
      res$train_cells <- bind_all("train_cells")
      res <- finalize_deferred_selection(
        res, margins = margins_all, pool = poolmargins_all, select = selectmargins_all,
        alpha = alpha, screen = screen
      )
    }

    margin_index <- data.table::rbindlist(kept_mi, use.names = TRUE, fill = TRUE)
    margins <- margins_all

    ## Cumulative timing, rebuilt from the per-block increments.
    cum <- apply(inc, 2L, cumsum)
    if (is.null(dim(cum))) cum <- matrix(cum, nrow = nrow(inc), dimnames = dimnames(inc))
    time <- rbind(t0, sweep(cum, 2L, t0[nrow(t0), ], "+"))
  }

  ## Xmeans/Xmeans_all/XSD (when present) name their columns after the model-matrix
  ## columns of the forest features (`clean_names`; forest_test() has already stripped
  ## the `__xf_raw_`/`__xf_res_` prefixes). These carry the internal alias of a
  ## covariate whose name the package reserves (see alias_collisions()): map them back,
  ## so consumers like ivtestplot() show the caller's names. Guard against a restored
  ## name colliding with the pool/select vocabulary or with another covariate's name,
  ## either of which would make name-based lookups ambiguous; such columns keep their
  ## internal name.
  if (!is.null(X_forest_info) && !is.null(X_forest_info$x_names)) {
    reserved <- c("zmargin", "dval", "yval", "condition", "equation", "sample", "block")
    old_nm <- X_forest_info$clean_names
    new_nm <- restore_aliases(old_nm, alias_map)
    bad <- new_nm %in% reserved | duplicated(new_nm) | duplicated(new_nm, fromLast = TRUE)
    if (any(bad)) {
      warning(
        "Could not restore original covariate name(s) for: ",
        paste(unique(new_nm[bad]), collapse = ", "),
        " (collides with a pool/select dimension name or another covariate's ",
        "name); keeping the internal column name in Xmeans/Xmeans_all/XSD instead.",
        call. = FALSE
      )
      old_nm <- old_nm[!bad]
      new_nm <- new_nm[!bad]
    }
    for (xtbl in c("Xmeans", "Xmeans_all", "XSD")) {
      if (!is.null(res[[xtbl]])) {
        keep <- old_nm %in% names(res[[xtbl]])
        if (any(keep)) data.table::setnames(res[[xtbl]], old_nm[keep], new_nm[keep])
      }
    }
  }



  ################ 7: Multiple hypothesis testing and output #####################
    if (anyNA(res$results[train==FALSE,p.raw])) {
      warning("ivtest: ", sum(is.na(res$results[train==FALSE,p.raw])), " test-side hypothesis/hypotheses have a missing p-value (",
              "e.g. a group with no usable observations); adjusted p-values treat them as 1 and minp.raw may be NA.", call. = FALSE)
    }
    if (nrow(res$results[train==FALSE])==1) {
      res$minwhere=NA
      res$minp=rep(res$results[train==FALSE,p.raw],6)
      names(res$minp)=paste0("p.",c("raw","holm","hochberg","BH","BY","CCT"))
    } else {
      for (m in c("holm","hochberg","BH","BY")) {
        res$results[train==FALSE,paste0("p.",m):=p.adjust(replace(p.raw, is.na(p.raw), 1),method=m)]
      }
      byv=c(if (local) "sample",margins)[!c(if (local) "sample",margins) %in% pool]
      res$minwhere=res$results[train == FALSE & is.finite(p.raw)][which.min(p.raw), ..byv]
      res$minp=apply(res$results[train==FALSE,c("p.raw","p.holm","p.hochberg","p.BH","p.BY")],2,min)
      res$minp=c(res$minp,p.CCT=cct_pvalue(replace(res$results[train==FALSE,p.raw],is.na(res$results[train==FALSE,p.raw]),1)))
    }

    if (!is.null(res$global)) {
      res$global[,p.raw:=p_from_t(t, if ("df" %in% names(res$global)) df else NULL)]
      if (nrow(res$global)>1) {
        for (m in c("holm","hochberg","BH","BY")) {
          res$global[,paste0("p.",m):=p.adjust(p.raw,method=m)]
        }
      }
    }


    if (want_joint) {
      labs_j <- if (!is.null(block_labels)) block_labels[blk_vals] else as.character(blk_vals)
      ## With the other instruments as controls the blocks' coefficients are the partial ones, and only their
      ## covariance is needed. Without controls they are marginal, and the instruments enter one joint regression.
      res$joint <- if (isTRUE(Zcontrol)) {
        joint_wald(res$results, res$infl, blk_vals, labs_j)
      } else {
        joint_ols(res$results, res$resid, blk_vals, labs_j)
      }
    }
    res$infl <- NULL
    res$resid <- NULL

  time=rbind(time,"Correct for multiple hypothesis testing"=proc.time())
  time = time[-1, , drop = FALSE] - time[-nrow(time), , drop = FALSE]
  time=time[,1:3]
  time=rbind(time,"Total"=colSums(time))

  ## `options`: the *resolved* value of every ivtest() argument (after all
  ## match.arg()/default-resolution logic above has run), keyed by pulling
  ## each formal's current binding out of this call frame -- so it stays in
  ## sync automatically as arguments are added/changed, without hand-
  ## maintaining a list. `data` is excluded: by this point it is the fully
  ## expanded/mutated internal working table, not the caller's original
  ## data, and would needlessly bloat the returned object.
  options <- mget(setdiff(names(formals(ivtest)), "data"), envir = environment())
  if (length(alias_map)) {
    ## Report the caller's own names, not the internal aliases.
    for (nm in c("fml", "fml.Z", "fml.Q", "fml.varZ", "fml.C", "fml.varS")) options[nm] <- list(args_orig[[nm]])
    for (nm in c("weight", "cluster", "block", "Zlevel")) {
      if (is.character(options[[nm]])) options[[nm]] <- restore_aliases(options[[nm]], alias_map)
    }
    if (!is.null(Ylookup)) data.table::setnames(Ylookup, restore_aliases(names(Ylookup), alias_map))
  }
  options <- formulas_as_text(options)

  ## Named blocks: relabel the integer block codes in every output table.
  if (has_block && !is.null(block_labels)) {
    relabel_block <- function(tb) {
      if (data.table::is.data.table(tb) && "block" %in% names(tb) && is.numeric(tb$block)) {
        data.table::set(tb, j = "block", value = block_labels[tb$block])
      }
      invisible(tb)
    }
    for (nm in names(res)) relabel_block(res[[nm]])
    relabel_block(margin_index)
  }

  out <- c(res, list(
    call = mc,
    version = ivtest_version(),
    options = options,
    time = time,
    obs = obs,
    dropped = c(fe_singletons = n_dropped_singletons, novar_Z = n_dropped_novar_Z),
    overlap = list(
      separation = ovl$sep,
      residual_share = if (length(ovl$rho)) data.table::rbindlist(ovl$rho, use.names = TRUE, fill = TRUE) else NULL,
      check = overlap.check,
      level = level_out),
    fe.iteration = if (length(fe_log)) data.table::rbindlist(fe_log) else NULL,
    margins = (if (learned_kr) margin_index[is.na(yval) | !grepl("_test$", yval)] else margin_index)[, setdiff(names(margin_index), "Avals"), with = FALSE],
    Ylookup = Ylookup,
    binning = c(if (need_binarized_Z) list(Z = binning_Z),
                if (need_binarized_D) list(D = binning_D),
                if (slack_on) list(Dslack = binning_Dslack),
                if ("KR" %in% condition) list(Y = binning_Y))
  ))
  return(out)
}
