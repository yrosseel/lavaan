\name{sam}
\alias{sam}
\alias{fsr}
\title{Fit Structural Equation Models using the SAM approach}
\description{
Fit a Structural Equation Model (SEM) using the Structural After Measurement
(SAM) approach.}
\usage{
sam(model = NULL, data = NULL, aux = NULL, cmd = "sem", se = "default",
    mm_list = NULL, mm_args = list(bounds = "wide.zerovar"), 
    struc_args = list(estimator = "ML"), 
    sam_method = "local", ..., 
    local_options = list(m_method = "ML", lambda_correction = TRUE,
                         lambda1_floor = "debias", lambda2_floor = "debias",
                         alpha_correction = 0L, twolevel_method = "h1",
                         gamma_eta = "casewise", lv_int_cov = TRUE,
                         bias_correction = "none"),
    global_options = list(), 
    bootstrap = list(R = 1000L, type = "ordinary", show_progress = FALSE),
    output = "lavaan",
    bootstrap_args = bootstrap,
    mm_join_constraints = TRUE
)
}
\arguments{
\item{model}{A description of the user-specified model. Typically, the model
    is described using the lavaan model syntax. See 
    \code{\link{model.syntax}} for more information. Alternatively, a
    parameter table (e.g., the output of the \code{lavParTable()} function) is also
    accepted.}
\item{data}{A data frame containing the observed variables used in
    the model.}
\item{aux}{Character vector. Names of auxiliary observed variables, forwarded
    to the underlying measurement and structural model fits. See the
    \code{\link{lavaan}} function for more details.}
\item{cmd}{Character. Which command is used to run the sem models. The possible
    choices are \code{"sem"}, \code{"cfa"} or \code{"lavaan"}, determining how
    we deal with default options.}
\item{se}{Character. The type of standard errors that are used in the
    final (structural) model. If \code{"default"}, the standard errors
    of the local approach (\code{se = "local"}) are used whenever they are
    available: the structural model is fitted to the latent moments, and a
    sandwich-type estimator is used with the covariance matrix of these
    latent moments (which reflects the estimation uncertainty of the
    first (measurement) stage) in the meat; they do not rely on normality,
    and they remain valid if the measurement model is misspecified.
    If they are not available, a fall back is used:
    \code{se = "local.nt"} (the normal-theory variant of
    \code{se = "local"}) if only summary statistics are provided (and no
    \code{NACOV=} argument), and \code{se = "twostep"} if
    \code{sam_method = "global"}, or in a setting where the covariance
    matrix of the latent moments is not available (yet) (eg two-level models
    with multiple groups, missing or categorical data). (In earlier versions,
    the default was \code{se = "twostep"}.)
    If \code{"twostep"}, the
    standard errors take the estimation uncertainty of the first (measurement)
    stage into account by means of the classic two-step correction, which
    is based on the information matrix of the joint model. If \code{"standard"}, this uncertainty is ignored,
    and we treat the measurement information as known. If \code{"none"},
    no standard errors are computed. The experimental
    \code{"twostep.huber.white"} variant computes the two-step correction
    as a stacked (Murphy-Topel type) sandwich with casewise-score based
    (first-order) meat -- the two-step analogue of
    \code{se = "robust.huber.white"} in \code{\link{sem}}; it is currently
    available for continuous complete or \code{missing = "ml"} data
    (single- or multigroup, single level, no equality constraints), and
    falls back to \code{"twostep.robust"} or \code{"twostep"} otherwise. If the data are clustered (a
    \code{cluster=} argument is provided, without multilevel model syntax),
    \code{se = "twostep"} is automatically replaced by
    \code{se = "twostep.robust"}, and the standard errors (also for
    \code{se = "local"} and \code{se = "bootstrap"}, which resamples whole
    clusters) account for the clustering. If
    \code{sam_method = "fsr"} (naive factor score regression),
    \code{se = "twostep"} is also replaced by \code{se = "twostep.robust"}
    (if the raw data are available): the classic two-step correction is
    based on the information matrix of the joint model, which does not
    describe the (attenuated) naive estimator, and the resulting standard
    errors are too large. For two-level models,
    \code{se = "local"} is available for the single-group continuous
    complete-data setting; it uses the cluster-sandwich covariance of the
    saturated (h1) estimates, and also enables the corrected structural
    test statistic. For \code{estimator = "PML"}, \code{se = "local"} is
    the only available two-step correction (one or more groups, complete
    data, all-ordinal indicators, no covariates): it combines the casewise influences of the
    saturated thresholds/polychoric correlations with the casewise
    pairwise-likelihood influences of the measurement-block estimates,
    and also enables the corrected structural test statistic.}
\item{mm_list}{List. Define the measurement blocks. 
     Each element of the list should
     be either a single name of a latent variable, or a vector of latent
     variable names.  If omitted, a separate measurement
     block is used for each latent variable, but the measurement blocks
     that are connected by (in)equality constraints are joined (see
     \code{mm_join_constraints}). In a higher-order factor
     model, use either the names of the higher-order factors (the
     lower-order factors then belong to the measurement block of their
     higher-order factor), or the names of the lower-order factors (the
     higher-order factors are then part of the structural model); see
     Details. Composites (defined by the
     \code{<~} operator) are joined in a single measurement block: a
     measurement block with a single composite is not identified (the
     weights are only identified by the covariances between the indicators
     of the composite and the other variables in the block). If the model
     contains a single composite, use \code{mm_list} to join the
     composite and (at least) one latent variable in the same measurement
     block. In the structural part, a composite is an observed variable
     (a weighted sum of its indicators, without measurement error).
     Composites are not available (yet) for \code{sam_method = "cfsr"},
     in combination with latent interaction terms, or if a noniterative
     estimator is used for their measurement block.}
\item{mm_args}{List. Optional arguments for the fitting
    function(s) of the measurement block(s) only. See \code{\link{lavOptions}}
    for a complete list. The measurement blocks may also be estimated by a
    noniterative estimator (\code{"IV"}, \code{"JS"}, \code{"JSA"} or
    \code{"MGM"}; eg \code{mm_args = list(estimator = "MGM")}; MGM:
    continuous, single-level data only): the two-step corrected standard
    errors (for both \code{sam_method = "local"} and \code{"global"}) then
    use the robust (Yuan-Chan) correction with the influence matrix of the
    estimator (the jacobian of the estimates with respect to the sample
    moments), and \code{se = "twostep"} is silently upgraded to
    \code{"twostep.robust"}; \code{se = "local"} is available as well.
    If a noniterative estimator is given as a common option
    (eg \code{estimator = "IV"}), it is used for the measurement blocks
    only (as if it was given in \code{mm_args}).}
\item{struc_args}{List. Optional arguments for the fitting function of the
    structural part only. See \code{\link{lavOptions}} for a complete list.
    The values are processed as in \code{\link{lavaan}} (aliases such as
    \code{scaled_test = "rls"} are accepted), and take precedence over the
    common options given as top-level arguments: in particular, a
    \code{test} (or \code{scaled_test}) given here replaces the one given as
    a top-level argument for the structural test (see below).
    Note that when \code{se = "local"}, the bread of the local sandwich
    standard errors is (since 0.7-2) by default the observed information
    matrix of the structural model, while all other ingredients (and the
    structural test statistic) are based on the expected information. This
    makes the local standard errors more robust against misspecification of
    the structural part; whenever every structural equation reproduces the
    sample moments of its own predictors (for example, when all predictors
    are exogenous), both versions are identical. The summary header shows
    an additional \code{Information bread} line. The classic
    (expected-information) bread can be requested by adding
    \code{struc_args = list(information_bread = "default")} (or
    \code{"expected"}). A small-sample (leverage) correction of the local
    (and \code{twostep.huber.white}) standard errors can be requested with
    the global \code{information_meat_hc} option (\code{"HC2"} is a good
    choice for \eqn{N < 500}); see \code{\link{lavOptions}}. The
    correction is not applied whenever a lambda truncation engaged (see
    \code{lambda1_floor} and \code{lambda2_floor} above); the summary
    then says so.}
\item{sam_method}{Character. Can be set to \code{"local"}, \code{"global"}
    or \code{"fsr"}. In the latter case, the results are the same as if
    Bartlett factor scores were used, without any bias correction.}
\item{...}{Many more options can be specified, using 'name = value'.
    See \code{\link{lavOptions}} for a complete list. These options affect
    both the measurement blocks and the structural part.}
\item{local_options}{List. Options specific for local SAM method (these
     options may change over time; both the dot.case and the snake_case
     spelling of the element names are accepted, e.g.,
     \code{lambda_correction} or \code{lambda_correction}).
     If \code{lambda_correction = TRUE},
     we ensure that the variance matrix of the latent variables (VETA)
     is positive definite. When the lambda correction must truncate, the
     truncation margin (floor) is controlled by \code{lambda1_floor} for
     the first-order correction (of VETA itself) and by
     \code{lambda2_floor} for the second-order correction (of the
     product-term augmented VETA2, only when the model contains latent
     quadratic/interaction terms). Both options accept the same values,
     and both default to \code{"debias"}: a gated rule that, whenever
     the sample margin is comfortably positive (the vast majority of
     well-behaved analyses), reproduces the historical behavior exactly;
     only when the smallest generalized eigenvalue of the pencil is
     within (twice) its own sampling noise of the boundary is the
     truncation margin replaced by a bootstrap debiased estimate of the
     population margin. \code{"classic"} requests the historical
     (vanishing-with-N) rules: margin 1/(N-1) for the first order, and
     P2/(N-1) for the second order, where P2 is the number of latent
     variables plus the number of product terms; in weakly-identified
     product-term models the second-order historical margin can make the
     accuracy of the structural estimates deteriorate with increasing N.
     A single nonnegative number fixes the margin at that value. The
     gated rules require raw, complete, single-level continuous data (no
     \code{conditional_x}); in all other settings they automatically
     fall back to \code{"classic"}. (Before September 2026,
     \code{lambda2_floor} was briefly called \code{lambda.floor} -- with
     the classic rule as its default -- and the old name is still
     accepted with a warning. Before version 0.7-4, the value
     \code{"classic"} was called \code{"default"}; the old value is
     still accepted.) The standard errors of the
     local family (and the corrected structural test statistic) account
     for the sampling variability of a binding truncation -- both the
     first-order one and, for models with latent product terms, the
     second-order one; when no truncation binds, they are unaffected.
     Note that when the debiased truncation engages, large product-term
     coefficients are somewhat shrunken (toward zero), and their
     confidence intervals can be anti-conservative: in a demanding
     simulation setting (four correlated latent predictors, reliabilities
     of 0.4, fourteen structural terms), the coverage of the 95\%
     intervals of the strongly shrunken product terms was about 90\%,
     while the linear terms and the product terms with a true value of
     zero were covered at the nominal level. The intervals are not
     adjusted for this bias: the per-sample (delta-method) estimate of the
     shrinkage bias is too noisy (its sampling variability exceeds the
     standard error of the coefficient) to center the intervals, and
     widening the intervals by this estimate would make the intervals of
     all the other coefficients very conservative. When a truncation engaged,
     \code{summary()} prints a note with the truncated multiplier(s).
     Two diagnostics for the regression coefficients are computed (where
     available), also expressed in standard error units: a
     delta-method approximation of the maximal shrinkage bias, and the
     maximal (exact) shift away from the estimates that the classic
     rule would have produced; the per-coefficient values are
     stored in the fitted object
     (\code{object@internal$sam_trunc$bias} and \code{$move}). As long
     as neither of them exceeds half a standard error, the
     truncation is of little practical consequence, and the note is
     a single (merely informative) line. This is the typical situation when the
     truncation engages because a latent outcome is (almost) perfectly
     predicted (a residual variance close to zero, or equivalently a
     very high correlation between a latent predictor and its outcome),
     as opposed to (almost) collinear latent predictors, where the
     truncation can change the estimates substantially. Only in the
     latter case, the note also warns that the structural estimates may
     be biased, and it shows the maximal approximate shrinkage bias. (To reproduce
     the results of older versions of lavaan, use
     \code{lambda1_floor = "classic"} and
     \code{lambda2_floor = "classic"}.)
     The option \code{gamma_eta} is only relevant if the model contains
     latent quadratic/interaction terms. It determines how the sampling
     variability of the step 1 (measurement) estimates enters the
     asymptotic variance matrix (Gamma.eta) of the summary statistics of
     the latent variables, which is used for the standard errors of the
     local family and for the corrected structural test statistic. If
     \code{"casewise"} (the default), Gamma.eta is computed from the
     casewise contributions to these statistics, augmented with the
     casewise influence of the step 1 estimates (based on the casewise
     scores of the measurement blocks). If \code{"additive"} (the only
     available method before 0.7-2), the step 1 variability is added as a
     separate term, which ignores the covariance between the two
     sources; this is not innocent for the intercepts of the indicators
     (which depend on the factor scores), and results in standard errors
     that are too large for the covariances between the latent variables
     and their product terms; the additive form also ignores the
     covariances between the estimates of different measurement blocks,
     and relies on the (usually normal-theory) standard errors of the
     measurement blocks.
     The option \code{lv_int_cov} is only relevant if the model contains
     a latent quadratic/interaction term with a component that is itself
     a dependent variable in the structural part (for example,
     \code{m ~ x} and \code{y ~ x + m + m:x}). If \code{TRUE} (the
     default), the covariance between the product term and (the
     disturbance of) every dependent variable that is not affected
     (directly or indirectly) by the product term (here:
     \code{m ~~ m:x}) is a free parameter of the structural model in
     step 2. If \code{FALSE} (always the case before 0.7-4), these
     covariances are fixed to zero; this restriction is not
     part of the structural model (it only holds if the third-order
     moments of the disturbances are zero and, in addition, the means of
     the latent variables are zero, which is not the case if
     \code{marker_int_zero = TRUE}), and it inflates the
     chi-square test statistic of the structural part. The covariances
     between the product term and the variables that are affected by it
     (here: \code{y}) remain implied by the structural model. A
     covariance that is specified in the model syntax (fixed or free) is
     never changed. These additional covariances are not shown in the
     output.
     The
     \code{alpha_correction} option must be
     an integer. Acceptable values are in the range 0 to
     N-1. If zero (the default), no small sample correction is performed,
     and the bias-correction is the same as with local SAM. When equal to N-1,
     the bias-correction is eliminated, and the results are the same as
     naive FSR. Typical values are 0, P+1 (where P is the number of
     predictors in the structural model), P+5, and (N-1)/2.
     The option \code{bias_correction} is either \code{"none"} (the
     default) or \code{"plugin"}. If \code{"plugin"}, the latent
     correlations are corrected for the small-sample attenuation of the
     blockwise step 1 (see the Details section): each latent covariance
     is multiplied by \eqn{1 + \min(c, \kappa (N-1))/(N-1)}, where
     \eqn{c = (1 - \rho^2)/2 + h_k + h_l} is the predicted (stabilized)
     curvature term of the pair, and \eqn{\kappa = 1/2} if \eqn{N \ge
     100} and \eqn{1/4} otherwise. The latent variances are not changed.
     The correction is only applied to the pairs of factors for which the
     prediction is available (see Details); if the corrected latent
     covariance matrix is not positive definite, the correction is shrunk
     (with a warning). The standard errors condition on the correction
     factor: the step-1 jacobian of the latent moments is rescaled by the
     factor, and when a correction was applied the classic two-step
     standard errors (\code{se = "twostep"}, \code{"twostep.robust"},
     \code{"twostep.huber.white"} or \code{"standard"}, which do not see
     the factor) are replaced by \code{se = "local"} with a note;
     \code{se = "bootstrap"} recomputes the correction in every bootstrap
     sample. The summary lists the corrected and uncorrected correlations
     (for pairs where the correction is at least 0.05). Note that the
     correction targets the latent correlations, and hence the
     standardized structural coefficients (exactly so for a saturated
     two-factor regression, as a first-order approximation otherwise);
     the unstandardized coefficients in the marker-variable metric also
     depend on the marker loadings of step 1, whose own small-sample bias
     partly offsets the attenuation and is not corrected, so that in the
     marker metric the corrected unstandardized coefficients can
     overshoot. Use \code{std.lv = TRUE} (or the standardized solution)
     when the correction is requested.}
\item{global_options}{List. Options specific for global SAM method (not
     used for now).}
\item{bootstrap}{List. Only used when \code{se = "bootstrap"}. Typical
     elements of this list are \code{R}: the number of bootstrap samples, and
     \code{type}, which can be set to \code{"ordinary"} (the default) or
     \code{"parametric"}. A single number is also accepted (as in
     \code{sem()}) and is interpreted as \code{R}, the number of bootstrap
     draws.}
\item{output}{Character. If \code{"lavaan"}, a lavaan object is returned. If
    \code{"list"}, a list is returned with all the ingredients from the 
    different stages.}
\item{bootstrap_args}{List. Deprecated, use \code{bootstrap} instead.}
\item{mm_join_constraints}{Logical. If \code{TRUE} (the default), and
    \code{mm_list} is not specified, the measurement blocks that are
    connected by equality or inequality constraints (for example, equal
    factor loadings and intercepts over time) are joined in a single
    measurement block: these constraints can only be imposed if the blocks
    are estimated jointly. A user-specified \code{mm_list} is never
    changed, but a warning is given if constraints involve the parameters
    of more than one measurement block (these constraints are ignored).
    If \code{FALSE}, the measurement blocks are not joined, and the
    constraints between the blocks are silently ignored (the behavior of
    lavaan < 0.7-4). Constraints between groups (for the same measurement
    block) are not affected by this argument: they are always imposed.
    Only used for single-level models (for now).}
}
\details{
    The \code{sam} function automates the SAM approach by first
    estimating the measurement part of the model and then the structural
    part of the model. See the reference for more details.

    Higher-order factor structures are supported (since 0.6-20), and can
    be handled in two ways. By default, the lower-order factors belong to
    the measurement block of their higher-order factor, and only the
    higher-order factors are part of the structural model (and can be used
    in \code{mm_list}). Alternatively (new in 0.7-4), the lower-order
    factors (with their observed indicators) define the measurement
    blocks, and everything else is part of the structural model: the
    factor loadings of the higher-order factors, the residual
    (co)variances of the lower-order factors, and the (co)variances of and
    regressions among the higher-order factors. In step 2, the
    lower-order factors then play the role of the observed variables. This
    alternative is used if \code{mm_list} contains the names of the
    lower-order factors (instead of the higher-order factors), and
    automatically if a lower-order factor is an indicator of more than one
    higher-order factor (for example in a random-intercept decomposition
    of a set of latent variables), or if a lower-order factor is involved
    in a regression. In this setting, the metric of the lower-order
    factors should be set by fixing a factor loading (\code{std.lv = TRUE}
    is not available), and only \code{sam_method = "local"} and
    \code{sam_method = "global"} are available, for continuous
    single-level data, without latent interactions or composites.
    If the model includes a mean structure (for example, a
    second-order growth model), the means of the lower-order factors are
    free parameters in their measurement block, unless the model implies
    that they are zero; these means must be identified within the
    measurement block (for example, by fixing the intercept of a marker
    indicator to zero). In all cases, each measurement block must be
    identified on its own, with unrestricted (co)variances (and means)
    among the latent variables of the block.

    If \code{sam_method} is \code{"local"}, \code{"fsr"} or \code{"cfsr"},
    the structural part of the model is fitted to the estimated latent
    (co)variances (and means) from step 1. This step-2 structural model is
    stored in the \code{@internal} slot of the returned object, and can be
    retrieved by \code{lavInspect(fit, "sam.struc.fit.object")}. The
    functions \code{\link{fitMeasures}} (and
    \code{summary(fit, fit_measures = TRUE)}), \code{\link{lavResiduals}}
    (and \code{summary(fit, residuals = TRUE)}), \code{\link{modindices}},
    \code{\link{lavTestScore}}
    and \code{\link{lavTestLRT}} (when all compared models are local SAM
    models) operate on this structural model: the reported quantities
    describe the fit of the structural part only, conditional on the (fixed)
    measurement model of step 1. When available, the reported (scaled) test
    statistic and the robust fit measures are corrected for the estimation
    of the measurement model in step 1: by default, this is the
    Satorra-Bentler scaled structural test, driven by the asymptotic
    covariance matrix of the latent moments (which accounts for step 1).
    The \code{test} argument may request another member of the
    Satorra-Bentler family for the structural test instead:
    \code{"mean.var.adjusted"}, \code{"scaled.shifted"}, or their
    \code{"corrected"} versions \code{"mean.var.adjusted.corrected"} and
    \code{"scaled.shifted.corrected"} (see \code{\link{lavTest}}), which
    use the unbiased estimator of the second-order trace of Hayakawa
    (2018), computed from the casewise contributions of the observations
    to the latent moments (available for single-group, single-level models
    with continuous indicators, except with \code{se = "local.nt"}; in
    other settings the corrected tests are dropped with a warning).
    Several tests can be combined, for instance
    \code{test = c("satorra.bentler", "mean.var.adjusted.corrected")}.
    The structural model contains all latent variables of the model (not
    only the ones that appear in a regression), together with the observed
    variables that appear in a regression: the variances of the latent
    variables, and their covariances, are structural parameters, estimated
    in step 2 (in a higher-order model, the lower-order factors belong to
    the measurement part, unless they appear in a regression themselves).
    The measurement blocks of step 1 inherit the \code{test} argument as
    well (unless overridden in \code{mm_args}): when a scaled test is
    requested, the block table in the summary shows that (first) scaled
    test statistic (columns \code{Chisq.scaled} and \code{Df.scaled}),
    otherwise the standard chi-square statistic.

    With one factor per measurement block (the default \code{mm_list}), the
    blockwise estimation of the loadings and residual variances in step 1
    induces a small-sample bias in the estimated latent correlations: they
    are attenuated (pulled towards zero) by a factor of approximately
    \eqn{1 - [(1 - \rho^2)/2 + h_k + h_l]/(N - 1)}, where the block terms
    \eqn{h_k} and \eqn{h_l} depend only on the noise-to-signal ratios
    \eqn{\theta_i/\lambda_i^2} of the indicators of the two factors: they
    vanish for reliable indicators, grow quadratically in the noise-to-signal
    ratio, and decrease roughly in proportion to the number of indicators
    per factor. For example, with three indicators per factor, standardized
    loadings of 0.5 and a true correlation of 0.6, the predicted attenuation
    is about -0.13 when \eqn{N = 100} and -0.03 when \eqn{N = 400}; with
    standardized loadings of 0.7 it is -0.03 and -0.01. After step 1,
    \code{sam()} computes this prediction (stabilized as in the analytic
    plug-in correction: noise-to-signal ratios winsorized at three times the
    pooled ratio of their block, relative attenuation capped at 50 percent)
    for every pair of factors that are measured by separate congeneric
    blocks of at least three indicators, when the data are continuous,
    complete and single-level, the measurement blocks are estimated by ML
    without equality constraints, and the ML mapping is used. The
    \code{summary()} lists the latent correlations whose predicted bias is
    at least 0.05 in absolute value; the full results are available through
    \code{lavInspect(fit, "sam_attenuation")}. By default the estimates
    are not corrected; the local option \code{bias_correction = "plugin"}
    applies the analytic plug-in correction (the attenuation factor is
    estimated from the step-1 estimates and divided out of the latent
    correlations; in simulations this removes most of the attenuation for
    \eqn{N \ge 100}, at an RMSE cost of at most a few percent, and does
    better than a bootstrap bias correction in both bias and RMSE).
    The bias is absent when all factors are placed in a single
    measurement block (e.g., \code{mm_list = list(c("f1", "f2", "f3"))}):
    the latent covariance matrix then equals the (bounded) joint ML
    estimate, which keeps the robustness of SAM against a misspecified
    structural model, but gives up the protection against measurement
    misspecification in other blocks. Merging only the weakly measured
    factors into a common block, or using more indicators per factor, are
    intermediate options.

    If \code{sam.method} is \code{"global"}, the returned object is an
    ordinary (joint) lavaan object, and \code{fitMeasures} returns the usual
    fit measures of the joint model. Note, however, that the parameters were
    estimated using a two-step procedure; the behavior of fit measures in
    this setting has not been studied, and they should be interpreted with
    caution.
}
\section{Exogenous covariates and conditional_x}{
    Observed exogenous covariates may enter the structural part of the
    model. With continuous data, they are simply treated as (pseudo) latent
    variables (the default \code{conditional_x = FALSE}), but
    \code{conditional_x = TRUE} is supported as well (single-level
    models): the structural part is then fitted to the latent
    intercepts, the latent-on-covariate slopes, and the residual latent
    (co)variances, all conditional on the covariates.

    With categorical (ordered) data, \code{conditional_x = TRUE} is the
    lavaan default (when exogenous covariates are present), and this is also
    the recommended setting: the covariates are conditioned on (as in a
    probit regression), rather than being absorbed into the joint polychoric
    correlation matrix -- which would (wrongly) treat them as jointly normal,
    a real concern for binary/dummy covariates. In this setting, the
    measurement blocks of step 1 are estimated with
    \code{conditional_x = TRUE} as well (each block latent variable is
    regressed on all exogenous covariates, MIMIC style), so that the
    measurement parameters live on the same conditional latent-response
    scale (\code{Var(y*|x) = 1}, Delta parameterization) as the joint model.
    An \emph{ordered endogenous} variable in the structural part is
    supported too (with or without covariates): it enters the structural
    model on its latent-response scale, while its thresholds are fixed at
    their sample-based values. If the thresholds are equal across groups (or
    if \code{conditional_x = FALSE}), the thresholds (and the scaling factors)
    are estimated: in step 1 (from the data of the outcome only) if
    \code{sam_method = "local"}, and in step 2 if
    \code{sam_method = "global"}. For the theta parameterization, use
    \code{sam_method = "global"}: if \code{sam_method = "local"}, the
    parameters of the ordered outcomes are in the metric of the delta
    parameterization (with a warning).

    When \code{conditional_x = TRUE} is combined with a local
    \code{sam.method}, \code{se = "twostep"} is automatically
    replaced by \code{se = "twostep.robust"}: the classic two-step formula is
    built on the joint information matrix, which does not describe the local
    step-2 estimator in this setting (it underestimates the sampling
    variability, especially for binary covariates). The robust variant is
    computed as a structural-space sandwich here, and coincides with
    \code{se = "local"}.

    When latent interactions are combined with \code{missing = "ml"} (local
    \code{sam.method}), the factor scores that feed the second-order
    (interaction) moments are computed per missing-data pattern, using
    pattern-specific mapping matrices and measurement-error covariances.
    The first-order moments are based on the EM (h1) statistics and remain
    consistent under MAR; the second-order (interaction) layer is
    moment-based, and is consistent under MCAR. Cases for which some factor
    has no observed indicators cannot be scored: they are excluded from the
    interaction moments (with a warning), although they still contribute to
    the first-order moments.

    If the model contains a mean structure, and a latent variable is regressed
    on an observed variable, the intercepts (or thresholds) of the indicators
    are the intercepts given that the observed predictors are zero. They are
    therefore part of step 2 (not step 1), so that the results do not depend
    on the location of the covariates.
    With multiple groups and equal intercepts (and loadings) across groups,
    the same holds for the intercepts of the latent variables. If the
    constraints depend on the origin of the latent variables (for example,
    equal intercepts but free loadings), this is not possible for
    \code{sam_method = "local"}: a warning is given, and
    \code{sam_method = "global"} should be used instead.
    For categorical data, the means of the latent variables are based on the
    thresholds (given the measurement parameters of step 1).

    If \code{std_lv = TRUE}, the (total) variance of a latent variable is one
    if its (residual) variance is fixed to one in the model. If the factor
    loadings are equal across groups, this is only the case in the first
    group; in the other groups, the variances of the latent variables are
    free, and their metric is determined by the factor loadings.

    For multilevel models, \code{conditional_x = TRUE} is replaced by
    \code{conditional_x = FALSE} (with a warning).

    Not (yet) available in combination with \code{conditional_x = TRUE}:
    latent interactions, and the Yuan-Chan
    scaled global test statistic of \code{sam_method = "global"} (the
    standard, unscaled test is reported instead, with a warning).
}
\value{
  If \code{output = "lavaan"}, an object of class
  \code{\linkS4class{lavaan}}, for which several methods
  are available, including a \code{summary} method. If \code{output = "list"},
  a list.
}
\references{
Rosseel and Loh (2021). A structural-after-measurement approach to Structural
Equation Modeling. Psychological Methods. Advance online publication.
https://dx.doi.org/10.1037/met0000503
}
\seealso{
\code{\link{lavaan}}
}
\examples{
## The industrialization and Political Democracy Example 
## Bollen (1989), page 332
model <- ' 
  # latent variable definitions
     ind60 =~ x1 + x2 + x3
     dem60 =~ y1 + a*y2 + b*y3 + c*y4
     dem65 =~ y5 + a*y6 + b*y7 + c*y8

  # regressions
    dem60 ~ ind60
    dem65 ~ ind60 + dem60

  # residual correlations
    y1 ~~ y5
    y2 ~~ y4 + y6
    y3 ~~ y7
    y4 ~~ y8
    y6 ~~ y8
'

fit.sam <- sam(model, data = PoliticalDemocracy,
               mm.list = list(ind = "ind60", dem = c("dem60", "dem65")))
summary(fit.sam)
}
