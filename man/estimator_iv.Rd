\name{estimator_iv}
\alias{estimator_iv}
\alias{iv}
\alias{IV}
\alias{miiv}
\alias{MIIV}
\alias{miivsem}
\alias{MIIVsem}
\alias{instrument}
\alias{instruments}
\alias{sargan}
\alias{Sargan}
\title{Instrumental Variable (MIIV-2SLS) Estimation}
\description{
Estimate a structural equation model using model-implied instrumental
variables and two-stage least squares (MIIV-2SLS), a non-iterative,
equation-by-equation alternative to maximum likelihood (Bollen, 1996).
This page documents how to invoke the estimator, the options that can be
passed via the \code{estimator = list()} argument, how to specify
instruments manually with the \code{|~} operator, and the \code{lavInspect()}
fields that are relevant for IV estimation.
}
\details{
Instead of minimizing a single discrepancy function for the whole model,
MIIV-2SLS estimates each measurement and structural equation separately by
two-stage least squares (2SLS). For each equation, the instruments are other
observed variables in the model that are (under the hypothesized model)
uncorrelated with the equation's composite error term: the \emph{model-implied
instrumental variables} (MIIVs). Because the equations are estimated
separately, a misspecification in one equation does not necessarily propagate
to the others, the method is non-iterative, and no starting values are
required.

The estimator is selected by setting \code{estimator = "IV"} (the alias
\code{"MIIV"} is also accepted; names are case-insensitive), for example
\preformatted{    fit <- sem(model, data = Data, estimator = "IV")}

Estimation proceeds in two stages. In the first stage, the \emph{directed}
effects (factor loadings and regression coefficients) are estimated
equation-by-equation by 2SLS. In the second stage, the \emph{undirected}
effects (residual variances and covariances) are estimated by a weighted
least-squares step applied to the residual moments. Standard errors are
available for both stages (see the options below). The \code{summary()}
header reports them as \code{Delta} (all analytic standard errors for the
non-iterative estimators are delta-method expressions over the sample
moments), followed by the methods used for the two parts of the model
(\code{iv_vcov_stage1}, \code{iv_vcov_stage2}) and the flavor of the
moment covariance (\code{Gamma matrix: NT}, \code{ADF} or \code{TS}).

Both continuous and ordered-categorical data are supported (for ordered data,
the polychoric-based PIV estimator of Bollen & Maydeu-Olivares, 2007 is used).
The observed variables can also be a mix of numeric and ordered variables: the
sample statistics are then the thresholds, the means and variances of the
numeric variables, and the polychoric and polyserial correlations and the
covariances (the numeric variables keep their own metric), and the standard
errors are based on the asymptotic covariance matrix of all these statistics.
In the mixed setting, the intercept of a numeric marker indicator is fixed to
zero and the mean of its factor is freely estimated (as for continuous data);
the mean of a factor with an ordered marker indicator is fixed to zero. The
thresholds, the intercepts of the numeric variables and the latent means are
then solved jointly from the sample thresholds and means: if a latent mean is
not zero, the thresholds of the ordered indicators of that factor are no
longer equal to the sample thresholds.
In a multiple-group analysis of ordered data, the thresholds can be
constrained to be equal across groups (e.g.
\code{group_equal = c("loadings", "thresholds")}). The scaling factors
(\code{~*~}) and the intercepts of the ordered variables are then free in the
second and later groups (delta parameterization). A free scaling factor is
estimated first, from the thresholds only: it is the slope of the
least-squares regression of the sample thresholds of the variable in that
group on its sample thresholds in the group(s) where the scaling factor is
fixed. This needs at least two thresholds (three response categories) of the
variable that are equal across these groups; otherwise, an error is produced.
The first stage then uses the sample statistics rescaled to the metric of the
latent response variables of the model (where the loadings can be pooled
across groups), and the thresholds, intercepts and latent means are again
solved jointly. The standard errors of all the parameters take the sampling
variability of the scaling factors into account. Equality constraints among
the scaling factors and external instruments are not supported in combination
with free scaling factors.
The theta parameterization (\code{parameterization = "theta"}) is also
supported. The residual variances of the latent response variables are then
fixed (to one), and their total variances are no longer one: the scaling
factor of a latent response is the square root of the ratio of its unique
variance in the correlation metric and its residual variance in the model. The
unique variances are estimated first, by a preliminary fit in the correlation
metric that ignores all equality constraints (per-equation 2SLS, followed by
ULS for the variances and covariances); if the residual variance of an
ordered variable is free (in the second and later groups, if the thresholds
are equal across groups), its scaling factor is based on the thresholds, as
above. The sample statistics are then rescaled to the metric of the latent
response variables of the model, the first stage (including the pooling
of equal parameters) and the second stage are computed in that metric, and
the thresholds, intercepts and latent means are solved jointly. Without
equality constraints, the standardized solution and the test statistic are
identical to those of the delta parameterization. The standard errors are
based on a numerical Jacobian of the complete estimator (and the covariance
matrix of the parameters has no zero blocks). External instruments are not
supported in combination with the theta parameterization.

The covariance matrix of the parameters is assembled block by block (the
directed parameters, per equation for the \code{"lm.vcov"} flavours; the
variances and covariances; the thresholds). The covariances between these
blocks (and between the equations) are based on the delta method (the
Jacobians of the blocks over the sample statistics, combined with the
covariance matrix of the sample statistics), rescaled to the standard errors
of the blocks. They are needed for the standard errors of functions that
combine parameters of different blocks or equations: the standardized
solution, defined parameters (\code{:=}), and Wald tests. (They remain zero
for external instruments with continuous data, for the raw-data engine
without a moment Jacobian, and if \code{iv_vcov_stage1 = "none"}.)

Simple equality constraints (e.g. equal factor loadings) and general linear
equality constraints (e.g. \code{a == 2*b}) are honored. Multiple groups are
supported, with standard errors (for continuous, two-stage-missing and
categorical data), including the mean structure and cross-group equality
constraints for measurement invariance testing (configural, metric and scalar,
e.g. via \code{group_equal = c("loadings", "intercepts")}). For scalar
invariance the latent-mean (and intercept) estimates are obtained by a joint
GLS solve over the mean structure (see \code{iv_mean_structure}), which matches
the maximum likelihood mean estimates given the model-implied covariance
matrix. The IV estimator is restricted to single-level models.

\subsection{Estimator options}{

Options specific to the IV estimator are passed as named elements of a list
to the \code{estimator} argument, alongside the estimator name:
\preformatted{    fit <- sem(model, data = Data,
               estimator = list(estimator = "IV",
                                iv_varcov_method = "2RLS",
                                iv_sargan_adjust = "BH"))}

The option names use snake_case. For backward compatibility, dot.case names
(e.g. \code{iv.varcov.method}) are also accepted and silently converted.

\describe{
  \item{\code{iv_method}:}{Character. The instrumental-variable method used
    for the first-stage (directed) coefficients. One of \code{"2SLS"}
    (two-stage least squares, the default), \code{"LIML"} (limited-information
    maximum likelihood; Anderson & Rubin, 1949) or \code{"FULLER"} (Fuller's,
    1977, modification of LIML). All three are k-class estimators computed
    from the same per-equation sample moments: 2SLS uses \eqn{k = 1}, LIML
    uses \eqn{k = \lambda}, the smallest generalized eigenvalue of the
    (outcome, regressors) covariance matrix relative to its conditional
    (given the instruments) counterpart, and Fuller uses
    \eqn{k = \lambda - c/(N - n_z - 1)} with \eqn{n_z} the number of
    instruments (see \code{iv_fuller_c}). For an exactly identified equation
    \eqn{\lambda = 1}, so LIML and 2SLS coincide. The estimators are
    asymptotically equivalent, but with many (weak) instruments 2SLS can
    exhibit substantial finite-sample bias, which LIML largely avoids;
    Fuller's modification in addition ensures finite moments. LIML and
    FULLER therefore allow retaining the full set of model-implied
    instruments (and their overidentifying restrictions) without an
    instrument-selection step (Maydeu-Olivares, Fisher, Bollen & Rosseel,
    2026).}
  \item{\code{iv_fuller_c}:}{Numeric. The positive constant \eqn{c} of the
    Fuller (1977) correction \eqn{k = \lambda - c/(N - n_z - 1)}; only used
    when \code{iv_method = "FULLER"}. Default is \code{1} (approximately
    unbiased estimates); \code{c = 4} is sometimes used to minimize the mean
    squared error.}
  \item{\code{iv_samplestats}:}{Logical. If \code{TRUE} (the default), the
    equations are estimated from the sample moments (covariances and means)
    rather than from the raw data. This is required for categorical data and
    when only sample moments are provided as input.}
  \item{\code{iv_varcov_method}:}{Character. The second-stage method used to
    estimate the residual variances and covariances. One of \code{"ULS"},
    \code{"GLS"}, \code{"2RLS"}, \code{"RLS"} or \code{"NONE"}. Default is
    \code{"RLS"} (reweighted least squares). For categorical data, \code{"ULS"}
    is used. If \code{"NONE"}, the variance/covariance parameters are not
    estimated.}
  \item{\code{iv_sargan}:}{Logical. If \code{TRUE} (the default),
    overidentification tests are computed for each overidentified equation. Two
    tests are reported side by side: the classical Sargan test (Sargan, 1958),
    which assumes normality (continuous data) and is not valid for polychoric
    correlations; and a robust, residual-based test that is valid more
    generally. The robust test is Browne's (1984) residual statistic applied to
    the single equation, computed with the asymptotic covariance matrix (ACOV)
    of the sample statistics: the distribution-free (ADF) ACOV of the sample
    covariances for continuous data (so it is robust to non-normality, and is
    then equivalent to Hansen's overidentification test), or the polychoric
    ACOV for categorical data. Both tests share the same degrees of freedom
    (number of instruments minus number of regressors). For continuous data
    with missing values the robust test is not available. The results can be
    retrieved with \code{lavInspect(fit, "sargan")} (or, equivalently,
    \code{lavInspect(fit, "hansen")}).}
  \item{\code{iv_sargan_adjust}:}{Character. A multiple-comparison adjustment
    applied to the per-equation overidentification p-values, using any method
    accepted by \code{\link[stats]{p.adjust}} (\code{"holm"}, \code{"hochberg"},
    \code{"hommel"}, \code{"bonferroni"}, \code{"BH"}, \code{"BY"},
    \code{"fdr"}, or \code{"none"}). Default is \code{"none"}. When a method
    other than \code{"none"} is requested, extra \code{sargan.pval.adj} and
    \code{browne.pval.adj} columns are added to the table returned by
    \code{lavInspect(fit, "sargan")}.}
  \item{\code{iv_weak}:}{Character. How to respond to weak instruments,
    diagnosed per equation by the first-stage F-statistic (Staiger & Stock,
    1997). One of:
    \describe{
      \item{\code{"warn"}:}{(the default) report the affected equations and
        their first-stage F, and suggest supplying stronger instruments
        manually; the estimates are not changed.}
      \item{\code{"prune"}:}{greedily drop the weakest excess instruments from
        weak, overidentified equations (never below just-identified) and report
        what was dropped.}
      \item{\code{"none"}:}{skip the weak-instrument check.}
    }}
  \item{\code{iv_weak_threshold}:}{Numeric. The first-stage F-statistic below
    which instruments are deemed weak. Default is \code{10}.}
  \item{\code{iv_vcov_stage1}:}{Character. The standard-error method for the
    first-stage (directed) coefficients. One of \code{"lm.vcov"},
    \code{"lm.vcov.dfres"}, \code{"gamma"} or \code{"none"}. Default is
    \code{"lm.vcov.dfres"} for continuous data and \code{"gamma"} for
    categorical data. The \code{"gamma"} method requires
    \code{iv_samplestats = TRUE}. When the model contains \emph{simple}
    equality constraints among the directed coefficients (e.g. equal factor
    loadings), the \code{"lm.vcov"}/\code{"lm.vcov.dfres"} methods use a
    variance-weighted restricted-2SLS covariance for the constrained
    coefficients (as in the MIIVsem package); set \code{iv_vcov_stage1 =
    "gamma"} to obtain the delta-method (moment-Jacobian) standard errors
    instead.}
  \item{\code{iv_vcov_stage2}:}{Character. The standard-error method for the
    second-stage (undirected) parameters. One of \code{"h2"}, \code{"delta"}
    or \code{"none"}. Default is \code{"h2"}. The \code{"h2"} method requires
    \code{iv_samplestats = TRUE}.}
  \item{\code{iv_vcov_gamma_modelbased}:}{Logical. If \code{TRUE} (the
    default), the normal-theory weight matrix (gamma) used for the standard
    errors is based on the model-implied covariance matrix; if \code{FALSE},
    it is based on the unrestricted (H1) sample covariance matrix.}
  \item{\code{iv_gamma}:}{Character. The covariance matrix of the sample
    statistics (gamma) used for the standard errors with complete continuous
    data. If \code{"nt"} (the default), the normal-theory version is used. If
    \code{"adf"}, the distribution-free (ADF) version is used: the standard
    errors of all the parameters are then delta-method standard errors
    (\code{iv_vcov_stage1} is set to \code{"gamma"}), and the default test
    statistic is \code{"browne.residual.adf"}. The ADF version is the default
    if sampling weights are used, and it is implied by \code{se = "robust"}.
    It requires the raw data and \code{iv_samplestats = TRUE}, and it is not
    (yet) available in combination with external instruments. This argument
    is ignored for categorical data (always ADF) and for two-stage missing
    data.}
  \item{\code{iv_mean_structure}:}{Character. How the free mean-structure
    parameters (observed intercepts and latent means) are estimated. With
    \code{"wls"} (the default) they are obtained by a joint GLS solve that fits
    the model-implied means to the sample means across all groups, pooling
    parameters that are constrained equal across groups (e.g. intercepts for
    scalar invariance); this matches the maximum likelihood mean estimates
    (given the model-implied covariance matrix). With \code{"moments"} the
    intercepts are recomputed per equation and shared intercepts are pooled by
    a (simpler) nobs-weighted average. The two agree unless intercepts are
    constrained across groups (scalar invariance). This argument is ignored
    for categorical data, where the thresholds, intercepts and latent means
    (if any) are solved jointly from the sample thresholds and the means of
    the numeric variables.}
  \item{\code{iv_vcov_jack_numerical}, \code{iv_vcov_jaca_numerical},
    \code{iv_vcov_jacb_numerical}:}{Logical. If \code{TRUE}, the corresponding
    Jacobians used in the standard-error computation are obtained numerically
    rather than from analytic expressions. The default is \code{FALSE}; these
    are mainly intended for checking the analytic derivatives.}
  \item{\code{iv_mimic_ml}:}{Logical. If \code{FALSE} (the default), the IV
    estimator uses unbiased divisors: the sample covariance matrix is divided
    by \eqn{N-1} (\code{sample_cov_rescale = FALSE}) and the per-equation
    residual variances (the RSS terms entering the standard errors and the
    Sargan test) use the \eqn{N-P} divisor. If \code{TRUE}, the maximum
    likelihood divisor \eqn{N} is used throughout: the sample covariance is
    rescaled to the ML divisor \eqn{N} and the residual variances use the
    \eqn{N} divisor as well. As a result, for just-identified models the IV
    point estimates and standard errors match the ML solution exactly.}
}
}

\subsection{Specifying instruments manually (the \code{|~} operator)}{

By default lavaan determines the model-implied instruments for each equation
automatically. The \code{|~} operator overrides this choice for a specific
equation: the left-hand side is the dependent variable of the equation (for a
latent variable, its scaling indicator), and the right-hand side lists the
instruments to use.

\preformatted{    model <- '
        ind60 =~ x1 + x2 + x3
        dem60 =~ y1 + y2 + y3 + y4
        dem60 ~ ind60
        # use only x2 and x3 as instruments for the 
        # dem60 ~ ind60 equation
        y1 |~ x2 + x3
    '
    fit <- sem(model, data = PoliticalDemocracy, estimator = "IV")}

This is useful when the automatically selected instruments are weak (see
\code{iv_weak} above) or when subject-matter knowledge suggests a different
set of instruments.

\emph{External instruments.} The instruments listed on the right-hand side of
\code{|~} need not be part of the model. If an instrument is an observed
variable that does not otherwise appear in the model (it is not an indicator,
a predictor, an outcome, or otherwise mentioned), it is treated as an
\emph{external} instrument: it is read from the data so that its covariances
with the model variables are available to the 2SLS estimator, but it never
enters the model-implied summary statistics. The model degrees of freedom, the
fit measures, and the model-implied moments are therefore exactly the same as
if the instrument had not been mentioned; only the equations for which it is
used are affected. External instruments require raw data (a \code{data=}
argument); they are not available when only sample moments are supplied. For
categorical data the external instruments must themselves be ordered
(categorical); the augmented polychoric correlations and the asymptotic
covariance of the sample statistics are then used for the estimates and the
standard errors. Single-group and multiple-group categorical models are
supported, but (for now) not equality constraints among the directed
coefficients (e.g. measurement invariance) together with external instruments.

\preformatted{    ## z is not part of the model; it is used only as an
    ## instrument for the (endogenous) regression y ~ x
    model <- '
        y ~ x
        y |~ z
    '
    fit <- sem(model, data = Data, estimator = "IV")}

For external instruments the point estimates and the directed-coefficient
(loading and regression) standard errors are the usual 2SLS quantities. The
second-stage (residual variance and covariance) standard errors also account
for the sampling variability of the instrument moments: the directed
coefficients depend on the instrument-model covariances, and this uncertainty
is propagated into the variance/covariance parameters through the full
(augmented) moment Jacobian.
}

\subsection{Missing data}{

For continuous data with missing values, the IV estimator defaults to a
two-stage (FIML) approach: the saturated mean vector and covariance matrix are
estimated by the EM algorithm, the model is then estimated from these moments,
and the standard errors are corrected for the additional uncertainty stemming
from the EM estimates (Savalei & Bentler, 2009). This default is used when the
data contain missing values and the user does not set the \code{missing}
argument; \code{missing = "ml"} is interpreted as a request to handle
missing values and mapped to \code{"two.stage"} as well. Set
\code{missing = "robust.two.stage"} for sandwich-corrected
standard errors (Savalei & Falk, 2014), or \code{missing = "listwise"} to
delete incomplete cases instead. Two-stage missing-data estimation is also
available for multiple-group models.
}

\subsection{Robust standard errors and sampling weights}{

For complete continuous data, the default standard errors and the default
test statistic are based on normal theory. Setting \code{se = "robust"} (or
\code{estimator_args = list(iv_gamma = "adf")}) replaces the normal-theory
covariance matrix of the sample statistics by the distribution-free (ADF)
version: the standard errors are then robust against non-normality, and the
default test statistic is Browne's residual-based ADF statistic
(\code{test = "browne.residual.adf"}).

If sampling weights are used (the \code{sampling_weights} argument), the
parameters are estimated from the weighted sample statistics, and the ADF
version (which then reflects the sampling weights) is used by default; the
normal-theory standard errors ignore the sampling weights and are too small.
For categorical data, the standard errors and the test statistic are always
based on the (weighted) ADF covariance matrix of the sample statistics.
}

\subsection{Multiple groups and measurement invariance}{

Multiple-group models are supported, with point estimates and standard errors
for continuous, two-stage-missing and categorical data. Cross-group equality
constraints are imposed in the usual way, either through shared parameter
labels in the model syntax or through the \code{group_equal} argument, so the
standard measurement-invariance sequence is available: configural
(\code{group_equal = NULL}), metric (\code{group_equal = "loadings"}) and
scalar (\code{group_equal = c("loadings", "intercepts")}).

A parameter that is constrained equal across groups is estimated by pooling the
information from all groups; for a configural model the per-group estimates (and
their standard errors) reproduce the separate single-group fits. The mean
structure (observed intercepts and latent means) is estimated by a joint GLS
solve over all groups (see \code{iv_mean_structure}), which reproduces the
maximum likelihood mean estimates given the model-implied covariance matrix.
}

\subsection{Inspecting the instruments and the Sargan test}{

Several \code{\link{lavInspect}} fields are specific to IV estimation:
\describe{
  \item{\code{lavInspect(fit, "iv")}:}{(aliases \code{"miiv"},
    \code{"instruments"}) a per-equation table with the dependent variable
    (\code{lhs}), the regressors (\code{rhs}), the observed variables actually
    used (\code{lhs_new}, \code{rhs_new}), the equation type (\code{type}:
    \code{"miiv"}, \code{"ols"} or \code{"user"}), and the instruments
    (\code{iv}) for that equation.}
  \item{\code{lavInspect(fit, "sargan")}:}{a per-equation table with the
    overidentification tests: the degrees of freedom (\code{df}), the classical
    Sargan statistic (\code{sargan.stat}) and its p-value (\code{sargan.pval}),
    and the robust Browne residual-based statistic (\code{browne.stat}) and its
    p-value (\code{browne.pval}); see \code{iv_sargan} above. For categorical
    data the classical Sargan p-value is \code{NA} (not valid), so use the
    \code{browne.*} columns. Adjusted p-values (\code{sargan.pval.adj} and
    \code{browne.pval.adj}) are added when \code{iv_sargan_adjust} is set.
    \code{lavInspect(fit, "hansen")} is an alias. When
    \code{iv_method = "LIML"} or \code{"FULLER"}, the 2SLS first-order
    conditions no longer hold and the classical Sargan form is replaced by
    the Anderson & Rubin (1949) likelihood-ratio statistic
    \eqn{N \log(\hat\lambda)}, where \eqn{\hat\lambda} is the minimized
    LIML variance ratio (the smallest eigenvalue of the LIML problem; Fuller
    uses the same \eqn{\hat\lambda}). This is the maximum likelihood
    chi-square statistic of the single-equation instrumental-variables
    regression model (\code{y ~ x}, \code{x ~ z}, \code{y ~~ x}) fitted with
    the normal likelihood. It is reported in columns \code{lr.stat} and
    \code{lr.pval} with the same degrees of freedom.}
  \item{\code{lavInspect(fit, "eqs")}:}{the underlying per-equation
    information.}
}
}
}
\references{
Anderson, T. W., & Rubin, H. (1949). Estimation of the parameters of a single
equation in a complete system of stochastic equations. \emph{The Annals of
Mathematical Statistics}, 20(1), 46-63.

Bollen, K. A. (1996). An alternative two stage least squares (2SLS) estimator
for latent variable equations. \emph{Psychometrika}, 61(1), 109-121.

Fuller, W. A. (1977). Some properties of a modification of the limited
information estimator. \emph{Econometrica}, 45(4), 939-953.

Maydeu-Olivares, A., Fisher, Z. F., Bollen, K. A., & Rosseel, Y. (2026).
Model-implied instrumental variables with many instruments: LIML estimation
and goodness-of-fit testing. Working paper.

Bollen, K. A., & Maydeu-Olivares, A. (2007). A polychoric instrumental variable
(PIV) estimator for structural equation models with categorical variables.
\emph{Psychometrika}, 72(3), 309-326.

Browne, M. W. (1984). Asymptotically distribution-free methods for the analysis
of covariance structures. \emph{British Journal of Mathematical and Statistical
Psychology}, 37(1), 62-83.

Sargan, J. D. (1958). The estimation of economic relationships using
instrumental variables. \emph{Econometrica}, 26(3), 393-415.

Savalei, V., & Bentler, P. M. (2009). A two-stage approach to missing data:
Theory and application to auxiliary variables.
\emph{Structural Equation Modeling}, 16(3), 477-497.

Savalei, V., & Falk, C. F. (2014). Robust two-stage approach outperforms robust
full information maximum likelihood with incomplete nonnormal data.
\emph{Structural Equation Modeling}, 21(2), 280-302.

Staiger, D., & Stock, J. H. (1997). Instrumental variables regression with weak
instruments. \emph{Econometrica}, 65(3), 557-586.
}
\seealso{
\code{\link{lavaan}}, \code{\link{sem}}, \code{\link{lavOptions}},
\code{\link{lavInspect}}.
}
\examples{
## The classic Bollen (1989) Political Democracy example
model <- '
  # measurement model
    ind60 =~ x1 + x2 + x3
    dem60 =~ y1 + y2 + y3 + y4
    dem65 =~ y5 + y6 + y7 + y8
  # regressions
    dem60 ~ ind60
    dem65 ~ ind60 + dem60
'

## fit using MIIV-2SLS instead of maximum likelihood
fit <- sem(model, data = PoliticalDemocracy, estimator = "IV")
summary(fit)

## the model-implied instruments used for each equation
lavInspect(fit, "iv")

## the per-equation Sargan overidentification tests
lavInspect(fit, "sargan")

## pass estimator options via estimator = list(...)
fit2 <- sem(model, data = PoliticalDemocracy,
            estimator = list(estimator = "IV",
                             iv_varcov_method = "2RLS",
                             iv_sargan_adjust = "BH",
                             iv_weak = "warn"))
lavInspect(fit2, "sargan")

## LIML instead of 2SLS (less finite-sample bias with many instruments);
## the per-equation overidentification test is then the Anderson-Rubin
## likelihood-ratio statistic N log(lambda)
fit.liml <- sem(model, data = PoliticalDemocracy,
                estimator = list(estimator = "IV", iv_method = "LIML"))
lavInspect(fit.liml, "sargan")

## Fuller-LIML with the default c = 1
fit.fuller <- sem(model, data = PoliticalDemocracy,
                  estimator = list(estimator = "IV", iv_method = "FULLER"))

## specify instruments manually with the |~ operator:
## use only x2, x3 as instruments for the dem60 ~ ind60 equation
model.iv <- '
    ind60 =~ x1 + x2 + x3
    dem60 =~ y1 + y2 + y3 + y4
    dem60 ~ ind60
    y1 |~ x2 + x3
'
fit3 <- sem(model.iv, data = PoliticalDemocracy, estimator = "IV")
lavInspect(fit3, "iv")

\dontrun{
## equality constraints are honored (here: equal loadings across factors)
model.eq <- '
    ind60 =~ x1 + x2 + x3
    dem60 =~ y1 + a*y2 + b*y3 + c*y4
    dem65 =~ y5 + a*y6 + b*y7 + c*y8
    dem60 ~ ind60
    dem65 ~ ind60 + dem60
'
fit4 <- sem(model.eq, data = PoliticalDemocracy, estimator = "IV")
coef(fit4)

## multiple groups: metric measurement invariance (equal loadings)
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '
fit.metric <- sem(HS.model, data = HolzingerSwineford1939, estimator = "IV",
                  group = "school", group_equal = "loadings")
summary(fit.metric)
}
}
\keyword{models}
\keyword{regression}
