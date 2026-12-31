\name{lavTestLRT}
\alias{lavTestLRT}
\alias{lavtestLRT}
\alias{LRT}
\alias{lavLRTTest}
\alias{lavLRT}
\alias{anova}
\title{LRT test}
\description{
LRT test for comparing (nested) lavaan models.}
\usage{
lavTestLRT(object, ..., method = "default", test = "default",
           a_method = "delta", scaled_shifted = TRUE,
           check_nested = TRUE,
           type = "Chisq", model_names = NULL)
anova(object, ...)
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaan}}.}
\item{...}{additional objects of class \code{\linkS4class{lavaan}}.}
\item{method}{Character string. The possible options are
  \code{"satorra.bentler.2001"}, \code{"satorra.bentler.2010"},
  \code{"satorra.2000"}, and \code{"standard"}. See details.
  Note that the robust options (\code{"satorra.bentler.2001"},
  \code{"satorra.bentler.2010"} and \code{"satorra.2000"}) require that the
  models were fitted with a robust (scaled) test statistic (for example, using
  \code{estimator = "MLM"} or \code{test = "satorra.bentler"}). If none of the
  models were fitted with a robust test statistic, but a robust \code{method=}
  is requested, a warning is issued, the \code{method=} argument is ignored,
  and a standard (regular) chi-squared difference test is computed instead.}
\item{test}{Character string specifying which scaled test statistics to use,
  in case multiple scaled \code{test=} options were requested when fitting the
  model(s). See details. FMG nested tests can be requested using names such as
  \code{"pall"}, \code{"all"}, \code{"peba4"}, or \code{"pols3"}; the
  convenience value \code{"fmg"} resolves to the recommended nested default.}
\item{a_method}{Character string. The possible options are
  \code{"delta"} (the default), \code{"delta.mixed"} and \code{"exact"}. This
  is only used when method = \code{"satorra.2000"}. If
  \code{a_method = "delta"}, the Jacobians of both models, the weight matrix
  and the (expected) information matrix are all evaluated at the estimates of
  the restricted model. The test statistic does not depend on the
  parameterization of the less restricted model, or on the units of the
  variables. If \code{a_method = "delta.mixed"}, the Jacobian of each model is
  evaluated at its own estimates, and the other matrices at the estimates of
  the less restricted model. This was the default (called \code{"delta"})
  before version 0.7-4, and can be used to reproduce older results, or to
  compare the results with Mplus. If \code{a_method = "exact"}, the Jacobian of
  the constraint function (the matrix A) is computed directly. Note that if
  \code{a_method = "exact"}, the models must be nested in the parameter sense,
  while for the other two options, they only need to be nested in the
  covariance matrix sense.}
\item{scaled_shifted}{Logical. Only used when method = \code{"satorra.2000"}.
  If \code{TRUE}, we use a scaled and shifted test statistic. If \code{FALSE},
  the statistic depends on the test that was used to fit the models: when the
  models were fitted with a mean-and-variance adjusted test
  (\code{test = "mean.var.adjusted"} or \code{"scaled_shifted"}), a mean and
  variance adjusted (Satterthwaite style) difference test is used; when they
  were fitted with a (Satorra-)Bentler scaled test
  (\code{test = "satorra.bentler"}, \code{"yuan.bentler"} or
  \code{"yuan.bentler.mplus"}), a scaled (non-shifted) difference test is used.
  The title printed above the anova table reflects the statistic that is
  actually used.}
\item{check_nested}{Logical. If \code{TRUE} (the default), the nesting of
  each pair of models (in the covariance sense) is verified with the NET
  procedure (Bentler & Satorra, 2010; Asparouhov & Muthen,
  2019): the less restricted model must be able to exactly reproduce the
  model-implied moments of the more restricted model. If a pair of models
  is found \emph{not} to be nested, a warning is issued (the difference
  test is still computed). For a pair of models with \emph{equal} degrees
  of freedom, equivalence (nesting in both directions) is checked instead,
  and the warning states whether the models are equivalent (the difference
  test is meaningless) or not equivalent (the difference test is invalid).
  Pairs that cannot be checked are skipped silently; see
  \code{\link{lavTestNET}} for the details of the procedure (and for its
  limitations). Independently of this argument, several sanity checks are
  carried out to verify that all models were fitted to the same data (see
  the Details section).}
\item{type}{Character. If \code{"Chisq"}, the test statistic for each
  model is the (scaled or unscaled) model fit test statistic. If \code{"Cf"},
  the test statistic for each model is computed by the
  \code{\link{lavTablesFitCf}} function. If \code{"browne.residual.adf"} (alias
  \code{"browne"}) or \code{"browne.residual.nt"}, the standard chi-squared
  difference is calculated from each model's residual-based statistic.}
\item{model_names}{Character vector. If provided, use these model names in
  the first column of the anova table.}
}
\value{
    An object of class anova. When given a single argument, it simply
    returns the test statistic of this model. When given a sequence of
    objects, this function tests the models against one another, after
    reordering the models according to their degrees of freedom.

    The object carries a few (hidden) attributes that record which
    difference test was computed (intended for developers; new in 0.7-3):
    \code{"type"} (the type of test, in canonical spelling, e.g.
    \code{"chisq"} or \code{"browne.residual.nt.model"}), \code{"method"}
    (the method that was used for a scaled difference test, e.g.
    \code{"satorra.bentler.2001"}; \code{"standard"} for an unscaled
    difference test), \code{"test"} (the name of the scaled test statistic
    the difference test was based on, e.g. \code{"satorra.bentler"};
    \code{"standard"} if unscaled) and \code{"scaled"} (logical). For
    scaled difference tests, the attributes \code{"scale"} (and
    \code{"shift"}) contain the scaling factors (and shift parameters).
}
\details{
    The \code{anova} function for lavaan objects simply calls the
    \code{lavTestLRT} function, which has a few additional arguments.

    For models with a casewise likelihood (data-defined, \code{":~"},
    parameters estimated by an external backend; random slopes), no
    chi-square test statistic exists. When all models belong to these
    classes, the models are compared by their log-likelihoods directly:
    twice the difference in log-likelihood between consecutive models
    (ordered by their number of free parameters) is referred to a
    chi-square distribution with the difference in the number of free
    parameters as degrees of freedom. The \code{method}, \code{test} and
    \code{type} arguments are ignored, and such models can not be
    compared with models fitted to summary statistics.

    The chi-squared difference test is only valid when all models are
    (nested and) fitted to the same set of sample statistics. Several
    sanity checks are therefore carried out (in the spirit of
    \code{semTools::net()}): the number of groups, the group labels, the
    (group-specific) numbers of observations, and the observed sample
    statistics must all be identical across models. If any of these
    checks fails, a warning is issued (but the table is still computed).
    In particular, a single-group (pooled) model cannot be compared
    directly with a multiple-group model: their test statistics are
    computed relative to different (saturated) models. Instead, refit the
    pooled model as a multiple-group model in which all parameters are
    constrained to be equal across groups (\code{group_equal = "all"}),
    and compare that model with the unrestricted multiple-group model.
    See the Examples section for an illustration.

    The only \code{test=} options that currently have actual consequences are
    \code{"satorra.bentler"}, \code{"yuan.bentler"}, or \code{"yuan.bentler.mplus"}
    because \code{"mean.var.adjusted"} and \code{"scaled_shifted"} are
    currently distinguished by the \code{scaled_shifted} argument.
    See \code{\link{lavOptions}} for details about the \code{test=} options
    implied by robust \code{estimator=} options. The \code{"default"} is to
    select the first available scaled statistic, if any. To check which test(s)
    were computed when fitting your model(s), use
    \code{lavInspect(fit, "options")$test}.

    If \code{type = "Chisq"} and the test statistics are scaled, a
    special scaled difference test statistic is computed. If \code{method} is
    \code{"satorra.bentler.2001"}, a simple approximation is used
    described in Satorra & Bentler (2001). In some settings,
    this can lead to a negative scaling factor (and hence a negative test
    statistic). In that case, a warning is issued and the unscaled
    chi-squared difference test is reported instead (the \code{"scaled"}
    attribute of the result is then \code{FALSE}). To ensure a positive
    test statistic, we can use the method proposed by
    Satorra & Bentler (2010). This method evaluates the less restricted model
    at the estimates of the restricted model. If the two models use a different
    parameterization (for example, a marker indicator versus
    \code{std.lv = TRUE}), the corresponding parameter values are computed
    first; in this case, the scaling factors for \code{"yuan.bentler"} and
    \code{"yuan.bentler.mplus"} are based on
    \code{observed.information = "h1"}, and the test statistic may be
    somewhat different from the one that is obtained if both models use the
    same parameterization. Alternatively, when \code{method="satorra.2000"},
    the original formulas of Satorra (2000) are used. The latter is used for
    model comparison when \code{...} contains additional (nested) models.
    Even when test statistics are scaled in \code{object} or \code{...},
    users may request the  \code{method="standard"} test statistic,
    without a robust adjustment.

    Conversely, a robust \code{method=} (\code{"satorra.bentler.2001"},
    \code{"satorra.bentler.2010"} or \code{"satorra.2000"}) can only be applied
    when the models were fitted with a robust (scaled) test statistic. If none
    of the models in \code{object} or \code{...} were fitted with a robust test
    statistic, a robust \code{method=} cannot be honored: in that case a warning
    is issued, the \code{method=} argument is ignored, and a standard (regular)
    chi-squared difference test is returned.

    FMG nested tests are available when \code{type = "Chisq"} and
    \code{test} is an FMG test name. The supported nested FMG methods are
    \code{"pall"}, \code{"all"}, \code{"peba"} and \code{"pols"} variants.
    The convenience value \code{"fmg"} resolves to \code{"pall_ug_rls"} for
    single-group comparisons and \code{"pall_ug_ml"} for multiple-group
    comparisons.
    They use the Satorra (2000) UGamma projection; \code{method} may be left
    at \code{"default"} or set to \code{"standard"} or
    \code{"satorra.2000"}. Other nested LRT methods are not used for FMG
    tests.
}
\note{
  If there is a \code{\linkS4class{lavaan}} model stored in
  \code{object@external$h1.model}, it will be added to \code{\dots}
}
\references{
Satorra, A. (2000). Scaled and adjusted restricted tests in multi-sample
analysis of moment structures. In Heijmans, R.D.H., Pollock, D.S.G. & Satorra,
A. (eds.), \emph{Innovations in multivariate statistical analysis}:
\emph{A Festschrift for Heinz Neudecker} (pp.233-247).
London, UK: Kluwer Academic Publishers.

Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square test
statistic for moment structure analysis. \emph{Psychometrika, 66}(4), 507-514.
\doi{10.1007/BF02296192}

Satorra, A., & Bentler, P. M. (2010). Ensuring positiveness of the scaled
difference chi-square test statistic. \emph{Psychometrika, 75}(2), 243-248.
\doi{10.1007/s11336-009-9135-y}

Foldnes, N., Moss, J., & Gronneberg, S. (2024). Improved goodness of fit
procedures for structural equation models. \emph{Structural Equation Modeling:
A Multidisciplinary Journal}, 1-13. \doi{10.1080/10705511.2024.2372028}

Bentler, P. M., & Satorra, A. (2010). Testing model nesting and equivalence.
\emph{Psychological Methods, 15}(2), 111-123. \doi{10.1037/a0019625}

Asparouhov, T., & Muthen, B. (2019). Nesting and equivalence
testing for structural equation models. \emph{Structural Equation Modeling:
A Multidisciplinary Journal, 26}(2), 302-309.
\doi{10.1080/10705511.2018.1513795}

Foldnes, N., Gronneberg, S., & Moss, J. (2026). Penalized eigenvalue block
averaging: Extension to nested model comparison and Monte Carlo evaluations.
\emph{Behavior Research Methods, 58}(4). \doi{10.3758/s13428-026-02968-4}
}
\examples{
HS.model <- '
    visual  =~ x1 + b1*x2 + x3
    textual =~ x4 + b2*x5 + x6
    speed   =~ x7 + b3*x8 + x9
'
fit1 <- cfa(HS.model, data = HolzingerSwineford1939)
fit0 <- cfa(HS.model, data = HolzingerSwineford1939,
            orthogonal = TRUE)
lavTestLRT(fit1, fit0)


## A single-group (pooled) model can NOT be compared directly with a
## multiple-group model; the warning explains why the test is invalid:
HS <- '
    visual  =~ x1 + x2 + x3
    textual =~ x4 + x5 + x6
    speed   =~ x7 + x8 + x9
'
fit.pooled <- cfa(HS, data = HolzingerSwineford1939, meanstructure = TRUE)
fit.groups <- cfa(HS, data = HolzingerSwineford1939, group = "school")
lavTestLRT(fit.pooled, fit.groups) # invalid comparison (warning)

## A valid alternative: refit the pooled model as a multiple-group model
## with all parameters constrained to be equal across groups
fit.pooled2 <- cfa(HS, data = HolzingerSwineford1939, group = "school",
                   group_equal = "all")
lavTestLRT(fit.pooled2, fit.groups) # valid comparison


## When multiple test statistics are selected when the model is fitted,
## use the type= and test= arguments to select a test for comparison.

## refit models, requesting 6 test statistics (in addition to "standard")
t6.1 <- cfa(HS.model, data = HolzingerSwineford1939,
            test = c("browne.residual.adf","scaled.shifted","mean.var.adjusted",
                     "satorra.bentler", "yuan.bentler", "yuan.bentler.mplus"))
t6.0 <- cfa(HS.model, data = HolzingerSwineford1939, orthogonal = TRUE,
            test = c("browne.residual.adf","scaled.shifted","mean.var.adjusted",
                     "satorra.bentler", "yuan.bentler", "yuan.bentler.mplus"))

## By default (test="default", type="Chisq"), the first scaled statistic
## requested will be used. Here, that is "scaled.shifted"
lavTestLRT(t6.1, t6.0)
## But even if "satorra.bentler" were requested first, method="satorra.2000"
## provides the scaled-shifted chi-squared difference test:
lavTestLRT(t6.1, t6.0, method = "satorra.2000")
## == lavTestLRT(update(t6.1, test = "scaled.shifted"), update(t6.0, test = "scaled.shifted"))

## The mean- and variance-adjusted (Satterthwaite) statistic implies
## scaled_shifted = FALSE
lavTestLRT(t6.1, t6.0, method = "satorra.2000", scaled_shifted = FALSE)

## Because "satorra.bentler" is not the first scaled test in the list,
## we MUST request it explicitly:
lavTestLRT(t6.1, t6.0, test = "satorra.bentler") # method="satorra.bentler.2001"
## == lavTestLRT(update(t6.1, test = "satorra.bentler"),
##               update(t6.0, test = "satorra.bentler"))
## The "strictly-positive test" is necessary when the above test is < 0:
lavTestLRT(t6.1, t6.0, test = "satorra.bentler", method = "satorra.bentler.2010")

## Likewise, other scaled statistics can be selected:
lavTestLRT(t6.1, t6.0, test = "yuan.bentler")
## == lavTestLRT(update(t6.1, test = "yuan.bentler"),
##               update(t6.0, test = "yuan.bentler"))
lavTestLRT(t6.1, t6.0, test = "yuan.bentler.mplus")
## == lavTestLRT(update(t6.1, test = "yuan.bentler.mplus"),
##               update(t6.0, test = "yuan.bentler.mplus"))

## To request the difference between Browne's (1984) residual-based statistics,
## rather than statistics based on the fitted model's discrepancy function,
## use the type= argument:
lavTestLRT(t6.1, t6.0, type = "browne.residual.adf")

## Despite requesting multiple robust tests, it is still possible to obtain
## the standard chi-squared difference test (i.e., without a robust correction)
lavTestLRT(t6.1, t6.0, method = "standard")
## == lavTestLRT(update(t6.1, test = "standard"), update(t6.0, test = "standard"))

## FMG nested p-values use the Satorra (2000) UGamma projection
lavTestLRT(fit1, fit0, method = "satorra.2000", test = "pall")

}
