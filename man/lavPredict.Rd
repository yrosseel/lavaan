\name{lavPredict}
\alias{lavPredict}
\alias{lavpredict}
\title{Predict the values of latent variables (and their indicators)}
\description{
The main purpose of the \code{lavPredict()} function is to compute (or
`predict') individual scores for the latent variables in the model
(`factor scores'). NOTE: the goal of this
function is NOT to predict future values of dependent variables as in the
regression framework! (For models with only continuous observed variables, the function \code{lavPredictY()} supports this.)}
\usage{
lavPredict(object, newdata = NULL, type = "lv", method = "EBM",
           transform = FALSE, se = "none", acov = "none",
           label = TRUE, fsm = FALSE, mdist = FALSE, rel = FALSE,
           append_data = FALSE, assemble = FALSE,
           level = 1L, optim_method = "bfgs", eta = NULL,
           parallel = c("auto", "no", "multicore", "snow"),
           ncpus = NULL, cl = NULL,
           drop_list_single_group = TRUE,
           mdist_draws = 2000L, eap_args = list(),
           local_independence = FALSE, ...)
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaan}}.}
\item{newdata}{An optional data.frame, containing the same variables as
the data.frame used when fitting the model in object. For multilevel
models, the cluster variable(s) must be included; the cluster structure
and (for \code{missing = "ml"}) the missing-data patterns are rebuilt
from newdata, so the predictions are conditional on the newdata only
(the cluster labels need not match those of the original data).}
\item{type}{A character string. If \code{"lv"}, estimated values for the latent
variables in the model are computed. If \code{"ov"}, model predicted values for
the indicators of the latent variables in the model are computed. If
\code{"yhat"}, the estimated values for the observed indicators are computed,
given the user-specified values for the latent variables provided by the
\code{eta} argument. For an endogenous observed variable that is not an
indicator (for example \code{y} in \code{y ~ f + w}), the predicted value is
based on the values of the latent variables and the observed values of its
other predictors (or their predicted values, if they are missing or ordered).
If \code{"resid"}, the casewise residuals (the observed
values minus the predicted values of the indicators) are computed. If
\code{"fy"}, densities (or probabilities) are computed for each observed
indicator, given the user-specified values for the latent variables provided
by the \code{eta} argument.}
\item{method}{A character string. In the linear case (when the indicators are
continuous), the possible options are \code{"regression"} or \code{"Bartlett"}.
In the categorical case, the options are \code{"EBM"} for
the Empirical Bayes Modal approach (the posterior mode, also known as MAP),
\code{"EAP"} for the Expected A Posteriori approach (the posterior mean,
obtained by numerical integration; see \code{eap_args}), and \code{"ML"}
for the maximum likelihood approach. The posterior mean is the Bayes
estimator under squared loss, so the EAP scores have the smallest mean
squared error with respect to the true scores; the EBM scores are cheaper
and coincide with the EAP scores when the posterior is symmetric. The pairs
are synonyms: with continuous indicators,
the default \code{"EBM"} (and \code{"EAP"}, since the posterior is then
normal) gives the regression scores and \code{"ML"} gives
the Bartlett scores, and with categorical indicators \code{"regression"} and
\code{"Bartlett"} select the EBM and ML approach respectively. If the model contains residual covariances, the
indicators that are connected by them are treated jointly: their
contribution to the likelihood is a (bivariate or multivariate) normal
probability, computed by a deterministic GHK simulator for blocks of three
or more ordered indicators. For higher-order factors (which have no observed
indicators of their own), the \code{"Bartlett"} scores are computed from the
collapsed measurement model (regressing the observed indicators of the
lower-order factors on the higher-order factors), as in \code{\link{sam}}.}
\item{transform}{Logical. If \code{TRUE}, transform the factor scores (per
group) so that their mean and variance-covariance matrix matches the
model-implied mean and variance-covariance matrix. This may be useful if the
individual factor scores will be used in a follow-up (regression) analysis.
When \code{missing = "ml"}, the factor scores are computed from the observed
indicators only, and the transformation matrix is computed separately for
each missing data pattern, so that both the per-pattern and the pooled factor
scores match the model-implied variance-covariance matrix. Because the
transformation targets the model-implied (not the sample) variance-covariance
matrix, the sample variances of the transformed factor scores are close to,
but not exactly equal to, the model-implied values. If, for some missing data
patterns, all the indicators of a factor are missing, the transformation for
these patterns is based on a pseudo-inverse, and the model-implied
(co)variances involving these factors are only partially restored (a warning
is issued). When \code{conditional_x = TRUE}, the transformation restores the
conditional variance-covariance matrix of the factors given the exogenous
covariates; the total (marginal) variance-covariance matrix of the
transformed factor scores then matches the unconditional model-implied
variance-covariance matrix of the factors. For categorical data, the factor
scores are a nonlinear function of the response pattern, and no closed-form
expression for their variance-covariance matrix exists; the transformation is
therefore based on the empirical variance-covariance matrix of the factor
scores, and as a result, the sample variance-covariance matrix of the
transformed factor scores matches the model-implied variance-covariance
matrix exactly. For factors without observed indicators (higher-order
factors, phantom factors), the factor scores (both the regression and the
Bartlett scores) are an exact linear function of the factor scores of the
factors with observed indicators, and no transformation can give them the
model-implied variance. The transformation is then applied to the factors
with observed indicators only, and the factor scores of the other factors
are the model-implied conditional means given these (transformed) factor
scores: their covariances with the other factors are restored, but their
variance is smaller than the model-implied one (a warning is issued).
Standard errors (\code{se}) and \code{acov} are available for the transformed
factor scores (see \code{se}), and \code{fsm} returns the factor score matrix
that includes the transformation. The resulting factor scores are often called
correlation-preserving factor scores.}
\item{se}{Character. If \code{"none"}, no standard errors are computed.
If \code{"standard"}, standard errors are computed (assuming the
parameters of the measurement model are known). The standard errors are
returned as an attribute. For continuous data, the standard errors are the
square roots of the diagonal of the prediction-error covariance matrix
\eqn{Var(\hat\eta - \eta) = C \Sigma C' - C \Lambda \Psi - \Psi \Lambda' C' +
\Psi}, where \eqn{C} is the factor score coefficient matrix of the scores
that are returned (see \code{fsm}). For regression scores this is the
conditional variance of the factors given the data, for Bartlett scores the
usual \eqn{(\Lambda' \Theta^{-1} \Lambda)^{-1}}; for transformed scores
(\code{transform = TRUE}), \eqn{C} includes the transformation, and the
standard errors are those of the transformed scores. These (naive) standard
errors are the same for every observation with the same missing-data pattern
(and so for every observation when the data are complete). For categorical
data, where the factor scores
are obtained by numerical optimization (\code{method = "EBM"} or
\code{method = "ML"}), the standard errors are based on the curvature of the
objective at the optimum (the inverse of its Hessian, a Laplace/observed
-information approximation) and therefore differ from one response pattern to
the next; for \code{method = "EAP"}, they are the posterior standard
deviations of the latent scores (and \code{acov} returns the posterior
covariance matrix), obtained from the same numerical integration as the
scores; with \code{transform = TRUE}, the sampling covariance matrix of the
transformed scores is obtained by the delta method (the transformation is
linear in the scores). The result is an (nobs x nfactor) matrix per group.}
\item{acov}{Similar to the \code{"se"} argument, but optionally returns the full
sampling covariance matrix of the factor scores as an attribute. For
continuous data this is a single matrix per group; for categorical data it is
a list with one (nfactor x nfactor) matrix per observation.}
\item{label}{Logical. If TRUE, the columns in the output are labeled.}
\item{fsm}{Logical. If TRUE, return the factor score matrix (the coefficient
           matrix \eqn{C} that maps the centered indicators onto the factor
           scores; including the transformation if \code{transform = TRUE})
           as an attribute. Only for numeric data.}
\item{mdist}{Logical. If TRUE, the (squared)
Mahalanobis distances of the factor scores (if \code{type = "lv"}) or
the casewise residuals (if \code{type = "resid"}) are returned as an
attribute. If \code{conditional.x = TRUE}, the distances of the factor
scores are conditional on the exogenous covariates. If there are missing
values, only the observed variables of each case are used.
For two-level models, the distances are based on the estimated
within (or, if \code{level = 2}, between) component of the data, and take into
account the uncertainty about this component (which depends on the cluster
size, and the missing values); the between component is not part of the
distances of the residuals.
If (some of) the data is ordered categorical, the distances
are generalized as in Mansolf and Reise (2017): the continuous distance is
replaced by its expected value over the region of the (multivariate
normally distributed) latent response vector that is consistent with the
observed response pattern; this expectation is approximated by Monte Carlo
integration (using \code{mdist_draws} random draws per distinct response
pattern; the result therefore depends on the state of the random number
generator, and \code{set.seed()} can be used for reproducibility).
Observed continuous variables are conditioned on, and missing values are
integrated out. In this categorical setting, \code{type = "resid"} is
allowed, and returns the expected casewise residuals of the latent
responses (a by-product of the same Monte Carlo integration).}
\item{rel}{Logical. Only used if \code{type = "lv"}. If TRUE,
the factor reliabilities are returned as an attribute. (The squared
values are often called the factor determinacies.)}
\item{append_data}{Logical. Only used when \code{type = "lv"}. If TRUE,
the original data (or the data provided
in the newdata argument) is appended to the factor scores.}
\item{assemble}{Logical. If TRUE,
the separate groups are reassembled into a single data.frame
with a group column, having the same dimensions as the original (or
newdata) dataset.}
\item{level}{Integer. Only used in a multilevel SEM.
Two-level models with categorical data are not supported (yet).
If \code{level = 1}, only factor scores for latent variable
defined at the first (within) level are computed; if \code{level = 2},
only factor scores for latent variables defined at the second (between) level
are computed. For two-level models with \code{missing = "ml"}, the
posterior means of the cluster-level components and of the missing
values (given all the observed data; computed as in the E-step of the
EM algorithm) are used, so that the factor scores are the exact
posterior means given all the observed data (new in 0.7-1).}
\item{optim_method}{Character string. Only used in the categorical case.
If \code{"nlminb"} (the default in 0.5), the \code{"nlminb()"} function is used
for the optimization. If \code{"bfgs"} or \code{"BFGS"} (the default in 0.6),
the \code{"optim()"} function is used with the BFGS method. If
\code{"newton"}, a Newton-Raphson algorithm with analytic derivatives is used
for all the (unique) response patterns at once, which is usually much faster;
if this algorithm does not converge for a response pattern, the BFGS method is
used instead, with a warning.
The choice of the algorithm is visible if
\code{method = "ML"} and no finite ML estimate exists: for example, if all the
(ordered) indicators of a latent variable with positive loadings are in the
lowest (or highest) category, the likelihood keeps increasing if the score goes
to minus (or plus) infinity. For these response patterns, \code{"bfgs"} and
\code{"nlminb"} return \code{NA} or an arbitrary value, while
\code{"newton"} returns the (finite) maximum after adding a very weak prior that
stabilizes the computations, with a very large standard error. None of these
values is a useful score: use \code{method = "EBM"} or \code{"EAP"} instead.}
\item{eta}{An optional matrix, vector or list, containing latent variable
  values. Used for computations when \code{type = "ov"},
  \code{"yhat"}, \code{"resid"} or \code{"fy"}; if not provided, the factor
  scores are computed first. Ignored (with a warning) if
  \code{type = "lv"}. A vector (or a matrix with a single row) contains
  a single set of values, which is used for all the cases. Otherwise, a
  matrix must have a row for every case that is used in the analysis (so
  without the cases that were removed by listwise deletion), in the order
  of the rows of the data (or of \code{newdata}, if provided), with the
  latent variables in the columns; in a multiple group analysis, the rows
  are assigned to the groups automatically. A list must contain a matrix
  per group; for \code{type = "ov"} and \code{"yhat"}, these matrices can
  have any number of rows (for example, a grid of latent variable values).}
\item{parallel}{Character. Only used in the categorical case, where factor
  scores are computed by a per-observation numerical optimization. The options
  are \code{"no"} (serial), \code{"multicore"} (fork-based, not available on
  Windows) and \code{"snow"} (a PSOCK cluster). The default, \code{"auto"},
  uses \code{"multicore"} automatically (on non-Windows platforms) when a
  large number of distinct optimizations is required, and runs serially
  otherwise. If \code{optim_method = "newton"}, the response patterns are
  divided over the processes; this is mainly useful for EAP scores with
  several latent variables, and for models where residual covariances connect
  three or more ordered indicators (the other cases are usually fast enough,
  and \code{"auto"} runs them serially). Because the computation is
  deterministic, the results do not depend on the value of this argument.}
\item{ncpus}{Integer. The number of processes to use in parallel computation.
  By default, this is 2 (following CRAN policy). You may set this to a higher
  value (for example, the number of available cores, minus two) if you wish to
  use more processes.}
\item{cl}{An optional \pkg{parallel} or \pkg{snow} cluster for use when
  \code{parallel = "snow"}. If not supplied, a cluster on the local machine is
  created for the duration of the call.}
\item{drop_list_single_group}{Logical. If \code{FALSE}, the results are
    returned as
    a list, where each element corresponds to a group (even if there is only
    a single group). If \code{TRUE}, the list will be unlisted if there is
    only a single group.}
\item{mdist_draws}{Integer. Only used if \code{mdist = TRUE} and (some of)
    the data is ordered categorical: the number of Monte Carlo draws per
    distinct response pattern used to approximate the expected Mahalanobis
    distances.}
\item{eap_args}{List. Settings for the numerical integration of
    \code{method = "EAP"} (categorical data only). For every response
    pattern, the posterior of the latent scores is integrated by an
    adaptive product Gauss-Hermite rule, centred at the posterior mode and
    scaled by its Laplace covariance matrix, with \code{nodes} nodes per
    latent dimension (by default 21, 11 or 7 for models with one, two, or
    more latent variables). When the product grid would exceed
    \code{max_grid} (default 5000) nodes, importance sampling from the
    same normal approximation is used instead, with \code{draws} (default
    2000) draws and a fixed seed (the random number generator of the
    session is left untouched). With the defaults, models with up to four
    latent variables use the quadrature rule.}
\item{local_independence}{Logical. Only used if (some of) the indicators
    are ordered categorical, and the model contains residual covariances.
    If \code{FALSE} (the default), the indicators that are connected by
    residual covariances are treated jointly when computing the factor
    scores (see \code{method}). If \code{TRUE}, the residual covariances
    are ignored, and the indicators are assumed to be independent given the
    latent variables (local independence); this was the behavior of
    lavaan versions before this option was introduced.}
\item{...}{To support old argument names.}
}
\details{
The \code{predict()} function calls the \code{lavPredict()} function
with its default options.

If there are no latent variables in the model, \code{type = "ov"} will
simply return the values of the observed variables. Note that this function
can not be used to `predict' values of dependent variables, given the
values of independent variables (in the regression sense); see
\code{\link{lavPredictY}} instead.
}
\references{
For an overview (and evaluation) of the various factor score methods, see:

Grice, J. W. (2001). Computing and evaluating factor scores.
\emph{Psychological Methods, 6}(4), 430-450. \doi{10.1037/1082-989X.6.4.430}

For the (continuous) regression and Bartlett methods, see:

Bartlett, M. S. (1937). The statistical conception of mental factors.
\emph{British Journal of Psychology, 28}, 97-104.
\doi{10.1111/j.2044-8295.1937.tb00863.x}

Bentler, P. M., & Yuan, K.-H. (1997). Optimal conditionally unbiased
equivariant factor score estimators. In M. Berkane (Ed.), \emph{Latent
variable modeling and applications to causality} (pp. 259-281). New York:
Springer-Verlag. \doi{10.1007/978-1-4612-1842-5_14}

For the (categorical) Empirical Bayes Modal (EBM) and Maximum Likelihood (ML)
methods, see:

Skrondal, A., & Rabe-Hesketh, S. (2004). \emph{Generalized latent variable
modeling: Multilevel, longitudinal, and structural equation models.} Boca
Raton, FL: Chapman & Hall/CRC.

For the (categorical) Expected A Posteriori (EAP) method, see:

Bock, R. D., & Mislevy, R. J. (1982). Adaptive EAP estimation of ability
in a microcomputer environment. \emph{Applied Psychological Measurement,
6}(4), 431-444. \doi{10.1177/014662168200600405}

For the Mahalanobis distances with ordered categorical data
(\code{mdist = TRUE}), see:

Mansolf, M., & Reise, S. P. (2017). Case diagnostics for factor analysis of
ordered categorical data with applications to person-fit measurement.
\emph{Structural Equation Modeling: A Multidisciplinary Journal, 25}(1),
86-100. \doi{10.1080/10705511.2017.1367926}

For the correlation-preserving factor scores (\code{transform = TRUE}), see:

ten Berge, J. M. F., Krijnen, W. P., Wansbeek, T., & Shapiro, A. (1999). Some
new results on correlation-preserving factor scores prediction methods.
\emph{Linear Algebra and its Applications, 289}(1-3), 311-318.
\doi{10.1016/S0024-3795(97)10007-6}
}
\seealso{
\code{\link{lavPredictY}} to predict y-variables given x-variables.
}
\examples{
data(HolzingerSwineford1939)

## fit model
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '

fit <- cfa(HS.model, data = HolzingerSwineford1939)
head(lavPredict(fit))
head(lavPredict(fit, type = "ov"))


## ---------------------------------------------
## standard errors for the factor scores (se =)
## ---------------------------------------------

## the standard errors are returned as the "se" attribute (a list, one
## (nobs x nfactor) matrix per group)

## for continuous indicators, the (naive) standard errors are the same
## for every observation
fscores <- lavPredict(fit, se = "standard")
attr(fscores, "se")[[1]]

## correlation-preserving (transformed) factor scores: their sample
## variance-covariance matrix matches the model-implied one, and their
## standard errors are those of the transformed scores
fscores <- lavPredict(fit, transform = TRUE, se = "standard")
attr(fscores, "se")[[1]]

## for categorical indicators, the factor scores are obtained by numerical
## optimization, and their standard errors differ from one response pattern
## (observation) to the next

## (a two-factor model is used here, as the numerical optimization and the
##  Monte Carlo integration below both get expensive as the number of
##  ordered indicators grows)
HS.model.ord <- ' visual  =~ x1 + x2 + x3
                  textual =~ x4 + x5 + x6 '
HS.ord <- HolzingerSwineford1939
HS.ord[ , paste0("x", 1:6)] <-
    lapply(HS.ord[ , paste0("x", 1:6)], function(x) ordered(cut(x, 3)))
fit.ord <- cfa(HS.model.ord, data = HS.ord, ordered = paste0("x", 1:6))
fscores <- lavPredict(fit.ord, se = "standard")
head(attr(fscores, "se")[[1]])


## -------------------------------------------------
## casewise Mahalanobis distances (case diagnostics)
## -------------------------------------------------

## continuous data: the squared distances are exact
fscores <- lavPredict(fit, mdist = TRUE)
head(attr(fscores, "mdist")[[1]])

## ordered categorical data: expected (squared) distances of the latent
## responses, obtained by Monte Carlo integration (Mansolf & Reise, 2017);
## set the seed for reproducibility
set.seed(123)
resid.ord <- lavPredict(fit.ord, type = "resid", mdist = TRUE)
## expected casewise residuals of the latent responses:
head(resid.ord)
## expected squared residual-based distances (person fit):
head(attr(resid.ord, "mdist")[[1]])


## ------------------------------------------
## merge factor scores to original data.frame
## ------------------------------------------

idx <- lavInspect(fit, "case.idx")
fscores <- lavPredict(fit)
## loop over factors
for (fs in colnames(fscores)) {
  HolzingerSwineford1939[idx, fs] <- fscores[ , fs]
}
head(HolzingerSwineford1939)


## multigroup models return a list of factor scores (one per group)
data(HolzingerSwineford1939)
mgfit <- update(fit, group = "school", group_equal = c("loadings","intercepts"))

idx <- lavInspect(mgfit, "case.idx") # list: 1 vector per group
fscores <- lavPredict(mgfit)         # list: 1 matrix per group
## loop over groups and factors
for (g in seq_along(fscores)) {
  for (fs in colnames(fscores[[g]])) {
    HolzingerSwineford1939[ idx[[g]], fs] <- fscores[[g]][ , fs]
  }
}
head(HolzingerSwineford1939)

## -------------------------------------
## Use factor scores in subsequent models
## -------------------------------------

## see Examples in semTools package: ?plausibleValues
}
