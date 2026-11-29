\name{growth}
\alias{growth}
\title{Fit Growth Curve Models}
\description{
Fit a Growth Curve model. Only useful if all the latent variables in the model
are growth factors. For more complex models, it may be better to use the
\code{\link{lavaan}} function.}
\usage{
growth(model = NULL, data = NULL, ordered = NULL, aux = NULL, sampling_weights = NULL,
       sample_cov = NULL, sample_mean = NULL, sample_th = NULL,
       sample_nobs = NULL, group = NULL, cluster = NULL, panel = NULL, 
       constraints = "", wls_v = NULL, nacov = NULL, ov_order = "model",
       sampling_weights_cluster = NULL, ...)
}
\arguments{
\item{model}{A description of the user-specified model. Typically, the model
    is described using the lavaan model syntax. See 
    \code{\link{model.syntax}} for more information. Alternatively, a
    parameter table (e.g., the output of the \code{lavParTable()} function) is also
    accepted.}
\item{data}{An optional data frame containing the observed variables used in
    the model. If some variables are declared as ordered factors, lavaan will
    treat them as ordinal variables.}
\item{ordered}{Character vector. Only used if the data is in a data.frame.
    Treat these variables as ordered (ordinal) variables, if they are
    endogenous in the model. Importantly, all other variables will be treated
    as numeric (unless they are declared as ordered in the data.frame.) 
    Since 0.6-4, ordered can also be logical. If TRUE, all
    observed endogenous variables are treated as ordered (ordinal).
    If FALSE, all observed endogenous variables are considered to be numeric
    (again, unless they are declared as ordered in the data.frame.)}
\item{aux}{Character vector. Names of auxiliary observed variables, used to
    make the missing-at-random (MAR) assumption more plausible under missing
    data (continuous data only). With \code{missing = "ml"} they are added to
    the model as saturated correlates (Graham, 2003), affecting the estimates
    and standard errors but hidden from the default output; with
    \code{missing = "two.stage"}/\code{"robust.two.stage"} they enter the
    first-stage EM moments. See the \code{lavaan} function for more details.}
\item{sampling_weights}{A variable name in the data frame containing
    sampling weight information. Depending on the
    \code{sampling_weights_normalization} option, these
    weights may be rescaled (or not) so that their sum equals the number of
    observations (total or per group). In a two-level model, these are the
    weights of the level-1 units within their cluster (see also the
    \code{sampling_weights_cluster} argument for the weights of the
    clusters); they must be strictly positive, and they are rescaled within
    each cluster as determined by the \code{sampling_weights_scaling} option
    (the \code{sampling_weights_normalization} option is then not used for
    these weights).}
\item{sample_cov}{Numeric matrix. A sample variance-covariance matrix.
    The rownames and/or colnames must contain the observed variable names.
    For a multiple group analysis, a list with a variance-covariance matrix
    for each group.}
\item{sample_mean}{A sample mean vector. For a multiple group analysis,
    a list with a mean vector for each group.}
\item{sample_th}{Vector of sample-based thresholds. For a multiple group 
    analysis, a list with a vector of thresholds for each group.}
\item{sample_nobs}{Number of observations if the full data frame is missing
    and only sample moments are given. For a multiple group analysis, a list
    or a vector with the number of observations for each group.}
\item{group}{Character. A variable name in the data frame defining the groups
in a multiple group analysis.}
\item{cluster}{Character. A (single) variable name in the data frame defining the clusters in a two-level dataset.}
\item{panel}{Character. If the data are long panel data (one row per
    person and occasion), the names of the id and the time variable, as in
    \code{panel = c(id = "pid", time = "wave")}. The data are then reshaped
    to wide data (one row per id) before the analysis: the variable
    \code{x} at time 3 becomes \code{x3}, so the model is written for the
    wide variables, by name (\code{x1}, \code{x2}, \ldots) or with indexed
    names (\code{x[t in 1:4]}, see \code{\link{model.syntax}}). An optional
    element \code{sep} is put between the name and the time
    (\code{sep = "_"} gives \code{x_3}). The time variable must contain
    non-negative integers, and every id can have at most one row per
    time; occasions without a row become missing values (use
    \code{missing = "ml"}). Only the wide variables that the model uses
    are created (a name may also be zero-padded, as in \code{x03}).
    Variables that are constant within each id (time-invariant covariates,
    and the \code{group}, \code{cluster} and \code{sampling_weights}
    variables) are kept as a single variable; a variable that changes
    over time must be referred to at a given time. In \code{ordered} and
    \code{aux}, the name of a time-varying variable stands for all its
    wide variables. The rows of the wide data are the ids, in the order of
    their first appearance in the data. In a two-level model (with
    \code{level:} blocks in the syntax), the data are not reshaped: every
    row is an occasion, the id variable is the cluster variable, and the
    model can use lagged variables (\code{y ~ y[t-1]}: the value of
    \code{y} at the previous occasion); see the section on indexed names
    in \code{\link{model.syntax}}.}
\item{constraints}{Additional (in)equality constraints not yet included in the
    model syntax. See \code{\link{model.syntax}} for more information.}
\item{wls_v}{A user provided weight matrix to be used by estimator \code{"WLS"};
    if the estimator is \code{"DWLS"}, only the diagonal of this matrix will be
    used. For a multiple group analysis, a list with a weight matrix
    for each group. The elements of the weight matrix should be in the
    following order (if all data is continuous): first the means (if a
    meanstructure is involved), then the lower triangular elements of the
    covariance matrix including the diagonal, ordered column by column. In
    the categorical case: first the thresholds (including the means for
    continuous variables), then the slopes (if any), the variances of
    continuous variables (if any), and finally the lower triangular elements
    of the correlation/covariance matrix excluding the diagonal, ordered
    column by column.}
\item{nacov}{A user provided matrix containing the elements of (N times)
    the asymptotic variance-covariance matrix of the sample statistics.
    For a multiple group analysis, a list with an asymptotic
    variance-covariance matrix for each group. See the \code{wls_v}
    argument for information about the order of the elements.}
\item{ov_order}{Character. If \code{"model"} (the default), the order of
    the observed variable names (as reflected for example in the output of
    \code{lav_object_vnames()}) is determined by the model syntax. If
    \code{"data"}, the order is determined by the data (either the full
    data.frame or the sample (co)variance matrix). If the \code{wls_v}
    and/or \code{nacov} matrices are provided, this argument is currently
    set to \code{"data"}.}
\item{sampling_weights_cluster}{A variable name in the data frame containing
    the sampling weights of the clusters (level-2 units). Only used for
    two-level models (see the \code{cluster} argument). The variable must be
    constant within each cluster, and all values must be strictly positive.
    The cluster weights are used to weight the contribution of each cluster
    to the (pseudo) loglikelihood; the standard errors (default
    \code{se = "robust.huber.white"}) and the test statistic (default
    \code{test = "yuan.bentler.mplus"}) are based on the cluster-wise
    (weighted) scores. Depending on the \code{sampling_weights_normalization}
    option, the cluster weights may be rescaled (or not) so that the implied
    weights of the level-1 units (the cluster weight times the (scaled)
    level-1 weight, if the \code{sampling_weights} argument is used; the
    cluster weight otherwise) sum to the number of observations (total or
    per group). In a two-level model, sampling weights (at either level) are
    currently only available for estimator \code{"ML"} (or \code{"MLR"})
    and the least-squares estimators (\code{"WLS"}, \code{"DWLS"},
    \code{"ULS"} and their robust variants, but not \code{"GLS"}),
    continuous data, and without \code{conditional_x = TRUE} or
    random slopes. Missing data (\code{missing = "ml"}) can be combined
    with sampling weights (at either level) for estimator \code{"ML"} (or
    \code{"MLR"}) only.}
\item{...}{Many more options can be specified, using 'name = value'.
    See \code{\link{lavOptions}} for a complete list.}
}
\details{
    The \code{growth} function is a wrapper for the more general
    \code{\link{lavaan}} function, using the following default arguments:
    \code{meanstructure = TRUE}, 
    \code{int_ov_free = FALSE}, \code{int_lv_free = TRUE},
    \code{auto_fix_first = TRUE} (unless \code{std_lv = TRUE}),
    \code{auto_fix_single = TRUE}, \code{auto_var = TRUE},
    \code{auto_cov_lv_x = TRUE}, \code{auto_efa = TRUE},
    \code{auto_th = TRUE}, \code{auto_delta = TRUE},
    \code{auto_cov_y = TRUE}, and \code{auto_cov_rv = TRUE} (unless
    \code{mimic = "Mplus"}).
}
\value{
  An object of class \code{\linkS4class{lavaan}}, for which several methods
  are available, including a \code{summary} method.
}
\references{
Yves Rosseel (2012). lavaan: An R Package for Structural Equation
Modeling. Journal of Statistical Software, 48(2), 1-36. 
\doi{10.18637/jss.v048.i02}}
\seealso{
\code{\link{lavaan}}, \code{\link{estimator_iv}}, \code{\link{estimator_js}}
}
\examples{
## linear growth model with a time-varying covariate
model.syntax <- '
  # intercept and slope with fixed coefficients
    i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4
    s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4

  # regressions
    i ~ x1 + x2
    s ~ x1 + x2

  # time-varying covariates
    t1 ~ c1
    t2 ~ c2
    t3 ~ c3
    t4 ~ c4
'

fit <- growth(model.syntax, data = Demo.growth)
summary(fit)
}
