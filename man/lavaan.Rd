\name{lavaan}
\alias{lavaan}
\title{Fit a Latent Variable Model}
\description{
Fit a latent variable model.}
\usage{
lavaan(model = NULL, data = NULL, ordered = NULL, aux = NULL,
       sampling_weights   = NULL,
       sample_cov = NULL, sample_mean = NULL, sample_th = NULL,
       sample_nobs = NULL,
       group = NULL, cluster = NULL, panel = NULL, constraints = "", 
       wls_v = NULL, nacov = NULL, ov_order = "model",
       sampling_weights_cluster = NULL,
       slot_options = NULL, slot_par_table = NULL, slot_sample_stats = NULL,
       slot_data = NULL, slot_model = NULL, slot_cache = NULL,
       sloth1 = NULL,
       ...)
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
\item{aux}{Character vector. Names of auxiliary observed variables. Auxiliary
    variables are not part of the user-specified model; they are used to make
    the missing-at-random (MAR) assumption more plausible under missing data.
    Only available (for now) with continuous data and one of
    \code{missing = "ml"}, \code{"two.stage"} or \code{"robust.two.stage"}.
    With \code{missing = "ml"} or \code{"ml.x"} (full-information ML, and
    an estimator of the ML family), the auxiliary variables
    are added to the model as a block of `saturated correlates' (Graham, 2003):
    each auxiliary variable is freely correlated with every other auxiliary
    variable, with every model observed variable, and has a free mean. The
    (enlarged) model is estimated with casewise FIML, so the auxiliary
    variables affect both the point estimates and the standard errors, while
    leaving the model degrees of freedom unchanged. The baseline model is
    adjusted accordingly (so CFI/TLI remain correct), and the auxiliary
    (nuisance) parameters are hidden from the default output (use
    \code{remove_aux = FALSE} in \code{parameterEstimates()} to show them; they
    are always part of \code{coef()}). In a two-level model, the auxiliary
    variables are saturated correlates at both levels: at each level, they
    are freely correlated with each other and with the model observed
    variables of that level, and their means are part of the between level;
    an auxiliary variable that does not vary within the clusters is part of
    the between level only. With \code{missing = "two.stage"} or
    \code{"robust.two.stage"}, the auxiliary variables are instead included in
    the first-stage EM run that estimates the saturated summary statistics the
    model is fitted to, so they also affect the model estimates; the two-stage
    standard errors account for the auxiliary variables via the augmented
    first-stage asymptotic covariance (Savalei & Bentler, 2009), except when
    fixed-x covariates are present (in which case they fall back to the
    model-only covariance). Binary or ordered/categorical auxiliary variables
    are not supported and are removed (with a warning).}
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
    for each group. If \code{conditional_x = TRUE}, this is the
    \emph{residual} variance-covariance matrix (given the exogenous
    covariates), and the regression intercepts, slopes and covariate moments
    are provided through the attributes \code{res.slopes}, \code{cov.x} and
    \code{mean.x} of \code{sample_cov} (with \code{sample_mean} holding the
    residual intercepts). It is recommended to supply these attributes with
    (dim)names, so that they can be matched against the model's internal
    variable order; unnamed attributes are assumed to be in that internal
    order already.}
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
\item{slot_options}{Options slot from a fitted lavaan object. If provided,
    no new Options slot will be created by this call.}
\item{slot_par_table}{ParTable slot from a fitted lavaan object. If provided,
    no new ParTable slot will be created by this call.}
\item{slot_sample_stats}{SampleStats slot from a fitted lavaan object. 
    If provided, no new SampleStats slot will be created by this call.}
\item{slot_data}{Data slot from a fitted lavaan object. If provided,
    no new Data slot will be created by this call.}
\item{slot_model}{Model slot from a fitted lavaan object. If provided,
    no new Model slot will be created by this call.}
\item{slot_cache}{Cache slot from a fitted lavaan object. If provided,
    no new Cache slot will be created by this call.}
\item{sloth1}{h1 slot from a fitted lavaan object. If provided,
    no new h1 slot will be created by this call.}
\item{...}{Many more options can be specified, using 'name = value'.
    See \code{\link{lavOptions}} for a complete list.}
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
\code{\link{cfa}}, \code{\link{sem}}, \code{\link{growth}}
}
\examples{
# The Holzinger and Swineford (1939) example
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '

fit <- lavaan(HS.model, data=HolzingerSwineford1939,
              auto_var=TRUE, auto_fix_first=TRUE,
              auto_cov_lv_x=TRUE)
summary(fit, fit_measures = TRUE)
}
