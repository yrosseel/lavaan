\name{lavSimulate}
\alias{lavSimulate}
\title{Simulation Study for a Latent Variable Model}
\description{
Run a (Monte Carlo) simulation study: generate many datasets from a
population model, fit an analysis model to each dataset, and summarize the
results (bias, standard errors, coverage, test statistics, fit measures).
The `true' values of the parameters of the analysis model are determined
automatically.}
\usage{
lavSimulate(model = NULL, pop_model = NULL, sample_nobs = NULL,
    data_function = lavSimulateData, data_function_args = list(),
    est_true = NULL, est_true_nobs = 1e6L, ndat = 1000L, cmd = "sem",
    ..., fit_measures = c("cfi", "tli", "rmsea", "srmr"),
    standardized = FALSE, store_slots = c("partable", "test"),
    fun = NULL, show_progress = FALSE, store_failed = FALSE,
    parallel = c("no", "multicore", "snow"),
    ncpus = min(2L, max(1L, parallel::detectCores() - 1L, na.rm = TRUE)),
    cl = NULL, iseed = NULL)
}
\arguments{
\item{model}{The analysis model: the model that is fitted to each dataset.
    Typically, the model is described using the lavaan model syntax. See
    \code{\link{model.syntax}} for more information. Alternatively, a
    parameter table (e.g., the output of the \code{lavParTable()} function)
    is also accepted.}
\item{pop_model}{The population model: the model that is used to generate
    the data. Typically, a lavaan model syntax where the values of all the
    parameters are specified (see \code{\link{lavSimulateData}}).
    Alternatively, a parameter table or a fitted lavaan object. This is a
    shortcut for \code{data_function_args = list(model = )}. The population
    model and the analysis model do not need to be the same.}
\item{sample_nobs}{The sample size of each dataset. For multiple groups, a
    vector with one sample size per group. This is a shortcut for
    \code{data_function_args = list(sample_nobs = )}. If it is not provided,
    the default of the data generating function is used (500 for
    \code{lavSimulateData()}).}
\item{data_function}{Function. The function that generates a dataset (a data
    frame containing the observed variables of the analysis model). The
    default is \code{\link{lavSimulateData}}. Any other function can be
    used; see the Details section to learn how such a function can provide
    the population moments.}
\item{data_function_args}{List. Optional list of arguments that are passed
    to the \code{data_function} function (for example, \code{skewness} and
    \code{kurtosis} for \code{lavSimulateData()}).}
\item{est_true}{Optional. The `true' values of the parameters of the analysis
    model. If \code{NULL} (the default), they are determined automatically
    (see Details). If a numeric vector without names is provided, it should
    contain a value for each row of the parameter table of the analysis
    model. If a numeric vector with names is provided, only the values of
    these parameters are replaced (all other values are still determined
    automatically); the names are either the labels of the parameters, or
    their names as shown by \code{coef()} (for example
    \code{c(b = 0.5, "f1=~y2" = 0.9)}).}
\item{est_true_nobs}{The (approximate) size of the single large dataset
    that is used to determine the `true' values, if the population moments
    are not available (see Details).}
\item{ndat}{Integer. The number of datasets (replications).}
\item{cmd}{Character. The command used to fit the analysis model. The
    possible choices are \code{"sem"}, \code{"cfa"}, \code{"lavaan"},
    \code{"growth"} or \code{"sam"}.}
\item{\dots}{Other named arguments for the function that fits the analysis
    model (for example \code{estimator}, \code{missing}, \code{ordered},
    \code{group} or \code{std_lv}).}
\item{fit_measures}{Character vector. The fit measures that are computed for
    each dataset. Use \code{NULL} if no fit measures are needed.}
\item{standardized}{If \code{TRUE} (or \code{"std_all"}), the standardized
    estimates and their standard errors are computed for each dataset too,
    together with their `true' values. Other options are \code{"std_lv"} and
    \code{"std_nox"}. This takes more time.}
\item{store_slots}{Character vector. Which slots (from a lavaan object)
    should be stored for each dataset? See \code{\link{lavaanList}}. The
    summary of the parameter estimates needs \code{"partable"}, the summary
    of the test statistics needs \code{"test"}.}
\item{fun}{Function. An optional function which when applied to the
    \code{\linkS4class{lavaan}} object (of each dataset) returns the
    information of interest. The results are stored in the \code{funList}
    slot.}
\item{show_progress}{If \code{TRUE}, show information for each dataset.}
\item{store_failed}{Logical. If \code{TRUE}, write (to tempdir()) the dataset
     and (if available) the fitted object when the estimation for a
     particular dataset failed for some reason.}
\item{parallel}{The type of parallel operation to be used (if any). If
    missing, the default is \code{"no"}.}
\item{ncpus}{Integer. The number of processes to be used in parallel
    operation: By default, this is 2 (following CRAN policy). You may set
    this to a higher value (for example, the number of available CPUs).}
\item{cl}{An optional \pkg{parallel} or \pkg{snow} cluster for use if
    \code{parallel = "snow"}. If not supplied, a cluster on the local
    machine is created for the duration of the call.}
\item{iseed}{An integer to set the seed. Or NULL if no reproducible results
    are needed. See \code{\link{lavaanList}}.}
}
\details{
The `true' values (the \code{est_true} column in the summary) are the values
of the parameters of the \emph{analysis} model in the population. They are
not simply copied from the population model: the two models may use a
different parameterization (for example, the variances of the latent
variables are fixed to unity in the population model, while the analysis
model fixes the first factor loading), the analysis model may contain
equality constraints or defined parameters (the \code{:=} operator), or the
analysis model may be misspecified. Unless they are all provided by the user
(the \code{est_true} argument), they are determined as follows:

\enumerate{
\item If the population moments (covariance matrix, means, thresholds) are
available, the analysis model is fitted (once) to these moments, and the
resulting estimates are the `true' values. These values are exact. If the
analysis model does not hold in the population, they are the so-called
pseudo-true values (which depend on the estimator), and the summary says so.
The population moments are provided by the data generating function: the
function is called once, and its output is inspected for an attribute
\code{"fit"} (the lavaan object of the population model, as returned by
\code{lavSimulateData(, return_fit = TRUE)}; this is done automatically if
\code{lavSimulateData()} is the data generating function), or an attribute
\code{"pop_moments"}: a list with elements \code{cov} (a named covariance
matrix), and optionally \code{mean} (a named vector), \code{th} (a named
list, containing for each ordered variable its standardized thresholds; the
rows and columns of these variables in \code{cov} should then contain the
correlations of the underlying latent responses) and \code{nobs}. If there
are multiple groups, each element is a list with one element per group. A
custom data generating function can copy these attributes to its output
(for example, after adding missing values).

\item If the population moments are not available (a custom data generating
function without these attributes), or if they can not be used (multilevel
data, ordered variables that are analysed as continuous variables, ordered
variables with nonnormal latent responses), the analysis model is fitted
(once) to a single large simulated dataset (with about \code{est_true_nobs}
observations). For \code{lavSimulateData()}, the sample size is simply
increased. For other data generating functions, many datasets are stacked
(at most \code{max(1000, ndat)} datasets). These `true' values are not
exact, and the summary shows how large their standard errors are (relative
to the standard deviations of the estimates).

\item If this fails too, a warning is shown, and the `true' values are
\code{NA}. The simulation is still carried out.
}

The stream of random numbers is not disturbed by these computations: the
generated datasets are the same, whether \code{est_true} is provided or not.

Datasets where the estimation did not converge, where an error occurred, or
where an ordered variable has fewer response categories than in the first
dataset, are not used; the summary shows how many datasets were not used,
and why.

If \code{fixed_x = TRUE} (and the data are continuous, with a single group
and a single level), the exogenous covariates are kept fixed across the
datasets, in line with the (conditional) standard errors that are computed
in this setting.
}
\value{
  An object of class \code{\linkS4class{lavaanList}}, for which several
  methods are available. The \code{summary} method shows:
  \itemize{
  \item where the `true' values come from;
  \item for each test statistic: its average and variance, and the
    proportion of datasets where the model is rejected at the 0.10, 0.05 and
    0.01 level;
  \item for each fit measure: its average, standard deviation, and the 5th,
    50th and 95th percentile;
  \item for each parameter: the `true' value (\code{est_true}), the average
    estimate (\code{est_ave}), the bias (\code{est_bias}), the relative bias
    (\code{rel_bias}), the root mean squared error (\code{rmse}), the
    standard deviation of the estimates (\code{se_obs}), the average and the
    median of the standard errors (\code{se_ave}, \code{se_med}) and their
    ratio to \code{se_obs} (\code{se_bias}, \code{se_bias_med}; these should
    be close to one), the average Wald statistic (\code{wald}) and the
    proportion of datasets where the parameter is significant
    (\code{prop_sig}), the average bounds of the confidence interval
    (\code{ci_lower}, \code{ci_upper}) and its coverage (\code{coverage}),
    and the Monte Carlo standard errors of the bias, of \code{se_bias} and
    of the coverage (\code{est_bias_mcse}, \code{se_bias_mcse},
    \code{coverage_mcse}).
  }
  The \code{simulate_args} argument of the \code{summary} method can be used
  to switch off some of these summaries, or to change the level of the
  confidence intervals; see \code{\linkS4class{lavaanList}}. With
  \code{print = FALSE}, the \code{summary} method returns (invisibly) a list
  with the tables (\code{pe}, \code{pe_std}, \code{test},
  \code{fit_measures}). The `true' values are stored in the \code{meta} slot
  (\code{est_true}), together with their origin (\code{est_true_info}), the
  fit measures (\code{fit_measures}) and the status of each dataset
  (\code{status}).
}
\seealso{
\code{\link{lavSimulateData}}, \code{\link{lavaanList}},
class \code{\linkS4class{lavaanList}}
}
\examples{
# the population model: all parameter values are specified
pop.model <- ' f1 =~ 0.8*y1 + 0.7*y2 + 0.6*y3
               f2 =~ 0.8*y4 + 0.7*y5 + 0.6*y6
               f2 ~ 0.4*f1 '

# the analysis model
model <- ' f1 =~ y1 + y2 + y3
           f2 =~ y4 + y5 + y6
           f2 ~ b*f1
           bsq := b*b '

# (only 10 datasets, to keep the example fast; use (at least) ndat = 1000
# in a real simulation study)
set.seed(1234)
sim <- lavSimulate(model, pop_model = pop.model, sample_nobs = 200,
                   ndat = 10)
summary(sim)

# fewer columns
summary(sim, simulate_args = list(mcse = FALSE, se_bias_med = FALSE,
                                  prop_sig = FALSE, rel_bias = FALSE))

# a misspecified analysis model (an omitted cross-loading), nonnormal
# data, and robust standard errors
pop.model2 <- ' f1 =~ 0.8*y1 + 0.7*y2 + 0.6*y3 + 0.3*y4
                f2 =~ 0.8*y4 + 0.7*y5 + 0.6*y6
                f2 ~ 0.4*f1 '
sim2 <- lavSimulate(model, pop_model = pop.model2, sample_nobs = 200,
                    data_function_args = list(skewness = 1, kurtosis = 3),
                    estimator = "MLR", ndat = 10)
out <- summary(sim2, print = FALSE)
out$est_true_info$misspecified
out$test
}
