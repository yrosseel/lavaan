\name{lavaanList-class}
\docType{class}
\alias{lavaanList-class}
\alias{coef,lavaanList-method}
\alias{summary,lavaanList-method}

\title{Class For Representing A List of (Fitted) Latent Variable Models}
\description{The \code{lavaanList} class represents a collection of (fitted)
  latent variable models, fitted to a (potentially large) number of datasets.
  It contains information about the model (which is always the same),
  and, for every dataset, a set of (user-specified) slots from a regular
  lavaan object.}
\section{Objects from the Class}{
Objects can be created via the
  \code{\link{cfaList}}, \code{\link{semList}}, or
  \code{\link{lavaanList}} functions.
}
\section{Slots}{
  \describe{
    \item{\code{version}:}{The lavaan package version used to create this object}
    \item{\code{call}:}{The function call as returned by \code{match.call()}.}
    \item{\code{Options}:}{Named list of options that were provided by
      the user, or filled-in automatically.}
    \item{\code{ParTable}:}{Named list describing the model parameters. Can be coerced to a data.frame. In the documentation, this is called the `parameter table'.}
    \item{\code{pta}:}{Named list containing parameter table attributes.}
    \item{\code{Data}:}{Object of internal class \code{"Data"}: information
about the data.}
    \item{\code{Model}:}{Object of internal class \code{"Model"}: the 
      internal (matrix) representation of the model}
    \item{\code{meta}:}{List containing additional flags. For internal use only.}
    \item{\code{timingList}:}{List. Timing slot per dataset.}
    \item{\code{ParTableList}:}{List. ParTable slot per dataset.}
    \item{\code{DataList}:}{List. Data slot per dataset.}
    \item{\code{SampleStatsList}:}{List. SampleStats slot per dataset.}
    \item{\code{CacheList}:}{List. Cache slot per dataset.}
    \item{\code{vcovList}:}{List. vcov slot per dataset.}
    \item{\code{testList}:}{List. test slot per dataset.}
    \item{\code{optimList}:}{List. optim slot per dataset.}
    \item{\code{impliedList}:}{List. implied slot per dataset.}
    \item{\code{h1List}:}{List. h1 slot per dataset.}
    \item{\code{loglikList}:}{List. loglik slot per dataset.}
    \item{\code{baselineList}:}{List. baseline slot per dataset.}
    \item{\code{funList}:}{List. fun slot per dataset.}
    \item{\code{internalList}:}{List. internal slot per dataset.}
    \item{\code{external}:}{List. Empty slot to be used by add-on packages.}
  }
}
\section{Methods}{
  \describe{
    \item{coef}{\code{signature(object = "lavaanList", type = "free")}: Returns 
      the estimates of the parameters in the model as the columns in a matrix;
      each column corresponds to a different dataset.
      If \code{type="free"}, only the free parameters are returned.
      If \code{type="user"}, all parameters listed in the parameter table
      are returned, including constrained and fixed parameters.}
	\item{summary}{\code{signature(object = "lavaanList", header = TRUE,
         estimates = TRUE, print = TRUE, nd = 3L,
         simulate_args = list(est_bias = TRUE, rel_bias = TRUE,
         rmse = TRUE, se_bias = TRUE, se_bias_med = TRUE, prop_sig = TRUE,
         coverage = TRUE, mcse = TRUE, standardized = TRUE, test = TRUE,
         fit_measures = TRUE, level = 0.95, trim = 0))}:
      Print a summary of the collection of fitted models.
      If \code{header = TRUE}, the header section is
      printed.
      If \code{estimates = TRUE}, print the parameter estimates section.
      If \code{print = TRUE}, the summary is printed to the screen.
      The argument \code{nd} determines the number of digits after the
      decimal point to be printed (currently only in the parameter estimates
      section.)
      The argument \code{simulate_args} is only used if the meta slot
      indicates that the parameter tables are obtained in the context of
      a simulation. The options switch on/off the columns that are printed,
      and the \code{trim} option determines the amount of trimming that is
      used when taking the average (or standard deviation) across all
      replications.
      If \code{se_bias_med = TRUE} (the default, only relevant when
      \code{se_bias = TRUE}), two additional columns are printed: \code{se_med}
      (the median, rather than the mean, of the computed standard errors across
      replications) and \code{se_bias_med} (the ratio \code{se_med/se_obs}).
      The median is a robust alternative to the mean-based \code{se_ave}/\code{se_bias},
      which can be dominated by a few outliers for nonlinear defined parameters
      (e.g. ratios with near-zero denominators in some replications).
      If \code{rel_bias = TRUE}, the relative bias (\code{est_bias/est_true})
      is added; if \code{rmse = TRUE}, the root mean squared error is added.
      If \code{mcse = TRUE}, the Monte Carlo standard errors of the bias
      (\code{est_bias_mcse}), of the ratio \code{se_bias}
      (\code{se_bias_mcse}) and of the coverage (\code{coverage_mcse}) are
      added.
      If \code{test = TRUE}, and the test statistics were stored, the
      average and the variance of each test statistic are shown, together
      with the proportion of datasets where the model is rejected at the
      0.10, 0.05 and 0.01 level.
      If \code{fit_measures = TRUE}, and fit measures were computed for each
      dataset, their average, standard deviation and the 5th, 50th and 95th
      percentile are shown.
      If \code{standardized = TRUE}, and the standardized estimates were
      computed for each dataset, a second table with the same columns is
      shown for the standardized estimates.
      The dotted spelling (\code{simulate.args}, \code{est.bias}, ...) is
      still accepted.
      If some datasets could not be used (no convergence, an error, or
      empty response categories for an ordered variable), the header shows
      how many, and why.
    }
  }
}
\seealso{
\code{\link{cfaList}}, \code{\link{semList}}, \code{\link{lavaanList}},
\code{\link{lavSimulate}}
}
