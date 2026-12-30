\name{lavRefit}
\alias{lavRefit}
\title{Fit the model of a lavaan object again}
\description{
Fit the model of a lavaan object again: to other data, with other options,
or both. The model, the options, and the roles of the variables in the
data (the grouping variable, the cluster variable, the sampling weights,
the ordered variables) are taken from the object. The original call is not
evaluated again, and the object is not changed.

This function is meant for package developers who need to fit the same
model to many datasets (subsets of the data, resampled data,
cross-validation), or who need the loglikelihood of new data at the
estimates of a fitted model, without knowing how the object was created.

This function is experimental: the interface may still change.
}
\usage{
lavRefit(object, data = NULL, ..., start = "default")
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaan}}.}
\item{data}{A data frame with the new data. It must contain the observed
    variables of the model, and (if they were used) the grouping variable,
    the cluster variable and the sampling weights, under the same names as
    in the original data. If \code{NULL}, the data of the object are used
    again.}
\item{...}{Options that replace the options of the object (see
    \code{\link{lavOptions}}), for example \code{se = "none"} or
    \code{do.fit = FALSE}. For an object that was created from sample
    statistics, new sample statistics can be given here:
    \code{sample_cov}, \code{sample_mean}, \code{sample_th},
    \code{sample_nobs}, \code{wls_v} and \code{nacov}.}
\item{start}{The starting values. If \code{"default"}, the starting values
    are computed as in the original call. If \code{"est"}, the estimates of
    the object are used. A numeric vector contains the values of the free
    parameters, with the same length and the same order as
    \code{coef(object)}.}
}
\details{
\code{lavRefit(object, data = d)} gives the same results as the original
call with \code{data = d}. Everything that depends on the data is computed
again: the sample statistics, the starting values, the automatic bounds
(the \code{bounds} option), and the values of the fixed parameters of the
exogenous covariates (\code{fixed.x = TRUE}).

Unlike \code{update()}, this function does not evaluate the original call.
It can be used in another environment than the one where the object was
created (inside a function of a package, in a parallel worker, or after
the object was read from a file).

The options in \code{...} replace the options that are stored in the
object, after all the defaults were filled in. No other option is changed
because of them. For example, the object of a call with
\code{estimator = "MLR"} has the options \code{estimator = "ML"},
\code{se = "robust.huber.white"} and \code{test = "yuan.bentler.mplus"};
to get the results of \code{estimator = "ML"}, the options \code{se} and
\code{test} must be given too.

To evaluate the model for new data at given parameter values, without
optimization, use \code{do.fit = FALSE} together with \code{start = "est"}
(or a numeric vector). For example, \code{logLik()} of the result is then
the loglikelihood of the new data at these values. Only the free
parameters are set: the fixed parameters keep the values of the model
syntax, and the fixed parameters of the exogenous covariates are computed
from the new data. To evaluate the model at other parameter values for the
same data, \code{\link{lavEvaluate}} is faster.

The groups in the new data must be the groups of the original data.

Not available (yet): objects created by \code{\link{sam}}; new data for
models that used the \code{aux} or \code{panel} arguments; starting values
other than \code{"default"} for models with rotated (EFA or ESEM) blocks.
}
\value{
An object of class \code{\linkS4class{lavaan}}.
}
\seealso{
\code{\link{lavEvaluate}}, \code{\link{lavaan}}, \code{\link{lavOptions}}
}
\examples{
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '
train <- HolzingerSwineford1939[1:200, ]
test  <- HolzingerSwineford1939[201:301, ]
fit <- cfa(HS.model, data = train, estimator = "MLR", meanstructure = TRUE)

# the same model and the same options, other data
fit2 <- lavRefit(fit, data = test)
coef(fit2)

# the loglikelihood of the test data at the estimates of the training data
out <- lavRefit(fit, data = test, start = "est", do.fit = FALSE,
                se = "none", test = "none")
logLik(out)

# ... and with one loading set to another value
x <- coef(fit)
x["visual=~x2"] <- 0.5
logLik(lavRefit(fit, data = test, start = x, do.fit = FALSE,
                se = "none", test = "none"))
}
