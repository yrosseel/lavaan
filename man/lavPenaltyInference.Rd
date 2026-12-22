\name{lavPenaltyInference}
\alias{lavPenaltyInference}
\alias{lavPenaltySplit}
\alias{print.lavaan.penalty.inference}
\alias{print.lavaan.penalty.split}
\title{Penalized estimation: inference after selection}
\description{
P-values and confidence intervals for a model that was selected by a lasso
(or elastic net) penalty, taking into account that the model was selected
using the same data (\code{lavPenaltyInference}), or by using a part of
the data for the selection and the other part for the inference
(\code{lavPenaltySplit}).}
\usage{
lavPenaltyInference(object, level = 0.95, condition = NULL, ...)

lavPenaltySplit(object, prop = 0.5, seed = NULL, ...)

\method{print}{lavaan.penalty.inference}(x, ..., nd = 3L)
\method{print}{lavaan.penalty.split}(x, ...)
}
\arguments{
\item{object}{For \code{lavPenaltyInference}: the result of
  \code{\link{lavPenaltyPath}} (with \code{select = "bic"}, \code{"aic"}
  or \code{"cv"}), or an object of class \code{\linkS4class{lavaan}} that
  was fitted with lasso (or elastic net) penalty terms (lambda is then
  treated as fixed). For \code{lavPenaltySplit}: an object of class
  \code{\linkS4class{lavaan}} that was fitted (using the raw data) with
  lasso-type penalty terms.}
\item{level}{Numeric. The confidence level.}
\item{condition}{Character. The selection that is conditioned on:
  \code{"selection"} (the set of held quantities of the model that was
  selected by the information criterion over the sequence of lambda
  values; the default if \code{object} is a path with
  \code{select = "bic"} or \code{"aic"}), \code{"lambda"} (the set of held
  quantities for the selected value of lambda, where lambda is treated as
  fixed; the default otherwise), or \code{"signs"} (the same, and in
  addition the signs of the quantities that are not held).}
\item{prop}{Numeric. The proportion of the cases (per group) that is used
  for the selection.}
\item{seed}{A seed for the random split of the cases (the state of the
  random number generator is restored afterwards). If \code{NULL}, the
  current state of the random number generator is used.}
\item{x}{An object of class \code{lavaan.penalty.inference} or
  \code{lavaan.penalty.split}.}
\item{nd}{Integer. The number of digits after the decimal point.}
\item{...}{For \code{lavPenaltySplit}: arguments that are passed to
  \code{\link{lavPenaltyPath}} (for example \code{n_lambda} or
  \code{select}).}
}
\details{
If a lasso (or elastic net) penalty is used to decide which parameters are
zero (or which equalities hold), and the selected model is fitted again to
the same data (the \code{refit} of \code{\link{lavPenaltyPath}}), the
standard errors, p-values and confidence intervals of this refit are too
optimistic: a parameter that is not held was selected because its estimate
was large. Two solutions are provided.

Data splitting (\code{lavPenaltySplit}): the cases are randomly divided in
two parts. The first part is used for the selection:
\code{\link{lavPenaltyPath}} is called for the model in \code{object},
fitted to these cases only. The selected model (the penalized quantities
that are held are fixed, the others are no longer penalized by the
lasso-type terms) is then fitted to the second part of the data. As the
selection did not use these cases, the usual standard errors, p-values,
confidence intervals and test statistics of this fit (the element
\code{fit}) are valid, given the selected model, whatever the penalty and
whatever the way lambda was selected. The price is that both the selection
and the estimation use a part of the data only, and that the result depends
on the split. The raw data are needed; not (yet) available for clustered
or multilevel data, sampling weights or categorical data.

Selective inference (\code{lavPenaltyInference}; the polyhedral method):
all the data are used for both the selection and the inference. The
estimates (column \code{est}) are one-step estimates of the selected model
(one Newton step from the penalized estimates, using the observed
information matrix; the held quantities are zero, the others are not
penalized); they are close to (but not identical to) the estimates of the
refit. The standard errors (\code{se}) are those of the selected model,
using the type of standard errors (and information matrix) that was
requested for the original object; the columns \code{pvalue},
\code{ci_lower} and \code{ci_upper} are the usual (Wald) p-value and
confidence interval, which ignore the selection. The columns
\code{sel_pvalue}, \code{sel_ci_lower} and \code{sel_ci_upper} are
conditional on the selection: given the selection (and given the part of
the estimates that is independent of the estimate at hand), an estimate
follows a normal distribution that is truncated to the values for which
the same selection would have been made, and the p-value and the
confidence interval are based on this truncated normal distribution. The
set of these values is determined by replacing the discrepancy function by
a quadratic approximation, so that the penalized solution is a piecewise
linear function of the data; the results are asymptotic. What `the same
selection' means depends on \code{condition}:
\itemize{
\item \code{"selection"}: the same set of held quantities is selected by
  the information criterion (BIC or AIC) over the sequence of lambda
  values. Every value of lambda has its own quadratic approximation (at
  its own solution). If the default sequence of lambda values was used,
  its first value depends on the data, and is taken to be the model where
  all the penalized quantities are held; the other values of lambda are
  treated as fixed.
\item \code{"lambda"}: the same set of held quantities for the selected
  value of lambda, which is treated as fixed. This is appropriate if
  lambda was chosen in advance; if lambda was selected by an information
  criterion, the p-values are too small.
\item \code{"signs"}: in addition, the same signs for the penalized
  quantities that are not held. This is a smaller set (the intervals are
  wider).
}
The parameters refer to the selected model: if a parameter that is not zero
in the population is held, the parameters of the selected model are those
of the best approximation by this (misspecified) model. No inference is
provided for the quantities that are held. A confidence interval can be
very wide (or unbounded on one side) if the data are close to a point
where another model would have been selected. The method is available for
penalty terms of type \code{"lasso"}, \code{"alasso"} (the weights of the
adaptive lasso are treated as fixed) and \code{"enet"}, for penalized
parameters and penalized equalities, with or without (linear) equality
constraints. The model without the lasso terms must be identified: the
covariance matrix of its estimator (evaluated at the penalized estimates)
is needed. If this is not the case (for example, if all the cross-loadings
are penalized), use data splitting. If lambda was selected by
cross-validation, only \code{condition = "lambda"} (or \code{"signs"}) is
available, and the selection of lambda is not taken into account.
}
\value{
\code{lavPenaltyInference}: a list of class
\code{lavaan.penalty.inference}, with the elements \code{parameters} (a
data.frame with a row per free parameter: \code{lhs}, \code{op},
\code{rhs}, \code{label}, \code{est_pen} (the penalized estimate),
\code{est}, \code{se}, \code{pvalue}, \code{ci_lower}, \code{ci_upper},
\code{sel_pvalue}, \code{sel_ci_lower} and \code{sel_ci_upper}),
\code{penalized} (the same columns, with a row per penalized quantity: a
penalized parameter, or the difference between the two sides of a
penalized equality; \code{status} is \code{"held"} or \code{"released"}),
\code{level}, \code{condition}, \code{criterion} and \code{lambda}.

\code{lavPenaltySplit}: a list of class \code{lavaan.penalty.split}, with
the elements \code{select} (the result of \code{\link{lavPenaltyPath}}
for the first part of the data), \code{fit} (the selected model, fitted
to the second part of the data: a fitted lavaan object), \code{rows} (the
row numbers of the cases in the two parts, per group), \code{prop} and
\code{seed}.
}
\seealso{
\code{\link{lavPenaltyPath}}, \code{\link{lavOptions}} (the
\code{estimator} option) for the penalty terms.
}
\examples{
## which residual covariances are needed?
model <- '
  ind60 =~ x1 + x2 + x3
  dem60 =~ y1 + y2 + y3 + y4
  dem65 =~ y5 + y6 + y7 + y8
  dem60 ~ ind60
  dem65 ~ ind60 + dem60
  y1 ~~ pen()*y5
  y2 ~~ pen()*y4 + pen()*y6
  y3 ~~ pen()*y7
  y4 ~~ pen()*y8
  y6 ~~ pen()*y8
'
fit <- sem(model, data = PoliticalDemocracy,
           estimator = list("ML", penalty = list(type = "lasso",
                                                 lambda = 0.1)))
path <- lavPenaltyPath(fit, n_lambda = 10)
lavPenaltyInference(path)

## data splitting (the sample is small for this purpose)
split <- lavPenaltySplit(fit, seed = 1234, n_lambda = 10)
split
parameterEstimates(split$fit)
}
