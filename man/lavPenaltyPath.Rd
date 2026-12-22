\name{lavPenaltyPath}
\alias{lavPenaltyPath}
\alias{print.lavaan.penalty.path}
\alias{plot.lavaan.penalty.path}
\title{Penalized estimation: a sequence of lambda values}
\description{
Refit a model with penalty terms for a (decreasing) sequence of values of
the tuning parameter lambda (the regularization path).}
\usage{
lavPenaltyPath(object, lambda = NULL, n_lambda = 30L,
               lambda_min_ratio = 1e-03, tol = 0.01, term = NULL,
               select = "bic", refit = FALSE, cv_folds = 5L,
               cv_seed = NULL, cv_rule = "min",
               store_fits = FALSE, verbose = FALSE, ...)

\method{print}{lavaan.penalty.path}(x, ..., nd = 3L)
\method{plot}{lavaan.penalty.path}(x, what = "pen", ...)
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaan}}, fitted with one
  or more penalty terms: parameters or equality constraints with the
  \code{pen()} modifier in the model syntax (see \code{\link{model.syntax}}),
  and/or a \code{penalty} element in the estimator list (see
  \code{\link{lavOptions}}).}
\item{lambda}{Numeric vector. The values of lambda. If \code{NULL}, a
  sequence of \code{n_lambda} values is generated (see Details).}
\item{n_lambda}{Integer. The number of lambda values (if \code{lambda} is
  \code{NULL}).}
\item{lambda_min_ratio}{Numeric. The smallest value of lambda, as a fraction
  of the largest value (if \code{lambda} is \code{NULL}).}
\item{tol}{Numeric. Only for ridge penalty terms: the largest value of
  lambda in the default sequence is the value for which the largest
  penalized quantity is (in absolute value) about equal to \code{tol}.}
\item{term}{The penalty term(s) that follow the sequence of lambda values:
  either the number(s) of the term(s) in the penalty list, or the name(s) of
  the group(s) used in the \code{pen()} modifiers. The selected terms share
  the same value of lambda; the other penalty terms keep their own (fixed)
  value. If \code{NULL}, all the ridge penalty terms (and the terms with a
  user-supplied penalty function) for which lambda is not divided by the
  sample size are selected.}
\item{select}{Character. The criterion that is used to select a value of
  lambda: \code{"bic"} (the default), \code{"aic"}, \code{"cv"}
  (cross-validation; see Details), or \code{"none"}.}
\item{refit}{Logical. Only for lasso (or elastic net) penalty terms. If
  \code{TRUE}, the model is fitted again for the selected value of lambda,
  where the penalized quantities that are held stay where they are, and the
  other quantities are no longer penalized by these terms (see Details).}
\item{cv_folds}{Integer. Only if \code{select = "cv"}: the number of
  folds.}
\item{cv_seed}{Only if \code{select = "cv"}: a seed for the random
  assignment of the cases to the folds (the state of the random number
  generator is restored afterwards). If \code{NULL}, the current state of
  the random number generator is used.}
\item{cv_rule}{Character. Only if \code{select = "cv"}: \code{"min"}
  (the value of lambda with the smallest cross-validation criterion), or
  \code{"1se"} (the largest value of lambda for which the criterion is
  within one standard error of the smallest value).}
\item{store_fits}{Logical. If \code{TRUE}, the fitted lavaan objects are
  stored (without standard errors) in the element \code{fits}.}
\item{verbose}{Logical. If \code{TRUE}, show the progress.}
\item{x}{An object of class \code{lavaan.penalty.path}.}
\item{nd}{Integer. The number of digits after the decimal point.}
\item{what}{Character. If \code{"pen"}, plot the penalized quantities as a
  function of lambda; if \code{"coef"}, plot all the parameter estimates.}
\item{...}{Further arguments passed to the plot function (plot method only).}
}
\details{
The model is refitted for each value of lambda, from the largest value to
the smallest value; the estimates of the previous fit are used as starting
values. Standard errors are not computed.

A `penalized quantity' is either a penalized parameter minus its target, or
the difference between the two sides of a penalized equality (minus its
target). For a ridge penalty, these quantities are never exactly zero, but
they are (approximately) proportional to 1/lambda if lambda is large. The
default sequence of lambda values is equally spaced on the log scale, and
starts at the value of lambda for which the largest penalized quantity is
about \code{tol} (in absolute value): at this point, the solution is close
to the solution of the model where the penalized parameters are fixed to
their targets (and the penalized equalities hold). To find this value, the
model is fitted once with a very large value of lambda. A default sequence
is available for ridge penalty terms and for lasso (or elastic net)
penalty terms (see below); for the other types (including the
user-supplied penalty functions), or if the selected terms are a mixture of
ridge and lasso terms, use the \code{lambda} argument.

For each fit, the effective number of parameters (edf) is computed as the
trace of \eqn{(I + D)^{-1} I}, where \eqn{I} is the information matrix, and
\eqn{D} is the hessian of the penalty terms. It is equal to the number of
free parameters if lambda is zero, and decreases if lambda increases. The
information criteria use the (unpenalized) loglikelihood, evaluated at the
penalized estimates, and the effective number of parameters:
AIC = -2 logl + 2 edf, and BIC = -2 logl + log(N) edf.

For a lasso (or elastic net, scad, mcp, lsp, capped L1) penalty, or a
user-supplied penalty function with a kink at zero, the estimates of the
penalized
parameters can be exactly equal to their target (zero), and the penalized
equalities can hold exactly; these parameters are treated as fixed
parameters (and these equalities as equality constraints) when the
effective number of parameters is computed (for a lasso penalty, edf is
the number of free parameters minus the number of penalized quantities that
are held). The default sequence of lambda values starts at the smallest
value for which all the penalized quantities are held (the model where the
penalized parameters are fixed to their targets, and the penalized
equalities are imposed): this value follows from the gradient of this
restricted model, which is fitted once.

Selection and refit: the value of lambda with the smallest value of the
criterion (\code{select}) is reported; if two values of lambda result in
the same value, the largest one is selected. If \code{refit = TRUE}, the
model is fitted again for this value of lambda, where the penalized
quantities that are held stay where they are (they are treated as fixed
parameters, or as equality constraints), and the other quantities are no
longer penalized by the lasso (or elastic net) terms; the other penalty
terms (if any) are not changed. The result is a fitted lavaan object, with
the standard errors and the test statistic(s) that were requested for
\code{object}. Note that the standard errors and the test statistics of
this refit do not reflect the fact that the set of held quantities (and
the value of lambda) was selected using the same data. For each value of
lambda, the parameters that were held for the previous value are held at
first, and the others start on the same side of their target. See
\code{\link{lavPenaltyInference}} and \code{\link{lavPenaltySplit}} for
p-values and confidence intervals that do take the selection into account.

Cross-validation (\code{select = "cv"}): the cases are randomly divided in
\code{cv_folds} folds (per group). For every fold, the model is fitted for
the whole sequence of lambda values to the cases that are not in this fold,
and the (unpenalized) loglikelihood of the cases in this fold is computed,
using the model-implied mean vector and covariance matrix (if the model has
no mean structure, the sample means of the other cases are used). The
criterion (column \code{cv}) is minus two times the sum of these
loglikelihoods, divided by the number of cases; \code{cv_se} is the
standard error of the mean of the values per fold. The raw data are
needed; cross-validation is available for continuous data (complete, or
with missing values if \code{missing = "ml"}), and not (yet) for clustered
or multilevel data, sampling weights, categorical data or
\code{conditional.x = TRUE}. The weights of an adaptive lasso penalty are
computed again for every fold.
}
\value{
A list of class \code{lavaan.penalty.path} with the following elements:
\item{lambda}{The values of lambda (in decreasing order).}
\item{fit}{A data.frame with one row per value of lambda: \code{lambda},
  \code{converged}, \code{iterations}, \code{chisq} (the unpenalized test
  statistic), \code{df}, \code{penalty} (the value of the penalty terms),
  \code{edf}, \code{logl}, \code{aic}, \code{bic} and \code{held} (the
  number of penalized quantities that are held; lasso and elastic net
  only); if \code{select = "cv"}: \code{cv} and \code{cv_se}.}
\item{coef}{A matrix with the parameter estimates (one row per value of
  lambda).}
\item{pen}{A matrix with the penalized quantities of the selected penalty
  term(s) (one row per value of lambda).}
\item{term, group}{The selected penalty term(s).}
\item{select}{A list with the criterion, and the position (\code{index})
  and the value (\code{lambda}) of the selected value of lambda (not if
  \code{select = "none"}).}
\item{selected}{The (penalized) fit for the selected value of lambda: a
  fitted lavaan object, without standard errors (not if
  \code{select = "none"}).}
\item{refit}{The refit of the selected model: a fitted lavaan object (only
  if \code{refit = TRUE}).}
\item{fits}{The fitted models (only if \code{store_fits = TRUE}).}
}
\seealso{
\code{\link{model.syntax}} for the \code{pen()} modifier, and
\code{\link{lavOptions}} (the \code{estimator} option) for the penalty terms;
\code{\link{lavPenaltyInference}} and \code{\link{lavPenaltySplit}} for
inference after selection.
}
\examples{
## shrink the loadings of each factor towards each other
model <- '
  visual  =~ x1 + a*x2 + b*x3
  textual =~ x4 + c*x5 + d*x6
  speed   =~ x7 + e*x8 + f*x9
  a == pen()*b
  c == pen()*d
  e == pen()*f
'
fit <- cfa(model, data = HolzingerSwineford1939,
           estimator = list("ML", penalty = list(lambda = 1)))
path <- lavPenaltyPath(fit, n_lambda = 10)
path

## lasso: which cross-loadings are needed?
model <- '
  visual  =~ x1 + x2 + x3 + pen(lasso)*x4 + pen(lasso)*x5 + pen(lasso)*x9
  textual =~ x4 + x5 + x6 + pen(lasso)*x1 + pen(lasso)*x9
  speed   =~ x7 + x8 + x9 + pen(lasso)*x1 + pen(lasso)*x4
'
fit <- cfa(model, data = HolzingerSwineford1939, std.lv = TRUE,
           estimator = list("ML", penalty = list(lambda = 0.1)))
path <- lavPenaltyPath(fit, n_lambda = 10, refit = TRUE)
path
summary(path$refit)

\dontrun{
## select lambda by cross-validation
path <- lavPenaltyPath(fit, n_lambda = 10, select = "cv", cv_seed = 1234)
path
}
}
