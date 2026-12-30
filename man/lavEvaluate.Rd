\name{lavEvaluate}
\alias{lavEvaluate}
\title{Evaluate a model at a given parameter vector}
\description{
Compute model quantities (the model-implied statistics, their Jacobian,
the objective function, its gradient, the values of the constraint
functions) at a vector of free parameters that is supplied by the user.
The model is not optimized, the original data call is not evaluated again,
and the lavaan object is not changed.

This function is meant for package developers who need the model functions
at a point that is not the estimate, for example to compute numerical
derivatives, or to evaluate an alternative model that was not fitted
(\code{do.fit = FALSE}) at the estimates of another model.

This function is experimental: the interface may still change.
}
\usage{
lavEvaluate(object, x = NULL, what = "implied")
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaan}}. It can be a
    fitted model, or a model that was not optimized
    (\code{do.fit = FALSE}).}
\item{x}{A numeric vector with the values of the free parameters. It must
    have the same length and the same order as \code{coef(object)}; names
    are ignored. If \code{NULL}, the values that are stored in the object
    are used (the estimates, or the starting values if
    \code{do.fit = FALSE}).}
\item{what}{Character. One or more of the following quantities:
    \describe{
    \item{\code{"implied"}:}{The model-implied statistics (covariance
        matrix, mean vector, thresholds, \ldots) for each group.}
    \item{\code{"wls_est"}:}{The model-implied statistics as a single
        vector for each group.}
    \item{\code{"delta"}:}{The Jacobian of \code{"wls_est"} with respect to
        \code{x}, for each group.}
    \item{\code{"fx"}:}{The value of the objective function, as it is
        minimized by lavaan.}
    \item{\code{"gradient"}:}{The gradient of the objective function with
        respect to \code{x}.}
    \item{\code{"ceq"}:}{The values of the equality constraint functions
        (left-hand side minus right-hand side): zero if a constraint
        holds. There is one element for each row of \code{$ceq.jac} in
        \code{lavInspect(object, "constraints")}. If simple equality
        constraints were absorbed (\code{ceq_simple = TRUE}), there is one
        element for each absorbed constraint: the value of a parameter
        minus the value of the first parameter it is equal to.}
    \item{\code{"cin"}:}{The values of the inequality constraint functions
        (the slack): not negative if a constraint holds. There is one
        element for each row of \code{$cin.jac} in
        \code{lavInspect(object, "constraints")}; the finite bounds come
        first.}
    }
    The names are not case sensitive, and dots and underscores are
    interchangeable.}
}
\details{
The elements of \code{x} are the free parameters in the order of
\code{coef(object)}: one element for each free row of the parameter table.
These are also the coordinates of the columns of
\code{lavTech(object, "delta")}, and of the rows of \code{$k} (and of
\code{$k0}) in \code{lavInspect(object, "constraints")}. This holds for
every type of constraint, also if simple equality constraints were absorbed
(\code{ceq_simple = TRUE}). The scaled or packed parameter vector that the
optimizer uses is never visible.

At the stored values, the output is the same as the output of
\code{\link{lavTech}}: \code{lavEvaluate(object, x = coef(object),
what = "delta")} is identical to \code{lavTech(object, "delta")}, and the
same holds for \code{"implied"}, \code{"wls_est"} and \code{"gradient"};
\code{"fx"} equals \code{lavTech(object, "optim")$fx}. There is one
exception: for \code{estimator = "PML"}, \code{"gradient"} is the gradient
of \code{"fx"} (which lavaan divides by the sample size), while
\code{lavTech(object, "gradient")} is not divided by the sample size.

The constraints are not enforced: the model is evaluated at \code{x},
whether or not \code{x} satisfies the equality constraints, the inequality
constraints or the bounds. To stay in the space that satisfies the (linear)
equality constraints, use \code{x = k0 + K \%*\% z}, where \code{K} and
\code{k0} are the elements \code{$k} and \code{$k0} of
\code{lavInspect(object, "constraints")}. Model matrices that are a
function of the free parameters (for example, the residual variances for
categorical data with \code{parameterization = "delta"}) are computed
again at \code{x}.

The value of \code{x} is never changed. If the model-implied covariance
matrix at \code{x} is not positive definite, \code{"implied"},
\code{"wls_est"} and \code{"delta"} are still returned, and \code{"fx"} is
\code{Inf} (or an error is produced, depending on the estimator).

\code{"gradient"} is the gradient that lavaan uses during optimization.
For almost all estimators, this is the gradient of \code{"fx"}. An
exception is \code{estimator = "DLS"} with a model-based weight matrix
(the default): the weight matrix depends on the parameters, but it is kept
fixed in the gradient.

Not available (yet): models with rotated (EFA or ESEM) blocks, and models
with data-defined parameters; \code{"wls_est"} and \code{"delta"} for
multilevel models; \code{"fx"} and \code{"gradient"} if penalty terms are
used.
}
\value{
If \code{what} is a single quantity: this quantity. For \code{"implied"},
\code{"wls_est"} and \code{"delta"}, this is a list with one element for
each group (or block), without labels, as returned by
\code{\link{lavTech}}. \code{"fx"} is a single number; \code{"gradient"},
\code{"ceq"} and \code{"cin"} are numeric vectors.

If \code{what} contains several quantities: a named list with one element
for each quantity (the names use underscores, for example
\code{"wls_est"}).
}
\seealso{
\code{\link{lavTech}}, \code{\link{lavInspect}}
}
\examples{
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '
fit <- cfa(HS.model, data = HolzingerSwineford1939)

# at the estimates: the same as lavTech()
x0 <- coef(fit)
all.equal(lavEvaluate(fit, x = x0, what = "delta"), lavTech(fit, "delta"))

# at another point
x1 <- x0
x1["visual=~x2"] <- 0.7
out <- lavEvaluate(fit, x = x1, what = c("implied", "fx", "gradient"))
out$fx
out$implied[[1]]$cov[1:3, 1:3]

# numerical Jacobian of the model-implied statistics
f <- function(x) lavEvaluate(fit, x = x, what = "wls_est")[[1]]
h <- 1e-6
num <- sapply(seq_along(x1), function(j) {
  xp <- xm <- x1
  xp[j] <- xp[j] + h
  xm[j] <- xm[j] - h
  (f(xp) - f(xm)) / (2 * h)
})
max(abs(num - lavEvaluate(fit, x = x1, what = "delta")[[1]]))

# an alternative model that is not fitted, evaluated at the estimates
# of the first model (the new parameter is zero)
alt.model <- c(HS.model, ' visual =~ x9 ')
fit.alt <- cfa(alt.model, data = HolzingerSwineford1939, do.fit = FALSE)
x.alt <- coef(fit.alt)
x.alt[] <- 0
x.alt[names(x0)] <- x0
lavEvaluate(fit.alt, x = x.alt, what = "gradient")
}
