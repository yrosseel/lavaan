\name{modificationIndices}
\alias{modificationIndices}
\alias{modificationindices}
\alias{modindices}
\title{Modification Indices}
\description{
Given a fitted lavaan object, compute the modification indices
(= univariate score tests) for a selected set of fixed-to-zero parameters.
}
\usage{
modificationIndices(object, standardized = TRUE, cov_std = TRUE,
                    information = "default",
                    power = FALSE, delta = 0.1, delta_std = FALSE,
                    alpha = 0.05,
                    high_power = 0.75, sort = FALSE, minimum_value = 0,
                    maximum_number = nrow(list_1), free_remove = TRUE,
                    na_remove = TRUE, op = NULL, ...)
modindices(object, standardized = TRUE, cov_std = TRUE, information = "default",
                    power = FALSE, delta = 0.1, delta_std = FALSE,
                    alpha = 0.05, high_power = 0.75,
                    sort = FALSE, minimum_value = 0,
                    maximum_number = nrow(list_1), free_remove = TRUE,
                    na_remove = TRUE, op = NULL, ...)
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaan}}.}
\item{standardized}{If \code{TRUE}, two extra columns (sepc.lv and sepc.all)
will contain standardized values for the EPCs. In the first column (sepc.lv),
standardization is based on the variances of the (continuous) latent
variables. In the second column (sepc.all), standardization is based
on the variances of both the (continuous) observed and latent variables.
(Residual) covariances are standardized using (residual) variances.}
\item{cov_std}{Logical. See \code{\link{standardizedSolution}}.}
\item{information}{\code{character} indicating the type of information matrix
to use (check \code{\link{lavInspect}} for available options). If
\code{"default"}, the \code{"expected"} information is used, which provides
better control of Type I errors. But if there are missing values, and they
are handled by (full information) maximum likelihood (\code{missing = "ml"} or
\code{"ml.x"}), the expected information is only valid if the values are
missing completely at random, and the observed information is used instead:
not the hessian (which is often not positive definite in the estimates of
the restricted model), but the observed information of the saturated (h1)
model, pre- and post-multiplied by the jacobian of the model (see the
\code{observed_information} option in \code{\link{lavOptions}}). If the
\code{information} option was used when the model was fitted, that type of
information is used. If there are no missing values, the result is the same
for \code{missing = "ml"} and \code{missing = "listwise"}.}
\item{power}{If \code{TRUE}, the (post-hoc) power is computed for each
modification index, using the values of \code{delta} and \code{alpha}.}
\item{delta}{The value of the effect size, as used in the post-hoc power
computation. Per default (\code{delta_std = FALSE}), \code{delta} is in
the unstandardized metric of the epc column.}
\item{delta_std}{Logical or character. If \code{FALSE} (the default),
\code{delta} is interpreted in the unstandardized metric of each parameter
(the epc column). If \code{TRUE} (or \code{"std.all"}), \code{delta} is
interpreted in the fully standardized metric (the sepc.all column); other
options are \code{"std.lv"} (the sepc.lv column) and \code{"std.nox"}
(the sepc.nox column). The value of \code{delta} is then converted to the
unstandardized metric of each parameter before the noncentrality parameter
and the power are computed, and the \code{decision} column compares the
standardized epc with \code{delta}. Only the standardized epc column in the
metric of \code{delta} is shown.}
\item{alpha}{The significance level used for deciding if the modification
index is statistically significant or not. The decision is based on the
\code{mi.scaled} column when it is available (see Details), and on the
\code{mi} column otherwise.}
\item{high_power}{If the computed power is higher than this cutoff value,
the power is considered `high'. If not, the power is considered `low'.
This affects the values in the 'decision' column in the output.}
\item{sort}{Logical. If TRUE, sort the output by the modification
index values. Higher values appear first.}
\item{minimum_value}{Numeric. Filter output and only show rows with a
modification index value equal to or higher than this minimum value.}
\item{maximum_number}{Integer. Filter output and only show the first
\code{maximum_number} rows. Most useful when combined with the \code{sort}
option.}
\item{free_remove}{Logical. If TRUE, filter output by removing all rows
corresponding to free (unconstrained) parameters in the original model.}
\item{na_remove}{Logical. If TRUE, filter output by removing all rows with
NA values for the modification indices.}
\item{op}{Character string. Filter the output by selecting only those rows with
operator \code{op}.}
\item{...}{To support old argument names.}
}
\value{
  A data.frame containing modification indices and EPCs. The \code{mi}
  column holds the standard modification index; the \code{mi.scaled}
  column (only present when the fitted object provides the ingredients for
  a sandwich covariance matrix, see Details) holds its scaled (robust)
  version.
}
\details{
  Modification indices are just 1-df (or univariate) score tests. The
  modification index (or score test) for a single parameter reflects
  (approximately) the improvement in model fit (in terms of the chi-square
  test statistic) if we were to refit the model with this parameter set
  free.

  The standard modification index (the \code{mi} column) is the score test
  based on the expected information matrix (or the observed information
  matrix if there are missing values and \code{missing = "ml"}; see the
  \code{information} argument).  It follows a chi-square
  distribution with one degree of freedom only if the estimator is
  asymptotically efficient and the distributional assumptions hold: for
  example for maximum likelihood with (multivariate) normal data, or for
  \code{estimator = "WLS"}. For estimators that are not asymptotically
  efficient (\code{"DWLS"}, \code{"ULS"}, and therefore also
  \code{"WLSMV"}, \code{"ULSMV"} and their relatives), and for
  \code{"ML"} with non-normal data, the standard index is not chi-square
  distributed, its expected value under the null hypothesis may be larger
  or smaller than one, and even the ranking of the candidate parameters
  can be affected. Whenever the fitted object provides the ingredients for
  a sandwich (robust) covariance matrix (robust standard errors, or a
  scaled test statistic, as for \code{"MLM"}, \code{"MLR"},
  \code{"WLSMV"}, \code{"ULSMV"}), an extra column \code{mi.scaled} is
  added with the scaled version of the score test (Satorra, 2000), which
  for a single parameter coincides with the generalized (robust) version.
  This column is identical to the \code{X2.scaled} column of the
  univariate table of \code{\link{lavTestScore}} (and to the
  \code{score.robust} statistic of \code{lavTestScore(add = )}), but it
  is computed for all candidate parameters at once. The \code{mi.scaled}
  column should be used to judge the significance of a candidate parameter
  (the \code{power} option does so automatically); the \code{mi} column
  is kept for comparability with other software. The expected parameter
  change (epc) values do not depend on this choice.
  This function is a convenience function in the sense that it produces a
  (hopefully sensible) table of currently fixed-to-zero (or fixed to another
  constant) parameters. For each of these parameters, a modification index
  is computed, together with an expected parameter change (epc) value.
  It is important to realize that this function will only consider
  fixed-to-zero parameters. If you have equality constraints in the model,
  and you wish to examine what happens if you release all (or some) of these
  equality constraints, use the \code{\link{lavTestScore}} function.

  If \code{fixed.x = TRUE}, the parameters that only involve the exogenous
  covariates (their variances, covariances and means, and the regressions
  among them) are not part of the model, and they are not considered as
  candidates.
}
\references{
Satorra, A. (2000). Scaled and adjusted restricted tests in multi-sample
analysis of moment structures. In Heijmans, R.D.H., Pollock, D.S.G. &
Satorra, A. (eds.), Innovations in multivariate statistical analysis.
A Festschrift for Heinz Neudecker (pp.233-247). London: Kluwer Academic
Publishers.
}
\examples{
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '

fit <- cfa(HS.model, data=HolzingerSwineford1939)
modindices(fit, minimum_value = 10, sort = TRUE)

# robust standard errors: the mi.scaled column is added
fit2 <- cfa(HS.model, data=HolzingerSwineford1939, estimator = "MLM")
modindices(fit2, minimum_value = 10, sort = TRUE)
}
