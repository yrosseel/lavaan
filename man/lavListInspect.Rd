\name{lavListInspect}
\alias{lavListInspect}
\alias{lavListTech}
\title{Inspect or extract information from a lavaanList object}
\description{
The \code{lavListInspect()} and \code{lavListTech()} functions can be used to
inspect/extract information that is stored inside (or can be computed from) a
lavaanList object.
}
\usage{
lavListInspect(object, what = "free", add_labels = TRUE,
               add_class = TRUE, list_by_group = TRUE,
               drop_list_single_group = TRUE, ...)

lavListTech(object, what = "free", add_labels = FALSE,
            add_class = FALSE, list_by_group = FALSE,
            drop_list_single_group = FALSE, ...)
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaanList}}.}
\item{what}{Character. What needs to be inspected/extracted? See Details for a
full list. Note: the \code{what} argument is not case-sensitive
(everything is converted to lower case), and dots and underscores are
interchangeable (\code{"group_label"} and \code{"group.label"} are the same
keyword).}
\item{add_labels}{If \code{TRUE}, variable names are added to the vectors
and/or matrices.}
\item{add_class}{If \code{TRUE}, vectors are given the `lavaan.vector' class;
matrices are given the `lavaan.matrix' class, and symmetric matrices are
given the `lavaan.matrix.symmetric' class. This only affects the way they
are printed on the screen.}
\item{list_by_group}{Logical. Only used when the output are model matrices.
If \code{TRUE}, the model matrices are nested within groups. If \code{FALSE},
a flattened list is returned containing all model matrices, with repeated
names for multiple groups.}
\item{drop_list_single_group}{If \code{FALSE}, the results are returned as
    a list, where each element corresponds to a group (even if there is only
    a single group.) If \code{TRUE}, the list will be unlisted if there is
    only a single group.}
\item{...}{To support old argument names.}
}
\details{
The \code{lavListInspect()} and \code{lavListTech()} functions only differ in
the way they return the results. The \code{lavListInspect()} function will
prettify the output by default, while the \code{lavListTech()} will not attempt
to prettify the output by default.

Below is a list of possible values for the \code{what} argument, organized
in several sections:

Model matrices:

\describe{
    \item{\code{"free"}:}{A list of model matrices. The non-zero integers
        represent the free parameters. The numbers themselves correspond
        to the position of the free parameter in the parameter vector.
        This determines the order of the model parameters in the output
        of, for example, \code{coef()} and \code{vcov()}.}
    \item{\code{"partable"}:}{A list of model matrices. The non-zero integers
        represent both the fixed parameters (for example, factor loadings
        fixed at 1.0) and the free parameters (ignoring any equality
        constraints). They correspond to all entries (fixed or free)
        in the parameter table. See \code{\link{parTable}}.}
    \item{\code{"start"}:}{A list of model matrices. The values represent
        the starting values for all model parameters.
        Alias: \code{"starting_values"}.}
}

Information about the data (including missing patterns):

\describe{
    \item{\code{"group"}:}{A character string. The group variable in
        the data.frame (if any).}
    \item{\code{"ngroups"}:}{Integer. The number of groups.}
    \item{\code{"group_label"}:}{A character vector. The group labels.}
    \item{\code{"level_label"}:}{A character vector. The level labels.}
    \item{\code{"cluster"}:}{A character vector. The cluster variable(s)
       in the data.frame (if any).}
    \item{\code{"nlevels"}:}{Integer. The number of levels.}
    \item{\code{"ordered"}:}{A character vector. The ordered variables.}
    \item{\code{"nobs"}:}{Integer vector. The number of observations
        in each group that were used in the analysis (in each dataset).}
    \item{\code{"norig"}:}{Integer vector. The original number of observations
        in each group (in each dataset).}
    \item{\code{"ntotal"}:}{Integer. The total number of observations that
        were used in the analysis. If there is just a single group, this
        is the same as the \code{"nobs"} option; if there are multiple groups,
        this is the sum of the \code{"nobs"} numbers for each group
        (in each dataset).}
}

Information about the datasets:

\describe{
    \item{\code{"ndat"}:}{Integer. The number of datasets.}
    \item{\code{"ok"}:}{Logical vector, one element per dataset.
        \code{TRUE} if the model could be fitted to this dataset and the
        optimizer converged; only these datasets are used by the methods
        (for example \code{coef()} and \code{summary()}).}
    \item{\code{"status"}:}{Character vector, one element per dataset:
        \code{"ok"}, or the reason why the dataset is not used:
        \code{"no convergence"}, \code{"empty category"} or
        \code{"error"}.}
    \item{\code{"baseline_ok"}:}{Logical vector, one element per dataset.
        \code{TRUE} if the baseline model was fitted (and stored) for this
        dataset. If \code{"baseline"} is not part of the
        \code{store_slots} argument, all the elements are \code{FALSE}.}
    \item{\code{"store_slots"}:}{Character vector. The slots that were
        stored for each dataset (the \code{store_slots} argument of
        \code{lavaanList()}).}
}

Model features:

\describe{
    \item{\code{"meanstructure"}:}{Logical. \code{TRUE} if a meanstructure
        was included in the model.}
    \item{\code{"categorical"}:}{Logical. \code{TRUE} if categorical endogenous
        variables were part of the model.}
    \item{\code{"fixed_x"}:}{Logical. \code{TRUE} if the exogenous x-covariates
        are treated as fixed.}
    \item{\code{"parameterization"}:}{Character. Either \code{"delta"}
        (the Delta parameterization) or \code{"theta"} (the Theta
        parameterization); the stored value is in lower case.}
}

\describe{
    \item{\code{"list"}:}{The parameter table. The same output as given
        by \code{parTable()}.}
    \item{\code{"options"}:}{List. The option list.}
    \item{\code{"call"}:}{List. The call as returned by match.call, coerced to
        a list.}
}

}
\seealso{
\code{\link{lavaanList}}
}
\examples{
# fit model
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '

# a data generating function
generateData <- function() lavSimulateData(HS.model, sample_nobs = 100)

set.seed(1234)
fit <- semList(HS.model, dataFunction = generateData, ndat = 5,
               store_slots = "partable")

# extract information
lavListInspect(fit, "free")
lavListTech(fit, "free")
}
