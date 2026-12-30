\name{lavInspect}
\alias{lavInspect}
\alias{inspect}
\alias{lavTech}
\alias{lavInspect.lavaan}
\alias{inspect.lavaan}
\alias{lavTech.lavaan}
\title{Inspect or extract information from a fitted lavaan object}
\description{
The \code{lavInspect()} and \code{lavTech()} functions can be used to
inspect/extract information that is stored inside (or can be computed from) a
fitted lavaan object. Note: the (older) \code{inspect()} function is
now simply a shortcut for \code{lavInspect()} with default arguments.
}
\usage{
\method{lavInspect}{lavaan}(object, what = "free", add_labels = TRUE, add_class = TRUE,
           list_by_group = TRUE,
           drop_list_single_group = TRUE, ...)

\method{lavTech}{lavaan}(object, what = "free", add_labels = FALSE, add_class = FALSE,
        list_by_group = FALSE,
        drop_list_single_group = FALSE, ...)

\method{inspect}{lavaan}(object, what = "free", ...)
}
\arguments{
\item{object}{An object of class \code{\linkS4class{lavaan}}.}
\item{what}{Character. What needs to be inspected/extracted? See Details for a
full list. Note: the \code{what} argument is not case-sensitive
(everything is converted to lower case), and dots and underscores are
interchangeable (\code{"cov_lv"} and \code{"cov.lv"} are the same keyword).}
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
    a single group). If \code{TRUE}, the list will be unlisted if there is
    only a single group.}
\item{...}{For \code{inspect()} additional arguments can be specified, not used by lavaan, but by other packages.
For the functions \code{lavInspect()} and \code{lavTech()} this argument is used to support old names of arguments.}
}
\details{
The \code{lavInspect()} and \code{lavTech()} functions only differ in the way
they return the results. The \code{lavInspect()} function will prettify the
output by default, while the \code{lavTech()} will not attempt to prettify the
output by default. The (older) \code{inspect()} function is a simplified
version of \code{lavInspect()} with only the first two arguments.

The keywords are case-insensitive, and dots and underscores are
interchangeable: \code{"cov_lv"}, \code{"cov.lv"} and \code{"COV_LV"} all
select the same output. The snake_case spelling is used below; the dotted
spelling (used in older versions of lavaan, and in many existing scripts)
remains accepted. The component names inside the returned objects (for
example \code{res.cov} in the \code{"sampstat"} output) are not affected.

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
    \item{\code{"se"}:}{A list of model matrices. The non-zero numbers
        represent the standard errors for the free parameters in the model.
        If two parameters are constrained to be equal, they will share the
        same standard error.
        Aliases: \code{"std_err"} and \code{"standard_errors"}.}
    \item{\code{"se_std"}:}{A list of model matrices. The non-zero numbers
        represent the standard errors for the (completely) standardized free
        parameters in the model. Alias: \code{"std_se"}.}
    \item{\code{"start"}:}{A list of model matrices. The values represent
        the starting values for all model parameters.
        Alias: \code{"starting_values"}.}
    \item{\code{"est"}:}{A list of model matrices. The values represent
        the estimated model parameters. Aliases:
        \code{"estimates"}, and \code{"x"}.}
    \item{\code{"est_unrotated"}:}{A list of model matrices. The values
        represent the estimated model parameters before rotation was applied.
        Only relevant if rotation was used (for example in EFA); otherwise
        this is identical to \code{"est"}.}
    \item{\code{"dx_free"}:}{A list of model matrices. The values represent
        the gradient (first derivative) values of the model parameters.
        If two parameters are constrained to be equal, they will have the
        same gradient value.}
    \item{\code{"dx_all"}:}{A list of model matrices. The values represent
        the first derivative with respect to all possible matrix elements.
        Currently, this is only available when the estimator is \code{"ML"}
        or \code{"GLS"}.}
    \item{\code{"std"}:}{A list of model matrices. The values represent
        the (completely) standardized model parameters (the variances of
        both the observed and the latent variables are set to unity).
        Aliases: \code{"std_all"}, \code{"standardized"}.}
    \item{\code{"std_lv"}:}{A list of model matrices. The values represent
        the standardized model parameters (only the variances of the
        latent variables are set to unity.)}
    \item{\code{"std_nox"}:}{A list of model matrices. The values represent
        the (completely) standardized model parameters (the variances of
        both the observed and the latent variables are set to unity;
        however, the variances of any observed exogenous variables are not
        set to unity; hence no-x.)}
    \item{\code{"mm_lambda"}:}{The estimated factor loading matrix (per
        group), as extracted from the \code{@GLIST} slot.
        Alias: \code{"lambda"}.}
    \item{\code{"mm_delta"}:}{The estimated delta (scaling) matrix (per group),
        as extracted from the \code{@GLIST} slot. Only available for
        categorical data or when a correlation structure is used. (Note: this
        is the delta model matrix, not the delta \emph{jacobian} that is
        returned by \code{"delta"}.)}
}

To extract a single model matrix (from the \code{@GLIST} slot), use the
\code{"mm_*"} options (for example \code{"mm_lambda"} for the factor loading
matrix). For backward compatibility, the (older) bare names are still accepted
as aliases.

Information about the data:

\describe{
    \item{\code{"data"}:}{A matrix containing the observed variables
        that were used to fit the model. The matrix has no row or column
        names. The columns correspond to the output of
        \code{lav_object_vnames(object)}, while the rows correspond to the
        output of \code{lavInspect(object, "case_idx")}.}
    \item{\code{"data_type"}:}{A character string. The type of data that
        was used to fit the model: \code{"full"} (raw data),
        \code{"moment"} (sample statistics only, for example a covariance
        matrix), or \code{"none"} (no data).}
    \item{\code{"ordered"}:}{A character vector. The ordered variables.}
    \item{\code{"nobs"}:}{Numeric vector. The effective number of observations
        in each group that were used in the analysis. If sampling weights were
        provided, this is the (per group) sum of the weights, consistent with
        the value returned by the \code{nobs()} method. Use \code{"norig"} to
        obtain the number of rows in the data.}
    \item{\code{"norig"}:}{Integer vector. The original number of observations
        (rows in the data) in each group.}
    \item{\code{"ntotal"}:}{Numeric. The total effective number of observations
        that were used in the analysis. If there is just a single group, this
        is the same as the \code{"nobs"} option; if there are multiple groups,
        this is the sum of the \code{"nobs"} numbers for each group. If sampling
        weights were provided, this is the sum of the weights.}
    \item{\code{"case_idx"}:}{Integer vector. The case/observation numbers
        that were used in the analysis.
        In the case of multiple groups: a list of numbers.}
    \item{\code{"empty_idx"}:}{The case/observation numbers of those
        cases/observations that contained missing values only
        (at least for the observed variables that were included in the model).
        In the case of multiple groups: a list of numbers.}
    \item{\code{"th_idx"}:}{Integer vector. For categorical data, the index of
        the observed variable that each threshold belongs to.
        In the case of multiple groups: a list of integer vectors.}
    \item{\code{"patterns"}:}{A binary matrix. The rows of the matrix
        are the missing data patterns where 1 and 0 denote non-missing
        and missing values for the corresponding observed variables
        respectively (or
        \code{TRUE} and \code{FALSE} if \code{lavTech()} is used.)
        If the data is complete (no missing values), there will be only
        a single pattern. In the case of multiple groups: a list of
        pattern matrices.}
    \item{\code{"patterns_freq"}:}{Integer vector. The number of cases
        (rows in the data) per missing data pattern, in the same order as
        the rows of the \code{"patterns"} matrix. If the data is complete,
        a single number (the number of observations). In the case of
        multiple groups: a list of integer vectors.
        Alias: \code{"pattern_freq"}.}
    \item{\code{"patterns_case_idx"}:}{The cases per missing data
        pattern: a list of integer vectors, in the same order as
        the rows of the \code{"patterns"} matrix. The numbers are the row
        numbers in the data that were used in the analysis (the rows of
        \code{"data"}). If the data is complete, a single vector with
        all the row numbers. In the case of multiple groups: a list of
        such lists (the row numbers are counted within each group).
        Alias: \code{"pattern_case_idx"}.}
    \item{\code{"patterns_stats"}:}{The sample statistics per missing data
        pattern, as used by the full information maximum likelihood (FIML)
        and two-stage estimation methods. Only available if
        \code{missing = "ml"}, \code{"ml.x"}, \code{"two.stage"} or
        \code{"robust.two.stage"}. A list with one element per missing
        data pattern; each element is a list with the following
        components: \code{cov} (the covariance matrix of the observed
        variables in this pattern, divided by the number of cases),
        \code{mean} (the mean vector of the observed variables in this
        pattern), \code{freq} (the number of cases in this pattern; if
        sampling weights were used, the sum of the weights), and
        \code{var_idx} (a logical vector indicating which observed
        variables are observed in this pattern). In the case of multiple
        groups: a list of such lists. Aliases: \code{"pattern_stats"},
        \code{"missing_stats"}.}
    \item{\code{"response_patterns"}:}{The response patterns of the
        ordered (categorical) variables. A list with the following
        components: \code{pat} (a matrix with one row per observed
        response pattern, sorted from the most to the least frequent
        pattern; the columns correspond to the ordered variables),
        \code{freq} (the number of cases per response pattern),
        \code{npatterns} (the number of observed response patterns),
        \code{total_patterns} (the number of possible response patterns),
        and \code{empty_patterns} (the number of possible response
        patterns that were not observed). Only available if the model
        contains ordered variables and raw data was used. In the case of
        multiple groups: a list of such lists. Alias:
        \code{"resp_patterns"}.}
    \item{\code{"coverage"}:}{A symmetric matrix in which each element
        contains the proportion of jointly observed data points for the
        corresponding pair of observed variables.
        In the case of multiple groups: a list of coverage matrices.}
    \item{\code{"sampling_weights"}:}{Numeric vector. The (normalized)
        sampling weights that were used in the analysis, one per case
        (in the order of \code{"case_idx"}). Depending on the
        \code{sampling_weights_normalization} option, the weights are
        rescaled so that they sum to the number of observations within
        each group (\code{"group"}, the default), to the total number of
        observations (\code{"total"}), or not at all (\code{"none"}).
        If no sampling weights were provided, an empty list is returned.
        In the case of multiple groups: a list of numeric vectors.
        Alias: \code{"weights"}.}
    \item{\code{"sampling_weights_name"}:}{A character string. The name
        of the sampling weights variable in the data.frame. If no sampling
        weights were provided, an empty character vector. Alias:
        \code{"weights_name"}.}
    \item{\code{"group"}:}{A character string. The group variable in
        the data.frame (if any).}
    \item{\code{"ngroups"}:}{Integer. The number of groups.}
    \item{\code{"group_label"}:}{A character vector. The group labels.}
    \item{\code{"level_label"}:}{A character vector. The level labels.}
    \item{\code{"cluster"}:}{A character vector. The cluster variable(s)
        in the data.frame (if any).}
    \item{\code{"nlevels"}:}{Integer. The number of levels.}
    \item{\code{"nclusters"}:}{Integer. The number of clusters
        that were used in the analysis.}
    \item{\code{"ncluster_size"}:}{Integer. The number of different cluster
        sizes.}
    \item{\code{"cluster_size"}:}{Integer vector. The number of observations
        within each cluster. For multigroup multilevel models, a list of
        integer vectors, indicating cluster sizes within each group.}
    \item{\code{"cluster_id"}:}{Integer vector. The cluster IDs identifying
        the clusters. For multigroup multilevel models, a list of
        integer vectors, indicating cluster IDs within each group.}
    \item{\code{"cluster_idx"}:}{Integer vector. The cluster index for
        each observation. The cluster index ranges from 1 to the
        number of clusters. For multigroup multilevel models, a list of
        integer vectors, indicating cluster indices within each group.}
    \item{\code{"cluster_label"}:}{Integer vector. The cluster ID for
        each observation. For multigroup multilevel models, a list of
        integer vectors, indicating the cluster ID for each observation
        within each group.}
    \item{\code{"cluster_sizes"}:}{Integer vector. The different cluster
        sizes that were used in the analysis. For multigroup multilevel
        models, a list of integer vectors, indicating the different cluster
        sizes within each group.}
    \item{\code{"average_cluster_size"}:}{Integer. The average cluster
        size (using the formula
        \code{s = (N^2 - sum(cluster.size^2)) / (N*(nclusters - 1L))}).
        For multigroup multilevel
        models, a list containing the average cluster size per group.}
}

Observed sample statistics:

\describe{
    \item{\code{"sampstat"}:}{Observed sample statistics. Aliases:
         \code{"obs"}, \code{"observed"}, \code{"samp"}, \code{"sample"},
         \code{"samplestatistics"}. Since
         0.6-3, we always check if an h1 slot is available (the estimates
         for the unrestricted model); if present, we extract the sample
         statistics from this slot. This implies that if the variables are
         continuous and \code{missing = "ml"} (or \code{"fiml"}), we
         return the covariance matrix (and mean vector) as computed by
         the EM algorithm under the unrestricted (h1) model. If the h1 slot
         is not present (for example, because the model was fitted with
         \code{h1 = FALSE}), we return the sample statistics from the
         SampleStats slot. In that case, pairwise deletion is used for the
         elements of the covariance matrix (or correlation matrix), and
         listwise deletion for all univariate statistics (means, intercepts,
         and thresholds).}
    \item{\code{"sampstat_std"}:}{Standardized observed sample statistics.
         The covariance matrix is rescaled to a correlation matrix. Aliases:
         \code{"obs_std"}, \code{"observed_std"}, \code{"samp_std"},
         \code{"sample_std"}, \code{"samplestatistics_std"}.}
    \item{\code{"sampstat_h1"}:}{Deprecated. Do not use any longer.}
    \item{\code{"sampstat_mean"}:}{Numeric vector. The observed means of
        the observed variables. In contrast to \code{"sampstat"}, the means
        are always returned, also if the model has no mean structure.
        As for \code{"sampstat"}, the values are taken from the h1 slot
        if it is available (the EM estimates if \code{missing = "ml"}).
        If \code{conditional_x = TRUE}, the means of the joint (y, x)
        variables are returned. For ordered variables, the mean is zero.
        Not available if only a covariance matrix was provided as data.
        In the case of multiple groups (or levels): a list of vectors.}
    \item{\code{"var"}:}{Numeric vector. The observed variances of the
        observed variables: the diagonal of the covariance matrix returned
        by \code{"sampstat"} (that is, the h1-based estimates if the h1
        slot is available). If \code{conditional_x = TRUE}, the variances
        of the joint (y, x) sample covariance matrix are returned; use
        \code{"res_var"} to obtain the residual variances. In the case
        of multiple groups (or levels): a list of vectors.
        Alias: \code{"sampstat_var"}.}
    \item{\code{"res_var"}:}{Numeric vector. The residual variances of the
        (non-exogenous) observed variables, after conditioning on the
        exogenous covariates: the diagonal of the \code{res.cov} matrix
        returned by \code{"sampstat"}. Only available if
        \code{conditional_x = TRUE}.}
    \item{\code{"icov"}:}{The inverse of the observed sample covariance
        matrix (as returned by \code{"sampstat"}). In the case of
        multiple groups: a list of matrices. Not available for multilevel
        models. Alias: \code{"sampstat_icov"}.}
    \item{\code{"res_icov"}:}{The inverse of the residual sample covariance
        matrix (the \code{res.cov} matrix returned by \code{"sampstat"}).
        Only available if \code{conditional_x = TRUE}.}
    \item{\code{"cov_log_det"}:}{Numeric. The logarithm of the determinant
        of the observed sample covariance matrix (as returned by
        \code{"sampstat"}). In the case of multiple groups: a numeric
        vector with one value per group. Not available for multilevel
        models. Alias: \code{"sampstat_cov_log_det"}.}
    \item{\code{"res_cov_log_det"}:}{Numeric. The logarithm of the
        determinant of the residual sample covariance matrix. Only
        available if \code{conditional_x = TRUE}.}
    \item{\code{"res_th_nox"}:}{Numeric vector. For categorical data, the
        sample thresholds of the ordered variables, ignoring the
        exogenous covariates (that is, the thresholds of the marginal
        distribution of each ordered variable). If
        \code{conditional_x = TRUE}, these differ from the (residual)
        thresholds returned by \code{"sampstat"}; if no covariates are
        used, they are identical to the \code{th} element of
        \code{"sampstat"}. In the case of multiple groups: a list of
        vectors. Alias: \code{"th_nox"}.}
    \item{\code{"wls_obs"}:}{The observed sample statistics (covariance
        elements, intercepts/thresholds, etc.) in a single vector.}
    \item{\code{"wls_v"}:}{The weight matrix as used in weighted least
        squares estimation. If the estimator is \code{"DWLS"} or
        \code{"ULS"}, only the diagonal is used, but a full (diagonal)
        matrix is returned.}
    \item{\code{"wls_vd"}:}{Numeric vector. The diagonal of the
        \code{"wls_v"} weight matrix. For the \code{"DWLS"} and
        \code{"ULS"} estimators, this vector contains the (only) weights
        that are used in the estimation. In the case of multiple groups:
        a list of vectors.}
    \item{\code{"gamma"}:}{N times the asymptotic variance matrix of the
        sample statistics. Alias: \code{"sampstat_nacov"}. If this matrix
        is not stored in the fitted object, it is computed (see
        \code{"gamma_stored"}).}
    \item{\code{"gamma_stored"}:}{Logical. \code{TRUE} if the
        \code{"gamma"} matrix is stored in the fitted object, so that
        requesting it does not need any computation; \code{FALSE} if it
        would be computed from the data. Alias: \code{"nacov_stored"}.}
    \item{\code{"gamma_user"}:}{Logical. \code{TRUE} if the
        \code{"gamma"} matrix was provided by the user (the \code{NACOV}
        argument, or a \code{lavMoments} object that contains it).
        Alias: \code{"nacov_user"}.}
    \item{\code{"group_w"}:}{Numeric vector. The observed group weights:
        the logarithm of the (effective) number of observations in each
        group. This is the same metric as the \code{group.w} element
        of the \code{"implied"} and \code{"sampstat"} output (which is
        only shown if \code{group_w_free = TRUE}). Alias:
        \code{"group_weights"}.}
    \item{\code{"logl"}:}{Numeric vector. The loglikelihood of the fitted
        model, per group (\code{NA} if the estimator does not provide a
        loglikelihood). The sum over the groups is the value returned by
        \code{logLik()}. Alias: \code{"loglik"}.}
    \item{\code{"h1_logl"}:}{Numeric vector. The loglikelihood of the
        unrestricted (h1) model, per group. The sum over the groups is the
        \code{unrestricted.logl} fit measure. Only available if the h1 slot
        is available (\code{h1 = TRUE}, the default). Alias:
        \code{"h1_loglik"}.}
}

Model features:

\describe{
    \item{\code{"meanstructure"}:}{Logical. \code{TRUE} if a meanstructure
        was included in the model.}
    \item{\code{"categorical"}:}{Logical. \code{TRUE} if categorical endogenous
        variables were part of the model.}
    \item{\code{"fixed_x"}:}{Logical. \code{TRUE} if the exogenous x-covariates
        are treated as fixed.}
    \item{\code{"conditional_x"}:}{Logical. \code{TRUE} if the model was
        fitted conditional on the exogenous x-covariates.}
    \item{\code{"eq_constraints"}:}{Logical. \code{TRUE} if the model
        contains equality constraints among the free parameters (for
        example, because the same label was used for several parameters,
        or because of the \code{group_equal} argument).}
    \item{\code{"parameterization"}:}{Character. Either \code{"delta"}
        (the Delta parameterization) or \code{"theta"} (the Theta
        parameterization); the stored value is in lower case.}
}


Model-implied sample statistics:

\describe{
    \item{\code{"implied"}:}{The model-implied summary statistics.
        Alias: \code{"fitted"}, \code{"expected"}, \code{"exp"}.}
    \item{\code{"resid"}:}{The difference between observed and model-implied
        summary statistics.
        Alias: \code{"residuals"}, \code{"residual"}, \code{"res"}.}
    \item{\code{"cov_lv"}:}{The model-implied variance-covariance matrix
        of the latent variables. Alias: \code{"veta"} [for V(eta)].}
    \item{\code{"cor_lv"}:}{The model-implied correlation matrix of the
        latent variables.}
    \item{\code{"mean_lv"}:}{The model-implied mean vector of the latent
        variables. Alias: \code{"eeta"} [for E(eta)].}
    \item{\code{"cov_ov"}:}{The model-implied variance-covariance matrix
        of the observed variables.
        Aliases: \code{"sigma"}, \code{"sigma_hat"}.}
    \item{\code{"cor_ov"}:}{The model-implied correlation matrix
        of the observed variables.}
    \item{\code{"mean_ov"}:}{The model-implied mean vector of the observed
        variables. Aliases: \code{"mu"}, \code{"mu_hat"}.}
    \item{\code{"cov_all"}:}{The model-implied variance-covariance matrix
        of both the observed and latent variables.}
    \item{\code{"cor_all"}:}{The model-implied correlation matrix
        of both the observed and latent variables.}
    \item{\code{"th"}:}{The model-implied thresholds.
        Alias: \code{"thresholds"}.}
    \item{\code{"mm_theta"}:}{The (residual) variance-covariance
        matrix of the observed variables (the theta model matrix).
        Aliases: \code{"theta"}, \code{"theta_cov"}.}
    \item{\code{"theta_cor"}:}{The (residual) variance-covariance
        matrix of the observed variables, expressed in correlation metric.}
    \item{\code{"wls_est"}:}{The model-implied sample statistics (covariance
        elements, intercepts/thresholds, etc.) in a single vector.}
    \item{\code{"vy"}:}{The model-implied unconditional variances of the
        observed variables.}
    \item{\code{"rsquare"}:}{The R-square value for all endogenous variables.
        Aliases: \code{"r-square"}, \code{"r2"}.}
	\item{\code{"fs_determinacy"}:}{The factor determinacies (based on
	   regression factor scores). They represent the (estimated) correlation
       between the factor scores and the latent variable scores.}
	\item{\code{"fs_reliability"}:}{The factor reliabilities (based on
       regression factor scores). They are the square of the factor
       determinacies.}
    \item{\code{"fs_determinacy_Bartlett"}:}{The factor determinacies (based on
       Bartlett factor scores). They represent the (estimated) correlation
       between the factor scores and the latent variable scores.}
    \item{\code{"fs_reliability_bartlett"}:}{The factor reliabilities (based on
       Bartlett factor scores). They are the square of the factor
       determinacies.}
    \item{\code{"icc"}:}{The intraclass correlation coefficients for clustered
       data with multilevel models. Computed from the model-implied (H1)
       within-group and between-group covariance matrices. Only available
       for models with clustered data and multiple levels.}
    \item{\code{"ranef"}:}{The random effects (empirical Bayes predictions of
       the cluster-level latent variables). Only available for clustered data
       (in the long format) with multiple levels.}
    \item{\code{"sampstat_2l"}:}{The intermediate (sufficient) sample
       statistics of the two-level data, as used by the multilevel
       estimation routines. A list with the following components:
       \code{sigma_w} and \code{mu_w} (the pooled within-cluster covariance
       matrix, divided by the number of observations minus the number of
       clusters, and the within-level means), \code{sigma_b} and
       \code{mu_b} (the moment-based between-level covariance matrix and
       means, as used for starting values), \code{s_b} (the between
       covariance matrix of the cluster means), \code{s} (the average
       cluster size, see \code{"average_cluster_size"}), \code{y1y1} (the
       crossproduct matrix of the level-1 data), \code{y2} (the cluster
       means, one row per cluster), \code{mean_d} and \code{cov_d} (the
       mean vectors and covariance matrices of the cluster means, per
       cluster size, in the order of \code{"cluster_sizes"}; the
       between-only variables come first), and \code{loglik_x} (the
       loglikelihood contribution of the fixed exogenous covariates).
       Only available for multilevel models. In the case of multiple
       groups: a list of such lists. Aliases: \code{"sampstat_twolevel"},
       \code{"sampstat_cluster"}.}
}

Diagnostics:

\describe{
    \item{\code{"mdist2_fs"}:}{The squared Mahalanobis distances for the (Bartlett) factor scores.}
    \item{\code{"mdist_fs"}:}{The Mahalanobis distances for the (Bartlett) factor scores.}
    \item{\code{"mdist2_resid"}:}{The squared Mahalanobis distances for the (Bartlett-based) casewise residuals.}
    \item{\code{"mdist_resid"}:}{The Mahalanobis distances for the (Bartlett-based) casewise residuals.}
}

If (some of) the data is ordered categorical, the Mahalanobis distances are
generalized as in Mansolf and Reise (2017): each distance is replaced by its
expected value over the region of the (multivariate normally distributed)
latent response vector that is consistent with the observed response pattern,
approximated by Monte Carlo integration (\code{set.seed()} can be used for
reproducibility). Observed continuous variables are conditioned on, and
missing values are integrated out. Note that in this case
\code{"mdist_fs"}/\code{"mdist_resid"} return the expected distance
\eqn{E[d]} (the person-fit indices \eqn{d_f^*} and \eqn{d_r^*} of Mansolf
and Reise), while \code{"mdist2_fs"}/\code{"mdist2_resid"} return the
expected squared distance \eqn{E[d^2]}, which is not the square of the
former.

Optimizer information:

\describe{
    \item{\code{"converged"}:}{Logical. \code{TRUE} if the optimizer has
        converged; \code{FALSE} otherwise.}
    \item{\code{"iterations"}:}{Integer. The number of iterations used by the
        optimizer.}
    \item{\code{"optim"}:}{List. All available information regarding the
        optimization results.}
    \item{\code{"rstarts"}:}{List. The results of the random-start runs
        (only available if the model was fitted with \code{rstarts > 0}).
        One element per run, containing the free parameter vector at the
        end of that run, with the attributes \code{converged} (logical),
        \code{fx} (the value of the discrepancy function at the solution),
        \code{start} (the random starting values that were used) and
        \code{iterations}. A run that failed with an error is an all-NA
        vector with \code{converged = FALSE} and the error message in the
        \code{error} attribute. Among the converged runs, the run with the
        smallest \code{fx} value is the one that provided the final
        solution (unless the initial run did better).
        Alias: \code{"random_starts"}.}
    \item{\code{"npar"}:}{Integer. The number of free parameters, ignoring
        the equality constraints: two parameters that are constrained to
        be equal are counted as two parameters. This is not the number
        that is used for the degrees of freedom and the information
        criteria: use \code{fitMeasures(object, "npar")} to obtain the
        number of free parameters where the equality constraints are
        taken into account.}
}

Rotation information (only if the model contains efa blocks and a rotation
was applied; the output is a list with one element per block (group and/or
level), or a single element if there is only one block and
\code{drop_list_single_group = TRUE}):

\describe{
    \item{\code{"rotation"}:}{List. Per block, a list with one element per
        efa block (named by the efa block label), containing all available
        information about the rotation of that set of factors: the names of
        the factors and indicators (\code{lv_names}, \code{ov_names}), the
        rotation \code{method}, whether the rotation was \code{orthogonal},
        the row weights, the \code{algorithm}, whether the algorithm
        \code{converged}, the number of \code{iterations}, the value of the
        rotation \code{criterion} at the solution, the rotation matrix
        \code{rot} (rows: the unrotated factors; columns: the rotated
        factors in their final order; the rotated loadings are
        \code{A \%*\% rot} for an orthogonal rotation and
        \code{A \%*\% solve(t(rot))} for an oblique rotation, with
        \code{A} the unrotated loadings), the covariance matrix \code{phi}
        of the rotated factors (a correlation matrix, except when
        \code{mg_agreement = TRUE}, see \code{"rotation_matrix"} below),
        the column permutation \code{order} applied
        to the rotated solution (\code{order[k]} is the column of the
        rotated solution placed in position \code{k}; see
        \code{order_lv_by}), and the random starts (\code{starts}, see
        \code{"rotation_starts"} below). For a multiple-group model with
        \code{mg_agreement = TRUE}, \code{criterion}, \code{converged} and
        \code{iterations} refer to the joint (agreement) rotation, while
        \code{group_criterion}, \code{group_converged},
        \code{group_iterations} and \code{starts} refer to the per-group
        rotation that provided its starting point, and
        \code{mg_agreement_scales} tells how the scale of each factor was
        split over the groups (see \code{\link{esem}}); with the alignment
        of the intercepts (\code{mg_agreement_intercepts}), \code{means}
        holds the aligned factor means of the group;
        \code{mg_agreement_reference_group} is the reference group, and
        \code{scales_starts} (scales-only mode) the loss value and
        convergence of every random start over the scales and means. For
        a model with \code{alignment = "fixed"} or \code{"free"} (see
        \code{\link{alignment}}), the \code{alignment} element holds the
        aligned variances and means of the group, the loss value, the
        reference group and the random starts. Alias:
        \code{"rotation_info"}.}
    \item{\code{"rotation_matrix"}:}{List. Per block, the rotation matrix
        \eqn{H} for all latent variables of the block (the identity for
        the latent variables outside the efa blocks): the rotated model
        matrices are \code{lambda \%*\% solve(t(H))},
        \code{t(H) \%*\% psi \%*\% H}, \code{t(H) \%*\% beta \%*\% solve(t(H))}
        and \code{t(H) \%*\% alpha}, where \code{lambda}, \code{psi},
        \code{beta} and \code{alpha} are the unrotated model matrices (see
        \code{"est_unrotated"}). The column permutation and the sign
        reflections are included in \eqn{H}; for a multiple-group model
        with \code{mg_agreement = TRUE}, so is the rescaling of the rotated
        factors to equal column sums of squares across groups (which is why
        the factor variances are not one in that case).
        Alias: \code{"rot"}.}
    \item{\code{"lv_order"}:}{List. Per block, an integer vector with the
        order of the latent variables after rotation: element \code{k} is
        the index of the column of the rotated solution that was placed in
        position \code{k} (see the \code{order_lv_by} option).
        Alias: \code{"rotation_order"}.}
    \item{\code{"rotation_criterion"}:}{List. Per block, a numeric vector
        with the value of the rotation criterion at the solution, one per
        efa block. Alias: \code{"rotation_value"}.}
    \item{\code{"rotation_converged"}:}{List. Per block, a logical vector
        indicating whether the rotation algorithm converged, one per efa
        block.}
    \item{\code{"rotation_starts"}:}{List. Per block and per efa block, the
        results of the random starts of the rotation algorithm (see the
        \code{rstarts} option): \code{value} is the vector with the value
        of the rotation criterion at the end of each run (\code{Inf} for a
        run that failed or ended in a degenerate solution),
        \code{iterations} and \code{converged} the number of iterations and
        the convergence flag of each run, and \code{rot} the list with the
        corresponding rotation matrices (before the sign reflection and the
        column reordering). The run with the smallest
        value provided the solution. Comparing the values reveals whether
        the criterion has several local minima. \code{NULL} if no random
        starts were used. Alias: \code{"rotation_rstarts"}.}
}

Gradient, Hessian, observed, expected and first.order information matrices:

\describe{
    \item{\code{"gradient"}:}{Numeric vector containing the first derivatives
        of the discrepancy function with respect to the (free) model
        parameters.}
    \item{\code{"gradient_logl"}:}{Numeric vector containing the first
        derivatives of the loglikelihood with respect to the (free) model
        parameters.}
    \item{\code{"optim_gradient"}:}{Numeric vector containing the first
        derivatives of the objective function (as seen by the optimizer)
        with respect to the (free) model parameters.}
    \item{\code{"hessian"}:}{Matrix containing the second derivatives
        of the discrepancy function with respect to the (free) model
        parameters.}
    \item{\code{"information"}:}{Matrix containing either the observed or
        the expected information matrix (depending on the information option
        of the fitted model). This is unit-information, not total-information.}
    \item{\code{"information_expected"}:}{Matrix containing the expected
        information matrix for the free model parameters.}
    \item{\code{"information_observed"}:}{Matrix containing the observed
        information matrix for the free model parameters.}
    \item{\code{"information_first_order"}:}{Matrix containing the first.order
        information matrix for the free model parameters. This is the
        outer product of the gradient elements (the first derivative of
        the discrepancy function with respect to the (free) model parameters).
        Alias: \code{"first_order"}.}
    \item{\code{"augmented_information"}:}{Matrix containing either the
        observed or the expected augmented (or bordered) information
        matrix (depending on the information option of the fitted model).
        Only relevant if constraints have been used in the model.}
    \item{\code{"augmented_information_expected"}:}{Matrix containing the
        expected augmented (or bordered) information matrix.
        Only relevant if constraints have been used in the model.}
    \item{\code{"augmented_information_observed"}:}{Matrix containing the
        observed augmented (or bordered) information matrix.
        Only relevant if constraints have been used in the model.}
    \item{\code{"augmented_information_first_order"}:}{Matrix containing
        the first.order augmented (or bordered) information matrix.
        Only relevant if constraints have been used in the model.}
    \item{\code{"inverted_information"}:}{Matrix containing either the
        observed or the expected inverted information matrix
        (depending on the information option of the fitted model).}
    \item{\code{"inverted_information_expected"}:}{Matrix containing the
        inverted expected information matrix for the free model parameters.}
    \item{\code{"inverted_information_observed"}:}{Matrix containing the
        inverted observed information matrix for the free model parameters.}
    \item{\code{"inverted_information_first_order"}:}{Matrix containing the
        inverted first.order information matrix for the free model parameters.}
   \item{\code{"h1_information"}:}{Matrix containing either the observed,
        expected or first.order information matrix (depending on the
        information option of the fitted model) of the unrestricted h1
        model. This is unit-information, not total-information.}
    \item{\code{"h1_information_expected"}:}{Matrix containing the expected
        information matrix for the unrestricted h1 model.}
    \item{\code{"h1_information_observed"}:}{Matrix containing the observed
        information matrix for the unrestricted h1 model.}
    \item{\code{"h1_information_first_order"}:}{Matrix containing the
        first.order information matrix for the unrestricted h1 model.
        Alias: \code{"h1_first_order"}.}
    \item{\code{"h1_information_observed_unstructured"}:}{Each of the
        four keywords above can be followed by \code{"_structured"} or
        \code{"_unstructured"}, to request this type of h1 information
        explicitly, whatever the value of the \code{h1_information} option
        that was used to fit the model. The structured version is
        evaluated at the model-implied moments, the unstructured version
        at the moments of the unrestricted (h1) model. For example,
        \code{"h1_information_observed_unstructured"} with
        \code{missing = "ml"} is the observed information matrix of the
        saturated model, evaluated at the (EM) estimates of the saturated
        model; it does not depend on the fitted model.}
}

Variance covariance matrix of the model parameters:

\describe{
    \item{\code{"vcov"}:}{Matrix containing the variance covariance matrix
        of the estimated model parameters.}
    \item{\code{"vcov_std_all"}:}{Matrix containing the variance covariance
        matrix of the standardized estimated model parameters. Standardization
        is done with respect to both observed and latent variables.}
    \item{\code{"vcov_std_lv"}:}{Matrix containing the variance covariance
        matrix of the standardized estimated model parameters. Standardization
        is done with respect to the latent variables only.}
    \item{\code{"vcov_std_nox"}:}{Matrix containing the variance covariance
        matrix of the standardized estimated model parameters. Standardization
        is done with respect to both observed and latent variables, but
        ignoring any exogenous observed covariates.}
    \item{\code{"vcov_def"}:}{Matrix containing the variance covariance matrix
        of the user-defined (using the := operator) parameters.}
    \item{\code{"vcov_def_std_all"}:}{Matrix containing the variance covariance
        matrix of the standardized user-defined parameters. Standardization
        is done with respect to both observed and latent variables.}
    \item{\code{"vcov_def_std_lv"}:}{Matrix containing the variance covariance
        matrix of the standardized user-defined parameters. Standardization
        is done with respect to the latent variables only.}
    \item{\code{"vcov_def_std_nox"}:}{Matrix containing the variance covariance
        matrix of the standardized user-defined parameters. Standardization
        is done with respect to both observed and latent variables, but
        ignoring any exogenous observed covariates.}
    \item{\code{"vcov_def_joint"}:}{Matrix containing the joint variance
        covariance matrix of both the estimated model parameters and
        the defined (using the := operator) parameters.}
    \item{\code{"vcov_def_joint_std_all"}:}{Matrix containing the joint
        variance covariance matrix of both the standardized model parameters
        and the user-defined parameters. Standardization
        is done with respect to both observed and latent variables.}
    \item{\code{"vcov_def_joint_std_lv"}:}{Matrix containing the joint
        variance covariance matrix of both the standardized model parameters
        and the user-defined parameters. Standardization
        is done with respect to the latent variables only.}
    \item{\code{"vcov_def_joint_std_nox"}:}{Matrix containing the joint
        variance covariance matrix of both the standardized model parameters
        and the user-defined parameters. Standardization
        is done with respect to both observed and latent variables, but
        ignoring any exogenous observed covariates.}
}

Constraint information (equality/inequality constraints, bounds). All
matrices and vectors are reconstructed from the fitted model (the
constraint functions are evaluated at the final parameter estimates),
and are labeled so that rows correspond to individual constraints and
columns to free parameters:

\describe{
    \item{\code{"constraints"}:}{List. All constraint information for the
        fitted model: \code{$ceq.jac} (the Jacobian of the equality
        constraints, one row per constraint, evaluated at the final
        estimates), \code{$ceq.rhs} (right-hand side constants),
        \code{$ceq.resid} (the values of the equality constraint
        functions at the solution; all (near) zero), \code{$ceq.rank}
        (the number of linearly independent equality restrictions; this
        is the number subtracted from the parameter count in the degrees
        of freedom), \code{$ceq.lambda} (Lagrange multipliers, when
        available), \code{$cin.jac}, \code{$cin.rhs}, \code{$cin.slack}
        (the slack of each inequality constraint at the solution;
        (near) zero if the constraint is binding), \code{$cin.active}
        (logical; \code{TRUE} for inequality constraints that were binding
        at the solution), \code{$cin.lambda}, \code{$k} (see
        \code{"constraints_nullspace"} below), \code{$k0} (offset
        vector, with one element for each row of \code{$k}; if all the
        equality constraints are linear, every parameter vector that
        satisfies them can be written as
        \code{theta = k0 + K \%*\% theta.reduced}; a vector of zeros if
        there are no equality constraints, or only simple ones that were
        absorbed; \code{NULL} if there are nonlinear equality
        constraints), \code{$ceq.simple} (logical; \code{TRUE} when
        simple equality
        constraints (\code{a == b}) were absorbed into the parameter
        vector (see the \code{ceq_simple} option), so that the free
        parameter vector already satisfies them and \code{$ceq.jac} is
        empty), \code{$ceq_nonlinear} (logical; \code{TRUE} if there are
        nonlinear equality constraints, including the rotation constraints
        of an EFA or ESEM model; \code{$k} is then the tangent space at
        the estimates only), \code{$cin_nonlinear} (logical; \code{TRUE}
        if there are nonlinear inequality constraints), and
        \code{$n_bounds} (the number of finite lower and upper bounds;
        these are the first rows of \code{$cin.jac}). The inequality rows appear in this order: finite upper
        bounds, finite lower bounds, explicit \code{"<"}/\code{">"}
        constraints; all are written in slack form (the row value is
        nonnegative at an admissible point). Alias: \code{"con"}.}
    \item{\code{"constraints_jacobian"}:}{Matrix. The Jacobian of all
        constraints: the equality rows stacked above the inequality rows,
        evaluated at the final estimates. The attribute \code{"active"} is
        a logical vector flagging, per row, whether the constraint was
        binding at the solution (equality rows are always active).
        Alias: \code{"con_jac"}.}
    \item{\code{"constraints_nullspace"}:}{Matrix. An orthonormal basis
        \code{K} of the null space of the equality-constraint Jacobian,
        as used by the standard error and (robust) test statistic
        machinery: post-multiplying the Jacobian of the model-implied
        sample statistics (\code{"delta"}) by \code{K} restricts it to
        the directions that satisfy the (linearized) equality
        constraints. For example, the information matrix of the
        constrained model in reduced form is
        \code{t(K) \%*\% I \%*\% K}, and its constrained
        (Moore-Penrose) inverse in the full parameter space is
        \code{K \%*\% solve(t(K) \%*\% I \%*\% K) \%*\% t(K)}. If the model
        contains no equality constraints, the identity matrix is returned.
        The row names indicate the parameter space: they correspond to the
        free parameters, with one row per parameter-table row when simple
        equality constraints were absorbed (\code{ceq_simple = TRUE}).
        Aliases: \code{"constraints_k"}, \code{"eq_constraints_k"},
        \code{"con_k"}.}
}

Miscellaneous:

\describe{
    \item{\code{"coef_boot"}:}{Matrix containing estimated model parameters for each bootstrap sample. Only relevant when bootstrapping was used.}
    \item{\code{"monte_carlo"}:}{Matrix containing the Monte Carlo draws of the
        model parameters, as used for the Monte Carlo confidence intervals of
        defined parameters (Preacher & Selig, 2012). Only relevant when these
        draws were requested. Aliases: \code{"mc"}, \code{"mc_coef"},
        \code{"coef_mc"}.}
    \item{\code{"UGamma"}:}{Matrix containing the product of 'U' and 'Gamma'
        matrices as used by the Satorra-Bentler correction. The trace of
        this matrix, divided by the degrees of freedom, gives the scaling
        factor.}
    \item{\code{"UfromUGamma"}:}{Matrix containing the 'U' matrix
        as used by the Satorra-Bentler correction. Alias: \code{"U"}.}
    \item{\code{"delta"}:}{The delta matrix (per group): the Jacobian of the
        model-implied summary statistics (the rows: means, (co)variances,
        thresholds, \ldots) with respect to the free model parameters (the
        columns). This is the matrix used in the delta method. (Note: this is
        the delta \emph{Jacobian}, not the delta model matrix that is returned
        by \code{"mm_delta"}.) In the case of multiple groups: a list of
        matrices.}
    \item{\code{"delta_rownames"}:}{The row names of the delta matrix (see
        \code{"delta"}): the labels of the model-implied summary statistics.
        In the case of multiple groups: a list of character vectors.}
    \item{\code{"list"}:}{The parameter table. The same output as given
        by \code{parTable()}.}
    \item{\code{"list_unmoderated"}:}{The parameter table of the
        \sQuote{unmoderated} model, for models with data-defined
        (\code{":~"}) parameters: the \code{":~"} definitions and their
        component parameters are removed, and the moderated parameters are
        ordinary free parameters again (see the \sQuote{Data-defined
        (moderated) parameters} section in \code{\link{model.syntax}}). For
        models without \code{":~"} definitions, the parameter table is
        returned unchanged. Alias: \code{"partable_unmoderated"}.}
    \item{\code{"fit"}:}{The fit measures. Aliases: \code{"fitmeasures"},
        \code{"fit_measures"}, \code{"fit_indices"}. The same output as
        given by \code{fitMeasures()}.}
    \item{\code{"mi"}:}{The modification indices. Alias: \code{"modindices"},
        \code{"modification_indices"}. The same output as given
        by \code{modindices()}.}
    \item{\code{"loglik_casewise"}:}{Vector containing the casewise
        loglikelihood contributions. Only available if estimator = \code{"ML"}.}
    \item{\code{"options"}:}{List. The option list.}
    \item{\code{"call"}:}{List. The call as returned by match.call, coerced to
        a list.}
    \item{\code{"timing"}:}{List. The timing (in milliseconds) of various
        lavaan subprocedures.}
    \item{\code{"test"}:}{List. All available information regarding the
        (goodness-of-fit) test statistic(s).}
    \item{\code{"baseline_test"}:}{List. All available information regarding the
        (goodness-of-fit) test statistic(s) of the baseline model.}
    \item{\code{"baseline_partable"}:}{Data.frame. The parameter table of
        the (internal) baseline model.}
    \item{\code{"post_check"}:}{Post-fitting check if the solution is
        admissible. A warning is raised if negative variances are found, or if
        \code{lavInspect(fit, "cov_lv")}, the \code{psi} matrix (as returned
        by \code{lavInspect(fit, "est")}; it also contains the residual
        (co)variances of the observed endogenous variables), or
        \code{lavInspect(fit, "theta")} is not positive (semi-)definite.}
    \item{\code{"zero_cell_tables"}:}{List. List of bivariate frequency tables
        where at least one cell is empty.}
    \item{\code{"iv"}:}{Data.frame. One row per (transformed) equation, with
        the (model-implied) instrumental variables that were used for each
        equation. Columns are \code{lhs}, \code{rhs}, \code{lhs.new},
        \code{rhs.new}, \code{type}, and \code{instruments}. Only available
        when \code{estimator = "IV"}. Aliases: \code{"ivs"}, \code{"miiv"},
        \code{"miivs"}, \code{"instr"}, \code{"instruments"}. In the case of
        multiple groups: a list of data.frames.}
    \item{\code{"eqs"}:}{List. The (internal) list of equations that was used
        for the (MI)IV-based estimation, including the instruments, the
        coefficients, and the Sargan test per equation. Only available when
        \code{estimator = "IV"}.}
    \item{\code{"sargan"}:}{Data.frame. The per-equation overidentification
        tests, for each overidentified equation. Columns are
        \code{lhs}, \code{rhs}, \code{df}, \code{sargan.stat},
        \code{sargan.pval}, \code{browne.stat}, and \code{browne.pval}. The \code{sargan.*} columns are the classical
        Sargan test (assumes normality; the p-value is \code{NA} for
        categorical data, where it is not valid); the \code{browne.*} columns
        are a robust residual-based test computed with the distribution-free
        (ADF) ACOV for continuous data or the polychoric ACOV for categorical
        data. \code{"hansen"} is an alias. Only available when
        \code{estimator = "IV"}. In the case of multiple groups: a list of
        data.frames.}
    \item{\code{"sam_struc_fit_object"}:}{The (internal) step-2 structural
        model of a model fitted with \code{\link{sam}} using a local
        \code{sam.method} (\code{"local"}, \code{"fsr"} or \code{"cfsr"}):
        a lavaan object, fitted to the estimated latent (co)variances (and
        means) of step 1. \code{fitMeasures()}, \code{lavResiduals()} and
        \code{modindices()} operate on this object when they are called with
        the sam object itself. \code{"sam_struc"} is an alias.}
    \item{\code{"sam_attenuation"}:}{For a model fitted with
        \code{\link{sam}} using \code{sam_method = "local"}: the predicted
        small-sample attenuation of the latent correlations induced by the
        blockwise estimation of the measurement model (see the Details
        section of \code{\link{sam}}). A list with the block terms
        (\code{h}, one per latent variable; \code{NA} when the prediction
        is not available for that factor), the sample size (\code{n}), the
        estimated latent correlations (\code{cor}), the (stabilized)
        curvature term of each pair (\code{c}), and the predicted
        relative (\code{rel}) and absolute (\code{bias}) small-sample bias
        of each correlation. When the plug-in correction was applied
        (local option \code{bias_correction = "plugin"}), the list also
        contains the correction factors (\code{factor}), the cap
        (\code{kappa}), the shrinkage applied to keep the latent covariance
        matrix positive definite (\code{shrink}, 1 = none) and the
        corrected correlations (\code{cor_corrected}). In the case of
        multiple groups: a list of such lists. \code{"sam_atten"} is an
        alias.}
    \item{\code{"version"}:}{The lavaan version number that was used to
        construct the fitted lavaan object.}
}

}
\seealso{
\code{\link{lavaan}}, \code{\link{estimator_iv}}, \code{\link{estimator_js}}
}
\examples{
# fit model
HS.model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '


fit <- cfa(HS.model, data = HolzingerSwineford1939, group = "school")

# extract information
lavInspect(fit, "sampstat")
lavTech(fit, "sampstat")
}
