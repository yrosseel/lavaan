\name{lavOptions}
\alias{lavOptions}
\alias{lavoptions}
\title{lavaan Options}
\description{
Show the default options used by the \code{lavaan()} function. The
options can be changed by passing 'name = value' arguments to the
\code{lavaan()} function call, where they are added to the '...'
argument.

Option names are documented in snake_case (for example
\code{std_lv}). Dots and underscores are interchangeable when an option
is specified: the dotted spelling (\code{std.lv}), which was the only
documented spelling in lavaan versions before 0.7, remains fully
supported. The dotted spelling is the one stored in the \code{Options}
slot of a fitted object and returned by \code{lavOptions()} and
\code{lavInspect(fit, "options")}.
}
\usage{
lavOptions(x = NULL, default = NULL, mimic = "lavaan")
}
\arguments{
\item{x}{Character. A character string holding an option name, or a character
string vector holding multiple option names. All option names are converted to
lower case, and underscores are converted to dots.}
\item{default}{If a single option is specified but not available, this value
is returned.}
\item{mimic}{Not used for now.}
}
\details{
This is the full list of options that are accepted by the \code{lavaan()}
function, organized in several sections:


Model features:

\describe{
    \item{\code{meanstructure}:}{If \code{TRUE}, the means of the observed
      variables enter the model. If \code{"default"}, the value is set based
      on the user-specified model, and/or the values of other arguments;
      for example, the means enter the model if the model syntax contains
      intercepts, if there are multiple groups, if \code{missing = "ml"},
      or if sampling weights are used (and \code{int_ov_free = TRUE}, as
      in \code{cfa()} and \code{sem()}).}
    \item{\code{int_ov_free}:}{If \code{FALSE}, the intercepts of the 
      observed variables are fixed to zero.}
    \item{\code{int_lv_free}:}{If \code{FALSE}, the intercepts of the latent 
      variables are fixed to zero.}
    \item{\code{conditional_x}:}{If \code{TRUE}, we set up the model 
      conditional on the exogenous `x' covariates; the model-implied sample 
      statistics only include the non-x variables. If \code{FALSE}, the 
      exogenous `x' variables are modeled jointly with the other variables, and 
      the model-implied statistics reflect both sets of variables. If
      \code{"default"}, the value is set depending on the estimator, and
      whether or not the model involves categorical endogenous variables.
      An exogenous covariate that is declared as ordered is treated as a
      numeric variable if \code{conditional_x = TRUE} (with a warning). If
      \code{conditional_x = FALSE} (and \code{fixed_x = FALSE}), it is
      treated as an ordered variable, just like the other ordered variables
      in the model: it gets thresholds (and a scaling factor), and the
      regression coefficient of the covariate refers to its underlying
      latent response variable. The combination \code{conditional_x =
      FALSE} and \code{fixed_x = TRUE} is not supported for an ordered
      covariate.}
    \item{\code{fixed_x}:}{If \code{TRUE}, the exogenous `x' covariates are 
      considered fixed variables and the means, variances and covariances of 
      these variables are fixed to their sample values. If \code{FALSE}, they 
      are considered random, and the means, variances and covariances are free 
      parameters. If \code{"default"}, the value is set depending on the mimic 
      option.}
    \item{\code{orthogonal}:}{If \code{TRUE}, all covariances among
      latent variables are set to zero.}
    \item{\code{orthogonal_y}:}{If \code{TRUE}, all covariances among
      endogenous latent variables only are set to zero.}
    \item{\code{orthogonal_x}:}{If \code{TRUE}, all covariances among
      exogenous latent variables only are set to zero.}
    \item{\code{std_lv}:}{If \code{TRUE}, the metric of each latent variable 
      is determined by fixing their (residual) variances to 1.0. If 
      \code{FALSE}, the metric of each latent variable is determined by fixing 
      the factor loading of the first indicator to 1.0. If there are multiple
      groups, \code{std_lv = TRUE} and \code{"loadings"} is included in 
      the \code{group_equal} argument, then only the latent variances
      of the first group will be fixed to 1.0, while the latent
      variances of other groups are set free.}
    \item{\code{std_ov_interaction}:}{Character. How product terms with
      an observed component (an observed product term such as \code{x1:x2},
      or a mixed product term such as \code{f1:x1}) are treated in the
      standardized solution (see \code{\link{standardizedSolution}}).
      If \code{"component"} (the default), the product term is treated like
      a latent product term: it is scaled by the product of the standard
      deviations of its components, the main effects of the components are
      reported as simple slopes evaluated at the means of the other
      components, and the (co)variances and means involving the product
      term are centered first. If \code{"product"} (the behavior of lavaan
      versions before 0.7-3), the product term is treated as a variable in
      its own right: it is scaled by its own standard deviation, and the
      main effects of its components are not adjusted. Observed variables that are not standardized (for example, the
      exogenous covariates under \code{std.nox}) keep their metric and are
      not centered. Product terms with only latent components always use
      the component-based treatment.}
    \item{\code{effect_coding}:}{Can be logical or character string. If
     logical and \code{TRUE}, this implies 
     \code{effect_coding = c("loadings", "intercepts")}. If logical and 
     \code{FALSE}, it is set equal to the empty string. 
     If \code{"loadings"} is included, equality
     constraints are used so that the average of the factor loadings (per
     latent variable) equals 1. Note that this should not be used 
     together with \code{std_lv = TRUE}. If \code{"intercepts"} is
     included, equality constraints are used so that the sum of the
     intercepts (belonging to the indicators of a single latent variable) 
     equals zero.
     As a result, the latent mean is freely estimated and usually
     equals the average of the means of the involved indicators.}
    \item{\code{ceq_simple}:}{Logical. If \code{TRUE}, and no other 
     general (equality or inequality) constraints are used in the model, 
     simple equality constraints
     are represented in the parameter table as duplicated free parameters
     (instead of extra rows with \code{op = "=="}). The default is
     \code{FALSE}.}
    \item{\code{parameterization}:}{Currently only used if data is
      categorical. If \code{"Delta"} (the default), the Delta
      parameterization is used. If \code{"Theta"}, the Theta
      parameterization is used. (The value is case-insensitive.)}
    \item{\code{correlation}:}{Only used for (single-level)
     continuous data. If \code{TRUE}, analyze a correlation matrix (instead
     of a (co)variance matrix). This implies that the residual observed
     variances are no longer free parameters. Instead, they are set to
     values that ensure the model-implied variances are unity. This also
     affects the standard errors. Since 0.7-2, the default estimator is
     ML (before: GLS): the model is fit as the covariance structure
     \eqn{\Sigma = \Delta P(\theta) \Delta} with free scale parameters
     \eqn{\Delta} (the \code{~*~} rows in the output) and unit-diagonal
     \eqn{P(\theta)}, by ordinary maximum likelihood in the full moment
     space. Because this augmented model is exactly scale-equivariant,
     the correlation-metric estimates, standard errors and test
     statistic are identical whether the input is raw data, a
     covariance matrix, or a correlation matrix. The other ML-family
     estimators (\code{"MLM"}, \code{"MLR"}, \ldots) work the same way
     (raw data needed). A meanstructure is supported: the mean
     parameters (intercepts, latent means) live in the standardized
     metric, mirroring the covariance side -- the implied mean is
     \eqn{\mu = \Delta (\nu + \Lambda (I - B)^{-1} \alpha)}, so a
     saturated intercept equals the standardized sample mean
     (mean/sd), and the model-implied means (see
     \code{lavInspect(fit, "implied")}) reproduce the raw sample
     means. The (saturated) mean structure does not affect the
     correlation structure. \code{missing = "ml"} (FIML) is supported
     as well: the pattern-based likelihood simply consumes the
     augmented moments, so correlation structures can be fit to
     incomplete data by full-information maximum likelihood (use
     \code{estimator = "MLR"} for sandwich standard errors under
     MAR); this requires \code{conditional_x = FALSE}.
     \code{conditional_x = TRUE} is supported on the ML route as
     well: the exogenous x are standardized internally (a fixed
     transformation -- the analysis conditions on x), the y-side
     scales are free \code{~*~} parameters, and the unit-variance
     constraint applies to the marginal variances; the result is
     identical (same conditional likelihood) to the joint
     \code{fixed_x = TRUE} analysis. Composite models (the \code{<~}
     operator) are supported as well (since 0.7-2, on both the ML and
     the GLS route): the composite-indicator covariances are fixed in
     the correlation metric, and the indicator variances are absorbed
     by the \code{~*~} scales. The ML route requires single-level data
     (and \code{missing = "ml"} requires \code{conditional_x =
     FALSE}); in all other settings, a defaulted estimator quietly
     falls back to GLS. Estimator WLS (= ADF weights in the
     correlation metric) covers the non-normal case.
     Both
     \code{fixed_x = FALSE} and \code{fixed_x = TRUE} are supported (the
     latter affects the way the standard errors are computed), and (since
     0.7-2) also \code{conditional_x = TRUE}: the exogenous covariates are
     then standardized along with the outcomes, the input
     \code{sample_cov} (if used) must be the joint (correlation or
     covariance) matrix including the x-variables (it is standardized
     internally), and the unit-variance constraint applies to the
     marginal (not the residual) variances of the outcomes.
     Alternatively, \code{correlation} may be a character vector of
     (observed) variable names (for example
     \code{correlation = c("x1", "x2", "x3")}). In that case only the
     listed variables are standardized to unit variance (their residual
     variances are fixed accordingly), while all remaining observed
     variables keep their original metric (a 'partial' correlation
     structure). This also works with \code{conditional_x = TRUE}: the
     listed exogenous variables are standardized along with the listed
     outcomes, and non-listed outcomes keep a free (residual) variance. If the model contains observed product (interaction)
     terms (for example \code{x1:y1}) and \code{correlation = TRUE},
     the product terms are automatically excluded from the correlation
     set: the product of standardized variables does not have unit
     variance, so their (co)variances remain free parameters. Note that
     product terms are typically highly non-normal, so the normal-theory
     (GLS) standard errors for their (co)variances may be too small;
     consider \code{se = "robust.sem"}. Some combinations are not
     supported (yet) and fail with an error: the two-stage missing data
     approach (\code{missing = "two.stage"} or
     \code{"robust.two.stage"}), the estimators with their own moment
     machinery (\code{"IV"}, \code{"JS"}, \code{"MGM"}, \code{"DLS"},
     \code{"NTRLS"}, \ldots), models that mix ordered and continuous
     (endogenous) variables, and \code{sam()}. For models where all
     endogenous variables are declared \code{ordered}, the fitted
     moments are already correlations, and \code{correlation = TRUE} is
     redundant (but harmless). If \code{correlation} is not specified
     and the input looks like a correlation matrix (a \code{sample_cov}
     with unit diagonal, or raw \code{data} in which all continuous model
     variables were standardized to unit variance), a warning asks to
     set \code{correlation = TRUE} (correlation structure) or
     \code{correlation = FALSE} (ordinary covariance analysis)
     explicitly.}
    \item{\code{composites_cov}:}{Character string. Only used if the model
     contains composites. Controls whether the composite-indicator
     (co)variances (the elements of the \code{T} matrix) are fixed to their
     sample values or estimated as free parameters. If \code{"fixed"}, the
     \code{T} matrix is fixed to the sample (co)variances. If \code{"free"},
     the \code{T} matrix is estimated as free parameters. If
     \code{"default"}, the value is resolved to \code{"free"} for multilevel
     models (which makes composites at every level identified) and
     \code{"fixed"} otherwise. For a single-level model, freeing \code{T}
     is fit-invariant (the degrees of freedom are unchanged).}
    \item{\code{auto_fix_first}:}{If \code{TRUE}, the factor loading of the
      first indicator is set to 1.0 for every latent variable.}
    \item{\code{bad_marker_crit}:}{Only used if
      \code{auto_fix_first = TRUE}. A single number (default 0.1). If larger
      than zero, lavaan checks -- once the unrestricted (h1) sample statistics
      are available -- whether the first indicator of each latent variable is
      a poor item, in the sense that it correlates weakly with the other
      indicators of the same factor (more precisely: the absolute value of its
      corrected item-total correlation is below \code{bad_marker_crit}). If so
      (and a clearly better indicator is available), a warning is issued,
      because a (very) poor marker item often leads to convergence problems.
      The check is based on the (pooled) unrestricted (h1) covariance matrix,
      so it behaves consistently with or without missing data, categorical
      data, multiple groups, etc. Before the item-total correlations are
      computed, the indicators are aligned with their dominant common
      direction, so that reverse-coded indicators do not affect the check.
      The check is only performed in the clean default situation: the model
      was given as model syntax, and none of the loadings of the latent
      variable carry user modifiers (labels, start values, priors, bounds) or
      are referenced in user-specified constraints. Larger values make the
      check more aggressive; a value of 0 disables the check and silences the
      warning.}
    \item{\code{bad_marker_switch}:}{Logical (default \code{FALSE}). Only
      used if the \code{bad_marker_crit} check flagged the first indicator of
      a latent variable as a poor marker item. If \code{FALSE}, lavaan only
      warns, and the model is estimated exactly as specified. If \code{TRUE},
      the loading of the best available indicator is fixed to 1.0 instead of
      the loading of the first indicator, in order to set the metric of that
      latent variable; if the model with the switched marker(s) does not
      converge, lavaan falls back to the original marker(s). (In lavaan
      0.7-1 and 0.7-2, switching was the default behavior; it now must be
      requested explicitly.)}
    \item{\code{auto_fix_single}:}{If \code{TRUE}, the residual variance (if
      included) of an observed indicator is set to zero if it is the only 
      indicator of a latent variable.}
    \item{\code{auto_var}:}{If \code{TRUE}, the (residual) variances of both observed
      and latent variables are set free.}
    \item{\code{auto_cov_lv_x}:}{If \code{TRUE}, the covariances of exogenous
      latent variables are included in the model and set free.}
    \item{\code{auto_cov_x}:}{If \code{TRUE}, the covariances between
      exogenous latent variables and observed exogenous covariates are also
      included in the model and set free (this implies
      \code{auto_cov_lv_x = TRUE}). Ignored if \code{conditional_x = TRUE},
      as these covariances cannot be represented when the model is
      conditioned on the exogenous covariates.}
    \item{\code{auto_cov_y}:}{If \code{TRUE}, the covariances of dependent 
      variables (both observed and latent) are included in the model and set 
      free.}
    \item{\code{auto_cov_rv}:}{If \code{TRUE}, the covariances between the
      random slopes of a two-level model (the \code{rv()} modifier) and the
      other random effects of the between level (the other random slopes,
      the random intercepts, and the between-level factors) are included
      in the model and set free. If these covariances are fixed to zero,
      the model is not invariant to the location of the covariates that
      carry the random slopes. This is the default in the \code{sem()},
      \code{cfa()} and \code{growth()} functions, unless
      \code{mimic = "Mplus"}. See \code{\link{model.syntax}} for the
      details.}
    \item{\code{auto_th}:}{If \code{TRUE}, thresholds for limited dependent 
      variables are included in the model and set free.}
    \item{\code{auto_delta}:}{If \code{TRUE}, response scaling parameters 
      for limited dependent variables are included in the model and set free.}
    \item{\code{auto_efa}:}{If \code{TRUE}, the necessary constraints are
      imposed to make the (unrotated) exploratory factor analysis blocks
      identifiable: for each block, factor variances are set to 1, factor
      covariances are constrained to be zero, and factor loadings are
      constrained to follow an echelon pattern.}
}

Data options:

\describe{
    \item{\code{std_ov}:}{If \code{TRUE}, observed variables are 
      standardized before entering the analysis. By default, these are
      only the non-exogenous observed variables, unless \code{fixed_x = FALSE}.
      Use this option with caution; it can be used to test whether (for
      example) nonconvergence was due to scaling issues. Note that this is
      still a covariance-based analysis: no constraints are imposed to
      ensure the model-implied (co)variance matrix has unit variances, and
      the standard errors still assume that the input was unstandardized. See
      also the \code{correlation} option.}
    \item{\code{rescale_data}:}{Internal rescaling of badly scaled
      variables (new in 0.7-2). When the observed standard deviations
      are very heterogeneous or extreme (roughly: a max/min sd ratio
      beyond 1000, or sds outside [0.001, 1000]), the optimizer often
      fails or needs thousands of iterations, and the classical advice
      is to rescale the offending variables before the analysis. With
      \code{rescale_data = "auto"} (the default), lavaan automates this
      advice exactly: each model variable is internally divided by a
      power of two close to its standard deviation (lossless in
      floating point), the model is fitted in the well-scaled metric,
      and the solution -- estimates, standard errors, tests -- is
      mapped back to the original metric through the exact
      reparameterization; fixed parameter values and starting values
      are transformed along, so the fitted model (and all output) is
      exactly the user's model in the original units. \code{TRUE}
      forces the rescaling; \code{FALSE} (or \code{"none"}) disables
      it. The rescaling is skipped (with a warning if forced) for
      settings it does not support: summary-statistics input,
      multilevel or categorical data, composites, EFA blocks, product
      terms, estimator ULS, inequality constraints, and equality
      constraints that tie parameters with different scaling factors
      (e.g., equal loadings across indicators with very different
      variances -- such constraints would not survive a change of
      units).}
    \item{\code{missing}:}{The default setting is \code{"listwise"}: all
         cases with missing values
      are removed listwise from the data before the analysis starts. This is
      only valid if the data are missing completely at random (MCAR).
      Therefore, it may not be the optimal choice, but
      it can be useful for a first run. If the estimator belongs to
      the ML family, another option is \code{"ml"} (alias: \code{"fiml"}
      or \code{"direct"}). This corresponds to the so-called full information
      maximum likelihood approach (fiml), where we compute the likelihood
      case by case, using all available data from that case. Note
      that if the model contains exogenous observed covariates, and
      \code{fixed_x = TRUE} (the default), all cases with any missing values
      on these covariates will be deleted first. The option \code{"ml.x"}
      (alias: \code{"fiml.x"} or \code{"direct.x"}) is similar to \code{"ml"},
      but does not delete any cases with missing values for the exogenous
      covariates, even if \code{fixed_x = TRUE}. (Note: all lavaan versions
      < 0.6 used \code{"ml.x"} instead of \code{"ml"}).
      Since version 0.7-2, \code{"ml"} can also be combined with
      \code{conditional_x = TRUE} (single-level, continuous data): the
      likelihood of the observed non-x variables is then computed case by
      case, conditional on the (complete) exogenous covariates of that
      case. Cases with missing values on the exogenous covariates are
      deleted first, and \code{"ml.x"} is not available in this setting.
      Note that the robust (missing-data corrected) versions of RMSEA/CFI
      are not (yet) available when \code{conditional_x = TRUE}.
      If you wish to use multiple
      imputation, you need to use an external package (e.g., mice) to
      generate imputed datasets, which can then be analyzed using
      the \code{\link{semList}} function. The semTools package contains
      several functions to do this automatically. Another option (with
      continuous data) is to use \code{"two.stage"}
      or \code{"robust.two.stage"}. In this approach, we first estimate
      the sample statistics (mean vector, variance-covariance matrix) using
      an EM algorithm. Then, we use these estimated sample statistics as
      input for a regular analysis (as if the data were complete). The
      standard errors and test statistics
      are adjusted correctly to reflect the two-step procedure. The
      \code{"robust.two.stage"} option produces standard errors and
      a test statistic that are robust against non-normality.
      Both options are available for the ML estimator (since version
      0.7-2 also in combination with \code{conditional_x = TRUE}), and
      also for the
      (continuous-data) least-squares estimators \code{"ULS"}, \code{"GLS"},
      \code{"WLS"}, \code{"DWLS"} and \code{"DLS"}; for the latter, lavaan
      automatically switches to \code{se = "robust.sem"} and
      \code{test = "satorra.bentler"}, using the two-stage variance-covariance
      matrix of the EM-based sample statistics (which also provides the
      \code{"WLS"}/\code{"DWLS"} weight matrix). In addition, for these
      least-squares estimators, requesting
      \code{missing = "ml"} (or \code{"fiml"}) is interpreted as a generic
      request to handle the missing values, and is silently treated as
      \code{missing = "two.stage"}. Both options can be combined with
      sampling weights (since version 0.7-3); because the plain two-stage
      standard errors do not account for the variability of the weights,
      \code{missing = "two.stage"} is then silently treated as
      \code{missing = "robust.two.stage"}.
      If (part of) the data is categorical, and the estimator is
      from the (W)LS family, the only option (besides listwise deletion)
      is \code{"pairwise"}. In this three-step approach, missingness is
      only an issue in the first two steps. In the first step, we compute
      thresholds (for categorical variables) and means or intercepts
      (for continuous variables) using univariate information only.
      In this step, we simply ignore
	  the missing values just like in mean(x, na.rm = TRUE). In the second
      step, we compute polychoric/polyserial/pearson correlations using (only)
      two variables at a time. Here we use pairwise deletion: we only keep
      those observations for which both values are observed (not missing),
      and this set may change from pair to pair.
      By default, in the categorical case we use \code{conditional_x = TRUE}.
      Therefore, any cases
      with missing values on the exogenous covariates will be deleted listwise
      from the data first. For continuous data, \code{"pairwise"} fits the
      pairwise-complete sample moments; for the (D)WLS/ULS estimators, the
      robust standard errors and scaled test statistics use the Gamma matrix
      of these pairwise-complete moments, but for the ML/GLS estimators, no
      robust standard errors or scaled test statistics are available when the
      data contain missing values (only \code{se = "standard"} and
      \code{test = "standard"}, or bootstrapping).
      Finally, if the estimator is \code{"PML"}, the available options are
      \code{"pairwise"}, \code{"available.cases"} and
      \code{"doubly.robust"}. See the PML tutorial on the lavaan website for
      more information about these approaches.}
    \item{\code{sampling_weights_normalization}:}{If \code{"none"}, the
      sampling weights (if provided) will not be transformed. If \code{"total"},
      the sampling weights are normalized by dividing by the total sum of
      the weights, and multiplying again by the total sample size. 
      If \code{"group"}, the sampling weights are normalized per group:
      by dividing by the sum of the weights (in each group), and multiplying
      again by the group size. The default is \code{"group"}. (For a single
      group, \code{"group"} and \code{"total"} are identical; they only differ
      when there are multiple groups, in which case \code{"group"} keeps each
      group's relative contribution proportional to its sample size, matching
      the behavior of Mplus.) In a two-level model, the same option is used
      for the cluster sampling weights (see the
      \code{sampling_weights_cluster} argument): they are rescaled so that
      the implied weights of the level-1 units (each unit inherits the weight
      of its cluster) sum to the (total or group) sample size.}
    \item{\code{sampling_weights_scaling}:}{Only used in a two-level
      model, if (level-1) sampling weights are provided (see the
      \code{sampling_weights} argument). Determines how these weights are
      rescaled within each cluster. If \code{"cluster"} (the default), the
      weights are rescaled so that they sum to the cluster size. If
      \code{"ecluster"}, they are rescaled so that they sum to the
      effective cluster size (the squared sum of the weights divided by the
      sum of the squared weights). If \code{"none"} (or \code{"unscaled"}),
      the weights are not rescaled. The sum of the (rescaled) weights of a
      cluster acts as the cluster size in the (pseudo) loglikelihood. These
      settings correspond to the \code{WTSCALE} option of Mplus.}
    \item{\code{sampling_weights_type}:}{Only used when sampling weights are
      provided and the estimator relies on a weight matrix or sandwich variance:
      the least-squares family (GLS/WLS/DWLS/ULS/DLS, both continuous and
      categorical) and PML. Determines how the sampling weights enter the
      asymptotic variance (the Gamma / \code{nacov} matrix, or the PML first-order
      information), and hence the (robust) standard errors and the scaled test
      statistic. For GLS and ULS only the standard errors are affected; for
      WLS/DWLS/DLS the Gamma also feeds the weight matrix, so the point
      estimates shift as well. If
      \code{"design"} (the default), the weights are treated as sampling
      (design) weights and a design-based sandwich is used (the meat is
      weighted by the sum of the squared weights), matching the behavior of
      Mplus. If \code{"frequency"}, the weights are treated as frequency
      (replication) counts (the meat is weighted by the sum of the weights),
      so that the results match a fit on the row-replicated data. Without
      sampling weights the two are identical.}
    \item{\code{samplestats}:}{Logical. If \code{FALSE}, no sample statistics
      will be computed (and no estimation can take place). This can be useful
      when only a dummy lavaan object is requested, without any computations.
      The default is \code{TRUE}.}
}

Data summary options:

\describe{
    \item{\code{sample_cov_rescale}:}{If \code{TRUE}, the sample covariance 
      matrix provided by the user is internally rescaled by multiplying it 
      with a factor (N-1)/N.  If \code{"default"}, the value is set depending 
      on the estimator and the likelihood option: it is set to \code{TRUE} if 
      maximum likelihood estimation is used and \code{likelihood="normal"}, 
      and \code{FALSE} otherwise. For the least-squares estimators (GLS, ULS
      and WLS), the default is to combine the N-1 version of the covariance
      matrix with a Gamma matrix that is computed from the raw data using N
      (as EQS and LISREL do); set \code{sample_cov_rescale = TRUE} to use N
      for both.}
    \item{\code{ridge}:}{Logical. If \code{TRUE}, a small constant value is
      added to the diagonal elements of the covariance (or correlation)
      matrix before analysis. The value can be set using the
      \code{ridge_constant} option.}
    \item{\code{ridge_constant}:}{Numeric. Small constant used for ridging.
      The default value is 1e-05.}
}

Multiple group options:

\describe{ 
    \item{\code{group_label}:}{A character vector. The user can specify 
      which group (or factor) levels need to be selected from the grouping 
      variable, and in which order. If missing, all grouping levels are 
      selected, in the order as they appear in the data.}
    \item{\code{group_equal}:}{A vector of character strings. Only used in
      a multiple group analysis. Can be one or more of the following:
      \code{"loadings"}, \code{"composite.weights"}, 
      \code{"intercepts"}, \code{"means"},
      \code{"thresholds"}, \code{"regressions"}, \code{"residuals"},
      \code{"residual.covariances"}, \code{"lv.variances"} or
      \code{"lv.covariances"}, specifying the pattern of equality
      constraints across multiple groups. As a shortcut, the single
      value \code{"all"} can be used to constrain all (free) parameters
      to be equal across groups; it is equivalent to listing all of the
      values above, except when \code{meanstructure = FALSE} was
      explicitly requested: in that case, the model contains no
      mean-structure parameters, and \code{"intercepts"} and
      \code{"means"} are not included. When the model is not the same across groups (for
      example when the \code{group:} modifier is used to specify a
      different model per group), only parameters that are present in two
      or more groups are constrained to be equal; a parameter that occurs
      in a single group only is always left free. The constraints are
      symmetric and do not depend on the first group: a parameter that is
      shared by (say) the second and third group is constrained to be
      equal across those two groups, even if it does not appear in the
      first group.}
    \item{\code{group_partial}:}{A vector of character strings containing 
      the labels of the parameters which should be free in all groups (thereby
      overriding the \code{group_equal} argument for some specific parameters).}
    \item{\code{group_w_free}:}{Logical. If \code{TRUE}, the group 
      frequencies are considered to be free parameters in the model. In this 
      case, a Poisson model is fitted to estimate the group frequencies. If
      \code{FALSE} (the default), the group frequencies are fixed to their
      observed values.}
}

Estimation options:

\describe{
    \item{\code{estimator}:}{The estimator to be used. Can be one of the 
      following: \code{"ML"} for maximum likelihood, \code{"GLS"} for 
      (normal theory) generalized least squares, 
      \code{"WLS"} for weighted least squares 
      (sometimes called ADF estimation), \code{"ULS"} for unweighted least 
      squares, \code{"DWLS"} for diagonally weighted least squares,
      and \code{"DLS"} for distributionally-weighted least squares. These
      are the main options that affect the estimation. For two-level
      models, the least-squares estimators (\code{"GLS"}, \code{"WLS"},
      \code{"DWLS"} and \code{"ULS"}) fit the model to the within and
      between means and covariances of the unrestricted (h1) model; for
      \code{"GLS"}, the weight matrix is the (normal-theory) expected
      information matrix of this unrestricted model (complete continuous
      data only). For convenience, the
      \code{"ML"} option can be extended as \code{"MLM"}, \code{"MLMV"},
      \code{"MLMVS"}, \code{"MLF"}, and \code{"MLR"}.
      The estimation will still be plain \code{"ML"}, but now
      with robust standard errors and a robust (scaled) test statistic. For
      \code{"MLM"}, \code{"MLMV"}, \code{"MLMVS"}, classic robust standard
      errors are used (\code{se="robust.sem"}); for \code{"MLF"}, standard
      errors are based on first-order derivatives 
      (\code{information = "first.order"});
      for \code{"MLR"}, `Huber-White' robust standard errors are used
      (\code{se="robust.huber.white"}). In addition, \code{"MLM"} will compute
      a Satorra-Bentler scaled (mean adjusted) test statistic
      (\code{test="satorra.bentler"}), \code{"MLMVS"} will compute a
      mean and variance adjusted test statistic (Satterthwaite style)
      (\code{test="mean.var.adjusted"}), \code{"MLMV"} will compute a mean
      and variance adjusted test statistic (scaled and shifted)
      (\code{test="scaled.shifted"}), and \code{"MLR"} will
      compute a test statistic which is asymptotically
      equivalent to the Yuan-Bentler T2-star test statistic
      (\code{test="yuan.bentler.mplus"}). Analogously,
      the estimators \code{"WLSM"} and \code{"WLSMV"} imply the \code{"DWLS"}
      estimator (not the \code{"WLS"} estimator) with robust standard errors
      and a mean or mean and variance adjusted test statistic. Estimators
      \code{"ULSM"} and \code{"ULSMV"} imply the \code{"ULS"}
      estimator with robust standard errors
      and a mean or mean and variance adjusted test statistic.
      Finally, \code{"RBM"} requests reduced-bias M-estimation
      (penalized maximum likelihood; continuous-outcome models for now). By
      default sandwich standard errors are used
      (\code{se = "robust.huber.white"}). The type of bias reduction is
      controlled by the \code{rbm_method} element of \code{estimator_args}
      (either \code{"implicit"} (default) or \code{"explicit"}), for example
      \code{estimator = list(estimator = "RBM", rbm_method = "explicit")}.
      The \code{"explicit"} method is much faster for models with many
      parameters (it requires a single ML fit plus a one-step correction),
      and is recommended in that case.
      For the ML estimators (continuous data, single-level models), one or
      more penalty terms can be added to the discrepancy function \eqn{F}
      (the function for which \eqn{N \times F} is the chi-square test
      statistic), by adding a \code{penalty} element to the estimator
      list, for example
      \code{estimator = list("ML", penalty = list(type = "log"))}.
      A penalty term is a list with the following elements:
      \code{type}: either \code{"log"} (the penalty is minus the sum of
      the logarithms of the selected parameters; this keeps the estimated
      variances away from zero, and is useful in small samples) or
      \code{"ridge"} (the sum of the squared differences between the
      selected parameters and their target values), \code{"lasso"} (the
      sum of the absolute differences), \code{"enet"} (the elastic net: a
      mixture of lasso and ridge; see below), \code{"scad"}, \code{"mcp"},
      \code{"lsp"}, \code{"cappedl1"}, \code{"alasso"} (the adaptive
      lasso) or
      \code{"grlasso"} (the group lasso; see below), or the name of a
      user-supplied penalty function (see below);
      \code{par}: the parameters that are penalized: one or more keywords
      (\code{"variances"}, \code{"ov_variances"}, \code{"lv_variances"},
      \code{"covariances"}, \code{"ov_covariances"},
      \code{"lv_covariances"}, \code{"loadings"}, \code{"regressions"},
      \code{"intercepts"}), parameter labels or names (as shown by
      \code{coef()}), or the numbers of the free parameters (the default
      is \code{"variances"} if \code{type = "log"});
      \code{lambda}: the penalty is multiplied by this value (the default
      is 1 if \code{type = "log"});
      \code{n_scaled}: if \code{TRUE}, \code{lambda} is divided by the
      (total) sample size, so that the influence of the penalty vanishes
      in large samples (the default is \code{TRUE} if \code{type = "log"},
      and \code{FALSE} otherwise);
      \code{weight}: a weight for each selected parameter (default 1);
      \code{target}: the target values (default 0; not for
      \code{type = "log"});
      \code{alpha}: only for \code{type = "enet"}: a number between 0 and 1
      (default 0.5); the penalty for a single parameter is
      \code{alpha} times the absolute difference plus \code{1 - alpha}
      times the squared difference, so that \code{alpha = 1} is the lasso,
      and \code{alpha = 0} is ridge;
      \code{gamma}: only for \code{type = "scad"} (larger than 2; default
      3.7), \code{"mcp"} (larger than 1; default 3) and \code{"lsp"}
      (positive; default 1): the shape parameter (see below); for
      \code{type = "cappedl1"}: the cap (positive; no default);
      \code{power} and \code{init_lambda}: only for
      \code{type = "alasso"} (see below);
      \code{set}: only for \code{type = "grlasso"} (see below).
      \code{std}: the metric of the penalized parameters: \code{"none"}
      (default: the parameters as they are), \code{"std.lv"} or
      \code{"std.all"}: the penalty is applied to the standardized
      version of each parameter, as shown by
      \code{standardizedSolution()} with the same \code{type} (a
      regression coefficient is multiplied by the standard deviation of
      the predictor and divided by the one of the outcome, a covariance
      becomes a correlation, ...), where the (model-implied) standard
      deviations are functions of the parameters, as in
      \code{penalty = list(type = "lasso", par = "regressions",
      lambda = 0.1, std = "std.lv")}. For \code{"std.lv"}, only the
      latent variables are standardized. A parameter is zero if and only
      if its standardized version is zero, so the lasso-type penalties
      still set parameters exactly to zero. This element is needed if a
      penalized parameter depends on the scale of a latent variable that
      is set by a marker indicator (a regression where a latent variable
      is the outcome, or a (co)variance of latent variables): the
      optimizer can then lower the penalty without changing the
      (standardized) effect, by making the latent variable smaller and
      its other loadings larger, at the cost of the fit of the marker
      indicator only; for larger values of lambda, the penalized
      discrepancy function then has no minimum (the loadings diverge,
      the model does not converge, or a local solution is reported).
      The standardized parameters do not depend on the way the scale of
      the latent variables is set, and neither does the solution. Not
      available for \code{type = "log"}, \code{"grlasso"} and
      \code{"cappedl1"}, for penalized equalities, for a target that is
      not zero, and if \code{conditional.x = TRUE}; the term applies to
      all its parameters (also those with a \code{pen()} modifier);
      \code{pen_se} and the effective number of parameters ignore the
      derivatives of the standard deviations; the inference after
      selection of \code{lavPenaltyInference()} is not available (use
      \code{lavPenaltySplit()}).
      \code{group}: instead of \code{par}, the name of a group of
      parameters that are marked with the \code{pen()} modifier in the
      model syntax (see \code{\link{model.syntax}}); for these parameters,
      the type, the weights and the targets are specified in the model
      syntax, and only \code{lambda} is needed here. If both \code{par}
      and \code{group} are omitted, the term refers to the parameters with
      a \code{pen()} modifier (without a group name), as in
      \code{penalty = list(lambda = 0.1)}; this includes the penalized
      equalities (\code{a == pen()*b}, or \code{a =p= b}); the exception is
      \code{type = "log"}, where all the variances are selected.
      To specify several penalty terms, use a list of such lists.
      Parameters that are equal by construction (the same label, or a
      simple equality constraint) are penalized only once. The test
      statistic and the fit measures are based on the unpenalized
      discrepancy function, evaluated at the penalized estimates.
      By default, the standard errors do not take the penalty terms into
      account: they are based on the usual information matrix, evaluated
      at the penalized estimates (in small samples, this resulted in the
      best coverage of the confidence intervals). To add the hessian of
      the penalty terms to the information matrix (the bread), add the
      element \code{pen_se = "sandwich"} (bread-meat-bread, also for the
      robust standard errors) or \code{pen_se = "bread"} (the inverse of
      the penalized information matrix; only for \code{se = "standard"})
      to the estimator list; the default is \code{pen_se = "none"}.
      If the model is only identified by the penalty terms (for example,
      a ridge penalty on all the cross-loadings), the usual information
      matrix is singular, and standard errors are only available for
      \code{pen_se = "sandwich"} or \code{"bread"}.
      Lasso and elastic net: for \code{type = "lasso"} and
      \code{type = "enet"}, the penalty is not differentiable if a
      parameter equals its target, and the estimates of (some of) the
      penalized parameters are exactly equal to their target (zero) if
      \code{lambda} is large enough, for example \code{estimator =
      list("ML", penalty = list(type = "lasso", par = "regressions",
      lambda = 0.1))}. As for ridge, the penalty is added to the
      discrepancy function (the test statistic divided by the sample
      size), without a factor one half; \code{lambda} is not divided by
      the sample size (unless \code{n_scaled = TRUE}). During
      optimization, a penalized parameter is either held at its target,
      or it is released on one side of its target (where the penalty is
      smooth); when the optimizer has stopped, a released parameter that
      has moved back to its target is held, a held parameter is released
      if the gradient is larger (in absolute value) than the threshold
      that is implied by \code{lambda}, and the optimizer is started
      again, until nothing changes. The parameters that are held at their
      target are treated as fixed parameters: they do not count as free
      parameters (degrees of freedom, information criteria), their
      standard errors are zero, and the standard errors of the other
      parameters are computed as if the held parameters were fixed in the
      model syntax; the standard errors do not reflect the fact that the
      set of held parameters was selected using the data. The summary
      shows the number of parameters that are held, and their numbers (in
      the vector of free parameters) are in the \code{pen_held} element
      of \code{lavInspect(fit, "optim")}. These two types can also be
      used for penalized equalities that are linear in the parameters, as
      in \code{a =p= pen(lasso)*b} (a fused lasso; for example, the
      difference between the intercepts of two groups): if \code{lambda}
      is large enough, the two sides are exactly equal; such an equality
      is treated as an equality constraint (degrees of freedom, standard
      errors), and the numbers of the equalities that hold are in the
      \code{pen_held_con} element. The penalized quantities (the
      parameters and the equalities) must be linearly independent: the
      three equalities \code{a =p= b}, \code{b =p= c} and
      \code{a =p= c} can not be used together. Three other types are
      handled in the same way (they are also not differentiable at zero,
      and result in estimates that are exactly zero), but they penalize
      large values less than the lasso, so that the estimates of the
      parameters that are not held are less biased:
      \code{"scad"} (the smoothly clipped absolute deviation penalty: the
      same as the lasso if the absolute value of the penalized quantity u
      is smaller than \code{lambda}; then quadratic, and constant if
      \eqn{|u| > \gamma \lambda}), \code{"mcp"} (the minimax concave
      penalty: \eqn{\lambda |u| - u^2 / (2 \gamma)} if
      \eqn{|u| \le \gamma \lambda}, and constant for larger values), and
      \code{"lsp"} (the log-sum penalty:
      \eqn{\lambda \log(1 + |u| / \gamma)}); here, \eqn{\lambda} is the
      value of \code{lambda} (divided by the sample size if
      \code{n_scaled = TRUE}), and the penalty for a single quantity is
      multiplied by its weight. These three penalties are not convex: the
      penalized discrepancy function can have several local minima, and
      the solution may depend on the starting values; by default, all
      the penalized quantities are held first, and if \code{start} is a
      fitted object, the optimizer starts from its estimates
      (\code{lavPenaltyPath()} uses the solution for the previous value of
      lambda). The capped L1 penalty (\code{type = "cappedl1"}) is the
      lasso, but the penalty for a single quantity is not larger than the
      cap: \eqn{\lambda \min(|u|, \gamma)}, where the cap is the
      \code{gamma} element (which must be provided; it is on the scale of
      the penalized quantities, and it is not divided by the sample
      size), as in \code{penalty = list(type = "cappedl1",
      par = "regressions", lambda = 0.1, gamma = 0.5)}. A quantity that is
      larger than the cap (in absolute value) is not shrunken at all. The
      penalty is not differentiable at the cap either: a quantity that is
      not held is kept either below or above the cap (using bounds), and
      it moves to the other side if it ends on the cap. This penalty is
      far from convex: the solution for a cold start (all quantities held
      first) is often different from the solution that is found if the
      optimizer starts from the unpenalized estimates (\code{start} is a
      fitted object), and a quantity can not be part of a capped L1 term
      and another term of these types. For the penalties that are not
      convex, the \code{rstarts} option (for example \code{rstarts = 20})
      can be used to try several starting states of the penalized
      quantities: the solution with the smallest value of the penalized
      discrepancy function is kept. The adaptive lasso
      (\code{type = "alasso"}) is the lasso,
      where the weight of each penalized quantity is divided by the
      absolute value of this quantity for an initial set of estimates,
      raised to the power \code{power} (default 1): quantities that are
      large in the initial solution are penalized less. The initial
      estimates are those of the same model without the adaptive lasso
      terms (the other penalty terms are kept); if this model is not
      identified, a ridge penalty can be used for the initial estimates,
      by setting \code{init_lambda} (the value of lambda of this ridge
      penalty; default 0) to a positive value, for example
      \code{penalty = list(type = "alasso", lambda = 0.02,
      init_lambda = 0.05)}. The initial estimates are computed once, and
      are not changed by \code{lavPenaltyPath()}. Weights can also be
      provided directly, using the \code{weight} element (or the
      \code{weight} argument of \code{pen()}) of a lasso term. The group
      lasso (\code{type = "grlasso"}): the penalized quantities are
      divided in sets, and the penalty for a set is the square root of
      the sum of the squared (weighted) quantities, multiplied by the
      square root of the size of the set; the quantities of a set are
      either all zero (the set is held), or none of them is. The sets
      are defined by the \code{set} element: \code{"rhs"} or
      \code{"lhs"} (a set for each right-hand side, or left-hand side,
      variable of the selected parameters: for example, all the
      cross-loadings of an indicator, or all the effects of a predictor),
      or a vector with a label for each selected parameter; by default,
      all the selected parameters are a single set. In the model syntax,
      the \code{set} argument of \code{pen()} is used, as in
      \code{pen(grlasso, set = a)*x1}; in a multiple group analysis, the
      parameters of the different groups are then in the same set. A
      quantity can not be part of two sets, or of a set and another
      lasso-type term. These types are (for now) only available for the
      (default) \code{nlminb} optimizer, and for models without nonlinear
      equality constraints and without inequality constraints; linear
      equality constraints (including \code{group.equal}) are possible,
      but not in combination with bounds (unless \code{ceq.simple = TRUE}
      is used), and a parameter that is involved in a penalized equality
      can not have bounds; with \code{pd_lv = TRUE}, the (co)variances of
      the latent variables can not be selected.
      User-supplied penalty functions: the shape of a penalty can be
      specified as an R function, by adding a \code{pen_fun} element (a
      named list of functions) to the estimator list; the name of a
      function can then be used as the \code{type} of a penalty term (and
      in the \code{pen()} modifier in the model syntax), for example
      \code{estimator = list("ML", penalty = list(type = "huber",
      par = "regressions", lambda = 0.1), pen_fun = list(huber =
      function(u) ifelse(abs(u) < 1, u^2, 2 * abs(u) - 1)))}. The
      function has a single argument: a numeric vector with the penalized
      quantities (the selected parameters minus their targets, or the
      differences between the two sides of the penalized equalities); it
      returns a numeric vector of the same length, with the value of the
      penalty for each element. These values are multiplied by the
      weights and by \code{lambda}, and they are summed. As for a ridge
      penalty, a value for \code{lambda} is needed, and it is not divided
      by the sample size (unless \code{n_scaled = TRUE}). The names are
      not case sensitive, and the names of the built-in types can not be
      used. The function should be smooth: the optimizer needs the first
      derivative, and the second derivative is needed for
      \code{pen_se = "sandwich"} or \code{"bread"}; functions that are not
      differentiable (like the absolute value, for a lasso penalty) should
      be replaced by a smooth approximation, and the estimates of the
      penalized parameters are never exactly zero. The exception is a
      function with a kink at zero (like the absolute value), which is
      declared by providing a list with the elements \code{fun} and
      \code{kink} instead of the function: \code{pen_fun = list(myabs =
      list(fun = function(u) abs(u), kink = TRUE))}. Such a function is
      handled like the lasso-type penalties above: the estimates of the
      penalized parameters can be exactly zero (and penalized equalities,
      if they are linear in the parameters, can hold exactly), with the
      same consequences for the standard errors and the degrees of
      freedom, and with the same restrictions; \code{lavPenaltyPath()}
      provides a default sequence of lambda values, and a refit. The kink
      must be symmetric (the slope just above zero is positive, and it is
      minus the slope just below zero; the slopes are determined
      numerically), the function must be finite at zero, and it should be
      smooth everywhere else. By default, the
      derivatives are computed numerically. To provide them, add a second
      argument \code{deriv} to the function, which then returns the value
      (\code{deriv = 0}), the first derivative (\code{deriv = 1}) or the
      second derivative (\code{deriv = 2}), for example \code{function(u,
      deriv = 0) switch(deriv + 1, u^4, 4 * u^3, 12 * u^2)}. If the
      function returns a value that is not finite (for example, the
      logarithm of a negative number), the penalty is infinite, and the
      optimizer stays away from this region.
      The penalty terms are shown in the header of the summary output.
      Note that a ridge penalty depends on the scale of the
      observed variables. The penalty terms are not available in
      combination with \code{optim_method = "gn"} or \code{"em"}.
      Shrinkage towards a target: for ML estimation (complete, continuous
      data, single-level models), the sample covariance matrix \eqn{S} can
      be shrunken towards a (model-based) target matrix \eqn{T} during
      estimation, by adding a \code{shrinkage} element to the estimator
      list: \code{estimator = list("ML", shrinkage = list(target = "block",
      nu = "cv"))}, or simply \code{shrinkage = TRUE}. The estimates are
      those that minimize the discrepancy function for
      \eqn{(1 - k) S + k T}, where \eqn{k = \nu / (N + \nu)}, and
      \eqn{\nu} (the intensity) is the number of pseudo observations that
      the target is worth. This is equivalent to adding the penalty
      \eqn{(\nu/N) F(T, \Sigma)} to the discrepancy function, and it may
      result in (much) more accurate estimates in small samples,
      in particular if the indicators are not very reliable. The targets
      are defined in the correlation metric: the sample variances are not
      changed, and neither are the correlations that involve a variable
      that is not an indicator of a latent variable. The elements of the
      shrinkage list are:
      \code{target}: \code{"block"}: the correlations among the indicators
      of the same latent variable are replaced by their mean, and the
      correlations between the indicators of two different latent
      variables are replaced by their mean (the indicators of a latent
      variable are assumed to be positively related: reverse-keyed items
      should be recoded); \code{"factor"}: a model with one factor per set
      of indicators (free loadings, and free factor correlations), fitted
      by least squares to the sample correlations;
      \code{c("block", "factor")}: both targets (only for
      \code{nu = "analytic"}); or a matrix (a list of matrices if there
      are multiple groups) with column names: a user-specified target.
      \code{nu}: a non-negative number; or \code{"cv"}: the value is
      selected by K-fold cross-validation (for a grid of values, the model
      is fitted to the shrunken matrix of the training cases, and the
      loglikelihood of the model-implied moments is evaluated for the
      cases that were left out; this needs the raw data); or
      \code{"analytic"}: the value that minimizes the expected squared
      error of the shrunken correlations (normal theory; this needs the
      sample covariance matrix only); if two targets are given, the
      weights of both targets are determined jointly. The default
      (\code{"auto"}) is \code{"cv"} (with \code{target = "block"}) if the
      raw data are available, and \code{"analytic"} (with
      \code{target = c("block", "factor")}) otherwise.
      \code{cv_folds}: the number of folds (default 5).
      \code{cv_grid}: the values of \code{nu} that are compared (default:
      0, 2, 5, 10, 20, 40, 80, 160, 320, 640).
      \code{cv_seed}: a seed for the random assignment of the cases to the
      folds (by default, no seed is set, and the selected value may differ
      from run to run).
      \code{max_weight}: the largest (total) weight \eqn{k} of the
      target(s) for \code{nu = "analytic"} (default 0.95).
      \code{log_penalty}: if \code{TRUE} (the default), a log penalty for
      the variances (\code{penalty = list(type = "log")}, see above) is
      added to the penalty terms: without it, the shrunken estimates are
      (much) less accurate in small samples; the term is not added if the
      penalty terms of the estimator list already contain a term of type
      \code{"log"} (which is then used as is); if \code{FALSE}, only the
      penalty terms of the estimator list (if any) are used.
      In a multiple group analysis, the targets are computed per group;
      cross-validation selects a single value of \code{nu}, while the
      analytic rule is applied per group. The test statistic, the fit
      measures and the standard errors are based on the original sample
      statistics, evaluated at the shrunken estimates; the standard errors
      do not take the shrinkage (or the selection of \code{nu}) into
      account. Because the shrunken estimates do not minimize the
      discrepancy function for the original sample statistics, the
      standard test statistic (and its scaled versions, eg
      \code{"satorra.bentler"} or \code{"yuan.bentler.mplus"}) is too
      large, also if the model is correct and the data are normal. Browne's
      residual-based test statistics are not affected. Therefore, if
      shrinkage is used (and the \code{test} argument is not specified),
      \code{"browne.residual.nt.model"} is the test statistic that is used
      for the fit measures (see \code{standard.test}), and if the
      estimator implies a robust test statistic (\code{"MLR"},
      \code{"MLM"}, \code{"MLMV"}, ...), the scaled test statistic is
      replaced by \code{"browne.residual.adf.model"} (which may be
      conservative in small samples). For the same reason, the observed
      information is not reliable, and \code{information = "expected"} is
      used (unless the \code{information} argument is specified), also for
      the robust standard errors. The target, the selected value of \code{nu}
      and the rule are shown in the header of the summary output, and all
      the details (including the cross-validation table) are available in
      \code{lavInspect(fit, "optim")$shrinkage}. Shrinkage can be combined
      with other penalty terms (eg a ridge penalty for the regressions).}
    \item{\code{likelihood}:}{Only relevant for ML estimation. If 
      \code{"wishart"}, the Wishart likelihood approach is used. In this 
      approach, the covariance matrix has been divided by N-1, and both 
      standard errors and test statistics are based on N-1.
      If \code{"normal"}, the normal likelihood approach is used. Here,
      the covariance matrix has been divided by N, and both standard errors
      and test statistics are based on N. If \code{"default"}, it depends
      on the mimic option: if \code{mimic="lavaan"} or \code{mimic="Mplus"},
      normal likelihood is used; otherwise, Wishart likelihood is used.
      For two-level models, or if \code{missing = "ml"} (or \code{"ml.x"}),
      there is no Wishart version of the likelihood, and the normal
      likelihood is always used. For robust standard errors and scaled
      test statistics, the matrix Gamma (and the first-order information) is
      rescaled to match the N-1 version of the covariance matrix, unless
      \code{mimic = "EQS"}: EQS (and LISREL) do not rescale Gamma. If there are
      multiple groups, the weight of a group is based on n_g - 1 (instead of
      n_g), where n_g is the sample size of the group. The loglikelihood, AIC
      and BIC are always based on the normal likelihood of the data, evaluated
      at the estimates.}
    \item{\code{link}:}{Not used yet. This is just a placeholder until
      the MML estimator is back.}
    \item{\code{information}:}{If \code{"expected"}, the expected 
      information matrix is used (to compute the standard errors). If 
      \code{"observed"}, the observed information matrix is used. 
      If \code{"first.order"}, the information matrix is based on the
      outer product of the casewise scores. See also the options
      \code{h1_information} and \code{observed_information} for
      further control. If \code{"default"}, the value is set depending 
      on the estimator, the missing argument, and the mimic option. For ML,
      it is \code{"observed"} if \code{missing = "ml"} (without clusters), or
      if the standard errors are of the (Huber-White) sandwich type, as is the
      case by default for
      \code{estimator = "MLR"}, with sampling weights, and with clustered
      data; otherwise, it is \code{"expected"}. If
      the argument is a vector with two elements, the first element
      is used for the computation of the standard errors, while the
      second element is used for the (robust) test statistic.}
   \item{\code{h1_missing_method}:}{Character. Only used for multilevel
      models with missing data (and \code{missing = "ml"}). If \code{"em"}
      (the default since 0.7-1), the means and (co)variances of the
      unrestricted (h1) model are estimated using the EM algorithm,
      integrating over both the cluster random effects and the missing
      values (this mimics Mplus). If \code{"fiml"}, the unrestricted model
      is estimated using quasi-Newton optimization (nlminb) with a cholesky
      parameterization of the covariance matrices (this was the default
      in versions < 0.7-1). See the \code{em_h1_args} option to control
      the EM algorithm.}
   \item{\code{em_h1_args}:}{List. Options related to the EM algorithm
      that is used to estimate the means and (co)variances of the
      unrestricted (h1) model. This is only relevant for multilevel models,
      and for single-level models with missing data (and
      \code{missing = "ml"} or \code{missing = "two.stage"}). The default
      values are \code{em_h1_args = list(max_iter = "default",
      tol = "default", min_variance = 1e-05, warn = TRUE,
      non_pd_action = "stop", non_pd_tol = 1e-05,
      acceleration = "squarem", fused = TRUE)}. The \code{max_iter}
      element sets the
      maximum number of EM iterations; the \code{tol} element sets the
      tolerance used to determine convergence. If \code{"default"}, they
      are set to 500 and 1e-05 respectively in the single-level setting
      (where the EM algorithm stops when the largest absolute change in
      the parameter values is smaller than \code{tol}), and to 5000 and
      1e-04 respectively in the multilevel setting (where the EM algorithm
      stops when the change in the loglikelihood is smaller than
      \code{tol}). The \code{min_variance} element sets the minimum value
      a variance can take during the EM iterations (multilevel only):
      whenever a within-level variance drops below this value, it is fixed
      to this value (and the corresponding covariances are set to zero).
      If the \code{warn} element is \code{TRUE} (the default),
      a warning is produced if the EM algorithm reaches \code{max_iter}
      iterations without converging. The \code{non_pd_action} element
      controls what happens if an EM estimated variance-covariance matrix
      is (near) singular: if any variance is (near) zero, or if the
      smallest eigenvalue of the matrix is smaller than the
      \code{non_pd_tol} element. This typically happens when a (within or
      between) variance of an observed variable approaches zero, but the
      full matrix may also be (near) singular. If \code{non_pd_action =
      "stop"} (the default), estimation stops with an error message; if
      \code{"warn"}, a warning is produced, and estimation continues; if
      \code{"none"}, estimation continues silently. The
      \code{acceleration} element controls whether the EM iterations are
      accelerated. If \code{"squarem"} (the default), the SQUAREM scheme
      (Varadhan & Roland, 2008) is used: every cycle takes two EM steps,
      extrapolates, and takes one stabilizing EM step from the
      extrapolated point, with a loglikelihood safeguard; this typically
      reduces the number of EM steps considerably (in particular when
      some variances approach zero), and converges to the same solution.
      If \code{"qn"}, a quasi-Newton scheme (Zhou, Alexander & Lange,
      2011; the \code{"qn"} method of the \pkg{turboEM} package) is used
      instead: a low-rank secant approximation of the EM map is used to
      take a quasi-Newton step towards the fixed point, again with a
      loglikelihood safeguard. If \code{"none"}, the plain (unaccelerated)
      EM iterations are used. If the \code{fused} element is \code{TRUE}
      (the default), the
      loglikelihood is computed as a cheap byproduct of the E-step
      quantities (only used in the two-level setting with missing data,
      for the plain EM iterations); if \code{FALSE}, a separate
      (stand-alone) loglikelihood evaluation is used in every iteration;
      both give identical results.}
   \item{\code{h1_information}:}{If \code{"structured"} (the default), the
      unrestricted (h1) information part of the (expected, first.order or 
      observed if h1 is used) information matrix is based on the structured, 
      or model-implied statistics (model-implied covariance matrix, 
      model-implied mean vector, etc.). 
      If \code{"unstructured"}, the unrestricted (h1) information part is
      based on sample-based statistics (observed covariance matrix, observed
      mean vector, etc.) If
      the argument is a vector with two elements, the first element
      is used for the computation of the standard errors, while the
      second element is used for the (robust) test statistic.}
   \item{\code{observed_information}:}{If \code{"hessian"}, the observed
      information matrix is based on the hessian of the objective function.
      If \code{"h1"}, an approximation is used that is based on
      the observed information matrix of the unrestricted (h1) model. If
      the argument is a vector with two elements, the first element
      is used for the computation of the standard errors, while the
      second element is used for the (robust) test statistic. If the
      second element is not set (the default), the choice is made for each
      scaled test statistic separately: \code{"hessian"} for
      \code{"yuan.bentler.mplus"} (this is how this test statistic is
      defined), and \code{"h1"} for all the other scaled test statistics
      (\code{"satorra.bentler"}, \code{"yuan.bentler"},
      \code{"scaled.shifted"}, \code{"mean.var.adjusted"}, ...). In this
      way, the value of a test statistic does not depend on the other test
      statistics that are requested, and \code{lavTest()} gives the same
      value as a model that was fitted with this test statistic. (Until
      0.7-4, \code{"h1"} was used for all the test statistics as soon as
      more than one scaled test statistic was requested.) This only matters
      if the observed information is used for the test statistics.}
   \item{\code{information_bread}:}{Only used when the standard errors are
      based on a sandwich-type (robust) covariance matrix
      (\code{se = "robust.sem"} or \code{se = "robust.huber.white"}).
      If set to \code{"expected"} or \code{"observed"}, this type of
      information matrix is used for the bread (the outer matrices) of the
      sandwich only, while all the ingredients of the meat (the inner
      matrix) remain based on the (first element of the)
      \code{information} option. If \code{"default"}, the (first element
      of the) \code{information} option is used for the bread as well,
      with two exceptions (both new in 0.7-2). First, for categorical
      data (single-level or two-level) estimated with DWLS or ULS and
      \code{se = "robust.sem"} (e.g., estimator \code{"WLSMV"} or
      \code{"ULSMV"}), \code{"default"} resolves to \code{"observed"}: the
      bread is then based on the full hessian of the (D)WLS/ULS fit
      function, which (unlike the expected-information bread) remains
      consistent when the model does not fit perfectly. When the model
      fits well, both versions are virtually identical; the classic
      standard errors remain available with
      \code{information_bread = "expected"} (this is the default if
      \code{mimic = "Mplus"}). The point estimates and all
      test statistics are not affected. Second, for the structural part
      of a \code{\link{sam}} model with \code{se = "local"},
      \code{"default"} resolves to \code{"observed"} as well; see the
      \code{struc_args} argument in \code{\link{sam}}. The summary header
      shows an additional \code{Information bread} line whenever the bread
      deviates from the (first element of the) \code{information} option.}
   \item{\code{information_meat_hc}:}{Character. Small-sample correction
      of the first-order (casewise) sandwich standard errors (new in
      0.7-3). Only used when the standard errors are based on the
      crossproduct of casewise contributions: \code{se =
      "robust.huber.white"} (casewise scores), \code{se = "robust.sem"}
      (casewise moment contributions), and the \code{se = "local"} and
      \code{se = "twostep.huber.white"} standard errors of
      \code{\link{sam}}. These sandwiches are the analogue of the
      \code{"HC0"} estimator of a regression model and inherit its
      small-sample downward bias. The possible values mirror the
      regression corrections: \code{"HC0"} (the default; no correction),
      \code{"HC1"} (the whole covariance matrix is multiplied by
      \eqn{n/(n - p)}, with \eqn{p} the number of free parameters -- for
      \code{\link{sam}}, the number of free structural parameters, not
      counting the (co)variances of the exogenous variables),
      \code{"HC2"} and \code{"HC3"}. For \code{"HC2"} and \code{"HC3"},
      the casewise influence values of the regression coefficients
      (including the intercept) of each regression equation are
      multiplied by \eqn{(1 - h_{ij})^{-1/2}} (\code{"HC2"}) or
      \eqn{(1 - h_{ij})^{-1}} (\code{"HC3"}), where \eqn{h_{ij}} is
      the leverage of case \eqn{i} in the design matrix (intercept plus
      predictors) of equation \eqn{j}; observed predictors are taken
      from the data, latent predictors are replaced by their Bartlett
      factor scores (in local SAM: the step-1 factor scores, with
      products for latent interaction terms). For an observed-variable
      regression with \code{fixed_x = TRUE}, this reproduces the
      classical HC2/HC3 estimators (e.g., \code{sandwich::vcovHC()})
      exactly. All other parameters (factor loadings, (residual)
      variances, ...) keep their uncorrected (HC0) contributions; only
      \code{"HC1"} affects them. A parameter constrained equal across
      groups is adjusted with the leverage of each group's own equation;
      a coefficient that appears in several equations of the same group
      takes the leverage of the first equation. Simulation evidence
      (see the references in the source) suggests \code{"HC2"} for
      regressions on observed variables and for local SAM (with or
      without latent interactions) below \eqn{N = 500}, and
      \code{"HC3"} for latent regressions in a joint SEM with small
      samples and heavy-tailed predictors, where it tracks the
      delete-one jackknife; \code{"HC1"} tends to overcorrect badly for
      latent variable models with many parameters. The corrections are
      available for single-level, independent observations only (not
      for clustered or multilevel data); \code{"HC2"}/\code{"HC3"} need
      continuous data (raw data for \code{se = "robust.sem"}, which must
      be complete), and are not available for \code{se = "local.nt"} or
      with across-group equality constraints in the measurement part of
      a \code{\link{sam}} model. Point estimates and test statistics are
      not affected. The summary header shows an additional
      \code{Information meat small-sample correction} line whenever the
      correction is not \code{"HC0"}. For the local standard errors of
      \code{\link{sam}}, the correction is not applied (\code{"HC0"} is
      used, and the summary says so) whenever a lambda truncation engaged
      in one of the measurement blocks (see the \code{lambda1_floor} and
      \code{lambda2_floor} local options in \code{\link{sam}}): the
      local standard errors are already conservative in that regime, and
      the correction would only stack on top of that.}
   \item{\code{se}:}{If \code{"standard"}, conventional standard errors
      are computed based on inverting the (expected, observed or first.order) 
      information matrix. If \code{"robust.sem"}, conventional robust
      standard errors are computed.  If \code{"robust.huber.white"},
      standard errors are computed based on the 'mlr' (aka pseudo ML,
      Huber-White) approach.
      If \code{"robust"}, either \code{"robust.sem"} or
      \code{"robust.huber.white"} is used depending on the estimator,
      the mimic option, and whether the data are complete or not.
      If \code{"robust.sem.nt"} (the default for \code{estimator =
      "ULS"} and \code{"DWLS"} with continuous data), the sandwich is
      based on the normal-theory covariance matrix of the sample
      statistics; as this matrix only depends on the sample moments, these
      standard errors are also available if only \code{sample_cov} is
      provided (for \code{"ULS"}; also for a correlation structure).
      For the non-iterative estimators with delta-method standard errors
      over the sample moments (\code{"MGM"}, \code{"JS"}/\code{"JSA"}),
      \code{"robust"} selects the ADF (distribution-free) moment
      covariance, which equals the infinitesimal-jackknife (sandwich)
      covariance of the estimator. For the \code{"MGM"} and \code{"IV"}
      estimators, the ADF moment covariance (and the corresponding test
      statistic \code{"browne.residual.adf"}) is the default if sampling
      weights are used: the normal-theory version ignores the sampling
      weights.
      If \code{"boot"} or \code{"bootstrap"}, bootstrap standard errors are
      computed using standard bootstrapping (unless Bollen-Stine bootstrapping
      is requested for the test statistic; in this case bootstrap standard
      errors are computed using model-based bootstrapping).
      If \code{"none"}, no standard errors are computed.}
   \item{\code{test}:}{Character vector. See the documentation of
      the \code{\link{lavTest}} function for a full list. Multiple names
      of test statistics can be provided. If \code{"default"}, the value
      depends on the values of other arguments. For \code{estimator =
      "ML"} (since 0.7-3), the default is \code{c("standard",
      "browne.residual.nt.model")}: in addition to the standard LRT
      chi-square statistic, Browne's residual-based (NT, model-based)
      test statistic (also known as the reweighted least-squares (RLS)
      statistic) is computed, as its type I error rates are much closer
      to the nominal level. With incomplete data (\code{missing = "ml"};
      also for two-level data),
      the sample-based version (\code{"browne.residual.nt"}) is used
      instead (since 0.7-4), where the covariance matrix of the sample
      statistics is based on the observed information of the saturated
      model, evaluated at the saturated estimates: with incomplete data,
      the model-based version is conservative and has less power.
      With sampling weights, the ADF version
      (\code{"browne.residual.adf"}) is used instead; for two-level
      data, the NT model-based version is available since 0.7-4 (also
      with \code{conditional_x = TRUE}); in a few other settings where no
      suitable Gamma matrix is available, only the standard statistic is
      computed. For \code{estimator = "ULS"} and \code{"DWLS"} with
      continuous data, the default is \code{c("standard",
      "browne.residual.nt")} (or \code{"browne.residual.adf"} if
      \code{se = "robust.sem"}); since 0.7-5, this is also the default
      for a correlation structure (\code{correlation = TRUE}), where the
      residuals are those of the correlations, and Gamma is the
      (normal-theory or ADF) covariance matrix of the sample
      correlations. See also the
      \code{\link{lavTest}} function to extract (alternative)
      test statistics from a fitted lavaan object. FMG test names such as
      \code{"peba4"}, \code{"pols3"}, \code{"pall"}, and \code{"all"} can be
      requested here for supported ML-family models. The convenience value
      \code{"fmg"} resolves to \code{"peba4_rls"} for one-model tests.}
   \item{\code{standard_test}:}{Character. Choose the test statistic
    that will be used to compute fit measures (like CFI or RMSEA).
    The default is \code{"standard"}, but it could also be (for example)
    \code{"Browne.residual.nt"}, or an FMG test name such as
    \code{"peba4"} or \code{"fmg"}.}
   \item{\code{scaled_test}:}{Character. Choose the test statistic
    that will be scaled (if a scaled test statistic is requested).
    The default is \code{"standard"}, but it could also be (for example)
    \code{"Browne.residual.nt"}.}
   \item{\code{gamma_n_minus_one}}{Logical. If \code{TRUE}, we divide the
     Gamma matrix by N-1 (instead of the default N).}
   \item{\code{gamma_unbiased}}{Logical. If \code{TRUE}, we compute an
     unbiased version for the Gamma matrix. Only available for single-level
     complete data and when \code{conditional_x = FALSE} and
     \code{fixed_x = FALSE} (for now). Suffixless FMG test names use this
     option to choose between biased and unbiased Gamma.}
   \item{\code{se_delta_second_order}}{Logical. If \code{FALSE} (the
     default), the standard errors of defined parameters (introduced with
     the \code{:=} operator) and of standardized parameters (as returned
     by \code{standardizedSolution()} or \code{lavInspect(., "vcov.std.*")})
     are computed using the first-order delta method. If \code{TRUE}, the
     second-order delta method is used, which adds the term
     \eqn{\frac{1}{2}\textrm{tr}(H V H V)} (where \eqn{H} is the Hessian
     of the transformed parameter and \eqn{V} is the parameter covariance
     matrix) to the first-order variance approximation. This may improve
     accuracy when the transformation is a strongly non-linear function
     of the model parameters. Has no effect when standard errors are
     obtained by bootstrapping or by the Monte Carlo method.}
   \item{\code{se_def}}{Character. Method for computing standard errors
     (and confidence intervals) of defined parameters (introduced with
     the \code{:=} operator). The default is \code{"default"} (or
     equivalently \code{"delta"}), which uses the delta method (respecting
     \code{se_delta_second_order}). Set to \code{"monte.carlo"} to use
     the Monte Carlo method of Preacher and Selig (2012). Under this
     method, \code{R} draws are taken from
     \eqn{\textit{MVN}(\hat{\theta}, \widehat{\textit{Var}}(\hat{\theta}))},
     the defined parameter is evaluated for each draw, and standard
     errors are obtained as the standard deviation of these realizations.
     Confidence intervals (in \code{parameterEstimates()} and
     \code{standardizedSolution()}) are based on percentile bounds of
     the Monte Carlo distribution, and therefore can be asymmetric (just
     like bootstrap intervals). Has no effect when
     \code{se = "bootstrap"}.}
   \item{\code{monte_carlo}}{List of settings for the Monte Carlo method
     (used when \code{se_def = "monte.carlo"}). Currently recognizes:
     \code{R} (integer; number of Monte Carlo draws; default 20000) and
     \code{seed} (integer or \code{NULL}; optional seed for
     reproducibility).}
   \item{\code{bootstrap}:}{Number of bootstrap draws, if bootstrapping is 
     used. This can also be a list with elements \code{R} (the number of
     bootstrap draws; default 1000) and \code{method}. If \code{method} is
     \code{"refit"} (the default), the model is refitted for every bootstrap
     sample. If \code{method} is \code{"ij"} or \code{"hoij2"}, the
     bootstrap draws are approximated by the (first-order or second-order)
     infinitesimal jackknife, without refitting the model. For
     \code{"hoij2"}, the elements \code{guard} (logical; default
     \code{TRUE}) and \code{guard_tol} (default 0.25) control whether the
     model is still refitted for those bootstrap samples where the
     approximation is not accurate enough; see
     \code{\link{lavBootstrap}} for details. In the fitted object, the
     \code{bootstrap} option is always stored as a single integer (the
     number of bootstrap draws); the other elements are stored in the
     \code{bootstrap_args} option.}
   \item{\code{bootstrap_args}:}{List. The settings of the bootstrap
     (apart from the number of draws): \code{method}, \code{guard} and
     \code{guard_tol}. They can also be provided as elements of the
     \code{bootstrap} option (see above).}
   \item{\code{do_fit}:}{If \code{FALSE}, the model is not fit, and the 
     current starting values of the model parameters are preserved.}
   \item{\code{backend}:}{Character (or function). The estimation
     backend: \code{"lavaan"} (the default), or the name of a backend
     registered with \code{\link{lavBackendRegister}} (for example a
     package that estimates models with data-defined (\code{":~"})
     parameters using a casewise likelihood). lavaan then prepares the
     model as with \code{do_fit = FALSE}, hands the object to the backend,
     and imports its results (see \code{\link{lavImportResults}}). A bare
     function \code{function(object, args)} is accepted as a shortcut for
     interactive use; it is registered under an anonymous name for the
     session. With \code{se = "bootstrap"}, every bootstrap replicate is
     estimated by the backend as well (ordinary nonparametric bootstrap
     only); likewise for \code{lavBootstrap()} on the fitted object.}
   \item{\code{backend_args}:}{List. Settings passed on to the backend
     (the \code{args} argument of its function).}
}

Optimization options:

\describe{
    \item{\code{integration_ngh}:}{Integer. The number of Gauss-Hermite
      quadrature points (per dimension) used for numerical integration.
      The default is 21. Numerical integration is used when
      \code{estimator = "MML"}, and for two-level models with random
      slopes for \emph{latent} covariates (the \code{rv()} modifier;
      only the latent-covariate slopes are integrated numerically, all
      other random effects are handled in closed form).}
    \item{\code{control}:}{A list containing control parameters passed to
      the external optimizer. By default, lavaan uses \code{"nlminb"}. 
      See the manpage of \code{\link{nlminb}} for an overview of the control 
      parameters. If another (external) optimizer is selected, see the
      manpage for that optimizer to see the possible control parameters.}
    \item{\code{optim_method}:}{Character. The optimizer that should be
      used. For unconstrained optimization or models with only linear
      equality constraints (i.e., the model syntax
      does not include any "==", ">" or "<" operators),
      the available options are \code{"nlminb"} (the default), \code{"BFGS"},
      \code{"L-BFGS-B"}. These are all quasi-newton methods.
      If the optimizer is not specified (and no \code{control} arguments
      are given), \code{"L-BFGS-B"} is used instead of \code{"nlminb"} for
      (single-level) models with many free parameters: at least 2000, and
      at least four times the number of observed variables. For these
      models, most of the computing time of \code{nlminb} is spent on
      updating its (dense) quasi-newton matrix, while \code{"L-BFGS-B"}
      only stores a limited number of correction pairs. Use
      \code{optim_method = "nlminb"} to switch this off. A
      Gauss-Newton (Fisher scoring) method with Levenberg-Marquardt
      damping is also available (\code{optim_method = "GN"}); it can be
      used with the \code{"ML"}, \code{"GLS"}, \code{"WLS"},
      \code{"DWLS"}, \code{"ULS"}, \code{"DLS"}, \code{"NTRLS"} and
      \code{"catML"} estimators, and is the default when
      \code{estimator = "DLS"}. For multilevel models, an EM algorithm
      is also available (\code{optim_method = "em"}); this is the
      default for two-level models with \code{missing = "ml"} (as the
      EM algorithm is more robust in that setting; this also mimics
      Mplus); see the \code{em_args} option to control the EM
      algorithm. For two-level models with random slopes (the
      \code{rv()} modifier), \code{optim_method = "em"} uses a
      dedicated EM algorithm. Note that for any
      \code{optim_method = "em"} fit, variances that are fixed to zero
      are replaced by the (small) value \code{em_args$zerovar_offset}
      (as in Mplus, which uses the same 'minimum variance' device); as
      a result, the reported loglikelihood may differ slightly from an
      \code{optim_method = "nlminb"} fit of the same model (which uses
      the exact zero values).
      For constrained
      optimization, the only available option is \code{"nlminb_constr"},
      which uses an augmented Lagrangian minimization algorithm.}
    \item{\code{optim_force_converged}:}{Logical. If \code{TRUE}, pretend
      the model has converged, no matter what.}
    \item{\code{optim_fix_saturated}:}{Logical. Only used for multilevel
      models. If \code{TRUE} (the default), and one or more blocks (levels)
      of the model are saturated (i.e., all variances/covariances and
      means/intercepts of the observed variables of that block are free
      and unconstrained), the free parameters of these blocks are
      (temporarily) fixed to their h1 (unrestricted model) estimates during
      optimization, as their estimated values are already known. This often
      helps convergence. After the optimization, they are treated as free
      parameters again (e.g., when standard errors are computed).}
    \item{\code{optim_dx_tol}}{Numeric. Tolerance used for checking if
      the elements of the (unscaled) gradient are all zero (in absolute
      value). The default value is 0.001.}
    \item{\code{optim_parscale}:}{Character. If \code{"standardized"},
      the optimizer works with rescaled parameters: each free parameter
      is multiplied by the factor that would transform it to its
      standardized metric (as if all observed variables had unit
      variance; a latent variable takes the scale of its marker
      indicator). This makes the optimization problem better conditioned
      when the observed variables have very different variances, and
      the scaling is safe to use with any type of constraint (the
      constraints are always imposed on the original parameters). The
      default is \code{"none"}; the retry strategy of the optimizer
      (see \code{optim_attempts}) uses \code{"standardized"} when the
      first attempt fails. Note that the \code{rescale_data} option
      offers a more radical solution for badly scaled data.}
    \item{\code{gn_args}:}{List. Options related to the Gauss-Newton
      optimizer (\code{optim_method = "GN"}). The default values are
      \code{gn_args = list(max_iter = 200, tol_x = 1e-05,
      tol_g = 1e-06)}. The \code{max_iter} element sets the maximum
      number of Gauss-Newton iterations. Optimization stops when either
      the (scaled) gradient of the discrepancy function is smaller than
      \code{tol_g}, or the root mean square of the difference between
      the old and new parameter values is smaller than \code{tol_x}.}
    \item{\code{bounds}:}{Only used if \code{optim_method = "nlminb"}.
      If logical: \code{FALSE} implies no bounds are imposed on the parameters.
      If \code{TRUE}, this implies \code{bounds = "wide"}. If character,
      possible options are \code{"none"} (the default), \code{"standard"},
      \code{"wide"}, \code{"pos.var"}, \code{"pos.ov.var"}, and 
      \code{"pos.lv.var"}. 
      If \code{bounds = "pos.ov.var"}, the observed variances are forced to be
      nonnegative. If \code{bounds = "pos.lv.var"}, the latent variances are
      forced to be nonnegative. If \code{bounds = "pos.var"}, both observed
      and latent variances are forced to be nonnegative. If 
      \code{bounds = "standard"}, lower and upper bounds are computed for
      observed and latent variances, and factor loadings. If
      \code{bounds = "wide"}, lower and upper bounds are computed for
      observed and latent variances, and factor loadings; but the range of
      the bounds is enlarged (allowing again for slightly negative variances).
      There is no upper bound for a latent variance if its metric is
      determined by another group (\code{std_lv = TRUE} and equal factor
      loadings), or if the indicators are ordered variables with free scaling
      factors.
      For multilevel models, the bounds are computed for each level
      separately, using the within and between variances of the unrestricted
      (h1) model (see the \code{upper_factor_between} element of the
      \code{optim_bounds} option); automatic bounds are not available (yet)
      for models with random slopes.}
    \item{\code{optim_bounds}:}{List. This can be used instead of the 
      \code{bounds} argument to allow more control. Possible elements of the
      list are \code{lower}, \code{upper}, \code{lower_factor} and 
      \code{upper_factor}. All of these accept a vector. The \code{lower} and
      \code{upper} elements indicate for which type of parameters bounds
      should be computed. Possible choices are \code{"ov.var"}, \code{"lv.var"},
      \code{"loadings"} and \code{"covariances"}. The \code{lower_factor} and 
      \code{upper_factor} elements should have the same length as the 
      \code{lower} and \code{upper} elements respectively. They indicate the
      factor by which the range of the bounds should be enlarged (for 
      example, 1.1 or 1.2; the default is 1.0). Other elements are
      \code{min_reliability_marker} which sets the lower bound for the
      reliability of the marker indicator (if any) of each factor 
      (default is 0.1). The \code{min_var_lv_endo} element indicates
      the lower bound of the variance of any endogenous latent variable
      (default is 0.0). Finally, the \code{upper_factor_between} element is
      only used for multilevel models: it is the factor by which the
      between-level variances of the unrestricted (h1) model are
      multiplied before they are used to compute the upper bounds of the
      between-level parameters (default is 1.5). This extra slack is
      needed because the model-implied between-level variances can be
      larger than those of the unrestricted model, in particular if the
      intraclass correlations are small or the number of clusters is
      small.}
    \item{\code{pd_lv}:}{Logical, or \code{"auto"}. If \code{TRUE}, the
      model is estimated
      in such a way that the variance-covariance matrix of the latent
      variables is positive definite. To achieve this, the free (residual)
      variances and covariances of the latent variables (the elements of
      the Psi matrix) are replaced, during optimization only, by the
      elements of the Cholesky factor of this matrix. Covariances that are
      fixed to zero remain exactly zero. If the solution is in the interior
      of the admissible region, the results are identical to those of the
      default setting (\code{pd_lv = FALSE}). If the solution is on
      (or very close to) the boundary (for example, a correlation between
      two latent variables that is equal to one, or a latent variance that
      is equal to zero), a warning is given. In this case, the boundary is
      treated as an active (inequality) constraint: the standard errors
      are computed as if the model was restricted to this boundary (just
      like a parameter that sits on a bound), and some standard errors may
      be zero. The degrees of freedom are not adjusted, and the test
      statistic(s) may not follow a chi-square distribution. This option
      is currently only available if the variances of the latent
      variables are either free or fixed to a positive value (for example,
      \code{std_lv = TRUE}), if the covariances among the latent variables
      are either free or fixed to zero, and if these variances and
      covariances are not
      involved in equality or inequality constraints and have no
      user-specified bounds; in all other cases, an error is given.
      Automatic bounds (see the \code{bounds} option) are ignored for
      these variances and covariances. In two-level models, the random
      slopes (see the \code{rv()} modifier) are treated as latent
      variables, so that the variance-covariance matrix of the random
      effects is positive definite too. This option is available if the
      model is estimated by a quasi-Newton optimizer (for example,
      \code{optim_method = "nlminb"}), or by the EM algorithm
      (\code{optim_method = "em"}; the M-step is then a constrained
      M-step). If \code{"auto"}, the option is applied wherever this is
      possible: a set of (correlated) latent variables that can not be
      handled (for example, because \code{group_equal} includes
      \code{"lv.variances"}) is silently left alone instead of raising an
      error, and nothing is done if the optimizer does not support this
      option. Note that with \code{"auto"}, two models that are compared
      may not have been estimated in the same way. The default is
      \code{FALSE}, unless the model contains random slopes (see the
      \code{rv()} modifier): in that case, the default is \code{"auto"},
      except if \code{mimic = "Mplus"}.}
    \item{\code{em_args}:}{List. Options related to the EM algorithm that
      is used to estimate the model parameters when
      \code{optim_method = "em"} (currently only available for multilevel
      models, with complete or missing data). The default values are
      \code{em_args = list(max_iter =
      10000, fx_tol = 1e-08, dx_tol = 1e-04, zerovar_offset = 1e-04,
      acceleration = "squarem", fused = TRUE)}.
      The \code{max_iter} element sets the maximum number of EM
      iterations. The EM algorithm stops when either the change in the
      loglikelihood is smaller than \code{fx_tol}, or the largest absolute
      change in the parameter values is smaller than \code{dx_tol}.
      The \code{zerovar_offset} element is used as the starting value for
      variances that are fixed to zero, as the EM algorithm cannot handle
      exact zero variances. The \code{acceleration} element controls
      whether the EM iterations are accelerated by the SQUAREM scheme,
      and the \code{fused} element controls whether the loglikelihood is
      computed as a byproduct of the E-step (see the \code{em_h1_args}
      option for details on both). If the \code{nlminb_handoff} element
      is \code{TRUE} (the default), the solution of the EM iterations
      is always refined by a quasi-Newton (nlminb) run, warm-started at
      the EM values, so that the final solution meets the same
      convergence criteria as a solution that is found by nlminb alone
      (the stopping rules of the EM algorithm are absolute criteria, and
      the EM solution may still be slightly off); the refined solution
      is only
      accepted if nlminb converges to an (at least) equally good
      solution; otherwise, the EM solution is retained. If, in addition,
      the \code{early_handoff} element is \code{TRUE} (the default), the
      EM phase stops early (using a loosened tolerance,
      \code{max(fx_tol, 0.001)}), as it only needs to provide a reliable
      warm start for nlminb; this is usually considerably faster, and
      gives the same solution; if nlminb fails from the early start, a
      safety net resumes the EM iterations with the strict \code{fx_tol}
      (and tries the hand-off once more), reproducing the non-early
      behavior. If \code{verbose = TRUE}, only the EM (or SQUAREM) cycles
      are shown; set the \code{verbose} element to \code{TRUE} to also show
      the optimizer output of each (inner) M-step.}
}

Parallelization options (currently only used for bootstrapping):

\describe{
    \item{parallel}{The type of parallel operation to be used (if any).  If
      missing, the default is \code{"no"}.  }
    \item{ncpus}{Integer: number of processes to be used in parallel operation:
      typically one would set this to the number of available CPUs. By
      default this is 2 (following CRAN policy); you may set this to a higher
      value (for example, the number of cores as detected by
      \code{parallel::detectCores()} minus one) if you wish to use more
      processes.}
    \item{cl}{An optional \pkg{parallel} or \pkg{snow} cluster for use if
      \code{parallel = "snow"}. If not supplied, a cluster on the local 
      machine is created for the duration of the \code{lavBootstrap} 
      call.}
    \item{iseed}{An integer to set the seed. Or NULL if no reproducible 
      results are needed. This works for both serial (non-parallel) and 
      parallel settings. Internally, \code{RNGkind()} is set to 
      \code{"L'Ecuyer-CMRG"} if \code{parallel = "multicore"}. If 
      \code{parallel = "snow"} (under windows), 
      \code{parallel::clusterSetRNGStream()} is called which automatically 
      switches to \code{"L'Ecuyer-CMRG"}. When \code{iseed} is not
      NULL, \code{.Random.seed} (if it exists) in the global environment is
      left untouched.}
}

Categorical estimation options:

\describe{
    \item{\code{zero_add}:}{A numeric vector containing two values. These 
      values affect the calculation of polychoric correlations when some 
      frequencies in the bivariate table are zero. The first value only 
      applies for 2x2 tables. The second value for larger tables. This value 
      is added to the zero frequency in the bivariate table. If 
      \code{"default"}, the value is set depending on the \code{"mimic"}
      option. By default, lavaan uses \code{zero_add = c(0.5, 0.0)}.}
    \item{\code{zero_keep_margins}:}{Logical. This argument only affects 
      the computation of polychoric correlations for 2x2 tables with an empty 
      cell, and where a value is added to the empty cell. If \code{TRUE}, the 
      other values of the frequency table are adjusted so that all margins are 
      unaffected. If \code{"default"}, the value is set depending on the
      \code{"mimic"} option. The default is \code{TRUE}.}
    \item{\code{zero_cell_warn}:}{Logical. Only used if some observed 
      endogenous variables are categorical. If \code{TRUE}, give a warning if 
      one or more cells of a bivariate frequency table are empty.}
    \item{\code{allow_empty_cell}:}{Logical. If \code{TRUE}, ignore
      situations where an ordinal variable has fewer categories than
      expected, or where a category is empty in a specific group. This
    argument is currently used by the blavaan package (which
    uses lavaan to set up the model). The argument is not expected to
    salvage a lavaan model that results in errors.}
}

Starting values options:

\describe{
    \item{\code{start}:}{If it is a character string, the options are
      currently \code{"simple"}, \code{"default"} and \code{"mgm"}.
      In the first case, all 
      parameter values are set to zero, except the factor loadings and
      (residual) variances, which are set to 0.7 and 1.0 respectively.
      When \code{start} is \code{"default"}, the factor loadings are
      estimated using the fabin3 estimator (tsls) per factor. The
      residual variances of observed variables are set to half the
      observed variance, and all other (residual) variances are set to 0.05.
      The remaining parameters (regression coefficients, covariances) are
      set to zero.
      When \code{start} is \code{"mgm"}, (non-iterative) starting values
      are computed for (almost) all the parameters of the model, including
      the (co)variances of the latent variables, the regression coefficients,
      the residual covariances, and the latent means. They are based on the
      multiple group method: the loadings of a factor are derived from the
      covariances of its indicators with the (signed) sum score of these
      indicators, after correcting for the residual variances. These starting
      values are usually (much) closer to the solution, and the optimizer
      often needs fewer iterations. They are only available for single-level
      models with continuous data (without \code{conditional_x = TRUE});
      in all other settings, and if the value of the objective function is
      not smaller than for the default starting values, the default starting
      values are used instead (without a warning).
      If \code{start} is a numerical vector, it should contain the starting
      values for all the free parameters (in the same order as the parameter
      table).
      If \code{start} is a fitted object of class \code{\linkS4class{lavaan}},
      the estimated values of the corresponding parameters will be extracted.
      If it is a parameter table, for example the output of the
      \code{parameterEstimates()} function, the values of the \code{est} or
      \code{start} or \code{ustart} column (whichever is found first) will be
      extracted.}
    \item{\code{rstarts}:}{Integer. The number of refits that lavaan should
      try with random starting values. Random starting values are computed
      by drawing random numbers from a uniform distribution. Correlations
      are drawn from the interval [-0.5, +0.5] and then converted to
      covariances. Lower and upper bounds for (residual) variances are
      computed just like the standard bounds in bounded estimation.
      Random starting values are not computed for regression coefficients
      (which are always zero) and factor loadings of higher-order constructs
      (which are always unity). From all the runs that converged, the final
      solution is the one that resulted in the smallest value for the
      discrepancy function. If the model has penalty terms that are not
      differentiable at zero (the \code{penalty} element of the
      \code{estimator} option: \code{"lasso"}, \code{"scad"},
      \code{"mcp"}, \code{"cappedl1"}, ...), the runs are different: the
      penalized quantities are random (every quantity, or set, is held
      at zero with probability one half; otherwise it starts on a random
      side of zero, at a random distance), while the other parameters
      keep their starting values; the final solution is the one with the
      smallest value of the penalized discrepancy function. This is
      useful for the penalties that are not convex (\code{"scad"},
      \code{"mcp"}, \code{"lsp"}, \code{"cappedl1"}), where the solution
      for the default start is often a local minimum. Use
      \code{set.seed()} to obtain the same result again.}
}

Check options:

\describe{
    \item{\code{check_start}:}{Logical. If \code{TRUE},
      the starting values are checked for possibly 
      inconsistent values (for example values implying correlations larger 
      than one). If needed, a warning is given.}
    \item{\code{check_sigma_pd}:}{Character. If \code{"chol"}, a Cholesky
      decomposition is used to check if the model implied covariance matrix
      (Sigma) is positive definite. If \code{"eigen"}, an eigen decomposition 
      is used to check if Sigma is positive definite. The latter was the
      default until 0.6-20. From 0.6-21 onwards, \code{"chol"} became the
      default (as it is much faster).}
    \item{\code{check_gradient}:}{Logical. If \code{TRUE}, and the model
      converged, a warning is given if the optimizer reported a (local)
      solution while not all elements of the (unscaled) gradient (as
      seen by the optimizer) are (near) zero, as they should be (the
      tolerance used is 0.001).}
    \item{\code{check_post}:}{Logical. If \code{TRUE}, and the model
      converged, a check is performed after (post) fitting, to verify if 
      the solution is admissible. This implies that all variances are
      non-negative, and that the model-implied covariance matrix of the
      latent variables (\code{cov_lv}), the covariance matrix of the
      residuals in the structural part of the model (\code{psi}, which also
      contains the residual (co)variances of the observed endogenous
      variables), and the covariance matrix of the residuals of the
      (numeric) observed variables (\code{theta}) are positive
      (semi-)definite. For the latter tests, we tolerate a tiny negative
      eigenvalue that is smaller than .Machine$double.eps^(3/4) (relative to
      the largest eigenvalue), treating it as being zero.}
    \item{\code{check_vcov}:}{Logical. If \code{TRUE}, and the model converged,
      we check if the variance-covariance matrix of the free parameters
      is positive definite. We take into account possible equality and
      active inequality constraints. If needed, a warning is given.}
    \item{\code{check_lv_names}:}{Logical. If \code{TRUE}, and latent variables
      are defined in the model, lavaan will stop with an error message if
      a latent variable name also occurs in the data (implying it is also
      an observed variable).}
}

Verbosity options:

\describe{
    \item{\code{verbose}:}{If \code{TRUE}, show what lavaan is doing. During
      estimation, the function value is printed out 
      during each iteration.}
    \item{\code{warn}:}{If \code{FALSE}, suppress all lavaan-specific 
      warning messages.}
    \item{\code{debug}:}{If \code{TRUE}, debugging information is printed 
      out.}
}

Miscellaneous:

\describe{
    \item{\code{model_type}:}{Set the model type: possible values
      are \code{"cfa"}, \code{"sem"} or \code{"growth"}. This may affect
      how starting values are computed, and may be used to alter the terminology
      used in the summary output, or the layout of path diagrams that are
      based on a fitted lavaan object.}
    \item{\code{mimic}:}{If \code{"Mplus"}, an attempt is made to mimic the
      Mplus program. If \code{"EQS"}, an attempt is made to mimic the EQS
      program. If \code{"default"}, the value is (currently) set to
      \code{"lavaan"}, which is very close to \code{"Mplus"}. See
      \code{\link{mimic}} for the list of options that are affected by each
      setting.}
    \item{\code{representation}:}{If \code{"LISREL"} the classical LISREL 
      matrix representation is used to represent the model (using the all-y 
      variant). No other options are available (for now).}
    \item{\code{implied}:}{Logical. If \code{TRUE}, compute the model-implied
      statistics, and store them in the implied slot.}
    \item{\code{h1}:}{Logical. If \code{TRUE}, compute the unrestricted model
      and store the unrestricted summary statistics (and perhaps a 
      loglikelihood) in the h1 slot.}
    \item{\code{baseline:}}{Logical. If \code{TRUE}, compute a baseline model
      (currently always the independence model, assuming all variables
      are uncorrelated) and store the results in the baseline slot.}
    \item{\code{baseline_conditional_x_free_slopes}:}{Logical. If \code{TRUE},
      and \code{conditional_x = TRUE}, the (default) baseline model will
      allow the slope structure to be unrestricted.}
    \item{\code{baseline_fixed_x_free_cov}:}{Logical. If \code{TRUE} (the
      default), and the model contains exogenous covariates (and
      \code{conditional_x = FALSE}), the covariances among the exogenous
      covariates are retained in the baseline (independence) model: they
      are freely estimated if \code{fixed_x = FALSE}, and fixed to their
      sample values if \code{fixed_x = TRUE} (which yields the same
      baseline chi-square statistic). If \code{FALSE}, these covariances
      are constrained to zero in the baseline model, just like all other
      covariances, which leads to a larger baseline chi-square statistic
      (and hence higher values for incremental fit indices like the CFI).
      The variances of the exogenous covariates are always retained.}
    \item{\code{fit_by_level}:}{Logical. Only used for multilevel models.
      If \code{TRUE}, fit (and store) the partially saturated models that
      are needed to compute level-specific fit measures: for each level,
      an auxiliary model is fitted where the model at that level is
      retained, while the model at the other level is saturated (in
      addition, level-specific baseline models are fitted as well). See
      the \code{level} argument of \code{\link{fitMeasures}}. Set to
      \code{FALSE} to skip these additional model fits.}
    \item{\code{store_vcov}}{Logical. If \code{TRUE}, and \code{se=} is not
      set to \code{"none"}, store the full variance-covariance matrix of
      the model parameters in the vcov slot of the fitted lavaan object.}
    \item{\code{parser}}{Character. If \code{"new"} (the default), the new
      parser is used to parse the model syntax. If \code{"old"}, the original
      (pre 0.6-18) parser is used.}
}

}

\seealso{
\code{\link{lavaan}}, \code{\link{mimic}}, \code{\link{estimator_iv}}, \code{\link{estimator_js}}
}

\examples{
lavOptions()
lavOptions("std_lv")
lavOptions(c("std_lv", "orthogonal"))
# the dotted spelling is accepted too
lavOptions("std.lv")
}
