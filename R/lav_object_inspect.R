# inspect a fitted lavaan object

# backward compatibility -- wrapper around lavInspect
lav_lavaan_inspect <- function(object, what = "free", ...) {
  dotdotdot <- list(...)
  if (length(dotdotdot) > 0L) {
    for (j in seq_along(dotdotdot)) {
      lav_msg_warn(gettextf(
        "Unknown argument %s for %s", sQuote(names(dotdotdot)[j]),
        sQuote("inspect"))
      )
    }
  }
  lav_lavaan_lavinspect(object              = object,
    what                   = what,
    add_labels             = TRUE,
    add_class              = TRUE,
    drop_list_single_group = TRUE)
}

# the `tech' version: no labels, full matrices, ... for further processing
lav_lavaan_lavtech <- function(object,
                           what                   = "free",
                           add_labels             = FALSE,
                           add_class              = FALSE,
                           list_by_group          = FALSE,
                           drop_list_single_group = FALSE,
                           ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)
  lav_lavaan_lavinspect(object, what = what,
    add_labels = add_labels, add_class = add_class,
    list_by_group =  list_by_group,
    drop_list_single_group =  drop_list_single_group)
}

# the `user' version: with defaults for display only
lav_lavaan_lavinspect <- function(object,
                              what                   = "free",
                              add_labels             = TRUE,
                              add_class              = TRUE,
                              list_by_group          = TRUE,
                              drop_list_single_group = TRUE,
                              ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)
  # object must inherit from class lavaan
  stopifnot(inherits(object, "lavaan"))

  # check object
  object <- lav_object_check_version(object)

  # store partable with pta in object to use cache in called functions
  object@ParTable <- lav_pt_set_cache(object@ParTable, object@pta)

  # only a single argument
  if (length(what) > 1) {
    lav_msg_stop(gettextf("argument %s cannot have more than one element",
                          "what"))
  }

  # be case insensitive; dots and underscores are interchangeable
  # ("cov_lv" == "cov.lv"); the internal matching uses the dotted spelling
  what <- lav_keyword_canonical(what)

  # casewise model classes: refuse what is derived from the (single) moment
  # structure or the summary-statistics likelihood
  if (lav_model_dv_flag(object@Model)) {
    if (what %in% c("loglik.casewise", "lik.casewise") &&
        !is.null(object@external$backend$loglik_casewise)) {
      # supplied by the external backend
      ll_case <- object@external$backend$loglik_casewise
      return(if (what == "loglik.casewise") ll_case else exp(ll_case))
    }
    if (what %in% lav_inspect_casewise_refused(rv = FALSE)) {
      lav_object_casewise_check(object, gettextf("lavInspect(what = %s)",
                                                 dQuote(what, q = FALSE)))
    }
  } else if (lav_model_rs_flag(object@Model)) {
    if (what %in% lav_inspect_casewise_refused(rv = TRUE)) {
      lav_object_casewise_check(object, gettextf("lavInspect(what = %s)",
                                                 dQuote(what, q = FALSE)))
    }
  }

  #### model matrices, with different contents ####
  if (what == "free") {
    lav_inspect_modelmatrices(object, what = "free",
      type = "free", add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "impute" ||
    what == "imputed") { # just to ease the transition for semTools!
    object@imputed
  } else if (what == "partable" || what == "user") {
    lav_inspect_modelmatrices(object, what = "free",
      type = "partable", add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "se" ||
    what == "std.err" ||
    what == "standard.errors") {
    lav_inspect_modelmatrices(object, what = "se",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "se.std" ||
    what == "std.se") {
    lav_inspect_modelmatrices(object, what = "std.se",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "start" || what == "starting.values") {
    lav_inspect_modelmatrices(object, what = "start",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "est"  || what == "estimates" ||
    what == "x") {
    lav_inspect_modelmatrices(object, what = "est",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "est.unrotated") {
    lav_inspect_modelmatrices(object, what = "est.unrotated",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "mm.lambda" || what == "lambda") {
    lav_inspect_mm(object, mm_name = "lambda",
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "mm.delta") {
    lav_inspect_mm(object, mm_name = "delta",
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "dx.free") {
    lav_inspect_modelmatrices(object, what = "dx.free",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "dx.all") {
    lav_inspect_modelmatrices(object, what = "dx.all",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "std" || what == "std.all" ||
    what == "est.std" || what == "std.est" ||
    what == "standardized") {
    lav_inspect_modelmatrices(object, what = "std.all",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "std.lv") {
    lav_inspect_modelmatrices(object, what = "std.lv",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "std.nox") {
    lav_inspect_modelmatrices(object, what = "std.nox",
      add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)


    #### parameter table ####
  } else if (what == "list") {
    parTable(object)
  } else if (what %in% c("list.unmoderated", "partable.unmoderated")) {
    lav_pt_dv_unmoderated(parTable(object))

    #### bootstrap coef ####
  } else if (what %in% c("boot", "bootstrap", "boot.coef", "coef.boot")) {
    lav_inspect_boot(object, add_labels = add_labels,
      add_class = add_class)

    #### Monte Carlo coef draws ####
  } else if (what %in% c("monte.carlo", "mc", "mc.coef", "coef.mc")) {
    lav_inspect_mc(object, add_labels = add_labels,
      add_class = add_class)

    #### fit indices ####
  } else if (what == "fit" ||
    what == "fitmeasures" ||
    what == "fit.measures" ||
    what == "fit.indices") {
    fitMeasures(object)

    #### baseline model ####
  } else if (what == "baseline.partable") {
    out <- as.data.frame(object@baseline$partable, stringsAsFactors = FALSE)
    if (add_class) {
      class(out) <- c("lavaan.data.frame", "data.frame")
    }
    out
  } else if (what == "baseline.test") {
    object@baseline$test

    #### modification indices ####
  } else if (what == "mi" ||
    what == "modindices" ||
    what == "modification.indices") {
    modificationIndices(object)


    #### sample statistics #####
  } else if (what == "obs" ||
    what == "observed" ||
    what == "sampstat" ||
    what == "sampstats" ||
    what == "samplestats" ||
    what == "samp" ||
    what == "sample" ||
    what == "samplestatistics") {
    # new in 0.6-3: always use h1 = TRUE!!!
    lav_inspect_sampstat(object, h1 = TRUE, std = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "obs.std" ||
    what == "observed.std" ||
    what == "sampstat.std" ||
    what == "sampstats.std" ||
    what == "samplestats.std" ||
    what == "samp.std" ||
    what == "sample.std" ||
    what == "samplestatistics.std") {
    lav_inspect_sampstat(object, h1 = TRUE, std = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "sampstat.mean") {
    lav_inspect_sampstat_mean(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "h1" || what == "missing.h1" || what == "sampstat.h1") {
    lav_inspect_sampstat(object, h1 = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    #### wls.est - wls.obs - wls.v ####
  } else if (what == "wls.est") {
    lav_inspect_wls_est(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "wls.obs") {
    lav_inspect_wls_obs(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "wls.v") {
    lav_inspect_wls_v(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "wls.vd") {
    lav_inspect_wls_vd(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    #### sample variances, inverse covariance, log-determinant ####
  } else if (what == "var" || what == "sampstat.var") {
    lav_inspect_sampstat_var(object, res = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "res.var" || what == "sampstat.res.var") {
    lav_inspect_sampstat_var(object, res = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "icov" || what == "sampstat.icov") {
    lav_inspect_sampstat_icov(object, res = FALSE, icov = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "res.icov" || what == "sampstat.res.icov") {
    lav_inspect_sampstat_icov(object, res = TRUE, icov = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cov.log.det" || what == "sampstat.cov.log.det") {
    lav_inspect_sampstat_icov(object, res = FALSE, icov = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "res.cov.log.det" ||
             what == "sampstat.res.cov.log.det") {
    lav_inspect_sampstat_icov(object, res = TRUE, icov = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "res.th.nox" || what == "th.nox") {
    lav_inspect_sampstat_th_nox(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    #### group weights, loglikelihoods ####
  } else if (what == "group.w" || what == "group.weights") {
    lav_inspect_group_w(object,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "logl" || what == "loglik" || what == "logl.group") {
    lav_inspect_logl_group(object, h1 = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "h1.logl" || what == "h1.loglik" ||
             what == "logl.h1" || what == "h1.logl.group") {
    lav_inspect_logl_group(object, h1 = TRUE,
      add_labels = add_labels, add_class = add_class)



    #### data + missingness ####
  } else if (what == "data") {
    lav_inspect_data(object, add_labels = add_labels,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "data.type") {
    object@Data@data.type
  } else if (what == "case.idx") {
    lav_inspect_case_idx(object,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "ngroups") {
    object@Data@ngroups
  } else if (what == "group") {
    object@Data@group
  } else if (what == "cluster") {
    object@Data@cluster
  } else if (what == "nlevels") {
    object@Data@nlevels
  } else if (what == "nclusters") {
    lav_inspect_cl_info(object, level = 2L,
      what = "nclusters",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "ncluster.size") {
    lav_inspect_cl_info(object, level = 2L,
      what = "ncluster.size",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cluster.size") {
    lav_inspect_cl_info(object, level = 2L,
      what = "cluster.size",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cluster.id") {
    lav_inspect_cl_info(object, level = 2L,
      what = "cluster.id",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cluster.idx") {
    lav_inspect_cl_info(object, level = 2L,
      what = "cluster.idx",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cluster.label") {
    lav_inspect_cl_info(object, level = 2L,
      what = "cluster.label",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cluster.sizes") {
    lav_inspect_cl_info(object, level = 2L,
      what = "cluster.sizes",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "average.cluster.size") {
    lav_inspect_cl_info(object, level = 2L,
      what = "average.cluster.size",
      drop_list_single_group = drop_list_single_group)
  } else if (what == "ordered") {
    object@Data@ordered
  } else if (what == "group.label") {
    object@Data@group.label
  } else if (what == "level.label") {
    object@Data@level.label
  } else if (what == "nobs") {
    # use @SampleStats@nobs (not @Data@nobs): if sampling weights are
    # used, the effective sample size is sum(wt), and this is what the
    # nobs() generic and all fit computations rely on (see also "ntotal")
    unlist(object@SampleStats@nobs)
  } else if (what == "norig") {
    unlist(object@Data@norig)
  } else if (what == "ntotal") {
    # effective total sample size; equals sum(wt) when sampling weights
    # are used (consistent with the nobs() method)
    object@SampleStats@ntotal
  } else if (what == "coverage") {
    lav_inspect_mi_coverage(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("patterns", "pattern")) {
    lav_inspect_mi_patterns(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("patterns.freq", "pattern.freq")) {
    lav_inspect_mi_patterns_freq(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("patterns.case.idx", "pattern.case.idx")) {
    lav_inspect_mi_patterns_case_idx(object,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("patterns.stats", "pattern.stats",
                         "missing.stats")) {
    lav_inspect_mi_patterns_stats(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("response.patterns", "resp.patterns",
                         "response.pattern", "resp.pattern")) {
    lav_inspect_resp_patterns(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("sampling.weights.name", "weights.name")) {
    # the name of the sampling weights variable (character(0) if none)
    as.character(object@Data@sampling.weights)
  } else if (what %in% c("sampling.weights", "weights")) {
    lav_inspect_sampling_weights(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "empty.idx") {
    lav_inspect_empty_idx(object,
      drop_list_single_group = drop_list_single_group)


    #### rsquare ####
  } else if (what == "rsquare" || what == "r-square" || what == "r2") {
    lav_inspect_rsquare(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)


    #### model-implied sample statistics ####
  } else if (what == "implied" || what == "fitted" ||
    what == "expected" || what == "exp") {
    lav_inspect_implied(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "resid" || what == "res" || what == "residual" ||
    what == "residuals") {
    lav_inspect_residuals(object, h1 = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cov.lv" || what == "veta") {
    lav_inspect_cov_lv(object,
      correlation_metric = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cor.lv") {
    lav_inspect_cov_lv(object,
      correlation_metric = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "mean.lv" || what == "eeta") {
    lav_inspect_mean_lv(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cov.all") {
    lav_inspect_cov_all(object,
      correlation_metric = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cor.all") {
    lav_inspect_cov_all(object,
      correlation_metric = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cov.ov" || what == "sigma" || what == "sigma.hat") {
    lav_inspect_cov_ov(object,
      correlation_metric = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "cor.ov") {
    lav_inspect_cov_ov(object,
      correlation_metric = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "mean.ov" || what == "mu" || what == "mu.hat") {
    lav_inspect_mean_ov(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "th" || what == "thresholds") {
    lav_inspect_th(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "th.idx") {
    lav_inspect_th_idx(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "vy") {
    lav_inspect_vy(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("fs.reliability", "fs.rel", "fs.reliabilities")) {
    lav_inspect_fs_determinacy(object, squared = TRUE,
      fs_method = "regression",
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("fs.determinacy", "fs.det", "fs.determin",
                         "fs.determinacies")) {
    lav_inspect_fs_determinacy(object, squared = FALSE,
      fs_method = "regression",
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("fs.reliability.bartlett", "fs.rel.bartlett",
                         "fs.reliabilities.bartlett")) {
    lav_inspect_fs_determinacy(object, squared = TRUE,
      fs_method = "Bartlett",
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("fs.determinacy.bartlett", "fs.det.bartlett",
                         "fs.determin.bartlett",
                         "fs.determinacies.bartlett")) {
    lav_inspect_fs_determinacy(object, squared = FALSE,
      fs_method = "Bartlett",
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)



    #### specific model matrices? ####
  } else if (what == "mm.theta" || what == "theta" || what == "theta.cov") {
    lav_inspect_theta(object,  correlation_metric = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "theta.cor") {
    lav_inspect_theta(object,  correlation_metric = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    #### (squared) Mahalanobis distances ####
  } else if (what == "mdist2.fs") {
    lav_inspect_mdist2(object, type = "lv", squared = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "mdist2.resid") {
    lav_inspect_mdist2(object, type = "resid", squared = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "mdist.fs") {
    lav_inspect_mdist2(object, type = "lv", squared = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "mdist.resid") {
    lav_inspect_mdist2(object, type = "resid", squared = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    #### convergence, meanstructure, categorical ####
  } else if (what == "converged") {
    object@optim$converged
  } else if (what == "iterations" ||
    what == "iter" ||
    what == "niter") {
    object@optim$iterations
  } else if (what == "meanstructure") {
    object@Model@meanstructure
  } else if (what == "categorical") {
    object@Model@categorical
  } else if (what == "fixed.x") {
    object@Model@fixed.x
  } else if (what == "conditional.x") {
    object@Model@conditional.x
  } else if (what == "eq.constraints") {
    # are there any equality constraints among the free parameters?
    # (either the general ones, or the simple ones if ceq.simple = TRUE)
    isTRUE(object@Model@eq.constraints) ||
      isTRUE(object@Model@ceq.simple.only)
  } else if (what == "parameterization") {
    object@Model@parameterization
  } else if (what == "npar") {
    lav_inspect_npar(object, ceq = FALSE) # ignore equality constraints
  } else if (what == "coef") {
    # this breaks simsem and semTools -- 0.6-1
    # lav_inspect_coef(object, type = "free",
    #                        add_labels = add_labels, add_class = add_class)
    lav_inspect_modelmatrices(object, what = "est",
      type = "free", add_labels = add_labels, add_class = add_class,
      list_by_group =  list_by_group,
      drop_list_single_group = drop_list_single_group)


    #### rotation (efa blocks) ####
  } else if (what == "rotation" || what == "rotation.info") {
    lav_inspect_rotation(object, what = "rotation",
      add_labels = add_labels,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "rotation.matrix" || what == "rot") {
    lav_inspect_rotation(object, what = "rotation.matrix",
      add_labels = add_labels,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "lv.order" || what == "rotation.order") {
    lav_inspect_rotation(object, what = "lv.order",
      add_labels = add_labels,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "rotation.criterion" || what == "rotation.value") {
    lav_inspect_rotation(object, what = "rotation.criterion",
      add_labels = add_labels,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "rotation.converged") {
    lav_inspect_rotation(object, what = "rotation.converged",
      add_labels = add_labels,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "rotation.starts" || what == "rotation.rstarts" ||
    what == "rotation.random.starts") {
    lav_inspect_rotation(object, what = "rotation.starts",
      add_labels = add_labels,
      drop_list_single_group = drop_list_single_group)


    #### constraints ####
  } else if (what == "constraints" || what == "con") {
    lav_inspect_con(object,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "constraints.jacobian" || what == "con.jac") {
    lav_inspect_con_jac(object,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "constraints.nullspace" || what == "constraints.k" ||
    what == "eq.constraints.k" || what == "con.k") {
    lav_inspect_con_nullspace(object,
      add_labels = add_labels, add_class = add_class)


    #### NACOV samplestats ####
  } else if (what == "gamma.stored" || what == "nacov.stored") {
    # is Gamma stored in the object (no computation needed)?
    nacov <- object@SampleStats@NACOV
    length(nacov) > 0L && !is.null(nacov[[1]]) && length(nacov[[1]]) > 0L
  } else if (what == "gamma.user" || what == "nacov.user") {
    # was Gamma provided by the user (the NACOV argument, or lavMoments)?
    isTRUE(object@SampleStats@NACOV.user)
  } else if (what == "gamma" || what == "sampstat.nacov") {
    lav_inspect_sampstat_gamma(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)


    #### gradient, Hessian, information, first.order, vcov ####
  } else if (what == "gradient") {
    lav_inspect_grad(object,
      add_labels = add_labels, add_class = add_class, logl = FALSE)
  } else if (what == "gradient.logl") {
    lav_inspect_grad(object,
      add_labels = add_labels, add_class = add_class, logl = TRUE)
  } else if (what == "optim.gradient") {
    lav_inspect_grad(object,
      add_labels = add_labels, add_class = add_class, optim = TRUE)
  } else if (what == "hessian") {
    lav_inspect_hessian(object,
      add_labels = add_labels, add_class = add_class)

  } else if (what == "information") {
    lav_inspect_info(object, information = "default",
      augmented = FALSE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "information.expected") {
    lav_inspect_info(object, information = "expected",
      augmented = FALSE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "information.observed") {
    lav_inspect_info(object, information = "observed",
      augmented = FALSE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "information.first.order" ||
    what == "information.firstorder"  ||
    what == "first.order") {
    lav_inspect_info(object, information = "first.order",
      augmented = FALSE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)

  } else if (what == "augmented.information") {
    lav_inspect_info(object, information = "default",
      augmented = TRUE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "augmented.information.expected") {
    lav_inspect_info(object, information = "expected",
      augmented = TRUE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "augmented.information.observed") {
    lav_inspect_info(object, information = "observed",
      augmented = TRUE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "augmented.information.first.order" ||
    what == "augmented.first.order") {
    lav_inspect_info(object, information = "first.order",
      augmented = TRUE, inverted = FALSE,
      add_labels = add_labels, add_class = add_class)

  } else if (what == "inverted.information") {
    lav_inspect_info(object, information = "default",
      augmented = TRUE, inverted = TRUE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "inverted.information.expected") {
    lav_inspect_info(object, information = "expected",
      augmented = TRUE, inverted = TRUE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "inverted.information.observed") {
    lav_inspect_info(object, information = "observed",
      augmented = TRUE, inverted = TRUE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "inverted.information.first.order" ||
    what == "inverted.first.order") {
    lav_inspect_info(object, information = "first.order",
      augmented = TRUE, inverted = TRUE,
      add_labels = add_labels, add_class = add_class)

  } else if (grepl(paste0("^h1\\.information(\\.expected|\\.observed|",
    "\\.first\\.order)?\\.(un)?structured$"), what)) {
    # explicit type of h1 information, whatever the options of the fit
    h1_type <- sub("^.*\\.", "", what)
    info_type <- sub("\\.(un)?structured$", "", what)
    info_type <- sub("^h1\\.information\\.?", "", info_type)
    if (!nzchar(info_type)) {
      info_type <- "default"
    }
    lav_inspect_h1_info(object, information = info_type,
      h1_information = h1_type, inverted = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "h1.information") {
    lav_inspect_h1_info(object, information = "default",
      h1_information = "default", inverted = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "h1.information.expected") {
    lav_inspect_h1_info(object, information = "expected",
      h1_information = "default", inverted = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "h1.information.observed") {
    lav_inspect_h1_info(object, information = "observed",
      h1_information = "default", inverted = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "h1.information.first.order" ||
    what == "h1.information.firstorder"  ||
    what == "h1.first.order") {
    lav_inspect_h1_info(object,
      information = "first.order", h1_information = "default",
      inverted = FALSE, add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

  } else if (what == "vcov") {
    lav_inspect_vcov(object,
      standardized = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.std.all" || what == "vcov.standardized" ||
    what == "vcov.std") {
    lav_inspect_vcov(object,
      standardized = TRUE, type = "std.all",
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.std.lv") {
    lav_inspect_vcov(object,
      standardized = TRUE, type = "std.lv",
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.std.nox") {
    lav_inspect_vcov(object,
      standardized = TRUE, type = "std.nox",
      add_labels = add_labels, add_class = add_class)

  } else if (what == "vcov.def") {
    lav_inspect_vcov_def(object, joint = FALSE,
      standardized = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.def.std.all" || what == "vcov.def.standardized" ||
    what == "vcov.def.std") {
    lav_inspect_vcov_def(object, joint = FALSE,
      standardized = TRUE, type = "std.all",
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.def.std.lv") {
    lav_inspect_vcov_def(object, joint = FALSE,
      standardized = TRUE, type = "std.lv",
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.def.std.nox") {
    lav_inspect_vcov_def(object, joint = FALSE,
      standardized = TRUE, type = "std.nox",
      add_labels = add_labels, add_class = add_class)

  } else if (what == "vcov.def.joint") {
    lav_inspect_vcov_def(object, joint = TRUE,
      standardized = FALSE,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.def.joint.std.all" ||
    what == "vcov.def.joint.standardized" ||
    what == "vcov.def.joint.std") {
    lav_inspect_vcov_def(object, joint = TRUE,
      standardized = TRUE, type = "std.all",
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.def.joint.std.lv") {
    lav_inspect_vcov_def(object, joint = TRUE,
      standardized = TRUE, type = "std.lv",
      add_labels = add_labels, add_class = add_class)
  } else if (what == "vcov.def.joint.std.nox") {
    lav_inspect_vcov_def(object, joint = TRUE,
      standardized = TRUE, type = "std.nox",
      add_labels = add_labels, add_class = add_class)

  } else if (what == "ugamma" || what == "ug" || what == "u.gamma") {
    lav_inspect_ugamma(object,
      add_labels = add_labels, add_class = add_class)
  } else if (what == "ufromugamma" || what == "u") {
    lav_inspect_u_from_ugamma(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    ### jacobians ####
  } else if (what == "delta") {
    lav_inspect_delta(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "delta.rownames") {
    lav_inspect_delta_rownames(object,
      drop_list_single_group = drop_list_single_group)

    ### casewise loglikelihoods ###
  } else if (what == "loglik.casewise") {
    lav_inspect_loglik_casewise(object, log_1 = TRUE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "lik.casewise") {
    lav_inspect_loglik_casewise(object, log_1 = FALSE,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    # multilevel #
  } else if (what == "icc") {
    lav_inspect_icc(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what == "ranef") {
    lav_inspect_ranef(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("sampstat.2l", "sampstat.twolevel",
                         "sampstat.cluster")) {
    lav_inspect_sampstat_2l(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    # instrumental variables
  } else if (what %in% c("iv", "ivs", "miiv", "miivs", "instr", "instruments")) {
    lav_inspect_iv(object,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("eqs")) {
    lav_inspect_eqs(object,
      drop_list_single_group = drop_list_single_group)
  } else if (what %in% c("sargan", "hansen")) {
    lav_inspect_sargan(object,
      drop_list_single_group = drop_list_single_group)

    # sam: the stored step-2 structural fit (local sam.method only)
  } else if (what %in% c("sam.struc.fit.object", "sam.struc")) {
    if (is.null(object@internal$sam.method)) {
      lav_msg_stop(gettext("this model was not fitted with sam()."))
    }
    fit_pa <- lav_sam_struc_object(object)
    if (is.null(fit_pa)) {
      lav_msg_stop(gettext(
        "no stored structural fit found: either sam_method = \"global\" was
         used, or this sam object was created by an older version of lavaan."))
    }
    fit_pa

    # sam: predicted small-sample attenuation of the latent correlations
    # (local sam.method, blockwise step 1; see lav_sam_attenuation())
  } else if (what %in% c("sam.attenuation", "sam.atten")) {
    if (is.null(object@internal$sam.method)) {
      lav_msg_stop(gettext("this model was not fitted with sam()."))
    }
    out <- object@internal$sam_attenuation
    if (is.null(out)) {
      lav_msg_stop(gettext(
        "no predicted attenuation available: it requires sam_method =
         \"local\" with the ML mapping, single-level continuous complete
         data, and at least two factors measured by congeneric blocks of
         three or more indicators (one factor per measurement block)."))
    }
    if (length(out) == 1L && drop_list_single_group) {
      out <- out[[1]]
    }
    out

    # post-checking
  } else if (what == "post.check" || what == "post") {
    lav_object_post_check(object)

    # options
  } else if (what == "options" || what == "lavoptions") {
    object@Options

    # version
  } else if (what == "version") {
    object@version

    # call
  } else if (what == "call") {
    as.list(object@call)

    # timing
  } else if (what == "timing") {
    object@timing

    # optim
  } else if (what == "optim") {
    object@optim
  } else if (what %in% c("rstarts", "random.starts", "x.rstarts")) {
    lav_inspect_rstarts(object,
      add_labels = add_labels, add_class = add_class)

    # test
  } else if (what == "test") {
    object@test

    # zero cell tables
  } else if (what == "zero.cell.tables") {
    lav_inspect_zero_cell_tables(object,
      add_labels = add_labels, add_class = add_class,
      drop_list_single_group = drop_list_single_group)

    #### not found ####
  } else {
    lav_msg_stop(gettextf(
      "%1$s argument unknown: %2$s",
      "what", lav_msg_view(what)
    ))
  }

}


# helper functions (mostly to deal with older 'object' that may have
# been saved somewhere)
lav_inspect_est <- function(object, unrotated = FALSE) {

  if (inherits(object, "lavaan")) {
    # from 0.5-19, they are in the partable
    if (!is.null(object@ParTable$est)) {
      if (unrotated) {
        return_value <- object@ParTable$est.unrotated
      } else {
        return_value <- object@ParTable$est
                  # if this changes, tag @TDJorgensen in commit message
      }
    } else {
      partable <- parTable(object)
      return_value <- rep(as.numeric(NA), length(partable$lhs))
    }
  } else {
    # try generic coef()
    return_value <- coef(object, type = "user")
    if (is.matrix(return_value)) {
      # lavaanList?
      return_value <- rowMeans(return_value)
    }
  }

  return_value
}

lav_inspect_se <- function(object) {
  # from 0.5-19, they are in the partable
  if (!is.null(object@ParTable$se)) {
    return_value <- object@ParTable$se
  } else {
    partable <- parTable(object)
    return_value <- rep(as.numeric(NA), length(partable$lhs))
  }

  return_value
}

lav_inspect_std_se <- function(object) {

  if (!is.null(object@ParTable$se.std)) {
    return_value <- object@ParTable$se.std
  } else {
    tmp_std <- standardizedSolution(object)
    return_value <- tmp_std$se
  }

  return_value
}

lav_inspect_start <- function(object) {
  # from 0.5-19, they are in the partable
  if (!is.null(object@ParTable$start)) {
    return_value <- object@ParTable$start
  } else {
    # in < 0.5-19, we should look in @Fit@start
    return_value <- object@Fit@start
  }

  return_value
}

lav_inspect_mc <- function(object, add_labels = FALSE,
                                  add_class = FALSE) {
  # retrieve the Monte Carlo coefficient draws used for defined parameter
  # confidence intervals (Preacher & Selig 2012). Returns NULL if MC was
  # not requested.
  mc_coef <- NULL
  int <- try(slot(object, "internal"), silent = TRUE)
  if (!inherits(int, "try-error") && !is.null(int$monte.carlo)) {
    mc_coef <- int$monte.carlo$coef
  }
  if (is.null(mc_coef)) {
    return(NULL)
  }
  if (add_labels) {
    colnames(mc_coef) <- names(coef(object))
  }
  if (add_class) {
    class(mc_coef) <- c("lavaan.matrix", "matrix")
  }
  mc_coef
}

lav_inspect_boot <- function(object, add_labels = FALSE,
                                    add_class = FALSE) {

  if (object@Options$se   != "bootstrap" &&
    !any(c("bootstrap", "bollen.stine") %in% object@Options$test)) {
    lav_msg_stop(gettext("bootstrap was not used."))
  }

  # from 0.5-19. they are in a separate slot
  tmp <- try(slot(object, "boot"), silent = TRUE)
  if (inherits(tmp, "try-error")) {
    # older version of object?
    est <- lav_inspect_est(object)
    tmp_boot <- attr(est, "tmp.boot.COEF")
  } else {
    # 0.5-19 way
    tmp_boot <- object@boot$coef
  }

  # add coef names
  if (add_labels) {
    colnames(tmp_boot) <- names(coef(object))
  }

  # add class
  if (add_class) {
    class(tmp_boot) <- c("lavaan.matrix", "matrix")
  }

  tmp_boot
}


lav_inspect_modelmatrices <- function(object, what = "free",
    type = "free", add_labels = FALSE, add_class = FALSE,
    list_by_group = FALSE,
    drop_list_single_group = FALSE) {

  glist <- object@Model@GLIST

  current_verbose <- lav_verbose()
  if (what == "dx.free") {
    if (lav_verbose(FALSE)) on.exit(lav_verbose(current_verbose), TRUE)
    tmp_dx <- lav_model_grad(
      lavmodel       = object@Model,
      glist          = NULL,
      lavsamplestats = object@SampleStats,
      lavdata        = object@Data,
      lavcache       = object@Cache,
      type           = "free",
      group_weight   = TRUE,
      ceq_simple     = TRUE,
      delta          = NULL)
  } else if (what == "dx.all") {
    # the gradient for ALL model matrix elements (type = "allofthem")
    # has not been implemented for these model classes
    if (object@Model@multilevel || object@Model@categorical ||
        object@Model@conditional.x) {
      lav_msg_stop(gettext("dx.all is not available for multilevel,
        categorical or conditional_x models"))
    }
    if (lav_verbose(FALSE)) on.exit(lav_verbose(current_verbose), TRUE)
    glist <- lav_model_grad(
      lavmodel   = object@Model,
      glist          = NULL,
      lavsamplestats = object@SampleStats,
      lavdata        = object@Data,
      lavcache       = object@Cache,
      type           = "allofthem",
      group_weight   = TRUE,
      ceq_simple     = FALSE,
      delta          = NULL)
    names(glist) <- names(object@Model@GLIST)
  } else if (what == "std.all") {
    tmp_std <- lav_standardize_all(object)
  } else if (what == "std.lv") {
    tmp_std <- lav_standardize_lv(object)
  } else if (what == "std.nox") {
    tmp_std <- lav_standardize_all_nox(object)
  } else if (what == "se") {
    tmp_se <- lav_inspect_se(object)
  } else if (what == "std.se") {
    tmp_se <- lav_inspect_std_se(object)
  } else if (what == "start") {
    tmp_start <- lav_inspect_start(object)
  } else if (what == "est") {
    tmp_est <- lav_inspect_est(object)
  } else if (what == "est.unrotated") {
    # only an unrotated solution exists if the model contains EFA blocks
    # and a rotation (other than "none") was actually applied
    if (object@Model@nefa == 0L ||
      is.null(object@Options$rotation) ||
      object@Options$rotation == "none") {
      tmp_est <- lav_inspect_est(object, unrotated = FALSE)
    } else {
      tmp_est <- lav_inspect_est(object, unrotated = TRUE)
    }
  }

  for (mm in seq_along(glist)) {

    if (add_labels) {
      dimnames(glist[[mm]]) <- object@Model@dimNames[[mm]]
    }

    if (what == "free") {
      # fill in free parameter counts
      if (type == "free") {
        m_el_idx <- object@Model@m.free.idx[[mm]]
        x_el_idx <- object@Model@x.free.idx[[mm]]
        # } else if(type == "unco") {
        #    m.el.idx <- object@Model@m.unco.idx[[mm]]
        #    x.el.idx <- object@Model@x.unco.idx[[mm]]
      } else if (type == "partable") {
        m_el_idx <- object@Model@m.user.idx[[mm]]
        x_el_idx <- object@Model@x.user.idx[[mm]]
      } else {
        lav_msg_stop(gettextf(
          "%1$s argument unknown: %2$s",
          "type", lav_msg_view(type)
        ))
      }
      # erase everything
      glist[[mm]][, ] <- 0.0
      glist[[mm]][m_el_idx] <- x_el_idx
    } else if (what == "se" || what == "std.se") {
      # fill in standard errors
      m_user_idx <- object@Model@m.user.idx[[mm]]
      x_user_idx <- object@Model@x.user.idx[[mm]]
      # erase everything
      glist[[mm]][, ] <- 0.0
      glist[[mm]][m_user_idx] <- tmp_se[x_user_idx]
    } else if (what == "start") {
      # fill in starting values
      m_user_idx <- object@Model@m.user.idx[[mm]]
      x_user_idx <- object@Model@x.user.idx[[mm]]
      glist[[mm]][m_user_idx] <- tmp_start[x_user_idx]
    } else if (what %in% c("est", "est.unrotated")) {
      # fill in estimated parameter values
      m_user_idx <- object@Model@m.user.idx[[mm]]
      x_user_idx <- object@Model@x.user.idx[[mm]]
      glist[[mm]][m_user_idx] <- tmp_est[x_user_idx]
    } else if (what == "dx.free") {
      # fill in derivatives free parameters
      m_el_idx <- object@Model@m.free.idx[[mm]]
      x_el_idx <- object@Model@x.free.idx[[mm]]
      # erase everything
      glist[[mm]][, ] <- 0.0
      glist[[mm]][m_el_idx] <- tmp_dx[x_el_idx]
    } else if (what %in% c("std.all", "std.lv", "std.nox")) {
      m_user_idx <- object@Model@m.user.idx[[mm]]
      x_user_idx <- object@Model@x.user.idx[[mm]]
      glist[[mm]][m_user_idx] <- tmp_std[x_user_idx]
    }

    # class
    if (add_class) {
      if (object@Model@isSymmetric[mm]) {
        class(glist[[mm]]) <- c("lavaan.matrix.symmetric", "matrix")
      } else {
        class(glist[[mm]]) <- c("lavaan.matrix", "matrix")
      }
    }
  }

  # try to reflect `equality constraints'
  con_flag <- FALSE
  if (what == "free" && object@Model@eq.constraints) {
    # extract constraints from parameter table
    partable <- parTable(object)
    tmp_con <-  partable[partable$op %in% c("==", "<", ">"),
                         c("lhs", "op", "rhs")]
    rownames(tmp_con) <- NULL

    # replace 'labels' by parameter numbers
    tmp_id <- lav_pt_con_label_id(partable)
    tmp_label <- names(tmp_id)
    for (con in seq_len(nrow(tmp_con))) {
      # lhs
      lhs_labels <- all.vars(as.formula(paste("~", tmp_con[con, "lhs"])))

      if (length(lhs_labels) > 0L) {
        # par id
        lhs_freeid <- tmp_id[match(lhs_labels, tmp_label)]

        # substitute
        tmp <- tmp_con[con, "lhs"]
        for (pat in seq_along(lhs_labels)) {
          tmp <- sub(lhs_labels[pat], lhs_freeid[pat], tmp)
        }
        tmp_con[con, "lhs"] <- tmp
      }

      # rhs
      rhs_labels <- all.vars(as.formula(paste("~", tmp_con[con, "rhs"])))

      if (length(rhs_labels) > 0L) {
        # par id
        rhs_freeid <- tmp_id[match(rhs_labels, tmp_label)]
        # substitute
        tmp <- tmp_con[con, "rhs"]
        for (pat in seq_along(rhs_labels)) {
          tmp <- sub(rhs_labels[pat], rhs_freeid[pat], tmp)
        }
        tmp_con[con, "rhs"] <- tmp
      }
    } # con

    # add this info at the top
    # glist <- c(constraints = list(tmp.con), glist)
    # no, not a good idea, it does not work with list_by_group

    # add it as a 'header' attribute?
    attr(tmp_con, "header") <- "Note: model contains equality constraints:"
    con_flag <- TRUE
  }

  # should we group them per block?
  if (list_by_group) {
    lavmodel       <- object@Model
    nmat           <- lavmodel@nmat

    return_value <- vector("list", length = lavmodel@nblocks)
    for (b in seq_len(lavmodel@nblocks)) {
      # which mm belong to this block?
      mm_in_group <- 1:nmat[b] + cumsum(c(0, nmat))[b]

      return_value[[b]] <- glist[mm_in_group]
    }

    if (lavmodel@nblocks == 1L && drop_list_single_group) {
      return_value <- return_value[[1]]
    } else if (lavmodel@nblocks > 1L) {
      names(return_value) <- object@Data@block.label
    }
  } else {
    return_value <- glist
  }

  # header
  if (con_flag) {
    attr(return_value, "header") <- tmp_con
  }

  # lavaan.list
  if (add_class) {
    class(return_value) <- c("lavaan.list", "list")
  }

  return_value
}




# - fixme, should we export this function?
# - since 0.5-21, conditional.x = TRUE returns residual sample statistics
#    for ML, we have both joint and residual cov/var/...; but for
#    categorical = TRUE, we only have residual cov/var...; so, we
#    only return residual in both cases, whenever residual
# - since 0.6-3, we always extract the values from the @h1 slot (if present)
#   if meanstructure = FALSE, do NOT include $mean elements any longer
lav_inspect_sampstat <- function(object, h1 = TRUE,
    std = FALSE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  nblocks <- object@Model@nblocks
  ov_names <- lav_object_ov_names_layout(object)
  ov_names_res <- object@pta$vnames$ov.nox
  ov_names_x   <- object@pta$vnames$ov.x

  # slots
  lavsamplestats <- object@SampleStats
  lavmodel <- object@Model

  # if nlevels, override h1 to be TRUE, and set conditional.x = FALSE
  # (except for categorical data, where the h1 statistics are conditional)
  if (object@Data@nlevels > 1L) {
    h1 <- TRUE
    conditional_x <- lavmodel@conditional.x && lavmodel@categorical
  } else {
    conditional_x <- lavmodel@conditional.x
  }

  # check if we have a non-empty @h1 slot
  if (length(object@h1) == 0L) {
    h1 <- FALSE
  } else {
    h1_implied <- object@h1$implied
  }

  # if h1 = FALSE and nlevels > 1L, nothing to show...
  if (!h1 && object@Data@nlevels > 1L) {
    lav_msg_stop(gettext(
      "sample statistics not available; refit with option h1 = TRUE"))
  }

  return_value <- vector("list", length = nblocks)
  for (b in seq_len(nblocks)) {

    if (!conditional_x) {
      # covariance matrix
      if (h1) {
        return_value[[b]]$cov  <- h1_implied$cov[[b]]
      } else {
        return_value[[b]]$cov  <- lavsamplestats@cov[[b]]
      }
      if (std) {
        diag_orig <- diag(return_value[[b]]$cov)
        return_value[[b]]$cov <- cov2cor(return_value[[b]]$cov)
      }
      if (add_labels && !is.null(return_value[[b]]$cov)) {
        rownames(return_value[[b]]$cov) <- colnames(return_value[[b]]$cov) <-
          ov_names[[b]]
      }
      if (add_class) {
        class(return_value[[b]]$cov) <- c("lavaan.matrix.symmetric", "matrix")
      }

      # mean vector
      if (lavmodel@meanstructure) {
        if (h1) {
          return_value[[b]]$mean <- as.numeric(h1_implied$mean[[b]])
        } else {
          return_value[[b]]$mean <- as.numeric(lavsamplestats@mean[[b]])
        }
        if (std) {
          diag_orig[diag_orig < .Machine$double.eps] <- NA
          return_value[[b]]$mean <- return_value[[b]]$mean / sqrt(diag_orig)
        }
        if (add_labels) {
          names(return_value[[b]]$mean) <- ov_names[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$mean) <- c("lavaan.vector", "numeric")
        }
      }

      # thresholds
      if (lavmodel@categorical) {
        if (h1) {
          return_value[[b]]$th <- as.numeric(h1_implied$th[[b]])
        } else {
          return_value[[b]]$th <- as.numeric(lavsamplestats@th[[b]])
        }
        if (length(lavmodel@num.idx[[b]]) > 0L) {
          num_idx <- which(lavmodel@th.idx[[b]] == 0)
          return_value[[b]]$th <- return_value[[b]]$th[-num_idx]
        }
        # FIXME: what to do if std = TRUE (depends on delta/theta)
        if (add_labels) {
          names(return_value[[b]]$th) <- object@pta$vnames$th[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$th) <- c("lavaan.vector", "numeric")
        }
      }
      # !conditional.x
    } else {
      # if conditional.x = TRUE

      # residual covariance matrix
      if (h1) {
        return_value[[b]]$res.cov  <- h1_implied$res.cov[[b]]
      } else {
        return_value[[b]]$res.cov  <- lavsamplestats@res.cov[[b]]
      }
      if (std) {
        diag_orig <- diag(return_value[[b]]$res.cov)
        return_value[[b]]$res.cov <- cov2cor(return_value[[b]]$res.cov)
      }
      if (add_labels) {
        rownames(return_value[[b]]$res.cov) <-
          colnames(return_value[[b]]$res.cov) <-
          ov_names_res[[b]]
      }
      if (add_class) {
        class(return_value[[b]]$res.cov) <-
          c("lavaan.matrix.symmetric", "matrix")
      }

      # intercepts
      if (lavmodel@meanstructure) {
        if (h1) {
          return_value[[b]]$res.int <- as.numeric(h1_implied$res.int[[b]])
        } else {
          return_value[[b]]$res.int <- as.numeric(lavsamplestats@res.int[[b]])
        }
        if (std) {
          diag_orig[diag_orig < .Machine$double.eps] <- NA
          return_value[[b]]$res.int <- return_value[[b]]$res.int /
            sqrt(diag_orig)
        }
        if (add_labels) {
          names(return_value[[b]]$res.int) <- ov_names_res[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$res.int) <- c("lavaan.vector", "numeric")
        }
      }

      # thresholds
      if (lavmodel@categorical) {
        if (h1) {
          return_value[[b]]$res.th <- as.numeric(h1_implied$res.th[[b]])
        } else {
          return_value[[b]]$res.th <- as.numeric(lavsamplestats@res.th[[b]])
        }
        if (length(lavmodel@num.idx[[b]]) > 0L) {
          num_idx <- which(lavmodel@th.idx[[b]] == 0)
          return_value[[b]]$res.th <- return_value[[b]]$res.th[-num_idx]
        }
        # FIXME: if std: what to do?
        if (add_labels) {
          names(return_value[[b]]$res.th) <- object@pta$vnames$th[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$res.th) <- c("lavaan.vector", "numeric")
        }
      }

      # slopes
      if (lavmodel@nexo[b] > 0L) {
        if (h1) {
          return_value[[b]]$res.slopes  <- h1_implied$res.slopes[[b]]
        } else {
          return_value[[b]]$res.slopes  <- lavsamplestats@res.slopes[[b]]
        }
        # FIXME: if std: what to do? (here: b.z = b * s.x /s.y)
        if (std) {
          tmp_y <- matrix(sqrt(diag_orig),
            nrow(return_value[[b]]$res.slopes),
            ncol(return_value[[b]]$res.slopes))
          cov_x <- if (object@Data@nlevels > 1L) {
            h1_implied$cov.x[[b]]
          } else {
            lavsamplestats@cov.x[[b]]
          }
          tmp_x <- matrix(sqrt(diag(cov_x)),
            nrow(return_value[[b]]$res.slopes),
            ncol(return_value[[b]]$res.slopes), byrow = TRUE)
          return_value[[b]]$res.slopes <- return_value[[b]]$res.slopes /
                                          tmp_y * tmp_x
        }
        if (add_labels) {
          rownames(return_value[[b]]$res.slopes) <- ov_names_res[[b]]
          colnames(return_value[[b]]$res.slopes) <- ov_names_x[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$res.slopes) <- c("lavaan.matrix", "matrix")
        }
      }

      # cov.x
      if (lavmodel@nexo[b] > 0L) {
        if (object@Data@nlevels > 1L) {
          return_value[[b]]$cov.x <- unname(h1_implied$cov.x[[b]])
        } else {
          return_value[[b]]$cov.x <- lavsamplestats@cov.x[[b]]
        }
        if (std) {
          diag_orig <- diag(return_value[[b]]$cov.x)
          return_value[[b]]$cov.x <- cov2cor(return_value[[b]]$cov.x)
        }
        if (add_labels) {
          rownames(return_value[[b]]$cov.x) <- ov_names_x[[b]]
          colnames(return_value[[b]]$cov.x) <- ov_names_x[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$cov.x) <-
            c("lavaan.matrix.symmetric", "matrix")
        }
      }

      # mean.x
      if (lavmodel@nexo[b] > 0L) {
        if (object@Data@nlevels > 1L) {
          return_value[[b]]$mean.x <- as.numeric(h1_implied$mean.x[[b]])
        } else {
          return_value[[b]]$mean.x <- as.numeric(lavsamplestats@mean.x[[b]])
        }
        if (std) {
          diag_orig[diag_orig < .Machine$double.eps] <- NA
          return_value[[b]]$mean.x <- return_value[[b]]$mean.x / sqrt(diag_orig)
        }
        if (add_labels) {
          names(return_value[[b]]$mean.x) <- ov_names_x[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$mean.x) <- c("lavaan.vector", "numeric")
        }
      }

    } # conditional.x

    # stochastic weights
    if (lavmodel@group.w.free) {
      # to be consistent with the 'implied' values,
      # transform so group.w is the 'log(group.freq)'
      return_value[[b]]$group.w <-
        log(lavsamplestats@group.w[[b]] * lavsamplestats@ntotal)
      if (add_labels) {
        names(return_value[[b]]$group.w) <- "w"
      }
      if (add_class) {
        class(return_value[[b]]$group.w) <- c("lavaan.vector", "numeric")
      }
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}


lav_inspect_data <- function(object, add_labels = FALSE,
                                    drop_list_single_group = FALSE) {

  n_g <- object@Data@ngroups
  if (object@Model@conditional.x) {
    return_value <- vector("list", length = n_g)
    for (g in 1:n_g) {
      # two-level data: X already contains all the variables
      x_idx <- which(!object@Data@ov.names.x[[g]] %in%
                     object@Data@ov.names[[g]])
      if (object@Data@nlevels > 1L || length(x_idx) == 0L) {
        return_value[[g]] <- object@Data@X[[g]]
      } else {
        return_value[[g]] <- cbind(object@Data@X[[g]],
          object@Data@eXo[[g]])
      }
    }
  } else {
    return_value <- object@Data@X
  }

  if (add_labels) {
    for (g in 1:n_g) {
      if (object@Model@conditional.x &&
          ncol(return_value[[g]]) > length(object@Data@ov.names[[g]])) {
        colnames(return_value[[g]]) <- c(object@Data@ov.names[[g]],
          object@Data@ov.names.x[[g]])
      } else {
        colnames(return_value[[g]]) <- object@Data@ov.names[[g]]
      }
    }
  }

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

lav_inspect_case_idx <- function(object,
                                        drop_list_single_group = FALSE) {
  n_g <- object@Data@ngroups

  return_value <- object@Data@case.idx

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

# lav_inspect_case_idx <- function(object, level = 1L,
#                                        drop_list_single_group = FALSE) {
#    #FIXME: if lavaan ever allows 3-level or cross-classifed models,
#    #      "level=" should be a character indicating the clustering variable
#
#    n.g <- object@Data@ngroups
#    nlevels <- object@Data@nlevels
#    if (nlevels == 1L) level <- 1L
#                         # if what="cluster.idx" for single-level model
#
#    if (level == 2L) {
#        # level-2 (cluster) IDs
#        return.value <- lapply(object@Data@Lp, function(gg)
#                           gg$cluster.id[[2]][ gg$cluster.idx[[2]] ])
#        #FIXME: update if lavaan ever accepts 3-level or
#                                           cross-classified models
#
#    } else return.value <- object@Data@case.idx # level-1 (casewise) IDs
#
#    if(n.g == 1L && drop_list_single_group) {
#        return.value <- return.value[[1]]
#    } else {
#        if(length(object@Data@group.label) > 0L) {
#            names(return.value) <- unlist(object@Data@group.label)
#        }
#    }
#    return.value
# }
#

# rotation information (efa blocks): per block (group x level), and -- for
# everything except the rotation matrix H and the factor order -- per efa
# set. The per-set information is collected during the rotation (step 16)
# and stored in object@internal$rotation (see lav_model_efa_rotation_info())
lav_inspect_rotation <- function(object, what = "rotation",
                                 add_labels = TRUE,
                                 drop_list_single_group = FALSE) {
  lavmodel <- object@Model
  aligned <- !is.null(object@Options$alignment) &&
    object@Options$alignment != "none"
  if (!aligned && (lavmodel@nefa == 0L || is.null(object@Options$rotation) ||
      object@Options$rotation == "none")) {
    lav_msg_stop(gettext(
      "no rotation was applied: the model contains no efa blocks, or
       rotation = \"none\"."))
  }
  nblocks <- lavmodel@nblocks

  if (what == "rotation.matrix" || what == "lv.order") {
    # from the lavModel slots (available since 0.6-4)
    if (what == "rotation.matrix") {
      out <- lavmodel@H
    } else {
      out <- lavmodel@lv.order
    }
    if (length(out) != nblocks) {
      lav_msg_stop(gettext("rotation information is not available for this
                            object."))
    }
    if (add_labels) {
      for (g in seq_len(nblocks)) {
        mm_in_group <- (seq_len(lavmodel@nmat[g]) +
                        cumsum(c(0, lavmodel@nmat))[g])
        lambda_mm <- mm_in_group[which(names(lavmodel@GLIST[mm_in_group]) ==
                                       "lambda")[1L]]
        lv_names <- lavmodel@dimNames[[lambda_mm]][[2L]]
        if (what == "rotation.matrix" &&
            length(lv_names) == ncol(out[[g]])) {
          dimnames(out[[g]]) <- list(lv_names, lv_names)
        } else if (what == "lv.order" &&
                   length(lv_names) == length(out[[g]])) {
          names(out[[g]]) <- lv_names
        }
      }
    }
  } else {
    info <- object@internal$rotation
    if (is.null(info) || length(info) != nblocks) {
      lav_msg_stop(gettext("rotation information is not available for this
                            object (fitted with an older version of
                            lavaan?)."))
    }
    out <- lapply(info, function(block) {
      if (what == "rotation") {
        block
      } else if (what == "rotation.criterion") {
        vapply(block, function(x) as.numeric(x$criterion), numeric(1L))
      } else if (what == "rotation.converged") {
        vapply(block, function(x) isTRUE(x$converged), logical(1L))
      } else if (what == "rotation.starts") {
        lapply(block, function(x) x$starts)
      }
    })
  }

  if (nblocks == 1L && drop_list_single_group) {
    out <- out[[1L]]
  } else if (length(object@Data@block.label) == nblocks) {
    names(out) <- object@Data@block.label
  }
  out
}

# cluster info
lav_inspect_cl_info <- function(
    object,
    what = "cluster.size",
    level = 2L,
    drop_list_single_group = FALSE) {

  n_g <- object@Data@ngroups
  nlevels <- object@Data@nlevels

  # just in case we have no clusters
  if (nlevels == 1L) {
    if (what %in% c("nclusters", "ncluster.size", "cluster.id")) {
      return_value <- as.list(rep(1L, n_g))
    } else if (what %in% c("cluster.size", "cluster.sizes")) {
      return_value <- object@Data@nobs
    } else if (what %in% c("cluster.idx", "cluster.label")) {
      # everybody belongs to cluster 1
      return_value <- lapply(seq_len(n_g),
        function(gg) rep(1L, object@Data@nobs[[gg]]))
    } else if (what == "average.cluster.size") {
      lav_msg_stop(gettext(
        "average cluster size only available for clustered data"))
    }
  }

  # if we do have clusters
  if (nlevels > 1L) {
    return_value <- vector("list", length = n_g)

    for (g in seq_len(n_g)) {
      tmp_lp <- object@Data@Lp[[g]]
      if (what == "nclusters") {
        return_value[[g]] <- tmp_lp$nclusters[[level]]
      } else if (what == "ncluster.size") {
        return_value[[g]] <- tmp_lp$ncluster.size[[level]]
      } else if (what == "cluster.size") {
        return_value[[g]] <- tmp_lp$cluster.size[[level]]
      } else if (what == "cluster.id") {
        return_value[[g]] <- tmp_lp$cluster.id[[level]]
      } else if (what == "cluster.idx") {
        return_value[[g]] <- tmp_lp$cluster.idx[[level]]
      } else if (what == "cluster.label") {
        return_value[[g]] <-
          tmp_lp$cluster.id[[level]][tmp_lp$cluster.idx[[level]]]
      } else if (what == "cluster.sizes") {
        return_value[[g]] <- tmp_lp$cluster.sizes[[level]]
      } else if (what == "average.cluster.size") {
        nn_g <- object@Data@nobs[[g]]
        cluster_size <- tmp_lp$cluster.size[[level]]
        nclusters <- tmp_lp$nclusters[[level]]
        return_value[[g]] <- (nn_g^2 - sum(cluster_size^2)) /
          (nn_g * (nclusters - 1L))
      }
    } # g
  } # nlevels > 1L

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}


# count the number of clusters, or obtain tmp.n within each cluster
# lav_inspect_ncluster <- function(object, sizes = FALSE, #level = 2L,
#                                        drop_list_single_group = FALSE) {
#    n.g <- object@Data@ngroups
#    nlevels <- object@Data@nlevels
#
#    if (nlevels == 1L) {
#      # single-level model, return sample size(s) or count 1 cluster per group
#      return.value <- if (sizes) unlist(object@Data@nobs) else rep(1L, n.g)
#
#    } else if (sizes) {
#      # for each group, a vector of cluster sizes
#      return.value <- lapply(object@Data@Lp, function(gg) gg$cluster.size[[2]])
#      #FIXME: update if lavaan ever accepts 3-level or cross-classified models
#
#      if (n.g == 1L && drop_list_single_group)
#                       return.value <- return.value[[1]]
#
#    } else {
#      # number of clusters in each group
#      return.value <- sapply(object@Data@Lp, function(gg) gg$nclusters[[2]])
#      #FIXME: update if lavaan ever accepts 3-level or cross-classified models
#    }
#
#    # assign group names, if applicable
#    if (n.g > 1L) names(return.value) <- unlist(object@Data@group.label)
#    return.value
# }

lav_inspect_rsquare <- function(object, est_std_all = NULL,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  nblocks <- object@Model@nblocks
  return_value <- vector("list", length = nblocks)

  if (is.null(est_std_all)) {
    est_std_all <- lav_standardize_all(object)
  }

  partable <- object@ParTable
  partable$rsquare <- 1.0 - est_std_all
  # no values > 1.0
  partable$rsquare[partable$rsquare > 1.0] <- as.numeric(NA)

  for (b in seq_len(nblocks)) {
    ind_names <- partable$rhs[which(partable$op == "=~" &
      partable$block == b)]
    eqs_y_names <- partable$lhs[which(partable$op == "~"  &
      partable$block == b)]
    y_names <- unique(c(ind_names, eqs_y_names))

    idx <- which(partable$op == "~~" & partable$lhs %in% y_names &
      partable$rhs == partable$lhs & partable$block == b)
    tmp <- partable$rsquare[idx]

    if (add_labels && length(tmp) > 0L) {
      names(tmp) <- partable$lhs[idx]
    }
    if (add_class) {
      class(tmp) <- c("lavaan.vector", "numeric")
    }

    return_value[[b]] <- tmp
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

# model implied sample stats
lav_inspect_implied <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  lav_object_casewise_check(object, gettext("model-implied moments"))
  nblocks <- object@Model@nblocks
  ov_names <- lav_object_ov_names_layout(object)
  ov_names_res <- object@pta$vnames$ov.nox
  ov_names_x   <- object@pta$vnames$ov.x

  # slots
  lavimplied <- object@implied
  lavmodel   <- object@Model

  # if nlevels, always set conditional.x = FALSE (except for categorical data,
  # see lav_inspect_sampstat())
  if (object@Data@nlevels > 1L && !lavmodel@categorical) {
    lavimplied <- lav_model_implied_cond2uncond(lavimplied)
    conditional_x <- FALSE # for now (0.6-12)
  } else {
    conditional_x <- lavmodel@conditional.x
  }

  return_value <- vector("list", length = nblocks)
  for (b in seq_len(nblocks)) {

    if (!conditional_x) {
      # covariance matrix
      return_value[[b]]$cov  <- lavimplied$cov[[b]]
      if (add_labels && !is.null(return_value[[b]]$cov)) {
        rownames(return_value[[b]]$cov) <- colnames(return_value[[b]]$cov) <-
          ov_names[[b]]
      }
      if (add_class) {
        class(return_value[[b]]$cov) <- c("lavaan.matrix.symmetric", "matrix")
      }

      # mean vector
      if (lavmodel@meanstructure) {
        return_value[[b]]$mean <- as.numeric(lavimplied$mean[[b]])
        if (add_labels) {
          names(return_value[[b]]$mean) <- ov_names[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$mean) <- c("lavaan.vector", "numeric")
        }
      }

      # thresholds
      if (lavmodel@categorical) {
        return_value[[b]]$th <- as.numeric(lavimplied$th[[b]])
        if (length(object@Model@num.idx[[b]]) > 0L) {
          num_idx <- which(object@Model@th.idx[[b]] == 0)
          return_value[[b]]$th <- return_value[[b]]$th[-num_idx]
        }
        if (add_labels) {
          names(return_value[[b]]$th) <- object@pta$vnames$th[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$th) <- c("lavaan.vector", "numeric")
        }
      }
      # !conditional.x
    } else {
      # if conditional.x = TRUE
      # residual covariance matrix
      return_value[[b]]$res.cov  <- lavimplied$res.cov[[b]]
      if (add_labels) {
        rownames(return_value[[b]]$res.cov) <-
          colnames(return_value[[b]]$res.cov) <-
          ov_names_res[[b]]
      }
      if (add_class) {
        class(return_value[[b]]$res.cov) <-
          c("lavaan.matrix.symmetric", "matrix")
      }

      # intercepts
      if (lavmodel@meanstructure) {
        return_value[[b]]$res.int <- as.numeric(lavimplied$res.int[[b]])
        if (add_labels) {
          names(return_value[[b]]$res.int) <- ov_names_res[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$res.int) <- c("lavaan.vector", "numeric")
        }
      }

      # thresholds
      if (lavmodel@categorical) {
        return_value[[b]]$res.th <- as.numeric(lavimplied$res.th[[b]])
        if (length(object@Model@num.idx[[b]]) > 0L) {
          num_idx <- which(object@Model@th.idx[[b]] == 0)
          return_value[[b]]$res.th <- return_value[[b]]$res.th[-num_idx]
        }
        if (add_labels) {
          names(return_value[[b]]$res.th) <- object@pta$vnames$th[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$res.th) <- c("lavaan.vector", "numeric")
        }
      }

      # slopes
      if (lavmodel@nexo[b] > 0L) {
        return_value[[b]]$res.slopes  <- lavimplied$res.slopes[[b]]
        if (add_labels) {
          rownames(return_value[[b]]$res.slopes) <- ov_names_res[[b]]
          colnames(return_value[[b]]$res.slopes) <- ov_names_x[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$res.slopes) <- c("lavaan.matrix", "matrix")
        }
      }

      # cov.x
      if (lavmodel@nexo[b] > 0L) {
        return_value[[b]]$cov.x  <- lavimplied$cov.x[[b]]
        if (add_labels) {
          rownames(return_value[[b]]$cov.x) <- ov_names_x[[b]]
          colnames(return_value[[b]]$cov.x) <- ov_names_x[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$cov.x) <-
            c("lavaan.matrix.symmetric", "matrix")
        }
      }

      # mean.x
      if (lavmodel@nexo[b] > 0L) {
        return_value[[b]]$mean.x  <- as.numeric(lavimplied$mean.x[[b]])
        if (add_labels) {
          names(return_value[[b]]$mean.x) <- ov_names_x[[b]]
        }
        if (add_class) {
          class(return_value[[b]]$mean.x) <- c("lavaan.vector", "numeric")
        }
      }


    } # conditional.x

    # stochastic weights
    if (lavmodel@group.w.free) {
      return_value[[b]]$group.w <- lavimplied$group.w[[b]]
      if (add_labels) {
        names(return_value[[b]]$group.w) <- "w" # somewhat redundant
      }
      if (add_class) {
        class(return_value[[b]]$group.w) <- c("lavaan.vector", "numeric")
      }
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}


# residuals: _inspect_sampstat - _inspect_implied
lav_inspect_residuals <- function(object, h1 = TRUE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  lav_residuals(object, type = "raw", h1 = h1,
    add_labels = add_labels, add_class = add_class,
    drop_list_single_group = drop_list_single_group)
}


lav_inspect_cov_lv <- function(object, correlation_metric = FALSE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # compute lv covar
  return_value <- lav_model_veta(lavmodel = object@Model,
                                 remove_dummy_lv = TRUE)

  # nblocks
  nblocks <- length(return_value)

  # cor + labels + class
  for (b in seq_len(nblocks)) {

    if (correlation_metric && nrow(return_value[[b]]) > 0L) {
      # note: cov2cor fails if matrix is empty!
      return_value[[b]] <- cov2cor(return_value[[b]])
    }

    if (add_labels) {
      colnames(return_value[[b]]) <- rownames(return_value[[b]]) <-
        object@pta$vnames$lv[[b]]
    }

    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.matrix.symmetric", "matrix")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

lav_inspect_mean_lv <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # compute lv means
  return_value <- lav_model_eeta(lavmodel = object@Model,
    lavsamplestats = object@SampleStats,
    remove_dummy_lv = TRUE)

  # nblocks
  nblocks <- length(return_value)

  # ensure numeric
  return_value <- lapply(return_value, as.numeric)

  # labels + class
  for (b in seq_len(nblocks)) {
    if (add_labels && length(return_value[[b]]) > 0L) {
      names(return_value[[b]]) <- object@pta$vnames$lv[[b]]
    }
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

lav_inspect_cov_all <- function(object, correlation_metric = FALSE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # compute extended model implied covariance matrix (both ov and lv)
  return_value <- lav_model_cov_both(lavmodel = object@Model,
    remove_dummy_lv = TRUE)

  # nblocks
  nblocks <- length(return_value)

  # cor + labels + class
  for (b in seq_len(nblocks)) {

    if (correlation_metric && nrow(return_value[[b]]) > 0L) {
      # note: cov2cor fails if matrix is empty!
      return_value[[b]] <- cov2cor(return_value[[b]])
    }

    if (add_labels) {
      tmp_names <- c(object@pta$vnames$ov.model[[b]],
        object@pta$vnames$lv[[b]])
      colnames(return_value[[b]]) <- rownames(return_value[[b]]) <- tmp_names
    }
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.matrix.symmetric", "matrix")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}


lav_inspect_cov_ov <- function(object, correlation_metric = FALSE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # get model-implied covariance matrix observed
  if (object@Model@conditional.x) {
    return_value <- object@implied$res.cov
  } else {
    return_value <- object@implied$cov
  }

  # nblocks
  nblocks <- length(return_value)

  # cor + labels + class
  for (b in seq_len(nblocks)) {

    if (correlation_metric && nrow(return_value[[b]]) > 0L) {
      # note: cov2cor fails if matrix is empty!
      return_value[[b]] <- cov2cor(return_value[[b]])
    }

    if (add_labels) {
      colnames(return_value[[b]]) <- rownames(return_value[[b]]) <-
        object@pta$vnames$ov.model[[b]]
    }
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.matrix.symmetric", "matrix")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

lav_inspect_mean_ov <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # compute ov means
  if (object@Model@conditional.x) {
    return_value <- object@implied$res.int
  } else {
    return_value <- object@implied$mean
  }

  # nblocks
  nblocks <- length(return_value)

  # make numeric
  return_value <- lapply(return_value, as.numeric)

  # labels + class
  for (b in seq_len(nblocks)) {
    if (add_labels && length(return_value[[b]]) > 0L) {
      names(return_value[[b]]) <- object@pta$vnames$ov.model[[b]]
    }
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

lav_inspect_th <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # thresholds
  if (object@Model@conditional.x) {
    return_value <- object@implied$res.th
  } else {
    return_value <- object@implied$th
  }

  # nblocks
  nblocks <- length(return_value)

  # make numeric
  return_value <- lapply(return_value, as.numeric)

  # labels + class
  for (b in seq_len(nblocks)) {
    # note: for (continuous) multilevel models, @Model@th.idx may contain
    # fewer elements than nblocks; but then there is nothing to remove
    if (length(object@Model@num.idx[[b]]) > 0L &&
        b <= length(object@Model@th.idx) &&
        length(object@Model@th.idx[[b]]) > 0L) {
      num_idx <- which(object@Model@th.idx[[b]] == 0)
      return_value[[b]] <- return_value[[b]][-num_idx]
    }
    if (add_labels && length(return_value[[b]]) > 0L) {
      names(return_value[[b]]) <- object@pta$vnames$th[[b]]
    }
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

lav_inspect_th_idx <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # thresholds idx
  return_value <- object@SampleStats@th.idx

  # nblocks
  nblocks <- length(return_value)

  # labels + class
  for (b in seq_len(nblocks)) {
    if (add_labels && length(return_value[[b]]) > 0L) {
      names(return_value[[b]]) <- object@SampleStats@th.names[[b]]
    }
    if (add_class && !is.null(return_value[[b]])) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

lav_inspect_vy <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # 'unconditional' model-implied variances
  #  - same as diag(Sigma.hat) if all Y are continuous)
  #  - 1.0 (or delta^2) if categorical
  #  - if also Gamma, cov.x is used (only if categorical)

  return_value <- lav_model_vy(lavmodel = object@Model, glist = NULL,
    diagonal_only = TRUE)

  # nblocks
  nblocks <- length(return_value)

  # labels + class
  for (b in seq_len(nblocks)) {
    if (add_labels && length(return_value[[b]]) > 0L) {
      if (object@Model@categorical || object@Model@conditional.x) {
        # y-side variables only (no exogenous x covariates)
        names(return_value[[b]]) <- object@pta$vnames$ov.nox[[b]]
      } else {
        names(return_value[[b]]) <- object@pta$vnames$ov[[b]]
      }
    }
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}

lav_inspect_fs_determinacy <- function(object,
  squared = TRUE, fs_method = "regression",
  add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  fs <- lavPredict(object, type = "lv", method = fs_method, rel = TRUE)
  return_value <- attr(fs, "rel")

  # determinacies or reliabilities?
  if (!squared) {
    return_value <- lapply(return_value, sqrt)
  }

  # nblocks
  nblocks <- length(return_value)

  # ensure numeric
  return_value <- lapply(return_value, as.numeric)

  # labels + class
  for (b in seq_len(nblocks)) {
    if (add_labels && length(return_value[[b]]) > 0L) {
      names(return_value[[b]]) <- object@pta$vnames$lv[[b]]
    }
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}


lav_inspect_theta <- function(object, correlation_metric = FALSE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {
  # get residual covariances
  return_value <- lav_model_theta(lavmodel = object@Model)

  # nblocks
  nblocks <- length(return_value)

  # labels + class
  for (b in seq_len(nblocks)) {

    if (correlation_metric && nrow(return_value[[b]]) > 0L) {
      if (all(return_value[[b]] == 0)) {
        return_value[[b]] <- return_value[[b]]
      } else {
        return_value[[b]] <- cov2cor(return_value[[b]])
      }
    }

    if (add_labels && length(return_value[[b]]) > 0L) {
      colnames(return_value[[b]]) <- rownames(return_value[[b]]) <-
        object@pta$vnames$ov.model[[b]]
    }

    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.matrix.symmetric", "matrix")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- object@Data@block.label
  }

  return_value
}


lav_inspect_mi_coverage <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  n_g <- object@Data@ngroups
  return_value <- vector("list", n_g)

  for (g in 1:n_g) {
    if (!is.null(object@Data@Mp[[g]])) {
      return_value[[g]] <- object@Data@Mp[[g]]$coverage
    } else {
      nvar <- length(object@Data@ov.names[[g]])
      return_value[[g]] <- matrix(1.0, nvar, nvar)
    }

    if (add_labels && length(return_value[[g]]) > 0L) {
      colnames(return_value[[g]]) <- rownames(return_value[[g]]) <-
        object@pta$vnames$ov.model[[g]]
    }

    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.matrix.symmetric", "matrix")
    }
  }

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

lav_inspect_mi_patterns <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  n_g <- object@Data@ngroups
  return_value <- vector("list", n_g)

  for (g in 1:n_g) {
    if (!is.null(object@Data@Mp[[g]])) {
      return_value[[g]] <- object@Data@Mp[[g]]$pat
    } else {
      nvar <- length(object@Data@ov.names[[g]])
      return_value[[g]] <- matrix(TRUE, 1L, nvar)
      rownames(return_value[[g]]) <- object@Data@nobs[[g]]
    }

    if (add_labels && length(return_value[[g]]) > 0L) {
      colnames(return_value[[g]]) <- object@pta$vnames$ov.model[[g]]
    }

    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.matrix", "matrix")
    }
  }

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

lav_inspect_empty_idx <- function(object,
                                         drop_list_single_group = FALSE) {

  n_g <- object@Data@ngroups

  # get empty idx
  return_value <- vector("list", n_g)

  for (g in 1:n_g) {
    if (!is.null(object@Data@Mp[[g]])) {
      return_value[[g]] <- object@Data@Mp[[g]]$empty.idx
    } else {
      return_value[[g]] <- integer(0L)
    }
  }

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}


# labels for WLS.obs, WLS.est and WLS.V: if multilevel, there is only a single
# element for each group (the levels are stacked)
lav_inspect_wls_labels <- function(object, n) {
  if (length(object@Data@block.label) == n) {
    object@Data@block.label
  } else {
    unlist(object@Data@group.label)
  }
}

lav_inspect_wls_est <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  return_value <- lav_model_wls_est(object@Model)

  if (add_labels) {
    tmp_names <- lav_inspect_delta_rownames(object,
      drop_list_single_group = FALSE)
  }

  # nblocks
  nblocks <- length(return_value)

  for (b in seq_len(nblocks)) {
    if (add_labels && length(return_value[[b]]) > 0L &&
        object@Data@nlevels == 1L) {
      names(return_value[[b]]) <- tmp_names[[b]]
    }

    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- lav_inspect_wls_labels(object, nblocks)
  }

  return_value
}

lav_inspect_wls_obs <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  return_value <- object@SampleStats@WLS.obs

  # two-level models (e.g., estimator = "ML"): the WLS.obs slot may not
  # be filled in; construct the observed statistic vector from the h1
  # (saturated) model instead, using the same layout as wls.est
  if (object@Data@nlevels > 1L && any(sapply(return_value, is.null))) {
    if (length(object@h1) == 0L) {
      lav_msg_stop(gettext("h1 slot is not available; refit with h1 = TRUE"))
    }
    h1_implied <- object@h1$implied
    if (object@Model@conditional.x && is.null(h1_implied$res.cov[[1]])) {
      # the two-level h1 estimates are always unconditional
      h1_implied <- lav_model_implied_uncond2cond(
        lavimplied = h1_implied, nexo = object@Model@nexo
      )
    }
    return_value <- lav_model_wls_est(lavmodel = object@Model,
      lavimplied = h1_implied)
  } else if (object@Options$missing %in% c("ml", "ml.x") &&
             length(object@h1) > 0L) {
    # FIML: the WLS.obs slot holds the available-case statistics, but the
    # model is fitted to (and a saturated model reproduces) the h1 (EM)
    # statistics -- the ones lavInspect(, "sampstat") reports; use those
    return_value <- lav_model_wls_est(lavmodel = object@Model,
      lavimplied = object@h1$implied)
  }

  if (add_labels) {
    tmp_names <- lav_inspect_delta_rownames(object,
      drop_list_single_group = FALSE)
  }

  # nblocks
  nblocks <- length(return_value)

  for (b in seq_len(nblocks)) {
    if (add_labels && length(return_value[[b]]) > 0L &&
        object@Data@nlevels == 1L) {
      names(return_value[[b]]) <- tmp_names[[b]]
    }

    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.vector", "numeric")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- lav_inspect_wls_labels(object, nblocks)
  }

  return_value
}

lav_inspect_wls_v <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  # return.value <- lav_model_wls_v(lavmodel       = object@Model,
  #                       lavsamplestats = object@SampleStats,
  #                       structured     = TRUE,
  #                       lavdata        = object@Data)
  # WLS.V == (traditionally) h1 expected information
  return_value <- lav_model_h1_info_expected(lavobject = object)
  # this affects fit measures gfi, agfi, pgfi


  # nblocks
  nblocks <- length(return_value)

  # if estimator == "DWLS" or "ULS", we only stored the diagonal
  # hence, we create a full matrix here
  if (object@Options$estimator %in% c("DWLS", "ULS")) {
    return_value <- lapply(return_value,
      function(x) {
        nr <- NROW(x)
        diag(x, nrow = nr, ncol = nr)
      })
  }

  if (add_labels) {
    tmp_names <- lav_inspect_delta_rownames(object,
      drop_list_single_group = FALSE)
  }

  # label + class
  for (b in seq_len(nblocks)) {
    # labels
    if (add_labels && nrow(return_value[[b]]) > 0L &&
        object@Data@nlevels == 1L) {
      colnames(return_value[[b]]) <-
        rownames(return_value[[b]]) <- tmp_names[[b]]
    }

    # class
    if (add_class) {
      class(return_value[[b]]) <- c("lavaan.matrix", "matrix")
    }
  }

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (nblocks > 1L) {
    names(return_value) <- lav_inspect_wls_labels(object, nblocks)
  }

  return_value
}


lav_inspect_sampstat_gamma <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  return_value <- lav_gamma_used(object)

  if (add_labels) {
    tmp_names <- lav_inspect_delta_rownames(object,
      drop_list_single_group = FALSE)
  }

  # nblocks
  nblocks <- length(return_value)

  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]

    # labels
    if (add_labels) {
      colnames(return_value) <- rownames(return_value) <- tmp_names[[1]]
    }

    # class
    if (add_class) {
      class(return_value) <- c("lavaan.matrix.symmetric", "matrix")
    }
  } else {
    if (object@Data@nlevels == 1L && length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)

      # labels
      if (add_labels) {
        for (g in seq_len(object@Data@ngroups)) {
          colnames(return_value[[g]]) <-
            rownames(return_value[[g]]) <- tmp_names[[g]]
        }
      }

      # class
      if (add_class) {
        for (g in seq_len(object@Data@ngroups)) {
          class(return_value[[g]]) <- c("lavaan.matrix.symmetric", "matrix")
        }
      }
    } else if (object@Data@nlevels > 1L &&
      length(object@Data@group.label) == 0L) {
      # two-level: NACOV/Gamma is stored per group (one matrix covering both
      # levels), not per level; only add level labels if the lengths match
      if (length(return_value) == length(object@Data@level.label)) {
        names(return_value) <- object@Data@level.label
      }
    }
  }

  return_value
}


lav_inspect_grad <- function(object,
    add_labels = FALSE, add_class = FALSE, logl = FALSE,
    optim = FALSE) {

  lavmodel       <- object@Model
  lavdata        <- object@Data
  lavsamplestats <- object@SampleStats

  if (optim) {
    logl <- FALSE
  }

  # (two-level models: no group weights, as in lav_model_est(); the
  #  objective function is the plain sum of the group contributions)
  if (lavsamplestats@missing.flag ||
    object@Options$estimator == "PML" ||
    lavdata@nlevels > 1L) {
    group_weight <- FALSE
  } else {
    group_weight <- TRUE
  }
  current_verbose <- lav_verbose()
  if (lav_verbose(FALSE)) on.exit(lav_verbose(current_verbose), TRUE)
  dx <- lav_model_grad(
    lavmodel       = lavmodel,
    glist          = NULL,
    lavsamplestats = lavsamplestats,
    lavdata        = object@Data,
    lavcache       = object@Cache,
    type           = "free",
    group_weight   = group_weight)
  lav_verbose(current_verbose)
  # if logl, rescale to get gradient wrt the loglikelihood
  if (logl) {
    if (lavmodel@estimator %in% c("ML")) {
      if (lavdata@nlevels == 1L) {
        # currently, this is just a sign switch
        dx <- -1 * dx
      } else {
        # gradient.logl = gradient.obj * (2 * ntotal) / nclusters
        #
        # the objective function is -logl / ntotal (summed over the
        # groups), and the unit of the information matrix is the cluster
        # (total information / total number of clusters); the scaling
        # factor must therefore use the TOTAL number of observations and
        # the TOTAL number of clusters, for all parameters (before 0.7-4,
        # the group-specific counts were used for the parameters of each
        # group, which is only correct if all groups have the same
        # average cluster size)
        tmp_n <- 0
        nclusters <- 0
        for (g in seq_len(lavdata@ngroups)) {
          tmp_n <- tmp_n + lavdata@Lp[[g]]$nclusters[[1]]
          nclusters <- nclusters + lavdata@Lp[[g]]$nclusters[[2]]
        }
        dx <- dx * (2 * tmp_n) / nclusters
      }
    } else {
      # FIXME:
      # non-likelihood: what to do? just switch the sign for now.
      # Note: this is used in lavTestScore()
      dx <- -1 * dx
    }
  }

  # optim?
  if (optim) {
    # parameter scaling: since 0.7-2, the optimizer works with the
    # packed parameters times optim$parscale_packed; older objects
    # scaled the free parameters (optim$parscale) before packing
    scale_packed <- object@optim$parscale_packed
    if (is.null(scale_packed) && !is.null(object@optim$parscale)) {
      # 1. scale (note: divide, not multiply!)
      dx <- dx / object@optim$parscale
    }

    # 2. pack
    if (lavmodel@eq.constraints) {
      dx <- as.numeric(dx %*% lavmodel@eq.constraints.K)
    }

    # 3. scale (note: divide, not multiply!)
    if (!is.null(scale_packed) && length(scale_packed) == length(dx)) {
      dx <- dx / scale_packed
    }
    # only for PML: divide by tmp.n (to speed up convergence)
    if (lavmodel@estimator == "PML") {
      dx <- dx / lavsamplestats@ntotal
    }
  }

  # labels
  if (add_labels) {
    if (optim && lavmodel@eq.constraints) {
      tmp_names_all <- lav_pt_labels(object@ParTable, type = "free")
      tmp_seq <- seq_along(tmp_names_all)
      pack_seq <- as.numeric((tmp_seq - lavmodel@eq.constraints.k0) %*%
        +lavmodel@eq.constraints.K)
      ok_idx <- which(pack_seq %in% tmp_seq)
      tmp_names <- rep("(eq.con)", length(pack_seq))
      tmp_names[ok_idx] <- tmp_names_all[pack_seq[ok_idx]]
      names(dx) <- tmp_names
    } else {
      names(dx) <- lav_pt_labels(object@ParTable, type = "free")
    }
  }

  # class
  if (add_class) {
    class(dx) <- c("lavaan.vector", "numeric")
  }

  dx
}

lav_inspect_hessian <- function(object,
    add_labels = FALSE, add_class = FALSE) {

  return_value <- lav_model_hessian(
    lavmodel       = object@Model,
    lavsamplestats = object@SampleStats,
    lavdata        = object@Data,
    lavcache       = object@Cache,
    lavoptions     = object@Options,
    group_weight   = TRUE)

  # labels
  if (add_labels) {
    colnames(return_value) <- rownames(return_value) <-
      lav_pt_labels(object@ParTable, type = "free")
  }

  # class
  if (add_class) {
    class(return_value) <- c("lavaan.matrix.symmetric", "matrix")
  }

  return_value
}

lav_inspect_info <- function(object,
    information = "default", augmented = FALSE, inverted = FALSE,
    add_labels = FALSE, add_class = FALSE) {

  if (information != "default") {
    # override option
    object@Options$information <- information
  }

  return_value <- lav_model_info(lavmodel =  object@Model,
    lavsamplestats = object@SampleStats,
    lavdata        = object@Data,
    lavcache       = object@Cache,
    lavimplied     = object@implied,
    lavh1          = object@h1,
    lavoptions     = object@Options,
    extra          = FALSE,
    augmented      = augmented,
    inverted       = inverted)

  # labels
  if (add_labels) {
    tmp_names <- lav_pt_labels(object@ParTable, type = "free")
    if (augmented) {
      n_extra <- nrow(return_value) - length(tmp_names)
      if (n_extra > 0L) {
        tmp_names <- c(tmp_names, paste("aug", 1:n_extra, sep = ""))
      }
    }
    colnames(return_value) <- rownames(return_value) <- tmp_names
  }

  # class
  if (add_class) {
    class(return_value) <- c("lavaan.matrix.symmetric", "matrix")
  }

  return_value
}

lav_inspect_h1_info <- function(object,
    information = "default", h1_information = "default", inverted = FALSE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  if (information != "default") {
    # override option
    object@Options$information <- information
  }
  if (h1_information != "default") {
    # override option
    object@Options$h1.information <- h1_information
  }

  lavmodel <- object@Model
  lavdata  <- object@Data

  # list!
  return_value <- lav_model_h1_info(lavmodel = lavmodel,
    lavsamplestats = object@SampleStats,
    lavdata        = lavdata,
    lavcache       = object@Cache,
    lavimplied     = object@implied,
    lavh1          = object@h1,
    lavoptions     = object@Options)

  # inverted? (NOT USED)
  # if(inverted) {
  #    return.value <- lapply(return.value, solve) # FIXME: handle errors...
  # }

  if (add_labels) {
    tmp_names <- lav_inspect_delta_rownames(object,
      drop_list_single_group = FALSE)
  }

  # labels/class per group
  for (g in seq_len(lavmodel@ngroups)) {
    # labels
    if (add_labels) {
      colnames(return_value[[g]]) <-
        rownames(return_value[[g]]) <- tmp_names[[g]]
    }

    # class
    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.matrix.symmetric", "matrix")
    }
  }

  # drop list?
  if (lavmodel@ngroups == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (!is.null(lavdata)) {
    if (length(lavdata@group.label) > 0L) {
      names(return_value) <- unlist(lavdata@group.label)
    }
  }

  return_value
}

lav_inspect_vcov <- function(object, standardized = FALSE,
    type = "std.all", ov_std = NULL, free_only = TRUE,
    add_labels = FALSE, add_class = FALSE, remove_duplicated = FALSE) {

  lavmodel <- object@Model
  lavoptions <- object@Options

  # store partable with pta in object to use cache in called functions
  if (is.null(attr(object, "vnames"))) {
    object@ParTable <- lav_pt_set_cache(object@ParTable, object@pta)
  }

  if (object@optim$npar == 0) {
    return_value <- matrix(0, 0, 0)
  } else {
    # check if we already have it
    # tmp <- try(slot(object, "vcov"), silent = TRUE)
    # if( !inherits(tmp, "try-error") && !is.null(object@vcov$vcov)
    #   && !(rotation && standardized)) {
    if (!is.null(object@vcov$vcov) &&
        !(standardized && lavmodel@ceq.simple.only)) {
      return_value <- object@vcov$vcov
                 # if this changes, tag @TDJorgensen in commit message
    } else if (standardized && lavmodel@ceq.simple.only &&
               !is.null(object@vcov$vcov) &&
               nrow(object@vcov$vcov) == nrow(lavmodel@ceq.simple.K)) {
      # special case: ceq.simple.only + standardized
      # tmp.jac (below) is in the 'compact' (nx.free) space, but the stored
      # vcov lives in the larger 'unco' space (it duplicates the simple
      # equality parameters). Reduce the stored vcov to the compact space.
      # NB: do NOT recompute with ceq.simple.only dropped, as that corrupts
      # the (expected) information matrix for the shared parameters.
      return_value <- lav_model_vcov_unco_to_free(lavmodel, object@vcov$vcov)
    } else {
      # compute it again
      # if(rotation && standardized) {
      #    lavmodel <- lav_model_set_parameters(lavmodel,
      #                    x = object@optim$x)
      #    lavoptions <- object@Options
      #    lavoptions$rotation.se <- "delta"
      # }

      return_value <- lav_model_vcov(
        lavmodel       = lavmodel,
        lavsamplestats = object@SampleStats,
        lavoptions     = lavoptions,
        lavdata        = object@Data,
        lavcache       = object@Cache,
        lavimplied     = object@implied,
        lavh1          = object@h1
      )
      # if(rotation && !standardized) {
      #    # fixme: compute tmp.vcov.rot manually...
      #    stop("lavaan ERROR: rerun with store.vcov = TRUE")
      # }

      if (is.null(return_value)) {
        return(return_value)
      }

      # special case: ceq.simple.only + standardized
      # tmp.jac (below) is in the 'compact' (nx.free) space, but the recomputed
      # vcov may live in the larger 'unco' space (it duplicates the simple
      # equality parameters). Reduce it to the compact space if needed.
      if (standardized && lavmodel@ceq.simple.only) {
        return_value <- lav_model_vcov_unco_to_free(lavmodel, return_value)
      }
    }
  }

  # strip attributes
  attr(return_value, "E.inv") <- NULL
  attr(return_value, "B0") <- NULL
  attr(return_value, "B0.group") <- NULL
  attr(return_value, "Delta") <- NULL
  attr(return_value, "WLS.V") <- NULL
  attr(return_value, "tmp.boot.COEF") <- NULL
  attr(return_value, "tmp.boot.TEST") <- NULL

  # standardized?
  if (standardized) {
    if (type == "std.lv") {
      tmp_fun <- lav_standardize_lv_x
    } else if (type == "std.all") {
      tmp_fun <- lav_standardize_all_x
    } else if (type == "std.nox") {
      tmp_fun <- lav_standardize_all_nox_x
    } else if (type == "std.user") {
      tmp_fun <- function(x, lavobject, ...) {
        lav_standardize_all_x(x, lavobject = lavobject, ov_std = ov_std, ...)
      }
    }

    x_vec <- lav_model_get_parameters(lavmodel)
    tmp_jac <- try(lav_func_jacobian_complex(func = tmp_fun, x = x_vec,
      lavobject = object),
    silent = TRUE)
    use_complex <- !inherits(tmp_jac, "try-error")
    if (!use_complex) { # eg. pnorm()
      tmp_jac <- lav_func_jacobian_simple(func = tmp_fun, x = x_vec,
        lavobject = object)
    }
    # }

    # second-order delta method: compute Hessians for each row of tmp_jac
    tmp_hess <- NULL
    if (isTRUE(lavoptions$se.delta.second.order)) {
      if (use_complex) {
        tmp_hess <- try(lav_func_hessian_complex(func = tmp_fun, x = x_vec,
          lavobject = object), silent = TRUE)
        if (inherits(tmp_hess, "try-error")) {
          tmp_hess <- try(lav_func_hessian_simple(func = tmp_fun, x = x_vec,
            lavobject = object), silent = TRUE)
        }
      } else {
        tmp_hess <- try(lav_func_hessian_simple(func = tmp_fun, x = x_vec,
          lavobject = object), silent = TRUE)
      }
      if (inherits(tmp_hess, "try-error")) {
        lav_msg_warn(gettext(
          "Could not compute the Hessian for the standardized solution;
           falling back to the first-order delta method."))
        tmp_hess <- NULL
      }
    }

    # handle ceq.simple.only
    #if (object@Model@ceq.simple.only) {
    #  tmp.jac <- tmp.jac %*% t(object@Model@ceq.simple.K)
    #}

    # rows of tmp.jac contain *all* the parameters in the parameter table
    if (free_only) {
      if (object@Model@ceq.simple.only) {
        pt_free_idx <- which(object@ParTable$free > 0L &
          !duplicated(object@ParTable$free))
      } else {
        pt_free_idx <- which(object@ParTable$free > 0L)
      }
      tmp_jac <- tmp_jac[pt_free_idx, , drop = FALSE]
      if (!is.null(tmp_hess)) {
        tmp_hess <- tmp_hess[pt_free_idx]
      }
    }

    # apply Delta method
    param_vcov <- return_value
    return_value <- tmp_jac %*% return_value %*% t(tmp_jac)

    # add second-order delta method correction:
    # Cov(g_i, g_j) ~ grad_i' V grad_j + 0.5 tr(H_i V H_j V)
    if (!is.null(tmp_hess)) {
      ndef_1 <- length(tmp_hess)
      correction <- matrix(0, ndef_1, ndef_1)
      hv_list <- lapply(tmp_hess, function(h) h %*% param_vcov)
      for (i in seq_len(ndef_1)) {
        for (j in i:ndef_1) {
          correction[i, j] <- 0.5 * sum(hv_list[[i]] * t(hv_list[[j]]))
          if (i != j) {
            correction[j, i] <- correction[i, j]
          }
        }
      }
      return_value <- return_value + correction
    }

    # force return.value to be symmetric and pd
    return_value <- (return_value + t(return_value)) / 2
    # return.value <- lav_mat_sym_force_pd(return.value,
    #                                     tol = 1e-09) # was 1e-06 < 0.6-9
  }

  # labels
  if (add_labels) {
    # if(rotation && !free.only) {
    #    # todo
    # } else {
    colnames(return_value) <- rownames(return_value) <-
      lav_pt_labels(object@ParTable,
                          ## add "user" labels?
                          type = ifelse(standardized && !free_only,
                                        "user", "free"))
    # }
  }

  # alias?
  # (also if the simple equality constraints were absorbed, ceq.simple =
  # TRUE: the vcov has one row for each free row of the parameter table, and
  # lavScores(, remove_duplicated = TRUE) has one column for each label)
  if (remove_duplicated &&
      (lavmodel@eq.constraints || lavmodel@ceq.simple.only)) {
    simple_flag <- lavmodel@ceq.simple.only || lav_con_check_simple(lavmodel)
    if (simple_flag) {
      tmp_lab <- lav_pt_labels(object@ParTable, type = "free")
      dup_flag <- duplicated(tmp_lab)
      if (length(dup_flag) == nrow(return_value)) {
        return_value <- return_value[!dup_flag, !dup_flag, drop = FALSE]
      }
    } else {
      lav_msg_warn(
        gettext("alias is TRUE, but equality constraints do not appear
                to be simple; returning full vcov"))
    }
  }

  # class
  if (add_class) {
    class(return_value) <- c("lavaan.matrix.symmetric", "matrix")
  }

  return_value
}

lav_inspect_vcov_def <- function(object, joint = FALSE,
    standardized = FALSE, type = "std.all",
    add_labels = FALSE, add_class = FALSE) {

  lavmodel    <- object@Model
  lavpartable <- object@ParTable
  free_idx <- which(lavpartable$free > 0L)
  def_idx <- which(lavpartable$op == ":=")
  joint_idx <- c(free_idx, def_idx)

  if (!joint && length(def_idx) == 0L) {
    return(matrix(0, 0, 0))
  } else if (joint && length(joint_idx) == 0L) {
    return(matrix(0, 0, 0))
  }

  if (standardized) {
    # Monte Carlo path: empirical cov of the standardized def parameters
    mc_coef_std <- lav_inspect_mc(object)
    if (!is.null(mc_coef_std) && length(def_idx) > 0L) {
      if (type == "std.lv") {
        tmp_fun_std <- lav_standardize_lv_x
      } else if (type == "std.all") {
        tmp_fun_std <- lav_standardize_all_x
      } else if (type == "std.nox") {
        tmp_fun_std <- lav_standardize_all_nox_x
      }
      mc_std <- try(apply(mc_coef_std, 1L, tmp_fun_std,
                          lavobject = object), silent = TRUE)
      if (!inherits(mc_std, "try-error")) {
        if (is.matrix(mc_std)) {
          mc_std <- t(mc_std)
        } else {
          mc_std <- as.matrix(mc_std)
        }
        mc_std[!is.finite(mc_std)] <- as.numeric(NA)
        if (joint) {
          mc_std_sub <- mc_std[, joint_idx, drop = FALSE]
        } else {
          mc_std_sub <- mc_std[, def_idx, drop = FALSE]
        }
        return_value <- cov(mc_std_sub, use = "pairwise.complete.obs")
      } else {
        mc_coef_std <- NULL
      }
    }
    # delta-based standardized cov (default path)
    if (is.null(mc_coef_std) || length(def_idx) == 0L) {
      tmp_vcov <- lav_inspect_vcov(object,
        standardized = TRUE,
        type = type, free_only = FALSE,
        add_labels = FALSE, add_class = FALSE)
      if (joint) {
        return_value <- tmp_vcov[joint_idx, joint_idx, drop = FALSE]
      } else {
        return_value <- tmp_vcov[def_idx, def_idx, drop = FALSE]
      }
    }
  } else {
    # get free parameters
    x <- lav_model_get_parameters(lavmodel, type = "free")

    # bootstrap, Monte Carlo or delta?
    mc_coef <- lav_inspect_mc(object)
    if (!is.null(object@boot$coef)) {
      tmp_boot <- object@boot$coef
      # remove NA rows
      error_idx <- attr(tmp_boot, "error.idx")
      if (length(error_idx) > 0L) {
        tmp_boot <- tmp_boot[-error_idx, , drop = FALSE] # drops attributes
      }
      tmp_boot_def <- apply(tmp_boot, 1L, lavmodel@def.function)
      if (length(def_idx) == 1L) {
        tmp_boot_def <- as.matrix(tmp_boot_def)
      } else {
        tmp_boot_def <- t(tmp_boot_def)
      }
      if (joint) {
        tmp_boot_def <- cbind(tmp_boot, tmp_boot_def)
      }
      return_value <- cov(tmp_boot_def)
    } else if (!is.null(mc_coef)) {
      mc_def <- apply(mc_coef, 1L, lavmodel@def.function)
      if (length(def_idx) == 1L) {
        mc_def <- as.matrix(mc_def)
      } else {
        mc_def <- t(mc_def)
      }
      if (joint) {
        mc_def <- cbind(mc_coef, mc_def)
      }
      nmc <- nrow(mc_def)
      return_value <- cov(mc_def) * (nmc - 1) / nmc
    } else {
      # tmp.vcov
      tmp_vcov <- lav_inspect_vcov(object,
        standardized = FALSE,
        type = type, free_only = TRUE,
        add_labels = FALSE,
        add_class = FALSE)
      # tmp_jac (below) is in the compact (nx.free) space; when ceq.simple.only,
      # tmp_vcov is in the larger 'unco' space, so reduce it to the compact space
      tmp_vcov <- lav_model_vcov_unco_to_free(lavmodel, tmp_vcov)

      # regular delta method
      tmp_jac <- try(lav_func_jacobian_complex(func = lavmodel@def.function,
        x = x), silent = TRUE)
      use_complex <- !inherits(tmp_jac, "try-error")
      if (!use_complex) { # eg. pnorm()
        tmp_jac <- lav_func_jacobian_simple(func = lavmodel@def.function,
          x = x)
      }

      # second-order delta method
      tmp_hess <- NULL
      if (isTRUE(object@Options$se.delta.second.order)) {
        if (use_complex) {
          tmp_hess <- try(lav_func_hessian_complex(
            func = lavmodel@def.function, x = x), silent = TRUE)
          if (inherits(tmp_hess, "try-error")) {
            tmp_hess <- try(lav_func_hessian_simple(
              func = lavmodel@def.function, x = x), silent = TRUE)
          }
        } else {
          tmp_hess <- try(lav_func_hessian_simple(
            func = lavmodel@def.function, x = x), silent = TRUE)
        }
        if (inherits(tmp_hess, "try-error")) {
          lav_msg_warn(gettext(
            "Could not compute the Hessian of the defined parameters;
             falling back to the first-order delta method."))
          tmp_hess <- NULL
        }
      }

      if (joint) {
        # the free block maps the (compact) free parameters to the 'user' free
        # parameters: identity normally, but ceq.simple.K when ceq.simple.only
        # (so the duplicated simple-equality parameters are expanded back)
        if (lavmodel@ceq.simple.only &&
            ncol(lavmodel@ceq.simple.K) == ncol(tmp_jac)) {
          free_block <- lavmodel@ceq.simple.K
        } else {
          free_block <- diag(nrow = ncol(tmp_jac))
        }
        tmp_jac2 <- rbind(free_block, tmp_jac)
        return_value <- tmp_jac2 %*% tmp_vcov %*% t(tmp_jac2)
        if (!is.null(tmp_hess)) {
          # second-order correction: only the def-def block is non-zero
          # (the free part is linear, so its Hessian is zero)
          nfree <- nrow(free_block)
          ndef_1 <- length(tmp_hess)
          correction <- matrix(0, nfree + ndef_1, nfree + ndef_1)
          hv_list <- lapply(tmp_hess, function(h) h %*% tmp_vcov)
          for (i in seq_len(ndef_1)) {
            for (j in i:ndef_1) {
              correction[nfree + i, nfree + j] <-
                0.5 * sum(hv_list[[i]] * t(hv_list[[j]]))
              if (i != j) {
                correction[nfree + j, nfree + i] <-
                  correction[nfree + i, nfree + j]
              }
            }
          }
          return_value <- return_value + correction
        }
      } else {
        return_value <- tmp_jac %*% tmp_vcov %*% t(tmp_jac)
        if (!is.null(tmp_hess)) {
          ndef_1 <- length(tmp_hess)
          correction <- matrix(0, ndef_1, ndef_1)
          hv_list <- lapply(tmp_hess, function(h) h %*% tmp_vcov)
          for (i in seq_len(ndef_1)) {
            for (j in i:ndef_1) {
              correction[i, j] <-
                0.5 * sum(hv_list[[i]] * t(hv_list[[j]]))
              if (i != j) {
                correction[j, i] <- correction[i, j]
              }
            }
          }
          return_value <- return_value + correction
        }
      }
    }
  }

  # labels: the same parameter names as coef()/vcov() (user labels override
  # the lhs-op-rhs default; := rows keep their name) (github issue #504)
  if (add_labels) {
    tmp_names <- lav_pt_labels(lavpartable, type = "user")
    if (joint) {
      tmp_names <- tmp_names[joint_idx]
    } else {
      tmp_names <- tmp_names[def_idx]
    }
    colnames(return_value) <- rownames(return_value) <- tmp_names
  }

  # class
  if (add_class) {
    class(return_value) <- c("lavaan.matrix.symmetric", "matrix")
  }

  return_value
}

lav_inspect_ugamma <- function(object,
    add_labels = FALSE, add_class = FALSE) {

  out <- lav_test_sb(lavobject = object,
    method = "original",
    return_ugamma = TRUE)
  return_value <- out$UGamma

  # labels
  # if (add_labels) {
  # colnames(return.value) <- rownames(return.value) <-
  # }

  # class
  if (add_class) {
    class(return_value) <- c("lavaan.matrix.symmetric", "matrix")
  }

  return_value
}

lav_inspect_u_from_ugamma <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  out <- lav_test_sb(lavobject     = object,
    method        = "original",
    return_u      = TRUE)
  return_value <- out$UfromUGamma

  # labels
  # if (add_labels) {
  # colnames(return.value) <- rownames(return.value) <-
  # }

  # class
  if (add_class) {
    class(return_value) <- c("lavaan.matrix.symmetric", "matrix")
  }

  return_value
}


# Extract a single (estimated) model matrix (by name) from the @GLIST slot,
# per block. Used by the "mm.*" options (e.g. "mm.lambda", "mm.delta"). Note
# that for "delta" this is the scaling matrix, NOT the Delta jacobian (see
# lav_inspect_delta below).
lav_inspect_mm <- function(object, mm_name = "lambda", add_labels = FALSE,
    add_class = FALSE, drop_list_single_group = FALSE) {

  # estimated model matrices, per block
  MM <- lav_inspect_modelmatrices(object, what = "est",
    add_labels = add_labels, add_class = add_class,
    list_by_group = TRUE, drop_list_single_group = FALSE)

  nblocks <- length(MM)
  return_value <- vector("list", length = nblocks)
  names(return_value) <- names(MM)
  for (b in seq_len(nblocks)) {
    if (is.null(MM[[b]][[mm_name]])) {
      lav_msg_stop(gettextf(
        "model matrix \"%s\" is not available for this model", mm_name))
    }
    return_value[[b]] <- MM[[b]][[mm_name]]
  }

  # drop list?
  if (nblocks == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  }

  return_value
}

# Delta (jacobian: d samplestats / d free_parameters)
lav_inspect_delta <- function(object,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  lavmodel    <- object@Model
  lavdata     <- object@Data
  lavpartable <- object@ParTable
  # lavpta      <- object@pta

  return_value <- lav_inspect_delta_internal(lavmodel = lavmodel,
    lavdata = lavdata, lavpartable = lavpartable,
    add_labels = add_labels, add_class = add_class,
    drop_list_single_group = drop_list_single_group)

  return_value
}

lav_inspect_delta_rownames <- function(
    object,
    lavmodel = NULL,
    lavpartable = NULL,
    drop_list_single_group = FALSE,
    add_block = FALSE) { # add the block number (unique names if multilevel)
  if (!is.null(object)) {
    lavmodel    <- object@Model
    lavpartable <- object@ParTable
    lavpta      <- object@pta
    lavdata     <- object@Data
  } else {
    lavdata     <- NULL
    lavpta <- lav_pt_attributes(lavpartable)
  }

  categorical    <- lavmodel@categorical
  correlation    <- lavmodel@correlation
  # Delta-augmented ML mode (free ~*~ scales): full vech layout
  if (correlation && lav_model_delta_free(lavmodel)) {
    correlation <- FALSE
  }
  conditional_x  <- lavmodel@conditional.x
  group_w_free   <- lavmodel@group.w.free
  nvar           <- lavmodel@nvar
  num_idx        <- lavmodel@num.idx
  th_idx         <- lavmodel@th.idx
  nblocks        <- lavmodel@nblocks

  # store names per block, rbind later
  tmp_names <- vector("list", length = nblocks)

  # output is per group
  return_value <- vector("list", lavmodel@ngroups)

  for (g in 1:nblocks) {

    if (conditional_x) {
      ov_names <- lavpta$vnames$ov.nox[[g]]
    } else {
      ov_names <- lavpta$vnames$ov[[g]]
    }
    ov_names_x <- lavpta$vnames$ov.x[[g]]
    nvar <- length(ov_names)


    names_cov <- names_cor <- names_var <- character(0L)
    names_mu <- names_pi <- names_th <- character(0L)
    names_gw <- character(0L)

    # Sigma
    # - if continuous: vech(Sigma)
    # - if categorical: first numeric variances, then
    # tmp <- apply(expand.grid(ov.names, ov.names), 1L,
    #             paste, collapse = "~~")

    # if(categorical) {
    #    names.cor <- tmp[lav_mat_vech_idx(nvar, diagonal = FALSE)]
    #    names.var <- tmp[lav_mat_diag_idx(nvar)[num.idx[[g]]]]
    # } else {
    #    names.cov <- tmp[lav_mat_vech_idx(nvar, diagonal = TRUE)]
    # }

    # NOTE: in 0.6-1, we use the same order, but 'label' in row-wise
    # format (eg x1 ~~ x2 instead of x2 ~~ x1)
    tmp <- matrix(apply(expand.grid(ov_names, ov_names), 1L,
      paste, collapse = "~~"), nrow = nvar)
    if (categorical) {
      names_cor <- lav_mat_vechru(tmp, diagonal = FALSE)
      names_var <- diag(tmp)[num_idx[[g]]]
    } else if (correlation) {
      names_cor <- lav_mat_vechru(tmp, diagonal = FALSE)
      # partial correlation structure: the non-standardized variables
      # keep a variance row (before the off-diagonal elements)
      names_var <- diag(tmp)[num_idx[[g]]]
    } else {
      names_cov <- lav_mat_vechru(tmp, diagonal = TRUE)
    }


    # Mu
    if (!categorical && lavmodel@meanstructure) {
      names_mu <- paste(ov_names, "~1", sep = "")
    }

    # Pi
    if (conditional_x && lavmodel@nexo[g] > 0L) {
      names_pi <- apply(expand.grid(ov_names, ov_names_x), 1L,
        paste, collapse = "~")
      # continuous: the statistics are in
      # vecr(cbind(res.int, res.slopes)) order (all coefficients of y1,
      # then all coefficients of y2, ...), so the intercept labels are
      # interleaved with the slope labels
      if (!categorical) {
        if (lavmodel@meanstructure) {
          names_pi <- unlist(lapply(ov_names, function(v) {
            c(paste0(v, "~1"), paste(v, ov_names_x, sep = "~"))
          }))
          names_mu <- character(0L)
        } else {
          names_pi <- unlist(lapply(ov_names, function(v) {
            paste(v, ov_names_x, sep = "~")
          }))
        }
      }
    }

    # th
    if (categorical) {
      names_th <- lavpta$vnames$th[[g]]
      # interweave numeric intercepts, if any
      if (length(num_idx[[g]]) > 0L) {
        tmp_th <- character(length(th_idx[[g]]))
        tmp_th[th_idx[[g]] > 0] <- names_th
        tmp_th[th_idx[[g]] == 0] <- paste(ov_names[num_idx[[g]]],
          "~1", sep = "")
        names_th <- tmp_th
      }
    }

    # two-level + categorical: see lav_m07_wls_est() for the order
    if (categorical && lavmodel@multilevel) {
      block_w <- ((g - 1L) %/% 2L) * 2L + 1L
      if (g == block_w) {
        # the thresholds (stored in the within part, but they are parameters
        # of the between level), and the means of the within-only variables
        ov_type <- if (conditional_x) "ov.nox" else "ov"
        ov_names_b <- lavpta$vnames[[ov_type]][[g + 1L]]
        ov_names_w <- ov_names[!ov_names %in% ov_names_b]
        if (length(ov_names_w) > 0L) {
          names_mu <- paste(ov_names_w, "~1", sep = "")
        }
      } else {
        names_th <- character(0L)
        names_mu <- paste(ov_names, "~1", sep = "")
        names_cov <- lav_mat_vechru(tmp, diagonal = TRUE)
        names_cor <- names_var <- character(0L)
      }
    }

    # gw
    if (group_w_free) {
      names_gw <- "w"
    }

    tmp_names[[g]] <- c(names_gw,
      names_th, names_mu,
      names_pi,
      names_cov, names_var, names_cor)

    if (add_block && length(tmp_names[[g]]) > 0L) {
      tmp_names[[g]] <- paste0("b", g, ".", tmp_names[[g]])
    }

  } # blocks

  # multilevel?
  if (lavmodel@multilevel) {
    for (g in 1:lavmodel@ngroups) {
      return_value[[g]] <- c(tmp_names[[(g - 1) * 2 + 1]],
        tmp_names[[(g - 1) * 2 + 2]])
    }
  } else {
    return_value <- tmp_names
  }

  # drop list?
  if (lavmodel@ngroups == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (!is.null(lavdata)) {
    if (length(lavdata@group.label) > 0L) {
      names(return_value) <- unlist(lavdata@group.label)
    }
  }

  return_value
}

lav_inspect_delta_internal <- function(
    lavmodel = NULL, lavdata  = NULL,
    lavpartable = NULL,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  return_value <- lav_model_delta(lavmodel)

  if (add_labels) {
    tmp_pnames <- lav_pt_labels(lavpartable, type = "free")
    tmp_rownames  <- lav_inspect_delta_rownames(object = NULL,
      lavmodel = lavmodel, lavpartable = lavpartable,
      drop_list_single_group = FALSE)
  }

  for (g in seq_len(lavmodel@ngroups)) {
    # add labels
    if (add_labels) {
      colnames(return_value[[g]]) <- tmp_pnames
      rownames(return_value[[g]]) <- tmp_rownames[[g]]
    }

    # add class
    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.matrix", "matrix")
    }

  } # ngroups

  # drop list?
  if (lavmodel@ngroups == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(lavdata@group.label) > 0L) {
      names(return_value) <- unlist(lavdata@group.label)
    }
  }

  return_value
}

lav_inspect_zero_cell_tables <-                          # nolint
  function(object, add_labels = FALSE, add_class = FALSE,
            drop_list_single_group = FALSE) {
  # categorical?
  if (!object@Model@categorical) {
    lav_msg_warn(gettext("no categorical variables in fitted model"))
    return(invisible(list()))
  }

  lavdata <- object@Data

  # create 2-way tables
  tmp_table <- lavTables(object, dimension = 2L, output = "data.frame",
    statistic = NULL)

  # select tables with empty cells
  empty_id <- tmp_table$id[which(tmp_table$obs.freq == 0)]


  if (length(empty_id) == 0L) {
    # only when lavInspect() is used, give message
    if (add_class) {
      cat("(There are no tables with empty cells for this fitted model)\n")
    }
    return(invisible(list()))
  }
  lav_tables_cells_format(
      tmp_table[tmp_table$id %in% empty_id, ],
      lavdata = lavdata,
      drop_list_single_group = drop_list_single_group)
}

lav_inspect_coef <- function(object, type = "free",
                                    add_labels = FALSE, add_class = FALSE) {

  if (type == "user" || type == "all") {
    type <- "user"
    idx <- seq_along(object@ParTable$lhs)
  } else if (type == "free") {
    #idx <- which(object@ParTable$free > 0L & !duplicated(object@ParTable$free))
    idx <- which(object@ParTable$free > 0L)
  } else {
    lav_msg_stop(gettextf(
      "%1$s argument must be either %2$s or %3$s",
      "type", "free", "user"))
  }
  tmp_est <- lav_inspect_est(object)
  cof <- tmp_est[idx]

  # labels?
  if (add_labels) {
    names(cof) <- lav_pt_labels(object@ParTable, type = type)
  }

  # class
  if (add_class) {
    class(cof) <- c("lavaan.vector", "numeric")
  }

  cof
}

lav_inspect_npar <- function(object, ceq = FALSE) {

  # free parameters (going to the optimizer)
  npar <- object@Model@nx.free

  # account for equality constraints?
  # note: when ceq.simple.only is TRUE, nx.free already excludes the simple
  # equality constraints (they are absorbed via ceq.simple.K), and the
  # (synthesized) con.jac lives in the larger 'unco' space; subtracting its
  # rank here would double-count the constraints (see lav_model_loglik.R)
  if (ceq && !object@Model@ceq.simple.only &&
      nrow(object@Model@con.jac) > 0L) {
    ceq_idx <- attr(object@Model@con.jac, "ceq.idx")
    if (length(ceq_idx) > 0L) {
      neq <- qr(object@Model@con.jac[ceq_idx, , drop = FALSE])$rank
      npar <- npar - neq
    }
  }
  # lasso/enet penalty terms: the parameters that are held at their target
  if (ceq) {
    npar <- npar - lav_penalty_nheld(object@Model)
  }

  npar
}

lav_inspect_icc <- function(object, add_labels = FALSE,
                                   add_class = FALSE,
                                   drop_list_single_group = FALSE) {

  lavdata <- object@Data
  n_g <- lavdata@ngroups
  return_value <- vector("list", n_g)

  # clustered data?
  if (length(lavdata@cluster) == 0L) {
    lav_msg_stop(gettext(
      "intraclass correlation only available for clustered data"))
  } else if (lavdata@nlevels == 1L) {
    lav_msg_stop(gettext(
      "intraclass correlation only available if the model syntax
       contains levels"))
  }

  if (length(object@h1) == 0L) {
    lav_msg_stop(gettext("h1 slot is not available; refit with h1 = TRUE"))
  }

  # implied statistics
  implied <- object@h1$implied
  if (object@Model@conditional.x && !is.null(implied$res.cov[[1]])) {
    # categorical data: the h1 statistics are conditional on the covariates
    implied <- lav_model_implied_cond2uncond(implied)
  }

  for (g in 1:n_g) {
    sigma_w <- implied$cov[[(g - 1) * lavdata@nlevels + 1]]
    sigma_b <- implied$cov[[(g - 1) * lavdata@nlevels + 2]]

    w_diag <- diag(sigma_w)
    b_diag <- diag(sigma_b)

    return_value[[g]] <- numeric(length(w_diag))

    ov_names_l <- lavdata@ov.names.l[[g]]
    w_idx <- which(ov_names_l[[1]] %in% ov_names_l[[2]])
    w_names <- ov_names_l[[1]][w_idx]
    b_idx <- match(w_names, ov_names_l[[2]])

    return_value[[g]][w_idx] <- b_diag[b_idx] / (w_diag[w_idx] + b_diag[b_idx])

    # label
    if (add_labels) {
      names(return_value[[g]]) <- ov_names_l[[1]]
    }

    # class
    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.vector", "numeric")
    }
  } # g

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

lav_inspect_ranef <- function(object, add_labels = FALSE,
                                     add_class = FALSE,
                                     drop_list_single_group = FALSE) {

  lavdata <- object@Data
  lavsamplestats <- object@SampleStats

  n_g <- lavdata@ngroups
  return_value <- vector("list", n_g)

  # multilevel?
  if (lavdata@nlevels == 1L) {
    lav_msg_stop(gettext(
      "random effects only available for clustered data (in the long format)"))
  }

  # implied statistics
  lavimplied <- object@implied

  for (g in 1:n_g) {

    tmp_lp <- lavdata@Lp[[g]]
    tmp_ylp <- lavsamplestats@YLp[[g]]

    # implied for this group
    group_idx <- (g - 1) * lavdata@nlevels + seq_len(lavdata@nlevels)
    implied_group <- lapply(lavimplied, function(x) x[group_idx])

    # random effects (=random intercepts or cluster means)
    if (lavdata@missing %in% c("ml", "ml.x")) {
      # missing data: posterior means from the E-step, conditioning on
      # ALL the observed data (new in 0.7-1)
      mb_j <- lav_mvn_cl_mi_estep_ranef(
        y1 = lavdata@X[[g]], y2 = tmp_ylp[[2]]$Y2,
        lp = tmp_lp, mp = lavdata@Mp[[g]],
        mu_w = implied_group$mean[[1]],
        sigma_w = implied_group$cov[[1]],
        mu_b = implied_group$mean[[2]],
        sigma_b = implied_group$cov[[2]],
        se = FALSE)
    } else {
      out <- lav_mvn_cl_implied22l(lp = tmp_lp, implied = implied_group)
      mb_j <- lav_mvn_cl_em_estep_ranef(ylp = tmp_ylp, lp = tmp_lp,
        sigma_w = out$sigma_w, sigma_b = out$sigma_b,
        sigma_zz = out$sigma_zz, sigma_yz = out$sigma_yz,
        mu_z = out$mu_z, mu_w = out$mu_w, mu_b = out$mu_b,
        se = FALSE)
    }
    return_value[[g]] <- mb_j

    ov_names_l <- lavdata@ov.names.l[[g]]

    # label
    if (add_labels) {
      colnames(return_value[[g]]) <- ov_names_l[[1]]
    }

    # class
    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.matrix", "matrix")

    }
  } # g

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

# casewise loglikelihood contributions
lav_inspect_loglik_casewise <- function(object, log_1 = TRUE,
    add_labels = FALSE, add_class = FALSE, drop_list_single_group = FALSE) {

  lavdata <- object@Data
  lavsamplestats <- object@SampleStats
  lavimplied <- object@implied
  lavoptions <- object@Options

  n_g <- lavdata@ngroups
  return_value <- vector("list", n_g)

  # multilevel?
  if (lavdata@nlevels > 1L) {
    lav_msg_stop(gettext("casewise (log)likelihoods contributions
     not yet available for clustered data"))
  }

  # estimator ML?
  if (object@Options$estimator != "ML") {
    lav_msg_stop(gettextf("casewise (log)likelihoods contributions
     only available for estimator = %s",
    dQuote("ML")))
  }

  for (g in 1:n_g) {

    if (lavsamplestats@missing.flag && lavoptions$conditional.x) {
      # remove the part that is explained by the covariates
      return_value[[g]] <-
        lav_mvn_mi_llik_casewise(
          y = lavdata@X[[g]] -
            tcrossprod(lavdata@eXo[[g]], lavimplied$res.slopes[[g]]),
          wt = lavdata@weights[[g]],
          mu = lavimplied$res.int[[g]],
          sigma_1 = lavimplied$res.cov[[g]])
    } else if (lavsamplestats@missing.flag) {
      return_value[[g]] <-
        lav_mvn_mi_llik_casewise(y = lavdata@X[[g]],
          wt = lavdata@weights[[g]],
          mu = lavimplied$mean[[g]],
          sigma_1 = lavimplied$cov[[g]],
          x_idx  = lavsamplestats@x.idx[[g]])
    } else { # single-level, complete data
      if (lavoptions$conditional.x) {
        return_value[[g]] <- lav_mvreg_loglik_data(
          y          = lavdata@X[[g]],
          exo        = lavdata@eXo[[g]],
          res_int    = lavimplied$res.int[[g]],
          res_slopes = lavimplied$res.slopes[[g]],
          res_cov    = lavimplied$res.cov[[g]],
          casewise   = TRUE)
        if (!is.null(lavdata@weights[[g]])) {
          return_value[[g]] <- lavdata@weights[[g]] * return_value[[g]]
        }

      } else {

        if (object@Model@meanstructure) {
          tmp_mean <- lavimplied$mean[[g]]
        } else {
          tmp_mean <- lavsamplestats@mean[[g]]
        }
        return_value[[g]] <-
          lav_mvn_loglik_data(y = lavdata@X[[g]],
            wt = lavdata@weights[[g]],
            mu = tmp_mean,
            sigma_1 = lavimplied$cov[[g]],
            x_idx = lavsamplestats@x.idx[[g]],
            casewise = TRUE)
      }
    } # single-level, complete data

    # log. = FALSE?
    if (!log_1) {
      return_value[[g]] <- exp(return_value[[g]])
    }

    # label
    # if(add_labels) {
    # }

    # class
    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.vector", "numeric")

    }

  } # g

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

# Mahalanobis distances for factor scores or casewise residuals
# type = "lv" -> factor scores
# type = "resid" -> casewise residuals
#
# we always use Bartlett factor scores (see Yuan & Hayashi 2010)
# (this has no impact on the m-distances for the factor scores,
#  and only a very slight impact on the m-distances for the casewise
#  residuals; but asymptotically, only when we use Bartlett factor
#  scores are the 'true scores' (=LAMBDA %*% FS) orthogonal to the
#  casewise residuals)
lav_inspect_mdist2 <- function(object, type = "resid", squared = TRUE,
                                      add_labels = FALSE, add_class = FALSE,
                                      drop_list_single_group = FALSE) {

  lavdata <- object@Data
  n_g <- lavdata@ngroups

  if (object@Model@categorical) {
    # ordered categorical (or mixed) data: the expected M-distances of the
    # latent responses, obtained by Monte Carlo integration (Mansolf &
    # Reise, 2017); note that here the expected distance E[d] is not the
    # square root of the expected squared distance E[d^2], so both are
    # computed directly
    out <- lav_predict_mdist_cat(lavobject = object, type = type,
      method = "ML") # = Bartlett
    if (squared) {
      return_value <- lapply(out, "[[", "d2")
    } else {
      return_value <- lapply(out, "[[", "d")
    }
  } else {
    # lavPredict()
    out <- lavPredict(object, type = type, method = "ML", # = Bartlett
      label = FALSE, fsm = TRUE, mdist = TRUE,
      se = "none", acov = "none")
    return_value <- attr(out, "mdist")

    # squared?
    if (!squared) {
      return_value <- lapply(return_value, sqrt)
    }
  }

  for (g in seq_len(n_g)) {
    # labels?
    # if(add_labels) {
    # }

    # class
    if (add_class) {
      class(return_value[[g]]) <- c("lavaan.vector", "numeric")
    }
  } # g

  if (n_g == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else {
    if (length(object@Data@group.label) > 0L) {
      names(return_value) <- unlist(object@Data@group.label)
    }
  }

  return_value
}

# N versus N-1 (or N versus N-G in the multiple group setting)
# Changed 0.5-15: suggestion by Mark Seeto
lav_inspect_ntotal <- function(object) {
  if (object@Options$estimator %in% c("ML", "PML", "FML", "catML") &&
    object@Options$likelihood %in% c("default", "normal")) {
    n <- object@SampleStats@ntotal
  } else if (lav_samp_mplus_cat(object@SampleStats)) {
    # Mplus + categorical data: always N
    n <- object@SampleStats@ntotal
  } else {
    n <- object@SampleStats@ntotal - object@SampleStats@ngroups
  }

  n
}

lav_inspect_iv <- function(object, drop_list_single_group = FALSE) {

  if (is.null(object@internal$eqs)) {
    lav_msg_stop(gettext("no equations/ivs found"))
  }
  lavmodel <- object@Model
  lavdata <- object@Data

  # grab equations
  iv_list <- object@internal$eqs

  # nblocks
  nblocks <- object@pta$nblocks

  table <- vector("list", length = nblocks)
  for (b in seq_len(nblocks)) {
    eqs <- iv_list[[b]]
    lhs <- sapply(eqs, "[[", "lhs")
    rhs <- sapply(lapply(eqs, "[[", "rhs"), paste, collapse = " + ")
    lhs_new <- sapply(eqs, "[[", "lhs_new")
    rhs_new <- sapply(lapply(eqs, "[[", "rhs_new"), paste, collapse = " + ")
    iv <- sapply(lapply(eqs, "[[", "iv"), paste, collapse = ", ")
    type <- sapply(eqs, "[[", "iv_type")
    table[[b]] <- data.frame(
      lhs = lhs, rhs = rhs,
      lhs.new = lhs_new, rhs.new = rhs_new, type = type, instruments = iv
    )
    class(table[[b]]) <- c("lavaan.data.frame", "data.frame")
  }

  # return value
  return_value <- table

  # drop list?
  if (lavmodel@ngroups == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (!is.null(lavdata)) {
    if (length(lavdata@group.label) > 0L) {
      names(return_value) <- unlist(lavdata@group.label)
    }
  }

  return_value
}

lav_inspect_eqs <- function(object, drop_list_single_group = FALSE) {

  if (is.null(object@internal$eqs)) {
    lav_msg_stop(gettext("no equations/ivs found"))
  }
  lavmodel <- object@Model
  lavdata <- object@Data

  # grab equations
  eqs <- object@internal$eqs

  # return value
  return_value <- eqs

  # drop list?
  if (lavmodel@ngroups == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (!is.null(lavdata)) {
    if (length(lavdata@group.label) > 0L) {
      names(return_value) <- unlist(lavdata@group.label)
    }
  }

  return_value
}

lav_inspect_sargan <- function(object, drop_list_single_group = FALSE) {

  if (is.null(object@internal$eqs)) {
    lav_msg_stop(gettext("no equations/ivs found"))
  }
  lavmodel <- object@Model
  lavdata <- object@Data

  # grab equations
  iv_list <- object@internal$eqs

  # decide which overidentification test to report:
  #  - categorical (polychoric) data: the classical Sargan test is not valid
  #    for polychoric correlations, so report only the robust Browne
  #    residual-based (RLS) test (computed with the polychoric ACOV)
  #  - continuous data with the default test (browne.residual.nt): report only
  #    the classical Sargan test
  #  - continuous data where the user switched to test = browne.residual.adf:
  #    report only the (distribution-free) Browne residual-based test
  # see lav_sem_miiv_browne_test()
  test <- object@Options$test
  show_browne <- lavmodel@categorical ||
    any(grepl("browne.residual.adf", test, fixed = TRUE))

  # nblocks
  nblocks <- object@pta$nblocks

  # multiple-comparison adjustment for the per-equation Sargan p-values
  # (applied within each block, over the overidentified equations)
  adjust <- object@Options$estimator.args[["iv_sargan_adjust"]]
  if (is.null(adjust)) {
    adjust <- "none"
  }

  # k-class estimators (LIML/FULLER): the classic Sargan statistic is
  # replaced by the Anderson-Rubin likelihood-ratio statistic N log(lambda);
  # label the columns accordingly
  iv_method <- object@Options$estimator.args[["iv_method"]]
  if (is.null(iv_method)) {
    iv_method <- "2SLS"
  }
  classic_lab <- if (toupper(iv_method) %in% c("LIML", "FULLER")) {
    "lr"
  } else {
    "sargan"
  }

  # helper to pull a named element from a per-equation test vector (the
  # 'browne' slot may be absent in objects fitted by older versions)
  pull <- function(eqs, slot, what) {
    sapply(seq_along(eqs), function(x) {
      v <- eqs[[x]][[slot]]
      if (is.null(v)) as.numeric(NA) else v[what]
    })
  }

  table <- vector("list", length = nblocks)
  for (b in seq_len(nblocks)) {
    eqs <- iv_list[[b]]
    lhs <- sapply(eqs, "[[", "lhs")
    rhs <- sapply(lapply(eqs, "[[", "rhs"), paste, collapse = " + ")
    sargan_stat <- pull(eqs, "sargan", "stat")
    sargan_df <- pull(eqs, "sargan", "df")
    sargan_pvalue <- pull(eqs, "sargan", "pvalue")
    browne_stat <- pull(eqs, "browne", "stat")
    browne_pvalue <- pull(eqs, "browne", "pvalue")
    if (show_browne) {
      table[[b]] <- data.frame(
        lhs = lhs, rhs = rhs,
        df = sargan_df,
        browne.stat = browne_stat, browne.pval = browne_pvalue
      )
    } else {
      table[[b]] <- data.frame(
        lhs = lhs, rhs = rhs,
        df = sargan_df,
        stat = sargan_stat, pval = sargan_pvalue
      )
      names(table[[b]])[4:5] <- paste(classic_lab, c("stat", "pval"),
        sep = ".")
    }

    # remove rows for which the test was not computed (just-identified
    # equations, where the statistic is NA)
    na_idx <- which(is.na(sargan_stat) & is.na(browne_stat))
    if (length(na_idx) > 0L) {
      table[[b]] <- table[[b]][-na_idx, , drop = FALSE]
    }

    # adjusted p-values over the (overidentified) equations in this block,
    # applied to the p-values of the reported test
    if (adjust != "none" && nrow(table[[b]]) > 0L) {
      if (show_browne) {
        table[[b]]$browne.pval.adj <- stats::p.adjust(
          table[[b]]$browne.pval, method = adjust)
      } else {
        pval_col <- paste0(classic_lab, ".pval")
        table[[b]][[paste0(pval_col, ".adj")]] <- stats::p.adjust(
          table[[b]][[pval_col]], method = adjust)
      }
    }

    class(table[[b]]) <- c("lavaan.data.frame", "data.frame")
  }

  # return value
  return_value <- table

  # drop list?
  if (lavmodel@ngroups == 1L && drop_list_single_group) {
    return_value <- return_value[[1]]
  } else if (!is.null(lavdata)) {
    if (length(lavdata@group.label) > 0L) {
      names(return_value) <- unlist(lavdata@group.label)
    }
  }

  return_value
}

# the results of the random-start runs (rstarts > 0): one element per run,
# holding the final free parameter vector of that run, with the attributes
# "converged", "fx" (the discrepancy function value at the solution),
# "start" (the random starting values that were used) and "iterations";
# a run that failed with an error becomes an all-NA vector with
# converged = FALSE and the error message in the "error" attribute
lav_inspect_rstarts <- function(object, add_labels = FALSE,
                                add_class = FALSE) {

  x_rstarts <- object@optim$x.rstarts
  if (is.null(x_rstarts)) {
    lav_msg_stop(gettext(
      "no random-start results are available; refit with rstarts > 0."))
  }

  # free parameter labels
  if (add_labels) {
    par_names <- lav_pt_labels(object@ParTable, type = "free")
  }

  npar <- length(object@optim$x)
  return_value <- vector("list", length(x_rstarts))
  for (i in seq_along(x_rstarts)) {
    x_i <- x_rstarts[[i]]
    if (inherits(x_i, "try-error")) {
      out <- rep(as.numeric(NA), npar)
      attr(out, "converged") <- FALSE
      attr(out, "fx") <- as.numeric(NA)
      attr(out, "start") <- rep(as.numeric(NA), npar)
      attr(out, "iterations") <- 0L
      attr(out, "error") <- as.character(x_i)
    } else {
      out <- as.numeric(x_i)
      attr(out, "converged") <- isTRUE(attr(x_i, "converged"))
      attr(out, "fx") <- as.numeric(attr(x_i, "fx"))[1]
      attr(out, "start") <- as.numeric(attr(x_i, "start"))
      attr(out, "iterations") <- as.integer(attr(x_i, "iterations"))
    }
    if (add_labels && length(out) == length(par_names)) {
      names(out) <- par_names
      if (length(attr(out, "start")) == length(par_names)) {
        names(attr(out, "start")) <- par_names
      }
    }
    if (add_class) {
      class(out) <- c("lavaan.vector", "numeric")
    }
    return_value[[i]] <- out
  }

  return_value
}
