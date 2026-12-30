lav_step03_data <- function(slot_data = NULL,
                                   lavoptions = NULL,
                                   ov_names = NULL,
                                   ov_names_y = NULL,
                                   group = NULL,
                                   data = NULL,
                                   cluster = NULL,
                                   ov_names_x = NULL,
                                   ov_names_l = NULL,
                                   ov_names_l_condx = NULL,
                                   ov_names_aux = NULL,
                                   ov_names_dv = NULL,
                                   ordered = NULL,
                                   sampling_weights = NULL,
                                   sampling_weights_cluster = NULL,
                                   sample_cov = NULL,
                                   sample_mean = NULL,
                                   sample_th = NULL,
                                   sample_nobs = NULL,
                                   slot_par_table = NULL,
                                   ngroups = NULL,
                                   dotdotdot = NULL,
                                   flat_model = NULL,
                                   model = NULL,
                                   nacov = NULL,
                                   wls_v = NULL,
                                   slot_sample_stats = NULL) {
  # # # # # # # # # # #
  # #  3. lavdata  # #
  # # # # # # # # # # #

  # if slot_data not null
  #   copy slot_data to lavdata
  # else
  #   create lavdata via function lav_lavdata, setting ov.names to ov.names.y
  #     if lavoptions$conditional.x
  # if lavdata$data.type is "none"
  #   set lavoptions$do.fit to FALSE
  #   if flat_model$est not null set lavoptions$start to "est", else set
  #     it to "simple"
  #   set lavoptions$se and lavoptions$test to "none"
  # else
  #   if lavdata$data.type is "moment"
  #     if estimator one of MLM, MLMV, MLR, ULSM, ULSMV, ULSMVS and NACOV
  #       is NULL: *** error ***
  #     if estimator one of WLS, WLSM, WLSMV, WLSMVS, DWLS and wls_v is
  #       NULL: *** error ***
  #     if lavoptions$se = bootstrap: *** error ***
  # if slotPartable not NULL and model is lavaan-object, check equality
  #   ngroups and lavdata$ngroups
  #                                       --> *** error *** if not

  if (!is.null(slot_data)) {
    lavdata <- slot_data
  } else {
    if (lav_verbose()) {
      cat("lavdata            ...")
    }
    # FIXME: ov.names should always contain both y and x!
    tmp_ov_names <- if (lavoptions$conditional.x) {
      ov_names_y
    } else {
      ov_names
    }
    # multilevel + conditional.x: per level, the 'y' variables come first,
    # followed by the covariates of this level; this is the order of the
    # variables in the (unconditional) moments that are constructed from
    # the conditional model-implied statistics (see
    # lav_model_implied_cond2uncond()), and the sample statistics, the h1
    # moments and the two-level kernels must use the same order; note: a
    # covariate that is part of both levels is not a covariate here (it is
    # decomposed, just like the 'y' variables), and it comes after the
    # other 'y' variables, as in the model matrices (see
    # lav_pt_vnames_condx_2l())
    if (lavoptions$conditional.x && length(ov_names_l) > 0L &&
        length(ov_names_l[[1]]) > 1L) {
      for (g in seq_along(ov_names_l)) {
        for (l in seq_along(ov_names_l[[g]])) {
          tmp <- unlist(ov_names_l_condx[[g]][[l]], use.names = FALSE)
          if (setequal(tmp, ov_names_l[[g]][[l]])) {
            ov_names_l[[g]][[l]] <- tmp
          }
        }
        # the two-level kernels assume that the variables of the first level
        # have the same order in the data: rearrange them, without changing
        # the positions of the variables that are only part of level 2
        tmp_ov_names <- lav_step03_data_reorder(
          tmp_ov_names, ov_names_l[[g]][[1]], g
        )
        ov_names_x <- lav_step03_data_reorder(
          ov_names_x, ov_names_l[[g]][[1]], g
        )
      }
    }
    lavdata <- lav_lavdata(
      data = data,
      group = group,
      cluster = cluster,
      ov_names = tmp_ov_names,
      ov_names_x = ov_names_x,
      ov_names_l = ov_names_l,
      ov_names_aux = ov_names_aux,
      ov_names_dv = ov_names_dv,
      ordered = ordered,
      sampling_weights = sampling_weights,
      sampling_weights_cluster = sampling_weights_cluster,
      sample_cov = sample_cov,
      sample_mean = sample_mean,
      sample_th = sample_th,
      sample_nobs = sample_nobs,
      lavoptions = lavoptions
    )

    if (lav_verbose()) {
      cat(" done.\n")
    }
  }
  # what have we learned from the data?
  if (lavdata@data.type == "none") {
    lavoptions$do.fit <- FALSE
    # check if 'model' was a fitted parameter table
    lavoptions$start <- ifelse(is.null(flat_model$est), "simple", "est")
    lavoptions$se <- "none"
    lavoptions$test <- "none"
  } else if (lavdata@data.type == "moment") {
    # check user-specified options first
    if (!is.null(dotdotdot$estimator)) {
      if (is.list(dotdotdot$estimator)) {
        estimator <- toupper(dotdotdot$estimator[[1]])
      } else {
        estimator <- toupper(dotdotdot$estimator)
      }
      if (any(estimator == c(
        "MLM", "MLMV", "MLR", "MLR",
        "ULSM", "ULSMV", "ULSMVS"
      )) &&
        is.null(nacov)) {
        lav_msg_stop(gettextf(
          "estimator %s requires full data or user-provided NACOV", estimator))
      } else if (any(estimator == c(
        "WLS", "WLSM", "WLSMV",
        "WLSMVS", "DWLS"
      )) &&
        is.null(wls_v)) {
        lav_msg_stop(gettextf(
          "estimator %s requires full data or user-provided wls_v and NACOV",
          estimator))
      }
    }
    # catch here some options that will not work with moments
    if (lavoptions$se == "bootstrap") {
      lav_msg_stop(gettext("bootstrapping requires full data"))
    }
    # robust (sandwich) standard errors need the raw-data Gamma/NACOV;
    # robust.sem/robust.sem.nt can be rescued by a user-provided NACOV=,
    # but robust.huber.white/first.order need the casewise scores (raw data)
    # (the NACOV may also be available in a sample statistics slot that was
    #  passed on from a fitted object, eg when the model is extended for the
    #  modification indices or the score test)
    nacov_flag <- !is.null(nacov) ||
      (!is.null(slot_sample_stats) &&
       length(slot_sample_stats@NACOV) > 0L &&
       !any(vapply(slot_sample_stats@NACOV, is.null, logical(1L))))
    # se = "robust.sem.nt" for the least-squares estimators (the default
    # for continuous ULS): the normal-theory Gamma only needs the sample
    # moments, and is computed in lav_samp_from_moments()
    nt_moments_flag <- lavoptions$se == "robust.sem.nt" &&
      !isTRUE(lavoptions$.categorical) &&
      toupper(lavoptions$estimator) %in% c("WLS", "DWLS", "ULS", "DLS")
    if (any(lavoptions$se == c("robust.sem", "robust.sem.nt")) &&
      !nacov_flag && !nt_moments_flag) {
      if (lavoptions$se == "robust.sem.nt") {
        lav_msg_stop(gettextf(
          "se = %s requires full data or a user-provided NACOV= argument
          for this estimator.", dQuote(lavoptions$se)))
      }
      lav_msg_stop(gettextf(
        "se = %s requires full data or a user-provided NACOV= argument.",
        dQuote(lavoptions$se)))
    } else if (any(lavoptions$se == c("robust.huber.white", "first.order"))) {
      lav_msg_stop(gettextf(
        "se = %s requires full data.", dQuote(lavoptions$se)))
    }
    # more needed?
  }
  # raw data that was standardized beforehand (all continuous variables in
  # the model, including the exogenous x, have unit variance; product terms
  # do not count), but the user did not say whether a correlation structure
  # is intended: note, as for a correlation matrix given as sample_cov (an
  # explicit correlation = FALSE silences this); the variances in the
  # variable table are pooled over groups/levels and use the n - 1
  # denominator (as scale() does); a 1/n denominator is also accepted
  # (issue #655)
  if (is.null(slot_data) && lavdata@data.type == "full" &&
      is.null(dotdotdot$correlation) && !isTRUE(lavoptions$correlation) &&
      !isTRUE(lavoptions$std.ov) && !lavoptions$.categorical &&
      tolower(lavoptions$estimator) != "catml") {
    ov <- lavdata@ov
    num_idx <- which(ov$type == "numeric" &
                     !grepl(":", ov$name, fixed = TRUE))
    if (length(num_idx) > 1L) {
      ov_var <- ov$var[num_idx]
      ov_n <- ov$nobs[num_idx]
      unit_var <- is.finite(ov_var) & ov_n > 1L &
        (abs(ov_var - 1) < 1e-04 |
         abs(ov_var * (ov_n - 1) / ov_n - 1) < 1e-04)
      if (all(unit_var)) {
        lav_msg_note(gettext(
          "The observed variables appear to be standardized (all variances
           are 1), but the correlation= argument was not specified. If the
           intention is to analyze a correlation structure, use
           correlation = TRUE. To analyze the standardized variables as
           ordinary (covariance) data (and to remove this note), set
           correlation = FALSE explicitly."))
      }
    }
  }
  # sanity check
  if (!is.null(slot_par_table) || inherits(model, "lavaan")) {
    if (ngroups != lavdata@ngroups) {
      lav_msg_stop(gettext(
        "mismatch between number of groups in data
        and number of groups in model."))
    }
  }
  # correlation structures + categorical data: the all-ordered case runs
  # through the usual (D)WLS/PML machinery (where the fitted moments are
  # already correlations, so correlation = TRUE is redundant but harmless),
  # but a continuous non-exogenous variable cannot be handled (the
  # categorical machinery has no scale parameters for it)
  if (isTRUE(lavoptions$correlation) &&
      any(lavdata@ov$type == "ordered") &&
      any(lavdata@ov$type == "numeric" & lavdata@ov$exo == 0L)) {
    lav_msg_stop(gettext(
      "correlation structures with mixed ordered and continuous
      (endogenous) variables are not supported (yet)."))
  }
  # continuous data + missing = "pairwise" + ML/GLS estimators: the
  # (pairwise-complete) sample moments can be fitted, but there is no
  # suitable asymptotic covariance matrix (Gamma) of these moments, and the
  # casewise scores contain missing values; the robust/sandwich standard
  # errors and the scaled/residual-based test statistics are therefore not
  # available (before 0.7-3, these failed deep inside with a cryptic error).
  # Without any missing values, pairwise deletion is listwise deletion, and
  # everything is available; the (D)WLS/ULS family uses the Gamma of the
  # pairwise-complete moments (as it always has)
  if (lavdata@data.type == "full" &&
      !any(lavdata@ov$type == "ordered") && lavdata@nlevels == 1L &&
      any(lavoptions$missing == c("pairwise", "available.cases")) &&
      lav_options_estimatorgroup(lavoptions$estimator) %in% c("ML", "GLS") &&
      !lav_data_complete(lavdata)) {
    se_ok <- c("none", "standard", "bootstrap")
    test_ok <- c(
      "none", "standard", "bollen.stine",
      "browne.residual.nt", "browne.residual.nt.model"
    )
    if (!lavoptions$se %in% se_ok || !all(lavoptions$test %in% test_ok)) {
      lav_msg_stop(gettextf(
        "robust standard errors and scaled or residual-based test statistics
         are not available for the ML/GLS estimators when the (continuous)
         data contain missing values and missing = %1$s; use missing = %2$s,
         or request se = %3$s and test = %3$s.",
        dQuote(lavoptions$missing), dQuote("ml"), dQuote("standard")))
    }
  }
  if (lav_verbose()) {
    print(lavdata)
  }
  if (lav_debug()) {
    print(str(lavdata))
  }
  # if lavdata@nlevels > 1L, adapt start option (for now)
  # until we figure out how to handle groups+blocks
  # if(lavdata@nlevels > 1L) {
  #   lavoptions$start <- "simple"
  # }

  # alignment of a confirmatory model needs more than one group
  if (!is.null(lavoptions$alignment) && lavoptions$alignment != "none" &&
      lavdata@ngroups < 2L) {
    lav_msg_stop(gettext("alignment requires a multiple-group model."))
  }

  # multiple-group agreement rotation (rotation.args$mg_agreement): the
  # "bordered" rotation standard errors border the information matrix with
  # the per-group rotation constraints, which the joint (agreement) rotation
  # does not satisfy; use the delta method (the numerical jacobian of the
  # full rotation map) instead. Decided here, as soon as the number of
  # groups is known, because step 13 must then compute the unrotated vcov
  if (lavdata@ngroups > 1L &&
      lavoptions$rotation != "none" &&
      isTRUE(lavoptions$rotation.args$mg_agreement) &&
      !("loadings" %in% lavoptions$group.equal) &&
      lavoptions$rotation.se == "bordered") {
    lavoptions$rotation.se <- "delta"
  }

  list(
    lavdata    = lavdata,
    lavoptions = lavoptions
  )
}

# rearrange the elements of x (or x[[g]], if x is a list with an element for
# each group) that are part of 'target', so that they have the same order as
# in 'target'; the positions of all the other elements do not change
lav_step03_data_reorder <- function(x, target, g = 1L) {
  reorder_names <- function(v) {
    pos <- which(v %in% target)
    v[pos] <- target[target %in% v]
    v
  }
  if (!is.list(x)) {
    x <- reorder_names(x)
  } else if (g <= length(x)) {
    x[[g]] <- reorder_names(x[[g]])
  }
  x
}
