# sam: fit a SEM in two (or more) steps: Structural After Measurement
#
# sam_method = "local"  : compute (corrected) VETA/EETA per block, and use
#                         these summary statistics to fit the structural part
# sam_method = "global" : fix the measurement parameters, and estimate the
#                         structural parameters in the full (joint) model
# sam_method = "fsr"    : naive (uncorrected) factor score regression
# sam_method = "cfsr"   : Croon-corrected factor score regression

sam <- function(model = NULL,
                data = NULL,
                aux = NULL,
                cmd = "sem",
                se = "default",
                mm_list = NULL,
                mm_args = list(bounds = "wide.zerovar"),
                struc_args = list(estimator = "ML"),
                sam_method = "local", # or "global", or "fsr", or "cfsr"
                ..., # common options
                local_options = list(
                  m_method = "ML", # mapping matrix
                  lambda_correction = TRUE,
                  lambda1_floor = "debias", # or "classic", or a number
                  lambda2_floor = "debias", # or "classic", or a number
                  alpha_correction = 0L, # 0 -> (N-1)
                  twolevel_method = "h1",
                  gamma_eta = "casewise", # or "additive" (lv interactions)
                  lv_int_cov = TRUE, # product term ~~ endogenous variables
                  bias_correction = "none" # or "plugin"
                ),
                # h1, anova, mean
                global_options = list(), # not used for now
                bootstrap = list(R = 1000L, type = "ordinary",
                                      show_progress = FALSE),
                output = "lavaan",
                bootstrap_args = bootstrap,
                # join the (default) measurement blocks that are connected
                # by (in)equality constraints? (FALSE = before 0.7-4)
                mm_join_constraints = TRUE) {
  # capture the user's call; it is stored in the @call slot of the returned
  # object (if output = "lavaan"), so that update() and getCall() work
  mc <- match.call()
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, TRUE)

  # cluster (level-2) sampling weights: not supported (yet)
  if (!is.null(dotdotdot$sampling_weights_cluster) ||
      !is.null(dotdotdot$sampling.weights.cluster)) {
    lav_msg_stop(gettext(
      "sampling_weights_cluster is not supported by sam() (yet)."))
  }

  # auxiliary variables: forward via dotdotdot, so they reach the
  # underlying measurement-block (and structural) lavaan() calls
  if (!is.null(aux)) {
    dotdotdot$aux <- aux
  }

  # "bootstrap" is the new way to specify arguments, replacing bootstrap_args
  if (!missing(bootstrap_args)) {
    lav_msg_warn(gettext(
      "'bootstrap_args' is deprecated; please use 'bootstrap' instead."))
    bootstrap <- bootstrap_args
  }
  # plugin compatibility with sem()/cfa(): bootstrap = <number of draws>
  if (!is.list(bootstrap) && is.numeric(bootstrap) &&
      length(bootstrap) == 1L && is.finite(bootstrap)) {
    bootstrap <- list(R = as.integer(bootstrap))
  }
  if (!is.list(bootstrap)) {
    lav_msg_stop(gettext(
      "the bootstrap= argument must be a list (eg list(R = 1000L)) or a
       single number (the number of bootstrap draws)."))
  }
  # the options for the structural part: canonical names and values (aliases
  # such as scaled_test = "rls", estimator = "ml"), as lavaan() would store
  # them; see lav_sam_struc_args_canonical(). (Assigning to the formal
  # makes missing() FALSE from here on: record it first, for the re-entry
  # with a stored sam object below.)
  struc_args_missing <- missing(struc_args)
  struc_args <- lav_sam_struc_args_canonical(struc_args)

  # check model= argument
  has_sam_object_flag <- FALSE
  if (inherits(model, "lavaan") && !is.null(model@internal$sam.method)) {
    has_sam_object_flag <- TRUE
  }

  # check sam_method
  # (keep track of a missing sam_method argument *before* we touch it:
  #  missing() is no longer reliable after an assignment; needed if model=
  #  is a stored sam object)
  sam_method_missing <- missing(sam_method)
  sam_method <- tolower(sam_method)
  if (!sam_method %in% c("local", "global", "fsr", "cfsr")) {
    lav_msg_stop(gettextf(
      "unknown option for sam_method: [%s]; available options are
       local, global, fsr and cfsr.", sam_method))
  }

  # ------------- handling of warn/debug/verbose switches ----------
  if (length(dotdotdot) > 0L) {
    if (!is.null(dotdotdot$debug)) {
     current_debug <- lav_debug()
      if (lav_debug(dotdotdot$debug))
        on.exit(lav_debug(current_debug), TRUE)
      dotdotdot$debug <- NULL
      if (lav_debug()) {
        dotdotdot$warn <- TRUE       # force warnings if debug
        dotdotdot$verbose <- TRUE    # force verbose if debug
      }
    }
    if (!is.null(dotdotdot$warn)) {
      current_warn <- lav_warn()
      if (lav_warn(dotdotdot$warn))
        on.exit(lav_warn(current_warn), TRUE)
      dotdotdot$warn <- NULL
    }
    if (!is.null(dotdotdot$verbose)) {
      current_verbose <- lav_verbose()
      if (lav_verbose(dotdotdot$verbose))
        on.exit(lav_verbose(current_verbose), TRUE)
      dotdotdot$verbose <- NULL
    }
  } # length(dotdotdot) > 0L

  # check output= argument
  output <- tolower(output)
  if (!output %in% c("list", "list.step1.only", "lavaan")) {
    lav_msg_stop(gettext(
      "output should be \"lavaan\", \"list\" or \"list.step1.only\"."))
  }

  # check se= argument
  # (keep track of a missing se argument *before* we touch it)
  se_missing <- missing(se)
  # se = "default": the standard errors of the local approach (se = "local")
  # whenever they are available; if not, a fall back is used:
  # - se = "local.nt" if only summary statistics are provided (no raw data,
  #   no NACOV)
  # - se = "twostep" if sam_method = "global", or in a setting where
  #   Gamma.eta is not available (yet); see lav_sam_se_local_flag()
  se <- tolower(se)
  se_default_flag <- (se == "default")
  if (se_default_flag && !has_sam_object_flag) {
    if (sam_method == "global") {
      se <- "twostep"
    } else if (is.null(data) && is.null(dotdotdot$NACOV) &&
               is.null(dotdotdot$nacov)) {
      se <- "local.nt"
    } else {
      se <- "local"
    }
  }
  if (!se_missing && !se_default_flag) {
    # aliases
    if (se %in% c("two-step", "two_step", "two.step")) {
      se <- "twostep"
    } else if (se %in% c("two-step-robust", "two-step.robust",
                        "two_step_robust", "two.step.robust",
                        "twostep.robust")) {
      se <- "twostep.robust"
    } else if (se %in% c("twostep.hw", "twostep.huber.white",
                         "two-step.huber.white", "two.step.huber.white",
                         "twostep.huber-white")) {
      se <- "twostep.huber.white"
    } else if (se %in% c("ij", "local")) {
      se <- "local"
    } else if (se %in% c("robust", "robust.sem", "robust.huber.white",
                         "robust.cluster", "robust.cluster.sem")) {
      # plugin compatibility with sem()/cfa(): map the robust se= variants
      # to the SAM analogue (the robust two-step correction); clustering is
      # picked up automatically when cluster= is set
      lav_msg_note(gettextf(
        "se = \"%s\" is not a sam() option; using the SAM analogue
         se = \"twostep.robust\" instead.", se))
      se <- "twostep.robust"
    }
    # check if valid
    if (!se %in% c("standard", "naive", "twostep", "local", "local.nt",
                   "twostep.robust", "twostep.huber.white",
                   "bootstrap", "none")) {
      lav_msg_stop(gettextf(
        "invalid se= argument (%1$s) for sam(); valid options are %2$s.",
        se,
        lav_msg_view(c("default", "local", "local.nt",
                       "twostep", "twostep.robust", "twostep.huber.white",
                       "naive", "standard", "bootstrap", "none"),
                     log_sep = "or")))
    }
    # check for local
    if (se %in% c("local", "local.nt")) {
      if (!sam_method %in% c("local", "fsr", "cfsr")) { # for now
        lav_msg_stop(gettext(
          "local se only available if sam_method is local, fsr, or cfsr"))
      }
    }
  }

  # a noniterative estimator (IV, JS, JSA, MGM) given as a common option
  # (estimator = "IV") is meant for the measurement blocks: the structural
  # part is fitted with its own estimator (see struc_args). Move it to
  # mm_args (unless mm_args has an estimator of its own), so that the joint
  # model and the structural part keep their (iterative) defaults
  if (!has_sam_object_flag && lav_sam_noniter_flag(dotdotdot[["estimator"]])) {
    if (is.null(mm_args[["estimator"]])) {
      mm_args[["estimator"]] <- dotdotdot[["estimator"]]
    }
    dotdotdot[["estimator"]] <- NULL
  }

  # measurement blocks estimated by a noniterative estimator
  # (eg mm_args = list(estimator = "MGM"))
  mm_est <- mm_args[["estimator"]]
  mgm_mm_flag <- lav_sam_noniter_flag(mm_est, mgm_only = TRUE)
  noniter_mm_flag <- lav_sam_noniter_flag(mm_est)
  if (noniter_mm_flag) {
    # the classic two-step correction linearizes an ML step 1; for the
    # (moment-based) noniterative estimators use the robust (Yuan & Chan)
    # correction instead, which plugs in the influence matrix P of the
    # estimator (cf. categorical data in lav_sam_step0())
    if (se == "twostep") {
      se <- "twostep.robust"
    } else if (se == "twostep.huber.white") {
      # the casewise-score sandwich linearizes an ML step 1
      lav_msg_warn(gettextf(
        "se = \"twostep.huber.white\" is not available with %s measurement
         blocks; using se = \"twostep.robust\" instead.", toupper(mm_est)))
      se <- "twostep.robust"
    }
  }

  # check for gamma.unbiased
  if (is.null(dotdotdot$gamma.unbiased)) {
     # put in TRUE in dotdotdot # lavaan default is still FALSE
     # but not for clustered data or conditional.x = TRUE: the unbiased Gamma
     # is not available there; the (biased) cluster-robust/conditional Gamma
     # is used instead
     dotdotdot$gamma.unbiased <- is.null(dotdotdot$cluster) &&
       !isTRUE(dotdotdot$conditional.x)
  }


  ###############################################
  # STEP 0: process full model, without fitting #
  ###############################################
  if (has_sam_object_flag) {
    fit <- model
    # restore options
    fit@Options <- fit@internal$sam.lavoptions
    # extract other arguments from FIT@internal, unless specified as arguments
    if (missing(mm_list)) {
      mm_list <- fit@internal$sam.mm.list
      # the stored measurement blocks are final
      mm_join_constraints <- FALSE
    } else {
      mm_list <- mm_list
    }
    if (missing(mm_args)) {
      mm_args <- fit@internal$sam.mm.args
    } else {
      mm_args <- mm_args
    }
    if (struc_args_missing) {
      # (an object stored by an older version may hold raw values)
      struc_args <- lav_sam_struc_args_canonical(fit@internal$sam.struc.args)
    } else {
      struc_args <- struc_args
    }
    if (sam_method_missing) {
      sam_method <- fit@internal$sam.method
    } # else: sam_method already holds the validated sam_method
    if (missing(local_options)) {
      local_options <- fit@internal$sam.local.options
    } else {
      local_options <- local_options
    }
    if (missing(global_options)) {
      global_options <- fit@internal$sam.global.options
    }
    if (se_missing) {
      se <- fit@Options$se
      # if the stored se was the (resolved) default, resolve it again:
      # the setting may have changed (eg another sam_method)
      se_default_flag <- isTRUE(fit@internal$sam_se_default)
    }
    if (!se_missing || se_default_flag) {
      if (se_default_flag) {
        if (sam_method == "global") {
          se <- "twostep"
        } else if (fit@Data@data.type == "moment" &&
                   !(length(fit@SampleStats@NACOV) > 0L &&
                     !is.null(fit@SampleStats@NACOV[[1]]))) {
          se <- "local.nt"
        } else if (lav_sam_se_local_flag(fit = fit,
                     local_options = local_options)) {
          se <- "local"
        } else {
          se <- "twostep"
        }
      }
      # a new se= argument: apply the same setting-specific adaptations as
      # a fresh call (eg categorical data: twostep -> twostep.robust)
      se <- lav_sam_step0_se(fit = fit, se = se, sam_method = sam_method)
      fit@Options$se <- se
    }
    if (missing(cmd)) {
      cmd <- fit@internal$sam.cmd
    }
    # re-evaluate the flags: mm_args may have been restored from the
    # stored object only just above
    mm_est <- mm_args[["estimator"]]
    mgm_mm_flag <- lav_sam_noniter_flag(mm_est, mgm_only = TRUE)
    noniter_mm_flag <- lav_sam_noniter_flag(mm_est)
    if (noniter_mm_flag && se %in% c("twostep", "twostep.huber.white")) {
      se <- "twostep.robust"
      fit@Options$se <- se
    }
    # check if we have latent interactions (same handling as a fresh call;
    # the flag is needed later for the Gamma.eta computation)
    lv_interaction_flag <- FALSE
    if (length(unlist(fit@pta$vnames$lv.interaction)) > 0L) {
      lv_interaction_flag <- TRUE
      if (!se %in% c("none", "bootstrap")) {
        se <- "local"
        fit@Options$se <- se
      }
    }
    # remove @internal slot
    fit@internal <- list()
  } else {
    fit <- lav_sam_step0(
      cmd = cmd, model = model, data = data, se = se,
      sam_method = sam_method, dotdotdot = dotdotdot
    )
    # lav_sam_step0() may have adapted the se= argument to the setting
    se <- fit@Options$se

    # default se: fall back to se = "twostep" if the local standard errors
    # are not available in this setting; the model is processed again,
    # because the initial processing depends on the se= argument
    if (se_default_flag && se %in% c("local", "local.nt") &&
        fit@Data@data.type != "none" &&
        length(unlist(fit@pta$vnames$lv.interaction)) == 0L &&
        (!lav_sam_se_local_flag(fit = fit, local_options = local_options) ||
         (se == "local.nt" && fit@Model@categorical))) {
      fit <- lav_sam_step0(
        cmd = cmd, model = model, data = data, se = "twostep",
        sam_method = sam_method, dotdotdot = dotdotdot
      )
      se <- fit@Options$se
    }

    # two-level models: (level-1) sampling weights are not supported (yet)
    if (fit@Data@nlevels > 1L && !is.null(fit@Data@Lp[[1]]$unit_weights)) {
      lav_msg_stop(gettext(
        "sampling weights are not supported by sam() for two-level models
         (yet)."))
    }

    # check for data.type == "none"
    if (fit@Data@data.type == "none") {
      # we are done; perhaps we only wished to create a FIT object?
      return(fit)
      #lav_msg_stop(gettext("no data or sample statistics are provided."))
    }

    # check if we have categorical data
    if (fit@Model@categorical) {
      # switch to m_method = "ULS"
      local_options[["m_method"]] <- "ULS"
      # if sam_method = "global", force estimator to DWLS in struc par
      if (sam_method == "global" &&
          !is.null(struc_args[["estimator"]]) &&
          struc_args[["estimator"]] == "ML") {
          struc_args[["estimator"]] <- "DWLS"
      }
    }

    # MGM measurement blocks: continuous, single-level, unclustered only
    if (mgm_mm_flag) {
      if (fit@Model@categorical) {
        lav_msg_stop(gettext(
          "estimator MGM (in mm_args) does not support categorical data."))
      }
      if (fit@Data@nlevels > 1L) {
        lav_msg_stop(gettext(
          "estimator MGM (in mm_args) does not support multilevel data."))
      }
      if (length(fit@Data@cluster) > 0L) {
        lav_msg_stop(gettext(
          "estimator MGM (in mm_args) does not support clustered data
           (no cluster-robust standard errors are available for MGM)."))
      }
    }

    # check if we have latent interactions
    lv_interaction_flag <- FALSE
    if (length(unlist(fit@pta$vnames$lv.interaction)) > 0L) {
      lv_interaction_flag <- TRUE
      if (!se %in% c("none", "bootstrap")) {
        se <- "local"
        fit@Options$se <- se
      }
    }
  }

  # the checks below depend on the (final) se= argument; they apply to both
  # a fresh call and to a re-entry with a stored sam object

  # no raw data (sample.cov= input): only the settings that can be
  # computed from the summary statistics are available
  if (fit@Data@data.type == "moment") {
    nacov_flag <- length(fit@SampleStats@NACOV) > 0L &&
      all(vapply(fit@SampleStats@NACOV, is.matrix, logical(1L)))
    if (lv_interaction_flag) {
      lav_msg_stop(gettext("sam() needs the raw data (data= argument) if
        the model contains latent interaction terms."))
    }
    if (fit@Model@conditional.x) {
      lav_msg_stop(gettext("sam() needs the raw data (data= argument) if
        conditional_x = TRUE."))
    }
    if (se == "bootstrap") {
      lav_msg_stop(gettext("se = \"bootstrap\" needs the raw data (data=
        argument)."))
    }
    if (noniter_mm_flag && se == "twostep.robust" && !nacov_flag) {
      lav_msg_stop(gettextf("estimator %s (in mm_args) needs either the raw
        data (data= argument) or the NACOV= argument for its (robust)
        standard errors if only summary statistics are provided;
        alternatively, use se = \"naive\" or se = \"none\".",
        toupper(mm_est)))
    }
    if (se %in% c("local", "twostep.robust") && !nacov_flag) {
      lav_msg_stop(gettextf("se = \"%1$s\" needs either the raw data (data=
        argument) or the NACOV= argument if only summary statistics are
        provided; alternatively, use the normal-theory variant
        se = \"%2$s\".", se,
        if (se == "local") "local.nt" else "twostep"))
    }
  }

  # latent interactions: local approach only, single group only (unless no
  # analytic standard errors are needed)
  if (lv_interaction_flag) {
    if (sam_method != "local") {
      lav_msg_stop(gettextf("latent interaction terms are only supported by
        sam_method = \"local\" (not sam_method = \"%s\").", sam_method))
    }
    if (fit@Data@ngroups > 1L && !se %in% c("none", "bootstrap")) {
      lav_msg_stop(gettext("analytic standard errors are not available (yet)
        for latent interaction terms if multiple groups are involved;
        use se = \"none\" or se = \"bootstrap\"."))
    }
  }

  # conditional.x: the structural part is fitted to the residual (y | x)
  # latent moments only, but the (normal-theory) GLS weight matrix needs the
  # joint moments
  if (fit@Model@conditional.x && sam_method != "global" &&
      identical(toupper(struc_args[["estimator"]]), "GLS")) {
    lav_msg_stop(gettext("estimator GLS is not available (yet) for the
      structural part (struc_args) if conditional_x = TRUE; use ML or ULS
      instead."))
  }

  # check for multiple blocks: multigroup (single level) is supported for
  # the local approach as long as the measurement model has no across-group
  # constraints (checked later in lav_sam_step1_local_jac_mg()); multilevel
  # local SEs are supported for the single-group continuous complete-data
  # setting (see lav_sam_gamma_eta_2l()), but not the normal-theory variant
  if (fit@Data@nlevels > 1L && se == "local.nt") {
    lav_msg_stop(gettext("se = \"local.nt\" not available if multiple
                          levels are involved; use se = \"local\"."))
  }

  # two-level: the joint-score (twostep.robust) sandwich is not available;
  # the robust (cluster-sandwich) flavour is se = "local"
  if (fit@Data@nlevels > 1L && se == "twostep.robust") {
    se_2l <- if (sam_method == "global") "twostep" else "local"
    lav_msg_warn(gettextf(
      "se = \"twostep.robust\" is not available (yet) if multiple levels
       are involved; using se = \"%s\" instead.", se_2l))
    se <- se_2l
    fit@Options$se <- se
  }

  # single-level clustered data: the normal-theory Gamma used by
  # se = "local.nt" does not account for clustering
  if (se == "local.nt" && fit@Data@nlevels == 1L &&
      length(fit@Data@cluster) > 0L) {
    lav_msg_warn(gettext("se = \"local.nt\" uses the normal-theory Gamma,
      which does not account for clustering; consider se = \"local\"
      instead."))
  }

  # twostep.huber.white (casewise-score sandwich): current scope is
  # continuous ML, single level, no equality constraints, no clustering,
  # complete data or missing = "ml"; single- or multigroup. Outside that
  # scope, fall back to the closest supported flavour. (PML is handled
  # earlier, in lav_sam_step0(): although casewise PML scores exist, the
  # joint-score linearization does not describe the local step-2
  # estimator for PML -- see the note there.)
  if (se == "twostep.huber.white") {
    hw_fallback <- NULL
    if (fit@Data@data.type == "moment") {
      hw_fallback <- "twostep" # no casewise scores without raw data
    } else if (fit@Data@nlevels > 1L) {
      hw_fallback <- "twostep" # no casewise scores for multilevel (yet)
    } else if (fit@Model@conditional.x) {
      hw_fallback <- "twostep.robust" # no scores under conditional.x (yet)
    } else if (fit@Model@categorical) {
      hw_fallback <- "twostep.robust" # untested for (D)WLS scores (yet)
    } else if (fit@Model@eq.constraints || fit@Model@ceq.simple.only ||
      nrow(fit@Model@ceq.JAC) > 0L) {
      # the block-to-joint free-parameter mapping of the casewise influence
      # does not handle equality constraints (yet); the extra ceq.JAC check
      # catches equality constraints coexisting with inequality
      # constraints/bounds, where both packing flags are FALSE
      hw_fallback <- "twostep.robust"
    } else if (length(fit@Data@cluster) > 0L) {
      # the casewise meat would need within-cluster score aggregation (yet)
      hw_fallback <- "twostep.robust"
    }
    if (!is.null(hw_fallback)) {
      lav_msg_warn(gettextf(
        "se = \"twostep.huber.white\" is not available (yet) for this
         setting; using se = \"%s\" instead.", hw_fallback))
      se <- hw_fallback
      fit@Options$se <- se
    }
  }

  lavoptions <- lavInspect(fit, "options")
  if (lav_verbose()) {
    cat("This is sam using sam_method = ", sam_method, ".\n", sep = "")
  }

  ##############################################
  # STEP 1: fit each measurement model (block) #
  ##############################################
  step1 <- lav_sam_step1(
    cmd = cmd, mm_list = mm_list, mm_args = mm_args,
    fit = fit, sam_method = sam_method,
    mm_join_constraints = mm_join_constraints
  )

  ##################################################
  # STEP 1b: compute Var(eta) and E(eta) per block #
  #          only needed for local approach!       #
  ##################################################
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    # default local_options
    local_opt <- list(
      m_method = "ML",
      lambda_correction = TRUE,
      lambda1_floor = "debias",
      lambda2_floor = "debias",
      alpha_correction = 0L,
      twolevel_method = "h1",
      gamma_eta = "casewise",
      lv_int_cov = TRUE,
      bias_correction = "none"
    )
    # accept the snake_case spelling of the (dot.case) option names
    local_options <- lav_args_canonical(local_options, names(local_opt))
    local_options <- modifyList(local_opt, local_options,
      keep.null = FALSE
    )

    # gamma_eta: how do we compute Gamma.eta in the presence of latent
    # interaction/quadratic terms? "casewise" (default) or "additive" (the
    # only option available in < 0.7-2); see lav_sam_gamma_add()
    local_options[["gamma_eta"]] <- tolower(local_options[["gamma_eta"]])
    if (!local_options[["gamma_eta"]] %in% c("casewise", "additive")) {
      lav_msg_stop(gettext(
        "local option gamma_eta should be either \"casewise\" or
         \"additive\"."))
    }

    # collect COV/YBAR sample statistics per block from FIT
    out <- lav_sam_get_cov_ybar(fit = fit, local_options = local_options)
    step1$COV  <- out$COV
    step1$YBAR <- out$YBAR
    # categorical: the latent means are based on the thresholds
    if (fit@Model@categorical && fit@Data@nlevels == 1L) {
      th_out <- lav_sam_get_th(fit = fit, mm_fit = step1$MM.FIT)
      step1$th_obs <- th_out$th_obs
      step1$th_w <- th_out$th_w
    }
    if (fit@Model@conditional.x) {
      step1$SLOPES <- out$SLOPES # res.slopes of y on x
    }

    # bias_correction: "none" (default) or "plugin" (analytic plug-in
    # correction of the small-sample attenuation of the latent
    # correlations; see lav_sam_plugin_apply())
    local_options[["bias_correction"]] <-
      tolower(local_options[["bias_correction"]])
    if (!local_options[["bias_correction"]] %in% c("none", "plugin")) {
      lav_msg_stop(gettext(
        "local option bias_correction should be \"none\" or \"plugin\"."))
    }
    plugin_flag <- (local_options[["bias_correction"]] == "plugin")

    # compute EETA/VETA
    step1 <- lav_sam_step1_local(
      step1 = step1, fit = fit,
      sam_method = sam_method,
      local_options = local_options,
      return_cov_iveta2 = (se %in% c("local", "local.nt", "twostep.robust") ||
                           plugin_flag)
    )

    # a plug-in correction was applied: the classic two-step standard errors
    # (joint-information based) do not see the correction factor; the
    # structural-space sandwich (se = "local") conditions on it (the step-1
    # jacobian is rescaled by the factor), so switch
    if (plugin_flag && isTRUE(attr(step1$ATTEN, "corrected")) &&
        se %in% c("standard", "twostep", "twostep.robust",
                  "twostep.huber.white")) {
      lav_msg_note(gettextf(
        "se = \"%s\" is replaced by se = \"local\": the latent
         correlations were corrected for their small-sample attenuation
         (local option bias_correction = \"plugin\"), and only the local
         standard errors account for the correction.", se))
      se <- "local"
      fit@Options$se <- se
      lavoptions$se <- se
    }
  }

  ##################################################
  # STEP 1c: jacobian of vech(VETA) = f(vech(S))   #
  #          Gamma.eta = NACOV of vech(VETA), the   #
  #          ingredient for (1) the local SEs and   #
  #          (2) the corrected two-step STRUCTURAL  #
  #          test (Satorra-Bentler), which is the   #
  #          DEFAULT test for sam.method = local    #
  #          REGARDLESS of the requested SE. So we  #
  #          compute Gamma.eta for every analytic   #
  #          SE of the local family (incl. the      #
  #          default se = "twostep" and "naive").   #
  #          For SEs that do not strictly need it   #
  #          (twostep/twostep.robust/naive) a        #
  #          failure is NON-fatal: we just skip the #
  #          corrected test. local/local.nt require #
  #          it (re-raise on failure).              #
  ##################################################
  if (se %in% c("local", "local.nt", "twostep", "twostep.robust",
                "twostep.huber.white", "naive")) {
    gamma_eta_required <- se %in% c("local", "local.nt")
    # information.meat.hc = "HC2"/"HC3" with se = "local": the leverage
    # adjustment (lav_sam_step2_se) needs the casewise rows of Gamma.eta
    hc_rows_flag <- (se == "local" &&
      lav_hc_leverage_flag(fit@Options$information.meat.hc))
    # the corrected adjusted structural tests (Hayakawa 2018) also need the
    # casewise rows: they replace the raw data in the (unbiased) estimator
    # of tr(UGamma^2) (see lav_sam_step2()). Not with se = "local.nt": its
    # Gamma.eta is the normal-theory one, which has no casewise rows.
    corrected_rows_flag <- (se != "local.nt" &&
      lav_sam_corrected_test_flag(fit@Options$test, struc_args$test))
    rows_flag <- hc_rows_flag || corrected_rows_flag
    ge_try <- tryCatch({
      gamma_eta <- vector("list", length = fit@Data@ngroups)
      gamma_rows <- vector("list", length = fit@Data@ngroups)
      if (lv_interaction_flag) {
        for (g in seq_len(fit@Data@ngroups)) { # group or block
          # initial Gamma.eta
          gamma_eta_init <- step1$COV.IVETA2[[g]]
          # compute 'additional variability' due to step1
          gamma_eta_add <- lav_sam_gamma_add(step1 = step1, fit = fit,
            group = g, method = local_options[["gamma_eta"]])
          gamma_rows[g] <- list(attr(gamma_eta_add, "rows"))
          attr(gamma_eta_add, "rows") <- NULL
          gamma_eta[[g]] <- gamma_eta_init + gamma_eta_add
        }
      } else if (fit@Data@nlevels > 1L) {
        # two-level: Gamma.eta per level (one entry per pseudo-group of the
        # structural refit) from the cluster-sandwich Gamma of the h1
        # estimates; the cross-level covariance of the stacked statistics
        # goes through the Case B (full-covariance) sandwich in step 2
        tmp_2l <- lav_sam_gamma_eta_2l(step1 = step1, fit = fit)
        gamma_eta <- tmp_2l$Gamma.eta
        step1$JAC <- tmp_2l$JAC
        step1$Gamma.eta.full <- tmp_2l$Gamma.eta.full
        step1$caseB <- TRUE
      } else if (identical(fit@Options$estimator.orig, "PML")) {
        # PML: theta1.hat is not a function of the saturated statistics
        # (the pairwise likelihood loads on the full bivariate tables), so
        # the influence route below does not apply; build the casewise
        # joint-influence Gamma.eta instead (see lav_sam_gamma_eta_pml())
        tmp_pml <- lav_sam_gamma_eta_pml(step1 = step1, fit = fit)
        gamma_eta <- tmp_pml$Gamma.eta
        if (tmp_pml$caseB) {
          # equality constraints across groups in the measurement model
          step1$Gamma.eta.full <- tmp_pml$Gamma.eta.full
          step1$caseB <- TRUE
        }
      } else {
        jac <- lav_sam_step1_local_jac(step1 = step1, fit = fit)

        # build Gamma.eta = JAC %*% Gamma %*% t(JAC) in a memory-lean form that
        # never materializes the p* x p* observed Gamma (see
        # lav_sam_gamma_eta_g()). Falls back to the explicit observed Gamma for
        # settings where that form does not apply (categorical, conditional.x,
        # missing data, ...) and for se = "local.nt" (normal-theory Gamma). The
        # ADF/influence path applies to all SEs except the normal-theory one.
        use_influence <- (se != "local.nt")
        if (use_influence) {
          for (g in seq_len(fit@Data@ngroups)) {
            ge_g <- lav_sam_gamma_eta_g(fit = fit, jac_g = jac[[g]], g = g,
                                        return_rows = rows_flag)
            if (is.null(ge_g)) {
              use_influence <- FALSE
              break
            }
            gamma_rows[g] <- list(attr(ge_g, "rows"))
            attr(ge_g, "rows") <- NULL
            gamma_eta[[g]] <- ge_g
          }
        }

        gamma <- NULL
        if (!use_influence) {
          if (se == "local.nt") {
            gamma <- lav_object_gamma(lavobject = fit, adf = FALSE)
          } else {
            # stored NACOV, else recompute with the fit-time settings. The
            # (unbiased) ADF Gamma is unavailable for fixed.x / conditional.x
            # (lav_samp_gamma() stops), which the default se = "twostep" can
            # hit (its default is fixed.x = TRUE); fall back to the *biased*
            # ADF Gamma there, exactly as the global yuan.chan test does.
            gamma <- tryCatch(lav_gamma_used(fit), error = function(e) NULL)
            if (is.null(gamma) || is.null(gamma[[1]])) {
              opts <- fit@Options
              opts$gamma.unbiased <- FALSE
              gamma <- lav_gamma_used(
                lavdata = fit@Data, lavoptions = opts,
                lavsamplestats = fit@SampleStats, lavh1 = fit@h1,
                lavimplied = fit@implied
              )
            }
          }
          for (g in seq_len(fit@Data@ngroups)) {
            gamma_eta[[g]] <- jac[[g]] %*% gamma[[g]] %*% t(jac[[g]])
            if (rows_flag) {
              # casewise rows of the ADF Gamma (NULL when not available)
              zc_g <- lav_hc_gamma_rows(
                lavdata = fit@Data, lavoptions = fit@Options,
                lavsamplestats = fit@SampleStats, g = g
              )
              if (!is.null(zc_g) && ncol(zc_g) == ncol(jac[[g]])) {
                gamma_rows[[g]] <- zc_g %*% t(jac[[g]])
              }
            }
          }
        }
        step1$JAC <- jac

        # Case B (across-group constraints in the measurement model): the
        # per-group Gamma.eta blocks above are incomplete, because vech(VETA_g)
        # also depends on the other groups' sample statistics. Build the full
        # (cross-group) covariance of the stacked structural statistics so that
        # step 2 can compute a proper cross-group sandwich. Cov(vech(S_g)) =
        # gamma[[g]] / n_g, so the actual covariance of the stacked structural
        # statistics is jac.full %*% bdiag(gamma_g / n_g) %*% t(jac.full). This
        # rare path needs the explicit per-group observed Gamma.
        if (isTRUE(attr(jac, "caseB"))) {
          jac_full <- attr(jac, "jac.full")
          # (wishart likelihood: n_g - 1)
          nobs_g <- lav_samp_group_nobs(fit@SampleStats)
          if (is.null(gamma)) {
            gamma <- fit@SampleStats@NACOV
            if (is.null(gamma) || is.null(gamma[[1]])) {
              gamma <- lavTech(fit, "gamma")
            }
          }
          gscaled <- lapply(seq_len(fit@Data@ngroups),
                            function(g) gamma[[g]] / nobs_g[g])
          gamma_obs_full <- lav_mat_bdiag(gscaled)
          step1$Gamma.eta.full <- jac_full %*% gamma_obs_full %*% t(jac_full)
          step1$caseB <- TRUE
        }
      } # no lv-interaction
      step1$Gamma.eta <- gamma_eta
      step1$Gamma.eta.rows <- gamma_rows
      TRUE
    }, error = function(e) e)
    if (inherits(ge_try, "error")) {
      step1$Gamma.eta.rows <- NULL
      if (gamma_eta_required && se_default_flag && !lv_interaction_flag) {
        # default se: fall back to the two-step standard errors
        gamma_eta_required <- FALSE
        se <- lav_sam_step0_se(fit = fit, se = "twostep",
                               sam_method = sam_method)
        fit@Options$se <- se
      }
      if (gamma_eta_required) {
        # the local / local.nt SEs cannot be computed without Gamma.eta
        lav_msg_stop(gettextf(
          "Gamma.eta (needed for se = %s) could not be computed: %s",
          dQuote(se, q = FALSE), conditionMessage(ge_try)))
      }
      # twostep / twostep.robust / naive: the SEs do not need Gamma.eta, so a
      # failure is non-fatal -- we simply do not report the corrected structural
      # test (the naive structural test is reported instead).
      step1$Gamma.eta <- NULL
    }
  }
  # the (N x q) casewise contributions are no longer needed
  step1$IVETA2 <- step1$iveta2_idx <- NULL

  if (output == "list.step1.only") {
    # stop here, return interim results
    return(step1)
  }

  # If the structural model uses only a SUBSET of the variables in VETA, restrict
  # VETA / EETA / Gamma.eta to that sub-block. A bi-factor's specific factors, for
  # instance, are pure measurement factors with no structural role: they are part
  # of VETA (and hence of Gamma.eta, the NACOV of vech(VETA)) but absent from the
  # structural model, so the structural fit's Delta/WLS.V would not conform with
  # the full Gamma.eta. For ordinary models every latent appears in the structural
  # model, so 'keep' is everything and this is a no-op.
  if (sam_method %in% c("local", "fsr", "cfsr") &&
      !is.null(step1$VETA) && !is.null(colnames(step1$VETA[[1]])) &&
      !isTRUE(step1$caseB)) {
    keep <- tryCatch({
      struc_pt <- lav_pt_subset_sm(step1$PT, add_exo_cov = TRUE,
                    fixed_x = FALSE,
                    conditional_x = fit@Options$conditional.x,
                    free_fixed_var = TRUE,
                    meanstructure = fit@Options$meanstructure,
                    lv_struc_only = step1$lv_split$struc_only)
      struc_vars <- unique(c(struc_pt$lhs, struc_pt$rhs))
      which(colnames(step1$VETA[[1]]) %in% struc_vars)
    }, error = function(e) integer(0L))
    p_full <- ncol(step1$VETA[[1]])
    if (length(keep) > 0L && length(keep) < p_full) {
      meanstr <- length(step1$EETA[[1]]) > 0L
      # vech positions of the kept sub-block within the full vech(VETA)
      pos <- matrix(0L, p_full, p_full)
      pos[lower.tri(pos, diag = TRUE)] <- seq_len(p_full * (p_full + 1L) / 2L)
      pos[upper.tri(pos)] <- t(pos)[upper.tri(pos)]
      sub_pos <- pos[keep, keep, drop = FALSE]
      vech_keep <- sub_pos[lower.tri(sub_pos, diag = TRUE)]
      # Gamma.eta row order per group is c(EETA (means), vech(VETA));
      # under conditional.x it is c(vecr(cbind(EETA, RS_eta)), vech(VETA)),
      # i.e. (q+1) interleaved entries per variable, then vech(VETA)
      res_slopes_attr <- attr(step1$VETA, "res.slopes")
      if (!is.null(res_slopes_attr)) {
        q_x <- ncol(res_slopes_attr[[1]])
        ge_mean <- unlist(lapply(keep, function(j) {
          (j - 1L) * (q_x + 1L) + seq_len(q_x + 1L)
        }))
        ge_keep <- c(ge_mean, p_full * (q_x + 1L) + vech_keep)
      } else {
        ge_keep <- if (meanstr) c(keep, p_full + vech_keep) else vech_keep
      }
      for (g in seq_along(step1$VETA)) {
        step1$VETA[[g]] <- step1$VETA[[g]][keep, keep, drop = FALSE]
        if (meanstr) {
          step1$EETA[[g]] <- step1$EETA[[g]][keep]
        }
        # conditional.x: keep only the slopes of the retained variables
        # (the exogenous covariates are unaffected)
        if (!is.null(res_slopes_attr)) {
          res_slopes_attr[[g]] <- res_slopes_attr[[g]][keep, , drop = FALSE]
        }
        if (!is.null(step1$Gamma.eta) && !is.null(step1$Gamma.eta[[g]])) {
          step1$Gamma.eta[[g]] <-
            step1$Gamma.eta[[g]][ge_keep, ge_keep, drop = FALSE]
        }
        if (g <= length(step1$Gamma.eta.rows) &&
            !is.null(step1$Gamma.eta.rows[[g]])) {
          step1$Gamma.eta.rows[[g]] <-
            step1$Gamma.eta.rows[[g]][, ge_keep, drop = FALSE]
        }
      }
      if (!is.null(res_slopes_attr)) {
        attr(step1$VETA, "res.slopes") <- res_slopes_attr
      }
    }
  }

  # conditional.x: permute Gamma.eta to the structural model's internal order.
  # VETA/EETA are matched by name in the step-2 lavaan() call, but the NACOV
  # is consumed as-is, and the structural model's internal variable order
  # (y-variables first) generally differs from the measurement (VETA) order.
  # The permutation mirrors the lav_pt_subset_sm() call of lav_sam_step2().
  if (fit@Model@conditional.x &&
      sam_method %in% c("local", "fsr", "cfsr") &&
      !is.null(step1$Gamma.eta) && !is.null(step1$Gamma.eta[[1]])) {
    perm_ok <- tryCatch({
      struc_pt <- lav_pt_subset_sm(step1$PT, add_exo_cov = TRUE,
                    fixed_x = fit@Options$fixed.x,
                    conditional_x = TRUE,
                    free_fixed_var = TRUE,
                    meanstructure = fit@Options$meanstructure)
      rs <- attr(step1$VETA, "res.slopes")
      perm <- lav_sam_condx_perm_idx(
        eta_names  = colnames(step1$VETA[[1]]),
        x_names    = colnames(rs[[1]]),
        target_eta = unique(unlist(lav_pt_vnames(struc_pt, type = "ov.nox"))),
        target_x   = unique(unlist(lav_pt_vnames(struc_pt, type = "ov.x"))))
      for (g in seq_along(step1$Gamma.eta)) {
        step1$Gamma.eta[[g]] <- step1$Gamma.eta[[g]][perm, perm, drop = FALSE]
        if (g <= length(step1$Gamma.eta.rows) &&
            !is.null(step1$Gamma.eta.rows[[g]])) {
          step1$Gamma.eta.rows[[g]] <-
            step1$Gamma.eta.rows[[g]][, perm, drop = FALSE]
        }
      }
      # across-group constraints (Case B): idem for the full (cross-group)
      # covariance matrix of the stacked statistics
      if (!is.null(step1$Gamma.eta.full)) {
        n_stat <- length(perm)
        perm_full <- unlist(lapply(seq_along(step1$Gamma.eta), function(g) {
          (g - 1L) * n_stat + perm
        }))
        step1$Gamma.eta.full <-
          step1$Gamma.eta.full[perm_full, perm_full, drop = FALSE]
      }
      TRUE
    }, error = function(e) FALSE)
    if (!isTRUE(perm_ok)) {
      if (se %in% c("local", "local.nt")) {
        lav_msg_stop(gettextf(
          "Gamma.eta (needed for se = %s) could not be aligned with the
          structural model under conditional_x = TRUE.",
          dQuote(se, q = FALSE)))
      }
      step1$Gamma.eta <- NULL # no corrected structural test
    }
  }

  ####################################
  # STEP 2: estimate structural part #
  ####################################

  step2 <- lav_sam_step2(
    step1 = step1, fit = fit,
    sam_method = sam_method, struc_args = struc_args,
    # (NULL: eg the stored local options of an older object)
    lv_int_cov = !isFALSE(local_options[["lv_int_cov"]])
  )

  # make sure step1.free.idx and step2.free.idx are disjoint
  both_idx <- which(step1$step1.free.idx %in% step2$step2.free.idx)
  if (length(both_idx) > 0L) {
    step1$step1.free.idx <- step1$step1.free.idx[-both_idx]
    # STEP1$Sigma.11[both.idx,] <- 0
    # STEP1$Sigma.11[,both.idx] <- 0
    if (!is.null(step1$Sigma.11)) { # maybe se = "none"...
      step1$Sigma.11 <- step1$Sigma.11[-both_idx, -both_idx]
    }
  }

  if (output == "list" && lavoptions$se == "none") {
    return(c(step1, step2))
  }

  ################################################################
  # Step 3: assemble results in a 'dummy' JOINT model for output #
  ################################################################
  if (lav_verbose()) {
    cat("Creating JOINT lavaan object ... ")
  }
  joint <- lav_sam_step3_joint(
    fit = fit, pt_1 = step2$PT,
    sam_method = sam_method
  )
  # fill information from FIT.PA
  joint@Options$optim.method <- step2$FIT.PA@Options$optim.method
  joint@Model@estimator <- fit@Options$estimator # could be DWLS!
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    joint@optim <- step2$FIT.PA@optim
    joint@test <- step2$FIT.PA@test
    # keep @Options$test consistent with the (structural) tests that ended up
    # in @test, just like the global branch below does (the joint itself was
    # fitted with test = "none")
    joint@Options$test <- unname(vapply(joint@test, `[[`,
                                        character(1L), "test"))
  } else {
    # global SAM: if requested (the default for sam.method = "global"), augment
    # the standard full-model test with the Yuan & Chan (2002) rescaled GLOBAL
    # chi-square, which corrects the full-model fit statistic for the separate
    # estimation of the measurement parameters in step 1 and for non-normality.
    # @test then holds both "standard" and "yuan.chan", exactly as sem() holds
    # "standard" and "satorra.bentler". See lav_sam_global_test().
    if (any(fit@Options$test == "yuan.chan")) {
      yc_test <- lav_sam_global_test(
        joint = joint, step1 = step1, step2 = step2, fit = fit
      )
      joint@test <- yc_test$test
      if (!is.null(yc_test$baseline.test)) {
        joint@baseline$test <- yc_test$baseline.test
      }
    }
    # the joint was fitted internally with "yuan.chan" stripped from its test
    # option (lavaan's core cannot compute it). Report exactly the test(s) that
    # ended up in @test, so @Options$test stays consistent with @test (as sem()
    # does for "satorra.bentler"). If the Yuan-Chan test could not be computed
    # (lav_sam_global_test() warned and fell back), this honestly reports just
    # "standard" instead of misleadingly claiming "yuan.chan".
    joint@Options$test <- unname(vapply(joint@test, `[[`, character(1L), "test"))
  }
  # fill in vcov/se information from step 1
  if (!lavoptions$se %in% c("none", "bootstrap")) {
    joint@Options$se <- lavoptions$se # naive/twostep/none/local/bootstrap
    if (joint@Model@ceq.simple.only) {
      vcov_all <- matrix(
        0, joint@Model@nx.unco,
        joint@Model@nx.unco
      )
    } else {
      vcov_all <- matrix(
        0, joint@Model@nx.free,
        joint@Model@nx.free
      )
    }
    vcov_all[step1$step1.free.idx, step1$step1.free.idx] <- step1$Sigma.11
    joint@vcov <- list(
      se = lavoptions$se,
      information = lavoptions$information[1],
      vcov = vcov_all
    )
    # no need to fill @ParTable$se, as step1 SE values should already
    # be in place
  }

  if (lav_verbose()) {
    cat("done.\n")
  }

  # assemble the extra information for the @internal slot
  # (needed for output = "lavaan", and for se = "bootstrap", where
  #  lav_bootstrap_internal() needs a full sam object)
  if (output == "lavaan" || lavoptions$se == "bootstrap") {
    sam_1 <- lav_sam_table(
      joint = joint, step1 = step1,
      fit_pa = step2$FIT.PA,
      cmd = cmd, lavoptions = fit@Options,
      mm_args = mm_args,
      struc_args = struc_args,
      sam_method = sam_method,
      local_options = local_options,
      global_options = global_options
    )
    # was the se= argument the default? (if so, it is resolved again if
    # sam() is called with this object, and no se= argument)
    sam_1$sam_se_default <- se_default_flag
  }

  ##############################################
  # Step 4: compute standard errors for step 2 #
  ##############################################

  if (lavoptions$se == "bootstrap") {
    if (lav_verbose()) {
      cat("computing VCOV for      se = bootstrap ...")
    }
    # construct temporary sam object, so that lav_bootstrap_internal() can
    # use it
    sam_object <- joint
    sam_object@internal <- sam_1
    boot_out <- lav_sam_step2_se_bootstrap(
      sam_object = sam_object, bootstrap = bootstrap
    )
    joint@boot$coef <- boot_out$boot.coef
    joint@Options$bootstrap <- as.integer(boot_out$R)
    vcov_1 <- list(se = "bootstrap", VCOV = boot_out$VCOV)

    if (lav_verbose()) {
      cat("done.\n")
    }

  # analytic twostep/standard/naive/local
  } else {
    vcov_1 <- lav_sam_step2_se(
      fit = fit, joint = joint, step1 = step1,
      step2 = step2, local_options = local_options
    )
    # information.meat.hc not applied because a lambda truncation engaged
    # (see lav_sam_step2_se()): record it for the summary() note
    if (output == "lavaan" && isTRUE(vcov_1$hc_gated) &&
        !is.null(sam_1$sam_trunc)) {
      sam_1$sam_trunc$hc_gated <- TRUE
      sam_1$sam_trunc$hc_requested <- fit@Options$information.meat.hc
    }
  }

  # fill in twostep standard errors
  if (lavoptions$se != "none") {
    pt_1 <- joint@ParTable
    joint@Options$se <- vcov_1$se
    joint@vcov$se <- vcov_1$se
    if (lavoptions$se == "bootstrap") {
      joint@vcov$vcov <- vcov_1$VCOV
    } else {
      # sanity check: the step-2 vcov must match the number of structural
      # parameters; a mismatch means the structural vcov could not be
      # computed properly (typically an identification problem that
      # slipped through, eg an empirically under-identified structural
      # part) -- give a clear error instead of a cryptic assignment
      # failure
      n2 <- length(step2$step2.free.idx)
      if (is.null(vcov_1$VCOV) || is.null(dim(vcov_1$VCOV)) ||
          !all(dim(vcov_1$VCOV) == c(n2, n2))) {
        lav_msg_stop(gettext(
          "the variance matrix of the structural (step 2) parameters could
           not be computed; the structural part may not be identified given
           the (fixed) measurement part. Consider simplifying the
           structural part, or using sem() instead."))
      }
      joint@vcov$vcov[step2$step2.free.idx, step2$step2.free.idx] <- vcov_1$VCOV
    }

    # Monte Carlo samples for defined parameter CIs (Preacher & Selig 2012)
    mc_coef <- NULL
    if (sum(pt_1$op == ":=") > 0L && lavoptions$se != "bootstrap" &&
      lav_model_vcov_se_mc_active(lavoptions)) {
      mc_coef <- lav_model_vcov_mc(lavmodel = joint@Model,
                                   vcov = joint@vcov$vcov,
                                   lavoptions = lavoptions)
      joint@internal$monte.carlo <- list(coef = mc_coef)
    }

    pt_1$se <- lav_model_vcov_se(
      lavmodel = joint@Model,
      lavpartable = pt_1,
      vcov = joint@vcov$vcov,
      mc = mc_coef,
      lavoptions = lavoptions
    )

    # surface SEs for latent (residual) variances that are 'fixed' in the
    # joint model but data-derived (eg std.lv = TRUE: the residual variance of
    # an endogenous factor = total - explained). These are free = 0 in the
    # joint model, so lav_model_vcov_se() set their se to 0; recover the proper
    # (delta-method) se from the joint vcov. See lav_sam_step2_se_lv_var().
    lv_var_se <- lav_sam_step2_se_lv_var(joint = joint)
    nz_idx <- which(lv_var_se > 0)
    if (length(nz_idx) > 0L) {
      pt_1$se[nz_idx] <- lv_var_se[nz_idx]
    }

    joint@ParTable <- pt_1
  }



  ##################
  # Step 5: Output #
  ##################

  # assemble pieces to assemble final lavaan object
  if (output == "lavaan") {
    if (lav_verbose()) {
      cat("Assembling results for output ... ")
    }
    res <- joint
    mc_keep <- joint@internal$monte.carlo
    res@internal <- sam_1
    if (!is.null(mc_keep)) {
      res@internal$monte.carlo <- mc_keep
    }
    # replace the internal 'joint' lavaan call by the original sam() call,
    # so that update() and getCall() work (issue #514)
    res@call <- mc
    if (lav_verbose()) {
      cat("done.\n")
    }
  } else {
    res <- c(step1, step2, vcov_1)
  }

  if (lav_verbose()) {
    cat("End of sam.\n")
  }

  res
}
