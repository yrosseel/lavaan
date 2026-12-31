lav_step04_pt <- function(slot_par_table = NULL,
                                       model = NULL,
                                       flat_model = NULL,
                                       lavoptions = NULL,
                                       lavdata = NULL,
                                       constraints = NULL,
                                       marker = NULL,
                                       meanstructure_explicit = FALSE) {
  # # # # # # # # # # # #
  # #  4. lavpartable # #
  # # # # # # # # # # # #

  # if slot_par_table not null
  #   copy slot_par_table to lavpartable
  # else
  #   if model is character or formula
  #     create a temporary variable tmp.data.ov equal to lavdata@ov
  #     if estimator "catML"
  #       set meanstructure to FALSE
  #       set the member type in the temporary variable tmp.data.ov to a
  #         numeric vector with all zeroes
  #     create lavpartable via function lavParTable (=lav_model_pt)
  #                     using the temporary variable for parameter varTable
  #   else
  #     if model is lavaan object
  #       set lavpartable = parTable(model)
  #     else
  #       if model is a list
  #         set lavpartable to
  #           as.list(lav_pt_complete(as.list(flat_model)))
  #       else
  #         *** error ***
  # if slot_par_table is NULL check lavpartable via lav_partable_check
  # if lavoptions$optim.method is "em" and there are variances specified in
  #   partable with free = 0L and
  #    starting value ustart 0, set ustart for these variances to
  #    lavoptions$em.args$zerovar_offset

  if (!is.null(slot_par_table)) {
    lavpartable <- lav_pt_set_cache(slot_par_table)
  } else if (is.character(model) ||
    inherits(model, "formula") ||
  # model was already a flat_model
  (is.list(model) && !is.null(model$mod.idx) &&
   !is.null(attr(model, "modifiers")))) {
    if (lav_verbose()) {
      cat("lavpartable        ...")
    }
    # check flat_model before we proceed
    if (lav_debug()) {
      print(as.data.frame(flat_model))
    }
    # catch ~~ of fixed.x covariates if fixed.x = TRUE
    # --> done inside lav_model_pt!

    # if(lavoptions$fixed.x) {
    #    tmp <- lav_pt_vnames(flat_model, type = "ov.x",
    #                               ov.x.fatal = FALSE, warn = TRUE)
    # tmp <- try(lav_pt_vnames(flat_model, type = "ov.x",
    #                                         ov.x.fatal = TRUE),
    #           silent = TRUE)
    # if(inherits(tmp, "try-error")) {
    #    warning("lavaan WARNING: syntax contains parameters involving ",
    #      "exogenous covariates; switching to fixed.x = FALSE")
    #    lavoptions$fixed.x <- FALSE
    # }
    # }
    # if(lavoptions$conditional.x) {
    #    tmp <- lav_pt_vnames(flat_model,
    #                  type = "ov.x", ov.x.fatal = TRUE)
    # }
    tmp_data_ov <- lavdata@ov
    # ordered exogenous covariates if conditional.x = FALSE: the
    # covariates are part of the joint model, and the sample statistics of
    # an ordered covariate are thresholds and polychoric/polyserial
    # correlations. The covariate must then be a regular ordered variable
    # in the parameter table (thresholds, scaling factor), and this is not
    # compatible with fixed.x = TRUE
    if (!isTRUE(lavoptions$conditional.x) && isTRUE(lavoptions$fixed.x) &&
        lavoptions$estimator != "catML") {
      ord_x <- tmp_data_ov$name[tmp_data_ov$type == "ordered" &
        tmp_data_ov$name %in% unlist(lavdata@ov.names.x)]
      if (length(ord_x) > 0L) {
        lav_msg_stop(gettextf(
          "exogenous covariate(s) declared as ordered: %s; if conditional_x =
           FALSE, this is only supported if fixed_x = FALSE (the covariate is
           then treated as an ordered variable, with thresholds). Use fixed_x
           = FALSE, conditional_x = TRUE, or treat the covariate as numeric.",
          lav_msg_view(ord_x, log_sep = "none")))
      }
    }
    if (lavoptions$estimator == "catML") {
      lavoptions$meanstructure <- FALSE
      tmp_data_ov$type <- rep("numeric", length(tmp_data_ov$type))
    }
    lavpartable <-
      lavParTable(
        model = flat_model,
        constraints = constraints,
        var_table = tmp_data_ov,
        ngroups = lavdata@ngroups,
        meanstructure = lavoptions$meanstructure,
        int_ov_free = lavoptions$int.ov.free,
        int_lv_free = lavoptions$int.lv.free,
        marker_int_zero = lavoptions$marker.int.zero,
        orthogonal = lavoptions$orthogonal,
        orthogonal_x = lavoptions$orthogonal.x,
        orthogonal_y = lavoptions$orthogonal.y,
        orthogonal_efa = lavoptions$rotation.args$orthogonal,
        conditional_x = lavoptions$conditional.x,
        fixed_x = lavoptions$fixed.x,
        std_lv = lavoptions$std.lv,
        correlation = if (length(lavoptions$.correlation.ov) > 0L) {
          lavoptions$.correlation.ov
        } else {
          lavoptions$correlation
        },
        correlation_delta_free = isTRUE(lavoptions$.correlation.ml),
        composites = lavoptions$composites,
        composites_cov_free = identical(lavoptions$composites.cov, "free"),
        effect_coding = lavoptions$effect.coding,
        ceq_simple = lavoptions$ceq.simple,
        parameterization = lavoptions$parameterization,
        auto_fix_first = lavoptions$auto.fix.first,
        marker = marker,
        auto_fix_single = lavoptions$auto.fix.single,
        auto_var = lavoptions$auto.var,
        auto_cov_lv_x = lavoptions$auto.cov.lv.x,
        auto_cov_x = lavoptions$auto.cov.x,
        auto_cov_y = lavoptions$auto.cov.y,
        auto_cov_rv = lavoptions$auto.cov.rv,
        auto_th = lavoptions$auto.th,
        auto_delta = lavoptions$auto.delta,
        auto_efa = lavoptions$auto.efa,
        group_equal = lavoptions$group.equal,
        group_partial = lavoptions$group.partial,
        group_w_free = lavoptions$group.w.free,
        as_data_frame = FALSE
      )
    lavpartable <- lav_pt_set_cache(lavpartable)
    if (lav_verbose()) {
      cat(" done.\n")
    }
  } else if (inherits(model, "lavaan")) {
    lavpartable <- as.list(parTable(model))
    if (isTRUE(model@Model@conditional.x) ==
        isTRUE(lavoptions$conditional.x)) {
      lavpartable <- lav_pt_set_cache(lavpartable, model@pta)
    } else {
      lavpartable <- lav_pt_adapt_condx(lavpartable,
        conditional_x = isTRUE(lavoptions$conditional.x))
      lavpartable <- lav_pt_set_cache(lavpartable)
    }
  } else if (is.list(model)) {
    # we already checked this when creating flat_model
    # but we may need to complete it
    lavpartable <- as.list(flat_model) # in case model is a data.frame
    # complete table
    lavpartable <- as.list(lav_pt_complete(lavpartable))
    # the parameter table may have been created with a different setting of
    # conditional.x
    lavpartable <- lav_pt_adapt_condx(lavpartable,
      conditional_x = isTRUE(lavoptions$conditional.x))
    lavpartable <- lav_pt_set_cache(lavpartable)
  } else {
    lav_msg_stop(gettextf(
      "model [type = %s] is not of type character or list", class(model)))
    }
  if (lav_debug()) {
    print(as.data.frame(lavpartable))
  }

  # at this point, we should check if the partable is complete
  # or not; this is especially relevant if the lavaan() function
  # was used, but the user has forgotten some variances/intercepts...
  if (is.null(slot_par_table)) {
    junk <- lav_pt_check(lavpartable,
      categorical = lavoptions$.categorical
    )
    rm(junk)
  }

  # if optim.method = "em" was set by default (two-level + missing =
  # "ml"; see lav_options_set), quietly fall back to "nlminb" when the
  # EM optimizer does not support the data configuration (single-group
  # two-level only, no conditional.x); this must happen *before* the
  # zero-variance offset tweak below
  if (lavoptions$optim.method == "em" &&
      isTRUE(lavoptions$.optim.em.fallback) &&
      (lavdata@nlevels == 1L ||
       lavdata@ngroups > 1L ||
       lavoptions$conditional.x)) {
    lavoptions$optim.method <- "nlminb"
  }

  # for EM only (for now), force fixed-to-zero (residual) variances
  # to be slightly larger than zero
  if (lavoptions$optim.method == "em") {
    zero_var_idx <- which(lavpartable$op == "~~" &
      lavpartable$lhs == lavpartable$rhs &
      lavpartable$free == 0L &
      lavpartable$ustart == 0)
    if (length(zero_var_idx) > 0L) {
      lavpartable$ustart[zero_var_idx] <- lavoptions$em.args$zerovar_offset
    }
    lavpartable <- lav_pt_set_cache(lavpartable, NULL, force = TRUE)
  }

  # if the model was given as a parameter table (or a fitted lavaan
  # object), the parameter table is not created from the options, and the
  # meanstructure option (which may have been switched on because a
  # sample_mean= or group= argument was given) can be in conflict with the
  # parameter table: meanstructure = TRUE, but no intercepts/means (~1) in
  # the parameter table. The parameter table decides: there is no mean
  # structure (otherwise, the model-implied means do not exist, and
  # computing eg the loglikelihood fails with a cryptic error)
  if (isTRUE(lavoptions$meanstructure) &&
      !(is.character(model) || inherits(model, "formula")) &&
      !any(lavpartable$op == "~1") &&
      !isTRUE(lavoptions$.categorical) &&
      !isTRUE(lavoptions$conditional.x) &&
      lavdata@nlevels == 1L) {
    if (lavoptions$missing %in% c("ml", "ml.x")) {
      lav_msg_stop(gettextf(
        "The parameter table does not contain any intercepts or means (~1),
         but a mean structure is needed if missing = %s.",
        dQuote(lavoptions$missing)))
    }
    # only tell the user if meanstructure = TRUE was explicitly requested;
    # otherwise (sample_mean= or group= was given), this is done silently
    if (meanstructure_explicit) {
      lav_msg_note(gettext(
        "The parameter table does not contain any intercepts or means (~1);
         the meanstructure option is set to FALSE."))
    }
    lavoptions$meanstructure <- FALSE
  }

  # pen() modifiers in the model syntax: add the (implicit) penalty terms
  # to the options (see lav_penalty.R)
  if (!is.null(lavpartable$pen) && any(nchar(lavpartable$pen) > 0L)) {
    lavoptions <- lav_penalty_options_partable(
      lavoptions = lavoptions, lavpartable = lavpartable
    )
  }

  list(
    lavoptions  = lavoptions,
    lavpartable = lavpartable
  )
}
