# compare two nested models, by default using the chi-square
# difference test

# - in 0.5-16, SB.classic = TRUE is the default again (for now)
# - in 0.5-18, SB.classic is replaced by 'method', with the following
#   options:
#     method = "default" (we choose a default method, based on the estimator)
#     method = "standard" (option to explicitly avoid robust adjustment)
#     method = "Satorra.2000"
#     method = "Satorra.Bentler.2001"
#     method = "Satorra.Bentler.2010"
#     method = "mean.var.adjusted.PLRT"
#
# - 0.6-13: RMSEA.D (also known as 'RDR') is added to the table (also if scaled,
#           since 0.6-20)
# - 0.6-13: fix multiple-group UG^2 bug in Satorra.2000 (reported by
#           Gronneberg, Foldnes and Moss)
#
# - 0.6-18:
#     New option method = "standard" (to explicitly avoid robust adjustment)
#     New test= argument to select scaled stat when
#                           method="satorra.bentler.2001/2010"


lavTestLRT <- function(object, ..., method = "default", test = "default",   # nolint
                       a_method = "delta", scaled_shifted = TRUE, # only when method="Satorra.2000"
                       check_nested = TRUE,
                       type = "Chisq", model_names = NULL) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, FALSE)
  type <- lav_keyword_canonical(type[1])
  test <- lav_test_keyword_canonical(test[1])
  method_orig <- method[1]
  method <- tolower(gsub("[-_\\.]", "", method[1]))
  if (type %in% c("browne", "browne.residual.adf", "browne.residual.nt",
                  "browne.residual.adf.model", "browne.residual.nt.model")) {
    if (type == "browne") {
      type <- "browne.residual.adf"
    }
    if (!method %in% c("default", "standard")) {
      lav_msg_stop(gettext(
        "method cannot be used if type is browne.residual.adf or
        browne.residual.nt"))
    }
    method <- "default"
  }

  a_method <- tolower(gsub("_", ".", a_method[1], fixed = TRUE))
  if (!a_method %in% c("delta", "delta.mixed", "exact")) {
    lav_msg_stop(gettextf("a_method must be %s.",
      lav_msg_view(c("delta", "delta.mixed", "exact"), "or")))
  }

  # NOTE: if we add additional arguments, it is not the same generic
  # anova() function anymore, and match.call will be screwed up

  mcall <- match.call(expand.dots = TRUE)
  modp <- if (length(dotdotdot)) {
    sapply(dotdotdot, inherits, "lavaan")
  } else {
    logical(0L)
  }
  # check object
  object <- lav_object_check_version(object)
  # check models in dotdotdot
  dotdotdot[modp] <- lapply(dotdotdot[modp], lav_object_check_version)

  # sam objects (issue #517): when comparing multiple models that were all
  # fitted with sam() and a local sam.method, delegate to the stored step-2
  # structural fits: the LRT then compares the structural parts, assuming
  # identical (fixed) step-1 measurement models. (A single local sam object
  # needs no special treatment: its @test slot already holds the structural
  # test statistics.)
  if (any(modp)) {
    all_mods <- c(list(object), dotdotdot[modp])
    local_flags <- vapply(all_mods, lav_sam_local_flag, logical(1L))
    if (all(local_flags)) {
      struc_list <- lapply(all_mods, lav_sam_struc_object)
      if (any(vapply(struc_list, is.null, logical(1L)))) {
        lav_msg_stop(gettext(
          "no stored structural fit found for at least one model: sam
           object(s) created by an older version of lavaan; please rerun
           sam()."))
      }
      # the comparison only makes sense if the measurement part is the same
      mm_1 <- all_mods[[1]]@internal$sam.mm.table
      same_mm <- vapply(all_mods[-1], function(x) {
        isTRUE(all.equal(x@internal$sam.mm.table, mm_1))
      }, logical(1L))
      if (!all(same_mm)) {
        lav_msg_warn(gettext(
          "the models do not share the same measurement blocks; the
           chi-square difference test of the structural parts may not be
           meaningful"))
      }
      lav_msg_note(gettext(
        "the chi-square difference test compares the structural parts only,
         conditional on identical (fixed) step-1 measurement models."))
      object <- struc_list[[1]]
      dotdotdot[modp] <- struc_list[-1]
    } else if (any(local_flags)) {
      lav_msg_stop(gettext(
        "lavTestLRT() cannot compare a model fitted with sam() (using a
         local sam_method) with other models."))
    }
  }

  # some general properties (taken from the first model)
  estimator <- object@Options$estimator
  ngroups <- object@Data@ngroups
  # N or N - G, as used by the test statistic (only needed for the RMSEA)
  ntotal <- lav_inspect_ntotal(object = object)

  # TDJ: check for user-supplied h1 model
  user_h1_exists <- FALSE
  if (!is.null(object@external$h1.model)) {
    if (inherits(object@external$h1.model, "lavaan")) {
      user_h1_exists <- TRUE
    }
  }

  # shortcut for single argument (just plain LRT)
  if (!any(modp) && !user_h1_exists) {
    if (lav_object_casewise_flag(object)) {
      lav_msg_stop(gettext(
        "no chi-square test statistic exists for casewise-likelihood models
         (data-defined parameters, random slopes); provide at least two
         (nested) models to compare their loglikelihoods."))
    }
    if (lav_test_fmg_is_preset(test)) {
      test <- lav_test_fmg_resolve_preset(
        test, nested = FALSE, ngroups = ngroups
      )
    }
    if (type == "cf") {
      lav_msg_warn(gettext("`type' argument is ignored for a single model"))
    }
    return(lav_test_lrt_single_model(object, method = method,
       test = test, type = type))
  }

  # list of models
  mods <- c(list(object), dotdotdot[modp])
  if (!is.null(model_names)) {
    if (length(model_names) != length(mods)) {
      lav_msg_stop(gettextf(
        "model_names has length %1$d, but %2$d models were provided.",
        length(model_names), length(mods)))
    }
    names(mods) <- as.character(model_names)
  } else {
    names(mods) <- sapply(
      as.list(mcall)[which(c(FALSE, TRUE, modp))],
      function(x) deparse(x)
    )
  }
  # TDJ: Add user-supplied h1 model, if it exists
  if (user_h1_exists) mods$user_h1 <- object@external$h1.model

  # ensure model names are unique (they are used as row.names later)
  names(mods) <- make.unique(names(mods))

  # casewise model classes (data-defined parameters, random slopes): no
  # chi-square test statistics exist; compare the loglikelihoods directly
  casewise_flags <- vapply(mods, lav_object_casewise_flag, logical(1L))
  if (any(casewise_flags)) {
    return(lav_test_lrt_loglik(mods, casewise_flags = casewise_flags))
  }

  # put them in order (using degrees of freedom)
  ndf <- sapply(mods, function(x) x@test[[1]]$df)
  order_idx <- order(ndf)
  mods <- mods[order_idx]
  ndf <- ndf[order_idx]

  if (lav_test_fmg_is_preset(test)) {
    test <- lav_test_fmg_resolve_preset(
      test, nested = TRUE, ngroups = ngroups
    )
  }

  # here come the checks -- eventually, an option may skip this
  if (TRUE) {
    # 1. same set of observed variables?
    ov_names <- lapply(mods, function(x) {
      sort(lav_object_vnames(x))
    })
    ov <- ov_names[[1L]] # the observed variable names of the first model
    same_ov_flag <- all(sapply(ov_names, function(x) identical(x, ov)))
    if (!same_ov_flag) {
      lav_msg_warn(gettext(
        "some models are based on a different set of observed variables"))
    }

    # 1b. all models fitted to the same data? (in the spirit of
    #     semTools::net(); see GitHub issue #630). The chi-squared
    #     difference test is only valid when all models are fitted to the
    #     same set of sample statistics; we compare (a) the number of
    #     groups, (b) the group labels, (c) the (group-specific) numbers of
    #     observations, and (d) the observed sample statistics themselves.
    #     Only the first (most fundamental) mismatch is reported.
    ngroups_all <- sapply(mods, function(x) x@Data@ngroups)
    glabel_all <- lapply(mods, function(x) x@Data@group.label)
    nobs_all <- lapply(mods, function(x) unname(unlist(x@Data@nobs)))
    meanstructure_all <- sapply(mods, function(x) x@Model@meanstructure)
    condx_all <- sapply(mods, function(x) x@Model@conditional.x)
    if (length(unique(ngroups_all)) > 1L) {
      lav_msg_warn(gettextf(
        "the number of groups differs across models (%s): the chi-squared
         difference test is invalid. See the Details section of ?lavTestLRT
         for an example using the group_equal= argument.",
        lav_msg_view(ngroups_all, "none", qd = FALSE)))
    } else if (!all(sapply(glabel_all, identical, glabel_all[[1L]]))) {
      lav_msg_warn(gettext(
        "the group labels (or their order) differ across models: the
         chi-squared difference test is invalid."))
    } else if (!all(sapply(nobs_all, function(x) {
                 isTRUE(all.equal(x, nobs_all[[1L]]))
               }))) {
      lav_msg_warn(gettextf(
        "the (group-specific) numbers of observations differ across models
         (%s): the chi-squared difference test is invalid. Consider
         refitting all models using the same set of cases (or using
         missing = \"ml\").",
        paste(names(mods), ":", sapply(nobs_all, paste, collapse = " + "),
              collapse = ", ")))
    } else if (same_ov_flag &&
               length(unique(condx_all)) == 1L &&
               length(unique(meanstructure_all)) == 1L) {
      # (d) compare the observed (h1) sample statistics; because the
      # variables may be ordered differently in each model, we compare the
      # sorted values only (following semTools::net())
      sampstat_all <- lapply(mods, function(x) {
        try(sort(unname(unlist(lavTech(x, "sampstat")))), silent = TRUE)
      })
      if (!any(sapply(sampstat_all, inherits, "try-error"))) {
        ref <- sampstat_all[[1L]]
        same_stats_flag <- sapply(sampstat_all, function(x) {
          length(x) == length(ref) &&
            isTRUE(all.equal(x, ref, tolerance = 1e-6))
        })
        if (!all(same_stats_flag)) {
          lav_msg_warn(gettext(
            "the observed sample statistics differ across models (the
             models do not appear to be fitted to the same data): the
             chi-squared difference test is invalid."))
        }
      }
    }
    # 2. nested models? verify with the NET procedure (Bentler & Satorra,
    #    2010; Asparouhov & Muthen, 2019): the less restricted model must
    #    be able to exactly reproduce the model-implied moments of the more
    #    restricted model. Only a *conclusive* non-nesting verdict triggers
    #    a warning; pairs that cannot be checked are skipped silently
    #    (details are available through lavTestNET()).
    #    For pairs with EQUAL degrees of freedom, we check equivalence
    #    instead (nesting in both directions); the verdict is stored in
    #    equiv_status, and reported near the end (where the p-value of
    #    such pairs is set to NA).
    equiv_status <- rep(as.logical(NA), length(mods))
    if (isTRUE(check_nested) && type != "cf") {
      for (m in seq_len(length(mods) - 1L)) {
        net_out <- try(
          lav_test_net_pair(m1 = mods[[m]], m0 = mods[[m + 1L]]),
          silent = TRUE
        )
        if (inherits(net_out, "try-error")) {
          next
        }
        if (ndf[m + 1L] == ndf[m]) {
          # equal df: equivalent if (and only if) nested in both directions
          net_rev <- try(
            lav_test_net_pair(m1 = mods[[m + 1L]], m0 = mods[[m]]),
            silent = TRUE
          )
          if (inherits(net_rev, "try-error")) {
            next
          }
          if (isTRUE(net_out$nested) && isTRUE(net_rev$nested)) {
            equiv_status[m + 1L] <- TRUE
          } else if (isFALSE(net_out$nested) || isFALSE(net_rev$nested)) {
            equiv_status[m + 1L] <- FALSE
          }
        } else if (isFALSE(net_out$nested)) {
          lav_msg_warn(gettextf(
            "model %1$s does not appear to be nested within model %2$s:
             the less restricted model cannot exactly reproduce the
             model-implied moments of the more restricted model (NET check;
             fit function value = %3$s). The chi-squared difference test
             may be invalid. (Use check_nested = FALSE to skip this
             check.)",
            dQuote(names(mods)[m + 1L]), dQuote(names(mods)[m]),
            format(net_out$fx, digits = 3L)))
        }
      }
    }

    # 3. all meanstructure?
    mean_structure <- sapply(mods, lavInspect, "meanstructure")
    if (sum(mean_structure) > 0L &&
      sum(mean_structure) < length(mean_structure)) {
      lav_msg_warn(gettext("not all models have a meanstructure"))
    }

    # 4. all converged?
    if (!all(sapply(mods, lavInspect, "converged"))) {
      lav_msg_warn(gettext("not all models converged"))
    }
  }

  if (type == "chisq" && lav_test_fmg_is_fmg(test)) {
    return(lav_test_lrt_fmg(
      mods = mods,
      test = test,
      method = method,
      method_orig = method_orig,
      estimator = estimator,
      ntotal = ntotal,
      ngroups = ngroups,
      missing = object@Options$missing
    ))
  }

  mods_scaled <- unlist(lapply(mods, function(x) {
    any(lav_test_scaled_names %in%
      unlist(sapply(slot(x, "test"), "[[", "test")))
  }))

  if (all(mods_scaled | ndf == 0) && any(mods_scaled)) {
    # Note: if df=0, test is not really robust, hence the above condition
    scaled <- TRUE
    # which test to choose by default?
    # i.e., not determined by method=
    # (read from the first model with df > 0; when all models are
    # saturated, from the first scaled model: the difference is zero anyway)
    ref_idx <- which(ndf > 0)[1]
    if (is.na(ref_idx)) {
      ref_idx <- which(mods_scaled)[1]
    }
    scaled_list <- sapply(mods[[ref_idx]]@test,
                         function(x) !is.null(x$scaled.test.stat))
    if (!any(scaled_list)) {
      # no test entry carries a scaled.test.stat field (eg PML objects
      # created before 0.7-1): fall back to matching the scaled-test names
      scaled_list <- sapply(mods[[ref_idx]]@test,
        function(x) x$test[1] %in% lav_test_scaled_names)
    }
    scaled_idx <- which(scaled_list)[[1]]
    default_test <- object@test[[scaled_idx]]$test
    if (test == "default") {
      test_1 <- default_test
    } else if (!test %in% c("satorra.bentler", "yuan.bentler",
     "yuan.bentler.mplus", "mean.var.adjusted", "scaled.shifted",
     "mean.var.adjusted.corrected", "scaled.shifted.corrected")) {
      lav_msg_stop(gettextf(
        "test = %s not found in object. See available tests in
        lavInspect(object, \"options\")$test.", dQuote(test)))
    } else {
      test_1 <- test
    }

    ## is the test available from all models?
    check_scaled <- unlist(lapply(mods, function(x) {
      test_1 %in% unlist(sapply(slot(x, "test"), "[[", "test"))
    }))

    if (any(!check_scaled)) {
      lav_msg_stop(gettextf(
        "test = %1$s not found in model(s): %2$s. Find available tests per model
        using lavInspect(fit, \"options\")$test.", dQuote(test),
        lav_msg_view(names(mods)[which(!check_scaled)], "none")))
    }

  } else if (!any(mods_scaled)) { # thanks to R.M. Bee to fix this
    scaled <- FALSE
    # if the user explicitly requested a robust difference test, but none of
    # the models were fitted with a robust (scaled) test statistic, the
    # method= argument cannot be honored: warn that it is ignored and a
    # standard (regular) chi-squared difference test is computed instead
    # (see GitHub issue #383)
    if (method %in% c("satorra2000", "satorrabentler2001",
                      "satorrabentler2010", "meanvaradjustedplrt")) {
      lav_msg_warn(gettextf(
        "method = %s requires robust test statistics, but none of the models
        were fitted with a robust test; the method= argument is ignored, and a
        standard (regular) chi-squared difference test is computed instead.",
        dQuote(method_orig)))
    }
    test_1 <- "standard"
    method <- "standard"
  } else {
    lav_msg_stop(gettext(
      "some models (but not all) have scaled test statistics"))
  }

  if (type %in% c("browne.residual.adf", "browne.residual.nt",
                  "browne.residual.adf.model", "browne.residual.nt.model")) {
    scaled <- FALSE
    method <- "standard"
  }

  if (method == "standard") {
    scaled <- FALSE
  }

  # select method
  if (method == "default") {
    if (estimator == "PML") {
      method <- "mean.var.adjusted.PLRT"
    } else if (scaled) {
      if (test_1 %in% c(
        "satorra.bentler", "yuan.bentler",
        "yuan.bentler.mplus"
      )) {
        method <- "satorra.bentler.2001"
      } else {
        method <- "satorra.2000"
        if (test_1 %in% c(
          "mean.var.adjusted.corrected", "scaled.shifted.corrected"
        )) {
          # the corrected (Hayakawa 2018) trace estimator is not (yet)
          # available for difference tests
          lav_msg_warn(gettext(
            "the difference test uses the standard (uncorrected) trace
            estimates, not the corrected (Hayakawa 2018) versions."))
        }
      }
    } else {
      # nothing to do
    }
  } else if (method == "meanvaradjustedplrt" ||
    method == "mean.var.adjusted.PLRT") {
    method <- "mean.var.adjusted.PLRT"
    stopifnot(estimator == "PML")
  } else if (method == "satorra2000") {
    method <- "satorra.2000"
  } else if (method == "satorrabentler2001") {
    method <- "satorra.bentler.2001"
  } else if (method == "satorrabentler2010") {
    method <- "satorra.bentler.2010"

    ## only option left:
  } else if (method != "standard") {
    lav_msg_stop(
      gettextf("Unknown method for scaled difference test: %s.", method))
  }

  ## in case users specify method= or test= (but still type="chisq"),
  ## make sure the arguments are consistent for scaled tests
  if (method %in% c("satorra.bentler.2001", "satorra.bentler.2010") && scaled &&
    (!test_1 %in% c("satorra.bentler", "yuan.bentler", "yuan.bentler.mplus"))) {
    lav_msg_stop(gettextf(
      "method = %s only available when models are fitted with test =
      \"satorra.bentler\", \"yuan.bentler\", or \"yuan.bentler.mplus\".",
      dQuote(method)))
  } else {
    ## method="satorra.2000" still available when test_1 != scaled_shifted
    ## Or !scaled, so nothing to do.
  }

  # NOTE: when scaled = FALSE, method has already been reset to "standard"
  # above (either because none of the models used a robust test statistic --
  # in which case a warning was issued -- or because the user explicitly
  # requested method = "standard" or a Browne residual type). So there is no
  # need to check for a robust method here anymore.

  # which models have used a MEANSTRUCTURE?
  mods_meanstructure <- sapply(mods, function(x) {
    unlist(slot(
      slot(x, "Model"),
      "meanstructure"
    ))
  })
  if (!all(mods_meanstructure) && sum(mods_meanstructure) != 0) {
    lav_msg_stop(gettext("some models (but not all) have a meanstructure"))
  }

  # collect statistics for each model
  if (type == "chisq") {
    df_1 <- sapply(mods, function(x) slot(x, "test")[[1]]$df)
    stat_1 <- sapply(mods, function(x) slot(x, "test")[[1]]$stat)
  } else if (type %in% c("browne.residual.nt", "browne.residual.adf",
                         "browne.residual.nt.model",
                         "browne.residual.adf.model")) {
    testlist <- lapply(
      mods,
      function(x) lavTest(x, test = type, drop_list_single = FALSE)
    )
    df_1 <- sapply(testlist, function(x) x[[type]]$df)
    stat_1 <- sapply(testlist, function(x) x[[type]]$stat)
  } else if (type == "cf") {
    tmp <- lapply(mods, lavTablesFitCf)
    stat_1 <- unlist(tmp)
    df_1 <- unlist(lapply(tmp, attr, "DF"))
  } else {
    lav_msg_stop(gettextf("test type unknown: %s", type))
  }

  # difference statistics
  stat_delta <- stat_delta_orig <- c(NA, diff(stat_1))
  df_delta <- df_delta_orig <- c(NA, diff(df_1))

  # check for negative values in stat_delta
  # but with a tolerance (0.6-12)!
  if (any(stat_delta[-1] < -1 * .Machine$double.eps^(1 / 3))) {
    lav_msg_warn(gettextf(
      "Some restricted models fit better than less restricted models; either
      these models are not nested, or the less restricted model failed to reach
      a global optimum. Smallest difference = %s.", min(stat_delta[-1])))
  }

  # prepare for scaling versions
  if (method == "satorra.2000" && scaled_shifted) {
    a_delta <- b_delta <- rep(as.numeric(NA), length(stat_1))
    c_delta <- NULL
  } else if (method %in% c("satorra.bentler.2001",
           "satorra.bentler.2010", "satorra.2000")) {
    c_delta <- rep(as.numeric(NA), length(stat_1))
  } else {
    # eg method = "mean.var.adjusted.PLRT" or "standard": no scaling
    # attributes (c_delta is consulted below, so it must exist)
    c_delta <- NULL
  }

  # correction for scaled test statistics
  if (type == "chisq" && scaled) {
    if (method == "satorra.bentler.2001") {
      # use formula from Satorra & Bentler 2001
      for (m in seq_len(length(mods) - 1L)) {
        out <- lav_test_diff_sb2001(mods[[m]], mods[[m + 1]],
                                                # in case not @test[[2]]:
                                                test = test_1)
        stat_delta[m + 1] <- out$T.delta
        df_delta[m + 1] <- out$df.delta
        c_delta[m + 1] <- out$scaling.factor
      }
    } else if (method == "mean.var.adjusted.PLRT") {
      for (m in seq_len(length(mods) - 1L)) {
        out <- lav_pml_test_plrt(mods[[m]], mods[[m + 1]])
        stat_delta[m + 1] <- out$FSMA.PLRT
        df_delta[m + 1] <- out$adj.df
      }
    } else if (method == "satorra.bentler.2010") {
      for (m in seq_len(length(mods) - 1L)) {
        out <- lav_test_diff_sb2010(mods[[m]], mods[[m + 1]],
          test = test_1, # in case not @test[[2]]
          h1 = FALSE
        ) # must be F

        stat_delta[m + 1] <- out$T.delta
        df_delta[m + 1] <- out$df.delta
        c_delta[m + 1] <- out$scaling.factor
      }
    } else if (method == "satorra.2000") {
      for (m in seq_len(length(mods) - 1L)) {
        if (test_1 %in% c(
          "satorra.bentler", "yuan.bentler",
          "yuan.bentler.mplus"
        )) {
          satterthwaite <- FALSE
        } else {
          satterthwaite <- TRUE
         }
        out <- lav_test_diff_satorra2000(mods[[m]], mods[[m + 1]],
          h1 = TRUE,
          satterthwaite = satterthwaite,
          scaled_shifted = scaled_shifted,
          a_method = a_method
        )
        stat_delta[m + 1] <- out$t_delta
        df_delta[m + 1] <- out$df_delta
        if (scaled_shifted) {
          a_delta[m + 1] <- out$a
          b_delta[m + 1] <- out$b
        } else {
          c_delta[m + 1] <- out$scaling.factor
        }
      }
    }
  }

  # check if the scaled difference test failed somehow for ANY pair of
  # models (eg a negative scaling factor, which lav_test_diff_sb2001()
  # replaces by NA); in that case we fall back to the unscaled difference
  # test for the whole table, and we RESTORE the unscaled statistics and
  # degrees of freedom (the scaled versions were divided by the NA factor)
  if (type == "chisq" && scaled && length(mods) > 1L) {
    if (method == "satorra.2000" && scaled_shifted) {
      failed_flag <- is.na(a_delta[-1])
    } else if (!is.null(c_delta)) {
      failed_flag <- is.na(c_delta[-1])
    } else {
      # eg method = "mean.var.adjusted.PLRT": nothing to check
      failed_flag <- logical(length(mods) - 1L)
    }
    if (any(failed_flag)) {
      # only mention the fallback if the failure is not merely due to
      # identical degrees of freedom (which gets its own warning below)
      if (any(failed_flag & df_delta_orig[-1] != 0L)) {
        lav_msg_warn(gettext(
          "the scaled chi-squared difference test could not be computed
          (undefined scaling factor); the unscaled chi-squared difference
          test is reported instead."))
      }
      scaled <- FALSE
      stat_delta <- stat_delta_orig
      df_delta <- df_delta_orig
    }
  }


  # unname
  stat_delta <- unname(stat_delta)
  # zap small values (for near-zero values) (anova class does not use rounding)
  stat_delta <- round(stat_delta, 10)
  df_delta <- unname(df_delta)
  stat_delta_orig <- unname(stat_delta_orig)
  df_delta_orig <- unname(df_delta_orig)
  if (scaled && !is.null(c_delta)) {
    c_delta <- unname(c_delta)
  }

  # Pvalue
  pvalue_delta <- pchisq(stat_delta, df_delta, lower.tail = FALSE)

  # new in 0.6-13: RMSEA (RMSEA.D or RDR)
  if (object@Options$missing == "listwise") {
    if (scaled && !is.null(c_delta)) {
      c_hat <- c_delta[-1]
    } else {
      c_hat <- rep(1, length(stat_delta_orig) - 1L)
    }
    rmsea_delta <- c(NA, lav_fit_rmsea(
      x2 = stat_delta_orig[-1],
      df = df_delta_orig[-1],
      n = ntotal,
      g = ngroups,
      c_hat = c_hat
    ))
  }

  # AIC/BIC
  aic <- bic <- rep(NA, length(mods))
  if (estimator == "ML") {
    aic <- sapply(mods, FUN = AIC)
    bic <- sapply(mods, FUN = BIC)
  } else if (estimator == "PML") {
    out_1 <- lapply(mods, lav_pml_object_aic_bic)
    aic <- sapply(out_1, "[[", "PL_AIC")
    bic <- sapply(out_1, "[[", "PL_BIC")
  }

  if (estimator == "PML") {
    val <- data.frame(
      Df = df_1,
      PL_AIC = aic,
      PL_BIC = bic,
      Chisq = stat_1,
      "Chisq diff" = stat_delta,
      "Df diff" = df_delta,
      "Pr(>Chisq)" = pvalue_delta,
      row.names = names(mods),
      check.names = FALSE
    )
  } else if (object@Options$missing == "listwise") {
    val <- data.frame(
      Df = df_1,
      AIC = aic,
      BIC = bic,
      Chisq = stat_1,
      "Chisq diff" = stat_delta,
      "RMSEA" = rmsea_delta,
      "Df diff" = df_delta,
      "Pr(>Chisq)" = pvalue_delta,
      row.names = names(mods),
      check.names = FALSE
    )
  } else {
    val <- data.frame(
      Df = df_1,
      AIC = aic,
      BIC = bic,
      Chisq = stat_1,
      "Chisq diff" = stat_delta,
      #"RMSEA" = rmsea_delta, # if missing, not yet...
      "Df diff" = df_delta,
      "Pr(>Chisq)" = pvalue_delta,
      row.names = names(mods),
      check.names = FALSE
    )
  }

  # catch df_delta == 0 cases (reported by Florian Zsok in Zurich)
  # but only if there are no inequality constraints! (0.6-1)
  idx <- which(val[, "Df diff"] == 0)
  if (length(idx) > 0L) {
    # remove models with inequality constraints
    ineq_idx <- which(sapply(lapply(mods, function(x) {
      slot(slot(x, "Model"), "x.cin.idx")
    }), length) > 0L)
    rm_idx <- which(idx %in% ineq_idx)
    if (length(rm_idx) > 0L) {
      idx <- idx[-rm_idx]
    }
  }
  if (length(idx) > 0L) {
    val[idx, "Pr(>Chisq)"] <- as.numeric(NA)
    # if the NET check (see above) reached a verdict for such a pair,
    # report it; otherwise fall back to the generic warning
    generic_flag <- FALSE
    for (i in idx) {
      if (isTRUE(equiv_status[i])) {
        lav_msg_warn(gettextf(
          "models %1$s and %2$s are equivalent: they imply the same set of
           moment structures (NET check), and the chi-squared difference
           test between them is meaningless.",
          dQuote(names(mods)[i - 1L]), dQuote(names(mods)[i])))
      } else if (isFALSE(equiv_status[i])) {
        lav_msg_warn(gettextf(
          "models %1$s and %2$s have the same degrees of freedom, but they
           are not equivalent (NET check): the chi-squared difference test
           between them is invalid.",
          dQuote(names(mods)[i - 1L]), dQuote(names(mods)[i])))
      } else {
        generic_flag <- TRUE
      }
    }
    if (generic_flag) {
      lav_msg_warn(gettext("some models have the same degrees of freedom"))
    }
  }

  if (type == "chisq") {
    if (scaled) {
      txt <- paste("The ", dQuote("Chisq"), " column contains standard ",
        "test statistics, not the robust test that should be ",
        "reported per model. A robust difference test is a ",
        "function of two standard (not robust) statistics.",
        sep = ""
      )
      # describe the difference test that is actually computed, so the title
      # is not misleading (see GitHub issue #523). For method="satorra.2000"
      # the exact statistic depends on both scaled_shifted= and the test that
      # was used to fit the models (test_1); see lav_test_diff_satorra2000().
      if (method == "satorra.2000" && scaled_shifted) {
        stat_label <- "Scaled and Shifted"
      } else if (method == "satorra.2000" &&
        !test_1 %in% c("satorra.bentler", "yuan.bentler",
          "yuan.bentler.mplus")) {
        # satterthwaite-style (mean and variance adjusted) difference test
        stat_label <- "Mean and Variance Adjusted"
      } else if (method == "mean.var.adjusted.PLRT") {
        stat_label <- "Mean and Variance Adjusted"
      } else {
        # satorra.bentler.2001 / satorra.bentler.2010, or satorra.2000 with a
        # satorra.bentler/yuan.bentler test: a (Satorra-Bentler) scaled test
        stat_label <- "Scaled"
      }
      attr(val, "heading") <-
        paste("\n", stat_label, " Chi-Squared Difference Test (method = ",
          dQuote(method), ")\n\n",
          lav_msg(paste("lavaan NOTE:", txt), showheader = TRUE),
          "\n",
          sep = ""
        )
      if (method == "satorra.2000" && scaled_shifted) {
        attr(val, "scale") <- a_delta
        attr(val, "shift") <- b_delta
      } else if (method %in% c("satorra.bentler.2001",
                "satorra.bentler.2010", "satorra.2000")) {
        attr(val, "scale") <- c_delta
      }
    } else {
      attr(val, "heading") <- "\nChi-Squared Difference Test\n"
    }
  } else if (type == "browne.residual.adf") {
    attr(val, "heading") <-
      "\nChi-Squared Difference Test based on Browne's residual (ADF) Test\n"
  } else if (type == "browne.residual.adf.model") {
    attr(val, "heading") <- paste0("\nChi-Squared Difference Test based on ",
      "Browne's residual (ADF, model-based) Test\n")
  } else if (type == "browne.residual.nt") {
    attr(val, "heading") <-
      "\nChi-Squared Difference Test based on Browne's residual (NT) Test\n"
  } else if (type == "browne.residual.nt.model") {
    attr(val, "heading") <- paste0("\nChi-Squared Difference Test based on ",
      "Browne's residual (NT, model-based) Test\n")
  } else if (type == "cf") {
    colnames(val)[c(3, 4)] <- c("Cf", "Cf diff")
    attr(val, "heading") <- "\nCf Difference Test\n"
  }

  # bookkeeping attributes (new in 0.7-3): which difference test was
  # computed, so that developers (eg semTools) do not need to parse the
  # heading; "type" is the canonical type, "method" the method that was
  # actually used ("standard" for an unscaled difference test), "test"
  # the (scaled) test statistic the difference test was based on
  # ("standard" if unscaled)
  attr(val, "type") <- type
  attr(val, "method") <- if (scaled) method else "standard"
  attr(val, "test") <- if (scaled) test_1 else "standard"
  attr(val, "scaled") <- scaled

  class(val) <- c("anova", class(val))

  val
}


# anova table for a single model
lav_test_lrt_single_model <- function(object, method = "default",
                                      test = "default", type = "Chisq") {
  estimator <- object@Options$estimator

  aic <- bic <- c(NA, NA)
  if (estimator == "ML") {
    aic <- c(NA, AIC(object))
    bic <- c(NA, BIC(object))
  }

  ## determine which @test element
  tn <- names(object@test)
  if (is.null(tn)) {
    tn <- "standard" # for lavaan <0.6 objects
  }
  if (length(tn) == 1L) {
    test_1 <- 1L # only choice

    ## More than 1.  Cycle through possible user specifications:
  } else if (method[1] == "standard") {
    test_1 <- 1L
  } else if (grepl("browne", type, fixed = TRUE) && type %in% tn) {
    test_1 <- type
  } else if (test %in% tn) {
    test_1 <- test
  } else {
    ## Nothing explicitly (or validly) requested, but there is > 1 test:
    ## take the first scaled test if any (the old default was position
    ## [[2]], but a non-scaled additional test, e.g. browne.residual.*,
    ## should never override the standard test); without a scaled test,
    ## honor the standard.test option (which may be a browne.residual.*
    ## test, e.g. for the (D)WLS/ULS-continuous and MGM estimators)
    scaled_idx <- which(vapply(
      object@test,
      function(x) !is.null(x$scaling.factor),
      logical(1L)
    ))
    standard_test <- object@Options$standard.test
    if (length(scaled_idx) > 0L) {
      test_1 <- tn[scaled_idx[1]]
    } else if (!is.null(standard_test) && standard_test != "standard" &&
               standard_test %in% tn) {
      test_1 <- standard_test
    } else {
      test_1 <- 1L
    }
  }

  ## anova table
  val <- data.frame(
    Df = c(0, object@test[[test_1]]$df),
    AIC = aic,
    BIC = bic,
    Chisq = c(0, object@test[[test_1]]$stat),
    "Chisq diff" = c(NA, object@test[[test_1]]$stat),
    "Df diff" = c(NA, object@test[[test_1]]$df),
    "Pr(>Chisq)" = c(NA, object@test[[test_1]]$pvalue),
    row.names = c("Saturated", "Model"),
    check.names = FALSE
  )
  ## scale/shift attributes
  if (!is.null(object@test[[test_1]]$scaling.factor)) {
    attr(val, "scale") <- c(NA, object@test[[test_1]]$scaling.factor)
  }
  if (!is.null(object@test[[test_1]]$shift.parameter)) {
    attr(val, "shift") <- c(NA, object@test[[test_1]]$shift.parameter)
  }

  ## heading
  if (grepl(pattern = "browne", x = test_1, fixed = TRUE)) {
    attr(val, "heading") <- object@test[[test_1]]$label

  } else if (test_1 == 1L) {
    attr(val, "heading") <- "Chi-Squared Test Statistic (unscaled)\n"

  } else {
    label <- object@test[[test_1]]$label
    attr(val, "heading") <- paste0("Chi-Squared Test Statistic (scaled",
                                   ifelse(test_1 == "scaled.shifted",
                                          yes = " and shifted)", no = ")"),
                                   ifelse(is.null(label),
                                          yes = "\n", no = paste("\n ", label)),
                                   "\n")
  }

  # bookkeeping attributes (new in 0.7-3); see lavTestLRT()
  test_name <- object@test[[test_1]]$test
  if (is.null(test_name)) {
    test_name <- "standard" # for lavaan <0.6 objects
  }
  if (grepl(pattern = "browne", x = test_name, fixed = TRUE)) {
    attr(val, "type") <- test_name
  } else {
    attr(val, "type") <- "chisq"
  }
  attr(val, "method") <- "standard" # no difference test
  attr(val, "test") <- test_name
  attr(val, "scaled") <- !is.null(object@test[[test_1]]$scaling.factor)

  class(val) <- c("anova", class(val))

  val
}

lav_test_lrt_fmg <- function(mods, test = "pall_ug_ml", method = "default",
                             method_orig = method,
                             estimator = "ML", ntotal = NULL,
                             ngroups = NULL, missing = "listwise") {
  if (!method %in% c("default", "standard", "satorra2000")) {
    lav_msg_stop(gettextf(
      "FMG nested tests require method= %1$s, %2$s, or %3$s; found %4$s.",
      dQuote("default"), dQuote("standard"), dQuote("satorra.2000"),
      dQuote(method_orig)
    ))
  }
  invisible(lapply(
    mods,
    function(x) {
      lav_test_fmg_check_estimator(x@Options, context = "FMG nested tests")
      lav_test_fmg_check_mi(x@Options, context = "FMG nested tests")
    }
  ))
  estimators <- vapply(mods, function(x) x@Options$estimator.orig,
                       character(1L))
  if (length(unique(estimators)) > 1L) {
    lav_msg_stop(gettextf(
      "FMG nested tests require all models to use the same estimator; found %1$s.",
      lav_msg_view(unique(estimators), "and")
    ))
  }

  parsed <- lav_test_fmg_parse(test)
  chisq <- lav_test_fmg_resolve_chisq(parsed, lavoptions = mods[[1]]@Options)
  unbiased <- lav_test_fmg_resolve_unbiased(
    parsed, lavoptions = mods[[1]]@Options
  )
  label <- lav_test_fmg_label(parsed, unbiased = unbiased, chisq = chisq)
  heading_label <- sub(" p-value test \\(", "; ", label)
  heading_label <- sub("\\)$", "", heading_label)

  if (chisq == "rls") {
    TESTlist <- lapply(
      mods,
      function(x) lav_test_fmg_browne_nt_model(lavobject = x)
    )
    Df <- sapply(TESTlist, function(x) x$df)
    STAT <- sapply(TESTlist, function(x) x$stat)
  } else {
    Df <- sapply(mods, function(x) slot(x, "test")[[1]]$df)
    STAT <- sapply(mods, function(x) slot(x, "test")[[1]]$stat)
  }

  stat_delta <- stat_delta_orig <- c(NA, diff(STAT))
  df_delta <- df_delta_orig <- c(NA, diff(Df))
  pvalue_delta <- rep(as.numeric(NA), length(mods))

  if (length(mods) > 1L) {
    for (m in seq_len(length(mods) - 1L)) {
      out <- lav_test_fmg_nested(
        m0 = mods[[m + 1L]],
        m1 = mods[[m]],
        test = test
      )
      stat_delta[m + 1L] <- out$stat
      df_delta[m + 1L] <- out$df
      pvalue_delta[m + 1L] <- out$pvalue
    }
  }

  stat_delta <- round(unname(stat_delta), 10)
  df_delta <- unname(df_delta)
  stat_delta_orig <- unname(stat_delta_orig)
  df_delta_orig <- unname(df_delta_orig)

  aic <- bic <- rep(NA, length(mods))
  if (estimator == "ML") {
    aic <- sapply(mods, FUN = AIC)
    bic <- sapply(mods, FUN = BIC)
  } else if (estimator == "PML") {
    OUT <- lapply(mods, lav_pml_object_aic_bic)
    aic <- sapply(OUT, "[[", "PL_AIC")
    bic <- sapply(OUT, "[[", "PL_BIC")
  }

  if (missing == "listwise") {
    rmsea_delta <- c(NA, lav_fit_rmsea(
      x2 = stat_delta_orig[-1],
      df = df_delta_orig[-1],
      n = ntotal,
      g = ngroups,
      c_hat = rep(1, length(stat_delta_orig) - 1L)
    ))

    val <- data.frame(
      Df = Df,
      AIC = aic,
      BIC = bic,
      Chisq = STAT,
      "Chisq diff" = stat_delta,
      "RMSEA" = rmsea_delta,
      "Df diff" = df_delta,
      "Pr(>Chisq)" = pvalue_delta,
      row.names = names(mods),
      check.names = FALSE
    )
  } else {
    val <- data.frame(
      Df = Df,
      AIC = aic,
      BIC = bic,
      Chisq = STAT,
      "Chisq diff" = stat_delta,
      "Df diff" = df_delta,
      "Pr(>Chisq)" = pvalue_delta,
      row.names = names(mods),
      check.names = FALSE
    )
  }

  idx <- which(val[, "Df diff"] == 0)
  if (length(idx) > 0L) {
    val[idx, "Pr(>Chisq)"] <- as.numeric(NA)
    lav_msg_warn(gettext("some models have the same degrees of freedom"))
  }

  txt <- if (chisq == "rls") {
    paste("The ", dQuote("Chisq"), " column contains source RLS ",
      "test statistics, not the FMG test that should be reported per ",
      "model. An FMG difference test is a function of two source ",
      "statistics.",
      sep = ""
    )
  } else {
    paste("The ", dQuote("Chisq"), " column contains standard ",
      "test statistics, not the FMG test that should be reported per ",
      "model. An FMG difference test is a function of two standard ",
      "(not FMG) statistics.",
      sep = ""
    )
  }
  note <- paste(strwrap(
    paste("lavaan NOTE:", txt),
    width = getOption("width", 80L) - 3L
  ), collapse = "\n")
  note <- paste0(
    "lavaan->lavTestLRT():  \n   ",
    gsub("\n", "\n   ", note, fixed = TRUE)
  )
  attr(val, "heading") <- paste0(
    "\nFMG Chi-Squared Difference Test (", heading_label, ")\n\n",
    note,
    "\n"
  )

  # bookkeeping attributes (new in 0.7-3); see lavTestLRT()
  attr(val, "type") <- "chisq"
  attr(val, "method") <- "fmg"
  attr(val, "test") <- test
  attr(val, "scaled") <- FALSE

  class(val) <- c("anova", class(val))

  val
}


# likelihood ratio test(s) based on the loglikelihoods of the models
# (casewise model classes, where no chi-square test statistic exists):
# the models are ordered by their number of free parameters; each pair of
# consecutive models is compared by 2 * (logl_larger - logl_smaller) on
# npar_larger - npar_smaller degrees of freedom
lav_test_lrt_loglik <- function(mods, casewise_flags = NULL) {
  if (is.null(casewise_flags)) {
    casewise_flags <- vapply(mods, lav_object_casewise_flag, logical(1L))
  }
  if (!all(casewise_flags)) {
    lav_msg_stop(gettext(
      "casewise-likelihood models (data-defined parameters, random slopes)
       can not be compared with models fitted to summary statistics: their
       loglikelihoods are not on the same scale."))
  }
  # loglikelihoods
  logl <- vapply(mods, function(m) {
    if (is.null(m@loglik$loglik)) NA_real_ else m@loglik$loglik
  }, numeric(1L))
  if (anyNA(logl)) {
    lav_msg_stop(gettextf(
      "no loglikelihood available for model(s): %s.",
      lav_msg_view(names(mods)[is.na(logl)], "none")))
  }
  npar <- vapply(mods, function(m) as.numeric(m@loglik$npar), numeric(1L))
  ntotal <- vapply(mods, function(m) as.numeric(m@loglik$ntotal),
                   numeric(1L))
  if (length(unique(ntotal)) > 1L) {
    lav_msg_stop(gettext(
      "the models were not fitted to the same number of observations."))
  }
  conv <- vapply(mods, function(m) isTRUE(m@optim$converged), logical(1L))
  if (!all(conv)) {
    lav_msg_warn(gettextf(
      "model(s) did not converge: %s.",
      lav_msg_view(names(mods)[!conv], "none")))
  }
  # same observed variables?
  ov_names <- lapply(mods, function(x) sort(lav_object_vnames(x)))
  if (!all(vapply(ov_names, identical, logical(1L), ov_names[[1L]]))) {
    lav_msg_warn(gettext(
      "some models are based on a different set of observed variables"))
  }

  # order: the least restricted model (most parameters) first
  order_idx <- order(npar, decreasing = TRUE)
  mods <- mods[order_idx]
  logl <- logl[order_idx]
  npar <- npar[order_idx]

  n_mods <- length(mods)
  stat_delta <- c(NA_real_, 2 * (logl[-n_mods] - logl[-1L]))
  df_delta <- c(NA_real_, npar[-n_mods] - npar[-1L])
  if (any(df_delta[-1L] <= 0)) {
    lav_msg_warn(gettext(
      "some models have the same number of free parameters; the
       likelihood ratio test is not meaningful for these pairs."))
  }
  if (any(stat_delta[-1L] < -1e-6)) {
    lav_msg_warn(gettext(
      "the loglikelihood of a more restricted model exceeds that of a less
       restricted model: the models may not be nested, or a model has not
       converged."))
  }
  pvalue_delta <- pchisq(stat_delta, df_delta, lower.tail = FALSE)
  pvalue_delta[!is.na(df_delta) & df_delta <= 0] <- NA_real_

  aic <- vapply(mods, function(m) AIC(m), numeric(1L))
  bic <- vapply(mods, function(m) BIC(m), numeric(1L))

  val <- data.frame(
    Npar = npar,
    AIC = aic,
    BIC = bic,
    logLik = logl,
    "Chisq diff" = stat_delta,
    "Df diff" = df_delta,
    "Pr(>Chisq)" = pvalue_delta,
    row.names = names(mods),
    check.names = FALSE
  )
  attr(val, "heading") <- paste0(
    "\n", gettext("Likelihood Ratio Test (casewise loglikelihoods)"), "\n")
  attr(val, "type") <- "Chisq"
  attr(val, "method") <- "standard"
  attr(val, "test") <- "standard"
  attr(val, "scaled") <- FALSE
  class(val) <- c("anova", class(val))
  val
}
