# here, we generate new models based on the original model in lavobject
# 1. the independence model
# 2. the unrestricted model
# 3. model + extra parameters (for modindices/lavTestScore)
# 4. catML fit based on DWLS fit (for robust RMSEA/CFI)


# 1. fit an 'independence/baseline' model
#    note that for ML (and ULS and DWLS), the 'estimates' of the
#    independence model are simply the observed variances
#    but for GLS and WLS, this is not the case!!
#
#  - YR 01 Feb 2026: allow for baseline.type = "nested"
lav_object_baseline <- function(object = NULL,
                                # or
                                lavsamplestats = NULL,
                                lavdata = NULL,
                                lavcache = NULL,
                                lavoptions = NULL,
                                lavpartable = NULL,
                                lavh1 = NULL,
                                # local options
                                se = FALSE) {
  # object or slots?
  if (!is.null(object)) {
    stopifnot(inherits(object, "lavaan"))
    object <- lav_object_check_version(object)

    # extract needed slots
    lavsamplestats <- object@SampleStats
    lavdata <- object@Data
    lavcache <- object@Cache
    lavoptions <- object@Options
    lavpartable <- object@ParTable
    lavpta <- object@pta
    lavh1 <- object@h1
    if (is.null(lavoptions$estimator.args)) {
      lavoptions$estimator.args <- list()
    }
  } else {
    lavpta <- lav_pt_attributes(lavpartable)
    lavpartable <- lav_pt_set_cache(lavpartable, lavpta)
  }

  # the penalty terms (if any) belong to the user model
  if (!is.null(lavoptions$estimator.args$penalty)) {
    lavoptions$estimator.args$penalty <- NULL
    lavoptions$estimator.args$pen_se <- NULL
    lavoptions$estimator.args$pen_fun <- NULL
  }
  # the same for the shrinkage of the sample covariance matrix
  if (!is.null(lavoptions$estimator.args$shrinkage)) {
    lavoptions$estimator.args$shrinkage <- NULL
  }

  # if two-level, force conditional.x = FALSE (for now)
  # exception: two-level (D)WLS, where the baseline model supports (and
  # needs) conditional.x
  if (lavdata@nlevels > 1L && lavoptions$conditional.x &&
      !lavoptions$estimator %in% c("WLS", "DWLS", "ULS")) {
    lavoptions$conditional.x <- FALSE
  }

  # Delta-augmented ML mode (correlation + ML-family estimator): the baseline
  # model is a plain covariance-metric independence model (free variances,
  # no ~*~ rows; the samplestats live in the full moment space), so drop
  # the correlation machinery for this fit
  # the baseline model is never aligned (no latent variables)
  if (!is.null(lavoptions$alignment)) {
    lavoptions$alignment <- "none"
  }
  if (isTRUE(lavoptions$.correlation.ml)) {
    lavoptions$correlation <- FALSE
    lavoptions$.correlation.ml <- FALSE
    lavoptions$.correlation.ov <- character(0L)
  }

  # construct parameter table for independence model
  if (!is.null(lavoptions$baseline.type) &&
    lavoptions$baseline.type == "nested") {
    lavpartable <- lav_pt_baseline(
      lavobject = NULL,
      lavpartable = lavpartable, lavh1 = lavh1
    )
  } else {
    lavpartable <- lav_pt_indep_or_unrestricted(
      lavobject = NULL,
      lavdata = lavdata, lavpta = lavpta, lavoptions = lavoptions,
      lavsamplestats = lavsamplestats, lavh1 = lavh1,
      lavpartable = lavpartable, independent = TRUE
    )
    # auxiliary variables (FIML saturated correlates): free the auxiliary
    # covariances in the baseline, so the auxiliary variables stay saturated
    # (the model observed variables remain uncorrelated); see lav_aux.R
    if (length(lavoptions$aux) > 0L) {
      lavpartable <- lav_aux_satcor_baseline(
        indep_partable = lavpartable,
        aux = lavoptions$aux,
        ov_names = lavdata@ov.names,
        ngroups = lavdata@ngroups
      )
    }
  }

  # new in 0.6-6: add lower bounds for ov.var
  if (!is.null(lavoptions$optim.bounds)) {
    lavoptions$bounds <- "doe.maar"
    lavoptions$effect.coding <- "" # to avoid warning
    lavoptions$optim.bounds <- list(lower = "ov.var")
    lavpartable <- lav_pt_add_bounds(
      partable = lavpartable,
      lavh1 = lavh1, lavdata = lavdata,
      lavsamplestats = lavsamplestats, lavoptions = lavoptions
    )
  }

  # new in 0.6-8: if DLS, change to sample-based
  if (lavoptions$estimator == "DLS") {
    if (lavoptions$estimator.args$dls_gamma_nt == "sample") {
      # nothing to do
    } else {
      lavoptions$estimator.args$dls_gamma_nt <- "sample"
      for (g in 1:lavsamplestats@ngroups) {
        # overwrite
        lavsamplestats@WLS.V[[g]] <- lav_dls_wls_v_g(
          m_cov         = lavsamplestats@cov[[g]],
          m_mean        = lavsamplestats@mean[[g]],
          nacov_g       = lavsamplestats@NACOV[[g]],
          dls_a         = lavoptions$estimator.args$dls_a,
          x_idx         = lavsamplestats@x.idx[[g]],
          fixed_x       = lavoptions$fixed.x,
          conditional_x = lavoptions$conditional.x,
          meanstructure = lavoptions$meanstructure
        )
      }
    }
  }

  # se
  if (se) {
    if (lavoptions$se == "none") {
      lavoptions$se <- "standard"
    }
  } else {
    # the baseline standard errors are never used (only the baseline
    # test statistics feed CFI/TLI and friends), so skip the vcov step
    # (since 0.7-1); the scaled/robust tests recompute E.inv, Delta and
    # WLS.V themselves when no vcov is available -- as has always been
    # the case for se = "bootstrap", where the baseline was already
    # fitted with se = "none" since 0.6-20
    # exception: two.stage/robust.two.stage, where the scaled test
    # reuses the two-stage vcov ingredients; keep se as-is there
    if (!any(lavoptions$missing == c("two.stage", "robust.two.stage"))) {
      lavoptions$se <- "none"
    }
  }

  # change options
  lavoptions$h1 <- FALSE # already provided by lavh1
  lavoptions$baseline <- FALSE # of course
  lavoptions$fit.by.level <- FALSE
  lavoptions$loglik <- TRUE # eg for multilevel
  lavoptions$implied <- TRUE # needed for loglik (multilevel)
  lavoptions$check.start <- FALSE
  lavoptions$check.gradient <- FALSE
  lavoptions$check.post <- FALSE
  lavoptions$check.vcov <- FALSE
  lavoptions$optim.bounds <- list() # we already have the bounds
  lavoptions$start <- "default" # don't re-use user-specified starting values
  lavoptions$rstarts <- 0L # no random starts

  # ALWAYS do.fit and set optim.method = "nlminb" (if npar > 0)
  npar <- lav_pt_npar(lavpartable)
  if (npar > 0L) {
    lavoptions$do.fit <- TRUE
    if (lavoptions$optim.method != "noniter") {
      lavoptions$optim.method <- "nlminb"
    }
  } else {
    # perhaps a correlation structure?
    lavoptions$optim.method <- "none"
    lavoptions$optim.force.converged <- TRUE
  }

  # needed?
  if (any(lavpartable$op == "~1")) lavoptions$meanstructure <- TRUE

  # FIXME: it is crucial that the order of the ov's, as returned by
  # lav_object_vnames() remains the same
  # so lav_object_vnames(object) should equal lav_object_vnames(lavpartable)
  # otherwise, we will use the wrong sample statistics!!!
  #
  # this seems ok now, because we first generate the covariances in
  # lavpartable, and they should be in the right order (unlike the
  # intercepts)

  fit <- lavaan(lavpartable,
    slot_options     = lavoptions,
    slot_sample_stats = lavsamplestats,
    slot_data        = lavdata,
    slot_cache       = lavcache,
    sloth1          = lavh1
  )

  fit
}


# map the group/level/block columns of the extra parameters (parsed from the
# add= syntax of lav_object_extended()) to the blocks of the model
#
# - group: if the add= syntax has no 'group:' blocks, the parser has already
#   repeated the parameters for every group (numbered 1, 2, ...), unless the
#   syntax contains 'level:' blocks (then we repeat them here); the numbers
#   are replaced by the group values used in the model (which can be labels)
# - level: if the add= syntax has no 'level:' blocks, the extra parameters
#   are added to the first (within) level only
# - block: always recomputed from the (group, level) combination
lav_object_extended_blocks <- function(add = NULL, partable = NULL,
                                       group_given = TRUE,
                                       level_given = TRUE) {
  group_values <- lav_pt_group_values(partable)
  level_values <- lav_pt_level_values(partable)
  add <- as.data.frame(add, stringsAsFactors = FALSE)

  # match the values used in the add= syntax to the values used in the
  # model: either the same value (label), or its position (1, 2, ...)
  match_values <- function(x, values, what) {
    idx <- match(as.character(x), as.character(values))
    pos <- suppressWarnings(as.integer(as.character(x)))
    use_pos <- is.na(idx) & !is.na(pos) & pos >= 1L & pos <= length(values)
    idx[use_pos] <- pos[use_pos]
    if (anyNA(idx)) {
      lav_msg_stop(gettextf(
        "the %1$s value(s) %2$s in the add= syntax do not correspond to a
         %1$s of the model; the %1$s values of the model are: %3$s.",
        what, lav_msg_view(unique(x[is.na(idx)]), "none"),
        lav_msg_view(values, "none")))
    }
    idx
  }

  # group
  if (!group_given && length(group_values) > 1L) {
    # 'level:' blocks only: repeat the extra parameters for every group
    add <- do.call(rbind, lapply(seq_along(group_values), function(g) {
      add$group <- g
      add
    }))
  }
  g_idx <- match_values(add$group, group_values, "group")

  # level
  if (!level_given) {
    l_idx <- rep(1L, nrow(add))
  } else {
    l_idx <- match_values(add$level, level_values, "level")
  }

  # block (blocks are numbered per group, the levels within each group)
  add$group <- group_values[g_idx]
  add$level <- level_values[l_idx]
  add$block <- as.integer((g_idx - 1L) * length(level_values) + l_idx)
  rownames(add) <- NULL

  add
}

# an extended version of the parameter table of a fitted object: make sure that
# the order of the observed variables is still the order of the original model
lav_pt_keep_ov_order <- function(partable = NULL, object = NULL) {
  ovda <- attr(object@ParTable, "ovda")
  if (is.null(ovda)) {
    # default order (ov_order = "model"): a variable may also move if an extra
    # parameter changes its role (eg a variable that is only part of a
    # covariance, and becomes an indicator of a latent variable)
    ov_orig <- object@pta$vnames$ov
    ov_new <- lav_pt_vnames(partable, "ov", block = seq_along(ov_orig))
    if (!is.list(ov_new)) {
      ov_new <- list(ov_new)
    }
    if (!identical(lapply(ov_orig, as.character),
                   lapply(ov_new, as.character))) {
      ovda <- ov_orig
    }
  }
  if (!is.null(ovda)) {
    attr(partable, "ovda") <- ovda
  }
  partable
}

# 3. extended model (used for modification indices)
#    free_exo = FALSE: if all_free = TRUE, the (fixed) parameters that only
#    concern the exogenous 'x' variables (exo == 1) are not freed
lav_object_extended <- function(object, add = NULL,
                                remove_duplicated = TRUE,
                                all_free = FALSE,
                                free_exo = TRUE,
                                do_fit = FALSE) {
  object <- lav_object_check_version(object)
  # partable original model
  partable <- object@ParTable[c(
    "lhs", "op", "rhs", "free", "exo", "label",
    "plabel"
  )]

  # new in 0.6-3: check for non-parameters
  nonpar_idx <- which(partable$op %in% c("==", ":=", "<", ">", "=p="))

  # always add block/group/level
  if (!is.null(object@ParTable$group)) {
    partable$group <- object@ParTable$group
  } else {
    partable$group <- rep(1L, length(partable$lhs))
    if (length(nonpar_idx) > 0L) {
      partable$group[nonpar_idx] <- 0L
    }
  }
  if (!is.null(object@ParTable$level)) {
    partable$level <- object@ParTable$level
  } else {
    partable$level <- rep(1L, length(partable$lhs))
    if (length(nonpar_idx) > 0L) {
      partable$level[nonpar_idx] <- 0L
    }
  }
  if (!is.null(object@ParTable$block)) {
    partable$block <- object@ParTable$block
  } else {
    partable$block <- rep(1L, length(partable$lhs))
    if (length(nonpar_idx) > 0L) {
      partable$block[nonpar_idx] <- 0L
    }
  }

  # TDJ: Added to prevent error when lav_pt_merge() is called below.
  #      Problematic if object@ParTable is missing one of the requested slots,
  #      which returns a NULL slot with a missing <NA> name.  For example:
  #        example(cfa)
  #        lav_pt_independence(lavdata = fit@Data, lavpta = fit@pta,
  #                                  lavoptions = lavInspect(fit, "options"))
  #     Has no "label" or "plabel" elements.
  empties <- which(sapply(partable, is.null))
  if (length(empties)) {
    partable[empties] <- NULL
  }

  if (all_free) {
    partable$user <- rep(1L, length(partable$lhs))
    non_free_idx <- which(partable$free == 0L & partable$op != "==" &
      partable$op != ":=" & partable$op != "<" &
      partable$op != ">")
    if (!free_exo) {
      non_free_idx <- non_free_idx[partable$exo[non_free_idx] != 1L]
    }
    # (least-squares) correlation structure: the scaling factors are not
    # parameters (free scaling factors imply the ML version of a correlation
    # structure, with different sample statistics)
    if (object@Model@correlation && !object@Model@categorical &&
        !lav_model_delta_free(object@Model)) {
      non_free_idx <- non_free_idx[partable$op[non_free_idx] != "~*~"]
    }
    partable$free[non_free_idx] <- 1L
    partable$user[non_free_idx] <- 10L
  }

  # replace 'start' column, since lav_model will fill these in in GLIST
  partable$start <- lavParameterEstimates(object,
    remove_system_eq = FALSE,
    remove_def = FALSE,
    remove_eq = FALSE,
    remove_ineq = FALSE,
    remove_nonfree = FALSE,
    remove_unused = FALSE
  )$est

  # add new parameters, extend model
  if (is.list(add)) {
    stopifnot(
      !is.null(add$lhs),
      !is.null(add$op),
      !is.null(add$rhs)
    )
    add_1 <- add
  } else if (is.character(add)) {
    ngroups <- lav_pt_ngroups(partable)
    add_orig <- lav_model_pt(add, ngroups = ngroups)
    add_1 <- add_orig[, c("lhs", "op", "rhs", "user", "label")] # minimum

    # always add block/group/level
    if (!is.null(add_orig$group)) {
      add_1$group <- add_orig$group
    } else {
      add_1$group <- rep(1L, length(add_1$lhs))
    }
    if (!is.null(add_orig$level)) {
      add_1$level <- add_orig$level
    } else {
      add_1$level <- rep(1L, length(add_1$lhs))
    }
    if (!is.null(add_orig$block)) {
      add_1$block <- add_orig$block
    } else {
      add_1$block <- rep(1L, length(add_1$lhs))
    }

    remove_idx <- which(add_1$user == 0)
    if (length(remove_idx) > 0L) {
      add_1 <- add_1[-remove_idx, ]
    }

    # models with more than one block: make sure that the group/level/block
    # columns of the extra parameters match the blocks of the model (the
    # block numbers of the parsed 'add' syntax only reflect the blocks that
    # appear in that syntax)
    if (lav_pt_nblocks(partable) > 1L) {
      add_1 <- lav_object_extended_blocks(
        add = add_1, partable = partable,
        group_given = !is.null(add_orig$group),
        level_given = !is.null(add_orig$level)
      )
    }
    add_1$start <- rep(0, nrow(add_1))
    add_1$free <- rep(1, nrow(add_1))
    add_1$user <- rep(10, nrow(add_1))
  }

  # merge
  list_1 <- lav_pt_merge(partable, add_1,
    remove_duplicated = remove_duplicated,
    warn = FALSE
  )

  # remove nonpar?
  # if(remove.nonpar) {
  #    nonpar.idx <- which(LIST$op %in% c("==", ":=", "<", ">"))
  #    if(length(nonpar.idx) > 0L) {
  #        LIST <- LIST[-nonpar.idx,]
  #    }
  # }

  # redo 'free'
  free_idx <- which(list_1$free > 0)
  list_1$free[free_idx] <- seq_along(free_idx)

  # keep the order of the observed variables of the original model (the
  # "ovda" attribute, if any, was lost when the columns were extracted
  # above): the data and sample statistics slots are reused as is, but
  # the extra parameters may change the default order of the variables
  # (eg an exogenous variable that becomes endogenous)
  list_1 <- lav_pt_keep_ov_order(list_1, object)

  # adapt options
  lavoptions <- object@Options

  # do.fit?
  lavoptions$do.fit <- do_fit

  # needed?
  if (any(list_1$op == "~1")) lavoptions$meanstructure <- TRUE

  # switch off 'consider switching to parameterization = theta' warning
  # (modindices!)
  lavoptions$check.delta.cat.mediator <- FALSE

  # no need for the partially saturated models (multilevel)
  lavoptions$fit.by.level <- FALSE

  fit <- lavaan(list_1,
    slot_options     = lavoptions,
    slot_sample_stats = object@SampleStats,
    slot_data        = object@Data,
    slot_cache       = object@Cache,
    sloth1          = object@h1
  )

  fit
}

# 4. catml model
# allow_refit: if an input correlation matrix is not positive definite,
# it is always smoothed; but the model parameters are only re-estimated
# if allow_refit = TRUE (if FALSE, we keep the original -- typically
# DWLS -- estimates, and merely re-evaluate; as in lavaan <= 0.6-13)
lav_object_catml <- function(lavobject = NULL, allow_refit = TRUE) {
  stopifnot(inherits(lavobject, "lavaan"))
  stopifnot(lavobject@Model@categorical)

  # extract slots
  lavdata <- lavobject@Data
  lavsamplestats <- lavobject@SampleStats
  lavoptions <- lavobject@Options
  lavpta <- lavobject@pta

  # if only categorical variables: remove thresholds and intercepts
  refit <- FALSE
  partable_catml <- parTable(lavobject)
  rm_idx <- which(partable_catml$op %in% c("|", "~1"))
  # remove also any constraints that refer to the labels that belong
  # to these intercepts/thresholds (new in 0.6-20)
  th_int_labels <- unique(c(
    partable_catml$label[rm_idx],
    partable_catml$plabel[rm_idx]
  ))
  if (any(nchar(th_int_labels) == 0L)) {
    th_int_labels <- th_int_labels[-which(nchar(th_int_labels) == 0L)]
  }
  con_idx <- which(partable_catml$op %in% c("==", "<", ">", ":=", "=p=") &
    (partable_catml$lhs %in% th_int_labels |
      partable_catml$rhs %in% th_int_labels))
  partable_catml <- partable_catml[-c(rm_idx, con_idx), ]
  # never rotate (new in 0.6-19), as we only need fit measures
  if (!is.null(partable_catml$efa)) {
    partable_catml$efa <- NULL
    if (!is.null(partable_catml$free.unrotated)) { # e.g., rotation = "none"
      partable_catml$free <- partable_catml$free.unrotated
    }
  }

  if (!all(lavdata@ov$type == "ordered")) {
    refit <- TRUE
    partable_catml$start <- partable_catml$est
    partable_catml$se <- NULL
    partable_catml$ustart <- partable_catml$est
    for (b in seq_len(lavpta$nblocks)) {
      ov_names_num <- lavpta$vnames$ov.num[[b]]
      ov_var_idx <- which(partable_catml$op == "~~" &
        partable_catml$lhs %in% ov_names_num &
        partable_catml$lhs == partable_catml$rhs)
      partable_catml$free[ov_var_idx] <- 0L
    }
  }
  # re-attach the data-based ov order (ov_order = "data"). parTable() has
  # stripped the "ovda" attribute and the row-subsetting above drops
  # attributes, so without this the model would be rebuilt in model order
  # while the reused sample statistics / data remain in data order, leading
  # to a mismatched (inflated) catML chi-square. Harmless no-op when the
  # data order already equals the model order.
  attr(partable_catml, "ovda") <- lavdata@ov.names[[1]]

  partable_catml <- lav_pt_complete(partable_catml)

  # adapt lavsamplestats
  for (g in seq_len(lavdata@ngroups)) {
    lavsamplestats@WLS.V[[g]] <- NULL
    lavsamplestats@WLS.VD[[g]] <- NULL
    cor_1 <- lavsamplestats@cov[[g]]
    # check if COV is pd or not
    ev <- eigen(cor_1, symmetric = TRUE, only.values = TRUE)$values
    if (any(ev < .Machine$double.eps^(1 / 2))) {
      # not PD!
      cov_1 <- cov2cor(lav_mat_sym_force_pd(cor_1, tol = 1e-04))
      lavsamplestats@cov[[g]] <- cov_1
      lavsamplestats@var[[g]] <- diag(cov_1)
      if (allow_refit) {
        refit <- TRUE
      }
    } else {
      cov_1 <- cor_1
    }

    current_warn <- lav_warn()
    if (lav_warn(FALSE)) {
      on.exit(lav_warn(current_warn), TRUE)
    }
    out <- lav_samp_icov(
      cov_1 = cov_1, ridge = 1e-05,
      x_idx = lavsamplestats@x.idx[[g]],
      ngroups = lavdata@ngroups, g = g
    )
    lav_warn(current_warn)
    lavsamplestats@icov[[g]] <- out$icov
    lavsamplestats@cov.log.det[[g]] <- out$cov.log.det

    # NACOV <- lavsamplestats@NACOV[[g]]
    # nvar   <- nrow(COV)
    # ntotal <- nrow(NACOV)
    # pstar <- nvar*(nvar-1)/2
    # nocor <- ntotal - pstar
    # if(length(nocor) > 0L) {
    #    lavsamplestats@NACOV[[g]] <- NACOV[-seq_len(nocor),
    #                                       -seq_len(nocor)]
    # }
  }

  # adapt lavoptions
  lavoptions$estimator <- "catML"
  lavoptions$.categorical <- FALSE
  lavoptions$categorical <- FALSE
  lavoptions$correlation <- TRUE
  lavoptions$meanstructure <- FALSE
  lavoptions$conditional.x <- FALSE # fixme
  lavoptions$information <- c("expected", "expected")
  lavoptions$h1.information <- c("structured", "structured") # unlike DWLS
  lavoptions$se <- "none"
  lavoptions$test <- "standard" # always for now
  lavoptions$rotation <- "none" # new in 0.6-19
  lavoptions$baseline <- TRUE # also for RMSEA?
  # the robust corrections assume the (default) independence baseline
  # (Savalei, 2021, eq. 6b); never use a 'nested' baseline here
  lavoptions$baseline.type <- "independence"
  lavoptions$fit.by.level <- FALSE
  if (!refit) {
    lavoptions$optim.method <- "none"
    lavoptions$optim.force.converged <- TRUE
  } else {
    lavoptions$optim.gradient <- "numerical"
  }

  # dummy fit
  fit <- lavaan(
    slot_par_table = partable_catml,
    slot_sample_stats = lavsamplestats,
    slot_data = lavdata,
    slot_options = lavoptions
  )

  fit
}

# synonym (thin forwarder; see lav_alias in 00alias.R)
lav_object_independence <- lav_alias("lav_object_baseline")
