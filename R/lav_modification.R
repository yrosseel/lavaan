# univariate modification indices
#

modindices <- function(object,
                       standardized = TRUE,
                       cov_std = TRUE,
                       information = "default",
                       # power statistics?
                       power = FALSE,
                       delta = 0.1,
                       delta_std = FALSE,
                       alpha = 0.05,
                       high_power = 0.75,
                       # customize output
                       sort = FALSE,
                       minimum_value = 0.0,
                       maximum_number = nrow(list_1),
                       free_remove = TRUE,
                       na_remove = TRUE,
                       op = NULL,
                      ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)
  # rename modified argument
  high_power <- high_power

  # check object
  object <- lav_object_check_version(object)
  lav_object_casewise_check(object, gettext("modification indices"))

  # sam objects (issue #517)
  if (!is.null(object@internal$sam.method)) {
    if (lav_sam_local_flag(object)) {
      # delegate to the stored step-2 structural fit: modification indices
      # for a local SAM model concern the structural part only
      fit_pa <- lav_sam_struc_object(object)
      if (is.null(fit_pa)) {
        lav_msg_stop(gettext(
          "no stored structural fit found: this sam object was created by an
           older version of lavaan; please rerun sam()."))
      }
      lav_msg_note(gettext(
        "the modification indices are computed for the structural part only,
         conditional on the (fixed) measurement model of step 1."))
      object <- fit_pa
    } else {
      lav_msg_stop(gettext(
        "modification indices are not available if sam_method = \"global\"."))
    }
  }

  # check if model has converged
  if (object@optim$npar > 0L && !object@optim$converged) {
    lav_msg_warn(gettext("model did not converge"))
  }

  # not ready for estimator = "PML"
  if (object@Options$estimator == "PML") {
    lav_msg_stop(gettext(
      "modification indices for estimator PML are not implemented yet."))
  }

  # not (yet) available for models with composites: the saturated model used to
  # generate candidate parameters (lav_pt_full) is not composite-aware (it would
  # generate '=~' loadings and indicator covariances for composites that the
  # LISREL representation cannot map), and freeing the composite weights/indicator
  # (co)variances breaks composite identification. Use lavTestScore() to assess
  # specific constraints instead.
  if (.hasSlot(object@Model, "composites") && object@Model@composites) {
    lav_msg_stop(gettext(
      "modification indices are not available for models with composites (<~);
      use lavTestScore() to assess specific (constrained) parameters."))
  }

  # new in 0.6-17: check if the model contains equality constraints
  if (object@Model@eq.constraints) {
    lav_msg_warn(
      gettext("the modindices() function ignores equality constraints;
              use lavTestScore() to assess the impact of releasing one or
              multiple constraints.")
    )
  }

  # information = "default": expected, unless missing = "ml" (or "ml.x"):
  # observed (the h1 version), but only if there are missing values
  information <- lav_test_score_information(object, information)

  # sanity check
  if (power) {
    standardized <- TRUE
  }

  # extended list (fixed-to-zero parameters)
  strict_exo <- FALSE
  if (object@Model@conditional.x) {
    strict_exo <- TRUE
  }
  full <- lav_pt_full(
    partable = lav_pt_set_cache(object@ParTable, object@pta),
    free = TRUE, start = TRUE,
    strict_exo = strict_exo
  )
  full$free <- rep(1L, nrow(full))
  full$user <- rep(10L, nrow(full))

  # fixed.x = TRUE: the parameters that only concern the exogenous 'x'
  # variables are not candidates: their (co)variances and means are not
  # model parameters (and neither are the regressions among them); they
  # are not part of the extended model (until 0.7-4, they were, and the
  # result was either NA or zero); the regressions of an 'x' variable on
  # another variable of the model (x ~ f) are still candidates
  x_fixed <- object@Model@fixed.x && !object@Model@conditional.x
  if (x_fixed) {
    ov_x <- object@pta$vnames$ov.x
    x_idx <- integer(0L)
    for (b in seq_along(ov_x)) {
      if (length(ov_x[[b]]) == 0L) {
        next
      }
      lhs_x <- full$block == b & full$lhs %in% ov_x[[b]]
      x_idx <- c(x_idx, which(lhs_x &
        (full$op == "~1" |
          (full$op %in% c("~", "~~") & full$rhs %in% ov_x[[b]]))))
    }
    if (length(x_idx) > 0L) {
      full <- full[-x_idx, , drop = FALSE]
    }
  }

  fit <- lav_object_extended(object,
    add = full, all_free = TRUE, free_exo = !x_fixed
  )
  list_1 <- fit@ParTable


  # compute gradient 'extended model'
  score <- lavTech(fit, "gradient.logl")

  # Saris, Satorra & Sorbom 1987
  # partition Q into Q_11, Q_22 and Q_12/Q_21
  # which elements of Q correspond with 'free' and 'nonfree' parameters?
  model_idx <- list_1$free[list_1$free > 0L & list_1$user != 10L]
  extra_idx <- list_1$free[list_1$free > 0L & list_1$user == 10L]

  # compute information matrix 'extended model': we only need the columns
  # of the parameters of the model, and the diagonal (the block of the
  # extra parameters can be huge, and only its diagonal is used)
  information_1 <- lav_test_score_info(fit, information, col_idx = model_idx)
  information_1_diag <- attr(information_1, "diag")

  # catch empty extra.idx (no modification indices!)
  if (length(extra_idx) == 0L) {
    # 2 possibilities: either model is saturated, or we have constraints
    if (object@test[[1]]$df == 0) {
      lav_msg_warn(gettext(
        "list with extra parameters is empty; model is saturated"))
    } else {
      lav_msg_warn(gettext(
        "list with extra parameters is empty; to release equality
        constraints, use lavTestScore()"))
    }
    list_1 <- data.frame(
      lhs = character(0), op = character(0),
      rhs = character(0), group = integer(0),
      mi = numeric(0), epc = numeric(0),
      sepc.lv = numeric(0), sepc.all = numeric(0),
      sepc.nox = numeric(0)
    )
    return(list_1)
  }

  # partition (the columns of information_1 are those of model_idx)
  i11_diag <- information_1_diag[extra_idx]
  i12 <- information_1[extra_idx, , drop = FALSE]
  i21 <- t(i12)
  i22 <- information_1[model_idx, , drop = FALSE]

  i22_inv <- try(
    lav_test_score_info(object, information, inverted = TRUE),
    silent = TRUE
  )
  # just in case...
  if (inherits(i22_inv, "try-error")) {
    lav_msg_stop(gettext(
      "could not compute modification indices; information matrix is singular"))
  }

  # the diagonal of i11 - i12 %*% i22_inv %*% i21
  v_diag <- i11_diag - rowSums((i12 %*% i22_inv) * i12)
  # dirty hack: catch very small or negative values in diag(V)
  # this is needed eg when parameters are not identified if freed-up;
  idx <- which(v_diag < .Machine$double.eps^(1 / 3)) # was 1/2 <0.6-14
  if (length(idx) > 0L) {
    v_diag[idx] <- as.numeric(NA)
  }

  # create and fill in mi
  if (object@Data@nlevels == 1L) {
    # N or N - G, as for the chi-square test statistic (issue #676)
    tmp <- lav_test_score_n(object)
    n <- tmp$n
    #if (object@Model@estimator %in% ("ML")) {
      score <- -1 * score * tmp$score_scale # due to gradient.logl
    #}
  } else {
    # total number of clusters (over groups)
    n <- 0
    for (g in 1:object@SampleStats@ngroups) {
      n <- n + object@Data@Lp[[g]]$nclusters[[2]]
    }
    # score <- score * (2 * object@SampleStats@ntotal) / N
    score <- score / 2 # -2 * LRT
  }
  mi <- numeric(length(score))
  mi[extra_idx] <- n * (score[extra_idx] * score[extra_idx]) / v_diag
  if (length(model_idx) > 0L) {
    mi[model_idx] <- n * (score[model_idx] * score[model_idx]) / diag(i22)
  }

  list_1$mi <- rep(as.numeric(NA), length(list_1$lhs))
  list_1$mi[list_1$free > 0] <- mi

  # handle equality constraints (if any)
  # eq.idx <- which(LIST$op == "==")
  # if(length(eq.idx) > 0L) {
  #    OUT <- lavTestScore(object, warn = FALSE)
  #    LIST$mi[ eq.idx ] <- OUT$uni$X2
  # }

  # scaled (robust) modification indices (new in 0.7-4): the standard
  # index is chi-square(1) only when the estimator is asymptotically
  # efficient (and the distributional assumptions hold); whenever the
  # object provides a sandwich meat B (robust standard errors or a scaled
  # test statistic, as in lavTestScore()), the scaled version of Satorra
  # (2000) is added, which for a single parameter equals the generalized
  # ('robust') statistic: n * g_k^2 / (c' B c), with c = (-I22^{-1} I21[, k],
  # e_k) the k-th column of the Schur complement map; all candidates share
  # one information matrix, one meat matrix and one inverse
  # (the meat of the extended model is not formed, if possible: see
  # lav_test_meat_schur())
  denom <- lav_test_meat_schur(fit,
    model_idx = model_idx, extra_idx = extra_idx,
    k_mat = i22_inv %*% i21
  )
  if (!is.null(denom)) {
    denom[denom < .Machine$double.eps^(1 / 3)] <- as.numeric(NA)
    mi_scaled <- rep(as.numeric(NA), length(score))
    mi_scaled[extra_idx] <- n * (score[extra_idx] * score[extra_idx]) / denom
    # the (standard) index of a parameter that was not identified is NA
    mi_scaled[extra_idx][is.na(v_diag)] <- as.numeric(NA)
    list_1$mi.scaled <- rep(as.numeric(NA), length(list_1$lhs))
    list_1$mi.scaled[list_1$free > 0] <- mi_scaled
  }

  # EPC
  d <- (-1 * n) * score
  # needed? probably not; just in case
  d[which(abs(d) < 1e-15)] <- 1.0
  list_1$epc[list_1$free > 0] <- mi / d


  # standardize?
  if (standardized) {
    epc <- list_1$epc

    if (cov_std) {
      # replace epc values for variances by est values
      var_idx <- which(list_1$op == "~~" & list_1$lhs == list_1$rhs &
        list_1$exo == 0L)
      epc[var_idx] <- list_1$est[var_idx]
    }

    # two problems:
    #   - EPC of variances can be negative, and that is
    #     perfectly legal
    #   - EPC (of variances) can be tiny (near-zero), and we should
    #     not divide by tiny variables
    small_idx <- which(list_1$op == "~~" &
      list_1$lhs == list_1$rhs &
      abs(epc) < sqrt(.Machine$double.eps))
    if (length(small_idx) > 0L) {
      epc[small_idx] <- as.numeric(NA)
    }

    # get the sign
    epc_sign <- sign(list_1$epc)

    list_1$sepc.lv <- epc_sign * lav_standardize_lv(object,
      partable = list_1,
      est = abs(epc),
      cov_std = cov_std
    )
    if (length(small_idx) > 0L) {
      list_1$sepc.lv[small_idx] <- 0
    }
    list_1$sepc.all <- epc_sign * lav_standardize_all(object,
      partable = list_1,
      est = abs(epc),
      cov_std = cov_std
    )
    if (length(small_idx) > 0L) {
      list_1$sepc.all[small_idx] <- 0
    }
    list_1$sepc.nox <- epc_sign * lav_standardize_all_nox(object,
      partable = list_1,
      est = abs(epc),
      cov_std = cov_std
    )
    if (length(small_idx) > 0L) {
      list_1$sepc.nox[small_idx] <- 0
    }
  }

  # power?
  if (power) {
    if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) ||
        delta <= 0) {
      lav_msg_stop(gettext("delta must be a single positive number."))
    }
    delta_std <- lav_modindices_delta_std(delta_std)
    list_1$delta <- delta
    # the ncp uses the EPC in the unstandardized metric; if delta is given
    # in a standardized metric (delta_std), convert it to the unstandardized
    # metric of each parameter: the standardized value is linear in the
    # parameter (given the model-implied (residual) variances), so the
    # per-parameter factor is the standardized value of a unit parameter
    if (delta_std == "none") {
      delta_raw <- rep(delta, length(list_1$lhs))
    } else {
      est_one <- rep(1, length(list_1$lhs))
      if (cov_std) {
        # the (residual) covariances are standardized using the (residual)
        # variances, which must then hold their estimated values
        var_idx <- which(list_1$op == "~~" & list_1$lhs == list_1$rhs &
          list_1$exo == 0L)
        est_one[var_idx] <- list_1$est[var_idx]
      }
      fac <- switch(delta_std,
        std.lv = lav_standardize_lv(object, partable = list_1,
          est = est_one, cov_std = cov_std),
        std.all = lav_standardize_all(object, partable = list_1,
          est = est_one, cov_std = cov_std),
        std.nox = lav_standardize_all_nox(object, partable = list_1,
          est = est_one, cov_std = cov_std)
      ) / est_one
      fac[!is.finite(fac) | abs(fac) < sqrt(.Machine$double.eps)] <-
        as.numeric(NA)
      delta_raw <- delta / fac
    }
    list_1$ncp <- (list_1$mi / (list_1$epc * list_1$epc)) *
      (delta_raw * delta_raw)
    list_1$power <- 1 - pchisq(qchisq((1.0 - alpha), df = 1),
      df = 1, ncp = list_1$ncp
    )
    list_1$decision <- character(length(list_1$power))

    # five possibilities (Table 6 in Saris, Satorra, van der Veld, 2009)
    # the significance of the index is judged by the scaled (robust)
    # version when it is available; otherwise by the standard index, which
    # is only chi-square(1) for an asymptotically efficient estimator
    if (!is.null(list_1$mi.scaled)) {
      mi_test <- list_1$mi.scaled
    } else {
      mi_test <- list_1$mi
      if (object@Model@estimator %in% c("DWLS", "ULS")) {
        lav_msg_warn(gettextf(
          "the significance of the modification indices (and the decision
           column) assumes a chi-square(1) distribution, which does not
           hold for estimator = %s; request robust standard errors (or a
           scaled test statistic) to obtain the scaled version.",
          dQuote(object@Model@estimator)))
      }
    }
    mi_significant <- ifelse(1 - pchisq(mi_test, df = 1) < alpha,
      TRUE, FALSE
    )
    high_power <- list_1$power > high_power
    # |epc| > delta in the metric of delta (unstandardized, or the
    # standardized metric selected by delta_std)
    epc_high <- abs(list_1$epc) > delta_raw

    list_1$decision[which(!mi_significant & !high_power)] <- "(i)"
    list_1$decision[which(mi_significant & !high_power)] <- "**(m)**"
    list_1$decision[which(!mi_significant & high_power)] <- "(nm)"
    list_1$decision[which(mi_significant & high_power &
      !epc_high)] <- "epc:nm"
    list_1$decision[which(mi_significant & high_power &
      epc_high)] <- "*epc:m*"

    # LIST$decision[ which(mi.significant &  high_power) ] <- "epc"
    # LIST$decision[ which(mi.significant & !high_power) ] <- "***"
    # LIST$decision[ which(!mi.significant & !high_power) ] <- "(i)"
  }

  # remove rows corresponding to 'fixed.x' exogenous parameters
  # exo.idx <- which(LIST$exo == 1L & nchar(LIST$plabel) > 0L)
  # if(length(exo.idx) > 0L) {
  #    LIST <- LIST[-exo.idx,]
  # }

  # remove some columns
  list_1$id <- list_1$ustart <- list_1$exo <- list_1$label <-
                                              list_1$plabel <- NULL
  list_1$start <- list_1$free <- list_1$est <- list_1$se <-
                                               list_1$prior <- NULL
  list_1$upper <- list_1$lower <- NULL

  if (power) {
    # keep only the standardized epc column in the metric of delta
    # (sepc.all per default)
    if (delta_std == "std.lv") {
      list_1$sepc.all <- list_1$sepc.nox <- NULL
    } else if (delta_std == "std.nox") {
      list_1$sepc.lv <- list_1$sepc.all <- NULL
    } else {
      list_1$sepc.lv <- list_1$sepc.nox <- NULL
    }
  }

  # create data.frame
  list_1 <- as.data.frame(list_1, stringsAsFactors = FALSE)
  class(list_1) <- c("lavaan.data.frame", "data.frame")

  # remove rows corresponding to 'old' free parameters
  if (free_remove) {
    old_idx <- which(list_1$user != 10L)
    if (length(old_idx) > 0L) {
      list_1 <- list_1[-old_idx, ]
    }
  }

  # remove rows corresponding to 'equality' constraints
  eq_idx <- which(list_1$op == "==")
  if (length(eq_idx) > 0L) {
    list_1 <- list_1[-eq_idx, ]
  }

  # remove even more columns
  list_1$user <- NULL

  # remove block/group/level is only single block
  if (lav_pt_nblocks(list_1) == 1L) {
    list_1$block <- NULL
    list_1$group <- NULL
    list_1$level <- NULL
  }

  # sort? (by the standard index, as before; the scaled index may be NA
  # for some rows)
  if (sort) {
    list_1 <- list_1[order(list_1$mi, decreasing = TRUE), ]
  }
  if (minimum_value > 0.0) {
    list_1 <- list_1[!is.na(list_1$mi) & list_1$mi > minimum_value, ]
  }
  if (maximum_number < nrow(list_1)) {
    list_1 <- list_1[seq_len(maximum_number), ]
  }
  if (na_remove) {
    idx <- which(is.na(list_1$mi))
    if (length(idx) > 0) {
      list_1 <- list_1[-idx, ]
    }
  }
  if (!is.null(op)) {
    idx <- list_1$op %in% op
    if (length(idx) > 0) {
      list_1 <- list_1[idx, ]
    }
  }

  # add header
  # TODO: small explanation of the columns in the header?
  #    attr(LIST, "header") <-
  # c("modification indices for newly added parameters only; to\n",
  #   "see the effects of releasing equality constraints, use the\n",
  #   "lavTestScore() function")

  list_1
}

# aliases
modificationIndices <- lav_alias("modindices") # nolint
modificationindices <- lav_alias("modindices") # nolint

# canonical form of the delta_std argument of modindices():
# FALSE/"none" (delta in the unstandardized metric), TRUE/"std.all",
# "std.lv" or "std.nox" (delta in that standardized metric)
lav_modindices_delta_std <- function(delta_std = FALSE) {
  if (is.logical(delta_std) && length(delta_std) == 1L &&
      !is.na(delta_std)) {
    return(if (delta_std) "std.all" else "none")
  }
  if (is.character(delta_std) && length(delta_std) == 1L) {
    out <- lav_keyword_canonical(tolower(delta_std))
    if (out %in% c("none", "false", "raw", "unstandardized")) {
      return("none")
    } else if (out %in% c("std.all", "all", "true", "standardized")) {
      return("std.all")
    } else if (out %in% c("std.lv", "lv")) {
      return("std.lv")
    } else if (out %in% c("std.nox", "nox")) {
      return("std.nox")
    }
  }
  lav_msg_stop(gettextf(
    "delta_std must be TRUE, FALSE or one of %s.",
    lav_msg_view(c("std.lv", "std.all", "std.nox"), "or")))
}
