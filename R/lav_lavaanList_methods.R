# methods
setMethod(
  "show", "lavaanList",
  function(object) {
    # check object
    object <- lav_object_check_version(object)
    # show only basic information
    lav_lavaanlist_short_summary(object, print = TRUE)
  }
)

lav_lavaanlist_short_summary <- function(object, print = TRUE) {
  txt <- sprintf(
    "lavaanList (%s) -- based on %d datasets (%d converged)\n",
    object@version,
    object@meta$ndat,
    sum(object@meta$ok)
  )

  if (print) {
    cat(txt)
  }

  invisible(txt)
}

setMethod(
  "summary", "lavaanList",
  function(object, header = TRUE,
           estimates = TRUE,
           print = TRUE,
           nd = 3L,
           simulate_args = list(est_bias = TRUE,
                                se_bias  = TRUE,
                                se_bias_med = TRUE,
                                prop_sig = TRUE,
                                coverage = TRUE,
                                level    = 0.95,
                                trim     = 0),
           ...) {
    dotdotdot <- list(...)
    # the old (dotted) name of the simulate_args= argument
    if (!is.null(dotdotdot[["simulate.args"]])) {
      if (missing(simulate_args)) {
        simulate_args <- dotdotdot[["simulate.args"]]
      }
      dotdotdot[["simulate.args"]] <- NULL
    }
    if (length(dotdotdot) > 0L) {
      for (j in seq_along(dotdotdot)) {
        lav_msg_warn(gettextf(
          "Unknown argument %s for %s", sQuote(names(dotdotdot)[j]),
          sQuote("summary"))
        )
      }
    }
    lav_lavaanlist_summary(object,
      header = header, estimates = estimates,
      print = print, nd = nd, simulate_args = simulate_args
    )
  }
)

# the datasets that were not used, and why
lav_lavaanlist_not_used <- function(object, print = TRUE) {
  ok <- object@meta$ok
  status <- object@meta$status
  if (is.null(ok) || all(ok)) {
    return(invisible(NULL))
  }
  if (is.null(status) || length(status) != length(ok)) {
    # older objects
    status <- ifelse(ok, "ok", "unknown")
  }
  tab <- table(status[!ok])
  labels <- c("empty category" = gettext("empty response categories"),
              "no convergence" = gettext("no convergence"),
              "error" = gettext("error"),
              "unknown" = gettext("no convergence, or an error"))
  parts <- paste0(labels[names(tab)], ": ", as.integer(tab))
  txt <- gettextf("Datasets not used: %1$s (%2$s). The summaries below are
                   based on the remaining %3$s datasets.", sum(!ok),
                   paste(parts, collapse = "; "), sum(ok))
  txt <- gsub("[[:space:]]+", " ", txt)
  if (print) {
    cat(strwrap(txt, width = 78L), sep = "\n")
  }
  out <- as.integer(tab)
  names(out) <- names(tab)
  invisible(out)
}

lav_lavaanlist_summary <- function(object,
                                   header = TRUE,
                                   estimates = TRUE,
                                   simulate_args = list(est_bias = TRUE,
                                                        se_bias  = TRUE,
                                                        se_bias_med = TRUE,
                                                        prop_sig = TRUE,
                                                        coverage = TRUE,
                                                        level    = 0.95,
                                                        trim     = 0),
                                   zstat = TRUE,
                                   pvalue = TRUE,
                                   print = TRUE,
                                   nd = 3L) {
  # check object
  object <- lav_object_check_version(object)

  out <- list()

  if (header) {
    out$header <- lav_lavaanlist_short_summary(object, print = print)
    out$not_used <- lav_lavaanlist_not_used(object, print = print)

    # if(print) {
    #    # show only basic information
    #    lav_lavaanlist_short_summary(object)
    # }
  }
  if (print) {
    output <- "text"
  } else {
    output <- "data.frame"
  }

  if (estimates && "partable" %in% object@meta$store.slots) {
    pe <- lavParameterEstimates(object,
      se = FALSE,
      remove_system_eq = FALSE, remove_eq = FALSE,
      remove_ineq = FALSE, remove_def = FALSE,
      remove_nonfree = FALSE, remove_unused = FALSE,
      remove_step1 = FALSE, # in case we used sam()
      # zstat = FALSE, pvalue = FALSE, ci = FALSE,
      standardized = FALSE,
      output = output
    )

    # scenario 1: simulation
    if (!is.null(object@meta$lavSimulate)) {

      # default behavior
      sim_args <- list(est_bias = TRUE,
                       se_bias  = TRUE,
                       se_bias_med = TRUE,
                       prop_sig = TRUE,
                       coverage = TRUE,
                       level    = 0.95,
                       trim     = 0)
      # (the dotted names (est.bias, se.bias, ...) are still accepted)
      simulate_args <- lav_args_canonical(as.list(simulate_args),
                                          names(sim_args))
      sim_args <- modifyList(sim_args, simulate_args)
      #if (!sim_args$est_bias) {
      #  sim_args$se_bias <- FALSE
      #}
      if (!sim_args$se_bias) {
        sim_args$prop_sig <- FALSE
      }

      est_true <- object@meta$est_true
      if (is.null(est_true)) {
        # older objects
        est_true <- object@meta$est.true
      }
      if (length(est_true) != length(pe$lhs)) {
        # should not happen
        est_true <- rep(as.numeric(NA), length(pe$lhs))
      }
      pe$est_true <- est_true
      nel <- length(pe$est_true)

      # where do the 'true' values come from?
      out$est_true_info <- object@meta$est_true_info
      if (print) {
        lav_lavaanlist_est_true_note(object@meta$est_true_info)
      }

      # always compute EST
      est <- lav_lavaanlist_pt(object, what = "est", type = "all")

      # sometimes compute SE
      if (sim_args$se_bias || sim_args$prop_sig || sim_args$coverage) {
        se <- lav_lavaanlist_pt(object, what = "se", type = "all")
      }

      # est_bias?
      if (sim_args$est_bias) {
        ave_1 <- apply(est, 1L, mean, na.rm = TRUE, trim = sim_args$trim)

        # remove things like equality constraints
        if (length(ave_1) > nel) {
          ave_1 <- ave_1[seq_len(nel)]
        }
        ave_1[!is.finite(ave_1)] <- as.numeric(NA)
        pe$est_ave <- ave_1
        pe$est_bias <- pe$est_ave - pe$est_true

        # FIXME: should we also add bias^2 and MSE?
        # and what about relative bias?
      }


      # SE?
      if (sim_args$se_bias) {
        se_obs_1 <- apply(est, 1L, lav_sample_trimmed_sd, na_rm = TRUE,
                        trim = sim_args$trim)
        if (length(se_obs_1) > nel) {
          se_obs_1 <- se_obs_1[seq_len(nel)]
        }
        se_obs_1[!is.finite(se_obs_1)] <- as.numeric(NA)
        pe$se_obs <- se_obs_1
        se_ave <- apply(se, 1L, mean, na.rm = TRUE, trim = sim_args$trim)
        if (length(se_ave) > nel) {
          se_ave <- se_ave[seq_len(nel)]
        }
        se_ave[!is.finite(se_ave)] <- as.numeric(NA)
        pe$se_ave <- se_ave
        se_obs <- se_obs_1
        se_obs[se_obs < .Machine$double.eps ^ (1 / 3)] <- as.numeric(NA)
        pe$se_bias <- pe$se_ave / se_obs # use ratio!
        pe$se_bias[!is.finite(pe$se_bias)] <- as.numeric(NA)

        # robust (median-based) SE summary. The SE sampling distribution of
        # (non)linear defined parameters can be heavy-tailed (eg ratios with
        # near-zero denominators), so the mean-based se_ave/se_bias may be
        # dominated by a few outliers; the median is robust. Use the original
        # (untrimmed) 'se' here, before the prop_sig block alters it below.
        if (sim_args$se_bias_med) {
          se_med <- apply(se, 1L, median, na.rm = TRUE)
          if (length(se_med) > nel) {
            se_med <- se_med[seq_len(nel)]
          }
          se_med[!is.finite(se_med)] <- as.numeric(NA)
          pe$se_med <- se_med
          pe$se_bias_med <- pe$se_med / se_obs # use ratio!
          pe$se_bias_med[!is.finite(pe$se_bias_med)] <- as.numeric(NA)
        }
      }

      if (sim_args$prop_sig) {
        se[se < sqrt(.Machine$double.eps)] <- as.numeric(NA)
        wald_1 <- est / se
        wald <- apply(wald_1, 1L, mean, na.rm = TRUE,
                      trim = sim_args$trim)
        wald[!is.finite(wald)] <- as.numeric(NA)
        pe$wald <- wald
        pval <- 2 * (1 - pnorm(abs(wald_1)))
        propsig <- apply(pval, 1L, function(x) {
                        x_ok <- x[is.finite(x)]
                        nx <- length(x_ok)
                        sum(x_ok < (1 - sim_args$level)) / nx
                       })
        propsig[!is.finite(propsig)] <- as.numeric(NA)
        pe$prop_sig <- propsig
      }

      if (sim_args$coverage) {
        # 1. symmetric (Wald-type) confidence intervals, based on the
        #    standard error: est +/- z * se
        # next three lines based on confint.lm
        a <- (1 - sim_args$level) / 2
        a <- c(a, 1 - a)
        fac <- qnorm(a)
        ci_lower_1 <- est + fac[1] * se
        ci_upper_1 <- est + fac[2] * se
        ci_lower <- apply(ci_lower_1, 1L, mean, na.rm = TRUE,
                          trim = sim_args$trim)
        ci_upper <- apply(ci_upper_1, 1L, mean, na.rm = TRUE,
                          trim = sim_args$trim)
        ci_lower[!is.finite(ci_lower)] <- as.numeric(NA)
        ci_upper[!is.finite(ci_upper)] <- as.numeric(NA)
        pe$ci_lower <- ci_lower
        pe$ci_upper <- ci_upper
        # columnwise comparison
        inside_flag <- (ci_lower_1 <= pe$est_true) & (ci_upper_1 >= pe$est_true)
        coverage <- apply(inside_flag, 1L, mean, na.rm = TRUE)
        coverage[!is.finite(coverage)] <- as.numeric(NA)
        pe$coverage <- coverage

        # 2. (possibly asymmetric) confidence intervals, based on the
        #    bootstrap or the Monte Carlo method; only available if the
        #    per-dataset ci.lower/ci.upper were stored (see lavaanList).
        #    These intervals are computed at the 95% level (see lavaanList).
        has_asym_ci <-
          "ci.lower" %in% names(object@ParTableList[[1]]) &&
          "ci.upper" %in% names(object@ParTableList[[1]])
        if (has_asym_ci) {
          if (!isTRUE(all.equal(sim_args$level, 0.95))) {
            lav_msg_note(gettext(
              "the bootstrap/Monte Carlo confidence intervals were stored at
               the 95% level; the requested `level' only affects the
               symmetric (SE-based) intervals."))
          }
          ci_lower_a1 <- lav_lavaanlist_pt(object, what = "ci.lower",
                                                 type = "all")
          ci_upper_a1 <- lav_lavaanlist_pt(object, what = "ci.upper",
                                                 type = "all")
          # average bounds
          ci_lower_a <- apply(ci_lower_a1, 1L, mean, na.rm = TRUE,
                              trim = sim_args$trim)
          ci_upper_a <- apply(ci_upper_a1, 1L, mean, na.rm = TRUE,
                              trim = sim_args$trim)
          if (length(ci_lower_a) > nel) ci_lower_a <- ci_lower_a[seq_len(nel)]
          if (length(ci_upper_a) > nel) ci_upper_a <- ci_upper_a[seq_len(nel)]
          ci_lower_a[!is.finite(ci_lower_a)] <- as.numeric(NA)
          ci_upper_a[!is.finite(ci_upper_a)] <- as.numeric(NA)
          # columnwise comparison
          ci_lower_a1 <- ci_lower_a1[seq_len(nel), , drop = FALSE]
          ci_upper_a1 <- ci_upper_a1[seq_len(nel), , drop = FALSE]
          inside_a <- (ci_lower_a1 <= pe$est_true) &
                      (ci_upper_a1 >= pe$est_true)
          coverage_a <- apply(inside_a, 1L, mean, na.rm = TRUE)
          coverage_a[!is.finite(coverage_a)] <- as.numeric(NA)
          # use a method-specific suffix (.boot or .mc) for the columns
          ci_sfx <- if (identical(object@Options$se, "bootstrap")) {
            "boot"
          } else {
            "mc"
          }
          pe[[paste0("ci_lower_", ci_sfx)]] <- ci_lower_a
          pe[[paste0("ci_upper_", ci_sfx)]] <- ci_upper_a
          pe[[paste0("coverage_", ci_sfx)]] <- coverage_a
        }
      }

      # if sam(), should we keep or remove the step1 values?
      # keep them for now

      # scenario 2: bootstrap
    } else if (!is.null(object@meta$lavBootstrap)) {
      # print the average value for est
      est <- lav_lavaanlist_pt(object, what = "est", type = "all")
      pe$est.ave <- rowMeans(est, na.rm = TRUE)

      # scenario 3: multiple imputation
    } else if (!is.null(object@meta$lavMultipleImputation)) {
      # pool est: take the mean
      est <- lav_lavaanlist_pt(object, what = "est", type = "all")
      m <- NCOL(est)
      pe$est <- rowMeans(est, na.rm = TRUE)

      # pool se

      # between-imputation variance
      # B.var <- apply(EST, 1L, var)
      est1 <- rowMeans(est, na.rm = TRUE)
      est2 <- rowMeans(est^2, na.rm = TRUE)
      b_var <- (est2 - est1 * est1) * m / (m - 1)

      # within-imputation variance
      se <- lav_lavaanlist_pt(object, what = "se", type = "all")
      w_var <- rowMeans(se^2, na.rm = TRUE)

      # total variance: T.var = W.var + B.var + B.var/m
      pe$se <- sqrt(w_var + b_var + (b_var / m))

      tmp_se <- ifelse(pe$se == 0.0, NA, pe$se)
      if (zstat) {
        pe$z <- pe$est / tmp_se
        if (pvalue) {
          pe$pvalue <- 2 * (1 - pnorm(abs(pe$z)))
        }
      }

      # scenario 4: multiple groups/sets
    } else if (!is.null(object@meta$lavMultipleGroups)) {
      # show individual estimates, for each group
      est <- lav_lavaanlist_pt(object, what = "est", type = "all")
      est <- as.list(as.data.frame(est))
      names(est) <- object@meta$group.label
      attr_1 <- attributes(pe)
      names_1 <- c(names(pe), names(est))
      pe <- c(pe, est)
      attributes(pe) <- attr_1
      names(pe) <- names_1
    } else {
      # scenario 5: just a bunch of fits, using different datasets
      # print the average value for est
      est <- lav_lavaanlist_pt(object, what = "est", type = "all")
      pe$est.ave <- rowMeans(est, na.rm = TRUE)

      # more?
    }

    # remove ==,<,>
    rm_idx <- which(pe$op %in% c("==", "<", ">"))
    if (length(rm_idx) > 0L) {
      pe <- pe[-rm_idx, ]
    }

    out$pe <- pe

    if (print) {
      # print pe?
      print(pe, nd = nd)
    }
  } else {
    cat("available slots (per dataset) are:\n")
    print(object@meta$store.slots)
  }

  invisible(out)
}

# lavSimulate(): a short note about the origin of the 'true' values
lav_lavaanlist_est_true_note <- function(info = NULL) {
  if (is.null(info) || is.null(info$source)) {
    return(invisible(NULL))
  }
  if (info$source == "user") {
    txt <- gettext("True values: provided by the user (est_true).")
  } else if (info$source == "population" && !isTRUE(info$misspecified)) {
    txt <- gettext("True values: analysis model fitted to the population
                    moments.")
  } else if (info$source == "population") {
    txt <- gettextf("True values: analysis model fitted to the population
                     moments (estimator %s). The analysis model does not
                     hold in the population (largest residual = %s): these
                     are pseudo-true values.", info$estimator,
                     formatC(info$max_resid, digits = 3L, format = "f"))
    if (is.finite(info$rmsea)) {
      txt <- paste(txt, gettextf("Population RMSEA = %s.",
        formatC(info$rmsea, digits = 3L, format = "f")))
    }
    if (!identical(info$estimator, info$estimator_analysis)) {
      txt <- paste(txt, gettextf("The pseudo-true values of estimator %s
        may be different.", info$estimator_analysis))
    }
  } else if (info$source == "montecarlo") {
    txt <- gettextf("True values: analysis model fitted to a large simulated
                     dataset (%1$s observations); they are not exact: their
                     standard errors are about %2$s times the values in the
                     se_obs column.",
                     format(info$nobs, scientific = FALSE),
                     formatC(sqrt(info$nobs_one / info$nobs), digits = 3L,
                             format = "f"))
  } else {
    txt <- gettext("True values: not available.")
  }
  if (isTRUE(info$nuser > 0L)) {
    txt <- paste(txt, gettextf("The values of %s parameter(s) were provided
                                by the user (est_true).", info$nuser))
  }
  txt <- gsub("[[:space:]]+", " ", txt)
  cat(strwrap(txt, width = 78L), sep = "\n")
  cat("\n")
  invisible(txt)
}

setMethod(
  "coef", "lavaanList",
  function(object, type = "free", labels = TRUE, ...) {
    # check object
    object <- lav_object_check_version(object)
    dotdotdot <- list(...)
    if (length(dotdotdot) > 0L) {
      for (j in seq_along(dotdotdot)) {
        lav_msg_warn(gettextf(
          "Unknown argument %s for %s", sQuote(names(dotdotdot)[j]),
          sQuote("coef"))
        )
      }
    }
    lav_lavaanlist_pt(
      object = object, what = "est", type = type,
      labels = labels
    )
  }
)

lav_lavaanlist_pt <- function(object, what = "est",
                                    type = "free", labels = TRUE) {
  # check object
  object <- lav_object_check_version(object)
  if ("partable" %in% object@meta$store.slots) {
    if (what %in% names(object@ParTableList[[1]])) {
      out <- sapply(object@ParTableList, "[[", what)
    } else {
      lav_msg_stop(gettextf(
        "column `%s' not found in the first element of the ParTableList slot.",
        what))
    }
  } else {
    lav_msg_stop(gettext("no ParTable slot stored in lavaanList object"))
  }

  if (type == "user" || type == "all") {
    type <- "user"
    idx <- seq_along(object@ParTable$lhs)
  } else if (type == "free") {
    idx <- which(object@ParTable$free > 0L & !duplicated(object@ParTable$free))
  } else {
    lav_msg_stop(gettext("argument `type' must be one of free or user"))
  }

  out <- out[idx, , drop = FALSE]

  if (labels) {
    rownames(out) <- lav_pt_labels(object@ParTable, type = type)
  }

  out
}
