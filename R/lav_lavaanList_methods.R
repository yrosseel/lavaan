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
                                rel_bias = TRUE,
                                rmse     = TRUE,
                                se_bias  = TRUE,
                                se_bias_med = TRUE,
                                prop_sig = TRUE,
                                coverage = TRUE,
                                mcse     = TRUE,
                                standardized = TRUE,
                                test     = TRUE,
                                fit_measures = TRUE,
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
                                   simulate_args = list(),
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

  # simulation: the origin of the 'true' values, the test statistics and the
  # fit measures (also if estimates = FALSE)
  if (!is.null(object@meta$lavSimulate)) {
    sim_args <- lav_lavaanlist_simulate_args(simulate_args)
    out$est_true_info <- object@meta$est_true_info
    if (print) {
      lav_lavaanlist_est_true_note(object@meta$est_true_info)
    }
    if (sim_args$test) {
      out$test <- lav_lavaanlist_simulate_test(object, print = print,
                                               nd = nd)
    }
    if (sim_args$fit_measures) {
      out$fit_measures <- lav_lavaanlist_simulate_fit(object,
        print = print, nd = nd)
    }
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
      est_true <- object@meta$est_true
      if (is.null(est_true)) {
        # older objects
        est_true <- object@meta$est.true
      }
      nel <- length(pe$lhs)
      if (length(est_true) != nel) {
        # should not happen
        est_true <- rep(as.numeric(NA), nel)
      }

      # standardized estimates: keep the (empty) table
      pe_std <- pe

      # unstandardized estimates
      est <- lav_lavaanlist_pt(object, what = "est", type = "all")
      se <- lav_lavaanlist_pt(object, what = "se", type = "all")
      pe <- lav_lavaanlist_simulate_pe(pe, est = est, se = se,
        est_true = est_true, sim_args = sim_args)

      # (possibly asymmetric) confidence intervals, based on the bootstrap
      # or the Monte Carlo method; only available if the per-dataset
      # ci.lower/ci.upper were stored (see lavaanList). These intervals
      # are computed at the 95% level (see lavaanList).
      has_asym_ci <-
        "ci.lower" %in% names(object@ParTableList[[1]]) &&
        "ci.upper" %in% names(object@ParTableList[[1]])
      if (sim_args$coverage && has_asym_ci) {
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
        ci_lower_a1 <- ci_lower_a1[seq_len(nel), , drop = FALSE]
        ci_upper_a1 <- ci_upper_a1[seq_len(nel), , drop = FALSE]
        # average bounds
        ci_lower_a <- apply(ci_lower_a1, 1L, mean, na.rm = TRUE,
                            trim = sim_args$trim)
        ci_upper_a <- apply(ci_upper_a1, 1L, mean, na.rm = TRUE,
                            trim = sim_args$trim)
        ci_lower_a[!is.finite(ci_lower_a)] <- as.numeric(NA)
        ci_upper_a[!is.finite(ci_upper_a)] <- as.numeric(NA)
        # columnwise comparison
        inside_a <- (ci_lower_a1 <= est_true) & (ci_upper_a1 >= est_true)
        coverage_a <- apply(inside_a, 1L, mean, na.rm = TRUE)
        coverage_a[!is.finite(coverage_a)] <- as.numeric(NA)
        # use a method-specific suffix (_boot or _mc) for the columns
        ci_sfx <- if (identical(object@Options$se, "bootstrap")) {
          "boot"
        } else {
          "mc"
        }
        pe[[paste0("ci_lower_", ci_sfx)]] <- ci_lower_a
        pe[[paste0("ci_upper_", ci_sfx)]] <- ci_upper_a
        pe[[paste0("coverage_", ci_sfx)]] <- coverage_a
      }

      # standardized estimates (only if lavSimulate(, standardized = TRUE))
      std <- object@meta$std
      if (sim_args$standardized && !is.null(std) &&
          NROW(std$est) == nel && length(std$est_true) == nel) {
        out$pe_std <- lav_lavaanlist_simulate_pe(pe_std, est = std$est,
          se = std$se, est_true = std$est_true, sim_args = sim_args)
        out$std_type <- std$type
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
    rm_idx <- which(pe$op %in% c("==", "<", ">", "=p="))
    if (length(rm_idx) > 0L) {
      pe <- pe[-rm_idx, ]
    }

    out$pe <- pe

    if (print) {
      # print pe?
      print(pe, nd = nd)
    }

    # standardized estimates (simulation only)
    if (!is.null(out$pe_std)) {
      rm_idx <- which(out$pe_std$op %in%
                        c("==", "<", ">", "=p="))
      if (length(rm_idx) > 0L) {
        out$pe_std <- out$pe_std[-rm_idx, ]
      }
      if (print) {
        cat(gettextf("Standardized estimates (%s):", out$std_type), "\n")
        print(out$pe_std, nd = nd)
      }
    }
  } else if (estimates && print) {
    # no parameter tables
    cat("available slots (per dataset) are:\n")
    print(object@meta$store.slots)
  }

  invisible(out)
}

# lavSimulate(): the simulate_args= argument of summary(); the dotted names
# (est.bias, se.bias, ...) are still accepted
lav_lavaanlist_simulate_args <- function(simulate_args = list()) {
  sim_args <- list(est_bias = TRUE,
                   rel_bias = TRUE,
                   rmse     = TRUE,
                   se_bias  = TRUE,
                   se_bias_med = TRUE,
                   prop_sig = TRUE,
                   coverage = TRUE,
                   mcse     = TRUE,
                   standardized = TRUE,
                   test     = TRUE,
                   fit_measures = TRUE,
                   level    = 0.95,
                   trim     = 0)
  simulate_args <- lav_args_canonical(as.list(simulate_args),
                                      names(sim_args))
  unknown <- setdiff(names(simulate_args), names(sim_args))
  if (length(unknown) > 0L) {
    lav_msg_warn(gettextf("Unknown element(s) in simulate_args: %s.",
                          lav_msg_view(unknown, "none")))
  }
  sim_args <- modifyList(sim_args, simulate_args)
  if (!sim_args$se_bias) {
    sim_args$prop_sig <- FALSE
  }
  sim_args
}

# lavSimulate(): add the simulation summaries to the table of parameters
# - est, se: a matrix (parameters x datasets)
# - est_true: the 'true' values
#
# columns:
# - est_true, est_ave, est_bias (= est_ave - est_true)
# - rel_bias: est_bias/est_true (NA if est_true is zero)
# - est_bias_mcse: the Monte Carlo standard error of est_ave (and est_bias)
# - rmse: the root mean squared error
# - se_obs: the standard deviation of the estimates
# - se_ave, se_med: the average (median) of the standard errors
# - se_bias, se_bias_med: the ratios se_ave/se_obs and se_med/se_obs
# - se_bias_mcse: the Monte Carlo standard error of se_bias
# - wald, prop_sig: average Wald statistic, proportion significant
# - ci_lower, ci_upper, coverage: the (average) bounds of the confidence
#   intervals, and their coverage
# - coverage_mcse: the Monte Carlo standard error of the coverage
lav_lavaanlist_simulate_pe <- function(pe, est = NULL, se = NULL,
                                       est_true = NULL, sim_args = list()) {
  nel <- length(pe$lhs)
  trim <- sim_args$trim
  est <- est[seq_len(nel), , drop = FALSE]
  se <- se[seq_len(nel), , drop = FALSE]
  na_fix <- function(x) {
    x[!is.finite(x)] <- as.numeric(NA)
    x
  }
  # number of (usable) datasets, per parameter
  nrep <- rowSums(is.finite(est))

  pe$est_true <- est_true

  # the standard deviation of the estimates
  se_obs <- na_fix(apply(est, 1L, lav_sample_trimmed_sd, na_rm = TRUE,
                         trim = trim))

  # est_bias?
  if (sim_args$est_bias) {
    pe$est_ave <- na_fix(apply(est, 1L, mean, na.rm = TRUE, trim = trim))
    pe$est_bias <- pe$est_ave - pe$est_true
    if (sim_args$rel_bias) {
      rel_bias <- pe$est_bias / pe$est_true
      rel_bias[abs(pe$est_true) < sqrt(.Machine$double.eps)] <-
        as.numeric(NA)
      pe$rel_bias <- na_fix(rel_bias)
    }
    if (sim_args$mcse) {
      pe$est_bias_mcse <- na_fix(se_obs / sqrt(nrep))
    }
  }

  # root mean squared error
  if (sim_args$rmse) {
    pe$rmse <- na_fix(sqrt(apply((est - est_true)^2, 1L, mean, na.rm = TRUE,
                                 trim = trim)))
  }

  # SE?
  if (sim_args$se_bias) {
    pe$se_obs <- se_obs
    pe$se_ave <- na_fix(apply(se, 1L, mean, na.rm = TRUE, trim = trim))
    se_obs_nz <- se_obs
    se_obs_nz[se_obs_nz < .Machine$double.eps^(1 / 3)] <- as.numeric(NA)
    pe$se_bias <- na_fix(pe$se_ave / se_obs_nz) # use ratio!
    if (sim_args$mcse) {
      # delta method, for the ratio of the average standard error and the
      # standard deviation of the estimates (assuming normality for the
      # latter)
      se_var <- apply(se, 1L, stats::var, na.rm = TRUE)
      pe$se_bias_mcse <- na_fix(pe$se_bias *
        sqrt(se_var / (nrep * pe$se_ave^2) + 1 / (2 * (nrep - 1))))
    }

    # robust (median-based) SE summary. The SE sampling distribution of
    # (non)linear defined parameters can be heavy-tailed (eg ratios with
    # near-zero denominators), so the mean-based se_ave/se_bias may be
    # dominated by a few outliers; the median is robust.
    if (sim_args$se_bias_med) {
      pe$se_med <- na_fix(apply(se, 1L, stats::median, na.rm = TRUE))
      pe$se_bias_med <- na_fix(pe$se_med / se_obs_nz) # use ratio!
    }
  }

  # from here on: a standard error of zero (a fixed parameter) is NA
  se[se < sqrt(.Machine$double.eps)] <- as.numeric(NA)

  if (sim_args$prop_sig) {
    wald_1 <- est / se
    pe$wald <- na_fix(apply(wald_1, 1L, mean, na.rm = TRUE, trim = trim))
    pval <- 2 * (1 - pnorm(abs(wald_1)))
    pe$prop_sig <- na_fix(apply(pval, 1L, function(x) {
      x_ok <- x[is.finite(x)]
      sum(x_ok < (1 - sim_args$level)) / length(x_ok)
    }))
  }

  if (sim_args$coverage) {
    # symmetric (Wald-type) confidence intervals, based on the standard
    # error: est +/- z * se
    a <- (1 - sim_args$level) / 2
    fac <- qnorm(c(a, 1 - a))
    ci_lower_1 <- est + fac[1] * se
    ci_upper_1 <- est + fac[2] * se
    pe$ci_lower <- na_fix(apply(ci_lower_1, 1L, mean, na.rm = TRUE,
                                trim = trim))
    pe$ci_upper <- na_fix(apply(ci_upper_1, 1L, mean, na.rm = TRUE,
                                trim = trim))
    # columnwise comparison
    inside_flag <- (ci_lower_1 <= est_true) & (ci_upper_1 >= est_true)
    pe$coverage <- na_fix(apply(inside_flag, 1L, mean, na.rm = TRUE))
    if (sim_args$mcse) {
      ncov <- rowSums(!is.na(inside_flag))
      pe$coverage_mcse <- na_fix(sqrt(pe$coverage * (1 - pe$coverage) / ncov))
    }
  }

  pe
}

# lavSimulate(): the test statistics (if they were stored): the average and
# the variance of the test statistic, and the rejection rates
lav_lavaanlist_simulate_test <- function(object, print = TRUE, nd = 3L) {
  test_list <- object@testList
  ok <- which(!vapply(test_list, is.null, logical(1L)))
  if (length(ok) == 0L) {
    return(invisible(NULL))
  }
  test_names <- unique(unlist(lapply(test_list[ok], names)))
  test_names <- test_names[!test_names %in% c("none", "")]
  if (length(test_names) == 0L) {
    return(invisible(NULL))
  }
  get_num <- function(test_name, what) {
    vapply(test_list[ok], function(x) {
      val <- x[[test_name]][[what]]
      if (is.numeric(val) && length(val) == 1L) {
        as.numeric(val)
      } else {
        as.numeric(NA)
      }
    }, numeric(1L))
  }
  out <- lapply(test_names, function(test_name) {
    stat <- get_num(test_name, "stat")
    df <- get_num(test_name, "df")
    pvalue <- get_num(test_name, "pvalue")
    data.frame(test = test_name, nrep = sum(is.finite(stat)),
      df = mean(df, na.rm = TRUE),
      stat_ave = mean(stat, na.rm = TRUE),
      stat_var = stats::var(stat, na.rm = TRUE),
      reject_10 = mean(pvalue < 0.10, na.rm = TRUE),
      reject_05 = mean(pvalue < 0.05, na.rm = TRUE),
      reject_01 = mean(pvalue < 0.01, na.rm = TRUE),
      stringsAsFactors = FALSE)
  })
  out <- do.call("rbind", out)
  # no p-values (eg the standard test statistic of DWLS): NA
  for (j in seq_along(out)) {
    if (is.numeric(out[[j]])) {
      out[[j]][!is.finite(out[[j]])] <- as.numeric(NA)
    }
  }
  # no degrees of freedom: nothing to show
  out <- out[is.finite(out$df) & out$df > 0, , drop = FALSE]
  if (nrow(out) == 0L) {
    return(invisible(NULL))
  }
  rownames(out) <- NULL

  if (print) {
    info <- object@meta$est_true_info
    txt <- gettext("Test statistics (the average and the variance of the
                    test statistic, and the proportion of datasets where
                    the model is rejected at the 0.10, 0.05 and 0.01
                    level):")
    if (identical(info$source, "population")) {
      if (isTRUE(info$misspecified)) {
        txt <- paste(txt, gettext("The analysis model does not hold in the
          population: the rejection rates reflect the power of the test."))
      } else {
        txt <- paste(txt, gettext("The analysis model holds in the
          population: the rejection rates should be close to the nominal
          levels."))
      }
    }
    cat(strwrap(gsub("[[:space:]]+", " ", txt), width = 78L), sep = "\n")
    cat("\n")
    tmp <- out
    num <- vapply(tmp, is.numeric, logical(1L)) & names(tmp) != "nrep"
    tmp[num] <- lapply(tmp[num], function(x) formatC(x, digits = nd,
                                                     format = "f"))
    print(tmp, row.names = FALSE)
    cat("\n")
  }

  invisible(out)
}

# lavSimulate(): the fit measures (if they were requested)
lav_lavaanlist_simulate_fit <- function(object, print = TRUE, nd = 3L) {
  fit <- object@meta$fit_measures
  if (is.null(fit) || NCOL(fit) == 0L) {
    return(invisible(NULL))
  }
  qfun <- function(x, prob) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) {
      return(as.numeric(NA))
    }
    as.numeric(stats::quantile(x, probs = prob))
  }
  out <- data.frame(measure = colnames(fit),
    nrep = colSums(is.finite(fit)),
    ave = apply(fit, 2L, function(x) mean(x[is.finite(x)])),
    sd = apply(fit, 2L, function(x) stats::sd(x[is.finite(x)])),
    q05 = apply(fit, 2L, qfun, prob = 0.05),
    q50 = apply(fit, 2L, qfun, prob = 0.50),
    q95 = apply(fit, 2L, qfun, prob = 0.95),
    stringsAsFactors = FALSE)
  rownames(out) <- NULL

  if (print) {
    txt <- gettext("Fit measures (average, standard deviation, and the 5th,
                    50th and 95th percentile):")
    cat(strwrap(gsub("[[:space:]]+", " ", txt), width = 78L), sep = "\n")
    cat("\n")
    tmp <- out
    num <- vapply(tmp, is.numeric, logical(1L)) & names(tmp) != "nrep"
    tmp[num] <- lapply(tmp[num], function(x) formatC(x, digits = nd,
                                                     format = "f"))
    print(tmp, row.names = FALSE)
    cat("\n")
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
