# main function used by various bootstrap related functions
# this function draws the bootstrap samples, and estimates the
# free parameters for each bootstrap sample
#
# return COEF matrix of size r x npar (r = number of bootstrap samples)
#
# Ed. 9 mar 2012
#
# Notes: - faulty runs are simply ignored (with a warning)
#        - default r=1000
#
# Updates: - now we have a separate @Data slot, we only need to transform once
#            for the bollen.stine bootstrap (13 dec 2011)
#          - bug fix: we need to 'update' the fixed.x variances/covariances
#            for each bootstrap draw!!
#
# Question: if fixed.x=TRUE, should we not keep X fixed, and bootstrap Y
#           only, conditional on X?? How to implement the conditional part?

# YR 27 Aug 2022: - add keep_idx argument
#                 - always return 'full' set of bootstrap results, including
#                   failed runs (as NAs)
#                 - idx nonadmissible/error solutions as an attribute
#                 - thanks to keep_idx, it is easy to replicate/investigate
#                   these cases if needed

# YR 10 Nov 2024: - detect sam object

lavBootstrap <- function(object,                                   # nolint
                            R = 1000L,                             # nolint
                            type = "ordinary",
                            verbose = FALSE,
                            fun = "coef",
                            # return.boot = FALSE, # no use, as boot stores
                            #                      # sample indices differently
                            keep_idx = FALSE,
                            parallel = c("no", "multicore", "snow"),
                            ncpus = min(2L, max(1L, parallel::detectCores() - 2L, na.rm = TRUE)),
                            cl = NULL,
                            iseed = NULL,
                            h0_rmsea = NULL,
                            method = "refit",
                            guard = TRUE,
                            guard_tol = 0.25,
                            ...) {
  dotdotdot <- list(...)
  # the number of bootstrap draws is 'R' (as in the bootstrap = list(R = )
  # option, and in boot::boot()); the lower-case spelling 'r' is accepted
  # too, but an explicit 'R' wins
  if (!is.null(dotdotdot[["r"]])) {
    if (missing(R)) {
      R <- dotdotdot[["r"]]                                        # nolint
    }
    dotdotdot[["r"]] <- NULL
  }
  r <- R
  lav_adapt_func(environment(), dotdotdot, FALSE)

  # check object
  object <- lav_object_check_version(object)
  if (!is.null(object@optim$backend)) {
    # estimated by an external backend: every replicate is refitted
    # through lavaan() with the stored options, hence by the backend
    if (!tolower(type[1]) %in% c("nonparametric", "ordinary")) {
      lav_msg_stop(gettext(
        "only the ordinary (nonparametric) bootstrap is available for
         models estimated by an external backend."))
    }
  } else {
    lav_object_casewise_check(object, gettext("bootstrapping"),
                              rv_too = FALSE)
  }

  # checks
  type_1 <- tolower(type) # overwritten if nonparametric
  stopifnot(
    inherits(object, "lavaan"),
    type_1 %in% c(
      "nonparametric", "ordinary",
      "bollen.stine", "parametric", "yuan"
    )
  )
  if (!missing(verbose)) {
    current_verbose <- lav_verbose()
    if (lav_verbose(verbose))
      on.exit(lav_verbose(current_verbose), TRUE)
  }
  if (type_1 == "nonparametric") {
    type_1 <- "ordinary"
  }
  if (missing(parallel)) {
    parallel <- "no"
  }
  parallel <- match.arg(parallel)

  # check if options$se is not bootstrap, otherwise, we get an infinite loop
  if (object@Options$se == "bootstrap") {
    object@Options$se <- "standard"
  }

  # check if options$test is not bollen.stine
  if ("bollen.stine" %in% object@Options$test) {
    object@Options$test <- "standard"
  }

  # check for conditional.x = TRUE
  if (object@Model@conditional.x && type_1 == "yuan") {
    lav_msg_stop(gettext(
      "the yuan bootstrap is not (yet) available if conditional_x = TRUE"))
  }

  # approximate the bootstrap draws, without refitting the model?
  boot_opt <- lav_options_bootstrap(list(
    R = r, method = method, guard = guard, guard_tol = guard_tol
  ))
  method <- boot_opt$method
  if (method != "refit") {
    if (type_1 != "ordinary") {
      lav_msg_stop(gettextf(
        "The bootstrap method %1$s is only available for the ordinary
         (nonparametric) bootstrap, not for type = %2$s.",
        dQuote(method), dQuote(type_1)))
    }
    if (!(is.character(fun) && length(fun) == 1L && fun == "coef") &&
        !identical(fun, coef) && !identical(fun, lavaan::coef)) {
      lav_msg_stop(gettextf(
        "The bootstrap method %s is only available (for now) for
         fun = \"coef\".", dQuote(method)))
    }
    lavoptions_ij <- object@Options
    lavoptions_ij["iseed"] <- list(iseed)
    lavoptions_ij$bootstrap <- boot_opt$R
    lavoptions_ij$bootstrap.args <-
      boot_opt[c("method", "guard", "guard_tol")]
    lavoptions_ij$parallel <- parallel
    lavoptions_ij$ncpus <- ncpus
    lavoptions_ij["cl"] <- list(cl)
    if (lavoptions_ij$se == "bootstrap") {
      lavoptions_ij$se <- "standard"
    }
    out <- lav_bootstrap_ij(
      lavmodel = object@Model,
      lavsamplestats = object@SampleStats,
      lavdata = object@Data,
      lavoptions = lavoptions_ij,
      lavpartable = object@ParTable,
      lavimplied = object@implied,
      lavh1 = object@h1,
      lavcache = object@Cache,
      r = r,
      method = method,
      check_post = TRUE
    )
    # simple equality constraints: the draws are in the compact parameter
    # space; expand them, so that the columns correspond to coef(object)
    # (as for method = "refit")
    if (object@Model@ceq.simple.only &&
        ncol(out) == ncol(object@Model@ceq.simple.K)) {
      out_attr <- attributes(out)
      out <- out %*% t(object@Model@ceq.simple.K)
      keep_idx <- which(!names(out_attr) %in% c("dim", "dimnames"))
      attributes(out)[names(out_attr)[keep_idx]] <- out_attr[keep_idx]
    }
    colnames(out) <- names(coef(object))
    nfailed <- length(attr(out, "error.idx"))
    if (nfailed > 0L) {
      lav_msg_warn(gettextf(
        "%s bootstrap runs failed or did not converge.", nfailed))
    }
    notok <- length(attr(out, "nonadmissible"))
    if (notok > 0L) {
      lav_msg_warn(gettextf(
        "%s bootstrap runs resulted in nonadmissible solutions.", notok))
    }
    return(out)
  }

  lavoptions <- list(
    parallel = parallel, ncpus = ncpus, cl = cl,
    iseed = iseed
  )

  tocall <- c(list(as.name("lav_bootstrap_internal")),
    list(object = object, lavoptions = lavoptions, r = r,
    show_progress = verbose, type = type_1, fun = fun,
    keep_idx = keep_idx, h0_rmsea = h0_rmsea), dotdotdot)
  out <- eval(as.call(tocall))

  # new in 0.6-12: always warn for failed and nonadmissible runs
  nfailed <- length(attr(out, "error.idx")) # zero if NULL
  if (nfailed > 0L) {
    lav_msg_warn(gettextf(
      "%s bootstrap runs failed or did not converge.", nfailed))
  }

  notok <- length(attr(out, "nonadmissible")) # zero if NULL
  if (notok > 0L) {
     lav_msg_warn(gettextf(
      "%s bootstrap runs resulted in nonadmissible solutions.", notok))
  }

  out
}

# we need an internal version to be called from VCOV and lav_model_test
# when there is no lavaan object yet!
lav_bootstrap_internal <- function(object = NULL,
                                   lavdata = NULL,
                                   lavmodel = NULL,
                                   lavsamplestats = NULL,
                                   lavoptions = NULL,
                                   lavpartable = NULL,
                                   r = 1000L,
                                   show_progress = FALSE,
                                   type = "ordinary",
                                   fun = "coef",
                                   check_post = TRUE,
                                   keep_idx = FALSE,
                                   # return.boot     = FALSE,
                                   h0_rmsea = NULL,
                                   efa_reference = NULL,
                                   boot_idx_fixed = NULL,
                                   ...) {
  # warning: avoid use of 'options', 'sample' (both are used as functions
  # below...
  # options -> opt
  # sample -> samp

  # object slots
  fun_orig <- fun
  has_sam_object_flag <- FALSE
  if (!is.null(object)) {
    stopifnot(inherits(object, "lavaan"))
    # check for sam object
    if (!is.null(object@internal$sam.method)) {
      has_sam_object_flag <- TRUE
    }
    lavdata_1 <- object@Data
    lavmodel_1 <- object@Model
    lavsamplestats_1 <- object@SampleStats
    lavoptions_1 <- object@Options
    if (!is.null(lavoptions)) {
      lavoptions_1$parallel <- lavoptions$parallel
      lavoptions_1$ncpus <- lavoptions$ncpus
      lavoptions_1$cl <- lavoptions$cl
      lavoptions_1$iseed <- lavoptions$iseed
    }
    lavpartable_1 <- object@ParTable
    fun <- match.fun(fun)
    t0 <- fun(object, ...)
    t_star <- matrix(as.numeric(NA), r, length(t0))
    colnames(t_star) <- names(t0)
  } else {
    # internal version!
    lavdata_1 <- lavdata
    lavmodel_1 <- lavmodel
    lavsamplestats_1 <- lavsamplestats
    lavoptions_1 <- lavoptions
    lavpartable_1 <- lavpartable
    if (fun == "coef") {
      if (!is.null(efa_reference)) {
        # rotated EFA/ESEM: the bootstrap draws live in the (larger) *rotated*
        # parameter space, not the unrotated optimizer space (see #376)
        t_star <- matrix(as.numeric(NA), r, efa_reference$npar)
        colnames(t_star) <- efa_reference$names
      } else {
        t_star <- matrix(as.numeric(NA), r, lavmodel_1@nx.free)
      }
      lavoptions_1$test <- "none"
    } else if (fun == "test") {
      t_star <- matrix(as.numeric(NA), r, 1L)
      lavoptions_1$test <- "standard"
    } else if (fun == "coeftest") {
      t_star <- matrix(as.numeric(NA), r, lavmodel_1@nx.free + 1L)
      lavoptions_1$test <- "standard"
    }
  }

  # the bootstrap samples are given: a list (per group) of matrices with
  # row indices (or cluster indices, for clustered data), one row per
  # bootstrap sample; internal use only
  if (!is.null(boot_idx_fixed)) {
    stopifnot(type == "ordinary", is.list(boot_idx_fixed))
    r <- nrow(boot_idx_fixed[[1]])
    t_star <- t_star[seq_len(r), , drop = FALSE]
  }

  # always shut off some options:
  current_verbose <- lav_verbose()
  if (missing(show_progress)) {
    show_progress <- current_verbose
  }
  if (lav_verbose(FALSE)) on.exit(lav_verbose(current_verbose))
  lavoptions_1$check.start <- FALSE
  lavoptions_1$check.post <- FALSE
  lavoptions_1$optim.attempts <- 1L # can save a lot of time
  lavoptions_1$fit.by.level <- FALSE # no partially saturated models

  # if internal or fun == "coef", we can shut off even more
  if (is.null(object) || (is.character(fun_orig) && fun_orig == "coef")) {
    lavoptions_1$baseline <- FALSE
    lavoptions_1$h1 <- FALSE
    lavoptions_1$loglik <- FALSE
    lavoptions_1$implied <- FALSE
    lavoptions_1$store.vcov <- FALSE
    lavoptions_1$se <- "none"
    if (fun_orig == "coef") {
      lavoptions_1$test <- "none"
    }
    # the (MI)IV, JS/JSA and MGM estimators need the (unrestricted) h1
    # moments to estimate each equation, so keep h1 for their refits
    if (lavoptions_1$estimator %in% c("IV", "JS", "JSA", "MGM")) {
      lavoptions_1$h1 <- TRUE
    }
    # two-level least-squares estimation (continuous data): the sample
    # 'statistics' are the estimates of the h1 model (see
    # lav_samp_wls_2l()), so we need h1 as well
    if (lavdata_1@nlevels > 1L && !isTRUE(lavoptions_1$.categorical) &&
        lavoptions_1$estimator %in% c("WLS", "DWLS", "ULS")) {
      lavoptions_1$h1 <- TRUE
    }
  }

  # clustered/multilevel data?
  # if so, we resample whole (level-2) clusters with replacement, keeping
  # all the level-1 observations within a selected cluster together, instead
  # of resampling individual observations (the 'cluster bootstrap'; see eg
  # Field & Welsh, 2007). This applies both to single-level models with
  # cluster-robust standard errors (cluster = ) and to two-level models.
  clustered_flag <- length(lavdata_1@cluster) > 0L
  if (clustered_flag) {
    # only the (nonparametric) ordinary bootstrap makes sense here
    if (type != "ordinary") {
      lav_msg_stop(gettextf(
        "the %s bootstrap is not available for clustered/multilevel data;
         only the (nonparametric) ordinary bootstrap is supported.",
        dQuote(type)))
    }
    # for now, a single cluster (level-2) variable only
    if (length(lavdata_1@cluster) > 1L) {
      lav_msg_stop(gettext(
        "the cluster bootstrap is currently only available for a single
         cluster (level-2) variable."))
    }
    if (is.null(boot_idx_fixed)) {
      lav_msg_note(gettext(
        "clustered/multilevel data detected: the bootstrap resamples whole
         clusters (not individual observations)."))
    }
  }

  # bollen.stine, yuan, or parametric: we need the Sigma.hat values
  condx_flag <- lavmodel_1@conditional.x
  if (type == "bollen.stine" || type == "parametric" || type == "yuan") {
    sigma_hat <- lav_model_sigma(lavmodel = lavmodel_1)
    mu_hat <- lav_model_mu(lavmodel = lavmodel_1)
    # conditional.x = TRUE: sigma_hat and mu_hat are the residual covariance
    # matrix and the intercepts; the model-implied means depend on x
    if (condx_flag) {
      pi_hat <- lav_model_pi(lavmodel = lavmodel_1)
      mu_hat_x <- lapply(seq_len(lavdata_1@ngroups), function(g) {
        x_g <- lavdata_1@eXo[[g]]
        tcrossprod(x_g, pi_hat[[g]]) + rep(drop(mu_hat[[g]]), each = nrow(x_g))
      })
    }
  }

  # parametric: continuous data only (the generated values are not ordered)
  if (type == "parametric" && lavmodel_1@categorical) {
    lav_msg_stop(gettext(
      "parametric bootstrap not available for categorical/ordinal data"))
  }

  # can we use the original data, or do we need to transform it first?
  if (type == "bollen.stine" || type == "yuan") {
    # check if data is continuous
    if (lavmodel_1@categorical) {
      lav_msg_stop(gettext(
        "bollen.stine/yuan bootstrap not available for categorical/ordinal data"
        ))
    }
    # check if data is complete
    if (lavoptions_1$missing != "listwise") {
      lav_msg_stop(gettext(
        "bollen.stine/yuan bootstrap not available for missing data"))
    }
    data_x <- vector("list", length = lavdata_1@ngroups)
  } else {
    data_x <- lavdata_1@X
  }

  # if bollen.stine, transform data here
  if (type == "bollen.stine" && condx_flag) {
    # conditional.x = TRUE: transform the residuals of the (unrestricted)
    # regressions of y on x, and add the model-implied (conditional) means
    for (g in 1:lavsamplestats_1@ngroups) {
      e_1 <- unname(lm.fit(x = cbind(1, lavdata_1@eXo[[g]]),
                           y = lavdata_1@X[[g]])$residuals)
      e_1 <- as.matrix(e_1)
      s_inv_sqrt <- lav_mat_sym_sqrt(solve(crossprod(e_1) / nrow(e_1)))
      sigma_sqrt <- lav_mat_sym_sqrt(sigma_hat[[g]])
      data_x[[g]] <- e_1 %*% s_inv_sqrt %*% sigma_sqrt + mu_hat_x[[g]]
    }
  } else if (type == "bollen.stine") {
    for (g in 1:lavsamplestats_1@ngroups) {
      sigma_sqrt <- lav_mat_sym_sqrt(sigma_hat[[g]])
      s_inv_sqrt <- lav_mat_sym_sqrt(lavsamplestats_1@icov[[g]])

      # center (needed???)
      x_1 <- scale(lavdata_1@X[[g]], center = TRUE, scale = FALSE)

      # transform
      x_1 <- x_1 %*% s_inv_sqrt %*% sigma_sqrt

      # add model-based mean
      if (lavmodel_1@meanstructure) {
        x_1 <- scale(x_1, center = (-1 * mu_hat[[g]]), scale = FALSE)
      }

      # transformed data
      data_x[[g]] <- x_1
    }

    # if yuan, transform data here
  } else if (type == "yuan") {
    # page numbers refer to Yuan et al, 2007
    # Define a function to find appropriate value of a
    # (p. 272); code supplied 16 jun 2016 by Cheng & Wu
    search_a <- function(f0, d, p) {
      if (f0 == 0) {
        a0 <- 0
        return(a0)
      }
      max_a <- 1 / (1 - min(d)) - 1e-3
      # starting value; Yuan p. 272
      a0 <- min(sqrt(2 * f0 / sum((d - 1)^2)), max_a)

      # See Yuan p. 280
      for (i in 1:50) {
        dia <- a0 * d + (1 - a0)
        g1 <- -sum(log(dia)) + sum(dia) - p
        dif <- g1 - f0
        if (abs(dif) < 1e-6) {
          return(a0)
        }
        g2 <- a0 * sum((d - 1)^2 / dia)
        a0 <- min(max(a0 - dif / g2, 0), max_a)
      }
      # if search fails to converge in 50 iterations
      lav_msg_warn(gettext("yuan bootstrap search for `a` did not converge.
                           h0_rmsea may be too large."))
      a0
    }

    # Now use g.a within each group
    for (g in 1:lavsamplestats_1@ngroups) {
      s <- lavsamplestats_1@cov[[g]]
      # test is in Fit slot
      ghat <- object@test[[1]]$stat.group[[g]]
      df <- object@test[[1]]$df
      sigmahat <- sigma_hat[[g]]
      nmv <- nrow(sigmahat)
      n <- nrow(lavdata_1@X[[g]])

      # Calculate tauhat_1, middle p. 267.
      # Yuan et al note that tauhat_1 could be negative;
      # if so, we need to let S.a = Sigmahat. (see middle p 275)
      ifelse(length(h0_rmsea) == 0,
        tau_hat <- (ghat - df) / (n - 1), # middle p 267
        tau_hat <- df * (h0_rmsea * h0_rmsea)
      ) # middle p 273

      if (tau_hat >= 0) {
        # from Cheng and Wu
        el_1 <- t(chol(sigmahat))
        ese <- forwardsolve(el_1, t(forwardsolve(el_1, s)))
        d <- eigen(ese, symmetric = TRUE, only.values = TRUE)$values
        if ("a" %in% names(list(...))) {
          a <- list(...)$a
        } else {
          # Find a to minimize g.a
          a <- search_a(tau_hat, d, nmv)
        }
        # Calculate S_a (p. 267)
        s_a <- a * s + (1 - a) * sigmahat
      } else {
        s_a <- sigmahat
      }

      # Transform the data (p. 263)
      s_a_sqrt <- lav_mat_sym_sqrt(s_a)
      s_inv_sqrt <- lav_mat_sym_sqrt(lavsamplestats_1@icov[[g]])

      x_1 <- lavdata_1@X[[g]]
      x_1 <- x_1 %*% s_inv_sqrt %*% s_a_sqrt

      # transformed data
      data_x[[g]] <- x_1
    }
  }

  # run bootstraps
  fn <- function(b) {
    # create bootstrap sample, and generate new 'data' object
    if (type == "bollen.stine" || type == "ordinary" || type == "yuan") {
      # take a bootstrap sample for each group
      boot_idx_1 <- vector("list", length = lavdata_1@ngroups)
      # for clustered data: (relabeled) cluster ids for the resampled data
      boot_clus_1 <- if (clustered_flag) {
        vector("list", length = lavdata_1@ngroups)
      } else {
        NULL
      }
      # Note: we generate the bootstrap indices separately for each group, to
      #       ensure the group sizes (or, when clustered, the number of
      #       clusters per group) do not change!
      for (g in 1:lavdata_1@ngroups) {
        if (clustered_flag) {
          # cluster bootstrap: resample whole (level-2) clusters, keeping all
          # observations within a selected cluster together. The number of
          # clusters is held fixed; the total N may vary across samples.
          cl_idx <- lavdata_1@Lp[[g]]$cluster.idx[[2L]]
          cl_rows <- split(seq_along(cl_idx), cl_idx) # row indices / cluster
          nclus <- length(cl_rows)
          stopifnot(nclus > 1L)
          if (!is.null(boot_idx_fixed)) {
            # the bootstrap samples are given (no random sampling)
            cl_boot <- boot_idx_fixed[[g]][b, ]
          } else {
            cl_boot <- sample.int(nclus, replace = TRUE)
          }
          boot_idx <- unlist(cl_rows[cl_boot], use.names = FALSE)
          # relabel: each resampled cluster instance gets a fresh id, so a
          # cluster drawn more than once is treated as several distinct
          # clusters
          new_clus <- rep.int(seq_along(cl_boot), lengths(cl_rows[cl_boot]))
          boot_clus_1[[g]] <- matrix(new_clus, ncol = 1L)
        } else {
          # exclude empty cases (all-NA rows) from the resampling pool: they
          # carry no information and are excluded from the analysis N, but are
          # kept in @X for bookkeeping. Resampling them would make the
          # effective N vary across bootstrap samples (see github issue #520).
          empty_idx <- lavdata_1@Mp[[g]]$empty.idx
          if (length(empty_idx) > 0L) {
            pool <- seq_len(nrow(lavdata_1@X[[g]]))[-empty_idx]
          } else {
            pool <- seq_len(nrow(lavdata_1@X[[g]]))
          }
          stopifnot(length(pool) > 1L)
          if (!is.null(boot_idx_fixed)) {
            # the bootstrap samples are given (no random sampling)
            boot_idx <- boot_idx_fixed[[g]][b, ]
          } else {
            boot_idx <- pool[sample.int(length(pool), replace = TRUE)]
          }
        }
        boot_idx_1[[g]] <- boot_idx
        data_x[[g]] <- data_x[[g]][boot_idx, , drop = FALSE]
      }
      new_data <- lav_data_update(
        lavdata = lavdata_1, new_x = data_x,
        boot_idx = boot_idx_1,
        boot_clus = boot_clus_1,
        lavoptions = lavoptions_1
      )
    } else { # parametric! (using sign-invariant method for reproducibility)
      for (g in 1:lavdata_1@ngroups) {
        if (condx_flag) {
          # given the observed values of x
          data_x[[g]] <- mu_hat_x[[g]] + lav_mvrnorm(
            n = nrow(mu_hat_x[[g]]),
            sigma_1 = sigma_hat[[g]],
            mu = rep(0, nrow(sigma_hat[[g]]))
          )
        } else {
          data_x[[g]] <- lav_mvrnorm(
            n = lavdata_1@nobs[[g]],
            sigma_1 = sigma_hat[[g]],
            mu = mu_hat[[g]]
          )
        }
      }
      new_data <- lav_data_update(
        lavdata = lavdata_1, new_x = data_x,
        lavoptions = lavoptions_1
      )
    }

    # show progress?
    if (show_progress) {
      cat(if (interactive()) "\r" else "",
          "  ... bootstrap draw number:", sprintf("%4d", b))
    }
    boot_sample_stats <- try(lav_samp_from_data(
      lavdata       = new_data,
      lavoptions    = lavoptions_1
    ), silent = TRUE)
    if (inherits(boot_sample_stats, "try-error")) {
      if (show_progress) {
        cat("     FAILED: creating sample statistics\n")
        cat(boot_sample_stats[1])
      }
      out <- as.numeric(NA)
      attr(out, "nonadmissible.flag") <- TRUE
      if (keep_idx) {
        attr(out, "BOOT.idx") <- boot_idx_1
      }
      return(out)
    }
    if (has_sam_object_flag) {
      # also need h1
      booth1 <- lav_h1_implied_logl(lavdata = new_data,
        lavsamplestats = boot_sample_stats, lavpartable = lavpartable_1,
        lavoptions = lavoptions_1)
    }

    # do we need to update Model slot? only if we have fixed exogenous
    # covariates, as their variances/covariances are stored in GLIST
    if (lavmodel_1@fixed.x &&
        length(lav_pt_vnames(lavpartable_1, "ov.x")) > 0L) {
      model_boot <- NULL
    } else {
      model_boot <- lavmodel_1
    }

    # fit model on bootstrap sample
    if (has_sam_object_flag) {
      new_object <- object
      new_object@Data <- new_data
      new_object@SampleStats <- boot_sample_stats
      new_object@h1 <- booth1
      # what about lavoptions?
      fit_boot <- suppressWarnings(try(sam(new_object, se = "none"),
                                       silent = FALSE)) # show what is wrong
    } else {
      fit_boot <- suppressWarnings(try(lavaan(
        slot_options = lavoptions_1,
        slot_par_table = lavpartable_1,
        slot_model = model_boot,
        slot_sample_stats = boot_sample_stats,
        slot_data = new_data
      ), silent = FALSE))
    }
    if (inherits(fit_boot, "try-error")) {
      if (show_progress) {
        cat("     FAILED: with ERROR message\n")
      }
      out <- as.numeric(NA)
      attr(out, "nonadmissible.flag") <- TRUE
      if (keep_idx) {
        attr(out, "BOOT.idx") <- boot_idx_1
      }
      return(out)
    }
    if (!fit_boot@optim$converged) {
      if (show_progress) {
        cat("     FAILED: no convergence\n")
      }
      out <- as.numeric(NA)
      attr(out, "nonadmissible.flag") <- TRUE
      if (keep_idx) {
        attr(out, "BOOT.idx") <- boot_idx_1
      }
      return(out)
    }

    # extract information we need
    if (is.null(object)) { # internal use only!
      if (fun == "coef") {
        if (!is.null(efa_reference)) {
          # rotated EFA/ESEM: extract the *rotated* parameters and align the
          # factors (sign + order) to the original solution (see #376)
          out <- try(lav_efa_bootstrap_align_coef(
            lavmodel = fit_boot@Model, lavpartable = fit_boot@ParTable,
            ref_lambda = efa_reference$ref_lambda,
            general_first = isTRUE(efa_reference$general_first)
          ), silent = TRUE)
          if (inherits(out, "try-error")) {
            if (show_progress) {
              cat("     FAILED: aligning rotated bootstrap solution\n")
            }
            out <- as.numeric(NA)
            attr(out, "nonadmissible.flag") <- TRUE
            if (keep_idx) {
              attr(out, "BOOT.idx") <- boot_idx_1
            }
            return(out)
          }
        } else {
          out <- fit_boot@optim$x
        }
      } else if (fun == "test") {
        out <- fit_boot@test[[1L]]$stat
      } else if (fun == "coeftest") {
        out <- c(fit_boot@optim$x, fit_boot@test[[1L]]$stat)
      }
    } else { # general use
      out <- try(as.numeric(fun(fit_boot, ...)), silent = TRUE)
    }
    if (inherits(out, "try-error")) {
      if (show_progress) {
        cat("     FAILED: applying fun to fit.boot\n")
      }
      out <- as.numeric(NA)
      attr(out, "nonadmissible.flag") <- TRUE
      if (keep_idx) {
        attr(out, "BOOT.idx") <- boot_idx_1
      }
      return(out)
    }

    # check if the solution is admissible
    admissible_flag <- suppressWarnings(lavInspect(fit_boot, "post.check"))
    attr(out, "nonadmissible.flag") <- !admissible_flag

    if (show_progress) {
      cat(
        "   OK -- niter = ",
        sprintf("%3d", fit_boot@optim$iterations), " fx = ",
        sprintf("%11.9f", fit_boot@optim$fx),
        # proposed by issue #519 Shu Fai Cheung
        if (admissible_flag) " " else "n", "",
        if (interactive()) "" else "\n"
      )
    }

    if (keep_idx) {
      # add BOOT.idx (for all groups)
      attr(out, "BOOT.idx") <- boot_idx_1
    }

    out
  } # end-of-fn

  # get parallelization options
  parallel <- lavoptions_1$parallel[1]
  ncpus <- lavoptions_1$ncpus
  cl <- lavoptions_1[["cl"]] # often NULL
  iseed <- lavoptions_1[["iseed"]] # often NULL

  # the next 8 lines are borrowed from the boot package
  have_mc <- have_snow <- FALSE
  if (parallel != "no" && ncpus > 1L) {
    if (parallel == "multicore") {
      have_mc <- .Platform$OS.type != "windows"
    } else if (parallel == "snow") {
      have_snow <- TRUE
    }
    if (!have_mc && !have_snow) ncpus <- 1L
    loadNamespace("parallel") # before recording seed!
  }

  # iseed:
  # this follows a proposal of Shu Fai Cheung (see github issue #240)
  # - iseed is used for both serial and parallel
  # - if iseed is not set, iseed is generated + .Random.seed created/updated
  #     -> tmp.seed <- NA
  # - if iseed is set: don't touch .Random.seed (if it exists)
  #     -> tmp.seed <- .Random.seed (if it exists)
  #     -> tmp.seed <- NULL (if it does not exist)
  if (is.null(iseed)) {
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      runif(1)
    }
    # identical(temp.seed, NA): Will not change .Random.seed in GlobalEnv
    temp_seed <- NA
    iseed <- runif(1, 0, 999999999)
  } else {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      temp_seed <-
        get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else {
      # is.null(temp.seed): Will remove .Random.seed in GlobalEnv
      #                     if serial.
      #                     If parallel, .Random.seed will not be touched.
      temp_seed <- NULL
    }
  }
  if (!(ncpus > 1L && (have_mc || have_snow))) { # Only for serial
    set.seed(iseed)
  }


  # this is adapted from the boot function in package boot
  rr <- r
  if (show_progress) {
    cat("\n")
  }
  res <- if (ncpus > 1L && (have_mc || have_snow)) {
    if (have_mc) {
      rngkind_old <- RNGkind() # store current kind
      RNGkind("L'Ecuyer-CMRG") # to allow for reproducible results
      set.seed(iseed)
      parallel::mclapply(seq_len(rr), fn, mc.cores = ncpus)
    } else if (have_snow) {
      list(...) # evaluate any promises
      if (is.null(cl)) {
        cl <- parallel::makePSOCKcluster(rep("localhost", ncpus))
        # # No need for
        # if(RNGkind()[1L] == "L'Ecuyer-CMRG")
        # clusterSetRNGStream() always calls `RNGkind("L'Ecuyer-CMRG")`
        parallel::clusterSetRNGStream(cl, iseed = iseed)
        res <- parallel::parLapply(cl, seq_len(rr), fn)
        parallel::stopCluster(cl)
        res
      } else {
        parallel::parLapply(cl, seq_len(rr), fn)
      }
    }
  } else {
    lapply(seq_len(rr), fn)
  }
  if (show_progress) {
    cat("\n")
  }
  # restore old RNGkind()
  if (ncpus > 1L && have_mc) {
    RNGkind(rngkind_old[1], rngkind_old[2], rngkind_old[3])
  }

  # fill in container
  t_star[] <- do.call("rbind", res)

  # handle errors
  error_idx <- which(sapply(res, function(x) is.na(x[1L])))
  attr(t_star, "error.idx") <- error_idx # could be integer(0L)

  # handle nonadmissible solutions
  if (check_post) {
    notok <- which(sapply(res, attr, "nonadmissible.flag"))
    if (length(error_idx) > 0L) {
      notok <- notok[-which(notok %in% error_idx)]
    }
    attr(t_star, "nonadmissible") <- notok
  }

  # store iseed
  attr(t_star, "seed") <- iseed

  # handle temp.seed
  if (!is.null(temp_seed) && !identical(temp_seed, NA)) {
    assign(".Random.seed", temp_seed, envir = .GlobalEnv)                   # nolint start
  } else if (is.null(temp_seed) && !(ncpus > 1L && (have_mc || have_snow))) {
    # serial
    rm(.Random.seed, pos = 1)
  } else if (is.null(temp_seed) && (ncpus > 1L && have_mc)) {
    # parallel/multicore only
    rm(.Random.seed, pos = 1) # because set used set.seed()                 # nolint end
  }

  # store BOOT.idx per group
  if (keep_idx) {
    boot_idx_1 <- vector("list", length = lavsamplestats_1@ngroups)
    for (g in 1:lavsamplestats_1@ngroups) {
      # note that failed runs (NULL) are removed (for now)
      boot_idx_1[[g]] <- do.call(
        "rbind",
        lapply(res, function(x) attr(x, "BOOT.idx")[[g]])
      )
    }
    attr(t_star, "boot.idx") <- boot_idx_1
  }

  #    # No use, as boot package stores the sample indices differently
  #    # See boot:::boot.array() versus lav_bootstrap_indices()
  #    if(return.boot) {
  #        # mimic output boot function
  #
  #        if(is.null(object)) {
  #            stop("lavaan ERROR: return.boot = TRUE requires a full
  #                  lavaan object")
  #        }
  #
  #        # we start with ordinary only for now
  #        stopifnot(type == "ordinary")
  #
  #        if(! type %in% c("ordinary", "parametric")) {
  #            stop("lavaan ERROR: only ordinary and parametric bootstrap are
  #                  supported if return.boot = TRUE")
  #        } else {
  #            sim <- type
  #        }
  #
  #        statistic. <- function(data, idx) {
  #                         data.boot <- data[idx,]
  #                         fit.boot <- update(object, data = data.boot)
  #                         out <- try(fun(fit.boot, ...), silent = TRUE)
  #                         if(inherits(out, "try-error")) {
  #                             out <- rep(as.numeric(NA), length(t0))
  #                         }
  #                         out
  #                     }
  #        attr(t.star, "seed") <- NULL
  #        attr(t.star, "nonadmissible") <- NULL
  #        out <- list(t0 = t0, t = t.star, r = RR,
  #                    data = lavInspect(object, "data"),
  #                    seed = iseed, statistic = statistic.,
  #                    sim = sim, call = mc)
  #
  #        #if(sim == "parametric") {
  #        #    ran.gen. <- function() {} # TODO
  #        #    out <- c(out, list(ran.gen = ran.gen, mle = mle))
  #        #} else if(sim == "ordinary") {
  #            stype <- "i"
  #            strata <- rep(1, nobs(object))
  #            weights <- 1/tabulate(strata)[strata]
  #            out <- c(out, list(stype = stype, strata = strata,
  #                                weights = weights))
  #        #}
  #
  #        class(out) <- "boot"
  #        return(out)
  #    }
  #
  t_star
}

# create matrix with indices to reconstruct the bootstrap samples
# per group
# (originally needed for BCa confidence intervals)
#
# rows are the (r) bootstrap runs
# columns are the (N) observations
#
# simple version: no strata, no weights
#
lav_bootstrap_indices <- function(r = 0L,
                                  nobs = list(0L), # per group
                                  parallel = "no",
                                  ncpus = 1L,
                                  cl = NULL,
                                  iseed = NULL,
                                  merge_groups = FALSE,
                                  return_freq = FALSE) {
  # iseed must be set!
  stopifnot(!is.null(iseed))

  if (return_freq && !merge_groups) {
    lav_msg_stop(gettext("return_freq only available if merge_groups = TRUE"))
  }

  if (is.integer(nobs)) {
    nobs <- list(nobs)
  }

  # number of groups
  ngroups <- length(nobs)

  # mimic 'random' sampling from lav_bootstrap_internal:

  # the next 7 lines are borrowed from the boot package
  have_mc <- have_snow <- FALSE
  parallel <- parallel[1]
  if (parallel != "no" && ncpus > 1L) {
    if (parallel == "multicore") {
      have_mc <- .Platform$OS.type != "windows"
    } else {
      if (parallel == "snow") have_snow <- TRUE
    }
    if (!have_mc && !have_snow) ncpus <- 1L
    loadNamespace("parallel") # before recording seed!
  }
  temp_seed <- NULL
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    temp_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  if (!(ncpus > 1L && (have_mc || have_snow))) { # Only for serial
    set.seed(iseed)
  }

  # fn() returns indices per group
  fn <- function(b) {
    boot_idx_1 <- vector("list", length = ngroups)
    offset_1 <- cumsum(c(0, unlist(nobs)))
    for (g in 1:ngroups) {
      stopifnot(nobs[[g]] > 1L)
      boot_idx <- sample.int(nobs[[g]], replace = TRUE)
      if (merge_groups) {
        boot_idx_1[[g]] <- boot_idx + offset_1[g]
      } else {
        boot_idx_1[[g]] <- boot_idx
      }
    }
    boot_idx_1
  }

  rr <- r
  res <- if (ncpus > 1L && (have_mc || have_snow)) {
    if (have_mc) {
      rngkind_old <- RNGkind() # store current kind
      RNGkind("L'Ecuyer-CMRG") # to allow for reproducible results
      set.seed(iseed)
      parallel::mclapply(seq_len(rr), fn, mc.cores = ncpus)
    } else if (have_snow) {
      # list(...) # evaluate any promises
      if (is.null(cl)) {
        cl <- parallel::makePSOCKcluster(rep("localhost", ncpus))
        parallel::clusterSetRNGStream(cl, iseed = iseed)
        res <- parallel::parLapply(cl, seq_len(rr), fn)
        parallel::stopCluster(cl)
        res
      } else {
        parallel::parLapply(cl, seq_len(rr), fn)
      }
    }
  } else {
    lapply(seq_len(rr), fn)
  }

  # restore old RNGkind()
  if (ncpus > 1L && have_mc) {
    RNGkind(rngkind_old[1], rngkind_old[2], rngkind_old[3])
  }

  # handle temp.seed
  if (!is.null(temp_seed) && !identical(temp_seed, NA)) {            # nolint start
    assign(".Random.seed", temp_seed, envir = .GlobalEnv)
  } else if (is.null(temp_seed) && !(ncpus > 1L && (have_mc || have_snow))) {
    # serial
    rm(.Random.seed, pos = 1)
  } else if (is.null(temp_seed) && (ncpus > 1L && have_mc)) {
    # parallel/multicore only
    rm(.Random.seed, pos = 1) # because set used set.seed()          # nolint end
  }


  # assemble IDX
  boot_idx_1 <- vector("list", length = ngroups)
  for (g in 1:ngroups) {
    # FIXME: handle failed runs
    boot_idx_1[[g]] <- do.call("rbind", lapply(res, "[[", g))
  }

  # merge groups
  if (merge_groups) {
    out <- do.call("cbind", boot_idx_1)
  } else {
    out <- boot_idx_1
  }

  # NOTE: the order of the indices is different from the boot package!
  # we fill in the matrix 'row-wise' (1 row = sample(N, replace = TRUE)),
  # while boot fills in the matrix 'column-wise'
  # this also explains why we get different results with return.boot = TRUE
  # despite using the same iseed

  # return frequencies instead?
  if (return_freq && merge_groups) {
    out <- t(apply(out, 1L, tabulate, ncol(out)))
  }

  out
}


# -------------------------------------------------------------------------- #
# Shared bootstrap confidence-interval helpers
#
# These helpers are used by both parameterEstimates() and lavEffects() so that
# the bootstrap confidence interval machinery lives in a single place.
# -------------------------------------------------------------------------- #

# local copy of 'norm.inter' from the boot package (not exported there).
# Given a vector 't' of (bootstrap) realizations and a vector 'alpha' of
# probabilities, it returns, per requested alpha, cbind(round(rk, 2), q) where
# 'q' is the interpolated order statistic (the boot-package interpolation on
# the normal quantile scale). Used for the 'basic', 'perc' and 'bca' methods.
lav_bootstrap_norm_inter <- function(t, alpha) {
  t <- t[is.finite(t)]
  tmp_r <- length(t)
  rk <- (tmp_r + 1) * alpha
  if (!all(rk > 1 & rk < tmp_r)) {
    lav_msg_warn(gettext("Extreme order statistics used as endpoints."))
  }
  k <- trunc(rk)
  inds <- seq_along(k)
  out <- inds
  kvs <- k[k > 0 & k < tmp_r]
  tstar <- sort(t, partial = sort(union(c(1, tmp_r), c(kvs, kvs + 1))))
  ints <- (k == rk)
  if (any(ints)) out[inds[ints]] <- tstar[k[inds[ints]]]
  out[k == 0] <- tstar[1L]
  out[k == tmp_r] <- tstar[tmp_r]
  not <- function(v) xor(rep(TRUE, length(v)), v)
  temp <- inds[not(ints) & k != 0 & k != tmp_r]
  temp1 <- qnorm(alpha[temp])
  temp2 <- qnorm(k[temp] / (tmp_r + 1))
  temp3 <- qnorm((k[temp] + 1) / (tmp_r + 1))
  tk <- tstar[k[temp]]
  tk1 <- tstar[k[temp] + 1L]
  out[temp] <- tk + (temp1 - temp2) / (temp3 - temp2) * (tk1 - tk)
  cbind(round(rk, 2), out)
}

# Compute bootstrap confidence interval bounds for a set of 'p' quantities.
#
# Arguments:
#   boot_t : R x p matrix of bootstrap realizations of the quantities (may
#            contain NA/Inf values; these are ignored). Not used for the
#            "norm" method.
#   t0     : length-p vector of point estimates.
#   boot_ci_type : one of "norm", "basic", "perc", "bca.simple", "bca".
#   level  : the confidence level.
#   se     : length-p vector of standard errors (required for "norm").
#   bias   : length-p vector of bias estimates (only for "norm"); if NULL, it
#            is computed as colMeans(boot_t) - t0.
#   acc    : length-p vector of acceleration constants (only for "bca"); for
#            "bca.simple" the acceleration is taken to be zero.
#
# Returns a p x 2 matrix with the lower and upper confidence bounds. For
# quantities with no bootstrap variability (or with se = 0), the bounds default
# to the point estimate.
lav_bootstrap_ci <- function(boot_t = NULL, t0, boot_ci_type = "perc",
                             level = 0.95, se = NULL, bias = NULL,
                             acc = NULL) {
  boot_ci_type <- match.arg(boot_ci_type,
    c("norm", "basic", "perc", "bca.simple", "bca"))
  p <- length(t0)
  ci <- cbind(t0, t0)
  dimnames(ci) <- NULL

  if (boot_ci_type == "norm") {
    stopifnot(!is.null(se))
    if (is.null(bias)) {
      bias <- colMeans(boot_t, na.rm = TRUE) - t0
    }
    fac <- qnorm(c((1 - level) / 2, 1 - (1 - level) / 2))
    ci <- (t0 - bias) + se %o% fac
    return(ci)
  }

  stopifnot(!is.null(boot_t))
  boot_t <- as.matrix(boot_t)

  if (boot_ci_type == "basic") {
    alpha <- (1 + c(level, -level)) / 2
    qq <- apply(boot_t, 2L, lav_bootstrap_norm_inter, alpha)
    ci <- 2 * ci - t(qq[c(3L, 4L), , drop = FALSE])
  } else if (boot_ci_type == "perc") {
    alpha <- (1 + c(-level, level)) / 2
    qq <- apply(boot_t, 2L, lav_bootstrap_norm_inter, alpha)
    ci <- t(qq[c(3L, 4L), , drop = FALSE])
  } else if (boot_ci_type %in% c("bca.simple", "bca")) {
    alpha <- (1 + c(-level, level)) / 2
    zalpha <- qnorm(alpha)
    if (is.null(acc)) {
      acc <- numeric(p) # bca.simple: acceleration = 0
    }
    for (i in seq_len(p)) {
      t <- boot_t[, i]
      t <- t[is.finite(t)]
      # no bootstrap variability? keep the point estimate
      if (length(t) < 2L || var(t) == 0) {
        next
      }
      w <- qnorm(sum(t < t0[i]) / length(t))
      a <- acc[i]
      adj_alpha <- pnorm(w + (w + zalpha) / (1 - a * (w + zalpha)))
      qq <- lav_bootstrap_norm_inter(t, adj_alpha)
      ci[i, ] <- qq[, 2L]
    }
  }

  ci
}

# Compute the acceleration constants for the BCa method, using empirical
# influence values obtained by regressing the bootstrap realizations 'boot_t'
# (R x p) on the bootstrap frequency design matrix 'design' (R x k, including
# the intercept column). Returns a length-p vector of acceleration constants.
lav_bootstrap_acceleration <- function(boot_t, design) {
  boot_t <- as.matrix(boot_t)
  tmp_lm <- stats::lm.fit(x = design, y = boot_t)
  tmp_beta <- tmp_lm$coefficients
  # lm.fit() returns 'coefficients' as a plain vector when y has a single
  # column; coerce to a matrix so the indexing below always works
  if (!is.matrix(tmp_beta)) {
    tmp_beta <- matrix(tmp_beta, ncol = ncol(boot_t))
  }
  tmp_beta <- unname(tmp_beta)[-1L, , drop = FALSE]
  tmp_ll <- rbind(0, tmp_beta)
  apply(tmp_ll, 2L, function(x) {
    tmp_l <- x - mean(x)
    sum(tmp_l^3) / (6 * sum(tmp_l^2)^1.5)
  })
}

# The acceleration constants for the BCa method can be obtained in two ways:
#
# - type = "design": by regressing the bootstrap realizations on the bootstrap
#   frequencies (see lav_bootstrap_acceleration()); this needs more
#   (successful) bootstrap runs than observations, and no sampling weights
# - type = "ij": from the (analytic) infinitesimal jackknife influence values
#   of the free parameters (the casewise scores, premultiplied by the inverse
#   of the observed information); this works for any number of bootstrap
#   runs, but it is only available if the casewise scores are available (see
#   lav_bootstrap_ij_check()); for clustered data (cluster bootstrap), the
#   influence values of the clusters are used
#
# The "ij" type is used if the bootstrap draws themselves were obtained by
# the infinitesimal jackknife (bootstrap method "ij" or "hoij2"), or if the
# prerequisites for the "design" type are not met.
lav_bootstrap_bca_setup <- function(object, error_idx = integer(0L)) {
  clustered <- length(object@Data@cluster) > 0L
  r <- object@Options$bootstrap
  design_ok <- (r - length(error_idx)) >= object@SampleStats@ntotal &&
    is.null(object@Data@weights[[1]]) && !clustered
  ij_ok <- !inherits(try(lav_bootstrap_ij_check(
    lavmodel = object@Model, lavdata = object@Data,
    lavoptions = object@Options, method = "ij"
  ), silent = TRUE), "try-error")
  use_ij <- ij_ok &&
    (lav_bootstrap_method(object@Options) != "refit" || !design_ok)

  if (!use_ij) {
    # (this stops with an informative message if the prerequisites for
    # the design matrix are not met)
    design <- lav_bootstrap_bca_design(object, error_idx)
    return(list(type = "design", design = design))
  }

  infl <- lav_bootstrap_ij_influence(
    lavmodel = object@Model, lavsamplestats = object@SampleStats,
    lavdata = object@Data, lavoptions = object@Options,
    lavimplied = object@implied, lavh1 = object@h1, lavcache = object@Cache
  )
  # cluster bootstrap: the influence values of the clusters
  if (clustered) {
    for (g in seq_along(infl)) {
      infl[[g]] <- rowsum.default(infl[[g]],
        group = object@Data@Lp[[g]]$cluster.idx[[2L]], reorder = FALSE)
    }
  }
  list(type = "ij", design = NULL, infl = infl)
}

# the acceleration constants for the columns of 'boot_t' (the bootstrap
# realizations of some functions of the free parameters); 'boot_coef' are
# the corresponding bootstrap realizations of the free parameters themselves
lav_bootstrap_bca_acc <- function(bca, boot_t, boot_coef) {
  boot_t <- as.matrix(boot_t)
  if (bca$type == "design") {
    stopifnot(nrow(bca$design) == nrow(boot_t))
    return(lav_bootstrap_acceleration(boot_t, bca$design))
  }

  # the influence values of a function phi(theta) of the free parameters
  # are the influence values of theta, times the gradient of phi; the
  # gradient is estimated by regressing the bootstrap realizations of phi
  # on those of theta
  boot_coef <- as.matrix(boot_coef)
  stopifnot(nrow(boot_coef) == nrow(boot_t))
  x_ok <- stats::complete.cases(boot_coef) &
    apply(boot_coef, 1L, function(x) all(is.finite(x)))
  acc <- numeric(ncol(boot_t))
  same <- identical(dim(boot_t), dim(boot_coef)) &&
    isTRUE(all.equal(unclass(boot_t), unclass(boot_coef),
                     check.attributes = FALSE))
  for (j in seq_len(ncol(boot_t))) {
    if (same) {
      grad <- numeric(ncol(boot_coef))
      grad[j] <- 1
    } else {
      ok <- x_ok & is.finite(boot_t[, j])
      if (sum(ok) <= ncol(boot_coef) + 1L) {
        next
      }
      grad <- stats::lm.fit(
        x = cbind(1, boot_coef[ok, , drop = FALSE]), y = boot_t[ok, j]
      )$coefficients[-1L]
      grad[!is.finite(grad)] <- 0
    }
    # influence values, centered per group
    num <- 0
    den <- 0
    for (g in seq_along(bca$infl)) {
      tmp_l <- drop(bca$infl[[g]] %*% grad)
      tmp_l <- tmp_l - mean(tmp_l)
      num <- num + sum(tmp_l^3)
      den <- den + sum(tmp_l^2)
    }
    if (den > 0) {
      acc[j] <- num / (6 * den^1.5)
    }
  }

  acc
}

# Build the design matrix used to compute empirical influence values for the
# BCa method: an intercept column followed by the bootstrap frequency matrix,
# with one reference case per group removed (to avoid collinearity, since the
# frequencies within a group sum to the group size). Returns an
# R_successful x k matrix, where R_successful is the number of non-failed
# bootstrap runs. Performs the BCa prerequisite checks and stops with an
# informative message if they are not met. 'object' is a fitted lavaan object
# that was fitted with se = "bootstrap"; 'error_idx' are the indices of the
# failed bootstrap runs (as stored in the attribute of lav_inspect_boot()).
lav_bootstrap_bca_design <- function(object, error_idx = integer(0L)) {
  lavoptions <- object@Options
  nobs   <- object@SampleStats@nobs
  ntotal <- object@SampleStats@ntotal

  # BCa is not available for the cluster bootstrap: the frequency-matrix
  # reconstruction below assumes individual observations are resampled with
  # a fixed total N, which is not the case when whole clusters are resampled.
  if (length(object@Data@cluster) > 0L) {
    lav_msg_stop(gettext(
      "BCa confidence intervals are not available for clustered/multilevel
       data (cluster bootstrap)."))
  }

  # number of bootstrap runs requested
  r <- lavoptions$bootstrap

  # we need enough (successful) bootstrap runs
  n_ok <- r - length(error_idx)
  if (n_ok < ntotal) {
    lav_msg_stop(gettextf(
      "BCa confidence intervals require more (successful) bootstrap runs
       (%1$s) than the number of observations (%2$s).", n_ok, ntotal))
  }

  # does not work with sampling weights (yet)
  if (!is.null(object@Data@weights[[1]])) {
    lav_msg_stop(gettext(
      "BCa confidence intervals not available in the presence of sampling
       weights."))
  }

  # we need the seed that was used for the bootstrap
  boot_seed <- attr(lav_inspect_boot(object), "seed")
  if (is.null(boot_seed)) {
    lav_msg_stop(gettext("Seed not available in the bootstrap object."))
  }

  # reconstruct the frequency matrix (one column per observation)
  tmp_freq <- lav_bootstrap_indices(
    r = r, nobs = nobs, parallel = lavoptions$parallel[1],
    ncpus = lavoptions$ncpus, cl = lavoptions[["cl"]],
    iseed = boot_seed, return_freq = TRUE, merge_groups = TRUE
  )
  if (length(error_idx) > 0L) {
    tmp_freq <- tmp_freq[-error_idx, , drop = FALSE]
  }

  # remove the first case of each group, then add the intercept column
  first_idx <- sapply(object@Data@case.idx, "[[", 1L)
  cbind(1, tmp_freq[, -first_idx, drop = FALSE])
}
