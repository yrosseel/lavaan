# constructor for the 'lavSampleStats' class
#
# initial version: YR 25/03/2009
# major revision: YR 5/11/2011: separate data.obs and sample statistics
# YR 5/01/2016: add rescov, resvar, ... if conditional.x = TRUE

# YR 18 Jan 2021: use lavoptions

# helper: estimate the h1 (saturated) moments via the EM algorithm for a
# single group; if auxiliary variables are provided, they are included in the
# EM run to improve the moments under the missing-at-random (MAR) assumption,
# after which only the submatrix that corresponds to the model variables is
# kept (the auxiliary variables are dropped). When auxiliary variables are
# used, the saturated logl is recomputed over the model variables (at the
# aux-improved moments), so that it stays consistent with the reported moments.
lav_samp_mi_aux_moments <- function(y = NULL, aux = NULL, wt = NULL,
                                    mp = NULL, yp = NULL, nobs = NULL,
                                    max_iter = 500L, tol = 1e-05,
                                    non_pd_action = "warn",
                                    non_pd_tol = 1e-05,
                                    acceleration = "none") {
  has_aux <- !is.null(aux) && NCOL(aux) > 0L
  if (has_aux) {
    out <- lav_mvn_mi_h1_est_moments(
      y = cbind(y, aux), wt = wt,
      max_iter = max_iter, tol = tol,
      non_pd_action = non_pd_action, non_pd_tol = non_pd_tol,
      acceleration = acceleration
    )
    p_ov <- seq_len(NCOL(y))
    sigma <- out$Sigma[p_ov, p_ov, drop = FALSE]
    mu <- out$Mu[p_ov]
    n_h1 <- nobs
    if (length(mp$empty.idx) > 0L) {
      if (!is.null(wt)) {
        n_h1 <- n_h1 - sum(wt[mp$empty.idx])
      } else {
        n_h1 <- n_h1 - length(mp$empty.idx)
      }
    }
    h1 <- lav_mvn_mi_loglik_samp(
      yp = yp, mu = mu, sigma_1 = sigma,
      log2pi = FALSE, minus_two = TRUE
    ) / n_h1
    # keep the full augmented moments: needed for the two-stage standard
    # errors with auxiliary variables (Savalei & Bentler, 2009)
    list(sigma = sigma, mu = mu, h1 = h1,
         sigma.aug = out$Sigma, mu.aug = out$Mu)
  } else {
    out <- lav_mvn_mi_h1_est_moments(
      y = y, wt = wt, mp = mp, yp = yp,
      max_iter = max_iter, tol = tol,
      non_pd_action = non_pd_action, non_pd_tol = non_pd_tol,
      acceleration = acceleration
    )
    list(sigma = out$Sigma, mu = out$Mu, h1 = out$fx)
  }
}

# helper: weighted sample mean and covariance matrix, allowing for missing
# values (pairwise deletion). Without missing values, this is identical to
# stats::cov.wt(y, wt = wt, method = "ML"). With missing values, the (j,k)
# element is computed from the cases where both y_j and y_k are observed,
# centered at the means of those same cases (like stats::cov(y, use =
# "pairwise.complete.obs")). The weighted 'N' is the sum of the weights of
# the complete pairs (w_sum); if unbiased = TRUE, the (j,k) element is
# multiplied by w_sum[j,k] / (w_sum[j,k] - 1) (the 'N-1' version)
lav_samp_cov_wt_pairwise <- function(y = NULL, wt = NULL, unbiased = FALSE) {
  if (!anyNA(y)) {
    out <- stats::cov.wt(y, wt = wt, method = "ML")
    cov <- out$cov
    center <- out$center
    w_sum <- sum(wt)
    if (unbiased) {
      cov <- cov * (w_sum / (w_sum - 1))
    }
    return(list(cov = cov, center = center, w_sum = w_sum))
  }
  obs <- !is.na(y)
  y0 <- y
  y0[!obs] <- 0
  w_obs <- obs * wt                    # weight if observed, 0 otherwise
  w_sum <- crossprod(w_obs, obs)       # sum of weights of complete pairs
  # [j,k]: weighted sum of y_j over the cases where y_j and y_k are observed
  a_1 <- crossprod(y0 * wt, obs)
  s_1 <- crossprod(y0 * wt, y0)        # weighted cross-products
  m_jk <- a_1 / w_sum                  # pairwise means of y_j
  cov <- s_1 / w_sum - m_jk * t(m_jk)
  cov <- (cov + t(cov)) / 2
  # missing by design (zero coverage): no information
  cov[w_sum == 0] <- NA_real_
  if (unbiased) {
    cov <- cov * (w_sum / (w_sum - 1))
  }
  center <- colSums(y0 * wt) / colSums(w_obs)
  list(cov = unname(cov), center = unname(center), w_sum = unname(w_sum))
}

lav_samp_from_data <- function(lavdata = NULL,        # nolint start
                                      lavoptions = NULL,
                                      wls_v = NULL,
                                      nacov = NULL) {        # nolint end
  # extra info from lavoptions
  stopifnot(!is.null(lavoptions))
  missing <- lavoptions$missing
  rescale <- lavoptions$sample.cov.rescale
  estimator <- lavoptions$estimator
  # mimic <- lavoptions$mimic
  meanstructure <- lavoptions$meanstructure
  correlation <- lavoptions$correlation
  # Delta-augmented ML mode (correlation structure with an ML-family
  # estimator): the analysis runs in the FULL covariance moment space
  # (Sigma = Delta P(theta) Delta with free scales), so at the
  # samplestats level this is an ordinary covariance analysis
  if (isTRUE(lavoptions$.correlation.ml)) {
    correlation <- FALSE
  }
  # partial correlation structure: only these observed variables are scaled
  # to unit variance (empty -> all of them, the usual correlation structure)
  correlation_ov <- lavoptions$.correlation.ov
  if (is.null(correlation_ov)) {
    correlation_ov <- character(0L)
  }
  conditional_x <- lavoptions$conditional.x
  fixed_x <- lavoptions$fixed.x
  group_w_free <- lavoptions$group.w.free
  se <- lavoptions$se
  test <- lavoptions$test
  ridge <- lavoptions$ridge
  zero_add <- lavoptions$zero.add
  zero_keep_margins <- lavoptions$zero.keep.margins
  zero_cell_warn <- lavoptions$zero.cell.warn
  allow_empty_cell <- lavoptions$allow.empty.cell
  dls_a <- lavoptions$estimator.args$dls_a
  dls_gamma_nt <- lavoptions$estimator.args$dls_gamma_nt

  # sample.icov (new in 0.6-9; ensure it exists, for older objects)
  sample_icov <- TRUE
  if (!is.null(lavoptions$sample.icov)) {
    sample_icov <- lavoptions$sample.icov
  }

  # ridge default
  if (ridge) {
    if (is.numeric(lavoptions$ridge.constant)) {
      ridge_eps <- lavoptions$ridge.constant
    } else {
      ridge_eps <- 1e-5
    }
  } else {
    ridge_eps <- 0.0
  }

  # check lavdata
  stopifnot(!is.null(lavdata))

  # the Gamma (NACOV) recipe: the single source of truth for which Gamma
  # this analysis uses, shared with the post-fit lav_object_gamma()
  gamma_recipe <- lav_gamma_recipe(lavoptions = lavoptions, lavdata = lavdata)
  # design vs frequency weighting of the (categorical/continuous) Gamma
  swt_type <- gamma_recipe$swt.type

  # lavdata slots (FIXME: keep lavdata@ names)
  x <- lavdata@X
  mp <- lavdata@Mp
  ngroups <- lavdata@ngroups
  nlevels <- lavdata@nlevels
  nobs <- lavdata@nobs
  ov_names <- lavdata@ov.names
  ov_names_x <- lavdata@ov.names.x
  data_ov <- lavdata@ov
  exo <- lavdata@eXo
  aux <- lavdata@aux
  wt <- lavdata@weights

  # new in 0.6-6
  # if sampling weights have been used, redefine nobs:
  # per group, we define nobs == sum(wt)
  for (g in seq_len(ngroups)) {
    if (!is.null(wt[[g]])) {
      nobs[[g]] <- sum(wt[[g]])
    }
  }

  # sample.cov.robust cannot be used if sampling weights are used
  if (lavoptions$sample.cov.robust) {
    if (!is.null(wt[[1]])) {
      lav_msg_stop(gettext(
        "sample_cov_robust = TRUE does not work (yet)
        if sampling weights are provided."))
    }
  }

  # sample statistics per group

  # joint (y,x)
  cov <- vector("list", length = ngroups)
  var <- vector("list", length = ngroups)
  mean <- vector("list", length = ngroups)
  th <- vector("list", length = ngroups)
  th_idx <- vector("list", length = ngroups)
  th_names <- vector("list", length = ngroups)

  # residual (y | x)
  res_cov <- vector("list", length = ngroups)
  res_var <- vector("list", length = ngroups)
  res_th <- vector("list", length = ngroups)
  res_th_nox <- vector("list", length = ngroups)
  res_slopes <- vector("list", length = ngroups)
  res_int <- vector("list", length = ngroups)

  # fixed.x
  mean_x <- vector("list", length = ngroups)
  cov_x <- vector("list", length = ngroups)

  # binary/ordinal
  bifreq <- vector("list", length = ngroups)

  # extra sample statistics per group
  icov <- vector("list", length = ngroups)
  cov_log_det <- vector("list", length = ngroups)
  res_icov <- vector("list", length = ngroups)
  res_cov_log_det <- vector("list", length = ngroups)
  wls_obs <- vector("list", length = ngroups)
  missing_1 <- vector("list", length = ngroups)
  missing_h1 <- vector("list", length = ngroups)
  missing_flag <- FALSE
  zero_cell_tables <- vector("list", length = ngroups)
  ylp <- vector("list", length = ngroups)

  # group weights
  group_w <- vector("list", length = ngroups)

  # convenience? # FIXME!
  x_idx <- vector("list", length = ngroups)


  wls_vd <- vector("list", length = ngroups)
  if (is.null(wls_v)) {
    wls_v <- vector("list", length = ngroups)
    wls_v_user <- FALSE
  } else {
    if (!is.list(wls_v)) {
      if (ngroups == 1L) {
        wls_v <- list(wls_v)
      } else {
        lav_msg_stop(gettextf(
          "wls_v argument should be a list of length %s", ngroups)
        )
      }
    } else {
      if (length(wls_v) != ngroups) {
        lav_msg_stop(gettextf(
          "wls_v assumes %1$s groups; data contains %2$s groups",
          length(wls_v), ngroups))
      }
    }

    # is wls_v full? check first
    if (is.null(dim(wls_v[[1]]))) {
      # we will assume it is the diagonal only
      wls_vd <- wls_v
      wls_v <- lapply(wls_vd, diag)
    } else {
      # create WLS.VD
      wls_vd <- lapply(wls_v, diag)
    }

    wls_v_user <- TRUE
    # FIXME: check dimension of wls_v!!
  }

  # a user-provided WLS.V is not used by the GLS estimation machinery
  # (since 0.6-10 the objective/gradient are direct functions of the
  # sample moments); ignore it altogether (and warn), rather than using
  # it inconsistently
  if (wls_v_user && estimator == "GLS") {
    lav_msg_warn(gettext(
      "WLS.V is ignored when estimator = \"GLS\"; use estimator = \"WLS\" to
      estimate with a user-provided weight matrix."))
    wls_v <- vector("list", length = ngroups)
    wls_vd <- vector("list", length = ngroups)
    wls_v_user <- FALSE
  }

  nacov_compute <- FALSE # since 0.6-6
  if (is.null(nacov)) {
    nacov <- vector("list", length = ngroups)
    nacov_user <- FALSE
    # default policy (se/test/missing/estimator triggers): see
    # lav_gamma_recipe() in lav_samplestats_gamma_recipe.R
    nacov_compute <- gamma_recipe$compute
  } else if (is.logical(nacov)) {
    if (!nacov) {
      nacov_compute <- FALSE
    } else {
      nacov_compute <- TRUE
    }
    nacov_user <- FALSE
    nacov <- vector("list", length = ngroups)
  } else {
    if (!is.list(nacov)) {
      if (ngroups == 1L) {
        nacov <- list(nacov)
      } else {
        lav_msg_stop(gettextf(
          "nacov= argument should be a list of length ", ngroups))
      }
    } else {
      if (length(nacov) != ngroups) {
        lav_msg_stop(gettextf(
          "nacov= assumes %1$s groups; data contains %2$s groups",
          length(nacov), ngroups))
      }
    }
    nacov_user <- TRUE
    # FIXME: check dimension of nacov!!
  }



  # compute some sample statistics per group
  for (g in 1:ngroups) {
    # switch off computing all sample statistics? (housekeeping only)
    if (!is.null(lavoptions$samplestats) && !lavoptions$samplestats) {
    next
  }
    # check nobs
    if (is.null(wt[[g]])) {
      if (nobs[[g]] < 2L) {
        if (nobs[[g]] == 0L) {
          if (ngroups > 1L) {
            lav_msg_stop(gettextf("data contains no observations in
                                   group %s", g))
          } else {
            lav_msg_stop(gettext("data contains no observations"))
          }
        } else if (!allow_empty_cell) {
          if (ngroups > 1L) {
            lav_msg_stop(gettextf("data contains only a single observation
                                   in group %s", g))
          } else {
            lav_msg_stop(gettext("data contains only a single observation"))
          }
        }
      }
    }

    # exogenous x?
    nexo <- length(ov_names_x[[g]])
    if (nexo) {
      stopifnot(nexo == NCOL(exo[[g]]))

      # two cases: ov.names contains 'x' variables, or not
      if (conditional_x) {
        # ov.names.x are NOT in ov.names
        x_idx[[g]] <- length(ov_names[[g]]) + seq_len(nexo)
      } else {
        if (fixed_x) {
          # ov.names.x are a subset of ov.names
          x_idx[[g]] <- match(ov_names_x[[g]], ov_names[[g]])
          stopifnot(!anyNA(x_idx[[g]]))
        } else {
          x_idx[[g]] <- integer(0L)
        }
      }
    } else {
      x_idx[[g]] <- integer(0L)
      conditional_x <- FALSE
      fixed_x <- FALSE
    }

    # group weight
    group_w[[g]] <- nobs[[g]] / sum(unlist(nobs))

    # check if we have categorical data in this group
    categorical <- FALSE
    ov_types <- data_ov$type[match(ov_names[[g]], data_ov$name)]
    ov_levels <- data_ov$nlev[match(ov_names[[g]], data_ov$name)]
    cat_1 <- list()
    if ("ordered" %in% ov_types) {
      categorical <- TRUE
      if (nlevels > 1L &&
        !lavoptions$estimator %in% c("WLS", "DWLS", "ULS")) {
        lav_msg_warn(gettext("multilevel + categorical not supported yet."))
      }
    }

    if (categorical) {
      # compute CAT

      if (estimator %in% c("ML", "REML", "PML", "FML", "MML", "none", "IV",
                           "ULS")) {
        wls_w <- FALSE
        if (estimator == "ULS" &&
            se %in% c("robust.sem", "robust.sem.nt", "robust.cluster.sem")) {
          wls_w <- TRUE
        } else if (estimator == "IV" &&
                  lavoptions$estimator.args$iv_vcov_stage1 == "gamma") {
          wls_w <- TRUE
        }
      } else {
        wls_w <- TRUE
      }
    # check cat.wls.w option (new in 0.6-18)
    if (!is.null(lavoptions$cat.wls.w) && !lavoptions$cat.wls.w) {
      wls_w <- FALSE # perhaps do.fit = FALSE? (eg sam())
    }
    # two-level categorical: the (single-level, flat) statistics computed
    # here only provide starting values; the real two-level statistics
    # (and their Gamma) come from the stage-wise estimation later
    if (nlevels > 1L) {
      wls_w <- FALSE
    }
      if (lav_verbose()) {
        cat("Estimating sample thresholds and correlations ... ")
      }

      # mixed numeric/ordinal data: the 'bread' of the three-stage Gamma for
      # the numeric variables is based on observed derivatives (correct for
      # non-normal numeric variables); Mplus uses the information identity
      # (crossproducts of scores), which we mimic if requested
      m84_numeric_bread <- "observed"
      if (!is.null(lavoptions$mimic) && lavoptions$mimic == "Mplus") {
        m84_numeric_bread <- "identity"
      }

      # cluster-robust SEs/test for categorical data (issue #254): pass the
      # cluster index so muthen1984() can also return a cluster-robust WLS.W
      if (length(lavdata@cluster) > 0L && nlevels == 1L) {
        cluster_idx_cat <- lavdata@Lp[[g]]$cluster.idx[[2]]
      } else {
        cluster_idx_cat <- NULL
      }

      current_verbose <- lav_verbose()
      if (lav_verbose(lav_debug()))
        on.exit(lav_verbose(current_verbose), TRUE)
      # multilevel: X contains ALL ('tilde') variables (y + x); the flat
      # (single-level) muthen1984 run below -- starting values only --
      # needs the y columns only
      data_1_cat <- x[[g]]
      if (nlevels > 1L && conditional_x) {
        data_1_cat <- x[[g]][, seq_along(ov_names[[g]]), drop = FALSE]
      }
      if (conditional_x) {
        cat_1 <- muthen1984(
          data_1 = data_1_cat,
          wt = wt[[g]],
          sampling_weights_type = swt_type,
          ov_names = ov_names[[g]],
          ov_types = ov_types,
          ov_levels = ov_levels,
          ov_names_x = ov_names_x[[g]],
          exo = exo[[g]],
          group = g, # for error messages only
          wls_w = wls_w,
          zero_add = zero_add,
          zero_keep_margins = zero_keep_margins,
          zero_cell_warn = FALSE,
          zero_cell_tables = TRUE,
          allow_empty_cell = allow_empty_cell,
          cluster_idx = cluster_idx_cat,
          numeric_bread = m84_numeric_bread
        )
      } else {
        cat_1 <- muthen1984(
          data_1 = x[[g]],
          wt = wt[[g]],
          sampling_weights_type = swt_type,
          ov_names = ov_names[[g]],
          ov_types = ov_types,
          ov_levels = ov_levels,
          ov_names_x = NULL,
          exo = NULL,
          group = g, # for error messages only
          wls_w = wls_w,
          zero_add = zero_add,
          zero_keep_margins = zero_keep_margins,
          zero_cell_warn = FALSE,
          zero_cell_tables = TRUE,
          allow_empty_cell = allow_empty_cell,
          cluster_idx = cluster_idx_cat,
          numeric_bread = m84_numeric_bread
        )
      }
      lav_verbose(current_verbose)
      # empty cell tables
      zero_cell_tables[[g]] <- cat_1$zero.cell.tables
      if (lav_verbose()) cat("done\n")
    }

    if (categorical) {
      # convenience
      th_idx[[g]] <- unlist(cat_1$TH.IDX)
      th_names[[g]] <- unlist(cat_1$TH.NAMES)

      if (conditional_x) {
        # residual var/cov
        res_var[[g]] <- unlist(cat_1$VAR)
        res_cov[[g]] <- unname(cat_1$COV)
        if (ridge) {
          diag(res_cov[[g]]) <- diag(res_cov[[g]]) + ridge_eps
          res_var[[g]] <- diag(res_cov[[g]])
        }

        # th also contains the means of numeric variables
        res_th[[g]] <- unlist(cat_1$TH)
        res_th_nox[[g]] <- unlist(cat_1$TH.NOX)

        # for convenience, we store the intercept of numeric
        # variables in res.int
        nvar_1 <- NCOL(res_cov[[g]])
        mean[[g]] <- res_int[[g]] <- numeric(nvar_1)
        num_idx <- which(!seq_len(nvar_1) %in% th_idx[[g]])
        if (length(num_idx) > 0L) {
          num_idx_1 <- which(th_idx[[g]] == 0L)
          mean[[g]][num_idx] <- res_th_nox[[g]][num_idx_1]
          res_int[[g]][num_idx] <- res_th[[g]][num_idx_1]
        }

        # slopes
        res_slopes[[g]] <- cat_1$SLOPES
      } else {
        # var/cov
        var[[g]] <- unlist(cat_1$VAR)
        cov[[g]] <- unname(cat_1$COV)
        if (ridge) {
          diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
          var[[g]] <- diag(cov[[g]])
        }

        # th also contains the means of numeric variables
        th[[g]] <- unlist(cat_1$TH)

        # mean (numeric only)
        nvar_1 <- NCOL(cov[[g]])
        mean[[g]] <- numeric(nvar_1)
        num_idx <- which(!seq_len(nvar_1) %in% th_idx[[g]])
        if (length(num_idx) > 0L) {
          num_idx_1 <- which(th_idx[[g]] == 0L)
          mean[[g]][num_idx] <- th[[g]][num_idx_1]
        }
      }

      # only for catML
      if (estimator == "catML") {
        cov_1 <- cov2cor(lav_mat_sym_force_pd(cov[[g]],
          tol = 1e-04
        ))
        # overwrite
        cov[[g]] <- cov_1
        out <- lav_samp_icov(
          cov_1 = cov_1,
          x_idx = x_idx[[g]],
          ngroups = ngroups, g = g
        )
        icov[[g]] <- out$icov
        cov_log_det[[g]] <- out$cov.log.det

        # the same for res.cov if conditional.x = TRUE
        if (conditional_x) {
          res_cov_1 <-
            cov2cor(lav_mat_sym_force_pd(res_cov[[g]],
              tol = 1e-04
            ))
          # overwrite
          res_cov[[g]] <- res_cov_1
          out <- lav_samp_icov(
            cov_1 = res_cov_1,
            ridge = 1e-05,
            x_idx = x_idx[[g]],
            ngroups = ngroups, g = g
          )
          res_icov[[g]] <- out$icov
          res_cov_log_det[[g]] <- out$cov.log.det
        }
      }
    # categorical

    # continuous -- multilevel
    } else if (nlevels > 1L) {
      # level-based sample statistics
      ylp[[g]] <- lav_samp_cl_patterns(
        y = x[[g]],
        lp = lavdata@Lp[[g]],
        conditional_x = lavoptions$conditional.x
      )


      if (conditional_x) {
        # for starting values only
        # no handling of missing data yet....
        if (missing %in% c(
          "ml", "ml.x",
          "two.stage", "robust.two.stage"
        )) {
          lav_msg_stop(gettextf(
            "missing = %s + conditional_x + two.level not supported yet",
            missing))
        }

        # residual covariances!
        y <- x[[g]] # contains eXo
        cov_1 <- unname(stats::cov(y, use = "pairwise.complete.obs"))
    # if we have missing values (missing by design?), replace them by 0
    cov_1[is.na(cov_1)] <- 0
        mean_1 <- unname(colMeans(y, na.rm = TRUE))
        var[[g]] <- diag(cov_1)
        # rescale cov by (N-1)/N? (only COV!)
        if (rescale) {
          # we 'transform' the sample cov (divided by n-1)
          # to a sample cov divided by 'n'
          cov_1 <- ((nobs[[g]] - 1) / nobs[[g]]) * cov_1
        }
        cov[[g]] <- cov_1
        if (ridge) {
          diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
          var[[g]] <- diag(cov[[g]])
        }
        mean[[g]] <- mean_1

        a_1 <- cov_1[-x_idx[[g]], -x_idx[[g]], drop = FALSE]
        m_b <- cov_1[-x_idx[[g]], x_idx[[g]], drop = FALSE]
        c_1 <- cov_1[x_idx[[g]], x_idx[[g]], drop = FALSE]
        c_inv <- try(solve(c_1), silent = TRUE)
        if (inherits(c_inv, "try-error")) {
          lav_msg_warn(gettext(
            "Exogenous covariance matrix is singular; using generalized inverse."
          ))
          c_inv <- MASS::ginv(c_1)
        }
        res_cov[[g]] <- a_1 - m_b %*% c_inv %*% t(m_b)
        res_var[[g]] <- diag(cov[[g]])

        my <- mean_1[-x_idx[[g]]]
        mx <- mean_1[x_idx[[g]]]
        c3 <- rbind(
          c(1, mx),
          cbind(mx, c_1 + tcrossprod(mx))
        )
        b3 <- cbind(my, m_b + tcrossprod(my, mx))
        coef_1 <- try(unname(solve(c3, t(b3))), silent = TRUE)
        if (inherits(coef_1, "try-error")) {
          lav_msg_warn(gettext(
            "Augmented exogenous matrix is singular; using generalized inverse."
          ))
          coef_1 <- unname(MASS::ginv(c3) %*% t(b3))
        }

        res_int[[g]] <- coef_1[1, ] # intercepts
        res_slopes[[g]] <- t(coef_1[-1, , drop = FALSE]) # slopes
      } else {
        # FIXME: needed?
    cov_1 <- unname(stats::cov(x[[g]], use = "pairwise.complete.obs"))
        # if we have missing values (missing by design?), replace them by 0
        cov_1[is.na(cov_1)] <- 0
        cov[[g]] <- cov_1
        mean[[g]] <- unname(colMeans(x[[g]], na.rm = TRUE))
        var[[g]] <- diag(cov[[g]])

        # missing patterns
        if (missing %in% c("ml", "ml.x")) {
          missing_flag <- TRUE
          missing_1[[g]] <-
            lav_samp_mi_patterns(
              y = x[[g]],
              mp = mp[[g]],
              wt = wt[[g]],
              lp = lavdata@Lp[[g]]
            )
        }
      }
    } # multilevel

    # continuous -- single-level
    else {
      if (conditional_x) {
        # missing values in the exogenous x variables cannot be handled
        # when we condition on x
        if (missing == "ml.x") {
          lav_msg_stop(gettext(
            "missing = \"ml.x\" is not supported when conditional_x = TRUE
            (missing values in the exogenous variables); use missing = \"ml\"
            (listwise deletion of cases with missing x values), or
            conditional_x = FALSE."))
        }

        # residual covariances!
        # (pairwise-complete sample statistics; if missing = \"ml\" or
        #  two.stage, these serve as starting values only, and the
        #  EM-based statistics are computed below)

        y <- cbind(x[[g]], exo[[g]])
        if (!is.null(wt[[g]])) {
          # sampling weights: weighted joint moments (issue #679), with the
          # same normalization as in the unconditional case (see below)
          out <- lav_samp_cov_wt_pairwise(y,
            wt = wt[[g]],
            unbiased = !rescale
          )
          cov_1 <- unname(out$cov)
          # if we have missing values (missing by design?), replace them by 0
          cov_1[is.na(cov_1)] <- 0
          mean_1 <- unname(out$center)
        } else {
          cov_1 <- unname(stats::cov(y, use = "pairwise.complete.obs"))
          # if we have missing values (missing by design?), replace them by 0
          cov_1[is.na(cov_1)] <- 0
          mean_1 <- unname(colMeans(y, na.rm = TRUE))
          # rescale cov by (N-1)/N? (only COV!)
          if (rescale) {
            # we 'transform' the sample cov (divided by n-1)
            # to a sample cov divided by 'n'
            cov_1 <- ((nobs[[g]] - 1) / nobs[[g]]) * cov_1
          }
        }
        cov[[g]] <- cov_1
        var[[g]] <- diag(cov_1)
        if (ridge) {
          diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
          var[[g]] <- diag(cov[[g]])
        }
        mean[[g]] <- mean_1

        a_1 <- cov_1[-x_idx[[g]], -x_idx[[g]], drop = FALSE]
        m_b <- cov_1[-x_idx[[g]], x_idx[[g]], drop = FALSE]
        c_1 <- cov_1[x_idx[[g]], x_idx[[g]], drop = FALSE]
        # FIXME: make robust against singular c_1!!!
        res_cov[[g]] <- a_1 - m_b %*% solve(c_1) %*% t(m_b)
        res_var[[g]] <- diag(cov[[g]])


        my <- mean_1[-x_idx[[g]]]
        mx <- mean_1[x_idx[[g]]]
        c3 <- rbind(
          c(1, mx),
          cbind(mx, c_1 + tcrossprod(mx))
        )
        b3 <- cbind(my, m_b + tcrossprod(my, mx))
        coef_1 <- unname(solve(c3, t(b3)))

        res_int[[g]] <- coef_1[1, ] # intercepts
        res_slopes[[g]] <- t(coef_1[-1, , drop = FALSE]) # slopes

        # missing data: FIML or two-stage
        if (missing %in% c("ml", "two.stage", "robust.two.stage")) {
          if (missing == "ml") {
            missing_flag <- TRUE
          } else {
            # two-stage: the sample statistics ARE the EM estimates
            missing_flag <- FALSE
            if (estimator %in% c("ULS", "GLS", "WLS", "DLS", "DWLS")) {
              lav_msg_stop(gettextf(
                "missing = %1$s + conditional_x is not supported (yet) for
                estimator %2$s; use estimator = \"ML\", or
                conditional_x = FALSE.", dQuote(missing), dQuote(estimator)))
            }
          }

          # extended pattern statistics: the usual per-pattern moments,
          # plus the crossproducts with the (complete) exogenous variables
          missing_1[[g]] <- lav_samp_mi_patterns_res(
            y = x[[g]], exo = exo[[g]], mp = mp[[g]], wt = wt[[g]]
          )

          # estimate the joint (y, x) moments of the unrestricted model
          # via EM; because x is complete, the joint normal likelihood
          # factorizes as f(y|x) * f(x) with variation-independent
          # parameter blocks, and the saturated moments of the conditional
          # model are obtained by partitioning the joint EM moments
          current_warn <- lav_warn()
          if (lav_warn(lavoptions$em.h1.args$warn))
            on.exit(lav_warn(current_warn), TRUE)
          # zero coverage?
          if (any(lav_mat_vech(mp[[g]]$coverage, diagonal = FALSE) == 0)) {
            # no EM estimates (h1 will be NULL)
          } else if (!allow_empty_cell) {
            # optionally augment the EM run with auxiliary variables to
            # improve the h1 moments under MAR (as in the unconditional
            # case; the auxiliary variables are dropped afterwards)
            aux_g <- if (length(aux) >= g) aux[[g]] else NULL
            has_aux <- !is.null(aux_g) && NCOL(aux_g) > 0L
            y2 <- cbind(x[[g]], exo[[g]])
            em_y <- if (has_aux) cbind(y2, aux_g) else y2
            em_out <- lav_mvn_mi_h1_est_moments(
              y = em_y, wt = wt[[g]],
              max_iter = lavoptions$em.h1.args$max_iter,
              tol = lavoptions$em.h1.args$tol,
              non_pd_action = lavoptions$em.h1.args$non_pd_action,
              non_pd_tol = lavoptions$em.h1.args$non_pd_tol,
              acceleration = lavoptions$em.h1.args$acceleration
            )
            p_ov <- seq_len(NCOL(y2))
            sigma_em <- em_out$Sigma[p_ov, p_ov, drop = FALSE]
            mu_em <- em_out$Mu[p_ov]

            # partition the joint moments into the residual moments of
            # the saturated conditional model (same algebra as above)
            a_em <- sigma_em[-x_idx[[g]], -x_idx[[g]], drop = FALSE]
            b_em <- sigma_em[-x_idx[[g]], x_idx[[g]], drop = FALSE]
            c_em <- sigma_em[x_idx[[g]], x_idx[[g]], drop = FALSE]
            res_cov_em <- a_em - b_em %*% solve(c_em) %*% t(b_em)
            my_em <- mu_em[-x_idx[[g]]]
            mx_em <- mu_em[x_idx[[g]]]
            c3_em <- rbind(
              c(1, mx_em),
              cbind(mx_em, c_em + tcrossprod(mx_em))
            )
            b3_em <- cbind(my_em, b_em + tcrossprod(my_em, mx_em))
            coef_em <- unname(solve(c3_em, t(b3_em)))
            res_int_em <- coef_em[1, ]
            res_slopes_em <- t(coef_em[-1, , drop = FALSE])

            # the saturated value of the conditional (-2/N) loglikelihood
            h1_em <- lav_mvreg_mi_loglik_samp(
              yp = missing_1[[g]],
              res_int = res_int_em, res_slopes = res_slopes_em,
              res_cov = res_cov_em,
              log2pi = FALSE, minus_two = TRUE
            ) / nobs[[g]]

            missing_h1[[g]] <- list(
              sigma = sigma_em, mu = mu_em, h1 = h1_em,
              res.cov = res_cov_em, res.int = res_int_em,
              res.slopes = res_slopes_em
            )
            if (has_aux) {
              # keep the full augmented moments (see the unconditional case)
              missing_h1[[g]]$sigma.aug <- em_out$Sigma
              missing_h1[[g]]$mu.aug <- em_out$Mu
            }

            # for two-stage (or FIML with sampling weights), replace the
            # sample statistics by the EM estimates
            if (!missing_flag || !is.null(wt[[g]])) {
              cov[[g]] <- sigma_em
              if (ridge) {
                diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
              }
              var[[g]] <- diag(cov[[g]])
              mean[[g]] <- mu_em
              res_cov[[g]] <- res_cov_em
              res_var[[g]] <- diag(cov[[g]])
              res_int[[g]] <- res_int_em
              res_slopes[[g]] <- res_slopes_em
            }
          }
          lav_warn(current_warn)
        }
      } else if (missing == "two.stage" ||
        missing == "robust.two.stage") {
        missing_flag <- FALSE # !!! just use sample statistics
        missing_1[[g]] <-
          lav_samp_mi_patterns(
            y = x[[g]],
            mp = mp[[g]],
            wt = wt[[g]]
          )
        current_warn <- lav_warn()
        if (lav_warn(lavoptions$em.h1.args$warn))
          on.exit(lav_warn(current_warn), TRUE)
        # optionally augment the EM run with auxiliary variables to improve
        # the moments under MAR (see lav_samp_mi_aux_moments); for two-stage
        # estimation, the sample statistics ARE the EM estimates, so the
        # auxiliary variables affect the model estimates as well
        aux_g <- if (length(aux) >= g) aux[[g]] else NULL
        missing_h1[[g]] <- lav_samp_mi_aux_moments(
          y = x[[g]], aux = aux_g, wt = wt[[g]],
          mp = mp[[g]], yp = missing_1[[g]], nobs = nobs[[g]],
          max_iter = lavoptions$em.h1.args$max_iter,
          tol = lavoptions$em.h1.args$tol,
          non_pd_action = lavoptions$em.h1.args$non_pd_action,
          non_pd_tol = lavoptions$em.h1.args$non_pd_tol,
          acceleration = lavoptions$em.h1.args$acceleration
        )
        lav_warn(current_warn)

        # here, sample statistics == EM estimates
        cov[[g]] <- missing_h1[[g]]$sigma
        if (ridge) {
          diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
        }
        var[[g]] <- diag(cov[[g]])
        mean[[g]] <- missing_h1[[g]]$mu
      } else if (missing %in% c("ml", "ml.x")) {
        missing_flag <- TRUE
        missing_1[[g]] <-
          lav_samp_mi_patterns(
            y = x[[g]],
            mp = mp[[g]],
            wt = wt[[g]]
          )

        if (nlevels == 1L) {
          # estimate moments unrestricted model
          current_warn <- lav_warn()
          if (lav_warn(lavoptions$em.h1.args$warn))
            on.exit(lav_warn(current_warn), TRUE)
          # zero coverage?
          if (any(lav_mat_vech(mp[[g]]$coverage, diagonal = FALSE) == 0)) {
            #out <- lav_mvn_mi_h1_est_moments_chol(
            #         lavdata = lavdata, lavoptions = lavoptions, group = g)
            #missing.h1.[[g]]$sigma <- out$Sigma
            #missing.h1.[[g]]$mu <- out$Mu
            #missing.h1.[[g]]$h1 <- out$fx
          } else if (!allow_empty_cell) {
            # optionally augment the EM run with auxiliary variables to
            # improve the h1 moments under MAR (see lav_samp_mi_aux_moments)
            aux_g <- if (length(aux) >= g) aux[[g]] else NULL
            missing_h1[[g]] <- lav_samp_mi_aux_moments(
              y = x[[g]], aux = aux_g, wt = wt[[g]],
              mp = mp[[g]], yp = missing_1[[g]], nobs = nobs[[g]],
              max_iter = lavoptions$em.h1.args$max_iter,
              tol = lavoptions$em.h1.args$tol,
              non_pd_action = lavoptions$em.h1.args$non_pd_action,
              non_pd_tol = lavoptions$em.h1.args$non_pd_tol,
              acceleration = lavoptions$em.h1.args$acceleration
            )
          }
          lav_warn(current_warn)
        }

        if (!is.null(wt[[g]])) {
          # here, sample statistics == EM estimates
          cov[[g]] <- missing_h1[[g]]$sigma
          if (ridge) {
            diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
          }
          var[[g]] <- diag(cov[[g]])
          mean[[g]] <- missing_h1[[g]]$mu
        } else {
          # NEEDED? why not just EM-based?
          cov_1 <- unname(stats::cov(x[[g]], use = "pairwise.complete.obs"))
          # if we have missing values (missing by design?), replace them by 0
      cov_1[is.na(cov_1)] <- 0
          cov[[g]] <- cov_1
          # rescale cov by (N-1)/N? (only COV!)
          if (rescale) {
            # we 'transform' the sample cov (divided by n-1)
            # to a sample cov divided by 'n'
            cov[[g]] <- ((nobs[[g]] - 1) / nobs[[g]]) * cov[[g]]
          }
          if (ridge) {
            diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
          }
          var[[g]] <- diag(cov[[g]])
          mean[[g]] <- colMeans(x[[g]], na.rm = TRUE)
        }
      } else {
        # LISTWISE (or PAIRWISE)
        if (!is.null(wt[[g]])) {
          # without missing values, this is cov.wt(method = "ML"), which
          # divides by sum(wt) (the 'N' version). If rescale is FALSE (e.g.
          # GLS/ULS/(D)WLS), the unweighted path uses the unbiased 'N-1'
          # version; mirror that here so that supplying sampling weights does
          # not change the covariance normalization (nobs[[g]] == sum(wt[[g]]);
          # see top of this function). With missing values (pairwise), the
          # moments are computed per pair of variables, like in the
          # unweighted path (issue #639)
          out <- lav_samp_cov_wt_pairwise(x[[g]],
            wt = wt[[g]],
            unbiased = !rescale
          )
          cov_1 <- out$cov
          # if we have missing values (missing by design?), replace them by 0
          cov_1[is.na(cov_1)] <- 0
          cov[[g]] <- cov_1
          if (ridge) {
            diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
          }
          var[[g]] <- diag(cov[[g]])
          mean[[g]] <- out$center
        } else if (lavoptions$sample.cov.robust) {
          # fixme: allow prob/max.it to be options
          out <- lav_cov_huber(
            y = x[[g]], prob = 0.95,
            max_it = 200L, tol = 1e-07
          )
          cov[[g]] <- out$Sigma
          var[[g]] <- diag(cov[[g]])
          mean[[g]] <- out$Mu
        } else {
      cov_1 <- unname(stats::cov(x[[g]], use = "pairwise.complete.obs"))
          # if we have missing values (missing by design?), replace them by 0
          cov_1[is.na(cov_1)] <- 0
          cov[[g]] <- cov_1
          # rescale cov by (N-1)/N? (only COV!)
          if (rescale) {
            # we 'transform' the sample cov (divided by n-1)
            # to a sample cov divided by 'n'
            cov[[g]] <- ((nobs[[g]] - 1) / nobs[[g]]) * cov[[g]]
          }
          if (ridge) {
            diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
          }
          var[[g]] <- diag(cov[[g]])
          mean[[g]] <- colMeans(x[[g]], na.rm = TRUE)
        }
      }

      # correlation structure?
      if (correlation) {
        # which variables are scaled to unit variance? (all, or a subset
        # for a 'partial' correlation structure); under conditional.x the
        # joint matrix is [y, x], so use the joint name vector
        cor_names <- if (conditional_x) {
          c(ov_names[[g]], ov_names_x[[g]])
        } else {
          ov_names[[g]]
        }
        if (length(correlation_ov) > 0L) {
          cor_idx <- which(cor_names %in% correlation_ov)
        } else {
          cor_idx <- seq_len(ncol(cov[[g]]))
        }
        cov[[g]] <- lav_cov2cor_partial(cov[[g]], cor_idx)
        var[[g]] <- diag(cov[[g]])
        if (conditional_x) {
          # re-partition the standardized JOINT matrix: the residual
          # moments in the correlation metric (note that the diagonal of
          # res.cov is 1 - R^2, NOT 1; the unit-variance constraint lives
          # on the marginal (joint) metric)
          a_1 <- cov[[g]][-x_idx[[g]], -x_idx[[g]], drop = FALSE]
          m_b <- cov[[g]][-x_idx[[g]], x_idx[[g]], drop = FALSE]
          c_1 <- cov[[g]][x_idx[[g]], x_idx[[g]], drop = FALSE]
          res_slopes[[g]] <- m_b %*% solve(c_1)
          res_cov[[g]] <- a_1 - res_slopes[[g]] %*% t(m_b)
          res_var[[g]] <- diag(cov[[g]])
          res_int[[g]] <- (mean[[g]][-x_idx[[g]]] -
            drop(res_slopes[[g]] %*% mean[[g]][x_idx[[g]]]))
        }
      }

      # icov and cov.log.det (but not if missing)
      if (sample_icov && !missing %in% c("ml", "ml.x")) {
        out <- lav_samp_icov(
          cov_1 = cov[[g]], ridge = 1e-05,
          x_idx = x_idx[[g]],
          ngroups = ngroups, g = g
        )
        icov[[g]] <- out$icov
        cov_log_det[[g]] <- out$cov.log.det

        # the same for res.cov if conditional.x = TRUE
        if (conditional_x) {
          out <- lav_samp_icov(
            cov_1 = res_cov[[g]],
            ridge = 1e-05,
            x_idx = x_idx[[g]],
            ngroups = ngroups, g = g
          )
          res_icov[[g]] <- out$icov
          res_cov_log_det[[g]] <- out$cov.log.det
        }
      }
    } # continuous - single level


    # WLS.obs
    if (nlevels == 1L) {
      if (estimator == "catML") {
        # correlations only (for now)
        tmp_categorical <- FALSE
        tmp_meanstructure <- FALSE
      } else {
        tmp_categorical <- categorical
        tmp_meanstructure <- meanstructure
      }
      wls_obs[[g]] <- lav_samp_wls_obs(
        mean_g = mean[[g]],
        cov_g = cov[[g]], var_g = var[[g]], th_g = th[[g]],
        th_idx_g = th_idx[[g]], res_int_g = res_int[[g]],
        res_cov_g = res_cov[[g]], res_var_g = res_var[[g]],
        res_th_g = res_th[[g]], res_slopes_g = res_slopes[[g]],
        group_w_g = log(nobs[[g]]),
        categorical = tmp_categorical, conditional_x = conditional_x,
        meanstructure = tmp_meanstructure, correlation = correlation,
        num_idx = if (correlation && length(correlation_ov) > 0L) {
          which(!(ov_names[[g]] %in% correlation_ov))
        } else {
          integer(0L)
        },
        slopestructure = conditional_x,
        group_w_free = group_w_free
      )
    }

    # fill in the other slots
    if (!is.null(exo[[g]])) {
      if (!is.null(wt[[g]])) {
        if (!is.null(missing_h1[[g]])) {
          # weighted EM moments (missing = "ml"/"two.stage"): the x-part
          cov_x[[g]] <- missing_h1[[g]]$sigma[x_idx[[g]],
            x_idx[[g]],
            drop = FALSE
          ]
          mean_x[[g]] <- missing_h1[[g]]$mu[x_idx[[g]]]
        } else {
          # listwise, or pairwise (e.g. categorical data; issue #639): no EM
          # moments are available; use the weighted sample moments (the
          # exogenous x variables are complete, as lavData removes cases
          # with missing x values), using the same 'N' vs 'N-1' convention
          # as the unweighted path (see the cov[[g]] listwise branch above)
          out <- lav_samp_cov_wt_pairwise(exo[[g]],
            wt = wt[[g]],
            unbiased = !rescale
          )
          cov_x[[g]] <- out$cov
          mean_x[[g]] <- out$center
        }
      } else {
        cov_x[[g]] <- cov(exo[[g]], use = "pairwise")
        if (rescale) {
          # we 'transform' the sample cov (divided by n-1)
          # to a sample cov divided by 'n'
          cov_x[[g]] <- ((nobs[[g]] - 1) / nobs[[g]]) * cov_x[[g]]
        }
        mean_x[[g]] <- colMeans(exo[[g]])
      }
      # correlation structure: keep cov.x consistent with the standardized
      # joint matrix (exact unit diagonal for the standardized x variables)
      if (correlation && conditional_x && !categorical) {
        cx_idx <- if (length(correlation_ov) > 0L) {
          which(ov_names_x[[g]] %in% correlation_ov)
        } else {
          seq_len(ncol(cov_x[[g]]))
        }
        cov_x[[g]] <- lav_cov2cor_partial(cov_x[[g]], cx_idx)
      }
    }

    # nacov (=GAMMA)
    if (!nacov_user && nlevels == 1L) {
      if (nacov_compute && !categorical &&
          any(missing == c("two.stage", "robust.two.stage")) &&
          estimator %in% c("ULS", "GLS", "WLS", "DLS", "DWLS")) {
        # two-stage missing data: the NACOV of the (saturated) EM moments,
        # in (mean, vech(cov)) order, to be used by the robust.sem sandwich
        # and the satorra.bentler test
        # - two.stage:        I_1^{-1}            (Savalei & Bentler, 2009)
        # - robust.two.stage: I_1^{-1} J_1 I_1^{-1} (Savalei & Falk, 2014)
        mu_g <- missing_h1[[g]]$mu
        sigma_g <- missing_h1[[g]]$sigma
        x_idx_g <- if (fixed_x) x_idx[[g]] else integer(0L)
        if (missing == "robust.two.stage") {
          nacov[[g]] <- lav_mvn_mi_h1_omega_sw(
            y = x[[g]], mp = mp[[g]],
            yp = missing_1[[g]], wt = wt[[g]],
            mu = mu_g, sigma_1 = sigma_g, x_idx = x_idx_g,
            information = "observed"
          )
        } else {
          i1 <- lav_mvnorm_missing_information_observed_samplestats(
            yp = missing_1[[g]],
            mu = mu_g, sigma_1 = sigma_g, x_idx = x_idx_g
          )
          nacov[[g]] <- lav_mat_sym_inverse(i1)
        }
      } else if (estimator %in% c("ML", "GLS") &&
                 !missing_flag && nacov_compute) {
        if (conditional_x) {
          y <- y
        } else {
          y <- x[[g]]
        }
        # wishart likelihood: use the scale of the sample covariance matrix
        y <- lav_samp_wishart_y(y, lavoptions = lavoptions, wt = wt[[g]])

        if (length(lavdata@cluster) > 0L) {
          cluster_idx <- lavdata@Lp[[g]]$cluster.idx[[2]]
        } else {
          cluster_idx <- NULL
        }

        if (correlation) {
          # (partial) correlation ADF Gamma via the delta method (handles
          # fixed.x); cor_idx lists the unit-variance variables (all, unless
          # a subset was requested via correlation = c(...)); under
          # conditional.x, y is the joint (y, x) data and the Gamma lives in
          # the standardized conditional metric (JOINT cor_idx)
          cor_names <- if (conditional_x) {
            c(ov_names[[g]], ov_names_x[[g]])
          } else {
            ov_names[[g]]
          }
          cor_idx_g <- lav_gamma_recipe_cor_idx(gamma_recipe, cor_names)
          nacov[[g]] <- lav_samp_partial_cor_gamma(
            m_y = y, cor_idx = cor_idx_g,
            meanstructure = meanstructure,
            fixed_x = fixed_x, x_idx = x_idx[[g]],
            conditional_x = conditional_x
          )
    } else {
          nacov[[g]] <-
            lav_samp_gamma(
              m_y = y,
              x_idx = x_idx[[g]],
              cluster_idx = cluster_idx,
              fixed_x = fixed_x,
              conditional_x = conditional_x,
              meanstructure = meanstructure,
              slopestructure = conditional_x,
              gamma_n_minus_one = gamma_recipe$n.minus.one,
              unbiased = gamma_recipe$unbiased,
              mplus_wls = FALSE, # never for ML/GLS (see recipe)
              wt = wt[[g]],
              sampling_weights_type = swt_type
            )
        }
      } else if (estimator %in% c("WLS", "DWLS", "ULS", "DLS", "IV", "catML")) {
        # ULS (continuous): the weight matrix is the identity, so Gamma
        # is not needed for estimation; skip the (expensive) ADF/NT Gamma
        # unless a consumer requests it: robust/scaled se or test (via
        # nacov_compute), or the browne.residual.adf test (the only
        # browne variant that reads the stored NACOV; the NT and
        # model-based variants use the fast kernel or recompute at test
        # time). Note lavInspect(fit, "gamma") will then return nothing,
        # just as for estimator ML with standard se/test.
        uls_gamma_skip <- (estimator == "ULS" && !categorical &&
          !nacov_compute &&
          !("browne.residual.adf" %in% lavoptions$test))
        # IV with two-stage missing data: the standard errors use the
        # two-stage covariance matrix of the EM moments (see
        # lav_sem_miiv_vcov()); the complete-data ADF Gamma is not needed
        # (and not available with sampling weights if the data contain
        # missing values)
        iv_two_stage_skip <- (estimator == "IV" && !categorical &&
          any(missing == c("two.stage", "robust.two.stage")))
        if (uls_gamma_skip || iv_two_stage_skip) {
          # no Gamma needed
        } else if (!categorical) {
          # sample size large enough?
          nvar <- ncol(x[[g]])
          # if(conditional.x && nexo > 0L) {
          #    nvar <- nvar - nexo
          # }
          pstar <- nvar * (nvar + 1) / 2
          if (meanstructure) pstar <- pstar + nvar
          if (conditional_x && nexo > 0L) {
            pstar <- pstar + (nvar * nexo)
          }
          # only when the (sample-based) ADF Gamma is computed below;
          # the normal-theory Gamma has no such sample-size requirement
          gamma_nt_flavor <- (!correlation &&
            estimator %in% c("ULS", "DWLS") &&
            "robust.sem.nt" %in% lavoptions$se)
          if (nrow(x[[g]]) < pstar && estimator != "IV" &&
              !gamma_nt_flavor) {
            if (ngroups > 1L) {
              lav_msg_warn(gettextf(
              "number of observations (%s) too small to compute Gamma",
              nrow(x[[g]]), " in group %s", g))
            } else {
              lav_msg_warn(gettextf(
              "number of observations (%s) too small to compute Gamma",
              nrow(x[[g]])))
            }
          }
          if (conditional_x) {
            y <- y
          } else {
            y <- x[[g]]
          }

          if (length(lavdata@cluster) > 0L) {
            cluster_idx <- lavdata@Lp[[g]]$cluster.idx[[2]]
          } else {
            cluster_idx <- NULL
          }
      if (correlation) {
            # (partial) correlation ADF Gamma via the delta method (handles
            # fixed.x and conditional.x; JOINT cor_idx under conditional.x)
            cor_names <- if (conditional_x) {
              c(ov_names[[g]], ov_names_x[[g]])
            } else {
              ov_names[[g]]
            }
            cor_idx_g <- lav_gamma_recipe_cor_idx(gamma_recipe, cor_names)
            nacov[[g]] <- lav_samp_partial_cor_gamma(
              m_y = y, cor_idx = cor_idx_g,
              meanstructure = meanstructure,
              fixed_x = fixed_x, x_idx = x_idx[[g]],
              conditional_x = conditional_x
            )
      } else {
            # the NT flavor may only replace the ADF Gamma for the
            # ULS/DWLS(-continuous) estimators when the robust.sem.nt
            # sandwich needs it (their default se since 0.6-21; for
            # DWLS the diagonal weights then also derive from the NT
            # Gamma, by design): for WLS/DLS the (full) weight matrix is
            # derived from this NACOV, and storing the NT Gamma instead
            # silently turned WLS into GLS (before 0.7-1, when
            # test = "browne.residual.nt" was combined with
            # estimator = "WLS"); note that the browne.residual.nt test
            # itself never reads this slot (it uses the fast kernel, or
            # recomputes via lav_object_gamma -- see lav_test_browne)
            if (estimator %in% c("ULS", "DWLS") &&
                "robust.sem.nt" %in% lavoptions$se && anyNA(y)) {
              # pairwise deletion
              nacov[[g]] <-
                lav_samp_gamma_nt_pairwise(
                  m_y = y,
                  m_cov = cov[[g]],
                  m_mean = mean[[g]],
                  x_idx = x_idx[[g]],
                  fixed_x = fixed_x,
                  conditional_x = conditional_x,
                  meanstructure = meanstructure,
                  slopestructure = conditional_x
                )
            } else if (estimator %in% c("ULS", "DWLS") &&
                       "robust.sem.nt" %in% lavoptions$se) {
              nacov[[g]] <-
                lav_samp_gamma_nt(
                  m_y = y,
                  m_cov = cov[[g]],
                  m_mean = mean[[g]],
                  x_idx = x_idx[[g]],
                  # cluster.idx = cluster.idx, # not available
                  fixed_x = fixed_x,
                  conditional_x = conditional_x,
                  meanstructure = meanstructure,
                  slopestructure = conditional_x
                )
            } else {
              nacov[[g]] <-
                lav_samp_gamma(
                  m_y = y,
                  x_idx = x_idx[[g]],
                  cluster_idx = cluster_idx,
                  fixed_x = fixed_x,
                  conditional_x = conditional_x,
                  meanstructure = meanstructure,
                  slopestructure = conditional_x,
                  gamma_n_minus_one = gamma_recipe$n.minus.one,
                  unbiased = gamma_recipe$unbiased,
                  mplus_wls = gamma_recipe$mplus.wls,
                  wt = wt[[g]],
                  sampling_weights_type = swt_type
                )
            }
          }
        } else { # categorical case
          if (!is.null(cat_1$WLS.W)) {
            # issue #254: use the cluster-robust meat for Gamma/NACOV when
            # available (cluster= set). The WLS weight matrix (wls_v below)
            # still uses the standard cat_1$WLS.W, so point estimates are
            # unchanged relative to the non-clustered fit.
            if (!is.null(cat_1$WLS.W.cluster)) {
              nacov[[g]] <- cat_1$WLS.W.cluster * nobs[[g]]
              # finite-sample correction G/(G-1) on the cluster-aggregated
              # Gamma, where G is the number of clusters (matches Mplus
              # TYPE=COMPLEX + WLSMV/ULSMV).
              nc <- lavdata@Lp[[g]]$nclusters[[2]]
              nacov[[g]] <- nacov[[g]] * (nc / (nc - 1))
            } else {
              nacov[[g]] <- cat_1$WLS.W * nobs[[g]]
              if (gamma_recipe$n.minus.one) {
                nacov[[g]] <- nacov[[g]] * (nobs[[g]] / (nobs[[g]] - 1L))
              }
            }
          }
          if (estimator == "catML") {
            # remove all but the correlation part
            ntotal <- nrow(nacov[[g]])
            pstar <- nrow(cat_1$A22)
            nocor <- ntotal - pstar
            if (length(nocor) > 0L) {
              nacov[[g]] <- nacov[[g]][
                -seq_len(nocor),
                -seq_len(nocor)
              ]
            }
          }
        }
      } else if (estimator == "PML") {
        # no nacov ... for now
      }

      # group.w.free
      if (!is.null(nacov[[g]]) && group_w_free) {
        # unweight!!
        a <- group_w[[g]] * sum(unlist(nobs)) / nobs[[g]]
        # always 1!!!
        nacov[[g]] <- lav_mat_bdiag(matrix(a, 1, 1), nacov[[g]])
      }
    }

    # wls_v
    if (!wls_v_user && nlevels == 1L) {
      if (estimator == "DLS" && dls_gamma_nt == "sample" && dls_a < 1.0) {
        # compute GammaNT here
        if (correlation) {
          cor_names <- if (conditional_x) {
            c(ov_names[[g]], ov_names_x[[g]])
          } else {
            ov_names[[g]]
          }
          cor_idx_g <- lav_gamma_recipe_cor_idx(gamma_recipe, cor_names)
          gamma_nt <- lav_samp_partial_cor_gamma_nt(
            m_cov         = cov[[g]],
            cor_idx       = cor_idx_g,
            meanstructure = meanstructure,
            fixed_x       = fixed_x,
            x_idx         = x_idx[[g]],
            conditional_x = conditional_x,
            m_mean        = mean[[g]]
          )
        } else {
          gamma_nt <- lav_samp_gamma_nt(
            m_cov          = cov[[g]],
            m_mean         = mean[[g]],
            rescale        = FALSE,
            x_idx          = x_idx[[g]],
            fixed_x        = fixed_x,
            conditional_x  = conditional_x,
            meanstructure  = meanstructure,
            slopestructure = conditional_x
          )
        }
      }

      # GLS: since 0.7-1 the estimation machinery no longer needs the
      # (large) WLS.V matrix (the objective uses the trace shortcut, the
      # gradient the omega approach, and the expected information is
      # streamed); when a consumer does need the full matrix (robust
      # SEs/tests, lavInspect), it is built on demand in
      # lav_model_h1_information. Only the variants below still
      # pre-compute it here.
      gls_v_lazy <- (estimator == "GLS" && !correlation &&
        !conditional_x && !group_w_free && missing == "listwise")
      if ((estimator == "GLS" && !gls_v_lazy) ||
        (estimator == "DLS" && dls_gamma_nt == "sample" &&
          dls_a == 1.0)) {
        # Note: we need the 'original' COV/MEAN/ICOV
        #        sample statistics; not the 'residual' version
        wls_v[[g]] <- lav_samp_wls_v_nt_g(
          m_cov         = cov[[g]],
          m_mean        = mean[[g]],
          m_icov        = icov[[g]],
          cor_idx       = lav_gamma_recipe_cor_idx(
            gamma_recipe,
            if (conditional_x) {
              c(ov_names[[g]], ov_names_x[[g]])
            } else {
              ov_names[[g]]
            }
          ),
          correlation   = correlation,
          x_idx         = x_idx[[g]],
          fixed_x       = fixed_x,
          conditional_x = conditional_x,
          meanstructure = meanstructure
        )
        if (lavoptions$gls.v11.mplus && !conditional_x && meanstructure) {
          # bug in Mplus? V11 rescaled by nobs[[g]]/(nobs[[g]]-1)
          nvar <- NCOL(cov[[g]])
          wls_v[[g]][1:nvar, 1:nvar] <-
            wls_v[[g]][1:nvar, 1:nvar,
              drop = FALSE
            ] * (nobs[[g]] / (nobs[[g]] - 1))
        }
      } else if (estimator == "ML") {
        # no wls_v here, since function of model-implied moments
      } else if (estimator %in% c("WLS", "DWLS", "ULS", "DLS", "IV")) {
        if (!categorical) {
          if (estimator == "WLS" || estimator == "DLS") {
            if (!fixed_x) {
              if (estimator != "DLS") {
                # Gamma should be po before we invert; run the check on
                # the diagonally standardized matrix: the eigenvalue
                # signs are invariant under the congruence, while badly
                # scaled variables blow up the raw spectrum (by the
                # fourth power of the sds) until the check trips on
                # numerical noise
                d_g <- sqrt(abs(diag(nacov[[g]])))
                d_g[!is.finite(d_g) | d_g < .Machine$double.eps] <- 1
                ev <- eigen(nacov[[g]] / tcrossprod(d_g),
                  only.values = TRUE
                )$values
                if (is.complex(ev)) {
                  lav_msg_stop(gettext(
                    "Gamma (NACOV) matrix is not positive-definite"))
                }
                if (any(Re(ev) < 0)) {
                  lav_msg_stop(gettext(
                    "Gamma (NACOV) matrix is not positive-definite"))
                }
              }
              if (estimator == "DLS" && dls_gamma_nt == "sample") {
                if (dls_a == 1.0) {
                  # nothing to do, use GLS version
                } else {
                  w_dls <-
                    (1 - dls_a) * nacov[[g]] + dls_a * gamma_nt
                  wls_v[[g]] <-
                    lav_mat_sym_inverse(w_dls)
                }
              } else { # WLS
                wls_v[[g]] <-
                  lav_mat_sym_inverse(nacov[[g]])
              }
            } else {
              # fixed.x: we have zero cols/rows
              # ginv does the trick, but perhaps this is overkill
              # just removing the zero rows/cols, invert, and
              # fill back in the zero rows/cols would do it
              # wls_v[[g]] <- MASS::ginv(nacov[[g]])
              if (estimator == "DLS" && dls_gamma_nt == "sample") {
                w_dls <- (1 - dls_a) * nacov[[g]] + dls_a * gamma_nt
                wls_v[[g]] <-
                  lav_mat_sym_inverse(w_dls)
              } else { # WLS
                wls_v[[g]] <-
                  lav_mat_sym_inverse(nacov[[g]])
              }
            }
          } else if (estimator == "DWLS") {
            dacov <- diag(nacov[[g]])
            if (!all(is.finite(dacov))) {
              lav_msg_stop(gettext(
                "diagonal of Gamma (NACOV) contains non finite values"))
            }
            if (fixed_x) {
              # structural zeroes!
              zero_idx <- which(dacov == 0.0)
              idacov <- 1 / dacov
              idacov[zero_idx] <- 0.0
            } else {
              idacov <- 1 / dacov
            }
            wls_v[[g]] <- diag(idacov,
              nrow = NROW(nacov[[g]]),
              ncol = NCOL(nacov[[g]])
            )
            wls_vd[[g]] <- idacov
          } else if (estimator == "ULS") {
            # wls_v[[g]] <- diag(length(WLS.obs[[g]]))
            wls_vd[[g]] <- rep(1, length(wls_obs[[g]]))
          }
        } else {
          if (estimator == "WLS") {
            c_s <- tryCatch(chol(cat_1$WLS.W * nobs[[g]]),
                           error = function(e) NULL)
            if (is.null(c_s)) {
              lav_msg_stop(gettext("could not invert CAT$WLS.W"))
            }
            wls_v[[g]] <- chol2inv(c_s)
          } else if (estimator == "DWLS") {
            dacov <- diag(cat_1$WLS.W * nobs[[g]])
            # wls_v[[g]] <- diag(1/dacov, nrow=NROW(CAT$WLS.W),
            #                            ncol=NCOL(CAT$WLS.W))
            wls_vd[[g]] <- 1 / dacov
          } else if (estimator == "ULS" || estimator == "IV") {
            # wls_v[[g]] <- diag(length(WLS.obs[[g]]))
            wls_vd[[g]] <- rep(1, length(wls_obs[[g]]))
          }
        }
      } else if (estimator == "PML" || estimator == "FML") {
        # no wls_v here
      }

      # group.w.free (only if categorical)
      # (continuous WLS gets its group-weight row via the bdiag'ed NACOV
      #  before inversion, see above; the GLS weight matrix is built
      #  directly from the sample moments, so add the row here)
      # FIXME: DLS + group.w.free: the (1 - a)*NACOV + a*GammaNT mix is
      #        non-conformable when group.w.free = TRUE
      if (group_w_free && (categorical || estimator == "GLS")) {
        if (!is.null(wls_v[[g]])) {
          # unweight!!
          a <- group_w[[g]] * sum(unlist(nobs)) / nobs[[g]]
          # always 1!!!
          # invert
          a <- 1 / a
          wls_v[[g]] <- lav_mat_bdiag(matrix(a, 1, 1), wls_v[[g]])
        }
        if (!is.null(wls_vd[[g]])) {
          # unweight!!
          a <- group_w[[g]] * sum(unlist(nobs)) / nobs[[g]]
          # always 1!!!
          # invert
          a <- 1 / a
          wls_vd[[g]] <- c(a, wls_vd[[g]])
        }
      }
    }
  } # ngroups

  # remove 'CAT', unless debug -- this is to save memory
  if (!lav_debug()) {
    cat_1 <- list()
  }

  # are the group weights based on n_g or n_g - 1?
  group_w <- lav_samp_group_w_flags(group_w, lavoptions = lavoptions,
                                    ngroups = ngroups)
  # ULS + categorical + mimic = "Mplus": all the groups have the same weight
  if (!wls_v_user) {
    wls_vd <- lav_samp_mplus_uls_w(wls_vd, nobs = nobs,
                                   lavoptions = lavoptions)
  }

  # construct SampleStats object
  lav_sample_stats <- new("lavSampleStats",
    # sample moments
    th = th,
    th.idx = th_idx,
    th.names = th_names,
    mean = mean,
    cov = cov,
    var = var,

    # residual (y | x)
    res.cov = res_cov,
    res.var = res_var,
    res.th = res_th,
    res.th.nox = res_th_nox,
    res.slopes = res_slopes,
    res.int = res_int,
    mean.x = mean_x,
    cov.x = cov_x,
    bifreq = bifreq,
    group.w = group_w,

    # convenience
    nobs = nobs,
    ntotal = sum(unlist(nobs)),
    ngroups = ngroups,
    x.idx = x_idx,

    # extra sample statistics
    icov = icov,
    cov.log.det = cov_log_det,
    res.icov = res_icov,
    res.cov.log.det = res_cov_log_det,
    ridge = ridge_eps,
    WLS.obs = wls_obs,
    WLS.V = wls_v,
    WLS.VD = wls_vd,
    NACOV = nacov,
    NACOV.user = nacov_user,

    # cluster/levels
    YLp = ylp,

    # missingness
    missing.flag = missing_flag,
    missing = missing_1,
    missing.h1 = missing_h1,
    zero.cell.tables = zero_cell_tables
  )

  # just a SINGLE warning if we have empty cells
  if ((!is.null(lavoptions$samplestats) && lavoptions$samplestats) &&
      categorical && zero_cell_warn &&
      any(sapply(zero_cell_tables, nrow) > 0L)) {
    nempty <- sum(sapply(zero_cell_tables, nrow))
    lav_msg_warn(gettextf(
      "%s bivariate tables have empty cells; to see them, use:
      lavInspect(fit, \"zero.cell.tables\")", nempty)
    )
  }

  lav_sample_stats
}

# align a summary statistic that was provided as an attribute of sample.cov
# (res.slopes, cov.x, mean.x) with the model's internal variable order:
# sample.cov itself is name-matched against ov.names in
# lav_samp_from_moments(), but these attributes used to be consumed as-is --
# silently misaligning them whenever the provided order differs from the
# internal one (e.g., sam() with conditional.x = TRUE, where VETA is in
# measurement order, but the structural model is y-variables-first); if
# (dim)names are present, reorder by name; if absent, assume the statistic
# is already in the internal order (pre-0.7-1 behavior)
lav_samp_align_by_names <- function(stat = NULL, row_names = NULL,
                                    col_names = NULL, what = "res.slopes",
                                    g = 1L) {
  if (is.null(stat)) {
    return(NULL)
  }
  # a vector is expected (mean.x); accept a one-row/column matrix
  if (is.null(col_names)) {
    stat <- drop(stat)
    if (length(stat) != length(row_names)) {
      lav_msg_stop(gettextf(
        "%1$s attribute of sample_cov in group %2$s should contain %3$s
        elements.", what, g, length(row_names)))
    }
    if (!is.null(names(stat))) {
      idx <- match(row_names, names(stat))
      if (anyNA(idx)) {
        lav_msg_stop(gettextf(
          "names of the %1$s attribute of sample.cov (group %2$s) do not
          match the model. found: %3$s expected: %4$s", what, g,
          lav_msg_view(names(stat)), lav_msg_view(row_names)))
      }
      stat <- stat[idx]
    }
    return(unclass(unname(stat)))
  }
  # matrix
  if (!is.matrix(stat) || nrow(stat) != length(row_names) ||
      ncol(stat) != length(col_names)) {
    lav_msg_stop(gettextf(
      "%1$s attribute of sample.cov in group %2$s should be a %3$s by %4$s
      matrix.", what, g, length(row_names), length(col_names)))
  }
  if (!is.null(rownames(stat))) {
    row_idx <- match(row_names, rownames(stat))
    if (anyNA(row_idx)) {
      lav_msg_stop(gettextf(
        "rownames of the %1$s attribute of sample.cov (group %2$s) do not
        match the model. found: %3$s expected: %4$s", what, g,
        lav_msg_view(rownames(stat)), lav_msg_view(row_names)))
    }
    stat <- stat[row_idx, , drop = FALSE]
  }
  if (!is.null(colnames(stat))) {
    col_idx <- match(col_names, colnames(stat))
    if (anyNA(col_idx)) {
      lav_msg_stop(gettextf(
        "colnames of the %1$s attribute of sample.cov (group %2$s) do not
        match the model. found: %3$s expected: %4$s", what, g,
        lav_msg_view(colnames(stat)), lav_msg_view(col_names)))
    }
    stat <- stat[, col_idx, drop = FALSE]
  }
  unclass(unname(stat))
}


lav_samp_from_moments <- function(sample_cov = NULL,
                                         sample_mean = NULL,
                                         sample_th = NULL,
                                         sample_nobs = NULL,
                                         ov_names = NULL, # including x
                                         ov_names_x = NULL,
                                         wls_v = NULL,
                                         nacov = NULL,
                                         lavoptions = NULL) {
  # extract options
  estimator <- lavoptions$estimator
  # mimic <- lavoptions$mimic
  meanstructure <- lavoptions$meanstructure
  correlation <- lavoptions$correlation
  # Delta-augmented ML mode: ordinary covariance analysis at this level
  if (isTRUE(lavoptions$.correlation.ml)) {
    correlation <- FALSE
  }
  correlation_ov <- lavoptions$.correlation.ov
  if (is.null(correlation_ov)) {
    correlation_ov <- character(0L)
  }
  group_w_free <- lavoptions$group.w.free
  ridge <- lavoptions$ridge
  rescale <- lavoptions$sample.cov.rescale

  # no multilevel yet
  nlevels <- 1L

  # ridge default
  if (ridge) {
    if (is.numeric(lavoptions$ridge.constant)) {
      ridge_eps <- lavoptions$ridge.constant
    } else {
      ridge_eps <- 1e-5
    }
  } else {
    ridge_eps <- 0.0
  }

  # new in 0.6-3:
  # check if sample.cov has attributes if conditional.x = TRUE
  sample_res_slopes <- attr(sample_cov, "res.slopes")
  sample_cov_x <- attr(sample_cov, "cov.x")
  sample_mean_x <- attr(sample_cov, "mean.x")
  if (!is.null(sample_res_slopes)) {
    conditional_x <- TRUE
    # strip attributes
    attr(sample_cov, "res.slopes") <- NULL
    attr(sample_cov, "cov.x") <- NULL
    attr(sample_cov, "mean.x") <- NULL
    # make list
    if (!is.list(sample_res_slopes)) {
      sample_res_slopes <- list(sample_res_slopes)
    }
    if (!is.list(sample_cov_x)) {
      sample_cov_x <- list(sample_cov_x)
    }
    if (!is.list(sample_mean_x)) {
      sample_mean_x <- list(sample_mean_x)
    }
  } else if (!is.null(sample_cov_x)) {
    conditional_x <- FALSE
    fixed_x <- TRUE

    # strip attributes
    attr(sample_cov, "cov.x") <- NULL
    attr(sample_cov, "mean.x") <- NULL
    # make list
    if (!is.list(sample_cov_x)) {
      sample_cov_x <- list(sample_cov_x)
    }
    if (!is.list(sample_mean_x)) {
      sample_mean_x <- list(sample_mean_x)
    }
  } else if (is.null(sample_cov_x) && length(unlist(ov_names_x)) > 0L) {
    # fixed.x = TRUE, but only joint sample.cov is provided
    conditional_x <- FALSE
    fixed_x <- TRUE

    # create sample.cov.x and sample.mean.x later...
  } else {
    conditional_x <- FALSE
    fixed_x <- FALSE
  }

  # new in 0.7-2: conditional.x = TRUE with a plain (joint) sample.cov and
  # no precomputed residual statistics: partition the joint moments into
  # the residual (y | x) statistics below, exactly as lav_samp_from_data()
  # does for full data
  conditional_x_joint <- FALSE
  if (!conditional_x && isTRUE(lavoptions$conditional.x) &&
      length(unlist(ov_names_x)) > 0L) {
    conditional_x <- TRUE
    conditional_x_joint <- TRUE
    fixed_x <- TRUE
  }

  # matrix -> list
  if (!is.list(sample_cov)) {
    sample_cov <- list(sample_cov)
  }

  # number of groups
  ngroups <- length(sample_cov)

  # ov.names
  if (!is.list(ov_names)) {
    ov_names <- rep(list(ov_names), ngroups)
  }
  if (!is.list(ov_names_x)) {
    ov_names_x <- rep(list(ov_names_x), ngroups)
  }

  if (!is.null(sample_mean)) {
    meanstructure <- TRUE
    if (!is.list(sample_mean)) {
      # check if sample.mean is string (between single quotes)
      if (is.character(sample_mean)) {
        sample_mean <- lav_char2num(sample_mean)
      }
      sample_mean <- list(unname(sample_mean))
    } else {
      sample_mean <- lapply(lapply(sample_mean, unname), unclass)
    }
  }

  if (!is.null(sample_th)) {
    th_idx <- attr(sample_th, "th.idx")
    attr(sample_th, "th.idx") <- NULL
    if (is.null(th_idx)) {
      lav_msg_stop(gettext("sample_th should have a th.idx attribute"))
    } else {
      if (is.list(th_idx)) {
        th_names <- lapply(th_idx, names)
        th_idx <- lapply(lapply(th_idx, unname), unclass)
      } else {
        th_names <- list(names(th_idx))
        th_idx <- list(unclass(unname(th_idx)))
      }
    }
    if (is.list(sample_th)) {
      # strip names and lavaan.vector class
      sample_th <- lapply(lapply(sample_th, unname), unclass)
    } else {
      # strip names and lavaan.vector class, make list
      sample_th <- list(unclass(unname(sample_th)))
    }
  } else {
    th_idx <- vector("list", length = ngroups)
    th_names <- vector("list", length = ngroups)
  }

  # sample statistics per group
  cov <- vector("list", length = ngroups)
  var <- vector("list", length = ngroups)
  mean <- vector("list", length = ngroups)
  th <- vector("list", length = ngroups)
  # th.idx      <- vector("list", length = ngroups)
  # th.names    <- vector("list", length = ngroups)

  # residual (y | x)
  res_cov <- vector("list", length = ngroups)
  res_var <- vector("list", length = ngroups)
  res_slopes <- vector("list", length = ngroups)
  res_int <- vector("list", length = ngroups)
  res_th <- vector("list", length = ngroups)
  res_th_nox <- vector("list", length = ngroups)

  # fixed.x / conditional.x
  mean_x <- vector("list", length = ngroups)
  cov_x <- vector("list", length = ngroups)

  bifreq <- vector("list", length = ngroups)

  # extra sample statistics per group
  icov <- vector("list", length = ngroups)
  cov_log_det <- vector("list", length = ngroups)
  res_icov <- vector("list", length = ngroups)
  res_cov_log_det <- vector("list", length = ngroups)
  wls_obs <- vector("list", length = ngroups)
  missing_1 <- vector("list", length = ngroups)
  missing_h1 <- vector("list", length = ngroups)
  missing_flag <- FALSE
  zero_cell_tables <- vector("list", length = ngroups)
  ylp <- vector("list", length = ngroups)

  # group weights
  group_w <- vector("list", length = ngroups)
  x_idx <- vector("list", length = ngroups)

  categorical <- FALSE
  if (!is.null(sample_th)) {
    categorical <- TRUE
  }

  wls_vd <- vector("list", length = ngroups)
  if (is.null(wls_v)) {
    wls_v <- vector("list", length = ngroups)
    wls_v_user <- FALSE
  } else {
    if (!is.list(wls_v)) {
      if (ngroups == 1L) {
        wls_v <- list(unclass(wls_v))
      } else {
        lav_msg_stop(gettextf("wls_v argument should be a list of length %s",
          ngroups)
        )
      }
    } else {
      if (length(wls_v) != ngroups) {
        lav_msg_stop(gettextf(
          "wls_v assumes %1$s groups; data contains %2$s groups",
          length(wls_v), ngroups))
      }
      wls_v <- lapply(wls_v, unclass)
    }

    # is wls_v full? check first
    if (is.null(dim(wls_v[[1]]))) {
      # we will assume it is the diagonal only
      wls_vd <- wls_v
      wls_v <- lapply(wls_vd, diag)
    } else {
      # create WLS.VD
      wls_vd <- lapply(wls_v, diag)
      # we could remove wls_v to save space...
    }

    wls_v_user <- TRUE
    # FIXME: check dimension of wls_v!!
  }

  # a user-provided WLS.V is not used by the GLS estimation machinery
  # (since 0.6-10 the objective/gradient are direct functions of the
  # sample moments); ignore it altogether (and warn), rather than using
  # it inconsistently
  if (wls_v_user && estimator == "GLS") {
    lav_msg_warn(gettext(
      "WLS.V is ignored when estimator = \"GLS\"; use estimator = \"WLS\" to
      estimate with a user-provided weight matrix."))
    wls_v <- vector("list", length = ngroups)
    wls_vd <- vector("list", length = ngroups)
    wls_v_user <- FALSE
  }

  if (is.null(nacov)) {
    nacov <- vector("list", length = ngroups)
    nacov_user <- FALSE
  } else {
    if (!is.list(nacov)) {
      if (ngroups == 1L) {
        nacov <- list(unclass(nacov))
      } else {
        lav_msg_stop(gettextf(
          "NACOV argument should be a list of length %s", ngroups))
      }
    } else {
      if (length(nacov) != ngroups) {
        lav_msg_stop(gettextf(
          "NACOV assumes %1$s groups; data contains %2$s groups",
          length(nacov), ngroups))
      }
      nacov <- lapply(nacov, unclass)
    }
    nacov_user <- TRUE
    # FIXME: check dimension of NACOV!!
  }

  nobs <- as.list(as.integer(sample_nobs))


  for (g in 1:ngroups) {
    # exogenous x?
    nexo <- length(ov_names_x[[g]])
    if (nexo) {
      # two cases: ov.names contains 'x' variables, or not
      if (conditional_x) {
        # ov.names.x are NOT in ov.names
        x_idx[[g]] <- which(ov_names[[g]] %in% ov_names_x[[g]])
      } else {
        if (fixed_x) {
          # ov.names.x are a subset of ov.names
          x_idx[[g]] <- match(ov_names_x[[g]], ov_names[[g]])
          stopifnot(!anyNA(x_idx[[g]]))
        } else {
          x_idx[[g]] <- integer(0L)
        }
      }
    } else {
      x_idx[[g]] <- integer(0L)
      conditional_x <- FALSE
      fixed_x <- FALSE
    }


    # group weight
    group_w[[g]] <- nobs[[g]] / sum(unlist(nobs))

    tmp_cov <- sample_cov[[g]]

    # is the matrix symmetric? (allow for tiny numerical noise); if not,
    # warn -- this is often a typo in a hand-entered matrix -- and use the
    # lower triangle. A lower-triangular input (upper triangle all zero or
    # NA) is taken to be intentional.
    if (is.matrix(tmp_cov) && nrow(tmp_cov) == ncol(tmp_cov) &&
        is.numeric(tmp_cov) && nrow(tmp_cov) > 1L &&
        !all(tmp_cov[upper.tri(tmp_cov)] %in% c(0, NA))) {
      asym <- abs(tmp_cov - t(tmp_cov))
      asym_tol <- sqrt(.Machine$double.eps) *
        max(1, max(abs(diag(tmp_cov)), na.rm = TRUE))
      if (any(asym > asym_tol, na.rm = TRUE)) {
        rc <- which(asym == max(asym, na.rm = TRUE) & lower.tri(asym),
                    arr.ind = TRUE)[1L, ]
        cov_rc_names <- if (!is.null(rownames(tmp_cov))) {
          rownames(tmp_cov)
        } else if (!is.null(colnames(tmp_cov))) {
          colnames(tmp_cov)
        } else {
          as.character(seq_len(nrow(tmp_cov)))
        }
        n_asym <- sum(asym > asym_tol & lower.tri(asym), na.rm = TRUE)
        lav_msg_warn(gettextf(
          "sample.cov (group %1$s) is not symmetric: %2$s pair(s) of
          elements differ; only the lower triangle is used. Largest
          difference: [%3$s, %4$s] = %5$s versus [%4$s, %3$s] = %6$s.",
          g, n_asym, cov_rc_names[rc[1L]], cov_rc_names[rc[2L]],
          format(tmp_cov[rc[1L], rc[2L]], digits = 4L),
          format(tmp_cov[rc[2L], rc[1L]], digits = 4L)))
      }
    }

    # make sure that the matrix is fully symmetric
    t_1 <- t(tmp_cov)
    tmp_cov[upper.tri(tmp_cov)] <- t_1[upper.tri(t_1)]

    # check dimnames
    if (!is.null(rownames(tmp_cov))) {
      cov_names <- rownames(tmp_cov)
    } else if (!is.null(colnames(tmp_cov))) {
      cov_names <- colnames(tmp_cov)
    } else {
      lav_msg_stop(gettext(
        "please provide row/col names for the covariance matrix!"))
    }

    # extract only the part we need (using ov.names)
    joint_names_g <- NULL
    if (conditional_x && conditional_x_joint) {
      # joint sample.cov: reorder as [y, x] (x last, in ov.names.x order),
      # matching the joint layout of lav_samp_from_data() under
      # conditional.x
      joint_names_g <- c(
        ov_names[[g]][-x_idx[[g]]],
        ov_names_x[[g]]
      )
      idx <- match(joint_names_g, cov_names)
      x_idx[[g]] <- length(ov_names[[g]]) - nexo + seq_len(nexo)
    } else if (conditional_x) {
      idx <- match(ov_names[[g]][-x_idx[[g]]], cov_names)
    } else {
      idx <- match(ov_names[[g]], cov_names)
    }
    if (any(is.na(idx))) {
      cat("found: ", cov_names, "\n")
      cat("expected: ", ov_names[[g]], "\n")
      lav_msg_stop(gettextf(
        "rownames of covariance matrix do not match the model!
        found: %1$s expected: %2$s", lav_msg_view(cov_names),
        lav_msg_view(ov_names[[g]])))
    } else {
      tmp_cov <- tmp_cov[idx, idx, drop = FALSE]
    }

    # strip dimnames
    dimnames(tmp_cov) <- NULL

    if (is.null(sample_mean)) {
      # assume zero mean vector
      tmp_mean <- numeric(ncol(tmp_cov))
    } else {
      # extract only the part we need
      tmp_mean <- unclass(sample_mean[[g]][idx])
    }



    if (categorical) {
      # categorical + conditional.x = TRUE
      if (conditional_x) {
        th_g <- numeric(length(th_idx[[g]]))
        ord_idx <- which(th_idx[[g]] > 0)
        num_idx <- which(th_idx[[g]] == 0)
        if (length(ord_idx) > 0L) {
          th_g[ord_idx] <- sample_th[[g]][ord_idx]
        }
        if (length(num_idx) > 0L) {
          ord_var_idx <- unique(th_idx[[g]][th_idx[[g]] > 0])
          # the numeric-variable slots of the combined threshold/mean
          # vector hold the (positive) mean; lav_samp_wls_obs() negates
          # them when it assembles the WLS vector (do NOT negate here too)
          th_g[num_idx] <- sample_mean[[g]][-ord_var_idx]
        }
        res_th[[g]] <- th_g
        res_th_nox[[g]] <- sample_th[[g]]

        res_cov[[g]] <- tmp_cov
        if (ridge) {
          diag(res_cov[[g]]) <- diag(res_cov[[g]]) + ridge_eps
        }
        res_var[[g]] <- diag(tmp_cov)
        res_int[[g]] <- tmp_mean

        res_slopes[[g]] <- lav_samp_align_by_names(sample_res_slopes[[g]],
          row_names = ov_names[[g]][-x_idx[[g]]],
          col_names = ov_names_x[[g]], what = "res.slopes", g = g)
        cov_x[[g]] <- lav_samp_align_by_names(sample_cov_x[[g]],
          row_names = ov_names_x[[g]], col_names = ov_names_x[[g]],
          what = "cov.x", g = g)
        mean_x[[g]] <- lav_samp_align_by_names(sample_mean_x[[g]],
          row_names = ov_names_x[[g]], what = "mean.x", g = g)

        # th.idx and th.names are already ok

        # categorical + conditional.x = FALSE
      } else {
        th_g <- numeric(length(th_idx[[g]]))
        ord_idx <- which(th_idx[[g]] > 0)
        num_idx <- which(th_idx[[g]] == 0)
        if (length(ord_idx) > 0L) {
          th_g[ord_idx] <- sample_th[[g]][ord_idx]
        }
        if (length(num_idx) > 0L) {
          ord_var_idx <- unique(th_idx[[g]][th_idx[[g]] > 0])
          # the numeric-variable slots of the combined threshold/mean
          # vector hold the (positive) mean; lav_samp_wls_obs() negates
          # them when it assembles the WLS vector (do NOT negate here too)
          th_g[num_idx] <- sample_mean[[g]][-ord_var_idx]
        }
        th[[g]] <- th_g

        cov[[g]] <- tmp_cov
        if (ridge) {
          diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
        }
        var[[g]] <- diag(tmp_cov)
        mean[[g]] <- tmp_mean

        # fixed.x? (needed?)
        if (fixed_x) {
          cov_x[[g]] <- lav_samp_align_by_names(sample_cov_x[[g]],
            row_names = ov_names_x[[g]], col_names = ov_names_x[[g]],
            what = "cov.x", g = g)
          mean_x[[g]] <- lav_samp_align_by_names(sample_mean_x[[g]],
            row_names = ov_names_x[[g]], what = "mean.x", g = g)
        }

        # th, th.idx and th.names are already ok
      }

      # multilevel
    } else if (nlevels > 1L) {
      lav_msg_stop(gettext("multilevel + sample stats not ready yet"))


      # single level
    } else {
      # single-level + continuous + conditional.x = TRUE with a JOINT
      # sample.cov: partition into the residual (y | x) statistics, as
      # lav_samp_from_data() does for full data (tmp_cov is already in
      # [y, x] order, with x_idx pointing at the trailing x block)
      if (conditional_x && conditional_x_joint) {
        cov[[g]] <- tmp_cov
        mean[[g]] <- tmp_mean

        # rescale cov by (N-1)/N?
        if (rescale) {
          cov[[g]] <- ((nobs[[g]] - 1) / nobs[[g]]) * cov[[g]]
        }

        # Delta-augmented ML mode: standardize (and center) only the x
        # block of the joint matrix -- the moment-level analogue of the
        # data-level standardization of the exogenous x (AFTER the
        # (n-1)/n rescale: the x then have an exact unit variance in the
        # metric of the sample statistics, as with raw data, so raw-data
        # and moment input match exactly); y stays in its original
        # metric (the free ~*~ scales absorb the sds). For a partial
        # structure only the LISTED x are standardized.
        if (isTRUE(lavoptions$.correlation.ml)) {
          x_std_idx <- x_idx[[g]]
          if (length(correlation_ov) > 0L) {
            x_std_idx <- x_std_idx[joint_names_g[x_std_idx] %in%
                                   correlation_ov]
          }
          if (length(x_std_idx) > 0L) {
            s_x <- sqrt(diag(cov[[g]])[x_std_idx])
            cov[[g]][x_std_idx, ] <- cov[[g]][x_std_idx, ] / s_x
            cov[[g]][, x_std_idx] <-
              t(t(cov[[g]][, x_std_idx, drop = FALSE]) / s_x)
            mean[[g]][x_std_idx] <- 0
          }
        }
        if (ridge) {
          diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
        }
        var[[g]] <- diag(cov[[g]])

        # correlation structure: standardize the JOINT matrix first (the
        # residual moments then live in the correlation metric; note that
        # the diagonal of res.cov is 1 - R^2, NOT 1); for a partial
        # correlation structure only the listed variables are standardized
        if (correlation) {
          if (length(correlation_ov) > 0L) {
            cor_idx <- which(joint_names_g %in% correlation_ov)
          } else {
            cor_idx <- seq_len(ncol(cov[[g]]))
          }
          cov[[g]] <- lav_cov2cor_partial(cov[[g]], cor_idx)
          var[[g]] <- diag(cov[[g]])
        }

        # partition
        a_1 <- cov[[g]][-x_idx[[g]], -x_idx[[g]], drop = FALSE]
        m_b <- cov[[g]][-x_idx[[g]], x_idx[[g]], drop = FALSE]
        c_1 <- cov[[g]][x_idx[[g]], x_idx[[g]], drop = FALSE]
        res_slopes[[g]] <- m_b %*% solve(c_1)
        res_cov[[g]] <- a_1 - res_slopes[[g]] %*% t(m_b)
        res_var[[g]] <- diag(cov[[g]])
        res_int[[g]] <- (mean[[g]][-x_idx[[g]]] -
          drop(res_slopes[[g]] %*% mean[[g]][x_idx[[g]]]))
        cov_x[[g]] <- c_1
        mean_x[[g]] <- mean[[g]][x_idx[[g]]]

        # icov and cov.log.det (joint and residual)
        out <- lav_samp_icov(
          cov_1 = cov[[g]],
          ridge = 1e-05,
          x_idx = x_idx[[g]],
          ngroups = ngroups, g = g
        )
        icov[[g]] <- out$icov
        cov_log_det[[g]] <- out$cov.log.det

        out <- lav_samp_icov(
          cov_1 = res_cov[[g]],
          ridge = 1e-05,
          x_idx = x_idx[[g]],
          ngroups = ngroups, g = g
        )
        res_icov[[g]] <- out$icov
        res_cov_log_det[[g]] <- out$cov.log.det

        # single-level + continuous + conditional.x = TRUE with
        # precomputed residual statistics (res.slopes/cov.x attributes)
      } else if (conditional_x) {
        res_cov[[g]] <- tmp_cov
        if (ridge) {
          diag(res_cov[[g]]) <- diag(res_cov[[g]]) + ridge_eps
        }
        res_var[[g]] <- diag(tmp_cov)
        res_int[[g]] <- tmp_mean
        res_slopes[[g]] <- lav_samp_align_by_names(sample_res_slopes[[g]],
          row_names = ov_names[[g]][-x_idx[[g]]],
          col_names = ov_names_x[[g]], what = "res.slopes", g = g)
        cov_x[[g]] <- lav_samp_align_by_names(sample_cov_x[[g]],
          row_names = ov_names_x[[g]], col_names = ov_names_x[[g]],
          what = "cov.x", g = g)
        mean_x[[g]] <- lav_samp_align_by_names(sample_mean_x[[g]],
          row_names = ov_names_x[[g]], what = "mean.x", g = g)

        # no rescale!

        # icov and cov.log.det
        # if(lavoptions$sample.icov) {
        out <- lav_samp_icov(
          cov_1 = res_cov[[g]],
          ridge = 1e-05,
          x_idx = x_idx[[g]],
          ngroups = ngroups, g = g
        )
        res_icov[[g]] <- out$icov
        res_cov_log_det[[g]] <- out$cov.log.det
        # }

        # continuous + conditional.x = FALSE
      } else {
        cov[[g]] <- tmp_cov
        mean[[g]] <- tmp_mean

        # rescale cov by (N-1)/N?
        if (rescale) {
          # we 'transform' the sample cov (divided by n-1)
          # to a sample cov divided by 'n'
          cov[[g]] <- ((nobs[[g]] - 1) / nobs[[g]]) * cov[[g]]
        }
        if (ridge) {
          diag(cov[[g]]) <- diag(cov[[g]]) + ridge_eps
        }
        var[[g]] <- diag(cov[[g]])

        # correlation structure? standardize BEFORE icov, cov.log.det and
        # cov.x are derived from cov (as in lav_samp_from_data); which
        # variables are scaled to unit variance? (all, or a subset for a
        # 'partial' correlation structure)
        if (correlation) {
          if (length(correlation_ov) > 0L) {
            cor_idx <- which(ov_names[[g]] %in% correlation_ov)
          } else {
            cor_idx <- seq_len(ncol(cov[[g]]))
          }
          cov[[g]] <- lav_cov2cor_partial(cov[[g]], cor_idx)
          var[[g]] <- diag(cov[[g]])
        }

        # icov and cov.log.det
        # if(lavoptions$sample.icov) {
        out <- lav_samp_icov(
          cov_1 = cov[[g]],
          ridge = 1e-05,
          x_idx = x_idx[[g]],
          ngroups = ngroups,
          g = g
        )
        icov[[g]] <- out$icov
        cov_log_det[[g]] <- out$cov.log.det
        # }

        # fixed.x?
        if (fixed_x) {
          if (is.null(sample_cov_x)) {
            cov_x[[g]] <- cov[[g]][x_idx[[g]], x_idx[[g]],
              drop = FALSE
            ]
          } else {
            cov_x[[g]] <- lav_samp_align_by_names(sample_cov_x[[g]],
              row_names = ov_names_x[[g]], col_names = ov_names_x[[g]],
              what = "cov.x", g = g)
          }
          if (is.null(sample_mean_x)) {
            mean_x[[g]] <- mean[[g]][x_idx[[g]]]
          } else {
            mean_x[[g]] <- lav_samp_align_by_names(sample_mean_x[[g]],
              row_names = ov_names_x[[g]], what = "mean.x", g = g)
          }
        }
      }

      # correlation structure? (standardized above, before icov/cov.x are
      # derived: the joint matrix before partitioning under conditional.x,
      # cov itself otherwise)
      if (correlation && conditional_x && !conditional_x_joint) {
        # precomputed residual statistics: we cannot recover the joint
        # correlation metric from the residual moments alone
        lav_msg_stop(gettext(
          "correlation = TRUE with conditional_x = TRUE requires the joint
          sample.cov (a correlation matrix including the exogenous
          x-variables), not precomputed residual statistics."))
      }
    }

    # WLS.obs
    wls_obs[[g]] <- lav_samp_wls_obs(
      mean_g = mean[[g]],
      cov_g = cov[[g]], var_g = var[[g]], th_g = th[[g]],
      th_idx_g = th_idx[[g]], res_int_g = res_int[[g]],
      res_cov_g = res_cov[[g]], res_var_g = res_var[[g]],
      res_th_g = res_th[[g]], res_slopes_g = res_slopes[[g]],
      group_w_g = log(nobs[[g]]),
      categorical = categorical, conditional_x = conditional_x,
      meanstructure = meanstructure, correlation = correlation,
      num_idx = if (correlation && length(correlation_ov) > 0L) {
        if (conditional_x) {
          # y (res.cov) block indices
          y_names_g <- ov_names[[g]][!ov_names[[g]] %in% ov_names_x[[g]]]
          which(!(y_names_g %in% correlation_ov))
        } else {
          which(!(ov_names[[g]] %in% correlation_ov))
        }
      } else {
        integer(0L)
      },
      slopestructure = conditional_x,
      group_w_free = group_w_free
    )

    # wls_v
    if (!wls_v_user) {
      # GLS: build WLS.V lazily (see lav_samp_from_data); note that this
      # moments-based branch never applied the gls.v11.mplus rescale, and
      # the on-demand build in lav_model_h1_information preserves that
      # (it checks lavdata@data.type)
      gls_v_lazy <- (estimator == "GLS" && !correlation &&
        !conditional_x && !group_w_free)
      if (estimator == "GLS" && !gls_v_lazy) {
        # FIXME: in <0.5-21, we had
        # V11 <- icov[[g]]
        #    if(mimic == "Mplus") { # is this a bug in Mplus?
        #        V11 <- V11 * nobs[[g]]/(nobs[[g]]-1)
        #    }
        cor_names <- if (conditional_x && !is.null(joint_names_g)) {
          # joint [y, x] metric
          joint_names_g
        } else {
          ov_names[[g]]
        }
        # the normal-theory weight matrix needs the joint (y, x) moments
        if (conditional_x && is.null(cov[[g]])) {
          lav_msg_stop(gettext("estimator GLS is not available if
            conditional_x = TRUE and only the residual (y | x) sample
            statistics are provided; provide the joint sample statistics,
            or use another estimator."))
        }
        wls_v[[g]] <- lav_samp_wls_v_nt_g(
          m_cov         = cov[[g]],
          m_mean        = mean[[g]],
          m_icov        = icov[[g]],
          cor_idx       = if (length(correlation_ov) > 0L) {
            which(cor_names %in% correlation_ov)
          } else {
            seq_along(cor_names)
          },
          correlation   = correlation,
          x_idx         = x_idx[[g]],
          fixed_x       = fixed_x,
          conditional_x = conditional_x,
          meanstructure = meanstructure
        )
      } else if (estimator == "ULS") {
        # only the diagonal is stored (as in lav_samp_from_data); no
        # consumer needs the (pstar x pstar) identity matrix
        wls_vd[[g]] <- rep(1, length(wls_obs[[g]]))
      } else if (estimator == "WLS" || estimator == "DWLS") {
        if (is.null(wls_v[[g]])) {
          lav_msg_stop(gettext(
            "the (D)WLS estimator is only available with full data
            or with a user-provided wls_v"))
        }
      }

      # group.w.free
      if (!is.null(wls_v[[g]]) && group_w_free) {
        # FIXME!!!
        wls_v[[g]] <- lav_mat_bdiag(matrix(1, 1, 1), wls_v[[g]])
      }
    }

    # NACOV: nothing can be computed from moments alone, except the
    # normal-theory Gamma; compute it when the robust.sem.nt sandwich
    # asks for it (the default se for continuous ULS) -- before 0.7-1,
    # this failed with a cryptic error. (The browne.residual.nt test
    # does not read this slot: it uses the fast kernel, or recomputes
    # at test time.)
    # correlation structure: the normal-theory Gamma of the sample
    # correlations (delta method)
    if (!nacov_user && is.null(nacov[[g]]) &&
      !categorical &&
      estimator %in% c("WLS", "DWLS", "ULS", "DLS") &&
      "robust.sem.nt" %in% lavoptions$se) {
      if (correlation) {
        cor_names <- if (conditional_x && !is.null(joint_names_g)) {
          # joint [y, x] metric
          joint_names_g
        } else {
          ov_names[[g]]
        }
        if (conditional_x && is.null(cov[[g]])) {
          lav_msg_stop(gettext("se = \"robust.sem.nt\" is not available
            for a correlation structure if conditional_x = TRUE and only
            the residual (y | x) sample statistics are provided; provide
            the joint sample statistics, or the NACOV= argument."))
        }
        nacov[[g]] <- lav_samp_partial_cor_gamma_nt(
          m_cov         = cov[[g]],
          cor_idx       = if (length(correlation_ov) > 0L) {
            which(cor_names %in% correlation_ov)
          } else {
            seq_along(cor_names)
          },
          meanstructure = meanstructure,
          fixed_x       = fixed_x,
          x_idx         = x_idx[[g]],
          conditional_x = conditional_x,
          m_mean        = mean[[g]]
        )
      } else {
        nacov[[g]] <- lav_samp_gamma_nt(
          m_cov          = cov[[g]],
          m_mean         = mean[[g]],
          x_idx          = x_idx[[g]],
          fixed_x        = fixed_x,
          conditional_x  = conditional_x,
          meanstructure  = meanstructure,
          slopestructure = conditional_x
        )
      }
      # group.w.free: add the group-weight element (weight 1), as for
      # the Gamma in lav_samp_from_data
      if (group_w_free) {
        nacov[[g]] <- lav_mat_bdiag(matrix(1, 1, 1), nacov[[g]])
      }
    }
  } # ngroups

  # are the group weights based on n_g or n_g - 1?
  group_w <- lav_samp_group_w_flags(group_w, lavoptions = lavoptions,
                                    ngroups = ngroups)
  # ULS + categorical + mimic = "Mplus": all the groups have the same weight
  if (!wls_v_user) {
    wls_vd <- lav_samp_mplus_uls_w(wls_vd, nobs = nobs,
                                   lavoptions = lavoptions)
  }

  # construct SampleStats object
  lav_sample_stats <- new("lavSampleStats",
    # sample moments
    th = th,
    th.idx = th_idx,
    th.names = th_names,
    mean = mean,
    cov = cov,
    var = var,

    # residual (y | x)
    res.cov = res_cov,
    res.var = res_var,
    res.th = res_th,
    res.th.nox = res_th_nox,
    res.slopes = res_slopes,
    res.int = res_int,

    # fixed.x
    mean.x = mean_x,
    cov.x = cov_x,

    # other
    bifreq = bifreq,
    group.w = group_w,

    # convenience
    nobs = nobs,
    ntotal = sum(unlist(nobs)),
    ngroups = ngroups,
    x.idx = x_idx,

    # extra sample statistics
    icov = icov,
    cov.log.det = cov_log_det,
    res.icov = res_icov,
    res.cov.log.det = res_cov_log_det,
    ridge = ridge_eps,
    WLS.obs = wls_obs,
    WLS.V = wls_v,
    WLS.VD = wls_vd,
    NACOV = nacov,
    NACOV.user = nacov_user,

    # cluster/level
    YLp = ylp,

    # missingness
    missing.flag = missing_flag,
    missing = missing_1,
    missing.h1 = missing_h1,
    zero.cell.tables = zero_cell_tables
  )

  lav_sample_stats
}

# compute sample statistics, per missing pattern
lav_samp_mi_patterns <- function(
  y = NULL, mp = NULL, wt = NULL,lp = NULL) {
  # coerce Y to matrix
  y <- as.matrix(y)

  # handle two-level data
  if (!is.null(lp)) {
    y_orig <- y
    # z <- NULL
    if (length(lp$between.idx[[2]]) > 0L) {
      y <- y[, -lp$between.idx[[2]], drop = FALSE]
      # z_idx <- which(!duplicated(lp$cluster.idx[[2]]))
      # z <- y_orig[z_idx, lp$between.idx[[2]], drop = FALSE]
    }
  }

  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y,
      sort_freq = FALSE, coverage = FALSE,
      lp = lp
    )
  }

  yp <- vector("list", length = mp$npatterns)

  # fill in pattern statistics
  for (p in seq_len(mp$npatterns)) {
    # extract raw data for these cases
    raw_1 <- y[mp$case.idx[[p]], mp$pat[p, ], drop = FALSE]

    # more than one case
    if (mp$freq[p] > 1L) {
      if (!is.null(wt)) {
        out <- stats::cov.wt(raw_1,
          wt = wt[mp$case.idx[[p]]],
          method = "ML"
        )
        sy <- out$cov
        my <- out$center
      } else {
        my <- base::.colMeans(raw_1, m = NROW(raw_1), n = NCOL(raw_1))
        # SY <- crossprod(RAW)/Mp$freq[p] - tcrossprod(MY)
        # bad practice, better like this:
        sy <- lav_mat_cov(raw_1)
      }
    # only a single observation (no need to weight!)
    } else {
      sy <- 0
      my <- as.numeric(raw_1)
    }

    if (!is.null(wt)) {
      freq <- sum(wt[mp$case.idx[[p]]])
    } else {
      freq <- mp$freq[p]
    }

    # store sample statistics, var.idx and freq
    yp[[p]] <- list(
      SY = sy, MY = my, var.idx = mp$pat[p, ],
      freq = freq
    )

    # if clustered data, add rowsum over all cases per cluster
    if (!is.null(lp)) {
      tmp <- rowsum.default(raw_1, group = mp$j.idx[[p]], reorder = FALSE)
      yp[[p]]$ROWSUM <- tmp
    }
  }

  # add Zp as an attribute
  # if(!is.null(Lp)) {
  #    Zp <- lav_samp_mi_patterns(Y = Z, Mp = Mp$Zp)
  #    for(p in Mp$Zp$npatterns) {
  #        this.z <- Z[Mp$Zp$case.idx[[p]], drop = FALSE]
  #        Zp[[p]]$ROWSUM <- t(this.z)
  #
  #    }
  #    attr(Yp, "Zp") <- Zp
  # }

  yp
}

# the loglikelihood of the (saturated model for the) x variables of a single
# level, if they contain missing values (missing = "ml.x"): the sample
# covariance matrix can not be used, and we use the (full information) ML
# estimates of the means and the covariance matrix of these variables; x has
# one row per unit (level 1) or per cluster (level 2)
lav_samp_cl_loglik_x_mi <- function(x = NULL, wt = NULL) {
  x <- as.matrix(x)
  # rows without any observed value do not contribute
  keep_idx <- which(rowSums(!is.na(x)) > 0L)
  x <- x[keep_idx, , drop = FALSE]
  if (!is.null(wt)) {
    wt <- wt[keep_idx]
  }
  if (nrow(x) == 0L) {
    return(0)
  }
  em <- lav_mvn_mi_h1_est_moments(y = x, wt = wt)
  lav_mvn_mi_loglik_data(
    y = x, mu = em$Mu, wt = wt, sigma_1 = em$Sigma,
    log2pi = TRUE, minus_two = FALSE
  )
}

# compute sample statistics, per cluster
lav_samp_cl_patterns <- function(y = NULL, lp = NULL,
                                             conditional_x = FALSE) {
  # coerce Y to matrix
  y1 <- as.matrix(y)
  n <- NROW(y1)
  p <- NCOL(y1)

  if (is.null(lp)) {
    lav_msg_stop(gettext("Lp is NULL"))
  }

  # how many levels?
  nlevels <- length(lp$cluster) + 1L

  # compute some sample statistics per level
  ylp <- vector("list", length = nlevels)
  for (l in 2:nlevels) {
    ncluster_sizes <- lp$ncluster.sizes[[l]]
    cluster_size <- lp$cluster.size[[l]]
    cluster_sizes <- lp$cluster.sizes[[l]]
    nclusters <- lp$nclusters[[l]]
    both_idx <- lp$both.idx[[l]]
    within_idx <- lp$within.idx[[l]]
    between_idx <- lp$between.idx[[l]]
    cluster_idx <- lp$cluster.idx[[l]]
    # cluster_size_ns <- lp$cluster.size.ns[[l]]

    # two-level sampling weights? (complete data only)
    # - wt_j  : one weight per cluster (the cluster weights, or 1)
    # - unit_wt: the (scaled) level-1 weights of the units within their
    #            cluster (or NULL); their sum per cluster is the effective
    #            cluster size, which replaces the cluster size
    # - wt_i  : the weight of each level-1 unit (cluster weight x level-1
    #           weight)
    # for the statistics that are only used for starting values, we use
    # the relative cluster weights (wr_j, with mean 1)
    unit_wt <- lp$unit_weights
    weighted <- !is.null(lp$cluster_weights) || !is.null(unit_wt)
    if (weighted) {
      cnt <- lav_cl_wt_counts(lp)
      cluster_size <- cnt$cluster_size
      cluster_sizes <- cnt$cluster_sizes
      ncluster_sizes <- cnt$ncluster_sizes
      wt_j <- if (is.null(cnt$wt)) rep(1, nclusters) else cnt$wt
      wt_i <- wt_j[cluster_idx]
      if (!is.null(unit_wt)) {
        wt_i <- wt_i * unit_wt
      }
      wr_j <- wt_j / mean(wt_j)
    }
    # cluster weights + missing values (missing = "ml"): the statistics
    # below are only used for starting values (the saturated model is
    # estimated by EM, see lav_mvn_cl_mi_em_sat()); we use the unweighted
    # versions, as the weighted versions cannot handle missing values;
    # only loglik.x (the x variables are complete) needs the weights
    weighted_x <- weighted
    if (weighted && anyNA(y1)) {
      weighted <- FALSE
      # (the plain cluster sizes, not the effective ones)
      ncluster_sizes <- lp$ncluster.sizes[[l]]
      cluster_size <- lp$cluster.size[[l]]
      cluster_sizes <- lp$cluster.sizes[[l]]
    }

    # s <- (N^2 - sum(cluster.size^2)) / (N*(nclusters - 1L))
    # same as
    if (weighted) {
      n_eff <- sum(cluster_size)
      s <- (n_eff - sum(cluster_size^2) / n_eff) / (nclusters - 1)
    } else {
      s <- (n - sum(cluster_size^2) / n) / (nclusters - 1)
    }
    # NOTE: must be (nclusters - 1), otherwise, s is not average cluster
    # size even in the balanced case

    if (weighted) {
      y1_means <- colSums(y1 * wt_i) / sum(wt_i)
      y1y1 <- lav_mat_crossprod(y1 * wt_i, y1)
    } else {
      y1_means <- colMeans(y1, na.rm = TRUE)
      y1y1 <- lav_mat_crossprod(y1)
    }
    both_idx <- all_idx <- seq_len(p)

    if (length(within_idx) > 0L ||
      length(between_idx) > 0L) {
      both_idx <- all_idx[-c(within_idx, between_idx)]
      # hm, this assumes the 'order' is the
      # same at both levels...
    }

    # cluster-means (weighted, if level-1 sampling weights)
    if (weighted && !is.null(unit_wt)) {
      y2 <- rowsum.default(y1 * unit_wt,
        group = cluster_idx, reorder = FALSE,
        na.rm = FALSE
      ) / cluster_size
    } else {
    y2 <- rowsum.default(y1,
      group = cluster_idx, reorder = FALSE,
      na.rm = FALSE, # must be FALSE!
    ) / cluster_size
    }
    y2c <- t(t(y2) - y1_means)

    # compute S.w
    # center within variables by grand mean instead of group mean?
    # (YR: apparently not for S.PW)

    y2a <- y2
    # if(length(within.idx) > 0L) {
    #    for(i in 1:length(within.idx)) {
    #        Y2a[, within.idx[i]] <- Y1.means[within.idx[i]]
    #    }
    # }
    y1a <- y1 - y2a[cluster_idx, , drop = FALSE]
    if (weighted) {
      # weighted pooled within: sum_j w_j SSW_j / sum_j w_j (n_j - 1)
      # (n_j is the effective cluster size, if level-1 weights)
      if (sum(wt_j * (cluster_size - 1)) <= 0) {
        lav_msg_stop(gettext(
          "the (effective) cluster sizes implied by the sampling weights are
           too small; consider sampling_weights_scaling = \"cluster\"."))
      }
      s_w <- (lav_mat_crossprod(y1a * wt_i, y1a) /
        sum(wt_j * (cluster_size - 1)))
    } else {
      s_w <- lav_mat_crossprod(y1a) / (n - nclusters)
    }

    # S.b
    # three parts: within/within, between/between, between/within
    # standard definition of the between variance matrix
    # divides by (nclusters - 1)
    if (weighted) {
      s_b <- (lav_mat_crossprod(y2c * cluster_size * wr_j, y2c) /
        (nclusters - 1))
    } else {
      s_b <- lav_mat_crossprod(y2c * cluster_size, y2c) / (nclusters - 1)
    }

    # check for zero variances
    if (length(both_idx) > 0L) {
      zero_idx <- which(diag(s_b)[both_idx] < 0.0001)
      if (length(zero_idx) > 0L && !anyNA(y2)) {
        lav_msg_warn(gettext(
          "(near) zero variance at between level for split variable:"),
          paste(lp$both.names[[l]][zero_idx], collapse = " ")
        )
      }
    }

    if (weighted) {
      s_1 <- stats::cov.wt(y1, wt = wt_i, method = "ML")$cov
    } else {
      s_1 <- cov(y1, use = "pairwise.complete.obs") * (n - 1L) / n
    }
  # missing by design?
  s_1[is.na(s_1)] <- as.numeric(NA)

    # loglik.x
    # extract 'fixed' level-1 loglik from here
    wx_idx <- lp$ov.x.idx[[1]]
    if (length(wx_idx) > 0L) {
      if (anyNA(y1[, wx_idx])) {
        # missing = "ml.x": the x variables contain missing values
        loglik_x_w <- lav_samp_cl_loglik_x_mi(
          x = y1[, wx_idx, drop = FALSE],
          wt = if (weighted_x) wt_i else NULL
        )
      } else {
        s_1x <- s_1[wx_idx, wx_idx, drop = FALSE]
        if (weighted_x && !weighted) {
          s_1x <- stats::cov.wt(y1[, wx_idx, drop = FALSE], wt = wt_i,
                                method = "ML")$cov
        }
        loglik_x_w <- lav_mvn_h1_loglik_samp(
          sample_nobs = if (weighted_x) sum(wt_i) else lp$nclusters[[1]],
          sample_cov  = s_1x
        )
      }
    } else {
      loglik_x_w <- 0
    }
    # extract 'fixed' level-2 loglik
    bx_idx <- lp$ov.x.idx[[2]]
    if (length(bx_idx) > 0L) {
      if (anyNA(y2[, bx_idx])) {
        # missing = "ml.x": the x variables contain missing values
        loglik_x_b <- lav_samp_cl_loglik_x_mi(
          x = y2[, bx_idx, drop = FALSE],
          wt = if (weighted_x) wt_j else NULL
        )
      } else {
        if (weighted_x) {
          covb <- stats::cov.wt(y2[, bx_idx, drop = FALSE], wt = wt_j,
                                method = "ML")$cov
        } else {
          covb <- cov(y2[, bx_idx, drop = FALSE]) * (nclusters - 1) / nclusters
        }
        loglik_x_b <- lav_mvn_h1_loglik_samp(
          sample_nobs = if (weighted_x) sum(wt_j) else lp$nclusters[[2]],
          sample_cov  = covb
        )
      }
    } else {
      loglik_x_b <- 0
    }
    loglik_x <- loglik_x_w + loglik_x_b


    s_pw_start <- s_w
    if (length(within_idx) > 0L) {
      s_pw_start[within_idx, within_idx] <-
        s_1[within_idx, within_idx, drop = FALSE]
    }

    if (length(between_idx) > 0L) {
      s_w[between_idx, ] <- 0
      s_w[, between_idx] <- 0
      s_pw_start[between_idx, ] <- 0
      s_pw_start[, between_idx] <- 0
    }

    if (length(between_idx) > 0L) {
      # this is what is needed for MUML:
      s_b[, between_idx] <-
        (s * nclusters / n) * s_b[, between_idx, drop = FALSE]
      s_b[between_idx, ] <-
        (s * nclusters / n) * s_b[between_idx, , drop = FALSE]
      s_b[between_idx, between_idx] <-
        (s * lav_mat_crossprod(
          if (weighted) {
            y2c[, between_idx, drop = FALSE] * wr_j
          } else {
            y2c[, between_idx, drop = FALSE]
          },
          y2c[, between_idx, drop = FALSE]
        ) / nclusters)
    }

    sigma_b <- (s_b - s_w) / s
    sigma_b[within_idx, ] <- 0
    sigma_b[, within_idx] <- 0

    # what if we have negative variances in Sigma.B?
    # this may happen if 'split' a variable that has no between variance
    zero_idx <- which(diag(sigma_b) < 1e-10)
    if (length(zero_idx) > 0L) {
      sigma_b[zero_idx, ] <- 0
      sigma_b[, zero_idx] <- 0
    }


    mu_w <- numeric(p)
    mu_w[within_idx] <- y1_means[within_idx]

    mu_b <- y1_means
    mu_b[within_idx] <- 0
    if (length(between_idx) > 0L) {
      # replace between.idx by cov(Y2)[,] elements...
      if (weighted) {
        mu_b[between_idx] <-
          colSums(y2[, between_idx, drop = FALSE] * wt_j) / sum(wt_j)
        s2 <- stats::cov.wt(y2, wt = wt_j, method = "ML")$cov
      } else {
        mu_b[between_idx] <- colMeans(y2[, between_idx, drop = FALSE],
          na.rm = TRUE
        )

        s2 <- (cov(y2, use = "pairwise.complete.obs") *
          (nclusters - 1L) / nclusters)
      }

      sigma_b[between_idx, between_idx] <-
        s2[between_idx, between_idx, drop = FALSE]
    }

    # FIXME: Mu.B not quite ok for (fixed.x) x variables if they
    # occur both at level 1 AND level 2
    mu_b_start <- mu_b
    # Mu.B.start[both.idx] <- Mu.B.start[both.idx] - colMeans(Y2c[,both.idx])

    # sample statistics PER CLUSTER-SIZE

    # summary statistics for complete data, conditional.x = FALSE
    # also needed for h1 (even if conditional.x = TRUE)
    cov_d <- vector("list", length = ncluster_sizes)
    mean_d <- vector("list", length = ncluster_sizes)
    for (clz in seq_len(ncluster_sizes)) {
      nj <- cluster_sizes[clz]
      # select clusters with this size
      d_idx <- which(cluster_size == nj)
      ns <- length(d_idx)
      # NOTE:!!!!
      # reorder columns
      # to match A.inv and m.k later on in objective!!!
      tmp2 <- y2[d_idx,
        c(between_idx, sort.int(c(both_idx, within_idx))),
        drop = FALSE
      ]
      if (weighted) {
        # weighted mean/covariance of the cluster means (per cluster size)
        wt_d <- wt_j[d_idx]
        mean_d[[clz]] <- colSums(tmp2 * wt_d) / sum(wt_d)
        if (ns > 1L) {
          tmp2c <- t(t(tmp2) - mean_d[[clz]])
          cov_d[[clz]] <- crossprod(tmp2c * wt_d, tmp2c) / sum(wt_d)
        } else {
          cov_d[[clz]] <- 0
        }
        next
      }
      mean_d[[clz]] <- colMeans(tmp2, na.rm = TRUE)
      bad_idx <- which(!is.finite(mean_d[[clz]])) # if nrow = 1 + NA
      if (length(bad_idx) > 0L) {
        mean_d[[clz]][bad_idx] <- 0 # ugly, only for starting values
      }
      if (length(d_idx) > 1L) {
        if (any(is.na(tmp2))) {
          # if full column has NA, this will fail...
          # not needed anyway
          # out <- lav_mvn_mi_h1_est_moments(Y = tmp2,
          #          max.iter = 10L)
          # cov.d[[clz]] <- out$Sigma
          cov_d[[clz]] <- 0
        } else {
          cov_d[[clz]] <- (cov(tmp2, use = "complete.obs") *
            (ns - 1) / ns)
        }
      } else {
        cov_d[[clz]] <- 0
      }
    } # clz

    # new in 0.6-12:
    # summary statistics for complete data, conditional.x = TRUE
    # ONLY for twolevel
    if (conditional_x) {
      within_x_idx <- lp$within.x.idx[[1]]
      between_y_idx <- lp$between.y.idx[[2]]
      between_x_idx <- lp$between.x.idx[[2]]
      y1_idx <- lp$ov.y.idx[[1]]
      x1_idx <- c(within_x_idx, between_x_idx) # in that order

      # data
      y1_wb <- y1[, y1_idx, drop = FALSE]
      y2_wb <- y2[, y1_idx, drop = FALSE]
      # if (length(between_y_idx) > 0L) {
      #   y2_z <- y2[, between_y_idx, drop = FALSE]
      # }
      if (length(x1_idx) > 0L) {
        exo_wb1 <- cbind(1, y1[, x1_idx, drop = FALSE])
        exo_wb2 <- cbind(1, y2[, x1_idx, drop = FALSE])
      } else {
        exo_wb1 <- matrix(1, nrow(y1), 1L)
        exo_wb2 <- matrix(1, nrow(y2), 1L)
      }

      # sample beta_wb (level 1)
      sample_wb <- solve(crossprod(exo_wb1), crossprod(exo_wb1, y1_wb))
      sample_yhat_wb1 <- exo_wb1 %*% sample_wb
      sample_yres_wb1 <- y1_wb - sample_yhat_wb1
      sample_yyres_wb1 <- crossprod(sample_yres_wb1)
      sample_xx_wb1 <- crossprod(exo_wb1)

      # sample beta_wb (level 2)
      xx_wb2 <- crossprod(exo_wb2)
      sample_wb2 <- try(solve(xx_wb2, crossprod(exo_wb2, y2_wb)),
        silent = TRUE
      )
      if (inherits(sample_wb2, "try-error")) {
        # this may happen if the covariate is cluster-centered
        # using the observed cluster means; then the 'means' will
        # be all (near) zero, and there is no variance
        sample_wb2 <- MASS::ginv(xx_wb2) %*% crossprod(exo_wb2, y2_wb)
      }
      sample_yhat_wb2 <- exo_wb2 %*% sample_wb2
      sample_yres_wb2 <- y2_wb - sample_yhat_wb2

      # weighted by cluster.size
      sample_yyres_wb2 <- crossprod(
        sample_yres_wb2,
        sample_yres_wb2 * cluster_size
      )
      sample_yres_x_wb2 <- crossprod(
        sample_yres_wb2,
        exo_wb2 * cluster_size
      )
      sample_xx_wb2 <- crossprod(
        exo_wb2,
        exo_wb2 * cluster_size
      )


      sample_clz_y2_res <- vector("list", ncluster_sizes)
      sample_clz_y2_xx <- vector("list", ncluster_sizes)
      sample_clz_y2_b <- vector("list", ncluster_sizes)

      if (length(between_y_idx) > 0L) {
        sample_clz_zz_res <- vector("list", ncluster_sizes)
        sample_clz_zz_xx <- vector("list", ncluster_sizes)
        sample_clz_zz_b <- vector("list", ncluster_sizes)

        sample_clz_yz_res <- vector("list", ncluster_sizes)
        sample_clz_yz_xx <- vector("list", ncluster_sizes)
        sample_clz_yres_xz <- vector("list", ncluster_sizes)
        sample_clz_xwzres <- vector("list", ncluster_sizes)
      }
      for (clz in seq_len(ncluster_sizes)) {
        # cluster size
        nj <- cluster_sizes[clz]
        nj_idx <- which(cluster_size == nj)

        # Y2
        y2_clz <- y2[nj_idx, y1_idx, drop = FALSE]
        if (length(x1_idx) > 0L) {
          exo2_clz <- cbind(1, y2[nj_idx, x1_idx, drop = FALSE])
        } else {
          exo2_clz <- matrix(1, nrow(y2_clz), 1L)
        }
        xx_clz <- crossprod(exo2_clz)
        clz_y2_b <- try(solve(xx_clz, crossprod(exo2_clz, y2_clz)),
          silent = TRUE
        )
        if (inherits(clz_y2_b, "try-error")) {
          clz_y2_b <-
            MASS::ginv(xx_clz) %*% crossprod(exo2_clz, y2_clz)
        }
        clz_y2_hat <- exo2_clz %*% clz_y2_b
        clz_y2_res <- y2_clz - clz_y2_hat
        sample_clz_y2_b[[clz]] <- clz_y2_b
        sample_clz_y2_res[[clz]] <- crossprod(clz_y2_res)
        sample_clz_y2_xx[[clz]] <- crossprod(exo2_clz)

        # Z
        if (length(between_y_idx) > 0L) {
          z_clz_z <- y2[nj_idx, between_y_idx, drop = FALSE]
          if (length(between_x_idx) > 0L) {
            exo_clz_z <- cbind(
              1,
              y2[nj_idx, between_x_idx, drop = FALSE]
            )
          } else {
            exo_clz_z <- matrix(1, nrow(z_clz_z), 1L)
          }
          zz_clz <- crossprod(exo_clz_z)
          clz_zz_b <- try(
            solve(
              zz_clz,
              crossprod(exo_clz_z, z_clz_z)
            ),
            silent = TRUE
          )
          if (inherits(clz_zz_b, "try-error")) {
            clz_zz_b <-
              MASS::ginv(zz_clz) %*% crossprod(exo_clz_z, z_clz_z)
          }
          clz_z_hat <- exo_clz_z %*% clz_zz_b
          clz_z_res <- z_clz_z - clz_z_hat
          sample_clz_zz_b[[clz]] <- clz_zz_b
          sample_clz_zz_res[[clz]] <- crossprod(clz_z_res)
          sample_clz_zz_xx[[clz]] <- crossprod(exo_clz_z)

          sample_clz_yz_res[[clz]] <- crossprod(clz_y2_res, clz_z_res)
          sample_clz_yz_xx[[clz]] <- crossprod(exo2_clz, exo_clz_z)
          sample_clz_yres_xz[[clz]] <- crossprod(clz_y2_res, exo_clz_z)
          sample_clz_xwzres[[clz]] <- crossprod(exo2_clz, clz_z_res)
        }
      } # clz
    } # conditional.x

    ylp[[l]] <- list(
      Y1Y1 = y1y1,
      Y2 = y2, s = s, S.b = s_b, S.PW.start = s_pw_start,
      Sigma.W = s_w, Mu.W = mu_w,
      Sigma.B = sigma_b, Mu.B = mu_b,
      Mu.B.start = mu_b_start, loglik.x = loglik_x,
      mean.d = mean_d, cov.d = cov_d
    )

    # if conditional, add more stuff
    if (conditional_x) {
      if (length(between_y_idx) > 0L) {
        extra <- list(
          sample.wb = sample_wb,
          sample.YYres.wb1 = sample_yyres_wb1,
          sample.XX.wb1 = sample_xx_wb1,
          sample.wb2 = sample_wb2,
          sample.YYres.wb2 = sample_yyres_wb2,
          sample.YresX.wb2 = sample_yres_x_wb2,
          sample.XX.wb2 = sample_xx_wb2,
          sample.clz.Y2.res = sample_clz_y2_res,
          sample.clz.Y2.XX = sample_clz_y2_xx,
          sample.clz.Y2.B = sample_clz_y2_b,
          sample.clz.ZZ.res = sample_clz_zz_res,
          sample.clz.ZZ.XX = sample_clz_zz_xx,
          sample.clz.ZZ.B = sample_clz_zz_b,
          sample.clz.YZ.res = sample_clz_yz_res,
          sample.clz.YZ.XX = sample_clz_yz_xx,
          sample.clz.YresXZ = sample_clz_yres_xz, # zero?
          sample.clz.XWZres = sample_clz_xwzres
        )
      } else {
        extra <- list(
          sample.wb = sample_wb,
          sample.YYres.wb1 = sample_yyres_wb1,
          sample.XX.wb1 = sample_xx_wb1,
          sample.wb2 = sample_wb2,
          sample.YYres.wb2 = sample_yyres_wb2,
          sample.YresX.wb2 = sample_yres_x_wb2,
          sample.XX.wb2 = sample_xx_wb2,
          sample.clz.Y2.res = sample_clz_y2_res,
          sample.clz.Y2.XX = sample_clz_y2_xx,
          sample.clz.Y2.B = sample_clz_y2_b
        )
      }
      ylp[[l]] <- c(ylp[[l]], extra)
    }
  } # l

  ylp
}
