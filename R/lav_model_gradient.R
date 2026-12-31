# model gradient

lav_model_grad <- function(lavmodel = NULL,
                               glist = NULL,
                               lavsamplestats = NULL,
                               lavdata = NULL,
                               lavcache = NULL,
                               type = "free",
                               group_weight = TRUE,
                               delta = NULL,
                               m_el_idx = NULL,
                               x_el_idx = NULL,
                               ceq_simple = FALSE,
                               omega_fixed = NULL) {
  # omega_fixed: a list with elements omega and omega_mu (one matrix per
  # block): if provided, they are used instead of the values computed by
  # lav_model_omega() from the data and the current parameter values (ML
  # approach only); the result is then the gradient of the linear function
  # of the model-implied moments with these (fixed) weights; used by
  # lav_model_hessian() for the term of the hessian that involves the
  # second derivatives of the model-implied moments; if conditional.x =
  # TRUE (with missing values), the list has a single element post: per
  # group, the gradient of the loglikelihood with respect to the
  # model-implied statistics (see lav_model_grad_condx_mi_post())
  nmat <- lavmodel@nmat
  estimator <- lavmodel@estimator
  representation <- lavmodel@representation
  meanstructure <- lavmodel@meanstructure
  categorical <- lavmodel@categorical
  group_w_free <- lavmodel@group.w.free
  # fixed_x <- lavmodel@fixed.x
  conditional_x <- lavmodel@conditional.x
  num_idx <- lavmodel@num.idx
  th_idx <- lavmodel@th.idx
  nx_free <- lavmodel@nx.free
  estimator_args <- lavmodel@estimator.args

  # state or final?
  if (is.null(glist)) glist <- lavmodel@GLIST

  # random slopes? (rv() modifier): analytic gradient (adjoint pass +
  # a small Jacobian of the implied map); falls back to a numerical
  # approximation of the gradient of the objective if the analytic
  # path is not available
  if (lav_model_rs_flag(lavmodel)) {
    if (type != "free") {
      lav_msg_fixme(
        "gradient with type != \"free\" is not available for models
         with random slopes")
    }
    x0 <- lav_model_get_parameters(lavmodel, glist = glist)

    # the rs cache
    rs <- NULL
    if (!is.null(lavcache)) {
      rs <- lavcache[[1]]$rs
    }
    if (is.null(rs) && !is.null(lavdata)) {
      rs_info <- try(lav_mvn_cl_rs_info(lavmodel = lavmodel,
                                        lavdata = lavdata),
                     silent = TRUE)
      if (!inherits(rs_info, "try-error")) {
        rs <- list(
          info = rs_info,
          stats = lav_mvn_cl_rs_stats(
            y1 = lavdata@X[[1]], lp = lavdata@Lp[[1]],
            rs_info = rs_info
          )
        )
      }
    }
    if (!is.null(rs)) {
      lavmodel2 <- lav_model_set_parameters(lavmodel, x = x0)
      dx <- try(lav_mvn_cl_rs_grad(lavmodel = lavmodel2, rs = rs),
                silent = TRUE)
      if (!inherits(dx, "try-error") && !is.null(dx)) {
        # match the objective scale (-2 loglik / (2 N))
        return(dx / (2 * lavsamplestats@ntotal))
      }
    }

    # numerical fallback
    obj_f <- function(x) {
      lavmodel2 <- lav_model_set_parameters(lavmodel, x = x)
      as.numeric(lav_model_objective(
        lavmodel = lavmodel2,
        lavsamplestats = lavsamplestats, lavdata = lavdata,
        lavcache = lavcache
      ))
    }
    dx <- lav_func_grad_simple(func = obj_f, x = x0)
    return(dx)
  }

  if (estimator == "REML") lav_msg_warn(gettext(
    "analytical gradient not implemented; use numerical approximation"))

  # group.weight
  # FIXME --> block.weight
  if (group_weight) {
    if (estimator %in% c("ML", "PML", "FML", "MML", "REML", "NTRLS", "catML")) {
      # (wishart likelihood: (n_g - 1)/(N - G))
      group_w <- lav_samp_group_w(lavsamplestats)
    } else if (estimator == "DLS") {
      if (estimator_args$dls_ftimes_nminus1) {
        group_w <- ((unlist(lavsamplestats@nobs) - 1) / lavsamplestats@ntotal)
      } else {
        group_w <- lav_samp_group_w(lavsamplestats)
      }
    } else if (lav_samp_mplus_cat(lavsamplestats)) {
      group_w <- (unlist(lavsamplestats@nobs) / lavsamplestats@ntotal)
    } else {
      # FIXME: double check!
      group_w <- ((unlist(lavsamplestats@nobs) - 1) / lavsamplestats@ntotal)
    }
  } else {
    group_w <- rep(1.0, lavmodel@nblocks)
  }

  # GLS: for single-level complete-data unconditional GLS, the weight
  # matrix is a simple function of the sample moments:
  #   WLS.V = bdiag(S.inv,  0.5 t(D) (S.inv %x% S.inv) D)
  # so the gradient never needs the full WLS.V matrix:
  # - gls_omega_flag: use the same Omega ('POST') approach as ML
  #   (see lav_model_omega); no Delta needed at all
  # - gls_stream_flag: keep the Delta-based *LS route, but compute
  #   WLS.V %*% diff without forming WLS.V (composites, type != "free")
  # excluded (not this simple Kronecker sandwich, or broken/rare):
  # multilevel, conditional.x, (partial) correlation structures,
  # group.w.free, missing data
  gls_stream_flag <- (estimator == "GLS" &&
    !lavmodel@multilevel &&
    !conditional_x &&
    !lavmodel@correlation &&
    !group_w_free &&
    !lavsamplestats@missing.flag)
  gls_omega_flag <- (gls_stream_flag &&
    type == "free" &&
    !lavmodel@composites)

  # ULS/DWLS (continuous): the weight matrix is diagonal (the identity
  # for ULS), so the same Omega approach applies, with
  # omega = [unvech(WLS.VD) *] (S - Sigma) with a doubled diagonal --
  # so that 0.5 t(D) vec(omega) == WLS.VD * vech(S - Sigma) -- and
  # omega_mu = [WLS.VD_mean *] (ybar - mu); no Delta needed at all
  uls_omega_flag <- (estimator %in% c("ULS", "DWLS") &&
    type == "free" &&
    !categorical &&
    !lavmodel@multilevel &&
    !conditional_x &&
    !lavmodel@correlation &&
    !lavmodel@composites &&
    !group_w_free &&
    !lavsamplestats@missing.flag &&
    (estimator == "ULS" || !is.null(lavsamplestats@WLS.VD[[1]])))

  # do we need WLS.est?
  if (estimator %in% c("WLS", "NTRLS", "DLS") ||
    (estimator == "GLS" && !gls_omega_flag) ||
    (estimator %in% c("ULS", "DWLS") && !uls_omega_flag)) {
    # always compute WLS.est
    wls_est <- lav_model_wls_est(lavmodel = lavmodel, glist = glist) # ,
    # cov.x = lavsamplestats@cov.x)
  }

  if (estimator %in% c("ML", "PML", "FML", "REML", "NTRLS", "catML") ||
    gls_omega_flag || uls_omega_flag) {
    # compute moments for all groups
    # if(conditional.x) {
    #    Sigma.hat <- lav_model_cond2joint_sigma(lavmodel = lavmodel,
    #                     GLIST = GLIST,
    #                     extra = (estimator %in% c("ML", "REML","NTRLS")))
    # } else {
    sigma_hat <- lav_model_sigma(
      lavmodel = lavmodel, glist = glist,
      extra = (estimator %in% c(
        "ML", "REML",
        "NTRLS", "catML"
      ))
    )
    # }

    if (meanstructure) {
      # if(conditional.x) {
      #    Mu.hat <- lav_model_mu(lavmodel = lavmodel, GLIST = GLIST)
      # } else {
      mu_hat <- lav_model_mu(lavmodel = lavmodel, glist = glist)
      # }
    }

    if (categorical) {
      th <- lav_model_th(lavmodel = lavmodel, glist = glist)
    }

    if (conditional_x) {
      pi0 <- lav_model_pi(lavmodel = lavmodel, glist = glist)
    } else if (estimator == "PML") {
      pi0 <- vector("list", length = lavmodel@nblocks)
    }

    # if (group_w_free) {
    #   gw <- lav_model_gw(lavmodel = lavmodel, glist = glist)
    # }
  } else if (estimator == "DLS" && estimator_args$dls_gamma_nt == "model") {
    # (joint moments, also if conditional.x = TRUE)
    dls_moments <- lav_dls_model_moments(lavmodel, glist = glist)
    sigma_hat <- dls_moments$sigma
    mu_hat <- dls_moments$mu
  } else if (estimator == "MML") {
    th <- lav_model_th(lavmodel = lavmodel, glist = glist)
    mm_theta <- lav_model_theta(lavmodel = lavmodel, glist = glist)
    # gw <- lav_model_gw(lavmodel = lavmodel, glist = glist)
  }

  # four approaches (FIXME!!!! merge this!)
  # - ML approach: using Omega (and Omega.mu)
  #    Omega = 'POST' = Sigma.inv %*% (S - Sigma) %*% t(Sigma.inv)
  #   (still 2x faster than Delta method)
  # - WLS/DWLS/GLS: using Delta + WLS.V; support for fixed.x, conditional.x
  # - (ML)/NTRLS: using Delta, no support for fixed.x, conditional.x
  # - PML/FML/MML: custom

  # composites?
  composites_flag <- lavmodel@composites

  # Delta-augmented ML mode? (correlation structure with FREE ~*~ scaling
  # parameters, Sigma = Delta P(theta) Delta): use the Delta-based path
  # below (the analytical per-matrix path does not know the delta
  # gradient nor the unit-diagonal completion chain)
  dpd_flag <- lavmodel@correlation && lav_model_delta_free(lavmodel)

  # 1. ML approach (also GLS/ULS since 0.7-1, see the omega flags above)
  if (((estimator == "ML" || estimator == "REML" || estimator == "catML") &&
    lavdata@nlevels == 1L && !composites_flag && !dpd_flag &&
    !lavmodel@conditional.x) || gls_omega_flag || uls_omega_flag) {
  correlation <- lavmodel@correlation
    if (!is.null(omega_fixed)) {
      omega <- omega_fixed$omega
      omega_mu <- omega_fixed$omega_mu
    } else if (meanstructure) {
      omega <- lav_model_omega(
        sigma_hat = sigma_hat, mu_hat = mu_hat,
        lavsamplestats = lavsamplestats,
        estimator = estimator,
        estimator_args = estimator_args,
        meanstructure = TRUE,
        conditional_x = conditional_x,
    correlation = correlation, num_idx = num_idx
      )
      omega_mu <- attr(omega, "mu")
    } else {
      omega <- lav_model_omega(
        sigma_hat = sigma_hat, mu_hat = NULL,
        lavsamplestats = lavsamplestats,
        estimator = estimator,
        estimator_args = estimator_args,
        meanstructure = FALSE,
        conditional_x = conditional_x,
    correlation = correlation, num_idx = num_idx
      )
      omega_mu <- vector("list", length = lavmodel@nblocks)
    }

    # compute DX (for all elements in every model matrix)
    dx_1 <- vector("list", length = length(glist))

    for (g in 1:lavmodel@nblocks) {
      # which mm belong to group g?
      mm_in_group <- 1:nmat[g] + cumsum(c(0, nmat))[g]
      mm_names <- names(glist[mm_in_group])

      if (representation == "LISREL") {
        dx_group <- lav_lisrel_df_dmlist(
          glist[mm_in_group],
          omega[[g]],
          omega_mu[[g]]
        )

        # FIXME!!!
        # add empty gamma
        if (lavmodel@conditional.x) {
          dx_group$gamma <- lavmodel@GLIST$gamma
        }

        # only save what we need
        dx_1[mm_in_group] <- dx_group[mm_names]
      } else if (representation == "RAM") {
        dx_group <- lav_ram_df(
          glist[mm_in_group],
          omega[[g]],
          omega_mu[[g]]
        )
        # only save what we need
        dx_1[mm_in_group] <- dx_group[mm_names]
      } else {
        lav_msg_stop(gettext(
          "only LISREL and RAM representation has been implemented for now"))
      }

      # weight by group
      # (also for a single group when group_w != 1; for ML the single-group
      #  weight is always nobs/ntotal == 1, but for GLS it is (nobs-1)/ntotal)
      if (lavmodel@nblocks > 1L || group_w[g] != 1.0) {
        for (mm in mm_in_group) {
          dx_1[[mm]] <- group_w[g] * dx_1[[mm]]
        }
      }
    }

    # extract free parameters

    if (type == "free") {
      if (lavmodel@ceq.simple.only) { # new in 0.6-11
        dx <- numeric(lavmodel@nx.unco)
        for (g in 1:lavmodel@nblocks) {
          mm_in_group <- 1:nmat[g] + cumsum(c(0, nmat))[g]
          for (mm in mm_in_group) {
            m_free_idx <- lavmodel@m.free.idx[[mm]]
            x_unco_idx <- lavmodel@x.unco.idx[[mm]]
            dx[x_unco_idx] <- dx_1[[mm]][m_free_idx]
          }
        }
        if (ceq_simple) {
          dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
        }
      } else {
        dx <- numeric(nx_free)
        for (g in 1:lavmodel@nblocks) {
          mm_in_group <- 1:nmat[g] + cumsum(c(0, nmat))[g]
          for (mm in mm_in_group) {
            m_free_idx <- lavmodel@m.free.idx[[mm]]
            x_free_idx <- lavmodel@x.free.idx[[mm]]
            dx[x_free_idx] <- dx_1[[mm]][m_free_idx]
          }
        }
      }
    } else {
      dx <- dx_1
      # handle equality constraints
      ### FIXME!!!! TODO!!!!
    }
  } else # ML

  # 1a. ML approach for composites and for the Delta-augmented correlation
  # mode: use Delta directly. The existing per-matrix
  # lav_lisrel_df_dmlist() path does not handle composites (it ignores
  # wmat / WTW.inv), nor the free ~*~ scale parameters and their
  # unit-diagonal completion chain. We reuse the standard ML "POST" trick:
  #   dF/dphi = crossprod(Delta, POST)  where
  #     POST = c(-2 * Omega.mu, -D' vec(Omega))
  # This works for any model where lav_model_delta() can produce an
  # analytical Jacobian -- including composites since 0.6-23, and the
  # Delta-augmented mode since 0.7-2 (the completion chain lives inside the
  # Jacobian: zeroed diagonal rows for the non-delta columns).
  if ((estimator == "ML" || estimator == "REML" || estimator == "catML") &&
      lavdata@nlevels == 1L && (composites_flag || dpd_flag) &&
      !lavmodel@conditional.x) {
    # note: in the Delta-augmented mode omega must NOT be diagonal-zeroed
    # (the Jacobian already encodes the completion chain)
    correlation <- lavmodel@correlation && !dpd_flag
    if (!is.null(omega_fixed)) {
      omega <- omega_fixed$omega
      omega_mu <- omega_fixed$omega_mu
    } else if (meanstructure) {
      omega <- lav_model_omega(
        sigma_hat = sigma_hat, mu_hat = mu_hat,
        lavsamplestats = lavsamplestats,
        estimator = estimator,
        meanstructure = TRUE,
        conditional_x = conditional_x,
        correlation = correlation, num_idx = num_idx
      )
      omega_mu <- attr(omega, "mu")
    } else {
      omega <- lav_model_omega(
        sigma_hat = sigma_hat, mu_hat = NULL,
        lavsamplestats = lavsamplestats,
        estimator = estimator,
        meanstructure = FALSE,
        conditional_x = conditional_x,
        correlation = correlation, num_idx = num_idx
      )
      omega_mu <- vector("list", length = lavmodel@nblocks)
    }

    delta <- lav_model_delta(lavmodel = lavmodel, glist = glist)

    if (lavmodel@ceq.simple.only) {
      dx <- numeric(lavmodel@nx.unco)
    } else {
      dx <- numeric(nx_free)
    }

    # lavaan's ML objective is 0.5 * F_ML (lav_model_objective.R: group.fx
     # <- 0.5 * group.fx for ML/REML/NTRLS/catML), so dF/dphi has a 0.5
     # factor relative to the textbook ML loss.
    for (g in 1:lavmodel@nblocks) {
      post_sigma_1 <- -0.5 * lav_mat_dup_pre(
        matrix(omega[[g]], ncol = 1L))
      if (meanstructure) {
        post_mu <- -1 * as.numeric(omega_mu[[g]])
        post <- c(post_mu, post_sigma_1)
      } else {
        post <- post_sigma_1
      }
      # Delta rows: [gw (if group.w.free) | mu (if meanstructure) | vech(Sigma)]
      # group weight is overwritten below via the explicit Poisson term, so
      # pad POST with a leading zero when needed (gradient there is set later)
      if (lavmodel@group.w.free) {
        post <- c(0, post)
      }
      group_dx <- as.numeric(crossprod(delta[[g]], post))
      dx <- dx + group_w[g] * group_dx
    }

    if (lavmodel@ceq.simple.only && ceq_simple) {
      dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
    }
  } else # ML + composites

  # 2. using Delta - *LS family
  if (estimator %in% c("WLS", "DWLS", "ULS", "GLS", "NTGLS", "DLS")) {
    if (type != "free") {
      if (is.null(delta)) {
        lav_msg_fixme("Delta should be given if type != free")
      }
      # stop("FIXME: WLS gradient with type != free needs fixing!")
    } else {
      delta <- lav_model_delta(lavmodel = lavmodel, glist = glist)
    }

    # note: WLS.obs/WLS.est/Delta/WLS.V(D) and group_w are all per GROUP
    # (for multilevel models, the within/between blocks are stacked per
    #  group in all of them; nblocks == ngroups for single-level models)
    for (g in 1:lavsamplestats@ngroups) {
      # diff <- as.matrix(lavsamplestats@WLS.obs[[g]]  - WLS.est[[g]])
      # group.dx <- -1 * ( t(Delta[[g]]) %*% lavsamplestats@WLS.V[[g]] %*% diff)
      # 0.5-17: use crossprod twice; treat DWLS/ULS special
      if (estimator == "WLS" ||
        estimator == "GLS" ||
        estimator == "DLS" ||
        estimator == "NTRLS") {
        # full weight matrix
        diff <- lavsamplestats@WLS.obs[[g]] - wls_est[[g]]

        if (estimator == "GLS" && gls_stream_flag) {
          # compute WLS.V %*% diff without forming WLS.V
          v11_scale <- 1.0
          if (meanstructure && isTRUE(estimator_args$gls.v11.mplus)) {
            v11_scale <- lavsamplestats@nobs[[g]] /
              (lavsamplestats@nobs[[g]] - 1)
          }
          wv_diff <- lav_samp_wls_v_nt_prod(
            m_icov = lavsamplestats@icov[[g]],
            x = diff,
            meanstructure = meanstructure,
            fixed_x = lavmodel@fixed.x,
            x_idx = lavsamplestats@x.idx[[g]],
            v11_scale = v11_scale
          )
          group_dx <- -1 * crossprod(delta[[g]], wv_diff)

          # full weight matrix
        } else if (estimator == "GLS" || estimator == "WLS") {
          wls_v <- lavsamplestats@WLS.V[[g]]
          group_dx <- -1 * crossprod(
            delta[[g]],
            crossprod(wls_v, diff)
          )
        } else if (estimator == "DLS") {
          if (estimator_args$dls_gamma_nt == "sample") {
            wls_v <- lavsamplestats@WLS.V[[g]] # for now
          } else {
            wls_v <- lav_dls_wls_v_g(
              m_cov         = sigma_hat[[g]],
              m_mean        = mu_hat[[g]],
              nacov_g       = lavsamplestats@NACOV[[g]],
              dls_a         = estimator_args$dls_a,
              x_idx         = lavsamplestats@x.idx[[g]],
              fixed_x       = lavmodel@fixed.x,
              conditional_x = lavmodel@conditional.x,
              meanstructure = lavmodel@meanstructure
            )
          }
          group_dx <- -1 * crossprod(
            delta[[g]],
            crossprod(wls_v, diff)
          )
        } else if (estimator == "NTRLS") {
          stopifnot(!conditional_x)
          # WLS.V <- lav_samp_gamma_inverse_nt(
          #         m_icov = attr(Sigma.hat[[g]],"inv")[,,drop=FALSE],
          #         m_cov            = Sigma.hat[[g]][,,drop=FALSE],
          #         m_mean           = Mu.hat[[g]],
          #         x_idx          = lavsamplestats@x.idx[[g]],
          #         fixed_x        = fixed.x,
          #         conditional_x  = conditional.x,
          #         meanstructure  = meanstructure,
          #         slopestructure = conditional.x)

          s <- lavsamplestats@cov[[g]]
          sigma_1 <- sigma_hat[[g]]
          sigma_inv <- attr(sigma_1, "inv")
          nvar <- NROW(sigma_1)

          if (meanstructure) {
            mean_1 <- lavsamplestats@mean[[g]]
            mu <- mu_hat[[g]]
            post_sigma_1 <- lav_mat_dup_pre(
              matrix(
                (sigma_inv %*% (s - sigma_1) %*% t(sigma_inv)) %*%
                  (diag(nvar) + (s - sigma_1) %*% sigma_inv) +
                  (sigma_inv %*% tcrossprod(mean_1 - mu) %*% sigma_inv),
                ncol = 1
              )
            )
            post_mu <- as.numeric(2 * sigma_inv %*% (mean_1 - mu))
            post <- c(post_mu, post_sigma_1)
          } else {
            post <- lav_mat_dup_pre(
              matrix((sigma_inv %*% (s - sigma_1) %*% t(sigma_inv)) %*%
                (diag(nvar) + (s - sigma_1) %*% sigma_inv), ncol = 1)
            )
          }

          group_dx <- as.numeric(-1 * crossprod(delta[[g]], post))
        }
      } else if (estimator == "DWLS" || estimator == "ULS") {
        # diagonal weight matrix
        diff <- lavsamplestats@WLS.obs[[g]] - wls_est[[g]]
        group_dx <- -1 * crossprod(
          delta[[g]],
          lavsamplestats@WLS.VD[[g]] * diff
        )
      }

      group_dx <- group_w[g] * group_dx
      if (g == 1) {
        dx <- group_dx
      } else {
        dx <- dx + group_dx
      }
    } # g

    if (type == "free") {
      # *LS Delta has one column per *unconstrained* parameter (nx.unco); with
      # simple equality constraints (ceq.simple, e.g. across-group equal
      # loadings) reduce the gradient to the free parameters (nx.free), exactly
      # as the ML path above. Without this the gradient is too long and breaks
      # the optimizer (parscale length mismatch) for ceq.simple models -- this
      # is what blocked categorical (DWLS) multigroup SAM with across-group
      # measurement constraints.
      if (lavmodel@ceq.simple.only && ceq_simple) {
        dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
      }
    } else {
      # make a GLIST
      dx <- lav_model_x2glist(
        lavmodel = lavmodel, x = dx,
        type = "custom", set_delta = FALSE,
        m_el_idx = m_el_idx,
        x_el_idx = x_el_idx
      )
    }

  # WLS
  # ML + conditional.x
  } else if (estimator %in% c("ML", "catML") && lavmodel@conditional.x &&
    lavdata@nlevels == 1L) {
    if (type != "free") {
      if (is.null(delta)) {
        lav_msg_fixme("Delta should be given if type != free")
      }
      # stop("FIXME: WLS gradient with type != free needs fixing!")
    } else {
      delta <- lav_model_delta(lavmodel = lavmodel, glist = glist)
    }

    for (g in 1:lavmodel@nblocks) {
      # missing data (FIML)?
      if (lavsamplestats@missing.flag) {
        # dlogl with respect to (vec(Beta), vech(res.cov)) -- the same
        # stat order as the conditional.x DELTA rows
        if (!is.null(omega_fixed)) {
          post <- omega_fixed$post[[g]]
        } else {
          post <- lav_model_grad_condx_mi_post(
            yp = lavsamplestats@missing[[g]],
            res_int = mu_hat[[g]], res_slopes = pi0[[g]],
            res_cov = sigma_hat[[g]]
          )
        }
        # the first row of Delta is the group weight (its element of the
        # gradient is set below)
        if (group_w_free) {
          post <- c(0, post)
        }

        # the objective is sum_g (nobs_g/ntotal) * 0.5 * (-2*logl_g/nobs_g
        # - h1_g), so dF/dtheta = -(1/ntotal) * sum_g dlogl_g/dtheta;
        # note: as in the unconditional missing-data path, the 1/ntotal
        # factor is applied here directly and group_w is NOT used (for
        # missing data, the callers -- optimization, hessian -- use
        # group_weight = FALSE)
        group_dx <- as.numeric(
          -1 / lavsamplestats@ntotal * crossprod(delta[[g]], post)
        )

        if (g == 1) {
          dx <- group_dx
        } else {
          dx <- dx + group_dx
        }
        next
      }

      # augmented mean.x + cov.x matrix
      mean_x <- lavsamplestats@mean.x[[g]]
      cov_x <- lavsamplestats@cov.x[[g]]
      c3 <- rbind(
        c(1, mean_x),
        cbind(mean_x, cov_x + tcrossprod(mean_x))
      )

      sigma_1 <- sigma_hat[[g]]
      mu_g <- mu_hat[[g]]
      pi_g <- pi0[[g]]
      sigma_inv <- attr(sigma_1, "inv")
      nvar <- NROW(sigma_1)
      s <- lavsamplestats@res.cov[[g]]

      # beta
      obs <- t(cbind(
        lavsamplestats@res.int[[g]],
        lavsamplestats@res.slopes[[g]]
      ))
      est <- t(cbind(mu_g, pi_g))
      # obs.beta <- c(lavsamplestats@res.int[[g]],
      #              lav_mat_vec(lavsamplestats@res.slopes[[g]]))
      # est.beta <- c(Mu.g,  lav_mat_vec(PI.g))
      # beta.COV <- C3 %x% Sigma.inv

      # a <- t(obs.beta - est.beta)
      # b <- as.matrix(obs.beta - est.beta)
      # K <- lav_mat_com(m = nvar, n = nvar)
      # AB <- (K %x% diag(NROW(C3)*NROW(C3))) %*%
      #          (diag(nvar) %x% lav_mat_vec(C3) %x% diag(nvar))
      # K <- lav_mat_com(m = nvar, n = NROW(C3))
      # AB <- ( diag(NROW(C3)) %x% K %x% diag(nvar) ) %*%
      #        (lav_mat_vec(C3) %x% diag( nvar * nvar) )

      # POST.beta <- 2 *  beta.COV %*% (obs.beta - est.beta)
      d_beta <- c3 %*% (obs - est) %*% sigma_inv
      # NOTE: the vecr here, unlike lav_mvreg_dlogl_beta
      #       this is because DELTA has used vec(t(BETA)),
      #       instead of vec(BETA)
      # POST.beta <- 2 * lav_mat_vecr(d.BETA)
      # NOT any longer, since 0.6-1!!!
      post_beta <- 2 * lav_mat_vec(d_beta)

      # POST.sigma1 <- lav_mat_dup_pre(
      #        (Sigma.inv %x% Sigma.inv)  %*% t(AB)  %*% (t(a) %x% b) )

      # Sigma
      # POST.sigma2 <- lav_mat_dup_pre(
      #                 matrix( lav_mat_vec(
      #          Sigma.inv %*% (S - Sigma) %*% t(Sigma.inv)), ncol = 1L))
      w_tilde <- s + t(obs - est) %*% c3 %*% (obs - est)
      d_sigma <- (sigma_inv - sigma_inv %*% w_tilde %*% sigma_inv)
      d_vech_sigma <- as.numeric(lav_mat_dup_pre(
        as.matrix(lav_mat_vec(d_sigma))
      ))
      post_sigma <- -1 * d_vech_sigma

      # POST <- c(POST.beta, POST.sigma1 + POST.sigma2)
      post <- c(post_beta, post_sigma)
      # the first row of Delta is the group weight (its element of the
      # gradient is set below)
      if (group_w_free) {
        post <- c(0, post)
      }

      group_dx <- as.numeric(-1 * crossprod(delta[[g]], post))

      # because we still use obj/2, we need to divide by 2!
      group_dx <- group_dx / 2 # fixed in 0.6-1

      group_dx <- group_w[g] * group_dx
      if (g == 1) {
        dx <- group_dx
      } else {
        dx <- dx + group_dx
      }
    } # g

    if (type == "free") {
      # simple equality constraints (ceq.simple): Delta has nx.unco
      # columns; pack the gradient (as in the other branches), otherwise
      # it is too long and breaks the optimizer
      if (lavmodel@ceq.simple.only && ceq_simple) {
        dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
      }
    } else {
      # make a GLIST
      dx <- lav_model_x2glist(
        lavmodel = lavmodel, x = dx,
        type = "custom", set_delta = FALSE,
        m_el_idx = m_el_idx,
        x_el_idx = x_el_idx
      )
    }

  # ML + conditional.x
  } else if (estimator == "ML" && lavdata@nlevels > 1L) {
    if (type != "free") {
      lav_msg_fixme("type != free in lav_model_grad for
                    estimator ML for nlevels > 1")
    } else {
      delta <- lav_model_delta(lavmodel = lavmodel, glist = glist)
    }

    # for each upper-level group....
    for (g in 1:lavmodel@ngroups) {
      if (!lavsamplestats@missing.flag) { # complete data
        if (lavmodel@conditional.x) {
          dx_1 <- lav_mvreg_cl_dlogl_2l_samp(
            ylp = lavsamplestats@YLp[[g]],
            lp = lavdata@Lp[[g]],
            res_sigma_w = sigma_hat[[(g - 1) * 2 + 1]],
            res_int_w = mu_hat[[(g - 1) * 2 + 1]],
            res_pi_w = pi0[[(g - 1) * 2 + 1]],
            res_sigma_b = sigma_hat[[(g - 1) * 2 + 2]],
            res_int_b = mu_hat[[(g - 1) * 2 + 2]],
            res_pi_b = pi0[[(g - 1) * 2 + 2]],
            sinv_method = "eigen"
          )
          # reorder from the kernel statistic order to the Delta row order
          perm <- lav_mvreg_cl_stat_perm(
            res_int_w = mu_hat[[(g - 1) * 2 + 1]],
            res_pi_w = pi0[[(g - 1) * 2 + 1]],
            res_int_b = mu_hat[[(g - 1) * 2 + 2]],
            res_pi_b = pi0[[(g - 1) * 2 + 2]]
          )
          dx_1 <- dx_1[perm]
        } else {
          dx_1 <- lav_mvn_cl_dlogl_2l_samp(
            ylp = lavsamplestats@YLp[[g]],
            lp = lavdata@Lp[[g]],
            mu_w = mu_hat[[(g - 1) * 2 + 1]],
            sigma_w = sigma_hat[[(g - 1) * 2 + 1]],
            mu_b = mu_hat[[(g - 1) * 2 + 2]],
            sigma_b = sigma_hat[[(g - 1) * 2 + 2]],
            sinv_method = "eigen"
          )
        }
      } else {
        # missing data
        if (lavmodel@conditional.x) {
          lav_msg_stop(gettext("gradient for twolevel + conditional_x + fiml
                  is not ready; use optim_gradient = \"numerical\""))
        } else {
          dx_1 <- lav_mvn_cl_mi_dlogl_2l_samp(
            y1 = lavdata@X[[g]],
            y2 = lavsamplestats@YLp[[g]][[2]]$Y2,
            lp = lavdata@Lp[[g]],
            mp = lavdata@Mp[[g]],
            mu_w = mu_hat[[(g - 1) * 2 + 1]],
            sigma_w = sigma_hat[[(g - 1) * 2 + 1]],
            mu_b = mu_hat[[(g - 1) * 2 + 2]],
            sigma_b = sigma_hat[[(g - 1) * 2 + 2]],
            sinv_method = "eigen"
          )
        }
      }

      group_dx <- as.numeric(dx_1 %*% delta[[g]])

      # group weights (if any)
      group_dx <- group_w[g] * group_dx
      if (g == 1) {
        dx <- group_dx
      } else {
        dx <- dx + group_dx
      }
    } # g

    # divide by 2 * N
    dx <- dx / (2 * lavsamplestats@ntotal)

    # Delta has one column per *unconstrained* parameter (nx.unco); with
    # simple equality constraints (ceq.simple, e.g. across-level/across-group
    # equal loadings) reduce the gradient to the free parameters (nx.free),
    # exactly as the single-level paths above. Without this the gradient is too
    # long and breaks the optimizer (parscale length mismatch) for ceq.simple
    # multilevel models.
    if (lavmodel@ceq.simple.only && ceq_simple) {
      dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
    }

  # cat("dx1 (numerical) = \n"); print( zapsmall(dx1) )
  # cat("dx  (analytic)  = \n"); print( zapsmall(dx ) )
  # ML + two-level
  } else if (estimator == "PML" || estimator == "FML" ||
    estimator == "MML") {
    if (type != "free") {
      lav_msg_fixme("type != free in lav_model_grad for estimator PML")
    } else {
      delta <- lav_model_delta(lavmodel = lavmodel, glist = glist)
    }

    for (g in 1:lavmodel@nblocks) {
      # print(GLIST)
      # print(lav_model_get_parameters(lavmodel = lavmodel, glist = GLIST))
      # print(Sigma.hat[[g]])
      # print(TH[[g]])
      # cat("*****\n")

      # compute partial derivative of logLik with respect to
      # thresholds/means, slopes, variances, correlations
      if (estimator == "PML") {
        if (lavdata@nlevels > 1L) {
          lav_msg_stop(gettext(
            "PL gradient + multilevel not implemented;
            try optim_gradient = \"numerical\""))
        } else if (conditional_x) {
          d1 <- lav_pml_dploglik_dimplied(
            sigma_hat = sigma_hat[[g]],
            mu_hat = mu_hat[[g]],
            th = th[[g]],
            th_idx = th_idx[[g]],
            num_idx = num_idx[[g]],
            x = lavdata@X[[g]],
            lavcache = lavcache[[g]],
            exo = lavdata@eXo[[g]],
            wt = lavdata@weights[[g]],
            pi0 = pi0[[g]],
            missing = lavdata@missing
          )
        } else {
          d1 <- lav_pml_dploglik_dimplied(
            sigma_hat = sigma_hat[[g]],
            mu_hat = mu_hat[[g]],
            th = th[[g]],
            th_idx = th_idx[[g]],
            num_idx = num_idx[[g]],
            x = lavdata@X[[g]],
            lavcache = lavcache[[g]],
            exo = NULL,
            wt = lavdata@weights[[g]],
            pi0 = NULL,
            missing = lavdata@missing
          )
        } # not conditional.x

        # chain rule (fmin)
        group_dx <-
          as.numeric(t(d1) %*% delta[[g]])
    # PML
    } else if (estimator == "FML") {
        d1 <- lav_pml_fml_dploglik_dimplied(
          sigma_hat = sigma_hat[[g]],
          th = th[[g]],
          th_idx = th_idx[[g]],
          num_idx = num_idx[[g]],
          x = lavdata@X[[g]],
          lavcache = lavcache[[g]]
        )

        # chain rule (fmin)
        group_dx <-
          as.numeric(t(d1) %*% delta[[g]]) / lavsamplestats@nobs[[g]]
      } else if (estimator == "MML") {
        group_dx <-
          lav_model_grad_mml(
            lavmodel = lavmodel,
            glist = glist,
            mm_theta = mm_theta[[g]],
            th = th[[g]],
            group = g,
            lavdata = lavdata,
            sample_mean = lavsamplestats@mean[[g]],
            sample_mean_x = lavsamplestats@mean.x[[g]],
            lavcache = lavcache
          )
      }

      # group weights (if any)
      # note (fixed July 2026): NOT for PML. The PML objective is the plain
      # SUM of the group objectives (each -logPL_g already carries its own
      # N_g; see lav_model_objective(): "no weighting needed!"), so the
      # gradient must be the plain sum of the (total) group gradients as
      # well. The n_g/N weighting made the analytic gradient inconsistent
      # with the objective for multigroup PML and -- through the
      # hessian-based information -- inflated all multigroup PML standard
      # errors by a factor sqrt(N/n_g). Single-group fits are unaffected
      # (group_w = 1). The same holds for MML.
      if (!estimator %in% c("PML", "MML")) {
        group_dx <- group_w[g] * group_dx
      }
      if (g == 1) {
        dx <- group_dx
      } else {
        dx <- dx + group_dx
      }
    } # g

    # simple equality constraints (ceq.simple): Delta has nx.unco columns;
    # pack the gradient (as in the other branches), otherwise it is too long
    # and breaks the optimizer
    if (lavmodel@ceq.simple.only && ceq_simple &&
        length(dx) == nrow(lavmodel@ceq.simple.K)) {
      dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
    }
  } else {
    lav_msg_stop(gettext(
      "no analytical gradient available for estimator"), estimator)
  }


  # group.w.free for ML
  if (lavmodel@group.w.free &&
    estimator %in% c("ML", "MML", "FML", "PML", "REML", "catML")) {
    # est.prop <- unlist( lav_model_gw(lavmodel = lavmodel, GLIST = GLIST) )
    # obs.prop <- unlist(lavsamplestats@group.w)
    # FIXME: G2 based -- ML and friends only!!
    # dx.GW <- - (obs.prop - est.prop)

    # poisson version
    est_freq <- exp(unlist(lav_model_gw(lavmodel = lavmodel, glist = glist)))
    obs_freq <- unlist(lavsamplestats@group.w) * lavsamplestats@ntotal
    dx_gw <- -(obs_freq - est_freq)
    # divide by N (to be consistent with the rest of lavaan)
    dx_gw <- dx_gw / lavsamplestats@ntotal

    # remove last element (fixed LAST group to zero)
    # dx.GW <- dx.GW[-length(dx.GW)]

    # fill in in dx
    gw_mat_idx <- which(names(lavmodel@GLIST) == "gw")
    if (lavmodel@ceq.simple.only && !ceq_simple) {
      # the gradient is not packed: use the 'unco' positions
      gw_x_idx <- unlist(lavmodel@x.unco.idx[gw_mat_idx])
    } else {
      gw_x_idx <- unlist(lavmodel@x.free.idx[gw_mat_idx])
    }
    dx[gw_x_idx] <- dx_gw
  }

  # dx is 1xnpar matrix of LIST (type != "free")
  if (is.matrix(dx)) {
    dx <- as.numeric(dx)
  }

  dx
}

# for testing purposes only
lav_model_delta_numerical <- function(lavmodel = NULL, glist = NULL, g = 1L) {

  # state or final?
  if (is.null(glist)) glist <- lavmodel@GLIST

  compute_moments <- function(x) {
    glist <- lav_model_x2glist(lavmodel = lavmodel, x = x, type = "free")
    sigma_hat <- lav_model_sigma(lavmodel = lavmodel, glist = glist)
    s_vec <- lav_mat_vech(sigma_hat[[g]])
    if (lavmodel@meanstructure) {
      mu_hat <- lav_model_mu(lavmodel = lavmodel, glist = glist)
      out <- c(mu_hat[[g]], s_vec)
    } else {
      out <- s_vec
    }
    out
  }

  x <- lav_model_get_parameters(lavmodel = lavmodel,
                                glist = glist, type = "free")
  delta <- lav_func_jacobian_complex(func = compute_moments, x = x)

  delta
}


lav_model_ddelta_dx <- function(lavmodel = NULL, glist = NULL,
   target = "lambda", ceq_simple = FALSE) {
  # state or final?
  if (is.null(glist)) glist <- lavmodel@GLIST

  representation <- lavmodel@representation
  nmat <- lavmodel@nmat
  nblocks <- lavmodel@nblocks
  th_idx <- lavmodel@th.idx

  # number of columns in DELTA + m.el.idx/x.el.idx
  type <- "free"
  # if(type == "free") {
  if (lavmodel@ceq.simple.only) {
    n_col <- lavmodel@nx.unco
  } else {
    n_col <- lavmodel@nx.free
  }
  m_el_idx <- x_el_idx <- vector("list", length = length(glist))
  for (mm in seq_along(glist)) {
    m_el_idx[[mm]] <- lavmodel@m.free.idx[[mm]]
    if (lavmodel@ceq.simple.only) {
      x_el_idx[[mm]] <- lavmodel@x.unco.idx[[mm]]
    } else {
      x_el_idx[[mm]] <- lavmodel@x.free.idx[[mm]]
    }
    # handle symmetric matrices
    if (lavmodel@isSymmetric[mm]) {
      # since we use 'x.free.idx', only symmetric elements
      # are duplicated (not the equal ones, only in x.free.free)
      dix <- duplicated(x_el_idx[[mm]])
      if (any(dix)) {
        m_el_idx[[mm]] <- m_el_idx[[mm]][!dix]
        x_el_idx[[mm]] <- x_el_idx[[mm]][!dix]
      }
    }
  }
  # } else {
  #    n_col <- sum(unlist(lapply(x.el.idx, function(x) length(unique(x)))))
  # }

  # compute Delta per group
  delta <- vector("list", length = nblocks)
  for (g in 1:nblocks) {
    mm_in_group <- 1:nmat[g] + cumsum(c(0, nmat))[g]
    delta_group <- NULL
    for (mm in mm_in_group) {
      mname <- names(lavmodel@GLIST)[mm]

      # skip empty ones
      if (!length(m_el_idx[[mm]])) next

      # get Delta columns for this model matrix
      if (representation == "LISREL") {
        if (target == "lambda") {
         mm_delta <- lav_lisrel_dlambda_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "th") {
          mm_delta <- lav_lisrel_dth_dx(
             mlist = glist[mm_in_group], m = mname, th_idx = th_idx[[g]],
            idx = m_el_idx[[mm]],
            delta = TRUE
          )
        } else if (target == "mu") {
          mm_delta <- lav_lisrel_dmu_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "nu") {
          mm_delta <- lav_lisrel_dnu_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "tau") {
          mm_delta <- lav_lisrel_dtau_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "theta") {
          mm_delta <- lav_lisrel_dtheta_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "gamma") {
          mm_delta <- lav_lisrel_dgamma_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "beta") {
          mm_delta <- lav_lisrel_dbeta_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "alpha") {
          mm_delta <- lav_lisrel_dalpha_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "psi") {
          mm_delta <- lav_lisrel_dpsi_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]]
          )
        } else if (target == "sigma") {
          mm_delta <- lav_lisrel_dsigma_dx(
            mlist = glist[mm_in_group],
            m = mname,
            idx = m_el_idx[[mm]],
            delta = TRUE
          )
        } else {
          lav_msg_stop(gettextf("target %s not implemented yet", target))
        }

        # initialize?
        if (is.null(delta_group)) {
          delta_group <- matrix(0, nrow = nrow(mm_delta), ncol = n_col)
        }
        delta_group[, x_el_idx[[mm]]] <- mm_delta
      }
    } # mm

    if (type == "free" && ceq_simple && lavmodel@ceq.simple.only) {
      delta_group <- delta_group %*% lavmodel@ceq.simple.K
    }

    delta[[g]] <- delta_group
  } # g

  delta
}


# Compute the Delta matrix: Jacobian of the model-implied moments wrt the
# free parameters, per block.
#
# Supported:
#   - LISREL representation, full surface: continuous + categorical +
#     correlation, conditional.x on/off, parameterization "delta" or
#     "theta", composites, group.w.free. Both the standard "free" indexing
#     and caller-supplied m.el.idx./x.el.idx. (e.g. lav_pml_test_plrt(),
#     modindices()) are handled.
#   - RAM representation, classical mean- and covariance structures only.
#     RAM with categorical / correlation / conditional.x / composites is
#     not supported and produces an error.
#
# This is the housekeeping wrapper: it loops over blocks, extracts the
# block-specific MLIST and free-element indices, and dispatches the actual
# computation to the representation-specific worker.
#
# Two-level models (continuous): 'mean folding' (fold_means = TRUE,
# the default). For the variables that are shared by both levels, only
# the SUM of the within-level and the between-level mean is identified;
# all the (observed-data) statistics in the space of the unrestricted
# moments -- the cluster-wise scores, the (expected, observed and
# first-order) h1 information matrices -- therefore follow the convention
# that this sum is stored in the between-level mean, while the row
# (and column) of the within-level mean is zero. The Jacobian must follow
# the same convention: the rows of the within-level means of the shared
# variables are ADDED to the rows of their between-level means, and are
# then set to zero. This matters as soon as the within-level mean of a
# shared variable is a function of the model parameters (for example, if
# it is regressed on a within-level covariate with a nonzero mean): the
# unfolded Jacobian would then lose that part of the scores (wrong
# 'meat' for the robust standard errors and the scaled test statistics).
# The ML gradient is not affected (it gives the same value to both rows).
# For the least-squares estimators, lav_model_wls_est() must follow the
# same convention.
# Use fold_means = FALSE for the 'complete-data' representation, where
# the within and between parts are distinct (EM, Louis's method).
lav_model_delta <- function(lavmodel = NULL, glist = NULL,
                            m_el_idx = NULL, x_el_idx = NULL,
                            ceq_simple = FALSE, fold_means = TRUE) {

  # two-level + categorical: custom standardized Jacobian, stacked per
  # group (see lav_model_wls_2l_cat.R); 'free' parameters only
  if (lavmodel@multilevel && lavmodel@categorical &&
    is.null(m_el_idx)) {
    return(lav_m07_delta(lavmodel = lavmodel, glist = glist))
  }

  representation <- lavmodel@representation
  if (representation == "RAM") {
    if (lavmodel@conditional.x || lavmodel@categorical ||
        lavmodel@correlation   || lavmodel@composites) {
      lav_msg_stop(gettext(
        "lav_model_delta(): RAM representation does not support
         conditional_x, categorical, correlation, or composites."))
    }
  } else if (representation != "LISREL") {
    lav_msg_stop(gettextf(
      "lav_model_delta(): representation %s not supported.",
      representation))
  }

  # state or final?
  if (is.null(glist)) {
    glist_1 <- lavmodel@GLIST
  } else {
    glist_1 <- glist
  }

  # which (model element, x column) lists do we use?
  #  - 'free' (default): use lavmodel@m.free.idx + x.free.idx (or x.unco.idx
  #     when ceq.simple.only); n_col = nx.free (or nx.unco). The worker writes
  #     Delta with nx.unco columns when ceq.simple.only; the caller maps to
  #     nx.free via ceq.simple.K.
  #  - 'custom': caller passes m.el.idx./x.el.idx. directly (e.g. modindices
  #     after lav_object_extended()); n_col = max column index.
  use_custom <- !is.null(m_el_idx) || !is.null(x_el_idx)
  if (use_custom) {
    m_idx <- m_el_idx
    x_idx <- x_el_idx
    nx    <- max(unlist(x_idx), 0L)
  } else if (lavmodel@ceq.simple.only) {
    m_idx <- lavmodel@m.free.idx
    x_idx <- lavmodel@x.unco.idx
    nx    <- lavmodel@nx.unco
  } else {
    m_idx <- lavmodel@m.free.idx
    x_idx <- lavmodel@x.free.idx
    nx    <- lavmodel@nx.free
  }

  delta <- vector("list", length = lavmodel@nblocks)
  for (b in seq_len(lavmodel@nblocks)) {
    mm_in_group <-
      seq_len(lavmodel@nmat[b]) + cumsum(c(0, lavmodel@nmat))[b]

    if (representation == "LISREL") {
      delta[[b]] <- lav_lisrel_dimplied_dx(
        mlist            = glist_1[mm_in_group],
        m_free_idx       = m_idx[mm_in_group],
        x_free_idx       = x_idx[mm_in_group],
        nx_free          = nx,
        meanstructure    = lavmodel@meanstructure,
        categorical      = lavmodel@categorical,
        correlation      = lavmodel@correlation,
        conditional_x    = lavmodel@conditional.x,
        num_idx          = lavmodel@num.idx[[b]],
        th_idx           = lavmodel@th.idx[[b]],
        group_w_free     = lavmodel@group.w.free,
        parameterization = lavmodel@parameterization,
        ov_y_dummy_ov_idx = if (length(lavmodel@ov.y.dummy.ov.idx) >= b) {
          lavmodel@ov.y.dummy.ov.idx[[b]]
        } else {
          integer(0L)
        },
        ov_y_dummy_lv_idx = if (length(lavmodel@ov.y.dummy.lv.idx) >= b) {
          lavmodel@ov.y.dummy.lv.idx[[b]]
        } else {
          integer(0L)
        }
      )
    } else { # RAM
      delta[[b]] <- lav_ram_dimplied_dx(
        mlist         = glist_1[mm_in_group],
        m_free_idx    = m_idx[mm_in_group],
        x_free_idx    = x_idx[mm_in_group],
        nx_free       = nx,
        meanstructure = lavmodel@meanstructure,
        group_w_free  = lavmodel@group.w.free
      )
    }
  }

  # if multilevel, rbind levels within group
  if (lavmodel@multilevel) {
    delta_tmp <- vector("list", length = lavmodel@ngroups)
    for (g in 1:lavmodel@ngroups) {
      delta_w <- delta[[(g - 1) * 2 + 1]]
      delta_b <- delta[[(g - 1) * 2 + 2]]
      if (fold_means) {
        fold <- lav_model_delta_fold_idx(lavmodel = lavmodel, g = g,
          nrow_w = nrow(delta_w), nrow_b = nrow(delta_b))
        if (length(fold$w_idx) > 0L) {
          delta_b[fold$b_idx, ] <- delta_b[fold$b_idx, , drop = FALSE] +
            delta_w[fold$w_idx, , drop = FALSE]
          delta_w[fold$w_idx, ] <- 0
        }
      }
      delta_tmp[[g]] <- rbind(delta_w, delta_b)
    }
    delta <- delta_tmp
  }

  delta
}

# two-level models: the rows of Delta that contain the within-level means
# (w_idx) and the between-level means (b_idx) of the variables that are
# shared by both levels (see lav_model_delta); empty if the mean folding
# does not apply
#
# if conditional.x = TRUE, the Jacobian is in the conditional statistic
# space, with the rows vecr(cbind(res.int, res.slopes)), vech(res.cov) per
# level; the same convention is used for the intercepts: the within-level
# intercept of a shared variable is a function of the model parameters if
# the variable depends on a covariate that is part of both levels (which
# has a nonzero, fixed, within-level intercept if it is regressed on the
# other covariates of the within level)
#
# cond2uncond = TRUE returns the indices that are needed to fold the
# unconditional counterpart (see lav_model_delta_cond2uncond): the
# variables are then ordered as [y, x] per level, so that the positions of
# the (shared) y variables are the same as in the conditional representation
lav_model_delta_fold_idx <- function(lavmodel = NULL, g = 1L,
                                     nrow_w = 0L, nrow_b = 0L,
                                     cond2uncond = FALSE) {
  empty <- list(w_idx = integer(0L), b_idx = integer(0L))
  if (!lavmodel@multilevel || !lavmodel@meanstructure ||
      lavmodel@categorical || lavmodel@group.w.free || lavmodel@correlation) {
    return(empty)
  }

  # observed variable names per level: rownames of the lambda matrices
  ov_names <- vector("list", 2L)
  for (l in 1:2) {
    b <- (g - 1L) * 2L + l
    mm_in_block <- seq_len(lavmodel@nmat[b]) +
      cumsum(c(0L, lavmodel@nmat))[b]
    lambda_idx <- mm_in_block[names(lavmodel@GLIST)[mm_in_block] == "lambda"]
    if (length(lambda_idx) != 1L) {
      return(empty)
    }
    ov_names[[l]] <- lavmodel@dimNames[[lambda_idx]][[1L]]
  }
  p_w <- length(ov_names[[1L]])
  p_b <- length(ov_names[[2L]])
  # sanity check: means first, followed by vech(Sigma)
  if (is.null(ov_names[[1L]]) || is.null(ov_names[[2L]])) {
    return(empty)
  }
  # (conditional.x: the intercepts and slopes of each variable)
  nexo <- c(0L, 0L)
  if (lavmodel@conditional.x && !cond2uncond) {
    nexo <- lavmodel@nexo[(g - 1L) * 2L + 1:2]
  }
  if (!cond2uncond &&
      (nrow_w != p_w * (1L + nexo[1L]) + p_w * (p_w + 1L) / 2L ||
       nrow_b != p_b * (1L + nexo[2L]) + p_b * (p_b + 1L) / 2L)) {
    return(empty)
  }

  shared <- ov_names[[1L]][ov_names[[1L]] %in% ov_names[[2L]]]
  list(
    w_idx = (match(shared, ov_names[[1L]]) - 1L) * (1L + nexo[1L]) + 1L,
    b_idx = (match(shared, ov_names[[2L]]) - 1L) * (1L + nexo[2L]) + 1L
  )
}



# conditional.x = TRUE + missing = "ml" (single-level): the gradient of the
# loglikelihood (of a single group) with respect to the model-implied
# statistics (vec(Beta), vech(res.cov)), in the order of the rows of Delta;
# res_cov must have an "inv" attribute (lav_model_sigma(extra = TRUE))
lav_model_grad_condx_mi_post <- function(yp = NULL,
                                         res_int = NULL,
                                         res_slopes = NULL,
                                         res_cov = NULL) {
  res_cov_inv <- attr(res_cov, "inv")
  c(
    lav_mvreg_mi_dlogl_dbeta_samp(
      yp = yp, res_int = res_int, res_slopes = res_slopes,
      res_cov = res_cov, res_cov_inv = res_cov_inv
    ),
    lav_mvreg_mi_dlogl_dvechrescov_samp(
      yp = yp, res_int = res_int, res_slopes = res_slopes,
      res_cov = res_cov, res_cov_inv = res_cov_inv
    )
  )
}

lav_model_omega <- function(sigma_hat = NULL, mu_hat = NULL,
                         lavsamplestats = NULL, estimator = "ML",
                         estimator_args = list(),
                         meanstructure = FALSE, conditional_x = FALSE,
             correlation = FALSE, num_idx = NULL) {
  # nblocks
  nblocks <- length(sigma_hat)

  omega <- vector("list", length = nblocks)
  omega_mu <- vector("list", length = nblocks)

  for (g in 1:nblocks) {
    # ML
    if (estimator %in% c("ML", "REML", "catML")) {
      if (attr(sigma_hat[[g]], "po") == FALSE) {
        # FIXME: WHAT IS THE BEST THING TO DO HERE??
        # CURRENTLY: stop
        lav_msg_warn(gettext(
          "lav_model_grad: Sigma.hat is not positive definite\n"))
        sigma_hat_inv <- MASS::ginv(sigma_hat[[g]])
      } else {
        sigma_hat_inv <- attr(sigma_hat[[g]], "inv")
      }

      if (!lavsamplestats@missing.flag) { # complete data
        if (meanstructure) {
          if (conditional_x) {
            diff <- lavsamplestats@res.int[[g]] - mu_hat[[g]]
            w_tilde <- lavsamplestats@res.cov[[g]] + tcrossprod(diff)
          } else {
            diff <- lavsamplestats@mean[[g]] - mu_hat[[g]]
            w_tilde <- lavsamplestats@cov[[g]] + tcrossprod(diff)
          }
          # Browne 1995 eq 4.55
          omega_mu[[g]] <- t(t(diff) %*% sigma_hat_inv)
          omega[[g]] <-
            (sigma_hat_inv %*% (w_tilde - sigma_hat[[g]]) %*%
              sigma_hat_inv)
        } else {
          if (conditional_x) {
            w_tilde <- lavsamplestats@res.cov[[g]]
          } else {
            w_tilde <- lavsamplestats@cov[[g]]
          }
          omega[[g]] <-
            (sigma_hat_inv %*% (w_tilde - sigma_hat[[g]]) %*%
              sigma_hat_inv)
        }
      } else { # missing data
        m <- lavsamplestats@missing[[g]]

        nvar <- ncol(lavsamplestats@cov[[g]])
        omega_1 <- matrix(0, nvar, nvar)
        omega_mu_1 <- matrix(0, nvar, 1)

        for (p in seq_along(m)) {
          sx <- m[[p]][["SY"]]
          mx <- m[[p]][["MY"]]
          nobs <- m[[p]][["freq"]]
          var_idx <- m[[p]][["var.idx"]]

          sigma_inv <- try(chol2inv(chol(
                          sigma_hat[[g]][var_idx, var_idx, drop = FALSE])),
                          silent = TRUE)
          if (inherits(sigma_inv, "try-error")) {
            sigma_inv <- MASS::ginv(
                          sigma_hat[[g]][var_idx, var_idx, drop = FALSE])
          }
          mu <- mu_hat[[g]][var_idx]
          w_tilde <- sx + tcrossprod(mx - mu)

          omega_mu_1[var_idx, 1] <-
            (omega_mu_1[var_idx, 1] + nobs / lavsamplestats@ntotal *
              t(t(mx - mu) %*% sigma_inv))

          omega_1[var_idx, var_idx] <-
            (omega_1[var_idx, var_idx] + nobs / lavsamplestats@ntotal *
              (sigma_inv %*%
                (w_tilde - sigma_hat[[g]][var_idx, var_idx, drop = FALSE]) %*%
                sigma_inv))
        }
        omega_mu[[g]] <- omega_mu_1
        omega[[g]] <- omega_1
      } # missing

      # GLS
    } else if (estimator == "GLS") {
      # rides the same 'POST' convention as ML; the caller weights each
      # group by (nobs - 1)/ntotal (see group_w in lav_model_grad), so
      # omega itself is the unweighted S.inv (S - Sigma) S.inv
      w_inv <- lavsamplestats@icov[[g]]
      m_w <- lavsamplestats@cov[[g]]
      omega[[g]] <- w_inv %*% (m_w - sigma_hat[[g]]) %*% w_inv
      if (meanstructure) {
        diff <- as.matrix(lavsamplestats@mean[[g]] - mu_hat[[g]])
        omega_mu[[g]] <- w_inv %*% diff
        if (isTRUE(estimator_args$gls.v11.mplus)) {
          # V11 was rescaled by n/(n-1) (see lav_samp_from_data)
          omega_mu[[g]] <- omega_mu[[g]] * lavsamplestats@nobs[[g]] /
            (lavsamplestats@nobs[[g]] - 1)
        }
      }

      # ULS
    } else if (estimator == "ULS") {
      # identity weight matrix: the 'POST' convention requires
      # 0.5 t(D) vec(omega) == vech(S - Sigma), so double the diagonal
      omega[[g]] <- lavsamplestats@cov[[g]] - sigma_hat[[g]]
      diag(omega[[g]]) <- 2 * diag(omega[[g]])
      if (meanstructure) {
        omega_mu[[g]] <- as.matrix(
          lavsamplestats@mean[[g]] - mu_hat[[g]])
      }

      # DWLS (continuous)
    } else if (estimator == "DWLS") {
      # diagonal weight matrix (the @WLS.VD vector): the 'POST'
      # convention requires 0.5 t(D) vec(omega) == WLS.VD * vech(S -
      # Sigma), so weight the residuals elementwise and double the
      # diagonal; this also reproduces the structural zero weights of
      # the x/x combinations when fixed.x = TRUE
      vd <- lavsamplestats@WLS.VD[[g]]
      nvar <- NCOL(sigma_hat[[g]])
      if (meanstructure) {
        vd_mean <- vd[seq_len(nvar)]
        vd_cov <- vd[-seq_len(nvar)]
      } else {
        vd_cov <- vd
      }
      omega[[g]] <- lav_mat_vech_rev(vd_cov) *
        (lavsamplestats@cov[[g]] - sigma_hat[[g]])
      diag(omega[[g]]) <- 2 * diag(omega[[g]])
      if (meanstructure) {
        omega_mu[[g]] <- as.matrix(
          vd_mean * (lavsamplestats@mean[[g]] - mu_hat[[g]]))
      }
    }

    # new in 0.6-18
    # the diagonal of omega is the gradient wrt the (fixed) unit variances;
    # zero it out for the correlation variables only. For a 'partial'
    # correlation structure, num_idx holds the non-correlation variables
    # (which keep a free residual variance), so we zero the complement.
    if (correlation) {
      ni <- num_idx[[g]]
      if (length(ni) > 0L) {
        cor_idx <- seq_len(nrow(omega[[g]]))[-ni]
      } else {
        cor_idx <- seq_len(nrow(omega[[g]]))
      }
      diag(omega[[g]])[cor_idx] <- 0
    }
  } # g

  if (meanstructure) attr(omega, "mu") <- omega_mu

  omega
}

lav_model_grad_dd <- function(lavmodel, g_list = NULL, group = 1L) {
  if (is.null(g_list)) g_list <- lavmodel@GLIST

  #### FIX th + mu!!!!!
  delta_lambda <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "lambda")[[group]]
  delta_tau <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "tau")[[group]]
  delta_nu <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "nu")[[group]]
  delta_theta <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "theta")[[group]]
  delta_beta <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "beta")[[group]]
  delta_psi <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "psi")[[group]]
  delta_alpha <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "alpha")[[group]]
  delta_gamma <-
    lav_model_ddelta_dx(lavmodel, glist = g_list, target = "gamma")[[group]]

  ov_y_dummy_ov_idx <- lavmodel@ov.y.dummy.ov.idx[[group]]
  ov_x_dummy_ov_idx <- lavmodel@ov.x.dummy.ov.idx[[group]]
  ov_y_dummy_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[group]]
  ov_x_dummy_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[group]]
  ov_dummy_idx <- c(ov_y_dummy_ov_idx, ov_x_dummy_ov_idx)
  lv_dummy_idx <- c(ov_y_dummy_lv_idx, ov_x_dummy_lv_idx)
  num_idx <- lavmodel@num.idx[[group]]

  # fix Delta's...
  mm_in_group <- 1:lavmodel@nmat[group] + cumsum(c(0, lavmodel@nmat))[group]
  m_list <- g_list[mm_in_group]

  dd <- list()
  nvar <- lavmodel@nvar[group]
  nfac <- ncol(m_list$lambda) - length(lv_dummy_idx)

  # dd$theta
  theta_idx <- lav_mat_diagh_idx(nvar)
  dd$theta <- delta_theta[theta_idx, , drop = FALSE]
  if (length(ov_dummy_idx) > 0L) {
    psi_idx <- lav_mat_diagh_idx(ncol(m_list$psi))[lv_dummy_idx]
    dd$theta[ov_dummy_idx, ] <- delta_psi[psi_idx, , drop = FALSE]
  }
  # num only? FIXME or just all of them?
  dd$theta <- dd$theta[num_idx, , drop = FALSE]

  # dd$nu
  dd$nu <- delta_nu
  if (length(ov_dummy_idx) > 0L) {
    dd$nu[ov_dummy_idx, ] <- delta_alpha[lv_dummy_idx, ]
  }
  dd$nu <- dd$nu[num_idx, , drop = FALSE] # needed?

  # dd$lambda
  nr <- nvar
  nc <- nfac
  lambda_idx <- nr * ((1:nc) - 1L) + rep(1:nvar, each = nc)
  dd$lambda <- delta_lambda[lambda_idx, , drop = FALSE]
  if (length(ov_dummy_idx) > 0L) {
    nr <- nrow(m_list$beta)
    nc <- nfac # only the first 1:nfac columns
    # beta_idx <- rep(nr*((1:nc) - 1L), each=length(lv_dummy_idx)) +
    #                                 rep(lv_dummy_idx, times=nc) ## FIXME
    beta_idx <- rep(nr * ((1:nc) - 1L),
           times = length(lv_dummy_idx)) + rep(lv_dummy_idx, each = nc)

    # l_idx <- inr*((1:nc) - 1L) + rep(ov_dummy_idx, each=nc) ## FIXME
    # l_idx <- rep(nr*((1:nc) - 1L), each=length(ov_dummy_idx)) +
    #                                rep(ov_dummy_idx, times=nc)
    l_idx <- rep(nr * ((1:nc) - 1L),
                times = length(ov_dummy_idx)) + rep(ov_dummy_idx, each = nc)
    dd$lambda[match(l_idx, lambda_idx), ] <-
                delta_beta[beta_idx, , drop = FALSE]
  }

  # dd$KAPPA
  dd$kappa <- delta_gamma
  if (length(ov_dummy_idx) > 0L) {
    nr <- nrow(m_list$gamma)
    nc <- ncol(m_list$gamma)
    kappa_idx <- nr * ((1:nc) - 1L) + rep(lv_dummy_idx, each = nc)
    dd$kappa <- dd$kappa[kappa_idx, , drop = FALSE]
  }

  # dd$GAMMA
  if (!is.null(m_list$gamma)) {
    nr <- nrow(m_list$gamma)
    nc <- ncol(m_list$gamma)
    lv_idx <- 1:nfac
    # MUST BE ROWWISE!
    gamma_idx <- rep(nr * ((1:nc) - 1L),
                 times = length(lv_idx)) + rep(lv_idx, each = nc)
    dd$gamma <- delta_gamma[gamma_idx, , drop = FALSE]
  }

  # dd$BETA
  if (!is.null(m_list$beta)) {
    nr <- nc <- nrow(m_list$beta)
    lv_idx <- 1:nfac
    # MUST BE ROWWISE!
    beta_idx <- rep(nr * ((1:nfac) - 1L),
                times = nfac) + rep(lv_idx, each = nfac)
    dd$beta <- delta_beta[beta_idx, , drop = FALSE]
  }

  ## dd$psi
  dd$psi <- delta_psi
  if (length(lv_dummy_idx) > 0L) {
    nr <- nc <- nrow(m_list$psi)
    lv_idx <- 1:nfac
    # MUST BE ROWWISE!
    psi_idx <- rep(nr * ((1:nfac) - 1L),
               times = nfac) + rep(lv_idx, each = nfac)

    dd$psi <- dd$psi[psi_idx, , drop = FALSE]
  }

  ## dd$tau
  if (!is.null(m_list$tau)) {
    dd$tau <- delta_tau
  }

  dd
}
