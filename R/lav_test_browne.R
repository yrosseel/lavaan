# Browne's residual test statistic
# see Browne (1984) eq 2.20a

# T_B = (N-1) * t(RES) %*% Delta.c %*%
#                          solve(t(Delta.c) %*% Gamma %*% Delta.c) %*%
#                          t(Delta.c) %*% RES
#
#     = (N-1) * t(RES) %*% (Gamma.inv -
#                           Gamma.inv %*% Delta %*%
#                                  solve(t(Delta) %*% Gamma.inv %*% Delta) %*%
#                           t(Delta) %*% Gamma.inv) %*% RES

# Note: if Gamma == solve(Weight matrix), then:
# t(Delta) %*% solve(Gamma) %*% RES == 0-vector!
#
# Therefore:
# - if estimator = "WLS", X2 == Browne's residual ADF statistic
# - if estimator = "GLS", X2 == Browne's residual NT statistic
#
# - if estimator = "NTRLS", X2 == Browne's residual NT statistic (model-based)
#   also known as the RLS test statistic
#   ... except in multigroup + equality constraints, where
#   t(Delta) %*% solve(Gamma) %*% RES not zero everywhere!?

# YR 26 July 2022: add alternative slots, if lavobject = NULL
# YR 22 Jan  2023: allow for model-based 'structured' Sigma

# Nonlinear equality constraints: handled by the same projection as the
# linear case; lav_con_eq_basis() returns the null space of the constraint
# Jacobian evaluated at the solution (con.jac), i.e. the local tangent
# space of the constraint manifold, which is the same linearization the
# vcov and df computations rely on

lav_test_browne <- function(lavobject = NULL,
                            # or
                            lavdata = NULL,
                            lavsamplestats = NULL, # WLS.obs, NACOV
                            lavmodel = NULL,
                            lavpartable = NULL, # DF
                            lavoptions = NULL,
                            lavh1 = NULL,
                            lavimplied = NULL,
                            # further options:
                            n_minus_one = "default",
                            adf = TRUE,
                            model_based = FALSE) {
  if (!is.null(lavobject)) {
    # check input
    if (!inherits(lavobject, "lavaan")) {
      lav_msg_stop(gettext("object is not a lavaan object."))
    }

    # slots
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
    lavmodel <- lavobject@Model
    lavpartable <- lavobject@ParTable
    lavoptions <- lavobject@Options
    lavh1 <- lavobject@h1
    lavimplied <- lavobject@implied
  }

  if (lavmodel@categorical) {
    if (model_based) {
      lav_msg_stop(gettext("the model-based version of Browne's residual
        test is not available in the categorical setting."))
    }
    if (!adf) {
      lav_msg_warn(gettext("normal theory version of Browne's residual test
        not available in the categorical setting; switching to ADF."))
      adf <- TRUE
    }
  }
  if (lavdata@missing == "pairwise") {
    lav_msg_stop(gettext("Browne's residual test is not available when
      missing = \"pairwise\"."))
  }
  # incomplete data (missing = "ml", "two.stage", ...): Gamma is the
  # covariance matrix of the saturated (EM) estimates, based on the
  # missing-data information of the saturated model: the inverted observed
  # information (nt), or the sandwich (adf), evaluated
  # - at the saturated estimates (the sample-based versions; this is the
  #   matrix that is used for the two-stage standard errors), or
  # - at the model-implied moments (the model-based versions); note that
  #   the observed information and the sandwich, evaluated at the
  #   model-implied moments, also reflect the misfit of the model: these
  #   versions are conservative, and have (much) less power
  # (two-level data: the same logic, see lav_test_browne_2l() below)
  incomplete_flag <- lavdata@missing != "listwise"
  if (lavdata@nlevels > 1L) {
    # two-level data: see lav_test_browne_2l() below
    tmp <- lav_test_browne_2l(
      lavobject = lavobject, lavdata = lavdata,
      lavsamplestats = lavsamplestats, lavmodel = lavmodel,
      lavoptions = lavoptions, lavh1 = lavh1, lavimplied = lavimplied,
      adf = adf, model_based = model_based
    )
    df_1 <- lav_test_browne_df(lavobject = lavobject,
                               lavpartable = lavpartable,
                               lavmodel = lavmodel)
    return(lav_test_browne_out(stat = tmp$stat, stat_group = tmp$stat_group,
                               df_1 = df_1, adf = adf,
                               model_based = model_based))
  }
  if (!is.logical(n_minus_one)) {
    if (lavoptions$estimator == "ML" &&
      lavoptions$likelihood == "normal") {
      n_minus_one <- FALSE
    } else if (lav_samp_mplus_cat(lavsamplestats)) {
      n_minus_one <- FALSE
    } else {
      n_minus_one <- TRUE
    }
  }

  # equality constraints (linear or nonlinear)? NOTE: do not test the packing flags
  # (@eq.constraints / @ceq.simple.only) here -- they are both FALSE when
  # equality constraints coexist with inequality constraints or bounds,
  # and the constraints would silently be dropped from the projection
  eq_basis <- lav_con_eq_basis(lavmodel)
  lineq_flag <- !is.null(eq_basis)

  # can we use the fast version?
  # note: not with fixed.x: the kronecker shortcut cannot express the
  # fixed-x NT Gamma (Gamma(Sigma) - Gamma(Sigma - Sigma.res)); zeroing
  # the x rows/cols of Sigma.inv would (wrongly) also annihilate the
  # y-x cross-block residual contributions, forcing the statistic to
  # zero whenever the y-block is saturated
  # note: not with incomplete data either: the kronecker shortcut is the
  # complete-data NT Gamma; under missing = "ml" the correct Gamma is the
  # inverted missing-data information (as computed by lav_object_gamma),
  # and ignoring the information loss badly inflates the statistic
  # note: not for a correlation structure on the least-squares route
  # (where the sample statistics are the correlations; not the ML route,
  # which runs in the covariance metric): the residuals are those of the
  # correlations, and Gamma is the normal-theory covariance matrix of the
  # sample correlations (delta method, see lav_object_gamma)
  cor_ls_flag <- lavmodel@correlation && !isTRUE(lavoptions$.correlation.ml)
  fixed_x_flag <- length(unlist(lavsamplestats@x.idx)) > 0L
  fast_flag <- FALSE
  if (!adf && !lineq_flag && !lavmodel@conditional.x &&
      !lavmodel@group.w.free && !fixed_x_flag &&
      !cor_ls_flag &&
      lavdata@missing == "listwise") {
    fast_flag <- TRUE
    if (model_based) {
      implied <- lavimplied
    } else {
      implied <- lavh1$implied
    }
  }

  # ingredients
  delta <- lav_model_delta(lavmodel)
  if (adf) {
    # ADF version
    # note: the stored NACOV can only be used for the sample-based
    # version; the model-based version must recompute Gamma at the
    # model-implied moments (before 0.7-1, browne.residual.adf.model
    # silently returned the sample-based statistic whenever a NACOV
    # was stored, e.g. for the (D)WLS-family estimators)
    # (not for incomplete data either: the stored NACOV of the two-stage
    # least-squares estimators is only the sandwich if missing =
    # "robust.two.stage")
    if (!model_based && !incomplete_flag &&
        !is.null(lavsamplestats@NACOV[[1]]) &&
        !lavoptions$se == "robust.sem.nt") { # eg, estimator = "ULS"/"DWLS"
      gamma_1 <- lavsamplestats@NACOV
    } else {
      if (!is.null(lavobject)) {
        if (lavobject@Data@data.type != "full") {
          lav_msg_stop(gettext("ADF version not available without full data or
                               user-provided Gamma/NACOV matrix"))
        }
        gamma_1 <- lav_object_gamma(lavobject,
          adf = TRUE,
          model_based = model_based,
          missing_sandwich = TRUE
        )
      } else {
        if (lavdata@data.type != "full") {
          lav_msg_stop(gettext("ADF version not available without full data or
                               user-provided Gamma/NACOV matrix"))
        }
        gamma_1 <- lav_object_gamma(
          lavobject = NULL,
          lavdata = lavdata,
          lavoptions = lavoptions,
          lavsamplestats = lavsamplestats,
          lavh1 = lavh1,
          lavimplied = lavimplied,
          adf = TRUE,
          model_based = model_based,
          missing_sandwich = TRUE
        )
      }
    }
  } else if (!fast_flag) {
    # NT version
    if (!is.null(lavobject)) {
      gamma_1 <- lav_object_gamma(lavobject,
        adf = FALSE,
        model_based = model_based,
        missing_sandwich = FALSE
      )
    } else {
      gamma_1 <- lav_object_gamma(
        lavobject = NULL,
        lavdata = lavdata,
        lavoptions = lavoptions,
        lavsamplestats = lavsamplestats,
        lavh1 = lavh1,
        lavimplied = lavimplied,
        adf = FALSE,
        model_based = model_based,
        missing_sandwich = FALSE
      )
    }
  }
  wls_obs <- lavsamplestats@WLS.obs
  wls_est <- lav_model_wls_est(lavmodel)
  nobs <- lavsamplestats@nobs
  ntotal <- lavsamplestats@ntotal

  # compute T.B per group
  ngroups <- length(wls_obs)
  stat_group <- numeric(ngroups)

  # 1. standard setting: no equality constraints
  if (!lineq_flag) {
    for (g in seq_len(ngroups)) {
      res <- wls_obs[[g]] - wls_est[[g]]
      delta_g <- delta[[g]]
      if (n_minus_one) {
        ng <- nobs[[g]] - 1L
      } else {
        ng <- nobs[[g]]
      }
      if (fast_flag) {
        stat_group[g] <- lav_test_browne_nt_fast(
          res = res, delta = delta_g,
          sample_cov = implied$cov[[g]], sample_nobs = ng,
          meanstructure = lavmodel@meanstructure
        )
      } else {
        # naive formula base computation (slow!)
        gamma_g <- gamma_1[[g]]
        if (!lavmodel@conditional.x &&
            length(lavsamplestats@x.idx[[g]]) > 0L) {
          # fixed.x: remove the x-only moments; their residuals, delta
          # rows and Gamma rows/cols are all (structurally) zero, but
          # keeping them leaves exact-zero eigenvalues in the projected
          # information (NaN/noise in the pseudo-inverse)
          nvar_g <- length(lavdata@ov.names[[g]])
          is_x <- seq_len(nvar_g) %in% lavsamplestats@x.idx[[g]]
          drop_flag <- lav_mat_vech(outer(is_x, is_x, "&"))
          if (lavmodel@meanstructure) {
            drop_flag <- c(is_x, drop_flag)
          }
          if (lavmodel@group.w.free) {
            drop_flag <- c(FALSE, drop_flag)
          }
          # only if the moment vector has the expected layout (e.g.,
          # not for correlation structures)
          if (length(drop_flag) == length(res)) {
            drop_idx <- which(drop_flag)
            if (length(drop_idx) > 0L) {
              res <- res[-drop_idx]
              delta_g <- delta_g[-drop_idx, , drop = FALSE]
              gamma_g <- gamma_g[-drop_idx, -drop_idx, drop = FALSE]
            }
          }
        }
        # Gamma-inverse form (see top of file): stat = res' Gi res -
        # b' A^{-1} b with b = Delta' Gi res, A = Delta' Gi Delta; a
        # single Cholesky of Gamma replaces the (much more expensive)
        # inversion in the orthogonal-complement space
        stat_g <- as.numeric(NA)
        gamma_chol <- tryCatch(chol(gamma_g), error = function(e) NULL)
        if (!is.null(gamma_chol) && ncol(delta_g) == 0L) {
          # no free parameters (for example the baseline model of a
          # correlation structure): nothing to project out
          gi_res <- backsolve(gamma_chol,
                              forwardsolve(t(gamma_chol), res))
          stat_g <- drop(crossprod(res, gi_res))
        } else if (!is.null(gamma_chol)) {
          gi_res <- backsolve(gamma_chol,
                              forwardsolve(t(gamma_chol), res))
          gi_delta <- backsolve(gamma_chol,
                                forwardsolve(t(gamma_chol), delta_g))
          a <- crossprod(delta_g, gi_delta)
          b <- crossprod(delta_g, gi_res)
          ab <- tryCatch(solve(a, b),
                         error = function(e) MASS::ginv(a) %*% b)
          stat_g <- drop(crossprod(res, gi_res) - crossprod(b, ab))
          if (is.finite(stat_g) && stat_g < 0 && stat_g > -1e-8) {
            stat_g <- 0
          }
        }
        if (!is.finite(stat_g) || stat_g < 0) {
          # fallback: orthogonal-complement form (handles a singular
          # Gamma)
          delta_c <- lav_mat_ortho_complement(delta_g)
          t_dgd <- crossprod(delta_c, gamma_g) %*% delta_c
          t_dgd_inv <- lav_mat_sym_inverse(t_dgd)
          t_res_delta_c <- crossprod(res, delta_c)
          stat_g <- drop(t_res_delta_c %*% t_dgd_inv %*%
                           t(t_res_delta_c))
        }
        stat_group[g] <- ng * stat_g
      }
    }
    stat <- sum(stat_group)

    # 2. equality constraints (linear, or nonlinear linearized at the
    #    solution)
  } else if (lineq_flag) {
    res_all <- do.call("c", wls_obs) - do.call("c", wls_est)
    delta_all <- do.call("rbind", delta)
    delta_g <- delta_all %*% eq_basis
    gamma_inv_weighted <- vector("list", ngroups)
    for (g in seq_len(ngroups)) {
      if (n_minus_one) {
        ng <- nobs[[g]] - 1L
      } else {
        ng <- nobs[[g]]
      }
      gamma_inv_temp <- try(solve(gamma_1[[g]]), silent = TRUE)
      if (inherits(gamma_inv_temp, "try-error")) {
        # TDJ: This will happen whenever an (otherwise) unrestricted
        #      covariance matrix has a structure to it, such as equal
        #      variances (and certain covariances) for 2 members of an
        #      indistinguishable dyad (represented as 2 columns).  In
        #      such cases, their (N)ACOV elements are also identical.
        gamma_inv_temp <- MASS::ginv(gamma_1[[g]])
      }
      gamma_inv_weighted[[g]] <- gamma_inv_temp * ng / ntotal
    }
    gi <- lav_mat_bdiag(gamma_inv_weighted)
    t_dgi_d <- t(delta_g) %*% gi %*% delta_g
    t_dgi_d_inv <- MASS::ginv(t_dgi_d) # GI may be rank-deficient
    q1 <- drop(t(res_all) %*% gi %*% res_all)
    q2 <- drop(t(res_all) %*%
      gi %*% delta_g %*% t_dgi_d_inv %*% t(delta_g) %*% gi %*%
      res_all)
    stat <- ntotal * (q1 - q2)
    stat_group <- stat * unlist(nobs) / ntotal # proxy only
  }

  # DF
  df_1 <- lav_test_browne_df(lavobject = lavobject, lavpartable = lavpartable,
                             lavmodel = lavmodel)

  lav_test_browne_out(stat = stat, stat_group = stat_group, df_1 = df_1,
                      adf = adf, model_based = model_based)
}

# degrees of freedom (same approach as in lav_test.R)
lav_test_browne_df <- function(lavobject = NULL, lavpartable = NULL,
                               lavmodel = NULL) {
  if (!is.null(lavobject)) {
    df_1 <- lavobject@test[[1]]$df
  } else {
    df_1 <- lav_test_df(lavpartable = lavpartable, lavmodel = lavmodel)
  }
  df_1
}

# assemble the test list
lav_test_browne_out <- function(stat = NULL, stat_group = NULL, df_1 = NULL,
                                adf = TRUE, model_based = FALSE) {
  if (adf) {
    if (model_based) {
      # using model-based Gamma
      name <- "browne.residual.adf.model"
      label <- "Browne's residual (ADF model-based) test"
    } else {
      # regular one
      name <- "browne.residual.adf"
      label <- "Browne's residual-based (ADF) test"
    }
  } else {
    if (model_based) {
      # using model-implied Sigma (instead of S)
      # also called the 'reweighted least-squares (RLS)' version
      name <- "browne.residual.nt.model"
      label <- "Browne's residual (NT model-based) test"
    } else {
      # regular one
      name <- "browne.residual.nt"
      label <- "Browne's residual-based (NT) test"
    }
  }
  # same convention as the standard test: no p-value if df == 0
  if (df_1 == 0L) {
    pvalue <- as.numeric(NA)
  } else {
    pvalue <- 1 - pchisq(stat, df_1)
  }

  list(
    test = name,
    stat = stat,
    stat.group = stat_group,
    df = df_1,
    refdistr = "chisq",
    pvalue = pvalue,
    label = label
  )
}

# two-level data (ML): the residual is the difference between the
# saturated (h1) moments and the model-implied moments of both levels,
# in the order of the two-level information kernels (mu_w, vech(sigma_w),
# mu_b, vech(sigma_b); the order of lav_model_delta() and
# lav_model_wls_est()). The statistic is computed in its information form
#
#   T_B = n * [ res' A res - b' (Delta' A Delta)^{-1} b ],  b = Delta' A res
#
# with A = Gamma^{-1} the (per-cluster) information matrix of the
# saturated model, so that no inverse of Gamma is needed (the x-rows of A
# are zero when fixed.x = TRUE, and the rows of the within-level means of
# variables that are split over the two levels are zero too):
# - NT: A = the expected h1 information (the observed one under
#   missing = "ml"), at the model-implied moments (model-based) or at the
#   h1 estimates; n = the number of clusters (the units of the kernels)
# - ADF, sample-based: A = the (generalized) inverse of the cluster
#   sandwich Gamma = n_obs x acov at the h1 estimates (lav_object_gamma);
#   n = the number of observations
# - ADF, model-based: Gamma = A1^{-1} B1 A1^{-1} with A1 the expected
#   (or observed) and B1 the first-order h1 information at the
#   model-implied moments; n = the number of clusters
# Equality constraints (linear or nonlinear): Delta is projected on the
# tangent space of the constraints (as in the single-level case), and
# the groups are combined into a single quadratic form.
lav_test_browne_2l <- function(lavobject = NULL,
                               lavdata = NULL,
                               lavsamplestats = NULL,
                               lavmodel = NULL,
                               lavoptions = NULL,
                               lavh1 = NULL,
                               lavimplied = NULL,
                               adf = TRUE,
                               model_based = FALSE) {
  if (lavmodel@estimator != "ML") {
    lav_msg_stop(gettextf(
      "Browne's residual test is not available (yet) for two-level data
       with estimator = %s.", dQuote(lavmodel@estimator, q = FALSE)))
  }
  if (length(lavh1) == 0L || length(lavh1$implied) == 0L) {
    lavh1 <- lav_h1_implied_logl(
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavoptions = lavoptions
    )
  }
  if (length(lavimplied) == 0L) {
    lavimplied <- lav_model_implied(lavmodel)
  }
  missing_flag <- lavdata@missing %in% c("ml", "ml.x")
  ngroups <- lavdata@ngroups
  nlevels <- lavdata@nlevels

  # ingredients: Delta, model-implied and saturated moments
  # conditional.x = TRUE: everything lives in the conditional statistic
  # space; per level: vecr(cbind(res.int, res.slopes)), vech(res.cov)
  condx_flag <- lavmodel@conditional.x
  delta <- lav_model_delta(lavmodel)
  wls_est <- lav_model_wls_est(lavmodel)
  if (condx_flag) {
    # the saturated (h1) estimates are always unconditional
    h1_cond <- lav_model_implied_uncond2cond(
      lavimplied = lavh1$implied, nexo = lavmodel@nexo
    )
  }
  res <- vector("list", ngroups)
  fold_idx <- vector("list", ngroups)
  for (g in seq_len(ngroups)) {
    w_idx <- (g - 1L) * nlevels + 1L
    b_idx <- (g - 1L) * nlevels + 2L
    if (condx_flag) {
      s_h1_w <- c(
        lav_mat_vecr(cbind(h1_cond$res.int[[w_idx]],
                           h1_cond$res.slopes[[w_idx]])),
        lav_mat_vech(h1_cond$res.cov[[w_idx]])
      )
      s_h1_b <- c(
        lav_mat_vecr(cbind(h1_cond$res.int[[b_idx]],
                           h1_cond$res.slopes[[b_idx]])),
        lav_mat_vech(h1_cond$res.cov[[b_idx]])
      )
    } else {
      s_h1_w <- c(
        lavh1$implied$mean[[w_idx]],
        lav_mat_vech(lavh1$implied$cov[[w_idx]])
      )
      s_h1_b <- c(
        lavh1$implied$mean[[b_idx]],
        lav_mat_vech(lavh1$implied$cov[[b_idx]])
      )
    }
    s_h1 <- c(s_h1_w, s_h1_b)
    if (length(s_h1) != length(wls_est[[g]])) {
      lav_msg_stop(gettext(
        "the two-level saturated and model-implied moment vectors do not
         have the same length."))
    }
    res[[g]] <- s_h1 - wls_est[[g]]

    # mean folding: for the variables that are shared by both levels, only
    # the sum of the within-level and the between-level mean (intercept)
    # is identified; this sum is represented by the between-level element
    # (the rows/columns of the within-level element are zero in the
    # information matrices, see lav_model_delta): add the within-level
    # residual to the between-level residual
    fold <- lav_model_delta_fold_idx(
      lavmodel = lavmodel, g = g, cond2uncond = TRUE
    )
    if (length(fold$w_idx) > 0L) {
      if (condx_flag) {
        fold$w_idx <- (fold$w_idx - 1L) * (1L + lavmodel@nexo[w_idx]) + 1L
        fold$b_idx <- (fold$b_idx - 1L) * (1L + lavmodel@nexo[b_idx]) + 1L
      }
      fold$b_idx <- length(s_h1_w) + fold$b_idx
      res[[g]][fold$b_idx] <- res[[g]][fold$b_idx] + res[[g]][fold$w_idx]
      res[[g]][fold$w_idx] <- 0
      if (condx_flag) {
        # the unconditional Delta is already folded (lav_model_delta)
        delta[[g]][fold$b_idx, ] <- delta[[g]][fold$b_idx, , drop = FALSE] +
          delta[[g]][fold$w_idx, , drop = FALSE]
        delta[[g]][fold$w_idx, ] <- 0
      }
    }
    fold_idx[[g]] <- fold
  }

  # the information matrix A (per group), and the sample-size factor
  a_mat <- vector("list", ngroups)
  nfac <- numeric(ngroups)
  if (adf && !model_based) {
    gamma_1 <- lav_object_gamma(
      lavobject = NULL, lavdata = lavdata, lavoptions = lavoptions,
      lavsamplestats = lavsamplestats, lavh1 = lavh1,
      lavimplied = lavimplied, adf = TRUE, model_based = FALSE
    )
    for (g in seq_len(ngroups)) {
      a_mat[[g]] <- lav_mat_sym_inverse_ginv(gamma_1[[g]])
      nfac[g] <- lavsamplestats@nobs[[g]]
    }
    if (condx_flag) {
      # Gamma is in the unconditional statistic space
      a_mat <- lav_model_h1_info_uncond2cond(
        info = a_mat, lavimplied = lavimplied, lavmodel = lavmodel
      )
    }
  } else {
    opt_1 <- lavoptions
    opt_1$information <- if (missing_flag) "observed" else "expected"
    opt_1$h1.information <- if (model_based) "structured" else "unstructured"
    a1 <- lav_model_h1_info(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      lavdata = lavdata, lavimplied = lavimplied, lavh1 = lavh1,
      lavoptions = opt_1
    )
    if (adf) {
      opt_1$information <- "first.order"
      b1 <- lav_model_h1_info(
        lavmodel = lavmodel, lavsamplestats = lavsamplestats,
        lavdata = lavdata, lavimplied = lavimplied, lavh1 = lavh1,
        lavoptions = opt_1
      )
    }
    for (g in seq_len(ngroups)) {
      if (adf) {
        if (condx_flag && length(fold_idx[[g]]$w_idx) > 0L) {
          # the conditional.x kernel does not zero the rows/columns of
          # the within-level intercepts of the shared variables
          b1[[g]][fold_idx[[g]]$w_idx, ] <- 0
          b1[[g]][, fold_idx[[g]]$w_idx] <- 0
        }
        a_mat[[g]] <- a1[[g]] %*% lav_mat_sym_inverse_ginv(b1[[g]]) %*%
          a1[[g]]
      } else {
        a_mat[[g]] <- a1[[g]]
      }
      nfac[g] <- lavdata@Lp[[g]]$nclusters[[2]]
    }
  }

  # quadratic form (information form, see above)
  quad <- function(res_g, delta_g, a_g, nfac_g) {
    a_res <- a_g %*% res_g
    q1 <- drop(crossprod(res_g, a_res))
    b <- crossprod(delta_g, a_res)
    m <- crossprod(delta_g, a_g %*% delta_g)
    mb <- tryCatch(solve(m, b), error = function(e) MASS::ginv(m) %*% b)
    stat_g <- nfac_g * (q1 - drop(crossprod(b, mb)))
    if (is.finite(stat_g) && stat_g < 0 && stat_g > -1e-8) {
      stat_g <- 0
    }
    stat_g
  }

  eq_basis <- lav_con_eq_basis(lavmodel)
  stat_group <- numeric(ngroups)
  if (is.null(eq_basis)) {
    # no equality constraints: the groups have no parameters in common,
    # so the statistic is a sum of per-group statistics (drop the
    # all-zero columns of Delta: the parameters of the other groups)
    for (g in seq_len(ngroups)) {
      delta_g <- delta[[g]]
      keep <- colSums(abs(delta_g)) > 0
      delta_g <- delta_g[, keep, drop = FALSE]
      stat_group[g] <- quad(res[[g]], delta_g, a_mat[[g]], nfac[g])
    }
    stat <- sum(stat_group)
  } else {
    # equality constraints: a single quadratic form over the groups, with
    # Delta projected on the tangent space of the constraints
    q1 <- 0
    b <- 0
    m <- 0
    for (g in seq_len(ngroups)) {
      delta_g <- delta[[g]] %*% eq_basis
      a_res <- a_mat[[g]] %*% res[[g]]
      q1 <- q1 + nfac[g] * drop(crossprod(res[[g]], a_res))
      b <- b + nfac[g] * crossprod(delta_g, a_res)
      m <- m + nfac[g] * crossprod(delta_g, a_mat[[g]] %*% delta_g)
    }
    mb <- tryCatch(solve(m, b), error = function(e) MASS::ginv(m) %*% b)
    stat <- q1 - drop(crossprod(b, mb))
    if (is.finite(stat) && stat < 0 && stat > -1e-8) {
      stat <- 0
    }
    stat_group <- stat * nfac / sum(nfac) # proxy only
  }

  list(stat = stat, stat_group = stat_group)
}

# symmetric inverse with a pseudo-inverse fallback (singular Gamma, e.g.
# the zero rows/columns of the x-moments when fixed.x = TRUE)
lav_mat_sym_inverse_ginv <- function(x = NULL) {
  out <- tryCatch(chol2inv(chol(x)), error = function(e) NULL)
  if (is.null(out)) {
    out <- MASS::ginv(x)
  }
  dimnames(out) <- NULL
  out
}


# faster version for the NT setting with no constraints (and no fixed.x)
lav_test_browne_nt_fast <- function(res = NULL, delta = NULL,
                                    sample_cov = NULL, sample_nobs = NULL,
                                    meanstructure = FALSE) {
  nvar <- nrow(sample_cov)
  pstar <- nvar * (nvar + 1L) / 2L
  q <- ncol(delta)
  nrow_expected <- if (meanstructure) nvar + pstar else pstar
  stopifnot(length(res) == nrow_expected, nrow(delta) == nrow_expected)

  # only once
  s_inv <- solve(sample_cov)

  # vech
  diag_idx <- lav_mat_diagh_idx(nvar)

  # applies gamma_cov_inv = 0.5 * t(D) %*% (S.inv %x% S.inv) %*% D
  # to a pstar-vector 'x'
  apply_gamma_inv <- function(x) {
    x_cov <- x
    if (meanstructure) {
      x_mean <- x[seq_len(nvar)]
      x_cov <- x[nvar + seq_len(pstar)]
      out_mean <- drop(s_inv %*% x_mean)
    }

    m_w <- lav_mat_vech_rev(x_cov)
    z <- s_inv %*% m_w %*% s_inv
    out_cov <- lav_mat_vech(z)
    out_cov[diag_idx] <- out_cov[diag_idx] / 2.0
    out <- out_cov
    if (meanstructure) {
      out <- c(out_mean, out_cov)
    }
    out
  }

  u <- apply_gamma_inv(res)
  gamma_inv_delta <- matrix(0.0, nrow_expected, q)
  for (j in seq_len(q)) {
    gamma_inv_delta[, j] <- apply_gamma_inv(delta[, j])
  }
  a <- crossprod(delta, gamma_inv_delta)
  b <- crossprod(delta, u)
  ab_inv_b <- tryCatch(
    {
      r_chol <- chol(a)
      backsolve(r_chol, forwardsolve(t(r_chol), b))
    },
    error = function(e) {
      MASS::ginv(a) %*% b
    }
  )

  term1 <- as.numeric(crossprod(res, u)) # t(res) Ginv res
  term2 <- as.numeric(crossprod(b, ab_inv_b)) # t(b) A^{-1} b

  stat <- sample_nobs * (term1 - term2)
  stat
}
