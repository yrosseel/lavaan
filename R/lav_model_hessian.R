# numeric approximation of the Hessian
# using an analytic gradient
#
# method = "richardson" (the default): 4-point Richardson
#   extrapolation (4 x npar gradient evaluations), with a fixed
#   (absolute) step size h
# method = "central": plain central differences (2 x npar gradient
#   evaluations), with a *relative* step size h * max(0.01, |x_j|);
#   cheaper, and the appropriate choice when the gradient itself
#   contains a numerical layer (eg random-slope models); the floor
#   (0.01) keeps the step small for parameters that are close to zero
#   (eg tiny random-slope (co)variances), where a step of size h is
#   far too large
#
# asym_action = "warn" (the default): warn if the Hessian is not
#   (almost) symmetric; "none": no warning, but the result gets an
#   attribute "asymmetric" (TRUE/FALSE), so that the caller can decide
#   what to do (eg switch to a more accurate method)
#
# `NA' semantics: if the gradient cannot be computed (or is not
# finite) at one of the perturbed parameter values, an all-NA matrix
# is returned (callers can check with anyNA()), rather than a hard
# stop or a silently wrong Hessian
lav_model_hessian <- function(lavmodel = NULL,
                              lavsamplestats = NULL,
                              lavdata = NULL,
                              lavoptions = NULL,
                              lavcache = NULL,
                              group_weight = TRUE,
                              ceq_simple = FALSE,
                              h = 1e-06,
                              method = "richardson",
                              asym_action = "warn") {
  # estimator <- lavmodel@estimator

  # catch numerical gradient
  if (lavoptions$optim.gradient == "numerical") {
    obj_f <- function(x) {
      lavmodel2 <- lav_model_set_parameters(lavmodel, x = x)
      lav_model_objective(
        lavmodel = lavmodel2,
        lavsamplestats = lavsamplestats, lavdata = lavdata,
        lavcache = lavcache
      )[1]
    }
    x <- lav_model_get_parameters(lavmodel = lavmodel)
    hessian <- try(numDeriv::hessian(func = obj_f, x = x),
                   silent = TRUE)
    if (inherits(hessian, "try-error")) {
      hessian <- matrix(as.numeric(NA), length(x), length(x))
    }
    return(hessian)
  }

  # two-level + missing data: use Louis's (1982) method (one analytic
  # pass) instead of numerically differentiating the gradient (which
  # needs 4 x npar full-data gradient passes); new in 0.7-1
  if (!is.null(lavdata) && lavdata@nlevels > 1L &&
      lavdata@ngroups == 1L &&
      lavsamplestats@missing.flag &&
      lavmodel@estimator == "ML" &&
      !lavmodel@conditional.x &&
      !lav_model_rs_flag(lavmodel) &&
      is.null(lavdata@weights[[1]]) &&
      # not (yet) with level-1 sampling weights
      is.null(lavdata@Lp[[1]]$unit_weights)) {
    hessian <- try(
      lav_mvn_cl_mi_h_louis(
        lavmodel = lavmodel,
        lavsamplestats = lavsamplestats,
        lavdata = lavdata,
        ceq_simple = ceq_simple
      ),
      silent = TRUE
    )
    if (!inherits(hessian, "try-error") && all(is.finite(hessian))) {
      return(hessian)
    }
    # if the Louis computation fails, fall through to the numerical
    # approximation below
  }

  # single-level ML with missing values (missing = "ml"): the gradient is
  # t(Delta) g, where g is the gradient with respect to the model-implied
  # moments (written as the matrices omega and omega_mu), so that
  #
  #   hessian = t(Delta) A1 Delta + d/dx [t(Delta(x)) g]    (g fixed)
  #
  # where A1 is the observed information of the saturated model, evaluated
  # at the model-implied moments; the first term is computed analytically
  # (lav_model_info_mi_stream()); only the second term is approximated
  # numerically, and its gradient evaluations do not involve the data (no
  # loop over the missing patterns)
  omega_fixed <- NULL
  hessian_1 <- NULL
  if (lav_model_hessian_mi_flag(
    lavmodel = lavmodel, lavsamplestats = lavsamplestats,
    lavdata = lavdata, group_weight = group_weight
  )) {
    sigma_hat <- lav_model_sigma(lavmodel = lavmodel, extra = TRUE)
    omega <- try(lav_model_omega(
      sigma_hat = sigma_hat, mu_hat = lav_model_mu(lavmodel = lavmodel),
      lavsamplestats = lavsamplestats,
      estimator = lavmodel@estimator,
      estimator_args = lavmodel@estimator.args,
      meanstructure = TRUE, conditional_x = FALSE,
      # correlation = TRUE: only the Delta-augmented mode gets here (see
      # lav_model_hessian_mi_flag()), where omega is not diagonal-zeroed
      correlation = FALSE, num_idx = lavmodel@num.idx
    ), silent = TRUE)
    lavoptions2 <- lavoptions
    lavoptions2$h1.information <- "structured"
    delta <- lav_model_delta(lavmodel = lavmodel, ceq_simple = ceq_simple)
    if (lavmodel@group.w.free) {
      # the first row of Delta (per group) is the group weight: remove it;
      # the gradient of the group weight parameters does not depend on the
      # data or on the other parameters (and the other elements of the
      # gradient do not depend on the group weights), so that the first
      # term has zero rows/columns for these parameters; their (diagonal)
      # contribution is part of the second term
      delta <- lapply(delta, function(x) x[-1L, , drop = FALSE])
    }
    hessian_1 <- try(lav_model_info_mi_stream(
      type = "observed",
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      lavdata = lavdata, lavoptions = lavoptions2,
      delta = delta,
      zero_x = FALSE
    ), silent = TRUE)
    if (inherits(omega, "try-error") || inherits(hessian_1, "try-error") ||
      !all(is.finite(hessian_1))) {
      # fall back to the numerical approximation of the full hessian
      hessian_1 <- NULL
    } else {
      omega_fixed <- list(omega = omega, omega_mu = attr(omega, "mu"))
    }
  }

  # the same idea if conditional.x = TRUE: the gradient is
  # -1/N t(Delta) g, where g is the gradient of the loglikelihood with
  # respect to the model-implied statistics (the regression coefficients
  # and the residual covariances), so that the first term is
  # 1/N t(Delta) H Delta, where H is minus the hessian of the
  # loglikelihood with respect to these statistics (formed per group; the
  # number of statistics is usually small if conditional.x = TRUE)
  if (lav_model_hessian_mi_condx_flag(
    lavmodel = lavmodel, lavsamplestats = lavsamplestats, lavdata = lavdata
  )) {
    hessian_1 <- try({
      sigma_hat <- lav_model_sigma(lavmodel = lavmodel, extra = TRUE)
      mu_hat <- lav_model_mu(lavmodel = lavmodel)
      pi_hat <- lav_model_pi(lavmodel = lavmodel)
      delta <- lav_model_delta(lavmodel = lavmodel, ceq_simple = ceq_simple)
      if (lavmodel@group.w.free) {
        # remove the row of the group weight (see above)
        delta <- lapply(delta, function(x) x[-1L, , drop = FALSE])
      }
      post <- vector("list", length = lavmodel@nblocks)
      info_group <- vector("list", length = lavmodel@nblocks)
      for (g in seq_len(lavmodel@nblocks)) {
        post[[g]] <- lav_model_grad_condx_mi_post(
          yp = lavsamplestats@missing[[g]],
          res_int = mu_hat[[g]], res_slopes = pi_hat[[g]],
          res_cov = sigma_hat[[g]]
        )
        h_g <- lav_mvreg_mi_logl_hessian_samp(
          yp = lavsamplestats@missing[[g]],
          res_int = mu_hat[[g]], res_slopes = pi_hat[[g]],
          res_cov = sigma_hat[[g]], res_cov_inv = attr(sigma_hat[[g]], "inv")
        )
        info_group[[g]] <- (-1 / lavsamplestats@ntotal *
          crossprod(delta[[g]], h_g %*% delta[[g]]))
      }
      Reduce("+", info_group)
    }, silent = TRUE)
    if (inherits(hessian_1, "try-error") || !all(is.finite(hessian_1)) ||
      !all(is.finite(unlist(post)))) {
      # fall back to the numerical approximation of the full hessian
      hessian_1 <- NULL
    } else {
      omega_fixed <- list(post = post)
    }
  }

  # computing the Richardson extrapolation (or central differences)
  if (!ceq_simple && lavmodel@ceq.simple.only) {
    npar <- lavmodel@nx.unco
    type_glist <- "unco"
  } else {
    npar <- lavmodel@nx.free
    type_glist <- "free"
  }
  hessian <- matrix(0, npar, npar)
  x <- lav_model_get_parameters(lavmodel = lavmodel)
  if (!ceq_simple && lavmodel@ceq.simple.only) {
    # unpack
    x <- drop(x %*% t(lavmodel@ceq.simple.K))
  }

  # the gradient at a perturbed x; NULL if it cannot be computed
  grad_at <- function(x_p) {
    out <- try(
      lav_model_grad(
        lavmodel = lavmodel,
        glist = lav_model_x2glist(
          lavmodel = lavmodel, type = type_glist, x = x_p
        ),
        lavsamplestats = lavsamplestats,
        lavdata = lavdata,
        lavcache = lavcache,
        type = "free",
        group_weight = group_weight,
        ceq_simple = ceq_simple,
        omega_fixed = omega_fixed
      ),
      silent = TRUE
    )
    if (inherits(out, "try-error") || anyNA(out) ||
        any(!is.finite(out))) {
      return(NULL)
    }
    out
  }
  hessian_na <- matrix(as.numeric(NA), npar, npar)

  for (j in seq_len(npar)) {
    if (method == "central") {
      # central differences, relative step size
      h_j <- h * max(0.01, abs(x[j]))
      x_left <- x_right <- x
      x_left[j] <- x[j] - h_j
      x_right[j] <- x[j] + h_j

      g_left <- grad_at(x_left)
      g_right <- grad_at(x_right)
      if (is.null(g_left) || is.null(g_right)) {
        return(hessian_na)
      }

      hessian[, j] <- (g_right - g_left) / (2 * h_j)
    } else {
      # Richardson extrapolation
      # FIXME: the number below should vary as a function of 'x[j]'
      h_j <- h
      x_left <- x_left2 <- x_right <- x_right2 <- x
      x_left[j] <- x[j] - h_j
      x_left2[j] <- x[j] - 2 * h_j
      x_right[j] <- x[j] + h_j
      x_right2[j] <- x[j] + 2 * h_j

      g_left <- grad_at(x_left)
      g_left2 <- grad_at(x_left2)
      g_right <- grad_at(x_right)
      g_right2 <- grad_at(x_right2)
      if (is.null(g_left) || is.null(g_left2) ||
          is.null(g_right) || is.null(g_right2)) {
        return(hessian_na)
      }

      hessian[, j] <- (g_left2 - 8 * g_left + 8 * g_right - g_right2) /
        (12 * h_j)
    }
  }

  # add the analytic term
  if (!is.null(hessian_1)) {
    hessian <- hessian + hessian_1
  }

  # check if Hessian is (almost) symmetric, as it should be
  max_diff <- max(abs(hessian - t(hessian)))
  asym_flag <- max_diff > 1e-05 * max(diag(hessian))
  if (asym_flag && asym_action == "warn") {
    # hm, Hessian is not symmetric -> WARNING!
    lav_msg_warn(gettextf(
    "Hessian is not fully symmetric. Max diff = %1$s (Max diag Hessian = %2$s)",
    max_diff, max(diag(hessian))))
    # FIXME: use numDeriv::hessian instead?
  }
  hessian <- (hessian + t(hessian)) / 2.0
  if (asym_action == "none") {
    attr(hessian, "asymmetric") <- asym_flag
  }

  hessian
}

# can the hessian be computed as t(Delta) A1 Delta (analytic) plus a
# (numerical) term for the second derivatives of the model-implied moments?
# (see lav_model_hessian()): single-level ML with missing values, where the
# gradient uses the 'omega' approach
lav_model_hessian_mi_flag <- function(lavmodel = NULL,
                                      lavsamplestats = NULL,
                                      lavdata = NULL,
                                      group_weight = FALSE) {
  if (is.null(lavdata) || is.null(lavsamplestats)) {
    return(FALSE)
  }
  # with missing values, the patterns are already weighted by nobs/ntotal
  # (see lav_model_omega()), and the callers use group_weight = FALSE
  # (group.w.free = TRUE is fine here, unlike in
  # lav_model_info_mi_stream_flag(): see lav_model_hessian())
  !group_weight &&
    lavmodel@estimator == "ML" &&
    lavdata@nlevels == 1L &&
    lavsamplestats@missing.flag &&
    lavmodel@meanstructure &&
    !lavmodel@conditional.x &&
    # correlation = TRUE: only in the Delta-augmented mode (free ~*~
    # scaling parameters), where the gradient is crossprod(Delta, g)
    (!lavmodel@correlation || lav_model_delta_free(lavmodel)) &&
    !lav_model_rs_flag(lavmodel)
}

# the same, if conditional.x = TRUE (the gradient with missing values does
# not depend on group_weight in this case)
lav_model_hessian_mi_condx_flag <- function(lavmodel = NULL,
                                            lavsamplestats = NULL,
                                            lavdata = NULL) {
  if (is.null(lavdata) || is.null(lavsamplestats)) {
    return(FALSE)
  }
  lavmodel@estimator == "ML" &&
    lavdata@nlevels == 1L &&
    lavsamplestats@missing.flag &&
    lavmodel@conditional.x &&
    !lavmodel@correlation &&
    !lav_model_rs_flag(lavmodel)
}
