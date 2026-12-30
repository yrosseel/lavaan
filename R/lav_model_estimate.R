# overview NLMINB (default) versus CONSTR (=constrained optimization)

#                         | cin.simple | nonlinear | no cin
# ----------------------------------------------------------
# eq.constraints (linear) | CONSTR     | CONSTR    | NLMINB
# ceq.nonlinear           | CONSTR     | CONSTR    | CONSTR
# ceq.simple              | NLMINB     | CONSTR    | NLMINB
# no ceq                  | NLMINB     | CONSTR    | NLMINB



# model estimation
lav_model_est <- function(lavmodel = NULL,
                               lavpartable = NULL, # for parscale = "stand"
                               lavh1 = NULL, # for multilevel + parsc
                               lavsamplestats = NULL,
                               lavdata = NULL,
                               lavoptions = NULL,
                               lavcache = list(),
                               start = "model",
                               do_fit = TRUE) {
  lavpartable <- lav_pt_set_cache(lavpartable)
  estimator <- lavoptions$estimator
  verbose <- lav_verbose()
  debug <- lav_debug()
  ngroups <- lavsamplestats@ngroups

  if (lavsamplestats@missing.flag || estimator == "PML" ||
      lavdata@nlevels > 1L) {
    group_weight <- FALSE
  } else {
    group_weight <- TRUE
  }

  # backwards compatibility < 0.6-11
  if (is.null(lavoptions$optim.partrace)) {
    lavoptions$optim.partrace <- FALSE
  }

  if (lavoptions$optim.partrace) {
    # fx + parameter values
    penv <- new.env()
    penv$PARTRACE <- matrix(NA, nrow = 0, ncol = lavmodel@nx.free + 1L)
  }

  # starting values (ignoring equality constraints)
  x_unpack <- lav_model_get_parameters(lavmodel)

  # override? use simple instead? (new in 0.6-7)
  if (start == "simple") {
    start_1 <- numeric(length(lavpartable$lhs))
    # set loadings to 0.7
    loadings_idx <- which(lavpartable$free > 0L &
      lavpartable$op == "=~")
    if (length(loadings_idx) > 0L) {
      start_1[loadings_idx] <- 0.7
    }
    # set (only) variances to 1
    var_idx <- which(lavpartable$free > 0L &
      lavpartable$op == "~~" &
      lavpartable$lhs == lavpartable$rhs)
    if (length(var_idx) > 0L) {
      start_1[var_idx] <- 1
    }
    # scaling parameters (~*~; free under the Delta-augmented ML
    # correlation structure) and composite loadings (<~) at 1: at zero,
    # the implied covariance matrix is singular and the objective is not
    # finite everywhere around the starting point
    scale_idx <- which(lavpartable$free > 0L &
      (lavpartable$op == "~*~" | lavpartable$op == "<~"))
    if (length(scale_idx) > 0L) {
      start_1[scale_idx] <- 1
    }

    if (lavmodel@ceq.simple.only) {
      x_unpack <- start_1[lavpartable$free > 0L &
        !duplicated(lavpartable$free)]
    } else {
      x_unpack <- start_1[lavpartable$free > 0L]
    }

    # override? use random starting values instead? (new in 0.6-18)
  } else if (start == "random" && !is.null(lav_penalty_kink_info(
    lav_penalty_setup(lavmodel = lavmodel, lavpartable = lavpartable,
                      lavsamplestats = lavsamplestats,
                      lavoptions = lavoptions)))) {
    # penalty terms with a kink at zero: only the starting state (and the
    # starting values) of the penalized quantities are random (see below);
    # the other parameters keep their starting values: random values for
    # the variances and the loadings often result in runs that do not
    # converge, and the different solutions of these models differ in the
    # state of the penalized quantities
    x_unpack <- lav_model_get_parameters(lavmodel)
  } else if (start == "random") {
    start_1 <- lav_pt_random(
      lavpartable = lavpartable,
      # needed if we still need to compute bounds:
      lavh1 = lavh1,
      lavdata = lavdata,
      lavsamplestats = lavsamplestats,
      lavoptions = lavoptions
    )

    if (lavmodel@ceq.simple.only) {
      x_unpack <- start_1[lavpartable$free > 0L &
        !duplicated(lavpartable$free)]
    } else {
      x_unpack <- start_1[lavpartable$free > 0L]
    }
  }

  # new in 0.7-1: multilevel models where a whole block (level) is
  # saturated: the h1 estimates for this block are already available;
  # temporarily fix these parameters at their h1 values, so they do not
  # enter the optimization again as free parameters (this often helps
  # convergence); after optimization, they are free parameters again
  h1_sat_idx <- integer(0L)
  h1_sat_ok <- lavoptions$optim.fix.saturated
  if (is.null(h1_sat_ok)) { # backwards compatibility
    h1_sat_ok <- TRUE
  }
  if (h1_sat_ok && lavdata@nlevels > 1L && estimator == "ML" &&
      # only if the optimizer honours box constraints (NLMINB family)
      length(lavmodel@ceq.nonlinear.idx) == 0L &&
      (lavmodel@cin.simple.only ||
       (length(lavmodel@cin.linear.idx) == 0L &&
        length(lavmodel@cin.nonlinear.idx) == 0L)) &&
      (is.null(lavoptions$optim.method) ||
       toupper(lavoptions$optim.method) %in%
         c("NLMINB", "NLMINB0", "NLMINB1", "L.BFGS.B"))) {
    tmp <- lav_model_est_h1_saturated(
      lavmodel = lavmodel, lavpartable = lavpartable,
      lavdata = lavdata, lavh1 = lavh1
    )
    if (length(tmp$x.idx) > 0L) {
      h1_sat_idx <- tmp$x.idx
      x_unpack[h1_sat_idx] <- tmp$value
    }
  }

  # 1. parameter scaling (new in 0.6-2, rewritten in 0.7-2)
  #
  # optim.parscale = "standardized": the optimizer works with the scaled
  # (packed) parameters u = p * scale, where p is the packed parameter
  # vector and 'scale' holds the factors that transform each free
  # parameter to its standardized-solution metric (as if the data were
  # standardized); see lav_model_est_parscale(). The reparameterization
  # is applied AFTER the equality-constraint packing (below), and undone
  # BEFORE the objective, the gradient and the constraint functions are
  # evaluated, so the constraints are always imposed on the original
  # parameters. (Up to 0.7-1, the free parameters were scaled BEFORE
  # packing, which distorted all but a == b equality constraints.)

  # for < 0.6 compatibility
  if (is.null(lavoptions$optim.parscale)) {
    lavoptions$optim.parscale <- "none"
  }

  # scaling factors in the metric of the free parameters
  parscale <- rep(1.0, length(x_unpack))
  if (lavoptions$optim.parscale != "none") {
    parscale <- lav_model_est_parscale(
      lavmodel = lavmodel, lavpartable = lavpartable,
      lavsamplestats = lavsamplestats, lavdata = lavdata,
      lavh1 = lavh1, lavoptions = lavoptions
    )
    if (length(parscale) != length(x_unpack)) {
      parscale <- rep(1.0, length(x_unpack))
    }

    # repair degenerate variance starts: some starting values are
    # raw-metric constants (e.g., the 0.05 default for latent variances);
    # when the marker has a large variance, such a start is (almost) zero
    # in the standardized metric, which puts the start on the boundary of
    # the positive-definite region and can derail the optimizer; give
    # those the standardized-world default start (0.05) instead
    if (lavmodel@ceq.simple.only) {
      keep <- lavpartable$free > 0L & !duplicated(lavpartable$free)
    } else {
      keep <- lavpartable$free > 0L
    }
    is_var <- (lavpartable$op == "~~" &
      lavpartable$lhs == lavpartable$rhs)[keep]
    small_idx <- which(is_var & abs(x_unpack * parscale) < 0.01)
    small_idx <- setdiff(small_idx, h1_sat_idx)
    if (length(small_idx) > 0L) {
      x_unpack[small_idx] <- 0.05 / parscale[small_idx]
    }
  }
  if (debug) {
    cat("parscale = ", parscale, "\n")
  }

  # 1b. pd_lv = TRUE (new in 0.7-3): the optimizer works with the elements
  # of the Cholesky factor of (the blocks of) PSI, instead of the free
  # elements of PSI itself; see lav_model_pd.R. This is the innermost
  # transformation: it is undone right before the objective, the gradient
  # and the constraint functions are evaluated. From here on, x_unpack is
  # in the 'Cholesky' metric.
  pd <- NULL
  if (lav_model_pd_on(lavoptions) &&
      (is.null(lavoptions$optim.method) ||
       toupper(lavoptions$optim.method) != "NONE")) {
    pd <- lav_model_pd_setup(lavmodel = lavmodel, lavpartable = lavpartable,
                             lavoptions = lavoptions)
  }
  pd_flag <- !is.null(pd)
  pd_glist <- NULL
  if (pd_flag) {
    x_unpack <- lav_model_pd_to_cholesky(x_unpack, pd = pd)
    # the starting values of the (co)variances of the latent variables
    # may have changed (if they were not positive definite)
    pd_glist <- lav_model_x2glist(lavmodel,
      x = lav_model_pd_to_model(x_unpack, pd = pd))
    parscale_model <- parscale
    parscale <- lav_model_pd_parscale(parscale, pd = pd)
  }

  # penalty terms? (new in 0.7-4); they are added to the objective function
  # (and its gradient) in the metric of the model: after unscaling,
  # unpacking and the pd_lv back-transformation; see lav_penalty.R
  lavpenalty <- lav_penalty_setup(
    lavmodel = lavmodel, lavpartable = lavpartable,
    lavsamplestats = lavsamplestats, lavoptions = lavoptions
  )
  pen_flag <- !is.null(lavpenalty)

  # penalty terms with a kink at zero (lasso, enet): the penalized
  # quantities (parameters minus their target, or the differences between
  # the two sides of the penalized equalities) are either held at zero
  # (lower = upper), or released on one side of zero (a one-sided bound);
  # see kink_loop() below; to do this, every penalized quantity must be an
  # element of the vector that is seen by the optimizer: if this is not the
  # case (penalized equalities, or linear equality constraints), we use
  # another basis for the (packed) parameter space, where the penalized
  # quantities are the first elements: this replaces eq.constraints.K and
  # eq.constraints.k0 (in this function only); see lav_penalty_kink_coord()
  kink <- NULL
  if (pen_flag) {
    kink <- lav_penalty_kink_info(lavpenalty)
  }
  kink_none <- !is.null(lavoptions$optim.method) &&
    toupper(lavoptions$optim.method) == "NONE"
  kink_flag <- !is.null(kink) && !kink_none
  kink_mix <- FALSE
  eq_orig <- lavmodel@eq.constraints
  eq_kinv <- NULL
  if (kink_flag) {
    lav_penalty_kink_check(lavmodel = lavmodel, lavoptions = lavoptions)
    if (pd_flag && any(kink$jac[, pd$x_idx] != 0)) {
      lav_msg_stop(gettext(
        "lasso (and enet) penalty terms are not available for the
         (co)variances of the latent variables if pd_lv = TRUE."))
    }
    kink_coord <- lav_penalty_kink_coord(
      kink,
      k = if (eq_orig) lavmodel@eq.constraints.K else NULL,
      k0 = if (eq_orig) lavmodel@eq.constraints.k0 else NULL
    )
    kink$zidx <- kink_coord$zidx
    kink$direct <- kink_coord$direct
    kink$mix_idx <- kink_coord$mix_idx
    if (kink_coord$mix) {
      kink_mix <- TRUE
      eq_kinv <- kink_coord$kinv
      lavmodel@eq.constraints <- TRUE
      lavmodel@eq.constraints.K <- kink_coord$k
      lavmodel@eq.constraints.k0 <- kink_coord$k0
    }
  }

  # 2. pack (apply equality constraints)
  eq_pack <- function(x) {
    if (kink_mix) {
      as.numeric(eq_kinv %*% (x - lavmodel@eq.constraints.k0))
    } else if (lavmodel@eq.constraints &&
               ncol(lavmodel@eq.constraints.K) > 0L) {
      as.numeric((x - lavmodel@eq.constraints.k0) %*%
        lavmodel@eq.constraints.K)
    } else {
      x
    }
  }
  x_pack <- eq_pack(x_unpack)

  # 3. scale (in the packed metric)
  scale <- lav_model_est_parscale_pack(
    parscale = parscale, lavmodel = lavmodel
  )
  if (length(scale) != length(x_pack)) {
    scale <- rep(1.0, length(x_pack))
  }
  scaling <- any(scale != 1.0)

  # final starting values for optimizer
  start_x <- x_pack * scale
  if (debug) {
    cat("start.x = ", start_x, "\n")
  }

  # user-specified bounds? (new in 0.6-2)
  if (is.null(lavpartable$lower)) {
    lower <- -Inf
  } else {
    if (lavmodel@ceq.simple.only) {
      free_idx <- which(lavpartable$free > 0L &
        !duplicated(lavpartable$free))
      lower <- lavpartable$lower[free_idx]
    } else if (eq_orig) {
      # bounds have no effect any longer....
      # 0.6-19 -> we switch to constrained estimation
      #lav_msg_warn(gettext(
      #  "bounds have no effect in the presence of linear
      #          equality constraints"))
      lower <- -Inf
    } else {
      lower <- lavpartable$lower[lavpartable$free > 0L]
    }
  }
  if (is.null(lavpartable$upper)) {
    upper <- +Inf
  } else {
    if (lavmodel@ceq.simple.only) {
      free_idx <- which(lavpartable$free > 0L &
        !duplicated(lavpartable$free))
      upper <- lavpartable$upper[free_idx]
    } else if (eq_orig) {
      # bounds have no effect any longer....
      if (is.null(lavpartable$lower)) {
        # bounds have no effect any longer....
        # 0.6-19 -> we switch to constrained estimation
        #lav_msg_warn(gettext(
        # "bounds have no effect in the presence of linear
        #          equality constraints"))
      }
      upper <- +Inf
    } else {
      upper <- lavpartable$upper[lavpartable$free > 0L]
    }
  }

  # the optimizer iterates in the u = p * scale metric, so the box
  # constraints must be transformed as well (scale > 0, so the bounds
  # keep their orientation)
  if (scaling) {
    if (length(lower) %in% c(1L, length(scale))) {
      lower <- lower * scale
    }
    if (length(upper) %in% c(1L, length(scale))) {
      upper <- upper * scale
    }
  }

  # check for inconsistent lower/upper bounds
  # this may happen if we have equality constraints; qr() may switch
  # the sign...
  bad_idx <- which(lower > upper)
  if (length(bad_idx) > 0L) {
    # switch
    # tmp <- lower[bad.idx]
    # lower[bad.idx] <- upper[bad.idx]
    # upper[bad.idx] <- tmp
    lower[bad_idx] <- -Inf
    upper[bad_idx] <- +Inf
  }

  # pd_lv = TRUE: the bounds of the (co)variances of the latent variables
  # do not apply to the elements of the Cholesky factor
  if (pd_flag) {
    if (length(lower) == length(start_x)) {
      lower[pd$x_idx] <- -Inf
    }
    if (length(upper) == length(start_x)) {
      upper[pd$x_idx] <- +Inf
    }
  }

  # new in 0.7-1: fix the parameters of saturated blocks at their h1
  # values during optimization, by forcing lower == upper == start
  if (length(h1_sat_idx) > 0L) {
    lower <- rep(lower, length.out = length(start_x))
    upper <- rep(upper, length.out = length(start_x))
    lower[h1_sat_idx] <- upper[h1_sat_idx] <- start_x[h1_sat_idx]
  }

  # a non-finite objective value (eg a non-positive-definite Sigma) is
  # replaced by this large finite value (see the L-BFGS-B branch below)
  fx_cap <- 1e20

  # penalty terms with a kink at zero (lasso, enet): the starting state
  if (kink_flag) {
    lower <- rep(lower, length.out = length(start_x))
    upper <- rep(upper, length.out = length(start_x))
    if (kink_mix && any(is.finite(lower[kink$mix_idx]) |
                        is.finite(upper[kink$mix_idx]))) {
      lav_msg_stop(gettext(
        "a parameter that is involved in a penalized equality with a lasso
         (or enet) penalty can not have (finite) bounds."))
    }
    # the position of the penalized quantities in the vector of the
    # optimizer, and the value where they are held
    kink$target_x <- ifelse(kink$direct, kink$target, 0) * scale[kink$zidx]
    kink$lower0 <- lower[kink$zidx]
    kink$upper0 <- upper[kink$zidx]
    if (any(kink$target_x < kink$lower0 | kink$target_x > kink$upper0)) {
      lav_msg_stop(gettext(
        "the target of a parameter with a lasso (or enet) penalty is outside
         the bounds of this parameter."))
    }
    # (declared) sign: 0 = held, -1/+1 = released on this side of zero
    #
    # if the starting values are estimates (a warm start: start = a fitted
    # object, or lavPenaltyPath()), the quantities that are zero are held,
    # and the others are released; otherwise they are all held first (the
    # restricted model)
    u_start <- start_x[kink$zidx] - kink$target_x
    u_start[abs(u_start) <= 1e-10 * scale[kink$zidx]] <- 0
    kink$sgn <- sign(u_start)
    # the group lasso: the quantities of a set are either all held (0), or
    # they are all free (2: no bounds)
    for (g in unique(kink$grp[kink$grp > 0L])) {
      g_idx <- which(kink$grp == g)
      kink$sgn[g_idx] <- if (any(u_start[g_idx] != 0)) 2 else 0
    }
    if (is.character(lavoptions$start) && !isTRUE(lavoptions$.pen_warm)) {
      kink$sgn <- numeric(length(kink$zidx))
    }
    # a run with random starting values (rstarts): the starting state is
    # random too (otherwise every run would start from the same state, and
    # end in the same solution): a quantity (or a set) is held with
    # probability one half; otherwise it is released on a random side of
    # zero, at a random distance: between 0.1 and 2 times the value beyond
    # which the penalty is (almost) flat (the cap of the capped L1 penalty,
    # gamma * lambda for scad and mcp, gamma for lsp; 1 if there is no such
    # value), so that all the regions of a penalty that is not convex are
    # visited (not for a refit, where the state is given)
    if (identical(start, "random") && is.null(lavoptions$.pen_refit)) {
      nq <- length(kink$zidx)
      u_knot <- ifelse(is.na(kink$knot), 1, kink$knot) * scale[kink$zidx]
      u_rand <- ifelse(runif(nq) < 0.5, -1, 1) * runif(nq, 0.1, 2) * u_knot
      # (inside the bounds of the parameter)
      u_lo <- kink$lower0 - kink$target_x
      u_up <- kink$upper0 - kink$target_x
      flip <- (u_rand < 0 & u_lo >= 0) | (u_rand > 0 & u_up <= 0)
      u_rand[flip] <- -u_rand[flip]
      u_rand <- pmin(pmax(u_rand, u_lo / 2), u_up / 2)
      held <- runif(nq) < 0.5
      for (g in unique(kink$grp[kink$grp > 0L])) {
        g_idx <- which(kink$grp == g)
        held[g_idx] <- held[g_idx[1L]]
      }
      u_rand[held] <- 0
      u_start <- u_rand
      kink$sgn <- ifelse(kink$grp > 0L, 2 * (u_start != 0), sign(u_start))
      start_x[kink$zidx] <- kink$target_x + u_start
    }
    # the capped L1 penalty: a second kink at |u| = cap; a released
    # quantity is either in the inner region (|u| <= cap, where the penalty
    # is |u|), or in the outer region (|u| >= cap, where the penalty is
    # constant): out = TRUE
    kink$cap_x <- kink$cap * scale[kink$zidx]
    kink$out <- abs(kink$sgn) == 1 & abs(u_start) > kink$cap_x
    # (is the cap inside the bounds of the parameter?)
    kink$cap_ok <- is.finite(kink$cap_x) &
      kink$target_x + kink$cap_x < kink$upper0 &
      kink$target_x - kink$cap_x > kink$lower0
    kink$out[!kink$cap_ok] <- FALSE
    start_x[kink$zidx[kink$sgn == 0]] <- kink$target_x[kink$sgn == 0]
    lavpenalty$sgn <- numeric(lavpenalty$npar)
    lavpenalty$sgn_con <- numeric(max(c(0L, kink$con), na.rm = TRUE))
    lavpenalty$cap_out <- logical(lavpenalty$npar)
    lavpenalty$cap_out_con <- logical(length(lavpenalty$sgn_con))
  }
  # set the bounds for the current state
  kink_bounds <- function() {
    sgn <- kink$sgn
    out <- kink$out & abs(sgn) == 1
    inn <- !out & abs(sgn) == 1 & kink$cap_ok
    lo <- ifelse(sgn >= 0 & sgn < 2, kink$target_x, kink$lower0)
    up <- ifelse(sgn <= 0, kink$target_x, kink$upper0)
    # inner region: the cap is the other bound; outer region: the cap
    # replaces the target
    up[inn & sgn > 0] <- (kink$target_x + kink$cap_x)[inn & sgn > 0]
    lo[inn & sgn < 0] <- (kink$target_x - kink$cap_x)[inn & sgn < 0]
    lo[out & sgn > 0] <- (kink$target_x + kink$cap_x)[out & sgn > 0]
    up[out & sgn < 0] <- (kink$target_x - kink$cap_x)[out & sgn < 0]
    lower[kink$zidx] <<- lo
    upper[kink$zidx] <<- up
    is_par <- !is.na(kink$par) & kink$grp == 0L
    is_con <- is.na(kink$par) & kink$grp == 0L
    lavpenalty$sgn[kink$par[is_par]] <<- kink$sgn[is_par]
    lavpenalty$sgn_con[kink$con[is_con]] <<- kink$sgn[is_con]
    lavpenalty$cap_out[kink$par[is_par]] <<- out[is_par]
    lavpenalty$cap_out_con[kink$con[is_con]] <<- out[is_con]
    invisible(NULL)
  }
  if (kink_flag) {
    kink_bounds()
  }

  # function to be minimized
  # penalty = FALSE: do not add the penalty terms (if any)
  objective_function <- function(x, verbose = FALSE, inf_to_max = FALSE,
                                 debug = FALSE, penalty = TRUE) {
    # 3. standard deviations to variances
    # WARNING: x is still packed here!
    # if(lavoptions$optim.var.transform == "sqrt" &&
    #   length(lavmodel@x.free.var.idx) > 0L) {
    #    #x[lavmodel@x.free.var.idx] <- tan(x[lavmodel@x.free.var.idx])
    #    x.var <- x[lavmodel@x.free.var.idx]
    #    x.var.sign <- sign(x.var)
    #    x[lavmodel@x.free.var.idx] <- x.var.sign * (x.var * x.var) # square!
    # }

    # 3. unscale
    x <- x / scale

    # 2. unpack
    if (lavmodel@eq.constraints) {
      x <- as.numeric(lavmodel@eq.constraints.K %*% x) +
        lavmodel@eq.constraints.k0
    }

    # 1b. pd_lv: Cholesky metric -> original metric
    if (pd_flag) {
      x <- lav_model_pd_to_model(x, pd = pd)
    }

    # update GLIST (change `state') and make a COPY!
    glist <- lav_model_x2glist(lavmodel, x = x)

    fx <- lav_model_objective(
      lavmodel = lavmodel,
      glist = glist,
      lavsamplestats = lavsamplestats,
      lavdata = lavdata,
      lavcache = lavcache
    )

    # only for PML: divide by N (to speed up convergence)
    if (estimator == "PML") {
      fx <- fx / lavsamplestats@ntotal
    }

    # penalty terms (the attributes of fx are kept)
    if (pen_flag && penalty) {
      fx <- fx + lav_penalty_value(lavpenalty, x = x)
    }

    if (debug || verbose) {
      cat("  objective function  = ",
        sprintf("%18.16f", fx), "\n",
        sep = ""
      )
    }
    if (debug) {
      # cat("Current unconstrained parameter values =\n")
      # tmp.x <- lav_model_get_parameters(lavmodel, glist=GLIST, type="unco")
      # print(tmp.x); cat("\n")
      cat("Current free parameter values =\n")
      print(x)
      cat("\n")
    }

    if (lavoptions$optim.partrace) {
      penv$PARTRACE <- rbind(penv$PARTRACE, c(fx, x))
    }

    # for L-BFGS-B
    # if(infToMax && is.infinite(fx)) fx <- 1e20
    if (!is.finite(fx)) {
      fx_group <- attr(fx, "fx.group")
      fx <- fx_cap
      attr(fx, "fx.group") <- fx_group # only for lav_model_fit()
    }

    fx
  }

  # model_metric = TRUE (pd_lv only): skip the chain rule of the Cholesky
  # reparameterization, and return the gradient with respect to the
  # original parameters
  gradient_function <- function(x, verbose = FALSE, inf_to_max = FALSE,
                                debug = FALSE, model_metric = FALSE) {
    # transform variances back
    # if(lavoptions$optim.var.transform == "sqrt" &&
    #   length(lavmodel@x.free.var.idx) > 0L) {
    #    #x[lavmodel@x.free.var.idx] <- tan(x[lavmodel@x.free.var.idx])
    #    x.var <- x[lavmodel@x.free.var.idx]
    #    x.var.sign <- sign(x.var)
    #    x[lavmodel@x.free.var.idx] <- x.var.sign * (x.var * x.var) # square!
    # }

    # 3. unscale
    x <- x / scale

    # 2. unpack
    if (lavmodel@eq.constraints) {
      x <- as.numeric(lavmodel@eq.constraints.K %*% x) +
        lavmodel@eq.constraints.k0
    }

    # 1b. pd_lv: Cholesky metric -> original metric
    if (pd_flag) {
      x_pd <- x
      x <- lav_model_pd_to_model(x_pd, pd = pd)
    }

    # update GLIST (change `state') and make a COPY!
    glist <- lav_model_x2glist(lavmodel, x = x)

    dx <- lav_model_grad(
      lavmodel = lavmodel,
      glist = glist,
      lavsamplestats = lavsamplestats,
      lavdata = lavdata,
      lavcache = lavcache,
      type = "free",
      group_weight = group_weight, ### check me!!
      ceq_simple = lavmodel@ceq.simple.only
    )

    # penalty terms
    if (pen_flag) {
      dx <- dx + lav_penalty_gradient(lavpenalty, x = x)
    }

    if (debug) {
      cat("Gradient function (analytical) =\n")
      print(dx)
      cat("\n")
    }

    # 1b. pd_lv: chain rule (original metric -> Cholesky metric)
    if (pd_flag && !model_metric) {
      dx <- lav_model_pd_gradient(dx, x_pd = x_pd, pd = pd)
    }

    # 2. pack
    if (lavmodel@eq.constraints) {
      dx <- as.numeric(dx %*% lavmodel@eq.constraints.K)
    }

    # 3. scale (note: divide, not multiply!)
    dx <- dx / scale

    # 3. transform variances back
    # if(lavoptions$optim.var.transform == "sqrt" &&
    #   length(lavmodel@x.free.var.idx) > 0L) {
    #    x.var <- x[lavmodel@x.free.var.idx] # here in 'var' metric
    #    x.var.sign <- sign(x.var)
    #    x.var <- abs(x.var)
    #    x.sd <- sqrt(x.var)
    #    dx[lavmodel@x.free.var.idx] <-
    #        ( 2 * x.var.sign * dx[lavmodel@x.free.var.idx] * x.sd )
    # }

    # only for PML: divide by N (to speed up convergence)
    if (estimator == "PML") {
      dx <- dx / lavsamplestats@ntotal
    }

    if (debug) {
      cat("Gradient function (analytical, after eq.constraints.K) =\n")
      print(dx)
      cat("\n")
    }

    dx
  }

  gradient_function_numerical <- function(x, verbose = FALSE, debug = FALSE) {
    # NOTE: no need to 'transform' anything here (var/eq)
    # this is done anyway in objective_function

    # numerical approximation using the Richardson method
    npar <- length(x)
    h <- 10e-6
    dx <- numeric(npar)

    ## FIXME: call lav_model_objective directly!!
    for (i in 1:npar) {
      x_left <- x_left2 <- x_right <- x_right2 <- x
      x_left[i] <- x[i] - h
      x_left2[i] <- x[i] - 2 * h
      x_right[i] <- x[i] + h
      x_right2[i] <- x[i] + 2 * h
      fx_left <- objective_function(x_left, verbose = FALSE, debug = FALSE)
      fx_left2 <- objective_function(x_left2, verbose = FALSE, debug = FALSE)
      fx_right <- objective_function(x_right, verbose = FALSE, debug = FALSE)
      fx_right2 <- objective_function(x_right2, verbose = FALSE, debug = FALSE)
      dx[i] <- (fx_left2 - 8 * fx_left + 8 * fx_right - fx_right2) / (12 * h)
    }

    # dx <- lavGradientC(func=objective_function, x=x)
    # does not work if pnorm is involved... (eg PML)

    if (debug) {
      cat("Gradient function (numerical) =\n")
      print(dx)
      cat("\n")
    }

    dx
  }

  gradient_function_numerical_complex <- function(x, verbose = FALSE, debug = FALSE) { # nolint
    dx <- Re(lav_func_grad_complex(
      func = objective_function, x = x,
      h = sqrt(.Machine$double.eps)
    ))
    # does not work if pnorm is involved... (eg PML)

    if (debug) {
      cat("Gradient function (numerical complex) =\n")
      print(dx)
      cat("\n")
    }

    dx
  }


  # pd_lv = TRUE: when the optimizer has stopped, check the first-order
  # conditions in the original metric (on the boundary -- a singular PSI
  # block -- this includes the sign of the multipliers); if this is not a
  # solution, return a better point (x and the result: in the metric of
  # the optimizer), or NULL
  pd_escape_function <- function(x, fx) {
    # optimizer metric -> original metric
    to_model <- function(x) {
      x <- x / scale
      if (lavmodel@eq.constraints) {
        x <- as.numeric(lavmodel@eq.constraints.K %*% x) +
          lavmodel@eq.constraints.k0
      }
      lav_model_pd_to_model(x, pd = pd)
    }
    # original metric -> optimizer metric
    to_optim <- function(x) {
      x <- lav_model_pd_to_cholesky(x, pd = pd)
      eq_pack(x) * scale
    }
    fn <- function(x) {
      out <- as.numeric(objective_function(to_optim(x)))
      if (!is.finite(out) || out >= fx_cap) Inf else out
    }
    # gradient with respect to the original (unpacked) parameters
    gr <- function(x) {
      dx <- lav_model_grad(
        lavmodel = lavmodel,
        glist = lav_model_x2glist(lavmodel, x = x),
        lavsamplestats = lavsamplestats,
        lavdata = lavdata,
        lavcache = lavcache,
        type = "free",
        group_weight = group_weight,
        ceq_simple = lavmodel@ceq.simple.only
      )
      if (pen_flag) {
        dx <- dx + lav_penalty_gradient(lavpenalty, x = x)
      }
      dx
    }
    x_model <- to_model(x)
    # reference: the largest model-implied variance (per block)
    var_ref <- try(sapply(
      lav_model_sigma(lavmodel,
                      glist = lav_model_x2glist(lavmodel, x = x_model)),
      function(sigma) max(diag(sigma))
    ), silent = TRUE)
    if (inherits(var_ref, "try-error") || !is.numeric(var_ref)) {
      var_ref <- NULL
    }
    out <- lav_model_pd_escape(x_model, fx = as.numeric(fx),
                               dx = gr(x_model), pd = pd, fn = fn, gr = gr,
                               var_ref = var_ref,
                               tol_dx = lavoptions$optim.dx.tol)
    if (is.null(out)) {
      return(NULL)
    }
    list(par = to_optim(out$x), fx = out$fx, names = out$names)
  }

  # pd_lv = TRUE: a zero gradient in the 'Cholesky' metric does not imply
  # that we have a solution if a PSI block is (nearly) singular: the
  # optimizer may be trapped on the plateau that surrounds the boundary.
  # If the first-order conditions do not hold in the original metric, we
  # move along a descent direction in that metric (the objective function
  # decreases), and start the optimizer again; because the objective
  # function decreases in every round, this can not cycle; see
  # lav_model_pd_block_descent() and lav_model_pd_escape()
  #
  #   - optim_out: the output of nlminb() or optim()
  #   - fx_name:   the element of optim_out that contains the objective
  #   - rerun:     function(start), runs the optimizer again
  #   - monotone:  the optimizer never returns a point that is worse than
  #                its starting point (not so with nonlinear constraints)
  #
  # returns the (last) output of the optimizer, with an extra element
  # pd_iterations: the number of iterations of the extra runs
  pd_escape_loop <- function(optim_out, fx_name = "objective", rerun = NULL,
                             monotone = TRUE, max_rounds = 10L) {
    extra <- 0L
    pd_round <- 0L
    while (optim_out$convergence == 0L && pd_round < max_rounds) {
      pd_round <- pd_round + 1L
      fx_old <- optim_out[[fx_name]]
      if (is.null(fx_old)) { # nlminb_constr()
        fx_old <- as.numeric(objective_function(optim_out$par))
      }
      esc <- try(pd_escape_function(optim_out$par, fx_old), silent = TRUE)
      if (inherits(esc, "try-error") || is.null(esc)) {
        break
      }
      if (verbose) {
        cat("  pd_lv: the optimizer stopped (",
            paste(esc$names, collapse = " "), "), but this is not a",
            "solution in the original metric;\n         moving on: fx = ",
            fx_old, " -> ", esc$fx,
            "; restarting the optimizer:\n")
      }
      optim_new <- rerun(esc$par)
      extra <- extra + if (is.null(optim_new$iterations)) {
        optim_new$counts[1]
      } else {
        optim_new$iterations
      }
      if (monotone && (!is.finite(optim_new[[fx_name]]) ||
                       optim_new[[fx_name]] > esc$fx)) {
        # (this should not happen) keep the escape point
        optim_new$par <- esc$par
        optim_new[[fx_name]] <- esc$fx
        optim_new$convergence <- 1L
      }
      optim_out <- optim_new
      if (verbose) {
        cat("  convergence status (0=ok): ", optim_out$convergence, "\n")
        cat("  optimizer message says: ", optim_out$message, "\n")
      }
    }
    optim_out$pd_iterations <- extra
    optim_out
  }

  # penalty terms with a kink at zero (lasso, enet): when the optimizer has
  # stopped, update the state of the penalized parameters:
  #   - a released parameter that is on its bound (the target) is held;
  #   - a held parameter is released if the first-order condition does not
  #     hold: |gradient| > threshold (the gradient is the one of the smooth
  #     part of the objective function, in the metric of the model); the
  #     parameter moves in the direction where the objective decreases;
  #   - if nothing changes: the released parameters that are almost at
  #     their target are held (once): the optimizer stops when the changes
  #     are small, and may stop just before a parameter reaches its bound;
  #     if such a parameter should not be held, it is released again in the
  #     next round (but only if the violation is not marginal)
  # and start the optimizer again, until nothing changes
  #
  # the group lasso: the quantities of a set are held or released together;
  # a set is released if the norm of the gradient (divided by the weights)
  # is larger than the threshold; a released set has no bounds (the penalty
  # is smooth, unless all the quantities are zero), and starts with a small
  # step in the direction of steepest descent; a released set with a norm
  # that is almost zero is held (once)
  #
  #   - optim_out: the output of nlminb()
  #   - rerun:     function(start), runs the optimizer again (with the
  #                current values of lower and upper)
  #
  # returns the (last) output of the optimizer, with an extra element
  # kink_iterations: the number of iterations of the extra runs
  # the thresholds for the vector x of the optimizer
  kink_thr <- function(x) {
    if (is.null(kink$sterm) || !any(kink$sterm > 0L)) {
      return(kink$thr)
    }
    x <- x / scale
    if (lavmodel@eq.constraints) {
      x <- as.numeric(lavmodel@eq.constraints.K %*% x) +
        lavmodel@eq.constraints.k0
    }
    if (pd_flag) {
      x <- lav_model_pd_to_model(x, pd = pd)
    }
    lav_penalty_kink_thr(lavpenalty, kink = kink, x = x)
  }
  kink_loop <- function(optim_out, rerun = NULL, max_rounds = 200L) {
    extra <- 0L
    kink_round <- 0L
    idx <- kink$zidx
    pruned <- logical(length(idx))
    grp_ids <- unique(kink$grp[kink$grp > 0L])
    tol_rel <- 1e-07
    tol_abs <- 1e-07
    tol_prune <- 1e-04
    repeat {
      if (optim_out$convergence != 0L) {
        # the group lasso: if the solution for a released set is zero, the
        # optimizer converges to a point where the penalty is not
        # differentiable, and it may fail; hold the released sets with a
        # small norm (once), and try again
        x <- optim_out$par
        u <- x[idx] - kink$target_x
        g_small <- integer(0L)
        for (g in grp_ids) {
          g_idx <- which(kink$grp == g)
          if (kink$sgn[g_idx[1L]] == 2 && !pruned[g_idx[1L]] &&
              sqrt(sum((kink$wq[g_idx] * u[g_idx] /
                          scale[idx[g_idx]])^2)) < 0.01) {
            g_small <- c(g_small, g)
          }
        }
        if (length(g_small) == 0L || kink_round > max_rounds) {
          break
        }
        kink_round <- kink_round + 1L
        small <- kink$grp %in% g_small
        kink$sgn[small] <<- 0
        pruned[small] <- TRUE
        x[idx[small]] <- kink$target_x[small]
        kink_bounds()
        if (verbose) {
          cat("  lasso/enet round ", kink_round, ": the optimizer did not ",
              "converge; holding ", length(g_small), " set(s) with a small",
              " norm; restarting the optimizer:\n", sep = "")
        }
        optim_out <- rerun(x)
        extra <- extra + optim_out$iterations
        next
      }
      kink_round <- kink_round + 1L
      x <- optim_out$par
      u <- x[idx] - kink$target_x
      sgn <- kink$sgn
      # released, but on the bound: hold
      hit <- sgn != 0 & sgn != 2 & u * sgn <= 0
      sgn[hit] <- 0
      kink$sgn <<- sgn
      kink$out[sgn == 0] <<- FALSE
      kink_bounds()
      # held: first-order condition?
      dx <- gradient_function(x)[idx] * scale[idx]
      # (the thresholds: fixed, unless a parameter is penalized in a
      # standardized metric)
      thr_x <- kink_thr(x)
      slack <- abs(dx) - thr_x
      viol <- sgn == 0 & kink$grp == 0L &
        slack > tol_rel * thr_x + tol_abs
      # the group lasso: the norm per set
      g_viol <- g_tiny <- integer(0L)
      for (g in grp_ids) {
        g_idx <- which(kink$grp == g)
        if (sgn[g_idx[1L]] == 0) {
          g_norm <- sqrt(sum((dx[g_idx] / kink$wq[g_idx])^2))
          if (g_norm - thr_x[g_idx[1L]] >
              tol_rel * thr_x[g_idx[1L]] + tol_abs) {
            g_viol <- c(g_viol, g)
          }
        } else if (!pruned[g_idx[1L]] &&
                   sqrt(sum((kink$wq[g_idx] * u[g_idx] /
                               scale[idx[g_idx]])^2)) < tol_prune) {
          g_tiny <- c(g_tiny, g)
        }
      }
      # the capped L1 penalty: a released quantity that is on the cap
      # moves to the other region if the gradient (of the current region)
      # points to that region
      on_cap <- abs(sgn) == 1 & kink$cap_ok &
        abs(abs(u) - kink$cap_x) <= 1e-10 * kink$cap_x
      to_out <- on_cap & !kink$out & sgn * dx < -tol_abs
      to_inn <- on_cap & kink$out & sgn * dx > tol_abs
      swap <- to_out | to_inn
      kink$out[swap] <<- !kink$out[swap]
      tiny <- logical(length(idx))
      if (any(viol) || length(g_viol) > 0L || any(swap)) {
        sgn[viol] <- -sign(dx[viol])
        for (g in g_viol) {
          g_idx <- which(kink$grp == g)
          sgn[g_idx] <- 2
          x[idx[g_idx]] <- kink$target_x[g_idx] - 1e-03 *
            scale[idx[g_idx]] * dx[g_idx] / sqrt(sum(dx[g_idx]^2))
        }
        viol <- viol | kink$grp %in% g_viol
      } else {
        tiny <- (sgn != 0 & kink$grp == 0L & !pruned &
                   abs(u) < tol_prune * scale[idx]) | kink$grp %in% g_tiny
        if (!any(tiny)) {
          break
        }
        sgn[tiny] <- 0
        kink$out[tiny] <<- FALSE
        pruned[tiny] <- TRUE
        x[idx[tiny]] <- kink$target_x[tiny]
      }
      if (verbose) {
        cat("  lasso/enet round ", kink_round, ": held ", sum(hit),
            ", released ", sum(viol), ", almost at target (held) ",
            sum(tiny), ", crossed the cap ", sum(swap),
            "; restarting the optimizer:\n", sep = "")
      }
      kink$sgn <<- sgn
      kink_bounds()
      if (kink_round > max_rounds) {
        optim_out$convergence <- 1L
        optim_out$message <- "lasso/enet: too many rounds"
        break
      }
      optim_out <- rerun(x)
      extra <- extra + optim_out$iterations
      if (verbose) {
        cat("  convergence status (0=ok): ", optim_out$convergence, "\n")
        cat("  optimizer message says: ", optim_out$message, "\n")
      }
    }
    optim_out$kink_iterations <- extra
    optim_out
  }

  # check if the initial values produce a positive definite Sigma
  # to begin with -- but only for estimator="ML"
  if (estimator %in% c("ML", "FML", "MML")) {
    sigma_hat <- lav_model_sigma(lavmodel, glist = pd_glist, extra = TRUE)
    for (g in 1:ngroups) {
      if (!attr(sigma_hat[[g]], "po")) {
        group_txt <-
          if (ngroups > 1) gettextf(" in group %s.", g) else "."
        if (debug) {
          print(sigma_hat[[g]][, ])
        }
        lav_msg_warn(gettext(
          "initial model-implied matrix (Sigma) is not positive definite;
          check your model and/or starting parameters"), group_txt)
        x <- start_x
        fx <- as.numeric(NA)
        attr(fx, "fx.group") <- rep(as.numeric(NA), ngroups)
        attr(x, "converged") <- FALSE
        attr(x, "iterations") <- 0L
        attr(x, "control") <- lavoptions$control
        attr(x, "fx") <- fx
        return(x)
      }
    }
  }


  # nlminb's own scale heuristic (unchanged since 0.5): parameters that
  # start above 1 (in absolute value) are scaled by 1/|start|
  scale_1 <- rep(1.0, length(start_x))
  idx <- which(abs(start_x) > 1.0)
  if (length(idx) > 0L) {
    scale_1[idx] <- abs(1.0 / start_x[idx])
  }
  if (debug) {
    cat("SCALE = ", scale_1, "\n")
  }


  # evaluate the objective at the starting values (verbose/debug output)
  fx <- objective_function(start_x, verbose = verbose, debug = debug)

  # first some nelder mead steps? (default = FALSE)
  init_nelder_mead <- lavoptions$optim.init_nelder_mead

  # gradient: analytic, numerical or NULL?
  if (is.character(lavoptions$optim.gradient)) {
    if (lavoptions$optim.gradient %in% c("analytic", "analytical")) {
      gradient <- gradient_function
    } else if (lavoptions$optim.gradient %in% c("numerical", "numeric")) {
      gradient <- gradient_function_numerical
    } else if (lavoptions$optim.gradient %in% c("numeric.complex", "complex")) {
      gradient <- gradient_function_numerical_complex
    } else if (lavoptions$optim.gradient %in% c("NULL", "null")) {
      gradient <- NULL
    } else {
      lav_msg_warn(gettext("gradient should be analytic, numerical or NULL"))
    }
  } else if (is.logical(lavoptions$optim.gradient)) {
    if (lavoptions$optim.gradient) {
      gradient <- gradient_function
    } else {
      gradient <- NULL
    }
  } else if (is.null(lavoptions$optim.gradient)) {
    gradient <- gradient_function
  }


  # default optimizer
  if (length(lavmodel@ceq.nonlinear.idx) == 0L &&
      (lavmodel@cin.simple.only || (length(lavmodel@cin.linear.idx)    == 0L &&
                                    length(lavmodel@cin.nonlinear.idx) == 0L))
     ) {
    if (is.null(lavoptions$optim.method)) {
      optimizer <- "NLMINB"
      # OPTIMIZER <- "BFGS"  # slightly slower, no bounds; better scaling!
      # OPTIMIZER <- "L-BFGS-B"  # trouble with Inf values for fx!
    } else {
      optimizer <- toupper(lavoptions$optim.method)
      stopifnot(optimizer %in% c(
        "NLMINB0", "NLMINB1", "NLMINB2",
        "NLMINB", "BFGS", "L.BFGS.B", "NONE"
      ))
      if (optimizer == "NLMINB1") {
        optimizer <- "NLMINB"
      }
    }
  } else {
    if (is.null(lavoptions$optim.method)) {
      optimizer <- "NLMINB.CONSTR"
    } else {
      optimizer <- toupper(lavoptions$optim.method)
      stopifnot(optimizer %in% c("NLMINB.CONSTR", "NLMINB", "NONE"))
    }
    if (optimizer == "NLMINB") {
      optimizer <- "NLMINB.CONSTR"
    }
  }

  if (init_nelder_mead) {
    if (verbose) cat("  initial Nelder-Mead step:\n")
    # trace <- 0L
    # if (verbose) trace <- 1L
    optim_out <- optim(
      par = start_x,
      fn = objective_function,
      method = "Nelder-Mead",
      # control=list(maxit=10L,
      #             parscale=SCALE,
      #             trace=trace),
      hessian = FALSE,
      verbose = verbose, debug = debug
    )
    cat("\n")
    start_x <- optim_out$par
  }



  if (optimizer == "NLMINB0") {
    if (verbose)
      cat("  quasi-Newton steps using NLMINB0 (no analytic gradient):\n")
    # if(debug) control$trace <- 1L;
    control_nlminb <- list(
      eval.max = 20000L,
      iter.max = 10000L,
      trace = 0L,
      # abs.tol=1e-20, ### important!! fx never negative
      abs.tol = (.Machine$double.eps * 10),
      rel.tol = 1e-10,
      # step.min=2.2e-14, # in =< 0.5-12
      step.min = 1.0, # 1.0 in < 0.5-21
      step.max = 1.0,
      x.tol = 1.5e-8,
      xf.tol = 2.2e-14
    )
    control_nlminb <- modifyList(control_nlminb, lavoptions$control)
    control <- control_nlminb[c(
      "eval.max", "iter.max", "trace",
      "step.min", "step.max",
      "abs.tol", "rel.tol", "x.tol", "xf.tol"
    )]
    # cat("DEBUG: control = "); print(str(control.nlminb)); cat("\n")
    optim_out <- nlminb(
      start = start_x,
      objective = objective_function,
      gradient = NULL,
      lower = lower,
      upper = upper,
      control = control,
      scale = scale_1,
      verbose = verbose, debug = debug
    )
    if (verbose) {
      cat("  convergence status (0=ok): ", optim_out$convergence, "\n")
      cat("  nlminb message says: ", optim_out$message, "\n")
      cat("  number of iterations: ", optim_out$iterations, "\n")
      cat(
        "  number of function evaluations [objective, gradient]: ",
        optim_out$evaluations, "\n"
      )
    }

    # try again
    if (optim_out$convergence != 0L) {
      optim_out <- nlminb(
        start = start_x,
        objective = objective_function,
        gradient = NULL,
        lower = lower,
        upper = upper,
        control = control,
        scale = scale_1,
        verbose = verbose, debug = debug
      )
    }

    iterations <- optim_out$iterations
    x <- optim_out$par
    if (optim_out$convergence == 0L) {
      converged <- TRUE
    } else {
      converged <- FALSE
    }
  } else if (optimizer == "NLMINB") {
    if (verbose) cat("  quasi-Newton steps using NLMINB:\n")
    # if(debug) control$trace <- 1L;
    control_nlminb <- list(
      eval.max = 20000L,
      iter.max = 10000L,
      trace = 0L,
      # abs.tol=1e-20, ### important!! fx never negative
      abs.tol = (.Machine$double.eps * 10),
      rel.tol = 1e-10,
      # step.min=2.2e-14, # in =< 0.5-12
      step.min = 1.0, # 1.0 in < 0.5-21
      step.max = 1.0,
      x.tol = 1.5e-8,
      xf.tol = 2.2e-14
    )
    control_nlminb <- modifyList(control_nlminb, lavoptions$control)
    control <- control_nlminb[c(
      "eval.max", "iter.max", "trace",
      "step.min", "step.max",
      "abs.tol", "rel.tol", "x.tol", "xf.tol"
    )]
    # cat("DEBUG: control = "); print(str(control.nlminb)); cat("\n")
    optim_out <- nlminb(
      start = start_x,
      objective = objective_function,
      gradient = gradient,
      lower = lower,
      upper = upper,
      control = control,
      scale = scale_1,
      verbose = verbose, debug = debug
    )
    if (verbose) {
      cat("  convergence status (0=ok): ", optim_out$convergence, "\n")
      cat("  nlminb message says: ", optim_out$message, "\n")
      cat("  number of iterations: ", optim_out$iterations, "\n")
      cat(
        "  number of function evaluations [objective, gradient]: ",
        optim_out$evaluations, "\n"
      )
    }

    iterations <- optim_out$iterations

    # pd_lv = TRUE: not a solution in the original metric?
    if (pd_flag && !is.null(gradient)) {
      optim_out <- pd_escape_loop(optim_out, fx_name = "objective",
        rerun = function(start) {
          nlminb(
            start = start,
            objective = objective_function,
            gradient = gradient,
            lower = lower,
            upper = upper,
            control = control,
            scale = scale_1,
            verbose = verbose, debug = debug
          )
        })
      iterations <- iterations + optim_out$pd_iterations
    }

    # penalty terms with a kink at zero (lasso, enet)
    if (kink_flag) {
      optim_out <- kink_loop(optim_out, rerun = function(start) {
        out <- nlminb(
          start = start,
          objective = objective_function,
          gradient = gradient,
          lower = lower,
          upper = upper,
          control = control,
          scale = scale_1,
          verbose = verbose, debug = debug
        )
        if (pd_flag) {
          out_pd <- pd_escape_loop(out, fx_name = "objective",
            rerun = function(start) {
              nlminb(
                start = start,
                objective = objective_function,
                gradient = gradient,
                lower = lower,
                upper = upper,
                control = control,
                scale = scale_1,
                verbose = verbose, debug = debug
              )
            })
          out_pd$iterations <- out$iterations + out_pd$pd_iterations
          out <- out_pd
        }
        out
      })
      iterations <- iterations + optim_out$kink_iterations
    }

    x <- optim_out$par
    if (optim_out$convergence == 0L) {
      converged <- TRUE
    } else {
      converged <- FALSE
    }
  } else if (optimizer == "BFGS") {
    # warning: Bollen example with estimator=GLS does NOT converge!
    # (but WLS works!)
    # - BB.ML works too

    # note: optim()'s parscale is the typical SIZE of a parameter
    # (optimization is performed on par/parscale), the inverse of
    # nlminb's scale (up to 0.7-1, scale_1 itself was passed here)
    control_bfgs <- list(
      trace = 0L, fnscale = 1,
      parscale = 1 / scale_1,
      ndeps = 1e-3,
      maxit = 10000,
      abstol = 1e-20,
      reltol = 1e-10,
      REPORT = 1L
    )
    control_bfgs <- modifyList(control_bfgs, lavoptions$control)
    control <- control_bfgs[c(
      "trace", "fnscale", "parscale", "ndeps",
      "maxit", "abstol", "reltol", "REPORT"
    )]
    # trace <- 0L; if(verbose) trace <- 1L
    optim_out <- optim(
      par = start_x,
      fn = objective_function,
      gr = gradient,
      method = "BFGS",
      control = control,
      hessian = FALSE,
      verbose = verbose, debug = debug
    )
    if (verbose) {
      cat("  convergence status (0=ok): ", optim_out$convergence, "\n")
      cat("  optim BFGS message says: ", optim_out$message, "\n")
      # cat("number of iterations: ", optim.out$iterations, "\n")
      cat(
        "  number of function evaluations [objective, gradient]: ",
        optim_out$counts, "\n"
      )
    }

    # iterations <- optim.out$iterations
    iterations <- optim_out$counts[1]

    # pd_lv = TRUE: not a solution in the original metric?
    if (pd_flag && !is.null(gradient)) {
      optim_out <- pd_escape_loop(optim_out, fx_name = "value",
        rerun = function(start) {
          optim(
            par = start,
            fn = objective_function,
            gr = gradient,
            method = "BFGS",
            control = control,
            hessian = FALSE,
            verbose = verbose, debug = debug
          )
        })
      iterations <- iterations + optim_out$pd_iterations
    }

    x <- optim_out$par
    if (optim_out$convergence == 0L) {
      converged <- TRUE
    } else {
      converged <- FALSE
    }
  } else if (optimizer == "L.BFGS.B") {
    # L-BFGS-B's line search interpolates on the objective values; the
    # 1e20 stand-in for a non-finite value then collapses the step to
    # zero, after which the relative-reduction test declares (false)
    # convergence after a handful of evaluations. A large but moderate
    # stand-in keeps the backtracking sane (PoliticalDemocracy: converges
    # in ~200 evaluations instead of stopping after 5).
    fx_cap <- 1e10

    control_lbfgsb <- list(
      trace = 0L, fnscale = 1,
      parscale = 1 / scale_1, # see BFGS above
      ndeps = 1e-3,
      maxit = 10000,
      REPORT = 1L,
      # lmm = 20 (was 5 in < 0.7-4): with only 5 correction pairs, many
      # more iterations are sometimes needed for models with many variables
      # factr = 1e5 (was 1e7 in < 0.7-4): with 1e7, the optimizer stops too
      # early (estimates up to 0.05 standard errors away from the solution);
      # with 1e5, the solution is as accurate as the one of nlminb
      lmm = 20L,
      factr = 1e5,
      pgtol = 0
    )
    control_lbfgsb <- modifyList(control_lbfgsb, lavoptions$control)
    control <- control_lbfgsb[c(
      "trace", "fnscale", "parscale",
      "ndeps", "maxit", "REPORT", "lmm",
      "factr", "pgtol"
    )]
    optim_out <- optim(
      par = start_x,
      fn = objective_function,
      # the line search also asks for the gradient at trial points where
      # the objective was not finite (nlminb never does); the 'not
      # positive definite' warnings raised there are not informative
      gr = if (is.null(gradient)) NULL else
        function(x, ...) suppressWarnings(gradient(x, ...)),
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = control,
      hessian = FALSE,
      verbose = verbose, debug = debug,
      inf_to_max = TRUE
    )
    if (verbose) {
      cat("  convergence status (0=ok): ", optim_out$convergence, "\n")
      cat("  optim L-BFGS-B message says: ", optim_out$message, "\n")
      # cat("number of iterations: ", optim.out$iterations, "\n")
      cat(
        "  number of function evaluations [objective, gradient]: ",
        optim_out$counts, "\n"
      )
    }

    # iterations <- optim.out$iterations
    iterations <- optim_out$counts[1]

    # pd_lv = TRUE: not a solution in the original metric?
    if (pd_flag && !is.null(gradient)) {
      optim_out <- pd_escape_loop(optim_out, fx_name = "value",
        rerun = function(start) {
          optim(
            par = start,
            fn = objective_function,
            gr = function(x, ...) suppressWarnings(gradient(x, ...)),
            method = "L-BFGS-B",
            lower = lower,
            upper = upper,
            control = control,
            hessian = FALSE,
            verbose = verbose, debug = debug,
            inf_to_max = TRUE
          )
        })
      iterations <- iterations + optim_out$pd_iterations
    }

    x <- optim_out$par
    if (optim_out$convergence == 0L) {
      converged <- TRUE
    } else {
      converged <- FALSE
    }
  } else if (optimizer == "NLMINB.CONSTR") {
    ocontrol <- list(verbose = verbose)
    if (!is.null(lavoptions$control$control.outer)) {
      ocontrol <- c(lavoptions$control$control.outer, verbose = verbose)
    }
    control_nlminb <- list(
      eval.max = 20000L,
      iter.max = 10000L,
      trace = 0L,
      # abs.tol=1e-20,
      abs.tol = (.Machine$double.eps * 10),
      rel.tol = 1e-9, # 1e-10 seems 'too strict'
      step.min = 1.0, # 1.0 in < 0.5-21
      step.max = 1.0,
      x.tol = 1.5e-8,
      xf.tol = 2.2e-14
    )
    control_nlminb <- modifyList(control_nlminb, lavoptions$control)
    control <- control_nlminb[c(
      "eval.max", "iter.max", "trace",
      "abs.tol", "rel.tol"
    )]
    cin <- cin_jac <- ceq <- ceq_jac <- NULL
    if (!is.null(body(lavmodel@cin.function))) cin <- lavmodel@cin.function
    if (!is.null(body(lavmodel@cin.jacobian))) cin_jac <- lavmodel@cin.jacobian
    if (!is.null(body(lavmodel@ceq.function))) ceq <- lavmodel@ceq.function
    if (!is.null(body(lavmodel@ceq.jacobian))) ceq_jac <- lavmodel@ceq.jacobian
    # parameter scaling: the constraint functions (and their jacobians)
    # are defined for the original parameters (there is no
    # equality-constraint packing in this branch), while the optimizer
    # works with u = x * scale
    # pd_lv: the constraint functions also need the original parameters;
    # because the reparameterized parameters are not involved in any
    # constraint, the jacobians of the constraints are not affected
    if (scaling || pd_flag) {
      con_x <- function(x) {
        x <- x / scale
        if (pd_flag) {
          x <- lav_model_pd_to_model(x, pd = pd)
        }
        x
      }
      scale_con <- function(fun) {
        if (is.null(fun)) {
          return(NULL)
        }
        function(x, ...) fun(con_x(x), ...)
      }
      scale_con_jac <- function(fun) {
        if (is.null(fun)) {
          return(NULL)
        }
        function(x, ...) {
          jac <- fun(con_x(x), ...)
          if (!is.matrix(jac)) {
            jac <- matrix(jac, ncol = length(scale))
          }
          sweep(jac, 2L, scale, "/")
        }
      }
      cin <- scale_con(cin)
      ceq <- scale_con(ceq)
      cin_jac <- scale_con_jac(cin_jac)
      ceq_jac <- scale_con_jac(ceq_jac)
    }
    trace <- FALSE
    if (verbose) trace <- TRUE
    optim_out <- nlminb_constr(
      start = start_x,
      objective = objective_function,
      gradient = gradient,
      control = control,
      scale = scale_1,
      verbose = verbose, debug = debug,
      lower = lower,
      upper = upper,
      cin = cin, cin_jac = cin_jac,
      ceq = ceq, ceq_jac = ceq_jac,
      control_outer = ocontrol
    )
    if (verbose) {
      cat("  convergence status (0=ok): ", optim_out$convergence, "\n")
      cat("  nlminb_constr message says: ", optim_out$message, "\n")
      cat("  number of outer iterations: ", optim_out$outer.iterations, "\n")
      cat("  number of inner iterations: ", optim_out$iterations, "\n")
      cat(
        "  number of function evaluations [objective, gradient]: ",
        optim_out$evaluations, "\n"
      )
    }

    iterations <- optim_out$iterations

    # pd_lv = TRUE: not a solution in the original metric? (the
    # reparameterized parameters are not involved in any constraint, so
    # the constraints still hold after leaving the boundary)
    if (pd_flag && !is.null(gradient)) {
      optim_out <- pd_escape_loop(optim_out, fx_name = "objective",
        monotone = FALSE,
        rerun = function(start) {
          nlminb_constr(
            start = start,
            objective = objective_function,
            gradient = gradient,
            control = control,
            scale = scale_1,
            verbose = verbose, debug = debug,
            lower = lower,
            upper = upper,
            cin = cin, cin_jac = cin_jac,
            ceq = ceq, ceq_jac = ceq_jac,
            control_outer = ocontrol
          )
        })
      iterations <- iterations + optim_out$pd_iterations
    }

    x <- optim_out$par
    if (optim_out$convergence == 0) {
      converged <- TRUE
    } else {
      converged <- FALSE
    }
    # the jacobian of the constraints back in the original metric
    if (scaling && is.matrix(optim_out$con.jac)) {
      jac_attr <- attributes(optim_out$con.jac)
      optim_out$con.jac <- sweep(optim_out$con.jac, 2L, scale, "*")
      attributes(optim_out$con.jac) <- jac_attr
    }
  } else if (optimizer == "NONE") {
    x <- start_x
    iterations <- 0L
    converged <- TRUE
    control <- list()

    # if inequality constraints, add con.jac/lambda
    # needed for df!
    if (length(lavmodel@ceq.nonlinear.idx) == 0L &&
        (lavmodel@cin.simple.only ||
         (length(lavmodel@cin.linear.idx) == 0L &&
          length(lavmodel@cin.nonlinear.idx) == 0L))) {
      optim_out <- list()
    } else {
      # if inequality constraints, add con.jac/lambda
      # needed for df!

      optim_out <- list()
      x_con <- start_x / scale # (pd_flag is always FALSE here)
      if (is.null(body(lavmodel@ceq.function))) {
        ceq <- function(x, ...) {
          numeric(0)
        }
      } else {
        ceq <- lavmodel@ceq.function
      }
      if (is.null(body(lavmodel@cin.function))) {
        cin <- function(x, ...) {
          numeric(0)
        }
      } else {
        cin <- lavmodel@cin.function
      }
      ceq0 <- ceq(x_con)
      cin0 <- cin(x_con)
      con0 <- c(ceq0, cin0)
      jac <- rbind(
        numDeriv::jacobian(ceq, x = x_con),
        numDeriv::jacobian(cin, x = x_con)
      )
      nceq <- length(ceq(x_con))
      ncin <- length(cin(x_con))
      ncon <- nceq + ncin
      ceq_idx <- cin_idx <- integer(0)
      if (nceq > 0L) ceq_idx <- 1:nceq
      if (ncin > 0L) cin_idx <- nceq + 1:ncin
      cin_flag <- rep(FALSE, ncon)
      if (ncin > 0L) cin_flag[cin_idx] <- TRUE

      inactive_idx <- integer(0L)
      cin_idx <- which(cin_flag)
      if (ncin > 0L) {
        # optimizer == "NONE": no multiplier information is available for
        # the externally supplied solution, so a constraint that touches
        # the boundary is conservatively treated as binding (this only
        # feeds the df bookkeeping); no strict-complementarity test here
        slack <- 1e-05
        inactive_idx <- which(cin_flag & con0 > slack)
      }
      attr(jac, "inactive.idx") <- inactive_idx
      attr(jac, "cin.idx") <- cin_idx
      attr(jac, "ceq.idx") <- ceq_idx

      optim_out$con.jac <- jac
      optim_out$lambda <- rep(0, ncon)
    }
  }

  # new in 0.6-19
  # if NLMINB() + cin.simple.only, add con.jac and lambda to optim.out
  if (optimizer %in% c("NLMINB", "NLMINB0", "L.BFGS.B") &&
      (lavmodel@cin.simple.only || lavmodel@ceq.simple.only)) {

    if (lavmodel@cin.simple.only && nrow(lavmodel@cin.JAC) > 0L) {
      # JAC
      cin_jac_1 <- lavmodel@cin.JAC

      # lambda (post-hoc): the bound rows involve one parameter each, so
      # the rows of cin.JAC are mutually orthogonal and the least-squares
      # multiplier reduces to the plain inner product with the gradient.
      # NOTE: for ceq.simple models both the parameter vector and the
      # gradient live in the reduced (packed) space, while cin.function
      # and cin.JAC operate on the full (unco) space -- unpack BOTH
      # (evaluating cin.function on the packed x returned garbage
      # constraint values, silently corrupting the old classification)
      # back to the packed metric (the optimizer works with u = p * scale)
      dx <- gradient(x) * scale
      x_p <- x / scale
      if (pd_flag) {
        # pd_lv: cin.function and cin.JAC need the original parameters
        # (and the gradient with respect to these parameters)
        dx <- gradient_function(x, model_metric = TRUE) * scale
        x_p <- lav_model_pd_to_model(x_p, pd = pd)
      }
      if (kink_mix) {
        # lasso/enet: back to the usual vector of free parameters
        dx <- as.numeric(crossprod(eq_kinv, dx))
        x_p <- as.numeric(lavmodel@eq.constraints.K %*% (x / scale)) +
          lavmodel@eq.constraints.k0
        if (pd_flag) {
          x_p <- lav_model_pd_to_model(x_p, pd = pd)
        }
      }
      if (lavmodel@ceq.simple.only) {
        unpack_idx <- lavpartable$free[lavpartable$free > 0]
        x_unpack <- x_p[unpack_idx]
        dx_unpack <- dx[unpack_idx]
      } else if (lavmodel@eq.constraints && !kink_mix) {
        # unreachable via the standard pipeline: eq.constraints is a
        # packing flag that is only TRUE when equality constraints are the
        # ONLY constraints, which contradicts cin.simple.only; kept as a
        # safety net
        x_unpack <- as.numeric(lavmodel@eq.constraints.K %*% x_p) +
          lavmodel@eq.constraints.k0
        dx_unpack <- as.numeric(lavmodel@eq.constraints.K %*% dx)
      } else {
        x_unpack <- x_p
        dx_unpack <- dx
      }
      con0 <- lavmodel@cin.function(x_unpack)
      cin_lambda <- drop(cin_jac_1 %*% dx_unpack)

      # strict complementarity: a bound is only ACTIVE (binding) when the
      # solution sits at the bound AND the multiplier exerts force on the
      # gradient (see lav_con_cin_inactive_idx()); an interior solution
      # that merely grazes a bound keeps its ordinary standard error
      inactive_idx <- lav_con_cin_inactive_idx(
        con0 = con0, lambda = cin_lambda, jac = cin_jac_1,
        cin_flag = rep(TRUE, nrow(cin_jac_1))
      )
      cin_lambda[inactive_idx] <- 0

      # remove all inactive rows
      #if (length(inactive.idx) > 0L) {
      #  cin.JAC <- cin.JAC[-inactive.idx, , drop = FALSE]
      #  cin.lambda <- cin.lambda[-inactive.idx]
      #  inactive.idx <- integer(0L)
      #}
    } else {
      npar <- length(lavpartable$free[lavpartable$free > 0])
      cin_jac_1 <- matrix(0, nrow = 0L, ncol = npar)
      inactive_idx <- integer(0L)
      cin_lambda <- numeric(0L)
    }

    if (lavmodel@ceq.simple.only && nrow(lavmodel@ceq.simple.K) > 0L) {
      ceq_jac_1 <- t(lav_mat_ortho_complement(lavmodel@ceq.simple.K))
      ceq_lambda <- numeric(nrow(ceq_jac_1))
    } else {
      npar <- length(lavpartable$free[lavpartable$free > 0])
      ceq_jac_1 <- matrix(0, nrow = 0L, ncol = npar)
      ceq_lambda <- numeric(0L)
    }

    # combine
    jac <- rbind(cin_jac_1, ceq_jac_1)
    attr(jac, "inactive.idx") <- inactive_idx
    attr(jac, "cin.idx") <- seq_len(nrow(cin_jac_1))
    attr(jac, "ceq.idx") <- nrow(cin_jac_1) + seq_len(nrow(ceq_jac_1))
    lambda <- c(cin_lambda, ceq_lambda)

    optim_out$con.jac <- jac
    optim_out$lambda <- lambda
  }


  fx <- objective_function(x) # to get "fx.group" attribute

  # lasso/enet: the gradient for the penalized quantities (for a quantity
  # that is held: the gradient of the smooth part of the objective
  # function, to be compared with the threshold)
  kink_grad <- NULL
  if (kink_flag) {
    kink_grad <- gradient_function(x)[kink$zidx] * scale[kink$zidx]
    # (the group lasso: the norm for the set)
    for (g in unique(kink$grp[kink$grp > 0L])) {
      g_idx <- which(kink$grp == g)
      kink_grad[g_idx] <- sqrt(sum((kink_grad[g_idx] / kink$wq[g_idx])^2))
    }
  }

  # penalty terms: fx is the penalized objective (this is what is compared
  # across attempts in lav_step11_estoptim()); fx_model is the unpenalized
  # objective at the solution (used for everything else)
  fx_model <- NULL
  if (pen_flag) {
    fx_model <- objective_function(x, penalty = FALSE)
  }

  # the optimizer may report convergence on the flat, capped surface where
  # the objective is not finite (e.g., starting values that imply a
  # singular covariance matrix: every trial point returns fx_cap, so the
  # relative change is zero); that is not a solution
  fx_capped <- !is.finite(fx) || fx >= fx_cap
  if (converged && fx_capped) {
    converged <- FALSE
  }

  # check convergence
  warn_txt <- ""
  if (converged) {
    # check.gradient
    if (!is.null(gradient) &&
      optimizer %in% c("NLMINB", "BFGS", "L.BFGS.B")) {
      # gradient in the z (optimizer) metric: when parameter scaling is
      # active, this is the right metric for an absolute tolerance --
      # the z parameters live on a standardized-world scale, while the
      # RAW gradient components of (say) a variance of order 1e-6 are
      # amplified by the inverse scale and could never pass a fixed
      # cutoff, even at a machine-precision optimum
      dx <- gradient(x)

      if (converged && lavoptions$check.gradient &&
        any(abs(dx) > lavoptions$optim.dx.tol)) {
        # ok, identify the non-zero elements
        non_zero <- which(abs(dx) > lavoptions$optim.dx.tol)

        # which ones are 'boundary' points, defined by lower/upper?
        bound_idx <- integer(0L)
        if (!is.null(lavpartable$lower)) {
          bound_idx <- c(bound_idx, which(lower == x))
        }
        if (!is.null(lavpartable$upper)) {
          bound_idx <- c(bound_idx, which(upper == x))
        }
        # parameters fixed at their h1 values (saturated blocks) were
        # not part of the search
        if (length(h1_sat_idx) > 0L) {
          bound_idx <- c(bound_idx, h1_sat_idx)
        }
        # (setdiff(), and not non_zero[-which(non_zero %in% bound_idx)]:
        # if some parameters are on a bound, but none of the non-zero
        # elements is one of them, a negative empty index removes all the
        # elements, and the check was silently skipped)
        non_zero <- setdiff(non_zero, bound_idx)
        # lasso/enet: the parameters that are held at their target
        if (kink_flag) {
          non_zero <- setdiff(non_zero, kink$zidx[kink$sgn == 0])
        }

        # this has many implications ... so should be careful to
        # avoid false alarm
        if (length(non_zero) > 0L) {
          converged <- FALSE
          warn_txt <- paste("the optimizer claimed the model converged,\n",
            "       but not all elements of the gradient are (near) zero;\n",
            "       the optimizer may not have found a local solution;\n",
            "       use check_gradient = FALSE to skip this check.",
            sep = ""
          )
        }
      }
    } else {
      dx <- numeric(0L)
    }
  } else {
    dx <- numeric(0L)
    warn_txt <- "the optimizer warns that a solution has NOT been found!"
  }

  # transform back
  # 3.
  # if(lavoptions$optim.var.transform == "sqrt" &&
  #       length(lavmodel@x.free.var.idx) > 0L) {
  #    #x[lavmodel@x.free.var.idx] <- tan(x[lavmodel@x.free.var.idx])
  #    x.var <- x[lavmodel@x.free.var.idx]
  #    x.var.sign <- sign(x.var)
  #    x[lavmodel@x.free.var.idx] <- x.var.sign * (x.var * x.var) # square!
  # }

  # 3. unscale
  x <- x / scale

  # 2. unpack
  if (lavmodel@eq.constraints) {
    x <- as.numeric(lavmodel@eq.constraints.K %*% x) +
      lavmodel@eq.constraints.k0
  }

  # 1b. pd_lv: Cholesky metric -> original metric
  if (pd_flag) {
    x <- lav_model_pd_to_model(x, pd = pd)
    parscale <- parscale_model
  }

  # runaway solution? (residual variance far more negative than the
  # observed variance: a drift towards an infimum at infinity, not a
  # stationary point); the caller may decide to try again
  runaway <- NULL
  if (converged && lavoptions$estimator != "PML") {
    runaway <- lav_model_est_runaway(
      x = x, lavpartable = lavpartable, lavsamplestats = lavsamplestats,
      lavh1 = lavh1, lavdata = lavdata, lavoptions = lavoptions
    )
    if (!is.null(runaway)) {
      warn_txt <- paste0(
        gettext("the optimizer claimed the model converged,\n"),
        gettext("       but the solution seems to have run away:\n"),
        paste0("       ", gettextf(
          "the estimated residual variance of %1$s is %2$s, while its observed variance is only %3$s",
          runaway$name, formatC(runaway$est, digits = 4, format = "g"),
          formatC(runaway$obs, digits = 4, format = "g")
        ), collapse = ";\n"),
        gettext(";\n       the objective function may not have a minimum (an over-factored or otherwise unidentified model?); consider adding bounds (e.g., bounds = \"pos.var\").")
      )
    }
  }

  attr(x, "converged") <- converged
  attr(x, "runaway") <- !is.null(runaway)
  attr(x, "start") <- start_x
  attr(x, "warn.txt") <- warn_txt
  attr(x, "iterations") <- iterations
  attr(x, "control") <- control
  attr(x, "fx") <- fx
  attr(x, "fx_capped") <- fx_capped # fx is the stand-in for a non-finite value
  if (pen_flag) {
    attr(x, "fx_model") <- fx_model
    attr(x, "fx_pen") <- lav_penalty_value(lavpenalty, x = as.numeric(x),
                                           by_term = TRUE)
  }
  if (!is.null(kink)) {
    # lasso/enet: the penalized quantities that are held: the numbers of
    # the (free) parameters, the numbers of the penalized equalities, and
    # the rows of the jacobian of the held quantities
    if (kink_flag) {
      held <- kink$sgn == 0
    } else {
      # (no optimization: the quantities that are zero)
      held <- abs(as.numeric(kink$jac %*% as.numeric(x)) + kink$const) <=
        1e-10
    }
    # the held parameters are exactly equal to their target
    is_par <- !is.na(kink$par)
    x[kink$par[held & is_par]] <- kink$target[held & is_par]
    attr(x, "pen_held") <- kink$par[held & is_par]
    attr(x, "pen_held_con") <- kink$con[held & !is_par]
    attr(x, "pen_held_jac") <- kink$jac[held, , drop = FALSE]
    attr(x, "pen_kink") <- data.frame(
      par = kink$par, con = kink$con, grp = kink$grp, held = held,
      grad = if (is.null(kink_grad)) NA_real_ else kink_grad,
      # (a standardized metric: the threshold depends on the estimates)
      thr = lav_penalty_kink_thr(lavpenalty, kink = kink, x = as.numeric(x))
    )
  }
  attr(x, "dx") <- dx
  attr(x, "parscale") <- parscale
  attr(x, "parscale_packed") <- scale
  if (!is.null(optim_out$con.jac)) attr(x, "con.jac") <- optim_out$con.jac
  if (!is.null(optim_out$lambda)) attr(x, "con.lambda") <- optim_out$lambda
  if (lavoptions$optim.partrace) {
    attr(x, "partrace") <- penv$PARTRACE
  }

  x
}

# backwards compatibility
# estimateModel <- lav_model_estimate

# new in 0.7-1: identify free parameters that belong to a 'saturated'
# block of a multilevel model
#
# a block is considered to be saturated if it only contains (free,
# unconstrained) variances/covariances -- and means/intercepts -- of the
# observed variables of that block; in that case, the 'estimated' values of
# these parameters are already available in lavh1$implied, and they do not
# need to enter the optimization again as free parameters: they are
# (temporarily) fixed at their h1 values during optimization only; once
# model estimation is over, they are treated as free parameters again
# (eg to compute standard errors)
#
# returns a list with two elements:
#   - x.idx: positions of these parameters in the (packed) parameter vector
#   - value: the corresponding h1 estimates
lav_model_est_h1_saturated <- function(lavmodel = NULL,
                                       lavpartable = NULL,
                                       lavdata = NULL,
                                       lavh1 = NULL) {
  empty <- list(x.idx = integer(0L), value = numeric(0L))

  # multilevel only (for now), and we need the h1 estimates
  if (lavdata@nlevels == 1L || length(lavh1) == 0L ||
      is.null(lavh1$implied$cov)) {
    return(empty)
  }

  # general linear equality constraints: the optimizer operates in a
  # reduced (packed) parameter space; we cannot fix individual parameters
  if (lavmodel@eq.constraints) {
    return(empty)
  }

  # random slopes, or lagged covariates in long panel data: the likelihood
  # is conditional on the within-only covariates, and the (joint) h1
  # estimates of a saturated block are not its conditional ML estimates
  if (lav_model_rs_flag(lavmodel)) {
    return(empty)
  }

  nlevels <- lavdata@nlevels
  ngroups <- lavdata@ngroups

  # position of each free parameter in the (packed) parameter vector
  free_id <- lavpartable$free[lavpartable$free > 0L]
  uid <- unique(free_id) # ceq.simple: duplicated ids are packed out
  dup_id <- unique(free_id[duplicated(free_id)])

  # labels that show up in (in)equality constraints
  con_idx <- which(lavpartable$op %in% c("==", "<", ">"))
  con_ref <- unique(c(lavpartable$lhs[con_idx], lavpartable$rhs[con_idx]))

  x_idx <- integer(0L)
  value <- numeric(0L)

  # the h1 estimates put the (total) means of the variables that are
  # shared by both levels in the between block, while their within-level
  # means are zero; this is only what the model implies if the
  # within-level model-implied means of these shared variables are
  # (structurally) zero. They are not if, for example, a shared variable
  # is regressed on a within-level covariate with a nonzero mean: the
  # model-implied between-level mean (intercept) then equals the total
  # mean minus the within-level mean, and pinning it at its h1 value would
  # bias both the intercept and the slope. In that case, we do not pin
  # the between-level means of the shared variables
  #
  # the starting values alone can not tell us if a within-level mean is
  # structurally zero: for an indirect effect of a within-level covariate
  # (y ~ m and m ~ x, both slopes starting at zero), both the mean of y and
  # its derivatives are zero at the starting values; therefore, we also
  # compute the within-level means at a perturbed (generic) parameter
  # vector
  implied_start <- delta_start <- implied_pert <- NULL
  if (lavmodel@meanstructure && nlevels > 1L) {
    implied_start <- try(lav_model_implied(lavmodel), silent = TRUE)
    delta_start <- try(lav_model_delta(lavmodel, fold_means = FALSE),
                       silent = TRUE)
    if (inherits(implied_start, "try-error") ||
        inherits(delta_start, "try-error")) {
      return(empty)
    }
    x_start <- lav_model_get_parameters(lavmodel)
    x_pert <- x_start + 0.1 + 0.37 * seq_along(x_start) / length(x_start)
    implied_pert <- try(lav_model_implied(
      lav_model_set_parameters(lavmodel, x = x_pert)), silent = TRUE)
    if (inherits(implied_pert, "try-error")) {
      implied_pert <- NULL
    }
  }
  shared_mean_free <- function(g) {
    ovn_w <- lavdata@ov.names.l[[g]][[1L]]
    shared <- ovn_w[ovn_w %in% unlist(lavdata@ov.names.l[[g]][-1L])]
    if (length(shared) == 0L || is.null(implied_start)) {
      return(character(0L))
    }
    w_idx <- match(shared, ovn_w)
    mu_w <- drop(implied_start$mean[[(g - 1L) * nlevels + 1L]])
    # the first rows of Delta are the within-level means
    d_w <- delta_start[[g]][w_idx, , drop = FALSE]
    nonzero <- abs(mu_w[w_idx]) > 1e-10 | rowSums(abs(d_w) > 0) > 0L
    if (is.null(implied_pert)) {
      # we can not tell: do not pin any of them
      nonzero[] <- TRUE
    } else {
      mu_w_pert <- drop(implied_pert$mean[[(g - 1L) * nlevels + 1L]])
      nonzero <- nonzero | !is.finite(mu_w_pert[w_idx]) |
        abs(mu_w_pert[w_idx]) > 1e-10
    }
    shared[nonzero]
  }

  for (g in seq_len(ngroups)) {
    no_pin_mean <- shared_mean_free(g)
    for (l in seq_len(nlevels)) {
      b <- (g - 1L) * nlevels + l
      ovn <- lavdata@ov.names.l[[g]][[l]]
      p <- length(ovn)
      cov_h1 <- lavh1$implied$cov[[b]]
      mean_h1 <- lavh1$implied$mean[[b]]
      if (p == 0L || is.null(cov_h1) || nrow(cov_h1) != p ||
          length(mean_h1) != p) {
        next
      }

      row_idx <- which(lavpartable$block == b)
      if (length(row_idx) == 0L) {
        next
      }
      op <- lavpartable$op[row_idx]
      lhs <- lavpartable$lhs[row_idx]
      rhs <- lavpartable$rhs[row_idx]
      free <- lavpartable$free[row_idx]

      # only variances/covariances and intercepts of observed variables
      # (no latent variables, no regressions)
      if (any(!op %in% c("~~", "~1")) ||
          any(!lhs %in% ovn) ||
          any(op == "~~" & !rhs %in% ovn)) {
        next
      }

      # all p*(p+1)/2 variances/covariances must be present and free
      cov_flag <- op == "~~"
      if (any(free[cov_flag] == 0L)) {
        next
      }
      i1 <- match(lhs[cov_flag], ovn)
      i2 <- match(rhs[cov_flag], ovn)
      pair_id <- pmin(i1, i2) + p * pmax(i1, i2)
      if (length(unique(pair_id)) != p * (p + 1L) / 2L) {
        next
      }

      # intercepts/means: all present; either free, or fixed at their h1
      # value (eg the zero within-level means of shared variables)
      int_flag <- op == "~1"
      if (lavmodel@meanstructure) {
        if (sum(int_flag) != p || any(duplicated(lhs[int_flag]))) {
          next
        }
        int_fixed <- which(int_flag & free == 0L)
        if (length(int_fixed) > 0L) {
          fixed_val <- lavpartable$start[row_idx[int_fixed]]
          h1_val <- mean_h1[match(lhs[int_fixed], ovn)]
          if (any(abs(fixed_val - h1_val) > 1e-10)) {
            next
          }
        }
      } else if (any(int_flag)) {
        next
      }

      # none of the free parameters may be involved in equality or
      # inequality constraints
      block_id <- free[free > 0L]
      if (any(block_id %in% dup_id)) {
        next
      }
      lab <- c(lavpartable$label[row_idx], lavpartable$plabel[row_idx])
      lab <- lab[nzchar(lab)]
      if (length(con_ref) > 0L && any(lab %in% con_ref)) {
        next
      }

      # this block is saturated: collect positions + h1 values
      b_free <- which(free > 0L)
      if (l > 1L && length(no_pin_mean) > 0L) {
        # do not pin the between-level means of the shared variables if
        # their within-level means are not (structurally) zero
        b_free <- b_free[!(op[b_free] == "~1" &
                           lhs[b_free] %in% no_pin_mean)]
      }
      b_value <- numeric(length(b_free))
      for (i in seq_along(b_free)) {
        r <- b_free[i]
        if (op[r] == "~~") {
          b_value[i] <- cov_h1[match(lhs[r], ovn), match(rhs[r], ovn)]
        } else {
          b_value[i] <- mean_h1[match(lhs[r], ovn)]
        }
      }
      x_idx <- c(x_idx, match(free[b_free], uid))
      value <- c(value, b_value)
    } # levels
  } # groups

  list(x.idx = x_idx, value = value)
}


# detect a 'runaway' solution
#
# the optimizer may report convergence at a point that is not a stationary
# point at all, but lies on a path towards an infimum at infinity; the
# classic case is an over-factored (efa) block where a factor collapses
# onto a single indicator: its loading grows without bound, the residual
# variance of that indicator goes to minus infinity (so that the implied
# variance stays put), and the objective creeps towards a limit it never
# reaches; because the drift is so slow, nlminb eventually satisfies its
# relative tolerance, and at a rather arbitrary point
#
# we flag a solution as 'runaway' when a free residual variance of a
# (continuous) observed variable is more negative than the observed
# variance of that variable itself (ratio < -tol); a proper local minimum
# with a mild Heywood case (a slightly negative residual variance) is not
# affected
#
# returns NULL if nothing is wrong, otherwise a data.frame with the
# offending variables, their estimated residual variances, and their
# observed variances
lav_model_est_runaway <- function(x = NULL, lavpartable = NULL,
                                  lavsamplestats = NULL, lavh1 = NULL,
                                  lavdata = NULL, lavoptions = NULL,
                                  tol = 1) {
  # only single-level (multilevel: TODO)
  if (is.null(lavdata) || lavdata@nlevels > 1L || is.null(lavsamplestats) ||
      is.null(lavpartable$free)) {
    return(NULL)
  }

  if (is.null(lavpartable$group)) {
    lavpartable$group <- rep(1L, length(lavpartable$lhs))
  }
  group_values <- lav_pt_group_values(lavpartable)
  ngroups <- length(group_values)
  if (ngroups != lavsamplestats@ngroups) {
    return(NULL)
  }

  # continuous observed variables only
  ov_cont <- lavdata@ov$name[lavdata@ov$type == "numeric"]

  out <- NULL
  for (g in seq_len(ngroups)) {
    ov_names <- lavdata@ov.names[[g]]

    # observed variances for this group (same ordering as ov.names)
    ov_var <- NULL
    if (lavsamplestats@missing.flag) {
      if (!is.null(lavh1$implied$cov[[g]])) {
        ov_var <- diag(lavh1$implied$cov[[g]])
      } else if (!is.null(lavsamplestats@missing.h1[[g]]$sigma)) {
        ov_var <- diag(lavsamplestats@missing.h1[[g]]$sigma)
      }
    } else if (isTRUE(lavoptions$conditional.x)) {
      ov_var <- diag(lavsamplestats@res.cov[[g]])
    } else {
      ov_var <- diag(lavsamplestats@cov[[g]])
    }
    if (is.null(ov_var) || length(ov_var) != length(ov_names)) {
      next
    }

    # free residual variances of continuous observed variables
    row_idx <- which(lavpartable$op == "~~" &
                     lavpartable$lhs == lavpartable$rhs &
                     lavpartable$free > 0L &
                     lavpartable$group == group_values[g] &
                     lavpartable$lhs %in% ov_names &
                     lavpartable$lhs %in% ov_cont)
    if (length(row_idx) == 0L) {
      next
    }
    est <- x[lavpartable$free[row_idx]]
    obs <- ov_var[match(lavpartable$lhs[row_idx], ov_names)]
    bad <- which(is.finite(est) & is.finite(obs) & obs > 0 & est < -tol * obs)
    if (length(bad) > 0L) {
      out <- rbind(out, data.frame(
        name = lavpartable$lhs[row_idx[bad]],
        group = rep(g, length(bad)),
        est = est[bad],
        obs = obs[bad],
        stringsAsFactors = FALSE
      ))
    }
  }

  out
}

# should we switch (automatically) from nlminb to L-BFGS-B?
#
# nlminb (the PORT library) keeps a dense npar x npar quasi-Newton matrix,
# and the cost of updating this matrix grows quadratically with the number
# of free parameters: about 2ms per iteration for 1000 parameters, 20ms for
# 2000, 70ms for 3600 and 350ms for 7800 parameters; for large models, this
# takes (much) more time than evaluating the objective function and the
# gradient; L-BFGS-B only keeps a limited number of correction pairs
#
# we switch if (and only if)
#   - the optimizer was not chosen by the user (optim_method = "default"),
#     and no control = list() arguments (for nlminb) were given
#   - nlminb would be used without (nonlinear or inequality) constraints
#   - the number of free parameters (as seen by the optimizer) is at least
#     2000, AND at least 4 times the number of observed variables (per
#     block): if there are only a few parameters per observed variable (eg
#     1000 indicators, 4 factors), evaluating the objective function is the
#     dominating cost, and nlminb needs fewer evaluations
#   - a single-level model
#
# benchmarks (Dec 2026): ~/semtest/claude_tests/optim_switch/
lav_optim_auto_lbfgsb <- function(lavmodel = NULL, lavoptions = NULL,
                                  lavdata = NULL, min_npar = 2000L,
                                  min_ratio = 4) {
  if (!isTRUE(lavoptions$.optim.lbfgsb.auto) ||
      !identical(lavoptions$optim.method, "nlminb")) {
    return(FALSE)
  }
  if (length(lavoptions$control) > 0L ||
      !is.null(lavoptions$estimator.args$rbm_method)) {
    return(FALSE)
  }
  # no bounded/constrained optimization via nlminb.constr
  if (length(lavmodel@ceq.nonlinear.idx) > 0L ||
      !(lavmodel@cin.simple.only ||
        (length(lavmodel@cin.linear.idx) == 0L &&
         length(lavmodel@cin.nonlinear.idx) == 0L))) {
    return(FALSE)
  }
  if (lavdata@nlevels > 1L || lav_model_rs_flag(lavmodel)) {
    return(FALSE)
  }
  # number of free parameters, as seen by the optimizer
  npar <- lavmodel@nx.free
  if (lavmodel@eq.constraints) {
    npar <- ncol(lavmodel@eq.constraints.K)
  }
  nvar <- max(unlist(lavmodel@nvar), 1L)

  npar >= min_npar && npar >= min_ratio * nvar
}
