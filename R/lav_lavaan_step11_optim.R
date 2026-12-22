lav_step11_estoptim <- function(lavdata = NULL,
                                       lavmodel = NULL,
                                       lavcache = NULL,
                                       lavsamplestats = NULL,
                                       lavh1 = NULL,
                                       lavoptions = NULL,
                                       lavpartable = NULL) {
  # # # # # # # # # # # # # #
  # #  11. est + lavoptim # #
  # # # # # # # # # # # # # #

  # if lavoptions$do.fit and lavoptions$estimator not "none" and
  #   lavmodel$nx.free > 0
  #   select case lavoptions$optim.method
  #   case "noniter"
  #     try x <- lav_optim_noniter(...)
  #   case "em"
  #     if nlevels < 2L *** error ***
  #     try x <- lav_mvn_cl_em_h0(...)
  #   case "gn"
  #     try x <- lav_optim_gn(...)
  #   case else
  #     set 1 in lavoptions$optim.attempts if it wasn't specified
  #     try x <- lav_model_est(...)
  #     if not successful and optim.attempts > 1L
  #       try x <- lav_optim_estimate(...) with
  #         options$optim.parscale = "standardized"
  #       if not successful and optim.attempts > 2L
  #         try x <- lav_optim_estimate(...) with start = "simple"
  #         if not successful and optim.attempts > 3L
  #           try x <- lav_optim_estimate(...) with
  #             options$optim.parscale = "standardized" and start = "simple"
  #   end select
  #   if x not successfully computed
  #     ** warning **
  #     set starting values and appropriate attributes in x
  #   in case of non-linear constraints: store final con.jac and
  #     con.lambda in lavmodel
  #   store parameters in lavmodel
  #   store parameters in partable$est
  # else
  #   initialize x and attributes (iterations, converged, warn.txt,
  #     control, dx) of x
  #   try fx <- lav_model_objective
  #   if not successful
  #     fx = NA_real_
  #     attribute fx.group of fx = NA_real_
  #   store fx in attribute "fx" of x
  #   set lavpartable$est to starting values
  # if lavoptions$optim.force.converged set attribute converged of x to TRUE
  # store optimization info in lavoptim

  x <- NULL
  shrink <- NULL
  if (lavoptions$do.fit && lavoptions$estimator != "none" &&
    lavmodel@nx.free > 0L) {
    # models with data-defined (":~") parameters need a casewise
    # likelihood; lavaan cannot (yet) estimate them (optim.method = "none"
    # is the dry run used when results are imported from a backend, see
    # lav_object_backend_results())
    if (any(lavpartable$op == ":~") && lavoptions$optim.method != "none") {
      lav_msg_stop(gettext(
        "models with data-defined (:~) parameters require a casewise
        likelihood, and can not (yet) be estimated by lavaan itself;
        use the backend= argument to estimate the model with a registered
        external backend (see lavBackendRegister()), or do_fit = FALSE to
        obtain the model specification (parameter table, starting values,
        dv.function) for an external backend."))
    }
    if (lav_verbose()) {
      cat("lavoptim           ... start:\n")
    }

    # the EM optimizer only supports two-level models with a single
    # group, an ML-family estimator, no conditional.x, and no
    # (nonlinear or inequality) constraints; if optim.method = "em" was
    # merely the default (missing = "ml"; see lav_options_set), quietly
    # fall back to "nlminb"; if the user asked for it explicitly, warn
    if (lavoptions$optim.method == "em" &&
        (lavdata@nlevels == 1L ||
         lavdata@ngroups > 1L ||
         lavmodel@conditional.x ||
         lavmodel@estimator != "ML" ||
         length(lavmodel@ceq.nonlinear.idx) > 0L ||
         length(lavmodel@cin.linear.idx) > 0L ||
         length(lavmodel@cin.nonlinear.idx) > 0L)) {
      if (!isTRUE(lavoptions$.optim.em.fallback)) {
        lav_msg_warn(gettext(
          "optim_method = \"em\" is not available for this model;
           using optim_method = \"nlminb\" instead."))
      }
      lavoptions$optim.method <- "nlminb"
    }

    # random slopes? check if the EM version can handle this model
    rv_flag <- lav_model_rs_flag(lavmodel)
    if (lavoptions$optim.method == "em" && rv_flag) {
      em_reason <- lav_mvn_cl_rs_em_ok(lavcache[[1]]$rs)
      if (length(em_reason) > 0L) {
        if (!isTRUE(lavoptions$.optim.em.fallback)) {
          lav_msg_warn(gettextf(
            "optim_method = \"em\" is not available for this random-slope
             model (%s); using optim_method = \"nlminb\" instead.",
            paste(em_reason, collapse = "; ")))
        }
        lavoptions$optim.method <- "nlminb"
      }
    }

    # many free parameters: nlminb -> L-BFGS-B (new in 0.7-4); only if the
    # optimizer was not chosen by the user; see lav_optim_auto_lbfgsb()
    if (lav_optim_auto_lbfgsb(lavmodel = lavmodel, lavoptions = lavoptions,
                              lavdata = lavdata)) {
      lavoptions$optim.method <- "l.bfgs.b"
      if (lav_verbose()) {
        cat("many free parameters: using optim_method = \"l.bfgs.b\"\n")
      }
    }

    # penalty terms (new in 0.7-4): only for the quasi-Newton optimizers
    # (lav_model_est()); the terms are compiled here once, so that an error
    # in their specification is not caught by the try() calls below
    lavpenalty_check <- NULL
    if (!is.null(lavoptions$estimator.args$penalty) &&
        lavoptions$optim.method != "none") {
      if (lavoptions$optim.method %in% c("gn", "em", "noniter") ||
          !is.null(lavoptions$estimator.args$rbm_method)) {
        lav_msg_stop(gettextf(
          "penalty terms are not available if optim_method = %s; use
           optim_method = \"nlminb\" instead.",
          dQuote(lavoptions$optim.method)))
      }
      lavpenalty_check <- lav_penalty_setup(
        lavmodel = lavmodel, lavpartable = lavpartable,
        lavsamplestats = lavsamplestats, lavoptions = lavoptions
      )
      # the adaptive lasso: the initial estimates (for the weights) are
      # computed first (once: they are kept if the model is fitted again
      # using the same options, eg in lavPenaltyPath())
      if (!is.null(lavpenalty_check) && is.null(lavoptions$.pen_alasso) &&
          lav_penalty_has_type(lavpenalty_check, "alasso")) {
        lavoptions$.pen_alasso <- lav_penalty_alasso_init(
          lavmodel = lavmodel, lavpartable = lavpartable, lavh1 = lavh1,
          lavsamplestats = lavsamplestats, lavdata = lavdata,
          lavoptions = lavoptions, lavcache = lavcache
        )
        lavpenalty_check <- lav_penalty_setup(
          lavmodel = lavmodel, lavpartable = lavpartable,
          lavsamplestats = lavsamplestats, lavoptions = lavoptions
        )
      }
      # lasso/enet: not available for all models/options
      if (!is.null(lavpenalty_check) &&
          !is.null(lav_penalty_kink_info(lavpenalty_check))) {
        lav_penalty_kink_check(lavmodel = lavmodel, lavoptions = lavoptions,
                               lavpenalty = lavpenalty_check,
                               lavpartable = lavpartable)
      }
    }

    # shrinkage of the sample covariance matrix towards a target (new in
    # 0.7-4): only used to find the estimates; see lav_shrink.R
    if (!is.null(lavoptions$estimator.args$shrinkage) &&
        lavoptions$optim.method != "none") {
      shrink <- lav_shrink_setup(
        lavmodel = lavmodel, lavpartable = lavpartable, lavh1 = lavh1,
        lavsamplestats = lavsamplestats, lavdata = lavdata,
        lavoptions = lavoptions, lavcache = lavcache
      )
      if (!is.null(shrink)) {
        lavsamplestats_orig <- lavsamplestats
        lavsamplestats <- shrink$lavsamplestats
      }
    }

    # pd_lv = TRUE (new in 0.7-3): keep the variance-covariance matrix of
    # the latent variables positive definite, by reparameterizing (the
    # blocks of) PSI during optimization; see lav_model_pd.R
    pd <- NULL
    if (lav_model_pd_on(lavoptions) && lavoptions$optim.method != "none") {
      # only for the quasi-Newton optimizers (lav_model_est()), and for
      # the EM algorithm (where the M-step is done with pd_lv = TRUE)
      pd_on <- TRUE
      if (lavoptions$optim.method %in% c("gn", "noniter")) {
        if (identical(lavoptions$pd.lv, "auto")) {
          # pd_lv = "auto": silently do nothing
          pd_on <- FALSE
        } else {
          lav_msg_stop(gettextf(
            "pd_lv = TRUE is not available if optim_method = %s; use
            optim_method = \"nlminb\" instead.",
            dQuote(lavoptions$optim.method)))
        }
      }
      # check if we can handle this model (if not: error, unless
      # pd_lv = "auto": the offending blocks are then left alone)
      if (pd_on) {
        pd <- lav_model_pd_setup(lavmodel = lavmodel,
                                 lavpartable = lavpartable,
                                 lavoptions = lavoptions)
      }
    }

    # lasso/enet penalty terms: not for the (co)variances that are
    # reparameterized by pd_lv
    if (!is.null(pd) && !is.null(lavoptions$estimator.args$penalty) &&
        !is.null(lavpenalty_check)) {
      kink_check <- lav_penalty_kink_info(lavpenalty_check)
      if (!is.null(kink_check) &&
          any(kink_check$jac[, pd$x_idx] != 0)) {
        lav_msg_stop(gettext(
          "lasso (and enet) penalty terms are not available for the
           (co)variances of the latent variables if pd_lv = TRUE."))
      }
    }

    # internal variable rescaling for badly scaled data (new in 0.7-2):
    # fit the model in a well-scaled metric (a recursive call on
    # rescaled data, with the fixed values transformed along) and map
    # the solution back to the original metric exactly; on any failure
    # fall through to the ordinary optimization below
    rescale_prep <- lav_rescale_prep(
      lavoptions = lavoptions, lavdata = lavdata,
      lavmodel = lavmodel, lavpartable = lavpartable
    )
    if (!is.null(rescale_prep)) {
      x <- lav_rescale_estimate(
        lavdata = lavdata, lavmodel = lavmodel, lavcache = lavcache,
        lavsamplestats = lavsamplestats, lavoptions = lavoptions,
        lavpartable = lavpartable, prep = rescale_prep
      )
      if (!is.null(x)) {
        lavoptions$.rescale.cj <- attr(x, "rescale_cj")
        attr(x, "rescale_cj") <- NULL
        if (!is.null(attr(x, "rescale_vcov"))) {
          lavoptions$.rescale.vcov <- attr(x, "rescale_vcov")
          attr(x, "rescale_vcov") <- NULL
        }
        if (!is.null(attr(x, "rescale_test"))) {
          lavoptions$.rescale.test <- attr(x, "rescale_test")
          attr(x, "rescale_test") <- NULL
        }
        if (!is.null(attr(x, "rescale_h1"))) {
          lavoptions$.rescale.h1 <- attr(x, "rescale_h1")
          attr(x, "rescale_h1") <- NULL
        }
        lav_msg_note(gettext(
          "some model variables are badly scaled; the model was fitted
          in an internally rescaled metric, and the solution was mapped
          back to the original metric (see the rescale_data option)."))
      }
    }

    if (!is.null(x)) {
      # solution obtained via the internally rescaled fit

      # non-iterative methods (fabin, miiv, ...)
    } else if (lavoptions$optim.method == "noniter") {
      if (lavoptions$estimator == "MGM") {
        # no try(): the MGM estimator only stops with an informative error
        # (a model feature that is not supported, or a step that can not
        # be carried out for these data); there is no meaningful fallback,
        # so the error should reach the user -- and stop the call --
        # instead of being printed, followed by an object that contains
        # the starting values
        x <- lav_optim_noniter(
          lavmodel = lavmodel,
          lavsamplestats = lavsamplestats,
          lavh1 = lavh1,
          lavdata = lavdata,
          lavpartable = lavpartable,
          lavoptions = lavoptions
        )
      } else {
        x <- try(
          lav_optim_noniter(
            lavmodel = lavmodel,
            lavsamplestats = lavsamplestats,
            lavh1 = lavh1,
            lavdata = lavdata,
            lavpartable = lavpartable,
            lavoptions = lavoptions
          ),
          silent = FALSE
        )
      }
      # EM for multilevel models
    } else if (lavoptions$optim.method == "em") {
      # multilevel only for now
      stopifnot(lavdata@nlevels > 1L)

      handoff_flag <- !isFALSE(lavoptions$em.args$nlminb_handoff)
      em_fx_tol <- lavoptions$em.args$fx_tol
      if (!is.numeric(em_fx_tol)) {
        em_fx_tol <- 1e-08
      }
      em_dx_tol <- lavoptions$em.args$dx_tol
      if (!is.numeric(em_dx_tol)) {
        em_dx_tol <- 1e-04
      }

      # optim.fix.saturated: if a whole block (within or between) is
      # saturated, its h1 estimates are already available; hold those
      # parameters fixed at their h1 values throughout the EM (and the
      # nlminb hand-off), exactly as the NLMINB optimizer does. This is
      # exact here because the (two-group) M-step factorizes across levels.
      # Not for the random-slope EM (rv_flag).
      fix_sat_ok <- (is.null(lavoptions$optim.fix.saturated) ||
                     isTRUE(lavoptions$optim.fix.saturated)) && !rv_flag
      h1_sat <- list(x.idx = integer(0L), value = numeric(0L))
      if (fix_sat_ok) {
        h1_sat <- lav_model_est_h1_saturated(
          lavmodel = lavmodel, lavpartable = lavpartable,
          lavdata = lavdata, lavh1 = lavh1
        )
      }
      fix_sat <- length(h1_sat$x.idx) > 0L

      # run the EM iterations, starting from the current parameter
      # values of lavmodel_start
      run_em <- function(lavmodel_start, fx_tol) {
        if (rv_flag) {
          # random slopes: dedicated EM algorithm
          try(
            lav_mvn_cl_rs_em_h0(
              lavsamplestats = lavsamplestats,
              lavdata = lavdata,
              lavpartable = lavpartable,
              lavmodel = lavmodel_start,
              lavoptions = lavoptions,
              lavcache = lavcache,
              fx_tol = fx_tol,
              dx_tol = em_dx_tol,
              max_iter = lavoptions$em.args$max_iter,
              mstep_verbose = isTRUE(lavoptions$em.args$verbose),
              acceleration = lavoptions$em.args$acceleration
            ),
            silent = TRUE
          )
        } else {
          try(
            lav_mvn_cl_em_h0(
              lavsamplestats = lavsamplestats,
              lavdata = lavdata,
              lavimplied = NULL,
              lavpartable = lavpartable,
              lavmodel = lavmodel_start,
              lavoptions = lavoptions,
              fx_tol = fx_tol,
              dx_tol = em_dx_tol,
              max_iter = lavoptions$em.args$max_iter,
              mstep_verbose = isTRUE(lavoptions$em.args$verbose),
              acceleration = lavoptions$em.args$acceleration,
              fused = lavoptions$em.args$fused,
              sat_x_idx = h1_sat$x.idx,
              sat_x_value = h1_sat$value
            ),
            silent = TRUE
          )
        }
      }

      # EM -> nlminb hand-off (new in 0.7-1): the EM iterations stop
      # because the loglikelihood stalls (fx_tol), or because the gradient
      # becomes small (dx_tol); the latter is an absolute criterion that
      # depends on the scale of the parameters, and the solution may
      # still be (slightly) off. Therefore, we always refine the solution
      # with nlminb (0.7-3; before, only if max|grad| >= dx_tol),
      # warm-started at the EM values, so that the final solution meets
      # the same convergence criteria as a solution found by nlminb
      # alone; if nlminb gets lost in parameter space (non-finite values,
      # a worse solution) or does not converge, we keep the EM solution;
      # returns list(x = , accepted = )
      run_handoff <- function(x) {
        accept <- FALSE
        lavmodel_em <- lav_model_set_parameters(lavmodel,
          x = as.numeric(x))
        dx_em <- try(lav_model_grad(
          lavmodel = lavmodel_em,
          lavsamplestats = lavsamplestats,
          lavdata = lavdata,
          lavcache = lavcache
        ), silent = TRUE)
        # pd_lv = TRUE: an EM solution that is not admissible (this should
        # not happen: the M-step is constrained) is never kept
        pd_bad <- !is.null(pd) &&
          !lav_model_pd_admissible(as.numeric(x), pd = pd)
        # (the gradient is only used to check if nlminb can start here)
        if (!inherits(dx_em, "try-error") && all(is.finite(dx_em))) {
          if (lav_verbose()) {
            cat("EM ended (max|grad| = ", max(abs(dx_em)),
                "); handing off to nlminb\n")
          }
          # objective at the EM solution (for the accept/reject check)
          fx_em <- try(lav_model_objective(
            lavmodel = lavmodel_em,
            lavsamplestats = lavsamplestats,
            lavdata = lavdata,
            lavcache = lavcache
          ), silent = TRUE)
          lavoptions2 <- lavoptions
          lavoptions2$optim.method <- "nlminb"
          # keep the same saturated-block policy as the EM phase: if the
          # EM pinned those blocks at their h1 values, nlminb should too
          # (do not re-estimate them); otherwise leave them free. Either
          # way the EM solution is the warm start.
          lavoptions2$optim.fix.saturated <- fix_sat
          x2 <- try(
            lav_model_est(
              lavmodel = lavmodel_em, # warm start at the EM solution
              lavpartable = lavpartable,
              lavh1 = lavh1,
              lavsamplestats = lavsamplestats,
              lavdata = lavdata,
              lavoptions = lavoptions2,
              lavcache = lavcache
            ),
            silent = TRUE
          )
          accept <- (!inherits(x2, "try-error") &&
            isTRUE(attr(x2, "converged")) &&
            all(is.finite(x2)) &&
            is.finite(attr(x2, "fx")[1]) &&
            (pd_bad || inherits(fx_em, "try-error") ||
             !is.finite(fx_em[1]) ||
             attr(x2, "fx")[1] <= fx_em[1] + 1e-10))
          if (accept) {
            x <- x2
          }
          if (lav_verbose()) {
            if (accept) {
              cat("nlminb hand-off accepted (fx = ",
                  attr(x2, "fx")[1], ")\n")
            } else {
              cat("nlminb hand-off rejected; keeping the EM solution\n")
            }
          }
        }
        list(x = x, accepted = accept)
      }

      # early hand-off (new in 0.7-1): when the nlminb hand-off is
      # active, the EM phase does not need to iterate until fx_tol --
      # it only needs to get close enough for a reliable warm start;
      # run the EM with a loosened tolerance, and let nlminb finish
      # (a safety net below reverts to the strict tolerance if nlminb
      # fails)
      early_flag <- handoff_flag &&
        !isFALSE(lavoptions$em.args$early_handoff) &&
        em_fx_tol < 1e-03
      x <- run_em(lavmodel, if (early_flag) 1e-03 else em_fx_tol)

      # pd_lv = TRUE: if the (constrained) EM failed, or if its solution is
      # not admissible while the nlminb hand-off is switched off, use
      # nlminb (with pd_lv = TRUE) instead
      if (!is.null(pd) &&
          (inherits(x, "try-error") ||
           (!handoff_flag &&
            !lav_model_pd_admissible(as.numeric(x), pd = pd)))) {
        lavoptions2 <- lavoptions
        lavoptions2$optim.method <- "nlminb"
        x <- try(
          lav_model_est(
            lavmodel = if (inherits(x, "try-error")) {
              lavmodel
            } else {
              lav_model_set_parameters(lavmodel, x = as.numeric(x))
            },
            lavpartable = lavpartable,
            lavh1 = lavh1,
            lavsamplestats = lavsamplestats,
            lavdata = lavdata,
            lavoptions = lavoptions2,
            lavcache = lavcache
          ),
          silent = TRUE
        )
        handoff_flag <- FALSE
      }

      if (handoff_flag && !inherits(x, "try-error")) {
        out_h <- run_handoff(x)
        x <- out_h$x
        if (early_flag && !out_h$accepted) {
          # safety net: nlminb could not improve on the loose EM
          # solution; finish the EM iterations with the strict
          # tolerance (warm start at the current values), and try the
          # hand-off once more (this reproduces the non-early
          # behavior)
          if (lav_verbose()) {
            cat("early hand-off failed; resuming EM with fx_tol = ",
                em_fx_tol, "\n")
          }
          x_strict <- run_em(
            lav_model_set_parameters(lavmodel, x = as.numeric(x)),
            em_fx_tol
          )
          if (!inherits(x_strict, "try-error")) {
            x <- run_handoff(x_strict)$x
          }
        }
      }

      # Gauss-Newton (Fisher scoring with Levenberg-Marquardt damping);
      # the default for DLS
    } else if (lavoptions$optim.method == "gn") {
      x <- try(
        lav_optim_gn(
          lavmodel = lavmodel,
          lavsamplestats = lavsamplestats,
          lavdata = lavdata,
          lavpartable = lavpartable,
          lavoptions = lavoptions
        ),
        silent = TRUE
      )

      # reduced-bias M-estimation (RBM); optim.method is nlminb, so this is
      # keyed on the estimator.args marker instead
    } else if (!is.null(lavoptions$estimator.args$rbm_method)) {
      x <- try(
        lav_model_est_rbm(
          lavmodel = lavmodel,
          lavpartable = lavpartable,
          lavsamplestats = lavsamplestats,
          lavdata = lavdata,
          lavoptions = lavoptions,
          lavcache = lavcache
        ),
        silent = TRUE
      )

      # Quasi-Newton
    } else {
      # for backwards compatibility (<0.6)
      if (is.null(lavoptions$optim.attempts)) {
        lavoptions$optim.attempts <- 1L
      }

      # an attempt is unusable if it failed, did not converge, or ran
      # away (see lav_model_est_runaway()); the first runaway solution is
      # kept aside as a last resort
      unusable <- function(x) {
        inherits(x, "try-error") || !attr(x, "converged") ||
          isTRUE(attr(x, "runaway"))
      }
      x_runaway <- NULL
      # the non-converged attempt with the smallest finite objective value:
      # returned (with its warning) when no attempt is usable, rather than
      # whichever attempt happened to run last (e.g., a fallback start at
      # which the objective is not even finite)
      x_best_fail <- NULL
      fx_of <- function(x) {
        if (inherits(x, "try-error")) {
          return(as.numeric(NA))
        }
        # a capped objective (the stand-in for a non-finite value, 1e20,
        # or 1e10 for L-BFGS-B) is not a usable value
        if (isTRUE(attr(x, "fx_capped"))) {
          return(as.numeric(NA))
        }
        fx <- attr(x, "fx")[1]
        if (is.null(fx) || !is.finite(fx) || fx >= 1e20) {
          return(as.numeric(NA))
        }
        fx
      }
      keep_best_fail <- function(x) {
        fx <- fx_of(x)
        if (!is.na(fx) && !isTRUE(attr(x, "converged")) &&
            (is.null(x_best_fail) || fx < fx_of(x_best_fail))) {
          x_best_fail <<- x
        }
        invisible(NULL)
      }


      # try 1
      if (lav_verbose()) {
        cat("attempt 1 -- default options\n")
      }
      x <- try(
        lav_model_est(
          lavmodel = lavmodel,
          lavpartable = lavpartable,
          lavh1 = lavh1,
          lavsamplestats = lavsamplestats,
          lavdata = lavdata,
          lavoptions = lavoptions,
          lavcache = lavcache
        ),
        silent = TRUE
      )
      if (!inherits(x, "try-error") && isTRUE(attr(x, "runaway"))) {
        x_runaway <- x
      }
      keep_best_fail(x)

      # try 2: optim.parscale = "standardize" (new in 0.6-7)
      if (lavoptions$optim.attempts > 1L &&
        lavoptions$rstarts == 0L && unusable(x)) {
        lavoptions2 <- lavoptions
        lavoptions2$optim.parscale <- "standardized"
        if (lav_verbose()) {
          str(x)
          cat("attempt 2 -- optim_parscale = \"standardized\"\n")
        }
        x <- try(
          lav_model_est(
            lavmodel = lavmodel,
            lavpartable = lavpartable,
            lavh1 = lavh1,
            lavsamplestats = lavsamplestats,
            lavdata = lavdata,
            lavoptions = lavoptions2,
            lavcache = lavcache
          ),
          silent = TRUE
        )
        if (is.null(x_runaway) && !inherits(x, "try-error") &&
            isTRUE(attr(x, "runaway"))) {
          x_runaway <- x
        }
        keep_best_fail(x)
      }

      # try 3: start = "simple"
      if (lavoptions$optim.attempts > 2L &&
        lavoptions$rstarts == 0L && unusable(x)) {
        if (lav_verbose()) {
          str(x)
          cat("attempt 3 -- start = \"simple\"\n")
        }
        x <- try(
          lav_model_est(
            lavmodel = lavmodel,
            lavpartable = lavpartable,
            lavh1 = lavh1,
            lavsamplestats = lavsamplestats,
            lavdata = lavdata,
            lavoptions = lavoptions,
            start = "simple",
            lavcache = lavcache
          ),
          silent = TRUE
        )
        if (is.null(x_runaway) && !inherits(x, "try-error") &&
            isTRUE(attr(x, "runaway"))) {
          x_runaway <- x
        }
        keep_best_fail(x)
      }

      # try 4: start = "simple" + optim.parscale = "standardize"
      if (lavoptions$optim.attempts > 3L &&
        lavoptions$rstarts == 0L && unusable(x)) {
        lavoptions2 <- lavoptions
        lavoptions2$optim.parscale <- "standardized"
        if (lav_verbose()) {
          str(x)
          cat(
            "attempt 4 -- optim_parscale = \"standardized\" + ",
            "start = \"simple\"\n"
          )
        }
        x <- try(
          lav_model_est(
            lavmodel = lavmodel,
            lavpartable = lavpartable,
            lavh1 = lavh1,
            lavsamplestats = lavsamplestats,
            lavdata = lavdata,
            lavoptions = lavoptions2,
            start = "simple",
            lavcache = lavcache
          ),
          silent = TRUE
        )
        if (is.null(x_runaway) && !inherits(x, "try-error") &&
            isTRUE(attr(x, "runaway"))) {
          x_runaway <- x
        }
        keep_best_fail(x)
      }


      # random starts? -- new in 0.6-18
      # run this even if we already have a converged solution
      # perhaps we find a better solution?
      if (lavoptions$rstarts > 0L) {
        x_rstarts <- vector("list", length = lavoptions$rstarts)
        if (lav_verbose()) {
          str(x)
          cat("trying again with random starts (", lavoptions$rstarts,
            " in total):\n",
            sep = ""
          )
        }
        for (i in seq_len(lavoptions$rstarts)) {
          if (lav_verbose()) {
            cat("-- random start run: ", i, "\n")
          }
          x_rstarts[[i]] <-
            try(
              lav_model_est(
                lavmodel = lavmodel,
                lavpartable = lavpartable,
                lavh1 = lavh1,
                lavsamplestats = lavsamplestats,
                lavdata = lavdata,
                lavoptions = lavoptions,
                start = "random",
                lavcache = lavcache
              ),
              silent = TRUE
            )
        }

        # pick best solution (if any)
        x_converged <- vector("list", length = 0L)
        fx_rstarts <- numeric(0L)
        ok_flag <- sapply(x_rstarts, function(x) !unusable(x))
        if (sum(ok_flag) > 0L) {
          x_converged <- x_rstarts[ok_flag]
        }
        if (length(x_converged) > 0L) {
          fx_rstarts <- sapply(x_converged, "attr", "fx")
          x_best <- x_converged[[which.min(fx_rstarts)]]
          fx_best <- attr(x_best, "fx")[1]

          # if we did not find a usable solution, use x.best
          if (unusable(x)) {
            x <- x_best


            # if we already had a converged solution, only replace
            # if fx.best is better than attr(x, "fx")[1]
          } else {
            if (fx_best < attr(x, "fx")[1]) {
              x <- x_best
            }
          }
        }

        attr(x, "x.rstarts") <- x_rstarts
      } # random starts

      # last resort: nothing usable, but we did see a converged (runaway)
      # solution; return that one (with its warning) rather than a
      # non-converged one
      if (!is.null(x_runaway) &&
          (inherits(x, "try-error") || !attr(x, "converged"))) {
        x <- x_runaway
      }
      # still nothing usable: return the non-converged attempt with the
      # smallest finite objective value (with its warning)
      if (!is.null(x_best_fail) &&
          (inherits(x, "try-error") || !attr(x, "converged")) &&
          (is.na(fx_of(x)) || fx_of(x) > fx_of(x_best_fail))) {
        x <- x_best_fail
      }
    }

    # optimization failed with error
    if (inherits(x, "try-error")) {
      warn_txt <- gettext("Model estimation FAILED! Returning starting values.")
      x <- lav_model_get_parameters(
        lavmodel = lavmodel,
        type = "free"
      ) # starting values
      attr(x, "iterations") <- 0L
      attr(x, "converged") <- FALSE
      attr(x, "warn.txt") <- warn_txt
      attr(x, "control") <- lavoptions$control
      attr(x, "dx") <- numeric(0L)
      fx <- as.numeric(NA)
      attr(fx, "fx.group") <- as.numeric(NA)
      attr(x, "fx") <- fx
    }

    # if a warning was produced, say it here
    warn_txt <- attr(x, "warn.txt")
    if (!is.null(warn_txt) && nchar(warn_txt) > 0L) {
      lav_msg_warn(gettext(warn_txt))
    }

    # in case of non-linear constraints: store final con.jac and con.lambda
    # in lavmodel
    if (!is.null(attr(x, "con.jac"))) {
      lavmodel@con.jac <- attr(x, "con.jac")
    }
    if (!is.null(attr(x, "con.lambda"))) {
      lavmodel@con.lambda <- attr(x, "con.lambda")
    }

    # pd_lv = TRUE: (almost) on the boundary?
    if (!is.null(pd) && isTRUE(attr(x, "converged"))) {
      # reference: the largest model-implied variance (per block)
      var_ref <- try(sapply(
        lav_model_sigma(lav_model_set_parameters(lavmodel,
          x = as.numeric(x))),
        function(sigma) max(diag(sigma))
      ), silent = TRUE)
      if (inherits(var_ref, "try-error") || !is.numeric(var_ref)) {
        var_ref <- NULL
      }
      # the gradient in the original metric (not zero on the boundary):
      # needed for the second-order term of the observed information
      pd_dx <- try(lav_model_grad(
        lavmodel = lav_model_set_parameters(lavmodel, x = as.numeric(x)),
        lavsamplestats = lavsamplestats,
        lavdata = lavdata,
        lavcache = lavcache,
        type = "free",
        group_weight = TRUE, # as in lav_model_info_observed()
        ceq_simple = lavmodel@ceq.simple.only
      ), silent = TRUE)
      if (inherits(pd_dx, "try-error")) {
        pd_dx <- NULL
      }
      pd_boundary <- lav_model_pd_boundary(as.numeric(x), pd = pd,
                                           var_ref = var_ref, dx = pd_dx)
      if (length(pd_boundary$names) > 0L) {
        # treat the boundary as a set of active (inequality) constraints:
        # add their jacobian to con.jac, so that the standard errors are
        # computed on the tangent space of the boundary (just like a
        # parameter that sits on a simple bound); as for all inequality
        # constraints, the degrees of freedom are not affected
        pd_jac <- pd_boundary$jac
        pd_hess <- pd_boundary$hess
        if (lavmodel@ceq.simple.only) {
          # con.jac lives in the unconstrained (unco) parameter space
          unco_id <- lavpartable$free[lavpartable$free > 0L]
          pd_jac_unco <- matrix(0, nrow(pd_jac), length(unco_id))
          unco_pos <- match(pd$x_idx, unco_id)
          pd_jac_unco[, unco_pos] <- pd_jac[, pd$x_idx]
          pd_jac <- pd_jac_unco
          if (!is.null(pd_hess)) {
            pd_hess_unco <- matrix(0, length(unco_id), length(unco_id))
            pd_hess_unco[unco_pos, unco_pos] <- pd_hess[pd$x_idx, pd$x_idx]
            pd_hess <- pd_hess_unco
          }
        }
        con_jac <- lavmodel@con.jac
        if (nrow(pd_jac) > 0L &&
            (nrow(con_jac) == 0L || ncol(con_jac) == ncol(pd_jac))) {
          n_old <- nrow(con_jac)
          new_idx <- n_old + seq_len(nrow(pd_jac))
          if (n_old == 0L) {
            new_jac <- pd_jac
            ceq_idx <- inactive_idx <- cin_idx <- integer(0L)
          } else {
            new_jac <- rbind(con_jac[, , drop = FALSE], pd_jac)
            ceq_idx <- attr(con_jac, "ceq.idx")
            cin_idx <- attr(con_jac, "cin.idx")
            inactive_idx <- attr(con_jac, "inactive.idx")
          }
          attr(new_jac, "inactive.idx") <- as.integer(inactive_idx)
          attr(new_jac, "cin.idx") <- as.integer(c(cin_idx, new_idx))
          attr(new_jac, "ceq.idx") <- as.integer(ceq_idx)
          attr(new_jac, "pd.idx") <- as.integer(new_idx)
          # second-order term for the observed information (hessian)
          attr(new_jac, "pd.hessian") <- pd_hess
          lavmodel@con.jac <- new_jac
          lavmodel@con.lambda <- c(
            if (length(lavmodel@con.lambda) == n_old) {
              lavmodel@con.lambda
            } else {
              numeric(n_old)
            },
            numeric(nrow(pd_jac))
          )
        }
        lav_msg_warn(gettextf(
          "pd_lv = TRUE: the solution is on the boundary of the admissible
          region: the variance-covariance matrix of the following latent
          variables is singular: %s. The standard errors are computed as
          if the model was restricted to this boundary (some standard
          errors may be zero); the degrees of freedom are not adjusted,
          and the test statistic(s) may not follow a chi-square
          distribution.",
          lav_msg_view(pd_boundary$names, "none", FALSE)))
      }
    }

    # lasso/enet penalty terms: the parameters that are held at their
    # target are treated as fixed parameters: add a row (per parameter) to
    # con.jac, so that the standard errors of the other parameters are
    # computed as if these parameters were fixed (their own standard errors
    # are zero); the degrees of freedom are adjusted (see lav_test_df())
    pen_held_jac <- attr(x, "pen_held_jac")
    attr(x, "pen_held_jac") <- NULL
    if (!is.null(pen_held_jac) && nrow(pen_held_jac) > 0L) {
      held_jac <- lav_penalty_held_jac(pen_held_jac, lavmodel = lavmodel,
                                       lavpartable = lavpartable)
      con_jac <- lavmodel@con.jac
      if (nrow(con_jac) == 0L || ncol(con_jac) == ncol(held_jac)) {
        n_old <- nrow(con_jac)
        new_idx <- n_old + seq_len(nrow(held_jac))
        if (n_old == 0L) {
          new_jac <- held_jac
          con_attr <- list()
        } else {
          new_jac <- rbind(con_jac[, , drop = FALSE], held_jac)
          con_attr <- attributes(con_jac)
        }
        for (name in setdiff(names(con_attr), c("dim", "dimnames"))) {
          attr(new_jac, name) <- con_attr[[name]]
        }
        for (name in c("inactive.idx", "cin.idx", "ceq.idx")) {
          if (is.null(attr(new_jac, name))) {
            attr(new_jac, name) <- integer(0L)
          }
        }
        attr(new_jac, "pen.idx") <- as.integer(new_idx)
        lavmodel@con.jac <- new_jac
        lavmodel@con.lambda <- c(
          if (length(lavmodel@con.lambda) == n_old) {
            lavmodel@con.lambda
          } else {
            numeric(n_old)
          },
          numeric(nrow(held_jac))
        )
      }
    }

    # store parameters in lavmodel
    lavmodel <- lav_model_set_parameters(lavmodel, x = as.numeric(x))

    # store parameters in @ParTable$est
    lavpartable$est <- lav_model_get_parameters(
      lavmodel = lavmodel,
      type = "user", extra = TRUE
    )
    # penalized equalities (op "=p="): store lhs - rhs
    pen_con_idx <- which(lavpartable$op == "=p=")
    if (length(pen_con_idx) > 0L) {
      pen_con_val <- try(lav_penalty_con_function(lavpartable)(
        lav_model_get_parameters(lavmodel = lavmodel, type = "free")
      ), silent = TRUE)
      if (!inherits(pen_con_val, "try-error") &&
          length(pen_con_val) == length(pen_con_idx)) {
        lavpartable$est[pen_con_idx] <- pen_con_val
      }
    }

    if (lav_verbose()) {
      cat("lavoptim    ... done.\n")
    }
  } else {
    x <- numeric(0L)
    attr(x, "iterations") <- 0L
    attr(x, "converged") <- FALSE
    attr(x, "warn.txt") <- ""
    attr(x, "control") <- lavoptions$control
    attr(x, "dx") <- numeric(0L)

    # the derived model-matrix elements (the scaling factors under
    # parameterization = "theta", the residual variances of the ordinal
    # indicators under parameterization = "delta", the composite
    # variances) are only filled in by lav_model_set_parameters(); without
    # it, the stored GLIST would be internally inconsistent with the
    # starting values, and the objective below (and any later user call
    # of lav_model_objective() on the @Model slot) would be wrong, or
    # even +Inf (issue #635)
    if (lavmodel@categorical || lavmodel@correlation ||
        lavmodel@composites) {
      lavmodel <- lav_model_set_parameters(lavmodel,
        x = lav_model_get_parameters(lavmodel, type = "free")
      )
    }

    fx <- try(lav_model_objective(
      lavmodel = lavmodel,
      lavsamplestats = lavsamplestats, lavdata = lavdata,
      lavcache = lavcache
    ), silent = TRUE)
    if (!inherits(fx, "try-error")) {
      attr(x, "fx") <- fx
    } else {
      fx <- as.numeric(NA)
      attr(fx, "fx.group") <- as.numeric(NA)
      attr(x, "fx") <- fx
    }

    # store the (starting) parameters in @ParTable$est; the derived
    # elements are taken from the (now consistent) model matrices, all
    # other rows (including :=/==/</> rows) keep their start value
    lavpartable$est <- lavpartable$start
    if (lavmodel@categorical || lavmodel@correlation ||
        lavmodel@composites) {
      est_user <- lav_model_get_parameters(
        lavmodel = lavmodel, type = "user", extra = FALSE
      )
      par_idx <- which(!lavpartable$op %in% c("==", "<", ">", ":=", "=p="))
      lavpartable$est[par_idx] <- est_user[par_idx]
    }
  }

  # should we fake/force convergence? (eg. to enforce the
  # computation of a test statistic)
  if (lavoptions$optim.force.converged) {
    attr(x, "converged") <- TRUE
  }

  # store optimization info in lavoptim
  lavoptim <- list()
  x2 <- x
  attributes(x2) <- NULL
  lavoptim$x <- x2
  lavoptim$dx <- attr(x, "dx")
  lavoptim$npar <- length(x)
  lavoptim$iterations <- attr(x, "iterations")
  lavoptim$converged <- attr(x, "converged")
  lavoptim$warn.txt <- attr(x, "warn.txt")
  lavoptim$parscale <- attr(x, "parscale")
  lavoptim$parscale_packed <- attr(x, "parscale_packed")
  lavoptim$partrace <- attr(x, "partrace")
  # penalty terms: store the value of the penalized objective function, and
  # the value of each penalty term; from here on, fx is the unpenalized
  # objective function (evaluated at the penalized estimates)
  if (!is.null(attr(x, "fx_model"))) {
    lavoptim$fx.pen <- as.numeric(attr(x, "fx"))
    lavoptim$penalty <- attr(x, "fx_pen")
    if (!is.null(attr(x, "pen_held"))) {
      lavoptim$pen_held <- as.integer(attr(x, "pen_held"))
      lavoptim$pen_held_con <- as.integer(attr(x, "pen_held_con"))
      lavoptim$pen_kink <- attr(x, "pen_kink")
      attr(x, "pen_held") <- attr(x, "pen_held_con") <- NULL
      attr(x, "pen_kink") <- NULL
    }
    attr(x, "fx") <- attr(x, "fx_model")
    attr(x, "fx_model") <- attr(x, "fx_pen") <- NULL
  }
  # shrinkage: fx is the objective function for the (original) sample
  # statistics, evaluated at the estimates
  if (!is.null(shrink)) {
    lavoptim$fx.shrink <- as.numeric(attr(x, "fx"))
    lavoptim$shrinkage <- shrink$info
    fx_orig <- try(lav_model_objective(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats_orig,
      lavdata = lavdata, lavcache = lavcache
    ), silent = TRUE)
    if (!inherits(fx_orig, "try-error")) {
      attr(x, "fx") <- fx_orig
    }
  }
  fx_copy <- fx <- attr(x, "fx")
  attributes(fx) <- NULL
  lavoptim$fx <- fx
  lavoptim$fx.group <- attr(fx_copy, "fx.group")
  if (!is.null(attr(fx_copy, "logl.group"))) {
    lavoptim$logl.group <- attr(fx_copy, "logl.group")
    lavoptim$logl <- sum(lavoptim$logl.group)
  } else {
    lavoptim$logl.group <- as.numeric(NA)
    lavoptim$logl <- as.numeric(NA)
  }
  lavoptim$control <- attr(x, "control")
  if (!is.null(attr(x, "x.rstarts"))) {
    lavoptim$x.rstarts <- attr(x, "x.rstarts")
  }

  lavpartable <- lav_pt_set_cache(lavpartable, force = TRUE)
  list(
    lavoptim = lavoptim, lavmodel = lavmodel, lavpartable = lavpartable,
    x = x,
    # lavoptions may have been updated (e.g., the em -> nlminb
    # fallback): return it, so that the fitted object records the
    # optimizer that was actually used
    lavoptions = lavoptions
  )
}
