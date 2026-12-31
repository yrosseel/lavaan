# contributed by Ed Merkle (17 Jan 2013)
# WLS version contributed by Franz Classe (March 2024)
# (adapted for inclusion in lavaan by YR)


# YR 12 Feb 2013: small changes to match the results of lav_model_gradient
#                 in the multiple group case
# YR 30 May 2014: handle 1-variable case (fixing apply in lines 56, 62, 108)
# YR 05 Nov 2015: add remove.duplicated = TRUE, to cope with strucchange in
#                 case of simple equality constraints
# YR 19 Nov 2015: if constraints have been used, compute case-wise Lagrange
#                 multipliers, and define the scores as: SC + (t(R) lambda)
# YR 05 Feb 2016: catch conditional.x = TRUE: no support (for now), until
#                 we can use the generic 0.6 infrastructure for scores,
#                 including the missing-values case
# YR 16 Feb 2016: adapt to changed @Mp slot elements; add remove.empty.cases=
#                 argument
# YR 12 Mar 2024: make lintr (more) happy; include WLS code from Franz Classe
#                 move ML-specific code to lav_sc_ml() function
# YR 26 Apr 2025: add lav_scores_gls()

lav_sc <- function(object, scaling = FALSE,
                   ignore_constraints = FALSE,
                   remove_duplicated = TRUE,
                   remove_empty_cases = TRUE) {
  stopifnot(inherits(object, "lavaan"))

  # check object
  object <- lav_object_check_version(object)

  # what if estimator is not ML or WLS?
  # avoid hard error (using stop); throw a warning, and return an empty matrix
  if (!object@Options$estimator %in% c("ML", "WLS", "GLS", "ULS", "PML")) {
    lav_msg_warn(gettext("scores only available if estimator is ML"))
    return(matrix(0, 0, 0))
  }

  # check if conditional.x = TRUE
  # (exceptions: PML supports exogenous covariates through the pairwise
  # likelihood machinery itself; for ML (single-level, continuous) the
  # lav_mvreg_* score kernels are used; for ML (two-level, continuous), see
  # lav_sc_ml_2l())
  if (object@Model@conditional.x &&
      !(object@Options$estimator == "PML" ||
        (object@Options$estimator == "ML" &&
         !object@Model@categorical))) {
    lav_msg_stop(gettext("scores not available (yet) if conditional_x = TRUE"))
  }

  # shortcuts
  lavdata <- object@Data
  lavmodel <- object@Model
  lavsamplestats <- object@SampleStats
  lavoptions <- object@Options

  ## number variables/sample size
  # ntab <- unlist(lavsamplestats@nobs)
  ## change in 0.5-17: we keep the 'empty cases'
  ##                   and 'fill' in the scores at their 'case.idx'
  ##                   later, we remove the 'empty rows'
  # ntot <- max( object@Data@case.idx[[ object@Data@ngroups ]] )
  ntab <- unlist(lavdata@norig)
  ntot <- sum(ntab)
  npar <- lav_inspect_npar(object, ceq = FALSE)
  # with simple equality constraints (ceq.simple), the casewise scores are first
  # computed in the larger 'unco' space (one column per non-collapsed parameter,
  # matching Delta); they are collapsed to the free parameters further below
  if (lavmodel@ceq.simple.only) {
    npar <- lavmodel@nx.unco
  }

  # two-level models: the loglikelihood is a sum over the CLUSTERS (not
  # over the observations), and the scores are cluster-wise scores (one row
  # per cluster)
  twolevel <- lavdata@nlevels > 1L
  if (twolevel) {
    score_matrix <- lav_sc_ml_2l(
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavmodel = lavmodel, lavimplied = object@implied, scaling = scaling
    )
  } else if (object@Options$estimator == "ML") {
    moments <- fitted(object)
    score_matrix <- lav_sc_ml(
      ntab = ntab, ntot = ntot, npar = npar,
      moments = moments, lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavmodel = lavmodel, lavoptions = lavoptions, scaling = scaling
    )
  } else if (object@Options$estimator == "WLS" && lavmodel@categorical) {
    # check if ALL observed variables are ordered
    ov_names <- unlist(lavdata@ov.names)
    ov_idx <- which(lavdata@ov$name %in% ov_names)
    if (!all(lavdata@ov$type[ov_idx] == "ordered")) {
      lav_msg_stop(gettext(
        "WLS scores only available if all observed variables are ordered."))
    }

    # compute WLS scores
    score_matrix <- lav_sc_wls(
      ntab = ntab, ntot = ntot, npar = npar,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavmodel = lavmodel, lavoptions = lavoptions
    )
  } else if (!lavmodel@categorical &&
             object@Options$estimator %in% c("GLS", "ULS", "WLS")) {
    # compute WLS/GLS/ULS `scores'
    score_matrix <- lav_sc_ls(
      ntab = ntab, ntot = ntot, npar = npar,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavmodel = lavmodel, lavoptions = lavoptions
    )
  } else if (object@Options$estimator == "PML") {
    # casewise scores of the pairwise log-likelihood
    score_matrix <- lav_sc_pml(
      ntot = ntot, npar = npar,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavmodel = lavmodel, lavimplied = object@implied,
      lavcache = object@Cache
    )
  } else {
    # should not happen
    lav_msg_fixme("this should not happen")
  }

  # sampling weights? the casewise score contributions become wt_i * s_i,
  # so that the column sums equal the (weighted) gradient (= 0 at the MLE),
  # and crossprod() yields the design-based information that is also used
  # for the (robust) standard errors. This is a no-op without weights.
  if (length(lavdata@sampling.weights) > 0L && !twolevel) {
    wt_full <- numeric(ntot)
    for (g in seq_len(lavdata@ngroups)) {
      wt_full[lavdata@case.idx[[g]]] <- lavdata@weights[[g]]
    }
    score_matrix <- score_matrix * wt_full
  }

  # handle empty rows (not for two-level models: one row per cluster)
  if (remove_empty_cases && !twolevel) {
    # empty.idx <- which( apply(score_matrix, 1L,
    #                        function(x) sum(is.na(x))) == ncol(score_matrix) )
    # note: empty.idx refers to the rows within a group
    empty_idx <- unlist(lapply(seq_along(lavdata@Mp), function(g) {
      lavdata@case.idx[[g]][lavdata@Mp[[g]]$empty.idx]
    }))
    if (length(empty_idx) > 0L) {
      score_matrix <- score_matrix[-empty_idx, , drop = FALSE]
    }
  }

  # provide column names
  colnames(score_matrix) <- names(lav_inspect_coef(object,
    type = "free", add_labels = TRUE
  ))

  # handle general EQUALITY constraints, so that the sum of the columns
  # equals zero
  # note: for ceq.simple.only models there are no explicit ceq/cin indices, but
  # the (synthesized) con.jac encodes the simple equalities in the 'unco' space;
  # projecting here makes the full (remove.duplicated = FALSE) scores respect the
  # constraints, exactly as for explicit equality constraints. This projection
  # does NOT affect the collapsed scores below, since con.jac %*% ceq.simple.K = 0
  #
  # INEQUALITY constraints are excluded from the projection (fixed July
  # 2026): at an interior solution their Lagrange multipliers are zero and
  # the estimator's scores have genuine sampling variability in those
  # directions; projecting on them (as the old code did, for ALL con.jac
  # rows) forced those score components to sum to zero and corrupted the
  # scores -- eg for any fit with bounds = "wide.zerovar", whose bounds are
  # synthesized as linear cin rows.
  if (!ignore_constraints && nrow(lavmodel@con.jac) > 0L) {
    r_full <- lavmodel@con.jac[, , drop = FALSE]
    # equality rows of con.jac (the "ceq.idx" attribute); for the
    # synthesized ceq.simple con.jac (no explicit constraints) all rows are
    # equalities. If the attribute is absent (very old objects), fall back
    # to the historical all-rows behaviour.
    ceq_rows <- attr(lavmodel@con.jac, "ceq.idx")
    if (is.null(ceq_rows)) {
      if (lavmodel@ceq.simple.only ||
          sum(lavmodel@ceq.linear.idx, lavmodel@ceq.nonlinear.idx) > 0) {
        ceq_rows <- seq_len(nrow(r_full))
      } else {
        ceq_rows <- integer(0L)
      }
    }
    if (length(ceq_rows) > 0L) {
      if (length(ceq_rows) < nrow(r_full)) {
        # drop the INEQUALITY rows BEFORE computing the multipliers (the
        # 'pre' factor is built from the full constraint jacobian and is
        # not row-separable)
        object@Model@con.jac <- r_full[ceq_rows, , drop = FALSE]
      }
      r_matrix <- object@Model@con.jac[, , drop = FALSE]
      pre <- lav_con_lambda_pre(object)
      # LAMBDA <- -1 * t(pre %*% t(score_matrix))
      # RLAMBDA <- t(t(r_matrix) %*% t(LAMBDA))
      score_matrix <- score_matrix -
        t(t(r_matrix) %*% pre %*% t(score_matrix))
    }
  }

  # handle simple equality constraints
  if (remove_duplicated && lavmodel@eq.constraints) {
    simple_flag <- lav_con_check_simple(lavmodel)
    if (simple_flag) {
      k_matrix <- lav_con_r2k(lavmodel)
      score_matrix <- score_matrix %*% k_matrix
    } else {
      lav_msg_warn(gettext(
        "remove.duplicated is TRUE, but equality constraints do not appear
        to be simple; returning full scores"))
    }
  } else if (remove_duplicated && lavmodel@ceq.simple.only) {
    # collapse the 'unco'-space scores to the free parameters: the score for a
    # free parameter is the sum of the scores of the parameters that share it
    # (ceq.simple.K is the nx.unco x nx.free duplication matrix)
    score_matrix <- score_matrix %*% lavmodel@ceq.simple.K
  }

  score_matrix
}

lavScores <- function(                                # nolint
                      object,
                      scaling = FALSE,
                      ignore_constraints = FALSE,
                      remove_duplicated = TRUE,
                      remove_empty_cases = TRUE,
                      ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)
  lav_sc(object, scaling = scaling,
        ignore_constraints = ignore_constraints,
        remove_duplicated = remove_duplicated,
        remove_empty_cases = remove_empty_cases)
}

# cluster-wise scores for two-level ML (complete or missing data): the
# derivative of the loglikelihood contribution of each cluster with respect
# to the model parameters; one row per cluster (per group: in the order of
# the first appearance of the cluster ids in the data; the groups are
# stacked); with cluster sampling weights, the score of a cluster is
# multiplied by its weight
#
# the kernels return the scores of -2 * logl with respect to the model-implied
# moments (Mu.W, vech(Sigma.W), Mu.B, vech(Sigma.B)), the row order of Delta
lav_sc_ml_2l <- function(lavdata = NULL,
                         lavsamplestats = NULL,
                         lavmodel = NULL,
                         lavimplied = NULL,
                         scaling = FALSE) {
  if (lavmodel@estimator != "ML") {
    lav_msg_stop(gettext(
      "scores for two-level models are only available if estimator is ML."))
  }
  if (lav_model_rs_flag(lavmodel)) {
    lav_msg_stop(gettext(
      "scores are not available (yet) for models with random slopes."))
  }
  if (is.null(lavimplied) || length(lavimplied) == 0L) {
    lavimplied <- lav_model_implied(lavmodel)
  }
  delta <- lav_model_delta(lavmodel = lavmodel)

  # conditional.x: the loglikelihood of y given x is the loglikelihood of
  # (y, x) minus a constant (the moments of x are fixed); therefore, we use
  # the unconditional moments, and the chain rule
  if (lavmodel@conditional.x) {
    jac <- lav_model_implied_cond2uncond_jac(
      lavimplied = lavimplied, ngroups = lavdata@ngroups, lavmodel = lavmodel
    )
    lavimplied <- lav_model_implied_cond2uncond(lavimplied)
    delta <- lapply(seq_along(delta), function(g) jac[[g]] %*% delta[[g]])
  }

  score_group <- vector("list", lavdata@ngroups)
  for (g in seq_len(lavdata@ngroups)) {
    mu_w <- lavimplied$mean[[(g - 1) * 2 + 1L]]
    mu_b <- lavimplied$mean[[(g - 1) * 2 + 2L]]
    sigma_w <- lavimplied$cov[[(g - 1) * 2 + 1L]]
    sigma_b <- lavimplied$cov[[(g - 1) * 2 + 2L]]
    if (lavsamplestats@missing.flag) {
      sc <- lav_mvn_cl_mi_sc_2l(
        y1 = lavdata@X[[g]], y2 = lavsamplestats@YLp[[g]][[2]]$Y2,
        lp = lavdata@Lp[[g]], mp = lavdata@Mp[[g]],
        mu_w = mu_w, sigma_w = sigma_w, mu_b = mu_b, sigma_b = sigma_b
      )
    } else {
      sc <- lav_mvn_cl_sc_2l(
        y1 = lavdata@X[[g]], ylp = lavsamplestats@YLp[[g]],
        lp = lavdata@Lp[[g]],
        mu_w = mu_w, sigma_w = sigma_w, mu_b = mu_b, sigma_b = sigma_b
      )
    }
    # from -2 * logl to logl, and from the moments to the parameters
    score_group[[g]] <- (-0.5 * sc) %*% delta[[g]]
  }
  score_matrix <- do.call(rbind, score_group)

  # scaling: the objective function is -logl / N
  if (scaling) {
    score_matrix <- -1 * score_matrix / lavsamplestats@ntotal
  }

  score_matrix
}

# YR 18 Jun 2026: the casewise H1 (saturated-model) scores are now computed by
#                 the (better tested) lav_mvn_sc_mu_sigma() (complete data) and
#                 lav_mvn_mi_sc_mu_sigma() (incomplete data) functions from the
#                 lav_mvnorm*.R files; this function only assembles them into the
#                 model-parameter scores via the Delta matrix. The mvn casewise
#                 score has the opposite sign of the old 'scores_h1' (so the old
#                 '-scores_h1 %*% Delta' becomes 'sc %*% Delta'), and produces
#                 vech(Sigma) with the diagonal already halved -- matching Delta.
lav_sc_ml <- function(ntab = 0L,
                      ntot = 0L,
                      npar = 0L,
                      moments = NULL,
                      lavdata = NULL,
                      lavsamplestats = NULL,
                      lavmodel = NULL,
                      lavoptions = NULL,
                      scaling = FALSE) {
  score_matrix <- matrix(NA, ntot, npar)

  # Delta matrix
  delta <- lav_model_delta(lavmodel = lavmodel)

  # rename moments
  moments_groups <- moments

  # group weights (only used if scaling = TRUE)
  group_w <- unlist(lavsamplestats@nobs) / lavsamplestats@ntotal

  for (g in 1:lavsamplestats@ngroups) {
    if (lavsamplestats@ngroups > 1) {
      moments <- moments_groups[[g]]
    }

    # conditional.x: casewise scores of the conditional (mvreg) likelihood,
    # with respect to (vec(Beta), vech(res.cov)) -- the same stat order as
    # the conditional.x Delta rows (meanstructure is always TRUE here)
    if (lavmodel@conditional.x) {
      if (!lavsamplestats@missing.flag) { # complete data
        sc <- lav_mvreg_sc_beta_sigma(
          y = lav_samp_wishart_y(lavdata@X[[g]],
            lavoptions = lavoptions, wt = lavdata@weights[[g]],
            gradient = TRUE
          ),
          exo = lav_samp_wishart_y(lavdata@eXo[[g]],
            lavoptions = lavoptions, wt = lavdata@weights[[g]],
            gradient = TRUE
          ),
          res_int = moments$res.int, res_slopes = moments$res.slopes,
          res_cov = moments$res.cov
        )
      } else { # incomplete data
        sc <- lav_mvreg_mi_sc_beta_sigma(
          y = lavdata@X[[g]], exo = lavdata@eXo[[g]],
          mp = lavdata@Mp[[g]],
          res_int = moments$res.int, res_slopes = moments$res.slopes,
          res_cov = moments$res.cov
        )
        # the (saturated) casewise score entries that refer to the
        # unobserved cells of a case are zero (see lav_sc_ml below)
        sc[is.na(sc)] <- 0
      }

      if (scaling && lavsamplestats@missing.flag) {
        sc <- group_w[g] * sc
      }

      wi <- lavdata@case.idx[[g]]
      score_matrix[wi, ] <- sc %*% delta[[g]]
      if (scaling) {
        score_matrix[wi, ] <- (-1 / ntot) * score_matrix[wi, ]
      }
      next
    }

    sigma_hat <- moments$cov
    nvar <- ncol(lavsamplestats@cov[[g]])

    # H1 (saturated) mean: model-implied if meanstructure, else sample mean
    if (lavmodel@meanstructure) {
      mu_hat <- moments$mean
    } else {
      mu_hat <- lavsamplestats@mean[[g]]
    }

    if (!lavsamplestats@missing.flag) { # complete data
      # (wishart likelihood: use the scale of the sample covariance matrix,
      #  so that the scores sum to zero)
      sc <- lav_mvn_sc_mu_sigma(
        y = lav_samp_wishart_y(lavdata@X[[g]],
          lavoptions = lavoptions, wt = lavdata@weights[[g]],
          gradient = TRUE
        ),
        mu = mu_hat, sigma_1 = sigma_hat
      )
    } else { # incomplete data
      sc <- lav_mvn_mi_sc_mu_sigma(
        y = lavdata@X[[g]], mp = lavdata@Mp[[g]],
        mu = mu_hat, sigma_1 = sigma_hat
      )
      # lav_mvn_mi_sc_mu_sigma() leaves NA in the score entries that refer to
      # the *unobserved* cells of a case; the (saturated) casewise score for a
      # missing variable is zero, so we zero them here before mapping through
      # Delta (the old implementation initialised these entries to 0).
      sc[is.na(sc)] <- 0
    } # missing

    # no mean structure: drop the (leading) mu columns
    if (!lavmodel@meanstructure) {
      sc <- sc[, -seq_len(nvar), drop = FALSE]
    }

    # scaling? (matches the historical behaviour: group weights are applied to
    # the incomplete-data scores only, then everything is scaled by -1/ntot)
    if (scaling && lavsamplestats@missing.flag) {
      sc <- group_w[g] * sc
    }

    wi <- lavdata@case.idx[[g]]
    score_matrix[wi, ] <- sc %*% delta[[g]]
    if (scaling) {
      score_matrix[wi, ] <- (-1 / ntot) * score_matrix[wi, ]
    }
  } # g

  # wishart likelihood, multiple groups: the weight of a group is n_g - 1 (and
  # not n_g), otherwise the scores do not sum to zero if there are equality
  # constraints across groups
  w_ratio <- lav_samp_group_w_ratio(lavsamplestats)
  for (g in seq_along(w_ratio)) {
    wi <- lavdata@case.idx[[g]]
    score_matrix[wi, ] <- w_ratio[g] * score_matrix[wi, ]
  }

  score_matrix
}

# casewise scores of the PAIRWISE log-likelihood (estimator = "PML"),
# YR July 2026. The chain is identical to the first-order information for
# PML (see lav_model_h1_info_firstorder()): lav_pml_dploglik_dimplied()
# provides the casewise derivatives with respect to the implied statistics
# (thresholds/means, slopes, variances, correlations), and the Delta matrix
# maps them to the model parameters:
#   sc_i(theta) = dlogPL_i/dtheta' = dlogPL_i/dimplied' %*% Delta
# The scores are in +logPL convention (they sum to ~zero at the PML
# solution), one row per (original) case, placed at case.idx -- exactly as
# lav_sc_ml(). Consequently crossprod(sc)/N reproduces the first-order
# (unit) information, and the huber.white sandwich built from these scores
# reproduces the default robust PML standard errors.
# Supported: complete data ("listwise") and missing = "available.cases"
# (the univariate part is included in the casewise scores); exogenous
# covariates go through the pairwise machinery itself (conditional.x).
# missing = "doubly.robust" is NOT covered (its correction terms are not
# part of lav_pml_dploglik_dimplied()), matching the first-order
# information code.
lav_sc_pml <- function(ntot = 0L,
                       npar = 0L,
                       lavdata = NULL,
                       lavsamplestats = NULL,
                       lavmodel = NULL,
                       lavimplied = NULL,
                       lavcache = NULL) {
  if (lavdata@missing == "doubly.robust") {
    lav_msg_stop(gettext(
      "casewise PML scores are not available (yet) for
       missing = \"doubly.robust\""))
  }
  score_matrix <- matrix(NA, ntot, npar)

  # Delta matrix
  delta <- lav_model_delta(lavmodel = lavmodel)

  # model-implied statistics
  if (is.null(lavimplied) || length(lavimplied) == 0L) {
    lavimplied <- lav_model_implied(lavmodel)
  }

  for (g in 1:lavsamplestats@ngroups) {
    if (lavmodel@conditional.x) {
      sigma_1 <- lavimplied$res.cov[[g]]
      mu <- lavimplied$res.mean[[g]]
      if (is.null(mu)) {
        mu <- lavimplied$res.int[[g]]
      }
      th <- lavimplied$res.th[[g]]
      pi0 <- lavimplied$res.slopes[[g]]
      exo <- lavdata@eXo[[g]]
    } else {
      sigma_1 <- lavimplied$cov[[g]]
      mu <- lavimplied$mean[[g]]
      th <- lavimplied$th[[g]]
      pi0 <- NULL
      exo <- NULL
    }

    sc <- lav_pml_dploglik_dimplied(
      sigma_hat = sigma_1,
      mu_hat = mu,
      th = th,
      th_idx = lavmodel@th.idx[[g]],
      num_idx = lavmodel@num.idx[[g]],
      x = lavdata@X[[g]],
      exo = exo,
      wt = NULL,
      pi0 = pi0,
      lavcache = lavcache[[g]],
      missing = lavdata@missing,
      scores = TRUE,
      negative = FALSE
    )

    wi <- lavdata@case.idx[[g]]
    score_matrix[wi, ] <- sc %*% delta[[g]]
  } # g

  score_matrix
}

# this function is based on code originally written by Franz Classe (Munich)
# for categorical data only!
lav_sc_wls <- function(ntab = 0L,
                       ntot = 0L,
                       npar = 0L,
                       lavdata = NULL,
                       lavsamplestats = NULL,
                       lavmodel = NULL,
                       lavoptions = NULL) {
  # internal function
  do_dummy_single_var <- function(x_1, lv, ntot, num) {
    xd <- matrix(NA, nrow = ntot, ncol = lv[num] - 1)
    x <- x_1[, num]
    minx <- min(x)
    categ <- minx - 1
    v <- 1
    while (categ < lv[num] - 1) {
      categ <- categ + 1
      xd[, v] <- ifelse(x > categ, 1, 0)
      v <- v + 1
    }

    xd
  }

  # container for scores
  score_matrix <- matrix(NA, ntot, npar)

  # Delta matrix
  delta <- lav_model_delta(lavmodel = lavmodel)

  # shortcuts
  lv <- lavdata@ov[["nlev"]]

  for (g in 1:lavsamplestats@ngroups) {
    nvar <- ncol(lavsamplestats@cov[[g]])
    x_1 <- lavdata@X[[g]]

    # convert categorical data to dummy variables
    # FIXME: skip continuous variables
    xd <- do.call(
      cbind,
      lapply(
        1:nvar,
        function(i) do_dummy_single_var(x_1, lv, ntot, i)
      )
    )

    # e1
    musd <- colMeans(xd)
    e1 <- t(t(xd) - musd)

    # e2
    mus <- colMeans(x_1)
    y_minus_mu <- t(apply(x_1, 1L, function(x) x - mus))
    s_vech <- t(apply(y_minus_mu, 1L, function(i) {
      lavaan::lav_mat_vech(tcrossprod(i), diagonal = FALSE)
    })) # s=c( (y1-mu1)(y2-mu2)....
    sigma <- colMeans(s_vech)
    e2 <- t(apply(s_vech, 1L, function(x) x - sigma))

    # e
    e <- cbind(e1, e2)

    # weight matrix
    m_w <- lavsamplestats@WLS.V[[g]]

    # combine matrices
    wi <- lavdata@case.idx[[g]]
    score_matrix[wi, ] <- t(t(delta[[g]]) %*% m_w %*% t(e))
  } # g

  # the weight of a group is n_g - 1 (see lav_samp_group_w_ratio())
  w_ratio <- lav_samp_group_w_ratio(lavsamplestats)
  for (g in seq_along(w_ratio)) {
    wi <- lavdata@case.idx[[g]]
    score_matrix[wi, ] <- w_ratio[g] * score_matrix[wi, ]
  }

  score_matrix
}


# wls/gls/uls (continuous data only)
lav_sc_ls <- function(ntab = 0L,
                      ntot = 0L,
                      npar = 0L,
                      lavdata = NULL,
                      lavsamplestats = NULL,
                      lavmodel = NULL,
                      lavoptions = NULL) {

  # container for scores
  score_matrix <- matrix(NA, ntot, npar)

  # estimator
  estimator <- lavoptions$estimator

  # Delta matrix
  delta <- lav_model_delta(lavmodel = lavmodel)

  # implied stats
  implied <- lav_model_implied(lavmodel)

  for (g in 1:lavsamplestats@ngroups) {
    nvar <- ncol(lavsamplestats@cov[[g]])
    nobs <- lavsamplestats@nobs[[g]]
    y <- lavdata@X[[g]]

    # center (not using model-implied!)
    yc <- t(t(y) - colMeans(y, na.rm = TRUE))

    # create Z where the rows_i contain the following elements:
    #  - Y_i (if meanstructure is TRUE)
    #  - vech(Yc_i' %*% Yc_i) where Yc_i are the residuals
    idx1 <- lav_mat_vech_col_idx(nvar)
    idx2 <- lav_mat_vech_row_idx(nvar)
    if (lavmodel@meanstructure) {
      z <- cbind(y, yc[, idx1, drop = FALSE] * yc[, idx2, drop = FALSE])
    } else {
      z <- (yc[, idx1, drop = FALSE] * yc[, idx2, drop = FALSE])
    }

    # model-based sample statistics
    if (lavmodel@meanstructure) {
      sigma <- c(as.numeric(implied$mean[[g]]),
                 lav_mat_vech(implied$cov[[g]]))
    } else {
      sigma <- lav_mat_vech(implied$cov[[g]])
    }

    # adjust sigma for N-1, so that colMeans(scores) == gradient
    # (not for the means)
    if (lavmodel@meanstructure) {
      z[, -seq_len(nvar)] <-
                z[, -seq_len(nvar), drop = FALSE] * nobs / (nobs - 1)
    } else {
      z <- z * nobs / (nobs - 1)
    }

    # compute Zc
    zc <- t(t(z) - sigma)

    # combine matrices
    wi <- lavdata@case.idx[[g]]
    if (estimator == "ULS") {
      # identity weight matrix
      score_matrix[wi, ] <- zc %*% delta[[g]]
    } else if (estimator == "GLS" &&
      is.null(lavsamplestats@WLS.V[[g]])) {
      # GLS: WLS.V is no longer pre-computed (0.7-1); stream
      # WLS.V %*% Delta without forming the matrix
      v11_scale <- 1.0
      if (isTRUE(lavmodel@estimator.args$gls.v11.mplus) &&
        lavmodel@meanstructure && lavdata@data.type == "full") {
        v11_scale <- lavsamplestats@nobs[[g]] /
          (lavsamplestats@nobs[[g]] - 1)
      }
      wd <- lav_samp_wls_v_nt_prod(
        m_icov = lavsamplestats@icov[[g]],
        x = delta[[g]],
        meanstructure = lavmodel@meanstructure,
        fixed_x = lavmodel@fixed.x,
        x_idx = lavsamplestats@x.idx[[g]],
        v11_scale = v11_scale
      )
      score_matrix[wi, ] <- zc %*% wd
    } else {
      m_w <- lavsamplestats@WLS.V[[g]]
      score_matrix[wi, ] <- zc %*% m_w %*% delta[[g]]
    }

    # the weight of a group is n_g - 1 (see lav_samp_group_w_ratio())
    w_ratio <- lav_samp_group_w_ratio(lavsamplestats)
    if (!is.null(w_ratio)) {
      score_matrix[wi, ] <- w_ratio[g] * score_matrix[wi, ]
    }
  } # g

  score_matrix
}

# estfun method for the sandwich package (thin forwarder; see lav_alias
# in 00alias.R)
estfun.lavaan <- lav_alias("lavScores")        # nolint
