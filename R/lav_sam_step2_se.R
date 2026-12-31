# compute two-step standard errors for SAM models
#
# several possibilities:
# 1) se = "twostep": classic (but global) two-step corrected SEs
#     - create 'global' model, only to get the 'joint' information matrix
#     - partition information matrix (step 1, step 2)
#     - apply two-step correction for second step
#     - 'insert' these corrected SEs (and vcov) in JOINT
# 2) se = "standard": using I.22.inv (but without correction term)
# 3) se = "naive": grab (naive) VCOV from FIT.PA
# 4) se = "local": grab (robust) VCOV from FIT.PA

# se = "bootstrap": bootstrap the whole two-step procedure, and compute
# the vcov of the (combined step 1 + step 2) coefficients
lav_sam_step2_se_bootstrap <- function(sam_object = NULL, bootstrap = list()) {
  default_args <- list(R = 1000L, type = "ordinary",
                       show_progress = FALSE,
                       check_post = TRUE, keep_idx = FALSE)
  bootstrap <- lav_args_canonical(bootstrap, names(default_args))
  this_args <- modifyList(default_args, bootstrap)
  coef_1 <- lav_bootstrap_internal(object = sam_object,
    r = this_args$R, show_progress = this_args$show_progress,
    type = this_args$type, fun = "coef",
    check_post = this_args$check_post, keep_idx = this_args$keep_idx)
  coef_orig <- coef_1
  error_idx <- attr(coef_1, "error.idx")
  nfailed <- length(error_idx) # zero if NULL
  if (nfailed > 0L) {
    lav_msg_warn(gettextf(
      "%s bootstrap runs failed or did not converge.", nfailed))
  }
  notok <- length(attr(coef_1, "nonadmissible")) # zero if NULL
  if (notok > 0L) {
    lav_msg_warn(gettextf(
      "%s bootstrap runs resulted in nonadmissible solutions.", notok))
  }
  if (length(error_idx) > 0L) {
    # new in 0.6-13: we must still remove them!
    coef_1 <- coef_1[-error_idx, , drop = FALSE]
    # this also drops the attributes
  }
  nboot <- nrow(coef_1)
  var_cov <- cov(coef_1) * (nboot - 1) / nboot

  list(VCOV = var_cov, boot.coef = coef_orig, R = this_args$R)
}

# WLS.V_g %*% Delta_g (the 'WD' building block of the robust SEM sandwich),
# handling the DWLS/ULS case where lavaan stores the diagonal weight matrix as
# a plain vector. Optionally restrict Delta to a subset of columns.
lav_sam_wls_delta <- function(wls_v_g, delta_g, cols = NULL) {
  if (!is.null(cols)) {
    delta_g <- delta_g[, cols, drop = FALSE]
  }
  if (is.matrix(wls_v_g)) {
    wls_v_g %*% delta_g
  } else {
    # DWLS/ULS: WLS.V holds the diagonal of the weight matrix
    wls_v_g * delta_g
  }
}

# the denominator of the step 2 vcov: n, or N - G if the (single-level) model
# is fitted with the wishart likelihood, or with a least-squares estimator (but
# n for categorical data if mimic = "Mplus"); see also lav_model_vcov_n()
lav_sam_step2_se_n <- function(fit = NULL, n = NULL) {
  if (fit@Data@nlevels > 1L || lav_samp_mplus_cat(fit@SampleStats)) {
    return(n)
  }
  estimator <- fit@Model@estimator
  if (estimator %in% c("GLS", "WLS", "DWLS", "ULS", "DLS") ||
      (estimator == "ML" &&
       isTRUE(fit@Options$likelihood %in% c("wishart", "default")))) {
    n <- fit@SampleStats@ntotal - fit@SampleStats@ngroups
  }
  n
}

# Case B local SEs: across-group (equality) constraints in the measurement
# model couple vech(VETA_g) across groups, so the NACOV of the stacked
# structural statistics (step1$Gamma.eta.full) has nonzero cross-group blocks
# that lavaan's multigroup robust.sem (a per-group NACOV list) cannot use.
# We therefore compute the robust sandwich ourselves, reusing the structural
# model's Delta, WLS.V (weight) and the augmented inverse information E.inv:
#
#   VCOV = (1/N^2) E.inv [ WD' (Dn Cov.full Dn) WD ] E.inv
#
# with WD = rbind_g( WLS.V_g %*% Delta_g ), Dn = diag(n_g) (repeated over the
# statistics of group g), Cov.full = the full covariance of the stacked
# structural statistics. When Cov.full is block-diagonal (Case A) this reduces
# exactly to lavaan's E.inv %*% (sum_g (n_g/N) WD_g' Gamma_g WD_g) %*% E.inv / N.
lav_sam_step2_se_local_caseB <- function(fit_pa, step1) {
  ngroups <- fit_pa@Data@ngroups
  # (wishart likelihood: n_g - 1 and N - G instead of n_g and N)
  nobs_g  <- lav_samp_group_nobs(fit_pa@SampleStats)
  ntotal  <- sum(nobs_g)

  # structural model Delta, WLS.V (weight) and augmented E.inv
  tmp <- lav_model_nvcov_robust_sem(
    lavmodel = fit_pa@Model, lavsamplestats = fit_pa@SampleStats,
    lavcache = fit_pa@cache, lavdata = fit_pa@Data,
    lavimplied = fit_pa@implied, lavh1 = fit_pa@h1,
    lavoptions = fit_pa@Options, use_ginv = FALSE,
    attr_delta = TRUE, attr_e_inv = TRUE, attr_wls_v = TRUE)
  e_inv <- attr(tmp, "E.inv")
  delta <- attr(tmp, "Delta")
  wls_v <- attr(tmp, "WLS.V")

  # WD = rbind_g( W_g Delta_g ); dn = n_g repeated over group g's statistics
  wd_list <- vector("list", ngroups)
  dn_list <- vector("list", ngroups)
  for (g in seq_len(ngroups)) {
    wd <- lav_sam_wls_delta(wls_v[[g]], delta[[g]])
    wd_list[[g]] <- wd
    dn_list[[g]] <- rep.int(nobs_g[g], nrow(wd))
  }
  wd_all <- do.call(rbind, wd_list)
  dn <- unlist(dn_list)

  cov_full <- step1$Gamma.eta.full
  if (nrow(cov_full) != length(dn)) {
    lav_msg_stop(gettext(
      "internal error: dimension mismatch while assembling the multigroup
       (Case B) local sandwich."))
  }

  # M = WD' (Dn Cov.full Dn) WD  ;  (Dn Cov.full Dn)[i,j] = n_i cov[i,j] n_j
  dcd <- cov_full * outer(dn, dn)
  m_cov <- crossprod(wd_all, dcd %*% wd_all)
  vcov_1 <- (1 / (ntotal * ntotal)) * (e_inv %*% m_cov %*% e_inv)
  vcov_1
}

# Casewise (huber.white) building blocks for the two-step sandwich
# (se = "twostep.huber.white"): the Yuan & Chan V22/V21/V11 pieces, but with
# casewise-SCORE crossproducts instead of Gamma-based expressions:
#
#   g2_i = casewise score of the JOINT model w.r.t. theta2, at (theta2.hat,
#          theta1.hat)
#   h_i  = casewise influence on theta1.hat: per measurement block b,
#          h_i^(b) = (N/n_b) I_b^{-1} g1_i^(b)   (unit block information I_b,
#          n_b = cases used by block b; zero rows for cases without data in b)
#
#   V22 = (1/N) sum g2_i g2_i',  V21 = (1/N) sum g2_i h_i',
#   V11 = (1/N) sum h_i h_i'
#
# Fed into the same A/B assembly as the twostep.robust branch, this yields the
# stacked M-estimation (Murphy-Topel) sandwich with first-order meat -- the
# two-step analogue of se = "robust.huber.white". Because the meat is built
# from casewise scores, it needs no Gamma: missing = "ml" (FIML scores per
# missing pattern) and multiple groups (zero scores outside a case's group)
# are covered by the same expressions.
#
# The scores are centered before the crossproducts: an exact no-op for
# sam.method = "global" (the joint theta2 score is solved: sum_i g2_i = 0, and
# sum_i g1_i = 0 per block), and the correct removal of the O(1) offset for
# the local methods (whose step-2 estimator does not solve the joint score
# exactly -- the same asymptotic-equivalence argument that underlies the
# twostep.robust linearization).
lav_sam_step2_se_hw_v <- function(joint = NULL, step1 = NULL,
                                  step2_free_idx = NULL, ntot = NULL) {
  npar <- max(joint@ParTable$free)
  # for the local sam methods, the joint object is assembled without fitting
  # and carries Options$estimator == "none"; the casewise scores are those of
  # the (ML) joint likelihood in Model@estimator
  if (!joint@Options$estimator %in% c("ML", "WLS", "GLS", "ULS")) {
    joint@Options$estimator <- joint@Model@estimator
  }
  # ignore_constraints: the sam models may carry synthesized INEQUALITY
  # constraints (the measurement blocks are fitted with bounds =
  # "wide.zerovar", which lavaan represents as linear cin rows in con.jac);
  # these are inactive at an interior solution, but lav_sc()'s constraint
  # projection would still project the scores onto them, corrupting the
  # casewise influences. Equality constraints are excluded from this se
  # flavour upstream, so skipping the projection is exact here.
  sc <- lav_sc(joint, remove_empty_cases = FALSE,
               ignore_constraints = TRUE)
  sc[is.na(sc)] <- 0 # empty cases contribute a zero score
  if (ncol(sc) != npar) {
    lav_msg_stop(gettext(
      "internal error: the joint casewise scores do not match the free
       parameters (twostep.huber.white)."))
  }
  g2 <- sc[, step2_free_idx, drop = FALSE]

  # step-1 casewise influence, in the joint free-parameter numbering
  h_full <- matrix(0, nrow(sc), npar)
  pt_free <- step1$PT.free
  for (mm in seq_along(step1$MM.FIT)) {
    fb <- step1$MM.FIT[[mm]]
    scb <- lav_sc(fb, remove_empty_cases = FALSE,
                  ignore_constraints = TRUE) # see note above
    scb[is.na(scb)] <- 0 # cases with no data in this block: zero score
    if (nrow(scb) != nrow(sc)) {
      lav_msg_stop(gettext(
        "internal error: case alignment failure between a measurement block
         and the joint model (twostep.huber.white)."))
    }
    ib <- lavTech(fb, "information") # unit information (honors information=)
    nb <- fb@SampleStats@ntotal
    hb <- (ntot / nb) * scb %*% solve(ib)
    # map the block's free parameters into the joint free numbering (the same
    # mapping used for the Sigma.11 assembly in lav_sam_step1())
    mm_idx <- step1$block.mm.idx[[mm]]
    ptm_idx <- step1$block.ptm.idx[[mm]]
    par_idx <- pt_free[mm_idx[ptm_idx]]
    keep_idx <- fb@ParTable$free[ptm_idx]
    ok <- par_idx > 0L & keep_idx > 0L # drop := etc.
    h_full[, par_idx[ok]] <- hb[, keep_idx[ok], drop = FALSE]
  }

  # center (see note above) and build the V pieces
  g2c <- t(t(g2) - colMeans(g2))
  h1c <- t(t(h_full) - colMeans(h_full))
  # wishart likelihood, multiple groups: the scores (and the information)
  # contain the group weights (n_g - 1)/(N - G); see lav_samp_group_w_ratio()
  w_ratio <- lav_samp_group_w_ratio(joint@SampleStats)
  if (!is.null(w_ratio)) {
    for (g in seq_along(w_ratio)) {
      wi <- joint@Data@case.idx[[g]]
      g2c[wi, ] <- g2c[wi, ] / sqrt(w_ratio[g])
      h1c[wi, ] <- h1c[wi, ] / sqrt(w_ratio[g])
    }
  }
  list(
    g2c = g2c, # the centered casewise rows (information.meat.hc)
    h1c = h1c, # idem, cols = FULL joint numbering
    v22 = crossprod(g2c) / ntot,
    v21 = crossprod(g2c, h1c) / ntot, # cols = FULL joint numbering
    v11 = crossprod(h1c) / ntot # rows/cols = FULL joint numbering
  )
}

# grab the 'naive' vcov from FIT.PA (computing it if absent), removing
# any rows/cols in step2_rm_idx
lav_sam_step2_se_vcov_pa <- function(fit_pa, step2_rm_idx = integer(0L)) {
  if (is.null(fit_pa@vcov$vcov)) {
    fit_pa@Options$se <- "standard"
    vcov_pa <- lavTech(fit_pa, "vcov")
  } else {
    vcov_pa <- fit_pa@vcov$vcov
  }
  if (length(step2_rm_idx) > 0L) {
    vcov_pa <- vcov_pa[-step2_rm_idx, -step2_rm_idx, drop = FALSE]
  }
  vcov_pa
}

# local SAM + mean structure: some of the intercepts of the joint model are a
# function of the parameters of FIT.PA (see lav_sam_step2_int_adjust()): use the
# delta method, before the 'extra' parameters of FIT.PA are removed
lav_sam_step2_se_vcov_int <- function(vcov_pa, int_jac = NULL,
                                      step2_rm_idx = integer(0L)) {
  if (!is.null(int_jac) && nrow(int_jac) == nrow(vcov_pa)) {
    vcov_pa <- int_jac %*% vcov_pa %*% t(int_jac)
  }
  if (length(step2_rm_idx) > 0L) {
    vcov_pa <- vcov_pa[-step2_rm_idx, -step2_rm_idx, drop = FALSE]
  }
  vcov_pa
}

# the robust (sandwich) vcov of FIT.PA, using the NACOV (= Gamma.eta) it was
# fitted with -- FIT.PA itself was fitted with se = "standard" (so that the
# naive vcov is available for the alpha blending), so recompute here
lav_sam_step2_se_vcov_pa_robust <- function(fit_pa,
                                            step2_rm_idx = integer(0L)) {
  fit_pa@Options$se <- "robust.sem"
  fit_pa@vcov$vcov <- NULL # force recompute
  vcov_pa <- lavTech(fit_pa, "vcov")
  if (length(step2_rm_idx) > 0L) {
    vcov_pa <- vcov_pa[-step2_rm_idx, -step2_rm_idx, drop = FALSE]
  }
  vcov_pa
}

# Standard errors for latent (residual) variances that are 'fixed' (free == 0)
# in the JOINT model but are in fact data-derived. Under std.lv = TRUE, SAM
# step 1 fixes the *total* variance of each factor to 1; for an *endogenous*
# factor the residual variance is then a derived quantity
#   r_j = total_j - explained_j   with   VETA = (I - B)^-1 Psi (I - B)^-T
# (total_j fixed to 1). Although r_j is fixed-by-label in the joint model (and
# therefore excluded from the joint vcov, giving se = 0), it is a function of
# the free structural parameters and has genuine sampling variability. We
# recover its SE by the delta method, using a numerical jacobian of r_j
# through the model-implied VETA and the (se-method-specific) joint vcov.
# Exogenous factor variances have no incoming paths, so their jacobian is zero
# and they keep se = 0 automatically.
#
# Returns a numeric vector aligned with the rows of joint@ParTable (0 for every
# row that is not such a derived latent variance).
lav_sam_step2_se_lv_var <- function(joint = NULL) {
  lavmodel    <- joint@Model
  lavpartable <- joint@ParTable
  VCOV        <- joint@vcov$vcov
  se_out      <- numeric(length(lavpartable$lhs))

  if (is.null(VCOV) || lavmodel@representation != "LISREL" || anyNA(VCOV)) {
    return(se_out)
  }

  # 'psi' matrix index in GLIST per block, plus its latent-variable names
  nmat      <- lavmodel@nmat
  mm_idx    <- lav_model_group_mm_indices(nmat)
  psi_glist <- which(names(lavmodel@GLIST) == "psi")
  if (length(psi_glist) == 0L) {
    return(se_out)
  }
  lv_block <- lapply(seq_len(lavmodel@nblocks), function(g) {
    psi_mm <- intersect(mm_idx[[g]], psi_glist)
    lavmodel@dimNames[[psi_mm[1]]][[1]]
  })

  # target rows: latent (residual) variances, fixed (free == 0), and not
  # explicitly fixed by the user (user != 1)
  target <- which(
    lavpartable$op == "~~" &
      lavpartable$lhs == lavpartable$rhs &
      lavpartable$free == 0L &
      lavpartable$user != 1L
  )
  target <- target[vapply(target, function(i) {
    lavpartable$lhs[i] %in% lv_block[[lavpartable$block[i]]]
  }, logical(1L))]
  # only the data-derived ones, which belong to the structural part (step 2);
  # the residual variances of the first-order factors of a higher-order
  # factor (under std.lv = TRUE) belong to a measurement block (step 1), and
  # are genuinely fixed (to 1): their se should stay zero
  if (!is.null(lavpartable$step)) {
    target <- target[lavpartable$step[target] == 2L]
  }
  if (length(target) == 0L) {
    return(se_out)
  }

  # parameter vector in the space matching VCOV (unco if simple eq constraints)
  ceq_simple <- lavmodel@ceq.simple.only &&
    nrow(lavmodel@ceq.simple.K) == nrow(VCOV)
  vtype <- if (ceq_simple) "unco" else "free"
  x0 <- lav_model_get_parameters(lavmodel) # nx.free
  if (ceq_simple) {
    x0 <- drop(lavmodel@ceq.simple.K %*% x0) # nx.unco
  }
  npar <- length(x0)
  if (npar != ncol(VCOV)) { # spaces do not line up: stay safe
    return(se_out)
  }

  # explained_j: model-implied total variance of factor j in block g, with its
  # own residual psi[j, j] set to zero
  explained <- function(x, g, j) {
    gl <- lav_model_x2glist(lavmodel, x = x, type = vtype)
    psi_mm <- intersect(mm_idx[[g]], psi_glist)[1]
    gl[[psi_mm]][j, j] <- 0
    lav_model_veta(lavmodel = lavmodel, glist = gl)[[g]][j, j]
  }

  eps <- 1e-6
  for (row in target) {
    g <- lavpartable$block[row]
    j <- match(lavpartable$lhs[row], lv_block[[g]])
    if (is.na(j)) next
    v <- try(
      {
        e0 <- explained(x0, g, j)
        jac <- numeric(npar)
        for (k in seq_len(npar)) {
          xk <- x0
          xk[k] <- xk[k] + eps
          jac[k] <- -(explained(xk, g, j) - e0) / eps
        }
        as.numeric(crossprod(jac, VCOV %*% jac))
      },
      silent = TRUE
    )
    if (!inherits(v, "try-error") && is.finite(v) && v >= 0) {
      se_out[row] <- sqrt(v)
    }
  }

  se_out
}

# map the free parameters of the structural model (FIT.PA) to their position
# in step2.free.idx (= the parameter order of the joint model)
#
# returns NULL if there are no constraints in FIT.PA (the order is then
# irrelevant), or if no clean one-to-one mapping could be established;
# otherwise a list with
# - perm: for each (kept) free parameter of FIT.PA, in FIT.PA order, its
#         position in step2.free.idx
# - rm_idx: the free parameters (columns of con.jac) of FIT.PA that have no
#           counterpart in step2.free.idx
lav_sam_step2_se_perm <- function(fit_pa = NULL, step2 = NULL,
                                  pts_free = NULL, pt_free = NULL,
                                  step2_free_idx = NULL) {
  if (nrow(fit_pa@Model@con.jac) > 0L) {
    ncols <- ncol(fit_pa@Model@con.jac)
  } else if (fit_pa@Model@ceq.simple.only) {
    ncols <- fit_pa@Model@nx.unco
  } else {
    return(NULL)
  }
  pts_idx <- step2$pts.idx
  pt_idx <- step2$pt.idx
  if (is.null(pts_idx) || length(pts_idx) != length(pt_idx) ||
      is.null(pt_free)) {
    return(NULL)
  }
  col_pos <- rep(NA_integer_, ncols)
  fitpa_col <- pts_free[pts_idx]
  joint_pos <- match(pt_free[pt_idx], step2_free_idx)
  ok_idx <- which(fitpa_col > 0L & fitpa_col <= ncols & !is.na(pt_idx) &
    pt_free[pt_idx] > 0L & !is.na(joint_pos))
  col_pos[fitpa_col[ok_idx]] <- joint_pos[ok_idx]
  rm_idx <- which(is.na(col_pos))
  perm <- col_pos[!is.na(col_pos)]
  # a one-to-one mapping?
  if (length(perm) != length(step2_free_idx) ||
      !identical(sort(perm), seq_along(step2_free_idx))) {
    return(NULL)
  }
  list(perm = perm, rm_idx = rm_idx)
}

lav_sam_step2_se <- function(fit = NULL, joint = NULL,
                             step1 = NULL, step2 = NULL,
                             local_options = list()) {
  out <- list()
  sigma_11 <- step1$Sigma.11
  step1_free_idx <- step1$step1.free.idx
  step2_free_idx <- step2$step2.free.idx
  lavoptions <- fit@Options
  nlevels <- fit@pta$nlevels
  fit_pa <- step2$FIT.PA
  extra_id <- step2$extra.id

  # catch empty step2.free.idx
  if (length(step2_free_idx) == 0L) {
    # no (free) structural parameters at all! (eg a higher-order factor
    # with std.lv = TRUE); keep the se label, as it ends up in @Options$se
    out <- list(
      se = lavoptions$se,
      V1 = matrix(0, 0, 0), V2 = matrix(0, 0, 0),
      VCOV = matrix(0, 0, 0)
    )
    return(out)
  }

  if (!lavoptions$se %in%
    c("none", "standard", "naive", "twostep", "twostep.robust",
      "twostep.huber.white", "local", "local.nt")) {
    lav_msg_warn(gettextf(
      "unknown se= argument: %s. Switching to twostep.",
      lavoptions$se
    ))
  }

  if (lavoptions$se == "none") {
    return(out)
  }

  if (lav_verbose()) {
    cat("Computing ", lavoptions$se, " standard errors ... ", sep = "")
  }

  # conditional.x + local sam method: the joint-score (Yuan & Chan)
  # linearization of the twostep.robust branch below describes the
  # joint-model-given-theta1 estimator, which under conditional.x (with
  # non-centered exogenous covariates) is NOT asymptotically equivalent to
  # the local step-2 estimator: the structural fit is saturated in the
  # latent-on-x slopes and cannot pool information across statistics the way
  # the joint estimator does, so the joint-score vcov underestimates the
  # sampling variability (badly so for binary covariates). Compute the
  # twostep.robust SEs as the structural-space sandwich instead (FIT.PA with
  # NACOV = Gamma.eta), which linearizes the actual two-step estimator and
  # makes them identical to se = "local" in this setting. (For sam.method =
  # "global" step 2 IS the joint estimator, and the branch below applies.)
  tsrobust_condx_flag <- lavoptions$se == "twostep.robust" &&
    fit@Model@conditional.x &&
    isTRUE(step1$sam.method %in% c("local", "fsr", "cfsr")) &&
    !is.null(step1$Gamma.eta) && !is.null(step1$Gamma.eta[[1]])

  # PML + twostep.huber.white: the assembled joint carries
  # Options$estimator == "none" and no PML cache (bifreq/long/uniweights),
  # while both the joint information (the numerical hessian of the PML
  # gradient) and the casewise scores need them. Patch a local copy of the
  # joint (R copy semantics: the returned object is not affected).
  if (lavoptions$se == "twostep.huber.white" &&
      joint@Model@estimator == "PML") {
    joint@Options$estimator <- "PML"
    if (is.null(joint@Cache[[1]]$long)) {
      joint@Cache <- lav_step10_cache(
        slot_cache = NULL,
        lavdata = joint@Data,
        lavmodel = joint@Model,
        lavpartable = joint@ParTable,
        lavoptions = joint@Options,
        sampling_weights = if (length(joint@Data@sampling.weights) > 0L) {
          joint@Data@sampling.weights
        } else {
          NULL
        }
      )
    }
  }

  # parameters that are free in FIT.PA, but fixed in the JOINT model (eg
  # std.lv = TRUE: the residual variances of the endogenous latent variables
  # are freed in the structural model, because only their total variance is
  # equal to one): in the joint model, they are fixed to their estimated
  # value, but they are step 2 parameters, and they are a function of the
  # data; if we treat them as known constants, the two-step standard errors
  # of the other structural parameters are not correct (the classic ones
  # were too large, the robust ones too small). Therefore, we free them in a
  # local copy of the joint model (they are appended to the free parameters,
  # so the numbering of the other parameters does not change), we use the
  # extended set of step 2 parameters in all the computations below, and we
  # only keep the rows/cols of the original step 2 parameters at the end
  # (the freed parameters have no place in the vcov of the joint model).
  pt_free_joint <- step1$PT.free
  step1_free_idx_orig <- step1_free_idx
  twostep_nt_flag <- FALSE
  n_step2_orig <- length(step2_free_idx)
  if (lavoptions$se %in% c("standard", "twostep", "twostep.robust",
                           "twostep.huber.white") &&
      !tsrobust_condx_flag && !is.null(step2$pts.idx) &&
      length(step2$pts.idx) == length(step2$pt.idx) &&
      !is.null(pt_free_joint)) {
    freed_idx <- step2$pt.idx[fit_pa@ParTable$free[step2$pts.idx] > 0L &
      !fit_pa@ParTable$op[step2$pts.idx] %in% c(":=", "==", "<", ">", "=p=")]
    freed_idx <- freed_idx[!is.na(freed_idx)]
    # only the (residual) variances of the regular latent variables
    lv_names <- setdiff(unlist(fit@pta$vnames$lv.regular),
                        unlist(fit@pta$vnames$lv.composite))
    freed_idx <- unique(freed_idx[step2$PT$free[freed_idx] == 0L &
      step2$PT$op[freed_idx] == "~~" &
      step2$PT$lhs[freed_idx] == step2$PT$rhs[freed_idx] &
      step2$PT$lhs[freed_idx] %in% lv_names])
    if (length(freed_idx) > 0L) {
      pt_2 <- step2$PT
      pt_2$free[freed_idx] <- max(pt_2$free) + seq_along(freed_idx)
      if (!is.null(pt_2$lower)) {
        pt_2$lower[freed_idx] <- -Inf
      }
      if (!is.null(pt_2$upper)) {
        pt_2$upper[freed_idx] <- +Inf
      }
      joint_2 <- try(lav_sam_step3_joint(fit = fit, pt_1 = pt_2,
                                         sam_method = "local"), silent = TRUE)
      if (!inherits(joint_2, "try-error")) {
        joint_2@Options$optim.method <- joint@Options$optim.method
        joint_2@Model@estimator <- joint@Model@estimator
        joint_2@Options$estimator <- joint@Options$estimator
        if (length(joint@Cache) > 0L) {
          joint_2@Cache <- joint@Cache
        }
        joint <- joint_2
        # the (unconstrained) numbering of the free parameters in the new
        # joint model; with simple equality constraints, this numbering
        # follows the rows of the parameter table, and the numbers of the
        # original parameters shift
        # (lavaan() renumbers the free parameters)
        new_free <- joint@ParTable$free
        if (joint@Model@ceq.simple.only) {
          new_free[new_free > 0L] <- seq_len(sum(new_free > 0L))
        }
        old_rows <- which(pt_free_joint > 0L)
        old2new <- integer(max(pt_free_joint))
        old2new[pt_free_joint[old_rows]] <- new_free[old_rows]
        step1_free_idx <- old2new[step1_free_idx]
        step2_free_idx <- c(old2new[step2_free_idx], new_free[freed_idx])
        pt_free_joint <- new_free
        # the classic two-step correction (se = "twostep") assumes that the
        # step 2 score and the step 1 estimates are uncorrelated; this no
        # longer holds here: the step 1 estimates are scaled by the (total)
        # variance of the latent variables, which is a function of the
        # step 2 parameters. Therefore, we use the general (stacked)
        # formula of the robust branch, but with the normal-theory Gamma
        # (evaluated at the model-implied moments): this is the
        # normal-theory two-step correction, including the cross-term
        # (missing = "ml": the normal-theory Gamma is the inverse of the
        # information matrix of the saturated (h1) model)
        twostep_nt_flag <- lavoptions$se == "twostep" &&
          !joint@Model@categorical && !joint@Model@conditional.x &&
          nlevels == 1L && joint@Model@estimator == "ML"
      }
    }
  }

  # local SAM + mean structure: the intercepts of the indicators (given that
  # the observed predictors are zero) are a function of the structural
  # parameters: here, we treat them as step 2 parameters (otherwise, the
  # standard errors depend on the location of the observed predictors)
  n_int <- 0L
  if (lavoptions$se %in% c("standard", "twostep", "twostep.robust",
                           "twostep.huber.white") &&
      !tsrobust_condx_flag && length(step2$int.free.idx) > 0L) {
    pos <- match(step2$int.free.idx, step1$step1.free.idx)
    int_free_idx <- step1_free_idx[pos]
    # the thresholds of the ordered outcomes are not always estimated in step 1
    if (anyNA(pos) && !is.null(pt_free_joint)) {
      int_free_idx[is.na(pos)] <-
        pt_free_joint[match(step2$int.free.idx[is.na(pos)], step1$PT.free)]
      pos <- pos[!is.na(pos)]
    }
    if (!anyNA(int_free_idx)) {
      n_int <- length(int_free_idx)
      step2_free_idx <- c(step2_free_idx, int_free_idx)
      if (length(pos) > 0L) {
        step1_free_idx <- step1_free_idx[-pos]
        step1_free_idx_orig <- step1_free_idx_orig[-pos]
        sigma_11 <- sigma_11[-pos, -pos, drop = FALSE]
      }
    }
  }

  if (lavoptions$se %in% c("standard", "twostep", "twostep.robust",
                           "twostep.huber.white")) {
    info <- lavInspect(joint, "information")
    i_12 <- info[step1_free_idx, step2_free_idx, drop = FALSE]
    i_22 <- info[step2_free_idx, step2_free_idx, drop = FALSE]
    i_21 <- info[step2_free_idx, step1_free_idx, drop = FALSE]
  }

  # V2
  if (nlevels > 1L) {
    # FIXME: not ok for multigroup multilevel
    n <- fit@Data@Lp[[1]]$nclusters[[2]] # first group only
  } else {
    n <- nobs(fit)
  }
  # the denominator of the vcov: n, but N - G for the wishart likelihood and
  # the least-squares estimators (as for the step 1 vcov, and the vcov of FIT.PA)
  n_vcov <- lav_sam_step2_se_n(fit = fit, n = n)

  # total number of free parameters STRUC
  if (fit_pa@Model@ceq.simple.only) {
    npar <- fit_pa@Model@nx.unco
    pts_free <- fit_pa@ParTable$free
    pts_free[pts_free > 0] <- seq_len(npar)
  } else {
    npar <- fit_pa@Model@nx.free
    pts_free <- fit_pa@ParTable$free
  }

  # do we have 'extra' free parameters in FIT.PA that are not free in JOINT?
  step2_rm_idx <- integer(0L)
  if (length(extra_id) > 0L) {
    id_idx <- which(fit_pa@ParTable$id %in% extra_id &
      fit_pa@ParTable$free > 0L)
    step2_rm_idx <- pts_free[id_idx]
  }

  # invert augmented information, for I.22 block only
  # new in 0.6-16 (otherwise, eq constraints in struc part are ignored)
  if (lavoptions$se %in% c("standard", "twostep", "twostep.robust",
                           "twostep.huber.white")) {
    # 'extra' FIT.PA parameters that are not free in the JOINT model must be
    # removed from the constraints of FIT.PA; note that this adjustment is
    # only relevant for the augmented-inverse path below; it must NOT be
    # added to step2_rm_idx itself, because the naive/local path reads the
    # FIT.PA vcov directly
    aug_rm_idx <- step2_rm_idx
    # the rows/cols of I.22 follow the parameter order of the JOINT model,
    # but the constraints (con.jac, ceq.simple.K) of FIT.PA follow the
    # parameter order of the structural model; they differ if (for example)
    # the user-specified latent covariances precede the latent variances in
    # the joint model, and the constraints were then imposed on the wrong
    # parameters. Map each free parameter of FIT.PA to its position in
    # step2_free_idx: I.22 is permuted to the FIT.PA order before the
    # (augmented) inversion, and the result is permuted back. FIT.PA
    # parameters without a counterpart in step2_free_idx are removed (this
    # includes the 'extra' parameters, and any other column of con.jac that
    # is not a step 2 parameter of the joint model).
    # the intercepts of the indicators (if any) are not part of FIT.PA:
    # partial them out first, and add them again below
    s2_idx <- seq_len(length(step2_free_idx) - n_int)
    if (n_int > 0L) {
      i_nn <- i_22[-s2_idx, -s2_idx, drop = FALSE]
      if (is.null(step2$int.con)) {
        i_nn_inv <- solve(i_nn)
      } else {
        # equality constraints (eg equal intercepts across groups)
        n_mat <- lav_mat_ortho_complement(t(step2$int.con))
        i_nn_inv <- n_mat %*% solve(t(n_mat) %*% i_nn %*% n_mat, t(n_mat))
      }
      a_n <- i_22[s2_idx, -s2_idx, drop = FALSE] %*% i_nn_inv
      i_22 <- i_22[s2_idx, s2_idx, drop = FALSE] -
        a_n %*% i_22[-s2_idx, s2_idx, drop = FALSE]
    }
    fitpa_perm <- lav_sam_step2_se_perm(
      fit_pa = fit_pa, step2 = step2, pts_free = pts_free,
      pt_free = pt_free_joint, step2_free_idx = step2_free_idx[s2_idx]
    )
    if (!is.null(fitpa_perm)) {
      aug_rm_idx <- fitpa_perm$rm_idx
      i_22_inv <- lav_model_info_augment_invert(
        lavmodel = fit_pa@Model,
        information = i_22[fitpa_perm$perm, fitpa_perm$perm, drop = FALSE],
        inverted = TRUE,
        use_ginv = FALSE,
        rm_idx = aug_rm_idx
      )
      if (!inherits(i_22_inv, "try-error")) {
        tmp_inv <- i_22_inv
        tmp_inv[fitpa_perm$perm, fitpa_perm$perm] <- i_22_inv
        dimnames(tmp_inv) <- dimnames(i_22)
        i_22_inv <- tmp_inv
      }
    } else {
      i_22_inv <-
        lav_model_info_augment_invert(
          lavmodel = fit_pa@Model,
          information = i_22,
          inverted = TRUE,
          use_ginv = FALSE, # if interaction, SEs end up smaller than naive...
          rm_idx = aug_rm_idx
        )
    }
    if (inherits(i_22_inv, "try-error")) {
      # hm, not good
      if (lavoptions$se != "naive") {
        lav_msg_warn(gettext(
          "problem inverting information matrix (I.22); -> switching
            to naive standard errors!"
        ))
        lavoptions$se <- "naive"
      }
    } else if (n_int > 0L) {
      tmp <- i_22_inv %*% a_n
      i_22_inv <- rbind(
        cbind(i_22_inv, -1 * tmp),
        cbind(-1 * t(tmp), i_nn_inv + crossprod(a_n, tmp))
      )
    }
  } # se needs I.22.inv

  # note: computing I.22.inv as a Schur complement of JOINT@vcov$vcov
  # would allow a 'robust' vcov for the joint model, but does not work if
  # we have equality constraints in the MM (the (1,1) block is singular)

  # se = "standard"
  if (lavoptions$se == "standard") {
    vcov_1 <- 1 / n_vcov * i_22_inv
    if (length(step2_free_idx) > n_step2_orig) {
      orig_idx <- seq_len(n_step2_orig)
      vcov_1 <- vcov_1[orig_idx, orig_idx, drop = FALSE]
    }
    out$VCOV <- vcov_1

  # se = "naive" or "local": grab VCOV directly from FIT.PA
  # (also twostep.robust under conditional.x -- see tsrobust_condx_flag above)
  } else if (lavoptions$se %in% c("naive", "local", "local.nt") ||
             tsrobust_condx_flag) {
    if (isTRUE(step1$caseB) && lavoptions$se != "naive") {
      # across-group constraints in the measurement model: build the
      # cross-group sandwich (the per-group FIT.PA vcov is incomplete)
      vcov_1 <- lav_sam_step2_se_local_caseB(fit_pa = fit_pa, step1 = step1)
    } else if (tsrobust_condx_flag) {
      vcov_1 <- lav_sam_step2_se_vcov_pa_robust(fit_pa)
    } else {
      vcov_1 <- lav_sam_step2_se_vcov_pa(fit_pa)
    }
    # information.meat.hc (new in 0.7-3): small-sample correction of the
    # local sandwich (see lav_vcov_hc.R); HC2/HC3 leverage-adjust the
    # casewise part of Gamma.eta in influence space, HC1 is the global
    # n/(n - p) factor with p the number of free structural parameters
    hc <- lavoptions$information.meat.hc
    if (is.null(hc)) {
      hc <- "HC0"
    }
    if (lavoptions$se %in% c("local", "local.nt") && hc != "HC0") {
      # gate: when a lambda truncation engaged in any measurement block
      # (lambda_star < 1, first or second order), the local sandwich is
      # already conservative -- it conditions on the data-dependent
      # lambda_star, which is correlated with the sampling noise in the
      # weak directions -- and the small-sample correction would only
      # stack on top of that (Type I .035 -> .022 with HC2 at N = 200 in
      # the reliability-.40 benchmark). The requested correction is then
      # NOT applied (HC0), and summary() says so (hc_gated below)
      lam <- unlist(step1$lambda)
      trunc_engaged <- !is.null(lam) && is.numeric(lam) &&
        any(is.finite(lam) & lam < 1)
      if (trunc_engaged) {
        out$hc_gated <- TRUE
      } else if (lav_hc_leverage_flag(hc)) {
        if (lavoptions$se == "local.nt") {
          lav_msg_stop(gettextf(
            "information_meat_hc = %s is not available for se = \"local.nt\"
             (normal-theory Gamma); use se = \"local\".",
            dQuote(hc, q = FALSE)))
        }
        if (isTRUE(step1$caseB)) {
          lav_msg_stop(gettextf(
            "information_meat_hc = %s is not available for the local
             standard errors with across-group equality constraints in the
             measurement model (or two-level data).",
            dQuote(hc, q = FALSE)))
        }
        vcov_1 <- lav_sam_hc_local(
          fit_pa = fit_pa, step1 = step1, fit = fit, hc = hc
        )
      } else {
        vcov_1 <- vcov_1 * lav_hc1_factor(
          n = n, npar = lav_hc_npar_struc(fit_pa@ParTable))
      }
    }
    vcov_1 <- lav_sam_step2_se_vcov_int(vcov_1, int_jac = step2$int.jac,
                                        step2_rm_idx = step2_rm_idx)
    # order rows/cols of VCOV, so that they correspond with the (step 2)
    # parameters of the JOINT model, but remove := parameters first
    pt_idx <- step2$pt.idx
    nonpar_id <- fit@ParTable$id[fit@ParTable$op %in%
                                   c(":=", "==", "<", ">", "=p=")]
    rm_idx <- which(step2$pt.idx %in% nonpar_id)
    if (length(rm_idx) > 0L) {
      pt_idx <- step2$pt.idx[-rm_idx]
    }
    idx <- sort.int(pt_idx, index.return = TRUE)$ix
    vcov_1 <- vcov_1[idx, idx, drop = FALSE]

    # drop parameters that are free in FIT.PA, but fixed in the JOINT
    # model (eg std.lv = TRUE: the lv (residual) variances are freed in
    # the structural model, but fixed (to 1) in the joint model); there is
    # no room for their sampling variability in the joint vcov, and
    # step2.free.idx does not include them
    pt_2 <- step2$PT
    keep_idx <- which(pt_2$free[sort.int(pt_idx)] > 0L)
    if (length(keep_idx) < length(pt_idx)) {
      vcov_1 <- vcov_1[keep_idx, keep_idx, drop = FALSE]
    }

    out$VCOV <- vcov_1

  # se = "twostep", "twostep.robust" or "twostep.huber.white"
  } else if (lavoptions$se %in% c("twostep", "twostep.robust",
                                  "twostep.huber.white")) {

    robust <- (lavoptions$se == "twostep.robust")
    gamma_nt <- NULL
    if (twostep_nt_flag) {
      gamma_nt <- try(if (joint@SampleStats@missing.flag) {
        tmp <- lav_model_info(
          lavmodel = joint@Model, lavsamplestats = joint@SampleStats,
          lavdata = joint@Data, lavimplied = joint@implied,
          lavh1 = joint@h1, lavoptions = joint@Options,
          extra = TRUE, augmented = FALSE, inverted = FALSE,
          use_ginv = FALSE)
        lapply(attr(tmp, "WLS.V"), function(w) {
          if (!is.matrix(w)) {
            w <- diag(w, nrow = length(w))
          }
          solve(w)
        })
      } else lapply(seq_len(joint@Data@ngroups), function(g) {
        lav_samp_gamma_nt(
          m_cov = joint@implied$cov[[g]], m_mean = joint@implied$mean[[g]],
          x_idx = joint@SampleStats@x.idx[[g]],
          fixed_x = joint@Model@fixed.x, conditional_x = FALSE,
          meanstructure = joint@Model@meanstructure, slopestructure = FALSE
        )
      }), silent = TRUE)
      p <- try(lav_sam_step1_local_jac(step1 = step1, fit = fit,
                                       p_only = TRUE), silent = TRUE)
      if (!inherits(gamma_nt, "try-error") && !inherits(p, "try-error") &&
          !anyNA(match(step1_free_idx_orig, attr(p, "free.idx")))) {
        robust <- TRUE
        p_row_idx <- match(step1_free_idx_orig, attr(p, "free.idx"))
        joint@SampleStats@NACOV <- gamma_nt
      } else {
        twostep_nt_flag <- FALSE
      }
    }
    huber_white <- (lavoptions$se == "twostep.huber.white")
    hw_v <- NULL
    hc_adj <- NULL # information.meat.hc adjustment (twostep.huber.white)
    if (huber_white) {
      # casewise-score V pieces; on failure fall back to plain twostep
      step1_hw <- step1
      step1_hw$PT.free <- pt_free_joint
      hw_v <- tryCatch(
        lav_sam_step2_se_hw_v(
          joint = joint, step1 = step1_hw,
          step2_free_idx = step2_free_idx, ntot = n
        ),
        error = function(e) e
      )
      if (inherits(hw_v, "error")) {
        lav_msg_warn(gettextf(
          "huber.white standard errors (se = \"twostep.huber.white\") could
           not be computed (%s); twostep standard errors are reported
           instead.", conditionMessage(hw_v)))
        huber_white <- FALSE
        lavoptions$se <- "twostep"
      }
    }
    if (robust && fit@Model@conditional.x &&
        isTRUE(step1$sam.method %in% c("local", "fsr", "cfsr"))) {
      # only reached when Gamma.eta is unavailable (tsrobust_condx_flag was
      # FALSE): the joint-score correction below is not valid for the local
      # step-2 estimator under conditional.x -> plain twostep
      lav_msg_warn(gettext(
        "robust standard errors (se = \"twostep.robust\") need Gamma.eta
         under conditional_x = TRUE, which could not be computed; twostep
         standard errors are reported instead."))
      robust <- FALSE
      lavoptions$se <- "twostep"
    }
    if (robust && !twostep_nt_flag) {
      # get P (the influence of the step 1 / measurement parameters on the
      # sample statistics) and align its rows with step1.free.idx (the rows of
      # P are in ascending free-parameter order). Single group: one matrix;
      # multigroup: the columns are the stacked statistics of all groups, with
      # attr 'stat.offset' giving the per-group column boundaries.
      p <- lav_sam_step1_local_jac(step1 = step1, fit = fit, p_only = TRUE)
      p_row_idx <- match(step1_free_idx_orig, attr(p, "free.idx"))
      if (anyNA(p_row_idx)) {
        # P cannot be aligned with the step 1 free parameters: the robust
        # correction is not available -> fall back to (non-robust) twostep
        # SEs. (Should not happen: within-block and across-group equality
        # constraints are handled; this is a defensive guard.)
        lav_msg_warn(gettext(
          "robust standard errors (se = \"twostep.robust\") are not available
           for this model; twostep standard errors are reported instead."))
        robust <- FALSE
        lavoptions$se <- "twostep"
      }
    }
    if (huber_white) {
      # stacked M-estimation sandwich with casewise-score meat: same A/B
      # assembly as the twostep.robust branch below, with the V pieces
      # replaced by their casewise counterparts (see lav_sam_step2_se_hw_v)
      m_b <- -1 * info[step2_free_idx, step1_free_idx, drop = FALSE]
      v22 <- hw_v$v22
      v21 <- hw_v$v21[, step1_free_idx, drop = FALSE]
      v11 <- hw_v$v11[step1_free_idx, step1_free_idx, drop = FALSE]
      v12 <- t(v21)

      a_inv <- -1 * i_22_inv
      v2 <- 1 / n_vcov * (a_inv %*% v22 %*% a_inv)
      v1 <- 1 / n_vcov * (a_inv %*%
        (m_b %*% v12 + v21 %*% t(m_b) + m_b %*% v11 %*% t(m_b)) %*% a_inv)
      # information.meat.hc (new in 0.7-3): the casewise influence rows of
      # the stacked sandwich are IF_i = a_inv (g2_i + M_b h_i), and
      # V2 + V1 = crossprod(IF) / n^2 (or / (n * (N - G)) for the wishart
      # likelihood); HC2/HC3 leverage-adjust the columns
      # of the structural regression coefficients (see lav_vcov_hc.R)
      hc <- lavoptions$information.meat.hc
      if (is.null(hc)) {
        hc <- "HC0"
      }
      if (lav_hc_leverage_flag(hc)) {
        u <- hw_v$g2c +
          hw_v$h1c[, step1_free_idx, drop = FALSE] %*% t(m_b)
        if_rows <- u %*% a_inv
        npar_joint <- max(joint@ParTable$free)
        free_map <- match(seq_len(npar_joint), step2_free_idx)
        w <- lav_hc_weights_all(
          hc = hc, lavmodel = joint@Model, lavdata = joint@Data,
          lavsamplestats = joint@SampleStats, lavimplied = joint@implied,
          lavpartable = joint@ParTable, npar = ncol(if_rows),
          free_map = free_map, ntot = nrow(if_rows)
        )
        hc_adj <- lav_hc_crossprod_diff(if_rows, w) / (n * n_vcov)
        if (length(step2_free_idx) > n_step2_orig) {
          hc_adj <- hc_adj[seq_len(n_step2_orig), seq_len(n_step2_orig),
                           drop = FALSE]
        }
      } else if (hc == "HC1") {
        hc_adj <- (lav_hc1_factor(
          n = n, npar = lav_hc_npar_struc(fit_pa@ParTable)) - 1) * (v2 + v1)
      }
    } else if (!robust) {
      v2 <- 1 / n_vcov * i_22_inv # not the same as FIT.PA@vcov$vcov!!
      v1 <- i_22_inv %*% i_21 %*% sigma_11 %*% i_12 %*% i_22_inv
    } else {
      # following Yuan & Chan 2002, eqs 4, 10, 11, 12, 13 and 14
      # but for V11, V12, V21, V22: we use index '1' for step1, and '2'
      # for step 2!!
      m_b <- -1 * info[step2_free_idx, step1_free_idx, drop = FALSE]
      stat_offset <- attr(p, "stat.offset") # NULL if single group
      p <- p[p_row_idx, , drop = FALSE]

      # get V22 (= the robust covariance of the step 2 estimating function,
      # already aggregated over groups by lav_model_nvcov_robust_sem())
      if (is.null(joint@SampleStats@NACOV[[1]])) {
        # not stored (eg re-entry with a sam object fitted with another
        # se=): recompute; the unbiased Gamma is not available for fixed.x
        # (or clustered data): fall back to the biased Gamma, as elsewhere
        gamma_joint <- tryCatch(lavTech(joint, "gamma"),
                                error = function(e) NULL)
        if (is.null(gamma_joint) && isTRUE(joint@Options$gamma.unbiased)) {
          joint@Options$gamma.unbiased <- FALSE
          gamma_joint <- lavTech(joint, "gamma")
          joint@Options$gamma.unbiased <- TRUE
        }
        if (is.null(gamma_joint)) {
          gamma_joint <- lavTech(joint, "gamma") # re-raise the error
        }
        joint@SampleStats@NACOV <- gamma_joint
      }
      # Delta, WLS.V and the meat of the joint model; we do not need the
      # inverse of the joint information here (and it may not exist: if
      # parameters were freed in the joint model (see above), the joint
      # model as a whole is no longer identified)
      tmp <- lav_model_info(
        lavmodel = joint@Model, lavsamplestats = joint@SampleStats,
        lavdata = joint@Data, lavimplied = joint@implied,
        lavh1 = joint@h1, lavoptions = joint@Options,
        extra = TRUE, augmented = FALSE, inverted = FALSE, use_ginv = FALSE)
      delta <- attr(tmp, "Delta")
      wls_v <- attr(tmp, "WLS.V")
      t_dvgvd <- lav_model_meat_robust_sem(
        lavmodel = joint@Model, lavsamplestats = joint@SampleStats,
        lavoptions = joint@Options, delta = delta, wls_v = wls_v)

      v22 <- t_dvgvd[step2_free_idx, step2_free_idx, drop = FALSE] # ok

      # V11 = Cov(sqrt(N) * step1 params) and V21 = Cov(sqrt(N) * step2 score,
      # sqrt(N) * step1 params). Because the groups are independent samples,
      # Gamma is block-diagonal across groups, so both aggregate as a sum over
      # groups. The group weights differ per block, however, because the step 2
      # estimating function G is the sample-size weighted average of the
      # per-group scores (G = sum_g f_g G_g), while the step 1 estimates gamma_g
      # are per-group. With Gamma_g = Cov(sqrt(n_g) s_g) and f_g = n_g/N:
      #   V22 = Cov(sqrt(N) G)         -> sum_g f_g   WD_g' Gamma_g WD_g  (= t_dvgvd)
      #   V21 = Cov(sqrt(N) G, gamma)  -> sum_g  1    WD_g' Gamma_g P_g'
      #   V11 = Cov(sqrt(N) gamma)     -> sum_g 1/f_g P_g  Gamma_g P_g'
      # (each replacement of a 'score' index by a 'parameter' index trades one
      # factor f_g for 1/f_g). This makes the three terms of V1 below scale
      # consistently, so for independent groups (Case A) the per-group result
      # equals a separate single-group fit. It also covers across-group
      # measurement constraints (Case B): the cross-group coupling is encoded
      # in the per-group columns of P. For a single group f_g = 1 and the loop
      # reduces to the original (unweighted) single-group expressions.
      if (twostep_nt_flag) {
        gamma <- gamma_nt
      } else {
        gamma <- lavTech(joint, "gamma")
      }
      ngroups <- joint@Data@ngroups
      group_w <- lav_samp_group_w(joint@SampleStats)
      v11 <- matrix(0, nrow(p), nrow(p))
      v21 <- matrix(0, length(step2_free_idx), nrow(p))
      for (g in seq_len(ngroups)) {
        fg <- group_w[g]
        gamma_g <- gamma[[g]]
        if (is.null(stat_offset)) {
          p_g <- p
        } else {
          p_g <- p[, (stat_offset[g] + 1L):stat_offset[g + 1L], drop = FALSE]
        }
        wd_g <- lav_sam_wls_delta(wls_v[[g]], delta[[g]], step2_free_idx)
        v11 <- v11 + (1 / fg) * (p_g %*% gamma_g %*% t(p_g))
        v21 <- v21 + crossprod(wd_g, gamma_g %*% t(p_g))
      }
      v12 <- t(v21)

      a_inv <- -1 * i_22_inv
      v2 <- 1 / n_vcov * (a_inv %*% v22 %*% a_inv)
      v1 <- 1 / n_vcov * (a_inv %*%
        (m_b %*% v12 + v21 %*% t(m_b) + m_b %*% v11 %*% t(m_b)) %*% a_inv)
    }

    # only keep the original step 2 parameters (see above)
    if (length(step2_free_idx) > n_step2_orig) {
      orig_idx <- seq_len(n_step2_orig)
      v2 <- v2[orig_idx, orig_idx, drop = FALSE]
      v1 <- v1[orig_idx, orig_idx, drop = FALSE]
      if (!is.null(hc_adj) && nrow(hc_adj) > n_step2_orig) {
        hc_adj <- hc_adj[orig_idx, orig_idx, drop = FALSE]
      }
    }

    # V for second step
    if (!is.null(local_options$alpha_correction) &&
      local_options$alpha_correction > 0) {
      alpha_n1 <- lav_sam_alpha_n1(local_options$alpha_correction, n)
      vcov_naive <- lav_sam_step2_se_vcov_int(
        lav_sam_step2_se_vcov_pa(fit_pa), int_jac = step2$int.jac,
        step2_rm_idx = step2_rm_idx
      )
      vcov_corrected <- v2 + v1
      if (!is.null(hc_adj)) {
        vcov_corrected <- vcov_corrected + hc_adj
      }
      vcov_1 <- alpha_n1 * vcov_naive + (1 - alpha_n1) * vcov_corrected
    } else {
      # no alpha correction
      vcov_1 <- v2 + v1
      if (!is.null(hc_adj)) {
        vcov_1 <- vcov_1 + hc_adj
      }
    }

    # store in out
    out$V2 <- v2
    out$V1 <- v1
    out$VCOV <- vcov_1
  } # twostep

  # store se
  out$se <- lavoptions$se # in case it changed

  if (lav_verbose()) {
    cat("done.\n")
  }

  out
}
