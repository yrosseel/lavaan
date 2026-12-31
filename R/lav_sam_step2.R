# SAM step 2: estimate structural part

# the options for the structural part only (the struc_args list of sam())
# are merged into the processed options of the structural fit, bypassing
# lav_options_set(): aliases and spellings ("rls", "ml", "Observed",
# information_bread) would reach the structural fit unprocessed. Make them
# canonical the way lavaan() does: run the default options with struc_args
# applied through lav_options_set(), and take back the values of the options
# the user supplied -- only those: the settings the structural fit derives
# from the common options are made in lav_sam_step2(), not here. Names that
# are not lavaan options are left untouched (as before).
lav_sam_struc_args_canonical <- function(struc_args = list()) {
  if (!is.list(struc_args) || length(struc_args) == 0L) {
    return(struc_args)
  }
  opt_default <- lav_options_default()
  # option names: the snake_case spelling (or any case) of the option names
  struc_args <- lav_args_canonical(struc_args, names(opt_default))
  known <- intersect(names(struc_args), names(opt_default))
  if (length(known) == 0L) {
    return(struc_args)
  }
  opt <- modifyList(opt_default, struc_args[known])
  # the hidden flags lav_options_set() needs; the structural part is
  # fitted on the (continuous) latent moments
  opt$.categorical <- FALSE
  opt$.clustered <- FALSE
  opt$.multilevel <- FALSE
  opt <- lav_options_set(opt)
  struc_args[known] <- opt[known]
  struc_args
}

# global SAM: the rows of the (free) intercepts and thresholds of the indicators
# that must be estimated again in step 2: only needed if a latent variable is
# regressed on an observed variable
lav_sam_step2_int_idx <- function(pt_1 = NULL, reg_idx = integer(0L),
                                  lv_names = character(0L)) {
  reg <- reg_idx[pt_1$op[reg_idx] == "~"]
  if (!any(pt_1$lhs[reg] %in% lv_names & !pt_1$rhs[reg] %in% lv_names)) {
    return(integer(0L))
  }
  ind_names <- unique(pt_1$rhs[pt_1$op == "=~"])
  int_idx <- which(pt_1$op %in% c("~1", "|") & pt_1$free > 0L &
    pt_1$lhs %in% ind_names & !pt_1$lhs %in% lv_names)
  setdiff(int_idx, reg_idx)
}

# the rows of the (free) thresholds and scaling factors of the ordered outcomes
# that must be estimated in step 2; if the sample thresholds can be used (they
# are not equal across groups, and they are conditional on the covariates, or
# there are no covariates), they are not included
lav_sam_step2_outcome_idx <- function(fit = NULL, pt_1 = NULL) {
  # theta parameterization: the thresholds are in the metric where the residual
  # variance (not the total variance) is one: the sample thresholds can never
  # be used
  theta_flag <- fit@Model@parameterization == "theta"
  y_names <- lav_sam_outcome_names(fit, linked = !theta_flag &&
    (fit@Model@conditional.x || length(unlist(fit@pta$vnames$ov.x)) == 0L))
  idx <- which(pt_1$op %in% c("|", "~*~") & pt_1$free > 0L &
               pt_1$lhs %in% y_names)
  if (length(idx) == 0L || fit@Data@ngroups == 1L || theta_flag) {
    return(idx)
  }
  # not identified: groups with free latent intercepts, but without any
  # (equality) constraints on the thresholds: use the sample thresholds
  th_idx <- which(pt_1$op == "|" & pt_1$free > 0L)
  con <- lav_sam_step2_int_con(pt_1 = pt_1, par_idx = th_idx)
  if (is.null(con)) {
    return(idx)
  }
  linked_group <- pt_1$group[th_idx[colSums(con != 0) > 0]]
  lv_names <- unlist(fit@pta$vnames$lv.regular)
  free_group <- pt_1$group[pt_1$op == "~1" & pt_1$free > 0L &
                           pt_1$lhs %in% lv_names]
  idx[!pt_1$group[idx] %in% setdiff(free_group, linked_group)]
}

# local SAM (single level): the intercepts (and the thresholds) of the joint model
# must agree with the structural model: the intercepts of the endogenous latent
# variables are free in FIT.PA, but (often) fixed to zero in the joint model,
# for identification; their effect is absorbed by the other (free) intercepts:
# those of the indicators, of the observed outcomes, and -- if the intercepts of
# the indicators are equal across groups -- by the latent intercepts of the
# other groups; the means of the observed variables do not change
#
# returns the adjusted parameter table, the rows of the intercepts of the
# indicators that are estimated in step 2 (none if we can not find a solution),
# the equality constraints for these intercepts (if any), and the jacobian of
# the structural parameters of the joint model with respect to the free
# parameters of FIT.PA (NULL if they are identical)
lav_sam_step2_int_adjust <- function(fit = NULL, fit_pa = NULL, pt_1 = NULL,
                                     reg_idx = integer(0L),
                                     lv_names = character(0L),
                                     pts_idx = integer(0L),
                                     pt_idx = integer(0L)) {
  out <- list(PT = pt_1, int.idx = integer(0L), int.con = NULL, jac = NULL)
  if (!fit@Model@meanstructure || fit@pta$nlevels > 1L ||
      length(unlist(fit@pta$vnames$lv.composite)) > 0L ||
      length(unlist(fit@pta$vnames$lv.interaction)) > 0L) {
    return(out)
  }
  int_idx <- lav_sam_step2_int_idx(pt_1 = pt_1, reg_idx = reg_idx,
                                   lv_names = lv_names)
  pt_pa <- fit_pa@ParTable
  # the latent intercepts, as estimated in FIT.PA, and their rows in PT
  # (and those of the ordered outcomes, which are absorbed by the thresholds;
  #  conditional on the covariates, or without covariates: the thresholds are
  #  already those given that the covariates are zero)
  y_names <- character(0L)
  if (!fit@Model@conditional.x &&
      length(unlist(fit@pta$vnames$ov.x)) > 0L) {
    y_names <- lav_sam_outcome_names(fit)
  }
  pa_idx <- which(pt_pa$op == "~1" & pt_pa$lhs %in% c(lv_names, y_names))
  pa_row <- vapply(pa_idx, function(i) {
    match(TRUE, pt_1$op == "~1" & pt_1$lhs == pt_pa$lhs[i] &
      pt_1$group == pt_pa$group[i])
  }, integer(1L))
  pa_idx <- pa_idx[!is.na(pa_row)]
  pa_row <- pa_row[!is.na(pa_row)]
  # the thresholds of the ordered outcomes: if they absorb an intercept, they
  # are also a function of the structural parameters
  if (length(y_names) > 0L) {
    y_idx <- lav_sam_step2_outcome_idx(fit = fit, pt_1 = pt_1)
    y_idx <- y_idx[pt_1$op[y_idx] == "|"]
    int_idx <- c(int_idx, setdiff(y_idx, c(int_idx, reg_idx)))
  }
  # which latent intercepts are free in FIT.PA, but fixed in the joint model?
  extra <- pt_1$free[pa_row] == 0L & pt_pa$free[pa_idx] > 0L
  # only needed if a latent variable is regressed on an observed variable
  # (or if there are ordered outcomes)
  reg <- reg_idx[pt_1$op[reg_idx] == "~"]
  if (!(any(pt_1$lhs[reg] %in% lv_names & !pt_1$rhs[reg] %in% lv_names) ||
        any(extra & pt_1$lhs[pa_row] %in% y_names)) ||
      (length(int_idx) == 0L && !any(extra))) {
    return(out)
  }

  # the free intercepts that may change: indicators, latent variables, and
  # observed outcomes
  eqs_y <- unique(pt_1$lhs[pt_1$op == "~"])
  par_idx <- which(pt_1$op %in% c("~1", "|") & pt_1$free > 0L &
    pt_1$exo == 0L & (pt_1$lhs %in% c(lv_names, eqs_y) | seq_along(pt_1$op) %in% int_idx))
  if (length(par_idx) == 0L) {
    return(out)
  }

  # equality constraints: only simple ones
  con <- lav_sam_step2_int_con(pt_1 = pt_1, par_idx = par_idx)
  if (is.null(con)) {
    lav_sam_step2_int_warn()
    return(out)
  }
  # the intercepts of the indicators should not depend on the other ones
  int_pos <- match(int_idx, par_idx)
  mixed <- rowSums(con[, int_pos, drop = FALSE] != 0) %in% 1L
  if (any(mixed)) {
    lav_sam_step2_int_warn()
    return(out)
  }

  # the new values of the intercepts, given the estimates of FIT.PA
  solve_int <- function(est_pa) {
    est <- pt_1$est
    est[pt_idx] <- est_pa[pts_idx]
    lav_sam_step2_int_solve(
      pt_1 = pt_1, est = est, lv_idx = pa_row, lv_est = est_pa[pa_idx],
      par_idx = par_idx, con = con
    )
  }
  int_new <- solve_int(pt_pa$est)
  if (is.null(int_new)) {
    lav_sam_step2_int_warn()
    return(out)
  }
  out$PT$est[par_idx] <- int_new
  out$int.idx <- int_idx
  int_con <- con[rowSums(con[, int_pos, drop = FALSE] != 0) > 0L, int_pos,
                 drop = FALSE]
  if (nrow(int_con) > 0L) {
    out$int.con <- int_con
  }

  # nothing changed in the structural part?
  if (!any(extra)) {
    return(out)
  }
  # jacobian (numerical): rows and columns are the free parameters of FIT.PA
  free_pa <- pt_pa$free
  if (fit_pa@Model@ceq.simple.only) {
    free_pa[free_pa > 0L] <- seq_len(sum(free_pa > 0L))
  }
  jac <- diag(max(free_pa))
  row_idx <- which(pt_pa$op[pts_idx] == "~1" & free_pa[pts_idx] > 0L &
    pt_idx %in% par_idx)
  if (length(row_idx) == 0L) {
    return(out)
  }
  row_free <- free_pa[pts_idx[row_idx]]
  row_pos <- match(pt_idx[row_idx], par_idx)
  h <- 1e-05
  for (k in which(free_pa > 0L & pt_pa$op %in% c("~", "~1"))) {
    est_2 <- est_1 <- pt_pa$est
    est_1[k] <- est_1[k] - h
    est_2[k] <- est_2[k] + h
    int_1 <- solve_int(est_1)
    int_2 <- solve_int(est_2)
    if (is.null(int_1) || is.null(int_2)) {
      return(out)
    }
    jac[row_free, free_pa[k]] <- (int_2[row_pos] - int_1[row_pos]) / (2 * h)
  }
  out$jac <- jac
  out
}

# local SAM: the latent intercepts that are fixed by the user (f ~ 0*1), but only
# for identification, because the other (free) intercepts can absorb their
# effect; they must be treated in the same way as the latent intercepts that
# are fixed by default, and they are free in the structural model (otherwise,
# the regression coefficients are not correct)
lav_sam_step2_int_user_idx <- function(fit = NULL, pt_1 = NULL,
                                       lv_names = character(0L)) {
  none <- integer(0L)
  if (!fit@Model@meanstructure || fit@pta$nlevels > 1L ||
      length(unlist(fit@pta$vnames$lv.composite)) > 0L ||
      length(unlist(fit@pta$vnames$lv.interaction)) > 0L) {
    return(none)
  }
  reg_idx <- which(pt_1$op == "~")
  if (!any(pt_1$lhs[reg_idx] %in% lv_names &
           !pt_1$rhs[reg_idx] %in% lv_names)) {
    return(none)
  }
  eqs_y <- unique(pt_1$lhs[reg_idx])
  idx <- which(pt_1$op == "~1" & pt_1$user == 1L & pt_1$free == 0L &
    pt_1$lhs %in% lv_names & pt_1$lhs %in% eqs_y)
  # all the intercepts that can change
  ind_names <- unique(pt_1$rhs[pt_1$op == "=~"])
  par_idx <- which(pt_1$op %in% c("~1", "|") & pt_1$free > 0L &
    pt_1$exo == 0L & pt_1$lhs %in% c(lv_names, eqs_y, ind_names))
  if (length(idx) == 0L || length(par_idx) == 0L) {
    return(none)
  }
  con <- lav_sam_step2_int_con(pt_1 = pt_1, par_idx = par_idx)
  if (is.null(con)) {
    return(none)
  }
  # the regression coefficients are not known yet: use arbitrary values
  # (and the intercepts of the observed outcomes are not available)
  est <- pt_1$est
  est[is.na(est)] <- 0
  est[reg_idx] <- 0.1 + 0.01 * seq_along(reg_idx)
  ok <- vapply(idx, function(i) {
    !is.null(lav_sam_step2_int_solve(
      pt_1 = pt_1, est = est, lv_idx = i, lv_est = est[i] + 1,
      par_idx = par_idx, con = con
    ))
  }, logical(1L))
  idx[ok]
}

lav_sam_step2_int_warn <- function() {
  lav_msg_warn(gettextf(
    "some intercepts are constrained in a way that depends on the origin of
     the latent variables (for example, equal intercepts across groups, but
     the corresponding factor loadings or regression coefficients are not
     equal); the estimated intercepts and the standard errors may not be
     correct; use sam_method = %s instead.", dQuote("global", q = FALSE)))
}

# the (simple) equality constraints among the intercepts in the rows par_idx,
# as a matrix with one row per constraint (a 1 and a -1); NULL if the
# intercepts are part of any other type of constraint
lav_sam_step2_int_con <- function(pt_1 = NULL, par_idx = integer(0L)) {
  npar <- length(par_idx)
  con <- matrix(0, 0L, npar)
  add <- function(con, a, b) {
    if (a == b) {
      return(con)
    }
    row <- numeric(npar)
    row[a] <- 1
    row[b] <- -1
    rbind(con, row, deparse.level = 0)
  }
  # shared free numbers (simple equality constraints)
  free <- pt_1$free[par_idx]
  if (any(free %in% pt_1$free[-par_idx])) {
    return(NULL)
  }
  for (i in which(duplicated(free))) {
    con <- add(con, match(free[i], free), i)
  }
  # explicit constraints
  plabel <- pt_1$plabel[par_idx]
  label <- pt_1$label[par_idx]
  find <- function(x) {
    pos <- match(x, plabel)
    if (is.na(pos)) {
      pos <- match(x, label)
    }
    pos
  }
  own <- setdiff(c(plabel, label), "")
  for (i in which(pt_1$op %in% c("==", "<", ">"))) {
    vars <- all.vars(parse(text = c(pt_1$lhs[i], pt_1$rhs[i]),
                           keep.source = FALSE))
    if (!any(vars %in% own)) {
      next
    }
    a <- find(pt_1$lhs[i])
    b <- find(pt_1$rhs[i])
    if (pt_1$op[i] != "==" || is.na(a) || is.na(b)) {
      return(NULL)
    }
    con <- add(con, a, b)
  }
  con
}

# solve for the free intercepts (rows par_idx) of the joint model, given that
# the means of the observed variables are the same as when the intercepts of
# the latent variables (rows lv_idx) are equal to lv_est; if v contains all the
# observed and latent variables, and v = m + A v + e, the means are
# (I - A)^{-1} m, which is linear in the intercepts (m); for an ordered
# variable, the thresholds minus the mean of the latent response must be the
# same; returns NULL if there is no (unique) solution
lav_sam_step2_int_solve <- function(pt_1 = NULL, est = NULL,
                                    lv_idx = integer(0L),
                                    lv_est = numeric(0L),
                                    par_idx = integer(0L), con = NULL) {
  npar <- length(par_idx)
  # target intercepts
  target <- est
  target[lv_idx] <- lv_est
  # what we need to compensate: the fixed latent intercepts
  fix_idx <- lv_idx[!lv_idx %in% par_idx]

  lhs <- con
  rhs <- drop(con %*% target[par_idx]) * -1
  scale <- 1
  for (g in unique(pt_1$group[par_idx])) {
    ind <- which(pt_1$op == "=~" & pt_1$group == g)
    reg <- which(pt_1$op == "~" & pt_1$group == g)
    lv <- unique(pt_1$lhs[ind])
    v <- unique(c(pt_1$lhs[ind], pt_1$rhs[ind], pt_1$lhs[reg], pt_1$rhs[reg]))
    ov <- setdiff(v, lv)
    a <- matrix(0, length(v), length(v), dimnames = list(v, v))
    a[cbind(pt_1$rhs[ind], pt_1$lhs[ind])] <- est[ind]
    a[cbind(pt_1$lhs[reg], pt_1$rhs[reg])] <- est[reg]
    ia_inv <- try(solve(diag(length(v)) - a), silent = TRUE)
    if (inherits(ia_inv, "try-error")) {
      return(NULL)
    }
    dimnames(ia_inv) <- dimnames(a)
    # one row per observed variable, or one row per threshold
    th <- which(pt_1$op == "|" & pt_1$group == g & pt_1$lhs %in% ov)
    ov <- c(setdiff(ov, pt_1$lhs[th]), pt_1$lhs[th])
    th <- c(rep(0L, length(ov) - length(th)), th)
    lhs_g <- matrix(0, length(ov), npar)
    par_g <- which(pt_1$group[par_idx] == g & pt_1$op[par_idx] == "~1")
    lhs_g[, par_g] <- ia_inv[ov, pt_1$lhs[par_idx[par_g]], drop = FALSE]
    th_pos <- match(th, par_idx)
    th_row <- which(!is.na(th_pos))
    lhs_g[cbind(th_row, th_pos[th_row])] <- -1
    fix_g <- fix_idx[pt_1$group[fix_idx] == g]
    rhs_g <- numeric(length(ov))
    if (length(fix_g) > 0L) {
      rhs_g <- drop(ia_inv[ov, pt_1$lhs[fix_g], drop = FALSE] %*%
        (target[fix_g] - est[fix_g]))
    }
    lhs <- rbind(lhs, lhs_g)
    rhs <- c(rhs, rhs_g)
    scale <- max(scale, abs(rhs_g))
  }
  qr_1 <- qr(lhs)
  if (qr_1$rank < npar) {
    return(NULL)
  }
  delta <- qr.coef(qr_1, rhs)
  if (max(abs(rhs - drop(lhs %*% delta))) > 1e-04 * scale) {
    return(NULL)
  }
  target[par_idx] + delta
}

lav_sam_step2 <- function(step1 = NULL, fit = NULL,
                          sam_method = "local", struc_args = list(),
                          lv_int_cov = TRUE) {
  lavoptions <- fit@Options
  lavpta <- fit@pta
  nlevels <- lavpta$nlevels
  pt_1 <- step1$PT
  struc_extra_idx <- integer(0L)

  # Gamma available?
  gamma_flag <- (sam_method %in% c("local", "fsr", "cfsr") &&
                 !is.null(step1$Gamma.eta[[1]]))

  # (including the composites)
  lv_names <- unique(unlist(c(fit@pta$vnames$lv.regular,
                              fit@pta$vnames$lv.composite)))

  # adjust options
  lavoptions_pa <- lavoptions
  # "yuan.chan" is a SAM-global test for the JOINT model, computed afterwards in
  # lav_sam_global_test(); the structural fit itself uses the ordinary test
  if (any(lavoptions_pa$test == "yuan.chan")) {
    lavoptions_pa$test <- "standard"
  }
  if (lavoptions_pa$se == "naive") {
    # naive SEs = FIT.PA's plain (standard) vcov
    lavoptions_pa$se <- "standard"
  } else if (lavoptions_pa$se %in% c("local", "local.nt")) {
    # local SEs ARE FIT.PA's robust.sem vcov (read back in lav_sam_step2_se())
    lavoptions_pa$se <- "robust.sem"
  } else if (gamma_flag) {
    # twostep / twostep.robust: the final SEs are recomputed in step 4
    # (lav_sam_step2_se). Use se = "standard" -- NOT "robust.sem" -- so that
    # FIT.PA's vcov stays the NAIVE (standard) one: the alpha_correction blend
    # in lav_sam_step2_se() reads it as 'vcov_naive'. The corrected structural
    # test is still computed (it is independent of the se).
    lavoptions_pa$se <- "standard"
  } else {
    # twostep or none, without Gamma.eta -> none
    lavoptions_pa$se <- "none"
  }
  if (!lavoptions_pa$conditional.x) {
    lavoptions_pa$fixed.x <- FALSE # until we fix this...
  }
  lavoptions_pa$categorical <- FALSE
  lavoptions_pa$.categorical <- FALSE
  lavoptions_pa$rotation <- "none"
  # the options for the structural part only (already canonical, see
  # lav_sam_struc_args_canonical()) take precedence over the common options
  lavoptions_pa <- modifyList(lavoptions_pa, struc_args)

  # the corrected two-step STRUCTURAL test (Satorra-Bentler, using Gamma.eta as
  # the NACOV of vech(VETA)) is the default test for sam.method = local/fsr/cfsr
  # whenever Gamma.eta is available -- INDEPENDENT of the requested SE. (For
  # se = "twostep"/"naive" the FIT.PA SEs above are not the final ones: twostep
  # SEs are recomputed in step 4, naive SEs are FIT.PA's plain vcov.)
  # The user may ask for another member of the Satorra-Bentler family instead
  # (test = "mean.var.adjusted", "scaled.shifted", or their ".corrected"
  # versions, see lav_test_hayakawa.R): the same Gamma.eta then feeds that
  # adjustment of the structural test. Both test = and scaled_test = may be
  # given as common (top-level) options or in struc_args; the latter wins.
  if (!is.null(struc_args$test) &&
      !all(lavoptions$test %in% c("standard", "yuan.chan", struc_args$test))) {
    lav_msg_warn(gettextf(
      "the test(s) requested in struc_args (%1$s) replace the test(s)
       requested with the test = argument (%2$s) for the structural part.",
      lav_msg_view(setdiff(struc_args$test, "standard")),
      lav_msg_view(setdiff(lavoptions$test, "standard"))))
  }
  if (gamma_flag) {
    sb_tests <- lavoptions_pa$test[lavoptions_pa$test %in% lav_sam_sb_family]
    if (length(sb_tests) == 0L) {
      sb_tests <- "satorra.bentler"
    }
    # a non-standard base statistic (scaled.test = "browne.residual.nt.model",
    # Hayakawa's RLS version) must stay in front, as lav_options_set() does
    scaled_base <- lavoptions_pa$scaled.test
    if (!is.null(scaled_base) && !scaled_base %in% c("standard", "default")) {
      sb_tests <- unique(c(scaled_base, sb_tests))
    }
    lavoptions_pa$test <- sb_tests
  } else if (sam_method %in% c("local", "fsr", "cfsr") &&
             any(lavoptions_pa$test %in% lav_sam_sb_family)) {
    # no Gamma.eta (eg se = "none"/"bootstrap"): the moments-only structural
    # fit has no NACOV, so none of the scaled tests can be computed
    lav_msg_warn(gettextf(
      "the requested test (%s) needs Gamma.eta, which is not available
       with se = %s; the standard structural test is reported instead.",
      lav_msg_view(lavoptions_pa$test[lavoptions_pa$test %in%
                                      lav_sam_sb_family]),
      dQuote(lavoptions$se, q = FALSE)))
    lavoptions_pa$test <- "standard"
  }

  # the corrected adjusted tests (Hayakawa 2018) need the casewise rows
  # behind Gamma.eta, which the moments-only structural fit does not have:
  # take them out of the structural fit, and add them afterwards (see below)
  corrected_tests <- character(0L)
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    corrected_tests <-
      lavoptions_pa$test[lavoptions_pa$test %in% lav_sam_corrected_tests]
    if (length(corrected_tests) > 0L) {
      # keep the order of the requested tests for the final @test slot
      requested_tests <- lavoptions_pa$test
      lavoptions_pa$test <- setdiff(lavoptions_pa$test, corrected_tests)
      if (length(lavoptions_pa$test) == 0L) {
        lavoptions_pa$test <- "satorra.bentler"
      }
    }
  }
  # information.meat.hc: the leverage adjustment of the local SEs is
  # applied afterwards, in lav_sam_step2_se() (the structural fit has no
  # casewise data of its own); the structural fit keeps the classic meat
  lavoptions_pa$information.meat.hc <- "HC0"

  # new in 0.7-2: the bread of the structural sandwich behind the local
  # standard errors uses the OBSERVED information by default: whenever the
  # structural model constrains the moments of an equation's own predictors
  # (eg two endogenous predictors without a residual covariance), the
  # expected-information bread underestimates the sampling variability under
  # misspecification, while the observed (hessian) bread remains correct;
  # when every equation reproduces its own predictor moments (eg all
  # predictors exogenous), both breads coincide and nothing changes. The
  # classic behavior remains available via
  # struc_args = list(information.bread = "default") (= follow the
  # information option) or "expected". The twostep.robust + conditional.x
  # reroute reads the same FIT.PA sandwich (see tsrobust_condx_flag in
  # lav_sam_step2_se()) and must stay identical to se = "local".
  info_bread_pa <- lavoptions_pa$information.bread
  if (is.null(info_bread_pa)) {
    info_bread_pa <- "default"
  }
  if (info_bread_pa == "default" &&
      is.null(struc_args[["information.bread"]]) &&
      lavoptions_pa$estimator == "ML" &&
      sam_method %in% c("local", "fsr", "cfsr") &&
      (lavoptions$se %in% c("local", "local.nt") ||
       (lavoptions$se == "twostep.robust" && lavoptions_pa$conditional.x &&
        gamma_flag))) {
    lavoptions_pa$information.bread <- "observed"
  }

  if (gamma_flag) {
    lavoptions_pa$check.vcov <- FALSE # always non-pd
                                      # if interactions + fixed.x = FALSE
  }

  # override, no matter what
  lavoptions_pa$do.fit <- TRUE

  if (sam_method %in% c("local", "fsr", "cfsr")) {
    lavoptions_pa$missing <- "listwise"
    lavoptions_pa$sample.cov.rescale <- FALSE
    lavoptions_pa$loglik <- FALSE
    # first.order information (eg estimator = "MLF") needs raw data, which
    # the structural fit does not have (it is fitted from the estimated
    # latent moments VETA/EETA only); use the expected information instead
    if (any(lavoptions_pa$information == "first.order")) {
      lavoptions_pa$information <- rep.int("expected", 2L)
    }
    # PML always uses the observed information, but this is not the default
    # for the (ML) structural fit: the scaling factor of the test statistic
    # may be negative if the structural model does not fit
    if (identical(fit@Options$estimator.orig, "PML") &&
        lavoptions_pa$estimator == "ML" &&
        is.null(struc_args[["information"]])) {
      lavoptions_pa$information <- rep.int("expected", 2L)
    }
  } else {
    lavoptions_pa$h1 <- FALSE
    lavoptions_pa$loglik <- FALSE
  }

  # construct PTS
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    # extract structural part
    pt_2 <- pt_1
    # user-specified, but only needed for identification: same as the default
    pt_2$user[lav_sam_step2_int_user_idx(
      fit = fit, pt_1 = pt_1, lv_names = lv_names
    )] <- 0L
    pts <- lav_pt_subset_sm(pt_2,
      add_idx = TRUE,
      add_exo_cov = TRUE,
      # latent product terms with an endogenous component: free the
      # covariances between the product term and the endogenous variables
      # that are not affected by it
      add_lv_int_cov = lv_int_cov,
      fixed_x = lavoptions_pa$fixed.x,
      conditional_x = lavoptions_pa$conditional.x,
      free_fixed_var = TRUE,
      # std.lv = TRUE: the unit variances of the exogenous latent variables
      # stay fixed (not (yet) if conditional.x = TRUE, or if the model
      # contains latent interaction terms: the variances of the
      # standardized latent variables are not (yet) treated as constants in
      # Gamma.eta in these settings)
      fix_exo_unit_var = !lavoptions_pa$conditional.x &&
        length(unlist(lavpta$vnames$lv.interaction)) == 0L,
      meanstructure = lavoptions_pa$meanstructure,
      lv_struc_only = step1$lv_split$struc_only
    )

    # ordered outcomes with thresholds that are equal across groups: if the
    # intercepts are the means given that the covariates are zero (or if there
    # are no covariates), the intercepts that are fixed in the joint model are
    # restrictions of the structural part, and must stay fixed
    if (fit@Model@parameterization == "theta" &&
        length(lav_sam_outcome_names(fit)) > 0L) {
      lav_msg_warn(gettextf(
        "the parameters of the ordered observed outcomes (%1$s) are in the
         metric of the delta parameterization (the total variance, not the
         residual variance, of the latent response variable is one); use
         sam_method = %2$s for the theta parameterization.",
        paste(lav_sam_outcome_names(fit), collapse = ", "),
        dQuote("global", q = FALSE)))
    }
    y_names <- lav_sam_outcome_names(fit, linked = TRUE)
    if (length(y_names) > 0L &&
        (fit@Model@conditional.x || length(unlist(lavpta$vnames$ov.x)) == 0L)) {
      int_idx <- which(pts$op == "~1" & pts$user == 3L & pts$exo == 0L &
                       pts$lhs %in% c(y_names, lv_names))
      pts$free[int_idx] <- 0L
      pts$ustart[int_idx] <- 0
      pts$user[int_idx] <- 1L
    }

    # any 'extra' parameters: not (free) in PT, but free in PTS (user == 3)
    #  - fixed.x in PT, but fixed.x = FALSE is PTS
    #  - fixed-to-zero intercepts in PT, but free in PTS
    #  - add.exo.cov: absent/fixed-to-zero in PT, but add/free in PTS
    #  - add_lv_int_cov: product term ~~ endogenous variable (not in PT)
    extra_id <- which(pts$user == 3L)

    # remove est/se/start columns
    pts$est <- NULL
    pts$se <- NULL
    pts$start <- NULL

    if (nlevels > 1L) {
      pts$level <- NULL
      pts$group <- NULL
      pts$group <- pts$block
      nobs_1 <- fit@Data@Lp[[1]]$nclusters
    } else {
      nobs_1 <- fit@Data@nobs
    }

    reg_idx <- attr(pts, "idx")
    attr(pts, "idx") <- NULL

    # edge case: conditional.x = TRUE, but the structural part contains no
    # exogenous covariates (eg they only affect indicators directly); the
    # conditional attributes of VETA (res.slopes/cov.x/mean.x) then have no
    # counterpart in the structural model -> drop them and fit the
    # structural part unconditionally
    if (lavoptions_pa$conditional.x &&
        length(unlist(lav_pt_vnames(pts, type = "ov.x"))) == 0L) {
      attr(step1$VETA, "res.slopes") <- NULL
      attr(step1$VETA, "cov.x") <- NULL
      attr(step1$VETA, "mean.x") <- NULL
      lavoptions_pa$conditional.x <- FALSE
      lavoptions_pa$fixed.x <- FALSE
    }
  } else {
    # global SAM

    # the measurement model parameters now become fixed ustart values
    pt_1$ustart[pt_1$free > 0] <- pt_1$est[pt_1$free > 0]

    reg_idx <- lav_pt_subset_sm(
      pt_1 = pt_1,
      idx_only = TRUE,
      lv_struc_only = step1$lv_split$struc_only
    )

    # std.lv = TRUE: remove the 'exogenous' factor variances (if any) from
    # reg.idx: the latent variables that are not endogenous in the structural model
    # (including the ones that appear in no regression at all)
    lv_names_x <- lv_names[!lv_names %in% unlist(lavpta$vnames$eqs.y)]
    if (lavoptions_pa$std.lv && length(lv_names_x) > 0L) {
      var_idx <- which(pt_1$lhs %in% lv_names_x &
        pt_1$op == "~~" &
        pt_1$lhs == pt_1$rhs)
      # only the variances that are fixed (they are free in the second and
      # later groups if the factor loadings are equal)
      var_idx <- var_idx[pt_1$free[var_idx] == 0L]
      rm_idx <- which(reg_idx %in% var_idx)
      if (length(rm_idx) > 0L) {
        # they still belong to the structural part (for the output)
        struc_extra_idx <- reg_idx[rm_idx]
        reg_idx <- reg_idx[-rm_idx]
      }
    }

    # adapt parameter table for structural part
    pts <- pt_1

    # mean structure + a latent variable that is regressed on an observed
    # variable: in step 1, the intercepts (or thresholds) of the indicators
    # are the marginal ones; in the joint model, they are the intercepts given
    # that the predictors are zero; therefore, they are estimated again
    int_idx <- lav_sam_step2_int_idx(pt_1 = pt_1, reg_idx = reg_idx,
                                     lv_names = lv_names)
    # the thresholds and the scaling factors of the ordered outcomes are not
    # part of step 1
    int_idx <- c(int_idx, setdiff(
      lav_sam_step2_outcome_idx(fit = fit, pt_1 = pt_1), c(int_idx, reg_idx)
    ))

    # remove constraints we don't need
    con_idx <- which(pts$op %in% c("==", "<", ">", ":=", "=p="))
    if (length(con_idx) > 0L) {
      needed_idx <- which(con_idx %in% reg_idx |
        (pts$op[con_idx] == "==" &
         pts$lhs[con_idx] %in% pts$plabel[int_idx] &
         pts$rhs[con_idx] %in% pts$plabel[int_idx]))
      if (length(needed_idx) > 0L) {
        con_idx <- con_idx[-needed_idx]
      }
      if (length(con_idx) > 0L) {
        pts <- as.data.frame(pts, stringsAsFactors = FALSE)
        pts <- pts[-con_idx, ]
      }
    }
    pts$est <- NULL
    pts$se <- NULL

    # 'fix' step 1 parameters
    pts$free[!pts$id %in% pt_1$id[c(reg_idx, int_idx)] &
             pts$free > 0L] <- 0L

    # but free up residual variances if fixed (eg std.lv = TRUE) (new in 0.6-20)
    # (not the variances of the composites: they are a function of the
    #  weights; and only the variances: a covariance that is fixed (eg to
    #  zero if orthogonal = TRUE) is a restriction of the structural part)
    var_idx <- reg_idx[which(pt_1$free[reg_idx] == 0L &
                             pt_1$user[reg_idx] != 1L &
                             pt_1$op[reg_idx] == "~~" &
                             pt_1$lhs[reg_idx] == pt_1$rhs[reg_idx] &
                             !pt_1$lhs[reg_idx] %in%
                               unlist(lavpta$vnames$lv.composite))] # FIXME: more?
    # conditional.x: the moments of the covariates are not part of the model
    if (lavoptions_pa$conditional.x) {
      var_idx <- var_idx[pt_1$exo[var_idx] == 0L]
    }
    # theta parameterization: the residual variances of the ordered outcomes
    # are fixed for identification
    if (fit@Model@parameterization == "theta") {
      var_idx <- var_idx[!pt_1$lhs[var_idx] %in% lav_sam_outcome_names(fit)]
    }
    pts$free[var_idx] <- max(pts$free) + seq_along(var_idx)
    # reset any stale bounds (a fixed parameter has lower == its fixed
    # value whenever the partable carries bounds columns; see the same
    # fix in lav_pt_subset_sm())
    if (!is.null(pts$lower)) {
      pts$lower[var_idx] <- -Inf
    }
    if (!is.null(pts$upper)) {
      pts$upper[var_idx] <- +Inf
    }

    # set 'ustart' values for free FIT.PA parameter to NA
    pts$ustart[pts$free > 0L] <- as.numeric(NA)

    pts <- lav_pt_complete(pts)

    extra_id <- integer(0L)
  } # global

  # fit structural model
  if (lav_verbose()) {
    cat("Fitting the structural part ... \n")
  }
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    if (gamma_flag) {
      nacov <- step1$Gamma.eta
    } else {
      nacov <- NULL
    }
    fit_pa <- tryCatch(
      lavaan::lavaan(pts,
        sample_cov  = step1$VETA,
        sample_mean = step1$EETA,
        sample_nobs = nobs_1,
        nacov       = nacov,
        slot_options = lavoptions_pa,
        verbose     = FALSE
      ),
      error = function(e) e
    )
    if (inherits(fit_pa, "error")) {
      # the corrected two-step STRUCTURAL test (Satorra-Bentler via Gamma.eta)
      # could not be computed for this structural model (eg a bi-factor
      # measurement model, whose VETA jacobian is not conformable here). For
      # se = twostep / twostep.robust / naive the FINAL SEs do not depend on
      # this FIT.PA fit, so degrade gracefully: refit with the standard
      # (uncorrected) structural test. For se = local / local.nt the SEs ARE
      # read from this fit, so we cannot silently degrade -> re-raise.
      if (gamma_flag &&
          lavoptions$se %in% c("twostep", "twostep.robust",
                               "twostep.huber.white", "naive")) {
        lavoptions_pa$test <- "standard"
        fit_pa <- lavaan::lavaan(pts,
          sample_cov  = step1$VETA,
          sample_mean = step1$EETA,
          sample_nobs = nobs_1,
          nacov       = nacov,
          slot_options = lavoptions_pa,
          verbose     = FALSE
        )
        lav_msg_warn(gettext(
          "the two-step corrected structural test could not be computed for
           this model (eg a bi-factor measurement model); the standard
           (uncorrected) structural test is reported instead."))
      } else {
        lav_msg_stop(gettextf(
          "the structural model could not be fitted: %s",
          conditionMessage(fit_pa)))
      }
    }
  } else {
    fit_pa <- lavaan::lavaan(
      model = pts,
      slot_data = fit@Data,
      slot_sample_stats = fit@SampleStats,
      slot_options = lavoptions_pa,
      verbose = FALSE
    )
  }
  if (lav_verbose()) {
    cat("Fitting the structural part ... done.\n")
  }

  # check that the structural part is identified from the latent moments
  # alone: in the SAM approach the structural model is estimated from the
  # (estimated) latent variable moments, so it cannot borrow identification
  # from the measurement part (eg a non-recursive system without
  # instruments may 'fit' in sem() but has more structural parameters than
  # latent moments). Without this check the step-2 vcov machinery fails
  # cryptically further down.
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    pa_df <- fit_pa@test[[1]]$df
    if (!is.null(pa_df) && !is.na(pa_df) && pa_df < 0L) {
      lav_msg_stop(gettextf(
        "the structural part of the model is not identified: it has more
         free parameters than there are (estimated) latent variable moments
         (df = %d). In the SAM approach the structural model must be
         identified from the latent variable moments alone. Consider
         simplifying the structural part, or using sem() instead.", pa_df))
    }
  }

  # the corrected adjusted structural tests (Hayakawa 2018): the unbiased
  # estimator of tr(UGamma^2) needs the casewise rows of Gamma.eta (the
  # influence contributions of the cases to the latent moments, built in
  # step 1c), which take the place of the raw data (see lav_test_hayakawa.R).
  # Computed afterwards, so that the structural fit itself stays the regular
  # (moments-only) fit; the resulting entries are added to FIT.PA@test in
  # the order the tests were requested.
  if (length(corrected_tests) > 0L) {
    fit_pa <- lav_sam_step2_corrected_test(
      fit_pa = fit_pa, step1 = step1,
      corrected_tests = corrected_tests, requested_tests = requested_tests
    )
  }

  # which parameters from PTS do we wish to fill in:
  # - all 'free' parameters
  # - :=, <, > (if any)
  # - and NOT element with user=3 (add.exo.cov = TRUE, extra.int.idx)
  pts_idx <- which((pts$free > 0L | (pts$op %in% c(":=", "<", ">"))) &
    !pts$user == 3L)

  # find corresponding rows in PT
  pts2 <- as.data.frame(pts, stringsAsFactors = FALSE)
  pt_idx <- lav_pt_map_id_p1_in_p2(pts2[pts_idx, ], pt_1,
    exclude_nonpar = FALSE
  )
  # fill in
  pt_1$est[pt_idx] <- fit_pa@ParTable$est[pts_idx]

  # the intercepts of the indicators
  int_free_idx <- integer(0L)
  int_con <- int_jac <- NULL
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    int_out <- lav_sam_step2_int_adjust(
      fit = fit, fit_pa = fit_pa, pt_1 = pt_1, reg_idx = reg_idx,
      lv_names = lv_names, pts_idx = pts_idx, pt_idx = pt_idx
    )
    int_con <- int_out$int.con
    int_jac <- int_out$jac
    pt_1 <- int_out$PT
    # defined parameters: some of the intercepts may have changed
    def_idx <- which(pt_1$op == ":=")
    if (length(def_idx) > 0L && length(int_out$int.idx) > 0L) {
      free_idx <- which(pt_1$free > 0L & !duplicated(pt_1$free))
      x_free <- pt_1$est[free_idx][order(pt_1$free[free_idx])]
      pt_1$est[def_idx] <- lav_pt_con_def(pt_1)(x_free)
    }
    int_free_idx <- step1$PT.free[int_out$int.idx]
  }

  # create step2.free.idx
  p2_idx <- seq_along(pt_1$lhs) %in% pt_idx & pt_1$free > 0 # no def!
  step2_free_idx <- step1$PT.free[p2_idx]

  # add 'step' column in PT
  pt_1$step <- rep(1L, length(pt_1$lhs))
  pt_1$step[seq_along(pt_1$lhs) %in% reg_idx] <- 2L
  # global: the variances of the exogenous latent variables that were removed
  # from reg_idx are part of the structural model; if they are fixed (eg
  # std.lv = TRUE), show them in the output (as the local approach does);
  # if they are free, they are step 1 parameters
  if (length(struc_extra_idx) > 0L) {
    pt_1$step[struc_extra_idx[pt_1$free[struc_extra_idx] == 0L]] <- 2L
  }

  step2 <- list(
    FIT.PA = fit_pa, PT = pt_1, reg.idx = reg_idx,
    step2.free.idx = step2_free_idx, extra.id = extra_id,
    int.free.idx = int_free_idx, int.con = int_con, int.jac = int_jac,
    pt.idx = pt_idx, pts.idx = pts_idx
  )

  step2
}

# the Satorra-Bentler family of structural tests a local SAM model can
# report (all driven by Gamma.eta as the NACOV of the latent moments)
lav_sam_sb_family <- c(
  "satorra.bentler", "mean.var.adjusted", "scaled.shifted",
  "mean.var.adjusted.corrected", "scaled.shifted.corrected"
)
# the members that need the casewise rows of Gamma.eta (Hayakawa 2018)
lav_sam_corrected_tests <- c(
  "mean.var.adjusted.corrected", "scaled.shifted.corrected"
)

# is a corrected adjusted test requested, either through test = (already
# canonical) or through struc_args = list(test = )?
lav_sam_corrected_test_flag <- function(test = NULL, struc_test = NULL) {
  if (!is.null(struc_test)) {
    struc_test <- lav_test_rename(struc_test)
  }
  any(c(test, struc_test) %in% lav_sam_corrected_tests)
}

# add the corrected adjusted structural tests to FIT.PA (single group only):
# the unbiased tr(UGamma^2) estimator reads the casewise rows of Gamma.eta
# (step1$Gamma.eta.rows). When the rows are not available for this setting,
# the corrected tests are dropped with a warning (the other requested tests
# are reported as usual).
lav_sam_step2_corrected_test <- function(fit_pa = NULL, step1 = NULL,
                                         corrected_tests = character(0L),
                                         requested_tests = character(0L)) {
  rows <- NULL
  if (length(step1$Gamma.eta.rows) > 0L) {
    rows <- step1$Gamma.eta.rows[[1]]
  }
  test_c <- NULL
  if (is.null(rows) || !is.matrix(rows)) {
    lav_msg_warn(gettextf(
      "the corrected adjusted tests (%s) need the casewise contributions
       to Gamma.eta, which are not available for this model (eg se =
       \"local.nt\", or a setting without casewise influence); they are not
       reported.", paste(dQuote(corrected_tests, q = FALSE),
                         collapse = ", ")))
  } else {
    test_c <- tryCatch(
      lav_test_sb(lavobject = fit_pa, test = corrected_tests,
                  gamma_rows = rows),
      error = function(e) e
    )
    if (inherits(test_c, "error")) {
      lav_msg_warn(gettextf(
        "the corrected adjusted tests (%1$s) could not be computed for the
         structural model: %2$s",
        paste(dQuote(corrected_tests, q = FALSE), collapse = ", "),
        conditionMessage(test_c)))
      test_c <- NULL
    }
  }
  if (is.null(test_c)) {
    return(fit_pa)
  }

  # @test: "standard" first, then the requested tests in their order
  keep <- unique(c("standard", requested_tests))
  opts_pa <- fit_pa@Options # the (moments-only) options of the fit
  fit_pa@test <- lav_sam_test_merge(fit_pa@test, test_c, keep)
  fit_pa@Options$test <- names(fit_pa@test)

  # the baseline (independence) model too, so that the scaled fit indices
  # (cfi.scaled, ...) based on the corrected test are available: refit it on
  # the latent moments (as lav_sam_struc_fit_object() does) and apply the
  # same correction
  if (!is.null(fit_pa@baseline$partable) && !is.null(fit_pa@baseline$test)) {
    test_base <- tryCatch({
      meanstr <- fit_pa@Model@meanstructure
      fit_base <- lavaan::lavaan(
        model = fit_pa@baseline$partable,
        sample.cov = step1$VETA,
        sample.mean = if (meanstr) step1$EETA else NULL,
        sample.nobs = as.list(unlist(fit_pa@SampleStats@nobs)),
        nacov = step1$Gamma.eta,
        slot_options = opts_pa
      )
      lav_test_sb(lavobject = fit_base, test = corrected_tests,
                  gamma_rows = rows)
    }, error = function(e) NULL)
    if (!is.null(test_base)) {
      fit_pa@baseline$test <-
        lav_sam_test_merge(fit_pa@baseline$test, test_base, keep)
    }
  }
  fit_pa
}

# merge the entries of test_new (by name) into test_old, and return the
# entries named in keep (in that order), ignoring names that are absent
lav_sam_test_merge <- function(test_old = list(), test_new = list(),
                               keep = character(0L)) {
  for (nm in setdiff(names(test_new), "standard")) {
    test_old[[nm]] <- test_new[[nm]]
  }
  test_old[keep[keep %in% names(test_old)]]
}
