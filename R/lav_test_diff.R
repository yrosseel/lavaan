# various ways to compute a (scaled) difference chi-square test statistic

# - 0.6-13: fix multiple-group UG^2 bug in Satorra.2000 (reported by
#           Gronneberg, Foldnes and Moss) when Satterthwaite = TRUE and
#           ngroups > 1L (use old_approach = TRUE to get the old result)

# All equality-constraint reductions below use lav_con_eq_basis(): one
# orthonormal basis (eq.constraints.K, orthonormalized ceq.simple.K, or the
# ceq.JAC null space when equality constraints coexist with inequality
# constraints/bounds -- where the @eq.constraints/@ceq.simple.only packing
# flags are both FALSE), so K / t(K) round-trips are consistent everywhere.

# - 0.7-4: a_method = "delta" (the default) now evaluates everything (the
#          jacobians of both models, the weight matrix, and the information
#          matrix) at a single point: the estimates of m0. For m1, we need the
#          parameter values that result in the model-implied statistics of m0
#          (see lav_test_diff_m10()). The test statistic does not depend on
#          the parameterization of m1, or on the units of the variables.
#          a_method = "delta.mixed" is the old approach (also used by Mplus):
#          the jacobian of m1 (and the weight and information matrix) is
#          evaluated at the estimates of m1, the jacobian of m0 at the
#          estimates of m0.

lav_test_diff_satorra2000 <- function(m1, m0, h1 = TRUE, a_method = "delta",
                                      m_a = NULL,
                                      satterthwaite = FALSE,
                                      scaled_shifted = FALSE,
                                      old_approach = FALSE) {
  if (scaled_shifted) {
    satterthwaite <- TRUE
  }

  # extract information from m1 and m2
  t1 <- m1@test[[1]]$stat
  r1 <- m1@test[[1]]$df

  t0 <- m0@test[[1]]$stat
  r0 <- m0@test[[1]]$df

  # m = difference between the df's
  m <- r0 - r1

  # check for identical df setting
  if (m == 0L) {
    return(list(
      t_delta = (t0 - t1), scaling.factor = as.numeric(NA),
      df_delta = m, a = as.numeric(NA), b = as.numeric(NA)
    ))
  }

  # check for (near) identical test statistics (despite m > 0)
  if (abs(t1 - t0) < sqrt(.Machine$double.eps)) {
    lav_msg_warn(gettext("the test statistic of the restricted model is (nearly)
                         identical to the test statistic of the full model;
                         check your models."))
  }


  # bail out here, if m == 0 (but we should catch this earlier)
  # if(m < 1L) {
  #    txt <- paste("Can not compute (scaled) difference test when ",
  #                 "the degrees of freedom (df) are the same for both ",
  #                 "models:\n",
  #                 "Df model 1 = ", r1, ", and Df model 2 = ", r0, "\n",
  #                 sep = "")
  #            stop(lav_txt2message(txt, header = "lavaan ERROR:"))
  # }

  m_gamma <- lavTech(m1, "Gamma") # the same for m1 and m0
  # check for NULL
  if (is.null(m_gamma)) {
    lav_msg_stop(gettext(
      "can not compute Gamma matrix; perhaps missing = \"ml\"?"))
  }

  # single point: the estimates of m0
  m10 <- NULL
  if (h1 && a_method == "delta" && is.null(m_a)) {
    m10 <- lav_test_diff_m10(m1, m0, test = FALSE)
    if (!isTRUE(attr(m10@Options, "solution"))) {
      # no such point (we already gave a warning): use the old approach
      m10 <- NULL
      a_method <- "delta.mixed"
    }
  }

  if (!is.null(m10)) {
    wls_v <- lavTech(m10, "WLS.V")
  } else if (h1) {
    wls_v <- lavTech(m1, "WLS.V")
    m_pi <- lav_model_delta(m1@Model)
    p <- lavTech(m1, "information")
    # needed? (yes, if h1 already has eq constraints)
    p_inv <- lav_model_info_augment_invert(m1@Model,
      information = p,
      inverted = TRUE
    )
    # compute 'A' matrix
    # NOTE: order of parameters may change between h1 and H0, so be
    # careful!
    if (is.null(m_a)) {
      m_a <- lav_test_diff_a(m1, m0,
        method = if (a_method == "exact") "exact" else "delta",
        reference = "H1"
      )
      # take into account equality constraints m1
      if (a_method == "delta.mixed") {
        eq_basis_m1 <- lav_con_eq_basis(m1@Model)
        if (!is.null(eq_basis_m1)) {
          m_a <- m_a %*% t(eq_basis_m1)
        }
      }
      if (lav_debug()) print(m_a)
    }
  } else {
    lav_msg_stop(gettext("not ready yet"))

    wls_v <- lavTech(m0, "WLS.V")
    m_pi <- lav_model_delta(m0@Model)
    p <- lavTech(m0, "information")
    # needed?
    p_inv <- lav_model_info_augment_invert(m0@Model,
      information = p,
      inverted = TRUE
    )

    # compute 'A' matrix
    # NOTE: order of parameters may change between H1 and H0, so be
    # careful!
    if (is.null(m_a)) {
      # m1, m0 OR m0, m1 (works for delta, but not for exact)
      m_a <- lav_test_diff_a(m1, m0, method = a_method, reference = "H0")
      # take into account equality constraints m1
      eq_basis_m0 <- lav_con_eq_basis(m0@Model)
      if (!is.null(eq_basis_m0)) {
        m_a <- m_a %*% t(eq_basis_m0)
      }
      if (lav_debug()) print(m_a)
    }
  }

  # compute tr UG per group
  ngroups <- m1@SampleStats@ngroups

  # group weights
  fg <- lav_model_info_group_w(
    lavsamplestats = m1@SampleStats, lavdata = m1@Data, lavmodel = m1@Model
  )
  # two-level ML: the weight matrix is per cluster, but Gamma is N times the
  # asymptotic covariance matrix of the sample statistics
  if (m1@Data@nlevels > 1L &&
    !m1@Model@estimator %in% c("WLS", "DWLS", "ULS")) {
    for (g in seq_len(ngroups)) {
      nclusters <- m1@Data@Lp[[g]]$nclusters[[2]]
      m_gamma[[g]] <- m_gamma[[g]] * nclusters / m1@SampleStats@nobs[[g]]
    }
  }

  if (!is.null(m10)) {
    # U = V Pi1 P1^{-1} Pi1' V - V Pi0 P0^{-1} Pi0' V: with
    # Pi = (Pi1, Pi0), the matrix paapaap is block-diagonal
    proj <- lav_test_diff_projection(m10 = m10, m0 = m0, wls_v = wls_v, fg = fg)
    m_pi <- proj$m_pi
    paapaap <- proj$paapaap
  } else {
    # safety check: m_a %*% p_inv %*% t(m_a) should NOT contain all-zero
    # rows/columns
    # FIXME: is this really needed? As we use ginv later on
    apa <- m_a %*% p_inv %*% t(m_a)
    c_sums <- colSums(apa)
    r_sums <- rowSums(apa)
    empty_idx <- which(abs(c_sums) < .Machine$double.eps^0.5 &
      abs(r_sums) < .Machine$double.eps^0.5)
    if (length(empty_idx) > 0) {
      m_a <- m_a[-empty_idx, , drop = FALSE]
    }
    if (nrow(m_a) == 0L) {
      # oops... abort!
      return(list(
        t_delta = (t0 - t1), scaling.factor = as.numeric(NA),
        df_delta = m, a = as.numeric(NA), b = as.numeric(NA)
      ))
    }

    # paapaap
    paapaap <- p_inv %*% t(m_a) %*% MASS::ginv(m_a %*%
                                 p_inv %*% t(m_a)) %*% m_a %*% p_inv
  } # delta.mixed or exact

  # compute scaling factor

  # both traces live in the npar x npar space: with M = paapaap
  # (symmetric) and K_g = Pi_g' V_g Gamma_g V_g Pi_g, we have
  # U = V Pi M Pi' V, so that (Satorra 2000, eq. 23)
  #   tr(U Gamma)     = sum_g fg_g tr(M K_g)
  #   tr((U Gamma)^2) = tr((M K)^2), K = sum_g fg_g K_g
  # this replaces the stacked pstar x pstar computation; the fg * Gamma_g
  # with UNweighted V blocks convention is trace-equivalent to the
  # Gamma_g / fg + fg-weighted-V convention used elsewhere (see the
  # SCALING CONVENTIONS note in lav_samplestats_gamma.R)
  k_group <- vector("list", length = ngroups)
  trace_ugamma_group <- numeric(ngroups)
  for (g in 1:ngroups) {
    vp <- wls_v[[g]] %*% m_pi[[g]] # pstar x npar
    k_group[[g]] <- crossprod(vp, m_gamma[[g]] %*% vp)
    trace_ugamma_group[g] <- sum(paapaap * k_group[[g]])
  }
  trace_ugamma <- sum(fg * trace_ugamma_group)

  trace_ugamma2 <- as.numeric(NA)
  if (satterthwaite) {
    if (old_approach) {
      # this is what we did <0.6-13: also the second trace per group
      trace_ugamma2_group <- numeric(ngroups)
      for (g in 1:ngroups) {
        mk <- paapaap %*% k_group[[g]]
        trace_ugamma2_group[g] <- sum(mk * t(mk))
      }
      trace_ugamma2 <- sum(fg * trace_ugamma2_group)
    } else {
      # global approach (not group-specific)
      k_all <- fg[1] * k_group[[1]]
      for (g in seq_len(ngroups - 1L) + 1L) {
        k_all <- k_all + fg[g] * k_group[[g]]
      }
      mk <- paapaap %*% k_all
      trace_ugamma2 <- sum(mk * t(mk))
    }
  }

  if (satterthwaite && !scaled_shifted) {
    cd <- trace_ugamma2 / trace_ugamma
    df_delta <- trace_ugamma^2 / trace_ugamma2
    t_delta <- (t0 - t1) / cd
    a <- as.numeric(NA)
    b <- as.numeric(NA)
  } else if (satterthwaite && scaled_shifted) {
    a <- sqrt(m / trace_ugamma2)
    # b <- m - sqrt(m * trace_ugamma^2 / trace_ugamma2)
    b <- m - a * trace_ugamma
    df_delta <- m
    t_delta <- (t0 - t1) * a + b
    cd <- as.numeric(NA)
  } else {
    cd <- 1 / m * trace_ugamma
    df_delta <- m
    t_delta <- (t0 - t1) / cd
    a <- as.numeric(NA)
    b <- as.numeric(NA)
  }

  list(
    t_delta = t_delta, scaling.factor = cd, df_delta = df_delta,
    trace.ugamma = trace_ugamma, trace.ugamma2 = trace_ugamma2,
    a = a, b = b
  )
}

# the ingredients of U = V Pi1 P1^{-1} Pi1' V - V Pi0 P0^{-1} Pi0' V, where all
# matrices are evaluated at the estimates of m0 (m10 = m1, at this point), and
# where P1 and P0 are the information matrices Pi' V Pi
#
# this is the same matrix as (Satorra, 2000)
#   V Pi1 (P^{-1} A' (A P^{-1} A')^{-1} A P^{-1}) Pi1' V
# but we do not need A
lav_test_diff_projection <- function(m10, m0, wls_v, fg) {
  get_pi <- function(object) {
    out <- lav_model_delta(object@Model)
    eq_basis <- lav_con_eq_basis(object@Model)
    if (!is.null(eq_basis)) {
      out <- lapply(out, function(x) x %*% eq_basis)
    }
    out
  }
  get_p_inv <- function(m_pi) {
    p <- matrix(0, ncol(m_pi[[1]]), ncol(m_pi[[1]]))
    for (g in seq_along(m_pi)) {
      p <- p + fg[g] * crossprod(m_pi[[g]], wls_v[[g]] %*% m_pi[[g]])
    }
    # invert in the 'correlation' metric (badly scaled data)
    d <- diag(p)
    d <- ifelse(d > 0, 1 / sqrt(d), 0)
    d * t(d * MASS::ginv(d * t(d * p)))
  }

  pi1 <- get_pi(m10)
  pi0 <- get_pi(m0)
  stat_idx <- lav_test_diff_stat_idx(m1 = m10, m0 = m0)
  pi0 <- lapply(seq_along(pi0), function(g) {
    pi0[[g]][stat_idx[[g]], , drop = FALSE]
  })

  list(
    m_pi = lapply(seq_along(pi1), function(g) cbind(pi1[[g]], pi0[[g]])),
    paapaap = lav_mat_bdiag(get_p_inv(pi1), -1 * get_p_inv(pi0))
  )
}

lav_test_diff_sb2001 <- function(m1, m0, test = 2) {
  # extract information from m1 and m2
  t1 <- m1@test[[1]]$stat
  r1 <- m1@test[[1]]$df
  c1 <- m1@test[[test]]$scaling.factor

  ## check for situations when scaling.factor would be NA
  if (r1 == 0) {
    ## saturated model
    c1 <- 1 # canceled out by 0 when calculating "cd"

  } else if (r1 > 0 && isTRUE(all.equal(t1, 0))) {
    ## perfect fit
    c1 <- 0 # cancels out r1 when calculating "cd"
  }

  t0 <- m0@test[[1]]$stat
  r0 <- m0@test[[1]]$df
  c0 <- m0@test[[test]]$scaling.factor

  # m = difference between the df's
  m <- r0 - r1

  # check for identical df setting
  if (m == 0L) {
    return(list(
      T.delta = (t0 - t1), scaling.factor = as.numeric(NA),
      df.delta = m
    ))
  }

  # compute c_d
  cd <- (r0 * c0 - r1 * c1) / m

  # warn if cd is negative
  if (cd < 0) {
    lav_msg_warn(gettext("scaling factor is negative"))
    cd <- as.numeric(NA)
  }

  # compute scaled difference test
  t_delta <- (t0 - t1) / cd

  list(T.delta = t_delta, scaling.factor = cd, df.delta = m)
}

lav_test_diff_sb2010 <- function(m1, m0, test = 2,
                                             h1 = FALSE) {
  ### FIXME: check if models are nested at the parameter level!!!

  # extract information from m1 and m2
  t1 <- m1@test[[1]]$stat
  r1 <- m1@test[[1]]$df
  # c1 <- m1@test[[test]]$scaling.factor
  # if (r1 == 0) { # saturated model
  #   c1 <- 1
  # }

  t0 <- m0@test[[1]]$stat
  r0 <- m0@test[[1]]$df
  c0 <- m0@test[[test]]$scaling.factor
  if (r0 == 0) { # should never happen
    c0 <- 1
  }

  # m = difference between the df's
  m <- r0 - r1

  # check for identical df setting
  if (m == 0L) {
    return(list(
      T.delta = (t0 - t1), scaling.factor = as.numeric(NA),
      df.delta = m
    ))
  }

  # generate `M10' model
  if (h1) {
    # M0 with M1 parameters
    m01 <- lav_test_diff_m10(m0, m1, test = TRUE)
    c01 <- m01@test[[test]]$scaling.factor

    # check if vcov is positive definite (new in 0.6)
    # if not, we may get negative values
    eigvals <- eigen(lavTech(m01, "information"),
      symmetric = TRUE, only.values = TRUE
    )$values
    if (any(eigvals < -1 * .Machine$double.eps^(3 / 4))) {
      lav_msg_warn(gettext(
        "information matrix of the M01 model is not positive definite."
      ))
      # "                  As a result, the scale-factor can not be computed.")
      # cd <- as.numeric(NA)
    } # else {
    # compute c_d
    # cd.01 <- (r0 * c01 - r1 * c0) / m ???
    cd <- (r0 * c0 - r1 * c01) / m
    # }
  } else {
    # M1 with M0 parameters (as in Satorra & Bentler 2010)
    m10 <- lav_test_diff_m10(m1, m0, test = TRUE)
    c10 <- m10@test[[test]]$scaling.factor

    # if m10 uses another parameterization than m0, the information matrix of
    # m10 is based on h1 (see lav_test_diff_m10()); c0 and c10 must be based
    # on the same type of information, because r0 * c0 - r1 * c10 is very
    # sensitive to small differences between c0 and c10
    if (isTRUE(attr(m10@Options, "reparameterized")) &&
      m0@test[[test]]$test %in% c("yuan.bentler", "yuan.bentler.mplus")) {
      m0_h1 <- m0
      m0_h1@Options <- lav_test_diff_h1_options(m0@Options)
      this_test <- m0@test[[test]]$test
      c0 <- lav_test_yb(lavobject = m0_h1,
                        test = this_test)[[this_test]]$scaling.factor
    }

    # check if vcov is positive definite (new in 0.6)
    # if not, we may get negative values
    eigvals <- eigen(lavTech(m10, "information"),
      symmetric = TRUE, only.values = TRUE
    )$values
    if (any(eigvals < -1 * .Machine$double.eps^(3 / 4))) {
      lav_msg_warn(gettext(
        "information matrix of the M10 model is not positive definite."
      ))
      # "                  As a result, the scale-factor can not be computed.")
      # cd <- as.numeric(NA)
    } # else {
    # compute c_d
    cd <- (r0 * c0 - r1 * c10) / m
    # }
  }

  # compute scaled difference test
  t_delta <- (t0 - t1) / cd

  list(
    T.delta = t_delta, scaling.factor = cd, df.delta = m,
    T.delta.unscaled = (t0 - t1)
  )
}

# create a new model 'm10', where we use model 'm1', but we
# inject it with the values of 'm0'
lav_test_diff_m10 <- function(m1, m0, test = FALSE) {
  # switch of verbose/se/test
  options_1 <- m1@Options
  # switch of optim.gradient check
  options_1$check.gradient <- FALSE

  # should we compute se/test statistics?
  if (!test) {
    options_1$se <- "none"
    options_1$test <- "none"
  }

  pt_m0 <- lav_pt_set_cache(m0@ParTable, m0@pta)
  pt_m1 <- lav_pt_set_cache(m1@ParTable, m1@pta)

  # `extend' PT.M1 partable to include all `fixed-to-zero parameters'
  pt_m1_full <- lav_pt_full(
    partable = pt_m1,
    free = TRUE, start = TRUE,
    strict_exo = m1@Model@conditional.x
  )
  pt_m1_extended <- lav_pt_merge(pt_m1, pt_m1_full,
    remove_duplicated = TRUE, warn = FALSE
  )

  # the data and sample statistics slots are reused: keep the order of the
  # observed variables
  pt_m1_extended <- lav_pt_keep_ov_order(pt_m1_extended, m1)

  # remove most columns
  pt_m1_extended$start <- NULL # new in 0.6-4! (otherwise, they are used)
  pt_m1_extended$est <- NULL
  pt_m1_extended$se <- NULL

  # in addition, use 'NA' for free parameters in ustart column
  free_par_idx <- which(pt_m1_extended$free > 0L)
  pt_m1_extended$ustart[free_par_idx] <- as.numeric(NA)

  # `extend' PT.M0 partable to include all `fixed-to-zero parameters'
  pt_m0_full <- lav_pt_full(
    partable = pt_m0,
    free = TRUE, start = TRUE,
    strict_exo = m1@Model@conditional.x
  )
  pt_m0_extended <- lav_pt_merge(pt_m0, pt_m0_full,
    remove_duplicated = TRUE, warn = FALSE
  )
  # remove most columns, but not 'est'
  pt_m0_extended$ustart <- NULL
  pt_m0_extended$start <- NULL
  pt_m0_extended$se <- NULL


  # FIXME:
  # - check if H0 does not contain additional parameters...

  options_1$optim.method <- "none"
  options_1$optim.force.converged <- TRUE
  options_1$baseline <- FALSE
  options_1$fit.by.level <- FALSE
  options_1$h1 <- TRUE # needed after all (yuan.benter.mplus)
  # matching the parameters by name is only correct if the two models use the
  # same parameterization; if not, find the parameter values of m1 that
  # result in the model-implied statistics of m0
  m10_start <- lav_test_diff_m10_start(
    m1 = m1, m0 = m0, pt_m0_extended = pt_m0_extended
  )
  if (is.null(m10_start$partable)) {
    options_1$start <- pt_m0_extended # new in 0.6!
  } else {
    options_1$start <- m10_start$partable
    # m10 is not evaluated at its own maximum: the hessian depends on the
    # parameterization (and may result in a negative scaling factor), but the
    # observed information based on h1 does not
    if (m10_start$reparameterized && options_1$estimator != "PML") {
      options_1 <- lav_test_diff_h1_options(options_1)
    }
  }
  m10 <- lavaan(
    model = pt_m1_extended,
    slot_options = options_1,
    slot_sample_stats = m1@SampleStats,
    slot_data = m1@Data,
    slot_cache = m1@Cache,
    verbose = FALSE
  )
  # used by lav_test_diff_sb2010() and lav_test_diff_satorra2000()
  attr(m10@Options, "reparameterized") <- m10_start$reparameterized
  attr(m10@Options, "solution") <- m10_start$solution

  m10
}

# use the h1-based observed information (instead of the hessian)
lav_test_diff_h1_options <- function(lavoptions) {
  lavoptions$observed.information <- c("h1", "h1")
  lavoptions$.observed.information.test.default <- FALSE
  lavoptions
}

# for each group: the positions of the (sample/model-implied) statistics of m1
# in the vector of statistics of m0, so that stat_m0[idx] is in the order of m1
# (the order of the observed variables may be different)
#
# returns NULL if the two models do not have the same set of statistics
lav_test_diff_stat_idx <- function(m1, m0) {
  stat_names <- function(object) {
    lapply(lav_inspect_delta_rownames(object, add_block = TRUE), function(x) {
      # y1 ~~ y2 and y2 ~~ y1 are the same statistic
      cov_idx <- grep("~~", x, fixed = TRUE)
      block <- sub("\\..*$", "", x[cov_idx])
      pair <- strsplit(sub("^b[0-9]+\\.", "", x[cov_idx]), "~~", fixed = TRUE)
      x[cov_idx] <- paste0(block, ".", vapply(pair, function(y) {
        paste(sort(y, method = "radix"), collapse = "~~")
      }, character(1L)))
      x
    })
  }
  names1 <- stat_names(m1)
  names0 <- stat_names(m0)
  if (length(names1) != length(names0)) {
    return(NULL)
  }

  out <- vector("list", length(names1))
  for (g in seq_along(names1)) {
    if (length(names1[[g]]) != length(names0[[g]]) ||
      anyDuplicated(names1[[g]]) > 0L ||
      !setequal(names1[[g]], names0[[g]])) {
      return(NULL)
    }
    out[[g]] <- match(names1[[g]], names0[[g]])
  }

  out
}

# the values of the free parameters of m1 (x), taken from the parameter table
# of m0, using the names of the parameters; NA if there is no such parameter
#
# if swap_cov = TRUE, f1 ~~ f2 and f2 ~~ f1 are the same parameter
lav_test_diff_x_by_name <- function(m1, pt_m0, swap_cov = FALSE) {
  par_key <- function(pt) {
    lhs <- pt$lhs
    rhs <- pt$rhs
    if (swap_cov) {
      swap_idx <- which(pt$op == "~~" & lhs > rhs)
      lhs[swap_idx] <- pt$rhs[swap_idx]
      rhs[swap_idx] <- pt$lhs[swap_idx]
    }
    block <- if (is.null(pt$block)) rep(1L, length(lhs)) else pt$block
    paste(lhs, pt$op, rhs, block)
  }
  pt_m1 <- m1@ParTable
  free_idx <- which(pt_m1$free > 0L)
  x <- rep(as.numeric(NA), m1@Model@nx.free)
  x[pt_m1$free[free_idx]] <-
    pt_m0$est[match(par_key(pt_m1)[free_idx], par_key(pt_m0))]
  x
}

# find the parameter values of m1 that result in the model-implied statistics
# of m0; because m0 is nested within m1, there should be an exact solution
#
# returns a list with
# - partable: a parameter table with the values in the est column; NULL if the
#   parameters can simply be matched by name, or if there is no solution
# - solution: FALSE if there is no solution
# - reparameterized: FALSE if only the order of the variables in (some of) the
#   covariances is different (f1 ~~ f2 versus f2 ~~ f1)
lav_test_diff_m10_start <- function(m1, m0, pt_m0_extended, tol = 1e-05) {
  stat_idx <- lav_test_diff_stat_idx(m1 = m1, m0 = m0)
  if (is.null(stat_idx)) {
    lav_msg_warn(gettext("the sample statistics of the two models could not be
      matched; the scaled difference test may not be correct."))
    return(list(partable = NULL, reparameterized = FALSE, solution = FALSE))
  }
  lavmodel <- m1@Model
  stat0 <- lav_model_wls_est(m0@Model)
  target <- unlist(lapply(seq_along(stat0), function(g) {
    as.numeric(stat0[[g]])[stat_idx[[g]]]
  }))
  stat_scale <- lav_test_diff_stat_scale(m1, target)

  # equality constraints of m1 (unless they are absorbed in x)
  ceq_function <- NULL
  if (!lavmodel@ceq.simple.only && !is.null(body(lavmodel@ceq.function))) {
    # no warnings (eg sqrt(-1)) for trial values
    ceq_function <- function(x) {
      suppressWarnings(as.numeric(lavmodel@ceq.function(x)))
    }
  }

  # residuals: (scaled) statistics + equality constraints
  get_resid <- function(x) {
    est <- try(unlist(lav_model_wls_est(lav_model_set_parameters(lavmodel, x))),
      silent = TRUE
    )
    if (inherits(est, "try-error")) {
      return(Inf)
    }
    out <- (est - target) / stat_scale
    if (!is.null(ceq_function)) {
      out <- c(out, ceq_function(x))
    }
    if (all(is.finite(out))) out else Inf
  }
  get_jac <- function(x) {
    lavmodel_x <- lav_model_set_parameters(lavmodel, x)
    out <- do.call(rbind, lav_model_delta(lavmodel_x))
    if (lavmodel@ceq.simple.only) {
      out <- out %*% lavmodel@ceq.simple.K
    }
    out <- out / stat_scale
    if (!is.null(ceq_function)) {
      out <- rbind(out, lav_func_jacobian_simple(func = ceq_function, x = x))
    }
    out
  }

  # 1. same names, same parameterization?
  x_name <- lav_test_diff_x_by_name(m1, pt_m0_extended)
  if (!anyNA(x_name) && max(abs(get_resid(x_name))) < tol) {
    return(list(partable = NULL, reparameterized = FALSE, solution = TRUE))
  }

  # 2. (damped) Gauss-Newton, starting from the matched values, or from the
  #    estimates of m1
  x1 <- lav_model_get_parameters(lavmodel, type = "free")
  x_name <- lav_test_diff_x_by_name(m1, pt_m0_extended, swap_cov = TRUE)
  reparameterized <- anyNA(x_name) || max(abs(get_resid(x_name))) >= tol
  x_name[is.na(x_name)] <- x1[is.na(x_name)]
  x <- NULL
  for (x_start in list(x_name, x1)) {
    x <- lav_test_diff_solve(x_start, get_resid, get_jac, tol = tol)
    if (!is.null(x)) {
      break
    }
  }
  if (is.null(x)) {
    lav_msg_warn(gettext("could not find parameter values for the less
      restricted model that result in the model-implied statistics of the
      restricted model; perhaps the models are not nested; the scaled
      difference test may not be correct."))
    return(list(partable = NULL, reparameterized = FALSE, solution = FALSE))
  }

  out <- m1@ParTable
  out$est <- lav_model_get_parameters(lav_model_set_parameters(lavmodel, x),
    type = "user"
  )
  out$start <- out$ustart <- out$se <- NULL
  list(partable = out, reparameterized = reparameterized,
       solution = TRUE)
}

# the scale of each statistic (based on the variances in 'stat', in the order
# of the statistics of 'object'), so that the size of a residual does not depend
# on the units of the observed variables
lav_test_diff_stat_scale <- function(object, stat) {
  names_list <- lav_inspect_delta_rownames(object)
  group <- rep(seq_along(names_list), lengths(names_list))
  stat_names <- unlist(names_list)
  out <- rep(1, length(stat))
  for (g in seq_along(names_list)) {
    idx <- which(group == g)
    pair <- strsplit(stat_names[idx], "~~", fixed = TRUE)
    # variances (multilevel: the sum over the levels)
    var_flag <- vapply(pair, function(y) {
      length(y) == 2L && y[1] == y[2]
    }, logical(1L))
    ov_var <- tapply(
      stat[idx][var_flag],
      vapply(pair[var_flag], "[", character(1L), 1L), sum
    )
    get_sd <- function(v) {
      value <- ov_var[match(v, names(ov_var))]
      if (is.na(value) || value <= 0) 1 else sqrt(value)
    }
    out[idx] <- vapply(pair, function(y) {
      if (length(y) == 2L) {
        get_sd(y[1]) * get_sd(y[2])
      } else {
        get_sd(sub("~.*$", "", y)) # means and slopes (thresholds: 1)
      }
    }, numeric(1L))
  }
  out
}

# solve get_resid(x) = 0 (Levenberg-Marquardt); returns NULL if there is no
# solution
lav_test_diff_solve <- function(x, get_resid, get_jac, tol = 1e-05,
                                max_iter = 200L) {
  resid <- get_resid(x)
  if (!all(is.finite(resid))) {
    return(NULL)
  }
  lambda <- 1e-04
  for (i in seq_len(max_iter)) {
    if (max(abs(resid)) < 1e-10) {
      break
    }
    jac <- get_jac(x)
    jtj <- crossprod(jac)
    grad <- drop(crossprod(jac, resid))
    d <- diag(jtj)
    d[d < .Machine$double.eps] <- 1
    improved_flag <- FALSE
    while (lambda < 1e+10) {
      step <- try(solve(jtj + diag(lambda * d, nrow = length(d)), grad,
        tol = 0
      ), silent = TRUE)
      if (!inherits(step, "try-error") && all(is.finite(step))) {
        resid_new <- get_resid(x - step)
        if (sum(resid_new^2) < sum(resid^2)) {
          improved_flag <- TRUE
          break
        }
      }
      lambda <- lambda * 10
    }
    if (!improved_flag) {
      break
    }
    x <- x - step
    resid <- resid_new
    lambda <- max(lambda / 10, 1e-12)
  }

  if (max(abs(resid)) < tol) x else NULL
}

# compute the `A' matrix: the jacobian of the constraint function a(\delta)
# (see Satorra 2000)
#
#
#
lav_test_diff_a <- function(m1, m0, method = "delta", reference = "H1") {
  # FIXME!!!!

  if (method == "exact") {
    if (reference == "H1") {
      af <- lav_test_diff_af_h1(m1 = m1, m0 = m0)
      xx <- m1@optim$x
    } else { # evaluate under H0
      lav_msg_stop(gettext("not ready yet"))
      # af <- .test_compute_partable_A_diff_h0(m1 = m1, m0 = m0)
      xx <- m0@optim$x
    }
    m_a <- try(lav_func_jacobian_complex(func = af, x = xx), silent = TRUE)
    if (inherits(m_a, "try-error")) {
      m_a <- lav_func_jacobian_simple(func = af, x = xx)
    }
  } else if (method == "delta") {
    # use a numeric approximation of `A'
    delta1_list <- lav_model_delta(m1@Model)
    delta0_list <- lav_model_delta(m0@Model)
    # the rows of delta0 must be in the same order as the rows of delta1
    # (the order of the observed variables may be different in m0 and m1)
    stat_idx <- lav_test_diff_stat_idx(m1 = m1, m0 = m0)
    if (is.null(stat_idx)) {
      lav_msg_warn(gettext("the sample statistics of the two models could not
        be matched; the scaled difference test may not be correct."))
    } else {
      delta0_list <- lapply(seq_along(delta0_list), function(g) {
        delta0_list[[g]][stat_idx[[g]], , drop = FALSE]
      })
    }
    delta1 <- do.call(rbind, delta1_list)
    delta0 <- do.call(rbind, delta0_list)

    # take into account equality constraints m0
    # note: delta has one column per non-collapsed free parameter; the basis
    # K maps it to the constrained space, so we post-multiply by K (NOT t(K))
    eq_basis_m0 <- lav_con_eq_basis(m0@Model)
    if (!is.null(eq_basis_m0)) {
      delta0 <- delta0 %*% eq_basis_m0
    }

    # take into account equality constraints m1
    eq_basis_m1 <- lav_con_eq_basis(m1@Model)
    if (!is.null(eq_basis_m1)) {
      delta1 <- delta1 %*% eq_basis_m1
    }

    # H <- solve(t(Delta1) %*% Delta1) %*% t(Delta1) %*% Delta0
    h <- MASS::ginv(delta1) %*% delta0
    m_a <- t(lav_mat_ortho_complement(h))
  }

  m_a
}


# for each parameter in H1 (m1), see if we have somehow constrained
# this parameter under H0 (m0)
#
# since we work 'under H0', we need to use the labels/constraints/def
# as they appear in H0. Unfortunately, the order of the parameters, and
# even the (p)labels may be different in the two models...
#
# Therefore, we will attempt to:
#   - change the 'order' of the 'free' column in m0, so that they map to
#     to the 'x' that we will provide from H1
#   - the plabels used in "==" constraints must be renamed, if necessary
#
lav_test_diff_af_h1 <- function(m1, m0) {
  pt_m0 <- lav_pt_set_cache(parTable(m0), m0@pta)
  pt_m1 <- lav_pt_set_cache(parTable(m1), m1@pta)

  # select .p*. parameters only
  m0_p_idx <- grep(".p", pt_m0$plabel, fixed = TRUE)
  np0 <- length(m0_p_idx)
  m1_p_idx <- grep(".p", pt_m1$plabel, fixed = TRUE)
  np1 <- length(m1_p_idx)

  # check if parameter space is the same
  if (np0 != np1) {
    lav_msg_stop(gettext(
      "unconstrained parameter set is not the same in m0 and m1"))
  }

  # split partable in 'parameter' and 'constraints' section
  pt_m0_part1 <- pt_m0[m0_p_idx, ]
  pt_m0_part2 <- pt_m0[-m0_p_idx, ]

  pt_m1_part1 <- pt_m1[m1_p_idx, ]
  pt_m1_part2 <- pt_m1[-m1_p_idx, ]

  # figure out relationship between m0 and m1
  p1_id <- lav_pt_map_id_p1_in_p2(pt_m0_part1, pt_m1_part1)
  p0_free_idx <- which(pt_m0_part1$free > 0)

  # change 'free' order in m0
  # NOTE: this only works all the free parameters in h0 are also free
  # in h1 (and if not, they will become fixed in h0)
  pt_m0_part1$free[p0_free_idx] <-
    pt_m1_part1$free[pt_m0_part1$id[p1_id][p0_free_idx]]

  # paste back
  pt_m0 <- rbind(pt_m0_part1, pt_m0_part2)
  pt_m1 <- rbind(pt_m1_part1, pt_m1_part2)

  # `extend' PT.M1 partable to include all `fixed-to-zero parameters'
  pt_m1_full <- lav_pt_full(
    partable = pt_m1,
    free = TRUE, start = TRUE,
    strict_exo = m1@Model@conditional.x
  )
  pt_m1_extended <- lav_pt_merge(pt_m1, pt_m1_full,
    remove_duplicated = TRUE, warn = FALSE
  )

  # `extend' PT.M0 partable to include all `fixed-to-zero parameters'
  pt_m0_full <- lav_pt_full(
    partable = pt_m0,
    free = TRUE, start = TRUE,
    strict_exo = m1@Model@conditional.x
  )
  pt_m0_extended <- lav_pt_merge(pt_m0, pt_m0_full,
    remove_duplicated = TRUE, warn = FALSE
  )

  p1 <- pt_m1_extended
  np1 <- length(p1$lhs)
  p0 <- pt_m0_extended
  np0 <- length(p0$lhs)

  con_function <- function() NULL
  formals(con_function) <- alist(.x. = , ... = )
  body_txt <- paste("{\nout <- numeric(0L)\n", sep = "")


  # first handle def + == constraints
  # but FIRST, remove == constraints that also appear in H1!!!

  # remove equivalent eq constraints from p0
  p0_1 <- p0

  p0_eq_idx <- which(p0$op == "==")
  p1_eq_idx <- which(p1$op == "==")
  p0_remove_idx <- integer(0L)
  if (length(p0_eq_idx) > 0L) {
    for (i in seq_along(p0_eq_idx)) {
      # e0 in p0
      e0 <- p0_eq_idx[i]
      lhs <- p0$lhs[e0]
      rhs <- p0$rhs[e0]

      # do we have an equivalent constraint in H1?
      # NOTE!! the (p)labels may differ

      # SO, we will use an 'empirical' approach: if we fill in (random)
      # values, and work out the constraint, do we get identical values?
      # if yes, constraint is equivalent, and we should NOT add it here

      if (length(p1_eq_idx) > 0) {
        # generate random parameter values
        xx1 <- rnorm(length(m1_p_idx))
        xx0 <- xx1[p1_id]

        con_h0_value <- m0@Model@ceq.function(xx0)[i]
        con_h1_values <- m1@Model@ceq.function(xx1)

        if (con_h0_value %in% con_h1_values) {
          p0_remove_idx <- c(p0_remove_idx, e0)
        }
      }
    }
  }
  if (length(p0_remove_idx) > 0L) {
    p0_1 <- p0_1[-p0_remove_idx, ]
  }

  # only for the UNIQUE equality constraints in H0, generate syntax
  defcon_txt <- lav_pt_con_ceq(p0_1, txt_only = TRUE)
  body_txt <- paste(body_txt, defcon_txt, "\n", sep = "")


  # for each parameter in p1, we 'check' is it is fixed to a constant in p0
  ncon <- length(which(p0_1$op == "=="))
  for (i in seq_len(np1)) {
    # p in p1
    lhs <- p1$lhs[i]
    op <- p1$op[i]
    rhs <- p1$rhs[i]
    group <- p1$group[i]

    # ignore '==', '<', '>' and ':=' for now
    if (op == "==" || op == ">" || op == "<" || op == ":=" ||
        op == "=p=") {
      next
    }

    # search for corresponding parameter in p0
    p0_idx <- which(p0$lhs == lhs & p0$op == op & p0$rhs == rhs &
      p0$group == group)
    if (length(p0_idx) == 0L) {
      lav_msg_stop(
        gettextf("parameter in H1 not found in H0: %s",
        paste(lhs, op, rhs, "(group = ", group, ")", sep = " ")
      ))
    }

    # 4 possibilities: p is free/fixed in p1, p is free/fixed in p0
    if (p1$free[i] == 0L) {
      if (p0$free[p0_idx] == 0L) {
        # match, nothing to do
      } else {
        lav_msg_warn(
          gettextf("fixed parameter in H1 is free in H0: %s",
          paste("\"", lhs, " ", op, " ", rhs,
            "\" (group = ", group, ")",
            sep = ""
          )
        ))
      }
    } else {
      if (p0$free[p0_idx] == 0L) {
        # match, this is a constrained parameter in H0
        ncon <- ncon + 1L
        body_txt <- paste(body_txt,
          "out[", ncon, "] = .x.[", p1$free[i], "] - ",
          p0$ustart[p0_idx], "\n",
          sep = ""
        )
        next
      } else {
        # match, nothing to do
      }
    }
  }


  # wrap function
  body_txt <- paste(body_txt, "return(out)\n}\n", sep = "")
  body(con_function) <- parse(file = "", text = body_txt)

  con_function
}
