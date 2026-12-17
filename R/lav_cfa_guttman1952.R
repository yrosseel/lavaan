# the 'multiple group' method (MGM) as described in Guttman, 1952
#
# Guttman, L. (1952). Multiple group methods for common-factor analysis,
# their basis, computation, and interpretation. Psychometrika, 17(2) 209--222
#
# YR 02 Feb 2023: - first version in lavaan, using quadprog (no std.lv yet)
# YR 19 Jul 2026: - rewrite:
#                   * the constrained LS problem is separable under simple
#                     structure, so the quadprog dependency is replaced by an
#                     exact closed-form solve (the normalized factor structure
#                     coefficients, averaged within equality classes)
#                   * multiple groups, including cross-group equality
#                     constraints among the loadings (measurement invariance)
#                   * optional second stage (shared with the IV/JS
#                     estimators) for all variances/covariances, enabling
#                     correlated residuals
#                   * mean structure (via the joint WLS mean solve)
# YR 20 Jul 2026: - std.lv = TRUE (and, more generally, factors scaled by a
#                   fixed variance or a fixed nonzero loading): the machinery
#                   runs in a provisional marker = 1 metric, and the factors
#                   are rescaled afterwards (which leaves the implied
#                   covariance matrix untouched)
#                 - restrictions on PSI beyond scale identification (fixed
#                   factor covariances, equality ties): the restricted PSI
#                   model is re-fitted to the unrestricted stage-1 estimates
#                   by (multiple-group) ML, in the spirit of the SAM
#                   structural step

# YR 16 Dec 2026: - signed sum scores: indicators that correlate negatively
#                   with the other indicators of their factor (reverse-keyed
#                   items) are reflected before the sum scores are formed,
#                   and their loadings are reflected back afterwards; the
#                   estimates are now equivariant under reflection
#                 - equality constraints among loadings of DIFFERENT
#                   factors (eg longitudinal invariance), if these factors
#                   are scaled by a fixed loading: the tied loadings are
#                   averaged in the final metric
#                 - factors with fixed loadings only (growth factors): no
#                   first stage is needed for them; their (co)variances are
#                   estimated in the second stage, given the loadings
#                 - second-order factors: the first stage is applied again,
#                   one level up, to the (saturated) covariance matrix of
#                   the first-order factors

# signs for the sum scores: +1, or -1 for an indicator that is reflected.
# Per factor, the signs of its (cross-loading free) indicators are those of
# the first eigenvector of their correlation matrix (without the diagonal),
# oriented so that the scaling indicator is not reflected. With all
# correlations positive, all signs are +1 (Perron-Frobenius), and nothing
# changes.
lav_cfa_mgm_signs <- function(s, m_b, marker_idx = NULL,
                              cross_idx = integer(0L)) {
  nvar <- ncol(s)
  d <- rep(1, nvar)
  s_diag <- diag(s)
  for (f in seq_len(ncol(m_b))) {
    idx <- setdiff(which(m_b[, f] != 0), cross_idx)
    n <- length(idx)
    if (n < 2L || any(!is.finite(s_diag[idx])) || any(s_diag[idx] <= 0)) {
      next
    }
    r <- s[idx, idx, drop = FALSE] / sqrt(tcrossprod(s_diag[idx]))
    diag(r) <- 0
    if (all(r >= 0)) {
      next
    }
    if (n == 2L) {
      v <- c(1, if (r[1L, 2L] < 0) -1 else 1)
    } else {
      v <- sign(r[, which.max(colSums(abs(r)))])
      v[v == 0] <- 1
      for (it in seq_len(50L)) {
        v_new <- drop(r %*% v)
        v_norm <- sqrt(sum(v_new * v_new))
        if (!is.finite(v_norm) || v_norm == 0) {
          v <- rep(1, n)
          break
        }
        v <- v_new / v_norm
      }
      v <- ifelse(v < 0, -1, 1)
    }
    m_pos <- if (is.null(marker_idx)) NA_integer_ else match(marker_idx[f], idx)
    if (!is.na(m_pos)) {
      v <- v * v[m_pos]
    } else if (sum(v) < 0) {
      v <- -v
    }
    d[idx] <- v
  }
  d
}

# per-block MGM ingredients: given the sample covariance matrix 's', the
# 0/1 pattern matrix 'm_b' (nvar x nfac) and the residual variances 'theta',
# compute the reduced covariance matrix (SminTheta), the normalized
# sum-score correlation matrix (phi) and the normalized factor structure
# matrix (ys_cor, nfac x nvar)
lav_cfa_mgm_block <- function(s, m_b, theta,
                              theta_bounds = FALSE,
                              force_pd = FALSE,
                              nobs = 20L,
                              force_pd_shrink = NULL) {
  # force_pd_shrink: externally supplied shrinkage factor for the pd
  # correction (used by the pooled multigroup solve, where a JOINT factor
  # -- computed from the smallest root and the smallest group size over
  # all groups -- keeps the tied loadings comparable across groups);
  # NA means "no shrinkage needed"
  nvar <- ncol(s)

  # do we first 'clip' the theta values so they are within standard bounds?
  # (Question: do we need the 0.01 and 0.99 multipliers?)
  diag_s <- diag(s)
  if (theta_bounds) {
    # lower bound
    lower_bound <- diag_s * 0 # * 0.01
    too_small_idx <- which(theta < lower_bound)
    if (length(too_small_idx) > 0L) {
      theta[too_small_idx] <- lower_bound[too_small_idx]
    }

    # upper bound
    upper_bound <- diag_s * 1 # * 0.99
    too_large_idx <- which(theta > upper_bound)
    if (length(too_large_idx) > 0L) {
      theta[too_large_idx] <- upper_bound[too_large_idx]
    }
  }

  # compute SminTheta: S where we replace diagonal with 'communalities'
  diag_theta <- diag(theta, nvar)
  s_min_theta <- s - diag_theta
  if (force_pd && !is.null(force_pd_shrink)) {
    if (!is.na(force_pd_shrink)) {
      s_min_theta <- s - force_pd_shrink * diag_theta
    } # else: no shrinkage needed
  } else if (force_pd) {
    lambda <- try(lav_mat_sym_diff_smallest_root(s, diag_theta),
      silent = TRUE
    )
    if (inherits(lambda, "try-error")) {
      lav_msg_warn(gettext("failed to compute lambda"))
      s_min_theta <- s - diag_theta # and hope for the best
    } else {
      cutoff <- 1 + 1 / (nobs - 1)
      if (lambda < cutoff) {
        lambda_star <- lambda - 1 / (nobs - 1)
        s_min_theta <- s - lambda_star * diag_theta
      } else {
        s_min_theta <- s - diag_theta
      }
    }
  } else {
    # at least we force the diagonal elements of SminTheta to be nonnegative
    lower_bound <- diag_s * 0.001
    too_small_idx <- which(diag(s_min_theta) < lower_bound)
    if (length(too_small_idx) > 0L) {
      diag(s_min_theta)[too_small_idx] <- lower_bound[too_small_idx]
    }
  }

  # compute covariances among 1) (corrected) variables, and
  #                           2) (corrected) sum-scores
  ys_cov <- s_min_theta %*% m_b

  # compute covariance matrix of corrected sum-scores
  # SS.COV <- t(B) %*% SminTheta %*% B
  ss_cov <- crossprod(m_b, ys_cov)

  # scaling factors
  # D.inv.sqrt <- diag(1/sqrt(diag(SS.COV)))
  d_inv_sqrt <- 1 / sqrt(diag(ss_cov))

  # factor correlation matrix
  # PHI <- D.inv.sqrt %*% SS.COV %*% D.inv.sqrt
  phi <- t(ss_cov * d_inv_sqrt) * d_inv_sqrt

  # factor *structure* matrix
  # (covariances corrected Y & corrected normalized sum-scores)
  # YS.COR <- YS.COV %*% D.inv.sqrt
  ys_cor <- t(ys_cov) * d_inv_sqrt # transposed!

  list(
    theta = theta, s_min_theta = s_min_theta,
    phi = phi, ys_cor = ys_cor, d_inv_sqrt = d_inv_sqrt
  )
}

# 'purge' the residual covariances from the sample covariance matrix:
# for each residual-covariance pair (i, j), the common-factor part
# lambda_i lambda_j psi is identified by the tetrad ratio
#
#    s_ia * s_jb / s_ab
#
# with (a, b) clean anchor cells: for a within-factor pair both anchors
# come from the same factor (minus i, j); for a between-factor pair the
# anchor a is taken from j's factor and b from i's factor (so that the
# ratio identifies lambda_i lambda_j psi_fg). The purged matrix S0 equals
# S with each contaminated cell replaced by (the average of) these ratios
# -- i.e., S minus the residual covariances -- so that the row sums, the
# sum-score covariances and the Spearman tetrads downstream are all clean.
# Fixed (nonzero) residual covariances are subtracted directly.
#
# fac_of: for each observed variable, the (single) factor it loads on
#         (NA if none); pairs: data.frame(i, j, value) with value = NA
#         for a free residual covariance; contam: symmetric logical
#         matrix flagging all contaminated cells
lav_cfa_mgm_purge <- function(s, fac_of, pairs, contam,
                              return_anchors = FALSE) {
  s0 <- s
  failed <- integer(0L) # rows of 'pairs' without any clean anchor pair
  anchors <- vector("list", nrow(pairs)) # per pair: 2 x K anchor cells
  for (r in seq_len(nrow(pairs))) {
    i <- pairs$i[r]
    j <- pairs$j[r]
    val <- pairs$value[r]
    if (!is.na(val)) {
      s0[i, j] <- s0[j, i] <- s[i, j] - val
      next
    }
    fi <- fac_of[i]
    fj <- fac_of[j]
    if (is.na(fi) || is.na(fj)) {
      # e.g., a cross-loading indicator: no single-factor tetrad ratio
      failed <- c(failed, r)
      next
    }
    # admissible ordered anchor pairs (a, b): writing the tetrad ratio in
    # terms of the model, s_ia s_jb / s_ab = lambda_i lambda_j
    # psi[fi, g_a] psi[fj, g_b] / psi[g_a, g_b], which reduces to
    # lambda_i lambda_j psi[fi, fj] iff
    #  - within-factor pair (fi == fj): at least one anchor loads on fi
    #  - between-factor pair: both anchors load on fi or fj, except the
    #    orientation (g_a, g_b) = (fi, fj)
    cand <- setdiff(seq_along(fac_of), c(i, j))
    vals <- numeric(0L)
    aa_used <- integer(0L)
    bb_used <- integer(0L)
    for (a in cand) {
      ga <- fac_of[a]
      if (is.na(ga)) {
        next
      }
      for (b in cand) {
        if (a == b) {
          next
        }
        gb <- fac_of[b]
        if (is.na(gb)) {
          next
        }
        if (fi == fj) {
          if (ga != fi && gb != fi) {
            next
          }
        } else {
          if (!(ga %in% c(fi, fj)) || !(gb %in% c(fi, fj)) ||
              (ga == fi && gb == fj)) {
            next
          }
        }
        if (contam[i, a] || contam[j, b] || contam[a, b]) {
          next
        }
        vals <- c(vals, s[i, a] * s[j, b] / s[a, b])
        aa_used <- c(aa_used, a)
        bb_used <- c(bb_used, b)
      }
    }
    if (length(vals) == 0L) {
      failed <- c(failed, r)
      next
    }
    s0[i, j] <- s0[j, i] <- mean(vals)
    anchors[[r]] <- rbind(aa_used, bb_used)
  }
  attr(s0, "failed") <- failed
  if (return_anchors) {
    attr(s0, "anchors") <- anchors
  }
  s0
}

# the ML/Bartlett mapping function for PSI: given LAMBDA (marker metric),
# the residual variances and the reduced covariance matrix
lav_cfa_mgm_psi_mapping <- function(lambda, theta, s_min_theta) {
  nvar <- nrow(lambda)
  ti <- 1 / theta
  zero_theta_idx <- which(abs(theta) < 0.01) # be conservative
  if (length(zero_theta_idx) > 0L) {
    ti[zero_theta_idx] <- 1
  }

  # ML mapping function
  m <- solve(t(lambda) %*% diag(ti, nvar) %*% lambda) %*%
    t(lambda) %*% diag(ti, nvar)
  m %*% s_min_theta %*% t(m)
}

# fit a RESTRICTED PSI model to the unrestricted (saturated) stage-1
# estimates: minimize
#
#    sum_b w_b * ( log|Psi_b(x)| + tr(Psi_b(x)^{-1} V_b) )
#
# over the free psi parameters, holding the fixed cells at their pinned
# values -- the same discrepancy the SAM structural step minimizes when it
# fits the structural model to the estimated factor covariance matrix.
# This is needed whenever PSI is restricted beyond scale identification
# (fixed factor covariances, equality ties, fixed variances that the
# factor rescaling could not absorb), because then neither the sum-score
# nor the Bartlett/ML mapping gives the restricted PSI in closed form.
#
# veta: per block, the saturated stage-1 PSI estimate (V_b)
# id:   per block, an nfac x nfac integer matrix: 0 for a fixed cell,
#       otherwise the (1-based) position in the parameter vector; ties
#       (within or across blocks) simply share the same position
# pin:  per block, the fixed values (only the id == 0 cells are used)
# w:    per block, the relative (sample-size) weight
# x0:   starting values (the projection of the V_b onto the free cells)
lav_cfa_mgm_psi_fit <- function(veta = NULL, id = NULL, pin = NULL,
                                w = NULL, x0 = NULL) {
  nb <- length(veta)
  build <- function(x, b) {
    psi <- pin[[b]]
    idx <- which(id[[b]] > 0L)
    psi[idx] <- x[id[[b]][idx]]
    psi
  }
  objective <- function(x) {
    val <- 0
    for (b in seq_len(nb)) {
      ch <- try(chol(build(x, b)), silent = TRUE)
      if (inherits(ch, "try-error")) {
        return(1e+14) # outside the positive-definite region
      }
      val <- val + w[b] *
        (2 * sum(log(diag(ch))) + sum(chol2inv(ch) * veta[[b]]))
    }
    val
  }

  # the starting values must be admissible (every PSI positive definite);
  # if the pinned cells make the projection indefinite, shrink the free
  # off-diagonal cells towards zero
  offdiag_par <- rep(TRUE, length(x0))
  for (b in seq_len(nb)) {
    diag_ids <- diag(id[[b]])
    offdiag_par[diag_ids[diag_ids > 0L]] <- FALSE
  }
  x_start <- x0
  ok <- FALSE
  for (i in seq_len(60L)) {
    if (objective(x_start) < 1e+14) {
      ok <- TRUE
      break
    }
    x_start[offdiag_par] <- x_start[offdiag_par] * 0.8
  }
  if (!ok) {
    lav_msg_warn(gettext(
      "unable to find admissible starting values for the restricted PSI
       fit; the free factor (co)variances are left at their unrestricted
       values"))
    return(x0)
  }

  out <- nlminb(
    start = x_start, objective = objective,
    control = list(iter.max = 500L)
  )
  if (out$convergence != 0L) {
    lav_msg_warn(gettext(
      "the restricted PSI fit did not converge; the factor (co)variance
       estimates may be inaccurate"))
  }

  # polish with a few Newton steps (analytic gradient and Hessian): the
  # nlminb solution can carry a gradient of ~1e-6, which is enough to
  # bias a numerical Jacobian of this map -- and the analytic delta
  # method differentiates the exact optimum
  x <- out$par
  npar <- length(x)
  fx <- objective(x)
  for (iter in seq_len(10L)) {
    grad <- numeric(npar)
    ok <- TRUE
    for (b in seq_len(nb)) {
      psi <- build(x, b)
      ch <- try(chol(psi), silent = TRUE)
      if (inherits(ch, "try-error")) {
        ok <- FALSE
        break
      }
      pinv <- chol2inv(ch)
      gmat <- pinv - pinv %*% veta[[b]] %*% pinv
      for (k in seq_len(npar)) {
        ek <- id[[b]] == k
        if (any(ek)) {
          grad[k] <- grad[k] + w[b] * sum(gmat[ek])
        }
      }
    }
    if (!ok || max(abs(grad)) < 1e-12) {
      break
    }
    hess <- lav_cfa_mgm_psi_fit_hessian(x = x, veta = veta, id = id,
                                        pin = pin, w = w)
    step <- try(solve(hess, grad), silent = TRUE)
    if (inherits(step, "try-error")) {
      break
    }
    x_new <- x - step
    f_new <- objective(x_new)
    if (!is.finite(f_new) || f_new > fx + 1e-10) {
      break
    }
    x <- x_new
    fx <- f_new
  }
  x
}

# analytic Hessian of the restricted-PSI ML discrepancy (used by the
# Newton polish above and by the implicit-function-theorem derivative
# of the fit)
lav_cfa_mgm_psi_fit_hessian <- function(x = NULL, veta = NULL, id = NULL,
                                        pin = NULL, w = NULL) {
  npar <- length(x)
  nb <- length(veta)
  hess <- matrix(0, npar, npar)
  for (b in seq_len(nb)) {
    psi <- pin[[b]]
    idx <- which(id[[b]] > 0L)
    psi[idx] <- x[id[[b]][idx]]
    pinv <- chol2inv(chol(psi))
    pvp <- pinv %*% veta[[b]] %*% pinv
    nfac <- nrow(psi)
    for (k in seq_len(npar)) {
      ekm <- matrix(0, nfac, nfac)
      ekm[id[[b]] == k] <- 1
      if (all(ekm == 0)) {
        next
      }
      for (l in seq_len(k)) {
        elm <- matrix(0, nfac, nfac)
        elm[id[[b]] == l] <- 1
        if (all(elm == 0)) {
          next
        }
        dg_mat <- -pinv %*% elm %*% pinv +
          pinv %*% elm %*% pvp + pvp %*% elm %*% pinv
        hh <- w[b] * sum(dg_mat * ekm)
        hess[k, l] <- hess[k, l] + hh
        if (k != l) {
          hess[l, k] <- hess[l, k] + hh
        }
      }
    }
  }
  hess
}

# stage 1 for a block WITH cross-loadings.
#
# The sum-score composites lose none of the loading information: at the
# population the unconstrained MGM solution equals Lambda* = Lambda G for
# some nonsingular k x k mixing G (G = Psi A' (A Psi A')^-1 with
# A = X'Lambda; G is diagonal only under simple structure). The mixing is
# recovered from the model's own zero pattern:
#
# (1) rotation-to-pattern: column h_f of H is the least-squares null
#     vector of the CLEAN zero rows of Lambda* (indicators without
#     cross-loadings that have a specified zero on factor f), scaled so
#     that the marker row gives 1; Lambda = Lambda* H. A wrong
#     communality for a cross-loading indicator perturbs only its OWN
#     row of Lambda* (the perturbation of SminTheta is diagonal), so the
#     clean rows -- and hence H -- do not depend on it.
# (2) PSI from the Bartlett/ML mapping over the clean rows only.
# (3) each cross-loading row is re-estimated against sum scores that
#     EXCLUDE the cross-loading indicators:
#        cov(y_i, t_masked) = lambda_i' Psi (X_masked' Lambda)'
#     which contains no theta_i (y_i is not in its own composites) and
#     is linear in lambda_i: a small exact/LS solve per row.
# (4) theta_i of a cross-loading indicator from the model identity
#     s_ii - lambda_i' Psi lambda_i.
#
# All steps are closed-form; with exact input moments the true values
# are recovered exactly.
lav_cfa_mgm_cross_block <- function(blk, m_b, marker_idx, s_use, theta,
                                    cross_idx,
                                    failed_vars = integer(0L)) {
  nvar <- nrow(m_b)
  nfac <- ncol(m_b)
  clean <- setdiff(seq_len(nvar), cross_idx)
  # rows touching an unpurged residual covariance are not usable as
  # zero references (their Lambda* rows are contaminated)
  zclean <- setdiff(clean, failed_vars)

  # (1) unconstrained solution (any column scaling; absorbed by H)
  lstar <- t(solve(blk$phi, blk$ys_cor))

  hmat <- matrix(0, nfac, nfac)
  for (f in seq_len(nfac)) {
    zrows <- intersect(which(m_b[, f] == 0L), zclean)
    if (length(zrows) < nfac - 1L) {
      lav_msg_stop(gettext(
        "unable to identify the factors from the zero pattern: the
         rotation step needs, for every factor, at least (nfac - 1)
         indicators without cross-loadings that do not load on it"))
    }
    zf <- lstar[zrows, , drop = FALSE]
    mrow <- lstar[marker_idx[f], ]
    kkt <- rbind(cbind(crossprod(zf), mrow), c(mrow, 0))
    sol <- try(solve(kkt, c(numeric(nfac), 1)), silent = TRUE)
    if (inherits(sol, "try-error")) {
      lav_msg_stop(gettext(
        "the rotation-to-pattern step failed (singular system); the
         zero pattern may not identify the factors"))
    }
    hmat[, f] <- sol[seq_len(nfac)]
  }
  lambda <- (lstar %*% hmat) * m_b # zero the off-pattern LS noise

  # (2) PSI from the clean part
  psi <- lav_cfa_mgm_psi_mapping(
    lambda = lambda[clean, , drop = FALSE], theta = theta[clean],
    s_min_theta = blk$s_min_theta[clean, clean, drop = FALSE]
  )

  # (3) cross-loading rows from masked composites
  x_masked <- m_b
  x_masked[cross_idx, ] <- 0
  if (length(failed_vars) > 0L) {
    x_masked[failed_vars, ] <- 0 # unpurged cells stay out of the sums
  }
  bmat <- psi %*% t(crossprod(x_masked, lambda))
  for (i in cross_idx) {
    fidx <- which(m_b[i, ] == 1L)
    ci <- drop(s_use[i, , drop = FALSE] %*% x_masked)
    bi <- bmat[fidx, , drop = FALSE]
    lam_i <- try(solve(tcrossprod(bi), bi %*% ci), silent = TRUE)
    if (inherits(lam_i, "try-error")) {
      lav_msg_stop(gettext(
        "unable to estimate the loadings of a cross-loading indicator
         (singular masked composite system)"))
    }
    lambda[i, ] <- 0
    lambda[i, fidx] <- lam_i
  }

  # (4) residual variances of the cross-loading indicators
  for (i in cross_idx) {
    theta[i] <- s_use[i, i] -
      drop(lambda[i, , drop = FALSE] %*% psi %*% lambda[i, ])
  }

  list(lambda = lambda, psi = psi, theta = theta)
}

lav_cfa_guttman1952 <- function(s,
                                marker_idx = NULL,
                                lambda_nonzero_idx = NULL,
                                theta = NULL, # vector!
                                theta_bounds = FALSE,
                                force_pd = FALSE,
                                zero_after_efa = FALSE,
                                quadprog = FALSE,
                                psi_mapping = FALSE,
                                nobs = 20L) { # for cutoff
  # dimensions
  nvar <- ncol(s)
  nfac <- length(marker_idx)
  stopifnot(length(theta) == nvar)

  # overview of lambda structure
  m_b <- matrix(0, nvar, nfac)
  lambda_marker_idx <- (seq_len(nfac) - 1L) * nvar + marker_idx
  m_b[lambda_marker_idx] <- 1L
  m_b[lambda_nonzero_idx] <- 1L

  # this method does not support crossloadings!
  if (any(rowSums(m_b) > 1)) {
    lav_msg_stop(gettext("the guttman1952 procedure does not support ",
                       "crossloadings; consider fabin or bentler1982 instead"))
  }

  # if we wish to keep SminTheta PD, we must keep theta within bounds
  if (force_pd) {
    theta_bounds <- TRUE
  }
  if (psi_mapping) {
    theta_bounds <- TRUE
    force_pd <- TRUE
  }

  blk <- lav_cfa_mgm_block(
    s = s, m_b = m_b, theta = theta,
    theta_bounds = theta_bounds, force_pd = force_pd, nobs = nobs
  )
  theta <- blk$theta
  s_min_theta <- blk$s_min_theta
  phi <- blk$phi
  ys_cor <- blk$ys_cor

  if (zero_after_efa) {
    # we initially assume a saturated LAMBDA (like EFA)
    # then, we just fix the zero-elements to zero

    mm_lambda <- t(solve(phi, ys_cor)) # = unconstrained EFA version
    # force zeroes
    mm_lambda <- mm_lambda * m_b
  } else if (quadprog) {
    # constrained version: only the pattern (nonzero) cells are free, the
    # others are fixed to zero. Under simple structure this quadratic
    # program is separable per variable, and (because the normalized
    # sum-score correlation matrix has a unit diagonal) the solution for
    # each pattern cell is simply its normalized structure coefficient --
    # no quadratic-program solver is needed.
    # (historically this branch was solved with quadprog::solve.QP; the
    # closed form gives the identical solution)
    phi <- cov2cor(lav_mat_sym_force_pd(phi, tol = 1e-04)) # (kept: psi
    #                                     below is computed from this phi)
    mm_lambda <- t(ys_cor) * m_b
  } else {
    # default, if no (in)equality constraints
    mm_lambda <- t(solve(phi, ys_cor)) # = unconstrained EFA version
    #YS.COR0 <- YS.COR
    #YS.COR0[t(B) != 1] <- 0
    #LAMBDA <- t(YS.COR0)
  }

  # rescale LAMBDA, so that 'marker' indicator == 1
  marker_lambda <- mm_lambda[lambda_marker_idx]
  lambda_1 <- t(t(mm_lambda) * (1 / marker_lambda))

  # rescale PHI, covariance metric
  psi <- t(phi * marker_lambda) * marker_lambda

  # redo psi using ML mapping function?
  if (psi_mapping) {
    psi <- lav_cfa_mgm_psi_mapping(
      lambda = lambda_1, theta = theta,
      s_min_theta = s_min_theta
    )
  }

  list(lambda = lambda_1, theta = theta, psi = psi)
}

# internal function to be used inside lav_optim_noniter
# return 'x', the estimated vector of free parameters
lav_cfa_guttman1952_internal <- function(lavobject = NULL, # convenience
                                         # internal slot
                                         lavmodel = NULL,
                                         lavsamplestats = NULL,
                                         lavpartable = NULL,
                                         lavdata = NULL,
                                         lavh1 = NULL,
                                         lavoptions = NULL,
                                         theta_bounds = TRUE,
                                         force_pd = TRUE,
                                         zero_after_efa = FALSE,
                                         quadprog = FALSE,
                                         psi_mapping = TRUE,
                                         mgm_varcov = NULL) {
  lavpta <- NULL
  if (!is.null(lavobject)) {
    stopifnot(inherits(lavobject, "lavaan"))

    # extract slots
    lavmodel <- lavobject@Model
    lavsamplestats <- lavobject@SampleStats
    lavpartable <- lav_pt_set_cache(lavobject@ParTable, lavobject@pta)
    lavpta <- lavobject@pta
    lavdata <- lavobject@Data
    lavh1 <- lavobject@h1
    lavoptions <- lavobject@Options
  }
  if (is.null(lavpta)) {
    lavpta <- lav_pt_attributes(lavpartable)
    lavpartable <- lav_pt_set_cache(lavpartable, lavpta)
  }

  # options; NOTE: read with [[ ]] -- $ would partially match
  ea <- lavoptions$estimator.args
  if (missing(zero_after_efa) && !is.null(ea[["zero_after_efa"]])) {
    zero_after_efa <- ea[["zero_after_efa"]]
  }
  if (missing(psi_mapping) && !is.null(ea[["psi_mapping"]])) {
    psi_mapping <- ea[["psi_mapping"]]
  }
  if (missing(quadprog) && !is.null(ea[["quadprog"]])) {
    quadprog <- ea[["quadprog"]]
  }
  if (is.null(mgm_varcov)) {
    mgm_varcov <- ea[["mgm_varcov"]]
    if (is.null(mgm_varcov)) {
      mgm_varcov <- ea[["mgm_varcov"]]
    }
    if (is.null(mgm_varcov)) {
      mgm_varcov <- "default"
    }
  }
  mgm_varcov <- toupper(mgm_varcov)
  # signed sum scores (reflect reverse-keyed indicators)?
  mgm_signed <- ea[["mgm_signed"]]
  if (is.null(mgm_signed)) {
    mgm_signed <- TRUE
  }

  # no structural part!
  if (any(lavpartable$op == "~")) {
    lav_msg_stop(gettext(
      "the MGM (guttman1952) estimator is only available for CFA models"))
  }
  # only simple (a == b) equality constraints are supported (those are
  # absorbed by ceq.simple = TRUE; anything left over is more general)
  if (length(lavmodel@ceq.linear.idx) > 0L ||
      length(lavmodel@ceq.nonlinear.idx) > 0L) {
    lav_msg_stop(gettext(
      "the MGM (guttman1952) estimator only supports simple (a == b)
       equality constraints"))
  }

  nblocks <- lav_pt_nblocks(lavpartable)
  pt_block <- if (!is.null(lavpartable$block)) {
    lavpartable$block
  } else {
    rep(1L, length(lavpartable$op))
  }

  # ------------------------------------------------------------------
  # the structure of the measurement model, per block:
  #  - higher-order factors (factors measured by other factors): only
  #    second-order factors are supported, and a first-order factor can be
  #    an indicator of a single second-order factor only
  #  - factors with fixed loadings only (at least two fixed nonzero
  #    loadings, no free loadings; eg growth factors): they need no first
  #    stage; their (co)variances are estimated in the second stage
  #  - the remaining (first-order) factors go through the first stage,
  #    together with the observed indicators that do not belong to a
  #    first-order factor with fixed loadings only
  # ------------------------------------------------------------------
  struct <- vector("list", nblocks)
  for (b in seq_len(nblocks)) {
    ov_all <- lavpta$vnames$ov[[b]]
    lv_all <- lavpta$vnames$lv.regular[[b]]
    lrow <- which(lavpartable$op == "=~" & pt_block == b)
    l_lhs <- lavpartable$lhs[lrow]
    l_rhs <- lavpartable$rhs[lrow]
    l_free <- lavpartable$free[lrow] > 0L
    l_fix <- !l_free & !is.na(lavpartable$ustart[lrow]) &
      lavpartable$ustart[lrow] != 0
    lat_ind <- l_rhs %in% lv_all
    ho_names <- unique(l_lhs[lat_ind])
    child <- l_rhs[lat_ind]
    if (length(ho_names) > 0L) {
      if (any(l_lhs[!lat_ind] %in% ho_names)) {
        lav_msg_stop(gettext(
          "the MGM (guttman1952) estimator does not support factors that
           are measured by both observed and latent indicators"))
      }
      if (any(child %in% ho_names)) {
        lav_msg_stop(gettext(
          "the MGM (guttman1952) estimator supports second-order factors
           only (no third-order factors)"))
      }
    }
    fixed_only <- vapply(lv_all, function(fn) {
      !any(l_free[l_lhs == fn]) && sum(l_fix[l_lhs == fn]) >= 2L
    }, logical(1L))
    fo_names <- lv_all[fixed_only]
    if (anyDuplicated(l_rhs[lat_ind & !l_lhs %in% fo_names])) {
      lav_msg_stop(gettext(
        "the MGM (guttman1952) estimator requires that a first-order
         factor is an indicator of a single second-order factor only
         (unless the second-order factors have fixed loadings only)"))
    }
    ho_fixed <- intersect(ho_names, fo_names)
    ho_est <- setdiff(ho_names, fo_names)
    fo_first <- setdiff(fo_names, ho_names)
    if (length(ho_fixed) > 0L && length(ho_est) > 0L) {
      lav_msg_stop(gettext(
        "the MGM (guttman1952) estimator does not support a mixture of
         second-order factors with free loadings and second-order factors
         with fixed loadings only"))
    }
    lv_sub <- setdiff(lv_all, c(ho_names, fo_first))
    fo_ind <- unique(l_rhs[l_lhs %in% fo_first])
    if (any(l_rhs[l_lhs %in% lv_sub] %in% fo_ind) || any(child %in% fo_first)) {
      lav_msg_stop(gettext(
        "the MGM (guttman1952) estimator requires that the indicators of a
         factor with fixed loadings only do not load on other factors, and
         that such a factor is not an indicator of a second-order factor"))
    }
    struct[[b]] <- list(
      ov_sub = ov_all[!ov_all %in% fo_ind], lv_sub = lv_sub,
      ho_est = ho_est, ho_fixed = ho_fixed, fo_first = fo_first,
      child = child
    )
  }
  ho_flag <- any(vapply(struct, function(st) {
    length(st$ho_est) + length(st$ho_fixed) > 0L
  }, logical(1L)))
  fo_flag <- any(vapply(struct, function(st) {
    length(st$fo_first) > 0L
  }, logical(1L)))
  n_est <- vapply(struct, function(st) length(st$lv_sub), integer(1L))
  if (any(n_est == 0L) && !all(n_est == 0L)) {
    lav_msg_stop(gettext(
      "the MGM (guttman1952) estimator requires that either all groups or
       none of the groups contain factors with free loadings"))
  }
  # a BETA matrix that does not stem from second-order factors?
  if (!is.null(lavmodel@GLIST$beta) && !ho_flag) {
    lav_msg_stop(gettext(
      "the MGM (guttman1952) estimator is not available for models that
       require a BETA matrix"))
  }

  # no first stage at all: either no common factors (e.g., the
  # baseline/independence model that accompanies the Browne residual test
  # statistics), or factors with fixed loadings only (e.g., a growth
  # model); estimate all free variances/covariances (and means) directly
  # with the same second-stage machinery the estimator uses for its
  # undirected block (given the loadings, the implied covariance matrix is
  # linear in the free cells; without loadings, ULS is exact)
  if (all(n_est == 0L)) {
    early_method <- "ULS"
    if (any(lavpartable$op == "=~")) {
      early_method <- mgm_varcov
      if (early_method %in% c("DEFAULT", "NONE")) {
        early_method <- "RLS"
      }
    }
    x <- lav_model_get_parameters(lavmodel)
    implied <- if (!is.null(lavh1$implied$cov)) {
      lavh1$implied
    } else {
      list(cov = lavsamplestats@cov, mean = lavsamplestats@mean)
    }
    free_undirected_idx <- unique(lavpartable$free[lavpartable$op == "~~" &
      lavpartable$free > 0L])
    if (length(free_undirected_idx) > 0L) {
      lavmodel_tmp <- lav_model_set_parameters(lavmodel = lavmodel, x = x)
      delta_list <- lav_sem_miiv_delta(lavmodel_tmp)
      for (b in seq_len(nblocks)) {
        fu_b <- unique(lavpartable$free[lavpartable$op == "~~" &
          lavpartable$free > 0L & pt_block == b])
        fu_b <- fu_b[fu_b %in% free_undirected_idx]
        if (length(fu_b) == 0L) {
          next
        }
        tb <- lav_sem_miiv_varcov_block(
          b = b, fu = fu_b, delta_b = delta_list[[b]],
          implied = implied, lavmodel = lavmodel, x = x,
          iv_varcov_method = early_method, return_h = FALSE
        )
        x[fu_b] <- as.numeric(tb)
      }
    }
    if (lavmodel@meanstructure) {
      free_mean_idx <- unique(lavpartable$free[lavpartable$op == "~1" &
        lavpartable$free > 0L])
      if (length(free_mean_idx) > 0L) {
        x[free_mean_idx] <- lav_sem_miiv_mean_wls(
          lavmodel = lavmodel, lavsamplestats = lavsamplestats, x = x,
          free_mean_idx = free_mean_idx,
          sample_mean = implied$mean
        )
      }
    }
    return(x)
  }

  # ------------------------------------------------------------------
  # collect the per-block ingredients
  # ------------------------------------------------------------------
  block_info <- vector("list", nblocks)
  cells <- NULL # all pattern (nonzero) lambda cells, over all blocks
  res_cov_flag <- FALSE
  # the signs of the sum scores are determined from the pooled covariance
  # matrix if all blocks contain the same observed variables (so that tied
  # loadings are reflected in the same way in all groups)
  s_pool <- NULL
  if (mgm_signed && nblocks > 1L && all(vapply(seq_len(nblocks), function(b) {
    identical(lavpta$vnames$ov[[b]], lavpta$vnames$ov[[1L]])
  }, logical(1L)))) {
    w_pool <- unlist(lavsamplestats@nobs)[seq_len(nblocks)]
    s_pool <- Reduce(`+`, lapply(seq_len(nblocks), function(b) {
      lavsamplestats@cov[[b]] * w_pool[b]
    })) / sum(w_pool)
  }
  for (b in seq_len(nblocks)) {
    ov_all <- lavpta$vnames$ov[[b]]
    ov_names <- struct[[b]]$ov_sub
    lv_names <- struct[[b]]$lv_sub
    ov_pos <- match(ov_names, ov_all)
    nvar <- length(ov_names)
    nfac <- length(lv_names)
    sample_cov <- lavsamplestats@cov[[b]][ov_pos, ov_pos, drop = FALSE]
    nobs_b <- lavsamplestats@nobs[[b]]

    # free lambda cells (from the parameter table; with ceq.simple = TRUE
    # equality-constrained cells share the same 'free' index)
    lam_pt_idx <- which(lavpartable$op == "=~" & pt_block == b &
      lavpartable$free > 0L & lavpartable$lhs %in% lv_names)
    lam_ov <- match(lavpartable$rhs[lam_pt_idx], ov_names)
    lam_fac <- match(lavpartable$lhs[lam_pt_idx], lv_names)
    if (anyNA(lam_ov) || anyNA(lam_fac)) {
      lav_msg_stop(gettext(
        "the MGM (guttman1952) estimator requires all loadings to connect
         an observed indicator to a (first-order) latent variable"))
    }

    # pattern matrix: the free cells
    m_b <- matrix(0, nvar, nfac)
    m_b[(lam_fac - 1L) * nvar + lam_ov] <- 1L

    # how is the metric (scale) of each factor identified?
    #  - "marker":   a loading fixed to a nonzero value c; the machinery
    #                works in the marker = 1 metric, and the final metric
    #                is restored afterwards by rescaling with s = c
    #  - "variance": no fixed loading, but a fixed (positive) factor
    #                variance v (std.lv style); a provisional scaling
    #                indicator is chosen below, and the factor is rescaled
    #                afterwards with s = sqrt(psi_ff / v)
    #  - "tied":     neither; only allowed when the loadings are tied to
    #                those of an identified block (checked once the tie
    #                classes are known)
    scale_type <- rep("tied", nfac)
    marker_value <- rep(1, nfac)
    scale_target <- rep(NA_real_, nfac)
    marker_idx <- rep(0L, nfac)
    for (f in seq_len(nfac)) {
      fx <- which(lavpartable$op == "=~" & pt_block == b &
        lavpartable$lhs == lv_names[f] & lavpartable$free == 0L &
        !is.na(lavpartable$ustart) & lavpartable$ustart != 0)
      if (length(fx) > 1L) {
        lav_msg_stop(gettext(
          "the MGM (guttman1952) estimator supports at most one fixed
           nonzero (scaling) loading per factor"))
      }
      if (length(fx) == 1L) {
        ovi <- match(lavpartable$rhs[fx], ov_names)
        if (is.na(ovi)) {
          lav_msg_stop(gettext(
            "the MGM (guttman1952) estimator requires all loadings to
             connect an observed indicator to a (first-order) latent
             variable"))
        }
        scale_type[f] <- "marker"
        marker_value[f] <- lavpartable$ustart[fx]
        marker_idx[f] <- ovi
        m_b[(f - 1L) * nvar + ovi] <- 1L
      } else {
        vrow <- which(lavpartable$op == "~~" & pt_block == b &
          lavpartable$lhs == lv_names[f] &
          lavpartable$rhs == lv_names[f] & lavpartable$free == 0L)
        if (length(vrow) > 0L) {
          v <- lavpartable$ustart[vrow[1L]]
          if (is.na(v) || v <= 0) {
            lav_msg_stop(gettext(
              "the MGM (guttman1952) estimator requires a fixed factor
               variance to be strictly positive"))
          }
          scale_type[f] <- "variance"
          scale_target[f] <- v
        }
      }
    }

    # cross-loadings are handled by the rotation-to-pattern step below,
    # but the scaling (marker) indicators must be free of them (their row
    # anchors the metric of exactly one factor)
    cross_idx <- which(rowSums(m_b) > 1L)
    if (any(marker_idx %in% cross_idx)) {
      lav_msg_stop(gettext(
        "the MGM (guttman1952) estimator requires the scaling (marker)
         indicators to be free of cross-loadings; choose a different
         scaling indicator"))
    }

    # provisional scaling indicators for the factors without a fixed
    # loading (the choice does not matter: the provisional marker cell is
    # itself a free cell, and the final rescaling absorbs the metric)
    for (f in which(marker_idx == 0L)) {
      cand <- which(m_b[, f] == 1L)
      cand <- cand[!cand %in% cross_idx]
      if (length(cand) == 0L) {
        lav_msg_stop(gettext(
          "the MGM (guttman1952) estimator requires, for every factor, at
           least one indicator that is free of cross-loadings (to serve
           as its scaling indicator)"))
      }
      marker_idx[f] <- cand[1L]
    }

    # correlated residuals (free, or fixed to a nonzero value)? purge them
    # from the sample covariance matrix, so that the row sums, the
    # sum-score covariances and the Spearman tetrads downstream are clean
    contam <- lav_sem_js_contam(
      lavpartable = lavpartable, pt_block = pt_block, b = b,
      ov_names = ov_names, lavpta = lavpta
    )
    # signed sum scores: reflect the indicators that correlate negatively
    # with the other indicators of their factor (reverse-keyed items); all
    # computations below use the reflected covariance matrix, and the
    # loadings are reflected back after the first stage
    sgn <- rep(1, nvar)
    if (mgm_signed) {
      s_sign <- if (is.null(s_pool)) {
        sample_cov
      } else {
        s_pool[ov_pos, ov_pos, drop = FALSE]
      }
      sgn <- lav_cfa_mgm_signs(
        s = s_sign, m_b = m_b, marker_idx = marker_idx,
        cross_idx = cross_idx
      )
    }
    s_use <- sample_cov
    if (any(sgn < 0)) {
      s_use <- s_use * tcrossprod(sgn)
    }
    if (any(contam)) {
      res_cov_flag <- TRUE
      fac_of <- rep(NA_integer_, nvar)
      for (f in seq_len(nfac)) {
        fac_of[which(m_b[, f] == 1L)] <- f
      }
      if (length(cross_idx) > 0L) {
        # cross-loading indicators cannot serve as purge anchors, and a
        # pair involving one cannot be purged by the single-factor ratio
        fac_of[cross_idx] <- NA_integer_
      }
      cov_idx <- which(lavpartable$op == "~~" & pt_block == b &
        lavpartable$lhs != lavpartable$rhs &
        (lavpartable$free > 0L |
          (!is.na(lavpartable$ustart) & lavpartable$ustart != 0)) &
        lavpartable$lhs %in% ov_names & lavpartable$rhs %in% ov_names)
      pairs <- data.frame(
        i = match(lavpartable$lhs[cov_idx], ov_names),
        j = match(lavpartable$rhs[cov_idx], ov_names),
        value = ifelse(lavpartable$free[cov_idx] > 0L,
          NA_real_, lavpartable$ustart[cov_idx])
      )
      pairs$value <- pairs$value * sgn[pairs$i] * sgn[pairs$j]
      s_use <- lav_cfa_mgm_purge(
        s = s_use, fac_of = fac_of, pairs = pairs, contam = contam
      )
    }
    failed_idx <- attr(s_use, "failed") # pairs without clean anchors
    attr(s_use, "failed") <- NULL
    failed_vars <- integer(0L)
    contam_left <- matrix(FALSE, nvar, nvar)
    if (length(failed_idx) > 0L) {
      lav_msg_warn(gettext(
        "unable to purge some residual covariances (no clean anchor
         cells); the corresponding loadings may be distorted"))
      failed_vars <- unique(c(pairs$i[failed_idx], pairs$j[failed_idx]))
      contam_left[cbind(pairs$i[failed_idx], pairs$j[failed_idx])] <- TRUE
      contam_left[cbind(pairs$j[failed_idx], pairs$i[failed_idx])] <- TRUE
    }

    # initial estimate for (the diagonal elements of) THETA: Spearman per
    # factor on the purged matrix (all tetrads are clean after purging),
    # through the dispatcher shared with the JS/JSA estimators
    # (lav_cfa_theta_pattern, lav_cfa_utils.R; this also honors the
    # js_theta = "user"/js_theta_bounds options and uses residual
    # variances that are fixed in the model for factors with fewer than 3
    # indicators). Factors with fewer than 3 indicators -- or factors
    # touching an unpurged residual covariance or a cross-loading -- use
    # masked/external tetrads. A single cross-loading ANCHOR cancels out
    # of the tetrad ratio (like the purge anchors), but a pair of
    # cross-loading anchors does not: mask those pairs. The (biased)
    # tetrad value for a cross-loading indicator itself is only a
    # placeholder: a wrong communality there perturbs nothing but its own
    # row of the unconstrained solution, which the rotation step ignores,
    # and its final theta is recomputed from the model identity.
    both_cross <- matrix(FALSE, nvar, nvar)
    if (length(cross_idx) > 1L) {
      both_cross[cross_idx, cross_idx] <- TRUE
    }
    contam_theta <- contam_left | both_cross
    theta_fixed <- rep(as.numeric(NA), nvar)
    var_idx <- which(lavpartable$op == "~~" & pt_block == b &
      lavpartable$lhs == lavpartable$rhs &
      lavpartable$free == 0L & !is.na(lavpartable$ustart) &
      lavpartable$lhs %in% ov_names)
    if (length(var_idx) > 0L) {
      theta_fixed[match(lavpartable$lhs[var_idx], ov_names)] <-
        lavpartable$ustart[var_idx]
    }
    # With cross-loadings, an EXTERNAL tetrad (i; a, z) -- a an indicator
    # of the same factor, z a variable outside the factor -- is only valid
    # if a has no cross-loading (a cross-loading anchor is associated with
    # z through its other factor(s) too, and this does not cancel out as it
    # does in a within-factor tetrad): mask the pairs (cross-loading
    # indicator, variable outside the factor), per factor. Without this, a
    # factor whose other indicators all have cross-loadings would get a
    # wrong residual variance for its only clean indicator -- and that
    # indicator anchors the rotation step and the metric of the factor.
    sep_list <- NULL
    if (length(cross_idx) > 0L) {
      sep_list <- lapply(seq_len(nfac), function(f) {
        sep_f <- !contam_theta
        out_f <- which(m_b[, f] == 0L)
        sep_f[cross_idx, out_f] <- FALSE
        sep_f[out_f, cross_idx] <- FALSE
        sep_f
      })
    }
    theta <- as.numeric(lav_cfa_theta_pattern(
      s = s_use, ind_pat = m_b, ov_names = ov_names, lv_names = lv_names,
      lavoptions = lavoptions, contam = contam_theta, sep_list = sep_list,
      theta_fixed = theta_fixed, external_pairs = FALSE
    ))
    # (a cross-loading indicator only needs a placeholder)
    na_cross <- cross_idx[is.na(theta[cross_idx])]
    theta[na_cross] <- diag(s_use)[na_cross] / 2
    if (anyNA(theta)) {
      if (length(cross_idx) > 0L) {
        lav_msg_stop(gettextf(
          "unable to obtain an initial residual-variance estimate for some
           indicators (%s): not enough clean tetrads. With cross-loadings,
           every factor needs at least two indicators without
           cross-loadings (or one, if its residual variance is fixed).",
          lav_msg_view(ov_names[is.na(theta)], "none")))
      }
      lav_msg_stop(gettext(
        "unable to obtain an initial residual-variance estimate for some
         indicators (not enough clean tetrads); factors need at least two
         indicators, and a two-indicator factor must be correlated with
         the rest of the model"))
    }

    block_info[[b]] <- list(
      ov_names = ov_names, lv_names = lv_names, nvar = nvar, nfac = nfac,
      marker_idx = marker_idx, m_b = m_b, theta = theta,
      sample_cov = s_use, nobs = nobs_b,
      cross_idx = cross_idx, failed_vars = failed_vars,
      scale_type = scale_type, marker_value = marker_value,
      scale_target = scale_target, sgn = sgn,
      lambda_nonzero_idx = (lam_fac - 1L) * nvar + lam_ov
    )

    if (length(lam_pt_idx) > 0L) {
      cells <- rbind(cells, data.frame(
        block = b, ov = lam_ov, fac = lam_fac,
        facname = lavpartable$lhs[lam_pt_idx],
        free = lavpartable$free[lam_pt_idx]
      ))
    }
  }

  # equality constraints among the loadings? (shared 'free' indices)
  if (is.null(cells)) {
    cells <- data.frame(
      block = integer(0L), ov = integer(0L), fac = integer(0L),
      facname = character(0L), free = integer(0L)
    )
  }
  lam_free_ids <- unique(cells$free)
  tie_classes <- split(seq_len(nrow(cells)), cells$free)
  tie_classes <- tie_classes[vapply(tie_classes, length, 1L) > 1L]
  has_ties <- length(tie_classes) > 0L

  # a loading tied to a non-loading parameter cannot be honored here
  other_free <- lavpartable$free[lavpartable$op != "=~" &
    lavpartable$free > 0L]
  if (any(lam_free_ids %in% other_free)) {
    lav_msg_stop(gettext(
      "the MGM (guttman1952) estimator does not support equality
       constraints between a factor loading and another type of
       parameter"))
  }

  # tie classes within a single factor (across groups) are honored by the
  # constrained solve in the normalized sum-score metric, which is
  # factor-specific. A tie class that involves DIFFERENT factors (e.g.,
  # longitudinal invariance) is only meaningful if all these factors are
  # scaled by a fixed loading: the loadings are then estimated without the
  # tie, and the tied cells are averaged in the final (marker) metric
  # afterwards ('late' classes); the variances/covariances are
  # re-estimated in the second stage, given the tied loadings
  late_classes <- list()
  if (has_ties) {
    late <- logical(length(tie_classes))
    for (k in seq_along(tie_classes)) {
      class_idx <- tie_classes[[k]]
      if (length(unique(cells$facname[class_idx])) > 1L) {
        marker_scaled <- vapply(class_idx, function(r) {
          block_info[[cells$block[r]]]$scale_type[cells$fac[r]] == "marker"
        }, logical(1L))
        if (!all(marker_scaled)) {
          lav_msg_stop(gettext(
            "the MGM (guttman1952) estimator does not support equality
             constraints among loadings of different factors, unless all
             these factors are scaled by a fixed (marker) loading"))
        }
        late[k] <- TRUE
      }
    }
    late_classes <- tie_classes[late]
    tie_classes <- tie_classes[!late]
    has_ties <- length(tie_classes) > 0L
  }

  # helper: per factor name, partition the blocks into connected
  # components (blocks joined by at least one tied loading of that factor)
  fac_components <- function(fn) {
    comps <- as.list(seq_len(nblocks))
    for (class_idx in tie_classes) {
      if (cells$facname[class_idx[1L]] != fn) {
        next
      }
      bset <- unique(cells$block[class_idx])
      hit <- which(vapply(comps, function(cc) any(cc %in% bset), TRUE))
      if (length(hit) > 1L) {
        comps[[hit[1L]]] <- sort(unique(unlist(comps[hit])))
        comps[hit[-1L]] <- NULL
      }
    }
    comps
  }

  # every factor needs scaling information: a fixed (nonzero) loading, a
  # fixed factor variance, or loadings tied to those of a block where one
  # of these is present
  for (b in seq_len(nblocks)) {
    bi <- block_info[[b]]
    for (f in which(bi$scale_type == "tied")) {
      fn <- bi$lv_names[f]
      anchored <- FALSE
      if (has_ties) {
        comps <- fac_components(fn)
        cc <- comps[[which(vapply(comps, function(x) b %in% x, TRUE))]]
        for (b2 in setdiff(cc, b)) {
          bi2 <- block_info[[b2]]
          f2 <- match(fn, bi2$lv_names)
          if (!is.na(f2) && bi2$scale_type[f2] != "tied") {
            anchored <- TRUE
            break
          }
        }
      }
      if (!anchored) {
        lav_msg_stop(gettextf(
          "the scale of factor %s is not identified: fix a loading
           (marker), fix the factor variance (std_lv), or tie its
           loadings to those of a group where the scale is fixed", fn))
      }
    }
  }

  # second stage for the variances/covariances?
  # (always needed with residual covariances, with loadings that are tied
  # across factors, with factors with fixed loadings only, and with
  # second-order factors)
  stage2_needed <- res_cov_flag || ho_flag || fo_flag ||
    length(late_classes) > 0L
  if (mgm_varcov == "DEFAULT") {
    mgm_varcov <- if (stage2_needed) "RLS" else "NONE"
  } else if (mgm_varcov == "NONE" && stage2_needed) {
    mgm_varcov <- "RLS"
  }

  # ------------------------------------------------------------------
  # stage 1: the loadings (+ initial theta/psi)
  # ------------------------------------------------------------------
  gl_lambda_idx <- which(names(lavmodel@GLIST) == "lambda")
  gl_theta_idx <- which(names(lavmodel@GLIST) == "theta")
  gl_psi_idx <- which(names(lavmodel@GLIST) == "psi")

  any_cross <- any(vapply(block_info,
    function(bi) length(bi$cross_idx) > 0L, logical(1L)))

  # effective theta_bounds/force_pd (same implications as the worker)
  tb_eff <- theta_bounds
  fp_eff <- force_pd
  if (fp_eff) {
    tb_eff <- TRUE
  }
  if (psi_mapping) {
    tb_eff <- TRUE
    fp_eff <- TRUE
  }

  # JOINT pd-correction factor over all blocks (smallest root, smallest
  # group size): with cross-group ties, the same fraction of theta must
  # be subtracted in every group, so that the pooled (averaged)
  # estimates remain comparable across groups
  force_pd_shrink <- NULL
  if (fp_eff && nblocks > 1L && (has_ties || quadprog) && !any_cross) {
    roots <- numeric(nblocks)
    roots_ok <- TRUE
    nobs_min <- Inf
    for (b in seq_len(nblocks)) {
      bi <- block_info[[b]]
      th_b <- bi$theta
      if (tb_eff) {
        th_b <- pmin(pmax(th_b, 0), diag(bi$sample_cov))
      }
      r_b <- try(lav_mat_sym_diff_smallest_root(
        bi$sample_cov, diag(th_b, bi$nvar)), silent = TRUE)
      if (inherits(r_b, "try-error")) {
        roots_ok <- FALSE
        break
      }
      roots[b] <- r_b
      nobs_min <- min(nobs_min, bi$nobs)
    }
    if (roots_ok) {
      cutoff <- 1 + 1 / (nobs_min - 1)
      root_min <- min(roots)
      force_pd_shrink <- if (root_min < cutoff) {
        root_min - 1 / (nobs_min - 1)
      } else {
        NA_real_ # no shrinkage needed
      }
    }
  }

  if (any_cross) {
    # cross-loadings: rotation-to-pattern. The unconstrained MGM solution
    # recovers the loading space exactly (Lambda* = Lambda G for some
    # nonsingular k x k mixing G); the mixing is undone per factor from
    # the clean zero rows, and the cross-loading rows are re-estimated
    # against composites that exclude them (see lav_cfa_mgm_cross_block).
    # PSI comes from the Bartlett/ML mapping over the clean rows (the
    # sum-score correlation matrix is not usable here: with
    # cross-loadings it mixes the factors); the psi_mapping /
    # zero_after_efa / quadprog options are ignored for such blocks.
    #
    # NOTE: the pd correction is DISABLED here. Its root is driven by the
    # (deliberately rough) communality placeholders of the cross-loading
    # indicators, and shrinking ALL residual variances would perturb the
    # clean rows of the unconstrained solution -- the rotation step
    # requires that perturbations of SminTheta stay confined to the
    # cross-loading rows (and none of the steps below needs SminTheta to
    # be positive definite).
    for (b in seq_len(nblocks)) {
      bi <- block_info[[b]]
      blk <- lav_cfa_mgm_block(
        s = bi$sample_cov, m_b = bi$m_b, theta = bi$theta,
        theta_bounds = TRUE, force_pd = FALSE, nobs = bi$nobs
      )
      out <- lav_cfa_mgm_cross_block(
        blk = blk, m_b = bi$m_b, marker_idx = bi$marker_idx,
        s_use = bi$sample_cov, theta = blk$theta,
        cross_idx = bi$cross_idx, failed_vars = bi$failed_vars
      )
      block_info[[b]]$lambda <- out$lambda
      block_info[[b]]$psi <- out$psi
      block_info[[b]]$theta <- out$theta
    }

    # equality ties: average the tied cells (final, marker metric), then
    # refresh the cross rows' residual variances with the tied values
    if (has_ties) {
      cells$value <- numeric(nrow(cells))
      for (r in seq_len(nrow(cells))) {
        cells$value[r] <-
          block_info[[cells$block[r]]]$lambda[cells$ov[r], cells$fac[r]]
      }
      for (class_idx in tie_classes) {
        cells$value[class_idx] <- mean(cells$value[class_idx])
      }
      for (r in seq_len(nrow(cells))) {
        block_info[[cells$block[r]]]$lambda[cells$ov[r], cells$fac[r]] <-
          cells$value[r]
      }
      for (b in seq_len(nblocks)) {
        bi <- block_info[[b]]
        for (i in bi$cross_idx) {
          block_info[[b]]$theta[i] <- bi$sample_cov[i, i] -
            drop(bi$lambda[i, , drop = FALSE] %*% bi$psi %*%
                 bi$lambda[i, ])
        }
      }
    }
  } else if (!has_ties && !quadprog) {
    # no equality constraints: the classic per-block computation
    for (b in seq_len(nblocks)) {
      bi <- block_info[[b]]
      out <- lav_cfa_guttman1952(
        s = bi$sample_cov, marker_idx = bi$marker_idx,
        lambda_nonzero_idx = bi$lambda_nonzero_idx,
        theta = bi$theta,
        theta_bounds = theta_bounds,
        force_pd = force_pd,
        zero_after_efa = zero_after_efa,
        quadprog = FALSE,
        psi_mapping = psi_mapping,
        nobs = bi$nobs
      )
      block_info[[b]]$lambda <- out$lambda
      block_info[[b]]$theta <- out$theta
      block_info[[b]]$psi <- out$psi
    }
  } else {
    # equality constraints among the loadings: the constrained LS problem
    # in the normalized sum-score metric is separable per cell, so tied
    # cells are estimated by AVERAGING their normalized structure
    # coefficients. The normalized marker loadings (the rescaling factors)
    # are pooled over all groups that are connected through at least one
    # tied loading of that factor, so that tied loadings remain tied after
    # the rescaling to the marker metric.
    blks <- vector("list", nblocks)
    lstar <- vector("list", nblocks) # normalized structure coefficients
    for (b in seq_len(nblocks)) {
      bi <- block_info[[b]]
      blks[[b]] <- lav_cfa_mgm_block(
        s = bi$sample_cov, m_b = bi$m_b, theta = bi$theta,
        theta_bounds = tb_eff, force_pd = fp_eff, nobs = bi$nobs,
        force_pd_shrink = force_pd_shrink
      )
      block_info[[b]]$theta <- blks[[b]]$theta # after clipping
      lstar[[b]] <- t(blks[[b]]$ys_cor) # nvar x nfac
    }

    # per factor name: partition the blocks into connected components
    # (blocks joined by at least one tied loading of that factor); the
    # normalized marker loading is pooled within each component
    fac_names <- unique(cells$facname)
    mhat <- vector("list", nblocks) # per block: named vector, per factor
    for (b in seq_len(nblocks)) {
      bi <- block_info[[b]]
      mh <- numeric(bi$nfac)
      for (f in seq_len(bi$nfac)) {
        mh[f] <- lstar[[b]][bi$marker_idx[f], f]
      }
      names(mh) <- bi$lv_names
      mhat[[b]] <- mh
    }
    # unpooled copy: the sum-score PSI of each block is scaled by its OWN
    # normalized marker loading (the pooled value only anchors the metric
    # of the tied loadings); with cross-group ties the factor variances
    # remain free per group, and the own marker loading carries that
    # group-specific scale information
    mhat_own <- mhat
    for (fn in fac_names) {
      # components over blocks, connected by tie classes of this factor
      comps <- fac_components(fn)
      for (cc in comps) {
        if (length(cc) < 2L) {
          next
        }
        # pool the normalized marker loadings over the component
        vals <- numeric(0L)
        for (b in cc) {
          if (fn %in% names(mhat[[b]])) {
            vals <- c(vals, mhat[[b]][[fn]])
          }
        }
        if (length(vals) > 1L) {
          for (b in cc) {
            if (fn %in% names(mhat[[b]])) {
              mhat[[b]][[fn]] <- mean(vals)
            }
          }
        }
      }
    }

    # pooled values for the tied cells (in the normalized metric)
    cells$value <- numeric(nrow(cells))
    for (r in seq_len(nrow(cells))) {
      cells$value[r] <- lstar[[cells$block[r]]][cells$ov[r], cells$fac[r]]
    }
    for (class_idx in tie_classes) {
      cells$value[class_idx] <- mean(cells$value[class_idx])
    }

    # assemble the per-block matrices
    for (b in seq_len(nblocks)) {
      bi <- block_info[[b]]
      lambda_b <- matrix(0, bi$nvar, bi$nfac)
      # markers: exactly 1 (pooled marker / own pooled marker)
      lambda_b[(seq_len(bi$nfac) - 1L) * bi$nvar + bi$marker_idx] <- 1
      rows_b <- which(cells$block == b)
      for (r in rows_b) {
        lambda_b[cells$ov[r], cells$fac[r]] <-
          cells$value[r] / mhat[[b]][[cells$facname[r]]]
      }

      # psi: from the normalized sum-score correlations, rescaled by the
      # (pooled) normalized marker loadings; or via the ML mapping
      if (psi_mapping) {
        psi_b <- lav_cfa_mgm_psi_mapping(
          lambda = lambda_b, theta = block_info[[b]]$theta,
          s_min_theta = blks[[b]]$s_min_theta
        )
      } else {
        phi_b <- cov2cor(lav_mat_sym_force_pd(blks[[b]]$phi, tol = 1e-04))
        mh <- as.numeric(mhat_own[[b]][bi$lv_names])
        psi_b <- t(phi_b * mh) * mh
      }

      block_info[[b]]$lambda <- lambda_b
      block_info[[b]]$psi <- psi_b
    }
  }

  # signed sum scores: reflect the loadings back (psi and theta are not
  # affected)
  for (b in seq_len(nblocks)) {
    if (any(block_info[[b]]$sgn < 0)) {
      block_info[[b]]$lambda <- block_info[[b]]$lambda * block_info[[b]]$sgn
    }
  }

  # ------------------------------------------------------------------
  # restore the requested metric for the factors that are not scaled by
  # a loading fixed to 1: rescaling a factor (lambda[, f] * s, and psi
  # rows/columns divided by s) leaves the implied covariance matrix
  # untouched; s is chosen so that the identification restriction holds
  # in the final metric (s = c for a loading fixed to c, and
  # s = sqrt(psi_ff / v) for a factor variance fixed to v). With
  # cross-group ties among the loadings of a factor, one common s --
  # pooled over the blocks that fix the metric -- keeps the tied
  # loadings tied.
  # ------------------------------------------------------------------
  psi_pin_loose <- vector("list", nblocks) # per block: factors whose
  # fixed variance the rescaling could not absorb exactly (handled by
  # the restricted PSI fit below)
  for (b in seq_len(nblocks)) {
    psi_pin_loose[[b]] <- integer(0L)
  }
  # (with second-order factors, the metric is restored further below)
  need_rescale <- !ho_flag && any(vapply(block_info, function(bi) {
    any(bi$scale_type != "marker") || any(bi$marker_value != 1)
  }, logical(1L)))
  if (need_rescale) {
    svec_list <- lapply(block_info, function(bi) rep(1, bi$nfac))
    all_fn <- unique(unlist(lapply(block_info, "[[", "lv_names")))
    for (fn in all_fn) {
      comps <- if (has_ties) {
        fac_components(fn)
      } else {
        as.list(seq_len(nblocks))
      }
      for (cc in comps) {
        bset <- cc[vapply(cc, function(b) {
          fn %in% block_info[[b]]$lv_names
        }, logical(1L))]
        if (length(bset) == 0L) {
          next
        }
        f_of <- vapply(bset, function(b) {
          match(fn, block_info[[b]]$lv_names)
        }, integer(1L))
        types <- vapply(seq_along(bset), function(k) {
          block_info[[bset[k]]]$scale_type[f_of[k]]
        }, character(1L))
        var_k <- which(types == "variance")
        if (any(types == "marker")) {
          # the marker metric wins; fixed variances elsewhere in the
          # component become pins for the restricted PSI fit
          s <- mean(vapply(which(types == "marker"), function(k) {
            block_info[[bset[k]]]$marker_value[f_of[k]]
          }, numeric(1L)))
          loose_k <- var_k
        } else {
          # pooled over the blocks with a fixed factor variance
          ratios <- vapply(var_k, function(k) {
            b <- bset[k]
            f <- f_of[k]
            block_info[[b]]$psi[f, f] / block_info[[b]]$scale_target[f]
          }, numeric(1L))
          if (any(ratios <= 0)) {
            lav_msg_warn(gettextf(
              "the estimated variance of factor %s is not positive; the
               rescaling to the fixed-variance metric uses its absolute
               value", fn))
            ratios <- abs(ratios)
          }
          s <- sqrt(mean(ratios))
          # a single pinned block is absorbed exactly; pooling over
          # several pinned blocks is a compromise
          loose_k <- if (length(var_k) > 1L) var_k else integer(0L)
        }
        for (k in loose_k) {
          psi_pin_loose[[bset[k]]] <-
            c(psi_pin_loose[[bset[k]]], f_of[k])
        }
        if (s == 1) {
          next
        }
        for (k in seq_along(bset)) {
          svec_list[[bset[k]]][f_of[k]] <- s
        }
      }
    }
    for (b in seq_len(nblocks)) {
      sv <- svec_list[[b]]
      if (all(sv == 1)) {
        next
      }
      bi <- block_info[[b]]
      block_info[[b]]$lambda <- t(t(bi$lambda) * sv)
      block_info[[b]]$psi <- bi$psi / tcrossprod(sv)
    }
  }

  # ------------------------------------------------------------------
  # restrictions on PSI beyond scale identification? (fixed factor
  # covariances, equality ties among the factor (co)variances, or fixed
  # variances that the rescaling could not absorb): re-fit the
  # restricted PSI model to the unrestricted stage-1 estimates by
  # (multiple-group) ML, in the spirit of the SAM structural step
  # ------------------------------------------------------------------
  psi_id <- vector("list", nblocks)
  psi_pinval <- vector("list", nblocks)
  psi_pt_rows <- integer(0L)
  psi_restricted <- any(vapply(seq_len(nblocks), function(b) {
    length(psi_pin_loose[[b]]) > 0L
  }, logical(1L)))
  for (b in seq_len(nblocks)) {
    bi <- block_info[[b]]
    idm <- matrix(0L, bi$nfac, bi$nfac)
    pinm <- matrix(0, bi$nfac, bi$nfac)
    rows <- which(lavpartable$op == "~~" & pt_block == b &
      lavpartable$lhs %in% bi$lv_names & lavpartable$rhs %in% bi$lv_names)
    psi_pt_rows <- c(psi_pt_rows, rows)
    ii <- match(lavpartable$lhs[rows], bi$lv_names)
    jj <- match(lavpartable$rhs[rows], bi$lv_names)
    for (r in seq_along(rows)) {
      fr <- lavpartable$free[rows[r]]
      if (fr > 0L) {
        idm[ii[r], jj[r]] <- idm[jj[r], ii[r]] <- fr
      } else {
        val <- lavpartable$ustart[rows[r]]
        if (is.na(val)) {
          val <- 0
        }
        pinm[ii[r], jj[r]] <- pinm[jj[r], ii[r]] <- val
      }
    }
    psi_id[[b]] <- idm
    psi_pinval[[b]] <- pinm
    # a fixed off-diagonal cell (e.g., orthogonal factors) is a genuine
    # restriction (unmentioned cells count as fixed-to-zero)
    if (bi$nfac > 1L && any(idm[upper.tri(idm)] == 0L)) {
      psi_restricted <- TRUE
    }
  }
  psi_ids_all <- unlist(lapply(psi_id, function(m) {
    m[upper.tri(m, diag = TRUE) & m > 0L]
  }))
  # equality ties among the factor (co)variances (within or across
  # blocks) are restrictions too
  if (any(duplicated(psi_ids_all))) {
    psi_restricted <- TRUE
  }
  # ... but ties between a factor (co)variance and another type of
  # parameter cannot be honored here
  if (length(psi_ids_all) > 0L) {
    other_rows <- setdiff(which(lavpartable$free > 0L), psi_pt_rows)
    if (any(lavpartable$free[other_rows] %in% psi_ids_all)) {
      lav_msg_stop(gettext(
        "the MGM (guttman1952) estimator does not support equality
         constraints between a factor (co)variance and another type of
         parameter"))
    }
  }

  if (ho_flag) {
    # the first-order factor covariances are implied by the second-order
    # factors: the saturated stage-1 estimates are needed as they are
    psi_restricted <- FALSE
  }
  if (psi_restricted) {
    ids <- sort(unique(psi_ids_all))
    id_list <- lapply(psi_id, function(m) {
      matrix(match(m, ids, nomatch = 0L), nrow(m), ncol(m))
    })
    # honor the fixed factor variances of the 'loose' pins as well
    for (b in seq_len(nblocks)) {
      for (f in psi_pin_loose[[b]]) {
        id_list[[b]][f, f] <- 0L
        psi_pinval[[b]][f, f] <- block_info[[b]]$scale_target[f]
      }
    }
    # starting values: project the saturated stage-1 estimates onto the
    # free cells (ties averaged)
    x0 <- vapply(seq_along(ids), function(k) {
      vals <- numeric(0L)
      for (b in seq_len(nblocks)) {
        hit <- which(id_list[[b]] == k)
        if (length(hit) > 0L) {
          vals <- c(vals, block_info[[b]]$psi[hit])
        }
      }
      mean(vals)
    }, numeric(1L))
    w <- vapply(block_info, "[[", numeric(1L), "nobs")
    w <- w / sum(w)
    if (length(ids) > 0L) {
      xfit <- lav_cfa_mgm_psi_fit(
        veta = lapply(block_info, "[[", "psi"),
        id = id_list, pin = psi_pinval, w = w, x0 = x0
      )
    } else {
      xfit <- numeric(0L) # PSI is completely fixed
    }
    for (b in seq_len(nblocks)) {
      psi_b <- psi_pinval[[b]]
      idx <- which(id_list[[b]] > 0L)
      psi_b[idx] <- xfit[id_list[[b]][idx]]
      block_info[[b]]$psi <- psi_b
      # the residual variances of the cross-loading indicators depend on
      # PSI (model identity): refresh them
      bi <- block_info[[b]]
      for (i in bi$cross_idx) {
        block_info[[b]]$theta[i] <- bi$sample_cov[i, i] -
          drop(bi$lambda[i, , drop = FALSE] %*% psi_b %*% bi$lambda[i, ])
      }
    }
  }

  # ------------------------------------------------------------------
  # loadings that are tied across different factors: average the tied
  # cells (all the factors involved are in the marker metric)
  # ------------------------------------------------------------------
  if (length(late_classes) > 0L) {
    for (class_idx in late_classes) {
      vals <- vapply(class_idx, function(r) {
        block_info[[cells$block[r]]]$lambda[cells$ov[r], cells$fac[r]]
      }, numeric(1L))
      for (r in class_idx) {
        block_info[[cells$block[r]]]$lambda[cells$ov[r], cells$fac[r]] <-
          mean(vals)
      }
    }
  }

  # ------------------------------------------------------------------
  # second-order factors: the first stage again, one level up. The
  # (saturated) covariance matrix of the first-order factors plays the
  # role of the sample covariance matrix, the first-order factors are the
  # indicators, and their residual variances (the diagonal of PSI) are the
  # 'theta' values. A first-order factor that is not an indicator of a
  # second-order factor enters as a factor with a single indicator and no
  # residual variance. Only the second-order loadings (and the metric of
  # all factors) are taken from this step: all variances/covariances are
  # re-estimated in the second stage.
  # ------------------------------------------------------------------
  if (ho_flag) {
    gl_beta_idx <- which(names(lavmodel@GLIST) == "beta")
    for (b in seq_len(nblocks)) {
      bi <- block_info[[b]]
      st <- struct[[b]]
      nf1 <- bi$nfac
      if (has_ties && any(bi$scale_type != "marker")) {
        lav_msg_stop(gettext(
          "the MGM (guttman1952) estimator with second-order factors and
           equality constraints among the first-order loadings requires
           that all first-order factors are scaled by a fixed (marker)
           loading"))
      }
      s1 <- ifelse(bi$scale_type == "marker", bi$marker_value, 1)
      lam1 <- t(t(bi$lambda) * s1)
      v1 <- bi$psi / tcrossprod(s1)
      dep <- bi$lv_names %in% st$child
      lv_all <- lavpta$vnames$lv.regular[[b]]
      # target values for the (free) elements of PSI
      psi_t <- matrix(0, length(lv_all), length(lv_all),
        dimnames = list(lv_all, lv_all))
      beta_rows <- integer(0L)
      beta_vals <- numeric(0L)
      rescale_first <- function(f, r) {
        # rescale first-order factor f so that the variance r becomes the
        # fixed value in the model
        if (!is.finite(r) || r == 0) {
          lav_msg_stop(gettextf(
            "unable to restore the metric of factor %s (its estimated
             (residual) variance is zero)", bi$lv_names[f]))
        }
        if (r < 0) {
          lav_msg_warn(gettextf(
            "the estimated (residual) variance of factor %s is not
             positive; the rescaling to the fixed-variance metric uses its
             absolute value", bi$lv_names[f]))
        }
        sqrt(abs(r) / bi$scale_target[f])
      }

      if (length(st$ho_est) == 0L) {
        # second-order factors with fixed loadings only: no second level
        if (any(bi$scale_type[dep] != "marker")) {
          lav_msg_stop(gettext(
            "the MGM (guttman1952) estimator requires that the indicators
             of a second-order factor with fixed loadings only are scaled
             by a fixed (marker) loading"))
        }
        for (f in which(!dep & bi$scale_type == "variance")) {
          sf <- rescale_first(f, v1[f, f])
          lam1[, f] <- lam1[, f] * sf
          v1[f, ] <- v1[f, ] / sf
          v1[, f] <- v1[, f] / sf
        }
        psi_t[bi$lv_names, bi$lv_names] <- v1
      } else {
        top <- c(st$ho_est, bi$lv_names[!dep])
        ntop <- length(top)
        nho <- length(st$ho_est)
        m2 <- matrix(0, nf1, ntop)
        marker2 <- integer(ntop)
        mval2 <- rep(1, ntop)
        type2 <- rep("self", ntop)
        target2 <- rep(NA_real_, ntop)
        for (g in seq_len(nho)) {
          rows_g <- which(lavpartable$op == "=~" & pt_block == b &
            lavpartable$lhs == st$ho_est[g])
          ch <- match(lavpartable$rhs[rows_g], bi$lv_names)
          fr <- lavpartable$free[rows_g] > 0L
          fx <- !fr & !is.na(lavpartable$ustart[rows_g]) &
            lavpartable$ustart[rows_g] != 0
          m2[ch[fr | fx], g] <- 1
          if (sum(fx) > 1L) {
            lav_msg_stop(gettext(
              "the MGM (guttman1952) estimator supports at most one fixed
               nonzero (scaling) loading per factor"))
          }
          if (sum(fx) == 1L) {
            type2[g] <- "marker"
            marker2[g] <- ch[fx]
            mval2[g] <- lavpartable$ustart[rows_g][fx]
          } else {
            vrow <- which(lavpartable$op == "~~" & pt_block == b &
              lavpartable$lhs == st$ho_est[g] &
              lavpartable$rhs == st$ho_est[g] & lavpartable$free == 0L)
            v <- if (length(vrow) > 0L) lavpartable$ustart[vrow[1L]] else NA
            if (is.na(v) || v <= 0 || !any(fr)) {
              lav_msg_stop(gettextf(
                "the scale of factor %s is not identified: fix a loading
                 (marker), or fix the factor variance (std_lv)",
                st$ho_est[g]))
            }
            type2[g] <- "variance"
            target2[g] <- v
            marker2[g] <- ch[fr][1L]
          }
          beta_rows <- c(beta_rows, rows_g[fr])
        }
        for (k in seq_len(ntop - nho)) {
          f <- which(!dep)[k]
          m2[f, nho + k] <- 1
          marker2[nho + k] <- f
        }
        d2 <- rep(1, nf1)
        if (mgm_signed) {
          d2 <- lav_cfa_mgm_signs(
            s = v1, m_b = m2[, seq_len(nho), drop = FALSE],
            marker_idx = marker2[seq_len(nho)]
          )
        }
        vs <- v1 * tcrossprod(d2)
        theta2 <- as.numeric(lav_cfa_theta_pattern(
          s = vs, ind_pat = m2, ov_names = bi$lv_names, lv_names = top,
          lavoptions = lavoptions, contam = matrix(FALSE, nf1, nf1),
          theta_fixed = ifelse(dep, NA_real_, 0)
        ))
        theta2[!dep] <- 0
        if (anyNA(theta2)) {
          lav_msg_stop(gettext(
            "unable to obtain an initial estimate for the residual
             variances of some first-order factors (not enough clean
             tetrads); a second-order factor needs at least two
             indicators, and a second-order factor with two indicators
             must be correlated with the rest of the model"))
        }
        out2 <- lav_cfa_guttman1952(
          s = vs, marker_idx = marker2,
          lambda_nonzero_idx = which(m2 == 1), theta = theta2,
          theta_bounds = theta_bounds, force_pd = force_pd,
          psi_mapping = psi_mapping, nobs = bi$nobs
        )
        lam2 <- out2$lambda * d2
        th2 <- out2$theta
        psi2 <- out2$psi
        # the metric of the second-order factors
        for (g in seq_len(nho)) {
          sg <- mval2[g]
          if (type2[g] == "variance") {
            if (!is.finite(psi2[g, g]) || psi2[g, g] == 0) {
              lav_msg_stop(gettextf(
                "unable to restore the metric of factor %s (its estimated
                 variance is zero)", st$ho_est[g]))
            }
            sg <- sqrt(abs(psi2[g, g]) / target2[g])
          }
          lam2[, g] <- lam2[, g] * sg
          psi2[g, ] <- psi2[g, ] / sg
          psi2[, g] <- psi2[, g] / sg
        }
        # the metric of the first-order factors with a fixed (residual)
        # variance
        for (f in which(bi$scale_type == "variance")) {
          if (dep[f]) {
            sf <- rescale_first(f, th2[f])
            lam2[f, ] <- lam2[f, ] / sf
            th2[f] <- th2[f] / (sf * sf)
          } else {
            sf <- rescale_first(f, v1[f, f])
            k <- match(bi$lv_names[f], top)
            psi2[k, ] <- psi2[k, ] / sf
            psi2[, k] <- psi2[, k] / sf
          }
          lam1[, f] <- lam1[, f] * sf
        }
        psi_t[top, top] <- psi2
        if (any(dep)) {
          dn <- bi$lv_names[dep]
          psi_t[cbind(dn, dn)] <- th2[dep]
        }
        for (g in seq_len(nho)) {
          rows_g <- which(lavpartable$op == "=~" & pt_block == b &
            lavpartable$lhs == st$ho_est[g] & lavpartable$free > 0L)
          ch <- match(lavpartable$rhs[rows_g], bi$lv_names)
          beta_vals <- c(beta_vals, lam2[ch, g])
        }
      }
      block_info[[b]]$lambda <- lam1
      block_info[[b]]$psi_t <- psi_t
      block_info[[b]]$beta_rows <- beta_rows
      block_info[[b]]$beta_vals <- beta_vals
    }
    # second-order loadings that are tied (across groups): average them
    # (only meaningful if all the factors involved are in the marker
    # metric)
    b_rows <- unlist(lapply(block_info, "[[", "beta_rows"))
    b_vals <- unlist(lapply(block_info, "[[", "beta_vals"))
    b_free <- lavpartable$free[b_rows]
    if (anyDuplicated(b_free)) {
      all_marker <- all(vapply(block_info, function(bi) {
        all(bi$scale_type == "marker")
      }, logical(1L)))
      fixed_var <- lavpartable$op == "~~" & lavpartable$free == 0L &
        lavpartable$lhs == lavpartable$rhs &
        lavpartable$lhs %in% lavpartable$lhs[b_rows]
      if (!all_marker || any(fixed_var)) {
        lav_msg_stop(gettext(
          "the MGM (guttman1952) estimator supports equality constraints
           among second-order loadings only if all factors are scaled by a
           fixed (marker) loading"))
      }
      b_vals <- as.numeric(tapply(b_vals, b_free, mean)[as.character(b_free)])
      pos <- 0L
      for (b in seq_len(nblocks)) {
        nb <- length(block_info[[b]]$beta_rows)
        block_info[[b]]$beta_vals <- b_vals[pos + seq_len(nb)]
        pos <- pos + nb
      }
    }
  }

  # fill in the model matrices (only the first-order factors that went
  # through the first stage, and their indicators)
  for (b in seq_len(nblocks)) {
    bi <- block_info[[b]]
    lam <- lavmodel@GLIST[[gl_lambda_idx[b]]]
    th <- lavmodel@GLIST[[gl_theta_idx[b]]]
    psi <- lavmodel@GLIST[[gl_psi_idx[b]]]
    if (nrow(lam) == bi$nvar && ncol(lam) == bi$nfac) {
      lam <- bi$lambda
      th <- diag(bi$theta, bi$nvar)
      psi <- bi$psi
    } else {
      ov_pos <- match(bi$ov_names, lavmodel@dimNames[[gl_lambda_idx[b]]][[1L]])
      lv_pos <- match(bi$lv_names, lavmodel@dimNames[[gl_lambda_idx[b]]][[2L]])
      lam[ov_pos, lv_pos] <- bi$lambda
      th_pos <- match(bi$ov_names, lavmodel@dimNames[[gl_theta_idx[b]]][[1L]])
      th <- diag(diag(th), nrow(th))
      th[cbind(th_pos, th_pos)] <- bi$theta
      psi_names <- lavmodel@dimNames[[gl_psi_idx[b]]][[1L]]
      if (ho_flag) {
        # only the free elements of PSI (provisional values: they are
        # re-estimated in the second stage)
        prow <- which(lavpartable$op == "~~" & pt_block == b &
          lavpartable$free > 0L & lavpartable$lhs %in% rownames(bi$psi_t) &
          lavpartable$rhs %in% rownames(bi$psi_t))
        for (r in prow) {
          i <- match(lavpartable$lhs[r], psi_names)
          j <- match(lavpartable$rhs[r], psi_names)
          psi[i, j] <- psi[j, i] <-
            bi$psi_t[lavpartable$lhs[r], lavpartable$rhs[r]]
        }
      } else {
        psi_pos <- match(bi$lv_names, psi_names)
        psi[psi_pos, psi_pos] <- bi$psi
      }
    }
    lavmodel@GLIST[[gl_lambda_idx[b]]] <- lam
    lavmodel@GLIST[[gl_theta_idx[b]]] <- th
    lavmodel@GLIST[[gl_psi_idx[b]]] <- psi
    if (ho_flag && length(bi$beta_rows) > 0L) {
      beta <- lavmodel@GLIST[[gl_beta_idx[b]]]
      beta_names <- lavmodel@dimNames[[gl_beta_idx[b]]]
      beta[cbind(
        match(lavpartable$rhs[bi$beta_rows], beta_names[[1L]]),
        match(lavpartable$lhs[bi$beta_rows], beta_names[[2L]])
      )] <- bi$beta_vals
      lavmodel@GLIST[[gl_beta_idx[b]]] <- beta
    }
  }

  # extract free parameters only
  x <- lav_model_get_parameters(lavmodel)

  # ------------------------------------------------------------------
  # stage 2 (optional): re-estimate ALL variances/covariances (including
  # residual covariances and the factor (co)variances) holding the
  # loadings fixed -- the same second stage as the IV/JS estimators
  # ------------------------------------------------------------------
  implied <- NULL
  if (!is.null(lavh1$implied$cov)) {
    implied <- lavh1$implied
  } else {
    implied <- list(cov = lavsamplestats@cov, mean = lavsamplestats@mean)
  }
  if (mgm_varcov != "NONE") {
    free_undirected_idx <- unique(lavpartable$free[lavpartable$op == "~~" &
      lavpartable$free > 0L])
    if (length(free_undirected_idx) > 0L) {
      lavmodel_tmp <- lav_model_set_parameters(lavmodel = lavmodel, x = x)
      delta_list <- lav_sem_miiv_delta(lavmodel_tmp)
      for (b in seq_len(nblocks)) {
        fu_b <- unique(lavpartable$free[lavpartable$op == "~~" &
          lavpartable$free > 0L & pt_block == b])
        fu_b <- fu_b[fu_b %in% free_undirected_idx]
        if (length(fu_b) == 0L) {
          next
        }
        tb <- lav_sem_miiv_varcov_block(
          b = b, fu = fu_b, delta_b = delta_list[[b]],
          implied = implied, lavmodel = lavmodel, x = x,
          iv_varcov_method = mgm_varcov, return_h = FALSE
        )
        x[fu_b] <- as.numeric(tb)
      }
    }
  }

  # mean structure: re-estimate all free mean parameters (observed
  # intercepts and latent means) jointly by GLS, as the IV/JS estimators do
  if (lavmodel@meanstructure) {
    free_mean_idx <- unique(lavpartable$free[lavpartable$op == "~1" &
      lavpartable$free > 0L])
    if (length(free_mean_idx) > 0L) {
      x[free_mean_idx] <- lav_sem_miiv_mean_wls(
        lavmodel = lavmodel, lavsamplestats = lavsamplestats, x = x,
        free_mean_idx = free_mean_idx,
        sample_mean = implied$mean
      )
    }
  }

  # apply bounds (if any)
  if (!is.null(lavpartable$lower)) {
    lower_x <- lavpartable$lower[lavpartable$free > 0 &
      !duplicated(lavpartable$free)]
    too_small_idx <- which(x < lower_x)
    if (length(too_small_idx) > 0L) {
      x[too_small_idx] <- lower_x[too_small_idx]
    }
  }
  if (!is.null(lavpartable$upper)) {
    upper_x <- lavpartable$upper[lavpartable$free > 0 &
      !duplicated(lavpartable$free)]
    too_large_idx <- which(x > upper_x)
    if (length(too_large_idx) > 0L) {
      x[too_large_idx] <- upper_x[too_large_idx]
    }
  }

  x
}

# ---------------------------------------------------------------------------
# data-driven cross-loading detection for the MGM estimator
# ---------------------------------------------------------------------------
# When a cross-loading is present in the population but fixed to zero in the
# analysis model, the MGM factor covariances absorb the misfit and become
# biased (upward). This helper scans, for every fixed-to-zero loading cell
# (indicator i on factor f), a normal-theory 'expected parameter change' (EPC)
# -- the value the cross-loading would take if freed -- together with a z
# statistic, both computed from the current model residuals. The EPC is the
# (unweighted) LS coefficient of the residual row of i on the sensitivity
# direction d = (Lambda Psi)[, f]; its normal-theory variance uses the
# model-implied covariance matrix and the block sample size. Marker (scaling)
# indicators are excluded (they cannot carry a cross-loading in MGM). The
# returned data frame is sorted by decreasing |z|; the caller frees the
# strongest cell whose |EPC| and |z| exceed the requested cutoffs, refits, and
# repeats (an iterative forward search). The z statistic makes the search
# n-aware: at small samples the sampling noise swamps a moderate cross-loading,
# so nothing is freed (which is also where the covariance bias is masked by
# variance); at large samples a genuine cross-loading is detected and freed.
lav_cfa_mgm_crossload_epc <- function(lavmodel = NULL,
                                      lavsamplestats = NULL,
                                      lavpartable = NULL,
                                      lavpta = NULL) {
  if (is.null(lavpta)) {
    lavpta <- lav_partable_attributes(lavpartable)
  }
  nblocks <- lav_pt_nblocks(lavpartable)
  pt_block <- if (!is.null(lavpartable$block)) {
    lavpartable$block
  } else {
    rep(1L, length(lavpartable$op))
  }
  nmat <- lavmodel@nmat
  offset <- c(0L, cumsum(nmat))

  out <- data.frame(block = integer(0L), lhs = character(0L),
                    rhs = character(0L), epc = numeric(0L), z = numeric(0L),
                    stringsAsFactors = FALSE)
  for (b in seq_len(nblocks)) {
    mm <- lavmodel@GLIST[(offset[b] + 1L):(offset[b] + nmat[b])]
    lambda <- mm$lambda
    psi <- mm$psi
    theta <- mm$theta
    if (is.null(lambda) || is.null(psi) || is.null(theta)) {
      next
    }
    ov_names <- lavpta$vnames$ov[[b]]
    lv_names <- lavpta$vnames$lv.regular[[b]]
    nvar <- length(ov_names)
    nfac <- length(lv_names)
    if (nfac < 2L) {
      next # no 'other' factor to cross-load on
    }
    sigma <- lambda %*% psi %*% t(lambda) + theta
    s_cov <- lavsamplestats@cov[[b]]
    resid <- s_cov - sigma
    nobs_b <- lavsamplestats@nobs[[b]]
    lp <- lambda %*% psi # nvar x nfac sensitivity directions

    # marker (scaling) indicators: any indicator with a fixed nonzero loading
    marker_rows <- which(lavpartable$op == "=~" & pt_block == b &
      lavpartable$free == 0L & !is.na(lavpartable$ustart) &
      lavpartable$ustart != 0)
    marker_ov <- unique(match(lavpartable$rhs[marker_rows], ov_names))
    marker_ov <- marker_ov[!is.na(marker_ov)]

    dsig <- diag(sigma)
    for (f in seq_len(nfac)) {
      d <- lp[, f]
      for (i in seq_len(nvar)) {
        if (lambda[i, f] != 0) next        # already loads on f
        if (i %in% marker_ov) next          # markers cannot cross-load
        idx <- seq_len(nvar)[-i]
        den <- sum(d[idx]^2)
        if (den < 1e-08) next
        epc <- sum(resid[i, idx] * d[idx]) / den
        # normal-theory variance of each residual covariance s_ij
        ntv <- (dsig[i] * dsig[idx] + sigma[i, idx]^2) / nobs_b
        se <- sqrt(sum(d[idx]^2 * ntv)) / den
        z <- if (se > 0) epc / se else 0
        out <- rbind(out, data.frame(block = b, lhs = lv_names[f],
          rhs = ov_names[i], epc = epc, z = z, stringsAsFactors = FALSE))
      }
    }
  }
  out[order(-abs(out$z)), , drop = FALSE]
}

# append fresh (free) cross-loading rows to a parameter table; the existing
# 'free' numbering is left intact and the new loadings receive the next free
# indices, so no equality ties are introduced. 'adds' is a data frame with
# columns block, lhs (factor), rhs (indicator).
lav_cfa_mgm_partable_add <- function(lavpartable, adds) {
  n_new <- nrow(adds)
  if (n_new == 0L) {
    return(lavpartable)
  }
  # the parameter table may be a plain list (in-flight) or a data frame; treat
  # it column-wise either way
  base_free <- max(lavpartable$free)
  pl_int <- suppressWarnings(as.integer(gsub("\\D", "",
    lavpartable$plabel[nzchar(lavpartable$plabel)])))
  base_pl <- max(c(0L, pl_int[!is.na(pl_int)]))
  as_df <- is.data.frame(lavpartable)
  cn_all <- names(lavpartable)
  newvals <- vector("list", length(cn_all))
  names(newvals) <- cn_all
  for (cn in cn_all) {
    v <- lavpartable[[cn]]
    newvals[[cn]] <- switch(cn,
      lhs = adds$lhs,
      op = rep("=~", n_new),
      rhs = adds$rhs,
      block = as.integer(adds$block),
      group = as.integer(adds$block),
      level = rep(1L, n_new),
      free = base_free + seq_len(n_new),
      user = rep(1L, n_new),
      exo = rep(0L, n_new),
      ustart = rep(NA_real_, n_new),
      start = rep(0, n_new),
      est = rep(0, n_new),
      se = rep(0, n_new),
      # a cross-loading is unbounded (a 0 bound would pin it to zero!)
      lower = rep(-Inf, n_new),
      upper = rep(Inf, n_new),
      label = rep("", n_new),
      plabel = paste0(".p", base_pl + seq_len(n_new), "."),
      if (is.integer(v)) {
        rep(0L, n_new)
      } else if (is.numeric(v)) {
        rep(0, n_new)
      } else {
        rep("", n_new)
      })
  }
  for (cn in cn_all) {
    lavpartable[[cn]] <- c(lavpartable[[cn]], newvals[[cn]])
  }
  lavpartable$id <- seq_len(length(lavpartable$lhs))
  if (as_df) {
    lavpartable <- as.data.frame(lavpartable, stringsAsFactors = FALSE)
  }
  lavpartable
}
