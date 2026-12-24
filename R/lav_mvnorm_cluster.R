# loglikelihood clustered/twolevel data

# YR: first version around Feb 2017
# YR 28 Oct 2024: [EM steps:] if fx.delta is NA, check if we have (near)-perfect
#                 correlations, and provide an informative warning
# YR 07 Jul 2026: representation invariants documented below; shared
#                 scatter/gather core (lav_cl_* in the kernels file);
#                 out= hooks to skip re-conversion (refactoring; no change
#                 in behavior)


# ---------------------------------------------------------------------------
# the 'implied' and '2l' representations of the model-implied moments
# ---------------------------------------------------------------------------
#
# two representations are used throughout the two-level machinery
# (this file, lav_mvnorm_cluster_kernels.R, lav_mvnorm_cluster_missing*.R,
#  and -- for conditional.x = TRUE -- lav_mvreg_cluster.R):
#
# 1) the 'implied' representation: one mean vector + covariance matrix PER
#    LEVEL, exactly as produced by lav_model_implied() and consumed by the
#    rest of lavaan (fitted, residuals, lavInspect, h1, delta method, ...):
#      - mean[[1]], cov[[1]]: the level-1 variables, i.e. ov.idx[[1]]
#        (within-only + shared 'both' variables)
#      - mean[[2]], cov[[2]]: the level-2 variables, i.e. ov.idx[[2]]
#        ('both' + between-only variables)
#
# 2) the '2l' representation: the y/z partition in which the marginal
#    likelihood of two-level data is naturally expressed, where
#    y = the level-1 variables and z = the between-only variables:
#      - sigma_w  : Var(e_ij)  (y variables; within residual)
#      - sigma_b  : Var(u_j)   (y variables; only the 'both' block is
#                   nonzero)
#      - sigma_zz : Var(z_j)
#      - sigma_yz : Cov(u_j, z_j) (only the 'both' rows are nonzero)
#      - mu_y     : E(y) = mu_w + mu_b
#      - mu_z     : E(z)
#      - mu_w/mu_b: the separate within/between mean parts (see below)
#
# lav_mvn_cl_implied22l() maps 1) -> 2); lav_mvn_cl_2l2implied() maps
# 2) -> 1). both maps pass through p.tilde x p.tilde 'tilde' matrices,
# where p.tilde = the number of distinct variables across both levels:
# each level's matrices are first scattered into the tilde universe, and
# the y/z blocks are then gathered from it.
#
# invariants -- read this before touching any of the code below:
#
# * naming: list elements in the implied representation are Capitalized
#   dot.case (Mu.W, Sigma.B); elements in the 2l representation are
#   lowercase dot.case (mu_y, sigma_zz) -- the case tells you which space
#   you are in
#
# * ordering: the tilde universe puts the between-only variables LAST;
#   ov.idx[[1]] is strictly increasing and equals the ascending complement
#   of between.idx, so the y block of the 2l matrices -- gathered as
#   [-between.idx] from the tilde universe -- is ordered exactly like
#   ov.idx[[1]]; the z block is ordered like between.idx.
#   ov.idx[[2]] need NOT be increasing (it follows the level-2 variable
#   order, e.g. c(1, 3, 2)); this is harmless because the conversions only
#   use it symmetrically (scatter and gather with the same index vector),
#   so its internal order cancels out
#
# * mean folding: for the 'both' variables only the SUM mu_w + mu_b is
#   identified; implied22l() therefore folds the two parts into
#   mu_y = mu_w + mu_b, and its mu_w/mu_b outputs follow the convention
#   mu_w[both.idx] = 0 and mu_b[within.idx] = 0
#
# * 2l2implied() is used in TWO distinct roles:
#   (a) as the parameter map back (EM updates, final h1 estimates):
#       mu_w = and mu_b = are given explicitly (mu_y = NULL), and are
#       scattered back to the per-level mean vectors
#   (b) as the gradient ADJOINT (both maps are linear!): given the
#       gradient of -2*logl wrt the 2l matrices, the same gather/scatter
#       -- transposed -- yields the gradient wrt the implied matrices;
#       in this role mu_y = d(-2logl)/d(mu_y) is given, and BOTH mu_w
#       and mu_b receive the full mu_y block, because wrt the implied
#       representation d/d(mu_w[both]) = d/d(mu_b[both]) = d/d(mu_y[both])
#       (only their sum enters the likelihood).
#       do NOT zero mu_w[both.idx] inside 2l2implied(): that would break
#       role (b), producing non-symmetric (numerically differentiated)
#       Hessians -- this regressed twice before, in 0.6-5 and 0.6-18;
#       zeroing mu_w[both.idx] is a post-estimation normalization only
#
# * round trip: on the sigma parts, 2l2implied(implied22l(x)) == x
#   exactly (pure scatter/gather, no arithmetic); on the mean parts the
#   round trip reproduces x only after x itself has been normalized to
#   the folding convention above
#   (property tests: ~/semtest/claude_tests/cl_repr/)
# ---------------------------------------------------------------------------

# take model-implied mean+variance matrices, and reorder/augment them
# to facilitate computing of (log)likelihood in the two-level case

# when conditional.x = FALSE:
# - sigma_w and sigma_b: same dimensions, level-1 variables only
# - sigma_zz: level-2 variables only
# - sigma_yz: cov(level-1, level-2)
# - mu_y: level-1 variables only (mu_w + mu_b)
# - mu_w: y within  part
# - mu_b: y between part
# - mu_z: level-2 variables only
lav_mvn_cl_implied22l <- function(lp = NULL,
                                  implied = NULL,
                                  mu_w = NULL,
                                  mu_b = NULL,
                                  sigma_w = NULL,
                                  sigma_b = NULL) {
  if (!is.null(implied)) {
    # FIXME: only for single-group analysis!
    sigma_w <- implied$cov[[1]]
    mu_w <- implied$mean[[1]]

    sigma_b <- implied$cov[[2]]
    mu_b <- implied$mean[[2]]
  }

  # within/between.idx
  between_idx <- lp$between.idx[[2]]
  within_idx <- lp$within.idx[[2]]
  both_idx <- lp$both.idx[[2]]

  # ov.idx per level
  ov_idx <- lp$ov.idx

  # 'tilde' matrices: ALL variables within and between
  p_tilde <- length(unique(c(ov_idx[[1]], ov_idx[[2]])))

  # sigma blocks: shared scatter/gather core (lav_mvnorm_cluster_kernels.R)
  out <- lav_cl_sigma_22l(
    sigma_w = sigma_w, sigma_b = sigma_b, p_tilde = p_tilde,
    l1_idx = ov_idx[[1]], l2_idx = ov_idx[[2]],
    z_idx = between_idx, rm_idx = between_idx
  )

  # Mu.W.tilde
  mu_w_tilde <- numeric(p_tilde)
  mu_w_tilde[ov_idx[[1]]] <- mu_w

  # Mu.B.tilde
  mu_b_tilde <- numeric(p_tilde)
  mu_b_tilde[ov_idx[[2]]] <- mu_b

  # mean folding (see the header invariants): mu_y = mu_w + mu_b
  mu_wb_tilde <- numeric(p_tilde)
  mu_wb_tilde[within_idx] <- mu_w_tilde[within_idx]
  mu_wb_tilde[both_idx] <- (mu_b_tilde[both_idx] +
    mu_w_tilde[both_idx])

  # set Mu.W[both.idx] to zero (after we added to WB)
  mu_w_tilde[both_idx] <- 0
  # get Mu.B[both.idx] from WB
  mu_b_tilde[both_idx] <- mu_wb_tilde[both_idx]

  # map to vectors needed for loglik
  if (length(within_idx) > 0L) {
    mu_b_tilde[within_idx] <- 0
  }
  if (length(between_idx) > 0L) {
    mu_z <- mu_b_tilde[between_idx]
    mu_y <- mu_wb_tilde[-between_idx]
    mu_w_1 <- mu_w_tilde[-between_idx]
    mu_b_1 <- mu_b_tilde[-between_idx]
  } else {
    mu_z <- numeric(0L)
    mu_y <- mu_wb_tilde
    mu_w_1 <- mu_w_tilde
    mu_b_1 <- mu_b_tilde
  }

  list(
    sigma_w = out$sigma_w, sigma_b = out$sigma_b, sigma_zz = out$sigma_zz,
    sigma_yz = out$sigma_yz, mu_z = mu_z, mu_y = mu_y, mu_w = mu_w_1,
    mu_b = mu_b_1
  )
}

lav_mvn_cl_2l2implied <- function(lp,
                                  sigma_w = NULL,
                                  sigma_b = NULL,
                                  sigma_zz = NULL,
                                  sigma_yz = NULL,
                                  mu_z = NULL,
                                  mu_y = NULL,
                                  mu_w = NULL,
                                  mu_b = NULL) {
  # between.idx
  between_idx <- lp$between.idx[[2]]
  within_idx <- lp$within.idx[[2]]
  # both_idx <- lp$both.idx[[2]]

  # ov.idx per level
  ov_idx <- lp$ov.idx

  # 'tilde' matrices: ALL variables within and between
  p_tilde <- length(unique(c(ov_idx[[1]], ov_idx[[2]])))

  # gradient-adjoint role (see the header invariants): mu_y is given, and
  # BOTH mu_w and mu_b receive the full mu_y block; do NOT zero
  # mu_w[both.idx] here (non-symmetric Hessians; regressed in 0.6-5 and
  # 0.6-18) -- that is a post-estimation normalization only
  if (!is.null(mu_y)) {
    mu_b <- mu_y
    mu_w_tilde <- numeric(p_tilde)
    mu_w_tilde[ov_idx[[1]]] <- mu_y
    mu_w <- mu_w_tilde[ov_idx[[1]]]
  }

  # Mu.W
  mu_w_tilde_1 <- numeric(p_tilde)
  mu_w_tilde_1[ov_idx[[1]]] <- mu_w
  mu_w_1 <- mu_w_tilde_1[ov_idx[[1]]]

  # Mu.B
  mu_b_tilde <- numeric(p_tilde)
  mu_b_tilde[ov_idx[[1]]] <- mu_b
  mu_b_tilde[between_idx] <- mu_z
  if (length(within_idx) > 0) {
      mu_b_tilde[within_idx] <- 0
  }
  mu_b_1 <- mu_b_tilde[ov_idx[[2]]]


  # Sigma.W
  sigma_w_1 <- sigma_w

  # Sigma.B: shared scatter/gather core (lav_mvnorm_cluster_kernels.R)
  sigma_b_1 <- lav_cl_sigma_2l2(
    sigma_b = sigma_b, sigma_zz = sigma_zz, sigma_yz = sigma_yz,
    p_tilde = p_tilde, y_idx = ov_idx[[1]], z_idx = between_idx,
    l2_idx = ov_idx[[2]]
  )

  list(Mu.W = mu_w_1, Mu.B = mu_b_1, Sigma.W = sigma_w_1, Sigma.B = sigma_b_1)
}


# Mu.W, Mu.B, Sigma.W, Sigma.B are the model-implied statistics
# (not yet reordered); alternatively, a pre-converted 2l list (as returned
# by lav_mvn_cl_implied22l) may be passed as out= to avoid re-converting
lav_mvn_cl_loglik_samp_2l <- function(ylp = NULL,
                                      lp = NULL,
                                      mu_w = NULL,
                                      sigma_w = NULL,
                                      mu_b = NULL,
                                      sigma_b = NULL,
                                      sinv_method = "eigen",
                                      log2pi = FALSE,
                                      minus_two = TRUE,
                                      out = NULL) {
  # map implied to 2l matrices (unless the caller already did)
  if (is.null(out)) {
    out <- lav_mvn_cl_implied22l(
      lp = lp, mu_w = mu_w, mu_b = mu_b,
      sigma_w = sigma_w, sigma_b = sigma_b
    )
  }
  mu_y <- out$mu_y
  mu_z <- out$mu_z
  sigma_w_1 <- out$sigma_w
  sigma_b_1 <- out$sigma_b
  sigma_zz <- out$sigma_zz
  sigma_yz <- out$sigma_yz

  # Lp
  # nclusters <- lp$nclusters[[2]]
  between_idx <- lp$between.idx[[2]]
  # (weighted) counts and (effective) cluster sizes, see lav_cl_wt_counts()
  cnt <- lav_cl_wt_counts(lp)
  cluster_sizes <- cnt$cluster_sizes
  ncluster_sizes <- cnt$ncluster_sizes
  cluster_size_ns <- cnt$n_s

  # Y1 samplestats
  if (length(between_idx) > 0L) {
    s_pw <- ylp[[2]]$Sigma.W[-between_idx, -between_idx, drop = FALSE]
  } else {
    s_pw <- ylp[[2]]$Sigma.W
  }

  # Y2 samplestats
  cov_d <- ylp[[2]]$cov.d
  mean_d <- ylp[[2]]$mean.d

  # common parts:
  sigma_w_inv <- lav_mat_sym_inverse(
    s = sigma_w_1,
    logdet = TRUE, sinv_method = sinv_method
  )
  sigma_w_logdet <- attr(sigma_w_inv, "logdet")
  attr(sigma_w_inv, "logdet") <- NULL

  if (length(between_idx) > 0L) {
    sigma_zz_inv <- lav_mat_sym_inverse(
      s = sigma_zz,
      logdet = TRUE, sinv_method = sinv_method
    )
    sigma_zz_logdet <- attr(sigma_zz_inv, "logdet")
    attr(sigma_zz_inv, "logdet") <- NULL
    sigma_yz_zi <- sigma_yz %*% sigma_zz_inv
    sigma_zi_zy <- t(sigma_yz_zi)
    sigma_b_z <- sigma_b_1 - sigma_yz %*% sigma_zi_zy
  } else {
    sigma_zz_logdet <- 0
    sigma_b_z <- sigma_b_1
  }

  # min 2* logliklihood
  l <- numeric(ncluster_sizes) # logdet
  m_b <- numeric(ncluster_sizes) # between qf
  for (clz in seq_len(ncluster_sizes)) {
    # cluster size
    nj <- cluster_sizes[clz]

    # data between
    y2yc <- (cov_d[[clz]] + tcrossprod(mean_d[[clz]] - c(mu_z, mu_y)))

    # FIXME: avoid reorder/b.idx, so we can use between.idx
    if (length(between_idx) > 0L) {
      b_idx <- seq_along(lp$between.idx[[2]])
      y2yc_zz <- y2yc[b_idx, b_idx, drop = FALSE]
      y2yc_yz <- y2yc[-b_idx, b_idx, drop = FALSE]
      y2yc_yy <- y2yc[-b_idx, -b_idx, drop = FALSE]
    } else {
      y2yc_yy <- y2yc
    }

    # construct sigma.j
    sigma_j <- (nj * sigma_b_z) + sigma_w_1
    sigma_j_inv <- lav_mat_sym_inverse(
      s = sigma_j,
      logdet = TRUE, sinv_method = sinv_method
    )
    sigma_j_logdet <- attr(sigma_j_inv, "logdet")
    attr(sigma_j_inv, "logdet") <- NULL

    # check: what if sigma.j is non-pd? should not happen
    # (new in 0.7-1: return +Inf (-2*logl) or NA (logl) right away, instead
    #  of silently propagating NaN; matches the missing-data version)
    if (is.na(sigma_j_logdet)) {
      if (minus_two) {
        return(+Inf)
      } else {
        return(as.numeric(NA))
      }
    }

    # logdet -- between only
    l[clz] <- (sigma_zz_logdet + sigma_j_logdet)

    if (length(between_idx) > 0L) {
      # part 1 -- zz
      sigma_ji_yz_zi <- sigma_j_inv %*% sigma_yz_zi
      vinv_11 <- sigma_zz_inv + nj * (sigma_zi_zy %*% sigma_ji_yz_zi)
      q_zz <- sum(vinv_11 * y2yc_zz)

      # part 2 -- yz
      q_yz <- -nj * sum(sigma_ji_yz_zi * y2yc_yz)
    } else {
      q_zz <- q_yz <- 0
    }

    # part 5 -- yyc
    q_yyc <- -nj * sum(sigma_j_inv * y2yc_yy)

    # qf -- between only
    m_b[clz] <- q_zz + 2 * q_yz - q_yyc
  }
  # q.yya + q.yyb
  # the reason why we multiply the trace by 'N - nclusters' is
  # S.PW has been divided by 'N - nclusters'
  # (with cluster weights: sum_j w_j (n_j - 1))
  q_w <- (cnt$nobs - cnt$nclusters) * sum(sigma_w_inv * s_pw)
  # logdet within part
  l_w <- (cnt$nobs - cnt$nclusters) * sigma_w_logdet

  # -2*times logl (without the constant)
  loglik <- sum(l * cluster_size_ns) + sum(m_b * cluster_size_ns) + q_w + l_w

  # functions below compute -2 * logl
  if (!minus_two) {
    loglik <- loglik / (-2)
  }

  # constant
  # Note: total 'N' = (nobs * #within vars) + (nclusters * #between vars)
  if (log2pi) {
    log_2pi <- log(2 * pi)
    n_within <- length(c(lp$both.idx[[2]], lp$within.idx[[2]]))
    n_between <- length(lp$between.idx[[2]])
    p <- cnt$nobs * n_within + cnt$nclusters * n_between
    constant <- -(p * log_2pi) / 2
    loglik <- loglik + constant
  }

  # loglik.x (only if loglik is requested)
  if (length(unlist(lp$ov.x.idx)) > 0L && log2pi && !minus_two) {
    loglik <- loglik - ylp[[2]]$loglik.x
  }

  loglik
}


# first derivative -2*logl wrt Mu.W, Mu.B, Sigma.W, Sigma.B
lav_mvn_cl_dlogl_2l_samp <- function(ylp = NULL,
                                     lp = NULL,
                                     mu_w = NULL,
                                     sigma_w = NULL,
                                     mu_b = NULL,
                                     sigma_b = NULL,
                                     return_list = FALSE,
                                     sinv_method = "eigen") {
  lav_mvn_cl_grad_engine(
    ylp = ylp, lp = lp,
    mu_w = mu_w, sigma_w = sigma_w,
    mu_b = mu_b, sigma_b = sigma_b,
    score_mode = FALSE, return_list = return_list,
    sinv_method = sinv_method
  )
}

# cluster-wise scores -2*logl wrt Mu.W, Mu.B, Sigma.W, Sigma.B
lav_mvn_cl_sc_2l <- function(y1 = NULL,
                             ylp = NULL,
                             lp = NULL,
                             mu_w = NULL,
                             sigma_w = NULL,
                             mu_b = NULL,
                             sigma_b = NULL,
                             sinv_method = "eigen") {
  lav_mvn_cl_grad_engine(
    ylp = ylp, y1 = y1, lp = lp,
    mu_w = mu_w, sigma_w = sigma_w,
    mu_b = mu_b, sigma_b = sigma_b,
    score_mode = TRUE,
    sinv_method = sinv_method
  )
}


# first-order information: outer crossprod of scores per cluster
lav_mvn_cl_info_firstorder <- function(y1 = NULL,
                                       ylp = NULL,
                                       lp = NULL,
                                       mu_w = NULL,
                                       sigma_w = NULL,
                                       mu_b = NULL,
                                       sigma_b = NULL,
                                       x_idx = NULL,
                                       divide_by_two = FALSE,
                                       sinv_method = "eigen") {
  # n <- NROW(y1)

  scores <- lav_mvn_cl_sc_2l(
    y1 = y1,
    ylp = ylp,
    lp = lp,
    mu_w = mu_w,
    sigma_w = sigma_w,
    mu_b = mu_b,
    sigma_b = sigma_b,
    sinv_method = sinv_method
  )

  # divide by 2 (if we want scores wrt objective function)
  if (divide_by_two) {
    scores <- scores / 2
  }

  # unit information
  information <- crossprod(scores) / lp$nclusters[[2]]

  # if x.idx, set rows/cols to zero
  information <- lav_mvn_cl_zero_x_idx(information,
    lp = lp, mu_w = mu_w, mu_b = mu_b, x_idx = x_idx
  )

  information
}

# expected information 'h1' model
# order: mu_w within, vech(sigma_w) within, mu_b between, vech(sigma_b) between
# mu_w rows/cols that are splitted within/between are forced to zero
lav_mvn_cl_info_expected <- function(lp = NULL,
                                     mu_w = NULL,
                                     sigma_w = NULL,
                                     mu_b = NULL,
                                     sigma_b = NULL,
                                     x_idx = integer(0L),
                                     sinv_method = "eigen") {
  # translate to internal matrices
  out <- lav_mvn_cl_implied22l(
    lp = lp,
    mu_w = mu_w, mu_b = mu_b,
    sigma_w = sigma_w, sigma_b = sigma_b
  )
  # mu_y <- out$mu_y
  # mu_z <- out$mu_z
  sigma_w_1 <- out$sigma_w
  sigma_b_1 <- out$sigma_b
  sigma_zz <- out$sigma_zz
  sigma_yz <- out$sigma_yz

  # create Delta.W.tilde, Delta.B.tilde
  ov_idx <- lp$ov.idx
  nw <- length(ov_idx[[1]])
  nb <- length(ov_idx[[2]])
  p_tilde <- length(unique(c(ov_idx[[1]], ov_idx[[2]])))
  p_tilde_star <- p_tilde * (p_tilde + 1) / 2
  npar <- p_tilde + p_tilde_star
  vidx <- lav_cl_vech_blocks(
    p_tilde = p_tilde, l1_idx = ov_idx[[1]], l2_idx = ov_idx[[2]]
  )
  w_idx <- vidx$l1
  b_idx <- vidx$l2

  delta_w_tilde <- matrix(0, npar, npar)
  delta_b_tilde <- matrix(0, npar, npar)
  delta_w_tilde[
    c(ov_idx[[1]], w_idx + p_tilde),
    c(ov_idx[[1]], w_idx + p_tilde)
  ] <- diag(nw + nw * (nw + 1) / 2)
  delta_b_tilde[
    c(ov_idx[[2]], b_idx + p_tilde),
    c(ov_idx[[2]], b_idx + p_tilde)
  ] <- diag(nb + nb * (nb + 1) / 2)
  delta_w_tilde <- cbind(delta_w_tilde, matrix(0, npar, npar))
  delta_b_tilde <- cbind(matrix(0, npar, npar), delta_b_tilde)

  # (weighted) counts, see lav_cl_wt_counts()
  cnt <- lav_cl_wt_counts(lp)
  nobs <- cnt$nobs
  nclusters <- cnt$nclusters

  # sum over the cluster sizes of n_s * t(Delta.j) I(Omega.j) Delta.j
  information_j <- lav_mvn_cl_info_omega_j_loop(
    lp = lp, sigma_w_1 = sigma_w_1, sigma_b_1 = sigma_b_1,
    sigma_zz = sigma_zz, sigma_yz = sigma_yz,
    delta_w_tilde = delta_w_tilde, delta_b_tilde = delta_b_tilde
  )

  sigma_w_inv <- lav_mat_sym_inverse(
    s = sigma_w, logdet = FALSE,
    sinv_method = sinv_method
  )
  # create Sigma.W.inv.tilde
  sigma_w_inv_tilde <- matrix(0, p_tilde, p_tilde)
  sigma_w_inv_tilde[ov_idx[[1]], ov_idx[[1]]] <- sigma_w_inv

  # (the deviations from the cluster means contain no information about
  # the means: all the information about mu_w is in the cluster means)
  i11_w <- matrix(0, p_tilde, p_tilde)
  i22_w <- lav_mvn_kron_dup_half(sigma_w_inv_tilde)
  i_w <- lav_mat_bdiag(i11_w, i22_w)
  information_w <- (nobs - nclusters) *
    (t(delta_w_tilde) %*% i_w %*% delta_w_tilde)

  # unit information
  information_tilde <- 1 / lp$nclusters[[2]] * (information_w + information_j)

  # force zero for means both.idx in within part
  information_tilde[lp$both.idx[[2]], ] <- 0
  information_tilde[, lp$both.idx[[2]]] <- 0

  # if x.idx, set rows/cols to zero
  if (length(x_idx) > 0L) {
    xw_idx <- c(
      x_idx,
      p_tilde + lav_mat_vech_which_idx(n = p_tilde, idx = x_idx)
    )
    xb_idx <- npar + xw_idx
    all_idx <- c(xw_idx, xb_idx)
    information_tilde[all_idx, ] <- 0
    information_tilde[, all_idx] <- 0
  }

  # remove redundant rows/cols
  ok_idx <- c(
    ov_idx[[1]],
    w_idx + p_tilde,
    npar + ov_idx[[2]],
    npar + b_idx + p_tilde
  )

  information <- information_tilde[ok_idx, ok_idx, drop = FALSE]

  information
}


# expected information -- delta
# for non-saturated models only
lav_mvn_cl_info_expected_delta <- function(lp = NULL,
                                           delta = NULL,
                                           mu_w = NULL,
                                           sigma_w = NULL,
                                           mu_b = NULL,
                                           sigma_b = NULL,
                                           sinv_method = "eigen") {
  # translate to internal matrices
  out <- lav_mvn_cl_implied22l(
    lp = lp,
    mu_w = mu_w, mu_b = mu_b,
    sigma_w = sigma_w, sigma_b = sigma_b
  )
  # mu_y <- out$mu_y
  # mu_z <- out$mu_z
  sigma_w_1 <- out$sigma_w
  sigma_b_1 <- out$sigma_b
  sigma_zz <- out$sigma_zz
  sigma_yz <- out$sigma_yz

  # Delta -- this group
  npar <- NCOL(delta)

  # create Delta.W.tilde, Delta.B.tilde
  ov_idx <- lp$ov.idx
  nw <- length(ov_idx[[1]])
  nw_star <- nw * (nw + 1) / 2
  nb <- length(ov_idx[[2]])

  delta_w <- delta[1:(nw + nw_star), , drop = FALSE]
  delta_b <- delta[-(1:(nw + nw_star)), , drop = FALSE]

  p_tilde <- length(unique(c(ov_idx[[1]], ov_idx[[2]])))
  p_tilde_star <- p_tilde * (p_tilde + 1) / 2
  delta_w_tilde_mu <- matrix(0, p_tilde, npar)
  delta_w_tilde_sigma <- matrix(0, p_tilde_star, npar)
  delta_b_tilde_mu <- matrix(0, p_tilde, npar)
  delta_b_tilde_sigma <- matrix(0, p_tilde_star, npar)

  delta_w_tilde_mu[ov_idx[[1]], ] <- delta_w[1:nw, ]
  delta_b_tilde_mu[ov_idx[[2]], ] <- delta_b[1:nb, ]

  # correct Delta to reflect Mu.W[ both.idx ] is added to Mu.B[ both.idx ]
  # changed in 0.6-5
  delta_b_tilde_mu[lp$both.idx[[2]], ] <-
    (delta_b_tilde_mu[lp$both.idx[[2]], ] +
      delta_w_tilde_mu[lp$both.idx[[2]], ])
  delta_w_tilde_mu[lp$both.idx[[2]], ] <- 0


  vidx <- lav_cl_vech_blocks(
    p_tilde = p_tilde, l1_idx = ov_idx[[1]], l2_idx = ov_idx[[2]]
  )
  delta_w_tilde_sigma[vidx$l1, ] <- delta_w[-(1:nw), ]
  delta_b_tilde_sigma[vidx$l2, ] <- delta_b[-(1:nb), ]

  delta_w_tilde <- rbind(delta_w_tilde_mu, delta_w_tilde_sigma)
  delta_b_tilde <- rbind(delta_b_tilde_mu, delta_b_tilde_sigma)

  # (weighted) counts, see lav_cl_wt_counts()
  cnt <- lav_cl_wt_counts(lp)
  nobs <- cnt$nobs
  nclusters <- cnt$nclusters

  # sum over the cluster sizes of n_s * t(Delta.j) I(Omega.j) Delta.j
  information_j <- lav_mvn_cl_info_omega_j_loop(
    lp = lp, sigma_w_1 = sigma_w_1, sigma_b_1 = sigma_b_1,
    sigma_zz = sigma_zz, sigma_yz = sigma_yz,
    delta_w_tilde = delta_w_tilde, delta_b_tilde = delta_b_tilde
  )

  sigma_w_inv <- lav_mat_sym_inverse(
    s = sigma_w_1, logdet = FALSE,
    sinv_method = sinv_method
  )
  # (the deviations from the cluster means contain no information about
  # the means: all the information about mu_w is in the cluster means)
  i11_w <- matrix(0, nrow(sigma_w_inv), ncol(sigma_w_inv))
  i22_w <- lav_mvn_kron_dup_half(sigma_w_inv)
  i_w <- lav_mat_bdiag(i11_w, i22_w)

  information_w <- (nobs - nclusters) * (t(delta_w) %*% i_w %*% delta_w)

  # unit information
  information <- 1 / lp$nclusters[[2]] * (information_w + information_j)


  information
}


# observed information
# order: mu_w within, vech(sigma_w) within, mu_b between, vech(sigma_b) between
# mu_w rows/cols that are splitted within/between are forced to zero
#
# numerical approximation (for now)
lav_mvn_cl_info_observed <- function(lp = NULL,
                                     ylp = NULL,
                                     mu_w = NULL,
                                     sigma_w = NULL,
                                     mu_b = NULL,
                                     sigma_b = NULL,
                                     x_idx = integer(0L),
                                     sinv_method = "eigen") {
  lav_mvn_cl_info_obs_engine(
    lp = lp,
    mu_w = mu_w, sigma_w = sigma_w,
    mu_b = mu_b, sigma_b = sigma_b,
    x_idx = x_idx, sinv_method = sinv_method,
    dlogl_fn = lav_mvn_cl_dlogl_2l_samp,
    dlogl_args = list(ylp = ylp)
  )
}

# estimate ML estimates of Mu.W, Mu.B, Sigma.W, Sigma.B
# using the EM algorithm
#
# per cluster-SIZE
#
lav_mvn_cl_em_sat <- function(ylp = NULL,
                              lp = NULL,
                              tol = 1e-04, # = em.h1.args$tol
                              max_iter = 5000L, # = em.h1.args$max_iter
                              min_variance = 1e-05,
                              acceleration = "none") {
  # lavdata
  between_idx <- lp$between.idx[[2]]
  # within_idx <- lp$within.idx[[2]]
  y2 <- ylp[[2]]$Y2

  # starting values: zero means, identity covariance matrices
  ov_idx <- lp$ov.idx
  sigma_w_1 <- diag(length(ov_idx[[1]]))
  sigma_b_1 <- diag(length(ov_idx[[2]]))
  mu_w_1 <- numeric(length(ov_idx[[1]]))
  mu_b_1 <- numeric(length(ov_idx[[2]]))

  # report initial fx
  fx <- lav_mvn_cl_loglik_samp_2l(
    ylp = ylp, lp = lp,
    mu_w = mu_w_1, sigma_w = sigma_w_1,
    mu_b = mu_b_1, sigma_b = sigma_b_1,
    sinv_method = "eigen", log2pi = TRUE, minus_two = FALSE
  )

  # if verbose, report
  if (lav_verbose()) {
    cat(
      "EM iter:", sprintf("%3d", 0),
      " fx =", sprintf("%17.10f", fx),
      "\n"
    )
  }

  # translate to internal matrices
  out <- lav_mvn_cl_implied22l(
    lp = lp,
    mu_w = mu_w_1, sigma_w = sigma_w_1, mu_b = mu_b_1, sigma_b = sigma_b_1
  )
  # mu_y <- out$mu_y
  mu_z <- out$mu_z
  mu_w <- out$mu_w
  mu_b <- out$mu_b
  sigma_w <- out$sigma_w
  sigma_b <- out$sigma_b
  sigma_zz <- out$sigma_zz
  sigma_yz <- out$sigma_yz

  # mu_z and sigma_zz can be computed beforehand
  if (length(between_idx) > 0L) {
    z <- y2[, between_idx, drop = FALSE]
    if (!is.null(lp$cluster_weights)) {
      # cluster sampling weights
      tmp <- stats::cov.wt(z, wt = lp$cluster_weights, method = "ML")
      mu_z <- tmp$center
      sigma_zz <- tmp$cov
    } else {
      mu_z <- colMeans(z, na.rm = TRUE)
      sigma_zz <- cov(z, use = "pairwise.complete.obs") *
                              (lp$nclusters[[2]] - 1L) / lp$nclusters[[2]]
    }
    # sigma_zz <- 1/Lp$nclusters[[2]] * crossprod(Z) - tcrossprod(mu_z)
    # Y1Y1 <- Y1Y1[-between.idx, -between.idx, drop=FALSE]
  }

  # pack/unpack the internal parameter vector (structural zeros stay zero
  # under linear extrapolation, so we simply pack the full matrices)
  n_w <- length(mu_w)
  n_b <- length(mu_b)
  n_z <- length(mu_z)
  em_pack <- function(mu_w, mu_b, sigma_w, sigma_b, sigma_yz) {
    c(mu_w, mu_b, lav_mat_vech(sigma_w), lav_mat_vech(sigma_b),
      as.vector(sigma_yz))
  }
  em_unpack <- function(theta) {
    i <- 0L
    mu_w <- theta[i + seq_len(n_w)]; i <- i + n_w
    mu_b <- theta[i + seq_len(n_b)]; i <- i + n_b
    sigma_w <- lav_mat_vech_rev(theta[i + seq_len(n_w * (n_w + 1) / 2)])
    i <- i + n_w * (n_w + 1) / 2
    sigma_b <- lav_mat_vech_rev(theta[i + seq_len(n_b * (n_b + 1) / 2)])
    i <- i + n_b * (n_b + 1) / 2
    sigma_yz <- matrix(theta[i + seq_len(n_w * n_z)], n_w, n_z)
    list(mu_w = mu_w, mu_b = mu_b, sigma_w = sigma_w, sigma_b = sigma_b,
         sigma_yz = sigma_yz)
  }

  # one EM step: theta -> theta' (mu_z and sigma_zz stay fixed)
  em_step <- function(theta) {
    th <- em_unpack(theta)
    estep <- lav_mvn_cl_em_estepb( # Y1 = Y1,
      ylp = ylp,
      lp = lp,
      sigma_w = th$sigma_w,
      sigma_b = th$sigma_b,
      mu_w = th$mu_w,
      mu_b = th$mu_b,
      sigma_yz = th$sigma_yz,
      sigma_zz = sigma_zz,
      mu_z = mu_z
    )

    # mstep
    sigma_w_new <- estep$sigma_w

    # check for (near-zero) variances at the within level, and set
    # them to min.variance
    zero_var <- which(diag(estep$sigma_w) < min_variance)
    if (length(zero_var) > 0L) {
      sigma_w_new[, zero_var] <- 0
      sigma_w_new[zero_var, ] <- 0
      diag(sigma_w_new)[zero_var] <- min_variance
    }

    em_pack(estep$mu_w, estep$mu_b, sigma_w_new, estep$sigma_b,
            estep$sigma_yz)
  }

  # loglikelihood at theta -- the state is already in 2l form, so we can
  # skip the 2l -> implied -> 2l round trip (mu_y = mu_w + mu_b, with
  # mu_b[within-only] structurally zero; see the header invariants)
  em_logl <- function(theta) {
    th <- em_unpack(theta)
    out <- list(
      sigma_w = th$sigma_w, sigma_b = th$sigma_b,
      sigma_zz = sigma_zz, sigma_yz = th$sigma_yz,
      mu_z = mu_z, mu_y = th$mu_w + th$mu_b,
      mu_w = th$mu_w, mu_b = th$mu_b
    )
    lav_mvn_cl_loglik_samp_2l(
      ylp = ylp, lp = lp,
      sinv_method = "eigen", log2pi = TRUE, minus_two = FALSE,
      out = out
    )
  }

  # EM iterations
  theta <- em_pack(mu_w, mu_b, sigma_w, sigma_b, sigma_yz)
  if (acceleration %in% c("squarem", "qn")) {
    accel_fn <- if (acceleration == "qn") lav_em_qn else lav_em_squarem
    out_em <- accel_fn(
      theta = theta, step_fn = em_step, logl_fn = em_logl,
      fx0 = fx, tol = tol, max_iter = max_iter
    )
    theta <- out_em$theta
    fx <- out_em$fx
    converged <- out_em$converged
  } else {
    fx_old <- fx
    converged <- FALSE
    for (i in 1:max_iter) {
      theta <- em_step(theta)
      fx <- em_logl(theta)

      # fx.delta
      fx_delta <- fx - fx_old

      # check if fx.delta is finite
      if (!is.finite(fx_delta)) {
        # not good ... something is very wrong; perhaps near-singular
        # matrices?
        th <- em_unpack(theta)
        cat("\n")
        cat("FATAL problem: dumping Sigma.W and Sigma.B matrices:\n\n")
        cat("Sigma.W:\n")
        print(th$sigma_w)
        cat("\n")
        cat("Sigma.B:\n")
        print(th$sigma_b)
        cat("\n")
        lav_msg_stop(gettext(
          "EM steps of the saturated (H1) model failed; some matrices may
           be singular; please check your data for (near-)perfect
           correlations."))
      }

      # what if fx.delta is negative?
      if (fx_delta < 0) {
        lav_msg_warn(gettext(
          "logl decreased during EM steps of the saturated (H1) model"))
      }

      if (lav_verbose()) {
        cat(
          "EM iter:", sprintf("%3d", i),
          " fx =", sprintf("%17.10f", fx),
          " fx.delta =", sprintf("%9.8f", fx_delta),
          "\n"
        )
      }

      # convergence check
      if (fx_delta < tol) {
        converged <- TRUE
        break
      } else {
        fx_old <- fx
      }
    }
  } # EM iterations

  # warning?
  if (!converged) {
    lav_msg_warn(gettext(
      "Maximum number of iterations reached when computing the sample
       moments of the saturated (H1) model using EM; increase the max_iter
       element of the em_h1_args= argument to increase the number of
       iterations"))
  }

  # final implied matrices
  th <- em_unpack(theta)
  implied2 <- lav_mvn_cl_2l2implied(
    lp = lp,
    sigma_w = th$sigma_w, sigma_b = th$sigma_b,
    sigma_zz = sigma_zz, sigma_yz = th$sigma_yz,
    mu_z = mu_z,
    mu_y = NULL, mu_w = th$mu_w, mu_b = th$mu_b
  )

  list(
    Sigma.W = implied2$Sigma.W, Sigma.B = implied2$Sigma.B,
    Mu.W = implied2$Mu.W, Mu.B = implied2$Mu.B, logl = fx
  )
}


# the split of the means of the variables that appear at both levels, for
# the E-step of the EM algorithm of the fitted (h0) model
#
# in the likelihood, only the sum mu_w + mu_b is identified for these
# variables, and lav_mvn_cl_implied22l() folds the two parts (mu_w = 0,
# mu_b = the sum); but in the complete-data model of the EM algorithm, the
# split matters: the random effects v_j have mean Mu.B, and the M-step model
# may imply a nonzero within mean for these variables (for example, with a
# within-only covariate x that has a nonzero mean: y = lambda * f, f ~ x);
# the E-step must therefore use the split that is implied by the model;
# otherwise, the expected complete-data means are not consistent with the
# M-step model, and the EM iterations do not converge to the ML solution
# (before 0.7-4, the folded means were used)
#
# out: the 2l list returned by lav_mvn_cl_implied22l(); mu_w: the
# model-implied within mean vector (same order as out$mu_w)
lav_mvn_cl_em_unfold_means <- function(out = NULL, mu_w = NULL) {
  mu_w <- as.numeric(mu_w)
  out$mu_b <- out$mu_b - (mu_w - out$mu_w)
  out$mu_w <- mu_w
  out
}

# EM for the fitted (h0) model: E-step = lav_mvn_cl_em_estepb() (or the
# missing-data engine), M-step = fit the two-group model to the expected
# complete-data moments
lav_mvn_cl_em_h0 <- function(lavsamplestats = NULL,
                             lavdata = NULL,
                             lavimplied = NULL,
                             lavpartable = NULL,
                             lavmodel = NULL,
                             lavoptions = NULL,
                             verbose_x = FALSE,
                             fx_tol = 1e-08,
                             dx_tol = 1e-05,
                             max_iter = 5000,
                             mstep_max_iter = 10000L,
                             mstep_rel_tol = 1e-10,
                             mstep_verbose = FALSE, # = em.args$verbose
                             acceleration = "none",
                             fused = TRUE, # = em.args$fused
                             # optim.fix.saturated: positions (in the packed
                             # parameter vector) and h1 values of the free
                             # parameters of a saturated block (within or
                             # between); these are held fixed at their h1
                             # values throughout the EM, exactly as the
                             # NLMINB path does (see lav_model_est())
                             sat_x_idx = integer(0L),
                             sat_x_value = numeric(0L)) {
  if (is.null(fused)) {
    fused <- TRUE
  }
  fix_sat <- length(sat_x_idx) > 0L
  # single group only for now
  stopifnot(lavdata@ngroups == 1L)

  # lavdata
  lp <- lavdata@Lp[[1]] # first group only (for now)
  ov_names_l <- lavdata@ov.names.l[[1]] # first group only (for now)
  # y1 <- lavdata@X[[1]] # first group only
  ylp <- lavsamplestats@YLp[[1]] # first group only

  between_idx <- lp$between.idx[[2]]
  y2 <- ylp[[2]]$Y2

  # missing data? use the missing-data E-step machinery (the same
  # engine as the saturated h1 EM: in the E-step, we integrate over both
  # the cluster random effects and the missing values); new in 0.7-1
  missing_flag <- lavsamplestats@missing.flag
  if (missing_flag) {
    y1 <- lavdata@X[[1]] # first group only (for now)
    mp <- lavdata@Mp[[1]]
    loglik_x <- ylp[[2]]$loglik.x
    if (is.null(loglik_x)) {
      loglik_x <- 0
    }
    mi_engine <- lav_mvn_cl_mi_em_engine(
      y1 = y1, y2 = y2, lp = lp, mp = mp, loglik_x = loglik_x
    )
  }

  # initial values
  x_current <- lav_model_get_parameters(lavmodel)

  # pin the saturated block(s) at their h1 values from the very start, and
  # force the implied moments to be recomputed from the pinned parameters
  if (fix_sat) {
    x_current[sat_x_idx] <- sat_x_value
    lavmodel <- lav_model_set_parameters(lavmodel, x = x_current)
    lavimplied <- NULL
  }

  # implied
  if (is.null(lavimplied)) {
    lavimplied <- lav_model_implied(lavmodel)
  }

  # TODO: what if current 'starting' parameters imply a non-pd sigma_b?

  # report initial fx
  if (missing_flag) {
    fx <- lav_mvn_cl_mi_loglik_samp_2l(
      y1 = y1, y2 = y2, lp = lp, mp = mp,
      mu_w = lavimplied$mean[[1]], sigma_w = lavimplied$cov[[1]],
      mu_b = lavimplied$mean[[2]], sigma_b = lavimplied$cov[[2]],
      loglik_x = loglik_x, log2pi = TRUE, minus_two = FALSE
    )
  } else {
    fx <- lav_mvn_cl_loglik_samp_2l(
      ylp = ylp, lp = lp,
      mu_w = lavimplied$mean[[1]], sigma_w = lavimplied$cov[[1]],
      mu_b = lavimplied$mean[[2]], sigma_b = lavimplied$cov[[2]],
      sinv_method = "eigen", log2pi = TRUE, minus_two = FALSE
    )
  }

  # if verbose, report
  if (lav_verbose()) {
    cat(
      "EM iter:", sprintf("%3d", 0),
      " fx =", sprintf("%17.10f", fx),
      "\n"
    )
  }

  # initial state for the (complete-data) plain EM iterations below
  if (!missing_flag) {
    # translate to internal matrices
    out <- lav_mvn_cl_implied22l(
      lp = lp,
      mu_w = lavimplied$mean[[1]], sigma_w = lavimplied$cov[[1]],
      mu_b = lavimplied$mean[[2]], sigma_b = lavimplied$cov[[2]]
    )
    # the split of the means that is implied by the model (see
    # lav_mvn_cl_em_unfold_means())
    out <- lav_mvn_cl_em_unfold_means(out, mu_w = lavimplied$mean[[1]])
    # mu_y <- out$mu_y
    mu_z <- out$mu_z
    mu_w <- out$mu_w
    mu_b <- out$mu_b
    sigma_w <- out$sigma_w
    sigma_b <- out$sigma_b
    sigma_zz <- out$sigma_zz
    sigma_yz <- out$sigma_yz

    # mu_z and sigma_zz can be computed beforehand
    if (length(between_idx) > 0L) {
      z <- y2[, between_idx, drop = FALSE]
      if (!is.null(lp$cluster_weights)) {
        # cluster sampling weights
        tmp <- stats::cov.wt(z, wt = lp$cluster_weights, method = "ML")
        mu_z <- tmp$center
        sigma_zz <- tmp$cov
      } else {
        mu_z <- colMeans(y2)[between_idx]
        sigma_zz <- cov(z) * (lp$nclusters[[2]] - 1L) / lp$nclusters[[2]]
      }
      # sigma_zz <- 1/Lp$nclusters[[2]] * crossprod(Z) - tcrossprod(mu_z)
      # Y1Y1 <- Y1Y1[-between.idx, -between.idx, drop=FALSE]
    }
  }

  # M-step model: a two-group version of the parameter table (template)
  mstep_partable <- lavpartable
  # if a group column exists, delete it (it will be overriden anyway)
  mstep_partable$group <- NULL
  level_idx <- which(names(mstep_partable) == "level")
  names(mstep_partable)[level_idx] <- "group"
  mstep_partable$est <- NULL
  mstep_partable$se <- NULL
  free_idx <- which(lavpartable$free > 0L)
  mstep_fixed_x <- any(lavpartable$exo == 1L)

  # pd_lv = TRUE: the M-step is also done with pd_lv = TRUE (a constrained
  # M-step), so that all EM iterates are positive definite
  pd <- NULL
  if (lav_model_pd_on(lavoptions)) {
    pd <- lav_model_pd_setup(lavmodel = lavmodel, lavpartable = lavpartable,
                             lavoptions = lavoptions)
  }
  pd_flag <- !is.null(pd)
  if (pd_flag) {
    mstep_partable <- lav_model_pd_mstep_partable(mstep_partable, pd = pd)
  }

  # M-step: fit the two-group model to the expected complete-data moments
  mstep_nobs <- lp$nclusters
  if (!is.null(lp$cluster_weights) || !is.null(lp$unit_weights)) {
    cnt <- lav_cl_wt_counts(lp)
    mstep_nobs <- list(cnt$nobs, cnt$nclusters)
  }
  em_mstep <- function(implied, x_start) {
    local_partable <- mstep_partable
    # give current values as starting values
    local_partable$ustart[free_idx] <- x_start
    # unless em.args$verbose = TRUE, suppress the (per M-step) optimizer
    # output, even when the global verbose = TRUE (so that only the
    # EM/SQUAREM cycles are shown)
    if (!mstep_verbose) {
      current_verbose <- lav_verbose()
      if (lav_verbose(FALSE)) {
        on.exit(lav_verbose(current_verbose), TRUE)
      }
    }
    lavaan(local_partable,
      sample_cov = list(
        within = implied$Sigma.W,
        between = implied$Sigma.B
      ),
      sample_mean = list(
        within = implied$Mu.W,
        between = implied$Mu.B
      ),
      # the weights of the two blocks in the M-step: the number of
      # observations and the number of clusters; with sampling weights,
      # these are the (non-integer) weighted counts sum_j w_j n*_j and
      # sum_j w_j (see lav_cl_wt_counts())
      sample_nobs = mstep_nobs,
      sample.cov.rescale = FALSE,
      control = list(
        iter.max = mstep_max_iter,
        rel.tol = mstep_rel_tol
      ),
      fixed.x = mstep_fixed_x,
      estimator = "ML",
      pd_lv = if (pd_flag) lavoptions$pd.lv else FALSE,
      warn = FALSE, # no warnings
      check.start = FALSE,
      check.post = FALSE,
      check.gradient = FALSE,
      check.vcov = FALSE,
      baseline = FALSE,
      fit.by.level = FALSE,
      h1 = FALSE,
      se = "none",
      test = "none"
    )
  }

  # one EM step as a map in the model parameter space: x -> x'
  # (E-step at the model-implied moments of x, then the M-step fit);
  # if logl = TRUE (missing data only), the observed-data loglikelihood
  # at the *input* x is attached as the "logl" attribute (a byproduct
  # of the E-step)
  em_step <- function(x, logl = FALSE) {
    lavmodel2 <- lav_model_set_parameters(lavmodel, x = x)
    implied_x <- lav_model_implied(lavmodel2)
    out2 <- lav_mvn_cl_implied22l(
      lp = lp,
      mu_w = implied_x$mean[[1]], sigma_w = implied_x$cov[[1]],
      mu_b = implied_x$mean[[2]], sigma_b = implied_x$cov[[2]]
    )
    # the split of the means of the variables that appear at both levels:
    # in the likelihood, only the sum mu_w + mu_b is identified, and
    # lav_mvn_cl_implied22l() folds the two parts (mu_w = 0, mu_b = the
    # sum); but in the complete-data model of the EM algorithm, the split
    # matters: the random effects v_j have mean Mu.B, and the M-step model
    # may imply a nonzero within mean for these variables (for example,
    # with a within-only covariate that has a nonzero mean: y = lambda * f,
    # f ~ x); the E-step must therefore use the split that is implied by
    # the model; otherwise, the expected complete-data means are not
    # consistent with the M-step model, and the EM iterations do not
    # converge to the ML solution (fixed in 0.7-4)
    out2 <- lav_mvn_cl_em_unfold_means(out2, mu_w = implied_x$mean[[1]])
    if (missing_flag) {
      # E-step + saturated update = the expected complete-data moments
      theta <- mi_engine$pack(
        out2$mu_w, out2$mu_b, out2$sigma_w, out2$sigma_b,
        out2$mu_z, out2$sigma_zz, out2$sigma_yz
      )
      theta_new <- mi_engine$step(theta, logl = logl)
      implied <- mi_engine$implied(theta_new)
    } else {
      estep <- lav_mvn_cl_em_estepb(
        ylp = ylp,
        lp = lp,
        sigma_w = out2$sigma_w,
        sigma_b = out2$sigma_b,
        mu_w = out2$mu_w,
        mu_b = out2$mu_b,
        sigma_yz = out2$sigma_yz,
        sigma_zz = out2$sigma_zz,
        mu_z = out2$mu_z
      )
      implied <- lav_mvn_cl_2l2implied(
        lp = lp,
        sigma_w = estep$sigma_w, sigma_b = estep$sigma_b,
        sigma_zz = out2$sigma_zz, sigma_yz = estep$sigma_yz,
        mu_z = out2$mu_z,
        mu_y = NULL, mu_w = estep$mu_w, mu_b = estep$mu_b
      )
    }
    rownames(implied$Sigma.W) <- ov_names_l[[1]]
    rownames(implied$Sigma.B) <- ov_names_l[[2]]
    local_fit <- em_mstep(implied, x_start = x)
    x_new <- local_fit@optim$x
    # keep the saturated block(s) pinned at their h1 values (the M-step
    # factorizes across levels, so discarding its saturated-block update
    # is equivalent to fitting only the non-saturated block)
    if (fix_sat) {
      x_new[sat_x_idx] <- sat_x_value
    }
    if (logl && missing_flag) {
      attr(x_new, "logl") <- attr(theta_new, "logl")
    }
    x_new
  }

  # loglikelihood at x
  em_logl <- function(x) {
    lavmodel2 <- lav_model_set_parameters(lavmodel, x = x)
    implied_x <- lav_model_implied(lavmodel2)
    if (missing_flag) {
      lav_mvn_cl_mi_loglik_samp_2l(
        y1 = y1, y2 = y2, lp = lp, mp = mp,
        mu_w = implied_x$mean[[1]], sigma_w = implied_x$cov[[1]],
        mu_b = implied_x$mean[[2]], sigma_b = implied_x$cov[[2]],
        loglik_x = loglik_x, log2pi = TRUE, minus_two = FALSE
      )
    } else {
      lav_mvn_cl_loglik_samp_2l(
        ylp = ylp,
        lp = lp, mu_w = implied_x$mean[[1]], sigma_w = implied_x$cov[[1]],
        mu_b = implied_x$mean[[2]], sigma_b = implied_x$cov[[2]],
        sinv_method = "eigen", log2pi = TRUE, minus_two = FALSE
      )
    }
  }

  if (acceleration %in% c("squarem", "qn")) {
    # same dual stopping rule as the plain EM iterations below: the
    # (signed!) change in the loglikelihood is smaller than fx_tol
    # (this also stops when the -- inexact -- M-step no longer makes
    # progress), or the gradient is small
    em_conv <- function(theta_old, theta, fx_old, fx) {
      if ((fx - fx_old) < fx_tol) {
        if (lav_verbose()) {
          cat("EM stopping rule reached: fx.delta < ", fx_tol, "\n")
        }
        return(TRUE)
      }
      lavmodel2 <- lav_model_set_parameters(lavmodel, x = theta)
      dx <- lav_model_grad(lavmodel2,
        lavdata = lavdata,
        lavsamplestats = lavsamplestats
      )
      if (max(abs(dx)) < dx_tol) {
        if (lav_verbose()) {
          cat("EM stopping rule reached: max.dx < ", dx_tol, "\n")
        }
        return(TRUE)
      }
      FALSE
    }
    accel_fn <- if (acceleration == "qn") lav_em_qn else lav_em_squarem
    if (pd_flag) {
      # extrapolate in the 'Cholesky' metric (always admissible)
      pd_em <- lav_model_pd_em_wrap(pd = pd, step_fn = em_step,
                                    logl_fn = em_logl, conv_fn = em_conv)
      out_em <- accel_fn(
        theta = pd_em$to_chol(x_current), step_fn = pd_em$step_fn,
        logl_fn = pd_em$logl_fn,
        fx0 = fx, conv_fn = pd_em$conv_fn, max_iter = max_iter,
        logl_dec = 0
      )
      out_em$theta <- pd_em$to_model(out_em$theta)
    } else {
      out_em <- accel_fn(
        theta = x_current, step_fn = em_step, logl_fn = em_logl,
        fx0 = fx, conv_fn = em_conv, max_iter = max_iter,
        logl_dec = 0 # inexact M-step: only accept monotone extrapolations
      )
    }
    x <- out_em$theta
    fx <- out_em$fx
    # a stall (the M-step no longer improves the loglikelihood) counts as
    # convergence, just like the signed fx.delta check in the plain
    # iterations below
    em_converged <- out_em$converged || out_em$stalled
    em_iterations <- out_em$fpeval
  } else if (missing_flag) {
    # plain EM iterations (missing data) -- driven by the em_step() map;
    # if fused = TRUE, the loglikelihood is obtained as a byproduct of
    # the E-step (looking one EM step ahead), avoiding the separate
    # em_logl() evaluations; same iterates, same stopping rule
    fx_old <- fx
    x <- x_current
    if (fused) {
      x_next <- em_step(x, logl = TRUE)
    }
    for (i in 1:max_iter) {
      if (fused) {
        x <- x_next
        attr(x, "logl") <- NULL
        x_next <- em_step(x, logl = TRUE)
        fx <- attr(x_next, "logl") # logl at the current x
      } else {
        x <- em_step(x)
        fx <- em_logl(x)
      }

      # fx.delta
      fx_delta <- fx - fx_old

      # derivatives
      lavmodel2 <- lav_model_set_parameters(lavmodel, x = x)
      dx <- lav_model_grad(lavmodel2,
        lavdata = lavdata,
        lavsamplestats = lavsamplestats
      )
      max_dx <- max(abs(dx))

      if (lav_verbose()) {
        cat(
          "EM iter:", sprintf("%3d", i),
          " fx =", sprintf("%17.10f", fx),
          " fx.delta =", sprintf("%9.8f", fx_delta),
          " max.dx = ", sprintf("%9.8f", max_dx),
          "\n"
        )
      }

      # stopping rule check
      if (fx_delta < fx_tol) {
        if (lav_verbose()) {
          cat("EM stopping rule reached: fx.delta < ", fx_tol, "\n")
        }
        break
      } else {
        fx_old <- fx
        if (verbose_x) {
          print(round(x, 3))
        }
      }

      # second stopping rule check -- derivatives
      if (max_dx < dx_tol) {
        if (lav_verbose()) {
          cat("EM stopping rule reached: max.dx < ", dx_tol, "\n")
        }
        break
      }
    } # EM iterations

    em_converged <- i < max_iter
    em_iterations <- i
  } else {
    # EM iterations
    fx_old <- fx
    for (i in 1:max_iter) {
      # E-step
      estep <- lav_mvn_cl_em_estepb(
        ylp = ylp,
        lp = lp,
        sigma_w = sigma_w,
        sigma_b = sigma_b,
        mu_w = mu_w,
        mu_b = mu_b,
        sigma_yz = sigma_yz,
        sigma_zz = sigma_zz,
        mu_z = mu_z
      )

      # back to model-implied dimensions
      implied <- lav_mvn_cl_2l2implied(
        lp = lp,
        sigma_w = estep$sigma_w, sigma_b = estep$sigma_b,
        sigma_zz = sigma_zz, sigma_yz = estep$sigma_yz,
        mu_z = mu_z,
        mu_y = NULL, mu_w = estep$mu_w, mu_b = estep$mu_b
      )
      rownames(implied$Sigma.W) <- ov_names_l[[1]]
      rownames(implied$Sigma.B) <- ov_names_l[[2]]

      # M-step
      local_fit <- em_mstep(implied, x_start = x_current)
      x_mstep <- local_fit@optim$x

      # keep the saturated block(s) pinned at their h1 values; recompute
      # the implied moments from the pinned parameters (optim.fix.saturated)
      if (fix_sat) {
        x_mstep[sat_x_idx] <- sat_x_value
        implied2 <- lav_model_implied(
          lav_model_set_parameters(lavmodel, x = x_mstep))
      } else {
        implied2 <- local_fit@implied
      }
      # translate to internal matrices -- once; reused by the loglik below
      # and as the state for the next E-step
      out <- lav_mvn_cl_implied22l(
        lp = lp,
        mu_w = implied2$mean[[1]], sigma_w = implied2$cov[[1]],
        mu_b = implied2$mean[[2]], sigma_b = implied2$cov[[2]]
      )
      fx <- lav_mvn_cl_loglik_samp_2l(
        ylp = ylp, lp = lp,
        sinv_method = "eigen", log2pi = TRUE, minus_two = FALSE,
        out = out
      )

      # fx.delta
      fx_delta <- fx - fx_old

      # derivatives
      lavmodel <- lav_model_set_parameters(lavmodel, x = x_mstep)
      dx <- lav_model_grad(lavmodel,
        lavdata = lavdata,
        lavsamplestats = lavsamplestats
      )
      max_dx <- max(abs(dx))

      if (lav_verbose()) {
        cat(
          "EM iter:", sprintf("%3d", i),
          " fx =", sprintf("%17.10f", fx),
          " fx.delta =", sprintf("%9.8f", fx_delta),
          " mstep.iter =", sprintf(
            "%3d",
            lavInspect(local_fit, "iterations")
          ),
          " max.dx = ", sprintf("%9.8f", max_dx),
          "\n"
        )
      }

      # stopping rule check
      if (fx_delta < fx_tol) {
        if (lav_verbose()) {
          cat("EM stopping rule reached: fx.delta < ", fx_tol, "\n")
        }
        break
      } else {
        fx_old <- fx
        x_current <- x_mstep
        if (verbose_x) {
          print(round(x_current, 3))
        }
      }

      # second stopping rule check -- derivatives
      if (max_dx < dx_tol) {
        if (lav_verbose()) {
          cat("EM stopping rule reached: max.dx < ", dx_tol, "\n")
        }
        break
      }

      # state for the next E-step (converted above, right after the M-step)
      # (with the split of the means that is implied by the model; see
      # lav_mvn_cl_em_unfold_means())
      out <- lav_mvn_cl_em_unfold_means(out, mu_w = implied2$mean[[1]])
      mu_z <- out$mu_z
      mu_w <- out$mu_w
      mu_b <- out$mu_b
      sigma_w <- out$sigma_w
      sigma_b <- out$sigma_b
      sigma_zz <- out$sigma_zz
      sigma_yz <- out$sigma_yz
    } # EM iterations

    x <- x_mstep
    em_converged <- i < max_iter
    em_iterations <- i
  }

  # final safeguard: the returned solution has the saturated block(s)
  # exactly at their h1 values (all EM branches funnel through here)
  if (fix_sat) {
    x[sat_x_idx] <- sat_x_value
  }

  # add attributes
  if (em_converged) {
    attr(x, "converged") <- TRUE
    attr(x, "warn.txt") <- ""
  } else {
    attr(x, "converged") <- FALSE
    attr(x, "warn.txt") <- paste("maximum number of iterations (",
      max_iter, ") ",
      "was reached without convergence.\n",
      sep = ""
    )
  }
  attr(x, "iterations") <- em_iterations
  attr(x, "control") <- list(
    em.args = list(
      max_iter = max_iter,
      fx_tol = fx_tol,
      dx_tol = dx_tol,
      acceleration = acceleration
    )
  )
  attr(fx, "fx.group") <- fx # single group for now
  attr(x, "fx") <- fx

  x
}

# get the random effects (here: expected values for cluster means)
# and optionally a standard error
lav_mvn_cl_em_estep_ranef <- function(ylp = NULL,
                                      lp = NULL,
                                      sigma_w = NULL,
                                      sigma_b = NULL,
                                      sigma_yz = NULL,
                                      sigma_zz = NULL,
                                      mu_z = NULL,
                                      mu_w = NULL,
                                      mu_b = NULL,
                                      se = FALSE) {
  # sample stats
  # nobs <- lp$nclusters[[1]]
  nclusters <- lp$nclusters[[2]]
  # (effective, if level-1 sampling weights) cluster sizes
  cluster_size <- lav_cl_wt_counts(lp)$cluster_size
  between_idx <- lp$between.idx[[2]]

  y2 <- ylp[[2]]$Y2

  nvar_y <- ncol(sigma_w)
  # nvar_z <- ncol(sigma_zz)

  mb_j <- matrix(0, nrow = nclusters, ncol = nvar_y)
  se_j <- matrix(0, nrow = nclusters, ncol = nvar_y)

  mu_y <- mu_w + mu_b

  if (length(between_idx) > 0L) {
    sigma_1 <- cbind(sigma_yz, sigma_b)
    mu <- c(mu_z, mu_y)
  } else {
    sigma_1 <- sigma_b
    mu <- mu_y
  }

  # E-step
  for (cl in seq_len(nclusters)) {
    nj <- cluster_size[cl]

    # data
    if (length(between_idx) > 0L) {
      # z comes first!
      b_j <- c(
        y2[cl, between_idx],
        y2[cl, -between_idx]
      )
      # ybar_j <- y2[cl, -between_idx]
    } else {
      b_j <- y2[cl, ]
    }

    sigma_j <- sigma_w + nj * sigma_b
    if (length(between_idx) > 0L) {
      omega_j <- rbind(
        cbind(sigma_zz, t(sigma_yz)),
        cbind(sigma_yz, 1 / nj * sigma_j)
      )
    } else {
      omega_j <- 1 / nj * sigma_j
    }
    omega_j_inv <- solve(omega_j)

    # E(v|y)
    ev <- as.numeric(mu_b + (sigma_1 %*% omega_j_inv %*% (b_j - mu)))
    mb_j[cl, ] <- ev

    if (se) {
      # Cov(v|y)
      covv <- sigma_b - (sigma_1 %*% omega_j_inv %*% t(sigma_1))

      # force symmetry
      covv <- (covv + t(covv)) / 2

      covv_diag <- diag(covv)
      nonzero_idx <- which(covv_diag > 0)

      se_j[cl, ] <- numeric(length(covv_diag))
      se_j[cl, nonzero_idx] <- sqrt(covv_diag[nonzero_idx])
    }
  }

  if (se) {
    attr(mb_j, "se") <- se_j
  }

  mb_j
}

# per cluster
# NOTE: this is the reference implementation of lav_mvn_cl_em_estepb()
#       (which loops over the cluster SIZES and is the one actually used
#        by lav_mvn_cl_em_sat/lav_mvn_cl_em_h0); it is kept for
#       verification purposes, but no longer called anywhere
lav_mvn_cl_em_estep <- function( # Y1           = NULL,
                                ylp = NULL,
                                lp = NULL,
                                sigma_w = NULL,
                                sigma_b = NULL,
                                sigma_yz = NULL,
                                sigma_zz = NULL,
                                mu_z = NULL,
                                mu_w = NULL,
                                mu_b = NULL) {
  # sample stats
  nobs <- lp$nclusters[[1]]
  nclusters <- lp$nclusters[[2]]
  cluster_size <- lp$cluster.size[[2]]
  # cluster_idx <- lp$cluster.idx[[2]]
  # within_idx <- lp$within.idx[[2]]
  between_idx <- lp$between.idx[[2]]
  # both_idx <- lp$both.idx[[2]]

  y2 <- ylp[[2]]$Y2
  y1y1 <- ylp[[2]]$Y1Y1

  nvar_y <- ncol(sigma_w)
  nvar_z <- ncol(sigma_zz)

  cw2_j <- matrix(0, nrow = nvar_y, ncol = nvar_y)
  cb_j <- matrix(0, nrow = nvar_y, ncol = nvar_y)
  mw_j <- matrix(0, nrow = nclusters, ncol = nvar_y)
  mb_j <- matrix(0, nrow = nclusters, ncol = nvar_y)
  zy_j <- matrix(0, nrow = nvar_z, ncol = nvar_y)

  mu_y <- mu_w + mu_b

  if (length(between_idx) > 0L) {
    sigma_1 <- cbind(sigma_yz, sigma_b)
    mu <- c(mu_z, mu_y)
    y1y1 <- y1y1[-between_idx, -between_idx, drop = FALSE]
  } else {
    sigma_1 <- sigma_b
    mu <- mu_y
  }

  # E-step
  for (cl in seq_len(nclusters)) {
    nj <- cluster_size[cl]

    # data
    if (length(between_idx) > 0L) {
      # z comes first!
      b_j <- c(
        y2[cl, between_idx],
        y2[cl, -between_idx]
      )
      ybar_j <- y2[cl, -between_idx]
    } else {
      ybar_j <- b_j <- y2[cl, ]
    }

    sigma_j <- sigma_w + nj * sigma_b
    if (length(between_idx) > 0L) {
      omega_j <- rbind(
        cbind(sigma_zz, t(sigma_yz)),
        cbind(sigma_yz, 1 / nj * sigma_j)
      )
    } else {
      omega_j <- 1 / nj * sigma_j
    }
    omega_j_inv <- solve(omega_j)

    # E(v|y)
    ev <- as.numeric(mu_b + (sigma_1 %*% omega_j_inv %*% (b_j - mu)))

    # Cov(v|y)
    covv <- sigma_b - (sigma_1 %*% omega_j_inv %*% t(sigma_1))

    # force symmetry
    covv <- (covv + t(covv)) / 2

    # E(vv|y) = Cov(v|y) + E(v|y)E(v|y)^T
    evv <- covv + tcrossprod(ev)

    # store for this cluster
    mw_j[cl, ] <- ybar_j - ev
    mb_j[cl, ] <- ev
    cw2_j <- cw2_j + nj * (evv - tcrossprod(ybar_j, ev)
      - tcrossprod(ev, ybar_j))
    cb_j <- cb_j + evv

    # between only
    if (length(between_idx) > 0L) {
      zy_j <- zy_j + tcrossprod(y2[cl, between_idx], ev)
    }
  }

  m_w <- 1 / nobs * colSums(mw_j * cluster_size)
  m_b <- 1 / nclusters * colSums(mb_j)
  c_b <- 1 / nclusters * cb_j
  c_w <- 1 / nobs * (y1y1 + cw2_j)
  # end of E-step

  # make symmetric (not needed here?)
  # C.b <- (C.b + t(C.b))/2
  # C.w <- (C.w + t(C.w))/2

  # between only
  if (length(between_idx) > 0L) {
    a <- 1 / nclusters * zy_j - tcrossprod(mu_z, m_b)
  }

  sigma_w <- c_w - tcrossprod(m_w)
  sigma_b <- c_b - tcrossprod(m_b)
  mu_w <- m_w
  mu_b <- m_b

  if (length(between_idx) > 0L) {
    sigma_yz <- t(a)
  }

  list(
    sigma_w = sigma_w, sigma_b = sigma_b, mu_w = mu_w, mu_b = mu_b,
    sigma_yz = sigma_yz, sigma_zz = sigma_zz, mu_z = mu_z
  )
}

# per cluster SIZE
lav_mvn_cl_em_estepb <- function( # Y1           = NULL, # not used!
                                 ylp = NULL,
                                 lp = NULL,
                                 sigma_w = NULL,
                                 sigma_b = NULL,
                                 sigma_yz = NULL,
                                 sigma_zz = NULL,
                                 mu_z = NULL,
                                 mu_w = NULL,
                                 mu_b = NULL) {
  # sample stats ((weighted) counts, see lav_cl_wt_counts(); with cluster
  # sampling weights, every sum over the clusters is a weighted sum)
  cnt <- lav_cl_wt_counts(lp)
  nobs <- cnt$nobs
  nclusters <- cnt$nclusters
  wt_j <- cnt$wt
  cluster_size <- cnt$cluster_size
  # cluster_idx <- lp$cluster.idx[[2]]
  between_idx <- lp$between.idx[[2]]
  cluster_sizes <- cnt$cluster_sizes
  ncluster_sizes <- cnt$ncluster_sizes
  n_s <- cnt$n_s

  y2 <- ylp[[2]]$Y2
  y1y1 <- ylp[[2]]$Y1Y1

  nvar_y <- ncol(sigma_w)
  nvar_z <- ncol(sigma_zz)

  mu_y <- mu_w + mu_b

  if (length(between_idx) > 0L) {
    sigma_1 <- cbind(sigma_yz, sigma_b)
    mu <- c(mu_z, mu_y)
    y1y1 <- y1y1[-between_idx, -between_idx, drop = FALSE]
  } else {
    sigma_1 <- sigma_b
    mu <- mu_y
  }

  # per cluster SIZE
  cw2_s <- matrix(0, nrow = nvar_y, ncol = nvar_y)
  cb_s <- matrix(0, nrow = nvar_y, ncol = nvar_y)
  mw_s <- matrix(0, nrow = ncluster_sizes, ncol = nvar_y)
  mb_s <- matrix(0, nrow = ncluster_sizes, ncol = nvar_y)
  zy_s <- matrix(0, nvar_z, nvar_y)

  # E-step
  for (clz in seq_len(ncluster_sizes)) {
    # cluster size
    nj <- cluster_sizes[clz]

    # data
    if (length(between_idx) > 0L) {
      # z comes first!
      b_j <- cbind(
        y2[cluster_size == nj, between_idx, drop = FALSE],
        y2[cluster_size == nj, -between_idx, drop = FALSE]
      )
      ybar_j <- y2[cluster_size == nj, -between_idx, drop = FALSE]
    } else {
      ybar_j <- b_j <- y2[cluster_size == nj, , drop = FALSE]
    }

    sigma_j <- sigma_w + nj * sigma_b
    if (length(between_idx) > 0L) {
      omega_j <- rbind(
        cbind(sigma_zz, t(sigma_yz)),
        cbind(sigma_yz, 1 / nj * sigma_j)
      )
    } else {
      omega_j <- 1 / nj * sigma_j
    }
    omega_j_inv <- solve(omega_j)
    sigma_1_j_inv <- sigma_1 %*% omega_j_inv

    # E(v|y)
    b_jc <- t(t(b_j) - mu)
    tmp <- b_jc %*% t(sigma_1_j_inv)
    ev <- t(t(tmp) + mu_b)

    # Cov(v|y)
    covv <- n_s[clz] * (sigma_b - (sigma_1_j_inv %*% t(sigma_1)))

    # force symmetry
    covv <- (covv + t(covv)) / 2

    # cluster sampling weights: weighted sums over the clusters
    if (!is.null(wt_j)) {
      ev_w <- ev * wt_j[cluster_size == nj]
      evv <- covv + crossprod(ev_w, ev)
      mw_s[clz, ] <- nj * colSums((ybar_j - ev) * wt_j[cluster_size == nj])
      mb_s[clz, ] <- colSums(ev_w)
      cw2_s <- cw2_s + nj * (evv - crossprod(ybar_j, ev_w)
        - crossprod(ev_w, ybar_j))
      cb_s <- cb_s + evv
      if (length(between_idx) > 0L) {
        zy_s <- zy_s + crossprod(y2[cluster_size == nj, between_idx,
          drop = FALSE
        ], ev_w)
      }
      next
    }

    # E(vv|y) = Cov(v|y) + E(v|y)E(v|y)^T
    evv <- covv + crossprod(ev)

    # store for this cluster SIZE
    mw_s[clz, ] <- nj * colSums(ybar_j - ev)
    mb_s[clz, ] <- colSums(ev)
    cw2_s <- cw2_s + nj * (evv - crossprod(ybar_j, ev)
      - crossprod(ev, ybar_j))
    cb_s <- cb_s + evv

    # between only
    if (length(between_idx) > 0L) {
      zy_s <- zy_s + crossprod(y2[cluster_size == nj, between_idx,
        drop = FALSE
      ], ev)
    }
  } # cluster-sizes

  m_ws <- 1 / nobs * colSums(mw_s)
  m_bs <- 1 / nclusters * colSums(mb_s)
  c_bs <- 1 / nclusters * cb_s
  c_ws <- 1 / nobs * (y1y1 + cw2_s)

  # between only
  if (length(between_idx) > 0L) {
    as_1 <- 1 / nclusters * zy_s - tcrossprod(mu_z, m_bs)
  }

  sigma_w <- c_ws - tcrossprod(m_ws)
  sigma_b <- c_bs - tcrossprod(m_bs)
  mu_w <- m_ws
  mu_b <- m_bs
  if (length(between_idx) > 0L) {
    sigma_yz <- t(as_1)
  }

  list(
    sigma_w = sigma_w, sigma_b = sigma_b, mu_w = mu_w, mu_b = mu_b,
    sigma_yz = sigma_yz, sigma_zz = sigma_zz, mu_z = mu_z
  )
}
