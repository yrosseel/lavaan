# compute model implied statistics
# per block

# YR 7 May 2022: add cov.x and mean.x if conditional.x (so that we do
#                no longer depend on SampleStats)

lav_model_implied <- function(lavmodel = NULL, glist = NULL, delta = TRUE, ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)
  stopifnot(inherits(lavmodel, "lavModel"))

  # state or final?
  if (is.null(glist)) glist <- lavmodel@GLIST

  # model-implied variance/covariance matrix ('sigma hat')
  sigma_hat <- lav_model_sigma(
    lavmodel = lavmodel, glist = glist,
    delta = delta
  )

  # model-implied mean structure ('mu hat')
  if (lavmodel@meanstructure) {
    mu_hat <- lav_model_mu(lavmodel = lavmodel, glist = glist)
  } else {
    mu_hat <- vector("list", length = lavmodel@nblocks)
  }

  # if conditional.x, slopes, cov.x, mean.x
  if (lavmodel@conditional.x) {
    slopes <- lav_model_pi(lavmodel = lavmodel, glist = glist)

    # per block, because for some blocks, cov.x may not exist
    cov_x <- vector("list", lavmodel@nblocks)
    mean_x <- vector("list", lavmodel@nblocks)
    for (b in seq_len(lavmodel@nblocks)) {
      mm_in_block <- (seq_len(lavmodel@nmat[b]) +
        cumsum(c(0, lavmodel@nmat))[b])
      mlist <- lavmodel@GLIST[mm_in_block]
      cov_x_idx <- which(names(mlist) == "cov.x")
      if (length(cov_x_idx) > 0L) {
        cov_x[[b]] <- mlist[[cov_x_idx]]
      } else {
        cov_x[[b]] <- matrix(0, 0L, 0L)
      }
      mean_x_idx <- which(names(mlist) == "mean.x")
      if (length(mean_x_idx) > 0L) {
        mean_x[[b]] <- mlist[[mean_x_idx]]
      } else {
        mean_x[[b]] <- matrix(0, 0L, 1L)
      }
    }
  } else {
    slopes <- vector("list", length = lavmodel@nblocks)
  }

  # if categorical, model-implied thresholds
  if (lavmodel@categorical) {
    th <- lav_model_th(lavmodel = lavmodel, glist = glist)
  } else {
    th <- vector("list", length = lavmodel@nblocks)
  }

  if (lavmodel@group.w.free) {
    w_idx <- which(names(lavmodel@GLIST) == "gw")
    gw <- unname(glist[w_idx])
    gw <- lapply(gw, as.numeric)
  } else {
    gw <- vector("list", length = lavmodel@nblocks)
  }

  if (lavmodel@conditional.x) {
    implied <- list(
      res.cov = sigma_hat, res.int = mu_hat,
      res.slopes = slopes, cov.x = cov_x, mean.x = mean_x,
      res.th = th, group.w = gw
    )
  } else {
    implied <- list(cov = sigma_hat, mean = mu_hat, th = th, group.w = gw)
  }

  implied
}

# convert 'conditional.x = TRUE' to 'conditional.x = FALSE'
lav_model_implied_cond2uncond <- function(lavimplied) {
  # check for res.cov
  if (is.null(lavimplied$res.cov[[1]])) {
    # already unconditional
    return(lavimplied)
  } else {
    nblocks <- length(lavimplied$res.cov)
  }

  cov_1 <- vector("list", length = nblocks)
  mean_1 <- vector("list", length = nblocks)

  # reconstruct COV/MEAN per block
  for (b in seq_len(nblocks)) {
    res_sigma <- lavimplied$res.cov[[b]]
    res_slopes <- lavimplied$res.slopes[[b]]
    res_int <- lavimplied$res.int[[b]]
    s_xx <- lavimplied$cov.x[[b]]
    m_x <- lavimplied$mean.x[[b]]

    s_yx <- res_slopes %*% s_xx
    s_xy <- t(s_yx)
    s_yy <- res_sigma + tcrossprod(s_yx, res_slopes)
    cov_1[[b]] <- rbind(cbind(s_yy, s_yx), cbind(s_xy, s_xx))

    mu_y <- as.vector(res_int + res_slopes %*% m_x)
    mu_x <- as.vector(m_x)
    mean_1[[b]] <- matrix(c(mu_y, mu_x), ncol = 1L)
  }

  # we ignore res.th for now, as we do not support categorical data
  # in the two-level setting anyway
  implied <- list(
    cov = cov_1, mean = mean_1, th = lavimplied$res.th,
    group.w = lavimplied$group.w
  )

  implied
}

# convert a 'conditional.x = TRUE' Delta matrix (the Jacobian of the
# conditional statistics with respect to the free parameters) to its
# 'conditional.x = FALSE' counterpart: the Jacobian of the unconditional
# moments, as constructed by lav_model_implied_cond2uncond()
#
# - delta: a list with one matrix per group; the rows are, per block,
#       [ vecr(cbind(res.int, res.slopes)), vech(res.cov) ]
#   (blocks stacked within a group, cfr. lav_model_delta())
# - lavimplied: the *conditional* model-implied statistics
#
# the result has, per block, the rows [ mean, vech(cov) ], where the
# variables are ordered as [y, x]; because the moments of the exogenous
# covariates (mean.x, cov.x) are fixed, the rows of the x-only elements
# are zero (just like the fixed.x = TRUE rows when conditional.x = FALSE)
#
# per block, with pi = res.slopes:
#   mu_y     = res.int + pi %*% mean.x
#   sigma_yx = pi %*% cov.x
#   sigma_yy = res.cov + pi %*% cov.x %*% t(pi)
#
# two-level models: if lavmodel is provided, the result follows the 'mean
# folding' convention of the unconditional two-level Delta (see
# lav_model_delta): the rows of the within-level means of the variables
# that are shared by both levels are added to the rows of their
# between-level means, and are then set to zero
lav_model_delta_cond2uncond <- function(delta = NULL, lavimplied = NULL,
                                        lavmodel = NULL) {
  # already unconditional?
  if (is.null(lavimplied$res.cov[[1]])) {
    return(delta)
  }
  ngroups <- length(delta)
  nblocks <- length(lavimplied$res.cov)
  blocks_per_group <- nblocks %/% ngroups

  for (g in seq_len(ngroups)) {
    delta_g <- delta[[g]]
    npar <- NCOL(delta_g)
    out_g <- vector("list", length = blocks_per_group)
    row_offset <- 0L
    for (l in seq_len(blocks_per_group)) {
      b <- (g - 1L) * blocks_per_group + l
      res_slopes <- lavimplied$res.slopes[[b]]
      s_xx <- lavimplied$cov.x[[b]]
      m_x <- lavimplied$mean.x[[b]]
      ny <- NROW(lavimplied$res.cov[[b]])
      nx <- NCOL(res_slopes)
      if (is.null(res_slopes) || nx == 0L) {
        nx <- 0L
        res_slopes <- matrix(0, ny, 0L)
        s_xx <- matrix(0, 0L, 0L)
        m_x <- numeric(0L)
      }
      m_x <- as.vector(m_x)
      n_beta <- ny * (1L + nx)
      n_cond <- n_beta + ny * (ny + 1L) / 2L
      delta_b <- delta_g[row_offset + seq_len(n_cond), , drop = FALSE]
      row_offset <- row_offset + n_cond

      p <- ny + nx
      y_idx <- seq_len(ny)
      x_idx <- ny + seq_len(nx)
      out_b <- matrix(0, nrow = p + p * (p + 1L) / 2L, ncol = npar)
      for (k in seq_len(npar)) {
        d_k <- delta_b[, k]
        if (all(d_k == 0)) {
          next
        }
        d_beta <- matrix(d_k[seq_len(n_beta)],
          nrow = ny, ncol = 1L + nx, byrow = TRUE
        )
        d_int <- d_beta[, 1L]
        d_pi <- d_beta[, -1L, drop = FALSE]
        d_res <- lav_mat_vech_rev(d_k[n_beta + seq_len(n_cond - n_beta)])

        d_mu <- numeric(p)
        d_mu[y_idx] <- d_int + as.vector(d_pi %*% m_x)

        d_syx <- d_pi %*% s_xx
        tmp <- tcrossprod(d_syx, res_slopes)
        d_sigma <- matrix(0, p, p)
        d_sigma[y_idx, y_idx] <- d_res + tmp + t(tmp)
        d_sigma[y_idx, x_idx] <- d_syx
        d_sigma[x_idx, y_idx] <- t(d_syx)

        out_b[, k] <- c(d_mu, lav_mat_vech(d_sigma))
      }
      out_g[[l]] <- out_b
    }
    # two-level: mean folding
    if (!is.null(lavmodel) && blocks_per_group == 2L) {
      fold <- lav_model_delta_fold_idx(
        lavmodel = lavmodel, g = g, cond2uncond = TRUE
      )
      if (length(fold$w_idx) > 0L) {
        out_g[[2L]][fold$b_idx, ] <-
          out_g[[2L]][fold$b_idx, , drop = FALSE] +
          out_g[[1L]][fold$w_idx, , drop = FALSE]
        out_g[[1L]][fold$w_idx, ] <- 0
      }
    }
    delta[[g]] <- do.call("rbind", out_g)
  }

  delta
}

# the Jacobian of the unconditional moments with respect to the conditional
# statistics (per group): J = d [mean, vech(cov)] / d [vecr(cbind(res.int,
# res.slopes)), vech(res.cov)], evaluated at the (conditional)
# model-implied statistics; see lav_model_delta_cond2uncond()
#
# if A is an (h1) information matrix in the unconditional statistic space,
# then t(J) %*% A %*% J is the corresponding information matrix in the
# conditional statistic space (the space of the conditional.x Delta)
#
# two-level models (lavmodel provided): J follows the mean folding
# convention (see lav_model_delta_cond2uncond); in addition, the columns
# of the within-level intercepts of the variables that are shared by both
# levels are set to zero: only the sum of the within-level and the
# between-level intercept is identified, and this sum is represented by
# the between-level intercept (so that the rows/columns of these
# within-level intercepts are zero in t(J) %*% A %*% J, just like the
# within-level means in the unconditional case)
lav_model_implied_cond2uncond_jac <- function(lavimplied = NULL,
                                              ngroups = 1L,
                                              lavmodel = NULL) {
  nblocks <- length(lavimplied$res.cov)
  blocks_per_group <- nblocks %/% ngroups
  delta <- vector("list", length = ngroups)
  for (g in seq_len(ngroups)) {
    n_cond <- 0L
    for (l in seq_len(blocks_per_group)) {
      b <- (g - 1L) * blocks_per_group + l
      ny <- NROW(lavimplied$res.cov[[b]])
      nx <- NCOL(lavimplied$res.slopes[[b]])
      if (is.null(lavimplied$res.slopes[[b]])) {
        nx <- 0L
      }
      n_cond <- n_cond + ny * (1L + nx) + ny * (ny + 1L) / 2L
    }
    delta[[g]] <- diag(n_cond)
  }
  jac <- lav_model_delta_cond2uncond(
    delta = delta, lavimplied = lavimplied, lavmodel = lavmodel
  )

  # two-level: zero columns for the within-level intercepts of the shared
  # variables
  if (!is.null(lavmodel) && blocks_per_group == 2L) {
    for (g in seq_len(ngroups)) {
      fold <- lav_model_delta_fold_idx(
        lavmodel = lavmodel, g = g, cond2uncond = TRUE
      )
      if (length(fold$w_idx) > 0L) {
        # within block: vecr(cbind(res.int, res.slopes)) comes first
        nx <- NCOL(lavimplied$res.slopes[[(g - 1L) * 2L + 1L]])
        if (is.null(lavimplied$res.slopes[[(g - 1L) * 2L + 1L]])) {
          nx <- 0L
        }
        int_idx <- (fold$w_idx - 1L) * (1L + nx) + 1L
        jac[[g]][, int_idx] <- 0
      }
    }
  }

  jac
}

# convert unconditional moments (mean, cov; variables ordered as [y, x],
# one element per block) to the conditional statistics, as a list with
# elements res.int, res.slopes, res.cov, mean.x and cov.x; nexo is the
# number of exogenous covariates per block
lav_model_implied_uncond2cond <- function(lavimplied = NULL, nexo = NULL) {
  nblocks <- length(lavimplied$cov)
  res_cov <- res_int <- res_slopes <- vector("list", length = nblocks)
  cov_x <- mean_x <- vector("list", length = nblocks)
  for (b in seq_len(nblocks)) {
    sigma <- lavimplied$cov[[b]]
    mu <- as.vector(lavimplied$mean[[b]])
    p <- NROW(sigma)
    nx <- nexo[b]
    ny <- p - nx
    y_idx <- seq_len(ny)
    x_idx <- ny + seq_len(nx)
    if (nx > 0L) {
      s_xx <- sigma[x_idx, x_idx, drop = FALSE]
      m_x <- mu[x_idx]
      slopes <- t(solve(s_xx, sigma[x_idx, y_idx, drop = FALSE]))
      res_cov[[b]] <- (sigma[y_idx, y_idx, drop = FALSE] -
        slopes %*% sigma[x_idx, y_idx, drop = FALSE])
      res_int[[b]] <- matrix(mu[y_idx] - as.vector(slopes %*% m_x), ncol = 1L)
    } else {
      s_xx <- matrix(0, 0L, 0L)
      m_x <- numeric(0L)
      slopes <- matrix(0, ny, 0L)
      res_cov[[b]] <- sigma
      res_int[[b]] <- matrix(mu, ncol = 1L)
    }
    res_slopes[[b]] <- slopes
    cov_x[[b]] <- s_xx
    mean_x[[b]] <- m_x
  }

  list(
    res.cov = res_cov, res.int = res_int, res.slopes = res_slopes,
    cov.x = cov_x, mean.x = mean_x
  )
}
