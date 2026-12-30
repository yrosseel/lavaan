# factor scores for categorical data (EBM, ML, EAP) with
# optim_method = "newton": Newton-Raphson with analytic derivatives, for all the
# (unique) response patterns at once
#
# called from lav_predict_eta_ebm_ml() in lav_predict.R; the scalar versions of
# these computations (optim_method = "bfgs" or "nlminb") are in that file

# the (raw) thresholds below and above the observed categories (ncase x nvar)
lav_predict_batch_bounds <- function(y = NULL, ord_idx = NULL, th = NULL,
                                     th_idx = NULL) {
  lower <- upper <- matrix(0, nrow(y), ncol(y))
  for (v in ord_idx) {
    tau <- c(-Inf, th[th_idx == v], Inf)
    lower[, v] <- tau[y[, v]]
    upper[, v] <- tau[y[, v] + 1L]
  }
  list(lower = lower, upper = upper)
}

# log(pnorm(zu) - pnorm(zl)), elementwise, for zl < zu: see
# lav_predict_log_prob_interval(). If deriv = TRUE, also d1 = (dnorm(zu) -
# dnorm(zl)) / prob, and w = d1^2 + (zu dnorm(zu) - zl dnorm(zl)) / prob: minus
# the first, and minus the second derivative of the log-probability with respect
# to the mean (if the standard deviation is one)
lav_predict_batch_interval <- function(zl = NULL, zu = NULL, deriv = FALSE) {
  # use the lower tail (more accurate if both bounds are large)
  flip <- which(zl > 0)
  a <- zl
  b <- zu
  a[flip] <- -zu[flip]
  b[flip] <- -zl[flip]
  out <- list(logp = lav_predict_log_prob_interval(zl = a, zu = b))
  if (deriv) {
    # relative to the probability, on the log scale (no underflow)
    du <- exp(dnorm(zu, log = TRUE) - out$logp)
    dl <- exp(dnorm(zl, log = TRUE) - out$logp)
    hu <- zu * du
    hl <- zl * dl
    hu[is.infinite(zu)] <- 0
    hl[is.infinite(zl)] <- 0
    out$d1 <- du - dl
    # the log-probability is concave: negative values are rounding errors
    out$w <- pmax(out$d1 * out$d1 + hu - hl, 0)
  }
  out
}

# objective (and optionally the first and minus the second derivatives of the
# item log-densities with respect to the linear predictor)
lav_predict_batch_obj <- function(eta = NULL, dat = NULL, deriv = FALSE) {
  yhat <- dat$offset + tcrossprod(eta, dat$lambda)
  logp <- s1 <- w2 <- matrix(0, nrow(yhat), ncol(yhat))

  if (length(dat$ord_idx) > 0L) {
    o <- dat$ord_idx
    sd_o <- rep(dat$theta_sd[o], each = nrow(yhat))
    tmp <- lav_predict_batch_interval(
      zl = (dat$lower[, o, drop = FALSE] - yhat[, o, drop = FALSE]) / sd_o,
      zu = (dat$upper[, o, drop = FALSE] - yhat[, o, drop = FALSE]) / sd_o,
      deriv = deriv
    )
    logp[, o] <- tmp$logp
    if (deriv) {
      s1[, o] <- -tmp$d1 / sd_o
      w2[, o] <- tmp$w / (sd_o * sd_o)
    }
  }
  if (length(dat$num_idx) > 0L) {
    o <- dat$num_idx
    sd_o <- rep(dat$theta_sd[o], each = nrow(yhat))
    res <- dat$y[, o, drop = FALSE] - yhat[, o, drop = FALSE]
    logp[, o] <- dnorm(res, sd = sd_o, log = TRUE)
    if (deriv) {
      s1[, o] <- res / (sd_o * sd_o)
      w2[, o] <- 1 / (sd_o * sd_o)
    }
  }
  if (length(dat$na_idx) > 0L) {
    logp[dat$na_idx] <- 0
    s1[dat$na_idx] <- 0
    w2[dat$na_idx] <- 0
  }

  # blocks of items with residual covariances: the joint density of the block
  # replaces the univariate densities of its items
  extra <- vector("list", length(dat$units))
  for (b in seq_along(dat$units)) {
    unit <- dat$units[[b]]
    v <- unit$block$idx
    extra[[b]] <- lav_predict_batch_block(
      block = unit$block,
      y = dat$y[unit$rows, v, drop = FALSE],
      yhat = yhat[unit$rows, v, drop = FALSE],
      lower = dat$lower[unit$rows, v, drop = FALSE],
      upper = dat$upper[unit$rows, v, drop = FALSE],
      npoints = dat$npoints, deriv = deriv
    )
    logp[unit$rows, v] <- 0
    logp[unit$rows, v[1L]] <- extra[[b]]$logp
    s1[unit$rows, v] <- extra[[b]]$s1
    w2[unit$rows, v] <- 0
  }

  dev <- eta - dat$mu
  dev_v <- dev %*% dat$v_inv
  out <- list(obj = 0.5 * rowSums(dev_v * dev) - rowSums(logp))
  if (deriv) {
    out$grad <- dev_v - s1 %*% dat$lambda
    out$hess <- w2 %*% dat$lambda2 +
      rep(as.numeric(dat$v_inv), each = nrow(eta))
    for (b in seq_along(dat$units)) {
      unit <- dat$units[[b]]
      lambda_b <- dat$lambda[unit$block$idx, , drop = FALSE]
      # row (i, j) of w: lambda_i' lambda_j
      out$hess[unit$rows, ] <- out$hess[unit$rows, , drop = FALSE] +
        extra[[b]]$w %*% (lambda_b %x% lambda_b)
    }
  }
  out
}

# rows of 'x' subsetted for all case-specific elements
lav_predict_batch_subset <- function(dat = NULL, idx = NULL) {
  for (nm in c("y", "offset", "lower", "upper", "mu")) {
    dat[[nm]] <- dat[[nm]][idx, , drop = FALSE]
  }
  dat$na_idx <- which(is.na(dat$y))
  dat$units <- lav_predict_batch_units(dat)
  dat
}

# the cases for which (the observed part of) each block of items with residual
# covariances is needed: one unit per block, and per pattern of missing values
# within the block. If fewer than two items are observed, the univariate
# density is exact, and no unit is needed. The blocks are kept in the
# environment dat$cache, to avoid setting them up more than once.
lav_predict_batch_units <- function(dat = NULL) {
  units <- list()
  for (b in seq_along(dat$blocks)) {
    block <- dat$blocks[[b]]
    obs <- !is.na(dat$y[, block$idx, drop = FALSE])
    key <- do.call(paste0, lapply(seq_len(ncol(obs)), function(j) +obs[, j]))
    for (k in unique(key[rowSums(obs) > 1L])) {
      rows <- which(key == k)
      nm <- paste(b, k)
      if (is.null(dat$cache[[nm]])) {
        o <- obs[rows[1L], ]
        dat$cache[[nm]] <- if (all(o)) {
          block
        } else {
          lav_predict_theta_block_prep(
            theta = block$theta[o, o, drop = FALSE],
            idx = block$idx[o], ord = block$ord[o]
          )
        }
      }
      units <- c(units, list(list(rows = rows, block = dat$cache[[nm]])))
    }
  }
  units
}

# log of the joint density of the items of a block (see
# lav_predict_theta_block_logp()) for all cases at once, with its first
# derivatives (s1: ncase x nitem) and minus its second derivatives
# (w: ncase x nitem^2) with respect to the linear predictor
lav_predict_batch_block <- function(block = NULL, y = NULL, yhat = NULL,
                                    lower = NULL, upper = NULL,
                                    npoints = NULL, deriv = FALSE) {
  c_idx <- block$c_idx
  o_idx <- block$o_idx
  nitem <- length(block$idx)
  n <- nrow(y)
  logp <- numeric(n)
  s1 <- matrix(0, n, nitem)
  w <- matrix(0, n, nitem * nitem)
  pos <- matrix(seq_len(nitem * nitem), nitem, nitem)

  # numeric items: multivariate normal density
  jac <- matrix(0, length(o_idx), nitem) # d m_o / d yhat
  jac[, o_idx] <- diag(length(o_idx))
  m_o <- yhat[, o_idx, drop = FALSE]
  if (length(c_idx) > 0L) {
    theta_cc_inv <- chol2inv(block$chol_cc)
    res_c <- y[, c_idx, drop = FALSE] - yhat[, c_idx, drop = FALSE]
    tmp <- res_c %*% theta_cc_inv
    logp <- -0.5 * rowSums(tmp * res_c) - sum(log(diag(block$chol_cc))) -
      0.5 * length(c_idx) * log(2 * pi)
    s1[, c_idx] <- tmp
    w[, pos[c_idx, c_idx]] <- rep(as.numeric(theta_cc_inv), each = n)
    if (length(o_idx) > 0L) {
      m_o <- m_o + tcrossprod(res_c, block$b_oc)
      jac[, c_idx] <- -block$b_oc
    }
  }

  # ordered items: probability of a rectangle
  if (length(o_idx) > 0L) {
    lo <- lower[, o_idx, drop = FALSE] - m_o
    up <- upper[, o_idx, drop = FALSE] - m_o
    rect <- if (length(o_idx) == 1L) {
      lav_predict_batch_rect1(lo, up, sd = block$sd_oo, deriv = deriv)
    } else if (length(o_idx) == 2L) {
      lav_predict_batch_rect2(lo, up, sd = block$sd_oo, rho = block$rho,
                              deriv = deriv)
    } else {
      u <- block$ghk_u
      if (!is.null(npoints)) {
        u <- u[seq_len(min(npoints, nrow(u))), , drop = FALSE]
      }
      lav_predict_batch_ghk(lo, up, l_chol = block$l_oo, u = u, deriv = deriv)
    }
    logp <- logp + rect$logp
    if (deriv) {
      s1 <- s1 + rect$s1 %*% jac
      w <- w + rect$w %*% (jac %x% jac)
    }
  }

  list(logp = logp, s1 = s1, w = w)
}

# log P(lo < z < up), z ~ N(0, sd^2), and its derivatives with respect to the
# mean (s1), and minus the second derivatives (w), if deriv = TRUE
lav_predict_batch_rect1 <- function(lo = NULL, up = NULL, sd = 1,
                                    deriv = FALSE) {
  tmp <- lav_predict_batch_interval(lo / sd, up / sd, deriv = deriv)
  out <- list(logp = as.numeric(tmp$logp))
  if (deriv) {
    out$s1 <- -tmp$d1 / sd
    out$w <- tmp$w / (sd * sd)
  }
  out
}

# same, for two correlated variables
lav_predict_batch_rect2 <- function(lo = NULL, up = NULL, sd = c(1, 1),
                                    rho = 0, deriv = FALSE) {
  n <- nrow(lo)
  zl <- lo / rep(sd, each = n)
  zu <- up / rep(sd, each = n)
  # reflect the variables with two large bounds: more accurate probabilities
  flip <- zl > 0
  sgn <- 1 - 2 * flip
  a <- ifelse(flip, -zu, zl)
  b <- ifelse(flip, -zl, zu)
  r <- rho * sgn[, 1L] * sgn[, 2L]
  s <- sqrt(1 - rho * rho)
  prob <- pbinorm(
    upper_x = b[, 1L], upper_y = b[, 2L],
    lower_x = a[, 1L], lower_y = a[, 2L], rho = r
  )
  # small probabilities: the difference of the four cdf values is not accurate;
  # pbinorm() may also return NaN if rho < -0.925 and a bound is infinite
  small <- which(is.na(prob) | prob < sqrt(.Machine$double.eps))
  prob[small] <- 1
  logp <- log(prob)
  if (length(small) > 0L) {
    logp[small] <- lav_predict_batch_rect2_tail(
      a = a[small, , drop = FALSE], b = b[small, , drop = FALSE],
      r = r[small], s = s
    )
  }

  if (!deriv) {
    return(list(logp = logp))
  }

  # everything relative to prob, and on the log scale
  # d/dz of phi(z) * A(z), with A(z) the conditional probability
  part <- function(z, a2, b2) {
    fin <- is.finite(z)
    z0 <- ifelse(fin, z, 0)
    phi <- ifelse(fin, dnorm(z0, log = TRUE), -Inf) - logp
    cb <- (b2 - r * z0) / s # conditional on the other variable
    ca <- (a2 - r * z0) / s
    g <- exp(phi + lav_predict_batch_interval(ca, cb)$logp)
    list(
      g = g,
      h = -z0 * g - (r / s) *
        (exp(phi + dnorm(cb, log = TRUE)) - exp(phi + dnorm(ca, log = TRUE)))
    )
  }
  phi2 <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    out <- numeric(n)
    out[ok] <- exp(dnorm(x[ok], log = TRUE) - logp[ok] +
                     dnorm((y[ok] - r[ok] * x[ok]) / s, log = TRUE)) / s
    out
  }
  u1 <- part(b[, 1L], a[, 2L], b[, 2L])
  l1 <- part(a[, 1L], a[, 2L], b[, 2L])
  u2 <- part(b[, 2L], a[, 1L], b[, 1L])
  l2 <- part(a[, 2L], a[, 1L], b[, 1L])
  # derivatives of prob with respect to the (reflected) means
  c1 <- sgn[, 1L] / sd[1L]
  c2 <- sgn[, 2L] / sd[2L]
  g1 <- -c1 * (u1$g - l1$g)
  g2 <- -c2 * (u2$g - l2$g)
  h11 <- c1 * c1 * (u1$h - l1$h)
  h22 <- c2 * c2 * (u2$h - l2$h)
  h12 <- c1 * c2 * (phi2(b[, 1L], b[, 2L]) - phi2(b[, 1L], a[, 2L]) -
    phi2(a[, 1L], b[, 2L]) + phi2(a[, 1L], a[, 2L]))
  w12 <- g1 * g2 - h12
  list(
    logp = logp,
    s1 = cbind(g1, g2, deparse.level = 0),
    w = cbind(g1 * g1 - h11, w12, w12, g2 * g2 - h22, deparse.level = 0)
  )
}

# the log-probability of a rectangle (a, b), for two standard normal variables
# with correlation r (s = sqrt(1 - r^2)), if this probability is small: the log
# of the integral of phi(x) P(a2 < z2 < b2 | x) over x in (a1, b1). The log of
# the integrand is concave: find the mode, and the points (on both sides) where
# the integrand is negligible, by bisection, and use Gauss-Legendre quadrature
# on both sides of the mode
lav_predict_batch_rect2_tail <- function(a = NULL, b = NULL, r = 0, s = 1) {
  n <- nrow(a)
  cond <- function(x, deriv = FALSE) {
    lav_predict_batch_interval(
      (a[, 2L] - r * x) / s, (b[, 2L] - r * x) / s, deriv = deriv
    )
  }
  log_f <- function(x) dnorm(x, log = TRUE) + cond(x)$logp

  bounds <- abs(cbind(a, b))
  bounds[is.infinite(bounds)] <- 0
  large <- 10 + bounds[cbind(seq_len(n), max.col(bounds, "first"))]
  x_lo <- lo <- pmax(a[, 1L], -large)
  x_up <- up <- pmin(b[, 1L], large)
  for (iter in seq_len(50L)) {
    x <- (lo + up) / 2
    increasing <- -x - (r / s) * cond(x, deriv = TRUE)$d1 > 0
    lo <- ifelse(increasing, x, lo)
    up <- ifelse(increasing, up, x)
  }
  mode <- (lo + up) / 2
  f_mode <- log_f(mode)

  gl <- lav_predict_gauss_legendre(40L)
  total <- 0
  for (side in c(-1, 1)) {
    # the second derivative of log_f is at most -1: 9 is always sufficient
    width <- pmin(if (side < 0) mode - x_lo else x_up - mode, 9)
    lo <- numeric(n)
    up <- width
    for (iter in seq_len(30L)) {
      x <- (lo + up) / 2
      inside <- log_f(mode + side * x) > f_mode - 37
      lo <- ifelse(inside, x, lo)
      up <- ifelse(inside, up, x)
    }
    for (k in seq_along(gl$x)) {
      total <- total +
        gl$w[k] * up * exp(log_f(mode + side * up * gl$x[k]) - f_mode)
    }
  }
  f_mode + log(total)
}

# nodes and weights for Gauss-Legendre quadrature on (0, 1)
lav_predict_gauss_legendre <- function(n = 40L) {
  i <- seq_len(n - 1L)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- jacobi[cbind(i + 1L, i)] <- i / sqrt(4 * i^2 - 1)
  tmp <- eigen(jacobi, symmetric = TRUE)
  list(x = (tmp$values + 1) / 2, w = tmp$vectors[1L, ]^2)
}

# same, for three or more variables: the GHK simulator with fixed points
# (see lav_predict_ghk_prob()). The simulated probability is the mean of the
# weights of the points; everything is computed relative to the largest weight,
# and on the log scale, so that very small probabilities are not a problem.
# The first derivatives (s1) are the exact derivatives of the simulated
# probability (for fixed points). The second derivatives are approximate: with
# z = L e, minus the second derivatives are L^{-T} (I - Cov(e)) L^{-1}, where
# the moments of e are those of the truncated distribution, estimated from the
# same (weighted) draws
lav_predict_batch_ghk <- function(lo = NULL, up = NULL, l_chol = NULL,
                                  u = NULL, deriv = FALSE) {
  n <- nrow(lo)
  d <- ncol(lo)
  # in chunks: small ncase x npoints matrices are faster (and need less memory)
  if (n > 50L) {
    out <- lapply(
      split(seq_len(n), (seq_len(n) - 1L) %/% 50L),
      function(i) {
        lav_predict_batch_ghk(lo[i, , drop = FALSE], up[i, , drop = FALSE],
                              l_chol = l_chol, u = u, deriv = deriv)
      }
    )
    return(list(
      logp = unlist(lapply(out, "[[", "logp"), use.names = FALSE),
      s1 = do.call(rbind, lapply(out, "[[", "s1")),
      w = do.call(rbind, lapply(out, "[[", "w"))
    ))
  }

  e <- vector("list", d)     # draws; for the last variable: conditional mean
  e2_last <- NULL            # last variable: conditional second moment
  log_w <- 0                 # log of the weights (ncase x npoints)
  de <- vector("list", d)    # de[[k]][[l]]: d e_k / d mean_l
  dlog_w <- vector("list", d) # dlog_w[[l]]: d log_w / d mean_l
  for (k in seq_len(d)) {
    # (for the first variable, the bounds are the same for all points)
    shift <- 0
    for (j in seq_len(k - 1L)) {
      shift <- shift + e[[j]] * l_chol[k, j]
    }
    za <- (lo[, k] - shift) / l_chol[k, k]
    zb <- (up[, k] - shift) / l_chol[k, k]
    if (k < d) {
      u_k <- matrix(u[, k], n, nrow(u), byrow = TRUE)
      tmp <- lav_predict_batch_draw(za, zb, u_k, deriv = deriv)
      e[[k]] <- tmp$e
    } else {
      tmp <- lav_predict_batch_interval(za, zb, deriv = deriv)
    }
    log_w <- log_w + tmp$logp
    if (deriv) {
      if (k < d) {
        de[[k]] <- vector("list", k)
      } else {
        e[[k]] <- -tmp$d1
        e2_last <- 1 + tmp$d1 * tmp$d1 - tmp$w
      }
      for (l in seq_len(k)) {
        # derivative of the bounds
        dz <- if (l == k) 1 else 0
        for (j in seq_len(k - l) + l - 1L) {
          dz <- dz + l_chol[k, j] * de[[j]][[l]]
        }
        dz <- -dz / l_chol[k, k]
        if (k < d) {
          de[[k]][[l]] <- tmp$slope * dz
        }
        dlog_w[[l]] <- (if (l == k) 0 else dlog_w[[l]]) + tmp$d1 * dz
      }
    }
  }
  log_max <- log_w[cbind(seq_len(n), max.col(log_w, "first"))]
  w <- exp(log_w - log_max)
  w_sum <- rowSums(w)
  out <- list(logp = log_max + log(w_sum / nrow(u)), s1 = matrix(0, n, d),
              w = matrix(0, n, d * d))
  if (!deriv) {
    return(out)
  }
  w <- w / w_sum
  for (l in seq_len(d)) {
    out$s1[, l] <- rowSums(w * dlog_w[[l]])
  }

  m1 <- vapply(e, function(x) rowSums(w * x), numeric(n))
  m1 <- matrix(m1, n, d)
  cov_e <- array(0, c(n, d, d))
  for (i in seq_len(d)) {
    for (j in seq_len(i)) {
      e_ij <- if (j < d) e[[i]] * e[[j]] else e2_last
      cov_e[, i, j] <- cov_e[, j, i] <-
        rowSums(w * e_ij) - m1[, i] * m1[, j]
    }
  }
  l_inv <- forwardsolve(l_chol, diag(d))
  eye <- rep(as.numeric(diag(d)), each = n)
  out$w <- (eye - matrix(cov_e, n, d * d)) %*% (l_inv %x% l_inv)
  out
}

# draws (e) from the standard normal distribution, truncated to (za, zb): the
# quantiles 'u' (ncase x npoints) of this distribution. Also returns logp and d1
# (see lav_predict_batch_interval()), and the derivatives of the draws with
# respect to a shift of both bounds (slope), if deriv = TRUE
# za and zb: one value for each case, or for each point
lav_predict_batch_draw <- function(za = NULL, zb = NULL, u = NULL,
                                   deriv = FALSE) {
  # use the lower tail
  flip <- which(za > 0)
  a <- za
  b <- zb
  a[flip] <- -zb[flip]
  b[flip] <- -za[flip]
  sign_e <- za
  sign_e[] <- 1
  sign_e[flip] <- -1
  v <- (sign_e < 0) + sign_e * u # u, or 1 - u
  pa <- pnorm(a)
  prob <- pnorm(b) - pa
  e <- qnorm(pa + prob * v)
  out <- list(logp = log(prob))
  if (deriv) {
    fa <- dnorm(za)
    fb <- dnorm(zb)
    out$d1 <- (fb - fa) / prob
    out$slope <- (fa + (fb - fa) * u) / dnorm(e)
  }

  # small probabilities: on the log scale
  small <- which(!(prob >= sqrt(.Machine$double.eps)))
  if (length(small) > 0L) {
    tmp <- lav_predict_batch_interval(za[small], zb[small], deriv = deriv)
    out$logp[small] <- tmp$logp
    if (deriv) {
      out$d1[small] <- tmp$d1
    }
    if (length(prob) < length(u)) {
      small <- which(rep_len(seq_along(prob) %in% small, length(u)))
      za <- rep_len(za, length(u))
      zb <- rep_len(zb, length(u))
      a <- rep_len(a, length(u))
      b <- rep_len(b, length(u))
    }
    v <- v[small]
    log_a <- pnorm(a[small], log.p = TRUE)
    log_b <- pnorm(b[small], log.p = TRUE)
    e_s <- qnorm(log_b + log(v + (1 - v) * exp(log_a - log_b)), log.p = TRUE)
    e[small] <- e_s
    if (deriv) {
      u_s <- u[small]
      out$slope[small] <- (1 - u_s) * exp((e_s^2 - za[small]^2) / 2) +
        u_s * exp((e_s^2 - zb[small]^2) / 2)
    }
  }
  out$e <- sign_e * e
  out
}

# cholesky factors L (A = L L') of ncase symmetric matrices, stored as rows
lav_predict_batch_chol <- function(a = NULL, d = 1L) {
  l <- matrix(0, nrow(a), d * d)
  pos <- matrix(seq_len(d * d), d, d)
  for (j in seq_len(d)) {
    for (i in j:d) {
      tmp <- a[, pos[i, j]]
      for (k in seq_len(j - 1L)) {
        tmp <- tmp - l[, pos[i, k]] * l[, pos[j, k]]
      }
      if (i == j) {
        tmp[!is.na(tmp) & tmp <= 0] <- NA # not positive definite
        l[, pos[j, j]] <- sqrt(tmp)
      } else {
        l[, pos[i, j]] <- tmp / l[, pos[j, j]]
      }
    }
  }
  l
}

# solve L L' x = b, for ncase systems
lav_predict_batch_solve <- function(l = NULL, b = NULL) {
  d <- ncol(b)
  pos <- matrix(seq_len(d * d), d, d)
  for (i in seq_len(d)) {
    for (k in seq_len(i - 1L)) {
      b[, i] <- b[, i] - l[, pos[i, k]] * b[, k]
    }
    b[, i] <- b[, i] / l[, pos[i, i]]
  }
  for (i in rev(seq_len(d))) {
    for (k in seq_len(d - i) + i) {
      b[, i] <- b[, i] - l[, pos[k, i]] * b[, k]
    }
    b[, i] <- b[, i] / l[, pos[i, i]]
  }
  b
}

# the cases with a simulated block probability: see lav_predict_batch_ghk()
lav_predict_batch_ghk_rows <- function(dat = NULL) {
  unique(unlist(lapply(dat$units, function(x) {
    if (length(x$block$o_idx) > 2L) x$rows
  })))
}

# numerical derivatives of the (exact) gradient, for some of the cases
lav_predict_batch_hessian <- function(eta = NULL, dat = NULL, grad = NULL,
                                      rows = integer(0L)) {
  d <- ncol(eta)
  dat <- lav_predict_batch_subset(dat, rows)
  pos <- matrix(seq_len(d * d), d, d)
  hess <- matrix(0, length(rows), d * d)
  for (j in seq_len(d)) {
    h <- 1e-06 * dat$scale[j]
    eta_h <- eta[rows, , drop = FALSE]
    eta_h[, j] <- eta_h[, j] + h
    grad_h <- lav_predict_batch_obj(eta_h, dat, deriv = TRUE)$grad
    hess[, pos[, j]] <- (grad_h - grad[rows, , drop = FALSE]) / h
  }
  (hess + hess[, as.numeric(t(pos)), drop = FALSE]) / 2
}

# batched Newton-Raphson for the latent scores (EBM or ML) of all the (unique)
# cases of a group at once, using the analytic gradient and Hessian of the
# objective of f_eta_i() in lav_predict_eta_ebm_ml(). Given eta, the linear
# predictor is offset_i + Lambda eta_i, and the log-density of each item is
# concave in the linear predictor; hence the objective is strictly convex, and
# has a unique minimum. Blocks of items with residual covariances (see
# lav_predict_theta_blocks()) are handled by lav_predict_batch_block().
#
# in dat: y, offset, lower, upper: ncase x nvar; mu: ncase x nfac;
# v_inv: nfac x nfac; scale: the (model-implied) standard deviations of the
# latent variables, only used to limit the steps, and for the size of numerical
# derivatives
# returns eta (ncase x nfac), converged, and optionally acov (ncase x nfac^2)
#
# the size of a step is the Newton decrement sqrt(g' H^{-1} g): the length of
# the step in units of the standard errors. It does not depend on the scale of
# the latent variables. The last step is always taken, and the convergence is
# quadratic: a step smaller than 'tol' leaves an error of (roughly) tol^2
lav_predict_batch_newton <- function(dat = NULL, start = NULL, acov = FALSE,
                                     tol = 1e-05, max_iter = 100L,
                                     max_step = 5) {
  ncase <- nrow(dat$y)
  d <- ncol(dat$lambda)

  # with simulated (GHK) block probabilities: get good starting values first,
  # by ignoring the residual covariances, and by using fewer points. The
  # gradient is exact, but the Hessian is not: the convergence is (fast, but)
  # linear, so use a smaller tolerance
  dat$units <- lav_predict_batch_units(dat)
  if (length(lav_predict_batch_ghk_rows(dat)) > 0L && is.null(dat$npoints)) {
    dat0 <- dat
    dat0$blocks <- NULL
    start <- lav_predict_batch_newton(dat0, start = start, tol = 1e-03)$eta
    dat0 <- dat
    dat0$npoints <- 200L
    start <- lav_predict_batch_newton(dat0, start = start, tol = 1e-03)$eta
    tol <- min(tol, 1e-06)
  }

  eta <- start
  converged <- logical(ncase)
  active <- seq_len(ncase)
  x <- start
  dat_a <- dat
  cur <- lav_predict_batch_obj(x, dat_a, deriv = TRUE)
  for (iter in seq_len(max_iter)) {
    l <- lav_predict_batch_chol(cur$hess, d)
    # the approximate Hessian of the simulated probabilities is not good enough
    # if it is not positive definite, or if the convergence is slow
    rows <- lav_predict_batch_ghk_rows(dat_a)
    if (iter <= 10L) {
      rows <- rows[rowSums(!is.finite(l[rows, , drop = FALSE])) > 0L]
    }
    if (length(rows) > 0L) {
      l[rows, ] <- lav_predict_batch_chol(
        lav_predict_batch_hessian(x, dat_a, grad = cur$grad, rows = rows), d
      )
    }
    step <- lav_predict_batch_solve(l, cur$grad)
    size <- sqrt(pmax(rowSums(step * cur$grad), 0))
    bad <- !is.finite(size)
    # (after the last iteration: the limit of the numerical precision, but close
    # enough to the solution)
    done <- !bad & size <= (if (iter < max_iter) tol else 1e-03)
    eta[active[done], ] <- x[done, , drop = FALSE] - step[done, , drop = FALSE]
    converged[active[done]] <- TRUE

    keep <- which(!bad & !done)
    if (length(keep) == 0L) break
    active <- active[keep]
    x <- x[keep, , drop = FALSE]
    step <- step[keep, , drop = FALSE]
    # if there is no convergence after 20 iterations, the solution may be far
    # away (for example, an outlier): allow larger and larger steps
    limit <- max_step * 2^max(0, iter - 20)
    sd_step <- step / rep(dat$scale, each = nrow(step))
    step <- step * pmin(1, limit / sqrt(rowSums(sd_step * sd_step)))
    obj <- cur$obj[keep]
    if (length(keep) < nrow(dat_a$y)) {
      dat_a <- lav_predict_batch_subset(dat_a, keep)
    }

    x_new <- x - step
    cur <- lav_predict_batch_obj(x_new, dat_a, deriv = TRUE)
    # step halving, only for the cases where the objective increases
    alpha <- 1
    for (h in seq_len(30L)) {
      up <- which(!(cur$obj <= obj + 1e-10 * (1 + abs(obj))))
      if (length(up) == 0L) break
      alpha <- alpha / 2
      x_new[up, ] <- x[up, , drop = FALSE] - alpha * step[up, , drop = FALSE]
      tmp <- lav_predict_batch_obj(
        x_new[up, , drop = FALSE], lav_predict_batch_subset(dat_a, up),
        deriv = TRUE
      )
      cur$obj[up] <- tmp$obj
      cur$grad[up, ] <- tmp$grad
      cur$hess[up, ] <- tmp$hess
    }
    x <- x_new
  }

  out <- list(eta = eta, converged = converged)
  if (acov) {
    cur <- lav_predict_batch_obj(eta, dat, deriv = TRUE)
    l <- lav_predict_batch_chol(cur$hess, d)
    rows <- lav_predict_batch_ghk_rows(dat)
    rows <- rows[converged[rows]]
    if (length(rows) > 0L) {
      l_g <- lav_predict_batch_chol(
        lav_predict_batch_hessian(eta, dat, grad = cur$grad, rows = rows), d
      )
      ok <- which(rowSums(!is.finite(l_g)) == 0L)
      l[rows[ok], ] <- l_g[ok, ]
    }
    out$acov <- do.call(cbind, lapply(seq_len(d), function(j) {
      e <- matrix(0, ncase, d)
      e[, j] <- 1
      lav_predict_batch_solve(l, e)
    }))
  }
  out
}

# EAP for all cases at once: see lav_predict_eap_i()
lav_predict_batch_eap <- function(dat = NULL, mode = NULL, acov = NULL,
                                  eap_args = list()) {
  d <- ncol(mode)
  nodes <- eap_args$nodes
  if (is.na(nodes)) {
    nodes <- if (d == 1L) 21L else if (d == 2L) 11L else 7L
  }
  if (nodes^d <= eap_args$max_grid) {
    gh <- lav_integration_gauss_hermite(n = nodes, ndim = d, revert = TRUE)
    z <- as.matrix(gh$x)
    log_w <- log(gh$w) + rowSums(z * z)
    z <- sqrt(2) * z
  } else {
    seed_old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    set.seed(20261029L)
    z <- matrix(rnorm(eap_args$draws * d), ncol = d)
    if (!is.null(seed_old)) {
      assign(".Random.seed", seed_old, envir = globalenv())
    } else {
      rm(".Random.seed", envir = globalenv())
    }
    log_w <- 0.5 * rowSums(z * z)
  }
  l <- lav_predict_batch_chol(acov, d)
  pos <- matrix(seq_len(d * d), d, d)

  eta <- matrix(0, nrow(mode), d)
  post <- matrix(0, nrow(mode), d * d)
  # in chunks, to limit the memory needed for the ncase x nnodes weights
  chunks <- split(seq_len(nrow(mode)), (seq_len(nrow(mode)) - 1L) %/% 1000L)
  for (idx in chunks) {
    dat_c <- lav_predict_batch_subset(dat, idx)
    l_c <- l[idx, , drop = FALSE]
    node_dev <- function(k) { # deviation from the mode, node k
      vapply(seq_len(d), function(i) {
        j <- seq_len(i)
        as.numeric(l_c[, pos[i, j], drop = FALSE] %*% z[k, j])
      }, numeric(length(idx)))
    }
    mode_c <- mode[idx, , drop = FALSE]
    lw <- matrix(0, length(idx), nrow(z))
    for (k in seq_len(nrow(z))) {
      dev <- matrix(node_dev(k), ncol = d)
      lw[, k] <- log_w[k] - lav_predict_batch_obj(mode_c + dev, dat_c)$obj
    }
    lw[!is.finite(lw)] <- -Inf
    p <- exp(lw - apply(lw, 1L, max))
    p <- p / rowSums(p)
    # moments of z, then transform: eta = mode + L z
    m1 <- p %*% z
    m1_eta <- vapply(seq_len(d), function(i) {
      j <- seq_len(i)
      rowSums(l_c[, pos[i, j], drop = FALSE] * m1[, j, drop = FALSE])
    }, numeric(length(idx)))
    m1_eta <- matrix(m1_eta, ncol = d)
    eta[idx, ] <- mode_c + m1_eta
    m2 <- p %*% (z[, rep(seq_len(d), d), drop = FALSE] *
                   z[, rep(seq_len(d), each = d), drop = FALSE])
    for (u in seq_along(idx)) {
      l_u <- matrix(l_c[u, ], d, d)
      s_z <- matrix(m2[u, ], d, d) - tcrossprod(m1[u, ])
      post[idx[u], ] <- l_u %*% s_z %*% t(l_u)
    }
  }
  list(eta = eta, acov = post)
}

# latent scores (and their covariance matrices, if acov = TRUE) of all the cases
# in 'dat': the posterior mode (or ML estimate), or the posterior mean if
# eap = TRUE; 'done' flags the cases for which the scores were found
lav_predict_batch_scores <- function(dat = NULL, acov = FALSE, eap = FALSE,
                                     eap_args = list()) {
  acov <- acov || eap
  out <- lav_predict_batch_newton(dat,
    start = matrix(0, nrow(dat$y), ncol(dat$lambda)), acov = acov
  )
  out$done <- out$converged & rowSums(!is.na(dat$y)) > 0L
  if (eap) {
    # the nodes need a positive definite matrix; lav_predict_eap_i() can use the
    # prior covariance matrix instead
    l <- lav_predict_batch_chol(out$acov, ncol(dat$lambda))
    out$done <- out$done & rowSums(!is.finite(l)) == 0L
  }
  idx <- which(out$done)
  if (eap && length(idx) > 0L) {
    post <- lav_predict_batch_eap(
      dat = lav_predict_batch_subset(dat, idx),
      mode = out$eta[idx, , drop = FALSE],
      acov = out$acov[idx, , drop = FALSE], eap_args = eap_args
    )
    out$eta[idx, ] <- post$eta
    out$acov[idx, ] <- post$acov
    out$done[idx] <- rowSums(!is.finite(cbind(post$eta, post$acov))) == 0L
  }
  out
}

# same, but the cases are divided over the processes: one chunk per process, so
# that every process still handles many cases at once
lav_predict_batch_parallel <- function(dat = NULL, run_mode = "no",
                                       ncpus = 1L, cl = NULL, acov = FALSE,
                                       eap = FALSE, eap_args = list()) {
  if (run_mode == "no") {
    return(lav_predict_batch_scores(dat,
      acov = acov, eap = eap, eap_args = eap_args
    ))
  }
  ncase <- nrow(dat$y)
  nchunk <- min(ncase, if (run_mode == "snow") length(cl) else ncpus)
  chunks <- split(seq_len(ncase), rep_len(seq_len(nchunk), ncase))
  dat_list <- lapply(unname(chunks), function(idx) {
    lav_predict_batch_subset(dat, idx)
  })
  if (run_mode == "snow") {
    res <- parallel::parLapply(cl, dat_list, lav_predict_batch_scores,
      acov = acov, eap = eap, eap_args = eap_args
    )
  } else {
    res <- parallel::mclapply(dat_list, lav_predict_batch_scores,
      acov = acov, eap = eap, eap_args = eap_args, mc.cores = nchunk
    )
    # a child process that failed (or was killed) returns an error object, or
    # NULL: run these chunks again in this process, so that the results are
    # complete (or the error is shown as it is)
    failed <- which(!vapply(res, is.list, logical(1L)))
    if (length(failed) > 0L) {
      res[failed] <- lapply(dat_list[failed], lav_predict_batch_scores,
        acov = acov, eap = eap, eap_args = eap_args
      )
    }
  }

  # back in the original order
  row_idx <- order(unlist(chunks, use.names = FALSE))
  out <- list(
    eta = do.call(rbind, lapply(res, "[[", "eta"))[row_idx, , drop = FALSE],
    done = unlist(lapply(res, "[[", "done"))[row_idx]
  )
  if (acov || eap) {
    out$acov <- do.call(rbind, lapply(res, "[[", "acov"))[row_idx, ,
      drop = FALSE]
  }
  out
}
