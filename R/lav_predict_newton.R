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
      deriv = deriv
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
# (w: ncase x nitem^2) with respect to the linear predictor; at most two of the
# items are ordered
lav_predict_batch_block <- function(block = NULL, y = NULL, yhat = NULL,
                                    lower = NULL, upper = NULL,
                                    deriv = FALSE) {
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
    } else {
      lav_predict_batch_rect2(lo, up, sd = block$sd_oo, rho = block$rho,
                              deriv = deriv)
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
# latent variables, only used to limit the size of the steps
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

  dat$units <- lav_predict_batch_units(dat)

  eta <- start
  converged <- logical(ncase)
  active <- seq_len(ncase)
  x <- start
  dat_a <- dat
  cur <- lav_predict_batch_obj(x, dat_a, deriv = TRUE)
  for (iter in seq_len(max_iter)) {
    step <- lav_predict_batch_solve(
      lav_predict_batch_chol(cur$hess, d), cur$grad
    )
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
    l <- lav_predict_batch_chol(
      lav_predict_batch_obj(eta, dat, deriv = TRUE)$hess, d
    )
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
