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

  dev <- eta - dat$mu
  dev_v <- dev %*% dat$v_inv
  out <- list(obj = 0.5 * rowSums(dev_v * dev) - rowSums(logp))
  if (deriv) {
    out$grad <- dev_v - s1 %*% dat$lambda
    out$hess <- w2 %*% dat$lambda2 +
      rep(as.numeric(dat$v_inv), each = nrow(eta))
  }
  out
}

# rows of 'x' subsetted for all case-specific elements
lav_predict_batch_subset <- function(dat = NULL, idx = NULL) {
  for (nm in c("y", "offset", "lower", "upper", "mu")) {
    dat[[nm]] <- dat[[nm]][idx, , drop = FALSE]
  }
  dat$na_idx <- which(is.na(dat$y))
  dat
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
# has a unique minimum. Only for conditionally independent items (no residual
# covariances).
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
