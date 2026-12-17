# lav_start_mgm.R: starting values based on the multiple group method (MGM)
#
# YR 17 Dec 2026: first version (start = "mgm")
#
# The default starting values (see lav_start.R) only use the data for the
# factor loadings (FABIN3, per factor), the (residual) variances of the
# observed variables, and the regressions among observed variables. Here,
# we compute starting values for (almost) all the model parameters, in a
# non-iterative way:
#
#   - measurement part: per factor, the residual variances are based on
#     Spearman's tetrads, and the loadings are the covariances of the
#     (corrected) indicators with the (corrected, signed) sum score of the
#     factor (= the multiple group method); the variances and covariances
#     of the factors (V) follow from
#         V = (W'L)^-1 W'(S - Theta) W (L'W)^-1
#     where the columns of W contain the weights of the sum scores
#   - a factor without indicators 'of its own' (bifactor, MTMM, ...): its
#     loadings are obtained from the residuals S - Lambda V Lambda'
#   - higher-order factors: the same procedure, one level up (applied to V)
#   - factors with fixed loadings only (growth): V by least squares, given
#     Lambda
#   - cross-loadings: from the covariances of the indicator with the sum
#     scores of the factors involved
#   - residual covariances: s_ij - (Lambda V Lambda')_ij
#   - structural part: regressions (per equation) based on V; and
#     Psi = (I - B) V (I - B)'
#   - mean structure: intercepts and latent means by least squares
#   - equality constraints: staged pooling
#
# The model matrices (lavmodel@GLIST) are used as input, so that observed
# variables in the structural part ('dummy' latent variables) are handled
# just like single-indicator factors.
#
# This is only used for (single-level) models for continuous data in the
# LISREL representation; in all other settings (and whenever something
# fails), NULL is returned, and the default starting values are kept.
#
# safeguard: the starting values are only used if the value of the
# objective function is smaller than the one of the default starting values

# Spearman: the communality of an indicator is the mean of the tetrad
# ratios r_ia r_ib / r_ab
# mask (optional): n x n, 1 = the pair can be used ('clean'), 0 = not
# (diagonal 0); only the tetrads with three clean pairs are averaged
lav_start_mgm_spearman <- function(s, mask = NULL) {
  n <- ncol(s)
  r <- stats::cov2cor(s)
  x <- r
  diag(x) <- 0
  q <- 1 / r
  diag(q) <- 0
  cnt <- (n - 1) * (n - 2)
  if (!is.null(mask)) {
    x[mask == 0] <- 0
    q[mask == 0] <- 0
    cnt <- rowSums((mask %*% mask) * mask)
  }
  h2 <- rowSums((x %*% q) * x) / cnt
  h2[!is.finite(h2)] <- 0.5
  (1 - pmin(pmax(h2, 0.01), 0.99)) * diag(s)
}

# one factor: s (covariance matrix of its indicators) -> loadings (factor
# variance 1), residual variances, signs; NULL: not usable
# zcov (two indicators): their covariances with the sum of the other
#   variables (used as an instrument)
# mask (logical, n x n; optional): the pairs of indicators that only covary
#   through this factor ('clean'); the other cells are kept out of the
#   tetrads, and are replaced by their common part (the 'purge') in the sum
#   score; an indicator without any clean tetrad is treated as if all its
#   cells were clean
lav_start_mgm_one <- function(s, th_free = rep(TRUE, ncol(s)),
                              th_fix = numeric(ncol(s)), zcov = NULL,
                              mask = NULL) {
  n <- ncol(s)
  d <- diag(s)
  if (n < 2L || any(!is.finite(d)) || any(d <= 0)) {
    return(NULL)
  }
  sg <- rep(1, n)
  if (n < 3L) {
    mask <- NULL
  }
  if (!is.null(mask)) {
    mask <- (mask & t(mask)) * 1
    diag(mask) <- 0
    repeat {
      bad <- rowSums((mask %*% mask) * mask) == 0 & rowSums(mask) < n - 1
      if (!any(bad)) {
        break
      }
      mask[bad, ] <- 1
      mask[, bad] <- 1
      diag(mask) <- 0
    }
    if (sum(mask) == n * (n - 1)) {
      mask <- NULL
    }
  }
  if (n >= 3L) {
    # signs: first eigenvector of the correlations (power method)
    r <- s / sqrt(tcrossprod(d))
    diag(r) <- 0
    if (!is.null(mask)) {
      r <- r * mask
    }
    v <- sign(r[, which.max(colSums(abs(r)))])
    v[v == 0] <- 1
    for (it in 1:20) {
      v <- as.vector(r %*% v)
      nv <- sqrt(sum(v^2))
      if (!is.finite(nv) || nv == 0) {
        v <- rep(1, n)
        break
      }
      v <- v / nv
    }
    sg <- ifelse(v < 0, -1, 1)
    th <- lav_start_mgm_spearman(s, mask)
  } else {
    if (s[1, 2] < 0) {
      sg <- c(1, -1)
    }
    th <- d / 2
    if (!is.null(zcov)) {
      rho <- zcov[2] / zcov[1]
      com <- c(s[1, 2] / rho, s[1, 2] * rho)
      if (is.finite(rho) && all(is.finite(com)) &&
        all(com > 0.05 * d & com < 0.95 * d)) {
        th <- d - com
      }
    }
  }
  if (sum(sg) < 0) {
    sg <- -sg
  }
  th <- ifelse(th_free, th, th_fix)
  w <- s * tcrossprod(sg) - diag(th, n)
  diag(w) <- pmax(diag(w), 0.001 * d)
  if (!is.null(mask)) {
    # the purge
    out_idx <- mask == 0 & row(mask) != col(mask)
    w[out_idx] <- sqrt(tcrossprod(diag(w)))[out_idx]
  }
  tot <- sum(w)
  if (!is.finite(tot) || tot <= 0) {
    return(NULL)
  }
  list(lam = sg * rowSums(w) / sqrt(tot), th = th, sg = sg,
       masked = !is.null(mask))
}

# loadings for a factor with variance 1 -> the metric of the model (a fixed
# nonzero loading, a fixed variance, or neither); NULL: the marker is too
# weak (standardized loading less than 1/10 of the largest one); d: the
# variances of the indicators
lav_start_mgm_metric <- function(lam, e_free, e_fix, var_free, var_fix, d) {
  fx <- which(!e_free & e_fix != 0)[1]
  if (!is.na(fx)) {
    ls <- abs(lam) / sqrt(d)
    if (!is.finite(ls[fx]) || ls[fx] < 0.1 * max(ls)) {
      return(NULL)
    }
    cc <- e_fix[fx] / lam[fx]
  } else if (!var_free && var_fix > 0) {
    cc <- sqrt(1 / var_fix)
  } else {
    cc <- if (sum(lam) < 0) -1 else 1
  }
  list(lam = lam * cc, var = 1 / cc^2)
}

# (dense) matrix from triplets
lav_start_mgm_mat <- function(i, j, x, dims) {
  out <- matrix(0, dims[1], dims[2])
  out[cbind(i, j)] <- x
  out
}

# the measurement part of one level: s (p x p), the loading pattern (li, lk,
# lfree, lfix; m factors), residual variances (thd_free, thd_fix), factor
# variances (var_free, var_fix); vmask/vfix: free? / fixed values of the
# factor covariances (used for the residuals; NULL: all free)
# oi, oj: the pairs of indicators with a (free) residual covariance
# exact = FALSE: no purge, no detached indicators, no masks (the cells that
# are left out make the values exact in the population, but can make them
# noisier in a small sample)
# value: lv, thd, v (m x m), known (factors with a usable v), cross(x): the
# covariances of the factors with other variables, x = cov(indicators, other)
lav_start_mgm_meas <- function(s, m, li, lk, lfree, lfix, thd_free, thd_fix,
                               var_free, var_fix, vmask = NULL, vfix = NULL,
                               oi = integer(0), oj = integer(0),
                               exact = TRUE) {
  if (!exact) {
    oi <- oj <- integer(0)
    vmask <- NULL
  }
  p <- ncol(s)
  sd <- diag(s)
  clip <- function(th, j) pmin(pmax(th, 0.01 * sd[j]), 0.99 * sd[j])
  thd <- ifelse(thd_free, sd / 2, thd_fix)
  lv <- ifelse(lfree, 0, lfix)
  vk <- ifelse(var_free, 0.05, var_fix)
  cnt <- tabulate(lk, m)
  hasfree <- tabulate(lk[lfree], m) > 0L
  # the primary factor of every row: the first one; for a row with several
  # loadings (but not on all factors): the factor of which it is the marker,
  # else (if clearly better) the one whose indicators it correlates with most
  prim <- !duplicated(li)
  nrow_e <- tabulate(li, p)
  # cross-loadings: if all the factors of an indicator with several loadings
  # have at least two indicators 'of their own' (a single loading; the marker
  # among them), the indicator is kept out of all the sum scores
  # ('detached'): the factors are then defined by clean indicators only, and
  # its loadings follow (exactly) from its covariances with these sum scores
  single <- nrow_e[li] == 1L
  self <- hasfree & tabulate(lk[single], m) >= 2L &
    tabulate(lk[!single & !lfree & lfix != 0], m) == 0L
  drow <- which(nrow_e > 1L & tabulate(li[self[lk]], p) == nrow_e)
  if (!exact) {
    drow <- integer(0)
  }
  det <- li %in% drow
  # the partners of every indicator (residual covariances)
  part <- split(c(oj, oi), c(oi, oj))
  # factor covariances that are not fixed to zero
  nzm <- NULL
  if (!is.null(vmask)) {
    nzm <- vmask | vfix != 0
    diag(nzm) <- TRUE
  }
  multi <- setdiff(which(nrow_e > 1L & nrow_e < m), drow)
  if (length(multi)) {
    isd <- 1 / sqrt(sd)
    ind <- lav_start_mgm_mat(li, lk, 1, c(p, m))
    sc <- abs(s[multi, , drop = FALSE] * tcrossprod(isd[multi], isd)) %*% ind
    for (r in seq_along(multi)) {
      e <- which(li == multi[r])
      mk <- e[!lfree[e] & lfix[e] != 0]
      if (length(mk) == 1L && any(lfree[e])) {
        best <- mk
      } else if (length(mk) == 0L) {
        val <- (sc[r, lk[e]] - 1) / pmax(cnt[lk[e]] - 1, 1)
        best <- e[which.max(val)]
        first <- e[prim[e]]
        if (!(val[e == best] > 1.1 * val[e == first])) {
          best <- first
        }
      } else {
        next
      }
      prim[e] <- FALSE
      prim[best] <- TRUE
    }
  }
  # a general factor (its indicators include all the indicators of the
  # (several) factors it overlaps with) is the primary factor of all its rows
  for (k in order(-cnt)) {
    if (hasfree[k]) {
      rows <- li[lk == k]
      ot <- setdiff(unique(lk[li %in% rows]), k)
      if (length(ot) >= 2L && cnt[k] > max(cnt[ot]) &&
        all(li[lk %in% ot] %in% rows)) {
        prim[li %in% rows] <- FALSE
        prim[lk == k] <- TRUE
      }
    }
  }
  for (k in order(-cnt)) {
    if (hasfree[k] && !any(prim & lk == k)) {
      rows <- li[lk == k]
      pf <- unique(lk[prim & li %in% rows])
      if (length(pf) && cnt[k] > max(cnt[pf])) {
        prim[li %in% rows] <- FALSE
        prim[lk == k] <- TRUE
      }
    }
  }
  prim[det] <- FALSE
  in_a <- logical(m)
  done <- logical(p)
  wi <- wj <- wx <- vector("list", m)
  vstage <- rep(NA_real_, m)
  for (k in seq_len(m)) {
    e <- which(prim & lk == k)
    n <- length(e)
    ea <- which(lk == k)
    if (!hasfree[k]) {
      # fixed loadings only: W = Lambda
      nz <- ea[lfix[ea] != 0]
      if (length(nz)) {
        in_a[k] <- TRUE
        wi[[k]] <- li[nz]
        wj[[k]] <- rep(k, length(nz))
        wx[[k]] <- lfix[nz]
      }
      next
    }
    if (n == 0L) {
      # no indicators of its own: residual pass
      next
    }
    j <- li[e]
    if (!any(lfree[e])) {
      # its own loadings are fixed
      nz <- e[lfix[e] != 0]
      if (length(nz)) {
        in_a[k] <- TRUE
        wi[[k]] <- li[nz]
        wj[[k]] <- rep(k, length(nz))
        wx[[k]] <- lfix[nz]
      }
      next
    }
    sk <- s[j, j, drop = FALSE]
    zc <- NULL
    if (n == 2L) {
      # (instruments: not the partners)
      zc <- rowSums(s[j, , drop = FALSE]) - rowSums(sk)
      pz <- setdiff(unlist(part[as.character(j)]), j)
      if (length(pz) && length(pz) < p - 2L) {
        zc <- zc - rowSums(s[j, pz, drop = FALSE])
      }
    }
    # the pairs of indicators that do not only covary through this factor:
    # a residual covariance, or other factors (of both indicators) that are
    # the same or correlated (or correlated with this factor)
    mask <- NULL
    str <- FALSE
    if (n >= 3L) {
      a <- match(oi, j)
      b <- match(oj, j)
      ok <- !is.na(a) & !is.na(b)
      if (any(ok)) {
        mask <- matrix(TRUE, n, n)
        mask[cbind(c(a[ok], b[ok]), c(b[ok], a[ok]))] <- FALSE
      }
      if (!is.null(nzm) && any(nrow_e[j] > 1L)) {
        oe <- which(li %in% j & lk != k)
        io <- lav_start_mgm_mat(match(li[oe], j), lk[oe], 1, c(n, m))
        hit <- (io %*% (nzm * 1)) > 0
        bad <- tcrossprod(hit * 1, io) > 0
        bad[hit[, k], ] <- TRUE
        bad[, hit[, k]] <- TRUE
        if (is.null(mask)) {
          mask <- matrix(TRUE, n, n)
        }
        mask <- mask & !bad
        str <- TRUE
      }
    }
    o <- lav_start_mgm_one(sk, thd_free[j], thd_fix[j], zc, mask)
    sc <- NULL
    if (!is.null(o)) {
      sc <- lav_start_mgm_metric(o$lam, lfree[e], lfix[e], var_free[k],
                                 var_fix[k], sd[j])
    }
    if (is.null(sc)) {
      # fallback: communality 1/4
      o <- list(lam = sqrt(0.25 * sd[j]),
                th = ifelse(thd_free[j], 0.75 * sd[j], thd_fix[j]),
                sg = rep(1, n))
      sc <- lav_start_mgm_metric(o$lam, lfree[e], lfix[e], var_free[k],
                                 var_fix[k], sd[j])
    }
    if (is.null(sc)) {
      next
    }
    lv[e] <- ifelse(lfree[e], sc$lam, lfix[e])
    thd[j] <- ifelse(thd_free[j], clip(o$th, j), thd[j])
    done[j] <- TRUE
    if (var_free[k]) {
      vk[k] <- sc$var
    }
    # (the sum score of such a factor also contains the other factors: its
    #  variance is the one of the first stage)
    if (str && isTRUE(o$masked)) {
      vstage[k] <- sc$var
    }
    in_a[k] <- TRUE
    wi[[k]] <- j
    wj[[k]] <- rep(k, n)
    wx[[k]] <- o$sg
  }
  a_set <- which(in_a)
  na <- length(a_set)
  v <- diag(vk * in_a, m)
  lmat <- function() lav_start_mgm_mat(li, lk, lv, c(p, m))
  lambda <- lmat()
  ai <- NULL
  wa <- NULL
  # V = (W'L)^-1 W'(S - Theta) W (L'W)^-1 for the factors in 'set'; the
  # residual variances of the rows in 'need' are not known yet: alternate
  # theta_j = s_jj - (L V L')_jj and V until convergence
  solve_v <- function(wa, set, need) {
    a <- crossprod(wa, lambda[, set, drop = FALSE])
    if (!all(is.finite(a)) || rcond(a) < 1e-8) {
      return(NULL)
    }
    ai <- solve(a)
    wsw <- crossprod(wa, s %*% wa)
    # residual covariances between two indicators that are both in a sum
    # score: these cells are replaced by their common part (the 'purge'):
    # tho = s_ij - (L V L')_ij, alternating with V (as for 'need')
    inw <- rowSums(wa != 0) > 0
    op <- which(inw[oi] & inw[oj])
    tho <- numeric(length(op))
    vcalc <- function() {
      mid <- wsw - crossprod(wa, thd * wa)
      if (length(op)) {
        tmat <- lav_start_mgm_mat(c(oi[op], oj[op]), c(oj[op], oi[op]),
                                  c(tho, tho), c(p, p))
        mid <- mid - crossprod(wa, tmat %*% wa)
      }
      v <- ai %*% mid %*% t(ai)
      (v + t(v)) / 2
    }
    v <- v0 <- vcalc()
    if (length(need) || length(op)) {
      la <- lambda[need, set, drop = FALSE]
      l1 <- lambda[oi[op], set, drop = FALSE]
      l2 <- lambda[oj[op], set, drop = FALSE]
      so <- s[cbind(oi[op], oj[op])]
      sc <- sqrt(sd[oi[op]] * sd[oj[op]])
      thd0 <- thd
      for (it in 1:200) {
        chg <- 0
        if (length(need)) {
          new <- clip(sd[need] - rowSums((la %*% v) * la), need)
          chg <- max(abs(new - thd[need]) / sd[need])
          thd[need] <<- new
        }
        if (length(op)) {
          new <- so - rowSums((l1 %*% v) * l2)
          chg <- max(chg, abs(new - tho) / sc)
          tho <- new
        }
        v <- vcalc()
        if (!all(is.finite(v))) {
          break
        }
        if (chg < (if (length(op)) 1e-9 else 1e-6)) {
          break
        }
      }
      if (!all(is.finite(v))) {
        v <- v0
        thd <<- thd0
      }
    }
    list(v = v, ai = ai, wa = wa, a = a, inw = inw)
  }
  need <- which(thd_free & !done & !(seq_len(p) %in% li[det & lfree]))
  a_mat <- NULL
  inw <- logical(p)
  if (na > 0L) {
    wa <- lav_start_mgm_mat(unlist(wi), match(unlist(wj), a_set),
                            unlist(wx), c(p, na))
    vv <- solve_v(wa, a_set, need)
    if (is.null(vv)) {
      vv <- solve_v(lambda[, a_set, drop = FALSE], a_set, need)
    }
    if (is.null(vv)) {
      # no usable V (eg more factors than indicators): the variances only; a
      # factor with a single indicator without residual variance: its
      # variance
      for (k in a_set[cnt[a_set] == 1L]) {
        e <- which(lk == k)
        j <- li[e]
        if (!thd_free[j] && thd_fix[j] == 0 && lv[e] != 0) {
          v[k, k] <- sd[j] / lv[e]^2
        }
      }
      one <- a_set[cnt[a_set] == 1L]
      e1 <- match(one, lk)
      j1 <- li[e1]
      ok1 <- !thd_free[j1] & thd_fix[j1] == 0 & lv[e1] != 0
      if (sum(ok1) > 1L) {
        v[one[ok1], one[ok1]] <- s[j1[ok1], j1[ok1]] / tcrossprod(lv[e1[ok1]])
      }
      wa <- NULL
    } else {
      va <- vv$v
      ai <- vv$ai
      wa <- vv$wa
      # cross-loadings: for row i with several structural nonzeros (set K),
      # the covariances with the sum scores of K, without the indicators that
      # share a residual (co)variance with i (i itself, and its partners; P):
      #   c_iK = lambda_iK' V_K. A_K.'       A = W'L (without the rows P)
      # no residual variance is needed, and with clean sum scores this is
      # exact
      rows <- unique(li[!prim & lfree & in_a[lk]])
      if (length(rows)) {
        cmat <- s[rows, , drop = FALSE] %*% wa
        for (r in seq_along(rows)) {
          i <- rows[r]
          e <- which(li == i & in_a[lk])
          isfr <- lfree[e]
          ke <- match(lk[e], a_set)
          ci <- cmat[r, ke]
          a_i <- vv$a[ke, , drop = FALSE]
          pp <- c(i, part[[as.character(i)]])
          pp <- pp[vv$inw[pp]]
          if (length(pp)) {
            wp <- wa[pp, ke, drop = FALSE]
            ci <- ci - as.vector(s[i, pp, drop = FALSE] %*% wp)
            a_i <- a_i - crossprod(wp, lambda[pp, a_set, drop = FALSE])
          }
          b <- a_i %*% va[, ke, drop = FALSE] # c_i = b lambda_iK
          rhs <- ci - b[, !isfr, drop = FALSE] %*% lv[e[!isfr]]
          new <- tryCatch(qr.solve(b[, isfr, drop = FALSE], rhs),
                          error = function(e) NULL)
          if (is.null(new) || !all(is.finite(new))) {
            next
          }
          lv[e[isfr]] <- new
          if (thd_free[i]) {
            thd[i] <- clip(sd[i] - sum(lv[e] *
              (va[ke, ke, drop = FALSE] %*% lv[e])), i)
          }
        }
        lambda <- lmat()
      }
      v[a_set, a_set] <- va
      fixv <- which(!is.na(vstage))
      diag(v)[fixv] <- vstage[fixv]
    }
  }
  # residual pass: the factors with free loadings that are not in the set A
  known <- in_a
  refit <- integer(0)
  vm <- v
  if (!is.null(vmask)) {
    off <- !vmask & row(v) != col(v)
    vm[off] <- vfix[off]
  }
  for (k in order(-cnt)) {
    if (!(hasfree[k] && !in_a[k])) {
      next
    }
    e <- which(lk == k)
    j <- li[e]
    n <- length(e)
    resid <- function(j) {
      lj <- lambda[j, , drop = FALSE]
      r <- s[j, j, drop = FALSE] - lj %*% vm %*% t(lj)
      rd <- pmax(diag(r), 0.01 * sd[j])
      diag(r) <- rd
      list(r = r, rd = rd)
    }
    sc <- NULL
    affine <- FALSE
    # free time scores: the factor only overlaps with factors with fixed
    # loadings (the intercept), and has at least two different fixed loadings
    # itself (an indicator of the intercept without a loading: zero); the
    # residual loadings are then only determined up to a linear
    # transformation, which is chosen to reproduce the fixed loadings
    ov <- unique(lk[li %in% j & lk != k & in_a[lk]])
    if (length(ov) && !any(hasfree[ov])) {
      jx <- c(j, setdiff(unique(li[lk %in% ov]), j))
      yfix <- c(lfix[e], numeric(length(jx) - n))
      isfix <- c(!lfree[e], rep(TRUE, length(jx) - n))
      if (length(unique(yfix[isfix])) >= 2L) {
        ox <- lav_start_mgm_one(resid(jx)$r)
        if (!is.null(ox)) {
          x <- ox$lam[isfix]
          y <- yfix[isfix]
          sxx <- sum((x - mean(x))^2)
          if (sxx > 1e-8 * sum(ox$lam^2)) {
            b <- sum((x - mean(x)) * (y - mean(y))) / sxx
            a <- mean(y) - b * mean(x)
            if (is.finite(b) && b != 0) {
              sc <- list(lam = (a + b * ox$lam)[seq_len(n)], var = 1 / b^2)
              affine <- TRUE
            }
          }
        }
      }
    }
    rr <- resid(j)
    rd <- rr$rd
    o <- if (affine) NULL else lav_start_mgm_one(rr$r)
    if (is.null(sc) && !is.null(o)) {
      sc <- lav_start_mgm_metric(o$lam, lfree[e], lfix[e], var_free[k],
                                 var_fix[k], sd[j])
    }
    if (is.null(sc)) {
      sc <- lav_start_mgm_metric(sqrt(0.05 * rd), lfree[e], lfix[e],
                                 var_free[k], var_fix[k], sd[j])
    }
    if (is.null(sc)) {
      next
    }
    lv[e] <- ifelse(lfree[e], sc$lam, lfix[e])
    vkk <- if (var_free[k]) sc$var else var_fix[k]
    if (!affine) {
      thd[j] <- ifelse(thd_free[j], clip(rd - lv[e]^2 * vkk, j), thd[j])
    }
    v[k, k] <- vm[k, k] <- vkk
    known[k] <- TRUE
    lambda <- lmat()
    if (affine) {
      refit <- c(refit, k)
    }
  }
  if (length(refit)) {
    # V again, given all these loadings
    set <- sort(c(a_set, refit))
    vv <- solve_v(lambda[, set, drop = FALSE], set, need)
    if (!is.null(vv) && all(diag(vv$v) > 0)) {
      v[set, set] <- vv$v
      a_set <- set
      ai <- vv$ai
      wa <- vv$wa
    }
  }
  cross <- function(x) {
    out <- matrix(0, m, ncol(x))
    if (!is.null(wa)) {
      out[a_set, ] <- ai %*% crossprod(wa, x)
    }
    out
  }
  list(lv = lv, thd = thd, v = v, known = known, cross = cross,
       lambda = lambda)
}

# shrink the (free) off-diagonal elements of a symmetric matrix until the
# matrix (rows/columns 'idx' only) is positive definite
lav_start_mgm_shrink <- function(x, off, idx = seq_len(ncol(x)),
                                 steps = c(1, 0.9, 0.75, 0.5, 0.25, 0)) {
  for (f in steps) {
    out <- x
    out[off] <- f * x[off]
    if (f == 0 || length(idx) == 0L) {
      break
    }
    ch <- tryCatch(chol(out[idx, idx, drop = FALSE]),
                   error = function(e) NULL)
    if (!is.null(ch)) {
      break
    }
  }
  out
}

# one group: spec (see lav_start_mgm_spec()), s (sample covariance matrix),
# ybar (sample means); impose: list(lv, thd, beta) (all optional): values
# that are taken as given (the staged pooling for equality constraints)
lav_start_mgm_group <- function(spec, s, ybar = NULL, impose = NULL,
                                exact = TRUE) {
  p <- spec$p
  m <- spec$m
  li <- spec$li
  lk <- spec$lk
  lfree <- spec$lfree
  lfix <- spec$lfix
  thd_free <- spec$thd_free
  thd_fix <- spec$thd_fix
  if (!is.null(impose$lv)) {
    lfix <- impose$lv
    lfree[] <- FALSE
  }
  if (!is.null(impose$thd)) {
    thd_fix <- impose$thd
    thd_free[] <- FALSE
  }
  bfree <- spec$beta_free
  bfix <- spec$beta_fix
  if (!is.null(impose$beta)) {
    bfix <- impose$beta
    bfree[] <- FALSE
  }
  vfree <- diag(spec$psi_free)
  vfix <- diag(spec$psi_fix)
  bs <- bfree | bfix != 0
  # a factor whose scale is only set by its fixed (residual) variance can be
  # rescaled afterwards: eta_i -> eta_i / c, loadings and outgoing
  # regressions times c, incoming regressions divided by c
  resc <- !vfree & vfix > 0 & tabulate(lk[!lfree & lfix != 0], m) == 0L &
    colSums(!bfree & bfix != 0) == 0L & rowSums(!bfree & bfix != 0) == 0L &
    rowSums(bs) > 0L
  ms <- lav_start_mgm_meas(s, m, li, lk, lfree, lfix, thd_free, thd_fix,
    vfree, vfix,
    vmask = if (spec$has_beta) NULL else spec$psi_free,
    vfix = spec$psi_fix, oi = spec$oi, oj = spec$oj, exact = exact
  )
  v <- ms$v
  known <- ms$known
  beta <- bfix
  bdone <- matrix(FALSE, m, m)
  repeat {
    # one level up, until done
    cand <- which(!known & colSums(bs) > 0 &
      colSums(bs & !known) == 0)
    if (!length(cand)) {
      break
    }
    ch <- which(rowSums(bs[, cand, drop = FALSE]) > 0)
    if (any(diag(v)[ch] <= 0)) {
      break
    }
    ent <- which(bs[ch, cand, drop = FALSE], arr.ind = TRUE)
    pos <- cbind(ch[ent[, 1]], cand[ent[, 2]])
    up <- lav_start_mgm_meas(
      v[ch, ch, drop = FALSE], length(cand), ent[, 1],
      ent[, 2], bfree[pos], bfix[pos], vfree[ch] | resc[ch], vfix[ch],
      vfree[cand], vfix[cand]
    )
    oth <- setdiff(which(known), ch)
    v[cand, cand] <- up$v
    vc <- up$cross(v[ch, ch, drop = FALSE] - diag(up$thd, length(ch)))
    v[cand, ch] <- vc
    v[ch, cand] <- t(vc)
    if (length(oth)) {
      vo <- up$cross(v[ch, oth, drop = FALSE])
      v[cand, oth] <- vo
      v[oth, cand] <- t(vo)
    }
    beta[pos] <- up$lv
    bdone[pos] <- TRUE
    known[cand] <- TRUE
  }
  lv <- ms$lv
  thd <- ms$thd
  # regressions (per equation), given the loadings of the higher-order
  # factors
  for (i in which(rowSums(bfree & !bdone) > 0)) {
    pa <- which(bfree[i, ] & !bdone[i, ])
    b0 <- beta[i, ]
    b0[pa] <- 0
    rhs <- v[pa, i] - v[pa, , drop = FALSE] %*% b0
    new <- tryCatch(solve(v[pa, pa, drop = FALSE], rhs),
                    error = function(e) NULL)
    beta[i, pa] <- if (is.null(new) || !all(is.finite(new))) 0 else new
  }
  # (a factor that is still unknown: no column of regressions at zero)
  for (h in which(!known & colSums(bfree) > 0)) {
    i <- which(bfree[, h])
    if (all(beta[i, h] == 0)) {
      beta[i, h] <- 0.1
    }
  }
  ib <- diag(m) - beta
  pfull <- ib %*% v %*% t(ib)
  for (i in which(resc)) {
    # the fixed residual variances
    r <- pfull[i, i]
    if (!is.finite(r) || r <= 0) {
      next
    }
    cc <- sqrt(r / vfix[i])
    lv[lk == i] <- lv[lk == i] * cc
    beta[, i] <- beta[, i] * cc
    beta[i, ] <- beta[i, ] / cc
    v[i, ] <- v[i, ] / cc
    v[, i] <- v[, i] / cc
  }
  if (any(resc)) {
    ib <- diag(m) - beta
    pfull <- ib %*% v %*% t(ib)
  }
  lambda <- lav_start_mgm_mat(li, lk, lv, c(p, m))
  nu <- alpha <- NULL
  if (spec$meanstructure) {
    nu <- ifelse(spec$nu_free, ybar, spec$nu_fix)
    alpha <- spec$al_fix
    # observed variables in the structural part: sample means
    ob <- !spec$thd_free[spec$single_j] & spec$thd_fix[spec$single_j] == 0
    sj <- spec$single_j[ob]
    sk <- spec$single_k[ob]
    alpha[sk] <- ifelse(spec$al_free[sk], ybar[sj], spec$al_fix[sk])
  }
  # residual covariances
  theta <- diag(thd, p)
  if (length(spec$oi)) {
    lvm <- lambda %*% v
    tho <- s[cbind(spec$oi, spec$oj)] -
      rowSums(lvm[spec$oi, , drop = FALSE] * lambda[spec$oj, , drop = FALSE])
    theta[cbind(spec$oi, spec$oj)] <- tho
    theta[cbind(spec$oj, spec$oi)] <- tho
    # keep every block positive definite
    for (idx in spec$blocks) {
      tb <- theta[idx, idx, drop = FALSE]
      theta[idx, idx] <- lav_start_mgm_shrink(tb, off = row(tb) != col(tb),
        steps = c(1, 0.5, 0.25, 0)
      )
    }
  }
  psi <- ifelse(spec$psi_free, pfull, spec$psi_fix)
  bad <- diag(spec$psi_free) & (!is.finite(diag(psi)) | diag(psi) <= 0)
  diag(psi)[bad] <- 0.05 * pmax(abs(diag(v))[bad], 1e-3)
  psi[!is.finite(psi)] <- 0
  off <- spec$psi_free & row(psi) != col(psi)
  psi <- lav_start_mgm_shrink(psi, off = off, idx = which(diag(psi) > 0))

  list(lambda = lambda, theta = theta, psi = psi, beta = beta, nu = nu,
       alpha = alpha)
}

# means: nu and alpha by least squares, given Lambda and B (all groups at
# once, equal elements share a column):
#     min sum_g |ybar - nu - Lambda (I - B)^-1 alpha|^2
# (also without free latent means: with regressions on covariates, or fixed
#  nonzero latent means, nu is not ybar)
# red: the id of the (reduced) parameter for every unconstrained parameter
lav_start_mgm_means <- function(parts, specs, ybar, red) {
  todo <- any(vapply(specs, function(sp) {
    sp$meanstructure && (any(sp$al_free) || any(sp$al_fix != 0))
  }, TRUE))
  if (!todo) {
    return(parts)
  }
  ng <- length(parts)
  ids <- integer(0)
  for (g in seq_len(ng)) {
    sp <- specs[[g]]
    ids <- c(ids, red[sp$nu_id[sp$nu_free]], red[sp$al_id[sp$al_free]])
  }
  ids <- unique(ids)
  if (length(ids) == 0L) {
    return(parts)
  }
  ptot <- sum(vapply(specs, function(sp) sp$p, 1L))
  x <- matrix(0, ptot, length(ids))
  yy <- numeric(ptot)
  r0 <- 0L
  for (g in seq_len(ng)) {
    sp <- specs[[g]]
    pt <- parts[[g]]
    p <- sp$p
    la <- pt$lambda %*% solve(diag(sp$m) - pt$beta)
    rows <- r0 + seq_len(p)
    yy[rows] <- ybar[[g]] - ifelse(sp$nu_free, 0, sp$nu_fix) -
      as.vector(la %*% ifelse(sp$al_free, 0, sp$al_fix))
    nf <- which(sp$nu_free)
    if (length(nf)) {
      cc <- cbind(r0 + nf, match(red[sp$nu_id[nf]], ids))
      x[cc] <- x[cc] + 1
    }
    for (a in which(sp$al_free)) {
      col <- match(red[sp$al_id[a]], ids)
      x[rows, col] <- x[rows, col] + la[, a]
    }
    r0 <- r0 + p
  }
  b <- as.vector(solve(crossprod(x) + diag(1e-8, length(ids)),
                       crossprod(x, yy)))
  if (!all(is.finite(b))) {
    return(parts)
  }
  for (g in seq_len(ng)) {
    sp <- specs[[g]]
    nf <- which(sp$nu_free)
    af <- which(sp$al_free)
    parts[[g]]$nu[nf] <- b[match(red[sp$nu_id[nf]], ids)]
    parts[[g]]$alpha[af] <- b[match(red[sp$al_id[af]], ids)]
  }
  parts
}

# the patterns of the model matrices of group g; NULL if the model can not
# be handled
lav_start_mgm_spec <- function(lavmodel = NULL, g = 1L) {
  mm_in_group <- seq_len(lavmodel@nmat[g]) + cumsum(c(0L, lavmodel@nmat))[g]
  nm <- names(lavmodel@GLIST)[mm_in_group]
  val <- function(what) lavmodel@GLIST[[mm_in_group[nm == what]]]
  # ids of the free parameters (0 = fixed)
  ids <- function(what) {
    mm <- mm_in_group[nm == what]
    out <- lavmodel@GLIST[[mm]]
    out[] <- 0
    out[lavmodel@m.free.idx[[mm]]] <- lavmodel@x.unco.idx[[mm]]
    out
  }
  lam <- val("lambda")
  lam_id <- ids("lambda")
  p <- nrow(lam)
  m <- ncol(lam)
  if (p < 2L || m < 1L) {
    return(NULL)
  }
  nz <- which(lam_id > 0 | lam != 0, arr.ind = TRUE)
  th <- val("theta")
  th_id <- ids("theta")
  th_id <- pmax(th_id, t(th_id))
  lo <- lower.tri(th)
  if (any(lo & th_id == 0 & th != 0)) {
    # fixed nonzero residual covariance
    return(NULL)
  }
  oo <- which(lo & th_id > 0, arr.ind = TRUE)
  ps <- val("psi")
  ps_id <- ids("psi")
  ps_id <- pmax(ps_id, t(ps_id))
  spec <- list(
    p = p, m = m, li = as.integer(nz[, 1]), lk = as.integer(nz[, 2]),
    lfree = lam_id[nz] > 0, lfix = lam[nz],
    thd_free = diag(th_id) > 0, thd_fix = diag(th),
    oi = as.integer(oo[, 2]), oj = as.integer(oo[, 1]),
    psi_free = ps_id > 0, psi_fix = ps,
    meanstructure = lavmodel@meanstructure
  )
  spec$lfix[spec$lfree] <- 0
  spec$thd_fix[spec$thd_free] <- 0
  spec$psi_fix[spec$psi_free] <- 0
  spec$beta_free <- matrix(FALSE, m, m)
  spec$beta_fix <- matrix(0, m, m)
  if ("beta" %in% nm) {
    spec$beta_free <- ids("beta") > 0
    spec$beta_fix <- val("beta")
    spec$beta_fix[spec$beta_free] <- 0
  }
  spec$has_beta <- any(spec$beta_free) || any(spec$beta_fix != 0)
  if (spec$meanstructure) {
    if (!("nu" %in% nm)) {
      return(NULL)
    }
    spec$nu_id <- as.vector(ids("nu"))
    spec$nu_free <- spec$nu_id > 0
    spec$nu_fix <- as.vector(val("nu"))
    spec$nu_fix[spec$nu_free] <- 0
    if ("alpha" %in% nm) {
      spec$al_id <- as.vector(ids("alpha"))
      spec$al_fix <- as.vector(val("alpha"))
    } else {
      spec$al_id <- integer(m)
      spec$al_fix <- numeric(m)
    }
    spec$al_free <- spec$al_id > 0
    spec$al_fix[spec$al_free] <- 0
  }
  # blocks: the connected components of the residual covariance graph
  par <- seq_len(p)
  find <- function(x) {
    while (par[x] != x) x <- par[x]
    x
  }
  for (e in seq_along(spec$oi)) {
    ra <- find(spec$oi[e])
    rb <- find(spec$oj[e])
    if (ra != rb) {
      par[max(ra, rb)] <- min(ra, rb)
    }
  }
  root <- vapply(seq_len(p), find, 1L)
  tab <- split(seq_len(p), root)
  spec$blocks <- unname(tab[lengths(tab) > 1L])
  # single-indicator factors
  cnt <- tabulate(spec$lk, m)
  sk <- which(cnt == 1L)
  sj <- spec$li[match(sk, spec$lk)]
  keep <- !(sj %in% unlist(spec$blocks)) & !duplicated(sj)
  spec$single_j <- sj[keep]
  spec$single_k <- sk[keep]

  spec$mm_in_group <- mm_in_group
  spec$mm_names <- nm
  spec
}

# equality constraints: the id of the (reduced) parameter for every
# unconstrained parameter (two parameters have the same id if their rows in
# the K matrix are the same)
lav_start_mgm_red <- function(lavmodel = NULL) {
  n <- lavmodel@nx.unco
  if (lavmodel@ceq.simple.only) {
    k_mat <- lavmodel@ceq.simple.K
    k0 <- numeric(n)
  } else if (lavmodel@eq.constraints) {
    k_mat <- lavmodel@eq.constraints.K
    k0 <- lavmodel@eq.constraints.k0
  } else {
    return(seq_len(n))
  }
  if (nrow(k_mat) != n || ncol(k_mat) == 0L) {
    return(seq_len(n))
  }
  # (a fixed 'random' vector; the random seed is left alone)
  r <- sin(seq_len(ncol(k_mat)) * 12.9898) * 43758.5453
  r <- r - floor(r) + 0.5
  key <- signif(as.vector(k_mat %*% r) + 0.7310585 * k0, 8)
  match(key, unique(key))
}

# the starting values (all groups); value: x (unco), or NULL
lav_start_mgm_x <- function(lavmodel = NULL, s = NULL, ybar = NULL,
                            specs = NULL, exact = TRUE) {
  ng <- length(specs)
  red <- lav_start_mgm_red(lavmodel)
  n <- lavmodel@nx.unco
  x0 <- numeric(n)
  for (mm in seq_along(lavmodel@GLIST)) {
    x0[lavmodel@x.unco.idx[[mm]]] <-
      lavmodel@GLIST[[mm]][lavmodel@m.free.idx[[mm]]]
  }
  pack <- function(parts) {
    x <- x0
    for (g in seq_len(ng)) {
      sp <- specs[[g]]
      for (what in sp$mm_names) {
        mm <- sp$mm_in_group[sp$mm_names == what]
        if (is.null(parts[[g]][[what]])) {
          next
        }
        x[lavmodel@x.unco.idx[[mm]]] <-
          parts[[g]][[what]][lavmodel@m.free.idx[[mm]]]
      }
    }
    x
  }
  # equal parameters: the mean (and, for general linear constraints, the
  # projection on the constraints)
  pool <- function(x) {
    x <- as.vector(tapply(x, red, mean))[red]
    if (!lavmodel@ceq.simple.only && lavmodel@eq.constraints &&
      ncol(lavmodel@eq.constraints.K) > 0L) {
      k_mat <- lavmodel@eq.constraints.K
      k0 <- lavmodel@eq.constraints.k0
      x <- as.vector(k_mat %*% crossprod(k_mat, x - k0)) + k0
    }
    x
  }
  unpack <- function(x) {
    lapply(seq_len(ng), function(g) {
      sp <- specs[[g]]
      out <- list()
      for (what in c("lambda", "theta", "beta")) {
        mm <- sp$mm_in_group[sp$mm_names == what]
        if (length(mm) == 0L) {
          next
        }
        tmp <- lavmodel@GLIST[[mm]]
        tmp[lavmodel@m.free.idx[[mm]]] <- x[lavmodel@x.unco.idx[[mm]]]
        out[[what]] <- tmp
      }
      imp <- list(lv = out$lambda[cbind(sp$li, sp$lk)], thd = diag(out$theta))
      imp$beta_full <- out$beta
      imp
    })
  }
  parts <- lapply(seq_len(ng), function(g) {
    lav_start_mgm_group(specs[[g]], s[[g]], ybar[[g]], exact = exact)
  })
  if (anyDuplicated(red) || lavmodel@eq.constraints) {
    # staged pooling
    pa <- unpack(pool(pack(parts)))
    parts <- lapply(seq_len(ng), function(g) {
      lav_start_mgm_group(specs[[g]], s[[g]], ybar[[g]],
        impose = list(lv = pa[[g]]$lv, thd = pa[[g]]$thd), exact = exact
      )
    })
    pb <- unpack(pool(pack(parts)))
    parts <- lapply(seq_len(ng), function(g) {
      lav_start_mgm_group(specs[[g]], s[[g]], ybar[[g]],
        impose = list(lv = pa[[g]]$lv, thd = pa[[g]]$thd,
                      beta = pb[[g]]$beta_full),
        exact = exact
      )
    })
  }
  parts <- lav_start_mgm_means(parts, specs, ybar, red)
  x <- pool(pack(parts))
  if (!all(is.finite(x))) {
    return(NULL)
  }
  x
}

# can we handle this model?
lav_start_mgm_check <- function(lavmodel = NULL, lavsamplestats = NULL,
                                lavdata = NULL) {
  if (lavmodel@representation != "LISREL" || lavmodel@categorical ||
    lavmodel@multilevel || lavmodel@conditional.x ||
    lavmodel@correlation || lavmodel@composites ||
    lavmodel@nblocks != lavmodel@ngroups || lavmodel@nx.free == 0L) {
    return(FALSE)
  }
  if (!all(names(lavmodel@GLIST) %in%
    c("lambda", "theta", "psi", "beta", "nu", "alpha"))) {
    return(FALSE)
  }
  if (lavmodel@estimator %in% c("none", "PML", "MML", "FML")) {
    return(FALSE)
  }
  if (lavdata@data.type == "none" || lavdata@nlevels > 1L ||
    length(lavsamplestats@cov) == 0L) {
    return(FALSE)
  }
  if (lav_model_rs_flag(lavmodel)) {
    return(FALSE)
  }
  # nonlinear equality constraints: the starting values are not adapted to
  # these constraints, and the path of the (constrained) optimizer may then
  # visit regions where the constraint function can not be evaluated
  if (length(lavmodel@ceq.nonlinear.idx) > 0L) {
    return(FALSE)
  }
  TRUE
}

# main function: MGM-based starting values
#
# value: NULL (the default starting values are kept), or a list with
# elements 'lavmodel' (the new starting values have been filled in) and
# 'used' ("mgm" or "mgm (no purge)")
lav_start_mgm <- function(lavmodel = NULL, lavpartable = NULL,
                          lavsamplestats = NULL, lavdata = NULL,
                          safeguard = TRUE) {
  ok <- tryCatch(
    lav_start_mgm_check(lavmodel = lavmodel, lavsamplestats = lavsamplestats,
                        lavdata = lavdata),
    error = function(e) FALSE
  )
  if (!ok) {
    return(NULL)
  }
  ng <- lavmodel@ngroups

  # sample statistics (missing = "ml": the saturated (EM) estimates)
  s <- ybar <- vector("list", ng)
  for (g in seq_len(ng)) {
    if (lavsamplestats@missing.flag &&
      !is.null(lavsamplestats@missing.h1[[g]]$sigma)) {
      s[[g]] <- lavsamplestats@missing.h1[[g]]$sigma
      ybar[[g]] <- as.vector(lavsamplestats@missing.h1[[g]]$mu)
    } else {
      s[[g]] <- lavsamplestats@cov[[g]]
      ybar[[g]] <- as.vector(lavsamplestats@mean[[g]])
    }
    if (is.null(s[[g]]) || !all(is.finite(s[[g]])) ||
      any(diag(s[[g]]) <= 0)) {
      return(NULL)
    }
    if (lavmodel@meanstructure && (length(ybar[[g]]) != ncol(s[[g]]) ||
      !all(is.finite(ybar[[g]])))) {
      return(NULL)
    }
  }

  # the patterns
  specs <- tryCatch(
    lapply(seq_len(ng), function(g) lav_start_mgm_spec(lavmodel, g)),
    error = function(e) NULL
  )
  if (is.null(specs) || any(vapply(specs, is.null, TRUE))) {
    return(NULL)
  }
  for (g in seq_len(ng)) {
    if (specs[[g]]$p != ncol(s[[g]])) {
      return(NULL)
    }
  }

  # user-specified starting values, bounds
  free_idx <- which(lavpartable$free > 0L)
  user_idx <- free_idx[!is.na(lavpartable$ustart[free_idx])]
  finish <- function(x_unco) {
    if (is.null(x_unco)) {
      return(NULL)
    }
    if (lavmodel@ceq.simple.only) {
      x_unco <- as.vector(tapply(x_unco,
        max.col(lavmodel@ceq.simple.K, ties.method = "first"), mean))
    }
    x <- x_unco
    if (length(x) != lavmodel@nx.free) {
      return(NULL)
    }
    if (!is.null(lavpartable$lower)) {
      lower <- lavpartable$lower[free_idx]
      bad_idx <- which(x[lavpartable$free[free_idx]] < lower)
      x[lavpartable$free[free_idx[bad_idx]]] <- lower[bad_idx]
    }
    if (!is.null(lavpartable$upper)) {
      upper <- lavpartable$upper[free_idx]
      bad_idx <- which(x[lavpartable$free[free_idx]] > upper)
      x[lavpartable$free[free_idx[bad_idx]]] <- upper[bad_idx]
    }
    x[lavpartable$free[user_idx]] <- lavpartable$ustart[user_idx]
    x
  }
  fval <- function(x) {
    if (is.null(x)) {
      return(Inf)
    }
    fx <- tryCatch(
      suppressWarnings(as.numeric(lav_model_objective(
        lavmodel = lav_model_set_parameters(lavmodel, x = x),
        lavsamplestats = lavsamplestats, lavdata = lavdata
      ))),
      error = function(e) Inf
    )
    if (length(fx) != 1L || !is.finite(fx)) Inf else fx
  }
  start_x <- function(exact) {
    finish(tryCatch(
      suppressWarnings(lav_start_mgm_x(
        lavmodel = lavmodel, s = s, ybar = ybar, specs = specs, exact = exact
      )),
      error = function(e) NULL
    ))
  }

  x <- start_x(exact = TRUE)
  used <- "mgm"
  if (safeguard) {
    fx <- fval(x)
    # the version without purge/masks (only computed if it can differ)
    differ <- any(vapply(specs, function(sp) {
      length(sp$oi) > 0L || anyDuplicated(sp$li) > 0L
    }, TRUE))
    if (differ) {
      x2 <- start_x(exact = FALSE)
      fx2 <- fval(x2)
      if (fx2 < fx) {
        x <- x2
        fx <- fx2
        used <- "mgm (no purge)"
      }
    }
    # the default starting values
    # (they are kept, unless the new ones are clearly better)
    f0 <- fval(lav_model_get_parameters(lavmodel))
    if (!is.finite(fx) || fx > f0 - 1e-6 * (1 + abs(f0))) {
      return(NULL)
    }
  }
  if (is.null(x)) {
    return(NULL)
  }

  list(lavmodel = lav_model_set_parameters(lavmodel, x = x), used = used)
}
