# the multivariate normal distribution + missing values
#  (so-called 'FIML')

# 1) loglikelihood (from raw data, or sample statistics)
# 2) derivatives with respect to mu, Sigma, vech(Sigma)
# 3) casewise scores with respect to mu, vech(Sigma), mu + vech(Sigma)
# 4) hessian of mu + vech(Sigma)
# 5) (unit) information of mu + vech(Sigma)
#    5a: (unit)    expected information
#    5b: (unit)    observed information
#    5c: (unit) first.order information
#    5d: lav_mvn_mi_info_both (both observed + first.order)

# 6) inverted information h0 mu + vech(Sigma)
#    6a: /
#    6b: /
#    6c: /
# 7) ACOV h0 mu + vech(Sigma)
#    7a: 1/N * inverted expected    information
#    7b: 1/N * inverted observed    information
#    7c: 1/N * inverted first-order information
#    7d: sandwich acov

# 10) additional functions
#      - lav_mvnorm_missing_impute_pattern
#      - lav_mvnorm_missing_estep


# YR 09 Feb 2016: first version
# YR 19 Mar 2017: 10)
# YR 01 Jul 2018: first_order functions gain cluster.idx= argument
# YR 03 Okt 2018: a few functions gain a wt= argument
# YR 03 Jul 2026: use shared kernels from lav_mvnorm_kernels.R


# 1) likelihood

# 1a: input is raw data
#  - two strategies: 1) using missing patterns (pattern = TRUE)
#                    2) truly case per case    (pattern = FALSE)
#    depending on the sample size, missing patterns, etc... one can be
#    (much) faster than the other
lav_mvn_mi_loglik_data <- function(y = NULL,
                                           mu = NULL,
                                           wt = NULL,
                                           sigma_1 = NULL,
                                           x_idx = integer(0L),
                                           casewise = FALSE,
                                           pattern = TRUE,
                                           sinv_method = "eigen",
                                           log2pi = TRUE,
                                           minus_two = FALSE) {
  if (pattern) {
    llik <- lav_mvn_mi_llik_pattern(
      y = y, wt = wt, mu = mu,
      sigma_1 = sigma_1, x_idx = x_idx, sinv_method = sinv_method,
      log2pi = log2pi, minus_two = minus_two
    )
  } else {
    llik <- lav_mvn_mi_llik_casewise(
      y = y, wt = wt, mu = mu,
      sigma_1 = sigma_1, x_idx = x_idx, sinv_method = sinv_method,
      log2pi = log2pi, minus_two = minus_two
    )
  }

  if (casewise) {
    loglik <- llik
  } else {
    loglik <- sum(llik, na.rm = TRUE)
  }

  loglik
}

# 1b: input are sample statistics (mean, cov, N) per pattern
lav_mvn_mi_loglik_samp <- function(yp = NULL,
                                                  mu = NULL,
                                                  sigma_1 = NULL,
                                                  x_idx = integer(0L),
                                                  x_mean = NULL,
                                                  x_cov = NULL,
                                                  sinv_method = "eigen",
                                                  log2pi = TRUE,
                                                  minus_two = FALSE) {
  log_2pi <- log(2 * pi)
  pat_n <- length(yp)
  p_1 <- length(yp[[1]]$var.idx)

  # global inverse + logdet
  sigma_inv_1 <- lav_mat_sym_inverse(
    s = sigma_1, logdet = TRUE,
    sinv_method = sinv_method
  )
  sigma_logdet <- attr(sigma_inv_1, "logdet")

  # DIST/logdet per pattern
  dist_1 <- logdet <- p_log_2pi <- numeric(pat_n)

  # for each pattern, compute sigma.inv/logdet; compute DIST for all
  # observations of this pattern
  for (p in seq_len(pat_n)) {
    # observed variables for this pattern
    var_idx <- yp[[p]]$var.idx

    # missing values for this pattern
    na_idx <- which(!var_idx)

    # constant
    p_log_2pi[p] <- sum(var_idx) * log_2pi * yp[[p]]$freq

    # invert Sigma for this pattern
    sigma_inv <- lav_mvn_mi_pattern_inv(
      sigma_inv = sigma_inv_1, na_idx = na_idx,
      logdet = TRUE, sigma_logdet = sigma_logdet
    )
    logdet[p] <- attr(sigma_inv, "logdet") * yp[[p]]$freq

    tt <- yp[[p]]$SY + tcrossprod(yp[[p]]$MY - mu[var_idx])
    dist_1[p] <- sum(sigma_inv * tt) * yp[[p]]$freq
  }

  # loglikelihood all data
  if (log2pi) {
    loglik <- sum(-(p_log_2pi + logdet + dist_1) / 2)
  } else {
    loglik <- sum(-(logdet + dist_1) / 2)
  }

  if (minus_two) {
    loglik <- -2 * loglik
  }

  # x.idx
  if (length(x_idx) > 0L) {
    # conditional loglikelihood (fixed.x = TRUE): subtract the marginal
    # loglikelihood of the x (exogenous) variables. This marginal must be
    # computed using FIML over the missing-data patterns of the x variables
    # themselves; using the complete-data formula (as we did before) is wrong
    # whenever the x variables contain missing values (eg missing = "fiml.x"),
    # as it ignores their missingness (see GitHub issue #226).
    # Note: mu[x_idx]/Sigma[x_idx, x_idx] equal the (model-implied) moments of
    # the x variables, so we do not need x_mean/x_cov.
    xp <- vector("list", length = length(yp))
    for (p in seq_len(length(yp))) {
      var_idx_full <- yp[[p]]$var.idx
      # which x variables are observed in this pattern?
      x_obs <- var_idx_full[x_idx]
      # skip patterns where no x variable is observed (no contribution)
      if (!any(x_obs)) {
        next
      }
      # positions of the observed x variables within the observed block
      obs_full <- which(var_idx_full)
      pos_in_obs <- match(x_idx[x_obs], obs_full)
      # (a single case: SY is 0; do not look at freq: this is the sum of the
      #  sampling weights, if any)
      if (is.matrix(yp[[p]]$SY)) {
        sy_x <- yp[[p]]$SY[pos_in_obs, pos_in_obs, drop = FALSE]
      } else {
        sy_x <- 0
      }
      xp[[p]] <- list(
        SY = sy_x, MY = yp[[p]]$MY[pos_in_obs],
        var.idx = x_obs, freq = yp[[p]]$freq
      )
    }
    # drop the (skipped) empty patterns
    xp <- xp[!vapply(xp, is.null, logical(1L))]

    loglik_x <- lav_mvn_mi_loglik_samp(
      yp = xp,
      mu = mu[x_idx],
      sigma_1 = sigma_1[x_idx, x_idx, drop = FALSE],
      x_idx = integer(0L),
      sinv_method = sinv_method,
      log2pi = log2pi,
      minus_two = minus_two
    )

    loglik <- loglik - loglik_x
  }

  loglik
}

## casewise loglikelihoods

# casewise Sinv.method
lav_mvn_mi_llik_casewise <- function(y = NULL,
                                             wt = NULL,
                                             mu = NULL,
                                             sigma_1 = NULL,
                                             x_idx = integer(0L),
                                             sinv_method = "eigen",
                                             log2pi = TRUE,
                                             minus_two = FALSE) {
  p <- NCOL(y)
  log_2pi <- log(2 * pi)
  mu <- as.numeric(mu)
  ny <- NROW(y)

  # global inverse + logdet
  sigma_inv_1 <- lav_mat_sym_inverse(
    s = sigma_1, logdet = TRUE,
    sinv_method = sinv_method
  )
  sigma_logdet <- attr(sigma_inv_1, "logdet")

  # subtract Mu
  yc <- t(t(y) - mu)

  # DIST/logdet per case
  dist_1 <- logdet <- p_log_2pi <- rep(as.numeric(NA), ny)

  # missing pattern per case
  obs <- !is.na(y)
  p_i <- rowSums(obs)

  # constant
  p_log_2pi <- p_i * log_2pi

  # complete cases first (only an advantage if we have mostly complete
  # observations)
  other_idx <- seq_len(ny)
  complete_idx <- which(p_i == p)
  if (length(complete_idx) > 0L) {
    other_idx <- other_idx[-complete_idx]
    dist_1[complete_idx] <-
      rowSums(yc[complete_idx, , drop = FALSE] %*% sigma_inv_1 *
        yc[complete_idx, , drop = FALSE])
    logdet[complete_idx] <- sigma_logdet
  }

  # non-complete cases
  for (i in other_idx) {
    na_idx <- which(!obs[i, ])

    # catch empty cases
    if (length(na_idx) == p) next

    # invert Sigma for this pattern
    sigma_inv <- lav_mat_sym_inverse_update(
      s_inv = sigma_inv_1,
      rm_idx = na_idx, logdet = TRUE, s_logdet = sigma_logdet
    )
    logdet[i] <- attr(sigma_inv, "logdet")

    # distance for this case
    dist_1[i] <- sum(sigma_inv * crossprod(yc[i, obs[i, ], drop = FALSE]))
  }

  # compute casewise loglikelihoods
  if (log2pi) {
    llik <- -(p_log_2pi + logdet + dist_1) / 2
  } else {
    llik <- -(logdet + dist_1) / 2
  }

  # minus.two
  if (minus_two) {
    llik <- -2 * llik
  }

  # weights?
  if (!is.null(wt)) {
    llik <- llik * wt
  }

  # x.idx
  if (length(x_idx) > 0L) {
    llik_x <- lav_mvn_mi_llik_casewise(
      y = y[, x_idx, drop = FALSE],
      wt = wt, mu = mu[x_idx],
      sigma_1 = sigma_1[x_idx, x_idx, drop = FALSE],
      x_idx = integer(0L), sinv_method = sinv_method,
      log2pi = log2pi, minus_two = minus_two
    )
    llik <- llik - llik_x
  }

  llik
}

# pattern-based, but casewise loglikelihoods
lav_mvn_mi_llik_pattern <- function(y = NULL,
                                            mp = NULL,
                                            wt = NULL,
                                            mu = NULL,
                                            sigma_1 = NULL,
                                            x_idx = integer(0L),
                                            sinv_method = "eigen",
                                            log2pi = TRUE,
                                            minus_two = FALSE) {
  p_1 <- NCOL(y)
  log_2pi <- log(2 * pi)
  mu <- as.numeric(mu)
  ny <- NROW(y)

  # global inverse + logdet
  sigma_inv_1 <- lav_mat_sym_inverse(
    s = sigma_1, logdet = TRUE,
    sinv_method = sinv_method
  )
  sigma_logdet <- attr(sigma_inv_1, "logdet")

  # subtract Mu
  yc <- t(t(y) - mu)

  # DIST/logdet per case
  dist_1 <- logdet <- p_log_2pi <- rep(as.numeric(NA), ny)

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # for each pattern, compute sigma.inv/logdet; compute DIST for all
  # observations of this pattern
  for (p in seq_len(mp$npatterns)) {
    # observed values for this pattern
    var_idx <- mp$pat[p, ]

    # missing values for this pattern
    na_idx <- which(!var_idx)

    # identify cases with this pattern
    case_idx <- mp$case.idx[[p]]

    # constant
    p_log_2pi[case_idx] <- sum(var_idx) * log_2pi

    # invert Sigma for this pattern
    sigma_inv <- lav_mvn_mi_pattern_inv(
      sigma_inv = sigma_inv_1, na_idx = na_idx,
      logdet = TRUE, sigma_logdet = sigma_logdet
    )
    logdet[case_idx] <- attr(sigma_inv, "logdet")

    if (mp$freq[p] == 1L) {
      dist_1[case_idx] <- sum(sigma_inv *
        crossprod(yc[case_idx, var_idx, drop = FALSE]))
    } else {
      dist_1[case_idx] <-
        rowSums(yc[case_idx, var_idx, drop = FALSE] %*% sigma_inv *
          yc[case_idx, var_idx, drop = FALSE])
    }
  }

  # compute casewise loglikelihoods
  if (log2pi) {
    llik <- -(p_log_2pi + logdet + dist_1) / 2
  } else {
    llik <- -(logdet + dist_1) / 2
  }

  # minus.two
  if (minus_two) {
    llik <- -2 * llik
  }

  # weights?
  if (!is.null(wt)) {
    llik <- llik * wt
  }

  # x.idx -- using casewise (as patterns for Y may not be the same as
  #                          patterns for Y[,-x.idx])
  if (length(x_idx) > 0L) {
    llik_x <- lav_mvn_mi_llik_casewise(
      y = y[, x_idx, drop = FALSE],
      wt = wt, mu = mu[x_idx],
      sigma_1 = sigma_1[x_idx, x_idx, drop = FALSE],
      x_idx = integer(0L), sinv_method = sinv_method,
      log2pi = log2pi, minus_two = minus_two
    )
    llik <- llik - llik_x
  }

  llik
}




# 2. Derivatives

# 2a: derivative logl with respect to mu
lav_mvn_mi_dlogl_dmu <- function(y = NULL,
                                         wt = NULL,
                                         mu = NULL,
                                         sigma_1 = NULL,
                                         x_idx = integer(0L),
                                         sigma_inv = NULL,
                                         sinv_method = "eigen") {
  sc <- lav_mvn_mi_sc_mu(
    y = y, wt = wt, mu = mu, sigma_1 = sigma_1,
    x_idx = x_idx, sigma_inv = sigma_inv, sinv_method = sinv_method
  )

  colSums(sc, na.rm = TRUE)
}

# 2abis: using samplestats
lav_mvn_mi_dlogl_dmu_samp <- function(yp = NULL,
                                                     mu = NULL,
                                                     sigma_1 = NULL,
                                                     x_idx = integer(0L),
                                                     sigma_inv = NULL,
                                                     sinv_method = "eigen") {
  pat_n <- length(yp)
  p_1 <- length(yp[[1]]$var.idx)

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # dmu
  dmu <- numeric(p_1)

  # for each pattern, compute sigma.inv
  for (p in seq_len(pat_n)) {
    # observed variables for this pattern
    var_idx <- yp[[p]]$var.idx

    # invert Sigma for this pattern
    sigma_inv_1 <- lav_mvn_mi_pattern_inv(
      sigma_inv = sigma_inv, na_idx = which(!var_idx)
    )

    # dmu for this pattern
    dmu_pattern <- as.numeric(sigma_inv_1 %*% (yp[[p]]$MY - mu[var_idx]))

    # update mu
    dmu[var_idx] <- dmu[var_idx] + (dmu_pattern * yp[[p]]$freq)
  }

  # fixed.x?
  if (length(x_idx) > 0L) {
    dmu[x_idx] <- 0
  }

  dmu
}



# 2b: derivative logl with respect to Sigma (full matrix, ignoring symmetry)
lav_mvn_mi_dlogl_dsigma <- function(m_y = NULL,
                                            l_mp = NULL,
                                            wt = NULL,
                                            m_mu = NULL,
                                            m_sigma = NULL,
                                            x_idx = integer(0L),
                                            sigma_inv = NULL,
                                            sinv_method = "eigen") {
  # missing patterns
  if (is.null(l_mp)) {
    l_mp <- lav_data_mi_patterns(m_y)
  }

  # per-pattern sample statistics
  yp <- lav_samp_mi_patterns(y = m_y, mp = l_mp, wt = wt)

  lav_mvn_mi_dlogl_dsigma_samp(
    yp = yp, mu = as.numeric(m_mu), sigma_1 = m_sigma,
    x_idx = x_idx, sigma_inv = sigma_inv, sinv_method = sinv_method
  )
}

# 2bbis: using samplestats
lav_mvn_mi_dlogl_dsigma_samp <- function(yp = NULL,
                                                        mu = NULL,
                                                        sigma_1 = NULL,
                                                        x_idx = integer(0L),
                                                        sigma_inv = NULL,
                                                        sinv_method = "eigen") {
  pat_n <- length(yp)
  p_1 <- length(yp[[1]]$var.idx)

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # dvechSigma
  d_sigma <- matrix(0, p_1, p_1)

  # for each pattern
  for (p in seq_len(pat_n)) {
    # observed variables for this pattern
    var_idx <- yp[[p]]$var.idx

    # invert Sigma for this pattern
    sigma_inv_1 <- lav_mvn_mi_pattern_inv(
      sigma_inv = sigma_inv, na_idx = which(!var_idx)
    )

    w_tilde <- yp[[p]]$SY + tcrossprod(yp[[p]]$MY - mu[var_idx])

    # dSigma for this pattern
    d_sigma_pattern <- matrix(0, p_1, p_1)
    d_sigma_pattern[var_idx, var_idx] <- -(1 / 2) * (sigma_inv_1 -
      (sigma_inv_1 %*% w_tilde %*% sigma_inv_1))

    # update dSigma
    d_sigma <- d_sigma + (d_sigma_pattern * yp[[p]]$freq)
  }

  # fixed.x?
  if (length(x_idx) > 0L) {
    d_sigma[x_idx, x_idx] <- 0
  }

  d_sigma
}


# 2c: derivative logl with respect to vech(Sigma)
lav_mvn_mi_dlogl_dvechsigma <- function(y = NULL,
                                                wt = NULL,
                                                mu = NULL,
                                                x_idx = integer(0L),
                                                sigma_1 = NULL,
                                                sigma_inv = NULL,
                                                sinv_method = "eigen") {
  d_sigma <- lav_mvn_mi_dlogl_dsigma(
    m_y = y, wt = wt, m_mu = mu,
    m_sigma = sigma_1, x_idx = x_idx, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  dvech_sigma <- as.numeric(lav_mat_dup_pre(
    as.matrix(lav_mat_vec(d_sigma))
  ))

  dvech_sigma
}

# 2cbis: using samplestats
lav_mvnorm_missing_dlogl_dvechsigma_samplestats <- # nolint
  function(yp = NULL,
           mu = NULL,
           sigma_1 = NULL,
           x_idx = integer(0L),
           sigma_inv = NULL,
           sinv_method = "eigen") {
    pat_n <- length(yp)
    p_1 <- length(yp[[1]]$var.idx)

    sigma_inv <- lav_mvn_sigma_inv(
      sigma_1 = sigma_1, sigma_inv = sigma_inv,
      sinv_method = sinv_method
    )

    # dvechSigma
    dvech_sigma <- numeric(p_1 * (p_1 + 1) / 2)

    # for each pattern
    for (p in seq_len(pat_n)) {
      # observed variables for this pattern
      var_idx <- yp[[p]]$var.idx

      # invert Sigma for this pattern
      sigma_inv_1 <- lav_mvn_mi_pattern_inv(
        sigma_inv = sigma_inv, na_idx = which(!var_idx)
      )

      w_tilde <- yp[[p]]$SY + tcrossprod(yp[[p]]$MY - mu[var_idx])

      # dSigma for this pattern
      d_sigma_pattern <- matrix(0, p_1, p_1)
      d_sigma_pattern[var_idx, var_idx] <- -(1 / 2) * (sigma_inv_1 -
        (sigma_inv_1 %*% w_tilde %*% sigma_inv_1))

      # fixed.x?
      if (length(x_idx) > 0L) {
        d_sigma_pattern[x_idx, x_idx] <- 0
      }

      # convert to vechSigma
      dvech_sigma_pattern <- as.numeric(lav_mat_dup_pre(
        as.matrix(lav_mat_vec(d_sigma_pattern))
      ))

      # update dvechSigma
      dvech_sigma <- dvech_sigma + (dvech_sigma_pattern * yp[[p]]$freq)
    }

    dvech_sigma
  }




# 3. Casewise scores

# 3a: casewise scores with respect to mu
lav_mvn_mi_sc_mu <- function(y = NULL,
                                         wt = NULL,
                                         mp = NULL,
                                         mu = NULL,
                                         sigma_1 = NULL,
                                         x_idx = integer(0L),
                                         sigma_inv = NULL,
                                         sinv_method = "eigen") {
  p_1 <- NCOL(y)
  mu <- as.numeric(mu)
  ny <- NROW(y)

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # subtract Mu
  yc <- t(t(y) - mu)

  # dmu per case
  dmu <- matrix(as.numeric(NA), ny, p_1)

  # for each pattern, compute sigma.inv
  for (p in seq_len(mp$npatterns)) {
    # observed values for this pattern
    var_idx <- mp$pat[p, ]

    case_idx <- mp$case.idx[[p]]

    # invert Sigma for this pattern
    sigma_inv_1 <- lav_mvn_mi_pattern_inv(
      sigma_inv = sigma_inv, na_idx = which(!var_idx)
    )

    # compute dMu for all observations of this pattern
    dmu[case_idx, var_idx] <-
      yc[case_idx, var_idx, drop = FALSE] %*% sigma_inv_1
  }

  # weights
  if (!is.null(wt)) {
    dmu <- dmu * wt
  }

  # fixed.x?
  if (length(x_idx) > 0L) {
    dmu[, x_idx] <- 0
  }

  dmu
}

# 3b: casewise scores with respect to vech(Sigma)
lav_mvn_mi_sc_sigma <- function(y = NULL,
                                                 wt = NULL,
                                                 mp = NULL,
                                                 mu = NULL,
                                                 sigma_1 = NULL,
                                                 x_idx = integer(0L),
                                                 sigma_inv = NULL,
                                                 sinv_method = "eigen") {
  p_1 <- NCOL(y)
  mu <- as.numeric(mu)

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # score engine
  sc <- lav_mvn_mi_sc_engine(
    y = y, mp = mp, mu = mu,
    sigma_inv = sigma_inv
  )$sc

  # weights
  if (!is.null(wt)) {
    sc <- sc * wt
  }

  # fixed.x?
  if (length(x_idx) > 0L) {
    sc[, lav_mat_vech_which_idx(n = p_1, idx = x_idx)] <- 0
  }

  sc
}

# 3c: casewise scores with respect to mu + vech(Sigma)
lav_mvn_mi_sc_mu_sigma <- function(y = NULL,
                                                    mp = NULL,
                                                    wt = NULL,
                                                    mu = NULL,
                                                    sigma_1 = NULL,
                                                    x_idx = integer(0L),
                                                    sigma_inv = NULL,
                                                    sinv_method = "eigen") {
  p_1 <- NCOL(y)
  mu <- as.numeric(mu)

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # score engine
  eng <- lav_mvn_mi_sc_engine(
    y = y, mp = mp, mu = mu,
    sigma_inv = sigma_inv
  )

  out <- cbind(eng$dmu, eng$sc)

  # weights
  if (!is.null(wt)) {
    out <- out * wt
  }

  # fixed.x?
  if (length(x_idx) > 0L) {
    not_x <- lav_mat_vech_which_idx(n = p_1, idx = x_idx,
                                       #diagonal = !correlation,
                                       add_idx_at_start = TRUE)
    out[, not_x] <- 0
  }

  out
}


# 4) Hessian of logl
lav_mvn_mi_logl_hessian_data <- function(y = NULL,
                                                 mp = NULL,
                                                 wt = NULL,
                                                 mu = NULL,
                                                 sigma_1 = NULL,
                                                 x_idx = integer(0L),
                                                 sinv_method = "eigen",
                                                 sigma_inv = NULL) {
  # missing patterns
  yp <- lav_samp_mi_patterns(y = y, mp = mp, wt = wt)

  lav_mvnorm_missing_logl_hessian_samplestats(
    yp = yp, mu = mu,
    sigma_1 = sigma_1, x_idx = x_idx, sinv_method = sinv_method,
    sigma_inv = sigma_inv
  )
}

lav_mvnorm_missing_logl_hessian_samplestats <- # nolint
  function(yp = NULL,
           # wt not needed
           mu = NULL,
           sigma_1 = NULL,
           x_idx = integer(0L),
           sinv_method = "eigen",
           sigma_inv = NULL) {
    pat_n <- length(yp)
    p_1 <- length(yp[[1]]$var.idx)

    sigma_inv <- lav_mvn_sigma_inv(
      sigma_1 = sigma_1, sigma_inv = sigma_inv,
      sinv_method = sinv_method
    )

    # the ingredients per pattern
    pat <- vector("list", pat_n)
    for (p in seq_len(pat_n)) {
      var_idx <- yp[[p]]$var.idx
      pat[[p]] <- list(
        var_idx = var_idx,
        # invert Sigma for this pattern
        sigma_inv_1 = lav_mvn_mi_pattern_inv(
          sigma_inv = sigma_inv, na_idx = which(!var_idx)
        ),
        freq = yp[[p]]$freq, my = yp[[p]]$MY, sy = yp[[p]]$SY
      )
    }

    # observed-information blocks, summed over the patterns
    info <- lav_mvn_mi_info_sum(
      pat = pat, p_1 = p_1, mu = mu, sigma_1 = sigma_1
    )
    h11 <- info$i11
    h21 <- info$i21
    h22 <- info$i22

    h12 <- t(h21)

    out <- -1 * rbind(
      cbind(h11, h12),
      cbind(h21, h22)
    )

    # fixed.x?
    out <- lav_mvn_zero_x_idx(out,
      n = p_1, x_idx = x_idx,
      meanstructure = TRUE
    )

    out
  }




# 5) Information

# 5a: expected unit information Mu and vech(Sigma)
#     (only useful under MCAR)
# (old term: Abeta, expected)
#
# fixed.x = TRUE (x_idx): the x variables are not random, so the expectation
# is taken over the other variables only, given the observed values of the x
# variables. Per pattern, this needs the moments of the x variables of the
# cases in that pattern (and not the moments of all the cases, which is what
# we used before: the two only coincide if there are no missing values).
# The result is the observed information of the pattern, where the sample
# statistics of the pattern are replaced by their expectation given x; it is
# the same information as the one that is used if conditional.x = TRUE (see
# lav_mvreg_mi_info_expected()). If mu is not provided, the moments of all
# the cases are used in every pattern.
lav_mvn_mi_info_expected <- function(y = NULL,
                                     mp = NULL,
                                     wt = NULL,
                                     mu = NULL, # only used if x_idx
                                     sigma_1 = NULL,
                                     x_idx = integer(0L),
                                     sigma_inv = NULL,
                                     sinv_method = "eigen") {
  terms <- lav_mvn_mi_info_terms(
    type = "expected", y = y, mp = mp, wt = wt, mu = mu,
    sigma_1 = sigma_1, x_idx = x_idx, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )
  p_1 <- terms$p_1

  # information blocks, summed over the patterns
  info <- lav_mvn_mi_info_sum(
    pat = terms$pat, p_1 = p_1, mu = terms$mu, sigma_1 = sigma_1
  )
  i11 <- info$i11
  i21 <- info$i21
  i22 <- info$i22

  out <- rbind(
    cbind(i11, t(i21)),
    cbind(i21, i22)
  ) / terms$n

  # fixed.x?
  out <- lav_mvn_zero_x_idx(out,
    n = p_1, x_idx = x_idx,
    meanstructure = TRUE
  )

  out
}

# the blocks of the (expected or observed) information of the saturated
# model, summed over the missing patterns (not divided by N):
#
#   i11 = sum_p f_p S_p
#   i21 = sum_p f_p D' (t_p %x% S_p)
#   i22 = sum_p f_p 0.5 D' (S_p %x% T_p) D
#
# where S_p is the (zero-padded) inverse of the observed part of Sigma,
# t_p = S_p (my_p - mu) and T_p = S_p (2 W_p - Sigma) S_p, with W_p = sy_p +
# (my_p - mu)(my_p - mu)'; if my is NULL for a pattern, t_p = 0 and T_p =
# S_p (the expected information); see lav_mvn_mi_info_obs_pattern() for a
# single pattern
#
# pat: a list with (per pattern) var_idx, sigma_inv_1, freq, my, sy (see
# lav_mvn_mi_info_terms())
#
# the kronecker products are not formed per pattern: the elements of
# sum_p f_p (S_p %x% T_p) are the elements of crossprod(SS, TT), where the
# rows of SS and TT are f_p vec(S_p) and vec(T_p); the duplication matrix
# is applied only once
lav_mvn_mi_info_sum <- function(pat = NULL,
                                p_1 = NULL,
                                mu = NULL,
                                sigma_1 = NULL,
                                max_elements = 2e7) {
  p2 <- p_1 * p_1
  npat <- length(pat)
  i11 <- matrix(0, p_1, p_1)
  k21 <- matrix(0, p2, p_1)
  k22 <- matrix(0, p2, p2)

  # chunks of patterns (to limit the memory that is needed)
  chunk <- max(1L, as.integer(max_elements %/% p2))
  for (start in seq.int(1L, npat, by = chunk)) {
    idx <- start:min(npat, start + chunk - 1L)
    ss <- matrix(0, length(idx), p2)
    tt <- matrix(0, length(idx), p2)
    tm <- matrix(0, length(idx), p_1)
    for (i in seq_along(idx)) {
      this <- pat[[idx[i]]]
      var_idx <- this$var_idx
      s_inv <- matrix(0, p_1, p_1)
      s_inv[var_idx, var_idx] <- this$sigma_inv_1
      ss[i, ] <- this$freq * s_inv
      if (is.null(this$my)) {
        tt[i, ] <- s_inv
      } else {
        diff <- this$my - mu[var_idx]
        tm[i, var_idx] <- this$sigma_inv_1 %*% diff
        w_tilde <- this$sy + tcrossprod(diff)
        t_inv <- matrix(0, p_1, p_1)
        t_inv[var_idx, var_idx] <- this$sigma_inv_1 %*%
          (2 * w_tilde - sigma_1[var_idx, var_idx, drop = FALSE]) %*%
          this$sigma_inv_1
        tt[i, ] <- t_inv
      }
    }
    i11 <- i11 + matrix(colSums(ss), p_1, p_1)
    # (t %x% S)[(a,i), j] = t_a S_ij
    k21 <- k21 + matrix(
      aperm(array(crossprod(ss, tm), c(p_1, p_1, p_1)), c(1L, 3L, 2L)),
      p2, p_1
    )
    # (S %x% T)[(i,k), (j,l)] = S_ij T_kl
    k22 <- k22 + matrix(
      aperm(
        array(crossprod(ss, tt), c(p_1, p_1, p_1, p_1)),
        c(3L, 1L, 4L, 2L)
      ),
      p2, p2
    )
  }

  list(
    i11 = i11,
    i21 = lav_mat_dup_pre(k21),
    i22 = 0.5 * lav_mat_dup_pre_post(k22)
  )
}

# the ingredients of the (expected or observed) information, per missing
# pattern: the observed variables (var_idx), the inverse of the observed part
# of Sigma (sigma_inv_1), the (weighted) number of cases (freq), and the
# sample statistics of the pattern (my, sy) that enter the observed
# information (see lav_mvn_mi_info_obs_pattern())
# - type = "observed": my and sy are the mean and the covariance matrix of
#   the cases of the pattern (yp is needed)
# - type = "expected": my and sy are NULL (the information of the pattern is
#   then the complete-data expected information for the observed variables),
#   unless there are fixed x variables (x_idx) and mu is provided: my and sy
#   are then the expectation of these statistics, given the values of the x
#   variables of the cases in the pattern (y and mp are needed)
lav_mvn_mi_info_terms <- function(type = "expected",
                                  y = NULL,
                                  mp = NULL,
                                  wt = NULL,
                                  yp = NULL,
                                  mu = NULL,
                                  sigma_1 = NULL,
                                  x_idx = integer(0L),
                                  sigma_inv = NULL,
                                  sinv_method = "eigen") {
  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  if (type == "observed") {
    p_1 <- length(yp[[1]]$var.idx)
    pat <- vector("list", length(yp))
    for (p in seq_along(yp)) {
      var_idx <- yp[[p]]$var.idx
      pat[[p]] <- list(
        var_idx = var_idx,
        sigma_inv_1 = lav_mvn_mi_pattern_inv(
          sigma_inv = sigma_inv, na_idx = which(!var_idx)
        ),
        freq = yp[[p]]$freq, my = yp[[p]]$MY, sy = yp[[p]]$SY
      )
    }
    n <- sum(sapply(yp, "[[", "freq")) # implicitly: removed empty cases!
    return(list(n = n, p_1 = p_1, mu = as.numeric(mu), pat = pat))
  }

  # expected
  p_1 <- NCOL(y)

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # N
  n <- lav_mvn_mi_nobs(mp = mp, wt = wt)

  # fixed.x: condition on the x variables of the cases in each pattern?
  x_flag <- length(x_idx) > 0L && !is.null(mu)
  if (x_flag) {
    mu <- as.numeric(mu)
    yp <- lav_samp_mi_patterns(y = y, mp = mp, wt = wt)
    is_x <- logical(p_1)
    is_x[x_idx] <- TRUE
  }

  pat <- vector("list", mp$npatterns)
  for (p in seq_len(mp$npatterns)) {
    # observed variables
    var_idx <- mp$pat[p, ]

    # invert Sigma for this pattern
    sigma_inv_1 <- lav_mvn_mi_pattern_inv(
      sigma_inv = sigma_inv, na_idx = which(!var_idx)
    )

    freq <- lav_mvn_mi_pattern_freq(mp = mp, p = p, wt = wt)

    # the x variables that are observed in this pattern (positions within
    # the observed variables of this pattern)
    if (x_flag) {
      xo <- which(is_x[var_idx])
    } else {
      xo <- integer(0L)
    }

    if (length(xo) == 0L) {
      pat[[p]] <- list(
        var_idx = var_idx, sigma_inv_1 = sigma_inv_1, freq = freq,
        my = NULL, sy = NULL
      )
    } else {
      mu_p <- mu[var_idx]
      sigma_p <- sigma_1[var_idx, var_idx, drop = FALSE]

      # moments of the x variables of the cases in this pattern, around
      # the (model-implied) mean
      d_x <- yp[[p]]$MY[xo] - mu_p[xo]
      w_xx <- tcrossprod(d_x)
      if (is.matrix(yp[[p]]$SY)) {
        w_xx <- w_xx + yp[[p]]$SY[xo, xo, drop = FALSE]
      }

      # expectation, given x, of (the deviation of) the mean and of the
      # cross-products around the mean, for all the observed variables
      beta_p <- sigma_p[, xo, drop = FALSE] %*%
        solve(sigma_p[xo, xo, drop = FALSE])
      d_p <- as.numeric(beta_p %*% d_x)
      w_p <- sigma_p - beta_p %*% sigma_p[xo, , drop = FALSE] +
        beta_p %*% w_xx %*% t(beta_p)

      pat[[p]] <- list(
        var_idx = var_idx, sigma_inv_1 = sigma_inv_1, freq = freq,
        my = mu_p + d_p, sy = w_p - tcrossprod(d_p)
      )
    }
  }

  list(n = n, p_1 = p_1, mu = mu, pat = pat)
}

# t(delta) I delta, where I is the (expected or observed) unit information
# for Mu and vech(Sigma) in the presence of missing values, WITHOUT forming I
# (see lav_mvn_mi_info_expected() and
# lav_mvnorm_missing_information_observed_samplestats() for the versions
# where I is formed: per pattern, they need a kronecker product)
#
# - terms: the result of lav_mvn_mi_info_terms()
# - delta: the jacobian of the model: the rows are Mu and vech(Sigma)
# - col_idx: if provided, only the columns col_idx of t(delta) I delta are
#   returned (all the rows), with the diagonal as an attribute ("diag")
#
# per pattern, with S the inverse of the observed part of Sigma (padded with
# zeroes), t = S (my - mu) and T = S (2 W - Sigma) S (W = sy + (my - mu)
# (my - mu)'; t = 0 and T = S if my is NULL), the information of a single
# case is, for two columns of delta with means a1, a2 and (symmetric)
# covariance matrices W1, W2:
#     a1' S a2 + t' W1 S a2 + t' W2 S a1 + 1/2 tr(W1 T W2 S)
# every W is first written as a sum of a few terms d * u u' (an eigenvalue
# decomposition: the derivative of Sigma with respect to a single parameter
# has a low rank), so that per pattern only S u and T u are needed for the
# vectors u: O(p^2) per vector, instead of O(p^4) for the kronecker product
lav_mvn_mi_info_delta <- function(terms = NULL,
                                  sigma_1 = NULL,
                                  delta = NULL,
                                  x_idx = integer(0L),
                                  col_idx = NULL,
                                  rank_tol = 1e-12) {
  p_1 <- terms$p_1
  pstar <- p_1 * (p_1 + 1) / 2
  mu <- terms$mu
  k <- ncol(delta)
  stopifnot(nrow(delta) == p_1 + pstar)

  # fixed.x: the rows (and columns) of the x variables are zero
  not_x <- lav_mat_vech_which_idx(
    n = p_1, idx = x_idx, add_idx_at_start = TRUE
  )
  if (length(not_x) > 0L) {
    delta[not_x, ] <- 0
  }
  am <- delta[seq_len(p_1), , drop = FALSE]
  dv <- delta[p_1 + seq_len(pstar), , drop = FALSE]

  # 1. the covariance part of every column as a sum of terms d * u u'
  full_idx <- matrix(0L, p_1, p_1)
  full_idx[lower.tri(full_idx, diag = TRUE)] <- seq_len(pstar)
  full_idx[upper.tri(full_idx)] <- t(full_idx)[upper.tri(full_idx)]
  vech_row <- row(full_idx)[lower.tri(full_idx, diag = TRUE)]
  vech_col <- col(full_idx)[lower.tri(full_idx, diag = TRUE)]
  u_list <- vector("list", k)
  d_list <- vector("list", k)
  for (j in seq_len(k)) {
    nz <- which(dv[, j] != 0)
    if (length(nz) == 0L) {
      next
    }
    # only the variables that are involved
    v_idx <- sort(unique(c(vech_row[nz], vech_col[nz])))
    w_j <- matrix(dv[full_idx[v_idx, v_idx], j], length(v_idx))
    if (length(v_idx) == 1L) {
      ev <- list(values = w_j[1L, 1L], vectors = matrix(1, 1L, 1L))
    } else {
      ev <- eigen(w_j, symmetric = TRUE)
    }
    keep <- which(abs(ev$values) > rank_tol * max(abs(ev$values)))
    u_j <- matrix(0, p_1, length(keep))
    u_j[v_idx, ] <- ev$vectors[, keep, drop = FALSE]
    u_list[[j]] <- u_j
    d_list[[j]] <- ev$values[keep]
  }
  nr <- vapply(d_list, length, integer(1L))
  u_mat <- do.call(cbind, c(list(matrix(0, p_1, 0L)), u_list))
  d_vec <- as.numeric(unlist(d_list))
  kr <- rep(seq_len(k), nr) # the column of every term
  r_tot <- length(d_vec)

  # the columns for which I %*% delta is needed
  if (is.null(col_idx)) {
    cols <- seq_len(k)
  } else {
    cols <- col_idx
  }
  rsel <- which(kr %in% cols)

  # for the diagonal: all the pairs of terms within a column
  if (!is.null(col_idx) && r_tot > 0L) {
    first <- cumsum(nr) - nr
    pair_i <- unlist(lapply(which(nr > 0L), function(j) {
      rep(first[j] + seq_len(nr[j]), times = nr[j])
    }))
    pair_j <- unlist(lapply(which(nr > 0L), function(j) {
      rep(first[j] + seq_len(nr[j]), each = nr[j])
    }))
    acc_pair <- numeric(length(pair_i))
    acc_cross <- numeric(r_tot)
  }

  # 2. accumulate over the patterns
  qmat <- matrix(0, p_1, p_1)                 # sum f S
  vmat <- matrix(0, p_1, length(rsel))        # sum f (S u) (u' t)
  zmat <- matrix(0, p_1 * p_1, length(rsel))  # sum f vec((T u) (S u)')
  mmat <- matrix(0, p_1 * p_1, p_1)           # sum f (t %x% S)
  any_t <- FALSE
  for (p in seq_along(terms$pat)) {
    this <- terms$pat[[p]]
    oi <- which(this$var_idx)
    po <- length(oi)
    if (po == 0L) {
      next
    }
    freq <- this$freq
    s_inv <- this$sigma_inv_1
    plain <- is.null(this$my)
    qmat[oi, oi] <- qmat[oi, oi] + freq * s_inv

    u_o <- u_mat[oi, , drop = FALSE]
    y2 <- s_inv %*% u_o
    if (plain) {
      y1 <- y2
    } else {
      any_t <- TRUE
      dm <- this$my - mu[oi]
      t_vec <- as.numeric(s_inv %*% dm)
      w_tilde <- this$sy + tcrossprod(dm)
      t_mat <- s_inv %*%
        (2 * w_tilde - sigma_1[oi, oi, drop = FALSE]) %*% s_inv
      y1 <- t_mat %*% u_o
      ut <- colSums(u_o * t_vec)
    }

    # positions of the observed (i, j) pairs in vec()
    pos_o <- as.vector(outer(oi, (oi - 1L) * p_1, "+"))
    row_i <- rep(seq_len(po), times = po)
    row_j <- rep(seq_len(po), each = po)
    if (length(rsel) > 0L) {
      zmat[pos_o, ] <- zmat[pos_o, ] + freq *
        (y1[row_i, rsel, drop = FALSE] * y2[row_j, rsel, drop = FALSE])
    }
    if (!plain) {
      if (length(rsel) > 0L) {
        vmat[oi, ] <- vmat[oi, ] + freq *
          (y2[, rsel, drop = FALSE] * rep(ut[rsel], each = po))
      }
      mmat[pos_o, oi] <- mmat[pos_o, oi] + freq * (t_vec %x% s_inv)
    }

    # the diagonal
    if (!is.null(col_idx) && r_tot > 0L) {
      acc_pair <- acc_pair + freq *
        colSums(u_o[, pair_i, drop = FALSE] * y1[, pair_j, drop = FALSE]) *
        colSums(u_o[, pair_j, drop = FALSE] * y2[, pair_i, drop = FALSE])
      if (!plain) {
        acc_cross <- acc_cross + freq * ut *
          colSums(y2 * am[oi, kr, drop = FALSE])
      }
    }
  }

  # 3. I %*% delta[, cols]
  am_c <- am[, cols, drop = FALSE]
  mean_out <- qmat %*% am_c
  cov_out <- matrix(0, p_1 * p_1, length(cols))
  if (any_t) {
    cov_out <- cov_out + mmat %*% am_c
  }
  if (length(rsel) > 0L) {
    grp <- match(kr[rsel], cols)
    tmp <- rowsum.default(t(zmat) * d_vec[rsel], grp, reorder = FALSE)
    g_idx <- as.integer(rownames(tmp))
    cov_out[, g_idx] <- cov_out[, g_idx] + 0.5 * t(tmp)
    if (any_t) {
      tmp <- rowsum.default(t(vmat) * d_vec[rsel], grp, reorder = FALSE)
      mean_out[, g_idx] <- mean_out[, g_idx] + t(tmp)
    }
  }
  ad <- rbind(mean_out, lav_mat_dup_pre(cov_out)) / terms$n
  if (length(not_x) > 0L) {
    ad[not_x, ] <- 0
  }
  out <- crossprod(delta, ad)

  if (is.null(col_idx)) {
    return((out + t(out)) / 2)
  }

  # the diagonal of t(delta) I delta
  out_diag <- colSums(am * (qmat %*% am))
  if (r_tot > 0L) {
    tmp <- rowsum.default(
      0.5 * d_vec[pair_i] * d_vec[pair_j] * acc_pair, kr[pair_i],
      reorder = FALSE
    )
    g_idx <- as.integer(rownames(tmp))
    out_diag[g_idx] <- out_diag[g_idx] + tmp[, 1L]
    if (any_t) {
      tmp <- rowsum.default(2 * d_vec * acc_cross, kr, reorder = FALSE)
      g_idx <- as.integer(rownames(tmp))
      out_diag[g_idx] <- out_diag[g_idx] + tmp[, 1L]
    }
  }
  attr(out, "diag") <- out_diag / terms$n
  out
}

# 5b: unit observed information Mu and vech(Sigma) from raw data
# (old term: Abeta, observed)
lav_mvn_mi_info_observed_data <- function(y = NULL,
                                                         mp = NULL,
                                                         wt = NULL,
                                                         mu = NULL,
                                                         sigma_1 = NULL,
                                                         x_idx = integer(0L),
                                                         sinv_method = "eigen",
                                                         sigma_inv = NULL) {
  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # N
  n <- lav_mvn_mi_nobs(mp = mp, wt = wt)

  # observed information
  observed <- lav_mvn_mi_logl_hessian_data(
    y = y, mp = mp, wt = wt,
    mu = mu, sigma_1 = sigma_1, x_idx = x_idx,
    sinv_method = sinv_method, sigma_inv = sigma_inv
  )

  -observed / n
}

# 5b-bis: unit observed information Mu and vech(Sigma) from samplestats
lav_mvnorm_missing_information_observed_samplestats <- # nolint
  function(yp = NULL,
           # wt not needed
           mu = NULL,
           sigma_1 = NULL,
           x_idx = integer(0L),
           sinv_method = "eigen",
           sigma_inv = NULL) {
    n <- sum(sapply(yp, "[[", "freq")) # implicitly: removed empty cases!

    # observed information
    observed <- lav_mvnorm_missing_logl_hessian_samplestats(
      yp = yp, mu = mu,
      sigma_1 = sigma_1, x_idx = x_idx, sinv_method = sinv_method,
      sigma_inv = sigma_inv
    )

    -observed / n
  }

# 5c: unit first-order information Mu and vech(Sigma) from raw data
# (old term: Bbeta)
lav_mvn_mi_info_firstorder <- function(y = NULL,
                                                      mp = NULL,
                                                      wt = NULL,
                                                      cluster_idx = NULL,
                                                      mu = NULL,
                                                      sigma_1 = NULL,
                                                      x_idx = integer(0L),
                                                      sinv_method = "eigen",
                                                      sigma_inv = NULL) {
  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # N
  n <- lav_mvn_mi_nobs(mp = mp, wt = wt)

  sc <- lav_mvn_mi_sc_mu_sigma(
    y = y, mp = mp, wt = wt,
    mu = mu, sigma_1 = sigma_1, x_idx = x_idx, sinv_method = sinv_method,
    sigma_inv = sigma_inv
  )

  # handle clustering
  if (!is.null(cluster_idx)) {
    # take the sum within each cluster
    sc <- rowsum(sc, group = cluster_idx, reorder = FALSE, na.rm = TRUE)

    # lower bias is number of clusters is not very high
    n_c <- nrow(sc)
    correction_factor <- n_c / (n_c - 1)
    sc <- sc * sqrt(correction_factor)
  }

  lav_mat_crossprod(sc) / n
}

# 5d: both unit first-order information and expected/observed information
#     from raw data, in one go
lav_mvn_mi_info_both <- function(y = NULL,
                                                mp = NULL,
                                                wt = NULL,
                                                cluster_idx = NULL,
                                                mu = NULL,
                                                sigma_1 = NULL,
                                                x_idx = integer(0L),
                                                sinv_method = "eigen",
                                                sigma_inv = NULL,
                                                information = "observed") {
  p_1 <- NCOL(y)
  mu <- as.numeric(mu)

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  # N
  n <- lav_mvn_mi_nobs(mp = mp, wt = wt)

  # Abeta: expected or observed unit information
  if (information == "expected") {
    abeta <- lav_mvn_mi_info_expected(
      y = y, mp = mp, wt = wt, mu = mu,
      sigma_1 = sigma_1, x_idx = x_idx, sigma_inv = sigma_inv,
      sinv_method = sinv_method
    )
  } else {
    yp <- lav_samp_mi_patterns(y = y, mp = mp, wt = wt)
    abeta <- lav_mvnorm_missing_information_observed_samplestats(
      yp = yp, mu = mu,
      sigma_1 = sigma_1, x_idx = x_idx, sinv_method = sinv_method,
      sigma_inv = sigma_inv
    )
  }

  # Bbeta: first-order unit information (from the casewise scores)
  eng <- lav_mvn_mi_sc_engine(
    y = y, mp = mp, mu = mu,
    sigma_inv = sigma_inv
  )
  sc <- cbind(eng$dmu, eng$sc)

  # weights
  if (!is.null(wt)) {
    sc <- sc * wt
  }

  # fixed.x?
  if (length(x_idx) > 0L) {
    not_x <- lav_mat_vech_which_idx(n = p_1, idx = x_idx,
                                       #diagonal = !correlation,
                                       add_idx_at_start = TRUE)
    sc[, not_x] <- 0
  }

  # handle clustering
  if (!is.null(cluster_idx)) {
    # take the sum within each cluster
    sc <- rowsum(sc, group = cluster_idx, reorder = FALSE, na.rm = TRUE)

    # lower bias is number of clusters is not very high
    n_c <- nrow(sc)
    correction_factor <- n_c / (n_c - 1)
    sc <- sc * sqrt(correction_factor)
  }

  # first order information
  bbeta <- lav_mat_crossprod(sc) / n

  list(Abeta = abeta, Bbeta = bbeta)
}


# 6) inverted information h0 mu + vech(Sigma)

#    6a: (unit) inverted expected information
#    NOT USED: is not equal to solve(expected)
#    (although it does converge to the same solution eventually)

#    6b: /

#    6c: /


# 7) ACOV h0 mu + vech(Sigma)

#    7a: 1/N * inverted expected    information

#    7b: 1/N * inverted observed    information

#    7c: 1/N * inverted first-order information

#    7d: sandwich acov



# 10) other stuff

# single imputation missing cells, under the normal model, pattern-based
# FIXME: add wt
lav_mvn_mi_impute_pattern <- function(y = NULL,
                                              mp = NULL,
                                              mu = NULL,
                                              sigma_1 = NULL,
                                              sigma_inv = NULL,
                                              sinv_method = "eigen") {
  mu <- as.numeric(mu)

  # complete data
  y_complete <- y

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # subtract Mu
  yc <- t(t(y) - mu)

  # fill in data per pattern
  for (p in seq_len(mp$npatterns)) {
    # observed values for this pattern
    var_idx <- mp$pat[p, ]

    # if complete, nothing to do
    if (all(var_idx)) {
      next
    }

    # missing values for this pattern
    na_idx <- which(!var_idx)

    # extract observed data for these (centered) cases
    oc <- yc[mp$case.idx[[p]], mp$pat[p, ], drop = FALSE]

    # invert Sigma (Sigma_22, observed part only) for this pattern
    sigma_22_inv <- try(
      lav_mat_sym_inverse_update(
        s_inv = sigma_inv, rm_idx = na_idx, logdet = FALSE
      ),
      silent = TRUE
    )
    if (inherits(sigma_22_inv, "try-error")) {
      lav_msg_stop(gettext("Sigma_22.inv cannot be inverted"))
    }

    # estimate missing values in this pattern
    sigma_12 <- sigma_1[!var_idx, var_idx, drop = FALSE]
    y_missing <- t(sigma_12 %*% sigma_22_inv %*% t(oc) + mu[!var_idx])

    # complete data for this pattern
    y_complete[mp$case.idx[[p]], !var_idx] <- y_missing
  }

  y_complete
}


# E-step: expectations of sum, sum of squares, sum of crossproducts
# plus correction
lav_mvn_mi_estep <- function(y = NULL,
                                     mp = NULL,
                                     wt = NULL,
                                     mu = NULL,
                                     sigma_1 = NULL,
                                     sigma_inv = NULL,
                                     sinv_method = "eigen") {
  p_1 <- NCOL(y)
  mu <- as.numeric(mu)

  # missing patterns
  if (is.null(mp)) {
    mp <- lav_data_mi_patterns(y)
  }

  sigma_inv <- lav_mvn_sigma_inv(
    sigma_1 = sigma_1, sigma_inv = sigma_inv,
    sinv_method = sinv_method
  )

  # T1, T2
  t1 <- numeric(p_1)
  t2 <- matrix(0, p_1, p_1)

  # update T1 and T2 per pattern
  for (p in seq_len(mp$npatterns)) {
    # observed values for this pattern
    var_idx <- mp$pat[p, ]

    # extract observed data
    o <- y[mp$case.idx[[p]], mp$pat[p, ], drop = FALSE]

    # if complete, just compute first and second moments
    if (all(var_idx)) {
      if (!is.null(wt)) {
        wt_1 <- wt[mp$case.idx[[p]]]
        t1 <- t1 + colSums(wt_1 * o)
        t2 <- t2 + crossprod(sqrt(wt_1) * o)
      } else {
        # complete pattern
        t1 <- t1 + colSums(o)
        t2 <- t2 + crossprod(o)
      }
      next
    }

    # missing values for this pattern
    na_idx <- which(!var_idx)

    # partition Sigma (1=missing, 2=complete)
    sigma_11 <- sigma_1[!var_idx, !var_idx, drop = FALSE]
    sigma_12 <- sigma_1[!var_idx, var_idx, drop = FALSE]
    sigma_21 <- sigma_1[var_idx, !var_idx, drop = FALSE]

    # invert Sigma (Sigma_22, observed part only) for this pattern
    sigma_22_inv <- try(
      lav_mat_sym_inverse_update(
        s_inv = sigma_inv, rm_idx = na_idx, logdet = FALSE
      ),
      silent = TRUE
    )
    if (inherits(sigma_22_inv, "try-error")) {
      lav_msg_stop(gettext("Sigma_22.inv cannot be inverted"))
    }

    # estimate missing values in this pattern
    oc <- t(t(o) - mu[var_idx])
    y_missing <- t(sigma_12 %*% sigma_22_inv %*% t(oc) + mu[!var_idx])

    # complete data for this pattern
    y_complete <- matrix(0, mp$freq[[p]], p_1)
    y_complete[, var_idx] <- o
    y_complete[, !var_idx] <- y_missing

    if (!is.null(wt)) {
      wt_1 <- wt[mp$case.idx[[p]]]
      t1_pat <- colSums(wt_1 * y_complete)
      t2_pat <- crossprod(sqrt(wt_1) * y_complete)
    } else {
      # 1. SUM `completed' pattern
      t1_pat <- colSums(y_complete)

      # 2. CROSSPROD `completed' pattern
      t2_pat <- crossprod(y_complete)
    }

    # correction for missing cells: conditional covariances
    t2_p11 <- sigma_11 - (sigma_12 %*% sigma_22_inv %*% sigma_21)
    if (!is.null(wt)) {
      t2_pat[!var_idx, !var_idx] <-
        t2_pat[!var_idx, !var_idx] + (t2_p11 * sum(wt_1))
    } else {
      t2_pat[!var_idx, !var_idx] <-
        t2_pat[!var_idx, !var_idx] + (t2_p11 * mp$freq[[p]])
    }

    # accumulate
    t1 <- t1 + t1_pat
    t2 <- t2 + t2_pat
  }

  list(T1 = t1, T2 = t2)
}
