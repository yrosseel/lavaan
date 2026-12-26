# shared building blocks for the test-statistic machinery (lav_test*.R)
#
# YR 11 July 2026: initial version, collecting code that used to be
#                  duplicated across lav_test.R, lav_test_satorra_bentler.R,
#                  lav_test_yuan_bentler.R, lav_test_browne.R and
#                  lav_test_diff.R

# degrees of freedom of the user model, adding back the rank of the
# equality-constraint jacobian (inequality constraints, active or not,
# are ignored)
lav_test_df <- function(lavpartable = NULL, lavmodel = NULL) {
  df <- lav_pt_df(lavpartable)

  if (!lavmodel@cin.simple.only && nrow(lavmodel@con.jac) > 0L) {
    ceq_idx <- attr(lavmodel@con.jac, "ceq.idx")
    if (length(ceq_idx) > 0L) {
      neq <- qr(lavmodel@con.jac[ceq_idx, , drop = FALSE])$rank
      df <- df + neq
    }
  } else if (lavmodel@ceq.simple.only) {
    ndat <- lav_pt_ndat(lavpartable)
    npar <- max(lavpartable$free)
    df <- ndat - npar
  }

  # lasso/enet penalty terms: the parameters that are held at their target
  # are treated as fixed parameters
  df <- df + lav_penalty_nheld(lavmodel)

  df
}

# the meta-information attribute attached to the TEST list; used by
# lav_test_print() for independent printing
lav_test_info_attr <- function(lavdata = NULL, lavoptions = NULL) {
  list(
    ngroups = lavdata@ngroups, group.label = lavdata@group.label,
    information = lavoptions$information,
    h1.information = lavoptions$h1.information,
    observed.information = lavoptions$observed.information
  )
}

# the observed.information option for a single (scaled) test statistic
#
# if the user did not set observed.information for the test statistics (the
# hidden .observed.information.test.default flag, set by lav_options_set()),
# the choice between "hessian" and "h1" is a property of the test statistic:
# "hessian" for yuan.bentler.mplus, and "h1" for all the other ones; in all
# the other cases (set by the user, estimator PML, or an object that was
# created by an older version of lavaan), the options are returned as is
lav_test_obsinfo_options <- function(lavoptions = NULL, test = "standard") {
  if (!isTRUE(lavoptions$.observed.information.test.default) ||
      lavoptions$estimator == "PML" ||
      length(lavoptions$observed.information) < 2L) {
    return(lavoptions)
  }
  lavoptions$observed.information[2] <-
    if (test[1] == "yuan.bentler.mplus") "hessian" else "h1"

  lavoptions
}

# do the test-specific information options (second element) match the ones
# used for the standard errors (first element)? if not, E.inv (and Delta,
# WLS.V) must be recomputed with the test-specific options; returns the
# lavoptions with the first elements overwritten by the second, and the
# recompute flag as an attribute
lav_test_change_options <- function(lavoptions = NULL) {
  if (length(lavoptions$information) == 1L &&
    length(lavoptions$h1.information) == 1L &&
    length(lavoptions$observed.information) == 1L) {
    recompute <- FALSE
  } else if (
    (lavoptions$information[1] == lavoptions$information[2]) &&
      (lavoptions$h1.information[1] == lavoptions$h1.information[2]) &&
      (lavoptions$information[2] == "expected" ||
        (lavoptions$observed.information[1] ==
          lavoptions$observed.information[2]))) {
    recompute <- FALSE
  } else {
    recompute <- TRUE
    # change information options
    lavoptions$information[1] <- lavoptions$information[2]
    lavoptions$h1.information[1] <- lavoptions$h1.information[2]
    lavoptions$observed.information[1] <- lavoptions$observed.information[2]
  }

  attr(lavoptions, "recompute") <- recompute
  lavoptions
}

# a 'failed' scaled-test entry: the standard test augmented with NA
# scaling quantities; used when the information matrix cannot be inverted
# (na_standard = TRUE) or when df <= 0 (na_standard = FALSE, no shift)
lav_test_scaled_na <- function(standard = NULL, test1 = NULL,
                               ngroups = 1L,
                               na_standard = TRUE, shift = TRUE) {
  if (na_standard) {
    standard$stat <- as.numeric(NA)
    standard$stat.group <- rep(as.numeric(NA), ngroups)
    standard$pvalue <- as.numeric(NA)
  }
  if (shift) {
    out <- c(standard,
      scaling.factor = as.numeric(NA),
      shift.parameter = as.numeric(NA),
      label = character(0)
    )
  } else {
    out <- c(standard,
      scaling.factor = as.numeric(NA),
      label = character(0)
    )
  }
  # to prevent lavTestLRT error when a robust test is detected for some
  # but not all models
  out$test <- test1

  list(standard = standard, failed = out)
}

# label for the scaled test statistics; the Mplus-flavored labels are used
# when information.expected.mplus is TRUE
lav_test_scaled_label <- function(test = "satorra.bentler",
                                  estimator = "ML",
                                  mplus_flag = FALSE) {
  if (test == "satorra.bentler") {
    plain <- "Satorra-Bentler correction"
    mplus <- c(
      ML = "Satorra-Bentler correction (Mplus variant)",
      DWLS = "Satorra-Bentler correction (WLSM)",
      ULS = "Satorra-Bentler correction (ULSM)"
    )
  } else if (test == "mean.var.adjusted") {
    plain <- "mean and variance adjusted correction"
    mplus <- c(
      ML = "mean and variance adjusted correction (MLMV)",
      DWLS = "mean and variance adjusted correction (WLSMV)",
      ULS = "mean and variance adjusted correction (ULSMV)"
    )
  } else if (test == "scaled.shifted") {
    plain <- "simple second-order correction"
    mplus <- c(
      ML = "simple second-order correction (MLMV)",
      DWLS = "simple second-order correction (WLSMV)",
      ULS = "simple second-order correction (ULSMV)"
    )
  } else {
    return(character(0L))
  }

  if (mplus_flag && estimator %in% names(mplus)) {
    unname(mplus[estimator])
  } else {
    plain
  }
}

# stack the per-group ingredients for the 'assembled' (explicit) UGamma
# computation: fg-weighted V blocks, Gamma_g / fg blocks (the
# Cov(sqrt(ntotal) s_g) stacking convention -- see the SCALING CONVENTIONS
# note in lav_samplestats_gamma.R), and the row-stacked Delta;
# a caller-supplied gamma_full (possibly with cross-group blocks) is used
# as-is instead of the block-diagonal assembly
lav_test_ug_stack <- function(m_gamma = NULL, delta = NULL, wls_v = NULL,
                              nobs = NULL, ntotal = NULL,
                              gamma_full = NULL) {
  ngroups <- length(wls_v)
  fg <- unlist(nobs) / ntotal

  v_g <- vector("list", ngroups)
  for (g in seq_len(ngroups)) {
    if (is.matrix(wls_v[[g]])) {
      v_g[[g]] <- fg[g] * wls_v[[g]]
    } else {
      v_g[[g]] <- fg[g] * diag(wls_v[[g]], nrow = length(wls_v[[g]]))
    }
  }

  if (is.null(gamma_full)) {
    gamma_f <- lav_gamma_rescale_ntotal(m_gamma,
      nobs = nobs, ntotal = ntotal
    )
    gamma_all <- lav_mat_bdiag(gamma_f)
  } else {
    gamma_all <- gamma_full
  }

  list(
    v_all = lav_mat_bdiag(v_g),
    gamma_all = gamma_all,
    delta_all = do.call("rbind", delta)
  )
}

# does the weight matrix V have the normal-theory form?
#
#   V = bdiag(W, 0.5 D' (W %x% W) D)     (or the second block only)
#
# where W is a symmetric p x p matrix (the inverse of a covariance matrix),
# and where the rows/columns of some statistics may be zero (fixed.x: the
# means, variances and covariances of the exogenous covariates); this is
# the form of the expected information of the saturated model for ML, and
# of the weight matrix for GLS
#
# W is recovered from a few elements of V, and the form is then verified:
# V %*% x must equal the product computed from W (lav_test_ug_nt_apply())
# for two (fixed) vectors x; if not, NULL is returned
#
# returns a list (w, p, meanstructure, zero_idx), or NULL
lav_test_ug_nt_detect <- function(v = NULL, tol = 1e-10) {
  if (!is.matrix(v) || nrow(v) != ncol(v) || nrow(v) < 3L) {
    return(NULL)
  }
  m <- nrow(v)
  # m = p(p+1)/2 or m = p + p(p+1)/2
  p <- (sqrt(8 * m + 1) - 1) / 2
  meanstructure <- FALSE
  if (abs(p - round(p)) > 1e-8) {
    p <- (sqrt(8 * m + 9) - 3) / 2
    meanstructure <- TRUE
    if (abs(p - round(p)) > 1e-8) {
      return(NULL)
    }
  }
  p <- as.integer(round(p))
  if (p < 2L) {
    return(NULL)
  }
  offset <- if (meanstructure) p else 0L
  if (!all(is.finite(v))) {
    return(NULL)
  }

  # position of element (i,j) in vech
  vech_idx <- matrix(0L, p, p)
  vech_idx[lower.tri(vech_idx, diag = TRUE)] <- seq_len(p * (p + 1L) / 2L)
  vech_idx <- pmax(vech_idx, t(vech_idx))
  ii <- offset + diag(vech_idx)

  # the variables with a nonzero (i,i),(i,i) element: 0.5 * W_ii^2
  d <- diag(v)[ii]
  if (any(d < 0)) {
    return(NULL)
  }
  y_idx <- which(d > 0)
  x_idx <- which(d == 0)
  if (length(y_idx) == 0L) {
    return(NULL)
  }
  w <- matrix(0, p, p)
  # element (i,i),(i,j) = W_ii * W_ij
  for (i in y_idx) {
    w_ii <- sqrt(2 * d[i])
    w_i <- v[ii[i], offset + vech_idx[i, ]] / w_ii
    w_i[i] <- w_ii
    w[i, ] <- w_i
    w[, i] <- w_i
  }
  # zero rows/columns (fixed.x): element (y,x),(y,x') =
  # W_yy * W_xx' + W_yx * W_yx'
  if (length(x_idx) > 0L) {
    y0 <- y_idx[1L]
    yx <- offset + vech_idx[y0, x_idx]
    w[x_idx, x_idx] <- (v[yx, yx, drop = FALSE] -
      tcrossprod(w[y0, x_idx])) / w[y0, y0]
  }
  if (!all(is.finite(w))) {
    return(NULL)
  }

  nt <- list(
    w = w, p = p, meanstructure = meanstructure,
    zero_idx = which(diag(v) == 0)
  )

  # verify
  probe <- cbind(cos(seq_len(m)), sin(1.7 * seq_len(m) + 0.3))
  target <- v %*% probe
  diff <- max(abs(target - lav_test_ug_nt_apply(nt = nt, x = probe)))
  if (!is.finite(diff) || diff > tol * max(abs(target))) {
    return(NULL)
  }

  nt
}

# V %*% x, where V has the normal-theory form (see lav_test_ug_nt_detect()):
# no pstar x pstar product; per column of x, W X_k W is needed, where X_k is
# the (symmetric) p x p matrix of the covariance part of the column
lav_test_ug_nt_apply <- function(nt = NULL, x = NULL, chunk = 512L) {
  p <- nt$p
  w <- nt$w
  x <- as.matrix(x)
  if (length(nt$zero_idx) > 0L) {
    x[nt$zero_idx, ] <- 0
  }
  out <- matrix(0, nrow(x), ncol(x))
  offset <- 0L
  if (nt$meanstructure) {
    offset <- p
    out[seq_len(p), ] <- w %*% x[seq_len(p), , drop = FALSE]
  }

  # vech <-> vec
  vech_idx <- matrix(0L, p, p)
  lower <- which(lower.tri(vech_idx, diag = TRUE))
  vech_idx[lower] <- seq_along(lower)
  vech_idx <- pmax(vech_idx, t(vech_idx))
  # 0.5 * D': off-diagonal elements appear twice in vec
  half <- rep(1, length(lower))
  half[diag(vech_idx)] <- 0.5

  ncol_x <- ncol(x)
  for (start in seq.int(1L, ncol_x, by = chunk)) {
    cols <- start:min(ncol_x, start + chunk - 1L)
    k <- length(cols)
    # D x: p^2 x k, as k matrices (p x p) next to each other
    dx <- x[offset + as.vector(vech_idx), cols, drop = FALSE]
    # W X_k W for all k
    y <- w %*% matrix(dx, p)
    yt <- aperm(array(y, c(p, p, k)), c(2L, 1L, 3L))
    z <- matrix(w %*% matrix(yt, p), p * p, k)
    out[offset + seq_along(lower), cols] <- half * z[lower, , drop = FALSE]
  }
  if (length(nt$zero_idx) > 0L) {
    out[nt$zero_idx, ] <- 0
  }

  out
}

# streamed computation of tr(U Gamma) and tr((U Gamma)^2), with
#
#   U = V - V Delta E.inv Delta' V
#
# assembled over groups in the Cov(sqrt(ntotal) s_g) stacking convention
# (fg-weighted V blocks, Gamma_g / fg blocks), WITHOUT ever forming a
# pstar x pstar product. With WD_g = V_g Delta_g, GWD_g = Gamma_g WD_g and
# B_g = WD_g' GWD_g (= Delta' V Gamma V Delta, npar x npar):
#
#   tr(U Gamma)     = sum_g [ tr(V_g Gamma_g) - fg_g tr(E.inv B_g) ]
#   tr((U Gamma)^2) = t1 - 2 t2 + t3, with
#      t1 = sum_g tr((V_g Gamma_g)^2)
#      t2 = tr(E.inv sum_g fg_g GWD_g' V_g GWD_g)
#      t3 = tr((E.inv C)^2),  C = sum_g fg_g B_g
#
# (the cross-group blocks of U Gamma enter tr((U Gamma)^2) only through
# E.inv, which is what the C accumulation captures)
#
# the V blocks may be given as vectors (diagonal weight matrices, e.g.
# DWLS/ULS) or full matrices; this matters in the categorical setting and
# whenever the number of variables grows, where pstar is large
#
# tr((V_g Gamma_g)^2) needs the product V_g Gamma_g (pstar x pstar); if V_g
# has the normal-theory form (ML, GLS), this product is computed from the
# p x p matrix W (see lav_test_ug_nt_detect() and lav_test_ug_nt_apply())
#
# old_approach = TRUE reproduces the < 0.6-13 behavior where also
# tr((U Gamma)^2) was accumulated per group:
#   tr((U_g Gamma_g)^2) = t1_g - 2 fg_g tr(E.inv T2_g)
#                              + fg_g^2 tr((E.inv B_g)^2)
lav_test_ug_trace_stream <- function(m_gamma = NULL, delta = NULL,
                                     wls_v = NULL, e_inv = NULL,
                                     fg = NULL,
                                     satterthwaite = FALSE,
                                     old_approach = FALSE) {
  ngroups <- length(m_gamma)
  npar <- NCOL(delta[[1]])

  trace_group <- numeric(ngroups)
  trace2_group <- numeric(ngroups) # old_approach only
  t1 <- 0
  m_t2 <- m_c <- matrix(0, npar, npar)

  for (g in seq_len(ngroups)) {
    v <- wls_v[[g]]
    gamma_g <- m_gamma[[g]]
    delta_g <- delta[[g]]

    # normal-theory form? then V %*% x is computed from W (p x p)
    nt <- NULL
    if (is.matrix(v)) {
      nt <- lav_test_ug_nt_detect(v)
    }
    if (!is.null(nt)) {
      wd <- lav_test_ug_nt_apply(nt = nt, x = delta_g)
      trv <- sum(v * gamma_g)
    } else if (is.matrix(v)) {
      wd <- v %*% delta_g
      trv <- sum(v * gamma_g) # both symmetric
    } else {
      wd <- v * delta_g
      trv <- sum(v * diag(gamma_g))
    }
    gwd <- gamma_g %*% wd
    b_g <- crossprod(wd, gwd)
    trace_group[g] <- trv - fg[g] * sum(e_inv * b_g)

    if (satterthwaite) {
      if (!is.null(nt)) {
        vg <- lav_test_ug_nt_apply(nt = nt, x = gamma_g)
        t1_g <- sum(vg * t(vg))
        t2_g <- crossprod(gwd, lav_test_ug_nt_apply(nt = nt, x = gwd))
      } else if (is.matrix(v)) {
        vg <- v %*% gamma_g
        t1_g <- sum(vg * t(vg))
        t2_g <- crossprod(gwd, v %*% gwd)
      } else {
        t1_g <- drop(crossprod(v, (gamma_g * gamma_g) %*% v))
        t2_g <- crossprod(gwd, v * gwd)
      }
      if (old_approach) {
        eb <- e_inv %*% b_g
        trace2_group[g] <- t1_g - 2 * fg[g] * sum(e_inv * t2_g) +
          fg[g] * fg[g] * sum(eb * t(eb))
      } else {
        t1 <- t1 + t1_g
        m_t2 <- m_t2 + fg[g] * t2_g
        m_c <- m_c + fg[g] * b_g
      }
    }
  } # g

  trace_ugamma <- sum(trace_group)
  trace_ugamma2 <- as.numeric(NA)
  if (satterthwaite) {
    if (old_approach) {
      trace_ugamma2 <- sum(trace2_group)
    } else {
      m_ec <- e_inv %*% m_c
      trace_ugamma2 <- t1 - 2 * sum(e_inv * m_t2) + sum(m_ec * t(m_ec))
    }
  }

  list(
    trace.UGamma = trace_ugamma,
    trace.UGamma2 = trace_ugamma2,
    trace.UGamma.group = trace_group
  )
}

# is this test statistic available? the @test slot may contain a
# placeholder entry with a NA statistic: e.g. the 'standard' test when
# estimator = "IV", where no standard chi-square is defined
lav_test_is_available <- function(test_element = NULL) {
  !is.null(test_element$stat) &&
    length(test_element$stat) > 0L &&
    !is.na(test_element$stat[1])
}

# which test statistic(s) to return when lavTest() is called without a
# 'test' argument? normally the 'standard' one, but if that one is not
# available (see above), fall back to the test statistic(s) that are
# (e.g. Browne's residual based test when estimator = "IV")
lav_test_default_names <- function(test_1 = NULL) {
  test_names <- names(test_1)

  # no names at all (e.g. test = "none") -> nothing to fall back to
  if (is.null(test_names)) {
    return("standard")
  }

  standard_idx <- which(test_names == "standard")
  if (length(standard_idx) > 0L &&
      lav_test_is_available(test_1[[standard_idx[1]]])) {
    return("standard")
  }

  ok_idx <- which(vapply(test_1, lav_test_is_available, logical(1L)))
  if (length(ok_idx) == 0L) {
    return("standard")
  }

  test_names[ok_idx]
}

# which (non-scaled) test statistic shall we scale? (the scaled.test
# option; e.g. scaled.test = "browne.residual.nt.model" gives the
# RLS-based scaled tests)
lav_test_scaled_base <- function(test_1 = NULL, lavoptions = NULL,
                                 test = NULL) {
  unscaled_test <- test_1[[1]]
  if (lavoptions$scaled.test != "standard") {
    idx <- which(names(test_1) == lavoptions$scaled.test)
    if (length(idx) > 0L) {
      unscaled_test <- test_1[[idx[1]]]
    } else {
      lav_msg_warn(gettextf(
        "scaled_test [%1$s] not found among available (non scaled) tests:
        %2$s. Using standard test instead.",
        lavoptions$scaled.test, lav_msg_view(test)))
    }
  }
  unscaled_test
}
