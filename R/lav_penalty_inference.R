# penalized ML estimation: cross-validation, and inference after selection
#
# 1. cross-validation (lav_penalty_cv(), used by lavPenaltyPath() if select =
#    "cv"): the cases are divided in folds; the model is fitted (for the
#    whole sequence of lambda values) to the data without a fold, and the
#    (unpenalized) loglikelihood of the cases in the fold is computed, using
#    the model-implied mean vector and covariance matrix
#
# 2. data splitting (lavPenaltySplit()): the value of lambda, and the set of
#    penalized quantities that are held, are selected using a part of the
#    data; the selected model is fitted to the other part: the standard
#    errors and the test statistics of this fit are valid, as the selection
#    did not use these cases
#
# 3. selective inference (lavPenaltyInference()): p-values and confidence
#    intervals that take into account that the set of held quantities was
#    selected using the same data (the polyhedral method)
#
# The setting for 3: at a solution x with held quantities Z, released
# quantities M (with signs s), the first-order conditions are
#     g(x) + grad P(x) + A_M' (thr_M * s_M) + A_Z' mu = 0,  |mu_j| <= thr_j
# where g is the gradient of the (unpenalized) objective function fx, P is
# the smooth part of the penalty (ridge terms, the ridge part of enet), the
# penalized quantities are u = A x + a0, and thr is the threshold (lambda
# times the weight). With H the hessian of fx at x (the observed unit
# information), the one-step estimate
#     y = x - H^{-1} g(x)
# is (asymptotically) normal, with the covariance matrix of the estimator
# of the model without the lasso terms. If fx is replaced by the quadratic
# function (x - y)' H (x - y) / 2, the solution does not change, and the
# solution of this quadratic problem is a piecewise linear function of y.
# For a target nu'y (the one-step estimate of a parameter of the selected
# model), y is moved along the line y(t) = z + c t, where z is the part of y
# that is independent of nu'y: the set of values t for which the selection
# is the same as the one that was observed is a union of intervals, and
# conditional on the selection, nu'y is a truncated normal variable.
#
# The selection that is conditioned on:
#  - "selection": the set of held quantities of the model with the smallest
#    value of the information criterion, over the sequence of lambda values
#    (the procedure of lavPenaltyPath()); every value of lambda has its own
#    quadratic problem (at its own solution), and the criterion is a
#    quadratic function of t on every linear piece
#  - "lambda": the set of held quantities for the selected value of lambda
#    (lambda is treated as fixed)
#  - "signs": the same, and the signs of the released quantities
#
# All this is done in the space of the optimizer (p, with x = K p + k0 if
# there are linear equality constraints).
#
# YR/Claude Dec 2026: first version

# ---------------------------------------------------------------------------
# subsets of the data
# ---------------------------------------------------------------------------

# cross-validation and data splitting need the raw data, and are only
# available for the standard setting
lav_penalty_raw_check <- function(object, cv = FALSE) {
  lavdata <- object@Data
  if (lavdata@data.type != "full") {
    lav_msg_stop(gettext(
      "cross-validation and data splitting need the raw data (the model was
       fitted using summary statistics)."))
  }
  has_weights <- any(!vapply(lavdata@weights, is.null, logical(1L)))
  if (lavdata@nlevels > 1L || length(lavdata@cluster) > 0L || has_weights ||
      object@Model@categorical) {
    lav_msg_stop(gettext(
      "cross-validation and data splitting are not (yet) available for
       clustered or multilevel data, sampling weights or categorical
       data."))
  }
  if (cv && object@Model@conditional.x) {
    lav_msg_stop(gettext(
      "cross-validation is not (yet) available if conditional.x = TRUE."))
  }
  invisible(NULL)
}

# evaluate fun() after set.seed(seed); the state of the random number
# generator is restored afterwards (seed = NULL: just evaluate fun())
lav_penalty_with_seed <- function(seed = NULL, fun = NULL) {
  if (is.null(seed)) {
    return(fun())
  }
  old_seed <- if (exists(".Random.seed", envir = globalenv(),
                         inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
  on.exit(if (is.null(old_seed)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", old_seed, envir = globalenv())
  })
  set.seed(seed)
  fun()
}

# the data and the sample statistics for a subset of the cases; idx: a list
# with (per group) the rows of the data matrix of this group
lav_penalty_subdata <- function(object, idx = NULL) {
  lavdata <- object@Data
  new_x <- lapply(seq_len(lavdata@ngroups), function(g) {
    lavdata@X[[g]][idx[[g]], , drop = FALSE]
  })
  newdata <- lav_data_update(
    lavdata = lavdata, new_x = new_x, boot_idx = idx,
    lavoptions = object@Options
  )
  for (g in seq_len(lavdata@ngroups)) {
    newdata@case.idx[[g]] <- lavdata@case.idx[[g]][idx[[g]]]
  }
  lavsamplestats <- lav_samp_from_data(
    lavdata = newdata, lavoptions = object@Options
  )
  list(lavdata = newdata, lavsamplestats = lavsamplestats)
}

# fit the model of object to a subset of the data
#  - penalty: the (checked) list of penalty terms (NULL: as in object)
#  - start:   the est column of the parameter table (NULL: as in object)
#  - refit:   list(par, con): the penalized quantities that are held (see
#             lav_penalty_refit()); NULL: a regular (penalized) fit, where
#             all the penalized quantities are held first
#  - options: options that replace the ones of object
lav_penalty_subfit <- function(object, sub = NULL, penalty = NULL,
                               start = NULL, refit = NULL,
                               options = list()) {
  lavoptions <- object@Options
  if (!is.null(penalty)) {
    lavoptions$estimator.args[["penalty"]] <- penalty
  }
  if (is.null(refit)) {
    # (the weights of the adaptive lasso are computed again)
    lavoptions$.pen_alasso <- NULL
    lavoptions$.pen_refit <- NULL
    lavoptions$.pen_warm <- FALSE
  } else {
    lavoptions$.pen_refit <- refit
    lavoptions$.pen_warm <- TRUE
  }
  lavoptions$start <- "default"
  for (name in names(options)) {
    lavoptions[[name]] <- options[[name]]
  }
  lavpartable <- object@ParTable
  if (!is.null(start)) {
    lavpartable$est <- start
  }
  lavpartable$start <- lavpartable$est
  lavpartable$se <- NULL
  lavaan(
    slot_options = lavoptions, slot_par_table = lavpartable,
    slot_sample_stats = sub$lavsamplestats, slot_data = sub$lavdata
  )
}

# the loglikelihood of the rows of y (multivariate normal; missing values
# are allowed: the observed part of every row is used); NA if sigma is not
# positive definite
lav_penalty_loglik_data <- function(y = NULL, mu = NULL, sigma = NULL) {
  y <- unname(as.matrix(y))
  obs <- !is.na(y)
  key <- apply(obs, 1L, function(row) paste(which(row), collapse = "."))
  out <- 0
  for (k in unique(key)) {
    rows <- which(key == k)
    o <- which(obs[rows[1L], ])
    if (length(o) == 0L) {
      next
    }
    ch <- try(chol(sigma[o, o, drop = FALSE]), silent = TRUE)
    if (inherits(ch, "try-error")) {
      return(NA_real_)
    }
    d <- t(y[rows, o, drop = FALSE]) - mu[o]
    q <- backsolve(ch, d, transpose = TRUE)
    out <- out - 0.5 * (length(rows) * (length(o) * log(2 * pi) +
      2 * sum(log(diag(ch)))) + sum(q * q))
  }
  out
}

# ---------------------------------------------------------------------------
# cross-validation
# ---------------------------------------------------------------------------

# K-fold cross-validation for a sequence of lambda values
#  - penalty, vary: the penalty terms of the options, and the terms that
#    follow the path
#  - start: a list with (per lambda) the est column of the parameter table
#    of the fit to all the data (NULL: not converged)
# returns cv (per lambda: -2 times the loglikelihood of the cases that were
# left out, divided by the number of cases) and se (the standard error of
# the mean of the values per fold)
lav_penalty_cv <- function(object, lambda = NULL, penalty = NULL,
                           vary = integer(0L), nfolds = 5L, seed = NULL,
                           start = NULL, verbose = FALSE) {
  lavdata <- object@Data
  ngroups <- lavdata@ngroups
  nlam <- length(lambda)
  nrows <- vapply(lavdata@X, nrow, integer(1L))
  folds <- lav_shrink_folds(nobs = nrows, nfolds = nfolds, seed = seed)
  first <- which(!vapply(start, is.null, logical(1L)))[1L]
  penalty_1 <- penalty
  for (k in vary) {
    penalty_1[[k]]$lambda <- lambda[1L]
  }
  options <- list(se = "none", baseline = FALSE, test = "standard",
                  check.post = FALSE, fit.by.level = FALSE)
  ll <- matrix(NA_real_, nfolds, nlam)
  n_test <- numeric(nfolds)
  for (f in seq_len(nfolds)) {
    idx_train <- lapply(folds, function(x) which(x != f))
    idx_test <- lapply(folds, function(x) which(x == f))
    n_test[f] <- sum(lengths(idx_test))
    path <- suppressWarnings(try({
      sub <- lav_penalty_subdata(object, idx = idx_train)
      fit <- lav_penalty_subfit(object, sub = sub, penalty = penalty_1,
                                start = start[[first]], options = options)
      lavPenaltyPath(fit, lambda = lambda, term = vary, select = "none")
    }, silent = TRUE))
    if (inherits(path, "try-error")) {
      next
    }
    for (i in which(path$fit$converged)) {
      lavmodel <- fit@Model
      lavmodel@GLIST <- lav_model_x2glist(lavmodel, x = path$coef[i, ])
      implied <- lav_model_implied(lavmodel)
      val <- 0
      for (g in seq_len(ngroups)) {
        mu <- implied$mean[[g]]
        if (!lavmodel@meanstructure || is.null(mu)) {
          # (no mean structure: the means of the training data)
          mu <- sub$lavsamplestats@mean[[g]]
          if (!is.null(sub$lavsamplestats@missing.h1[[g]]$mu)) {
            mu <- sub$lavsamplestats@missing.h1[[g]]$mu
          }
        }
        val <- val + lav_penalty_loglik_data(
          lavdata@X[[g]][idx_test[[g]], , drop = FALSE],
          mu = as.numeric(mu), sigma = implied$cov[[g]])
      }
      ll[f, i] <- val
    }
    if (verbose) {
      cat(sprintf("cross-validation: fold %d of %d done\n", f, nfolds))
    }
  }
  dev <- -2 * ll / n_test
  list(
    cv = -2 * colSums(ll) / sum(n_test),
    se = apply(dev, 2L, stats::sd) / sqrt(nfolds),
    folds = folds
  )
}

# ---------------------------------------------------------------------------
# data splitting
# ---------------------------------------------------------------------------

lavPenaltySplit <- function(object, # nolint
                            prop = 0.5,
                            seed = NULL,
                            ...) {
  object <- lav_object_check_version(object)
  if (!inherits(object, "lavaan")) {
    lav_msg_stop(gettext("object must be a fitted lavaan object."))
  }
  lav_penalty_raw_check(object)
  lavpenalty <- NULL
  if (!is.null(object@Options$estimator.args[["penalty"]])) {
    lavpenalty <- lav_penalty_setup(
      lavmodel = object@Model, lavpartable = object@ParTable,
      lavsamplestats = object@SampleStats, lavoptions = object@Options
    )
  }
  if (is.null(lavpenalty) || is.null(lav_penalty_kink_info(lavpenalty))) {
    lav_msg_stop(gettext(
      "data splitting needs a model with lasso-type penalty terms (terms
       for which the penalized quantities can be held)."))
  }
  if (!is.numeric(prop) || length(prop) != 1L || is.na(prop) ||
      prop <= 0 || prop >= 1) {
    lav_msg_stop(gettext(
      "prop (the proportion of the cases that is used for the selection)
       must be a single number between 0 and 1."))
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
                         is.na(seed))) {
    lav_msg_stop(gettext("seed must be a single number."))
  }
  lavdata <- object@Data
  nrows <- vapply(lavdata@X, nrow, integer(1L))
  n_sel <- round(prop * nrows)
  if (any(n_sel < 2L) || any(nrows - n_sel < 2L)) {
    lav_msg_stop(gettext(
      "data splitting: there are not enough cases (per group) in one of
       the two parts."))
  }
  idx_sel <- lav_penalty_with_seed(seed, function() {
    lapply(seq_along(nrows), function(g) {
      sort(sample.int(nrows[g], n_sel[g]))
    })
  })
  idx_inf <- lapply(seq_along(nrows), function(g) {
    setdiff(seq_len(nrows[g]), idx_sel[[g]])
  })

  # 1. selection
  options <- list(se = "none", baseline = FALSE, test = "standard",
                  check.post = FALSE, fit.by.level = FALSE)
  sub_sel <- lav_penalty_subdata(object, idx = idx_sel)
  fit_sel <- lav_penalty_subfit(object, sub = sub_sel, options = options)
  path <- lavPenaltyPath(fit_sel, ...)
  if (is.null(path$selected)) {
    lav_msg_stop(gettext(
      "data splitting: no value of lambda was selected (select = \"none\",
       or the model did not converge)."))
  }

  # 2. fit the selected model to the other part of the data
  sub_inf <- lav_penalty_subdata(object, idx = idx_inf)
  fit <- lav_penalty_subfit(
    object, sub = sub_inf,
    penalty = path$selected@Options$estimator.args[["penalty"]],
    start = path$selected@ParTable$est,
    refit = list(par = path$selected@optim$pen_held,
                 con = path$selected@optim$pen_held_con)
  )
  if (!fit@optim$converged) {
    lav_msg_warn(gettext(
      "data splitting: the fit of the selected model (to the second part of
       the data) did not converge."))
  }
  rows <- function(idx) {
    lapply(seq_along(idx), function(g) lavdata@case.idx[[g]][idx[[g]]])
  }
  out <- list(
    select = path, fit = fit, prop = prop, seed = seed,
    rows = list(select = rows(idx_sel), inference = rows(idx_inf))
  )
  class(out) <- c("lavaan.penalty.split", "list")
  out
}

lav_penalty_split_print <- function(x, ...) {
  cat("\nPenalized ML estimation: data splitting\n\n")
  kink <- x$select$selected@optim$pen_kink
  c1 <- c("Number of cases used for the selection",
          "Number of cases used for the inference",
          "Selected value of lambda",
          "Number of penalized quantities",
          "Number of penalized quantities held")
  c2 <- c(sum(lengths(x$rows$select)), sum(lengths(x$rows$inference)),
          format(signif(x$select$select$lambda, 4L)),
          nrow(kink), sum(kink$held))
  m <- cbind(format(c1, width = 40L), format(c2, width = 11L,
                                             justify = "right"))
  colnames(m) <- rep("", 2L)
  rownames(m) <- rep(" ", nrow(m))
  write.table(m, row.names = TRUE, col.names = FALSE, quote = FALSE)
  cat("\nThe element 'fit' is the selected model (the held quantities are",
      "fixed, the\nothers are not penalized), fitted to the second part of",
      "the data. The\nselection did not use these cases: the standard",
      "errors and the test\nstatistic(s) of this fit are valid given the",
      "selected model.\n\n")
  invisible(x)
}

# ---------------------------------------------------------------------------
# selective inference (the polyhedral method)
# ---------------------------------------------------------------------------

# the model without the lasso-type terms, evaluated at the estimates of
# object (no optimization): this provides the covariance matrix of the
# estimator of this model (with the type of standard errors of object)
lav_penalty_si_probe <- function(object) {
  lavoptions <- object@Options
  lavoptions$.pen_refit <- list(par = integer(0L), con = integer(0L))
  lavoptions$optim.method <- "none"
  lavoptions$start <- "default"
  lavoptions$baseline <- FALSE
  lavoptions$test <- "standard"
  lavoptions$check.post <- FALSE
  lavoptions$fit.by.level <- FALSE
  if (lavoptions$se %in% c("none", "bootstrap", "external")) {
    lavoptions$se <- "standard"
  }
  lavpartable <- object@ParTable
  lavpartable$start <- lavpartable$est
  lavpartable$se <- NULL
  lavaan(
    slot_options = lavoptions, slot_par_table = lavpartable,
    slot_sample_stats = object@SampleStats, slot_data = object@Data,
    slot_cache = object@Cache, sloth1 = object@h1
  )
}

# the smooth part of the penalty: the lasso terms are removed, and the
# enet terms are replaced by their ridge part
lav_penalty_si_smooth <- function(lavpenalty = NULL) {
  keep <- logical(length(lavpenalty$terms))
  for (k in seq_along(lavpenalty$terms)) {
    term <- lavpenalty$terms[[k]]
    if (!isTRUE(term$kink > 0)) {
      keep[k] <- TRUE
    } else if (term$type == "enet" && term$alpha < 1) {
      term$type <- "ridge"
      term$mult <- term$mult * (1 - term$alpha)
      term$kink <- 0
      lavpenalty$terms[[k]] <- term
      keep[k] <- TRUE
    }
  }
  lavpenalty$terms <- lavpenalty$terms[keep]
  lavpenalty$sgn <- lavpenalty$sgn_con <- NULL
  lavpenalty
}

# the quadratic problem at a solution x (the vector of free parameters):
#   h, y:   the hessian of fx and the one-step estimate (in the space of p)
#   q, b:   h + the hessian of the smooth part of the penalty; the linear
#           term of the smooth part
#   a, a0:  the penalized quantities are u = a p + a0
#   thr, id, held, sgn: per penalized quantity
# env: a list with the model, the data, k, k0, kinv, ...
# h_fallback: used if the hessian at x is not positive definite
lav_penalty_si_expand <- function(env, x = NULL, lavpenalty = NULL,
                                  h_fallback = NULL) {
  lavmodel <- env$lavmodel
  grad <- function(x_1) {
    lav_model_grad(
      lavmodel = lavmodel, glist = lav_model_x2glist(lavmodel, x = x_1),
      lavsamplestats = env$lavsamplestats, lavdata = env$lavdata,
      lavcache = env$lavcache, type = "free", group_weight = TRUE,
      ceq_simple = lavmodel@ceq.simple.only
    )
  }
  k <- env$k
  p <- as.numeric(env$kinv %*% (x - env$k0))
  g <- as.numeric(crossprod(k, grad(x)))
  # the hessian (central differences of the gradient, along the columns
  # of k)
  np <- ncol(k)
  h <- matrix(0, np, np)
  for (j in seq_len(np)) {
    step <- 1e-05 * max(1, abs(p[j]))
    x_up <- x + step * k[, j]
    x_lo <- x - step * k[, j]
    h[, j] <- as.numeric(crossprod(k, grad(x_up) - grad(x_lo))) / (2 * step)
  }
  h <- (h + t(h)) / 2
  fallback <- FALSE
  if (inherits(try(chol(h), silent = TRUE), "try-error")) {
    if (is.null(h_fallback)) {
      return(NULL)
    }
    h <- h_fallback
    fallback <- TRUE
  }
  y <- p - solve(h, g)
  # the smooth part of the penalty
  d <- matrix(0, np, np)
  b <- numeric(np)
  smooth <- lav_penalty_si_smooth(lavpenalty)
  if (length(smooth$terms) > 0L) {
    d <- crossprod(k, lav_penalty_hessian(smooth, x = x) %*% k)
    b <- as.numeric(crossprod(k, lav_penalty_gradient(smooth, x = x))) -
      as.numeric(d %*% p)
  }
  # the penalized quantities
  kink <- lav_penalty_kink_info(lavpenalty)
  if (is.null(kink)) {
    a <- matrix(0, 0L, np)
    a0 <- thr <- u <- numeric(0L)
    id <- integer(0L)
  } else {
    a <- kink$jac %*% k
    a0 <- as.numeric(kink$jac %*% env$k0) + kink$const
    thr <- kink$thr
    id <- ifelse(is.na(kink$par), -kink$con, kink$par)
    u <- as.numeric(kink$jac %*% x) + kink$const
  }
  held <- abs(u) <= 1e-09
  list(h = h, y = y, q = h + d, b = b, a = a, a0 = a0, thr = thr, id = id,
       held = held, sgn = ifelse(held, 0, sign(u)), p = p, g = g,
       fallback = fallback)
}

# the solution of the quadratic problem of cand along the line y(t) = zc +
# cc * t, for a set of held quantities and the signs of the others:
# p(t) = alpha + beta * t, and the multipliers of the held quantities are
# mu(t) = gam + del * t
lav_penalty_si_solve <- function(cand, held = NULL, sgn = NULL, zc = NULL,
                                 cc = NULL) {
  np <- length(cand$y)
  a_z <- cand$a[held, , drop = FALSE]
  nz <- nrow(a_z)
  m <- rbind(cbind(cand$q, t(a_z)), cbind(a_z, matrix(0, nz, nz)))
  v <- as.numeric(crossprod(cand$a[!held, , drop = FALSE],
                            (cand$thr * sgn)[!held]))
  rhs <- cbind(
    c(as.numeric(cand$h %*% zc) - cand$b - v, -cand$a0[held]),
    c(as.numeric(cand$h %*% cc), numeric(nz))
  )
  sol <- solve(m, rhs)
  list(alpha = sol[seq_len(np), 1L], beta = sol[seq_len(np), 2L],
       gam = sol[np + seq_len(nz), 1L], del = sol[np + seq_len(nz), 2L])
}

# follow the solution of the quadratic problem of cand along the line, in
# both directions (from t_obs, where the set of held quantities and the
# signs are the observed ones), from knot to knot: a released quantity that
# becomes zero is held; a held quantity is released when its multiplier
# reaches the threshold
#
# returns the pieces: lo, hi, key (the held quantities), skey (the signs),
# and (if ic_mult is not NULL) the coefficients of the criterion on every
# piece: N (p - y)' h (p - y) - ic_mult * (number held) = q0 + q1 t + q2 t^2
lav_penalty_si_walk <- function(cand, zc = NULL, cc = NULL, t_obs = 0,
                                range = 1, ntotal = 1, ic_mult = NULL,
                                all_held = FALSE, max_knots = 2000L) {
  lo <- hi <- numeric(0L)
  key <- skey <- character(0L)
  qmat <- matrix(0, 0L, 3L)
  complete <- TRUE
  add_piece <- function(t_1, t_2, held, sgn, sol) {
    lo <<- c(lo, min(t_1, t_2))
    hi <<- c(hi, max(t_1, t_2))
    key <<- c(key, paste(sort(cand$id[held]), collapse = " "))
    skey <<- c(skey, paste(sgn, collapse = " "))
    q <- numeric(3L)
    if (!is.null(ic_mult)) {
      u <- sol$alpha - zc
      v <- sol$beta - cc
      hu <- as.numeric(cand$h %*% u)
      hv <- as.numeric(cand$h %*% v)
      q <- ntotal * c(sum(u * hu), 2 * sum(u * hv), sum(v * hv))
      q[1L] <- q[1L] - ic_mult * sum(held)
    }
    qmat <<- rbind(qmat, q)
  }
  if (all_held) {
    held <- rep(TRUE, length(cand$id))
    sgn <- numeric(length(held))
    sol <- lav_penalty_si_solve(cand, held = held, sgn = sgn, zc = zc,
                                cc = cc)
    add_piece(-Inf, Inf, held, sgn, sol)
    return(list(lo = lo, hi = hi, key = key, skey = skey, q = qmat,
                complete = TRUE))
  }
  tol_t <- 1e-10 * (range + abs(t_obs))
  for (dir in c(1, -1)) {
    held <- cand$held
    sgn <- cand$sgn
    t_cur <- t_obs
    end <- t_obs + dir * range
    n_same <- 0L
    done <- FALSE
    for (step in seq_len(max_knots)) {
      sol <- try(lav_penalty_si_solve(cand, held = held, sgn = sgn, zc = zc,
                                      cc = cc), silent = TRUE)
      if (inherits(sol, "try-error")) {
        break
      }
      rel <- which(!held)
      hz <- which(held)
      u_0 <- as.numeric(cand$a %*% sol$alpha) + cand$a0
      u_1 <- as.numeric(cand$a %*% sol$beta)
      # the constraints: e + f * t >= 0
      e <- c(sgn[rel] * u_0[rel], cand$thr[hz] - sol$gam,
             cand$thr[hz] + sol$gam)
      f <- c(sgn[rel] * u_1[rel], -sol$del, sol$del)
      row <- c(rel, hz, hz)
      kind <- c(numeric(length(rel)), rep(1, length(hz)),
                rep(-1, length(hz)))
      if (length(e) == 0L) {
        add_piece(t_cur, end, held, sgn, sol)
        done <- TRUE
        break
      }
      tol_s <- 1e-06 * c(pmax(abs(u_0[rel]), 1e-03),
                         cand$thr[hz], cand$thr[hz])
      slack <- e + f * t_cur
      ahead <- ifelse(dir * f < 0, pmax(dir * (-e / f - t_cur), 0), Inf)
      # (a constraint that does not hold at t_cur)
      ahead[slack < -tol_s] <- 0
      r <- which.min(ahead)
      t_next <- t_cur + dir * ahead[r]
      if (!is.finite(ahead[r]) || dir * (t_next - end) >= -tol_t) {
        add_piece(t_cur, end, held, sgn, sol)
        done <- TRUE
        break
      }
      if (abs(t_next - t_cur) > tol_t) {
        add_piece(t_cur, t_next, held, sgn, sol)
        n_same <- 0L
      } else {
        n_same <- n_same + 1L
        if (n_same > 50L) {
          break
        }
      }
      t_cur <- t_next
      if (kind[r] == 0) {
        held[row[r]] <- TRUE
        sgn[row[r]] <- 0
      } else {
        held[row[r]] <- FALSE
        sgn[row[r]] <- kind[r]
      }
    }
    complete <- complete && done
  }
  list(lo = lo, hi = hi, key = key, skey = skey, q = qmat,
       complete = complete)
}

# the real roots of q0 + q1 t + q2 t^2
lav_penalty_si_roots <- function(q0, q1, q2) {
  out <- numeric(0L)
  lin <- abs(q2) <= 1e-12 * (abs(q1) + abs(q0) + 1e-300)
  if (any(lin & q1 != 0)) {
    out <- c(out, (-q0 / q1)[lin & q1 != 0])
  }
  quad <- !lin
  disc <- q1[quad]^2 - 4 * q2[quad] * q0[quad]
  ok <- disc >= 0
  if (any(ok)) {
    root <- sqrt(disc[ok])
    b_1 <- q1[quad][ok]
    # (the numerically stable form)
    qq <- -0.5 * (b_1 + ifelse(b_1 >= 0, root, -root))
    r_1 <- qq / q2[quad][ok]
    r_2 <- ifelse(qq != 0, q0[quad][ok] / qq, r_1)
    out <- c(out, r_1, r_2)
  }
  out[is.finite(out)]
}

# merge intervals (the rows of a two-column matrix) that overlap or touch
lav_penalty_si_merge <- function(tset, t_obs = 0, range = Inf) {
  if (nrow(tset) == 0L) {
    return(tset)
  }
  # an interval that reaches the border of the range that was explored is
  # assumed to continue
  tset[tset[, 1L] <= t_obs - range * (1 - 1e-12), 1L] <- -Inf
  tset[tset[, 2L] >= t_obs + range * (1 - 1e-12), 2L] <- Inf
  tset <- tset[order(tset[, 1L]), , drop = FALSE]
  out <- tset[1L, , drop = FALSE]
  for (i in seq_len(nrow(tset))[-1L]) {
    last <- nrow(out)
    if (tset[i, 1L] <= out[last, 2L] + 1e-12 * (1 + abs(out[last, 2L]))) {
      out[last, 2L] <- max(out[last, 2L], tset[i, 2L])
    } else {
      out <- rbind(out, tset[i, ])
    }
  }
  unname(out)
}

# the truncation set: the values of t for which the selection is the
# observed one (a two-column matrix of intervals)
#  - st: list(cands, sel (the position of the selected candidate),
#    condition, ntotal, ic_mult)
#  - cc: the direction; t_obs, sd: the observed value and its standard
#    deviation
lav_penalty_si_truncation <- function(st, cc = NULL, t_obs = 0, sd = 1,
                                      range_sd = 30) {
  range <- range_sd * sd
  sel <- st$cands[[st$sel]]
  key_0 <- paste(sort(sel$id[sel$held]), collapse = " ")
  skey_0 <- paste(sel$sgn, collapse = " ")
  walk <- function(cand, ic_mult = NULL) {
    lav_penalty_si_walk(cand, zc = cand$y - cc * t_obs, cc = cc,
                        t_obs = t_obs, range = range, ntotal = st$ntotal,
                        ic_mult = ic_mult, all_held = isTRUE(cand$all_held))
  }
  if (st$condition != "selection") {
    w <- walk(sel)
    keep <- w$key == key_0
    if (st$condition == "signs") {
      # the pieces around t_obs with the observed signs
      keep <- keep & w$skey == skey_0 &
        w$lo <= t_obs + 1e-12 * (1 + abs(t_obs)) &
        w$hi >= t_obs - 1e-12 * (1 + abs(t_obs))
    }
    if (!any(keep)) {
      return(list(tset = matrix(c(t_obs, t_obs), 1L, 2L),
                  complete = w$complete))
    }
    return(list(tset = lav_penalty_si_merge(
      cbind(w$lo[keep], w$hi[keep]), t_obs = t_obs, range = range),
      complete = w$complete))
  }
  # "selection": the criterion of every candidate, as a function of t
  walks <- lapply(st$cands, function(cand) {
    w <- walk(cand, ic_mult = st$ic_mult)
    # the value at t_obs is the observed value of the criterion
    key_c <- paste(sort(cand$id[cand$held]), collapse = " ")
    has <- w$lo <= t_obs & t_obs <= w$hi
    at <- which(has & w$key == key_c)[1L]
    if (is.na(at)) {
      at <- which(has)[1L]
    }
    if (is.na(at)) {
      return(NULL)
    }
    w$q[, 1L] <- w$q[, 1L] + cand$ic_obs -
      sum(w$q[at, ] * c(1, t_obs, t_obs^2))
    w$in_m <- w$key == key_0
    w
  })
  complete <- all(vapply(walks, function(w) {
    !is.null(w) && w$complete
  }, logical(1L)))
  walks <- walks[!vapply(walks, is.null, logical(1L))]
  lo_lim <- t_obs - range
  hi_lim <- t_obs + range
  br <- unlist(lapply(walks, function(w) c(w$lo, w$hi)))
  br <- sort(unique(c(lo_lim, hi_lim, br[br > lo_lim & br < hi_lim])))
  a <- br[-length(br)]
  b <- br[-1L]
  mid <- (a + b) / 2
  n_el <- length(mid)
  n_c <- length(walks)
  q0 <- q1 <- q2 <- matrix(Inf, n_el, n_c)
  in_m <- matrix(FALSE, n_el, n_c)
  for (j in seq_len(n_c)) {
    w <- walks[[j]]
    for (r in seq_along(w$lo)) {
      el <- which(mid > w$lo[r] & mid < w$hi[r])
      q0[el, j] <- w$q[r, 1L]
      q1[el, j] <- w$q[r, 2L]
      q2[el, j] <- w$q[r, 3L]
      in_m[el, j] <- w$in_m[r]
    }
  }
  tset <- matrix(0, 0L, 2L)
  for (i in seq_len(n_el)) {
    ok <- is.finite(q0[i, ])
    grp_a <- which(ok & in_m[i, ])
    grp_b <- which(ok & !in_m[i, ])
    if (length(grp_a) == 0L) {
      next
    }
    if (length(grp_b) == 0L) {
      tset <- rbind(tset, c(a[i], b[i]))
      next
    }
    i_a <- rep(grp_a, each = length(grp_b))
    i_b <- rep(grp_b, times = length(grp_a))
    roots <- lav_penalty_si_roots(q0[i, i_a] - q0[i, i_b],
                                  q1[i, i_a] - q1[i, i_b],
                                  q2[i, i_a] - q2[i, i_b])
    pts <- c(a[i], sort(roots[roots > a[i] & roots < b[i]]), b[i])
    tm <- (pts[-1L] + pts[-length(pts)]) / 2
    val <- outer(tm * tm, q2[i, ok]) + outer(tm, q1[i, ok]) +
      rep(q0[i, ok], each = length(tm))
    is_a <- in_m[i, ok]
    win <- apply(val[, is_a, drop = FALSE], 1L, min) <
      apply(val[, !is_a, drop = FALSE], 1L, min)
    if (any(win)) {
      tset <- rbind(tset, cbind(pts[which(win)], pts[which(win) + 1L]))
    }
  }
  if (nrow(tset) == 0L) {
    return(list(tset = matrix(c(t_obs, t_obs), 1L, 2L),
                complete = complete))
  }
  list(tset = lav_penalty_si_merge(tset, t_obs = t_obs, range = range),
       complete = complete)
}

# log(pnorm(b) - pnorm(a)), for a < b (standardized), without underflow
lav_penalty_tn_logdiff <- function(a, b) {
  if (!(b > a)) {
    return(-Inf)
  }
  if (a > 0) {
    l_a <- stats::pnorm(a, lower.tail = FALSE, log.p = TRUE)
    l_b <- stats::pnorm(b, lower.tail = FALSE, log.p = TRUE)
    l_a + log1p(-exp(l_b - l_a))
  } else if (b < 0) {
    l_a <- stats::pnorm(a, log.p = TRUE)
    l_b <- stats::pnorm(b, log.p = TRUE)
    l_b + log1p(-exp(l_a - l_b))
  } else {
    log(stats::pnorm(b) - stats::pnorm(a))
  }
}

# a normal variable (mean mu, standard deviation sd) that is truncated to
# the intervals in tset: P(X <= t) and P(X >= t)
lav_penalty_tn_tails <- function(t, mu = 0, sd = 1, tset = NULL) {
  a <- (tset[, 1L] - mu) / sd
  b <- (tset[, 2L] - mu) / sd
  x <- (t - mu) / sd
  lse <- function(v) {
    v <- v[v > -Inf]
    if (length(v) == 0L) {
      return(-Inf)
    }
    max(v) + log(sum(exp(v - max(v))))
  }
  n <- length(a)
  all <- lse(vapply(seq_len(n), function(i) {
    lav_penalty_tn_logdiff(a[i], b[i])
  }, numeric(1L)))
  low <- lse(vapply(seq_len(n), function(i) {
    lav_penalty_tn_logdiff(a[i], min(b[i], x))
  }, numeric(1L)))
  upp <- lse(vapply(seq_len(n), function(i) {
    lav_penalty_tn_logdiff(max(a[i], x), b[i])
  }, numeric(1L)))
  c(lower = exp(low - all), upper = exp(upp - all))
}

# the p-value (two-sided, for the hypothesis mu = null) and the confidence
# interval for the mean of a truncated normal variable with observed value t
lav_penalty_tn_inference <- function(t, sd = 1, tset = NULL, level = 0.95,
                                     null = 0) {
  alpha <- 1 - level
  tails <- lav_penalty_tn_tails(t, mu = null, sd = sd, tset = tset)
  pvalue <- min(1, 2 * min(tails))
  if (!is.finite(pvalue)) {
    return(c(pvalue = NA_real_, lower = NA_real_, upper = NA_real_))
  }
  # P(X >= t) is increasing in mu, and P(X <= t) is decreasing: the
  # interval contains the values of mu for which both are >= alpha / 2
  f_lo <- function(mu) {
    lav_penalty_tn_tails(t, mu = mu, sd = sd, tset = tset)[["upper"]] -
      alpha / 2
  }
  f_hi <- function(mu) {
    alpha / 2 -
      lav_penalty_tn_tails(t, mu = mu, sd = sd, tset = tset)[["lower"]]
  }
  # the root of an increasing function (searching outwards from t)
  root <- function(fun) {
    f_0 <- fun(t)
    if (!is.finite(f_0)) {
      return(NA_real_)
    }
    if (f_0 == 0) {
      return(t)
    }
    dir <- if (f_0 > 0) -1 else 1
    inner <- t
    width <- 4 * sd
    for (i in 1:40) {
      outer <- t + dir * width
      f_1 <- fun(outer)
      if (is.finite(f_1) && sign(f_1) != sign(f_0)) {
        return(stats::uniroot(fun, sort(c(inner, outer)),
                              tol = 1e-10 * (sd + abs(t)))$root)
      }
      if (is.finite(f_1)) {
        inner <- outer
      }
      width <- width * 2
    }
    dir * Inf
  }
  c(pvalue = pvalue, lower = root(f_lo), upper = root(f_hi))
}

# everything that is needed for the inference: the selected fit, the
# covariance matrix of the one-step estimate (sigma, in the space of p),
# the quadratic problem(s) (st), and the targets: the parameters are
# nu_x y + const_x, and the penalized quantities are nu_u y + const_u
lav_penalty_si_setup <- function(object, condition = NULL) {
  # 1. the selected fit
  path <- NULL
  if (inherits(object, "lavaan.penalty.path")) {
    path <- object
    if (is.null(path$selected) || is.null(path$select)) {
      lav_msg_stop(gettext(
        "the path does not contain a selected model (select = \"none\", or
         the object was created by an older version of lavaan)."))
    }
    fit <- path$selected
    for (name in names(path$options)) {
      fit@Options[[name]] <- path$options[[name]]
    }
    criterion <- path$select$criterion
  } else {
    fit <- lav_object_check_version(object)
    if (!inherits(fit, "lavaan")) {
      lav_msg_stop(gettext(
        "object must be the result of lavPenaltyPath(), or a fitted lavaan
         object."))
    }
    criterion <- "none"
  }
  if (is.null(condition)) {
    condition <- if (criterion %in% c("aic", "bic")) "selection" else "lambda"
  }
  condition <- tolower(condition[1L])
  if (!condition %in% c("selection", "lambda", "signs")) {
    lav_msg_stop(gettext(
      "condition must be \"selection\", \"lambda\" or \"signs\"."))
  }
  if (condition == "selection" && !criterion %in% c("aic", "bic")) {
    lav_msg_stop(gettext(
      "condition = \"selection\" needs the result of lavPenaltyPath() with
       select = \"bic\" or \"aic\"; use condition = \"lambda\" (the value
       of lambda is then treated as fixed)."))
  }
  if (!fit@optim$converged) {
    lav_msg_stop(gettext("the (selected) model did not converge."))
  }

  # 2. the penalty terms
  lavpenalty <- NULL
  if (!is.null(fit@Options$estimator.args[["penalty"]])) {
    lavpenalty <- lav_penalty_setup(
      lavmodel = fit@Model, lavpartable = fit@ParTable,
      lavsamplestats = fit@SampleStats, lavoptions = fit@Options
    )
  }
  if (is.null(lavpenalty) || is.null(lav_penalty_kink_info(lavpenalty))) {
    lav_msg_stop(gettext(
      "the model does not contain lasso (or enet) penalty terms."))
  }
  bad <- vapply(lavpenalty$terms, function(term) {
    isTRUE(term$kink > 0) && !term$type %in% c("lasso", "alasso", "enet")
  }, logical(1L))
  if (any(bad)) {
    lav_msg_stop(gettextf(
      "inference after selection (the polyhedral method) is only available
       for penalty terms of type \"lasso\", \"alasso\" and \"enet\" (the
       model contains a term of type %s); see lavPenaltySplit() for data
       splitting.", dQuote(lavpenalty$terms[[which(bad)[1L]]]$type)))
  }
  # (a standardized metric: the thresholds depend on the estimates, and the
  # solution is not a piecewise linear function of the data)
  if (!is.null(lavpenalty$std_model)) {
    lav_msg_stop(gettext(
      "inference after selection (the polyhedral method) is not available
       for penalty terms in a standardized metric (the std element); see
       lavPenaltySplit() for data splitting."))
  }
  if (!is.null(fit@Options$.pen_refit)) {
    lav_msg_stop(gettext(
      "object is a refit; use the penalized fit (or the result of
       lavPenaltyPath())."))
  }

  # 3. the covariance matrix of the one-step estimate
  probe <- try(suppressWarnings(lav_penalty_si_probe(fit)), silent = TRUE)
  sigma_x <- if (inherits(probe, "try-error")) NULL else probe@vcov$vcov
  if (is.null(sigma_x) || !all(is.finite(sigma_x))) {
    lav_msg_stop(gettext(
      "could not compute the covariance matrix of the estimates of the
       model without the lasso terms (evaluated at the penalized
       estimates); the method needs a model that is identified without
       these terms. See lavPenaltySplit() for data splitting."))
  }
  lavmodel <- fit@Model
  x_hat <- lav_model_get_parameters(lavmodel)
  npar <- length(x_hat)
  if (lavmodel@ceq.simple.only && nrow(sigma_x) != npar) {
    # (one row per parameter of the model without the simple equality
    # constraints: keep the first one of every set)
    unco_id <- fit@ParTable$free[fit@ParTable$free > 0L]
    first <- match(seq_len(npar), unco_id)
    sigma_x <- sigma_x[first, first, drop = FALSE]
  }
  if (nrow(sigma_x) != npar) {
    lav_msg_stop(gettext(
      "inference after selection is not available for this model (the
       dimension of the covariance matrix does not match the number of
       free parameters)."))
  }
  if (lavmodel@eq.constraints) {
    k <- unclass(as.matrix(lavmodel@eq.constraints.K))
    k0 <- as.numeric(lavmodel@eq.constraints.k0)
  } else {
    k <- diag(npar)
    k0 <- numeric(npar)
  }
  kinv <- solve(crossprod(k), t(k))
  sigma <- kinv %*% sigma_x %*% t(kinv)
  sigma <- (sigma + t(sigma)) / 2
  env <- list(lavmodel = lavmodel, lavsamplestats = fit@SampleStats,
              lavdata = fit@Data, lavcache = fit@Cache, k = k, k0 = k0,
              kinv = kinv)

  # 4. the quadratic problem at the selected solution
  sel <- lav_penalty_si_expand(env, x = x_hat, lavpenalty = lavpenalty)
  if (is.null(sel)) {
    lav_msg_stop(gettext(
      "the observed information matrix (of the model without the lasso
       terms) is not positive definite at the penalized estimates; the
       method needs a model that is identified without these terms. See
       lavPenaltySplit() for data splitting."))
  }
  ntotal <- fit@SampleStats@ntotal
  st <- list(cands = list(sel), sel = 1L, condition = condition,
             ntotal = ntotal, ic_mult = NULL)
  n_fallback <- 0L
  if (condition == "selection") {
    # one candidate per value of lambda, each with the quadratic problem
    # at its own solution
    st$ic_mult <- if (criterion == "bic") log(ntotal) else 2
    ok <- which(path$fit$converged & is.finite(path$fit[[criterion]]))
    cands <- vector("list", length(ok))
    for (j in seq_along(ok)) {
      i <- ok[j]
      if (i == path$select$index) {
        cand <- sel
        st$sel <- j
      } else {
        lavoptions <- fit@Options
        for (term in path$term) {
          lavoptions$estimator.args[["penalty"]][[term]]$lambda <-
            path$lambda[i]
        }
        lavpenalty_i <- lav_penalty_setup(
          lavmodel = lavmodel, lavpartable = fit@ParTable,
          lavsamplestats = fit@SampleStats, lavoptions = lavoptions
        )
        cand <- lav_penalty_si_expand(env, x = path$coef[i, ],
                                      lavpenalty = lavpenalty_i,
                                      h_fallback = sel$h)
        n_fallback <- n_fallback + cand$fallback
      }
      cand$lambda <- path$lambda[i]
      cand$ic_obs <- path$fit[[criterion]][i]
      # (the first value of a default sequence: all the quantities are
      # held, whatever the data)
      cand$all_held <- i == 1L && isTRUE(path$lambda_default) &&
        length(cand$held) > 0L && all(cand$held)
      cands[[j]] <- cand
    }
    st$cands <- cands
  }
  sel <- st$cands[[st$sel]]

  # 5. the targets: the parameters of the selected model (the held
  #    quantities are zero, no penalty), as a linear function of y (the
  #    one-step estimate of this model)
  np <- ncol(k)
  a_z <- sel$a[sel$held, , drop = FALSE]
  nz <- nrow(a_z)
  m <- rbind(cbind(sel$h, t(a_z)), cbind(a_z, matrix(0, nz, nz)))
  sol <- solve(m, cbind(rbind(sel$h, matrix(0, nz, np)),
                        c(numeric(np), -sel$a0[sel$held])))
  r_mat <- sol[seq_len(np), seq_len(np), drop = FALSE]
  r_0 <- sol[seq_len(np), np + 1L]
  nu_x <- k %*% r_mat
  const_x <- as.numeric(k %*% r_0) + k0
  nu_u <- sel$a %*% r_mat
  const_u <- as.numeric(sel$a %*% r_0) + sel$a0

  list(fit = fit, path = path, criterion = criterion, condition = condition,
       st = st, sel = sel, sigma = sigma, x_hat = x_hat, npar = npar,
       nu_x = nu_x, const_x = const_x, nu_u = nu_u, const_u = const_u,
       n_fallback = n_fallback, ntotal = ntotal, se = probe@Options$se)
}

lavPenaltyInference <- function(object, # nolint
                                level = 0.95,
                                condition = NULL,
                                ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)

  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    lav_msg_stop(gettext("level must be a single number between 0 and 1."))
  }
  si <- lav_penalty_si_setup(object, condition = condition)
  fit <- si$fit
  path <- si$path
  st <- si$st
  sel <- si$sel
  sigma <- si$sigma
  x_hat <- si$x_hat
  npar <- si$npar
  nu_x <- si$nu_x
  const_x <- si$const_x
  nu_u <- si$nu_u
  const_u <- si$const_u
  condition <- si$condition
  criterion <- si$criterion
  ntotal <- si$ntotal
  n_fallback <- si$n_fallback

  zq <- stats::qnorm(1 - (1 - level) / 2)
  memo <- new.env(hash = TRUE)
  complete <- TRUE
  one <- function(nu, const) {
    sd <- sqrt(max(0, sum(nu * as.numeric(sigma %*% nu))))
    est <- sum(nu * sel$y) + const
    if (!(sd > 1e-08 * (1 + abs(est)))) {
      return(c(est = est, se = 0, pvalue = NA_real_, ci_lower = NA_real_,
               ci_upper = NA_real_, sel_pvalue = NA_real_,
               sel_ci_lower = NA_real_, sel_ci_upper = NA_real_))
    }
    t_obs <- est - const
    cc <- as.numeric(sigma %*% nu) / sd^2
    # (the truncation set depends on nu only: parameters that are equal
    # share it)
    key <- paste(signif(nu, 10L), collapse = ",")
    trunc <- memo[[key]]
    if (is.null(trunc)) {
      trunc <- lav_penalty_si_truncation(st, cc = cc, t_obs = t_obs,
                                         sd = sd)
      assign(key, trunc, envir = memo)
    }
    if (!trunc$complete) {
      complete <<- FALSE
    }
    tn <- lav_penalty_tn_inference(t_obs, sd = sd, tset = trunc$tset,
                                   level = level, null = -const)
    c(est = est, se = sd, pvalue = 2 * stats::pnorm(-abs(est / sd)),
      ci_lower = est - zq * sd, ci_upper = est + zq * sd,
      sel_pvalue = tn[["pvalue"]], sel_ci_lower = tn[["lower"]] + const,
      sel_ci_upper = tn[["upper"]] + const)
  }

  # 6. the parameters
  lavpartable <- fit@ParTable
  rows <- match(seq_len(npar), lavpartable$free)
  res <- t(vapply(seq_len(npar), function(i) {
    one(nu_x[i, ], const_x[i])
  }, numeric(8L)))
  parameters <- data.frame(
    lhs = lavpartable$lhs[rows], op = lavpartable$op[rows],
    rhs = lavpartable$rhs[rows], stringsAsFactors = FALSE
  )
  if (fit@Data@ngroups > 1L) {
    parameters$group <- lavpartable$group[rows]
  }
  parameters$label <- lavpartable$label[rows]
  parameters$est_pen <- x_hat
  parameters <- cbind(parameters, res)
  rownames(parameters) <- NULL

  # 7. the penalized quantities
  nq <- length(sel$id)
  res_u <- matrix(NA_real_, nq, 8L, dimnames = list(NULL, colnames(res)))
  for (j in seq_len(nq)) {
    if (sel$held[j]) {
      res_u[j, c("est", "se")] <- 0
    } else {
      res_u[j, ] <- one(nu_u[j, ], const_u[j])
    }
  }
  row_names <- lav_pt_labels(lavpartable, type = "user")
  con_rows <- which(lavpartable$op == "=p=")
  q_name <- ifelse(
    sel$id > 0L, row_names[match(abs(sel$id), lavpartable$free)],
    paste(lavpartable$lhs[con_rows[abs(sel$id)]], "=p=",
          lavpartable$rhs[con_rows[abs(sel$id)]]))
  penalized <- data.frame(
    name = q_name, status = ifelse(sel$held, "held", "released"),
    est_pen = ifelse(sel$held, 0, as.numeric(sel$a %*% sel$p) + sel$a0),
    res_u, stringsAsFactors = FALSE
  )

  if (!complete) {
    lav_msg_warn(gettext(
      "the solution could not be followed over the whole range for (some
       of) the parameters; the p-values and the confidence intervals that
       condition on the selection may be inaccurate."))
  }
  if (n_fallback > 0L) {
    lav_msg_warn(gettextf(
      "the observed information matrix is not positive definite for %s of
       the solutions on the path; the information matrix of the selected
       solution was used for these solutions.", n_fallback))
  }
  out <- list(
    parameters = parameters, penalized = penalized, level = level,
    condition = condition, criterion = criterion,
    lambda = if (is.null(path)) NA_real_ else path$select$lambda,
    ntotal = ntotal, se = si$se
  )
  class(out) <- c("lavaan.penalty.inference", "list")
  out
}

lav_penalty_inference_print <- function(x, ..., nd = 3L) {
  cat("\nPenalized ML estimation: inference after selection\n\n")
  what <- switch(x$condition,
    selection = paste0("the set of held quantities that was selected (",
                       toupper(x$criterion), ") over the lambda\nvalues"),
    lambda = "the set of held quantities (lambda is treated as fixed)",
    signs = paste0("the set of held quantities and the signs of the ",
                   "others (lambda is treated\nas fixed)"))
  cat("The estimates (est) are one-step estimates of the selected model ",
      "(the held\nquantities are zero, the others are not penalized), ",
      "starting from the\npenalized estimates (est_pen). The column ",
      "pvalue does not take the selection\ninto account. The columns ",
      "sel_pvalue and sel_ci (level ", x$level, ") condition on\n", what,
      ".\n\n", sep = "")
  fmt <- function(v) {
    ifelse(is.na(v), "", formatC(v + 0, digits = nd, format = "f"))
  }
  ci <- function(lo, up) {
    ifelse(is.na(lo), "", paste0("[", fmt(lo), ", ", fmt(up), "]"))
  }
  show <- function(tab, first) {
    free <- tab$se > 0
    out <- cbind(first, data.frame(
      est_pen = fmt(tab$est_pen), est = fmt(tab$est),
      se = ifelse(free, fmt(tab$se), ""), pvalue = fmt(tab$pvalue),
      sel_pvalue = fmt(tab$sel_pvalue),
      sel_ci = ci(tab$sel_ci_lower, tab$sel_ci_upper),
      stringsAsFactors = FALSE))
    print(out, row.names = FALSE, right = FALSE)
  }
  cat("Penalized quantities:\n")
  show(x$penalized, x$penalized[, c("name", "status")])
  cat("\nParameters:\n")
  pr <- x$parameters
  name <- paste0(pr$lhs, pr$op, pr$rhs)
  if (!is.null(pr$group)) {
    name <- paste0(name, " [", pr$group, "]")
  }
  show(pr, data.frame(name = name, label = pr$label,
                      stringsAsFactors = FALSE))
  cat("\n")
  invisible(x)
}
