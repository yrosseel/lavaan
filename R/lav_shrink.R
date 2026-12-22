# shrinkage of the sample covariance matrix towards a (model-based) target
# during estimation (new in 0.7-4)
#
# The sample covariance matrix S (per group) is replaced by
#
#     S_a = (1 - k) S + k T,     k = nu / (N + nu)
#
# where T is the target matrix, and nu is the intensity: the number of
# 'pseudo observations' that the target is worth. As
#
#     F_ML(S_a, Sigma) = (1 - k) [F_ML(S, Sigma) + (nu/N) F_ML(T, Sigma)] + c
#
# this is penalized ML with a penalty on the model-implied covariance matrix.
# S_a is only used to find the estimates; everything else (implied moments,
# loglikelihood, test statistic, standard errors) is based on S, evaluated
# at these estimates.
#
# The shrinkage is requested in the estimator list:
#
#     estimator = list("ML", shrinkage = list(target = "block", nu = "cv"))
#
# target:
#   - "block": the correlations of the indicators of the same latent
#     variable are replaced by their mean; the correlations between the
#     indicators of two latent variables are replaced by their mean (a
#     single value per pair of latent variables); the indicators are
#     assumed to be positively related (reverse-keyed items should be
#     recoded)
#   - "factor": one factor per set of indicators, with free (standardized)
#     loadings and free factor correlations, fitted by (bounded) least
#     squares to the sample correlations
#   - c("block", "factor"): both (only for nu = "analytic")
#   - a matrix (or a list of matrices, one per group): a user-specified
#     target (a covariance matrix; it is rescaled to the sample variances)
#   the targets are defined in the correlation metric, and the sample
#   variances are never changed; the correlations that involve a variable
#   that is not an indicator of a latent variable are not changed either
#
# nu:
#   - a (non-negative) number
#   - "cv": K-fold cross-validation: for a grid of values, the model is
#     fitted to the shrunken matrix of the training cases, and the
#     model-implied matrix is evaluated (normal loglikelihood) for the cases
#     that were left out; needs the raw data
#   - "analytic": the value that minimizes the expected squared error of the
#     shrunken correlations (normal theory); if two targets are given, the
#     weights of both targets are determined jointly; needs the sample
#     covariance matrix only
#   - "auto" (default): "cv" if the raw data are available (target =
#     "block"), "analytic" (target = c("block", "factor")) otherwise
#
# YR/Claude Dec 2026: first version

# the (canonical) names of the elements of the shrinkage list
lav_shrink_names <- function() {
  c("target", "nu", "cv_folds", "cv_grid", "cv_seed", "max_weight",
    "log_penalty")
}

# check and normalize the shrinkage element of the estimator list
lav_shrink_check <- function(shrinkage = NULL) {
  if (is.null(shrinkage) || isFALSE(shrinkage)) {
    return(NULL)
  }
  if (isTRUE(shrinkage)) {
    shrinkage <- list()
  } else if (is.character(shrinkage)) {
    shrinkage <- list(target = shrinkage)
  } else if (is.numeric(shrinkage) && length(shrinkage) == 1L) {
    shrinkage <- list(nu = shrinkage)
  }
  if (!is.list(shrinkage)) {
    lav_msg_stop(gettext(
      "the shrinkage element of the estimator argument must be a list, eg
       shrinkage = list(target = \"block\", nu = \"cv\")."))
  }
  shrinkage <- lav_args_canonical(shrinkage, lav_shrink_names())
  bad_idx <- which(!names(shrinkage) %in% lav_shrink_names())
  if (length(bad_idx) > 0L ||
      (length(shrinkage) > 0L && is.null(names(shrinkage)))) {
    lav_msg_stop(gettextf(
      "the shrinkage list contains unknown element(s): %1$s; the available
       elements are: %2$s.",
      lav_msg_view(names(shrinkage)[bad_idx], log_sep = "none"),
      lav_msg_view(lav_shrink_names(), log_sep = "none")))
  }

  # nu
  nu <- shrinkage$nu
  if (is.null(nu)) {
    nu <- "auto"
  }
  if (is.character(nu) && length(nu) == 1L) {
    nu <- tolower(nu)
    if (!nu %in% c("auto", "cv", "analytic")) {
      lav_msg_stop(gettext(
        "shrinkage: nu must be a non-negative number, or one of \"auto\",
         \"cv\" or \"analytic\"."))
    }
  } else if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu) ||
             nu < 0) {
    lav_msg_stop(gettext(
      "shrinkage: nu must be a non-negative number, or one of \"auto\",
       \"cv\" or \"analytic\"."))
  }

  # target
  target <- shrinkage$target
  if (is.null(target)) {
    target <- "auto"
  }
  if (is.character(target)) {
    target <- unique(tolower(target))
    if (!all(target %in% c("auto", "block", "factor")) ||
        (length(target) > 1L && "auto" %in% target)) {
      lav_msg_stop(gettext(
        "shrinkage: target must be \"block\", \"factor\", c(\"block\",
         \"factor\"), or a matrix (a list of matrices if there are multiple
         groups)."))
    }
  } else {
    if (is.matrix(target)) {
      target <- list(target)
    }
    if (!is.list(target) || !all(vapply(target, function(x) {
      is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) &&
        !is.null(colnames(x))
    }, logical(1L)))) {
      lav_msg_stop(gettext(
        "shrinkage: a user-specified target must be a (square, numeric)
         matrix with column names (or a list of such matrices, one per
         group)."))
    }
  }
  if (length(target) > 1L && is.character(target)) {
    if (is.numeric(nu) || nu == "cv") {
      lav_msg_stop(gettext(
        "shrinkage: two targets can only be combined if nu = \"analytic\"."))
    }
    nu <- "analytic"
  }

  # cross-validation
  cv_folds <- shrinkage$cv_folds
  if (is.null(cv_folds)) {
    cv_folds <- 5L
  }
  if (!is.numeric(cv_folds) || length(cv_folds) != 1L || is.na(cv_folds) ||
      cv_folds < 2) {
    lav_msg_stop(gettext(
      "shrinkage: cv_folds must be a single number (2 or larger)."))
  }
  cv_grid <- shrinkage$cv_grid
  if (is.null(cv_grid)) {
    cv_grid <- c(0, 2, 5, 10, 20, 40, 80, 160, 320, 640)
  }
  if (!is.numeric(cv_grid) || length(cv_grid) < 2L ||
      !all(is.finite(cv_grid)) || any(cv_grid < 0)) {
    lav_msg_stop(gettext(
      "shrinkage: cv_grid must be a vector of (two or more) non-negative
       numbers."))
  }
  cv_seed <- shrinkage$cv_seed
  if (!is.null(cv_seed) && (!is.numeric(cv_seed) || length(cv_seed) != 1L ||
                            is.na(cv_seed))) {
    lav_msg_stop(gettext("shrinkage: cv_seed must be a single number."))
  }
  max_weight <- shrinkage$max_weight
  if (is.null(max_weight)) {
    max_weight <- 0.95
  }
  if (!is.numeric(max_weight) || length(max_weight) != 1L ||
      is.na(max_weight) || max_weight <= 0 || max_weight >= 1) {
    lav_msg_stop(gettext(
      "shrinkage: max_weight must be a number between 0 and 1."))
  }

  log_penalty <- shrinkage$log_penalty
  if (is.null(log_penalty)) {
    log_penalty <- TRUE
  }
  if (!is.logical(log_penalty) || length(log_penalty) != 1L ||
      is.na(log_penalty)) {
    lav_msg_stop(gettext("shrinkage: log_penalty must be TRUE or FALSE."))
  }

  list(target = target, nu = nu, cv_folds = as.integer(cv_folds),
       cv_grid = sort(unique(cv_grid)), cv_seed = cv_seed,
       max_weight = max_weight, log_penalty = log_penalty)
}

# the default test statistic(s) and information matrix if shrinkage is used
#
# the shrunken estimates do not minimize the discrepancy function for the
# (original) sample statistics; as a result:
# - the standard (likelihood ratio) test statistic is too large (also if the
#   data are normal), and so are the scaled versions (Satorra-Bentler,
#   Yuan-Bentler, ...); Browne's residual-based test statistics do not
#   require a minimizer, and they are not affected: we use the normal-theory
#   (model-based) version, or the ADF (model-based) version if a robust test
#   is added if a robust test was implied by the estimator (MLR, MLM,
#   MLMV, ...); the fit measures (standard.test) are always based on the
#   normal-theory version: the ADF version is bounded by N, and (far) too
#   small for the baseline model in small samples (useless CFI/TLI values)
# - the observed information (the hessian) is not evaluated at a stationary
#   point (and may be far from the expected information): we use the
#   expected information
#
# nothing is changed if the user has specified the test= (or information=)
# argument
lav_shrink_inference_options <- function(opt = NULL, user = list()) {
  if (is.null(opt$estimator.args$shrinkage)) {
    return(opt)
  }
  if (!isTRUE(user$information)) {
    opt$information <- c("expected", "expected")
  }
  if (!isTRUE(user$test) && opt$test[1] != "none") {
    robust_tests <- c("satorra.bentler", "yuan.bentler", "yuan.bentler.mplus",
                      "mean.var.adjusted", "scaled.shifted",
                      "mean.var.adjusted.corrected",
                      "scaled.shifted.corrected")
    if (any(opt$test %in% robust_tests)) {
      opt$test <- c("standard", "browne.residual.adf.model",
                    "browne.residual.nt.model")
    } else {
      opt$test <- c("standard", "browne.residual.nt.model")
    }
    if (identical(opt$standard.test, "standard")) {
      opt$standard.test <- "browne.residual.nt.model"
    }
  }
  opt
}

# shrinkage is (by default) combined with a log penalty on the variances:
# without it, the shrunken estimates are (much) less accurate in small
# samples, and many of the fits that are needed for the cross-validation do
# not converge; the term is added to the penalty terms of the estimator
# list, unless log_penalty = FALSE, or the user has specified a log penalty
# term (which is then used as is)
lav_shrink_penalty <- function(shrinkage = NULL, penalty = NULL,
                               pen_fun = NULL) {
  if (is.null(shrinkage) || !isTRUE(shrinkage$log_penalty)) {
    return(penalty)
  }
  penalty <- lav_penalty_check(penalty, pen_fun = pen_fun)
  types <- vapply(penalty, function(term) term$type, character(1L))
  if (any(!is.na(types) & types == "log")) {
    return(penalty)
  }
  c(penalty, lav_penalty_check(list(type = "log", par = "variances")))
}

# the options: is shrinkage available for this setting?
lav_shrink_check_options <- function(opt = NULL) {
  if (is.null(opt$estimator.args$shrinkage)) {
    return(opt)
  }
  if (lav_options_estimatorgroup(tolower(opt$estimator)) != "ML" ||
      isTRUE(opt$.categorical) || isTRUE(opt$.multilevel) ||
      isTRUE(opt$conditional.x) || isTRUE(opt$correlation) ||
      !is.null(opt$estimator.args$rbm_method) ||
      !opt$missing %in% c("listwise", "default")) {
    lav_msg_stop(gettext(
      "shrinkage is (for now) only available for estimator ML (or MLR,
       MLM, ...), in combination with complete, continuous data,
       single-level models, and conditional_x = FALSE."))
  }
  if (opt$optim.method %in% c("gn", "em", "noniter")) {
    lav_msg_stop(gettextf(
      "shrinkage is not available if optim_method = %s; use
       optim_method = \"nlminb\" instead.", dQuote(opt$optim.method)))
  }
  opt
}

# the sets of indicators: for every observed variable, the number of the
# (first-order) latent variable it is an indicator of (0: none); a variable
# with more than one latent variable is assigned to the first one
lav_shrink_blocks <- function(lavpartable = NULL, ov_names = character(0L),
                              group = 1L) {
  block <- integer(length(ov_names))
  rows <- which(lavpartable$op == "=~" & lavpartable$rhs %in% ov_names)
  if (!is.null(lavpartable$group)) {
    rows <- rows[lavpartable$group[rows] == group]
  }
  lv_names <- unique(lavpartable$lhs[rows])
  for (f in seq_along(lv_names)) {
    ind <- lavpartable$rhs[rows[lavpartable$lhs[rows] == lv_names[f]]]
    idx <- match(ind, ov_names)
    idx <- idx[block[idx] == 0L]
    block[idx] <- f
  }
  # renumber (a latent variable may have lost all its indicators)
  used <- sort(unique(block[block > 0L]))
  block[block > 0L] <- match(block[block > 0L], used)
  block
}

# the pairs (i < j) of the variables that belong to a block, and the name
# of the pair of blocks they belong to
lav_shrink_pairs <- function(block = integer(0L)) {
  p <- length(block)
  idx <- which(lower.tri(diag(p)), arr.ind = TRUE)
  i <- idx[, 2L]
  j <- idx[, 1L]
  keep <- block[i] > 0L & block[j] > 0L
  i <- i[keep]
  j <- j[keep]
  b1 <- pmin(block[i], block[j])
  b2 <- pmax(block[i], block[j])
  list(i = i, j = j, b1 = b1, b2 = b2, grp = paste(b1, b2))
}

# target "block" (correlation metric), and the jacobian of the target
# (the selected pairs) with respect to its parameters (the means)
lav_shrink_target_block <- function(r_mat = NULL, block = integer(0L),
                                    pr = NULL) {
  t_cor <- r_mat
  grp <- factor(pr$grp)
  jac <- matrix(0, length(grp), nlevels(grp))
  if (length(grp) > 0L) {
    r_vec <- r_mat[cbind(pr$i, pr$j)]
    val <- tapply(r_vec, grp, mean)
    within <- tapply(pr$b1 == pr$b2, grp, all)
    val[within] <- pmin(pmax(val[within], 0), 0.95)
    val <- pmin(pmax(val, -0.95), 0.95)
    t_vec <- as.numeric(val[as.integer(grp)])
    t_cor[cbind(pr$i, pr$j)] <- t_vec
    t_cor[cbind(pr$j, pr$i)] <- t_vec
    jac[cbind(seq_along(grp), as.integer(grp))] <- 1
  }
  list(t_cor = t_cor, jac = jac)
}

# target "factor" (correlation metric): t_ij = l_i * l_j * phi[b(i), b(j)];
# alternating least squares; the loadings and the factor correlations are
# kept within (-bound, +bound)
lav_shrink_target_factor <- function(r_mat = NULL, block = integer(0L),
                                     pr = NULL, max_iter = 500L,
                                     tol = 1e-09, bound = 0.95) {
  t_cor <- r_mat
  if (length(pr$i) == 0L) {
    return(list(t_cor = t_cor, jac = matrix(0, 0L, 0L)))
  }
  var_idx <- which(block > 0L)
  blk <- block[var_idx]
  r_sub <- r_mat[var_idx, var_idx, drop = FALSE]
  p <- length(var_idx)
  nb <- max(blk)
  clip <- function(x) min(max(x, -bound), bound)
  l <- numeric(p)
  for (f in seq_len(nb)) {
    i <- which(blk == f)
    if (length(i) > 1L) {
      sub <- r_sub[i, i]
      l[i] <- sqrt(min(max(mean(sub[lower.tri(sub)]), 0.01), 0.9))
    } else {
      l[i] <- sqrt(0.5)
    }
  }
  phi <- diag(nb)
  upd_phi <- function(l, phi) {
    for (f in seq_len(nb)) {
      for (g in seq_len(nb)) {
        if (f >= g) {
          next
        }
        i <- which(blk == f)
        j <- which(blk == g)
        w <- tcrossprod(l[i], l[j])
        if (sum(w^2) > 1e-12) {
          phi[f, g] <- phi[g, f] <- clip(sum(r_sub[i, j] * w) / sum(w^2))
        }
      }
    }
    phi
  }
  phi <- upd_phi(l, phi)
  for (iter in seq_len(max_iter)) {
    l_old <- l
    phi_old <- phi
    for (i in seq_len(p)) {
      cc <- l * phi[blk[i], blk]
      cc[i] <- 0
      ss <- sum(cc^2)
      if (ss > 1e-12) {
        l[i] <- clip(sum(r_sub[i, ] * cc) / ss)
      }
    }
    phi <- upd_phi(l, phi)
    if (max(abs(l - l_old), abs(phi - phi_old)) < tol) {
      break
    }
  }
  t_sub <- tcrossprod(l) * phi[blk, blk]
  diag(t_sub) <- 1
  t_cor[var_idx, var_idx] <- t_sub

  # jacobian (the parameters that are not at a bound)
  pi_sub <- match(pr$i, var_idx)
  pj_sub <- match(pr$j, var_idx)
  npair <- length(pi_sub)
  ph <- phi[cbind(blk[pi_sub], blk[pj_sub])]
  d_l <- matrix(0, npair, p)
  d_l[cbind(seq_len(npair), pi_sub)] <- l[pj_sub] * ph
  d_l[cbind(seq_len(npair), pj_sub)] <- l[pi_sub] * ph
  d_l <- d_l[, abs(l) < bound - 1e-08, drop = FALSE]
  d_phi <- NULL
  for (f in seq_len(nb)) {
    for (g in seq_len(nb)) {
      if (f >= g || abs(phi[f, g]) >= bound - 1e-08) {
        next
      }
      sel <- pr$b1 == f & pr$b2 == g
      d_phi <- cbind(d_phi, ifelse(sel, l[pi_sub] * l[pj_sub], 0))
    }
  }
  list(t_cor = t_cor, jac = cbind(d_l, d_phi))
}

# a user-specified target (correlation metric); no parameters
lav_shrink_target_user <- function(target = NULL, ov_names = character(0L)) {
  if (!all(ov_names %in% colnames(target))) {
    lav_msg_stop(gettextf(
      "shrinkage: the user-specified target does not contain the
       variable(s): %s.",
      lav_msg_view(setdiff(ov_names, colnames(target)), log_sep = "none")))
  }
  if (is.null(rownames(target))) {
    rownames(target) <- colnames(target)
  }
  target <- target[ov_names, ov_names, drop = FALSE]
  if (!isSymmetric(unname(target), tol = 1e-08) || any(diag(target) <= 0)) {
    lav_msg_stop(gettext(
      "shrinkage: the user-specified target must be a symmetric matrix
       with positive diagonal elements."))
  }
  list(t_cor = stats::cov2cor(target), jac = NULL)
}

# the target(s) for a single group
lav_shrink_targets <- function(s_mat = NULL, block = integer(0L), pr = NULL,
                               target = "block", group = 1L,
                               ov_names = character(0L)) {
  r_mat <- stats::cov2cor(s_mat)
  if (is.character(target)) {
    out <- lapply(target, function(name) {
      if (name == "block") {
        lav_shrink_target_block(r_mat, block = block, pr = pr)
      } else {
        lav_shrink_target_factor(r_mat, block = block, pr = pr)
      }
    })
    names(out) <- target
  } else {
    if (length(target) < group) {
      lav_msg_stop(gettext(
        "shrinkage: the number of user-specified targets is smaller than
         the number of groups."))
    }
    out <- list(user = lav_shrink_target_user(target[[group]],
                                              ov_names = ov_names))
  }
  out
}

# the shrunken covariance matrix: w contains the weights of the targets
lav_shrink_cov <- function(s_mat = NULL, targets = list(), w = numeric(0L)) {
  sd_vec <- sqrt(diag(s_mat))
  out <- (1 - sum(w)) * s_mat
  for (m in seq_along(targets)) {
    out <- out + w[m] * targets[[m]]$t_cor * tcrossprod(sd_vec)
  }
  out
}

# normal-theory covariance matrix of the sample correlations (times N),
# for the selected pairs
lav_shrink_cor_acov <- function(r_mat = NULL, pr = NULL) {
  jj <- pr$i
  kk <- pr$j
  r_jk <- r_mat[cbind(jj, kk)]
  r_jh <- r_mat[jj, jj, drop = FALSE]
  r_jm <- r_mat[jj, kk, drop = FALSE]
  r_kh <- r_mat[kk, jj, drop = FALSE]
  r_km <- r_mat[kk, kk, drop = FALSE]
  a <- matrix(r_jk, length(r_jk), length(r_jk))
  b <- t(a)
  0.5 * a * b * (r_jh^2 + r_jm^2 + r_kh^2 + r_km^2) + r_jh * r_km +
    r_jm * r_kh - (a * r_jh * r_jm + a * r_kh * r_km + b * r_jh * r_kh +
                     b * r_jm * r_km)
}

# the analytic weights of the target(s): minimize the expected squared
# error of r + sum_m w_m (t_m - r), where r contains the sample
# correlations; the solution depends on
#   c_m = sum var(r) - sum cov(r, t_m)
# where the second term is trace(P ACOV), P = the projection on the columns
# of the jacobian of the target (zero for a fixed target)
lav_shrink_weights_analytic <- function(s_mat = NULL, nobs = 0L,
                                        targets = list(), pr = NULL,
                                        max_weight = 0.95) {
  ntarget <- length(targets)
  if (length(pr$i) == 0L) {
    return(numeric(ntarget))
  }
  r_mat <- stats::cov2cor(s_mat)
  r_vec <- r_mat[cbind(pr$i, pr$j)]
  acov <- lav_shrink_cor_acov(r_mat, pr = pr) / nobs
  cvec <- numeric(ntarget)
  dmat <- matrix(0, length(r_vec), ntarget)
  for (m in seq_len(ntarget)) {
    cvec[m] <- sum(diag(acov))
    jac <- targets[[m]]$jac
    if (!is.null(jac) && ncol(jac) > 0L) {
      jac_qr <- qr(jac)
      q <- qr.Q(jac_qr)[, seq_len(jac_qr$rank), drop = FALSE]
      cvec[m] <- cvec[m] - sum(q * (acov %*% q))
    }
    dmat[, m] <- targets[[m]]$t_cor[cbind(pr$i, pr$j)] - r_vec
  }
  gmat <- crossprod(dmat)

  if (ntarget == 1L) {
    if (gmat[1L, 1L] <= 0) {
      return(max_weight)
    }
    return(min(max(cvec / gmat[1L, 1L], 0), max_weight))
  }

  # two targets: w >= 0, sum(w) <= max_weight; compare the candidates
  obj <- function(w) sum(w * (gmat %*% w)) - 2 * sum(w * cvec)
  cand <- list(c(0, 0))
  add <- function(w) {
    if (all(is.finite(w)) && all(w >= -1e-10) &&
        sum(w) <= max_weight + 1e-10) {
      cand[[length(cand) + 1L]] <<- pmax(w, 0)
    }
  }
  add(tryCatch(solve(gmat, cvec), error = function(e) c(NA, NA)))
  if (gmat[1L, 1L] > 0) {
    add(c(min(max(cvec[1L] / gmat[1L, 1L], 0), max_weight), 0))
  }
  if (gmat[2L, 2L] > 0) {
    add(c(0, min(max(cvec[2L] / gmat[2L, 2L], 0), max_weight)))
  }
  dd <- sum((dmat[, 1L] - dmat[, 2L])^2)
  if (dd > 0) {
    a <- (max_weight * (gmat[2L, 2L] - gmat[1L, 2L]) + cvec[1L] -
            cvec[2L]) / dd
    a <- min(max(a, 0), max_weight)
    add(c(a, max_weight - a))
  }
  cand[[which.min(vapply(cand, obj, numeric(1L)))]]
}

# replace the sample covariance matrices (and, optionally, the means and
# the number of observations) in a lavsamplestats object; returns NULL if a
# matrix is not positive definite
lav_shrink_samplestats <- function(lavsamplestats = NULL, cov = list(),
                                   mean = NULL, nobs = NULL) {
  for (g in seq_along(cov)) {
    cov_g <- cov[[g]]
    dimnames(cov_g) <- dimnames(lavsamplestats@cov[[g]])
    cs <- tryCatch(chol(cov_g), error = function(e) NULL)
    if (is.null(cs) || !all(is.finite(cs))) {
      return(NULL)
    }
    lavsamplestats@cov[[g]] <- cov_g
    lavsamplestats@icov[[g]] <- chol2inv(cs)
    lavsamplestats@cov.log.det[[g]] <- 2 * sum(log(diag(cs)))
    if (!is.null(mean)) {
      lavsamplestats@mean[[g]] <- mean[[g]]
    }
    if (!is.null(nobs)) {
      lavsamplestats@nobs[[g]] <- as.integer(nobs[[g]])
    }
  }
  if (!is.null(nobs)) {
    lavsamplestats@ntotal <- as.integer(sum(unlist(nobs)))
  }
  lavsamplestats
}

# K-fold cross-validation of nu (a single target, the same nu for all the
# groups); returns a list with the selected value, and the loss for every
# value of the grid (or NULL if this fails)
lav_shrink_cv <- function(lavmodel = NULL, lavpartable = NULL, lavh1 = NULL,
                          lavsamplestats = NULL, lavdata = NULL,
                          lavoptions = NULL, lavcache = list(),
                          blocks = list(), pairs = list(),
                          shrinkage = NULL) {
  ngroups <- lavdata@ngroups
  nfolds <- shrinkage$cv_folds
  grid <- shrinkage$cv_grid
  nobs <- vapply(lavdata@X, nrow, integer(1L))
  nfolds <- min(nfolds, min(nobs) %/% 2L)
  if (nfolds < 2L) {
    return(NULL)
  }

  # the folds (do not disturb the random number generator of the user)
  folds <- lav_shrink_folds(nobs, nfolds = nfolds, seed = shrinkage$cv_seed)

  lavoptions$optim.attempts <- 1L
  loss <- matrix(NA_real_, nfolds, length(grid))
  for (f in seq_len(nfolds)) {
    tr_cov <- tr_mean <- te_x <- tr_n <- tr_targets <- vector("list", ngroups)
    for (g in seq_len(ngroups)) {
      x_g <- lavdata@X[[g]]
      tr <- x_g[folds[[g]] != f, , drop = FALSE]
      te_x[[g]] <- x_g[folds[[g]] == f, , drop = FALSE]
      tr_n[[g]] <- nrow(tr)
      tr_mean[[g]] <- colMeans(tr)
      tr_cov[[g]] <- crossprod(sweep(tr, 2L, tr_mean[[g]])) / tr_n[[g]]
      tr_targets[[g]] <- lav_shrink_targets(
        tr_cov[[g]], block = blocks[[g]], pr = pairs[[g]],
        target = shrinkage$target, group = g,
        ov_names = lavdata@ov.names[[g]]
      )
    }
    lavmodel_start <- lavmodel
    for (i in seq_along(grid)) {
      cov_a <- lapply(seq_len(ngroups), function(g) {
        lav_shrink_cov(tr_cov[[g]], targets = tr_targets[[g]],
                       w = grid[i] / (tr_n[[g]] + grid[i]))
      })
      ss <- lav_shrink_samplestats(lavsamplestats, cov = cov_a,
                                   mean = tr_mean, nobs = tr_n)
      if (is.null(ss)) {
        next
      }
      x <- suppressWarnings(try(lav_model_est(
        lavmodel = lavmodel_start, lavpartable = lavpartable, lavh1 = lavh1,
        lavsamplestats = ss, lavdata = lavdata, lavoptions = lavoptions,
        lavcache = lavcache
      ), silent = TRUE))
      if (inherits(x, "try-error") || !isTRUE(attr(x, "converged"))) {
        next
      }
      lavmodel_x <- lav_model_set_parameters(lavmodel, x = as.numeric(x))
      # (the next value of the grid starts from this solution)
      lavmodel_start <- lavmodel_x
      sigma <- lav_model_sigma(lavmodel = lavmodel_x)
      mu <- if (lavmodel@meanstructure) {
        lav_model_mu(lavmodel = lavmodel_x)
      } else {
        tr_mean
      }
      val <- 0
      for (g in seq_len(ngroups)) {
        te <- sweep(te_x[[g]], 2L, as.numeric(mu[[g]]))
        cs <- tryCatch(chol(sigma[[g]]), error = function(e) NULL)
        if (is.null(cs)) {
          val <- NA_real_
          break
        }
        val <- val + nrow(te) * 2 * sum(log(diag(cs))) +
          sum(crossprod(te) * chol2inv(cs))
      }
      loss[f, i] <- val
    }
  }
  total <- colSums(loss)
  if (!any(is.finite(total))) {
    return(NULL)
  }
  total[!is.finite(total)] <- Inf
  list(nu = grid[which.min(total)],
       table = data.frame(nu = grid, loss = total), nfolds = nfolds)
}

# assign the cases (per group) to the folds
lav_shrink_folds <- function(nobs = integer(0L), nfolds = 5L, seed = NULL) {
  if (!is.null(seed)) {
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
  }
  lapply(nobs, function(n) sample(rep(seq_len(nfolds), length.out = n)))
}

# main function: returns NULL (no shrinkage), or a list with elements
#   - lavsamplestats: the sample statistics used for estimation
#   - info: target, rule, nu (per group), weights (per group, per target),
#     and (if rule = "cv") the cross-validation table
lav_shrink_setup <- function(lavmodel = NULL, lavpartable = NULL,
                             lavh1 = NULL, lavsamplestats = NULL,
                             lavdata = NULL, lavoptions = NULL,
                             lavcache = list()) {
  shrinkage <- lav_shrink_check(lavoptions$estimator.args$shrinkage)
  if (is.null(shrinkage)) {
    return(NULL)
  }
  ngroups <- lavsamplestats@ngroups
  if (lavsamplestats@missing.flag || lavmodel@conditional.x ||
      lavmodel@categorical || lavdata@nlevels > 1L) {
    lav_msg_stop(gettext(
      "shrinkage is (for now) only available for complete, continuous data,
       single-level models, and conditional_x = FALSE."))
  }

  # the rule
  raw_data <- lavdata@data.type == "full" && length(lavdata@weights) > 0L &&
    all(vapply(lavdata@weights, is.null, logical(1L))) &&
    length(lavdata@cluster) == 0L
  rule <- shrinkage$nu
  if (is.numeric(rule)) {
    rule <- "fixed"
  } else if (rule == "auto") {
    rule <- if (raw_data) {
      "cv"
    } else {
      "analytic"
    }
  } else if (rule == "cv" && !raw_data) {
    lav_msg_stop(gettext(
      "shrinkage: nu = \"cv\" needs the raw data (without sampling weights
       or clusters); use nu = \"analytic\" instead."))
  }
  if (identical(shrinkage$target, "auto")) {
    shrinkage$target <- if (rule == "analytic") {
      c("block", "factor")
    } else {
      "block"
    }
  }

  # the sets of indicators, and the targets
  blocks <- pairs <- targets <- vector("list", ngroups)
  for (g in seq_len(ngroups)) {
    ov_names <- lavdata@ov.names[[g]]
    blocks[[g]] <- lav_shrink_blocks(lavpartable, ov_names = ov_names,
                                     group = g)
    if (is.character(shrinkage$target)) {
      if (all(blocks[[g]] == 0L)) {
        lav_msg_stop(gettext(
          "shrinkage: the model does not contain latent variables with
           observed indicators; use a user-specified target instead."))
      }
    } else {
      # a user-specified target: all the variables
      blocks[[g]] <- rep(1L, length(ov_names))
    }
    pairs[[g]] <- lav_shrink_pairs(blocks[[g]])
    targets[[g]] <- lav_shrink_targets(
      lavsamplestats@cov[[g]], block = blocks[[g]], pr = pairs[[g]],
      target = shrinkage$target, group = g, ov_names = ov_names
    )
  }
  nobs <- unlist(lavsamplestats@nobs)

  # the weights of the target(s), per group
  cv <- NULL
  if (rule == "cv") {
    cv <- lav_shrink_cv(
      lavmodel = lavmodel, lavpartable = lavpartable, lavh1 = lavh1,
      lavsamplestats = lavsamplestats, lavdata = lavdata,
      lavoptions = lavoptions, lavcache = lavcache, blocks = blocks,
      pairs = pairs, shrinkage = shrinkage
    )
    if (is.null(cv)) {
      lav_msg_warn(gettext(
        "shrinkage: cross-validation failed (too few observations, or the
         model could not be fitted); using nu = \"analytic\" instead."))
      rule <- "analytic"
    }
  }
  weights <- vector("list", ngroups)
  for (g in seq_len(ngroups)) {
    if (rule == "fixed") {
      weights[[g]] <- shrinkage$nu / (nobs[g] + shrinkage$nu)
    } else if (rule == "cv") {
      weights[[g]] <- cv$nu / (nobs[g] + cv$nu)
    } else {
      weights[[g]] <- lav_shrink_weights_analytic(
        lavsamplestats@cov[[g]], nobs = nobs[g], targets = targets[[g]],
        pr = pairs[[g]], max_weight = shrinkage$max_weight
      )
    }
    names(weights[[g]]) <- names(targets[[g]])
  }

  cov_a <- lapply(seq_len(ngroups), function(g) {
    lav_shrink_cov(lavsamplestats@cov[[g]], targets = targets[[g]],
                   w = weights[[g]])
  })
  ss <- lav_shrink_samplestats(lavsamplestats, cov = cov_a)
  if (is.null(ss)) {
    lav_msg_stop(gettext(
      "shrinkage: the shrunken covariance matrix is not positive
       definite."))
  }
  k <- vapply(weights, sum, numeric(1L))
  info <- list(
    target = names(targets[[1L]]), rule = rule,
    nu = as.numeric(nobs * k / (1 - k)), weights = weights,
    cov = lapply(seq_len(ngroups), function(g) ss@cov[[g]])
  )
  if (!is.null(cv)) {
    info$cv <- cv$table
    info$cv_folds <- cv$nfolds
  }
  list(lavsamplestats = ss, info = info)
}
