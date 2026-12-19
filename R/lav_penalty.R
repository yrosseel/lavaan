# penalty terms added to the discrepancy function (new in 0.7-4)
#
# The penalized discrepancy function is
#
#     F_pen(x) = F(x) + sum_k lambda_k * sum_j w_kj * rho_k(x_j - target_kj)
#
# where F is the discrepancy function (N * F is the chi-square test
# statistic; internally, lavaan minimizes fx = 0.5 * F), k runs over the
# penalty terms, and j over the free parameters selected by term k.
#
# Two (smooth) shapes are available for now:
#
#   type = "ridge": rho(u) = u^2
#   type = "log":   rho(u) = -log(u)   (only for parameters that must be
#                   positive: variances); this is a 'boundary-avoiding'
#                   penalty: the estimates of the variances can not be zero
#                   (or negative)
#
# If n_scaled = TRUE, lambda_k is divided by the (total) sample size: the
# penalty is then a fixed term on the scale of the loglikelihood (a 'prior'),
# and its influence vanishes if N grows. If n_scaled = FALSE, lambda_k is a
# tuning parameter on the scale of F.
#
# The terms are specified by the user as
#
#     estimator = list("ML", penalty = list(type = "log", par = "variances"))
#
# (a single term), or as a list of terms. They are stored (in a normalized
# form) in lavoptions$estimator.args$penalty. In lav_model_est(), the terms
# are 'compiled' for the model at hand (lav_penalty_setup()), and the penalty
# (and its gradient) is added to the objective function (and its gradient);
# everything else (implied moments, loglikelihood, test statistic) is based
# on the unpenalized discrepancy function, evaluated at the penalized
# estimates.
#
# YR/Claude Dec 2026: first version (engine + option interface)

# the (canonical) names of the elements of a single penalty term
lav_penalty_term_names <- function() {
  c("type", "par", "lambda", "n_scaled", "weight", "target")
}

# the keywords that can be used to select a set of parameters
lav_penalty_par_keywords <- function() {
  c("variances", "ov_variances", "lv_variances",
    "covariances", "ov_covariances", "lv_covariances",
    "loadings", "regressions", "intercepts")
}

# check and normalize the user-specified penalty terms; the result is always
# a list of terms (or NULL), where every term has all its elements
lav_penalty_check <- function(penalty = NULL) {
  if (is.null(penalty) || length(penalty) == 0L) {
    return(NULL)
  }
  # shortcut: penalty = "log"
  if (is.character(penalty)) {
    penalty <- lapply(penalty, function(x) list(type = x))
  }
  if (!is.list(penalty)) {
    lav_msg_stop(gettext(
      "the penalty element of the estimator argument must be a list, eg
       penalty = list(type = \"log\", par = \"variances\")."))
  }
  # a single term?
  if (!is.null(names(penalty)) && any(nchar(names(penalty)) > 0L)) {
    penalty <- list(penalty)
  }

  for (k in seq_along(penalty)) {
    term <- penalty[[k]]
    if (!is.list(term)) {
      lav_msg_stop(gettextf(
        "penalty term %s is not a list.", k))
    }
    term <- lav_args_canonical(term, lav_penalty_term_names())
    bad_idx <- which(!names(term) %in% lav_penalty_term_names())
    if (length(bad_idx) > 0L || is.null(names(term))) {
      lav_msg_stop(gettextf(
        "penalty term %1$s contains unknown element(s): %2$s; the available
         elements are: %3$s.", k,
        lav_msg_view(names(term)[bad_idx], log_sep = "none"),
        lav_msg_view(lav_penalty_term_names(), log_sep = "none")))
    }

    # type
    if (!is.character(term$type) || length(term$type) != 1L) {
      lav_msg_stop(gettextf(
        "penalty term %s must have a type element (a single string).", k))
    }
    term$type <- tolower(term$type)
    if (!term$type %in% c("ridge", "log")) {
      lav_msg_stop(gettextf(
        "penalty term %1$s: unknown type %2$s; the available types are
         \"ridge\" and \"log\".", k, dQuote(term$type)))
    }

    # par
    if (is.null(term$par)) {
      if (term$type == "log") {
        term$par <- "variances"
      } else {
        lav_msg_stop(gettextf(
          "penalty term %1$s (type = %2$s): the par element is missing;
           it selects the parameters that are penalized (a keyword like
           \"loadings\", parameter labels, or the numbers of the free
           parameters).", k, dQuote(term$type)))
      }
    }
    if (is.numeric(term$par)) {
      if (anyNA(term$par) || any(term$par < 1) ||
          any(term$par != round(term$par))) {
        lav_msg_stop(gettextf(
          "penalty term %s: a numeric par element must contain the (positive,
           integer) numbers of the free parameters.", k))
      }
      term$par <- as.integer(term$par)
    } else if (!is.character(term$par) || anyNA(term$par)) {
      lav_msg_stop(gettextf(
        "penalty term %s: the par element must be a character vector or
         a vector of integers.", k))
    }

    # lambda
    if (is.null(term$lambda)) {
      if (term$type == "log") {
        term$lambda <- 1
      } else {
        lav_msg_stop(gettextf(
          "penalty term %1$s (type = %2$s): the lambda element is missing.",
          k, dQuote(term$type)))
      }
    }
    if (!is.numeric(term$lambda) || length(term$lambda) != 1L ||
        !is.finite(term$lambda) || term$lambda < 0) {
      lav_msg_stop(gettextf(
        "penalty term %s: lambda must be a single non-negative number.", k))
    }

    # n_scaled
    if (is.null(term$n_scaled)) {
      term$n_scaled <- (term$type == "log")
    }
    if (!is.logical(term$n_scaled) || length(term$n_scaled) != 1L ||
        is.na(term$n_scaled)) {
      lav_msg_stop(gettextf(
        "penalty term %s: n_scaled must be TRUE or FALSE.", k))
    }

    # weight
    if (is.null(term$weight)) {
      term$weight <- 1
    }
    if (!is.numeric(term$weight) || !all(is.finite(term$weight)) ||
        any(term$weight < 0)) {
      lav_msg_stop(gettextf(
        "penalty term %s: the weights must be non-negative numbers.", k))
    }

    # target
    if (is.null(term$target)) {
      term$target <- 0
    }
    if (!is.numeric(term$target) || !all(is.finite(term$target))) {
      lav_msg_stop(gettextf(
        "penalty term %s: the target values must be (finite) numbers.", k))
    }
    if (term$type == "log" && any(term$target != 0)) {
      lav_msg_stop(gettextf(
        "penalty term %s: a target is not available for type = \"log\".", k))
    }

    penalty[[k]] <- term[lav_penalty_term_names()]
  }

  penalty
}

# the rows of the parameter table that are selected by a keyword
lav_penalty_keyword_rows <- function(keyword = "", lavpartable = NULL) {
  lv_names <- unique(unlist(lav_pt_vnames(lavpartable, "lv")))
  var_flag <- lavpartable$op == "~~" & lavpartable$lhs == lavpartable$rhs
  cov_flag <- lavpartable$op == "~~" & lavpartable$lhs != lavpartable$rhs
  lv_flag <- lavpartable$lhs %in% lv_names
  flag <- switch(keyword,
    variances      = var_flag,
    ov_variances   = var_flag & !lv_flag,
    lv_variances   = var_flag & lv_flag,
    covariances    = cov_flag,
    ov_covariances = cov_flag & !lv_flag,
    lv_covariances = cov_flag & lv_flag,
    loadings       = lavpartable$op == "=~",
    regressions    = lavpartable$op == "~",
    intercepts     = lavpartable$op == "~1"
  )
  which(flag & lavpartable$free > 0L)
}

# are two (or more) free parameters identical by construction (linear
# equality constraints of the form a == b)? returns for each element of idx
# the position of the first element of idx it is identical to
lav_penalty_same_par <- function(idx = integer(0L), lavmodel = NULL) {
  out <- seq_along(idx)
  if (length(idx) < 2L || lavmodel@ceq.simple.only ||
      length(lavmodel@ceq.linear.idx) == 0L) {
    return(out)
  }
  jac <- lavmodel@ceq.JAC[lavmodel@ceq.linear.idx, , drop = FALSE]
  rhs <- lavmodel@ceq.rhs[lavmodel@ceq.linear.idx]
  if (ncol(jac) < max(idx) || length(rhs) != nrow(jac)) {
    return(out)
  }
  jac_qr <- qr(t(jac))
  for (j in seq_along(idx)[-1L]) {
    for (i in seq_len(j - 1L)) {
      if (out[i] != i) {
        next
      }
      # is (x_i - x_j) a linear combination of the constraints?
      d <- numeric(ncol(jac))
      d[idx[i]] <- 1
      d[idx[j]] <- -1
      if (sqrt(sum(qr.resid(jac_qr, d)^2)) < 1e-08) {
        alpha <- qr.coef(jac_qr, d)
        alpha[is.na(alpha)] <- 0
        if (abs(sum(alpha * rhs)) < 1e-08) { # x_i - x_j == 0
          out[j] <- i
          break
        }
      }
    }
  }
  out
}

# compile the penalty terms for this model; returns NULL if there are no
# penalty terms
#
# the result is a list with elements:
#   - terms: a list; for each term: type, idx (the positions in the vector
#     of free parameters as seen by the objective function), weight, target,
#     lambda, n_scaled, and mult: the multiplier on the scale of fx
#     (0.5 * lambda, or 0.5 * lambda / N)
#   - npar: the length of the vector of free parameters
lav_penalty_setup <- function(lavmodel = NULL, lavpartable = NULL,
                              lavsamplestats = NULL, lavoptions = NULL) {
  penalty <- lavoptions$estimator.args$penalty
  if (is.null(penalty) || length(penalty) == 0L) {
    return(NULL)
  }
  # (already checked in lav_options_set(), but the options may have been
  #  changed by hand)
  penalty <- lav_penalty_check(penalty)

  # the vector of free parameters: one element per (unique) number in the
  # free column of the parameter table
  if (lavmodel@ceq.simple.only) {
    npar <- length(unique(lavpartable$free[lavpartable$free > 0L]))
  } else {
    npar <- lavmodel@nx.free
  }
  ntotal <- lavsamplestats@ntotal

  # names that can be used to select parameters
  free_rows <- which(lavpartable$free > 0L)
  row_names <- lav_pt_labels(lavpartable, type = "user")

  terms <- vector("list", length(penalty))
  for (k in seq_along(penalty)) {
    term <- penalty[[k]]

    # 1. select the rows of the parameter table
    if (is.integer(term$par)) {
      if (any(term$par > npar)) {
        lav_msg_stop(gettextf(
          "penalty term %1$s: par contains the number of a free parameter
           that does not exist (the model has %2$s free parameters).",
          k, npar))
      }
      free_idx <- term$par
    } else {
      rows <- integer(0L)
      for (name in term$par) {
        if (name %in% lav_penalty_par_keywords()) {
          rows_1 <- lav_penalty_keyword_rows(name, lavpartable = lavpartable)
        } else {
          rows_1 <- free_rows[
            lavpartable$label[free_rows] == name |
            lavpartable$plabel[free_rows] == name |
            row_names[free_rows] == name
          ]
          if (length(rows_1) == 0L) {
            lav_msg_stop(gettextf(
              "penalty term %1$s: %2$s is not a keyword (%3$s), and it
               does not match the label or the name of a free parameter.",
              k, dQuote(name),
              lav_msg_view(lav_penalty_par_keywords(), log_sep = "none")))
          }
        }
        rows <- c(rows, rows_1)
      }
      free_idx <- lavpartable$free[unique(rows)]
    }

    # 2. the weights and the targets: one per selected parameter
    nsel <- length(free_idx)
    if (!length(term$weight) %in% c(1L, nsel)) {
      lav_msg_stop(gettextf(
        "penalty term %1$s: the number of weights (%2$s) is not equal to
         the number of selected parameters (%3$s).",
        k, length(term$weight), nsel))
    }
    if (!length(term$target) %in% c(1L, nsel)) {
      lav_msg_stop(gettextf(
        "penalty term %1$s: the number of target values (%2$s) is not equal
         to the number of selected parameters (%3$s).",
        k, length(term$target), nsel))
    }
    weight <- rep(term$weight, length.out = nsel)
    target <- rep(term$target, length.out = nsel)

    # 3. a parameter is penalized only once: remove the duplicates (same
    #    number in the free column), and the parameters that are identical
    #    by construction (a == b)
    keep <- !duplicated(free_idx)
    free_idx <- free_idx[keep]
    weight <- weight[keep]
    target <- target[keep]
    same <- lav_penalty_same_par(free_idx, lavmodel = lavmodel)
    keep <- same == seq_along(free_idx)
    free_idx <- free_idx[keep]
    weight <- weight[keep]
    target <- target[keep]

    mult <- 0.5 * term$lambda
    if (term$n_scaled) {
      mult <- mult / ntotal
    }
    terms[[k]] <- list(
      type = term$type, idx = free_idx, weight = weight, target = target,
      lambda = term$lambda, n_scaled = term$n_scaled, mult = mult
    )
  }

  list(terms = terms, npar = npar)
}

# the value of the penalty (on the scale of fx: 0.5 * F); x is the vector of
# free parameters (in the metric of the model)
#
# by_term = TRUE: return the value of each term
lav_penalty_value <- function(lavpenalty = NULL, x = NULL, by_term = FALSE) {
  out <- numeric(length(lavpenalty$terms))
  for (k in seq_along(lavpenalty$terms)) {
    term <- lavpenalty$terms[[k]]
    if (length(term$idx) == 0L) {
      next
    }
    u <- x[term$idx] - term$target
    if (term$type == "ridge") {
      out[k] <- term$mult * sum(term$weight * u * u)
    } else if (term$type == "log") {
      active <- term$weight > 0
      if (anyNA(u[active]) || any(u[active] <= 0)) {
        out[k] <- Inf
      } else {
        out[k] <- -term$mult * sum((term$weight * log(u))[active])
      }
    }
  }
  if (by_term) {
    out
  } else {
    sum(out)
  }
}

# the gradient of the penalty (with respect to x)
lav_penalty_gradient <- function(lavpenalty = NULL, x = NULL) {
  dx <- numeric(length(x))
  for (term in lavpenalty$terms) {
    if (length(term$idx) == 0L) {
      next
    }
    u <- x[term$idx] - term$target
    if (term$type == "ridge") {
      dx_term <- 2 * term$mult * term$weight * u
    } else if (term$type == "log") {
      dx_term <- -term$mult * term$weight / u
    }
    # (the same parameter may appear in several terms)
    dx[term$idx] <- dx[term$idx] + dx_term
  }
  dx
}

# the hessian of the penalty (with respect to x): a diagonal matrix (for
# now); we return the diagonal only
lav_penalty_hessian_diag <- function(lavpenalty = NULL, x = NULL) {
  hx <- numeric(length(x))
  for (term in lavpenalty$terms) {
    if (length(term$idx) == 0L) {
      next
    }
    u <- x[term$idx] - term$target
    if (term$type == "ridge") {
      hx_term <- 2 * term$mult * term$weight
    } else if (term$type == "log") {
      hx_term <- term$mult * term$weight / (u * u)
    }
    hx[term$idx] <- hx[term$idx] + hx_term
  }
  hx
}

# standard errors: adjust the (unit) covariance matrix of the estimates for
# the penalty terms
#
# the penalized estimator is the root of g(x) + p'(x) = 0, where g is the
# gradient of the (unpenalized) objective function, and p is the penalty; a
# first-order expansion gives the sandwich A^{-1} B A^{-1}, where B is the
# meat (the information matrix if the model is correctly specified), and
# A = I + D is the bread: the information matrix (I) plus the hessian of
# the penalty (D)
#
# all the (unpenalized) covariance matrices in lav_model_vcov() have the
# form I^{-1} B I^{-1} (where I^{-1} is the inverse of the information
# matrix, taking the equality constraints into account); as
# A^{-1} I I^{-1} = A^{-1} (on the tangent space of the constraints), the
# penalized version is T (I^{-1} B I^{-1}) T', with T = A^{-1} I
#
# pen_se:
#   - "sandwich": A^{-1} B A^{-1}
#   - "bread": A^{-1} (only if B = I: se = "standard"); this is the inverse
#     of the hessian of the penalized objective function
#   - "none": the penalty terms are ignored (the default): the usual
#     covariance matrix, evaluated at the penalized estimates; in small
#     samples (log penalty on the variances), the adjusted standard errors
#     are too small, and the coverage of the confidence intervals is best
#     for "none", followed by "bread" and "sandwich" (the differences vanish
#     in large samples if n_scaled = TRUE)
lav_penalty_nvcov <- function(nvar_cov = NULL, lavmodel = NULL,
                              lavpartable = NULL, lavsamplestats = NULL,
                              lavdata = NULL, lavoptions = NULL,
                              lavimplied = NULL, lavh1 = NULL,
                              lavcache = NULL, use_ginv = FALSE) {
  pen_se <- lavoptions$estimator.args$pen_se
  if (is.null(pen_se)) {
    pen_se <- "none"
  }
  se <- lavoptions$se
  if (pen_se == "none" || se == "bootstrap") {
    return(nvar_cov)
  }
  lavpenalty <- lav_penalty_setup(
    lavmodel = lavmodel, lavpartable = lavpartable,
    lavsamplestats = lavsamplestats, lavoptions = lavoptions
  )
  if (is.null(lavpenalty)) {
    return(nvar_cov)
  }

  # the hessian of the penalty (diagonal)
  x <- lav_model_get_parameters(lavmodel, type = "free")
  hx <- lav_penalty_hessian_diag(lavpenalty, x = x)
  if (all(hx == 0)) {
    return(nvar_cov)
  }
  if (!all(is.finite(hx))) {
    lav_msg_warn(gettext(
      "the hessian of the penalty terms is not finite; the standard errors
       do not take the penalty terms into account."))
    return(nvar_cov)
  }
  # simple equality constraints: the information matrix has one row/column
  # per (non-collapsed) parameter; assign the penalty to the first one
  if (lavmodel@ceq.simple.only && nrow(lavmodel@ceq.simple.K) > 0L &&
      nrow(nvar_cov) == nrow(lavmodel@ceq.simple.K)) {
    rep_idx <- apply(lavmodel@ceq.simple.K, 2L,
                     function(col) which(col != 0)[1L])
    hx_unco <- numeric(nrow(lavmodel@ceq.simple.K))
    hx_unco[rep_idx] <- hx
    hx <- hx_unco
  }
  if (length(hx) != nrow(nvar_cov)) {
    lav_msg_warn(gettext(
      "the standard errors do not take the penalty terms into account."))
    return(nvar_cov)
  }

  # the (unpenalized) information matrix that was used for the bread
  if (se == "first.order") {
    info <- lav_model_info_firstorder(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      lavdata = lavdata, lavcache = lavcache, lavimplied = lavimplied,
      lavh1 = lavh1, lavoptions = lavoptions, extra = FALSE,
      check_pd = FALSE, augmented = FALSE, inverted = FALSE
    )
  } else {
    lavoptions_bread <- lavoptions
    info_bread <- lavoptions$information.bread
    if (!is.null(info_bread) && info_bread != "default" &&
        se != "standard") {
      lavoptions_bread$information[1] <- info_bread
    }
    info <- lav_model_info(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      lavdata = lavdata, lavcache = lavcache, lavimplied = lavimplied,
      lavh1 = lavh1, lavoptions = lavoptions_bread, extra = FALSE,
      augmented = FALSE, inverted = FALSE
    )
  }
  info <- unclass(info)
  attributes(info) <- list(dim = dim(info))

  # the inverse of the penalized bread
  bread <- info
  diag(bread) <- diag(bread) + hx
  bread_inv <- lav_model_info_augment_invert(
    lavmodel = lavmodel, information = bread, inverted = TRUE,
    check_pd = FALSE, use_ginv = use_ginv
  )
  if (inherits(bread_inv, "try-error")) {
    return(bread_inv)
  }

  # keep the attributes (they are reused by the test statistics, and are
  # not affected by the penalty terms)
  nvar_attr <- attributes(nvar_cov)
  if (pen_se == "bread" && se == "standard") {
    out <- bread_inv
  } else {
    tmat <- bread_inv %*% info
    out <- tmat %*% nvar_cov %*% t(tmat)
    out <- (out + t(out)) / 2
  }
  for (name in setdiff(names(nvar_attr), c("dim", "dimnames"))) {
    attr(out, name) <- nvar_attr[[name]]
  }
  out
}
