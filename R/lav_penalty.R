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
# and two shapes that are not differentiable at zero (a 'kink'):
#
#   type = "lasso": rho(u) = |u|
#   type = "enet":  rho(u) = alpha * |u| + (1 - alpha) * u^2  (elastic net;
#                   alpha = 1 is the lasso, alpha = 0 is ridge)
#
#   type = "scad": the smoothly clipped absolute deviation penalty: the
#                   same as the lasso if |u| <= lam, then a quadratic
#                   function, and constant if |u| > gamma * lam (gamma > 2;
#                   default 3.7)
#   type = "mcp":   the minimax concave penalty: |u| - u^2 / (2 gamma lam)
#                   if |u| <= gamma * lam, and constant for larger values
#                   (gamma > 1; default 3)
#   type = "lsp":   the log-sum penalty: log(1 + |u| / gamma) (gamma > 0;
#                   default 1)
#
#   type = "alasso":  the adaptive lasso: the lasso, where the weight of a
#                     penalized quantity is divided by |u_init|^power; u_init
#                     is the value of this quantity for an initial set of
#                     estimates: the same model without the alasso terms
#                     (or with a ridge penalty instead, if init_lambda > 0);
#                     see lav_penalty_alasso_init()
#   type = "grlasso": the group lasso: the penalized quantities are divided
#                     in sets, and the penalty for a set of size n is
#                     sqrt(n) * sqrt(sum_j (w_j u_j)^2): either all the
#                     quantities in a set are zero (the set is held), or
#                     none of them; see lav_penalty_grlasso()
#   type = "cappedl1": the capped L1 penalty: rho(u) = min(|u|, gamma),
#                     where gamma is the cap (on the scale of u); a second
#                     kink at |u| = gamma, see lav_penalty_cap_deriv()
#
# for scad and mcp, the shape depends on lam: the value of lambda (divided
# by N if n_scaled = TRUE); in the usual notation, the penalty for a single
# parameter is p_lam(u) = lam * rho(u); large values of |u| are not (or
# less) penalized, and these penalties are not convex
#
# for these types, the penalized parameters can be exactly equal to
# their target (zero): they are 'held'; see the section 'penalties with a
# kink' below, and lav_model_est() for the algorithm
#
# In addition, the user can supply the shape as an R function of u (see
# lav_penalty_fun_check() and lav_penalty_rho_user()):
#
#     estimator = list("ML", penalty = list(type = "huber", lambda = 0.1),
#                      pen_fun = list(huber = function(u) ...))
#
# A function with a (symmetric) kink at zero is declared as list(fun =
# function(u) ..., kink = TRUE); it is handled like the lasso-type penalties
# (see lav_penalty_fun_kink() and lav_penalty_rho_user_kink()).
#
# The name of the function is the type, and it can be used everywhere a type
# is expected (also in the pen() modifier in the model syntax: pen(huber)*x).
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
  c("type", "par", "group", "lambda", "n_scaled", "weight", "target",
    "alpha", "gamma", "power", "init_lambda", "set", "std")
}

# the metrics for the penalized parameters (the std element of a term)
lav_penalty_std_values <- function() {
  c("none", "std.lv", "std.all")
}

# the available (built-in) types
lav_penalty_types <- function() {
  c("ridge", "log", "lasso", "enet", "scad", "mcp", "lsp", "alasso",
    "grlasso", "cappedl1")
}

# the types with a kink at zero (not differentiable)
lav_penalty_types_kink <- function() {
  c("lasso", "enet", "scad", "mcp", "lsp", "alasso", "grlasso", "cappedl1")
}

# the shape parameter gamma: the default value, and the lower bound
# (exclusive), per type
lav_penalty_gamma_default <- function(type = "scad") {
  switch(type, scad = 3.7, mcp = 3, lsp = 1, NA_real_)
}
lav_penalty_gamma_lower <- function(type = "scad") {
  switch(type, scad = 2, mcp = 1, lsp = 0, cappedl1 = 0, -Inf)
}

# is this a valid name for a type? (a built-in type, or the name of a
# user-supplied function; the names are not case sensitive, and are stored
# in lower case)
lav_penalty_type_valid <- function(type = character(0L)) {
  is.character(type) & !is.na(type) & grepl("^[a-z][a-z0-9_]*$", type)
}

# user-supplied penalty functions: the pen_fun element of the estimator
# argument is a named list of functions; the name is the type of the
# penalty; a function has a single argument u (a numeric vector: the
# penalized quantities, minus their targets), and returns rho(u), a numeric
# vector of the same length; optionally, it has a second argument deriv
# (0, 1 or 2), and then it also returns the first (deriv = 1) and the second
# (deriv = 2) derivative of rho(u); if not, the derivatives are computed
# numerically
#
# check and normalize: the result is a named list of functions (or NULL)
lav_penalty_fun_check <- function(pen_fun = NULL) {
  if (is.null(pen_fun) || length(pen_fun) == 0L) {
    return(NULL)
  }
  if (is.list(pen_fun)) {
    # a function with a kink at zero: list(fun = function(u) ..., kink =
    # TRUE); this is stored as a function with an attribute "kink"
    pen_fun <- lapply(pen_fun, function(x) {
      if (is.list(x) && is.function(x$fun) &&
          all(names(x) %in% c("fun", "kink")) &&
          (is.null(x$kink) || isTRUE(x$kink) || isFALSE(x$kink))) {
        fun <- x$fun
        if (isTRUE(x$kink)) {
          if (is.primitive(fun)) {
            fun_0 <- fun
            fun <- function(u) fun_0(u)
          }
          attr(fun, "kink") <- TRUE
        }
        fun
      } else {
        x
      }
    })
  }
  if (!is.list(pen_fun) || is.null(names(pen_fun)) ||
      !all(vapply(pen_fun, is.function, logical(1L)))) {
    lav_msg_stop(gettext(
      "the pen_fun element of the estimator argument must be a named list
       of functions, eg pen_fun = list(huber = function(u) ...); for a
       function with a kink at zero, use a list with the elements fun and
       kink: pen_fun = list(myabs = list(fun = function(u) ..., kink =
       TRUE))."))
  }
  names(pen_fun) <- tolower(names(pen_fun))
  bad_idx <- which(!lav_penalty_type_valid(names(pen_fun)) |
                     duplicated(names(pen_fun)))
  if (length(bad_idx) > 0L) {
    lav_msg_stop(gettextf(
      "pen_fun: invalid (or duplicated) name(s): %s; a name starts with a
       letter, and contains letters, digits and underscores only (the names
       are not case sensitive).",
      lav_msg_view(names(pen_fun)[bad_idx], log_sep = "none")))
  }
  bad_idx <- which(names(pen_fun) %in% lav_penalty_types())
  if (length(bad_idx) > 0L) {
    lav_msg_stop(gettextf(
      "pen_fun: %s is the name of a built-in penalty type; use another name
       for this function.", dQuote(names(pen_fun)[bad_idx[1L]])))
  }
  for (name in names(pen_fun)) {
    if (!is.primitive(pen_fun[[name]]) &&
        length(formals(pen_fun[[name]])) == 0L) {
      lav_msg_stop(gettextf(
        "pen_fun: the function %s has no arguments; the first argument is
         the vector of penalized quantities.", dQuote(name)))
    }
    # the function must be vectorized: one value per element (if the
    # function fails for these values, this is checked during estimation)
    out <- try(suppressWarnings(pen_fun[[name]](c(0.25, 0.5, 0.75))),
               silent = TRUE)
    if (!inherits(out, "try-error") &&
        (!is.numeric(out) || length(out) != 3L)) {
      lav_msg_stop(gettextf(
        "pen_fun: the function %s must return a numeric vector with the
         same length as its first argument (one value per penalized
         quantity); the values are summed by lavaan.", dQuote(name)))
    }
    # a kink at zero: the slope on both sides (this stops if there is no
    # symmetric kink)
    if (isTRUE(attr(pen_fun[[name]], "kink"))) {
      lav_penalty_fun_kink(pen_fun[[name]], name = name)
    }
  }
  pen_fun
}

# a user-supplied penalty function with a kink at zero: the right derivative
# at zero (a one-sided difference, with an error of order h^2); the function
# must be finite at zero, the slope must be positive, and the slope on the
# left side must be minus the slope on the right side
lav_penalty_fun_kink <- function(fun = NULL, name = "") {
  h <- 1e-06
  eval_fun <- function(u) {
    if ("deriv" %in% names(formals(fun))) {
      suppressWarnings(fun(u, deriv = 0L))
    } else {
      suppressWarnings(fun(u))
    }
  }
  val <- try(as.numeric(eval_fun(c(-2 * h, -h, 0, h, 2 * h))), silent = TRUE)
  if (inherits(val, "try-error") || length(val) != 5L ||
      !all(is.finite(val))) {
    lav_msg_stop(gettextf(
      "pen_fun: the function %s (kink = TRUE) must return a finite value
       at zero, and for values close to zero.", dQuote(name)))
  }
  right <- (-3 * val[3L] + 4 * val[4L] - val[5L]) / (2 * h)
  left <- (3 * val[3L] - 4 * val[2L] + val[1L]) / (2 * h)
  if (right < 1e-06 || abs(right + left) > 1e-04 * right) {
    lav_msg_stop(gettextf(
      "pen_fun: the function %1$s (kink = TRUE) must have a symmetric kink
       at zero: the slope just above zero must be positive, and the slope
       just below zero must be its opposite (the slopes are %2$s and
       %3$s).", dQuote(name), format(right, digits = 4L),
      format(left, digits = 4L)))
  }
  right
}

# the keywords that can be used to select a set of parameters
lav_penalty_par_keywords <- function() {
  c("variances", "ov_variances", "lv_variances",
    "covariances", "ov_covariances", "lv_covariances",
    "loadings", "regressions", "intercepts")
}

# check and normalize the user-specified penalty terms; the result is always
# a list of terms (or NULL), where every term has all its elements
#
# pen_fun: the (named) list of user-supplied penalty functions (if any);
# their names are valid types
lav_penalty_check <- function(penalty = NULL, pen_fun = NULL) {
  if (is.null(penalty) || length(penalty) == 0L) {
    return(NULL)
  }
  types <- c(lav_penalty_types(), tolower(names(pen_fun)))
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

    # type (NA: not specified; only allowed for the parameters with a
    # pen() modifier in the model syntax)
    if (is.null(term$type) ||
        (length(term$type) == 1L && is.na(term$type))) {
      term$type <- NA_character_
    } else {
      if (!is.character(term$type) || length(term$type) != 1L) {
        lav_msg_stop(gettextf(
          "penalty term %s: the type element must be a single string.", k))
      }
      term$type <- tolower(term$type)
      if (!term$type %in% types) {
        lav_msg_stop(gettextf(
          "penalty term %1$s: unknown type %2$s; the available types are
           %3$s (a user-supplied penalty function must be added to the
           pen_fun element of the estimator argument, eg pen_fun =
           list(%4$s = function(u) ...)).", k, dQuote(term$type),
          lav_msg_view(types, log_sep = "and"), term$type))
      }
    }

    # par or group: which parameters are penalized?
    #  - par: a keyword, labels, names, numbers
    #  - group: the parameters with a pen() modifier in the model syntax
    #    (group = "default" if no group was specified in pen())
    #  - none of them: type = "log": all the variances; otherwise the
    #    parameters with a pen() modifier (the default group)
    if (length(term$group) == 1L && is.na(term$group)) {
      term$group <- NULL
    }
    if (length(term$par) == 0L) {
      term$par <- NULL
    }
    if (!is.null(term$par) && !is.null(term$group)) {
      lav_msg_stop(gettextf(
        "penalty term %s: use either par (to select parameters) or group
         (the parameters with a pen() modifier in the model syntax), but
         not both.", k))
    }
    if (is.null(term$par) && is.null(term$group)) {
      if (!is.na(term$type) && term$type == "log") {
        term$par <- "variances"
      } else {
        term$group <- "default"
      }
    }
    if (!is.null(term$group)) {
      if (!is.character(term$group) || length(term$group) != 1L ||
          nchar(term$group) == 0L) {
        lav_msg_stop(gettextf(
          "penalty term %s: the group element must be a single string.", k))
      }
      if ((!is.null(term$weight) && !identical(term$weight, 1)) ||
          (!is.null(term$target) && !identical(term$target, 0))) {
        lav_msg_stop(gettextf(
          "penalty term %s: the weights and the targets of the parameters
           with a pen() modifier are specified in the model syntax, eg
           pen(weight = 2, target = 1)*x.", k))
      }
      term$par <- character(0L)
    } else {
      term$group <- NA_character_
      if (is.na(term$type)) {
        lav_msg_stop(gettextf(
          "penalty term %s must have a type element (eg \"ridge\" or
           \"log\").", k))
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

    # lambda (NA: not specified; only allowed for a group, see
    # lav_penalty_setup())
    if (is.null(term$lambda) ||
        (length(term$lambda) == 1L && is.na(term$lambda))) {
      if (!is.na(term$group)) {
        term$lambda <- NA_real_
      } else if (term$type == "log") {
        term$lambda <- 1
      } else {
        lav_msg_stop(gettextf(
          "penalty term %1$s (type = %2$s): the lambda element is missing.",
          k, dQuote(term$type)))
      }
    }
    if (!is.numeric(term$lambda) || length(term$lambda) != 1L ||
        (!is.na(term$lambda) &&
         (!is.finite(term$lambda) || term$lambda < 0))) {
      lav_msg_stop(gettextf(
        "penalty term %s: lambda must be a single non-negative number.", k))
    }

    # n_scaled
    if (is.null(term$n_scaled) ||
        (length(term$n_scaled) == 1L && is.na(term$n_scaled))) {
      # (NA: depends on the type: TRUE for "log")
      term$n_scaled <- if (is.na(term$type)) NA else (term$type == "log")
    }
    if (!is.logical(term$n_scaled) || length(term$n_scaled) != 1L ||
        (is.na(term$n_scaled) && is.na(term$group))) {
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
    if (!is.na(term$type) && term$type == "log" && is.na(term$group) &&
        any(term$target != 0)) {
      lav_msg_stop(gettextf(
        "penalty term %s: a target is not available for type = \"log\".", k))
    }

    # alpha (only used for type = "enet")
    if (is.null(term$alpha)) {
      term$alpha <- 0.5
    }
    if (!is.numeric(term$alpha) || length(term$alpha) != 1L ||
        !is.finite(term$alpha) || term$alpha < 0 || term$alpha > 1) {
      lav_msg_stop(gettextf(
        "penalty term %s: alpha must be a single number between 0 and 1.",
        k))
    }

    # gamma (only used for type = "scad", "mcp" or "lsp"; NA: the default
    # value for the type)
    if (is.null(term$gamma) ||
        (length(term$gamma) == 1L && is.na(term$gamma))) {
      term$gamma <- NA_real_
    } else if (!is.numeric(term$gamma) || length(term$gamma) != 1L ||
               !is.finite(term$gamma) || term$gamma <= 0 ||
               (!is.na(term$type) &&
                term$gamma <= lav_penalty_gamma_lower(term$type))) {
      lav_msg_stop(gettextf(
        "penalty term %s: gamma must be a single number, larger than 2 for
         type = \"scad\", larger than 1 for type = \"mcp\", and positive for
         type = \"lsp\" and type = \"cappedl1\".", k))
    }

    # power and init_lambda (only used for type = "alasso")
    if (is.null(term$power)) {
      term$power <- 1
    }
    if (!is.numeric(term$power) || length(term$power) != 1L ||
        !is.finite(term$power) || term$power <= 0) {
      lav_msg_stop(gettextf(
        "penalty term %s: power must be a single positive number.", k))
    }
    if (is.null(term$init_lambda)) {
      term$init_lambda <- 0
    }
    if (!is.numeric(term$init_lambda) || length(term$init_lambda) != 1L ||
        !is.finite(term$init_lambda) || term$init_lambda < 0) {
      lav_msg_stop(gettextf(
        "penalty term %s: init_lambda must be a single non-negative
         number.", k))
    }

    # set (only used for type = "grlasso"): NA (a single set), "lhs" or
    # "rhs" (a set per left-hand side or right-hand side variable), or a
    # label per selected parameter
    if (is.null(term$set) || (length(term$set) == 1L && is.na(term$set))) {
      term$set <- NA_character_
    } else if (!(is.character(term$set) || is.numeric(term$set)) ||
               anyNA(term$set)) {
      lav_msg_stop(gettextf(
        "penalty term %s: set must be \"lhs\", \"rhs\", or a vector with a
         label for each selected parameter.", k))
    } else {
      term$set <- as.character(term$set)
      if (!is.na(term$group)) {
        lav_msg_stop(gettextf(
          "penalty term %s: the sets of the parameters with a pen() modifier
           are specified in the model syntax, eg pen(grlasso, set = a)*x.",
          k))
      }
    }

    # std: the metric of the penalized parameters: "none" (the parameters
    # as they are), "std.lv" (the latent variables are standardized) or
    # "std.all" (all the variables are standardized); TRUE is "std.all"
    if (is.null(term$std) || isFALSE(term$std) ||
        (length(term$std) == 1L && is.na(term$std))) {
      term$std <- "none"
    } else if (isTRUE(term$std)) {
      term$std <- "std.all"
    }
    if (!is.character(term$std) || length(term$std) != 1L) {
      lav_msg_stop(gettextf(
        "penalty term %1$s: std must be one of %2$s.", k,
        lav_msg_view(lav_penalty_std_values(), log_sep = "or")))
    }
    term$std <- sub("_", ".", tolower(term$std), fixed = TRUE)
    if (!term$std %in% lav_penalty_std_values()) {
      lav_msg_stop(gettextf(
        "penalty term %1$s: std must be one of %2$s.", k,
        lav_msg_view(lav_penalty_std_values(), log_sep = "or")))
    }
    if (term$std != "none") {
      if (!is.na(term$type) &&
          term$type %in% c("log", "grlasso", "cappedl1")) {
        lav_msg_stop(gettextf(
          "penalty term %1$s: std = %2$s is not available for a penalty of
           type %3$s.", k, dQuote(term$std), dQuote(term$type)))
      }
      if (any(term$target != 0)) {
        lav_msg_stop(gettextf(
          "penalty term %1$s: std = %2$s is only available if the target is
           zero.", k, dQuote(term$std)))
      }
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
#   - terms: a list; for each term: type, fun (a user-supplied penalty
#     function, or NULL), idx (the positions in the vector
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
  pen_fun <- lav_penalty_fun_check(lavoptions$estimator.args$pen_fun)
  penalty <- lav_penalty_check(penalty, pen_fun = pen_fun)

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

  # the parameters with a pen() modifier in the model syntax
  pen_rows <- integer(0L)
  if (!is.null(lavpartable$pen)) {
    pen_rows <- lav_penalty_pen_rows(lavpartable)
  }
  pen_info <- lav_penalty_mod_parse(lavpartable$pen[pen_rows])
  # penalized equalities (op "=p="): con_fun(x) returns lhs - rhs for
  # every "=p=" row; if this function is linear, the jacobian is constant
  pen_con <- lavpartable$op[pen_rows] == "=p="
  con_fun <- con_jac <- NULL
  con_pos <- rep(NA_integer_, length(pen_rows))
  if (any(pen_con)) {
    con_fun <- lav_penalty_con_function(lavpartable)
    con_pos <- match(pen_rows, which(lavpartable$op == "=p="))
    x_1 <- seq_len(npar) / (npar + 1)
    x_2 <- rev(x_1)^2 + 0.1
    jac_1 <- lav_func_jacobian_complex(func = con_fun, x = x_1)
    jac_2 <- lav_func_jacobian_complex(func = con_fun, x = x_2)
    if (max(abs(jac_1 - jac_2)) < 1e-10) {
      con_jac <- jac_1
    }
  }

  terms <- list()
  for (k in seq_along(penalty)) {
    term <- penalty[[k]]

    if (!is.na(term$group)) {
      # 1a. the parameters with a pen() modifier (in this group); the type
      #     is the type in pen(), or the type of this term, or "ridge"
      #     (no such parameters: the term is ignored; see
      #     lav_penalty_check_partable() for the warning)
      sel <- which(pen_info$group == term$group)
      if (length(sel) == 0L) {
        next
      }
      row_type <- pen_info$type[sel]
      row_type[is.na(row_type)] <-
        if (is.na(term$type)) "ridge" else term$type
      sub_terms <- lapply(unique(row_type), function(type) {
        sel_1 <- sel[row_type == type & !pen_con[sel]]
        sel_2 <- sel[row_type == type & pen_con[sel]]
        list(type = type, free_idx = lavpartable$free[pen_rows[sel_1]],
             weight = pen_info$weight[sel_1],
             target = pen_info$target[sel_1],
             set = pen_info$set[sel_1],
             con_idx = con_pos[sel_2],
             con_weight = pen_info$weight[sel_2],
             con_target = pen_info$target[sel_2],
             con_set = pen_info$set[sel_2])
      })
    } else {
      # 1b. select the rows of the parameter table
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
            rows_1 <- lav_penalty_keyword_rows(name,
                                               lavpartable = lavpartable)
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

      # the weights and the targets: one per selected parameter
      nsel <- length(free_idx)
      if (!length(term$weight) %in% c(1L, nsel)) {
        lav_msg_stop(gettextf(
          "penalty term %1$s: the number of weights (%2$s) is not equal to
           the number of selected parameters (%3$s).",
          k, length(term$weight), nsel))
      }
      if (!length(term$target) %in% c(1L, nsel)) {
        lav_msg_stop(gettextf(
          "penalty term %1$s: the number of target values (%2$s) is not
           equal to the number of selected parameters (%3$s).",
          k, length(term$target), nsel))
      }
      # the sets (only used for the group lasso)
      set <- rep("default", nsel)
      if (!anyNA(term$set)) {
        if (length(term$set) == 1L && term$set %in% c("lhs", "rhs")) {
          set <- lavpartable[[term$set]][match(free_idx, lavpartable$free)]
        } else if (length(term$set) == nsel) {
          set <- term$set
        } else {
          lav_msg_stop(gettextf(
            "penalty term %1$s: the number of set labels (%2$s) is not equal
             to the number of selected parameters (%3$s).",
            k, length(term$set), nsel))
        }
      }
      sub_terms <- list(list(
        type = term$type, free_idx = free_idx,
        weight = rep(term$weight, length.out = nsel),
        target = rep(term$target, length.out = nsel),
        set = set
      ))
    }

    for (sub in sub_terms) {
      free_idx <- sub$free_idx
      weight <- sub$weight
      target <- sub$target
      set <- sub$set
      if (is.null(set)) {
        set <- rep("default", length(free_idx))
      }

      # the adaptive lasso: the initial estimates are computed for the
      # model where the alasso terms are replaced by ridge terms (with
      # lambda = init_lambda), or are removed (init_lambda = 0)
      alasso_init <- FALSE
      if (sub$type == "alasso" && isTRUE(lavoptions$.pen_alasso_init)) {
        if (term$init_lambda == 0) {
          next
        }
        alasso_init <- TRUE
        sub$type <- "ridge"
      }

      # a user-supplied penalty function?
      fun <- NULL
      if (!sub$type %in% lav_penalty_types()) {
        fun <- pen_fun[[sub$type]]
        if (is.null(fun)) {
          lav_msg_stop(gettextf(
            "unknown penalty type %1$s (used in a pen() modifier in the
             model syntax); the available types are %2$s (a user-supplied
             penalty function must be added to the pen_fun element of the
             estimator argument, eg pen_fun = list(%3$s = function(u)
             ...)).", dQuote(sub$type),
            lav_msg_view(c(lav_penalty_types(), names(pen_fun)),
                         log_sep = "and"), sub$type))
        }
      }

      # 2. lambda and n_scaled: if they are not specified (only possible
      #    for the parameters with a pen() modifier), the defaults depend
      #    on the type
      lambda <- term$lambda
      if (alasso_init) {
        lambda <- term$init_lambda
      }
      if (is.na(lambda)) {
        if (sub$type == "log") {
          lambda <- 1
        } else {
          lav_msg_stop(gettextf(
            "the model syntax contains parameters with a pen() modifier
             (type = %1$s), but the value of lambda is missing; use
             estimator = list(\"ML\", penalty = list(lambda = <value>)),
             or (for a group of parameters) penalty = list(group = %2$s,
             lambda = <value>).", dQuote(sub$type), dQuote(term$group)))
        }
      }
      n_scaled <- term$n_scaled
      if (is.na(n_scaled)) {
        n_scaled <- (sub$type == "log")
      }
      if (sub$type == "log" && any(target != 0) &&
          length(sub$con_idx) == 0L) {
        lav_msg_stop(gettext(
          "a target is not available for a penalty with type = \"log\"."))
      }

      # 3. a parameter is penalized only once: remove the duplicates (same
      #    number in the free column), and the parameters that are identical
      #    by construction (a == b)
      keep <- !duplicated(free_idx)
      free_idx <- free_idx[keep]
      weight <- weight[keep]
      target <- target[keep]
      set <- set[keep]
      same <- lav_penalty_same_par(free_idx, lavmodel = lavmodel)
      keep <- same == seq_along(free_idx)
      free_idx <- free_idx[keep]
      weight <- weight[keep]
      target <- target[keep]
      set <- set[keep]

      # the penalized parameters in a standardized metric (std): the
      # penalty is rho(s * u), where the scale factor s is a ratio of
      # (model-implied) standard deviations; see lav_penalty_std_refs()
      std <- if (is.null(term$std)) "none" else term$std
      sref <- NULL
      if (std != "none") {
        if (sub$type %in% c("log", "grlasso", "cappedl1")) {
          lav_msg_stop(gettextf(
            "std = %1$s is not available for a penalty of type %2$s.",
            dQuote(std), dQuote(sub$type)))
        }
        if (length(sub$con_idx) > 0L) {
          lav_msg_stop(gettextf(
            "std = %s is not available for penalized equalities (the =p=
             operator).", dQuote(std)))
        }
        if (any(target != 0)) {
          lav_msg_stop(gettextf(
            "std = %s is only available if the target of the penalized
             parameters is zero.", dQuote(std)))
        }
        sref <- lav_penalty_std_refs(free_idx, std = std,
                                     lavmodel = lavmodel,
                                     lavpartable = lavpartable)
      }

      # the adaptive lasso: divide the weights by |u_init|^power
      if (sub$type == "alasso" && !is.null(lavoptions$.pen_alasso) &&
          length(lavoptions$.pen_alasso) == npar) {
        x_init <- lavoptions$.pen_alasso
        u_init <- abs(x_init[free_idx] - target)
        if (!is.null(sref)) {
          u_init <- u_init * lav_penalty_std_scale(
            sref, vars = lav_penalty_std_vars(lavmodel, x = x_init))
        }
        weight <- weight / pmax(u_init, 1e-08)^term$power
        if (length(sub$con_idx) > 0L) {
          u_init <- abs(con_fun(x_init)[sub$con_idx] - sub$con_target)
          sub$con_weight <- sub$con_weight /
            pmax(u_init, 1e-08)^term$power
        }
      }

      mult <- 0.5 * lambda
      if (n_scaled) {
        mult <- mult / ntotal
      }
      # a kink at zero: kink is the right derivative of rho(u) at zero
      alpha <- if (is.null(term$alpha)) 0.5 else term$alpha
      gamma <- if (is.null(term$gamma)) NA_real_ else term$gamma
      if (is.na(gamma)) {
        gamma <- lav_penalty_gamma_default(sub$type)
      } else if (gamma <= lav_penalty_gamma_lower(sub$type)) {
        lav_msg_stop(gettextf(
          "gamma = %1$s is too small for a penalty of type %2$s (it must be
           larger than %3$s).", gamma, dQuote(sub$type),
          lav_penalty_gamma_lower(sub$type)))
      }
      if (sub$type == "cappedl1" && is.na(gamma)) {
        lav_msg_stop(gettext(
          "a penalty of type \"cappedl1\" needs a value for gamma (the cap:
           the penalty is min(|u|, gamma)), eg penalty = list(type =
           \"cappedl1\", gamma = 0.5, lambda = 0.1)."))
      }
      kink <- switch(sub$type, lasso = 1, enet = alpha, scad = 1, mcp = 1,
                     lsp = 1 / gamma, alasso = 1, grlasso = 1, cappedl1 = 1,
                     0)
      # a user-supplied function with a kink at zero
      if (!is.null(fun) && isTRUE(attr(fun, "kink"))) {
        kink <- lav_penalty_fun_kink(fun, name = sub$type)
      }
      # the group lasso: the number of the set of each quantity (the
      # parameters, followed by the penalized equalities)
      set_idx <- con_set_idx <- integer(0L)
      if (sub$type == "grlasso") {
        set_all <- c(set, sub$con_set)
        set_idx <- match(set, unique(set_all))
        con_set_idx <- match(sub$con_set, unique(set_all))
      }
      if (kink > 0 && length(sub$con_idx) > 0L && is.null(con_jac)) {
        lav_msg_stop(gettextf(
          "a penalty of type %s is only available for penalized equalities
           (the =p= operator) that are linear in the parameters.",
          dQuote(sub$type)))
      }
      # refit (see lav_penalty_refit()): the quantities that were held are
      # held (a very large threshold), and the others are not penalized
      refit <- FALSE
      con_weight <- sub$con_weight
      if (kink > 0 && !is.null(lavoptions$.pen_refit)) {
        refit <- TRUE
        weight <- as.numeric(free_idx %in% lavoptions$.pen_refit$par)
        con_weight <- as.numeric(sub$con_idx %in% lavoptions$.pen_refit$con)
        mult <- 1e+08
        sub$con_weight <- con_weight
      }
      terms[[length(terms) + 1L]] <- list(
        type = sub$type, fun = fun, alpha = alpha, kink = kink,
        # (lam: the value of lambda on the scale of the discrepancy
        # function; this is the lambda in the definition of scad and mcp)
        gamma = gamma, lam = 2 * mult, refit = refit,
        std = std, sref = sref,
        set_idx = set_idx, con_set_idx = con_set_idx,
        idx = free_idx, weight = weight, target = target,
        lambda = lambda, n_scaled = n_scaled, mult = mult,
        group = term$group,
        con_idx = if (is.null(sub$con_idx)) integer(0L) else sub$con_idx,
        con_weight = sub$con_weight, con_target = sub$con_target
      )
    }
  }
  if (length(terms) == 0L) {
    return(NULL)
  }

  # (the model is needed to compute the scale factors: std)
  std_flag <- any(vapply(terms, function(term) !is.null(term$sref),
                         logical(1L)))
  list(terms = terms, npar = npar, con_fun = con_fun, con_jac = con_jac,
       std_model = if (std_flag) lavmodel else NULL)
}

# ---------------------------------------------------------------------------
# penalized parameters in a standardized metric (the std element of a term)
#
# the penalty for a parameter is rho(s * u), where s is the factor that
# turns the parameter into its standardized version: a ratio of standard
# deviations, which are functions of all the parameters:
#     y ~ x    : sd(x) / sd(y)
#     f =~ y   : sd(f) / sd(y)
#     a ~~ a   : 1 / var(a)
#     a ~~ b   : 1 / (sd(a) * sd(b)), using the diagonal elements of psi (or
#                theta): the correlation of the (residual) terms
#     y ~ 1    : 1 / sd(y)
# std = "std.lv": only the latent variables are standardized (the standard
# deviation of an observed variable is replaced by 1); std = "std.all": all
# the variables are standardized; the variances are the model-implied
# (total) variances; the result is the parameter as it is shown in the
# standardized solution (standardizedSolution(), with type = "std.lv" or
# "std.all")
#
# why: a penalty on a parameter that depends on the scale of a latent
# variable (a regression where the latent variable is the outcome, or a
# covariance) can be escaped if this scale is set by a marker indicator:
# the latent variable shrinks (and its other loadings grow), so that the
# parameter (and the penalty) goes to zero, while only the marker indicator
# loses its relation with the latent variable; the penalized discrepancy
# function then has no minimum; the standardized parameters do not depend
# on the scale of the latent variables
#
# a parameter is zero if and only if its standardized version is zero, so
# the penalties with a kink at zero work as before: only the threshold
# (and the gradient) change
# ---------------------------------------------------------------------------

# the variables that define the scale factor of every parameter in
# free_idx: a list with the elements block, num and den (matrices with two
# columns: the positions of (at most) two variances in the numerator and in
# the denominator, in the vector of lav_penalty_std_vars(); 0: not used)
lav_penalty_std_refs <- function(free_idx = integer(0L), std = "std.lv",
                                 lavmodel = NULL, lavpartable = NULL) {
  if (lavmodel@representation != "LISREL" || lavmodel@conditional.x) {
    lav_msg_stop(gettextf(
      "std = %s (penalty terms) is not available if conditional.x = TRUE.",
      dQuote(std)))
  }
  nq <- length(free_idx)
  rows <- match(free_idx, lavpartable$free)
  block_values <- lav_pt_block_values(lavpartable)
  block <- match(lavpartable$block[rows], block_values)
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  num <- den <- matrix(0L, nq, 2L)
  for (j in seq_len(nq)) {
    r <- rows[j]
    op <- lavpartable$op[r]
    lhs <- lavpartable$lhs[r]
    rhs <- lavpartable$rhs[r]
    b <- block[j]
    mm_b <- mm_idx[[b]]
    mm_names <- names(lavmodel@GLIST)[mm_b]
    eta_names <- lavmodel@dimNames[[mm_b[mm_names == "psi"]]][[1L]]
    ov_names <- lavmodel@dimNames[[mm_b[mm_names == "lambda"]]][[1L]]
    lv_names <- lav_pt_vnames(lavpartable, "lv", block = block_values[b])
    neta <- length(eta_names)
    nov <- length(ov_names)
    # the position of the variance of a variable in the vector of
    # variances of this block (see lav_penalty_std_vars()): the total
    # variances of eta, the total variances of the observed variables,
    # the diagonal of psi, the diagonal of theta; 0: not standardized
    # (an observed variable if std = "std.lv")
    ref <- function(name, residual = FALSE) {
      is_lv <- name %in% lv_names
      if (!is_lv && std == "std.lv") {
        0L
      } else if (name %in% eta_names) {
        match(name, eta_names) + if (residual) neta + nov else 0L
      } else {
        match(name, ov_names) + if (residual) 2L * neta + nov else neta
      }
    }
    if (op == "~") {
      num[j, 1L] <- ref(rhs)
      den[j, 1L] <- ref(lhs)
    } else if (op == "=~") {
      num[j, 1L] <- ref(lhs)
      den[j, 1L] <- ref(rhs)
    } else if (op == "~~" && lhs == rhs) {
      # a variance: divided by the total variance
      den[j, ] <- ref(lhs)
    } else if (op == "~~") {
      # a covariance: the correlation of the two (residual) terms, as in
      # the standardized solution
      den[j, 1L] <- ref(lhs, residual = TRUE)
      den[j, 2L] <- ref(rhs, residual = TRUE)
    } else if (op == "~1") {
      den[j, 1L] <- ref(lhs)
    } else {
      lav_msg_stop(gettextf(
        "std = %1$s (penalty terms) is only available for regressions,
         loadings, (co)variances and intercepts; not for a parameter with
         operator %2$s.", dQuote(std), dQuote(op)))
    }
  }
  if (anyNA(num) || anyNA(den)) {
    lav_msg_stop(gettextf(
      "std = %s (penalty terms): could not find the variables of a
       penalized parameter in the model matrices.", dQuote(std)))
  }
  list(block = block, num = num, den = den)
}

# the variances that are needed for the scale factors, per block: the
# model-implied (total) variances of eta (the latent variables, and the
# observed variables that are part of eta), those of the observed
# variables, the diagonal of psi and the diagonal of theta
lav_penalty_std_vars <- function(lavmodel = NULL, x = NULL) {
  glist <- lav_model_x2glist(lavmodel, x = x)
  veta <- lav_model_veta(lavmodel, glist = glist)
  sigma <- lav_model_sigma(lavmodel, glist = glist, delta = FALSE)
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  lapply(seq_along(veta), function(b) {
    mlist <- glist[mm_idx[[b]]]
    c(diag(veta[[b]]), diag(sigma[[b]]), diag(mlist$psi),
      diag(mlist$theta))
  })
}

# the scale factors of the parameters of a term (NA if a variance is not
# positive)
lav_penalty_std_scale <- function(sref = NULL, vars = NULL) {
  nq <- length(sref$block)
  s <- rep(1, nq)
  for (j in seq_len(nq)) {
    b <- sref$block[j]
    v_num <- vars[[b]][sref$num[j, ]]
    v_den <- vars[[b]][sref$den[j, ]]
    v <- prod(v_num) / prod(v_den)
    s[j] <- if (is.finite(v) && v > 0 && all(c(v_num, v_den) > 0)) {
      sqrt(v)
    } else {
      NA_real_
    }
  }
  s
}

# the scale factors of all the terms (a list with an element per term;
# NULL for a term without std); NULL if no term uses std
lav_penalty_std_all <- function(lavpenalty = NULL, x = NULL) {
  if (is.null(lavpenalty$std_model)) {
    return(NULL)
  }
  vars <- lav_penalty_std_vars(lavpenalty$std_model, x = x)
  lapply(lavpenalty$terms, function(term) {
    if (is.null(term$sref)) {
      NULL
    } else {
      lav_penalty_std_scale(term$sref, vars = vars)
    }
  })
}

# the part of the gradient of the penalty that is due to the scale
# factors: the gradient of sum_j coef_j * s_j(x), where coef is fixed
# (coef: a list with an element per term); central differences
lav_penalty_std_gradient <- function(lavpenalty = NULL, x = NULL,
                                     coef = NULL) {
  dx <- numeric(length(x))
  used <- which(vapply(coef, function(z) any(z != 0), logical(1L)))
  if (length(used) == 0L) {
    return(dx)
  }
  phi <- function(x_1) {
    vars <- lav_penalty_std_vars(lavpenalty$std_model, x = x_1)
    out <- 0
    for (k in used) {
      out <- out + sum(coef[[k]] * lav_penalty_std_scale(
        lavpenalty$terms[[k]]$sref, vars = vars))
    }
    out
  }
  for (i in seq_along(x)) {
    h <- 1e-05 * max(abs(x[i]), 0.1)
    x_1 <- x
    x_1[i] <- x[i] + h
    f_1 <- phi(x_1)
    x_1[i] <- x[i] - h
    f_2 <- phi(x_1)
    d <- (f_1 - f_2) / (2 * h)
    dx[i] <- if (is.finite(d)) d else 0
  }
  dx
}

# the shapes: rho(u), and its first and second derivative
#
# fun: a user-supplied penalty function (the type is then ignored)
#
# lasso, enet, scad, mcp and lsp: not differentiable at zero; the
# 'derivative' at zero is the one of the smooth part only (zero for the
# lasso); see lav_penalty_gradient() for the sign that is used at zero
#
# scad and mcp: lam * rho(u) is the penalty in its usual form
lav_penalty_rho <- function(u, type = "ridge", deriv = 0L, fun = NULL,
                            alpha = 0.5, gamma = NA_real_, lam = 1) {
  if (!is.null(fun)) {
    lav_penalty_rho_user(u, fun = fun, deriv = deriv)
  } else if (type == "ridge") {
    switch(deriv + 1L, u * u, 2 * u, rep(2, length(u)))
  } else if (type == "log") {
    switch(deriv + 1L, -log(u), -1 / u, 1 / (u * u))
  } else if (type == "lasso" || type == "alasso") {
    switch(deriv + 1L, abs(u), sign(u), numeric(length(u)))
  } else if (type == "enet") {
    switch(deriv + 1L,
      alpha * abs(u) + (1 - alpha) * u * u,
      alpha * sign(u) + 2 * (1 - alpha) * u,
      rep(2 * (1 - alpha), length(u)))
  } else if (type == "scad") {
    a <- abs(u)
    if (!is.finite(lam) || lam <= 0) {
      return(numeric(length(u)))
    }
    low <- a <= lam
    mid <- !low & a <= gamma * lam
    switch(deriv + 1L,
      ifelse(low, a, ifelse(mid,
        (2 * gamma * lam * a - a * a - lam * lam) / (2 * (gamma - 1) * lam),
        (gamma + 1) * lam / 2)),
      sign(u) * ifelse(low, 1, ifelse(mid,
        (gamma * lam - a) / ((gamma - 1) * lam), 0)),
      ifelse(mid, -1 / ((gamma - 1) * lam), 0))
  } else if (type == "mcp") {
    a <- abs(u)
    if (!is.finite(lam) || lam <= 0) {
      return(numeric(length(u)))
    }
    low <- a <= gamma * lam
    switch(deriv + 1L,
      ifelse(low, a - a * a / (2 * gamma * lam), gamma * lam / 2),
      sign(u) * ifelse(low, 1 - a / (gamma * lam), 0),
      ifelse(low, -1 / (gamma * lam), 0))
  } else if (type == "lsp") {
    a <- abs(u)
    switch(deriv + 1L, log1p(a / gamma), sign(u) / (gamma + a),
           -1 / ((gamma + a) * (gamma + a)))
  } else if (type == "cappedl1") {
    # (a second kink at |u| = gamma: see lav_penalty_cap_deriv())
    a <- abs(u)
    switch(deriv + 1L, pmin(a, gamma), sign(u) * (a <= gamma),
           numeric(length(u)))
  }
}

# the capped L1 penalty: the derivative of rho(u) for the quantities that
# are (exactly) on the cap (|u| = gamma); out: is the quantity in the outer
# region (|u| >= gamma, derivative zero), or in the inner region (|u| <=
# gamma, derivative sign(u)); see kink_loop() in lav_model_est()
lav_penalty_cap_deriv <- function(du, u, gamma = NA_real_, out = NULL) {
  if (is.null(out)) {
    return(du)
  }
  cap_idx <- which(abs(abs(u) - gamma) <= 1e-10 * max(1, gamma))
  du[cap_idx] <- sign(u[cap_idx]) * !out[cap_idx]
  du
}

# a user-supplied penalty function: rho(u), and its first and second
# derivative
#
# if the function has an argument deriv, it provides the derivatives itself;
# otherwise, they are computed numerically (central differences, with an
# error of order h^4); the complex-step method is not used: many functions
# (abs(), comparisons, ifelse(), ...) do not work (or silently give the
# wrong result) for complex numbers
#
# the step is proportional to |u| (with a lower bound, for values close to
# zero); if a numerical derivative is not finite (u is very close to the
# border of the domain of the function, and u +/- 2h is outside the
# domain), we try again without the lower bound
lav_penalty_rho_user <- function(u, fun = NULL, deriv = 0L) {
  if (length(u) == 0L) {
    return(numeric(0L))
  }
  eval_fun <- function(u_1, ...) {
    out <- suppressWarnings(fun(u_1, ...))
    if (!is.numeric(out) || length(out) != length(u_1)) {
      lav_msg_stop(gettextf(
        "a user-supplied penalty function (pen_fun) must return a numeric
         vector with the same length as its first argument (%1$s values
         were expected, but the result has length %2$s).",
        length(u_1), length(out)))
    }
    as.numeric(out)
  }
  if ("deriv" %in% names(formals(fun))) {
    return(eval_fun(u, deriv = deriv))
  }
  if (deriv == 0L) {
    return(eval_fun(u))
  }
  if (isTRUE(attr(fun, "kink"))) {
    return(lav_penalty_rho_user_kink(u, eval_fun = eval_fun, deriv = deriv))
  }
  num_deriv <- function(h) {
    if (deriv == 1L) {
      (-eval_fun(u + 2 * h) + 8 * eval_fun(u + h) -
        8 * eval_fun(u - h) + eval_fun(u - 2 * h)) / (12 * h)
    } else {
      (-eval_fun(u + 2 * h) + 16 * eval_fun(u + h) - 30 * eval_fun(u) +
        16 * eval_fun(u - h) - eval_fun(u - 2 * h)) / (12 * h * h)
    }
  }
  h_0 <- if (deriv == 1L) 1e-04 else 1e-03
  h_min <- if (deriv == 1L) 1e-03 else 1e-02
  out <- num_deriv(h_0 * pmax(h_min, abs(u)))
  bad_idx <- which(!is.finite(out) & is.finite(u) & u != 0)
  if (length(bad_idx) > 0L) {
    out[bad_idx] <- num_deriv(h_0 * abs(u))[bad_idx]
  }
  out
}

# a user-supplied penalty function with a kink at zero: the numerical
# derivatives; close to zero (|u| < 2h), central differences would use
# values on the other side of the kink, and one-sided differences are used
# (away from zero); at zero, the derivatives are zero (see
# lav_penalty_gradient() for a quantity that has just been released)
lav_penalty_rho_user_kink <- function(u, eval_fun = NULL, deriv = 1L) {
  h_0 <- if (deriv == 1L) 1e-04 else 1e-03
  h_min <- if (deriv == 1L) 1e-03 else 1e-02
  h <- h_0 * pmax(h_min, abs(u))
  s <- sign(u)
  near <- abs(u) < 2.5 * h
  out <- numeric(length(u))
  far_idx <- which(!near)
  if (length(far_idx) > 0L) {
    u_1 <- u[far_idx]
    h_1 <- h[far_idx]
    out[far_idx] <- if (deriv == 1L) {
      (-eval_fun(u_1 + 2 * h_1) + 8 * eval_fun(u_1 + h_1) -
        8 * eval_fun(u_1 - h_1) + eval_fun(u_1 - 2 * h_1)) / (12 * h_1)
    } else {
      (-eval_fun(u_1 + 2 * h_1) + 16 * eval_fun(u_1 + h_1) -
        30 * eval_fun(u_1) + 16 * eval_fun(u_1 - h_1) -
        eval_fun(u_1 - 2 * h_1)) / (12 * h_1 * h_1)
    }
  }
  near_idx <- which(near & s != 0)
  if (length(near_idx) > 0L) {
    u_1 <- u[near_idx]
    h_1 <- h[near_idx] * s[near_idx]
    out[near_idx] <- if (deriv == 1L) {
      (-3 * eval_fun(u_1) + 4 * eval_fun(u_1 + h_1) -
        eval_fun(u_1 + 2 * h_1)) / (2 * h_1)
    } else {
      (2 * eval_fun(u_1) - 5 * eval_fun(u_1 + h_1) +
        4 * eval_fun(u_1 + 2 * h_1) - eval_fun(u_1 + 3 * h_1)) / (h_1 * h_1)
    }
  }
  out
}

# the values of the penalized equalities (lhs - rhs), and their jacobian
lav_penalty_con_jac <- function(lavpenalty = NULL, x = NULL) {
  if (!is.null(lavpenalty$con_jac)) {
    return(lavpenalty$con_jac)
  }
  lav_func_jacobian_complex(func = lavpenalty$con_fun, x = x)
}

# the value of the penalty (on the scale of fx: 0.5 * F); x is the vector of
# free parameters (in the metric of the model)
#
# by_term = TRUE: return the value of each term
lav_penalty_value <- function(lavpenalty = NULL, x = NULL, by_term = FALSE) {
  out <- numeric(length(lavpenalty$terms))
  con_val <- NULL
  s_all <- lav_penalty_std_all(lavpenalty, x = x)
  for (k in seq_along(lavpenalty$terms)) {
    term <- lavpenalty$terms[[k]]
    # u: the parameters, followed by the penalized equalities
    u <- x[term$idx] - term$target
    # (a standardized metric: the penalty is rho(s * u); a variance that
    # is not positive: the penalty is infinite)
    if (!is.null(term$sref)) {
      if (anyNA(s_all[[k]])) {
        out[k] <- Inf
        next
      }
      u <- u * s_all[[k]]
    }
    weight <- term$weight
    if (length(term$con_idx) > 0L) {
      if (is.null(con_val)) {
        con_val <- lavpenalty$con_fun(x)
      }
      u <- c(u, con_val[term$con_idx] - term$con_target)
      weight <- c(weight, term$con_weight)
    }
    active <- weight > 0
    if (!any(active)) {
      next
    }
    if (term$type == "grlasso") {
      out[k] <- term$mult * lav_penalty_grlasso(
        u, weight = weight, set = c(term$set_idx, term$con_set_idx))
      next
    }
    if (term$type == "log" && (anyNA(u[active]) || any(u[active] <= 0))) {
      out[k] <- Inf
    } else {
      val <- (weight * lav_penalty_rho(u, term$type, fun = term$fun,
                                       alpha = term$alpha, gamma = term$gamma,
                        lam = term$lam))[active]
      # (a user-supplied function: u is outside the domain of the function)
      out[k] <- if (all(is.finite(val))) term$mult * sum(val) else Inf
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
  con_val <- con_jac <- NULL
  # a standardized metric (std): the penalty is rho(s * u), and its
  # gradient has two parts: rho'(s u) * s for the parameter itself, and
  # rho'(s u) * u times the gradient of s (which depends on all the
  # parameters); std_coef collects rho'(s u) * u for the second part
  s_all <- lav_penalty_std_all(lavpenalty, x = x)
  std_coef <- vector("list", length(lavpenalty$terms))
  k <- 0L
  for (term in lavpenalty$terms) {
    k <- k + 1L
    if (!is.null(term$sref)) {
      s <- s_all[[k]]
      std_coef[[k]] <- numeric(length(term$idx))
      if (anyNA(s)) {
        next
      }
      active <- term$weight > 0
      u <- x[term$idx] - term$target
      rho_1 <- lav_penalty_rho(s * u, term$type, deriv = 1L, fun = term$fun,
                               alpha = term$alpha, gamma = term$gamma,
                               lam = term$lam)
      du <- numeric(length(u))
      du[active] <- (term$mult * term$weight * rho_1)[active]
      if (isTRUE(term$kink > 0) && !is.null(lavpenalty$sgn)) {
        zero_idx <- which(active & abs(u) <= 1e-12)
        du[zero_idx] <- term$mult * term$weight[zero_idx] * term$kink *
          lavpenalty$sgn[term$idx[zero_idx]]
      }
      du[!is.finite(du)] <- 0
      dx[term$idx] <- dx[term$idx] + du * s
      std_coef[[k]] <- du * u
      next
    }
    if (term$type == "grlasso") {
      # the group lasso: all the quantities of the term together
      u <- x[term$idx] - term$target
      jac <- NULL
      if (length(term$con_idx) > 0L) {
        if (is.null(con_val)) {
          con_val <- lavpenalty$con_fun(x)
          con_jac <- lav_penalty_con_jac(lavpenalty, x = x)
        }
        u <- c(u, con_val[term$con_idx] - term$con_target)
        jac <- con_jac[term$con_idx, , drop = FALSE]
      }
      du <- term$mult * lav_penalty_grlasso(
        u, weight = c(term$weight, term$con_weight),
        set = c(term$set_idx, term$con_set_idx), deriv = 1L)
      n_idx <- length(term$idx)
      dx[term$idx] <- dx[term$idx] + du[seq_len(n_idx)]
      if (!is.null(jac)) {
        dx <- dx + as.numeric(crossprod(jac, du[n_idx + seq_len(nrow(jac))]))
      }
      next
    }
    if (length(term$idx) > 0L) {
      active <- term$weight > 0
      u <- x[term$idx] - term$target
      dx_term <- numeric(length(u))
      rho_1 <- lav_penalty_rho(u, term$type, deriv = 1L, fun = term$fun,
                               alpha = term$alpha, gamma = term$gamma,
                               lam = term$lam)
      if (term$type == "cappedl1") {
        rho_1 <- lav_penalty_cap_deriv(rho_1, u = u, gamma = term$gamma,
                                       out = lavpenalty$cap_out[term$idx])
      }
      dx_term[active] <- (term$mult * term$weight * rho_1)[active]
      if (isTRUE(term$kink > 0) && !is.null(lavpenalty$sgn)) {
        # a kink at zero: a parameter that is (exactly) at its target is
        # either held (sign 0: no contribution), or it has just been
        # released (sign -1/+1): use the derivative on that side
        zero_idx <- which(active & abs(u) <= 1e-12)
        dx_term[zero_idx] <- term$mult * term$weight[zero_idx] * term$kink *
          lavpenalty$sgn[term$idx[zero_idx]]
      }
      if (!is.null(term$fun)) {
        # (outside the domain of the function: the value is Inf)
        dx_term[!is.finite(dx_term)] <- 0
      }
      # (the same parameter may appear in several terms)
      dx[term$idx] <- dx[term$idx] + dx_term
    }
    if (length(term$con_idx) > 0L) {
      if (is.null(con_val)) {
        con_val <- lavpenalty$con_fun(x)
        con_jac <- lav_penalty_con_jac(lavpenalty, x = x)
      }
      active <- term$con_weight > 0
      u <- con_val[term$con_idx] - term$con_target
      du <- numeric(length(u))
      rho_1 <- lav_penalty_rho(u, term$type, deriv = 1L, fun = term$fun,
                               alpha = term$alpha, gamma = term$gamma,
                               lam = term$lam)
      if (term$type == "cappedl1") {
        rho_1 <- lav_penalty_cap_deriv(
          rho_1, u = u, gamma = term$gamma,
          out = lavpenalty$cap_out_con[term$con_idx])
      }
      du[active] <- (term$mult * term$con_weight * rho_1)[active]
      if (isTRUE(term$kink > 0) && !is.null(lavpenalty$sgn_con)) {
        zero_idx <- which(active & abs(u) <= 1e-12)
        du[zero_idx] <- term$mult * term$con_weight[zero_idx] * term$kink *
          lavpenalty$sgn_con[term$con_idx[zero_idx]]
      }
      if (!is.null(term$fun)) {
        du[!is.finite(du)] <- 0
      }
      dx <- dx + as.numeric(crossprod(
        con_jac[term$con_idx, , drop = FALSE], du))
    }
  }
  if (!is.null(s_all)) {
    dx <- dx + lav_penalty_std_gradient(lavpenalty, x = x,
      coef = lapply(std_coef, function(z) if (is.null(z)) 0 else z))
  }
  dx
}

# the hessian of the penalty (with respect to x); for the penalized
# equalities, the second derivatives of lhs - rhs are ignored (they are
# zero if the equalities are linear in the parameters)
lav_penalty_hessian <- function(lavpenalty = NULL, x = NULL) {
  hx <- matrix(0, length(x), length(x))
  con_val <- con_jac <- NULL
  for (term in lavpenalty$terms) {
    if (term$type == "grlasso") {
      u <- x[term$idx] - term$target
      jac <- matrix(0, length(term$idx), length(x))
      jac[cbind(seq_along(term$idx), term$idx)] <- 1
      if (length(term$con_idx) > 0L) {
        if (is.null(con_val)) {
          con_val <- lavpenalty$con_fun(x)
          con_jac <- lav_penalty_con_jac(lavpenalty, x = x)
        }
        u <- c(u, con_val[term$con_idx] - term$con_target)
        jac <- rbind(jac, con_jac[term$con_idx, , drop = FALSE])
      }
      d2u <- term$mult * lav_penalty_grlasso(
        u, weight = c(term$weight, term$con_weight),
        set = c(term$set_idx, term$con_set_idx), deriv = 2L)
      hx <- hx + crossprod(jac, d2u %*% jac)
      next
    }
    if (length(term$idx) > 0L) {
      active <- term$weight > 0
      u <- x[term$idx] - term$target
      # (a standardized metric: rho''(s u) * s^2; the derivatives of the
      # scale factors are ignored)
      s <- rep(1, length(u))
      if (!is.null(term$sref)) {
        s <- lav_penalty_std_scale(term$sref, vars = lav_penalty_std_vars(
          lavpenalty$std_model, x = x))
        s[is.na(s)] <- 0
      }
      hx_term <- numeric(length(u))
      hx_term[active] <- (term$mult * term$weight * s * s *
        lav_penalty_rho(s * u, term$type, deriv = 2L, fun = term$fun,
                        alpha = term$alpha, gamma = term$gamma,
                        lam = term$lam))[active]
      d_idx <- cbind(term$idx, term$idx)
      hx[d_idx] <- hx[d_idx] + hx_term
    }
    if (length(term$con_idx) > 0L) {
      if (is.null(con_val)) {
        con_val <- lavpenalty$con_fun(x)
        con_jac <- lav_penalty_con_jac(lavpenalty, x = x)
      }
      active <- term$con_weight > 0
      u <- con_val[term$con_idx] - term$con_target
      d2u <- numeric(length(u))
      d2u[active] <- (term$mult * term$con_weight *
        lav_penalty_rho(u, term$type, deriv = 2L, fun = term$fun,
                        alpha = term$alpha, gamma = term$gamma,
                        lam = term$lam))[active]
      jac <- con_jac[term$con_idx, , drop = FALSE]
      hx <- hx + crossprod(jac, d2u * jac)
    }
  }
  hx
}

# the group lasso: sum over the sets of sqrt(n) * sqrt(sum_j (w_j u_j)^2),
# where n is the number of quantities in the set (with a positive weight);
# deriv = 0: the value; deriv = 1: the gradient (with respect to u);
# deriv = 2: the hessian; if all the quantities of a set are zero, the
# derivatives are zero (the set is held, see below)
lav_penalty_grlasso <- function(u, weight = NULL, set = NULL, deriv = 0L) {
  nq <- length(u)
  out <- switch(deriv + 1L, 0, numeric(nq), matrix(0, nq, nq))
  for (s in unique(set)) {
    m <- which(set == s & weight > 0)
    if (length(m) == 0L) {
      next
    }
    a <- weight[m] * u[m]
    nrm <- sqrt(sum(a * a))
    fac <- sqrt(length(m))
    if (deriv == 0L) {
      out <- out + fac * nrm
    } else if (nrm > 1e-12) {
      wa <- weight[m] * a
      if (deriv == 1L) {
        out[m] <- fac * wa / nrm
      } else {
        out[m, m] <- fac * (diag(weight[m]^2, length(m)) / nrm -
          tcrossprod(wa) / nrm^3)
      }
    }
  }
  out
}

# the adaptive lasso: the initial estimates; the model is fitted where the
# alasso terms are replaced by ridge terms (init_lambda > 0), or removed
# (init_lambda = 0: ML, if there are no other penalty terms); the result
# (the vector of free parameters) is stored in lavoptions$.pen_alasso (see
# lav_step11_estoptim()), and is used by lav_penalty_setup() for the weights
lav_penalty_alasso_init <- function(lavmodel = NULL, lavpartable = NULL,
                                    lavh1 = NULL, lavsamplestats = NULL,
                                    lavdata = NULL, lavoptions = NULL,
                                    lavcache = list()) {
  lavoptions$.pen_alasso_init <- TRUE
  x <- try(lav_model_est(
    lavmodel = lavmodel, lavpartable = lavpartable, lavh1 = lavh1,
    lavsamplestats = lavsamplestats, lavdata = lavdata,
    lavoptions = lavoptions, lavcache = lavcache
  ), silent = TRUE)
  if (inherits(x, "try-error") || !isTRUE(attr(x, "converged"))) {
    lav_msg_stop(gettext(
      "adaptive lasso (type = \"alasso\"): the model that provides the
       initial estimates did not converge; if the model is not identified
       without the penalty terms, use a ridge penalty for the initial
       estimates, by adding (for example) init_lambda = 0.01 to the penalty
       term."))
  }
  as.numeric(x)
}

# does the model have penalty terms of this type?
lav_penalty_has_type <- function(lavpenalty = NULL, type = "alasso") {
  any(vapply(lavpenalty$terms, function(term) term$type == type,
             logical(1L)))
}

# ---------------------------------------------------------------------------
# penalties with a kink at zero (lasso, enet)
#
# the penalized objective function is not differentiable where a penalized
# parameter equals its target; in lav_model_est(), these parameters are
# either 'held' (fixed at their target, using lower = upper bounds), or
# 'released' with a sign (a one-sided bound keeps them on that side of the
# target, where the penalty is smooth); the optimizer solves this smooth
# problem, and then
#  - a released parameter that ends on its bound is held, and
#  - a held parameter is released if the first-order condition
#        |gradient of the smooth part| <= mult * weight * kink
#    does not hold; its sign is the opposite of the sign of the gradient
# until nothing changes
#
# the same is done for the penalized equalities that are linear in the
# parameters (the penalized quantity is lhs - rhs - target), and for models
# with linear equality constraints; the optimizer then uses a vector where
# every penalized quantity is a single element (lav_penalty_kink_coord())
# ---------------------------------------------------------------------------

# the penalized quantities with a kink (u = a parameter minus its target, or
# lhs - rhs - target for a penalized equality); they are linear functions
# of the vector of free parameters: u = jac %*% x + const
#   - par: the position in the vector of free parameters (NA: an equality)
#   - con: the number of the penalized equality (NA: a parameter)
#   - target, thr (the threshold: mult * weight * kink, summed over the
#     terms), jac, const
# NULL if there are none
lav_penalty_kink_info <- function(lavpenalty = NULL) {
  par <- con <- grp <- integer(0L)
  target <- thr <- wq <- cap <- knot <- numeric(0L)
  # (sterm, spos: the term, and the position within this term, of a
  # parameter that is penalized in a standardized metric; 0 otherwise)
  sterm <- spos <- integer(0L)
  n_grp <- 0L
  k_term <- 0L
  for (term in lavpenalty$terms) {
    k_term <- k_term + 1L
    if (!isTRUE(term$kink > 0)) {
      next
    }
    if (term$type == "grlasso") {
      # the group lasso: a set is held if the norm of the gradient
      # (divided by the weights) is smaller than mult * sqrt(n); grp is
      # the number of the set, and wq is the weight within the set
      weight <- c(term$weight, term$con_weight)
      set <- c(term$set_idx, term$con_set_idx)
      keep <- weight > 0 & term$mult > 0
      set_n <- tabulate(set[keep], nbins = max(c(set, 0L)))
      n_idx <- length(term$idx)
      is_idx <- seq_along(weight) <= n_idx
      par <- c(par, c(term$idx, rep(NA_integer_, length(term$con_idx)))[keep])
      con <- c(con, c(rep(NA_integer_, n_idx), term$con_idx)[keep])
      target <- c(target, c(term$target, term$con_target)[keep])
      thr <- c(thr, term$mult * sqrt(set_n[set[keep]]))
      wq <- c(wq, weight[keep])
      cap <- c(cap, rep(Inf, sum(keep)))
      knot <- c(knot, rep(NA_real_, sum(keep)))
      sterm <- c(sterm, integer(sum(keep)))
      spos <- c(spos, integer(sum(keep)))
      grp <- c(grp, n_grp + set[keep])
      n_grp <- n_grp + length(set_n)
      next
    }
    # (the capped L1 penalty: a second kink at |u| = gamma)
    cap_term <- if (term$type == "cappedl1") term$gamma else Inf
    # the value beyond which the penalty is (almost) flat: this is the
    # scale of the random starting values (rstarts)
    knot_term <- switch(term$type, cappedl1 = term$gamma, lsp = term$gamma,
                        scad = term$gamma * term$lam,
                        mcp = term$gamma * term$lam, NA_real_)
    if (length(knot_term) != 1L || !is.finite(knot_term) ||
        knot_term <= 0) {
      knot_term <- NA_real_
    }
    thr_term <- term$mult * term$weight * term$kink
    keep <- thr_term > 0
    par <- c(par, term$idx[keep])
    con <- c(con, rep(NA_integer_, sum(keep)))
    target <- c(target, term$target[keep])
    thr <- c(thr, thr_term[keep])
    wq <- c(wq, rep(1, sum(keep)))
    cap <- c(cap, rep(cap_term, sum(keep)))
    knot <- c(knot, rep(knot_term, sum(keep)))
    sterm <- c(sterm, rep(if (is.null(term$sref)) 0L else k_term,
                          sum(keep)))
    spos <- c(spos, if (is.null(term$sref)) integer(sum(keep))
                    else which(keep))
    grp <- c(grp, integer(sum(keep)))
    if (length(term$con_idx) > 0L) {
      thr_term <- term$mult * term$con_weight * term$kink
      keep <- thr_term > 0
      par <- c(par, rep(NA_integer_, sum(keep)))
      con <- c(con, term$con_idx[keep])
      target <- c(target, term$con_target[keep])
      thr <- c(thr, thr_term[keep])
      wq <- c(wq, rep(1, sum(keep)))
      cap <- c(cap, rep(cap_term, sum(keep)))
      knot <- c(knot, rep(knot_term, sum(keep)))
      sterm <- c(sterm, integer(sum(keep)))
      spos <- c(spos, integer(sum(keep)))
      grp <- c(grp, integer(sum(keep)))
    }
  }
  if (length(thr) == 0L) {
    return(NULL)
  }
  id <- ifelse(is.na(par), -con, par)
  first <- !duplicated(id)
  pos <- match(id, id[first])
  if (any(target != target[first][pos])) {
    lav_msg_stop(gettext(
      "a parameter (or a penalized equality) that is selected by two (or
       more) lasso or enet penalty terms must have the same target in all
       these terms."))
  }
  if (any(grp > 0L) &&
      any(duplicated(id) & (grp > 0L | grp[first][pos] > 0L))) {
    lav_msg_stop(gettext(
      "a parameter (or a penalized equality) with a group lasso penalty can
       not be part of another set, or of another lasso-type penalty
       term."))
  }
  if (any(is.finite(cap)) &&
      any(duplicated(id) & (is.finite(cap) | is.finite(cap[first][pos])))) {
    lav_msg_stop(gettext(
      "a parameter (or a penalized equality) with a capped L1 penalty can
       not be part of another lasso-type penalty term."))
  }
  if (any(sterm > 0L) &&
      any(duplicated(id) & (sterm > 0L | sterm[first][pos] > 0L))) {
    lav_msg_stop(gettext(
      "a parameter that is penalized in a standardized metric (std) can
       not be part of another lasso-type penalty term."))
  }
  sterm <- sterm[first]
  spos <- spos[first]
  par <- par[first]
  con <- con[first]
  target <- target[first]
  cap <- cap[first]
  knot <- knot[first]
  thr <- as.numeric(tapply(thr, pos, sum))
  wq <- wq[first]
  grp <- grp[first]
  npar <- lavpenalty$npar
  jac <- matrix(0, length(par), npar)
  const <- -target
  is_par <- !is.na(par)
  jac[cbind(which(is_par), par[is_par])] <- 1
  if (any(!is_par)) {
    if (is.null(lavpenalty$con_jac)) {
      lav_msg_stop(gettext(
        "lasso (and enet) penalty terms are only available for penalized
         equalities (the =p= operator) that are linear in the
         parameters."))
    }
    con_jac <- lavpenalty$con_jac[con[!is_par], , drop = FALSE]
    x_0 <- seq_len(npar) / (npar + 1)
    con_0 <- lavpenalty$con_fun(x_0)[con[!is_par]] -
      as.numeric(con_jac %*% x_0)
    jac[!is_par, ] <- con_jac
    const[!is_par] <- con_0 - target[!is_par]
  }
  list(par = par, con = con, target = target, thr = thr, jac = jac,
       const = const, grp = grp, wq = wq, cap = cap, knot = knot,
       sterm = sterm, spos = spos)
}

# the thresholds at x: for a parameter that is penalized in a standardized
# metric, the threshold is multiplied by its scale factor (which depends on
# all the parameters)
lav_penalty_kink_thr <- function(lavpenalty = NULL, kink = NULL, x = NULL) {
  thr <- kink$thr
  if (is.null(kink$sterm) || !any(kink$sterm > 0L)) {
    return(thr)
  }
  s_all <- lav_penalty_std_all(lavpenalty, x = x)
  for (k in unique(kink$sterm[kink$sterm > 0L])) {
    q <- which(kink$sterm == k)
    s <- s_all[[k]][kink$spos[q]]
    s[is.na(s)] <- 1
    thr[q] <- thr[q] * s
  }
  thr
}

# the coordinates of the optimizer: every penalized quantity with a kink
# must be an element of the vector that is seen by the optimizer
#
# the usual vector is p, with x = k %*% p + k0 (x: the free parameters; k
# is the identity matrix if there are no (general) linear equality
# constraints), and the penalized quantities are u = b %*% p + b0, with
# b = jac %*% k
#   - 'direct': u is a single element of p (minus its target), and this
#     element is not involved in any other penalized quantity: nothing to do
#   - otherwise ('mixed'): let J be the elements of p that are involved in
#     the mixed quantities; these elements are replaced by z = (u, v), where
#     v = c %*% p[J], and the rows of c are a basis for the null space of
#     b[, J]; this needs the rows of b to be linearly independent
# the result: zidx (the positions of the quantities in the new vector), and
# (if there are mixed quantities) the new k and k0 (x = k %*% z + k0), and
# kinv (z = kinv %*% (x - k0))
lav_penalty_kink_coord <- function(kink = NULL, k = NULL, k0 = NULL) {
  npar <- ncol(kink$jac)
  if (is.null(k) || ncol(k) == 0L) {
    k <- diag(npar)
    k0 <- numeric(npar)
  }
  k <- unclass(as.matrix(k))
  k0 <- as.numeric(k0)
  b <- kink$jac %*% k
  b0 <- as.numeric(kink$jac %*% k0) + kink$const
  nq <- nrow(b)
  nz <- abs(b) > 1e-10 * max(abs(b))
  direct <- logical(nq)
  zidx <- integer(nq)
  n_col <- colSums(nz)
  for (i in seq_len(nq)) {
    j <- which(nz[i, ])
    if (length(j) == 1L && n_col[j] == 1L && b[i, j] == 1 &&
        !is.na(kink$par[i])) {
      direct[i] <- TRUE
      zidx[i] <- j
    }
  }
  if (all(direct)) {
    return(list(zidx = zidx, direct = direct, mix = FALSE,
                mix_idx = integer(0L)))
  }
  mix_idx <- which(colSums(nz[!direct, , drop = FALSE]) > 0)
  n_mix <- sum(!direct)
  b_mix <- b[!direct, mix_idx, drop = FALSE]
  b_qr <- qr(t(b_mix))
  if (b_qr$rank < n_mix) {
    lav_msg_stop(gettext(
      "the parameters and the penalized equalities with a lasso (or enet)
       penalty are not linearly independent (taking the equality
       constraints into account): one of them is implied by the others
       (for example, a =p= b, b =p= c and a =p= c), or it is fixed by the
       equality constraints."))
  }
  c_mix <- t(qr.Q(b_qr, complete = TRUE)[, n_mix +
    seq_len(length(mix_idx) - n_mix), drop = FALSE])
  m <- diag(ncol(k))
  m[mix_idx, mix_idx] <- rbind(b_mix, c_mix)
  z0 <- numeric(ncol(k))
  z0[mix_idx[seq_len(n_mix)]] <- b0[!direct]
  zidx[!direct] <- mix_idx[seq_len(n_mix)]
  k_new <- k %*% solve(m)
  list(zidx = zidx, direct = direct, mix = TRUE, mix_idx = mix_idx,
       k = k_new, k0 = k0 - as.numeric(k_new %*% z0), kinv = m %*% t(k))
}

# lasso/enet: is the algorithm available for this model/these options?
#
# if lavpenalty (and lavpartable) is provided, the coordinates are checked
# too: the penalized quantities must be linearly independent, and the
# parameters that are involved in a transformation can not have bounds
lav_penalty_kink_check <- function(lavmodel = NULL, lavoptions = NULL,
                                   lavpenalty = NULL, lavpartable = NULL) {
  if (length(lavmodel@ceq.nonlinear.idx) > 0L ||
      (length(lavmodel@ceq.linear.idx) > 0L && !lavmodel@eq.constraints &&
       !lavmodel@ceq.simple.only) ||
      !(lavmodel@cin.simple.only ||
        (length(lavmodel@cin.linear.idx) == 0L &&
         length(lavmodel@cin.nonlinear.idx) == 0L))) {
    lav_msg_stop(gettext(
      "lasso (and enet) penalty terms are not (yet) available for models
       with nonlinear equality constraints or (general) inequality
       constraints, or for models that combine linear equality constraints
       with bounds."))
  }
  if (!is.null(lavoptions$optim.method) &&
      !toupper(lavoptions$optim.method) %in% c("NLMINB", "NLMINB1")) {
    lav_msg_stop(gettext(
      "lasso (and enet) penalty terms need optim_method = \"nlminb\"."))
  }
  if (!(is.null(lavoptions$optim.gradient) ||
        isTRUE(lavoptions$optim.gradient) ||
        (is.character(lavoptions$optim.gradient) &&
         lavoptions$optim.gradient %in% c("analytic", "analytical")))) {
    lav_msg_stop(gettext(
      "lasso (and enet) penalty terms need the analytic gradient."))
  }
  if (is.null(lavpenalty)) {
    return(invisible(NULL))
  }
  kink <- lav_penalty_kink_info(lavpenalty)
  if (is.null(kink)) {
    return(invisible(NULL))
  }
  eq_flag <- lavmodel@eq.constraints
  kink_coord <- lav_penalty_kink_coord(
    kink,
    k = if (eq_flag) lavmodel@eq.constraints.K else NULL,
    k0 = if (eq_flag) lavmodel@eq.constraints.k0 else NULL
  )
  if (kink_coord$mix && !eq_flag && !is.null(lavpartable)) {
    rows <- match(kink_coord$mix_idx, lavpartable$free)
    if ((!is.null(lavpartable$lower) &&
         any(is.finite(lavpartable$lower[rows]))) ||
        (!is.null(lavpartable$upper) &&
         any(is.finite(lavpartable$upper[rows])))) {
      lav_msg_stop(gettext(
        "a parameter that is involved in a penalized equality with a lasso
         (or enet) penalty can not have (finite) bounds."))
    }
  }
  invisible(NULL)
}

# the rows of the constraint jacobian for the penalized quantities that are
# held (jac: one row per quantity, one column per free parameter), in the
# space of the information matrix (see lav_penalty_hessian_unco())
lav_penalty_held_jac <- function(jac = NULL, lavmodel = NULL,
                                 lavpartable = NULL) {
  if (!lavmodel@ceq.simple.only) {
    return(jac)
  }
  unco_id <- lavpartable$free[lavpartable$free > 0L]
  out <- matrix(0, nrow(jac), length(unco_id))
  first <- match(seq_len(ncol(jac)), unco_id)
  out[, first] <- jac
  out
}

# the number of penalized quantities that are held (parameters at their
# target, penalized equalities that hold); they are treated as fixed
# parameters/equality constraints: degrees of freedom, number of parameters
lav_penalty_nheld <- function(lavmodel = NULL) {
  length(attr(lavmodel@con.jac, "pen.idx"))
}

# refit a model with lasso/enet penalty terms: the penalized quantities that
# are held (parameters at their target, penalized equalities that hold)
# stay where they are, and the other quantities are no longer penalized by
# these terms (a 'relaxed' fit); the other penalty terms (ridge, log, ...)
# are not changed; the result is a fitted lavaan object, where the held
# quantities are treated as fixed parameters (or equality constraints)
lav_penalty_refit <- function(object = NULL) {
  if (is.null(object@optim$pen_kink)) {
    lav_msg_stop(gettext(
      "a refit is only available for models with lasso (or enet) penalty
       terms."))
  }
  lavoptions <- object@Options
  lavoptions$.pen_refit <- list(par = object@optim$pen_held,
                                con = object@optim$pen_held_con)
  lavoptions$.pen_warm <- TRUE
  lavoptions$start <- "default"
  lavpartable <- object@ParTable
  lavpartable$start <- lavpartable$est
  lavpartable$se <- NULL
  lavaan(
    slot_options = lavoptions, slot_par_table = lavpartable,
    slot_sample_stats = object@SampleStats, slot_data = object@Data,
    slot_cache = object@Cache, sloth1 = object@h1
  )
}

# the hessian of the penalty, with the dimensions of the (unit) information
# matrix: if the model has simple equality constraints (ceq.simple), the
# information matrix has one row/column per (non-collapsed) parameter, and
# the penalty is assigned to the first parameter of every set of equal
# parameters
lav_penalty_hessian_unco <- function(lavpenalty = NULL, lavmodel = NULL,
                                     x = NULL) {
  if (is.null(x)) {
    x <- lav_model_get_parameters(lavmodel, type = "free")
  }
  hx <- lav_penalty_hessian(lavpenalty, x = x)
  if (lavmodel@ceq.simple.only && nrow(lavmodel@ceq.simple.K) > 0L &&
      ncol(lavmodel@ceq.simple.K) == nrow(hx)) {
    rep_idx <- apply(lavmodel@ceq.simple.K, 2L,
                     function(col) which(col != 0)[1L])
    hx_unco <- matrix(0, nrow(lavmodel@ceq.simple.K),
                      nrow(lavmodel@ceq.simple.K))
    hx_unco[rep_idx, rep_idx] <- hx
    hx <- hx_unco
  }
  hx
}

# standard errors: take the penalty terms into account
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
# matrix, taking the equality constraints into account); for the penalized
# version, we only need to replace I^{-1} by A^{-1}: lav_model_vcov() stores
# D in lavoptions$.pen_hessian, and the lav_model_info*() functions add D to
# the information matrix just before it is inverted (see
# lav_penalty_info_add()); the (unpenalized) information matrix itself is
# never inverted: it may be singular, if the model is only identified by
# the penalty terms (for example, a ridge penalty on all the cross-loadings)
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
#
# note: if the information matrix is singular, the rank of the sandwich
# equals the rank of the meat: the covariance matrix is singular (but the
# bread is not)

# the hessian of the penalty that is added to the bread (D), or NULL if the
# standard errors do not take the penalty terms into account
lav_penalty_vcov_hessian <- function(lavmodel = NULL, lavpartable = NULL,
                                     lavsamplestats = NULL,
                                     lavoptions = NULL) {
  if (is.null(lavoptions$estimator.args$penalty)) {
    return(NULL)
  }
  pen_se <- lavoptions$estimator.args$pen_se
  if (is.null(pen_se) || pen_se == "none" || lavoptions$se == "bootstrap") {
    return(NULL)
  }
  lavpenalty <- lav_penalty_setup(
    lavmodel = lavmodel, lavpartable = lavpartable,
    lavsamplestats = lavsamplestats, lavoptions = lavoptions
  )
  if (is.null(lavpenalty)) {
    return(NULL)
  }
  hx <- lav_penalty_hessian_unco(lavpenalty, lavmodel = lavmodel)
  if (all(hx == 0)) {
    return(NULL)
  }
  if (!all(is.finite(hx))) {
    lav_msg_warn(gettext(
      "the hessian of the penalty terms is not finite; the standard errors
       do not take the penalty terms into account."))
    return(NULL)
  }
  hx
}

# add the hessian of the penalty to the (unit) information matrix, just
# before it is inverted; this is only done if lav_model_vcov() has stored
# the hessian in lavoptions$.pen_hessian
lav_penalty_info_add <- function(information = NULL, inverted = FALSE,
                                 pen_hessian = NULL) {
  if (!inverted || is.null(pen_hessian)) {
    return(information)
  }
  if (!identical(dim(pen_hessian), dim(information))) {
    lav_msg_stop(gettext(
      "internal error: the hessian of the penalty terms and the information
       matrix do not have the same dimensions."))
  }
  information + pen_hessian
}

# the covariance matrix (nvar_cov) that is computed by lav_model_vcov() if
# lavoptions$.pen_hessian is set, is already the penalized version
# A^{-1} B A^{-1}, with two exceptions, where it is the inverse of the bread
# (A^{-1}):
#   - se = "standard" (B = I): this is pen_se = "bread"; for pen_se =
#     "sandwich", we still need A^{-1} I A^{-1}
#   - se = "first.order" (B = the first-order information; the bread is
#     B + D): A^{-1} B A^{-1} (for both "bread" and "sandwich")
lav_penalty_nvcov <- function(nvar_cov = NULL, lavmodel = NULL,
                              lavsamplestats = NULL, lavdata = NULL,
                              lavoptions = NULL, lavimplied = NULL,
                              lavh1 = NULL, lavcache = NULL) {
  pen_se <- lavoptions$estimator.args$pen_se
  se <- lavoptions$se

  # the E.inv attribute is reused by the test statistics, but they are not
  # affected by the penalty terms: remove it (if E.inv is needed, the
  # inverse of the unpenalized information matrix is computed again)
  attr(nvar_cov, "E.inv") <- NULL

  meat <- NULL
  if (se == "standard" && pen_se == "sandwich") {
    meat <- lav_model_info(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      lavdata = lavdata, lavcache = lavcache, lavimplied = lavimplied,
      lavh1 = lavh1, lavoptions = lavoptions, extra = FALSE,
      augmented = FALSE, inverted = FALSE
    )
  } else if (se == "first.order") {
    meat <- lav_model_info_firstorder(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      lavdata = lavdata, lavcache = lavcache, lavimplied = lavimplied,
      lavh1 = lavh1, lavoptions = lavoptions, extra = FALSE,
      check_pd = FALSE, augmented = FALSE, inverted = FALSE
    )
  }
  if (is.null(meat)) {
    return(nvar_cov)
  }
  meat <- unclass(meat)
  attributes(meat) <- list(dim = dim(meat))

  nvar_attr <- attributes(nvar_cov)
  attributes(nvar_cov) <- list(dim = dim(nvar_cov))
  out <- nvar_cov %*% meat %*% nvar_cov
  out <- (out + t(out)) / 2
  for (name in setdiff(names(nvar_attr), c("dim", "dimnames"))) {
    attr(out, name) <- nvar_attr[[name]]
  }
  out
}


# ---------------------------------------------------------------------------
# the pen() modifier in the model syntax
#
#     y ~ pen()*x1 + pen(weight = 2)*x2 + pen(ridge, target = 1)*x3
#     f ~~ pen(log)*f
#     y ~ pen(group = a)*x1 + pen(group = b)*x2
#
# arguments: type ("ridge", "log", or the name of a user-supplied penalty
# function (see pen_fun); may be the first, unnamed, argument),
# weight (default 1), target (default 0), group (default: "default"); in a
# multiple group analysis, c() can be used to specify a value per group
#
# the parser keeps the arguments as text; in the parameter table, they are
# stored in the 'pen' column in a canonical form: an empty string (not
# penalized), or a call, eg pen(type = "log", weight = 2), where only the
# arguments that differ from the defaults are shown
#
# the value of lambda is not part of the model syntax: it is a tuning
# parameter, specified in the estimator list:
#
#     estimator = list("ML", penalty = list(lambda = 0.1))
#     estimator = list("ML", penalty = list(list(group = "a", lambda = 0.1),
#                                           list(group = "b", lambda = 1)))
#
# the parameters in a group share a single lambda (per parameter weights
# play the role of the penalty factors in glmnet)
# ---------------------------------------------------------------------------

# the arguments of pen()
lav_penalty_mod_names <- function() {
  c("type", "weight", "target", "group", "set")
}

# expand the arguments of a single pen() modifier (as text) to n canonical
# strings (n > 1: multiple groups)
lav_penalty_mod_expand <- function(mod_text = "", n = 1L, par_name = "") {
  mod_text <- paste(mod_text, collapse = "")
  mod_call <- try(str2lang(paste0("pen(", mod_text, ")")), silent = TRUE)
  if (inherits(mod_call, "try-error") || !is.call(mod_call)) {
    lav_msg_stop(gettextf(
      "invalid pen() modifier for %1$s: pen(%2$s)", par_name, mod_text))
  }
  args <- as.list(mod_call)[-1L]
  arg_names <- names(args)
  if (is.null(arg_names)) {
    arg_names <- character(length(args))
  }
  # the first argument may be the type (without a name)
  if (length(args) > 0L && arg_names[1L] == "") {
    arg_names[1L] <- "type"
  }
  arg_names <- gsub(".", "_", arg_names, fixed = TRUE)
  bad_idx <- which(!arg_names %in% lav_penalty_mod_names() |
                     duplicated(arg_names))
  if (length(bad_idx) > 0L) {
    lav_msg_stop(gettextf(
      "invalid pen() modifier for %1$s: pen(%2$s); the available arguments
       are: %3$s.", par_name, mod_text,
      lav_msg_view(lav_penalty_mod_names(), log_sep = "none")))
  }
  names(args) <- arg_names

  # a name, a string, or c() of names/strings
  as_text <- function(x) {
    if (is.call(x) && identical(x[[1L]], as.name("c"))) {
      return(unlist(lapply(as.list(x)[-1L], as_text)))
    }
    if (is.name(x) || is.character(x)) {
      return(as.character(x))
    }
    NA_character_
  }
  # a number (or an expression that results in numbers)
  as_num <- function(x) {
    out <- try(eval(x, envir = baseenv()), silent = TRUE)
    if (inherits(out, "try-error") || !is.numeric(out)) {
      return(NA_real_)
    }
    as.numeric(out)
  }
  out <- list(
    type   = if (is.null(args$type)) NA_character_ else
      tolower(as_text(args$type)),
    weight = if (is.null(args$weight)) 1 else as_num(args$weight),
    target = if (is.null(args$target)) 0 else as_num(args$target),
    group  = if (is.null(args$group)) "default" else as_text(args$group),
    set    = if (is.null(args$set)) "default" else as_text(args$set)
  )
  ok <- all(lengths(out) %in% c(1L, n)) &&
    (is.null(args$type) || all(lav_penalty_type_valid(out$type))) &&
    all(is.finite(out$weight)) && all(out$weight >= 0) &&
    all(is.finite(out$target)) &&
    !anyNA(out$group) && all(nchar(out$group) > 0L) &&
    !anyNA(out$set) && all(nchar(out$set) > 0L)
  if (!ok) {
    lav_msg_stop(gettextf(
      "invalid pen() modifier for %1$s: pen(%2$s); type must be \"ridge\",
       \"log\", \"lasso\", \"enet\", \"scad\", \"mcp\", \"lsp\", \"alasso\",
       \"grlasso\" or the name of a user-supplied penalty function, weight a
       non-negative number, target a number, and group a name; in a
       multiple group analysis, use c() to specify a value per group.",
      par_name, mod_text))
  }
  out <- lapply(out, rep, length.out = n)

  # canonical form
  vapply(seq_len(n), function(i) {
    txt <- character(0L)
    if (!is.na(out$type[i])) {
      txt <- c(txt, paste0("type = \"", out$type[i], "\""))
    }
    if (out$weight[i] != 1) {
      txt <- c(txt, paste0("weight = ", format(out$weight[i], digits = 15L)))
    }
    if (out$target[i] != 0) {
      txt <- c(txt, paste0("target = ", format(out$target[i], digits = 15L)))
    }
    if (out$group[i] != "default") {
      txt <- c(txt, paste0("group = \"", out$group[i], "\""))
    }
    if (out$set[i] != "default") {
      txt <- c(txt, paste0("set = \"", out$set[i], "\""))
    }
    paste0("pen(", paste(txt, collapse = ", "), ")")
  }, character(1L))
}

# parse the (canonical) strings in the pen column of the parameter table
lav_penalty_mod_parse <- function(pen = character(0L)) {
  out <- data.frame(
    type = rep(NA_character_, length(pen)), weight = rep(1, length(pen)),
    target = rep(0, length(pen)), group = rep("default", length(pen)),
    set = rep("default", length(pen)),
    stringsAsFactors = FALSE
  )
  for (i in seq_along(pen)) {
    mod_call <- try(str2lang(pen[i]), silent = TRUE)
    ok <- !inherits(mod_call, "try-error") && is.call(mod_call) &&
      identical(mod_call[[1L]], as.name("pen"))
    if (ok) {
      args <- as.list(mod_call)[-1L]
      ok <- length(args) == 0L ||
        (!is.null(names(args)) &&
         all(names(args) %in% lav_penalty_mod_names()) &&
         all(vapply(args, function(x) {
           (is.character(x) || is.numeric(x)) && length(x) == 1L
         }, logical(1L))))
    }
    if (ok) {
      for (name in names(args)) {
        out[[name]][i] <- args[[name]]
      }
      ok <- (is.na(out$type[i]) || lav_penalty_type_valid(out$type[i])) &&
        is.finite(out$weight[i]) && out$weight[i] >= 0 &&
        is.finite(out$target[i])
    }
    if (!ok) {
      lav_msg_stop(gettextf(
        "invalid entry in the pen column of the parameter table: %s; an
         entry is either empty, or a call like pen(), pen(weight = 2) or
         pen(type = \"log\").", dQuote(pen[i])))
    }
  }
  out
}

# the parameter table contains parameters with a pen() modifier: make sure
# that every group of these parameters has a penalty term in the options
# (if not: add a term without a type and without a value for lambda)
lav_penalty_options_partable <- function(lavoptions = NULL,
                                         lavpartable = NULL) {
  pen_rows <- lav_penalty_pen_rows(lavpartable)
  # (no estimation: nothing to do)
  if (length(pen_rows) == 0L || identical(lavoptions$optim.method, "none") ||
      identical(tolower(lavoptions$estimator), "none")) {
    return(lavoptions)
  }
  pen_info <- lav_penalty_mod_parse(lavpartable$pen[pen_rows])
  pen_fun <- lav_penalty_fun_check(lavoptions$estimator.args$pen_fun)
  penalty <- lav_penalty_check(lavoptions$estimator.args$penalty,
                               pen_fun = pen_fun)
  if (is.null(penalty)) {
    penalty <- list()
  }
  claimed <- unlist(lapply(penalty, "[[", "group"))
  for (group in setdiff(unique(pen_info$group), claimed)) {
    penalty <- c(penalty, lav_penalty_check(list(list(group = group))))
  }
  if (is.null(lavoptions$estimator.args)) {
    lavoptions$estimator.args <- list()
  }
  lavoptions$estimator.args$penalty <- penalty
  lav_penalty_check_options(lavoptions)
}

# the options: are penalty terms available for this setting?
lav_penalty_check_options <- function(opt = NULL) {
  if (is.null(opt$estimator.args$penalty)) {
    return(opt)
  }
  if (lav_options_estimatorgroup(tolower(opt$estimator)) != "ML" ||
      isTRUE(opt$.categorical) || isTRUE(opt$.multilevel) ||
      !is.null(opt$estimator.args$rbm_method)) {
    lav_msg_stop(gettext(
      "penalty terms are (for now) only available for estimator ML
       (or MLR, MLM, ...), in combination with continuous data and
       single-level models."))
  }
  if (opt$optim.method %in% c("gn", "em", "noniter")) {
    lav_msg_stop(gettextf(
      "penalty terms are not available if optim_method = %s; use
       optim_method = \"nlminb\" instead.", dQuote(opt$optim.method)))
  }
  # standard errors: how are the penalty terms taken into account?
  if (is.null(opt$estimator.args$pen_se)) {
    opt$estimator.args$pen_se <- "none"
  }
  pen_se <- opt$estimator.args$pen_se
  if (!is.character(pen_se) || length(pen_se) != 1L ||
      !tolower(pen_se) %in% c("sandwich", "bread", "none")) {
    lav_msg_stop(gettextf(
      "pen_se must be one of %s.",
      lav_msg_view(c("sandwich", "bread", "none"), log_sep = "or")))
  }
  opt$estimator.args$pen_se <- tolower(pen_se)
  opt
}

# a penalty term in the options refers to the parameters with a pen()
# modifier in the model syntax (with an explicit value for lambda), but
# there are no such parameters: warn
lav_penalty_check_partable <- function(lavoptions = NULL,
                                       lavpartable = NULL) {
  penalty <- lavoptions$estimator.args[["penalty"]]
  groups <- character(0L)
  if (!is.null(lavpartable$pen)) {
    pen_rows <- lav_penalty_pen_rows(lavpartable)
    groups <- unique(lav_penalty_mod_parse(lavpartable$pen[pen_rows])$group)
  }
  for (k in seq_along(penalty)) {
    term <- penalty[[k]]
    if (is.list(term) && !is.null(term$group) && !is.na(term$group) &&
        !is.null(term$lambda) && !is.na(term$lambda) &&
        !term$group %in% groups) {
      if (term$group == "default") {
        lav_msg_warn(gettextf(
          "penalty term %s does not select any parameters, and is ignored:
           use the par element (eg par = \"loadings\"), or add the pen()
           modifier to (free) parameters in the model syntax (eg
           y ~ pen()*x).", k))
      } else {
        lav_msg_warn(gettextf(
          "penalty term %1$s is ignored: the model syntax does not contain
           (free) parameters with the modifier pen(group = %2$s).", k,
          term$group))
      }
    }
  }
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# penalized equalities
#
#     a == pen()*b            or:  a =p= b
#     a =p= pen(weight = 2)*b
#     a1 + a2 =p= pen()*2*a3
#
# the difference between the left-hand side and the right-hand side (minus
# the target, if any) is penalized; if lambda is large, the result is the
# model where the equality constraints hold; in the parameter table, these
# rows have the operator "=p=" (they are not constraints, and they do not
# change the degrees of freedom), and the arguments of pen() are stored in
# the pen column
# ---------------------------------------------------------------------------

# the rows of the parameter table that are penalized (the pen column): free
# parameters and penalized equalities
lav_penalty_pen_rows <- function(lavpartable = NULL) {
  if (is.null(lavpartable$pen)) {
    return(integer(0L))
  }
  which(nchar(lavpartable$pen) > 0L &
          (lavpartable$free > 0L | lavpartable$op == "=p="))
}

# a function of x (the free parameters) that returns lhs - rhs for all
# the "=p=" rows of the parameter table; we reuse the function that does
# this for the (true) equality constraints
lav_penalty_con_function <- function(lavpartable = NULL) {
  pt <- as.list(lavpartable)
  pt$op[pt$op == "=="] <- "(==)" # ignore the equality constraints
  pt$op[pt$op == "=p="] <- "=="
  lav_pt_con_ceq(pt)
}
