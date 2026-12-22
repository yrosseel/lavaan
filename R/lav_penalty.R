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
# In addition, the user can supply the shape as an R function of u (see
# lav_penalty_fun_check() and lav_penalty_rho_user()):
#
#     estimator = list("ML", penalty = list(type = "huber", lambda = 0.1),
#                      pen_fun = list(huber = function(u) ...))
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
  c("type", "par", "group", "lambda", "n_scaled", "weight", "target")
}

# the available (built-in) types
lav_penalty_types <- function() {
  c("ridge", "log")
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
  if (!is.list(pen_fun) || is.null(names(pen_fun)) ||
      !all(vapply(pen_fun, is.function, logical(1L)))) {
    lav_msg_stop(gettext(
      "the pen_fun element of the estimator argument must be a named list
       of functions, eg pen_fun = list(huber = function(u) ...)."))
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
  }
  pen_fun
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
             con_idx = con_pos[sel_2],
             con_weight = pen_info$weight[sel_2],
             con_target = pen_info$target[sel_2])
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
      sub_terms <- list(list(
        type = term$type, free_idx = free_idx,
        weight = rep(term$weight, length.out = nsel),
        target = rep(term$target, length.out = nsel)
      ))
    }

    for (sub in sub_terms) {
      free_idx <- sub$free_idx
      weight <- sub$weight
      target <- sub$target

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
      same <- lav_penalty_same_par(free_idx, lavmodel = lavmodel)
      keep <- same == seq_along(free_idx)
      free_idx <- free_idx[keep]
      weight <- weight[keep]
      target <- target[keep]

      mult <- 0.5 * lambda
      if (n_scaled) {
        mult <- mult / ntotal
      }
      terms[[length(terms) + 1L]] <- list(
        type = sub$type, fun = fun,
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

  list(terms = terms, npar = npar, con_fun = con_fun, con_jac = con_jac)
}

# the shapes: rho(u), and its first and second derivative
#
# fun: a user-supplied penalty function (the type is then ignored)
lav_penalty_rho <- function(u, type = "ridge", deriv = 0L, fun = NULL) {
  if (!is.null(fun)) {
    lav_penalty_rho_user(u, fun = fun, deriv = deriv)
  } else if (type == "ridge") {
    switch(deriv + 1L, u * u, 2 * u, rep(2, length(u)))
  } else if (type == "log") {
    switch(deriv + 1L, -log(u), -1 / u, 1 / (u * u))
  }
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
  for (k in seq_along(lavpenalty$terms)) {
    term <- lavpenalty$terms[[k]]
    # u: the parameters, followed by the penalized equalities
    u <- x[term$idx] - term$target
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
    if (term$type == "log" && (anyNA(u[active]) || any(u[active] <= 0))) {
      out[k] <- Inf
    } else {
      val <- (weight * lav_penalty_rho(u, term$type, fun = term$fun))[active]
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
  for (term in lavpenalty$terms) {
    if (length(term$idx) > 0L) {
      active <- term$weight > 0
      u <- x[term$idx] - term$target
      dx_term <- numeric(length(u))
      dx_term[active] <- (term$mult * term$weight *
        lav_penalty_rho(u, term$type, deriv = 1L, fun = term$fun))[active]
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
      du[active] <- (term$mult * term$con_weight *
        lav_penalty_rho(u, term$type, deriv = 1L, fun = term$fun))[active]
      if (!is.null(term$fun)) {
        du[!is.finite(du)] <- 0
      }
      dx <- dx + as.numeric(crossprod(
        con_jac[term$con_idx, , drop = FALSE], du))
    }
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
    if (length(term$idx) > 0L) {
      active <- term$weight > 0
      u <- x[term$idx] - term$target
      hx_term <- numeric(length(u))
      hx_term[active] <- (term$mult * term$weight *
        lav_penalty_rho(u, term$type, deriv = 2L, fun = term$fun))[active]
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
        lav_penalty_rho(u, term$type, deriv = 2L, fun = term$fun))[active]
      jac <- con_jac[term$con_idx, , drop = FALSE]
      hx <- hx + crossprod(jac, d2u * jac)
    }
  }
  hx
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
  c("type", "weight", "target", "group")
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
    group  = if (is.null(args$group)) "default" else as_text(args$group)
  )
  ok <- all(lengths(out) %in% c(1L, n)) &&
    (is.null(args$type) || all(lav_penalty_type_valid(out$type))) &&
    all(is.finite(out$weight)) && all(out$weight >= 0) &&
    all(is.finite(out$target)) &&
    !anyNA(out$group) && all(nchar(out$group) > 0L)
  if (!ok) {
    lav_msg_stop(gettextf(
      "invalid pen() modifier for %1$s: pen(%2$s); type must be \"ridge\",
       \"log\" or the name of a user-supplied penalty function, weight a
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
    paste0("pen(", paste(txt, collapse = ", "), ")")
  }, character(1L))
}

# parse the (canonical) strings in the pen column of the parameter table
lav_penalty_mod_parse <- function(pen = character(0L)) {
  out <- data.frame(
    type = rep(NA_character_, length(pen)), weight = rep(1, length(pen)),
    target = rep(0, length(pen)), group = rep("default", length(pen)),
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
