# penalized ML estimation: refit a model for a sequence of lambda values
# (the 'regularization path')
#
# - the model is refitted for a decreasing sequence of lambda values, where
#   every fit uses the estimates of the previous fit as starting values
#   ('warm starts')
# - by default, all the ridge penalty terms with a lambda that is not
#   divided by N (the 'tuning' terms) share the lambda of the path; the
#   other terms keep their own lambda; use the term= argument to select the
#   terms (by number, or by the name of the group in the pen() modifiers)
# - if no lambda values are given, the sequence is log-spaced, and starts
#   at the smallest lambda (lambda_max) for which every penalized quantity
#   (a parameter minus its target, or the difference between the two sides
#   of a penalized equality) is (in absolute value) smaller than tol; for a
#   smooth penalty, these quantities are never exactly zero, but for large
#   values of lambda they are proportional to 1/lambda: lambda_max is found
#   by fitting the model once with a very large lambda
# - for every lambda, we report the (unpenalized) chi-square statistic, the
#   effective number of parameters (edf), and the information criteria that
#   are based on it; edf = trace[(I + D)^{-1} I], where I is the information
#   matrix, and D is the hessian of the penalty
#
# - select: the value of lambda with the smallest value of an information
#   criterion ("bic", "aic"), or of the cross-validation criterion ("cv";
#   see lav_penalty_cv() in lav_penalty_inference.R); the fit for this
#   value is stored (element selected), and is used for the refit, and for
#   the inference after selection (lavPenaltyInference())
#
# YR/Claude Dec 2026: first version

lavPenaltyPath <- function(object, # nolint
                           lambda = NULL,
                           n_lambda = 30L,
                           lambda_min_ratio = 1e-03,
                           tol = 0.01,
                           term = NULL,
                           select = "bic",
                           refit = FALSE,
                           cv_folds = 5L,
                           cv_seed = NULL,
                           cv_rule = "min",
                           store_fits = FALSE,
                           verbose = FALSE,
                           ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)

  # check object
  object <- lav_object_check_version(object)
  if (!inherits(object, "lavaan")) {
    lav_msg_stop(gettext("object must be a fitted lavaan object."))
  }
  penalty <- object@Options$estimator.args[["penalty"]]
  if (is.null(penalty) || length(penalty) == 0L) {
    lav_msg_stop(gettext(
      "the model does not contain penalty terms; use the pen() modifier in
       the model syntax, and/or the penalty element of the estimator list,
       eg estimator = list(\"ML\", penalty = list(lambda = 1))."))
  }
  if (object@Data@data.type == "none") {
    lav_msg_stop(gettext("the model has not been fitted to data."))
  }
  lavpenalty <- lav_penalty_setup(
    lavmodel = object@Model, lavpartable = object@ParTable,
    lavsamplestats = object@SampleStats, lavoptions = object@Options
  )
  if (is.null(lavpenalty)) {
    lav_msg_stop(gettext("the penalty terms do not select any parameters."))
  }

  # which terms (of the penalty list in the options) follow the path?
  groups <- vapply(penalty, function(x) x$group, character(1L))
  # the type(s) and the scaling of each term, as compiled for this model
  term_group <- vapply(lavpenalty$terms, function(x) x$group, character(1L))
  compiled <- lapply(seq_along(penalty), function(k) {
    if (is.na(groups[k])) {
      # a term that selects its parameters with par=
      list(type = penalty[[k]]$type, n_scaled = penalty[[k]]$n_scaled)
    } else {
      sel <- which(!is.na(term_group) & term_group == groups[k])
      list(
        type = unique(vapply(lavpenalty$terms[sel], function(x) x$type,
                             character(1L))),
        n_scaled = any(vapply(lavpenalty$terms[sel],
                              function(x) x$n_scaled, logical(1L)))
      )
    }
  })
  is_ridge <- vapply(compiled, function(x) {
    length(x$type) > 0L && all(x$type == "ridge")
  }, logical(1L))
  # (ridge, or a user-supplied penalty function: all types, except "log")
  is_shape <- vapply(compiled, function(x) {
    length(x$type) > 0L && all(x$type != "log")
  }, logical(1L))
  # (lasso/enet: a kink at zero)
  # (or a user-supplied penalty function with a kink at zero)
  pen_fun <- object@Options$estimator.args$pen_fun
  kink_types <- c(lav_penalty_types_kink(), names(pen_fun)[vapply(
    pen_fun, function(x) isTRUE(attr(x, "kink")), logical(1L))])
  is_kink <- vapply(compiled, function(x) {
    length(x$type) > 0L && all(x$type %in% kink_types)
  }, logical(1L))
  is_tuning <- is_shape & !vapply(compiled, function(x) {
    isTRUE(x$n_scaled)
  }, logical(1L))
  if (is.null(term)) {
    vary <- which(is_tuning)
    if (length(vary) == 0L) {
      vary <- which(is_shape)
    }
    if (length(vary) == 0L) {
      lav_msg_stop(gettext(
        "the model does not contain ridge penalty terms (or terms with a
         user-supplied penalty function); use the term= argument to select
         the penalty term(s), and the lambda= argument to specify the
         values of lambda."))
    }
  } else if (is.numeric(term)) {
    vary <- as.integer(term)
    if (anyNA(vary) || any(vary < 1L) || any(vary > length(penalty))) {
      lav_msg_stop(gettextf(
        "term must contain the number(s) of the penalty term(s); the model
         has %s penalty term(s).", length(penalty)))
    }
  } else if (is.character(term)) {
    vary <- match(term, groups)
    if (anyNA(vary)) {
      lav_msg_stop(gettextf(
        "unknown group name in the term argument: %1$s; the group names
         are: %2$s.", lav_msg_view(term[is.na(vary)], log_sep = "none"),
        lav_msg_view(groups[!is.na(groups)], log_sep = "none")))
    }
  } else {
    lav_msg_stop(gettext(
      "term must be NULL, a vector of integers, or a character vector."))
  }
  vary <- unique(vary)

  # check the other arguments
  if (!is.null(lambda)) {
    if (!is.numeric(lambda) || length(lambda) == 0L ||
        !all(is.finite(lambda)) || any(lambda < 0)) {
      lav_msg_stop(gettext(
        "lambda must be a vector of non-negative numbers."))
    }
    lambda <- sort(unique(lambda), decreasing = TRUE)
  } else {
    if (!all(is_ridge[vary]) && !all(is_kink[vary])) {
      lav_msg_stop(gettext(
        "a default sequence of lambda values is only available if the
         selected penalty terms are either all ridge terms, or all lasso
         (or enet) terms; use the lambda= argument."))
    }
    if (!is.numeric(n_lambda) || length(n_lambda) != 1L || n_lambda < 2L) {
      lav_msg_stop(gettext("n_lambda must be an integer (at least 2)."))
    }
    if (!is.numeric(lambda_min_ratio) || length(lambda_min_ratio) != 1L ||
        lambda_min_ratio <= 0 || lambda_min_ratio >= 1) {
      lav_msg_stop(gettext(
        "lambda_min_ratio must be a number between 0 and 1."))
    }
    if (!is.numeric(tol) || length(tol) != 1L || tol <= 0) {
      lav_msg_stop(gettext("tol must be a positive number."))
    }
  }

  select <- tolower(select[1L])
  if (!select %in% c("bic", "aic", "cv", "none")) {
    lav_msg_stop(gettext(
      "select must be \"bic\", \"aic\", \"cv\" or \"none\"."))
  }
  if (select == "cv") {
    # cross-validation: the raw data are needed
    lav_penalty_raw_check(object, cv = TRUE)
    if (!is.numeric(cv_folds) || length(cv_folds) != 1L || is.na(cv_folds) ||
        cv_folds < 2 || cv_folds > min(unlist(object@Data@nobs))) {
      lav_msg_stop(gettext(
        "cv_folds must be a single number: at least 2, and not larger than
         the number of observations (per group)."))
    }
    cv_folds <- as.integer(cv_folds)
    if (!is.null(cv_seed) && (!is.numeric(cv_seed) ||
                              length(cv_seed) != 1L || is.na(cv_seed))) {
      lav_msg_stop(gettext("cv_seed must be a single number."))
    }
    cv_rule <- tolower(cv_rule[1L])
    if (!cv_rule %in% c("min", "1se")) {
      lav_msg_stop(gettext("cv_rule must be \"min\" or \"1se\"."))
    }
  }
  if (!is.logical(refit) || length(refit) != 1L || is.na(refit)) {
    lav_msg_stop(gettext("refit must be TRUE or FALSE."))
  }
  if (refit && (select == "none" || is.null(lav_penalty_kink_info(
        lavpenalty)))) {
    lav_msg_stop(gettext(
      "refit = TRUE needs lasso (or enet) penalty terms, and select =
       \"bic\", \"aic\" or \"cv\"."))
  }

  # refit the model for a single value of lambda
  # warm = FALSE: lasso-type terms: all the penalized quantities are held
  # first
  fit_lambda <- function(lambda_1, start, warm = TRUE) {
    penalty_1 <- penalty
    for (k in vary) {
      penalty_1[[k]]$lambda <- lambda_1
    }
    lavoptions <- object@Options
    lavoptions$estimator.args[["penalty"]] <- penalty_1
    lavoptions$se <- "none"
    lavoptions$baseline <- FALSE
    lavoptions$test <- "standard"
    lavoptions$start <- "default"
    # (lasso/enet: the starting values are estimates)
    lavoptions$.pen_warm <- warm
    lavoptions$check.post <- FALSE
    lavoptions$fit.by.level <- FALSE
    lavpartable <- object@ParTable
    lavpartable$est <- lavpartable$start <- start
    lavpartable$se <- NULL
    suppressWarnings(try(lavaan(
      slot_options = lavoptions, slot_par_table = lavpartable,
      slot_sample_stats = object@SampleStats, slot_data = object@Data,
      slot_cache = object@Cache, sloth1 = object@h1
    ), silent = TRUE))
  }
  # the penalized quantities of the terms that follow the path
  vary_groups <- groups[vary]
  u_fit <- function(fit) {
    lp <- lav_penalty_setup(
      lavmodel = fit@Model, lavpartable = fit@ParTable,
      lavsamplestats = fit@SampleStats, lavoptions = fit@Options
    )
    lav_penalty_u(lp, x = lav_model_get_parameters(fit@Model),
                  lavpartable = fit@ParTable, penalty = fit@Options$
                    estimator.args[["penalty"]], vary = vary,
                  held_con = fit@optim$pen_held_con)
  }

  # default sequence of lambda values
  start <- object@ParTable$est
  lambda_default <- is.null(lambda)
  if (is.null(lambda)) {
    lambda_big <- 1e+06
    fit_big <- fit_lambda(lambda_big, start = start, warm = FALSE)
    if (inherits(fit_big, "try-error") || !fit_big@optim$converged) {
      lav_msg_stop(gettext(
        "could not determine a default sequence of lambda values (the model
         with a very large value of lambda did not converge); use the
         lambda= argument."))
    }
    if (all(is_kink[vary])) {
      # lasso/enet: the smallest value of lambda for which all the
      # penalized quantities are held: a quantity is held if |gradient| <=
      # threshold, and the threshold is fixed + lambda * unit, where
      # 'fixed' is the part of the terms that do not follow the path
      kink_big <- fit_big@optim$pen_kink
      kink_id <- function(x) ifelse(is.na(x$par), -x$con, x$par)
      opt_0 <- fit_big@Options
      for (k in vary) {
        opt_0$estimator.args[["penalty"]][[k]]$lambda <- 0
      }
      kink_0 <- lav_penalty_kink_info(lav_penalty_setup(
        lavmodel = fit_big@Model, lavpartable = fit_big@ParTable,
        lavsamplestats = fit_big@SampleStats, lavoptions = opt_0
      ))
      thr_fixed <- numeric(nrow(kink_big))
      if (!is.null(kink_0)) {
        pos <- match(kink_id(kink_big), kink_id(kink_0))
        thr_fixed[!is.na(pos)] <- kink_0$thr[pos[!is.na(pos)]]
        # (a term in a standardized metric that does not follow the path:
        # its thresholds are not known here)
        if (any(kink_0$sterm > 0L)) {
          lav_msg_stop(gettext(
            "could not determine a default sequence of lambda values (a
             penalty term in a standardized metric does not follow the
             path); use the lambda= argument."))
        }
      }
      thr_unit <- (kink_big$thr - thr_fixed) / lambda_big
      ok <- thr_unit > 0
      lambda_max <- NA_real_
      if (any(ok) && all(kink_big$held[ok])) {
        # (a small margin: the gradient is not exact, and for the first
        # value of lambda all the quantities should be held)
        lambda_max <- (1 + 1e-04) * max(
          (abs(kink_big$grad[ok]) - thr_fixed[ok]) / thr_unit[ok])
      }
      if (!is.finite(lambda_max) || lambda_max <= 0) {
        lav_msg_stop(gettext(
          "could not determine a default sequence of lambda values; use
           the lambda= argument."))
      }
    } else {
      u_big <- u_fit(fit_big)
      lambda_max <- lambda_big * max(abs(u_big)) / tol
      if (!is.finite(lambda_max) || lambda_max <= 0) {
        lambda_max <- 1
      }
    }
    lambda <- exp(seq(log(lambda_max), log(lambda_max * lambda_min_ratio),
                      length.out = as.integer(n_lambda)))
    start <- fit_big@ParTable$est
  }

  # the path
  nlam <- length(lambda)
  free_idx <- which(object@ParTable$free > 0L &
                      !duplicated(object@ParTable$free))
  coef_names <- lav_pt_labels(object@ParTable, type = "free")
  coef_mat <- matrix(NA_real_, nlam, length(free_idx))
  if (length(coef_names) == ncol(coef_mat)) {
    colnames(coef_mat) <- coef_names
  }
  pen_mat <- NULL
  out_fit <- data.frame(
    lambda = lambda, converged = FALSE, iterations = NA_integer_,
    chisq = NA_real_, df = NA_real_, penalty = NA_real_, edf = NA_real_,
    logl = NA_real_, aic = NA_real_, bic = NA_real_, held = NA_integer_
  )
  fit_best <- NULL
  crit_best <- Inf
  est_list <- vector("list", nlam)
  fits <- vector("list", if (store_fits) nlam else 0L)
  ntotal <- object@SampleStats@ntotal
  for (i in seq_len(nlam)) {
    fit <- fit_lambda(lambda[i], start = start)
    if (inherits(fit, "try-error")) {
      if (verbose) {
        cat(sprintf("lambda = %12.6g  failed\n", lambda[i]))
      }
      next
    }
    out_fit$converged[i] <- fit@optim$converged
    out_fit$iterations[i] <- fit@optim$iterations
    if (store_fits) {
      fits[[i]] <- fit
    }
    if (!fit@optim$converged) {
      if (verbose) {
        cat(sprintf("lambda = %12.6g  not converged\n", lambda[i]))
      }
      next
    }
    # warm start for the next value
    start <- fit@ParTable$est
    est_list[[i]] <- start
    coef_mat[i, ] <- fit@ParTable$est[free_idx]
    u <- u_fit(fit)
    if (is.null(pen_mat)) {
      pen_mat <- matrix(NA_real_, nlam, length(u),
                        dimnames = list(NULL, names(u)))
    }
    pen_mat[i, ] <- u
    out_fit$chisq[i] <- fit@test[[1]]$stat
    out_fit$df[i] <- fit@test[[1]]$df
    out_fit$penalty[i] <- sum(fit@optim$penalty)
    edf <- lav_penalty_edf(fit)
    out_fit$edf[i] <- edf
    logl <- fit@loglik$loglik
    if (!is.null(logl) && length(logl) == 1L && is.finite(logl)) {
      out_fit$logl[i] <- logl
      out_fit$aic[i] <- -2 * logl + 2 * edf
      out_fit$bic[i] <- -2 * logl + log(ntotal) * edf
    }
    # lasso/enet: the number of penalized quantities that are held
    if (!is.null(fit@optim$pen_kink)) {
      out_fit$held[i] <- sum(fit@optim$pen_kink$held)
    }
    # the best fit so far (the first one, if there are ties: the largest
    # value of lambda)
    if (select %in% c("aic", "bic") && is.finite(out_fit[[select]][i]) &&
        out_fit[[select]][i] < crit_best - 1e-08) {
      crit_best <- out_fit[[select]][i]
      fit_best <- fit
    }
    if (verbose) {
      cat(sprintf("lambda = %12.6g  chisq = %10.3f  edf = %7.3f\n",
                  lambda[i], out_fit$chisq[i], edf))
    }
  }
  if (all(!out_fit$converged)) {
    lav_msg_warn(gettext(
      "the model did not converge for any of the lambda values."))
  }

  # cross-validation: the model is fitted (for the same sequence of lambda
  # values) to the data without a fold, and evaluated for the data in this
  # fold; see lav_penalty_cv()
  best <- NULL
  if (select == "cv" && any(out_fit$converged)) {
    cv <- lav_penalty_cv(
      object = object, lambda = lambda, penalty = penalty, vary = vary,
      nfolds = cv_folds, seed = cv_seed, start = est_list, verbose = verbose
    )
    out_fit$cv <- cv$cv
    out_fit$cv_se <- cv$se
    cv_ok <- which(is.finite(out_fit$cv) & out_fit$converged)
    if (length(cv_ok) > 0L) {
      best <- cv_ok[which.min(out_fit$cv[cv_ok])]
      if (cv_rule == "1se" && is.finite(out_fit$cv_se[best])) {
        # the largest value of lambda with a cv value that is within one
        # standard error of the smallest value
        best <- cv_ok[out_fit$cv[cv_ok] <= out_fit$cv[best] +
                        out_fit$cv_se[best]][1L]
      }
      fit_best <- fit_lambda(lambda[best], start = est_list[[best]])
      if (inherits(fit_best, "try-error")) {
        fit_best <- NULL
      }
    } else {
      lav_msg_warn(gettext(
        "cross-validation failed for all the lambda values."))
    }
  }

  out <- list(
    lambda = lambda, fit = out_fit, coef = coef_mat, pen = pen_mat,
    term = vary, group = vary_groups, ntotal = ntotal,
    lambda_default = lambda_default
  )
  if (store_fits) {
    out$fits <- fits
  }
  # selection: the value of lambda with the smallest value of the criterion
  if (select != "none" && !is.null(fit_best)) {
    if (is.null(best)) {
      best <- which.min(out_fit[[select]])
    }
    out$select <- list(criterion = select, index = best,
                       lambda = lambda[best])
    if (select == "cv") {
      out$select$rule <- cv_rule
      out$select$folds <- cv_folds
    }
    # the fit for the selected value of lambda (computed with se = "none"),
    # and the options of the original object that were changed (used by
    # lavPenaltyInference() and lavPenaltySplit())
    out$selected <- fit_best
    opt_names <- c("se", "test", "baseline", "check.post", "fit.by.level")
    out$options <- object@Options[opt_names]
    if (refit) {
      # the standard errors, the test statistic, ... as for the original
      # object
      for (name in opt_names) {
        fit_best@Options[[name]] <- object@Options[[name]]
      }
      out$refit <- try(lav_penalty_refit(fit_best), silent = TRUE)
      if (inherits(out$refit, "try-error")) {
        lav_msg_warn(gettext("the refit of the selected model failed."))
        out$refit <- NULL
      }
    }
  }
  class(out) <- c("lavaan.penalty.path", "list")
  out
}

# the penalized quantities (a parameter minus its target, or lhs - rhs minus
# the target for a penalized equality) of the penalty terms in 'vary' (the
# positions in the penalty list of the options)
lav_penalty_u <- function(lavpenalty = NULL, x = NULL, lavpartable = NULL,
                          penalty = NULL, vary = integer(0L),
                          held_con = integer(0L)) {
  out <- numeric(0L)
  row_names <- lav_pt_labels(lavpartable, type = "user")
  con_rows <- which(lavpartable$op == "=p=")
  con_val <- NULL
  # compiled terms that belong to the selected terms of the options; a term
  # that selects its parameters with par= is compiled to a single term, in
  # the same order; the terms that refer to a group may be split by type
  opt_group <- vapply(penalty, function(el) el$group, character(1L))
  term_group <- vapply(lavpenalty$terms, function(el) el$group,
                       character(1L))
  term_origin <- integer(length(lavpenalty$terms))
  pos <- 0L
  for (k in seq_along(penalty)) {
    if (is.na(opt_group[k])) {
      pos <- pos + 1L
      term_origin[pos] <- k
    } else {
      nsub <- sum(!is.na(term_group) & term_group == opt_group[k])
      if (nsub > 0L) {
        term_origin[pos + seq_len(nsub)] <- k
        pos <- pos + nsub
      }
    }
  }
  for (j in which(term_origin %in% vary)) {
    term <- lavpenalty$terms[[j]]
    if (length(term$idx) > 0L) {
      u <- x[term$idx] - term$target
      names(u) <- row_names[match(term$idx, lavpartable$free)]
      out <- c(out, u)
    }
    if (length(term$con_idx) > 0L) {
      if (is.null(con_val)) {
        con_val <- lavpenalty$con_fun(x)
      }
      u <- con_val[term$con_idx] - term$con_target
      # (lasso/enet: an equality that is held is zero up to rounding)
      u[term$con_idx %in% held_con] <- 0
      rows <- con_rows[term$con_idx]
      names(u) <- paste(lavpartable$lhs[rows], "=p=", lavpartable$rhs[rows])
      out <- c(out, u)
    }
  }
  out
}

# the effective number of parameters of a penalized fit:
# trace[(I + D)^{-1} I] (taking the equality constraints into account)
lav_penalty_edf <- function(object) {
  lavpenalty <- lav_penalty_setup(
    lavmodel = object@Model, lavpartable = object@ParTable,
    lavsamplestats = object@SampleStats, lavoptions = object@Options
  )
  info <- try(lav_model_info(
    lavmodel = object@Model, lavsamplestats = object@SampleStats,
    lavdata = object@Data, lavcache = object@Cache,
    lavimplied = object@implied, lavh1 = object@h1,
    lavoptions = object@Options, extra = FALSE, augmented = FALSE,
    inverted = FALSE
  ), silent = TRUE)
  if (inherits(info, "try-error")) {
    return(NA_real_)
  }
  info <- unclass(info)
  attributes(info) <- list(dim = dim(info))
  hx <- matrix(0, nrow(info), ncol(info))
  if (!is.null(lavpenalty)) {
    hx_unco <- lav_penalty_hessian_unco(lavpenalty, lavmodel = object@Model)
    if (nrow(hx_unco) != nrow(info)) {
      return(NA_real_)
    }
    hx <- hx_unco
  }
  if (!all(is.finite(hx))) {
    return(NA_real_)
  }
  bread_inv <- lav_model_info_augment_invert(
    lavmodel = object@Model, information = info + hx, inverted = TRUE,
    check_pd = FALSE
  )
  if (inherits(bread_inv, "try-error")) {
    return(NA_real_)
  }
  sum(bread_inv * info)
}

# print method
lav_penalty_path_print <- function(x, ..., nd = 3L) {
  cat("\nPenalized ML estimation: regularization path\n\n")
  nlam <- length(x$lambda)
  c1 <- c("Number of lambda values", "Number of converged fits",
          "Penalty term(s)")
  c2 <- c(nlam, sum(x$fit$converged), paste(x$term, collapse = " "))
  if (any(!is.na(x$group))) {
    c1 <- c(c1, "Group(s)")
    c2 <- c(c2, paste(x$group[!is.na(x$group)], collapse = " "))
  }
  if (!is.null(x$pen)) {
    c1 <- c(c1, "Number of penalized quantities")
    c2 <- c(c2, ncol(x$pen))
  }
  m <- cbind(format(c1, width = 40L), format(c2, width = 11L,
                                             justify = "right"))
  colnames(m) <- rep("", 2L)
  rownames(m) <- rep(" ", nrow(m))
  write.table(m, row.names = TRUE, col.names = FALSE, quote = FALSE)
  cat("\n")
  tab <- x$fit[, c("lambda", "chisq", "edf", "aic", "bic")]
  if (!is.null(x$fit$cv)) {
    tab$cv <- round(x$fit$cv, nd + 1L)
    tab$cv_se <- round(x$fit$cv_se, nd + 1L)
  }
  if (!is.null(x$fit$held) && any(!is.na(x$fit$held))) {
    tab$held <- x$fit$held
  }
  tab$max_abs <- if (is.null(x$pen)) {
    NA_real_
  } else {
    suppressWarnings(apply(abs(x$pen), 1L, max))
  }
  tab$lambda <- formatC(tab$lambda, digits = 4L, format = "g")
  for (name in c("chisq", "edf", "aic", "bic", "max_abs")) {
    tab[[name]] <- round(tab[[name]], nd)
  }
  tab$converged <- x$fit$converged
  print(tab, row.names = FALSE)
  cat("\n")
  if (!is.null(x$select)) {
    if (x$select$criterion == "cv") {
      cat("Cross-validation (", x$select$folds, " folds, rule = \"",
          x$select$rule, "\"): lambda = ", signif(x$select$lambda, 4L),
          "\n", sep = "")
    } else {
      cat("Smallest ", toupper(x$select$criterion), ": lambda = ",
          signif(x$select$lambda, 4L), "\n", sep = "")
    }
    if (!is.null(x$refit)) {
      cat("The refit of this model (the held quantities are fixed, the",
          "others are not\npenalized) is in the element 'refit'.\n")
    }
    cat("\n")
  } else if (is.null(x$fit$held)) { # (an object of an older version)
    best <- which.min(x$fit$bic)
    if (length(best) == 1L) {
      cat("Smallest BIC: lambda = ", signif(x$lambda[best], 4L), "\n\n",
          sep = "")
    }
  }
  invisible(x)
}

# plot method: the penalized quantities (or all the estimates) as a
# function of lambda
lav_penalty_path_plot <- function(x, what = "pen", ...) {
  what <- tolower(what[1L])
  if (!what %in% c("pen", "coef")) {
    lav_msg_stop(gettext("what must be \"pen\" or \"coef\"."))
  }
  y <- if (what == "pen") x$pen else x$coef
  if (is.null(y)) {
    lav_msg_stop(gettext("nothing to plot."))
  }
  ok <- x$fit$converged & x$lambda > 0
  if (sum(ok) < 2L) {
    lav_msg_stop(gettext(
      "at least two converged fits (with lambda > 0) are needed."))
  }
  graphics::matplot(x$lambda[ok], y[ok, , drop = FALSE], type = "l",
    log = "x", lty = 1L, xlab = "lambda",
    ylab = if (what == "pen") "penalized quantity" else "estimate", ...)
  graphics::abline(h = 0, lty = 3L)
  invisible(x)
}
