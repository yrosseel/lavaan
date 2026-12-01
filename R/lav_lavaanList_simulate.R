# lavSimulate: fit the *same* model, on simulated datasets
# YR - 4 July 2016: initial version
# YR - 15 Oct 2024: add iseed (similar to lavBootstrap)
# YR - 26 Oct 2024: rm pop.model, add est.true argument
# YR -  1 Dec 2026: est_true = NULL: derive the 'true' values automatically,
#                   by fitting the analysis model to the population moments;
#                   add pop_model= argument
#
# the main arguments:
# - model      : the analysis model
# - pop_model  : the population model (syntax, parameter table, or a fitted
#                lavaan object); a shortcut for
#                data_function_args = list(model = )
# - sample_nobs: the sample size (per group) of each dataset; a shortcut for
#                data_function_args = list(sample_nobs = )
# - data_function, data_function_args: the data generating function (default:
#                lavSimulateData()), and its arguments
#
# - fit_measures: the fit measures that are computed for each dataset
#                (NULL: no fit measures)
# - standardized: if TRUE (or "std.all", "std.lv", "std.nox"), the
#                standardized estimates (and their standard errors) are
#                computed for each dataset too, together with their 'true'
#                values
# - store_slots: the test statistics are stored by default
#
# where do the 'true' values (the est_true column in the summary) come from?
#
# 1) est_true = a numeric vector; either
#    - without names: one value per row of the parameter table (of the
#      analysis model, as fitted to a generated dataset); used as is
#    - with names: the names are either the labels of the parameters, or
#      their names as shown by coef() (eg "f1=~y2"); only these values are
#      replaced, all the other values are determined automatically
# 2) est_true = NULL (the default): the analysis model is fitted (once) to
#    the *population* moments (covariance matrix, means, thresholds); the
#    resulting estimates are the 'true' values, expressed in the
#    parameterization of the analysis model (whatever identification
#    constraints, equality constraints or defined parameters it contains); if
#    the analysis model does not hold in the population, they are the
#    'pseudo-true' values (and they depend on the estimator)
#
#    the population moments are provided by the data generating function: the
#    function is called once, and its output is inspected for
#    a) an attribute "pop_moments": a list with elements 'cov' (a named
#       covariance matrix), and optionally 'mean' (a named vector), 'th' (a
#       named list, with for each ordered variable its (standardized)
#       thresholds; the rows/columns in 'cov' of these variables should then
#       contain the correlations of the underlying latent responses) and
#       'nobs'; if there are multiple groups, each element is a list (with
#       one element per group)
#    b) an attribute "fit": the (no-data) lavaan object of the population
#       model; this is what lavSimulateData(, return_fit = TRUE) returns; if
#       the data generating function has a 'return_fit' argument, this
#       argument is switched on automatically (for this call only)
#
#    a custom data generating function can copy these attributes to its
#    output (eg after adding missing values)
#
# 3) if the population moments are not available (a data generating function
#    without these attributes), or if they can not be used (multilevel data,
#    ordered variables that are analysed as continuous variables, ...), the
#    analysis model is fitted (once) to a single large simulated dataset
#    (about est_true_nobs observations): for the lavaan generators, the
#    sample size is increased; for other data generating functions, many
#    datasets are stacked (at most max(1000, ndat) datasets); these 'true'
#    values are not exact: their standard errors are about
#    sqrt(sample size/est_true_nobs) times the standard errors of the
#    estimates
#
#    if this fails too, a warning is shown, and the 'true' values are NA

lavSimulate <- function(model = NULL, # analysis model
                        pop_model = NULL, # population model
                        sample_nobs = NULL,
                        data_function = lavSimulateData,
                        data_function_args = list(),
                        est_true = NULL,
                        est_true_nobs = 1e6L,
                        ndat = 1000L,
                        cmd = "sem",
                        ...,
                        fit_measures = c("cfi", "tli", "rmsea", "srmr"),
                        standardized = FALSE,
                        store_slots = c("partable", "test"),
                        fun = NULL,
                        show_progress = FALSE,
                        store_failed = FALSE,
                        parallel = c("no", "multicore", "snow"),
                        ncpus = min(2L, max(1L, parallel::detectCores() - 1L, na.rm = TRUE)),
                        cl = NULL,
                        iseed = NULL) {
  # dotdotdot
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, FALSE)

  # check the arguments
  if (is.null(model)) {
    lav_msg_stop(gettext(
      "The analysis model is missing: please provide the model= argument."))
  }
  if (!is.function(data_function)) {
    lav_msg_stop(gettext("The data_function= argument should be a function."))
  }
  if (!is.list(data_function_args)) {
    lav_msg_stop(gettext("The data_function_args= argument should be a list."))
  }
  if (!is.numeric(ndat) || length(ndat) != 1L || !is.finite(ndat) ||
      ndat < 1L) {
    lav_msg_stop(gettext(
      "The ndat= argument should be a single (positive) number."))
  }
  if (!is.null(est_true) && !is.numeric(est_true)) {
    lav_msg_stop(gettext("The est_true= argument should be a numeric vector."))
  }

  # standardized estimates?
  std_type <- NULL
  if (isTRUE(standardized)) {
    std_type <- "std.all"
  } else if (is.character(standardized) && length(standardized) == 1L) {
    std_type <- gsub("_", ".", tolower(standardized), fixed = TRUE)
    if (!std_type %in% c("std.all", "std.lv", "std.nox")) {
      lav_msg_stop(gettext("The standardized= argument should be TRUE, FALSE,
        or one of \"std.all\", \"std.lv\" or \"std.nox\"."))
    }
  } else if (!isFALSE(standardized) && !is.null(standardized)) {
    lav_msg_stop(gettext("The standardized= argument should be TRUE, FALSE,
      or one of \"std.all\", \"std.lv\" or \"std.nox\"."))
  }
  # fit measures?
  if (isFALSE(fit_measures) || length(fit_measures) == 0L) {
    fit_measures <- NULL
  } else if (!is.character(fit_measures)) {
    lav_msg_stop(gettext("The fit_measures= argument should be a character
      vector (the names of the fit measures), or NULL."))
  }

  # the arguments of the data generating function: snake_case names
  if (length(data_function_args) > 0L && !is.null(names(data_function_args))) {
    names(data_function_args) <- lav_snake_case(names(data_function_args))
  }

  # pop_model= is a shortcut for data_function_args = list(model = )
  if (!is.null(pop_model)) {
    if (inherits(pop_model, "lavaan")) {
      pop_model <- lavParTable(pop_model)
    }
    data_function_args$model <- pop_model
  }
  # sample_nobs= is a shortcut for data_function_args = list(sample_nobs = )
  if (!is.null(sample_nobs)) {
    data_function_args$sample_nobs <- sample_nobs
  }
  # the lavaan generators need a population model
  if (lav_simulate_is_lavaan_generator(data_function) &&
      is.null(data_function_args$model)) {
    lav_msg_stop(gettext(
      "The population model is missing: please provide the pop_model=
       argument (or a data generating function that does not need a
       population model, via the data_function= argument)."))
  }

  # the 'true' values
  pop <- lav_simulate_est_true(model = model, cmd = cmd,
    dotdotdot = dotdotdot, data_function = data_function,
    data_function_args = data_function_args, est_true = est_true,
    est_true_nobs = est_true_nobs, ndat = ndat, std_type = std_type)
  est_true <- pop$est_true
  est_true_info <- pop$info
  fit_pop <- pop$fit
  pop_moments <- pop$moments

  # per default, use 'true' values as starting values
  if (is.null(dotdotdot$start) && !is.null(fit_pop) && !anyNA(est_true)) {
    dotdotdot$start <- fit_pop
  }

  # honor fixed.x = TRUE: when the exogenous covariates are treated as fixed,
  # the analytic standard errors are *conditional* on these covariates (and
  # their sample (co)variances are fixed to the observed values). For the
  # simulation to match, the exogenous covariates must therefore be identical
  # in every replication. We hold the exogenous data fixed and regenerate the
  # endogenous variables conditionally: each replication is generated with the
  # user's data_function, but the endogenous part is re-expressed at the fixed
  # exogenous design, using the population regression of the (observed)
  # endogenous on the (observed) exogenous variables and the residuals of the
  # freshly generated dataset. This keeps the residual distribution intact
  # (e.g. non-normal) while fixing the exogenous (co)variances.
  fixed_x_flag <- FALSE
  ov_x <- character(0L)
  if (!is.null(fit_pop)) {
    fixed_x_flag <- lavInspect(fit_pop, "options")$fixed.x
    ov_x <- lavNames(fit_pop, "ov.x")
    # the (linear) re-expression below is only valid for continuous,
    # single-level data
    if (isTRUE(fit_pop@Model@categorical) || fit_pop@Data@nlevels > 1L ||
        !(is.null(dotdotdot$ordered) || isFALSE(dotdotdot$ordered))) {
      fixed_x_flag <- FALSE
    }
  }
  if (isTRUE(fixed_x_flag) && length(ov_x) > 0L &&
      lavInspect(fit_pop, "ngroups") == 1L && is.function(data_function)) {
    ov_all <- lavNames(fit_pop)
    ov_y <- ov_all[!ov_all %in% ov_x]
    if (length(ov_y) > 0L) {
      # reproducible population/design generation
      if (!is.null(iseed)) {
        set.seed(iseed)
      }
      orig_data_function <- data_function
      orig_args <- data_function_args

      d_one <- as.data.frame(do.call(orig_data_function, orig_args))
      if (!all(c(ov_x, ov_y) %in% names(d_one))) {
        lav_msg_stop(gettext(
          "fixed_x = TRUE: the data_function output must contain all observed
           variables of the model (as named columns)."))
      }
      if (!is.null(pop_moments) && is.null(pop_moments$th[[1L]]) &&
          all(ov_all %in% colnames(pop_moments$cov[[1L]]))) {
        # the exact population moments are available
        s_pop <- pop_moments$cov[[1L]][ov_all, ov_all, drop = FALSE]
        if (is.null(pop_moments$mean[[1L]])) {
          mu_pop <- numeric(length(ov_all))
          names(mu_pop) <- ov_all
        } else {
          mu_pop <- pop_moments$mean[[1L]][ov_all]
        }
      } else {
        # estimate the (raw) population moments by stacking generated
        # datasets
        n_one <- nrow(d_one)
        nrep_pop <- max(1L, min(200L, ceiling(1e5 / n_one)))
        if (nrep_pop > 1L) {
          d_more <- lapply(seq_len(nrep_pop - 1L), function(b) {
            as.data.frame(do.call(orig_data_function, orig_args))
          })
          d_big <- do.call("rbind", c(list(d_one), d_more))
        } else {
          d_big <- d_one
        }
        mu_pop <- colMeans(d_big[, ov_all, drop = FALSE])
        s_pop <- stats::cov(d_big[, ov_all, drop = FALSE])
      }
      xi <- match(ov_x, ov_all)
      yi <- match(ov_y, ov_all)
      beta_yx <- s_pop[yi, xi, drop = FALSE] %*%
        solve(s_pop[xi, xi, drop = FALSE])
      mu_x <- mu_pop[xi]
      mu_y <- mu_pop[yi]

      # the fixed exogenous design (identical in every replication). Recolor
      # it so that its (co)variances match the population exogenous moments
      # exactly; otherwise this single realization would differ from the
      # population by O(1/sqrt(n)), and the conditional 'true' values would
      # not match est_true (which is defined at the population level).
      x_raw <- as.matrix(d_one[, ov_x, drop = FALSE])
      sx_pop <- s_pop[xi, xi, drop = FALSE]
      w_x <- solve(chol(stats::cov(x_raw))) %*% chol(sx_pop)
      x_fixed <- sweep(sweep(x_raw, 2L, colMeans(x_raw)) %*% w_x,
                       2L, mu_x, "+")
      colnames(x_fixed) <- ov_x

      data_function <- function(...) {
        d <- as.data.frame(do.call(orig_data_function, orig_args))
        if (nrow(d) != nrow(x_fixed)) {
          lav_msg_stop(gettext(
            "fixed_x = TRUE: the data_function must return a constant number
             of observations across replications."))
        }
        x_r <- as.matrix(d[, ov_x, drop = FALSE])
        y_r <- as.matrix(d[, ov_y, drop = FALSE])
        # residuals of the freshly generated endogenous data (under the
        # population regression)
        e_r <- sweep(y_r, 2L, mu_y) - sweep(x_r, 2L, mu_x) %*% t(beta_yx)
        # endogenous, conditional on the *fixed* exogenous design
        y_new <- sweep(sweep(x_fixed, 2L, mu_x) %*% t(beta_yx),
                       2L, mu_y, "+") + e_r
        d[, ov_y] <- y_new
        d[, ov_x] <- x_fixed
        d
      }
      data_function_args <- list() # original args are captured in the closure
    }
  }

  # no warnings during/after the simulations
  # add 'warn = FALSE' to args

  # fit measures and/or standardized estimates: they are computed for each
  # dataset, together with the (optional) function of the user
  user_fun <- fun
  sim_fun_flag <- !is.null(fit_measures) || !is.null(std_type)
  if (sim_fun_flag) {
    fun <- function(x) {
      res <- list(fun = NULL, fit = NULL, std = NULL)
      if (!is.null(user_fun)) {
        res$fun <- user_fun(x)
      }
      if (!is.null(fit_measures)) {
        res$fit <- lav_simulate_fit_measures(x, fit_measures = fit_measures)
      }
      if (!is.null(std_type)) {
        res$std <- lav_simulate_std(x, type = std_type, se = TRUE)
      }
      res
    }
  }

  # generate simulations
  fit <- do.call("lavaanList", args = c(list(
    model = model,
    data_function = data_function,
    data_function_args = data_function_args,
    ndat = ndat, cmd = cmd,
    store_slots = store_slots, fun = fun,
    show_progress = show_progress,
    store_failed = store_failed,
    parallel = parallel, ncpus = ncpus,
    cl = cl, iseed = iseed
  ), dotdotdot))

  # flag this is a simulation
  fit@meta$lavSimulate <- TRUE

  # unpack the fit measures and the standardized estimates
  if (sim_fun_flag) {
    fun_list <- fit@funList
    npar <- length(fit@ParTable$lhs)
    if (!is.null(fit_measures)) {
      fit_mat <- t(vapply(fun_list, function(x) {
        if (is.null(x$fit)) {
          rep(as.numeric(NA), length(fit_measures))
        } else {
          x$fit
        }
      }, numeric(length(fit_measures))))
      if (length(fit_measures) == 1L) {
        fit_mat <- t(fit_mat)
      }
      colnames(fit_mat) <- fit_measures
      fit@meta$fit_measures <- fit_mat
    }
    if (!is.null(std_type)) {
      get_std <- function(what) {
        vapply(fun_list, function(x) {
          if (is.null(x$std) || length(x$std[[what]]) != npar) {
            rep(as.numeric(NA), npar)
          } else {
            x$std[[what]]
          }
        }, numeric(npar))
      }
      est_true_std <- pop$est_true_std
      if (length(est_true_std) != npar) {
        est_true_std <- rep(as.numeric(NA), npar)
      }
      fit@meta$std <- list(type = std_type, est = get_std("est"),
                           se = get_std("se"), est_true = est_true_std)
    }
    if (is.null(user_fun)) {
      fit@funList <- list()
    } else {
      fit@funList <- lapply(fun_list, "[[", "fun")
    }
  }

  # store 'true' parameters in meta$est_true
  fit@meta$est_true <- est_true

  # where do they come from?
  fit@meta$est_true_info <- est_true_info

  fit
}

# the fit measures of a single fitted model (a numeric vector, in the order
# of 'fit_measures'; NA if a fit measure is not available)
lav_simulate_fit_measures <- function(object, fit_measures = NULL) {
  out <- rep(as.numeric(NA), length(fit_measures))
  fm <- try(suppressMessages(suppressWarnings(
    fitMeasures(object, fit_measures))), silent = TRUE)
  if (is.numeric(fm)) {
    idx <- match(lav_keyword_canonical(fit_measures),
                 lav_keyword_canonical(names(fm)))
    if (anyNA(idx) && length(fm) == length(fit_measures)) {
      idx <- seq_along(fit_measures)
    }
    out[!is.na(idx)] <- as.numeric(fm)[idx[!is.na(idx)]]
  }
  out
}

# the standardized estimates (and their standard errors) of a single fitted
# model, one value for each row of the parameter table; NULL if it fails
lav_simulate_std <- function(object, type = "std.all", se = TRUE) {
  ss <- try(suppressMessages(suppressWarnings(standardizedSolution(object,
    type = type, se = se, zstat = FALSE, pvalue = FALSE, ci = FALSE,
    remove_eq = FALSE, remove_ineq = FALSE, remove_def = FALSE,
    remove_aux = FALSE))), silent = TRUE)
  if (!is.data.frame(ss) || nrow(ss) != length(object@ParTable$lhs)) {
    return(NULL)
  }
  out <- list(est = as.numeric(ss$est.std), se = NULL)
  if (se && !is.null(ss$se)) {
    out$se <- as.numeric(ss$se)
  }
  out
}

# the standardized 'true' values, given the 'true' values (est) of the
# parameters of a fitted model: plug in these values in the model matrices,
# and standardize; NULL if it fails
lav_simulate_std_from_est <- function(object, est = NULL, type = "std.all") {
  pt <- object@ParTable
  if (anyNA(est) || length(est) != length(pt$lhs)) {
    return(NULL)
  }
  out <- try({
    free_idx <- which(pt$free > 0L & !duplicated(pt$free))
    x <- est[free_idx][order(pt$free[free_idx])]
    object@Model <- lav_model_set_parameters(object@Model, x = x)
    object@ParTable$est <- est
    object@implied <- lav_model_implied(object@Model)
    lav_simulate_std(object, type = type, se = FALSE)$est
  }, silent = TRUE)
  if (!is.numeric(out) || length(out) != length(pt$lhs)) {
    return(NULL)
  }
  out
}

# is the data generating function one of the lavaan generators?
lav_simulate_is_lavaan_generator <- function(data_function = NULL) {
  known <- list(lav_data_simulate_old, lav_data_simulate, lavSimulateData,
                simulateData)
  any(vapply(known, identical, logical(1L), data_function))
}

# does the data generating function accept a 'return_fit' argument?
lav_simulate_has_return_fit <- function(data_function = NULL) {
  if ("return_fit" %in% names(formals(data_function))) {
    return(TRUE)
  }
  lav_simulate_is_lavaan_generator(data_function)
}

# the est_true= argument, as provided by the user: either a value for each
# row of the parameter table (no names), or a value for some parameters only
# (with names: the labels of the parameters, or their names as in coef())
#
# returns a list: full (logical), idx (rows of the parameter table), values
lav_simulate_est_true_user <- function(est_true = NULL, partable = NULL) {
  npar <- length(partable$lhs)
  if (is.null(names(est_true))) {
    if (length(est_true) != npar) {
      lav_msg_stop(gettextf(
        "est_true= has %1$s elements, but the parameter table of the analysis
         model has %2$s rows. Either provide a value for each row, or use a
         named vector to provide the values of some parameters only (the
         names are the labels of the parameters, or their names as shown by
         coef()).", length(est_true), npar))
    }
    return(list(full = TRUE, idx = seq_len(npar),
                values = as.numeric(est_true)))
  }

  # named vector
  user_names <- gsub("[[:space:]]+", "", names(est_true))
  pt_label <- partable$label
  if (is.null(pt_label)) {
    pt_label <- character(npar)
  }
  pt_name <- lav_pt_labels(partable, type = "user")
  pt_default <- paste(partable$lhs, partable$op, partable$rhs, sep = "")
  ngroups <- lav_pt_ngroups(partable)
  idx <- integer(0L)
  values <- numeric(0L)
  unknown <- character(0L)
  for (i in seq_along(user_names)) {
    this <- which(pt_label == user_names[i] & nzchar(pt_label))
    if (length(this) == 0L) {
      this <- which(pt_name == user_names[i])
    }
    if (length(this) == 0L && ngroups == 1L) {
      this <- which(pt_default == user_names[i])
    }
    if (length(this) == 0L) {
      unknown <- c(unknown, names(est_true)[i])
    } else {
      idx <- c(idx, this)
      values <- c(values, rep(as.numeric(est_true[i]), length(this)))
    }
  }
  if (length(unknown) > 0L) {
    lav_msg_stop(gettextf(
      "est_true= contains names that do not match a parameter of the
       analysis model: %s. Use the labels of the parameters, or their names
       as shown by coef().", lav_msg_view(unknown, "none")))
  }

  list(full = FALSE, idx = idx, values = values)
}

# remove elements from a list of arguments (both spellings: sample.cov and
# sample_cov)
lav_simulate_args_drop <- function(args = list(), drop = character(0L)) {
  if (length(args) == 0L) {
    return(args)
  }
  arg_names <- tolower(gsub(".", "_", names(args), fixed = TRUE))
  args[!arg_names %in% drop]
}

# population moments, from the (no-data) lavaan object of the population model
# (as returned by lavSimulateData(, return_fit = TRUE)); the result is a list
# with elements cov/mean/th/nobs; each element is a list with one element per
# group
#
# ordered variables: lavSimulateData() generates the latent responses (with
# mean mu and variance sigma2), and cuts them using the thresholds (tau);
# the population statistics are the standardized thresholds (tau - mu)/sigma
# (or tau/sigma, if the latent responses were centered first), and the
# correlations of the latent responses
lav_simulate_pop_moments_fit <- function(fit = NULL, ordered_center = TRUE) {
  if (fit@Data@nlevels > 1L) {
    return(gettext("multilevel data"))
  }
  if (isTRUE(fit@Options$conditional.x)) {
    return(gettext("the population model uses conditional.x = TRUE"))
  }
  lavpartable <- fit@ParTable
  ngroups <- fit@Data@ngroups
  group_values <- lav_pt_group_values(lavpartable)
  sigma_hat <- lav_model_sigma(lavmodel = fit@Model)
  mu_hat <- lav_model_mu(lavmodel = fit@Model)
  tau <- lavpartable$ustart
  if (is.null(tau) || anyNA(tau[lavpartable$op == "|"])) {
    tau <- lavpartable$est
  }

  out <- list(cov = vector("list", ngroups), mean = vector("list", ngroups),
              th = vector("list", ngroups), nobs = fit@Data@nobs)
  for (g in seq_len(ngroups)) {
    ov_names <- lav_pt_vnames(lavpartable, type = "ov",
                              group = group_values[g])
    ov_ord <- lav_pt_vnames(lavpartable, type = "ov.ord",
                            group = group_values[g])
    cov_g <- sigma_hat[[g]]
    mean_g <- as.numeric(mu_hat[[g]])
    if (length(mean_g) == 0L) {
      mean_g <- numeric(length(ov_names))
    }
    if (nrow(cov_g) != length(ov_names)) {
      return(gettext("the population model contains covariates that are not
                      part of the model-implied covariance matrix"))
    }
    dimnames(cov_g) <- list(ov_names, ov_names)
    names(mean_g) <- ov_names
    if (length(ov_ord) > 0L) {
      th_g <- vector("list", length(ov_ord))
      names(th_g) <- ov_ord
      for (o in ov_ord) {
        o_idx <- match(o, ov_names)
        o_sd <- sqrt(cov_g[o_idx, o_idx])
        th_idx <- which(lavpartable$op == "|" & lavpartable$lhs == o &
                        lavpartable$group == group_values[g])
        o_tau <- sort(tau[th_idx])
        if (!ordered_center) {
          o_tau <- o_tau - mean_g[o_idx]
        }
        th_g[[o]] <- o_tau / o_sd
        cov_g[o_idx, ] <- cov_g[o_idx, ] / o_sd
        cov_g[, o_idx] <- cov_g[, o_idx] / o_sd
        mean_g[o_idx] <- 0
      }
      out$th[[g]] <- th_g
    }
    out$cov[[g]] <- cov_g
    out$mean[[g]] <- mean_g
  }

  out
}

# population moments, as provided by the user (attribute "pop_moments"):
# check, and make sure that every element is a list (per group)
lav_simulate_pop_moments_user <- function(moments = NULL) {
  if (!is.list(moments) || is.null(moments$cov)) {
    return(gettext("the pop_moments attribute should be a list with (at
                    least) an element 'cov'"))
  }
  if (!is.list(moments$cov)) {
    moments$cov <- list(moments$cov)
    if (!is.null(moments$mean)) {
      moments$mean <- list(moments$mean)
    }
    if (!is.null(moments$th)) {
      moments$th <- list(moments$th)
    }
  }
  ngroups <- length(moments$cov)
  for (g in seq_len(ngroups)) {
    cov_g <- unclass(as.matrix(moments$cov[[g]]))
    if (is.null(colnames(cov_g))) {
      return(gettext("the 'cov' element of the pop_moments attribute has no
                      column names"))
    }
    rownames(cov_g) <- colnames(cov_g)
    moments$cov[[g]] <- cov_g
    if (!is.null(moments$mean[[g]]) && is.null(names(moments$mean[[g]]))) {
      names(moments$mean[[g]]) <- colnames(cov_g)
    }
    if (!is.null(moments$th[[g]]) &&
        (!is.list(moments$th[[g]]) || is.null(names(moments$th[[g]])))) {
      return(gettext("the 'th' element of the pop_moments attribute should
                      be a named list (one element per ordered variable)"))
    }
  }
  if (is.null(moments$mean)) {
    moments$mean <- vector("list", ngroups)
  }
  if (is.null(moments$th)) {
    moments$th <- vector("list", ngroups)
  }
  if (is.null(moments$nobs)) {
    moments$nobs <- as.list(rep(1000L, ngroups))
  }
  moments$nobs <- as.list(moments$nobs)
  if (length(moments$mean) != ngroups || length(moments$th) != ngroups ||
      length(moments$nobs) != ngroups) {
    return(gettext("the elements of the pop_moments attribute do not have
                    the same number of groups"))
  }

  moments[c("cov", "mean", "th", "nobs")]
}

# the 'true' values of the parameters of the analysis model: the analysis
# model is fitted to the population moments (see the top of this file)
#
# returns a list:
# - est_true: a numeric vector (one value per row of the parameter table),
#             or NULL (if the parameter table could not be constructed)
# - fit     : the analysis model, fitted to the population moments (or NULL)
# - moments : the population moments (or NULL)
# - info    : where do the values come from?
lav_simulate_est_true <- function(model = NULL, cmd = "sem",
                                  dotdotdot = list(),
                                  data_function = NULL,
                                  data_function_args = list(),
                                  est_true = NULL,
                                  est_true_nobs = 1e6L,
                                  ndat = 1000L,
                                  std_type = NULL) {
  out <- lav_simulate_est_true_auto(model = model, cmd = cmd,
    dotdotdot = dotdotdot, data_function = data_function,
    data_function_args = data_function_args, est_true = est_true,
    est_true_nobs = est_true_nobs, ndat = ndat, std_type = std_type)

  # values provided by the user (for some parameters only)
  user <- out$user
  if (!is.null(user) && !user$full) {
    out$est_true[user$idx] <- user$values
    out$info$nuser <- length(unique(user$idx))
    if (!is.null(out$fit) &&
        length(out$fit@ParTable$lhs) == length(out$est_true) &&
        !anyNA(out$est_true)) {
      out$fit@ParTable$est <- out$est_true
      out$fit@ParTable$start <- out$est_true
    }
    # the standardized 'true' values must be computed again
    if (!is.null(std_type)) {
      out$est_true_std <- NULL
      if (!is.null(out$fit)) {
        out$est_true_std <- lav_simulate_std_from_est(out$fit,
          est = out$est_true, type = std_type)
      }
    }
  }

  out
}

lav_simulate_est_true_auto <- function(model = NULL, cmd = "sem",
                                       dotdotdot = list(),
                                       data_function = NULL,
                                       data_function_args = list(),
                                       est_true = NULL,
                                       est_true_nobs = 1e6L,
                                       ndat = 1000L,
                                       std_type = NULL) {
  out <- list(est_true = NULL, est_true_std = NULL, fit = NULL,
              moments = NULL, user = NULL, info = list(source = "none"))

  # do not disturb the stream of random numbers: the replications are the
  # same, whether est_true= is provided or not
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
  } else {
    on.exit(suppressWarnings(rm(".Random.seed", envir = .GlobalEnv)),
            add = TRUE)
  }

  # 1. generate a single dataset
  probe_args <- data_function_args
  if (lav_simulate_has_return_fit(data_function)) {
    probe_args$return_fit <- TRUE
  }
  probe <- do.call(data_function, args = probe_args)

  # 2. the population moments
  reason <- NULL
  if (!is.null(attr(probe, "pop_moments"))) {
    moments <- lav_simulate_pop_moments_user(attr(probe, "pop_moments"))
  } else if (inherits(attr(probe, "fit"), "lavaan")) {
    ordered_center <- data_function_args$ordered_center
    if (is.null(ordered_center)) {
      ordered_center <- formals(data_function)$ordered_center
    }
    if (is.null(ordered_center) &&
        identical(data_function, lav_data_simulate_old)) {
      ordered_center <- FALSE
    }
    if (!is.logical(ordered_center)) {
      ordered_center <- TRUE
    }
    moments <- lav_simulate_pop_moments_fit(attr(probe, "fit"),
                                            ordered_center = ordered_center)
    # ordered data: the latent responses should be normal
    nonnormal <- c(unlist(data_function_args$skewness),
                   unlist(data_function_args$kurtosis))
    if (is.list(moments) && any(nonnormal != 0) &&
        any(lengths(moments$th) > 0L)) {
      moments <- gettext("ordered data, but the latent responses are not
                          normal")
    }
  } else {
    moments <- gettext("the data generating function does not provide the
                        population moments")
  }
  if (is.character(moments)) {
    reason <- moments
    moments <- NULL
  }
  attr(probe, "fit") <- NULL
  attr(probe, "pop_moments") <- NULL

  # 3. fit the analysis model to this dataset: we need the parameter table,
  #    and the options
  ref_args <- lav_simulate_args_drop(dotdotdot,
    c("data", "se", "test", "verbose", "debug"))
  fit_ref <- try(suppressWarnings(do.call(cmd, args = c(list(model = model,
    data = probe, se = "none", test = "none"), ref_args))), silent = TRUE)
  if (!inherits(fit_ref, "lavaan")) {
    msg <- gettext("unknown error")
    if (inherits(fit_ref, "try-error")) {
      msg <- conditionMessage(attr(fit_ref, "condition"))
    }
    lav_msg_stop(gettextf(
      "The analysis model could not be fitted to a generated dataset (the
       columns of this dataset are: %1$s). The error message was: %2$s",
      lav_msg_view(colnames(probe), "none"), msg))
  }
  pt_ref <- fit_ref@ParTable
  lavdata <- fit_ref@Data
  lavoptions <- fit_ref@Options
  ngroups <- lavdata@ngroups
  out$est_true <- rep(as.numeric(NA), length(pt_ref$lhs))

  # values provided by the user?
  if (!is.null(est_true)) {
    out$user <- lav_simulate_est_true_user(est_true, partable = pt_ref)
    if (out$user$full) {
      out$est_true <- out$user$values
      out$fit <- fit_ref
      if (!anyNA(out$est_true)) {
        out$fit@ParTable$est <- out$est_true
        out$fit@ParTable$start <- out$est_true
      }
      out$info <- list(source = "user")
      if (!is.null(std_type)) {
        out$est_true_std <- lav_simulate_std_from_est(fit_ref,
          est = out$est_true, type = std_type)
      }
      return(out)
    }
  }

  # 4. can we fit the analysis model to the population moments?
  ov_ord <- lavdata@ov$name[lavdata@ov$type == "ordered"]
  sample_cov <- sample_mean <- sample_th <- th_idx <-
    vector("list", ngroups)
  if (is.null(reason) && lavdata@nlevels > 1L) {
    reason <- gettext("multilevel data")
  }
  if (is.null(reason) && length(moments$cov) != ngroups) {
    reason <- gettext("the number of groups in the population does not
                       match the number of groups in the data")
  }
  if (is.null(reason)) {
    for (g in seq_len(ngroups)) {
      ov_names <- unique(c(lavdata@ov.names[[g]], lavdata@ov.names.x[[g]]))
      pop_ord <- names(moments$th[[g]])
      if (!all(ov_names %in% colnames(moments$cov[[g]]))) {
        reason <- gettext("some observed variables of the model are not part
                           of the population moments")
        break
      }
      if (!all(ov_ord[ov_ord %in% ov_names] %in% pop_ord) ||
          !all(pop_ord[pop_ord %in% ov_names] %in% ov_ord)) {
        reason <- gettext("the ordered variables of the model are not the
                           ordered variables of the population")
        break
      }
      sample_cov[[g]] <- moments$cov[[g]][ov_names, ov_names, drop = FALSE]
      if (is.null(moments$mean[[g]])) {
        sample_mean[[g]] <- numeric(length(ov_names))
        names(sample_mean[[g]]) <- ov_names
      } else {
        sample_mean[[g]] <- moments$mean[[g]][ov_names]
      }
      if (length(ov_ord) > 0L) {
        # thresholds (ordered) and means (numeric), in the order of the
        # variables
        th_g <- lapply(ov_names, function(v) {
          if (v %in% ov_ord) moments$th[[g]][[v]] else sample_mean[[g]][[v]]
        })
        idx_g <- lapply(seq_along(ov_names), function(j) {
          if (ov_names[j] %in% ov_ord) rep(j, length(th_g[[j]])) else 0L
        })
        # the names of the thresholds: y1|t1, y1|t2, ...
        names_g <- lapply(seq_along(ov_names), function(j) {
          if (ov_names[j] %in% ov_ord) {
            paste0(ov_names[j], "|t", seq_along(th_g[[j]]))
          } else {
            ov_names[j]
          }
        })
        sample_th[[g]] <- unlist(th_g, use.names = FALSE)
        th_idx[[g]] <- as.integer(unlist(idx_g))
        names(th_idx[[g]]) <- unlist(names_g)
      }
    }
  }

  # 5. fit the analysis model to the population moments
  fit_pop <- NULL
  categorical <- length(ov_ord) > 0L
  if (is.null(reason)) {
    # estimator: the weight matrix of (D)WLS is not available; use ULS
    # instead (same solution, if the model holds in the population)
    pop_estimator <- lavoptions$estimator
    if (categorical || pop_estimator %in% c("WLS", "DWLS", "PML", "MML")) {
      pop_estimator <- "ULS"
    }
    # sam(): the estimator= argument is passed on as is
    sam_flag <- !is.null(fit_ref@internal$sam.method)
    if (sam_flag) {
      pop_estimator <- NULL
    }
    # preserve the relative group sizes; the sample size itself plays no role
    nobs <- as.numeric(unlist(moments$nobs))
    nobs <- as.integer(round(nobs * max(1, 1e6 / sum(nobs))))
    pop_args <- lav_simulate_args_drop(dotdotdot, c("data", "sample_cov",
      "sample_mean", "sample_th", "sample_nobs", "sample_cov_rescale",
      if (!sam_flag) "estimator", "se", "test", "missing",
      "meanstructure", "fixed_x",
      "conditional_x", "group", "group_label", "cluster",
      "sampling_weights", "ordered", "nacov", "wls_v", "bootstrap",
      "baseline", "verbose", "debug", "do_fit"))
    if (ngroups == 1L) {
      sample_cov <- sample_cov[[1L]]
      sample_mean <- sample_mean[[1L]]
      sample_th <- sample_th[[1L]]
      th_idx <- th_idx[[1L]]
    }
    if (categorical) {
      attr(sample_th, "th.idx") <- th_idx
    } else {
      sample_th <- NULL
    }
    if (!categorical && !lavoptions$meanstructure) {
      sample_mean <- NULL
    }
    pop_args <- c(list(model = model, sample_cov = sample_cov,
      sample_mean = sample_mean, sample_th = sample_th, sample_nobs = nobs,
      sample_cov_rescale = FALSE, estimator = pop_estimator, se = "none",
      test = if (identical(pop_estimator, "ML")) "standard" else "none",
      missing = "listwise", meanstructure = lavoptions$meanstructure,
      fixed_x = lavoptions$fixed.x, conditional_x = lavoptions$conditional.x,
      baseline = FALSE), pop_args)
    pop_args <- pop_args[!vapply(pop_args, is.null, logical(1L))]
    fit_pop <- try(suppressWarnings(do.call(cmd, args = pop_args)),
                   silent = TRUE)
    if (!inherits(fit_pop, "lavaan")) {
      reason <- gettext("the analysis model could not be fitted to the
                         population moments")
      fit_pop <- NULL
    } else if (!isTRUE(lavInspect(fit_pop, "converged"))) {
      reason <- gettext("the analysis model did not converge when fitted to
                         the population moments")
      fit_pop <- NULL
    }
  }

  # 6. the 'true' values, in the order of the parameter table
  if (is.null(reason)) {
    pt_pop <- fit_pop@ParTable
    key <- function(pt) paste(pt$lhs, pt$op, pt$rhs, pt$block)
    if (!identical(key(pt_pop), key(pt_ref))) {
      reason <- gettext("the parameter table of the analysis model changes
                         if it is fitted to the population moments")
      fit_pop <- NULL
    } else {
      out$est_true <- pt_pop$est
    }
  }

  # no (usable) population moments: fit the analysis model to a single
  # large dataset
  if (!is.null(reason)) {
    mc <- lav_simulate_est_true_mc(model = model, cmd = cmd,
      dotdotdot = dotdotdot, data_function = data_function,
      data_function_args = data_function_args, probe = probe,
      pt_ref = pt_ref, est_true_nobs = est_true_nobs, ndat = ndat,
      std_type = std_type)
    if (is.character(mc)) {
      lav_msg_warn(gettextf(
        "The 'true' parameter values could not be determined automatically;
         they are set to NA. Use the est_true= argument to provide them.
         Population moments: %1$s. Large simulated dataset: %2$s.",
         reason, mc))
      return(out)
    }
    out$est_true <- mc$est_true
    out$est_true_std <- mc$est_true_std
    # (for the options, and the starting values)
    out$fit <- fit_ref
    if (!anyNA(mc$est_true)) {
      out$fit@ParTable$est <- mc$est_true
      out$fit@ParTable$start <- mc$est_true
    }
    out$info <- list(source = "montecarlo", estimator = lavoptions$estimator,
      nobs = mc$nobs, nobs_one = NROW(probe), reason = reason)
    return(out)
  }

  # 7. does the analysis model hold in the population? compare the
  #    population moments with the model-implied moments
  implied <- try(unlist(lavInspect(fit_pop, "implied")), silent = TRUE)
  observed <- try(unlist(lavInspect(fit_pop, "sampstat")), silent = TRUE)
  max_resid <- as.numeric(NA)
  if (is.numeric(implied) && is.numeric(observed) &&
      length(implied) == length(observed)) {
    max_resid <- max(abs(implied - observed))
  }
  rmsea <- as.numeric(NA)
  if (identical(pop_estimator, "ML") && isTRUE(max_resid > 1e-04)) {
    rmsea <- try(suppressWarnings(as.numeric(
      fitMeasures(fit_pop, "rmsea"))), silent = TRUE)
    if (!is.numeric(rmsea) || length(rmsea) != 1L) {
      rmsea <- as.numeric(NA)
    }
  }

  out$fit <- fit_pop
  out$moments <- moments
  if (!is.null(std_type)) {
    out$est_true_std <- lav_simulate_std(fit_pop, type = std_type,
                                         se = FALSE)$est
  }
  if (sam_flag) {
    pop_estimator <- lavoptions$estimator <- "SAM"
  }
  out$info <- list(source = "population", estimator = pop_estimator,
    estimator_analysis = lavoptions$estimator, max_resid = max_resid,
    misspecified = isTRUE(max_resid > 1e-04), rmsea = rmsea)

  out
}

# the 'true' values of the parameters of the analysis model, if no population
# moments are available: the analysis model is fitted to a single large
# dataset
#
# returns a list (est_true, nobs), or a character string (if it fails)
lav_simulate_est_true_mc <- function(model = NULL, cmd = "sem",
                                     dotdotdot = list(),
                                     data_function = NULL,
                                     data_function_args = list(),
                                     probe = NULL,
                                     pt_ref = NULL,
                                     est_true_nobs = 1e6L,
                                     ndat = 1000L,
                                     std_type = NULL) {
  nobs_one <- NROW(probe)
  if (!is.numeric(est_true_nobs) || length(est_true_nobs) != 1L ||
      !is.finite(est_true_nobs) || est_true_nobs < nobs_one) {
    return(gettext("est_true_nobs is smaller than the sample size"))
  }
  nrep <- as.integer(ceiling(est_true_nobs / nobs_one))

  # 1. generate a large dataset
  arg_names <- gsub(".", "_", names(data_function_args), fixed = TRUE)
  if (lav_simulate_has_return_fit(data_function) &&
      !"cluster_idx" %in% arg_names) {
    # a lavaan generator: increase the sample size
    big_args <- data_function_args
    nobs_idx <- match("sample_nobs", arg_names)
    if (is.na(nobs_idx)) {
      sample_nobs <- formals(lav_data_simulate)$sample_nobs
      big_args$sample_nobs <- sample_nobs * nrep
      names(big_args) <- gsub(".", "_", names(big_args), fixed = TRUE)
    } else {
      big_args[[nobs_idx]] <- big_args[[nobs_idx]] * nrep
    }
    big_data <- try(do.call(data_function, args = big_args), silent = TRUE)
    if (inherits(big_data, "try-error")) {
      return(gettext("the data generating function failed"))
    }
  } else {
    # stack many datasets
    # (at least 1000 datasets, if needed: the standard errors of the 'true'
    # values are then at most 0.032 times the standard errors of the
    # estimates)
    nrep <- min(nrep, max(1000L, as.integer(ndat)))
    cluster <- dotdotdot$cluster
    data_list <- vector("list", nrep)
    data_list[[1L]] <- as.data.frame(probe)
    for (i in seq_len(nrep)[-1L]) {
      data_list[[i]] <- as.data.frame(do.call(data_function,
                                              args = data_function_args))
    }
    if (length(unique(lapply(data_list, names))) != 1L) {
      return(gettext("the datasets do not contain the same variables"))
    }
    rep_id <- rep(seq_len(nrep), times = vapply(data_list, nrow, integer(1L)))
    big_data <- do.call("rbind", data_list)
    rm(data_list)
    # clusters: the cluster ids must be different in each dataset
    for (cl in cluster[cluster %in% names(big_data)]) {
      big_data[[cl]] <- as.integer(factor(paste(rep_id, big_data[[cl]])))
    }
  }
  attr(big_data, "fit") <- NULL
  attr(big_data, "pop_moments") <- NULL

  # 2. fit the analysis model
  big_args <- lav_simulate_args_drop(dotdotdot,
    c("data", "se", "test", "baseline", "verbose", "debug"))
  fit_big <- try(suppressWarnings(do.call(cmd, args = c(list(model = model,
    data = big_data, se = "none", test = "none", baseline = FALSE),
    big_args))), silent = TRUE)
  if (!inherits(fit_big, "lavaan")) {
    return(gettext("the analysis model could not be fitted"))
  }
  if (!isTRUE(lavInspect(fit_big, "converged"))) {
    return(gettext("the analysis model did not converge"))
  }

  # 3. the 'true' values, in the order of the parameter table (the large
  #    dataset may contain more categories (thresholds) than a single dataset)
  pt_big <- fit_big@ParTable
  key <- function(pt) paste(pt$lhs, pt$op, pt$rhs, pt$block)
  est_std <- NULL
  if (!is.null(std_type)) {
    est_std <- lav_simulate_std(fit_big, type = std_type, se = FALSE)$est
  }
  if (identical(key(pt_big), key(pt_ref))) {
    idx <- seq_along(pt_big$lhs)
  } else if (anyDuplicated(key(pt_big)) || anyDuplicated(key(pt_ref))) {
    return(gettext("the parameter table of the analysis model is different
                    for the large dataset"))
  } else {
    idx <- match(key(pt_ref), key(pt_big))
  }
  est_true <- pt_big$est[idx]
  est_true_std <- NULL
  if (!is.null(est_std)) {
    est_true_std <- est_std[idx]
  }

  list(est_true = est_true, est_true_std = est_true_std,
       nobs = NROW(big_data))
}
