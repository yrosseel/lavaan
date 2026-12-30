# lavRefit(): fit the model of a lavaan object again, to other data and/or
# with other options
#
# The supported way to 'put a new dataset in a fitted object': the model
# (the parameter table), the options, and the roles of the variables in the
# data (the grouping variable, the cluster variable, the sampling weights,
# the ordered variables) are taken from the object, so that the caller
# does not have to know how the object was created. The original call is
# not evaluated again (as update() does), and the object is not changed.
#
# The contract:
# - lavRefit(object, data = d) gives the same results as the original call
#   with data = d
# - the options in '...' replace the options of the object (as they were
#   stored after all the defaults were filled in); nothing is derived
#   again from them (eg, estimator = "MLR" does not change se and test)
# - start = "est" (or a numeric vector in the order of coef(object)),
#   together with do.fit = FALSE: the model is evaluated at these values
#   for the new data (eg, logLik() is the loglikelihood of the new data at
#   the estimates of the object)
#
# YR 30 Dec 2026: first version (experimental)

lavRefit <- function(object, data = NULL, ..., start = "default") { # nolint
  # check object
  if (!inherits(object, "lavaan")) {
    lav_msg_stop(gettextf(
      "%s must be a lavaan object.", "object"))
  }
  object <- lav_object_check_version(object)
  lav_refit_check_model(object, new_data = !is.null(data))

  lavdata <- object@Data
  lavoptions <- object@Options

  # the dots: sample statistics, or options
  dotdotdot <- list(...)
  dot_names <- names(dotdotdot)
  if (length(dotdotdot) > 0L &&
      (is.null(dot_names) || any(!nzchar(dot_names)))) {
    lav_msg_stop(gettext(
      "all the arguments in ... must be named."))
  }
  moment_args <- c("sample_cov", "sample_mean", "sample_th", "sample_nobs",
                   "wls_v", "nacov")
  dot_snake <- chartr(".", "_", dot_names)
  moment_idx <- which(dot_snake %in% moment_args)
  new_moments <- dotdotdot[moment_idx]
  names(new_moments) <- dot_snake[moment_idx]
  new_options <- dotdotdot[setdiff(seq_along(dotdotdot), moment_idx)]
  if (length(new_options) > 0L) {
    names(new_options) <- lav_option_names(names(new_options))
    bad_idx <- which(!names(new_options) %in% names(lav_options_default()))
    if (length(bad_idx) > 0L) {
      lav_msg_stop(ngettext(length(bad_idx),
        "unknown argument:", "unknown arguments:"),
        lav_msg_view(lav_msg_optnames(names(new_options)[bad_idx]),
                     "none", FALSE))
    }
    if (!is.null(new_options$start)) {
      lav_msg_stop(gettextf(
        "%1$s is an argument of %2$s; it can not be given twice.",
        "start", "lavRefit()"))
    }
    # the switches are handled by lavaan() itself
    switch_idx <- which(names(new_options) %in% c("warn", "verbose", "debug"))
    switches <- new_options[switch_idx]
    if (length(switch_idx) > 0L) {
      new_options <- new_options[-switch_idx]
    }
    lavoptions[names(new_options)] <- new_options
  } else {
    switches <- list()
  }
  if (!is.null(data) && length(new_moments) > 0L) {
    lav_msg_stop(gettextf(
      "%1$s and sample statistics (%2$s) can not be given together.",
      "data", lav_msg_view(names(new_moments), log_sep = "none")))
  }
  if (length(new_moments) > 0L && is.null(new_moments$sample_cov)) {
    lav_msg_stop(gettextf(
      "%1$s is needed if new sample statistics are given.", "sample_cov"))
  }

  # the model: the parameter table, without the results of the object
  lavpartable <- lav_refit_partable(object)

  # starting values
  if (!identical(start, "default") &&
      !is.null(object@ParTable$free.unrotated)) {
    # the estimates in the object are the rotated solution, which is not a
    # point in the parameter space of the (unrotated) model that is fitted
    lav_msg_stop(gettextf(
      "for models with rotated (EFA or ESEM) blocks, only %s is available.",
      "start = \"default\""))
  }
  lavoptions$start <- lav_refit_start(object, start = start,
                                      default = lavoptions$start)

  # the arguments of lavaan()
  args <- list(model = lavpartable, slot_options = lavoptions)
  if (!is.null(data)) {
    # new raw data: the roles of the variables are taken from the object
    if (lavdata@data.type != "full") {
      lav_msg_stop(gettext(
        "the object was not created from raw data; new sample statistics
         can be given instead (sample_cov, sample_mean, sample_nobs, ...)."))
    }
    args$data <- data
    args <- c(args, lav_refit_data_roles(object))
    # the groups keep their order, whatever the order of the rows in the
    # new data (the blocks of the parameter table belong to these groups)
    if (lavdata@ngroups > 1L && length(lavdata@group) > 0L &&
        is.null(lavoptions$group.label)) {
      args$slot_options$group.label <- lavdata@group.label
    }
  } else if (length(new_moments) > 0L) {
    args <- c(args, new_moments)
    if (is.null(args$sample_nobs)) {
      args$sample_nobs <- unlist(lavdata@nobs)
    }
  } else {
    # the same data
    args$slot_data <- lavdata
    if (lavdata@data.type != "full") {
      # no raw data: the sample statistics can not be computed again
      args$slot_sample_stats <- object@SampleStats
    }
  }
  args <- c(args, switches)

  out <- do.call(lavaan, args)

  # store the call of lavRefit(), not the internal call of lavaan()
  out@call <- match.call()

  out
}

# objects for which lavRefit() is not defined (yet)
lav_refit_check_model <- function(object, new_data = FALSE) {
  # sam(): several models, fitted in several steps
  if (!is.null(object@internal$sam.method)) {
    lav_msg_stop(gettext(
      "lavRefit() is not available (yet) for objects created by sam()."))
  }

  # the model was changed by lavaan() using the data (lagged variables for
  # panel data), or contains variables that are not in the parameter
  # table of the user (auxiliary variables)
  if (new_data) {
    call_names <- chartr(".", "_", names(object@call))
    if (any(call_names == "panel") && !is.null(object@call[["panel"]])) {
      lav_msg_stop(gettextf(
        "lavRefit() is not available (yet) with new data if the %s argument
         was used.", "panel"))
    }
    if (length(unlist(object@Data@ov.names.aux)) > 0L ||
        (any(call_names == "aux") && !is.null(object@call[["aux"]]))) {
      lav_msg_stop(gettextf(
        "lavRefit() is not available (yet) with new data if the %s argument
         was used.", "aux"))
    }
  }

  invisible(TRUE)
}

# the parameter table as the description of the model: the columns that
# contain results are removed, so that nothing that was computed from the
# old data is used for the new data (the starting values, the bounds and
# the values of the fixed.x parameters are computed again by lavaan())
lav_refit_partable <- function(object) {
  lavpartable <- as.list(object@ParTable)
  attr(lavpartable, "vnames") <- NULL
  # rotated (EFA or ESEM) blocks: the free column was changed after the
  # rotation; the model that was fitted is in free.unrotated
  if (!is.null(lavpartable$free.unrotated)) {
    lavpartable$free <- lavpartable$free.unrotated
  }
  result_cols <- c("est", "se", "start", "lower", "upper",
                   "est.unrotated", "se.unrotated", "free.unrotated",
                   "est.std", "se.std")
  bounds_user <- !is.null(object@Options$optim.bounds) ||
    (is.character(object@Options$bounds) &&
     object@Options$bounds != "none")
  if (!bounds_user) {
    # the bounds were given in the model syntax: keep them
    result_cols <- setdiff(result_cols, c("lower", "upper"))
  }
  lavpartable[names(lavpartable) %in% result_cols] <- NULL

  lavpartable
}

# starting values:
# - "default": the start option of the object (as in the original call)
# - "est": the estimates of the object
# - a numeric vector: the free parameters in the order of coef(object)
# the output is a value for the start option of lavaan(); the values of the
# fixed.x parameters (exo = 1) are never used: they depend on the data
lav_refit_start <- function(object, start = "default", default = "default") {
  lavpartable <- object@ParTable
  free_idx <- which(lavpartable$free > 0L)

  if (is.character(start) && length(start) == 1L) {
    start <- tolower(start)
    if (start == "default") {
      return(default)
    } else if (start != "est") {
      lav_msg_stop(gettextf(
        "%1$s must be %2$s, %3$s, or a numeric vector with the same length
         as coef(object).", "start", dQuote("default"), dQuote("est")))
    }
    est <- lavpartable$est
    if (is.null(est)) {
      lav_msg_stop(gettext("the object contains no parameter values."))
    }
  } else if (is.numeric(start)) {
    if (length(start) != length(free_idx)) {
      lav_msg_stop(gettextf(
        "%1$s must have the same length as coef(object): %2$s elements
         (found: %3$s).", "start", length(free_idx), length(start)))
    }
    if (!all(is.finite(start))) {
      lav_msg_stop(gettextf(
        "%s contains missing or infinite values.", "start"))
    }
    est <- lavpartable$est
    if (is.null(est)) {
      est <- rep(as.numeric(NA), length(lavpartable$lhs))
    }
    est[free_idx] <- as.numeric(start)
  } else {
    lav_msg_stop(gettextf(
      "%1$s must be %2$s, %3$s, or a numeric vector with the same length
       as coef(object).", "start", dQuote("default"), dQuote("est")))
  }

  # only the free parameters: the fixed values are in the parameter table,
  # and the fixed.x values are computed from the data
  est[-free_idx] <- as.numeric(NA)
  out <- list(lhs = lavpartable$lhs, op = lavpartable$op,
              rhs = lavpartable$rhs, group = lavpartable$group,
              est = est)
  if (!is.null(lavpartable$level)) {
    out$level <- lavpartable$level
  }

  out
}

# the roles of the variables in the data, as arguments of lavaan()
lav_refit_data_roles <- function(object) {
  lavdata <- object@Data
  out <- list()

  if (length(lavdata@group) > 0L) {
    out$group <- lavdata@group
  }
  if (length(lavdata@cluster) > 0L) {
    out$cluster <- lavdata@cluster
  }
  if (length(lavdata@ordered) > 0L) {
    out$ordered <- lavdata@ordered
  }
  if (length(lavdata@sampling.weights) > 0L) {
    out$sampling_weights <- lavdata@sampling.weights
  }
  # two-level models: the names of the weights are stored in Lp
  if (length(lavdata@Lp) > 0L && !is.null(lavdata@Lp[[1L]])) {
    unit_name <- lavdata@Lp[[1L]]$unit_weights_name
    if (is.null(out$sampling_weights) && !is.null(unit_name)) {
      out$sampling_weights <- unit_name
    }
    cluster_name <- lavdata@Lp[[1L]]$cluster_weights_name
    if (!is.null(cluster_name)) {
      out$sampling_weights_cluster <- cluster_name
    }
  }

  out
}
