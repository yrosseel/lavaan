# lavEvaluate(): evaluate a model at a given vector of free parameters
#
# The supported way to get model quantities (the model-implied statistics,
# their Jacobian, the objective function, its gradient, the constraint
# functions) at a parameter vector that is not the estimate, without
# optimizing, without evaluating the original data call again, and without
# changing (or returning) a lavaan object.
#
# The contract:
# - x has the length and the order of coef(object); these are also the
#   coordinates of the columns of lavTech(object, "delta"), and of the rows
#   of $k (and $k0) in lavInspect(object, "constraints"); this holds for
#   every constraint regime (also if simple equality constraints were
#   absorbed: x has one element for each free row of the parameter table)
# - lavEvaluate(object, x = coef(object), what = w) equals
#   lavTech(object, w) (for "fx": lavTech(object, "optim")$fx)
# - the constraints are not enforced
#
# YR 30 Dec 2026: first version (experimental)

lavEvaluate <- function(object, x = NULL, what = "implied") { # nolint
  # check object
  if (!inherits(object, "lavaan")) {
    lav_msg_stop(gettextf(
      "%s must be a lavaan object.", "object"))
  }
  object <- lav_object_check_version(object)
  object@ParTable <- lav_pt_set_cache(object@ParTable, object@pta)

  # check what
  if (!is.character(what) || length(what) == 0L) {
    lav_msg_stop(gettextf(
      "%s must be a character vector.", "what"))
  }
  what_orig <- what
  what <- lav_keyword_canonical(what)
  what_ok <- c("implied", "wls.est", "delta", "fx", "gradient", "ceq", "cin")
  bad_idx <- which(!what %in% what_ok)
  if (length(bad_idx) > 0L) {
    lav_msg_stop(gettextf(
      "unknown value for the %1$s argument: %2$s. The available quantities
       are: %3$s.", "what",
      lav_msg_view(what_orig[bad_idx], log_sep = "none"),
      lav_msg_view(gsub(".", "_", what_ok, fixed = TRUE),
                   log_sep = "none")))
  }

  # models that are not supported (yet)
  lav_evaluate_check_model(object, what = what)

  # check x
  lavmodel <- object@Model
  x_stored <- lav_inspect_coef(object, type = "free")
  if (is.null(x)) {
    x <- x_stored
  } else {
    if (!is.numeric(x)) {
      lav_msg_stop(gettextf("%s must be a numeric vector.", "x"))
    }
    x <- as.numeric(x)
    if (length(x) != length(x_stored)) {
      lav_msg_stop(gettextf(
        "%1$s must have the same length as coef(object): %2$s elements
         (found: %3$s).", "x", length(x_stored), length(x)))
    }
    if (!all(is.finite(x))) {
      lav_msg_stop(gettextf(
        "%s contains missing or infinite values.", "x"))
    }
  }

  # x -> model matrices; if simple equality constraints were absorbed, the
  # ('unco') index of the free rows of the parameter table is used, so that
  # x does not have to satisfy these constraints
  absorbed <- length(x) != lavmodel@nx.free
  if (absorbed && length(x) != lavmodel@nx.unco) {
    lav_msg_stop(gettext(
      "the length of coef(object) does not correspond to the number of
       free parameters in the internal model representation."))
  }
  lavmodel@GLIST <- lav_model_x2glist(lavmodel = lavmodel, x = x,
    type = if (absorbed) "unco" else "free")

  # a local copy of the object with the model matrices at x; the workers
  # of lavInspect() are used, so that the output has the same shape
  object@Model <- lavmodel

  out <- vector("list", length = length(what))
  names(out) <- gsub(".", "_", what, fixed = TRUE)
  for (i in seq_along(what)) {
    if (what[i] == "implied") {
      object@implied <- lav_model_implied(lavmodel)
      out[[i]] <- lav_inspect_implied(object)
    } else if (what[i] == "wls.est") {
      out[[i]] <- lav_inspect_wls_est(object)
    } else if (what[i] == "delta") {
      out[[i]] <- lav_inspect_delta(object)
    } else if (what[i] == "fx") {
      out[[i]] <- lav_evaluate_fx(object)
    } else if (what[i] == "gradient") {
      out[[i]] <- lav_inspect_grad(object)
      # PML: the optimizer divides the objective function by N, but
      # lavTech(object, "gradient") does not; here, the gradient is always
      # the gradient of "fx"
      if (object@Options$estimator == "PML") {
        out[[i]] <- out[[i]] / object@SampleStats@ntotal
      }
    } else if (what[i] == "ceq") {
      out[[i]] <- lav_evaluate_ceq(object, x = x, absorbed = absorbed)
    } else if (what[i] == "cin") {
      out[[i]] <- lav_evaluate_cin(object, x = x)
    }
  }

  # a single quantity: no list
  if (length(out) == 1L) {
    out <- out[[1L]]
  }

  out
}

# models for which the meaning of x (or of the output) is not defined yet
lav_evaluate_check_model <- function(object, what = "implied") {
  lavmodel <- object@Model
  lavoptions <- object@Options

  # EFA/ESEM with rotation: the stored estimates are rotated
  if (lavmodel@nefa > 0L && !is.null(lavoptions$rotation) &&
      lavoptions$rotation != "none") {
    lav_msg_stop(gettext(
      "lavEvaluate() is not available (yet) for models with rotated
       (EFA or ESEM) blocks."))
  }

  # data-defined parameters: the model depends on the data of each case
  if (lav_model_dv_flag(lavmodel)) {
    lav_msg_stop(gettext(
      "lavEvaluate() is not available (yet) for models with data-defined
       parameters."))
  }

  # two-level models: the rows of Delta for the means are not the
  # derivatives of the corresponding elements of wls.est (the within means
  # are folded into the between means); the order and the content of the
  # statistics have to be defined first
  if (any(what %in% c("wls.est", "delta")) && object@Data@nlevels > 1L) {
    lav_msg_stop(gettextf(
      "lavEvaluate() can not compute %1$s or %2$s (yet) for multilevel
       models; available: %3$s.", dQuote("wls_est"), dQuote("delta"),
      lav_msg_view(c("implied", "fx", "gradient", "ceq", "cin"),
                   log_sep = "none")))
  }

  # penalty terms: fx (as stored by the optimizer) includes the penalty
  # terms, the gradient of lavTech() does not
  if (any(what %in% c("fx", "gradient")) &&
      length(lavoptions$estimator.args$penalty) > 0L) {
    lav_msg_stop(gettext(
      "lavEvaluate() can not compute the objective function (or its
       gradient) (yet) if penalty terms are used."))
  }

  invisible(TRUE)
}

# the value of the objective function, as it is minimized by lavaan (and
# stored in lavTech(object, "optim")$fx)
lav_evaluate_fx <- function(object) {
  lavmodel <- object@Model
  lavsamplestats <- object@SampleStats

  if (lavmodel@estimator == "none" || length(lavsamplestats@cov) == 0L) {
    lav_msg_stop(gettext(
      "the objective function can not be computed: the object contains no
       data (or sample statistics), or estimator = \"none\"."))
  }

  current_verbose <- lav_verbose()
  if (lav_verbose(FALSE)) on.exit(lav_verbose(current_verbose), TRUE)
  fx <- lav_model_objective(
    lavmodel       = lavmodel,
    lavsamplestats = lavsamplestats,
    lavdata        = object@Data,
    lavcache       = object@Cache
  )
  # only for PML: divide by N (as in lav_model_est())
  if (object@Options$estimator == "PML") {
    fx <- fx / lavsamplestats@ntotal
  }

  as.numeric(fx)
}

# the values of the equality constraint functions (lhs - rhs): zero if a
# constraint holds; one element for each row of $ceq.jac in
# lavInspect(object, "constraints"); if simple equality constraints were
# absorbed (so that $ceq.jac has no rows): one element for each absorbed
# constraint (the parameter minus the first parameter it is equal to)
lav_evaluate_ceq <- function(object, x = NULL, absorbed = FALSE) {
  lavmodel <- object@Model

  if (absorbed) {
    partable <- object@ParTable
    free_idx <- partable$free[partable$free > 0L]
    dup_idx <- which(duplicated(free_idx))
    return(x[dup_idx] - x[match(free_idx[dup_idx], free_idx)])
  }

  ceq_fun <- lavmodel@ceq.function
  if (is.null(body(ceq_fun))) {
    return(numeric(0L))
  }
  as.numeric(ceq_fun(x))
}

# the values of the inequality constraint functions (the slack): not
# negative if a constraint holds; one element for each row of $cin.jac in
# lavInspect(object, "constraints") (the finite bounds first)
lav_evaluate_cin <- function(object, x = NULL) {
  cin_fun <- object@Model@cin.function
  if (is.null(body(cin_fun))) {
    return(numeric(0L))
  }
  as.numeric(cin_fun(x))
}
