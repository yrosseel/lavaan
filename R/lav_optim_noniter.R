# YR 19 September 2022
#
# Entry function to handle noniterative estimators


lav_optim_noniter <- function(lavmodel = NULL, lavsamplestats = NULL,
                              lavpartable = NULL, lavh1 = NULL,
                              lavdata = NULL, lavoptions = NULL) {
  lavpta <- lav_pt_attributes(lavpartable)
  lavpartable <- lav_pt_set_cache(lavpartable, lavpta)

  # no support for many things:
  # (the IV, JS/JSA and MGM estimators support multiple groups, including
  # cross-group equality constraints for measurement invariance)
  if (lavmodel@ngroups > 1L &&
      !lavoptions$estimator %in% c("IV", "JS", "JSA", "MGM")) {
    lav_msg_stop(gettext(
      "multiple groups not supported (yet) with optim_method = 'NONITER'."))
  }

  if (lavdata@nlevels > 1L) {
    lav_msg_stop(gettext(
      "multilevel not supported (yet) with optim_method = 'NONITER'."))
  }

  # no support (yet) for nonlinear constraints
  nonlinear_idx <- c(
    lavmodel@ceq.nonlinear.idx,
    lavmodel@cin.nonlinear.idx
  )
  if (length(nonlinear_idx) > 0L) {
    lav_msg_stop(gettext(
      "nonlinear constraints not supported (yet) with optim_method = 'NONITER'."
      ))
  }

  # no support (yet) for inequality constraints
  if (!lavmodel@cin.simple.only && !is.null(body(lavmodel@cin.function))) {
    lav_msg_stop(gettext(
    "inequality constraints not supported (yet) with optim_method = 'NONITER'."
    ))
  }

  # linear equality constraints are supported by the IV and JS/JSA
  # estimators (handled by a constrained system solve); the MGM estimator
  # handles SIMPLE (a == b) constraints among the loadings (which are
  # absorbed by ceq.simple and never reach ceq.linear.idx -- anything that
  # remains here is checked inside lav_cfa_guttman1952_internal); other
  # noniterative estimators do not (yet) support them
  if (length(lavmodel@ceq.linear.idx) > 0L &&
      !lavoptions$estimator %in% c("IV", "JS", "JSA", "MGM")) {
    lav_msg_stop(gettext(
      "equality constraints not supported (yet) with optim_method = 'NONITER'."
      ))
  }

  # extract current set of free parameters
  x_old <- lav_model_get_parameters(lavmodel)
  # npar <- length(x_old)


  # fabin?
  ok_flag <- FALSE
  if (lavoptions$estimator %in% c("FABIN2", "FABIN3")) {
    x <- try(lav_cfa_fabin_internal(
      lavmodel = lavmodel,
      lavsamplestats = lavsamplestats, lavpartable = lavpartable,
      lavoptions = lavoptions
    ), silent = TRUE)
  } else if (lavoptions$estimator == "MGM") {
    # no try(): the MGM checks raise informative errors (unsupported model
    # features) that should reach the user -- and stop the call -- rather
    # than being printed, followed by an object that silently contains the
    # starting values
    x <- lav_cfa_guttman1952_internal(
      lavmodel = lavmodel,
      lavsamplestats = lavsamplestats, lavpartable = lavpartable,
      lavdata = lavdata, lavh1 = lavh1,
      lavoptions = lavoptions
    )
  } else if (lavoptions$estimator == "BENTLER1982") {
    x <- try(lav_cfa_bentler1982_internal(
      lavmodel = lavmodel,
      lavsamplestats = lavsamplestats, lavpartable = lavpartable,
      lavoptions = lavoptions
    ), silent = TRUE)
  } else if (lavoptions$estimator %in% c("JS", "JSA")) {
    # no try(): the JS/JSA checks raise informative errors that should
    # reach the user, rather than a generic "estimation failed"
    x <- lav_sem_js_internal(
      lavmodel = lavmodel, lavh1 = lavh1,
      lavsamplestats = lavsamplestats, lavpartable = lavpartable,
      lavdata = lavdata,
      lavoptions = lavoptions
    )
  } else if (lavoptions$estimator == "BENTLER1982") {
    x <- try(lav_cfa_bentler1982_internal(
      lavmodel = lavmodel,
      lavsamplestats = lavsamplestats, lavpartable = lavpartable,
      lavoptions = lavoptions
    ), silent = TRUE)
  } else if (lavoptions$estimator == "IV") {
    x <- try(lav_sem_miiv_internal(
      lavmodel = lavmodel, lavdata = lavdata, lavh1 = lavh1,
      lavsamplestats = lavsamplestats, lavpartable = lavpartable,
      lavoptions = lavoptions
    ), silent = TRUE)
  } else {
    lav_msg_warn(
      gettextf("unknown (noniterative) estimator: %s
               (returning starting values)", lavoptions$estimator)
    )
    x <- NULL
  }
  if (is.null(x) || inherits(x, "try-error")) {
    x <- x_old
  } else {
    ok_flag <- TRUE
  }

  # closing
  fx <- 0
  attr(fx, "fx.group") <- rep(0, lavmodel@ngroups)
  if (ok_flag) {
    attr(x, "converged") <- TRUE
    attr(x, "warn.txt") <- ""
  } else {
    attr(x, "converged") <- FALSE
    attr(x, "warn.txt") <- "noniterative estimation failed"
  }
  attr(x, "iterations") <- 1L
  attr(x, "control") <- list()
  attr(x, "fx") <- fx

  x
}
