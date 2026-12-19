lav_step02_options <- function(slot_options = NULL,
                                      slot_data = NULL,
                                      within_x_cond = FALSE,
                                      flat_model = NULL,
                                      ordered = NULL,
                                      ordered_orig = NULL,
                                      sample_cov = NULL,
                                      sample_mean = NULL,
                                      sample_th = NULL,
                                      sample_nobs = NULL,
                                      ov_names_l = NULL,
                                      sampling_weights = NULL,
                                      sampling_weights_cluster = NULL,
                                      constraints = NULL,
                                      group = NULL,
                                      ov_names_x = NULL,
                                      ov_names_y = NULL,
                                      dotdotdot = NULL,
                                      cluster = NULL,
                                      data = NULL) {
  # # # # # # # # # # # #
  # #  2. lavoptions  # #
  # # # # # # # # # # # #

  # if slot_options not NULL
  #   copy to lavoptions and modify categorical/clustered/multilevel
  #     inserting a "." in the first position
  #   if necessary, overwrite with values in dotdotdot and issue a warning
  #   check if all names in dotdotdot are possible options, if not *** error ***
  #   create complete option list (lav_options_default) and substitute values
  #     given in dotdotdot
  #   if data, slot_data and sample_cov NULL: opt$bounds = FALSE
  #   if slot_data$data.type != "full" or (slot_data and data = NULL):
  #     opt$missing = "listwise"
  #   set categorical mode ON if
  #     - an operator "|" (threshold) was used
  #     - data not NULL and one or more elements in ordered parameter
  #     - sample_th provided
  #     - at least one of the non-exogenous observed variables is "ordered"
  #       (ordered factor in R)
  #   if opt$estimator == "catml": set categorical mode OFF
  #       TODO: estimator = "CATML" isn't mentioned in lavOptions / estimator
  #             help text !?
  #   if cluster not NULL, set opt$.clustered TRUE and  *** error *** if
  #     categorical mode is ON
  #   opt$.multilevel = (length(ov.names.l) > 0L &&
  #                      length(ov.names.l[[1]]) > 1L)
  #   if sampling.weights not NULL en categorical mode OFF and opt$estimator
  #     in ("default", "ML", "PML")
  #     set opt$estimator to "MLR"
  #   if constraints present and estimator == "ML", set opt$information to
  #     c("observed", "observed")
  #   if there is an operator "~1" in flat_model and sample_mean not NULL,
  #     set opt$meanstructure TRUE
  #   if there are no exogenous variables but conditional.x explicitly
  #     requested: ** warning **
  #   if there are no exogenous variables set opt$conditional.x FALSE
  #   if there are no exogenous variables and fixed.x not explicitly requested,
  #     set opt$fixed.x to FALSE
  #   if allow.empty.cell and estimator not Bayes, issue a warning

  if (!is.null(slot_options)) {
    lavoptions <- slot_options

    # backwards compatibility
    if (!is.null(lavoptions$categorical)) {
      lavoptions$.categorical <- lavoptions$categorical
      lavoptions$categorical <- NULL
    }
    if (!is.null(lavoptions$clustered)) {
      lavoptions$.clustered <- lavoptions$clustered
      lavoptions$clustered <- NULL
    }
    if (!is.null(lavoptions$multilevel)) {
      lavoptions$.multilevel <- lavoptions$multilevel
      lavoptions$multilevel <- NULL
    }

    # but what if other 'options' are given anyway (eg 'start = ')?
    # give a warning!
    if (length(dotdotdot) > 0L) {
      dot_names <- names(dotdotdot)
      op_idx <- which(dot_names %in% names(slot_options))
      lav_msg_warn(gettext(
        "the following argument(s) override(s) the options in slot_options:"),
        paste(dot_names[op_idx], collapse = " ")
      )
      lavoptions[dot_names[op_idx]] <- dotdotdot[op_idx]
    }
  } else {
    if (lav_verbose()) {
      cat("lavoptions         ...")
    }

    # load default options
    opt <- lav_options_default()

    # catch unknown options
    ok_names <- names(opt)
    dot_names <- names(dotdotdot)
    wrong_idx <- which(!dot_names %in% ok_names)
    if (length(wrong_idx) > 0L) {
      # stop or warning?? stop for now (there could be more)
      lav_msg_stop(ngettext(length(wrong_idx),
        "unknown argument:", "unknown arguments:"),
        lav_msg_view(lav_msg_optnames(dot_names[wrong_idx]), "none", FALSE)
      )
    }

    # modifyList
    if (is.list(dotdotdot$rotation.args)) {
      dotdotdot$rotation.args <- lav_snake_case(dotdotdot$rotation.args)
      # presets of the agreement rotation (mg_agreement = "mgfr" or
      # "alignment"): fill in what the user did not supply
      dotdotdot <- lav_options_mg_agreement_preset(dotdotdot)
    }
    if (is.list(dotdotdot$alignment.args)) {
      dotdotdot$alignment.args <- lav_snake_case(dotdotdot$alignment.args)
    }
    if (is.list(dotdotdot$em.args)) {
      dotdotdot$em.args <- lav_snake_case(dotdotdot$em.args)
    }
    if (is.list(dotdotdot$em.h1.args)) {
      dotdotdot$em.h1.args <- lav_snake_case(dotdotdot$em.h1.args)
    }
    if (is.list(dotdotdot$gn.args)) {
      dotdotdot$gn.args <- lav_snake_case(dotdotdot$gn.args)
    }
    opt <- modifyList(opt, dotdotdot)

    # extract estimator
    if (is.list(opt$estimator)) {
      estimator <- opt$estimator$estimator
      # the name of the estimator may also be the first (unnamed) element,
      # eg estimator = list("ML", penalty = list(type = "log"))
      if (is.null(estimator) && length(opt$estimator) > 0L &&
          (is.null(names(opt$estimator)) || names(opt$estimator)[1] == "") &&
          is.character(opt$estimator[[1]])) {
        estimator <- opt$estimator[[1]]
      }
      if (is.null(estimator)) {
        estimator <- "default"
      }
    } else {
      estimator <- opt$estimator
    }

    # no data?
    if (is.null(slot_data) && is.null(data) && is.null(sample_cov)) {
      opt$bounds <- FALSE
    }

    # only sample moments?
    if (!is.null(slot_data) && !slot_data@data.type == "full") {
      opt$missing <- "listwise"
    } else if (is.null(slot_data) && is.null(data)) {
      opt$missing <- "listwise"
    }

    # categorical mode?
    opt$.categorical <- FALSE
    if (any(flat_model$op == "|")) {
      opt$.categorical <- TRUE
    } else if (!is.null(data) && length(ordered) > 0L) {
      opt$.categorical <- TRUE
    } else if (!is.null(sample_th)) {
      opt$.categorical <- TRUE
    } else if (is.data.frame(data)) {
      # first check if we can find ov.names.y in Data
      tmp_ov_names_y <- unique(unlist(ov_names_y))
      # remove possible interaction terms involving an y term
      int_idx <- grep(":", tmp_ov_names_y, fixed = TRUE)
      if (length(int_idx) > 0L) {
        tmp_ov_names_y <- tmp_ov_names_y[-int_idx]
      }
      idx_missing <- which(!(tmp_ov_names_y %in% names(data)))
      if (length(idx_missing)) {
        lav_msg_stop(
          gettext("missing observed variables in dataset:"),
          paste(tmp_ov_names_y[idx_missing], collapse = " ")
        )
      }
      if (any(sapply(data[, tmp_ov_names_y], inherits, "ordered"))) {
        opt$.categorical <- TRUE
      }
    }
    if (tolower(estimator) == "catml") {
      opt$.categorical <- FALSE
    }

    # IV/JS/MGM estimators: default to two-stage missing-data handling when
    # the data contain missing values among the modeled variables and the user
    # did not request a 'missing' option. (opt$missing is still "default" here;
    # it is resolved to "listwise" later in lav_options_set().) This must
    # happen before lav_options_set() so the two.stage option cascade
    # (meanstructure, information, ...) and lavData (no listwise deletion) are
    # set up correctly.
    if (toupper(estimator) %in% c("IV", "MIIV", "MIIV.2SLS", "JS", "JSA",
                                  "JAMES.STEIN", "JAMES.STEIN.AGGREGATED",
                                  "MGM", "GUTTMAN", "GUTMAN", "GUTMANN",
                                  "GUTTMAN1952") &&
        identical(opt$missing, "default") &&
        !opt$.categorical && is.data.frame(data)) {
      tmp_ov <- unique(c(unlist(ov_names_y), unlist(ov_names_x)))
      tmp_ov <- tmp_ov[tmp_ov %in% names(data)]
      if (length(tmp_ov) > 0L && anyNA(data[, tmp_ov, drop = FALSE])) {
        opt$missing <- "two.stage"
      }
    }

    # check for WLSMV estimator with NULL ordered= argument (new in 0.7-1)
    # to avoid unintentional use of WLSMV
    # we do this here, because we need the value of opt$.categorical
    if (!opt$.categorical && is.null(ordered_orig) && !estimator == "default") {
      estimator <- toupper(estimator)
      if (estimator %in% c("WLSM", "WLSMV", "DWLS")) {
        lav_msg_stop(gettextf(
        "Estimator %s is typically used with categorical data only. To use it
         with continuous data, please explicitly set the ordered= argument
         to FALSE.",
        dQuote(lav_options_estimatorgroup(estimator))))
      }
    }

    # clustered?
    if (length(cluster) > 0L) {
      opt$.clustered <- TRUE
      # categorical + clustered (single-level): cluster-robust SEs/test via
      # the cluster-aggregated Gamma in muthen1984() (issue #254). Multilevel
      # (nlevels > 1) categorical is still unsupported.
      multilevel <- length(ov_names_l) > 0L && length(ov_names_l[[1]]) > 1L
      if (opt$.categorical && multilevel &&
        toupper(estimator) != "PML" &&
        !lav_options_estimatorgroup(tolower(estimator)) %in%
          c("WLS", "DWLS", "ULS")) {
        lav_msg_stop(gettext(
          "multilevel + categorical data is only supported for the
          (D)WLS/ULS estimators (e.g., WLSMV) (for now)."))
      }
    } else {
      opt$.clustered <- FALSE
    }

    # multilevel?
    if (length(ov_names_l) > 0L && length(ov_names_l[[1]]) > 1L) {
      opt$.multilevel <- TRUE
    } else {
      opt$.multilevel <- FALSE
    }

    # random slopes (rv() modifier)?
    opt$.rv <- !is.null(flat_model$rv) && any(nchar(flat_model$rv) > 0L)

    # data-defined (":~") parameters? (flat_model is either a flat model
    # with the definitions in attr(, "constraints"), or a full partable)
    tmp_con <- attr(flat_model, "constraints")
    opt$.dv <- (!is.null(tmp_con) && length(tmp_con) > 0L &&
                any(vapply(tmp_con, "[[", "", "op") == ":~")) ||
               (!is.null(flat_model$op) && any(flat_model$op == ":~"))

    # lagged covariates in long panel data (panel=): condition on the
    # observed within-only covariates, using the random-slope kernel
    opt$.within_x_cond <- isTRUE(within_x_cond)

    # sampling weights? (internal flag; used when resolving estimator
    # defaults, e.g. the se/test defaults for continuous ULS)
    opt$.sampling.weights <- !is.null(sampling_weights)

    # cluster (level-2) sampling weights? (two-level models only)
    opt$.sampling.weights.cluster <- !is.null(sampling_weights_cluster)

    # sampling weights? force MLR
    # HJ 18/10/23: Except for PML
    # YR 17/06/26: only force se/test if the user did not explicitly
    #              request a value for them; if the user insists on a
    #              different se=/test=, we honor that choice
    # YR 03/10/26: not for two-stage missing data, which has its own
    #              (weighted) se/test (two.stage/robust.two.stage +
    #              satorra.bentler); see lav_options_set()
    # YR 28/11/26: the same holds for cluster (level-2) sampling weights
    if ((!is.null(sampling_weights) || !is.null(sampling_weights_cluster)) &&
      !opt$.categorical &&
      toupper(estimator) %in% c("DEFAULT", "ML", "PML") &&
      !any(tolower(opt$missing) == c("two.stage", "robust.two.stage"))) {
      if (opt$se != "none" && is.null(dotdotdot$se)) {
        opt$se <- "robust.huber.white"
      }
      if (opt$se != "none" && is.null(dotdotdot$test)) {
        opt$test <- "yuan.bentler.mplus"
        # new in 0.7-3: also add Browne's residual test by default; with
        # sampling weights the ADF-based version is needed (all NT
        # statistics, including the standard test, are inflated)
        if (toupper(estimator) != "PML" &&
            !opt$.clustered && !opt$.multilevel &&
            opt$missing %in% c("default", "listwise") &&
            !isTRUE(opt$conditional.x)) {
          opt$test <- c("yuan.bentler.mplus", "browne.residual.adf")
        }
      }
    }

    # constraints
    if (any(nchar(constraints) > 0L) && toupper(estimator) %in% c("ML")) {
      opt$information <- c("observed", "observed")
    }

    # meanstructure
    if (any(flat_model$op == "~1") || !is.null(sample_mean)) {
      opt$meanstructure <- TRUE
    }
    if (!is.null(group) && is.null(dotdotdot$meanstructure)) {
      opt$meanstructure <- TRUE
    }

    # conditional.x
    if ((is.list(ov_names_x) &&
      sum(sapply(ov_names_x, FUN = length)) == 0L) ||
      (is.character(ov_names_x) && length(ov_names_x) == 0L)) {
      # if explicitly set to TRUE, give warning
      if (is.logical(dotdotdot$conditional.x) && dotdotdot$conditional.x) {
        lav_msg_warn(gettext(
          "no exogenous covariates; conditional_x will be set to FALSE"))
      }
      opt$conditional.x <- FALSE
    }

    # fixed.x
    if ((is.list(ov_names_x) &&
      sum(sapply(ov_names_x, FUN = length)) == 0L) ||
      (is.character(ov_names_x) && length(ov_names_x) == 0L)) {
      # if explicitly set to TRUE, give warning
      if (is.logical(dotdotdot$fixed.x) && dotdotdot$fixed.x) {
        # ok, we respect this: keep fixed.x = TRUE
      } else {
        opt$fixed.x <- FALSE
      }
    }

    # allow.empty.cell
    if (opt$allow.empty.cell && opt$do.fit && toupper(estimator) != "BAYES") {
      lav_msg_warn(gettext(
        "allow_empty_cell is not intended to salvage estimation of this model,",
        " see ?lavOptions"))
    }

    # fill in remaining "default" values
    lavoptions <- lav_options_set(opt)

    # composites (the '<~' operator, composites = TRUE) + conditional.x:
    # the conditional (residual) moment machinery has no composite support
    # (yet); stop with a clean message here instead of failing later inside
    # the optimizer with a cryptic "non-conformable arrays" error. (With
    # composites = FALSE, the '<~' rows have already been rewritten as
    # regressions in step01, and this check does not apply.)
    if (isTRUE(lavoptions$conditional.x) && any(flat_model$op == "<~")) {
      lav_msg_stop(gettext(
        "conditional_x = TRUE is not supported (yet) for models with
         composites (the \"<~\" operator); please use
         conditional_x = FALSE."))
    }

    # composites + parameterization = "theta": the implicit-Delta chain
    # rule for the derived composite variances is not implemented (yet)
    if (identical(lavoptions$parameterization, "theta") &&
        any(flat_model$op == "<~")) {
      lav_msg_stop(gettext(
        "parameterization = \"Theta\" is not supported (yet) for models
         with composites (the \"<~\" operator); please use the (default)
         \"Delta\" parameterization."))
    }

    # correlation = TRUE with observed product (interaction) terms: the
    # product of standardized variables does not have unit variance, so the
    # product terms must keep a free variance (github issue #427). We turn
    # the full correlation structure into a partial one that standardizes
    # all observed variables except the product terms. (If the user listed
    # the variables explicitly, we leave that choice alone.)
    if (isTRUE(lavoptions$correlation) &&
        length(lavoptions$.correlation.ov) == 0L) {
      ov_int <- unique(unlist(lav_pt_vnames(flat_model, "ov.interaction")))
      if (length(ov_int) > 0L) {
        ov_all <- unique(unlist(lav_pt_vnames(flat_model, "ov")))
        lavoptions$.correlation.ov <- setdiff(ov_all, ov_int)
      }
    }

    # a rotation requested (rotation = or rotation.args =) for a model
    # without efa() blocks: there is nothing to rotate, and the request is
    # ignored (an explicit rotation = "none" is fine)
    efa_flag <- !is.null(flat_model$efa) && any(nchar(flat_model$efa) > 0L)
    # (note: [["rotation"]], as $rotation would partially match
    # rotation.args)
    if (!efa_flag && !is.null(dotdotdot[["rotation"]]) &&
        !identical(tolower(lavoptions$rotation), "none")) {
      lav_msg_warn(gettext(
        "the rotation= argument is ignored, because the model contains no
         efa() blocks. Use the efa() modifier in the model syntax (for
         example efa(\"block1\")*f1 =~ x1 + x2 + x3) to request a rotated
         (exploratory) solution."))
    } else if (!efa_flag && is.null(dotdotdot[["rotation"]]) &&
               !is.null(dotdotdot[["rotation.args"]]) &&
               length(dotdotdot[["rotation.args"]]) > 0L) {
      lav_msg_warn(gettext(
        "the rotation.args= argument is ignored, because the model contains
         no efa() blocks. Use the efa() modifier in the model syntax (for
         example efa(\"block1\")*f1 =~ x1 + x2 + x3) to request a rotated
         (exploratory) solution."))
    }

    # sample_cov looks like a correlation matrix (all variances are 1), but
    # the user did not say whether a correlation structure is intended:
    # note (an explicit correlation = FALSE silences this); this is a note
    # (not a warning), because several packages treat a warning as a
    # failure (tryCatch(warning = ), or options(warn = 2))
    if (is.null(data) && !is.null(sample_cov) && is.null(sample_th) &&
        is.null(dotdotdot$correlation) && !isTRUE(opt$correlation) &&
        !opt$.categorical && tolower(estimator) != "catml") {
      if (lav_sample_cov_is_cor(sample_cov)) {
        lav_msg_note(gettext(
          "The sample_cov argument appears to be a correlation matrix (all
           variances are 1), but the correlation= argument was not
           specified. If the intention is to analyze a correlation matrix,
           use correlation = TRUE. To analyze it as a covariance matrix
           (and to remove this note), set correlation = FALSE explicitly."))
      }
    }

    # store check.sigma.pd in lavaan_cache_env
    assign("opt_check_sigma_pd", opt$check.sigma.pd, lavaan_cache_env)

    if (lav_verbose()) {
      cat(" done.\n")
    }
  }

  lavoptions
}

# does sample_cov (a matrix, or a list of matrices) look like a correlation
# matrix: all variances equal to one (in every group)?
lav_sample_cov_is_cor <- function(sample_cov = NULL) {
  if (is.null(sample_cov)) {
    return(FALSE)
  }
  cov_list <- if (is.list(sample_cov)) sample_cov else list(sample_cov)
  unit_var <- vapply(cov_list, function(S) {
    is.matrix(S) && is.numeric(S) && nrow(S) > 1L &&
      all(is.finite(diag(S))) &&
      all(abs(diag(S) - 1) < sqrt(.Machine$double.eps))
  }, logical(1L))
  length(unit_var) > 0L && all(unit_var)
}
