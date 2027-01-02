# # # # # # # # # # # # # # #
# # lavaan main function  # #
# # # # # # # # # # # # # # #
#
# main user-visible cfa/sem/growth functions
#
# initial version: YR 25/03/2009
# added lavoptions YR 02/08/2010
# major revision: YR 9/12/2010: - new workflow (since 0.4-5)
#                               - merge cfa/sem/growth functions
# YR 25/02/2012: changed data slot (from list() to S4); data@X contains data

# YR 26 Jan 2017: use '...' to capture the never-ending list of options
# YR 07 Feb 2023: add ov.order= argument
# HJ 18 Oct 2023: extend PML to allow sampling weights
# LDW 26 Feb 2024: split lavaan in smaller steps
# LDW June 2026: argument names in snake_case

lavaan <- function(
    # user specified model: can be syntax, parameter Table, ...
    model = NULL,
    # data (second argument, most used)
    data = NULL,
    # variable information
    ordered = NULL,
    # auxiliary observed variables (not part of the model)
    aux = NULL,
    # sampling weights
    sampling_weights = NULL,
    # summary data
    sample_cov = NULL,
    sample_mean = NULL,
    sample_th = NULL,
    sample_nobs = NULL,
    # multiple groups?
    group = NULL,
    # multiple levels?
    cluster = NULL,
    # long panel data? (id and time variable)
    panel = NULL,
    # constraints
    constraints = "",
    # user-specified variance matrices
    wls_v = NULL,
    nacov = NULL,
    # internal order of ov.names
    ov_order = "model",
    # cluster (level-2) sampling weights (two-level models only)
    sampling_weights_cluster = NULL,
    # full slots from previous fits
    slot_options = NULL,
    slot_par_table = NULL,
    slot_sample_stats = NULL,
    slot_data = NULL,
    slot_model = NULL,
    slot_cache = NULL,
    sloth1 = NULL,
    # options (dotdotdot)
    ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, TRUE)
  # start timer
  start_time0 <- proc.time()[3]
  timing <- list()
  timing$start_time <- start_time0

  # ------------- adapt parameters -----------------
  mc <- match.call(expand.dots = TRUE)
  temp <- lav_step00_parameters(
    matchcall = mc,
    syscall   = sys.call(), # to get main arguments without partial matching
    dotdotdot = dotdotdot
  )
  lavmc <- temp$mc
  dotdotdot <- temp$dotdotdot
  cluster <- lavmc$cluster
  rm(mc)

  # ------------- handling of warn/debug/verbose switches ----------
  if (!is.null(dotdotdot$debug)) {
    current_debug <- lav_debug()
    if (lav_debug(dotdotdot$debug))
      on.exit(lav_debug(current_debug), TRUE)
    dotdotdot$debug <- NULL
    if (lav_debug()) {
      dotdotdot$warn <- TRUE       # force warnings if debug
      dotdotdot$verbose <- TRUE    # force verbose if debug
    }
  }
  if (!is.null(dotdotdot$warn)) {
    current_warn <- lav_warn()
    if (lav_warn(dotdotdot$warn))
      on.exit(lav_warn(current_warn), TRUE)
    dotdotdot$warn <- NULL
  }
  if (!is.null(dotdotdot$verbose)) {
    current_verbose <- lav_verbose()
    if (lav_verbose(dotdotdot$verbose))
      on.exit(lav_verbose(current_verbose), TRUE)
    dotdotdot$verbose <- NULL
  }

  # ------------ random seed -----------------------
  # evaluate all the arguments first: they may use random numbers, for example
  # data = d[sample(nrow(d), replace = TRUE), ]; if the seed is stored before
  # they are evaluated, every call uses the same random numbers
  mget(setdiff(names(formals(lavaan)), "..."))
  # store current random seed (if any), it is restored at the end
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    temp_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    temp_seed <- NULL
  }

  # ------------ check data ------------------------
  temp <- lav_step00_checkdata(
    data        = data,
    dotdotdot   = dotdotdot,
    sample_cov  = sample_cov,
    sample_nobs = sample_nobs,
    sample_mean = sample_mean,
    sample_th   = sample_th,
    nacov       = nacov,
    wls_v       = wls_v,
    ov_order    = ov_order
  )
  data <- temp$data
  dotdotdot <- temp$dotdotdot
  sample_cov <- temp$sample_cov
  sample_nobs <- temp$sample_nobs
  sample_mean <- temp$sample_mean
  sample_th <- temp$sample_th
  nacov <- temp$nacov
  wls_v <- temp$wls_v
  ov_order <- temp$ov_order

  timing <- lav_add_timing(timing, "init")

  # ------------ ov.names 1 -----  initial flat model --------------------
  # if parser not specified, take default one
  if (is.null(dotdotdot$parser)) {
    opt_default <- lav_options_default()
    useparser <- opt_default$parser
  } else {
    useparser <- dotdotdot$parser
  }

  flat_model <- lav_step01_ovnames_initflat(
    slot_par_table   = slot_par_table,
    model            = model,
    dotdotdot_parser = useparser
  )
  # a level block labeled with the name of the cluster variable is the
  # between level, even if it comes first in the model syntax
  if (is.character(model) && is.character(cluster) && length(cluster) == 1L) {
    flat_model <- lav_syntax_reorder_levels(flat_model, between = cluster)
  }

  # ------------ long panel data ------------------------------------------
  # - two-level model: the data stay long, the id is the cluster variable,
  #   and the lagged variables (y[t-1]) are created; the likelihood is then
  #   conditional on the observed within-only covariates
  # - otherwise: long data -> wide data (one row per id)
  within_x_cond <- FALSE
  lagged <- attr(flat_model, "lagged")
  panel_twolevel <- !is.null(panel) && !is.null(flat_model$op) &&
    any(flat_model$op == ":" & tolower(flat_model$lhs) == "level")
  if (panel_twolevel) {
    temp <- lav_data_panel_long(
      data    = data,
      panel   = panel,
      lagged  = lagged,
      cluster = cluster,
      flat_model = flat_model
    )
    data <- temp$data
    cluster <- temp$cluster
    within_x_cond <- !is.null(lagged)
  } else if (!is.null(panel)) {
    if (!is.null(lagged)) {
      lav_msg_stop(gettextf(
        "panel=: a variable at an earlier occasion (such as %1$s[t-1]) in
        long data needs a two-level model (level: 1 and level: 2 blocks); in
        a single-level model, the data are reshaped to wide data, and the
        index must be bound, as in %1$s[t in 2:4] ~ %1$s[t-1].",
        lagged$var[1L]))
    }
    temp <- lav_data_panel(
      data             = data,
      panel            = panel,
      flat_model       = flat_model,
      ordered          = ordered,
      aux              = aux,
      group            = group,
      cluster          = cluster,
      sampling_weights = sampling_weights
    )
    data <- temp$data
    ordered <- temp$ordered
    aux <- temp$aux
  }

  # ------------ group blocks: match the labels with the data -------------
  # the "group:" blocks in the model syntax are matched with the groups in
  # the data by their labels (issue #678); this must come after the panel
  # data are reshaped (the order of the groups is the order in the data);
  # only a flat model (model syntax, or parsed model syntax, as in sam())
  # contains block identifiers
  if (is.null(slot_par_table) &&
      any(flat_model$op == ":" & tolower(flat_model$lhs) == "group")) {
    flat_model <- lav_syntax_reorder_groups(
      flat_model,
      group_label = lav_data_group_label(
        data        = data,
        group       = group,
        group_label = dotdotdot[["group.label", exact = TRUE]],
        sample_cov  = sample_cov,
        slot_data   = slot_data
      )
    )
  }

  # ------------ ov.names 1b ----- handle 'old way' for composites -------
  if (!is.null(dotdotdot[["composites", exact = TRUE]]) &&
     !dotdotdot[["composites", exact = TRUE]] &&
     any(flat_model$op == "<~")) {
    flat_model <- lav_step01_ovnames_composites(flat_model)
  }

  # ------------ ov.names 2 ------ handle ov_order -----------------------
  flat_model <- lav_step01_ovnames_ovorder(
    flat_model = flat_model,
    ov_order   = ov_order,
    data       = data,
    sample_cov = sample_cov,
    slot_data  = slot_data
  )

  # ------------ ov.names 3 ------- group blocks ------------------
  ngroups <- 1L # default value
  temp <- lav_step01_ovnames_group(
    flat_model = flat_model,
    ngroups    = ngroups
  )
  flat_model <- temp$flat_model
  ov_names <- temp$ov_names
  ov_names_x <- temp$ov_names_x
  ov_names_y <- temp$ov_names_y
  lv_names <- temp$lv_names
  group_values <- temp$group_values
  ngroups <- temp$ngroups

  # ------------ ov.names 4 ------ sanity checks ------------------
  lav_step01_ovnames_checklv(
    lv_names     = lv_names,
    ov_names     = ov_names,
    data         = data,
    sample_cov   = sample_cov,
    dotdotdot    = dotdotdot,
    slot_options = slot_options
  )

  # ------------ ov.names 5 ------ handle ov.names.l --------------
  temp <- lav_step01_ovnames_namesl(
    data         = data,
    cluster      = cluster,
    flat_model   = flat_model,
    group_values = group_values,
    ngroups      = ngroups
  )
  flat_model <- temp$flat_model
  ov_names_l <- temp$ov_names_l
  ov_names_l_condx <- temp$ov_names_l_condx

  # ------------ ov.names 6 ------ sanity check ordered --------------
  ordered_orig <- ordered
  ordered <- lav_step01_ovnames_ordered(
    ordered    = ordered,
    flat_model = flat_model,
    data       = data
  )
  timing <- lav_add_timing(timing, "ov.names")

  # ------------ auxiliary variables (FIML saturated correlates) ----------
  # if aux= is supplied and the user requests full-information ML, add the
  # auxiliary variables to the model as a block of 'saturated correlates'
  # (Graham, 2003): they become ordinary (endogenous) observed variables that
  # are freely correlated with each other and with every model variable, and
  # have a free mean. The (enlarged) model is then estimated with casewise
  # FIML, so the auxiliary variables affect the estimates and standard errors.
  # The auxiliary parameters are hidden from the default output. The two-stage
  # missing-data options use a different mechanism (see lav_data_aux_check()).
  aux_satcor         <- FALSE
  aux_fiml_attempted <- FALSE
  aux_names          <- character(0L)
  if (!is.null(aux)) {
    user_missing <- tolower(
      if (!is.null(dotdotdot$missing)) dotdotdot$missing else "")
    user_estimator <- toupper(
      if (!is.null(dotdotdot$estimator)) dotdotdot$estimator else "ML")
    # (the '.x' versions are the same estimator once the covariates are
    # random, which is the case here: we set fixed.x = FALSE below)
    is_fiml <- user_missing %in% c("ml", "fiml", "direct", "direct.ml",
                                   "ml.x", "fiml.x", "direct.x")
    is_ml_estimator <- user_estimator %in%
      c("", "DEFAULT", "ML", "MLR", "MLM", "MLMV", "MLMVS", "MLF")
    if (is_fiml && is_ml_estimator) {
      aux_fiml_attempted <- TRUE
      aux_names <- lav_aux_clean_names(
        aux = aux, data = data, ov_names = ov_names, ordered = ordered
      )
      if (length(aux_names) > 0L && isTRUE(dotdotdot$conditional.x)) {
        # the saturated correlates need random covariates (fixed.x = FALSE)
        lav_msg_stop(gettext(
          "auxiliary (aux) variables with missing = \"ml\" are not available
           if conditional_x = TRUE."))
      }
      if (length(aux_names) > 0L) {
        aux_satcor <- TRUE
        # add the saturated-correlates block to the (flat) model
        # (two-level: an auxiliary variable that does not vary within the
        # clusters is a between-level variable)
        aux_between <- character(0L)
        if (length(ov_names_l) > 0L && is.data.frame(data) &&
          is.character(cluster) && all(cluster %in% names(data))) {
          cluster_id <- interaction(data[cluster], drop = TRUE)
          for (a in aux_names) {
            within_var <- tapply(data[[a]], cluster_id, function(x) {
              x <- x[!is.na(x)]
              if (length(x) > 1L) max(x) - min(x) else 0
            })
            if (all(within_var == 0)) {
              aux_between <- c(aux_between, a)
            }
          }
        }
        flat_model <- lav_aux_satcor_flat(flat_model, aux_names, ov_names,
          ov_names_l = ov_names_l, aux_between = aux_between
        )
        # the observed variables per level
        if (length(ov_names_l) > 0L) {
          ov_names_l <- lapply(ov_names_l, function(x) {
            nl <- length(x)
            lapply(seq_len(nl), function(l) {
              if (l == nl) {
                unique(c(x[[l]], aux_names))
              } else {
                unique(c(x[[l]], setdiff(aux_names, aux_between)))
              }
            })
          })
        }
        # add the auxiliary variables to the observed variable names, so they
        # are read from the data and enter the FIML likelihood (endogenous)
        if (is.list(ov_names)) {
          ov_names   <- lapply(ov_names,   function(x) unique(c(x, aux_names)))
          ov_names_y <- lapply(ov_names_y, function(x) unique(c(x, aux_names)))
        } else {
          ov_names   <- unique(c(ov_names,   aux_names))
          ov_names_y <- unique(c(ov_names_y, aux_names))
        }
        # auxiliary means require a mean structure; auxiliary covariances with
        # exogenous covariates require fixed.x = FALSE
        dotdotdot$meanstructure <- TRUE
        dotdotdot$fixed.x       <- FALSE
        lav_msg_note(gettextf(
          "auxiliary (aux) variable(s) added to the model as saturated
           correlates (estimated with FIML and hidden from the output): %s",
          paste(aux_names, collapse = " ")))
      }
    }
  }

  # ------------ external instruments (estimator = "IV") ----------------
  # instruments supplied with the |~ operator that are NOT otherwise part of
  # the model are 'external' instruments. Like auxiliary variables, they must
  # be read from the data (so that their covariances with the model variables
  # are available to the 2SLS estimator), but they must NOT enter the
  # model-implied summary statistics. They are routed through the generic
  # extra-observed-variable channel (ov_names_aux -> lavData@aux); the IV
  # estimator then augments the covariance matrix with these columns (see
  # lav_sem_miiv.R).
  ext_iv_names <- character(0L)
  if (!aux_satcor) {
    user_estimator2 <- toupper(
      if (!is.null(dotdotdot$estimator)) {
        as.character(dotdotdot$estimator)[1L]
      } else "")
    if (identical(user_estimator2, "IV")) {
      ext_iv_names <- lav_iv_external_names(
        flat_model = flat_model, ov_names = ov_names, data = data)
    }
  }

  # ------------ definition variables (":~" definitions) -----------------
  # collect the data() variable names used in ":~" definitions; like
  # external instruments, they must be read from the data (routed through
  # the extra-observed-variable channel, lavData@aux), but they must NOT
  # enter the model-implied summary statistics
  dv_data_names <- character(0L)
  dv_data_names_all <- character(0L)
  dv_rhs <- character(0L)
  tmp_con_flat <- attr(flat_model, "constraints")
  if (!is.null(tmp_con_flat) && length(tmp_con_flat) > 0L) {
    con_ops <- sapply(tmp_con_flat, "[[", "op")
    dv_rhs <- unlist(lapply(tmp_con_flat[con_ops == ":~"], "[[", "rhs"))
  } else if (!is.null(flat_model$op)) {
    # flat_model is a full parameter table
    dv_rhs <- flat_model$rhs[flat_model$op == ":~"]
  }
  if (length(dv_rhs) > 0L && !is.null(data)) {
    # remember all data column names, so lav_pt_dv() can warn about bare
    # tokens in ":~" expressions that match a data column (forgotten
    # data() wrapper)
    attr(flat_model, "dv_data_cols") <- colnames(data)
    dv_data_names <- unique(unlist(lapply(dv_rhs, function(s) {
      lav_dv_expr_datavars(
        lav_pt_con_parse(s, gettext("parameter definition(s)"))[[1L]])
    })))
    missing_idx <- which(!dv_data_names %in% colnames(data))
    if (length(missing_idx) > 0L) {
      lav_msg_stop(gettextf(
        "definition variable(s) in ':~' expressions not found
        in the data: %s.",
        lav_msg_view(dv_data_names[missing_idx], "none")))
    }
    # all definition variables (for the case selection in lavData)
    dv_data_names_all <- dv_data_names
    # variables that are already part of the model are available anyway
    dv_data_names <- setdiff(dv_data_names, unlist(ov_names))
  }

  # ------------ lavoptions --------------------
  lavoptions <- lav_step02_options(
    slot_options      = slot_options,
    slot_data         = slot_data,
    within_x_cond     = within_x_cond,
    flat_model       = flat_model,
    ordered          = ordered,
    ordered_orig     = ordered_orig,
    sample_cov       = sample_cov,
    sample_mean      = sample_mean,
    sample_th        = sample_th,
    sample_nobs      = sample_nobs,
    ov_names_l       = ov_names_l,
    sampling_weights = sampling_weights,
    sampling_weights_cluster = sampling_weights_cluster,
    constraints      = constraints,
    group            = group,
    ov_names_x       = ov_names_x,
    ov_names_y       = ov_names_y,
    dotdotdot        = dotdotdot,
    cluster          = cluster,
    data             = data
  )
  # fixed.x = FALSE? set ov_names_x = character(0L)
  # new in 0.6-1
  if (!lavoptions$fixed.x) {
    ov_names_x <- character(0L)
  }
  timing <- lav_add_timing(timing, "Options")

  # ------------ external estimation backend ------------
  # lavaan prepares the model (as with do.fit = FALSE); the backend
  # estimates it, and its results are imported into the object at the end
  backend_descriptor <- NULL
  if (lavoptions$do.fit && !identical(lavoptions$backend, "lavaan")) {
    backend_descriptor <- lav_backend_resolve(lavoptions$backend)
    lavoptions$backend <- backend_descriptor$name # always a string
    lavoptions$do.fit <- FALSE
  } else if (is.function(lavoptions$backend)) {
    lavoptions$backend <- lav_backend_resolve(lavoptions$backend)$name
  }

  # ------------ auxiliary variables --------------
  # if the auxiliary variables were already added as saturated correlates
  # (FIML, see above), they are part of the model now; otherwise, validate
  # them for the EM-based (two-stage) channel (see lav_data_aux_check())
  if (aux_satcor) {
    ov_names_aux       <- character(0L)
    lavoptions$aux     <- aux_names
  } else if (aux_fiml_attempted) {
    # FIML saturated-correlates path was attempted, but no usable auxiliary
    # variables remained (already validated/warned above); nothing to do
    ov_names_aux <- character(0L)
  } else if (length(ext_iv_names) > 0L) {
    # external instruments (estimator = "IV"): route through the extra-ov
    # channel so they are read from the data, but keep them out of the model
    ov_names_aux <- ext_iv_names
  } else {
    ov_names_aux <- lav_data_aux_check(
      aux        = aux,
      data       = data,
      ov_names   = ov_names,
      ordered    = ordered,
      lavoptions = lavoptions
    )
  }
  # add the ":~" definition variables to the extra-observed-variable channel
  if (length(dv_data_names) > 0L) {
    ov_names_aux <- unique(c(ov_names_aux, dv_data_names))
  }

  # ------------ lavdata ------------------------
  temp <- lav_step03_data(
    slot_data         = slot_data,
    lavoptions       = lavoptions,
    ov_names         = ov_names,
    ov_names_y       = ov_names_y,
    group            = group,
    data             = data,
    cluster          = cluster,
    ov_names_x       = ov_names_x,
    ov_names_l       = ov_names_l,
    ov_names_l_condx = ov_names_l_condx,
    ov_names_aux     = ov_names_aux,
    ov_names_dv      = dv_data_names_all,
    ordered          = ordered,
    sampling_weights = sampling_weights,
    sampling_weights_cluster = sampling_weights_cluster,
    sample_cov       = sample_cov,
    sample_mean      = sample_mean,
    sample_th        = sample_th,
    sample_nobs      = sample_nobs,
    slot_par_table   = slot_par_table,
    ngroups          = ngroups,
    dotdotdot        = dotdotdot,
    flat_model       = flat_model,
    model            = model, # in case model is a lavaan object
    nacov            = nacov,
    wls_v            = wls_v,
    slot_sample_stats = slot_sample_stats
  )
  lavdata <- temp$lavdata
  lavoptions <- temp$lavoptions

  timing <- lav_add_timing(timing, "Data")

  # ------------ lavpartable -------------------
  temp <- lav_step04_pt(
    slot_par_table = slot_par_table,
    model          = model,
    flat_model     = flat_model,
    lavoptions     = lavoptions,
    lavdata        = lavdata,
    constraints    = constraints,
    meanstructure_explicit = isTRUE(dotdotdot$meanstructure)
  )
  lavoptions <- temp$lavoptions
  lavpartable <- temp$lavpartable
  # penalty terms that refer to pen() modifiers in the model syntax: do
  # they exist? (only checked if the options were specified by the user)
  if (is.null(slot_options) &&
      !is.null(lavoptions$estimator.args[["penalty"]])) {
    lav_penalty_check_partable(lavoptions = lavoptions,
                               lavpartable = lavpartable)
  }
  timing <- lav_add_timing(timing, "ParTable")

  # ------------ lavpta ------------------------
  # lavpta <- lav_lavaan_step04_pta(
  #   lavpartable = lavpartable,
  #   lavoptions  = lavoptions
  # )
  # timing <- lav_add_timing(timing, "lavpta")

  # ------------ lavsamplestats ---------------
  lavsamplestats <- lav_step05_samp(
    slot_sample_stats = slot_sample_stats,
    lavdata           = lavdata,
    lavoptions        = lavoptions,
    wls_v             = wls_v,
    nacov             = nacov,
    sample_cov        = sample_cov,
    sample_mean       = sample_mean,
    sample_th         = sample_th,
    sample_nobs       = sample_nobs,
    ov_names          = ov_names,
    ov_names_x        = ov_names_x,
    lavpartable       = lavpartable
  )
  timing <- lav_add_timing(timing, "SampleStats")

  # ------------ lavh1 ------------------------
  lavh1 <- lav_step06_h1(
    sloth1         = sloth1,
    lavoptions     = lavoptions,
    lavsamplestats = lavsamplestats,
    lavdata        = lavdata,
    lavpartable    = lavpartable
  )
  timing <- lav_add_timing(timing, "h1")

  # ------------ two-level WLS statistics -----
  # for two-level (D)WLS/ULS, the sample 'statistics' are the h1 estimates,
  # and their acov (Gamma) is the cluster-based sandwich; both can only be
  # computed once the h1 model has been estimated
  if (lavdata@nlevels > 1L &&
    lavoptions$estimator %in% c("WLS", "DWLS", "ULS") &&
    lavdata@data.type != "none") {
    if (lavoptions$.categorical) {
      # stage-wise (univariate + bivariate) estimation; this also
      # provides the 'h1' (unrestricted) implied statistics
      tmp <- lav_samp_wls_2l_cat(
        lavsamplestats = lavsamplestats,
        lavdata        = lavdata,
        lavoptions     = lavoptions
      )
      lavsamplestats <- tmp$lavsamplestats
      lavh1 <- tmp$lavh1
    } else {
      lavsamplestats <- lav_samp_wls_2l(
        lavsamplestats = lavsamplestats,
        lavh1          = lavh1,
        lavdata        = lavdata,
        lavoptions     = lavoptions
      )
    }
    timing <- lav_add_timing(timing, "wls2l")
  }

  # ------------ adapt marker ------------------
  # if the first indicator (the default marker) of a latent variable turns
  # out to be a poor item, warn (a very poor marker item often causes
  # convergence problems); only if bad.marker.switch = TRUE do we also
  # switch to a better marker. When switching, we keep the original
  # parameter table around: if the switched model fails to converge, we
  # retry with the original marker(s) further below, so that the
  # bad.marker.crit mechanism can never make convergence worse.
  lavpartable_orig <- lavpartable
  marker_switched  <- FALSE
  # composites use marker scaling (first weight fixed to 1) under BOTH
  # auto.fix.first and std.lv (see lav_partable_flat()), so the check must
  # also run when std.lv = TRUE and the model contains composites; the
  # 'clean default' guards in lav_pt_marker_adapt() keep reflective factors
  # (whose loadings are all free under std.lv) out of the check
  #
  # a switched marker can only take effect when the parameter table is
  # rebuilt from the model syntax (see lav_step04_pt()); if the user
  # provided a parameter table (or a fitted lavaan object), the rebuild
  # would return the original table unchanged, so we skip the check
  # altogether (this also keeps refits of a stored model -- which never had
  # a marker switch applied -- free of spurious warnings)
  marker_can_switch <- is.null(slot_par_table) &&
    (is.character(model) || inherits(model, "formula") ||
     (is.list(model) && !is.null(model$mod.idx) &&
      !is.null(attr(model, "modifiers"))))
  if (marker_can_switch &&
      (isTRUE(lavoptions$auto.fix.first) ||
       (isTRUE(lavoptions$std.lv) && any(lavpartable$op == "<~"))) &&
      lavoptions$bad.marker.crit > 0) {
    adapt <- lav_pt_marker_adapt(
      lavpartable = lavpartable,
      lavh1       = lavh1,
      lavoptions  = lavoptions,
      lavdata     = lavdata,
      threshold   = lavoptions$bad.marker.crit
    )
    if (!is.null(adapt)) {
      info_fac <- adapt$info[adapt$info$type == "factor", , drop = FALSE]
      info_comp <- adapt$info[adapt$info$type == "composite", , drop = FALSE]
      if (isTRUE(lavoptions$bad.marker.switch)) {
        if (nrow(info_fac) > 0L) {
          lav_msg_warn(gettextf(
            "the first indicator of the following latent variable(s) is a
             poor item; switching to another marker item (to set the metric)
             to avoid convergence problems; use bad_marker_switch = FALSE to
             only warn about this: %s",
            paste0(info_fac$lv, " (", info_fac$old, ", r = ",
                   sprintf("%.2f", info_fac$r.old), " -> ",
                   info_fac$new, ", r = ",
                   sprintf("%.2f", info_fac$r.new), ")", collapse = ", ")))
        }
        if (nrow(info_comp) > 0L) {
          lav_msg_warn(gettextf(
            "the first indicator of the following composite(s) has a (near)
             zero implied weight; switching to another marker indicator (to
             set the metric) to avoid convergence problems; use
             bad_marker_switch = FALSE to only warn about this: %s",
            paste0(info_comp$lv, " (", info_comp$old, ", w = ",
                   sprintf("%.2f", info_comp$r.old), " -> ",
                   info_comp$new, ", w = ",
                   sprintf("%.2f", info_comp$r.new), ")", collapse = ", ")))
        }
        # rebuild the parameter table using the new marker(s)
        temp <- lav_step04_pt(
          slot_par_table = slot_par_table,
          model          = model,
          flat_model     = flat_model,
          lavoptions     = lavoptions,
          lavdata        = lavdata,
          constraints    = constraints,
          marker         = adapt$marker
        )
        lavpartable <- temp$lavpartable
        marker_switched <- TRUE
      } else {
        # warn only: the model is left untouched
        if (nrow(info_fac) > 0L) {
          lav_msg_warn(gettextf(
            "the first indicator (the marker item) of the following latent
             variable(s) is a poor item (low corrected item-total
             correlation); this may lead to convergence problems; consider
             using a better indicator to set the metric, or set
             bad_marker_switch = TRUE to let lavaan switch the marker
             automatically (bad_marker_crit = 0 disables this check): %s",
            paste0(info_fac$lv, " (", info_fac$old, ", r = ",
                   sprintf("%.2f", info_fac$r.old), ")", collapse = ", ")))
        }
        if (nrow(info_comp) > 0L) {
          lav_msg_warn(gettextf(
            "the first indicator (the marker) of the following composite(s)
             has a (near) zero implied weight; this may lead to convergence
             problems; consider using another indicator to set the metric, or
             set bad_marker_switch = TRUE to let lavaan switch the marker
             automatically (bad_marker_crit = 0 disables this check): %s",
            paste0(info_comp$lv, " (", info_comp$old, ", w = ",
                   sprintf("%.2f", info_comp$r.old), ")", collapse = ", ")))
        }
      }
    }
  }

  # ------------ bounds + start + model + cache + optim ------------
  # steps 07-11 are wrapped in a local function so they can be re-run with the
  # original marker(s) as a fail-safe (see the marker switch above and the
  # retry just below)
  lav_bounds_to_optim <- function(lavpartable, timing) {
    # ------------ bounds ------------------------
    lavpartable <- lav_step07_bounds(
      lavoptions     = lavoptions,
      lavh1          = lavh1,
      lavdata        = lavdata,
      lavsamplestats = lavsamplestats,
      lavpartable    = lavpartable
    )
    timing <- lav_add_timing(timing, "bounds")

    # ------------ lavstart ----------------------
    lavpartable <- lav_step08_start(
      slot_model      = slot_model,
      lavoptions      = lavoptions,
      lavpartable     = lavpartable,
      lavsamplestats  = lavsamplestats,
      lavh1           = lavh1
    )
    # starting values for data-defined (":~") parameters and their
    # component ("dp") parameters (representative values; needs lavdata)
    if (any(lavpartable$op == ":~")) {
      lavpartable <- lav_start_dv(lavpartable, lavdata = lavdata)
    }
    timing <- lav_add_timing(timing, "start")

    # ------------ model -------------------------
    temp <- lav_step09_model(
      slot_model     = slot_model,
      lavoptions     = lavoptions,
      lavpartable    = lavpartable,
      lavsamplestats = lavsamplestats,
      lavdata        = lavdata
    )
    lavpartable <- temp$lavpartable
    lavmodel <- temp$lavmodel
    timing <- lav_add_timing(timing, "Model")

    # -------- lavcache ----------------------------------
    lavcache <- lav_step10_cache(
      slot_cache       = slot_cache,
      lavdata          = lavdata,
      lavmodel         = lavmodel,
      lavpartable      = lavpartable,
      lavoptions       = lavoptions,
      sampling_weights = sampling_weights
    )
    timing <- lav_add_timing(timing, "cache")

    # -------- est + lavoptim ----------------------------
    temp <- lav_step11_estoptim(
      lavdata        = lavdata,
      lavmodel       = lavmodel,
      lavcache       = lavcache,
      lavsamplestats = lavsamplestats,
      lavh1          = lavh1,
      lavoptions     = lavoptions,
      lavpartable    = lavpartable
    )
    timing <- lav_add_timing(timing, "optim")

    list(lavpartable = temp$lavpartable,
         lavmodel    = temp$lavmodel,
         lavcache    = lavcache,
         lavoptim    = temp$lavoptim,
         x           = temp$x,
         lavoptions  = temp$lavoptions,
         timing      = timing)
  }

  temp <- lav_bounds_to_optim(lavpartable, timing)

  # fail-safe: if we switched marker(s) but the model did not converge, retry
  # with the original marker(s). bad.marker.crit should never make convergence
  # worse: if the original (un-switched) model converges we keep that; if it
  # does not converge either, we still revert (so the result matches what
  # bad.marker.crit = 0 would have produced).
  if (marker_switched && !isTRUE(attr(temp$x, "converged"))) {
    temp_orig <- lav_bounds_to_optim(lavpartable_orig, temp$timing)
    if (isTRUE(attr(temp_orig$x, "converged"))) {
      lav_msg_note(gettext(
        "the model with the switched marker item(s) did not converge;
         reverting to the original marker item(s) (which did converge)."))
    } else {
      lav_msg_note(gettext(
        "the model with the switched marker item(s) did not converge;
         reverting to the original marker item(s)."))
    }
    temp <- temp_orig
  }

  # ---- MGM: optional data-driven cross-loading detection ----------------
  # when a fixed-to-zero loading is clearly nonzero (per the residual EPC + z
  # screen), free it and refit (steps 07-11), so the factor covariances are
  # not biased by the omitted cross-loading. Iterative forward search.
  if (lav_options_estimatorgroup(lavoptions$estimator) == "MGM" &&
      isTRUE(lavoptions$estimator.args[["crossload_detect"]])) {
    epc_cut <- lavoptions$estimator.args[["crossload_epc"]]
    z_cut   <- lavoptions$estimator.args[["crossload_z"]]
    max_cl  <- lavoptions$estimator.args[["crossload_max"]]
    freed <- character(0L)
    repeat {
      if (length(freed) >= max_cl) break
      cand <- try(lav_cfa_mgm_crossload_epc(lavmodel = temp$lavmodel,
        lavsamplestats = lavsamplestats, lavpartable = temp$lavpartable),
        silent = TRUE)
      if (inherits(cand, "try-error") || nrow(cand) == 0L) break
      cand <- cand[abs(cand$epc) > epc_cut & abs(cand$z) > z_cut, ,
        drop = FALSE]
      if (nrow(cand) == 0L) break
      top <- cand[1L, , drop = FALSE] # strongest |z|
      pt_new <- lav_cfa_mgm_partable_add(temp$lavpartable,
        data.frame(block = top$block, lhs = top$lhs, rhs = top$rhs,
          stringsAsFactors = FALSE))
      temp_new <- try(lav_bounds_to_optim(pt_new, temp$timing), silent = TRUE)
      if (inherits(temp_new, "try-error") || is.null(temp_new$x) ||
          anyNA(temp_new$x)) {
        break # keep the previous (converged) fit
      }
      temp <- temp_new
      freed <- c(freed, paste0(top$lhs, " =~ ", top$rhs))
    }
    if (length(freed) > 0L) {
      lav_msg_note(gettextf(
        "MGM cross-loading detection freed the following loading(s): %s.",
        paste(freed, collapse = ", ")))
    }
  }

  lavpartable <- temp$lavpartable
  lavmodel    <- temp$lavmodel
  lavcache    <- temp$lavcache
  lavoptim    <- temp$lavoptim
  x           <- temp$x
  timing      <- temp$timing
  if (!is.null(temp$lavoptions)) {
    # e.g., the (quiet) em -> nlminb fallback: record the optimizer
    # that was actually used
    lavoptions <- temp$lavoptions
  }

  # internal rescaling + missing data: the saturated (h1) results come
  # from the inner (well-scaled) fit, mapped back to the original
  # metric (the raw-metric saturated EM is unreliable for badly scaled
  # data)
  if (!is.null(lavoptions$.rescale.h1)) {
    lavh1 <- lavoptions$.rescale.h1
    lavoptions$.rescale.h1 <- NULL
  }

  # store eqs if present in x
  laveqs <- list()
  if (!is.null(attr(x, "eqs"))) {
    laveqs <- attr(x, "eqs")
  }

  # -------- lavimplied + lavloglik --------------------
  lavimplied <- lav_step12_implied(
    lavoptions = lavoptions,
    lavmodel   = lavmodel
  )
  timing <- lav_add_timing(timing, "implied")

  lavloglik <- lav_step12_loglik(
    lavcache = lavcache,
    lavoptions     = lavoptions,
    lavdata        = lavdata,
    lavsamplestats = lavsamplestats,
    lavh1          = lavh1,
    lavimplied     = lavimplied,
    lavmodel       = lavmodel
  )
  timing <- lav_add_timing(timing, "loglik")

  # ----------- lavvcov + lavboot -------------------
  temp <- lav_step13_vcov_boot(
    lavoptions     = lavoptions,
    lavmodel       = lavmodel,
    lavsamplestats = lavsamplestats,
    lavdata        = lavdata,
    lavpartable    = lavpartable,
    lavcache       = lavcache,
    lavimplied     = lavimplied,
    lavh1          = lavh1,
    x              = x
  )
  lavpartable <- temp$lavpartable
  lavvcov <- temp$lavvcov
  vcov <- temp$VCOV
  lavmodel <- temp$lavmodel
  lavboot <- temp$lavboot
  lav_monte_carlo <- temp$lav_monte_carlo

  timing <- lav_add_timing(timing, "vcov")

  # ----------- lavtest ----------
  lavtest <- lav_step14_test(
    lavoptions     = lavoptions,
    lavmodel       = lavmodel,
    lavsamplestats = lavsamplestats,
    lavdata        = lavdata,
    lavpartable    = lavpartable,
    lavcache       = lavcache,
    lavimplied     = lavimplied,
    lavh1          = lavh1,
    x              = x,
    vcov           = vcov,
    lavloglik      = lavloglik
  )
  timing <- lav_add_timing(timing, "test")

  # internal rescaling: the transient vcov/test hand-off slots must not
  # leak into the fitted object (or into the baseline/h1 refits below)
  lavoptions$.rescale.vcov <- NULL
  lavoptions$.rescale.test <- NULL

  # a requested (additional) Browne test that could not be computed was
  # dropped with a warning by lav_model_test(); remove it from the options
  # too, so that the internal refits below (baseline model, level-specific
  # fit measures) do not request -- and warn about -- it again
  browne_names <- c(
    "browne.residual.nt", "browne.residual.nt.model",
    "browne.residual.adf", "browne.residual.adf.model"
  )
  dropped_tests <- setdiff(intersect(lavoptions$test, browne_names),
                           names(lavtest))
  if (length(dropped_tests) > 0L) {
    lavoptions$test <- setdiff(lavoptions$test, dropped_tests)
  }

  # ----------- lavfit ----------
  lavfit <- lav_step14_fit(
    lavpartable = lavpartable,
    lavmodel    = lavmodel,
    lavimplied  = lavimplied,
    x           = x,
    vcov        = vcov,
    lavtest     = lavtest
  )
  timing <- lav_add_timing(timing, "Fit")

  # ----------- baseline ----------------------------
  lavbaseline <- lav_step15_baseline(
    lavoptions     = lavoptions,
    lavsamplestats = lavsamplestats,
    lavdata        = lavdata,
    lavcache       = lavcache,
    lavh1          = lavh1,
    lavpartable    = lavpartable
  )
  timing <- lav_add_timing(timing, "baseline")

  # ----------- rotation ---------------------------
  temp <- lav_step16_rotation(
    lavoptions     = lavoptions,
    lavmodel       = lavmodel,
    lavpartable    = lavpartable,
    lavh1          = lavh1,
    lavdata        = lavdata,
    x              = x,
    lavvcov        = lavvcov,
    vcov           = vcov,
    lavcache       = lavcache,
    lavimplied     = lavimplied,
    lavsamplestats = lavsamplestats
  )
  lavpartable <- temp$lavpartable
  lavmodel <- temp$lavmodel
  lavvcov <- temp$lavvcov
  # rotated bootstrap (se = "bootstrap" + rotation) is computed in step 16,
  # after the rotated parameter table exists; keep step 13's lavboot otherwise
  if (!is.null(temp$lavboot)) {
    lavboot <- temp$lavboot
  }
  # rotation information (per block, per efa set), stored in the @internal
  # slot below (see lavInspect(fit, "rotation"))
  lavrotation <- temp$lavrotation

  timing <- lav_add_timing(timing, "rotation")

  # ------ lavaan result  ----------------
  out <- lav_step17_lavaan(
    lavmc          = lavmc,
    timing         = timing,
    lavoptions     = lavoptions,
    lavpartable    = lavpartable,
    lavdata        = lavdata,
    lavsamplestats = lavsamplestats,
    lavmodel       = lavmodel,
    lavcache       = lavcache,
    lavfit         = lavfit,
    lavboot        = lavboot,
    lavoptim       = lavoptim,
    lavimplied     = lavimplied,
    lavloglik      = lavloglik,
    lavvcov        = lavvcov,
    lavtest        = lavtest,
    lavh1          = lavh1,
    lavbaseline    = lavbaseline,
    laveqs         = laveqs,
    start_time0    = start_time0,
    lav_monte_carlo = lav_monte_carlo
  )

  # ----------- rotation information (efa blocks only) ----------
  if (!is.null(lavrotation)) {
    out@internal$rotation <- lavrotation
  }

  # ----------- fit.by.level (multilevel only) ----------
  # fit the partially saturated models (one per level), providing
  # level-specific fit measures; see fitMeasures(..., level = )
  if (lavdata@nlevels > 1L && isTRUE(lavoptions$fit.by.level)) {
    fbl <- lav_object_fit_by_level(out)
    if (length(fbl) > 0L) {
      out@internal$fit.by.level <- fbl
    }
  }

  # external estimation backend: estimate, and import the results
  if (!is.null(backend_descriptor)) {
    out <- lav_backend_run(out, backend_descriptor,
                           args = lavoptions$backend.args)
    out@Options$do.fit <- TRUE # the object is fitted (needed by update(),
                               # and by the bootstrap refits)
    if (identical(lavoptions$se, "bootstrap")) {
      out <- lav_backend_bootstrap(out, lavoptions = lavoptions)
    }
    out@timing <- lav_add_timing(out@timing, "backend")
  }

  # restore random seed
  if (!is.null(temp_seed)) {
    assign(".Random.seed", temp_seed, envir = .GlobalEnv)             # nolint
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    # initially there was no .Random.seed, but we created one along the way
    # clean up
    remove(".Random.seed", envir = .GlobalEnv)
  }

  out
}
# # # # # #
# # cfa # #
# # # # # #
cfa <- function(
  model = NULL,
  data = NULL,
  ordered = NULL,
  aux = NULL,
  sampling_weights = NULL,
  sample_cov = NULL,
  sample_mean = NULL,
  sample_th = NULL,
  sample_nobs = NULL,
  group = NULL,
  cluster = NULL,
  panel = NULL,
  constraints = "",
  wls_v = NULL,
  nacov = NULL,
  ov_order = "model",
  sampling_weights_cluster = NULL,
  ...) {
  sc <- sys.call()
  sc[["model.type"]] <- quote("cfa")
  sc[["cmd"]] <- quote("cfa")
  # call mother function
  sc[[1L]] <- quote(lavaan::lavaan)
  eval(sc, parent.frame())
}
# # # # # #
# # sem # #
# # # # # #
sem <- function(
    model = NULL,
    data = NULL,
    ordered = NULL,
    aux = NULL,
    sampling_weights = NULL,
    sample_cov = NULL,
    sample_mean = NULL,
    sample_th = NULL,
    sample_nobs = NULL,
    group = NULL,
    cluster = NULL,
    panel = NULL,
    constraints = "",
    wls_v = NULL,
    nacov = NULL,
    ov_order = "model",
    sampling_weights_cluster = NULL,
    ...) {
  sc <- sys.call()
  sc[["model.type"]] <- quote("sem")
  sc[["cmd"]] <- quote("sem")
  # call mother function
  sc[[1L]] <- quote(lavaan::lavaan)
  eval(sc, parent.frame())
}
# # # # # # # #
# # growth  # #
# # # # # # # #
growth <- function(
    model = NULL,
    data = NULL,
    ordered = NULL,
    aux = NULL,
    sampling_weights = NULL,
    sample_cov = NULL,
    sample_mean = NULL,
    sample_th = NULL,
    sample_nobs = NULL,
    group = NULL,
    cluster = NULL,
    panel = NULL,
    constraints = "",
    wls_v = NULL,
    nacov = NULL,
    ov_order = "model",
    sampling_weights_cluster = NULL,
    ...) {
  sc <- sys.call()
  sc[["model.type"]] <- quote("growth")
  sc[["cmd"]] <- quote("growth")
  # call mother function
  sc[[1L]] <- quote(lavaan::lavaan)
  eval(sc, parent.frame())
}

# # # # # # # # # # # # # # # # # # #
# # help function lav_add_timing  # #
# # # # # # # # # # # # # # # # # # #
lav_add_timing <- function(timing, part) {
  # timing is a list with element start_time
  # this function adds an element with name as specified in parameter part
  # and the duration of the interval from start_time up to now
  # thereafter the element start_time is set to now (prepare for next call)
  # the adapted list is returned
  timenow <- proc.time()[3]
  timing[[part]] <- (timenow - timing$start_time)
  timing$start_time <- timenow

  timing
}
