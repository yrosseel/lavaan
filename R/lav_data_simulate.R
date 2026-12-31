# data simulation engine behind simulateData() / lavSimulateData()
#
# This file contains the single, unified engine and its workers:
#  - lav_data_simulate()     : the public router (single-level vs multilevel)
#  - lav_data_simulate_sl()  : single-level worker (the historical engine);
#                              continuous, single-level output is byte-identical
#                              to the long-standing simulateData() behaviour, and
#                              it also handles ov_var / skewness / kurtosis /
#                              standardized / mass / categorical data
#  - lav_data_simulate_ml()  : multilevel worker; calls lavaan() directly to
#                              obtain the model-implied moments per block, and
#                              supports two levels (optionally multigroup)
#  - lav_data_simulate_old() : deprecated thin wrapper kept for backward
#                              compatibility
#  - helper functions (cluster_idx handling, Vale-Maurelli nonnormal data, ...)

# ---------------------------------------------------------------------------
# lav_data_simulate(): the single, unified data-simulation engine behind
# simulateData() / lavSimulateData().
#
# It routes to one of two internal workers, but presents a single interface:
#  - multilevel requests  -> lav_data_simulate_ml() (model-implied moments per
#    block, via a lavaan fit; supports two levels, optionally multigroup)
#  - single-level requests -> lav_data_simulate_sl() (the historical engine;
#    supports ov_var, skewness/kurtosis, standardized, mass, ...). The
#    continuous, single-level output is byte-identical to the historical
#    simulateData() output.
#
# The signature mirrors the historical simulateData() signature (so existing
# code keeps working), plus 'cluster_idx' (multilevel) and 'ordered_center'.
# ---------------------------------------------------------------------------
lav_data_simulate <- function(model = NULL,
                              model_type = "sem",
                              # model modifiers
                              meanstructure = FALSE,
                              int_ov_free = TRUE,
                              int_lv_free = FALSE,
                              marker_int_zero = FALSE,
                              conditional_x = FALSE,
                              composites = TRUE,
                              fixed_x = FALSE,
                              orthogonal = FALSE,
                              std_lv = TRUE,
                              auto_fix_first = FALSE,
                              auto_fix_single = FALSE,
                              auto_var = TRUE,
                              auto_cov_lv_x = TRUE,
                              auto_cov_y = TRUE,
                              ...,
                              # data properties
                              sample_nobs = 500L,
                              ov_var = NULL,
                              group_label = NULL,
                              skewness = NULL,
                              kurtosis = NULL,
                              cluster_idx = NULL,
                              # control
                              seed = NULL,
                              empirical = FALSE,
                              mass = FALSE,
                              ordered_center = TRUE,
                              return_type = "data.frame",
                              return_fit = FALSE,
                              debug = FALSE,
                              standardized = FALSE) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, FALSE)

  multilevel <- !is.null(cluster_idx) || lav_simulate_is_multilevel(model)

  if (multilevel) {
    # ------- multilevel worker -------
    # the multilevel worker does not (yet) support these (single-level)
    # features; only warn when the user deviates from the defaults (NULL
    # for ov_var/skewness/kurtosis, FALSE for standardized/mass)
    if (!is.null(ov_var) || !is.null(skewness) || !is.null(kurtosis) ||
        !isFALSE(standardized) || !isFALSE(mass)) {
      lav_msg_warn(gettext(
        "arguments 'ov_var', 'skewness', 'kurtosis', 'standardized' and 'mass'
        are not supported for multilevel data and will be ignored"))
    }
    return_value <- do.call("lav_data_simulate_ml", c(
      list(model = model, cmd_pop = model_type,
      # forward the model modifiers to the population-model fit; the ML worker
      # forwards these straight to cmd_pop (sem/cfa/lavaan), which expect the
      # dotted lavOptions names (not the snake_case local variable names)
      "int.ov.free" = int_ov_free, "int.lv.free" = int_lv_free,
      # the covariates are always generated together with the other variables:
      # conditional.x = TRUE or FALSE describe the same population
      "marker.int.zero" = marker_int_zero, "conditional.x" = FALSE,
      composites = composites, "fixed.x" = fixed_x, orthogonal = orthogonal,
      "std.lv" = std_lv, "auto.fix.first" = auto_fix_first,
      "auto.fix.single" = auto_fix_single, "auto.var" = auto_var,
      "auto.cov.lv.x" = auto_cov_lv_x, "auto.cov.y" = auto_cov_y),
      dotdotdot,
      list(sample_nobs = sample_nobs, cluster_idx = cluster_idx,
      seed = seed, empirical = empirical, ordered_center = ordered_center,
      return_fit = return_fit, output = return_type)))
    return(return_value)
  }

  # ------- single-level worker -------
  do.call("lav_data_simulate_sl", c(
    list(model = model, model_type = model_type,
    meanstructure = meanstructure, int_ov_free = int_ov_free,
    int_lv_free = int_lv_free, marker_int_zero = marker_int_zero,
    conditional_x = conditional_x, composites = composites,
    fixed_x = fixed_x, orthogonal = orthogonal, std_lv = std_lv,
    auto_fix_first = auto_fix_first, auto_fix_single = auto_fix_single,
    auto_var = auto_var, auto_cov_lv_x = auto_cov_lv_x,
    auto_cov_y = auto_cov_y), dotdotdot,
    # note: 'group_label' is deliberately NOT threaded here. it is a vestigial
    # argument (never read by the single-level worker, and never has been), so
    # forcing it would be pointless -- and harmful: it lets a caller-supplied
    # lazy default such as 'paste("G", 1:ngroups)' (an idiom copied from old
    # lavaan, where 'ngroups' only existed internally) stay unevaluated, as it
    # did before the simulateData() refactor.
    list(sample_nobs = sample_nobs, ov_var = ov_var,
    skewness = skewness, kurtosis = kurtosis, seed = seed,
    empirical = empirical, mass = mass, return_type = return_type,
    return_fit = return_fit, debug = debug, standardized = standardized,
    ordered_center = ordered_center)))
}

# exported synonym
lavSimulateData <- lav_alias("lav_data_simulate")

# detect whether a model (syntax string or parameter table) is multilevel
lav_simulate_is_multilevel <- function(model = NULL) {
  if (is.null(model)) {
    return(FALSE)
  }
  if (is.character(model)) {
    txt <- paste(model, collapse = "\n")
    return(grepl("(^|\n)[ \t]*level[ \t]*:", txt))
  }
  if (is.list(model)) {
    if (!is.null(model$level)) {
      lev <- model$level[!is.na(model$level)]
      return(length(unique(lev[lev > 0L])) > 1L)
    }
  }
  FALSE
}

# multilevel data-simulation worker behind lav_data_simulate()
lav_data_simulate_ml <- function(model = NULL,
                              cmd_pop = "sem",
                              ...,
                              # data properties
                              sample_nobs = 1000L,
                              cluster_idx = NULL,
                              # control
                              seed = NULL,
                              empirical = FALSE,
                              ordered_center = TRUE,
                              # output
                              add_labels = TRUE,
                              return_fit = FALSE,
                              output = "data.frame") {
  if (!is.null(seed)) set.seed(seed)

  # dotdotdot
  dotdotdot <- list(...)
  dotdotdot_orig <- dotdotdot

  # remove/override some options
  dotdotdot$verbose <- FALSE
  dotdotdot$debug <- FALSE
  dotdotdot$data <- NULL
  dotdotdot$sample.cov <- NULL
  dotdotdot$do.fit <- NULL

  # always use meanstructure = TRUE
  dotdotdot$meanstructure <- TRUE

  # helper to 'fit' the (no-data) population model; for multigroup models that
  # are only defined via c() modifiers, lavaan needs sample_nobs to know the
  # number of groups, so we retry with sample_nobs if the first attempt fails
  fit_pop_model <- function(dd) {
    out <- tryCatch(do.call(cmd_pop, args = c(list(model = model), dd)),
                    error = function(e) e)
    if (inherits(out, "error")) {
      out <- do.call(cmd_pop, args = c(list(model = model,
                                            sample_nobs = sample_nobs), dd))
    }
    out
  }

  # 'fit' population model: first pretend we generate continuous data only
  # (so the model-implied moments are the latent-response moments)
  dotdotdot_con <- dotdotdot
  dotdotdot_con$ordered <- NULL
  fit_con <- fit_pop_model(dotdotdot_con)

  # categorical? refit keeping the 'ordered' argument, to obtain thresholds
  if (!is.null(dotdotdot_orig$ordered) || fit_con@Model@categorical) {
    fit_pop <- fit_pop_model(dotdotdot)
  } else {
    fit_pop <- fit_con
  }

  # extract model implied statistics and data slot
  # NOTE: use delta = FALSE so that (for categorical data) we obtain the
  # *unscaled* latent-response covariances. The delta scaling standardizes
  # each block's variances to 1 for the WLS sample statistics, but for data
  # generation we need the actual within/between latent-response covariances,
  # so that y* = y*(within) + y*(between) has the correct variance
  # decomposition and the thresholds cut it correctly. For continuous data,
  # delta is the identity and this has no effect.
  lavimplied  <- lav_model_implied(fit_con@Model, delta = FALSE)
  if (fit_con@Model@categorical && fit_con@Model@meanstructure) {
    # the model syntax contains thresholds: lav_model_mu() sets the means of
    # the ordered variables to zero, but we need the means of the latent
    # responses
    lavmodel_con <- fit_con@Model
    lavmodel_con@categorical <- FALSE
    lavimplied$mean <- lav_model_mu(lavmodel_con)
  }
  lavdata     <- fit_pop@Data
  lavmodel    <- fit_pop@Model
  lavpartable <- fit_pop@ParTable
  lavoptions  <- fit_pop@Options

  # number of groups/levels/blocks
  ngroups <- lav_pt_ngroups(lavpartable)
  nblocks <- lav_pt_nblocks(lavpartable)
  nlevels <- lavdata@nlevels

  # check/expand the sample_nobs and cluster_idx arguments
  tmp <- lav_data_simulate_nobs(sample_nobs = sample_nobs,
                                cluster_idx = cluster_idx,
                                ngroups = ngroups, nblocks = nblocks,
                                nlevels = nlevels)
  sample_nobs <- tmp$sample_nobs
  cluster_idx <- tmp$cluster_idx

  # check if ov.names are the same for each group
  if (ngroups > 1L) {
    N1 <- lavdata@ov.names[[1]]
    if (!all(sapply(lavdata@ov.names, function(x) all(x %in% N1)))) {
      if (output == "data.frame") {
        output <- "matrix"
        lav_msg_warn(gettext(
          "groups do not contain the same set of variables; changing output=
          argument to \"matrix\""))
      }
    }
  }

  # prepare data containers
  X <- vector("list", length = nblocks)

  # generate data per BLOCK
  for (b in seq_len(nblocks)) {
    COV <- lavimplied$cov[[b]]
    MU  <- lavimplied$mean[[b]]

    # if empirical = TRUE, rescale by N/(N-1), so that estimator = ML returns
    # exact results
    if (empirical) {
      if (sample_nobs[b] < NCOL(COV)) {
        lav_msg_stop(gettextf(
          "empirical = TRUE requires sample_nobs (= %1$s) to be larger than the
          number of variables (= %2$s) in block = %3$s",
          sample_nobs[b], NCOL(COV), b))
      }
      if (nlevels > 1L && (b %% nlevels == 1L)) {
        COV <- COV * sample_nobs[b] / (sample_nobs[b] - sample_nobs[b + 1])
      } else {
        COV <- COV * sample_nobs[b] / (sample_nobs[b] - 1)
      }
    }

    # generate normal data (using sign-invariant method for reproducibility)
    tmp <- try(lav_mvrnorm(
      n = sample_nobs[b],
      mu = MU, sigma_1 = COV, empirical = empirical),
      silent = TRUE)

    if (inherits(tmp, "try-error")) {
      # something went wrong; most likely: non-positive COV?
      ev <- eigen(COV, symmetric = TRUE, only.values = TRUE)$values
      if (any(ev < 0)) {
        lav_msg_stop(gettextf(
          "model-implied covariance matrix is not positive-definite in block =
          %1$s; smallest eigen value = %2$s; change the model parameters.",
          b, round(min(ev), 5)))
      } else {
        lav_msg_stop(gettextf("data generation failed for block = %s", b))
      }
    } else {
      X[[b]] <- unname(tmp)
    }
  } # block

  if (output == "block") {
    return(X)
  }

  # if multilevel, make a copy, and create X[[g]] per group
  if (nlevels > 1L) {
    x_block <- X
    X <- vector("list", length = ngroups)
  }

  # assemble data per group
  group_values <- lav_pt_group_values(lavpartable)
  for (g in 1:ngroups) {
    # multilevel?
    if (nlevels > 1L) {
      # which block?
      bb <- (g - 1) * nlevels + 1L

      Lp <- lavdata@Lp[[g]]
      p_tilde <- length(lavdata@ov.names[[g]])
      tmp1 <- matrix(0, nrow(x_block[[bb]]), p_tilde + 1L) # one extra column
      tmp2 <- matrix(0, nrow(x_block[[bb]]), p_tilde + 1L) # for the clus id

      # level 1
      tmp1[, Lp$ov.idx[[1]]] <- x_block[[bb]]

      # level 2 (expand cluster-level values to the level-1 units)
      tmp2[, Lp$ov.idx[[2]]] <- x_block[[bb + 1L]][cluster_idx[[g]], ,
                                                   drop = FALSE]
      # final
      X[[g]] <- tmp1 + tmp2

      # cluster id
      X[[g]][, p_tilde + 1L] <- cluster_idx[[g]]
    }

    # add variable names?
    if (add_labels) {
      if (nlevels > 1L) {
        colnames(X[[g]]) <- c(lavdata@ov.names[[g]], "cluster")
      } else {
        colnames(X[[g]]) <- lavdata@ov.names[[g]]
      }
    }

    # any categorical variables?
    ov_ord <- lav_object_vnames(fit_pop, "ov.ord", group = group_values[g])
    if (is.list(ov_ord)) {
      # multilevel -> use within level only
      ov_ord <- ov_ord[[1L]]
    }
    if (length(ov_ord) > 0L) {
      ov_names <- lavdata@ov.names[[g]]

      # which block?
      bb <- (g - 1) * nlevels + 1L

      # th/names
      # use delta = FALSE: the thresholds must be on the same (unscaled)
      # latent-response scale as the generated y* data (see the delta = FALSE
      # note where lavimplied is computed above)
      th__val <- as.numeric(lav_model_th(lavmodel = fit_pop@Model,
                                        delta = FALSE)[[bb]])
      if (length(lavmodel@num.idx[[bb]]) > 0L) {
        num_idx <- which(lavmodel@th.idx[[bb]] == 0)
        th__val <- th__val[-num_idx]
      }
      th_names <- fit_pop@pta$vnames$th[[bb]]
      th__names <- sapply(strsplit(th_names, split = "|", fixed = TRUE),
                         "[[", 1L)

      # multilevel: the thresholds are parameters of the between level (they
      # are fixed to zero in the within level)
      if (nlevels > 1L) {
        th_b_names <- fit_pop@pta$vnames$th[[bb + 1L]]
        th_b_val <- lav_m07_th_raw(lavmodel)[[bb + 1L]]
        th_b_val <- th_b_val[lavmodel@th.idx[[bb + 1L]] > 0L]
        th_b_idx <- match(th_names, th_b_names)
        th__val[!is.na(th_b_idx)] <- th_b_val[th_b_idx[!is.na(th_b_idx)]]
      }

      # use thresholds to cut
      for (o in ov_ord) {
        o_idx  <- which(o == ov_names)
        th_idx <- which(o == th__names)
        th_val <- c(-Inf, sort(th__val[th_idx]), +Inf)
        tmp <- X[[g]][, o_idx]
        if (ordered_center) {
          # center first (so the cut also works when the model-implied 'mean'
          # is nonzero); set ordered_center = FALSE for the 'old' behaviour
          tmp <- tmp - mean(tmp, na.rm = TRUE)
        }
        X[[g]][, o_idx] <- cut(tmp, th_val, labels = FALSE)
      }
    }
  }

  # output
  if (output == "matrix") {
    if (ngroups == 1L) {
      out <- X[[1L]]
    } else {
      out <- X
    }
  } else if (output == "data.frame") {
    if (ngroups == 1L) {
      out <- as.data.frame(X[[1L]], stringsAsFactors = FALSE)
    } else {
      # rbind + add group column
      out <- as.data.frame(do.call("rbind", X), stringsAsFactors = FALSE)
      out$group <- rep.int(1:ngroups, times = sapply(X, NROW))
    }
  } else if (output == "cov") {
    if (ngroups == 1L) {
      out <- cov(X[[1L]])
    } else {
      out <- lapply(X, cov)
    }
  } else {
    lav_msg_stop(gettextf("unknown option for argument output: %s", output))
  }

  if (return_fit) {
    attr(out, "fit") <- fit_pop
  }

  out
}

# check/expand the sample_nobs and cluster_idx arguments; for the multilevel
# case, return a per-block sample_nobs vector and a per-group cluster_idx list
lav_data_simulate_nobs <- function(sample_nobs = 1000L, cluster_idx = NULL,
                                   ngroups = 1L, nblocks = 1L, nlevels = 1L) {
  if (nlevels > 1L) {
    if (is.null(cluster_idx)) {
      # no cluster_idx given: build balanced clusters from sample_nobs
      # sample_nobs is interpreted (per group) as:
      #  - a single number: total number of level-1 units (clusters default
      #    to 1/10 of that, with a minimum of 2)
      #  - a vector c(n.level1, n.level2): #level-1 units and #clusters
      if (length(sample_nobs) == 1L) {
        n1 <- as.integer(sample_nobs)
        n2 <- max(2L, as.integer(round(n1 / 10)))
        nobs_l <- c(n1, n2)
      } else if (length(sample_nobs) == nlevels) {
        nobs_l <- as.integer(sample_nobs)
      } else {
        lav_msg_stop(gettext("for the multilevel case, sample_nobs should be a
                             single number, or a vector with one number per
                             level (eg c(1000, 100))"))
      }
      cluster_idx <- vector("list", ngroups)
      for (g in seq_len(ngroups)) {
        cluster_idx[[g]] <- lav_data_simulate_clusidx(nobs_l[1L], nobs_l[2L])
      }
    } else {
      # cluster_idx given
      if (!is.list(cluster_idx)) {
        cluster_idx <- rep(list(cluster_idx), ngroups)
      }
    }
    # cluster_idx values within each group should be 1, 2, ... nclus
    sample_nobs <- numeric(nblocks)
    for (g in seq_len(ngroups)) {
      cluster_idx[[g]] <- as.integer(as.factor(cluster_idx[[g]]))
      gg <- (g - 1L) * nlevels + 1L
      sample_nobs[gg]     <- length(cluster_idx[[g]])
      sample_nobs[gg + 1] <- length(unique(cluster_idx[[g]]))
    }
  } else {
    # single level
    if (length(sample_nobs) == ngroups) {
      # nothing to do
    } else if (ngroups > 1L && length(sample_nobs) == 1L) {
      sample_nobs <- rep.int(sample_nobs, ngroups)
    } else {
      lav_msg_stop(gettextf(
        "ngroups = %1$s but sample_nobs has length = %2$s",
        ngroups, length(sample_nobs)))
    }
  }

  list(sample_nobs = as.integer(sample_nobs), cluster_idx = cluster_idx)
}

# create a balanced cluster_idx vector with n1 level-1 units in n2 clusters
lav_data_simulate_clusidx <- function(n1, n2) {
  if (n2 < 1L) n2 <- 1L
  if (n2 > n1) n2 <- n1
  base <- n1 %/% n2
  rem  <- n1 %% n2
  sizes <- rep.int(base, n2)
  if (rem > 0L) sizes[seq_len(rem)] <- sizes[seq_len(rem)] + 1L
  rep.int(seq_len(n2), times = sizes)
}


# single-level data-simulation worker (the historical engine)
#
# initial version: YR 24 jan 2011
# revision for 0.4-11: YR 21 okt 2011
#
# This is the single-level worker behind lav_data_simulate(). It is kept as a
# separate function because the continuous, single-level output must remain
# byte-identical to the historical simulateData() output. The multilevel case is
# handled by lav_data_simulate_ml().
#
lav_data_simulate_sl <- function( # user-specified model    # nolint start
                         model = NULL,
                         model_type = "sem",
                         # model modifiers
                         meanstructure = FALSE,
                         int_ov_free = TRUE,
                         int_lv_free = FALSE,
                         marker_int_zero = FALSE,
                         conditional_x = FALSE,
                         composites = TRUE,
                         fixed_x = FALSE,
                         orthogonal = FALSE,
                         std_lv = TRUE,
                         auto_fix_first = FALSE,
                         auto_fix_single = FALSE,
                         auto_var = TRUE,
                         auto_cov_lv_x = TRUE,
                         auto_cov_y = TRUE,
                         ...,
                         # data properties
                         sample_nobs = 500L,
                         ov_var = NULL,
                         group_label = NULL, # vestigial; never used below
                         skewness = NULL,
                         kurtosis = NULL,
                         # control
                         seed = NULL,
                         empirical = FALSE,
                         mass = FALSE,
                         return_type = "data.frame",
                         return_fit = FALSE,
                         debug = FALSE,
                         standardized = FALSE,
                         ordered_center = FALSE) {         # nolint end
  if (!missing(debug)) {
    current_debug <- lav_debug()
    if (lav_debug(debug))
      on.exit(lav_debug(current_debug), TRUE)
  }
  # all-zero skewness/kurtosis is just the normal case, so drop to NULL and
  # take the normal route below (which supports empirical = TRUE)
  if (length(skewness) > 0L && isTRUE(all(skewness == 0))) skewness <- NULL
  if (length(kurtosis) > 0L && isTRUE(all(kurtosis == 0))) kurtosis <- NULL
  # Vale-Maurelli cannot reproduce the target moments exactly
  if (empirical && (!is.null(skewness) || !is.null(kurtosis))) {
    lav_msg_stop(gettext(
      "empirical = TRUE is not supported when nonzero skewness or kurtosis
      values are provided"))
  }
  if (!is.null(seed)) set.seed(seed)
  # if(!exists(".Random.seed", envir = .GlobalEnv))
  #    runif(1)               # initialize the RNG if necessary
  # RNGstate <- .Random.seed

  # lav_model_pt
  if (is.list(model)) {
    # two possibilities: either model is already lavaanified
    # or it is something else...
    if (!is.null(model$lhs) && !is.null(model$op) &&
      !is.null(model$rhs) && !is.null(model$free)) {
      lav <- model

      # until 0.6-5, we only used the 'ustart' column
      # but what if 'lav' is a fitted lavaan object -> use 'est'
      if (!is.null(lav$est)) {
        lav$ustart <- lav$est
        lav$se <- NULL
        lav$est <- NULL
        lav$start <- NULL
      }
    } else if (is.character(model[[1]])) {
      lav_msg_stop(gettext("model is a list, but not a parameterTable?"))
    }
  } else {
    lav <- lav_model_pt(
      model = model,
      meanstructure = meanstructure,
      int_ov_free = int_ov_free,
      int_lv_free = int_lv_free,
      marker_int_zero = marker_int_zero,
      composites = composites,
      # always the joint model (see below)
      conditional_x = FALSE,
      fixed_x = fixed_x,
      orthogonal = orthogonal,
      std_lv = std_lv,
      auto_fix_first = auto_fix_first,
      auto_fix_single = auto_fix_single,
      auto_var = auto_var,
      auto_cov_lv_x = auto_cov_lv_x,
      auto_cov_y = auto_cov_y,
      ngroups = length(sample_nobs)
    )
  }

  if (lav_debug()) {
    cat("initial lav\n")
    print(as.data.frame(lav))
  }

  # fill in any remaining NA values (needed for unstandardize)
  # 1 for variances and (unstandardized) factor loadings, 0 otherwise
  idx <- which(lav$op == "=~" & is.na(lav$ustart))
  if (length(idx) > 0L) {
    if (standardized) {
      lav$ustart[idx] <- 0.7
    } else {
      lav$ustart[idx] <- 1.0
    }
  }

  idx <- which(lav$op == "~~" & is.na(lav$ustart) & lav$lhs == lav$rhs)
  if (length(idx) > 0L) lav$ustart[idx] <- 1.0

  idx <- which(lav$op == "~" & is.na(lav$ustart))
  if (length(idx) > 0L) {
    lav_msg_warn(gettext(
      "some regression coefficients are unspecified and will be set to zero"))
  }

  idx <- which(is.na(lav$ustart))
  if (length(idx) > 0L) lav$ustart[idx] <- 0.0

  if (lav_debug()) {
    cat("lav + default values\n")
    print(as.data.frame(lav))
  }

  # set residual variances to enforce a standardized solution
  # but only if no *residual* variances have been specified in the syntax

  if (standardized) {
    # check if factor loadings are smaller than 1.0
    lambda_idx <- which(lav$op == "=~")
    if (any(lav$ustart[lambda_idx] >= 1.0)) {
      lav_msg_warn(gettext("standardized=TRUE but factor loadings are >= 1.0"))
    }

    # check if regression coefficients are smaller than 1.0
    reg_idx <- which(lav$op == "~")
    if (any(lav$ustart[reg_idx] >= 1.0)) {
      lav_msg_warn(gettext(
        "standardized=TRUE but regression coefficients are >= 1.0"))
    }

    # for ordered observed variables, we will get '0.0', but that is ok
    # so there is no need to make a distinction between numeric/ordered
    # here??
    ngroups <- lav_pt_ngroups(lav)
    ov_names <- lav_pt_vnames(lav, "ov")
    ov_nox <- lav_pt_vnames(lav, "ov.nox")
    # lv_names <- lav_pt_vnames(lav, "lv")
    # lv_y <- lav_pt_vnames(lav, "lv.y")
    lv_nox <- lav_pt_vnames(lav, "lv.nox")
    ov_var_idx <- which(lav$op == "~~" & lav$lhs %in% ov_nox &
      lav$rhs == lav$lhs)
    lv_var_idx <- which(lav$op == "~~" & lav$lhs %in% lv_nox &
      lav$rhs == lav$lhs)
    if (any(lav$user[c(ov_var_idx, lv_var_idx)] > 0L)) {
      lav_msg_warn(gettext(
        "if residual variances are specified, please use standardized=FALSE"))
    }

    # new in 0.6-20: - use lav_lisrel_residual_variances
    #                - use lav_lisrel_comp_set_intresvar
    dotdotdot <- list(...)
    dotdotdot$sample_nobs <- sample_nobs
    dotdotdot[["fixed.x"]] <- FALSE # for now (lavOptions name, not snake_case)
    dotdotdot$representation <- "LISREL"
    dotdotdot$composites <- composites
    dotdotdot$correlation <- TRUE # this is the trick
    dotdotdot[["conditional.x"]] <- FALSE # joint moments (see below)
    dotdotdot$conditional_x <- NULL
    tmp_fit <- do.call("lavaan", args = c(list(model = lav), dotdotdot))
    # set/get parameters to invoke lav_lisrel_residual_variances
    tmp_lav <- tmp_fit@ParTable
    tmp_x <- lav_model_get_parameters(tmp_fit@Model)
    tmp_model <- lav_model_set_parameters(tmp_fit@Model, x = tmp_x)
    tmp_lav$ustart <- lav_model_get_parameters(tmp_model, type = "user")

    # copy residual values to lav (without assuming parameter tables look the
    # same)
    res_idx <- c(ov_var_idx, lv_var_idx)
    for (i in seq_along(res_idx)) {
      # lookup this parameter in tmp.lav
      idx_in_lav <- res_idx[i]
      this_lhs <- lav$lhs[idx_in_lav]
      idx_in_tmp <- which(tmp_lav$op == "~~" & tmp_lav$lhs == this_lhs &
                          tmp_lav$rhs == tmp_lav$lhs)
      if (length(idx_in_tmp) == 0L) {
        # hm, not found? Give a warning?
      } else {
        vals <- tmp_lav$ustart[idx_in_tmp]
        # check if we have unfortunate values
        bad_idx <- which(!is.finite(vals) | vals < 0)
        vals[bad_idx] <- 1.0 # not pretty, but safe
        lav$ustart[idx_in_lav] <- vals
      }
    }

    # this is what we did <0.6-20
    # fit <- lavaan(model = lav, sample_nobs = sample_nobs, ...)
    # Sigma.hat <- lav_model_sigma(lavmodel = fit@Model)
    # ETA <- lav_model_veta(lavmodel = fit@Model)

    # if (lav_debug()) {
    #   cat("Sigma.hat:\n")
    #   print(Sigma.hat)
    #   cat("Eta:\n")
    #   print(ETA)
    # }

    # # stage 1: standardize LV
    # if (length(lv.nox) > 0L) {
    #   for (g in 1:ngroups) {
    #     var.group <- which(lav$op == "~~" & lav$lhs %in% lv.nox &
    #       lav$rhs == lav$lhs &
    #       lav$group == group_values[g])
    #     eta.idx <- match(lv.nox, lv.names)
    #     lav$ustart[var.group] <- 1 - diag(ETA[[g]])[eta.idx]
    #   }
    # }
    # # refit
    # fit <- lavaan(model = lav, sample_nobs = sample_nobs, ...)
    # Sigma.hat <- lav_model_sigma(lavmodel = fit@Model)

    # if (lav_debug()) {
    #   cat("after stage 1:\n")
    #   cat("Sigma.hat:\n")
    #   print(Sigma.hat)
    # }

    # # stage 2: standardize OV
    # for (g in 1:ngroups) {
    #   var.group <- which(lav$op == "~~" & lav$lhs %in% ov.nox &
    #     lav$rhs == lav$lhs &
    #     lav$group == group_values[g])
    #   ov.idx <- match(ov.nox, ov_names)
    #   lav$ustart[var.group] <- 1 - diag(Sigma.hat[[g]])[ov.idx]
    # }

    # if (lav_debug()) {
    #   cat("after standardisation lav\n")
    #   print(as.data.frame(lav))
    # }
  }


  # unstandardize
  if (!is.null(ov_var)) {
    # FIXME: if ov_var is named, check the order of the elements

    # 1. unstandardize observed variables
    lav$ustart <- lav_unstandardize_ov(partable = lav, ov_var = ov_var)

    # 2. unstandardized latent variables

    if (lav_debug()) {
      cat("after unstandardisation lav\n")
      print(as.data.frame(lav))
    }
  }

  # fit the model without data
  # note: we always need the *joint* model-implied moments (of both the
  # endogenous and the exogenous variables), so we must switch off
  # conditional.x; if we do not, the default is conditional.x = TRUE as soon
  # as the model contains both ordered variables and exogenous covariates,
  # and sigma_hat/mu_hat no longer contain the effects of the covariates
  # (they were generated independently of all the other variables)
  fit_args <- list(...)
  fit_args[["conditional.x"]] <- NULL
  fit_args$conditional_x <- NULL
  # a parameter table that was created with conditional.x = TRUE (ordered
  # variables, delta parameterization): the residual variances are such that
  # the *conditional* variances (given the covariates) of the latent responses
  # are 1; use them as they are (theta parameterization); otherwise, they would
  # be computed again so that the marginal variances are 1
  if (is.list(model) && !is.null(lav$exo) && any(lav$op == "|") &&
      any(lav$op == "~" & lav$exo == 1L)) {
    fit_args$parameterization <- "theta"
  }
  fit <- do.call("lavaan", args = c(list(model = lav,
    sample_nobs = sample_nobs, "conditional.x" = FALSE), fit_args))

  # the model-implied moments for the population
  sigma_hat <- lav_model_sigma(lavmodel = fit@Model)
  mu_hat <- lav_model_mu(lavmodel = fit@Model)
  categorical_flag <- fit@Model@categorical
  if (categorical_flag) {
    th <- lav_model_th(lavmodel = fit@Model)
  }

  if (lav_debug()) {
    cat("\nModel-implied moments (before Vale-Maurelli):\n")
    print(sigma_hat)
    print(mu_hat)
    if (categorical_flag) print(th)
  }

  # ngroups
  ngroups <- length(sample_nobs)

  # prepare
  x <- vector("list", length = ngroups)
  # out <- vector("list", length = ngroups)

  for (g in 1:ngroups) {
    cov_1 <- sigma_hat[[g]]

    # if empirical = TRUE, rescale by N/(N-1), so that estimator=ML
    # returns exact results
    if (empirical) {
      cov_1 <- cov_1 * sample_nobs[g] / (sample_nobs[g] - 1)
    }

    # Using sign-invariant method for cross-machine reproducibility
    if (is.null(skewness) && is.null(kurtosis)) {
      if (mass) {
        x[[g]] <- MASS::mvrnorm(
          n = sample_nobs[g],
          mu = mu_hat[[g]],
          Sigma = cov_1,
          empirical = empirical
        )
      } else {
        x[[g]] <- lav_mvrnorm(
          n = sample_nobs[g],
          mu = mu_hat[[g]],
          sigma_1 = cov_1,
          empirical = empirical
        )
      }
    } else {
      # first generate Z
      z <- lav_data_valemaurelli1983(
        n = sample_nobs[g],
        cor_1 = cov2cor(cov_1),
        skewness = skewness, # FIXME: per group?
        kurtosis = kurtosis, mass = mass
      )
      # rescale
      # Note: 'scale()' will first center, and then scale
      # but we need to first scale, and then center...
      # this was reported by Jordan Brace (9 may 2014)
      # X[[g]] <- scale(Z, center = -Mu.hat[[g]],
      #                   scale  = 1/sqrt(diag(COV)))

      # first, we scale
      tmp <- scale(z,
        center = FALSE,
        scale = 1 / sqrt(diag(cov_1))
      )[, , drop = FALSE]

      # then, we center
      x[[g]] <- sweep(tmp, MARGIN = 2, STATS = mu_hat[[g]], FUN = "+")
    }

    # any categorical variables?
    if (categorical_flag) {
      # cut at the model-implied thresholds: (tau - nu - lambda alpha), times
      # the scaling factors; these are on the same scale as sigma_hat (the
      # raw thresholds in the parameter table are not, for example if
      # parameterization = "theta", or if the intercept of an ordered
      # variable is not zero)
      # th_idx: the column of the ordered variable for each threshold (zero
      # for the numeric variables)
      th_idx <- fit@Model@th.idx[[g]]
      for (o_idx in unique(th_idx[th_idx > 0L])) {
        th_val <- c(-Inf, sort(th[[g]][th_idx == o_idx]), +Inf)
        tmp_o <- x[[g]][, o_idx]
        if (ordered_center) {
          # center first (so the cut also works when the model-implied 'mean'
          # is nonzero); ordered_center = FALSE reproduces the historical cut
          tmp_o <- tmp_o - mean(tmp_o, na.rm = TRUE)
        }
        x[[g]][, o_idx] <- as.integer(cut(tmp_o, th_val))
      }
    }

    if (return_type == "data.frame") x[[g]] <- as.data.frame(x[[g]])
  }

  if (return_type == "matrix") {
    if (ngroups == 1L) {
      x[[1L]]
    } else {
      x
    }
  } else if (return_type == "data.frame") {
    data_1 <- x[[1L]]

    # if multiple groups, add group column
    if (ngroups > 1L) {
      for (g in 2:ngroups) {
        data_1 <- rbind(data_1, x[[g]])
      }
      data_1$group <- rep(1:ngroups, times = sample_nobs)
    }
    var_names <- lav_pt_vnames(fit@ParTable, type = "ov", group = 1L)
    if (ngroups > 1L) var_names <- c(var_names, "group")
    names(data_1) <- var_names
    if (return_fit) {
      attr(data_1, "fit") <- fit
    }
    data_1
  } else if (return_type == "cov") {
    if (ngroups == 1L) {
      cov(x[[1L]])
    } else {
      cov_list <- lapply(x, cov)
      cov_list
    }
  }
}
# deprecated: kept for backward compatibility (eg as the default data_function
# of lavSimulate()); routes through the unified engine lav_data_simulate(), which
# dispatches to lav_data_simulate_sl() (single level) or lav_data_simulate_ml()
# (multilevel). New code should call lavSimulateData() / lav_data_simulate().
lav_data_simulate_old <- function(..., ordered_center = FALSE) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, FALSE)
  do.call(lav_data_simulate, c(dotdotdot, list(ordered_center = ordered_center)))
}



lav_data_valemaurelli1983 <- function(n = 100L, cor_1, skewness, kurtosis,
                                      mass = FALSE) {
  fleishman1978_abcd <- function(skewness, kurtosis) {
    system_function <- function(x, skewness, kurtosis) {
      b <- x[1L]
      c_1 <- x[2L]
      d <- x[3L]
      eq1 <- b * b + 6 * b * d + 2 * c_1 * c_1 + 15 * d * d - 1
      eq2 <- 2 * c_1 * (b * b + 24 * b * d + 105 * d * d + 2) - skewness
      eq3 <- 24 * (b * d + c_1 * c_1 * (1 + b * b + 28 * b * d) +
        d * d * (12 + 48 * b * d + 141 * c_1 * c_1 + 225 * d * d)) - kurtosis
      eq <- c(eq1, eq2, eq3)
      sum(eq * eq) ## SS
    }

    out <- nlminb(
      start = c(1, 0, 0), objective = system_function,
      scale = 10,
      control = list(trace = 0),
      skewness = skewness, kurtosis = kurtosis
    )
    if (out$convergence != 0 || out$objective > 1e-5) {
      lav_msg_warn(gettext("lav_data_valemaurelli1983 method did not converge,
                   or it did not find the roots"))
    }
    b <- out$par[1L]
    c_1 <- out$par[2L]
    d <- out$par[3L]
    a <- -c_1
    c(a, b, c_1, d)
  }

  get_icov <- function(b1, c1, d1, b2, c2, d2, r) {
    objective_function <- function(x, b1, c1, d1, b2, c2, d2, r) {
      rho <- x[1L]
      eq <- rho * (b1 * b2 + 3 * b1 * d2 + 3 * d1 * b2 + 9 * d1 * d2) +
        rho * rho * (2 * c1 * c2) + rho * rho * rho * (6 * d1 * d2) - r
      eq * eq
    }

    # gradientFunction <- function(x, bcd1, bcd2, R) {
    #
    # }

    out <- nlminb(
      start = r, objective = objective_function,
      scale = 10, control = list(trace = 0),
      b1 = b1, c1 = c1, d1 = d1, b2 = b2, c2 = c2, d2 = d2, r = r
    )
    if (out$convergence != 0 || out$objective > 1e-5)
      lav_msg_warn(gettext("no convergence"))
    rho <- out$par[1L]
    rho
  }

  # number of variables
  nvar <- ncol(cor_1)
  # check skewness
  if (is.null(skewness)) {
    sk <- rep(0, nvar)
  } else if (length(skewness) == nvar) {
    sk <- skewness
  } else if (length(skewness) == 1L) {
    sk <- rep(skewness, nvar)
  } else {
    lav_msg_stop(gettext("skewness has wrong length"))
  }

  if (is.null(kurtosis)) {
    ku <- rep(0, nvar)
  } else if (length(kurtosis) == nvar) {
    ku <- kurtosis
  } else if (length(kurtosis) == 1L) {
    ku <- rep(kurtosis, nvar)
  } else {
    lav_msg_stop(gettext("kurtosis has wrong length"))
  }

  # create Fleishman table
  ftable_1 <- matrix(0, nvar, 4L)
  for (i in 1:nvar) {
    ftable_1[i, ] <- fleishman1978_abcd(skewness = sk[i], kurtosis = ku[i])
  }

  # compute intermediate correlations between all pairs
  icor <- diag(nvar)
  for (j in 1:(nvar - 1L)) {
    for (i in (j + 1):nvar) {
      if (cor_1[i, j] == 0) next
      icor[i, j] <- icor[j, i] <-
        get_icov(ftable_1[i, 2], ftable_1[i, 3], ftable_1[i, 4],
          ftable_1[j, 2], ftable_1[j, 3], ftable_1[j, 4],
          r = cor_1[i, j]
        )
    }
  }

  if (lav_debug()) {
    cat("\nOriginal correlations (for Vale-Maurelli):\n")
    print(cor_1)
    cat("\nIntermediate correlations (for Vale-Maurelli):\n")
    print(icor)
    cat("\nEigen values ICOR:\n")
    print(eigen(icor)$values)
  }

  # generate Z (using sign-invariant method for cross-machine reproducibility)
  if (mass) {
    x <- z <- MASS::mvrnorm(n = n, mu = rep(0, nvar), Sigma = icor)
  } else {
    x <- z <- lav_mvrnorm(n = n, mu = rep(0, nvar), sigma_1 = icor)
  }

  # transform Z using Fleishman constants
  for (i in 1:nvar) {
    x[, i] <- ftable_1[i, 1L] + ftable_1[i, 2L] * z[, i] +
      ftable_1[i, 3L] * z[, i] * z[, i] +
      ftable_1[i, 4L] * z[, i] * z[, i] * z[, i]
  }

  x
}
