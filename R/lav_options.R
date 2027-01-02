# initial version YR 02/08/2010

# YR 28 Jan 2017: add lavOptions(), lav_options_default()
# LDW 16 Apr 2024: move lavOptions and lav_options_default to separate file

# help functions for lav_options_set ####
# help function to determine estimator 'group'
lav_options_estimatorgroup <- function(estimator) {
  goal <- switch(estimator,
    ml = ,
    mlf = ,
    mlm = ,
    mlmv = ,
    mlmvs = ,
    mlr = "ML",
    catml = "catML",
    dwls = ,
    wlsm = ,
    wlsmv = ,
    wlsmvs = "DWLS",
    uls = ,
    ulsm = ,
    ulsmv = ,
    ulsmvs = "ULS",
    none = "none",
    toupper(estimator)
  )
  goal
}
lav_options_checkinterval <- function(x, nm, num2int) {
  if (num2int) x <- as.integer(x)
  oks <- vapply(x, function(x1) {
    (x1 > nm$bounds[1] || (x1 == nm$bounds[1] && nm$first.in)) &&
      (x1 < nm$bounds[2] || (x1 == nm$bounds[2] && nm$last.in))
  }, TRUE)
  all(oks)
}
lav_options_checkvalues <- function(optname, optvalue, chr) {
  optvalid <- names(chr)
  if (is.null(optvalid)) optvalid <- chr
  if (any(optvalid == "empty.string")) {
    optvalid[optvalid == "empty.string"] <- ""
  }
  optvals <- gsub("[_-]", ".", tolower(optvalue))
  optvalsok <- match(optvals, optvalid)
  if (any(is.na(optvalsok))) {
    lav_msg_stop(sprintf(
      ngettext(
        length(optvalue[is.na(optvalsok)]),
        "invalid value in %1$s option: %2$s.",
        "invalid values in %1$s option: %2$s."
      ),
      lav_msg_optnames(optname),
      lav_msg_view(optvalue[is.na(optvalsok)], log_sep = "none")
    ))
  }
  as.vector(chr[optvalsok])
}
lav_options_check <- function(opts, opt_check, subname) {
  opt_names <- names(opts)
  hiddens <- startsWith(opt_names, ".")
  if (any(hiddens)) { # remove hidden options temporarily
    opts_hidden <- opts[hiddens]
    opts <- opts[!hiddens]
    opt_names <- opt_names[!hiddens]
  }
  check_names <- names(opt_check)
  match_opt <- match(opt_names, check_names)
  if (any(is.na(match_opt))) {
    lav_msg_stop(gettextf(
      "Some option(s) unknown: %s !",
      lav_msg_view(lav_msg_optnames(opt_names[is.na(match_opt)]),
        log_sep = "none")
    ))
  }
  for (j in seq_along(opts)) {
    opt_name <- opt_names[j]
    opt_value <- opts[[j]]
    opt_check1 <- opt_check[[match_opt[j]]]
    if (!is.null(attr(opt_check1, "SUB"))) {
      opts[[j]] <- lav_options_check(
        opt_value, opt_check1,
        paste0(opt_name, "$")
      )
      next
    }
    # check length of option value
    if (length(opt_value) < opt_check1$oklen[1]) {
      lav_msg_stop(gettextf(
        "Length of option '%1$s' value must be at least %2$s.",
        lav_msg_optnames(paste0(subname, opt_name)), opt_check1$oklen[1]
      ))
    }
    if (length(opt_value) > abs(opt_check1$oklen[2])) {
      if (opt_check1$oklen[2] > 0L) {
        lav_msg_stop(gettextf(
          "Length of option '%1$s' value must be maximum %2$s.",
          lav_msg_optnames(paste0(subname, opt_name)), opt_check1$oklen[2]
        ))
      } else {
        lav_msg_warn(gettextf(
          "Length of option '%1$s' value should be maximum %2$s.
          Only first %3$s elements used.",
          lav_msg_optnames(paste0(subname, opt_name)), -opt_check1$oklen[2],
          -opt_check1$oklen[2]
        ))
      }
    }
    if (is.null(opt_check1$bl)) opt_check1$bl <- FALSE
    if (!is.null(opt_check1$chr) || !is.null(opt_check1$nm) ||
      opt_check1$bl) {
      if (!opt_check1$bl || !is.logical(opt_value)) {
        if (!is.null(opt_check1$nm) && is.numeric(opt_value)) {
          num2int <- FALSE
          if (!is.null(opt_check1$num2int)) num2int <- opt_check1$num2int
          if (!lav_options_checkinterval(opt_value, opt_check1$nm, num2int)) {
            lav_msg_stop(gettextf(
              "Value(s) of option %1$s out of range (%2$s)!",
              lav_msg_optnames(paste0(subname, opt_name)),
              paste0(
                opt_check1$nm$bounds[1],
                if (opt_check1$nm$first.in) " <= " else " < ",
                "x",
                if (opt_check1$nm$last.in) " <= " else " < ",
                opt_check1$nm$bounds[2]
              )
            ))
          }
        }
        if (!is.null(opt_check1$chr) && is.character(opt_value)) {
          opt_value <- lav_options_checkvalues(
            paste0(subname, opt_name), opt_value,
            opt_check1$chr
          )
          opts[[j]] <- opt_value
        }
      }
    }
  }
  if (any(hiddens)) { # add hidden options
    opts <- modifyList(opts, opts_hidden)
  }
  opts
}
# this function collects and checks the user-provided options/arguments,
# and fills in the "default" values, or changes them in an attempt to
# produce a consistent set of values...
#
# returns a list with the named options
lav_options_set <- function(opt = NULL) {
  # check the presence of necessary hidden options ####
  if (is.null(opt$.categorical) || is.null(opt$.multilevel) ||
    is.null(opt$.clustered)) {
    lav_msg_fixme(
      ".categorical, .multilevel and .clustered must be present"
    )
  }

  # get opt_default and opt_check ####
  if (!exists("opt_check", lavaan_cache_env)) lav_options_default()
  opt_check <- get("opt_check", lavaan_cache_env)

  if (lav_debug()) {
    cat("lavaan DEBUG: lavaanOptions IN\n")
    str(opt)
    opt$optim.partrace <- TRUE
  }

  # options OPT for which there also exist OPT.args and opt$OPT is a list
  # -> split in opt$OPT and opt$OPT.args
  welke <- which(paste0(names(opt_check), ".args") %in% names(opt_check))
  for (j in welke) {
    optname <- names(opt_check)[j]
    optname_args <- paste0(optname, ".args")
    if (is.list(opt[[optname]])) {
      if (optname == "bootstrap") {
        # special case for bootstrap, instead of "bootstrap" replications
        # argument can be "R" (or "r")
        r_idx <- which(names(opt[[optname]]) %in% c("R", "r"))
        if (length(r_idx) > 0L) {
          names(opt[[optname]])[r_idx] <- optname
          # if the number of draws occurs twice, the last one wins
          dup_idx <- which(names(opt[[optname]]) == optname)
          if (length(dup_idx) > 1L) {
            opt[[optname]] <- opt[[optname]][-dup_idx[-length(dup_idx)]]
          }
        }
      }
      # allow the 'positional' convention (as used by efa()) where the
      # value is given as the first, unnamed element of the list, e.g.
      # rotation = list("geomin", geomin.epsilon = 0.01). Promote that
      # first element to a named element (matching optname) so the split
      # below works as it does for the named convention
      # (e.g. rotation = list(rotation = "geomin", geomin.epsilon = 0.01)).
      arg_names <- names(opt[[optname]])
      if (is.null(arg_names)) {
        arg_names <- rep("", length(opt[[optname]]))
      }
      if (length(arg_names) > 0L && !(optname %in% arg_names) &&
        !nzchar(arg_names[1L])) {
        arg_names[1L] <- optname
        names(opt[[optname]]) <- arg_names
      }
      # separate the value (eg the rotation method) from the extra arguments
      new_value <- opt[[optname]][[optname]]
      new_args <- opt[[optname]]
      new_args[[optname]] <- NULL
      # snake_case the argument names for the options whose OPT.args sublist
      # uses snake_case (see below); this must happen *before* merging with
      # the (snake_cased) defaults, otherwise a user-supplied dot.case name
      # (eg geomin.epsilon) and its default (geomin_epsilon) would coexist
      # and lav_snake_case() would flag a duplicate.
      if (length(new_args) &&
        optname %in% c("rotation", "alignment", "em", "em.h1", "gn",
                       "bootstrap")) {
        new_args <- lav_snake_case(new_args)
      }
      # alignment = list(method = ...) without the type of alignment: a
      # fixed alignment
      if (optname == "alignment" && is.null(new_value)) {
        new_value <- "fixed"
      }
      # bootstrap = list(method = ...) without the number of draws
      if (optname == "bootstrap" && is.null(new_value)) {
        new_value <- 1000L
      }
      # a preset of the agreement rotation given inside the rotation list,
      # eg rotation = list("oblimin", mg_agreement = "mgfr"): expand it on
      # the user-supplied arguments only, so that explicit values win
      if (optname == "rotation" && is.character(new_args$mg_agreement)) {
        tmp <- list(rotation.args = new_args)
        if (!is.null(new_value)) {
          tmp$rotation <- new_value
        }
        tmp <- lav_options_mg_agreement_preset(tmp)
        new_value <- tmp$rotation
        new_args <- tmp$rotation.args
        if (!is.null(tmp$meanstructure) &&
          identical(opt$meanstructure, "default")) {
          opt$meanstructure <- tmp$meanstructure
        }
      }
      # merge the user-supplied arguments into the (default) OPT.args, so
      # arguments that were not specified keep their default value. This
      # mirrors the recursive modifyList() merge that happens when OPT.args
      # is passed directly (eg via efa()), rather than as part of OPT.
      if (is.list(opt[[optname_args]])) {
        opt[[optname_args]] <- modifyList(opt[[optname_args]], new_args)
        # penalty terms: the new specification replaces the old one (and
        # is not merged with it)
        if (optname == "estimator" && !is.null(new_args[["penalty"]])) {
          opt[[optname_args]][["penalty"]] <- new_args[["penalty"]]
        }
        if (optname == "estimator" && !is.null(new_args[["shrinkage"]])) {
          opt[[optname_args]][["shrinkage"]] <- new_args[["shrinkage"]]
        }
      } else {
        opt[[optname_args]] <- new_args
      }
      opt[[optname]] <- new_value
    }
  }

  if (is.list(opt$rotation.args)) {
    opt$rotation.args <- lav_snake_case(opt$rotation.args)
  }
  if (is.list(opt$alignment.args)) {
    opt$alignment.args <- lav_snake_case(opt$alignment.args)
  }
  # a preset of the agreement rotation that was not expanded earlier (a
  # character mg_agreement handed to lav_options_set() directly, as part of
  # a complete list of options): only the values that differ from their
  # defaults count as user-supplied, and those win over the preset values
  if (is.list(opt$rotation.args) &&
    is.character(opt$rotation.args$mg_agreement)) {
    opt_default <- get("opt_default", lavaan_cache_env)
    ropts <- opt$rotation.args
    def_ropts <- opt_default$rotation.args
    user_flag <- vapply(names(ropts), function(nm) {
      !identical(ropts[[nm]], def_ropts[[nm]])
    }, logical(1L))
    user_opt <- list(rotation.args = ropts[user_flag])
    if (!identical(opt$rotation, opt_default$rotation)) {
      user_opt$rotation <- opt$rotation
    }
    if (!identical(opt$meanstructure, "default")) {
      user_opt$meanstructure <- opt$meanstructure
    }
    user_opt <- lav_options_mg_agreement_preset(user_opt)
    opt$rotation.args <- modifyList(ropts, user_opt$rotation.args)
    opt$rotation <- user_opt$rotation
    if (!is.null(user_opt$meanstructure)) {
      opt$meanstructure <- user_opt$meanstructure
    }
  }
  if (is.list(opt$em.args)) {
    opt$em.args <- lav_snake_case(opt$em.args)
  }
  if (is.list(opt$em.h1.args)) {
    opt$em.h1.args <- lav_snake_case(opt$em.h1.args)
  }
  if (is.list(opt$gn.args)) {
    opt$gn.args <- lav_snake_case(opt$gn.args)
  }
  # optim.bounds uses dot.case element names; accept snake_case too
  if (is.list(opt$optim.bounds) && length(opt$optim.bounds) > 0L) {
    opt$optim.bounds <- lav_args_canonical(opt$optim.bounds,
      lav_options_optim_bounds_names())
  }

  # 'correlation' may be a character vector of (observed) variable names:
  # in that case, only those variables are standardized to unit variance
  # (a 'partial' correlation structure). We store the names in a hidden
  # option (.correlation.ov) and treat 'correlation' as a logical TRUE, so
  # the rest of the machinery (and all `if (correlation)` checks) work as
  # before. An empty .correlation.ov means 'all observed variables'.
  if (is.null(opt$.correlation.ov)) {
    opt$.correlation.ov <- character(0L)
  }
  if (is.character(opt$correlation)) {
    opt$.correlation.ov <- opt$correlation
    opt$correlation <- TRUE
  }

  # check options with definitions ####
  opt <- lav_options_check(opt, opt_check, "")

  # check option 'start'
  if (is.character(opt$start) && all(opt$start != c("default", "simple", "mgm"))) {
    lav_msg_stop(gettext(
      "start option must be 'default', 'simple', 'mgm', a fitted object,
      a vector of parameter values, or a parameter table"
    ))
  }

  # first of all: set estimator ####
  # (remember whether the user chose the estimator explicitly; the
  #  correlation block below quietly falls back to GLS when a *defaulted*
  #  ML cannot handle the setting, but warns when the user asked for ML)
  estimator_default <- (opt$estimator == "default")
  if (opt$estimator == "default") {
    if (opt$.categorical) {
      opt$estimator <- "wlsmv"
    } else {
      opt$estimator <- "ml"
    }
  }

  # defaults for opt$sample.cov.rescale
  if (opt$sample.cov.rescale == "default") {
    opt$sample.cov.rescale <- switch(opt$estimator,
      dls = TRUE,
      fabin2 = ,
      fabin3 = ,
      mgm = ,
      js = ,
      jsa = ,
      bentler1982 = TRUE,
      iv = TRUE,
      "default"
    )
  }

  # option defaults specific for mimic=...
  # shrinkage (see lav_shrink.R): were test/information left at their
  # default values? (needed below, before they are resolved)
  shrink_user <- list(
    test = !identical(opt$test[1], "default"),
    information = !identical(opt$information[1], "default")
  )
  # did the user ask for the wishart likelihood (or is it implied by mimic=)?
  wishart_user <- opt$likelihood == "wishart"
  opt <- lav_options_mimic(opt)

  # store opt$estimator as estimator.orig in upper case
  opt$estimator.orig <- toupper(opt$estimator)

  # rename names of test statistics if needed, check for invalid values ####
  opt$test <- lav_test_rename(opt$test, check = TRUE)

  # same for standard.test
  opt$standard.test <- lav_test_rename(opt$standard.test, check = TRUE)

  # same for scaled.test
  opt$scaled.test <- lav_test_rename(opt$scaled.test, check = TRUE)

  # rename names of se values, check illegal combinations se/estimator ####
  # pass-through function: may change value of information
  # for backwards compatibility (eg if se = "expected")
  opt <- lav_options_check_se(opt)

  # do.fit FALSE implies se="none" and test="none" (unless not default) ####
  if (!opt$do.fit) {
    if (opt$se == "default") opt$se <- "none"
    if (opt$test[1] == "default") opt$test <- "none"
  }

  # backend: a string (the name of a registered backend) or a function ####
  if (!(is.character(opt$backend) && length(opt$backend) == 1L) &&
      !is.function(opt$backend)) {
    lav_msg_stop(gettext(
      "the `backend' option must be a single string (the name of a
       registered backend) or a function(object, args)."))
  }
  if (!is.list(opt$backend.args)) {
    lav_msg_stop(gettext("the `backend.args' option must be a list."))
  }

  # did the user explicitly request meanstructure = FALSE? (needed further
  # below, as opt$meanstructure may be forced to TRUE along the way)
  meanstructure_false <- is.logical(opt$meanstructure) && !opt$meanstructure

  # marker.int.fixed ####
  if (opt$marker.int.zero) {
    opt$meanstructure <- TRUE
    opt$int.ov.free <- TRUE
    if ((is.logical(opt$effect.coding) && opt$effect.coding) ||
      (is.character(opt$effect.coding) && nchar(opt$effect.coding) > 0L)) {
      lav_msg_stop(gettext(
        "effect coding cannot be combined with marker_int_zero = TRUE option"
      ))
    }
    if (opt$std.lv) {
      lav_msg_stop(gettext(
        "std_lv = TRUE cannot be combined with marker_int_zero = TRUE"
      ))
    }
  }

  # group.equal and group.partial ####
  if (length(opt$group.equal) > 0L && opt$group.equal[1] == "none") {
    opt$group.equal <- character(0)
  } else if (is.null(opt$group.equal) || all(nchar(opt$group.equal) == 0L)) {
    opt$group.equal <- character(0)
  } else if ("all" %in% opt$group.equal) {
    # "all": constrain all (free) parameters to be equal across groups
    # (expand to the full set of parameter types; any other elements that
    #  were given together with "all" become redundant)
    opt$group.equal <- c("loadings", "composite.weights", "intercepts",
                         "means", "thresholds", "regressions", "residuals",
                         "residual.covariances", "lv.variances",
                         "lv.covariances")
    # ... unless the user explicitly requested meanstructure = FALSE: then
    # the model contains no intercepts/means, and "all" should not add
    # them (github issue #631)
    if (is.logical(opt$meanstructure) && !opt$meanstructure) {
      opt$group.equal <- setdiff(opt$group.equal, c("intercepts", "means"))
    }
  }

  if (is.null(opt$group.partial) || all(nchar(opt$group.partial) == 0L)) {
    opt$group.partial <- character(0)
  } else if (length(opt$group.partial) == 0) {
    # nothing to do
  } else {
    # strip white space
    opt$group.partial <- gsub("[[:space:]]+", "", opt$group.partial)
  }

  # if categorical, and group.equal contains "intercepts", also add
  # thresholds (and vice versa)
  # not any longer since 0.6-20
  # if (opt$.categorical && any("intercepts" == opt$group.equal)) {
  #  opt$group.equal <- unique(c(opt$group.equal, "thresholds"))
  # }
  # if (opt$.categorical && any("thresholds" == opt$group.equal)) {
  #  opt$group.equal <- unique(c(opt$group.equal, "intercepts"))
  # }

  # clustered ####
  # brute-force override (for now)
  if (opt$.clustered && !opt$.multilevel) {
    opt$meanstructure <- TRUE

    # single-level clustered continuous ML: the pairwise / available.cases
    # missing-data methods are not supported (they were silently fed into the
    # cluster-robust machinery, producing nonsense estimates and a failing
    # baseline model, or crashing deep inside with a cryptic "NA/NaN/Inf in
    # foreign function call" error); the categorical (D)WLS + cluster path
    # handles these via muthen1984() and is left untouched
    if (!opt$.categorical &&
        any(opt$missing == c("pairwise", "available.cases"))) {
      lav_msg_stop(gettextf(
        "missing = %1$s is not supported for clustered (cluster =) continuous
         models; use missing = %2$s or missing = %3$s instead.",
        dQuote(opt$missing), dQuote("ml"), dQuote("listwise")))
    }

    if (opt$estimator == "mlr") {
      opt$estimator <- "ml"
      opt$test <- "yuan.bentler.mplus"
      opt$se <- "robust.cluster"
    } else if (opt$estimator == "mlm") {
      opt$estimator <- "ml"
      opt$test <- "satorra.bentler"
      opt$se <- "robust.cluster.sem"
    } else if (opt$.categorical && opt$estimator != "pml") {
      opt$test <- "satorra.bentler"
      opt$se <- "robust.cluster.sem"
    }

    # test ####
    if (length(opt$test) == 1L && opt$test == "default") {
      opt$test <- "yuan.bentler.mplus"
    } else if (all(opt$test %in% c(
      "none", "standard",
      "satorra.bentler",
      "yuan.bentler", "yuan.bentler.mplus"
    ))) {
      # nothing to do
    } else if (opt$se == "robust") {
      opt$test <- "yuan.bentler.mplus"
    } else {
      lav_msg_stop(
        gettextf(
          "`test' argument must be one of %s in the clustered case",
          lav_msg_view(c(
            "none", "yuan.bentler", "yuan.bentler.mplus",
            "satorra.bentler"
          ), log_sep = "or")
        )
      )
    }

    # se ####
    if (opt$se == "default") {
      opt$se <- "robust.cluster"
    } else if (any(opt$se == c(
      "none", "robust.cluster",
      "robust.cluster.sem"
    ))) {
      # nothing to do
    } else if (opt$se == "robust") {
      opt$se <- "robust.cluster"
    }

    # information ####
    # (sampling weights: se is "robust.huber.white", see lav_step02_options();
    # it uses the clusters too, so it needs the same information)
    robust <- any(opt$se == c("robust.cluster", "robust.huber.white"))
    if (opt$information[1] == "default") {
      if (robust && opt$estimator == "ml") {
        opt$information[1] <- "observed"
      } else {
        opt$information[1] <- "expected"
      }
    }
    if (length(opt$information) > 1L && opt$information[2] == "default") {
      if (robust) {
        opt$information[2] <- "observed"
      } else {
        opt$information[2] <- "expected"
      }
    }
  }

  # cluster-robust SEs were explicitly requested, but no cluster= variable
  # was given: the requested estimator is undefined without cluster data
  # (before, lavaan silently computed a non-cluster-robust sandwich that did
  # not match any documented estimator)
  if (!opt$.clustered &&
      any(opt$se == c("robust.cluster", "robust.cluster.sem"))) {
    lav_msg_stop(gettextf(
      "se = %s requires clustered data; please provide the cluster= argument.",
      dQuote(opt$se)))
  }

  # composites ####
  # resolve composites.cov = "default": the composite-indicator (co)variances
  # (the 'T' matrix) are fixed to their sample values for single-level models,
  # but estimated freely for multilevel models (where the same indicators may
  # serve as composite indicators at more than one level, and fixing T at every
  # level would over-constrain the model).
  if (identical(opt$composites.cov, "default")) {
    if (opt$.multilevel) {
      opt$composites.cov <- "free"
    } else {
      opt$composites.cov <- "fixed"
    }
  }

  # multilevel ####
  # brute-force override (for now)
  if (opt$.multilevel) {
    opt$meanstructure <- TRUE

    # two-level GLS: this is two-level WLS, where the weight matrix is the
    # normal-theory one (the expected information matrix of the h1 model,
    # evaluated at the h1 estimates), instead of the inverse of the
    # (cluster-robust) Gamma matrix; estimator.orig remains "GLS"
    # (see lav_samp_wls_2l())
    if (opt$estimator == "gls") {
      if (opt$.categorical) {
        lav_msg_stop(gettext(
          "ordered categorical data is not supported when estimator is
           GLS."))
      }
      opt$estimator <- "wls"
    }

    # sampling weights in the two-level case: level-1 weights
    # (sampling_weights=, scaled per cluster: sampling.weights.scaling) and/or
    # cluster (level-2) weights (sampling_weights_cluster=); continuous
    # data only (for now); missing = "ml" only with estimator ML; before
    # 0.7-1 the ML machinery silently ignored the sampling weights
    if (isTRUE(opt$.sampling.weights.cluster) ||
        isTRUE(opt$.sampling.weights)) {
      if (!lav_options_estimatorgroup(opt$estimator) %in%
            c("ML", "DEFAULT", "WLS", "DWLS", "ULS")) {
        lav_msg_stop(gettext(
          "in a two-level model, sampling weights are only supported for
           estimator ML (or MLR), and for the least-squares estimators
           (WLS, DWLS, ULS and their robust variants) (for now)."))
      }
      # two-level GLS (handled as WLS, see above) uses a normal-theory
      # weight matrix, which is not valid with sampling weights
      if (identical(opt$estimator.orig, "GLS")) {
        lav_msg_stop(gettext(
          "estimator GLS is not available in combination with sampling
           weights in a two-level model (its normal-theory weight matrix
           ignores the sampling weights); use estimator WLS (or ULSMV,
           WLSMV) instead."))
      }
      if (opt$.categorical) {
        lav_msg_stop(gettext(
          "in a two-level model, sampling weights are not supported for
           categorical data (yet)."))
      }
      # missing data (missing = "ml"): only for estimator ML (or MLR)
      if (!opt$missing %in% c("default", "listwise")) {
        if (!opt$missing %in% c("ml", "ml.x") ||
            !lav_options_estimatorgroup(opt$estimator) %in%
              c("ML", "DEFAULT")) {
          lav_msg_stop(gettextf(
            "in a two-level model with sampling weights, missing data can
             only be handled by missing = \"ml\" in combination with
             estimator ML (or MLR); missing = %1$s in combination with
             estimator %2$s is not supported.", dQuote(opt$missing),
            toupper(opt$estimator)))
        }
      }
      if (isTRUE(opt$conditional.x)) {
        lav_msg_stop(gettext(
          "conditional_x = TRUE is not supported in combination with
           sampling weights in a two-level model (yet)."))
      }
      if (isTRUE(opt$.rv) || isTRUE(opt$.within_x_cond)) {
        lav_msg_stop(gettext(
          "random slopes are not supported in combination with sampling
           weights (yet)."))
      }
    }

    # only listwise deletion and full-information ML can handle missing
    # values in the two-level case; the other methods (two.stage,
    # robust.two.stage, pairwise, available.cases, doubly.robust) are
    # single-level methods (before 0.7-1 these crashed deep inside the
    # saturated-model EM with a cryptic error)
    if (any(opt$missing == c(
      "two.stage", "robust.two.stage", "pairwise",
      "available.cases", "doubly.robust"
    ))) {
      lav_msg_stop(gettextf(
        "missing = %1$s is not supported for two-level models; use
         missing = %2$s or missing = %3$s instead.",
        dQuote(opt$missing), dQuote("ml"), dQuote("listwise")))
    }

    # two-level least-squares estimation? (WLS/WLSM(V)/ULS(M,MV)/DWLS)
    multilevel_wls <-
      lav_options_estimatorgroup(opt$estimator) %in% c("WLS", "DWLS", "ULS")

    if (multilevel_wls) {
      # two-level (D)WLS: continuous, complete data (for now)
      if (!opt$missing %in% c("default", "listwise")) {
        lav_msg_stop(gettextf(
          "missing = %s is not supported for two-level (D)WLS estimation;
          only complete data (missing = \"listwise\") is supported (for now).",
          dQuote(opt$missing)))
      }
      if (isTRUE(opt$conditional.x) && !opt$.categorical) {
        lav_msg_stop(gettext(
          "conditional_x = TRUE is not supported for two-level (D)WLS
          estimation with continuous-only data (yet)."))
      }
      if (opt$.categorical) {
        # categorical two-level (D)WLS:
        # - the stage-wise estimation works in the theta parameterization
        #   (the within-level latent response variances are fixed to 1)
        if (opt$parameterization == "default") {
          opt$parameterization <- "theta"
        } else if (opt$parameterization != "theta") {
          lav_msg_stop(gettext(
            "two-level (D)WLS estimation with categorical data requires
            parameterization = \"Theta\"."))
        }
        # - no (continuous) h1 model; the unrestricted statistics come
        #   from the stage-wise (univariate + bivariate) estimation
        opt$h1 <- FALSE
      } else {
        # the sample 'statistics' are the h1 (saturated) estimates
        opt$h1 <- TRUE
      }

      # test
      if (length(opt$test) == 1L && opt$test == "default") {
        # ok, will be set later
      } else if (all(opt$test %in% c(
        "none", "standard", "satorra.bentler",
        "scaled.shifted", "mean.var.adjusted"
      ))) {
        # nothing to do
      } else {
        lav_msg_stop(gettextf(
          "`test' argument must be one of %s in the two-level (D)WLS case",
          lav_msg_view(c(
            "none", "standard", "satorra.bentler",
            "scaled.shifted", "mean.var.adjusted"
          ), log_sep = "or")
        ))
      }

      # se
      if (opt$se == "default") {
        # ok, will be set later
      } else if (any(opt$se == c(
        "none", "standard", "robust.sem", "bootstrap"
      ))) {
        # nothing to do (bootstrap uses the cluster bootstrap)
      } else if (opt$se == "robust") {
        opt$se <- "robust.sem"
      } else {
        lav_msg_stop(gettextf(
          "`se' argument must be one of %s in the two-level (D)WLS case",
          lav_msg_view(c("none", "standard", "robust.sem", "bootstrap"),
            log_sep = "or"
          )
        ))
      }

      # information
      if (opt$information[1] == "default") {
        opt$information[1] <- "expected"
      }
      if (length(opt$information) > 1L && opt$information[2] == "default") {
        opt$information[2] <- "expected"
      }
    } else {
      # estimator: MLM, MLMV and MLMVS imply se = "robust.sem" and a
      # Satorra-Bentler type test statistic, and they are not available in
      # the multilevel case (if se= and test= were left at their defaults,
      # they were only set later on, and lavaan crashed while computing
      # the test statistic; with an explicit se=, the test statistic was
      # computed, but it was not valid); only if no test statistic is
      # requested (and se= is set explicitly), there is nothing to refuse
      if (any(opt$estimator == c("mlm", "mlmv", "mlmvs")) &&
        (opt$se == "default" || opt$test[1] != "none")) {
        lav_msg_stop(gettextf(
          "estimator %1$s is not available in the multilevel case; use
          estimator %2$s (or %3$s) instead.",
          dQuote(toupper(opt$estimator)), dQuote("MLR"), dQuote("ML")))
      }

      # test
      if (length(opt$test) == 1L && opt$test == "default") {
        # ok, will be set later
      } else if (all(opt$test %in% c(
        "none", "standard", "yuan.bentler",
        "yuan.bentler.mplus",
        # Browne's residual tests: two-level ML (since 0.7-4; the
        # unsupported settings are refused in lav_test_browne())
        "browne.residual.nt", "browne.residual.nt.model",
        "browne.residual.adf", "browne.residual.adf.model"
      ))) {
        # nothing to do
      } else {
        lav_msg_stop(gettextf(
          "`test' argument must be one of %s in the multilevel case",
          lav_msg_view(c(
            "none", "standard", "yuan.bentler",
            "yuan.bentler.mplus", "browne.residual.nt",
            "browne.residual.nt.model", "browne.residual.adf",
            "browne.residual.adf.model"
          ), log_sep = "or")
        ))
      }

      # se
      if (opt$se == "default") {
        # ok, will be set later
      } else if (any(opt$se == c(
        "none", "standard", "robust.huber.white", "sandwich", "bootstrap"
      ))) {
        # nothing to do (bootstrap uses the cluster bootstrap; see lavBootstrap)
      } else if (opt$se == "robust") {
        opt$se <- "robust.huber.white"
      } else {
        lav_msg_stop(gettextf(
          "`se' argument must be one of %s in the multilevel case",
          lav_msg_view(c("none", "standard", "robust.huber.white", "bootstrap"),
            log_sep = "or"
          )
        ))
      }

      # information
      if (opt$information[1] == "default") {
        opt$information[1] <- "observed"
      }
      if (length(opt$information) > 1L && opt$information[2] == "default") {
        opt$information[2] <- "observed"
      }
    }
  }

  # lagged covariates in long panel data (panel=) ####
  # (two-level; the likelihood is conditional on the observed within-only
  #  covariates, as for random slopes: same kernel, same restrictions)
  if (isTRUE(opt$.within_x_cond)) {
    if (!isTRUE(opt$.multilevel)) {
      lav_msg_stop(gettext(
        "lagged variables in long panel data (panel=) require a two-level
         model (level: 1 and level: 2 blocks)."))
    }
    if (opt$.categorical) {
      lav_msg_stop(gettext(
        "lagged variables in long panel data (panel=) are not supported for
         categorical data."))
    }
    if (isTRUE(opt$.sampling.weights)) {
      lav_msg_stop(gettext(
        "lagged variables in long panel data (panel=) are not supported in
         combination with sampling weights."))
    }
    if (!opt$estimator %in% c("ml", "mlr", "default")) {
      lav_msg_stop(gettextf(
        "lagged variables in long panel data (panel=) require estimator = %s
         or %s.", dQuote("ML"), dQuote("MLR")))
    }
    if (opt$missing %in% c("ml.x", "two.stage", "robust.two.stage")) {
      lav_msg_stop(gettextf(
        "lagged variables in long panel data (panel=) support missing = %s or
         missing = %s only.", dQuote("listwise"), dQuote("ml")))
    }
    if (isTRUE(opt$conditional.x)) {
      lav_msg_stop(gettext(
        "lagged variables in long panel data (panel=) are not supported in
         combination with conditional_x = TRUE."))
    }
    if (!all(opt$test %in% c("default", "none")) &&
        !(opt$estimator == "mlr" &&
          all(opt$test %in% c("yuan.bentler", "yuan.bentler.mplus")))) {
      lav_msg_warn(gettext(
        "test statistics are not available (yet) for models with lagged
         variables in long panel data; test set to \"none\"."))
      opt$test <- "none"
    }
    opt$.rv <- TRUE
  }

  # random slopes (rv() modifier) ####
  if (is.null(opt$.rv)) {
    opt$.rv <- FALSE
  }

  # data-defined (":~") parameters? (internal flag, set in step02)
  if (is.null(opt$.dv)) {
    opt$.dv <- FALSE
  }
  # casewise likelihood? (data-defined parameters, random slopes)
  opt$.casewise <- opt$.dv || opt$.rv
  if (opt$.dv) {
    # no single set of model-implied moments: no saturated-model
    # comparison, no chi-square test, no baseline model, no level-specific
    # fit; lavaan itself has no casewise kernel for these models (yet)
    opt$baseline <- FALSE
    opt$fit.by.level <- FALSE
    if (!all(opt$test %in% c("default", "none"))) {
      lav_msg_warn(gettext(
        "test statistics are not available for models with data-defined
         (:~) parameters; test set to \"none\"."))
    }
    opt$test <- "none"
  }
  if (opt$.rv) {
    # random slopes are only available for two-level models with
    # continuous data, complete data, estimator ML (for now)
    if (!opt$.multilevel) {
      lav_msg_stop(gettext(
        "random slopes (rv() modifier) are only supported for two-level
         models (with a cluster= argument)."))
    }
    if (opt$.categorical) {
      lav_msg_stop(gettext(
        "random slopes (rv() modifier) are not supported for categorical
         data."))
    }
    if (!is.null(opt$.sampling.weights) && opt$.sampling.weights) {
      lav_msg_stop(gettext(
        "random slopes (rv() modifier) are not supported in combination
         with sampling weights."))
    }
    if (!opt$estimator %in% c("ml", "mlr", "default")) {
      lav_msg_stop(gettextf(
        "random slopes (rv() modifier) require estimator = %s or %s.",
        dQuote("ML"), dQuote("MLR")))
    }
    if (opt$missing %in% c("ml.x", "two.stage", "robust.two.stage")) {
      lav_msg_stop(gettextf(
        "random slopes (rv() modifier) support missing = %s or
         missing = %s only.", dQuote("listwise"), dQuote("ml")))
    }
    if (isTRUE(opt$conditional.x)) {
      lav_msg_stop(gettext(
        "random slopes (rv() modifier) are not supported in combination
         with conditional_x = TRUE."))
    }
    # note: fixed.x = FALSE may simply mean that the model contains no
    # observed exogenous covariates at all (e.g., all random slopes
    # involve latent covariates); if the model does contain observed
    # exogenous covariates (within or between) while fixed.x = FALSE,
    # their moments are free parameters that do not enter the
    # (conditional) loglikelihood, and lav_mvn_cl_rs_info() stops with a
    # specific message
    # no saturated (h1) model exists for random-slope models: no
    # chi-square test statistic, no baseline model, no (incremental)
    # fit indices; only logl/AIC/BIC are available
    # note: we do keep h1 = TRUE: the (standard, no-random-slope)
    # saturated two-level moments provide good starting values; but the
    # h1 loglikelihood is NOT comparable to the (conditional-on-x)
    # loglikelihood of the random-slope model
    opt$baseline <- FALSE
    opt$fit.by.level <- FALSE
    # note: estimator = "MLR" implies test = "yuan.bentler.mplus" (set
    # in lav_options_mimic); this is not an explicit user request, so
    # we do not warn about it
    if (!all(opt$test %in% c("default", "none")) &&
        !(opt$estimator == "mlr" &&
          all(opt$test %in% c("yuan.bentler", "yuan.bentler.mplus")))) {
      lav_msg_warn(gettext(
        "test statistics are not available (yet) for models with random
         slopes; test set to \"none\"."))
    }
    opt$test <- "none"
    if (opt$se == "robust") {
      opt$se <- "robust.huber.white"
    }
    if (!opt$se %in% c("default", "none", "standard",
                       "robust.huber.white")) {
      lav_msg_stop(gettextf(
        "`se' argument must be one of %s for models with random slopes.",
        lav_msg_view(c("none", "standard", "robust.huber.white"),
                     log_sep = "or")))
    }
    # standard errors: numerical hessian of the observed-data loglikelihood
    opt$observed.information[1] <- "hessian"
    if (length(opt$observed.information) > 1L) {
      opt$observed.information[2] <- "hessian"
    }
    # the gradient is analytic (adjoint pass; numerical fallback);
    # optim.gradient = "numerical" remains available as an escape hatch
    # optimizer: nlminb (default) or em
    if (opt$optim.method == "gn") {
      lav_msg_warn(gettext(
        "optim_method = \"gn\" is not available for models with random
         slopes; switching to nlminb."))
      opt$optim.method <- "nlminb"
    }
  }

  # pd.lv: resolve "default"
  # random slopes: keep the variance-covariance matrix of the random
  # effects positive definite, unless we mimic Mplus (which does not
  # restrict this matrix)
  if (identical(opt$pd.lv, "default")) {
    opt$pd.lv <- if (opt$.rv && opt$mimic != "Mplus") "auto" else FALSE
  }

  # em.h1.args: resolve "default" values
  # note: the single-level (missing data) EM converges when the change in
  # the parameter values is smaller than tol (tol was 1e-06 < 0.6-9), while
  # the multilevel EM converges when the change in the loglikelihood is
  # smaller than tol
  if (identical(opt$em.h1.args$max_iter, "default")) {
    if (opt$.multilevel) {
      opt$em.h1.args$max_iter <- 5000L
    } else {
      opt$em.h1.args$max_iter <- 500L
    }
  }
  if (identical(opt$em.h1.args$tol, "default")) {
    if (opt$.multilevel) {
      opt$em.h1.args$tol <- 1e-04
    } else {
      opt$em.h1.args$tol <- 1e-05
    }
  }

  # missing ####
  if (opt$missing == "default") {
    opt$missing <- "listwise"
  } else if (opt$missing == "ml") {
    if (opt$.categorical) {
      lav_msg_stop(gettextf(
        "missing = %s not available in the categorical setting",
        dQuote(opt$missing)
      ))
    }
    # for the (continuous) least-squares estimators and the noniterative
    # moment estimators, ML is not available; interpret missing =
    # "ml"/"fiml" as a generic request to handle missing values, and
    # silently switch to two-stage estimation (the EM-estimated
    # unrestricted/h1 moments become the input)
    if (any(opt$estimator == c("uls", "gls", "wls", "dls",
                               "iv", "js", "jsa", "mgm"))) {
      opt$missing <- "two.stage"
    } else if (any(opt$estimator == c(
      "mlm", "mlmv", "mlmvs", "wlsm", "wlsmv", "ulsm", "ulsmv", "pml"
    ))) {
      lav_msg_stop(gettextf(
        "missing=%1$s is not allowed for estimator %2$s",
        dQuote(opt$missing),
        dQuote(lav_options_estimatorgroup(opt$estimator.orig))
      ))
    }
  } else if (opt$missing == "ml.x") {
    if (opt$.categorical) {
      lav_msg_stop(gettextf(
        "missing = %s not available in the categorical setting",
        dQuote(opt$missing)
      ))
    }
    # see missing = "ml" above: handle missing values via two-stage
    if (any(opt$estimator == c("uls", "gls", "wls", "dls",
                               "iv", "js", "jsa", "mgm"))) {
      opt$missing <- "two.stage"
    } else if (any(opt$estimator == c(
      "mlm", "mlmv", "mlmvs", "wlsm", "wlsmv", "ulsm", "ulsmv", "pml"
    ))) {
      lav_msg_stop(gettextf(
        "missing=%1$s is not allowed for estimator %2$s",
        dQuote(opt$missing),
        dQuote(lav_options_estimatorgroup(opt$estimator.orig))
      ))
    }
  } else if (opt$missing == "two.stage") {
    if (opt$.categorical) {
      lav_msg_stop(gettextf(
        "missing = %s not available in the categorical setting",
        dQuote(opt$missing)
      ))
    }
    # uls/gls/wls/dls/dwls are allowed (continuous data only): they use the
    # two-stage EM moments for estimation and the robust.sem sandwich for SEs
    if (any(opt$estimator == c(
      "mlm", "mlmv", "mlmvs", "wlsm", "wlsmv",
      "ulsm", "ulsmv", "pml", "mml"
    ))) {
      lav_msg_stop(gettextf(
        "missing=%1$s is not allowed for estimator %2$s",
        dQuote(opt$missing),
        dQuote(lav_options_estimatorgroup(opt$estimator.orig))
      ))
    }
  } else if (opt$missing == "robust.two.stage") {
    if (opt$.categorical) {
      lav_msg_stop(gettextf(
        "missing = %s not available in the categorical setting",
        dQuote(opt$missing)
      ))
    }
    if (any(opt$estimator == c(
      "mlm", "mlmv", "mlmvs", "wlsm", "wlsmv",
      "ulsm", "ulsmv", "pml", "mml"
    ))) {
      lav_msg_stop(gettextf(
        "missing=%1$s is not allowed for estimator %2$s",
        dQuote(opt$missing),
        dQuote(lav_options_estimatorgroup(opt$estimator.orig))
      ))
    }
  } else if (opt$missing == "doubly.robust") {
    if (opt$estimator != "pml") {
      lav_msg_stop(gettextf(
        "missing=%s option only available for estimator PML",
        dQuote(opt$missing)
      ))
    }
  }

  # check missing ####
  if (any(opt$missing == c("ml", "ml.x")) &&
    opt$se %in% c("robust.sem", "robust.sem.nt")) {
    lav_msg_warn(gettextf(
      "missing will be set to %1$s for se = %2$s.",
      dQuote("listwise"), dQuote(opt$se)
    ))
    opt$missing <- "listwise"
  }
  if (any(opt$missing == c("ml", "ml.x")) &&
    any(opt$test %in% c(
      "satorra.bentler",
      "mean.var.adjusted", "scaled.shifted",
      "mean.var.adjusted.corrected", "scaled.shifted.corrected"
    ))) {
    lav_msg_warn(gettextf(
      "missing will be set to %s for satorra.bentler style test",
      dQuote("listwise")
    ))
    opt$missing <- "listwise"
  }

  # checks if missing = "two.stage" or "robust.two.stage" ####
  if (any(opt$missing == c("two.stage", "robust.two.stage"))) {
    opt$meanstructure <- TRUE
    # sampling weights: the stage-1 acov of the (weighted) EM moments must
    # account for the variability of the weights, which only the sandwich
    # (robust.two.stage) does; the plain I_1^{-1} under-estimates the SEs.
    # The point estimates are identical, so silently use the sandwich (as
    # the ML sandwich is forced for complete data with sampling weights)
    if (opt$missing == "two.stage" && isTRUE(opt$.sampling.weights)) {
      opt$missing <- "robust.two.stage"
      if (opt$se == "two.stage") {
        opt$se <- "robust.two.stage"
      }
    }
    # the (continuous) least-squares estimators do not have a dedicated
    # two-stage SE machinery; instead, they reuse the standard robust.sem
    # sandwich, with the two-stage NACOV of the EM moments (computed in
    # lav_samplestats); only the (point) estimation uses the EM moments
    ls_two_stage <- any(opt$estimator == c("uls", "gls", "wls", "dls",
                                           "dwls"))
    # se
    if (ls_two_stage) {
      if (opt$se == "default") {
        opt$se <- "robust.sem"
      } else if (!any(opt$se == c("none", "robust.sem", "robust.sem.nt"))) {
        lav_msg_warn(gettextf(
          "se will be set to %1$s if missing = %2$s and estimator = %3$s",
          dQuote("robust.sem"), dQuote(opt$missing),
          dQuote(lav_options_estimatorgroup(opt$estimator.orig))
        ))
        opt$se <- "robust.sem"
      }
    } else if (opt$se == "default") {
      if (opt$missing == "two.stage") {
        opt$se <- "two.stage"
      } else {
        opt$se <- "robust.two.stage"
      }
    } else if (opt$missing == "two.stage" &&
      opt$se == "two.stage") {
      # nothing to do
    } else if (opt$missing == "robust.two.stage" &&
      opt$se == "robust.two.stage") {
      # nothing to do
    } else if (opt$se == "bootstrap" &&
      any(opt$estimator == c("iv", "js", "jsa", "mgm"))) {
      # the noniterative estimators refit each bootstrap sample (the EM
      # moments are re-estimated per draw); keep the bootstrap request
    } else {
      lav_msg_warn(gettextf(
        "se will be set to %1$s if missing = %2$s",
        dQuote(opt$missing), dQuote(opt$missing)
      ))
      opt$se <- opt$missing
    }

    # the information/observed.information overrides below are specific to the
    # ML two-stage SE machinery; the least-squares + robust.sem path keeps the
    # estimator's own (default) information settings
    if (!ls_two_stage) {
      # information
      if (opt$information[1] == "default") {
        # for both two.stage and robust.two.stage
        opt$information[1] <- "observed"
      } else if (opt$information[1] == "first.order") {
        lav_msg_warn(gettextf(
          "information will be set to %1$s if missing = %2$s",
          dQuote("observed"), dQuote(opt$missing)
        ))
        opt$information[1] <- "observed"
      }

      # observed.information (ALWAYS "h1" for now)
      opt$observed.information[1] <- "h1"
      opt$observed.information[2] <- "h1"

      # new in 0.6-9: ALWAYS h1.information = "unstructured"
      opt$h1.information <- c("unstructured", "unstructured")

      if (length(opt$information) > 1L && opt$information[2] == "default") {
        # for both two.stage and robust.two.stage
        opt$information[2] <- "observed"
      }
    }

    # test
    if (length(opt$test) > 1L) {
      lav_msg_warn(gettextf(
        "test= argument can only contain a single element if missing = %s
        (taking the first)", dQuote(opt$missing)
      ))
      opt$test <- opt$test[1]
    }

    if (length(opt$test) == 1L && opt$test == "default") {
      opt$test <- "satorra.bentler"
    } else if (length(opt$test) == 1L && any(
      opt$test == c("satorra", "sb", "satorra.bentler", "satorra-bentler")
    )) {
      opt$test <- "satorra.bentler"
    } else {
      lav_msg_warn(gettextf(
        "test will be set to %1$s if missing = %2$s",
        dQuote("satorra.bentler"), dQuote(opt$missing)
      ))
      opt$test <- "satorra.bentler"
    }
  }

  # meanstructure ####
  if (is.logical(opt$meanstructure)) {
    if (opt$meanstructure == FALSE) {
      if (any(opt$missing == c("ml", "ml.x", "two.stage"))) {
        lav_msg_warn(gettextf(
          "missing argument %s forces meanstructure = TRUE",
          opt$missing
        ))
      }
    }
  } else if (opt$meanstructure == "default") {
    # by default: no meanstructure!
    if (opt$estimator == "pml") {
      opt$meanstructure <- TRUE
    } else if (isTRUE(opt$.sampling.weights) && isTRUE(opt$int.ov.free) &&
      !any(opt$estimator == c("iv", "js", "jsa", "mgm"))) {
      # sampling weights: the robust (sandwich) results depend on the mean
      # structure (the weighted crossproducts of the centered data are no
      # longer the sample covariance matrix); with a mean structure, the
      # results are the same as with missing = "ml", conditional.x = TRUE
      # or cluster=, where it is always switched on
      # (not if int.ov.free = FALSE, the default of lavaan(): the intercepts
      #  would be fixed to zero; and not for the noniterative estimators)
      opt$meanstructure <- TRUE
    } else {
      opt$meanstructure <- FALSE
    }
  }

  # data-defined (":~") parameters require a casewise likelihood, and
  # therefore (always) a mean structure
  if (opt$.dv && !opt$meanstructure) {
    if (meanstructure_false) {
      lav_msg_warn(gettext(
        "models with data-defined (:~) parameters require a mean structure;
         forcing meanstructure = TRUE."))
    }
    opt$meanstructure <- TRUE
  }

  # force meanstructure = TRUE if either int.lv.free or int.ov.free is TRUE
  # but only if lavaan() was used
  if (opt$cmd == "lavaan" && (opt$int.lv.free || opt$int.ov.free)) {
    opt$meanstructure <- TRUE
  }

  # bootstrap ####
  # opt$bootstrap is always a single integer (the number of bootstrap
  # draws); the other settings (method, guard, guard_tol) are stored in
  # opt$bootstrap.args (a list given by the user was split above)
  boot_opt <- lav_options_bootstrap(opt$bootstrap, opt$bootstrap.args)
  opt$bootstrap <- boot_opt$R
  opt$bootstrap.args <- boot_opt[c("method", "guard", "guard_tol")]
  if (opt$se == "bootstrap") {
    opt$information[1] <- "observed"
    if (length(opt$information) > 1L && opt$information[2] == "default") {
      opt$information[2] <- "observed"
    }
  }

  # estimator.args: accept both the dot.case and the snake_case spelling of
  # the element names (the canonical spelling is estimator-specific, see
  # lav_options_estimator_args_names())
  if (is.list(opt$estimator.args) && length(opt$estimator.args) > 0L) {
    opt$estimator.args <- lav_args_canonical(opt$estimator.args,
      lav_options_estimator_args_names())
  }

  # estimators without a conditional.x = TRUE version (note: if there are no
  # exogenous covariates, conditional.x has already been set to FALSE): the
  # default is FALSE, also for categorical data
  if (opt$estimator %in% c("ntrls", "catml", "fml", "reml", "js", "jsa",
                           "iv", "mgm", "fabin2", "fabin3", "bentler1982")) {
    if (is.character(opt$conditional.x)) { # = "default"
      opt$conditional.x <- FALSE
    } else if (isTRUE(opt$conditional.x)) {
      lav_msg_stop(gettextf(
        "conditional_x = TRUE is not supported (yet) if estimator = %s;
         please use conditional_x = FALSE.",
        dQuote(toupper(opt$estimator))))
    }
  }

  # specific per estimator (group) ####
  opt <- switch(opt$estimator,
    ml = ,
    mlf = ,
    mlm = ,
    mlmv = ,
    mlmvs = ,
    mlr = lav_options_est_ml(opt),
    gls = lav_options_est_gls(opt),
    ntrls = lav_options_est_ntrls(opt),
    catml = lav_options_est_catml(opt),
    wls = lav_options_est_wls(opt),
    dls = lav_options_est_dls(opt),
    dwls = ,
    wlsm = ,
    wlsmv = ,
    wlsmvs = lav_options_est_dwls(opt),
    uls = ,
    ulsm = ,
    ulsmv = ,
    ulsmvs = lav_options_est_uls(opt),
    pml = lav_options_est_pml(opt),
    fml = lav_options_est_fml(opt),
    reml = lav_options_est_reml(opt),
    mml = lav_options_est_mml(opt),
    fabin2 = ,
    fabin3 = ,
    mgm = ,
    bentler1982 = lav_options_est_fabin(opt),
    js = ,
    jsa = lav_options_est_js(opt),
    iv = lav_options_est_iv(opt),
    rbm = lav_options_est_rbm(opt),
    lav_options_est_none(opt) # estimator = none
  )

  # user-supplied penalty functions (if any): a named list of functions
  if (!is.null(opt$estimator.args$pen_fun)) {
    opt$estimator.args["pen_fun"] <-
      list(lav_penalty_fun_check(opt$estimator.args$pen_fun))
  }
  # shrinkage towards a target (new in 0.7-4); see lav_shrink.R
  # (before the penalty terms: shrinkage adds a log penalty term for the
  # variances, unless log_penalty = FALSE)
  if (!is.null(opt$estimator.args$shrinkage)) {
    opt$estimator.args["shrinkage"] <-
      list(lav_shrink_check(opt$estimator.args$shrinkage))
    opt <- lav_shrink_check_options(opt)
    opt <- lav_shrink_inference_options(opt, user = shrink_user)
    opt$estimator.args["penalty"] <- list(lav_shrink_penalty(
      shrinkage = opt$estimator.args$shrinkage,
      penalty = opt$estimator.args$penalty,
      pen_fun = opt$estimator.args$pen_fun
    ))
  }
  # penalty terms (new in 0.7-4): check and normalize; see lav_penalty.R
  if (!is.null(opt$estimator.args$penalty)) {
    opt$estimator.args$penalty <-
      lav_penalty_check(opt$estimator.args$penalty,
                        pen_fun = opt$estimator.args$pen_fun)
    opt <- lav_penalty_check_options(opt)
  }

  # after code specific to estimator types                          ####
  # optim.method - if still "default" at this point -> set to "nlminb";
  # new in 0.7-1: for two-level models with missing = "ml" (and an
  # ML-family estimator), the EM algorithm is the default optimizer
  # (more robust; this mimics Mplus); if the EM optimizer turns out not
  # to support the model (e.g., multiple groups, conditional.x), we
  # quietly fall back to "nlminb" later (see lav_lavaan_step11_optim)
  if (opt$optim.method == "default") {
    if (opt$.multilevel && opt$missing %in% c("ml", "ml.x") &&
        lav_options_estimatorgroup(opt$estimator) == "ML") {
      opt$optim.method <- "em"
      opt$.optim.em.fallback <- TRUE
    } else {
      opt$optim.method <- "nlminb"
      # new in 0.7-4: the optimizer was not chosen by the user; for models
      # with many free parameters, we may switch to "l.bfgs.b" later (see
      # lav_optim_auto_lbfgsb())
      opt$.optim.lbfgsb.auto <- TRUE
    }
  }

  # special stuff for categorical
  if (opt$.categorical) {
    opt$meanstructure <- TRUE # Mplus style
    if (lav_options_estimatorgroup(opt$estimator) == "ML") {
      lav_msg_stop(gettext(
        "estimator ML for ordered data is not supported yet; use WLSMV instead."
      ))
    }
  }

  # note: continuous data + missing = "pairwise" + robust se/test is checked
  # in lav_step03_data(), once we know whether the data contain any missing
  # values at all

  # link
  if (opt$link == "logit") {
    if (opt$estimator != "mml") {
      lav_msg_warn(gettextf(
        "link will be set to %1$s for estimator = %2$s",
        dQuote("probit"), dQuote(opt$estimator)
      ))
    }
  }

  # likelihood approach (wishart or normal) + sample.cov.rescale
  if (!any(lav_options_estimatorgroup(opt$estimator) ==
    c("ML", "REML", "PML", "FML", "NTRLS", "catML"))) {
    # if(opt$likelihood != "default") {
    #    lav_msg_stop(gettext(
    #    "likelihood argument is only relevant if estimator = ML"))
    # }
    if (opt$sample.cov.rescale == "default") {
      opt$sample.cov.rescale <- FALSE
    } # else {
    #    lav_msg_warn(gettext(
    #    "sample.cov.rescale argument is only relevant if estimator = ML"))
    # }
  } else { # ml and friends
    if (any(lav_options_estimatorgroup(opt$estimator) == c("PML", "FML"))) {
      opt$likelihood <- "normal"
    } else if (opt$likelihood == "default") {
      opt$likelihood <- "normal"
    } else if (opt$likelihood == "wishart" &&
      (isTRUE(opt$.multilevel) || any(opt$missing == c("ml", "ml.x")))) {
      # there is no wishart version of the two-level or the casewise (fiml)
      # likelihood; no warning if wishart was only implied by mimic=
      if (wishart_user) {
        lav_msg_warn(gettextf(
          "likelihood = %1$s is not available for two-level models or if
           missing = %2$s; likelihood will be set to %3$s.",
          dQuote("wishart"), dQuote("ml"), dQuote("normal")))
      }
      opt$likelihood <- "normal"
    }

    if (opt$sample.cov.rescale == "default") {
      opt$sample.cov.rescale <- FALSE
      if (opt$likelihood == "normal") {
        opt$sample.cov.rescale <- TRUE
      }
    }
  }

  # se information
  if (opt$information[1] == "default") {
    if (any(opt$missing == c("ml", "ml.x")) ||
      any(opt$se == c("robust.huber.white", "first.order"))) {
      # nchar(opt$constraints) > 0L) {
      opt$information[1] <- "observed"
    } else {
      opt$information[1] <- "expected"
    }
  }

  # first.order information can not be used with robust
  if (opt$information[1] == "first.order" &&
    any(opt$se == c("robust.huber.white", "robust.sem", "robust.sem.nt"))) {
    lav_msg_stop(gettextf(
      "information must be either %s if robust standard errors are requested.",
      lav_msg_view(c("expected", "observed"), log_sep = "or")
    ))
  }

  # test information
  if (length(opt$information) == 1L) {
    opt$information <- rep(opt$information, 2L)
  }
  if (opt$information[2] == "default") {
    if (any(opt$missing == c("ml", "ml.x")) ||
      any(opt$se == c("robust.huber.white", "first.order"))) {
      # nchar(opt$constraints) > 0L) {
      opt$information[2] <- "observed"
    } else {
      opt$information[2] <- "expected"
    }
  }

  # first.order information cannot be used with robust
  if (opt$information[2] == "first.order" &&
    any(opt$test %in% c(
      "satorra.bentler", "yuan.bentler",
      "yuan.bentler.mplus",
      "mean.var.adjusted", "scaled.shifted",
      "mean.var.adjusted.corrected", "scaled.shifted.corrected"
    ))) {
    lav_msg_stop(gettextf(
      "information must be either %s if robust test statistics are requested.",
      lav_msg_view(c("expected", "observed"), log_sep = "or")
    ))
  }


  if (length(opt$observed.information) == 1L) {
    opt$observed.information <- rep(opt$observed.information, 2L)
  }

  # new in 0.7-4: if observed.information (for the test statistics) is not
  # set by the user, the choice between "hessian" and "h1" is a property of
  # each (scaled) test statistic: "hessian" for yuan.bentler.mplus (this is
  # how this test statistic is defined), and "h1" for all the other ones
  # (see lav_test_obsinfo_options()); in this way, the value of a test
  # statistic does not depend on the other test statistics that are
  # requested, and lavTest() gives the same value as a model that was fitted
  # with this test statistic
  # (until 0.7-4: a single choice for all the test statistics: "h1" as soon
  # as more than one test statistic was requested)
  #
  # the value that is stored here is the one of the first scaled test
  # statistic (or "hessian", if there is none); it is used for the PML test
  # statistics and the FMG family, and (together with the hidden
  # .observed.information.test.default flag) by the scaled test statistics
  opt$.observed.information.test.default <- FALSE
  if (all(opt$observed.information[2] != c("hessian", "h1"))) {
    if (opt$observed.information[2] == "default") {
      opt$.observed.information.test.default <- TRUE
      test_scaled <- opt$test[opt$test %in% c(
        "satorra.bentler",
        "yuan.bentler",
        "yuan.bentler.mplus",
        "mean.var.adjusted",
        "mean.var.adjusted.corrected",
        "scaled.shifted",
        "scaled.shifted.corrected"
      )]
      if (length(test_scaled) == 0L) {
        # default is "hessian"
        opt$observed.information[2] <- "hessian"
      } else if (opt$estimator == "PML" ||
        test_scaled[1] == "yuan.bentler.mplus") {
        opt$observed.information[2] <- "hessian"
      } else {
        opt$observed.information[2] <- "h1" # CHANGED in 0.6-6!
      }
    }
  }

  if (length(opt$h1.information) == 1L) {
    opt$h1.information <- rep(opt$h1.information, 2L)
  }

  if (opt$h1.information.meat == "default") {
    opt$h1.information.meat <- opt$h1.information[1]
  }

  # check information if estimator is uls/wls and friends
  if (any(lav_options_estimatorgroup(opt$estimator) ==
    c("ULS", "WLS", "DWLS"))) {
    #if (opt$information[1] != "expected") {
    #  lav_msg_warn(gettextf(
    #    "information will be set to %1$s for estimator = %2$s",
    #    dQuote("expected"), dQuote(opt$estimator)
    #  ))
    #  opt$information <- rep.int("expected", 2L)
    #}
    opt$h1.information <- rep.int("unstructured", 2L) # should always be fixed
  }


  # omega information
  if (opt$omega.information == "default") {
    opt$omega.information <- opt$information[2] # test version!
  }

  if (opt$omega.h1.information == "default") {
    # opt$omega.h1.information <- opt$h1.information[2] # test version!
    opt$omega.h1.information <- "unstructured"
  }

  if (opt$omega.h1.information.meat == "default") {
    opt$omega.h1.information.meat <- opt$omega.h1.information
  }

  # conditional.x
  if (is.character(opt$conditional.x)) { # = "default"
    if (opt$.categorical) {
      opt$conditional.x <- TRUE
    } else {
      opt$conditional.x <- FALSE
    }
  }

  # if conditional.x, always use a meanstructure
  if (opt$conditional.x) {
    opt$meanstructure <- TRUE
    # auto.cov.x has no effect if conditional.x = TRUE: the exogenous
    # covariates are conditioned out, so their covariances with exogenous
    # latent variables cannot be represented
    opt$auto.cov.x <- FALSE
  }

  # fixed.x
  if (is.logical(opt$fixed.x)) {
    # if(opt$conditional.x && opt$fixed.x == FALSE && !opt$.multilevel) {
    if (opt$conditional.x && opt$fixed.x == FALSE) {
      lav_msg_stop(gettext(
        "fixed_x = FALSE is not supported when conditional_x = TRUE."
      ))
    }
    if (opt$fixed.x && is.character(opt$start) && opt$start == "simple") {
      lav_msg_warn(gettextf(
        "start = %s implies fixed_x = FALSE", dQuote(opt$start)
      ))
      opt$fixed.x <- FALSE
    }
  } else if (opt$fixed.x == "default") {
    if (opt$conditional.x) {
      opt$fixed.x <- TRUE
    } else {
      opt$fixed.x <- FALSE
    }
  }

  # meanstructure again
  if (any(opt$missing == c("ml", "ml.x")) || opt$model.type == "growth") {
    opt$meanstructure <- TRUE
  }
  if (any(c("intercepts", "means") %in% opt$group.equal)) {
    # warn if this overrides an explicit meanstructure = FALSE request
    if (meanstructure_false && !opt$meanstructure) {
      lav_msg_warn(gettextf(
        "group_equal= contains %1$s or %2$s: forcing meanstructure = TRUE.",
        dQuote("intercepts"), dQuote("means")))
    }
    opt$meanstructure <- TRUE
  }
  # if(opt$se == "robust.huber.white" ||
  #   opt$se == "robust.sem" ||
  #   opt$test == "satorra.bentler" ||
  #   opt$test == "mean.var.adjusted" ||
  #   opt$test == "scaled.shifted" ||
  #   opt$test == "yuan.bentler") {
  #    opt$meanstructure <- TRUE
  # }
  if (!is.logical(opt$meanstructure)) {
    lav_msg_fixme("meanstructure must be logical at this point!")
  }

  # zero cell frequencies
  if (is.character(opt$zero.add)) { # = "default"
    opt$zero.add <- c(0.5, 0.0)
    # FIXME: TODO: mimic EQS , LISREL (0.0, 0.0)
  } else {
    if (length(opt$zero.add) == 1L) {
      opt$zero.add <- c(opt$zero.add, opt$zero.add)
    }
  }

  if (is.character(opt$zero.keep.margins)) { # = "default"
    opt$zero.keep.margins <- FALSE
  }


  # parameterization
  if (opt$parameterization == "default") {
    # for now, default is always delta
    opt$parameterization <- "delta"
  }

  # std.lv vs auto.fix.first # new in 0.6-5 (used to be in sem/cfa/growth)
  if (opt$std.lv) {
    opt$auto.fix.first <- FALSE
  }

  # std.lv vs effect.coding # new in 0.6-4
  if (is.logical(opt$effect.coding)) {
    if (opt$effect.coding) {
      opt$effect.coding <- c("loadings", "intercepts")
    } else {
      opt$effect.coding <- ""
    }
  }

  # if we use effect coding for the factor loadings, we don't need/want
  # std.lv = TRUE
  if (any("loadings" == opt$effect.coding)) {
    if (opt$std.lv) {
      lav_msg_stop(gettextf(
        "std_lv is set to FALSE but effect_coding contains %s",
        dQuote("loadings")
      ))
    }
    # shut off auto.fix.first
    opt$auto.fix.first <- FALSE
  }

  # test again

  # unless test = "none", always add test = "standard" as the
  # first entry
  # NO: this breaks lavaan.survey pval.pFsum, which has the following check:
  # if (!lavInspect(lavaan.fit, "options")$test %in% c("satorra.bentler",
  #    "mean.var.adjusted", "Satterthwaite")) {
  #    lav_msg_stop(
  #    gettext("Please refit the model with Satorra-Bentler (MLM)"),
  #    gettext(" or Satterthwaite (MLMVS) adjustment."))
  # }
  # if(! (length(opt$test) == 1L && opt$test == "none") ) {
  #    opt$test <- c("standard", opt$test)
  #    opt$test <- unique(opt$test)
  # }

  # add standard.test to test (if not already there)
  if (opt$standard.test != "standard") {
    if (length(opt$test) == 1L && opt$test[1] == "standard") {
      opt$test <- unique(c(opt$test, opt$standard.test))
    } else {
      opt$test <- unique(c(opt$standard.test, opt$test))
    }
  }

  # add scaled.test to test (if not already there)
  if (opt$scaled.test != "standard") {
    if (length(opt$test) == 1L && opt$test[1] == "standard") {
      opt$test <- unique(c(opt$test, opt$scaled.test))
    } else {
      opt$test <- unique(c(opt$scaled.test, opt$test))
    }
  }

  # where does "standard" appear in the opt$test vector?
  if (opt$test[1] != "none") {
    standard_idx <- which(opt$test == "standard")[1]
    if (is.na(standard_idx)) {
      # "standard" is not in the opt$test vector at all,
      # so add it
      opt$test <- c("standard", opt$test)
    } else if (length(standard_idx) > 0L && standard_idx != 1L) {
      # make sure "standard" comes first
      opt$test <- c("standard", opt$test[-standard_idx])
    }
    # a test requested more than once (eg test = c("standard", "standard",
    # "satorra.bentler")) is computed and reported once
    opt$test <- unique(opt$test)
  }

  # final check
  wrong_idx <- which(!opt$test %in% c(
    "none", "standard", "satorra.bentler",
    "yuan.bentler", "yuan.bentler.mplus",
    "yuan.chan", # SAM-only (sam.method = "global"); ignored elsewhere
    "mean.var.adjusted", "scaled.shifted",
    "mean.var.adjusted.corrected", "scaled.shifted.corrected",
    "browne.residual.adf", "browne.residual.nt",
    "browne.residual.nt.model",
    "browne.residual.adf.model",
    "bollen.stine"
  ))
  fmg_idx <- which(vapply(opt$test, lav_test_fmg_is_fmg, logical(1L)))
  wrong_idx <- setdiff(wrong_idx, fmg_idx)
  if (length(wrong_idx) > 0L) {
    lav_msg_stop(gettextf(
      "invalid option(s) for test argument: %1$s. Possible options are: %2$s.",
      lav_msg_view(opt$test[wrong_idx]),
      lav_msg_view(c(
        "none", "standard", "browne.residual.adf",
        "browne.residual.nt", "browne.residual.adf.model",
        "browne.residual.nt.model", "satorra.bentler",
        "yuan.bentler", "yuan.bentler.mplus",
        "mean.var.adjusted", "scaled.shifted",
        "mean.var.adjusted.corrected", "scaled.shifted.corrected",
        "bollen.stine"
      ), log_sep = "or")
    ))
  }

  # bounds
  if (is.null(opt$bounds)) {
    if (length(opt$optim.bounds) > 0L) {
      opt$bounds <- "user"
    } else {
      opt$bounds <- "none" # for now
    }
  } else if (is.logical(opt$bounds)) {
    if (opt$bounds) {
      opt$bounds <- "wide" # default for most estimators
    } else {
      opt$bounds <- "none"
    }
  }

  # optim.bounds
  if (length(opt$optim.bounds) > 0L) {
    # opt$bounds should be "default", or "user" (or "none")
    if (any(opt$bounds == c("default", "none", "user"))) {
      opt$bounds <- "user"
    } else {
      lav_msg_stop(
        gettext("bounds and optim_bounds arguments can not be used together;
                remove the bounds= argument or set it to \"user\".")
      )
    }
  }

  # handle different 'profiles'
  if (opt$bounds == "none") {
    opt$optim.bounds <- list(
      lower = character(0L),
      upper = character(0L)
    )
  } else if (opt$bounds == "user") {
    if (length(opt$optim.bounds) == 0L) {
      lav_msg_stop(gettextf(
        "bounds= is %s but optim_bounds= argument is empty", dQuote("user")
      ))
    }
  } else if (opt$bounds == "default" || opt$bounds == "wide") {
    opt$optim.bounds <- list(
      lower = c("ov.var", "lv.var", "loadings", "covariances"),
      upper = c("ov.var", "lv.var", "loadings", "covariances"),
      lower_factor = c(1.05, 1.0, 1.1, 1.0),
      upper_factor = c(1.20, 1.3, 1.1, 1.0),
      min_reliability_marker = 0.1,
      min_var_lv_endo = 0.005
    )
  } else if (opt$bounds == "wide.zerovar") {
    opt$optim.bounds <- list(
      lower = c("ov.var", "lv.var", "loadings", "covariances"),
      upper = c("ov.var", "lv.var", "loadings", "covariances"),
      lower_factor = c(1.00, 1.0, 1.1, 1.0),
      upper_factor = c(1.20, 1.3, 1.1, 1.0),
      min_reliability_marker = 0.1,
      min_var_lv_endo = 0.005
    )
  } else if (opt$bounds == "standard") {
    opt$optim.bounds <- list(
      lower = c("ov.var", "lv.var", "loadings", "covariances"),
      upper = c("ov.var", "lv.var", "loadings", "covariances"),
      lower_factor = c(1.0, 1.0, 1.0, 0.999),
      upper_factor = c(1.0, 1.0, 1.0, 0.999),
      min_reliability_marker = 0.1,
      min_var_lv_endo = 0.005
    )
  } else if (opt$bounds == "pos.var") {
    opt$optim.bounds <- list(
      lower = c("ov.var", "lv.var"),
      lower_factor = c(1, 1),
      min_reliability_marker = 0.0,
      min_var_lv_exo = 0.0,
      min_var_lv_endo = 0.0
    )
  } else if (opt$bounds == "pos.ov.var") {
    opt$optim.bounds <- list(
      lower = c("ov.var"),
      lower_factor = 1
    )
  } else if (opt$bounds == "pos.lv.var") {
    opt$optim.bounds <- list(
      lower = c("lv.var"),
      lower_factor = 1,
      min_reliability_marker = 0.0,
      min_var_lv_exo = 0.0,
      min_var_lv_endo = 0.0
    )
  }

  # rotations.args
  if (!is.list(opt$rotation.args)) {
    lav_msg_stop(gettext("rotation_args should be a list."))
  }

  # transform names rotation.args to snake_case
  opt$rotation.args <- lav_snake_case(opt$rotation.args)

  # force orthogonal for some rotation algorithms
  if (any(opt$rotation == c(
    "varimax", "entropy", "mccammon",
    "tandem1", "tandem2"
  ))) {
    opt$rotation.args$orthogonal <- TRUE
  }

  # if target, check target matrix, and set order.lv.by to = "none"
  if (opt$rotation == "target.strict" || opt$rotation == "pst") {
    target <- opt$rotation.args$target
    if (is.null(target)) {
      lav_msg_stop(gettext("rotation target matrix is NULL"))
    }
    if (is.list(target)) {
      if (!all(sapply(target, is.matrix))) {
        lav_msg_stop(gettext("the target list contains
                              elements that are not a matrix"))
      }
    } else if (!is.matrix(target)) {
      lav_msg_stop(gettext("rotation target matrix is not a matrix"))
    }
    opt$rotation.args$order_lv_by <- "none"
  }

  if (opt$rotation == "pst") {
    target_mask <- opt$rotation.args$target_mask
    if (is.null(target_mask) || length(target_mask) == 0L) {
      # lav_msg_stop(gettext("rotation target_mask matrix is NULL"))
      if (is.matrix(target)) {
        tmp <- matrix(1L, nrow = nrow(target), ncol = ncol(target))
        tmp[target != 0] <- 0L # ignore these (non-zero) elements
        opt$rotation.args$target_mask <- target_mask <- tmp
      } else if (is.list(target)) {
        # lapply preserves the names (if any) of the target list
        out <- lapply(target, function(tt) {
          tmp <- matrix(1L, nrow = nrow(tt), ncol = ncol(tt))
          tmp[tt != 0] <- 0L # ignore these (non-zero) elements
          tmp
        })
        opt$rotation.args$target_mask <- target_mask <- out
      }
    }
    if (is.list(target_mask)) {
      if (!all(sapply(target_mask, is.matrix))) {
        lav_msg_stop(gettext("the target_mask list contains
                              elements that are not a matrix"))
      }
    } else if (!is.matrix(target_mask)) {
      lav_msg_stop(gettext("rotation target_mask matrix is not a matrix"))
    }
    if (is.list(target) && !is.list(target_mask)) {
      lav_msg_stop(gettext("target is a list, but target_mask is not a list"))
    }
    if (is.list(target_mask) && !is.list(target)) {
      lav_msg_stop(gettext("target_mask is a list, but target is not a list"))
    }
    if (is.list(target) && is.list(target_mask)) {
      if (length(target) != length(target_mask)) {
        lav_msg_stop(gettext("length(target) != length(target_mask)"))
      }
      # a *named* list is keyed by the efa block labels; a *nameless* list
      # is interpreted per group -- both lists must use the same convention
      target_named <- !is.null(names(target)) && any(nzchar(names(target)))
      mask_named <- !is.null(names(target_mask)) &&
        any(nzchar(names(target_mask)))
      if (target_named != mask_named) {
        lav_msg_stop(gettext(
          "target and target_mask must either both be named lists (with the efa block labels as names), or both be nameless lists (one element per group)."))
      }
      if (target_named && !setequal(names(target), names(target_mask))) {
        lav_msg_stop(gettext(
          "the names of the target list do not match the names of the target_mask list."))
      }
    }
  }

  # if NAs, force opt$rotation to be 'pst' and create target_mask
  if (opt$rotation == "target.strict") {
    # matrix
    warn_flag <- FALSE
    if (is.matrix(target) && anyNA(target)) {
      warn_flag <- TRUE
      opt$rotation <- "pst"
      target_mask <- matrix(1, nrow = nrow(target), ncol = ncol(target))
      target_mask[is.na(target)] <- 0
      opt$rotation.args$target_mask <- target_mask

      # list
    } else if (is.list(target) && any(sapply(target, anyNA))) {
      warn_flag <- TRUE
      opt$rotation <- "pst"
      # create a mask for *every* element (all-ones if no NA values);
      # lapply preserves the names (if any) of the target list
      opt$rotation.args$target_mask <- lapply(target, function(tt) {
        tmp <- matrix(1, nrow = nrow(tt), ncol = ncol(tt))
        tmp[is.na(tt)] <- 0
        tmp
      })
    }
    if (warn_flag) {
      lav_msg_warn(gettext(
        "switching to PST rotation as target matrix contains NA values"
      ))
    }
  }

  # set row_weights
  opt$rotation.args$row_weights <- tolower(opt$rotation.args$row_weights)
  if (opt$rotation.args$row_weights == "default") {
    # the default is "none", except for varimax and promax
    if (any(opt$rotation == c("varimax", "promax"))) {
      opt$rotation.args$row_weights <- "kaiser"
    } else {
      opt$rotation.args$row_weights <- "none"
    }
  }

  # (bifactor rotation: order_lv_by is applied to the specific factors only;
  # the general factor stays in the first column -- see lav_mat_rotate())

  # no standard errors for promax (for now)...
  if (opt$rotation == "promax") {
    opt$se <- "none"
    opt$rotation.args$algorithm <- "promax"
    opt$rotation.args$rstarts <- 0L
  }

  # correlation
  opt$.correlation.ml <- FALSE
  if (opt$correlation) {
    # an ML-family estimator (single level, complete data,
    # conditional.x = FALSE) uses the Delta-augmentation: the covariance
    # model Sigma = Delta P(theta) Delta with FREE scale parameters
    # Delta (the ~*~ rows) and unit-diagonal P, fit by ordinary
    # covariance-metric ML in the FULL moment space. This is a genuine
    # likelihood (also when sample.cov is a correlation matrix: the
    # augmented model is exactly scale-equivariant, so the
    # correlation-metric estimates, standard errors and test statistic
    # do not depend on the scaling of the input). Since 0.7-1 this is
    # also the DEFAULT route: when the estimator is left unspecified,
    # we only fall back to GLS (quietly) for settings the
    # Delta-augmentation does not support.
    # missing = "ml" (FIML) is supported on the ML route (since 0.7-2):
    # the casewise/pattern likelihood simply consumes the Delta-augmented
    # implied moments Sigma = Delta P(theta) Delta and Mu.
    # conditional.x = TRUE (since 0.7-2): the exogenous x are
    # standardized at the DATA level (a fixed transformation -- we
    # condition on x), the y-side scales are free ~*~ parameters, and
    # the completion targets unit MARGINAL variances in the P metric
    correlation_ml_ok <-
      (!opt$conditional.x && any(opt$missing == c("listwise", "ml"))) ||
      (opt$conditional.x && opt$missing == "listwise")
    # unsupported missing-data settings on the ML route: say so BEFORE the
    # GLS fallback below, which would otherwise warn about switching the
    # estimator and then complain that an ML-family estimator is needed
    if (lav_options_estimatorgroup(opt$estimator) == "ML" &&
        any(opt$missing == c("ml", "ml.x"))) {
      if (opt$missing == "ml.x") {
        lav_msg_stop(gettext(
          "correlation structures do not support missing = \"ml.x\"; use
           missing = \"ml\" (with conditional_x = FALSE) or
           missing = \"listwise\"."))
      }
      if (opt$conditional.x) {
        lav_msg_stop(gettext(
          "correlation structures with missing = \"ml\" are not supported
           when conditional_x = TRUE; use conditional_x = FALSE (the
           exogenous covariates are then part of the joint model, with
           fixed_x = TRUE), or missing = \"listwise\"."))
      }
    }
    if (lav_options_estimatorgroup(opt$estimator) == "ML" &&
        correlation_ml_ok) {
      opt$.correlation.ml <- TRUE
      # NO std.ov: the analysis runs in the original covariance metric,
      # and the free Delta parameters absorb the scales
    } else {
      # standardize
      opt$std.ov <- TRUE
      # if ML (or any ML-family variant, e.g. MLR/MLM/MLF), switch to
      # GLS: silently when the estimator was left at its default; with a
      # warning for the (still unsupported) explicit-ML combinations.
      # The ML-only se/test/information flavours (already resolved by
      # the per-estimator dispatch above) are remapped to their GLS
      # analogues.
      if (lav_options_estimatorgroup(opt$estimator) == "ML") {
        if (!estimator_default) {
          lav_msg_warn(gettextf(
            "estimator %s is not supported for correlation structures in
            this setting; switching to estimator GLS.",
            opt$estimator.orig))
        }
        if (opt$se == "robust.huber.white") {
          opt$se <- "robust.sem"
        }
        yb_idx <- which(opt$test %in% c("yuan.bentler",
                                        "yuan.bentler.mplus"))
        if (length(yb_idx) > 0L) {
          opt$test[yb_idx] <- "satorra.bentler"
        }
        opt$information[opt$information == "first.order"] <- "expected"
        opt$estimator <- "gls"
      }
    }
    if (any(opt$missing == c("ml", "ml.x")) && !opt$.correlation.ml) {
      lav_msg_stop(gettextf(
        "correlation structures with missing = \"ml\" require an
        ML-family estimator (estimator %s was requested); use
        estimator = \"ML\" (or \"MLR\"), or missing = \"listwise\".",
        opt$estimator.orig))
    }
    if (opt$.multilevel) {
      lav_msg_stop(gettext(
        "correlation structures only work for single-level data."
      ))
    }
    if (opt$representation == "RAM") {
      lav_msg_stop(gettext(
        "correlation structures only work for representation = \"LISREL\"."
      ))
    }
    # estimators with their own moment/vcov machinery cannot handle
    # correlation structures (yet); fail early with a clear message (most
    # of these would otherwise fail late, or silently return starting
    # values)
    if (any(lav_options_estimatorgroup(opt$estimator) ==
            c("IV", "JS", "JSA", "MGM", "DLS", "NTRLS",
              "FML", "REML", "MML"))) {
      lav_msg_stop(gettextf(
        "estimator %s does not support correlation structures.",
        opt$estimator.orig))
    }
    # the two-stage missing data machinery works with covariance-metric
    # (EM) moments only; note that missing = "ml" with a least-squares
    # estimator is silently rerouted to two.stage (see above), so it ends
    # up here as well
    if (any(opt$missing == c("two.stage", "robust.two.stage"))) {
      lav_msg_stop(gettext(
        "correlation structures do not support two-stage missing data
        (missing = \"two.stage\" or \"robust.two.stage\"); use an
        ML-family estimator with missing = \"ml\" instead."))
    }
    # Delta-augmented ML + meanstructure (since 0.7-2): ALL mean
    # parameters (nu/alpha, the ~1 rows) live in the STANDARDIZED metric;
    # the implied mean vector is Mu = Delta (nu + Lambda (I-B)^-1 alpha),
    # so the implied means still reproduce the raw sample means, while
    # the intercept estimates (and their SEs) match the std.all solution.
  }

  # sample.cov.robust
  # new in 0.6-17
  # sample.cov.robust cannot be used if:
  # - data is missing (for now),
  # - sampling weights are used
  # - estimator is (D)WLS
  # - multilevel
  # - conditional.x
  if (opt$sample.cov.robust) {
    if (opt$missing != "listwise") {
      lav_msg_stop(gettext(
        "sample_cov_robust = TRUE does not work (yet) if data is missing."
      ))
    }
    if (opt$.categorical) {
      lav_msg_stop(gettext(
        "sample_cov_robust = TRUE does not work (yet) if data is categorical"
      ))
    }
    if (opt$.clustered || opt$.multilevel) {
      lav_msg_stop(gettext(
        "sample_cov_robust = TRUE does not work (yet) if data is clustered"
      ))
    }
    if (opt$conditional.x) {
      lav_msg_stop(gettext(
        "sample_cov_robust = TRUE does not work (yet) if conditional_x = TRUE"
      ))
    }
    if (all(lav_options_estimatorgroup(opt$estimator) != c("ML", "GLS"))) {
      lav_msg_stop(gettext(
        "sample_cov_robust = TRUE does not work (yet)
        if estimator is not GLS or ML"
      ))
    }
  }

  opt$estimator <- lav_options_estimatorgroup(opt$estimator)

  # categorical (D)WLS/ULS + sandwich standard errors: the bread of the
  # robust vcov uses the observed (full-Hessian) information by default
  # (new in 0.7-2). The classic (expected-information) bread ignores the
  # second-order term of the hessian and underestimates the sampling
  # variability whenever the model does not fit perfectly -- including the
  # finite-sample misfit of a correctly specified model at small N; the
  # observed bread is consistent regardless of model fit, and reduces to
  # the classic bread for a perfectly fitting model. The classic behavior
  # remains available via information.bread = "expected". Also applies to
  # the two-level case (since 0.7-2); the test statistics are not affected.
  # (not if mimic = "Mplus": Mplus uses the expected information)
  if (opt$information.bread == "default" && opt$.categorical &&
    opt$mimic != "Mplus" &&
      opt$se == "robust.sem" &&
      opt$estimator %in% c("DWLS", "ULS")) {
    opt$information.bread <- "observed"
  }

  # information.meat.hc: the small-sample corrections of the casewise
  # sandwich meat are defined for independent observations only; the
  # cluster-robust (and two-level) meats already carry their own
  # finite-sample (G/(G-1)) correction (new in 0.7-3)
  if (is.null(opt$information.meat.hc)) {
    opt$information.meat.hc <- "HC0"
  }
  if (opt$information.meat.hc != "HC0" &&
      (opt$.clustered || opt$.multilevel)) {
    lav_msg_stop(gettextf(
      "information_meat_hc = %s is not available for clustered or
       multilevel data.", dQuote(opt$information.meat.hc, q = FALSE)))
  }

  # group.w.free
  # if(opt$group.w.free && opt$.categorical) {
  #    lav_msg_stop(gettext(
  #    "group.w.free = TRUE is not supported (yet) in the categorical setting."
  #    ))
  # }

  # in order not to break semTools and blavaan, we restore categorical:
  opt$categorical <- opt$.categorical

  if (lav_debug()) {
    cat("lavaan DEBUG: lavaanOptions OUT\n")
    str(opt)
  }

  opt
}


# presets of the multiple-group agreement rotation:
# rotation.args = list(mg_agreement = "mgfr") or "alignment". The preset
# fills in the mg_agreement_* options (and the rotation criterion and the
# mean structure) that the user did not supply: opt is the list of
# user-supplied arguments, and explicit values always win over the preset
# values. On return, mg_agreement is TRUE and mg_agreement_preset records
# the preset.
#
# "mgfr": the multigroup factor rotation of De Roover and Vermunt (2019):
#   a joint oblimin rotation with the generalized procrustes agreement
#   term, free factor scales (mean variance one), equal group weights; the
#   lavaan weight 1/3 corresponds to the unweighted ".50GP + .50O"
#   criterion recommended in that paper (lavaan's oblimin is half the
#   paper's, so w_lavaan = w / (2 - w))
# "alignment": the alignment of Mplus (Asparouhov and Muthen, 2014) for an
#   ESEM: a per-group geomin rotation (epsilon 0.01, standardized
#   indicators), followed by the alignment of the factor variances and
#   means (fixed alignment: variance one and mean zero in the first group)
#   under the relative-difference loss, with the sqrt(n_g n_h) pair weights
lav_options_mg_agreement_preset <- function(opt = list()) {
  ropts <- opt$rotation.args
  if (!is.list(ropts)) {
    return(opt)
  }
  preset <- ropts$mg_agreement
  if (!is.character(preset)) {
    preset <- ropts$mg_agreement_preset
    if (is.null(preset) || preset == "none") {
      return(opt)
    }
  }
  preset <- tolower(preset)
  if (!preset %in% c("mgfr", "alignment")) {
    lav_msg_stop(gettextf(
      "unknown mg_agreement preset %s; valid presets are %s.",
      dQuote(preset), lav_msg_view(c("mgfr", "alignment"), "none")))
  }
  if (preset == "mgfr") {
    vals <- list(
      mg_agreement_method = "procrustes",
      mg_agreement_weight = 1 / 3,
      mg_agreement_scales = "free",
      mg_agreement_rotate = TRUE,
      mg_agreement_intercepts = "none",
      mg_agreement_identification = "mean",
      mg_agreement_group_weights = "equal"
    )
    top <- list(rotation = "oblimin")
  } else {
    vals <- list(
      mg_agreement_method = "relative.alignment",
      mg_agreement_epsilon = 0.01,
      mg_agreement_weight = 1,
      mg_agreement_scales = "free",
      mg_agreement_rotate = FALSE,
      mg_agreement_intercepts = "fixed",
      mg_agreement_identification = "reference",
      mg_agreement_group_weights = "sqrt.nobs",
      geomin_epsilon = 0.01,
      std_ov = TRUE
    )
    top <- list(rotation = "geomin", meanstructure = TRUE)
  }
  # the user-supplied values win
  ropts <- modifyList(vals, ropts)
  opt <- modifyList(top, opt)
  ropts$mg_agreement <- TRUE
  ropts$mg_agreement_preset <- preset
  opt$rotation.args <- ropts
  opt
}

# the bootstrap option: either a single number (the number of bootstrap
# draws), or a list with (optional) elements:
#  - R: the number of bootstrap draws (default 1000)
#  - method: "refit" (the default): refit the model for every bootstrap
#            sample; "ij": approximate the bootstrap draws by the
#            infinitesimal jackknife (no refitting); "hoij2": idem, but
#            using the second-order infinitesimal jackknife
#  - guard: logical (default TRUE); only used if method = "hoij2": refit
#           the model for the bootstrap samples where the approximation is
#           not accurate enough
#  - guard_tol: the (estimated) distance between an approximate draw and
#           the exact solution for that bootstrap sample (in standard
#           error units) above which the model is refitted (default 0.25)
# the (optional) second argument is a list with the elements method, guard
# and/or guard_tol (the bootstrap.args option); the elements of the first
# argument win
# always returns a list(R = , method = , guard = , guard_tol = )
# (note: in the lavoptions list, only R is stored in the 'bootstrap' option;
#  the other elements are stored in the 'bootstrap.args' option)
lav_options_bootstrap <- function(bootstrap = NULL, bootstrap_args = NULL) {
  out <- list(R = 1000L, method = "refit", guard = TRUE, guard_tol = 0.25)
  if (is.null(bootstrap) && is.null(bootstrap_args)) {
    return(out)
  }
  if (!is.null(bootstrap_args) && !is.list(bootstrap_args)) {
    lav_msg_stop(gettext("The bootstrap_args option should be a list."))
  }
  if (is.null(bootstrap)) {
    bootstrap <- list()
  }
  if (is.numeric(bootstrap)) {
    bootstrap <- list(R = bootstrap[1L])
  }
  if (is.list(bootstrap) && length(bootstrap_args) > 0L) {
    boot_names <- names(bootstrap)
    if (is.null(boot_names)) {
      boot_names <- rep("", length(bootstrap))
    }
    # the first element may be unnamed: the number of bootstrap draws
    if (length(bootstrap) > 0L && !nzchar(boot_names[1L]) &&
        is.numeric(bootstrap[[1L]])) {
      boot_names[1L] <- "R"
      names(bootstrap) <- boot_names
    }
    bootstrap <- c(bootstrap_args, bootstrap)
  }
  if (is.numeric(bootstrap)) {
    bootstrap <- list(R = bootstrap[1L])
  }
  if (!is.list(bootstrap)) {
    lav_msg_stop(gettext(
      "The bootstrap option should be a single number (the number of
       bootstrap draws) or a list."))
  }
  if (length(bootstrap) > 0L) {
    opt_names <- names(bootstrap)
    if (is.null(opt_names)) {
      opt_names <- rep("", length(bootstrap))
    }
    # the first element may be unnamed: the number of bootstrap draws
    if (!nzchar(opt_names[1L]) && is.numeric(bootstrap[[1L]])) {
      opt_names[1L] <- "R"
    }
    opt_names[tolower(opt_names) %in% c("r", "bootstrap")] <- "R"
    opt_names[tolower(opt_names) == "method"] <- "method"
    opt_names[tolower(opt_names) == "guard"] <- "guard"
    opt_names[tolower(opt_names) %in% c("guard_tol", "guard.tol")] <-
      "guard_tol"
    bad_idx <- which(!opt_names %in% c("R", "method", "guard", "guard_tol"))
    if (length(bad_idx) > 0L) {
      lav_msg_stop(gettextf(
        "The bootstrap option should be a list with elements %s.",
        lav_msg_view(c("R", "method", "guard", "guard_tol"),
                     log_sep = "array")))
    }
    names(bootstrap) <- opt_names
    # the user-specified elements have been merged with the defaults; if
    # the same element occurs twice (eg guard_tol and guard.tol), the last
    # (user-specified) one wins
    bootstrap <- bootstrap[!duplicated(opt_names, fromLast = TRUE)]
  }
  if (!is.null(bootstrap$R)) {
    r <- bootstrap$R
    if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || r < 1) {
      lav_msg_stop(gettext(
        "The number of bootstrap draws (R) should be a positive integer."))
    }
    out$R <- as.integer(r)
  }
  if (!is.null(bootstrap$method)) {
    method <- bootstrap$method
    if (!is.character(method) || length(method) != 1L) {
      lav_msg_stop(gettext(
        "The bootstrap method should be a single character string."))
    }
    method <- lav_keyword_canonical(method)
    if (!method %in% c("refit", "ij", "hoij2")) {
      lav_msg_stop(gettextf(
        "Unknown bootstrap method: %1$s; valid choices are %2$s.",
        dQuote(bootstrap$method),
        lav_msg_view(c("refit", "ij", "hoij2"), log_sep = "or")))
    }
    out$method <- method
  }
  if (!is.null(bootstrap$guard)) {
    guard <- bootstrap$guard
    if (!is.logical(guard) || length(guard) != 1L || is.na(guard)) {
      lav_msg_stop(gettext(
        "The guard element of the bootstrap option should be TRUE or FALSE."))
    }
    out$guard <- guard
  }
  if (!is.null(bootstrap$guard_tol)) {
    guard_tol <- bootstrap$guard_tol
    if (!is.numeric(guard_tol) || length(guard_tol) != 1L ||
        is.na(guard_tol) || guard_tol < 0) {
      lav_msg_stop(gettext(
        "The guard_tol element of the bootstrap option should be a single
         nonnegative number."))
    }
    out$guard_tol <- as.numeric(guard_tol)
  }

  out
}
