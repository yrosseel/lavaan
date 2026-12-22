# lav_options specific per estimator in separate functions LDW 06/04/2024

# canonical names of the elements of estimator.args, for all estimators.
# lavOptions() passes the user-supplied estimator.args through
# lav_args_canonical() with these names, so that both the dot.case and the
# snake_case spelling of an element are accepted; the canonical spelling is
# what the estimator-specific code below reads, and what is stored in
# @Options$estimator.args. Add new elements here.
lav_options_estimator_args_names <- function() {
  c(
    # GLS
    "gls.v11.mplus",
    # DLS
    "dls_a", "dls_gamma_nt", "dls_ftimes_nminus1",
    # FABIN2/FABIN3, BENTLER1982
    "thetapsi_method", "GLS", "quadprog",
    # MGM
    "zero_after_efa", "psi_mapping",
    "crossload_detect", "crossload_epc", "crossload_z", "crossload_max",
    "mgm_varcov", "mgm_gamma", "mgm_jacobian", "mgm_signed",
    # JS/JSA
    "js_small_sample", "js_theta", "js_theta_bounds", "js_theta_values",
    "js_lambda_floor",
    "js_varcov_method", "js_gamma", "js_jacobian", "js_mean_structure",
    "js_vcov_gamma_modelbased",
    # IV
    "iv_method", "iv_fuller_c", "iv_samplestats", "iv_varcov_method",
    "iv_sargan", "iv_sargan_adjust", "iv_weak", "iv_weak_threshold",
    "iv_mean_structure", "iv_mimic_ml", "iv_vcov_stage1", "iv_vcov_stage2",
    "iv_vcov_gamma_modelbased", "iv_gamma", "iv_vcov_jaca_numerical",
    "iv_vcov_jacb_numerical", "iv_vcov_jack_numerical",
    # RBM
    "rbm_method",
    # penalty terms (see lav_penalty.R)
    "penalty", "pen_se", "pen_fun",
    # shrinkage towards a target (see lav_shrink.R)
    "shrinkage"
  )
}

# canonical (dot.case) names of the elements of optim.bounds
lav_options_optim_bounds_names <- function() {
  c("lower", "upper", "lower_factor", "upper_factor",
    "min_reliability_marker", "min_var_ov", "min_var_lv_exo",
    "min_var_lv_endo", "max_r2_lv_endo", "upper_factor_between")
}

lav_options_est_ml <- function(opt) {
  # ML and friends: MLF, MLM, MLMV, MLMVS, MLR                     ####
  # se
  if (opt$se == "bootstrap" &&
      opt$estimator %in% c("mlf", "mlm", "mlmv", "mlmvs", "mlr")) {
    lav_msg_stop(gettext("use ML estimator for bootstrap"))
  } else if (opt$se == "default") {
    if (opt$estimator %in% c("ml", "mlf")) {
      opt$se <- "standard"
    } else if (opt$estimator %in% c("mlm", "mlmv", "mlmvs")) {
      opt$se <- "robust.sem"
    } else if (opt$estimator == "mlr") {
      opt$se <- "robust.huber.white"
    }
  } else if (opt$se == "robust") {
    if (opt$missing %in% c("ml", "ml.x")) {
      opt$se <- "robust.huber.white"
    } else if (opt$missing == "two.stage") { # needed?
      opt$se <- "two.stage"
    } else if (opt$missing == "robust.two.stage") { # needed?
      opt$se <- "robust.two.stage"
    } else {
      opt$se <- "robust.sem"
    }
  }
  # information
  if (opt$estimator == "mlf") {
    if (opt$information[1] == "default") {
      opt$information[1] <- "first.order"
    }
    if (length(opt$information) > 1L &&
        opt$information[2] == "default") {
      opt$information[2] <- "first.order"
    }
  }
  # test
  if (!opt$test[1] == "none") {
    if (opt$estimator %in% c("ml", "mlf")) {
      if (opt$test[1] == "default") {
        opt$test <- "standard"
        # new in 0.7-3: add Browne's residual test as an additional
        # default test statistic (its type I error rates are much closer
        # to the nominal level than those of the standard LRT), but only
        # in settings where it is available:
        # - not when missing = "pairwise" (no suitable Gamma)
        # - with sampling weights, all NT statistics (including the
        #   standard test) are inflated; use the ADF-based version
        #   instead (as does estimator = "GLS"), which needs complete
        #   data and joint (non-conditional.x) moments
        # - two-level data (since 0.7-4): the NT model-based version
        #   (also with conditional.x = TRUE); with incomplete data, the
        #   sample-based version (as for single-level data, see below)
        if (isTRUE(opt$.multilevel)) {
          if (!isTRUE(opt$.sampling.weights)) {
            if (opt$missing %in% c("ml", "ml.x")) {
              opt$test <- c("standard", "browne.residual.nt")
            } else {
              opt$test <- c("standard", "browne.residual.nt.model")
            }
          }
        } else if (opt$missing != "pairwise") {
          if (isTRUE(opt$.sampling.weights)) {
            if (opt$missing == "listwise" && !isTRUE(opt$conditional.x)) {
              opt$test <- c("standard", "browne.residual.adf")
            }
          } else if (opt$missing %in% c("ml", "ml.x", "two.stage",
                                        "robust.two.stage")) {
            # incomplete data: the sample-based version (the observed
            # information of the saturated model, at the saturated
            # estimates); the model-based version is conservative and
            # has less power with incomplete data
            opt$test <- c("standard", "browne.residual.nt")
          } else {
            opt$test <- c("standard", "browne.residual.nt.model")
          }
        }
      } # else {
      #    opt$test <- union("standard", opt$test)
      # }
    } else if (opt$estimator == "mlm") {
      if (opt$test[1] == "default") {
        opt$test <- "satorra.bentler"
      } else {
        opt$test <- union("satorra.bentler", opt$test)
      }
    } else if (opt$estimator == "mlmv") {
      if (opt$test[1] == "default") {
        opt$test <- "scaled.shifted"
      } else {
        opt$test <- union("scaled.shifted", opt$test)
      }
    } else if (opt$estimator == "mlmvs") {
      if (opt$test[1] == "default") {
        opt$test <- "mean.var.adjusted"
      } else {
        opt$test <- union("mean.var.adjusted", opt$test)
      }
    }
  }
  opt
}

lav_options_est_gls <- function(opt) {
  # GLS                                                            ####
  # FIXME: catch clustered, ...
  if (opt$.categorical) {
    lav_msg_stop(gettext(
      "ordered categorical data is not supported when estimator is GLS."))
  }
  # note: two-level GLS never arrives here: it is handled as two-level
  # WLS with a normal-theory weight matrix (see the multilevel section of
  # lav_options_set(), and lav_samp_wls_2l())
  # two-stage missing data: estimation uses the (EM) saturated moments, while
  # the SEs use the robust.sem sandwich (with the two-stage NACOV) and the
  # scaled (satorra.bentler) test; se/test/missing are set in lav_options()
  two_stage <- any(opt$missing == c("two.stage", "robust.two.stage"))
  if (two_stage) {
    return(opt)
  }
  # se
  if (opt$se == "default") {
    # GLS uses a normal-theory weight matrix, so the 'standard' se/test are
    # only valid for normal, i.i.d. data. With sampling weights the moments
    # follow the sampling design, so default to the (ADF) sandwich se and the
    # ADF-based test instead (cf. ULS).
    if (isTRUE(opt$.sampling.weights)) {
      opt$se <- "robust.sem"
    } else {
      opt$se <- "standard"
    }
  } else if (opt$se == "robust") {
    opt$se <- "robust.sem"
  }
  # test
  if (opt$test[1] == "default") {
    if (isTRUE(opt$.sampling.weights)) {
      opt$test <- "browne.residual.adf"
    } else {
      opt$test <- "standard"
    }
  }
  bad_idx <- which(!opt$test %in% c(
    "standard", "none",
    "browne.residual.nt", # == standard
    "browne.residual.nt.model",
    "browne.residual.adf",
    "browne.residual.adf.model"
  ))
  if (length(bad_idx) > 0L) {
    lav_msg_stop(gettextf(
      "invalid value(s) in test= argument when estimator is GLS: %s.",
      paste(opt$test[bad_idx], collapse = " ")))
  }
  # missing
  opt$missing <- "listwise" # also pairwise?
  opt
}

lav_options_est_ntrls <- function(opt) {
  # NTRLS (experimental)                                           ####
  # optim.gradient
  opt$optim.gradient <- "numerical"
  # se
  if (opt$se == "default") {
    opt$se <- "standard"
  }
  # test
  if (opt$test[1] == "default") {
    opt$test <- "standard"
  }
  bad_idx <- which(!opt$test %in% c(
    "standard", "none",
    "browne.residual.nt",
    "browne.residual.nt.model",
    "browne.residual.adf",
    "browne.residual.adf.model"
  ))
  if (length(bad_idx) > 0L) {
    lav_msg_stop(gettextf(
      "invalid value(s) in test= argument when estimator is NTRLS: %s.",
      paste(opt$test[bad_idx], collapse = " ")))
  }
  # missing
  opt$missing <- "listwise"
  opt
}

lav_options_est_catml <- function(opt) {
  # catML (experimental)                                           ####
  # optim.gradient
  opt$optim.gradient <- "numerical" # for now
  # force correlation = TRUE, and categorical = FALSE
  opt$correlation <- TRUE
  opt$.categorical <- FALSE # we 'pretend' to have continuous data!
  # se
  if (opt$se == "default") {
    opt$se <- "robust.sem" # for now
  }
  # test
  if (opt$test[1] == "default") {
    opt$test <- "satorra.bentler"
  }
  # missing
  if (opt$missing %in% c("listwise", "pairwise")) {
    # nothing to do
  } else if (opt$missing == "default") {
    opt$missing <- "listwise"
  } else {
    lav_msg_stop(gettext(
      "missing argument should be listwise or pairwise if estimator is catML"))
  }
  opt
}

lav_options_est_wls <- function(opt) {
  # WLS                                                            ####
  # two-stage missing data: see lav_options_est_gls()
  if (any(opt$missing == c("two.stage", "robust.two.stage"))) {
    return(opt)
  }
  # se
  if (opt$se == "default") {
    opt$se <- "standard"
  } else if (opt$se == "robust.sem.nt") {
    # the WLS weight matrix is derived from the (single) NACOV slot,
    # which must then hold the ADF Gamma; a normal-theory sandwich is
    # not available
    lav_msg_stop(gettext(
      "se = \"robust.sem.nt\" is not supported when estimator is WLS;
      use se = \"robust.sem\" instead."))
  }
  # test
  if (opt$test[1] == "default") {
    opt$test <- "standard"
  }
  bad_idx <- which(!opt$test %in% c(
    "standard", "none",
    "browne.residual.nt",
    "browne.residual.nt.model",
    "browne.residual.adf", # == standard
    "browne.residual.adf.model"
  ))
  if (length(bad_idx) > 0L) {
    # (two-level GLS is handled as two-level WLS: show the estimator that
    # was requested)
    lav_msg_stop(gettextf(
      "invalid value(s) in test= argument when estimator is %1$s: %2$s.",
      if (identical(opt$estimator.orig, "GLS")) "GLS" else "WLS",
      paste(opt$test[bad_idx], collapse = " ")))
  }
  # missing
  # opt$missing <- "listwise" (could be pairwise)
  opt
}

lav_options_est_dls <- function(opt) {
  # DLS                                                            ####
  # no categorical
  if (opt$.categorical) {
    lav_msg_stop(gettext(
      "ordered categorical data is not supported when estimator is DLS."))
  }
  # se
  if (opt$se == "default") {
    opt$se <- "robust.sem"
  } else if (opt$se == "robust.sem.nt") {
    # the DLS weight matrix is derived from the (single) NACOV slot,
    # which must then hold the ADF Gamma; a normal-theory sandwich is
    # not available
    lav_msg_stop(gettext(
      "se = \"robust.sem.nt\" is not supported when estimator is DLS;
      use se = \"robust.sem\" instead."))
  }
  # test
  if (opt$test[1] == "default") {
    opt$test <- "satorra.bentler"
  }
  bad_idx <- which(!opt$test %in% c(
    "standard", "none",
    "satorra.bentler",
    "browne.residual.nt", # == standard
    "browne.residual.nt.model",
    "browne.residual.adf",
    "browne.residual.adf.model"
  ))
  if (length(bad_idx) > 0L) {
    lav_msg_stop(gettextf(
      "invalid value(s) in test= argument when estimator is DLS: %s.",
      paste(opt$test[bad_idx], collapse = " ")))
  }
  # always include "satorra.bentler"
  if (opt$test[1] %in% c(
    "browne.residual.nt", "browne.residual.adf",
    "browne.residual.nt.model",
    "browne.residual.adf.model"
  )) {
    opt$test <- union("satorra.bentler", opt$test)
  }
  # missing (two-stage missing data keeps the EM moments; see
  # lav_options_est_gls())
  if (!any(opt$missing == c("two.stage", "robust.two.stage"))) {
    opt$missing <- "listwise"
  }
  # estimator.args
  if (is.null(opt$estimator.args)) {
    opt$estimator.args <- list(
      dls_a = 1.0, dls_gamma_nt = "model",
      dls_ftimes_nminus1 = FALSE
    )
  } else {
    if (is.null(opt$estimator.args$dls_a)) {
      opt$estimator.args$dls_a <- 1.0
    } else {
      stopifnot(is.numeric(opt$estimator.args$dls_a))
      if (opt$estimator.args$dls_a < 0.0 ||
          opt$estimator.args$dls_a > 1.0) {
        lav_msg_stop(gettext(
          "dls_a value in estimator_args must be between 0 and 1."))
      }
    }
    if (is.null(opt$estimator.args$dls_gamma_nt)) {
      opt$estimator.args$dls_gamma_nt <- "model"
    } else {
      stopifnot(is.character(opt$estimator.args$dls_gamma_nt))
      opt$estimator.args$dls_gamma_nt <-
        tolower(opt$estimator.args$dls_gamma_nt)
      if (!opt$estimator.args$dls_gamma_nt %in% c("sample", "model")) {
        lav_msg_stop(gettextf(
          "dls_gamma_nt value in estimator_args must be either %s.",
          lav_msg_view(c("sample", "model"), log_sep = "or")))
      }
    }
    if (is.null(opt$estimator.args$dls_ftimes_nminus1)) {
      opt$estimator.args$dls_ftimes_nminus1 <- FALSE
    } else {
      stopifnot(is.logical(opt$estimator.args$dls_ftimes_nminus1))
    }
  }
  if (opt$estimator.args$dls_gamma_nt == "sample") {
    if (opt$optim.method %in% c("nlminb", "gn")) {
      # nothing to do
    } else if (opt$optim.method == "default") {
      opt$optim.method <- "gn"
    } else {
      lav_msg_stop(gettext(
        "optim_method must be either nlminb or gn if estimator is DLS."))
    }
  } else {
    if (opt$optim.method %in% c("gn")) {
      # nothing to do
    } else if (opt$optim.method == "default") {
      opt$optim.method <- "gn"
    } else if (opt$optim.method == "nlminb") {
      opt$optim.gradient <- "numerical"
    } else {
      lav_msg_stop(gettext(
        "optim_method must be either nlminb or gn if estimator is DLS."))
    }
  }
  opt
}

lav_options_est_dwls <- function(opt) {
  # DWLS, WLSM, WLSMV, WLSMVS                                      ####
  # two-stage missing data (plain DWLS only; the scaled variants are
  # rejected in lav_options_set()): see lav_options_est_gls()
  if (any(opt$missing == c("two.stage", "robust.two.stage"))) {
    return(opt)
  }
  # new in 0.6-17: if !categorical, give a warning
  # changed in 0.7-1: catch this earlier
  #if (!opt$.categorical) {
  #  lav_msg_warn(gettextf(
  #    "estimator %s is not recommended for continuous data.
  #    Did you forget to set the ordered= argument?",
  #    dQuote(lav_options_estimatorgroup(opt$estimator))))
  #}
  # se
  if (opt$se == "bootstrap" &&
      opt$estimator %in% c("wlsm", "wlsmv", "wlsmvs")) {
    lav_msg_stop(gettext("use (D)WLS estimator for bootstrap"))
  } else if (opt$se == "default") {
    if (opt$estimator == "dwls" && !opt$.categorical) {
      # opt$se <- "standard"
      # with continuous data, DWLS follows the same defaults as ULS: with
      # sampling weights, use the ADF-based se (and, below, the ADF test)
      if (isTRUE(opt$.sampling.weights)) {
        opt$se <- "robust.sem"
      } else {
        opt$se <- "robust.sem.nt" # new in 0.6-21
      }
    } else {
      opt$se <- "robust.sem"
    }
  } else if (opt$se == "robust") {
    opt$se <- "robust.sem"
  } else if (opt$se == "robust.sem.nt" && opt$.categorical) {
    # no normal-theory Gamma in the categorical setting
    lav_msg_stop(gettext(
      "se = \"robust.sem.nt\" is not available for categorical data;
      use se = \"robust.sem\" instead."))
  }
  # test
  if (!opt$test[1] == "none") {
    if (opt$estimator == "dwls") {
      if (opt$test[1] == "default" && !opt$.categorical) {
        if (opt$correlation || isTRUE(opt$.multilevel)) {
          # the browne.residual.* tests are not available for correlation
          # structures on this route (the residual vector and the
          # correlation-structure Gamma do not match); use the standard
          # test instead; the same holds for two-level data (where Browne's
          # residual tests are only available for estimator ML)
          opt$test <- "standard"
        } else if (opt$se == "robust.sem") { # user-specified?
          opt$test <- "browne.residual.adf" # new in 0.7-1
          opt$standard.test <- "browne.residual.adf"
          opt$scaled.test <- "browne.residual.adf"
        } else {
          opt$test <- "browne.residual.nt" # new in 0.6-21
          opt$standard.test <- "browne.residual.nt"
          opt$scaled.test <- "browne.residual.nt"
        }
      } else if (opt$test[1] == "default" && opt$.categorical) {
        opt$test <- "standard" # bad choice!
      } else {
        opt$test <- union("standard", opt$test)
      }
    } else if (opt$estimator == "wlsm") {
      if (opt$test[1] == "default") {
        opt$test <- "satorra.bentler"
      } else {
        opt$test <- union("satorra.bentler", opt$test)
      }
    } else if (opt$estimator == "wlsmv") {
      if (opt$test[1] == "default") {
        opt$test <- "scaled.shifted"
      } else {
        opt$test <- union("scaled.shifted", opt$test)
      }
    } else if (opt$estimator == "wlsmvs") {
      if (opt$test[1] == "default") {
        opt$test <- "mean.var.adjusted"
      } else {
        opt$test <- union("mean.var.adjusted", opt$test)
      }
    }
  }
  opt
}

lav_options_est_uls <- function(opt) {
  # ULS, ULSM, ULSMV, ULSMVS                                       ####
  # two-stage missing data: see lav_options_est_gls()
  if (any(opt$missing == c("two.stage", "robust.two.stage"))) {
    return(opt)
  }
  # se
  if (opt$se == "bootstrap" &&
      opt$estimator %in% c("ulsm", "ulsmv", "ulsmvs")) {
    lav_msg_stop(gettext("use ULS estimator for bootstrap"))
  } else if (opt$se == "default") {
    if (opt$estimator == "uls" && !opt$.categorical) {
      #opt$se <- "standard"
      # with sampling weights, the (ADF) full Gamma is computed, so we can
      # default to the ADF-based robust SE (and, below, the ADF-based test)
      # instead of the normal-theory versions
      if (isTRUE(opt$.sampling.weights)) {
        opt$se <- "robust.sem"
      } else {
        opt$se <- "robust.sem.nt" # new in 0.6-21
      }
    } else {
      opt$se <- "robust.sem"
    }
  } else if (opt$se == "robust") {
    opt$se <- "robust.sem"
  } else if (opt$se == "robust.sem.nt" && opt$.categorical) {
    # no normal-theory Gamma in the categorical setting
    lav_msg_stop(gettext(
      "se = \"robust.sem.nt\" is not available for categorical data;
      use se = \"robust.sem\" instead."))
  }
  # test
  if (!opt$test[1] == "none") {
    if (opt$estimator == "uls") {
      if (opt$test[1] == "default" && !opt$.categorical) {
        if (opt$correlation || isTRUE(opt$.multilevel)) {
          # the browne.residual.* tests are not available for correlation
          # structures on this route (the residual vector and the
          # correlation-structure Gamma do not match); use the standard
          # test instead; the same holds for two-level data (where Browne's
          # residual tests are only available for estimator ML)
          opt$test <- "standard"
        } else if (opt$se == "robust.sem") { # user-specified?
          opt$test <- "browne.residual.adf" # new in 0.7-1
          opt$standard.test <- "browne.residual.adf"
          opt$scaled.test <- "browne.residual.adf"
        } else {
          opt$test <- "browne.residual.nt" # new in 0.6-21
          opt$standard.test <- "browne.residual.nt"
          opt$scaled.test <- "browne.residual.nt"
        }
      } else if (opt$test[1] == "default" && opt$.categorical) {
        opt$test <- "standard"
      } else {
        opt$test <- union("standard", opt$test)
      }
    } else if (opt$estimator == "ulsm") {
      if (opt$test[1] == "default") {
        opt$test <- "satorra.bentler"
      } else {
        opt$test <- union("satorra.bentler", opt$test)
      }
    } else if (opt$estimator == "ulsmv") {
      if (opt$test[1] == "default") {
        opt$test <- "scaled.shifted"
      } else {
        opt$test <- union("scaled.shifted", opt$test)
      }
    } else if (opt$estimator == "ulsmvs") {
      if (opt$test[1] == "default") {
        opt$test <- "mean.var.adjusted"
      } else {
        opt$test <- union("mean.var.adjusted", opt$test)
      }
    }
  }
  opt
}

lav_options_est_pml <- function(opt) {
  # PML                                                            ####
  # se
  if (opt$se == "default") {
    opt$se <- "robust.huber.white"
  }

  # information
  opt$information[1] <- "observed"
  if (length(opt$information) > 1L &&
      opt$information[2] == "default") {
    opt$information[2] <- "observed"
  }
  if (length(opt$observed.information) > 1L &&
      opt$observed.information[2] == "default") {
    opt$observed.information[2] <- "hessian"
  }

  # test
  if (length(opt$test) > 1L) {
    lav_msg_stop(gettext(
      "only a single test statistic is allowed when estimator is PML."))
  }
  if (!opt$test[1] == "none") {
    opt$test <- "mean.var.adjusted"
  }
  opt
}

lav_options_est_fml <- function(opt) {
  # FML - UMN                                                      ####
  # optim.gradient
  opt$optim.gradient <- "numerical"
  # se
  if (opt$se == "default") {
    opt$se <- "standard"
  }
  # information
  opt$information[1] <- "observed"
  if (length(opt$information) > 1L &&
      opt$information[2] == "default") {
    opt$information[2] <- "observed"
  }
  # test
  if (!opt$test[1] == "none") {
    opt$test <- "standard"
  }
  opt
}

lav_options_est_reml <- function(opt) {
  # REML                                                           ####
  # se
  if (opt$se == "default") {
    opt$se <- "standard"
  }
  # information
  opt$information[1] <- "observed"
  if (length(opt$information) > 1L &&
      opt$information[2] == "default") {
    opt$information[2] <- "observed"
  }
  # test
  if (!opt$test[1] == "none") {
    opt$test <- "standard"
  }
  # missing
  opt$missing <- "listwise"
  opt
}

lav_options_est_mml <- function(opt) {
  # MML                                                            ####
  # se
  if (opt$se == "default") {
    opt$se <- "standard"
  }
  # information
  opt$information[1] <- "observed"
  opt$meanstructure <- TRUE
  if (length(opt$information) > 1L &&
      opt$information[2] == "default") {
    opt$information[2] <- "observed"
  }
  # test
  if (!all(opt$test %in% c("default", "none", "standard"))) {
    lav_msg_warn(gettextf(
      "test statistic(s) %s not available with estimator = \"MML\";
       no test statistic will be computed.",
      lav_msg_view(opt$test[!opt$test %in%
                            c("default", "none", "standard")], "none")))
  }
  opt$test <- "none"
  # link
  if (opt$link == "default") {
    # opt$link <- "logit"
    opt$link <- "probit"
  } else if (opt$link %in% c("logit", "probit")) {
    # nothing to do
  } else {
    lav_msg_stop(gettext("link must be `logit' or `probit'"))
  }
  # parameterization
  if (opt$parameterization == "default") {
    opt$parameterization <- "mml"
  } else {
    lav_msg_stop(gettext(
      "parameterization argument is ignored if estimator = MML"))
  }
  opt
}

# the default (Browne residual-based) test statistic of the noniterative
# estimators (IV, JS/JSA, MGM) with two-stage missing data: the sample-based
# versions, where Gamma is the covariance matrix of the saturated (EM)
# estimates that is also used for the standard errors: the inverted
# observed information of the saturated model (two.stage: nt), or the
# sandwich (robust.two.stage -- also if sampling weights are used --: adf)
lav_options_browne_two_stage <- function(opt) {
  if (identical(opt$missing, "robust.two.stage")) {
    "browne.residual.adf"
  } else {
    "browne.residual.nt"
  }
}

lav_options_est_fabin <- function(opt) {
  # FABIN, MULTIPLE-GROUP-METHOD (MGM), BENTLER1982, ...           ####
  # experimental, for cfa or sam only
  mgm_flag <- lav_options_estimatorgroup(opt$estimator) == "MGM"

  # missing data (MGM only)
  # - two.stage / robust.two.stage: use the (saturated) EM moments of the
  #   unrestricted (h1) model for point estimation (they replace the
  #   sample statistics), with standard errors based on the two-stage
  #   moment covariance (see lav_noniter_vcov()); missing = "ml" is
  #   mapped to "two.stage" in lav_options()
  # - anything else falls back to listwise deletion
  two_stage <- mgm_flag &&
    any(opt$missing == c("two.stage", "robust.two.stage"))
  if (!two_stage) {
    opt$missing <- "listwise" # for now
  }

  # se: the general missing = two.stage handling (in lav_options()) sets
  # se to (robust.)two.stage, but the MGM standard errors have their own
  # machinery that reads opt$missing to pick the two-stage moment
  # covariance; reset to "standard" here
  if (any(opt$se == c("default", "two.stage", "robust.two.stage"))) {
    # the MGM estimator has delta-method standard errors over the sample
    # moments (lav_noniter_vcov); the other noniterative estimators in
    # this family do not (yet)
    if (mgm_flag) {
      opt$se <- "standard"
    } else {
      opt$se <- "none"
    }
  } else if (opt$se == "robust") {
    if (!mgm_flag) {
      # only the MGM estimator has the robust (ADF-Gamma) flavor
      lav_msg_stop(gettextf(
        "estimator %s does not support se = \"robust\".",
        lav_options_estimatorgroup(opt$estimator)))
    } else if (two_stage) {
      # under two-stage missing data the moment ACOV is governed by the
      # missing= argument (two.stage vs robust.two.stage), not by the
      # Gamma flavor
      lav_msg_warn(gettext(
        "se = \"robust\" is not available with two-stage missing data;
         use missing = \"robust.two.stage\" for the robust two-stage
         moment covariance. Se is set to \"standard\"."))
      opt$se <- "standard"
    }
  }
  # bounds
  if (!is.null(opt$bounds) && opt$bounds == "default" &&
      length(opt$optim.bounds) == 0L) {
    opt$bounds <- "standard"
  }
  # test: for MGM only the Browne residual tests are meaningful; the
  # default is the normal-theory version (as for the IV/JS estimators).
  # With two-stage missing data: see lav_options_browne_two_stage()
  if (mgm_flag) {
    # test = "standard" (eg inherited from a parent sam() call, where the
    # measurement blocks receive the resolved options of the joint model)
    # is treated as the default: the browne test IS the standard test for
    # this estimator
    if ((length(opt$test) == 1L &&
         any(opt$test == c("default", "standard"))) || two_stage) {
      opt$test <- if (two_stage) {
        lav_options_browne_two_stage(opt)
      } else if (isTRUE(opt$.sampling.weights) &&
                 !identical(tolower(opt$estimator.args[["mgm_gamma"]]),
                            "nt")) {
        # sampling weights: the normal-theory version ignores the weights
        "browne.residual.adf"
      } else {
        "browne.residual.nt" # sample-based (also for the baseline)
      }
    } else if (!all(opt$test %in% c(
      "none", "browne.residual.nt", "browne.residual.adf",
      "browne.residual.nt.model", "browne.residual.adf.model"
    ))) {
      lav_msg_warn(gettext(
        "estimator MGM only supports the browne.residual.nt/adf test
         statistics; test is set to \"none\"."))
      opt$test <- "none"
    }
    if (length(opt$test) > 0L && opt$test[1] != "none") {
      opt$standard.test <- opt$test[1]
    }
  } else if (opt$test == "default") {
    opt$test <- "none" # for now
  }
  # options for fabin
  if (lav_options_estimatorgroup(opt$estimator) %in% c("FABIN2", "FABIN3")) {
    if (is.null(opt$estimator.args)) {
      opt$estimator.args <- list(thetapsi_method = "GLS")
    } else {
      if (is.null(opt$estimator.args$thetapsi_method)) {
        opt$estimator.args$thetapsi_method <- "GLS"
      } else {
        opt$estimator.args$thetapsi_method <-
          toupper(opt$estimator.args$thetapsi_method)
        if (opt$estimator.args$thetapsi_method %in% c(
          "ULS",
          "GLS", "WLS", "ULS.ML", "GLS.ML", "WLS.ML"
        )) {
          if (opt$estimator.args$thetapsi_method == "WLS") {
            opt$estimator.args$thetapsi_method <- "GLS"
          }
          if (opt$estimator.args$thetapsi_method == "WLS.ML") {
            opt$estimator.args$thetapsi_method <- "GLS.ML"
          }
        } else {
          lav_msg_stop(gettextf(
            "unknown value for estimator_args$thetapsi_method option: %s.",
            opt$estimator.args$thetapsi_method))
        }
      }
    }
  }
  # options for Bentler
  if (lav_options_estimatorgroup(opt$estimator) == "BENTLER1982") {
    if (is.null(opt$estimator.args)) {
      opt$estimator.args <- list(GLS = FALSE, quadprog = FALSE)
    } else {
      if (is.null(opt$estimator.args$GLS)) {
        opt$estimator.args$GLS <- FALSE
      }
      if (is.null(opt$estimator.args$quadprog)) {
        opt$estimator.args$quadprog <- FALSE
      }
    }
  }
  # options for guttman1952 multiple group method
  if (lav_options_estimatorgroup(opt$estimator) == "MGM") {
    if (is.null(opt$estimator.args)) {
      opt$estimator.args <- list()
    }
    # NOTE: read with [[ ]] -- $ would partially match
    if (is.null(opt$estimator.args[["zero_after_efa"]])) {
      opt$estimator.args$zero_after_efa <- TRUE
    }
    if (is.null(opt$estimator.args[["psi_mapping"]])) {
      opt$estimator.args$psi_mapping <- FALSE
    }
    if (is.null(opt$estimator.args[["quadprog"]])) {
      opt$estimator.args$quadprog <- FALSE
    }
    # data-driven cross-loading detection: when a fixed-to-zero loading is
    # clearly nonzero (per an EPC + z screen on the residuals), free it and
    # refit, so the factor covariances are not biased by the omitted
    # cross-loading. Off by default (it respecifies the user's model).
    # crossload_epc = minimum |EPC| (the freed loading must be this far from
    # zero), crossload_z = minimum |z| (n-aware significance screen),
    # crossload_max = maximum number of cross-loadings to free.
    # (snake_case spellings were mapped to these names by
    # lav_args_canonical() in lavOptions())
    if (is.null(opt$estimator.args[["crossload_detect"]])) {
      opt$estimator.args$crossload_detect <- FALSE
    }
    if (is.null(opt$estimator.args[["crossload_epc"]])) {
      opt$estimator.args$crossload_epc <- 0.10
    }
    if (is.null(opt$estimator.args[["crossload_z"]])) {
      opt$estimator.args$crossload_z <- 3
    }
    if (is.null(opt$estimator.args[["crossload_max"]])) {
      opt$estimator.args$crossload_max <- 5L
    } else {
      opt$estimator.args$crossload_max <-
        as.integer(opt$estimator.args[["crossload_max"]])
    }
    # second stage for the variances/covariances (as in the IV/JS
    # estimators): "none" (classic MGM), or one of "ULS"/"GLS"/"RLS"/"2RLS";
    # the default ("default") becomes "RLS" when the model contains
    # residual covariances (which the classic computation cannot handle),
    # and "none" otherwise
    if (is.null(opt$estimator.args[["mgm_varcov"]])) {
      opt$estimator.args$mgm_varcov <- "default"
    }
    opt$estimator.args$mgm_varcov <-
      toupper(opt$estimator.args[["mgm_varcov"]])
    if (!opt$estimator.args[["mgm_varcov"]] %in%
          c("DEFAULT", "NONE", "ULS", "GLS", "RLS", "2RLS")) {
      lav_msg_stop(gettextf(
        "unknown value for estimator_args$mgm_varcov option: %s.",
        opt$estimator.args[["mgm_varcov"]]))
    }
    # moment covariance (Gamma) flavor for the delta-method standard
    # errors: "nt" (normal-theory, default) or "adf" (distribution-free;
    # equals the infinitesimal-jackknife covariance of the estimator)
    # with sampling weights, "adf" (the weighted version) is the default:
    # the normal-theory version ignores the sampling weights (the standard
    # errors are too small)
    mgm_gamma_user <- !is.null(opt$estimator.args[["mgm_gamma"]])
    if (!mgm_gamma_user) {
      opt$estimator.args$mgm_gamma <-
        if (isTRUE(opt$.sampling.weights) && !two_stage) "adf" else "nt"
    }
    opt$estimator.args$mgm_gamma <-
      tolower(opt$estimator.args[["mgm_gamma"]])
    if (!opt$estimator.args[["mgm_gamma"]] %in% c("nt", "adf")) {
      lav_msg_stop(gettextf(
        "unknown value for estimator_args$mgm_gamma option: %s.",
        opt$estimator.args[["mgm_gamma"]]))
    }
    # se = "robust": the delta-method standard errors with the ADF
    # (distribution-free) moment ACOV -- the infinitesimal-jackknife
    # (sandwich) flavor of this estimator family
    if (opt$se == "robust") {
      if (mgm_gamma_user &&
          opt$estimator.args[["mgm_gamma"]] == "nt") {
        lav_msg_warn(gettext(
          "se = \"robust\" overrides estimator_args$mgm_gamma = \"nt\";
           using the ADF moment covariance."))
      }
      opt$estimator.args$mgm_gamma <- "adf"
    }
    if (isTRUE(opt$.sampling.weights) && !two_stage &&
        opt$estimator.args[["mgm_gamma"]] == "nt") {
      lav_msg_warn(gettext(
        "[MGM] estimator_args$mgm_gamma = \"nt\" in combination with
         sampling weights: the standard errors (and the test statistic)
         ignore the sampling weights."))
    }
    # Jacobian of the estimation map for the delta-method standard
    # errors: "analytic" (default; classic branch, with an automatic
    # numerical fallback for the other branches) or "numeric"
    if (is.null(opt$estimator.args[["mgm_jacobian"]])) {
      opt$estimator.args$mgm_jacobian <- "analytic"
    }
    opt$estimator.args$mgm_jacobian <-
      tolower(opt$estimator.args[["mgm_jacobian"]])
    if (!opt$estimator.args[["mgm_jacobian"]] %in%
          c("analytic", "numeric")) {
      lav_msg_stop(gettextf(
        "unknown value for estimator_args$mgm_jacobian option: %s.",
        opt$estimator.args[["mgm_jacobian"]]))
    }
    # simple (a == b) equality constraints (e.g., group.equal = "loadings")
    # are handled by a pooled solve; represent them compactly
    opt$ceq.simple <- TRUE
  }
  # brute-force override
  opt$optim.method <- "noniter"
  opt$start <- "simple"
  opt
}

lav_options_est_js <- function(opt) {
  # James-Stein (JS) and aggregated James-Stein (JSA)                ####
  # Burghgraeve, De Neve & Rosseel (2021)
  label <- lav_options_estimatorgroup(opt$estimator)

  if (isTRUE(opt$.categorical)) {
    lav_msg_stop(gettextf(
      "estimator %s does not support categorical data (yet).", label))
  }
  if (isTRUE(opt$.multilevel)) {
    lav_msg_stop(gettextf(
      "estimator %s does not support multilevel data (yet).", label))
  }
  if (isTRUE(opt$.sampling.weights)) {
    lav_msg_stop(gettextf(
      "estimator %s does not support sampling weights (yet).", label))
  }

  # the JS estimator.args use snake_case names (dot.case spellings were
  # mapped to them by lav_args_canonical() in lavOptions())

  # brute-force override
  opt$optim.method <- "noniter"
  opt$start <- "simple"
  # the estimator relies on the scaling-indicator convention for the means:
  # E(eta) = E(y_marker), so the marker intercepts are fixed to zero and the
  # latent means are freed
  opt$marker.int.zero <- TRUE
  opt$fixed.x <- FALSE # for now
  opt$loglik <- FALSE

  # ceq.simple lets the equation-by-equation estimator honor simple equality
  # constraints via a pooled (system) solve -- see
  # lav_sem_miiv_pool_directed()
  opt$ceq.simple <- TRUE

  # missing data
  # - two.stage / robust.two.stage: use the (saturated) EM moments for point
  #   estimation, with standard errors based on the two-stage moment
  #   covariance (see lav_sem_js_vcov()); anything else falls back to
  #   listwise deletion
  two_stage <- any(opt$missing == c("two.stage", "robust.two.stage"))
  if (!two_stage) {
    opt$missing <- "listwise" # for now
  }

  # se: delta-method standard errors over the sample moments (the estimator
  # has its own machinery; see lav_sem_js_vcov). The general missing =
  # two.stage handling (in lav_options()) sets se to (robust.)two.stage;
  # reset to "standard" (the JS machinery reads opt$missing to pick the
  # two-stage moment covariance)
  if (any(opt$se == c("default", "two.stage", "robust.two.stage"))) {
    opt$se <- "standard"
  } else if (opt$se == "robust" && two_stage) {
    # under two-stage missing data the moment ACOV is governed by the
    # missing= argument (two.stage vs robust.two.stage), not by the
    # Gamma flavor
    lav_msg_warn(gettext(
      "se = \"robust\" is not available with two-stage missing data;
       use missing = \"robust.two.stage\" for the robust two-stage moment
       covariance. Se is set to \"standard\"."))
    opt$se <- "standard"
  } else if (!opt$se %in% c("none", "standard", "robust", "bootstrap")) {
    lav_msg_warn(gettextf(
      "estimator %s only supports se = \"standard\", \"robust\",
       \"bootstrap\" or \"none\"; se is set to \"standard\".", label))
    opt$se <- "standard"
  }
  # bounds
  if (!is.null(opt$bounds) && opt$bounds == "default" &&
      length(opt$optim.bounds) == 0L) {
    opt$bounds <- "standard"
  }
  # test: only the Browne residual tests are meaningful for this estimator;
  # the default is the normal-theory version (as for the IV estimator).
  # With two-stage missing data: see lav_options_browne_two_stage()
  # test = "standard" (eg inherited from a parent sam() call, where the
  # measurement blocks receive the resolved options of the joint model) is
  # treated as the default: the browne test IS the standard test for this
  # estimator (as for MGM)
  if ((length(opt$test) == 1L &&
       any(opt$test == c("default", "standard"))) || two_stage) {
    opt$test <- if (two_stage) {
      lav_options_browne_two_stage(opt)
    } else {
      "browne.residual.nt" # sample-based (also for the baseline)
    }
  } else if (!all(opt$test %in% c(
    "none", "browne.residual.nt", "browne.residual.adf",
    "browne.residual.nt.model", "browne.residual.adf.model"
  ))) {
    lav_msg_warn(gettextf(
      "estimator %s only supports the browne.residual.nt/adf test
       statistics; test is set to \"none\".", label))
    opt$test <- "none"
  }
  if (length(opt$test) > 0L && opt$test[1] != "none") {
    opt$standard.test <- opt$test[1]
  }

  # estimator options
  # NOTE: read with [[ ]] -- $ would partially match (e.g. ea$js_theta
  # picks up js_theta_bounds when js_theta itself is absent)
  ea <- opt$estimator.args
  if (is.null(ea)) {
    ea <- list()
  }
  if (is.null(ea[["js_small_sample"]])) {
    ea$js_small_sample <- TRUE
  } else if (!is.logical(ea[["js_small_sample"]])) {
    lav_msg_stop(gettext(
      "js_small_sample in estimator_args must be TRUE or FALSE."))
  }
  if (is.null(ea[["js_theta"]])) {
    ea$js_theta <- "spearman"
  } else {
    ea$js_theta <- tolower(ea[["js_theta"]])
    if (!ea[["js_theta"]] %in% c("spearman", "user")) {
      lav_msg_stop(gettextf(
        "js_theta value in estimator_args must be either %s.",
        lav_msg_view(c("spearman", "user"), log_sep = "or")))
    }
  }
  if (ea[["js_theta"]] == "user") {
    values <- ea[["js_theta_values"]]
    if (is.null(values) || !is.numeric(values) || is.null(names(values))) {
      lav_msg_stop(gettext(
        "js_theta = \"user\" requires js_theta_values in estimator_args: a
         named numeric vector with the residual variances of the
         indicators."))
    }
  }
  if (is.null(ea[["js_theta_bounds"]])) {
    ea$js_theta_bounds <- "wide"
  } else {
    ea$js_theta_bounds <- tolower(ea[["js_theta_bounds"]])
    if (!ea[["js_theta_bounds"]] %in% c("wide", "standard", "none")) {
      lav_msg_stop(gettextf(
        "js_theta_bounds value in estimator_args must be either %s.",
        lav_msg_view(c("wide", "standard", "none"), log_sep = "or")))
    }
  }
  if (is.null(ea[["js_lambda_floor"]])) {
    ea$js_lambda_floor <- "se"
  } else if (is.character(ea[["js_lambda_floor"]]) &&
             length(ea[["js_lambda_floor"]]) == 1L) {
    ea$js_lambda_floor <- tolower(ea[["js_lambda_floor"]])
    if (!ea[["js_lambda_floor"]] %in% c("se", "none")) {
      lav_msg_stop(gettextf(
        "js_lambda_floor value in estimator_args must be either %s, or a
         single nonnegative number.",
        lav_msg_view(c("se", "none"), log_sep = "or")))
    }
  } else if (!(is.numeric(ea[["js_lambda_floor"]]) &&
               length(ea[["js_lambda_floor"]]) == 1L &&
               is.finite(ea[["js_lambda_floor"]]) &&
               ea[["js_lambda_floor"]] >= 0)) {
    lav_msg_stop(gettextf(
      "js_lambda_floor value in estimator_args must be either %s, or a
       single nonnegative number.",
      lav_msg_view(c("se", "none"), log_sep = "or")))
  }
  js_gamma_user <- !is.null(ea[["js_gamma"]])
  if (is.null(ea[["js_gamma"]])) {
    ea$js_gamma <- "nt"
  } else {
    ea$js_gamma <- tolower(ea[["js_gamma"]])
    if (!ea[["js_gamma"]] %in% c("nt", "adf")) {
      lav_msg_stop(gettextf(
        "js_gamma value in estimator_args must be either %s.",
        lav_msg_view(c("nt", "adf"), log_sep = "or")))
    }
  }
  # se = "robust": the delta-method standard errors with the ADF
  # (distribution-free) moment ACOV -- the infinitesimal-jackknife
  # (sandwich) flavor of this estimator family
  if (opt$se == "robust") {
    if (js_gamma_user && ea[["js_gamma"]] == "nt") {
      lav_msg_warn(gettext(
        "se = \"robust\" overrides estimator_args$js_gamma = \"nt\";
         using the ADF moment covariance."))
    }
    ea$js_gamma <- "adf"
  }
  if (is.null(ea[["js_vcov_gamma_modelbased"]])) {
    ea$js_vcov_gamma_modelbased <- TRUE
  } else if (!is.logical(ea[["js_vcov_gamma_modelbased"]])) {
    lav_msg_stop(gettext(
      "js_vcov_gamma_modelbased in estimator_args must be TRUE or FALSE."))
  }
  if (is.null(ea[["js_varcov_method"]])) {
    ea$js_varcov_method <- "RLS"
  } else {
    ea$js_varcov_method <- toupper(ea[["js_varcov_method"]])
    if (!ea[["js_varcov_method"]] %in%
          c("ULS", "GLS", "2RLS", "RLS", "NONE")) {
      lav_msg_stop(gettextf(
        "js_varcov_method value in estimator_args must be either %s.",
        lav_msg_view(c("ULS", "GLS", "2RLS", "RLS", "NONE"), log_sep = "or")))
    }
  }
  if (is.null(ea[["js_mean_structure"]])) {
    ea$js_mean_structure <- "wls"
  } else {
    ea$js_mean_structure <- tolower(ea[["js_mean_structure"]])
    if (!ea[["js_mean_structure"]] %in% c("wls", "moments")) {
      lav_msg_stop(gettextf(
        "js_mean_structure value in estimator_args must be either %s.",
        lav_msg_view(c("wls", "moments"), log_sep = "or")))
    }
  }
  if (is.null(ea[["js_jacobian"]])) {
    ea$js_jacobian <- "analytic"
  } else {
    ea$js_jacobian <- tolower(ea[["js_jacobian"]])
    # accept 'numerical' as an alias
    if (ea[["js_jacobian"]] == "numerical") {
      ea$js_jacobian <- "numeric"
    }
    if (!ea[["js_jacobian"]] %in% c("analytic", "numeric")) {
      lav_msg_stop(gettextf(
        "js_jacobian value in estimator_args must be either %s.",
        lav_msg_view(c("analytic", "numeric"), log_sep = "or")))
    }
  }
  opt$estimator.args <- ea

  opt
}

lav_options_est_iv <- function(opt) {
  # (MI)IV-2SLS and friends                                          ####

  # the IV estimator.args use snake_case names (dot.case spellings were
  # mapped to them by lav_args_canonical() in lavOptions())

  # brute-force override
  opt$optim.method <- "noniter"
  opt$marker.int.zero <- TRUE

  # ceq.simple lets the equation-by-equation estimator honor
  # them via a pooled (system) solve -- see lav_sem_miiv_pool_directed()
  opt$ceq.simple <- TRUE

  # missing data
  # - two.stage / robust.two.stage: use the (saturated) EM moments for point
  #   estimation, with standard errors corrected for the EM uncertainty (see
  #   lav_sem_miiv_vcov()); requires the sample-statistics path
  # - anything else falls back to listwise deletion
  two_stage <- any(opt$missing == c("two.stage", "robust.two.stage"))
  if (two_stage && isTRUE(opt$.categorical)) {
    lav_msg_warn(gettext(
      "[IV] two-stage missing-data handling is not available for categorical
       data; using listwise deletion instead."))
    two_stage <- FALSE
  }
  if (!two_stage) {
    opt$missing <- "listwise" # for now
  }

  # se: the general missing = two.stage handling (in lav_options()) sets se to
  # (robust.)two.stage, but the IV estimator uses its own SE machinery and
  # reads opt$missing to pick the two-stage moment covariance; reset to
  # "standard" here
  if (any(opt$se == c("default", "two.stage", "robust.two.stage"))) {
    opt$se <- "standard" # for now
  } else if (opt$se == "robust" && two_stage) {
    # under two-stage missing data the moment ACOV is governed by the
    # missing= argument (two.stage vs robust.two.stage)
    lav_msg_warn(gettext(
      "se = \"robust\" is not available with two-stage missing data;
       use missing = \"robust.two.stage\" for the robust two-stage moment
       covariance. Se is set to \"standard\"."))
    opt$se <- "standard"
  }

  # the covariance matrix of the sample statistics (Gamma) that is used for
  # the standard errors (complete continuous data only; categorical data
  # always use the ADF version, two-stage missing data the two-stage
  # version):
  # - "nt": normal-theory (the default)
  # - "adf": distribution-free; this is the default if sampling weights
  #   are used (the normal-theory version ignores the sampling design:
  #   the standard errors are too small), or if se = "robust"
  iv_gamma <- opt$estimator.args[["iv_gamma"]]
  iv_gamma_user <- !is.null(iv_gamma)
  if (iv_gamma_user) {
    iv_gamma <- tolower(iv_gamma)
    if (length(iv_gamma) != 1L || !iv_gamma %in% c("nt", "adf")) {
      lav_msg_stop(gettextf(
        "iv_gamma value in estimator_args must be either %s.",
        lav_msg_view(c("nt", "adf"), log_sep = "or")))
    }
  } else if (isTRUE(opt$.sampling.weights) || isTRUE(opt$.categorical)) {
    iv_gamma <- "adf"
  } else {
    iv_gamma <- "nt"
  }
  if (opt$se == "robust") {
    if (iv_gamma_user && iv_gamma == "nt") {
      lav_msg_warn(gettext(
        "se = \"robust\" overrides estimator_args$iv_gamma = \"nt\";
         using the ADF moment covariance."))
    }
    iv_gamma <- "adf"
  }
  if (isTRUE(opt$.sampling.weights) && !isTRUE(opt$.categorical) &&
      !two_stage && iv_gamma == "nt") {
    lav_msg_warn(gettext(
      "[IV] estimator_args$iv_gamma = \"nt\" in combination with sampling
       weights: the standard errors (and the test statistic) ignore the
       sampling design."))
  }
  iv_adf <- iv_gamma == "adf" && !isTRUE(opt$.categorical) && !two_stage
  # bounds
  if (!is.null(opt$bounds) && opt$bounds == "default" &&
      length(opt$optim.bounds) == 0L) {
    opt$bounds <- "standard"
  }
  # test (the general two.stage handling forces satorra.bentler; reset to the
  # IV default Browne residual test). With two-stage missing data: see
  # lav_options_browne_two_stage()
  if ((length(opt$test) == 1L && opt$test == "default") || two_stage) {
    if (opt$.categorical) {
      opt$test <- if (two_stage) {
        "browne.residual.adf.model"
      } else {
        "browne.residual.adf" # always sample-based
      }
    } else {
      opt$test <- if (two_stage) {
        lav_options_browne_two_stage(opt)
      } else if (iv_adf) {
        "browne.residual.adf" # ADF Gamma (sampling weights, se = "robust")
      } else {
        "browne.residual.nt" # sample-based (especially for baseline)
      }                       # model-based Sigma is here diagonal!
    }
  }
  opt$standard.test <- opt$test[1]

  # fixed.x
  opt$fixed.x <- FALSE # for now

  # sample.icov not needed
  opt$sample.icov <- FALSE

  # no loglik
  opt$loglik <- FALSE

  # no rescale of vcov
  opt$sample.cov.rescale <- FALSE

  # estimator options
  if (is.null(opt$estimator.args)) {
    # create default list
    opt$estimator.args <- list(iv_method = "2SLS",
                               iv_fuller_c = 1,
                               iv_samplestats = TRUE,
                               iv_varcov_method = "RLS",
                               iv_sargan = TRUE,
                               iv_sargan_adjust = "none",
                               iv_weak = "warn",
                               iv_weak_threshold = 10,
                               iv_vcov_stage1 = "lm.vcov.dfres",
                               iv_vcov_stage2 = "h2",
                               iv_vcov_gamma_modelbased = TRUE,
                               iv_vcov_jack_numerical = FALSE,
                               iv_vcov_jaca_numerical = FALSE,
                               iv_vcov_jacb_numerical = FALSE,
                               iv_mimic_ml = FALSE)
  } else {
    if (is.null(opt$estimator.args$iv_method)) {
      opt$estimator.args$iv_method <- "2SLS"
    } else if (!toupper(opt$estimator.args$iv_method) %in%
               c("2SLS", "LIML", "FULLER")) {
      lav_msg_stop(gettext("iv_method should be 2SLS, LIML or FULLER."))
    } else {
      opt$estimator.args$iv_method <- toupper(opt$estimator.args$iv_method)
    }
    # Fuller (1977) modification constant c: k = lambda - c/(N - nz - 1)
    if (is.null(opt$estimator.args[["iv_fuller_c"]])) {
      opt$estimator.args$iv_fuller_c <- 1
    } else if (!is.numeric(opt$estimator.args[["iv_fuller_c"]]) ||
               length(opt$estimator.args[["iv_fuller_c"]]) != 1L ||
               !is.finite(opt$estimator.args[["iv_fuller_c"]]) ||
               opt$estimator.args[["iv_fuller_c"]] <= 0) {
      lav_msg_stop(gettext(
        "iv_fuller_c should be a single positive number."))
    }
    if (is.null(opt$estimator.args$iv_samplestats)) {
      opt$estimator.args$iv_samplestats <- TRUE
    }
    # [[ ]] exact match: $ would partial-match iv_sargan to iv_sargan_adjust
    if (is.null(opt$estimator.args[["iv_sargan"]])) {
      opt$estimator.args$iv_sargan <- TRUE
    }
    # multiple-comparison adjustment for the per-equation Sargan p-values
    if (is.null(opt$estimator.args[["iv_sargan_adjust"]])) {
      opt$estimator.args$iv_sargan_adjust <- "none"
    } else if (!opt$estimator.args[["iv_sargan_adjust"]] %in%
               stats::p.adjust.methods) {
      lav_msg_stop(gettextf(
        "iv_sargan_adjust should be one of %s.",
        lav_msg_view(stats::p.adjust.methods, log_sep = "or")))
    }
    # NOTE: use [[ ]] (exact match); $ would partial-match iv_weak to
    # iv_weak_threshold
    if (is.null(opt$estimator.args[["iv_weak"]])) {
      opt$estimator.args$iv_weak <- "warn"
    } else if (!tolower(opt$estimator.args[["iv_weak"]]) %in%
               c("warn", "prune", "none")) {
      lav_msg_stop(gettext("iv_weak should be warn, prune, or none."))
    }
    if (is.null(opt$estimator.args[["iv_weak_threshold"]])) {
      opt$estimator.args$iv_weak_threshold <- 10
    } else if (!is.numeric(opt$estimator.args[["iv_weak_threshold"]]) ||
               opt$estimator.args[["iv_weak_threshold"]] < 0) {
      lav_msg_stop(gettext(
        "iv_weak_threshold should be a non-negative number."))
    }
    if (is.null(opt$estimator.args$iv_vcov_stage1)) {
      if (opt$.categorical) {
        opt$estimator.args$iv_vcov_stage1 <- "gamma"
      } else {
        opt$estimator.args$iv_vcov_stage1 <- "lm.vcov.dfres"
      }
      if (tolower(opt$se[1]) == "none") {
        opt$estimator.args$iv_vcov_stage1 <- "none"
      }
    } else if (!tolower(opt$estimator.args$iv_vcov_stage1) %in%
               c("lm.vcov", "lm.vcov.dfres", "gamma", "none")) {
      lav_msg_stop(gettext("iv_vcov_stage1 should be lm.vcov, lm.vcov.dfres,
                            gamma or none."))
    } else if (tolower(opt$estimator.args$iv_vcov_stage1) == "gamma" &&
               !opt$estimator.args$iv_samplestats) {
      lav_msg_stop(gettext("iv_vcov_stage1 cannot be gamma if
                            iv_samplestats is FALSE"))
    }
    if (is.null(opt$estimator.args$iv_vcov_stage2)) {
      if (tolower(opt$se[1]) == "none") {
        opt$estimator.args$iv_vcov_stage2 <- "none"
      } else {
        opt$estimator.args$iv_vcov_stage2 <- "h2"
      }
    } else if (!tolower(opt$estimator.args$iv_vcov_stage2) %in%
               c("h2", "delta", "none")) {
      lav_msg_stop(gettext("iv_vcov_stage2 should be h2, delta, or none."))
    } else if (tolower(opt$estimator.args$iv_vcov_stage2) == "h2" &&
               !opt$estimator.args$iv_samplestats) {
      lav_msg_stop(gettext("iv_vcov_stage2 should be delta (or none) if
                   iv_samplestats = FALSE."))
    }
    if (opt$.categorical) {
      opt$estimator.args$iv_samplestats <- TRUE
      opt$estimator.args$iv_varcov_method = "ULS"
    }
    if (is.null(opt$estimator.args$iv_varcov_method)) {
      opt$estimator.args$iv_varcov_method <- "RLS"
    } else if (!toupper(opt$estimator.args$iv_varcov_method) %in%
               c("ULS", "GLS", "2RLS", "RLS", "NONE")) {
      lav_msg_stop(gettext("iv_varcov_method should be ULS, GLS, 2RLS, RLS
                            or NONE."))
    }
    if (is.null(opt$estimator.args$iv_vcov_gamma_modelbased)) {
      opt$estimator.args$iv_vcov_gamma_modelbased <- TRUE
    }
    if (is.null(opt$estimator.args$iv_mean_structure)) {
      opt$estimator.args$iv_mean_structure <- "wls"
    } else if (!tolower(opt$estimator.args$iv_mean_structure) %in%
               c("moments", "wls")) {
      lav_msg_stop(gettext("iv_mean_structure should be moments or wls."))
    }
    if (is.null(opt$estimator.args$iv_vcov_jack_numerical)) {
      opt$estimator.args$iv_vcov_jack_numerical <- FALSE
    }
    if (is.null(opt$estimator.args$iv_vcov_jaca_numerical)) {
      opt$estimator.args$iv_vcov_jaca_numerical <- FALSE
    }
    if (is.null(opt$estimator.args$iv_vcov_jacb_numerical)) {
      opt$estimator.args$iv_vcov_jacb_numerical <- FALSE
    }
    if (is.null(opt$estimator.args$iv_mimic_ml)) {
      opt$estimator.args$iv_mimic_ml <- FALSE
    } else if (!is.logical(opt$estimator.args$iv_mimic_ml) ||
               length(opt$estimator.args$iv_mimic_ml) != 1L) {
      lav_msg_stop(gettext("iv_mimic_ml should be a single logical (TRUE/FALSE)."))
    }
  }

  # iv_mimic_ml: use the (maximum-likelihood) divisor N everywhere instead of
  # the default unbiased divisors
  if (isTRUE(opt$estimator.args$iv_mimic_ml)) {
    opt$sample.cov.rescale <- TRUE
  }

  # sampling weights: not (yet) supported by the raw-data engine
  if (isTRUE(opt$.sampling.weights) &&
      !isTRUE(opt$estimator.args$iv_samplestats)) {
    lav_msg_stop(gettext(
      "[IV] sampling weights are not supported (yet) in combination with
       iv_samplestats = FALSE."))
  }

  # ADF Gamma (complete continuous data): the standard errors of all the
  # parameters are based on the Jacobian of the estimator over the sample
  # statistics (the per-equation lm.vcov flavours are normal-theory based)
  opt$estimator.args$iv_gamma <- iv_gamma
  if (iv_adf && tolower(opt$se) != "none") {
    if (!isTRUE(opt$estimator.args$iv_samplestats)) {
      lav_msg_stop(gettext(
        "[IV] the ADF moment covariance (iv_gamma = \"adf\", sampling
         weights, or se = \"robust\") requires iv_samplestats = TRUE."))
    }
    if (tolower(opt$estimator.args$iv_vcov_stage1) %in%
          c("lm.vcov", "lm.vcov.dfres")) {
      opt$estimator.args$iv_vcov_stage1 <- "gamma"
    }
  }

  if (two_stage) {
    opt$estimator.args$iv_samplestats <- TRUE
    if (tolower(opt$se) != "none" &&
        tolower(opt$estimator.args$iv_vcov_stage1) %in%
          c("lm.vcov", "lm.vcov.dfres")) {
      opt$estimator.args$iv_vcov_stage1 <- "gamma"
    }
  }

  # override test if iv_varcov_method is "none"
  if (tolower(opt$estimator.args$iv_varcov_method) == "none") {
    opt$test <- "none"
    opt$standard.test <- "none"
  }

  opt
}

# normalize the rbm_method estimator.arg (short forms allowed)
# ("none" is an undocumented value that falls back to plain ML; kept for
#  debugging / parity checks)
lav_options_est_rbm_method <- function(x) {
  if (length(x) == 0L) {
    return("implicit")
  }
  x <- tolower(as.character(x)[1L])
  if (x %in% c("none", "ml", "false")) {
    "none"
  } else if (startsWith(x, "e")) {
    "explicit" # explicit, erbm, e
  } else if (startsWith(x, "i")) {
    "implicit" # implicit, irbm, i
  } else {
    lav_msg_stop(gettextf(
      "estimator_args$rbm_method must be one of %s.",
      lav_msg_view(c("implicit", "explicit"), log_sep = "or")))
  }
}

lav_options_est_rbm <- function(opt) {
  # RBM reduced-bias M-estimation (continuous SEM, for now)  # FIXME
  #
  # penalized-ML point estimation; the discrepancy, implied moments, loglik,
  # test and information matrices are all the ML ones, so we keep the estimator
  # as "ml" internally. The dedicated fit function is triggered in step 11 by
  # the presence of estimator.args$rbm_method (the optimizer itself is nlminb).

  # estimator.args
  if (is.null(opt$estimator.args)) {
    opt$estimator.args <- list(rbm_method = "implicit")
  } else {
    opt$estimator.args$rbm_method <-
      lav_options_est_rbm_method(opt$estimator.args$rbm_method)
  }

  # information: the penalty/bias need the observed information
  opt$information[1] <- "observed"
  if (length(opt$information) > 1L &&
      opt$information[2] == "default") {
    opt$information[2] <- "observed"
  }

  # se: sandwich by default
  if (opt$se == "default") {
    opt$se <- "robust.huber.white"
  } else if (opt$se == "robust") {
    opt$se <- "robust.huber.white"
  }

  # test
  if (opt$test[1] == "default") {
    opt$test <- "standard"
  }

  # missing
  if (opt$missing == "default") {
    opt$missing <- "listwise" # for now
  }

  # the actual optimizer is nlminb (the rbm fit is triggered in step 11 by
  # estimator.args$rbm_method)
  opt$optim.method <- "nlminb"

  # internally, treat as ML for all downstream machinery
  opt$estimator <- "ml"

  opt
}

lav_options_est_none <- function(opt) {
  # NONE                                                           ####
  # se
  if (opt$se == "default") {
    opt$se <- "none"
  }
  # test
  if (opt$test[1] == "default") {
    opt$test <- "none"
  }
  opt
}
