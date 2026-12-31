# lavPredict() contains a collection of `predict' methods
# the unifying theme is that they all rely on the (unknown, to be estimated)
# or (known, apriori specified) values for the latent variables
#
# lv: latent variables (aka `factor scores')
# ov: predict linear part of y_i
#
# - YR 11 June 2013: first version, in order to get factor scores for the
#                    categorical case
# - YR 12 Jan 2014: refactoring + lav_predict_fy (to be used by estimator MML)
#
# - YR 25 Mar 2025: transformed factor scores (correlation-preserving)

# overload standard R function `predict'
setMethod(
  "predict", "lavaan",
  function(object, newdata = NULL, ...) {
    dotdotdot <- list(...)
    if (length(dotdotdot) > 0L) {
      for (j in seq_along(dotdotdot)) {
        lav_msg_warn(gettextf(
          "Unknown argument %s for %s", sQuote(names(dotdotdot)[j]),
          sQuote("predict"))
        )
      }
    }
    lavPredict(
      object = object, newdata = newdata, type = "lv", method = "EBM",
      fsm = FALSE, rel = FALSE, optim_method = "bfgs"
    )
  }
)

# efaList version
lav_efalist_predict <- function(object, ...) {
  # kill object$loadings if present
  object[["loadings"]] <- NULL

  if (length(object) == 1L) {
    # unlist
    object <- object[[1]]
  } else {
    # use the 'last' one per default
    object <- object[[length(object)]]
  }

  predict(object, ...)
}

# public function
lavPredict <- function(object, newdata = NULL, # keep order of predict(), 0.6-7 # nolint
                       type = "lv", method = "EBM", transform = FALSE,
                       se = "none", acov = "none", label = TRUE, fsm = FALSE,
                       mdist = FALSE, rel = FALSE,
                       append_data = FALSE, assemble = FALSE, # or TRUE?
                       level = 1L, optim_method = "bfgs", eta = NULL,
                       parallel = c("auto", "no", "multicore", "snow"),
                       ncpus = NULL, cl = NULL,
                       drop_list_single_group = TRUE,
                       mdist_draws = 2000L,
                       eap_args = list(),
                       local_independence = FALSE,
                      ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)

  parallel <- match.arg(parallel)

  # catch efaList objects (before the object checks below, which need a
  # single lavaan object)
  if (inherits(object, "efaList")) {
    # kill object$loadings if present
    object[["loadings"]] <- NULL
    if (length(object) == 1L) {
      # unlist
      object <- object[[1]]
    } else {
      # use the 'last' one per default
      object <- object[[length(object)]]
    }
  }

  stopifnot(inherits(object, "lavaan"))

  # check object
  object <- lav_object_check_version(object)
  lav_object_casewise_check(object, gettext("lavPredict()"), rv_too = FALSE)
  lavmodel <- object@Model
  lavdata <- object@Data
  lavsamplestats <- object@SampleStats
  lavh1 <- object@h1
  lavimplied <- object@implied
  lavpartable <- object@ParTable

  # random slopes? use the dedicated empirical Bayes route:
  # - level = 2: posterior means of the between latent variables
  #   (including the random slopes); se = "standard" gives the
  #   posterior standard deviations
  # - level = 1: within factor scores, conditional on the posterior
  #   means of the cluster-level random effects (exact posterior means)
  if (lav_model_rs_flag(lavmodel)) {
    if (!lav_keyword_canonical(type) %in%
        c("latent", "lv", "factor", "factor.score", "factorscore")) {
      lav_msg_stop(gettext(
        "for models with random slopes, only type = \"lv\" is
         supported (for now)."))
    }
    if (!tolower(method) %in% c("ebm", "regression")) {
      lav_msg_stop(gettext(
        "for models with random slopes, only method = \"EBM\" is
         supported (the posterior means)."))
    }
    if (!is.null(newdata)) {
      lav_msg_stop(gettext(
        "newdata is not supported (yet) for models with random
         slopes."))
    }
    if (fsm || mdist || rel || transform || append_data) {
      lav_msg_stop(gettext(
        "the fsm/mdist/rel/transform/append_data options are not
         supported (yet) for models with random slopes."))
    }
    # acov implies se (as elsewhere); the full posterior covariance matrix
    # of the between-level scores is not returned (only the posterior
    # standard deviations)
    acov_flag <- !is.null(acov) && acov != "none"
    se_flag <- (!is.null(se) && se != "none") || acov_flag
    if (acov_flag) {
      lav_msg_warn(gettext(
        "the full sampling covariance matrix (acov) of the factor scores
         is not available (yet) for models with random slopes; only the
         standard errors (se) are returned."))
    }
    if (se_flag && level == 1L) {
      lav_msg_stop(gettext(
        "standard errors for the level-1 factor scores are not
         available (yet) for models with random slopes."))
    }
    eb <- lav_mvn_cl_rs_eb(
      lavmodel = lavmodel, lavdata = lavdata,
      lavcache = object@Cache, se = se_flag
    )
    if (level == 2L) {
      out1 <- eb$l2
      se1 <- eb$se2
    } else {
      out1 <- eb$l1
      se1 <- NULL
    }
    if (!label) {
      colnames(out1) <- NULL
    }
    class(out1) <- c("lavaan.matrix", "matrix")
    if (!drop_list_single_group) {
      out1 <- list(out1)
      if (!is.null(se1)) {
        se1 <- list(se1)
      }
    }
    if (se_flag) {
      attr(out1, "se") <- se1
    }
    return(out1)
  }

  # warn if the model does not contain any 'regular' latent variables
  if (length(lav_object_vnames(lavpartable, "lv.regular")) == 0L) {
    lav_msg_warn(gettextf("fitted model does not contain regular
    (i.e., measured) latent variables; the matrix of factor scores may
    contain no columns"))
  }

  res <- lav_predict_internal(
    lavmodel = lavmodel, lavdata = lavdata,
    lavsamplestats = lavsamplestats, lavimplied = lavimplied, lavh1 = lavh1,
    lavpartable = lavpartable, newdata = newdata, type = type, method = method,
    transform = transform, se = se, acov = acov, label = label,
    fsm = fsm, rel = rel,
    mdist = mdist, append_data = append_data, assemble = assemble,
    level = level, optim_method = optim_method, eta = eta,
    parallel = parallel, ncpus = ncpus, cl = cl,
    drop_list_single_group = drop_list_single_group,
    mdist_draws = mdist_draws,
    eap_args = eap_args,
    local_independence = isTRUE(local_independence)
  )

  res
}

# internal version, to be used if lavobject does not exist yet
lav_predict_internal <- function(lavmodel = NULL,
                               lavdata = NULL,
                               lavsamplestats = NULL,
                               lavh1 = NULL,
                               lavimplied = NULL,
                               lavpartable = NULL,
                               # standard options
                               newdata = NULL, # keep order of predict(), 0.6-7
                               type = "lv", method = "EBM", transform = FALSE,
                               se = "none", acov = "none", label = TRUE,
                               fsm = FALSE, rel = FALSE,
                               mdist = FALSE,
                               append_data = FALSE, assemble = FALSE, # or TRUE?
                               level = 1L, optim_method = "bfgs", eta = NULL,
                               parallel = "no", ncpus = NULL, cl = NULL,
                               drop_list_single_group = TRUE,
                               mdist_draws = 2000L,
                               eap_args = list(),
                               local_independence = FALSE) {
  # Delta-augmented ML correlation mode: absorb the free ~*~ scales
  # into the measurement part (LAMBDA/THETA/NU), so that the whole
  # prediction machinery operates on raw-metric model matrices that
  # match the raw-metric data and implied moments (idempotent no-op
  # otherwise)
  lavmodel <- lav_model_delta_absorb(lavmodel)

  # type (case-insensitive; dots and underscores are interchangeable)
  type <- lav_keyword_canonical(type)
  lavpta <- lav_pt_attributes(lavpartable)
  if (type %in% c("latent", "lv", "factor", "factor.score", "factorscore")) {
    type <- "lv"
  } else if (type %in% c("ov", "yhat")) {
    type <- "yhat"
  } else if (type %in% c("residuals", "resid", "error")) {
    type <- "resid"
  }

  # if resid, not for categorical, unless mdist = TRUE: in that case the
  # expected residuals of the latent responses are computed by Monte Carlo
  # integration (Mansolf & Reise, 2017; see lav_predict_mdist_cat)
  if (type == "resid" && lavmodel@categorical && !mdist) {
    lav_msg_stop(gettext(
      "casewise residuals not available if data is categorical
      (unless mdist = TRUE)"))
  }

  # append_data? check level
  if (append_data && level > 1L) {
    lav_msg_warn(gettext("append_data not available if level > 1L"))
    append_data <- FALSE
  }

  # mdist? -> fsm = TRUE (continuous data only; for categorical data the
  # distances are computed by Monte Carlo integration, and no factor score
  # matrix is involved)
  mdist_cat_flag <- mdist && lavmodel@categorical
  if (mdist && !mdist_cat_flag) {
    fsm <- TRUE
  }

  # se?
  if (acov != "none") {
    se <- acov # acov implies se
  }
  if (se != "none") {
    if (is.logical(se) && se) {
      se <- "standard"
      if (acov != "none") {
        acov <- se # reverse-imply upstream
      }
    }
    if (type != "lv") {
      lav_msg_stop(gettext("standard errors only available if type = \"lv\""))
    }
    # NOTE: for transformed (correlation-preserving) factor scores, the
    # standard errors are those of the transformed scores; see
    # compute_fscov() in lav_predict_eta_normal() (continuous data) and the
    # delta-method expression in lav_predict_eta_ebm_ml() (categorical data)
    # NOTE: for categorical data, the standard errors are computed in
    # lav_predict_eta_ebm_ml() from the curvature of the (EBM/ML) objective at
    # the optimum, and so differ from one response pattern to the next.
    # if(lavdata@missing %in% c("ml", "ml.x")) {
    #    se <- acov <- "none"
    #    warning("lavaan WARNING: standard errors not
    #                 available (yet) for missing data + fiml")
    # }
  }

  # need full data set supplied
  if (is.null(newdata)) {
    # use internal copy:
    if (lavdata@data.type != "full") {
      lav_msg_stop(gettext(
        "sample statistics were used for fitting and newdata is empty"))
    } else if (is.null(lavdata@X[[1]])) {
      lav_msg_stop(gettext("no local copy of data; FIXME!"))
    } else {
      data_obs <- lavdata@X
      ov_names <- lavdata@ov.names
    }
    exo <- lavdata@eXo
  } else {
    ov <- lavdata@ov
    # for multilevel models, the cluster variable must be present in
    # newdata, so that a fresh cluster structure (Lp) can be built
    if (lavdata@nlevels > 1L &&
        !all(lavdata@cluster %in% names(newdata))) {
      lav_msg_stop(gettextf(
        "newdata does not contain the cluster variable(s): %s",
        lav_msg_view(lavdata@cluster, "none")))
    }
    # ordered variables: use the categories of the original data (and
    # not the categories that are present in newdata) (issue #665)
    newdata <- lav_predict_recode_ordered(newdata = newdata, ov = ov)
    new_data <- lav_lavdata(
      data = newdata,
      group = lavdata@group,
      cluster = lavdata@cluster,
      ov_names = lavdata@ov.names,
      ov_names_x = lavdata@ov.names.x,
      ov_names_l = lavdata@ov.names.l,
      ordered = ov$name[ov$type == "ordered"],
      lavoptions = list(
        std.ov = lavdata@std.ov,
        group.label = lavdata@group.label,
        level.label = lavdata@level.label,
        missing = lavdata@missing,
        allow.empty.cell = TRUE
      ), # was FALSE before?
      allow_single_case = TRUE
    )
    # if ordered, check if number of levels is still the same (new in 0.6-7)
    if (lavmodel@categorical) {
      orig_ordered_idx <- which(lavdata@ov$type == "ordered")
      orig_ordered_lev <- lavdata@ov$nlev[orig_ordered_idx]
      match_new_idx <- match(
        lavdata@ov$name[orig_ordered_idx],
        new_data@ov$name
      )
      new_ordered_lev <- new_data@ov$nlev[match_new_idx]
      if (any(orig_ordered_lev - new_ordered_lev != 0)) {
        lav_msg_stop(
          gettext("mismatch number of categories for some ordered variables
                  in newdata compared to original data.")
        )
      }
    }
    data_obs <- new_data@X
    exo <- new_data@eXo
    ov_names <- new_data@ov.names

    # for multilevel models, replace lavdata by the freshly-built
    # newdata object: the downstream code needs the newdata cluster
    # structure (Lp), missing patterns (Mp) and dimensions (new in
    # 0.7-1); lavsamplestats is kept as-is (only used for the
    # model-implied quantities)
    if (lavdata@nlevels > 1L) {
      lavdata <- new_data
    }
  }

  # user-specified values for the latent variables: convert a matrix or a
  # vector to a list (one matrix per group); if newdata is given, the rows
  # of the matrix correspond to the (used) rows of newdata, and not to the
  # rows of the original data (issue #667)
  if (!is.null(eta) && type != "lv") {
    if (is.null(newdata)) {
      eta_case_idx <- lavdata@case.idx
    } else {
      eta_case_idx <- new_data@case.idx
    }
    eta <- lav_predict_eta_user(eta = eta, case_idx = eta_case_idx)
  }

  # categorical data + mdist: expected (squared) M-distances of the latent
  # responses, via Monte Carlo integration (Mansolf & Reise, 2017)
  if (mdist_cat_flag) {
    if (!type %in% c("lv", "resid", "yhat")) {
      lav_msg_stop(gettext(
        "mdist is only available if type is one of: lv resid yhat"))
    }
    if (level > 1L) {
      lav_msg_stop(gettext(
        "mdist with categorical data is not available if level > 1L"))
    }
    mdist_cat <- lav_predict_mdist_cat(
      lavmodel = lavmodel, lavdata = lavdata, lavimplied = lavimplied,
      data_obs = data_obs, exo = exo,
      type = type, method = method, ndraws = mdist_draws
    )
    # (squared metric, as in the continuous case)
    mdist_1 <- lapply(mdist_cat, "[[", "d2")
  }

  # two-level + categorical: not available
  if (lavmodel@categorical && lavdata@nlevels > 1L) {
    lav_msg_stop(gettext("lavPredict() is not available (yet) for two-level
      models with categorical data."))
  }

  # two-level + conditional.x: only the factor scores and the (within-level)
  # predicted values and residuals are available
  if (lavmodel@conditional.x && lavdata@nlevels > 1L) {
    if (type == "fy") {
      lav_msg_stop(gettextf(
        "type = %s is not available (yet) for two-level models if
         conditional.x = TRUE.", dQuote(type, q = FALSE)))
    }
    if (mdist) {
      lav_msg_stop(gettext(
        "mdist is not available (yet) for two-level models if
         conditional.x = TRUE."))
    }
  }

  if (type == "lv") {
    if (!is.null(eta)) {
      lav_msg_warn(gettext("lvs will be predicted here;
                           supplying eta= has no effect"))
    }

    # post fit check (lv pd?)
    # ok <- lav_object_post_check(object)
    # if(!ok) {
    #    stop("lavaan ERROR: lavInspect(,\"post.check\") is not TRUE;
    #       factor scores can not be computed. See the WARNING message.")
    # }

    out <- lav_predict_eta(
      lavobject = NULL, lavmodel = lavmodel,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied, lavpta = lavpta,
      se = se, acov = acov, level = level,
      data_obs = data_obs, exo = exo, method = method,
      fsm = fsm, rel = rel, transform = transform, optim_method = optim_method,
      parallel = parallel, ncpus = ncpus, cl = cl,
      local_independence = local_independence,
      eap_args = eap_args
    )

    # extract fsm here
    if (fsm) {
      fsm_1 <- attr(out, "fsm")
    }

  # extract rel here
  if (rel) {
    rel_1 <- attr(out, "rel")
  }

    # extract se here
    if (se != "none") {
      se_1 <- attr(out, "se")
      if (acov != "none") {
        acov_1 <- attr(out, "acov")
      }
    }

    # remove dummy lv? (removes attr!)
    out <- lapply(seq_len(lavdata@ngroups), function(g) {
      # determine block
      b <- lav_predict_block_idx(lavdata, g, level)
      lv_idx <- c(
        lavmodel@ov.y.dummy.lv.idx[[b]],
        lavmodel@ov.x.dummy.lv.idx[[b]]
      )
      ret <- out[[g]]
      if (length(lv_idx) > 0L) {
        ret <- out[[g]][, -lv_idx, drop = FALSE]
      }
      ret
    })

    # we need to remove the dummy's before we transform
    # (update 0.6-20: no longer needed... as transform happens internally)
    if (fsm) {
      fsm_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
        # determine block
        b <- lav_predict_block_idx(lavdata, g, level)
        lv_idx <- c(
          lavmodel@ov.y.dummy.lv.idx[[b]],
          lavmodel@ov.x.dummy.lv.idx[[b]]
        )
        # ov.idx <- lavmodel@ov.x.dummy.ov.idx[[b]]
        # or should we use pta$vidx$ov.ind?
        ov_ind <- lavpta$vidx$ov.ind[[b]]
        ret <- fsm_1[[g]]
        if (length(lv_idx) > 0L) {
          if (is.matrix(fsm_1[[g]])) {
            ret <- fsm_1[[g]][-lv_idx, ov_ind, drop = FALSE]
          } else if (is.list(fsm_1[[g]])) {
            fsm_1[[g]] <- lapply(fsm_1[[g]], function(x) {
              ret <- x[-lv_idx, ov_ind, drop = FALSE]
              ret
            })
          }
        }
        ret
      })
    }

#   # new in 0.6-16
#   # we assume the dummy lv's have already been removed
#     if (transform) {
#       # VETA <- lav_model_veta(lavmodel = lavmodel, remove.dummy.lv = TRUE)
#       EETA <- lav_model_eeta(
#         lavmodel = lavmodel,
#         lavsamplestats = lavsamplestats, remove.dummy.lv = TRUE
#       )
#       # compute transformation matrix
#       if (tolower(method) %in% c("ebm", "regression")) {
#         tmat <- lav_predict_tmat_green(lavmodel = lavmodel,
#                                        lavimplied = lavimplied)
#       } else {
#         tmat <- lav_predict_tmat_det(lavmodel = lavmodel,
#                                      lavimplied = lavimplied)
#       }
#
#       # update fsm_1
#       if (fsm) {
#         fsm_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
#           # determine block
#           if (lavdata@nlevels == 1L) {
#             b <- g
#           } else {
#             b <- (g - 1) * lavdata@nlevels + level
#           }
#           ret <- tmat[[b]] %*% fsm_1[[g]]
#           ret
#         })
#       }
#
#       out <- lapply(seq_len(lavdata@ngroups), function(g) {
#         # determine block
#         if (lavdata@nlevels == 1L) {
#           b <- g
#         } else {
#           b <- (g - 1) * lavdata@nlevels + level
#         }
#
#         FS.centered <- scale(out[[g]], center = TRUE, scale = FALSE)
#         #FS.cov <- crossprod(FS.centered) / nrow(FS.centered)
#         #FS.cov.inv <- try(solve(FS.cov), silent = TRUE)
#         #if (inherits(FS.cov.inv, "try-error")) {
#         #  lav_msg_warn(
#         #    gettext("could not invert (co)variance matrix of factor scores;
#         #            returning original factor scores."))
#         #  return(out[[g]])
#         #}
#         #fs.inv.sqrt <- lav_mat_sym_sqrt(FS.cov.inv)
#         #veta.sqrt <- lav_mat_sym_sqrt(VETA[[g]])
#         #tmp <- FS.centered %*% fs.inv.sqrt %*% veta.sqrt
#         tmp <- FS.centered %*% t(tmat[[b]])
#         ret <- t(t(tmp) + drop(EETA[[g]]))
#
#         ret
#       })
#     }

    # new in 0.6-17
    if (mdist && !mdist_cat_flag && lavdata@nlevels > 1L) {
      mdist_1 <- lav_predict_mdist_2l(
        lavmodel = lavmodel, lavdata = lavdata,
        lavsamplestats = lavsamplestats, lavimplied = lavimplied,
        lavpta = lavpta, data_obs = data_obs, type = type, method = method,
        transform = transform, level = level
      )
    } else if (mdist && !mdist_cat_flag) {
      mdist_1 <- lav_predict_mdist_1l(
        lavmodel = lavmodel, lavdata = lavdata,
        lavsamplestats = lavsamplestats, lavimplied = lavimplied,
        lavpta = lavpta, data_obs = data_obs, exo = exo, type = type,
        method = method, transform = transform
      )
    }

    # append original/new data? (also remove attr)
    if (append_data && level == 1L) {
      out <- lapply(seq_len(lavdata@ngroups), function(g) {
        ret <- cbind(out[[g]], data_obs[[g]])
        ret
      })
    }

    if (se != "none") {
      se_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
        # determine block
        b <- lav_predict_block_idx(lavdata, g, level)
        lv_idx <- c(
          lavmodel@ov.y.dummy.lv.idx[[b]],
          lavmodel@ov.x.dummy.lv.idx[[b]]
        )
        ret <- se_1[[g]]
        if (length(lv_idx) > 0L) {
          ret <- se_1[[g]][, -lv_idx, drop = FALSE]
        }
        ret
      })
      if (acov != "none") {
        acov_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
          # determine block
          b <- lav_predict_block_idx(lavdata, g, level)
          lv_idx <- c(
            lavmodel@ov.y.dummy.lv.idx[[b]],
            lavmodel@ov.x.dummy.lv.idx[[b]]
          )
          ret <- acov_1[[g]]
          if (length(lv_idx) > 0L) {
            if (is.matrix(acov_1[[g]])) {
              ret <- acov_1[[g]][-lv_idx, -lv_idx, drop = FALSE]
            } else if (is.list(acov_1[[g]])) {
              ret <- lapply(acov_1[[g]], function(x) {
                ret <- x[-lv_idx, -lv_idx, drop = FALSE]
                ret
              })
            }
          }
          ret
        })
      } # acov
    } # se

    # label?
    if (label) {
      for (g in seq_len(lavdata@ngroups)) {
        gg <- lav_predict_block_idx(lavdata, g, level)

        if (append_data) {
          ov_names_g <- ov_names[[g]]
          if (lavmodel@conditional.x && lavdata@nlevels > 1L) {
            # the data matrix also contains the covariates
            ov_names_g <- unique(c(ov_names_g, lavdata@ov.names.x[[g]]))
          }
          colnames(out[[g]]) <- c(
            lavpta$vnames$lv[[gg]],
            ov_names_g
          ) # !not gg
        } else {
          colnames(out[[g]]) <- lavpta$vnames$lv[[gg]]
        }

        if (fsm) {
          # column names = manifest indicators. For models with composites the
          # factor-score matrix also has columns for the composite indicators,
          # so use the full set of observed indicators (ov = ov.ind + ov.cind)
          # rather than ov.ind alone.
          fsm_ov <- if (lavmodel@composites) {
            lavpta$vnames$ov[[gg]]
          } else {
            lavpta$vnames$ov.ind[[gg]]
          }
          if (is.null(fsm_1[[g]])) {
            # skip
          } else if (is.matrix(fsm_1[[g]])) {
            if (ncol(fsm_1[[g]]) == length(fsm_ov)) {
              dimnames(fsm_1[[g]]) <- list(lavpta$vnames$lv[[gg]], fsm_ov)
            }
          } else if (is.list(fsm_1[[g]])) {
            fsm_1[[g]] <- lapply(fsm_1[[g]], function(x) {
              if (ncol(x) == length(fsm_ov)) {
                dimnames(x) <- list(lavpta$vnames$lv[[gg]], fsm_ov)
              }
              x
            })
          }
        }

        if (se != "none") {
          if (!is.null(se_1[[g]])) {
            colnames(se_1[[g]]) <- lavpta$vnames$lv[[gg]]
          }
        }

        if (rel) {
          if (!is.null(rel_1[[g]])) {
            names(rel_1[[g]]) <- lavpta$vnames$lv[[gg]]
          }
        }

        if (acov != "none") {
          if (is.null(acov_1[[g]])) {
            # skip
          } else if (is.matrix(acov_1[[g]])) {
            dimnames(acov_1[[g]]) <- list(
              lavpta$vnames$lv[[gg]],
              lavpta$vnames$lv[[gg]]
            )
          } else if (is.list(acov_1[[g]])) {
            acov_1[[g]] <- lapply(acov_1[[g]], function(x) {
              dimnames(x) <- list(
                lavpta$vnames$lv[[gg]],
                lavpta$vnames$lv[[gg]]
              )
              x
            })
          }
        }
      } # g

      # group.labels
      if (lavdata@ngroups > 1L) {
        names(out) <- lavdata@group.label
        if (se != "none") {
          names(se_1) <- lavdata@group.label
        }
        if (acov != "none") {
          names(acov_1) <- lavdata@group.label
        }
      }
    } # label

    # yhat: estimated value for the observed indicators, given (estimated)
    # factor scores
    # resid: y - yhat
  } else if (type %in% c("yhat", "resid")) {
    resid_flag <- type == "resid"
    if (resid_flag && mdist_cat_flag) {
      # categorical data: the expected casewise residuals of the latent
      # responses (a by-product of the Monte Carlo integration)
      out <- lapply(mdist_cat, "[[", "resid")
    } else {
      out <- lav_predict_yhat(
        lavobject = NULL, lavmodel = lavmodel,
        lavdata = lavdata, lavsamplestats = lavsamplestats,
        lavimplied = lavimplied,
        data_obs = data_obs, exo = exo,
        eta = eta, method = method, optim_method = optim_method,
        fsm = fsm,
        resid_flag = resid_flag,
        local_independence = local_independence
      )
      if (fsm) {
        fsm_1 <- attr(out, "fsm")
      }
    }

    # label?
    if (label) {
      for (g in seq_len(lavdata@ngroups)) {
        colnames(out[[g]]) <- lav_predict_yhat_names(
          lavdata = lavdata, lavpta = lavpta, g = g, nvar = ncol(out[[g]])
        )
      }
    }

    # mdist
    if (mdist && !mdist_cat_flag && !is.null(eta)) {
      lav_msg_stop(gettext("mdist is not available if eta is provided."))
    }
    if (mdist && !mdist_cat_flag && lavdata@nlevels > 1L) {
      # type = "yhat"/"resid": always the within level
      mdist_1 <- lav_predict_mdist_2l(
        lavmodel = lavmodel, lavdata = lavdata,
        lavsamplestats = lavsamplestats, lavimplied = lavimplied,
        lavpta = lavpta, data_obs = data_obs, type = type, method = method,
        level = 1L
      )
    } else if (mdist && !mdist_cat_flag) {
      mdist_1 <- lav_predict_mdist_1l(
        lavmodel = lavmodel, lavdata = lavdata,
        lavsamplestats = lavsamplestats, lavimplied = lavimplied,
        lavpta = lavpta, data_obs = data_obs, exo = exo, type = type,
        method = method
      )
    }

    # density for each observed item, given (estimated) factor scores
  } else if (type == "fy") {
    out <- lav_predict_fy(
      lavobject = NULL, lavmodel = lavmodel,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied,
      data_obs = data_obs, exo = exo,
      eta = eta, method = method, optim_method = optim_method,
      local_independence = local_independence
    )

    # label?
    if (label) {
      for (g in seq_len(lavdata@ngroups)) {
        if (ncol(out[[g]]) == length(lavpta$vnames$ov[[g]])) {
          colnames(out[[g]]) <- lavpta$vnames$ov[[g]]
        } else {
          # conditional.x: the columns only cover the non-exogenous ov's
          colnames(out[[g]]) <- lavpta$vnames$ov.nox[[g]]
        }
      }
    }
  } else {
    lav_msg_stop(gettext("type must be one of: lv yhat fy"))
  }

  # lavaan.matrix
  out <- lapply(out, "class<-", c("lavaan.matrix", "matrix"))

  if (lavdata@ngroups == 1L && drop_list_single_group) {
    res <- out[[1L]]
  } else {
    res <- out
  }

  # assemble multiple groups into a single data.frame? (new in 0.6-4)
  if (lavdata@ngroups > 1L && assemble) {
    if (!is.null(newdata)) {
      lavdata <- new_data
    }
    data_1 <- matrix(as.numeric(NA),
      nrow = sum(unlist(lavdata@norig)),
      ncol = ncol(out[[1L]])
    ) # assume == per g
    colnames(data_1) <- colnames(out[[1L]])
    for (g in seq_len(lavdata@ngroups)) {
      data_1[lavdata@case.idx[[g]], ] <- out[[g]]
    }
    data_1 <- as.data.frame(data_1, stringsAsFactors = FALSE)

    if (!is.null(newdata)) {
      data_1[, lavdata@group] <- newdata[, lavdata@group]
    } else {
      # add group
      data_1[, lavdata@group] <- rep(as.character(NA), nrow(data_1))
      if (lavdata@missing == "listwise") {
        # we will lose the group label of omitted variables!
        data_1[unlist(lavdata@case.idx), lavdata@group] <-
          rep(lavdata@group.label, unlist(lavdata@nobs))
      } else {
        data_1[unlist(lavdata@case.idx), lavdata@group] <-
          rep(lavdata@group.label, unlist(lavdata@norig))
      }
    }

    res <- data_1
  }

  if (fsm && type == "lv") {
    attr(res, "fsm") <- fsm_1
  }

  if (rel && type == "lv") {
    attr(res, "rel") <- rel_1
  }

  if (mdist) {
    attr(res, "mdist") <- mdist_1
  }

  if (se != "none") {
    attr(res, "se") <- se_1
    # return full sampling covariance matrix?
    if (acov == "standard") {
      attr(res, "acov") <- acov_1
    }
  }

  res
}

# map a group index 'g' (and a level) to the corresponding block index 'b'
# in the per-block model matrices (GLIST, veta, eeta, ...). For single-level
# models the block is just the group; for multilevel models the blocks are
# interleaved per group as (g - 1) * nlevels + level.
lav_predict_block_idx <- function(lavdata, g, level = 1L) {
  if (lavdata@nlevels == 1L) {
    g
  } else {
    (g - 1L) * lavdata@nlevels + level
  }
}

# internal function
lav_predict_eta <- function(lavobject = NULL, # for convenience
                            # sub objects
                            lavmodel = NULL, lavdata = NULL,
                            lavsamplestats = NULL,
                            lavimplied = NULL, lavpta = NULL,
                            # new data
                            data_obs = NULL, exo = NULL,
                            # options
                            method = "EBM",
                            fsm = FALSE,
              rel = FALSE,
                            transform = FALSE,
                            se = "none", acov = "none",
                            level = 1L,
                            optim_method = "bfgs",
                            parallel = "no", ncpus = NULL, cl = NULL,
                            local_independence = FALSE,
                            eap_args = list()) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavdata <- lavobject@Data
  } else {
    stopifnot(!is.null(lavdata))
  }

  # method
  method <- lav_keyword_canonical(method)

  # alias
  if (method == "regression") {
    method <- "ebm"
  } else if (method == "bartlett" || method == "bartlet") {
    method <- "ml"
  }
  # EAP (posterior means): with continuous indicators the posterior is
  # normal, so its mean is the mode -- the regression scores
  if (method == "eap" && all(lavdata@ov$type == "numeric")) {
    method <- "ebm"
  }

  # at this point, method is "ebm" (= regression/EB), "ml" (= Bartlett) or
  # "eap" (categorical only)
  if (!method %in% c("ebm", "ml", "eap")) {
    lav_msg_stop(gettextf("unknown method: %s.", method))
  }

  if (all(lavdata@ov$type == "numeric")) {
    # normal case: closed-form regression (EBM) or Bartlett (ML) scores
    out <- lav_predict_eta_normal(
      lavobject = lavobject,
      lavmodel = lavmodel, lavdata = lavdata,
      lavimplied = lavimplied, lavpta = lavpta, se = se, acov = acov,
      level = level, lavsamplestats = lavsamplestats,
      data_obs = data_obs, exo = exo, fsm = fsm, rel = rel,
      transform = transform, method = method
    )
  } else {
    # non-normal case: numerical optimisation of the latent scores
    out <- lav_predict_eta_ebm_ml(
      lavobject = lavobject,
      lavmodel = lavmodel, lavdata = lavdata,
      lavsamplestats = lavsamplestats, se = se, acov = acov,
      level = level, data_obs = data_obs, exo = exo,
      ml = (method == "ml"), eap = (method == "eap"),
      eap_args = eap_args, transform = transform,
      optim_method = optim_method,
      parallel = parallel, ncpus = ncpus, cl = cl,
      local_independence = local_independence
    )
  }

  out
}


# the factor loadings (per block) used to compute factor scores, including
# the columns of the dummy lv's; the rows of the endogenous observed
# variables (the ov.y dummies) depend on their role:
# - a pure outcome (not a predictor of any other variable, and no residual
#   covariance with a latent variable or with a predictor) is treated as an
#   additional indicator: its row contains its regression coefficients, and
#   the column of its dummy lv is empty
# - in all other cases (e.g., the mediator w in 'f ~ w; w ~ x'), the
#   variable keeps the unit loading on its own dummy lv, so that
#   LAMBDA %*% V(ETA) is the covariance matrix of the observed and the latent
#   variables
lav_predict_lambda <- function(lavmodel = NULL) {
  mm_lambda <- lav_model_lambda(
    lavmodel = lavmodel, remove_dummy_lv = FALSE,
    handle_dummy_lv = FALSE, use_wmat = TRUE
  )
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)

  for (b in seq_along(mm_lambda)) {
    mlist <- lavmodel@GLIST[mm_idx[[b]]]
    lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
    ov_idx <- lavmodel@ov.y.dummy.ov.idx[[b]]
    if (length(lv_idx) == 0L || is.null(mlist$beta)) next

    outcome <- lav_predict_pure_outcome(mlist = mlist, lv_idx = lv_idx)
    mm_lambda[[b]][ov_idx[outcome], ] <- mlist$beta[lv_idx[outcome], ]
  }

  mm_lambda
}

# which of the endogenous observed variables (lv_idx: their dummy lv's) are
# pure outcomes? (see lav_predict_lambda())
lav_predict_pure_outcome <- function(mlist = NULL, lv_idx = integer(0L)) {
  outcome <- rep(TRUE, length(lv_idx))
  if (!is.null(mlist$beta)) {
    outcome <- unname(
      colSums(abs(mlist$beta[, lv_idx, drop = FALSE])) == 0
    )
  }
  # residual covariances with the variables that are not pure outcomes;
  # removing an outcome may affect the other ones
  repeat {
    other_idx <- setdiff(seq_len(ncol(mlist$psi)), lv_idx[outcome])
    ok <- outcome & unname(
      rowSums(abs(mlist$psi[lv_idx, other_idx, drop = FALSE])) == 0
    )
    if (identical(ok, outcome)) break
    outcome <- ok
  }
  outcome
}

# categorical data: the prior of the (regular) latent variables, and the linear
# predictor of the observed variables, if an endogenous observed variable is
# not a pure outcome (for example, w in 'f ~ w; w ~ x'); single group
#
# given the exogenous covariates, the latent variables (eta), the numeric
# endogenous variables (d) and the latent responses of the ordered endogenous
# variables (u) have a joint normal distribution, and the indicators only
# depend on eta. Therefore:
# - ml = FALSE: the prior of eta is its distribution given the observed values
#   of d; the density of u is its distribution given eta and d; the variables
#   in d are no longer part of the likelihood (they are set to NA in y)
# - ml = TRUE: the density of each endogenous variable is its distribution
#   given its predictors: the observed values of the numeric predictors are
#   added to the linear predictor; if a predictor is not observed (or if it
#   is ordered), the variable is not used
#
# return a list with an element for each pattern of missing values in d (cases
# with the same pattern have the same loadings and prior covariance matrix)
lav_predict_cat_specs <- function(mlist = NULL, y = NULL, eta_mean = NULL,
                                  offset = NULL, lambda = NULL, theta = NULL,
                                  nfac = 0L, var_type = NULL,
                                  ov_y_ov_idx = NULL, ov_y_lv_idx = NULL,
                                  ov_x_ov_idx = NULL, ov_x_lv_idx = NULL,
                                  local_independence = FALSE, ml = FALSE) {
  reg_idx <- seq_len(nfac)
  num <- var_type[ov_y_ov_idx] == "numeric"
  d_ov <- ov_y_ov_idx[num]
  d_lv <- ov_y_lv_idx[num]
  u_ov <- ov_y_ov_idx[!num]
  u_lv <- ov_y_lv_idx[!num]

  # joint covariance matrix, given the exogenous covariates
  mlist$psi[ov_x_lv_idx, ] <- 0
  mlist$psi[, ov_x_lv_idx] <- 0
  v <- unname(lav_lisrel_vetax(mlist = mlist))
  eta_mean <- unname(eta_mean)
  y <- unname(y)

  # patterns
  obs <- !is.na(y[, d_ov, drop = FALSE])
  key <- apply(obs, 1L, function(x) paste(+x, collapse = ""))

  lapply(unique(key), function(k) {
    rows <- which(key == k)
    n <- length(rows)
    o <- obs[rows[1L], ]
    y_k <- y[rows, , drop = FALSE]
    z <- y_k[, d_ov[o], drop = FALSE]
    mu <- eta_mean[rows, reg_idx, drop = FALSE]
    v_k <- v[reg_idx, reg_idx, drop = FALSE]
    offset_k <- unname(offset[rows, , drop = FALSE])
    lambda_k <- unname(lambda)
    theta_k <- unname(theta)

    if (ml) {
      beta <- unname(mlist$beta)
      if (!is.null(beta)) {
        offset_k[, ov_y_ov_idx] <- offset_k[, ov_y_ov_idx, drop = FALSE] +
          tcrossprod(z, beta[ov_y_lv_idx, d_lv[o], drop = FALSE])
        unknown <- c(d_lv[!o], u_lv)
        skip <- rowSums(abs(beta[ov_y_lv_idx, unknown, drop = FALSE])) > 0
        y_k[, ov_y_ov_idx[skip]] <- NA
      }
    } else {
      o_lv <- d_lv[o]
      dev <- z - eta_mean[rows, o_lv, drop = FALSE]
      if (length(o_lv) > 0L) {
        b <- v[reg_idx, o_lv, drop = FALSE] %*%
          lav_predict_solve(v[o_lv, o_lv, drop = FALSE])
        mu <- mu + tcrossprod(dev, b)
        v_k <- v_k - tcrossprod(b, v[reg_idx, o_lv, drop = FALSE])
        v_k <- (v_k + t(v_k)) / 2
      }
      if (length(u_lv) > 0L) {
        s_lv <- c(reg_idx, o_lv)
        a <- v[u_lv, s_lv, drop = FALSE] %*%
          lav_predict_solve(v[s_lv, s_lv, drop = FALSE])
        a_reg <- a[, reg_idx, drop = FALSE]
        lambda_k[u_ov, ] <- a_reg
        offset_k[, u_ov] <- eta_mean[rows, u_lv, drop = FALSE] -
          tcrossprod(eta_mean[rows, reg_idx, drop = FALSE], a_reg) +
          tcrossprod(dev, a[, -reg_idx, drop = FALSE])
        tmp <- v[u_lv, u_lv, drop = FALSE] -
          tcrossprod(a, v[u_lv, s_lv, drop = FALSE])
        theta_k[u_ov, u_ov] <- (tmp + t(tmp)) / 2
      }
      # d: not part of the likelihood
      y_k[, d_ov] <- NA
      lambda_k[d_ov, ] <- 0
      theta_k[d_ov, ] <- 0
      theta_k[, d_ov] <- 0
      theta_k[cbind(d_ov, d_ov)] <- 1
    }

    list(
      rows = rows, y = y_k, mu = mu, offset = offset_k, lambda = lambda_k,
      v = v_k, v_inv = solve(v_k), theta_sd = sqrt(diag(theta_k)),
      blocks = if (!local_independence) {
        lav_predict_theta_blocks(theta = theta_k, var_type = var_type,
                                 exclude = ov_x_ov_idx)
      }
    )
  })
}

# (pseudo-)inverse used in the factor-score machinery.
# For a converged model the model-implied Sigma is positive definite, and
# (lambda' Sigma.inv lambda) is invertible in all but a few "by construction"
# singular settings (e.g. a single-indicator construct with a fixed zero
# residual variance). In particular, for models with composites both matrices
# are well-conditioned, so we use an exact (and fast) solve() here; we only fall
# back to the Moore-Penrose pseudo-inverse for the genuinely singular cases that
# originally motivated MASS::ginv(). This keeps the common path exact and avoids
# relying on ginv() for composites.
lav_predict_solve <- function(x) {
  out <- try(solve(x), silent = TRUE)
  if (inherits(out, "try-error")) {
    out <- MASS::ginv(x)
  }
  # drop dimnames so the result behaves exactly like MASS::ginv() downstream
  dimnames(out) <- NULL
  out
}

# factor scores - normal case
# NOTE: this is the classic 'regression' method; for the linear/continuous
#       case, this is equivalent to both EB and EBM
# factor scores - normal (continuous) case - closed-form
#
# Two methods are supported, differing only in the factor-score coefficient
# matrix 'C' (mapping centered data to latent scores) and in the corresponding
# conditional covariance used for standard errors:
#
#  - method = "regression" (aka EB/EBM/Thurstone): C = Psi Lambda' Sigma.inv
#       For the linear/continuous case this is equivalent to both EB and EBM.
#
#  - method = "bartlett" (aka ML): C = (Lambda' Sigma.inv Lambda).inv Lambda'
#                                      Sigma.inv
#       The usual formula uses Theta.inv, but to deal with a singular THETA
#       (zeroes on the diagonal) we use the 'GLS' version with Sigma.inv
#       instead (Bentler & Yuan, 1997, 'Optimal Conditionally Unbiased
#       Equivariant Factor Score Estimators', in Berkane (Ed) 'Latent variable
#       modeling with applications to causality', Springer-Verlag).
#
# NOTE: instead of solve(), we use lav_predict_solve() (a pseudo-inverse
#       fallback) for the special settings where -by construction-
#       (Lambda' Sigma.inv Lambda) is singular. For Bartlett scores this
#       destroys the conditionally-unbiased property.
lav_predict_eta_normal <- function(lavobject = NULL, # for convenience
                                   # sub objects
                                   lavmodel = NULL, lavdata = NULL,
                                   lavsamplestats = NULL,
                                   lavimplied = NULL, lavpta = NULL,
                                   # optional new data
                                   data_obs = NULL, exo = NULL,
                                   se = "none", acov = "none", level = 1L,
                                   fsm = FALSE, rel = FALSE,
                                   transform = FALSE,
                                   method = "regression",
                                   # only return (per group) the centered data
                                   # and the matrices to compute the scores?
                                   yc_only = FALSE) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
    lavimplied <- lavobject@implied
    lavpta <- lavobject@pta
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats), !is.null(lavimplied)
    )
  }

  # Bartlett (ML) or regression (EB/EBM) scores?
  bartlett <- tolower(method) %in% c("ml", "bartlett", "bartlet")

  # method-specific factor-score coefficient matrix 'C' (maps centered data to
  # latent scores), as a function of Lambda, Sigma.inv and Psi (= veta_g)
  #
  # higher-order factors (Bartlett only): a higher-order factor has no
  # observed indicators, so its column in Lambda is empty, and the
  # (pseudo-inverse based) Bartlett mapping returns all-zero scores for this
  # factor; if lambda_star (the 'collapsed' loadings, see below) is provided,
  # the rows for the higher-order factors are taken from the Bartlett mapping
  # based on lambda_star instead (the other rows are left untouched)
  compute_fsc <- function(lambda, sigma_inv, veta_g, lambda_star = NULL,
                          fixes = NULL) {
    if (bartlett) {
      fsc <- lav_predict_solve(t(lambda) %*% sigma_inv %*% lambda) %*%
        t(lambda) %*% sigma_inv
      if (!is.null(lambda_star)) {
        for (fx in fixes) {
          ls_t <- lambda_star[, fx$tcols, drop = FALSE]
          fsc_star <- lav_predict_solve(
            t(ls_t) %*% sigma_inv %*% ls_t) %*% t(ls_t) %*% sigma_inv
          fsc[fx$cols, ] <- fsc_star[match(fx$cols, fx$tcols), ,
                                     drop = FALSE]
        }
      }
      fsc
    } else {
      veta_g %*% t(lambda) %*% sigma_inv
    }
  }

  # prediction-error covariance matrix Var(fs - eta) of the factor scores
  # fs = C (y - mu) + E(eta), used for the standard errors and the full
  # sampling covariance matrix (acov). For any factor-score coefficient
  # matrix C:
  #
  #   Var(fs - eta) = C Sigma C' - C Lambda Psi - Psi Lambda' C' + Psi
  #
  # For regression scores this reduces to Psi - Psi Lambda' Sigma^-1 Lambda
  # Psi (the conditional variance of eta given y), for Bartlett scores to
  # solve(Lambda' Theta^-1 Lambda). The general expression is used for all
  # scores, because it does not assume C Lambda = I: that assumption fails
  # for the higher-order rows (Bartlett), and for the transformed
  # (correlation-preserving) scores, where C is premultiplied by the
  # transformation matrix. The standard errors then are the root mean
  # squared prediction errors of the scores that are actually returned.
  compute_fscov <- function(fsc, sigma, lambda, veta_g) {
    cl_psi <- fsc %*% lambda %*% veta_g
    fsc %*% sigma %*% t(fsc) - cl_psi - t(cl_psi) + veta_g
  }

  if (is.null(data_obs)) {
    data_obs <- lavdata@X
    newdata_flag <- FALSE
  } else {
    newdata_flag <- TRUE
  }
  # eXo not needed

  # missings? and missing = "ml"?
  if (lavdata@missing %in% c("ml", "ml.x")) {
    if (newdata_flag) {
      mp_1 <- vector("list", lavdata@ngroups)
      for (g in seq_len(lavdata@ngroups)) {
        mp_1[[g]] <- lav_data_mi_patterns(data_obs[[g]])
      }
    } else {
      mp_1 <- lavdata@Mp
    }
  }

  # two-level + conditional.x: the covariates differ per level, and are part
  # of the (joint) data matrix
  cond_x_2l <- lavmodel@conditional.x && lavdata@nlevels > 1L

  mm_lambda <- lav_predict_lambda(lavmodel = lavmodel)

  # conditional.x: the model-implied Sigma/means refer to the residual y|x
  # system, and the exogenous x-part is handled separately (per case). We
  # therefore use the *conditional* (given-x) model-implied quantities:
  #  - Sigma      = Cov(y|x) = res.cov (NOT the joint 'cov', which under
  #                 conditional.x does not exist in lavimplied)
  #  - V(ETA)     = Cov(eta|x) = (I-B)^-1 Psi (I-B)^-T (no Gamma cov.x Gamma'
  #                 term), keeping the dummy latent variables so that it stays
  #                 conformable with the full LAMBDA
  #  - E(ETA|x_i) and E(Y|x_i) are per-case quantities (computed in the loop)
  cond_x <- lavmodel@conditional.x
  if (cond_x) {
    # exo may be NULL when called via the 'lavobject' convenience path
    if (is.null(exo)) {
      exo <- lavdata@eXo
    }
    sigma_hat <- lavimplied$res.cov
    veta <- lav_model_vetax(lavmodel = lavmodel, remove_dummy_lv = FALSE)
    if (cond_x_2l) {
      # E(ETA|x_i) is computed per group (below), using the covariates of
      # the requested level only; the E-step needs the unconditional moments
      implied_2l <- lav_model_implied_cond2uncond(lavimplied)
      mm_idx_2l <- lav_model_group_mm_indices(lavmodel@nmat)
    } else {
      eetax <- lav_model_eetax(
        lavmodel = lavmodel, lavsamplestats = lavsamplestats,
        exo = exo, nobs = lapply(data_obs, NROW)
      )
    }
    res_int <- lavimplied$res.int
    res_slopes <- lavimplied$res.slopes
  } else {
    sigma_hat <- lavimplied$cov
    veta <- lav_model_veta(lavmodel = lavmodel)
    eeta <- lav_model_eeta(lavmodel = lavmodel,
                           lavsamplestats = lavsamplestats)
    ey <- lav_model_ey(lavmodel = lavmodel, lavsamplestats = lavsamplestats)
  }
  sigma_inv <- lapply(sigma_hat, lav_predict_solve)

  # Bartlett + higher-order factors (new in 0.7-1): collapse the measurement
  # chain, just like in sam(): LAMBDA.star = LAMBDA %*% solve(I - B), where B
  # only contains the factor loadings of the higher-order factors (the rows
  # of the latent indicators); for each higher-order factor, the columns of
  # LAMBDA.star for its 'layer' (the factor itself + all factors that are
  # neither an ancestor nor a descendant in the measurement chain, keeping
  # only the topmost ones) define a collapsed measurement model
  # y = LAMBDA.star ETA2 + epsilon.star, and the (Sigma.inv form of the)
  # Bartlett mapping based on these columns provides the mapping-matrix row
  # for that factor; factors of the same layer share the same mapping
  mm_lambda_star <- vector("list", length = length(mm_lambda))
  ho_fixes <- vector("list", length = length(mm_lambda))
  lambda_mm_idx <- which(names(lavmodel@GLIST) == "lambda")
  empty_names <- character(0L) # transform + factors without indicators
  if (bartlett && !is.null(lavpta) && !is.null(lavpta$vnames$lv.ind)) {
    mm_idx_block <- lav_model_group_mm_indices(lavmodel@nmat)
    for (b in seq_along(mm_lambda)) {
      lv_ind_names <- lavpta$vnames$lv.ind[[b]]
      if (length(lv_ind_names) == 0L) next
      empty_idx <- which(apply(mm_lambda[[b]], 2L,
                               function(x) all(x == 0)))
      if (length(empty_idx) == 0L) next
      mlist <- lavmodel@GLIST[mm_idx_block[[b]]]
      if (is.null(mlist$beta)) next
      lv_names <- lavmodel@dimNames[[lambda_mm_idx[b]]][[2L]]
      # keep only the rows of the latent indicators; other (structural)
      # regressions must not enter the collapsed loadings
      this_beta <- mlist$beta
      this_beta[is.na(this_beta)] <- 0
      keep_row_idx <- match(lv_ind_names, lv_names)
      bstar <- matrix(0, nrow = nrow(this_beta), ncol = ncol(this_beta))
      bstar[keep_row_idx, ] <- this_beta[keep_row_idx, , drop = FALSE]
      ib_inv <- solve(diag(nrow(bstar)) - bstar)
      lambda_star_b <- mm_lambda[[b]] %*% ib_inv
      # reach[r, j] = TRUE: factor j influences factor r through the
      # measurement chain (r is a latent indicator of j, possibly indirectly)
      reach <- abs(ib_inv) > 1e-12
      diag(reach) <- FALSE
      # the factors we can fix: empty column in LAMBDA, but non-empty
      # column in LAMBDA.star
      fix_idx <- empty_idx[apply(lambda_star_b[, empty_idx, drop = FALSE],
                                 2L, function(x) any(x != 0))]
      if (length(fix_idx) == 0L) next
      fixes <- list()
      for (j in fix_idx) {
        # this factor's layer: neither ancestors nor descendants of j, ...
        allowed <- which(!reach[j, ] & !reach[, j])
        # ... keeping only the topmost factors (no ancestor within the set)
        tcols <- allowed[!apply(reach[allowed, allowed, drop = FALSE],
                                1L, any)]
        key <- paste(tcols, collapse = "-")
        if (is.null(fixes[[key]])) {
          fixes[[key]] <- list(tcols = tcols, cols = j)
        } else {
          fixes[[key]]$cols <- c(fixes[[key]]$cols, j)
        }
      }
      mm_lambda_star[[b]] <- lambda_star_b
      ho_fixes[[b]] <- fixes
    }
  }

  fs <- vector("list", length = lavdata@ngroups)
  yc_1 <- vector("list", length = lavdata@ngroups)
  if (fsm) {
    fsm_1 <- vector("list", length = lavdata@ngroups)
  }
  if (rel) {
    rel_1 <- vector("list", length = lavdata@ngroups)
  }
  if (transform) {
    # correlation-preserving transformation: Green (regression) or
    # Krijnen/McDonald (Bartlett) determinacy matrix
    if (bartlett) {
      tmat <- lav_predict_tmat_det(lavmodel = lavmodel, lavimplied = lavimplied)
    } else {
      tmat <- lav_predict_tmat_green(lavmodel = lavmodel,
                                     lavimplied = lavimplied)
    }
  }

  if (acov != "none") {
    se <- acov # acov implies SE
  }
  if (se != "none") {
    se_1 <- vector("list", length = lavdata@ngroups)
    # return full sampling covariance matrix?
    if (acov != "none") {
      acov_1 <- vector("list", length = lavdata@ngroups)
    }
  }

  for (g in 1:lavdata@ngroups) {
    # determine block
    b <- lav_predict_block_idx(lavdata, g, level)

    veta_g <- veta[[b]]
    lambda_g <- mm_lambda[[b]]
    sigma_inv_g <- sigma_inv[[b]]
    if (!cond_x) {
      eeta_g <- eeta[[b]]
      ey_g <- ey[[b]]
    }
    # higher-order factors (Bartlett only; NULL otherwise)
    lambda_star_g <- mm_lambda_star[[b]]
    ho_fixes_g <- ho_fixes[[b]]
    # factors without observed indicators (transform only)
    empty_idx_g <- integer(0L)
    if (transform) {
      empty_idx_g <- which(apply(lambda_g == 0, 2L, all))
      lv_names_g <- lavmodel@dimNames[[lambda_mm_idx[b]]][[2L]]
    }

    if (lavdata@nlevels > 1L) {
      lp <- lavdata@Lp[[g]]

      # cluster means (Y2); recompute from data_obs (rather than the
      # sample statistics) so that the same code path handles newdata,
      # where the cluster structure comes from lavdata (= the newdata
      # object; see lav_predict_internal)
      if (!is.null(lp$unit_weights) &&
          length(lp$unit_weights) == nrow(data_obs[[g]])) {
        # level-1 sampling weights: weighted cluster means
        y2_g <- rowsum.default(data_obs[[g]] * lp$unit_weights,
          group = lp$cluster.idx[[2]], reorder = FALSE, na.rm = FALSE
        ) / lp$cluster_size_eff
      } else {
      y2_g <- rowsum.default(data_obs[[g]],
        group = lp$cluster.idx[[2]], reorder = FALSE, na.rm = FALSE
      ) / lp$cluster.size[[2]]
      }

      # implied for this group
      group_idx <- (g - 1) * lavdata@nlevels + seq_len(lavdata@nlevels)
      implied_group <- lapply(if (cond_x_2l) implied_2l else lavimplied,
                              function(x) x[group_idx])

      # random effects (=random intercepts or cluster means)
      if (lavdata@missing %in% c("ml", "ml.x")) {
        # missing data: use the posterior means from the E-step,
        # conditioning on ALL the observed data (new in 0.7-1); the
        # missing values are replaced by their posterior means, so
        # that the (linear) factor score computation below yields the
        # exact posterior means E(eta | all observed data)
        mb_j <- lav_mvn_cl_mi_estep_ranef(
          y1 = data_obs[[g]], y2 = y2_g,
          lp = lp, mp = lavdata@Mp[[g]],
          mu_w = implied_group$mean[[1]],
          sigma_w = implied_group$cov[[1]],
          mu_b = implied_group$mean[[2]],
          sigma_b = implied_group$cov[[2]],
          se = FALSE, impute = TRUE
        )
      } else {
        out <- lav_mvn_cl_implied22l(
          lp = lp,
          implied = implied_group
        )
        mb_j <- lav_mvn_cl_em_estep_ranef(
          ylp = list(list(), list(Y2 = y2_g)), lp = lp,
          sigma_w = out$sigma_w, sigma_b = out$sigma_b,
          sigma_zz = out$sigma_zz, sigma_yz = out$sigma_yz,
          mu_z = out$mu_z, mu_w = out$mu_w, mu_b = out$mu_b,
          se = FALSE
        )
      }

      ov_idx <- lp$ov.idx

      # the E-step returns the between component + the within-level mean (the
      # two means are 'folded'); remove the within-level mean, as it is part
      # of the within component
      fold_idx <- which(ov_idx[[1]] %in% lp$both.idx[[2]])
      mb_j[, fold_idx] <- mb_j[, fold_idx, drop = FALSE] -
        rep(implied_group$mean[[1]][fold_idx], each = nrow(mb_j))

      if (level == 1L) {
        data_w <- data_obs[[g]][, ov_idx[[1]], drop = FALSE]
        # with missing = "ml": use the (posterior-mean) completed data
        if (!is.null(attr(mb_j, "y1w.imputed"))) {
          data_w <- attr(mb_j, "y1w.imputed")
        }
        data_b <- mb_j[lp$cluster.idx[[2]], , drop = FALSE]

        # center
        data_obs_g <- data_w - data_b
      } else if (level == 2L) {
        data_b_1 <- matrix(0,
          nrow = nrow(mb_j),
          ncol = ncol(data_obs[[g]])
        )
        data_b_1[, ov_idx[[1]]] <- mb_j
        between_idx <- lp$between.idx[[2]]
        if (length(between_idx) > 0L) {
          data_b_1[, between_idx] <- data_obs[[g]][
            !duplicated(lp$cluster.idx[[2]]),
            between_idx
          ]
          # with missing = "ml": use the (posterior-mean) completed
          # between-only variables
          if (!is.null(attr(mb_j, "z.imputed"))) {
            data_b_1[, between_idx] <- attr(mb_j, "z.imputed")
          }
        }
        data_obs_g <- data_b_1[, ov_idx[[2]], drop = FALSE]
      } else {
        lav_msg_stop(gettext("only 2 levels are supported"))
      }

      # conditional.x: the variables of this level are ordered as (y, x);
      # split them
      if (cond_x_2l) {
        ny <- length(res_int[[b]])
        exo_2l <- data_obs_g[, -seq_len(ny), drop = FALSE]
        data_obs_g <- data_obs_g[, seq_len(ny), drop = FALSE]
        # no dummy indices needed: ALPHA is always part of the model
        eetax_2l <- lav_lisrel_eetax(
          mlist = lavmodel@GLIST[mm_idx_2l[[b]]], exo = exo_2l
        )
      }
    } else {
      data_obs_g <- data_obs[[b]]
    }

    nfac <- ncol(veta_g)
    if (nfac == 0L) {
      fs[[g]] <- matrix(0, lavdata@nobs[[g]], nfac)
      next
    }

    # center data and set up the per-case latent means (eeta_case_g); under
    # conditional.x both the observed centering means E(Y|x_i) and the latent
    # means E(ETA|x_i) vary per case (as a function of x_i)
    if (cond_x) {
      exo_g <- if (cond_x_2l) exo_2l else exo[[g]]
      # E(Y|x_i) = res.int + res.slopes %*% x_i
      eyx_g <- matrix(res_int[[b]], nrow = nrow(data_obs_g),
                      ncol = length(res_int[[b]]), byrow = TRUE)
      if (!is.null(exo_g) && ncol(exo_g) > 0L) {
        eyx_g <- eyx_g + exo_g %*% t(res_slopes[[b]])
      }
      yc <- data_obs_g - eyx_g
      eeta_case_g <- if (cond_x_2l) eetax_2l else eetax[[b]] # [nobs x nfac]
    } else {
      yc <- t(t(data_obs_g) - ey_g)
      eeta_case_g <- matrix(eeta_g, nrow = nrow(data_obs_g),
                            ncol = length(eeta_g), byrow = TRUE)
    }

    # NOTE: do NOT scale yc by the sampling weights here. Factor scores are
    # per-case predictions; a case's score must not depend on its own
    # sampling weight. Weights already enter via the (weighted) parameter
    # estimates and the weighted mean used for centering above.

    # global factor score coefficient matrix 'C'
    fsc <- compute_fsc(lambda_g, sigma_inv_g, veta_g,
      lambda_star = lambda_star_g, fixes = ho_fixes_g
    )

    # transform?
    if (transform) {
      if (length(empty_idx_g) > 0L) {
        # factors without observed indicators (higher-order factors): their
        # scores are an exact linear function of the other scores, see
        # lav_predict_tmat_empty()
        m_g <- t(lambda_g) %*% sigma_inv_g %*% lambda_g
        fsc <- lav_predict_tmat_empty(m = m_g, veta = veta_g,
          empty_idx = empty_idx_g, bartlett = bartlett) %*% fsc
        empty_names <- union(empty_names, lv_names_g[empty_idx_g])
      } else {
        fsc <- tmat[[b]] %*% fsc
      }
    }

    # only the centered data?
    if (yc_only) {
      yc_1[[g]] <- list(yc = yc, fsm = fsc, lambda = lambda_g,
                        sigma = sigma_hat[[b]])
      # missing patterns: see below
      if (lavdata@nlevels > 1L || !lavdata@missing %in% c("ml", "ml.x")) {
        next
      }
      yc_1[[g]]$mp <- mp_1[[g]]
      yc_1[[g]]$fsm_p <- vector("list", length = mp_1[[g]]$npatterns)
    }

    # store fsm?
    if (fsm) {
      fsm_g <- fsc
    }

    # reliability?
    if (rel) {
      var_f <- fsc %*% sigma_hat[[b]] %*% t(fsc)  # or S?
      cov_f_eta <- fsc %*% lambda_g %*% veta_g
      var_eta <- veta_g
      # FS.determinacy <- diag( diag(1/sqrt(diag(Var.f))) %*%
      #                         Cov.f.eta %*%
      #                         diag(1/sqrt(diag(Var.eta)))
      #                       )
      fs_determinacy <- (diag(cov_f_eta) /
                          (sqrt(diag(var_f)) * sqrt(diag(var_eta))))
      rel_g <- fs_determinacy * fs_determinacy
    }

    # compute factor scores
    # (for two-level models with missing = "ml", the data have been
    # completed by their posterior means above, so the complete-data
    # expressions apply)
    if (lavdata@missing %in% c("ml", "ml.x") && lavdata@nlevels == 1L) {
      # missing patterns for this group
      mp <- mp_1[[g]]

      # factor scores container
      fs_g <- matrix(as.numeric(NA), nrow(yc), ncol = nfac)

      if (se == "standard") {
        se_g <- matrix(as.numeric(NA), nrow(yc), ncol = nfac)
      }

      if (acov == "standard") {
        acov_g <- vector("list", length = mp$npatterns)
      }

      # transform: precompute the parts that do not depend on the pattern
      if (transform) {
        veta_sqrt <- lav_mat_sym_sqrt(veta_g)
        if (bartlett) {
          veta_inv_sqrt <- lav_mat_sym_sqrt(lav_predict_solve(veta_g))
        } else {
          veta32 <- veta_g %*% veta_sqrt
        }

        # keep track of the patterns where ALL the indicators of a factor
        # are missing: for these patterns, the (pseudo-inverse based)
        # transformation can only restore the model-implied (co)variances
        # on the subspace of the remaining factors (a warning is issued
        # below); factors without indicators in the complete data (e.g.,
        # higher-order factors) do not count
        obs_fac <- apply(lambda_g != 0, 2L, any)
        empty_fac_idx <- integer(0L)
        empty_fac_ncases <- 0L
      }

      # compute FSC per pattern
      for (p in seq_len(mp$npatterns)) {
        var_idx <- mp$pat[p, ] # observed
        na_idx <- which(!var_idx) # missing

        # extract observed data for these (centered) cases
        oc <- yc[mp$case.idx[[p]], mp$pat[p, ], drop = FALSE]

        # invert sigma (Sigma_22, observed part only) for this pattern
        sigma_22_inv <- try(lav_mat_sym_inverse_update(
          s_inv = sigma_inv_g, rm_idx = na_idx, logdet = FALSE
        ), silent = TRUE)
        if (inherits(sigma_22_inv, "try-error")) {
          lav_msg_stop(gettext("Sigma_22.inv cannot be inverted"))
        }

        lambda <- lambda_g[var_idx, , drop = FALSE]
        lambda_star_p <- NULL
        if (!is.null(lambda_star_g)) {
          lambda_star_p <- lambda_star_g[var_idx, , drop = FALSE]
        }
        fsc <- compute_fsc(lambda, sigma_22_inv, veta_g,
          lambda_star = lambda_star_p, fixes = ho_fixes_g
        )

        # detect all-zero rows of FSC before the transform below, because
        # the transform mixes the rows of fsc and destroys them.
        zero_idx <- integer(0L)
        if (bartlett) {
          zero_idx <- which(apply(fsc, 1L, function(x) all(x == 0)))
        }

        # transform? compute the transformation matrix for this pattern.
        # transform = TRUE means the factor scores get covariance matrix
        # VETA. under missing = "ml" the scores are computed from the
        # observed indicators only, so their covariance differs per
        # pattern, and a single complete data tmat cannot fix all
        # patterns at once.
        #
        # the covariance matrix of the scores depends on the pattern only
        # through m22 = t(lambda) %*% sigma_22_inv %*% lambda, computed
        # from the observed indicators of this pattern. regression scores
        # have covariance matrix veta %*% m22 %*% veta and Bartlett
        # scores have covariance matrix solve(m22).
        #
        # we therefore use the same expressions as
        # lav_predict_tmat_green_internal() and
        # lav_predict_tmat_det_internal(), with
        # t(lambda) %*% solve(sigma) %*% lambda replaced by the m22 of
        # this pattern. the veta factors do not depend on the pattern and
        # are precomputed above the loop.
        if (transform) {
          # all indicators of a factor missing in this pattern?
          this_empty <- which(obs_fac & !apply(lambda != 0, 2L, any))
          if (length(this_empty) > 0L) {
            empty_fac_idx <- union(empty_fac_idx, this_empty)
            empty_fac_ncases <- empty_fac_ncases + length(mp$case.idx[[p]])
          }

          m22 <- t(lambda) %*% sigma_22_inv %*% lambda
          if (length(empty_idx_g) > 0L) {
            # factors without observed indicators: see the complete-data
            # case
            fsc <- lav_predict_tmat_empty(m = m22, veta = veta_g,
              empty_idx = empty_idx_g, bartlett = bartlett) %*% fsc
            empty_names <- union(empty_names, lv_names_g[empty_idx_g])
          } else if (bartlett) {
            tmp <- veta_sqrt %*% m22 %*% veta_sqrt
            fsc <- veta_sqrt %*% lav_mat_sym_sqrt(tmp) %*%
              veta_inv_sqrt %*% fsc
          } else {
            tmp <- veta32 %*% m22 %*% veta32
            fsc <- veta_sqrt %*% lav_mat_sym_sqrt(lav_predict_solve(tmp)) %*%
              veta_sqrt %*% fsc
          }
        }

        # if FSC contains rows that are all-zero, replace by NA
        #
        # this happens eg if all the indicators of a single factor
        # are missing; then this column in lambda only contains zeroes
        # and therefore the corresponding row in FSC contains only
        # zeroes, leading to factor score 0
        #
        # showing 'NA' is better than getting 0
        #
        # (Note that this is not needed for the 'regression' method,
        #  only for Bartlett)
        if (bartlett) {
          fsc_nona <- fsc # keep a NA-free copy for the SEs below
          if (length(zero_idx) > 0L) {
            fsc[zero_idx, ] <- NA
          }
        }

        # only the centered data?
        if (yc_only) {
          yc_1[[g]]$fsm_p[[p]] <- fsc
          next
        }

        # factor scores for this pattern
        fs_g[mp$case.idx[[p]], ] <- t(fsc %*% t(oc)) +
          eeta_case_g[mp$case.idx[[p]], , drop = FALSE]

        # SE? (of the scores as returned: for this pattern, and transformed
        # if transform = TRUE)
        if (se == "standard") {
          tmp <- compute_fscov(
            fsc = if (bartlett) fsc_nona else fsc,
            sigma = sigma_hat[[b]][var_idx, var_idx, drop = FALSE],
            lambda = lambda, veta_g = veta_g
          )
          tmp_d <- diag(tmp)
          tmp_d[tmp_d < 1e-05] <- as.numeric(NA)
          # factors whose indicators are all missing in this pattern: the
          # (Bartlett) scores are NA, and so are their standard errors
          tmp_d[zero_idx] <- as.numeric(NA)

          # all cases in this pattern get the same SEs
          se_g[mp$case.idx[[p]], ] <- matrix(sqrt(tmp_d),
            nrow = length(mp$case.idx[[p]]),
            ncol = ncol(se_g), byrow = TRUE
          )

          # acov?
          if (acov == "standard") {
            acov_g[[p]] <- tmp # for this pattern
          }
        }
      } # p

      if (yc_only) {
        next
      }

      # transform: for some patterns, ALL the indicators of one or more
      # factors were missing; for these patterns, the (pseudo-inverse
      # based) transformation cannot fully restore the model-implied
      # (co)variances -> warn
      if (transform && empty_fac_ncases > 0L) {
        lambda_mm_idx <- which(names(lavmodel@GLIST) == "lambda")
        lv_names <- lavmodel@dimNames[[lambda_mm_idx[b]]][[2L]]
        if (is.null(lv_names)) {
          empty_fac_names <- as.character(empty_fac_idx)
        } else {
          empty_fac_names <- lv_names[empty_fac_idx]
        }
        if (lavdata@ngroups > 1L) {
          lav_msg_warn(gettextf(
            "transform = TRUE with missing = \"ml\" in group %1$s: for %2$s
            case(s), all the indicators of the following factor(s) are
            missing: %3$s. For these missing-data patterns, the
            transformation is based on a pseudo-inverse, and the
            model-implied (co)variances involving these factors are only
            partially restored.",
            g, empty_fac_ncases, lav_msg_view(empty_fac_names, "none")))
        } else {
          lav_msg_warn(gettextf(
            "transform = TRUE with missing = \"ml\": for %1$s case(s), all
            the indicators of the following factor(s) are missing: %2$s.
            For these missing-data patterns, the transformation is based on
            a pseudo-inverse, and the model-implied (co)variances involving
            these factors are only partially restored.",
            empty_fac_ncases, lav_msg_view(empty_fac_names, "none")))
        }
      }
    } else {
      # compute factor scores
      fs_g <- t(fsc %*% t(yc)) + eeta_case_g
    }

    # replace values in dummy lv's by their observed counterpart
    if (length(lavmodel@ov.y.dummy.lv.idx[[b]]) > 0L && level == 1L) {
      fs_g[, lavmodel@ov.y.dummy.lv.idx[[b]]] <-
        data_obs_g[, lavmodel@ov.y.dummy.ov.idx[[b]], drop = FALSE]
    }
    if (length(lavmodel@ov.x.dummy.lv.idx[[b]]) > 0L && level == 1L) {
      fs_g[, lavmodel@ov.x.dummy.lv.idx[[b]]] <-
        data_obs_g[, lavmodel@ov.x.dummy.ov.idx[[b]], drop = FALSE]
    }

    fs[[g]] <- fs_g

    # FSM
    if (fsm) {
      fsm_1[[g]] <- fsm_g
    }

    # REL
    if (rel) {
      rel_1[[g]] <- rel_g
    }

    # standard error
    if (se == "standard") {
      if (lavdata@missing %in% c("ml", "ml.x") && lavdata@nlevels == 1L) {
        se_1[[g]] <- se_g
        if (acov == "standard") {
          acov_1[[g]] <- acov_g
        }
      } else { # complete data
        # fsc is the coefficient matrix of the returned scores (transformed
        # if transform = TRUE)
        tmp <- compute_fscov(fsc = fsc, sigma = sigma_hat[[b]],
                             lambda = lambda_g, veta_g = veta_g)
        tmp_d <- diag(tmp)
        tmp_d[tmp_d < 1e-05] <- as.numeric(NA)
        se_1[[g]] <- matrix(sqrt(tmp_d), nrow = 1L)

        # return full sampling covariance matrix?
        if (acov == "standard") {
          acov_1[[g]] <- tmp
        }
      }
    } # se = "standard"
  } # g

  if (length(empty_names) > 0L) {
    lav_msg_warn(gettextf(
      "transform = TRUE: the factor scores of %s (no observed indicators)
      are an exact linear function of the factor scores of the factors with
      observed indicators, and their variances can not be restored. The
      model-implied (co)variances are restored for the factors with observed
      indicators; the factor scores of %s are the model-implied conditional
      means given these (transformed) factor scores, and have a smaller
      variance than the model-implied one.",
      lav_msg_view(empty_names, "none"), lav_msg_view(empty_names, "none")))
  }

  if (yc_only) {
    return(yc_1)
  }

  if (fsm) {
    attr(fs, "fsm") <- fsm_1
  }
  if (rel) {
    attr(fs, "rel") <- rel_1
  }
  if (se != "none") {
    attr(fs, "se") <- se_1
    # return full sampling covariance matrix?
    if (acov == "standard") {
      attr(fs, "acov") <- acov_1
    }
  }

  fs
}

# decide whether (and how) to parallelise the per-case factor-score
# optimisation for a given number of independent tasks 'n_tasks'.
#  - "no"        : always serial
#  - "multicore" : fork-based (unix only), as requested by the user
#  - "snow"      : PSOCK cluster, as requested by the user
#  - "auto"      : fork-based, but only when it is clearly worthwhile, i.e.
#                  enough independent optimisations to amortise the overhead
#                  (the dedup step often leaves only a handful of unique cases)
# returns one of "no", "multicore", "snow".
# settings for the EAP integration (lav_predict_eap_i): the number of
# Gauss-Hermite nodes per dimension (default: 21, 11 or 7 for one, two,
# or more latent variables -- the product grid stays small either way),
# the maximal size of the product grid (default 5000 nodes; beyond it,
# importance sampling takes over), and the number of importance-sampling
# draws (default 2000)
lav_predict_eap_args <- function(eap_args = list()) {
  if (!is.list(eap_args)) {
    lav_msg_stop(gettext("eap_args must be a list."))
  }
  names(eap_args) <- gsub(".", "_", tolower(names(eap_args)), fixed = TRUE)
  defaults <- list(nodes = NA_integer_, max_grid = 5000L, draws = 2000L)
  bad <- setdiff(names(eap_args), names(defaults))
  if (length(bad) > 0L) {
    lav_msg_stop(gettextf("unknown element(s) in eap_args: %s.",
                          lav_msg_view(bad, "none")))
  }
  out <- modifyList(defaults, eap_args)
  for (nm in names(defaults)) {
    v <- out[[nm]]
    if (nm == "nodes" && length(v) == 1L && is.na(v)) {
      next # resolved per dimension in lav_predict_eap_i
    }
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1) {
      lav_msg_stop(gettextf("eap_args$%s must be a single positive number.",
                            nm))
    }
    out[[nm]] <- as.integer(round(v))
  }
  out
}

# posterior mean and covariance matrix of the latent scores of one case
# (EAP; Bock & Mislevy 1982), by numerical integration of the posterior
# exp(-f_obj(eta)) over the latent space. The integration is adaptive: it
# is centred at the posterior mode and scaled by the Laplace covariance
# (the inverse Hessian at the mode; the prior covariance when that is not
# available). With eta = mode + sqrt(2) L z, where scale_cov = L L', the
# product Gauss-Hermite rule gives
#
#   E(eta | y) = sum_k p_k eta_k,  p_k propto w_k exp(z_k' z_k - f(eta_k))
#
# (the constant 2^(d/2) |L| cancels in the ratio). When the product grid
# nodes^d exceeds max_grid, importance sampling from the same normal
# approximation replaces the grid: p_k propto exp(-f(eta_k) + z_k' z_k / 2),
# with a fixed seed (reproducible scores; the RNG state of the session is
# left untouched)
lav_predict_eap_i <- function(f_obj = NULL, mode = NULL, scale_cov = NULL,
                              prior_cov = NULL, eap_args = list(), ...) {
  d <- length(mode)
  # scale: a (regularized) Cholesky factor of the Laplace covariance
  l_mat <- NULL
  if (!is.null(scale_cov)) {
    cs <- try(chol((scale_cov + t(scale_cov)) / 2), silent = TRUE)
    if (!inherits(cs, "try-error")) {
      l_mat <- t(cs)
    }
  }
  if (is.null(l_mat)) {
    l_mat <- t(chol((prior_cov + t(prior_cov)) / 2))
  }

  nodes <- eap_args$nodes
  if (is.na(nodes)) {
    nodes <- if (d == 1L) 21L else if (d == 2L) 11L else 7L
  }
  if (nodes^d <= eap_args$max_grid) {
    # product Gauss-Hermite grid
    gh <- lav_integration_gauss_hermite(n = nodes, ndim = d, revert = TRUE)
    z <- gh$x
    log_w <- log(gh$w) + rowSums(z * z)
    eta_k <- sweep(sqrt(2) * z %*% t(l_mat), 2L, mode, "+")
  } else {
    # importance sampling from N(mode, scale_cov) with a fixed seed
    seed_old <- NULL
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      seed_old <- get(".Random.seed", envir = globalenv())
    }
    set.seed(20261029L)
    z <- matrix(rnorm(eap_args$draws * d), ncol = d)
    if (!is.null(seed_old)) {
      assign(".Random.seed", seed_old, envir = globalenv())
    } else {
      rm(".Random.seed", envir = globalenv())
    }
    log_w <- 0.5 * rowSums(z * z)
    eta_k <- sweep(z %*% t(l_mat), 2L, mode, "+")
  }
  log_f <- vapply(seq_len(nrow(eta_k)), function(k) {
    -f_obj(eta_k[k, ], ...)
  }, numeric(1L))
  lw <- log_w + log_f
  ok <- is.finite(lw)
  if (!any(ok)) {
    return(list(eta = mode, acov = matrix(as.numeric(NA), d, d)))
  }
  lw <- lw - max(lw[ok])
  p <- exp(lw)
  p[!ok] <- 0
  p <- p / sum(p)
  eta_mean <- colSums(p * eta_k)
  dev <- sweep(eta_k, 2L, eta_mean)
  acov <- crossprod(sqrt(p) * dev)
  list(eta = eta_mean, acov = acov)
}

# a PSOCK cluster on the local machine. The nodes must use the same version of
# lavaan: also if it was loaded from a library that is not on the default
# library path (the lib.loc= argument of library()), where the nodes would find
# another version of lavaan, or none at all
lav_predict_make_cluster <- function(ncpus = 2L) {
  cl <- parallel::makePSOCKcluster(rep("localhost", ncpus))
  lib <- .libPaths()
  pkg <- getNamespaceInfo("lavaan", "path")
  if (file.exists(file.path(pkg, "Meta", "package.rds"))) { # installed
    lib <- unique(c(dirname(pkg), lib))
  }
  # by name: a function from this namespace would load lavaan in the nodes
  parallel::clusterCall(cl, ".libPaths", lib)
  cl
}

lav_predict_parallel_mode <- function(parallel = "no", ncpus = NULL,
                                      n_tasks = 1L) {
  # number of unique optimisations above which "auto" switches on forking
  auto_threshold <- 1000L

  if (is.null(ncpus) || ncpus < 2L || n_tasks < 2L || parallel == "no") {
    return("no")
  }
  unix <- .Platform$OS.type != "windows"
  if (parallel == "multicore") {
    if (unix) "multicore" else "no"
  } else if (parallel == "snow") {
    "snow"
  } else if (parallel == "auto") {
    # auto only uses fork, and only when there is enough work to gain from it
    if (unix && n_tasks >= auto_threshold) "multicore" else "no"
  } else {
    "no"
  }
}

# factor scores - EBM or ML
lav_predict_eta_ebm_ml <- function(lavobject = NULL, # for convenience
                                   # sub objects
                                   lavmodel = NULL, lavdata = NULL,
                                   lavsamplestats = NULL,
                                   # optional new data
                                   data_obs = NULL, exo = NULL,
                                   se = "none", acov = "none", level = 1L,
                                   ml = FALSE, eap = FALSE,
                                   eap_args = list(), transform = FALSE,
                                   optim_method = "bfgs",
                                   parallel = "no", ncpus = NULL, cl = NULL,
                                   local_independence = FALSE) {
  optim_method <- tolower(optim_method)

  optim_methods <- c("nlminb", "bfgs", "newton")
  if (!isTRUE(optim_method %in% optim_methods)) {
    lav_msg_stop(gettextf(
      "%1$s argument must be one of %2$s.",
      "optim_method=", lav_msg_view(optim_methods, log_sep = "or")))
  }

  # EAP (posterior means by numerical integration): the posterior mode and
  # its Laplace covariance (computed below for every case) centre and scale
  # the integration; see lav_predict_eap_i() for the settings
  if (eap) {
    ml <- FALSE
    eap_args <- lav_predict_eap_args(eap_args)
  }

  # parallelisation: the per-case optimisation below is embarrassingly parallel
  # and fully deterministic (no RNG handling needed). Resolve the number of
  # cores now; the actual serial/parallel decision is made per group, once the
  # number of unique cases to optimise is known (see lav_predict_parallel_mode).
  parallel <- parallel[1L]
  if (parallel != "no" && is.null(ncpus)) {
    # CRAN policy: never use more than 2 cores by default; users may request
    # more explicitly via ncpus=.
    ncpus <- min(2L, max(1L, parallel::detectCores() - 2L, na.rm = TRUE))
  }
  if (parallel != "no") {
    loadNamespace("parallel")
  }

  ### FIXME: if all indicators of a factor are normal, can we not
  ###        just use the `classic' regression method??
  ###        (perhaps after whitening, to get uncorrelated factors...)

  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats)
    )
  }

  # new data?
  if (is.null(data_obs)) {
    data_obs <- lavdata@X
  }
  if (is.null(exo)) {
    exo <- lavdata@eXo
  }

  # se?
  if (acov != "none") {
    se <- acov # acov implies SE
  }
  # For categorical data the factor scores are posterior-mode (EBM) or ML
  # estimates obtained by numerical optimisation. Their standard errors are
  # based on the curvature of the objective at the optimum: the (co)variance
  # matrix is the inverse of the Hessian of the negative log-posterior (EBM) or
  # negative log-likelihood (ML), i.e. a Laplace/observed-information
  # approximation. Unlike the linear-Gaussian case, this curvature depends on
  # the response pattern, so the standard errors differ from one (pattern of)
  # observation(s) to the next.
  se_flag <- (se != "none")
  acov_flag <- (acov != "none")
  if (se_flag) {
    se_1 <- vector("list", length = lavdata@ngroups)
    if (acov_flag) {
      acov_1 <- vector("list", length = lavdata@ngroups)
    }
  }

  # exogenous covariates as ov.x dummies (conditional.x = FALSE): there is
  # no eXo; the values of the covariates are in the data (and are needed as
  # 'exo' values for the dummy lv's)
  x_dummy_flag <- vapply(lavmodel@ov.x.dummy.ov.idx, length, integer(1L)) > 0L
  if (any(x_dummy_flag)) {
    if (is.null(exo)) {
      exo <- vector("list", length = lavdata@ngroups)
    }
    for (g in which(x_dummy_flag)) {
      if (is.null(exo[[g]])) {
        exo[[g]] <- data_obs[[g]][, lavmodel@ov.x.dummy.ov.idx[[g]],
                                  drop = FALSE]
      }
    }
  }

  vetax <- lav_model_vetax(lavmodel = lavmodel)
  # ov.x dummies: the prior of the (regular) latent variables is their
  # distribution GIVEN the covariates: remove the (co)variances of the
  # covariates (in PSI) before propagating through (I-B)^-1
  for (g in which(x_dummy_flag)) {
    mm_idx_g <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    mlist_g <- lavmodel@GLIST[mm_idx_g]
    x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[g]]
    mlist_g$psi[x_lv_idx, ] <- 0
    mlist_g$psi[, x_lv_idx] <- 0
    vetax[[g]] <- lav_lisrel_vetax(
      mlist = mlist_g,
      lv_dummy_idx = c(lavmodel@ov.y.dummy.lv.idx[[g]], x_lv_idx)
    )
  }
  vetax_inv <- vetax
  for (g in seq_len(lavdata@ngroups)) {
    if (nrow(vetax[[g]]) > 0L) {
      vetax_inv[[g]] <- solve(vetax[[g]])
    }
  }
  eetax <- lav_model_eetax(
    lavmodel = lavmodel, lavsamplestats = lavsamplestats,
    exo = exo, nobs = lapply(data_obs, NROW),
    remove_dummy_lv = TRUE
  ) ## FIXME?
  mm_theta <- lav_model_theta(lavmodel = lavmodel)

  # check for zero entries in THETA (new in 0.6-4)
  for (g in seq_len(lavdata@ngroups)) {
    if (any(diag(mm_theta[[g]]) == 0)) {
      lav_msg_stop(gettext(
        "(residual) variance matrix THETA contains zero elements
        on the diagonal."))
    }
  }

  # residual covariances (issue #650): if THETA is diagonal, the conditional
  # density P(y_i | eta_i) is the product of the univariate (item) densities.
  # Otherwise, the indicators fall apart in blocks (the connected components
  # of THETA); the density is the product of the joint (multivariate normal)
  # block densities. The (exogenous) ov.x dummies are conditioned on, and
  # never part of a block. If local_independence = TRUE, the residual
  # covariances are ignored (the old behavior, before issue #650).
  theta_blocks_g <- lapply(seq_len(lavdata@ngroups), function(gg) {
    if (local_independence) {
      return(NULL)
    }
    lav_predict_theta_blocks(
      theta = mm_theta[[gg]],
      var_type = lavdata@ov$type[match(lavdata@ov.names[[gg]],
                                       lavdata@ov$name)],
      exclude = lavmodel@ov.x.dummy.ov.idx[[gg]]
    )
  })

  # Model matrices per group, used by the conditional-density evaluation. They
  # are loop-invariant within a group, so we extract them once here instead of
  # rebuilding them on every objective evaluation (the objective is called many
  # times per case by the optimiser).
  fy_mlist_g <- lapply(seq_len(lavdata@ngroups), function(gg) {
    mm_idx <- 1:lavmodel@nmat[gg] + cumsum(c(0, lavmodel@nmat))[gg]
    lavmodel@GLIST[mm_idx]
  })

  # RAW thresholds per group, interleaved with zeros for the numeric
  # variables. The conditional density evaluation below uses the full
  # linear predictor E(y*|eta_i, x_i) = NU + LAMBDA eta_i
  # (lav_lisrel_eyetax), with eta_i the FULL latent score (including any
  # latent means and exogenous effects). The thresholds must therefore be
  # the raw tau parameters: the model-implied thresholds of
  # lav_model_th() already absorb (NU + LAMBDA (I-B)^-1 ALPHA), and using
  # them together with the full linear predictor would remove the mean
  # structure twice (visible with multigroup latent means/intercepts, or
  # exogenous covariates; for a single group without covariates both
  # versions coincide).
  th_1 <- lapply(seq_len(lavdata@ngroups), function(gg) {
    th_idx_gg <- lavmodel@th.idx[[gg]]
    tau_gg <- fy_mlist_g[[gg]]$tau
    th_gg <- numeric(length(th_idx_gg))
    if (!is.null(tau_gg)) {
      th_gg[th_idx_gg > 0L] <- tau_gg[, 1L]
    }
    th_gg
  })

  # local objective function: x = lv values. The per-case dummy ov.y values are
  # passed in (rather than read via a case index 'i') so the objective does not
  # depend on the enclosing loop variable -- this lets us evaluate cases via
  # lapply()/mclapply() instead of a for() loop.
  # spec_i: only if an endogenous observed variable is not a pure outcome (see
  # lav_predict_cat_specs())
  f_eta_i <- function(x, y_i, x_i, mu_i, dummy_y, spec_i = NULL) {
    # the full latent score 'x' is passed to the conditional density
    # (evaluated against the RAW thresholds; see th_1 above); only the
    # prior term below uses the deviation from the conditional mean mu_i
    # add 'dummy' values (if any) for ov.y
    if (x_dummy_flag[g]) {
      # full latent vector: regular lv's, ov.y dummies, ov.x dummies
      x2 <- numeric(ncol(fy_mlist_g[[g]]$lambda))
      x2[seq_along(x)] <- x
      x2[lavmodel@ov.y.dummy.lv.idx[[g]]] <- dummy_y
      x2[lavmodel@ov.x.dummy.lv.idx[[g]]] <- x_i
    } else if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
      x2 <- c(x, dummy_y)
    } else {
      x2 <- x
    }

    # conditional density of y, given eta.i(=x)
    log_fy <- lav_predict_fy_eta_i(
      lavmodel = lavmodel,
      lavdata = lavdata,
      lavsamplestats = lavsamplestats,
      y_i = y_i,
      x_i = x_i,
      eta_i = matrix(x2, nrow = 1L), # <---- eta!
      theta_sd = theta_sd,
      th = th,
      th_idx = th_idx,
      g = g,
      log = TRUE,
      mlist = fy_mlist_g[[g]],
      theta_blocks = theta_blocks_g[[g]],
      spec_i = spec_i, x = x
    )

    if (ml) {
      # NOTE: 'true' ML is simply  -1*sum(log.fy)
      #  - but there is no upper/lower bound for the extrema:
      #    a pattern of all (in)correct drives the 'theta' parameter
      #    towards +/- Inf
      # - therefore, we add a vague prior, just to stabilize
      #
      diff <- t(x) - mu_i
      v <- diag(length(x)) * 1e-05
      tmp <- as.numeric(0.5 * diff %*% v %*% t(diff))
      out <- 1 + tmp - sum(log_fy, na.rm = TRUE)
    } else {
      diff <- t(x) - mu_i
      v <- if (is.null(spec_i)) vetax_inv[[g]] else spec_i$v_inv
      tmp <- as.numeric(0.5 * diff %*% v %*% t(diff))
      out <- tmp - sum(log_fy, na.rm = TRUE)
    }
    out
  }

  fs <- vector("list", length = lavdata@ngroups)
  for (g in seq_len(lavdata@ngroups)) {
    nfac <- ncol(vetax[[g]])
    nfac2 <- nfac
    if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
      nfac2 <- nfac2 + length(lavmodel@ov.y.dummy.lv.idx[[g]])
    }
    fs[[g]] <- matrix(as.numeric(NA), nrow(data_obs[[g]]), nfac2)

    # special case: no regular lv's
    if (nfac == 0) {
      # impute dummy ov.y (if any)
      fs[[g]][, lavmodel@ov.y.dummy.ov.idx[[g]]] <-
        data_obs[[g]][, lavmodel@ov.y.dummy.ov.idx[[g]], drop = FALSE]
      next
    }

    ## FIXME: factor scores not identical (but close) to Mplus
    #         if delta elements not equal to 1??
    # mm_in_group <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    # mlist <- lavmodel@GLIST[mm_in_group]

    # check for negative values
    neg_var_idx <- which(diag(mm_theta[[g]]) < 0)
    if (length(neg_var_idx) > 0) {
      lav_msg_warn(
        gettext("factor scores could not be computed due to at least
                one negative (residual) variance"))
      next
    }

    # common values
    theta_sd <- sqrt(diag(mm_theta[[g]]))
    th <- th_1[[g]]
    th_idx <- lavmodel@th.idx[[g]]

    # Casewise optimisation. Two cases that share the same inputs -- the data
    # row y_i, the exogenous covariates x_i, and the conditional mean mu_i --
    # define exactly the same objective function and starting value; since the
    # optimiser is deterministic, they yield identical factor scores. We
    # therefore optimise once per unique combination and copy the result to all
    # matching cases. For categorical data many cases share the same response
    # pattern, so this can reduce the number of optimisations by an order of
    # magnitude.
    n <- nrow(data_obs[[g]])

    # key each case by everything the objective depends on, using the exact
    # (round-tripping) hexadecimal representation so that only bitwise-identical
    # rows are ever merged
    key_cols <- list(data_obs[[g]], eetax[[g]])
    if (!is.null(exo[[g]])) {
      key_cols <- c(key_cols, list(exo[[g]]))
    }
    key_mat <- do.call(cbind, key_cols)
    case_key <- do.call(paste, c(
      lapply(seq_len(ncol(key_mat)), function(j) sprintf("%a", key_mat[, j])),
      sep = "\r"
    ))
    rep_idx <- which(!duplicated(case_key)) # one representative case / pattern
    case_map <- rep_idx[match(case_key, case_key[rep_idx])] # case -> rep row

    # an endogenous observed variable that is not a pure outcome (for example,
    # w in 'f ~ w; w ~ x')? Then its observed values are part of the prior
    y_dummy_idx <- lavmodel@ov.y.dummy.lv.idx[[g]]
    spec_flag <- length(y_dummy_idx) > 0L && !all(lav_predict_pure_outcome(
      mlist = fy_mlist_g[[g]], lv_idx = y_dummy_idx
    ))
    var_type <- lavdata@ov$type[match(lavdata@ov.names[[g]],
                                      lavdata@ov$name)]
    specs <- NULL
    if (spec_flag || optim_method == "newton") {
      y_u <- unname(data_obs[[g]][rep_idx, , drop = FALSE])
      x_u <- NULL
      if (!is.null(exo[[g]])) {
        x_u <- exo[[g]][rep_idx, , drop = FALSE]
      }
      # the linear predictor is a linear function of the (regular) latent
      # scores x: yhat_i = offset_i + Lambda x_i
      eta_0 <- matrix(0, nrow(y_u), max(nfac2,
        if (x_dummy_flag[g]) ncol(fy_mlist_g[[g]]$lambda) else 0L))
      if (length(y_dummy_idx) > 0L) {
        eta_0[, y_dummy_idx] <- y_u[, lavmodel@ov.y.dummy.ov.idx[[g]]]
      }
      if (x_dummy_flag[g]) {
        eta_0[, lavmodel@ov.x.dummy.lv.idx[[g]]] <- x_u
      }
      offset <- unname(lav_lisrel_eyetax(
        mlist = fy_mlist_g[[g]], exo = x_u, eta = eta_0,
        n = nrow(y_u), sample_mean = lavsamplestats@mean[[g]],
        ov_y_dummy_ov_idx = lavmodel@ov.y.dummy.ov.idx[[g]],
        ov_x_dummy_ov_idx = lavmodel@ov.x.dummy.ov.idx[[g]],
        ov_y_dummy_lv_idx = y_dummy_idx,
        ov_x_dummy_lv_idx = lavmodel@ov.x.dummy.lv.idx[[g]],
        delta = FALSE
      ))
      # Lambda: directly from the model matrices, as in lav_lisrel_eyetax() (a
      # difference of two linear predictors is not accurate if an intercept is
      # large). The latent variables also have an effect through the observed
      # dependent variables
      lambda_g <- unname(fy_mlist_g[[g]]$lambda)
      lambda_u <- lambda_g[, seq_len(nfac), drop = FALSE]
      if (length(y_dummy_idx) > 0L && !is.null(fy_mlist_g[[g]]$beta)) {
        lambda_u <- lambda_u + lambda_g[, y_dummy_idx, drop = FALSE] %*%
          unname(fy_mlist_g[[g]]$beta)[y_dummy_idx, seq_len(nfac), drop = FALSE]
      }
    }
    if (spec_flag) {
      eta_mean <- lav_model_eetax(
        lavmodel = lavmodel, lavsamplestats = lavsamplestats,
        exo = exo, nobs = lapply(data_obs, NROW)
      )[[g]]
      specs <- lav_predict_cat_specs(
        mlist = fy_mlist_g[[g]], y = y_u,
        eta_mean = eta_mean[rep_idx, , drop = FALSE],
        offset = offset, lambda = lambda_u, theta = mm_theta[[g]],
        nfac = nfac, var_type = var_type,
        ov_y_ov_idx = lavmodel@ov.y.dummy.ov.idx[[g]],
        ov_y_lv_idx = y_dummy_idx,
        ov_x_ov_idx = lavmodel@ov.x.dummy.ov.idx[[g]],
        ov_x_lv_idx = lavmodel@ov.x.dummy.lv.idx[[g]],
        local_independence = local_independence, ml = ml
      )
      # unique case -> pattern
      spec_nr <- integer(length(rep_idx))
      for (k in seq_along(specs)) {
        spec_nr[specs[[k]]$rows] <- k
      }
    }

    # optimise the latent scores for a single (representative) case 'i'.
    # Returns a list with the score 'eta' (incl. any dummy ov.y values) and,
    # when requested, the standard errors 'se' and sampling covariance 'acov'
    # of the (regular) latent scores.
    solve_i <- function(i) {
      # eXo?
      if (!is.null(exo[[g]])) {
        x_i <- exo[[g]][i, , drop = FALSE]
      } else {
        x_i <- NULL
      }
      mu_i <- eetax[[g]][i, , drop = FALSE]
      y_i <- data_obs[[g]][i, , drop = FALSE]

      # dummy ov.y values for this case (passed to the objective and appended
      # to the score below)
      if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
        dummy_y <- data_obs[[g]][i, lavmodel@ov.y.dummy.ov.idx[[g]],
          drop = FALSE
        ]
      } else {
        dummy_y <- NULL
      }

      # an endogenous observed variable that is not a pure outcome?
      spec_i <- NULL
      y_obj <- y_i # the values that are used in the likelihood
      prior_cov <- vetax[[g]]
      if (!is.null(specs)) {
        sp <- specs[[spec_nr[match(i, rep_idx)]]]
        u <- match(match(i, rep_idx), sp$rows)
        spec_i <- list(
          offset = sp$offset[u, ], lambda = sp$lambda, v_inv = sp$v_inv,
          theta_sd = sp$theta_sd, blocks = sp$blocks
        )
        y_obj <- sp$y[u, , drop = FALSE]
        mu_i <- sp$mu[u, , drop = FALSE]
        prior_cov <- sp$v
      }

      start_1 <- numeric(nfac) # initial values for eta
      se_i <- rep(as.numeric(NA), nfac)
      acov_i <- matrix(as.numeric(NA), nfac, nfac)

      if (!all(is.na(y_i))) {
        # find best values for eta.i
        if (optim_method == "nlminb") {
          out <- nlminb(
            start = start_1, objective = f_eta_i,
            gradient = NULL, # for now
            control = list(rel.tol = 1e-8),
            y_i = y_obj, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
            spec_i = spec_i
          )
        } else { # "bfgs", or fallback for "newton"
          out <- optim(
            par = start_1, fn = f_eta_i,
            gr = NULL,
            control = list(reltol = 1e-8, fnscale = 1.1),
            method = "BFGS",
            y_i = y_obj, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
            spec_i = spec_i
          )
        }
        if (out$convergence == 0L) {
          eta_reg <- out$par

          # standard errors from the curvature of the objective at the
          # optimum: f_eta_i is the negative log-posterior (EBM) or negative
          # log-likelihood (ML), so its Hessian at the mode is the inverse of
          # the (Laplace) sampling covariance of the latent scores.
          if (se_flag || eap) {
            hess <- try(stats::optimHess(eta_reg, f_eta_i,
              y_i = y_obj, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
            spec_i = spec_i
            ), silent = TRUE)
            if (!inherits(hess, "try-error")) {
              tmp_acov <- try(solve(hess), silent = TRUE)
              if (!inherits(tmp_acov, "try-error")) {
                acov_i <- tmp_acov
                tmp_d <- diag(tmp_acov)
                tmp_d[tmp_d < 0] <- as.numeric(NA) # catch non-pd Hessians
                se_i <- sqrt(tmp_d)
              }
            }
          }

          # EAP: integrate the posterior (centred at the mode, scaled by
          # the Laplace covariance; the prior covariance when the latter is
          # not available); the "se" and "acov" are then the posterior
          # standard deviations and the posterior covariance matrix
          if (eap) {
            post <- lav_predict_eap_i(
              f_obj = f_eta_i, mode = eta_reg,
              scale_cov = if (all(is.finite(acov_i))) acov_i else NULL,
              prior_cov = prior_cov, eap_args = eap_args,
              y_i = y_obj, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
            spec_i = spec_i
            )
            eta_reg <- post$eta
            if (se_flag) {
              acov_i <- post$acov
              se_i <- sqrt(pmax(diag(post$acov), 0))
            }
          }
        } else {
          eta_reg <- rep(as.numeric(NA), nfac)
        }
      } else {
        eta_reg <- rep(as.numeric(NA), nfac)
      }

      # add dummy ov.y lv values
      eta_i <- eta_reg
      if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
        eta_i <- c(eta_i, dummy_y)
      }

      list(eta = eta_i, se = se_i, acov = acov_i)
    }

    # newton: all unique cases at once. Cases without any observed data, and
    # cases where Newton-Raphson did not converge, are left to solve_i()
    todo_idx <- seq_along(rep_idx)
    batch_list <- vector("list", length(rep_idx))
    if (optim_method == "newton") {
      # one element, unless there are patterns (see lav_predict_cat_specs())
      batch_specs <- specs
      if (is.null(specs)) {
        batch_specs <- list(list(
          rows = seq_along(rep_idx), y = y_u, offset = offset,
          mu = unname(eetax[[g]][rep_idx, , drop = FALSE]),
          lambda = lambda_u, v = unname(vetax[[g]]),
          v_inv = unname(vetax_inv[[g]]), theta_sd = unname(theta_sd),
          blocks = theta_blocks_g[[g]]
        ))
      }
      ord_idx <- which(var_type == "ordered")
      dat_list <- lapply(batch_specs, function(sp) {
        # the scale of the latent variables (ML scores do not need a positive
        # variance)
        var_eta <- diag(sp$v)
        var_eta[!(var_eta > 0)] <- 1
        bounds <- lav_predict_batch_bounds(
          y = sp$y, ord_idx = ord_idx, th = th, th_idx = th_idx
        )
        list(
          y = sp$y, offset = sp$offset, lower = bounds$lower,
          upper = bounds$upper, mu = sp$mu, lambda = sp$lambda,
          lambda2 = sp$lambda[, rep(seq_len(nfac), nfac), drop = FALSE] *
            sp$lambda[, rep(seq_len(nfac), each = nfac), drop = FALSE],
          v_inv = if (ml) diag(nfac) * 1e-05 else sp$v_inv,
          scale = sqrt(var_eta),
          theta_sd = sp$theta_sd, ord_idx = ord_idx,
          num_idx = which(var_type == "numeric"), na_idx = which(is.na(sp$y)),
          blocks = sp$blocks, cache = new.env(parent = emptyenv())
        )
      })
      # "auto": only if the computations are expensive (EAP scores, or
      # simulated block probabilities)
      batch_mode <- lav_predict_parallel_mode(parallel, ncpus, length(rep_idx))
      if (parallel == "auto" && !eap &&
            !any(vapply(do.call(c, lapply(batch_specs, "[[", "blocks")),
                        function(b) length(b$o_idx) > 2L, logical(1L)))) {
        batch_mode <- "no"
      }
      if (batch_mode == "snow" && is.null(cl)) {
        # also used for the remaining cases, and for the other groups
        cl <- lav_predict_make_cluster(ncpus)
        on.exit(parallel::stopCluster(cl), add = TRUE)
      }
      nr <- list(
        eta = matrix(0, nrow(y_u), nfac), done = logical(nrow(y_u)),
        acov = if (se_flag) matrix(0, nrow(y_u), nfac * nfac)
      )
      y_obs <- logical(nrow(y_u))
      for (k in seq_along(dat_list)) {
        tmp <- lav_predict_batch_parallel(dat_list[[k]],
          run_mode = batch_mode, ncpus = ncpus, cl = cl,
          acov = se_flag, eap = eap, eap_args = eap_args
        )
        rows <- batch_specs[[k]]$rows
        nr$eta[rows, ] <- tmp$eta
        nr$done[rows] <- tmp$done
        if (se_flag) {
          nr$acov[rows, ] <- tmp$acov
        }
        y_obs[rows] <- rowSums(!is.na(dat_list[[k]]$y)) > 0L
      }
      ok <- which(nr$done)
      # do not hide that BFGS is used: it may stop at the starting values if
      # the response pattern is extremely improbable
      n_bfgs <- sum(!nr$done & y_obs)
      if (n_bfgs > 0L) {
        lav_msg_warn(sprintf(
          ngettext(
            n_bfgs,
            "%1$s did not find the factor scores of %2$s response pattern.
            These scores are computed with %3$s, and may be inaccurate.",
            "%1$s did not find the factor scores of %2$s response patterns.
            These scores are computed with %3$s, and may be inaccurate."
          ),
          "optim_method = \"newton\"", n_bfgs, "\"bfgs\""))
      }
      if (length(ok) > 0L) {
        eta_ok <- nr$eta[ok, , drop = FALSE]
        acov_ok <- NULL
        if (se_flag) {
          acov_ok <- nr$acov[ok, , drop = FALSE]
        }
        if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
          eta_ok <- cbind(
            eta_ok, y_u[ok, lavmodel@ov.y.dummy.ov.idx[[g]], drop = FALSE]
          )
        }
        batch_list[ok] <- lapply(seq_along(ok), function(u) {
          acov_u <- matrix(as.numeric(NA), nfac, nfac)
          if (se_flag) {
            acov_u <- matrix(acov_ok[u, ], nfac, nfac)
          }
          tmp_d <- diag(acov_u)
          tmp_d[tmp_d < 0] <- as.numeric(NA)
          list(eta = eta_ok[u, ], se = sqrt(tmp_d), acov = acov_u)
        })
        todo_idx <- todo_idx[-ok]
      }
    }

    # optimise once per unique case, serially or in parallel
    todo_rep <- rep_idx[todo_idx]
    run_mode <- lav_predict_parallel_mode(parallel, ncpus, length(todo_rep))
    if (run_mode == "multicore") {
      res_list <- parallel::mclapply(todo_rep, solve_i,
        mc.cores = min(ncpus, length(todo_rep))
      )
    } else if (run_mode == "snow") {
      if (is.null(cl)) {
        cl0 <- parallel::makePSOCKcluster(
          rep("localhost", min(ncpus, length(todo_rep)))
        )
        on.exit(parallel::stopCluster(cl0), add = TRUE)
        res_list <- parallel::parLapply(cl0, todo_rep, solve_i)
      } else {
        res_list <- parallel::parLapply(cl, todo_rep, solve_i)
      }
    } else {
      res_list <- lapply(todo_rep, solve_i)
    }
    batch_list[todo_idx] <- res_list
    res_list <- batch_list
    for (u in seq_along(rep_idx)) {
      fs[[g]][rep_idx[u], ] <- res_list[[u]]$eta
    }

    # copy each representative's factor scores to all cases in its pattern
    fs[[g]] <- fs[[g]][case_map, , drop = FALSE]

    # transform? (correlation-preserving factor scores)
    #
    # for discrete data, the factor scores are a nonlinear function of the
    # response pattern, and no closed-form expression for their covariance
    # matrix exists (it depends on the distribution of the response
    # patterns); note that the continuous (linear) expressions based on
    # Lambda' Sigma.inv Lambda overstate the score covariance, because
    # discretization loses information. We therefore use the *empirical*
    # covariance matrix of the factor scores, plugged into the same
    # sandwich expressions as in the continuous case (Green for EBM,
    # Krijnen/McDonald for ML); both solve T S T' = V(ETA|x) exactly, so
    # the sample covariance matrix of the transformed scores matches the
    # model-implied V(ETA|x) exactly. The transformation is applied to the
    # deviations from the (per-case) latent means E(ETA|x_i), so that
    # under conditional.x the total (marginal) covariance of the
    # transformed scores matches the unconditional V(ETA). The dummy ov.y
    # columns (if any) are left untouched.
    tmat_g <- NULL
    if (transform && nfac > 0L) {
      reg_idx <- seq_len(nfac)
      dc <- fs[[g]][, reg_idx, drop = FALSE] - eetax[[g]]
      ok_idx <- which(stats::complete.cases(dc))
      if (length(ok_idx) <= nfac) {
        lav_msg_warn(gettext(
          "transform = TRUE: not enough complete factor scores to compute
          their empirical covariance matrix; returning the original
          (untransformed) factor scores."))
      } else {
        fs_cov <- cov(dc[ok_idx, , drop = FALSE])
        if (ml) {
          # Bartlett/ML: Krijnen/McDonald determinacy form, with the
          # empirical inverse score covariance in the role of
          # Lambda' Sigma.inv Lambda
          tmat_g <- lav_predict_tmat_det_cov(fs_cov = fs_cov,
                                             veta = vetax[[g]])
        } else {
          # EBM/regression: Green form, with the empirical score
          # covariance in the role of V(ETA) Lambda' Sigma.inv Lambda V(ETA)
          tmat_g <- lav_predict_tmat_green_cov(fs_cov = fs_cov,
                                               veta = vetax[[g]])
        }
        fs[[g]][, reg_idx] <- dc %*% t(tmat_g) + eetax[[g]]
      }
    }

    # expand the (per-pattern) standard errors / sampling covariances to all
    # cases. The se/acov refer to the nfac regular factors; they are placed in
    # the leading columns of an nfac2-wide structure (dummy ov.y columns left
    # as NA) so that the dummy-lv handling in lav_predict_internal() applies
    # identically to the scores and to their standard errors.
    #
    # transform: the transformed scores are T (eta_i - E(ETA|x_i)) +
    # E(ETA|x_i), a linear function of the untransformed scores, so their
    # (Laplace) sampling covariance is T acov T' (delta method)
    if (se_flag) {
      u_of_case <- match(case_key, case_key[rep_idx]) # case -> unique index
      if (!is.null(tmat_g)) {
        res_list <- lapply(res_list, function(r) {
          r$acov <- tmat_g %*% r$acov %*% t(tmat_g)
          tmp_d <- diag(r$acov)
          tmp_d[tmp_d < 0] <- as.numeric(NA)
          r$se <- sqrt(tmp_d)
          r
        })
      }
      se_rep <- do.call(rbind, lapply(res_list, "[[", "se")) # n_unique x nfac
      se_g <- matrix(as.numeric(NA), n, nfac2)
      se_g[, seq_len(nfac)] <- se_rep[u_of_case, , drop = FALSE]
      se_1[[g]] <- se_g
      if (acov_flag) {
        acov_rep <- lapply(res_list, "[[", "acov") # list: nfac x nfac
        acov_1[[g]] <- lapply(u_of_case, function(u) {
          m <- matrix(as.numeric(NA), nfac2, nfac2)
          m[seq_len(nfac), seq_len(nfac)] <- acov_rep[[u]]
          m
        })
      }
    }
  }

  if (se_flag) {
    attr(fs, "se") <- se_1
    if (acov_flag) {
      attr(fs, "acov") <- acov_1
    }
  }

  fs
}

# predicted value for response y*_i, conditional on the predicted latent
# variable scores
# `measurement part':
#     y*_i = nu + lambda eta_i + K x_i + epsilon_i
#
#    where eta_i = latent variable value for i (either given or from predict)
#
# Two types: 1) nrow(eta) = nrow(X) (factor scores)
#            2) nrow(eta) = 1L (given values)
#
# in both cases, we return [nobs x nvar] matrix per group
lav_predict_yhat <- function(lavobject = NULL, # for convience
                             # sub objects
                             lavmodel = NULL, lavdata = NULL,
                             lavsamplestats = NULL,
                             lavimplied = NULL,
                             # new data
                             data_obs = NULL, exo = NULL,
                             # eta values
                             eta = NULL,
                             # options
                             method = "EBM",
                             duplicate = FALSE,
                             optim_method = "bfgs",
                             fsm = FALSE,
                             resid_flag = FALSE,
                             local_independence = FALSE,
                             delta = TRUE) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
    lavimplied <- lavobject@implied
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats), !is.null(lavimplied)
    )
  }

  # new data?
  if (is.null(data_obs)) {
    data_obs <- lavdata@X
  }
  if (is.null(exo)) {
    exo <- lavdata@eXo
  }

  # do we get values for eta? If not, use `predict' to get plausible values
  if (is.null(eta)) {
    eta <- lav_predict_eta(
      lavobject = NULL, lavmodel = lavmodel,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied,
      data_obs = data_obs, exo = exo, method = method,
      optim_method = optim_method, fsm = fsm,
      local_independence = local_independence
    )
    fsm_1 <- attr(eta, "fsm")
  } else {
    # user-specified values: a matrix or a vector is converted to a list
    # (one matrix per group); lav_predict_internal() has already done this
    # (using the case indices of newdata, if needed)
    eta <- lav_predict_eta_user(eta = eta, case_idx = lavdata@case.idx)
  }

  # ov.x dummies (conditional.x = FALSE): the factor scores do not contain
  # the dummy lv's of the exogenous covariates; add the observed values;
  # user-specified values (eta) do not contain the dummy lv's of the
  # endogenous observed variables either (see lav_predict_yhat_endo())
  # (two-level models: see lav_predict_yhat_2l())
  nobs <- vapply(data_obs, NROW, integer(1L))
  yhat_2l_flag <- lavdata@nlevels > 1L &&
    (lavmodel@conditional.x || all(vapply(eta, NROW, integer(1L)) == nobs))
  for (g in seq_len(lavdata@ngroups)) {
    x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[g]]
    if (length(c(x_lv_idx, lavmodel@ov.y.dummy.lv.idx[[g]])) == 0L ||
          !is.matrix(eta[[g]]) || yhat_2l_flag) next
    mm_idx_g <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    nlv <- ncol(lavmodel@GLIST[mm_idx_g]$lambda)
    if (ncol(eta[[g]]) < nlv) {
      eta_full <- matrix(0, nrow(eta[[g]]), nlv)
      eta_full[, seq_len(ncol(eta[[g]]))] <- eta[[g]]
      if (length(x_lv_idx) > 0L) {
        eta_full[, x_lv_idx] <-
          data_obs[[g]][, lavmodel@ov.x.dummy.ov.idx[[g]], drop = FALSE]
      }
      eta[[g]] <- eta_full
    }
  }

  if (yhat_2l_flag) {
    # two-level (within level only)
    yhat <- lav_predict_yhat_2l(
      lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied, data_obs = data_obs, eta = eta, method = method
    )
  } else {
    yhat <- lav_model_yhat(
      lavmodel = lavmodel, glist = NULL,
      lavsamplestats = lavsamplestats, exo = exo,
      nobs = lapply(data_obs, NROW),
      eta = eta, duplicate = duplicate, delta = delta
    )
    # endogenous observed variables
    if (lavdata@nlevels == 1L) {
      yhat <- lav_predict_yhat_endo(
        yhat = yhat, lavmodel = lavmodel, lavdata = lavdata,
        lavsamplestats = lavsamplestats, data_obs = data_obs, exo = exo,
        eta = eta, delta = delta
      )
    }
  }

  # if conditional.x, paste exo
  if (lavmodel@categorical && !is.null(exo)) {
    yhat <- lapply(seq_len(lavdata@ngroups), function(g) {
      ret <- cbind(yhat[[g]], exo[[g]])
      ret
    })
  }

  # residuals? compute y - yhat
  if (resid_flag) {
    res <- lapply(seq_len(lavdata@ngroups), function(g) {
      obs <- data_obs[[g]]
      if (lavdata@nlevels > 1L) {
        # two-level: only the variables of the within level (if conditional.x:
        # without the covariates)
        w_idx <- lavdata@Lp[[g]]$ov.idx[[1]][seq_len(ncol(yhat[[g]]))]
        obs <- obs[, w_idx, drop = FALSE]
      }
      ret <- obs - yhat[[g]]
      ret
    })
  } else {
    res <- yhat
  }

  # fsm?
  if (fsm) {
    attr(res, "fsm") <- fsm_1
  }

  res
}

# squared M-distances of the rows of z (with zero means), where v is the
# covariance matrix of the columns of z (possibly singular)
lav_predict_dist2 <- function(z, v) {
  eig <- eigen(v, symmetric = TRUE)
  idx <- which(eig$values > max(eig$values, 0) * 1e-08)
  zq <- z %*% eig$vectors[, idx, drop = FALSE]
  drop(zq^2 %*% (1 / eig$values[idx]))
}

# single-level models (continuous data): the squared M-distances of the factor
# scores (type = "lv"), the predicted values (type = "yhat") or the residuals
# (type = "resid")
#
# all these quantities are a linear function of the centered data yc (the
# observed variables only, if there are missing values), so that their
# covariance matrix follows from the model-implied covariance matrix of the
# observed variables
#
# conditional.x = TRUE: everything is conditional on the covariates: both the
# means and the covariance matrix; if conditional.x = FALSE, the covariates are
# part of yc, and the distances of the factor scores are the marginal ones
lav_predict_mdist_1l <- function(lavmodel = NULL, lavdata = NULL,
                                 lavsamplestats = NULL, lavimplied = NULL,
                                 lavpta = NULL, data_obs = NULL, exo = NULL,
                                 type = "lv", method = "ML",
                                 transform = FALSE) {
  tmp <- lav_predict_eta_normal(
    lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
    lavimplied = lavimplied, lavpta = lavpta, data_obs = data_obs, exo = exo,
    transform = transform, method = method, yc_only = TRUE
  )

  lapply(seq_len(lavdata@ngroups), function(g) {
    out <- rep(as.numeric(NA), nrow(data_obs[[g]]))
    if (is.null(tmp[[g]])) { # no latent variables
      return(out)
    }
    yc <- unname(tmp[[g]]$yc)
    sigma <- unname(tmp[[g]]$sigma)
    lambda <- unname(tmp[[g]]$lambda)
    dummy_idx <- c(lavmodel@ov.y.dummy.lv.idx[[g]],
                   lavmodel@ov.x.dummy.lv.idx[[g]])

    # patterns of missing values
    mp <- tmp[[g]]$mp
    if (is.null(mp)) {
      mp <- list(npatterns = 1L, case.idx = list(seq_len(nrow(yc))),
                 pat = matrix(TRUE, 1L, ncol(yc)))
      fsm_p <- list(tmp[[g]]$fsm)
    } else {
      fsm_p <- tmp[[g]]$fsm_p
    }

    for (p in seq_len(mp$npatterns)) {
      rows <- mp$case.idx[[p]]
      o <- which(mp$pat[p, ])
      if (length(rows) == 0L || length(o) == 0L) next
      s_o <- sigma[o, o, drop = FALSE]
      la <- lambda[o, , drop = FALSE]

      # the linear transformation
      a <- unname(fsm_p[[p]])
      if (type == "lv") {
        a <- a[setdiff(seq_len(nrow(a)), dummy_idx), , drop = FALSE]
        # no score (all the indicators of a factor are missing)
        if (anyNA(a) || nrow(a) == 0L) next
      } else {
        # without the factors that have no score: zero loadings
        a[is.na(a)] <- 0
        a <- la %*% a
        if (type == "resid") {
          a <- diag(length(o)) - a
          # the residuals only have p - rank(LAMBDA) dimensions
          ndim <- length(o) - qr(la)$rank
          if (ndim == 0L) {
            out[rows] <- 0
            next
          }
          eig <- eigen(a %*% s_o %*% t(a), symmetric = TRUE)
          a <- t(eig$vectors[, seq_len(ndim), drop = FALSE]) %*% a
        }
      }
      out[rows] <- lav_predict_dist2(
        z = yc[rows, o, drop = FALSE] %*% t(a), v = a %*% s_o %*% t(a)
      )
    }
    out
  })
}

# two-level models (continuous data, conditional.x = FALSE): the squared
# M-distances of the factor scores (type = "lv", level 1 or 2), and of the
# predicted values (type = "yhat") or the residuals (type = "resid") of the
# within level
#
# all these quantities are a linear function of the estimated within component
# (level 1) or the estimated between component (level 2) of the data, i.e. the
# posterior means given all the data Y; for a posterior mean:
#
#   Var( E(w | Y) ) = Var(w) - Var(w | Y)
#
# so we need Sigma.w - Var(w_ij | Y) and Sigma.b - Var(b_j | Y), and not
# Sigma.w and Sigma.b; they depend on the cluster size, and on the pattern of
# missing values
#
# type = "resid": the between component is not part of the distance; we use
# the projection of the within component on the space that is orthogonal to the
# columns of LAMBDA; for Bartlett scores, this is the same as the distance of
# the within residuals y_w - LAMBDA fs
lav_predict_mdist_2l <- function(lavmodel = NULL, lavdata = NULL,
                                 lavsamplestats = NULL, lavimplied = NULL,
                                 lavpta = NULL, data_obs = NULL, type = "lv",
                                 method = "ML", transform = FALSE,
                                 level = 1L) {
  tmp <- lav_predict_eta_normal(
    lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
    lavimplied = lavimplied, lavpta = lavpta, data_obs = data_obs,
    level = level, transform = transform, method = method, yc_only = TRUE
  )

  lapply(seq_len(lavdata@ngroups), function(g) {
    lp <- lavdata@Lp[[g]]
    cluster_idx <- lp$cluster.idx[[2]]
    b <- lav_predict_block_idx(lavdata, g, level)
    if (is.null(tmp[[g]])) { # no latent variables
      n <- if (level == 1L) length(cluster_idx) else max(cluster_idx)
      return(rep(as.numeric(NA), n))
    }
    yc <- unname(tmp[[g]]$yc)
    la <- unname(tmp[[g]]$lambda)

    # the linear transformation (as t(a))
    if (type == "resid") {
      qr_la <- qr(la)
      ta <- qr.Q(qr_la, complete = TRUE)
      ta <- ta[, seq_len(nrow(la)) > qr_la$rank, drop = FALSE]
    } else {
      a <- unname(tmp[[g]]$fsm)
      if (type == "yhat") {
        a <- la %*% a
      } else {
        dummy_idx <- c(lavmodel@ov.y.dummy.lv.idx[[b]],
                       lavmodel@ov.x.dummy.lv.idx[[b]])
        a <- a[setdiff(seq_len(nrow(a)), dummy_idx), , drop = FALSE]
      }
      ta <- t(a)
    }
    if (ncol(ta) == 0L) {
      return(numeric(nrow(yc)))
    }
    z <- yc %*% ta

    # model-implied moments; b_j contains all the variables of level 2
    w_idx <- lp$ov.idx[[1]]
    b_idx <- lp$ov.idx[[2]]
    b_in_w <- match(b_idx, w_idx) # NA if between-only
    both <- which(!is.na(b_in_w))
    zed <- which(is.na(b_in_w))
    b_w <- lav_predict_block_idx(lavdata, g, 1L)
    sigma_w <- unname(lavimplied$cov[[b_w]])
    sigma_b <- unname(lavimplied$cov[[b_w + 1L]])
    nw <- length(w_idx)
    nb <- length(b_idx)

    # patterns of missing values
    y_na <- unname(is.na(data_obs[[g]][, w_idx, drop = FALSE]))
    z_na <- unname(is.na(data_obs[[g]][!duplicated(cluster_idx), b_idx[zed],
                                       drop = FALSE]))
    pat_label <- function(x) {
      apply(x, 1L, function(y) paste(+y, collapse = ""))
    }
    y_key <- pat_label(y_na)
    y_pat <- !y_na[!duplicated(y_key), , drop = FALSE] # observed
    y_nr <- match(y_key, unique(y_key))
    z_key <- if (length(zed) > 0L) pat_label(z_na) else rep("", nrow(z_na))

    # for each pattern: the information about b_j of a single case, and the
    # regression of the within component on the observed variables
    npat <- nrow(y_pat)
    info_p <- jmat_p <- rcov_p <- vector("list", npat)
    for (p in seq_len(npat)) {
      o <- which(y_pat[p, ])
      info_p[[p]] <- matrix(0, nw, nw)
      jmat_p[[p]] <- matrix(0, nw, nw)
      if (length(o) > 0L) {
        s_inv <- lav_predict_solve(sigma_w[o, o, drop = FALSE])
        info_p[[p]][o, o] <- s_inv
        jmat_p[[p]][, o] <- sigma_w[, o, drop = FALSE] %*% s_inv
      }
      # Var(w_ij | observed part of w_ij)
      rcov_p[[p]] <- sigma_w - jmat_p[[p]] %*% sigma_w
    }

    # number of cases for each pattern, per cluster; if there are sampling
    # weights (level 1): effective cluster sizes, as in the E-step
    ncase <- matrix(0, nrow(z_na), npat)
    if (npat == 1L) {
      size <- if (is.null(lp$unit_weights)) {
        lp$cluster.size[[2]]
      } else {
        lp$cluster_size_eff
      }
      ncase[, 1L] <- size
    } else {
      ncase[] <- table(factor(cluster_idx, levels = seq_len(nrow(z_na))),
                       factor(y_nr, levels = seq_len(npat)))
    }

    # clusters with the same configuration have the same Var(b_j | Y)
    c_key <- paste(z_key, apply(ncase, 1L, paste, collapse = "_"))
    c_nr <- match(c_key, unique(c_key))
    out <- numeric(nrow(z))
    for (k in unique(c_nr)) {
      j <- match(k, c_nr)
      # Var(b_j | observed between-only variables)
      v <- sigma_b
      zo <- zed[!z_na[j, ]]
      if (length(zo) > 0L) {
        v <- v - v[, zo, drop = FALSE] %*%
          lav_predict_solve(v[zo, zo, drop = FALSE]) %*% v[zo, , drop = FALSE]
      }
      # Var(b_j | Y)
      if (length(both) > 0L) {
        info <- matrix(0, nw, nw)
        for (p in which(ncase[j, ] > 0)) {
          info <- info + ncase[j, p] * info_p[[p]]
        }
        info_b <- matrix(0, nb, nb)
        info_b[both, both] <- info[b_in_w[both], b_in_w[both]]
        v <- v %*% solve(diag(nb) + info_b %*% v)
        v <- (v + t(v)) / 2
      }

      if (level == 2L) {
        rows <- which(c_nr == k)
        out[rows] <- lav_predict_dist2(
          z = z[rows, , drop = FALSE], v = t(ta) %*% (sigma_b - v) %*% ta
        )
      } else {
        v_w <- matrix(0, nw, nw)
        v_w[b_in_w[both], b_in_w[both]] <- v[both, both]
        rows_k <- which(c_nr[cluster_idx] == k)
        for (p in unique(y_nr[rows_k])) {
          rows <- rows_k[y_nr[rows_k] == p]
          # Var(w_ij | Y)
          post <- rcov_p[[p]] + jmat_p[[p]] %*% v_w %*% t(jmat_p[[p]])
          out[rows] <- lav_predict_dist2(
            z = z[rows, , drop = FALSE], v = t(ta) %*% (sigma_w - post) %*% ta
          )
        }
      }
    }
    out
  })
}

# the names of the columns of yhat (and of the residuals) for group g
lav_predict_yhat_names <- function(lavdata = NULL, lavpta = NULL, g = 1L,
                                   nvar = 0L) {
  if (lavdata@nlevels > 1L) {
    # two-level: the variables of the within level (if conditional.x:
    # without the covariates)
    lavdata@ov.names.l[[g]][[1]][seq_len(nvar)]
  } else if (nvar == length(lavpta$vnames$ov[[g]])) {
    lavpta$vnames$ov[[g]]
  } else {
    # conditional.x: the columns only cover the non-exogenous ov's
    lavpta$vnames$ov.nox[[g]]
  }
}

# the predicted values of the endogenous observed variables (a single block):
# ALPHA + BETA eta + GAMMA x, where eta contains the values of the (regular)
# latent variables, and the observed values of the other observed variables
#
# - eta: a matrix with a column for each latent variable, including the dummy
#   lv's; NA if the value of an endogenous observed variable is unknown; it is
#   then replaced by its own predicted value
# - y_lv_idx: the dummy lv's of the endogenous observed variables
lav_predict_endo_values <- function(mlist = NULL, alpha = NULL, eta = NULL,
                                    exo = NULL, y_lv_idx = integer(0L)) {
  eta <- unname(eta)
  pred <- matrix(alpha, nrow(eta), ncol(eta), byrow = TRUE)
  if (!is.null(mlist$gamma) && !is.null(exo)) {
    pred <- pred + tcrossprod(unname(exo), unname(mlist$gamma))
  }
  if (!is.null(mlist$beta)) {
    beta <- unname(mlist$beta)
    na_mat <- is.na(eta[, y_lv_idx, drop = FALSE])
    key <- apply(na_mat, 1L, function(x) paste(+x, collapse = ""))
    for (k in unique(key)) {
      rows <- which(key == k)
      m_idx <- y_lv_idx[na_mat[rows[1L], ]]
      eta_k <- eta[rows, , drop = FALSE]
      if (length(m_idx) > 0L) {
        eta_k[, m_idx] <- 0
        tmp <- pred[rows, m_idx, drop = FALSE] +
          tcrossprod(eta_k, beta[m_idx, , drop = FALSE])
        ib <- diag(length(m_idx)) - beta[m_idx, m_idx, drop = FALSE]
        eta_k[, m_idx] <- tmp %*% t(solve(ib))
      }
      pred[rows, ] <- pred[rows, , drop = FALSE] + tcrossprod(eta_k, beta)
    }
  }
  pred[, y_lv_idx, drop = FALSE]
}

# single-level models: replace the columns of the endogenous observed variables
# in yhat (a list with a matrix per group) by their predicted values, given the
# latent variables (eta) AND the observed values of their predictors (for
# example, w and x in 'y ~ f + w + x'); an ordered predictor is unknown (we need
# its latent response)
#
# if there are no (regular) latent variables, yhat contains the observed values
lav_predict_yhat_endo <- function(yhat = NULL, lavmodel = NULL, lavdata = NULL,
                                  lavsamplestats = NULL, data_obs = NULL,
                                  exo = NULL, eta = NULL, delta = TRUE) {
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)

  for (g in seq_len(lavdata@ngroups)) {
    y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[g]]
    y_ov_idx <- lavmodel@ov.y.dummy.ov.idx[[g]]
    x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[g]]
    x_ov_idx <- lavmodel@ov.x.dummy.ov.idx[[g]]
    n <- nrow(data_obs[[g]])
    # the rows do not correspond to the cases (eta is a grid of values)?
    if (length(y_lv_idx) == 0L || nrow(yhat[[g]]) != n) next

    mlist <- lavmodel@GLIST[mm_idx[[g]]]
    nlv <- ncol(mlist$lambda)
    reg_idx <- setdiff(seq_len(nlv), c(y_lv_idx, x_lv_idx))
    y_obs <- unname(data_obs[[g]][, y_ov_idx, drop = FALSE])
    if (length(reg_idx) == 0L) {
      yhat[[g]][, y_ov_idx] <- y_obs
      next
    }

    eta_g <- matrix(0, n, nlv)
    eta_reg <- eta[[g]][, reg_idx, drop = FALSE]
    if (nrow(eta_reg) == 1L) {
      eta_reg <- eta_reg[rep(1L, n), , drop = FALSE]
    }
    eta_g[, reg_idx] <- eta_reg
    eta_g[, x_lv_idx] <- data_obs[[g]][, x_ov_idx]
    var_type <- lavdata@ov$type[match(lavdata@ov.names[[g]],
                                      lavdata@ov$name)]
    y_obs[, var_type[y_ov_idx] == "ordered"] <- NA
    eta_g[, y_lv_idx] <- y_obs

    alpha <- lav_lisrel_alpha0(
      mlist = mlist, sample_mean = lavsamplestats@mean[[g]],
      ov_y_dummy_ov_idx = y_ov_idx, ov_x_dummy_ov_idx = x_ov_idx,
      ov_y_dummy_lv_idx = y_lv_idx, ov_x_dummy_lv_idx = x_lv_idx
    )
    pred <- lav_predict_endo_values(
      mlist = mlist, alpha = alpha, eta = eta_g, exo = exo[[g]],
      y_lv_idx = y_lv_idx
    )
    if (delta && !is.null(mlist$delta)) {
      pred <- pred * rep(mlist$delta[y_ov_idx, 1L], each = n)
    }
    yhat[[g]][, y_ov_idx] <- pred
  }

  yhat
}

# two-level models: the predicted values of the within-level variables, given
# the within-level latent variables (eta) and the within-level covariates:
# - indicators: NU + LAMBDA eta
# - endogenous observed variables: see lav_predict_endo_values(); the within
#   components of their predictors are used
lav_predict_yhat_2l <- function(lavmodel = NULL, lavdata = NULL,
                                lavsamplestats = NULL, lavimplied = NULL,
                                data_obs = NULL, eta = NULL, method = "EBM") {
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)

  # user-specified eta: may not include the dummy lv's; their values are the
  # within components of the observed variables
  nlv <- vapply(seq_len(lavdata@ngroups), function(g) {
    b <- lav_predict_block_idx(lavdata, g, level = 1L)
    ncol(lavmodel@GLIST[mm_idx[[b]]]$lambda)
  }, integer(1L))
  eta_all <- NULL
  if (any(vapply(eta, ncol, integer(1L)) < nlv)) {
    eta_all <- lav_predict_eta(
      lavmodel = lavmodel, lavdata = lavdata,
      lavsamplestats = lavsamplestats, lavimplied = lavimplied,
      data_obs = data_obs, method = method, level = 1L
    )
  }

  lapply(seq_len(lavdata@ngroups), function(g) {
    b <- lav_predict_block_idx(lavdata, g, level = 1L)
    mlist <- lavmodel@GLIST[mm_idx[[b]]]
    ny <- nrow(mlist$lambda)
    nfac <- ncol(mlist$lambda)
    n <- nrow(data_obs[[g]])
    y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
    dummy_idx <- c(y_lv_idx, lavmodel@ov.x.dummy.lv.idx[[b]])
    reg_idx <- setdiff(seq_len(nfac), dummy_idx)

    # user-specified eta: may be a single row, without the dummy lv's
    eta_g <- eta[[g]]
    if (nrow(eta_g) == 1L) {
      eta_g <- eta_g[rep(1L, n), , drop = FALSE]
    }
    if (nrow(eta_g) != n) {
      lav_msg_stop(gettextf(
        "eta has %1$s rows, but the number of cases is %2$s.",
        nrow(eta_g), n))
    }
    if (ncol(eta_g) < nfac) {
      eta_full <- eta_all[[g]]
      eta_full[, reg_idx] <- eta_g
      eta_g <- eta_full
    }

    # replace the dummy lv's by their predicted values
    if (length(y_lv_idx) > 0L && length(reg_idx) > 0L) {
      # the variables of this level are ordered as (y, x)
      data_w <- data_obs[[g]][, lavdata@Lp[[g]]$ov.idx[[1]], drop = FALSE]
      eta_g[, y_lv_idx] <- lav_predict_endo_values(
        mlist = mlist, alpha = mlist$alpha, eta = eta_g,
        exo = if (!is.null(mlist$gamma)) {
          data_w[, -seq_len(ny), drop = FALSE]
        },
        y_lv_idx = y_lv_idx
      )
    }

    tcrossprod(eta_g, mlist$lambda) + rep(drop(mlist$nu), each = n)
  })
}

# user-specified values for the latent variables (the eta= argument):
# return a list with a matrix per group
#
# - a list is returned as is (one element per group)
# - a vector is a single row: the same values are used for all the cases
# - a matrix has either a single row, or a row for every case that is used
#   in the analysis (so after listwise deletion), in the order of the rows
#   of the data; case_idx contains (per group) the row numbers of these
#   cases in the (original) data; they are converted to positions among the
#   used cases, as rows may have been removed (issue #667)
lav_predict_eta_user <- function(eta = NULL, case_idx = NULL) {
  ngroups <- length(case_idx)
  if (is.list(eta) && !is.data.frame(eta)) {
    if (length(eta) != ngroups) {
      lav_msg_stop(gettextf(
        "eta is a list with %1$s elements, but the number of groups is %2$s.",
        length(eta), ngroups))
    }
    return(eta)
  }
  if (is.data.frame(eta)) {
    eta <- as.matrix(eta)
  }
  if (!is.numeric(eta)) {
    lav_msg_stop(gettext(
      "eta must be a numeric matrix, a numeric vector, or a list with a
      matrix per group."))
  }
  if (!is.matrix(eta)) {
    eta <- matrix(eta, nrow = 1L)
  }

  all_idx <- sort(unlist(case_idx))
  ntotal <- length(all_idx)
  if (nrow(eta) == 1L) {
    eta <- eta[rep(1L, ntotal), , drop = FALSE]
  } else if (nrow(eta) != ntotal) {
    lav_msg_stop(gettextf(
      "eta has %1$s rows, but the number of rows must be 1, or the number
      of cases that are used in the analysis (%2$s).", nrow(eta), ntotal))
  }

  lapply(case_idx, function(idx) eta[match(idx, all_idx), , drop = FALSE])
}

# conditional density y -- assuming independence!!
# f(y_i | eta_i, x_i) for EACH item
#
lav_predict_fy <- function(lavobject = NULL, # for convience
                           # sub objects
                           lavmodel = NULL, lavdata = NULL,
                           lavsamplestats = NULL,
                           lavimplied = NULL,
                           # new data
                           data_obs = NULL, exo = NULL,
                           # eta values
                           eta = NULL,
                           # options
                           method = "EBM",
                           log_1 = FALSE,
                           optim_method = "bfgs",
                           local_independence = FALSE) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
    lavimplied <- lavobject@implied
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats), !is.null(lavimplied)
    )
  }

  # new data?
  if (is.null(data_obs)) {
    data_obs <- lavdata@X
  }
  if (is.null(exo)) {
    exo <- lavdata@eXo
  }

  # we need the YHATs (per group)
  yhat <- lav_predict_yhat(
    lavobject = NULL, lavmodel = lavmodel,
    lavdata = lavdata, lavsamplestats = lavsamplestats,
    lavimplied = lavimplied,
    data_obs = data_obs, exo = exo, eta = eta, method = method,
    duplicate = FALSE, optim_method = optim_method,
    local_independence = local_independence,
    delta = FALSE # raw scale, matching the raw thresholds and THETA
  )

  mm_theta <- lav_model_theta(lavmodel = lavmodel)

  # RAW thresholds per group (interleaved with zeros for the numeric
  # variables): yhat is the full linear predictor NU + LAMBDA eta_i, so the
  # model-implied thresholds of lav_model_th() (which already absorb
  # NU + LAMBDA (I-B)^-1 ALPHA) would remove the mean structure twice (see
  # also lav_predict_eta_ebm_ml())
  th <- lapply(seq_len(lavdata@ngroups), function(g) {
    mm_idx <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    tau_g <- lavmodel@GLIST[mm_idx]$tau
    th_idx_g <- lavmodel@th.idx[[g]]
    th_g <- numeric(length(th_idx_g))
    if (!is.null(tau_g)) {
      th_g[th_idx_g > 0L] <- tau_g[, 1L]
    }
    th_g
  })

  # link: the 'link' option is only resolved for estimator = "MML"; for all
  # other estimators, the model for the ordered variables is a probit model
  # (the option value may still be "default", or "logit" after a warning)
  link <- "probit"
  if (lavmodel@link == "logit" && lavmodel@estimator == "MML") {
    link <- "logit"
  }

  fy <- vector("list", length = lavdata@ngroups)
  for (g in seq_len(lavdata@ngroups)) {
    fy[[g]] <- lav_predict_fy_internal(
      x = data_obs[[g]], yhat = yhat[[g]],
      th = th[[g]], mm_theta = mm_theta[[g]],
      num_idx = lavmodel@num.idx[[g]],
      th_idx = lavmodel@th.idx[[g]],
      link = link, log_1 = log_1
    )
  }

  fy
}


# single group, internal function
lav_predict_fy_internal <- function(x = NULL, yhat = NULL,
                                    th = NULL, mm_theta = NULL,
                                    num_idx = NULL, th_idx = NULL,
                                    link = NULL, log_1 = FALSE) {
  # shortcuts
  theta_var <- diag(mm_theta)

  # check size yhat (either 1L or Nobs rows)
  if (!(nrow(yhat) == 1L || nrow(yhat) == nrow(x))) {
    lav_msg_stop(gettext("nrow(yhat[[g]]) not 1L and not nrow(X))"))
  }

  fy_group <- matrix(0, nrow(x), ncol(x))
  # if(NORMAL) {
  #    if(nrow(yhat) == nrow(X)) {
  #        tmp <- (X - yhat)^2
  #    } else {
  #        tmp <- sweep(X, MARGIN=2, STATS=yhat, FUN="-")^2
  #    }
  #    tmp1 <- sweep(tmp, MARGIN=2, theta.var, "/")
  #    tmp2 <- exp( -0.5 * tmp1 )
  #    tmp3 <- sweep(tmp2, MARGIN=2, sqrt(2*pi*theta.var), "/")
  #    if(log.) {
  #        FY.group <- log(tmp3)
  #    } else {
  #        FY.group <- tmp3
  #    }
  # } else {
  # mixed items

  ord_idx <- unique(th_idx[th_idx > 0L])

  # first, NUMERIC variables
  if (length(num_idx) > 0L) {
    for (v in num_idx) {
      fy_group[, v] <- dnorm(x[, v],
        # yhat may change or not per case
        mean = yhat[, v],
        sd   = sqrt(theta_var[v]),
        log  = log_1
      )
    }
  }

  # second, ORDERED variables
  for (v in ord_idx) {
    th_y <- th[th_idx == v]
    th_y_1 <- c(-Inf, th_y, Inf)
    ncat <- length(th_y) + 1L
    fy <- numeric(ncat)
    theta_v <- sqrt(theta_var[v])
    yhat_v <- yhat[, v]

    # two cases: yhat.v is a scalar, or has length = nobs
    fy <- matrix(0, nrow = length(yhat_v), ncol = ncat)

    # for each category
    for (k in seq_len(ncat)) {
      if (link == "probit") {
        fy[, k] <- pnorm((th_y_1[k + 1] - yhat_v) / theta_v) -
          pnorm((th_y_1[k] - yhat_v) / theta_v)
      } else if (link == "logit") {
        fy[, k] <- plogis((th_y_1[k + 1] - yhat_v) / theta_v) -
          plogis((th_y_1[k] - yhat_v) / theta_v)
      } else {
        lav_msg_stop(gettext("link must be probit or logit"))
      }
    }

    # underflow
    idx <- which(fy < .Machine$double.eps)
    if (length(idx) > 0L) {
      fy[idx] <- .Machine$double.eps
    }

    # log?
    if (log_1) {
      fy <- log(fy)
    }

    # case-wise expansion/selection
    if (length(yhat_v) == 1L) {
      # expand category probabilities for all observations
      fy_group[, v] <- fy[1L, x[, v]]
    } else {
      # select correct category probability per observation
      fy_group[, v] <- fy[cbind(seq_len(nrow(fy)), x[, v])]
    }
  } # ord

  fy_group
}



# conditional density y -- assuming independence!!
# f(y_i | eta_i, x_i)
#
# but for a SINGLE observation y_i (and x_i), for given values of eta_i
#
lav_predict_fy_eta_i <- function(lavmodel = NULL, lavdata = NULL,
                                 lavsamplestats = NULL,
                                 y_i = NULL, x_i = NULL,
                                 eta_i = NULL, theta_sd = NULL, g = 1L,
                                 th = NULL, th_idx = NULL, log = TRUE,
                                 mlist = NULL, theta_blocks = NULL,
                                 spec_i = NULL, x = NULL) {
  # spec_i: if not NULL, the linear predictor is spec_i$offset + spec_i$lambda
  # x, where x contains the values of the regular latent variables only (see
  # lav_predict_cat_specs())
  # theta_blocks: if not NULL, the blocks of indicators with residual
  # covariances (see lav_predict_theta_blocks()); the joint density of each
  # block replaces the univariate densities of its items
  # model matrices for this group; loop-invariant, so callers in a tight loop
  # may pass a precomputed 'mlist' to avoid rebuilding it on every call
  if (is.null(mlist)) {
    mm_in_group <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    mlist <- lavmodel@GLIST[mm_in_group]
  }

  # linear predictor for all items
  yhat <- if (!is.null(spec_i)) {
    theta_sd <- spec_i$theta_sd
    theta_blocks <- spec_i$blocks
    spec_i$offset + as.numeric(spec_i$lambda %*% x)
  } else {
    lav_lisrel_eyetax(
      mlist = mlist,
      exo = x_i,
      eta = eta_i,
      sample_mean = lavsamplestats@mean[[g]],
      ov_y_dummy_ov_idx = lavmodel@ov.y.dummy.ov.idx[[g]],
      ov_x_dummy_ov_idx = lavmodel@ov.x.dummy.ov.idx[[g]],
      ov_y_dummy_lv_idx = lavmodel@ov.y.dummy.lv.idx[[g]],
      ov_x_dummy_lv_idx = lavmodel@ov.x.dummy.lv.idx[[g]],
      delta = FALSE
    )
  }

  # P(y_i | eta_i, x_i) for all items
  if (all(lavdata@ov$type == "numeric")) {
    # NORMAL case
    fy <- dnorm(y_i, mean = yhat, sd = theta_sd, log = log)
  } else {
    nvar_g <- lavmodel@nvar[g]
    var_type <- lavdata@ov$type[seq_len(nvar_g)]
    fy <- numeric(nvar_g)

    # numeric variables: vectorised normal density
    num_idx <- which(var_type == "numeric")
    if (length(num_idx) > 0L) {
      fy[num_idx] <- dnorm(y_i[num_idx],
        mean = yhat[num_idx], sd = theta_sd[num_idx], log = log
      )
    }

    # ordered variables: P(y = k) = Phi((tau_k - yhat)/sd) -
    # Phi((tau_{k-1} - yhat)/sd), with tau_0 = -Inf and tau_{ncat} = +Inf.
    # Computed for all ordered items at once (two vectorised pnorm calls
    # instead of a per-item loop with two scalar pnorm calls each).
    ord_idx <- which(var_type == "ordered")
    if (length(ord_idx) > 0L) {
      # missing responses -> NA density
      na_mask <- is.na(y_i[ord_idx])
      if (any(na_mask)) {
        fy[ord_idx[na_mask]] <- as.numeric(NA)
      }
      obs <- ord_idx[!na_mask]
      if (length(obs) > 0L) {
        k <- y_i[obs] # observed category (1-based)
        # number of categories per variable, and the 0-based offset of each
        # variable's thresholds within 'th' (match() locates the first
        # threshold, which is robust to placeholder entries for the
        # numeric variables, i.e. th.idx == 0)
        ncat <- tabulate(th_idx, nbins = nvar_g)[obs] + 1L
        th_off <- match(obs, th_idx) - 1L

        # upper threshold tau_k (Inf for the top category)
        upper <- th[th_off + k]
        upper[k == ncat] <- Inf
        # lower threshold tau_{k-1} (-Inf for the first category)
        lower <- rep(-Inf, length(obs))
        nz <- k > 1L
        lower[nz] <- th[th_off[nz] + k[nz] - 1L]

        sd_obs <- theta_sd[obs]
        yhat_obs <- yhat[obs]
        if (log) {
          # no floor at .Machine$double.eps: the objective would be flat in
          # eta (see lav_predict_log_prob_interval())
          fy[obs] <- lav_predict_log_prob_interval(
            zl = (lower - yhat_obs) / sd_obs, zu = (upper - yhat_obs) / sd_obs
          )
        } else {
          prob <- pnorm((upper - yhat_obs) / sd_obs) -
            pnorm((lower - yhat_obs) / sd_obs)
          prob[prob < .Machine$double.eps] <- .Machine$double.eps
          fy[obs] <- prob
        }
      }
    }

    # guard against unexpected variable types
    bad_idx <- which(!var_type %in% c("numeric", "ordered"))
    if (length(bad_idx) > 0L) {
      v <- bad_idx[1L]
      lav_msg_stop(gettextf("unknown type: `%1$s' for variable: %2$s",
        lavdata@ov$type[v], lavdata@ov$name[v])
      )
    }
  }

  # blocks of indicators with residual covariances: the (log) joint density
  # of the block is stored in the first (observed) item of the block, and
  # zero (log) or one (no log) in the remaining items
  if (length(theta_blocks) > 0L) {
    yhat <- as.numeric(yhat)
    y_i <- as.numeric(y_i)
    for (b in theta_blocks) {
      obs <- !is.na(y_i[b$idx])
      if (sum(obs) < 2L) {
        next # zero or one observed item: univariate density is exact
      }
      if (all(obs)) {
        block <- b
      } else {
        # marginal density of the observed items of this block
        block <- lav_predict_theta_block_prep(
          theta = b$theta[obs, obs, drop = FALSE],
          idx = b$idx[obs], ord = b$ord[obs]
        )
      }
      logp <- lav_predict_theta_block_logp(
        block = block, y = y_i[block$idx], yhat = yhat[block$idx],
        th = th, th_idx = th_idx
      )
      fy[block$idx] <- if (log) 0 else 1
      fy[block$idx[1L]] <- if (log) logp else exp(logp)
    }
  }

  fy
}

# the blocks of indicators that are connected by residual covariances (the
# connected components of the non-zero pattern of THETA), excluding the
# indices in 'exclude' (the ov.x dummies). Only blocks with two or more
# items are returned; NULL if THETA is diagonal (conditional independence).
# Each block contains the ingredients that do not depend on eta (see
# lav_predict_theta_block_prep()).
lav_predict_theta_blocks <- function(theta = NULL, var_type = NULL,
                                     exclude = integer(0L)) {
  nvar <- nrow(theta)
  adj <- theta != 0
  diag(adj) <- FALSE
  adj[exclude, ] <- FALSE
  adj[, exclude] <- FALSE
  if (!any(adj)) {
    return(NULL)
  }

  # connected components (breadth-first search)
  comp <- integer(nvar)
  ncomp <- 0L
  for (i in seq_len(nvar)) {
    if (comp[i] > 0L) next
    ncomp <- ncomp + 1L
    todo <- i
    while (length(todo) > 0L) {
      j <- todo[1L]
      todo <- todo[-1L]
      if (comp[j] == 0L) {
        comp[j] <- ncomp
        todo <- c(todo, which(adj[j, ] & comp == 0L))
      }
    }
  }
  comp_size <- tabulate(comp, nbins = ncomp)

  out <- lapply(which(comp_size > 1L), function(k) {
    idx <- which(comp == k)
    theta_k <- theta[idx, idx, drop = FALSE]
    # the joint density requires a positive definite THETA block
    if (inherits(try(chol(theta_k), silent = TRUE), "try-error")) {
      return(NULL)
    }
    lav_predict_theta_block_prep(
      theta = theta_k, idx = idx, ord = var_type[idx] == "ordered"
    )
  })
  if (any(vapply(out, is.null, logical(1L)))) {
    lav_msg_warn(gettext(
      "The (residual) variance matrix THETA is not positive definite; for
      the indicators involved, the factor scores ignore the residual
      covariances (and assume conditional independence)."))
    out <- out[!vapply(out, is.null, logical(1L))]
  }
  if (length(out) == 0L) {
    return(NULL)
  }

  out
}

# the parts of the joint density of a block of items that do not depend on
# eta: y_c (numeric items) is normal, with covariance theta_cc; given y_c, the
# latent responses y*_o of the ordered items are normal with mean
# yhat_o + b_oc (y_c - yhat_c) and covariance s_oo = theta_oo - b_oc theta_co,
# where b_oc = theta_oc theta_cc^{-1}
lav_predict_theta_block_prep <- function(theta = NULL, idx = NULL,
                                         ord = NULL) {
  c_idx <- which(!ord)
  o_idx <- which(ord)
  out <- list(idx = idx, ord = ord, theta = theta,
              c_idx = c_idx, o_idx = o_idx)

  if (length(c_idx) > 0L) {
    theta_cc <- theta[c_idx, c_idx, drop = FALSE]
    out$chol_cc <- chol(theta_cc)
    if (length(o_idx) > 0L) {
      b_oc <- theta[o_idx, c_idx, drop = FALSE] %*% chol2inv(out$chol_cc)
      out$b_oc <- b_oc
      s_oo <- theta[o_idx, o_idx, drop = FALSE] -
        b_oc %*% theta[c_idx, o_idx, drop = FALSE]
    }
  } else {
    s_oo <- theta
  }

  if (length(o_idx) > 0L) {
    out$s_oo <- s_oo
    out$sd_oo <- sqrt(diag(s_oo))
    if (length(o_idx) == 2L) {
      out$rho <- s_oo[1L, 2L] / prod(out$sd_oo)
    } else if (length(o_idx) > 2L) {
      out$l_oo <- t(chol(s_oo))
      out$ghk_u <- lav_predict_ghk_points(ndim = length(o_idx) - 1L)
    }
  }

  out
}

# log of the joint density of the items in a block, given the linear
# predictor yhat (for these items)
lav_predict_theta_block_logp <- function(block = NULL, y = NULL, yhat = NULL,
                                         th = NULL, th_idx = NULL) {
  c_idx <- block$c_idx
  o_idx <- block$o_idx
  logp <- 0

  # numeric items: multivariate normal density
  m_o <- yhat[o_idx]
  if (length(c_idx) > 0L) {
    res_c <- y[c_idx] - yhat[c_idx]
    z <- backsolve(block$chol_cc, res_c, transpose = TRUE)
    logp <- -0.5 * sum(z * z) - sum(log(diag(block$chol_cc))) -
      0.5 * length(c_idx) * log(2 * pi)
    if (length(o_idx) > 0L) {
      m_o <- m_o + as.numeric(block$b_oc %*% res_c)
    }
  }

  # ordered items: probability of the rectangle [lower, upper] for y*_o
  if (length(o_idx) > 0L) {
    bounds <- lav_predict_ord_bounds(
      y = y[o_idx], var_idx = block$idx[o_idx], th = th, th_idx = th_idx
    )
    if (length(o_idx) == 1L) {
      return(logp + lav_predict_log_prob_interval(
        zl = (bounds$lower - m_o) / block$sd_oo,
        zu = (bounds$upper - m_o) / block$sd_oo
      ))
    } else if (length(o_idx) == 2L) {
      zl <- (bounds$lower - m_o) / block$sd_oo
      zu <- (bounds$upper - m_o) / block$sd_oo
      prob <- pbinorm(
        upper_x = zu[1L], upper_y = zu[2L],
        lower_x = zl[1L], lower_y = zl[2L], rho = block$rho
      )
      if (!is.finite(prob) || prob < sqrt(.Machine$double.eps)) {
        # small probability: the difference of the four cdf values has lost
        # its accuracy if the rectangle is in an upper tail; reflect these
        # variables (z -> -z), so that only lower tails are needed
        flip <- zl > 0
        sgn <- 1 - 2 * flip
        a <- ifelse(flip, -zu, zl)
        b <- ifelse(flip, -zl, zu)
        prob <- pbinorm(
          upper_x = b[1L], upper_y = b[2L],
          lower_x = a[1L], lower_y = a[2L], rho = block$rho * prod(sgn)
        )
        if (!is.finite(prob) || prob < .Machine$double.xmin) {
          prob <- .Machine$double.xmin
        }
      }
      return(logp + log(prob))
    } else {
      prob <- lav_predict_ghk_prob(
        lower = bounds$lower - m_o, upper = bounds$upper - m_o,
        l_chol = block$l_oo, u = block$ghk_u
      )
    }
    if (!is.finite(prob) || prob < .Machine$double.eps) {
      prob <- .Machine$double.eps
    }
    logp <- logp + log(prob)
  }

  logp
}

# log(pnorm(zu) - pnorm(zl)), elementwise, for zl < zu. If the probability is
# small, the difference is computed in the lower tail (after a reflection, if
# zl > 0) and on the log scale, so that the result is still accurate (and not
# constant) far in the tails: with a floor (at .Machine$double.eps) on the
# probability, the objective of lav_predict_eta_ebm_ml() is flat in eta if
# the starting values are far from the data, and the optimizer does not
# move. For probabilities above sqrt(.Machine$double.eps), the result is the
# plain log of the difference (as before).
lav_predict_log_prob_interval <- function(zl = NULL, zu = NULL) {
  prob <- pnorm(zu) - pnorm(zl)
  small_idx <- which(!(prob >= sqrt(.Machine$double.eps)))
  if (length(small_idx) == 0L) {
    return(log(prob))
  }
  out <- prob
  out[-small_idx] <- log(prob[-small_idx])

  a <- zl[small_idx]
  b <- zu[small_idx]
  flip <- which(a > 0)
  if (length(flip) > 0L) {
    tmp <- a[flip]
    a[flip] <- -b[flip]
    b[flip] <- -tmp
  }
  log_b <- pnorm(b, log.p = TRUE)
  log_a <- pnorm(a, log.p = TRUE)
  tmp <- log_b + log1p(-exp(log_a - log_b))
  # zl == zu (or not a number): smallest (log) probability
  tmp[!is.finite(tmp)] <- log(.Machine$double.xmin)
  out[small_idx] <- tmp

  out
}

# lower and upper thresholds of the observed categories 'y' (1-based) of the
# ordered variables 'var_idx'; -Inf/+Inf for the first/last category
lav_predict_ord_bounds <- function(y = NULL, var_idx = NULL, th = NULL,
                                   th_idx = NULL) {
  ncat <- tabulate(th_idx, nbins = max(var_idx))[var_idx] + 1L
  th_off <- match(var_idx, th_idx) - 1L
  upper <- th[th_off + y]
  upper[y == ncat] <- Inf
  lower <- rep(-Inf, length(y))
  nz <- y > 1L
  lower[nz] <- th[th_off[nz] + y[nz] - 1L]
  list(lower = lower, upper = upper)
}

# P(lower < z < upper), z ~ N(0, l_chol l_chol'), using the GHK simulator
# with fixed (quasi-random) points 'u': no random numbers are used, and the
# result is a smooth function of lower/upper (as needed by the optimizer)
lav_predict_ghk_prob <- function(lower = NULL, upper = NULL, l_chol = NULL,
                                 u = NULL) {
  ndim <- length(lower)
  npoints <- nrow(u)
  z <- matrix(0, npoints, ndim - 1L)
  prob <- rep(1, npoints)
  for (k in seq_len(ndim)) {
    if (k > 1L) {
      shift <- as.numeric(z[, seq_len(k - 1L), drop = FALSE] %*%
                            l_chol[k, seq_len(k - 1L)])
    } else {
      shift <- 0
    }
    pa <- pnorm((lower[k] - shift) / l_chol[k, k])
    pb <- pnorm((upper[k] - shift) / l_chol[k, k])
    pk <- pb - pa
    prob <- prob * pk
    if (k < ndim) {
      p_draw <- pa + u[, k] * pk
      p_draw <- pmin(pmax(p_draw, 1e-15), 1 - 1e-15)
      z[, k] <- qnorm(p_draw)
    }
  }
  mean(prob)
}

# fixed (deterministic) quasi-random points in (0,1)^ndim: a Richtmyer
# (Kronecker) sequence based on the square roots of the first primes
lav_predict_ghk_points <- function(ndim = 1L, npoints = 2000L) {
  primes <- c(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
              59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113)
  if (ndim > length(primes)) {
    # more primes, if needed
    cand <- seq_len(ndim * 20L) + 1L
    is_prime <- vapply(cand, function(n) {
      n < 4L || all(n %% 2:floor(sqrt(n)) != 0L)
    }, logical(1L))
    primes <- cand[is_prime]
  }
  r <- seq_len(npoints)
  vapply(sqrt(primes[seq_len(ndim)]), function(a) (r * a) %% 1,
         numeric(npoints))
}

# gather the (unconditional) per-block ingredients shared by both
# correlation-preserving transformations: model-implied Sigma, latent
# covariance Psi (veta) and factor loadings Lambda
lav_predict_tmat_blocks <- function(lavobject = NULL,
                                    lavmodel = NULL, lavimplied = NULL) {
  if (!is.null(lavobject)) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavimplied <- lavobject@implied
  }

  if (is.null(lavimplied) || length(lavimplied) == 0L) {
    lavimplied <- lav_model_implied(lavmodel)
  }
  if (lavmodel@conditional.x) {
    # conditional.x: the factor-score coefficient matrix C is based on the
    # conditional (given-x) quantities (e.g., C = V(ETA|x) Lambda' res.cov^-1
    # for the regression method), and the transformation is applied to C
    # only, while the per-case latent means E(ETA|x_i) are added
    # untransformed. The transformation must therefore restore the
    # *conditional* covariance V(ETA|x); the total (marginal) covariance of
    # the transformed factor scores then matches the unconditional
    # V(ETA) = V(ETA|x) + Var(E(ETA|x)).
    sigma <- lavimplied$res.cov
    veta <- lav_model_vetax(lavmodel = lavmodel, remove_dummy_lv = FALSE)
  } else {
    sigma <- lavimplied$cov
    veta <- lav_model_veta(lavmodel = lavmodel, remove_dummy_lv = FALSE)
  }

  list(
    sigma = sigma,
    veta = veta,
    lambda = lav_predict_lambda(lavmodel),
    nblocks = lavmodel@nblocks
  )
}

# compute `transformation' matrix to convert regression factor scores
# to (Green's) correlation-preserving factor scores
lav_predict_tmat_green <- function(lavobject = NULL,
                                   lavmodel = NULL, lavimplied = NULL) {
  mm <- lav_predict_tmat_blocks(lavobject, lavmodel, lavimplied)

  lapply(seq_len(mm$nblocks), function(b) {
    lav_predict_tmat_green_internal(mm$sigma[[b]], mm$veta[[b]], mm$lambda[[b]])
  })
}

# compute `transformation' matrix to convert Bartlett factor scores
# to (Krijnen/McDonald) correlation-preserving factor scores
lav_predict_tmat_det <- function(lavobject = NULL,
                                 lavmodel = NULL, lavimplied = NULL) {
  mm <- lav_predict_tmat_blocks(lavobject, lavmodel, lavimplied)

  lapply(seq_len(mm$nblocks), function(b) {
    lav_predict_tmat_det_internal(mm$sigma[[b]], mm$veta[[b]], mm$lambda[[b]])
  })
}

# single block only (Green/regression)
lav_predict_tmat_green_internal <- function(sigma_1 = NULL, veta = NULL,
                                            lambda = NULL) {
  sigma_inv <- solve(sigma_1)
  veta_sqrt <- lav_mat_sym_sqrt(veta)
  veta32 <- veta %*% veta_sqrt
  tmp <- veta32 %*% t(lambda) %*% sigma_inv %*% lambda %*% veta32
  # (pseudo-inverse if some factors have no indicators; such blocks use
  # lav_predict_tmat_empty() instead)
  tmp_inv_sqrt <- lav_mat_sym_sqrt(lav_predict_solve(tmp))
  veta_sqrt %*% tmp_inv_sqrt %*% veta_sqrt
}

# single block only (Bartlett/determinacy), for internal use in
# lav_sam_step1_local()
lav_predict_tmat_det_internal <- function(sigma_1 = NULL, veta = NULL,
                                          lambda = NULL) {
    sigma_inv <- solve(sigma_1)
    veta_sqrt <- lav_mat_sym_sqrt(veta)
    veta_inv_sqrt <- lav_mat_sym_sqrt(solve(veta))
    tmp <- veta_sqrt %*% t(lambda) %*% sigma_inv %*% lambda %*% veta_sqrt
    tmp_sqrt <- lav_mat_sym_sqrt(tmp)
    tmat <- veta_sqrt %*% tmp_sqrt %*% veta_inv_sqrt
    tmat
}

# the same two forms, but starting from the covariance matrix of the
# (untransformed) factor scores 'fs_cov' (single block); the result T
# satisfies T fs_cov T' = veta
#
# used when Lambda' Sigma.inv Lambda does not describe the covariance matrix
# of the factor scores: for categorical data, where fs_cov is the empirical
# covariance matrix of the scores (see lav_predict_eta_ebm_ml())
#
# Bartlett/determinacy form: fs_cov^-1 plays the role of
# Lambda' Sigma.inv Lambda
lav_predict_tmat_det_cov <- function(fs_cov = NULL, veta = NULL) {
  veta_sqrt <- lav_mat_sym_sqrt(veta)
  veta_inv_sqrt <- lav_mat_sym_sqrt(lav_predict_solve(veta))
  tmp <- veta_sqrt %*% lav_predict_solve(fs_cov) %*% veta_sqrt
  veta_sqrt %*% lav_mat_sym_sqrt(tmp) %*% veta_inv_sqrt
}

# Green/regression form: fs_cov plays the role of
# V(ETA) Lambda' Sigma.inv Lambda V(ETA)
lav_predict_tmat_green_cov <- function(fs_cov = NULL, veta = NULL) {
  veta_sqrt <- lav_mat_sym_sqrt(veta)
  tmp <- veta_sqrt %*% fs_cov %*% veta_sqrt
  veta_sqrt %*% lav_mat_sym_sqrt(lav_predict_solve(tmp)) %*% veta_sqrt
}

# transformation matrix when some factors have no observed indicators
# (empty columns in Lambda: higher-order factors, phantom factors), starting
# from m = Lambda' Sigma.inv Lambda (or its missing-data-pattern version)
#
# the observed indicators carry no information about these factors beyond
# the scores of the factors with indicators (block 1): both the regression
# scores and the (collapsed) Bartlett scores of a higher-order factor are an
# exact linear function of the block-1 scores, so the covariance matrix of
# the factor scores is singular, and no linear transformation can give them
# the model-implied variance. We apply the transformation (Green or
# Krijnen/McDonald) to block 1 only, and compute the scores of the other
# factors as the model-implied conditional means given the transformed
# block-1 scores: fs_e = veta_e1 veta_11^-1 fs_1. This restores the
# covariances of these factors with block 1, but their variance is the
# 'explained' part veta_e1 veta_11^-1 veta_1e only (a warning is issued)
lav_predict_tmat_empty <- function(m = NULL, veta = NULL, empty_idx = NULL,
                                   bartlett = FALSE) {
  nfac <- nrow(veta)
  obs_idx <- setdiff(seq_len(nfac), empty_idx)
  veta_11 <- veta[obs_idx, obs_idx, drop = FALSE]
  m_11 <- m[obs_idx, obs_idx, drop = FALSE]
  veta_sqrt <- lav_mat_sym_sqrt(veta_11)
  if (bartlett) {
    veta_inv_sqrt <- lav_mat_sym_sqrt(lav_predict_solve(veta_11))
    tmp <- veta_sqrt %*% m_11 %*% veta_sqrt
    tmat_11 <- veta_sqrt %*% lav_mat_sym_sqrt(tmp) %*% veta_inv_sqrt
  } else {
    veta32 <- veta_11 %*% veta_sqrt
    tmp <- veta32 %*% m_11 %*% veta32
    tmat_11 <- veta_sqrt %*% lav_mat_sym_sqrt(lav_predict_solve(tmp)) %*%
      veta_sqrt
  }
  tmat <- matrix(0, nrow = nfac, ncol = nfac)
  tmat[obs_idx, obs_idx] <- tmat_11
  tmat[empty_idx, obs_idx] <- veta[empty_idx, obs_idx, drop = FALSE] %*%
    lav_predict_solve(veta_11) %*% tmat_11
  tmat
}

# recode the ordered variables in newdata, using the categories of the
# data that was used to fit the model (stored in lavdata@ov$lnam), and not
# the categories that happen to be present in newdata (github issue #665)
#
# - the ordered variables are returned as ordered factors with levels
#   1, 2, ..., nlev (the integer codes used internally), so that categories
#   that are not observed in newdata are still counted (in combination with
#   allow.empty.cell = TRUE)
# - a value in newdata that was not observed in the original data
#   results in an error
lav_predict_recode_ordered <- function(newdata = NULL, ov = NULL) {
  ord_idx <- which(ov$type == "ordered")
  if (length(ord_idx) == 0L) {
    return(newdata)
  }
  if (is.matrix(newdata)) {
    newdata <- as.data.frame(newdata, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(newdata)) {
    return(newdata)
  }

  for (i in ord_idx) {
    this_name <- ov$name[i]
    if (!this_name %in% names(newdata)) {
      next # lav_lavdata() will complain
    }
    x <- newdata[[this_name]]
    nlev <- as.integer(ov$nlev[i])
    lnam <- if (is.null(ov$lnam)) "" else ov$lnam[i]
    if (is.na(lnam) || !nzchar(lnam)) {
      # no labels (eg, the model was fitted using sample statistics)
      lev <- as.character(seq_len(nlev))
    } else {
      lev <- strsplit(lnam, "|", fixed = TRUE)[[1]]
    }

    if (is.factor(x) && identical(paste(levels(x), collapse = "|"), lnam)) {
      # same levels as the original data
      code <- as.integer(x)
    } else if (length(lev) != nlev) {
      # we cannot recover the labels (they contain a "|"?)
      if (is.factor(x) && nlevels(x) == nlev) {
        code <- as.integer(x)
      } else {
        lav_msg_stop(gettextf(
          "Unable to match the categories of the ordered variable %s
          in newdata with the categories in the original data.",
          dQuote(this_name)))
      }
    } else {
      x_chr <- as.character(x)
      x_chr[is.na(x)] <- NA_character_ # NaN -> NA
      code <- match(x_chr, lev)
      bad_idx <- which(is.na(code) & !is.na(x_chr))
      if (length(bad_idx) > 0L) {
        # perhaps the labels differ only in the way the numbers are written?
        lev_num <- suppressWarnings(as.numeric(lev))
        x_num <- if (is.factor(x)) {
          suppressWarnings(as.numeric(x_chr))
        } else if (is.numeric(x) || is.logical(x)) {
          as.numeric(x)
        } else {
          suppressWarnings(as.numeric(x_chr))
        }
        if (!anyNA(lev_num)) {
          # numeric categories
          code <- match(x_num, lev_num)
          code[is.na(x_chr)] <- NA_integer_
        } else if (is.numeric(x) && !is.factor(x) &&
                   all(x_num[!is.na(x_num)] %in% seq_len(nlev))) {
          # original data: labels; newdata: integer codes
          code <- as.integer(x_num)
        }
        bad_idx <- which(is.na(code) & !is.na(x_chr))
      }
      if (length(bad_idx) > 0L) {
        lav_msg_stop(gettextf(
          "The ordered variable %1$s in newdata contains values that do not
          correspond to a category in the original data: %2$s. The categories
          in the original data are: %3$s.",
          dQuote(this_name),
          lav_msg_view(unique(x_chr[bad_idx]), log_sep = "none"),
          lav_msg_view(lev, log_sep = "none")))
      }
    }
    newdata[[this_name]] <- factor(code, levels = seq_len(nlev),
                                   ordered = TRUE)
  }

  newdata
}
