lav_step09_model <- function(slot_model = NULL,
                                    lavoptions = NULL,
                                    lavpartable = NULL,
                                    lavsamplestats = NULL,
                                    lavdata = NULL) {
  # # # # # # # # # # #
  # #  9. lavmodel # #
  # # # # # # # # # # #

  # if slot_model not NULL
  #   copy to lavmodel
  # else
  #   compute lavmodel via lav_model
  #   if lavdata@data.type == "none" and categorical mode
  #     set parameters in lavmodel via lav_model_set_parameters and
  #       re-adjust start column in lavpartable
  #     if differences between start and ustart column (in lavpartable)
  #       if lavmodel$parameterization == "delta"
  #         if user specified delta values : ** warning **
  #       if lavmodel$parameterization == "theta"
  #         if user specified theta values : ** warning **

  if (!is.null(slot_model)) {
    lavmodel <- slot_model
  } else {
    if (lav_verbose()) {
      cat("lavmodel           ...")
    }
    # regressions among the factors of the same efa block are not
    # identified: warn (once; lav_model() is called again in step 16)
    if (lav_pt_nefa(lavpartable) > 0L) {
      lav_model_efa_check_regressions(
        lavpartable = lavpartable,
        efa_values = lav_pt_efa_values(lavpartable)
      )
    }
    lavmodel <- lav_model(
      lavpartable = lavpartable,
      lavoptions = lavoptions,
      th_idx = lavsamplestats@th.idx
    )
    # no longer needed: x values are in start
    # cov.x            = lavsamplestats@cov.x,
    # mean.x           = lavsamplestats@mean.x)

    # if no data, call lav_model_set_parameters once (for categorical case)
    if (lavdata@data.type == "none" && lavmodel@categorical) {
      lavmodel <- lav_model_set_parameters(
        lavmodel = lavmodel,
        x = lav_model_get_parameters(lavmodel)
      )
      # re-adjust parameter table
      lavpartable$start <- lav_model_get_parameters(lavmodel, type = "user")

      # check/warn if theta/delta values make sense
      if (!all(lavpartable$start == lavpartable$ustart)) {
        if (lavmodel@parameterization == "delta") {
          # did the user specify theta values?
          user_var_idx <- which(lavpartable$op == "~~" &
            lavpartable$lhs == lavpartable$rhs &
            lavpartable$lhs %in% unlist(attr(lavpartable, "vnames")$ov_ord) &
            lavpartable$user == 1L)
          if (length(user_var_idx)) {
            lav_msg_warn(
              gettextf("variance (theta) values for categorical variables
                       are ignored if parameterization = %s!",
                       "'delta'")
            )
          }
        } else if (lavmodel@parameterization == "theta") {
          # did the user specify theta values?
          user_delta_idx <- which(lavpartable$op == "~*~" &
            lavpartable$lhs == lavpartable$rhs &
            lavpartable$lhs %in% unlist(attr(lavpartable, "vnames")$ov_ord) &
            lavpartable$user == 1L)
          if (length(user_delta_idx)) {
            lav_msg_warn(
              gettextf("scaling (~*~) values for categorical variables
                       are ignored if parameterization = %s!",
                       "'theta'")
            )
          }
        }
      }

    # same for composites: call lav_model_set_parameters once to set
    # total/residual variances of composites in PSI
    } else if (lavmodel@composites) {
      lavmodel <- lav_model_set_parameters(
        lavmodel = lavmodel,
        x = lav_model_get_parameters(lavmodel)
      )
      # re-adjust parameter table
      lavpartable$start <- lav_model_get_parameters(lavmodel, type = "user")
    }

    # start = "mgm": replace the default starting values by starting values
    # based on the multiple group method (if the model can be handled, and
    # if they are better than the default ones)
    if (is.character(lavoptions$start) &&
        tolower(lavoptions$start) == "mgm") {
      mgm <- lav_start_mgm(
        lavmodel = lavmodel, lavpartable = lavpartable,
        lavsamplestats = lavsamplestats, lavdata = lavdata
      )
      if (!is.null(mgm)) {
        lavmodel <- mgm$lavmodel
        lavpartable$start <- lav_model_get_parameters(lavmodel, type = "user")
      }
      if (lav_verbose()) {
        cat(" [start: ", if (is.null(mgm)) "default" else mgm$used, "]",
            sep = "")
      }
    }
    if (lav_verbose()) {
      cat(" done.\n")
    }
  }

  # if parameterization = "delta" and categorical/correlation: check if
  # we have an observed mediator (new in 0.6-19)
  # but fixed (for recursive models) in 0.6-20
#   check.flag <- FALSE
#   if (!is.null(lavoptions$check.delta.cat.mediator) && # lavaan >= 0.6.19
#       lavoptions$check.delta.cat.mediator) {
#     check.flag <- TRUE
#   }
#   if (check.flag &&
#       (lavmodel@categorical || lavmodel@correlation) &&
#       lavmodel@representation == "LISREL" &&
#       lavmodel@parameterization == "delta") {
#     # get idx BETA matrices
#   beta.idx   <- which(names(lavmodel@GLIST) == "beta")
#   # for every block
#   for (i in seq_len(length(beta.idx))) {
#     this.beta <- abs(lavmodel@GLIST[[beta.idx[i]]])
#       this.beta[lavmodel@m.free.idx[[beta.idx[i]]]] <- 1.0
#     # exogenous variables:       have zero rows
#     # endogenous variables:      have non-zero rows
#     # endogenous-only variables: have non-zero rows and zero columns
#     # mediators:                 have non-zero rows and non-zero columns
#     m.idx <- which(apply(this.beta, 1, sum) != 0 &
#                      apply(this.beta, 2, sum) != 0)
#     if (length(m.idx) > 0L) {
#       # we have (at least) one mediator
#       # is one of them an observed variable? -> warn
#         m.names <- lavmodel@dimNames[[beta.idx[i]]][[1]][m.idx]
#     ov.names   <- unlist(lavdata@ov.names)
#         ov.ordered <- unlist(lavdata@ordered)
#         # correlation model
#     if (lavmodel@correlation && any(m.names %in% ov.names)) {
#       bad.names <- m.names[m.names %in% ov.names]
#       if (length(beta.idx) == 1L) {
#             lav_msg_warn(gettextf("model contains at least one observed
#                 mediator: [%s]; consider switching to parameterization =
#                 \"theta\"",
#             paste(bad.names, collapse = " ")))
#       } else {
#             lav_msg_warn(gettextf("model contains at least one observed
#             mediator in block %i: [%s]; consider switching to parameterization
#             = \"theta\"", i,
#             paste(bad.names, collapse = " ")))
#       }
#         # categorical mode
#     } else if (lavmodel@categorical && any(m.names %in% ov.ordered)) {
#           bad.names <- m.names[m.names %in% ov.ordered]
#           if (length(beta.idx) == 1L) {
#             lav_msg_warn(gettextf("model contains at least one observed
#             categorical mediator: [%s]; consider switching to parameterization
#             = \"theta\"",
#             paste(bad.names, collapse = " ")))
#           } else {
#             lav_msg_warn(gettextf("model contains at least one observed
#                     categorical mediator in block %i: [%s]; consider
#                     switching to parameterization = \"theta\"", i,
#             paste(bad.names, collapse = " ")))
#           }
#         }
#     } # mediators
#   } # block
#   } # delta parameterization

  list(
    lavpartable = lavpartable,
    lavmodel    = lavmodel
  )
}
