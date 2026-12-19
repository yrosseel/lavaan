# YR 11 feb 2017: initial version

# given a parameter table (PT), extract a part of the model:
# eg.:
# - only the measurement model (with saturated latent variables)
# - only the structural part
# - a single measurement block
# ...

# YR 25 June 2021: - add.exo.cov = TRUE for structural model
#                  - fixed.x = FALSE/TRUE -> exo flags


# FIXME:
# - but fixed-to-zero covariances may not be present in PT...
# - if indicators are regressed on exogenous covariates, should we
#   add them here? (no for now, unless add.ind.predictors = TRUE)
# - new in 0.6-20: - check for 2nd, 3rd order lv.names...
#                  - allow for conditional.x (global SAM)
lav_pt_subset_mm <- function(pt_1 = NULL,
                             lv_names = NULL,
                             add_lv_cov = TRUE,
                             add_ind_predictors = FALSE,
                             add_idx = FALSE,
                             idx_only = FALSE,
                             add_exo_reg = FALSE,
                             ov_names_x = NULL,
                             lv_split_flag = FALSE,
                             lv_mean_free = NULL) {
  # lv_split_flag = TRUE: split treatment of higher-order factors (see
  # lav_sam_lv_split()): lv_names only contains latent variables with
  # observed indicators; if they are lower-order factors, their
  # (co)variances in pt_1 are residual (co)variances, and belong to the
  # structural part: they are replaced by free (user = 3) total
  # (co)variances; the same holds for their (residual) intercepts: they
  # are replaced by (user = 3) means, which are free for the factors in
  # lv_mean_free (a list per block), and fixed to zero otherwise
  meanstructure_flag <- any(pt_1$op == "~1")

  # PT
  pt_1 <- as.data.frame(pt_1, stringsAsFactors = FALSE)

  # check if we have free.unrotated column (rotation!)
  if (!is.null(pt_1$free.unrotated)) {
    pt_1$free.orig <- pt_1$free
    pt_1$free <- pt_1$free.unrotated
    pt_1$est.unrotated <- NULL
    pt_1$free.unrotated <- NULL
    pt_1$est.std <- NULL
  }

  # lavpta
  lavpta <- lav_pt_attributes(pt_1)

  # nblocks
  nblocks <- lavpta$nblocks
  block_values <- lav_pt_block_values(pt_1)

  # lv.names: list with element per block
  if (is.null(lv_names)) {
    lv_names <- lavpta$vnames$lv.regular
  } else if (!is.list(lv_names)) {
    lv_names <- rep(list(lv_names), nblocks)
  }

  # if lv.names contains a higher-order latent variable,
  # add its (latent) indicators
  for (g in 1:nblocks) {
    if (length(lavpta$vnames$lv.ind[[g]]) == 0L || lv_split_flag) {
      next
    }
    # ALL lv names
    lv_names_1 <- lavpta$vnames$lv[[g]]

    # lv.names in this block
    this_lv <- lv_names[[g]]

    all_ind_are_observed_flag <- FALSE
    new_lv <- character(0L)
    while (!all_ind_are_observed_flag) {
      # check indicators of all this.lv
      rhs <- pt_1$rhs[which(pt_1$op == "=~" & pt_1$block == g &
                          pt_1$lhs %in% this_lv)]
      lv_idx <- which(rhs %in% lv_names_1)
      if (length(lv_idx) > 0L) {
        # add these 'new' ones to new.lv
        new_lv <- c(new_lv, rhs[lv_idx])
        this_lv <- rhs[lv_idx]
      } else {
        all_ind_are_observed_flag <- TRUE
      }
    }

    # update lv.names for this block
    lv_names[[g]] <- unique(c(lv_names[[g]], new_lv))
  }

  # keep rows idx
  keep_idx <- integer(0L)

  # remove not-needed measurement models
  for (g in 1:nblocks) {
    # indicators for latent variables (and composites) we keep
    ind_idx <- which(pt_1$op %in% c("=~", "<~") &
      pt_1$lhs %in% lv_names[[g]] &
      pt_1$block == block_values[g])
    ind <- pt_1$rhs[ind_idx]
    # ind_plabel <- pt_1$plabel[ind_idx]

    # keep =~
    keep_idx <- c(keep_idx, ind_idx)

    # new in 0.6-17: indicators regressed on predictors
    if (add_ind_predictors) {
      pred_idx <- which(pt_1$op == "~" &
        pt_1$lhs %in% ind &
        pt_1$block == block_values[g])
      extra <- unique(pt_1$rhs[pred_idx])
      keep_idx <- c(keep_idx, pred_idx)
      # add them to IND, so we include their variances/intercepts
      ind <- c(ind, extra)
    }

    # keep ~~
    ov_var_idx <- which(pt_1$op == "~~" &
      pt_1$lhs %in% ind &
      pt_1$rhs %in% ind &
      pt_1$block == block_values[g])
    keep_idx <- c(keep_idx, ov_var_idx)

    lv_var_idx <- which(pt_1$op == "~~" &
      pt_1$lhs %in% lv_names[[g]] &
      pt_1$rhs %in% lv_names[[g]] &
      pt_1$block == block_values[g])
    if (lv_split_flag) {
      # not the residual (co)variances of the lower-order factors
      lv_ind_g <- lavpta$vnames$lv.ind[[g]]
      lv_var_idx <- lv_var_idx[!(pt_1$lhs[lv_var_idx] %in% lv_ind_g |
                                 pt_1$rhs[lv_var_idx] %in% lv_ind_g)]
    }
    keep_idx <- c(keep_idx, lv_var_idx)

    # intercepts indicators
    ov_int_idx <- which(pt_1$op == "~1" &
      pt_1$lhs %in% ind &
      pt_1$block == block_values[g])
    keep_idx <- c(keep_idx, ov_int_idx)

    # intercepts latent variables
    lv_int_idx <- which(pt_1$op == "~1" &
      pt_1$lhs %in% lv_names[[g]] &
      pt_1$block == block_values[g])
    if (lv_split_flag) {
      # not the (residual) intercepts of the lower-order factors
      lv_int_idx <-
        lv_int_idx[!pt_1$lhs[lv_int_idx] %in% lavpta$vnames$lv.ind[[g]]]
    }
    keep_idx <- c(keep_idx, lv_int_idx)

    # thresholds
    th_idx <- which(pt_1$op == "|" &
      pt_1$lhs %in% ind &
      pt_1$block == block_values[g])
    keep_idx <- c(keep_idx, th_idx)

    # scaling factors
    sc_idx <- which(pt_1$op == "~*~" &
      pt_1$lhs %in% ind &
      pt_1$block == block_values[g])
    keep_idx <- c(keep_idx, sc_idx)

    # defined/constraints
    if (any(pt_1$op %in% c("==", "<", ">", ":=", "=p="))) {
      # get the 'id' numbers and the labels involved in def/constraints
      pt2 <- pt_1
      pt2$free <- pt_1$id # use 'id' numbers instead of 'free' indices
      id <- lav_pt_con_label_id(pt2, def = TRUE)
      label <- names(id)

      # what are the row indices that we currently keep?
      free_id <- pt_1$id[keep_idx]
    }

    # defined parameters
    def_idx <- which(pt_1$op == ":=")
    if (length(def_idx) > 0L) {
      def_keep <- logical(length(def_idx))
      for (def in seq_along(def_idx)) {
        # rhs
        rhs_labels <- all.vars(as.formula(paste(
          "~",
          pt_1[def_idx[def], "rhs"]
        )))
        if (length(rhs_labels) > 0L) {
          # par id
          rhs_freeid <- id[match(rhs_labels, label)]

          # keep?
          if (all(rhs_freeid %in% free_id)) {
            def_keep[def] <- TRUE
          }
        } else { # only constants?
          def_keep[def] <- TRUE
        }
      }
      keep_idx <- c(keep_idx, def_idx[def_keep])
      # add 'id' numbers of := definitions that we keep
      free_id <- c(free_id, pt_1$id[def_idx[def_keep]])
    }

    # (in)equality constraints
    con_idx <- which(pt_1$op %in% c("==", "<", ">", "=p="))
    if (length(con_idx) > 0L) {
      con_keep <- logical(length(con_idx))
      for (con in seq_along(con_idx)) {
        lhs_keep <- FALSE
        rhs_keep <- FALSE

        # lhs
        lhs_labels <- all.vars(as.formula(paste(
          "~",
          pt_1[con_idx[con], "lhs"]
        )))
        if (length(lhs_labels) > 0L) {
          # par id
          lhs_freeid <- id[match(lhs_labels, label)]

          # keep?
          if (all(lhs_freeid %in% free_id)) {
            lhs_keep <- TRUE
          }
        } else {
          lhs_keep <- TRUE
        }

        # rhs
        rhs_labels <- all.vars(as.formula(paste(
          "~",
          pt_1[con_idx[con], "rhs"]
        )))
        if (length(rhs_labels) > 0L) {
          # par id
          rhs_freeid <- id[match(rhs_labels, label)]

          # keep?
          if (all(rhs_freeid %in% free_id)) {
            rhs_keep <- TRUE
          }
        } else {
          rhs_keep <- TRUE
        }

        if (lhs_keep && rhs_keep) {
          con_keep[con] <- TRUE
        }
      }

      keep_idx <- c(keep_idx, con_idx[con_keep])
    } # con
  } # block

  # remove any duplicated (only with higher-order factors)
  keep_idx <- keep_idx[!duplicated(keep_idx)]

  if (idx_only) {
    return(keep_idx)
  }

  pt_1 <- pt_1[keep_idx, , drop = FALSE]

  # check if we have enough indicators?
  # TODO

  # add covariances among latent variables?
  if (lv_split_flag) {
    # the lower-order factors always get free (total) variances and
    # covariances (the latter also with the other latent variables of the
    # measurement block)
    lv_names_cov <- lv_names
    if (!add_lv_cov) {
      lv_names_cov <- lapply(seq_len(nblocks), function(g) {
        if (any(lv_names[[g]] %in% lavpta$vnames$lv.ind[[g]])) {
          lv_names[[g]]
        } else {
          character(0L)
        }
      })
    }
    pt_1 <- lav_pt_add_lv_cov(
      pt_1 = pt_1,
      lv_names = lv_names_cov,
      lv_split_flag = TRUE,
      lv_ind = lavpta$vnames$lv.ind
    )
    # and their means
    if (meanstructure_flag) {
      for (g in seq_len(nblocks)) {
        for (lv in lv_names[[g]][lv_names[[g]] %in%
                                 lavpta$vnames$lv.ind[[g]]]) {
          free_flag <- lv %in% lv_mean_free[[g]]
          add <- list(
            lhs = lv,
            op = "~1",
            rhs = "",
            user = 3L,
            free = if (free_flag) max(pt_1$free) + 1L else 0L,
            block = g
          )
          if (!is.null(pt_1$ustart)) {
            add$ustart <- if (free_flag) as.numeric(NA) else 0
          }
          if (!is.null(pt_1$group)) {
            add$group <- unique(pt_1$block[pt_1$block == g])
          }
          if (!is.null(pt_1$level)) {
            add$level <- unique(pt_1$level[pt_1$block == g])
          }
          if (!is.null(pt_1$lower)) {
            add$lower <- if (free_flag) as.numeric(-Inf) else 0
          }
          if (!is.null(pt_1$upper)) {
            add$upper <- if (free_flag) as.numeric(+Inf) else 0
          }
          pt_1 <- lav_pt_add(pt_1, add = add)
        }
      }
    }
  } else if (add_lv_cov) {
    pt_1 <- lav_pt_add_lv_cov(
      pt_1 = pt_1,
      lv_names = lv_names
    )
  }

  # add saturated regressions of the latent variables on the exogenous
  # covariates? (conditional.x = TRUE measurement blocks)
  if (add_exo_reg && length(unlist(ov_names_x)) > 0L) {
    pt_1 <- lav_pt_add_exo_reg(
      pt_1 = pt_1,
      lv_names = lv_names,
      ov_names_x = ov_names_x
    )
  }

  # clean up
  pt_1 <- lav_pt_complete(pt_1)

  if (add_idx) {
    attr(pt_1, "idx") <- keep_idx
  }

  pt_1
}

# add (free, saturated) regressions of the latent variables on the exogenous
# covariates -- used for the measurement blocks when conditional.x = TRUE
# (categorical data): the blocks must be estimated on the same conditional
# scale (Var(y*|x) = 1) as the joint model, so every block latent variable is
# regressed on ALL exogenous covariates (consistent with the h1 model, which
# conditions on all of them). For higher-order blocks only the first-order
# factors (those with observed indicators) are regressed on x: the top-factor
# slopes would not be separately identified from the first-order ones, and
# regressing the first-order factors is the saturated parameterization.
lav_pt_add_exo_reg <- function(pt_1, lv_names = NULL, ov_names_x = NULL) {
  # PT
  if (!is.data.frame(pt_1)) {
    pt_1 <- as.data.frame(pt_1, stringsAsFactors = FALSE)
  }

  # lavpta
  lavpta <- lav_pt_attributes(pt_1)

  # nblocks
  nblocks <- lavpta$nblocks
  block_values <- lav_pt_block_values(pt_1)

  # lv.names: list with element per block
  if (is.null(lv_names)) {
    lv_names <- lavpta$vnames$lv.regular
  } else if (!is.list(lv_names)) {
    lv_names <- rep(list(lv_names), nblocks)
  }
  if (!is.list(ov_names_x)) {
    ov_names_x <- rep(list(ov_names_x), nblocks)
  }

  for (b in seq_len(nblocks)) {
    if (length(ov_names_x[[b]]) == 0L) {
      next
    }
    for (lv in lv_names[[b]]) {
      if (!lv %in% lavpta$vnames$lv.regular[[b]]) {
        next
      }
      # skip higher-order factors (their indicators are latent variables)
      ind <- pt_1$rhs[pt_1$op == "=~" & pt_1$lhs == lv &
                      pt_1$block == block_values[b]]
      if (any(ind %in% lavpta$vnames$lv[[b]])) {
        next
      }
      for (x in ov_names_x[[b]]) {
        # already present?
        if (any(pt_1$op == "~" & pt_1$lhs == lv & pt_1$rhs == x &
                pt_1$block == block_values[b])) {
          next
        }
        add <- list(
          lhs = lv,
          op = "~",
          rhs = x,
          user = 3L,
          free = max(pt_1$free) + 1L,
          exo = 1L,
          block = b
        )
        # add group column
        if (!is.null(pt_1$group)) {
          add$group <- unique(pt_1$block[pt_1$block == b])
        }
        # add level column
        if (!is.null(pt_1$level)) {
          add$level <- unique(pt_1$level[pt_1$block == b])
        }
        # add lower column
        if (!is.null(pt_1$lower)) {
          add$lower <- as.numeric(-Inf)
        }
        # add upper column
        if (!is.null(pt_1$upper)) {
          add$upper <- as.numeric(+Inf)
        }
        pt_1 <- lav_pt_add(pt_1, add = add)
      }
    }
  }

  pt_1
}

# NOTE: only within same level
lav_pt_add_lv_cov <- function(pt_1, lv_names = NULL, lv_split_flag = FALSE,
                              lv_ind = NULL) {
  # PT
  if (!is.data.frame(pt_1)) {
    pt_1 <- as.data.frame(pt_1, stringsAsFactors = FALSE)
  }

  # lavpta
  lavpta <- lav_pt_attributes(pt_1)

  # nblocks
  nblocks <- lavpta$nblocks
  block_values <- lav_pt_block_values(pt_1)

  # lv.names: list with element per block
  if (is.null(lv_names)) {
    lv_names <- lavpta$vnames$lv.regular
  } else if (!is.list(lv_names)) {
    lv_names <- rep(list(lv_names), nblocks)
  }

  # check for higher-order models (new in 0.6-20)
  for (b in seq_len(nblocks)) {
    if (length(lavpta$vnames$lv.ind[[b]]) > 0L) {
      ind_idx <- which(lv_names[[b]] %in% lavpta$vnames$lv.ind[[b]])
      if (length(ind_idx) > 0L) {
        lv_names[[b]] <- lv_names[[b]][-ind_idx]
      }
    }
  }

  # remove lv.names if not present at same level/block
  if (nblocks > 1L) {
    for (b in seq_len(nblocks)) {
      rm_idx <- which(!lv_names[[b]] %in% lavpta$vnames$lv.regular[[b]])
      if (length(rm_idx) > 0L) {
        lv_names[[b]] <- lv_names[[b]][-rm_idx]
      }
    } # b
  }

  # split treatment of higher-order factors (see lav_sam_lv_split()): add
  # the (free) variances of the lower-order factors (lv_ind)
  if (lv_split_flag) {
    for (b in seq_len(nblocks)) {
      for (lv in lv_names[[b]][lv_names[[b]] %in% lv_ind[[b]]]) {
        if (any(pt_1$op == "~~" & pt_1$block == block_values[b] &
                pt_1$lhs == lv & pt_1$rhs == lv)) {
          next
        }
        add <- list(
          lhs = lv,
          op = "~~",
          rhs = lv,
          user = 3L,
          free = max(pt_1$free) + 1L,
          block = b
        )
        if (!is.null(pt_1$ustart)) {
          add$ustart <- as.numeric(NA)
        }
        if (!is.null(pt_1$group)) {
          add$group <- unique(pt_1$block[pt_1$block == b])
        }
        if (!is.null(pt_1$level)) {
          add$level <- unique(pt_1$level[pt_1$block == b])
        }
        if (!is.null(pt_1$lower)) {
          add$lower <- as.numeric(-Inf)
        }
        if (!is.null(pt_1$upper)) {
          add$upper <- as.numeric(+Inf)
        }
        pt_1 <- lav_pt_add(pt_1, add = add)
      }
    }
  }

  # add covariances among latent variables
  for (b in seq_len(nblocks)) {
    if (length(lv_names[[b]]) > 1L) {
      tmp <- utils::combn(lv_names[[b]], 2L)
      for (i in seq_len(ncol(tmp))) {
        # already present?
        cov1_idx <- which(pt_1$op == "~~" &
          pt_1$block == block_values[b] &
          pt_1$lhs == tmp[1, i] & pt_1$rhs == tmp[2, i])
        cov2_idx <- which(pt_1$op == "~~" &
          pt_1$block == block_values[b] &
          pt_1$lhs == tmp[2, i] & pt_1$rhs == tmp[1, i])

        # if not, add
        if (length(c(cov1_idx, cov2_idx)) == 0L) {
          add <- list(
            lhs = tmp[1, i],
            op = "~~",
            rhs = tmp[2, i],
            user = 3L,
            free = max(pt_1$free) + 1L,
            block = b
          )
          # add group column
          if (!is.null(pt_1$group)) {
            add$group <- unique(pt_1$block[pt_1$block == b])
          }
          # add level column
          if (!is.null(pt_1$level)) {
            add$level <- unique(pt_1$level[pt_1$block == b])
          }
          # add lower column
          if (!is.null(pt_1$lower)) {
            add$lower <- as.numeric(-Inf)
          }
          # add upper column
          if (!is.null(pt_1$upper)) {
            add$upper <- as.numeric(+Inf)
          }
          pt_1 <- lav_pt_add(pt_1, add = add)
        }
      }
    } # lv.names
  } # blocks

  pt_1
}

# this function takes a 'full' SEM (measurement models + structural part)
# and returns only the structural part
#
# - what to do if we have no regressions among the latent variables?
#   -> we return all covariances among the latent variables
#
lav_pt_subset_sm <- function(pt_1 = NULL,
                                                 add_idx = FALSE,
                                                 idx_only = FALSE,
                                                 add_exo_cov = FALSE,
                                                 add_lv_int_cov = FALSE,
                                                 fixed_x = FALSE,
                                                 conditional_x = FALSE,
                                                 free_fixed_var = FALSE,
                                                 fix_exo_unit_var = FALSE,
                                                 meanstructure = FALSE,
                                                 lv_struc_only = NULL) {
  # lv_struc_only: split treatment of higher-order factors (see
  # lav_sam_lv_split()): a list (per block) with the names of the
  # higher-order factors that belong to the structural part only; their
  # factor loadings are part of the structural model, where the
  # lower-order factors play the role of the observed variables
  lv_split_flag <- length(unlist(lv_struc_only)) > 0L

  # PT
  pt_1 <- as.data.frame(pt_1, stringsAsFactors = FALSE)

  # remove any EFA related information -- new in 0.6-18
  if (!is.null(pt_1$efa)) {
    pt_1$efa <- NULL
    pt_1$est.unrotated <- NULL
    seven_idx <- which(pt_1$user == 7L & pt_1$op == "~~")
    if (length(seven_idx) > 0L) {
      pt_1$user[seven_idx] <- 0L
      pt_1$free[seven_idx] <- 1L
      pt_1$ustart[seven_idx] <- as.numeric(NA)
      pt_1$est[seven_idx] <- pt_1$est.std[seven_idx]
    }
    pt_1$est.std <- NULL
  }

  # lavpta
  lavpta <- lav_pt_attributes(pt_1)

  # nblocks
  nblocks <- lavpta$nblocks
  block_values <- lav_pt_block_values(pt_1)

  # split treatment of higher-order factors: the lower-order factors with a
  # (possibly) nonzero model-implied mean (see lav_sam_lv_split())
  lv_mean_free <- rep(list(character(0L)), nblocks)
  if (lv_split_flag && meanstructure) {
    for (g in seq_len(nblocks)) {
      lv_mean_free[[g]] <- lav_sam_lv_mean_nonzero(
        pt_1 = pt_1, block = block_values[g],
        lv_names = lavpta$vnames$lv.ind[[g]]
      )
    }
  }

  # eqs.names
  # eqs_x_names <- lavpta$vnames$eqs.x
  # eqs_y_names <- lavpta$vnames$eqs.y
  # (composites are part of the structural model too)
  lv_names <- lapply(seq_len(lavpta$nblocks), function(b) {
    c(lavpta$vnames$lv.regular[[b]], lavpta$vnames$lv.composite[[b]])
  })

  # keep rows idx
  keep_idx <- integer(0L)

  # remove not-needed measurement models
  for (g in 1:nblocks) {

    # the variables of the structural model: the variables involved in the
    # regressions, plus ALL (regular) latent variables -- a latent variable
    # that appears in no regression is still part of the structural model
    # (its variance and its covariances with the other latent variables are
    # structural parameters; before 0.7-4 such a variable was silently left
    # out, and its covariances were never estimated). In the higher-order
    # setting, the lower-order factors (lv.ind) belong to the measurement
    # part, unless they appear in a regression themselves.
    eqs_names <- unique(c(
      lavpta$vnames$eqs.x[[g]],
      lavpta$vnames$eqs.y[[g]]
    ))
    # the indicators of the composites (<~) belong to the measurement
    # part, unless they appear in a regression themselves
    ov_cind <- lavpta$vnames$ov.cind[[g]]
    if (length(ov_cind) > 0L) {
      reg_g <- which(pt_1$op == "~" & pt_1$block == block_values[g])
      ov_cind <- ov_cind[!ov_cind %in% c(pt_1$lhs[reg_g], pt_1$rhs[reg_g])]
      eqs_names <- eqs_names[!eqs_names %in% ov_cind]
    }
    lv_struc <- lv_names[[g]]
    lv_ind <- lavpta$vnames$lv.ind[[g]]
    if (length(lv_ind) > 0L && !lv_split_flag) {
      lv_struc <- lv_struc[!lv_struc %in% lv_ind]
    }
    eqs_names <- unique(c(eqs_names, lv_struc))

    # split treatment: the factor loadings of the higher-order factors
    load_idx <- integer(0L)
    if (lv_split_flag) {
      load_idx <- which(pt_1$op == "=~" & pt_1$block == block_values[g] &
        pt_1$lhs %in% lv_struc_only[[g]] &
        pt_1$rhs %in% eqs_names)
    }
    # all.names <- unique(c(
    #   eqs.names,
    #   lavpta$vnames$lv.regular[[g]]
    # ))

    # regressions
    reg_idx <- which(pt_1$op == "~" & pt_1$block == block_values[g] &
      pt_1$lhs %in% eqs_names &
      pt_1$rhs %in% eqs_names)

    # the variances
    var_idx <- which(pt_1$op == "~~" & pt_1$block == block_values[g] &
      pt_1$lhs %in% eqs_names &
      pt_1$rhs %in% eqs_names &
      pt_1$lhs == pt_1$rhs)

    # optionally covariances (exo!)
    cov_idx <- which(pt_1$op == "~~" & pt_1$block == block_values[g] &
      pt_1$lhs %in% eqs_names &
      pt_1$rhs %in% eqs_names &
      pt_1$lhs != pt_1$rhs)

    # means/intercepts
    int_idx <- which(pt_1$op == "~1" & pt_1$block == block_values[g] &
      pt_1$lhs %in% eqs_names)

    keep_idx <- c(
      keep_idx, load_idx, reg_idx, var_idx, cov_idx, int_idx
    )

    # defined/constraints
    if (any(pt_1$op %in% c("==", "<", ">", ":=", "=p="))) {
      # get the 'id' numbers and the labels involved in def/constraints
      pt2 <- pt_1
      pt2$free <- pt_1$id # use 'id' numbers instead of 'free' indices
      id <- lav_pt_con_label_id(pt2, def = TRUE)
      label <- names(id)

      # what are the row indices that we currently keep?
      free_id <- pt_1$id[keep_idx]
    }

    # defined parameters
    def_idx <- which(pt_1$op == ":=")
    if (length(def_idx) > 0L) {
      def_keep <- logical(length(def_idx))
      for (def in seq_along(def_idx)) {
        # rhs
        rhs_labels <- all.vars(as.formula(paste(
          "~",
          pt_1[def_idx[def], "rhs"]
        )))
        if (length(rhs_labels) > 0L) {
          # par id
          rhs_freeid <- id[match(rhs_labels, label)]

          # keep?
          if (all(rhs_freeid %in% free_id)) {
            def_keep[def] <- TRUE
          }
        } else { # only constants?
          def_keep[def] <- TRUE
        }
      }
      keep_idx <- c(keep_idx, def_idx[def_keep])
      # add 'id' numbers of := definitions that we keep
      free_id <- c(free_id, pt_1$id[def_idx[def_keep]])
    }

    # (in)equality constraints
    con_idx <- which(pt_1$op %in% c("==", "<", ">", "=p="))
    if (length(con_idx) > 0L) {
      con_keep <- logical(length(con_idx))
      for (con in seq_along(con_idx)) {
        lhs_keep <- FALSE
        rhs_keep <- FALSE

        # lhs
        lhs_labels <- all.vars(as.formula(paste(
          "~",
          pt_1[con_idx[con], "lhs"]
        )))
        if (length(lhs_labels) > 0L) {
          # par id
          lhs_freeid <- id[match(lhs_labels, label)]

          # keep?
          if (all(lhs_freeid %in% free_id)) {
            lhs_keep <- TRUE
          }
        } else {
          lhs_keep <- TRUE
        }

        # rhs
        rhs_labels <- all.vars(as.formula(paste(
          "~",
          pt_1[con_idx[con], "rhs"]
        )))
        if (length(rhs_labels) > 0L) {
          # par id
          rhs_freeid <- id[match(rhs_labels, label)]

          # keep?
          if (all(rhs_freeid %in% free_id)) {
            rhs_keep <- TRUE
          }
        } else {
          rhs_keep <- TRUE
        }

        if (lhs_keep && rhs_keep) {
          con_keep[con] <- TRUE
        }
      }

      keep_idx <- c(keep_idx, con_idx[con_keep])
    } # con
  } # block

  if (idx_only) {
    return(keep_idx)
  }

  pt_1 <- pt_1[keep_idx, , drop = FALSE]

  # add any missing covariances among exogenous variables
  if (add_exo_cov) {
    if (conditional_x) {
      pt_1 <- lav_pt_add_exo_cov(pt_1, ov_names_x = lavpta$vnames$ov.x)
    } else {
      pt_1 <- lav_pt_add_exo_cov(pt_1)
    }
  }

  # latent product terms with an endogenous component: add the covariances
  # between the product term and the endogenous variables that are not
  # affected by it
  if (add_lv_int_cov) {
    pt_1 <- lav_pt_add_lv_int_cov(pt_1,
      lv_int_names = lavpta$vnames$lv.interaction)
  }

  # if meanstructure, 'free' user=0 intercepts
  if (meanstructure) {
    int_idx <- which(pt_1$op == "~1" & pt_1$user == 0L & pt_1$free == 0L)
    if (lv_split_flag) {
      # split treatment of higher-order factors: the intercepts of the
      # lower-order factors, and the means/intercepts of the higher-order
      # factors, are genuine structural parameters: if they are fixed (to
      # zero) in the full model, they stay fixed
      int_idx <- int_idx[!pt_1$lhs[int_idx] %in%
        c(unlist(lavpta$vnames$lv.ind), unlist(lv_struc_only))]
      # the lower-order factors with a model-implied mean that is zero by
      # construction: their mean is fixed to zero in the measurement block
      # too; the corresponding 'sample statistic' (the estimated latent
      # mean) is zero by construction, and does not count as a sample
      # statistic: it is marked in the 'unit_var' column (see
      # lav_pt_ndat())
      zero_key <- unlist(lapply(seq_len(nblocks), function(g) {
        nm <- lavpta$vnames$lv.ind[[g]]
        nm <- nm[!nm %in% lv_mean_free[[g]]]
        if (length(nm) > 0L) paste(block_values[g], nm) else character(0L)
      }))
      zero_idx <- which(pt_1$op == "~1" & pt_1$free == 0L &
                        paste(pt_1$block, pt_1$lhs) %in% zero_key)
      if (length(zero_idx) > 0L) {
        if (is.null(pt_1$unit_var)) {
          pt_1$unit_var <- integer(nrow(pt_1))
        }
        pt_1$unit_var[zero_idx] <- 1L
      }
    }
    if (conditional_x) {
      # the moments of the exogenous covariates are not modeled under
      # conditional.x: keep their intercepts fixed (exo)
      int_idx <- int_idx[!pt_1$lhs[int_idx] %in% unlist(lavpta$vnames$ov.x)]
    }
    if (length(int_idx) > 0L) {
      pt_1$free[int_idx] <- max(pt_1$free) + seq_along(int_idx)
      pt_1$ustart[int_idx] <- as.numeric(NA)
      pt_1$user[int_idx] <- 3L
    }
  }

  # if fixed.x = FALSE, remove all remaining (free) exo=1 elements
  if (!fixed_x) {
    exo_idx <- which(pt_1$exo != 0L)
    if (length(exo_idx) > 0L) {
      pt_1$exo[exo_idx] <- 0L
      pt_1$user[exo_idx] <- 3L
      pt_1$free[exo_idx] <- max(pt_1$free) + seq_along(exo_idx)
    }

  } else if (conditional_x) {
    # don't change exo column!
  } else {
    # first, wipe out exo column
    exo_idx <- which(pt_1$exo != 0L)
    if (length(exo_idx) > 0L) {
      pt_1$exo[exo_idx] <- 0L
    }

    # keep ov.x as in global model!
    for (g in 1:nblocks) {
      # ov.names.x <- lav_pt_vnames(PT,
      #   type = "ov.x",
      #   block = block.values[g]
      # )
      ov_names_x <- lavpta$vnames$ov.x[[g]]
      if (length(ov_names_x) == 0L) {
        next
      }

      # 1. variances/covariances
      exo_var_idx <- which(
        pt_1$op == "~~" &
          pt_1$block == block_values[g] &
          pt_1$rhs %in% ov_names_x &
          pt_1$lhs %in% ov_names_x &
          pt_1$user %in% c(0L, 3L)
      )
      if (length(exo_var_idx) > 0L) {
        pt_1$ustart[exo_var_idx] <- as.numeric(NA) # to be overridden
        pt_1$free[exo_var_idx] <- 0L
        pt_1$exo[exo_var_idx] <- 1L
        pt_1$user[exo_var_idx] <- 3L
      }

      # 2. intercepts
      exo_int_idx <- which(
        pt_1$op == "~1" &
          pt_1$block == block_values[g] &
          pt_1$lhs %in% ov_names_x &
          pt_1$user == 0L
      )
      if (length(exo_int_idx) > 0L) {
        pt_1$ustart[exo_int_idx] <- as.numeric(NA) # to be overridden
        pt_1$free[exo_int_idx] <- 0L
        pt_1$exo[exo_int_idx] <- 1L
        pt_1$user[exo_int_idx] <- 3L
      }
    } # blocks
  } # fixed.x

  # if conditional.x, check if we have 'additional' ov.x variables
  # that were not ov.x in the global model
  if (conditional_x) {
    for (b in 1:nblocks) {
      global_ov_x <- lavpta$vnames$ov.x[[b]]
      local_ov_x <- lav_pt_vnames(pt_1, type = "ov.x",
        block = block_values[b]
      )
      extra_idx <- which(!local_ov_x %in% global_ov_x)
      if (length(extra_idx) > 0L) {
        extra_ov_names <- local_ov_x[extra_idx]
        for (i in seq_along(extra_idx)) {
          add <- list(
            lhs = extra_ov_names[i],
            op = "~",
            rhs = global_ov_x[1],
            user = 3L,
            free = 0L,
            block = b,
            ustart = 0,
            exo = 1L
          )
          # add group column
          if (!is.null(pt_1$group)) {
            add$group <- unique(pt_1$block[pt_1$block == b])
          }
          # add level column
          if (!is.null(pt_1$level)) {
            add$level <- unique(pt_1$level[pt_1$block == b])
          }
          # add lower column
          if (!is.null(pt_1$lower)) {
            add$lower <- as.numeric(-Inf)
          }
          # add upper column
          if (!is.null(pt_1$upper)) {
            add$upper <- as.numeric(+Inf)
          }
          pt_1 <- lav_pt_add(pt_1, add = add)
        } # i
      } # extra.idx
    } # b
  } # conditional.x

  # if free.fixed.var, free up all 'fixed (to unity)' variances
  # composites (<~): in the structural part, a composite is an observed
  # variable, and its (residual) variance is a free parameter; in the full
  # model, this variance is a function of the weights (user = 3: it is not
  # a parameter of the full model)
  comp_var_idx <- which(pt_1$op == "~~" & pt_1$lhs == pt_1$rhs &
                        pt_1$free == 0L & pt_1$user == 0L &
                        pt_1$lhs %in% unlist(lavpta$vnames$lv.composite))
  if (length(comp_var_idx) > 0L) {
    pt_1$free[comp_var_idx] <- max(pt_1$free) + seq_along(comp_var_idx)
    pt_1$ustart[comp_var_idx] <- as.numeric(NA)
    pt_1$user[comp_var_idx] <- 3L
    if (!is.null(pt_1$lower)) {
      pt_1$lower[comp_var_idx] <- -Inf
    }
    if (!is.null(pt_1$upper)) {
      pt_1$upper[comp_var_idx] <- +Inf
    }
  }

  # free_fixed_var: the variances that are fixed to unity (std.lv = TRUE).
  # In the SAM approach, the TOTAL variance of a standardized latent
  # variable is one. For an endogenous variable, this implies that its
  # residual variance is a free parameter of the structural part. For an
  # exogenous variable, the variance itself is one: if fix_exo_unit_var =
  # TRUE, it stays fixed, and it is marked in the 'unit_var' column: the
  # corresponding sample statistic (the variance of a standardized
  # variable) is one by construction, and does not count as a sample
  # statistic (see lav_pt_ndat()). If fix_exo_unit_var = FALSE, these
  # variances are freed too (always the case before 0.7-4): if the
  # structural part restricts the covariances between the latent variables,
  # they are then no longer equal to one.
  if (free_fixed_var) {
    fixed_var_idx <- which(pt_1$op == "~~" & pt_1$lhs == pt_1$rhs &
                       pt_1$free == 0 & pt_1$user == 0L & pt_1$ustart == 1)
    if (length(fixed_var_idx) > 0L) {
      # endogenous (in the same block)?
      reg_key <- paste(pt_1$block, pt_1$lhs)[pt_1$op == "~"]
      endo_flag <- paste(pt_1$block[fixed_var_idx],
                         pt_1$lhs[fixed_var_idx]) %in% reg_key
      if (!fix_exo_unit_var) {
        endo_flag[] <- TRUE
      }
      unit_var_idx <- fixed_var_idx[!endo_flag]
      fixed_var_idx <- fixed_var_idx[endo_flag]
      if (length(unit_var_idx) > 0L) {
        if (is.null(pt_1$unit_var)) {
          pt_1$unit_var <- integer(nrow(pt_1))
        }
        pt_1$unit_var[unit_var_idx] <- 1L
      }
    }
    if (length(fixed_var_idx) > 0L) {
      pt_1$free[fixed_var_idx] <- max(pt_1$free) + seq_along(fixed_var_idx)
      pt_1$ustart[fixed_var_idx] <- as.numeric(NA)
      # reset any stale bounds: when the parent partable carries bounds
      # columns (explicit inequality constraints, bounds=), a FIXED
      # parameter has lower == upper == its fixed value; keeping that
      # lower bound after freeing pins the (residual) variance at 1
      if (!is.null(pt_1$lower)) {
        pt_1$lower[fixed_var_idx] <- -Inf
      }
      if (!is.null(pt_1$upper)) {
        pt_1$upper[fixed_var_idx] <- +Inf
      }
    }
  }

  # clean up
  pt_1 <- lav_pt_complete(pt_1)

  if (add_idx) {
    attr(pt_1, "idx") <- keep_idx
  }

  pt_1
}

# NOTE: only within same level
lav_pt_add_exo_cov <- function(pt_1, ov_names_x = NULL) {
  # PT
  pt_1 <- as.data.frame(pt_1, stringsAsFactors = FALSE)

  # lavpta
  lavpta <- lav_pt_attributes(pt_1)

  # nblocks
  nblocks <- lavpta$nblocks
  block_values <- lav_pt_block_values(pt_1)


  # ov.names.x: list with element per block
  if (is.null(ov_names_x)) {
    ov_names_x <- lavpta$vnames$ov.x
  } else if (!is.list(ov_names_x)) {
    ov_names_x <- rep(list(ov_names_x), nblocks)
  }

  # remove ov.names.x if not present at same level/block
  if (nblocks > 1L) {
    for (b in seq_len(nblocks)) {
      rm_idx <- which(!ov_names_x[[b]] %in% lavpta$vnames$ov.x[[b]])
      if (length(rm_idx) > 0L) {
        ov_names_x[[b]] <- ov_names_x[[b]][-rm_idx]
      }
    } # b
  }

  # add covariances among latent variables
  for (b in seq_len(nblocks)) {
    if (length(ov_names_x[[b]]) > 1L) {
      tmp <- utils::combn(ov_names_x[[b]], 2L)
      for (i in seq_len(ncol(tmp))) {
        # already present?
        cov1_idx <- which(pt_1$op == "~~" &
          pt_1$block == block_values[b] &
          pt_1$lhs == tmp[1, i] & pt_1$rhs == tmp[2, i])
        cov2_idx <- which(pt_1$op == "~~" &
          pt_1$block == block_values[b] &
          pt_1$lhs == tmp[2, i] & pt_1$rhs == tmp[1, i])

        # if not, add
        if (length(c(cov1_idx, cov2_idx)) == 0L) {
          add <- list(
            lhs = tmp[1, i],
            op = "~~",
            rhs = tmp[2, i],
            user = 3L,
            free = max(pt_1$free) + 1L,
            block = b,
            ustart = as.numeric(NA)
          )
          # add group column
          if (!is.null(pt_1$group)) {
            add$group <- unique(pt_1$block[pt_1$block == b])
          }
          # add level column
          if (!is.null(pt_1$level)) {
            add$level <- unique(pt_1$level[pt_1$block == b])
          }
          # add lower column
          if (!is.null(pt_1$lower)) {
            add$lower <- as.numeric(-Inf)
          }
          # add upper column
          if (!is.null(pt_1$upper)) {
            add$upper <- as.numeric(+Inf)
          }
          pt_1 <- lav_pt_add(pt_1, add = add)
        }
      }
    } # ov.names.x
  } # blocks

  pt_1
}

# latent product terms (eg m:x) with an endogenous component (eg m ~ x)
#
# In the structural part, a product term is an 'exogenous' variable: it
# covaries freely with the other exogenous variables, but its covariance
# with an endogenous variable is implied by the regressions. If one of its
# components (say, m) is endogenous itself, the product term is a function
# of the disturbance of m (and of the disturbances of the variables that
# affect m). Assuming that the product term is uncorrelated with these
# disturbances, or with any disturbance that is correlated with them, is a
# restriction that has nothing to do with the structural model: it only
# holds if the third-order moments of the disturbances vanish, and if the
# means of the components are zero (if they are not, eg marker.int.zero =
# TRUE, the covariance between m:x and the disturbance of m contains the
# term mean(x) * var(disturbance of m), even for normal data). Therefore,
# we add the (free) covariance between the product term and (the
# disturbance of) every endogenous variable that is not a descendant of the
# product term (user = 3: these covariances are not parameters of the full
# model).
#
# - the descendants of the product term (the variables that are affected,
#   directly or indirectly, by the product term) are skipped: their
#   covariance with the product term is implied by the structural model
#   (eg full mediation)
# - nothing is added for a product term without an endogenous component
# - a covariance that is already in the parameter table (free or fixed) is
#   left untouched
#
# lv_int_names: list with the names of the product terms (per block)
lav_pt_add_lv_int_cov <- function(pt_1, lv_int_names = NULL) {
  if (length(unlist(lv_int_names)) == 0L) {
    return(pt_1)
  }

  # PT
  pt_1 <- as.data.frame(pt_1, stringsAsFactors = FALSE)
  block_values <- lav_pt_block_values(pt_1)

  for (b in seq_along(block_values)) {
    block_idx <- which(pt_1$block == block_values[b])
    reg_idx <- block_idx[pt_1$op[block_idx] == "~"]
    eqs_y <- unique(pt_1$lhs[reg_idx])
    # directed edges: from -> to (including the loadings of the
    # higher-order factors, if any)
    load_idx <- block_idx[pt_1$op[block_idx] == "=~"]
    edge_from <- c(pt_1$rhs[reg_idx], pt_1$lhs[load_idx])
    edge_to <- c(pt_1$lhs[reg_idx], pt_1$rhs[load_idx])
    # only the product terms that are part of the structural model
    int_names <- lv_int_names[[b]]
    int_names <- int_names[int_names %in% pt_1$rhs[reg_idx]]
    for (int_name in int_names) {
      # at least one endogenous component?
      comp_names <- unique(strsplit(int_name, ":", fixed = TRUE)[[1L]])
      if (!any(comp_names %in% eqs_y)) {
        next
      }
      # descendants of the product term
      desc_names <- character(0L)
      new_names <- int_name
      while (length(new_names) > 0L) {
        new_names <- unique(edge_to[edge_from %in% new_names])
        new_names <- new_names[!new_names %in% desc_names]
        desc_names <- c(desc_names, new_names)
      }
      endo_names <- eqs_y[!eqs_y %in% c(desc_names, int_name)]
      for (endo_name in endo_names) {
        # already present?
        cov_idx <- block_idx[pt_1$op[block_idx] == "~~"]
        if (any((pt_1$lhs[cov_idx] == endo_name &
                 pt_1$rhs[cov_idx] == int_name) |
                (pt_1$lhs[cov_idx] == int_name &
                 pt_1$rhs[cov_idx] == endo_name))) {
          next
        }
        add <- list(
          lhs = endo_name,
          op = "~~",
          rhs = int_name,
          user = 3L,
          free = max(pt_1$free) + 1L,
          block = block_values[b],
          ustart = as.numeric(NA)
        )
        if (!is.null(pt_1$group)) {
          add$group <- pt_1$group[block_idx[1L]]
        }
        if (!is.null(pt_1$level)) {
          add$level <- pt_1$level[block_idx[1L]]
        }
        if (!is.null(pt_1$lower)) {
          add$lower <- as.numeric(-Inf)
        }
        if (!is.null(pt_1$upper)) {
          add$upper <- as.numeric(+Inf)
        }
        pt_1 <- lav_pt_add(pt_1, add = add)
      }
    }
  }

  pt_1
}
