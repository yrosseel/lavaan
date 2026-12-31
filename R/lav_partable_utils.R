# what are the block values (not necessarily integers)
lav_pt_block_values <- function(partable) {
  if (is.null(partable$block)) {
    block_values <- 1L
  } else {
    # always integers
    tmp <- partable$block[partable$block > 0L & # non-zero only
      !partable$op %in% c("==", "<", ">", ":=", "=p=")]
    block_values <- unique(na.omit(tmp)) # could be, eg, '2' only
  }

  block_values
}

# guess number of blocks from a partable
lav_pt_nblocks <- function(partable) {
  length(lav_pt_block_values(partable))
}

# what are the group values (not necessarily integers)
lav_pt_group_values <- function(partable) {
  # FLAT?
  if (any(partable$op == ":")) {
    colon_idx <- which(partable$op == ":" &
      tolower(partable$lhs) == "group")
    if (length(colon_idx) > 0L) {
      group_values <- unique(partable$rhs[colon_idx])
    }
    # regular partable
  } else if (is.null(partable$group)) {
    group_values <- 1L
  } else if (is.numeric(partable$group)) {
    tmp <- partable$group[partable$group > 0L &
      !partable$op %in% c("==", "<", ">", ":=", "=p=")]
    group_values <- unique(na.omit(tmp))
  } else { # character
    tmp <- partable$group[nchar(partable$group) > 0L &
      !partable$op %in% c("==", "<", ">", ":=", "=p=")]
    group_values <- unique(na.omit(tmp))
  }

  group_values
}

# guess number of groups from a partable
lav_pt_ngroups <- function(partable) {
  length(lav_pt_group_values(partable))
}

# what are the level values (not necessarily integers)
lav_pt_level_values <- function(partable) {
  # FLAT?
  if (any(partable$op == ":")) {
    colon_idx <- which(partable$op == ":" &
      tolower(partable$lhs) == "level")
    level_values <- integer(0L)
    if (length(colon_idx) > 0L) {
      level_values <- unique(partable$rhs[colon_idx])
    }
    # regular partable
  } else if (is.null(partable$level)) {
    level_values <- 1L
  } else if (is.numeric(partable$level)) {
    tmp <- partable$level[partable$level > 0L &
      !partable$op %in% c("==", "<", ">", ":=", "=p=")]
    level_values <- unique(na.omit(tmp))
  } else { # character
    tmp <- partable$level[nchar(partable$level) > 0L &
      !partable$op %in% c("==", "<", ">", ":=", "=p=")]
    level_values <- unique(na.omit(tmp))
  }

  level_values
}

# guess number of levels from a partable
lav_pt_nlevels <- function(partable) {
  length(lav_pt_level_values(partable))
}

# efa sets values
lav_pt_efa_values <- function(partable) {
  if (is.null(partable$efa)) {
    efa_values <- character(0L)
  } else { # should be character
    tmp_efa <- as.character(partable$efa)
    tmp <- tmp_efa[nchar(tmp_efa) > 0L &
      !partable$op %in% c("==", "<", ">", ":=", "=p=")]
    efa_values <- unique(na.omit(tmp))
  }

  efa_values
}

# number of efa sets from a partable
lav_pt_nefa <- function(partable) {
  length(lav_pt_efa_values(partable))
}




# number of sample statistics per block
lav_pt_ndat <- function(partable) {
  # global
  meanstructure <- any(partable$op == "~1")
  fixed_x <- any(partable$exo > 0L & partable$free == 0L)
  conditional_x <- any(partable$exo > 0L & partable$op == "~")
  categorical <- any(partable$op == "|")
  composites <- any(partable$op == "<~")
  correlation <- any(partable$op == "~*~")
  if (categorical) {
    meanstructure <- TRUE
  }

  # blocks
  nblocks <- lav_pt_nblocks(partable)
  nlevels <- lav_pt_nlevels(partable)
  ndat <- integer(nblocks)

  for (b in seq_len(nblocks)) {
    # how many observed variables in this block?
    if (conditional_x) {
      ov_names <- lav_pt_vnames(partable, "ov.nox", block = b)
    } else {
      ov_names <- lav_pt_vnames(partable, "ov", block = b)
    }
    nvar <- length(ov_names)

    # pstar
    pstar <- nvar * (nvar + 1) / 2
    if (meanstructure) {
      pstar <- pstar + nvar

      # no meanstructure if within level, except ov.x which is not
      # decomposed
      if (nlevels > 1L && (b %% nlevels) == 1L) {
        # all zero
        pstar <- pstar - nvar

        # the other blocks (levels) of the same group; not the blocks of
        # the other groups: there, a within-only variable is part of the
        # within block too
        other_blocks <- b + seq_len(nlevels - 1L)

        # except within-only 'y'
        ov_names_y <- lav_pt_vnames(partable, "ov.nox", block = b)
        ov_names_y2 <- unlist(lav_pt_vnames(partable, "ov",
          block = other_blocks
        ))
        ov_names_y <- ov_names_y[!ov_names_y %in% ov_names_y2]
        if (length(ov_names_y) > 0L) {
          pstar <- pstar + length(ov_names_y)
        }

        # except within-only 'x' (unless fixed.x)
        ov_names_x <- lav_pt_vnames(partable, "ov.x", block = b)
        ov_names_x2 <- unlist(lav_pt_vnames(partable, "ov",
          block = other_blocks
        ))
        ov_names_x <- ov_names_x[!ov_names_x %in% ov_names_x2]
        if (!fixed_x && length(ov_names_x) > 0L) {
          pstar <- pstar + length(ov_names_x)
        }
      }
    }

    ndat[b] <- pstar

    # correction for fixed.x?
    if (!conditional_x && fixed_x) {
      ov_names_x <- lav_pt_vnames(partable, "ov.x", block = b)
      nvar_x <- length(ov_names_x)
      pstar_x <- nvar_x * (nvar_x + 1) / 2
      if (meanstructure) {
        if (nlevels > 1L && (b %% nlevels) == 1L) {
          # do nothing, they are already removed
        } else {
          pstar_x <- pstar_x + nvar_x
        }
      }
      # only the x-covariances that are actually in the parameter table
      # are fixed to their sample values; x-covariances that are absent
      # (eg the independence model when baseline.fixed.x.free.cov =
      # FALSE) are constrained to zero, and hence remain (testable)
      # sample statistics
      if (nvar_x > 1L) {
        x_cov_idx <- which(partable$block == b &
          partable$op == "~~" &
          partable$lhs %in% ov_names_x &
          partable$rhs %in% ov_names_x &
          partable$lhs != partable$rhs)
        x_cov_pairs <- unique(paste(
          pmin(partable$lhs[x_cov_idx], partable$rhs[x_cov_idx]),
          pmax(partable$lhs[x_cov_idx], partable$rhs[x_cov_idx])
        ))
        n_absent <- nvar_x * (nvar_x - 1) / 2 - length(x_cov_pairs)
        pstar_x <- pstar_x - n_absent
      }
      ndat[b] <- ndat[b] - pstar_x
    }

    # composites?
    if (composites) {
      ov_cind <- lav_pt_vnames(partable, "ov.cind", block = b)
      covar_idx <- which(partable$block == b &
                         partable$op == "~~" &
                         partable$lhs %in% ov_cind &
                         partable$rhs %in% ov_cind &
                         partable$free == 0L)
      # correlation structures: the indicator VARIANCE moments are
      # already accounted for -- a FIXED ~*~ row subtracts them via the
      # correlation correction below, a FREE ~*~ row (Delta-augmented ML)
      # fits them -- so only the fixed indicator COVARIANCES remove a
      # sample statistic here
      if (correlation && !categorical && length(covar_idx) > 0L) {
        scaled_ov <- partable$lhs[partable$op == "~*~" &
                                  partable$block == b]
        drop_idx <- which(partable$lhs[covar_idx] ==
                          partable$rhs[covar_idx] &
                          partable$lhs[covar_idx] %in% scaled_ov)
        if (length(drop_idx) > 0L) {
          covar_idx <- covar_idx[-drop_idx]
        }
      }
      ndat[b] <- ndat[b] - length(covar_idx)
    }

    # correction for ordinal data?
    if (categorical) {
      ov_names_x <- lav_pt_vnames(partable, "ov.x", block = b)
      nexo <- length(ov_names_x)
      ov_ord <- lav_pt_vnames(partable, "ov.ord", block = b)
      nvar_ord <- length(ov_ord)
      th <- lav_pt_vnames(partable, "th", block = b)
      nth <- length(th)
      if (nlevels > 1L) {
        # two-level categorical (theta parameterization):
        if ((b %% nlevels) == 1L) {
          # within level: no variances for the ordinal variables (fixed
          # to 1); the means were never counted; the thresholds are
          # between-level statistics
          ndat[b] <- ndat[b] - nvar_ord
        } else {
          # between level: no means for the ordinal variables (fixed to
          # 0), but additional thresholds; the between variances of the
          # ordinal variables ARE statistics
          ndat[b] <- ndat[b] - nvar_ord
          ndat[b] <- ndat[b] + nth
        }
        # add slopes (conditional.x): per block, every 'y' variable is
        # regressed on the block's exogenous covariates
        if (conditional_x) {
          ndat[b] <- ndat[b] + (nvar * nexo)
        }
      } else {
        # no variances
        ndat[b] <- ndat[b] - nvar_ord
        # no means
        ndat[b] <- ndat[b] - nvar_ord
        # but additional thresholds
        ndat[b] <- ndat[b] + nth
        # add slopes
        if (conditional_x) {
          ov_names_x <- lav_pt_vnames(partable, "ov.x", block = b)
          nexo <- length(ov_names_x)
          ndat[b] <- ndat[b] + (nvar * nexo)
        }
      }
    }

    # correction for correlation not categorical: every variable that is
    # standardized to unit variance (i.e. has a FIXED '~*~' scaling row)
    # removes one sample statistic. For a 'partial' correlation structure
    # this is a subset of the variables, so count the '~*~' rows rather
    # than 'nvar'. FREE '~*~' rows (the Delta-augmented ML mode) are ordinary
    # scale parameters in the full moment space: nothing is removed (the
    # extra parameters are counted in npar instead; the df are the same).
    if (correlation && !categorical) {
      cor_delta <- partable$op == "~*~" & partable$block == b &
                   partable$free == 0L
      if (!conditional_x && fixed_x) {
        # the fixed.x correction above already removed the full x-block
        # (including the x variances): do not subtract the scaling rows
        # of the x variables a second time
        ov_names_x <- lav_pt_vnames(partable, "ov.x", block = b)
        cor_delta <- cor_delta & !(partable$lhs %in% ov_names_x)
      }
      ndat[b] <- ndat[b] - sum(cor_delta)
    }

    # variances that are fixed to unity, where the corresponding sample
    # statistic is one by construction (the 'unit_var' column; used by
    # sam() for the standardized exogenous latent variables of the
    # structural part, see lav_pt_subset_sm()): they remove a sample
    # statistic; the same holds for the intercepts that are fixed to zero,
    # where the corresponding sample statistic (a mean) is zero by
    # construction (the lower-order factors of a higher-order model, when
    # they define the measurement blocks of sam())
    if (!is.null(partable$unit_var)) {
      ndat[b] <- ndat[b] - sum(partable$block == b &
        ((partable$op == "~~" & partable$lhs == partable$rhs) |
         partable$op == "~1") &
        partable$free == 0L & partable$unit_var == 1L)
    }

    # correction for conditional.x not categorical
    if (conditional_x && !categorical) {
      ov_names_x <- lav_pt_vnames(partable, "ov.x", block = b)
      nexo <- length(ov_names_x)
      # add slopes
      ndat[b] <- ndat[b] + (nvar * nexo)
    }

    # correction for group proportions?
    group_idx <- which(partable$lhs == "group" &
      partable$op == "%" &
      partable$block == b)
    if (length(group_idx) > 0L) {
      # ndat <- ndat + (length(group.idx) - 1L) # G - 1 (sum to one)
      ndat[b] <- ndat[b] + 1L # poisson: each cell a parameter
    }
  } # blocks

  # sum over all blocks
  sum(ndat)
}

# total number of free parameters (ignoring equality constraints)
lav_pt_npar <- function(partable) {
  # we only assume non-zero values
  npar <- length(which(partable$free > 0L))
  npar
}

# global degrees of freedom: ndat - npar
# ignoring constraints! (not very useful)
#
# we need to find the rank of con.jac to find the exact amount
# of non-redundant equality constraints (this is done in lav_test.R)
lav_pt_df <- function(partable) {
  npar <- lav_pt_npar(partable)
  ndat <- lav_pt_ndat(partable)

  # degrees of freedom
  df <- ndat - npar

  as.integer(df)
}

# check order of covariances: we only fill the upper.tri
# therefore, we 'switch' lhs & rhs if they appear in the wrong order
lav_pt_covariance_reorder <- function(partable,
                                            ov_names = NULL,
                                            lv_names = NULL) {
  # shortcut
  cov_idx <- which(partable$op == "~~" & partable$lhs != partable$rhs)
  if (length(cov_idx) == 0L) {
    # nothing to do
    return(partable)
  }

  # get names
  if (is.null(ov_names)) {
    ov_names <- lav_pt_vnames(partable, "ov")
  } else {
    ov_names <- unlist(ov_names)
  }
  if (is.null(lv_names)) {
    lv_names <- lav_pt_vnames(partable, "lv")
    # add random slopes (if any)
    if (!is.null(partable$rv) && any(nchar(partable$rv) > 0L)) {
      rv_names <- unique(partable$rv[nchar(partable$rv) > 0L])
      lv_names <- c(lv_names, rv_names)
    }
  } else {
    lv_names <- unlist(lv_names)
  }
  lv_ov_names <- c(lv_names, ov_names)

  # identify wrong ordering
  lhs_idx <- match(partable$lhs[cov_idx], lv_ov_names)
  rhs_idx <- match(partable$rhs[cov_idx], lv_ov_names)
  swap_idx <- cov_idx[lhs_idx > rhs_idx]

  if (length(swap_idx) == 0L) {
    # nothing to do
    return(partable)
  }

  # swap!
  tmp <- partable$lhs[swap_idx]
  partable$lhs[swap_idx] <- partable$rhs[swap_idx]
  partable$rhs[swap_idx] <- tmp

  partable
}

# add a single parameter to an existing parameter table
lav_pt_add <- function(partable = NULL, add = list()) {
  # treat partable as list, not as a data.frame
  partable <- as.list(partable)

  # number of elements
  nel <- length(partable$lhs)

  # add copy of last row
  for (c in seq_along(partable)) {
    if (names(partable)[c] == "lag") {
      # indexed names: no lag unless given
      partable[[c]][nel + 1] <- NA_integer_
    } else if (is.integer(partable[[c]][[1]])) {
      if (partable[[c]][nel] == 0L) {
        partable[[c]][nel + 1] <- 0L
      } else if (partable[[c]][nel] == 1L) {
        partable[[c]][nel + 1] <- 1L
      } else {
        partable[[c]][nel + 1] <- partable[[c]][nel] + 1L
      }
    } else if (is.character(partable[[c]][[1]])) {
      partable[[c]][nel + 1] <- ""
    } else if (is.numeric(partable[[c]][[1]])) {
      partable[[c]][nel + 1] <- 0
    } else {
      partable[[c]][nel + 1] <- partable[[c]][nel]
    }

    # replace
    if (names(partable)[c] %in% names(add)) {
      partable[[c]][nel + 1] <- add[[names(partable)[c]]]
    }
  }

  partable
}


# look for p2-row-idx of p1 elements
# p1 is usually a subset of p2
# return NA if not found
lav_pt_map_id_p1_in_p2 <- function(p1, p2, stopifnotfound = TRUE,
                                         exclude_nonpar = TRUE) {
  # check if we have a 'block' column (in both p1 and p2)
  if (is.null(p1$block)) {
    if (is.null(p1$group)) {
      p1$block <- rep.int(1L, length(p1$lhs))
    } else {
      p1$block <- p1$group
    }
  }
  if (is.null(p2$block)) {
    if (is.null(p2$group)) {
      p2$block <- rep.int(1L, length(p2$lhs))
    } else {
      p2$block <- p2$group
    }
  }

  # ALL rows from p1, or only 'parameters'?
  if (exclude_nonpar) {
    # get all parameters that have a '.p*' plabel
    # (they exclude "==", "<", ">", ":=")
    p1_idx <- grep(".p", p1$plabel, fixed = TRUE)
  } else {
    # all of it
    # note: block should be '0' in both p1 and p2
    p1_idx <- seq_along(p1$lhs)
  }
  np1 <- length(p1_idx)

  # return p2.id
  p2_id <- integer(np1)

  # check every parameter in p1
  for (i in seq_len(np1)) {
    # identify parameter in p1
    lhs <- p1$lhs[i]
    op <- p1$op[i]
    rhs <- p1$rhs[i]
    block <- p1$block[i]

    # search for corresponding parameter in p2
    p2_idx <- which(p2$lhs == lhs & p2$op == op & p2$rhs == rhs &
      p2$block == block)

    # found?
    if (length(p2_idx) == 0L) {
      if (stopifnotfound) {
        lav_msg_stop(gettext("parameter in p1 not found in p2:"),
          paste(lhs, op, rhs, "(block = ", block, ")", sep = " ")
        )
      } else {
        p2_id[i] <- as.integer(NA)
      }
    } else {
      p2_id[i] <- p2_idx
    }
  }

  p2_id
}

# adapt a (full) parameter table to the conditional.x
# setting (the parameter table may have been created with the other setting,
# for example parTable(fit)):
#
# - conditional.x = TRUE: the regressions on the exogenous covariates have
#   exo == 1 (they are elements of the GAMMA matrix), and the moments of the
#   covariates are fixed
# - conditional.x = FALSE: all regressions have exo == 0 (BETA matrix)
lav_pt_adapt_condx <- function(partable = NULL, conditional_x = FALSE) {
  if (is.null(partable$exo)) {
    return(partable)
  }
  reg_idx <- which(partable$op == "~")
  if (length(reg_idx) == 0L) {
    return(partable)
  }

  # conditional.x = FALSE
  if (!conditional_x) {
    partable$exo[reg_idx] <- 0L
    return(partable)
  }

  # conditional.x = TRUE
  # (nothing to do if the parameter table was created with this setting)
  if (any(partable$exo[reg_idx] == 1L)) {
    return(partable)
  }
  if (!any(partable$op == "~1")) {
    lav_msg_stop(gettext(
      "The parameter table does not contain any intercepts or means (~1), but
       a mean structure is needed if conditional_x = TRUE."))
  }
  block <- partable$block
  if (is.null(block)) {
    block <- rep(1L, length(partable$lhs))
  }
  ov_names_x <- lav_pt_vnames(partable, "ov.x",
                              block = seq_len(lav_pt_nblocks(partable)))
  if (!is.list(ov_names_x)) {
    ov_names_x <- list(ov_names_x)
  }
  fix_idx <- integer(0L)
  for (b in seq_along(ov_names_x)) {
    x_b <- ov_names_x[[b]]
    partable$exo[reg_idx[block[reg_idx] == b &
                           partable$rhs[reg_idx] %in% x_b]] <- 1L
    x_idx <- which(block == b & partable$lhs %in% x_b &
      (partable$op == "~1" |
         (partable$op == "~~" & partable$rhs %in% x_b)))
    partable$exo[x_idx] <- 1L
    fix_idx <- c(fix_idx, x_idx[partable$free[x_idx] > 0L])
  }
  # the moments of the covariates are not model parameters
  if (length(fix_idx) > 0L) {
    partable$free[fix_idx] <- 0L
    if (!is.null(partable$ustart)) {
      partable$ustart[fix_idx] <- as.numeric(NA)
    }
    free_val <- sort(unique(partable$free[partable$free > 0L]))
    free_idx <- which(partable$free > 0L)
    partable$free[free_idx] <- match(partable$free[free_idx], free_val)
  }

  partable
}
