# auxiliary (aux=) variable handling and, more generally, the "extra observed
# variable" channel: observed variables that are read from the data and enter
# the sample statistics, but are NOT part of the user-specified model and never
# show up in the model-implied summary statistics. This channel is carried by
# the lavData@aux / lavData@ov.names.aux slots. It is currently used for:
#
#  - auxiliary variables (aux=), to make the missing-at-random assumption more
#    plausible under missing data (see below); and
#
#  - external instruments for estimator = "IV": instruments supplied with the
#    |~ operator that are not otherwise part of the model. They must be read
#    from the data so that their covariances with the model variables are
#    available to the 2SLS estimator, but they must not enter the model-implied
#    moments / degrees of freedom (see lav_iv_external_names() below and the
#    augmented-covariance handling in lav_sem_miiv.R).
#
# auxiliary variables are observed variables that are NOT part of the
# user-specified model. They are used to make the missing-at-random (MAR)
# assumption more plausible under missing data. Two mechanisms are supported:
#
#  - missing = "two.stage" / "robust.two.stage": the auxiliary variables are
#    included in the first-stage EM run that estimates the saturated moments
#    the model is fitted to (see lav_samplestats.R); the model estimates are
#    therefore affected. (Handled via the lavData@aux channel + the EM code.)
#
#  - missing = "ml" / "fiml" (full-information ML): the auxiliary variables
#    are added to the model as a block of "saturated correlates" (Graham,
#    2003): each auxiliary variable is freely correlated with every other
#    auxiliary variable, with every model observed variable, and has a free
#    mean. The (enlarged) model is then estimated with casewise FIML, so the
#    auxiliary variables affect both the point estimates and the standard
#    errors, while leaving the model degrees of freedom unchanged. The
#    auxiliary parameters are nuisance parameters and are hidden from the
#    default output. (Handled by the functions below.)

# clean up the user-supplied aux= names: drop names that are not found in the
# data, that are model (observed) variables, or that are binary or
# ordered/categorical (not supported). Returns a character vector of the
# (continuous) auxiliary variable names that can be used.
lav_aux_clean_names <- function(aux      = NULL,
                                data     = NULL,
                                ov_names = NULL,
                                ordered  = NULL) {
  if (is.null(aux)) {
    return(character(0L))
  }
  if (!is.character(aux)) {
    lav_msg_stop(gettext("aux= argument must be a character vector."))
  }
  aux <- unique(aux[nchar(aux) > 0L])
  if (length(aux) == 0L) {
    return(character(0L))
  }

  # we need raw data
  if (is.null(data) || !(is.data.frame(data) || is.matrix(data))) {
    return(character(0L))
  }
  data_names <- if (is.data.frame(data)) names(data) else colnames(data)

  # 1) drop aux names that are not found in the data
  bad_idx <- which(!aux %in% data_names)
  if (length(bad_idx) > 0L) {
    lav_msg_warn(gettextf(
      "auxiliary (aux) variable(s) not found in the data and ignored: %s",
      paste(aux[bad_idx], collapse = " ")))
    aux <- aux[-bad_idx]
  }
  if (length(aux) == 0L) {
    return(character(0L))
  }

  # 2) drop aux names that are model (observed) variables
  model_ov <- unique(unlist(ov_names))
  bad_idx <- which(aux %in% model_ov)
  if (length(bad_idx) > 0L) {
    lav_msg_note(gettextf(
      "auxiliary (aux) variable(s) are also model variables and ignored
       as auxiliary: %s", paste(aux[bad_idx], collapse = " ")))
    aux <- aux[-bad_idx]
  }
  if (length(aux) == 0L) {
    return(character(0L))
  }

  # 3) drop binary or ordered/categorical aux variables
  cat_flag <- logical(length(aux))
  for (i in seq_along(aux)) {
    if (!is.null(ordered) && aux[i] %in% ordered) {
      cat_flag[i] <- TRUE
      next
    }
    vv <- if (is.data.frame(data)) data[[aux[i]]] else data[, aux[i]]
    if (is.factor(vv) || is.ordered(vv) || is.character(vv) ||
        is.logical(vv)) {
      cat_flag[i] <- TRUE
    } else {
      # numeric: binary?
      if (length(unique(vv[!is.na(vv)])) <= 2L) {
        cat_flag[i] <- TRUE
      }
    }
  }
  if (any(cat_flag)) {
    lav_msg_warn(gettextf(
      "auxiliary (aux) variable(s) are binary or ordered/categorical;
       this is not supported and they are removed: %s",
      paste(aux[cat_flag], collapse = " ")))
    aux <- aux[!cat_flag]
  }

  aux
}

# append the 'saturated correlates' block for the auxiliary variables to a
# flat model (the parsed-syntax object produced by lavParseModelString). The
# new entries are all free parameters (mod.idx = 0, no modifier):
#   aux_i ~~ aux_j   (auxiliary variances and covariances)
#   aux_i ~ 1        (auxiliary means)
#   aux_i ~~ ov_k    (auxiliary correlated with every model observed variable)
# lavParTable() expands these per group/block, just like ordinary syntax.
lav_aux_satcor_flat <- function(flat_model  = NULL,
                                aux         = character(0L),
                                ov_names    = character(0L),
                                ov_names_l  = list(),
                                aux_between = character(0L)) {
  if (length(aux) == 0L) {
    return(flat_model)
  }
  ov_all <- setdiff(unique(unlist(ov_names)), aux)

  # the rows for a single block: 'aux_b' are the auxiliary variables of this
  # block, 'ov_b' the model observed variables of this block
  block_rows <- function(aux_b = character(0L), ov_b = character(0L),
                         means = TRUE) {
    na <- length(aux_b)
    lhs <- character(0L)
    op  <- character(0L)
    rhs <- character(0L)
    # aux ~~ aux (variances + covariances)
    for (i in seq_len(na)) {
      for (j in i:na) {
        lhs <- c(lhs, aux_b[i]); op <- c(op, "~~"); rhs <- c(rhs, aux_b[j])
      }
    }
    # aux ~ 1 (means)
    if (means) {
      lhs <- c(lhs, aux_b); op <- c(op, rep("~1", na))
      rhs <- c(rhs, rep("", na))
    }
    # aux ~~ model observed variables
    for (a in aux_b) {
      for (v in ov_b) {
        lhs <- c(lhs, a); op <- c(op, "~~"); rhs <- c(rhs, v)
      }
    }
    list(lhs = lhs, op = op, rhs = rhs)
  }

  # add the rows 'new' (a list with lhs/op/rhs) after row 'after' of the
  # flat model; all the other columns are padded by type
  add_rows <- function(flat_model, new, after = 0L, block = 1L) {
    nn <- length(new$lhs)
    n_flat <- length(flat_model$lhs)
    if (nn == 0L) {
      return(flat_model)
    }
    row_idx <- c(seq_len(after), n_flat + seq_len(nn))
    if (after < n_flat) {
      row_idx <- c(row_idx, seq.int(after + 1L, n_flat))
    }
    for (cn in names(flat_model)) {
      old <- flat_model[[cn]]
      val <- switch(cn,
        lhs     = new$lhs,
        op      = new$op,
        rhs     = new$rhs,
        block   = rep(block, nn),
        mod.idx = rep(0L, nn),
        NULL
      )
      if (is.null(val)) {
        if (is.character(old)) {
          val <- rep("", nn)
        } else if (is.integer(old)) {
          val <- rep(0L, nn)
        } else {
          val <- rep(as.numeric(NA), nn)
        }
      }
      flat_model[[cn]] <- c(old, val)[row_idx]
    }
    flat_model
  }

  block_op_idx <- which(flat_model$op == ":")

  # no 'group:' or 'level:' blocks in the syntax: append the rows once
  # (lavParTable() expands them per group)
  if (length(block_op_idx) == 0L) {
    flat_model <- add_rows(flat_model,
      new = block_rows(aux, ov_all, means = TRUE),
      after = length(flat_model$lhs), block = 1L
    )
    attr(flat_model, "aux") <- aux
    return(flat_model)
  }

  # 'group:' and/or 'level:' blocks: the blocks are determined by the
  # position of the rows (the rows that follow a block identifier), so the
  # auxiliary rows are added at the end of every block (appending them once
  # would add them to the last block only)
  # - several groups: the same rows in every group
  # - several levels: the (co)variances at every level, the means at the
  #   last (between) level only; an auxiliary variable that does not vary
  #   within the clusters (aux_between) is added to the last level only
  n_flat <- length(flat_model$lhs)
  header_lhs <- tolower(flat_model$lhs[block_op_idx])
  level_values <- unique(flat_model$rhs[block_op_idx][header_lhs == "level"])
  group_values <- unique(flat_model$rhs[block_op_idx][header_lhs == "group"])
  nlevels <- length(level_values)
  # the segments: the rows between two block identifiers
  seg_start <- block_op_idx + 1L
  seg_end <- c(block_op_idx[-1L] - 1L, n_flat)
  # work backwards, so that the row numbers of the earlier segments stay valid
  for (s in rev(seq_along(block_op_idx))) {
    if (seg_end[s] < seg_start[s]) {
      next # a block identifier followed by another one (group: 1 level: 1)
    }
    # group and level of this segment: the last identifiers up to this one
    this_idx <- seq_len(s)
    g_rhs <- flat_model$rhs[block_op_idx[this_idx]][header_lhs[this_idx] ==
      "group"]
    l_rhs <- flat_model$rhs[block_op_idx[this_idx]][header_lhs[this_idx] ==
      "level"]
    g <- if (length(g_rhs) > 0L) match(g_rhs[length(g_rhs)], group_values) else 1L
    l <- if (length(l_rhs) > 0L) match(l_rhs[length(l_rhs)], level_values) else 1L
    last_level <- nlevels == 0L || l == nlevels
    # model observed variables of this block
    ov_b <- ov_all
    if (nlevels > 0L && length(ov_names_l) >= g &&
      length(ov_names_l[[g]]) >= l) {
      ov_b <- setdiff(ov_names_l[[g]][[l]], aux)
    }
    aux_b <- if (last_level) aux else setdiff(aux, aux_between)
    flat_model <- add_rows(flat_model,
      new = block_rows(aux_b, ov_b, means = last_level),
      after = seg_end[s], block = flat_model$block[seg_end[s]]
    )
  }
  # modifiers/constraints attributes are unchanged (all new rows are free)
  attr(flat_model, "aux") <- aux

  flat_model
}

# augment the baseline (independence) parameter table when auxiliary variables
# are present: the model observed variables stay mutually uncorrelated (as in
# the independence model), but the auxiliary variables become a saturated block
# (freely correlated with each other and with every model observed variable).
# We start from the ordinary independence partable (which already contains the
# variances and means in the correct variable order -- crucial, so that the
# saturated reference stays aligned with the sample statistics) and merge in the
# free auxiliary covariances. This matches the baseline used by semTools'
# auxiliary() so that CFI/TLI/NFI are computed correctly.
lav_aux_satcor_baseline <- function(indep_partable = NULL,
                                    aux            = character(0L),
                                    ov_names       = character(0L),
                                    ngroups        = 1L) {
  if (length(aux) == 0L) {
    return(indep_partable)
  }
  pt_df <- as.data.frame(indep_partable, stringsAsFactors = FALSE)

  # per block (group and/or level): the observed variables of this block are
  # those with a variance in the independence model; in a two-level model,
  # an auxiliary variable can be part of the between level only
  var_idx <- which(pt_df$op == "~~" & pt_df$lhs == pt_df$rhs)
  block_values <- unique(pt_df$block)
  sat_list <- vector("list", length(block_values))
  for (b in seq_along(block_values)) {
    block_idx <- var_idx[pt_df$block[var_idx] == block_values[b]]
    ov_block <- pt_df$lhs[block_idx]
    aux_b <- aux[aux %in% ov_block]
    ov_b <- ov_block[!ov_block %in% aux]
    na <- length(aux_b)
    lhs <- character(0L)
    rhs <- character(0L)
    # auxiliary covariances (off-diagonal; the variances are already in the
    # independence partable)
    if (na > 1L) {
      for (i in 1:(na - 1L)) {
        for (j in (i + 1L):na) {
          lhs <- c(lhs, aux_b[i]); rhs <- c(rhs, aux_b[j])
        }
      }
    }
    # auxiliary ~~ model observed variables
    for (a in aux_b) {
      for (v in ov_b) {
        lhs <- c(lhs, a); rhs <- c(rhs, v)
      }
    }
    if (length(lhs) == 0L) {
      next
    }
    sat_b <- data.frame(
      lhs = lhs, op = rep("~~", length(lhs)), rhs = rhs,
      user = rep(1L, length(lhs)),
      block = rep(block_values[b], length(lhs)),
      group = rep(pt_df$group[block_idx[1L]], length(lhs)),
      stringsAsFactors = FALSE
    )
    if (!is.null(pt_df$level)) {
      sat_b$level <- rep(pt_df$level[block_idx[1L]], length(lhs))
    }
    sat_list[[b]] <- sat_b
  }
  sat_pt <- do.call("rbind", sat_list)
  if (is.null(sat_pt) || nrow(sat_pt) == 0L) {
    return(indep_partable)
  }

  merged <- lav_partable_merge(pt_df, sat_pt,
    remove.duplicated = TRUE, warn = FALSE
  )
  n_new <- nrow(merged) - nrow(pt_df)
  if (n_new > 0L) {
    new_rows <- seq_len(n_new) + nrow(pt_df)
    merged$free[new_rows]   <- seq_len(n_new) + max(pt_df$free)
    merged$plabel[new_rows] <- paste0(".p", new_rows, ".")
  }
  as.list(merged)
}

# two-stage estimation with auxiliary variables (Savalei & Bentler, 2009):
# the stage-1 saturated moments are estimated over the augmented set
# [model variables, auxiliary variables]; the model is then fitted to the
# model-variable subset. For the (robust) standard errors, the stage-1
# asymptotic covariance Omega must therefore be computed over the augmented
# set and then reduced to the model-variable moments. This function returns
# the indices, within the augmented moment vector [mu (p_aug),
# vech(Sigma) (p_aug*(p_aug+1)/2)], that correspond to the model-variable
# moments [mu_model, vech(Sigma_model)] (the model variables come first, the
# auxiliary variables last). Selecting this sub-block of Omega gives the
# correct covariance of the model-variable stage-1 estimates (the sub-matrix
# of the inverse information, NOT the inverse of the model-variable
# information).
lav_aux_moment_idx <- function(p_model = 0L, p_aug = 0L) {
  mean_idx <- seq_len(p_model)
  ri <- lav_mat_vech_row_idx(p_aug) # incl. diagonal
  ci <- lav_mat_vech_col_idx(p_aug)
  vech_keep <- which(ri <= p_model & ci <= p_model)
  c(mean_idx, p_aug + vech_keep)
}

# detect 'external' instruments for estimator = "IV": instruments supplied via
# the |~ operator (the rhs of a |~ row) that are NOT part of the model observed
# variables. These are returned so that they can be routed through the
# extra-observed-variable channel (ov_names_aux -> lavData@aux): read from the
# data, but kept out of the model-implied summary statistics. Instruments that
# are already model variables are handled by the ordinary IV machinery (they
# are looked up in the model covariance matrix) and are not returned here.
# 'flat_model' is the parsed-syntax object (with $op/$lhs/$rhs); 'ov_names' are
# the model observed variable names (a vector or a per-group list); 'data' is
# the raw data.frame/matrix (used only to check that the instruments exist).
lav_iv_external_names <- function(flat_model = NULL,
                                  ov_names   = NULL,
                                  data       = NULL) {
  if (is.null(flat_model$op) || !any(flat_model$op == "|~")) {
    return(character(0L))
  }
  iv_idx <- which(flat_model$op == "|~" & nchar(flat_model$rhs) > 0L)
  if (length(iv_idx) == 0L) {
    return(character(0L))
  }
  iv_rhs <- unique(flat_model$rhs[iv_idx])

  # drop instruments that are already model observed variables
  model_ov <- unique(unlist(ov_names))
  ext <- iv_rhs[!iv_rhs %in% model_ov]
  if (length(ext) == 0L) {
    return(character(0L))
  }

  # the remaining instruments must be found in the data
  if (is.null(data) || !(is.data.frame(data) || is.matrix(data))) {
    lav_msg_warn(gettextf(
      "external instrument(s) require raw data and are ignored: %s",
      paste(ext, collapse = " ")))
    return(character(0L))
  }
  data_names <- if (is.data.frame(data)) names(data) else colnames(data)
  bad_idx <- which(!ext %in% data_names)
  if (length(bad_idx) > 0L) {
    lav_msg_warn(gettextf(
      "external instrument(s) not found in the data and ignored: %s",
      paste(ext[bad_idx], collapse = " ")))
    ext <- ext[-bad_idx]
  }

  ext
}

# given a (fitted) lavaan parameter table and the auxiliary variable names,
# return a logical vector marking the rows that belong to the auxiliary
# (saturated-correlates) block (i.e. any row that involves an auxiliary
# variable). Used to hide these nuisance parameters from the default output.
lav_aux_idx <- function(partable = NULL, aux = character(0L)) {
  if (length(aux) == 0L) {
    return(rep(FALSE, length(partable$lhs)))
  }
  (partable$lhs %in% aux) | (partable$rhs %in% aux)
}
