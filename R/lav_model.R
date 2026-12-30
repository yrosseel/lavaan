# constructor of the matrix lavoptions$representation
#
# initial version: YR 22/11/2010
# - YR 14 Jan 2014: moved to lav_model.R
# - YR 18 Nov 2014: more efficient handling of linear equality constraints
# - YR 02 Dec 2014: allow for bare-minimum parameter tables
# - YR 25 Jan 2017: collect options in lavoptions
# - YR 12 Mar 2021: add lavpta as argument; create model attributes (ma)
# - YR 21 Jan 2025: add composites

# construct MATRIX lavoptions$representation of the model
lav_model <- function(lavpartable = NULL,
                      lavoptions = NULL,
                      th_idx = list()) {
  # handle bare-minimum partables
  lavpartable <- lav_pt_complete(lavpartable)
  lavpta <- lav_pt_attributes(lavpartable)
  lavpartable <- lav_pt_set_cache(lavpartable, lavpta)

  # global info from user model
  nblocks <- lav_pt_nblocks(lavpartable)
  ngroups <- lav_pt_ngroups(lavpartable)
  meanstructure <- any(lavpartable$op == "~1")
  correlation <- lavoptions$correlation
  if (is.null(correlation)) {
    correlation <- FALSE
  }
  # partial correlation structure: only these observed variables have unit
  # variance; the others keep a free residual variance and are treated like
  # 'numeric' variables (i.e. added to num.idx below). Empty -> all ov.
  correlation_ov <- lavoptions$.correlation.ov
  if (is.null(correlation_ov)) {
    correlation_ov <- character(0L)
  }
  composites_option <- lavoptions$composites
  if (is.null(composites_option)) {
    composites_option <- TRUE
  }
  composites <- any(lavpartable$op == "<~") && composites_option
  group_w_free <- any(lavpartable$lhs == "group" & lavpartable$op == "%")
  multilevel <- FALSE
  if (!is.null(lavpartable$level)) {
    nlevels <- lav_pt_nlevels(lavpartable)
    if (nlevels > 1L) {
      multilevel <- TRUE
    }
  } else {
    nlevels <- 1L
  }
  categorical <- any(lavpartable$op == "|")
  if (categorical) {
    meanstructure <- TRUE

    # handle th.idx if length(th.idx) != nblocks
    if (nblocks != length(th_idx)) {
      if (multilevel) {
        # per BLOCK: the levels may span different variable sets, so
        # rebuild th.idx from the parameter table (in the block's
        # variable order: ordinal variables contribute their thresholds,
        # numeric variables a 0 placeholder); if conditional.x, the
        # exogenous covariates are not part of the variable set
        conditional_x_flag <- any(lavpartable$exo > 0L &
                                  lavpartable$op == "~")
        th_idx <- vector("list", nblocks)
        for (b in seq_len(nblocks)) {
          ov_names_b <- lav_pt_vnames(lavpartable,
            if (conditional_x_flag) "ov.nox" else "ov", block = b)
          th_lhs_b <- lavpartable$lhs[lavpartable$op == "|" &
                                      lavpartable$block == b]
          th_idx_b <- integer(0L)
          for (v in seq_along(ov_names_b)) {
            nth_v <- sum(th_lhs_b == ov_names_b[v])
            if (nth_v > 0L) {
              th_idx_b <- c(th_idx_b, rep(v, nth_v))
            } else {
              th_idx_b <- c(th_idx_b, 0L)
            }
          }
          th_idx[[b]] <- th_idx_b
        }
      } else {
        th_idx <- rep(th_idx, each = nblocks)
      }
    }
  }

  nefa <- lav_pt_nefa(lavpartable)
  if (nefa > 0L) {
    efa_values <- lav_pt_efa_values(lavpartable)
    # early check of *named* per-set target/target_mask lists (issue #516),
    # so a name mismatch is caught before the model is estimated
    if (!is.null(lavoptions$rotation) &&
        any(lavoptions$rotation == c("target.strict", "pst"))) {
      lav_model_efa_check_target(
        ropts = lavoptions$rotation.args,
        lavpartable = lavpartable, efa_values = efa_values
      )
    }
  }

  # check for simple equality constraints
  eq_simple <- any(lavpartable$free > 0L & duplicated(lavpartable$free))
  if (eq_simple) {
    # just like in <0.5-18, add (temporary) 'unco' column
    # so we can fill in x.unco.idx
    lavpartable$unco <- integer(length(lavpartable$id))
    idx_free <- which(lavpartable$free > 0L)
    lavpartable$unco[idx_free] <- seq_along(idx_free)
  }

  # handle variable definitions and (in)equality constraints
  tmp_con <- lav_con_parse(
    partable = lavpartable,
    constraints = NULL
  )

  # handle *linear* equality constraints special
  if (tmp_con$ceq.linear.only.flag) {
    con_jac <- tmp_con$ceq.JAC
    con_lambda <- numeric(nrow(tmp_con$ceq.JAC))
    attr(con_jac, "inactive.idx") <- integer(0L)
    attr(con_jac, "ceq.idx") <- seq_len(nrow(tmp_con$ceq.JAC))
  } else {
    con_jac <- matrix(0, 0, 0)
    con_lambda <- numeric(0)
  }

  # select model matrices
  if (lavoptions$representation == "LISREL") {
    tmp_rep <- lav_lisrel(lavpartable, target = NULL, extra = TRUE,
                          allow_composites = composites)
  } else if (lavoptions$representation == "RAM") {
    tmp_rep <- lav_ram(lavpartable, target = NULL, extra = TRUE)
  } else {
    lav_msg_stop(gettextf(
      "%1$s argument must be either %2$s or %3$s",
      "representation", "LISREL", "RAM"))
  }
  if (lav_debug()) print(tmp_rep)

  # FIXME: check for non-existing parameters
  bad_idx <-
    which((tmp_rep$mat == "" | is.na(tmp_rep$row) | is.na(tmp_rep$col)) &
          !lavpartable$op %in% c("==", "<", ">", ":=", ":~", "|~", "=p="))

  if (length(bad_idx) > 0L) {
    this_formula <- paste(lavpartable$lhs[bad_idx[1]],
      lavpartable$op[bad_idx[1]],
      lavpartable$rhs[bad_idx[1]],
      sep = " "
    )
    if (lavoptions$representation == "LISREL") {
      lav_msg_stop(gettextf(
        "a model parameter is not defined in the LISREL representation %s.
        Upgrade to latent variables or consider using representation = 'RAM'.",
        this_formula))
    } else {
      lav_msg_stop(
        gettextf("parameter is not defined: %s", this_formula)
      )
    }
  }

  # data-defined (":~") parameters: build dv.function + metadata
  dv_function <- lav_pt_con_dv(lavpartable)
  dv_names_all <- character(0L)
  dv_cell_idx <- list()
  dv_pt_idx <- which(lavpartable$op == ":~")
  if (length(dv_pt_idx) > 0L) {
    dv_names_all <- unique(unlist(lapply(
      lavpartable$rhs[dv_pt_idx],
      function(s) {
        lav_dv_expr_datavars(
          lav_pt_con_parse(s, gettext("parameter definition(s)"))[[1L]])
      })))
    # metadata: the moderated ('host') cells in GLIST, per definition
    dv_cell_idx <- lapply(dv_pt_idx, function(ii) {
      lab <- lavpartable$lhs[ii]
      host <- which(!lavpartable$op %in%
                      c("==", "<", ">", ":=", ":~", "dp", "=p=") &
                    lavpartable$label == lab)
      list(label = lab,
           pt.idx = host,
           block = lavpartable$block[host],
           mat = tmp_rep$mat[host],
           row = tmp_rep$row[host],
           col = tmp_rep$col[host])
    })
    names(dv_cell_idx) <- lavpartable$lhs[dv_pt_idx]
  }

  # prepare nG-sized slots
  tmp_ng <- sum(unlist(attr(tmp_rep, "mmNumber")))
  tmp_glist <- vector(mode = "list", tmp_ng)
  names(tmp_glist) <- unlist(attr(tmp_rep, "mmNames"))
  dim_names <- vector(mode = "list", length = tmp_ng)
  is_symmetric <- logical(tmp_ng)
  mm_size <- integer(tmp_ng)

  m_free_idx <- m_user_idx <- vector(mode = "list", length = tmp_ng)
  x_free_idx <- x_unco_idx <- x_user_idx <- vector(
    mode = "list",
    length = tmp_ng
  )

  # prepare nblocks-sized slots
  nvar <- integer(nblocks)
  nmat <- unlist(attr(tmp_rep, "mmNumber"))
  num_idx <- vector("list", length = nblocks)
  nexo <- integer(nblocks)
  ov_x_dummy_ov_idx <- vector(mode = "list", length = nblocks)
  ov_x_dummy_lv_idx <- vector(mode = "list", length = nblocks)
  ov_y_dummy_ov_idx <- vector(mode = "list", length = nblocks)
  ov_y_dummy_lv_idx <- vector(mode = "list", length = nblocks)
  ov_efa_idx <- vector(mode = "list", length = nblocks)
  lv_efa_idx <- vector(mode = "list", length = nblocks)

  offset <- 0L
  # keep track of ov.names across blocks
  for (g in 1:nblocks) {
    # observed and latent variables for this block
    ov_names <- lav_pt_vnames(lavpartable, "ov", block = g)
    ov_names_nox <- lav_pt_vnames(lavpartable, "ov.nox", block = g)
    ov_names_x <- lav_pt_vnames(lavpartable, "ov.x", block = g)
    ov_num <- lav_pt_vnames(lavpartable, "ov.num", block = g)
    if (lavoptions$conditional.x) {
      if (nlevels > 1L) {
        if (ngroups == 1L) {
          other_block_names <- lav_pt_vnames(lavpartable, "ov",
            block = seq_len(nblocks)[-g]
          )
        } else {
          # TEST ME!
          # which group is this?
          this_group <- ceiling(g / nlevels)
          blocks_within_group <- (this_group - 1L) * nlevels + seq_len(nlevels)
          other_block_names <- lav_pt_vnames(lavpartable, "ov",
            block = blocks_within_group[blocks_within_group != g]
          )
        }


        if (length(ov_names_x) > 0L) {
          idx <- which(ov_names_x %in% other_block_names)
          if (length(idx) > 0L) {
            ov_names_nox <- unique(c(ov_names_nox, ov_names_x[idx]))
            ov_names_x <- ov_names_x[-idx]
            ov_names <- ov_names_nox
          }
        }
      }
      nvar[g] <- length(ov_names_nox)
      if (correlation) {
        if (length(correlation_ov) > 0L) {
          # partial: non-correlation variables keep a free residual variance
          num_idx[[g]] <- which(!(ov_names_nox %in% correlation_ov))
        } else {
          num_idx[[g]] <- integer(0L)
        }
      } else {
        num_idx[[g]] <- which(ov_names_nox %in% ov_num)
      }
    } else {
      nvar[g] <- length(ov_names)
      if (correlation) {
        if (length(correlation_ov) > 0L) {
          # partial: non-correlation variables keep a free residual variance
          num_idx[[g]] <- which(!(ov_names %in% correlation_ov))
        } else {
          num_idx[[g]] <- integer(0L)
        }
      } else {
        num_idx[[g]] <- which(ov_names %in% ov_num)
      }
    }
    nexo[g] <- length(ov_names_x)

    if (nefa > 0L) {
      lv_names <- lav_pt_vnames(lavpartable, "lv", block = g)
    }

    # model matrices for this block
    mm_number <- attr(tmp_rep, "mmNumber")[[g]]
    mm_names <- attr(tmp_rep, "mmNames")[[g]]
    mm_symmetric <- attr(tmp_rep, "mmSymmetric")[[g]]
    mm_dim_names <- attr(tmp_rep, "mmDimNames")[[g]]
    mm_rows <- attr(tmp_rep, "mmRows")[[g]]
    mm_cols <- attr(tmp_rep, "mmCols")[[g]]

    for (mm in 1:mm_number) {
      # offset in tmp.glist
      offset <- offset + 1L

      # matrix size, symmetric, dim.names
      if (mm_symmetric[mm]) {
        tmp_n <- mm_rows[mm]
        mm_size <- as.integer(tmp_n * (tmp_n + 1) / 2)
      } else {
        mm_size <- as.integer(mm_rows[mm] * mm_cols[mm])
      }
      mm_size[offset] <- mm_size
      is_symmetric[offset] <- mm_symmetric[mm]
      dim_names[[offset]] <- mm_dim_names[[mm]]

      # select elements for this matrix
      # (note: the "dp" rows -- component parameters of ":~" definitions --
      #  are 'global' (block = 0), but their vector lives in block 1)
      if (mm_names[mm] == "dp") {
        idx <- which(tmp_rep$mat == "dp")
      } else {
        idx <- which(lavpartable$block == g & tmp_rep$mat == mm_names[mm])
      }

      # create empty `pattern' matrix
      # FIXME: one day, we may want to use sparse matrices...
      #        but they should not slow things down!
      tmp <- matrix(0L,
        nrow = mm_rows[mm],
        ncol = mm_cols[mm]
      )

      # 1. first assign free values only, to get vector index
      #    -> to be used in lav_model_objective
      tmp[cbind(tmp_rep$row[idx], tmp_rep$col[idx])] <- lavpartable$free[idx]
      if (mm_symmetric[mm]) {
        # NOTE: we assume everything is in the UPPER tri!
        tmp_tt <- t(tmp)
        tmp[lower.tri(tmp)] <- tmp_tt[lower.tri(tmp_tt)]
      }
      m_free_idx[[offset]] <- which(tmp > 0)
      x_free_idx[[offset]] <- tmp[which(tmp > 0)]

      # 2. if simple equality constraints, unconstrained free parameters
      #    -> to be used in lav_model_gradient
      if (eq_simple) {
        tmp[cbind(
          tmp_rep$row[idx],
          tmp_rep$col[idx]
        )] <- lavpartable$unco[idx]
        if (mm_symmetric[mm]) {
          # NOTE: we assume everything is in the UPPER tri!
          tmp_tt <- t(tmp)
          tmp[lower.tri(tmp)] <- tmp_tt[lower.tri(tmp_tt)]
        }
        # m.unco.idx[[offset]] <-     which(tmp > 0)
        x_unco_idx[[offset]] <- tmp[which(tmp > 0)]
      } else {
        # m.unco.idx[[offset]] <- m.free.idx[[offset]]
        x_unco_idx[[offset]] <- x_free_idx[[offset]]
      }

      # 3. general mapping between user and tmp.glist
      tmp[cbind(tmp_rep$row[idx], tmp_rep$col[idx])] <- lavpartable$id[idx]
      if (mm_symmetric[mm]) {
        tmp_tt <- t(tmp)
        tmp[lower.tri(tmp)] <- tmp_tt[lower.tri(tmp_tt)]
      }
      m_user_idx[[offset]] <- which(tmp > 0)
      x_user_idx[[offset]] <- tmp[which(tmp > 0)]

      # 4. now assign starting/fixed values
      # create empty matrix
      # FIXME: again, we may want to use sparse matrices here...
      tmp <- matrix(0.0,
        nrow = mm_rows[mm],
        ncol = mm_cols[mm]
      )
      tmp[cbind(tmp_rep$row[idx], tmp_rep$col[idx])] <- lavpartable$start[idx]
      if (mm_symmetric[mm]) {
        tmp_tt <- t(tmp)
        tmp[lower.tri(tmp)] <- tmp_tt[lower.tri(tmp_tt)]
      }

      # 4b. override with cov.x (if conditional.x = TRUE)
      # new in 0.6-1
      # shouldn't be needed, if lavpartable$start contains cov.x values
      # if(mm.names[mm] == "cov.x") {
      #    tmp <- cov.x[[g]]
      # }
      # 4c. override with mean.x (if conditional.x = TRUE)
      # new in 0.6-1
      # shouldn't be needed, if lavpartable$start contains mean.x values
      # if(mm.names[mm] == "mean.x") {
      #    tmp <- as.matrix(mean.x[[g]])
      # }

      # representation specific stuff
      if (lavoptions$representation == "LISREL" &&
        mm_names[mm] == "lambda") {
        ov_dummy_names_nox <- attr(tmp_rep, "ov.dummy.names.nox")[[g]]
        ov_dummy_names_x <- attr(tmp_rep, "ov.dummy.names.x")[[g]]
        ov_dummy_names <- c(ov_dummy_names_nox, ov_dummy_names_x)
        # define dummy latent variables
        if (length(ov_dummy_names)) {
          # in this case, lv.names will be extended with the dummys
          tmp_lv_names <- mm_dim_names$psi[[1]]
          # under conditional.x the lambda rows are indexed by ov.names.nox
          # (the joint 'ov' ordering may place a dummy that only appears in
          # ~~ rows after the x variables, beyond nrow(lambda))
          ov_names_row <- if (lavoptions$conditional.x) {
            ov_names_nox
          } else {
            ov_names
          }
          row_tmp_idx <- match(ov_dummy_names, ov_names_row)
          col_tmp_idx <- match(ov_dummy_names, tmp_lv_names)
          # Fix lambda values to 1.0
          tmp[cbind(row_tmp_idx, col_tmp_idx)] <- 1.0

          ov_x_dummy_ov_idx[[g]] <- match(ov_dummy_names_x, ov_names_row)
          ov_x_dummy_lv_idx[[g]] <- match(ov_dummy_names_x, tmp_lv_names)
          ov_y_dummy_ov_idx[[g]] <- match(ov_dummy_names_nox, ov_names_row)
          ov_y_dummy_lv_idx[[g]] <- match(ov_dummy_names_nox, tmp_lv_names)
        }
      }

      # representation specific
      if (lavoptions$representation == "LISREL" && mm_names[mm] == "delta") {
        # only categorical values are listed in the lavpartable
        # but all remaining values should be 1.0
        idx <- which(tmp[, 1L] == 0.0)
        tmp[idx, 1L] <- 1.0
      }

      # representation specific
      if (lavoptions$representation == "RAM" && mm_names[mm] == "ov.idx") {
        tmp[1, ] <- attr(tmp_rep, "ov.idx")[[g]]
      }

      # assign matrix to tmp.glist
      tmp_glist[[offset]] <- tmp
    } # mm

    # efa related info
    if (nefa > 0L) {
      ov_efa_idx[[g]] <- vector("list", length = nefa)
      lv_efa_idx[[g]] <- vector("list", length = nefa)
      for (set in seq_len(nefa)) {
        # determine ov idx for this set
        ov_efa <-
          unique(lavpartable$rhs[lavpartable$op == "=~" &
            lavpartable$block == g &
            lavpartable$efa == efa_values[set]])
        ov_efa_idx[[g]][[set]] <- match(ov_efa, ov_names)

        lv_efa <-
          unique(lavpartable$lhs[lavpartable$op == "=~" &
            lavpartable$block == g &
            lavpartable$efa == efa_values[set]])
        lv_efa_idx[[g]][[set]] <- match(lv_efa, lv_names)
      }
      names(ov_efa_idx[[g]]) <- efa_values
      names(lv_efa_idx[[g]]) <- efa_values
    } # efa

    # set variances composites (new in 0.6-20)
    if (composites) {
      mm_in_group <- 1:nmat[g] + cumsum(c(0L, nmat))[g]
      tmp_glist[mm_in_group] <-
        lav_lisrel_comp_set_intresvar(tmp_glist[mm_in_group])
    }
  } # g

  # fixed.x parameters?
  # fixed.x <- any(lavpartable$exo > 0L & lavpartable$free == 0L)
  # if(categorical) {
  #    fixed.x <- TRUE
  # }

  # dirty hack to mimic MUML
  if (!is.null(lavoptions$tech.muml.scale)) {
    lav_msg_warn(gettext("using muml scale in group 2"))

    # find matrix
    lambda_idx <- which(names(tmp_glist) == "lambda")[2L]

    # find rows/cols
    b_names <- paste0("b", ov_names) ## ad-hoc assumption!!!
    tmp_cols <- match(b_names, tmp_lv_names)
    tmp_rows <- seq_len(nvar[2])
    stopifnot(length(tmp_cols) == length(tmp_rows))
    tmp_glist[[lambda_idx]][cbind(tmp_rows, tmp_cols)] <-
      lavoptions$tech.muml.scale
  }

  # which free parameters are observed variances?
  ov_names <- lav_pt_vnames(lavpartable, "ov")
  x_free_var_idx <- lavpartable$free[lavpartable$free &
    # !duplicated(lavpartable$free) &
    lavpartable$lhs %in% ov_names &
    lavpartable$op == "~~" &
    lavpartable$lhs == lavpartable$rhs]

  rv_lv <- rv_ov <- list()
  if (multilevel) {
    # store information about random slopes (if any)
    lv_names <- lav_pt_vnames(lavpartable, "lv")
    # we should also add the 'split' both-level observed variables: a
    # random slope on such a variable multiplies its *latent*
    # within-cluster component (latent decomposition), regardless of
    # its exogenous (fixed.x) status
    # FIXME: make this work for multiple work multilevel
    level_values <- lav_pt_level_values(lavpartable)
    ov1 <- lav_object_vnames(lavpartable, "ov", level = level_values[1])
    ov2 <- lav_object_vnames(lavpartable, "ov", level = level_values[2])
    ov12 <- ov2[ov2 %in% ov1]
    lv_names <- c(lv_names, ov12)

    # RV LV
    rv_idx <- which(nchar(lavpartable$rv) > 0L &
      lavpartable$level == level_values[1] &
      lavpartable$rhs %in% lv_names)
    if (length(rv_idx)) {
      rv_lv <- lapply(rv_idx, function(x) {
        c(lavpartable$lhs[x], lavpartable$rhs[x])
      })
      names(rv_lv) <- lavpartable$rv[rv_idx]
    }

    # RV OV
    rv_idx <- which(nchar(lavpartable$rv) > 0L &
      lavpartable$level == level_values[1] &
      !lavpartable$rhs %in% lv_names)
    if (length(rv_idx)) {
      rv_ov <- lapply(rv_idx, function(x) {
        c(lavpartable$lhs[x], lavpartable$rhs[x])
      })
      names(rv_ov) <- lavpartable$rv[rv_idx]
    }
  } # multilevel

  # new in 0.6-9: model properties
  modprop <- lav_model_properties(
    glist = tmp_glist,
    lavpartable = lavpartable,
    nmat = nmat,
    m_free_idx = m_free_idx
  )
  # lagged covariates in long panel data: condition on the observed
  # within-only covariates (the random-slope kernel, without random slopes)
  if (isTRUE(lavoptions$.within_x_cond)) {
    modprop$within_x_cond <- TRUE
  }

  # GLS: the gradient reconstructs the (possibly rescaled) V11 block of
  # the normal-theory weight matrix without forming WLS.V, so it needs
  # this flag (see lav_model_omega)
  estimator_args <- lavoptions$estimator.args
  if (lavoptions$estimator == "GLS") {
    estimator_args$gls.v11.mplus <- lavoptions$gls.v11.mplus
  }

  tmp_model <- new("lavModel",
    GLIST = tmp_glist,
    dimNames = dim_names,
    isSymmetric = is_symmetric,
    mmSize = mm_size,
    representation = lavoptions$representation,
    modprop = modprop,
    meanstructure = meanstructure,
    correlation = correlation,
    composites = composites,
    categorical = categorical,
    multilevel = multilevel,
    link = lavoptions$link,
    nblocks = nblocks,
    ngroups = ngroups, # breaks rsem????
    nefa = nefa,
    group.w.free = group_w_free,
    nmat = nmat,
    nvar = nvar,
    num.idx = num_idx,
    th.idx = th_idx,
    nx.free = max(lavpartable$free),
    nx.unco = if (is.null(lavpartable$unco)) {
      max(lavpartable$free)
    } else {
      max(lavpartable$unco)
    },
    nx.user = max(lavpartable$id),
    m.free.idx = m_free_idx,
    x.free.idx = x_free_idx,
    x.free.var.idx = x_free_var_idx,
    # m.unco.idx=m.unco.idx,
    x.unco.idx = x_unco_idx,
    m.user.idx = m_user_idx,
    x.user.idx = x_user_idx,
    x.def.idx = which(lavpartable$op == ":="),
    x.ceq.idx = which(lavpartable$op == "=="),
    x.cin.idx = which(lavpartable$op == ">" | lavpartable$op == "<"),
    ceq.simple.only = tmp_con$ceq.simple.only,
    ceq.simple.K = tmp_con$ceq.simple.K,
    eq.constraints = tmp_con$ceq.linear.only.flag,
    eq.constraints.K = tmp_con$ceq.JAC.NULL,
    eq.constraints.k0 = tmp_con$ceq.rhs.NULL,
    def.function = tmp_con$def.function,
    dv.function = dv_function,
    dv.names = dv_names_all,
    dv.idx = dv_cell_idx,
    ceq.function = tmp_con$ceq.function,
    ceq.JAC = tmp_con$ceq.JAC,
    ceq.rhs = tmp_con$ceq.rhs,
    ceq.jacobian = tmp_con$ceq.jacobian,
    ceq.linear.idx = tmp_con$ceq.linear.idx,
    ceq.nonlinear.idx = tmp_con$ceq.nonlinear.idx,
    cin.simple.only = tmp_con$cin.simple.only,
    cin.function = tmp_con$cin.function,
    cin.JAC = tmp_con$cin.JAC,
    cin.rhs = tmp_con$cin.rhs,
    cin.jacobian = tmp_con$cin.jacobian,
    cin.linear.idx = tmp_con$cin.linear.idx,
    cin.nonlinear.idx = tmp_con$cin.nonlinear.idx,
    con.jac = con_jac,
    con.lambda = con_lambda,
    nexo = nexo,
    fixed.x = lavoptions$fixed.x,
    conditional.x = lavoptions$conditional.x,
    parameterization = lavoptions$parameterization,
    ov.x.dummy.ov.idx = ov_x_dummy_ov_idx,
    ov.x.dummy.lv.idx = ov_x_dummy_lv_idx,
    ov.y.dummy.ov.idx = ov_y_dummy_ov_idx,
    ov.y.dummy.lv.idx = ov_y_dummy_lv_idx,
    ov.efa.idx = ov_efa_idx,
    lv.efa.idx = lv_efa_idx,
    rv.lv = rv_lv,
    rv.ov = rv_ov,
    estimator = lavoptions$estimator,
    estimator.args = estimator_args
  )

  if (lav_debug()) {
    cat("lavaan debug: lavaanModel\n")
    print(str(tmp_model))
    print(tmp_model@GLIST)
  }

  tmp_model
}

# for backwards compatibility
# tmp.model <- lav_model
