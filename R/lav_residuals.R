# residual diagnostics

# two types:
# 1) residuals for summary statistics
# 2) case-wise residuals

# this (new) version written around Aug/Sept 2018 for 0.6-3
# - based on obsList (inspect_sampstat) and estList (inspect_implied)
# - pre-scaling for type = "cor.bollen" and type = "cor.bentler"
# - summary statistics: rmr, srmr, crmr, urmr, usrmr, ucrmr; standard errors,
#       confidence intervals (for u(cs)rmr),
#       z-statistics (exact test, close test), p-values
# - type = "normalized" is based on lav_model_h1_acov(), and should now work
#   for all estimators
# - type = "standardized" now uses the correct formula, and should work for
#   for all estimators
# - type = "standardized.mplus" uses the simplified Mplus/LISREL version,
#   often resulting in NAs due to negative var(resid) estimates
#   (this was "standardized" in lavaan < 0.6.3

# conditional.x = TRUE is supported (both categorical and continuous): the
# moment vector then includes a regression-slopes block. Slopes are not
# rescaled in the cor metric (they are not rescaled in the residual point
# estimate either).
#
# Multilevel (twolevel): residual SEs/z-statistics and the (u)rmr/(u)srmr/
# (u)crmr summaries are supported for a single group (raw, cor.bentler and
# cor.bollen). The moment vector stacks the level-specific blocks, each ordered
# [mean, vech(cov)]; the within-level means are fixed at zero (degenerate
# moments) and get a zero SE, and the cor standardization is a block-diagonal
# jacobian over the levels (also with multiple groups: one joint ACOV per
# group, stacked over the groups).

# - change 0.6-6: we enforce observed.information = "h1" to ensure 'Q' is a
#                 projection matrix (see lav_residuals_acov)

# - change 0.6-13: fixed.x = TRUE is ignored (to conform with 'tradition')

# - change 0.7-1: two multigroup ACOV fixes: (1) the stored @NACOV is scaled
#                  by 1/n_g (not 1/ntotal) to obtain ACOV(s_g), and (2) the
#                  standardized-residual ACOV is computed from the full
#                  stacked Q over all groups, so that under across-group
#                  equality constraints the Var(sigma-hat) contributions of
#                  the other groups (and, for the combined summary table, the
#                  cross-group residual covariance) are no longer dropped.

# - change 0.7-1: refactor (issue #291): ACOV.obs (= the expensive ACOV of
#                  the observed h1 sample statistics) is computed at most once
#                  per call and reused for both the residual SEs and the
#                  summary statistics SEs (see lav_residuals_acov_obs())
# - change 0.7-1: the (undocumented, never-functional) custom.rmr argument
#                  has been removed
# - change 0.7-1: residual SEs/z-statistics and the (u)rmr/(u)srmr/(u)crmr
#                  summaries are now available for the categorical case,
#                  including mixed (continuous + ordinal), and for both
#                  categorical and continuous conditional.x (with a
#                  regression-slopes block). The cor.bentler/cor.bollen
#                  standardization uses a cov->cor jacobian built for the
#                  categorical moment ordering (see
#                  lav_residuals_cor_jacobian_cat()).
# - change 0.7-1: residual SEs and the (u)rmr/(u)srmr/(u)crmr summaries are now
#                  available for (single-group) multilevel models, with per-
#                  block (within/between) summaries; the within-level means are
#                  degenerate (fixed at zero) and lav_model_h1_acov() now drops
#                  such zero-information moments before inverting (reinserting
#                  zeros) instead of returning NaN; the cor standardization is a
#                  block-diagonal jacobian (lav_residuals_cor_jacobian_ml()).
# - change 0.7-1: new h1= argument (lavResiduals) to supply a user-provided
#                  saturated model (a fitted lavaan object, a lavh1 list, or a
#                  moments list); it is swapped into object@h1 and used as the
#                  observed summary statistics (see lav_residuals_resolve_h1())
# - change 0.7-1: conditional.x (both continuous and categorical): the
#                  regression slopes are now standardized (b * s.x / s.y; for
#                  categorical endogenous variables s.y = 1) in the
#                  cor.bentler/cor.bollen metric. The continuous $summary table
#                  reports res.cov / res.int / res.slopes / total (instead of
#                  cov / mean / total); the categorical $summary table reports
#                  res.cov / res.th / res.slopes / total (instead of cor /
#                  thresholds / total). The 'total' (and hence the
#                  srmr/rmr/crmr fitMeasures totals) now includes the slopes;
#                  fitMeasures reads the res.cov column.
# - change 0.7-1: output = "table" now lists *all* residual elements (not just
#                  the off-diagonal covariances): (co)variances, means/inter-
#                  cepts, thresholds and -- for conditional.x -- the regression
#                  slopes, with optional se/z columns (see
#                  lav_residuals_table_block()); structurally fixed moments
#                  (zero/NA se) are filtered out.
# - change 0.7-1: new output = "text" (alias "pretty"): prints (a) a table with
#                  the n_largest largest residuals per element group/block (in
#                  the parameterEstimates(output="text") style, with a Residual
#                  column and optional Std.Err/Z-value columns; the header
#                  reflects the residual type) and (b) the residual summary
#                  table(s) in the fit-measures style (see
#                  lav_residuals_summary_print()).
# - change 0.7-1: new usrmr_ci_level (default 0.90) and usrmr_close_h0 (default
#                  0.05) arguments to set the confidence level of the reported
#                  CI and the H0 value of the close-fit test for the unbiased
#                  urmr/usrmr/ucrmr (cf. the rmsea.* arguments in fitMeasures).
# - change 0.7-1: new elementwise= argument (default TRUE). If FALSE, the
#                  element-wise residuals are omitted (for both output = "list"
#                  and output = "text") and only the summary information is
#                  returned/shown. summary = FALSE now also suppresses the
#                  summary in the text output (it is no longer force-enabled).
# - change 0.7-1: new combine= argument. When TRUE (and there
#                  are multiple groups or levels), the per-block summary tables
#                  are replaced by a single overall table that pools the
#                  residual elements across all blocks. The per-block and the
#                  combined tables share one code path (column "specs"); the
#                  combined ACOV is the joint (stacked) ACOV across all blocks:
#                  across the (correlated) levels of a multilevel model, and
#                  across groups -- where the residuals are correlated whenever
#                  across-group equality constraints couple theta-hat.

setMethod(
  "residuals", "lavaan",
  function(object, type = "raw", labels = TRUE, ...) {
    dotdotdot <- list(...)
    if (length(dotdotdot) > 0L) {
      for (j in seq_along(dotdotdot)) {
        lav_msg_warn(gettextf(
          "Unknown argument %s for %s", sQuote(names(dotdotdot)[j]),
          sQuote("residuals"))
        )
      }
    }
    # lowercase type; dots and underscores are interchangeable
    type <- lav_keyword_canonical(type)

    # type = "casewise"
    if (type %in% c("casewise", "case", "obs", "observations", "ov")) {
      return(lav_residuals_casewise(object, labels = labels))
    } else {
      out <- lav_residuals(
        object = object, type = type, h1 = TRUE,
        add_type = TRUE,
        rename_cov_cor = FALSE, # should become FALSE!
        # after packages (eg jmv)
        # have adapted 0.6-3 style
        add_labels = labels, add_class = TRUE,
        drop_list_single_group = TRUE
      )
    }

    out
  }
)

setMethod(
  "resid", "lavaan",
  function(object, type = "raw", ...) {
    dotdotdot <- list(...)
    if (length(dotdotdot) > 0L) {
      for (j in seq_along(dotdotdot)) {
        lav_msg_warn(gettextf(
          "Unknown argument %s for %s", sQuote(names(dotdotdot)[j]),
          sQuote("resid"))
        )
      }
    }
    residuals(object, type = type, labels = TRUE)
  }
)


# turn one block's residual list (as returned by lav_residuals()) into a long
# data.frame, with one row per residual element-cell: covariances/variances
# (v1~~v2), intercepts/means (v1~1), thresholds (v1|t1) and -- for conditional.x
# -- the regression slopes (endo~exo). The exogenous moments (cov.x, mean.x) are
# conditioned on and therefore omitted. Each row also carries a 'group' label
# (Covariances / Variances / Intercepts / Thresholds / Regressions) and its
# lhs/op/rhs components, used by the output = "text" largest-residuals tables.
# Structurally fixed moments (zero or unavailable se) are dropped. If the block
# list carries '.se'/'.z' companions (se = TRUE / zstat = TRUE), the 'se'/'z'
# columns are filled; otherwise they are NA.
lav_residuals_table_rows <- function(block_list, cov_diagonal = TRUE) {
  sym_names   <- c("cov", "res.cov")     # symmetric (co)variance matrices
  int_names   <- c("mean", "res.int")    # means / intercepts
  th_names    <- c("th", "res.th")       # thresholds
  slope_names <- c("res.slopes")         # regression slopes (endo x exo)
  skip_names  <- c("type", "summary", "cov.x", "mean.x")

  base_names <- setdiff(names(block_list), skip_names)
  base_names <- base_names[!grepl("\\.(se|z)$", base_names)]

  parts <- list()
  for (nm in base_names) {
    res_el <- block_list[[nm]]
    se_el  <- block_list[[paste0(nm, ".se")]]
    z_el   <- block_list[[paste0(nm, ".z")]]
    if (is.null(res_el)) next

    if (nm %in% sym_names) {
      p <- nrow(res_el)
      vidx <- lav_mat_vech_idx(p, diagonal = cov_diagonal)
      rc <- arrayInd(vidx, c(p, p))
      rn <- rownames(res_el)
      if (is.null(rn)) rn <- as.character(seq_len(p))
      lhs <- rn[rc[, 1]]
      rhs <- rn[rc[, 2]]
      op <- "~~"
      grp <- ifelse(rc[, 1] == rc[, 2], "Variances", "Covariances")
      name <- paste0(lhs, "~~", rhs)
      sel <- function(x) x[vidx]
    } else if (nm %in% slope_names) {
      rn <- rownames(res_el)
      cn <- colnames(res_el)
      if (is.null(rn)) rn <- as.character(seq_len(nrow(res_el)))
      if (is.null(cn)) cn <- as.character(seq_len(ncol(res_el)))
      grid <- expand.grid(r = seq_len(nrow(res_el)), c = seq_len(ncol(res_el)))
      lhs <- rn[grid$r]
      rhs <- cn[grid$c]
      op <- "~"
      grp <- "Regressions"
      name <- paste0(lhs, "~", rhs)
      sel <- function(x) as.vector(x)
    } else if (nm %in% int_names) {
      vn <- names(res_el)
      if (is.null(vn)) vn <- as.character(seq_along(res_el))
      lhs <- vn
      rhs <- ""
      op <- "~1"
      grp <- "Intercepts"
      name <- paste0(vn, "~1")
      sel <- function(x) as.vector(x)
    } else if (nm %in% th_names) {
      vn <- names(res_el)
      if (is.null(vn)) vn <- as.character(seq_along(res_el))
      lhs <- vn # already in "y1|t1" form
      rhs <- ""
      op <- ""
      grp <- "Thresholds"
      name <- vn
      sel <- function(x) as.vector(x)
    } else {
      next # unknown element type: skip
    }

    n_el <- length(name)
    parts[[nm]] <- data.frame(
      group = grp, lhs = lhs, op = op, rhs = rhs, name = name,
      res = sel(res_el),
      se = if (!is.null(se_el)) sel(se_el) else rep(NA_real_, n_el),
      z = if (!is.null(z_el)) sel(z_el) else rep(NA_real_, n_el),
      stringsAsFactors = FALSE
    )
  }

  if (length(parts) == 0L) {
    rows <- data.frame(
      group = character(0), lhs = character(0), op = character(0),
      rhs = character(0), name = character(0), res = numeric(0),
      se = numeric(0), z = numeric(0), stringsAsFactors = FALSE
    )
  } else {
    rows <- do.call(rbind, parts)
  }

  # drop rows for structurally fixed moments (a saturated mean or just-
  # identified threshold, the intercept of an ordinal variable, or an exactly
  # reproduced variance): these are not estimable residuals. The reliable
  # signal is a zero or unavailable standard error -- the point estimate itself
  # is only numerically (not exactly) zero. When no standard errors are
  # available (e.g. the gated multigroup + multilevel case), fall back to the
  # residual magnitude.
  if (any(is.finite(rows$se))) {
    keep <- is.finite(rows$se) & abs(rows$se) > 1e-08
  } else {
    keep <- is.finite(rows$res) & abs(rows$res) > 1e-06
  }
  rows <- rows[keep, , drop = FALSE]
  rownames(rows) <- NULL

  rows
}

# the flat (name / res / [se] / [z]) data.frame used by output = "table"
lav_residuals_table_block <- function(block_list, se = FALSE, zstat = FALSE,
                                      cov_diagonal = TRUE) {
  rows <- lav_residuals_table_rows(block_list, cov_diagonal = cov_diagonal)
  tab <- rows[, c("name", "res", "se", "z"), drop = FALSE]
  rownames(tab) <- NULL

  # drop the se/z columns if not requested
  if (!se) tab$se <- NULL
  if (!zstat) tab$z <- NULL

  tab
}

# for one block: the 'n_largest' residuals (in absolute value) per element
# group (Covariances, Variances, Intercepts, Thresholds, Regressions). Returns
# a data.frame with the group order preserved (used by output = "text").
lav_residuals_largest_block <- function(block_list, cov_diagonal = TRUE,
                                        n_largest = 5L) {
  rows <- lav_residuals_table_rows(block_list, cov_diagonal = cov_diagonal)
  if (nrow(rows) == 0L) {
    return(rows)
  }
  group_order <- c(
    "Covariances", "Variances", "Intercepts", "Thresholds", "Regressions"
  )
  rows$group <- factor(rows$group, levels = group_order)
  parts <- lapply(split(rows, rows$group, drop = TRUE), function(g) {
    g <- g[order(abs(g$res), decreasing = TRUE), , drop = FALSE]
    if (n_largest > 0L && n_largest < nrow(g)) {
      g <- g[seq_len(n_largest), , drop = FALSE]
    }
    g
  })
  out <- do.call(rbind, parts)
  out$group <- as.character(out$group)
  rownames(out) <- NULL
  out
}

# section title for the largest-residuals tables, reflecting the residual type
lav_residuals_largest_title <- function(type) {
  t <- lav_keyword_canonical(type)[1]
  if (t %in% c("raw", "rmr")) {
    return("Largest Raw Residuals")
  }
  if (t == "normalized") {
    return("Largest Normalized Residuals")
  }
  if (t == "standardized") {
    return("Largest Standardized Residuals")
  }
  if (t == "standardized.mplus") {
    return("Largest Standardized Residuals (Mplus)")
  }
  pretty <- switch(t,
    cor = "Cor.Bollen", cor.bentler = "Cor.Bentler", cor.eqs = "Cor.Bentler",
    cor.bollen = "Cor.Bollen", srmr = "Cor.Bentler", crmr = "Cor.Bollen",
    t
  )
  paste0("Largest Standardized Residuals (", pretty, ")")
}


# user-visible function
lavResiduals <- function(object, type = "cor_bentler", h1 = NULL,         # nolint
                         se = FALSE, zstat = TRUE,
                         summary = TRUE, elementwise = TRUE,
                         combine = FALSE,
                         usrmr_ci_level = 0.90, usrmr_close_h0 = 0.05,
                         h1_acov = "unstructured",
                         add_type = TRUE, add_labels = TRUE, add_class = TRUE,
                         drop_list_single_group = TRUE,
                         maximum_number = 0L, n_largest = 5L,
                         output = "list", acov = FALSE,
                        ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)
  # type: dots and underscores are interchangeable; the internal (and
  # stored) spelling is the dotted one
  type <- lav_keyword_canonical(type)

  # sam objects (issue #517)
  if (!is.null(object@internal$sam.method)) {
    if (lav_sam_local_flag(object)) {
      # delegate to the stored step-2 structural fit: the residuals of a
      # local SAM model are the residuals of the structural part (the
      # estimated latent moments vs the structural model)
      fit_pa <- lav_sam_struc_object(object)
      if (is.null(fit_pa)) {
        lav_msg_stop(gettext(
          "no stored structural fit found: this sam object was created by an
           older version of lavaan; please rerun sam()."))
      }
      lav_msg_note(gettext(
        "the residuals are computed for the structural part only (the
         estimated latent moments), conditional on the (fixed) measurement
         model of step 1."))
      object <- fit_pa
    } else {
      lav_msg_stop(gettext(
        "lavResiduals() is not available if sam_method = \"global\": the
         standard errors of the residuals require an h1 ACOV that a two-step
         (sam) procedure does not provide; use residuals() to inspect the
         raw residuals."))
    }
  }

  # normalize output argument ("pretty" is an alias for "text")
  output <- tolower(output)[1]
  if (output == "pretty") {
    output <- "text"
  }
  if (!output %in% c("list", "table", "text")) {
    lav_msg_stop(gettextf(
      "output= should be one of %s.",
      lav_msg_view(c("list", "table", "text"), "or")
    ))
  }

  # acov = TRUE: add the (joint) asymptotic covariance matrix of the
  # residuals to the list
  acov <- isTRUE(acov)
  if (acov && (output != "list" || !isTRUE(elementwise))) {
    lav_msg_stop(gettext(
      "acov = TRUE is only available if output = \"list\" and
       elementwise = TRUE."))
  }

  # for the table and text outputs we always need the standard errors
  # internally: they tell apart estimable residuals (finite, non-zero se) from
  # structurally fixed moments (zero/NA se), which are filtered out. The summary
  # statistics are not used by the table, so they are skipped there. The
  # 'summary' and 'elementwise' arguments are honored for both list and text
  # output (summary = FALSE -> no summary; elementwise = FALSE -> only summary).
  table_output <- (output == "table")
  text_output <- (output == "text")
  out <- lav_residuals(
    object = object, type = type, h1 = h1,
    se = se || table_output || (text_output && elementwise), zstat = zstat,
    summary = summary && !table_output,
    summary_options = list(
      se = TRUE, zstat = TRUE, pvalue = TRUE,
      unbiased = TRUE, unbiased_se = TRUE, unbiased_ci = TRUE,
      unbiased_ci_level = usrmr_ci_level, unbiased_zstat = TRUE,
      unbiased_test_val = usrmr_close_h0, unbiased_pvalue = TRUE
    ),
    h1_acov = h1_acov, add_type = add_type,
    add_labels = add_labels, add_class = add_class,
    drop_list_single_group = drop_list_single_group,
    summary_blocks_combined = combine, acov = acov
  )

  if (output == "table") {
    # variance (diagonal) residuals are informative for the raw-style metrics
    # but structurally zero in the correlation metrics, so we only list them
    # for the former
    cov_diagonal <- lav_keyword_canonical(type)[1] %in%
      c("raw", "rmr", "normalized", "standardized", "standardized.mplus")

    # one table per block (single block -> the list is not nested)
    nblocks <- lav_pt_nblocks(object@ParTable)
    out_list <- vector("list", length = nblocks)
    for (block in seq_len(nblocks)) {
      block_list <- if (nblocks == 1L) out else out[[block]]
      tab <- lav_residuals_table_block(block_list,
        se = se, zstat = zstat, cov_diagonal = cov_diagonal
      )

      # round the numeric columns
      num_cols <- intersect(c("res", "se", "z"), names(tab))
      tab[num_cols] <- lapply(tab[num_cols], round, digits = 3)

      # sort by absolute residual (largest first)
      tab <- tab[order(abs(tab$res), decreasing = TRUE), , drop = FALSE]
      rownames(tab) <- NULL

      # show first rows only (maximum_number == 0 -> all)
      maximum_number <- maximum_number
      if (maximum_number > 0L && maximum_number < nrow(tab)) {
        tab <- tab[seq_len(maximum_number), , drop = FALSE]
      }

      if (add_class) {
        class(tab) <- c("lavaan.data.frame", "data.frame")
      }
      out_list[[block]] <- tab
    }
    if (nblocks == 1L) {
      out <- out_list[[1]]
    } else {
      out <- out_list
      names(out) <- object@Data@block.label
    }
  } else if (output == "text") {
    out <- lav_residuals_list_to_text(out,
      type = type, nblocks = lav_pt_nblocks(object@ParTable),
      drop_single = drop_list_single_group, n_largest = n_largest,
      show_se = isTRUE(se), show_z = isTRUE(zstat), ci_level = usrmr_ci_level,
      combine = isTRUE(combine), do_summary = isTRUE(summary),
      do_largest = isTRUE(elementwise)
    )
  } else if (!elementwise) {
    # output = "list" but only the summary information is requested: return the
    # summary table(s), dropping the (element-wise) residual matrices
    nblocks <- lav_pt_nblocks(object@ParTable)
    if (nblocks == 1L) {
      blk <- if (drop_list_single_group) out else out[[1]]
      out <- blk[["summary"]]
    } else if (!is.null(out[["summary"]])) {
      out <- out[["summary"]] # combine = TRUE: a single (pooled) summary
    } else {
      block_names <- setdiff(names(out), "summary")
      sm <- lapply(out[block_names], function(b) b[["summary"]])
      names(sm) <- block_names
      out <- sm
    }
  } else {
    # output = "list", elementwise = TRUE -> nothing to do
  }

  out
}

# turn a lavResiduals(output = "list") result into the 'lavaan.residuals.summary'
# object that is printed in the lavaan style (largest residuals + summary
# tables). Factored out so both lavResiduals(output = "text") and the residuals
# section of summary() (lav_object_summary / lav_summary_print) can use it.
lav_residuals_list_to_text <- function(out, type, nblocks, drop_single = TRUE,
                                       n_largest = 5L, show_se = FALSE,
                                       show_z = TRUE, ci_level = 0.90,
                                       combine = FALSE, do_summary = TRUE,
                                       do_largest = TRUE) {
  # per-block residual lists
  if (nblocks == 1L) {
    blk <- if (drop_single) out else out[[1]]
    block_lists <- list(blk)
    block_labels <- ""
  } else {
    block_names <- setdiff(names(out), "summary")
    block_lists <- out[block_names]
    block_labels <- block_names
  }

  # summary table(s) -- some estimators (e.g. IV) do not produce residual
  # summary statistics, so the per-block 'summary' element may be missing;
  # keep summary_tables NULL in that case so nothing is printed
  summary_tables <- NULL
  if (do_summary) {
    if (nblocks == 1L) {
      summary_tables <- list(block_lists[[1]][["summary"]])
      names(summary_tables) <- ""
    } else if (!is.null(out[["summary"]])) {
      summary_tables <- list(out[["summary"]]) # combine = TRUE: one summary
      names(summary_tables) <- ""
    } else {
      summary_tables <- lapply(block_lists, function(b) b[["summary"]])
      names(summary_tables) <- block_labels
    }
    # drop blocks without a summary table; if none remain, store NULL
    keep <- !vapply(summary_tables, is.null, logical(1))
    summary_tables <- if (any(keep)) summary_tables[keep] else NULL
  }

  # largest residuals per block (variances only for raw-style metrics)
  largest <- NULL
  if (do_largest) {
    cov_diagonal <- lav_keyword_canonical(type)[1] %in%
      c("raw", "rmr", "normalized", "standardized", "standardized.mplus")
    largest <- lapply(block_lists, function(b) {
      lav_residuals_largest_block(b, cov_diagonal = cov_diagonal,
        n_largest = n_largest
      )
    })
    names(largest) <- block_labels
  }

  structure(
    list(
      type = type, largest = largest, summary_tables = summary_tables,
      show_se = isTRUE(show_se), show_z = isTRUE(show_z), ci_level = ci_level,
      combine = isTRUE(combine) && nblocks > 1L
    ),
    class = "lavaan.residuals.summary"
  )
}

# pretty-print a single residual summary table (one block), in the lavaan
# fit-measures style: a left-justified label column followed by one right-
# justified value column per moment block (e.g. cov / mean / total). The
# (biased) point estimate and its exact-fit test are separated from the
# (unbiased) estimate, its confidence interval and its close-fit test by a
# blank line, mirroring the RMSEA / Robust RMSEA layout.
lav_residuals_summary_print_one <- function(tab, metric, nd = 3L,
                                            ci_level = 0.90) {
  num_format <- paste0("%", max(8L, nd + 5L), ".", nd, "f")
  big_m <- toupper(metric)
  rn <- rownames(tab)
  cn <- colnames(tab)
  ci_pct <- format(round(ci_level * 100, 1))

  # capitalized column headers (text output only), following the style of
  # parameterEstimates(., output = "text")
  col_disp_map <- c(
    cov = "Cov", mean = "Mean", total = "Total", cor = "Cor",
    thresholds = "Th", res.cov = "Res.cov", res.int = "Res.int",
    res.th = "Res.th", res.slopes = "Res.slps"
  )
  cn_disp <- col_disp_map[cn]
  cn_disp[is.na(cn_disp)] <- cn[is.na(cn_disp)]
  cn_disp <- unname(cn_disp)

  # nice row labels
  label_map <- c(
    "Standard error",
    "Test statistic (exact fit, H0: value = 0)",
    "P-value (one-sided)",
    "Standard error",
    paste0(ci_pct, " Percent confidence interval - lower"),
    paste0(ci_pct, " Percent confidence interval - upper"),
    "H0 value (close fit)",
    "Test statistic (close fit)",
    "P-value (one-sided)"
  )
  names(label_map) <- c(
    paste0(metric, ".se"),
    paste0(metric, ".exactfit.z"),
    paste0(metric, ".exactfit.pvalue"),
    paste0("u", metric, ".se"),
    paste0("u", metric, ".ci.lower"),
    paste0("u", metric, ".ci.upper"),
    paste0("u", metric, ".closefit.h0.value"),
    paste0("u", metric, ".closefit.z"),
    paste0("u", metric, ".closefit.pvalue")
  )
  nice <- function(r) {
    if (r == metric) {
      return(big_m)
    }
    if (r == paste0("u", metric)) {
      return(paste0("Unbiased ", big_m, " (U", big_m, ")"))
    }
    if (!is.na(label_map[r])) {
      return(unname(label_map[r]))
    }
    r
  }
  labels <- vapply(rn, nice, character(1))

  # formatted value matrix (NA -> blank); the column width must also fit the
  # widest (display) column name. The extra +2 (rather than +1) shifts the
  # value column one space further right, so the digits line up with the
  # fit-measure values when printed by summary().
  val_w <- max(8L, nd + 5L, max(nchar(cn_disp))) + 2L
  vm <- matrix("", nrow(tab), length(cn))
  for (j in seq_along(cn)) {
    v <- tab[[cn[j]]]
    vm[, j] <- ifelse(is.na(v), "", sprintf(num_format, v))
  }

  lab_w <- 44L
  fmt_lab <- function(s) formatC(paste0("  ", s), width = lab_w, flag = "-")
  fmt_val <- function(s) formatC(s, width = val_w)

  # header (column names), then the rows, with a blank line before the unbiased
  # block
  ub_start <- match(paste0("u", metric), rn)
  lines <- paste0(
    fmt_lab(""), paste(vapply(cn_disp, fmt_val, character(1)), collapse = "")
  )
  for (i in seq_len(nrow(tab))) {
    if (!is.na(ub_start) && i == ub_start) {
      lines <- c(lines, "")
    }
    lines <- c(lines, paste0(
      fmt_lab(labels[i]),
      paste(vapply(seq_along(cn), function(j) fmt_val(vm[i, j]), character(1)),
        collapse = ""
      )
    ))
  }
  # terminate each line; the next section adds its own single leading blank line
  cat(paste0(lines, "\n"), sep = "")
}

# pretty-print a single block's largest-residuals table, in the style of
# parameterEstimates(., output = "text"): residual elements grouped into
# sections (Covariances, Variances, Intercepts, Thresholds, Regressions), with
# a left-justified "lhs op rhs" label and right-justified Residual / Std.Err /
# Z-value columns.
lav_residuals_largest_print_one <- function(df, show_se = FALSE,
                                            show_z = TRUE, nd = 3L) {
  if (nrow(df) == 0L) {
    cat("\n  (no non-zero residuals)\n")
    return(invisible())
  }
  num_format <- paste0("%", max(8L, nd + 5L), ".", nd, "f")
  val_w <- max(8L, nd + 5L) + 1L
  fmt_val <- function(s) formatC(s, width = val_w)
  fmt_num <- function(v) ifelse(is.na(v), "", sprintf(num_format, v))

  # "lhs op rhs" label (thresholds already carry their full "y1|t1" name)
  lab <- ifelse(df$op == "", df$lhs,
    ifelse(nzchar(df$rhs), paste(df$lhs, df$op, df$rhs), paste(df$lhs, df$op))
  )
  lab_w <- max(nchar(lab), 8L) + 4L
  fmt_lab <- function(s) formatC(paste0("  ", s), width = lab_w, flag = "-")

  col_hdr <- c("Residual", if (show_se) "Std.Err", if (show_z) "Z-value")
  lines <- paste0(
    fmt_lab(""), paste(vapply(col_hdr, fmt_val, character(1)), collapse = "")
  )
  group_order <- c(
    "Covariances", "Variances", "Intercepts", "Thresholds", "Regressions"
  )
  groups <- intersect(group_order, unique(df$group))
  for (g_idx in seq_along(groups)) {
    grp <- groups[g_idx]
    if (g_idx > 1L) {
      lines <- c(lines, "") # blank line between sections
    }
    lines <- c(lines, paste0(grp, ":"))
    for (i in which(df$group == grp)) {
      vals <- c(
        fmt_num(df$res[i]),
        if (show_se) fmt_num(df$se[i]),
        if (show_z) fmt_num(df$z[i])
      )
      lines <- c(lines, paste0(
        fmt_lab(lab[i]),
        paste(vapply(vals, fmt_val, character(1)), collapse = "")
      ))
    }
  }
  # shift the whole table two spaces to the right (blank lines stay empty)
  lines <- ifelse(nzchar(lines), paste0("  ", lines), lines)
  # terminate each line; the next section adds its own single leading blank line
  cat(paste0(lines, "\n"), sep = "")
}

# print method for the output = "text" result of lavResiduals(): first the
# largest residuals per block, then the residual summary table(s)
lav_residuals_summary_print <- function(x, ..., nd = 3L) {
  # ---- largest residuals (per block) ----
  if (!is.null(x$largest)) {
    cat("\n", lav_residuals_largest_title(x$type), ":\n", sep = "")
    multi <- length(x$largest) > 1L
    for (b in seq_along(x$largest)) {
      lab <- names(x$largest)[b]
      if (multi && !is.null(lab) && nzchar(lab)) {
        cat("\n  [ ", lab, " ]\n", sep = "")
      }
      cat("\n")
      lav_residuals_largest_print_one(x$largest[[b]],
        show_se = isTRUE(x$show_se), show_z = isTRUE(x$show_z), nd = nd
      )
    }
  }

  # ---- residual summary table(s) ----
  tables <- x$summary_tables
  if (length(tables) > 0L && !is.null(rownames(tables[[1]]))) {
    metric <- rownames(tables[[1]])[1] # "rmr" / "srmr" / "crmr"
    full_name <- switch(metric,
      rmr = "Root Mean Square Residual (RMR)",
      srmr = "Standardized Root Mean Square Residual (SRMR)",
      crmr = "Correlation Root Mean Square Residual (CRMR)",
      "Residual-based summary"
    )
    header <- full_name
    if (isTRUE(x$combine)) {
      header <- paste0(full_name, " (pooled across blocks)")
    }
    cat("\n", header, ":\n", sep = "")

    for (b in seq_along(tables)) {
      lab <- names(tables)[b]
      if (!is.null(lab) && nzchar(lab)) {
        cat("\n  [ ", lab, " ]\n", sep = "")
      }
      cat("\n")
      lav_residuals_summary_print_one(tables[[b]], metric, nd = nd,
        ci_level = if (is.null(x$ci_level)) 0.90 else x$ci_level
      )
    }
  }

  invisible(x)
}

# summary_options with everything switched off; used for the settings where
# we only report point estimates (no SE, no z, no unbiased statistics)
lav_residuals_summary_options_off <- function() {
  list(
    se = FALSE, zstat = FALSE,
    pvalue = FALSE, unbiased = FALSE,
    unbiased_se = FALSE,
    unbiased_ci = FALSE, unbiased_ci_level = 0.90,
    unbiased_zstat = FALSE, unbiased_test_val = 0.05,
    unbiased_pvalue = FALSE
  )
}

# resolve a user-provided h1= argument to a 'lavh1' list (list with an
# $implied element), so it can be swapped into object@h1 and used as the
# observed (saturated) sample statistics. Accepts:
#  - a fitted lavaan object       -> its @h1 slot
#  - a lavh1 list (has $implied)  -> as-is
#  - an implied-moments list      -> wrapped as list(implied = .)
# Returns NULL when no user override is requested (h1 is NULL or logical).
lav_residuals_resolve_h1 <- function(object, h1 = NULL) {
  if (is.null(h1) || is.logical(h1)) {
    return(NULL)
  }

  if (inherits(h1, "lavaan")) {
    lavh1 <- h1@h1
    if (length(lavh1) == 0L || is.null(lavh1$implied)) {
      lav_msg_stop(gettext(
        "the h1= lavaan object has no (non-empty) h1 slot; refit it with the
         default option h1 = TRUE"))
    }
  } else if (is.list(h1)) {
    if (!is.null(h1$implied)) {
      lavh1 <- h1 # already a lavh1 list
    } else if (!is.null(h1$cov) || !is.null(h1$res.cov)) {
      lavh1 <- list(implied = h1) # an 'implied' moments list
    } else {
      lav_msg_stop(gettext(
        "the h1= list must be a lavh1 list (with an 'implied' element) or an
         implied-moments list (with a 'cov' or 'res.cov' element)"))
    }
  } else {
    lav_msg_stop(gettext(
      "h1= must be a fitted lavaan object, a lavh1 list, or a moments list"))
  }

  # check that the saturated moments are compatible with the fitted object
  # (two-level: the saturated moments are always unconditional)
  cov_nm <- if (object@Model@conditional.x &&
                !lav_residuals_uncond_2l(object)) {
    "res.cov"
  } else {
    "cov"
  }
  usr_cov <- lavh1$implied[[cov_nm]]
  if (is.null(usr_cov) || !is.list(usr_cov)) {
    lav_msg_stop(gettextf(
      "the h1= implied moments must contain a (per-block) list element %s",
      dQuote(cov_nm)))
  }
  ref_cov <- object@h1$implied[[cov_nm]]
  if (!is.null(ref_cov)) {
    if (length(usr_cov) != length(ref_cov)) {
      lav_msg_stop(gettext(
        "the h1= saturated model has a different number of blocks/groups than
         the fitted object"))
    }
    for (b in seq_along(ref_cov)) {
      if (!all(dim(as.matrix(usr_cov[[b]])) == dim(as.matrix(ref_cov[[b]])))) {
        lav_msg_stop(gettextf(
          "the h1= saturated model and the fitted object have incompatible
           dimensions in block %d", b))
      }
    }
  }

  lavh1
}

# main function
lav_residuals <- function(object, type = "raw", h1 = TRUE,
                          se = FALSE, zstat = FALSE, summary = FALSE,
                          summary_options = list(
                            se = TRUE, zstat = TRUE,
                            pvalue = TRUE, unbiased = TRUE, unbiased_se = TRUE,
                            unbiased_ci = TRUE, unbiased_ci_level = 0.90,
                            unbiased_zstat = FALSE, unbiased_test_val = 0.05,
                            unbiased_pvalue = FALSE
                          ),
                          h1_acov = "unstructured", add_type = FALSE,
                          rename_cov_cor = FALSE,
                          add_labels = FALSE, add_class = FALSE,
                          drop_list_single_group = FALSE,
                          summary_blocks_combined = FALSE,
                          acov = FALSE) {
  lav_object_casewise_check(object, gettext("residuals"))
  # check object
  object <- lav_object_check_version(object)

  # user-provided saturated model (h1=)? if so, swap it into object@h1 so the
  # observed (saturated) sample statistics -- and their ACOV -- are taken from
  # it; the model-implied moments still come from 'object'
  if (is.null(h1)) {
    h1 <- TRUE
  } else if (is.logical(h1)) {
    # logical TRUE/FALSE: use object's own saturated model (keep as-is)
  } else if (inherits(h1, "lavaan") || is.list(h1)) {
    object@h1 <- lav_residuals_resolve_h1(object, h1)
    h1 <- TRUE
  } else {
    lav_msg_stop(gettext(
      "h1= must be NULL, logical, a fitted lavaan object, a lavh1 list, or a
       moments list"))
  }

  # working version summary options
  summary_options_1 <- summary_options

  # type (dots and underscores are interchangeable)
  type <- lav_keyword_canonical(type)[1]

  # check type
  if (!type %in% c(
    "raw", "cor", "cor.bollen", "cor.bentler", "cor.eqs",
    "rmr", "srmr", "crmr",
    "normalized", "standardized", "standardized.mplus"
  )) {
    lav_msg_stop(gettext("unknown argument for type:"), dQuote(type))
  }

  # if cor, choose 'default'
  if (type == "cor") {
    if (object@Options$mimic == "EQS") {
      type <- "cor.bentler"
    } else {
      type <- "cor.bollen"
    }
  }
  if (type == "cor.eqs") {
    type <- "cor.bentler"
  }
  if (type == "rmr") {
    type <- "raw"
  }
  if (type == "srmr") {
    type <- "cor.bentler"
  }
  if (type == "crmr") {
    type <- "cor.bollen"
  }

  # slots
  lavdata <- object@Data
  lavmodel <- object@Model

  # residual SEs/summaries are supported for the unconditional case (pure
  # categorical, continuous, and mixed continuous + ordinal) as well as the
  # conditional.x case (the moment vector then includes a regression-slopes
  # block, both for categorical and continuous models); nothing to disable.

  # change options if estimator = "IV"
  # The IV (MIIV-2SLS) estimator does not minimize an ML/GLS discrepancy
  # function, so the standardized residual ACOV (Ogasawara, 2001; Bentler &
  # Dijkstra, 1985) -- which the per-element SEs/z-statistics and the SRMR
  # exact-fit/close-fit tests rely on -- is not valid here (the projection
  # matrix Q = I - Delta A0^-1 Delta' A1 assumes the estimator minimizes the
  # corresponding discrepancy). The residual point estimates (raw residuals,
  # RMR/SRMR/CRMR) are plain functions of the residuals and remain valid, so
  # we keep the summary but report point estimates only (no SE/z/tests).
  if (lavmodel@estimator == "IV") {
    zstat <- se <- FALSE
    summary_options_1 <- lav_residuals_summary_options_off()
    if (acov) {
      lav_msg_warn(gettext(
        "the asymptotic covariance matrix of the residuals is not available
         if estimator = \"IV\"."))
      acov <- FALSE
    }
  }

  # two-level + categorical data: the standard errors of the residuals and the
  # summary table are not available (yet): point estimates only
  if (lavdata@nlevels > 1L && lavmodel@categorical) {
    zstat <- se <- summary <- FALSE
    if (acov) {
      lav_msg_warn(gettext(
        "the asymptotic covariance matrix of the residuals is not available
         (yet) for two-level models with categorical data."))
      acov <- FALSE
    }
  }

  # observed and fitted sample statistics
  obs_list <- lav_inspect_sampstat(object,
    h1 = h1,
    add_labels = add_labels, add_class = add_class,
    drop_list_single_group = FALSE
  )
  est_list <- lav_inspect_implied(object,
    add_labels = add_labels, add_class = add_class,
    drop_list_single_group = FALSE
  )
  # blocks
  nblocks <- length(obs_list)

  # multilevel: for the variables that are shared by both levels, only
  # the sum of the within-level and the between-level mean is identified;
  # the observed (h1) statistics store this sum in the between-level mean
  # (the within-level mean is zero). Use the same convention for the
  # model-implied means, so that the mean residuals are meaningful (they
  # would otherwise be nonzero for a model that fits the means perfectly,
  # eg if a shared variable is regressed on a within-level covariate with
  # a nonzero mean)
  # (also if conditional.x = TRUE: the two-level statistics are then
  # available in the unconditional format only, see below)
  if (lavdata@nlevels > 1L && lavmodel@meanstructure &&
      !lavmodel@categorical) {
    for (g in seq_len(lavdata@ngroups)) {
      b_w <- (g - 1L) * lavdata@nlevels + 1L
      ov_w <- lav_object_ov_names_layout(object)[[b_w]]
      if (is.null(est_list[[b_w]][["mean"]])) {
        next
      }
      for (l in seq_len(lavdata@nlevels)[-1L]) {
        b_l <- (g - 1L) * lavdata@nlevels + l
        ov_l <- lav_object_ov_names_layout(object)[[b_l]]
        shared <- ov_w[ov_w %in% ov_l]
        if (length(shared) == 0L ||
            is.null(est_list[[b_l]][["mean"]])) {
          next
        }
        w_idx <- match(shared, ov_w)
        l_idx <- match(shared, ov_l)
        est_list[[b_l]][["mean"]][l_idx] <-
          est_list[[b_l]][["mean"]][l_idx] +
          est_list[[b_w]][["mean"]][w_idx]
        est_list[[b_w]][["mean"]][w_idx] <- 0
      }
    }
  }

  # two-level (continuous) + conditional.x: the observed and the
  # model-implied statistics are in the unconditional format (mean, cov;
  # including the exogenous covariates), just like the residuals of the
  # equivalent conditional.x = FALSE (fixed.x = TRUE) model
  condx_flag <- lavmodel@conditional.x && !lav_residuals_uncond_2l(object)

  # pre-scale?
  if (type %in% c("cor.bentler", "cor.bollen")) {
    for (b in seq_len(nblocks)) {
      var_obs <- if (condx_flag) {
        diag(obs_list[[b]][["res.cov"]])
      } else {
        diag(obs_list[[b]][["cov"]])
      }
      var_est <- if (condx_flag) {
        diag(est_list[[b]][["res.cov"]])
      } else {
        diag(est_list[[b]][["cov"]])
      }

      # rescale obsList
      obs_list[[b]] <-
        lav_residuals_rescale(x = obs_list[[b]], diag_cov = var_obs)
      # rescale estList
      if (type == "cor.bentler") { # use obsList
        est_list[[b]] <-
          lav_residuals_rescale(x = est_list[[b]], diag_cov = var_obs)
      } else if (type == "cor.bollen") { # use estList for COV only
        est_list[[b]] <- lav_residuals_rescale(
          x = est_list[[b]],
          diag_cov = var_est, diag_cov2 = var_obs
        )
      }

      # standardize the regression slopes (conditional.x, both continuous and
      # categorical): b -> b * s.x / s.y, using the observed SDs for both obs
      # and est (like the intercepts), so the slope residual is in the
      # standardized metric. For categorical endogenous variables s.y = 1
      # (unit-variance latent response), so the factor reduces to s.x.
      if (condx_flag) {
        s_x <- sqrt(diag(obs_list[[b]][["cov.x"]]))
        scale_sl <- outer(1 / sqrt(var_obs), s_x) # [j, k] = s.x[k] / s.y[j]
        obs_list[[b]][["res.slopes"]] <-
          obs_list[[b]][["res.slopes"]] * scale_sl
        est_list[[b]][["res.slopes"]] <-
          est_list[[b]][["res.slopes"]] * scale_sl
      }
    }
  }

  # compute residuals: (observed - implied)
  res_list <- vector("list", length = nblocks)
  for (b in seq_len(nblocks)) {
    res_list[[b]] <- lapply(seq_along(obs_list[[b]]),
      FUN = function(el) {
        obs_list[[b]][[el]] - est_list[[b]][[el]]
      }
    )
    # always name the elements, even if add_labels = FALSE
    names_1 <- names(obs_list[[b]])
    names(res_list[[b]]) <- names_1
  }

  # do we need seList?
  #
  # ACOV.obs (the ACOV of the observed h1 sample statistics) is the expensive
  # building block underlying both the residual SEs and the summary statistics
  # SEs. We compute it (at most) once here and pass it down to avoid computing
  # it twice (see issue #291).
  #
  # the ACOV of the residuals themselves (acov_res) is computed here if it is
  # part of the output (acov = TRUE), or if it is needed more than once; it
  # is then passed down
  acov_obs <- NULL
  acov_res <- NULL
  if (se || zstat) {
    acov_type <- type
    acov_z_type <- "standardized"
  } else if (type %in% c("normalized", "standardized", "standardized.mplus")) {
    # normalized/standardized residuals: the ACOV of the raw residuals
    acov_type <- "raw"
    acov_z_type <- type
  } else {
    acov_type <- type
    acov_z_type <- "standardized"
  }
  # (also if the standard errors and the summary need the same matrix: it is
  # then computed only once, see issue #672)
  if (acov || ((se || zstat) && summary)) {
    acov_obs <- lav_residuals_acov_obs(object, h1_acov = h1_acov)
    acov_res <- lav_residuals_acov(object,
      type = acov_type, z_type = acov_z_type,
      h1_acov = h1_acov, acov_obs = acov_obs
    )
  }
  if (se || zstat) {
    if (is.null(acov_obs)) {
      acov_obs <- lav_residuals_acov_obs(object, h1_acov = h1_acov)
    }
    se_list <- lav_residuals_se(object,
      type = type, z_type = "standardized",
      h1_acov = h1_acov,
      add_class = add_class, add_labels = add_labels,
      acov_obs = acov_obs, acov_res = acov_res
    )
  } else if (type %in% c("normalized", "standardized", "standardized.mplus")) {
    if (is.null(acov_obs)) {
      acov_obs <- lav_residuals_acov_obs(object, h1_acov = h1_acov)
    }
    se_list <- lav_residuals_se(object,
      type = "raw", z_type = type,
      h1_acov = h1_acov,
      add_class = add_class, add_labels = add_labels,
      acov_obs = acov_obs, acov_res = acov_res
    )
  } else {
    se_list <- NULL
  }

  # normalize/standardize?
  if (type %in% c("normalized", "standardized", "standardized.mplus")) {
    for (b in seq_len(nblocks)) {
      if (add_labels) {
        names_1 <- names(res_list[[b]])
      }
      res_list[[b]] <- lapply(seq_along(res_list[[b]]),
        FUN = function(el) {
          a_1 <- res_list[[b]][[el]]
          b_1 <- se_list[[b]][[el]]
          near_zero_idx <- which(abs(a_1) < 1e-05)
          if (length(near_zero_idx) > 0L) {
            b_1[near_zero_idx] <- 1
          }
          a_1 / b_1
        }
      )
      if (add_labels) {
        names(res_list[[b]]) <- names_1
      }
    }
  }

  # add se
  res_list_orig <- res_list
  if (se) {
    for (b in seq_len(nblocks)) {
      names_res <- names(res_list[[b]])
      names_se <- paste0(names_res, ".se")
      res_list[[b]] <- c(res_list[[b]], se_list[[b]])
      names(res_list[[b]]) <- c(names_res, names_se)
    }
  }


  # add zstat
  if (zstat) {
    for (b in seq_len(nblocks)) {
      names_res <- names(res_list[[b]])
      names_z <- paste0(names(res_list_orig[[b]]), ".z")
      tmp <- lapply(seq_along(res_list_orig[[b]]),
        FUN = function(el) {
          a_1 <- res_list_orig[[b]][[el]]
          b_1 <- se_list[[b]][[el]]
          # NOTE: which threshold should we use?
          # used to be 1e-05
          # changed to 1e-04 in 0.6-4
          near_zero_idx <- which(abs(a_1) < 1e-04)
          if (length(near_zero_idx) > 0L) {
            # B[near_zero_idx] <- as.numeric(NA)
            b_1[near_zero_idx] <- 1.0
          }
          a_1 / b_1
        }
      )
      res_list[[b]] <- c(res_list[[b]], tmp)
      names(res_list[[b]]) <- c(names_res, names_z)
    }
  }

  # add summary statistics (rms, mabs)
  if (summary) {
    summary_options_1 <- lav_snake_case(summary_options_1)
    # lav_residuals_summary() computes its ACOV.obs using h1_acov =
    # "unstructured"; reuse the one we already have if it matches (issue #291)
    summary_acov_obs <- if (identical(h1_acov, "unstructured")) {
      acov_obs
    } else {
      NULL
    }
    # the normalized/standardized residuals are z-statistics of the raw
    # residuals: their summary is the summary of the raw residuals (RMR)
    summary_type <- type
    if (type %in% c("normalized", "standardized", "standardized.mplus")) {
      summary_type <- "raw"
    }
    # the same holds for the ACOV of the residuals, if it was computed above
    # (for the same type of residuals, with h1_acov = "unstructured")
    summary_acov_res <- NULL
    if (!is.null(acov_res) && identical(h1_acov, "unstructured") &&
        acov_z_type == "standardized") {
      summary_acov_res <- acov_res
      # all the other types are (functions of) the raw residuals
      attr(summary_acov_res, "type") <-
        if (acov_type %in% c("cor.bentler", "cor.bollen")) {
          acov_type
        } else {
          "raw"
        }
    }
    args <- c(
      list(
        object = object, type = summary_type, h1_acov = h1_acov,
        add_class = add_class,
        summary_blocks_combined = summary_blocks_combined,
        acov_obs = summary_acov_obs, acov_res = summary_acov_res
      ),
      summary_options_1
    )
    sum_stat <- do.call("lav_residuals_summary", args)
    if (isTRUE(attr(sum_stat, "combined"))) {
      # a single overall summary table (across all blocks); attached at the top
      # level of the output (see below), not per block
      combined_summary <- sum_stat[[1]][[1]]
    } else {
      for (b in seq_len(nblocks)) {
        names_1 <- names(res_list[[b]])
        res_list[[b]] <- c(res_list[[b]], list(sum_stat[[b]][[1]])) # only 1
        names_1 <- c(names_1, "summary")
        names(res_list[[b]]) <- names_1
      }
    }
  }

  # last: add type
  if (add_type) {
    for (b in seq_len(nblocks)) {
      names_1 <- names(res_list[[b]])
      res_list[[b]] <- c(type, res_list[[b]])
      names_1 <- c("type", names_1)
      names(res_list[[b]]) <- names_1
    }
  }

  # optional: rename 'cov' to 'cor' (if type = "cor")
  if (rename_cov_cor && type %in% c("cor.bentler", "cor.bollen")) {
    for (b in seq_len(nblocks)) {
      names_1 <- names(res_list[[b]])
      names_1 <- gsub("cov", "cor", names_1, fixed = TRUE)
      names(res_list[[b]]) <- names_1
    }
  }


  # output
  out <- res_list
  if (nblocks == 1L && drop_list_single_group) {
    out <- out[[1]]
  } else {
    if (lavdata@nlevels == 1L &&
      length(lavdata@group.label) > 0L) {
      names(out) <- unlist(lavdata@group.label)
    } else if (lavdata@nlevels > 1L &&
      length(lavdata@group.label) == 0L) {
      names(out) <- lavdata@level.label
    } else if (lavdata@nlevels > 1L) {
      # multigroup + multilevel: one block per group x level (group-major)
      names(out) <- paste(rep(unlist(lavdata@group.label),
                              each = lavdata@nlevels),
                          rep(lavdata@level.label, times = lavdata@ngroups),
                          sep = ".")
    }
  }

  # combined summary (combine = TRUE): a single overall table,
  # attached at the top level so it is reachable as out$summary (consistent with
  # the single-block case), rather than repeated/omitted per block
  if (summary && exists("combined_summary", inherits = FALSE)) {
    out$summary <- combined_summary
  }

  # the asymptotic covariance matrix of the residuals (acov = TRUE): a
  # single (joint) matrix for all the groups (and levels), attached at the
  # top level
  if (acov) {
    out$acov <- lav_residuals_acov_joint(object,
      acov_res = acov_res,
      add_labels = add_labels, add_class = add_class
    )
  }

  out
}

# the joint (stacked over the groups) ACOV of the residuals, as returned by
# lavResiduals(acov = TRUE); acov_res is the output of lav_residuals_acov()
#
# the order of the rows/columns is the order of the (internal) vector of
# sample statistics, which depends on the setting (continuous/categorical
# data, conditional.x, multilevel); therefore, the matrix has row/column
# names (if add_labels = TRUE): lhs~~rhs for the (co)variances, lhs~1 for the
# means/intercepts, lhs|t1 for the thresholds and lhs~rhs for the regression
# slopes (conditional.x), followed by .g2, .g3, ... for the second, third,
# ... group, and by .l2 for the second level (as in the names of coef())
lav_residuals_acov_joint <- function(object, acov_res = NULL,
                                     add_labels = TRUE, add_class = FALSE) {
  out <- attr(acov_res, "full")
  if (is.null(out)) {
    out <- lav_mat_bdiag(acov_res)
  }
  out <- unname(as.matrix(out))

  if (add_labels) {
    names_1 <- unlist(lav_residuals_acov_names(object, acov_res = acov_res))
    if (length(names_1) == nrow(out)) {
      rownames(out) <- colnames(out) <- names_1
    }
  }
  if (add_class) {
    class(out) <- c("lavaan.matrix.symmetric", "matrix")
  }

  out
}

# the names of the rows/columns of the ACOV of the residuals (per group)
#
# we do not hard-code the layout of the vector of sample statistics here:
# lav_residuals_se() is used to map a vector of positions (1, 2, 3, ...,
# instead of the standard errors) to the (labeled) elements of the output
# of lavResiduals(), so that the names always correspond to the elements
# where the standard errors are shown
lav_residuals_acov_names <- function(object, acov_res = NULL) {
  lavdata <- object@Data
  ngroups <- lavdata@ngroups
  nlevels <- lavdata@nlevels

  # 'ACOV' matrices with the squared positions on the diagonal
  n_g <- vapply(acov_res, NROW, integer(1L))
  acov_pos <- lapply(n_g, function(n) diag(seq_len(n)^2, nrow = n))
  pos_list <- lav_residuals_se(object,
    add_class = FALSE, add_labels = TRUE, acov_res = acov_pos
  )

  out <- vector("list", length = ngroups)
  for (g in seq_len(ngroups)) {
    names_g <- paste0("r", seq_len(n_g[g])) # should all be overwritten
    for (l in seq_len(nlevels)) {
      b <- (g - 1L) * nlevels + l
      for (el in names(pos_list[[b]])) {
        x <- pos_list[[b]][[el]]
        if (is.null(x) || el %in% c("cov.x.se", "mean.x.se")) {
          next
        }
        if (el %in% c("cov.se", "res.cov.se")) {
          # lower triangle, including the diagonal
          keep <- which(lower.tri(x, diag = TRUE))
          pos <- x[keep]
          lab <- paste0(colnames(x)[col(x)[keep]], "~~",
                        rownames(x)[row(x)[keep]])
        } else if (el == "res.slopes.se") {
          pos <- as.vector(x)
          lab <- paste0(rownames(x)[as.vector(row(x))], "~",
                        colnames(x)[as.vector(col(x))])
        } else if (el == "th.se") {
          pos <- as.vector(x)
          lab <- names(x)
        } else {
          # mean.se, res.int.se
          pos <- as.vector(x)
          lab <- paste0(names(x), "~1")
        }
        ok <- which(is.finite(pos) & pos > 0)
        names_g[round(pos[ok])] <- lab[ok]
      }
      # suffix: second, third, ... group and/or level
      suffix <- paste0(
        if (g > 1L) paste0(".g", g) else "",
        if (l > 1L) paste0(".l", l) else ""
      )
      if (nchar(suffix) > 0L) {
        # the positions of this block
        blk_pos <- unlist(lapply(pos_list[[b]], function(x) {
          x <- as.vector(x)
          round(x[is.finite(x) & x > 0])
        }))
        blk_pos <- unique(blk_pos)
        names_g[blk_pos] <- paste0(names_g[blk_pos], suffix)
      }
    }
    out[[g]] <- names_g
  }

  out
}

# compute ACOV for the observed h1 sample statistics (ACOV == Gamma/n_g)
#
# This is the (often expensive) building block underlying all residual
# standard errors. It only depends on 'object' and 'h1_acov' (NOT on 'type'
# or 'z_type'), so it can be computed once and reused across the various
# lav_residuals_acov() calls (see issue #291).
lav_residuals_acov_obs <- function(object, h1_acov = "unstructured") {
  lavsamplestats <- object@SampleStats

  if (!is.null(lavsamplestats@NACOV[[1]])) {
    nacov_obs <- lavsamplestats@NACOV
                # if this changes, tag @TDJorgensen in commit message
    # @NACOV[[g]] stores Gamma_g = Cov(sqrt(n_g) s_g) (see the SCALING
    # CONVENTIONS note in lav_samplestats_gamma.R), so ACOV(s_g) =
    # NACOV[[g]] / n_g. (before 0.7-1, this divided by ntotal instead,
    # shrinking all multigroup residual SEs by the factor sqrt(n_g/ntotal);
    # the h1_acov branch below always used 1/n_g.)
    acov_obs <- lapply(seq_along(nacov_obs), function(g) {
      nacov_obs[[g]] / lavsamplestats@nobs[[g]]
    })
  } else {
    acov_obs <- lav_model_h1_acov(
      lavobject = lav_residuals_uncond_2l_object(object),
      h1_information = h1_acov
    )
  }

  acov_obs
}

# two-level (continuous) + conditional.x: the residuals (and their standard
# errors) are computed in the unconditional statistic space (per level:
# mean, vech(cov), including the exogenous covariates), the format of the
# two-level observed (h1) and model-implied statistics
lav_residuals_uncond_2l <- function(object) {
  object@Model@conditional.x && object@Data@nlevels > 1L &&
    !object@Model@categorical
}

# the names of the observed variables per block, in the order of the
# (unconditional) sample statistics, h1 moments and model-implied moments
# of the block; this is the order of the parameter table (pta$vnames$ov),
# except for two-level models with conditional.x = TRUE: there, the 'y'
# variables come first, followed by the covariates of the level (see
# lav_step03_data() and lav_model_implied_cond2uncond())
lav_object_ov_names_layout <- function(object) {
  ov_names <- object@pta$vnames$ov
  lavdata <- object@Data
  if (lavdata@nlevels > 1L && object@Model@conditional.x &&
      length(lavdata@ov.names.l) == lavdata@ngroups) {
    for (g in seq_len(lavdata@ngroups)) {
      for (l in seq_len(lavdata@nlevels)) {
        b <- (g - 1L) * lavdata@nlevels + l
        tmp <- lavdata@ov.names.l[[g]][[l]]
        if (b <= length(ov_names) && length(tmp) == length(ov_names[[b]]) &&
            all(tmp %in% ov_names[[b]])) {
          ov_names[[b]] <- tmp
        }
      }
    }
  }
  ov_names
}

# the 'unconditional' version of a two-level conditional.x object, to
# compute the h1 information matrices in the unconditional statistic space
# (only the model-implied statistics and the conditional.x flag are
# changed; do not use this object to compute Delta)
lav_residuals_uncond_2l_object <- function(object) {
  if (lav_residuals_uncond_2l(object)) {
    object@implied <- lav_model_implied_cond2uncond(object@implied)
    object@Model@conditional.x <- FALSE
  }
  object
}

# Delta, in the statistic space of the residuals
lav_residuals_delta <- function(object) {
  mm_delta <- lavTech(object, "delta")
  if (lav_residuals_uncond_2l(object)) {
    mm_delta <- lav_model_delta_cond2uncond(
      delta = mm_delta, lavimplied = object@implied,
      lavmodel = object@Model
    )
  }
  mm_delta
}

# return ACOV as list per group
#
# 'acov_obs' (the ACOV of the observed h1 sample statistics) may be passed in
# by the caller to avoid recomputing it; if NULL, it is computed here.
lav_residuals_acov <- function(object, type = "raw", z_type = "standardized",
                               h1_acov = "unstructured", acov_obs = NULL) {
  # check type
  if (z_type %in% c("normalized", "standardized.mplus") && type != "raw") {
    lav_msg_stop(gettextf(
      "z_type = %1$s can only be used with type = %2$s",
      dQuote(z_type), dQuote("raw")))
  }

  # slots
  lavdata <- object@Data
  lavmodel <- object@Model

  # return list per group
  acov_res <- vector("list", length = lavdata@ngroups)

  # compute ACOV for observed h1 sample statistics (reuse if provided)
  if (is.null(acov_obs)) {
    acov_obs <- lav_residuals_acov_obs(object, h1_acov = h1_acov)
  }

  # continuous correlation structure (GLS/WLS/ULS, not the Delta-augmented
  # ML route): the moment vector has no entries for the fixed unit
  # variances. Expand ACOV(s), the h1 information weights and Delta to the
  # full [means, vech(cov)] layout (zero rows/columns for the fixed
  # diagonal), so that the cov->cor jacobians, the SE mapping and the
  # residual summaries below can use the standard continuous layout; the
  # fixed diagonal residuals are then structurally zero with zero variance
  expand <- lav_residuals_corstruct_expand(object)
  if (!is.null(expand)) {
    acov_obs <- lav_residuals_corstruct_apply(acov_obs, expand, "cov")
  }

  # shortcut for normalized
  if (z_type == "normalized") {
    acov_res <- acov_obs
    attr(acov_res, "full") <- lav_mat_bdiag(acov_obs)
    return(acov_res)
  } else {
    if (z_type == "standardized") {
      a1 <- lav_model_h1_info(lav_residuals_uncond_2l_object(object))
      if (lavmodel@estimator == "DWLS" || lavmodel@estimator == "ULS") {
        # A1 is diagonal matrix
        a1 <- lapply(a1, diag)
      }
      if (!is.null(expand)) {
        a1 <- lav_residuals_corstruct_apply(a1, expand, "cov")
      }
      if (type %in% c("cor.bentler", "cor.bollen")) {
        sampstat <- lavTech(object, "sampstat")
      }
    } else if (z_type == "standardized.mplus") {
      vcov_1 <- lavTech(object, "vcov")
    }
    mm_delta <- lav_residuals_delta(object)
    if (!is.null(expand)) {
      mm_delta <- lav_residuals_corstruct_apply(mm_delta, expand, "rows")
    }
  }

  if (z_type == "standardized") {
    # see Ogasawara (2001) using Bentler & Dijkstra (1985) eq 1.7.4

    # NVarCov, but always 'not' robust
    #
    # new in 0.6-6: to ensure Q is a projection matrix, we
    #               force observed.information = "h1"
    #               (only needed if information is observed)
    this_options <- object@Options
    this_options$observed.information[1] <- "h1"
    a0_inv <- lav_model_info(
      lavmodel = lavmodel,
      lavsamplestats = object@SampleStats,
      lavdata = lavdata,
      lavcache = object@Cache,
      lavimplied = object@implied,
      lavh1 = object@h1,
      lavoptions = this_options,
      extra = FALSE,
      augmented = TRUE,
      inverted = TRUE,
      use_ginv = TRUE
    )

    # ACOV of the residual vector STACKED over all groups: linearizing,
    #   r_g = (s_g - sigma_g)
    #         - Delta_g a0_inv sum_h gw_h Delta_h' A1_h (s_h - sigma_h)
    # i.e. r = Q (s - sigma) with
    #   Q = I - Delta a0_inv Delta' W,   W = bdiag(gw_g A1_g)
    #   ACOV(r) = Q bdiag(ACOV(s_g)) Q'
    # Under across-group equality constraints a0_inv (the constrained,
    # augmented inverse) is NOT block-diagonal across the groups, so the
    # diagonal blocks of ACOV(r) pick up Var(sigma-hat_g) contributions
    # from every group's sampling variability. (before 0.7-1, this was
    # computed per group as Q_gg ACOV(s_g) Q_gg', which drops those
    # cross-group terms and understates the residual SEs whenever equality
    # constraints couple the groups; without such constraints the two
    # coincide.)
    # (the same group weights as used for the information matrix a0_inv;
    #  two-level ML: J_g / J, see lav_model_info_group_w())
    gw_all <- lav_model_info_group_w(
      lavsamplestats = object@SampleStats, lavdata = lavdata,
      lavmodel = lavmodel
    )
                 # if this changes, tag @TDJorgensen in commit message
    delta_all <- do.call(rbind, mm_delta)
    w_all <- lav_mat_bdiag(lapply(
      seq_len(lavdata@ngroups),
      function(g) gw_all[g] * a1[[g]]
    ))
    q_all <- diag(nrow = nrow(delta_all)) -
      delta_all %*% a0_inv %*% t(delta_all) %*% w_all
    acov_res_all <- q_all %*% lav_mat_bdiag(acov_obs) %*% t(q_all)

    # start/end of each group's block in the stacked matrix
    block_n <- vapply(acov_obs, nrow, integer(1L))
    block_end <- cumsum(block_n)
    block_start <- block_end - block_n + 1L

    # per-group cov->cor correction matrices (NULL if type == "raw"),
    # collected to also correct the full stacked matrix afterwards
    cor_mat <- vector("list", lavdata@ngroups)
  }

  # for each group, compute ACOV
  for (g in seq_len(lavdata@ngroups)) {
    if (z_type == "standardized.mplus") { # simplified formula
      # also used by LISREL?
      # see https://www.statmodel.com/download/StandardizedResiduals.pdf

      acov_est_g <- mm_delta[[g]] %*% vcov_1 %*% t(mm_delta[[g]])
      acov_res[[g]] <- acov_obs[[g]] - acov_est_g
    } else if (z_type == "standardized") {
      # this group's diagonal block of the stacked ACOV(r)
      idx_g <- block_start[g]:block_end[g]
      acov_res[[g]] <- acov_res_all[idx_g, idx_g, drop = FALSE]

      # correct ACOV.res for type = "cor.bentler" or type = "cor.bollen"
      if (type == "cor.bentler") {
        if (lavmodel@categorical) {
          mixed_or_condx <- lavmodel@conditional.x ||
            length(unlist(lavmodel@num.idx)) > 0L
          if (mixed_or_condx) {
            # mixed continuous + ordinal and/or conditional.x: transform to
            # correlation metric using the (residual) covariance matrix
            cov_1 <- if (lavmodel@conditional.x) {
              sampstat[[g]][["res.cov"]]
            } else {
              sampstat[[g]][["cov"]]
            }
            nexo <- if (lavmodel@conditional.x) lavmodel@nexo[g] else 0L
            s_x <- if (lavmodel@conditional.x) {
              sqrt(diag(sampstat[[g]][["cov.x"]]))
            } else {
              NULL
            }
            jac <- lav_residuals_cor_jacobian_cat(
              lavmodel, g, cov_1, "cor.bentler", nexo = nexo, s_x = s_x
            )
            cor_mat[[g]] <- jac
          } else {
            # pure categorical: already in correlation metric, nothing to do
          }
        } else if (lavdata@nlevels > 1L) {
          # multilevel: block-diagonal jacobian over the level-specific blocks
          jac <- lav_residuals_cor_jacobian_ml(object, sampstat, "cor.bentler",
                                               g = g)
          cor_mat[[g]] <- jac
        } else {
          # Ogasawara (2001), eq (13), or
          # Maydeu-Olivares (2017), eq (16)
          cov_1 <- if (lavmodel@conditional.x) {
            sampstat[[g]][["res.cov"]]
          } else {
            sampstat[[g]][["cov"]]
          }
          ss <- 1 / sqrt(diag(cov_1))
          tmp <- lav_mat_vech(tcrossprod(ss))
          g_inv_sqrt <- diag(tmp, nrow = length(tmp))
          if (lavmodel@conditional.x) {
            # moment order [vecr(cbind(int, slopes)), vech(cov)]: intercepts
            # are rescaled by 1/s.y, regression slopes by s.x/s.y
            s_x <- sqrt(diag(sampstat[[g]][["cov.x"]]))
            d_intsl <- lav_residuals_condx_intsl_scale(
              ss, s_x, lavmodel@meanstructure
            )
            gg <- lav_mat_bdiag(
              diag(d_intsl, nrow = length(d_intsl)), g_inv_sqrt
            )
          } else if (lavmodel@meanstructure) {
            gg <- lav_mat_bdiag(
              diag(ss, nrow = length(ss)),
              g_inv_sqrt
            )
          } else {
            gg <- g_inv_sqrt
          }
          cor_mat[[g]] <- gg
        } # continuous
      } else if (type == "cor.bollen") {
        if (lavmodel@categorical) {
          mixed_or_condx <- lavmodel@conditional.x ||
            length(unlist(lavmodel@num.idx)) > 0L
          if (mixed_or_condx) {
            # mixed continuous + ordinal and/or conditional.x: transform to
            # correlation metric using the (residual) covariance matrix
            cov_1 <- if (lavmodel@conditional.x) {
              sampstat[[g]][["res.cov"]]
            } else {
              sampstat[[g]][["cov"]]
            }
            nexo <- if (lavmodel@conditional.x) lavmodel@nexo[g] else 0L
            s_x <- if (lavmodel@conditional.x) {
              sqrt(diag(sampstat[[g]][["cov.x"]]))
            } else {
              NULL
            }
            jac <- lav_residuals_cor_jacobian_cat(
              lavmodel, g, cov_1, "cor.bollen", nexo = nexo, s_x = s_x
            )
            cor_mat[[g]] <- jac
          } else {
            # pure categorical: already in correlation metric, nothing to do
          }
        } else if (lavdata@nlevels > 1L) {
          # multilevel: block-diagonal jacobian over the level-specific blocks
          jac <- lav_residuals_cor_jacobian_ml(object, sampstat, "cor.bollen",
                                               g = g)
          cor_mat[[g]] <- jac
        } else {
          # here we use the Maydeu-Olivares (2017) approach, see eq 17
          cov_1 <- if (lavmodel@conditional.x) {
            sampstat[[g]][["res.cov"]]
          } else {
            sampstat[[g]][["cov"]]
          }
          f1 <- lav_deriv_cov2cor_b(cov_1)
          if (lavmodel@conditional.x) {
            ss <- 1 / sqrt(diag(cov_1))
            s_x <- sqrt(diag(sampstat[[g]][["cov.x"]]))
            d_intsl <- lav_residuals_condx_intsl_scale(
              ss, s_x, lavmodel@meanstructure
            )
            ff <- lav_mat_bdiag(diag(d_intsl, nrow = length(d_intsl)), f1)
          } else if (lavmodel@meanstructure) {
            ss <- 1 / sqrt(diag(cov_1))
            ff <- lav_mat_bdiag(diag(ss, nrow = length(ss)), f1)
          } else {
            ff <- f1
          }
          cor_mat[[g]] <- ff
        } # continuous
      } # cor.bollen

      # apply the cov->cor correction to this group's block
      if (!is.null(cor_mat[[g]])) {
        acov_res[[g]] <- cor_mat[[g]] %*% acov_res[[g]] %*% t(cor_mat[[g]])
      }
    } # z.type = "standardized"
  } # g

  # attach the full stacked ACOV (all groups; correlation-metric corrected
  # like the per-group blocks): used by the combined residual summaries,
  # where the cross-group covariance between the residuals (nonzero under
  # across-group equality constraints) must be retained
  if (z_type == "standardized") {
    if (any(!vapply(cor_mat, is.null, logical(1L)))) {
      cor_all <- lav_mat_bdiag(lapply(
        seq_len(lavdata@ngroups),
        function(g) {
          if (is.null(cor_mat[[g]])) {
            diag(nrow = block_n[g])
          } else {
            cor_mat[[g]]
          }
        }
      ))
      acov_res_all <- cor_all %*% acov_res_all %*% t(cor_all)
    }
    attr(acov_res, "full") <- acov_res_all
  } else if (z_type == "standardized.mplus") {
    # the same (simplified) formula, for all the groups jointly
    delta_all <- do.call(rbind, mm_delta)
    attr(acov_res, "full") <- lav_mat_bdiag(acov_obs) -
      delta_all %*% vcov_1 %*% t(delta_all)
  }

  acov_res
}

# Continuous correlation structure fitted by GLS/WLS/ULS (not the
# Delta-augmented ML route, which uses the full covariance moment space):
# the moment vector of group g is [leading block, variances of the
# non-standardized variables (num.idx), vech(cov, no diagonal)], where the
# leading block holds the means (meanstructure) or vecr(cbind(intercepts,
# slopes)) (conditional.x), possibly preceded by the group weight. Returns,
# per group, the positions of these entries in the full [leading block,
# vech(cov)] layout (and the full length), or NULL when no expansion is
# needed (no correlation structure, Delta-augmented ML, categorical,
# multilevel).
lav_residuals_corstruct_expand <- function(object) {
  lavmodel <- object@Model
  if (!lavmodel@correlation || lavmodel@categorical ||
      object@Data@nlevels > 1L || lav_model_delta_free(lavmodel)) {
    return(NULL)
  }
  ngroups <- object@Data@ngroups
  out <- vector("list", length = ngroups)
  for (g in seq_len(ngroups)) {
    if (lavmodel@conditional.x) {
      nvar <- length(object@pta$vnames$ov.nox[[g]])
      ncol_b <- lavmodel@nexo[g] + as.integer(lavmodel@meanstructure)
      n_lead <- nvar * ncol_b
    } else {
      nvar <- object@pta$nvar[[g]]
      n_lead <- if (lavmodel@meanstructure) nvar else 0L
    }
    if (lavmodel@group.w.free) {
      n_lead <- n_lead + 1L
    }
    num_idx <- lavmodel@num.idx[[g]]
    diagh <- lav_mat_diagh_idx(nvar)
    offdiag <- setdiff(seq_len(nvar * (nvar + 1L) / 2L), diagh)
    idx <- c(seq_len(n_lead), n_lead + diagh[num_idx], n_lead + offdiag)
    out[[g]] <- list(idx = idx, full_n = n_lead + nvar * (nvar + 1L) / 2L)
  }
  out
}

# expand a per-group list of reduced-layout objects to the full layout
# (see lav_residuals_corstruct_expand): what = "cov" for (symmetric)
# matrices over the moments (zero rows and columns are inserted), "rows"
# for matrices with one row per moment (e.g., Delta). Objects that already
# have the full size are left alone.
lav_residuals_corstruct_apply <- function(x, expand, what = "cov") {
  for (g in seq_along(x)) {
    if (is.null(x[[g]]) || is.null(expand[[g]])) next
    idx <- expand[[g]]$idx
    full_n <- expand[[g]]$full_n
    if (nrow(x[[g]]) != length(idx)) next # already full (or unexpected)
    if (what == "cov") {
      full <- matrix(0, full_n, full_n)
      full[idx, idx] <- x[[g]]
    } else {
      full <- matrix(0, full_n, ncol(x[[g]]))
      full[idx, ] <- x[[g]]
    }
    x[[g]] <- full
  }
  x
}

# index map of the (categorical) h1 sample-statistics vector, in the order
# produced by lav_samp_wls_obs():
#   [ th-block (thresholds + continuous means/intercepts, by variable),
#     regression slopes (vec, only if conditional.x = TRUE; nvar * nexo),
#     continuous variances (num.idx),
#     covariances (vech, no diagonal) ]
#
# Returns, as positions into that vector: $th (thresholds), $mean (continuous
# means/intercepts), $slopes (regression slopes), $var (continuous variances),
# $cov (off-diagonal (co)variances), plus $num_idx (continuous variable
# indices), $nvar and $nexo. For conditional.x = FALSE, $slopes is empty and
# nexo = 0.
lav_residuals_cat_idx <- function(lavmodel, g = 1L, nvar = NULL, nexo = 0L) {
  th_idx <- lavmodel@th.idx[[g]]
  nth_block <- length(th_idx)
  num_idx <- lavmodel@num.idx[[g]]
  n_num <- length(num_idx)
  if (is.null(nvar)) {
    nvar <- length(unique(th_idx[th_idx != 0])) + n_num
  }
  n_slopes <- nvar * nexo
  n_offdiag <- nvar * (nvar - 1) / 2

  list(
    th = which(th_idx != 0L), # threshold positions in the th-block
    mean = which(th_idx == 0L), # continuous mean/intercept positions
    slopes = if (n_slopes > 0L) nth_block + seq_len(n_slopes) else integer(0),
    var = nth_block + n_slopes + seq_len(n_num), # continuous variances
    cov = nth_block + n_slopes + n_num + seq_len(n_offdiag), # off-diag covs
    num_idx = num_idx,
    nvar = nvar,
    nexo = nexo
  )
}

# Build the cov->cor standardization jacobian for the *categorical* moment
# vector ordering [th-block, (slopes), continuous variances, vech(cov, no
# diagonal)], used to transform the raw-residual ACOV into the correlation
# metric for mixed (continuous + ordinal) models. 'cov_1' is the observed (h1)
# (residual) covariance matrix (ordinal variables have a unit diagonal, so
# 1/sqrt(diag) is 1 for them and 1/SD for the continuous ones). 'type' is
# either "cor.bentler" (observed SDs treated as fixed -> diagonal scaling) or
# "cor.bollen" (full cov2cor jacobian). 'nexo' > 0 for conditional.x (a slopes
# block is present). Returns J such that ACOV.cor = J %*% ACOV.raw %*% t(J).
#
# Thresholds are left unchanged. The regression slopes are standardized as
# b -> b * s.x / s.y (matching the point estimate, cf. the prescaling loop in
# lav_residuals_acov()); for ordinal endogenous variables s.y = 1, so the
# factor reduces to s.x. 's_x' holds the SDs of the exogenous covariates (only
# needed when a slopes block is present). For a pure-categorical model (no
# continuous variables and no slopes) this reduces to the identity; we
# therefore only use it in the mixed / conditional.x case.
lav_residuals_cor_jacobian_cat <- function(lavmodel, g, cov_1, type,
                                           nexo = 0L, s_x = NULL) {
  idx <- lav_residuals_cat_idx(lavmodel, g, nvar = nrow(cov_1), nexo = nexo)
  nvar <- idx$nvar
  num_idx <- idx$num_idx
  p <- length(idx$th) + length(idx$mean) + length(idx$slopes) +
    length(idx$var) + length(idx$cov)

  ss <- 1 / sqrt(diag(cov_1)) # 1 for ordinal (unit diagonal), 1/SD otherwise

  jac <- matrix(0, nrow = p, ncol = p)
  # thresholds: unchanged
  if (length(idx$th) > 0L) {
    jac[cbind(idx$th, idx$th)] <- 1
  }
  # regression slopes: scaled by s.x / s.y (vec / column-major order, matching
  # idx$slopes); leaving residual and SE scaled by the same factor keeps the
  # per-element z-statistic invariant
  if (length(idx$slopes) > 0L) {
    slope_scale <- if (!is.null(s_x)) as.vector(outer(ss, s_x)) else 1
    jac[cbind(idx$slopes, idx$slopes)] <- slope_scale
  }
  # continuous means/intercepts: scaled by 1/SD (observed SD treated as fixed)
  if (length(idx$mean) > 0L) {
    jac[cbind(idx$mean, idx$mean)] <- ss[num_idx]
  }

  if (type == "cor.bentler") {
    # diagonal scaling; observed SDs treated as fixed constants
    if (length(idx$var) > 0L) {
      jac[cbind(idx$var, idx$var)] <- ss[num_idx]^2
    }
    if (length(idx$cov) > 0L) {
      jac[cbind(idx$cov, idx$cov)] <-
        lav_mat_vech(tcrossprod(ss), diagonal = FALSE)
    }
  } else {
    # cor.bollen: full cov2cor jacobian, restricted to the moments that are
    # actually free (continuous variances + off-diagonal covariances); the
    # ordinal variances are fixed at 1 and are dropped
    f1 <- lav_deriv_cov2cor_b(cov_1)
    diagh <- lav_mat_diagh_idx(nvar)
    offdiag <- setdiff(seq_len(nvar * (nvar + 1) / 2), diagh)
    full_idx <- c(diagh[num_idx], offdiag)
    catcov <- c(idx$var, idx$cov) # variances first, then off-diagonals
    jac[catcov, catcov] <- f1[full_idx, full_idx]
  }

  jac
}

# scaling factors for the [vecr(cbind(intercepts, slopes))] block of the
# *continuous* conditional.x moment vector: intercepts are rescaled by 1/SD
# (ss = 1/s.y), regression slopes by s.x/s.y (b -> b * s.x / s.y). 'ss' is
# 1/s.y per endogenous variable; 's_x' is the SD of each exogenous covariate.
# Returns the diagonal in vecr (row-major) order. If meanstructure = FALSE the
# block contains only the slopes.
lav_residuals_condx_intsl_scale <- function(ss, s_x, meanstructure) {
  b <- if (meanstructure) {
    # row j: [ss_j (intercept), ss_j * s.x_1, ...] = ss_j * c(1, s_x)
    outer(ss, c(1, s_x))
  } else {
    outer(ss, s_x)
  }
  as.vector(t(b))
}

# block-diagonal cov->cor standardization jacobian for a multilevel model.
# The moment vector stacks the level-specific blocks, each ordered
# [mean, vech(cov)] and independent of the others, so the jacobian is the
# direct sum of the per-block continuous jacobians (means rescaled by 1/SD;
# covariances by diagonal scaling for cor.bentler, by lav_deriv_cov2cor_b for
# cor.bollen). 'sampstat' is the per-block lavTech(object, "sampstat");
# only the blocks (levels) of group 'g' enter.
lav_residuals_cor_jacobian_ml <- function(object, sampstat, type, g = 1L) {
  nlevels <- object@Data@nlevels
  blocks <- (g - 1L) * nlevels + seq_len(nlevels)
  block_jac <- vector("list", nlevels)
  for (l in seq_len(nlevels)) {
    b <- blocks[l]
    cov_b <- sampstat[[b]][["cov"]]
    ss <- 1 / sqrt(diag(cov_b))
    cov_jac <- if (type == "cor.bentler") {
      diag(lav_mat_vech(tcrossprod(ss)), nrow = length(ss) * (length(ss) + 1) / 2)
    } else {
      lav_deriv_cov2cor_b(cov_b)
    }
    # block order: [mean, vech(cov)]
    block_jac[[l]] <- lav_mat_bdiag(diag(ss, nrow = length(ss)), cov_jac)
  }
  do.call(lav_mat_bdiag, block_jac)
}

# return resList with 'se' values for each residual
lav_residuals_se <- function(object, type = "raw", z_type = "standardized",
                             h1_acov = "unstructured",
                             add_class = FALSE, add_labels = FALSE,
                             acov_obs = NULL, acov_res = NULL) {
  # slots
  lavdata <- object@Data
  lavmodel <- object@Model
  lavpta <- object@pta

  # return list per block (= per group for single-level data; for multilevel
  # data there is one block per level within each group)
  se_list <- vector("list", length = lavmodel@nblocks)

  # get ACOV per group (reuse acov_obs if provided), unless it is provided
  if (is.null(acov_res)) {
    acov_res <- lav_residuals_acov(
      object = object, type = type,
      z_type = z_type, h1_acov = h1_acov, acov_obs = acov_obs
    )
  }

  # labels
  if (add_labels) {
    ov_names <- lav_object_ov_names_layout(object)
    # ov_names_res <- object@pta$vnames$ov.nox
    # ov_names_x <- object@pta$vnames$ov.x
  }

  # for each group, compute 'se' values, and fill list
  for (g in seq_len(lavdata@ngroups)) {
    nvar <- object@pta$nvar[[g]] # block or group-based?
    diag_acov <- diag(acov_res[[g]])

    # take care of negative, or non-finite diag.ACOV elements
    diag_acov[!is.finite(diag_acov)] <- NA
    diag_acov[diag_acov < 0] <- NA

    # categorical
    if (lavmodel@categorical) {
      conditional_x <- lavmodel@conditional.x
      nexo <- if (conditional_x) lavmodel@nexo[g] else 0L
      # endogenous variables only (res.cov is over the endogenous ov);
      # for conditional.x the exogenous covariates are NOT in the moment vector
      nvar_endo <- if (conditional_x) {
        length(lavpta$vnames$ov.nox[[g]])
      } else {
        nvar
      }

      # index map of the categorical moment vector (handles the mixed
      # continuous + ordinal case, and the conditional.x slopes block)
      idx <- lav_residuals_cat_idx(lavmodel, g, nvar = nvar_endo, nexo = nexo)
      num_idx <- idx$num_idx

      # COV (off-diagonal); continuous variances go on the diagonal, the
      # ordinal-variable diagonal stays zero (variance is fixed at 1)
      cov_se <- lav_mat_vech_rev(sqrt(diag_acov[idx$cov]), diagonal = FALSE)
      if (length(num_idx) > 0L) {
        diag(cov_se)[num_idx] <- sqrt(diag_acov[idx$var])
      }

      # MEAN/INTERCEPT (continuous variables only; ordinal entries are NA)
      mean_se <- rep(as.numeric(NA), nvar_endo)
      if (length(idx$mean) > 0L) {
        mean_se[num_idx] <- sqrt(diag_acov[idx$mean])
      }

      # TH (thresholds only)
      th_se <- sqrt(diag_acov[idx$th])

      if (conditional_x) {
        # SLOPES (nvar_endo x nexo, vec ordering)
        slopes_se <- matrix(sqrt(diag_acov[idx$slopes]),
          nrow = nvar_endo, ncol = nexo
        )
        # exogenous moments are conditioned on (not in the vector): no SE
        covx_se <- matrix(as.numeric(NA), nexo, nexo)
        meanx_se <- rep(as.numeric(NA), nexo)
        if (add_class) {
          class(cov_se) <- c("lavaan.matrix.symmetric", "matrix")
          class(covx_se) <- c("lavaan.matrix.symmetric", "matrix")
          class(slopes_se) <- c("lavaan.matrix", "matrix")
          class(mean_se) <- class(meanx_se) <- class(th_se) <-
            c("lavaan.vector", "numeric")
        }
        if (add_labels) {
          rownames(cov_se) <- colnames(cov_se) <- lavpta$vnames$ov.nox[[g]]
          names(mean_se) <- lavpta$vnames$ov.nox[[g]]
          names(th_se) <- lavpta$vnames$th[[g]]
          rownames(slopes_se) <- lavpta$vnames$ov.nox[[g]]
          colnames(slopes_se) <- lavpta$vnames$ov.x[[g]]
          rownames(covx_se) <- colnames(covx_se) <- lavpta$vnames$ov.x[[g]]
          names(meanx_se) <- lavpta$vnames$ov.x[[g]]
        }
        # order must match lav_inspect_sampstat(): res.cov, res.int, res.th,
        # res.slopes, cov.x, mean.x
        se_list[[g]] <- list(
          res.cov.se = cov_se, res.int.se = mean_se, res.th.se = th_se,
          res.slopes.se = slopes_se, cov.x.se = covx_se, mean.x.se = meanx_se
        )
      } else {
        if (add_class) {
          class(cov_se) <- c("lavaan.matrix.symmetric", "matrix")
          class(mean_se) <- c("lavaan.vector", "numeric")
          class(th_se) <- c("lavaan.vector", "numeric")
        }
        if (add_labels) {
          rownames(cov_se) <- colnames(cov_se) <- ov_names[[g]]
          names(mean_se) <- ov_names[[g]]
          # thresholds only (no continuous means); equals th.mean for pure
          # categorical models, excludes continuous means in mixed ones
          names(th_se) <- lavpta$vnames$th[[g]]
        }
        se_list[[g]] <- list(
          cov.se = cov_se, mean.se = mean_se,
          th.se = th_se
        )
      }

      # continuous -- single level
    } else if (lavdata@nlevels == 1L) {
      if (lavmodel@conditional.x) {
        # moment order: [vecr(cbind(res.int, res.slopes)), vech(res.cov)]
        # (intercepts only if meanstructure); res.slopes is nvar.endo x nexo
        nexo <- lavmodel@nexo[g]
        nvar_endo <- length(lavpta$vnames$ov.nox[[g]])
        ncol_b <- if (lavmodel@meanstructure) 1L + nexo else nexo
        n_intsl <- nvar_endo * ncol_b
        # row-major (vecr) reshape of the intercept/slopes block
        b_se <- matrix(sqrt(diag_acov[seq_len(n_intsl)]),
          nrow = nvar_endo, ncol = ncol_b, byrow = TRUE
        )
        cov_se <- lav_mat_vech_rev(sqrt(diag_acov[-seq_len(n_intsl)]),
          diagonal = TRUE
        )
        covx_se <- matrix(as.numeric(NA), nexo, nexo)
        meanx_se <- rep(as.numeric(NA), nexo)
        if (lavmodel@meanstructure) {
          int_se <- b_se[, 1]
          slopes_se <- b_se[, -1, drop = FALSE]
        } else {
          int_se <- NULL
          slopes_se <- b_se
        }
        if (add_class) {
          class(cov_se) <- c("lavaan.matrix.symmetric", "matrix")
          class(covx_se) <- c("lavaan.matrix.symmetric", "matrix")
          class(slopes_se) <- c("lavaan.matrix", "matrix")
          class(meanx_se) <- c("lavaan.vector", "numeric")
          if (!is.null(int_se)) class(int_se) <- c("lavaan.vector", "numeric")
        }
        if (add_labels) {
          rownames(cov_se) <- colnames(cov_se) <- lavpta$vnames$ov.nox[[g]]
          rownames(slopes_se) <- lavpta$vnames$ov.nox[[g]]
          colnames(slopes_se) <- lavpta$vnames$ov.x[[g]]
          rownames(covx_se) <- colnames(covx_se) <- lavpta$vnames$ov.x[[g]]
          names(meanx_se) <- lavpta$vnames$ov.x[[g]]
          if (!is.null(int_se)) names(int_se) <- lavpta$vnames$ov.nox[[g]]
        }
        # order must match lav_inspect_sampstat(): res.cov, res.int (if
        # meanstructure), res.slopes, cov.x, mean.x
        if (lavmodel@meanstructure) {
          se_list[[g]] <- list(
            res.cov.se = cov_se, res.int.se = int_se,
            res.slopes.se = slopes_se, cov.x.se = covx_se, mean.x.se = meanx_se
          )
        } else {
          se_list[[g]] <- list(
            res.cov.se = cov_se, res.slopes.se = slopes_se,
            cov.x.se = covx_se, mean.x.se = meanx_se
          )
        }
      } else {
        if (lavmodel@meanstructure) {
          tmp <- sqrt(diag_acov[-(1:nvar)])
          cov_se <- lav_mat_vech_rev(tmp)
          mean_se <- sqrt(diag_acov[1:nvar])
          if (add_class) {
            class(cov_se) <- c("lavaan.matrix.symmetric", "matrix")
            class(mean_se) <- c("lavaan.vector", "numeric")
          }
          if (add_labels) {
            rownames(cov_se) <- colnames(cov_se) <- ov_names[[g]]
            names(mean_se) <- ov_names[[g]]
          }
          se_list[[g]] <- list(cov.se = cov_se, mean.se = mean_se)
        } else {
          cov_se <- lav_mat_vech_rev(sqrt(diag_acov))
          if (add_class) {
            class(cov_se) <- c("lavaan.matrix.symmetric", "matrix")
          }
          if (add_labels) {
            rownames(cov_se) <- colnames(cov_se) <- ov_names[[g]]
          }
          se_list[[g]] <- list(cov.se = cov_se)
        }
      }

      # continuous -- multilevel
    } else if (lavdata@nlevels > 1L) {
      # the moment vector of this group stacks its level-specific blocks,
      # each ordered [mean, vech(cov)]; the within-level means are fixed at
      # zero and thus have a zero standard error
      offset <- 0L
      for (l in seq_len(lavdata@nlevels)) {
        b <- (g - 1L) * lavdata@nlevels + l
        nvb <- object@pta$nvar[[b]]
        pstar_b <- nvb * (nvb + 1) / 2
        mean_se <- sqrt(diag_acov[offset + seq_len(nvb)])
        cov_se <- lav_mat_vech_rev(
          sqrt(diag_acov[offset + nvb + seq_len(pstar_b)])
        )
        offset <- offset + nvb + pstar_b
        if (add_class) {
          class(cov_se) <- c("lavaan.matrix.symmetric", "matrix")
          class(mean_se) <- c("lavaan.vector", "numeric")
        }
        if (add_labels) {
          rownames(cov_se) <- colnames(cov_se) <- ov_names[[b]]
          names(mean_se) <- ov_names[[b]]
        }
        se_list[[b]] <- list(cov.se = cov_se, mean.se = mean_se)
      }
    }
  } # g

  se_list
}

# return summary statistics (rmr/srmr/crmr) as a list per group
#
# For each requested 'type' and each group, we summarize the residuals into
# one or more RMS columns (e.g. cov/mean/total or cor/thresholds/total). The
# heavy lifting (point estimate, SE, z-statistic, unbiased version, CI, close-
# fit test) is done by lav_residuals_summary_rms(); this function only decides
# *which* residuals enter *which* column, and slices the corresponding ACOV.
lav_residuals_summary <- function(object, type = c("rmr", "srmr", "crmr"),
                                  h1_acov = "unstructured",
                                  se = FALSE, zstat = FALSE, pvalue = FALSE,
                                  unbiased = FALSE, unbiased_se = FALSE,
                                  unbiased_ci = FALSE, unbiased_ci_level = 0.90,
                                  unbiased_zstat = FALSE,
                                  unbiased_test_val = 0.05,
                                  unbiased_pvalue = FALSE,
                                  summary_blocks_combined = FALSE,
                                  add_class = FALSE, acov_obs = NULL,
                                  acov_res = NULL) {
  # imply flags
  if (pvalue) {
    zstat <- TRUE
  }
  if (zstat) {
    se <- TRUE
  }
  if (unbiased_pvalue) {
    unbiased_zstat <- TRUE
  }
  if (unbiased_zstat) {
    unbiased_se <- TRUE
  }

  if (!all(type %in% c(
    "rmr", "srmr", "crmr",
    "raw", "cor.bentler", "cor.bollen"
  ))) {
    lav_msg_stop(gettext("unknown type:"), dQuote(type))
  }

  # change type name to the canonical rmr/srmr/crmr
  type[type == "raw"] <- "rmr"
  type[type == "cor.bentler"] <- "srmr"
  type[type == "cor.bollen"] <- "crmr"

  # slots
  lavdata <- object@Data
  lavmodel <- object@Model
  conditional_x <- lavmodel@conditional.x

  # residual point estimates (and, if needed, their ACOV) per requested type;
  # acov_obs is reused across types to avoid recomputing it (issue #291)
  # acov_res (optional): the ACOV of the residuals as computed by the caller
  # (z_type = "standardized", h1_acov = "unstructured"), for the type of
  # residuals in its attribute "type"; reused for that type (issue #672)
  get_acov <- function(acov_type) {
    if (!is.null(acov_res) && identical(attr(acov_res, "type"), acov_type)) {
      return(acov_res)
    }
    lav_residuals_acov(
      object = object, type = acov_type, z_type = "standardized",
      h1_acov = "unstructured", acov_obs = acov_obs
    )
  }
  if ("rmr" %in% type) {
    rmr_list <- lav_residuals(object = object, type = "raw")
    if (se || unbiased) {
      rmr_list_se <- get_acov("raw")
    }
  }
  if ("srmr" %in% type) {
    srmr_list <- lav_residuals(object = object, type = "cor.bentler")
    if (se || unbiased) {
      srmr_list_se <- get_acov("cor.bentler")
    }
  }
  if ("crmr" %in% type) {
    crmr_list <- lav_residuals(object = object, type = "cor.bollen")
    if (se || unbiased) {
      crmr_list_se <- get_acov("cor.bollen")
    }
  }

  # select the residual (and ACOV) lists for a given type + group
  get_rms_lists <- function(type_name, g) {
    est <- switch(type_name,
      rmr = rmr_list[[g]], srmr = srmr_list[[g]], crmr = crmr_list[[g]]
    )
    se_g <- NULL
    if (se || unbiased) {
      se_g <- switch(type_name,
        rmr = rmr_list_se[[g]], srmr = srmr_list_se[[g]],
        crmr = crmr_list_se[[g]]
      )
    }
    list(est = est, se = se_g)
  }

  # compute one RMS summary column (captures the various reporting flags)
  do_rms <- function(stats, acov, pstar, type_name) {
    lav_residuals_summary_rms(
      stats = stats, acov = acov, se = se, zstat = zstat, pvalue = pvalue,
      unbiased = unbiased, unbiased_se = unbiased_se,
      unbiased_ci = unbiased_ci, unbiased_ci_level = unbiased_ci_level,
      unbiased_zstat = unbiased_zstat, unbiased_test_val = unbiased_test_val,
      unbiased_pvalue = unbiased_pvalue, pstar = pstar, type = type_name
    )
  }

  # The per-block summary is built from a list of "column specs". A column spec
  # is list(stats = , lidx = , pstar = , offset = ): 'stats' are the residual
  # elements entering that column, 'lidx' their (local) positions in the block's
  # ACOV, 'pstar' the divisor of the RMS, and 'offset' the block's start row in
  # the per-type global ACOV (only used for combining multilevel blocks, where
  # the ACOV is one joint matrix). The same specs feed both the per-block tables
  # (finalize_block_table) and the single combined table (combine_specs_table),
  # so there is exactly one place that decides which residuals enter which
  # column.

  # continuous cov/mean/total column specs for one type
  continuous_specs <- function(rms_list_g, nvar_b, mean_idx, cov_idx,
                               cov_nm, mean_nm, ty, has_mean, offset = 0L) {
    specs <- list()
    # COV
    stats <- lav_mat_vech(rms_list_g[[cov_nm]])
    pstar <- length(stats)
    if (ty == "crmr") {
      pstar <- pstar - nvar_b # CRMR excludes the (co)variance diagonal
    }
    specs[["cov"]] <- list(
      stats = stats, lidx = cov_idx, pstar = pstar, offset = offset
    )
    if (has_mean) {
      # MEAN / INTERCEPT
      stats <- rms_list_g[[mean_nm]]
      specs[["mean"]] <- list(
        stats = stats, lidx = mean_idx, pstar = length(stats), offset = offset
      )
      # TOTAL (means/intercepts + covariances)
      stats <- c(rms_list_g[[mean_nm]], lav_mat_vech(rms_list_g[[cov_nm]]))
      pstar <- length(stats)
      if (ty == "crmr") {
        pstar <- pstar - nvar_b
      }
      specs[["total"]] <- list(
        stats = stats, lidx = c(mean_idx, cov_idx), pstar = pstar,
        offset = offset
      )
    }
    specs
  }

  # continuous conditional.x column specs: res.cov / res.int / res.slopes /
  # total. The moment vector is [vecr(cbind(res.int, res.slopes)), vech(res.cov)]
  condx_specs <- function(rms_list_g, nvar_b, nexo, has_mean, ty, offset = 0L) {
    ncol_b <- if (has_mean) 1L + nexo else nexo
    n_intsl <- nvar_b * ncol_b
    pstar_cov <- nvar_b * (nvar_b + 1) / 2
    int_idx <- if (has_mean) {
      seq.int(1L, by = ncol_b, length.out = nvar_b)
    } else {
      integer(0)
    }
    slope_idx <- setdiff(seq_len(n_intsl), int_idx) # vecr (row-major) order
    cov_idx <- n_intsl + seq_len(pstar_cov)

    specs <- list()
    # res.cov
    stats <- lav_mat_vech(rms_list_g[["res.cov"]])
    pstar <- length(stats)
    if (ty == "crmr") pstar <- pstar - nvar_b
    specs[["res.cov"]] <- list(
      stats = stats, lidx = cov_idx, pstar = pstar, offset = offset
    )
    # res.int (kept before res.slopes to match the column order)
    if (has_mean) {
      stats <- rms_list_g[["res.int"]]
      specs[["res.int"]] <- list(
        stats = stats, lidx = int_idx, pstar = length(stats), offset = offset
      )
    }
    # res.slopes
    stats <- lav_mat_vecr(rms_list_g[["res.slopes"]])
    specs[["res.slopes"]] <- list(
      stats = stats, lidx = slope_idx, pstar = length(stats), offset = offset
    )
    # total (all moments, in moment-vector order)
    int_sl <- if (has_mean) {
      lav_mat_vecr(cbind(rms_list_g[["res.int"]], rms_list_g[["res.slopes"]]))
    } else {
      lav_mat_vecr(rms_list_g[["res.slopes"]])
    }
    stats <- c(int_sl, lav_mat_vech(rms_list_g[["res.cov"]]))
    pstar <- length(stats)
    if (ty == "crmr") pstar <- pstar - nvar_b
    specs[["total"]] <- list(
      stats = stats, lidx = seq_len(n_intsl + pstar_cov), pstar = pstar,
      offset = offset
    )
    specs
  }

  # categorical column specs: cor / thresholds / total (unconditional) or
  # res.cov / res.th / res.slopes / total (conditional.x). 'idx' is the
  # moment-vector index map (lav_residuals_cat_idx); it is NULL when no ACOV is
  # needed. The canonical lavaan WLS ordering for the total is [thresholds,
  # (slopes), covariances].
  categorical_specs <- function(rms_list_g, idx, nvar_endo, conditional_x,
                                cov_nm, th_nm, ty, offset = 0L) {
    specs <- list()
    # COR (off-diagonal (co)variances); pstar = p*(p+1)/2 for SRMR, p*(p-1)/2
    # for CRMR
    stats <- lav_mat_vech(rms_list_g[[cov_nm]], diagonal = FALSE)
    pstar <- if (ty == "crmr") length(stats) else length(stats) + nvar_endo
    specs[[if (conditional_x) "res.cov" else "cor"]] <- list(
      stats = stats, lidx = idx$cov, pstar = pstar, offset = offset
    )
    # THRESHOLDS
    stats <- rms_list_g[[th_nm]]
    specs[[if (conditional_x) "res.th" else "thresholds"]] <- list(
      stats = stats, lidx = idx$th, pstar = length(stats), offset = offset
    )
    # SLOPES (conditional.x only); vec / column-major order, matching idx$slopes
    if (conditional_x) {
      stats <- as.vector(rms_list_g[["res.slopes"]])
      specs[["res.slopes"]] <- list(
        stats = stats, lidx = idx$slopes, pstar = length(stats), offset = offset
      )
    }
    # TOTAL: [thresholds, (slopes), covariances]
    stats <- c(
      rms_list_g[[th_nm]],
      if (conditional_x) as.vector(rms_list_g[["res.slopes"]]),
      lav_mat_vech(rms_list_g[[cov_nm]], diagonal = FALSE)
    )
    pstar <- if (ty == "crmr") length(stats) else length(stats) + nvar_endo
    specs[["total"]] <- list(
      stats = stats, lidx = c(idx$th, idx$slopes, idx$cov), pstar = pstar,
      offset = offset
    )
    specs
  }

  # build one summary table from a list of column specs, slicing the block's
  # ACOV (block_acov) with the (local) indices stored in each spec
  finalize_block_table <- function(specs, block_acov, ty) {
    cols <- lapply(specs, function(sp) {
      acov <- if (!is.null(block_acov)) {
        block_acov[sp$lidx, sp$lidx, drop = FALSE]
      } else {
        NULL
      }
      do_rms(sp$stats, acov, sp$pstar, ty)
    })
    table_1 <- as.data.frame(do.call(cbind, cols))
    colnames(table_1) <- names(specs)
    if (add_class) {
      class(table_1) <- c("lavaan.data.frame", "data.frame")
    }
    table_1
  }

  # build the single combined table by pooling, per column, the residual
  # elements across all blocks. The combined ACOV is sliced from the one
  # joint ACOV: across levels the blocks are correlated by construction,
  # and across (independent) groups the residuals are still correlated
  # whenever across-group equality constraints couple theta-hat (before
  # 0.7-1, the group blocks were assumed independent and bdiag'ed, dropping
  # that cross-group covariance). The bdiag path remains as a fallback only.
  combine_specs_table <- function(block_specs_ty, block_acov_ty, full_acov,
                                  ty) {
    col_names <- names(block_specs_ty[[1]])
    cols <- lapply(col_names, function(cn) {
      stats <- unlist(lapply(block_specs_ty, function(bs) bs[[cn]]$stats))
      pstar <- sum(vapply(
        block_specs_ty, function(bs) bs[[cn]]$pstar, numeric(1)
      ))
      acov <- NULL
      if (se || unbiased) {
        if (!is.null(full_acov)) {
          # one joint ACOV: gather the (global) indices across the blocks
          gidx <- unlist(lapply(
            block_specs_ty, function(bs) bs[[cn]]$offset + bs[[cn]]$lidx
          ))
          acov <- full_acov[gidx, gidx, drop = FALSE]
        } else {
          # fallback: block-diagonal of the per-block column slices
          blocks <- lapply(seq_along(block_specs_ty), function(b) {
            li <- block_specs_ty[[b]][[cn]]$lidx
            block_acov_ty[[b]][li, li, drop = FALSE]
          })
          acov <- if (length(blocks) == 1L) {
            blocks[[1]]
          } else {
            do.call(lav_mat_bdiag, blocks)
          }
        }
      }
      do_rms(stats, acov, pstar, ty)
    })
    table_1 <- as.data.frame(do.call(cbind, cols))
    colnames(table_1) <- col_names
    if (add_class) {
      class(table_1) <- c("lavaan.data.frame", "data.frame")
    }
    table_1
  }

  # ACOV list for a given type (one element per group for single-level data;
  # for multilevel data a single joint ACOV across the levels)
  get_se_list <- function(ty) {
    if (!(se || unbiased)) {
      return(NULL)
    }
    switch(ty,
      rmr = rmr_list_se, srmr = srmr_list_se, crmr = crmr_list_se
    )
  }

  multilevel <- (lavdata@nlevels > 1L)

  # Gather, per type and per block, the column specs and the block's ACOV.
  # block_specs[[ty]][[b]] is a named list of column specs; block_acov[[ty]][[b]]
  # is the block's ACOV (or NULL). For multilevel data, the levels of a group
  # share one joint ACOV; each block's ACOV is the corresponding diagonal
  # sub-block, and the spec 'offset' records where the block starts in the
  # stacked (all groups) matrix.
  block_specs <- vector("list", length(type))
  block_acov <- vector("list", length(type))
  names(block_specs) <- names(block_acov) <- type

  if (multilevel) {
    # multilevel: one block per group x level (group-major); the moment
    # vector of each block is ordered [mean, vech(cov)]. 'offset_g' is the
    # start of the block in the joint ACOV of its group, 'offset' its start
    # in the stacked (all groups) matrix
    for (ty in type) {
      block_specs[[ty]] <- vector("list", lavmodel@nblocks)
      block_acov[[ty]] <- vector("list", lavmodel@nblocks)
    }
    offset <- 0L
    for (b in seq_len(lavmodel@nblocks)) {
      g <- (b - 1L) %/% lavdata@nlevels + 1L
      l <- (b - 1L) %% lavdata@nlevels + 1L
      if (l == 1L) {
        offset_g <- 0L
      }
      nvb <- object@pta$nvar[[b]]
      pstar_b <- nvb * (nvb + 1) / 2
      blk_size <- nvb + pstar_b
      blk <- offset_g + seq_len(blk_size) # [mean, cov] block range
      for (ty in type) {
        est_b <- switch(ty,
          rmr = rmr_list[[b]], srmr = srmr_list[[b]], crmr = crmr_list[[b]]
        )
        block_specs[[ty]][[b]] <- continuous_specs(
          est_b, nvb,
          mean_idx = seq_len(nvb), cov_idx = nvb + seq_len(pstar_b),
          cov_nm = "cov", mean_nm = "mean", ty = ty,
          has_mean = lavmodel@meanstructure, offset = offset
        )
        se_list <- get_se_list(ty)
        if (!is.null(se_list)) {
          block_acov[[ty]][[b]] <- se_list[[g]][blk, blk, drop = FALSE]
        }
      }
      offset_g <- offset_g + blk_size
      offset <- offset + blk_size
    }
  } else {
    for (ty in type) {
      block_specs[[ty]] <- vector("list", lavdata@ngroups)
      block_acov[[ty]] <- vector("list", lavdata@ngroups)
    }
    offset_g <- 0L # start row of this group's block in the joint ACOV
    for (g in seq_len(lavdata@ngroups)) {
      nvar <- object@pta$nvar[[g]]
      if (lavmodel@categorical) {
        # categorical (incl. mixed continuous + ordinal and conditional.x);
        # endogenous variables only
        nexo <- if (conditional_x) lavmodel@nexo[g] else 0L
        nvar_endo <- if (conditional_x) {
          length(object@pta$vnames$ov.nox[[g]])
        } else {
          nvar
        }
        cov_nm <- if (conditional_x) "res.cov" else "cov"
        th_nm <- if (conditional_x) "res.th" else "th"
        idx <- if (se || unbiased) {
          lav_residuals_cat_idx(lavmodel, g, nvar = nvar_endo, nexo = nexo)
        } else {
          NULL
        }
        for (ty in type) {
          sel <- get_rms_lists(ty, g)
          block_specs[[ty]][[g]] <- categorical_specs(
            sel$est, idx, nvar_endo, conditional_x, cov_nm, th_nm, ty,
            offset = offset_g
          )
          block_acov[[ty]][g] <- list(sel$se) # single [ keeps NULL slots
        }
      } else if (conditional_x) {
        # continuous conditional.x: res.cov / res.int / res.slopes / total
        nvar_endo <- length(object@pta$vnames$ov.nox[[g]])
        nexo <- lavmodel@nexo[g]
        for (ty in type) {
          sel <- get_rms_lists(ty, g)
          block_specs[[ty]][[g]] <- condx_specs(
            sel$est, nvar_endo, nexo,
            has_mean = lavmodel@meanstructure, ty = ty, offset = offset_g
          )
          block_acov[[ty]][g] <- list(sel$se) # single [ keeps NULL slots
        }
      } else {
        # continuous unconditional: cov / mean / total, order [mean, vech(cov)]
        nvar_endo <- nvar
        mean_acov_idx <- if (lavmodel@meanstructure) {
          seq_len(nvar_endo)
        } else {
          integer(0)
        }
        cov_acov_idx <- length(mean_acov_idx) +
          seq_len(nvar_endo * (nvar_endo + 1) / 2)
        for (ty in type) {
          sel <- get_rms_lists(ty, g)
          block_specs[[ty]][[g]] <- continuous_specs(
            sel$est, nvar_endo,
            mean_idx = mean_acov_idx, cov_idx = cov_acov_idx,
            cov_nm = "cov", mean_nm = "mean", ty = ty,
            has_mean = lavmodel@meanstructure, offset = offset_g
          )
          block_acov[[ty]][g] <- list(sel$se) # single [ keeps NULL slots
        }
      }
      # advance to the next group's block in the joint ACOV
      if (se || unbiased) {
        offset_g <- offset_g + nrow(get_se_list(type[1])[[g]])
      }
    } # g
  }

  # combine the block-specific summaries into a single overall table?
  if (summary_blocks_combined && lavmodel@nblocks > 1L) {
    out <- vector("list", length(type))
    names(out) <- type
    for (ty in type) {
      full_acov <- NULL
      if (se || unbiased) {
        # the joint (stacked) ACOV attached by lav_residuals_acov(): for
        # multilevel data one joint matrix across the levels (and groups);
        # for single-level multigroup data it retains the cross-group
        # covariance of the residuals under across-group equality
        # constraints
        full_acov <- attr(get_se_list(ty), "full")
        if (is.null(full_acov) && multilevel && lavdata@ngroups == 1L) {
          full_acov <- get_se_list(ty)[[1]]
        }
      }
      out[[ty]] <- combine_specs_table(
        block_specs[[ty]], block_acov[[ty]], full_acov, ty
      )
    }
    sum_stat <- list(out)
    attr(sum_stat, "combined") <- TRUE
    return(sum_stat)
  }

  # otherwise: one summary table per block
  sum_stat <- vector("list", length = lavmodel@nblocks)
  for (b in seq_len(lavmodel@nblocks)) {
    out <- vector("list", length(type))
    names(out) <- type
    for (ty in type) {
      out[[ty]] <- finalize_block_table(
        block_specs[[ty]][[b]], block_acov[[ty]][[b]], ty
      )
    }
    sum_stat[[b]] <- out
  }

  sum_stat
}



lav_residuals_summary_rms <- function(stats = NULL, acov = NULL,
                                      se = FALSE,
                                      level = 0.90,
                                      zstat = FALSE, pvalue = FALSE,
                                      unbiased = FALSE,
                                      unbiased_se = FALSE,
                                      unbiased_ci = FALSE,
                                      unbiased_ci_level = 0.90,
                                      unbiased_zstat = FALSE,
                                      unbiased_test_val = 0.05,
                                      unbiased_pvalue = FALSE,
                                      pstar = 0, type = "rms") {
  out <- vector("list", length = 0L)


  # covariance matrix
  if (length(stats) > 0L) {
    rms <- sqrt(sum(stats * stats) / pstar)
  } else {
    rms <- 0
    se <- unbiased <- zstat <- FALSE
  }

  # default is NULL
  rms_se <- rms_z <- rms_pvalue <- NULL
  urms <- urms_se <- urms_z <- urms_pvalue <- NULL
  urms_ci_lower <- urms_ci_upper <- NULL
  if (!unbiased_zstat) {
    unbiased_test_val <- NULL
  }

  if (se || unbiased) {
    tr2 <- sum(diag(acov %*% acov))
    tr1 <- sum(diag(acov))
    if (se) {
      rms_avar <- tr2 / (tr1 * 2 * pstar)
      if (!is.finite(rms_avar) || rms_avar < .Machine$double.eps) {
        rms_se <- as.numeric(NA)
      } else {
        rms_se <- sqrt(rms_avar)
      }
    }
  }

  if (zstat) {
    e_rms <- (sqrt(tr1 / pstar) * (4 * tr1 * tr1 - tr2) / (4 * tr1 * tr1))
    rms_z <- max((rms - e_rms), 0) / rms_se
    if (pvalue) {
      rms_pvalue <- 1 - pnorm(rms_z)
    }
  }

  if (unbiased) {
    t_cov <- as.numeric(crossprod(stats))
    e_ve <- as.numeric(t(stats) %*% acov %*% stats)
    k_cov <- 1 - (tr2 + 2 * e_ve) / (4 * t_cov * t_cov)
    urms <- (1 / k_cov * sqrt(max((t_cov - tr1), 0) / pstar))
    if (unbiased_se) {
      urms_avar <- (1 / (k_cov * k_cov) * (tr2 + 2 * e_ve) /
                                               (2 * pstar * t_cov))
      if (!is.finite(urms_avar) || urms_avar < .Machine$double.eps) {
        urms_se <- as.numeric(NA)
      } else {
        urms_se <- sqrt(urms_avar)
      }
      if (unbiased_ci) {
        a <- (1 - unbiased_ci_level) / 2
        a <- c(a, 1 - a)
        fac <- stats::qnorm(a)
        urms_ci_lower <- urms + urms_se * fac[1]
        urms_ci_upper <- urms + urms_se * fac[2]
      }
      if (unbiased_zstat) {
        urms_z <- (urms - unbiased_test_val) / urms_se
        if (unbiased_pvalue) {
          urms_pvalue <- 1 - pnorm(urms_z)
        }
      }
    }
  }

  # labels
  if (type == "rmr") {
    out <- list(
      rmr = rms, rmr.se = rms_se,
      rmr.exactfit.z = rms_z, rmr.exactfit.pvalue = rms_pvalue,
      urmr = urms, urmr.se = urms_se,
      urmr.ci.lower = urms_ci_lower,
      urmr.ci.upper = urms_ci_upper,
      urmr.closefit.h0.value = unbiased_test_val,
      urmr.closefit.z = urms_z,
      urmr.closefit.pvalue = urms_pvalue
    )
  } else if (type == "srmr") {
    out <- list(
      srmr = rms, srmr.se = rms_se,
      srmr.exactfit.z = rms_z, srmr.exactfit.pvalue = rms_pvalue,
      usrmr = urms, usrmr.se = urms_se,
      usrmr.ci.lower = urms_ci_lower,
      usrmr.ci.upper = urms_ci_upper,
      usrmr.closefit.h0.value = unbiased_test_val,
      usrmr.closefit.z = urms_z,
      usrmr.closefit.pvalue = urms_pvalue
    )
  } else if (type == "crmr") {
    out <- list(
      crmr = rms, crmr.se = rms_se,
      crmr.exactfit.z = rms_z, crmr.exactfit.pvalue = rms_pvalue,
      ucrmr = urms, ucrmr.se = urms_se,
      ucrmr.ci.lower = urms_ci_lower,
      ucrmr.ci.upper = urms_ci_upper,
      ucrmr.closefit.h0.value = unbiased_test_val,
      ucrmr.closefit.z = urms_z,
      ucrmr.closefit.pvalue = urms_pvalue
    )
  }

  unlist(out)
}


# x is a list with sample statistics (eg output of lavInspect(fit, "sampstat")
# y is another (possibly the same) list with sample statistics
#
# to avoid many 'NAs', we set the scale-factor to 1
# if the to-be-scaled value is < 1e-05 (in absolute value)
lav_residuals_rescale <- function(x, diag_cov = NULL, diag_cov2 = NULL) {
  if (is.null(diag_cov2)) {
    diag_cov2 <- diag_cov
  }

  # make sure we can take the sqrt and invert
  diag_cov[!is.finite(diag_cov)] <- NA
  diag_cov[diag_cov < .Machine$double.eps] <- NA
  scale_cov <- tcrossprod(1 / sqrt(diag_cov))

  # for the mean, we use diag.cov2
  diag_cov2[!is.finite(diag_cov2)] <- NA
  diag_cov2[diag_cov2 < .Machine$double.eps] <- NA
  scale_mean <- 1 / sqrt(diag_cov2)

  # rescale cov
  if (!is.null(x[["cov"]])) {
    # catch (near) zero elements in x$cov
    near_zero_idx <- which(abs(x[["cov"]]) < 1e-05)
    scale_cov[near_zero_idx] <- 1
    x[["cov"]][] <- x[["cov"]] * scale_cov
  }
  if (!is.null(x[["res.cov"]])) {
    # catch (near) zero elements in x$res.cov
    near_zero_idx <- which(abs(x[["res.cov"]]) < 1e-05)
    scale_cov[near_zero_idx] <- 1
    x[["res.cov"]][] <- x[["res.cov"]] * scale_cov
  }

  # rescale int/mean
  if (!is.null(x[["res.int"]])) {
    # catch (near) zero elements in x$res.int
    near_zero_idx <- which(abs(x[["res.int"]]) < 1e-05)
    scale_mean[near_zero_idx] <- 1
    x[["res.int"]] <- x[["res.int"]] * scale_mean
  }

  if (!is.null(x[["mean"]])) {
    # catch (near) zero elements in x$mean
    near_zero_idx <- which(abs(x[["mean"]]) < 1e-05)
    scale_mean[near_zero_idx] <- 1
    x[["mean"]] <- x[["mean"]] * scale_mean
  }

  # FIXME: do something sensible for th, slopes, ...

  x
}
