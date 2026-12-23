## NOTE:
## round(1.2355, 3) = 1.236
## but
## round(1.2345, 3) = 1.234
##
## perhaps we should add 0.0005 or something to avoid this?

lav_dataframe_print <- function(x, ..., nd = 3L) {
  row_names <- rownames(x)
  y <- as.data.frame(lapply(x, function(x) {
    if (is.numeric(x)) round(x, nd) else x
  }))
  rownames(y) <- row_names
  names(y) <- names(x) # keep the column names verbatim (e.g. group labels)

  if (!is.null(attr(x, "header"))) {
    cat("\n", attr(x, "header"), "\n\n", sep = "")
  }

  print(y, ...)

  if (!is.null(attr(x, "footer"))) {
    cat("\n", attr(x, "footer"), "\n\n", sep = "")
  }

  invisible(x)
}

lav_lavaanlist_print <- function(x, ...) {
  y <- unclass(x)
  attr(y, "header") <- NULL

  header <- attr(x, "header")
  if (!is.null(header)) {
    if (is.character(header)) {
      cat("\n", header, "\n\n", sep = "")
    } else {
      print(header)
      cat("\n")
    }
  }

  print(y, ...)
  invisible(x)
}


# prints only lower triangle of a symmetric matrix
lav_mat_sym_print <- function(x, ..., nd = 3L, shift = 0L,
                                          diag_na_dot = TRUE) {
  # print only lower triangle of a symmetric matrix
  # this function was inspired by the `print.correlation' function
  # in package nlme
  x <- as.matrix(x) # just in case
  y <- x
  y <- unclass(y)
  attributes(y)[c("header", "footer")] <- NULL
  ll <- lower.tri(x, diag = TRUE)
  y[ll] <- format(round(x[ll], digits = nd))
  y[!ll] <- ""
  if (diag_na_dot) {
    # print a "." instead of NA on the main diagonal (eg lav_efalist_summary)
    diag_idx <- lav_mat_diag_idx(ncol(x))
    tmp <- x[diag_idx]
    if (all(is.na(tmp))) {
      y[diag_idx] <- paste(strrep(" ", nd + 2L), ".", sep = "")
    }
  }
  if (!is.null(colnames(x))) {
    colnames(y) <- abbreviate(colnames(x), minlength = nd + 3L)
  }
  if (shift > 0L) {
    empty_string <- rep(strrep(x = " ", times = shift), times = nrow(x))
    if (!is.null(rownames(x))) {
      rownames(y) <- paste(empty_string, rownames(x), sep = "")
    } else {
      rownames(y) <- empty_string
    }
  }

  if (!is.null(attr(x, "header"))) {
    cat("\n", attr(x, "header"), "\n\n", sep = "")
  }

  print(y, ..., quote = FALSE, right = TRUE)

  if (!is.null(attr(x, "footer"))) {
    cat("\n", attr(x, "footer"), "\n\n", sep = "")
  }

  invisible(x)
}


lav_mat_print <- function(x, ..., nd = 3L, shift = 0L) {
  x <- as.matrix(x) # just in case
  # keep only dim/dimnames: all other attributes (header/footer, but also the
  # bookkeeping attributes of eg fitMeasures()) are not to be printed
  y <- unclass(x)
  y_attr <- attributes(y)
  attributes(y) <- y_attr[intersect(c("dim", "dimnames"), names(y_attr))]
  if (!is.null(colnames(x))) {
    colnames(y) <- abbreviate(colnames(x), minlength = nd + 3L)
  }
  if (shift > 0L) {
    empty_string <- rep(strrep(x = " ", times = shift), times = nrow(x))
    if (!is.null(rownames(x))) {
      rownames(y) <- paste(empty_string, rownames(x), sep = "")
    } else {
      rownames(y) <- empty_string
    }
  }
  if (!is.null(attr(x, "header"))) {
    cat("\n", attr(x, "header"), "\n\n", sep = "")
  }

  print(round(y, nd), right = TRUE, ...)

  if (!is.null(attr(x, "footer"))) {
    cat("\n", attr(x, "footer"), "\n\n", sep = "")
  }

  invisible(x)
}

lav_vector_print <- function(x, ..., nd = 3L, shift = 0L) {
  # keep only the names: all other attributes (header/footer, but also the
  # bookkeeping attributes of eg fitMeasures()) are not to be printed
  y <- unclass(x)
  y_names <- names(y)
  attributes(y) <- NULL
  names(y) <- y_names
  # if(!is.null(names(x))) {
  #    names(y) <- abbreviate(names(x), minlength = nd + 3)
  # }
  if (!is.null(attr(x, "header"))) {
    cat("\n", attr(x, "header"), "\n\n", sep = "")
  }

  if (shift > 0L) {
    empty_string <- strrep(x = " ", times = shift)
    tmp <- format(y, digits = nd, width = 2L + nd)
    tmp[1] <- paste(empty_string, tmp[1], sep = "")
    print(tmp, quote = FALSE, ...)
  } else {
    print(round(y, nd), right = TRUE, ...)
  }

  if (!is.null(attr(x, "footer"))) {
    cat("\n", attr(x, "footer"), "\n\n", sep = "")
  }

  invisible(x)
}

lav_parameterestimates_print <- function(x, ..., nd = 3L) {
  # format for numeric values
  num_format <- paste("%", max(8L, nd + 5L), ".", nd, "f", sep = "")
  int_format <- paste("%", max(8L, nd + 5L), "d", sep = "")
  char_format <- paste("%", max(8L, nd + 5L), "s", sep = "")

  # output sections
  gsections <- c(
    "Latent Variables",
    "Composites",
    "Regressions",
    "Covariances",
    "Intercepts",
    "Thresholds",
    "Variances",
    "Scaling Parameters",
    "Group Weight",
    "R-Square"
  )
  asections <- c(
    "Defined Parameters",
    "Data-Defined Parameters",
    "Constraints",
    "Penalized Equalities"
  )

  # header?
  header <- attr(x, "header")
  if (is.null(header)) {
    header <- FALSE
  }

  if (header) {
    cat("\nParameter Estimates:\n\n")

    # info about parameterization (if categorical only)
    categorical_flag <- attr(x, "categorical")
    if (categorical_flag) {
      # container
      c1 <- c2 <- character(0L)

      # which parameterization?
      c1 <- c(c1, "Parameterization")
      tmp_txt <- attr(x, "parameterization")
      c2 <- c(c2, paste(toupper(substring(tmp_txt, 1, 1)),
        substring(tmp_txt, 2),
        sep = ""
      ))

      # format c1/c2
      c1 <- format(c1, width = 37L)
      c2 <- format(c2,
        width = 14L + max(0, (nd - 3L)) * 4L, justify = "right"
      )

      # create character matrix
      m_1 <- cbind(c1, c2, deparse.level = 0)
      colnames(m_1) <- rep("", ncol(m_1))
      rownames(m_1) <- rep(" ", nrow(m_1))

      # print
      write.table(m_1, row.names = TRUE, col.names = FALSE, quote = FALSE)
    }

    # info about standard errors (if we have x$se only)
    # 1. information
    # 2. se
    # 3. bootstrap requested/successful draws
    if (!is.null(x$se)) {
      # container
      c1 <- c2 <- character(0L)

      # which type of standard errors?
      if (!is.null(attr(x, "se_rows"))) {
        # noniterative estimators (MGM, JS/JSA, IV): delta-method standard
        # errors over the sample moments; print the pre-assembled rows
        # (see lav_noniter_se_rows) instead of the information block
        se_rows <- attr(x, "se_rows")
        c1 <- c(c1, names(se_rows))
        c2 <- c(c2, unname(se_rows))
      } else {
        c1 <- c(c1, "Standard errors")
        if (attr(x, "se") == "robust.huber.white") {
          tmp_txt <- "sandwich" # since 0.6-6
        } else {
          tmp_txt <- attr(x, "se")
        }
        c2 <- c(c2, paste(toupper(substring(tmp_txt, 1, 1)),
          substring(tmp_txt, 2),
          sep = ""
        ))
        # information
        if (attr(x, "se") != "bootstrap") {
          # information.bread: bread-only override; only shown when it
          # deviates from information[1] (new in 0.7-2)
          info_bread <- attr(x, "information.bread")
          has_bread <- (!is.null(info_bread) &&
            info_bread != "default" &&
            info_bread != attr(x, "information"))
          # type for information
          if (attr(x, "se") == "robust.huber.white" && !has_bread) {
            # the bread == information[1] here, so label it as such
            c1 <- c(c1, "Information bread")
          } else {
            c1 <- c(c1, "Information")
          }
          tmp_txt <- attr(x, "information")
          c2 <- c(c2, paste(toupper(substring(tmp_txt, 1, 1)),
            substring(tmp_txt, 2),
            sep = ""
          ))

          # if observed, which type? (hessian of h1)
          if (attr(x, "information") == "observed") {
            c1 <- c(c1, "Observed information based on")
            tmp_txt <- attr(x, "observed.information")
            c2 <- c(c2, paste(toupper(substring(tmp_txt, 1, 1)),
              substring(tmp_txt, 2),
              sep = ""
            ))
          }

          # deviating bread? show it on its own line
          if (has_bread) {
            c1 <- c(c1, "Information bread")
            c2 <- c(c2, paste(toupper(substring(info_bread, 1, 1)),
              substring(info_bread, 2),
              sep = ""
            ))
          }

          # if h1 is involved, structured or unstructured?
          if (attr(x, "information") %in% c("expected", "first.order") ||
            attr(x, "observed.information") == "h1") {
            if (attr(x, "se") == "robust.huber.white" &&
              attr(x, "h1.information") !=
                attr(x, "h1.information.meat")) {
              c1 <- c(c1, "Information bread saturated (h1) model")
            } else {
              c1 <- c(c1, "Information saturated (h1) model")
            }
            tmp_txt <- attr(x, "h1.information")
            c2 <- c(c2, paste(toupper(substring(tmp_txt, 1, 1)),
              substring(tmp_txt, 2),
              sep = ""
            ))
          }

          # if sandwich, which information for the meat? (first.order)
          # only print if it is NOT first.order
          if (attr(x, "se") == "robust.huber.white" &&
            attr(x, "information.meat") != "first.order") {
            c1 <- c(c1, "Information meat")
            tmp_txt <- attr(x, "information.meat")
            c2 <- c(c2, paste(toupper(substring(tmp_txt, 1, 1)),
              substring(tmp_txt, 2),
              sep = ""
            ))
          }

          # if sandwich, structured or unstructured for the meat?
          # only print if it is not the same as h1.information
          if (attr(x, "se") == "robust.huber.white" &&
            attr(x, "h1.information.meat") !=
              attr(x, "h1.information")) {
            c1 <- c(c1, "Information meat saturated (h1) model")
            tmp_txt <- attr(x, "h1.information.meat")
            c2 <- c(c2, paste(toupper(substring(tmp_txt, 1, 1)),
              substring(tmp_txt, 2),
              sep = ""
            ))
          }

          # small-sample correction of the sandwich meat (new in 0.7-3);
          # only shown when it deviates from HC0
          hc <- attr(x, "information.meat.hc")
          if (!is.null(hc) && hc != "HC0" &&
            attr(x, "se") %in% c("robust.huber.white", "robust.sem",
                                 "local", "twostep.huber.white")) {
            c1 <- c(c1, "Information meat small-sample correction")
            c2 <- c(c2, hc)
          }
        } # no bootstrap
      } # no se_rows

      #TDJ: Pooling options for lavaan.mi-class objects (which NEVER bootstrap)
      if (isTRUE(attr(x, "pooled"))) {
        ## add an empty element for a space before pooling section
        c1 <- c(c1, "", "Pooled across imputations")
        c2 <- c(c2, "", "Rubin's (1987) rules")
      }
      if (!is.null(attr(x, "scale.W"))) {
        c1 <- c(c1, "Augment within-imputation variance")
        if (attr(x, "scale.W")) {
          c2 <- c(c2, "Scale by average RIV")
        } else {
          c2 <- c(c2, "Add between component")
        }
      }
      if (!is.null(attr(x, "asymptotic"))) {
        c1 <- c(c1, "Wald test for pooled parameters")
        if (attr(x, "asymptotic")) {
          c2 <- c(c2, "Normal (z) distribution")
        } else {
          c2 <- c(c2, "t(df) distribution")
        }
      }

      # 4.
      if (attr(x, "se") == "bootstrap" && !is.null(attr(x, "bootstrap"))) {
        c1 <- c(c1, "Number of requested bootstrap draws")
        c2 <- c(c2, attr(x, "bootstrap"))
        c1 <- c(c1, "Number of successful bootstrap draws")
        c2 <- c(c2, attr(x, "bootstrap.successful"))
        # approximate bootstrap draws (no refitting)?
        boot_method <- attr(x, "bootstrap.method")
        if (!is.null(boot_method) && boot_method != "refit") {
          c1 <- c(c1, "Bootstrap approximation")
          c2 <- c(c2, switch(boot_method,
            ij = "IJ",
            hoij2 = "HOIJ-2",
            boot_method
          ))
          if (!is.null(attr(x, "bootstrap.refitted"))) {
            c1 <- c(c1, "Number of refitted bootstrap draws")
            c2 <- c(c2, attr(x, "bootstrap.refitted"))
          }
        }
      }

      # format c1/c2
      c1 <- format(c1, width = 37L)
      c2 <- format(c2,
        width = 14L + max(0, (nd - 3L)) * 4L, justify = "right"
      )

      # create character matrix
      m_1 <- cbind(c1, c2, deparse.level = 0)
      colnames(m_1) <- rep("", ncol(m_1))
      rownames(m_1) <- rep(" ", nrow(m_1))

      # print
      write.table(m_1, row.names = TRUE, col.names = FALSE, quote = FALSE)

      #TDJ: Message for lavaan.mi-class objects when df > 1000 for t test
      if (isTRUE(attr(x, "infDF"))) {
        cat(c("\n  Pooled t statistics with df >= 1000 are displayed with",
              "\n  df = Inf(inity) to save space. Although the t distribution",
              "\n  with large df closely approximates a standard normal",
              "\n  distribution, exact df for reporting these t tests can be",
              "\n  obtained from parameterEstimates.mi() \n\n"), sep = "")
      }

    }
  }

  # number of groups
  if (is.null(x$group)) {
    ngroups <- 1L
    x$group <- rep(1L, length(x$lhs))
  } else {
    ngroups <- lav_pt_ngroups(x)
  }

  # number of levels
  if (is.null(x$level)) {
    nlevels <- 1L
    x$level <- rep(1L, length(x$lhs))
  } else {
    nlevels <- lav_pt_nlevels(x)
  }

  # block column
  if (is.null(x$block)) {
    x$block <- rep(1L, length(x$lhs))
  }

  # step column (SAM)
  # if(!is.null(x$step)) {
  #    tmp.LABEL <- rep("", length(x$lhs))
  #    p1.idx <- which(x$step == 1L)
  #    p2.idx <- which(x$step == 2L)
  #    tmp.LABEL[p1.idx] <- "1"
  #    tmp.LABEL[p2.idx] <- "2"
  #
  #    if(is.null(x$label)) {
  #        x$label <- tmp.LABEL
  #    } else {
  #        x$label <- paste(x$label, tmp.LABEL, sep = "")
  #    }
  #
  #    x$step <- NULL
  # }

  # round to 3 digits after the decimal point
  y <- as.data.frame(
    lapply(x, function(x) {
      if (is.integer(x)) {
        sprintf(int_format, x)
      } else if (is.character(x)) { # perhaps plabel
        sprintf(char_format, x)
      } else if (is.numeric(x)) {
        sprintf(num_format, x)
      } else {
        x
      }
    }),
    stringsAsFactors = FALSE
  )

  # always remove /block/level/group/op/rhs/label/exo columns
  y$op <- y$group <- y$rhs <- y$label <- y$exo <- NULL
  y$block <- y$level <- NULL
  y$efa <- NULL

  # if standardized, remove std.nox column (space reasons only)
  # unless, std.all is already removed
  if (!is.null(y$std.all)) {
    y$std.nox <- NULL
  }

  # convert to character matrix
  m <- as.matrix(format.data.frame(y,
    na.encode = FALSE,
    justify = "right"
  ))

  # use empty row names
  rownames(m) <- rep("", nrow(m))

  # data-defined (":~") parameters: the host rows have no scalar estimate
  # (one value per observation); mark them, and blank the other cells
  dv_lhs <- x$lhs[x$op == ":~"]
  if (length(dv_lhs) > 0L && !is.null(x$label)) {
    host_idx <- which(x$label %in% dv_lhs &
                      !x$op %in% c(":~", "dp", ":=", "==", "<", ">", "=p="))
    if (length(host_idx) > 0L) {
      m[host_idx, -1L] <- ""
      m[host_idx, "est"] <- sprintf(char_format, "(:~)")
    }
  }

  # handle se == 0.0
  if (!is.null(x$se)) {
    se_idx <- which(x$se == 0)
    if (length(se_idx) > 0L) {
      m[se_idx, "se"] <- ""
      if (!is.null(x$z)) {
        m[se_idx, "z"] <- ""
      }
      if (!is.null(x$pvalue)) {
        m[se_idx, "pvalue"] <- ""
      }
      ## for lavaan.mi-class objects (semTools)
      if (!is.null(x$t)) {
        m[se_idx, "t"] <- ""
      }
      if (!is.null(x$df)) {
        m[se_idx, "df"] <- ""
      }
    }

    # handle se == NA
    se_idx <- which(is.na(x$se))
    if (length(se_idx) > 0L) {
      if (!is.null(x$z)) {
        m[se_idx, "z"] <- ""
      }
      if (!is.null(x$pvalue)) {
        m[se_idx, "pvalue"] <- ""
      }
      ## for lavaan.mi-class objects (semTools)
      if (!is.null(x$t)) {
        m[se_idx, "t"] <- ""
      }
      if (!is.null(x$df)) {
        m[se_idx, "df"] <- ""
      }
    }
  }

  # handle lower/upper boundary points
  # attention: to distinguish fixed values from free but bounded values,
  #            we have added a little bit of fuzz to the bounds of
  #            free parameters only
  if (!is.null(x$lower)) {
    diff_lower <- abs(x$lower - x$est)
    b_idx <- which(diff_lower > 0 & diff_lower < sqrt(.Machine$double.eps))
    if (length(b_idx) > 0L) {
      if (!is.null(x$pvalue)) {
        m[b_idx, "pvalue"] <- ""
      }
      if (is.null(x$label)) {
        x$label <- rep("", length(x$lhs))
      }
      x$label[b_idx] <- ifelse(nchar(x$label[b_idx]) > 0L,
        paste(x$label[b_idx], "+lb", sep = ""),
        "lb"
      )
    }
    # remove lower column
    m <- m[, colnames(m) != "lower"]
  }
  if (!is.null(x$upper)) {
    diff_upper <- abs(x$upper - x$est)
    b_idx <- which(diff_upper > 0 & diff_upper < sqrt(.Machine$double.eps))
    if (length(b_idx) > 0L) {
      if (!is.null(x$pvalue)) {
        m[b_idx, "pvalue"] <- ""
      }
      if (is.null(x$label)) {
        x$label <- rep("", length(x$lhs))
      }
      x$label[b_idx] <- ifelse(nchar(x$label[b_idx]) > 0L,
        paste(x$label[b_idx], "+ub", sep = ""),
        "ub"
      )
    }
    # remove upper column
    m <- m[, colnames(m) != "upper"]
  }


  # penalized parameters: flag them in the label column
  if (!is.null(x$pen)) {
    p_idx <- which(as.logical(x$pen))
    if (length(p_idx) > 0L) {
      if (is.null(x$label)) {
        x$label <- rep("", length(x$lhs))
      }
      x$label[p_idx] <- ifelse(nchar(x$label[p_idx]) > 0L,
        paste(x$label[p_idx], "+pen", sep = ""),
        "pen"
      )
    }
    m <- m[, colnames(m) != "pen", drop = FALSE]
  }

  # handle fmi
  if (!is.null(x$fmi)) {
    se_idx <- which(x$se == 0)
    if (length(se_idx) > 0L) {
      m[se_idx, "fmi"] <- ""
      ## for lavaan.mi-class objects (semTools)
      if (!is.null(x$riv)) m[se_idx, "riv"] <- ""
    }

    not_idx <- which(x$op %in% c(":=", "<", ">", "==", "=p="))
    if (length(not_idx) > 0L) {
      if (!is.null(x$fmi)) {
        m[not_idx, "fmi"] <- ""
        ## for lavaan.mi-class objects (semTools)
        if (!is.null(x$riv)) m[not_idx, "riv"] <- ""
      }
    }
  }

  # for blavaan, handle Post.SD and PSRF
  if (!is.null(x$Post.SD)) {
    se_idx <- which(x$Post.SD == 0)
    if (length(se_idx) > 0L) {
      m[se_idx, "Post.SD"] <- ""
      if (!is.null(x$psrf)) {
        m[se_idx, "psrf"] <- ""
      }
      if (!is.null(x$PSRF)) {
        m[se_idx, "PSRF"] <- ""
      }
    }

    # handle psrf for defined parameters
    not_idx <- which(x$op %in% c(":=", "<", ">", "==", "=p="))
    if (length(not_idx) > 0L) {
      if (!is.null(x$psrf)) {
        m[not_idx, "psrf"] <- ""
      }
      if (!is.null(x$PSRF)) {
        m[not_idx, "PSRF"] <- ""
      }
    }
  }

  # rename some column names
  colnames(m)[colnames(m) == "lhs"] <- ""
  colnames(m)[colnames(m) == "op"] <- ""
  colnames(m)[colnames(m) == "rhs"] <- ""
  colnames(m)[colnames(m) == "step"] <- "Step"
  colnames(m)[colnames(m) == "est"] <- "Estimate"
  colnames(m)[colnames(m) == "se"] <- "Std.Err"
  colnames(m)[colnames(m) == "z"] <- "z-value"
  colnames(m)[colnames(m) == "pvalue"] <- "P(>|z|)"
  colnames(m)[colnames(m) == "std.lv"] <- "Std.lv"
  colnames(m)[colnames(m) == "std.all"] <- "Std.all"
  colnames(m)[colnames(m) == "std.nox"] <- "Std.nox"
  colnames(m)[colnames(m) == "std.user"] <- "Std.usr"
  colnames(m)[colnames(m) == "prior"] <- "Prior"
  colnames(m)[colnames(m) == "fmi"] <- "FMI"
  ## for lavaan.mi-class objects (semTools)
  if ("t" %in% colnames(m)) {
    colnames(m)[colnames(m) == "t"] <- "t-value"
    colnames(m)[colnames(m) == "P(>|z|)"] <- "P(>|t|)"
    colnames(m)[colnames(m) == "riv"] <- "RIV"
  }

  # format column names
  colnames(m) <- sprintf(char_format, colnames(m))

  # exceptions for blavaan: Post.Mean (width = 9), Prior (width = 14)
  if (!is.null(x$Post.Mean)) {
    tmp <- gsub("[ \t]+", "", colnames(m), perl = TRUE)

    # reformat "Post.Mean" column
    col_idx <- which(tmp == "Post.Mean")
    if (length(col_idx) > 0L) {
      tmp_format <- paste("%", max(9, nd + 5), "s", sep = "")
      colnames(m)[col_idx] <- sprintf(tmp_format, colnames(m)[col_idx])
      m[, col_idx] <- sprintf(tmp_format, m[, col_idx])
    }

    # reformat "Prior" column
    col_idx <- which(tmp == "Prior")
    if (length(col_idx) > 0L) {
      max_1 <- max(nchar(m[, col_idx])) + 1L
      tmp_format <- paste("%", max(max_1, nd + 5), "s", sep = "")
      colnames(m)[col_idx] <- sprintf(tmp_format, colnames(m)[col_idx])
      m[, col_idx] <- sprintf(tmp_format, m[, col_idx])
    }
  }

  b <- 0L
  # group-specific sections
  for (g in 1:ngroups) {
    # group header
    if (ngroups > 1L) {
      group_label <- attr(x, "group.label")
      cat("\n\n")
      cat("Group ", g, " [", group_label[g], "]:\n", sep = "")
    }

    for (l in 1:nlevels) {
      # block number
      b <- b + 1L

      # ov/lv names
      ov_names <- lav_object_vnames(x, "ov", block = b)
      # lv_names <- lav_object_vnames(x, "lv", block = b)

      # level header
      if (nlevels > 1L) {
        level_label <- attr(x, "level.label")
        cat("\n\n")
        cat("Level ", l, " [", level_label[l], "]:\n", sep = "")
      }

      # group-specific sections
      for (s in gsections) {
        if (s == "Latent Variables") {
          row_idx <- which(x$op == "=~" & !x$lhs %in% ov_names &
            x$block == b)
          if (length(row_idx) == 0L) next
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                                 x$label[row_idx])
        } else if (s == "Composites") {
          row_idx <- which(x$op == "<~" & x$block == b)
          if (length(row_idx) == 0L) next
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                                 x$label[row_idx])
        } else if (s == "Regressions") {
          row_idx <- which(x$op == "~" & x$block == b)
          if (length(row_idx) == 0L) next
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                                  x$label[row_idx])
        } else if (s == "Covariances") {
          row_idx <- which(x$op == "~~" & x$lhs != x$rhs & !x$exo &
            x$block == b)
          if (length(row_idx) == 0L) next
          # make distinction between residual and plain
          y_names <- unique(c(
            lav_object_vnames(x, "eqs.y"),
            lav_object_vnames(x, "ov.ind"),
            lav_object_vnames(x, "lv.ind")
          ))
          prefix <- rep("", length(row_idx))
          prefix[x$rhs[row_idx] %in% y_names] <- "  ."
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                      x$label[row_idx], prefix = prefix)
          # m[row.idx,1] <- lav_print_format_names(x$rhs[row.idx],
          #                                            x$label[row.idx])
        } else if (s == "Intercepts") {
          row_idx <- which(x$op == "~1" & !x$exo & x$block == b)
          if (length(row_idx) == 0L) next
          # make distinction between intercepts and means
          y_names <- unique(c(
            lav_object_vnames(x, "eqs.y"),
            lav_object_vnames(x, "ov.ind"),
            lav_object_vnames(x, "lv.ind")
          ))
          prefix <- rep("", length(row_idx))
          prefix[x$lhs[row_idx] %in% y_names] <- "  ."
          m[row_idx, 1] <- lav_print_format_names(x$lhs[row_idx],
                           x$label[row_idx], prefix = prefix)
          # m[row.idx,1] <- lav_print_format_names(x$lhs[row.idx],
          #                                             x$label[row.idx])
        } else if (s == "Thresholds") {
          row_idx <- which(x$op == "|" & x$block == b)
          if (length(row_idx) == 0L) next
          m[row_idx, 1] <- lav_print_format_names(paste(x$lhs[row_idx], "|",
            x$rhs[row_idx],
            sep = ""
          ), x$label[row_idx])
        } else if (s == "Variances") {
          row_idx <- which(x$op == "~~" & x$lhs == x$rhs & !x$exo &
            x$block == b)
          if (length(row_idx) == 0L) next
          # make distinction between residual and plain
          y_names <- unique(c(
            lav_object_vnames(x, "eqs.y"),
            lav_object_vnames(x, "ov.ind"),
            lav_object_vnames(x, "lv.ind")
          ))
          prefix <- rep("", length(row_idx))
          prefix[x$rhs[row_idx] %in% y_names] <- "  ."
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                 x$label[row_idx], prefix = prefix)
        } else if (s == "Scaling Parameters") {
          row_idx <- which(x$op == "~*~" & x$block == b)
          if (length(row_idx) == 0L) next
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                                     x$label[row_idx])
        } else if (s == "Group Weight") {
          row_idx <- which(x$lhs == "group" & x$op == "%" & x$block == b)
          if (length(row_idx) == 0L) next
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                                     x$label[row_idx])
        } else if (s == "R-Square") {
          row_idx <- which(x$op == "r2" & x$block == b)
          if (length(row_idx) == 0L) next
          m[row_idx, 1] <- lav_print_format_names(x$rhs[row_idx],
                                                     x$label[row_idx])
        } else {
          row_idx <- integer(0L)
        }

        # do we need special formatting for this section?
        # three types:
        #  - regular (nothing to do, except row/colnames)
        #  - R-square
        #  - Latent Variables (and Composites), Regressions and Covariances
        #    'bundle' the output per lhs element

        # bundling
        if (s %in% c(
          "Latent Variables", "Composites",
          "Regressions", "Covariances"
        )) {
          nel <- length(row_idx)
          m_1 <- matrix("", nrow = nel * 2, ncol = ncol(m))
          colnames(m_1) <- colnames(m)
          rownames(m_1) <- rep("", NROW(m_1))
          # colnames(M)[1] <- sprintf("%-17s", paste(s, ":", sep = ""))
          if (is.null(x$efa)) {
            lhs <- paste(x$lhs[row_idx], x$op[row_idx])
          } else {
            lhs <- paste(
              x$lhs[row_idx], x$op[row_idx],
              x$efa[row_idx]
            )
          }
          lhs_idx <- seq(1, nel * 2L, 2L)
          rhs_idx <- seq(1, nel * 2L, 2L) + 1L
          if (s == "Covariances") {
            # make distinction between residual and plain
            y_names <- unique(c(
              lav_object_vnames(x, "eqs.y"),
              lav_object_vnames(x, "ov.ind"),
              lav_object_vnames(x, "lv.ind")
            ))
            prefix <- rep("", length(row_idx))
            prefix[x$lhs[row_idx] %in% y_names] <- "."
          } else {
            prefix <- rep("", length(lhs))
          }
          m_1[lhs_idx, 1] <- sprintf("%1s%-15s", prefix, lhs)
          m_1[rhs_idx, ] <- m[row_idx, ]
          # avoid duplicated LHS labels
          if (nel > 1L) {
            del_idx <- integer(0)
            old_lhs <- ""
            for (i in 1:nel) {
              if (lhs[i] == old_lhs) {
                del_idx <- c(del_idx, lhs_idx[i])
              }
              old_lhs <- lhs[i]
            }
            if (length(del_idx) > 0L) {
              m_1 <- m_1[-del_idx, , drop = FALSE]
            }
          }
          cat("\n", s, ":\n", sep = "")
          # cat("\n")
          print(m_1, quote = FALSE)

          # R-square
        } else if (s == "R-Square") {
          m_1 <- m[row_idx, 1:2, drop = FALSE]
          colnames(m_1) <- colnames(m)[1:2]
          rownames(m_1) <- rep("", NROW(m_1))
          # colnames(M)[1] <- sprintf("%-17s", paste(s, ":", sep = ""))
          cat("\n", s, ":\n", sep = "")
          # cat("\n")
          print(m_1, quote = FALSE)

          # Regular
        } else {
          # M <- rbind(matrix("", nrow = 1L, ncol = ncol(m)),
          #           m[row.idx,])
          m_1 <- m[row_idx, , drop = FALSE]
          colnames(m_1) <- colnames(m)
          rownames(m_1) <- rep("", NROW(m_1))
          # colnames(M)[1] <- sprintf("%-17s", paste(s, ":", sep = ""))
          cat("\n", s, ":\n", sep = "")
          # cat("\n")
          print(m_1, quote = FALSE)
        }
      } # GSECTIONS
    } # levels
  } # groups

  # asections
  for (s in asections) {
    if (s == "Defined Parameters") {
      row_idx <- which(x$op == ":=")
      m[row_idx, 1] <- lav_print_format_names(x$lhs[row_idx], "")
      m_1 <- m[row_idx, , drop = FALSE]
      colnames(m_1) <- colnames(m)
    } else if (s == "Data-Defined Parameters") {
      # data-defined (":~") parameters: show the definitions, followed by
      # a table with their (free) component parameters; the "lhs :~" part
      # is aligned with the parameter-name column of the table below, and
      # the rhs expression starts under the "Estimate" column
      dv_row_idx <- which(x$op == ":~")
      if (length(dv_row_idx) == 0L) next
      cat("\n", s, ":\n\n", sep = "")
      for (i in dv_row_idx) {
        cat(sprintf("%4s%-14s :~ %s\n", "", x$lhs[i], x$rhs[i]))
      }
      cat("\n")
      row_idx <- which(x$op == "dp")
      if (length(row_idx) > 0L) {
        m[row_idx, 1] <- lav_print_format_names(x$lhs[row_idx], "")
        m_1 <- m[row_idx, , drop = FALSE]
        colnames(m_1) <- colnames(m)
        rownames(m_1) <- rep("", NROW(m_1))
        print(m_1, quote = FALSE)
      }
      next
    } else if (s == "Constraints") {
      row_idx <- which(x$op %in% c("==", "<", ">"))
      if (length(row_idx) == 0) next
      m[row_idx, 1] <- lav_print_format_con(x$lhs[row_idx],
                          x$op[row_idx], x$rhs[row_idx], nd = nd)
      m[row_idx, 2] <- sprintf(num_format, abs(x$est[row_idx]))
      m_1 <- m[row_idx, 1:2, drop = FALSE]
      colnames(m_1) <- c("", sprintf(char_format, "|Slack|"))
    } else if (s == "Penalized Equalities") {
      # op "=p=": the difference lhs - rhs (shrunken towards zero)
      row_idx <- which(x$op == "=p=")
      if (length(row_idx) == 0) next
      m[row_idx, 1] <- lav_print_format_con(x$lhs[row_idx],
                          rep("==", length(row_idx)), x$rhs[row_idx], nd = nd)
      m[row_idx, 2] <- sprintf(num_format, x$est[row_idx])
      m_1 <- m[row_idx, 1:2, drop = FALSE]
      colnames(m_1) <- c("", sprintf(char_format, "Diff"))
    } else {
      row_idx <- integer(0L)
    }

    if (length(row_idx) == 0L) {
      next
    }

    rownames(m_1) <- rep("", NROW(m_1))
    # colnames(M)[1] <- sprintf("%-17s", paste(s, ":", sep = ""))
    # cat("\n")
    cat("\n", s, ":\n", sep = "")
    print(m_1, quote = FALSE)
  }
  cat("\n")

  invisible(m)
}

lav_print_format_names <- function(names_1, labels_1, prefix = NULL) {
  m_w <- 14
  if (is.null(prefix)) {
    prefix <- rep("", length(names_1))
  }

  multi_b <- FALSE
  if (any(nchar(names_1) != nchar(names_1, "bytes"))) {
    multi_b <- TRUE
  }
  if (any(nchar(labels_1) != nchar(labels_1, "bytes"))) {
    multi_b <- TRUE
  }
  # labels?
  l_idx <- which(nchar(labels_1) > 0L)
  if (length(l_idx) > 0L) {
    if (!multi_b) {
      labels_1 <- abbreviate(labels_1, 4)
      labels_1[l_idx] <- paste(" (", labels_1[l_idx], ")", sep = "")
      max_l <- max(nchar(labels_1))
      names_1 <- abbreviate(names_1,
        minlength = (m_w - max_l),
        strict = TRUE
      )
    } else {
      # do not abbreviate anything (eg in multi-byte locales)
      max_l <- 4L
    }
    names_1 <- sprintf(paste("%-", (m_w - max_l), "s%", max_l, "s",
      sep = ""
    ), names_1, labels_1)
  } else {
    if (!multi_b) {
      names_1 <- abbreviate(names_1, minlength = m_w, strict = TRUE)
    } else {
      names_1 <- sprintf(paste("%-", m_w, "s", sep = ""), names_1)
    }
  }

  char_format <- paste("%3s%-", m_w, "s", sep = "")
  sprintf(char_format, prefix, names_1)
}

lav_print_format_con <- function(lhs, op, rhs, nd) {
  nd <- max(nd, 3)
  m_w <- 41 + (nd - 3) * 3

  nel <- length(lhs)
  if (length(nel) == 0L) {
    return(character(0))
  }
  names_1 <- character(nel)
  for (i in 1:nel) {
    if (rhs[i] == "0" && op[i] == ">") {
      con_string <- paste(lhs[i], " - 0", sep = "")
    } else if (rhs[i] == "0" && op[i] == "<") {
      con_string <- paste(rhs[i], " - (", lhs[i], ")", sep = "")
    } else if (rhs[i] != "0" && op[i] == ">") {
      con_string <- paste(lhs[i], " - (", rhs[i], ")", sep = "")
    } else if (rhs[i] != "0" && op[i] == "<") {
      con_string <- paste(rhs[i], " - (", lhs[i], ")", sep = "")
    } else if (rhs[i] == "0" && op[i] == "==") {
      con_string <- paste(lhs[i], " - 0", sep = "")
    } else if (rhs[i] != "0" && op[i] == "==") {
      con_string <- paste(lhs[i], " - (", rhs[i], ")", sep = "")
    }
    con_string <- abbreviate(con_string, m_w, strict = TRUE)
    char_format <- paste("   %-", m_w, "s", sep = "")
    names_1[i] <- sprintf(char_format, con_string)
  }

  names_1
}

# new in 0.6-12
lav_summary_print <- function(x, ..., nd = 3L) {
  y <- unclass(x) # change to ordinary list

  # get nd, if it is stored as an attribute
  nd_1 <- attr(y, "nd")
  if (!is.null(nd_1) && is.numeric(nd_1)) {
    nd <- as.integer(nd_1)
  }

  # header
  if (!is.null(y$header)) {
    lavaan_version <- y$header$lavaan.version
    sam_approach <- y$header$sam.approach
    optim_method <- y$header$optim.method
    optim_iterations <- y$header$optim.iterations
    optim_converged <- y$header$optim.converged

    # sam or sem?
    if (sam_approach) {
      cat("This is ",
        sprintf("lavaan %s", lavaan_version),
        " -- using the SAM approach to SEM\n",
        sep = ""
      )
    } else {
      cat(sprintf("lavaan %s ", lavaan_version))

      # Convergence or not?
      if (!is.null(y$header$backend)) {
        # results imported from an external estimation backend
        iter_txt <- if (is.na(optim_iterations)) "" else
          sprintf(" after %i iterations", optim_iterations)
        if (optim_converged) {
          cat(sprintf("ended normally%s (estimated by %s)\n",
                      iter_txt, y$header$backend))
        } else {
          cat(sprintf("did NOT end normally%s (estimated by %s)\n",
                      iter_txt, y$header$backend))
          cat("** WARNING ** Estimates below are most likely unreliable\n")
        }
      } else if (optim_method == "none") {
        cat("-- DRY RUN with 0 iterations --\n")
      } else if (optim_iterations > 0) {
        if (optim_converged) {
          if (optim_iterations == 1L) {
            cat("ended normally after 1 iteration\n")
          } else {
            cat(sprintf(
              "ended normally after %i iterations\n",
              optim_iterations
            ))
          }
        } else {
          if (optim_iterations == 1L) {
            cat("did NOT end normally after 1 iteration\n")
          } else {
            cat(sprintf(
              "did NOT end normally after %i iterations\n",
              optim_iterations
            ))
          }
          cat("** WARNING ** Estimates below are most likely unreliable\n")
        }
      } else {
        cat("did not run (perhaps do_fit = FALSE)?\n")
        cat("** WARNING ** Estimates below are simply the starting values\n")
      }
    }
  }

  #TDJ: print header for lavaan.mi object (or nothing when NULL)
  cat(y$top_of_lavaanmi)

  # optim
  if (!is.null(y$optim)) {
    estimator <- y$optim$estimator
    estimator_args <- y$optim$estimator.args
    optim_method <- y$optim$optim.method
    npar <- y$optim$npar
    eq_constraints <- y$optim$eq.constraints
    nrow_ceq_jac <- y$optim$nrow.ceq.jac
    nrow_cin_jac <- y$optim$nrow.cin.jac
    nrow_con_jac <- y$optim$nrow.con.jac
    con_jac_rank <- y$optim$con.jac.rank

    cat("\n")
    # cat("Optimization information:\n\n")

    c1 <- c("Estimator")
    # second column
    c2 <- lav_print_estimator(estimator, estimator_args)

    # additional estimator args
    if (!is.null(estimator_args) &&
      length(estimator_args) > 0L) {
      if (estimator == "DLS") {
        c1 <- c(c1, "Estimator DLS value for a")
        c2 <- c(c2, estimator_args$dls_a)
      }
    }

    # penalty terms
    if (!is.null(y$optim$penalty)) {
      nterms <- length(y$optim$penalty)
      for (k in seq_len(nterms)) {
        term <- y$optim$penalty[[k]]
        prefix <- if (nterms > 1L) paste0("Penalty ", k) else "Penalty"
        c1 <- c(c1, paste(prefix, "type"),
          paste(prefix, if (term$n_scaled) "lambda (divided by N)"
                        else "lambda"))
        c2 <- c(c2,
          if (isTRUE(term$user)) paste0(term$type, " (user)")
          else if (term$type %in% c("scad", "mcp", "lsp")) toupper(term$type)
          else if (term$type == "alasso") "Adaptive lasso"
          else if (term$type == "grlasso") "Group lasso"
          else if (term$type == "cappedl1") "Capped L1"
          else lav_print_capitalize(term$type),
          # (refit: the held quantities are held, the others are free)
          if (isTRUE(term$refit)) "(refit)"
          else format(term$lambda, digits = 4L))
        if (!is.null(term$alpha)) {
          c1 <- c(c1, paste(prefix, "alpha"))
          c2 <- c(c2, format(term$alpha, digits = 4L))
        }
        if (!is.null(term$gamma)) {
          c1 <- c(c1, paste(prefix, "gamma"))
          c2 <- c(c2, format(term$gamma, digits = 4L))
        }
        if (!is.null(term$std)) {
          c1 <- c(c1, paste(prefix, "metric"))
          c2 <- c(c2, term$std)
        }
        ncon <- if (is.null(term$ncon)) 0L else term$ncon
        if (term$npar > 0L || ncon == 0L) {
          c1 <- c(c1, if (nterms > 1L) paste(prefix, "number of parameters")
                      else "Number of penalized parameters")
          c2 <- c(c2, term$npar)
        }
        if (!is.null(term$nset)) {
          c1 <- c(c1, if (nterms > 1L) {
            paste(prefix, c("number of sets", "number of sets held"))
          } else {
            c("Number of sets", "Number of sets held")
          })
          c2 <- c(c2, term$nset, term$nset_held)
        }
        if (!is.null(term$nheld) && term$npar > 0L) {
          where <- if (isFALSE(term$target_zero)) "at target" else "at zero"
          c1 <- c(c1, if (nterms > 1L) {
            paste(prefix, "number held", where)
          } else {
            paste("Number of parameters held", where)
          })
          c2 <- c(c2, term$nheld)
        }
        if (ncon > 0L) {
          c1 <- c(c1, if (nterms > 1L) paste(prefix, "number of equalities")
                      else "Number of penalized equalities")
          c2 <- c(c2, ncon)
        }
        if (!is.null(term$nheld_con)) {
          c1 <- c(c1, if (nterms > 1L) {
            paste(prefix, "number of equalities held")
          } else {
            "Number of equalities held"
          })
          c2 <- c(c2, term$nheld_con)
        }
      }
    }

    # shrinkage towards a target
    if (!is.null(y$optim$shrinkage)) {
      shr <- y$optim$shrinkage
      c1 <- c(c1, "Shrinkage target", "Shrinkage intensity (nu)")
      c2 <- c(c2, paste(lav_print_capitalize(shr$target), collapse = " + "),
        paste0(paste(format(round(shr$nu, 2L), nsmall = 0L, trim = TRUE),
                     collapse = " "),
               " (", switch(shr$rule, cv = "CV", analytic = "analytic",
                            fixed = "fixed"), ")"))
      if (length(shr$target) > 1L) {
        c1 <- c(c1, "Shrinkage weights of the targets")
        c2 <- c(c2, paste(vapply(shr$weights, function(w) {
          paste(format(round(w, 3L), nsmall = 3L), collapse = "/")
        }, character(1L)), collapse = " "))
      }
    }

    # correlation structure (full or partial)
    correlation_flag <- y$optim$correlation
    if (!is.null(correlation_flag) && !isFALSE(correlation_flag)) {
      c1 <- c(c1, "Correlation structure")
      c2 <- c(c2, correlation_flag)
    }

    # optimization method + npar
    c1 <- c(c1, "Optimization method", "Number of model parameters")
    c2 <- c(c2, lav_print_optim_method(optim_method), npar)

    # optional output
    if (eq_constraints) {
      c1 <- c(c1, "Number of equality constraints")
      c2 <- c(c2, nrow_ceq_jac)
    }
    if (nrow_cin_jac > 0L) {
      c1 <- c(c1, "Number of inequality constraints")
      c2 <- c(c2, nrow_cin_jac)
    }
    if (nrow_con_jac > 0L) {
      if (con_jac_rank == (nrow_ceq_jac + nrow_cin_jac)) {
        # nothing to do (don't print, as this is redundant information)
      } else {
        c1 <- c(c1, "Row rank of the constraints matrix")
        c2 <- c(c2, con_jac_rank)
      }
    }

    # format
    c1 <- format(c1, width = 40L)
    c2 <- format(c2,
      width = 11L + max(0, (nd - 3L)) * 4L,
      justify = "right"
    )

    # character matrix
    m <- cbind(c1, c2, deparse.level = 0)
    colnames(m) <- rep("", ncol(m))
    rownames(m) <- rep(" ", nrow(m))

    # print
    write.table(m, row.names = TRUE, col.names = FALSE, quote = FALSE)
  }

  # sam header
  if (!is.null(y$sam.header)) {
    cat("\n")
    sam_method <- y$sam.header$sam.method
    sam_local_options <- y$sam.header$sam.local.options
    sam_mm_list <- y$sam.header$sam.mm.list
    sam_mm_estimator <- y$sam.header$sam.mm.estimator
    sam_struc_estimator <- y$sam.header$sam.struc.estimator

    # sam method
    c1 <- c("SAM method")
    c2 <- lav_print_sam_method(sam_method)

    # options
    if (sam_method == "local") {
      c1 <- c(c1, "Mapping matrix M method")
      c2 <- c(c2, toupper(sam_local_options$m_method))
      # TODo: more!
    }

    # number of measurement blocks
    c1 <- c(c1, "Number of measurement blocks")
    c2 <- c(c2, length(sam_mm_list))

    # estimator measurement blocks
    c1 <- c(c1, "Estimator measurement part")
    c2 <- c(c2, lav_print_estimator(sam_mm_estimator))

    # estimator structural part
    c1 <- c(c1, "Estimator structural part")
    c2 <- c(c2, lav_print_estimator(sam_struc_estimator))

    # format
    c1 <- format(c1, width = 40L)
    c2 <- format(c2,
      width = 11L + max(0, (nd - 3L)) * 4L,
      justify = "right"
    )

    # character matrix
    m <- cbind(c1, c2, deparse.level = 0)
    colnames(m) <- rep("", ncol(m))
    rownames(m) <- rep(" ", nrow(m))

    # print
    write.table(m, row.names = TRUE, col.names = FALSE, quote = FALSE)
  }

  # efa/rotation
  if (!is.null(y$rotation)) {
    cat("\n")
    rotation <- y$rotation
    # rotation_args <- y$rotation.args

    # cat("Rotation information:\n\n")
    # container
    c1 <- c2 <- character(0L)

    # rotation method
    c1 <- c(c1, "Rotation method")
    c2 <- c(c2, lav_print_rotation_method(rotation$rotation,
                                          rotation$rotation.args$orthogonal))

    if (rotation$rotation != "none") {
      # method options
      if (rotation$rotation == "geomin") {
        c1 <- c(c1, "Geomin epsilon")
        c2 <- c(c2, rotation$rotation.args$geomin_epsilon)
      } else if (rotation$rotation == "orthomax") {
        c1 <- c(c1, "Orthomax gamma")
        c2 <- c(c2, rotation$rotation.args$orthomax_gamma)
      } else if (rotation$rotation == "cf") {
        c1 <- c(c1, "Crawford-Ferguson gamma")
        c2 <- c(c2, rotation$rotation.args$cf_gamma)
      } else if (rotation$rotation == "oblimin") {
        c1 <- c(c1, "Oblimin gamma")
        c2 <- c(c2, rotation$rotation.args$oblimin_gamma)
      } else if (rotation$rotation == "promax") {
        c1 <- c(c1, "Promax kappa")
        c2 <- c(c2, rotation$rotation.args$promax_kappa)
      } else if (rotation$rotation == "simplimax") {
        c1 <- c(c1, "Simplimax k")
        k <- rotation$rotation.args$simplimax_k
        c2 <- c(c2, if (is.null(k) || k < 1L) "p(m-1)" else k)
      }

      # rotation algorithm
      c1 <- c(c1, "Rotation algorithm (rstarts)")
      tmp <- paste0(
        lav_print_rotation_algorithm(rotation$rotation.args$algorithm),
        " (", rotation$rotation.args$rstarts, ")"
      )
      c2 <- c(c2, tmp)

      # Standardized metric (or not)
      c1 <- c(c1, "Standardized metric")
      if (rotation$rotation.args$std_ov) {
        c2 <- c(c2, "TRUE")
      } else {
        c2 <- c(c2, "FALSE")
      }

      # Row weights
      c1 <- c(c1, "Row weights")
      c2 <- c(c2, lav_print_row_weights(rotation$rotation.args$row_weights))

      # multiple-group agreement rotation (keywords: first letter upper
      # case, the rest lower case; acronyms in upper case)
      if (isTRUE(rotation$mg_agreement)) {
        ra <- rotation$rotation.args
        c1 <- c(c1, "Agreement rotation (weight)")
        c2 <- c(c2, paste0(lav_print_capitalize(ra$mg_agreement_method),
                           " (", format(ra$mg_agreement_weight, digits = 3L),
                           ")"))
        c1 <- c(c1, "Agreement scales / intercepts")
        c2 <- c(c2, paste(lav_print_capitalize(ra$mg_agreement_scales), "/",
                          lav_print_capitalize(ra$mg_agreement_intercepts)))
        c1 <- c(c1, "Scale identification (ref. group)")
        tmp <- lav_print_capitalize(ra$mg_agreement_identification)
        if (!is.null(rotation$reference_group) &&
            (ra$mg_agreement_identification == "reference" ||
             ra$mg_agreement_intercepts == "fixed")) {
          tmp <- paste0(tmp, " (", rotation$reference_group, ")")
        }
        c2 <- c(c2, tmp)
        c1 <- c(c1, "Group weights")
        c2 <- c(c2, lav_print_capitalize(ra$mg_agreement_group_weights))
        if (!is.null(ra$mg_agreement_preset) &&
            ra$mg_agreement_preset != "none") {
          c1 <- c(c1, "Agreement preset")
          c2 <- c(c2, lav_print_acronym(ra$mg_agreement_preset, "mgfr"))
        }
      }
    }

    # format c1/c2
    c1 <- format(c1, width = 33L)
    c2 <- format(c2,
      width = 18L + max(0, (nd - 3L)) * 4L,
      justify = "right"
    )

    # create character matrix
    m <- cbind(c1, c2, deparse.level = 0)
    colnames(m) <- rep("", ncol(m))
    rownames(m) <- rep(" ", nrow(m))

    # print
    write.table(m, row.names = TRUE, col.names = FALSE, quote = FALSE)
  }

  # alignment of a confirmatory model
  if (!is.null(y$alignment)) {
    cat("\n")
    aa <- y$alignment$alignment.args
    c1 <- c("Alignment", "Alignment loss (epsilon)", "Group weights",
            "Scale identification (ref. group)", "Random starts",
            "Standardized metric")
    tmp <- lav_print_capitalize(aa$identification)
    if (!is.null(y$alignment$reference_group)) {
      tmp <- paste0(tmp, " (", y$alignment$reference_group, ")")
    }
    c2 <- c(lav_print_capitalize(y$alignment$alignment),
            paste0(lav_print_capitalize(aa$method), " (", aa$epsilon, ")"),
            lav_print_capitalize(aa$group_weights), tmp,
            as.character(aa$rstarts),
            if (isTRUE(aa$std_ov)) "TRUE" else "FALSE")
    c1 <- format(c1, width = 33L)
    c2 <- format(c2, width = 18L + max(0, (nd - 3L)) * 4L,
                 justify = "right")
    m <- cbind(c1, c2, deparse.level = 0)
    colnames(m) <- rep("", ncol(m))
    rownames(m) <- rep(" ", nrow(m))
    write.table(m, row.names = TRUE, col.names = FALSE, quote = FALSE)
  }

  # data object
  if (!is.null(y$data)) {
    cat("\n")
    lav_data_print_short(y$data, nd = nd)
  }

  # sam local stats: measurement blocks + structural part
  if (!is.null(y$sam)) {
    cat("\n")
    sam_method <- y$sam$sam.method
    sam_mm_table <- y$sam$sam.mm.table
    sam_mm_rel <- y$sam$sam.mm.rel
    sam_struc_fit <- y$sam$sam.struc.fit
    ngroups <- y$sam$ngroups
    nlevels <- y$sam$nlevels
    group_label <- y$sam$group.label
    level_label <- y$sam$level.label
    block_label <- y$sam$block.label

    # measurement
    tmp <- sam_mm_table
    if (sam_method == "global") {
      cat("Summary Information Measurement Part:\n\n")
    } else {
      cat("Summary Information Measurement + Structural:\n\n")
    }
    print(tmp, row.names = rep(" ", nrow(tmp)), nd = nd)
    # a scaled block test was requested (test = ): name it
    if (!is.null(attr(sam_mm_table, "test"))) {
      cat("\n  Scaled test statistic: ",
          paste(attr(sam_mm_table, "test"), collapse = ", "), "\n", sep = "")
    }

    if (sam_method == "local") {
      # reliability information
      c1 <- c2 <- character(0L)
      if (ngroups == 1L && nlevels == 1L) {
        cat("\n")
        cat("  Model-based reliability latent variables:\n\n")
        tmp <- data.frame(as.list(sam_mm_rel[[1]]))
        class(tmp) <- c("lavaan.data.frame", "data.frame")
        print(tmp, row.names = rep(" ", nrow(tmp)), nd = nd)
      } else if (ngroups > 1L && nlevels == 1L) {
        cat("\n")
        cat("  Model-based reliability latent variables (per group):\n")
        for (g in 1:ngroups) {
          cat("\n")
          cat("  Group ", g, " [", group_label[g], "]:\n\n",
            sep = ""
          )
          tmp <- data.frame(as.list(sam_mm_rel[[g]]))
          class(tmp) <- c("lavaan.data.frame", "data.frame")
          print(tmp, row.names = rep(" ", nrow(tmp)), nd = nd)
        }
      } else if (ngroups == 1L && nlevels > 1L) {
        cat("\n")
        cat("  Model-based reliability latent variables (per level):\n")
        for (g in 1:nlevels) {
          cat("\n")
          cat("  Level ", g, " [", level_label[g], "]:\n\n",
            sep = ""
          )
          tmp <- data.frame(as.list(sam_mm_rel[[g]]))
          class(tmp) <- c("lavaan.data.frame", "data.frame")
          print(tmp, row.names = rep(" ", nrow(tmp)), nd = nd)
        }
      } else if (ngroups > 1L && nlevels > 1L) {
        cat("\n")
        cat("  Model-based reliability latent variables (per group/level):\n")
        for (g in seq_along(block_label)) {
          cat("\n")
          cat("  Group/Level ", g, " [", block_label[g], "]:\n\n",
            sep = ""
          )
          tmp <- data.frame(as.list(sam_mm_rel[[g]]))
          class(tmp) <- c("lavaan.data.frame", "data.frame")
          print(tmp, row.names = rep(" ", nrow(tmp)), nd = nd)
        }
      }

      # predicted small-sample attenuation of the latent correlations
      # (blockwise step 1, one factor per measurement block; see
      # lav_sam_attenuation()): only the pairs whose predicted bias is at
      # least 0.05 in absolute value are listed; the full matrices are
      # stored in object@internal$sam_attenuation
      sam_atten <- y$sam$sam_attenuation
      if (!is.null(sam_atten)) {
        lav_sam_attenuation_print(sam_atten, ngroups = ngroups,
                                  group_label = group_label,
                                  threshold = 0.05)
      }

      # engaged lambda truncation: the structural estimates are shrunken
      # (see the lambda1_floor/lambda2_floor entries in ?sam); the full
      # per-coefficient bias approximation is stored in
      # object@internal$sam_trunc$bias
      sam_trunc <- y$sam$sam_trunc
      if (!is.null(sam_trunc)) {
        ls_txt <- paste(sprintf("%.3f",
                                sam_trunc$lambda_star[sam_trunc$engaged]),
                        collapse = " ")
        # the note is proportional (see lav_sam_trunc_bias_se()): if both
        # the approximate shrinkage bias and the exact shift away from the
        # estimates of the classic rule are at most half a standard error,
        # the truncation is of little practical consequence -> a single
        # line; only if they are larger, the consequences are spelled out;
        # the details (per coefficient) are stored in
        # object@internal$sam_trunc ($bias, $move)
        is_minor <- function(v_se) {
          !is.null(v_se) && is.finite(v_se) && v_se <= 0.5
        }
        is_known <- function(v_se) {
          !is.null(v_se) && is.finite(v_se)
        }
        minor_flag <- is_minor(sam_trunc$bias_se_max) &&
          is_minor(sam_trunc$move_se_max)
        known_flag <- is_known(sam_trunc$bias_se_max) ||
          is_known(sam_trunc$move_se_max)
        cat("\n")
        cat("  Note: the lambda truncation engaged (lambda.star = ",
            ls_txt, ")\n", sep = "")
        if (!minor_flag && known_flag) {
          cat("  The structural estimates may be biased (typically",
              "attenuated), and large\n")
          cat("  coefficients may have undercovering confidence",
              "intervals (see ?sam).\n")
          bias_max <- sam_trunc$bias_max
          if (is.null(bias_max) && !is.null(sam_trunc$bias)) {
            # summary object without the bias_max entry
            bias_max <- max(abs(sam_trunc$bias))
          }
          if (!is.null(bias_max) && is.finite(bias_max)) {
            bias_txt <- if (bias_max < 5e-4) {
              "< 0.001"
            } else {
              sprintf("%.3f", bias_max)
            }
            if (is_known(sam_trunc$bias_se_max)) {
              bias_txt <- paste0(bias_txt, sprintf(" (at most %.2f SE)",
                                                   sam_trunc$bias_se_max))
            }
            cat("    max. approximate shrinkage bias  : ", bias_txt, "\n",
                sep = "")
          }
          # shift away from the estimates of the classic truncation rule
          # (local options lambda1_floor/lambda2_floor = "classic")
          move_max <- sam_trunc$move_max
          if (!is.null(move_max) && is.finite(move_max)) {
            move_txt <- if (move_max < 5e-4) {
              "< 0.001"
            } else {
              sprintf("%.3f", move_max)
            }
            if (is_known(sam_trunc$move_se_max)) {
              move_txt <- paste0(move_txt, sprintf(" (at most %.2f SE)",
                                                   sam_trunc$move_se_max))
            }
            cat("    max. shift from \"classic\" floors : ", move_txt, "\n",
                sep = "")
          }
        }
        # information.meat.hc requested but not applied (see
        # lav_sam_step2_se()): the local standard errors are already
        # conservative under an engaged truncation
        if (isTRUE(sam_trunc$hc_gated)) {
          cat("  (information_meat_hc = \"", sam_trunc$hc_requested,
              "\" was not applied: HC0 was used; see ?sam)\n", sep = "")
        }
      }

      # skipped if fit.measures were requested: the (structural) test
      # statistics and fit measures are printed in full further below
      if (!is.null(sam_struc_fit)) {
        cat("\n")
        cat("  Summary Information Structural part:\n\n")
        tmp <- data.frame(as.list(sam_struc_fit))
        class(tmp) <- c("lavaan.data.frame", "data.frame")
        print(tmp, row.names = rep(" ", nrow(tmp)), nd = nd)
      }
    }
  }

  # test statistics
  if (!is.null(y$test)) {
    # optional header (eg for local sam objects, where the model test and
    # the fit measures concern the structural part only)
    if (!is.null(attr(y$test, "header"))) {
      cat("\n", attr(y$test, "header"), "\n", sep = "")
    }
    cat("\n")
    lav_test_print(y$test, nd = nd)
    # shrinkage: the standard test statistic (and its scaled versions) is
    # too large at the shrunken estimates
    if (!is.null(y$optim$shrinkage) && is.list(y$test) &&
        length(y$test) > 0L && !identical(y$test[[1]]$test, "none")) {
      test_names <- unname(vapply(y$test, function(x) {
        as.character(x$test)[1]
      }, character(1L)))
      cat("\n")
      if (any(grepl("^browne", test_names))) {
        cat(gettext(
          "Note: the (first) test statistic is too large if shrinkage is\n      used; Browne's residual-based test is not affected"), "\n")
      } else {
        cat(gettext(
          "Note: the test statistic is too large if shrinkage is used"),
          "\n")
      }
    }
  }

  # extra fit measures (if present)
  if (!is.null(y$fit)) {
    add_h0 <- FALSE
    if (!is.null(attr(y$fit, "add.h0"))) {
      add_h0 <- isTRUE(attr(y$fit, "add.h0"))
    }
    lav_fitmeasures_print(y$fit, nd = nd, add_h0 = add_h0)
  }

  # level-specific fit measures (multilevel only, if present)
  if (!is.null(y$fit.by.level)) {
    lav_fit_by_level_print(y$fit.by.level, nd = nd)
  }

  # efa output
  if (!is.null(y$efa)) {
    # get cutoff, if it is stored as an attribute
    ct <- attr(y, "cutoff")
    if (!is.null(ct) && is.numeric(ct)) {
      cutoff <- ct
    } else {
      cutoff <- 0.3
    }
    # get dot.cutoff, if it is stored as an attribute
    dc <- attr(y, "dot.cutoff")
    if (!is.null(dc) && is.numeric(dc)) {
      dot_cutoff <- dc
    } else {
      dot_cutoff <- 0.1
    }
    # get alpha.level, if it is stored as an attribute
    al <- attr(y, "alpha.level")
    if (!is.null(al) && is.numeric(al)) {
      alpha_level <- al
    } else {
      alpha_level <- 0.01
    }

    for (b in seq_len(y$efa$nblocks)) {
      if (length(y$efa$block.label) > 0L) {
        cat("\n\n")
        cat(y$efa$block.label[[b]], ":\n\n", sep = "")
      }
      if (!is.null(y$efa$lambda[[b]])) {
        cat("\n")
        if (!is.null(y$efa$lambda.se[[b]]) && alpha_level > 0) {
          cat("Standardized loadings: (* = significant at ",
            round(alpha_level * 100),
            "% level)\n\n",
            sep = ""
          )
        } else {
          cat("Standardized loadings:\n\n")
        }
        mm_lambda <- unclass(y$efa$lambda[[b]])
        mm_theta <- unname(unclass(y$efa$theta[[b]]))
        lav_print_loadings(mm_lambda,
          nd = nd, cutoff = cutoff,
          dot_cutoff = dot_cutoff,
          alpha_level = alpha_level,
          resvar = mm_theta, # diag elements only
          x_se = y$efa$lambda.se[[b]]
        )
      }

      if (!is.null(y$efa$sumsq_table[[b]])) {
        cat("\n")
        print(y$efa$sumsq_table[[b]], nd = nd)
      }

      # factor correlations:
      if (!y$efa$orthogonal && !is.null(y$efa$psi[[b]]) &&
        ncol(y$efa$psi[[b]]) > 1L) {
        cat("\n")
        if (!is.null(y$efa$psi.se[[b]]) && alpha_level > 0) {
          cat("Factor correlations: (* = significant at ",
            round(alpha_level * 100),
            "% level)\n\n",
            sep = ""
          )
        } else {
          cat("Factor correlations:\n\n")
        }
        lav_print_psi(y$efa$psi[[b]],
          nd = nd,
          alpha_level = alpha_level,
          x_se = y$efa$psi.se[[b]]
        )
      }

      # factor score determinacy (for regression scores only!)
      if (!is.null(y$efa$fs_determinacy[[b]])) {
        cat("
Correlation regression factor scores and factors (determinacy):\n\n")
        print(y$efa$fs_determinacy[[b]], nd = nd)
        cat("
R2 regression factor scores (= squared correlations):\n\n")
        tmp <- y$efa$fs_determinacy[[b]]
        tmp2 <- tmp * tmp
        class(tmp2) <- c("lavaan.vector", "numeric")
        print(tmp2, nd = nd)
      }

      # lambda_structure
      if (!is.null(y$efa$lambda_structure[[b]])) {
        cat("\n")
        cat("Standardized structure (= LAMBDA %*% PSI):\n\n")
        print(y$efa$lambda_structure[[b]], nd = nd)
      }

      # standard errors lambda
      if (!is.null(y$efa$theta.se[[b]])) { # we check for theta.se
        # as lambda.se is needed for '*'
        cat("\n")
        cat("Standard errors standardized loadings:\n\n")
        print(y$efa$lambda.se[[b]], nd = nd)
      }

      # z-statistics lambda
      if (!is.null(y$efa$lambda.zstat[[b]])) {
        cat("\n")
        cat("Z-statistics standardized loadings:\n\n")
        print(y$efa$lambda.zstat[[b]], nd = nd)
      }

      # pvalues lambda
      if (!is.null(y$efa$lambda.pvalue[[b]])) {
        cat("\n")
        cat("P-values standardized loadings:\n\n")
        print(y$efa$lambda.pvalue[[b]], nd = nd)
      }

      # standard errors theta
      if (!is.null(y$efa$theta.se[[b]])) {
        cat("\n")
        cat("Standard errors unique variances:\n\n")
        print(y$efa$theta.se[[b]], nd = nd)
      }

      # z-statistics theta
      if (!is.null(y$efa$theta.zstat[[b]])) {
        cat("\n")
        cat("Z-statistics unique variances:\n\n")
        print(y$efa$theta.zstat[[b]], nd = nd)
      }

      # pvalues theta
      if (!is.null(y$efa$theta.pvalue[[b]])) {
        cat("\n")
        cat("P-values unique variances:\n\n")
        print(y$efa$theta.pvalue[[b]], nd = nd)
      }

      # standard errors psi
      if (!is.null(y$efa$theta.se[[b]])) { # we check for theta.se
        # as psi.se is needed for '*'
        cat("\n")
        cat("Standard errors factor correlations:\n\n")
        print(y$efa$psi.se[[b]], nd = nd)
      }

      # z-statistics psi
      if (!is.null(y$efa$psi.zstat[[b]])) {
        cat("\n")
        cat("Z-statistics factor correlations:\n\n")
        print(y$efa$psi.zstat[[b]], nd = nd)
      }

      # pvalues psi
      if (!is.null(y$efa$psi.pvalue[[b]])) {
        cat("\n")
        cat("P-values factor correlations:\n\n")
        print(y$efa$psi.pvalue[[b]], nd = nd)
      }
    } # blocks
    cat("\n")
  } # efa

  # residuals (printed in the lavResiduals(output = "text") style), after the
  # fit measures and just before the parameter table
  if (!is.null(y$residuals)) {
    res_text <- attr(y$residuals, "text")
    if (!is.null(res_text)) {
      lav_residuals_summary_print(res_text, nd = nd)
    }
  }

  # parameter table
  if (!is.null(y$pe) && is.null(y$efa)) {
    pe <- y$pe
    class(pe) <- c(
      "lavaan.parameterEstimates", "lavaan.data.frame",
      "data.frame"
    )
    print(pe, nd = nd)

    # note for nonlinear defined (:=) parameters under the delta method
    if (isTRUE(attr(pe, "delta.note"))) {
      lav_msg_note(gettext(
        "Standard errors and confidence intervals of the (nonlinear) defined
         (:=) parameters are based on the first-order delta method; for
         strongly nonlinear definitions, se_def = \"mc\" (Monte Carlo) or
         se = \"bootstrap\" may be more accurate."))
    }
  }

  # modification indices
  if (!is.null(y$mi)) {
    cat("Modification Indices:\n\n")
    mi <- y$mi
    rownames(mi) <- NULL
    print(mi, nd = nd)
  }

  invisible(y)
}

# helper function to print the loading matrix, masking small loadings
lav_print_loadings <- function(x, nd = 3L, cutoff = 0.3, dot_cutoff = 0.1,
                               alpha_level = 0.01, resvar = NULL, x_se = NULL) {
  # unclass
  y <- unclass(x)

  # round, and create a character matrix
  y <- format(round(y, nd), width = 3L + nd, justify = "right")

  # right-align column names
  colnames(y) <- format(colnames(y), width = 3L + nd, justify = "right")

  # create dot/empty string
  dot_string <- format(".", width = 3L + nd, justify = "right")
  empty_string <- format(" ", width = 3L + nd)

  # print a 'dot' if dot.cutoff < |loading| < cutoff
  if (dot_cutoff < cutoff) {
    y[abs(x) < cutoff & abs(x) > dot_cutoff] <- dot_string
  }

  # print nothing if |loading| < dot.cutoff
  y[abs(x) < min(dot_cutoff, cutoff)] <- empty_string

  # add 'star' for significant loadings (if provided) using alpha = 0.01
  if (!is.null(x_se) && !any(is.na(x_se))) {
    col_names <- colnames(y)
    row_names <- rownames(y)
    x_se[x_se < sqrt(.Machine$double.eps)] <- 1 # to avoid NA
    zstat <- x / x_se
    z_cutoff <- qnorm(1 - (alpha_level / 2))
    zstat_string <- ifelse(abs(zstat) > z_cutoff, "*", " ")
    y <- matrix(paste(y, zstat_string, sep = ""), nrow(y), ncol(y))
    colnames(y) <- col_names
    rownames(y) <- row_names
  }

  # add resvar
  if (!is.null(resvar)) {
    names_1 <- colnames(y)
    y <- cbind(y, format(round(cbind(resvar, 1 - resvar), nd),
      width = 12L + nd, justify = "right"
    ))
    resvar_names <- format(c("unique.var", "communalities"),
      width = 12L + nd, justify = "right"
    )
    colnames(y) <- c(names_1, resvar_names)
  }

  # print
  print(y, quote = FALSE)
}

# helper function to print the psi matrix, showing signif stars
lav_print_psi <- function(x, nd = 3L, alpha_level = 0.01, x_se = NULL) {
  # unclass
  y <- unclass(x)

  # round, and create a character matrix
  y <- format(round(y, nd), width = 3L + nd, justify = "right")

  # right-align column names
  colnames(y) <- format(colnames(y), width = 3L + nd, justify = "right")

  # add 'star' for significant loadings (if provided) using alpha = 0.01
  if (!is.null(x_se) && !any(is.na(x_se))) {
    col_names <- colnames(y)
    row_names <- rownames(y)
    x_se[x_se < sqrt(.Machine$double.eps)] <- 1 # to avoid NA
    zstat <- x / x_se
    z_cutoff <- qnorm(1 - (alpha_level / 2))
    zstat_string <- ifelse(abs(zstat) > z_cutoff, "*", " ")
    y <- matrix(paste(y, zstat_string, sep = ""), nrow(y), ncol(y))
    colnames(y) <- col_names
    rownames(y) <- row_names
  }

  # remove upper part
  ll <- upper.tri(x, diag = FALSE)
  y[ll] <- ""

  # print
  print(y, quote = FALSE)
}

# keywords in the summary header: acronyms (ML, GPA, MGFR, ...) in upper
# case; words (Pairwise, Equal, None, ...) with the first letter in upper
# case and the rest in lower case (only TRUE and FALSE are printed in
# capitals)
lav_print_capitalize <- function(x = NULL) {
  if (is.null(x) || length(x) == 0L) {
    return("")
  }
  x <- tolower(as.character(x))
  paste0(toupper(substring(x, 1L, 1L)), substring(x, 2L))
}

# a keyword that is an acronym when it is one of 'acronyms' (upper case),
# and a word otherwise
lav_print_acronym <- function(x = NULL, acronyms = character(0L)) {
  if (is.null(x) || length(x) == 0L) {
    return("")
  }
  if (tolower(x) %in% tolower(acronyms)) {
    return(toupper(x))
  }
  lav_print_capitalize(x)
}

# the estimator (an acronym, except catML and none)
lav_print_estimator <- function(estimator = NULL, estimator_args = NULL) {
  if (is.null(estimator) || length(estimator) == 0L) {
    return("")
  }
  est <- toupper(estimator)
  if (est == "DLS" && !is.null(estimator_args$dls_gamma_nt)) {
    dls_first_letter <- substr(estimator_args$dls_gamma_nt, 1L, 1L)
    est <- paste0("DLS-", toupper(dls_first_letter))
  } else if (est == "CATML") {
    est <- "catML"
  } else if (est == "NONE") {
    est <- "None"
  }
  # reduced-bias M-estimation: show IRBM / ERBM (estimator is ML internally)
  if (!is.null(estimator_args$rbm_method)) {
    est <- switch(estimator_args$rbm_method,
      implicit = "IRB-ML",
      explicit = "ERB-ML",
      none = "ML",
      "RBM"
    )
  }
  est
}

# the optimization method (NLMINB, GN, EM, BFGS, L-BFGS-B are acronyms or
# function names; noniterative estimators do not optimize)
lav_print_optim_method <- function(x = NULL) {
  if (is.null(x) || length(x) == 0L) {
    return("")
  }
  switch(tolower(x),
    noniter = "Noniter",
    none = "None",
    l.bfgs.b = "L-BFGS-B",
    toupper(x)
  )
}

# the sam method: local/global are words, fsr/cfsr acronyms
lav_print_sam_method <- function(x = NULL) {
  lav_print_acronym(x, c("fsr", "cfsr"))
}

# the rotation method + orthogonal/oblique: the names of the criteria are
# words (Geomin, Varimax, Target, ...) or names (Crawford-Ferguson,
# McCammon, Bentler), except CF and PST
lav_print_rotation_method <- function(rotation = NULL, orthogonal = FALSE) {
  if (is.null(rotation) || length(rotation) == 0L) {
    return("")
  }
  x <- tolower(rotation)
  if (x == "none") {
    return("None")
  }
  if (x %in% c("cf", "pst")) {
    name <- toupper(x)
  } else if (startsWith(x, "cf-")) {
    name <- paste0("CF-", substring(x, 4L))
  } else if (x == "crawford-ferguson") {
    name <- "Crawford-Ferguson"
  } else if (x == "mccammon") {
    name <- "McCammon"
  } else {
    name <- lav_print_capitalize(x)
  }
  paste(name, if (isTRUE(orthogonal)) "orthogonal" else "oblique")
}

# the rotation algorithm: GPA is an acronym, pairwise/promax are words
lav_print_rotation_algorithm <- function(x = NULL) {
  lav_print_acronym(x, "gpa")
}

# the row_weights keyword of the rotation
lav_print_row_weights <- function(x = NULL) {
  if (is.null(x) || length(x) == 0L) {
    return("")
  }
  if (tolower(x) %in% c("cureton.mulaik", "cureton-mulaik", "cm")) {
    return("Cureton-Mulaik")
  }
  lav_print_capitalize(x)
}
