# ---------------------lav_parse_options ------------------------------------- #
# function to configurate settings which conduct the parser function           #
# can be used to add operators, modifiers and grouping classes                 #
# the function returns the status of the parser config                         #
# ---------------------------------------------------------------------------- #
lav_parse_options <- function(
    pkgname   = NULL, # must be given if any of the following arguments not NULL
    operators = NULL, # char vector
    modifiers = NULL, # data.frame(mod = ., side = ., expect = .)
    groupings  = NULL # char vector
) {
  stopifnot(is.null(pkgname) || (is.character(pkgname) && pkgname != "lavaan"))
  stopifnot(is.null(operators) ||
    (is.character(operators) && !is.null(pkgname)))
  stopifnot(is.null(modifiers) ||
    (is.data.frame(modifiers) && !is.null(pkgname)))
  stopifnot(is.null(groupings) ||
    (is.character(groupings) && !is.null(pkgname)))
  config <- get0("mdl_config", lavaan_cache_env)
  if (is.null(config)) {
    ops = data.frame(
      # ("=p=": a penalized equality, see lav_penalty.R)
      op = c("=p=", "=~", "<~", "~*~", "~~", "~", "|~", "==",
      "<=", ">=", "<", ">", ":=", ":", "|", "%", ":~"),
      pkg = "lavaan"
    )
    mods = data.frame(
      mod = c("efa", "fixed", "label", "start",
      "lower", "upper", "rv", "equal", "pen"),
      side = c("l", "r", "r", "r",
        "r", "r", "r", "r", "r"),
      # pen(): the arguments are kept as text (see lav_penalty.R)
      expect = c("char", "num", "char", "num",
        "num", "num", "char", "char", "raw"),
      pkg = "lavaan"
    )
    groups = data.frame(
      group = c("group", "level", "class", "block"),
      pkg = "lavaan"
    )
    config <- list(operators = ops,
      modifiers = mods, groupings = groups)
    assign("mdl_config", config, envir = lavaan_cache_env)
  }
  if (is.null(pkgname)) return(config)
  if (!exists("ops", environment())) {
    ops    <- config$operators
    mods   <- config$modifiers
    groups <- config$groupings
  }
  # remove existing values
  ops <- ops[ops$pkg != pkgname, ]
  mods <- mods[mods$pkg != pkgname, ]
  groups <- groups[groups$pkg != pkgname, ]
  # add supplied values
  if (!is.null(operators)) {
    if (any(!grepl("^%.+%$", operators))) {
      lav_msg_stop(gettext("Operators must have the format '%.+%'."))
    }
    if (any(operators %in% ops$op)) {
      lav_msg_stop(gettext("Some operators already defined."))
    }
    ops <- rbind(ops,
    data.frame(
      op = operators,
      pkg = pkgname
    ))
  }
  if (!is.null(modifiers)) {
    if (is.null(modifiers$mod)) {
      lav_msg_stop(gettext("Modifiers must have a column 'mod'."))
    }
    if (any(!grepl("^[a-z_]+$", modifiers$mod))) {
      lav_msg_stop(gettext("Modifiers$mod must have the format '[a-z_]+'."))
    }
    if (is.null(modifiers$side)) {
      lav_msg_stop(gettext("Modifiers must have a column 'side'."))
    }
    if (any(!grepl("^l$|^r$", modifiers$side))) {
      lav_msg_stop(gettext("Modifiers$side must contain 'l' or 'r'."))
    }
    if (is.null(modifiers$expect)) {
      lav_msg_stop(gettext("Modifiers must have a column 'expect'."))
    }
    if (any(!grepl("^char$|^num$|^raw$", modifiers$expect))) {
      lav_msg_stop(gettext(
        "Modifiers$expect must contain 'char', 'num' or 'raw'."))
    }
    forbidden <- c("lhs", "op", "rhs", "block")
    if (any(modifiers %in% forbidden)) {
      lav_msg_stop(gettextf("Modifiers cannot be %s.",
                    lav_msg_view(forbidden, "or")))
    }
    if (any(modifiers %in% mods$mod)) {
      lav_msg_stop(gettext("Some modifiers already defined."))
    }
    mods <- rbind(mods,
    data.frame(
      mod = modifiers$mod,
      side = modifiers$side,
      expect = modifiers$expect,
      pkg = pkgname
    ))
  }
  if (!is.null(groupings)) {
    if (any(!grepl("^[a-z_]+$", groupings))) {
      lav_msg_stop(gettext("groupings must have the format '[a-z_]+'."))
    }
    if (any(groupings %in% groups$group)) {
      lav_msg_stop(gettext("Some groupings already defined."))
    }
    groups <- rbind(groups,
    data.frame(
      group = groupings,
      pkg = pkgname
    ))
  }
  config <- list(operators = ops,
    modifiers = mods, groupings = groups)
  assign("mdl_config", config, envir = lavaan_cache_env)
  config
}

# ------------------------ lav_parse_tokens_open ----------------------------- #
# function to split the model source in tokens.
# Returns a list with tokens with their attributes
#   elem_pos  : position in source
#   elem_type : type of token (cf. definition of types
#               in lav_parse_model_string)
#   elem_text : the text of the token
#   elem_formule.number : sequence number of the 'logical'
#                         formula where the token occurs
# the function returns the stored tokens in a list
# ---------------------------------------------------------------------------- #
lav_parse_tokens_open <- function(modelsrc, types) {
  nmax <- nchar(modelsrc)
  elem_pos <- vector("integer", nmax)
  elem_type <- elem_pos
  elem_text <- vector("character", nmax)
  elem_i <- 1L
  modelsrcw <- paste0(modelsrc, "\n") # working model, must end
                                      # with a newline for tests via regexpr
  # 'smart' quotes (word processors, web pages) are plain quotes; they are
  # folded BEFORE the string literals are located, so that they open and
  # close a string; single and double quotes are interchangeable
  modelsrcw <- gsub("[\u201c\u201d]", "\"", modelsrcw)
  modelsrcw <- gsub("[\u2018\u2019]", "'", modelsrcw)
  stringliterals <- gregexpr("\"[^\"]*?[\"\n]|'[^']*?['\n]",
                             modelsrcw)[[1L]]
  if (stringliterals[1L] > -1L) {
    stringliteral_lengths <- attr(stringliterals, "match.length")
    for (i in seq_along(stringliterals)) {
      pfpos <- stringliterals[i]
      pflen <- stringliteral_lengths[i]
      substr(modelsrcw, pfpos + 1L, pfpos + pflen - 2L) <-
        strrep(" ", pflen - 2L)
      elem_pos[elem_i] <- pfpos
      elem_text[elem_i] <- substr(modelsrc, pfpos + 1L, pfpos + pflen - 2L)
      elem_type[elem_i] <- types$stringliteral
      elem_i <- elem_i + 1L
    }
  }
  comments <- gregexpr("[#!].*?\n", modelsrcw)[[1L]]
  if (comments[1] > -1L) {
    comment_lengths <- attr(comments, "match.length")
    for (i in seq_along(comments)) {
      substr(modelsrcw, comments[i], comments[i] + comment_lengths[i] - 1L) <-
        strrep(" ", comment_lengths[i] - 1L)
      # check for stringliterals in comment
      str_in_comment <- (elem_pos > comments[i] &
                           elem_pos < comments[i] + comment_lengths[i])
      if (any(str_in_comment)) {
        elem_type[str_in_comment] <- 0
      }
    }
  }
  # whitespace look-alikes (tab, CR, vertical tab, form feed, no-break
  # space, figure/narrow/ideographic space, zero-width space, byte-order
  # mark) are blanks
  modelsrcw <- gsub("[\t\r\u000b\f\u00a0\u2007\u202f\u3000\u200b\ufeff]",
                    " ", modelsrcw)
  # operator look-alikes (full-width forms, small tilde, tilde operator,
  # minus sign, en dash) are the ASCII operator; the string literals and
  # the comments are blanked out already, so their content is not touched
  modelsrcw <- lav_parse_fold_confusables(modelsrcw)
  # a newline or a ';' ends a statement; the text keeps track of which one,
  # because a statement never continues across a ';'
  newlines <- gregexpr("[;\n]", modelsrcw)[[1L]]
  if (newlines[1L] > -1L) {
    for (i in seq_along(newlines)) {
      pfpos <- newlines[i]
      elem_text[elem_i] <- substr(modelsrcw, pfpos, pfpos)
      substr(modelsrcw, pfpos, pfpos) <- "\n"
      elem_pos[elem_i] <- pfpos
      elem_type[elem_i] <- types$newline
      elem_i <- elem_i + 1L
    }
  }
  # --------------------- handling spaces in operators ----------------------- #
  config <- lav_parse_options()
  for (opr in config$operators$op[nchar(config$operators$op) == 2L]) {
    oprre <- paste0("([^=~%])[", substr(opr, 1L, 1L), "]( +)[",
                                            substr(opr, 2L, 2L), "]([^=~%])")
    if (grepl(oprre, modelsrcw)) {
      # up to 0.7-2 the operator was glued together with a warning
      waar <- regexpr(oprre, modelsrcw)[1] + 1L
      tl <- lav_parse_txtloc(modelsrc, waar)
      lav_msg_stop(gettextf("the operator '%s' can not contain spaces", opr),
                   tl[1L],
                   footer = tl[2L]
      )
    }
  }
  # -------------------------------------------------------------------------- #
  lavopsre <- paste(
    gsub("\t", "\\\\", gsub("([.|()[{^$*+?])", "\t\\1",
             config$operators$op)), collapse = "|")
  lavops <- gregexpr(lavopsre, modelsrcw)[[1]]
  if (lavops[1L] > -1L) {
    lavop_lengths <- attr(lavops, "match.length")
    for (i in seq_along(lavops)) {
      pfpos <- lavops[i]
      pflen <- lavop_lengths[i]
      elem_pos[elem_i] <- pfpos
      elem_text[elem_i] <- substr(modelsrcw, pfpos, pfpos + pflen - 1L)
      # '<=' and '>=' are synonyms of '<' and '>' (the constraints are
      # non-strict anyway); the parameter table keeps the canonical form
      if (elem_text[elem_i] == "<=") {
        elem_text[elem_i] <- "<"
      } else if (elem_text[elem_i] == ">=") {
        elem_text[elem_i] <- ">"
      }
      elem_type[elem_i] <- types$lavaanoperator
      substr(modelsrcw, pfpos, pfpos + pflen - 1L) <- strrep(" ", pflen)
      elem_i <- elem_i + 1L
    }
  }
  lavpp <- gregexpr("++", modelsrcw, fixed = TRUE)[[1]] # ++
  if (lavpp[1L] > -1L) {
    for (i in seq_along(lavpp)) {
      pfpos <- lavpp[i]
      pflen <- 2L
      elem_pos[elem_i] <- pfpos
      elem_text[elem_i] <- "++"
      elem_type[elem_i] <- types$symbol
      substr(modelsrcw, pfpos, pfpos + pflen - 1L) <- strrep(" ", pflen)
      elem_i <- elem_i + 1L
    }
  }
  # a lone '=' (the operators '==', '=~', ':=' are gone by now) is only
  # valid for a named argument inside a call (pnorm(a, log.p = TRUE))
  # '[' and ']' delimit an index (x[t in 1:4], x[t-1]; lav_syntax_index.R)
  symbols <- gregexpr("[][,()/*?^=]", modelsrcw)[[1L]] # f1=~x2 + 0.5 ? x3
  symbols1 <- gregexpr("[-+][^.0-9]", modelsrcw)[[1L]] # f1=~x2+x3
  symbols2 <- gregexpr("[._0-9a-df-zA-DF-Z)] *[-+][.0-9]", modelsrcw)[[1L]]
                                                  # f1=~x2+2*x3, len-2 !
  symbols3 <- gregexpr("[^.0-9][eE] *[-+][.0-9]", modelsrcw)[[1L]]
                                                  # f1=~xe+2*x3, len-2 !
  if (symbols1[1L] > -1L) {
    if (symbols[1L] == -1L) {
      symbols <- symbols1
    } else {
      symbols <- c(symbols, symbols1)
    }
  }
  if (symbols2[1L] > -1L) {
    symbols2_lengths <- attr(symbols2, "match.length")
    symbols2 <- symbols2 + symbols2_lengths - 2L
    if (symbols[1L] == -1L) {
      symbols <- symbols2
    } else {
      symbols <- c(symbols, symbols2)
    }
  }
  if (symbols3[1L] > -1L) {
    symbols3_lengths <- attr(symbols3, "match.length")
    symbols3 <- symbols3 + symbols3_lengths - 2L
    if (symbols[1L] == -1L) {
      symbols <- symbols3
    } else {
      symbols <- c(symbols, symbols3)
    }
  }
  if (symbols[1L] > -1L) {
    for (i in seq_along(symbols)) {
      pfpos <- symbols[i]
      elem_pos[elem_i] <- pfpos
      elem_text[elem_i] <- substr(modelsrcw, pfpos, pfpos) # folded (ASCII)
      substr(modelsrcw, pfpos, pfpos) <- " "
      elem_type[elem_i] <- types$symbol
      elem_i <- elem_i + 1L
    }
  }

  # a numeric literal, or (signed) Inf (eg lower(-Inf)); Inf must not be
  # the start of an identifier (Infl)
  numliterals <- gregexpr(
    paste0("([ \n][-+][.0-9]|[ \n]\\.[0-9]|[ \n][0-9])[-+\\.0-9eE]*",
           "|[ \n][-+]?Inf(?![_.[:alnum:]])"),
    paste0(" ", modelsrcw), perl = TRUE
  )[[1]]
  if (numliterals[1L] > -1L) {
    numliteral_lengths <- attr(numliterals, "match.length") - 1L
    for (i in seq_along(numliterals)) {
      pfpos <- numliterals[i]
      pflen <- numliteral_lengths[i]
      elem_pos[elem_i] <- pfpos
      elem_text[elem_i] <- substr(modelsrcw, pfpos, pfpos + pflen - 1L)
      substr(modelsrcw, pfpos, pfpos + pflen - 1L) <- strrep(" ", pflen)
      elem_type[elem_i] <- types$numliteral
      elem_i <- elem_i + 1L
    }
  }
  identifiers <- gregexpr("[ \n][_.[:alpha:]][_.[:alnum:]]*",
                          paste0(" ", modelsrcw)
  )[[1]]
  if (identifiers[1L] > -1L) {
    identifier_lengths <- attr(identifiers, "match.length") - 1L
    for (i in seq_along(identifiers)) {
      pfpos <- identifiers[i]
      pflen <- identifier_lengths[i]
      substr(modelsrcw, pfpos, pfpos + pflen - 1L) <- strrep(" ", pflen)
      elem_pos[elem_i] <- pfpos
      elem_text[elem_i] <- substr(modelsrc, pfpos, pfpos + pflen - 1L)
      elem_type[elem_i] <- types$identifier
      elem_i <- elem_i + 1L
    }
  }
  # check for uninterpreted chars
  wrong <- regexpr("[^\"'\n ]", modelsrcw) # the quotes of the strings remain
  if (wrong != -1L) {
    tl <- lav_parse_txtloc(modelsrc, wrong)
    lav_msg_stop(gettext("unexpected character"),
                 tl[1L],
                 footer = tl[2L]
    )
  }
  # remove unused elements from vectors
  elements <- which(elem_type > 0L)
  elem_pos <- elem_pos[elements]
  elem_type <- elem_type[elements]
  elem_text <- elem_text[elements]
  # order tokens
  token_order <- order(elem_pos)
  elem_pos <- elem_pos[token_order]
  elem_type <- elem_type[token_order]
  elem_text <- elem_text[token_order]

  # a number immediately followed by an identifier (1f, 2x1) is an invalid
  # name, not a number and a name (the 1 was silently dropped before)
  ntok <- length(elem_pos)
  if (ntok > 1L) {
    bad <- which(elem_type[-ntok] == types$numliteral &
                 elem_type[-1L] == types$identifier &
                 elem_pos[-1L] == elem_pos[-ntok] + nchar(elem_text[-ntok]))
    if (length(bad) > 0L) {
      tl <- lav_parse_txtloc(modelsrc, elem_pos[bad[1L]])
      lav_msg_stop(gettext("identifier can not start with a digit"),
                   tl[1L],
                   footer = tl[2L]
      )
    }
  }

  # two names (or a name and a number) with only spaces in between: a name
  # that contains spaces must be quoted ("my var"); up to 0.7-2 the parts
  # were glued together, with a deprecation warning
  # (not inside an index: x[t in 1:4])
  in_index <- cumsum(elem_type == types$symbol & elem_text == "[") -
    cumsum(elem_type == types$symbol & elem_text == "]") > 0L
  for (elem_i in seq_len(length(elem_pos) - 1L) + 1L) {
    if (in_index[elem_i]) next
    if (any(elem_type[elem_i] == c(types$identifier, types$numliteral)) &&
        elem_type[elem_i - 1L] == types$identifier) {
      tl <- lav_parse_txtloc(modelsrc, elem_pos[elem_i])
      lav_msg_stop(
        gettextf(
          "unexpected '%1$s' after '%2$s': a name that contains spaces must
           be quoted (\"%2$s %1$s\"), and two terms must be separated by an
           operator",
          elem_text[elem_i], elem_text[elem_i - 1L]),
        tl[1L],
        footer = tl[2L]
      )
    }
  }

  list_before_numbering <-  list(
    elem_pos = elem_pos, elem_type = elem_type,
    elem_text = elem_text
  )

  lav_parse_formula_numbers(list_before_numbering, types)
}


# ------------------------ lav_parse_formula_numbers ------------------------- #
# help function to add formula numbers to tokens
#
# a line break ends a statement, unless the statement continues: it does
# when the last token before the break is a binary operator (+ - * / ^),
# the series operator ++, a formula, constraint or definition operator, a
# ',' or a '(' (or '?'), or when the first token after the break is '+',
# '++', '*', ')' or a formula, constraint or definition operator. A ';'
# always ends a statement. The same rule applies to every kind of
# statement.
# ---------------------------------------------------------------------------- #
lav_parse_formula_numbers <- function(list_before_numbering, types) {
  elem_pos <- list_before_numbering$elem_pos
  elem_type <- list_before_numbering$elem_type
  elem_text <- list_before_numbering$elem_text
  n <- length(elem_type)
  config <- lav_parse_options()
  lavops <- setdiff(config$operators$op, ":") # not the block operator
  cont_after <- c("+", "++", "-", "*", "/", "^", "?", ",", "(", lavops)
  cont_before <- c("+", "++", "*", ")", lavops)
  op_types <- c(types$symbol, types$lavaanoperator)
  is_nl <- elem_type == types$newline
  is_hard <- is_nl & elem_text == ";"
  elem_formula_number <- integer(n)
  frm_number <- 1L
  for (i in seq_len(n)) {
    elem_formula_number[i] <- frm_number
    if (!is_nl[i]) next
    # decide once per run of line breaks, at its last one
    if (i < n && is_nl[i + 1L]) next
    nxt <- i + 1L
    prev <- i - 1L
    while (prev >= 1L && is_nl[prev]) prev <- prev - 1L
    if (prev < 1L || nxt > n) next # nothing before or after: no statement
    if (any(is_hard[seq.int(prev + 1L, i)])) {
      frm_number <- frm_number + 1L
      next
    }
    if (elem_type[prev] %in% op_types && elem_text[prev] %in% cont_after) {
      next
    }
    if (elem_type[nxt] %in% op_types && elem_text[nxt] %in% cont_before) {
      next
    }
    frm_number <- frm_number + 1L
  }
  list(
    elem_pos = elem_pos, elem_type = elem_type,
    elem_text = elem_text, elem_formula_number = elem_formula_number
  )
}

# ------------------------ lav_parse_formulas_open ------------------------- #
# function to group the modellist tokens in 'mono' formulas.
# mono means that the terms (for formulas other then blocks and constraints)
#   are split in seperate formula's, e.g.
#   a1 + a2 =~ b1 + b2  becomes
#     /  a1 =~ b1
#     |  a1 =~ b2
#     |  a2 =~ b1
#     \  a2 =~ b2
# newlines are removed
# the function returns a list of formulas
# ---------------------------------------------------------------------------- #
lav_parse_formulas_open <- function(modellist, modelsrc, types) {
  config <- lav_parse_options()
  group_operator <- ":"
  define_operators <- c(":=", ":~")
  conditional_operators <- c("==", "<", ">", "<=", ">=", "=p=")
  non_relational <- config$operators$op %in%
                      c(group_operator, define_operators, conditional_operators)
  relational_operators <- config$operators$op[!non_relational]
  welke <- modellist$elem_type != types$newline
  formula_numbers <- unique(modellist$elem_formula_number[welke])
  has_index <- !is.null(modellist$elem_index)
  formulas <- lapply(formula_numbers, function(s) {
    welkenu <- modellist$elem_formula_number == s & welke
    out <- list(
      elem_pos = modellist$elem_pos[welkenu],
      elem_type = modellist$elem_type[welkenu],
      elem_text = modellist$elem_text[welkenu]
    )
    if (has_index) {
      # indexed names: index and offset of each name token
      out$elem_index <- modellist$elem_index[welkenu]
      out$elem_offset <- modellist$elem_offset[welkenu]
    }
    out
  })
  maxnum <- length(formula_numbers) + sum(modellist$elem_text == "+")
  outval <- vector(mode = "list", length = maxnum)
  realnum <- 0L
  for (i in seq_along(formulas)) {
    formul1 <- formulas[[i]]
    opi <- which(formul1$elem_type == types$lavaanoperator)
    nelem <- length(formul1$elem_type)
    if (length(opi) == 0L) {
      tl <- lav_parse_txtloc(modelsrc, formul1$elem_pos[1])
      if (any(formul1$elem_type == types$symbol & formul1$elem_text == "=")) {
        lav_msg_stop(
          gettext("formula without valid operator: unexpected '=' (did you
                  mean '=='?)"),
          tl[1L], footer = tl[2L]
        )
      }
      lav_msg_stop(gettext("formula without valid operator"),
                   tl[1L],
                   footer = tl[2L]
      )
    }
    if (length(opi) > 1L) opi <- opi[1] # only first operator taken
    if (any(formul1$elem_text[opi] == relational_operators) &&
        sum(formul1$elem_text == "+") > 0) {
      # check + symbols outside parentheses in left and right hand side
      lhplusjes <- integer(0)
      openparentheses <- 0L
      for (jj in seq.int(1L, opi - 1L)) {
        if (formul1$elem_text[jj] == "(") {
          openparentheses <- openparentheses + 1L
          next
        }
        if (formul1$elem_text[jj] == ")") {
          openparentheses <- openparentheses - 1L
          next
        }
        if (formul1$elem_text[jj] == "+" && openparentheses == 0L) {
          lhplusjes <- c(lhplusjes, jj)
        }
      }
      lhplusjes <- c(lhplusjes, opi)
      plusjes <- integer(0)
      openparentheses <- 0L
      for (jj in seq.int(opi + 1L, nelem)) {
        if (formul1$elem_text[jj] == "(") {
          openparentheses <- openparentheses + 1L
          next
        }
        if (formul1$elem_text[jj] == ")") {
          openparentheses <- openparentheses - 1L
          next
        }
        if (formul1$elem_text[jj] == "+" && openparentheses == 0L) {
          plusjes <- c(plusjes, jj)
        }
      }
      plusjes <- c(plusjes, nelem + 1)
      # splitting lhs and rhs on '+' signs
      for (j in seq_along(lhplusjes)) {
        j0 <- 1L
        if (j > 1L) j0 <- lhplusjes[j - 1L] + 1L
        j1 <- lhplusjes[j] - 1L
        if (j1 < j0) { # empty part: '+ f =~', 'f + =~'
          tl <- lav_parse_txtloc(modelsrc, formul1$elem_pos[lhplusjes[j]])
          lav_msg_stop(gettext("empty term before '+' or the operator"),
                       tl[1L], footer = tl[2L])
        }
        for (k in seq_along(plusjes)) {
          if (plusjes[k] == opi + 1L) next # skip a '+' immediately after operator
          k0 <- opi + 1L
          k1 <- plusjes[k] - 1L
          if (k > 1L) k0 <- plusjes[k - 1L] + 1L
          if (k1 < k0) { # empty part: '=~ + x1', 'x1 + + x2', 'x1 +'
            tl <- lav_parse_txtloc(modelsrc,
                                   formul1$elem_pos[min(plusjes[k], nelem)])
            lav_msg_stop(gettext("empty term: two consecutive '+', or a
                                 '+' without a term after it"),
                         tl[1L], footer = tl[2L])
          }
          # a bare number after =~ is a phantom latent variable, and only
          # makes sense on its own (f =~ 0.5), not next to indicators
          # (f =~ x1 + 2 is a typo: the 2 used to be taken silently)
          if (formul1$elem_text[opi] == "=~" && length(plusjes) > 1L &&
              k1 == k0 && formul1$elem_type[k0] == types$numliteral) {
            tl <- lav_parse_txtloc(modelsrc, formul1$elem_pos[k0])
            lav_msg_stop(
              gettext("a number on the right-hand side of =~ (a latent
                      variable without indicators) can not be combined
                      with indicators"),
              tl[1L], footer = tl[2L]
            )
          }
          welke <- c(seq.int(j0, j1), opi, seq.int(k0, k1))
          realnum <- realnum + 1L
          outval[[realnum]] <- lav_parse_sublist(formul1, welke)
        }
      }
    } else {
      realnum <- realnum + 1L
      outval[[realnum]] <- formul1
    }
  }
  outval[seq_len(realnum)]
}

# ------------------------ lav_parse_modifier_open --------------------------- #
# The function takes a list with tokens belonging to a single 'mono' lavaan
# formula as input. The other arguments are:
#       lhs : check for lhs or rhs modifier
#       opi : index of the lavaan operator in the list-items
#  modelsrc : the model source string (for error messages and warnings)
#     types : the types of tokens
#       rme : index of last element of modifier in formula (*)
#   rmeprev : index of first element of modifier in formula - 1L (*)
# The function returns the modifier detected as element of a list
#  with name the modifier type and value an array of values
#   (length > 1 if vector via c(...)) for the modifier value.
# The lhs or rhs is limited to the elements with index
#   rmeprev+1:rme, this is to support multiple modifiers for the same element.
# An error message is produced when no modifier can be determined.
# ---------------------------------------------------------------------------- #
lav_parse_modifier_open <- function(formul, opi, modelsrc, types,
                                    rme, rmeprev, modenv, config) {
  if (rme < opi) { # lhs modifier
    lhs <- TRUE
    welke <- c(seq.int(rmeprev + 1L, rme),
               seq.int(opi - 1L, length(formul$elem_type)))
  } else {
    lhs <- FALSE
    welke <- c(seq.int(1L, opi), seq.int(rmeprev + 1L, rme),
               length(formul$elem_type))
  }
  formul1 <- lav_parse_sublist(formul, welke)
  nelem <- length(formul1$elem_type)
  opi <- which(formul1$elem_type == types$lavaanoperator)[1L]
  # remove unnecessary parentheses (one element between parentheses, previous
  # no identifier)
  check_more <- TRUE
  while (check_more && nelem > 4L) {
    check_more <- FALSE
    for (par.i in seq.int(3L, nelem - 1L)) {
      if (formul1$elem_text[par.i - 1L] == "(" &&
          formul1$elem_text[par.i + 1L] == ")" &&
          formul1$elem_type[par.i - 2L] != types$identifier) {
        formul1$elem_type[par.i - 1L] <- 0L
        formul1$elem_type[par.i + 1L] <- 0L
        check_more <- TRUE
      }
    }
    if (check_more) {
      formul1 <- lav_parse_sublist(formul1, which(formul1$elem_type > 0))
      nelem <- length(formul1$elem_type)
    }
  }
  getmodifier <- function(s) {
    if (s %in% c("c", "t")) {
      tmp <- s
      attr(tmp, "tiepe") <- "label"
      return(tmp)
    }
    v <- all.vars(str2expression(s))
    for (v1 in v) {
      if (v1 != "pi") assign(v1, v1, modenv)
    }
    tmp <- eval(str2expression(s), modenv)
    suppressWarnings(rm(list = v, pos = modenv))
    if (is.null(attr(tmp, "tiepe"))) {
      if (is.numeric(tmp) || is.logical(tmp)) {
        attr(tmp, "tiepe") <- "fixed"
      } else {
        attr(tmp, "tiepe") <- "label"
      }
    }
    tmp
  }
  strings <- vapply(seq.int(
    if (lhs) 1L else opi + 1L,
    if (lhs) opi - 3L else nelem - 2L
    ), function(x) {
    if (formul1$elem_type[x] == types$stringliteral) {
      paste0('"', formul1$elem_text[x], '"')
    } else {
      formul1$elem_text[x]
    }
  }, "")
  txt <- paste(strings, collapse = "")
  if (!lhs && formul1$elem_text[nelem - 1L] == "?") {
    formul1$elem_text[nelem - 1L] <- "*"
    txt <- paste0("start(", txt, ")")
  }
   modifier <- tryCatch(getmodifier(txt), error = function(e) "__error__")
  if (!is.na(modifier[1L]) && modifier[1L] == "__error__") {
    tl <- lav_parse_txtloc(modelsrc, formul1$elem_pos[opi + 1L])
    lav_msg_stop(gettext("invalid modifier specification"),
                  tl[1L],
                  footer = tl[2L]
    )
  }
  mdtype <- attr(modifier, "tiepe")
  mdind <- which(config$modifiers$mod == mdtype)[1L]
  if (config$modifiers$expect[mdind] == "char") {
    if (!is.character(modifier)) {
      tl <- lav_parse_txtloc(modelsrc, formul1$elem_pos[opi + 1L])
      lav_msg_stop(gettextf("invalid %s modifier (should be character)",
        mdtype), tl[1L], footer = tl[2L])
    }
  } else if (config$modifiers$expect[mdind] == "num") {
    if (!is.numeric(modifier) && !all(is.na(modifier))) {
      tl <- lav_parse_txtloc(modelsrc, formul1$elem_pos[opi + 1L])
      lav_msg_stop(gettextf("invalid %s modifier (should be numeric)",
        mdtype), tl[1L], footer = tl[2L])
    }
  }
  modifierlist <- list(as.vector(modifier))
  names(modifierlist) <- attr(modifier, "tiepe")
  modifierlist
}

# -------------------- create environment for evaluating modifiers ----------- #
lav_parse_modenv <- function(config, side) {
  modenv <- new.env()
  for (j in which(config$modifiers$side == side)) {
    mod1 <- config$modifiers$mod[j]
    src <- paste0("assign('", mod1, "', function(...) {\n",
    if (config$modifiers$expect[j] == "raw") {
      paste0("x <- paste(deparse(sys.call(), width.cutoff = 500L), ",
             "collapse = '')\n",
             "x <- sub('^.*?\\\\(', '', sub('\\\\)$', '', x))\n")
    } else {
      "x <- do.call('c', args = list(...))\n"
    },
    "attr(x, 'tiepe') <- '", mod1, "'\n",
    "x\n}, modenv)")
    source(exprs = str2expression(src), local = TRUE)
  }
  # equal is synonym for label
  if (side == "r") assign("equal", modenv$label, modenv)
  modenv
}

# -------------------- main parsing function --------------------------------- #
lav_parse_model_string_open <- function(model_syntax = "",
                                        as_data_frame = FALSE) {
  # replace 'strange' tildes (in some locales) (new in 0.6-6)
  modelsrc <- gsub(
    pattern = "\u02dc",
    replacement = "~",
    paste(unlist(model_syntax), "", collapse = "\n"),
    fixed = TRUE
  )
  # check for empty, whitespace-only or comment-only model syntax
  if (length(model_syntax) == 0L ||
      !grepl("[^[:space:];]", gsub("[#!][^\n]*", "", modelsrc))) {
    lav_msg_stop(gettext("Model syntax is empty."))
  }
  # parsed-syntax cache: the hash is only a bucket key, the source text is
  # compared on retrieval (issue #636, see lav_syntax_cache_get())
  cachesrc <- paste0(modelsrc, as_data_frame)
  hashstring <- paste0("mdl_o_", lav_char2hash(cachesrc))
  cached <- lav_syntax_cache_get(hashstring, cachesrc)
  if (!is.null(cached)) {
    return(cached)
  }
  config <- lav_parse_options()
  modenvl <- lav_parse_modenv(config, "l")
  modenvr <- lav_parse_modenv(config, "r")
  types <- lav_create_enum(c(
    "identifier", "numliteral", "stringliteral",
    "symbol", "lavaanoperator", "newline"
  ))
  modellist <- lav_parse_tokens_open(modelsrc, types)
  if (lav_debug()) {
    print(data.frame(
      pos = modellist$elem_pos,
      type = types$enum_names[modellist$elem_type],
      text = modellist$elem_text,
      formula = modellist$elem_formula_number
    ))
  }
  modellist <- lav_expand_index(modellist, modelsrc, types)
  lagged <- attr(modellist, "lagged") # long panel data: lagged variables
  modellist <- lav_expand_plusplus(modellist, modelsrc, types)
  formulalist <- lav_parse_formulas_open(modellist, modelsrc, types)
  #---- analyse syntax formulas and put in flat_-----
  max_mono_formulas <- length(formulalist)
  flat <- list()
  flat$lhs <- character(max_mono_formulas)
  flat$op <- character(max_mono_formulas)
  flat$rhs <- character(max_mono_formulas)
  flat$mod_idx <- integer(max_mono_formulas)
  flat$block <- integer(max_mono_formulas) # keep track of groups using ":" opr
  flat$lag <- rep(NA_integer_, max_mono_formulas) # indexed names only
  for (mod1 in config$modifiers$mod) {
    flat[[mod1]] <- character(max_mono_formulas) # only for display purposes!
  }
  tmplist <- list(
    flat = flat,
    flat_idx = 0L,
    mod_idx = 0L,
    constraints = list(),
    modlist = list(),
    block = 1L,
    block_op = FALSE
  )
  if (lav_debug()) {
    cat("formula to analyse:\n")
  }
  for (s in seq_along(formulalist)) {
    formule <- formulalist[[s]]
    tmplist <- lav_parse_handle_formule(formule, tmplist, types, modelsrc,
                                        modenvl, modenvr, config)
  }
  lav_parse_final_operations(tmplist$flat, tmplist$modlist, config,
    tmplist$constraints, as_data_frame, hashstring, cachesrc,
    indexed = !is.null(modellist$elem_index), lagged = lagged)
}

lav_parse_handle_formule <- function(formule, tmplist, types, modelsrc,
                                     modenvl, modenvr, config) {
  flat <- tmplist$flat
  flat_idx <- tmplist$flat_idx
  mod_idx <- tmplist$mod_idx
  constraints <- tmplist$constraints
  modlist <- tmplist$modlist
  block <- tmplist$block
  block_op <- tmplist$block_op
  constraint_operators <- c("==", "<", ">", ":=", ":~", "=p=")
  if (lav_debug()) {
    cat(vapply(seq_along(formule$elem_type), function(j) {
      if (formule$elem_type[j] == types$stringliteral) {
        return(dQuote(formule$elem_text[j], FALSE))
      }
      formule$elem_text[j]
    }, ""), "\n")
  }
  nelem <- length(formule$elem_type)
  # where is the operator
  opi <- which(formule$elem_type == types$lavaanoperator)
  if (length(opi) > 1L) { # if more then 1 operator skip operators ':'
    opii <- 1L
    while (formule$elem_text[opi[opii]] == ":" && opii < length(opi)) {
      opii <- opii + 1L
    }
    opi <- opi[opii]
  }
  op <- formule$elem_text[opi]
  if (any(op == constraint_operators)) {         # ----- constraints ------- #
    # a constraint/definition needs a non-empty left- and right-hand side
    if (opi <= 1L || opi >= nelem) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[opi])
      # (translated outside lav_msg_stop(): one gettext per message)
      if (opi <= 1L) {
        side_txt <- gettext("left-hand side")
      } else {
        side_txt <- gettext("right-hand side")
      }
      lav_msg_stop(
        gettextf("Missing or empty %1$s of operator '%2$s'.", side_txt, op),
        tl[1L], footer = tl[2L]
      )
    }
    # the left-hand side of ":=" and ":~" must be a single name
    if (any(op == c(":=", ":~")) &&
        (opi != 2L || formule$elem_type[1L] != types$identifier)) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[1L])
      lav_msg_stop(
        gettextf(
          "left-hand side of the '%s' operator must be a single name.", op),
        tl[1L], footer = tl[2L]
      )
    }
    # a penalized equality: a == pen()*b (or a =p= b, a =p= pen()*b): the
    # difference between the two sides is penalized (shrunken towards
    # zero), instead of constrained to be zero; the row gets the operator
    # "=p=", and the arguments of pen() are kept as text
    pen_txt <- NULL
    pen_idx <- integer(0L)
    rhs_start <- opi + 1L
    if (any(op == c("==", "=p="))) {
      k <- opi + 1L
      if (formule$elem_type[k] == types$identifier &&
          formule$elem_text[k] == "pen" && k < nelem &&
          formule$elem_text[k + 1L] == "(") {
        depth <- 0L
        close_idx <- 0L
        for (j in seq.int(k + 1L, nelem)) {
          if (formule$elem_type[j] != types$symbol) next
          if (formule$elem_text[j] == "(") {
            depth <- depth + 1L
          } else if (formule$elem_text[j] == ")") {
            depth <- depth - 1L
            if (depth == 0L) {
              close_idx <- j
              break
            }
          }
        }
        if (close_idx == 0L || close_idx + 2L > nelem ||
            formule$elem_text[close_idx + 1L] != "*") {
          tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[k])
          lav_msg_stop(
            gettext("invalid pen() modifier in a constraint; the correct
                    syntax is: a == pen()*b"),
            tl[1L], footer = tl[2L])
        }
        pen_idx <- seq.int(k, close_idx + 1L)
        pen_txt <- ""
        if (close_idx > k + 2L) {
          arg_idx <- seq.int(k + 2L, close_idx - 1L)
          pen_txt <- paste(ifelse(
            formule$elem_type[arg_idx] == types$stringliteral,
            paste0("\"", formule$elem_text[arg_idx], "\""),
            formule$elem_text[arg_idx]), collapse = "")
        }
        rhs_start <- close_idx + 2L
        op <- "=p="
      } else if (op == "=p=") {
        pen_txt <- ""
      }
    }
    # pen() is not available for the other operators
    pen_tok <- which(formule$elem_type == types$identifier &
                       formule$elem_text == "pen")
    pen_tok <- setdiff(pen_tok[pen_tok < nelem], pen_idx)
    pen_tok <- pen_tok[formule$elem_text[pen_tok + 1L] == "("]
    if (length(pen_tok) > 0L) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[pen_tok[1L]])
      lav_msg_stop(
        gettext("the pen() modifier can only be used to penalize an
                equality constraint, as the first element of the right-hand
                side: a == pen()*b"),
        tl[1L], footer = tl[2L])
    }
    # what can not appear in a constraint or definition expression: another
    # lavaan operator, a string (except the quoted variable name in data()
    # after ":~"), Inf, a lone '=' outside a call
    depth <- 0L
    for (j in seq.int(1L, nelem)) {
      if (j == opi || j %in% pen_idx) next
      txt <- formule$elem_text[j]
      tp <- formule$elem_type[j]
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[j])
      if (tp == types$lavaanoperator) {
        lav_msg_stop(
          gettextf("unexpected operator '%s' in a constraint or definition",
                   txt),
          tl[1L], footer = tl[2L])
      } else if (tp == types$stringliteral) {
        if (!(op == ":~" && j > 2L && formule$elem_text[j - 1L] == "(" &&
              formule$elem_text[j - 2L] == "data")) {
          lav_msg_stop(
            gettext("a string literal can not be used in a constraint or
                    definition"),
            tl[1L], footer = tl[2L])
        }
      } else if (tp == types$numliteral && grepl("Inf$", txt)) {
        lav_msg_stop(
          gettext("Inf can only be used in the lower() and upper()
                  modifiers"),
          tl[1L], footer = tl[2L])
      } else if (tp == types$symbol) {
        if (txt == "(") {
          depth <- depth + 1L
        } else if (txt == ")") {
          depth <- depth - 1L
        } else if (txt == "=" && depth == 0L) {
          lav_msg_stop(gettext("unexpected '=' (did you mean '=='?)"),
                       tl[1L], footer = tl[2L])
        }
      }
    }
    lhs <- paste(formule$elem_text[seq.int(1L, opi - 1L)], collapse = "")
    rhs <- paste(formule$elem_text[seq.int(rhs_start, nelem)], collapse = "")
    new_con <- list(
      op = op,
      lhs = lhs,
      rhs = rhs,
      user = 1L
    )
    if (!is.null(pen_txt)) {
      new_con$pen <- pen_txt
    }
    constraints <- c(constraints, list(new_con))
    tmplist$constraints <- constraints
    return(tmplist)
  }
  if (op == ":") {           # --------------- block start ----------------- #
    correct_syntax <- gettextf("The correct syntax is: \"LHS : RHS\", where
    LHS is  block identifier (%s) and RHS is the block number or label.",
                             lav_msg_view(config$groupings$group, "or"))
    if (opi == 1L) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[1])
      lav_msg_stop(
        gettextf(
          "Missing block identifier. %s", correct_syntax
        ), tl[1L], footer = tl[2L]
      )
    }
    if (opi > 2L || all(tolower(formule$elem_text[1]) !=
                        config$groupings$group)) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[1])
      lav_msg_stop(
        gettextf(
          "Invalid block identifier. %s", correct_syntax
        ),
        tl[1L], footer = tl[2L]
      )
    }
    if (nelem != 3 || all(formule$elem_type[3] !=
            c(types$stringliteral, types$identifier, types$numliteral))) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[1])
      lav_msg_stop(
        gettextf("Syntax contains block identifier with missing or
              invalid number/label. %s", correct_syntax),
        tl[1L],
        footer = tl[2L]
      )
    }
    flat_idx <- flat_idx + 1L
    flat$lhs[flat_idx] <- formule$elem_text[1]
    flat$op[flat_idx] <- op
    flat$rhs[flat_idx] <- formule$elem_text[3]
    flat$mod_idx[flat_idx] <- 0L
    if (block_op) {
      block <- block + 1L
    } else {
      if (flat_idx != 1) {
        tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[1])
        lav_msg_warn(
          gettext("First block defined after other formula's"),
          tl[1L],
          footer = tl[2L]
        )
      }
    }
    flat$block[flat_idx] <- block
    tmplist$flat <- flat
    tmplist$flat_idx <- flat_idx
    tmplist$block <- block
    tmplist$block_op <- TRUE
    return(tmplist)
  }
  # ------------------ relational operators -------------------------------- #
  lav_parse_check_relational(formule, modelsrc, types, opi, nelem, op)
  tmpenv <- list2env(list(
    formule = formule,
    opi = opi,
    nelem = nelem
  ))
  lav_parse_update_relational(tmpenv, modelsrc, types, op)
  formule <- get("formule", tmpenv)
  opi <- get("opi", tmpenv)
  nelem <- get("nelem", tmpenv)
  rm(tmpenv)
  lhs <- formule$elem_text[opi - 1L]
  rhs <- formule$elem_text[nelem]
  already <- which(flat$lhs == lhs & flat$op == op & flat$block == block &
            (flat$rhs == rhs | (flat$rhs == "" &
              (op == "~" | op == "|~") &
              formule$elem_type[nelem] == types$numliteral)))
  if (length(already) == 1L) {
    idx <- already
  } else {
    flat_idx <- flat_idx + 1L
    idx <- flat_idx
    flat$lhs[idx] <- lhs
    flat$op[idx] <- op
    flat$rhs[idx] <- rhs
    flat$block[idx] <- block
    if (formule$elem_type[nelem] == types$numliteral) {
      if (op == "~" || op == "|~") flat$rhs[idx] <- ""
    }
    # indexed names: the lag between lhs and rhs, if both carry the same
    # index (wx[t] ~ wx[t-1]: lag 1)
    if (!is.null(formule$elem_index)) {
      lhs_index <- formule$elem_index[opi - 1L]
      if (nzchar(lhs_index) && lhs_index == formule$elem_index[nelem]) {
        flat$lag[idx] <- formule$elem_offset[opi - 1L] -
          formule$elem_offset[nelem]
      }
    }
  }
  # modifiers always come before an asterix or a question mark
  modelems <- which(formule$elem_type == types$symbol &
              (formule$elem_text == "*" | formule$elem_text == "?"))
  for (j in seq_along(modelems)) {
    if (sum(formule$elem_text[seq.int(opi, modelems[j])] == "(") !=
        sum(formule$elem_text[seq.int(opi, modelems[j])] == ")"))
      modelems[j] <- 0L
  }
  modelems <- modelems[modelems != 0L]
  if (length(modelems) != 0L) {
    modleftfirst <- TRUE
    modrightfirst <- TRUE
    for (rmei in seq_along(modelems)) {
      rme <- modelems[rmei]
      if (rme < opi) {
        rmeprev <- if (modleftfirst) 0L else modelems[rmei - 1L]
        modleftfirst <- FALSE
      } else {
        rmeprev <- if (modrightfirst) opi else modelems[rmei - 1L]
        modrightfirst <- FALSE
      }
      modnu <- lav_parse_modifier_open(
        formule,
        opi, modelsrc, types, rme, rmeprev,
        modenv = if (rme < opi) modenvl else modenvr,
        config
      )
      for (j in seq_along(config$modifiers$mod)) {
        mod1 <- config$modifiers$mod[j]
        flat[[mod1]][idx] <-
          if (is.null(modnu[[mod1]])) {
            flat[[mod1]][idx]
          } else {
            paste(modnu[[mod1]], collapse = ";")
          }
      }
      if (flat$mod_idx[idx] == 0) { # not yet modifier
        mod_idx <- mod_idx + 1L
        cur_mod_idx <- mod_idx
        modlist[[cur_mod_idx]] <- modnu
        flat$mod_idx[idx] <- cur_mod_idx
      } else { # use existing modifier index
        cur_mod_idx <- flat$mod_idx[idx]
        overwrite <- names(modnu)[names(modnu) %in%
                                    names(modlist[[cur_mod_idx]])]
        if (length(overwrite) > 0) {
          tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[rmeprev + 1L])
          lav_msg_warn(
            gettextf(
              "modifier %s specified multiple times, overwritten",
              overwrite[1L]
            ), tl[1L],
            footer = tl[2L]
          )
        }
        modlist[[cur_mod_idx]] <- modifyList(modlist[[cur_mod_idx]], modnu)
      }
    }
  } else {
    # length modelems == 0
    if (opi != nelem - 1L) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[opi + 1L])
      lav_msg_stop(gettext("invalid formula right hand side"),
        tl[1L],
        footer = tl[2L]
      )
    }
  }
  # check for variable regressed on itself
  if (formule$elem_text[opi] == "~" &&
      formule$elem_text[opi - 1L] == formule$elem_text[nelem]) {
    if (!grepl("^0\\.?0*$", flat$fixed[idx])) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[opi])
      lav_msg_stop(
        gettext("a variable cannot be regressed on itself"),
        tl[1L],
        footer = tl[2L]
      )
    }
  }
  list(
    flat = flat,
    flat_idx = flat_idx,
    mod_idx = mod_idx,
    constraints = constraints,
    modlist = modlist,
    block = block,
    block_op = block_op
  )
}

lav_parse_check_relational <- function(formule, modelsrc, types, opi,
                                       nelem, op) {
  # a lone '=' outside a call is not an operator ('==' is)
  depth <- 0L
  for (j in seq_len(nelem)) {
    if (formule$elem_type[j] != types$symbol) next
    txt <- formule$elem_text[j]
    if (txt == "(") {
      depth <- depth + 1L
    } else if (txt == ")") {
      depth <- depth - 1L
    } else if (txt == "=" && depth == 0L) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[j])
      lav_msg_stop(gettext("unexpected '=' (did you mean '=='?)"),
                   tl[1L], footer = tl[2L])
    }
  }
  # checks for valid names in lhs and rhs
  lav_parse_check_name(formule, opi - 1L, modelsrc) # valid name lhs
  for (j in seq.int(opi + 1L, nelem)) { # valid names rhs
    if (formule$elem_type[j] == types$identifier &&
        formule$elem_text[j] != "NA") {
      lav_parse_check_name(formule, j, modelsrc)
    }
  }
  # the last element of the right-hand side: a name (quoted or not), or
  # a number after ~, |~ or =~
  if (all(formule$elem_type[nelem] !=
          c(types$identifier, types$stringliteral)) &&
      (formule$elem_type[nelem] != types$numliteral ||
        all(op != c("~", "|~", "=~")))) {
    tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[nelem])
    lav_msg_stop(
      gettext("Last element of rhs part expected to be a (quoted) name or,
              for operator ~, |~ or =~, a numeric literal!"),
      tl[1L],
      footer = tl[2L]
    )
  }
  # a bare number on the right-hand side: 0 or 1 for ~ and |~ (the
  # intercept, free or fixed to zero); after =~ any number is the fixed
  # variance of a latent variable without indicators (f =~ 0.5 is
  # f =~ fixed(0.5)*f); anything else after ~ used to be silently taken as 1
  if (formule$elem_type[nelem] == types$numliteral) {
    numval <- suppressWarnings(as.numeric(formule$elem_text[nelem]))
    if (op == "=~" && !isTRUE(is.finite(numval))) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[nelem])
      lav_msg_stop(
        gettext("the right-hand side of =~ should contain variable
                names, or a (finite) number for a latent variable without
                indicators"),
        tl[1L],
        footer = tl[2L]
      )
    } else if (op != "=~" && !isTRUE(numval %in% c(0, 1))) {
      tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[nelem])
      lav_msg_stop(
        gettext("a number on the right-hand side of ~ can only be 1
                (the intercept) or 0 (no intercept); use 1 with a
                modifier to fix the intercept to a value (eg 2*1)"),
        tl[1L],
        footer = tl[2L]
      )
    }
  }
   if (nelem < opi + 1L &&
     !(formule$elem_text[nelem - 1L] %in% c("*", "?"))) {
    tl <- lav_parse_txtloc(modelsrc, formule$elem_pos[nelem - 1L])
    lav_msg_stop(gettext("invalid modifier symbol (should be '*' or '?')"),
                  tl[1L],
                  footer = tl[2L]
    )
  }
  invisible(NULL)
}

lav_parse_update_relational <- function(tmpenv, modelsrc, types, op) {
  formule <- tmpenv$formule
  opi <- tmpenv$opi
  nelem <- tmpenv$nelem
  # intercept fixed on 0
  # replace 'lhs ~ 0' => 'lhs ~ 0 * 1' - intercept fixed on zero
  if (formule$elem_text[nelem] == "0" && op == "~" && opi == nelem - 1L) {
    formule$elem_type <- c(formule$elem_type, types$symbol, types$numliteral)
    formule$elem_text <- c(formule$elem_text, "*", "1")
    formule$elem_pos <- c(formule$elem_pos, rep(formule$elem_pos[nelem], 2))
    if (!is.null(formule$elem_index)) {
      formule$elem_index <- c(formule$elem_index, "", "")
      formule$elem_offset <- c(formule$elem_offset, 0L, 0L)
    }
    nelem <- length(formule$elem_type)
  }
  # phantom latent variable
  # replace 'lhs =~ 0' => 'lhs =~ fixed(0)*lhs', 0 can be other numliteral
  #          also, lhs is last element before '=~'
  if (formule$elem_type[nelem] == types$numliteral && op == "=~") {
    formule$elem_type <- c(
      formule$elem_type[seq.int(1L, nelem - 1L)], types$identifier,
      types$symbol, types$numliteral, types$symbol, types$symbol,
      types$identifier
    )
    formule$elem_text <- c(
      formule$elem_text[seq.int(1L, nelem - 1L)], "fixed", "(",
      formule$elem_text[nelem], ")", "*", formule$elem_text[opi - 1L]
    )
    formule$elem_pos <- c(
      formule$elem_pos[seq.int(1L, nelem - 1L)],
      rep(formule$elem_pos[nelem], 6)
    )
    if (!is.null(formule$elem_index)) {
      formule$elem_index <- c(
        formule$elem_index[seq.int(1L, nelem - 1L)], rep("", 6L)
      )
      formule$elem_offset <- c(
        formule$elem_offset[seq.int(1L, nelem - 1L)], rep(0L, 6L)
      )
    }
    nelem <- length(formule$elem_type)
  }
  # handling interaction variable types
  colons <- which(formule$elem_text[seq.int(1L, nelem - 1L)] == ":" &
                    formule$elem_type[seq.int(2L, nelem)] == types$identifier)
  while (length(colons) > 0L) {
    thecol <- length(colons)
    formule <- lav_parse_index_product(formule, colons[thecol])
    # collapse items around colon "a" ":" "b" => "a:b"
    formule$elem_text[colons[thecol] - 1L] <-
      paste(formule$elem_text[seq.int(colons[thecol] - 1L, colons[thecol] + 1L)],
            collapse = ""
      )
    formule <- lav_parse_sublist(formule,
          setdiff(seq.int(1L, nelem), seq.int(colons[thecol], colons[thecol] + 1L)))
    nelem <- length(formule$elem_type)
    if (colons[thecol] < opi) opi <- opi - 2L # adapt location of operator if interaction on left hand side
    if (thecol == 1L) {
      colons <- integer(0L)
    } else {
      colons <- colons[seq(1L, thecol - 1L)]
    }
  }
  assign("formule", formule, tmpenv)
  assign("opi", opi, tmpenv)
  assign("nelem", nelem, tmpenv)
  invisible(NULL)
}

# indexed names: a product term (x[t-1]:z[t-1]) keeps the index of its parts
# only if both parts carry the same index and offset
lav_parse_index_product <- function(formule, colon) {
  if (is.null(formule$elem_index)) {
    return(formule)
  }
  a <- colon - 1L
  b <- colon + 1L
  if (!(formule$elem_index[a] == formule$elem_index[b] &&
        formule$elem_offset[a] == formule$elem_offset[b])) {
    formule$elem_index[a] <- ""
    formule$elem_offset[a] <- 0L
  }
  formule
}

lav_parse_final_operations <- function(flat, modlist, config,
                        constraints, as_data_frame, hashstring,
                        cachesrc = "", indexed = FALSE,
                        lagged = NULL) {
  # update flat (omit items without operator)
  filled_ones <- which(flat$op != "")
  flat$lhs <- flat$lhs[filled_ones]
  flat$op <- flat$op[filled_ones]
  flat$rhs <- flat$rhs[filled_ones]
  flat$mod.idx <- flat$mod_idx[filled_ones]
  flat$mod_idx <- NULL
  flat$block <- flat$block[filled_ones]
  lag <- flat$lag[filled_ones]
  flat$lag <- NULL

  # change op for intercepts (for convenience only)
  int_idx <- which(flat$op == "~" & flat$rhs == "")
  if (length(int_idx) > 0L) {
    flat$op[int_idx] <- "~1"
  }
  # change op for instruments (for convenience only)
  int_idx <- which(flat$op == "|~" & flat$rhs == "")
  if (length(int_idx) > 0L) {
    flat$op[int_idx] <- "|~1"
  }
  # if there are constraints that are simple lower or upper limits, put
  # them in these members, add a modifier and remove constraint
  aantal <- length(constraints)
  if (aantal > 0) {
    for (j in aantal:1) {
      if (any(flat$label == constraints[[j]]$lhs) &&
          any(constraints[[j]]$op == c("<", ">"))) {
        rhslang <- str2lang(constraints[[j]]$rhs)
        numbound <- NA_real_
        if (mode(rhslang) == "numeric") {
          numbound <- as.numeric(constraints[[j]]$rhs)
        } else {
          if (mode(rhslang) == "call") {
            if (is.numeric(tryCatch(eval(rhslang),
                                    error = function(e) "error"))) {
              numbound <- eval(rhslang)
            }
          }
        }
        if (!is.na(numbound)) {
          nrs <- which(flat$label == constraints[[j]]$lhs)
          for (nr in nrs) {
            nrm <- length(modlist) + 1L
            if (flat$mod.idx[nr] > 0L) {
              nrm <- flat$mod.idx[nr]
            } else {
              flat$mod.idx[nr] <- nrm
              modlist <- c(modlist, list(label = constraints[[j]]$lhs))
            }
            if (constraints[[j]]$op == "<") {
              flat$upper[nr] <- as.character(numbound)
              modlist[[nrm]]$upper <- numbound
            } else {
              flat$lower[nr] <- as.character(numbound)
              modlist[[nrm]]$lower <- numbound
            }
          }
          constraints <- constraints[-j]
        }
      }
    }
  }
  # new in 0.6, reorder covariances here!
  lhs_before <- flat$lhs
  flat <- lav_pt_covariance_reorder(flat)
  # indexed names: the lag is time(lhs) - time(rhs); store it as a
  # modifier, so that it ends up in the 'lag' column of the parameter table
  lag_idx <- which(!is.na(lag))
  if (length(lag_idx) > 0L) {
    swapped <- flat$lhs != lhs_before
    lag[swapped] <- -lag[swapped]
    for (nr in lag_idx) {
      if (flat$mod.idx[nr] == 0L) {
        modlist <- c(modlist, list(list()))
        flat$mod.idx[nr] <- length(modlist)
      }
      modlist[[flat$mod.idx[nr]]]$lag <- lag[nr]
    }
  }
  # remove empty modifier columns
  for (mod1 in config$modifiers$mod) {
    flat[[mod1]] <- flat[[mod1]][filled_ones]
    if (all(flat[[mod1]] == "")) flat[[mod1]] <- NULL
  }
  # transform to data.frame is asked
  if (as_data_frame) {
    flat <- as.data.frame(flat, stringsAsFactors = FALSE)
  }
  # new in 0.6-4: check for 'group' within 'level'
  if (any(flat$op == ":")) {
    op_idx <- which(flat$op == ":")
    if (length(op_idx) < 2L) {
      # only 1 block identifier? this is weird -> give warning
      lav_msg_warn(gettext("syntax contains only a single block identifier!"))
    } else {
      first_block <- flat$lhs[op_idx[1L]]
      second_block <- flat$lhs[op_idx[2L]]
      if (first_block == "level" && second_block == "group") {
        lav_msg_stop(gettext("groups can not be nested within levels!"))
      }
    }
  }
  # create output
  attr(flat, "modifiers") <- modlist
  attr(flat, "constraints") <- constraints
  # indexed names: the parameter table gets a 'lag' column
  if (indexed) attr(flat, "indexed") <- TRUE
  # long panel data: the lagged variables to create (name, var, lag)
  if (!is.null(lagged)) attr(flat, "lagged") <- lagged
  lav_syntax_cache_set(hashstring, cachesrc, flat)
  flat
}


# -------------------- operator look-alikes ---------------------------------- #
# characters that look like a lavaan operator but are different code points
# (full-width forms from East-Asian input methods, the small tilde and the
# tilde operator, the minus sign and the en dash from word processors) are
# read as the ASCII operator; letters and digits are never folded
# ---------------------------------------------------------------------------- #
lav_parse_fold_confusables <- function(x) {
  from <- c("\u02dc", "\uff5e", "\u223c", # ~
            "\uff0d", "\u2212", "\u2013", # -
            "\uff0b", "\uff0a", "\uff0f", "\uff3e", "\uff1d", "\uff1c",
            "\uff1e", "\uff1a", "\uff5c", "\uff1f", "\uff05", "\uff08",
            "\uff09", "\uff0c", "\uff1b", "\uff3b", "\uff3d")
  to <- c("~", "~", "~", "-", "-", "-",
          "+", "*", "/", "^", "=", "<",
          ">", ":", "|", "?", "%", "(",
          ")", ",", ";", "[", "]")
  # (not chartr(): a '-' in its specification denotes a range)
  for (k in seq_along(from)) {
    x <- gsub(from[k], to[k], x, fixed = TRUE)
  }
  x
}
