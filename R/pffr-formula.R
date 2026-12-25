#' Modular Formula Parsing for pffr
#'
#' These functions provide a modular implementation of pffr formula parsing,
#' extracting logical units from the main pffr() function for better
#' maintainability and testing.
#'
#' @name pffr-formula
#' @keywords internal
NULL

# Constants for pffr special terms
PFFR_SPECIALS <- c("s", "te", "ti", "t2", "ff", "c", "sff", "ffpc", "pcre")

#' Parse a pffr model formula and classify terms
#'
#' Internal function for pffr() model fitting. Different from the simulation
#' formula parser used by pffrSim.
#'
#' @param formula The pffr formula.
#' @param data The data list/frame (unused, for API consistency).
#' @param ydata Optional sparse/irregular response data (unused).
#' @returns A list with:
#'   - `tf`: The terms object
#'   - `term_strings`: Character vector of term labels
#'   - `terms`: Named list of parsed term calls
#'   - `frml_env`: Formula environment
#'   - `where_specials`: Named list of term indices by type
#'   - `response_name`: Response variable name
#'   - `has_intercept`: Logical, whether formula has intercept
#'   - `offset`: Call to `offset()` with the sum of all offsets in the formula,
#'     `NULL` if there are none
#' @keywords internal
parse_pffr_model_formula <- function(formula, data = NULL, ydata = NULL) {
  tf <- terms.formula(formula, specials = PFFR_SPECIALS)
  term_strings <- attr(tf, "term.labels")

  # Parse each term string into a call
  terms <- lapply(term_strings, \(trm) as.call(parse(text = trm))[[1]])
  names(terms) <- term_strings

  # Classify terms by type. attr(tf, "specials") indexes the *variables* of
  # the formula, which are not in the order of the terms once the formula
  # contains interactions, so special variables are matched to terms by label.
  variable_names <- rownames(attr(tf, "factors"))
  special_vars <- unlist(attr(tf, "specials"))
  if (length(special_vars) && length(term_strings)) {
    uses_special <- colSums(
      attr(tf, "factors")[special_vars, , drop = FALSE] > 0
    ) >
      0
    bad <- uses_special & attr(tf, "order") > 1
    if (any(bad)) {
      stop(
        "Interactions involving ",
        paste0(PFFR_SPECIALS, "()", collapse = ", "),
        " terms are not supported: ",
        paste(term_strings[bad], collapse = ", "),
        ". Use the `by` argument of smooth terms instead.",
        call. = FALSE
      )
    }
  }
  where_specials <- lapply(
    PFFR_SPECIALS,
    \(sp) {
      idx <- attr(tf, "specials")[[sp]]
      if (is.null(idx)) return(NULL)
      match(variable_names[idx], term_strings)
    }
  )
  names(where_specials) <- PFFR_SPECIALS

  # Parametric terms are those not in any special category
  where_specials$par <- if (length(term_strings)) {
    which(!seq_along(term_strings) %in% unlist(where_specials))
  } else {
    numeric(0)
  }

  # offset() is not a term of the formula, so it has to be picked up
  # separately. mgcv (1.9-1) handles only one offset() per formula correctly.
  offsets <- as.list(attr(tf, "variables"))[1 + attr(tf, "offset")]
  offset <- if (length(offsets)) {
    call("offset", Reduce(\(a, b) call("+", a, b), lapply(offsets, `[[`, 2)))
  }

  list(
    tf = tf,
    term_strings = term_strings,
    terms = terms,
    offset = offset,
    frml_env = environment(formula),
    where_specials = where_specials,
    response_name = attr(tf, "variables")[2][[1]],
    has_intercept = attr(tf, "intercept") == 1
  )
}

#' Transform intercept term to functional intercept
#'
#' Creates an s() smooth term for the functional intercept.
#'
#' @param yind_vec_name Name of the y-index vector variable (character).
#' @param bs_int Spline basis specification for intercept (named list).
#' @param yind_name Name of y-index for labeling.
#' @returns List with `term_string` and `label`.
#' @keywords internal
transform_intercept_term <- function(yind_vec_name, bs_int, yind_name) {
  # Build: s(yind_vec_name, bs=..., k=..., m=...)
  intcall <- as.call(c(
    list(as.name("s"), as.name(yind_vec_name)),
    bs_int
  ))

  intstring <- safeDeparse(intcall)
  names(intstring) <- paste0("Intercept(", yind_name, ")")

  list(term_string = intstring, label = names(intstring))
}

#' Transform c() wrapped terms by removing the wrapper
#'
#' @param term_string Original term string with c() wrapper.
#' @returns Term string with c() removed.
#' @keywords internal
transform_c_term <- function(term_string) {
  sub("\\)$", "", sub("^c\\(", "", term_string))
}

#' Transform smooth terms (s, te, ti, t2) to include y-index
#'
#' Converts univariate/bivariate smooth terms into tensor products that
#' include the functional response index.
#'
#' @param term The term call object.
#' @param yind_vec_name Name of y-index vector (character).
#' @param bs_yindex Default basis spec for y-index (named list).
#' @param tensortype Type of tensor product (symbol: ti or t2).
#' @param algorithm Fitting algorithm name (character or symbol).
#' @returns Transformed term string.
#' @keywords internal
transform_smooth_term <- function(
  term,
  yind_vec_name,
  bs_yindex,
  tensortype,
  algorithm
) {
  xnew <- term
  term_type <- deparse(term[[1]])
  is_gamm4 <- as.character(algorithm) == "gamm4"

  # Convert term type for gamm4 compatibility
  xnew[[1]] <- get_smooth_type(term_type, tensortype, is_gamm4)

  # Set dimension parameter
  xnew$d <- get_smooth_dimensions(term, term_type)
  n_base_marginals <- length(xnew$d) - 1L

  # Add y-index as last variable
  xnew[[length(xnew) + 1]] <- as.name(yind_vec_name)

  # Get term-specific or default bs.yindex
  this_bs_yindex <- term$bs.yindex %||% bs_yindex
  if (!is.null(term$bs.yindex)) {
    this_bs_yindex <- eval(term$bs.yindex)
  }
  xnew <- xnew[names(xnew) != "bs.yindex"]

  # Set constraints for ti terms: sum-to-zero constraints on the covariate
  # margins (or as requested via `mc` in a user-supplied ti() term), never on
  # the y-index margin, so that the effect is unconstrained over the index of
  # the response and centred at every index value.
  if (deparse(xnew[[1]]) == "ti") {
    mc_covariates <- rep(TRUE, n_base_marginals)
    if (term_type == "ti" && !is.null(term$mc)) {
      mc_user <- as.logical(eval(term$mc))
      if (length(mc_user) != n_base_marginals || anyNA(mc_user)) {
        stop(
          "`mc` in ",
          safeDeparse(term),
          " must have one entry per marginal of the term (",
          n_base_marginals,
          "); the constraint for the index of the response is added by pffr.",
          call. = FALSE
        )
      }
      mc_covariates <- mc_user
    }
    xnew$mc <- c(mc_covariates, FALSE)
  }

  # Set spline parameters
  xnew$bs <- get_smooth_bs(
    term,
    this_bs_yindex,
    n_base_marginals = n_base_marginals
  )
  m_spec <- get_smooth_m(term, this_bs_yindex, n_marginals = length(xnew$bs))
  if (!is.null(m_spec)) xnew$m <- m_spec
  xnew$k <- get_smooth_k(term, xnew$d, this_bs_yindex)

  # Preserve xt if present
  if ("xt" %in% names(term)) {
    xnew$xt <- term$xt
  }

  safeDeparse(xnew)
}

# Warn if a formula contains ti()-terms without any sum-to-zero constraints
# (mc = FALSE) whose f(z, t) is confounded with the functional intercept or with
# another such term. Penalties of random effects ("re") resolve this.
# @param ti_terms List of ti() term calls
# @param has_intercept Whether the model has a functional intercept
pffr_check_unconstrained_smooths <- function(ti_terms, has_intercept) {
  unconstrained <- vapply(
    ti_terms,
    \(trm) {
      !is.null(trm$mc) &&
        !any(as.logical(eval(trm$mc))) &&
        !("re" %in% eval(trm$bs))
    },
    logical(1)
  )
  if (sum(unconstrained) + has_intercept > 1 && any(unconstrained)) {
    warning(
      "Terms without sum-to-zero constraints are not identifiable together ",
      "with ",
      if (has_intercept) {
        "the functional intercept (remove it with `-1`)"
      } else {
        "each other (keep the constraints for all but one of them)"
      },
      ": ",
      paste(vapply(ti_terms[unconstrained], safeDeparse, ""), collapse = ", "),
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Determine smooth term type based on original type and algorithm
# @param term_type Original term type ("s", "te", "ti", "t2")
# @param tensortype Default tensor type for s() terms
# @param is_gamm4 Whether using gamm4 algorithm
# @returns Symbol for the transformed term type
get_smooth_type <- function(term_type, tensortype, is_gamm4) {
  if (term_type %in% c("te", "ti") && is_gamm4) {
    return(quote(t2))
  }
  if (term_type == "s") {
    return(if (is_gamm4) quote(t2) else tensortype)
  }
  as.name(term_type)
}

# Determine dimension parameter for tensor smooth
# @param term The original term call
# @param term_type The term type string
# @returns Integer vector of dimensions for tensor product
get_smooth_dimensions <- function(term, term_type) {
  if (term_type == "s") {
    nvars <- if (!is.null(names(term))) {
      length(all.vars(term[names(term) == ""]))
    } else {
      length(all.vars(term))
    }
    c(nvars, 1)
  } else if ("d" %in% names(term)) {
    c(eval(term$d), 1)
  } else {
    rep(1, length(all.vars(term)) + 1)
  }
}

# Determine basis specification (bs) for tensor smooth
# @param term The original term call
# @param bs_yindex Basis spec for y-index marginal
# @returns Character vector of basis types for each marginal
get_smooth_bs <- function(term, bs_yindex, n_base_marginals) {
  term_bs <- if ("bs" %in% names(term)) eval(term$bs) else NULL
  yindex_bs <- bs_yindex$bs %||% "tp"

  if (!is.null(term_bs)) {
    if (length(term_bs) == 1 && n_base_marginals > 1) {
      term_bs <- rep(term_bs, n_base_marginals)
    }
    c(term_bs, yindex_bs)
  } else {
    c(rep("tp", n_base_marginals), yindex_bs)
  }
}

# Determine penalty order (m) for tensor smooth
# @param term The original term call
# @param bs_yindex Basis spec for y-index marginal
# @returns Penalty order specification
get_smooth_m <- function(term, bs_yindex, n_marginals) {
  yindex_m <- bs_yindex$m

  if ("m" %in% names(term)) {
    if ("m" %in% names(bs_yindex)) {
      warning("overriding bs.yindex for m in ", deparse(term))
    }
    term_m <- eval(term$m)
    term_m_len <- if (is.list(term_m)) length(term_m) else length(term_m)

    if (term_m_len == n_marginals) {
      return(term$m)
    }
    if (term_m_len == (n_marginals - 1)) {
      y_m <- yindex_m %||% NA
      if (is.list(term_m)) {
        return(c(term_m, list(y_m)))
      }
      if (length(y_m) == 1) {
        return(c(term_m, y_m))
      }
      return(c(as.list(term_m), list(y_m)))
    }
    return(term$m)
  }

  if (is.null(yindex_m)) {
    return(NULL)
  }
  if (n_marginals == 1) {
    return(yindex_m)
  }

  c(rep(list(NA), n_marginals - 1), list(yindex_m))
}

# Determine basis dimension (k) for tensor smooth
# @param term The original term call
# @param d Dimension vector from get_smooth_dimensions()
# @param bs_yindex Basis spec for y-index marginal
# @returns Integer vector of basis dimensions for each marginal
get_smooth_k <- function(term, d, bs_yindex) {
  yindex_k <- bs_yindex$k %||% 8
  k <- if ("k" %in% names(term)) {
    c(eval(term$k), yindex_k)
  } else {
    c(pmax(8, 5^head(d, -1)), yindex_k)
  }
  unlist(k)
}

#' Transform parametric terms to varying coefficient terms
#'
#' Converts scalar covariates to smooth varying coefficient terms.
#'
#' @param term The term (call or symbol).
#' @param yind_vec_name Name of y-index vector (character).
#' @param bs_yindex Basis spec for y-index (named list).
#' @param centre Centre the coefficient function over the index of the response?
#'   mgcv does not centre `s()` terms with a numeric `by`-variable, but the
#'   margin of a univariate `ti()` term is always centred.
#' @returns Transformed term string.
#' @keywords internal
transform_par_term <- function(
  term,
  yind_vec_name,
  bs_yindex,
  centre = FALSE
) {
  smooth <- quote(s)
  if (centre) {
    smooth <- quote(ti)
    # one entry per margin
    listed <- intersect(names(bs_yindex), c("m", "xt"))
    bs_yindex[listed] <- lapply(bs_yindex[listed], list)
  }
  xnew <- as.call(c(smooth, as.name(yind_vec_name), by = term, bs_yindex))
  if (centre) xnew$np <- FALSE # same parameterization as in s()
  safeDeparse(xnew)
}

#' Design matrix of the coefficients that are constant over the response index
#'
#' @param const_terms Strings of the `c()` terms, without the `c()`.
#' @param has_intercept Whether the pffr formula has an intercept.
#' @param formula_env Environment holding the long-format covariates.
#' @param frml_env Environment of the pffr formula.
#' @param rows Rows of the long-format data that are used in the fit.
#' @param use_smooths Include smooth `c()` terms?
#' @returns The matrix that mgcv sets up for the parametric part of the model,
#'   followed by the columns of the smooth `c()` terms that span their
#'   unpenalized functions, e.g. a linear function of `x` for `c(s(x))`: only
#'   these are confounded with linear effects, penalized functions are
#'   identified by their penalty. Can have zero columns.
#' @keywords internal
pffr_const_design <- function(
  const_terms,
  has_intercept,
  formula_env,
  frml_env,
  rows,
  use_smooths = TRUE
) {
  frm <- build_mgcv_formula(
    response_name = "",
    intercept_string = "1",
    term_strings = const_terms,
    has_intercept = has_intercept,
    formula_env = frml_env
  )
  frm <- mgcv::interpret.gam(frm)
  smooth_specs <- if (use_smooths) frm$smooth.spec
  frm <- stats::terms(frm$pf)
  vars <- intersect(all.vars(frm), ls(formula_env, all.names = TRUE))
  if (!length(vars)) {
    X <- matrix(1, length(rows), attr(frm, "intercept"))
    return(pffr_add_unpenalized(X, smooth_specs, formula_env, rows))
  }
  mf <- model.frame(
    frm,
    data = lapply(mget(vars, envir = formula_env), \(x) x[rows]),
    na.action = stats::na.pass,
    drop.unused.levels = TRUE
  )
  pffr_add_unpenalized(model.matrix(frm, mf), smooth_specs, formula_env, rows)
}

# Add columns that span the unpenalized functions in smooth terms to X
# @param smooth_specs List of smooth specifications as returned by mgcv::s()
# @param formula_env,rows See pffr_const_design()
pffr_add_unpenalized <- function(X, smooth_specs, formula_env, rows) {
  if (!length(smooth_specs)) return(X)
  vars <- unlist(lapply(smooth_specs, \(sm) c(sm$term, sm$by)))
  vars <- all.vars(str2lang(paste(vars, collapse = "+")))
  vars <- intersect(vars, ls(formula_env, all.names = TRUE))
  data <- as.data.frame(
    lapply(mget(vars, envir = formula_env), \(x) x[rows])
  )
  for (spec in smooth_specs) {
    # a list with several smooths if there is a factor `by`-variable
    for (sm in mgcv::smoothCon(spec, data, absorb.cons = TRUE)) {
      columns <- if (isTRUE(sm$fixed) || !length(sm$S)) {
        sm$X
      } else {
        S <- Reduce(`+`, lapply(sm$S, \(S) S / norm(S)))
        S <- eigen(S, symmetric = TRUE)
        free <- S$values < max(S$values) * .Machine$double.eps^0.66
        sm$X %*% S$vectors[, free, drop = FALSE]
      }
      X <- cbind(X, columns)
    }
  }
  X
}

#' Expand the parametric terms of a pffr formula into varying coefficient terms
#'
#' The parametric terms (scalar or concurrent covariates, factors, their
#' interactions and transformations) are expanded with
#' [stats::model.matrix()], using the contrasts R would use for the same
#' formula in `lm()`. Every column of the resulting design matrix except the
#' intercept becomes the `by`-variable of its own smooth over the index of the
#' response, i.e. a varying coefficient \eqn{z_{ij}\beta_j(t)}. With a
#' functional intercept in the model, a factor with treatment contrasts thus
#' yields one difference curve per non-reference level.
#'
#' As in `lm()`, factor levels that do not occur in the rows used for the fit
#' are dropped.
#'
#' If the constant part of a coefficient function is already in the model, i.e.
#' if a design column is a linear combination of the design columns of the
#' coefficients that are constant over the index of the response (the `c()`
#' terms and the intercept) and of preceding columns, the coefficient function
#' is centred over the index. Smooth `c()` terms are included with their
#' unpenalized functions, so that e.g. the coefficient function of `x` is
#' centred in `~ c(s(x)) + x`. The model space does not change, but all
#' coefficients are identifiable. For `~ 0 + c(g) + g`, the `c(g)` coefficients
#' are then the level means and the curves the deviations from them.
#'
#' @param par_terms Labels of the parametric terms.
#' @param has_intercept Whether the pffr formula has an intercept.
#' @param formula_env Environment holding the long-format covariates; the
#'   `by`-variables are added to it.
#' @param frml_env Environment of the pffr formula.
#' @param yind_vec_name Name of y-index vector (character or symbol).
#' @param bs_yindex Basis spec for y-index (named list).
#' @param const_terms Strings of the `c()` terms of the formula, without the
#'   `c()`.
#' @param algorithm Fitting algorithm name (character or symbol).
#' @returns A list with `term_strings`, one mgcv term string per parametric
#'   term (`""` if all its columns were aliased), and `design`, the information
#'   needed to rebuild the `by`-variables for new data, see
#'   [pffr_par_design_columns()].
#' @keywords internal
pffr_build_par_design <- function(
  par_terms,
  has_intercept,
  formula_env,
  frml_env,
  yind_vec_name,
  bs_yindex,
  const_terms = character(0),
  algorithm = "gam"
) {
  frm <- stats::reformulate(par_terms, intercept = has_intercept)
  environment(frm) <- frml_env
  vars <- intersect(all.vars(frm), ls(formula_env, all.names = TRUE))
  mf <- model.frame(
    frm,
    data = mget(vars, envir = formula_env),
    na.action = stats::na.pass
  )
  tt <- attr(mf, "terms")

  # Rows with missing values, in the response or in any covariate, are not used
  # in the fit: levels that occur only there have no data either.
  used <- which(stats::complete.cases(build_mgcv_data(formula_env)))
  if (length(used)) mf <- pffr_drop_unused_levels(mf, used)

  X <- model.matrix(tt, mf)
  term_of_col <- attr(X, "assign")

  # Columns that are linear combinations of preceding ones (empty cells,
  # unused levels, ...) would give unidentifiable coefficient functions.
  X_used <- X[used, , drop = FALSE]
  aliased <- aliased_columns(X_used)
  aliased <- aliased[term_of_col[aliased] > 0]
  if (length(aliased)) {
    warning(
      "Dropped ",
      length(aliased),
      " varying coefficient term(s) that are not identifiable ",
      "(linearly dependent on other terms): ",
      paste(colnames(X)[aliased], collapse = ", "),
      call. = FALSE
    )
  }
  keep <- setdiff(which(term_of_col > 0), aliased)

  # Coefficient functions whose constant part is in the model already
  X_const <- pffr_const_design(
    const_terms,
    has_intercept,
    formula_env,
    frml_env,
    used,
    # gamm4() cannot fit centred terms and drops confounded columns by itself
    use_smooths = as.character(algorithm) != "gamm4"
  )
  X_const <- X_const[,
    setdiff(seq_len(ncol(X_const)), aliased_columns(X_const)),
    drop = FALSE
  ]
  X_keep <- X_used[, keep, drop = FALSE]
  p_const <- ncol(X_const)
  centred <- seq_along(keep) %in%
    (aliased_columns(cbind(X_const, X_keep)) - p_const)
  if (any(centred)) {
    if (as.character(algorithm) == "gamm4") {
      stop(
        "The constant parts of the varying coefficients of ",
        paste(colnames(X_keep)[centred], collapse = ", "),
        " are confounded with the c() terms or the intercept, and ",
        "algorithm = \"gamm4\" cannot fit centred varying coefficients. ",
        "Remove the c() terms: e.g. `~ g` already includes the effects of ",
        "`c(g)`.",
        call. = FALSE
      )
    }
    in_const <- vapply(
      which(centred),
      \(j) length(aliased_columns(cbind(X_const, X_keep[, j]))) > 0,
      logical(1)
    )
    if (!all(in_const)) {
      warning(
        "The constant parts of the varying coefficients are confounded with ",
        "the c() terms or the intercept. For identifiability, the coefficient ",
        "functions of ",
        paste(colnames(X_keep)[centred], collapse = ", "),
        " are centred over the index of the response, others are not: fitted ",
        "values do not depend on this choice, but the constant coefficients ",
        "and the levels of the coefficient functions do. ",
        "See the Details of ?pffr.",
        call. = FALSE
      )
    }
  }

  columns <- colnames(X)[keep]
  by_names <- character(length(keep))
  same_values <- function(nm, col) {
    if (!exists(nm, envir = formula_env, inherits = FALSE)) return(TRUE)
    v <- get(nm, envir = formula_env, inherits = FALSE)
    is.numeric(v) &&
      is.null(dim(v)) &&
      length(v) == length(col) &&
      isTRUE(all.equal(as.numeric(v), col, check.attributes = FALSE))
  }
  for (j in seq_along(keep)) {
    col <- unname(X[, keep[j]])
    nm <- make.names(columns[j])
    # never overwrite a different variable of the model (covariates of other
    # terms, the response, the index) with a `by`-variable
    while (!same_values(nm, col)) nm <- paste0(nm, ".")
    assign(nm, col, envir = formula_env)
    by_names[j] <- nm
  }

  term_strings <- vapply(
    seq_along(par_terms),
    \(k) {
      js <- which(term_of_col[keep] == k)
      if (!length(js)) return("")
      paste(
        vapply(
          js,
          \(j)
            transform_par_term(
              as.name(by_names[j]),
              yind_vec_name,
              bs_yindex,
              centre = centred[j]
            ),
          character(1)
        ),
        collapse = " + "
      )
    },
    character(1)
  )

  # The dummy of level "2" of a factor `trt` is called like a covariate `trt2`.
  # The name of a numeric covariate is that of its term, dummies get the term
  # they belong to as a suffix.
  term_names <- attr(tt, "term.labels")[term_of_col[keep]]
  ambiguous <- columns %in% columns[duplicated(columns)] & columns != term_names
  columns[ambiguous] <- paste0(
    columns[ambiguous],
    " [",
    term_names[ambiguous],
    "]"
  )

  list(
    term_strings = term_strings,
    design = list(
      terms = tt,
      xlevels = stats::.getXlevels(tt, mf),
      contrasts = attr(X, "contrasts"),
      columns = make.unique(columns),
      index = keep,
      centred = centred,
      by_names = by_names,
      labels = paste0(
        ifelse(centred, "ti(", "s("),
        yind_vec_name,
        "):",
        by_names
      ),
      term = term_of_col[keep]
    )
  )
}

# Indices of the columns of X that are linear combinations of preceding ones
aliased_columns <- function(X) {
  qr_X <- qr(X)
  qr_X$pivot[seq_len(ncol(X)) > qr_X$rank]
}

# Drop the levels of the factors (and character variables) in a model frame
# that do not occur in `rows`. Values with dropped levels are set to NA.
pffr_drop_unused_levels <- function(mf, rows) {
  for (nm in names(mf)) {
    x <- mf[[nm]]
    if (!is.factor(x) && !is.character(x)) next
    lvls <- if (is.factor(x)) levels(x) else sort(unique(x))
    lvls_used <- lvls[lvls %in% x[rows]]
    if (length(lvls_used) == length(lvls)) next
    if (!is.null(attr(x, "contrasts"))) {
      warning(
        "Contrasts dropped from factor ",
        nm,
        " due to unused levels.",
        call. = FALSE
      )
    }
    mf[[nm]] <- factor(x, levels = lvls_used)
  }
  mf
}

#' Rebuild the `by`-variables of the parametric terms for new data
#'
#' @param design The `design` element returned by [pffr_build_par_design()],
#'   stored in `object$pffr$par_design`.
#' @param data List or data frame of covariates in long format.
#' @returns A named list of numeric vectors, one per `by`-variable.
#' @keywords internal
pffr_par_design_columns <- function(design, data) {
  mf <- model.frame(
    design$terms,
    data = data,
    xlev = design$xlevels,
    na.action = stats::na.pass
  )
  X <- model.matrix(design$terms, mf, contrasts.arg = design$contrasts)
  # by position: column names need not be unique
  cols <- lapply(design$index, \(j) unname(X[, j]))
  names(cols) <- design$by_names
  cols
}

#' Build the mgcv data frame from pffr components
#'
#' @param newfrml_env Environment containing the transformed variables.
#' @returns A data frame for mgcv fitting.
#' @keywords internal
build_mgcv_data <- function(newfrml_env) {
  list2df(as.list(newfrml_env))
}

#' Build the final mgcv formula from transformed terms
#'
#' @param response_name Response variable name (symbol or character).
#' @param intercept_string Intercept term string (or NULL if no intercept).
#' @param term_strings Character vector of transformed term strings.
#' @param has_intercept Logical, whether model has intercept.
#' @param formula_env Environment for formula.
#' @returns Formula object for mgcv.
#' @keywords internal
build_mgcv_formula <- function(
  response_name,
  intercept_string,
  term_strings,
  has_intercept,
  formula_env
) {
  frml_str <- if (has_intercept && !is.null(intercept_string)) {
    paste(response_name, "~", intercept_string)
  } else {
    paste(response_name, "~ 0")
  }

  if (length(term_strings) > 0) {
    frml_str <- paste(c(frml_str, term_strings), collapse = "+")
  }

  frml <- formula(frml_str)
  environment(frml) <- formula_env
  frml
}
