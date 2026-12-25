# Unpenalized terms with matrix arguments (`fx = TRUE`).
#
# mgcv 1.9-2 to 1.9-5 (at least) cannot set up a term with matrix arguments
# ("summation convention") that has no penalty: the rank check that smoothCon()
# makes for such terms fails with "subscript out of bounds". Such terms are
# therefore set up as `s(..., bs = "fx")`: the constructor below evaluates the
# integral itself, as `xt$sumConv = FALSE` (see ?mgcv::s) allows, so that mgcv
# sees an ordinary term without penalties.
#
# The alternative, a penalty with a fixed, negligible smoothing parameter, does
# not work for all fitters: gamm() and gamm4() cannot use fixed smoothing
# parameters and bam(method = "fREML") fails if the term is marked as fixed.

# Replace a call to mgcv's s(), te(), ti() or t2() for a term without any
# penalty; other calls are returned as they are.
unpenalized_call <- function(call, fx = call$fx) {
  if (!all_fixed(fx)) {
    return(call)
  }
  if (!is.null(call$sp)) {
    stop("`sp` cannot be used for a term with `fx = TRUE`.", call. = FALSE)
  }
  type <- as.character(call[[1]])
  args <- as.list(call)[-1]
  # the covariates can have names as well, e.g. te(x = X.smat, z = X.tmat)
  is_arg <- names(args) %in% names(formals(getFromNamespace(type, "mgcv")))
  # The constructor drops the penalties. The basis is set up without `fx`,
  # because that fails for t2() and for bs = "pi".
  spec <- args[is_arg & !(names(args) %in% c("by", "id", "fx"))]
  xt <- call(
    "list",
    type = type,
    args = as.call(c(as.name("list"), spec)),
    sumConv = FALSE
  )
  as.call(c(
    as.name("s"),
    args[!is_arg],
    args[names(args) %in% c("by", "id")],
    bs = "fx",
    xt = xt
  ))
}

# Does the `fx` argument of a term ask for no penalties at all?
all_fixed <- function(fx) length(fx) > 0 && isTRUE(all(as.logical(eval(fx))))

# The specification of the term that is wrapped in a smooth.spec `object` as
# created by af() or unpenalized_call()
wrapped_spec <- function(object, type, args) {
  eval(as.call(c(
    list(getFromNamespace(type, "mgcv")),
    lapply(object$term, as.symbol),
    list(by = as.symbol(object$by)),
    args
  )))
}

#' Terms without penalties
#'
#' Smooth constructor for `bs = "fx"`, used internally for the terms with
#' `fx = TRUE` that are created by [lf()], [af()], [lf.vd()], [ff()] and
#' [sff()]. It sets up the basis requested by the user with \pkg{mgcv}'s `s()`,
#' `te()`, `ti()` or `t2()`, computes the design matrix of the term with rows
#' \eqn{\sum_j L_{ij} b(t_{ij})^\top}{sum_j L_ij b(t_ij)'}, where \eqn{L} is the
#' `by`-variable of the term, and applies the same constraints as \pkg{mgcv}.
#' The result does not differ from that of \pkg{mgcv}, but
#' [mgcv::smoothCon()] fails for terms with matrix arguments and without
#' penalties in versions 1.9-2 to 1.9-5.
#'
#' @param object,data,knots see [mgcv::smooth.construct()]. `object$xt` contains
#'   the type of the term, the arguments for it and `sumConv = FALSE`.
#' @returns the smooth object for the requested basis without penalties. Its
#'   first class is `"fx.smooth"`, and the original class is in `fx.class`.
#' @keywords internal
#' @export
smooth.construct.fx.smooth.spec <- function(object, data, knots) {
  by <- data[[object$by]]
  if (is.null(by)) {
    stop("Terms with `fx = TRUE` cannot have an `id`.", call. = FALSE)
  }
  spec <- wrapped_spec(object, object$xt$type, object$xt$args)
  points <- unique_points(data[object$term])
  sm <- mgcv::smooth.construct(
    spec,
    structure(c(points, data[object$by]), index = attr(points, "index")),
    knots
  )
  # not removed: mgcv's code would then find other elements by partial matching
  sm[c("S", "sp")] <- list(list(), NULL)
  sm$fixed <- TRUE

  # Constraints, as in mgcv::smoothCon(): only needed if the weights have the
  # same sum for all curves, or if the constructor asks for them
  by <- matrix(by, NROW(data[[object$term[1]]]))
  if (is.null(attr(sm$C, "always.apply"))) {
    sums <- rowSums(by)
    if (stats::sd(sums) > mean(sums) * .Machine$double.eps * 1000) {
      sm$C <- matrix(0, 0, 1)
      sm$Cp <- NULL
    } else {
      if (is.null(sm$C)) sm$C <- matrix(colMeans(sm$X), 1)
      if (ncol(by) > 1) sm$meanL1 <- mean(sums)
    }
  }
  sm$X <- sum_over_points(sm$X, points, by)
  sm$by.done <- TRUE

  sm$label <- paste0(object$label, ":", object$by)
  sm$id <- object$id
  sm$xt <- c(as.list(sm$xt), sumConv = FALSE)
  # Hide "tensor.smooth": bam(discrete = TRUE) would use the marginal bases
  sm$fx.class <- class(sm)
  class(sm) <- c("fx.smooth", setdiff(class(sm), "tensor.smooth"))
  sm
}

#' @rdname smooth.construct.fx.smooth.spec
#' @export
Predict.matrix.fx.smooth <- function(object, data) {
  class(object) <- object$fx.class
  points <- unique_points(data[object$term])
  X <- mgcv::Predict.matrix(object, points)
  by <- if (object$by != "NA") data[[object$by]]
  if (is.null(by)) {
    # mgcv evaluates the basis itself, e.g. for plots or point constraints
    ind <- attr(points, "index")
    return(if (is.null(ind)) X else X[ind, , drop = FALSE])
  }
  X <- sum_over_points(X, points, by)
  attr(X, "by.done") <- TRUE
  X
}

#' @rdname smooth.construct.fx.smooth.spec
#' @param vnames,type see [mgcv::smooth2random()].
#' @export
smooth2random.fx.smooth <- function(object, vnames, type = 1) {
  list(fixed = TRUE, Xf = object$X)
}

# Vectorize a list of coordinate matrices and remove duplicates, as mgcv does.
# Attribute "index" gives the position of the original points in the result.
unique_points <- function(coords) {
  if (!is.matrix(coords[[1]])) {
    return(coords)
  }
  points <- lapply(coords, as.vector)
  unique <- mgcv::uniquecombs(data.frame(points))
  if (nrow(unique) < 0.9 * length(points[[1]])) {
    points[] <- lapply(seq_along(points), function(i) unique[, i])
    attr(points, "index") <- attr(unique, "index")
  }
  points
}

# Rows sum_j by[i, j] * B[(i, j), ] for a basis matrix B evaluated at `points`
sum_over_points <- function(B, points, by) {
  ind <- attr(points, "index")
  if (is.null(ind)) ind <- seq_len(nrow(B))
  n <- if (is.null(dim(by))) length(by) else nrow(by)
  ind <- matrix(ind, n)
  by <- matrix(by, n)
  X <- 0
  for (j in seq_len(ncol(ind))) {
    X <- X + by[, j] * B[ind[, j], , drop = FALSE]
  }
  X
}
