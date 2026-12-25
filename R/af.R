#' Construct an FGAM regression term
#'
#' Defines a term \eqn{\int_{T}F(X_i(t),t)dt} for inclusion in an \code{mgcv::gam}-formula (or
#' \code{\link[mgcv]{bam}} or \code{\link[mgcv]{gamm}} or \code{gamm4:::gamm}) as constructed by
#' \code{\link{pfr}}, where \eqn{F(x,t)} is an unknown smooth bivariate function and \eqn{X_i(t)}
#' is a functional predictor on the closed interval \eqn{T}. See \code{\link[mgcv]{smooth.terms}}
#' for a list of bivariate basis and penalty options; the default is a tensor
#' product basis with marginal cubic regression splines for estimating \eqn{F(x,t)}.
#'
#' @section Model:
#' The term contributes
#' \deqn{\int_T F\{X_i(t), t\}\,dt \approx \sum_{j=1}^J l_{ij} F\{X_i(t_{ij}),
#' t_{ij}\}}{int_T F(X_i(t), t) dt ~ sum_j l_ij F(X_i(t_ij), t_ij)}
#' to the linear predictor, with quadrature weights \eqn{l_{ij}}{l_ij} given by
#' \code{integration} or \code{L}. The functional linear model
#' (\code{\link{lf}}) is the special case \eqn{F(x, t) = x\beta(t)}{F(x, t) = x
#' beta(t)}. For the default tensor product basis there is one roughness penalty
#' in the direction of \eqn{t} (first margin, i.e. the first entries of
#' \code{k}, \code{bs} and \code{m}) and one in the direction of \eqn{x} (second
#' margin).
#'
#' @section Identifiability:
#' If the grid and the weights are the same for all curves, adding any function
#' \eqn{g(t)} to \eqn{F} does not change the model, because
#' \eqn{\int g(t)\,dt}{int g(t) dt} is a constant that can be moved to the
#' intercept. Only differences \eqn{F(x, t) - F(x', t)} for the same \eqn{t}
#' are identified. For the default tensor product basis, functions of \eqn{t}
#' only are therefore removed from the basis, i.e. \eqn{\hat F}{the estimate of F}
#' is subject to
#' \deqn{\sum_{i,j} g(t_{ij}) \hat F\{X_i(t_{ij}), t_{ij}\} = 0}{sum_ij g(t_ij)
#' F(X_i(t_ij), t_ij) = 0}
#' for all functions \eqn{g} in the span of the marginal basis for \eqn{t}.
#' This means that the least squares fit of this basis to the average of
#' \eqn{\hat F\{X_i(t), t\}}{F(X_i(t), t)} over the observed curves is zero:
#' \eqn{\hat F(x, t)}{F(x, t)} is to be read as a deviation from a smooth
#' version of this average. The average itself is only zero as far as it can be
#' represented by the marginal basis for \eqn{t}, i.e. not if the mean curve
#' varies on a finer scale.
#' The constraints do not restrict the model: for given smoothing parameters,
#' fitted values and their standard errors are the same as without them.
#'
#' For \code{basistype = "s"} and \code{"t2"}, and if the penalty in the
#' direction of \eqn{x} also penalizes functions of \eqn{t} only (e.g.
#' \code{bs = "cs"}), only the unpenalized functions of \eqn{t} (by default the
#' linear ones) are removed. The other ones are not identified by the data,
#' either, but determined by the penalty. Functions of \eqn{t} that are identified
#' because grids or weights differ between the curves are not removed.
#'
#' Up to refund 0.1-40 there was only the sum-to-zero constraint for constant
#' \eqn{g}. With the default second order penalties, linear functions of
#' \eqn{t} were then undetermined, with extremely large standard errors.
#' @param X functional predictors, typically expressed as an \code{N} by \code{J} matrix,
#'   where \code{N} is the number of rows and \code{J} is the number of
#'   evaluation points. Curves with missing values (\code{NA}) are dropped from
#'   the fit unless they are completed first, e.g. by \code{presmooth =
#'   "fpca.sc"}. Alternatively, can be an object of class
#'   \code{"fd"}; see \code{\link[fda]{fd}}.
#' @param argvals indices of evaluation of \code{X}, i.e. \eqn{(t_{i1},.,t_{iJ})} for
#'   subject \eqn{i}. May be entered as either a length-\code{J} vector, or as
#'   an \code{N} by \code{J} matrix. Indices may be unequally spaced. Entering
#'   as a matrix allows for different observations times for each subject. If
#'   \code{NULL}, defaults to an equally-spaced grid between 0 or 1 (or within
#'   \code{X$basis$rangeval} if \code{X} is a \code{fd} object: with one point
#'   for each name in \code{X$fdnames[[1]]}, or 401 points without such names.)
#' @param xind same as argvals. It will not be supported in the next version of refund.
#' @param basistype defaults to \code{"te"}, i.e. a tensor product spline to represent \eqn{F(x,t)} Alternatively,
#'   use \code{"s"} for bivariate basis functions (see \code{\link[mgcv]{s}}) or \code{"t2"} for an alternative
#'   parameterization of tensor product splines (see \code{\link[mgcv]{t2}})
#' @param integration Numerical integration method. The default \code{"simpson"}
#'   uses composite Simpson weights on equally spaced grids, with the 3/8 rule
#'   on the last three intervals for even grid sizes of at least four.
#'   If any curve has a grid that is not equally spaced, the trapezoidal rule is
#'   used instead, with a message.
#'   The deprecated \code{"simpson_legacy"} reproduces the weights used through
#'   refund 0.1-40. A supplied \code{L} overrides the integration rule.
#' @param L an optional \code{N} by \code{ncol(argvals)} matrix giving the weights for the numerical
#'   integration over \code{t}. If present, overrides \code{integration}.
#' @param presmooth string indicating the method to be used for preprocessing functional predictor prior
#'   to fitting. Options are \code{fpca.sc}, \code{fpca.face}, \code{fpca.ssvd}, \code{fpca.bspline}, and
#'   \code{fpca.interpolate}. Defaults to \code{NULL} indicateing no preprocessing. See
#'   \code{\link{create.prep.func}}.
#' @param presmooth.opts list including options passed to preprocessing method
#'   \code{\link{create.prep.func}}.
#' @param Xrange numeric; range to use when specifying the marginal basis for the \emph{x}-axis.  It may
#'   be desired to increase this slightly over the default of \code{range(X)} if concerned about predicting
#'   for future observed curves that take values outside of \code{range(X)}
#' @param Qtransform logical; should the functional be transformed using the empirical cdf and
#'   applying a quantile transformation on each column of \code{X} prior to fitting?
#' @param ... optional arguments for basis and penalization to be passed to the
#'   function indicated by \code{basistype}. These could include, for example,
#'   \code{"bs"}, \code{"k"}, \code{"m"}, etc. See \code{\link[mgcv]{te}} or
#'   \code{\link[mgcv]{s}} for details.
#'   With \code{fx = TRUE}, the term is not penalized, i.e. it is estimated by
#'   (weighted) least squares, and has as many effective degrees of freedom as
#'   coefficients. A vector with one entry per margin fixes some of the margins
#'   of a tensor product only.
#'
#' @return A list with the following entries:
#'   \item{\code{call}}{a \code{"call"} to \code{te} (or \code{s}, \code{t2}) using the appropriately
#'     constructed covariate and weight matrices.}
#'   \item{\code{argvals}}{the \code{argvals} argument supplied to \code{af}}
#'   \item{\code{L}}{the  matrix of weights used for the integration}
#'   \item{\code{xindname}}{the name used for the functional predictor variable in the \code{formula} used by \code{mgcv}}
#'   \item{\code{tindname}}{the name used for \code{argvals} variable in the \code{formula} used by \code{mgcv}}
#'   \item{\code{Lname}}{the name used for the \code{L} variable in the \code{formula} used by \code{mgcv}}
#'   \item{\code{presmooth}}{the \code{presmooth} argument supplied to \code{af}}
#'   \item{\code{Xrange}}{the \code{Xrange} argument supplied to \code{af}}
#'   \item{\code{prep.func}}{a function that preprocesses data based on the preprocessing method specified in \code{presmooth}. See
#'     \code{\link{create.prep.func}}}
#'
#' @examples
#' data(DTI)
#' ## only consider first visit and cases (no PASAT scores for controls)
#' DTI1 <- DTI[DTI$visit==1 & DTI$case==1,]
#' DTI2 <- DTI1[complete.cases(DTI1),]
#'
#' ## fit FGAM using FA measurements along corpus callosum
#' ## as functional predictor with PASAT as response
#' ## using 8 cubic B-splines for marginal bases with third
#' ## order marginal difference penalties
#' ## specifying gamma > 1 enforces more smoothing when using
#' ## GCV to choose smoothing parameters
#' fit1 <- pfr(pasat ~ af(cca, k=c(8,8), m=list(c(2,3), c(2,3)),
#'                        presmooth="bspline", bs="ps"),
#'             method="GCV.Cp", gamma=1.2, data=DTI2)
#' plot(fit1, scheme=2)
#' vis.pfr(fit1)
#'
#' \donttest{
#' ## af term for the cca measurements plus an lf term for the rcst measurements
#' ## leave out 10 samples for prediction
#' test <- sample(nrow(DTI2), 10)
#' fit2 <- pfr(pasat ~ af(cca, k=c(7,7), m=list(c(2,2), c(2,2)), bs="ps",
#'                        presmooth="fpca.face") +
#'                     lf(rcst, k=7, m=c(2,2), bs="ps"),
#'             method="GCV.Cp", gamma=1.2, data=DTI2[-test,])
#' par(mfrow=c(1,2))
#' plot(fit2, scheme=2, rug=FALSE)
#' vis.pfr(fit2, select=1, xval=.6)
#' pred <- predict(fit2, newdata = DTI2[test,], type='response', PredOutOfRange = TRUE)
#' sqrt(mean((DTI2$pasat[test] - pred)^2))
#' }
#'
#' ## Try to predict the binary response disease status (case or control)
#' ##   using the quantile transformed measurements from the rcst tract
#' ##   with a smooth component for a scalar covariate that is pure noise
#' DTI3 <- DTI[DTI$visit==1,]
#' DTI3 <- DTI3[complete.cases(DTI3$rcst),]
#' z1 <- rnorm(nrow(DTI3))
#' fit3 <- pfr(case ~ af(rcst, k=c(7,7), m = list(c(2, 1), c(2, 1)), bs="ps",
#'                       presmooth="fpca.face", Qtransform=TRUE) +
#'                     s(z1, k = 10), family="binomial", select=TRUE, data=DTI3)
#' par(mfrow=c(1,2))
#' plot(fit3, scheme=2, rug=FALSE)
#' abline(h=0, col="green")
#'
#' # 4 versions: fit with/without Qtransform, plotted with/without Qtransform
#' fit4 <- pfr(case ~ af(rcst, k=c(7,7), m = list(c(2, 1), c(2, 1)), bs="ps",
#'                       presmooth="fpca.face", Qtransform=FALSE) +
#'                     s(z1, k = 10), family="binomial", select=TRUE, data=DTI3)
#' par(mfrow=c(2,2))
#' zlms <- c(-7.2,4.3)
#' plot(fit4, select=1, scheme=2, main="QT=FALSE", zlim=zlms, xlab="t", ylab="rcst")
#' plot(fit4, select=1, scheme=2, Qtransform=TRUE, main="QT=FALSE", rug=FALSE,
#'      zlim=zlms, xlab="t", ylab="p(rcst)")
#' plot(fit3, select=1, scheme=2, main="QT=TRUE", zlim=zlms, xlab="t", ylab="rcst")
#' plot(fit3, select=1, scheme=2, Qtransform=TRUE, main="QT=TRUE", rug=FALSE,
#'      zlim=zlms, xlab="t", ylab="p(rcst)")
#'
#' vis.pfr(fit3, select=1, plot.type="contour")
#'
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com}, Fabian Scheipl,
#'   and Jonathan Gellar
#' @references McLean, M. W., Hooker, G., Staicu, A.-M., Scheipl, F., and Ruppert, D. (2014). Functional
#' generalized additive models. \emph{Journal of Computational and Graphical Statistics}, \bold{23 (1)},
#' pp. 249-269.
#' @seealso \code{\link{pfr}}, \code{\link{lf}}, mgcv's \code{\link[mgcv]{linear.functional.terms}},
#' \code{\link{pfr}} for examples
#' @importFrom stats ecdf
#' @importFrom fda int2Lfd smooth.basisPar create.bspline.basis
#' @importFrom utils modifyList getFromNamespace
#' @importFrom utils head tail
#' @importFrom grDevices col2rgb dev.interactive devAskNewPage heat.colors rgb
#' @importFrom graphics abline axis box contour image lines mtext par plot points strheight strwidth text title
#' @importFrom stats approx coef complete.cases contrasts
#' @importFrom stats cov cov2cor dbeta fitted formula median
#' @importFrom stats model.frame model.response na.exclude optimize
#' @importFrom stats pnorm predict rchisq resid residuals
#' @importFrom stats rgamma runif sd termplot terms var vcov
#' @importFrom stats weighted.mean
#' @importFrom methods as is
#' @importFrom stats ave
#' @export

af <- function(
  X,
  argvals = NULL,
  xind = NULL,
  basistype = c("te", "t2", "s"),
  integration = c("simpson", "trapezoidal", "riemann", "simpson_legacy"),
  L = NULL,
  presmooth = NULL,
  presmooth.opts = NULL,
  Xrange = range(X, na.rm = T),
  Qtransform = FALSE,
  ...
) {
  basistype <- match.arg(basistype)
  integration <- match_pfr_integration(integration)
  if (basistype == "t2" && all_fixed(list(...)$fx)) {
    stop(
      "`fx = TRUE` is not available for basistype = \"t2\". Use basistype = ",
      "\"te\", which defines the same model if there are no penalties.",
      call. = FALSE
    )
  }

  # Catch if af_old syntax is used
  dots <- list(...)
  dots.unmatched <- names(dots)[
    !(names(dots) %in%
      names(formals(eval(basistype))))
  ]
  if (
    any(dots.unmatched %in% names(formals(af_old))) |
      is.logical(presmooth)
  ) {
    warning(paste0(
      "The interface for af() has changed, see ?af for details. ",
      "This interface will not be supported in the next ",
      "refund release."
    ))
    # Call af_old()
    call <- sys.call()
    call[[1]] <- as.symbol("af_old")
    ret <- eval(call, envir = parent.frame())
    return(ret)
  }

  if (!is.null(xind)) {
    argvals = xind
    cat(
      "Warnings: xind argument is renamed as argvals and will not be supported
        in the next version of refund."
    )
  }

  # Get the covariate's name before X is modified below
  xname <- deparse1(substitute(X))

  if (is(X, "fd")) {
    # If X is an fd object, turn it back into a (possibly pre-smoothed) matrix
    if (is.null(argvals)) argvals <- fd_argvals(X)
    X <- eval_fd_curves(X, argvals)
  } else if (is.null(argvals)) argvals <- seq(0, 1, l = ncol(X))
  xind = argvals

  xind = argvals
  n = nrow(X)
  nt = ncol(X)

  xindname <- paste0(xname, ".omat")
  tindname <- paste0(xname, ".tmat")
  Lname <- paste0("L.", xname)

  if (is.null(dim(xind))) {
    xind <- t(xind)
    stopifnot(ncol(xind) == nt)
    if (nrow(xind) == 1) {
      xind <- matrix(as.vector(xind), nrow = n, ncol = nt, byrow = T)
    }
    stopifnot(nrow(xind) == n)
  }

  if (!is.null(presmooth)) {
    # create and executepreprocessing function
    prep.func = create.prep.func(
      X = X,
      argvals = xind[1, ],
      method = presmooth,
      options = presmooth.opts
    )
    X <- prep.func(newX = X)
    # need to check that smoothing didn't change range of data
    if (!Qtransform) {
      if (max(X) > Xrange[2]) {
        Xrange[2] <- max(X)
      }
      if (min(X) < Xrange[1]) {
        Xrange[1] <- min(X)
      }
    }
  }

  if (!is.null(L)) {
    stopifnot(nrow(L) == n, ncol(L) == nt)
  } else {
    integration <- irregular_grid_rule(
      integration,
      is_irregular_grid(xind),
      xname
    )
    L <- compute_integration_weights(xind, integration)
  }

  # Set up dots to make a "dt" basis call
  if (Qtransform) {
    bs0 <- dots$bs
    xt0 <- dots$xt
    dots$bs <- "dt"
    tf <- list("QTransform")
    names(tf) <- xindname
    dots$xt <- list(tf = tf)
    dots$xt$basistype <- basistype
    basistype <- "s"
    if (!is.null(bs0)) dots$xt$bs <- bs0
    if (!is.null(xt0)) dots$xt$xt <- xt0
  }

  # Set up data and call. The basis is constructed by the "af" smooth
  # constructor below, which removes functions of t only.
  # Sum of the weights if grid and weights are the same for all curves
  L1 <- if (isTRUE(all(t(xind) == xind[1, ])) && isTRUE(all(t(L) == L[1, ]))) {
    sum(L[1, ])
  }
  data <- list(xind, X, L)
  names(data) <- c(tindname, xindname, Lname)
  call <- as.call(c(
    list(
      as.symbol("s"),
      z = as.symbol(tindname),
      x = as.symbol(xindname),
      by = as.symbol(Lname),
      bs = "af",
      xt = list(basistype = basistype, args = dots, nt = nt, L1 = L1)
    ),
    # needed by the mgcv fitters before the basis is set up
    dots[names(dots) %in% c("id", "sp", if (basistype == "s") "fx")]
  ))

  # Return list
  res <- list(
    call = unpenalized_call(call, dots$fx),
    data = data,
    xind = xind[1, ],
    L = L,
    xindname = xindname,
    tindname = tindname,
    Lname = Lname,
    presmooth = presmooth,
    Xrange = Xrange
  )
  if (!is.null(presmooth)) {
    res$prep.func <- prep.func
  }
  return(res)
}

#' Identifiable basis for `af()` terms
#'
#' Smooth constructor for `bs = "af"`, used internally by [af()]. It sets up the
#' basis for \eqn{F(x, t)} requested by the user with \pkg{mgcv}'s `te()`,
#' `t2()` or `s()` and removes from it the functions of \eqn{t} only that do not
#' change the model.
#'
#' @details
#' Let \eqn{b(x, t)^\top\beta}{b(x, t)'beta} be the surface and \eqn{U} a basis of
#' the coefficient vectors for which it does not depend on \eqn{x} and
#' \eqn{\sum_j L_{ij} g(t_{ij})}{sum_j L_ij g(t_ij)} is the same for all curves
#' \eqn{i}. These directions are confounded with the intercept or do not affect
#' the linear predictor at all. If the grid and the weights are the same for all
#' curves they comprise all functions of \eqn{t} in the span of the basis. For
#' curve-specific grids or weights, \eqn{U} can be empty; the smooth is then left
#' as it is.
#'
#' * The constraints \eqn{\sum_{ij} g(t_{ij}) F\{X_i(t_{ij}), t_{ij}\} = 0}{sum_ij
#'   g(t_ij) F(X_i(t_ij), t_ij) = 0} for all \eqn{g} in \eqn{U} replace the usual
#'   sum-to-zero constraint, which is the special case of constant \eqn{g}.
#' * A penalty matrix \eqn{S} with \eqn{SU \neq 0}{SU != 0} is replaced by
#'   \eqn{S - SU(U^\top SU)^- U^\top S}{S - S U (U'SU)^- U'S}, i.e. by the penalty
#'   minimized over all functions in \eqn{U}. Hence, for given smoothing
#'   parameters, fitted values and their standard errors are those of the model
#'   without these constraints, and GCV selects the same smoothing parameters.
#'   They differ slightly for `method = "REML"` in [mgcv::gam()], which counts
#'   unidentified, unpenalized directions as estimated coefficients.
#'
#' The second step requires that only one of the penalties applies to \eqn{U}. If
#' this is not the case, and for bases from `s()` and `t2()`, \eqn{U} is
#' restricted to unpenalized functions, by default the linear ones. The other
#' functions of \eqn{t} are then determined by the penalty.
#'
#' @param object,data,knots see [mgcv::smooth.construct()]. `object$xt` contains
#'   the type of the basis, the arguments for its constructor, the number of
#'   grid points per curve (`nt`) and, if all curves have the same grid and
#'   weights, the sum of the weights (`L1`).
#' @returns the smooth object for the requested basis with modified constraints
#'   and penalties. For `te()` bases, its class is `"af.smooth"` and the original
#'   class is in `af.class`. If there is nothing to remove, the smooth object is
#'   returned as it is.
#' @keywords internal
#' @export
smooth.construct.af.smooth.spec <- function(object, data, knots) {
  xt <- object$xt
  spec <- wrapped_spec(object, xt$basistype, xt$args)
  sm <- mgcv::smooth.construct(spec, data, knots)
  con <- af_constrain(sm, data, nt = xt$nt, L1 = xt$L1)
  if (is.null(con)) {
    return(sm)
  }
  if (inherits(con, "tensor.smooth")) {
    # Hide this class: bam(discrete = TRUE) would try to use the marginal bases,
    # which only works with at most one constraint.
    con$fixed <- all(con$fx)
    con$af.class <- class(con)
    class(con) <- c("af.smooth", if (inherits(con, "dt.smooth")) "dt.smooth")
  }
  con
}

#' @rdname smooth.construct.af.smooth.spec
#' @export
Predict.matrix.af.smooth <- function(object, data) {
  class(object) <- object$af.class
  mgcv::Predict.matrix(object, data)
}

#' @rdname smooth.construct.af.smooth.spec
#' @param vnames,type see [mgcv::smooth2random()].
#' @importFrom mgcv smooth2random
#' @export
smooth2random.af.smooth <- function(object, vnames, type = 1) {
  # the transformation of the coordinates ("dt.smooth") does not matter here
  class(object) <- c(setdiff(object$af.class, "dt.smooth"), "mgcv.smooth")
  mgcv::smooth2random(object, vnames, type)
}

# Constraints and penalties for a smooth of (t, x), see above. `data` contains
# the vectorized coordinates and weights of all curves with `nt` points each.
# Returns NULL if mgcv's own constraint is all that is needed.
af_constrain <- function(sm, data, nt, L1 = NULL) {
  # leave shape constrained smooths and user-defined constraints alone
  if (!is.null(sm$g.index) || !is.null(sm$point.con)) {
    return(NULL)
  }
  X <- sm$X
  S <- sm$S
  L <- as.numeric(data[[sm$by]])
  # rows of X that belong to the elements of L, if mgcv removed duplicates
  ind <- attr(data, "index")
  if (is.null(ind)) ind <- seq_len(nrow(X))

  U <- af_te_tfuns(sm)
  is_te <- !is.null(U)
  if (!is_te) U <- af_unpenalized_tfuns(sm, data)
  # not checked for common weights, also because bam(discrete = TRUE) calls the
  # constructor with discretized variables that do not belong together
  if (is.null(L1)) U <- af_confounded(U, X, L, ind, nt)
  if (is_te && ncol(U)) {
    touches <- vapply(S, function(s) max(abs(s %*% U)) > 1e-9 * norm(s), NA)
    if (sum(touches) > 1) {
      U <- U %*% null_basis(crossprod(U, sum_penalties(S) %*% U))
    } else if (any(touches)) {
      k <- which(touches)
      SU <- S[[k]] %*% U
      ev <- eigen(crossprod(U, SU), symmetric = TRUE)
      pos <- ev$values > 1e-9 * ev$values[1]
      SU <- SU %*% ev$vectors[, pos, drop = FALSE]
      sm$S[[k]] <- S[[k]] - SU %*% (t(SU) / ev$values[pos])
      sm$S[[k]] <- (sm$S[[k]] + t(sm$S[[k]])) / 2
      sm$rank[k] <- sm$rank[k] - sum(pos)
      # as in smoothCon(), but with the norms of the original penalties, so that
      # smoothing parameters keep their meaning
      scale_X <- norm(X, "I")^2
      sm$S <- Map(function(s, s0) s * scale_X / norm(s0), sm$S, S)
      sm$no.rescale <- TRUE
      # smoothCon() subtracts the number of constraints, but only the
      # unpenalized ones reduce the dimension of the null space
      sm$null.space.dim <- sm$null.space.dim + sum(pos)
    }
  }
  # nothing or only constant functions
  G <- X %*% U
  if (!ncol(G) || max(abs(sweep(G, 2, colMeans(G)))) < 1e-9 * max(abs(G))) {
    return(NULL)
  }

  C <- crossprod(G * tabulate(ind, nrow(X)), X)
  use <- rep(TRUE, ncol(X))
  if (inherits(sm, "t2.smooth")) {
    # only constrain the unpenalized coefficients, so that the penalties stay
    # diagonal. mgcv's separate constraints for prediction would require that
    # the linear predictor determines all penalized functions of t as well.
    use <- diag(sum_penalties(S)) == 0
    sm$Cp <- NULL
  }
  sm$C <- matrix(0, nrow(C), ncol(C))
  sm$C[, use] <- t(qr.Q(qr(t(C[, use, drop = FALSE]))))
  attr(sm$C, "always.apply") <- TRUE
  # as in mgcv, for standard errors that include the intercept
  sm$meanL1 <- if (is.null(L1)) sum(L) * nt / length(L) else L1
  sm
}

# Coefficients of all functions of t only in the span of a te() basis with
# margins t and x; NULL for other bases.
af_te_tfuns <- function(sm) {
  if (!inherits(sm, "tensor.smooth") || length(sm$margin) != 2) {
    return(NULL)
  }
  Kt <- ncol(sm$margin[[1]]$X)
  Xx <- sm$margin[[2]]$X
  # coefficients of the constant function of x
  one <- qr.coef(qr(Xx), rep(1, nrow(Xx)))
  if (
    anyNA(one) || max(abs(Xx %*% one - 1)) > 1e-8 ||
      Kt * ncol(Xx) != ncol(sm$X)
  ) {
    return(NULL)
  }
  diag(Kt) %x% one
}

# Coefficients of the unpenalized functions of t only, for any basis
af_unpenalized_tfuns <- function(sm, data) {
  none <- matrix(0, ncol(sm$X), 0)
  V <- if (length(sm$S)) {
    null_basis(sum_penalties(sm$S))
  } else {
    diag(ncol(sm$X))
  }
  range_t <- range(data[[sm$term[1]]])
  range_x <- range(data[[sm$term[2]]])
  if (inherits(sm, "dt.smooth")) {
    # Qtransform: evaluate the smooth on the quantile scale
    if (is.null(sm$QT)) {
      return(none)
    }
    range_x <- c(0, 1)
    class(sm) <- sm$xt$class
    sm$xt <- sm$xt$xt
  }
  if (!ncol(V)) {
    return(none)
  }
  # they do not change with x
  nx <- nt <- min(ceiling(2 * sqrt(ncol(sm$X))) + 10, 60)
  grid <- expand.grid(
    t = seq(range_t[1], range_t[2], length.out = nt),
    x = seq(range_x[1], range_x[2], length.out = nx)
  )
  names(grid) <- sm$term
  P <- mgcv::Predict.matrix(sm, grid) %*% V
  first <- rep(seq_len(nt), nx)
  V %*% null_basis(crossprod(P - P[first, , drop = FALSE]), max(crossprod(P)))
}

# Linear combinations of the functions of t in U with the same weighted sum for
# all curves, i.e. those confounded with the intercept
af_confounded <- function(U, X, L, ind, nt) {
  if (!ncol(U)) {
    return(U)
  }
  sums <- apply((X %*% U)[ind, , drop = FALSE] * L, 2, function(g) {
    rowSums(matrix(g, ncol = nt))
  })
  sums <- matrix(sums, ncol = ncol(U))
  U %*% null_basis(
    crossprod(sweep(sums, 2, colMeans(sums))),
    max(crossprod(sums))
  )
}

# Orthonormal basis of the null space of a symmetric, positive semidefinite A
null_basis <- function(A, scale = max(abs(A))) {
  ev <- eigen(A, symmetric = TRUE)
  ev$vectors[, ev$values <= 1e-12 * scale, drop = FALSE]
}

sum_penalties <- function(S) Reduce(`+`, lapply(S, function(s) s / norm(s)))
