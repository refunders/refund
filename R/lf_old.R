#' Construct an FLM regression term
#'
#' Defines a term \eqn{\int_{T}\beta(t)X_i(t)dt} for inclusion in an \code{\link[mgcv]{gam}}-formula
#' (or \code{\link[mgcv]{bam}} or \code{\link[mgcv]{gamm}} or \code{\link[gamm4]{gamm4}}) as constructed by
#' \code{\link{fgam}}, where \eqn{\beta(t)} is an unknown coefficient function and \eqn{X_i(t)}
#' is a functional predictor on the closed interval \eqn{T}. Defaults to a cubic B-spline with
#' second-order difference penalties for estimating \eqn{\beta(t)}.  The functional predictor must
#' be fully observed on a regular grid.
#' @param X an \code{N} by \code{J=ncol(argvals)} matrix of function evaluations
#' \eqn{X_i(t_{i1}),., X_i(t_{iJ}); i=1,.,N.}
#' @param argvals matrix (or vector) of indices of evaluations of \eqn{X_i(t)}; i.e. a matrix with
#' \emph{i}th row \eqn{(t_{i1},.,t_{iJ})}
#' @param xind same as argvals. It will not be supported in the next version of refund.
#' @param integration Numerical integration method. The default \code{"simpson"}
#'   uses composite Simpson weights on equally spaced grids, with the 3/8 rule
#'   on the last three intervals for even grid sizes of at least four.
#'   If any curve has a grid that is not equally spaced, the trapezoidal rule is
#'   used instead, with a message.
#'   The deprecated \code{"simpson_legacy"} reproduces the weights used through
#'   refund 0.1-40. A supplied \code{L} overrides the integration rule.
#' @param L an optional \code{N} by \code{ncol(argvals)} matrix giving the weights for the numerical
#' integration over \code{t}
#' @param splinepars optional arguments specifying options for representing and penalizing the
#' functional coefficient \eqn{\beta(t)}. Defaults to a cubic B-spline with second-order difference
#' penalties, i.e. \code{list(bs="ps", m=c(2, 1))} See \code{\link[mgcv]{te}} or \code{\link[mgcv]{s}} for details
#' @param presmooth logical; if true, the functional predictor is pre-smoothed prior to fitting.  See
#' \code{\link[fda]{smooth.basisPar}}
#' @return a list with the following entries
#' \enumerate{
#' \item \code{call} - a \code{call} to \code{te} (or \code{s}, \code{t2}) using the appropriately
#' constructed covariate and weight matrices
#' \item \code{argvals} - the \code{argvals} argument supplied to \code{lf}
#' \item \code{L} - the  matrix of weights used for the integration
#' \item{xindname} - the name used for the functional predictor variable in the \code{formula}
#' used by \code{mgcv}
#' \item \code{tindname} - the name used for \code{argvals} variable in the \code{formula} used by \code{mgcv}
#' \item \code{LXname} - the name used for the \code{L} variable in the \code{formula} used by \code{mgcv}
#' \item \code{presmooth} - the \code{presmooth} argument supplied to \code{lf}
#' \item \code{Xfd} - an \code{fd} object from presmoothing the functional predictors using
#' \code{\link[fda]{smooth.basisPar}}.  Only present if \code{presmooth=TRUE}.  See \code{\link[fda]{fd}}
#' }
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com} and Fabian Scheipl
#' @seealso \code{\link{fgam}}, \code{\link{af}}, mgcv's \code{\link[mgcv]{linear.functional.terms}},
#' \code{\link{fgam}} for examples
#' @importFrom fda create.bspline.basis smooth.basisPar eval.fd
#' @importFrom utils getFromNamespace modifyList
#' @export
lf_old <- function(
  X,
  argvals = seq(0, 1, l = ncol(X)),
  xind = NULL,
  integration = c("simpson", "trapezoidal", "riemann", "simpson_legacy"),
  L = NULL,
  splinepars = list(bs = "ps", k = min(ceiling(n / 4), 40), m = c(2, 2)),
  presmooth = TRUE
) {
  stop_if_fd(X, "lf_old")
  if (!is.null(xind)) {
    cat(
      "Argument xind is placed by argvals. xind will not be supported in the next
        version of refund."
    )
    argvals = xind
  }
  xind = argvals

  n = nrow(X)
  nt = ncol(X)
  integration <- match_pfr_integration(integration)
  if (is.null(splinepars$bs)) splinepars$bs <- 'ps'
  if (is.null(splinepars$k)) splinepars$k <- min(ceiling(n / 4), 40)
  if (is.null(splinepars$m)) splinepars$m = c(2, 2)

  tindname <- paste(deparse(substitute(X)), ".tmat", sep = "")
  LXname <- paste("L.", deparse(substitute(X)), sep = "")
  basistype = "s"

  if (is.null(dim(xind))) {
    xind <- t(xind)
    stopifnot(ncol(xind) == nt)
    if (nrow(xind) == 1) {
      xind <- matrix(as.vector(xind), nrow = n, ncol = nt, byrow = T)
    }
    stopifnot(nrow(xind) == n)
  }

  Xfd = NULL
  if (presmooth) {
    bbt = create.bspline.basis(
      rangeval = range(xind),
      nbasis = ceiling(nt / 4),
      norder = splinepars$m[1] + 2,
      breaks = NULL
    )

    # pre-smooth functional predictor
    temp <- smooth.basisPar(t(xind), t(X), bbt, int2Lfd(splinepars$m[2]))
    Xfd <- temp$fd
    Xfd$y2cMap <- temp$y2cMap
    X <- t(sapply(1:n, function(i) {
      eval.fd(xind[i, ], Xfd[i])
    }))
  }

  if (!is.null(L)) {
    stopifnot(nrow(L) == n, ncol(L) == nt)
  } else {
    integration <- irregular_grid_rule(
      integration,
      is_irregular_grid(xind),
      sub("\\.tmat$", "", tindname)
    )
    L <- compute_integration_weights(xind, integration)
  }
  LX <- L * X
  data <- list(xind, LX)
  names(data) <- c(tindname, LXname)
  splinefun <- as.symbol(basistype)
  frmls <- formals(getFromNamespace(deparse(splinefun), ns = "mgcv"))
  frmls <- modifyList(frmls[names(frmls) %in% names(splinepars)], splinepars)
  call <- as.call(c(
    list(
      splinefun,
      x = as.symbol(substitute(tindname)),
      by = as.symbol(substitute(LXname))
    ),
    frmls
  ))
  res <- list(
    call = unpenalized_call(call),
    data = data,
    xind = xind[1, ],
    L = L,
    tindname = tindname,
    LXname = LXname,
    presmooth = presmooth
  )
  if (presmooth) res$Xfd <- Xfd
  return(res)
}
