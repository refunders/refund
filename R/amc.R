##' Additive model with constraints
##'
##' An internal function, called by \code{fosr()}, that fits additive models
##' with linear constraints via a call to \code{\link[mgcv]{gam}} or
##' \code{\link[mgcv]{bam}} in the \pkg{mgcv} package.
##'
##' The additive model is fitted using \code{\link[mgcv]{gam}}, unless there
##' are more than 10000 responses; in that case \code{\link[mgcv]{bam}} is
##' used.
##'
##' @param y response vector.
##' @param Xmat design matrix.
##' @param S list of penalty matrices, each of dimension \code{ncol(Xmat)}
##' times \code{ncol(Xmat)}. All of them are used, each with its own smoothing
##' parameter.
##' @param gam.method smoothing parameter selection method, passed to
##' \code{\link[mgcv]{gam}} or \code{\link[mgcv]{bam}} as \code{method}:
##' "REML" for restricted maximum likelihood, "GCV.Cp" for generalized
##' cross-validation. The criterion is the same for both fitting functions; in
##' particular, "REML" is not replaced by the default "fREML" of \code{bam}. The
##' exception is "GACV.Cp", which does not work reliably in \code{bam} for
##' Gaussian responses and is replaced by the nearly identical "GCV.Cp" there.
##' Irrelevant if \code{lambda} is given.
##' @param C matrix of linear constraints.  Dimension should be number of
##' constraints times \code{ncol(Xmat)}.
##' @param lambda vector of smoothing parameter values, one for each element
##' of \code{S}.  If \code{NULL}, the smoothing parameter(s) will be estimated.
##' @param method the \code{method} argument for \code{gam} or \code{bam}, if
##' different from \code{gam.method}, e.g. "fREML".
##' @param \dots other arguments, passed to \code{\link[mgcv]{gam}} or
##' \code{\link[mgcv]{bam}}.
##' @return A list with the following elements: \item{gam}{the \code{gam}
##' object returned by \code{gam} or \code{bam}.}
##' \item{coefficients}{coefficients with respect to design matrix \code{Xmat},
##' derived from the \code{gam()} fit.} \item{Vp, GinvXt}{outputs used by
##' \code{fosr}.} \item{method}{the smoothing parameter selection method
##' that was passed to \code{gam} or \code{bam}.}
##' @author Philip Reiss \email{phil.reiss@@nyumc.org}
##' @seealso \code{\link{fosr}}
##' @keywords internal
##' @importFrom mgcv bam gam
##' @importFrom MASS ginv
amc <- function(y, Xmat, S, gam.method='REML', C=NULL, lambda=NULL,
                method=gam.method, ...) {
  n.p = length(S)
  stopifnot( is.null(lambda) | length(lambda)==n.p )
  if (!is.null(C)) {
    # The following is based on Wood (2006), p. 186
    n.con = dim(C)[1]
    Z. = qr.Q(qr(t(C)), complete=TRUE)[ , -(1:n.con), drop=FALSE]
    Xmat. = Xmat %*% Z.
    S. = lapply(S, function(Si) crossprod(Z., Si %*% Z.))
  } else {
    Z. = diag(ncol(Xmat))
    Xmat. = Xmat
    S. = S
  }
  # paraPen needs all penalties for Xmat. in a single list, with the
  # (optional) fixed smoothing parameters as its element 'sp'
  S.pp = unname(S.)
  if (!is.null(lambda)) S.pp$sp = lambda

  use.bam = length(y) > 10000
  fitter = if (use.bam) bam else gam
  # bam's GACV.Cp selects smoothing parameters close to 0 for gaussian responses
  if (use.bam && method == "GACV.Cp") method = "GCV.Cp"
  fitobj = fitter(y ~ Xmat.-1, paraPen=list(Xmat.=S.pp), method=method, ...)

  lambdavec = if (!is.null(lambda)) {
    lambda
  } else if (!is.null(fitobj$full.sp)) fitobj$full.sp else fitobj$sp
  fullpen = 0
  for (i in 1:n.p) fullpen = fullpen + lambdavec[i] * S.[[i]]
  XtX.pen = crossprod(Xmat.) + fullpen
  GinvXT <- try(Z. %*% solve(XtX.pen, t(Xmat.)), silent=TRUE)
  if (inherits(GinvXT, "try-error")) {
    warning(" 'X'X + penalty' is numerically rank-deficient.")
    GinvXT <- Z. %*% ginv(XtX.pen) %*% t(Xmat.)
  }

  list(gam = fitobj,
    coefficients = Z. %*% fitobj$coef,
    Vp = Z. %*% fitobj$Vp %*% t(Z.),
    GinvXT = GinvXT,
    method = method)
}

