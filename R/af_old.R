#' Construct an FGAM regression term
#'
#' Defines a term \eqn{\int_{T}F(X_i(t),t)dt} for inclusion in an \code{mgcv::gam}-formula (or
#' \code{\link[mgcv]{bam}} or \code{\link[mgcv]{gamm}} or \code{gamm4:::gamm}) as constructed by
#' \code{\link{fgam}}, where \eqn{F(x,t)}$ is an unknown smooth bivariate function and \eqn{X_i(t)}
#' is a functional predictor on the closed interval \eqn{T}. Defaults to a cubic tensor product
#' B-spline with marginal second-order difference penalties for estimating \eqn{F(x,t)}.  The
#' functional predictor must be fully observed on a regular grid
#' @param X an \code{N} by \code{J=ncol(argvals)} matrix of function evaluations
#' \eqn{X_i(t_{i1}),., X_i(t_{iJ}); i=1,.,N.}
#' @param argvals matrix (or vector) of indices of evaluations of \eqn{X_i(t)}; i.e. a matrix with
#' \emph{i}th row \eqn{(t_{i1},.,t_{iJ})}
#' @param xind Same as argvals. It will discard this argument in the next version of refund.
#' @param basistype defaults to \code{"te"}, i.e. a tensor product spline to represent \eqn{F(x,t)} Alternatively,
#' use \code{"s"} for bivariate basis functions (see \code{\link[mgcv]{s}}) or \code{"t2"} for an alternative
#' parameterization of tensor product splines (see \code{\link[mgcv]{t2}})
#' @param integration Numerical integration method. The default \code{"simpson"}
#'   uses composite Simpson weights on equally spaced grids, with the 3/8 rule
#'   on the last three intervals for even grid sizes of at least four.
#'   If any curve has a grid that is not equally spaced, the trapezoidal rule is
#'   used instead, with a message.
#'   The deprecated \code{"simpson_legacy"} reproduces the weights used through
#'   refund 0.1-40. A supplied \code{L} overrides the integration rule.
#' @param splinepars optional arguments specifying options for representing and penalizing the
#' function \eqn{F(x,t)}. Defaults to a cubic tensor product B-spline with marginal second-order
#' difference penalties, i.e. \code{list(bs="ps", m=list(c(2, 2), c(2, 2))}, see \code{\link[mgcv]{te}} or
#' \code{\link[mgcv]{s}} for details
#' @param presmooth logical; if true, the functional predictor is pre-smoothed prior to fitting; see
#' \code{\link[fda]{smooth.basisPar}}
#' @param Xrange numeric; range to use when specifying the marginal basis for the \emph{x}-axis.  It may
#' be desired to increase this slightly over the default of \code{range(X)} if concerned about predicting
#' for future observed curves that take values outside of \code{range(X)}
#' @param Qtransform logical; should the functional be transformed using the empirical cdf and
#' applying a quantile transformation on each column of \code{X} prior to fitting?  This ensures
#' \code{Xrange=c(0,1)}.  If \code{Qtransform=TRUE} and \code{presmooth=TRUE}, presmoothing is done prior
#' to transforming the functional predictor
#' @param L optional weight matrix for the linear functional
#' @return A list with the following entries:
#' \enumerate{
#' \item \code{call} - a \code{"call"} to \code{te} (or \code{s}, \code{t2}) using the appropriately
#' constructed covariate and weight matrices.
#' \item \code{argvals} - the \code{argvals} argument supplied to \code{af}
#' \item \code{L}-the  matrix of weights used for the integration
#' \item \code{xindname} - the name used for the functional predictor variable in the \code{formula} used by \code{mgcv}.
#' \item \code{tindname} - the name used for \code{argvals} variable in the \code{formula} used by \code{mgcv}
#' \item \code{Lname} - the name used for the \code{L} variable in the \code{formula} used by \code{mgcv}
#' \item \code{presmooth} - the \code{presmooth} argument supplied to \code{af}
#' \item \code{Qtranform} - the \code{Qtransform} argument supplied to \code{af}
#' \item \code{Xrange} - the \code{Xrange} argument supplied to \code{af}
#' \item \code{ecdflist} - a list containing one empirical cdf function from applying \code{\link[stats]{ecdf}}
#' to each (possibly presmoothed) column of \code{X}.  Only present if \code{Qtransform=TRUE}
#' \item \code{Xfd} - an \code{fd} object from presmoothing the functional predictors using
#' \code{\link[fda]{smooth.basisPar}}.  Only present if \code{presmooth=TRUE}.  See \code{\link[fda]{fd}}.
#' }
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com} and Fabian Scheipl
#' @references McLean, M. W., Hooker, G., Staicu, A.-M., Scheipl, F., and Ruppert, D. (2014). Functional
#' generalized additive models. \emph{Journal of Computational and Graphical Statistics}, \bold{23 (1)},
#' pp. 249-269.
#' @seealso \code{\link{fgam}}, \code{\link{lf}}, mgcv's \code{\link[mgcv]{linear.functional.terms}},
#' \code{\link{fgam}} for examples
#' @importFrom stats ecdf approxfun
#' @importFrom fda int2Lfd smooth.basisPar eval.fd create.bspline.basis
#' @importFrom utils modifyList getFromNamespace
#' @export

af_old <- function(
  X,
  argvals = seq(0, 1, l = ncol(X)),
  xind = NULL,
  basistype = c("te", "t2", "s"),
  integration = c("simpson", "trapezoidal", "riemann", "simpson_legacy"),
  L = NULL,
  splinepars = list(
    bs = "ps",
    k = c(min(ceiling(nrow(X) / 5), 20), min(ceiling(ncol(X) / 5), 20)),
    m = list(c(2, 2), c(2, 2))
  ),
  presmooth = TRUE,
  Xrange = range(X),
  Qtransform = FALSE
) {
  stop_if_fd(X, "af_old")
  if (!is.null(xind)) {
    argvals = xind
    cat(
      "Warnings: xind argument is renamed as argvals and will not be supported
        in the next version of refund."
    )
  }

  xind = argvals
  n = nrow(X)
  nt = ncol(X)
  basistype <- match.arg(basistype)
  integration <- match_pfr_integration(integration)
  if (is.null(splinepars$bs)) splinepars$bs <- 'ps'
  if (is.null(splinepars$k))
    splinepars$k <- c(
      min(ceiling(nrow(X) / 5), 20),
      min(ceiling(ncol(X) / 5), 20)
    )
  if (is.null(splinepars$m)) splinepars$m = list(c(2, 2), c(2, 2))

  xindname <- paste(deparse(substitute(X)), ".omat", sep = "")
  tindname <- paste(deparse(substitute(X)), ".tmat", sep = "")
  Lname <- paste("L.", deparse(substitute(X)), sep = "")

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
      norder = splinepars$m[[2]][1] + 2,
      breaks = NULL
    )

    # pre-smooth functional predictor
    temp <- smooth.basisPar(t(xind), t(X), bbt, int2Lfd(splinepars$m[[2]][2]))
    Xfd <- temp$fd
    Xfd$y2cMap <- temp$y2cMap
    X <- t(sapply(1:n, function(i) {
      eval.fd(xind[i, ], Xfd[i])
    }))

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

  ecdf = NULL
  if (Qtransform) {
    Xrange <- c(0, 1)
    # need to keep ecdf's of the untransformed data for prediction later; they
    # return the ranks below for the original data
    ecdflist <- lapply(seq_len(nt), function(j) af_old_ecdf(X[, j]))
    X <- apply(X, 2, function(x) {
      (rank(x) - 1) / (length(x) - 1)
    })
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

  data <- list(X, xind, L)
  names(data) <- c(xindname, tindname, Lname)
  splinefun <- as.symbol(basistype)
  frmls <- formals(getFromNamespace(deparse(splinefun), ns = "mgcv"))
  frmls <- modifyList(frmls[names(frmls) %in% names(splinepars)], splinepars)
  call <- as.call(c(
    list(
      splinefun,
      x = as.symbol(substitute(xindname)),
      z = as.symbol(substitute(tindname)),
      by = as.symbol(substitute(Lname))
    ),
    frmls
  ))
  res <- list(
    call = unpenalized_call(call),
    data = data,
    xind = xind[1, ],
    L = L,
    xindname = xindname,
    tindname = tindname,
    Lname = Lname,
    Qtransform = Qtransform,
    presmooth = presmooth,
    Xrange = Xrange
  )
  if (Qtransform) res$ecdflist <- ecdflist
  if (presmooth) res$Xfd <- Xfd
  return(res)
}

# Empirical cdf of x that is (rank(x) - 1) / (length(x) - 1) at the data and
# interpolates linearly in between, as in getTF("QTransform")
af_old_ecdf <- function(x) {
  p <- (rank(x) - 1) / (length(x) - 1)
  if (length(unique(x)) == 1) {
    p <- p[1]
    return(function(v) rep(p, length(v)))
  }
  approxfun(x, p, rule = 2, ties = mean)
}

# Quantiles of new curves for an af_old(Qtransform = TRUE) term
af_old_newdata <- function(term, X) {
  # terms set up by earlier versions stored the ecdfs of the quantiles
  if (inherits(term$ecdflist[[1]], "ecdf")) {
    stop(
      "Prediction for new data needs an af() term with Qtransform = TRUE set up ",
      "by the current version of refund; please refit the model."
    )
  }
  for (j in seq_len(ncol(X))) X[, j] <- term$ecdflist[[j]](X[, j])
  X
}
