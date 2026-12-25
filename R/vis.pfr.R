#' Visualization of PFR objects
#'
#' Produces perspective or contour plot views of an estimated surface corresponding
#' smooths over two or more dimensions. Alternatively plots \dQuote{slices} of the
#' estimated surface or estimated second derivative surface with one of its arguments fixed.
#' Corresponding twice-standard error \dQuote{Bayesian} confidence bands are
#' constructed using the method in Marra and Wood (2012). See the details.
#'
#' @param object a \code{pfr} object, produced by \code{\link{pfr}}
#' @param select index for the smooth term to be plotted, according to its position
#'   in the model formula (and in \code{object$smooth}). Not needed if only one
#'   multivariate term is present.
#   Can be entered as an integer index, or as a
#   character string containing the name of the functional predictor to be plotted.
#' @param xval a number in the range of functional predictor to be plotted.  The surface will be plotted
#'   with the first argument of the estimated surface fixed at this value. For terms fit with
#'   \code{Qtransform = TRUE}, a number in [0, 1] on the quantile scale
#' @param tval a number in the domain of the functional predictor to be plotted.  The surface will be
#'   plotted with the second argument of the estimated surface fixed at this value. Ignored if \code{xval}
#'   is specified.
#' @param deriv2 logical; if \code{TRUE}, plot the estimated second derivative of the
#'   surface with respect to its first argument along with
#'   Bayesian confidence bands.  Only implemented for the "slices" plot from either \code{xval} or
#'   \code{tval} being specified
#' @param theta numeric; viewing angle; see \code{\link[graphics]{persp}}
#' @param plot.type one of \code{"contour"} (to use \code{\link[lattice]{levelplot}}) or \code{"persp"}
#'   (to use \code{\link[graphics]{persp}}).  Ignored if either \code{xval} or \code{tval} is specified
#' @param ticktype how to draw the tick marks if \code{plot.type="persp"}.  Defaults to \code{"detailed"}
#' @param ... other options to be passed to \code{\link[graphics]{persp}}, \code{\link[lattice]{levelplot}}, or
#'   \code{\link[base]{plot}}
#'
#' @details The confidence bands used when plotting slices of the estimated surface or second derivative
#' surface are the ones proposed in Marra and Wood (2012).  These are a generalization of the "Bayesian"
#' intervals of Wahba (1983) with an adjustment for the uncertainty about the model intercept. The
#' estimated covariance matrix of the model parameters is obtained from assuming a particular Bayesian
#' model on the parameters.
#'
#' What is plotted is the estimate of the surface \eqn{F(x,t)} itself, i.e., without the intercept
#' and the other terms of the model. If the integration weights sum to the same value for each
#' observation (the default), the term \eqn{\int F(X_i(t),t)dt} is subject to a sum-to-zero
#' constraint over the observations, as other smooth terms in \code{\link[mgcv]{gam}}.
#' The surface is evaluated over the range of the observed values of the functional predictor and
#' its argument. For terms fit with \code{Qtransform = TRUE} in \code{\link{af}}, the first argument
#' of the surface is the quantile \eqn{p = G_t(x)} of the functional predictor at \eqn{t}, and the
#' surface is plotted for \eqn{p} in [0, 1].
#'
#' The bands for the second derivative use central second differences of the surface and do not
#' include uncertainty about the intercept, which does not affect derivatives.
#'
#' For other smooths of two variables, e.g. from \code{\link{lf.vd}} or \code{te()}, the second variable
#' of the smooth (see \code{object$smooth[[select]]$term}) takes the role of \eqn{x} and the first one
#' the role of \eqn{t}.
#'
#' @return Called for its plots. For \code{plot.type="contour"}, the \code{trellis} object produced by
#' \code{\link[lattice]{levelplot}}. Otherwise, the plotted values are returned invisibly: for
#' \code{plot.type="persp"} a list with the grid values \code{x} and \code{t} and the matrix
#' \code{fit} of surface values (rows correspond to \code{x}); for the "slices" plots a data frame
#' with columns \code{x}, \code{t}, \code{fit}, \code{se}, \code{lower} and \code{upper}.
#' @references
#' McLean, M. W., Hooker, G., Staicu, A.-M., Scheipl, F., and Ruppert, D. (2014). Functional
#' generalized additive models. \emph{Journal of Computational and Graphical Statistics}, \bold{23(1)},
#' pp. 249-269.
#'
#' Marra, G., and Wood, S. N. (2012) Coverage properties of confidence intervals for generalized
#' additive model components. \emph{Scandinavian Journal of Statistics}, \bold{39(1)}, pp. 53--74.
#'
#' Wabha, G. (1983) "Confidence intervals" for the cross-validated smoothing spline. \emph{Journal of the
#' Royal Statistical Society, Series B}, \bold{45(1)}, pp. 133--150.
#'
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com}
#' @seealso \code{\link[mgcv]{vis.gam}}, \code{\link[mgcv]{plot.gam}}, \code{\link{pfr}}, \code{\link[graphics]{persp}},
#'   \code{\link[lattice]{levelplot}}
#' @importFrom mgcv vis.gam predict.gam
#' @importFrom graphics persp
#' @export
#'
#' @examples
#' ################# DTI Example #####################
#' data(DTI)
#'
#' ## only consider first visit and cases (since no PASAT scores for controls),
#' ## and remove missing data
#' DTI <- DTI[DTI$visit==1 & DTI$case==1 & complete.cases(DTI$cca),]
#'
#' ## Fit the PFR using FA measurements along corpus
#' ## callosum as functional predictor with PASAT as response
#' ## using 8 cubic B-splines for each marginal bases with
#' ## third order marginal difference penalties.
#' ## Specifying gamma>1 enforces more smoothing when using GCV
#' ## to choose smoothing parameters
#' fit <- pfr(pasat ~ af(cca, basistype="te", k=c(8,8), m=list(c(2,3),c(2,3)), bs="ps"),
#'            method="GCV.Cp", gamma=1.2, data=DTI)
#'
#' ## contour plot of the fitted surface
#' if (requireNamespace("lattice", quietly = TRUE)) {
#'   vis.pfr(fit, plot.type='contour')
#' }
#'
#' ## similar to Figure 5 from McLean et al.
#' ## Bands seem too conservative in some cases
#' xval <- runif(1, min(fit$pfr$ft[[1]]$Xrange), max(fit$pfr$ft[[1]]$Xrange))
#' tval <- runif(1, min(fit$pfr$ft[[1]]$xind), max(fit$pfr$ft[[1]]$xind))
#' par(mfrow=c(2, 2))
#' vis.pfr(fit, deriv2=FALSE, xval=xval)
#' vis.pfr(fit, deriv2=FALSE, tval=tval)
#' vis.pfr(fit, deriv2=TRUE, xval=xval)
#' vis.pfr(fit, deriv2=TRUE, tval=tval)

vis.pfr=function(object, select=1, xval = NULL, tval = NULL, deriv2 = FALSE, theta = 50,
                  plot.type = "persp", ticktype = "detailed", ...){

  trm.dim <- sapply(object$smooth, function(x) x$dim)
  n.mv <- sum(trm.dim>1)
  if (!all(length(object$pfr), length(object$smooth), n.mv>0))
    stop('Model contains no smooth terms for visualization')
  if (!(select %in% seq_along(object$smooth)))
    stop('\"select\" must be the index of a smooth term of the model')

  if (!(object$smooth[[select]]$dim > 1)) {
    if (select==1 & n.mv==1) {
      select <- which(trm.dim>1)
    } else {
      stop('Term indicated by \"select\" is not a multivariate smooth')
    }
  }
  smooth.i <- object$smooth[[select]]
  if (smooth.i$dim > 2)
    stop('Only smooths of two variables can be plotted')

  ## af() and af_old() terms use different orders of the arguments
  xpos <- grep('\\.omat$', smooth.i$term)
  is.af <- length(xpos) == 1
  if (!is.af) xpos <- 2
  xname <- smooth.i$term[xpos]

  ## af_old() terms contain the quantiles themselves
  Qtransform <- !is.null(smooth.i$QT) || any(unlist(lapply(object$pfr$ft, function(x)
    isTRUE(x$Qtransform) && x$xindname == xname && x$Lname == smooth.i$by)))

  vis_surface(object, smooth.i, xname=xname, tname=smooth.i$term[3 - xpos],
              xlabel=modify_nm(xname),
              tlabel=if (is.af) 't' else modify_nm(smooth.i$term[3 - xpos]),
              Qtransform=Qtransform, xval=xval, tval=tval, deriv2=deriv2,
              theta=theta, plot.type=plot.type, ticktype=ticktype,
              t.horizontal=TRUE, ...)
}

modify_nm <- function(x) {
  x <- gsub("\\.omat", "", x)
  x <- gsub("tmat", "argvals", x)
  x
}
