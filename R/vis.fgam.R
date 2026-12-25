#' Visualization of FGAM objects
#'
#' Produces perspective or contour plot views of an estimated surface corresponding to \code{\link{af}}
#' terms fit using \code{\link{fgam}} or plots \dQuote{slices} of the estimated surface or estimated
#' second derivative surface with one of its arguments fixed and corresponding twice-standard error
#' \dQuote{Bayesian} confidence bands constructed using the method in Marra and Wood (2012).  See the details.
#' @param object an \code{fgam} object, produced by \code{\link{fgam}}
#' @param af.term character; the name of the functional predictor to be plotted.  Only important
#' if multiple \code{af} terms are fit.  Defaults to the first \code{af} term in \code{object$call}.
#' If there are several \code{af} terms for the same functional predictor, the first one is plotted
#' @param xval a number in the range of functional predictor to be plotted.  The surface will be plotted
#' with the first argument of the estimated surface fixed at this value. For terms fit with
#' \code{Qtransform = TRUE}, a number in [0, 1] on the quantile scale
#' @param tval a number in the domain of the functional predictor to be plotted.  The surface will be
#' plotted with the second argument of the estimated surface fixed at this value. Ignored if \code{xval}
#' is specified
#' @param deriv2 logical; if \code{TRUE}, plot the estimated second derivative of the surface with
#' respect to its first argument along with Bayesian confidence bands.  Only implemented for the
#' "slices" plot from either \code{xval} or \code{tval} being specified
#' @param theta numeric; viewing angle; see \code{\link[graphics]{persp}}
#' @param plot.type one of \code{"contour"} (to use \code{\link[lattice]{levelplot}}) or \code{"persp"}
#' (to use \code{\link[graphics]{persp}}).  Ignored if either \code{xval} or \code{tval} is specified
#' @param ticktype how to draw the tick marks if \code{plot.type="persp"}.  Defaults to \code{"detailed"}
#' @param ... other options to be passed to \code{\link[graphics]{persp}}, \code{\link[lattice]{levelplot}}, or
#' \code{\link[base]{plot}}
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
#' @return Called for its plots. For \code{plot.type="contour"}, the \code{trellis} object produced by
#' \code{\link[lattice]{levelplot}}. Otherwise, the plotted values are returned invisibly: for
#' \code{plot.type="persp"} a list with the grid values \code{x} and \code{t} and the matrix
#' \code{fit} of surface values (rows correspond to \code{x}); for the "slices" plots a data frame
#' with columns \code{x}, \code{t}, \code{fit}, \code{se}, \code{lower} and \code{upper}.
#' @references McLean, M. W., Hooker, G., Staicu, A.-M., Scheipl, F., and Ruppert, D. (2014). Functional
#' generalized additive models. \emph{Journal of Computational and Graphical Statistics}, \bold{23(1)},
#' pp. 249-269.
#'
#' Marra, G., and Wood, S. N. (2012) Coverage properties of confidence intervals for generalized
#' additive model components. \emph{Scandinavian Journal of Statistics}, \bold{39(1)}, pp. 53--74.
#'
#' Wabha, G. (1983) "Confidence intervals" for the cross-validated smoothing spline. \emph{Journal of the
#' Royal Statistical Society, Series B}, \bold{45(1)}, pp. 133--150.
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com}
#' @seealso \code{\link[mgcv]{vis.gam}}, \code{\link[mgcv]{plot.gam}}, \code{\link{fgam}}, \code{\link[graphics]{persp}},
#' \code{\link[lattice]{levelplot}}
#' @importFrom mgcv vis.gam predict.gam
#' @importFrom graphics persp
#' @export
#' @examples
#' ################# DTI Example #####################
#' data(DTI)
#'
#' ## only consider first visit and cases (since no PASAT scores for controls)
#' y <- DTI$pasat[DTI$visit==1 & DTI$case==1]
#' X <- DTI$cca[DTI$visit==1 & DTI$case==1,]
#'
#' ## remove samples containing missing data
#' ind <- rowSums(is.na(X))>0
#'
#' y <- y[!ind]
#' X <- X[!ind,]
#'
#' ## fit the fgam using FA measurements along corpus
#' ## callosum as functional predictor with PASAT as response
#' ## using 8 cubic B-splines for each marginal bases with
#' ## third order marginal difference penalties
#' ## specifying gamma>1 enforces more smoothing when using GCV
#' ## to choose smoothing parameters
#' fit <- fgam(y ~ af(X, k = c(8, 8), m = list(c(2, 3), c(2, 3)), bs = "ps"),
#'             gamma = 1.2)
#'
#' ## perspective and contour plot of the fitted surface
#' vis.fgam(fit)
#' if (requireNamespace("lattice", quietly = TRUE)) {
#'   vis.fgam(fit, plot.type = 'contour')
#' }
#'
#' ## similar to Figure 5 from McLean et al.
#' ## Bands seem too conservative in some cases
#' xval <- runif(1, min(fit$fgam$ft[[1]]$Xrange), max(fit$fgam$ft[[1]]$Xrange))
#' tval <- runif(1, min(fit$fgam$ft[[1]]$xind), max(fit$fgam$ft[[1]]$xind))
#' op <- par(mfrow = c(2, 2))
#' vis.fgam(fit, af.term = 'X', deriv2 = FALSE, xval = xval)
#' vis.fgam(fit, af.term = 'X', deriv2 = FALSE, tval = tval)
#' vis.fgam(fit, af.term = 'X', deriv2 = TRUE, xval = xval)
#' vis.fgam(fit, af.term = 'X', deriv2 = TRUE, tval = tval)
#' par(op)
vis.fgam=function(object, af.term, xval = NULL, tval = NULL, deriv2 = FALSE, theta = 50,
                  plot.type = "persp", ticktype = "detailed", ...){

  if(!length(object$fgam) | !length(object$fgam$where$where.af))
    stop('Model contains no af terms for plotting')

  ## the af terms of the model and the functional predictors they belong to
  afs <- object$fgam$ft[names(object$fgam$labelmap)[object$fgam$where$where.af]]
  afnames <- sapply(afs, function(x) sub('\\.omat$', '', x$xindname))
  if(missing(af.term))
    af.term <- afnames[1]
  af.ind <- match(af.term[1], afnames)
  if(is.na(af.ind))
    stop('The specified af.term is not valid')
  af <- afs[[af.ind]]
  af.term <- afnames[[af.ind]]

  ## the smooth for this af term and its coefficients
  smind <- which(sapply(object$smooth, function(sm){
    all(c(af$xindname, af$tindname) %in% sm$term) && sm$by == af$Lname
  }))
  if(!length(smind))
    stop('The specified af.term is not valid')
  sm <- object$smooth[[smind[1]]]

  vis_surface(object, sm, xname=af$xindname, tname=af$tindname,
              xlabel=tolower(af.term),
              Qtransform=isTRUE(af$Qtransform) | !is.null(sm$QT),
              xval=xval, tval=tval, deriv2=deriv2, theta=theta,
              plot.type=plot.type, ticktype=ticktype, ...)
}

## Evaluate and plot the surface F(x,t) of a bivariate smooth: common code of
## vis.fgam() and vis.pfr().
##   sm             the smooth, an element of object$smooth
##   xname, tname   its variables that are used as x and t
##   xlabel, tlabel their names in titles and axis labels
##   Qtransform     TRUE if the surface is a function of p = G_t(x)
##   t.horizontal   show t on the horizontal axis of the contour plot?
vis_surface <- function(object, sm, xname, tname, xlabel, tlabel = 't', Qtransform = FALSE,
                        xval = NULL, tval = NULL, deriv2 = FALSE, theta = 50,
                        plot.type = 'persp', ticktype = 'detailed',
                        t.horizontal = FALSE, ...){
  tind <- sm$first.para:sm$last.para

  ## with a quantile transformation the surface is a function of p = G_t(x):
  ## af_old() stores p in the model frame, af() transforms within the smooth
  if(!is.null(sm$QT)){
    Xrange <- c(0, 1)
    sm <- untransformed_smooth(sm)
  }else{
    Xrange <- range(object$model[[xname]])
  }
  trange <- range(object$model[[tname]])

  ## design matrix of F(x,t) at the points (xvals, tvals)
  afmat <- function(xvals, tvals){
    newdata <- data.frame(xvals, tvals)
    names(newdata) <- c(xname, tname)
    if(sm$by != 'NA')
      newdata[[sm$by]] <- if(is.null(sm$by.level)) 1 else sm$by.level
    mgcv::PredictMat(sm, newdata)
  }

  if(Qtransform){
    mtitle <- bquote(paste(hat(F),'(p,',.(tlabel),'),   p=',hat(G)[.(tlabel)],'(',.(xlabel),')',sep=''))
  }else{
    mtitle <- bquote(paste(hat(F),'(',.(xlabel),',',.(tlabel),')',sep=''))
  }

  if(!(length(tval)+length(xval))){
    nfine <- ifelse(plot.type=='persp', 30, 51)
    tvals <- seq(trange[1],trange[2],l=nfine)
    xvals <- seq(Xrange[1],Xrange[2],l=nfine)
    newdata <- expand.grid(xvals,tvals)
    preds <- drop(afmat(newdata[[1]], newdata[[2]])%*%object$coefficients[tind])

    if(plot.type=='persp' ){
      # not making use of vis.gam because it plots the linear predictor
      z <- matrix(preds, nfine, nfine)
      zfacet <- (z[-1,-1]+z[-1,-nfine]+z[-nfine,-1]+z[-nfine,-nfine])/4
      cols <- rev(heat.colors(100))[cut(zfacet,100,labels=FALSE,include.lowest=TRUE)]
      args <- list(x=xvals,y=tvals,z=z,theta=theta,ticktype=ticktype,col=cols,
                   xlab=paste('\n',ifelse(Qtransform,'p',xlabel),sep=''),ylab=paste('\n',tlabel,sep=''),
                   zlab='',main=as.expression(mtitle))
      dots <- list(...)
      args[names(dots)] <- dots
      do.call(persp, args)
      invisible(list(x=xvals,t=tvals,fit=z))

    }else if(plot.type=='contour'){
      check_suggested("lattice", "plot.type = \"contour\"")
      # not making use of vis.gam because want colour key/legend
      newX <- newdata[[1]]
      newot <- newdata[[2]]
      xlab=ifelse(Qtransform,'p',xlabel)
      if(t.horizontal){
        lattice::levelplot(preds~newot*newX,contour=TRUE,labels=TRUE,pretty=TRUE,ylab=xlab,xlab=tlabel,
                  col.regions=rev(heat.colors(100)),main=as.expression(mtitle),...)
      }else{
        lattice::levelplot(preds~newX*newot,contour=TRUE,labels=TRUE,pretty=TRUE,ylab=tlabel,xlab=xlab,
                  col.regions=rev(heat.colors(100)),main=as.expression(mtitle),...)
      }

    }else{
      stop('plot.type must be "persp" or "contour"')
    }
  }else{
    if(length(xval)+length(tval)>1){
      warning('Specify only one value for either xval or tval.  Only first specified value will be used')
      if(length(xval)){
        xval=xval[1]
        tval=NULL
      }else{
        tval=tval[1]
      }
    }
    nfine <- 200
    afterm <- ifelse(Qtransform, 'p', xlabel)

    if(length(xval)){
      tvals <- seq(trange[1],trange[2],l=nfine)
      xvals <- rep(xval,l=nfine)
      xlab=tlabel
      x=tvals
      if(!deriv2){
        main=bquote(paste(hat(F)(.(round(xval,3)),.(tlabel)),' by ',.(tlabel),sep=''))
        ylab=bquote(paste(hat(F)(.(round(xval,3)),.(tlabel)),sep=''))
      }else{
        main=bquote(paste(frac(partialdiff^2,partialdiff*.(afterm)^2)*hat('F')(.(afterm),.(tlabel)),
                          '|',phantom()[.(afterm)==.(round(xval,3))],' by ',.(tlabel),sep=''))
        ylab=bquote(paste(frac(partialdiff^2,partialdiff*.(afterm)^2)*hat('F')(.(afterm),.(tlabel)),
                                       '|',phantom()[.(afterm)==.(round(xval,3))],sep=''))
      }
    }else{ #t fixed
      tvals <- rep(tval,nfine)
      xvals <- seq(Xrange[1],Xrange[2],l=nfine)
      xlab=afterm
      x=xvals
      if(!deriv2){
        main=bquote(paste(hat(F)(.(afterm),.(round(tval,3))),' by ',.(afterm),sep=''))
        ylab=bquote(paste(hat(F)(.(afterm),.(round(tval,3))),sep=''))
      }else{
        main=bquote(paste(frac(partialdiff^2,partialdiff*.(afterm)^2)*hat('F')(.(afterm),.(round(tval,3))),' by ',.(afterm),sep=''))
        ylab=bquote(paste(frac(partialdiff^2,partialdiff*.(afterm)^2)*hat('F')(.(afterm),.(round(tval,3))),sep=''))
      }

    }

    Vp <- object$Vp
    lpmat <- matrix(0,nfine,ncol(Vp))
    if(!deriv2){
      ## as for plot.gam(..., seWithMean = TRUE): for a centred term the
      ## columns of all other terms are set to their means to include the
      ## uncertainty about the overall mean
      if(isTRUE(attr(sm,'nCons')>0)){
        cmX <- object$cmX
        if(length(cmX) < ncol(Vp)) cmX <- c(cmX,rep(0,ncol(Vp)-length(cmX)))
        lpmat <- matrix(cmX,nfine,ncol(Vp),byrow=TRUE)
        if(!is.null(sm$meanL1)) lpmat <- lpmat/sm$meanL1
      }
      lpmat[,tind] <- afmat(xvals, tvals)
    }else{
      ## central second differences in x, kept inside of the range of x
      eps <- 1e-3*diff(Xrange) ## finite difference interval
      xmid <- pmin(pmax(xvals,Xrange[1]+eps),Xrange[2]-eps)
      lpmat[,tind] <- (afmat(xmid+eps, tvals)-2*afmat(xmid, tvals)+
                         afmat(xmid-eps, tvals))/eps^2
    }

    preds <- drop(lpmat[,tind,drop=FALSE]%*%object$coefficients[tind])
    se.preds <- pmax(0,rowSums(lpmat%*%Vp*lpmat))^.5
    ucl <- preds+2*se.preds
    lcl <- preds-2*se.preds
    ylim <- range(ucl,lcl,preds)

    par(mar=c(5.1,5.7,4.1,0.5))
    plot(x=x,preds,ylim=ylim,type='l',main=main,ylab=ylab,xlab=xlab,...)
    lines(x,ucl,col=2,lty=2)
    lines(x,lcl,col=2,lty=2)
    if(deriv2)
      abline(h=0,lty=2)
    invisible(data.frame(x=xvals,t=tvals,fit=preds,se=se.preds,lower=lcl,upper=ucl))
  }
}

## The smooth within an af(..., Qtransform = TRUE) term: a function of t and of
## the quantiles p = G_t(x) themselves, without the transformation of x to p.
untransformed_smooth <- function(sm){
  class(sm) <- sm$xt$class
  sm$xt <- sm$xt$xt
  sm$QT <- NULL
  sm
}
