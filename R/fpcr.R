##' Functional principal component regression
##'
##' Implements functional principal component regression (Reiss and Ogden,
##' 2007, 2010) for generalized linear models with scalar responses and
##' functional predictors.
##'
##' One-dimensional functional predictors can be given either in functional
##' data object form, using argument \code{fdobj} (see the \pkg{fda} package of
##' Ramsay, Hooker and Graves, 2009, and Method 1 in the example below), or
##' explicitly, using \code{xfuncs} (see Method 2 in the example).  In the
##' latter case, arguments \code{basismat} and \code{penmat} can also be used
##' to specify the basis and/or penalty matrices (see Method 3).
##'
##' For two-dimensional predictors, functional data object form is not
##' supported.  Instead of radial B-splines as in Reiss and Ogden (2010), this
##' implementation employs tensor product cubic B-splines, sometimes known as
##' bivariate O-splines (Ormerod, 2008).
##'
##' For purposes of interpreting the fitted coefficients, please note that the
##' functional predictors are decorrelated from the scalar predictors before
##' fitting the model (when there are no scalar predictors other than the
##' intercept, this just means the columns of the functional predictor matrix
##' are de-meaned); see section 3.2 of Reiss (2006) for details.
##'
##' @section Model:
##' For 1D predictors \eqn{x_i(t)} observed at \eqn{t_1, \dots, t_d}, the model is
##' \deqn{g\{E(y_i)\} = \alpha + z_i^\top \delta + \sum_{j=1}^d x_i(t_j) f(t_j),
##' \qquad f(t) = b(t)^\top V \gamma,}{g(E(y_i)) = alpha + z_i' delta + sum_j
##' x_i(t_j) f(t_j), f(t) = b(t)' V gamma,}
##' with scalar covariates \eqn{z_i} (\code{covt}), B-spline basis functions
##' \eqn{b(t)}, and the leading \code{ncomp} right singular vectors \eqn{V} of the
##' matrix of decorrelated predictors multiplied by the basis matrix. The
##' coefficients \eqn{\gamma}{gamma} are penalized by \eqn{\lambda \gamma^\top
##' V^\top P V \gamma}{lambda gamma' V' P V gamma} with \eqn{P} given by
##' \code{penmat}; by default this is \eqn{\lambda \int f''(t)^2\,dt}{lambda int
##' f''(t)^2 dt}. \eqn{\alpha}{alpha} and \eqn{\delta}{delta} are not penalized.
##'
##' The functional term is a plain sum without quadrature weights. The returned
##' \code{fhat} therefore depends on the number of grid points: on an equidistant
##' grid with spacing \eqn{h}, \code{fhat / h} is comparable to the coefficient
##' function \eqn{\beta(t)}{beta(t)} in \eqn{\int x_i(t)\beta(t)\,dt}{int x_i(t)
##' beta(t) dt} that is estimated by \code{\link{pfr}}. \code{fhat} and
##' \code{undecor.coef} are on the scale of the linear predictor,
##' \code{fitted.values} on the scale of the response.
##' @param y scalar outcome vector.
##' @param xfuncs for 1D predictors, an \eqn{n \times d} matrix of
##' signals/functional predictors, where \eqn{n} is the length of \code{y} and
##' \eqn{d} is the number of sites at which each signal is defined.  For 2D
##' predictors, an \eqn{n \times d1 \times d2} array representing \eqn{n}
##' images of dimension \eqn{d1 \times d2}.
##' @param fdobj functional data object (class "\code{\link[fda]{fd}}") giving
##' the functional predictors. Allowed only for 1D functional predictors.
##' @param ncomp number of principal components. If \code{NULL}, this is chosen
##' by \code{pve}.
##' @param pve used to choose the number of principal components if \code{ncomp}
##' is \code{NULL}: the smallest number of components that explain more than this
##' proportion of the variance, i.e. for which the squared singular values add up
##' to more than this proportion of their sum. The singular values are those of
##' the matrix of decorrelated predictors multiplied by the basis matrix.
##' @param nbasis number(s) of B-spline basis functions: either a scalar, or a
##' vector of values to be compared.  For 2D predictors, tensor product
##' B-splines are used, with the given basis dimension(s) in each direction;
##' alternatively, \code{nbasis} can be given in the form \code{list(v1,v2)},
##' in which case cross-validation will be performed for each combination of
##' the first-dimension basis sizes in \code{v1} and the second-dimension basis
##' sizes in \code{v2}. Ignored if \code{fdobj} is supplied. If \code{fdobj} is
##' \emph{not} supplied, this defaults to 40 (i.e., 40 B-spline basis
##' functions) for 1D predictors, and 15 (i.e., tensor product B-splines with
##' 15 functions per dimension) for 2D predictors.
##' @param basismat a \eqn{d \times K} matrix of values of \eqn{K} basis
##' functions at the \eqn{d} sites.
##' @param penmat a \eqn{K \times K} matrix defining a penalty on the basis
##' coefficients.
##' @param argvals points at which the functional predictors and the
##' coefficient function are evaluated.  By default, if 1D functional
##' predictors are given by the \eqn{n \times d} matrix \code{xfuncs},
##' \code{argvals} is set to \eqn{d} equally spaced points from 0 to 1; if they
##' are given by \code{fdobj}, \code{argvals} is set to 401 equally spaced
##' points spanning the domain of the given functions. For 2D (image)
##' predictors supplied as an \eqn{n \times d1 \times d2} array, \code{argvals}
##' defaults to a list of (1) \eqn{d1} equally spaced points from 0 to 1; (2)
##' \eqn{d2} equally spaced points from 0 to 1.
##' @param covt covariates: an \eqn{n}-row matrix, or a vector of length
##' \eqn{n}.
##' @param mean.signal.term logical: should the mean of each subject's signal
##' be included as a covariate?
##' @param spline.order order of B-splines used, if \code{fdobj} is not
##' supplied; defaults to \code{4}, i.e., cubic B-splines.
##' @param family generalized linear model family. Current version supports
##' \code{"gaussian"} (the default) and \code{"binomial"}.
##' @param method smoothing parameter selection method, passed to function
##' \code{\link[mgcv]{gam}}; see the \code{\link[mgcv]{gam}} documentation for
##' details.
##' @param sp a fixed smoothing parameter; if \code{NULL}, an optimal value is
##' chosen (see \code{method}).
##' @param pen.order order of derivative penalty applied when estimating the
##' coefficient function; defaults to \code{2}.
##' @param cv1 logical: should cross-validation be performed to select the best
##' model if only one set of tuning parameters provided? By default,
##' \code{FALSE}. Note that, if there are multiple sets of tuning parameters
##' provided, cv is always performed.
##' @param nfold the number of validation sets ("folds") into which the data
##' are divided; by default, 5.
##' @param store.cv logical: should a CV result table be in the output? By
##' default, \code{FALSE}.
##' @param store.gam logical: should the \code{\link[mgcv]{gam}} object be
##' included in the output? Defaults to \code{TRUE}.
##' @param \dots other arguments passed to function \code{\link[mgcv]{gam}}.
##' @return A list with components \item{gamObject}{if \code{store.gam = TRUE},
##' an object of class \code{gam} (see \code{\link[mgcv]{gamObject}} in the
##' \pkg{mgcv} package documentation).} \item{fhat}{coefficient function
##' estimate.} \item{se}{pointwise Bayesian standard error.}
##' \item{undecor.coef}{undecorrelated coefficient for covariates: the
##' linear predictor is \code{cbind(1, covt) \%*\% t(undecor.coef) + xfuncs
##' \%*\% fhat} (with the mean of each signal as second column if
##' \code{mean.signal.term = TRUE}); see \code{\link{predict.fpcr}}.}
##' \item{argvals}{the supplied value of \code{argvals}.}
##' \item{mean.signal.term}{the supplied value of \code{mean.signal.term}.}
##' \item{family}{the family object (also if \code{store.gam = FALSE}).}
##' \item{cv.table}{a
##' table giving the CV criterion for each combination of \code{nbasis} and
##' \code{ncomp}, if \code{store.cv = TRUE}; otherwise, the CV criterion only
##' for the optimized combination of these parameters.  Set to \code{NULL} if
##' CV is not performed.} \item{nbasis, ncomp}{when CV is performed, the values
##' of \code{nbasis} and \code{comp} that minimize the CV criterion.}
##' @author Philip Reiss \email{phil.reiss@@nyumc.org}, Lan Huo
##' \email{lan.huo@@nyumc.org}, and Lei Huang \email{huangracer@@gmail.com}
##' @references Ormerod, J. T. (2008).  On semiparametric regression and data
##' mining.  Ph.D. dissertation, School of Mathematics and Statistics,
##' University of New South Wales.
##'
##' Ramsay, J. O., Hooker, G., and Graves, S. (2009). \emph{Functional Data
##' Analysis with R and MATLAB}. New York: Springer.
##'
##' Reiss, P. T. (2006).  Regression with signals and images as predictors.
##' Ph.D. dissertation, Department of Biostatistics, Columbia University.
##'
##' Reiss, P. T., and Ogden, R. T. (2007).  Functional principal component
##' regression and functional partial least squares.  \emph{Journal of the
##' American Statistical Association}, 102, 984--996.
##'
##' Reiss, P. T., and Ogden, R. T. (2010).  Functional generalized linear
##' models with images as predictors.  \emph{Biometrics}, 66, 61--69.
##'
##' Wood, S. N. (2006). \emph{Generalized Additive Models: An Introduction with
##' R}. Boca Raton, FL: Chapman & Hall.
##' @examples
##'
##' require(fda)
##' ### 1D functional predictor example ###
##'
##' ######### Octane data example #########
##' data(gasoline)
##'
##' # Create the requisite functional data objects
##' bbasis = create.bspline.basis(c(900, 1700), 40)
##' wavelengths = 2*450:850
##' nir <- t(gasoline$NIR)
##' gas.fd = smooth.basisPar(wavelengths, nir, bbasis)$fd
##'
##' # Method 1: Call fpcr with fdobj argument
##' gasmod1 = fpcr(gasoline$octane, fdobj = gas.fd, ncomp = 30)
##' plot(gasmod1, xlab="Wavelength")
##' \dontrun{
##' # Method 2: Call fpcr with explicit signal matrix
##' gasmod2 = fpcr(gasoline$octane, xfuncs = gasoline$NIR, ncomp = 30)
##' # Method 3: Call fpcr with explicit signal, basis, and penalty matrices
##' gasmod3 = fpcr(gasoline$octane, xfuncs = gasoline$NIR,
##'                basismat = eval.basis(wavelengths, bbasis),
##'                penmat = getbasispenalty(bbasis), ncomp = 30)
##'
##' # Check that all 3 calls yield essentially identical estimates
##' all.equal(gasmod1$fhat, gasmod2$fhat, gasmod3$fhat)
##' # But note that, in general, you'd have to specify argvals in Method 1
##' # to get the same coefficient function values as with Methods 2 & 3.
##' }
##'
##' # Predict the octane ratings of samples that were not used for the fit
##' train = 1:50
##' gasmod4 = fpcr(gasoline$octane[train], xfuncs = gasoline$NIR[train, ],
##'                ncomp = 20)
##' pred = predict(gasmod4, xfuncs = gasoline$NIR[-train, ])
##' plot(pred, gasoline$octane[-train], xlab = "Predicted", ylab = "Observed")
##' abline(0, 1)
##'
##' ### 2D functional predictor example ###
##'
##' n = 200; d = 70
##'
##' # Create true coefficient function
##' ftrue = matrix(0,d,d)
##' ftrue[40:46,34:38] = 1
##'
##' # Generate random functional predictors, and scalar responses
##' ii = array(rnorm(n*d^2), dim=c(n,d,d))
##' iimat = ii; dim(iimat) = c(n,d^2)
##' yy = iimat %*% as.vector(ftrue) + rnorm(n, sd=.3)
##'
##' mm = fpcr(yy, ii, ncomp=40)
##'
##' image(ftrue)
##' contour(mm$fhat, add=TRUE)
##'
##' \dontrun{
##' ### Cross-validation ###
##' cv.gas = fpcr(gasoline$octane, xfuncs = gasoline$NIR,
##'                  nbasis=seq(20,40,5), ncomp = seq(10,20,5), store.cv = TRUE)
##' image(seq(20,40,5), seq(10,20,5), cv.gas$cv.table, xlab="Basis size",
##'       ylab="Number of PCs", xaxp=c(20,40,4), yaxp=c(10,20,2))
##'
##' }
##' @seealso \code{\link{predict.fpcr}}, \code{\link{plot.fpcr}}
##' @export
##' @importFrom mgcv gam
##' @importFrom MASS ginv
fpcr <- function(y, xfuncs = NULL, fdobj = NULL, ncomp=NULL, pve = 0.99, nbasis = NULL, basismat = NULL,
                 penmat = NULL, argvals = NULL, covt = NULL, mean.signal.term = FALSE,
                 spline.order = NULL, family = "gaussian", method = "REML", sp = NULL,
                 pen.order = 2, cv1 = FALSE, nfold = 5, store.cv = FALSE, store.gam = TRUE, ...){
    # Error handling
    n <- length(y)
    do.cv <- FALSE
    if (!nfold %in% 1:n)
        stop("Argument 'nfold' is invalid: must be an integer between 1 and ", n, ".")
    if (!family %in% c("gaussian", "binomial"))
        stop("Only 'gaussian' and 'binomial' models are implemented in the current version.")
    if (is.null(fdobj)) {
        if (!is.array(xfuncs) || !length(dim(xfuncs)) %in% 2:3)
    	    stop("xfuncs must either be a 2D or 3D array")
        dim.sig <- length(dim(xfuncs)) - 1
        if (is.null(nbasis)) nbasis <- ifelse(dim.sig == 1, 40, 15)
        if (dim.sig == 1){
    	    if (!is.list(nbasis) && is.vector(nbasis))
    		    nbs <- matrix(nbasis, ncol = 1)
    	    else stop("for 1D predictors, 'nbasis' must be a vector")
    	    siglength <- ncol(xfuncs)
        } else{
    	    if (is.list(nbasis) && length(nbasis) == 2)
    		    nbs <- cbind(rep(nbasis[[1]], length(nbasis[[2]])), rep(nbasis[[2]],
    		                 each = length(nbasis[[1]])))
    	    else if (!is.list(nbasis) && is.vector(nbasis))
    		    nbs <- matrix(rep(nbasis,2), ncol=2)
    	    else stop("for 2D predictors, 'nbasis' must either be a vector or a list of length 2")
    	    d1 <- dim(xfuncs)[2L]
            d2 <- dim(xfuncs)[3L]
            siglength <- d1 * d2
        }
        if (cv1 || nrow(nbs) > 2 || (!is.null(ncomp) && length(ncomp) > 1)) do.cv <- TRUE
    }
    else if (cv1 || (!is.null(ncomp) && length(ncomp) > 1)) do.cv <- TRUE
    if (!do.cv) {
        store.cv <- FALSE
        nfold <- 1
    }
    groups <- split(sample(1:n), rep(1:nfold, length = n))
    n.unpen.cols <- 1 + mean.signal.term + ifelse(is.null(covt), 0, ncol(as.matrix(covt)))
    cv.table <- array(0, dim = c(ifelse(is.null(fdobj),nrow(nbs), 1), ifelse(is.null(ncomp), 1, length(ncomp))))
    for (inb in 1 : dim(cv.table)[1]){
    	st <- fpcr.setup(y = y, xfuncs = xfuncs, fdobj = fdobj, nbasis = if (is.null(fdobj)) nbs[inb,] else NULL,
    	                 basismat = basismat, penmat = penmat, argvals = argvals, covt = covt,
    	                 mean.signal.term = mean.signal.term, spline.order = spline.order,
    	                 pen.order = pen.order)
    	argvals <- st$argvals
    	if(is.null(fdobj)) cat("nbasis:", st$nbasis, "\n")
    	for (ifold in 1 : nfold){
    		if (do.cv) {
    		    idxTest <- groups[[ifold]]
    		    idxTrain <- (1:n)[-idxTest]
    		}
    		else idxTest <- idxTrain <- 1:n
    		X0.tr <- st$X0[idxTrain,]
    		SB.tr <- st$SB[idxTrain,]
    		svdSB <- svd(SB.tr)
    		if (is.null(ncomp)) ncomp <- npc_from_pve(cumsum(svdSB$d^2) / sum(svdSB$d^2), pve)
    		for (incomp in 1 : length(ncomp)) {
    			V.ncomp <- svdSB$v[,1:ncomp[incomp]]
    			X <- cbind(X0.tr, SB.tr %*% V.ncomp)
    			S <- list(matrix(0, ncol(X), ncol(X)))
    			S[[1]][-(1:n.unpen.cols), -(1:n.unpen.cols)] <-
    			                                 crossprod(V.ncomp, st$penmat %*% V.ncomp)
    			obje <- gam(y[idxTrain]~X - 1, paraPen = list(X=S), family = get(family),
    			            method = method, sp = sp, ...)
    			BV <- st$basismat %*% V.ncomp
    			fhat <- BV %*% obje$coef[-(1:n.unpen.cols)]
    			undecor.coef <- obje$coef[1:n.unpen.cols] -
    			                ginv(X0.tr) %*% st$xfuncs[idxTrain,] %*% fhat
    			yhat <- st$X0[idxTest,] %*% undecor.coef + st$xfuncs[idxTest,] %*% fhat
    			if (family == "gaussian")
    			    cv.table[inb, incomp] <- cv.table[inb, incomp] +
    			                             mean((yhat - y[idxTest]) ^ 2)
    			else if (family == "binomial"){
                    phat <- exp(yhat) / (1 + exp(yhat))
   					phat <- replace(phat, exp(yhat) == Inf, 1)
   					cv.table[inb, incomp] <- cv.table[inb, incomp] +
   					                         mean((phat > mean(y[idxTrain])) != y[idxTest])
   				}
    		}
    	}
    }
    if (do.cv) {
        idxmin <- which(cv.table == min(cv.table[cv.table!=0], na.rm = TRUE), arr.ind = TRUE)
        if (nrow(idxmin) > 1) idxmin <- idxmin[1,]
   	    if (is.list(nbasis)){
    	    dim(cv.table) <- c(length(nbasis[[1]]), length(nbasis[[2]]), length(ncomp))
            dimnames(cv.table) <- list(paste("nbasis1=", nbasis[[1]]),
                                       paste("nbasis2=", nbasis[[2]]), paste("ncomp", ncomp))
        }
        else dimnames(cv.table) <- list(paste("nbasis=", nbasis), paste("ncomp", ncomp))
        if (dim.sig == 1) nbasis <- nbs[idxmin[1],]
        else {
        	nbasis <- list()
        	nbasis[[1]] <- nbs[idxmin[1],1]
        	nbasis[[2]] <- nbs[idxmin[1],2]
        }
        obje <- fpcr(y = y, xfuncs = xfuncs, fdobj = fdobj, ncomp = ncomp[idxmin[2]],
                     nbasis = nbasis, basismat = basismat, penmat = penmat,
                     argvals = argvals, covt = covt, mean.signal.term = mean.signal.term,
                     spline.order = spline.order, family = family, method = method, sp = sp,
                     pen.order = pen.order, cv1 = FALSE, store.gam = store.gam, ...)
        ncomp <- ncomp[idxmin[2]]
        if (store.cv) obje$cv.table <- cv.table
        else obje$cv.table <- min(cv.table[cv.table!=0])
    }
    else {
        se <- sqrt(rowSums((BV %*% obje$Vp[-(1:n.unpen.cols), -(1:n.unpen.cols)]) * BV))
        if (!store.gam) {
        	yhat <- obje$fitted.values
        	fam <- obje$family
        	obje <- list()
        	obje$fitted.values <- yhat
        	obje$family <- fam
        }
        # needed by predict.fpcr() to set up the unpenalized columns
        obje$mean.signal.term <- mean.signal.term
        obje$se <- se
        obje$argvals <- argvals
    	obje$undecor.coef <- matrix(undecor.coef, nrow = 1)
    	colnames(obje$undecor.coef) <- if (is.null(dimnames(covt)) || is.null(dimnames(covt)[[2]]))
                                          paste("X", 0:(n.unpen.cols-1), sep="")
    	                               else c("Intercept", if (mean.signal.term) "mean.signal",
    	                                      dimnames(covt)[[2]])
        if (st$dim.sig == 2) dim(fhat) <- c(d1, d2)
        obje$fhat <- fhat
        obje$nbasis <- nbasis
        obje$ncomp <- ncomp
    }
    class(obje)="fpcr"
    return(obje)
}


##' Prediction from a functional principal component regression
##'
##' Predictions from a model fitted by \code{\link{fpcr}}, for new functional
##' predictors and scalar covariates or for the data used for the fit.
##'
##' The linear predictor for a new observation is \deqn{\hat\eta = x_0^T
##' \hat\alpha + \sum_j x(t_j) \hat f(t_j),}{eta = x0' alpha + sum_j x(t_j)
##' fhat(t_j),} where \eqn{x_0} contains 1 for the intercept, the mean of the
##' signal if the model was fitted with \code{mean.signal.term = TRUE} and the
##' scalar covariates, \eqn{\hat\alpha}{alpha} is \code{object$undecor.coef},
##' and \eqn{\hat f}{fhat} is the estimated coefficient function
##' \code{object$fhat} at the points \code{object$argvals}. As in
##' \code{\link{fpcr}}, the functional term is the plain sum over these points,
##' without quadrature weights, so new signals must be given at the same
##' points. Signals are used as supplied: the decorrelation from the scalar
##' covariates in \code{\link{fpcr}} is already accounted for in
##' \code{undecor.coef}.
##'
##' @param object an object of class \code{"\link{fpcr}"}.
##' @param xfuncs new functional predictors, evaluated at the same points as
##' those used for the fit: for 1D predictors a matrix with one row per new
##' observation (or a vector for a single one), for 2D predictors an
##' \eqn{n \times d1 \times d2} array. If the model was fitted with
##' \code{fdobj}, the points are \code{object$argvals}.
##' @param fdobj new functional predictors as a functional data object (class
##' \code{"\link[fda]{fd}"}), as an alternative to \code{xfuncs}; only for 1D
##' predictors. It is evaluated at \code{object$argvals}.
##' @param covt new values of the scalar covariates, with one row per new
##' observation and the columns in the same order as for the fit. Required if
##' the model has scalar covariates.
##' @param type \code{"response"} (the default) for predictions on the scale of
##' the response, \code{"link"} for the linear predictor.
##' @param \dots not used.
##' @return A numeric vector of predictions. If neither \code{xfuncs} nor
##' \code{fdobj} is given, the fitted values for the data used for the fit.
##' Standard errors are not available.
##' @seealso \code{\link{fpcr}}, which includes an example.
##' @examples
##' \donttest{
##' require(fda)
##' # Predict the latitude of a weather station from its temperature curve
##' basis = create.fourier.basis(c(0, 365), 9)
##' temp.train = Data2fd(1:365, CanadianWeather$dailyAv[, 1:25, 1], basis)
##' temp.test = Data2fd(1:365, CanadianWeather$dailyAv[, 26:35, 1], basis)
##' y = CanadianWeather$coordinates[, 1]
##' mod = fpcr(y[1:25], fdobj = temp.train, ncomp = 5)
##' predict(mod, fdobj = temp.test)
##' }
##' @export
##' @importFrom fda eval.fd
predict.fpcr <- function(object, xfuncs = NULL, fdobj = NULL, covt = NULL,
                         type = c("response", "link"), ...) {
    type <- match.arg(type)
    if (is.null(object$fhat) || is.null(object$undecor.coef))
        stop("'object' does not contain the estimates needed for prediction.")
    family <- object$family
    if (is.null(xfuncs) && is.null(fdobj)) {
        if (!is.null(covt))
            stop("'covt' was supplied without new functional predictors: ",
                 "supply 'xfuncs' or 'fdobj' as well.")
        yhat <- as.vector(object$fitted.values)
        if (type == "response") return(yhat)
        if (is.null(family))
            stop("type = \"link\" needs a model fitted by the current ",
                 "version of refund or with store.gam = TRUE.")
        return(family$linkfun(yhat))
    }
    if (!is.null(xfuncs) && !is.null(fdobj))
        stop("Supply only one of 'xfuncs' and 'fdobj'.")
    dim.sig <- if (is.list(object$argvals)) 2 else 1
    if (!is.null(fdobj)) {
        if (dim.sig == 2)
            stop("'fdobj' is not supported for 2D predictors: supply 'xfuncs'.")
        if (!inherits(fdobj, "fd")) stop("'fdobj' must be of class \"fd\".")
        xfuncs <- t(eval.fd(object$argvals, fdobj))
    }
    if (dim.sig == 1) {
        if (is.null(dim(xfuncs))) xfuncs <- matrix(xfuncs, nrow = 1)
        if (length(dim(xfuncs)) != 2 || ncol(xfuncs) != length(object$fhat))
            stop("For this model, 'xfuncs' must be a matrix with ",
                 length(object$fhat), " columns: the signals evaluated at the ",
                 "points used for the fit (see object$argvals).")
    } else {
        if (length(dim(xfuncs)) != 3 ||
            !all(dim(xfuncs)[2:3] == dim(object$fhat)))
            stop("For this model, 'xfuncs' must be an array of dimension n x ",
                 paste(dim(object$fhat), collapse = " x "), ".")
        dim(xfuncs) <- c(dim(xfuncs)[1], prod(dim(xfuncs)[2:3]))
    }
    xfuncs <- unclass(xfuncs)
    n.new <- nrow(xfuncs)
    n.unpen.cols <- length(object$undecor.coef)
    n.covt <- if (is.null(covt)) 0 else {
        covt <- as.matrix(covt)
        if (n.new == 1 && ncol(covt) == 1 && nrow(covt) > 1) covt <- t(covt)
        ncol(covt)
    }
    mean.signal.term <- object$mean.signal.term
    if (is.null(mean.signal.term)) {
        # fitted by an earlier version of refund, which did not store this
        if (n.unpen.cols == 1 + n.covt) mean.signal.term <- FALSE
        else stop("'object' was fitted by an earlier version of refund and ",
                  "does not record whether it has a mean signal term; ",
                  "please refit the model.")
    }
    if (n.unpen.cols != 1 + mean.signal.term + n.covt)
        stop("The model has ", n.unpen.cols - 1 - mean.signal.term,
             " scalar covariate(s), but 'covt' has ", n.covt, " column(s).")
    if (n.covt > 0 && nrow(covt) != n.new)
        stop("'covt' must have one row for each new functional predictor.")
    X0 <- matrix(1, n.new, 1)
    if (mean.signal.term) X0 <- cbind(X0, rowMeans(xfuncs))
    if (n.covt > 0) X0 <- cbind(X0, covt)
    eta <- as.vector(X0 %*% as.vector(object$undecor.coef) +
                     xfuncs %*% as.vector(object$fhat))
    if (type == "link") return(eta)
    if (is.null(family)) {
        stop("type = \"response\" needs a model fitted by the current ",
             "version of refund or with store.gam = TRUE.")
    }
    family$linkinv(eta)
}
