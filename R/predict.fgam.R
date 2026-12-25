#' Prediction from a fitted FGAM model
#'
#' Takes a fitted \code{fgam}-object produced by \code{\link{fgam}} and produces predictions given a
#' new set of values for the model covariates or the original values used for the model fit.
#' Predictions can be accompanied by standard errors, based on the posterior distribution of the
#' model coefficients. This is a wrapper function for \code{\link[mgcv]{predict.gam}}()
#' @param object a fitted \code{fgam} object as produced by \code{\link{fgam}}
#' @param newdata a named list containing the values of the model covariates at which predictions
#' are required. If this is not provided then predictions corresponding to the original data are
#' returned. All variables provided to newdata should be in the format supplied to \code{\link{fgam}},
#' i.e., functional predictors must be supplied as matrices with each row corresponding to one
#' observed function, or as \code{fd} objects, which are evaluated at the argument values used for
#' the fit. Index variables for the functional covariates are reused from the fitted model
#' object. For \code{type = "lpmatrix"} only, functional predictors can be observed on another grid
#' if matrices of the argument values and of the integration weights with the dimensions of the
#' functional predictor are supplied as attributes \code{"tmat"} and \code{"L"} of \code{newdata}.
#' Any scalar covariates in the model not specified in newdata are set to their average values from the data
#' supplied during fitting the model (factors: to their most frequent level). All functional
#' predictors of the model have to be supplied.
#' @param type character; see \code{\link[mgcv]{predict.gam}} for details
#' @param se.fit logical; see \code{\link[mgcv]{predict.gam}} for details
#' @param terms character see \code{\link[mgcv]{predict.gam}} for details. Terms can be given by their labels
#' in the fitted model or by the name of a covariate, which selects all terms of that covariate
#' @param PredOutOfRange logical; if this argument is true then any functional predictor values in
#' newdata corresponding to \code{fgam} terms that are greater[less] than the maximum[minimum] of the
#' domain of the marginal basis for the rows of the tensor product smooth are set to the maximum[minimum]
#' of the domain.  If this argument is false, attempting to predict a value of the functional predictor
#' outside the range of this basis produces an error
#' @param ... additional arguments passed on to \code{\link[mgcv]{predict.gam}}
#' @return If \code{type == "lpmatrix"}, the design matrix for the supplied covariate values with one
#' row per observation, which yields the values of the linear predictor when postmultiplied by the
#' coefficient vector. If \code{se == TRUE}, a list with entries fit and se.fit containing fits and standard errors,
#' respectively. If \code{type == "terms" or "iterms"} each of these lists is a list of matrices of the
#' same dimension as the response for newdata containing the linear predictor and its se for each term
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com} and Fabian Scheipl
#' @seealso \code{\link{fgam}}, \code{\link[mgcv]{predict.gam}}
#' @examples
#' ######### Octane data example #########
#' data(gasoline)
#' N <- length(gasoline$octane)
#' wavelengths = 2*450:850
#' nir = matrix(NA, 60,401)
#' test <- sample(60,20)
#' for (i in 1:60) nir[i,] = gasoline$NIR[i, ] # changes class from AsIs to matrix
#' y <- gasoline$octane
#' fit <- fgam(y ~ af(nir, argvals = wavelengths, k = c(6, 6), m = list(c(2, 2), c(2, 2)),
#'                     bs = "ps"),
#'             subset = (1:N)[-test])
#' preds <- predict(fit, newdata = list(nir = nir[test, ]), type = 'response')
#' plot(preds, y[test])
#' abline(a = 0, b = 1)
#' @importFrom mgcv predict.gam
#' @importFrom splines spline.des
#' @export
predict.fgam <- function (object, newdata, type = "response", se.fit = FALSE,
          terms = NULL, PredOutOfRange = FALSE, ...)
{
  call <- match.call()
  string <- NULL
  if (!missing(newdata)) {
    newdata <- eval_fd_newdata(newdata, object$fgam, type)
    nobs <- nrow(as.matrix(newdata[[1]]))

    stopifnot(length(unique(sapply(newdata, function(x) ifelse(is.matrix(x),
                                                               nrow(x), length(x))))) == 1)
    gamdata <- list()
    varmap <- sapply(names(object$fgam$labelmap), function(x) all.vars(formula(paste("~",
                                                                                     x))),
                     simplify = FALSE)
    for (cov in names(newdata)) {
      trms <- which(sapply(varmap, function(x) cov %in% x))
      newX <- newdata[[cov]]
      J <- ncol(as.matrix(newX))
      if (length(trms) != 0) {
        for (trm in trms) {
          # processing for the previous term may have changed the curves
          newdata[[cov]] <- newX
          is.af <- trm %in% object$fgam$where$where.af
          is.lf <- trm %in% object$fgam$where$where.lf
          if (is.af) {
            af <- object$fgam$ft[[names(object$fgam$labelmap)[trm]]]

            if(J!=length(af$xind) & type!='lpmatrix'){
              stop(paste('Provided data for functional covariate',cov,'does not have same observation times as original data',sep=''))
            }
            # the weights and argument values of the fit only apply to its grid
            samegrid <- J == length(af$xind)
            L <- if (samegrid) matrix(af$L[1, ], nobs, J, byrow = T)
            tmat <- if (samegrid) matrix(af$xind,nobs,J,byrow=TRUE)
            if (grepl(paste(cov, "\\.[ot]mat", sep = ""),
                      deparse(af$call$x))) {
              if (length(attr(newdata, "L"))) {
                if(type!='lpmatrix'){
                  warning('Supplying new L matrix of quadrature weights only implemented for type=\'lpmatrix\' and supplied L will be ignored')
                }else{
                  if (sum(dim(as.matrix(attr(newdata, "L")))==dim(as.matrix(newdata[[cov]])))!=2) {
                    warning(paste('Supplied L matrix for',cov,'is not the same dimension as the matrix of observations and will be ignored',sep=''))

                  }else{
                    L <- as.matrix(attr(newdata, "L"))
                  }
                }
              }
              if (length(attr(newdata, "tmat"))) {
                if(type!='lpmatrix'){
                  warning('Supplying new tmat matrix of observation times only implemented for type=\'lpmatrix\' and supplied L will be ignored')
                }else{
                  if (sum(dim(as.matrix(attr(newdata, "tmat")))==dim(as.matrix(newdata[[cov]])))!=2) {
                    warning(paste('Supplied tmat matrix for',cov,'is not the same dimension as the matrix of observations and will be ignored',sep=''))
                  }else{
                    tmat <- as.matrix(attr(newdata, "tmat"))
                  }
                }
              }
              if (PredOutOfRange && !isTRUE(af$Qtransform)) {
                newdata[[cov]][newdata[[cov]]>af$Xrange[2]]  <- af$Xrange[2]
                newdata[[cov]][newdata[[cov]]<af$Xrange[1]]  <- af$Xrange[1]
              }
              if (!is.null(af$presmooth)) {
                if(type=='lpmatrix' & J!=length(af$xind)){
                  warning('Presmoothing of new functional covariates is only implemented for when new covariates observed at same time points as original data. No presmoothing of new covariates done.')
                } else if (is.logical(af$presmooth)) {
                  # af_old term
                  if (af$presmooth) {
                    newXfd <- fd(tcrossprod(af$Xfd$y2cMap,
                                            newdata[[cov]]), af$Xfd$basis)
                    newdata[[cov]] <- t(eval.fd(af$xind, newXfd))
                  }
                } else {
                  # af term
                  newdata[[cov]] <- af$prep.func(newX = newdata[[cov]])
                }
              }
              # only af_old() terms transform the curves themselves; af() terms
              # leave this to the "dt" smooth and its Predict.matrix method
              if (isTRUE(af$Qtransform)) {
                if(type=='lpmatrix' & J!=length(af$xind)){
                  stop('Prediction with quantile transformation only implemented for when new data observation times match original data observation times')
                }
                newdata[[cov]] <- af_old_newdata(af, newdata[[cov]])
              }
              if (is.null(L) | is.null(tmat)) {
                stop(paste('Functional covariate ',cov,' is not observed at the same times as the original data: supply attributes L and tmat of newdata',sep=''))
              }
              termdata <- list(newdata[[cov]], tmat, L)
              names(termdata) <- c(paste0(cov, c(".omat", ".tmat")), paste0("L.", cov))
              gamdata <- add_term_data(gamdata, termdata, cov)
            }
          }
          if (is.lf) {
            lf <- object$fgam$ft[[names(object$fgam$labelmap)[trm]]]
            if(J!=length(lf$xind) & type!='lpmatrix'){
              stop(paste('Provided data for functional covariate',cov,'does not have same observation times as original data',sep=''))
            }
            # the weights and argument values of the fit only apply to its grid
            samegrid <- J == length(lf$xind)
            L <- if (samegrid) matrix(lf$L[1, ], nobs, J, byrow = T)
            tmat <- if (samegrid) matrix(lf$xind,nobs,J,byrow=TRUE)
            if (grepl(paste(cov, "\\.[t]mat", sep = ""),
                      deparse(lf$call$x))) {
              if (length(attr(newdata, "L"))) {
                if(type!='lpmatrix'){
                  warning('Supplying new L matrix of quadrature weights only implemented for type=\'lpmatrix\' and supplied L will be ignored')
                }else{
                  if (sum(dim(as.matrix(attr(newdata, "L")))==dim(as.matrix(newdata[[cov]])))!=2) {
                    warning(paste('Supplied L matrix for',cov,'is not the same dimension as the matrix of observations and will be ignored',sep=''))

                  }else{
                    L <- as.matrix(attr(newdata, "L"))
                  }
                }
              }
              if (length(attr(newdata, "tmat"))) {
                if(type!='lpmatrix'){
                  warning('Supplying new tmat matrix of observation times only implemented for type=\'lpmatrix\' and supplied L will be ignored')
                }else{
                  if (sum(dim(as.matrix(attr(newdata, "tmat")))==dim(as.matrix(newdata[[cov]])))!=2) {
                    warning(paste('Supplied tmat matrix for',cov,'is not the same dimension as the matrix of observations and will be ignored',sep=''))
                  }else{
                    tmat <- as.matrix(attr(newdata, "tmat"))
                  }
                }
              }
              if (!is.null(lf$presmooth)) {
                if(type=='lpmatrix' & J!=length(lf$xind)){
                  warning('Presmoothing of new functional covariates is only implemented for when new covariates observed at same time points as original data. No presmoothing of new covariates done.')
                } else if (is.logical(lf$presmooth)) {
                  # lf_old term
                  if (lf$presmooth) {
                    newXfd <- fd(tcrossprod(lf$Xfd$y2cMap,
                                            newdata[[cov]]), lf$Xfd$basis)
                    newdata[[cov]] <- t(eval.fd(lf$xind, newXfd))
                  }
                } else {
                  # lf() term
                  newdata[[cov]] <- lf$prep.func(newX = newdata[[cov]])
                }
              }
              if (is.null(L) | is.null(tmat)) {
                stop(paste('Functional covariate ',cov,' is not observed at the same times as the original data: supply attributes L and tmat of newdata',sep=''))
              }
              termdata <- list(tmat, L * newdata[[cov]])
              names(termdata) <- c(paste0(cov, ".tmat"), paste0("L.", cov))
              gamdata <- add_term_data(gamdata, termdata, cov)
            }
          }
          if (!(is.af || is.lf)) {
            gamdata[[cov]] <- drop(newdata[[cov]])
          }
        }
      }
    }
    # covariates that are not in newdata: average values of the fitted data
    missvars <- setdiff(all.vars(object$pred.formula), names(gamdata))
    ftvars <- unlist(lapply(object$fgam$ft, function(x) {
      x[c("xindname", "tindname", "Lname", "LXname")]
    }))
    if (any(missvars %in% ftvars)) {
      stop("newdata must contain all functional covariates of the model.")
    }
    for (v in missvars) {
      vmean <- object$fgam$datameans[[v]]
      gamdata[[v]] <- if (is.factor(object$model[[v]])) {
        factor(rep(vmean, nobs), levels = levels(object$model[[v]]))
      } else {
        rep(as.numeric(vmean), nobs)
      }
    }
    gamdata <- list2df(gamdata)
    call[["newdata"]] <- gamdata
  }
  else {
    call$newdata <- eval(call$newdata)
    nobs <- object$fgam$nobs
  }
  if (PredOutOfRange) {
    suppressMessages(trace(splines::spline.des, at = 2, quote({
      outer.ok <- TRUE
    }), print = FALSE))
    on.exit(suppressMessages(try(untrace(splines::spline.des),
                                 silent = TRUE)))
  }
  oterms <- terms
  if (type %in% c("terms", "iterms") & !is.null(terms)) {
    # terms can be given by their labels or by the name of a covariate
    tnames <- c(names(object$smooth), attr(object$pterms, "term.labels"))
    terms <- unlist(lapply(terms, function(trm) {
      if (trm %in% tnames) return(trm)
      found <- tnames[sapply(
        c(lapply(object$smooth, function(x) c(x$term, x$by)),
          lapply(attr(object$pterms, "term.labels"),
                 function(x) all.vars(formula(paste("~", x))))),
        function(vars) any(c(trm, paste0(trm, c(".omat", ".tmat")),
                             paste0("L.", trm)) %in% vars))]
      if (!length(found)) stop("Invalid terms specified")
      found
    }))
  }
  call[[1]] <- mgcv::predict.gam
  call$object <- as.name("object")
  call$terms <- terms
  res <- eval(call)
  if (type %in% c("terms", "iterms") & length(oterms) &
      length(oterms) == length(terms)) {
    # label the columns as the terms were requested
    relabel <- function(x) {
      found <- match(colnames(x), terms)
      colnames(x)[!is.na(found)] <- oterms[found[!is.na(found)]]
      x
    }
    if (se.fit) {
      res$fit <- relabel(res$fit)
      res$se.fit <- relabel(res$se.fit)
    } else {
      res <- relabel(res)
    }
  }
  return(res)
}
