#' Prediction from a fitted pfr model
#'
#' Takes a fitted \code{pfr}-object produced by \code{\link{pfr}} and produces predictions given a
#' new set of values for the model covariates or the original values used for the model fit.
#' Predictions can be accompanied by standard errors, based on the posterior distribution of the
#' model coefficients. This is a wrapper function for \code{\link[mgcv]{predict.gam}}()
#' @param object a fitted \code{pfr} object as produced by \code{\link{pfr}}
#' @param newdata a named list containing the values of the model covariates at which predictions
#' are required. If this is not provided then predictions corresponding to the original data are
#' returned. All variables provided to newdata should be in the format supplied to \code{\link{pfr}},
#' i.e., functional predictors must be supplied as matrices with each row corresponding to one
#' observed function, or as \code{fd} objects, which are evaluated at the argument values used for
#' the fit. Index variables for the functional covariates are reused from the fitted model
#' object. For \code{type = "lpmatrix"} only, functional predictors can be observed on another grid
#' if matrices of the argument values and of the integration weights with the dimensions of the
#' functional predictor are supplied as attributes \code{"tmat"} and \code{"L"} of \code{newdata}.
#' Any variables in the model not specified in newdata are set to their average values from the data
#' supplied during fitting the model. For \code{\link{lf.vd}} terms, new curves
#' must be padded with \code{NA} beyond the end of their domain as for the fit,
#' and \code{newdata} must also contain the variable given as \code{vd}, if any;
#' terms with subject-specific \code{argvals} or user-defined weights \code{L}
#' cannot be predicted for new data.
#'
#' @param type character; see \code{\link[mgcv]{predict.gam}} for details. The default
#' \code{"link"} returns predictions on the scale of the linear predictor, use
#' \code{type = "response"} for the scale of the response.
#' @param se.fit logical; see \code{\link[mgcv]{predict.gam}} for details
#' @param terms character see \code{\link[mgcv]{predict.gam}} for details. For
#' \code{type = "terms"}, the name of a functional covariate can be used instead
#' of the labels of its terms.
#' @param PredOutOfRange logical; if this argument is true then any functional predictor values in
#' newdata corresponding to \code{pfr} terms that are greater[less] than the maximum[minimum] of the
#' domain of the marginal basis for the rows of the tensor product smooth are set to the maximum[minimum]
#' of the domain.  If this argument is false, attempting to predict a value of the functional predictor
#' outside the range of this basis produces an error
#' @param ... additional arguments passed on to \code{\link[mgcv]{predict.gam}}
#'
#' @return If \code{type == "lpmatrix"}, the design matrix for the supplied covariate values with one
#' row per observation, which yields the values of the linear predictor when postmultiplied by the
#' coefficient vector. If \code{se == TRUE}, a list with entries fit and se.fit containing fits and standard errors,
#' respectively. If \code{type == "terms" or "iterms"} each of these lists is a list of matrices of the
#' same dimension as the response for newdata containing the linear predictor and its se for each term
#'
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com} and Fabian Scheipl
#' @seealso \code{\link{pfr}}, \code{\link[mgcv]{predict.gam}}
#' @export
#' @examples
#' ######### Octane data example #########
#' data(gasoline)
#' N <- length(gasoline$octane)
#' wavelengths = 2*450:850
#' nir = matrix(NA, 60,401)
#' test <- sample(60,20)
#' for (i in 1:60) nir[i,] = gasoline$NIR[i, ] # changes class from AsIs to matrix
#' y <- gasoline$octane
#' #fit <- pfr(y~af(nir,argvals=wavelengths,k=c(6,6), m=list(c(2,2),c(2,2))),
#'              # subset=(1:N)[-test])
#' #preds <- predict(fit,newdata=list(nir=nir[test,]),type='response')
#' #plot(preds,y[test])
#' #abline(a=0,b=1)
#' @importFrom mgcv predict.gam
#' @importFrom splines spline.des
predict.pfr <- function(
  object,
  newdata,
  type = "link",
  se.fit = FALSE,
  terms = NULL,
  PredOutOfRange = FALSE,
  ...
) {
  if (!("pfr" %in% class(object))) {
    # Call predict.pfr_old()
    call <- sys.call()
    call[[1]] <- as.symbol("predict.pfr_old")
    ret <- eval(call)
    return(ret)
  }

  call <- match.call()
  if (!missing(newdata)) {
    newdata <- eval_fd_newdata(newdata, object$pfr, type)
    nobs <- nrow(as.matrix(newdata[[1]]))

    stopifnot(
      length(unique(sapply(
        newdata,
        function(x) ifelse(is.matrix(x), nrow(x), length(x))
      ))) ==
        1
    )
    gamdata <- list()
    varmap <- sapply(
      object$pfr$termnames,
      function(x) all.vars(formula(paste("~", x))),
      simplify = FALSE
    )
    for (cov in names(newdata)) {
      trms <- which(sapply(varmap, function(x) cov %in% x))
      newX <- newdata[[cov]]
      J <- ncol(as.matrix(newdata[[cov]]))
      if (length(trms) != 0) {
        for (trm in trms) {
          # processing for the previous term may have changed the curves
          newdata[[cov]] <- newX
          is.af <- object$pfr$termtype[trm] == "af"
          is.lf <- object$pfr$termtype[trm] %in% c("lf", "peer", "fpc")
          is.vd <- object$pfr$termtype[trm] == "lf.vd"
          if (is.vd) {
            vdterm <- object$pfr$ft[[object$pfr$termnames[trm]]]
            # other variables of the term, e.g. `vd`, are used with its curves
            if (vdterm$argname == paste0(cov, ".arg")) {
              termdata <- lf.vd_newdata(
                vdterm,
                newX,
                newdata,
                environment(object$pfr$formula)
              )
              gamdata <- add_term_data(gamdata, termdata, cov)
            }
          }
          if (is.af) {
            af <- object$pfr$ft[[object$pfr$termnames[trm]]]

            if (J != length(af$xind) & type != 'lpmatrix') {
              stop(paste(
                'Provided data for functional covariate',
                cov,
                'does not have same observation times as original data',
                sep = ''
              ))
            }
            # the weights and argument values of the fit only apply to its grid
            samegrid <- J == length(af$xind)
            L <- if (samegrid) matrix(af$L[1, ], nobs, J, byrow = T)
            tmat <- if (samegrid) matrix(af$xind, nobs, J, byrow = TRUE)
            if (af$xindname == paste0(cov, ".omat")) {
              if (length(attr(newdata, "L"))) {
                if (type != 'lpmatrix') {
                  warning(
                    'Supplying new L matrix of quadrature weights only implemented for type=\'lpmatrix\' and supplied L will be ignored'
                  )
                } else {
                  if (
                    sum(
                      dim(as.matrix(attr(newdata, "L"))) ==
                        dim(as.matrix(newdata[[cov]]))
                    ) !=
                      2
                  ) {
                    warning(paste(
                      'Supplied L matrix for',
                      cov,
                      'is not the same dimension as the matrix of observations and will be ignored',
                      sep = ''
                    ))
                  } else {
                    L <- as.matrix(attr(newdata, "L"))
                  }
                }
              }
              if (length(attr(newdata, "tmat"))) {
                if (type != 'lpmatrix') {
                  warning(
                    'Supplying new tmat matrix of observation times only implemented for type=\'lpmatrix\' and supplied L will be ignored'
                  )
                } else {
                  if (
                    sum(
                      dim(as.matrix(attr(newdata, "tmat"))) ==
                        dim(as.matrix(newdata[[cov]]))
                    ) !=
                      2
                  ) {
                    warning(paste(
                      'Supplied tmat matrix for',
                      cov,
                      'is not the same dimension as the matrix of observations and will be ignored',
                      sep = ''
                    ))
                  } else {
                    tmat <- as.matrix(attr(newdata, "tmat"))
                  }
                }
              }
              if (PredOutOfRange && !isTRUE(af$Qtransform)) {
                newdata[[cov]][newdata[[cov]] > af$Xrange[2]] <- af$Xrange[2]
                newdata[[cov]][newdata[[cov]] < af$Xrange[1]] <- af$Xrange[1]
              }
              if (!is.null(af$presmooth)) {
                if (type == 'lpmatrix' & J != length(af$xind)) {
                  warning(
                    'Presmoothing of new functional covariates is only implemented for when new covariates observed at same time points as original data. No presmoothing of new covariates done.'
                  )
                } else if (is.logical(af$presmooth)) {
                  # af_old term
                  if (af$presmooth) {
                    newXfd <- fd(
                      tcrossprod(af$Xfd$y2cMap, newdata[[cov]]),
                      af$Xfd$basis
                    )
                    newdata[[cov]] <- t(eval.fd(af$xind, newXfd))
                  }
                } else {
                  # af() term
                  newdata[[cov]] <- af$prep.func(newX = newdata[[cov]])
                }
              }

              # only af_old() terms transform the curves themselves; af() terms
              # leave this to the "dt" smooth and its Predict.matrix method
              if (isTRUE(af$Qtransform)) {
                if (!samegrid) {
                  stop(
                    'Prediction with quantile transformation only implemented for when new data observation times match original data observation times'
                  )
                }
                newdata[[cov]] <- af_old_newdata(af, newdata[[cov]])
              }
              if (is.null(L) || is.null(tmat)) {
                stop(
                  "Functional covariate ",
                  cov,
                  " is not observed at the same times as the original data: ",
                  "supply attributes L and tmat of newdata"
                )
              }
              termdata <- list(newdata[[cov]], tmat, L)
              names(termdata) <- c(
                paste0(cov, c(".omat", ".tmat")),
                paste0("L.", cov)
              )
              gamdata <- add_term_data(gamdata, termdata, cov)
            }
          }
          if (is.lf) {
            lf <- object$pfr$ft[[object$pfr$termnames[trm]]]
            if (J != length(lf$xind) & type != 'lpmatrix') {
              stop(paste(
                'Provided data for functional covariate',
                cov,
                'does not have same observation times as original data',
                sep = ''
              ))
            }
            if (object$pfr$termtype[trm] %in% c("peer", "fpc")) {
              # L and tmat below are those of the first curve used for the fit;
              # curves can be dropped because of missing values or `subset`
              used <- as.integer(rownames(object$model))
              tmat.fit <- as.matrix(object$model[[lf$tindname]])
              lf$xind <- tmat.fit[1, ]
              lf$L <- lf$L[used, , drop = FALSE]
              if (!isTRUE(all(t(tmat.fit) == lf$xind))) {
                stop(
                  "Prediction for new data is not implemented for ",
                  object$pfr$termtype[trm],
                  "() terms with subject-specific argvals."
                )
              }
              # only fpc() accepts integration weights
              if (
                object$pfr$termtype[trm] == "fpc" &&
                  !isTRUE(all(t(lf$L) == lf$L[1, ]))
              ) {
                stop(
                  "Prediction for new data is not implemented for fpc() ",
                  "terms with subject-specific integration weights."
                )
              }
            }
            # the weights and argument values of the fit only apply to its grid
            samegrid <- J == length(lf$xind)
            L <- if (samegrid) matrix(lf$L[1, ], nobs, J, byrow = T)
            tmat <- if (samegrid) matrix(lf$xind, nobs, J, byrow = TRUE)
            # peer() and fpc() use syntactically valid versions of the names
            if (lf$tindname %in% paste0(c(cov, make.names(cov)), ".tmat")) {
              if (length(attr(newdata, "L"))) {
                if (type != 'lpmatrix') {
                  warning(
                    'Supplying new L matrix of quadrature weights only implemented for type=\'lpmatrix\' and supplied L will be ignored'
                  )
                } else {
                  if (
                    sum(
                      dim(as.matrix(attr(newdata, "L"))) ==
                        dim(as.matrix(newdata[[cov]]))
                    ) !=
                      2
                  ) {
                    warning(paste(
                      'Supplied L matrix for',
                      cov,
                      'is not the same dimension as the matrix of observations and will be ignored',
                      sep = ''
                    ))
                  } else {
                    L <- as.matrix(attr(newdata, "L"))
                  }
                }
              }
              if (length(attr(newdata, "tmat"))) {
                if (type != 'lpmatrix') {
                  warning(
                    'Supplying new tmat matrix of observation times only implemented for type=\'lpmatrix\' and supplied L will be ignored'
                  )
                } else {
                  if (
                    sum(
                      dim(as.matrix(attr(newdata, "tmat"))) ==
                        dim(as.matrix(newdata[[cov]]))
                    ) !=
                      2
                  ) {
                    warning(paste(
                      'Supplied tmat matrix for',
                      cov,
                      'is not the same dimension as the matrix of observations and will be ignored',
                      sep = ''
                    ))
                  } else {
                    tmat <- as.matrix(attr(newdata, "tmat"))
                  }
                }
              }
              if (!is.null(lf$presmooth)) {
                if (type == 'lpmatrix' & J != length(lf$xind)) {
                  warning(
                    'Presmoothing of new functional covariates is only implemented for when new covariates observed at same time points as original data. No presmoothing of new covariates done.'
                  )
                } else if (is.logical(lf$presmooth)) {
                  # lf_old term
                  if (lf$presmooth) {
                    newXfd <- fd(
                      tcrossprod(lf$Xfd$y2cMap, newdata[[cov]]),
                      lf$Xfd$basis
                    )
                    newdata[[cov]] <- t(eval.fd(lf$xind, newXfd))
                  }
                } else {
                  # lf() term
                  newdata[[cov]] <- lf$prep.func(newX = newdata[[cov]])
                }
              }
              if (is.null(L) || is.null(tmat)) {
                stop(
                  "Functional covariate ",
                  cov,
                  " is not observed at the same times as the original data: ",
                  "supply attributes L and tmat of newdata"
                )
              }
              termdata <- list(tmat, L * newdata[[cov]])
              names(termdata) <- c(lf$tindname, lf$LXname)
              gamdata <- add_term_data(gamdata, termdata, cov)
            }
          }
          if (!(is.af || is.lf || is.vd)) {
            gamdata[[cov]] <- drop(newdata[[cov]])
          }
        }
      }
    }
    gamdata <- list2df(gamdata)
    call[["newdata"]] <- gamdata
  } else {
    call$newdata <- eval(call$newdata)
    nobs <- object$pfr$nobs
  }
  if (PredOutOfRange) {
    suppressMessages(trace(
      splines::spline.des,
      at = 2,
      quote({
        outer.ok <- TRUE
      }),
      print = FALSE
    ))
    on.exit(suppressMessages(try(untrace(splines::spline.des), silent = TRUE)))
  }
  labels <- c(names(object$smooth), attr(object$pterms, "term.labels"))
  if (type %in% c("terms", "iterms") && !all(terms %in% labels)) {
    # the name of a functional covariate selects all terms that use its data
    terms <- unique(unlist(lapply(terms, function(trm) {
      if (trm %in% labels) return(trm)
      vars <- c(
        outer(unique(c(trm, make.names(trm))), c(".tmat", ".omat", ".arg", ".vd"), paste0),
        outer(c("L.", "L_fpc.", "L_peer."), unique(c(trm, make.names(trm))), paste0)
      )
      found <- names(object$smooth)[sapply(object$smooth, function(sm) {
        any(c(sm$term, sm$by) %in% vars)
      })]
      if (!length(found)) stop("Invalid terms specified: ", trm)
      found
    })))
  }
  call[[1]] <- mgcv::predict.gam
  call$object <- as.name("object")
  call$terms <- terms
  res <- eval(call)
  return(res)
}

# Data of an lf.vd() term for new curves: the coordinates and weighted curves
# are set up as for the fit, with the settings stored by lf.vd().
lf.vd_newdata <- function(term, X, newdata, env) {
  if (is.null(term$integration)) {
    stop(
      "Prediction for new data needs an lf.vd() term set up by the current ",
      "version of refund; please refit the model."
    )
  }
  if (is.null(term$argvals) || term$L.user) {
    stop(
      "Prediction for new data is not implemented for lf.vd() terms with ",
      "subject-specific argvals or user-supplied integration weights L."
    )
  }
  X <- as.matrix(X)
  if (ncol(X) != length(term$argvals)) {
    stop(
      "Provided data for the functional covariate of an lf.vd() term does ",
      "not have the same observation times as the original data"
    )
  }
  vd <- NULL
  if (!is.null(term$vd.expr)) {
    vd <- tryCatch(
      eval(term$vd.expr, as.list(newdata), env),
      error = function(e) NULL
    )
    if (
      !is.numeric(vd) ||
        !(length(vd) == nrow(X) || identical(dim(vd), dim(X)))
    ) {
      stop(
        "newdata must contain the variable(s) in the vd argument of the ",
        "lf.vd() term, <",
        deparse1(term$vd.expr),
        ">, with one value per new curve."
      )
    }
  }
  vd.data <- lf.vd_data(X, term$argvals, vd, NULL, term$integration)
  termdata <- vd.data[c("argvals", "vd", "LX")]
  names(termdata) <- c(term$argname, term$vdname, term$LXname)
  termdata
}

# Add the data of one term to the data for predict.gam(). Terms for the same
# covariate can share variables, but only if they need the same values.
add_term_data <- function(gamdata, termdata, cov) {
  for (nm in intersect(names(termdata), names(gamdata))) {
    if (!isTRUE(all.equal(c(gamdata[[nm]]), c(termdata[[nm]])))) {
      stop(
        "Prediction for new data is not possible: several terms for covariate ",
        cov,
        " use different data under the same name ",
        nm,
        ", so the fit itself is unreliable as well. Refit the model with a differently named copy of ",
        cov,
        " in each of these terms."
      )
    }
  }
  gamdata[names(termdata)] <- termdata
  gamdata
}
