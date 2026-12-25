# methods for pffr-objects
#
#
# Author: fabians
# 16.08.2011, 13:01:24
###############################################################################

#' Prediction for penalized function-on-function regression
#'
#'  Takes a fitted \code{pffr}-object produced by \code{\link{pffr}()} and produces
#'  predictions given a new set of values for the model covariates or the original
#'  values used for the model fit. Predictions can be accompanied by standard errors,
#'  based on the posterior distribution of the model coefficients. This is a wrapper
#'  function for \code{\link[mgcv]{predict.gam}()}.
#'
#'  Index variables (i.e., evaluation points) for the functional covariates are reused
#'  from the fitted model object and cannot be supplied with \code{newdata}.
#'  Prediction is always for the entire index range of the responses as defined
#'  in the original fit. If the original fit was performed on sparse or irregular,
#'  non-gridded response data supplied via \code{pffr}'s \code{ydata}-argument
#'  and no \code{newdata} was supplied, this function will
#'  simply return fitted values for the original evaluation points of the response (in list form).
#'  If the original fit was performed on sparse or irregular data and \code{newdata} \emph{was}
#'  supplied, the function will return predictions on the grid of evaluation points given in
#'  \code{object$pffr$yind}.
#'
#'  Models with \code{family = \link[mgcv]{gaulss}()} have two linear
#'  predictors, one for the mean and one for the standard deviation
#'  \eqn{\sigma} of the response. For \code{type = "link"} and
#'  \code{"response"}, their predictions are returned as a list with entries
#'  \code{mean} and \code{scale}. The scale is parameterized as in
#'  \pkg{mgcv}: on the response scale, \code{scale} is the \emph{inverse}
#'  standard deviation \eqn{1/\sigma}, so \code{1 / predict(object, type =
#'  "response")$scale} is the estimated standard deviation. On the link scale it
#'  is the linear predictor \eqn{\log(\sigma - b)}{log(sigma - b)}, with the lower bound
#'  \eqn{b} for \eqn{\sigma} set in \code{gaulss()} (0.01 by default). For
#'  \code{type = "terms"} the terms of both linear predictors are returned in one
#'  list; \pkg{mgcv} marks terms of the scale predictor with the suffix
#'  \code{.1}, e.g. \code{s.1(t.vec)} or \code{x.1}, and as for all models the
#'  constant \code{(Intercept)}s are not included in the terms.
#'
#' @param object a fitted \code{pffr}-object
#' @param newdata  A named list (or a \code{data.frame}) containing the values of the
#' model covariates at which predictions are required.
#' If no \code{newdata} is provided then predictions corresponding to the original data
#' are returned. If \code{newdata} is provided then it must contain all the variables needed
#' for prediction, in the format supplied to \code{pffr}, i.e., functional predictors must be
#'  supplied as matrices with each row corresponding to one observed function.
#'  See Details for more on index variables and prediction for models fit on
#'  irregular or sparse data.
#' @param reformat logical, defaults to TRUE. Should predictions be returned in matrix form (default) or
#' in the long vector shape returned by \code{predict.gam()}?
#' @param type see \code{\link[mgcv]{predict.gam}()} for details.
#'  Note that \code{type == "lpmatrix"} will force \code{reformat} to FALSE.
#' @param se.fit see \code{\link[mgcv]{predict.gam}()}. Standard errors use
#'  the fit's covariance: the CL2 sandwich for fits with \code{sandwich = TRUE}
#'  (the default), the model-based covariance otherwise (see
#'  \code{\link{pffr}}).
#' @param level confidence level of the critical values returned with standard
#'  errors (\code{se.fit = TRUE} and \code{type} \code{"link"} or
#'  \code{"response"}), defaults to 0.95. Must be given by name.
#' @param ...  additional arguments passed on to \code{\link[mgcv]{predict.gam}()}
#' @seealso \code{\link[mgcv]{predict.gam}()}, \code{\link{pffr_predict_ci}}
#'  for pointwise intervals in one data frame.
#' @return If \code{type == "lpmatrix"}, the design matrix for the supplied covariate values in long format.
#'  If \code{se == TRUE}, a list with entries \code{fit} and \code{se.fit} containing fits and standard errors, respectively.
#'  For \code{type} \code{"link"} or \code{"response"} the list also contains
#'  \code{crit} and \code{df}, the pointwise critical values for \code{level}
#'  and their reference df, so that \code{fit -/+ crit * se.fit} are pointwise
#'  confidence intervals. For CL2 standard errors these are Satterthwaite
#'  critical values with a separate df for every prediction point, as in
#'  \code{\link{coef.pffr}}; for model-based ones Gaussian critical values
#'  (\code{df = Inf}). Satterthwaite df cost about 0.5 to 1.5 ms per
#'  prediction point (growing with the number of clusters); for more than
#'  \code{getOption("refund.pffr_satterthwaite_max_points", 1e4)} points
#'  Gaussian critical values are used, with a message. On the response scale,
#'  \code{fit -/+ crit * se.fit} is the delta-method interval; for intervals
#'  with transformed link-scale endpoints use \code{\link{pffr_predict_ci}}.
#'  If \code{type == "terms"} or \code{"iterms"} each of these lists is a list of matrices of the same dimension as the response for \code{newdata}
#'  containing the linear predictor and its se for each term.
#'  For fits with \code{family = gaulss()} and \code{type} \code{"link"} or
#'  \code{"response"}, the predictions (and each of \code{fit}, \code{se.fit},
#'  \code{crit} and \code{df}) are lists with entries \code{mean} and
#'  \code{scale}, see Details, or, for \code{reformat = FALSE}, matrices with
#'  these two columns as returned by \code{predict.gam()}.
#' @export
#' @method predict pffr
#' @author Fabian Scheipl
#' @importFrom mgcv predict.gam predict.bam
predict.pffr <- function(
  object,
  newdata,
  reformat = TRUE,
  type = "link",
  se.fit = FALSE,
  ...,
  level = 0.95
) {
  # `level` is a pffr-only argument (not a predict.gam formal); strip it from
  # the reconstructed predict.gam call below.
  call <- match.call()
  call$level <- NULL
  pffr_check_removed_args(list(...), "predict.pffr")
  nyindex <- object$pffr$nyindex

  ## warn if any entries in ... are not arguments for predict.gam
  dots <- list(...)
  if (length(dots)) {
    validDots <- c(names(formals(predict.gam)), "cluster")
    # should be
    # unique(c(names(formals(predict.gam)),
    #          names(formals(predict.bam))))
    # but predict.bam is not exported.
    notUsed <- names(dots)[!(names(dots) %in% validDots)]
    if (length(notUsed))
      warning(
        "Arguments <",
        paste(notUsed, collapse = ", "),
        "> supplied but not used."
      )
  }
  if (!missing(newdata)) {
    nobs <- nrow(as.matrix(newdata[[1]]))

    # check if the supplied data already has the shape expected by predict.gam
    # and dispatch immediately if so (need this so summary works as expected!)
    if (
      !(all(names(newdata) %in% names(object$model))) |
        !(paste0(object$pffr$yind_name, ".vec") %in% names(newdata))
    ) {
      # check lengths
      stopifnot(
        length(unique(sapply(
          newdata,
          function(x) ifelse(is.matrix(x), nrow(x), length(x))
        ))) ==
          1
      )
      #        #FIXME: better leave this check to predict.gam....
      #        covnames <- mapply(gsub,
      #                pattern=c(".[st]mat$"),
      #                replacement="", x=unique(unlist(sapply(object$smooth, function(x) x$term))))
      #        covnames <- unique(covnames[covnames != paste(object$pffr$yind_name, ".vec", sep="")])
      #        stopifnot(all(covnames %in% names(newdata)))

      #get newdata into the shape expected by predict gam:
      gamdata <- list()
      #y-index
      gamdata[[paste(object$pffr$yind_name, ".vec", sep = "")]] <- rep(
        object$pffr$yind,
        times = nobs
      )

      # which covariates occur in which terms?
      varmap <- sapply(
        names(object$pffr$label_map),
        function(x) all.vars(formula(paste("~", x)))
      )

      # don't include response
      covnames <- unique(names(newdata)[
        names(newdata) != deparse(object$formula[[2]])
      ])
      for (cov in covnames) {
        #find the term(s) <cov> is associated with
        trms <- which(sapply(
          varmap,
          function(x) any(grep(paste("^", cov, "$", sep = ""), x))
        ))
        if (!is.null(dots$terms)) trms <- trms[names(trms) %in% dots$terms]
        if (length(trms) != 0) {
          for (trm in trms) {
            is.ff <- trm %in% object$pffr$where$ff
            is.sff <- trm %in% object$pffr$where$sff
            is.ffpc <- trm %in% object$pffr$where$ffpc
            is.pcre <- trm %in% object$pffr$where$pcre
            #if ff(X) or sff(X), generate (X.mat), X.tmat, X.smat, L.X ...
            if (is.ff) {
              ff <- object$pffr$ff[[grep(
                paste(cov, "[,\\)]", sep = ""),
                names(object$pffr$ff)
              )]]
              #... but don't generate new data unless <cov> is the functional covariate.
              if (
                grepl(paste(cov, "\\.[st]mat", sep = ""), deparse(ff$call$x))
              ) {
                # make L-matrix for new obs:
                L <- ff$L
                if (any(apply(L, 2, function(x) length(unique(x))) != 1)) {
                  stop(
                    "Error for ",
                    names(varmap)[trm],
                    "-- Prediction for ff-terms with varying rows in integration operator L not implememented yet."
                  )
                }

                predL <- matrix(
                  L[1, ],
                  byrow = TRUE,
                  nrow = nrow(newdata[[cov]]),
                  ncol = ncol(L)
                )

                # Create s and t matrices for new predictions
                smat <- matrix(
                  ff$xind,
                  byrow = TRUE,
                  ncol = length(ff$xind),
                  nrow = nobs * nyindex
                )
                tmat <- matrix(
                  rep(object$pffr$yind, times = nobs),
                  ncol = length(ff$xind),
                  nrow = nobs * nyindex
                )
                LX_stacked <- (predL * newdata[[cov]])[
                  rep(1:nobs, each = nyindex),
                ]

                if (!is.null(ff$limits)) {
                  # Apply limits: set weights to 0 outside integration region
                  use <- ff$limits(smat, tmat)
                  LX_stacked <- LX_stacked * use

                  # Find windows and reduce matrix size if possible
                  windows <- compute_integration_windows(use)
                  max_width <- max(windows[, 3])
                  if (max_width < ncol(smat)) {
                    eff_windows <- expand_windows_to_maxwidth(
                      windows,
                      ncol(smat)
                    )
                    smat <- shift_and_shorten_matrix(smat, eff_windows)
                    tmat <- shift_and_shorten_matrix(tmat, eff_windows)
                    LX_stacked <- shift_and_shorten_matrix(
                      LX_stacked,
                      eff_windows
                    )
                  }
                }

                gamdata[[paste(cov, ".smat", sep = "")]] <- smat
                gamdata[[paste(cov, ".tmat", sep = "")]] <- tmat
                gamdata[[paste("L.", cov, sep = "")]] <- LX_stacked
              }
            }
            if (is.sff) {
              sff <- object$pffr$ff[[grep(
                paste(cov, "[,\\)]", sep = ""),
                names(object$pffr$ff)
              )]]
              #... but don't generate new data unless <cov> is the functional covariate.
              if (
                grepl(paste(cov, "\\.[st]mat", sep = ""), deparse(sff$call$x))
              ) {
                # make L-matrix for new obs:
                L <- sff$L
                if (any(apply(L, 2, function(x) length(unique(x))) != 1)) {
                  stop(
                    "Error for ",
                    names(varmap)[trm],
                    "-- Prediction for sff-terms with varying rows in integration operator L not implememented yet."
                  )
                }
                predL <- matrix(
                  L[1, ],
                  byrow = TRUE,
                  nrow = nrow(newdata[[cov]]),
                  ncol = ncol(L)
                )

                gamdata[[paste(cov, ".mat", sep = "")]] <- newdata[[cov]][
                  rep(1:nobs, e = nyindex),
                ]
                gamdata[[paste(cov, ".smat", sep = "")]] <-
                  matrix(
                    sff$xind,
                    byrow = TRUE,
                    ncol = length(sff$xind),
                    nrow = nobs * nyindex
                  )
                gamdata[[paste(cov, ".tmat", sep = "")]] <-
                  matrix(
                    rep(object$pffr$yind, times = nobs),
                    ncol = length(sff$xind),
                    nrow = nobs * nyindex
                  )
                gamdata[[paste("L.", cov, sep = "")]] <- predL[
                  rep(1:nobs, e = nyindex),
                ]
              }
            }
            if (is.pcre) {
              pcre <- object$pffr$pcre[[grep(cov, names(object$pffr$pcre))]]
              gamdata[[paste(cov, ".vec", sep = "")]] <- rep(
                newdata[[cov]],
                each = nyindex
              )
              for (nm in colnames(pcre$efunctions)) {
                tmp <- approx(
                  x = pcre$yind,
                  y = pcre$efunctions[, nm],
                  xout = object$pffr$yind,
                  method = "linear"
                )$y
                gamdata[[nm]] <- tmp[rep(1:nyindex, times = nobs)]
              }
            }
            if (is.ffpc) {
              ffpc <- object$pffr$ffpc[[grep(
                paste(cov, "[,\\)]", sep = ""),
                names(object$pffr$ffpc)
              )]]
              # scores of the new curves, computed as for the fitted ones:
              xiMat <- ffpc_scores(ffpc, newdata[[cov]])
              colnames(xiMat) <- paste(
                make.names(cov),
                ".PC",
                1:ncol(xiMat),
                sep = ""
              )
              xiMat <- xiMat[rep(1:nobs, each = nyindex), , drop = FALSE]
              for (nm in colnames(xiMat)) {
                gamdata[[nm]] <- xiMat[, nm]
              }
            }
            if (!(is.ff | is.sff | is.ffpc | is.pcre)) {
              # a concurrent covariate for a single curve is a matrix with 1 row
              is_functional <- is.matrix(newdata[[cov]]) &&
                ncol(newdata[[cov]]) > 1
              if (is_functional && ncol(newdata[[cov]]) != nyindex) {
                stop(
                  "Functional covariate ",
                  cov,
                  " in newdata has ",
                  ncol(newdata[[cov]]),
                  " columns, but the response was observed at ",
                  nyindex,
                  " points.",
                  call. = FALSE
                )
              }
              gamdata[[cov]] <- if (!is_functional) {
                #just repeat each entry nyindex-times to correspond to vec(<Response>)
                drop(newdata[[cov]])[rep(1:nobs, each = nyindex)]
              } else {
                # stack the matrix of the functional covariate (row-wise!)
                as.vector(t(newdata[[cov]]))
              }
            }
          }
        }
      }
      # variables of offset() terms in the formula
      for (nm in setdiff(object$pffr$offset_vars, names(gamdata))) {
        if (!nm %in% names(newdata)) {
          stop("newdata is missing offset variable: ", nm, call. = FALSE)
        }
        off <- newdata[[nm]]
        gamdata[[nm]] <- if (is.matrix(off) && ncol(off) > 1) {
          as.vector(t(off))
        } else {
          rep(as.vector(off), each = nyindex)
        }
      }
      # by-variables of the varying coefficients of parametric terms
      # (dummies for factor levels, interactions, ...), coded as in the fit
      par_design <- object$pffr$par_design
      if (!is.null(par_design)) {
        par_vars <- all.vars(par_design$terms)
        if (all(par_vars %in% names(gamdata))) {
          gamdata[par_design$by_names] <- pffr_par_design_columns(
            par_design,
            gamdata[par_vars]
          )
        } else if (is.null(dots$terms)) {
          stop(
            "newdata is missing covariate(s): ",
            paste(setdiff(par_vars, names(gamdata)), collapse = ", "),
            call. = FALSE
          )
        }
      }
      gamdata <- list2df(gamdata)
      call[["newdata"]] <- gamdata
    }
  } else {
    call$newdata <- eval(call$newdata)
    nobs <- object$pffr$nobs
  }
  isIrregular <- missing(newdata) & object$pffr$is_sparse

  # Honor the fit-time covariance for standard errors: resolve the CL2
  # covariance through the accessor and inject it into the local `object` so
  # predict.gam's se.fit uses it (the caller's object is not modified).
  # Model-based fits are left untouched so predict.gam sees the fit's own
  # matrices exactly as mgcv produced them.
  use_sandwich <- !identical(pffr_canonicalize_cov(object)$fit_type, "none")
  if (isTRUE(se.fit) && !identical(type, "lpmatrix") && use_sandwich) {
    vsw <- pffr_vcov(object)
    object$Vp <- vsw
    object$Vc <- vsw
  }

  #call predict.gam
  call[[1]] <- if (inherits(object, "bam")) {
    mgcv::predict.bam
  } else mgcv::predict.gam
  call$object <- as.name("object")
  ret <- eval(call)

  # Names of the linear predictors of location-scale fits (NULL for models with
  # a single one): predict.gam returns one column for each of them.
  lp_names <- pffr_lp_names(object)
  by_predictor <- function(x, reshape) {
    if (is.null(lp_names)) return(reshape(x))
    ret <- lapply(seq_along(lp_names), function(j) reshape(x[, j]))
    names(ret) <- lp_names
    ret
  }

  # Critical values for pointwise intervals fit +/- crit * se.fit, with the
  # same reference as coef.pffr() for the same contrasts (rows of the
  # prediction matrix).
  if (isTRUE(se.fit) && type %in% c("link", "response")) {
    pffr_inform_ncv_intervals(object)
    lp_call <- call
    lp_call$type <- "lpmatrix"
    lp_call$se.fit <- FALSE
    cv <- pffr_pointwise_crit(
      object,
      X = pffr_lp_contrasts(eval(lp_call), lp_names),
      level = level,
      use_sandwich = use_sandwich
    )
    ret$crit <- rep_len(cv$crit, length(ret$fit))
    ret$df <- cv$df
    if (!is.null(lp_names)) {
      dim(ret$crit) <- dim(ret$df) <- dim(ret$fit)
    }
  }

  if (type == "lpmatrix" && reformat) {
    reformat <- FALSE
    warning("Setting reformat to FALSE for type=\"lpmatrix\".")
  }

  #reformat into matrices with same shape as <Response>

  if (reformat) {
    if (!isIrregular) {
      if (missing(newdata) && !is.null(object$pffr$missing_indices)) {
        #pad with NAs at the appropriate locations so that fits are nobs x nyindex:
        insertNA <- function(x) {
          if (length(x) != nobs * object$pffr$nyindex) {
            tmp <- rep(NA, nobs * object$pffr$nyindex)
            tmp[-object$pffr$missing_indices] <- x
            return(tmp)
          } else {
            return(x)
          }
        }
      } else insertNA <- function(x) return(x)
      to_matrix <- function(x) {
        matrix(
          insertNA(x),
          nrow = nobs,
          ncol = object$pffr$nyindex,
          byrow = TRUE
        )
      }

      if (se.fit) {
        if (type %in% c("terms", "iterms")) {
          ret <- lapply(
            ret,
            function(x)
              do.call(
                list,
                sapply(1:ncol(x), function(i) {
                  #browser()
                  d <- list(I(matrix(
                    insertNA(x[, i]),
                    nrow = nobs,
                    ncol = object$pffr$nyindex,
                    byrow = TRUE
                  )))
                  names(d) <- colnames(x)[i]
                  return(d)
                })
              )
          )
        } else {
          ret <- lapply(ret, by_predictor, reshape = to_matrix)
        }
      } else {
        if (type %in% c("terms", "iterms")) {
          ret <- do.call(
            list,
            sapply(1:ncol(ret), function(i) {
              #browser()
              d <- list(I(matrix(
                insertNA(ret[, i]),
                nrow = nobs,
                ncol = object$pffr$nyindex,
                byrow = TRUE
              )))
              names(d) <- colnames(ret)[i]
              return(d)
            })
          )
        } else
          ret <- by_predictor(ret, reshape = to_matrix)
      }
    } else {
      evalpoints <- object$pffr$ydata[, c(".obs", ".index")]
      to_ydata <- function(x) cbind(evalpoints, .value = x)
      if (se.fit) {
        if (type %in% c("terms", "iterms")) {
          ret <- lapply(
            ret,
            function(x)
              do.call(
                list,
                sapply(1:ncol(x), function(i) {
                  #browser()
                  d <- list(cbind(evalpoints, .value = x[, i]))
                  names(d) <- colnames(x)[i]
                  return(d)
                })
              )
          )
        } else {
          ret <- lapply(ret, by_predictor, reshape = to_ydata)
        }
      } else {
        if (type %in% c("terms", "iterms")) {
          ret <- do.call(
            list,
            sapply(1:ncol(ret), function(i) {
              #browser()
              d <- list(cbind(evalpoints, .value = ret[, i]))
              names(d) <- colnames(ret)[i]
              return(d)
            })
          )
        } else ret <- by_predictor(ret, reshape = to_ydata)
      }
    }
  }
  return(ret)
}

# Names of the linear predictors of a fit with more than one of them, NULL for
# models with a single linear predictor. The names for gaulss are those used by
# fitted.pffr(which = "both").
pffr_lp_names <- function(object) {
  lpi <- attr(object$formula, "lpi")
  if (length(lpi) < 2) return(NULL)
  if (identical(object$family$family, "gaulss")) return(c("mean", "scale"))
  paste0("lp", seq_along(lpi))
}

# Contrasts for the predictions of each linear predictor: the columns of an
# lpmatrix with several linear predictors belong to different predictors, so
# the contrasts of predictor j are the lpmatrix with all other columns set to
# zero. Stacked by linear predictor, as in the columns of predict.gam()'s fit.
pffr_lp_contrasts <- function(X, lp_names) {
  if (is.null(lp_names)) return(X)
  do.call(
    rbind,
    lapply(attr(X, "lpi"), function(ind) {
      X[, -ind] <- 0
      X
    })
  )
}

# Labels for the parametric coefficients in coef() and summary() of fits with
# more than one linear predictor: mgcv appends ".1", ".2", ... to the names of
# coefficients of the second, third, ... linear predictor.
pffr_label_lp_coefs <- function(object, coef_names) {
  lpi <- attr(object$formula, "lpi")
  for (j in seq_along(lpi)[-1]) {
    own <- which(
      coef_names %in%
        names(object$coefficients)[setdiff(lpi[[j]], lpi[[1]])]
    )
    prefix <- if (identical(object$family$family, "gaulss")) {
      "log(SD): "
    } else {
      paste0("lp", j, ": ")
    }
    coef_names[own] <- paste0(
      prefix,
      sub("\\.[0-9]+$", "", coef_names[own])
    )
  }
  coef_names
}

#' Obtain model matrix for a pffr fit
#'
#' @param object a fitted \code{pffr}-object
#' @param ... other arguments, passed to \code{\link[mgcv]{predict.gam}}.
#'
#' @return A model matrix
#' @method model.matrix pffr
#' @author Fabian Scheipl
model.matrix.pffr <- function(object, ...) {
  if (!inherits(object, "pffr")) stop("`object' is not of class \"pffr\"")
  predict(object, type = "lpmatrix", reformat = FALSE, ...)
}

#' Obtain residuals and fitted values for a pffr models
#'
#' See \code{\link{predict.pffr}} for alternative options to extract estimated
#' values from a \code{pffr} object.
#' Fitted values are on the scale of the response, like
#' \code{predict(object, type = "response")}. For the estimated additive
#' predictor of models with link functions, use \code{predict(object)}.
#'
#' For \code{family = "gaulss"} (Gaussian location-scale models), there are two
#' sets of fitted values: means and, as in \code{\link[mgcv]{gaulss}},
#' \emph{inverse} standard deviations \eqn{1/\sigma}. Use the \code{which}
#' argument in \code{fitted.pffr} to control which values are returned.
#'
#' @param object a fitted \code{pffr}-object
#' @param reformat logical, defaults to TRUE. Should residuals/fitted values be returned in
#'   \code{n x yindex} matrix form (regular grid data) or, respectively, in the
#'   shape of the originally supplied \code{ydata} argument (sparse/irregular
#'   data), or, if \code{FALSE}, simply as a long vector as returned by
#'   \code{resid.gam()} or \code{fitted.gam()}?
#' @param which For \code{fitted.pffr} with \code{family = "gaulss"} only:
#'   which fitted values to return. One of \code{"mean"} (default, returns
#'   predicted means), \code{"scale"} (returns predicted inverse standard
#'   deviations \eqn{1/\sigma}), or \code{"both"} (returns list with both components).
#' @param ... other arguments, passed to \code{\link[mgcv]{residuals.gam}}.
#'
#' @return A matrix or \code{ydata}-like \code{data.frame} or a vector of
#'   residuals / fitted values (see \code{reformat}-argument). For
#'   \code{fitted.pffr} with \code{family = "gaulss"} and \code{which = "both"},
#'   returns a list with \code{mean} and \code{scale} components.
#' @export
#' @importFrom mgcv residuals.gam
#' @method residuals pffr
#' @aliases fitted.pffr
#' @author Fabian Scheipl
residuals.pffr <- function(object, reformat = TRUE, ...) {
  if (!inherits(object, "pffr")) stop("`object' is not of class \"pffr\"")
  ret <- mgcv::residuals.gam(object, ...)
  if (reformat) {
    if (!object$pffr$is_sparse) {
      if (!(length(ret) == object$pffr$nobs * object$pffr$nyindex)) {
        tmp <- rep(NA, object$pffr$nobs * object$pffr$nyindex)
        tmp[-object$pffr$missing_indices] <- ret
        ret <- tmp
      }
      ret <- matrix(
        ret,
        nrow = object$pffr$nobs,
        ncol = object$pffr$nyindex,
        byrow = TRUE
      )
    } else {
      tmp <- object$pffr$ydata
      tmp[, ".value"] <- ret
      ret <- tmp
    }
  }
  return(ret)
}

#' @method fitted pffr
#' @export
#' @rdname residuals.pffr
fitted.pffr <- function(
  object,
  reformat = TRUE,
  which = c("mean", "scale", "both"),
  ...
) {
  if (!inherits(object, "pffr")) {
    stop("`object' is not of class \"pffr\"")
  }
  which <- match.arg(which)

  ret <- object$fitted.values
  is_gaulss <- object$family$family == "gaulss"

  # Helper to reformat a single vector of fitted values
  reformat_fitted <- function(vals) {
    if (!object$pffr$is_sparse) {
      if (!(length(vals) == object$pffr$nobs * object$pffr$nyindex)) {
        tmp <- rep(NA, object$pffr$nobs * object$pffr$nyindex)
        tmp[-object$pffr$missing_indices] <- vals
        vals <- tmp
      }
      matrix(
        vals,
        nrow = object$pffr$nobs,
        ncol = object$pffr$nyindex,
        byrow = TRUE
      )
    } else {
      tmp <- object$pffr$ydata
      tmp[, ".value"] <- vals
      tmp
    }
  }

  if (is_gaulss && is.matrix(ret) && ncol(ret) >= 2) {
    # gaulss: column 1 = mean, column 2 = 1 / sd
    mean_vals <- ret[, 1]
    scale_vals <- ret[, 2]

    if (reformat) {
      mean_mat <- reformat_fitted(mean_vals)
      scale_mat <- reformat_fitted(scale_vals)

      ret <- switch(
        which,
        mean = mean_mat,
        scale = scale_mat,
        both = list(mean = mean_mat, scale = scale_mat)
      )
    } else {
      ret <- switch(
        which,
        mean = mean_vals,
        scale = scale_vals,
        both = list(mean = mean_vals, scale = scale_vals)
      )
    }
  } else {
    # Non-gaulss or single-column case
    if (which != "mean" && !is_gaulss) {
      warning("'which' argument is ignored for non-gaulss families")
    }
    if (reformat) {
      ret <- reformat_fitted(ret)
    }
  }

  ret
}

#' Plot a pffr fit
#'
#' Plot a fitted pffr-object. Simply dispatches to \code{\link[mgcv]{plot.gam}}.
#' Its standard-error bands use the fit's covariance: the CL2 sandwich for
#' fits with \code{sandwich = TRUE} (the default), the model-based covariance
#' otherwise. They are mgcv's bands (see argument \code{se} of
#' \code{\link[mgcv]{plot.gam}}): \eqn{\pm 2}{+/- 2} standard errors for
#' one-dimensional effects in \pkg{mgcv} versions before 1.9-4, pointwise 95\%
#' intervals from normal quantiles, i.e. \eqn{\pm 1.96}{+/- 1.96} standard
#' errors, since then. They are not intervals with Satterthwaite critical values;
#' use \code{\link{coef.pffr}} with \code{ci = "pointwise"} for those.
#'
#' \strong{Using the returned plot data.} \code{plot.gam} evaluates
#' one-dimensional effects, e.g. coefficient functions \eqn{\beta(t)}, on its own
#' grid of \code{n = 100} \emph{equidistant} points over the range of the
#' response index, not at the points in \code{yind}. If \code{yind} is not
#' equidistant, the returned \code{fit} has to be plotted against the returned
#' \code{x}, not against \code{yind}, and a larger \code{n} may be needed to
#' show details in regions where \code{yind} is dense. The entries of the
#' returned list are in the order of \code{x$smooth}, usually starting with the
#' functional intercept if there is one. Note that
#' \itemize{
#'   \item the returned \code{se} is already multiplied by the width of the
#'     bands, which is the entry \code{se.mult} of the returned data, i.e. for
#'     one-dimensional effects it is 2 or 1.96 \emph{times} the standard error by
#'     default: use \code{fit -/+ se}, not \code{fit -/+ 1.96 * se}, and
#'     \code{se / se.mult} for standard errors.
#'   \item the functional intercept is centred, i.e. it is plotted without its
#'     level \code{(Intercept)}, see \code{\link{coef.pffr}}. For a numeric
#'     covariate \code{z} in \code{~ z}, the coefficient function is not centred.
#'   \item by default, all one-dimensional effects are plotted with a common
#'     y-axis. Use \code{scale = 0} for separate ones and \code{select} to plot
#'     only some of the terms.
#' }
#' \code{\link{coef.pffr}} returns the same estimates with unscaled standard
#' errors in a more convenient form. For fits with \code{sandwich = FALSE} its
#' standard errors include smoothing parameter uncertainty, those of
#' \code{plot} only do so with \code{unconditional = TRUE}.
#'
#' @param x a fitted \code{pffr}-object
#' @param ... arguments handed over to \code{\link[mgcv]{plot.gam}}
#'
#' @return This function only generates plots (and invisibly returns
#'   \code{\link[mgcv]{plot.gam}}'s plot data).
#' @method plot pffr
#' @export
#' @importFrom mgcv plot.gam
#' @author Fabian Scheipl
plot.pffr <- function(x, ...) {
  call <- match.call()
  call[[1]] <- mgcv::plot.gam
  # Honor the fit-time covariance: inject the CL2 covariance into the local
  # `x` so plot.gam's standard-error bands use it. Model-based fits keep their
  # matrices untouched.
  if (!identical(pffr_canonicalize_cov(x)$fit_type, "none")) {
    vsw <- pffr_vcov(x)
    x$Vp <- vsw
    x$Vc <- vsw
  }
  #drop "pffr" class and replace <object> with changed value s.t. method dispatch works without glitches
  class(x) <- class(x)[-1]
  # point the call at the modified local object (as in summary.pffr/
  # predict.pffr); otherwise eval() would resolve the caller's original
  # object and the class/covariance changes above would be ignored.
  call$x <- as.name("x")
  invisible(eval(call))
}


# -----------------------------------------------------------------------------
# Helper functions for coef.pffr (extracted for clarity and testability)
# -----------------------------------------------------------------------------

#' Safely compute range for coef.pffr
#'
#' Returns NA range for factors, otherwise numeric range.
#'
#' @param x A vector (possibly factor).
#' @returns Numeric vector of length 2 with range or c(NA, NA) for factors.
#' @keywords internal
coef_safe_range <- function(x) {
  if (is.factor(x)) return(c(NA, NA))
  range(x, na.rm = TRUE)
}

#' Generate evaluation grid for smooth term
#'
#' Creates a data frame grid over the range of the covariates for coefficient
#' evaluation.
#'
#' @param trm A smooth term object from object$smooth.
#' @param model_data The model data frame (object$model).
#' @param pffr_info List with pffr metadata: yind_name, pcre_terms.
#' @param grid_sizes Named list with n1, n2, n3 grid sizes.
#' @param is_pcre Logical, is this a pcre term?
#' @returns A data frame suitable for PredictMat, with xm/ym/zm attributes.
#' @keywords internal
#' @importFrom mgcv get.var
coef_make_data_grid <- function(
  trm,
  model_data,
  pffr_info,
  grid_sizes,
  is_pcre
) {
  x <- get.var(trm$term[1], model_data)

  # 1-dimensional smooth

  if (trm$dim == 1) {
    xg <- if (is.factor(x)) unique(x) else
      seq(min(x), max(x), length = grid_sizes$n1)
    d <- data.frame(xg)
    colnames(d) <- trm$term
    attr(d, "xm") <- xg
    return(finalize_grid_by_var(d, trm))
  }

  # PCRE term (special case)
  if (is_pcre) {
    ng <- grid_sizes$n2
    xg <- if (is.factor(x)) unique(x) else seq(min(x), max(x), length = ng)

    which_pcre <- which(
      sapply(pffr_info$pcre_terms, `[[`, "idname") == trm$term[1]
    )
    pcreterm <- pffr_info$pcre_terms[[which_pcre]]
    yg <- seq(min(pcreterm$yind), max(pcreterm$yind), l = ng)

    # Interpolate eigenfunctions to grid values
    efcts_grid <- sapply(colnames(pcreterm$efunctions), function(nm) {
      approx(
        x = pcreterm$yind,
        y = pcreterm$efunctions[, nm],
        xout = yg,
        method = "linear"
      )$y
    })
    efcts_grid <- data.frame(efcts_grid[rep(1:ng, each = length(xg)), ])
    colnames(efcts_grid) <- colnames(pcreterm$efunctions)

    d <- cbind(expand.grid(xg, yg), efcts_grid)
    colnames(d)[1:2] <- c(trm$term[1], paste0(pffr_info$yind_name, ".vec"))
    attr(d, "xm") <- xg
    attr(d, "ym") <- yg
    return(finalize_grid_by_var(d, trm))
  }

  # Multi-dimensional smooth (dim > 1)
  ng <- if (trm$dim == 2) grid_sizes$n2 else grid_sizes$n3

  xg <- if (is.factor(x)) unique(x) else seq(min(x), max(x), length = ng)
  y <- get.var(trm$term[2], model_data)
  yg <- if (is.factor(y)) unique(y) else seq(min(y), max(y), length = ng)

  if (length(trm$term) == 2) {
    d <- expand.grid(xg, yg)
    attr(d, "xm") <- xg
    attr(d, "ym") <- yg
  } else {
    z <- get.var(trm$term[3], model_data)
    zg <- if (is.factor(z)) unique(z) else seq(min(z), max(z), length = ng)
    d <- expand.grid(xg, yg, zg)
    attr(d, "xm") <- xg
    attr(d, "ym") <- yg
    attr(d, "zm") <- zg
  }
  colnames(d) <- trm$term
  finalize_grid_by_var(d, trm)
}

#' Add by-variable column to grid if needed
#'
#' @param d Data frame grid.
#' @param trm Smooth term object.
#' @returns Modified data frame with by column set to 1 if applicable.
#' @keywords internal
finalize_grid_by_var <- function(d, trm) {
  if (trm$by != "NA") {
    d$by <- 1
    colnames(d) <- c(head(colnames(d), -1), trm$by)
  }
  d
}

#' Resolve optional fixed evaluation grid for one smooth term
#'
#' @param eval_grid Optional list of per-term evaluation grids.
#' @param smooth_names Character vector of smooth names from object$smooth.
#' @param i Smooth term index.
#' @returns Data frame grid or NULL.
#' @keywords internal
resolve_eval_grid_for_term <- function(eval_grid, smooth_names, i) {
  if (is.null(eval_grid)) return(NULL)
  if (!is.list(eval_grid)) {
    stop("'eval_grid' must be a list when supplied.")
  }

  d <- NULL
  if (!is.null(names(eval_grid)) && smooth_names[i] %in% names(eval_grid)) {
    d <- eval_grid[[smooth_names[i]]]
  }
  if (is.null(d) && length(eval_grid) >= i) {
    d <- eval_grid[[i]]
  }
  d
}

#' Ensure evaluation grid has axis attributes used by coef extraction
#'
#' @param d Evaluation grid data frame.
#' @param trm Smooth term object.
#' @param is_pcre Logical, is this a pcre term?
#' @param pffr_info List with yind_name.
#' @returns Data frame with xm/ym/zm attributes set.
#' @keywords internal
ensure_grid_axis_attributes <- function(d, trm, is_pcre, pffr_info) {
  if (!is.data.frame(d)) {
    stop("Each 'eval_grid' entry must be a data.frame.")
  }
  if (is.null(attr(d, "xm")) && trm$term[1] %in% names(d)) {
    attr(d, "xm") <- unique(d[[trm$term[1]]])
  }

  if (trm$dim >= 2 || is_pcre) {
    y_term <- if (is_pcre) paste0(pffr_info$yind_name, ".vec") else trm$term[2]
    if (is.null(attr(d, "ym")) && y_term %in% names(d)) {
      attr(d, "ym") <- unique(d[[y_term]])
    }
  }

  if (trm$dim >= 3 && length(trm$term) >= 3 && trm$term[3] %in% names(d)) {
    if (is.null(attr(d, "zm"))) {
      attr(d, "zm") <- unique(d[[trm$term[3]]])
    }
  }

  d
}

#' Compute predictions for coefficient extraction
#'
#' Evaluates smooth term on grid and computes coefficients and standard errors.
#'
#' @param trm Smooth term object.
#' @param data_grid Data frame from coef_make_data_grid.
#' @param object_info List with: coefficients, cmX, Vp.
#' @param pffr_info List with: yind_name.
#' @param covmat Covariance matrix for SE computation.
#' @param se Logical, compute standard errors?
#' @param seWithMean Logical, include mean uncertainty?
#' @param is_pcre Logical, is this a pcre term?
#' @param ci One of "none", "pointwise", "simultaneous".
#' @param level Confidence level for intervals.
#' @param coef_draws Simulated coefficient perturbations (for simultaneous CIs).
#' @param t_scale Optional multiplier-t scaling, one positive value per
#'   simulation draw.
#' @param crit_setup A [pffr_crit_setup()] result (pointwise intervals).
#' @returns List with x, y, z coordinates, value, se, coef data frame, dim.
#' @keywords internal
#' @importFrom mgcv PredictMat
coef_get_predictions <- function(
  trm,
  data_grid,
  object_info,
  pffr_info,
  covmat,
  se,
  seWithMean,
  is_pcre,
  ci = "none",
  level = 0.95,
  coef_draws = NULL,
  t_scale = NULL,
  crit_setup = NULL
) {
  X <- PredictMat(trm, data_grid)

  # For pcre terms, temporarily adjust term for axis setup
  if (is_pcre) {
    trm$dim <- 2
    trm$term[2] <- paste0(pffr_info$yind_name, ".vec")
  }

  # Build result structure based on dimensionality
  P <- build_coef_axes(trm, data_grid)

  # Compute predicted values
  trmind <- trm$first.para:trm$last.para
  P$value <- X %*% object_info$coefficients[trmind]
  P$coef <- cbind(data_grid, value = P$value)

  linear_map <- NULL
  if (se) {
    linear_map <- build_coef_linear_map(
      X = X,
      trmind = trmind,
      trm = trm,
      object_info = object_info,
      seWithMean = seWithMean
    )
  }
  P <- coef_add_inference(
    P,
    linear_map = linear_map,
    covmat = covmat,
    se = se,
    ci = ci,
    level = level,
    coef_draws = coef_draws,
    t_scale = t_scale,
    crit_setup = crit_setup
  )

  P$dim <- trm$dim
  P
}

#' Add standard errors and intervals to coefficient values
#'
#' @param P List with the estimated values in \code{P$value} and the table
#'   \code{P$coef}.
#' @param linear_map List returned by \code{\link{build_coef_linear_map}}, or
#'   \code{NULL} if \code{se} is not requested.
#' @inheritParams coef_get_predictions
#' @returns \code{P} with \code{se}, \code{crit} and the columns \code{se},
#'   \code{lower}, \code{upper}, \code{df} in \code{P$coef} as requested.
#' @keywords internal
coef_add_inference <- function(
  P,
  linear_map,
  covmat,
  se,
  ci = "none",
  level = 0.95,
  coef_draws = NULL,
  t_scale = NULL,
  crit_setup = NULL
) {
  if (!se) return(P)
  P$se <- compute_coef_se(linear_map = linear_map, covmat = covmat)
  P$coef <- cbind(P$coef, se = P$se)
  if (ci == "simultaneous") {
    P$crit <- compute_ci_critical(
      ci = ci,
      level = level,
      se_vec = P$se,
      linear_map = linear_map,
      coef_draws = coef_draws,
      t_scale = t_scale
    )
    ci_half <- P$crit * P$se
    P$coef <- cbind(
      P$coef,
      lower = P$value - ci_half,
      upper = P$value + ci_half
    )
  } else if (ci == "pointwise") {
    # Per-point critical values: a vector for Satterthwaite critical values.
    pw <- pffr_pointwise_crit_values(
      crit_setup,
      level = level,
      Xp = pointwise_full_contrasts(linear_map, p = ncol(covmat))
    )
    P$crit <- pw$crit
    ci_half <- pw$crit * P$se
    P$coef <- cbind(
      P$coef,
      lower = P$value - ci_half,
      upper = P$value + ci_half,
      df = pw$df
    )
  }
  P
}

#' Coefficient surface of an ffpc term for coef.pffr
#'
#' Evaluates the surface \eqn{\beta(s,t) = \sum_k \psi_k(s)\tilde\beta_k(t)}
#' implied by an \code{\link{ffpc}} term on the covariate's index \code{xind}
#' times \code{t}, with the same standard errors and intervals as other terms.
#' The estimated FPCs are treated as fixed, so the surface is a fixed linear map
#' of the coefficients (see \code{\link{ffpc_surface_map}}).
#'
#' @param object A fitted \code{pffr} object.
#' @param which Index of the ffpc term in \code{object$pffr$ffpc}.
#' @param t Evaluation points along the response index.
#' @inheritParams coef_add_inference
#' @param object_info List with \code{coefficients}.
#' @returns A list structured like the other entries of
#'   \code{coef.pffr()$smterms}, with \code{dim = 2}.
#' @keywords internal
coef_ffpc_surface <- function(
  object,
  which,
  t,
  object_info,
  covmat,
  se,
  ci = "none",
  level = 0.95,
  coef_draws = NULL,
  t_scale = NULL,
  crit_setup = NULL
) {
  map <- ffpc_surface_map(object, which, t)
  trm_name <- names(object$pffr$ffpc)[which]
  xlab <- deparse(as.call(formula(paste("~", trm_name))[[2]])$xind)
  xlab <- if (xlab == "NULL") "xindex" else xlab
  ylab <- object$pffr$yind_name
  grid <- data.frame(
    rep(map$s, times = length(map$t)),
    rep(map$t, each = length(map$s))
  )
  colnames(grid) <- c(xlab, paste0(ylab, ".vec"))
  P <- list(
    x = map$s,
    y = map$t,
    xlab = xlab,
    ylab = ylab,
    xlim = range(map$s),
    ylim = range(map$t)
  )
  P$value <- map$L %*% object_info$coefficients
  P$coef <- cbind(grid, value = P$value)
  linear_map <- list(X = map$L, use_full = TRUE, trmind = NULL)
  P <- coef_add_inference(
    P,
    linear_map = linear_map,
    covmat = covmat,
    se = se,
    ci = ci,
    level = level,
    coef_draws = coef_draws,
    t_scale = t_scale,
    crit_setup = crit_setup
  )
  P$dim <- 2
  P$main <- paste0(
    "ffpc(",
    sub("\\.ffpc$", "", object$pffr$ffpc[[which]]$id),
    ")"
  )
  P
}

#' Build coordinate axes for coefficient results
#'
#' @param trm Smooth term with dim attribute.
#' @param data_grid Grid data frame with xm/ym/zm attributes.
#' @returns List with x, y, z, xlab, ylab, zlab, xlim, ylim, zlim as appropriate.
#' @keywords internal
build_coef_axes <- function(trm, data_grid) {
  if (trm$dim == 1) {
    return(list(
      x = attr(data_grid, "xm"),
      xlab = trm$term,
      xlim = coef_safe_range(attr(data_grid, "xm"))
    ))
  }

  if (trm$dim == 2) {
    return(list(
      x = attr(data_grid, "xm"),
      y = attr(data_grid, "ym"),
      xlab = trm$term[1],
      ylab = trm$term[2],
      xlim = coef_safe_range(attr(data_grid, "xm")),
      ylim = coef_safe_range(attr(data_grid, "ym"))
    ))
  }

  if (trm$dim == 3) {
    return(list(
      x = attr(data_grid, "xm"),
      y = attr(data_grid, "ym"),
      z = attr(data_grid, "zm"),
      xlab = trm$term[1],
      ylab = trm$term[2],
      zlab = trm$term[3],
      xlim = coef_safe_range(attr(data_grid, "xm")),
      ylim = coef_safe_range(attr(data_grid, "ym")),
      zlim = coef_safe_range(attr(data_grid, "zm"))
    ))
  }

  NULL
}

#' Build linear map used for smooth-term uncertainty calculations
#'
#' @param X Prediction matrix for the smooth term.
#' @param trmind Index vector for term parameters.
#' @param trm Smooth term object (for nCons and meanL1).
#' @param object_info List with cmX, Vp and, for models with several linear
#'   predictors, lpi (list of the coefficient indices of each of them).
#' @param seWithMean Logical, use seWithMean approach?
#' @returns List with linear map matrix and indexing metadata.
#' @keywords internal
build_coef_linear_map <- function(X, trmind, trm, object_info, seWithMean) {
  if (seWithMean && attr(trm, "nCons") > 0) {
    message("using seWithMean for ", trm$label, ".")
    X1 <- matrix(object_info$cmX, nrow(X), ncol(object_info$Vp), byrow = TRUE)
    meanL1 <- trm$meanL1
    if (!is.null(meanL1)) X1 <- X1 / meanL1
    X1[, trmind] <- X
    # With several linear predictors (gaulss), only the means of the terms in
    # the same linear predictor are relevant (as in mgcv::plot.gam).
    if (!is.null(object_info$lpi)) {
      own <- vapply(object_info$lpi, \(ind) any(trmind %in% ind), logical(1))
      X1[, -unique(unlist(object_info$lpi[own]))] <- 0
    }
    return(list(X = X1, use_full = TRUE, trmind = trmind))
  }
  list(X = X, use_full = FALSE, trmind = trmind)
}

#' Compute standard errors for coefficient extraction
#'
#' @param linear_map List returned by build_coef_linear_map().
#' @param covmat Covariance matrix.
#' @returns Numeric vector of standard errors.
#' @keywords internal
compute_coef_se <- function(linear_map, covmat) {
  if (linear_map$use_full) {
    return(sqrt(rowSums((linear_map$X %*% covmat) * linear_map$X)))
  }
  trmind <- linear_map$trmind
  sqrt(rowSums((linear_map$X %*% covmat[trmind, trmind]) * linear_map$X))
}

#' Draw coefficient perturbations for simultaneous intervals
#'
#' @param covmat Covariance matrix.
#' @param n_sim Number of simulation draws.
#' @param sim_seed Optional integer seed.
#' @param df Optional degrees of freedom for multiplier-t scaling.
#' @returns Matrix with one simulated perturbation vector per column, or a list
#'   with elements `draws` and `t_scale` when `df` is supplied.
#' @keywords internal
draw_coef_perturbations <- function(covmat, n_sim, sim_seed = NULL, df = NULL) {
  if (!is.null(sim_seed)) {
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has_seed)
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit(
      {
        if (has_seed) {
          assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (
          exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        ) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      },
      add = TRUE
    )
    set.seed(sim_seed)
  }

  cov_sym <- 0.5 * (covmat + t(covmat))
  eig <- eigen(cov_sym, symmetric = TRUE)
  eig$values <- pmax(eig$values, 0)
  root_cov <- eig$vectors %*% diag(sqrt(eig$values), nrow = length(eig$values))

  draws <- root_cov %*%
    matrix(
      stats::rnorm(ncol(covmat) * n_sim),
      nrow = ncol(covmat),
      ncol = n_sim
    )
  if (is.null(df)) return(draws)
  if (!is.numeric(df) || length(df) != 1 || !is.finite(df) || df <= 0) {
    stop("`df` must be a single positive finite number.", call. = FALSE)
  }
  list(
    draws = draws,
    t_scale = sqrt(df / stats::rchisq(n_sim, df = df))
  )
}

#' Compute critical value for pointwise/simultaneous intervals
#'
#' @param ci One of "none", "pointwise", "simultaneous".
#' @param level Confidence level.
#' @param se_vec Standard errors for one term.
#' @param linear_map List returned by build_coef_linear_map().
#' @param coef_draws Simulated coefficient perturbations for simultaneous CIs.
#' @param t_scale Optional multiplier-t scaling, one positive value per
#'   simulation draw.
#' @returns Scalar critical value.
#' @keywords internal
compute_ci_critical <- function(
  ci,
  level,
  se_vec,
  linear_map,
  coef_draws = NULL,
  t_scale = NULL
) {
  if (ci == "none") return(NA_real_)
  if (ci == "pointwise") return(stats::qnorm((1 + level) / 2))

  eps <- sqrt(.Machine$double.eps)
  valid <- is.finite(se_vec) & (se_vec > eps)
  if (!any(valid)) return(0)

  if (is.null(coef_draws)) {
    stop("coef_draws must be supplied for simultaneous intervals.")
  }
  if (!is.null(t_scale)) {
    if (
      !is.numeric(t_scale) ||
        length(t_scale) != ncol(coef_draws) ||
        any(!is.finite(t_scale)) ||
        any(t_scale <= 0)
    ) {
      stop(
        "`t_scale` must be a positive finite vector with one value per simulation draw.",
        call. = FALSE
      )
    }
  }

  term_draws <- if (linear_map$use_full) {
    linear_map$X %*% coef_draws
  } else {
    linear_map$X %*% coef_draws[linear_map$trmind, , drop = FALSE]
  }

  max_stat <- apply(
    abs(term_draws[valid, , drop = FALSE] / se_vec[valid]),
    2,
    max
  )
  if (!is.null(t_scale)) max_stat <- max_stat * t_scale
  as.numeric(stats::quantile(
    max_stat,
    probs = level,
    names = FALSE,
    type = 8,
    na.rm = TRUE
  ))
}

#' Expand a term's linear map to full-coefficient-space contrasts
#'
#' Returns the `n_points x p` matrix whose rows are the contrast vectors `a`
#' (one per evaluation point) in the full model coefficient space, as consumed
#' by the Satterthwaite df kernel. For the `seWithMean` path the linear map is
#' already full-width; otherwise the term columns are scattered into a zero
#' matrix at the term's coefficient indices.
#'
#' @param linear_map List returned by [build_coef_linear_map()].
#' @param p Number of model coefficients (full covariance dimension).
#' @returns An `n_points x p` contrast matrix.
#' @keywords internal
pointwise_full_contrasts <- function(linear_map, p) {
  if (isTRUE(linear_map$use_full)) {
    return(linear_map$X)
  }
  Xp <- matrix(0, nrow = nrow(linear_map$X), ncol = p)
  Xp[, linear_map$trmind] <- linear_map$X
  Xp
}

#' Get estimated coefficients from a pffr fit
#'
#' Returns estimated coefficient functions/surfaces \eqn{\beta(t), \beta(s,t)}
#' and estimated smooth effects \eqn{f(z), f(x,z)} or \eqn{f(x, z, t)} and their
#' point-wise estimated standard errors, optionally with confidence intervals.
#' Not implemented for smooths in more than 3 dimensions.
#'
#' Standard errors and intervals use the fit's covariance by default: for fits
#' with \code{sandwich = TRUE} (the default of \code{\link{pffr}}) the
#' curve-clustered CL2 sandwich (full-block leverage adjustment, Bayesian
#' form), with Satterthwaite critical values for pointwise intervals, i.e.
#' \eqn{t_\nu}{t_nu} quantiles with a separate working-model moment df
#' \eqn{\nu}{nu} for every evaluation point (returned in column \code{df});
#' otherwise the model-based covariance with Gaussian critical values. See the
#' section \sQuote{Inference} of \code{\link{pffr}} for the evidence and its
#' limits. Where a df is undefined (an evaluation point with zero sampling
#' variance) the Gaussian critical value is used, with a message. The df are
#' conditional on the fitted smoothing parameters and weights.
#'
#' For fits with \code{method = "NCV"}, use the estimate to describe the shape
#' of coefficient surfaces, and a REML fit of the same model for intervals:
#' intervals centred at the NCV estimate undercover (a message says so once per
#' session).
#'
#' For an \code{\link{ffpc}} term, which enters the model as one coefficient
#' function \eqn{\tilde\beta_k(t)} per FPC of the covariate, \code{smterms}
#' contains a single entry: the implied coefficient surface
#' \eqn{\hat\beta(s,t) = \sum_k \hat\psi_k(s)\hat{\tilde\beta}_k(t)}, with
#' \eqn{\int X^c_i(s)\hat\psi_k(s)ds} the FPC scores of the fit, evaluated on
#' the covariate's index \code{xind} times \code{n2} equidistant points over
#' the range of the response index. Its standard errors and intervals are
#' computed like those of all other terms, but treat the estimated FPCs
#' \eqn{\hat\psi_k} as fixed, i.e., they condition on the estimated
#' eigenfunctions. Its \eqn{\tilde\beta_k(t)} are unconstrained, so
#' \code{seWithMean} does not affect it. Use \code{\link{ffpcplot}} for the
#' \eqn{\tilde\beta_k(t)}.
#'
#' The \code{seWithMean}-option corresponds to the \code{"iterms"}-option in
#' \code{\link[mgcv]{predict.gam}}.
#'
#' \strong{Functional intercept.} The \code{Intercept(yindex)} term is centred
#' (sum-to-zero over the observed response grid); the level of
#' \eqn{\alpha(t)}{alpha(t)} is the scalar \code{"(Intercept)"} in
#' \code{pterms}. The full intercept is their sum,
#' \preformatted{alpha_hat <- cf$smterms[["Intercept(yindex)"]]$coef[, "value"] +
#'   cf$pterms["(Intercept)", "value"]}
#' but the \code{se} and interval of the centred term do not describe it: they
#' omit the level (\code{seWithMean = FALSE}) or add the column means of all
#' other terms (\code{seWithMean = TRUE}). For an interval for the full
#' \eqn{\alpha(t)}{alpha(t)} use \code{\link{pffr_predict_ci}} at covariate
#' values at which every other term vanishes (e.g. \code{X = 0} for
#' \code{ff(X)} and \code{z = 0} for a linear effect of a scalar \code{z}); its
#' prediction rows are then exactly the intercept rows
#' \eqn{(1, B(t))}{(1, B(t))}. See the examples of \code{\link{pffr_predict_ci}}.
#'
#' @param object a fitted \code{pffr}-object
#' @param raw logical, defaults to FALSE. If TRUE, the function simply returns \code{object$coefficients}
#' @param se logical, defaults to TRUE. Return estimated standard error of the estimates?
#' @param freq deprecated and ignored: model-based standard errors use the
#'   Bayesian posterior covariance, and the CL2 sandwich its Bayesian form.
#' @param sandwich \code{NULL} (default) uses the fit's covariance (see
#'   \code{\link{pffr}}); \code{TRUE} the CL2 sandwich; \code{FALSE} the
#'   model-based covariance (\code{object$Vp} for NCV fits, otherwise
#'   \code{object$Vc}), which is invalid under within-curve dependence. The
#'   character values of refund 0.1-40 are deprecated, see \code{\link{pffr}}.
#' @param cluster optional grouping for the CL2 sandwich: a vector with one
#'   entry per curve (functional observation) mapping each curve to its
#'   independent unit. Defaults to \code{NULL}, inheriting the fit-time grouping
#'   (by curve if none was supplied). With several curves per subject, cluster
#'   by subject. Only supported for densely-observed responses. A fit-time
#'   \code{cluster} grouping cannot be switched back off with
#'   \code{cluster = NULL} (that inherits the fit); to force by-curve clustering
#'   on a fit that was given a coarser grouping, pass
#'   \code{cluster = seq_len(<number of curves>)}.
#' @param seWithMean logical, defaults to TRUE. Include uncertainty about the
#'   intercept/overall mean in standard errors returned for smooth components?
#'   Acts only on terms with an identifiability constraint (e.g.
#'   \code{Intercept(yindex)}); \code{ff()} terms and varying coefficients of
#'   scalar covariates are unconstrained by-variable smooths and are unaffected.
#' @param n1 see below
#' @param n2 see below
#' @param n3 \code{n1, n2, n3} give the number of gridpoints for 1-/2-/3-dimensional smooth terms
#' used in the marginal equidistant grids over the range of the covariates at which the estimated effects are evaluated.
#' These grids do not depend on the spacing of the evaluation points \code{yind} of the response: if \code{yind} is much
#' denser in some regions than in others, increase \code{n1} to see details there, and plot the estimates against the
#' returned \code{x}, not against \code{yind}.
#' @param ci Type of confidence intervals to return in addition to standard
#'   errors. One of \code{"none"} (default), \code{"pointwise"}, or
#'   \code{"simultaneous"}. Only pointwise intervals were evaluated in the
#'   simulation study behind the defaults. Simultaneous bands use a
#'   simulation-based multiplier with a finite-sample \eqn{t_{G-1}}{t_(G-1)}
#'   reference (\eqn{G} curves or clusters) for the CL2 sandwich and a Gaussian
#'   reference for the model-based covariance.
#' @param level Confidence level for confidence intervals, defaults to
#'   \code{0.95}.
#' @param n_sim Number of simulations for simultaneous intervals, defaults to
#'   \code{2000}. Ignored unless \code{ci = "simultaneous"}.
#' @param sim_seed Optional integer seed for simultaneous interval simulation.
#' @param ... other arguments, not used.
#'
#' @return If \code{raw==FALSE}, a list containing \itemize{
#'  \item \code{pterms} a matrix containing the parametric / non-functional coefficients (and, optionally, their se's)
#'  \item \code{smterms} a named list with one entry for each smooth term in the model. Each entry contains
#'     \itemize{
#'          \item \code{coef} a matrix giving the grid values over the covariates, the estimated effect (and, optionally, the se's).
#'                          The first covariate varies the fastest.
#'          \item \code{x, y, z} the unique gridpoints used to evaluate the smooth/coefficient function/coefficient surface
#'          \item \code{xlim, ylim, zlim} the extent of the x/y/z-axes
#'          \item \code{xlab, ylab, zlab} the names of the covariates for the x/y/z-axes
#'          \item \code{dim} the dimensionality of the effect
#'          \item \code{main} the label of the smooth term (a short label, same as the one used in \code{summary.pffr})
#' }}
#' If \code{ci != "none"}, the returned matrices include columns \code{lower}
#' and \code{upper}. For \code{ci = "pointwise"} they also include a \code{df}
#' column giving the per-point reference degrees of freedom of the critical
#' value (\code{Inf} for Gaussian critical values). The returned list also
#' includes \code{ci_meta} with the interval settings: \code{type},
#' \code{level}, \code{sandwich} (was the CL2 sandwich used?),
#' \code{crit_used} (\code{"satterthwaite"} or \code{"z"} for pointwise
#' intervals), and for simultaneous bands \code{n_sim}, \code{sim_seed},
#' \code{ci_ref_used} and \code{ci_ref_df}.
#'
#' @method coef pffr
#' @export
#' @importFrom mgcv PredictMat get.var
#' @seealso \code{\link{pffr}} (section \sQuote{Inference}),
#'   \code{\link{pffr_predict_ci}}, \code{\link[mgcv]{plot.gam}},
#'   \code{\link[mgcv]{predict.gam}} which this routine is based on.
#' @author Fabian Scheipl
coef.pffr <- function(
  object,
  raw = FALSE,
  se = TRUE,
  freq = FALSE,
  sandwich = NULL,
  cluster = NULL,
  seWithMean = TRUE,
  n1 = 100,
  n2 = 40,
  n3 = 20,
  ci = c("none", "pointwise", "simultaneous"),
  level = 0.95,
  n_sim = 2000,
  sim_seed = NULL,
  ...
) {
  # One coef() call notes at most once about undefined moment df, however many
  # smooth terms and parametric coefficients are affected.
  df_note_window <- pffr_begin_undefined_df()
  on.exit(pffr_end_undefined_df(df_note_window), add = TRUE)

  dots <- list(...)
  pffr_check_removed_args(dots, "coef.pffr")
  if (!missing(freq)) {
    .Deprecated(
      msg = paste0(
        "`freq` is deprecated and ignored: standard errors use the Bayesian ",
        "form of the covariance."
      )
    )
  }
  ci <- match.arg(ci)
  sandwich <- pffr_sandwich_arg(sandwich)
  # Legacy pffr_gls() fits carry a GLS-whitened covariance; no sandwich.
  if (!is.null(object$pffr$hatSigma)) {
    if (isTRUE(sandwich)) {
      warning(
        "The CL2 sandwich is not available for legacy pffr_gls() fits; ",
        "using their model-based covariance.",
        call. = FALSE
      )
    }
    sandwich <- FALSE
  }
  use_sandwich <- sandwich %||%
    !identical(pffr_canonicalize_cov(object)$fit_type, "none")

  if (
    !is.numeric(level) ||
      length(level) != 1 ||
      !is.finite(level) ||
      level <= 0 ||
      level >= 1
  ) {
    stop("'level' must be a single number in (0, 1).")
  }
  if (!is.numeric(n_sim) || length(n_sim) != 1 || n_sim < 2) {
    stop("'n_sim' must be a single integer >= 2.")
  }
  n_sim <- as.integer(n_sim)

  if (ci != "none" && !se) {
    warning("Setting se = TRUE because confidence intervals were requested.")
    se <- TRUE
  }
  if (!is.null(sim_seed) && (!is.numeric(sim_seed) || length(sim_seed) != 1)) {
    stop("'sim_seed' must be NULL or a single integer value.")
  }
  if (!is.null(sim_seed)) sim_seed <- as.integer(sim_seed)
  if (ci != "none") pffr_inform_ncv_intervals(object)

  eval_grid <- dots$eval_grid %||% NULL

  # Warn if deprecated Ktt argument is passed
  if ("Ktt" %in% names(dots)) {
    warning(
      "The 'Ktt' argument is deprecated and ignored. ",
      "Robust standard errors are the default (sandwich = TRUE in pffr()).",
      call. = FALSE
    )
  }
  if (raw) {
    return(object$coefficients)
  }
  # Prepare info structures for helper functions
  pffr_info <- list(
    yind_name = object$pffr$yind_name,
    pcre_terms = object$pffr$pcre_terms
  )
  grid_sizes <- list(n1 = n1, n2 = n2, n3 = n3)
  object_info <- list(
    coefficients = object$coefficients,
    cmX = object$cmX,
    Vp = object$Vp,
    lpi = attr(object$formula, "lpi")
  )

  getCoefs <- function(i) {
    ## Constructs a grid over the range of the covariates
    ## and returns estimated values on this grid, with
    ## by-variables set to 1.
    ## Uses extracted helper functions for modularity.
    trm <- object$smooth[[i]]
    is_pcre <- "pcre.random.effect" %in% class(trm)

    # Check for unsupported dimensions
    if (trm$dim > 3 && !is_pcre) {
      warning(
        "can't deal with smooths with more than 3 dimensions, returning NULL for ",
        shrtlbls[names(object$smooth)[i] == unlist(object$pffr$label_map)]
      )
      return(NULL)
    }

    # Generate evaluation grid and compute predictions
    d <- resolve_eval_grid_for_term(
      eval_grid = eval_grid,
      smooth_names = names(object$smooth),
      i = i
    )
    if (is.null(d)) {
      d <- coef_make_data_grid(
        trm,
        object$model,
        pffr_info,
        grid_sizes,
        is_pcre
      )
    } else {
      d <- ensure_grid_axis_attributes(
        d = d,
        trm = trm,
        is_pcre = is_pcre,
        pffr_info = pffr_info
      )
    }
    P <- coef_get_predictions(
      trm,
      d,
      object_info,
      pffr_info,
      covmat,
      se,
      seWithMean,
      is_pcre,
      ci = ci,
      level = level,
      coef_draws = coef_draws,
      t_scale = t_scale,
      crit_setup = crit_setup
    )

    # Add proper labeling
    # (label_map does not contain the smooths of the scale predictor of gaulss
    # fits, short_labels does)
    smooth_label <- names(object$smooth)[i]
    P$main <- if (smooth_label %in% names(shrtlbls)) {
      shrtlbls[smooth_label]
    } else {
      shrtlbls[smooth_label == unlist(object$pffr$label_map)]
    }

    # Fix axis labels for ff and sff terms
    which <- match(names(object$smooth)[i], object$pffr$label_map)
    if (which %in% object$pffr$where$ff) {
      which_ff <- which(object$pffr$where$ff == which)
      P$ylab <- object$pffr$yind_name
      xlab <- deparse(
        as.call(formula(paste("~", names(object$pffr$ff)[which_ff]))[[
          2
        ]])$xind
      )
      P$xlab <- if (xlab == "NULL") "xindex" else xlab
    }
    if (which %in% object$pffr$where$sff) {
      which_sff <- which(object$pffr$where$sff == which)
      P$ylab <- object$pffr$yind_name
      xlab <- deparse(
        as.call(formula(paste("~", names(object$pffr$ff)[which_sff]))[[
          2
        ]])$xind
      )
      P$xlab <- if (xlab == "NULL") "xindex" else xlab
      P$zlab <- gsub(".mat$", "", object$pffr$ff[[which_sff]]$xname)
    }

    P
  }

  # Resolve the covariance through the single pffr accessor: $Vp/$Vc/$Ve are
  # model-based, so recomputing a sandwich here never double-applies it.
  covmat <- if (se) {
    pffr_vcov(object, sandwich = use_sandwich, cluster = cluster)
  } else {
    NULL
  }

  # Pointwise critical values: Satterthwaite for the CL2 sandwich, Gaussian
  # for the model-based covariance.
  crit_setup <- if (ci == "pointwise") {
    pffr_crit_setup(object, use_sandwich, cluster = cluster)
  } else {
    NULL
  }

  coef_draws <- NULL
  t_scale <- NULL
  ci_ref_df <- NA_real_
  ci_ref_used <- NA_character_
  if (ci == "simultaneous") {
    ci_ref_used <- "normal"
    draw_df <- NULL
    if (use_sandwich) {
      ci_ref_df <- length(unique(build_cluster_id(object$pffr, cluster))) - 1
      draw_df <- ci_ref_df
      ci_ref_used <- "t"
    }
    coef_draws <- draw_coef_perturbations(
      covmat = covmat,
      n_sim = n_sim,
      sim_seed = sim_seed,
      df = draw_df
    )
    if (is.list(coef_draws)) {
      t_scale <- coef_draws$t_scale
      coef_draws <- coef_draws$draws
    }
  }

  ret <- list()
  smind <- unlist(sapply(object$smooth, function(x) {
    seq(x$first.para, x$last.para)
  }))
  ret$pterms <- cbind(value = object$coefficients[-smind])
  if (se) ret$pterms <- cbind(ret$pterms, se = sqrt(diag(covmat)[-smind]))

  if (se && ci != "none") {
    p_se <- ret$pterms[, "se"]
    p_df <- NULL
    if (ci == "pointwise") {
      # Contrasts of the parametric coefficients are unit vectors e_j (same
      # order as ret$pterms rows).
      pind <- seq_along(object$coefficients)[-smind]
      Xp_p <- matrix(0, length(pind), length(object$coefficients))
      Xp_p[cbind(seq_along(pind), pind)] <- 1
      pw <- pffr_pointwise_crit_values(crit_setup, level = level, Xp = Xp_p)
      p_crit <- pw$crit
      p_df <- pw$df
    } else if (
      length(p_se) == 0 ||
        (length(p_se) <= 1 && is.null(t_scale))
    ) {
      p_crit <- stats::qnorm((1 + level) / 2)
    } else {
      eps <- sqrt(.Machine$double.eps)
      valid <- is.finite(p_se) & (p_se > eps)
      if (!any(valid)) {
        p_crit <- 0
      } else {
        p_draws <- coef_draws[-smind, , drop = FALSE]
        max_stat <- apply(
          abs(p_draws[valid, , drop = FALSE] / p_se[valid]),
          2,
          max
        )
        if (!is.null(t_scale)) max_stat <- max_stat * t_scale
        p_crit <- as.numeric(stats::quantile(
          max_stat,
          probs = level,
          names = FALSE,
          type = 8,
          na.rm = TRUE
        ))
      }
    }
    p_half <- p_crit * p_se
    ret$pterms <- cbind(
      ret$pterms,
      lower = ret$pterms[, "value"] - p_half,
      upper = ret$pterms[, "value"] + p_half
    )
    if (!is.null(p_df)) {
      ret$pterms <- cbind(ret$pterms, df = p_df)
    }
  }

  rownames(ret$pterms) <- pffr_label_lp_coefs(object, rownames(ret$pterms))

  shrtlbls <- object$pffr$short_labels

  # An ffpc term enters the model as one smooth per FPC; its entry is the
  # implied coefficient surface (on the covariate's index times an n2-point
  # grid over the response index), at the position of its first FPC.
  ffpc_smooths <- if (length(object$pffr$ffpc)) {
    ffpc_smooth_indices(object)
  } else {
    list()
  }
  ffpc_first <- vapply(ffpc_smooths, min, integer(1))
  ffpc_t <- seq(
    min(object$pffr$yind),
    max(object$pffr$yind),
    length = n2
  )
  ret$smterms <- lapply(seq_along(object$smooth), \(i) {
    if (i %in% unlist(ffpc_smooths) && !(i %in% ffpc_first)) {
      return(NULL)
    }
    if (!(i %in% ffpc_first)) {
      return(getCoefs(i))
    }
    coef_ffpc_surface(
      object,
      which = match(i, ffpc_first),
      t = ffpc_t,
      object_info = object_info,
      covmat = covmat,
      se = se,
      ci = ci,
      level = level,
      coef_draws = coef_draws,
      t_scale = t_scale,
      crit_setup = crit_setup
    )
  })
  ffpc_rest <- setdiff(unlist(ffpc_smooths), ffpc_first)
  if (length(ffpc_rest)) ret$smterms <- ret$smterms[-ffpc_rest]
  names(ret$smterms) <- sapply(seq_along(ret$smterms), function(i) {
    ret$smterms[[i]]$main
  })
  ret$ci_meta <- list(
    type = ci,
    level = level,
    sandwich = use_sandwich,
    crit_used = if (ci == "pointwise") crit_setup$mode else NA_character_,
    n_sim = if (ci == "simultaneous") n_sim else NA_integer_,
    sim_seed = sim_seed,
    ci_ref_used = ci_ref_used,
    ci_ref_df = ci_ref_df
  )
  ret
}

#' Covariance matrix for a pffr fit
#'
#' Returns the covariance of the coefficient estimates that refund's interval
#' methods use: by default the fit's covariance, i.e. the CL2 sandwich for
#' fits with \code{sandwich = TRUE} (the default of \code{\link{pffr}}) and the
#' model-based covariance otherwise. The fit's \code{$Vp}, \code{$Vc} and
#' \code{$Ve} always hold mgcv's model-based matrices.
#'
#' @param object a fitted \code{pffr}-object
#' @param sandwich \code{NULL} (default) uses the fit's covariance;
#'   \code{TRUE} the CL2 sandwich; \code{FALSE} the model-based covariance
#'   (\code{object$Vp} for NCV fits, otherwise \code{object$Vc}).
#' @param cluster optional per-curve grouping for the CL2 sandwich, as in
#'   \code{\link{coef.pffr}}.
#' @param ... not used.
#'
#' @return A covariance matrix.
#' @export
#' @method vcov pffr
vcov.pffr <- function(object, sandwich = NULL, cluster = NULL, ...) {
  pffr_vcov(object, sandwich = pffr_sandwich_arg(sandwich), cluster = cluster)
}

#' Summary for a pffr fit
#'
#' Take a fitted \code{pffr}-object and produce summaries from it.
#' See \code{\link[mgcv]{summary.gam}()} for details. The standard errors and
#' tests are mgcv's model-based ones, which assume independent errors within
#' curves; for fits with \code{sandwich = TRUE} (the default) the printed
#' summary says so. Use \code{\link{coef.pffr}} with \code{ci = "pointwise"}
#' for CL2 intervals.
#'
#' @param object a fitted \code{pffr}-object
#' @param ... see \code{\link[mgcv]{summary.gam}()} for options.
#'
#' @return A list with summary information, see \code{\link[mgcv]{summary.gam}()}
#' @export
#' @method summary pffr
#' @importFrom mgcv summary.gam
#' @author Fabian Scheipl, adapted from \code{\link[mgcv]{summary.gam}()} by Simon Wood, Henric Nilsson
summary.pffr <- function(object, ...) {
  call <- match.call()
  call[[1]] <- mgcv::summary.gam
  ar1rho <- object$AR1.rho
  ## drop "pffr" class and replace <object> with changed value s.t. method dispatch works without glitches
  ## if we don't do this, summary.gam will call predict on the object if n>3000 & freq==TRUE
  ## and this predict-call gets dispatched to predict.pffr which dispatches back
  ## to predict.gam. Somewhere along the way an index variable get's lost and
  ## shit breaks down.
  class(object) <- class(object)[!(class(object) %in% "pffr")]
  call$object <- as.name("object")
  ret <- eval(call)

  ret$formula <- object$pffr$formula

  # Use pre-computed short labels
  shrtlbls <- object$pffr$short_labels

  if (!is.null(ret$s.table)) {
    rownames(ret$s.table) <- vapply(
      rownames(ret$s.table),
      \(x) {
        # Direct lookup in shortlabels
        if (x %in% names(shrtlbls)) {
          shrtlbls[[x]]
        } else {
          # Fallback: try partial match against labelmap for backwards compat
          idx <- pmatch(x, unlist(object$pffr$label_map))
          if (!is.na(idx)) shrtlbls[[idx]] else x
        }
      },
      character(1)
    )
  }

  # Label parametric effects of the additional linear predictors (gaulss)
  if (!is.null(ret$p.table)) {
    rownames(ret$p.table) <- pffr_label_lp_coefs(object, rownames(ret$p.table))
  }
  class(ret) <- c("summary.pffr", class(ret))
  if (!object$pffr$is_sparse) {
    ret$n <- paste(
      ret$n,
      " (",
      object$pffr$nobs,
      " x ",
      object$pffr$nyindex,
      ")",
      sep = ""
    )
  } else {
    ret$n <- paste(ret$n, " (in ", object$pffr$nobs, " curves)", sep = "")
  }
  ret$sandwich <- normalize_sandwich_type(object$pffr$sandwich) != "none"
  if (!is.null(ar1rho)) {
    ret$AR1.rho <- ar1rho
  }
  return(ret)
}

#' Print method for summary of a pffr fit
#'
#' Pretty printing for a \code{summary.pffr}-object.
#' See \code{\link[mgcv]{print.summary.gam}()} for details.
#'
#' @param x a fitted \code{pffr}-object
#' @param digits controls number of digits printed in output.
#' @param signif.stars Should significance stars be printed alongside output?
#' @param ... not used
#'
#' @return A \code{\link{summary.pffr}} object
#' @method print summary.pffr
#' @importFrom stats printCoefmat
#' @export
#' @author Fabian Scheipl, adapted from \code{\link[mgcv]{print.summary.gam}()} by Simon Wood, Henric Nilsson
print.summary.pffr <- function(
  x,
  digits = max(3, getOption("digits") - 3),
  signif.stars = getOption("show.signif.stars"),
  ...
) {
  # mostly identical to print.summary.gam
  print(x$family)
  cat("Formula:\n")
  print(x$formula)
  if (length(x$p.coeff) > 0) {
    cat("\nConstant coefficients:\n")
    printCoefmat(
      x$p.table,
      digits = digits,
      signif.stars = signif.stars,
      na.print = "NA",
      ...
    )
  }
  cat("\n")
  if (!is.null(x$AR1.rho) && is.finite(x$AR1.rho) && abs(x$AR1.rho) > 0) {
    cat(
      "AR(1) residual correlation (rho):",
      formatC(x$AR1.rho, digits = digits, format = "fg"),
      "\n\n"
    )
  }
  if (x$m > 0) {
    cat("Smooth terms & functional coefficients:\n")
    printCoefmat(
      x$s.table,
      digits = digits,
      signif.stars = signif.stars,
      has.Pvalue = TRUE,
      na.print = "NA",
      cs.ind = 1,
      ...
    )
  }
  cat("\nR-sq.(adj) = ", formatC(x$r.sq, digits = 3, width = 5))
  if (length(x$dev.expl) > 0)
    cat(
      "   Deviance explained = ",
      formatC(x$dev.expl * 100, digits = 3, width = 4),
      "%\n",
      sep = ""
    )

  if (!is.null(x$method) && !(x$method %in% c("PQL", "lme.ML", "lme.REML")))
    cat(x$method, " score = ", formatC(x$sp.criterion, digits = 5), sep = "")

  cat(
    "  Scale est. = ",
    formatC(x$scale, digits = 5, width = 8, flag = "-"),
    "  n = ",
    x$n,
    "\n",
    sep = ""
  )
  if (isTRUE(x$sandwich)) {
    cat(
      "Standard errors and tests above are model-based, which is invalid ",
      "under within-curve dependence.\nUse coef(<fit>, ci = \"pointwise\") ",
      "for CL2 intervals with Satterthwaite critical values.\n",
      sep = ""
    )
  }
  invisible(x)
}

#' QQ plots for pffr model residuals
#'
#' This is simply a wrapper for \code{\link[mgcv]{qq.gam}()}.
#'
#' @param object a fitted \code{\link{pffr}}-object
#' @inheritParams mgcv::qq.gam
#' @return None, called for its side effect of producing QQ plots.
#' @importFrom mgcv qq.gam
#' @export
pffr_qq <- function(
  object,
  rep = 0,
  level = 0.9,
  s.rep = 10,
  type = c("deviance", "pearson", "response"),
  pch = ".",
  rl.col = 2,
  rep.col = "gray80",
  ...
) {
  if (!inherits(object, "pffr")) stop("`object' is not of class \"pffr\"")
  call <- match.call()
  # drop pffr-class so only gam-methods are used on object
  class(object) <- class(object)[-1]
  call$object <- object
  call[[1]] <- mgcv::qq.gam
  eval(call)
}


#' QQ plots for pffr model residuals (deprecated)
#'
#' @description
#' **Deprecated**
#'
#' `qq.pffr()` was renamed to [pffr_qq()] for consistency with the
#' package naming conventions.
#'
#' @inheritParams pffr_qq
#' @return None, called for its side effect of producing QQ plots.
#' @export
#' @keywords internal
qq.pffr <- function(
  object,
  rep = 0,
  level = 0.9,
  s.rep = 10,
  type = c("deviance", "pearson", "response"),
  pch = ".",
  rl.col = 2,
  rep.col = "gray80",
  ...
) {
  .Deprecated("pffr_qq")
  pffr_qq(
    object = object,
    rep = rep,
    level = level,
    s.rep = s.rep,
    type = type,
    pch = pch,
    rl.col = rl.col,
    rep.col = rep.col,
    ...
  )
}

#' Some diagnostics for a fitted pffr model
#'
#' This is simply a wrapper for \code{\link[mgcv]{gam.check}()}.
#'
#' @param b a fitted \code{\link{pffr}}-object
#' @inheritParams mgcv::gam.check
#' @param rep passed to \code{\link[mgcv]{qq.gam}} when \code{old.style} is \code{FALSE}.
#' @param level passed to \code{\link[mgcv]{qq.gam}} when \code{old.style} is \code{FALSE}.
#' @param rl.col passed to \code{\link[mgcv]{qq.gam}} when \code{old.style} is \code{FALSE}.
#' @param rep.col passed to \code{\link[mgcv]{qq.gam}} when \code{old.style} is \code{FALSE}.
#' @return None, called for its side effect of producing diagnostic plots and
#'   printing basis dimension checks.
#' @export
pffr_check <- function(
  b,
  old.style = FALSE,
  type = c("deviance", "pearson", "response"),
  k.sample = 5000,
  k.rep = 200,
  rep = 0,
  level = 0.9,
  rl.col = 2,
  rep.col = "gray80",
  ...
) {
  if (!inherits(b, "pffr")) stop("`object' is not of class \"pffr\"")
  call <- match.call()
  # drop pffr-class so only gam-methods are used on b
  class(b) <- class(b)[-1]
  call$b <- b
  call[[1]] <- mgcv::gam.check
  eval(call)
}


#' Some diagnostics for a fitted pffr model (deprecated)
#'
#' @description
#' **Deprecated**
#'
#' `pffr.check()` was renamed to [pffr_check()] for consistency with the
#' package naming conventions.
#'
#' @inheritParams pffr_check
#' @return None, called for its side effect of producing diagnostic plots.
#' @export
#' @keywords internal
pffr.check <- function(
  b,
  old.style = FALSE,
  type = c("deviance", "pearson", "response"),
  k.sample = 5000,
  k.rep = 200,
  rep = 0,
  level = 0.9,
  rl.col = 2,
  rep.col = "gray80",
  ...
) {
  .Deprecated("pffr_check")
  pffr_check(
    b = b,
    old.style = old.style,
    type = type,
    k.sample = k.sample,
    k.rep = k.rep,
    rep = rep,
    level = level,
    rl.col = rl.col,
    rep.col = rep.col,
    ...
  )
}
