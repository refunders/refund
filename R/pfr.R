#' Penalized Functional Regression
#'
#' Implements various approaches to penalized scalar-on-function regression.
#' These techniques include
#' Penalized Functional Regression (Goldsmith et al., 2011),
#' Longitudinal Penalized Functional Regression (Goldsmith, et al., 2012),
#' Functional Principal Component Regression (Reiss and Ogden, 2007),
#' Partially Empirical Eigenvectors for Regression (Randolph et al., 2012),
#' Functional Generalized Additive Models (McLean et al., 2013),
#' and
#' Variable-Domain Functional Regression (Gellar et al., 2014).
#' This function is a wrapper for mgcv's \code{\link[mgcv]{gam}} and its siblings
#' to fit models with a scalar (but not necessarily continuous) response.
#'
#' @param formula a formula that could contain any of the following special terms:
#'   \code{\link{lf}()}, \code{\link{af}()}, \code{\link{lf.vd}()},
#'   \code{\link{peer}()},  \code{\link{fpc}()},
#'   or \code{\link{re}()}; also \code{mgcv}'s \code{\link[mgcv]{s}()},
#'   \code{\link[mgcv]{te}()}, or \code{\link[mgcv]{t2}()}.
#' @param fitter the name of the function used to estimate the model. Defaults
#'   to \code{\link[mgcv]{gam}} for up to 1e5 observations and to
#'   \code{\link[mgcv]{bam}} for more. "gamm" (see \code{\link[mgcv]{gamm}})
#'   and "gamm4" (see \code{\link[gamm4]{gamm4}}, needs package \code{gamm4}) are valid
#'   options as well.
#' @param method The smoothing parameter estimation method. Default is
#'   \code{"REML"}. For options, see \code{\link[mgcv]{gam}}.
#' @param ... additional arguments that are valid for \code{\link[mgcv]{gam}} or
#'   \code{\link[mgcv]{bam}}. These include \code{data} and \code{family} to specify
#'   the input data and outcome family, as well as many options to control the
#'   estimation.
#'
#' @section Model:
#' For a scalar response \eqn{y_i} with link function \eqn{g}, the model is
#' \deqn{g\{E(y_i)\} = \alpha + \sum_k f_k(z_{ik}) + \sum_l \int X_{il}(t)
#' \beta_l(t)\,dt + \dots}{g(E(y_i)) = alpha + sum_k f_k(z_ik) + sum_l int
#' X_il(t) beta_l(t) dt + ...}
#' with linear or smooth effects \eqn{f_k} of scalar covariates and
#' functional terms:
#' \itemize{
#' \item \code{lf(X)}, \code{fpc(X)}, \code{peer(X)}: \eqn{\int X_i(t)
#' \beta(t)\,dt}{int X_i(t) beta(t) dt}, with different bases and penalties for
#' \eqn{\beta}{beta},
#' \item \code{af(X)}: \eqn{\int F\{X_i(t), t\}\,dt}{int F(X_i(t), t) dt},
#' \item \code{lf.vd(X)}: \eqn{T_i^{-1} \int_0^{T_i} X_i(t) \beta(t, T_i)
#' \,dt}{(1/T_i) int_0^T_i X_i(t) beta(t, T_i) dt},
#' \item \code{re(g)}: random intercepts for the levels of \code{g}.
#' }
#' Integrals are replaced by weighted sums over the grid points (see argument
#' \code{integration} of the terms). The unknown functions are represented by
#' basis expansions with coefficients \eqn{\theta}{theta} that minimize
#' \deqn{D(\theta)/\phi + \sum_m \lambda_m \theta^\top S_m \theta,}{D(theta) /
#' phi + sum_m lambda_m theta' S_m theta,}
#' where \eqn{D} is the deviance (the residual sum of squares for Gaussian
#' responses), \eqn{\phi}{phi} the scale parameter, and the penalties
#' \eqn{\theta^\top S_m \theta}{theta' S_m theta} measure the roughness of the
#' functions. The smoothing parameters \eqn{\lambda_m}{lambda_m} are estimated
#' by \code{method}. Estimated coefficient functions, see
#' \code{\link{coef.pfr}}, and by default also predictions, see
#' \code{\link{predict.pfr}}, are on the scale of the linear predictor;
#' \code{fitted()} returns values on the scale of the response. See
#' \code{vignette("scalar-on-function", package = "refund")}.
#' @section Warning:
#'   Binomial responses should be specified as a numeric vector rather than as a
#'   matrix or a factor.
#' @return
#'   A fitted pfr-object, which is a \code{\link[mgcv]{gam}}-object with some
#'   additional information in a \code{$pfr}-element. If fitter is \code{"gamm"}
#'   or \code{"gamm4"}, only the \code{$gam} part of the returned list is
#'   modified in this way.
#'
#' @references
#' Goldsmith, J., Bobb, J., Crainiceanu, C., Caffo, B., and Reich, D. (2011).
#' Penalized functional regression. \emph{Journal of Computational and Graphical
#' Statistics}, 20(4), 830-851.
#'
#' Goldsmith, J., Crainiceanu, C., Caffo, B., and Reich, D. (2012). Longitudinal
#' penalized functional regression for cognitive outcomes on neuronal tract
#' measurements. \emph{Journal of the Royal Statistical Society: Series C},
#' 61(3), 453-469.
#'
#' Reiss, P. T., and Ogden, R. T. (2007). Functional principal component
#' regression and functional partial least squares. \emph{Journal of the
#' American Statistical Association}, 102, 984-996.
#'
#' Randolph, T. W., Harezlak, J, and Feng, Z. (2012). Structured penalties for
#' functional linear models - partially empirical eigenvectors for regression.
#' \emph{Electronic Journal of Statistics}, 6, 323-353.
#'
#' McLean, M. W., Hooker, G., Staicu, A.-M., Scheipl, F., and
#' Ruppert, D. (2014). Functional generalized additive models. \emph{Journal of
#' Computational and Graphical Statistics}, \bold{23 (1)}, pp. 249-269.
#'
#' Gellar, J. E., Colantuoni, E., Needham, D. M., and Crainiceanu, C. M. (2014).
#' Variable-Domain Functional Regression for Modeling ICU Data. Journal of the
#' American Statistical Association, 109(508): 1425-1439.
#'
#' @author Jonathan Gellar \email{JGellar@@mathematica-mpr.com}, Mathew W. McLean,
#' Jeff Goldsmith, and Fabian Scheipl
#' @seealso \code{\link{af}}, \code{\link{lf}}, \code{\link{lf.vd}},
#'   \code{\link{fpc}}, \code{\link{peer}}, \code{\link{re}}.
#' @importFrom mgcv gam gam.fit3 bam s te t2
#' @importFrom stats terms.formula
#' @importFrom methods is
#' @export
#'
#' @examples
#' # See lf(), lf.vd(), af(), fpc(), and peer() for additional examples
#'
#' data(DTI)
#' DTI1 <- DTI[DTI$visit==1 & complete.cases(DTI),]
#' par(mfrow=c(1,2))
#'
#' # Fit model with linear functional term for CCA
#' fit.lf <- pfr(pasat ~ lf(cca, k=30, bs="ps"), data=DTI1)
#' plot(fit.lf, ylab=expression(paste(beta(t))), xlab="t")
#' \dontrun{
#' # Alternative way to plot
#' bhat.lf <- coef(fit.lf, n=101)
#' bhat.lf$upper <- bhat.lf$value + 1.96*bhat.lf$se
#' bhat.lf$lower <- bhat.lf$value - 1.96*bhat.lf$se
#' matplot(bhat.lf$cca.argvals, bhat.lf[,c("value", "upper", "lower")],
#'         type="l", lty=c(1,2,2), col=1,
#'         ylab=expression(paste(beta(t))), xlab="t")
#'
#' # Fit model with additive functional term for CCA, using tensor product basis
#' fit.af <- pfr(pasat ~ af(cca, Qtransform=TRUE, k=c(7,7)), data=DTI1)
#' plot(fit.af, scheme=2, xlab="t", ylab="cca(t)", main="Tensor Product")
#' plot(fit.af, scheme=2, Qtransform=TRUE,
#'      xlab="t", ylab="cca(t)", main="Tensor Product")
#'
#' # Change basistype to thin-plate regression splines
#' fit.af.s <- pfr(pasat ~ af(cca, basistype="s", Qtransform=TRUE, k=50),
#'                 data=DTI1)
#' plot(fit.af.s, scheme=2, xlab="t", ylab="cca(t)", main="TPRS", rug=FALSE)
#' plot(fit.af.s, scheme=2, Qtransform=TRUE,
#'      xlab="t", ylab="cca(t)", main="TPRS", rug=FALSE)
#'
#' # Visualize bivariate function at various values of x
#' par(mfrow=c(2,2))
#' vis.pfr(fit.af, xval=.2)
#' vis.pfr(fit.af, xval=.4)
#' vis.pfr(fit.af, xval=.6)
#' vis.pfr(fit.af, xval=.8)
#'
#' # Include random intercept for subject
#' DTI.re <- DTI[complete.cases(DTI$cca),]
#' DTI.re$ID <- factor(DTI.re$ID)
#' fit.re <- pfr(pasat ~ lf(cca, k=30) + re(ID), data=DTI.re)
#' coef.re <- coef(fit.re)
#' par(mfrow=c(1,2))
#' plot(fit.re)
#'
#' # FPCR_R Model
#' fit.fpc <- pfr(pasat ~ fpc(cca), data=DTI.re)
#' plot(fit.fpc)
#'
#' # PEER Model with second order difference penalty
#' DTI.use <- DTI[DTI$case==1,]
#' DTI.use <- DTI.use[complete.cases(DTI.use$cca),]
#' fit.peer <- pfr(pasat ~ peer(cca, argvals=seq(0,1,length=93),
#'                              integration="riemann", pentype="D"), data=DTI.use)
#' plot(fit.peer)
#' }

pfr <- function(formula = NULL, fitter = NA, method = "REML", ...) {
  if (!is(formula, "formula")) {
    warning(paste0(
      "The interface for pfr() has changed to using a formula ",
      "argument, with linear functional terms specified by lf(). ",
      "See ?pfr for details. The old interface will be deprecated ",
      "in the next refund release."
    ))
    # Call pfr_old()
    call <- sys.call()
    call[[1]] <- as.symbol("pfr_old")
    fit <- eval(call)
    return(fit)
  }

  if (identical(as.character(fitter), "gamm4")) {
    check_suggested("gamm4", "fitter = \"gamm4\"")
    gamm4 <- gamm4::gamm4 # looked up by name below
  }
  dots <- eval_fitter_args(
    as.list(match.call(expand.dots = FALSE)$...),
    parent.frame()
  )
  if (length(dots)) {
    validDots <- if (!is.na(fitter) && fitter == "gamm4") {
      c(names(formals(gamm4)), names(formals(lme4::lmer)))
    } else {
      c(names(formals(gam)), names(formals(gam.fit3)))
    }
    notUsed <- setdiff(names(dots), c(validDots, ""))
    if (length(notUsed))
      warning(
        "Arguments <",
        paste(notUsed, collapse = ", "),
        "> supplied but not used."
      )
  }

  # Set up terms
  tf <- terms.formula(
    formula,
    specials = c("s", "te", "t2", "lf", "af", "lf.vd", "re", "peer", "fpc")
  )
  trmstrings <- attr(tf, "term.labels")
  terms <- sapply(
    trmstrings,
    function(trm) as.call(parse(text = trm))[[1]],
    simplify = FALSE
  )
  frmlenv <- environment(formula)
  specials <- attr(tf, "specials")
  where.af <- specials$af - 1
  where.lf <- specials$lf - 1
  where.pr <- specials$peer - 1
  where.fp <- specials$fpc - 1
  where.s <- specials$s - 1
  where.te <- specials$te - 1
  where.t2 <- specials$t2 - 1
  where.re <- specials$re - 1
  where.lf.vd <- specials$lf.vd - 1
  where.all <- c(
    where.af,
    where.lf,
    where.s,
    where.te,
    where.t2,
    where.re,
    where.lf.vd,
    where.pr,
    where.fp
  )

  if (length(trmstrings)) {
    where.par <- which(!(1:length(trmstrings) %in% where.all))
  } else where.par <- numeric(0)

  # Set up new formula and response
  responsename <- attr(tf, "variables")[2][[1]]
  newfrml <- paste(responsename, "~", sep = "")
  evalenv <- make_var_env(dots[["data"]], frmlenv)
  where.mgcv <- c(where.par, where.s, where.te, where.t2)
  fitenv <- make_fit_env(terms[where.mgcv], evalenv)
  newfrmlenv <- new.env(parent = fitenv)
  nobs <- length(eval(responsename, envir = evalenv))

  if (missing(fitter) || is.na(fitter)) {
    fitter <- ifelse(nobs > 1e+05, "bam", "gam")
  }

  fitter <- as.symbol(fitter)
  if (as.character(fitter) == "bam" && !("chunk.size" %in% names(dots))) {
    dots$chunk.size <- max(nobs / 5, 10000)
  }
  if (as.character(fitter) == "gamm4") stopifnot(length(where.te) < 1)

  assign(
    x = deparse(responsename),
    value = as.vector(t(eval(responsename, envir = evalenv))),
    envir = newfrmlenv
  )

  newtrmstrings <- attr(tf, "term.labels")
  if (!attr(tf, "intercept")) {
    newfrml <- paste(newfrml, "0 +", sep = "")
  }

  # Process refund-type terms
  where.refund <- c(
    where.af,
    where.lf,
    where.lf.vd,
    where.pr,
    where.fp,
    where.re
  )
  if (length(where.refund)) {
    fterms <- lapply(terms[where.refund], function(x) {
      eval(x, envir = evalenv)
    })
    newtrmstrings[where.refund] <- sapply(fterms, function(x) {
      safeDeparse(x$call)
    })
    assign_term_data(fterms, newfrmlenv)
    fterms <- lapply(fterms, function(x) x[names(x) != "data"])
  } else fterms <- NULL

  # Process mgcv-type terms
  assign_covariates(terms[where.mgcv], evalenv, nobs, newfrmlenv)

  # Finalize call to fitter
  newfrml <- formula(paste(newfrml, paste(newtrmstrings, collapse = "+")))
  environment(newfrml) <- newfrmlenv
  pfrdata <- list2df(as.list(newfrmlenv, all.names = TRUE))
  datameans <- sapply(
    as.list(newfrmlenv, all.names = TRUE),
    function(x) {
      if (is.numeric(x) | is.logical(x)) {
        mean(x)
      } else if (is.factor(x)) {
        names(which.max(table(x)))
      } else NA
    },
    simplify = FALSE
  )
  newcall <- as.call(c(
    list(fitter, formula = newfrml, data = quote(pfrdata), method = method),
    dots[!(names(dots) %in% c("data", "bs.int", "bs.yindex"))]
  ))

  # Evaluate call
  callenv <- new.env(parent = fitenv)
  callenv$bam <- bam # called by gam() if discrete = TRUE
  callenv[[as.character(fitter)]] <- get(
    as.character(fitter),
    mode = "function"
  )
  callenv$pfrdata <- if (as.character(fitter) %in% c("gamm4", "gamm")) {
    add_unused_variables(pfrdata, dots[["data"]])
  } else pfrdata
  res <- eval(newcall, callenv)

  # Post-process fit
  res.smooth <- if (as.character(fitter) %in% c("gamm4", "gamm")) {
    res$gam$smooth
  } else res$smooth
  check_empty_smooths(res.smooth)
  names(res.smooth) <- sapply(res.smooth, function(x) x$label)

  if (as.character(fitter) %in% c("gamm4", "gamm")) {
    res$gam$smooth <- res.smooth
  } else {
    res$smooth <- res.smooth
  }

  termtype <- rep("par", length(terms))
  for (i in 1:length(specials))
    termtype[specials[[i]] - 1] <- names(specials)[i]

  ret <- list(
    formula = formula,
    #termmap = trmmap, labelmap = labelmap,
    responsename = responsename,
    nobs = nobs,
    termnames = names(terms),
    termtype = termtype,
    datameans = datameans,
    ft = fterms
  )
  if (as.character(fitter) %in% c("gamm4", "gamm")) {
    res$gam$pfr <- ret
    class(res$gam) <- c("pfr", class(res$gam))
  } else {
    res$pfr <- ret
    class(res) <- c("pfr", class(res))
  }

  return(res)
}

# Assign the data of the refund-type terms of pfr() and fgam() to `env`. Terms
# for the same covariate use the same names for their data, e.g. "A.tmat" and
# "L.A" for lf(A) and af(A). They can only share a variable if they need the
# same values.
assign_term_data <- function(fterms, env) {
  for (i in seq_along(fterms)) {
    x <- fterms[[i]]
    for (nm in names(x$data)) {
      if (
        exists(nm, envir = env, inherits = FALSE) &&
          !isTRUE(all.equal(c(get(nm, envir = env)), c(x$data[[nm]])))
      ) {
        stop(
          "Term ",
          names(fterms)[i],
          " and an earlier term use different data under the same name '",
          nm,
          "'. Terms for the same functional covariate must use the same ",
          "argvals, and e.g. lf() and af() terms cannot be combined for the ",
          "same covariate. Use a differently named copy of the covariate ",
          "in one of the terms.",
          call. = FALSE
        )
      }
      assign(x = nm, value = x$data[[nm]], envir = env)
    }
  }
}

# mgcv removes the parts of a smooth that earlier smooths of the same variables
# can represent as well for the given data, see ?mgcv::gam.side; since mgcv 1.9-2
# only if the penalties do not identify them either. If nothing is left,
# summary(), plot() and predict() fail with "subscript out of bounds" for the
# fitted model.
check_empty_smooths <- function(smooths) {
  for (i in seq_along(smooths)) {
    if (smooths[[i]]$last.para < smooths[[i]]$first.para) {
      stop(
        "Smooth term number ",
        i,
        ", ",
        smooths[[i]]$label,
        ", has no coefficients: earlier terms for the same covariate(s) can ",
        "represent all of its contributions to the predictor. Remove one of these terms.",
        call. = FALSE
      )
    }
  }
}
