#' Construct an FLM regression term
#'
#' Defines a term \eqn{\int_{T}\beta(t)X_i(t)dt} for inclusion in an \code{mgcv::gam}-formula (or
#' \code{\link[mgcv]{bam}} or \code{\link[mgcv]{gamm}} or \code{gamm4:::gamm}) as constructed by
#' \code{\link{pfr}}, where \eqn{\beta(t)} is an unknown coefficient
#' function and \eqn{X_i(t)} is a functional predictor on the closed interval
#' \eqn{T}. See
#' \code{\link[mgcv]{smooth.terms}} for a list of basis and penalty options; the
#' default is thin-plate regression splines, as this is the default option
#' for \code{\link[mgcv]{s}}.
#'
#' @section Model:
#' The term contributes
#' \deqn{\int_T X_i(t)\beta(t)\,dt \approx \sum_{j=1}^J l_{ij} X_i(t_{ij})
#' \beta(t_{ij})}{int_T X_i(t) beta(t) dt ~ sum_j l_ij X_i(t_ij) beta(t_ij)}
#' to the linear predictor, with quadrature weights \eqn{l_{ij}}{l_ij} given by
#' \code{integration} or \code{L}. It is set up as the linear functional term
#' \code{s(T, by = LX)} of \pkg{mgcv}, where the matrices \code{T} and \code{LX}
#' contain \eqn{t_{ij}}{t_ij} and \eqn{l_{ij} X_i(t_{ij})}{l_ij X_i(t_ij)}. With
#' the default basis, the penalty is \eqn{\lambda \int \beta''(t)^2\,dt}{lambda
#' int beta''(t)^2 dt}, so that strong penalization leads to a linear
#' \eqn{\beta(t)}{beta(t)}, not to \eqn{\beta(t) = 0}{beta(t) = 0}. There is no
#' sum-to-zero constraint on \eqn{\beta}{beta}. \code{\link{coef.pfr}} returns
#' \eqn{\hat\beta(t)}{the estimated beta(t)} itself (without the weights), i.e.
#' the change of the linear predictor per unit of \eqn{X} and unit of \eqn{t}.
#' @param X functional predictors, typically expressed as an \code{N} by \code{J} matrix,
#'   where \code{N} is the number of rows and \code{J} is the number of
#'   evaluation points. Curves with missing values (\code{NA}) are dropped from
#'   the fit unless they are completed first, e.g. by \code{presmooth =
#'   "fpca.sc"}. Alternatively, can be an object of class
#'   \code{"fd"}; see \code{\link[fda]{fd}}.
#' @param argvals indices of evaluation of \code{X}, i.e. \eqn{(t_{i1},.,t_{iJ})} for
#'   subject \eqn{i}. May be entered as either a length-\code{J} vector, or as
#'   an \code{N} by \code{J} matrix. Indices may be unequally spaced. Entering
#'   as a matrix allows for different observations times for each subject. If
#'   \code{NULL}, defaults to an equally-spaced grid between 0 or 1 (or within
#'   \code{X$basis$rangeval} if \code{X} is a \code{fd} object: with one point
#'   for each name in \code{X$fdnames[[1]]}, or 401 points without such names.)
#' @param xind same as argvals. It will not be supported in the next version of refund.
#' @param integration Numerical integration method. The default \code{"simpson"}
#'   uses composite Simpson weights on equally spaced grids, with the 3/8 rule
#'   on the last three intervals for even grid sizes of at least four.
#'   If any curve has a grid that is not equally spaced, the trapezoidal rule is
#'   used instead, with a message.
#'   The deprecated \code{"simpson_legacy"} reproduces the weights used through
#'   refund 0.1-40. A supplied \code{L} overrides the integration rule.
#' @param L an optional \code{N} by \code{ncol(argvals)} matrix giving the weights for the numerical
#'   integration over \code{t}. If present, overrides \code{integration}.
#' @param presmooth string indicating the method to be used for preprocessing functional predictor prior
#'   to fitting. Options are \code{fpca.sc}, \code{fpca.face}, \code{fpca.ssvd}, \code{fpca.bspline}, and
#'   \code{fpca.interpolate}. Defaults to \code{NULL} indicating no preprocessing. See
#'   \code{\link{create.prep.func}}.
#' @param presmooth.opts list including options passed to preprocessing method
#'   \code{\link{create.prep.func}}.
#' @param ... optional arguments for basis and penalization to be passed to
#'   \code{mgcv::s}. These could include, for example,
#'   \code{"bs"}, \code{"k"}, \code{"m"}, etc. See \code{\link[mgcv]{s}} for details.
#'   With \code{fx = TRUE}, the term is not penalized, i.e. it is estimated by
#'   (weighted) least squares, and has as many effective degrees of freedom as
#'   coefficients.
#'
#' @return a list with the following entries
#'   \item{\code{call}}{a \code{call} to \code{te} (or \code{s}, \code{t2}) using the appropriately
#'     constructed covariate and weight matrices}
#'   \item{\code{argvals}}{the \code{argvals} argument supplied to \code{lf}}
#'   \item{\code{L}}{the  matrix of weights used for the integration}
#'   \item{\code{xindname}}{the name used for the functional predictor variable in the \code{formula}
#'     used by \code{mgcv}}
#'   \item{\code{tindname}}{the name used for \code{argvals} variable in the \code{formula} used by \code{mgcv}}
#'   \item{\code{LXname}}{the name used for the \code{L} variable in the \code{formula} used by \code{mgcv}}
#'   \item{\code{presmooth}}{the \code{presmooth} argument supplied to \code{lf}}
#'   \item{\code{prep.func}}{a function that preprocesses data based on the preprocessing method specified in \code{presmooth}. See
#'     \code{\link{create.prep.func}}}
#' @author Mathew W. McLean \email{mathew.w.mclean@@gmail.com}, Fabian Scheipl,
#'   and Jonathan Gellar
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
#' @examples
#' data(DTI)
#' DTI1 <- DTI[DTI$visit==1 & complete.cases(DTI),]
#'
#' # We can apply various preprocessing options to the DTI data
#' fit1 <- pfr(pasat ~ lf(cca, k=30), data=DTI1)
#' fit2 <- pfr(pasat ~ lf(cca, k=30, presmooth="fpca.sc",
#'                        presmooth.opts=list(nbasis=8, pve=.975)), data=DTI1)
#' fit3 <- pfr(pasat ~ lf(cca, k=30, presmooth="fpca.face",
#'                        presmooth.opts=list(m=3, npc=9)), data=DTI1)
#' fit4 <- pfr(pasat ~ lf(cca, k=30, presmooth="fpca.ssvd"), data=DTI1)
#' fit5 <- pfr(pasat ~ lf(cca, k=30, presmooth="bspline",
#'                        presmooth.opts=list(nbasis=8)), data=DTI1)
#' fit6 <- pfr(pasat ~ lf(cca, k=30, presmooth="interpolate"), data=DTI1)
#'
#' # All models should result in similar fits
#' fits <- as.data.frame(lapply(1:6, function(i)
#'   get(paste0("fit",i))$fitted.values))
#' names(fits) <- c("none", "fpca.sc", "fpca.face", "fpca.ssvd", "bspline", "interpolate")
#' pairs(fits)
#'
#' @seealso \code{\link{pfr}}, \code{\link{af}}, mgcv's \code{\link[mgcv]{smooth.terms}}
#'  and \code{\link[mgcv]{linear.functional.terms}}; \code{\link{pfr}} for additional examples
#' @importFrom methods is
#' @export lf

lf <- function(
  X,
  argvals = NULL,
  xind = NULL,
  integration = c("simpson", "trapezoidal", "riemann", "simpson_legacy"),
  L = NULL,
  presmooth = NULL,
  presmooth.opts = NULL,
  ...
) {
  # Catch if lf_old syntax is used
  dots <- list(...)
  dots.unmatched <- names(dots)[!(names(dots) %in% names(formals(s)))]
  if (any(dots.unmatched %in% names(formals(lf_old))) | is.logical(presmooth)) {
    warning(paste0(
      "The interface for lf() has changed, see ?lf for details. ",
      "This interface will not be supported in the next ",
      "refund release."
    ))
    # Call lf_old()
    call <- sys.call()
    call[[1]] <- as.symbol("lf_old")
    ret <- eval(call, envir = parent.frame())
    return(ret)
  }

  if (!is.null(xind)) {
    cat(
      "Argument xind is placed by argvals. xind will not be supported in the next
        version of refund."
    )
    argvals = xind
  }

  # Get the covariate's name before X is modified below
  xname <- deparse1(substitute(X))

  if (is(X, "fd")) {
    # If X is an fd object, turn it back into a (possibly pre-smoothed) matrix
    if (is.null(argvals)) argvals <- fd_argvals(X)
    X <- eval_fd_curves(X, argvals)
  } else if (is.null(argvals)) argvals <- seq(0, 1, l = ncol(X))
  xind = argvals

  n = nrow(X)
  nt = ncol(X)
  integration <- match_pfr_integration(integration)

  tindname <- paste0(xname, ".tmat")
  LXname <- paste0("L.", xname)
  basistype = "s"

  if (is.null(dim(xind))) {
    xind <- t(xind)
    stopifnot(ncol(xind) == nt)
    if (nrow(xind) == 1) {
      xind <- matrix(as.vector(xind), nrow = n, ncol = nt, byrow = T)
    }
    stopifnot(nrow(xind) == n)
  }

  if (!is.null(presmooth)) {
    # create and execute preprocessing function
    prep.func = create.prep.func(
      X = X,
      argvals = xind[1, ],
      method = presmooth,
      options = presmooth.opts
    )
    X <- prep.func(newX = X)
  }

  if (!is.null(L)) {
    stopifnot(nrow(L) == n, ncol(L) == nt)
  } else {
    integration <- irregular_grid_rule(
      integration,
      is_irregular_grid(xind),
      xname
    )
    L <- compute_integration_weights(xind, integration)
  }
  LX <- L * X
  data <- list(xind, LX)
  names(data) <- c(tindname, LXname)
  splinefun <- as.symbol(basistype)
  call <- as.call(c(
    list(
      splinefun,
      x = as.symbol(substitute(tindname)),
      by = as.symbol(substitute(LXname))
    ),
    dots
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
  if (!is.null(presmooth)) {
    res$prep.func <- prep.func
  }
  return(res)
}

# Preserve previously unambiguous abbreviations such as "s" and "simp".
match_pfr_integration <- function(integration) {
  choices <- c("simpson", "trapezoidal", "riemann")
  if (identical(integration, c(choices, "simpson_legacy"))) return("simpson")
  if (identical(integration, "simpson_legacy")) return(integration)
  match.arg(integration, choices)
}
