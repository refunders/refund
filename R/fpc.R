#' Construct a FPC regression term
#'
#' Constructs a functional principal component regression (Reiss and Ogden,
#' 2007, 2010) term for inclusion in an \code{mgcv::gam}-formula (or
#' \code{\link[mgcv]{bam}} or \code{\link[mgcv]{gamm}} or \code{gamm4:::gamm}) as
#' constructed by \code{\link{pfr}}. Currently only one-dimensional functions
#' are allowed.
#'
#' @param X functional predictors, typically expressed as an \code{N} by \code{J} matrix,
#'   where \code{N} is the number of rows and \code{J} is the number of
#'   evaluation points. Curves with missing values (\code{NA}) are not used:
#'   they are left out of the principal components decomposition and of the
#'   model fit. Alternatively, can be an object of class
#'   \code{"fd"}; see \code{\link[fda]{fd}}.
#' @param argvals indices of evaluation of \code{X}, i.e. \eqn{(t_{i1},.,t_{iJ})} for
#'   subject \eqn{i}. May be entered as either a length-\code{J} vector, or as
#'   an \code{N} by \code{J} matrix. Indices may be unequally spaced. Entering
#'   as a matrix allows for different observations times for each subject. If
#'   \code{NULL}, defaults to an equally-spaced grid between 0 or 1 (or within
#'   \code{X$basis$rangeval} if \code{X} is a \code{fd} object: with one point
#'   for each name in \code{X$fdnames[[1]]}, or 401 points without such names.)
#' @param method the method used for finding principal components. The default
#'   is an unconstrained SVD of the \eqn{XB} matrix. Alternatives include
#'   constrained (functional) principal components approaches
#' @param ncomp number of principal components. if \code{NULL}, chosen by \code{pve}
#' @param pve proportion of variance explained, used to choose the number of
#'   principal components if \code{ncomp} is \code{NULL}: the smallest number of
#'   components that explain more than this proportion of the variance of
#'   \eqn{XB} around its mean. For \code{method = "fpca.sc"} and
#'   \code{"fpca.face"} it refers to the variance of the smoothed curves. For
#'   \code{method = "fpca.ssvd"}, \code{pve = NULL} selects the number of
#'   components by the thresholding rule of \code{\link{fpca.ssvd}} instead. See
#'   Details.
#' @param penalize if \code{TRUE}, a roughness penalty is applied to the
#'   functional estimate. Defaults to \code{TRUE} if \code{method=="svd"}
#'   (corresponding to the FPCR_R method of Reiss and Ogden (2007)), and
#'   \code{FALSE} if \code{method!="svd"} (corresponding to FPCR_C).
#' @param bs two letter character string indicating the \code{mgcv}-style basis
#'   to use for pre-smoothing \code{X}
#' @param k the dimension of the pre-smoothing basis
#' @param ... additional options to be passed to \code{\link{lf}}. These include
#'   \code{argvals}, \code{integration}, and any additional options for the
#'   pre-smoothing basis (as constructed by \code{mgcv::s}), such as \code{m}.
#'
#' @details
#' \code{fpc} is a wrapper for \code{\link{lf}}, which defines linear
#' functional predictors for any type of basis for inclusion in a \code{pfr}
#' formula. \code{fpc} simply calls \code{lf} with the appropriate options for
#' the \code{fpc} basis and penalty construction.
#'
#' This function implements both the FPCR-R and FPCR-C methods of Reiss and
#' Ogden (2007). Both methods consist of the following steps:
#' \enumerate{
#'  \item project \eqn{X} onto a spline basis \eqn{B}
#'  \item perform a principal components decomposition of \eqn{XB}
#'  \item use those PC's as the basis in fitting a (generalized) functional
#'    linear model
#' }
#'
#' This implementation provides options for each of these steps. The basis
#' for in step 1 can be specified using the arguments \code{bs} and \code{k},
#' as well as other options via \code{...}; see \code{\link[mgcv]{s}} for
#' these options. The type of PC-decomposition is specified with \code{method}.
#' And the FLM can be fit either penalized or unpenalized via \code{penalize}.
#'
#' The default is FPCR-R, which uses a b-spline basis, an unconstrained
#' principal components decomposition using \code{\link[base]{svd}}, and the FLM
#' fit with a second-order difference penalty. FPCR-C can be selected by
#' using a different option for \code{method}, indicating a constrained
#' ("functional") PC decomposition, and by default an unpenalized fit of the
#' FLM.
#'
#' For \code{method = "svd"} the columns of \eqn{XB} are not centered before the
#' decomposition, so that the first component often resembles the mean curve;
#' the other methods center them. The number of components chosen by \code{pve}
#' always refers to the variance around the mean: with \eqn{Z} the centered matrix
#' \eqn{XB} and \eqn{V_m} an orthonormal basis of the span of the first \eqn{m}
#' components, the explained proportion is \eqn{\|Z V_m\|^2 / \|Z\|^2}{||Z V_m||^2
#' / ||Z||^2} for \code{"svd"} and \code{"fpca.ssvd"}. For components of the
#' centered matrix, this is the usual ratio of sums of squared singular values.
#'
#' FPCR-R is also implemented in \code{\link{fpcr}}; here we implement the
#'   method for inclusion in a \code{pfr} formula.
#'
#' @section Model:
#' The term contributes \eqn{\int X_i(t)\beta(t)\,dt \approx \sum_j l_j X_i(t_j)
#' \beta(t_j)}{int X_i(t) beta(t) dt ~ sum_j l_j X_i(t_j) beta(t_j)} to the
#' linear predictor, as in \code{\link{lf}}, with the coefficient function
#' restricted to
#' \deqn{\beta(t) = \sum_{k=1}^m \gamma_k\, b(t)^\top v_k,}{beta(t) = sum_k
#' gamma_k b(t)' v_k,}
#' where \eqn{b(t)} is the vector of basis functions and \eqn{v_1, \dots, v_m}
#' are the leading principal components of the matrix \eqn{XB} with \eqn{B =
#' (b(t_1), \dots, b(t_J))^\top}{B = (b(t_1), ..., b(t_J))'}. If \code{penalize
#' = TRUE}, the penalty is \eqn{\lambda \gamma^\top V^\top S V \gamma}{lambda
#' gamma' V' S V gamma}, with \eqn{V = (v_1, \dots, v_m)} and the penalty matrix
#' \eqn{S} of the basis; otherwise \eqn{\gamma}{gamma} is unpenalized.
#' \code{\link{coef.pfr}} returns \eqn{\hat\beta(t)}{the estimated beta(t)}.
#' @section NOTE:
#' Unlike \code{\link{fpcr}}, \code{fpc} within a \code{pfr} formula does
#' not automatically decorrelate the functional predictors from additional
#' scalar covariates.
#'
#' @return The result of a call to \code{\link{lf}}.
#'
#' @references
#' Reiss, P. T. (2006). Regression with signals and images as predictors. Ph.D.
#' dissertation, Department of Biostatistics, Columbia University. Available
#' at http://works.bepress.com/phil_reiss/11/.
#'
#' Reiss, P. T., and Ogden, R. T. (2007). Functional principal component
#' regression and functional partial least squares. \emph{Journal of the
#' American Statistical Association}, 102, 984-996.
#'
#' Reiss, P. T., and Ogden, R. T. (2010). Functional generalized linear models
#' with images as predictors. \emph{Biometrics}, 66, 61-69.
#'
#' @author Jonathan Gellar \email{JGellar@@mathematica-mpr.com}, Phil Reiss
#'   \email{phil.reiss@@nyumc.org}, Lan Huo \email{lan.huo@@nyumc.org}, and
#'   Lei Huang \email{huangracer@@gmail.com}
#'
#'
#' @examples
#' data(gasoline)
#' par(mfrow=c(3,1))
#'
#' # Fit PFCR_R
#' gasmod1 <- pfr(octane ~ fpc(NIR, ncomp=30), data=gasoline)
#' plot(gasmod1, rug=FALSE)
#' est1 <- coef(gasmod1)
#'
#' # Fit FPCR_C with fpca.sc
#' gasmod2 <- pfr(octane ~ fpc(NIR, method="fpca.sc", ncomp=6), data=gasoline)
#' plot(gasmod2, se=FALSE)
#' est2 <- coef(gasmod2)
#'
#' # Fit penalized model with fpca.face
#' gasmod3 <- pfr(octane ~ fpc(NIR, method="fpca.face", penalize=TRUE), data=gasoline)
#' plot(gasmod3, rug=FALSE)
#' est3 <- coef(gasmod3)
#'
#' par(mfrow=c(1,1))
#' ylm <- range(est1$value)*1.35
#' plot(value ~ NIR.argvals, type="l", data=est1, ylim=ylm)
#' lines(value ~ NIR.argvals, col=2, data=est2)
#' lines(value ~ NIR.argvals, col=3, data=est3)
#'
#' @seealso \code{\link{lf}}, \code{\link{smooth.construct.fpc.smooth.spec}}
#' @importFrom methods is
#' @export

fpc <- function(
  X,
  argvals = NULL,
  method = c("svd", "fpca.sc", "fpca.face", "fpca.ssvd"),
  ncomp = NULL,
  pve = 0.99,
  penalize = (method == "svd"),
  bs = "ps",
  k = 40,
  ...
) {
  method <- match.arg(method)
  # Get the covariate's name before X is modified below
  xname <- deparse1(substitute(X))

  if (is(X, "fd")) {
    # If X is an fd object, turn it back into a (possibly pre-smoothed) matrix
    if (is.null(argvals)) argvals <- fd_argvals(X)
    X <- eval_fd_curves(X, argvals)
  } else if (is.null(argvals)) argvals <- seq(0, 1, l = ncol(X))

  if ("xt" %in% names(list(...))) stop("fpc() does not accept an xt-argument.")
  xt <- call(
    "list",
    X = substitute(X),
    method = method,
    npc = ncomp,
    pve = pve,
    penalize = penalize,
    bs = bs
  )
  term <- lf(X = X, argvals = argvals, bs = "fpc", k = k, xt = xt, ...)
  if (!penalize && !identical(term$call$bs, "fx")) {
    term$call <- unpenalized_call(term$call, fx = TRUE)
  }
  # Before terms were named after their covariate, fpc() could be combined with
  # lf() or af() terms for the same covariate. A separate prefix keeps this
  # possible: those terms can use other data under the name "L.<covariate>".
  rename_lf_term(term, xname, LX_prefix = "L_fpc.")
}


#' Basis constructor for FPC terms
#'
#' @param object a \code{fpc.smooth.spec} object, usually generated by a
#'   term \code{s(x, bs="fpc")}; see Details.
#' @param data a list containing the data (including any \code{by} variable)
#'   required by this term, with names corresponding to \code{object$term}
#'   (and \code{object$by}). Only the first element of this list is used.
#' @param knots not used, but required by the generic \code{smooth.construct}.
#'
#' @details
#' \code{object} must contain an \code{xt} element. This is a list that can
#'   contain the following elements:
#' \describe{
#'   \item{X}{(required) matrix of functional predictors}
#'   \item{method}{(required) the method of finding principal components;
#'     options include \code{"svd"} (unconstrained), \code{"fpca.sc"},
#'     \code{"fpca.face"}, or \code{"fpca.ssvd"}}
#'   \item{npc}{(optional) the number of PC's to retain}
#'   \item{pve}{(only needed if \code{npc} not supplied) the proportion of
#'     variance explained used to determine \code{npc}; see
#'     \code{\link{fpc}}}
#'   \item{penalize}{(required) if \code{FALSE}, the coefficients are not
#'     penalized}
#'   \item{bs}{the basis class used to pre-smooth \code{X}; default is \code{"ps"}}
#' }
#'
#' Any additional options for the pre-smoothing basis (e.g. \code{k}, \code{m},
#'   etc.) can be supplied in the corresponding elements of \code{object}.
#'   See \code{\link[mgcv]{s}} for a full list of options.
#'
#' @return An object of class \code{"fpc.smooth"}. In addtional to the elements
#'   listed in \code{\link[mgcv]{smooth.construct}}, the object will contain
#'   \item{sm}{the smooth that is fit in order to generate the basis matrix
#'     over \code{object$term}}
#'   \item{V.A}{the matrix of principal components}
#'   \item{pve}{the cumulative proportion of the variance of \eqn{XB} around its
#'     mean that is explained by the principal components}
#'
#' @references
#' Reiss, P. T., and Ogden, R. T. (2007). Functional principal component
#' regression and functional partial least squares. \emph{Journal of the
#' American Statistical Association}, 102, 984-996.
#'
#' @author Jonathan Gellar \email{JGellar@@mathematica-mpr.com}
#' @seealso \code{\link{fpcr}}
#' @export

smooth.construct.fpc.smooth.spec <- function(object, data, knots) {
  xt <- object$xt
  if (is.null(xt$npc) && is.null(xt$pve) && xt$method != "fpca.ssvd")
    stop(
      "Need either the number of PC's or the PVE used to determine this number"
    )
  if (is.null(xt$X)) stop("X matrix must be supplied as part of xt")
  if (is.null(xt$bs)) xt$bs <- "ps"

  # Create mini-basis
  obj <- object
  obj$by <- "NA"
  class(obj) <- sub("fpc", xt$bs, class(obj))
  obj$xt <- obj$xt[!(names(obj$xt) %in% c("bs", "X", "npc", "pve"))]
  obj$sp <- 0
  sm <- mgcv::smooth.construct(obj, data = data[obj$term], knots = NULL)

  # Create PC Basis: need X, B, and V.A
  # Curves with missing values are not used for the principal components; the
  # fit drops them as well, as their weighted curves are missing
  XB <- xt$X[stats::complete.cases(xt$X), , drop = FALSE] %*% sm$X
  V.A <- switch(
    xt$method,
    svd = {
      V <- svd(XB)$v
      npc <- xt$npc
      if (is.null(npc)) npc <- npc_from_pve(explained_variance(XB, V), xt$pve)
      V[, 1:npc, drop = FALSE]
    },
    fpca.sc = fpca.sc(XB, npc = xt$npc, pve = xt$pve)$efunctions,
    fpca.face = {
      if (!is.null(xt$npc)) xt$pve <- 1
      fpca.face(XB, npc = xt$npc, pve = xt$pve)$efunctions
    },
    fpca.ssvd = if (is.null(xt$npc) && !is.null(xt$pve)) {
      ssvd_from_pve(XB, xt$pve)
    } else {
      fpca.ssvd(XB, npc = if (is.null(xt$npc)) NA else xt$npc)$efunctions
    }
  )
  npc <- ncol(V.A)

  # Return Object
  object$X <- sm$X %*% V.A
  if (xt$penalize) {
    object$S <- lapply(sm$S, function(smat) crossprod(V.A, smat) %*% V.A)
    object$null.space.dim <- npc - qr(object$S[[1]])$rank
  } else {
    # Unpenalised term, for direct calls of s(bs = "fpc"): fpc() uses
    # unpenalized_call() instead, which drops this penalty. mgcv (1.9-4 and later) cannot set up a term with
    # matrix arguments and no penalty: the rank check in smoothCon() fails for
    # an empty list of penalties. The term therefore gets a ridge penalty with
    # a fixed, negligible smoothing parameter. This is what mgcv does itself
    # for sp = 0, but its code for that fails for terms with one coefficient.
    # "fixed" makes summary() test the term as an unpenalised one and not as a
    # random effect.
    object$S <- list(diag(npc))
    object$fixed <- TRUE
    object$sp <- .Machine$double.eps
    object$null.space.dim <- 0
  }

  # Other stuff... need to check these
  object$rank <- npc - object$null.space.dim
  object$df <- npc #need this for gamm
  object$sm <- sm
  object$V.A <- V.A
  object$pve <- explained_variance(XB, V.A)
  class(object) <- "fpc.smooth"
  object
}

# Cumulative proportions of the variance of the rows of Y around their mean that
# are explained by the columns of V, i.e. by projection on the span of the first
# column, the first two columns, etc. The columns of V need not be orthogonal
# (fpca.ssvd()), nor principal components of the centered data (svd without
# centering).
explained_variance <- function(Y, V) {
  Y <- scale(Y, center = TRUE, scale = FALSE)
  cumsum(colSums((Y %*% qr.Q(qr(V)))^2)) / sum(Y^2)
}

# Smallest number of components that explain more than a proportion `pve`, given
# the cumulative proportions; all components if there is none.
npc_from_pve <- function(explained, pve) {
  npc <- which(explained > pve)
  if (length(npc)) npc[1] else length(explained)
}

# fpca.ssvd() has no `pve` argument. It extracts one component after the other,
# so the first components do not depend on the number of components. Unsmoothed
# principal components explain the maximal proportion for a given number of
# components, so their number is a lower bound.
ssvd_from_pve <- function(Y, pve) {
  d <- svd(scale(Y, center = TRUE, scale = FALSE), nu = 0, nv = 0)$d
  npc <- npc_from_pve(cumsum(d^2) / sum(d^2), pve)
  repeat {
    V <- fpca.ssvd(Y, npc = npc)$efunctions
    if (npc == min(dim(Y)) || explained_variance(Y, V)[npc] > pve) return(V)
    npc <- npc + 1
  }
}


#' mgcv-style constructor for prediction of FPC terms
#'
#' @param object a \code{fpc.smooth} object created by
#'   \code{\link{smooth.construct.fpc.smooth.spec}}, see
#'   \code{\link[mgcv]{smooth.construct}}
#' @param data  see \code{\link[mgcv]{smooth.construct}}
#' @return design matrix for FPC terms
#' @author Jonathan Gellar
#' @export

Predict.matrix.fpc.smooth <- function(object, data) {
  mgcv::Predict.matrix(object$sm, data) %*% object$V.A
}
