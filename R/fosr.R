##' Function-on-scalar regression
##'
##' Fit linear regression with functional responses and scalar predictors, with
##' efficient selection of optimal smoothing parameters.
##'
##' The model is
##' \deqn{Y_i(t) = \sum_{j=1}^q x_{ij}\beta_j(t) + E_i(t),}{Y_i(t) = sum_j x_ij
##' beta_j(t) + E_i(t),}
##' where \eqn{x_{ij}}{x_ij} are the entries of the model matrix \code{X}. The
##' coefficient functions \eqn{\beta_j(t)}{beta_j(t)} are represented in a B-spline
##' basis (or the basis of \code{fdobj}). For responses on a grid \eqn{t_1, \dots,
##' t_d}, \code{method = "OLS"} minimizes
##' \deqn{\sum_{i=1}^n \sum_{l=1}^d \{Y_i(t_l) - \sum_j x_{ij}\beta_j(t_l)\}^2 +
##' \lambda \sum_j \int \beta_j^{(m)}(t)^2\,dt}{sum_i sum_l (Y_i(t_l) - sum_j
##' x_ij beta_j(t_l))^2 + lambda sum_j int (D^m beta_j(t))^2 dt}
##' with \eqn{m} given by \code{pen.order}. \code{method = "GLS"} replaces the sum
##' of squares by \eqn{\sum_i e_i^\top \hat\Sigma^{-1} e_i}{sum_i e_i' Sigma^-1
##' e_i}, where \eqn{e_i} is the vector of differences for curve \eqn{i} and
##' \eqn{\hat\Sigma}{Sigma} an estimate of the residual covariance matrix, and by
##' default uses a separate \eqn{\lambda_j}{lambda_j} for each coefficient
##' function. \code{method = "mix"} instead adds random effects \eqn{\sum_k u_{ik}
##' \sqrt{\nu_k}\phi_k(t)}{sum_k u_ik sqrt(nu_k) phi_k(t)} to the model, based on
##' the leading eigenvalues \eqn{\nu_k}{nu_k} and eigenfunctions
##' \eqn{\phi_k(t)}{phi_k(t)} of the covariance of the residuals of an initial
##' penalized OLS fit. The estimated \eqn{\beta_j(t)}{beta_j(t)} are returned in \code{est.func}, on
##' the scale of the response per unit of \eqn{x_{ij}}{x_ij}. For \code{method =
##' "OLS"}, the standard errors in \code{se.func} use the empirical covariance
##' matrix of the residual curves, i.e. they allow for dependence within curves.
##' The GLS method requires estimating the residual covariance matrix, which
##' has dimension \eqn{d\times d} when the responses are given by \code{Y}, or
##' \eqn{nbasis\times nbasis} when they are given by \code{fdobj}. When
##' \code{cov.method = "naive"}, the ordinary sample covariance is used. But
##' this will be singular, or nonsingular but unstable, in high-dimensional
##' settings, which are typical. \code{cov.method = "mod.chol"} implements the
##' modified Cholesky method of Pourahmadi (1999) for estimation of covariance
##' matrices whose inverse is banded. The number of bands is chosen to maximize
##' the p-value for a sphericity test (Ledoit and Wolf, 2002) applied to the
##' "prewhitened" residuals. Note, however, that the banded inverse covariance
##' assumption is sometimes inappropriate, e.g., for periodic functional
##' responses.
##'
##' \strong{Standard errors of GLS fits.} For \code{method = "GLS"},
##' \code{se.func} is derived from the Bayesian posterior covariance of the
##' coefficients in the penalized regression for the prewhitened data (see
##' \code{\link[mgcv]{vcov.gam}}), in which the estimated residual covariance
##' matrix is treated as known. This is adequate if it is estimated well: in
##' simulations with \eqn{d = 20} grid points, intervals \code{est.func +/- 2 *
##' se.func} had an average pointwise coverage of 0.94-0.95 for \eqn{n = 30}
##' curves if the true covariance was plugged in. With \code{cov.method =
##' "naive"}, however, coverage was 0.67 for \eqn{n = 25}, 0.73-0.74 for
##' \eqn{n = 30}, 0.80 for \eqn{n = 40}, 0.86 for \eqn{n = 60}, 0.89-0.92 for
##' \eqn{n = 100} and 0.93 for \eqn{n = 200}: the fit adapts to the errors of
##' the estimated covariance, so the coefficients are more variable and their
##' estimated variances smaller than with the true one. What matters is the ratio
##' of \eqn{n} to \eqn{d}: coverage was also 0.62 for \eqn{n = 50, d = 40}. There
##' is a warning if \eqn{n < 5d}. In these cases, \code{method = "OLS"} is
##' preferable: its coverage was 0.91-0.93 for \eqn{n = 30} and 0.93-0.95 for
##' \eqn{n = 100}, and its estimates were at least as precise as the GLS
##' estimates for \eqn{n = 30}. Results for \code{cov.method = "mod.chol"} were in
##' between (0.89-0.92 for \eqn{n = 30}).
##'
##' There are three types of values for argument \code{lambda}:\enumerate{\item
##' if \code{NULL}, the smoothing parameter is estimated by
##' \code{\link[mgcv]{gam}} (package \pkg{mgcv}) if \code{method = "GLS"}, or
##' by \code{optimize} if \code{method = "OLS"}; \item if a scalar, this value
##' is used as the smoothing parameter (but only for the initial model, if
##' \code{method = "GLS"}); \item if a vector, this is used as a grid of values
##' for optimizing the cross-validation score (provided \code{method = "OLS"};
##' otherwise an error message is issued).}
##'
##' Please note that currently, if \code{multi.sp = TRUE}, then \code{lambda}
##' must be \code{NULL} and \code{method} must be \code{"GLS"}.
##'
##' @param formula Formula for fitting fosr. If used, data argument must not be null.
##' @param Y,fdobj the functional responses, given as either an \eqn{n\times d}
##' matrix \code{Y} or a functional data object (class \code{"\link[fda]{fd}"})
##' as in the \pkg{fda} package.
##' @param data data frame containing the predictors and responses.
##' @param X the model matrix, whose columns represent scalar predictors.
##' Should ordinarily include a column of 1s.
##' @param con a row vector or matrix of linear contrasts of the coefficient
##' functions, to be constrained to equal zero.
##' @param argvals the \eqn{d} argument values at which the coefficient
##' functions will be evaluated. For raw OLS cross-validation, supply one finite, strictly increasing grid value per response column.
##' @param method estimation method: \code{"OLS"} for penalized ordinary least
##' squares, \code{"GLS"} for penalized generalized least squares, \code{"mix"}
##' for mixed effect models.
##' @param gam.method smoothing parameter selection method, to be passed to
##' \code{\link[mgcv]{gam}} (or \code{\link[mgcv]{bam}} for more than 10000
##' observations, see \code{\link{amc}}): \code{"REML"} for restricted maximum
##' likelihood, \code{"GCV.Cp"} for generalized cross-validation. Not used if
##' \code{method = "OLS"}, where the smoothing parameter is either given or
##' chosen by leave-one-function-out cross-validation.
##' @param cov.method covariance estimation method: the current options are
##' naive or modified Cholesky. See Details.
##' @param lambda smoothing parameter value.  If \code{NULL}, the smoothing
##' parameter(s) will be estimated.  See Details.
##' @param nbasis,norder number of basis functions, and order of splines (the
##' default, 4, gives cubic splines), for the B-spline basis used to represent
##' the coefficient functions. When the functional responses are supplied using
##' \code{fdobj}, these arguments are ignored in favor of the values pertaining
##' to the supplied object.
##' @param pen.order order of derivative penalty.
##' @param multi.sp a logical value indicating whether separate smoothing
##' parameters should be estimated for each coefficient function.  Currently
##' must be \code{FALSE} if \code{method = "OLS"}.
##' @param pve if \code{method = 'mix'}, the percentage of variance explained
##' by the principal components; defaults to 0.99.
##' @param max.iter maximum number of iterations if \code{method = "GLS"}.
##' @param maxlam maximum smoothing parameter value to consider (when
##' \code{lamvec=NULL}; see \code{\link{lofocv}}).
##' @param cv1 logical value indicating whether a cross-validation score should
##' be computed even if a single fixed \code{lambda} is specified (when
##' \code{method = "OLS"}).
##' @param scale logical value or vector determining scaling of the matrix
##' \code{X} (see \code{\link[base]{scale}}, to which the value of this argument is
##' passed).
##' @return An object of class \code{fosr}, which is a list with the following
##' elements: \item{fd}{object of class \code{"\link[fda]{fd}"} representing the
##' estimated coefficient functions. Its main components are a basis and a
##' matrix of coefficients with respect to that basis.} \item{pca.resid}{if
##' \code{method = "mix"}, an object representing a functional PCA of the
##' residuals, performed by \code{\link{fpca.sc}} if the responses are in raw
##' form or by \code{\link[fda]{pca.fd}} if in functional-data-object form.}
##' \item{U}{if \code{method = "mix"}, an \eqn{n\times m} matrix of random
##' effects, where \eqn{m} is the number of functional PC's needed to explain
##' proportion \code{pve} of the residual variance. These random effects can be
##' interpreted as shrunken FPC scores.} \item{yhat, resid}{objects of the same
##' form as the functional responses (see arguments \code{Y} and \code{fdobj}),
##' giving the fitted values and residuals.} \item{est.func}{matrix of values
##' of the coefficient function estimates at the points given by
##' \code{argvals}.} \item{se.func}{matrix of values of the standard error
##' estimates for the coefficient functions, at the points given by
##' \code{argvals}.} \item{argvals}{points at which the coefficient functions
##' are evaluated.} \item{fit}{fit object outputted by \code{\link{amc}}.}
##' \item{edf}{effective degrees of freedom of the fit.}
##' \item{lambda}{smoothing parameter, or vector of smoothing parameters.}
##' \item{cv}{mean leave-one-function-out integrated squared error for OLS when cross-validation is requested (including a scalar \code{lambda} only if \code{cv1 = TRUE}),
##' otherwise \code{NULL}.} \item{roughness}{value of the roughness penalty.}
##' \item{resp.type}{\code{"raw"} or \code{"fd"}, indicating whether the
##' responses were supplied in raw or functional-data-object form.}
##' @author Philip Reiss \email{phil.reiss@@nyumc.org}, Lan Huo, and Fabian
##' Scheipl
##' @seealso \code{\link{plot.fosr}}
##' @references Ledoit, O., and Wolf, M. (2002). Some hypothesis tests for the
##' covariance matrix when the dimension is large compared to the sample size.
##' \emph{Annals of Statistics}, 30(4), 1081--1102.
##'
##' Pourahmadi, M. (1999). Joint mean-covariance models with applications to
##' longitudinal data: unconstrained parameterisation. \emph{Biometrika},
##' 86(3), 677--690.
##'
##' Ramsay, J. O., and Silverman, B. W. (2005).  \emph{Functional Data
##' Analysis}, 2nd ed., Chapter 13.  New York: Springer.
##'
##' Reiss, P. T., Huang, L., and Mennes, M. (2010).  Fast function-on-scalar
##' regression with penalized basis expansions.  \emph{International Journal of
##' Biostatistics}, 6(1), article 28.  Available at
##' \url{https://pubmed.ncbi.nlm.nih.gov/21969982/}
##' @examples
##' \dontrun{
##' require(fda)
##' # The first two lines, adapted from help(fRegress) in package fda,
##' # set up a functional data object representing daily average
##' # temperatures at 35 sites in Canada
##' daybasis25 <- create.fourier.basis(rangeval=c(0, 365), nbasis=25,
##'                   axes=list('axesIntervals'))
##' Temp.fd <- with(CanadianWeather, smooth.basisPar(day.5,
##'                 dailyAv[,,'Temperature.C'], daybasis25)$fd)
##'
##' modmat = cbind(1, model.matrix(~ factor(CanadianWeather$region) - 1))
##' constraints = matrix(c(0,1,1,1,1), 1)
##'
##' # Penalized OLS with smoothing parameter chosen by grid search
##' olsmod = fosr(fdobj = Temp.fd, X = modmat, con = constraints, method="OLS", lambda=100*10:30)
##' plot(olsmod, 1)
##'
##' # Test use formula to fit fosr
##' set.seed(2121)
##' data1 <- pffr_simulate(Y ~ xlin + s(xsmoo), n = 40)
##' formod = fosr(Y~xlin+xsmoo, data=data1)
##' plot(formod, 1)
##'
##' # Penalized GLS
##' glsmod = fosr(fdobj = Temp.fd, X = modmat, con = constraints, method="GLS")
##' plot(glsmod, 1)
##' }
##' @importFrom fda create.bspline.basis eval.basis getbasispenalty fd pca.fd is.fd
##' @importFrom methods new
##' @export

fosr <- function(
  formula = NULL,
  Y = NULL,
  fdobj = NULL,
  data = NULL,
  X,
  con = NULL,
  argvals = NULL,
  method = c("OLS", "GLS", "mix"),
  gam.method = c("REML", "ML", "GCV.Cp", "GACV.Cp", "P-REML", "P-ML"),
  cov.method = c("naive", "mod.chol"),
  lambda = NULL,
  nbasis = 15,
  norder = 4,
  pen.order = 2,
  multi.sp = ifelse(method == "OLS", FALSE, TRUE),
  pve = .99,
  max.iter = 1,
  maxlam = NULL,
  cv1 = FALSE,
  scale = FALSE
) {
  # parse formula
  if (!is.null(formula)) {
    if (is.null(data)) stop("Please specify the data.")
    tf <- terms.formula(formula)
    trmstrings <- attr(tf, "term.labels")
    terms <- sapply(
      trmstrings,
      function(trm) as.call(parse(text = trm))[[1]],
      simplify = FALSE
    )
    responsename <- as.character(attr(tf, "variables")[2][[1]])
    Y = data[, responsename]
    X = model.matrix(formula, data = data)
  }

  if (is.null(Y) == is.null(fdobj))
    stop("Please specify 'Y' or 'fdobj', but not both")
  resp.type <- if (is.null(Y)) "fd" else "raw"
  if (is.null(argvals))
    argvals <- if (is.null(fdobj)) seq(0, 1, length = ncol(Y)) else
      seq(min(fdobj$basis$range), max(fdobj$basis$range), length = 201)
  method <- match.arg(method)
  cov.method <- match.arg(cov.method)
  gam.method <- match.arg(gam.method)

  if (method != "OLS" & (length(lambda) > 1))
    stop("Vector-valued lambda allowed only if method = 'OLS'")
  if (!is.null(lambda) & multi.sp)
    stop("Fixed lambda not implemented with multiple penalties")
  if (method == "OLS" & multi.sp)
    stop("OLS not implemented with multiple penalties")

  if (resp.type == "raw") {
    bss = create.bspline.basis(range(argvals), nbasis = nbasis, norder = norder)
    Bmat <- Theta <- eval.basis(argvals, bss)
    respmat <- Y
  } else if (resp.type == "fd") {
    if (!is.fd(fdobj)) stop("'fdobj' must be a functional data object")
    bss = fdobj$basis
    nbasis = bss$nbasis
    Theta <- eval.basis(argvals, bss)
    C = t(fdobj$coefs)
    J = getbasispenalty(bss, 0)
    svdJ = svd(J)
    Bmat <- J12 <- svdJ$u %*% diag(sqrt(svdJ$d)) %*% t(svdJ$u)
    respmat <- C %*% J12
  }

  newfit = U = pca.resid = NULL
  X.sc = scale(X, center = FALSE, scale = scale)
  q = ncol(X)
  ncurve <- nrow(respmat)
  if (multi.sp) {
    pen = vector("list", q)
    for (j in 1:q) {
      one1 = matrix(0, q, q)
      one1[j, j] = 1
      pen[[j]] = one1 %x% getbasispenalty(bss, pen.order)
    }
  } else pen = list(diag(q) %x% getbasispenalty(bss, pen.order))

  constr = if (!is.null(con)) con %x% diag(nbasis) else NULL
  cv = NULL
  if (method == "OLS") {
    if (length(lambda) != 1 | cv1) {
      lofo <- lofocv(
        respmat,
        X.sc %x% Bmat,
        S1 = pen[[1]],
        argvals = if (resp.type == "raw") argvals else NULL,
        lamvec = lambda,
        constr = constr,
        maxlam = maxlam
      )
      cv = if (is.null(lambda)) lofo$objective else min(lofo[, 2])
      lambda = if (is.null(lambda)) lofo$min else lofo[which.min(lofo[, 2]), 1]
    }
  }

  firstfit <- amc(
    as.vector(t(respmat)),
    X.sc %x% Bmat,
    gam.method = gam.method,
    S = pen,
    C = constr,
    lambda = lambda
  )
  coefmat = coefmat.ols = t(matrix(firstfit$coef, ncol = q))
  se = NULL
  if (method != "OLS") {
    iter = 0
    coefmat.old = 3 * coefmat.ols
    newfit = NULL
    if (!is.null(lambda) & max.iter > 0)
      warning("Given lambda used for initial fit only")
    if (method == "GLS" && cov.method == "naive" && max.iter > 0) {
      d <- ncol(respmat)
      if (ncurve >= d && ncurve < 5 * d)
        warning(
          "Standard errors for method = \"GLS\" with cov.method = \"naive\" are ",
          "too small, since the ", d, " x ", d, " residual covariance is ",
          "estimated from only ", ncurve, " curves (fewer than ", 5 * d,
          "). Use method = \"OLS\" for inference, see Details in ?fosr.",
          call. = FALSE
        )
    }
    while (
      any(abs((coefmat - coefmat.old) / coefmat.old) > 0.001) &
        (iter < max.iter)
    ) {
      iter = iter + 1
      if (max.iter > 1) cat("Refit", iter, "\n")
      oldfit = if (!is.null(newfit)) newfit else firstfit
      coefmat.old = coefmat
      residvec <- as.vector(t(respmat)) -
        (X.sc %x% Bmat) %*% oldfit$coef[1:(q * nbasis)]
      residmat = t(matrix(residvec, ncol = ncurve))
      if (method == "GLS") {
        # Estimate a root sqrt.prec of the precision matrix such that
        # crossprod(sqrt.prec) = precision, i.e. sqrt.prec %*% residual vector
        # has identity covariance
        if (cov.method == "mod.chol") {
          # browser()
          p = ncol(residmat)
          res.cent = scale(residmat, TRUE, FALSE)
          sqrt.prec.list = list()
          lwstat = lwpval = c()
          for (nband in 1:(p - 1)) {
            # cat(nband, if (nband==1) "band...\n" else "bands...\n")
            TT = diag(p)
            Ddiag = rep(0, p)
            Ddiag[1] = var(res.cent[, 1])
            for (k in 2:p) {
              qrResCent <- qr(res.cent[, max(1, k - nband):(k - 1)])
              TT[k, max(1, k - nband):(k - 1)] <- (-qr.coef(
                qrResCent,
                res.cent[, k]
              ))
              Ddiag[k] <- var(qr.resid(qrResCent, res.cent[, k]))
            }
            prec = scale(t(TT), FALSE, Ddiag) %*% TT
            #svdp = eigen(prec, symmetric=TRUE)
            #sqrt.prec.list[[nband]] = svdp$vectors %*% tcrossprod(diag(sqrt(svdp$values)), svdp$vectors)
            #F avoid unnecessary additional eigen-decomp
            # this is L = T'D^(-1/2) with LL' = prec: whitens *rows* of residmat
            sqrt.prec.list[[nband]] = scale(t(TT), FALSE, sqrt(Ddiag))
            lwprec = lw.test(residmat %*% sqrt.prec.list[[nband]])
            lwstat[nband] = lwprec$stat
            lwpval[nband] = lwprec$pvalue
            if (lwstat[nband] < -5) break
            #F insert abort to avoid running into numerical problems for thick bands with
            #F  poor fit (i.e.: worse than 1-band and the previous iteration).
            if (nband > 5) {
              if (
                lwstat[nband] > lwstat[1] && lwstat[nband] > lwstat[nband - 1]
              )
                break
            }
          }

          nband.best = which.max(lwpval)
          cat(
            "Using half-bandwidth",
            nband.best,
            "for precision matrix of residuals\n"
          )
          # not symmetric: L'e has identity covariance, Le does not
          sqrt.prec <- t(sqrt.prec.list[[nband.best]])
        } else if (cov.method == "naive") {
          if (nrow(residmat) < ncol(residmat))
            stop("Sample covariance matrix of residuals is singular.")
          svd.cov.mle <- svd(cov(residmat) * (ncurve - 1) / ncurve)
          sqrt.prec <- tcrossprod(
            scale(svd.cov.mle$u, FALSE, sqrt(svd.cov.mle$d)),
            svd.cov.mle$u
          )
        }
        # Next line comes from eq. (18) of Reiss et al. (2010)
        #F start iterations at last solution for quicker convergence
        #F (maybe? not sure this has much effect, but it surely won't hurt):
        newfit <- amc(
          as.vector(tcrossprod(sqrt.prec, respmat)),
          X.sc %x% (sqrt.prec %*% Bmat),
          gam.method = gam.method,
          S = pen,
          C = constr,
          start = if (is.null(con)) as.vector(t(coefmat)) else NULL
        )
        coefmat = t(matrix(newfit$coef, ncol = q))
      } else if (method == "mix") {
        #end GLS
        if (resp.type == "fd") {
          resid.fd <- fd(solve(J12, t(residmat)), bss)
          if (iter == 1) {
            pca.resid <- pca.fd(resid.fd, nharm = min(ncurve - 1, nbasis))
            npc <- min(which(cumsum(pca.resid$varprop) > pve))
          } else pca.resid <- pca.fd(resid.fd, nharm = npc)
          evalues <- pca.resid$values[1:npc]
          efuncmat.scaled <- Bmat %*%
            t(t(pca.resid$harmonics$coef[, 1:npc]) * sqrt(evalues))
        } else if (resp.type == "raw") {
          if (iter == 1) {
            pca.resid <- fpca.sc(residmat, pve = pve)
            npc <- pca.resid$npc
          } else pca.resid <- fpca.sc(residmat, npc = npc)
          evalues <- pca.resid$evalues
          efuncmat.scaled <- t(t(pca.resid$efunctions) * sqrt(evalues))
        }
        if (iter == 1)
          cat(
            "Using leading",
            npc,
            "PCs of residual functions for random effects\n"
          )

        npen <- length(pen)
        pendim <- ncol(pen[[1]])
        pen.aug = vector("list", npen + 1)
        for (l in 1:npen) {
          pen.aug[[l]] <- matrix(
            0,
            pendim + npc * ncurve,
            pendim + npc * ncurve
          )
          pen.aug[[l]][1:pendim, 1:pendim] <- pen[[l]]
        }
        if (iter == 1)
          cat(
            "Using leading",
            npc,
            "PCs of residual functions for random effects\n"
          )

        npen <- length(pen)
        pendim <- ncol(pen[[1]])
        pen.aug = vector("list", npen + 1)
        for (l in 1:npen) {
          pen.aug[[l]] <- matrix(
            0,
            pendim + npc * ncurve,
            pendim + npc * ncurve
          )
          pen.aug[[l]][1:pendim, 1:pendim] <- pen[[l]]
        }
        pen.aug[[npen + 1]] <- diag(rep(0:1, c(pendim, npc * ncurve)))
        constr.aug <- if (is.null(constr)) NULL else
          cbind(constr, matrix(0, nrow(constr), npc * ncurve))
        #F
        startB <- if (iter == 1) {
          c(as.vector(t(coefmat)), rep(0, ncurve * npc))
        } else {
          newfit$coefficients
        }
        #/F
        #browser()
        newfit <- amc(
          as.vector(t(respmat)),
          cbind(X.sc %x% Bmat, diag(ncurve) %x% efuncmat.scaled),
          gam.method = gam.method,
          S = pen.aug,
          C = constr.aug,
          start = if (is.null(constr.aug)) startB else NULL
        )

        vecBt = newfit$coef[1:(q * nbasis)]
        vecUt = newfit$coef[(q * nbasis + 1):(q * nbasis + npc * ncurve)]
        coefmat = t(matrix(vecBt, ncol = q))
        U <- t(matrix(vecUt, ncol = ncurve))
      } #end mix
    } #end while
  } # end !OLS
  if (method == "OLS" | max.iter == 0) {
    residvec <- as.vector(t(respmat)) - (X.sc %x% Bmat) %*% firstfit$coef
    covmat = ((ncurve - 1) / ncurve) * cov(t(matrix(residvec, ncol = ncurve)))
    ngrid = nrow(covmat)
    M = ngrid * ncurve
    # adapted from ?Matrix::bdiag
    # efficient way to get diag(ncurve) %x% covmat w/o memory overload
    cov_bdiag = new(
      "dgCMatrix",
      Dim = c(M, M),
      i = as.vector(matrix(0L:(M - 1L), nrow = ngrid)[,
        rep(seq_len(ncurve), each = ngrid)
      ]),
      p = ngrid * 0L:M,
      x = rep(as.double(covmat), times = ncurve)
    )
    var.b = as(firstfit$GinvXT %*% cov_bdiag %*% t(firstfit$GinvXT), "matrix")
  } else var.b = newfit$Vp
  se.func = matrix(NA, length(argvals), q)
  for (j in 1:q) {
    # Pointwise SE estimate for j-th coefficient function,
    # derived from variance of basis coefficients as given by
    # eq. (23) of Reiss et al. (2010)
    se.func[, j] = sqrt(rowSums(
      (Theta %*%
        var.b[
          (nbasis * (j - 1) + 1):(nbasis * j),
          (nbasis * (j - 1) + 1):(nbasis * j)
        ]) *
        Theta
    ))
  }
  fd = fd(t(coefmat), bss)
  est.func = eval.fd(argvals, fd)
  fit <- if (method == "mix" & max.iter > 0) newfit else firstfit
  roughness = diag(coefmat %*% getbasispenalty(bss, pen.order) %*% t(coefmat))
  skale = attr(X.sc, "scaled:scale")
  if (!is.null(skale)) {
    coefmat = t(scale(t(coefmat), center = FALSE, scale = skale))
    est.func = scale(est.func, center = FALSE, scale = skale)
    se.func = scale(se.func, center = FALSE, scale = skale)
    roughness = roughness / skale^2
  }
  yhat = if (resp.type == "raw") X %*% tcrossprod(coefmat, Theta) else
    fd(t(X %*% coefmat), bss)
  llist = list(
    fd = fd,
    pca.resid = pca.resid,
    U = U,
    yhat = yhat,
    resid = if (resp.type == 'raw') Y - yhat else fdobj - yhat,
    est.func = est.func,
    se.func = se.func,
    argvals = argvals,
    fit = fit,
    edf = sum(fit$gam$edf),
    lambda = if (length(fit$gam$sp) > 0) fit$gam$sp else fit$gam$full.sp,
    cv = cv,
    roughness = roughness,
    resp.type = resp.type
  )
  class(llist) = "fosr"
  llist
}
