##' Functional principal components analysis by smoothed covariance
##'
##' Decomposes functional observations using functional principal components
##' analysis. A mixed model framework is used to estimate scores and obtain
##' variance estimates.
##'
##' This function computes a FPC decomposition for a set of observed curves,
##' which may be sparsely observed and/or measured with error. A mixed model
##' framework is used to estimate curve-specific scores and variances.
##'
##' FPCA via kernel smoothing of the covariance function, with the diagonal
##' treated separately, was proposed in Staniswalis and Lee (1998) and much
##' extended by Yao et al. (2005), who introduced the 'PACE' method.
##' \code{fpca.sc} uses penalized splines to smooth the covariance function, as
##' developed by Di et al. (2009) and Goldsmith et al. (2013).
##'
##' The functional data must be supplied as either \itemize{ \item an \eqn{n
##' \times d} matrix \code{Y}, each row of which is one functional observation,
##' with missing values allowed; or \item a data frame \code{ydata}, with
##' columns \code{'.id'} (which curve the point belongs to, say \eqn{i}),
##' \code{'.index'} (function argument such as time point \eqn{t}), and
##' \code{'.value'} (observed function value \eqn{Y_i(t)}).}
##'
##' @section Model:
##' The observations are modelled as
##' \deqn{Y_{ij} = \mu(t_{ij}) + \sum_{k=1}^{K} \xi_{ik}\phi_k(t_{ij}) +
##' \epsilon_{ij},}{Y_ij = mu(t_ij) + sum_k xi_ik phi_k(t_ij) + e_ij,}
##' with uncorrelated scores \eqn{\xi_{ik}}{xi_ik} with mean 0 and variance
##' \eqn{\lambda_k}{lambda_k} and independent errors with variance
##' \eqn{\sigma^2}{sigma^2}. \eqn{\lambda_k}{lambda_k} and
##' \eqn{\phi_k}{phi_k} are the eigenvalues and \eqn{L^2}-orthonormal
##' eigenfunctions of the covariance operator of the smooth curves, i.e.
##' \eqn{\int G(s,t)\phi_k(t)\,dt = \lambda_k\phi_k(s)}{int G(s,t) phi_k(t) dt =
##' lambda_k phi_k(s)} for their covariance function \eqn{G(s,t)}. The
##' estimation steps are:
##' \enumerate{
##' \item \eqn{\mu(t)}{mu(t)} is estimated by a penalized spline smooth of all
##' observations.
##' \item \eqn{G(s,t)} is estimated by a penalized tensor product spline smooth of
##' the raw covariances of the centered observations. The diagonal, which contains
##' \eqn{\sigma^2}{sigma^2}, is left out.
##' \item The eigenvalue problem is solved with the integral replaced by the
##' trapezoidal rule. \eqn{K} is the smallest number of components whose
##' eigenvalues add up to more than \code{pve} times the sum of all positive
##' eigenvalues.
##' \item \eqn{\sigma^2}{sigma^2} is estimated by the average difference between
##' the raw variances and \eqn{\sum_{k \le K}\lambda_k\phi_k(t)^2}{sum_k lambda_k
##' phi_k(t)^2} over the middle half of the domain, or by zero if this is
##' negative. The variance of the components that are left out is part of this
##' estimate.
##' \item With \eqn{\Phi_i}{Phi_i} the matrix of eigenfunctions at the observed
##' points of curve \eqn{i} and \eqn{\Lambda = \mathrm{diag}(\lambda_1, \dots,
##' \lambda_K)}{Lambda = diag(lambda_1, ..., lambda_K)}, the scores are the best
##' linear unbiased predictors
##' \deqn{\hat\xi_i = (\Phi_i^\top\Phi_i + \sigma^2\Lambda^{-1})^{-1}
##' \Phi_i^\top(Y_i - \mu_i),}{xi_i = (Phi_i'Phi_i + sigma^2 Lambda^-1)^-1
##' Phi_i'(Y_i - mu_i),}
##' which are the conditional expectations of the scores for Gaussian data (Yao et
##' al., 2005).
##' }
##' See \code{vignette("fpca", package = "refund")} for a numerical illustration.
##' @param Y,ydata the user must supply either \code{Y}, a matrix of functions
##' observed on a regular grid, or a data frame \code{ydata} representing
##' irregularly observed functions. See Details.
##' @param Y.pred if desired, a matrix of functions to be approximated using
##' the FPC decomposition.
##' @param argvals the argument values of the function evaluations in \code{Y},
#'  defaults to a equidistant grid from 0 to 1.
##' @param random.int If \code{TRUE}, the mean is estimated by
##' \code{\link[gamm4]{gamm4}} with random intercepts, which
##' needs package \code{gamm4}. If \code{FALSE} (the default), the mean is estimated by \code{\link[mgcv]{gam}} treating all the
##' data as independent.
##' @param nbasis number of spline basis functions used for estimation of the
##' mean function (thin plate regression splines) and, for each of the two
##' margins, for bivariate smoothing of the covariance surface (tensor product
##' of cubic regression splines).
##' @param pve proportion of variance explained: used to choose the number of
##' principal components.
##' @param npc prespecified value for the number of principal components (if
##' given, this overrides \code{pve}).
##' @param var \code{TRUE} or \code{FALSE} indicating whether model-based
##' estimates for the variance of FPCA expansions should be computed.
##' @param simul logical: should critical values be estimated for simultaneous
##' confidence intervals?
##' @param sim.alpha 1 - coverage probability of the simultaneous intervals.
##' @param useSymm logical, indicating whether to smooth only the upper
##' triangular part of the naive covariance (when \code{cov.est.method==2}).
##' This can save computation time for large data sets, and allows for
##' covariance surfaces that are very peaked on the diagonal.
##' @param makePD logical: should positive definiteness be enforced for the
##' covariance surface estimate?
##' @param center logical: should an estimated mean function be subtracted from
##' \code{Y}? Set to \code{FALSE} if you have already demeaned the data using
##' your favorite mean function estimate.
##' @param cov.est.method covariance estimation method. If set to \code{1}, a
##' one-step method that applies a bivariate smooth to the \eqn{y(s_1)y(s_2)}
##' values. This can be very slow. If set to \code{2} (the default), a two-step
##' method that obtains a naive covariance estimate which is then smoothed.
##' @param integration quadrature method for numerical integration; only
##' \code{'trapezoidal'} is currently supported, any other value is an error.
##' The weights are computed by the internal helper \code{quadWeights()},
##' which also provides the trapezoidal weights of \code{\link{ff}},
##' \code{\link{lf}} and \code{\link{af}}; the default rule of those terms
##' (Simpson) is not available here.
##' @return An object of class \code{fpca} containing:
##' \item{Yhat}{FPC approximation (projection onto leading components)
##' of \code{Y.pred} if specified, or else of \code{Y}.}
##' \item{Y}{the observed data}\item{scores}{\eqn{n
##' \times npc} matrix of estimated FPC scores.} \item{mu}{estimated mean
##' function (or a vector of zeroes if \code{center==FALSE}).} \item{efunctions
##' }{\eqn{d \times npc} matrix of estimated eigenfunctions of the functional
##' covariance, i.e., the FPC basis functions, evaluated on \code{argvals}.
##' They are orthonormal in \eqn{L^2}: with \code{w} the trapezoidal
##' quadrature weights for \code{argvals}, \code{crossprod(efunctions * w,
##' efunctions)} is the identity matrix. See the section on scaling.}
##' \item{evalues}{estimated
##' eigenvalues of the covariance operator, i.e., variances of FPC scores.
##' Like the scores, they depend on the units of \code{argvals}.}
##' \item{npc }{number of FPCs: either the supplied \code{npc}, or the minimum
##' number of basis functions needed to explain proportion \code{pve} of the
##' variance in the observed curves.} \item{argvals}{argument values of
##' eigenfunction evaluations} \item{pve}{The percent variance explained by the returned number of PCs}\item{sigma2}{estimated measurement error
##' variance.} \item{diag.var}{diagonal elements of the covariance matrices for
##' each estimated curve.} \item{VarMats}{a list containing the estimated
##' covariance matrices for each curve in \code{Y}.} \item{crit.val}{estimated
##' critical values for constructing simultaneous confidence intervals.}
##' @section Scaling of eigenfunctions, eigenvalues and scores:
##' For every FPCA function in \pkg{refund} the returned components fit
##' together: \code{Yhat} equals \code{mu} plus \code{scores \%*\%
##' t(efunctions)} (for the multilevel functions: plus the visit means
##' \code{eta} and with one such term per level), and \code{evalues} are on
##' the scale of the variances of the columns of \code{scores}. The functions
##' differ, however, in how the product of scores and eigenfunctions is split
##' into its two factors, i.e. in the normalization of \code{efunctions}:
##' \describe{
##' \item{\code{\link{fpca.sc}}, \code{\link{mfpca.sc}}}{Evaluations of
##' eigen\emph{functions} that are orthonormal in \eqn{L^2}: with \code{w} the
##' trapezoidal quadrature weights for \code{argvals},
##' \code{crossprod(efunctions * w, efunctions)} is the identity, also on
##' non-equidistant grids. \code{evalues} are eigenvalues of the covariance
##' operator. Scores and \code{evalues} change with the units of
##' \code{argvals}: for a domain that is \eqn{c} times as long, \code{evalues}
##' are multiplied by \eqn{c}.}
##' \item{\code{\link{fpca.ssvd}}, \code{\link{fpca2s}}}{On an equidistant
##' grid with spacing \eqn{h}, each column of \code{efunctions} satisfies
##' \code{h * sum(efunctions[, k]^2) == 1}, a Riemann sum approximation of unit
##' \eqn{L^2} norm (exactly for \code{fpca.ssvd}, approximately for
##' \code{fpca2s} with \code{smooth = TRUE}, which smooths the singular
##' vectors after normalizing them). If the spacing of \code{argvals}
##' deviates by more than 5\% from its mean, the columns are instead scaled to
##' \code{sum(efunctions[, k]^2) == 1}, with a warning. \code{evalues} are the
##' sample variances of the scores.}
##' \item{\code{\link{fpca.face}}}{Orthonormal eigen\emph{vectors}:
##' \code{crossprod(efunctions)} is the identity and \code{evalues} are
##' eigenvalues of the smoothed covariance \emph{matrix}, whatever the values
##' of \code{argvals}.}
##' \item{\code{\link{mfpca.face}}, \code{\link{fpca.lfda}}}{With \eqn{J}
##' grid points, \code{crossprod(efunctions) / J} is the identity (unit mean
##' square), whatever the values of \code{argvals}; this is \eqn{L^2}
##' orthonormality for an equidistant grid on a domain of length one.
##' \code{evalues} are eigenvalues of the covariance matrix divided by
##' \eqn{J}.}
##' }
##' On an equidistant grid with \eqn{J} points and spacing \eqn{h} the
##' conventions differ only by constants: if \code{crossprod(efunctions)} is
##' \eqn{a} times the identity (\eqn{a = 1} for \code{fpca.face}, \eqn{a = J}
##' for \code{mfpca.face}), then \code{efunctions / sqrt(a * h)},
##' \code{scores * sqrt(a * h)} and \code{evalues * a * h} are on the scale
##' used by \code{fpca.sc}, up to the difference between a Riemann sum and the
##' trapezoidal rule. On non-equidistant grids no such conversion exists,
##' because vectors that are orthogonal as vectors are not orthogonal in
##' \eqn{L^2}; use \code{fpca.sc} or \code{mfpca.sc} if \eqn{L^2} eigenfunctions
##' are needed there.
##' @author Jeff Goldsmith \email{jeff.goldsmith@@columbia.edu}, Sonja Greven
##' \email{sonja.greven@@stat.uni-muenchen.de}, Lan Huo
##' \email{Lan.Huo@@nyumc.org}, Lei Huang \email{huangracer@@gmail.com}, and
##' Philip Reiss \email{phil.reiss@@nyumc.org}
##' @references Di, C., Crainiceanu, C., Caffo, B., and Punjabi, N. (2009).
##' Multilevel functional principal component analysis. \emph{Annals of Applied
##' Statistics}, 3, 458--488.
##'
##' Goldsmith, J., Greven, S., and Crainiceanu, C. (2013). Corrected confidence
##' bands for functional data using principal components. \emph{Biometrics},
##' 69(1), 41--51.
##'
##' Staniswalis, J. G., and Lee, J. J. (1998). Nonparametric regression
##' analysis of longitudinal data. \emph{Journal of the American Statistical
##' Association}, 93, 1403--1418.
##'
##' Yao, F., Mueller, H.-G., and Wang, J.-L. (2005). Functional data analysis
##' for sparse longitudinal data. \emph{Journal of the American Statistical
##' Association}, 100, 577--590.
##' @examples
##' \dontrun{
##' library(ggplot2)
##' library(reshape2)
##' data(cd4)
##'
##' Fit.MM = fpca.sc(cd4, var = TRUE, simul = TRUE)
##'
##' Fit.mu = data.frame(mu = Fit.MM$mu,
##'                     d = as.numeric(colnames(cd4)))
##' Fit.basis = data.frame(phi = Fit.MM$efunctions,
##'                        d = as.numeric(colnames(cd4)))
##'
##' ## for one subject, examine curve estimate, pointwise and simultaneous itervals
##' EX = 1
##' EX.MM = data.frame(fitted = Fit.MM$Yhat[EX,],
##'            ptwise.UB = Fit.MM$Yhat[EX,] + 1.96 * sqrt(Fit.MM$diag.var[EX,]),
##'            ptwise.LB = Fit.MM$Yhat[EX,] - 1.96 * sqrt(Fit.MM$diag.var[EX,]),
##'            simul.UB = Fit.MM$Yhat[EX,] + Fit.MM$crit.val[EX] * sqrt(Fit.MM$diag.var[EX,]),
##'            simul.LB = Fit.MM$Yhat[EX,] - Fit.MM$crit.val[EX] * sqrt(Fit.MM$diag.var[EX,]),
##'            d = as.numeric(colnames(cd4)))
##'
##' ## plot data for one subject, with curve and interval estimates
##' EX.MM.m = melt(EX.MM, id = 'd')
##' ggplot(EX.MM.m, aes(x = d, y = value, group = variable, color = variable, linetype = variable)) +
##'   geom_path() +
##'   scale_linetype_manual(values = c(fitted = 1, ptwise.UB = 2,
##'                         ptwise.LB = 2, simul.UB = 3, simul.LB = 3)) +
##'   scale_color_manual(values = c(fitted = 1, ptwise.UB = 2,
##'                      ptwise.LB = 2, simul.UB = 3, simul.LB = 3)) +
##'   labs(x = 'Months since seroconversion', y = 'Total CD4 Cell Count')
##'
##' ## plot estimated mean function
##' ggplot(Fit.mu, aes(x = d, y = mu)) + geom_path() +
##'   labs(x = 'Months since seroconversion', y = 'Total CD4 Cell Count')
##'
##' ## plot the first two estimated basis functions
##' Fit.basis.m = melt(Fit.basis, id = 'd')
##' ggplot(subset(Fit.basis.m, variable %in% c('phi.1', 'phi.2')), aes(x = d,
##' y = value, group = variable, color = variable)) + geom_path()
##'
##' ## input a dataframe instead of a matrix
##' nid <- 20
##' nobs <- sample(10:20, nid, rep=TRUE)
##' ydata <- data.frame(
##'     .id = rep(1:nid, nobs),
##'     .index = round(runif(sum(nobs), 0, 1), 3))
##' ydata$.value <- unlist(tapply(ydata$.index,
##'                               ydata$.id,
##'                               function(x)
##'                                   runif(1, -.5, .5) +
##'                                   dbeta(x, runif(1, 6, 8), runif(1, 3, 5))
##'                               )
##'                        )
##'
##' Fit.MM = fpca.sc(ydata=ydata, var = TRUE, simul = FALSE)
##'
##' }
##' @export
##' @importFrom Matrix nearPD Matrix t as.matrix
##' @importFrom mgcv gam predict.gam
fpca.sc <- function(
  Y = NULL,
  ydata = NULL,
  Y.pred = NULL,
  argvals = NULL,
  random.int = FALSE,
  nbasis = 10,
  pve = 0.99,
  npc = NULL,
  var = FALSE,
  simul = FALSE,
  sim.alpha = 0.95,
  useSymm = FALSE,
  makePD = FALSE,
  center = TRUE,
  cov.est.method = 2,
  integration = "trapezoidal"
) {
  stopifnot((!is.null(Y) && is.null(ydata)) || (is.null(Y) && !is.null(ydata)))
  if (!identical(integration, "trapezoidal")) {
    stop("fpca.sc: only integration = \"trapezoidal\" is supported.")
  }
  if (center && random.int) check_suggested("gamm4", "random.int = TRUE")

  # if data.frame version of ydata is provided
  sparseOrNongrid <- !is.null(ydata)
  if (sparseOrNongrid) {
    stopifnot(ncol(ydata) == 3)
    stopifnot(c(".id", ".index", ".value") == colnames(ydata))
    stopifnot(is.null(argvals))
    Y = irreg2mat(ydata)
    argvals = sort(unique(ydata$.index))
  }

  if (is.null(Y.pred)) Y.pred = Y
  D = NCOL(Y)
  I = NROW(Y)
  I.pred = NROW(Y.pred)

  if (is.null(argvals)) argvals = seq(0, 1, length = D)

  d.vec = rep(argvals, each = I)
  id = rep(1:I, rep(D, I))

  if (center) {
    if (random.int) {
      ri_data <- data.frame(y = as.vector(Y), d.vec = d.vec, id = factor(id))
      gam0 = gamm4::gamm4(
        y ~ s(d.vec, k = nbasis),
        random = ~ (1 | id),
        data = ri_data
      )$gam
      rm(ri_data)
    } else gam0 = gam(as.vector(Y) ~ s(d.vec, k = nbasis))
    mu = predict(gam0, newdata = data.frame(d.vec = argvals))
    Y.tilde = Y - matrix(mu, I, D, byrow = TRUE)
  } else {
    Y.tilde = Y
    mu = rep(0, D)
  }

  if (cov.est.method == 2) {
    # smooth raw covariance estimate
    cov.sum = cov.count = cov.mean = matrix(0, D, D)
    for (i in 1:I) {
      obs.points = which(!is.na(Y[i, ]))
      cov.count[obs.points, obs.points] = cov.count[obs.points, obs.points] +
        1
      cov.sum[obs.points, obs.points] = cov.sum[obs.points, obs.points] +
        tcrossprod(Y.tilde[i, obs.points])
    }
    G.0 = ifelse(cov.count == 0, NA, cov.sum / cov.count)
    diag.G0 = diag(G.0)
    diag(G.0) = NA
    if (!useSymm) {
      row.vec = rep(argvals, each = D)
      col.vec = rep(argvals, D)
      npc.0 = matrix(
        predict(
          gam(
            as.vector(G.0) ~ te(row.vec, col.vec, k = nbasis),
            weights = as.vector(cov.count)
          ),
          newdata = data.frame(row.vec = row.vec, col.vec = col.vec)
        ),
        D,
        D
      )
      npc.0 = (npc.0 + t(npc.0)) / 2
    } else {
      use <- upper.tri(G.0, diag = TRUE)
      use[2, 1] <- use[ncol(G.0), ncol(G.0) - 1] <- TRUE
      usecov.count <- cov.count
      usecov.count[2, 1] <- usecov.count[ncol(G.0), ncol(G.0) - 1] <- 0
      usecov.count <- as.vector(usecov.count)[use]
      use <- as.vector(use)
      vG.0 <- as.vector(G.0)[use]
      row.vec <- rep(argvals, each = D)[use]
      col.vec <- rep(argvals, times = D)[use]
      mCov <- gam(
        vG.0 ~ te(row.vec, col.vec, k = nbasis),
        weights = usecov.count
      )
      npc.0 <- matrix(NA, D, D)
      spred <- rep(argvals, each = D)[upper.tri(npc.0, diag = TRUE)]
      tpred <- rep(argvals, times = D)[upper.tri(npc.0, diag = TRUE)]
      smVCov <- predict(
        mCov,
        newdata = data.frame(row.vec = spred, col.vec = tpred)
      )
      npc.0[upper.tri(npc.0, diag = TRUE)] <- smVCov
      npc.0[lower.tri(npc.0)] <- t(npc.0)[lower.tri(npc.0)]
    }
  } else if (cov.est.method == 1) {
    # smooth y(s1)y(s2) values to obtain covariance estimate
    row.vec = col.vec = G.0.vec = c()
    cov.sum = cov.count = cov.mean = matrix(0, D, D)
    for (i in 1:I) {
      obs.points = which(!is.na(Y[i, ]))
      temp = tcrossprod(Y.tilde[i, obs.points])
      diag(temp) = NA
      row.vec = c(row.vec, rep(argvals[obs.points], each = length(obs.points)))
      col.vec = c(col.vec, rep(argvals[obs.points], length(obs.points)))
      G.0.vec = c(G.0.vec, as.vector(temp))
      # still need G.O raw to calculate to get the raw to get the diagonal
      cov.count[obs.points, obs.points] = cov.count[obs.points, obs.points] +
        1
      cov.sum[obs.points, obs.points] = cov.sum[obs.points, obs.points] +
        tcrossprod(Y.tilde[i, obs.points])
    }
    row.vec.pred = rep(argvals, each = D)
    col.vec.pred = rep(argvals, D)
    npc.0 = matrix(
      predict(
        gam(G.0.vec ~ te(row.vec, col.vec, k = nbasis)),
        newdata = data.frame(row.vec = row.vec.pred, col.vec = col.vec.pred)
      ),
      D,
      D
    )
    npc.0 = (npc.0 + t(npc.0)) / 2
    G.0 = ifelse(cov.count == 0, NA, cov.sum / cov.count)
    diag.G0 = diag(G.0)
  }

  if (makePD) {
    npc.0 <- {
      tmp <- Matrix::nearPD(
        npc.0,
        corr = FALSE,
        keepDiag = FALSE,
        do2eigen = TRUE,
        trace = TRUE
      )
      as.matrix(tmp$mat)
    }
  }
  ### numerical integration for calculation of eigenvalues (see Ramsay & Silverman,
  ### Chapter 8)
  w <- quadWeights(argvals, method = integration)
  Wsqrt <- diag(sqrt(w))
  Winvsqrt <- diag(1 / (sqrt(w)))
  V <- Wsqrt %*% npc.0 %*% Wsqrt
  evalues = eigen(V, symmetric = TRUE, only.values = TRUE)$values
  ###
  evalues = replace(evalues, which(evalues <= 0), 0)
  per <- cumsum(evalues) / sum(evalues)
  npc = ifelse(is.null(npc), min(which(per > pve)), npc)
  efunctions = matrix(
    Winvsqrt %*% eigen(V, symmetric = TRUE)$vectors[, seq(len = npc)],
    nrow = D,
    ncol = npc
  )
  evalues = eigen(V, symmetric = TRUE, only.values = TRUE)$values[1:npc] # use correct matrix for eigenvalue problem
  pve = per[npc]
  cov.hat = efunctions %*%
    tcrossprod(diag(evalues, nrow = npc, ncol = npc), efunctions)
  ### numerical integration for estimation of sigma2
  T.len <- argvals[D] - argvals[1] # total interval length
  T1.min <- min(which(argvals >= argvals[1] + 0.25 * T.len)) # left bound of narrower interval T1
  T1.max <- max(which(argvals <= argvals[D] - 0.25 * T.len)) # right bound of narrower interval T1
  DIAG = (diag.G0 - diag(cov.hat))[T1.min:T1.max] # function values
  w2 <- quadWeights(argvals[T1.min:T1.max], method = integration)
  sigma2 <- max(weighted.mean(DIAG, w = w2, na.rm = TRUE), 0)

  ####
  D.inv = diag(1 / evalues, nrow = npc, ncol = npc)
  Z = efunctions
  Y.tilde = Y.pred - matrix(mu, I.pred, D, byrow = TRUE)
  Yhat = matrix(0, nrow = I.pred, ncol = D)
  rownames(Yhat) = rownames(Y.pred)
  colnames(Yhat) = colnames(Y.pred)
  scores = matrix(NA, nrow = I.pred, ncol = npc)
  VarMats = vector("list", I.pred)
  for (i in 1:I.pred) VarMats[[i]] = matrix(NA, nrow = D, ncol = D)
  diag.var = matrix(NA, nrow = I.pred, ncol = D)
  crit.val = rep(0, I.pred)
  for (i.subj in 1:I.pred) {
    obs.points = which(!is.na(Y.pred[i.subj, ]))
    if (sigma2 == 0 & length(obs.points) < npc)
      stop(
        "Measurement error estimated to be zero and there are fewer observed points than PCs; scores cannot be estimated."
      )
    Zcur = matrix(Z[obs.points, ], nrow = length(obs.points), ncol = dim(Z)[2])
    ZtZ_sD.inv = solve(crossprod(Zcur) + sigma2 * D.inv)
    scores[i.subj, ] = ZtZ_sD.inv %*% t(Zcur) %*% (Y.tilde[i.subj, obs.points])
    Yhat[i.subj, ] = t(as.matrix(mu)) + scores[i.subj, ] %*% t(efunctions)
    if (var) {
      VarMats[[i.subj]] = sigma2 * Z %*% ZtZ_sD.inv %*% t(Z)
      diag.var[i.subj, ] = diag(VarMats[[i.subj]])
      if (simul & sigma2 != 0) {
        norm.samp = mvrnorm(2500, mu = rep(0, D), Sigma = VarMats[[i.subj]]) /
          matrix(
            sqrt(diag(VarMats[[i.subj]])),
            nrow = 2500,
            ncol = D,
            byrow = TRUE
          )
        crit.val[i.subj] = quantile(apply(abs(norm.samp), 1, max), sim.alpha)
      }
    }
  }

  ret.objects = c(
    "Yhat",
    "Y",
    "scores",
    "mu",
    "efunctions",
    "evalues",
    "npc",
    "argvals",
    "pve",
    "sigma2"
  )
  if (var) {
    ret.objects = c(ret.objects, "diag.var", "VarMats")
    if (simul) ret.objects = c(ret.objects, "crit.val")
  }
  ret = lapply(1:length(ret.objects), function(u) get(ret.objects[u]))
  names(ret) = ret.objects
  class(ret) = "fpca"
  return(ret)
}
