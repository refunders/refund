#' Multilevel FoSR using a Gibbs sampler and Wishart prior
#'
#' Fitting function for function-on-scalar regression for multilevel data.
#' This function estimates model parameters using a Gibbs sampler and estimates
#' the residual covariance surface using a Wishart prior.
#'
#' The model for curve j of subject i is \eqn{Y_{ij}(t) = x_{ij}^T \beta(t) +
#' b_i(t) + e_{ij}(t)}{Y_ij(t) = x_ij' beta(t) + b_i(t) + e_ij(t)}. Covariates can
#' vary within subjects.
#'
#' @param formula a formula indicating the structure of the proposed model.
#' @param Kt number of spline basis functions used to estimate coefficient functions
#' @param data an optional data frame, list or environment containing the
#' variables in the model. If not found in data, the variables are taken from
#' environment(formula), typically the environment from which the function is
#' called.
#' @param N.iter number of iterations used in the Gibbs sampler
#' @param N.burn number of iterations discarded as burn-in
#' @param alpha tuning parameter balancing second-derivative penalty and
#' zeroth-derivative penalty (alpha = 0 is all second-derivative penalty)
#' @param Az hyperparameter for inverse gamma controlling variance of spline terms
#' for subject-level effects
#' @param Bz hyperparameter for inverse gamma controlling variance of spline terms
#' for subject-level effects
#' @param Aw hyperparameter for inverse gamma controlling variance of spline terms
#' for population-level effects
#' @param Bw hyperparameter for inverse gamma controlling variance of spline terms
#' for population-level effects
#' @param v hyperparameter for inverse Wishart prior on residual covariance
#' @param SEED seed value to start the sampler; ensures reproducibility
#' @param verbose logical defaulting to \code{TRUE} -- should updates on progress be printed?
#'
#' @references
#' Goldsmith, J., Kitago, T. (2016).
#' Assessing Systematic Effects of Stroke on Motor Control using Hierarchical
#' Function-on-Scalar Regression. \emph{Journal of the Royal Statistical Society:
#' Series C}, 65 215-236.
#'
#' @author Jeff Goldsmith \email{ajg2202@@cumc.columbia.edu}
#' @importFrom splines bs
#' @return A list of class \code{"fosr"} containing posterior mean estimates
#'   (\code{beta.hat}), credible bounds (\code{beta.UB}, \code{beta.LB}),
#'   and fitted values (\code{Yhat}, fixed plus random effects) with one row per
#'   curve, in the order of the rows of the data.
#' @importFrom MASS mvrnorm
#' @importFrom stats rWishart
#' @export
#'
gibbs_mult_wish = function(
  formula,
  Kt = 5,
  data = NULL,
  verbose = TRUE,
  N.iter = 5000,
  N.burn = 1000,
  alpha = .1,
  Az = NULL,
  Bz = NULL,
  Aw = NULL,
  Bw = NULL,
  v = NULL,
  SEED = NULL
) {
  call <- match.call()
  ## Response, fixed and random effect design matrices for the complete rows,
  ## sorted into contiguous blocks of subjects. Results are returned in the
  ## original order of the rows.
  design = multilevel_data(formula, data)
  Y = design$Y
  W.des = design$X
  Z.des = design$Z
  SUBJ = design$subject

  if (!is.null(SEED)) {
    set.seed(SEED)
  }

  I = dim(Z.des)[2]
  D = dim(Y)[2]
  Ji = as.numeric(apply(Z.des, 2, sum))
  IJ = sum(Ji)
  p = dim(W.des)[2]

  ## bspline basis and penalty matrix
  Theta = bs(1:D, df = Kt, intercept = TRUE, degree = 3)

  diff0 = diag(1, D, D)
  diff2 = matrix(
    rep(c(1, -2, 1, rep(0, D - 2)), D - 2)[1:((D - 2) * D)],
    D - 2,
    D,
    byrow = TRUE
  )
  P0 = t(Theta) %*% t(diff0) %*% diff0 %*% Theta
  P2 = t(Theta) %*% t(diff2) %*% diff2 %*% Theta
  P.mat = alpha * P0 + (1 - alpha) * P2

  ## Hierarchically centred model for curve j of subject i:
  ##   Y_ij = Theta (BZ_i + BW Xi_ij) + e_ij, e_ij ~ N(0, Sigma),
  ##   BZ_i ~ N(BW W_i, (lambda P)^-1),
  ## for subject means W_i of the covariates and deviations Xi_ij from them.
  ## Terms with sum_j Xi_ij = 0 are omitted in the updates below.
  X.split = split_design(W.des, SUBJ)
  Wi = X.split$between
  Xi = X.split$within

  ## data organization; these computations only need to be done once
  Y.vec = as.vector(t(Y))
  IIP = kronecker(diag(1, I, I), P.mat)
  WIk = kronecker(Wi, diag(1, Kt, Kt))
  tWIW = t(WIk) %*% IIP %*% WIk
  tWI = t(WIk) %*% IIP
  XitXi = crossprod(Xi)
  YtXi = crossprod(Y, Xi)

  ## initial estimation and hyperparameter choice
  mu.q.BZ = matrix(NA, nrow = Kt, ncol = I)
  for (subj in 1:I) {
    mu.q.BZ[, subj] = solve(kronecker(Ji[subj], t(Theta) %*% Theta)) %*%
      t(kronecker(rep(1, Ji[subj]), Theta)) %*%
      (as.vector(t(Y[which(SUBJ == subj), ])))
  }
  vec.BZ = as.vector(mu.q.BZ)

  inv.BW = solve(tWIW + kronecker(XitXi, t(Theta) %*% Theta))
  vec.BW = inv.BW %*% tWI %*% vec.BZ + inv.BW %*% as.vector(t(Theta) %*% YtXi)
  mu.q.BW = matrix(vec.BW, Kt, p)

  Yhat = as.matrix((Z.des %*% t(mu.q.BZ) + Xi %*% t(mu.q.BW)) %*% t(Theta))

  if (is.null(v)) {
    fpca.temp = fpca.sc(Y = Y - Yhat, pve = .95, var = TRUE)
    cov.hat = fpca.temp$efunctions %*%
      tcrossprod(
        diag(
          fpca.temp$evalues,
          nrow = length(fpca.temp$evalues),
          ncol = length(fpca.temp$evalues)
        ),
        fpca.temp$efunctions
      )
    cov.hat = cov.hat + diag(fpca.temp$sigma2, D, D)
    Psi = cov.hat * IJ
  } else {
    Psi = diag(v, D, D)
  }

  v = ifelse(is.null(v), IJ, v)
  inv.sig = solve(Psi / v)

  Az = ifelse(is.null(Az), I * Kt / 2, Az)
  Bz = b.q.lambda.BZ = ifelse(
    is.null(Bz),
    .5 *
      sum(diag(
        (t(mu.q.BZ) - Wi %*% t(mu.q.BW)) %*%
          P.mat %*%
          t(t(mu.q.BZ) - Wi %*% t(mu.q.BW))
      )),
    Bz
  )

  Aw = ifelse(is.null(Aw), Kt / 2, Aw)
  if (is.null(Bw)) {
    Bw = b.q.lambda.BW = sapply(
      1:p,
      function(u)
        max(1, .5 * sum(diag(t(mu.q.BW[, u]) %*% P.mat %*% (mu.q.BW[, u]))))
    )
  } else {
    Bw = b.q.lambda.BW = rep(Bw, p)
  }

  ## matrices to store within-iteration estimates
  BW = array(NA, c(Kt, p, N.iter))
  BW[,, 1] = bw = matrix(rnorm(Kt * p, 0, 10), Kt, p)
  BZ = array(NA, c(Kt, I, N.iter))
  BZ[,, 1] = bz = matrix(rnorm(Kt * I, 0, 10), Kt, I)
  INV.SIG = array(NA, c(D, D, N.iter))
  INV.SIG[,, 1] = inv.sig = diag(10, D, D)
  LAMBDA.BW = matrix(NA, nrow = N.iter, ncol = p)
  LAMBDA.BW[1, ] = lambda.bw = runif(p, .1, 10)
  LAMBDA.BZ = rep(NA, N.iter)
  LAMBDA.BZ[1] = lambda.ranef = runif(1, .1, 10)

  y.post = array(NA, dim = c(IJ, D, (N.iter - N.burn)))

  if (verbose) {
    cat("Beginning Sampler \n")
  }

  for (i in 1:N.iter) {
    ###############################################################
    ## update b-spline parameters for subject random effects
    ###############################################################

    for (subj in 1:I) {
      t.designmat.Z = t(kronecker(rep(1, Ji[subj]), Theta))

      sigma = solve(
        t.designmat.Z %*%
          kronecker(diag(1, Ji[subj], Ji[subj]), inv.sig) %*%
          t(t.designmat.Z) +
          (lambda.ranef) * P.mat
      )
      mu = sigma %*%
        (t.designmat.Z %*%
          kronecker(diag(1, Ji[subj], Ji[subj]), inv.sig) %*%
          (as.vector(t(Y[which(SUBJ == subj), ]))) +
          ((lambda.ranef) * P.mat) %*% bw %*% (Wi[subj, ]))

      bz[, subj] = matrix(
        mvrnorm(1, mu = mu, Sigma = sigma),
        nrow = Kt,
        ncol = 1
      )
    }
    ranef.cur = Z.des %*% t(bz) %*% t(Theta)

    ###############################################################
    ## update b-spline parameters for fixed effects
    ###############################################################

    sigma = solve(
      kronecker(diag(lambda.bw, p, p), P.mat) +
        ((lambda.ranef) * tWIW) +
        kronecker(XitXi, t(Theta) %*% inv.sig %*% Theta)
    )
    mu = sigma %*%
      ((lambda.ranef) *
        tWI %*% as.vector(bz) +
        as.vector(t(Theta) %*% inv.sig %*% YtXi))

    bw = matrix(mvrnorm(1, mu = mu, Sigma = sigma), nrow = Kt, ncol = p)

    beta.cur = t(bw) %*% t(Theta)

    ###############################################################
    ## update inverse covariance matrix
    ###############################################################

    Y.cur = ranef.cur + Xi %*% beta.cur
    resid.cur = Y - Y.cur
    inv.sig = rWishart(1, v + IJ, solve(Psi + t(resid.cur) %*% resid.cur))[,, 1]

    ###############################################################
    ## update variance components
    ###############################################################

    ## lambda for beta's
    for (term in 1:p) {
      a.post = Aw + Kt / 2
      b.post = Bw[term] + 1 / 2 * bw[, term] %*% P.mat %*% bw[, term]
      lambda.bw[term] = rgamma(1, a.post, b.post)
    }

    ## lambda for random effects
    a.post = Az + I * Kt / 2
    b.post = Bz +
      .5 *
        sum(sapply(
          1:I,
          function(u)
            (t(bz[, u]) - Wi[u, ] %*% t(bw)) %*%
              P.mat %*%
              t(t(bz[, u]) - Wi[u, ] %*% t(bw))
        ))
    lambda.ranef = rgamma(1, a.post, b.post)

    ###############################################################
    ## save this iteration's parameters
    ###############################################################

    BW[,, i] = as.matrix(bw)
    BZ[,, i] = as.matrix(bz)

    INV.SIG[,, i] = inv.sig
    LAMBDA.BW[i, ] = lambda.bw
    LAMBDA.BZ[i] = lambda.ranef

    if (i > N.burn) {
      y.post[,, i - N.burn] = Y.cur
    }

    if (verbose) {
      if (round(i %% (N.iter / 10)) == 0) {
        cat(".")
      }
    }
  }

  ###############################################################
  ## compute posteriors for this dataset
  ###############################################################

  ## main effects
  beta.post = array(NA, dim = c(p, D, (N.iter - N.burn)))
  for (n in 1:(N.iter - N.burn)) {
    beta.post[,, n] = t(BW[,, n + N.burn]) %*% t(Theta)
  }
  beta.pm = apply(beta.post, c(1, 2), mean)
  beta.LB = apply(beta.post, c(1, 2), quantile, c(.025))
  beta.UB = apply(beta.post, c(1, 2), quantile, c(.975))

  ## random effects
  b.pm = matrix(NA, nrow = I, ncol = D)
  for (i in 1:I) {
    b.post = matrix(NA, nrow = (N.iter - N.burn), ncol = D)
    for (n in 1:(N.iter - N.burn)) {
      b.post[n, ] = BZ[, i, n + N.burn] %*% t(Theta)
    }
    b.pm[i, ] = apply(b.post, 2, mean)
  }

  ## covariance matrix
  sig.pm = solve(apply(INV.SIG, c(1, 2), mean))

  ## export fitted values
  fixef.pm = W.des %*% beta.pm
  ranef.pm = Z.des %*% b.pm
  Yhat = apply(y.post, c(1, 2), mean)

  data = if (is.null(data)) {
    design$frame
  } else {
    data
  }

  ret = list(
    beta.pm,
    beta.UB,
    beta.LB,
    restore_rows(Yhat, design),
    design$terms,
    data
  )
  names(ret) = c("beta.hat", "beta.UB", "beta.LB", "Yhat", "terms", "data")
  class(ret) = "fosr"
  ret
}

###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
