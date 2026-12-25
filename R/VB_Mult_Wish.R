#' Multilevel FoSR using Variational Bayes and Wishart prior
#'
#' Fitting function for function-on-scalar regression for cross-sectional data.
#' This function estimates model parameters using VB and estimates
#' the residual covariance surface using a Wishart prior. If prior hyperparameters
#' are \code{NULL} they are estimated using the data.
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
#' @param alpha tuning parameter balancing second-derivative penalty and
#' zeroth-derivative penalty (alpha = 0 is all second-derivative penalty)
#' @param min.iter minimum number of iterations of VB algorithm
#' @param max.iter maximum number of iterations of VB algorithm
#' @param Az hyperparameter for inverse gamma controlling variance of spline terms
#' for subject-level effects
#' @param Bz hyperparameter for inverse gamma controlling variance of spline terms
#' for subject-level effects
#' @param Aw hyperparameter for inverse gamma controlling variance of spline terms
#' for population-level effects
#' @param Bw hyperparameter for inverse gamma controlling variance of spline terms
#' for population-level effects
#' @param v hyperparameter for inverse Wishart prior on residual covariance
#' @param verbose logical defaulting to \code{TRUE} -- should updates on progress be printed?
#'
#' @references
#' Goldsmith, J., Kitago, T. (2016).
#' Assessing Systematic Effects of Stroke on Motor Control using Hierarchical
#' Function-on-Scalar Regression. \emph{Journal of the Royal Statistical Society:
#' Series C}, 65 215-236.
#'
#' @return A list of class \code{"fosr"} containing estimated coefficient
#'   functions (\code{beta.hat}), credible bounds (\code{beta.UB},
#'   \code{beta.LB}), and fitted values (\code{Yhat}, fixed plus random effects)
#'   with one row per curve, in the order of the rows of the data.
#' @author Jeff Goldsmith \email{ajg2202@@cumc.columbia.edu}
#' @importFrom splines bs
#' @export
#'
vb_mult_wish = function(
  formula,
  data = NULL,
  verbose = TRUE,
  Kt = 5,
  alpha = .1,
  min.iter = 10,
  max.iter = 50,
  Az = NULL,
  Bz = NULL,
  Aw = NULL,
  Bw = NULL,
  v = NULL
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

  sigma.q.BZ = vector("list", I)

  lpxq = c(0, 1)
  j = 2

  if (verbose) {
    cat("Beginning Algorithm \n")
  }

  while (
    (j < (min.iter + 2) | (lpxq[j] - lpxq[j - 1]) > 1.0E-1) & (j < max.iter)
  ) {
    ###############################################################
    ## update b-spline parameters for subject random effects
    ###############################################################

    for (subj in 1:I) {
      t.designmat.Z = t(kronecker(rep(1, Ji[subj]), Theta))

      sigma.q.BZ[[subj]] = solve(
        t.designmat.Z %*%
          kronecker(diag(1, Ji[subj], Ji[subj]), inv.sig) %*%
          t(t.designmat.Z) +
          ((Az + I * Kt / 2) / b.q.lambda.BZ) * P.mat
      )
      mu.q.BZ[, subj] = sigma.q.BZ[[subj]] %*%
        (t.designmat.Z %*%
          kronecker(diag(1, Ji[subj], Ji[subj]), inv.sig) %*%
          (as.vector(t(Y[which(SUBJ == subj), ]))) +
          (((Az + I * Kt / 2) / b.q.lambda.BZ) * P.mat) %*%
            mu.q.BW %*%
            (Wi[subj, ]))
    }

    ranef.cur = as.matrix(Z.des %*% t(mu.q.BZ) %*% t(Theta))

    ###############################################################
    ## update b-spline parameters for fixed effects
    ###############################################################

    sigma.q.BW = solve(
      (((Az + I * Kt / 2) / b.q.lambda.BZ) * tWIW) +
        kronecker(XitXi, t(Theta) %*% inv.sig %*% Theta) +
        kronecker(diag((Aw + Kt / 2) / b.q.lambda.BW, p, p), P.mat)
    )
    mu.q.BW = matrix(
      sigma.q.BW %*%
        (((Az + I * Kt / 2) / b.q.lambda.BZ) * tWI %*% as.vector(mu.q.BZ) +
          as.vector(t(Theta) %*% inv.sig %*% YtXi)),
      nrow = Kt,
      ncol = p
    )

    beta.cur = t(mu.q.BW) %*% t(Theta)

    ###############################################################
    ## update inverse covariance matrix
    ###############################################################

    T.BZ.Z = Theta %*% mu.q.BZ %*% t(Z.des)
    within.cur = Xi %*% beta.cur
    Y.between = Y - within.cur
    ## Var(BW Xi_ij), summed over curves
    var.within = matrix(0, Kt, Kt)
    for (k in 1:p) {
      for (l in 1:p) {
        var.within = var.within +
          XitXi[k, l] *
            sigma.q.BW[(Kt * (k - 1) + 1):(Kt * k), (Kt * (l - 1) + 1):(Kt * l)]
      }
    }

    mu.q.v = v + IJ
    mu.q.Psi = Psi +
      t(Y.between) %*% Y.between -
      t(Y.between) %*% t(T.BZ.Z) -
      T.BZ.Z %*% Y.between +
      T.BZ.Z %*% t(T.BZ.Z) +
      matrix(
        apply(
          sapply(
            1:I,
            function(u) Ji[u] * Theta %*% sigma.q.BZ[[u]] %*% t(Theta)
          ),
          1,
          sum
        ),
        D,
        D
      ) +
      Theta %*% var.within %*% t(Theta)

    inv.sig = solve(mu.q.Psi / mu.q.v)

    ###############################################################
    ## update variance components
    ###############################################################

    ## lambda for fixed effects
    for (term in 1:dim(W.des)[2]) {
      b.q.lambda.BW[term] = Bw[term] +
        .5 *
          (t(mu.q.BW[, term]) %*%
            P.mat %*%
            mu.q.BW[, term] +
            sum(diag(
              P.mat %*%
                sigma.q.BW[
                  (Kt * (term - 1) + 1):(Kt * term),
                  (Kt * (term - 1) + 1):(Kt * term)
                ]
            )))
    }

    ## lambda for random effects
    trace.temp = sapply(
      1:dim(W.des)[2],
      function(p)
        sum(diag(
          P.mat %*%
            sigma.q.BW[(Kt * (p - 1) + 1):(Kt * p), (Kt * (p - 1) + 1):(Kt * p)]
        ))
    )
    b.q.lambda.BZ = as.numeric(
      Bz +
        .5 *
          sum(sapply(1:I, function(u) {
            mu.q.BZ[, u] %*%
              P.mat %*%
              mu.q.BZ[, u] +
              sum(diag(P.mat %*% sigma.q.BZ[[u]])) -
              2 * Wi[u, ] %*% t(mu.q.BW) %*% P.mat %*% mu.q.BZ[, u] +
              Wi[u, ] %*% t(mu.q.BW) %*% P.mat %*% mu.q.BW %*% (Wi[u, ]) +
              Wi[u, ] %*% diag(trace.temp, p, p) %*% (Wi[u, ])
          }))
    )

    ###############################################################
    ## lower bound
    ###############################################################

    curlpxq = .5 *
      sum(sapply(1:I, function(u) det(sigma.q.BZ[[u]]))) +
      .5 *
        sum(sapply(
          1:p,
          function(u)
            det(sigma.q.BW[
              (Kt * (p - 1) + 1):(Kt * p),
              (Kt * (p - 1) + 1):(Kt * p)
            ])
        )) -
      (Az + (I * Kt) / 2) * log(b.q.lambda.BZ) -
      (Aw + Kt / 2) * sum(b.q.lambda.BW) -
      (v + IJ) / 2 * log(det(mu.q.Psi))
    lpxq = c(lpxq, curlpxq)
    j = j + 1

    if (verbose) {
      cat(".")
    }
  }

  lpxq = lpxq[-(1:2)]

  ## compute CI for fixed effects
  beta.sd = beta.LB = beta.UB = matrix(NA, nrow = p, ncol = D)
  for (i in 1:p) {
    beta.sd[i, ] = sqrt(diag(
      (Theta) %*%
        sigma.q.BW[(Kt * (i - 1) + 1):(Kt * i), (Kt * (i - 1) + 1):(Kt * i)] %*%
        t(Theta)
    ))
    beta.LB[i, ] = beta.cur[i, ] - 1.96 * beta.sd[i, ]
    beta.UB[i, ] = beta.cur[i, ] + 1.96 * beta.sd[i, ]
  }

  ## convert objects from spam to matrix
  beta.cur = as.matrix(beta.cur)

  ## export fitted values
  Yhat.fixed = W.des %*% beta.cur
  Yhat = ranef.cur + Xi %*% beta.cur

  ## export various r2 values
  r2.f = 1 - (sum((Y - Yhat.fixed)^2) / (IJ * D)) / (sum((Y)^2) / (IJ * D))
  r2.fr = 1 - (sum((Y - Yhat)^2) / (IJ * D)) / (sum((Y)^2) / (IJ * D))

  ret = list(beta.cur, beta.UB, beta.LB, Yhat)
  names(ret) = c("beta.pm", "beta.UB", "beta.LB", "Yhat")

  data = if (is.null(data)) {
    design$frame
  } else {
    data
  }

  ret = list(
    beta.cur,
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
