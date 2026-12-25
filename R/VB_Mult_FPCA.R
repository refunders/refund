#' Multilevel FoSR using Variational Bayes and FPCA
#'
#' Fitting function for function-on-scalar regression for multilevel data.
#' This function estimates model parameters using a VB and estimates
#' the residual covariance surface using FPCA.
#'
#' @param formula a formula indicating the structure of the proposed model.
#' @param Kt number of spline basis functions used to estimate coefficient functions
#' @param Kp number of FPCA basis functions to be estimated
#' @param data an optional data frame, list or environment containing the
#' variables in the model. If not found in data, the variables are taken from
#' environment(formula), typically the environment from which the function is
#' called.
#' @param alpha tuning parameter balancing second-derivative penalty and
#' zeroth-derivative penalty (alpha = 0 is all second-derivative penalty)
#' @param verbose logical defaulting to \code{TRUE} -- should updates on progress be printed?
#' @param argvals not currently implemented
#' @param min.iter minimum number of iterations of the VB algorithm
#' @param max.iter maximum number of iterations of the VB algorithm, with a
#' warning if it is reached without convergence
#' @param tol convergence tolerance, see \code{\link{bayes_fosr}}.
#' \code{min.iter = 9, tol = Inf} gives the 9 iterations that were always used
#' in earlier versions, but not the same results, because updates of the
#' variances were corrected
#'
#' @references
#' Goldsmith, J., Kitago, T. (2016).
#' Assessing Systematic Effects of Stroke on Motor Control using Hierarchical
#' Function-on-Scalar Regression. \emph{Journal of the Royal Statistical Society:
#' Series C}, 65 215-236.
#'
#' @return A list of class \code{"fosr"} containing estimated coefficient
#'   functions (\code{beta.hat}), credible bounds (\code{beta.UB},
#'   \code{beta.LB}), fitted values (\code{Yhat}), random effects
#'   (\code{ranef}), and the estimated residual FPC decomposition
#'   (\code{fpca.obj}). \code{Yhat}, \code{ranef} and the scores in
#'   \code{fpca.obj} have one row per curve, in the order of the rows of the
#'   data, so rows of \code{ranef} are identical for curves of the same
#'   subject.
#'   \code{iterations} and \code{converged} describe the convergence of the
#'   algorithm.
#' @author Jeff Goldsmith \email{ajg2202@@cumc.columbia.edu}
#' @importFrom splines bs
#' @export
#'
vb_mult_fpca = function(
  formula,
  data = NULL,
  verbose = TRUE,
  Kt = 5,
  Kp = 2,
  alpha = .1,
  argvals = NULL,
  min.iter = 10,
  max.iter = 1000,
  tol = 1e-4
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

  ## argvals
  if (!is.null(argvals)) {
    warning("Argument <argvals> supplied but not used.")
  }
  argvals = seq(0, 1, , D)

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

  ## hyper parameters for inverse gaussians
  A = .01
  B = .01

  ## matrices to to approximate paramater values
  sigma.q.BW = vector("list", p)
  for (k in 1:p) {
    sigma.q.BW[[k]] = diag(1, Kt)
  }
  mu.q.BW = matrix(0, nrow = Kt, ncol = p)

  sigma.q.BZ = vector("list", I)
  mu.q.BZ = matrix(0, nrow = Kt, ncol = I)

  sigma.q.Bpsi = vector("list", Kp)
  for (k in 1:Kp) {
    sigma.q.Bpsi[[k]] = diag(1, Kt)
  }
  mu.q.Bpsi = matrix(0, nrow = Kt, ncol = Kp)

  sigma.q.C = vector("list", IJ)
  for (k in 1:IJ) {
    sigma.q.C[[k]] = diag(1, Kp)
  }
  mu.q.C = matrix(rnorm(IJ * Kp, 0, .01), IJ, Kp)

  b.q.lambda.BW = rep(1, p)
  b.q.lambda.BZ = 1
  b.q.lambda.Bpsi = rep(1, Kp)
  b.q.sigma.me = 1

  ## data organization; these computations only need to be done once
  Y.vec = as.vector(t(Y))
  t.designmat.X = t(kronecker(W.des, Theta))
  sig.X = kronecker(t(W.des) %*% W.des, t(Theta) %*% Theta)

  ## initialize estimates of fixed, random and pca effects
  fixef.cur = matrix(0, nrow = IJ, ncol = D)
  ranef.cur = matrix(0, nrow = IJ, ncol = D)
  pcaef.cur = matrix(0, IJ, D)

  sd.Y = sd(Y)
  state = NULL

  if (verbose) {
    cat("Beginning Algorithm \n")
  }

  for (iter in seq_len(max.iter)) {
    ## The first 9 iterations only use separate updates, as in earlier versions.
    ## The joint update of the means and the rescaling of scores and FPCs do not
    ## change the fixed point, but get there in much fewer iterations.
    if (iter > 9) {
      means = vb_joint_means(
        Y,
        W.des,
        Theta,
        P.mat,
        prec = (A + IJ * D / 2) / b.q.sigma.me,
        prec.BW = (A + Kt / 2) / b.q.lambda.BW,
        psi = psi.cur,
        sigma.C = sigma.q.C[[1]],
        subject = SUBJ,
        prec.BZ = (A + I * Kt / 2) / b.q.lambda.BZ
      )
      mu.q.C = means$C
      scaled = vb_rescale_fpc(
        mu.q.C,
        sigma.q.C[[1]],
        mu.q.Bpsi,
        sigma.q.Bpsi,
        P.mat,
        prec.Bpsi = (A + Kt / 2) / b.q.lambda.Bpsi
      )
      mu.q.C = scaled$C
      sigma.q.C = rep(
        list(scaled$R %*% sigma.q.C[[1]] %*% t(scaled$R)),
        IJ
      )
      psi.cur = t(scaled$Bpsi) %*% t(Theta)
      pcaef.cur = as.matrix(mu.q.C %*% psi.cur)
      ranef.cur = as.matrix(Z.des %*% t(means$BZ) %*% t(Theta))
    }

    ###############################################################
    ## update b-spline parameters for fixed effects
    ###############################################################

    mean.cur = as.vector(t(ranef.cur + pcaef.cur))

    sigma.q.BW = solve(
      as.numeric((A + IJ * D / 2) / (b.q.sigma.me)) *
        sig.X +
        kronecker(diag((A + Kt / 2) / b.q.lambda.BW, p, p), P.mat)
    )
    mu.q.BW = matrix(
      sigma.q.BW %*%
        (as.numeric((A + IJ * D / 2) / (b.q.sigma.me)) *
          t.designmat.X %*% (Y.vec - mean.cur)),
      nrow = Kt,
      ncol = p
    )

    beta.cur = t(mu.q.BW) %*% t(Theta)
    fixef.cur = as.matrix(W.des %*% beta.cur)

    ###############################################################
    ## update b-spline parameters for subject random effects
    ###############################################################

    for (subj in 1:I) {
      t.designmat.Z = t(kronecker(Theta, rep(1, Ji[subj])))
      sig.Z = kronecker(
        t(rep(1, Ji[subj])) %*% rep(1, Ji[subj]),
        t(Theta) %*% Theta
      )

      mean.cur = as.vector(
        fixef.cur[which(SUBJ == subj), ] +
          pcaef.cur[which(SUBJ == subj), ]
      )

      sigma.q.BZ[[subj]] = solve(
        as.numeric((A + IJ * D / 2) / (b.q.sigma.me)) *
          sig.Z +
          ((A + I * Kt / 2) / b.q.lambda.BZ) * P.mat
      )
      mu.q.BZ[, subj] = sigma.q.BZ[[subj]] %*%
        (as.numeric((A + IJ * D / 2) / (b.q.sigma.me)) *
          t.designmat.Z %*%
            (as.vector(Y[which(SUBJ == subj), ]) - mean.cur))
    }

    ranef.cur = as.matrix(Z.des %*% t(mu.q.BZ) %*% t(Theta))

    ###############################################################
    ## update b-spline parameters for PC basis functions
    ###############################################################

    mean.cur = as.vector(t(fixef.cur + ranef.cur))
    designmat = kronecker(mu.q.C, Theta)

    sigma.q.Bpsi = solve(
      as.numeric((A + IJ * D / 2) / (b.q.sigma.me)) *
        kronecker(
          t(mu.q.C) %*% mu.q.C + Reduce(`+`, sigma.q.C),
          t(Theta) %*% Theta
        ) +
        kronecker(diag((A + Kt / 2) / b.q.lambda.Bpsi, Kp, Kp), P.mat)
    )
    mu.q.Bpsi = matrix(
      ((A + IJ * D / 2) / (b.q.sigma.me)) *
        sigma.q.Bpsi %*% (t(designmat) %*% (Y.vec - mean.cur)),
      nrow = Kt,
      ncol = Kp
    )

    psi.cur = t(mu.q.Bpsi) %*% t(Theta)
    ppT = (psi.cur) %*% t(psi.cur)

    ###############################################################
    ## scores for each individual
    ###############################################################

    sigma.C = solve(
      diag(1, Kp, Kp) +
        ((A + IJ * D / 2) / (b.q.sigma.me)) *
          (ppT +
            f_trace(
              Theta_i = t(Theta),
              Sig_q_Bpsi = sigma.q.Bpsi,
              Kp = Kp,
              Kt = Kt
            ))
    )
    for (subj in 1:IJ) {
      sigma.q.C[[subj]] = sigma.C
      mu.q.C[subj, ] = ((A + IJ * D / 2) / (b.q.sigma.me)) *
        sigma.q.C[[subj]] %*%
          as.matrix(psi.cur) %*%
          (Y[subj, ] - fixef.cur[subj, ] - ranef.cur[subj, ])
    }

    pcaef.cur = as.matrix(mu.q.C %*% psi.cur)

    ###############################################################
    ## update variance components
    ###############################################################

    ## measurement error variance
    b.q.sigma.me = as.numeric(
      B +
        .5 *
          (crossprod(as.vector(Y - (fixef.cur + ranef.cur + pcaef.cur))) +
            sum(diag(sig.X %*% sigma.q.BW)) +
            sum(sapply(1:I, function(u) {
              Ji[u] * sum(diag(t(Theta) %*% Theta %*% sigma.q.BZ[[u]]))
            })) +
            f_sum4(
              mu.q.c = mu.q.C,
              sig.q.c = sigma.q.C,
              mu.q.bpsi = mu.q.Bpsi,
              sig.q.bpsi = sigma.q.Bpsi,
              theta = Theta,
              obspts.mat = !is.na(Y)
            ))
    )

    ## lambda for fixed effects
    for (term in 1:dim(W.des)[2]) {
      b.q.lambda.BW[term] = B +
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
    vec.BZ = as.vector(mu.q.BZ)
    b.q.lambda.BZ = as.numeric(
      B +
        .5 *
          (t(vec.BZ) %*%
            kronecker(diag(1, length(Ji)), P.mat) %*%
            vec.BZ +
            sum(sapply(sigma.q.BZ, function(u) sum(diag(P.mat %*% u)))))
    )

    ## lambda for FPCA basis functions
    for (K in 1:Kp) {
      b.q.lambda.Bpsi[K] = B +
        .5 *
          (t(mu.q.Bpsi[, K]) %*%
            P.mat %*%
            mu.q.Bpsi[, K] +
            sum(diag(
              P.mat %*%
                sigma.q.Bpsi[
                  (Kt * (K - 1) + 1):(Kt * K),
                  (Kt * (K - 1) + 1):(Kt * K)
                ]
            )))
    }

    ###############################################################
    ## convergence
    ###############################################################

    state.old = state
    state = list(
      fixef.cur / sd.Y,
      ranef.cur / sd.Y,
      pcaef.cur / sd.Y,
      log(b.q.sigma.me)
    )
    converged = iter >= min.iter && vb_change(state, state.old) <= tol

    if (verbose) {
      cat(".")
    }

    if (converged) {
      break
    }
  }
  if (!converged) {
    warn_not_converged(iter)
  }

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

  ## effective degrees of freedom for fixed effects
  edf = 10 #sum(diag( (as.numeric((A + IJ*D/2)/(b.q.sigma.me))) * sigma.q.BW %*% t.designmat.X %*% t(t.designmat.X)  ))

  ## subj level random effects
  ranef.subj = as.matrix(t(mu.q.BZ) %*% t(Theta))

  ## export fitted values
  Yhat.fixed = fixef.cur
  Yhat.subj = fixef.cur + ranef.cur
  Yhat = fixef.cur + ranef.cur + pcaef.cur

  ## export variance components
  sigeps.pm = 1 / as.numeric((A + IJ * D / 2) / (b.q.sigma.me))

  ## export various r2 values
  r2.f = 1 - (sum((Y - Yhat.fixed)^2) / (IJ * D)) / (sum((Y)^2) / (IJ * D))
  r2.fr = 1 - (sum((Y - Yhat.subj)^2) / (IJ * D)) / (sum((Y)^2) / (IJ * D))
  r2.frp = 1 - (sum((Y - Yhat)^2) / (IJ * D)) / (sum((Y)^2) / (IJ * D))

  ## do svd to get rotated fpca basis (based on approach in fpca.sc)
  w <- quadWeights(argvals)
  Wsqrt <- diag(sqrt(w))
  Winvsqrt <- diag(1 / (sqrt(w)))

  V <- Wsqrt %*% t(psi.cur) %*% cov(mu.q.C) %*% (psi.cur) %*% Wsqrt
  efunctions = matrix(
    Winvsqrt %*% eigen(V, symmetric = TRUE)$vectors[, seq(len = Kp)],
    nrow = D,
    ncol = Kp
  )
  evalues = eigen(V, symmetric = TRUE, only.values = TRUE)$values[1:Kp]

  fpca.obj = list(
    Yhat = restore_rows(pcaef.cur, design),
    Y = restore_rows(Y - (fixef.cur + ranef.cur), design),
    scores = restore_rows(mu.q.C, design) %*%
      psi.cur %*%
      efunctions %*%
      solve(t(efunctions) %*% (efunctions)),
    mu = apply(Y - W.des %*% beta.cur, 2, mean, na.rm = TRUE),
    efunctions = efunctions,
    evalues = evalues,
    npc = Kp
  )
  class(fpca.obj) = "fpca"

  data = if (is.null(data)) {
    design$frame
  } else {
    data
  }

  ret = list(
    beta.cur,
    beta.UB,
    beta.LB,
    restore_rows(Yhat.subj, design),
    restore_rows(ranef.cur, design),
    design$terms,
    data,
    sigeps.pm,
    fpca.obj,
    iter,
    converged
  )
  names(ret) = c(
    "beta.hat",
    "beta.UB",
    "beta.LB",
    "Yhat",
    "ranef",
    "terms",
    "data",
    "sigeps.pm",
    "fpca.obj",
    "iterations",
    "converged"
  )
  class(ret) = "fosr"
  ret
}

###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
