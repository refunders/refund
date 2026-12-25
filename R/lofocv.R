##' Leave-one-function-out cross-validation
##'
##' This internal function, called by \code{fosr()} when \code{method="OLS"},
##' performs efficient leave-one-function-out cross-validation using
##' Demmler-Reinsch orthogonalization to choose the smoothing parameter.
##'
##'
##' @param Y matrix of responses, e.g. with columns corresponding to basis
##' function coefficients.
##' @param X model matrix.
##' @param S1 penalty matrix.
##' @param argvals increasing evaluation grid, or NULL for coefficients already transformed by the square root of the basis Gram matrix
##' @param lamvec vector of candidate smoothing parameter values.  If
##' \code{NULL}, smoothing parameter is chosen by \code{\link{optimize}}.
##' @param constr matrix of linear constraints.
##' @param maxlam maximum smoothing parameter value to consider (when
##' \code{lamvec=NULL}).
##' @return if \code{lamvec=NULL}, a list (returned by \code{optimize}) with
##' elements \code{minimum} and \code{objective} giving, respectively, the
##' chosen smoothing parameter and the associated cross-validation score.
##' Otherwise a 2-column table with the candidate smoothing parameters in the
##' first column and the corresponding cross-validation scores in the second.
##' @author Philip Reiss \email{phil.reiss@@nyumc.org} and Lei Huang
##' @seealso \code{\link{fosr}}, \code{\link{pwcv}}
##' @keywords internal
lofocv <-
  function(Y, X, S1, argvals, lamvec = NULL, constr = NULL, maxlam = NULL) {
    nn = nrow(X)
    N = NROW(Y)
    K = NCOL(Y)
    if (N * K != nn)
      stop('Number of elements of Y must equal number of rows of X')
    y = as.vector(t(Y))

    if (!is.null(constr)) {
      # The following is based on Wood (2006), p. 186
      n.con = dim(constr)[1]
      Z. = qr.Q(qr(t(constr)), complete = TRUE)[, -(1:n.con)]
      X. = X %*% Z.
      S1. = crossprod(Z., S1 %*% Z.)
    } else {
      X. = X
      S1. = S1
    }

    qrX = qr(X.)
    Rinv = solve(qr.R(qrX))
    svd211 = svd(crossprod(Rinv, S1. %*% Rinv)) # see p. 211 of Wood
    QU = qr.Q(qrX) %*% svd211$u

    # fd responses already have the L2 metric built into their coefficients.
    weights <- rep(1, K)
    if (!is.null(argvals)) {
      if (
        length(argvals) != K ||
          K < 2 ||
          any(!is.finite(argvals)) ||
          any(diff(argvals) <= 0)
      ) {
        stop(
          "argvals must be strictly increasing with one value per response column"
        )
      }
      half_steps <- diff(argvals) / 2
      weights <- c(0, half_steps) + c(half_steps, 0)
    }

    QUty <- crossprod(QU, y)
    cvfcn <- function(lam) {
      Qusc <- scale(QU, center = FALSE, scale = 1 + lam * svd211$d)
      residuals <- matrix(y - Qusc %*% QUty, nrow = K)
      error <- 0
      for (i in seq_len(N)) {
        rows <- (i - 1) * K + seq_len(K)
        Ai <- tcrossprod(Qusc[rows, , drop = FALSE], QU[rows, , drop = FALSE])
        deleted <- solve(diag(K) - Ai, residuals[, i])
        error <- error + sum(weights * deleted^2)
      }
      error / N
    }

    if (is.null(lamvec)) {
      # minimize LOFO-CV criterion
      if (is.null(maxlam)) {
        # use GCV-minimizing lambda
        model.gcv = gam(
          y ~ X. - 1,
          paraPen = list(X. = list(S1.)),
          method = "GCV.Cp"
        )
        maxlam = model.gcv$sp
      }

      cat("Finding optimal lambda by optimize()...\n")
      opt = optimize(cvfcn, c(0, maxlam), tol = .01)
      if (round(opt$minimum) == maxlam) warning("maxlam may be set too low")
      return(opt)
    } else {
      # calculate LOFO-CV for given values
      cvvals = c()
      cat("Calculating CV for candidate smoothing parameter values...\n")
      for (i in 1:length(lamvec)) cvvals[i] = cvfcn(lamvec[i])
      cvtable = cbind(lamvec, cvvals)
      dimnames(cvtable)[[2]] = c('lambda', 'LOFO-CV')
      print(cvtable)
      return(cvtable)
      if (which.min(cvvals) == 1)
        warning("CV minimized at lowest lambda considered")
      if (which.min(cvvals) == length(lamvec))
        warning("CV minimized at highest lambda considered")
    }
  }
