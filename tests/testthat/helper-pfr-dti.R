# Reference computations for fpc() terms in pfr(), set up by hand.

# Weights of the composite Simpson rule on an equidistant grid on [0, 1] with
# an odd number of points.
simpson_weights <- function(n_grid) {
  stopifnot(n_grid %% 2 == 1)
  c(1, rep(c(4, 2), length.out = n_grid - 2), 1) / (3 * (n_grid - 1))
}

# FPCR-R design for one functional covariate as described in ?fpc: P-spline
# basis B on the grid, principal components V of X B, design (L * X) B V and
# penalty V' S V.
fpc_by_hand <- function(X, k = 40, ncomp = NULL, pve = 0.99) {
  argvals <- seq(0, 1, length.out = ncol(X))
  sm <- mgcv::smoothCon(
    mgcv::s(argvals, bs = "ps", k = k),
    data = data.frame(argvals = argvals),
    absorb.cons = FALSE
  )[[1]]
  d <- svd(X %*% sm$X)
  if (is.null(ncomp)) {
    # variance around the mean that is lost by projection on the first m columns
    XB <- scale(X %*% sm$X, scale = FALSE)
    lost <- sapply(seq_len(ncol(d$v)), function(m) {
      V_m <- d$v[, seq_len(m), drop = FALSE]
      sum((XB - XB %*% V_m %*% t(V_m))^2) / sum(XB^2)
    })
    ncomp <- min(which(1 - lost > pve))
  }
  V <- d$v[, seq_len(ncomp), drop = FALSE]
  weights <- simpson_weights(ncol(X))
  list(
    basis = sm$X %*% V,
    Z = function(X_new) X_new %*% (weights * sm$X) %*% V,
    S = crossprod(V, sm$S[[1]] %*% V),
    weights = weights
  )
}

dti_complete <- function() {
  data(DTI, package = "refund", envir = environment())
  DTI[complete.cases(DTI), ]
}

