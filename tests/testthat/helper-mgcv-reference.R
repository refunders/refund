# References that do not depend on the version of mgcv.

# Standard errors on the grid of plot.gam(). The returned `se` are half widths
# of the bands: 2 (curves) or 1 (surfaces) standard errors up to mgcv 1.9-3,
# qnorm(0.975) or qnorm(0.84) since mgcv 1.9-4. `se.mult` is the factor used.
plot_gam_se <- function(p) {
  stopifnot(length(p$se.mult) == 1)
  c(p$se) / p$se.mult
}

# Fitted values of the additive model with an intercept and the given smooths
#   y_i ~ N(b0 + sum_k sum_j L_ij f_k(t_ij, ...), sigma^2)
# for fixed smoothing parameters, computed as the (minimum norm) solution of the
# penalized least squares problem for the unconstrained bases of the smooths.
#
# Direct fits with mgcv::gam() cannot serve as a reference if a smooth contains
# functions that are neither identified nor penalized: smoothCon() in mgcv
# 1.9-2 to 1.9-5 removes the *last* coefficients instead of the redundant ones
# in this case, which can change the model.
#
# specs: list of smooth specifications, e.g. s(tmat, X, by = L)
# data: named list with the matrices of covariates and weights
# sp: smoothing parameters for all penalties
penalized_ls_fitted <- function(y, specs, data, sp) {
  n <- length(y)
  long <- lapply(data, as.vector)
  smooths <- lapply(specs, mgcv::smooth.construct, data = long, knots = NULL)
  designs <- lapply(smooths, function(sm) {
    unname(rowsum(sm$X * long[[sm$by]], rep(seq_len(n), length.out = nrow(sm$X))))
  })
  # penalties are scaled as in smoothCon()
  penalties <- lapply(smooths, function(sm) {
    lapply(sm$S, function(S) S * norm(sm$X, "I")^2 / norm(S))
  })
  stopifnot(length(sp) == sum(lengths(penalties)))
  sp <- split(sp, rep(seq_along(penalties), lengths(penalties)))
  roots <- Map(function(S, sp) {
    ev <- eigen(Reduce(`+`, Map(`*`, S, sp)), symmetric = TRUE)
    t(ev$vectors) * sqrt(pmax(ev$values, 0))
  }, penalties, sp)
  p <- vapply(designs, ncol, 0L)
  root <- matrix(0, sum(p), sum(p))
  for (k in seq_along(p)) {
    idx <- sum(p[seq_len(k - 1)]) + seq_len(p[k])
    root[idx, idx] <- roots[[k]]
  }
  D <- cbind(1, do.call(cbind, designs))
  dec <- svd(rbind(D, cbind(0, root)))
  use <- dec$d > 1e-9 * dec$d[1]
  coefs <- dec$v[, use] %*%
    (crossprod(dec$u[seq_len(n), use], y) / dec$d[use])
  drop(D %*% coefs)
}
