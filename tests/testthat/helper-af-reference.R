# Surface of an af() term computed from a direct mgcv fit
#   ref <- gam(y ~ te(tmat, X, by = L, ...) + ..., sp = <sp of the af() fit>)
# whose first smooth is the tensor product term.
#
# ref does not identify functions of t only: the estimate is the reference
# surface minus the least squares projection of its values along the observed
# curves on the marginal basis for t.
af_surface_reference <- function(ref, x, t) {
  sm <- ref$smooth[[1]]
  design <- function(x, t) {
    newdata <- data.frame(t, x, 1)
    names(newdata) <- c(sm$term, sm$by)
    mgcv::PredictMat(sm, newdata)
  }
  margin <- sm$margin[[1]]
  basis_t <- function(t) {
    newdata <- data.frame(t)
    names(newdata) <- margin$term
    mgcv::Predict.matrix(margin, newdata)
  }
  t_obs <- c(ref$model[[sm$term[1]]])
  x_obs <- c(ref$model[[sm$term[2]]])
  g <- qr.coef(qr(basis_t(t_obs)), design(x_obs, t_obs))
  P <- design(x, t) - basis_t(t) %*% g
  idx <- sm$first.para:sm$last.para
  list(
    fit = drop(P %*% coef(ref)[idx]),
    se = sqrt(rowSums((P %*% ref$Vp[idx, idx]) * P))
  )
}
