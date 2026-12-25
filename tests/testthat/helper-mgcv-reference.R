# References that do not depend on the version of mgcv.

# Standard errors on the grid of plot.gam(). The returned `se` are half widths
# of the bands: 2 (curves) or 1 (surfaces) standard errors up to mgcv 1.9-3,
# qnorm(0.975) or qnorm(0.84) since mgcv 1.9-4. `se.mult` is the factor used.
plot_gam_se <- function(p) {
  stopifnot(length(p$se.mult) == 1)
  c(p$se) / p$se.mult
}
