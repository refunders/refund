# Fitting functions behind bayes_fosr(), called without printing progress.
quiet_fosr <- function(...) bayes_fosr(..., verbose = FALSE)

test_that("bayes_fosr() fitters use the covariates without warnings (#143)", {
  set.seed(143)
  n <- 24
  dat <- data.frame(
    g = factor(rep(c("a", "b", "c"), 8)),
    z = rnorm(8)[rep(1:8, each = 3)],
    id = rep(1:8, each = 3)
  )
  dat$Y <- matrix(rnorm(n * 12), n) + rnorm(8)[dat$id]
  gibbs <- list(N.iter = 20, N.burn = 10)

  for (cov.method in c("FPCA", "Wishart")) {
    for (est.method in c("VB", "Gibbs")) {
      args <- list(
        data = dat,
        est.method = est.method,
        cov.method = cov.method
      )
      if (est.method == "Gibbs") args <- c(args, gibbs)
      expect_no_warning(do.call(quiet_fosr, c(Y ~ g, args)))
      expect_no_warning(do.call(quiet_fosr, c(Y ~ z + re(id), args)))
    }
  }

  # default contrasts, as in lm()
  expect_no_warning(ols <- quiet_fosr(Y ~ g, data = dat, est.method = "OLS"))
  expect_no_warning(quiet_fosr(Y ~ g, data = dat, est.method = "GLS"))
  Theta <- splines::bs(1:12, df = 5, intercept = TRUE)
  ref <- coef(lm(Y ~ g, data = dat)) %*% Theta %*%
    solve(crossprod(Theta), t(Theta))
  expect_equal(unname(ols$beta.hat), unname(ref))
})
