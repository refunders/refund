# Smooth effects without sum-to-zero constraints (#80), compared with direct
# mgcv fits on the long data.

constraint_data <- function() {
  set.seed(80)
  n <- 40
  t <- seq(0, 1, length.out = 15)
  d <- data.frame(z = runif(n), z2 = runif(n), g = gl(4, n / 4))
  eta <- outer(d$z, t, \(z, t) 1 + sin(2 * pi * t) + 2 * z^2 * t) +
    outer(d$z2, t, \(z, t) cos(3 * z) * (1 - t))
  d$Y <- I(eta + rnorm(length(eta), sd = 0.2))
  long <- data.frame(
    Y = as.vector(t(d$Y)),
    tt = rep(t, n),
    d[rep(1:n, each = 15), c("z", "z2", "g")]
  )
  list(d = d, t = t, long = long)
}
fit_free <- function(formula, dat, ...) {
  pffr(formula, yind = dat$t, data = dat$d, sandwich = FALSE, ...)
}
by_row <- function(x) as.vector(t(x))

test_that("-1 + ti(mc = FALSE) is the unconstrained tensor product smooth", {
  dat <- constraint_data()
  expect_silent(m <- fit_free(Y ~ -1 + ti(z, mc = FALSE), dat))
  # te() with one overall constraint plus a constant spans the same space, and
  # the constant is not penalized in either model
  ref <- mgcv::gam(
    Y ~ te(z, tt, bs = c("tp", "ps"), k = c(8, 5), m = list(NA, c(2, 1))),
    data = dat$long,
    method = "REML"
  )
  expect_equal(length(m$coefficients), 8 * 5)
  expect_equal(by_row(fitted(m)), unname(as.vector(fitted(ref))), tolerance = 1e-4)
  expect_equal(sum(m$edf), sum(ref$edf), tolerance = 1e-3)
  expect_equal(m$sig2, ref$sig2, tolerance = 1e-4)

  # the estimated surface includes the mean function
  cf <- coef(m, se = FALSE)
  expect_equal(nrow(cf$pterms), 0)
  surface <- cf$smterms[[1]]$coef
  expect_equal(
    surface$value,
    as.vector(predict(
      ref,
      data.frame(z = surface$z, tt = surface[["yindex.vec"]])
    )),
    tolerance = 1e-4
  )
  # new data
  new <- data.frame(z = c(0.2, 0.7))
  expect_equal(
    by_row(predict(m, newdata = new)),
    as.vector(predict(
      ref,
      data.frame(z = rep(new$z, each = 15), tt = rep(dat$t, 2))
    )),
    tolerance = 1e-4
  )
})

test_that("-1 + s() keeps the constraint", {
  dat <- constraint_data()
  m <- fit_free(Y ~ -1 + s(z), dat)
  expect_lt(max(abs(colMeans(fitted(m)))), 1e-8)
})

test_that("one unconstrained term can be combined with centred terms", {
  skip_on_cran()
  dat <- constraint_data()
  expect_silent(m <- fit_free(Y ~ -1 + ti(z, mc = FALSE) + s(z2), dat))
  ref <- mgcv::gam(
    Y ~ te(z, tt, bs = c("tp", "ps"), k = c(8, 5), m = list(NA, c(2, 1))) +
      ti(z2, tt, bs = c("tp", "ps"), k = c(8, 5), m = list(NA, c(2, 1)),
        mc = c(TRUE, FALSE)),
    data = dat$long,
    method = "REML"
  )
  expect_equal(by_row(fitted(m)), unname(as.vector(fitted(ref))), tolerance = 1e-4)
  terms <- predict(m, type = "terms")
  terms_ref <- predict(ref, type = "terms")
  expect_equal(
    by_row(terms[[1]]),
    unname(terms_ref[, 1]) + coef(ref)[[1]],
    tolerance = 1e-3
  )
  expect_equal(by_row(terms[[2]]), unname(terms_ref[, 2]), tolerance = 1e-3)
  expect_lt(max(abs(colMeans(terms[[2]]))), 1e-8)
})

test_that("pffr() warns about unconstrained terms that are not identifiable", {
  dat <- constraint_data()
  k <- list(bs = "ps", k = 4, m = c(2, 1))
  fit <- function(f) fit_free(f, dat, bs.yindex = k, bs.int = k)
  expect_warning(fit(Y ~ ti(z, k = 4, mc = FALSE)), "functional intercept")
  expect_warning(
    fit(Y ~ -1 + ti(z, k = 4, mc = FALSE) + ti(z2, k = 4, mc = FALSE)),
    "with each other"
  )
  # constrained over one of two margins, or identified by the penalty
  expect_silent(fit(Y ~ ti(z, z2, k = c(3, 3), mc = c(TRUE, FALSE))))
  expect_silent(fit(Y ~ ti(g, bs = "re", mc = FALSE)))
})
