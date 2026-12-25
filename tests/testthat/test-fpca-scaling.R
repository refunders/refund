# Issue #65: normalization of eigenfunctions, eigenvalues and scores in the
# FPCA functions. These tests pin the conventions documented in the section
# "Scaling of eigenfunctions, eigenvalues and scores" of ?fpca.sc on a grid
# that has neither unit length nor unit spacing, so that vector norms,
# Riemann sums, trapezoidal sums and mean squares all differ.

scal <- local({
  set.seed(6501)
  n <- 120
  D <- 40
  tt <- seq(0, 5, length.out = D)
  # L2-orthonormal on [0, 5]
  phi <- cbind(sqrt(2 / 5) * sin(2 * pi * tt / 5), sqrt(2 / 5) * cos(2 * pi * tt / 5))
  xi <- matrix(rnorm(n * 2), n) %*% diag(c(2, 1))
  list(
    n = n, D = D, tt = tt, h = tt[2] - tt[1], w = refund:::quadWeights(tt),
    phi = phi, xi = xi,
    Y = outer(rep(1, n), 1 + tt) + xi %*% t(phi) + matrix(rnorm(n * D, sd = 0.05), n)
  )
})

reconstruct <- function(f) outer(rep(1, nrow(f$scores)), f$mu) + f$scores %*% t(f$efunctions)
# drop dimnames, keep dimensions
plain <- function(x) matrix(as.vector(x), nrow(x), ncol(x))

test_that("fpca.sc: L2-orthonormal efunctions, operator eigenvalues (#65)", {
  skip_on_cran()
  f <- fpca.sc(scal$Y, argvals = scal$tt)
  expect_identical(f$npc, 2L)
  expect_equal(crossprod(f$efunctions * scal$w, f$efunctions), diag(2), tolerance = 1e-10)
  # not orthonormal as vectors on this grid
  expect_gt(min(colSums(f$efunctions^2)), 7)
  expect_equal(plain(f$Yhat), plain(reconstruct(f)), tolerance = 1e-12)
  expect_equal(f$evalues, unname(apply(f$scores, 2, var)), tolerance = 0.05)
  # eigenvalues estimate the variances of the L2 scores int (Y - mu) phi
  expect_equal(f$evalues, unname(apply(scal$xi, 2, var)), tolerance = 0.05)
  expect_identical(f$argvals, scal$tt)

  # units of argvals: a domain 1/5 as long has efunctions * sqrt(5), evalues / 5
  f1 <- fpca.sc(scal$Y, argvals = scal$tt / 5)
  expect_equal(f1$evalues * 5, f$evalues, tolerance = 1e-3)
  expect_equal(abs(f1$efunctions) / sqrt(5), abs(f$efunctions), tolerance = 1e-3)
  expect_equal(f1$Yhat, f$Yhat, tolerance = 1e-3)
})

test_that("fpca.sc: L2-orthonormal efunctions on a non-equidistant grid (#65)", {
  skip_on_cran()
  set.seed(6502)
  ti <- sort(c(0, 5, runif(scal$D - 2, 0, 5)))
  wi <- refund:::quadWeights(ti)
  phi <- cbind(sqrt(2 / 5) * sin(2 * pi * ti / 5), sqrt(2 / 5) * cos(2 * pi * ti / 5))
  Yi <- scal$xi %*% t(phi) + matrix(rnorm(scal$n * scal$D, sd = 0.05), scal$n)
  f <- fpca.sc(Yi, argvals = ti)
  expect_equal(crossprod(f$efunctions * wi, f$efunctions), diag(f$npc), tolerance = 1e-10)
  expect_equal(plain(f$Yhat), plain(reconstruct(f)), tolerance = 1e-12)
  expect_equal(f$evalues[1:2], unname(apply(scal$xi, 2, var)), tolerance = 0.05)
})

test_that("fpca.face: orthonormal vectors, matrix eigenvalues, argvals irrelevant (#65)", {
  f <- fpca.face(scal$Y, argvals = scal$tt, knots = 15)
  expect_identical(as.integer(f$npc), 2L)
  expect_equal(crossprod(f$efunctions), diag(2), tolerance = 1e-10)
  expect_equal(plain(f$Yhat), plain(reconstruct(f)), tolerance = 1e-12)
  expect_equal(f$evalues, unname(apply(f$scores, 2, var)), tolerance = 0.05)
  # the scale does not depend on the units of argvals
  f1 <- fpca.face(scal$Y, argvals = scal$tt / 5, knots = 15)
  expect_equal(f1$evalues, f$evalues, tolerance = 1e-6)
  expect_equal(abs(f1$efunctions), abs(f$efunctions), tolerance = 1e-6)
  # documented conversion to the fpca.sc scale on an equidistant grid (a = 1)
  expect_equal(f$evalues * scal$h, unname(apply(scal$xi, 2, var)), tolerance = 0.05)
  L2 <- f$efunctions / sqrt(scal$h)
  expect_equal(colSums(scal$w * L2^2), c(1, 1), tolerance = 0.06)
})

test_that("fpca.face and fpca.sc agree after the documented conversion (#65)", {
  skip_on_cran()
  sc <- fpca.sc(scal$Y, argvals = scal$tt)
  face <- fpca.face(scal$Y, argvals = scal$tt, knots = 15)
  expect_equal(face$evalues * scal$h, sc$evalues, tolerance = 0.03)
  ef <- face$efunctions / sqrt(scal$h)
  sgn <- sign(colSums(ef * sc$efunctions))
  expect_equal(sweep(ef, 2, sgn, "*"), sc$efunctions, tolerance = 0.05)
  expect_equal(sweep(face$scores * sqrt(scal$h), 2, sgn, "*"), sc$scores, tolerance = 0.05)
  expect_equal(unname(face$Yhat), unname(sc$Yhat), tolerance = 0.01)
})

test_that("fpca.ssvd: unit Riemann norm on equidistant grids, unit vectors otherwise (#65)", {
  f <- fpca.ssvd(scal$Y, argvals = scal$tt, npc = 2)
  expect_equal(scal$h * colSums(f$efunctions^2), c(1, 1), tolerance = 1e-10)
  expect_equal(plain(f$Yhat), plain(reconstruct(f)), tolerance = 1e-12)
  expect_identical(f$evalues, diag(var(f$scores)))
  expect_equal(f$evalues, unname(apply(scal$xi, 2, var)), tolerance = 0.05)
  expect_identical(f$argvals, scal$tt)
  expect_identical(fpca.ssvd(scal$Y, npc = 2)$argvals, seq(0, 1, length = scal$D))

  ti <- scal$tt^2 / 5
  expect_warning(g <- fpca.ssvd(scal$Y, argvals = ti, npc = 2), "non-equidistant")
  expect_equal(colSums(g$efunctions^2), c(1, 1), tolerance = 1e-10)
  expect_equal(plain(g$Yhat), plain(reconstruct(g)), tolerance = 1e-12)
  expect_identical(g$evalues, diag(var(g$scores)))
})

test_that("fpca2s: approximately unit Riemann norm, least squares scores (#65)", {
  f <- suppressMessages(fpca2s(scal$Y, argvals = scal$tt, npc = 2))
  expect_equal(scal$h * colSums(f$efunctions^2), c(1, 1), tolerance = 0.01)
  expect_equal(plain(f$Yhat), plain(reconstruct(f)), tolerance = 1e-12)
  expect_identical(f$evalues, diag(var(f$scores)))
  expect_equal(f$evalues, unname(apply(scal$xi, 2, var)), tolerance = 0.05)
  # exactly normalized without smoothing
  f0 <- suppressMessages(fpca2s(scal$Y, argvals = scal$tt, npc = 2, smooth = FALSE))
  expect_equal(scal$h * crossprod(f0$efunctions), diag(2), tolerance = 1e-10)

  ti <- scal$tt^2 / 5
  expect_warning(
    g <- suppressMessages(fpca2s(scal$Y, argvals = ti, npc = 2, smooth = FALSE)),
    "non-equidistant"
  )
  expect_equal(crossprod(g$efunctions), diag(2), tolerance = 1e-10)
  expect_equal(plain(g$Yhat), plain(reconstruct(g)), tolerance = 1e-12)
})

mscal <- local({
  set.seed(6503)
  M <- 40
  J <- 3
  id <- rep(1:M, each = J)
  visit <- rep(1:J, M)
  tt <- scal$tt
  phi2 <- cbind(sqrt(2 / 5) * sin(4 * pi * tt / 5), sqrt(2 / 5) * cos(4 * pi * tt / 5))
  s1 <- matrix(rnorm(M * 2), M) %*% diag(c(3, 1.5))
  s2 <- matrix(rnorm(M * J * 2), M * J) %*% diag(c(1.5, 0.7))
  list(
    M = M, J = J, id = id, visit = visit, s1 = s1, s2 = s2,
    Y = outer(rep(1, M * J), sin(tt)) + s1[id, ] %*% t(scal$phi) + s2 %*% t(phi2) +
      matrix(rnorm(M * J * scal$D, sd = 0.1), M * J)
  )
})

mreconstruct <- function(f, id, visit) {
  eta <- if (length(f$eta)) f$eta else matrix(0, length(f$mu), max(visit))
  outer(rep(1, length(id)), f$mu) + t(eta[, visit]) +
    f$scores$level1[id, , drop = FALSE] %*% t(f$efunctions$level1) +
    f$scores$level2 %*% t(f$efunctions$level2)
}

test_that("mfpca.sc: L2-orthonormal efunctions at both levels (#65)", {
  skip_on_cran()
  f <- mfpca.sc(mscal$Y, id = mscal$id, visit = mscal$visit, argvals = scal$tt, twoway = TRUE)
  for (l in c("level1", "level2")) {
    ef <- f$efunctions[[l]]
    expect_equal(crossprod(ef * scal$w, ef), diag(ncol(ef)), tolerance = 1e-10, info = l)
    expect_equal(f$evalues[[l]], unname(apply(f$scores[[l]], 2, var)), tolerance = 0.1, info = l)
  }
  expect_equal(plain(f$Yhat), plain(mreconstruct(f, mscal$id, mscal$visit)), tolerance = 1e-10)
  expect_equal(f$evalues$level1[1:2], unname(apply(mscal$s1, 2, var)), tolerance = 0.1)
  expect_equal(f$evalues$level2[1:2], unname(apply(mscal$s2, 2, var)), tolerance = 0.2)
  expect_identical(f$argvals, scal$tt)
})

test_that("mfpca.face: unit mean square efunctions, argvals irrelevant (#65)", {
  f <- mfpca.face(mscal$Y, id = mscal$id, visit = mscal$visit, argvals = scal$tt,
                  twoway = TRUE, knots = 12)
  a <- scal$D
  for (l in c("level1", "level2")) {
    ef <- f$efunctions[[l]]
    expect_equal(crossprod(ef) / a, diag(ncol(ef)), tolerance = 1e-8, info = l)
    expect_equal(f$evalues[[l]], unname(apply(f$scores[[l]], 2, var)), tolerance = 0.1, info = l)
  }
  expect_equal(plain(f$Yhat), plain(mreconstruct(f, mscal$id, mscal$visit)), tolerance = 1e-10)
  expect_identical(f$argvals, scal$tt)
  # documented conversion to the mfpca.sc scale: evalues * a * h
  expect_equal(f$evalues$level1[1:2] * a * scal$h, unname(apply(mscal$s1, 2, var)), tolerance = 0.1)
  expect_equal(f$evalues$level2[1:2] * a * scal$h, unname(apply(mscal$s2, 2, var)), tolerance = 0.2)
  # same scale whatever the units of argvals
  f1 <- mfpca.face(mscal$Y, id = mscal$id, visit = mscal$visit, twoway = TRUE, knots = 12)
  expect_equal(f1$evalues, f$evalues, tolerance = 1e-6)
  expect_identical(f1$argvals, seq(0, 1, length.out = scal$D))
})

test_that("fpca.lfda: marginal efunctions have unit mean square (#65)", {
  skip_on_cran()
  set.seed(2)
  M <- 30
  J <- 5
  id <- rep(1:M, each = J)
  Tij <- as.vector(replicate(M, sort(runif(J))))
  a <- matrix(rnorm(M * 2), M) %*% diag(c(3, 1.5))
  b <- matrix(rnorm(M * 2), M)
  Y <- (a[id, ] + b[id, ] * Tij) %*% t(scal$phi) + matrix(rnorm(M * J * scal$D, sd = 0.1), M * J)
  f <- fpca.lfda(Y, subject.index = id, visit.index = rep(1:J, M), obsT = Tij,
                 funcArg = scal$tt, numTEvalPoints = 11, mFPCA.knots = 12,
                 fbps.knots = c(5, 8))
  # the default LongiModel.method is the first choice, "fpca.sc"; the default
  # call used to fail with "the condition has length > 1" in R >= 4.2
  expect_length(f$sFPCA.npc, f$mFPCA.npc)
  ef <- f$mFPCA.efunctions
  expect_equal(crossprod(ef) / scal$D, diag(ncol(ef)), tolerance = 1e-8)
  # mFPCA.evalues * J are the eigenvalues fpca.face() returns for the same data
  mu.hat <- fbps(data = Y, covariates = list(Tij, scal$tt), knots = c(5, 8))$Yhat
  face <- fpca.face(Y - mu.hat, pve = 0.95, knots = 12)
  expect_equal(f$mFPCA.evalues * scal$D, face$evalues)
  expect_equal(abs(ef) / sqrt(scal$D), abs(face$efunctions))
})
