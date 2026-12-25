# Issue #97: the contract of fpca.face()

face_sim <- function(n = 150, D = 50, sigma = 2, seed = 9701) {
  set.seed(seed)
  tt <- seq(0, 1, length.out = D)
  phi <- cbind(sqrt(2) * sin(2 * pi * tt), sqrt(2) * cos(2 * pi * tt))
  X <- matrix(rnorm(n * 2), n) %*% diag(c(2, 1)) %*% t(phi)
  list(tt = tt, X = X, Y = X + matrix(rnorm(n * D, sd = sigma), n))
}

test_that("fpca.face() rejects ydata and points to methods for irregular data (#97)", {
  d <- face_sim(n = 20, D = 30)
  ydata <- data.frame(.id = rep(1:3, 4), .index = runif(12), .value = rnorm(12))
  expect_error(fpca.face(ydata = ydata), "face::face.sparse")
  expect_error(fpca.face(ydata = ydata), "fpca.sc")
  # previously ydata was silently ignored when Y was also given
  expect_error(fpca.face(Y = d$Y, ydata = ydata), "not supported")
  expect_error(fpca.face(), "<Y>")
})

test_that("fpca.face() returns matrices and its grid, also for one component (#97)", {
  d <- face_sim(n = 40, D = 30, sigma = 0.5)
  f1 <- fpca.face(d$Y, argvals = d$tt, knots = 10, npc = 1, var = TRUE, simul = TRUE)
  expect_identical(dim(f1$efunctions), c(30L, 1L))
  expect_identical(dim(f1$scores), c(40L, 1L))
  expect_identical(f1$argvals, d$tt)
  expect_equal(f1$Yhat, outer(rep(1, 40), f1$mu) + f1$scores %*% t(f1$efunctions))
  expect_length(f1$crit.val, 40)
  expect_true(all(is.finite(f1$diag.var)))
  # default grid: midpoints of ncol(Y) equal intervals on [0, 1]
  expect_equal(fpca.face(d$Y, knots = 10)$argvals, (1:30) / 30 - 1 / 60)
})

test_that("fpca.face(var = TRUE) returns the conditional covariance of the fitted curves (#97)", {
  d <- face_sim()
  f <- fpca.face(d$Y, argvals = d$tt, knots = 15, npc = 2, var = TRUE, center = FALSE)
  # closed form sigma^2 Phi (Phi'Phi + sigma^2 Lambda^-1)^-1 Phi', with Lambda the
  # variances of the returned scores
  Phi <- f$efunctions
  V <- f$sigma2 * Phi %*% solve(crossprod(Phi) + f$sigma2 * diag(1 / f$evalues)) %*% t(Phi)
  expect_equal(f$VarMats[[1]], V)
  expect_equal(f$VarMats[[150]], V)
  expect_equal(f$diag.var, matrix(diag(V), 150, 50, byrow = TRUE))
  # it agrees with the same quantity from fpca.sc() ...
  s <- fpca.sc(d$Y, argvals = d$tt, npc = 2, var = TRUE, center = FALSE)
  expect_equal(mean(f$diag.var), mean(s$diag.var), tolerance = 0.15)
  # ... and with the actual error of the fitted curves: pointwise 95% intervals
  # covered the true curves in only 46% of all points before the fix
  expect_equal(mean(f$diag.var), mean((f$Yhat - d$X)^2), tolerance = 0.35)
  coverage <- mean(abs(f$Yhat - d$X) < qnorm(0.975) * sqrt(f$diag.var))
  expect_gt(coverage, 0.88)
  expect_lt(coverage, 0.99)
})

test_that("fpca.face() imputes missing values (#97)", {
  d <- face_sim(n = 80, D = 40, sigma = 0.2)
  Ymiss <- d$Y
  set.seed(9702)
  Ymiss[sample(length(Ymiss), 0.1 * length(Ymiss))] <- NA
  full <- fpca.face(d$Y, argvals = d$tt, knots = 12, npc = 2)
  miss <- fpca.face(Ymiss, argvals = d$tt, knots = 12, npc = 2)
  expect_false(anyNA(miss$Yhat))
  # returned Y is the centered, imputed data
  expect_false(anyNA(miss$Y))
  obs <- !is.na(Ymiss)
  expect_equal((miss$Y + outer(rep(1, 80), miss$mu))[obs], Ymiss[obs])
  expect_equal(full$Y, d$Y - outer(rep(1, 80), full$mu))
  # fitted curves are close to the truth also where data were missing
  expect_lt(sqrt(mean((miss$Yhat - d$X)[!obs]^2)), 0.25)
  expect_equal(miss$Yhat, full$Yhat, tolerance = 0.05)
})

test_that("fpca.face(var = TRUE) works if npc exceeds the numerical rank", {
  # used to fail with "system is computationally singular"
  set.seed(2)
  tt <- seq(0, 1, length.out = 50)
  Y0 <- outer(rnorm(100), tt) + outer(rnorm(100), rep(1, 50))
  f0 <- fpca.face(Y0, var = TRUE, knots = 15, npc = 5)
  expect_lt(f0$evalues[5], 1e-10)
  expect_true(all(is.finite(f0$diag.var)) && all(f0$diag.var >= 0))
  # components without variance do not contribute
  f2 <- fpca.face(Y0, var = TRUE, knots = 15, npc = 2)
  expect_equal(f0$VarMats[[1]], f2$VarMats[[1]], tolerance = 1e-6)

  # fewer curves than basis functions uses a different eigendecomposition
  # (which warns about the square roots of tiny negative eigenvalues)
  few <- suppressWarnings(fpca.face(Y0[1:12, ], var = TRUE, knots = 15, npc = 4))
  few2 <- suppressWarnings(fpca.face(Y0[1:12, ], var = TRUE, knots = 15, npc = 2))
  expect_equal(few$VarMats[[1]], few2$VarMats[[1]], tolerance = 1e-6)
})

test_that("fpca.face(var = TRUE) equals the general formula on all code paths", {
  d <- face_sim(n = 60, D = 40, sigma = 1)
  Ymiss <- d$Y
  set.seed(9703)
  Ymiss[sample(length(Ymiss), 0.1 * length(Ymiss))] <- NA
  gappy <- c(seq(0, 0.4, length.out = 20), seq(0.6, 1, length.out = 20))
  check <- function(..., i = 1) {
    f <- fpca.face(..., var = TRUE, npc = 3)
    Phi <- f$efunctions
    # efunctions are orthonormal ...
    expect_equal(unname(crossprod(Phi)), diag(3), tolerance = 1e-4)
    # ... so this is the closed form without assuming that they are
    V <- f$sigma2 * Phi %*%
      solve(crossprod(Phi) + f$sigma2 * diag(1 / f$evalues)) %*% t(Phi)
    expect_equal(f$VarMats[[i]], V, tolerance = 1e-4)
  }
  full <- which(!apply(is.na(Ymiss), 1, any))[1]
  for (center in c(TRUE, FALSE)) {
    check(d$Y, center = center, knots = 12)
    check(d$Y[1:10, ], center = center, knots = 12)
    check(d$Y, center = center, knots = 12, Y.pred = d$Y[1:5, ])
    check(d$Y, center = center, knots = 12, periodicity = TRUE)
    check(d$Y, center = center, knots = 30, argvals = gappy)
    check(Ymiss, center = center, knots = 12, i = full)
  }
})

test_that("fpca.face(var = TRUE) uses each curve's observed points", {
  d <- face_sim(n = 150, D = 50, sigma = 1)
  set.seed(9704)
  obs <- matrix(runif(length(d$Y)) > 0.6, nrow(d$Y))
  obs[1, ] <- TRUE
  Ymiss <- replace(d$Y, !obs, NA)
  f <- fpca.face(Ymiss, argvals = d$tt, knots = 15, npc = 2, var = TRUE)
  Phi <- f$efunctions
  for (i in c(1, 2, 77)) {
    Phi_i <- Phi[obs[i, ], ]
    A <- solve(crossprod(Phi_i) + f$sigma2 * diag(1 / f$evalues))
    expect_equal(f$VarMats[[i]], f$sigma2 * Phi %*% A %*% t(Phi))
    expect_equal(f$diag.var[i, ], diag(f$VarMats[[i]]))
    # this is the covariance that belongs to Yhat: the converged fit is the BLUP
    # given the observed values
    blup <- f$mu + Phi %*% A %*% crossprod(Phi_i, (Ymiss[i, ] - f$mu)[obs[i, ]])
    expect_equal(f$Yhat[i, ], drop(blup), tolerance = 0.05)
  }
  # used to be the covariance for complete curves, with coverage below 0.8
  expect_equal(mean(f$diag.var), mean((f$Yhat - d$X)^2), tolerance = 0.35)
  coverage <- mean(abs(f$Yhat - d$X) < qnorm(0.975) * sqrt(f$diag.var))
  expect_gt(coverage, 0.88)
  expect_lt(coverage, 0.99)

  # new curves in Y.pred are completely observed
  p <- fpca.face(Ymiss, argvals = d$tt, knots = 15, npc = 2, var = TRUE,
    Y.pred = d$Y)
  expect_equal(p$VarMats[[2]], f$VarMats[[1]])
})

# contiguous gaps in the first half of the curves
gap_data <- function(I, J, gap, sigma) {
  tt <- seq_len(J) / J
  phi <- sqrt(2) *
    cbind(sin(2 * pi * tt), cos(2 * pi * tt), sin(4 * pi * tt), cos(4 * pi * tt))
  X <- matrix(rnorm(I * 4), I) %*% diag(sqrt(0.5^(0:3))) %*% t(phi)
  Y <- X + rnorm(I * J, sd = sigma)
  for (i in seq_len(I / 2)) Y[i, sample(0:(J - gap), 1) + seq_len(gap)] <- NA
  list(X = X, Y = Y)
}

test_that("initial imputations are limited to the range of the data (#156)", {
  set.seed(1)
  Y <- DTI$cca[stats::complete.cases(DTI$cca), ]
  # 30% missing at random: used to give predictions with 0.46 times the
  # standard deviation of the data as error
  miss <- matrix(runif(length(Y)) < 0.3, nrow(Y))
  Ymiss <- replace(Y, miss, NA)
  expect_silent(f <- fpca.face(Ymiss, var = TRUE))
  expect_lt(sqrt(mean((f$Yhat - Y)[miss]^2)), 0.25 * sd(Y[miss]))
  expect_gt(f$sigma2, 0)
  # short gaps
  miss[] <- FALSE
  for (i in sample(nrow(Y), nrow(Y) / 2)) miss[i, sample(77, 1) + 1:15] <- TRUE
  expect_silent(f <- fpca.face(replace(Y, miss, NA)))
  expect_lt(sqrt(mean((f$Yhat - Y)[miss]^2)), 0.6 * sd(Y[miss]))
})

test_that("fpca.face() warns if missing values make the fit unreliable (#156)", {
  # used to return sigma2 = 0 and errors of 100 times the variance silently
  for (seed in 2:4) {
    set.seed(seed)
    d <- gap_data(I = 50, J = 100, gap = 60, sigma = 1)
    expect_warning(f <- fpca.face(d$Y, var = TRUE), "gaps longer than 40%")
    expect_gt(f$sigma2, 0.4)
    expect_lt(max(abs(f$Yhat)), 2 * max(abs(d$Y), na.rm = TRUE))
  }

  # no false alarms: single long gaps, data without noise
  d <- gap_data(I = 50, J = 100, gap = 20, sigma = 0.5)
  d$Y[1, 10:70] <- NA
  expect_no_warning(fpca.face(d$Y))
  d <- gap_data(I = 40, J = 80, gap = 10, sigma = 0)
  expect_no_warning(fpca.face(d$Y))

  # noisy data with 60% missing at random
  d <- gap_data(I = 20, J = 80, gap = 1, sigma = 0.1)
  d$Y[matrix(runif(1600) < 0.6, 20)] <- NA
  expect_no_warning(fpca.face(d$Y))
})

test_that("fpca.face() imputes missing values also for a single component", {
  set.seed(1)
  d <- gap_data(I = 40, J = 80, gap = 10, sigma = 0.5)
  f <- fpca.face(d$Y, npc = 1)
  expect_equal(dim(f$efunctions), c(80, 1))
  expect_false(anyNA(f$Y))
})
