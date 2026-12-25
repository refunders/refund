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
