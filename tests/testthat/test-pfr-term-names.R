# pfr() terms must use, and predict() must find, the data of their own covariate.

# Three functional covariates without missing values; y depends on A only. In
# preA, the name of another covariate is a suffix of the covariate's name.
sim_pfr_data <- function(n = 80, n_grid = 20) {
  argvals <- seq(0, 1, length.out = n_grid)
  basis <- cbind(
    1,
    sin(2 * pi * argvals),
    cos(2 * pi * argvals),
    sin(4 * pi * argvals)
  )
  sim_curves <- function() {
    matrix(rnorm(n * ncol(basis)), n) %*%
      t(basis) +
      matrix(rnorm(n * n_grid, sd = 0.3), n)
  }
  data <- data.frame(row.names = seq_len(n))
  data$A <- sim_curves()
  data$B <- sim_curves()
  data$preA <- sim_curves()
  data$y <- 1 +
    3 * drop(data$A %*% sin(2 * pi * argvals)) / n_grid +
    rnorm(n, sd = 0.1)
  list(data = data, argvals = argvals)
}

new_curves <- function(covariates, n = 7, n_grid = 20) {
  sapply(
    covariates,
    \(x) matrix(rnorm(n * n_grid), n),
    simplify = FALSE
  )
}

# For terms that are linear in their covariate, predictions are the intercept
# plus the weighted sums of each covariate with its own coefficient function.
expect_linear_predictions <- function(fit, covariates, sim) {
  new <- new_curves(covariates)
  expected <- fit$coefficients[[1]]
  for (i in seq_along(covariates)) {
    beta_hat <- coef(
      fit,
      select = i,
      coords = list(sim$argvals),
      se = FALSE
    )$value
    weights <- fit$pfr$ft[[i]]$L[1, ]
    expected <- expected + drop(new[[i]] %*% (weights * beta_hat))
  }
  expect_equal(
    as.numeric(predict(fit, newdata = new)),
    expected,
    tolerance = 1e-8
  )
  # the order of the variables in newdata is irrelevant
  expect_equal(
    as.numeric(predict(fit, newdata = rev(new))),
    expected,
    tolerance = 1e-8
  )
}

test_that("models with several fpc() terms keep the covariates apart", {
  set.seed(2101)
  sim <- sim_pfr_data()
  fit_first <- pfr(y ~ fpc(A, k = 10) + fpc(B, k = 10), data = sim$data)
  fit_last <- pfr(y ~ fpc(B, k = 10) + fpc(A, k = 10), data = sim$data)

  expect_gt(summary(fit_first)$r.sq, 0.9)
  expect_gt(summary(fit_last)$r.sq, 0.9)
  expect_equal(fitted(fit_first), fitted(fit_last), tolerance = 1e-4)
  expect_named(fit_first$smooth, c("s(A.tmat):L_fpc.A", "s(B.tmat):L_fpc.B"))
  expect_named(
    coef(fit_first, select = 2, se = FALSE),
    c("B.argvals", "value")
  )
  expect_linear_predictions(fit_first, c("A", "B"), sim)
})

test_that("predict() works with new data for fpc() terms", {
  set.seed(2102)
  sim <- sim_pfr_data()
  fits <- list(
    svd = pfr(y ~ fpc(A, k = 10), data = sim$data),
    unpenalized = pfr(
      y ~ fpc(A, k = 10, ncomp = 4, penalize = FALSE),
      data = sim$data
    ),
    fpca.sc = pfr(y ~ fpc(A, k = 10, method = "fpca.sc"), data = sim$data)
  )
  for (fit in fits) {
    expect_linear_predictions(fit, "A", sim)
    expect_equal(
      as.numeric(predict(fit, newdata = list(A = sim$data$A))),
      as.numeric(fitted(fit)),
      tolerance = 1e-8
    )
  }
})

test_that("predict() works for fpc() with fpca.face and fpca.ssvd", {
  set.seed(2112)
  # fpca.face() needs k > 38
  sim <- sim_pfr_data(n_grid = 60)
  fit_face <- pfr(y ~ fpc(A, k = 45, method = "fpca.face"), data = sim$data)
  # fpca.ssvd() warns about its approximation
  fit_ssvd <- suppressWarnings(pfr(
    y ~ fpc(A, k = 45, method = "fpca.ssvd", ncomp = 4),
    data = sim$data
  ))
  for (fit in list(fit_face, fit_ssvd)) {
    expect_equal(
      as.numeric(predict(fit, newdata = list(A = sim$data$A))),
      as.numeric(fitted(fit)),
      tolerance = 1e-6
    )
  }
})

test_that("predict() applies the presmoothing of fpc() terms to new data", {
  set.seed(2103)
  sim <- sim_pfr_data()
  fit <- pfr(y ~ fpc(A, k = 10, presmooth = "bspline"), data = sim$data)
  expect_equal(
    as.numeric(predict(fit, newdata = list(A = sim$data$A))),
    as.numeric(fitted(fit)),
    tolerance = 1e-8
  )
})

test_that("fpc() accepts fd objects, expressions and non-syntactic names", {
  set.seed(2104)
  sim <- sim_pfr_data()
  dat <- sim$data
  dat$exp_A <- exp(dat$A)
  dat$`my A` <- dat$A
  fit <- pfr(y ~ fpc(A, k = 10), data = dat)
  fit_log <- pfr(y ~ fpc(log(exp_A), k = 10), data = dat)
  fit_dollar <- pfr(y ~ fpc(dat$A, k = 10), data = dat)
  fit_space <- pfr(y ~ fpc(`my A`, k = 10), data = dat)
  expect_equal(fitted(fit_log), fitted(fit), tolerance = 1e-6)
  expect_equal(fitted(fit_dollar), fitted(fit), tolerance = 1e-6)
  expect_equal(fitted(fit_space), fitted(fit), tolerance = 1e-6)
  expect_equal(
    predict(fit_space, newdata = list(`my A` = dat$A[1:5, ])),
    predict(fit, newdata = list(A = dat$A[1:5, ])),
    tolerance = 1e-6
  )

  A_fd <- fda::Data2fd(sim$argvals, t(dat$A))
  fit_fd <- pfr(y ~ fpc(A_fd, k = 10), data = dat)
  expect_named(fit_fd$smooth, "s(A_fd.tmat):L_fpc.A_fd")
  expect_equal(
    as.numeric(predict(
      fit_fd,
      newdata = list(A_fd = t(fda::eval.fd(sim$argvals, A_fd)))
    )),
    as.numeric(fitted(fit_fd)),
    tolerance = 1e-6
  )
})

test_that("predict() refuses new data for fpc() with subject-specific argvals", {
  set.seed(2105)
  sim <- sim_pfr_data()
  dat <- sim$data
  # The constructor needs the same set of grid points for all curves: exchange
  # two of them for half of the curves
  dat$argvals <- matrix(sim$argvals, 80, 20, byrow = TRUE)
  dat$argvals[1:40, 3:4] <- dat$argvals[1:40, 4:3]
  fit <- pfr(y ~ fpc(A, argvals = argvals, k = 10), data = dat)
  expect_length(predict(fit), 80)
  expect_error(
    predict(fit, newdata = list(A = dat$A)),
    "fpc\\(\\) terms with subject-specific argvals"
  )
})

test_that("predict() separates covariates if one name is a suffix of another", {
  set.seed(2106)
  sim <- sim_pfr_data()
  covariates <- c("A", "preA")

  fit_lf <- pfr(y ~ lf(A, k = 10) + lf(preA, k = 10), data = sim$data)
  expect_linear_predictions(fit_lf, covariates, sim)
  fit_lf_rev <- pfr(y ~ lf(preA, k = 10) + lf(A, k = 10), data = sim$data)
  expect_linear_predictions(fit_lf_rev, rev(covariates), sim)
  fit_peer <- pfr(y ~ peer(A) + peer(preA), data = sim$data)
  expect_linear_predictions(fit_peer, covariates, sim)
  fit_fpc <- pfr(y ~ fpc(A, k = 10) + fpc(preA, k = 10), data = sim$data)
  expect_linear_predictions(fit_fpc, covariates, sim)
  fit_mixed <- pfr(y ~ lf(A, k = 10) + fpc(preA, k = 10), data = sim$data)
  expect_linear_predictions(fit_mixed, covariates, sim)

  fit_af <- pfr(
    y ~ af(A, k = c(5, 5)) + af(preA, k = c(5, 5)),
    data = sim$data
  )
  expect_equal(
    as.numeric(predict(fit_af, newdata = as.list(sim$data[covariates]))),
    as.numeric(fitted(fit_af)),
    tolerance = 1e-6
  )

  # a covariate that is also used in another argument of the other term
  sim$data$A <- abs(sim$data$A) / 20
  fit_weights <- pfr(
    y ~ lf(A, k = 5) + af(preA, L = A, k = c(5, 5)),
    data = sim$data
  )
  expect_equal(
    as.numeric(predict(
      fit_weights,
      newdata = list(A = sim$data$A),
      type = "terms",
      terms = "s(A.tmat):L.A",
      newdata.guaranteed = TRUE
    )),
    as.numeric(predict(
      fit_weights,
      type = "terms",
      terms = "s(A.tmat):L.A"
    )),
    tolerance = 1e-6
  )
})

test_that("predict() presmooths new curves once per term", {
  set.seed(2107)
  sim <- sim_pfr_data()
  # Two terms for the same covariate; smoothing with fpca.sc twice is not the
  # same as smoothing once.
  fit <- pfr(
    y ~
      lf(A, k = 5, presmooth = "fpca.sc") +
        fpc(A, k = 10, ncomp = 4, presmooth = "fpca.sc"),
    data = sim$data
  )
  expect_equal(
    as.numeric(predict(fit, newdata = list(A = sim$data$A))),
    as.numeric(fitted(fit)),
    tolerance = 1e-6
  )
})

test_that("fpc() can be combined with other terms for the same covariate", {
  set.seed(2108)
  sim <- sim_pfr_data()
  dat <- sim$data
  dat$copy <- dat$A
  # Compare to models in which the terms cannot share any variables
  fit_af <- pfr(
    y ~ fpc(A, k = 10, ncomp = 4) + af(A, k = c(5, 5)),
    data = dat
  )
  ref_af <- pfr(
    y ~ fpc(A, k = 10, ncomp = 4) + af(copy, k = c(5, 5)),
    data = dat
  )
  # af() needs the integration weights only, not the weighted curves
  expect_equal(
    unname(as.matrix(fit_af$model$L.A)),
    unname(as.matrix(ref_af$model$L.copy))
  )
  expect_equal(
    as.numeric(predict(fit_af, newdata = list(A = dat$A))),
    as.numeric(fitted(fit_af)),
    tolerance = 1e-6
  )

  fit_lf <- pfr(
    y ~ fpc(A, k = 10, ncomp = 4) + lf(A, k = 5, integration = "riemann"),
    data = dat
  )
  expect_equal(
    unname(as.matrix(fit_lf$model$L.A)),
    unname(fit_lf$pfr$ft[["lf(A, k = 5, integration = \"riemann\")"]]$L * dat$A)
  )
  expect_equal(
    as.numeric(predict(fit_lf, newdata = list(A = dat$A))),
    as.numeric(fitted(fit_lf)),
    tolerance = 1e-6
  )
})

test_that("pfr() refuses terms with conflicting data for one covariate", {
  set.seed(2109)
  sim <- sim_pfr_data()
  # lf() stores the weighted curves as L.A, af() the weights: one used to
  # overwrite the other without a message
  expect_error(
    pfr(y ~ lf(A, k = 5) + af(A, k = c(5, 5)), data = sim$data),
    "different data under the same name 'L.A'"
  )
  expect_error(
    pfr(y ~ af(A, k = c(5, 5)) + lf(A, k = 5), data = sim$data),
    "different data under the same name 'L.A'"
  )
  # terms for one covariate share its grid: different argvals cannot be mixed
  expect_error(
    pfr(
      y ~ lf(A, k = 5, argvals = 2 * sim$argvals) + fpc(A, k = 10),
      data = sim$data
    ),
    "different data under the same name 'A.tmat'"
  )
  # a differently named copy works
  sim$data$A2 <- sim$data$A
  fit <- pfr(y ~ lf(A, k = 5) + af(A2, k = c(5, 5)), data = sim$data)
  expect_equal(
    as.numeric(predict(fit, newdata = as.list(sim$data[c("A", "A2")]))),
    as.numeric(fitted(fit)),
    tolerance = 1e-6
  )
})

test_that("predict() refuses fpc() terms with subject-specific weights", {
  set.seed(2110)
  sim <- sim_pfr_data()
  weights <- matrix(1 / 20, 80, 20)
  weights[1, ] <- 2 / 20
  fit <- pfr(y ~ fpc(A, k = 10, L = weights), data = sim$data)
  expect_error(
    predict(fit, newdata = list(A = sim$data$A)),
    "subject-specific integration weights"
  )
})

test_that("predict() ignores the argvals of curves not used for the fit", {
  set.seed(2111)
  sim <- sim_pfr_data()
  common <- matrix(sim$argvals, 80, 20, byrow = TRUE)
  # the grid of one curve differs or is missing, and the curve is not used
  for (dropped in c(1, 5)) {
    for (argvals_dropped in list(2 * sim$argvals, rep(NA_real_, 20))) {
      dat <- sim$data
      dat$argvals <- common
      dat$argvals[dropped, ] <- argvals_dropped
      dat$y[dropped] <- NA
      fits <- list(
        pfr(y ~ fpc(A, argvals = argvals, k = 10), data = dat),
        pfr(y ~ peer(A, argvals = argvals), data = dat)
      )
      for (fit in fits) {
        expect_equal(
          as.numeric(predict(fit, newdata = list(A = dat$A[-dropped, ]))),
          as.numeric(fitted(fit)),
          tolerance = 1e-8
        )
      }
    }
  }
})
