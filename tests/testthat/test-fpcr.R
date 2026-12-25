context("Testing functional PCR")


test_that("Check that all 3 fpcr calls yield essentially identical estimates", {
  skip_on_cran()

  data(gasoline)

  # Create the requisite functional data objects
  bbasis = create.bspline.basis(c(900, 1700), 40)
  wavelengths = 2*450:850
  nir <- t(gasoline$NIR)
  gas.fd = smooth.basisPar(wavelengths, nir, bbasis)$fd

  # Method 1: Call fpcr with fdobj argument
  gasmod1 = fpcr(gasoline$octane, fdobj = gas.fd, ncomp = 30)
  #plot(gasmod1, xlab="Wavelength")

  # Method 2: Call fpcr with explicit signal matrix
  gasmod2 = fpcr(gasoline$octane, xfuncs = gasoline$NIR, ncomp = 30)
  # Method 3: Call fpcr with explicit signal, basis, and penalty matrices
  gasmod3 = fpcr(gasoline$octane, xfuncs = gasoline$NIR,
                 basismat = eval.basis(wavelengths, bbasis),
                 penmat = getbasispenalty(bbasis), ncomp = 30)

  # Check that all 3 calls yield essentially identical estimates
  #expect_equal(gasmod1$fhat, gasmod2$fhat, gasmod3$fhat)
  tmp <- abs(c(gasmod1$fhat-gasmod2$fhat, gasmod1$fhat-gasmod2$fhat))
  expect_lt(max(tmp), 1e-10)
  # But note that, in general, you'd have to specify argvals in Method 1
  # to get the same coefficient function values as with Methods 2 & 3.
})

test_that("Cross-validation is working", {
  skip_on_cran()
  set.seed(8659)
  data(gasoline)
  cv.gas = fpcr(gasoline$octane, xfuncs = gasoline$NIR,
                nbasis=seq(20,40,5), ncomp = seq(10,20,5), store.cv = TRUE)
  expect_is(cv.gas, "fpcr")

  ## expect_equal_to_reference(cv.gas$cv.table, "fpcr.cv.rds")
})
# Curves on a common grid; y depends on the curves and on two covariates.
sim_fpcr_data <- function(n = 60, n_grid = 30) {
  argvals <- seq(0, 1, length.out = n_grid)
  X <- matrix(rnorm(n * 5), n) %*%
    t(cbind(1, sin(2 * pi * argvals), cos(2 * pi * argvals), argvals, argvals^2)) +
    matrix(rnorm(n * n_grid, sd = 0.1), n)
  covt <- cbind(age = rnorm(n), dose = runif(n))
  # the curves depend on a covariate, so that decorrelation matters
  X <- X + outer(covt[, "age"], cos(pi * argvals))
  eta <- 1 + drop(covt %*% c(0.5, -1)) + drop(X %*% sin(2 * pi * argvals)) / n_grid
  list(X = X, covt = covt, eta = eta, y = eta + rnorm(n, sd = 0.1), argvals = argvals)
}

# fpcr() cat()s the basis dimension
quiet_fpcr <- function(...) {
  capture.output(fit <- fpcr(...))
  fit
}

test_that("predict.fpcr() reproduces fitted values and a hand computation (#102)", {
  set.seed(1021)
  sim <- sim_fpcr_data()
  train <- 1:45
  new <- 46:60
  settings <- list(
    plain = list(covt = NULL, mean.signal.term = FALSE),
    covariates = list(covt = sim$covt, mean.signal.term = FALSE),
    mean_signal = list(covt = NULL, mean.signal.term = TRUE),
    both = list(covt = sim$covt, mean.signal.term = TRUE)
  )
  for (nm in names(settings)) {
    covt <- settings[[nm]]$covt
    fit <- quiet_fpcr(
      sim$y[train],
      xfuncs = sim$X[train, ],
      covt = covt[train, ],
      mean.signal.term = settings[[nm]]$mean.signal.term,
      nbasis = 15,
      ncomp = 6
    )
    expect_equal(predict(fit), as.numeric(fit$fitted.values), info = nm)
    expect_equal(
      predict(fit, xfuncs = sim$X[train, ], covt = covt[train, ]),
      as.numeric(fit$fitted.values),
      tolerance = 1e-8,
      info = nm
    )
    # intercept + [mean signal] + covariates + sum of curve * fhat over the
    # grid: fpcr() uses the plain sum, without quadrature weights
    alpha <- as.numeric(fit$undecor.coef)
    expected <- alpha[1] + drop(sim$X[new, ] %*% fit$fhat)
    if (settings[[nm]]$mean.signal.term) {
      expected <- expected + alpha[2] * rowMeans(sim$X[new, ])
      alpha <- alpha[-2]
    }
    if (!is.null(covt)) expected <- expected + drop(covt[new, ] %*% alpha[-1])
    pred <- predict(fit, xfuncs = sim$X[new, ], covt = covt[new, ])
    expect_equal(pred, as.numeric(expected), tolerance = 1e-10, info = nm)
    expect_equal(
      predict(fit, xfuncs = sim$X[new, ], covt = covt[new, ], type = "link"),
      pred,
      info = nm
    )
    # a single new curve can be a vector
    expect_equal(
      predict(fit, xfuncs = sim$X[50, ], covt = covt[50, ]),
      pred[5],
      info = nm
    )
  }
  # the model is useful for new data
  expect_gt(cor(pred, sim$eta[new]), 0.95)

  expect_equal(
    colnames(fit$undecor.coef),
    c("Intercept", "mean.signal", "age", "dose")
  )

  # without the stored gam object
  slim <- quiet_fpcr(
    sim$y[train],
    xfuncs = sim$X[train, ],
    covt = sim$covt[train, ],
    mean.signal.term = TRUE,
    nbasis = 15,
    ncomp = 6,
    store.gam = FALSE
  )
  expect_equal(
    predict(slim, xfuncs = sim$X[new, ], covt = sim$covt[new, ]),
    pred
  )
  expect_equal(predict(slim, type = "link"), as.numeric(fit$fitted.values))
})

test_that("predict.fpcr() checks its input (#102)", {
  set.seed(1022)
  sim <- sim_fpcr_data()
  fit <- quiet_fpcr(sim$y, xfuncs = sim$X, covt = sim$covt, nbasis = 15, ncomp = 6)
  expect_error(predict(fit, xfuncs = sim$X), "2 scalar covariate")
  expect_error(
    predict(fit, xfuncs = sim$X, covt = sim$covt[, 1]),
    "2 scalar covariate"
  )
  expect_error(
    predict(fit, xfuncs = sim$X[1:5, ], covt = sim$covt),
    "one row for each new"
  )
  expect_error(
    predict(fit, xfuncs = sim$X[, 1:10], covt = sim$covt),
    "matrix with 30 columns"
  )
  expect_error(predict(fit, covt = sim$covt), "without new functional predictors")
  expect_error(
    predict(fit, xfuncs = sim$X, fdobj = 1, covt = sim$covt),
    "only one of"
  )
  # objects of earlier versions do not record the mean signal term
  old <- fit
  old$mean.signal.term <- NULL
  expect_equal(
    predict(old, xfuncs = sim$X, covt = sim$covt),
    predict(fit, xfuncs = sim$X, covt = sim$covt)
  )
  expect_error(predict(old, xfuncs = sim$X, covt = sim$covt[, 1]), "refit")
})

test_that("predict.fpcr() works for fd objects and binomial models (#102)", {
  skip_if_not_installed("fda")
  set.seed(1023)
  # the example of the report: 9 Fourier functions, one new curve
  weather <- fda::CanadianWeather
  basis <- fda::create.fourier.basis(c(0, 365), 9)
  fd_train <- fda::Data2fd(1:365, weather$dailyAv[, 1:25, 1], basis)
  fd_test <- fda::Data2fd(1:365, weather$dailyAv[, 26, 1], basis)
  fd_all <- fda::Data2fd(1:365, weather$dailyAv[, , 1], basis)
  y <- weather$coordinates[, 1]
  fit <- fpcr(y[1:25], fdobj = fd_train, ncomp = 5, store.gam = TRUE)
  expect_equal(
    predict(fit, fdobj = fd_train),
    as.numeric(fit$fitted.values),
    tolerance = 1e-8
  )
  pred <- predict(fit, fdobj = fd_test)
  expect_length(pred, 1)
  curve <- drop(fda::eval.fd(fit$argvals, fd_test))
  expect_equal(
    pred,
    unname(fit$undecor.coef[1, 1]) + sum(curve * fit$fhat),
    tolerance = 1e-10
  )
  # the curves can also be supplied on the grid of the fit
  pred_all <- predict(fit, fdobj = fd_all[26:35])
  expect_equal(
    predict(fit, xfuncs = t(fda::eval.fd(fit$argvals, fd_all[26:35]))),
    pred_all
  )
  # latitude is predictable from the temperature curves
  expect_gt(cor(pred_all, y[26:35]), 0.8)

  sim <- sim_fpcr_data(n = 150)
  yb <- rbinom(150, 1, plogis(3 * (sim$eta - mean(sim$eta))))
  for (store in c(TRUE, FALSE)) {
    fit_b <- quiet_fpcr(
      yb,
      xfuncs = sim$X,
      covt = sim$covt,
      nbasis = 15,
      ncomp = 5,
      family = "binomial",
      store.gam = store
    )
    prob <- predict(fit_b, xfuncs = sim$X, covt = sim$covt)
    expect_equal(prob, as.numeric(fit_b$fitted.values), tolerance = 1e-8)
    expect_equal(
      predict(fit_b, xfuncs = sim$X, covt = sim$covt, type = "link"),
      qlogis(prob)
    )
    expect_equal(predict(fit_b, type = "link"), qlogis(prob), tolerance = 1e-8)
  }
})

test_that("predict.fpcr() works for 2D predictors (#102)", {
  set.seed(1024)
  n <- 80
  d <- 12
  images <- array(rnorm(n * d^2), dim = c(n, d, d))
  ftrue <- matrix(0, d, d)
  ftrue[4:7, 5:8] <- 1
  y <- drop(matrix(images, n) %*% as.vector(ftrue)) + rnorm(n, sd = 0.3)
  fit <- suppressWarnings(quiet_fpcr(y[1:60], images[1:60, , ], nbasis = 8, ncomp = 20))
  expect_equal(
    predict(fit, xfuncs = images[1:60, , ]),
    as.numeric(fit$fitted.values),
    tolerance = 1e-8
  )
  expect_equal(
    predict(fit, xfuncs = images[61:80, , ]),
    unname(fit$undecor.coef[1, 1]) +
      apply(images[61:80, , ], 1, function(image) sum(image * fit$fhat)),
    tolerance = 1e-10
  )
  expect_error(predict(fit, xfuncs = images[, 1:5, ]), "array of dimension")
  expect_error(predict(fit, fdobj = 1), "not supported for 2D")
})

test_that("pve in fpcr() is the proportion of variance explained (#146)", {
  set.seed(146)
  sim <- sim_fpcr_data()
  basis <- fda::create.bspline.basis(c(0, 1), nbasis = 15, norder = 4)
  B <- fda::eval.basis(sim$argvals, basis)
  # with covariates, the residuals of the curves are decomposed
  XB <- list(
    scale(sim$X, scale = FALSE) %*% B,
    resid(lm(sim$X ~ sim$covt)) %*% B
  )
  for (i in 1:2) {
    pca <- prcomp(XB[[i]], center = FALSE)
    explained <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
    for (pve in c(0.3, 0.9, 0.99)) {
      ncomp <- which(explained > pve)[1]
      args <- list(sim$y, sim$X, covt = if (i == 2) sim$covt, nbasis = 15)
      fit <- do.call(quiet_fpcr, c(args, pve = pve))
      expect_equal(fit$ncomp, ncomp)
      ref <- do.call(quiet_fpcr, c(args, ncomp = ncomp))
      expect_equal(fit$fhat, ref$fhat)
    }
  }
})
