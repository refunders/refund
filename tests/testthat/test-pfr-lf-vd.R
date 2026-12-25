# Variable-domain functional terms: fit, coef() and predict() with new data
# (#41, #63).

# Curves are observed on the first n_obs[i] points of a common grid and padded
# with NA. The coefficient function depends on the argument and on the width
# of the domain.
sim_vd_data <- function(n = 120, n_grid = 15, sd = 0.05) {
  argvals <- seq(0, 1, length.out = n_grid)
  n_obs <- sample(5:n_grid, n, replace = TRUE)
  X <- matrix(rnorm(n * n_grid), n, n_grid)
  X <- t(apply(X, 1, cumsum)) / 2
  for (i in seq_len(n)) if (n_obs[i] < n_grid) X[i, (n_obs[i] + 1):n_grid] <- NA
  beta <- function(arg, vd) 4 * sin(2 * pi * arg / vd) + 2 * vd
  z <- rnorm(n)
  weights <- lf.vd(X, argvals = argvals, integration = "trapezoidal")$L
  eta <- sapply(seq_len(n), function(i) {
    obs <- seq_len(n_obs[i])
    sum(weights[i, obs] * X[i, obs] * beta(argvals[obs], argvals[n_obs[i]]))
  })
  data <- data.frame(z = z, width = argvals[n_obs])
  data$X <- X
  data$y <- 1 + 0.5 * z + eta + rnorm(n, sd = sd)
  list(data = data, argvals = argvals, n_obs = n_obs, beta = beta)
}

# Linear predictor by hand: the intercept, the scalar covariate and, for each
# curve, the sum over its observed points of weight * curve * coefficient
# function, evaluated at (argument, width of the curve's domain). The weights
# of the trapezoidal rule are computed here, and lf.vd() standardizes them to
# sum to 1 for each curve.
vd_by_hand <- function(fit, X, z, argvals) {
  n_grid <- length(argvals)
  surface <- coef(
    fit,
    select = 1,
    coords = list(X.arg = argvals, X.vd = argvals),
    se = FALSE
  )
  # rows vary fastest in the argument
  expect_equal(surface$X.arg, rep(argvals, n_grid))
  beta_hat <- matrix(surface$value, n_grid, n_grid)
  b <- fit$coefficients
  sapply(seq_len(nrow(X)), function(i) {
    obs <- which(!is.na(X[i, ]))
    n_i <- max(obs)
    steps <- diff(argvals[seq_len(n_i)])
    trapezoid <- (c(steps, 0) + c(0, steps)) / 2
    trapezoid <- trapezoid / sum(trapezoid)
    b[["(Intercept)"]] +
      b[["z"]] * z[i] +
      sum(trapezoid * X[i, seq_len(n_i)] * beta_hat[seq_len(n_i), n_i])
  })
}

test_that("lf.vd() terms can be fitted, extracted and predicted for new data", {
  skip_on_cran()
  set.seed(4101)
  sim <- sim_vd_data()
  train <- sim$data[1:100, ]
  test <- sim$data[101:120, ]
  fit <- pfr(
    y ~ lf.vd(X, k = 20, integration = "trapezoidal") + z,
    data = train
  )
  expect_gt(summary(fit)$r.sq, 0.95)

  # coef() returns the coefficient surface over (argument, domain width)
  est <- coef(fit, n = 15, n2 = 15)
  expect_named(est, c("X.arg", "X.vd", "value", "se"))
  inside <- est$X.arg <= est$X.vd & est$X.vd >= 0.5
  expect_gt(
    cor(est$value[inside], sim$beta(est$X.arg[inside], est$X.vd[inside])),
    0.9
  )

  # predictions for the data used for the fit, supplied as new data
  expect_equal(
    as.numeric(predict(fit, newdata = train)),
    as.numeric(fitted(fit)),
    tolerance = 1e-8
  )
  expect_equal(
    as.numeric(predict(fit, newdata = train)),
    vd_by_hand(fit, train$X, train$z, sim$argvals),
    tolerance = 1e-6
  )
  # new curves; the order of rows and of variables is irrelevant
  expected <- vd_by_hand(fit, test$X, test$z, sim$argvals)
  expect_equal(as.numeric(predict(fit, newdata = test)), expected, tolerance = 1e-6)
  expect_equal(
    as.numeric(predict(fit, newdata = list(z = test$z[20:1], X = test$X[20:1, ]))),
    expected[20:1],
    tolerance = 1e-6
  )
  pred_se <- predict(fit, newdata = test, se.fit = TRUE)
  expect_equal(as.numeric(pred_se$fit), expected, tolerance = 1e-6)
  expect_true(all(pred_se$se.fit > 0))
  expect_error(
    predict(fit, newdata = list(X = test$X[, 1:10], z = test$z)),
    "same observation times"
  )
})

test_that("predict() works for lf.vd() with transformations, vd and other families", {
  skip_on_cran()
  set.seed(4102)
  sim <- sim_vd_data()
  dat <- sim$data
  dat$dead <- rbinom(nrow(dat), 1, plogis(dat$y - mean(dat$y)))
  fits <- list(
    lagged = pfr(y ~ lf.vd(X, k = 15, transform = "lagged") + z, data = dat),
    standardized = pfr(
      y ~ lf.vd(X, k = c(5, 4), transform = "standardized", basistype = "te"),
      data = dat
    ),
    linear = pfr(y ~ lf.vd(X, k = 6, transform = "linear", bs = "ps"), data = dat),
    vd = pfr(y ~ lf.vd(X, vd = width, k = 15) + z, data = dat),
    binomial = pfr(dead ~ lf.vd(X, k = 15) + z, family = binomial(), data = dat)
  )
  rows <- 31:50
  for (nm in names(fits)) {
    expect_equal(
      as.numeric(predict(fits[[nm]], newdata = dat[rows, ], type = "link")),
      as.numeric(predict(fits[[nm]], type = "link"))[rows],
      tolerance = 1e-6,
      info = nm
    )
  }
  expect_equal(
    as.numeric(predict(fits$binomial, newdata = dat[rows, ], type = "response")),
    as.numeric(fitted(fits$binomial))[rows],
    tolerance = 1e-6
  )
  # as for predict.gam(), the default is the scale of the linear predictor
  expect_equal(
    predict(fits$binomial, newdata = dat[rows, ]),
    predict(fits$binomial, newdata = dat[rows, ], type = "link")
  )
  expect_equal(predict(fits$binomial), predict(fits$binomial, type = "link"))
  # `width` is the default vd: the last observed argument of each curve
  expect_equal(fitted(fits$vd), fitted(pfr(y ~ lf.vd(X, k = 15) + z, data = dat)))
  # a vd variable is needed for new data as well
  expect_error(
    predict(fits$vd, newdata = list(X = dat$X[rows, ], z = dat$z[rows])),
    "vd argument"
  )
})

test_that("predict() refuses new data for lf.vd() terms it cannot set up", {
  set.seed(4103)
  sim <- sim_vd_data(n = 60)
  dat <- sim$data
  weights <- lf.vd(dat$X, argvals = sim$argvals)$L
  fit_L <- pfr(y ~ lf.vd(X, k = 10, L = weights), data = dat)
  expect_error(predict(fit_L, newdata = dat), "user-supplied integration weights")
  argvals <- matrix(sim$argvals, 60, 15, byrow = TRUE)
  argvals[1, ] <- argvals[1, ]^2
  fit_arg <- pfr(y ~ lf.vd(X, k = 10, argvals = argvals), data = dat)
  expect_error(predict(fit_arg, newdata = dat), "subject-specific argvals")
  expect_length(predict(fit_arg), 60)
})

test_that("several lf.vd() terms can be combined (#41)", {
  set.seed(4104)
  sim <- sim_vd_data(n = 60)
  dat <- sim$data
  dat$X2 <- dat$X^2
  fit <- pfr(y ~ lf.vd(X, k = 10) + lf.vd(X2, k = 10) + log(z^2), data = dat)
  expect_named(fit$smooth, c("s(X.arg,X.vd):L.X", "s(X2.arg,X2.vd):L.X2"))
  expect_equal(
    as.numeric(predict(fit, newdata = dat)),
    as.numeric(fitted(fit)),
    tolerance = 1e-8
  )
})
