# pfr_old() with scalar covariates (#109)

test_that("pfr_old() estimates the coefficient function next to covariates", {
  skip_on_cran()
  set.seed(1091)
  n <- 150
  n_grid <- 50
  argvals <- seq(0, 1, length.out = n_grid)
  basis <- cbind(
    1,
    sin(2 * pi * argvals),
    cos(2 * pi * argvals),
    sin(4 * pi * argvals),
    cos(4 * pi * argvals),
    argvals
  )
  X <- matrix(rnorm(n * 6), n) %*% t(basis)
  beta <- sin(2 * pi * argvals)
  age <- rnorm(n, 50, 10)
  sex <- rbinom(n, 1, 0.5)
  y <- 2 + 0.1 * age - sex + drop(X %*% beta) / n_grid + rnorm(n, sd = 0.5)

  fit_old <- pfr_old(Y = y, funcs = X, covariates = cbind(age, sex), kz = 6, kb = 15)
  fit_new <- pfr(y ~ lf(X, k = 15, bs = "ps") + age + sex)
  # BetaHat is the coefficient function times the grid spacing
  beta_old <- n_grid * drop(fit_old$BetaHat[[1]])
  beta_new <- coef(fit_new, coords = list(argvals), se = FALSE)$value
  # clearly not constant, close to the truth and to the estimate of pfr()
  expect_gt(diff(range(beta_old)), 1)
  expect_gt(cor(beta_old, beta), 0.9)
  expect_gt(cor(beta_old, beta_new), 0.99)
  expect_lt(max(abs(beta_old - beta_new)), 0.25)
  expect_equal(
    unname(fit_old$beta.covariates[2:3]),
    unname(fit_new$coefficients[c("age", "sex")]),
    tolerance = 0.01
  )
  expect_equal(unname(fit_old$beta.covariates[2:3]), c(0.1, -1), tolerance = 0.1)
})

test_that("pfr_old() shrinks to a constant, as pfr() with a first-order penalty", {
  skip_on_cran()
  data(DTI, package = "refund", envir = environment())
  dti <- DTI[DTI$visit == 1 & complete.cases(DTI$cca) & !is.na(DTI$pasat), ]
  dti$male <- as.numeric(dti$sex == "male")
  # little information on the shape of the coefficient function: the smoothing
  # parameter is very large and the estimate is in the null space of the
  # penalty, with or without the covariate
  for (covariates in list(NULL, cbind(male = dti$male))) {
    fit_old <- pfr_old(
      Y = dti$pasat,
      funcs = dti$cca,
      covariates = covariates,
      kz = 10,
      kb = 30
    )
    beta_old <- ncol(dti$cca) * drop(fit_old$BetaHat[[1]])
    expect_lt(diff(range(beta_old)) / mean(beta_old), 0.01)
  }
  # same penalty null space in pfr(): same constant, same covariate effect
  fit_first <- pfr(pasat ~ lf(cca, k = 30, bs = "ps", m = c(2, 1)) + male, data = dti)
  beta_first <- coef(fit_first, se = FALSE)$value
  expect_lt(diff(range(beta_first)) / mean(beta_first), 0.01)
  expect_equal(mean(beta_old), mean(beta_first), tolerance = 0.01)
  expect_equal(
    unname(fit_old$beta.covariates[2]),
    unname(fit_first$coefficients["male"]),
    tolerance = 0.01
  )
  # the default second-order penalty shrinks to a linear function instead
  fit_second <- pfr(pasat ~ lf(cca, k = 30, bs = "ps") + male, data = dti)
  beta_second <- coef(fit_second, se = FALSE)$value
  expect_gt(diff(range(beta_second)) / mean(beta_second), 0.5)
  expect_lt(max(abs(diff(beta_second, differences = 2))) / mean(beta_second), 1e-3)
})
