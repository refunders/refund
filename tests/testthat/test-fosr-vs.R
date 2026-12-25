# Regression tests for issue #108: fosr.vs() with nbasis < 4
# (D < 15 grid points, so that the residual covariance is the sample covariance
# and no FPCA is needed: keeps the tests fast)

fosr_vs_data <- function(I = 60, p = 5, D = 14, seed = 108) {
  set.seed(seed)
  grid <- seq(0, 1, length = D)
  beta <- matrix(0, p, D)
  beta[1, ] <- sin(2 * grid * pi)
  beta[2, ] <- cos(2 * grid * pi)
  beta[3, ] <- 2
  X <- matrix(rnorm(I * p), I, p)
  Y <- X %*% beta + outer(rnorm(I), sin(4 * grid * pi)) +
    matrix(rnorm(I * D, sd = .5), I, D)
  data <- as.data.frame(X)
  data$Y <- Y
  data
}

quiet_vs <- function(..., seed = 1) {
  set.seed(seed) # cv.grpreg() assigns folds at random
  out <- NULL
  # a few iterations suffice here; iterating to convergence is slow
  invisible(capture.output(out <- fosr.vs(..., max.iter_num = 2)))
  out
}

# largest residual of the rows of 'est' after projection on the cubic B-spline
# basis with 'nbasis' functions
off_basis <- function(est, nbasis) {
  D <- ncol(est)
  Theta <- splines::bs(1:D, df = nbasis, intercept = TRUE, degree = 3)
  max(abs(lm.fit(Theta, t(est))$residuals))
}

test_that("fosr.vs() handles nbasis below the minimum of a cubic basis (#108)", {
  skip_if_not_installed("grpreg")
  data <- fosr_vs_data()
  ref <- quiet_vs(Y ~ ., data = data, method = "grMCP", nbasis = 4)
  for (nb in 2:3) {
    # the reporter's call: used to stop with
    # "Dimensions of group is not compatible with X"
    expect_warning(
      fit <- quiet_vs(Y ~ ., data = data, method = "grMCP", nbasis = nb),
      "at least 4"
    )
    expect_s3_class(fit, "fosr.vs")
    expect_equal(fit$coefficients, ref$coefficients)
    expect_equal(fit$fitted.values, ref$fitted.values)
  }
  # without intercept all groups are penalized
  expect_warning(
    fit0 <- quiet_vs(Y ~ . - 1, data = data, method = "grLasso", nbasis = 2),
    "at least 4"
  )
  ref0 <- quiet_vs(Y ~ . - 1, data = data, method = "grLasso", nbasis = 4)
  expect_equal(fit0$coefficients, ref0$coefficients)
  expect_equal(dim(fit0$coefficients), c(5, 14))

  expect_warning(
    ls2 <- quiet_vs(Y ~ ., data = data, method = "ls", nbasis = 2),
    "at least 4"
  )
  ls4 <- quiet_vs(Y ~ ., data = data, method = "ls", nbasis = 4)
  expect_equal(ls2$coefficients, ls4$coefficients)
  expect_error(quiet_vs(Y ~ ., data = data, nbasis = c(4, 5)), "single number")
})

test_that("fosr.vs() uses nbasis basis functions and whole-function selection", {
  skip_if_not_installed("grpreg")
  data <- fosr_vs_data()
  for (nb in 4:6) {
    expect_warning(
      fit <- quiet_vs(Y ~ ., data = data, method = "grMCP", nbasis = nb),
      NA
    )
    expect_equal(dim(fit$coefficients), c(6, 14))
    # estimates lie in the span of the nb-dimensional basis ...
    expect_lt(off_basis(fit$coefficients, nb), 1e-8)
    # ... and coefficient functions are selected or dropped as a whole:
    # V1-V3 have an effect, V4 and V5 have none
    nonzero <- rowSums(abs(fit$coefficients)) > 0
    expect_true(all(nonzero[2:4]))
    expect_true(all(fit$coefficients[!nonzero, ] == 0))
    expect_false(any(nonzero[5:6]))
  }
  # nbasis = 5 is not silently reduced to the 4-dimensional basis
  fit5 <- quiet_vs(Y ~ ., data = data, method = "ls", nbasis = 5)
  expect_gt(off_basis(fit5$coefficients, 4), 1e-4)
})

test_that("fosr.vs() default method is least squares", {
  data <- fosr_vs_data()
  # used to fail with "the condition has length > 1" in R >= 4.2
  def <- quiet_vs(Y ~ ., data = data)
  ls <- quiet_vs(Y ~ ., data = data, method = "ls")
  expect_identical(def$method, "ls")
  expect_equal(def$coefficients, ls$coefficients)
})
