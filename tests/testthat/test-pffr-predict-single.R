# predict.pffr() for a single new curve (#149): has to be identical to the
# prediction for the same curve as part of a larger `newdata`.

test_that("concurrent covariates of a single new curve are used at every t (#149)", {
  set.seed(149)
  n <- 30
  t <- seq(0, 1, length.out = 12)
  s <- seq(0, 1, length.out = 15)
  smooth_curves <- function(x) {
    basis <- cbind(1, x, sin(2 * pi * x), cos(2 * pi * x), sin(4 * pi * x), x^2)
    matrix(rnorm(n * 6), n) %*% t(basis)
  }
  d <- data.frame(x = rnorm(n), g = gl(3, n / 3))
  d$Xc <- I(smooth_curves(t))
  d$Xf <- I(smooth_curves(s))
  d$Y <- I(
    unclass(d$Xc) * rep(1 + t, each = n) +
      outer(d$x, t) +
      as.numeric(d$g) +
      matrix(rnorm(n * 12, sd = 0.1), n)
  )
  # (warnings: few unique values of s for ff(), few clusters)
  models <- suppressWarnings(list(
    pffr(Y ~ Xc, yind = t, data = d),
    pffr(Y ~ Xc * g + x, yind = t, data = d),
    pffr(
      Y ~ Xc + g + ff(Xf, xind = s, splinepars = list(bs = "ps", k = c(5, 5))),
      yind = t,
      data = d
    )
  ))
  as_list <- function(d) lapply(d, \(x) if (is.matrix(x)) unclass(x) else x)
  covariates <- c("x", "g", "Xc", "Xf")
  for (m in models) {
    for (i in c(1, n)) {
      one <- d[i, covariates]
      expect_equal(
        predict(m, newdata = one),
        fitted(m)[i, , drop = FALSE],
        ignore_attr = TRUE
      )
      expect_equal(predict(m, newdata = as_list(one)), predict(m, newdata = one))
      two <- predict(m, newdata = d[c(i, 2), covariates], se.fit = TRUE)
      expect_equal(
        predict(m, newdata = one, se.fit = TRUE)$se.fit,
        two$se.fit[1, , drop = FALSE]
      )
    }
  }

  # not recycled or truncated if the grid is wrong
  expect_error(
    predict(models[[1]], newdata = list(Xc = matrix(1:11, 1))),
    "has 11 columns"
  )
})
