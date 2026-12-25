test_that("curve deletion agrees with explicit penalized refits (#96)", {
  set.seed(96)
  t_grid <- c(0, .1, .6, 2)
  n <- 9
  y <- matrix(rnorm(n * 4), n)
  x <- cbind(1, seq_len(n)) %x% cbind(1, t_grid)
  penalty <- diag(c(0, 1, 0, 1))
  reference <- function(lambda) {
    mean(vapply(
      seq_len(n),
      function(i) {
        rows <- (i - 1) * 4 + 1:4
        train <- x[-rows, ]
        beta <- solve(
          crossprod(train) + lambda * penalty,
          crossprod(train, as.vector(t(y[-i, ])))
        )
        e2 <- drop(y[i, ] - x[rows, ] %*% beta)^2
        sum(diff(t_grid) * (e2[-1] + e2[-4]) / 2)
      },
      numeric(1)
    ))
  }
  grid <- c(0, .1, 2)
  scores <- lofocv(y, x, penalty, t_grid, grid)
  expect_equal(scores[, 2], vapply(grid, reference, numeric(1)))
  opt <- lofocv(y, x, penalty, t_grid, maxlam = 10.5)
  expect_equal(opt$objective, reference(opt$minimum))
})

test_that("fosr OLS CV is invariant to curve order and fd evaluation grid", {
  set.seed(96)
  x <- cbind(1, rnorm(28))
  y <- matrix(rnorm(28 * 16), 28)
  fit <- function(i) fosr(Y = y[i, ], X = x[i, ], lambda = c(0, 10))
  default <- fosr(Y = y, X = x)
  expect_true(is.finite(default$cv))
  expect_true(is.finite(default$lambda))
  raw <- fit(1:28)$cv
  expect_true(is.finite(raw))
  expect_equal(raw, fit(28:1)$cv)
  fd <- fda::fd(t(y), fda::create.bspline.basis(nbasis = 16))
  score <- function(k) {
    fosr(
      fdobj = fd,
      X = x,
      argvals = seq(0, 1, length.out = k),
      lambda = 1,
      cv1 = TRUE
    )$cv
  }
  actual <- score(11)
  expect_true(is.finite(actual))
  expect_equal(actual, score(31))

  # Solve the deleted fits directly in the original coefficient basis.
  gram <- fda::getbasispenalty(fd$basis, 0)
  penalty <- diag(2) %x% fda::getbasispenalty(fd$basis, 2)
  errors <- vapply(
    seq_len(nrow(y)),
    function(i) {
      lhs <- (crossprod(x[-i, ]) %x% gram) + penalty
      rhs <- as.vector(gram %*% crossprod(y[-i, ], x[-i, ]))
      beta <- matrix(solve(lhs, rhs), ncol = 2)
      d <- y[i, ] - beta %*% x[i, ]
      drop(crossprod(d, gram %*% d))
    },
    numeric(1)
  )
  expect_equal(actual, mean(errors))
})

test_that("LOFO checks raw grids and supports two points", {
  y <- matrix(1:8, 4)
  cv <- function(grid) lofocv(y, matrix(1, 8, 1), matrix(1), grid, 1)
  for (grid in list(c(0, 0), c(1, 0), c(0, Inf), 1:3)) {
    expect_error(cv(grid), "argvals")
  }
  expect_true(is.finite(cv(c(0, 1))[1, 2]))
})
