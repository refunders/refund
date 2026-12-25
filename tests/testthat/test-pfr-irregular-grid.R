# Simpson weights are only valid for equidistant grids (#145)

local({
  J <- 31
  u <- seq(0, 1, length.out = J)
  grid <- u^2
  set.seed(145)
  n <- 80
  curves <- function(t) {
    matrix(rnorm(n * 4), n) %*%
      rbind(1, t, sin(2 * pi * t), cos(2 * pi * t))
  }
  X <- curves(grid)
  terms <- list(lf = lf, af = af, lf_old = lf_old, af_old = af_old)
  weights <- function(term, ...) {
    args <- list(X = quote(X), ...)
    if (grepl("old", term)) args$presmooth <- FALSE
    do.call(terms[[term]], args)$L
  }

  test_that("the default rule is trapezoidal on non-equidistant grids", {
    trapezoid <- (c(diff(grid), 0) + c(0, diff(grid))) / 2
    for (term in names(terms)) {
      expect_message(
        L <- weights(term, argvals = grid),
        "Non-equidistant grid detected for X.*trapezoidal rule"
      )
      expect_equal(L[1, ], trapezoid)
      # exact for linear functions, second order error for others
      expect_equal(sum(L[1, ] * grid), 1 / 2)
      expect_equal(sum(L[1, ] * grid^3), 1 / 4, tolerance = 1e-2)
      # an explicit choice is treated as in ff()
      expect_message(
        expect_equal(weights(term, argvals = grid, integration = "simpson"), L),
        "trapezoidal"
      )
      expect_no_message(
        expect_equal(weights(term, argvals = grid, integration = "trapezoidal"), L)
      )
      # one irregular grid is enough
      mixed <- rbind(grid, matrix(u, n - 1, J, byrow = TRUE))
      expect_message(L <- weights(term, argvals = mixed), "trapezoidal")
      expect_equal(L[1, ], trapezoid)
      expect_equal(L[2, ], c(0.5, rep(1, J - 2), 0.5) / (J - 1))
    }
    expect_message(
      L_ff <- ff(X, xind = grid, check.ident = FALSE)$L, "trapezoidal"
    )
    expect_equal(weights("lf", argvals = grid, L = L_ff), L_ff)
    expect_message(expect_equal(weights("lf", argvals = grid), L_ff))
  })

  test_that("old weights are available with a warning, own weights without", {
    for (term in names(terms)) {
      expect_warning(
        L <- weights(term, argvals = grid, integration = "simpson_legacy"),
        "equidistant"
      )
      expect_equal(
        L[1, ], refund:::simpson_weights(grid, "simpson_legacy")
      )
      expect_silent(weights(term, argvals = grid, L = L))
      expect_silent(weights(term, argvals = grid, integration = "riemann"))
    }
  })

  test_that("weights for equidistant grids are unchanged", {
    for (n_grid in c(2:5, 17, 81, 93, 100, 401)) {
      for (range in list(c(0, 1), c(2, 7.3), c(1, n_grid), c(450, 850))) {
        g <- seq(range[1], range[2], length.out = n_grid)
        X <- matrix(1, 3, n_grid)
        old <- refund:::compute_integration_weights(
          matrix(g, 3, n_grid, byrow = TRUE), "simpson"
        )
        expect_silent(L <- lf(X, argvals = g)$L)
        expect_identical(L, old)
        expect_silent(L <- af(X, argvals = g)$L)
        expect_identical(L, old)
        expect_silent(L <- lf.vd(X, argvals = g)$L)
        expect_identical(L, old / rowSums(old))
        # rounding does not matter
        expect_false(refund:::is_irregular_grid(t(signif(g, 6))))
      }
    }
    # different equidistant grids for the curves
    expect_silent(L <- lf(X[1:3, ], argvals = outer(1:3, g))$L)
    expect_equal(rowSums(L), 1:3 * diff(range(g)))
  })

  test_that("is_irregular_grid() finds irregular dense and decreasing grids", {
    irregular <- function(x) refund:::is_irregular_grid(t(x))
    for (n_grid in c(3, 10, 100, 3000)) {
      g <- seq(0, 1, length.out = n_grid)
      expect_false(irregular(g))
      expect_false(irregular(rev(g)))
      expect_true(irregular(g^2))
      expect_true(irregular(rev(g)^2))
      expect_true(irregular(1000 * g^2 - 5))
    }
  })

  test_that("lf.vd() chooses the rule for the observed domain of each curve", {
    # equidistant up to the 7th point
    argvals <- c(0:6, 8, 11, 15)
    Z <- matrix(rnorm(50), 5)
    Z[1:2, 6:10] <- NA
    Z[3, 8:10] <- NA
    expect_message(
      L <- lf.vd(Z, argvals = argvals)$L,
      "Non-equidistant grid detected for Z.*for 2 of 5 curves"
    )
    old <- refund:::compute_integration_weights(t(argvals[1:5]), "simpson")
    expect_equal(L[1, ], c(old / 4, rep(0, 5)))
    expect_equal(L[3, 1:7], c(1, 4, 2, 4, 2, 4, 1) / 18)
    # mean of a linear function over [0, 15]
    expect_equal(sum(L[4, ] * argvals), 7.5)
    expect_equal(L[4, ], refund:::quadWeights(argvals) / 15)
    expect_silent(lf.vd(Z, argvals = argvals, integration = "trapezoidal"))
    expect_warning(
      lf.vd(Z, argvals = argvals, integration = "simpson_legacy"),
      "equidistant"
    )

    # the same weights are used for new curves
    y <- rnorm(n)
    Xvd <- X
    Xvd[seq(1, n, by = 2), 21:J] <- NA
    argvals <- c(u[1:20], u[20] + grid[2:12])
    fit <- suppressMessages(pfr(y ~ lf.vd(Xvd, argvals = argvals, k = 10)))
    for (use in list(1:4, 1, 2, c(1, 3))) {
      expect_equal(
        as.vector(predict(fit, newdata = list(Xvd = Xvd[use, , drop = FALSE]))),
        as.vector(fitted(fit)[use])
      )
    }
  })

  test_that("coefficient functions are recovered from irregular grids", {
    beta <- function(t) 1 + 2 * t
    coefs <- rbind(c(1, 0, 0, 0), matrix(rnorm((n - 1) * 4), n - 1))
    fine <- seq(0, 1, length.out = 2001)
    basis <- function(t) rbind(1, t, sin(2 * pi * t), cos(2 * pi * t))
    w <- refund:::simpson_weights(fine)
    y <- drop(coefs %*% basis(fine) %*% (w * beta(fine))) + rnorm(n, sd = 0.01)
    X <- coefs %*% basis(grid)
    expect_message(fit <- pfr(y ~ lf(X, argvals = grid, k = 5)), "trapezoidal")
    est <- coef(fit, coords = list(X.argvals = u))
    expect_lt(max(abs(est$value - beta(u))), 0.05)
    # Simpson weights for an equidistant grid give a distorted function
    L <- refund:::compute_integration_weights(
      matrix(grid, n, J, byrow = TRUE), "simpson"
    )
    wrong <- coef(
      pfr(y ~ lf(X, argvals = grid, L = L, k = 5)),
      coords = list(X.argvals = u)
    )
    expect_gt(max(abs(wrong$value - beta(u))), 0.5)
    expect_equal(
      as.vector(predict(fit, newdata = list(X = X))), as.vector(fitted(fit))
    )
    # af(): F(x, t) = x * beta(t) has the same quadrature
    expect_message(fit <- pfr(y ~ af(X, argvals = grid)), "trapezoidal")
    expect_equal(fit$rank, length(fit$coefficients))
    expect_equal(as.vector(fitted(fit)), y, tolerance = 0.01)
  })
})
