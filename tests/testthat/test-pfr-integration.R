test_that("fixed-domain terms integrate cubics and retain legacy weights (#125)", {
  for (k in c(3, 4, 6, 30, 93)) {
    t <- seq(0, 1, length.out = k)
    grid <- rbind(t, 2 * t)
    x <- grid^3
    old <- c(1, rep(c(4, 2), length.out = k - 2), 1) / (3 * k)
    for (term in list(lf, af, lf_old, af_old)) {
      args <- list(X = quote(x), argvals = grid)
      if (identical(term, lf_old) || identical(term, af_old)) {
        args$presmooth <- FALSE
      }
      w <- do.call(term, args)$L
      expect_equal(rowSums(w), c(1, 2))
      expect_equal(unname(rowSums(w * x)), c(1 / 4, 4))
      args$integration <- "simpson_legacy"
      expect_equal(
        do.call(term, args)$L,
        unname(rbind(old, 2 * old)),
        ignore_attr = TRUE
      )
      args$L <- x
      expect_identical(do.call(term, args)$L, x)
    }
  }
})

test_that("lf.vd normalizes over each observed domain", {
  x <- matrix(1, 4, 6)
  x[1, 2:6] <- x[2, 3:6] <- x[3, 5:6] <- NA
  w <- lf.vd(x)$L
  expect_equal(rowSums(w), rep(1, 4))
  expect_equal(w[1, ], c(1, rep(0, 5)))
  expect_equal(w[2, ], c(.5, .5, rep(0, 4)))
  expect_equal(w[3, ], c(1, 3, 3, 1, 0, 0) / 8)
  expect_equal(sum(w[4, ] * seq(0, 1, length.out = 6)^3), 1 / 4)
  legacy <- lf.vd(x, integration = "simpson_legacy")$L
  expect_equal(legacy[4, ], c(1, 4, 2, 4, 2, 1) / 14)
  expect_identical(lf.vd(x, L = legacy)$L, legacy)
})

test_that("existing integration abbreviations and other rules are unchanged", {
  x <- matrix(1:24, 4)
  expect_equal(lf(x, integration = "s")$L, lf(x)$L)
  expect_equal(af(x, integration = "trap")$L[1, ], c(.5, 1, 1, 1, 1, .5) / 5)
  expect_equal(lf(x, integration = "r")$L[1, ], rep(.2, 6))
})

test_that("pfr predictions use the fitted integration weights", {
  set.seed(125)
  d <- data.frame(y = rnorm(50), x = I(matrix(rnorm(50 * 12), 50)))
  defaults <- c("simpson", "trapezoidal", "riemann")
  expect_equal(lf(d$x, integration = defaults)$L, lf(d$x)$L)
  fit <- pfr(y ~ lf(x, k = 6), data = d)
  legacy <- pfr(y ~ lf(x, k = 6, integration = "simpson_legacy"), data = d)
  for (model in list(fit, legacy)) {
    expect_equal(
      as.numeric(predict(model, newdata = d)),
      as.numeric(fitted(model))
    )
  }
})
