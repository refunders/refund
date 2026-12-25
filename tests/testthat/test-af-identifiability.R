# af(): functions of t only are not identified and removed from the basis (#144)

local({
  set.seed(144)
  n <- 100
  J <- 25
  argvals <- seq(0, 1, length.out = J)
  X <- matrix(rnorm(n * 6), n) %*%
    rbind(
      1, sin(2 * pi * argvals), cos(2 * pi * argvals), argvals,
      sin(4 * pi * argvals), cos(4 * pi * argvals)
    )
  tmat <- matrix(argvals, n, J, byrow = TRUE)
  L <- matrix(simpson_weights(J), n, J, byrow = TRUE)
  surface <- function(x, t) 5 * sin(0.7 * x) * cos(pi * t) + 10 * t^2
  y <- 40 + rowSums(L * surface(X, tmat)) + rnorm(n, sd = 0.3)
  P <- apply(X, 2, function(x) (rank(x) - 1) / (n - 1))

  surface_at_data <- function(fit) {
    sm <- fit$smooth[[1]]
    newdata <- data.frame(c(tmat), c(X), 1)
    names(newdata) <- c("X.tmat", "X.omat", "L.X")
    matrix(
      mgcv::PredictMat(sm, newdata) %*%
        fit$coefficients[sm$first.para:sm$last.para],
      n
    )
  }

  test_that("default af() terms are identified on DTI", {
    dti <- DTI[DTI$visit == 1 & complete.cases(DTI$cca), ]
    fit <- pfr(pasat ~ af(cca), data = dti)
    expect_equal(fit$rank, length(coef(fit, select = 0)))
    expect_lt(max(coef(fit)$se), 100)
    fitq <- pfr(pasat ~ af(cca, Qtransform = TRUE), data = dti)
    expect_equal(fitq$rank, length(coef(fitq, select = 0)))
    expect_lt(max(coef(fitq)$se), 50)
  })

  test_that("te() surfaces have full rank, the same fit, and are centred", {
    specs <- list(
      list(k = c(5, 5)),
      list(k = c(6, 5), bs = "ps", m = list(c(2, 3), c(2, 2))),
      list(k = c(5, 6), bs = "ps", m = list(c(2, 1), c(2, 2)))
    )
    for (Qtransform in c(FALSE, TRUE)) {
      for (args in specs) {
        fit <- eval(bquote(pfr(
          y ~ af(
            X, k = .(args$k), bs = .(if (is.null(args$bs)) "cr" else args$bs),
            m = .(if (is.null(args$m)) NA else args$m),
            Qtransform = .(Qtransform)
          ),
          method = "GCV.Cp"
        )))
        x <- if (Qtransform) P else X
        direct <- function(...) {
          eval(as.call(c(
            list(quote(mgcv::gam)),
            bquote(y ~ .(as.call(c(
              list(quote(te), quote(tmat), quote(x), by = quote(L)), args
            )))),
            list(...)
          )))
        }
        # same smoothing parameters: same fitted values, standard errors, edf
        ref <- direct(sp = fit$sp)
        expect_equal(as.vector(fitted(fit)), as.vector(fitted(ref)))
        expect_equal(
          as.vector(predict(fit, se.fit = TRUE)$se.fit),
          as.vector(predict(ref, se.fit = TRUE)$se.fit)
        )
        expect_equal(sum(fit$edf), sum(ref$edf))
        # same criterion: same smoothing parameters are selected
        ref <- direct()
        expect_equal(fit$gcv.ubre[[1]], ref$gcv.ubre[[1]], tolerance = 1e-5)
        expect_equal(
          as.vector(fitted(fit)), as.vector(fitted(ref)), tolerance = 1e-3
        )

        # all functions of t are removed: rank k_t * (k_x - 1) + intercept
        p <- args$k[1] * (args$k[2] - 1) + 1
        expect_length(fit$coefficients, p)
        expect_equal(fit$rank, p)
        expect_equal(qr(predict(fit, type = "lpmatrix"))$rank, p)
        expect_equal(attr(fit$smooth[[1]], "nCons"), args$k[1])
        # least squares projection of the surface at the data on the basis for t
        Bt <- fit$smooth[[1]]$margin[[1]]$X
        expect_lt(max(abs(crossprod(Bt, c(surface_at_data(fit))))), 1e-6)
      }
    }
  })

  test_that("s() and t2() surfaces lose the unpenalized function of t", {
    for (fit in list(
      pfr(y ~ af(X, basistype = "s", k = 15)),
      pfr(y ~ af(X, basistype = "t2", k = c(4, 4))),
      pfr(y ~ af(X, basistype = "s", k = 15, Qtransform = TRUE)),
      pfr(y ~ af(X, basistype = "t2", k = c(4, 4), Qtransform = TRUE))
    )) {
      expect_equal(fit$rank, length(fit$coefficients))
      expect_equal(attr(fit$smooth[[1]], "nCons"), 2)
    }
    fit <- pfr(y ~ af(X, basistype = "s", k = 15))
    # same fitted values as without the constraints
    ref <- penalized_ls_fitted(
      y, list(mgcv::s(tmat, X, by = L, k = 15)),
      list(tmat = tmat, X = X, L = L), fit$sp
    )
    expect_equal(as.vector(fitted(fit)), ref)
    # no linear trend of the average curve of surface values
    expect_lt(max(abs(crossprod(cbind(1, argvals), colSums(surface_at_data(fit))))), 1e-6)
  })

  test_that("surfaces are recovered up to a function of t", {
    fit <- pfr(y ~ af(X, k = c(7, 7)))
    truth <- surface(X, tmat)
    truth <- sweep(truth, 2, colMeans(truth))
    error <- surface_at_data(fit) - truth
    expect_lt(sqrt(mean(error^2)), 0.3 * sd(truth))
  })

  test_that("mixed model fitters and discrete covariates work", {
    skip_on_cran()
    # gamm() failed because of the redundant functions of t
    for (args in list(
      list(), list(Qtransform = TRUE), list(basistype = "t2", k = c(4, 4))
    )) {
      term <- as.call(c(list(quote(af), quote(X)), args))
      fit <- eval(bquote(pfr(y ~ .(term))))
      mixed <- eval(bquote(pfr(y ~ .(term), fitter = "gamm")))
      expect_equal(
        as.vector(mixed$gam$linear.predictors),
        as.vector(fitted(mixed$lme))
      )
      expect_equal(
        as.vector(mixed$gam$linear.predictors),
        as.vector(fitted(fit)),
        tolerance = 1e-3
      )
    }
    if (requireNamespace("gamm4", quietly = TRUE)) {
      # method = NULL is not known to gamm4()
      mixed <- suppressWarnings(
        pfr(y ~ af(X, basistype = "t2", k = c(4, 4)), fitter = "gamm4")
      )
      expect_equal(
        as.vector(mixed$gam$linear.predictors),
        as.vector(fitted(fit)),
        tolerance = 1e-3
      )
    }
    big <- pfr(y ~ af(X), fitter = "bam", method = "fREML")
    disc <- pfr(y ~ af(X), fitter = "bam", method = "fREML", discrete = TRUE)
    expect_equal(disc$rank, length(disc$coefficients))
    expect_equal(as.vector(fitted(disc)), as.vector(fitted(big)), tolerance = 1e-2)
  })

  test_that("functions of t are kept if they are identified", {
    # weights with different sums: constants are identified, but functions that
    # integrate to zero are not
    Lvar <- L * rexp(n)
    fit <- pfr(y ~ af(X, L = Lvar))
    ref <- penalized_ls_fitted(
      y, list(mgcv::te(tmat, X, by = Lvar)),
      list(tmat = tmat, X = X, Lvar = Lvar), fit$sp
    )
    expect_equal(as.vector(fitted(fit)), ref)
    expect_equal(fit$rank, length(fit$coefficients))
    # intercept and 5 * 5 coefficients, without 4 of the 5 functions of t
    expect_length(fit$coefficients, 1 + 5 * 5 - 4)
    expect_true(all(is.finite(coef(fit)$se)))
    # weights with a different shape for each curve
    Lvar <- L * matrix(rexp(n * J), n)
    fit <- pfr(y ~ af(X, L = Lvar))
    ref <- mgcv::gam(y ~ te(tmat, X, by = Lvar), method = "REML")
    expect_equal(unname(fit$coefficients), unname(ref$coefficients))
    # different grids with the same weights: sum_j L_j g(t_ij) varies
    tvar <- tmat^runif(n, 0.6, 1.5)
    fit <- pfr(y ~ af(X, argvals = tvar, L = L))
    ref <- mgcv::gam(y ~ te(tvar, X, by = L), method = "REML")
    expect_equal(unname(fit$coefficients), unname(ref$coefficients))
    # equal sums for all curves although the weights differ
    flip <- rep(c(TRUE, FALSE), length.out = n)
    Lalt <- L
    Lalt[flip, ] <- matrix(
      refund:::compute_integration_weights(t(argvals), "trapezoidal"),
      sum(flip), J, byrow = TRUE
    )
    fit <- pfr(y ~ af(X, L = Lalt))
    expect_equal(fit$rank, length(fit$coefficients))
  })

  test_that("identified surfaces and user-defined constraints are left alone", {
    # penalties without a null space
    fit <- pfr(y ~ af(X, basistype = "s", bs = "ts", k = 15))
    ref <- mgcv::gam(y ~ s(tmat, X, by = L, bs = "ts", k = 15), method = "REML")
    expect_equal(as.vector(fitted(fit)), as.vector(fitted(ref)))
    expect_equal(unname(fit$coefficients), unname(ref$coefficients))
    fit <- pfr(y ~ af(X, bs = c("cr", "cs")))
    ref <- mgcv::gam(y ~ te(tmat, X, by = L, bs = c("cr", "cs")), method = "REML")
    expect_equal(unname(fit$coefficients), unname(ref$coefficients))
    # point constraint
    fit <- pfr(y ~ af(X, basistype = "s", k = 15, pc = c(0.5, 0)))
    expect_equal(
      as.vector(coef(fit, coords = list(X.tmat = 0.5, X.omat = 0))$value), 0
    )
  })
})
