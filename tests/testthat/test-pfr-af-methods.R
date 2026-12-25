# Methods for fits with af() and repeated terms (#154)

local({
  set.seed(1541)
  n <- 60
  J <- 21
  argvals <- seq(0, 1, length.out = J)
  dat <- data.frame(z = rnorm(n))
  curves <- function() {
    matrix(rnorm(n * 6), n) %*%
      rbind(
        1, sin(2 * pi * argvals), cos(2 * pi * argvals), argvals,
        sin(4 * pi * argvals), cos(4 * pi * argvals)
      ) +
      matrix(rnorm(n * J, sd = 0.3), n)
  }
  dat$A <- curves()
  dat$B <- curves()
  dat$y <- rowMeans(sin(dat$A)) + 0.3 * dat$z + rnorm(n, sd = 0.1)
  test <- 1:7
  new <- lapply(dat[c("z", "A", "B")], function(x) {
    if (is.matrix(x)) x[test, ] + 0.1 else x[test] + 0.1
  })
  # first order penalty for t: the surface is identified
  m <- list(c(2, 1), c(2, 2))
  P <- apply(dat$A, 2, function(x) (rank(x) - 1) / (n - 1))

  fit <- pfr(y ~ af(A, k = c(5, 5), bs = "ps", m = m) + z, data = dat)
  fitq <- pfr(
    y ~ af(A, k = c(5, 5), bs = "ps", m = m, Qtransform = TRUE) + z,
    data = dat
  )

  test_that("coef.pfr() returns af() surfaces on both scales", {
    # reference for the quantile scale: direct fit to the quantiles
    tmat <- matrix(argvals, n, J, byrow = TRUE)
    L <- fitq$pfr$ft[[1]]$L
    ref <- mgcv::gam(
      y ~ te(tmat, P, by = L, k = c(5, 5), bs = "ps", m = m) + z,
      data = list(y = dat$y, z = dat$z, tmat = tmat, P = P, L = L),
      sp = fitq$sp
    )
    expect_equal(unname(fitted(fitq)), unname(fitted(ref)))

    cq <- coef(fitq, Qtransform = TRUE, n = c(J, 11))
    expect_named(cq, c("A.argvals", "A.quantile", "value", "se"))
    expect_equal(range(cq$A.quantile), c(0, 1))
    pred <- af_surface_reference(ref, cq$A.quantile, cq$A.argvals)
    expect_equal(as.vector(cq$value), pred$fit)
    # coef() uses the covariance corrected for smoothing parameter uncertainty
    cq <- coef(fitq, Qtransform = TRUE, n = c(J, 11), useVc = FALSE)
    expect_equal(cq$se, pred$se)

    # original scale: curve values correspond to their quantiles
    i <- 3
    at_curve <- sapply(seq_len(J), function(j) {
      raw <- coef(
        fitq, coords = list(A.tmat = argvals[j], A.omat = dat$A[i, j])
      )
      p <- coef(
        fitq, Qtransform = TRUE,
        coords = list(A.tmat = argvals[j], A.omat = P[i, j])
      )
      expect_equal(raw$value, p$value)
      raw$value
    })
    trm <- predict(fitq, type = "terms")[, "te(A.tmat,A.omat):L.A"]
    expect_equal(sum(L[i, ] * at_curve), unname(trm[i]))
  })

  test_that("coef.pfr(Qtransform = TRUE) works for untransformed fits", {
    trm <- predict(fit, type = "terms")[, "te(A.tmat,A.omat):L.A"]
    i <- 5
    at_curve <- sapply(seq_len(J), function(j) {
      coef(
        fit, Qtransform = TRUE,
        coords = list(A.tmat = argvals[j], A.omat = P[i, j])
      )$value
    })
    expect_equal(sum(fit$pfr$ft[[1]]$L[i, ] * at_curve), unname(trm[i]))
    # a single point between the observed argument values
    expect_true(is.finite(coef(
      fit, Qtransform = TRUE, coords = list(A.tmat = 0.513, A.omat = 0.5)
    )$value))
    expect_true(is.finite(coef(
      fitq, coords = list(A.tmat = 0.513, A.omat = 0.5)
    )$value))
    # missing coordinates are filled in on the quantile scale
    cf <- coef(fit, Qtransform = TRUE, coords = list(A.tmat = 0.5), n = 5)
    expect_equal(cf$A.quantile, seq(0, 1, length.out = 5))
    # no effect on other terms
    fit_lf <- pfr(y ~ lf(A, k = 5), data = dat)
    expect_equal(coef(fit_lf, Qtransform = TRUE), coef(fit_lf))
  })

  test_that("variables in the workspace do not affect af() terms", {
    old <- intersect(c("x0", "t0", "retNA"), ls(globalenv()))
    skip_if(length(old) > 0, "variables exist in the global environment")
    assign("x0", 1, envir = globalenv())
    assign("t0", 1, envir = globalenv())
    assign("retNA", "a", envir = globalenv())
    on.exit(rm("x0", "t0", "retNA", envir = globalenv()))
    pdf(NULL)
    on.exit(dev.off(), add = TRUE)
    refit <- pfr(
      y ~ af(A, k = c(5, 5), bs = "ps", m = m, Qtransform = TRUE) + z,
      data = dat
    )
    expect_equal(coef(refit), coef(fitq))
    expect_equal(predict(refit, newdata = new), predict(fitq, newdata = new))
    expect_equal(
      QTFunc(rep(argvals, each = n), c(dat$A), retNA = FALSE),
      c(P)
    )
    expect_no_error(plot(fit, Qtransform = TRUE, scheme = 2))
  })

  test_that("dt smooths store the data for each transformation separately", {
    # one function in the workspace, used for two smooths
    env <- new.env(parent = globalenv())
    tf <- function(x) (x - min(x0)) / (max(x0) - min(x0))
    environment(tf) <- env
    dt <- data.frame(y = dat$y, u = dat$z, v = 10 * dat$A[, 1])
    fit_dt <- mgcv::gam(
      y ~ s(u, bs = "dt", k = 5, xt = list(tf = tf)) +
        s(v, bs = "dt", k = 5, xt = list(tf = tf)),
      data = dt
    )
    expect_length(ls(env), 0)
    expect_equal(
      as.numeric(predict(fit_dt, newdata = dt)),
      as.numeric(fitted(fit_dt))
    )
  })

  test_that("predict.pfr(type = 'lpmatrix') gives the linear predictor", {
    fits <- list(
      af = fit,
      af_quantile = fitq,
      lf = pfr(y ~ lf(A, k = 5) + z, data = dat),
      peer = pfr(y ~ peer(A) + z, data = dat),
      fpc = pfr(y ~ fpc(A, k = 10) + z, data = dat),
      several = pfr(y ~ lf(A, k = 5) + z + af(B, k = c(4, 4)), data = dat)
    )
    newdf <- data.frame(z = new$z)
    newdf$A <- new$A
    newdf$B <- new$B
    for (nm in names(fits)) {
      f <- fits[[nm]]
      for (nd in list(new, newdf)) {
        lp <- predict(f, newdata = nd, type = "lpmatrix")
        expect_equal(dim(lp), c(length(test), length(f$coefficients)), info = nm)
        expect_equal(
          as.vector(lp %*% f$coefficients),
          as.vector(predict(f, newdata = nd)),
          info = nm
        )
      }
    }
  })

  test_that("predict.pfr(type = 'lpmatrix') accepts another grid", {
    sub <- seq(1, J, by = 2)
    L <- matrix(1 / length(sub), length(test), length(sub))
    tmat <- matrix(argvals[sub], length(test), length(sub), byrow = TRUE)
    nd <- list(A = new$A[, sub], z = new$z)
    expect_error(predict(fit, newdata = nd, type = "lpmatrix"), "attributes L")
    attr(nd, "L") <- L
    attr(nd, "tmat") <- tmat
    lp <- predict(fit, newdata = nd, type = "lpmatrix")
    expect_equal(
      as.vector(lp %*% fit$coefficients),
      as.vector(mgcv::predict.gam(
        fit,
        newdata = list(A.omat = nd$A, A.tmat = tmat, L.A = L, z = new$z)
      ))
    )
    fit_lf <- pfr(y ~ lf(A, k = 5) + z, data = dat)
    lp <- predict(fit_lf, newdata = nd, type = "lpmatrix")
    expect_equal(
      as.vector(lp %*% fit_lf$coefficients),
      as.vector(mgcv::predict.gam(
        fit_lf, newdata = list(A.tmat = tmat, L.A = L * nd$A, z = new$z)
      ))
    )
  })

  test_that("predict() works for repeated terms with different bases", {
    fits <- suppressWarnings(list(
      pfr(y ~ lf(A, k = 5) + lf(A, k = 6, bs = "ps") + z, data = dat),
      pfr(y ~ af(A, k = c(5, 5)) + af(A, k = c(4, 4), bs = "ps"), data = dat),
      fgam(
        y ~ lf(A, k = 3, presmooth = "fpca.sc") +
          lf(A, k = 6, bs = "ps", presmooth = "fpca.sc") + z,
        data = dat
      )
    ))
    for (f in fits) {
      expect_length(f$smooth, 2)
      expect_equal(
        as.numeric(predict(f, newdata = list(A = dat$A, z = dat$z))),
        as.numeric(fitted(f))
      )
    }
  })

  test_that("repeated terms with the same basis work or are refused", {
    # gam.side() in mgcv <= 1.9-1 removes all coefficients of the second term:
    # this has to be an error. Newer versions only remove functions that are
    # not penalized: the model is identified by the penalties and has to work.
    pdf(NULL)
    on.exit(dev.off())
    A <- unclass(dat$A)
    tmat <- matrix(argvals, n, J, byrow = TRUE)
    LA <- A * simpson_weights(J)[col(A)]
    lf5 <- mgcv::s(tmat, by = LA, k = 5)
    cases <- list(
      list(
        fitter = pfr,
        formula = y ~ lf(A, k = 5) + lf(A, k = 5, bs = "tp"),
        specs = list(lf5, lf5)
      ),
      list(
        fitter = fgam,
        formula = y ~ lf(A, k = 5) + lf(A, k = 5, bs = "tp"),
        specs = list(lf5, lf5)
      ),
      list(
        fitter = pfr,
        formula = y ~ peer(A) + peer(A, pentype = "D")
      )
    )
    for (case in cases) {
      f <- tryCatch(
        suppressWarnings(case$fitter(case$formula, data = dat)),
        error = identity
      )
      if (packageVersion("mgcv") <= "1.9.1") {
        expect_s3_class(f, "error")
      }
      if (inherits(f, "error")) {
        expect_match(
          conditionMessage(f),
          "^Smooth term number 2, s\\(A\\.tmat\\):L.*A, has no coefficients"
        )
        next
      }
      expect_length(f$smooth, 2)
      expect_equal(f$rank, length(f$coefficients))
      expect_true(all(is.finite(f$Vp)))
      expect_equal(nrow(summary(f)$s.table), 2)
      expect_length(plot(f), 2)
      trms <- predict(f, type = "terms")
      expect_equal(
        unname(rowSums(trms)) + attr(trms, "constant")[[1]],
        as.vector(fitted(f))
      )
      expect_equal(
        as.vector(predict(f, newdata = list(A = dat$A[test, ]))),
        as.vector(fitted(f))[test]
      )
      if (!is.null(case$specs)) {
        # the sum of two smooths with separate penalties
        ref <- penalized_ls_fitted(
          dat$y, case$specs, list(tmat = tmat, LA = LA), f$sp
        )
        expect_equal(as.vector(fitted(f)), ref, tolerance = 1e-6)
      }
    }
  })

  test_that("smooth terms without coefficients are an error", {
    smooths <- list(
      list(label = "s(A.tmat):L.A", first.para = 2, last.para = 6),
      list(label = "s(A.tmat):L.A", first.para = 7, last.para = 6)
    )
    expect_error(
      check_empty_smooths(smooths),
      "Smooth term number 2, s(A.tmat):L.A, has no coefficients",
      fixed = TRUE
    )
    expect_no_error(check_empty_smooths(smooths[1]))
  })

  test_that("fgam() refuses terms with conflicting data for one covariate", {
    msg <- "different data under the same name 'L.A'"
    expect_error(fgam(y ~ lf(A, k = 5) + af(A, k = c(5, 5)), data = dat), msg)
    expect_error(fgam(y ~ af(A, k = c(5, 5)) + lf(A, k = 5), data = dat), msg)
  })

  test_that("predict() transforms new curves for the old af() interface", {
    fits <- suppressWarnings(list(
      fgam(
        y ~ af(A, splinepars = list(k = c(5, 5)), presmooth = FALSE,
               Qtransform = TRUE) + z,
        data = dat
      ),
      pfr(
        y ~ af(A, splinepars = list(k = c(5, 5)), Qtransform = TRUE) + z,
        data = dat
      )
    ))
    for (f in fits) {
      expect_equal(
        as.numeric(predict(f, newdata = list(A = dat$A, z = dat$z))),
        as.numeric(fitted(f))
      )
    }
    # new curves: same quantiles as in the new interface
    Pnew <- sapply(seq_len(J), function(j) {
      approx(dat$A[, j], P[, j], xout = new$A[, j], rule = 2)$y
    })
    f <- fits[[1]]
    ref <- mgcv::predict.gam(f, newdata = list(
      A.omat = Pnew,
      A.tmat = matrix(argvals, length(test), J, byrow = TRUE),
      L.A = f$fgam$ft[[1]]$L[test, ],
      z = new$z
    ))
    for (out in c(FALSE, TRUE)) {
      expect_equal(
        as.numeric(predict(f, newdata = new[c("A", "z")], PredOutOfRange = out)),
        as.numeric(ref)
      )
    }
    # fits from earlier versions contain ecdfs of the quantiles
    f$fgam$ft[[1]]$ecdflist <- apply(P, 2, ecdf)
    expect_error(predict(f, newdata = new[c("A", "z")]), "refit the model")
    # coordinates are in the order x, t
    cf <- coef(fits[[2]], Qtransform = TRUE, n = 5)
    expect_named(cf, c("A.quantile", "A.argvals", "value", "se"))
    expect_equal(range(cf$A.quantile), c(0, 1))
  })

  test_that("af_old_ecdf() handles ties and constant data", {
    x <- c(3, 1, 1, 2)
    expect_equal(af_old_ecdf(x)(x), (rank(x) - 1) / 3)
    expect_equal(af_old_ecdf(rep(0, 5))(c(0, 1)), c(0.5, 0.5))
  })
})
