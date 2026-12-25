# vis.pfr() (#153): the plotted values are compared with values that mgcv
# computes for the same fit and with direct mgcv fits.

local({
  data(DTI, package = "refund", envir = environment())
  use <- DTI$visit == 1 & DTI$case == 1 & complete.cases(DTI$cca) &
    complete.cases(DTI$rcst) & !is.na(DTI$pasat)
  y <- DTI$pasat[use]
  X <- unclass(DTI$cca[use, ])
  W <- unclass(DTI$rcst[use, ])
  n <- length(y)
  J <- ncol(X)
  tmat <- matrix(seq(0, 1, length.out = J), n, J, byrow = TRUE)
  set.seed(1531)
  z <- rnorm(n)

  # values of the surface of the smooth `label` according to predict.gam()
  reference <- function(fit, x, t, xname = "X", label = ".omat") {
    newdata <- data.frame(x, t, 1)
    names(newdata) <- c(paste0(xname, c(".omat", ".tmat")), paste0("L.", xname))
    newdata[setdiff(all.vars(fit$pred.formula), names(newdata))] <- 0
    pred <- mgcv::predict.gam(fit, newdata = newdata, type = "terms")
    unname(pred[, grep(paste0(xname, label), colnames(pred), fixed = TRUE)])
  }
  levelplot_data <- function(p) c(p$panel.args[[1]], p$panel.args.common)

  fit <- pfr(y ~ z + lf(W, k = 6) + af(X, k = c(5, 5), bs = "ps",
                                      m = list(c(2, 1), c(2, 2))))

  test_that("vis.pfr() plots the surface that mgcv computes", {
    skip_if_not_installed("lattice")
    pdf(NULL)
    on.exit(dev.off())
    # the only bivariate smooth is the default
    surf <- vis.pfr(fit)
    expect_named(surf, c("x", "t", "fit"))
    expect_equal(range(surf$x), range(X))
    expect_equal(range(surf$t), c(0, 1))
    grid <- expand.grid(x = surf$x, t = surf$t)
    expect_equal(c(surf$fit), reference(fit, grid$x, grid$t))
    expect_gt(diff(range(surf$fit)), 0)
    expect_equal(vis.pfr(fit, select = 2, theta = 10), surf)

    cont <- vis.pfr(fit, plot.type = "contour")
    expect_s3_class(cont, "trellis")
    expect_no_error(print(cont))
    # t is on the horizontal axis
    cd <- levelplot_data(cont)
    expect_equal(c(cd$z), reference(fit, cd$y, cd$x))
    expect_equal(range(cd$y), range(X))
    expect_equal(cont$xlab, "t")
    expect_equal(cont$ylab, "X")
    # same surface as coef()
    cf <- coef(fit, select = 2, coords = list(X.omat = surf$x, X.tmat = surf$t))
    ord <- order(cf$X.argvals, cf$X)
    expect_equal(as.vector(cf$value)[ord], c(surf$fit))
  })

  test_that("vis.pfr() slices agree with plot.gam() including the bands", {
    pdf(NULL)
    on.exit(dev.off())
    gamfit <- fit
    class(gamfit) <- setdiff(class(gamfit), "pfr")
    pd <- plot(
      gamfit, select = 2, seWithMean = TRUE, n2 = 200, scheme = 2, too.far = 0
    )[[2]]
    expect_equal(pd$xlab, "X.tmat")
    reffit <- matrix(pd$fit, 200, 200)
    refse <- matrix(plot_gam_se(pd), 200, 200)

    xsl <- vis.pfr(fit, xval = pd$y[70])
    expect_named(xsl, c("x", "t", "fit", "se", "lower", "upper"))
    expect_equal(xsl$t, pd$x)
    expect_equal(xsl$fit, reffit[, 70])
    expect_equal(xsl$se, refse[, 70])
    expect_equal(xsl$lower, xsl$fit - 2 * xsl$se)
    expect_equal(xsl$upper, xsl$fit + 2 * xsl$se)
    # no offset, although the design matrix has non-zero column means
    expect_gt(abs(sum(fit$cmX)), 0.1)

    tsl <- vis.pfr(fit, tval = pd$x[120])
    expect_equal(tsl$x, pd$y)
    expect_equal(tsl$fit, reffit[120, ])
    expect_equal(tsl$se, refse[120, ])
    expect_warning(
      both <- vis.pfr(fit, xval = pd$y[70], tval = 0.5),
      "Only first specified value"
    )
    expect_equal(both, xsl)
  })

  test_that("vis.pfr(deriv2 = TRUE) plots second derivatives in x", {
    pdf(NULL)
    on.exit(dev.off())
    rx <- range(X)
    h <- 1e-3
    d2 <- function(f) {
      (-f(2 * h) + 16 * f(h) - 30 * f(0) + 16 * f(-h) - f(-2 * h)) / (12 * h^2)
    }
    d2t <- vis.pfr(fit, tval = 0.4, deriv2 = TRUE)
    inner <- d2t$x > rx[1] + 2 * h & d2t$x < rx[2] - 2 * h
    ref <- d2(function(h) reference(fit, d2t$x[inner] + h, 0.4))
    expect_gt(max(abs(ref)), 1)
    expect_lt(max(abs(d2t$fit[inner] - ref)) / max(abs(ref)), 1e-3)

    d2x <- vis.pfr(fit, xval = 0.5, deriv2 = TRUE)
    ref <- d2(function(h) reference(fit, 0.5 + h, d2x$t))
    expect_lt(max(abs(d2x$fit - ref)) / max(abs(ref)), 1e-3)

    sm <- fit$smooth[[2]]
    idx <- sm$first.para:sm$last.para
    D2 <- d2(function(h) {
      mgcv::PredictMat(sm, data.frame(X.omat = 0.5 + h, X.tmat = d2x$t, L.X = 1))
    })
    se_ref <- sqrt(rowSums((D2 %*% fit$Vp[idx, idx]) * D2))
    expect_lt(max(abs(d2x$se - se_ref)) / max(se_ref), 1e-3)
  })

  test_that("vis.pfr() plots quantile transformed terms on the quantile scale", {
    skip_if_not_installed("lattice")
    pdf(NULL)
    on.exit(dev.off())
    fitq <- pfr(y ~ af(X, k = c(5, 5), Qtransform = TRUE) + z)
    P <- apply(X, 2, function(x) (rank(x) - 1) / (n - 1))
    # surface at the quantiles of the data: use the curve values there
    j <- 30
    o <- order(X[, j])
    tsl <- vis.pfr(fitq, tval = tmat[1, j])
    expect_equal(range(tsl$x), c(0, 1))
    xraw <- approx(P[o, j], X[o, j], xout = tsl$x)$y
    expect_equal(tsl$fit, reference(fitq, xraw, tmat[1, j]))

    surf <- vis.pfr(fitq)
    expect_equal(range(surf$x), c(0, 1))
    cont <- vis.pfr(fitq, plot.type = "contour")
    expect_equal(cont$ylab, "p")
    expect_equal(range(levelplot_data(cont)$y), c(0, 1))
    # the integrals of the plotted surface are the values of the term
    trm <- predict(fitq, type = "terms")[, "te(X.tmat,X.omat):L.X"]
    at_data <- sapply(seq_len(J), function(j) {
      sl <- vis.pfr(fitq, tval = tmat[1, j])
      approx(sl$x, sl$fit, xout = P[1:3, j])$y
    })
    direct <- rowSums(fitq$pfr$ft[[1]]$L[1:3, ] * at_data)
    expect_equal(direct, unname(trm[1:3]), tolerance = 1e-3)
    expect_no_error(vis.pfr(fitq, tval = 0.7, deriv2 = TRUE))
  })

  test_that("vis.pfr() selects terms and works for other bivariate smooths", {
    skip_if_not_installed("lattice")
    pdf(NULL)
    on.exit(dev.off())
    v <- rev(z)
    fit2 <- pfr(y ~ af(X, k = c(4, 4)) + te(z, v, k = c(4, 4)) + s(v, k = 4))
    expect_equal(range(vis.pfr(fit2)$x), range(X))
    surf <- vis.pfr(fit2, select = 2)
    grid <- expand.grid(v = surf$x, z = surf$t)
    new <- data.frame(grid, X.omat = 0.5, X.tmat = 0.5, L.X = 0)
    ref <- mgcv::predict.gam(fit2, newdata = new, type = "terms")
    expect_equal(c(surf$fit), unname(ref[, "te(z,v)"]))
    expect_s3_class(vis.pfr(fit2, 2, plot.type = "contour"), "trellis")
    expect_error(vis.pfr(fit2, select = 3), "not a multivariate")
    expect_error(vis.pfr(fit2, select = 4), "index of a smooth term")
    expect_error(vis.pfr(fit2, plot.type = "nope"), "plot.type")
  })

  test_that("vis.pfr() works with the old af() interface", {
    pdf(NULL)
    on.exit(dev.off())
    # arguments of the smooth are in the order x, t
    fito <- suppressWarnings(pfr(y ~ af(X, splinepars = list(k = c(5, 5)))))
    tsl <- vis.pfr(fito, tval = 0.5)
    expect_equal(range(tsl$x), range(fito$model$X.omat))
    expect_equal(tsl$fit, reference(fito, tsl$x, tsl$t))
  })
})
