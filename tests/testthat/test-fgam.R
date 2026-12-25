# fgam(), predict.fgam() and vis.fgam() (issues #116, #95).
#
# References are direct mgcv fits and mgcv predictions for data that are
# built here, not by fgam().

fgam_data <- function() {
  data(DTI, package = "refund", envir = environment())
  use <- DTI$visit == 1 & DTI$case == 1
  use <- use & complete.cases(DTI$cca) & complete.cases(DTI$rcst) &
    !is.na(DTI$pasat)
  set.seed(1161)
  list(
    y = DTI$pasat[use],
    X = unclass(DTI$cca[use, ]),
    W = unclass(DTI$rcst[use, ]),
    z = rnorm(sum(use))
  )
}

# composite Simpson weights for an odd number of equidistant points on [0, 1]
simpson01 <- function(J) {
  stopifnot(J %% 2 == 1)
  c(1, rep(c(4, 2), length.out = J - 2), 1) / (3 * (J - 1))
}

# surface values that mgcv computes for the smooth of an af() term
af_reference <- function(fit, x, t, xname = "X") {
  newdata <- data.frame(x, t, 1)
  names(newdata) <- c(paste0(xname, c(".omat", ".tmat")), paste0("L.", xname))
  other <- setdiff(all.vars(fit$pred.formula), names(newdata))
  newdata[other] <- 0
  pred <- mgcv::predict.gam(fit, newdata = newdata, type = "terms")
  unname(pred[, grep(paste0(xname, ".omat"), colnames(pred), fixed = TRUE)])
}

levelplot_data <- function(p) c(p$panel.args[[1]], p$panel.args.common)

local({
  d <- fgam_data()
  y <- d$y
  X <- d$X
  W <- d$W
  z <- d$z
  n <- length(y)
  J <- ncol(X)
  JW <- ncol(W)
  tmat <- matrix(seq(0, 1, length.out = J), n, J, byrow = TRUE)
  L <- matrix(simpson01(J), n, J, byrow = TRUE)
  smat <- matrix(seq(0, 1, length.out = JW), n, JW, byrow = TRUE)
  LW <- matrix(simpson01(JW), n, JW, byrow = TRUE)
  LWW <- LW * W
  train <- 1:50
  test <- 51:n

  fit <- fgam(y ~ af(X, k = c(5, 5)) + lf(W, k = 6) + z, subset = train)
  # the references use the same weights and smoothing parameters. They do not
  # identify the surface: af() adds constraints (#144)
  Lfit <- unname(fit$fgam$ft[[1]]$L)
  LWWfit <- unname(fit$fgam$ft[[2]]$L) * W
  ref <- mgcv::gam(
    y ~ te(tmat, X, by = Lfit, k = c(5, 5)) + s(smat, by = LWWfit, k = 6) + z,
    subset = train, sp = fit$sp
  )

  test_that("fgam() agrees with the equivalent mgcv fit", {
    expect_s3_class(fit, c("fgam", "gam"))
    expect_equal(sum(LW[1, ]), 1)
    expect_equal(unname(fit$fgam$ft[[1]]$L), L, tolerance = 1e-12)
    expect_equal(unname(fit$fgam$ft[[2]]$L), LW, tolerance = 1e-12)
    expect_equal(unname(fitted(fit)), unname(fitted(ref)))
    expect_equal(coef(fit)["z"], coef(ref)["z"])
    # smoothing parameters selected without the constraints
    ref_sp <- mgcv::gam(
      y ~ te(tmat, X, by = Lfit, k = c(5, 5)) + s(smat, by = LWWfit, k = 6) + z,
      subset = train
    )
    expect_equal(unname(fitted(fit)), unname(fitted(ref_sp)), tolerance = 1e-4)
  })

  test_that("predict.fgam() without newdata returns the fitted values", {
    expect_equal(as.vector(predict(fit)), as.vector(fitted(fit)))
    expect_equal(dim(predict(fit, type = "lpmatrix")), c(50, length(coef(fit))))
  })

  test_that("predict.fgam() for new curves agrees with mgcv predictions", {
    new <- list(X = X[test, ], W = W[test, ], z = z[test])
    refnew <- list(
      X = X[test, ], tmat = tmat[test, ], Lfit = L[test, ],
      smat = smat[test, ], LWWfit = LWW[test, ], z = z[test]
    )
    expect_equal(
      unname(predict(fit, newdata = new)),
      unname(mgcv::predict.gam(ref, newdata = refnew))
    )
    expect_equal(
      unname(predict(fit, newdata = new, type = "link")),
      unname(mgcv::predict.gam(ref, newdata = refnew))
    )
    se <- predict(fit, newdata = new, se.fit = TRUE)
    refse <- mgcv::predict.gam(ref, newdata = refnew, se.fit = TRUE)
    expect_equal(unname(se$se.fit), unname(refse$se.fit))

    # rows of the fitted data reproduce the fitted values
    expect_equal(
      as.vector(predict(
        fit, newdata = list(X = X[1:5, ], W = W[1:5, ], z = z[1:5])
      )),
      as.vector(fitted(fit)[1:5])
    )
  })

  test_that("predict.fgam(type = 'terms') returns the integrals of the terms", {
    new <- list(X = X[test, ], W = W[test, ], z = z[test])
    trms <- predict(fit, newdata = new, type = "terms")
    expect_equal(nrow(trms), length(test))
    expect_setequal(
      colnames(trms),
      c("z", "te(X.tmat,X.omat):L.X", "s(W.tmat):L.W")
    )
    expect_equal(
      as.vector(rowSums(trms) + attr(trms, "constant")),
      as.vector(predict(fit, newdata = new))
    )

    # af term: sum_j L_j F(X_i(t_j), t_j), with F from the reference fit
    surface <- function(x, t) af_surface_reference(ref, x, t)$fit
    af_direct <- sapply(test, function(i) {
      sum(L[i, ] * surface(X[i, ], tmat[i, ]))
    })
    expect_equal(unname(trms[, "te(X.tmat,X.omat):L.X"]), af_direct)

    # lf term: sum_j L_j W_i(s_j) beta(s_j)
    beta <- mgcv::predict.gam(
      ref,
      newdata = data.frame(
        X = 0, tmat = 0, Lfit = 0, smat = smat[1, ], LWWfit = 1, z = 0
      ),
      type = "terms"
    )[, "s(smat):LWWfit"]
    expect_equal(
      unname(trms[, "s(W.tmat):L.W"]),
      as.vector(LWW[test, ] %*% beta)
    )
    expect_equal(unname(trms[, "z"]), unname(coef(ref)["z"] * z[test]))

    # terms selected by the name of the covariate, standard errors
    sel <- predict(fit, newdata = new, type = "terms", terms = c("W", "X"))
    expect_equal(sort(colnames(sel)), c("W", "X"))
    expect_equal(sel[, "X"], trms[, "te(X.tmat,X.omat):L.X"])
    expect_equal(sel[, "W"], trms[, "s(W.tmat):L.W"])
    selse <- predict(
      fit, newdata = new, type = "terms", terms = "X", se.fit = TRUE
    )
    expect_equal(colnames(selse$fit), "X")
    expect_equal(colnames(selse$se.fit), "X")
    expect_equal(selse$fit[, "X"], trms[, "te(X.tmat,X.omat):L.X"])
    expect_error(
      predict(fit, newdata = new, type = "terms", terms = "nope"),
      "Invalid terms"
    )
  })

  test_that("predict.fgam(type = 'lpmatrix') gives the linear predictor", {
    new <- list(X = X[test, ], W = W[test, ], z = z[test])
    lp <- predict(fit, newdata = new, type = "lpmatrix")
    expect_equal(dim(lp), c(length(test), length(coef(fit))))
    expect_equal(
      as.vector(lp %*% coef(fit)),
      as.vector(predict(fit, newdata = new, type = "link"))
    )
  })

  test_that("predict.fgam(type = 'lpmatrix') accepts another grid", {
    # every second argument value, with the Simpson weights for that grid
    fita <- fgam(y ~ af(X, k = c(5, 5)) + z, subset = train)
    refa <- mgcv::gam(
      y ~ te(tmat, X, by = Lfit, k = c(5, 5)) + z, subset = train, sp = fita$sp
    )
    sub <- seq(1, J, by = 2)
    Lsub <- matrix(simpson01(length(sub)), length(test), length(sub), byrow = TRUE)
    new <- list(X = X[test, sub], z = z[test])
    attr(new, "L") <- Lsub
    attr(new, "tmat") <- tmat[test, sub]
    lp <- predict(fita, newdata = new, type = "lpmatrix")
    expect_equal(dim(lp), c(length(test), length(coef(fita))))
    direct <- mgcv::predict.gam(
      refa,
      newdata = list(
        X = X[test, sub], tmat = tmat[test, sub], Lfit = Lsub, z = z[test]
      )
    )
    # The constraints for functions of t fix sum_j L_j g(t_j) for the original
    # grid. For this one, it differs from zero by the quadrature error.
    pred <- as.vector(lp %*% coef(fita))
    difference <- pred - as.vector(direct)
    # rounding error is relative to the predictions, not to their difference
    expect_equal(pred, as.vector(direct) + mean(difference))
    expect_lt(abs(mean(difference)), 1e-3 * sd(direct))
    # close to the predictions from the full grid
    full <- predict(fita, newdata = list(X = X[test, ], z = z[test]))
    expect_lt(max(abs(direct - full)), 0.05 * sd(full))
    expect_error(
      predict(fita, newdata = list(X = X[test, sub], z = z[test])),
      "same observation times"
    )
    expect_error(
      predict(
        fita, newdata = list(X = X[test, sub], z = z[test]), type = "lpmatrix"
      ),
      "supply attributes L and tmat"
    )
  })

  test_that("predict.fgam() sets missing scalar covariates to their means", {
    at_mean <- predict(fit, newdata = list(X = X[test, ], W = W[test, ]))
    expect_equal(
      unname(at_mean),
      unname(predict(
        fit,
        newdata = list(
          # the mean over the data given to fgam(), not only over `subset`
          X = X[test, ], W = W[test, ], z = rep(mean(z), length(test))
        )
      ))
    )
    expect_error(
      predict(fit, newdata = list(X = X[test, ], z = z[test])),
      "functional covariates"
    )

    g <- factor(rep(c("a", "b", "b"), length.out = n))
    fitg <- fgam(y ~ lf(W, k = 5) + g + z)
    expect_equal(
      unname(predict(fitg, newdata = list(W = W[1:6, ]))),
      unname(predict(
        fitg,
        newdata = list(
          W = W[1:6, ], g = factor(rep("b", 6), levels = c("a", "b")),
          z = rep(mean(z), 6)
        )
      ))
    )
  })

  test_that("predict.fgam() handles quantile transformed af terms", {
    fitq <- fgam(y ~ af(X, k = c(5, 5), Qtransform = TRUE) + z, subset = train)
    Xtr <- X[train, ]
    P <- apply(Xtr, 2, function(x) (rank(x) - 1) / (length(x) - 1))
    Ptest <- sapply(seq_len(J), function(j) {
      approx(Xtr[, j], P[, j], xout = X[test, j], rule = 2)$y
    })
    Pall <- rbind(P, Ptest)
    refq <- mgcv::gam(
      y ~ te(tmat, Pall, by = Lfit, k = c(5, 5)) + z,
      subset = train, sp = fitq$sp
    )
    # At the same smoothing parameters, the fits only differ by rounding error.
    # It is larger than usual since the reference is not identified, i.e. its
    # penalized least squares problem is numerically singular, and since the
    # larger smoothing parameter is about 5e6. It depends on the platform.
    expect_equal(unname(fitted(fitq)), unname(fitted(refq)), tolerance = 1e-6)
    expect_equal(
      unname(predict(fitq, newdata = list(X = X[test, ], z = z[test]))),
      unname(mgcv::predict.gam(
        refq,
        newdata = list(
          Pall = Ptest, tmat = tmat[test, ], Lfit = L[test, ], z = z[test]
        )
      )),
      tolerance = 1e-6
    )
    expect_equal(
      as.vector(predict(fitq, newdata = list(X = X[1:5, ], z = z[1:5]))),
      as.vector(fitted(fitq)[1:5])
    )
  })

  test_that("predict.fgam() applies the presmoothing of the fit to new data", {
    fitp <- fgam(
      y ~ af(X, k = c(4, 4), presmooth = "bspline") +
        lf(W, k = 5, presmooth = "interpolate")
    )
    expect_equal(
      as.vector(predict(fitp, newdata = list(X = X[1:6, ], W = W[1:6, ]))),
      as.vector(fitted(fitp)[1:6])
    )
  })

  test_that("vis.fgam() plots the surface that mgcv computes", {
    skip_if_not_installed("lattice")
    pdf(NULL)
    on.exit(dev.off())

    surf <- vis.fgam(fit)
    expect_named(surf, c("x", "t", "fit"))
    expect_equal(range(surf$x), range(X[train, ]))
    expect_equal(range(surf$t), c(0, 1))
    grid <- expand.grid(x = surf$x, t = surf$t)
    expect_equal(c(surf$fit), af_reference(fit, grid$x, grid$t))
    expect_gt(diff(range(surf$fit)), 0)
    # same result if the term is named, other viewing angle
    expect_equal(vis.fgam(fit, af.term = "X", theta = 20), surf)

    cont <- vis.fgam(fit, plot.type = "contour")
    expect_s3_class(cont, "trellis")
    expect_no_error(print(cont))
    cd <- levelplot_data(cont)
    expect_equal(c(cd$z), af_reference(fit, cd$x, cd$y))
    expect_equal(range(cd$x), range(X[train, ]))
    expect_equal(range(cd$y), c(0, 1))
    expect_equal(cont$xlab, "x")
    expect_equal(cont$ylab, "t")

    # the surface gives the term: sum_j L_j F(X_i(t_j), t_j)
    trm <- predict(fit, type = "terms")[, "te(X.tmat,X.omat):L.X"]
    direct <- sapply(1:5, function(i) {
      sum(L[i, ] * af_reference(fit, X[i, ], tmat[i, ]))
    })
    expect_equal(unname(trm[1:5]), direct)
  })

  test_that("vis.fgam() slices agree with plot.gam() including the bands", {
    skip_on_cran()
    pdf(NULL)
    on.exit(dev.off())
    # plot.gam() evaluates the smooth on a grid over the same ranges
    pd <- plot(
      fit, select = 1, seWithMean = TRUE, n2 = 200, scheme = 2, too.far = 0
    )[[1]]
    expect_equal(pd$xlab, "X.tmat")
    reffit <- matrix(pd$fit, 200, 200)
    refse <- matrix(plot_gam_se(pd), 200, 200)

    xsl <- vis.fgam(fit, xval = pd$y[70])
    expect_named(xsl, c("x", "t", "fit", "se", "lower", "upper"))
    expect_equal(xsl$t, pd$x)
    expect_equal(xsl$x, rep(pd$y[70], 200))
    expect_equal(xsl$fit, reffit[, 70])
    expect_equal(xsl$se, refse[, 70])
    expect_equal(xsl$lower, xsl$fit - 2 * xsl$se)
    expect_equal(xsl$upper, xsl$fit + 2 * xsl$se)
    expect_equal(xsl$fit, af_reference(fit, xsl$x, xsl$t))

    tsl <- vis.fgam(fit, tval = pd$x[120])
    expect_equal(tsl$x, pd$y)
    expect_equal(tsl$fit, reffit[120, ])
    expect_equal(tsl$se, refse[120, ])

    # bands include the uncertainty about the intercept: wider than the
    # standard errors of the centred term alone
    lp <- predict(
      fit,
      newdata = list(X = X[test, ], W = W[test, ], z = z[test]),
      type = "lpmatrix"
    )
    idx <- grep("X.omat", colnames(lp), fixed = TRUE)
    B <- mgcv::PredictMat(
      fit$smooth[[1]],
      data.frame(X.omat = tsl$x, X.tmat = tsl$t, L.X = 1)
    )
    se_centred <- sqrt(rowSums((B %*% fit$Vp[idx, idx]) * B))
    expect_true(all(tsl$se > se_centred))

    expect_warning(
      both <- vis.fgam(fit, xval = pd$y[70], tval = 0.5),
      "Only first specified value"
    )
    expect_equal(both, xsl)
  })

  test_that("vis.fgam() plots second derivatives in x", {
    skip_on_cran()
    pdf(NULL)
    on.exit(dev.off())
    # cubic B-splines: F is a piecewise cubic polynomial in x, so that fourth
    # order differences are exact up to rounding error within knot intervals
    fitps <- fgam(y ~ af(X, k = c(6, 6), bs = "ps") + z)
    rx <- range(X)
    d2ref <- function(x, t, h) {
      f <- function(x) af_reference(fitps, x, t)
      (-f(x + 2 * h) + 16 * f(x + h) - 30 * f(x) + 16 * f(x - h) -
        f(x - 2 * h)) / (12 * h^2)
    }
    h <- 1e-3

    d2t <- vis.fgam(fitps, tval = 0.4, deriv2 = TRUE)
    expect_equal(d2t$t, rep(0.4, 200))
    expect_equal(range(d2t$x), rx)
    inner <- d2t$x > rx[1] + 2 * h & d2t$x < rx[2] - 2 * h
    scale <- max(abs(d2t$fit))
    expect_gt(scale, 1)
    expect_lt(
      max(abs(d2t$fit[inner] - d2ref(d2t$x[inner], 0.4, h))) / scale,
      1e-3
    )
    # second differences of the plotted surface itself, on the coarser grid
    f0 <- vis.fgam(fitps, tval = 0.4)
    step <- diff(f0$x)[1]
    dd <- diff(f0$fit, differences = 2) / step^2
    expect_lt(max(abs(dd - d2t$fit[2:199])) / scale, 0.05)

    d2x <- vis.fgam(fitps, xval = 0.5, deriv2 = TRUE)
    expect_equal(d2x$x, rep(0.5, 200))
    scale <- max(abs(d2x$fit))
    expect_lt(max(abs(d2x$fit - d2ref(0.5, d2x$t, h))) / scale, 1e-3)

    # standard errors: derivative of the design matrix of the term
    sm <- fitps$smooth[[1]]
    idx <- sm$first.para:sm$last.para
    Bfun <- function(x) {
      mgcv::PredictMat(sm, data.frame(X.omat = x, X.tmat = d2x$t, L.X = 1))
    }
    D2 <- (-Bfun(0.5 + 2 * h) + 16 * Bfun(0.5 + h) - 30 * Bfun(0.5) +
      16 * Bfun(0.5 - h) - Bfun(0.5 - 2 * h)) / (12 * h^2)
    se_ref <- sqrt(rowSums((D2 %*% fitps$Vp[idx, idx]) * D2))
    expect_lt(max(abs(d2x$se - se_ref)) / max(se_ref), 1e-3)
    expect_equal(d2x$upper - d2x$lower, 4 * d2x$se)
  })

  test_that("vis.fgam() plots quantile transformed terms on the quantile scale", {
    skip_if_not_installed("lattice")
    pdf(NULL)
    on.exit(dev.off())
    # GCV selects an infinite smoothing parameter, for which the fits are only
    # equal up to 1e-4
    fitq <- fgam(y ~ af(X, k = c(5, 5), Qtransform = TRUE) + z, method = "REML")
    P <- apply(X, 2, function(x) (rank(x) - 1) / (n - 1))
    refq <- mgcv::gam(y ~ te(tmat, P, by = Lfit, k = c(5, 5)) + z, sp = fitq$sp)
    expect_equal(unname(fitted(fitq)), unname(fitted(refq)))
    qsurface <- function(p, t) af_surface_reference(refq, p, t)$fit

    surf <- vis.fgam(fitq)
    expect_equal(range(surf$x), c(0, 1))
    grid <- expand.grid(p = surf$x, t = surf$t)
    expect_equal(c(surf$fit), qsurface(grid$p, grid$t))

    cont <- vis.fgam(fitq, plot.type = "contour")
    cd <- levelplot_data(cont)
    expect_equal(c(cd$z), qsurface(cd$x, cd$y))
    expect_equal(cont$xlab, "p")

    xsl <- vis.fgam(fitq, xval = 0.25)
    expect_equal(xsl$fit, qsurface(xsl$x, xsl$t))
    tsl <- vis.fgam(fitq, tval = 0.7)
    expect_equal(range(tsl$x), c(0, 1))
    expect_equal(tsl$fit, qsurface(tsl$x, tsl$t))
    expect_no_error(vis.fgam(fitq, tval = 0.7, deriv2 = TRUE))

    # the same values via the transformation within the fitted smooth: curve
    # values at an observed argument value with the quantiles of the grid
    j <- 30
    o <- order(X[, j])
    xraw <- approx(P[o, j], X[o, j], xout = tsl$x)$y
    tj <- vis.fgam(fitq, tval = tmat[1, j])
    expect_equal(tj$fit, af_reference(fitq, xraw, tmat[1, j]))
  })

  test_that("vis.fgam() selects among several af terms", {
    pdf(NULL)
    on.exit(dev.off())
    fit2 <- fgam(y ~ af(X, k = c(4, 4)) + z + af(W, k = c(4, 4)))
    sx <- vis.fgam(fit2)
    expect_equal(range(sx$x), range(X))
    sw <- vis.fgam(fit2, af.term = "W", tval = 0.5)
    expect_equal(range(sw$x), range(W))
    expect_equal(sw$fit, af_reference(fit2, sw$x, sw$t, xname = "W"))
    expect_equal(
      vis.fgam(fit2, af.term = "X", xval = 0.5)$fit,
      af_reference(fit2, rep(0.5, 200), seq(0, 1, length.out = 200))
    )
    expect_error(vis.fgam(fit2, af.term = "nope"), "not valid")
    expect_error(vis.fgam(fit2, plot.type = "nope"), "plot.type")
    expect_error(
      vis.fgam(fgam(y ~ lf(W, k = 5) + z)),
      "no af terms"
    )
  })

  test_that("vis.fgam() works for surfaces from s() and t2()", {
    skip_on_cran()
    pdf(NULL)
    on.exit(dev.off())
    for (basistype in c("s", "t2")) {
      fitb <- if (basistype == "s") {
        fgam(y ~ af(X, basistype = "s", k = 15) + z)
      } else {
        fgam(y ~ af(X, basistype = "t2", k = c(4, 4)) + z)
      }
      surf <- vis.fgam(fitb)
      grid <- expand.grid(x = surf$x, t = surf$t)
      expect_equal(c(surf$fit), af_reference(fitb, grid$x, grid$t))
      tsl <- vis.fgam(fitb, tval = 0.5)
      expect_equal(tsl$fit, af_reference(fitb, tsl$x, tsl$t))
      expect_true(all(is.finite(tsl$se)))
    }
  })

  test_that("vis.fgam() and predict.fgam() work with the old af() interface", {
    pdf(NULL)
    on.exit(dev.off())
    expect_warning(
      fito <- fgam(y ~ af(X, splinepars = list(k = c(5, 5))) + z),
      "interface for af"
    )
    expect_equal(
      as.vector(predict(fito, newdata = list(X = X[1:5, ], z = z[1:5]))),
      as.vector(fitted(fito)[1:5])
    )
    tsl <- vis.fgam(fito, tval = 0.5)
    expect_equal(tsl$fit, af_reference(fito, tsl$x, tsl$t))
    expect_warning(
      fitoq <- fgam(
        y ~ af(X, splinepars = list(k = c(5, 5)), Qtransform = TRUE) + z
      ),
      "interface for af"
    )
    expect_equal(range(vis.fgam(fitoq, tval = 0.5)$x), c(0, 1))
  })
})

test_that("the examples for fgam, vis.fgam and predict.fgam are not disabled", {
  # the examples were commented out for the CRAN release 0.1-23 (#95)
  skip_if_not(
    dir.exists(test_path("../../man")),
    "Rd sources are not available"
  )
  for (topic in c("fgam", "vis.fgam", "predict.fgam", "af")) {
    ex <- tempfile()
    tools::Rd2ex(
      test_path("../../man", paste0(topic, ".Rd")), ex, commentDonttest = TRUE
    )
    code <- readLines(ex)
    expect_false(
      any(grepl("^#+ *((fit|pred)[0-9]* *<-|(vis\\.fgam|plot|predict)\\()", code)),
      info = topic
    )
    expect_true(any(grepl("^fit[0-9]* <- ", code)), info = topic)
    expect_false(any(grepl("Not run", code)), info = topic)
  }
})
