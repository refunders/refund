# Regression tests for issue #85: amc() ignored all but the first penalty
# matrix, so fosr() with several smoothing parameters either failed with
# "subscript out of bounds" or silently left terms unpenalized.

# The data sets here are too small for the naive covariance estimate, which gives
# a warning (tested at the end of this file, #148).
fosr <- function(...) {
  withCallingHandlers(
    refund::fosr(...),
    warning = function(w) {
      if (grepl("cov.method = \"naive\" are too small", conditionMessage(w),
        fixed = TRUE)) invokeRestart("muffleWarning")
    }
  )
}

# penalized least squares, optionally subject to C %*% b = 0 (solved in an
# orthonormal basis N of the null space of C, obtained from the SVD)
pls_ref <- function(y, X, S, lambda, C = NULL) {
  A <- crossprod(X) + Reduce(`+`, Map(`*`, lambda, S))
  rhs <- crossprod(X, y)
  if (is.null(C)) return(drop(solve(A, rhs)))
  N <- svd(C, nv = ncol(C))$v[, -seq_len(nrow(C)), drop = FALSE]
  drop(N %*% solve(crossprod(N, A %*% N), crossprod(N, rhs)))
}

fosr_gls_data <- function(n = 30, d = 14, seed = 85) {
  set.seed(seed)
  tt <- seq(0, 1, length = d)
  g <- factor(rep(c("a", "b"), length.out = n))
  x <- rnorm(n)
  # smooth correlated errors plus white noise
  E <- outer(rnorm(n), sin(pi * tt)) + outer(rnorm(n, sd = .5), cos(pi * tt)) +
    matrix(rnorm(n * d, sd = .3), n, d)
  Y <- outer(rep(1, n), sin(2 * pi * tt)) + outer(as.numeric(g) - 1, tt) +
    outer(x, tt^2) + E
  dat <- data.frame(g = g, x = x)
  dat$Y <- Y
  dat
}

test_that("amc() uses all penalties: fixed smoothing parameters", {
  set.seed(1)
  n <- 60; p <- 6
  X <- matrix(rnorm(n * p), n, p)
  y <- rnorm(n)
  S <- list(diag(rep(1:0, each = 3)), diag(rep(0:1, each = 3)),
    crossprod(diff(diag(p))))
  lam <- c(.5, 20, 3)
  fit <- amc(y, X, S, lambda = lam)
  ref <- pls_ref(y, X, S, lam)
  expect_equal(drop(fit$coefficients), ref, tolerance = 1e-8)
  expect_equal(drop(fit$GinvXT %*% y), ref, tolerance = 1e-8)

  C <- rbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, -1, 0))
  fitc <- amc(y, X, S, lambda = lam, C = C)
  refc <- pls_ref(y, X, S, lam, C)
  expect_equal(drop(fitc$coefficients), refc, tolerance = 1e-8)
  expect_equal(drop(fitc$GinvXT %*% y), refc, tolerance = 1e-8)
  expect_equal(drop(C %*% fitc$coefficients), c(0, 0), tolerance = 1e-10)
})

test_that("amc() uses all penalties: estimated smoothing parameters", {
  set.seed(2)
  n <- 80; p <- 8
  X <- matrix(rnorm(n * p), n, p)
  y <- drop(X %*% c(1, 1, 1, 1, 0, 0, 0, 0)) + rnorm(n)
  S <- list(diag(rep(1:0, each = 4)), diag(rep(0:1, each = 4)))
  fit <- amc(y, X, S)
  ref <- mgcv::gam(y ~ X - 1, paraPen = list(X = S), method = "REML")
  expect_length(fit$gam$sp, 2)
  expect_equal(unname(fit$gam$sp), unname(ref$sp), tolerance = 1e-6)
  expect_equal(drop(fit$coefficients), unname(coef(ref)), tolerance = 1e-6)
  # GinvXT is the hat matrix for the coefficients at *all* estimated sp
  expect_equal(drop(fit$GinvXT %*% y), pls_ref(y, X, S, fit$gam$sp),
    tolerance = 1e-6)

  C <- matrix(c(1, 1, 1, 1, 0, 0, 0, 0), 1)
  fitc <- amc(y, X, S, C = C)
  expect_length(fitc$gam$sp, 2)
  expect_equal(drop(fitc$coefficients), pls_ref(y, X, S, fitc$gam$sp, C),
    tolerance = 1e-6)
})

test_that("fosr() GLS with one smoothing parameter per coefficient function (#85)", {
  dat <- fosr_gls_data()
  nb <- 7
  # the call from the issue: two-level factor, default multi.sp = TRUE
  gls <- fosr(Y ~ g + x, data = dat, method = "GLS", nbasis = nb)
  expect_s3_class(gls, "fosr")
  expect_length(gls$lambda, 3)
  expect_equal(dim(gls$est.func), c(ncol(dat$Y), 3))
  expect_true(all(is.finite(gls$se.func)) && all(gls$se.func > 0))

  # NB: for method = "GLS", fosr() returns fit, edf and lambda of the initial
  # (working independence) fit, so the lambdas of the GLS step are obtained
  # here from a direct mgcv fit to the prewhitened data.
  # Reference: eq. (18) of Reiss et al. (2010) with the residual covariance of
  # the initial fit, (i) by mgcv::gam(), (ii) in closed form given gam's lambdas
  init <- fosr(Y ~ g + x, data = dat, method = "GLS", nbasis = nb, max.iter = 0)
  expect_length(init$lambda, 3)
  expect_equal(unname(init$lambda), unname(gls$lambda))
  X <- model.matrix(~ g + x, dat)
  n <- nrow(X)
  bss <- fda::create.bspline.basis(c(0, 1), nbasis = nb, norder = 4)
  B <- fda::eval.basis(gls$argvals, bss)
  P <- fda::getbasispenalty(bss, 2)
  Sigma <- cov(dat$Y - init$yhat) * (n - 1) / n
  Sinv <- solve(Sigma)
  R <- chol(Sinv) # t(R) %*% R = Sigma^{-1}
  S <- lapply(1:3, function(j) {
    E <- matrix(0, 3, 3)
    E[j, j] <- 1
    E %x% P
  })
  ystar <- as.vector(R %*% t(dat$Y))
  Xstar <- X %x% (R %*% B)
  ref <- mgcv::gam(ystar ~ Xstar - 1, paraPen = list(Xstar = S), method = "REML")
  expect_equal(unname(gls$est.func), unname(B %*% matrix(coef(ref), nb, 3)),
    tolerance = 1e-4)
  A <- crossprod(X) %x% (t(B) %*% Sinv %*% B) + Reduce(`+`, Map(`*`, ref$sp, S))
  rhs <- as.vector(t(B) %*% Sinv %*% t(dat$Y) %*% X)
  est.ref <- B %*% matrix(solve(A, rhs), nb, 3)
  expect_equal(unname(gls$est.func), unname(est.ref), tolerance = 1e-4)
})

test_that("fosr() GLS is invariant to covariate and curve order (#85)", {
  dat <- fosr_gls_data()
  X <- model.matrix(~ g + x, dat)
  f1 <- fosr(Y = dat$Y, X = X, method = "GLS", nbasis = 7)
  f2 <- fosr(Y = dat$Y, X = X[, 3:1], method = "GLS", nbasis = 7)
  expect_equal(unname(f2$est.func[, 3:1]), unname(f1$est.func), tolerance = 1e-4)
  expect_equal(unname(f2$se.func[, 3:1]), unname(f1$se.func), tolerance = 1e-3)
  expect_equal(unname(f2$lambda[3:1]), unname(f1$lambda), tolerance = 1e-2)

  perm <- sample(nrow(X))
  f3 <- fosr(Y = dat$Y[perm, ], X = X[perm, ], method = "GLS", nbasis = 7)
  expect_equal(unname(f3$est.func), unname(f1$est.func), tolerance = 1e-4)
  expect_equal(unname(f3$yhat[order(perm), ]), unname(f1$yhat), tolerance = 1e-4)
})

test_that("fosr() GLS with constraints penalizes every coefficient function (#85)", {
  dat <- fosr_gls_data()
  X <- cbind(1, model.matrix(~ g - 1, dat))
  con <- matrix(c(0, 1, 1), 1)
  nb <- 7
  gls <- fosr(Y = dat$Y, X = X, con = con, method = "GLS", nbasis = nb)
  # used to return a single smoothing parameter (for the intercept only)
  expect_length(gls$lambda, 3)
  expect_equal(unname(gls$est.func[, 2] + gls$est.func[, 3]),
    rep(0, ncol(dat$Y)), tolerance = 1e-8)

  init <- fosr(Y = dat$Y, X = X, con = con, method = "GLS", nbasis = nb,
    max.iter = 0)
  n <- nrow(X)
  bss <- fda::create.bspline.basis(c(0, 1), nbasis = nb, norder = 4)
  B <- fda::eval.basis(gls$argvals, bss)
  P <- fda::getbasispenalty(bss, 2)
  Sigma <- cov(dat$Y - init$yhat) * (n - 1) / n
  R <- chol(solve(Sigma)) # t(R) %*% R = Sigma^{-1}
  S <- lapply(1:3, function(j) {
    E <- matrix(0, 3, 3)
    E[j, j] <- 1
    E %x% P
  })
  ystar <- as.vector(R %*% t(dat$Y))
  Xstar <- X %x% (R %*% B)
  C <- con %x% diag(nb)
  # the smoothing parameters of the GLS step are those of the unconstrained
  # reparametrization b = Z %*% g with C %*% Z = 0
  Z <- qr.Q(qr(t(C)), complete = TRUE)[, -(1:nb)]
  XZ <- Xstar %*% Z
  ref <- mgcv::gam(ystar ~ XZ - 1,
    paraPen = list(XZ = lapply(S, function(s) crossprod(Z, s %*% Z))),
    method = "REML")
  expect_length(ref$sp, 3)
  coef.ref <- pls_ref(ystar, Xstar, S, ref$sp, C)
  expect_equal(unname(gls$est.func), unname(B %*% matrix(coef.ref, nb, 3)),
    tolerance = 1e-4)
})

test_that("fosr() mixed-model fit penalizes coefficient functions and random effects (#85)", {
  skip_on_cran()
  dat <- fosr_gls_data()
  X <- model.matrix(~ g, dat)
  n <- nrow(X)
  nb <- 7
  check_mix <- function(multi.sp, con = NULL, X) {
    q <- ncol(X)
    invisible(capture.output(
      mix <- fosr(Y = dat$Y, X = X, con = con, method = "mix", nbasis = nb,
        multi.sp = multi.sp)
    ))
    npen <- if (multi.sp) q + 1 else 2
    expect_length(mix$lambda, npen)
    npc <- ncol(mix$U)
    expect_equal(dim(mix$U), c(n, npc))
    # reference: penalized least squares with the selected lambdas
    bss <- fda::create.bspline.basis(c(0, 1), nbasis = nb, norder = 4)
    B <- fda::eval.basis(mix$argvals, bss)
    P <- fda::getbasispenalty(bss, 2)
    efs <- t(t(mix$pca.resid$efunctions) * sqrt(mix$pca.resid$evalues))
    Z <- cbind(X %x% B, diag(n) %x% efs)
    nfix <- q * nb
    pad <- function(M) {
      out <- matrix(0, ncol(Z), ncol(Z))
      out[1:nfix, 1:nfix] <- M
      out
    }
    S <- if (multi.sp) {
      lapply(1:q, function(j) {
        E <- matrix(0, q, q)
        E[j, j] <- 1
        pad(E %x% P)
      })
    } else list(pad(diag(q) %x% P))
    S[[npen]] <- diag(rep(0:1, c(nfix, n * npc)))
    C <- if (is.null(con)) NULL else
      cbind(con %x% diag(nb), matrix(0, nrow(con) * nb, n * npc))
    ref <- pls_ref(as.vector(t(dat$Y)), Z, S, mix$lambda, C)
    expect_equal(unname(mix$est.func),
      unname(B %*% matrix(ref[1:nfix], nb, q)), tolerance = 1e-4)
    expect_equal(unname(mix$U),
      unname(t(matrix(ref[-(1:nfix)], ncol = n))), tolerance = 1e-4)
  }
  check_mix(TRUE, X = X)
  check_mix(FALSE, X = X)
  check_mix(TRUE, con = matrix(c(0, 1, 1), 1),
    X = cbind(1, model.matrix(~ g - 1, dat)))
})

test_that("amc() passes gam.method on to gam() and bam()", {
  set.seed(3)
  n <- 80; p <- 8
  S <- list(diag(rep(1:0, each = 4)), diag(rep(0:1, each = 4)))
  beta <- c(1, 1, 1, 1, 0, .1, 0, 0)
  X <- matrix(rnorm(n * p), n, p)
  y <- drop(X %*% beta) + rnorm(n)
  # gam.method used to be ignored, all of these gave the GCV fit
  for (m in c("REML", "ML", "GCV.Cp", "P-REML")) {
    fit <- amc(y, X, S, gam.method = m)
    ref <- mgcv::gam(y ~ X - 1, paraPen = list(X = S), method = m)
    expect_equal(unname(fit$gam$sp), unname(ref$sp), tolerance = 1e-6)
    expect_equal(drop(fit$coefficients), unname(coef(ref)), tolerance = 1e-6)
    expect_equal(fit$Vp, unname(ref$Vp), tolerance = 1e-6)
    expect_identical(fit$method, m)
  }
  sp <- function(...) unname(amc(y, X, S, ...)$gam$sp)
  expect_equal(sp(), sp(gam.method = "REML"))
  expect_false(isTRUE(all.equal(sp(), sp(gam.method = "GCV.Cp"), tolerance = .01)))
  # an explicit <method> for the fitter does not clash
  fit <- amc(y, X, S, method = "GCV.Cp")
  expect_equal(unname(fit$gam$sp), sp(gam.method = "GCV.Cp"))
  expect_identical(fit$method, "GCV.Cp")
  # irrelevant for fixed smoothing parameters
  expect_equal(amc(y, X, S, lambda = c(1, 2))$coefficients,
    amc(y, X, S, lambda = c(1, 2), gam.method = "GCV.Cp")$coefficients)

  # more than 10000 responses: bam() optimizes the same criterion
  n <- 10100
  X <- matrix(rnorm(n * p), n, p)
  y <- drop(X %*% beta) + rnorm(n, sd = 5)
  fits <- lapply(c(REML = "REML", GCV.Cp = "GCV.Cp", GACV.Cp = "GACV.Cp"),
    function(m) amc(y, X, S, gam.method = m))
  expect_s3_class(fits$REML$gam, "bam")
  expect_identical(fits$REML$gam$method, "REML")
  for (m in names(fits)) {
    ref <- mgcv::gam(y ~ X - 1, paraPen = list(X = S), method = m)
    expect_equal(unname(fits[[m]]$gam$sp), unname(ref$sp), tolerance = .01)
    expect_equal(drop(fits[[m]]$coefficients), unname(coef(ref)),
      tolerance = 1e-3)
  }
  expect_identical(fits$GACV.Cp$method, "GCV.Cp")
})

test_that("fosr() uses gam.method for GLS and mixed models, not for OLS", {
  dat <- fosr_gls_data()
  nb <- 7
  fit <- function(...) {
    out <- NULL
    capture.output(out <- fosr(Y ~ g + x, data = dat, nbasis = nb, ...))
    out
  }
  X <- model.matrix(~ g + x, dat)
  bss <- fda::create.bspline.basis(c(0, 1), nbasis = nb, norder = 4)
  Z <- X %x% fda::eval.basis(seq(0, 1, length = ncol(dat$Y)), bss)
  S <- lapply(1:3, function(j) {
    E <- matrix(0, 3, 3)
    E[j, j] <- 1
    E %x% fda::getbasispenalty(bss, 2)
  })
  y <- as.vector(t(dat$Y))
  for (m in c("REML", "GCV.Cp")) {
    # lambda is that of the initial fit under working independence
    ref <- mgcv::gam(y ~ Z - 1, paraPen = list(Z = S), method = m)
    expect_equal(unname(fit(method = "GLS", gam.method = m)$lambda),
      unname(ref$sp), tolerance = 1e-4)
  }
  mix <- fit(method = "mix")
  expect_identical(mix$fit$method, "REML")
  expect_identical(mix$fit$gam$method, "REML")
  ols <- fit(method = "OLS")
  ols_gcv <- fit(method = "OLS", gam.method = "GCV.Cp")
  for (what in c("est.func", "se.func", "lambda", "edf", "cv")) {
    expect_equal(ols[[what]], ols_gcv[[what]])
  }
})

# closed-form GLS estimate for given residual covariance <Sigma>, smoothing
# parameters by REML; pointwise standard errors from the Bayesian covariance
gls_ref <- function(Y, X, B, S, Sigma) {
  R <- chol(solve(Sigma)) # t(R) %*% R = Sigma^{-1}
  ystar <- as.vector(R %*% t(Y))
  Xstar <- X %x% (R %*% B)
  ref <- mgcv::gam(ystar ~ Xstar - 1, paraPen = list(Xstar = S), method = "REML")
  A <- crossprod(X) %x% (t(B) %*% solve(Sigma) %*% B) +
    Reduce(`+`, Map(`*`, ref$sp, S))
  rhs <- as.vector(t(B) %*% solve(Sigma) %*% t(Y) %*% X)
  Bq <- diag(ncol(X)) %x% B
  list(est = B %*% matrix(solve(A, rhs), ncol(B)),
    se = matrix(sqrt(ref$sig2 * diag(Bq %*% solve(A, t(Bq)))), nrow(B)))
}

test_that("fosr() GLS with cov.method = 'mod.chol' whitens a known covariance", {
  set.seed(5)
  n <- 40; d <- 12; nb <- 7
  tt <- seq(0, 1, length = d)
  # heteroscedastic AR(1): tridiagonal precision, Cholesky root not symmetric
  Sigma <- outer(1:d, 1:d, function(i, j) sqrt(i * j) * 0.8^abs(i - j))
  X <- cbind(1, scale(rnorm(n)))
  # errors with sample covariance exactly Sigma, orthogonal to the covariates
  E <- qr.resid(qr(X), matrix(rnorm(n * d), n))
  E <- sqrt(n - 1) * qr.Q(qr(E)) %*% chol(Sigma)
  expect_equal(cov(E), Sigma)
  bss <- fda::create.bspline.basis(c(0, 1), nbasis = nb, norder = 4)
  B <- fda::eval.basis(tt, bss)
  Y <- X %*% matrix(rnorm(2 * nb, sd = 1), 2) %*% t(B) + E
  # (almost) unpenalized initial fit, so that its residuals are E
  init <- fosr(Y = Y, X = X, method = "GLS", nbasis = nb, multi.sp = FALSE,
    lambda = 1e-10, max.iter = 0)
  expect_equal(unname(init$resid), unname(E), tolerance = 1e-6)

  S <- list(diag(2) %x% fda::getbasispenalty(bss, 2))
  ref <- gls_ref(Y, X, B, S, Sigma)
  for (cov.method in c("mod.chol", "naive")) {
    capture.output(gls <- suppressWarnings(
      fosr(Y = Y, X = X, method = "GLS", nbasis = nb, multi.sp = FALSE,
        lambda = 1e-10, cov.method = cov.method)
    ))
    expect_equal(unname(gls$est.func), unname(ref$est), tolerance = 1e-4)
    # invariant to the factor (n - 1) / n of the "naive" covariance
    expect_equal(unname(gls$se.func), unname(ref$se), tolerance = 1e-3)
  }
  # the weights matter: this is not the working independence estimate
  ols <- gls_ref(Y, X, B, S, diag(d))
  expect_gt(max(abs(ols$est - ref$est)), 0.05)
})

test_that("fosr() GLS with cov.method = 'mod.chol' uses the banded precision estimate", {
  dat <- fosr_gls_data(n = 40)
  X <- model.matrix(~ g + x, dat)
  nb <- 7
  n <- nrow(X)
  # modified Cholesky estimate from the sample covariance: regressions on the
  # (at most) <band> preceding values
  banded_cov <- function(C, band) {
    d <- ncol(C)
    TT <- diag(d)
    D <- diag(C)
    for (k in 2:d) {
      idx <- max(1, k - band):(k - 1)
      phi <- solve(C[idx, idx], C[idx, k])
      TT[k, idx] <- -phi
      D[k] <- C[k, k] - sum(phi * C[idx, k])
    }
    solve(t(TT) %*% diag(1 / D) %*% TT)
  }
  pens <- function(P) lapply(1:3, function(j) {
    E <- matrix(0, 3, 3)
    E[j, j] <- 1
    E %x% P
  })
  get_band <- function(out) as.numeric(gsub("[^0-9]", "", out[1]))

  # raw data
  out <- capture.output(gls <- fosr(Y = dat$Y, X = X, method = "GLS",
    nbasis = nb, cov.method = "mod.chol"))
  init <- fosr(Y = dat$Y, X = X, method = "GLS", nbasis = nb, max.iter = 0)
  bss <- fda::create.bspline.basis(c(0, 1), nbasis = nb, norder = 4)
  B <- fda::eval.basis(gls$argvals, bss)
  Sigma <- banded_cov(cov(dat$Y - init$yhat), get_band(out))
  ref <- gls_ref(dat$Y, X, B, pens(fda::getbasispenalty(bss, 2)), Sigma)
  expect_equal(unname(gls$est.func), unname(ref$est), tolerance = 1e-3)
  expect_equal(unname(gls$se.func), unname(ref$se), tolerance = 1e-3)

  # functional data objects: coefficients transformed by the root of the gram matrix
  Yfd <- fda::smooth.basis(gls$argvals, t(dat$Y), bss)$fd
  out <- capture.output(gls <- fosr(fdobj = Yfd, X = X, method = "GLS",
    cov.method = "mod.chol", argvals = gls$argvals))
  init <- fosr(fdobj = Yfd, X = X, method = "GLS", max.iter = 0)
  eJ <- eigen(fda::getbasispenalty(bss, 0), symmetric = TRUE)
  J12 <- eJ$vectors %*% diag(sqrt(eJ$values)) %*% t(eJ$vectors)
  resid <- t(Yfd$coefs - init$yhat$coefs) %*% J12
  Sigma <- banded_cov(cov(resid), get_band(out))
  ref <- gls_ref(t(Yfd$coefs) %*% J12, X, J12, pens(fda::getbasispenalty(bss, 2)),
    Sigma)
  expect_equal(unname(gls$est.func), unname(B %*% solve(J12, ref$est)),
    tolerance = 1e-3)
})

test_that("standard errors of GLS fits treat the estimated covariance as known (#148)", {
  dat <- fosr_gls_data()
  nb <- 7
  gls <- fosr(Y ~ g + x, data = dat, method = "GLS", nbasis = nb)
  init <- fosr(Y ~ g + x, data = dat, method = "GLS", nbasis = nb, max.iter = 0)
  X <- model.matrix(~ g + x, dat)
  n <- nrow(X)
  bss <- fda::create.bspline.basis(c(0, 1), nbasis = nb, norder = 4)
  B <- fda::eval.basis(gls$argvals, bss)
  Sinv <- solve(cov(dat$Y - init$yhat) * (n - 1) / n)
  S <- lapply(1:3, function(j) diag(1:3 == j) %x% fda::getbasispenalty(bss, 2))
  R <- chol(Sinv)
  ref <- mgcv::gam(as.vector(R %*% t(dat$Y)) ~ X_w - 1,
    data = list(X_w = X %x% (R %*% B)), paraPen = list(X_w = S), method = "REML")
  # posterior covariance for prior precision sum_j lambda_j S_j / sigma^2
  V <- ref$sig2 * solve(crossprod(X) %x% (t(B) %*% Sinv %*% B) +
    Reduce(`+`, Map(`*`, ref$sp, S)))
  se <- sqrt(diag((diag(3) %x% B) %*% V %*% t(diag(3) %x% B)))
  expect_equal(unname(gls$se.func), matrix(se, ncol = 3), tolerance = 1e-4)
})

test_that("fosr() warns about standard errors for poorly estimated covariances (#148)", {
  fit <- function(n, ...) {
    dat <- fosr_gls_data(n = n, d = 8)
    refund::fosr(Y ~ g + x, data = dat, nbasis = 5, ...)
  }
  expect_warning(fit(39, method = "GLS"), "estimated from only 39 curves")
  expect_no_warning(fit(40, method = "GLS"))
  expect_no_warning(fit(39, method = "OLS"))
  expect_no_warning(capture.output(
    fit(39, method = "GLS", cov.method = "mod.chol")
  ))
})
