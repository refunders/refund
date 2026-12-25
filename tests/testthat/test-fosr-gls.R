# Regression tests for issue #85: amc() ignored all but the first penalty
# matrix, so fosr() with several smoothing parameters either failed with
# "subscript out of bounds" or silently left terms unpenalized.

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
  ref <- mgcv::gam(y ~ X - 1, paraPen = list(X = S))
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
  ref <- mgcv::gam(ystar ~ Xstar - 1, paraPen = list(Xstar = S))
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
    paraPen = list(XZ = lapply(S, function(s) crossprod(Z, s %*% Z))))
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
