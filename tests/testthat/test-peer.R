# Scalar-on-function data with a known coefficient function; `new` holds 7
# further curves on the same grid that are not used for fitting.
sim_peer_data <- function(n = 60, n_new = 7, n_grid = 20) {
  argvals <- seq(0, 1, length.out = n_grid)
  basis <- cbind(
    1,
    sin(2 * pi * argvals),
    cos(2 * pi * argvals),
    sin(4 * pi * argvals)
  )
  n_all <- n + n_new
  scores <- matrix(rnorm(n_all * ncol(basis)), n_all)
  X <- scores %*% t(basis) + matrix(rnorm(n_all * n_grid, sd = 0.3), n_all)
  y <- 1 + drop(X %*% sin(2 * pi * argvals)) / n_grid + rnorm(n_all, sd = 0.1)
  train <- seq_len(n)
  data <- data.frame(y = y[train])
  data$X <- X[train, ]
  list(
    data = data,
    new = list(X = X[-train, ]),
    basis = t(basis),
    argvals = argvals
  )
}

# With the default k = ncol(X) the peer basis is the identity, so the fit is a
# generalized ridge regression of y on the weighted curves with penalty matrix
# crossprod(L). Compare it, at the estimated smoothing parameter, with the
# closed-form solution computed directly from L.
expect_peer_fit <- function(fit, sim, L) {
  n_grid <- length(sim$argvals)
  weights <- fit$pfr$ft[[1]]$L[1, ]
  smooth <- fit$smooth[[1]]
  lambda <- fit$sp[[1]] / smooth$S.scale

  Z <- cbind(1, sweep(sim$data$X, 2, weights, "*"))
  penalty <- matrix(0, n_grid + 1, n_grid + 1)
  penalty[-1, -1] <- lambda * crossprod(L)
  theta <- drop(solve(crossprod(Z) + penalty, crossprod(Z, sim$data$y)))

  expect_equal(
    unname(coef(fit, select = 0, se = FALSE)),
    theta,
    tolerance = 1e-5
  )

  beta_hat <- coef(fit, coords = list(sim$argvals), se = FALSE)
  expect_equal(as.numeric(beta_hat$value), theta[-1], tolerance = 1e-5)

  expect_equal(
    as.numeric(predict(fit, newdata = sim$new)),
    drop(cbind(1, sweep(sim$new$X, 2, weights, "*")) %*% theta),
    tolerance = 1e-5
  )
  # predicting for the training curves reproduces the fitted values
  expect_equal(
    as.numeric(predict(fit, newdata = list(X = sim$data$X))),
    as.numeric(fitted(fit)),
    tolerance = 1e-8
  )
}

# Differences of the given order, completed to a square nonsingular matrix by
# shifting the last row to the right, as peer() does.
difference_penalty <- function(n_grid, order) {
  stencil <- (-1)^(order - 0:order) * choose(order, 0:order)
  L <- matrix(0, n_grid, n_grid)
  for (i in seq_len(n_grid)) {
    cols <- i + 0:order
    keep <- cols <= n_grid
    L[i, cols[keep]] <- stencil[keep]
  }
  L
}

test_that("peer smooth constructor is registered for mgcv", {
  expect_true(is.function(
    getS3method(
      "smooth.construct",
      "peer.smooth.spec",
      optional = TRUE,
      envir = asNamespace("mgcv")
    )
  ))
  expect_false(".smooth.spec" %in% getNamespaceExports("refund"))
})

test_that("peer() with RIDGE penalty matches closed-form ridge regression", {
  set.seed(1101)
  sim <- sim_peer_data()
  fit <- pfr(y ~ peer(X, pentype = "RIDGE"), data = sim$data)
  expect_peer_fit(fit, sim, L = diag(20))

  # RIDGE is the default
  fit_default <- pfr(y ~ peer(X), data = sim$data)
  expect_equal(fitted(fit_default), fitted(fit))
})

test_that("peer() with D penalty uses differences of order m", {
  set.seed(1102)
  sim <- sim_peer_data()
  fit_default <- pfr(y ~ peer(X, pentype = "D"), data = sim$data)
  expect_peer_fit(fit_default, sim, L = difference_penalty(20, order = 2))

  fit_first <- pfr(y ~ peer(X, pentype = "D", m = 1), data = sim$data)
  expect_peer_fit(fit_first, sim, L = difference_penalty(20, order = 1))
})

test_that("peer() with DECOMP penalty uses Q and phia", {
  set.seed(1103)
  sim <- sim_peer_data()
  Q <- sim$basis
  P_Q <- crossprod(Q, solve(tcrossprod(Q), Q))

  fit_default <- pfr(y ~ peer(X, pentype = "DECOMP", Q = Q), data = sim$data)
  expect_peer_fit(fit_default, sim, L = 1000 * (diag(20) - P_Q) + P_Q)

  fit_phia <- pfr(
    y ~ peer(X, pentype = "DECOMP", Q = Q, phia = 10),
    data = sim$data
  )
  expect_peer_fit(fit_phia, sim, L = 10 * (diag(20) - P_Q) + P_Q)
})

test_that("peer() with USER penalty uses the supplied L", {
  set.seed(1104)
  sim <- sim_peer_data()
  L_user <- diag(seq(1, 3, length.out = 20))
  L_user[cbind(1:19, 2:20)] <- -0.5
  fit <- pfr(y ~ peer(X, pentype = "USER", L = L_user), data = sim$data)
  expect_peer_fit(fit, sim, L = L_user)
})

test_that("peer() with k < ncol(X) restricts the fit to a k-dimensional basis", {
  set.seed(1105)
  sim <- sim_peer_data()
  fit <- pfr(y ~ peer(X, pentype = "D", k = 8), data = sim$data)

  # L^{-1} times the leading right singular vectors of Z L^{-1}
  L <- difference_penalty(20, order = 2)
  Z <- sweep(sim$data$X, 2, fit$pfr$ft[[1]]$L[1, ], "*")
  V <- qr.Q(qr(solve(L, svd(Z %*% solve(L))$v[, 1:8])))
  beta_hat <- as.numeric(
    coef(fit, coords = list(sim$argvals), se = FALSE)$value
  )
  expect_length(coef(fit, select = 0, se = FALSE), 9)
  expect_equal(drop(V %*% crossprod(V, beta_hat)), beta_hat, tolerance = 1e-8)

  weights <- fit$pfr$ft[[1]]$L[1, ]
  intercept <- coef(fit, select = 0, se = FALSE)[[1]]
  expect_equal(
    as.numeric(predict(fit, newdata = sim$new)),
    intercept + drop(sim$new$X %*% (weights * beta_hat)),
    tolerance = 1e-8
  )
})

test_that("peer() with k >= number of curves is the full PEER estimate (#152)", {
  set.seed(152)
  # 15 curves on 31 grid points: Z has rank 15
  sim <- sim_peer_data(n = 15, n_grid = 31)
  sim$data$y <- sim$data$y + rnorm(15, sd = 0.1)
  Q <- sim$basis
  P_Q <- crossprod(Q, solve(tcrossprod(Q), Q))
  settings <- list(
    D = list(
      full = quote(peer(X, pentype = "D")),
      reduced = quote(peer(X, pentype = "D", k = 15)),
      L = difference_penalty(31, order = 2)
    ),
    DECOMP = list(
      full = quote(peer(X, pentype = "DECOMP", Q = Q, phia = 10)),
      reduced = quote(peer(X, pentype = "DECOMP", Q = Q, phia = 10, k = 20)),
      L = 10 * (diag(31) - P_Q) + P_Q
    )
  )
  # a curve with missing values is not used
  data_na <- sim$data[c(1:15, 1), ]
  data_na$X[16, 3] <- NA
  for (nm in names(settings)) {
    setting <- settings[[nm]]
    # compare with the closed form of the generalized ridge estimate at the
    # estimated smoothing parameter
    fit <- pfr(eval(bquote(y ~ .(setting$reduced))), data = sim$data)
    expect_length(coef(fit, select = 0, se = FALSE), 1 + setting$reduced$k)
    beta_hat <- function(fit) {
      as.numeric(coef(fit, coords = list(sim$argvals), se = FALSE)$value)
    }
    Z <- sweep(sim$data$X, 2, fit$pfr$ft[[1]]$L[1, ], "*")
    Z <- scale(Z, scale = FALSE)
    lambda <- fit$sp[[1]] / fit$smooth[[1]]$S.scale
    closed_form <- drop(solve(
      crossprod(Z) + lambda * crossprod(setting$L),
      crossprod(Z, sim$data$y - mean(sim$data$y))
    ))
    size <- max(abs(closed_form))
    expect_gt(size, 0.1)
    expect_equal(beta_hat(fit) / size, closed_form / size, tolerance = 1e-6, info = nm)

    # the REML criterion has the same optimum
    fit_full <- pfr(eval(bquote(y ~ .(setting$full))), data = sim$data)
    expect_equal(beta_hat(fit) / size, beta_hat(fit_full) / size, tolerance = 1e-3, info = nm)

    fit_na <- pfr(eval(bquote(y ~ .(setting$reduced))), data = data_na)
    expect_equal(beta_hat(fit_na) / size, beta_hat(fit) / size, tolerance = 1e-6, info = nm)
  }
})

test_that("peer(pentype = 'D') uses the penalty of peer_old() (#152)", {
  set.seed(1521)
  sim <- sim_peer_data()
  old <- suppressMessages(peer_old(sim$data$y, sim$data$X, pentype = "D2"))
  expect_equal(unname(old$L), difference_penalty(20, order = 2))
  smooth <- pfr(y ~ peer(X, pentype = "D"), data = sim$data)$smooth[[1]]
  expect_equal(smooth$S[[1]] * smooth$S.scale, crossprod(unname(old$L)))
})

test_that("models with several peer() terms keep the covariates apart", {
  set.seed(1107)
  sim <- sim_peer_data()
  dat <- sim$data
  dat$Z <- matrix(rnorm(60 * 20), 60)
  dat$y <- dat$y + rowMeans(dat$Z)
  new <- list(X = sim$new$X, Z = matrix(rnorm(7 * 20), 7))
  # Both covariates have an effect; the order of the terms is irrelevant
  fit_first <- pfr(y ~ peer(X) + peer(Z), data = dat)
  fit_last <- pfr(y ~ peer(Z) + peer(X), data = dat)
  expect_named(fit_first$smooth, c("s(X.tmat):L_peer.X", "s(Z.tmat):L_peer.Z"))
  expect_gt(cor(fitted(fit_first), dat$y), 0.9)
  expect_equal(fitted(fit_first), fitted(fit_last), tolerance = 1e-4)

  # both terms contribute, and predictions add up over the terms, each using its
  # own covariate
  weights <- fit_first$pfr$ft[[1]]$L[1, ]
  coords <- list(sim$argvals)
  beta_x <- coef(fit_first, select = 1, coords = coords, se = FALSE)$value
  beta_z <- coef(fit_first, select = 2, coords = coords, se = FALSE)$value
  expect_gt(sd(new$Z %*% (weights * beta_z)), 0.05)
  expect_equal(
    as.numeric(predict(fit_first, newdata = new)),
    fit_first$coefficients[[1]] +
      drop(new$X %*% (weights * beta_x) + new$Z %*% (weights * beta_z)),
    tolerance = 1e-8
  )
})

test_that("peer() does not change an af() term of the same covariate", {
  set.seed(1110)
  sim <- sim_peer_data()
  dat <- sim$data
  dat$X_copy <- dat$X
  fit_same <- pfr(y ~ af(X, k = c(5, 5)) + peer(X), data = dat)
  fit_copy <- pfr(y ~ af(X, k = c(5, 5)) + peer(X_copy), data = dat)
  # af() uses the integration weights, peer() the weighted curves
  expect_equal(
    unname(as.matrix(fit_same$model[["L.X"]])),
    unname(fit_same$pfr$ft[[1]]$L)
  )
  expect_equal(fitted(fit_same), fitted(fit_copy), tolerance = 1e-6)

  # the same holds for predictions
  new <- list(X = dat$X[1:7, ] + 0.01)
  new_copy <- list(X = new$X, X_copy = new$X)
  expect_equal(
    as.numeric(predict(fit_same, newdata = new, PredOutOfRange = TRUE)),
    as.numeric(predict(fit_copy, newdata = new_copy, PredOutOfRange = TRUE)),
    tolerance = 1e-6
  )
  expect_equal(
    as.numeric(predict(fit_same, newdata = list(X = dat$X))),
    as.numeric(fitted(fit_same)),
    tolerance = 1e-6
  )
})

test_that("peer() accepts expressions as functional covariate", {
  set.seed(1108)
  sim <- sim_peer_data()
  dat <- sim$data
  dat$exp_X <- exp(dat$X)
  fit <- pfr(y ~ peer(X), data = dat)
  fit_log <- pfr(y ~ peer(log(exp_X)), data = dat)
  fit_dollar <- pfr(y ~ peer(dat$X), data = dat)
  expect_equal(fitted(fit_log), fitted(fit), tolerance = 1e-6)
  expect_equal(fitted(fit_dollar), fitted(fit), tolerance = 1e-6)
})

test_that("predict() refuses new data for subject-specific argvals", {
  set.seed(1109)
  sim <- sim_peer_data()
  dat <- sim$data
  dat$argvals <- outer(rep(c(0, 0.01), 30), sim$argvals, "+")
  fit <- pfr(y ~ peer(X, argvals = argvals), data = dat)
  expect_length(predict(fit), 60)
  expect_error(predict(fit, newdata = sim$new), "subject-specific argvals")
})

test_that("peer() rejects missing or invalid penalty specifications", {
  set.seed(1106)
  sim <- sim_peer_data()
  Q_narrow <- sim$basis[, -1]
  L_narrow <- diag(19)
  expect_error(
    pfr(y ~ peer(X, pentype = "DECOMP"), data = sim$data),
    "non-null Q"
  )
  expect_error(
    pfr(y ~ peer(X, pentype = "DECOMP", Q = Q_narrow), data = sim$data),
    "Width of Q"
  )
  expect_error(
    pfr(y ~ peer(X, pentype = "USER"), data = sim$data),
    "non-null L"
  )
  expect_error(
    pfr(y ~ peer(X, pentype = "USER", L = L_narrow), data = sim$data),
    "Width of L"
  )
  expect_error(
    pfr(y ~ peer(X, pentype = "foo"), data = sim$data),
    "Invalid pentype"
  )
})

test_that("documented peer() examples recover structure in real data", {
  skip_on_cran()
  data(DTI, package = "refund", envir = environment())
  dti <- DTI[which(DTI$case == 1), ]
  dti <- dti[complete.cases(dti$cca), ]
  fit_d2 <- pfr(pasat ~ peer(cca, pentype = "D"), data = dti)
  expect_equal(
    as.numeric(predict(fit_d2, newdata = list(cca = dti$cca[1:5, ]))),
    as.numeric(fitted(fit_d2))[1:5],
    tolerance = 1e-6
  )

  data(PEER.Sim, Q, package = "refund", envir = environment())
  peer_sim <- subset(PEER.Sim, t == 0)
  fit_decomp <- pfr(
    Y ~ peer(W, pentype = "Decomp", Q = Q, k = 99),
    data = peer_sim
  )
  # Q spans the space where beta(t) is expected: almost no weight outside it
  argvals <- seq(0, 1, length.out = ncol(peer_sim$W))
  beta_hat <- coef(fit_decomp, coords = list(argvals), se = FALSE)$value
  beta_hat <- as.numeric(beta_hat)
  outside <- beta_hat - crossprod(Q, solve(tcrossprod(Q), Q %*% beta_hat))
  expect_lt(sum(outside^2), 0.01 * sum(beta_hat^2))
})
