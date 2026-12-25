# fpca.lfda() (#150)

# scores that are linear in the visit time T, with random intercept and slope
sim_lfda <- function(n_visits, ss = seq(0, 1, length.out = 40)) {
  n <- length(n_visits)
  id <- rep(seq_len(n), n_visits)
  Tij <- unlist(lapply(n_visits, \(m) sort(runif(m))))
  phi <- sqrt(2) * cbind(sin(2 * pi * ss), cos(2 * pi * ss))
  b0 <- matrix(rnorm(n * 2), n) %*% diag(c(2, 1))
  b1 <- matrix(rnorm(n * 2), n)
  signal <- (b0[id, ] + b1[id, ] * Tij) %*% t(phi)
  deviations <- matrix(rnorm(length(id) * 2, sd = 0.3), ncol = 2) %*% t(phi)
  list(
    Y = signal + deviations + rnorm(length(signal), sd = 0.3),
    signal = signal,
    id = id,
    visit = sequence(n_visits),
    Tij = Tij,
    ss = ss,
    phi = phi
  )
}
fit_lfda <- function(d, rows = seq_along(d$id), ...) {
  fpca.lfda(
    d$Y[rows, ],
    subject.index = d$id[rows],
    visit.index = d$visit[rows],
    obsT = d$Tij[rows],
    funcArg = d$ss,
    numTEvalPoints = 21,
    mFPCA.knots = 12,
    fbps.knots = c(5, 8),
    ...
  )
}

f_mean <- function(d) {
  fbps(data = d$Y, covariates = list(d$Tij, d$ss), knots = c(5, 8))$Yhat
}

test_that("fpca.lfda(LongiModel.method = 'lme') works for (un)balanced designs (#150)", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  set.seed(150)
  for (n_visits in list(rep(5, 30), rep(4:7, length.out = 30))) {
    d <- sim_lfda(n_visits)
    # (warnings: gam() interpolates the exactly linear scores for `newdata`)
    f <- suppressWarnings(fit_lfda(
      d,
      LongiModel.method = "lme",
      newdata = data.frame(i = 2, Ltime = 0.5)
    ))
    expect_equal(f$i, d$id)
    expect_length(f$fitted.values.all, 30)
    expect_lt(mean((f$fitted.values - d$signal)^2), 0.1 * var(c(d$signal)))
    expect_equal(dim(f$predicted.values), c(1, 40))
    # covariance of the scores implied by the mixed model
    k <- 1
    d_k <- data.frame(id = d$id, Tij = d$Tij)
    d_k$scores <- fpca.face(
      d$Y - f_mean(d),
      argvals = d$ss,
      pve = 0.95,
      knots = 12
    )$scores[, k] / sqrt(40)
    lmm <- lme4::lmer(scores ~ (Tij | id), data = d_k)
    Z <- cbind(1, f$visitTime)
    expect_equal(
      f$sFPCA.longDynCov.k[[k]],
      Z %*% matrix(lme4::VarCorr(lmm)[[1]], 2) %*% t(Z),
      ignore_attr = TRUE,
      tolerance = 1e-3
    )
    # neither the order of the rows nor the values of the ids matter
    rows <- sample(length(d$id))
    d_ids <- d
    d_ids$id <- 100 - d$id
    f_perm <- suppressMessages(fit_lfda(d_ids, rows, LongiModel.method = "lme"))
    expect_equal(f_perm$fitted.values, f$fitted.values[rows, ], tolerance = 1e-3)
  }
})

test_that("fpca.lfda() uses funcArg in the marginal FPCA (#150)", {
  skip_on_cran()
  set.seed(1500)
  d <- sim_lfda(rep(5, 30), ss = seq(0, 1, length.out = 40)^2 * 10)
  # basis functions of the non-equidistant argument
  phi <- cbind(sin(2 * pi * d$ss / 10), cos(2 * pi * d$ss / 10))
  d$Y <- (matrix(rnorm(300), 150) %*% diag(c(2, 1))) %*% t(phi) +
    rnorm(6000, sd = 0.3)
  f <- fit_lfda(d)
  face <- fpca.face(d$Y - f_mean(d), argvals = d$ss, pve = 0.95, knots = 12)
  expect_equal(abs(f$mFPCA.efunctions) / sqrt(40), abs(face$efunctions))
  # for equidistant grids, the units do not matter
  d$ss <- 1:40
  f1 <- fit_lfda(d)
  face <- fpca.face(d$Y - f_mean(d), pve = 0.95, knots = 12)
  expect_equal(abs(f1$mFPCA.efunctions) / sqrt(40), abs(face$efunctions))
})
