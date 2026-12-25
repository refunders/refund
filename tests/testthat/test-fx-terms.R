# Terms without penalties, `fx = TRUE` (#165). mgcv 1.9-2 to 1.9-5 cannot set up
# such terms with matrix arguments itself.

set.seed(165)
n <- 120
nt <- 25
tgrid <- seq(0, 1, length.out = nt)
random_curves <- function(n, grid = tgrid, k = 9) {
  basis <- vapply(seq_len(k), function(j) cos(pi * (j - 1) * grid) / sqrt(j), grid)
  matrix(rnorm(n * k), n) %*% t(basis) + rnorm(n * length(grid), sd = 0.1)
}
X <- random_curves(n)
z <- runif(n)
y <- drop(X %*% sin(3 * tgrid)) / nt * 3 + rowMeans(X^2) + rnorm(n, sd = 0.3)
last <- sample(12:nt, n, replace = TRUE)
Xv <- X
Xv[col(X) > last] <- NA
new_data <- list(X = X[1:7, ] + 0.01, Xv = Xv[1:7, ], z = z[1:7])

quiet <- function(expr) {
  utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
  out
}

# Rows sum_j L_ij b(coordinates_ij)' for the basis of an mgcv term
term_design <- function(spec, coords, L) {
  long <- lapply(coords, as.vector)
  B <- mgcv::smooth.construct(spec, long, NULL)$X
  unname(rowsum(B * as.vector(L), rep(seq_len(nrow(L)), ncol(L))))
}

# The term is the only one in the fit, so that its F test is that of lm()
expect_least_squares <- function(fit, design, info, y = fit$y) {
  ref <- lm(y ~ design)
  expect_equal(unname(c(fitted(fit))), unname(fitted(ref)), tolerance = 1e-8, info = info)
  sm <- fit$smooth[[1]]
  coefs <- sm$first.para:sm$last.para
  expect_length(sm$S, 0)
  expect_length(fit$sp, 0)
  expect_equal(sum(fit$edf[coefs]), length(coefs), tolerance = 1e-8, info = info)
  expect_equal(length(coefs), ref$rank - 1, info = info)
  test <- summary(ref)$fstatistic
  expect_equal(
    as.numeric(summary(fit)$s.table[1, c("edf", "F", "p-value")]),
    c(test[[2]], test[[1]], pf(test[[1]], test[[2]], test[[3]], lower.tail = FALSE)),
    tolerance = 1e-6,
    info = info
  )
}

simpson <- function(curves) compute_integration_weights(
  matrix(tgrid, nrow(curves), nt, byrow = TRUE), "simpson"
)

test_that("lf(), af() and lf.vd() terms with fx = TRUE are least squares fits", {
  tmat <- matrix(tgrid, n, nt, byrow = TRUE)
  L <- simpson(X)
  vd <- lf.vd(Xv, k = 9)$data
  Xq <- apply(X, 2, function(x) (rank(x) - 1) / (n - 1))
  s <- mgcv::s
  te <- mgcv::te
  cases <- list(
    lf = list(
      y ~ lf(X, k = 6, fx = TRUE),
      term_design(s(a, k = 6), list(a = tmat), L * X)
    ),
    lf_cs = list( # no unpenalized functions, tested as a random effect otherwise
      y ~ lf(X, bs = "cs", k = 6, fx = TRUE),
      term_design(s(a, bs = "cr", k = 6), list(a = tmat), L * X)
    ),
    af_te = list(
      y ~ af(X, k = c(4, 4), fx = TRUE),
      term_design(te(a, b, k = c(4, 4)), list(a = tmat, b = X), L)
    ),
    af_margins = list(
      y ~ af(X, k = c(4, 4), fx = c(TRUE, TRUE)),
      term_design(te(a, b, k = c(4, 4)), list(a = tmat, b = X), L)
    ),
    af_s = list(
      y ~ af(X, basistype = "s", k = 12, fx = TRUE),
      term_design(s(a, b, k = 12), list(a = tmat, b = X), L)
    ),
    af_Q = list(
      y ~ af(X, k = c(4, 4), Qtransform = TRUE, fx = TRUE),
      term_design(te(a, b, k = c(4, 4)), list(a = tmat, b = Xq), L)
    ),
    lf.vd_s = list(
      y ~ lf.vd(Xv, k = 9, fx = TRUE),
      term_design(s(a, b, k = 9), list(a = vd$Xv.arg, b = vd$Xv.vd), vd$L.Xv)
    ),
    lf.vd_te = list(
      y ~ lf.vd(Xv, basistype = "te", k = c(4, 4), fx = TRUE),
      term_design(
        te(a, b, k = c(4, 4)), list(a = vd$Xv.arg, b = vd$Xv.vd), vd$L.Xv
      )
    ),
    # mgcv's t2() does not accept fx = TRUE in any version
    lf.vd_t2 = list(
      y ~ lf.vd(Xv, basistype = "t2", k = c(4, 4), fx = TRUE),
      term_design(
        te(a, b, k = c(4, 4)), list(a = vd$Xv.arg, b = vd$Xv.vd), vd$L.Xv
      )
    )
  )
  pdf(NULL)
  on.exit(dev.off())
  for (info in names(cases)) {
    fit <- pfr(cases[[info]][[1]])
    expect_least_squares(fit, cases[[info]][[2]], info)

    # the design matrix for the data of the fit is that of the fit
    expect_equal(
      unname(c(predict(fit, newdata = list(X = X, Xv = Xv), type = "response"))),
      unname(c(fitted(fit))),
      tolerance = 1e-8,
      info = info
    )
    expect_true(all(is.finite(predict(fit, newdata = new_data))), info = info)
    est <- coef(fit)
    expect_true(all(is.finite(est$value)) && all(est$se > 0), info = info)
    expect_no_error(plot(fit))
  }

  # the estimated coefficient function gives the fitted values
  fit <- pfr(y ~ lf(X, k = 6, fx = TRUE))
  est <- coef(fit, n = nt)
  expect_equal(
    c(fit$coefficients[[1]] + (L * X) %*% est$value),
    unname(c(fitted(fit))),
    tolerance = 1e-8
  )
})

test_that("fits with fx = TRUE equal those of mgcv, if it can fit them", {
  skip_if(packageVersion("mgcv") > "1.9.1")
  tmat <- matrix(tgrid, n, nt, byrow = TRUE)
  LX <- simpson(X) * X
  # with and without a centering constraint
  LX0 <- LX / rowSums(LX)
  for (weights in list(LX, LX0)) {
    ref <- mgcv::gam(
      y ~ s(tmat, by = weights, k = 6, fx = TRUE) + s(z),
      method = "REML"
    )
    Xw <- weights
    fit <- pfr(y ~ lf(Xw, L = 1 + 0 * Xw, k = 6, fx = TRUE) + s(z))
    expect_equal(unname(coef(fit, select = 0, se = FALSE)), unname(coef(ref)), tolerance = 1e-8)
    expect_equal(unname(vcov(fit)), unname(vcov(ref)), tolerance = 1e-8)
    expect_equal(unname(fit$sp), unname(ref$sp), tolerance = 1e-6)
    expect_equal(
      unname(summary(fit)$s.table), unname(summary(ref)$s.table),
      tolerance = 1e-6
    )
    expect_equal(fit$smooth[[1]]$meanL1, ref$smooth[[1]]$meanL1)
  }
})

test_that("terms with fx = TRUE work for all fitters", {
  # Reference: the unpenalized term as covariates of a parametric model
  D <- term_design(
    mgcv::s(a, k = 6),
    list(a = matrix(tgrid, n, nt, byrow = TRUE)),
    simpson(X) * X
  )
  compare <- function(fit, ref, tolerance = 1e-6, n_sp = 1) {
    if (!inherits(fit, "gam")) {
      fit <- fit$gam
      ref <- ref$gam
    }
    expect_equal(unname(c(fitted(fit))), unname(c(fitted(ref))), tolerance = tolerance)
    expect_length(fit$sp, n_sp)
    expect_equal(sum(fit$edf[2:7]), 6, tolerance = 1e-6)
    expect_true(all(is.finite(summary(fit)$s.table)))
  }
  frml <- y ~ lf(X, k = 6, fx = TRUE) + s(z)
  compare(pfr(frml), mgcv::gam(y ~ D + s(z), method = "REML"))
  compare(
    pfr(frml, select = TRUE),
    mgcv::gam(y ~ D + s(z), method = "REML", select = TRUE),
    n_sp = 2
  )
  for (method in c("REML", "fREML")) {
    compare(
      pfr(frml, fitter = "bam", method = method),
      mgcv::bam(y ~ D + s(z), method = method)
    )
  }
  compare(
    pfr(frml, fitter = "bam", method = "fREML", discrete = TRUE),
    mgcv::bam(y ~ D + s(z), method = "fREML"),
    tolerance = 1e-3
  )
  compare(pfr(frml, fitter = "gamm"), mgcv::gamm(y ~ D + s(z), method = "REML"), 1e-4)
  skip_if_not_installed("gamm4")
  compare(
    # gamm4() warns that it does not use `method`
    suppressWarnings(pfr(frml, fitter = "gamm4", method = NULL)),
    gamm4::gamm4(y ~ D + s(z)),
    1e-4
  )
})

test_that("ff() and sff() terms with fx = TRUE are least squares fits", {
  skip_on_cran()
  set.seed(1652)
  m <- 40
  s_grid <- seq(0, 1, length.out = 18)
  t_grid <- seq(0, 1, length.out = 10)
  W <- random_curves(m, s_grid)
  Y <- W %*% outer(s_grid, t_grid, function(s, t) s * sin(3 * t)) / 18 +
    rnorm(m * 10, sd = 0.2)
  dat <- data.frame(id = seq_len(m))
  dat$W <- W
  dat$Y <- Y

  # response in long format: t varies fastest
  curve <- rep(seq_len(m), each = 10)
  coords <- list(
    s = matrix(s_grid, 10 * m, 18, byrow = TRUE),
    t = matrix(rep(t_grid, m), 10 * m, 18),
    x = W[curve, ]
  )
  L <- compute_integration_weights(matrix(s_grid, m, 18, byrow = TRUE), "simpson")
  LW <- (L * W)[curve, ]
  s <- mgcv::s
  te <- mgcv::te
  ps <- list(bs = "ps", k = c(5, 4), m = list(c(2, 1), c(2, 1)), fx = TRUE)
  design_te <- term_design(te(s, t, bs = "ps", k = c(5, 4)), coords, LW)
  cases <- list(
    te = list(Y ~ -1 + ff(W, xind = s_grid, splinepars = ps), design_te),
    t2 = list(
      Y ~ -1 + ff(W, xind = s_grid, basistype = "t2", splinepars = ps),
      design_te
    ),
    ti = list(
      Y ~ -1 + ff(W, xind = s_grid, basistype = "ti", splinepars = ps),
      # "reparameterization unstable for margin"
      suppressWarnings(
        term_design(mgcv::ti(s, t, bs = "ps", k = c(5, 4)), coords, LW)
      )
    ),
    s = list(
      Y ~ -1 +
        ff(
          W,
          xind = s_grid,
          basistype = "s",
          splinepars = list(bs = "tp", k = 12, fx = TRUE)
        ),
      term_design(s(s, t, k = 12), coords, LW)
    ),
    sff = list(
      Y ~ -1 +
        sff(
          W,
          xind = s_grid,
          splinepars = list(bs = "ps", k = c(4, 4, 4), m = c(2, 2, 2), fx = TRUE)
        ),
      term_design(te(t, s, x, bs = "ps", k = c(4, 4, 4)), coords, L[curve, ])
    )
  )
  pdf(NULL)
  on.exit(dev.off())
  for (info in names(cases)) {
    for (algorithm in c("gam", "bam")) {
      fit <- quiet(
        pffr(cases[[info]][[1]], yind = t_grid, data = dat, algorithm = algorithm)
      )
      # no intercept in the model
      ref <- lm(as.vector(t(Y)) ~ 0 + cases[[info]][[2]])
      expect_equal(
        as.vector(t(fitted(fit))), unname(fitted(ref)),
        tolerance = 1e-6, info = info
      )
      expect_length(fit$sp, 0)
      expect_equal(sum(fit$edf), ref$rank, tolerance = 1e-5, info = info)
    }
    expect_match(rownames(summary(fit)$s.table), "ff(W)", fixed = TRUE)
    expect_equal(
      unname(quiet(predict(fit, newdata = dat))), unname(fitted(fit)),
      tolerance = 1e-6, info = info
    )
    expect_length(quiet(coef(fit, n1 = 6, n2 = 6, n3 = 3))$smterms, 1)
    expect_no_error(quiet(plot(fit)))
  }
})

test_that("fpc(penalize = FALSE) works for all fitters", {
  frml <- y ~ fpc(X, ncomp = 4, k = 10, penalize = FALSE) + s(z)
  fit <- pfr(frml)
  D <- predict(fit, type = "lpmatrix")[, 2:5]
  expect_equal(
    c(fitted(fit)), c(fitted(mgcv::gam(y ~ D + s(z), method = "REML"))),
    tolerance = 1e-8
  )
  expect_length(fit$smooth[[1]]$S, 0)
  fits <- list(
    pfr(frml, fitter = "bam", method = "fREML"),
    pfr(frml, fitter = "gamm")$gam,
    if (requireNamespace("gamm4", quietly = TRUE)) {
      suppressWarnings(pfr(frml, fitter = "gamm4", method = NULL))$gam
    }
  )
  for (other in Filter(Negate(is.null), fits)) {
    expect_equal(unname(c(fitted(other))), unname(c(fitted(fit))), tolerance = 1e-4)
    expect_equal(sum(other$edf[2:5]), 4, tolerance = 1e-6)
  }
})

test_that("other terms are not affected by the handling of fx = TRUE", {
  no_change <- list(
    quote(te(a, b, fx = c(TRUE, FALSE))),
    quote(te(a, b, fx = FALSE)),
    quote(s(a, k = 5))
  )
  for (call in no_change) expect_identical(unpenalized_call(call), call)
  expect_null(lf(X, k = 6)$call$bs)
  expect_identical(
    as.character(af(X, k = c(4, 4), fx = c(TRUE, FALSE))$call$bs), "af"
  )
  fit <- pfr(y ~ af(X, k = c(4, 4), fx = c(TRUE, FALSE)))
  expect_length(fit$sp, 1)

  # vector arguments: never affected by the bug in mgcv
  dat <- data.frame(z = z[1:30])
  dat$Y <- outer(z[1:30], 1:8 / 8) + rnorm(240, sd = 0.1)
  fit <- quiet(pffr(
    Y ~ c(s(z, k = 5, fx = TRUE)),
    data = dat,
    bs.int = list(bs = "ps", k = 5, m = c(2, 1), fx = TRUE)
  ))
  expect_length(fit$sp, 0)
  expect_equal(sum(fit$edf), length(coef(fit, raw = TRUE)), tolerance = 1e-8)
})

test_that("arguments that contradict fx = TRUE give clear errors", {
  expect_error(lf(X, fx = TRUE, sp = 1), "`sp` cannot be used")
  expect_error(af(X, fx = TRUE, sp = c(1, 1)), "`sp` cannot be used")
  expect_error(af(X, basistype = "t2", fx = TRUE), "basistype = \"te\"")
  expect_error(pfr(y ~ lf(X, fx = TRUE, id = 1)), "cannot have an `id`")
})
