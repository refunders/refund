# Functions that need packages in Suggests, and the replacements for
# magic::adiag() and lme4::mkReTrms() (#14).

test_that("check_suggested() names the missing package and its use", {
  expect_error(
    check_suggested("notApackage", "method = \"x\""),
    "Package \"notApackage\" is needed for method = \"x\"",
    fixed = TRUE
  )
  expect_true(check_suggested("stats", "nothing"))
})

test_that("functions check for the suggested packages they need", {
  # behave as if none of the suggested packages were installed
  local_mocked_bindings(
    check_suggested = function(pkg, what) stop("needs ", pkg, call. = FALSE)
  )
  set.seed(1)
  Y <- matrix(rnorm(200), 20)
  dat <- data.frame(x = rnorm(20), y = rnorm(20))
  dat$Y <- Y
  expect_error(pffr(Y ~ x, data = dat, algorithm = "gamm4"), "needs gamm4")
  expect_error(pfr(y ~ s(x), fitter = "gamm4", data = dat), "needs gamm4")
  expect_error(fgam(y ~ s(x), fitter = "gamm4", data = dat), "needs gamm4")
  expect_error(fpca.sc(Y, random.int = TRUE), "needs gamm4")
  expect_error(
    fpca.lfda(
      Y,
      subject.index = rep(1:5, each = 4),
      visit.index = rep(1:4, 5),
      LongiModel.method = "lme"
    ),
    "needs lme4"
  )
  for (method in c("grLasso", "grMCP", "grSCAD")) {
    expect_error(fosr.vs(Y ~ x, data = dat, method = method), "needs grpreg")
  }
  vs <- structure(list(coefficients = Y), class = "fosr.vs")
  expect_error(plot(vs), "needs ggplot2")
  expect_error(gls_cs(Y ~ x, data = dat, basis = "pbs"), "needs pbs")
  expect_error(ols_cs(Y ~ x, data = dat, basis = "pbs"), "needs pbs")
  expect_error(
    suppressWarnings(rlrt.pfr(list(), "constancy")),
    "needs RLRsim"
  )
  X <- matrix(rnorm(40 * 15), 40)
  y <- rnorm(40)
  fit <- pfr(y ~ af(X, k = c(4, 4)))
  expect_error(vis.pfr(fit, plot.type = "contour"), "needs lattice")
  fit <- fgam(y ~ af(X, k = c(4, 4)))
  expect_error(vis.fgam(fit, plot.type = "contour"), "needs lattice")

  # no suggested packages for the defaults
  expect_no_error(fpca.sc(Y))
  expect_no_error(ols_cs(Y ~ x, data = dat, verbose = FALSE))
  expect_no_error(gls_cs(Y ~ x, data = dat, verbose = FALSE))
})

test_that("block_diag() agrees with Matrix::bdiag()", {
  set.seed(1)
  a <- matrix(rnorm(6), 2)
  b <- matrix(rnorm(4), 4)
  empty <- diag(numeric(0))
  bdiag <- function(...) unname(as.matrix(Matrix::bdiag(...)))
  expect_identical(block_diag(a), a)
  expect_equal(block_diag(a, b), bdiag(a, b))
  expect_equal(block_diag(a, b, empty), bdiag(a, b))
  expect_equal(block_diag(empty, a, b, a), bdiag(a, b, a))

  # names as in magic::adiag(): only if all blocks have them
  dimnames(a) <- list(NULL, letters[1:3])
  expect_null(dimnames(block_diag(a, b)))
  expect_equal(dimnames(block_diag(a, a)), list(NULL, letters[c(1:3, 1:3)]))
})

test_that("random_intercept_design() agrees with lme4", {
  expect_identical(
    random_intercept_design("id", data.frame(id = c("b", "a", "b"))),
    cbind(a = c("1" = 0, "2" = 1, "3" = 0), b = c(1, 0, 1))
  )

  skip_if_not_installed("lme4")
  dat <- data.frame(
    num = c(10, 2, 2, 7, 10, 2),
    chr = c("b", "a", "c", "a", "b", "c"),
    # unused level, levels not in alphabetical order
    fac = factor(c("z", "x", "x", "z", "y", "y"), levels = c("z", "w", "y", "x")),
    row.names = letters[1:6]
  )
  dat$miss <- replace(dat$fac, 2, NA)
  dat$y <- 1:6
  # allow groups with a single observation
  control <- lme4::lmerControl(
    check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore"
  )
  for (group in c("num", "chr", "fac", "miss", "num:fac")) {
    Zt <- lme4::lFormula(
      as.formula(paste0("y ~ (1 | ", group, ")")),
      data = dat,
      control = control,
      na.action = na.pass
    )$reTrms$Zt
    expect_equal(
      random_intercept_design(group, dat),
      t(as.matrix(Zt)),
      info = group
    )
  }
})

test_that("bayes_fosr() fits random intercepts without lme4", {
  skip_on_cran()
  set.seed(1)
  id <- rep(paste0("s", 1:6), times = c(4, 3, 5, 4, 3, 5))
  x <- rnorm(24)
  t <- seq(0, 1, length = 20)
  b <- c(-6, 3, 0, 6, -3, 9)
  Y <- outer(x, t) + b[match(id, unique(id))] +
    matrix(rnorm(24 * 20, sd = 0.1), 24)
  dat <- data.frame(x = x, id = id)
  dat$Y <- Y
  invisible(capture.output(
    fit <- bayes_fosr(Y ~ x + re(id), data = dat, cov.method = "Wishart", Kt = 5)
  ))
  # subject effects dominate and must be assigned to the correct rows
  expect_gt(cor(c(fit$Yhat), c(Y)), 0.95)
})
