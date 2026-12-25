# Terms for fd objects must be the same as for the matrix of their evaluations.

# Smooth curves on [0, 2]. X_fd has names for its 30 evaluation points, plain_fd
# is the same function without them.
sim_fd_data <- function(n = 60, n_grid = 30) {
  argvals <- seq(0, 2, length.out = n_grid)
  basis <- fda::create.bspline.basis(c(0, 2), nbasis = 8)
  scores <- matrix(rnorm(8 * n), 8)
  X_fd <- fda::Data2fd(argvals, fda::eval.basis(argvals, basis) %*% scores, basis)
  X <- t(fda::eval.fd(argvals, X_fd))
  list(
    argvals = argvals,
    data = list(
      y = drop(X %*% sin(pi * argvals)) / n_grid + rnorm(n, sd = 0.1),
      X = X,
      X_fd = X_fd,
      plain_fd = fda::fd(unname(X_fd$coefs), basis)
    )
  )
}

# Fit `term` for the covariate `fd_name` and for its evaluations under the same
# name, and compare everything that uses the data of the term.
expect_same_as_matrix <- function(
  term,
  sim,
  fd_name = "X_fd",
  X = sim$data$X,
  fitter = pfr
) {
  formula <- as.formula(
    paste("y ~", sub("X", fd_name, term, fixed = TRUE)),
    env = list2env(sim["argvals"], parent = globalenv())
  )
  data_matrix <- sim$data
  data_matrix[[fd_name]] <- X
  fit <- fitter(formula, data = sim$data)
  ref <- fitter(formula, data = data_matrix)

  expect_named(fit$smooth, names(ref$smooth))
  expect_setequal(
    grep("^y$", names(fit$model), invert = TRUE, value = TRUE),
    c(fit$smooth[[1]]$term, fit$smooth[[1]]$by)
  )
  expect_true(all(grepl(paste0(fd_name, "\\b"), names(fit$model)[-1])))
  expect_equal(fitted(fit), fitted(ref), tolerance = 1e-8)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(fit))
  if (inherits(fit, "pfr")) {
    expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
  }

  new_fd <- setNames(list(sim$data[[fd_name]][5:1]), fd_name)
  new_matrix <- setNames(list(X[5:1, ]), fd_name)
  expected <- as.numeric(fitted(ref))[5:1]
  expect_equal(as.numeric(predict(fit, new_fd)), expected, tolerance = 1e-6)
  expect_equal(as.numeric(predict(fit, new_matrix)), expected, tolerance = 1e-6)
  expect_equal(as.numeric(predict(ref, new_fd)), expected, tolerance = 1e-6)
  invisible(fit)
}

test_that("pfr() terms accept fd objects", {
  set.seed(1601)
  sim <- sim_fd_data()
  fit <- expect_same_as_matrix("lf(X, argvals = argvals, k = 8)", sim)
  expect_named(fit$smooth, "s(X_fd.tmat):L.X_fd")
  expect_same_as_matrix("af(X, argvals = argvals, k = c(5, 5))", sim)
  expect_same_as_matrix(
    "af(X, argvals = argvals, k = c(5, 5), Qtransform = TRUE)",
    sim
  )
  expect_same_as_matrix("fpc(X, argvals = argvals, k = 10)", sim)
  expect_same_as_matrix("peer(X, argvals = argvals)", sim)
  expect_same_as_matrix(
    "lf(X, argvals = argvals, k = 8, presmooth = 'bspline')",
    sim
  )
})

test_that("fgam() terms accept fd objects", {
  set.seed(1602)
  sim <- sim_fd_data()
  expect_same_as_matrix("lf(X, argvals = argvals, k = 8)", sim, fitter = fgam)
  expect_same_as_matrix(
    "af(X, argvals = argvals, k = c(5, 5))",
    sim,
    fitter = fgam
  )
})

test_that("the default grid covers the domain of the fd object", {
  set.seed(1603)
  sim <- sim_fd_data()
  grid <- seq(0, 2, length.out = 401)
  for (term in c("lf(%s, k = 8)", "af(%s, k = c(5, 5))", "fpc(%s, k = 10)")) {
    fit <- pfr(as.formula(paste("y ~", sprintf(term, "X_fd"))), data = sim$data)
    expect_equal(fit$pfr$ft[[1]]$xind, sim$argvals)
    fit <- pfr(
      as.formula(paste("y ~", sprintf(term, "plain_fd"))),
      data = sim$data
    )
    expect_equal(fit$pfr$ft[[1]]$xind, grid)
    expect_equal(
      as.numeric(predict(fit, sim$data["plain_fd"])),
      as.numeric(fitted(fit)),
      tolerance = 1e-6
    )
  }
  # used to be a single point
  term <- with(sim$data, peer(plain_fd))
  expect_equal(term$xind, grid)
  expect_equal(term$tindname, "plain_fd.tmat")
})

test_that("fd objects can be evaluated on curve-specific grids", {
  set.seed(1604)
  sim <- sim_fd_data()
  X_fd <- sim$data$X_fd
  argvals <- t(sapply(seq(1, 1.5, length.out = 60), \(p) 2 * (0:29 / 29)^p))
  X_fd_matrix <- t(sapply(1:60, \(i) fda::eval.fd(argvals[i, ], X_fd[i])))
  for (constructor in list(lf, af, peer)) {
    # only the grids differ from the previous tests, compare the terms' data
    term <- suppressMessages(constructor(X_fd, argvals = argvals))
    ref <- suppressMessages(constructor(X_fd_matrix, argvals = argvals))
    expect_equal(unname(term$data), unname(ref$data), check.attributes = FALSE)
  }
})

test_that("several fd covariates are kept apart", {
  set.seed(1605)
  sim <- sim_fd_data()
  dat <- sim$data
  dat$Z_fd <- sim_fd_data()$data$X_fd
  fit <- pfr(y ~ lf(X_fd, k = 6) + lf(Z_fd, k = 6), data = dat)
  expect_named(fit$smooth, c("s(X_fd.tmat):L.X_fd", "s(Z_fd.tmat):L.Z_fd"))
  # variables that are not in the model are ignored
  new <- dat[c("plain_fd", "Z_fd", "X_fd")]
  expect_equal(
    as.numeric(predict(fit, new)),
    as.numeric(fitted(fit)),
    tolerance = 1e-8
  )
  expect_equal(
    drop(predict(fit, new, type = "lpmatrix") %*% fit$coefficients),
    as.numeric(fitted(fit)),
    tolerance = 1e-8,
    check.attributes = FALSE
  )
  attr(new, "tmat") <- matrix(sim$argvals, 60, 30, byrow = TRUE)
  expect_error(predict(fit, new, type = "lpmatrix"), "tmat of newdata cannot")
})

test_that("unsupported fd input is a clear error", {
  set.seed(1606)
  sim <- sim_fd_data()
  dat <- sim$data
  expect_error(
    pfr(y ~ lf.vd(X_fd), data = dat),
    "lf.vd() does not accept fd",
    fixed = TRUE
  )
  expect_error(lf_old(dat$X_fd), "lf_old() does not accept fd", fixed = TRUE)
  expect_error(af_old(dat$X_fd), "af_old() does not accept fd", fixed = TRUE)
  fit <- pfr(y ~ fpc(X_fd[1:60], k = 10), data = dat)
  expect_error(predict(fit, dat["X_fd"]), "no lf(), af()", fixed = TRUE)
})
