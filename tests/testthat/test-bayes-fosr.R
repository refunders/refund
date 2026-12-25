# Fitting functions behind bayes_fosr(), called without printing progress.
quiet_fosr <- function(...) bayes_fosr(..., verbose = FALSE)

test_that("bayes_fosr() fitters use the covariates without warnings (#143)", {
  set.seed(143)
  n <- 24
  dat <- data.frame(
    g = factor(rep(c("a", "b", "c"), 8)),
    z = rnorm(8)[rep(1:8, each = 3)],
    id = rep(1:8, each = 3)
  )
  dat$Y <- matrix(rnorm(n * 12), n) + rnorm(8)[dat$id]
  gibbs <- list(N.iter = 20, N.burn = 10)

  for (cov.method in c("FPCA", "Wishart")) {
    for (est.method in c("VB", "Gibbs")) {
      args <- list(
        data = dat,
        est.method = est.method,
        cov.method = cov.method
      )
      if (est.method == "Gibbs") args <- c(args, gibbs)
      expect_no_warning(do.call(quiet_fosr, c(Y ~ g, args)))
      expect_no_warning(do.call(quiet_fosr, c(Y ~ z + re(id), args)))
    }
  }

  # default contrasts, as in lm()
  expect_no_warning(ols <- quiet_fosr(Y ~ g, data = dat, est.method = "OLS"))
  expect_no_warning(quiet_fosr(Y ~ g, data = dat, est.method = "GLS"))
  Theta <- splines::bs(1:12, df = 5, intercept = TRUE)
  ref <- coef(lm(Y ~ g, data = dat)) %*% Theta %*%
    solve(crossprod(Theta), t(Theta))
  expect_equal(unname(ols$beta.hat), unname(ref))
})

# Curves of subjects, sorted by subject; `x` is constant within subjects.
simulate_curves <- function(n_visits) {
  set.seed(142)
  id <- rep(seq_along(n_visits), n_visits)
  s <- seq(0, 1, length.out = 12)
  x <- rnorm(length(n_visits))
  b <- 3 * sample(seq_along(n_visits) - ceiling(length(n_visits) / 2))
  subject <- outer(x, sin(2 * pi * s)) + b
  dat <- data.frame(id = id, x = x[id])
  dat$truth <- subject[id, ]
  dat$Y <- dat$truth +
    outer(rnorm(length(id), sd = 0.3), cos(pi * s)) +
    matrix(rnorm(length(id) * 12, sd = 0.1), length(id))
  dat
}

# Interleaves subjects of a sorted id but keeps the order of their curves.
interleave <- function(id) {
  index <- integer(length(id))
  index[order(sample(id))] <- seq_along(id)
  index
}

fit_multilevel <- function(data, est.method, cov.method) {
  args <- list(
    Y ~ x + re(id),
    data = data,
    est.method = est.method,
    cov.method = cov.method
  )
  if (est.method == "Gibbs") args <- c(args, N.iter = 40, N.burn = 20)
  set.seed(1)
  do.call(quiet_fosr, args)
}

# Fit of permuted data, with the rows of the results in the original order.
expect_same_fit <- function(permuted, fit, index, info) {
  back <- order(index)
  for (what in c("beta.hat", "beta.LB", "beta.UB")) {
    expect_equal(permuted[[what]], fit[[what]], info = info)
  }
  for (what in intersect(c("Yhat", "ranef"), names(fit))) {
    expect_equal(
      unname(permuted[[what]][back, ]),
      unname(fit[[what]]),
      info = info
    )
  }
  if (!is.null(fit$fpca.obj)) {
    expect_equal(
      unname(permuted$fpca.obj$Yhat[back, ]),
      unname(fit$fpca.obj$Yhat),
      info = info
    )
  }
}

test_that("multilevel fits do not depend on the order of subjects (#142)", {
  skip_on_cran()
  for (n_visits in list(rep(3, 7), c(4, 2, 5, 3, 2, 1, 4))) {
    dat <- simulate_curves(n_visits)
    labels <- c("g", "c", "a", "f", "b", "e", "d")
    ids <- list(
      integer = dat$id,
      # rows are not in the order of the levels, even for contiguous blocks
      character = labels[dat$id],
      factor = factor(labels[dat$id], levels = c("z", labels[7:1], "y"))
    )
    for (est.method in c("VB", "Gibbs")) {
      for (cov.method in c("FPCA", "Wishart")) {
        for (type in names(ids)) {
          info <- paste(est.method, cov.method, type)
          dat$id <- ids[[type]]
          fit <- fit_multilevel(dat, est.method, cov.method)
          # differences between subjects are 3 or more
          expect_lt(sqrt(mean((fit$Yhat - dat$truth)^2)), 0.5)
          index <- interleave(as.integer(ids$integer))
          permuted <- fit_multilevel(dat[index, ], est.method, cov.method)
          expect_same_fit(permuted, fit, index, info)
        }
      }
    }
  }
})

test_that("multilevel fits do not depend on the order within subjects (#142)", {
  dat <- simulate_curves(c(4, 2, 5, 3, 2, 1, 4))
  index <- sample(nrow(dat))
  # deterministic
  fit <- fit_multilevel(dat, "VB", "Wishart")
  permuted <- fit_multilevel(dat[index, ], "VB", "Wishart")
  expect_same_fit(permuted, fit, index, "VB Wishart")
  # random numbers are used for other curves, so only approximately
  for (args in list(c("VB", "FPCA"), c("Gibbs", "FPCA"), c("Gibbs", "Wishart"))) {
    permuted <- fit_multilevel(dat[index, ], args[1], args[2])
    expect_lt(sqrt(mean((permuted$Yhat - dat$truth[index, ])^2)), 0.5)
  }
})

test_that("random effects are returned for the rows of the data (#142)", {
  dat <- simulate_curves(c(4, 2, 5, 3, 2, 1, 4))
  dat <- dat[interleave(dat$id), ]
  for (est.method in c("VB", "Gibbs")) {
    fit <- fit_multilevel(dat, est.method, "FPCA")
    expect_identical(rownames(fit$ranef), rownames(dat))
    first <- match(dat$id, dat$id)
    expect_equal(unname(fit$ranef), unname(fit$ranef[first, ]))
    expect_equal(
      unname(fit$Yhat - fit$ranef),
      unname(cbind(1, dat$x) %*% fit$beta.hat)
    )
  }
})

test_that("Wishart fitters use covariates that vary within subjects (#157)", {
  dat <- simulate_curves(rep(c(4, 2, 5, 3, 2, 1, 4), 2))
  n <- nrow(dat)
  s <- seq(0, 1, length.out = 12)
  # `w` also varies between subjects, `visit` has the same values for most
  dat$w <- rnorm(n) + dat$id / 5
  dat$visit <- ave(dat$id, dat$id, FUN = seq_along)
  effects <- dat$w %o% (2 + s) + dat$visit %o% (s^2 - 1)
  dat$Y <- dat$Y + effects
  dat$truth <- dat$truth + effects
  index <- sample(n)
  fit <- function(data, est.method, cov.method, ...) {
    set.seed(1)
    quiet_fosr(
      Y ~ x + w + visit + re(id),
      data = data,
      est.method = est.method,
      cov.method = cov.method,
      ...
    )
  }
  vb <- fit(dat, "VB", "Wishart")
  gibbs <- fit(dat, "Gibbs", "Wishart", N.iter = 300, N.burn = 100)
  for (wish in list(vb, gibbs)) {
    # within-subject effects
    expect_lt(max(abs(wish$beta.hat[3, ] - (2 + s))), 0.15)
    expect_lt(max(abs(wish$beta.hat[4, ] - (s^2 - 1))), 0.15)
    expect_lt(sqrt(mean((wish$Yhat - dat$truth)^2)), 0.3)
  }
  # same effects as with FPCA, if `w` only varies within subjects (otherwise the
  # fixed number of iterations of vb_mult_fpca() is too small)
  within <- dat
  within$w <- dat$w - ave(dat$w, dat$id)
  within$Y <- dat$Y - (dat$w - within$w) %o% (2 + s)
  expect_equal(
    fit(within, "VB", "Wishart")$beta.hat[3:4, ],
    fit(within, "VB", "FPCA")$beta.hat[3:4, ],
    tolerance = 0.03
  )
  # fixed effects plus one curve per subject
  b <- vb$Yhat - model.matrix(~ x + w + visit, dat) %*% vb$beta.hat
  expect_equal(unname(b), unname(b[match(dat$id, dat$id), ]))
  # any order of the rows
  expect_same_fit(fit(dat[index, ], "VB", "Wishart"), vb, index, "VB")
  # all subjects have the same mean of `visit`: only information within subjects
  balanced <- dat[ave(dat$id, dat$id, FUN = length) >= 4 & dat$visit <= 4, ]
  vb <- fit(balanced, "VB", "Wishart")
  expect_lt(max(abs(vb$beta.hat[4, ] - (s^2 - 1))), 0.15)
})

test_that("split_design() separates between and within subjects (#157)", {
  X <- cbind(1, c(0.1, 0.1, 0.7, 0.1), c(1, 2, 5, 6))
  split <- split_design(X, c(2, 2, 1, 2))
  expect_equal(unname(split$between), rbind(c(1, 0.7, 5), c(1, 0.1, 3)))
  # exactly zero for constant covariates
  expect_identical(unname(split$within[, 1:2]), matrix(0, 4, 2))
  expect_equal(unname(split$within[, 3]), c(-2, -1, 0, 3))
})

test_that("models with a single fixed effect or FPC can be fitted (#158)", {
  skip_on_cran()
  set.seed(158)
  id <- rep(1:12, rep(2:4, 4))
  n <- length(id)
  s <- seq(0, 1, length.out = 12)
  b <- rnorm(12, sd = 0.2)
  dat <- data.frame(id = id, x = runif(n, 1, 2))
  dat$Y <- rep(1, n) %o% (3 + 4 * s * (1 - s)) +
    (b - mean(b))[id] +
    rnorm(n, sd = 0.2) %o% (s - 0.5) +
    matrix(rnorm(n * 12, sd = 0.1), n)
  dat$Yx <- dat$Y + (dat$x - 1) %o% (3 + 4 * s * (1 - s))

  fits <- expand.grid(
    est.method = c("VB", "Gibbs"),
    cov.method = c("FPCA", "Wishart"),
    re = c("", "+ re(id)"),
    Kp = 1:2,
    stringsAsFactors = FALSE
  )
  fits <- fits[fits$cov.method == "FPCA" | fits$Kp == 2, ]
  for (i in seq_len(nrow(fits))) {
    args <- list(
      data = dat,
      est.method = fits$est.method[i],
      cov.method = fits$cov.method[i]
    )
    if (fits$cov.method[i] == "FPCA") args$Kp <- fits$Kp[i]
    if (fits$est.method[i] == "Gibbs") {
      args <- c(args, N.iter = 60, N.burn = 20, SEED = 1)
    }
    info <- paste(fits[i, ], collapse = " ")
    fit <- do.call(quiet_fosr, c(as.formula(paste("Y ~ 1", fits$re[i])), args))
    expect_equal(dim(fit$beta.hat), c(1, 12), info = info)
    expect_lt(max(abs(fit$beta.hat - colMeans(dat$Y))), 0.3, label = info)
    # regression through the origin
    formula <- as.formula(paste("Yx ~ 0 + x", fits$re[i]))
    fit <- do.call(quiet_fosr, c(formula, args))
    expect_lt(max(abs(fit$beta.hat - colMeans(dat$Y))), 0.3, label = info)
  }
})

test_that("multilevel fitters drop rows with missing values (#159)", {
  skip_on_cran()
  dat <- simulate_curves(c(4, 2, 5, 3, 2, 1, 4))
  dat <- dat[interleave(dat$id), ]
  only <- which(dat$id == 6) # subject with a single curve
  cases <- list(x = 3, Y_row = 1, Y_value = 7, id = 5, subject = only)
  cases$all <- unlist(cases)
  for (case in names(cases)) {
    drop <- cases[[case]]
    miss <- dat
    switch(case,
      x = , subject = miss$x[drop] <- NA,
      Y_row = miss$Y[drop, ] <- NA,
      Y_value = miss$Y[drop, 3] <- NA,
      id = miss$id[drop] <- NA,
      all = {
        miss$x[drop[c(1, 5)]] <- NA
        miss$Y[drop[2], ] <- NA
        miss$Y[drop[3], 3] <- NA
        miss$id[drop[4]] <- NA
      }
    )
    for (est.method in c("VB", "Gibbs")) {
      for (cov.method in c("FPCA", "Wishart")) {
        info <- paste(est.method, cov.method, case)
        fit <- fit_multilevel(miss, est.method, cov.method)
        ref <- fit_multilevel(dat[-drop, ], est.method, cov.method)
        expect_equal(fit$beta.hat, ref$beta.hat, info = info)
        expect_equal(fit$beta.UB, ref$beta.UB, info = info)
        for (what in intersect(c("Yhat", "ranef"), names(fit))) {
          expect_equal(nrow(fit[[what]]), nrow(dat), info = info)
          expect_equal(fit[[what]][-drop, ], ref[[what]], info = info)
          expect_true(all(is.na(fit[[what]][drop, ])), info = info)
        }
        if (!is.null(fit$fpca.obj)) {
          scores <- fit$fpca.obj$scores
          expect_equal(scores[-drop, ], ref$fpca.obj$scores, info = info)
          expect_true(all(is.na(scores[drop, ])), info = info)
        }
      }
    }
  }
})

test_that("multilevel fitters find variables outside of data frames (#159)", {
  dat <- simulate_curves(rep(3, 7))
  dat$x[2] <- NA
  fit <- fit_multilevel(dat, "VB", "Wishart")
  Y <- dat$Y
  x <- dat$x
  id <- dat$id
  args <- list(cov.method = "Wishart", verbose = FALSE)
  for (data in list(NULL, as.list(dat), list2env(as.list(dat)))) {
    other <- do.call(bayes_fosr, c(list(Y ~ x + re(id), data = data), args))
    expect_equal(other$beta.hat, fit$beta.hat)
    expect_equal(unname(other$Yhat), unname(fit$Yhat))
  }
  id <- id[-1]
  expect_error(bayes_fosr(Y ~ x + re(id)), "Variable lengths differ")
  expect_error(vb_mult_fpca(Y ~ x), "exactly one random intercept")
})

test_that("sum_var_coef() uses all covariances of the coefficients (#162, #163)", {
  set.seed(163)
  X <- cbind(1, rnorm(6, 3), rnorm(6, -2, 5))
  sigma <- crossprod(matrix(rnorm(12 * 12), 12))
  # B x_i = (x_i' %x% I) vec(B)
  ref <- matrix(0, 4, 4)
  for (i in 1:6) {
    A <- t(X[i, ]) %x% diag(4)
    ref <- ref + A %*% sigma %*% t(A)
  }
  expect_equal(sum_var_coef(sigma, crossprod(X)), ref)
})

test_that("vb_cs_wish() is correct for covariates on any scale (#163)", {
  set.seed(163)
  n <- 40
  s <- seq(0, 1, length.out = 12)
  x <- rnorm(n)
  Y <- rep(1, n) %o% (1 + s) +
    x %o% (2 + s) +
    rnorm(n, sd = 0.5) %o% cos(pi * s) +
    matrix(rnorm(n * 12, sd = 0.3), n)
  for (scale in c(0.01, 1, 100)) {
    dat <- data.frame(x = x * scale)
    dat$Y <- Y
    vb <- vb_cs_wish(Y ~ x, data = dat, verbose = FALSE)
    gibbs <- gibbs_cs_wish(
      Y ~ x,
      data = dat,
      verbose = FALSE,
      N.iter = 300,
      N.burn = 100,
      SEED = 1
    )
    width <- gibbs$beta.UB - gibbs$beta.LB
    expect_lt(max(abs(vb$beta.hat - gibbs$beta.hat) / width), 0.1)
    ratio <- rowMeans(vb$beta.UB - vb$beta.LB) / rowMeans(width)
    expect_true(all(ratio > 0.8 & ratio < 1.2), info = scale)
  }
})

test_that("vb_mult_wish() is correct for correlated covariates (#162)", {
  set.seed(162)
  id <- rep(1:15, each = 3)
  n <- length(id)
  s <- seq(0, 1, length.out = 12)
  z1 <- rnorm(15)
  z2 <- 0.9 * z1 + sqrt(1 - 0.9^2) * rnorm(15)
  dat <- data.frame(id = id, z1 = z1[id] + 4, z2 = z2[id] + 4)
  dat$Y <- dat$z1 %o% s +
    dat$z2 %o% (1 - s) +
    rnorm(15)[id] +
    rnorm(n, sd = 0.3) %o% cos(pi * s) +
    matrix(rnorm(n * 12, sd = 0.2), n)
  vb <- vb_mult_wish(Y ~ z1 + z2 + re(id), data = dat, verbose = FALSE)
  gibbs <- gibbs_mult_wish(
    Y ~ z1 + z2 + re(id),
    data = dat,
    verbose = FALSE,
    N.iter = 400,
    N.burn = 100,
    SEED = 1
  )
  width <- gibbs$beta.UB - gibbs$beta.LB
  expect_lt(max(abs(vb$beta.hat - gibbs$beta.hat) / width), 0.15)
  ratio <- rowMeans(vb$beta.UB - vb$beta.LB) / rowMeans(width)
  expect_true(all(ratio > 0.8 & ratio < 1.2))
})

test_that("vb_mult_fpca() does not underestimate the variance of FPCs (#163)", {
  set.seed(3)
  id <- rep(1:30, rep(2:4, 10))
  n <- length(id)
  s <- seq(0, 1, length.out = 12)
  x <- rnorm(n)
  scores <- 0.6 * as.vector(scale(rnorm(n)))
  dat <- data.frame(id = id, x = x)
  dat$Y <- x %o% s +
    rnorm(30, sd = 0.5)[id] +
    scores %o% (sqrt(2) * cos(pi * s)) +
    matrix(rnorm(n * 12, sd = 0.3), n)
  fit <- vb_mult_fpca(Y ~ x + re(id), data = dat, verbose = FALSE, Kp = 1)
  # true value 0.36
  expect_gt(fit$fpca.obj$evalues, 0.22)
  expect_lt(abs(fit$sigeps.pm - 0.09), 0.01)
})
