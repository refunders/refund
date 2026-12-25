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

# Curves for 7 subjects, sorted by subject; `x` is constant within subjects.
multilevel_data <- function(n_visits) {
  set.seed(142)
  id <- rep(seq_along(n_visits), n_visits)
  s <- seq(0, 1, length.out = 12)
  x <- rnorm(length(n_visits))
  b <- 3 * sample(seq_along(n_visits) - 4)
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
    dat <- multilevel_data(n_visits)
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
  dat <- multilevel_data(c(4, 2, 5, 3, 2, 1, 4))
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
  dat <- multilevel_data(c(4, 2, 5, 3, 2, 1, 4))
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

test_that("multilevel fitters check ids and subject-level covariates (#142)", {
  dat <- multilevel_data(rep(3, 7))
  dat$x[2] <- 5
  for (est.method in c("VB", "Gibbs")) {
    expect_warning(
      fit_multilevel(dat, est.method, "Wishart"),
      "covariates vary within subjects"
    )
    expect_no_warning(fit_multilevel(dat, est.method, "FPCA"))
  }
  dat$id[4] <- NA
  for (est.method in c("VB", "Gibbs")) {
    for (cov.method in c("FPCA", "Wishart")) {
      expect_error(
        fit_multilevel(dat, est.method, cov.method),
        "Missing values in the grouping variable"
      )
    }
  }
})

test_that("models with a single fixed effect or FPC can be fitted (#158)", {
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
    fit <- suppressWarnings(
      do.call(quiet_fosr, c(as.formula(paste("Yx ~ 0 + x", fits$re[i])), args))
    )
    expect_lt(max(abs(fit$beta.hat - colMeans(dat$Y))), 0.3, label = info)
  }
})
