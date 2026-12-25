#--------------------------------------
# predict() / coef() for location-scale models (family = gaulss(), #55)
#--------------------------------------
# Reference: direct mgcv::gam() fits of the same model on long-format data.

gaulss_env <- new.env()

gaulss_data <- function() {
  set.seed(5501)
  n <- 24
  yind <- seq(0, 1, length.out = 12)
  z <- rnorm(n)
  sigma <- exp(-1 + yind)
  Y <- outer(z, yind) +
    outer(rep(1, n), sin(2 * pi * yind)) +
    t(sigma * matrix(rnorm(n * 12), 12, n))
  dat <- data.frame(z = z)
  dat$Y <- I(Y)
  list(dat = dat, yind = yind, sigma = sigma)
}

gaulss_bs <- list(bs = "ps", k = 6, m = c(2, 1))

fit_gaulss <- function(sandwich = FALSE) {
  key <- paste0("fit_", sandwich)
  if (is.null(gaulss_env[[key]])) {
    d <- gaulss_data()
    gaulss_env[[key]] <- pffr(
      Y ~ z,
      yind = d$yind,
      data = d$dat,
      family = mgcv::gaulss(),
      varformula = ~ s(yindex.vec, bs = "ps", k = 6, m = c(2, 1)) +
        s(yindex.vec, by = z, bs = "ps", k = 6, m = c(2, 1)),
      bs.yindex = gaulss_bs,
      bs.int = gaulss_bs,
      sandwich = sandwich
    )
  }
  gaulss_env[[key]]
}

# long-format data with explicit curve and grid indices
long_format <- function(z, yind, Y = NULL) {
  long <- expand.grid(j = seq_along(yind), i = seq_along(z))
  long$t <- yind[long$j]
  long$z <- z[long$i]
  if (!is.null(Y)) long$y <- unclass(Y)[cbind(long$i, long$j)]
  long
}

direct_gaulss <- function() {
  if (is.null(gaulss_env$direct)) {
    d <- gaulss_data()
    gaulss_env$direct <- mgcv::gam(
      list(
        y ~ s(t, bs = "ps", k = 6, m = c(2, 1)) +
          s(t, by = z, bs = "ps", k = 6, m = c(2, 1)),
        ~ s(t, bs = "ps", k = 6, m = c(2, 1)) +
          s(t, by = z, bs = "ps", k = 6, m = c(2, 1))
      ),
      data = long_format(d$dat$z, d$yind, d$dat$Y),
      family = mgcv::gaulss(),
      method = "REML"
    )
  }
  gaulss_env$direct
}

# explicit loop from long format to curves x grid
to_curves <- function(x, long) {
  ret <- matrix(NA_real_, max(long$i), max(long$j))
  for (r in seq_len(nrow(long))) ret[long$i[r], long$j[r]] <- x[r]
  ret
}

test_that("predict.pffr returns both gaulss predictors like predict.gam", {
  skip_on_cran()
  d <- gaulss_data()
  m <- fit_gaulss()
  b <- direct_gaulss()
  z_new <- c(-1, 0.3, 2)

  for (new in c(FALSE, TRUE)) {
    long <- long_format(if (new) z_new else d$dat$z, d$yind)
    for (type in c("link", "response")) {
      args <- list(m, type = type, se.fit = TRUE)
      if (new) args$newdata <- data.frame(z = z_new)
      expect_no_warning(pr <- do.call(predict, args))
      ref <- predict(b, newdata = long, type = type, se.fit = TRUE)
      for (part in c("fit", "se.fit")) {
        expect_named(pr[[part]], c("mean", "scale"))
        for (lp in 1:2) {
          expect_equal(
            pr[[part]][[lp]],
            to_curves(ref[[part]][, lp], long),
            tolerance = 1e-4
          )
        }
      }
      expect_named(pr$crit, c("mean", "scale"))
      expect_equal(dim(pr$df$scale), dim(pr$fit$scale))
      expect_true(all(unlist(pr$crit) == qnorm(0.975)))

      args$se.fit <- FALSE
      expect_equal(do.call(predict, args), pr$fit)
    }
  }
})

test_that("gaulss response scale is mean and 1/sigma, as in fitted()", {
  skip_on_cran()
  m <- fit_gaulss()
  d <- gaulss_data()
  pr <- predict(m, type = "response")
  expect_equal(pr, fitted(m, which = "both"))
  # inverse of gaulss' default link log(sigma - 0.01)
  expect_equal(1 / pr$scale, exp(predict(m)$scale) + 0.01)
  # ... and 1 / scale recovers the true standard deviations
  expect_lt(max(abs(log(colMeans(1 / pr$scale) / d$sigma))), 0.35)
  expect_equal(
    residuals(m, type = "pearson"),
    unclass(d$dat$Y - pr$mean) * pr$scale,
    check.attributes = FALSE
  )
})

test_that("gaulss terms sum up to the linear predictors", {
  skip_on_cran()
  m <- fit_gaulss()
  b <- direct_gaulss()
  d <- gaulss_data()
  long <- long_format(d$dat$z, d$yind)

  pr <- predict(m, type = "terms", se.fit = TRUE)
  ref <- predict(b, newdata = long, type = "terms", se.fit = TRUE)
  expect_length(pr$fit, 4)
  for (k in seq_along(pr$fit)) {
    for (part in c("fit", "se.fit")) {
      expect_equal(
        unclass(pr[[part]][[k]]),
        to_curves(ref[[part]][, k], long),
        tolerance = 1e-3
      )
    }
  }

  is_scale <- grepl("^s\\.1", names(pr$fit))
  expect_equal(sum(is_scale), 2)
  icpt <- coef(m, raw = TRUE)[c("(Intercept)", "(Intercept).1")]
  add <- function(x) unclass(Reduce(`+`, x))
  link <- predict(m)
  expect_equal(add(pr$fit[!is_scale]) + icpt[[1]], link$mean)
  expect_equal(add(pr$fit[is_scale]) + icpt[[2]], link$scale)
})

test_that("gaulss predictions with CL2 sandwich use each predictor's block", {
  skip_on_cran()
  m <- suppressWarnings(fit_gaulss(sandwich = TRUE))
  z_new <- c(-1, 2)
  long <- long_format(z_new, gaulss_data()$yind)
  nd <- data.frame(z = z_new)
  pr <- predict(m, newdata = nd, se.fit = TRUE)
  X <- predict(m, newdata = nd, type = "lpmatrix", reformat = FALSE)
  V <- vcov(m)
  core <- refund:::pffr_influence(m)

  for (lp in 1:2) {
    Xj <- X
    Xj[, -attr(X, "lpi")[[lp]]] <- 0
    expect_equal(
      pr$se.fit[[lp]],
      to_curves(sqrt(diag(Xj %*% V %*% t(Xj))), long)
    )
    df <- refund:::pffr_influence_df(core, Xj)$df
    expect_equal(pr$df[[lp]], to_curves(df, long))
    expect_equal(pr$crit[[lp]], to_curves(qt(0.975, df), long))
  }

  # same numbers in long format
  raw <- predict(m, newdata = nd, se.fit = TRUE, reformat = FALSE)
  expect_equal(dim(raw$crit), dim(raw$fit))
  expect_equal(dim(raw$df), dim(raw$fit))
  expect_equal(to_curves(raw$df[, 2], long), pr$df$scale)
  expect_equal(to_curves(raw$crit[, 1], long), pr$crit$mean)
})

test_that("gaulss predictions are aligned with missing and sparse responses", {
  skip_on_cran()
  d <- gaulss_data()
  miss <- cbind(c(3, 3, 10), c(1, 7, 12))
  d$dat$Y[miss] <- NA
  m <- pffr(
    Y ~ z,
    yind = d$yind,
    data = d$dat,
    family = mgcv::gaulss(),
    bs.yindex = gaulss_bs,
    bs.int = gaulss_bs,
    sandwich = FALSE
  )
  at_data <- predict(m, type = "response")
  complete <- predict(m, newdata = d$dat["z"], type = "response")
  for (lp in c("mean", "scale")) {
    expect_equal(
      which(is.na(at_data[[lp]]), arr.ind = TRUE)[, 1:2],
      miss[order(miss[, 2]), ],
      check.attributes = FALSE
    )
    ok <- !is.na(at_data[[lp]])
    expect_equal(at_data[[lp]][ok], complete[[lp]][ok])
  }

  long <- long_format(d$dat$z, d$yind, d$dat$Y)
  long <- long[!is.na(long$y), ]
  ydata <- data.frame(.obs = long$i, .index = long$t, .value = long$y)
  ms <- pffr(
    Y ~ z,
    yind = d$yind,
    data = d$dat["z"],
    ydata = ydata,
    family = mgcv::gaulss(),
    bs.yindex = gaulss_bs,
    bs.int = gaulss_bs,
    sandwich = FALSE
  )
  pr <- predict(ms, type = "response", se.fit = TRUE)
  expect_named(pr$fit, c("mean", "scale"))
  expect_equal(
    pr$fit$scale[, c(".obs", ".index")],
    ydata[, 1:2],
    check.attributes = FALSE
  )
  for (lp in c("mean", "scale")) {
    expect_equal(
      pr$fit[[lp]]$.value,
      complete[[lp]][cbind(long$i, long$j)],
      tolerance = 1e-4
    )
  }
})

test_that("coef() labels gaulss terms and separates their linear predictors", {
  skip_on_cran()
  m <- fit_gaulss()
  suppressMessages({
    cf <- coef(m, seWithMean = TRUE)
    cf0 <- coef(m, seWithMean = FALSE)
  })
  expect_named(
    cf$smterms,
    c(
      "Intercept(yindex)",
      "z(yindex)",
      "log(SD)(yindex)",
      "log(SD): z(yindex)"
    )
  )
  expect_equal(
    rownames(cf$pterms),
    c("(Intercept)", "log(SD): (Intercept)")
  )
  expect_equal(rownames(summary(m)$p.table), rownames(cf$pterms))

  # estimates and standard errors as in mgcv (2 * se, see ?plot.pffr)
  pdf(NULL)
  on.exit(dev.off())
  p <- plot(m, seWithMean = TRUE, unconditional = TRUE)
  p0 <- plot(m, seWithMean = FALSE, unconditional = TRUE)
  for (k in seq_along(p)) {
    expect_equal(c(cf$smterms[[k]]$value), c(p[[k]]$fit))
    expect_equal(2 * cf$smterms[[k]]$se, c(p[[k]]$se), check.attributes = FALSE)
    expect_equal(2 * cf0$smterms[[k]]$se, c(p0[[k]]$se), check.attributes = FALSE)
  }
})

test_that("coefficient labels only depend on the linear predictor", {
  # a covariate of the mean predictor whose name ends in ".1"
  formula <- list(~x.1, ~z)
  attr(formula, "lpi") <- list(1:2, 3:4)
  mock <- list(
    coefficients = c("(Intercept)" = 0, x.1 = 0, "(Intercept).1" = 0, z.1 = 0),
    formula = formula,
    family = list(family = "gaulss", nlp = 2)
  )
  expect_equal(
    refund:::pffr_label_lp_coefs(mock, names(mock$coefficients)),
    c("(Intercept)", "x.1", "log(SD): (Intercept)", "log(SD): z")
  )
  attr(mock$formula, "lpi") <- NULL
  expect_equal(
    refund:::pffr_label_lp_coefs(mock, names(mock$coefficients)),
    names(mock$coefficients)
  )
})

test_that("pffr() rejects other families with several linear predictors", {
  d <- gaulss_data()
  for (fam in list(mgcv::gammals(), mgcv::twlss, "shash")) {
    expect_error(
      pffr(Y ~ z, yind = d$yind, data = d$dat, family = fam),
      "more than one linear predictor"
    )
  }
  expect_true(
    refund:::pffr_validate_dots(
      quote(pffr()),
      NA,
      list(family = mgcv::gaulss)
    )$gaulss
  )
})
