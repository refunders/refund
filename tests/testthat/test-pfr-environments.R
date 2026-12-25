# How pfr() and fgam() find the variables used in their formulas (issue #101).
# Models without functional terms are ordinary GAMs, so a direct mgcv fit is an
# independent reference for whether the right variables were used.

make_scalar_data <- function(n = 80) {
  set.seed(101)
  data <- data.frame(z = runif(n), u = rnorm(n), g = gl(2, n / 2))
  data$y <- data$u * sin(2 * pi * data$z) + 0.5 * (data$g == "2") + rnorm(n) / 5
  data$X <- matrix(rnorm(n * 15), n)
  data
}

fit_functions <- function() list(pfr = pfr, fgam = fgam)

# `formula` with `vars` as its environment; anything else is found via search()
with_env <- function(formula, vars = list()) {
  environment(formula) <- list2env(vars, parent = globalenv())
  formula
}

expect_same_fit <- function(fit, reference, label) {
  expect_equal(
    as.numeric(fitted(fit)),
    as.numeric(fitted(reference)),
    tolerance = 1e-6,
    label = label
  )
}

test_that("fitting leaves the formula and global environments unchanged", {
  dat <- make_scalar_data()
  for (fit_name in names(fit_functions())) {
    fit_fun <- fit_functions()[[fit_name]]
    formula <- with_env(
      y ~ lf(X, k = 5) + g + s(z, k = 5),
      list(z = "sentinel", other = 1)
    )
    before <- as.list(environment(formula), all.names = TRUE)
    global_before <- ls(globalenv(), all.names = TRUE)
    fit_fun(formula, data = dat)
    after <- as.list(environment(formula), all.names = TRUE)
    expect_identical(after[order(names(after))], before[order(names(before))])
    expect_identical(ls(globalenv(), all.names = TRUE), global_before)
  }
})

test_that("same-named variables next to the formula are not overwritten", {
  # direct calls with `data` visible from the formula: reproduces #101
  dat <- make_scalar_data()
  z <- "sentinel"
  pfr(y ~ lf(X, k = 5) + z, data = dat)
  expect_identical(z, "sentinel")
  fgam(y ~ lf(X, k = 5) + z, data = dat)
  expect_identical(z, "sentinel")
  expect_false(exists("g", envir = environment(), inherits = FALSE))
})

test_that("variables in `data` win over same-named global variables", {
  dat <- make_scalar_data()
  # same length, so using them by mistake would not raise an error
  decoys <- list(u = rep(1, 80), z = rev(dat$z), g = gl(2, 1, 80))
  skip_if(any(names(decoys) %in% ls(globalenv())))
  withr::defer(rm(list = names(decoys), envir = globalenv()))

  formulas <- list(
    numeric_by = y ~ s(z, k = 5, by = u),
    factor_by = y ~ s(z, k = 5, by = g),
    tensor_by = y ~ te(z, k = 5, by = u),
    named_parametric = y ~
      poly(x = z, degree = 2) + ifelse(z > 0.5, yes = u, no = 0)
  )
  for (fit_name in names(fit_functions())) {
    for (formula_name in names(formulas)) {
      # reset in every run: the old code overwrote them
      list2env(decoys, envir = globalenv())
      formula <- formulas[[formula_name]]
      environment(formula) <- globalenv()
      fit <- fit_functions()[[fit_name]](formula, data = dat, method = "REML")
      reference <- mgcv::gam(formula, data = dat, method = "REML")
      expect_same_fit(fit, reference, paste(fit_name, formula_name))
      expect_identical(mget(names(decoys), envir = globalenv()), decoys)
    }
  }
})

test_that("terms can use objects that are not covariates", {
  dat <- make_scalar_data()
  aux <- list(K = 6, cuts = c(-1, 0.3, 0.6, 2), thresh = 0.1)
  formulas <- list(
    basis_dim = y ~ s(z, k = K),
    breaks = y ~ cut(z, breaks = cuts),
    by_expression = y ~ s(z, k = 5, by = as.numeric(u > thresh)),
    parametric_expression = y ~ I(u > thresh)
  )
  for (fit_name in names(fit_functions())) {
    fit_fun <- fit_functions()[[fit_name]]
    for (formula_name in names(formulas)) {
      label <- paste(fit_name, formula_name)
      formula <- with_env(formulas[[formula_name]], aux)
      # gam() looks for some of these objects in the frame it is called from
      reference <- eval(
        quote(mgcv::gam(formula, data = dat, method = "REML")),
        aux,
        environment()
      )
      # found in the formula environment ...
      fit <- fit_fun(formula, data = dat, method = "REML")
      expect_same_fit(fit, reference, label)
      # ... or in `data`
      fit <- fit_fun(
        with_env(formula),
        data = c(as.list(dat), aux),
        method = "REML"
      )
      expect_same_fit(fit, reference, paste(label, "in data"))
    }
  }
})

test_that("smooths use the requested basis dimension", {
  dat <- make_scalar_data()
  formula <- with_env(y ~ lf(X, k = 5) + s(z, k = K), list(K = 6))
  for (fit_fun in fit_functions()) {
    fit <- fit_fun(formula, data = dat)
    expect_equal(fit$smooth[[2]]$bs.dim, 6)
  }
})

test_that("`data` can be omitted or an environment", {
  dat <- make_scalar_data()
  dat$.hidden <- dat$u
  formula <- y ~ s(z, k = 5, by = .hidden)
  reference <- mgcv::gam(formula, data = dat, method = "REML")
  for (fit_fun in fit_functions()) {
    fit <- fit_fun(with_env(formula, dat), method = "REML")
    expect_same_fit(fit, reference, "no data")
    data_env <- list2env(dat, parent = globalenv())
    fit <- fit_fun(with_env(formula), data = data_env, method = "REML")
    expect_same_fit(fit, reference, "environment")
    expect_setequal(ls(data_env, all.names = TRUE), names(dat))
  }
})

test_that("terms can use variables and functions next to the formula", {
  dat <- make_scalar_data()
  skip_if(any(c("local_u", "square") %in% ls(globalenv())))
  withr::defer(rm(list = c("local_u", "square"), envir = globalenv()))
  # same names, but not visible from the formula first
  list2env(
    list(local_u = rep(1, 80), square = identity),
    envir = globalenv()
  )
  local_u <- dat$u
  square <- function(x) x^2
  opts <- list(k = 4)
  thresh <- 0.1
  formulas <- list(
    named_covariate = y ~ s(z, k = 5, by = local_u),
    local_function = y ~ square(z),
    list_element = y ~ s(z, k = opts$k),
    local_threshold = y ~ I(u > thresh)
  )
  for (fit_name in names(fit_functions())) {
    for (formula_name in names(formulas)) {
      formula <- formulas[[formula_name]]
      reference <- mgcv::gam(formula, data = dat, method = "REML")
      fit <- fit_functions()[[fit_name]](formula, data = dat, method = "REML")
      expect_same_fit(fit, reference, paste(fit_name, formula_name))
    }
    # an argument without value that shares its name with a list element
    fit_without_k <- function(k) {
      fit_functions()[[fit_name]](y ~ s(z, k = opts$k), data = dat)
    }
    expect_length(fit_without_k()$coefficients, 4)
  }
})

test_that("weights, subset and offset are looked up in `data` first", {
  dat <- make_scalar_data()
  dat$w <- rep(1:2, 40)
  dat$only_in_data <- dat$w
  w <- rep(1, 80)
  z <- rev(dat$z)
  formula <- y ~ s(u, k = 5) + g
  gam_reml <- function(weights = NULL, subset = NULL, offset = NULL) {
    args <- list(weights = weights, subset = subset, offset = offset)
    do.call(mgcv::gam, c(list(formula, data = dat, method = "REML"), args))
  }
  for (fit_fun in fit_functions()) {
    fit <- fit_fun(formula, data = dat, method = "REML", weights = w)
    expect_same_fit(fit, gam_reml(weights = dat$w), "weights")
    fit <- fit_fun(formula, data = dat, method = "REML", weights = only_in_data)
    expect_same_fit(fit, gam_reml(weights = dat$w), "weights in data")
    fit <- fit_fun(formula, data = dat, method = "REML", subset = z > 0.5)
    expect_same_fit(fit, gam_reml(subset = dat$z > 0.5), "subset")
    fit <- fit_fun(formula, data = dat, method = "REML", offset = 2 * z)
    expect_same_fit(fit, gam_reml(offset = 2 * dat$z), "offset")
  }
})

test_that("gamm() and gamm4() find grouping variables in `data`", {
  dat <- make_scalar_data()
  dat$id <- gl(10, 8)
  dat$y <- dat$y + rnorm(10)[dat$id]
  dat$unused <- replace(dat$u, 1:5, NA)
  skip_if("id" %in% ls(globalenv()))
  withr::defer(rm("id", envir = globalenv()))
  assign("id", rev(dat$id)[c(5:80, 1:4)], envir = globalenv())
  formula <- y ~ s(z, k = 5) + g
  by_gamm <- mgcv::gamm(formula, random = list(id = ~1), data = dat)
  has_gamm4 <- requireNamespace("gamm4", quietly = TRUE)
  if (has_gamm4) {
    by_gamm4 <- gamm4::gamm4(formula, random = ~ (1 | id), data = dat)
  }
  for (fit_fun in fit_functions()) {
    # pfr() and fgam() don't know the arguments of gamm()
    fit <- suppressWarnings(fit_fun(
      formula,
      "gamm",
      data = dat,
      random = list(id = ~1),
      method = "ML"
    ))
    expect_same_fit(fit$gam, by_gamm$gam, "gamm")
    if (!has_gamm4) next
    # pfr() always passes `method`, which gamm4() ignores with a warning
    fit <- suppressWarnings(
      fit_fun(formula, "gamm4", data = dat, random = ~ (1 | id))
    )
    expect_same_fit(fit$gam, by_gamm4$gam, "gamm4")
  }
})

test_that("functions do not hide variables of the same name", {
  dat <- make_scalar_data()
  dat$te <- gl(8, 10)
  s <- seq(0, 2, length.out = 15)
  grid <- s
  for (fit_fun in fit_functions()) {
    fit <- fit_fun(
      y ~ lf(X, argvals = s, k = 5) + re(te) + s(z, k = 5),
      data = dat
    )
    dat$group <- dat$te
    reference <- fit_fun(
      y ~ lf(X, argvals = grid, k = 5) + re(group) + s(z, k = 5),
      data = dat
    )
    expect_same_fit(fit, reference, "variables called s and te")
  }
})

test_that("arguments of the fitter are passed on", {
  dat <- make_scalar_data()
  dat$b <- as.numeric(dat$y > 0)
  dat$start <- rep(c(TRUE, FALSE), c(1, 79))
  formula <- with_env(b ~ lf(X, k = 5) + z, dat)
  start <- rep(c(TRUE, FALSE), 40)
  no_mgcv <- b ~ s(z, k = 5)
  environment(no_mgcv) <- baseenv()
  unnamed <- pfr(formula, "gam", "REML", binomial())
  expect_equal(unnamed$family$family, "binomial")
  for (fit_fun in fit_functions()) {
    wrapper <- function(...) fit_fun(formula, ...)
    expect_equal(wrapper(family = binomial())$family$family, "binomial")
    # gam() calls bam() if discrete = TRUE, also if mgcv is not attached
    fit <- suppressWarnings(fit_fun(no_mgcv, data = dat, discrete = TRUE))
    expect_length(fitted(fit), 80)
    # pfr() and fgam() don't know the arguments of bam()
    suppressWarnings({
      fit <- fit_fun(formula, "bam", data = dat, rho = 0.5, AR.start = start)
      reference <- fit_fun(
        formula,
        "bam",
        data = dat,
        rho = 0.5,
        AR.start = dat$start
      )
    })
    expect_same_fit(fit, reference, "AR.start")
  }
})

test_that("the first of several columns with the same name is used", {
  dat <- make_scalar_data()
  duplicated_y <- cbind(dat, y = rev(dat$y))
  for (fit_fun in fit_functions()) {
    fit <- fit_fun(y ~ lf(X, k = 5) + z, data = duplicated_y)
    expect_equal(as.numeric(fit$model$y), dat$y)
  }
})

test_that("`data` and other arguments can be local to the calling function", {
  dat <- make_scalar_data()
  formula <- with_env(y ~ lf(X, k = 5) + s(z, k = 5, by = u))
  for (fit_fun in fit_functions()) {
    fit_locally <- function(formula) {
      local_data <- dat
      local_weights <- rep(1:2, 40)
      fit_fun(formula, data = local_data, weights = local_weights)
    }
    fit <- fit_locally(formula)
    expect_equal(unname(fit$prior.weights), rep(1:2, 40))
    expect_equal(as.numeric(fit$model$u), dat$u)
  }
})

test_that("`data` is evaluated only once", {
  dat <- make_scalar_data()
  dat$row <- seq_len(nrow(dat))
  for (fit_fun in fit_functions()) {
    n_evaluated <- 0
    resample <- function() {
      n_evaluated <<- n_evaluated + 1
      dat[sample(nrow(dat), replace = TRUE), ]
    }
    fit <- fit_fun(y ~ lf(X, k = 5) + row, data = resample())
    expect_equal(as.numeric(fit$model$y), dat$y[fit$model$row])
    expect_identical(n_evaluated, 1)
  }
})

test_that("predict() uses new values of `by` variables", {
  dat <- make_scalar_data()
  new <- dat[1:10, ]
  new$u <- new$u + 5
  formula <- with_env(y ~ s(z, k = 5, by = u))
  reference <- mgcv::gam(formula, data = dat, method = "REML")
  for (fit_fun in fit_functions()) {
    fit <- fit_fun(formula, data = dat, method = "REML")
    expect_equal(
      as.numeric(predict(fit, newdata = as.list(new[c("z", "u")]))),
      as.numeric(predict(reference, newdata = new)),
      tolerance = 1e-6
    )
  }
})

test_that("missing variables are reported", {
  dat <- make_scalar_data()
  for (fit_fun in fit_functions()) {
    expect_error(
      fit_fun(with_env(y ~ lf(X, k = 5) + not_there), data = dat),
      "'not_there' not found"
    )
    expect_error(
      fit_fun(with_env(y ~ lf(X, k = 5) + s(z, by = nobs_missing)), data = dat),
      "'nobs_missing' not found"
    )
    expect_error(
      # also the name of a local variable in pfr() and fgam()
      fit_fun(with_env(y ~ lf(X, k = 5) + s(z, by = responsename)), data = dat),
      "'responsename' not found"
    )
  }
})
