# Formula terms of pffr(): ti() terms (#51) and parametric terms with factors
# and interactions (#72), checked against direct mgcv fits of the long format.

long_format <- function(Y, yind, covariates) {
  n <- nrow(Y)
  long <- as.data.frame(lapply(covariates, \(x) x[rep(seq_len(n), each = ncol(Y))]))
  long$y <- as.vector(t(Y))
  long$tt <- rep(yind, times = n)
  long
}

test_that("ti() terms are expanded over the index of the response (#51)", {
  skip_on_cran()
  set.seed(5101)
  n <- 50
  nt <- 10
  t <- seq(0, 1, length.out = nt)
  a <- runif(n)
  b <- runif(n)
  Y <- outer(sin(2 * pi * a), t) +
    outer(b^2, 1 - t) +
    outer(a * b, cos(pi * t)) +
    matrix(rnorm(n * nt, sd = 0.2), n, nt)
  d <- data.frame(a = a, b = b)
  d$Y <- Y

  m <- suppressWarnings(pffr(
    Y ~ ti(a) + ti(b) + ti(a, b, k = c(4, 4)),
    yind = t,
    data = d,
    sandwich = FALSE
  ))

  long <- long_format(Y, t, list(a = a, b = b))
  # no constraint over tt: effects are centred over the covariates for every tt
  ref <- suppressWarnings(mgcv::gam(
    y ~
      s(tt, bs = "ps", k = 20, m = c(2, 1)) +
        ti(a, tt, mc = c(TRUE, FALSE), bs = c("tp", "ps"), k = c(8, 5),
          m = list(NA, c(2, 1))) +
        ti(b, tt, mc = c(TRUE, FALSE), bs = c("tp", "ps"), k = c(8, 5),
          m = list(NA, c(2, 1))) +
        ti(a, b, tt, mc = c(TRUE, TRUE, FALSE), bs = c("tp", "tp", "ps"),
          k = c(4, 4, 5), m = list(NA, NA, c(2, 1))),
    data = long,
    method = "REML"
  ))
  expect_equal(as.vector(t(fitted(m))), as.vector(fitted(ref)), tolerance = 1e-6)
  expect_equal(
    unname(m$pffr$label_map[c("ti(a)", "ti(b)", "ti(a, b, k = c(4, 4))")]),
    list("ti(a,yindex.vec)", "ti(b,yindex.vec)", "ti(a,b,yindex.vec)")
  )

  # the interaction contains no main effects: averaging the fitted surface
  # over the observed values of one covariate gives zero for every t
  sm <- m$smooth[["ti(a,b,yindex.vec)"]]
  grid <- expand.grid(a = a, b = 0.3, yindex.vec = t)
  f <- mgcv::PredictMat(sm, grid) %*% coef(m, raw = TRUE)[sm$first.para:sm$last.para]
  expect_lt(max(abs(tapply(f, grid$yindex.vec, mean))), 1e-8)

  nd <- data.frame(a = c(0.2, 0.7, 0.5), b = c(0.9, 0.1, 0.5))
  ref_pred <- predict(
    ref,
    long_format(matrix(0, 3, nt), t, list(a = nd$a, b = nd$b))
  )
  expect_equal(
    as.vector(t(predict(m, newdata = nd))),
    as.vector(ref_pred),
    tolerance = 1e-6
  )

  cf <- suppressMessages(coef(m))
  expect_equal(
    unname(vapply(cf$smterms, \(x) x$dim, numeric(1))),
    c(1, 2, 2, 3)
  )
  expect_s3_class(summary(m), "summary.pffr")

  # mc is given for the covariate margins only
  expect_error(
    pffr(Y ~ ti(a, b, mc = c(TRUE, TRUE, FALSE)), yind = t, data = d),
    "one entry per marginal"
  )
  m_mc <- suppressWarnings(pffr(
    Y ~ ti(a, b, k = c(4, 4), mc = c(TRUE, FALSE)),
    yind = t,
    data = d,
    sandwich = FALSE
  ))
  expect_match(
    paste(deparse(m_mc$formula), collapse = ""),
    "mc = c(TRUE, FALSE, FALSE)",
    fixed = TRUE
  )
})

sim_factor_data <- function(n = 40, nt = 10) {
  t <- seq(0, 1, length.out = nt)
  x <- rnorm(n)
  g <- factor(sample(rep(c("a", "b", "c"), length.out = n)))
  h <- factor(sample(rep(c("u", "v"), length.out = n)))
  Y <- 2 +
    outer(3 * as.numeric(g), rep(1, nt)) +
    outer(as.numeric(g), t^2) +
    outer(x * (g == "c"), t) +
    outer((g == "b") * (h == "v"), 2 * sin(pi * t)) +
    matrix(rnorm(n * nt, sd = 0.2), n, nt)
  d <- data.frame(x = x, g = g, h = h)
  d$Y <- Y
  list(data = d, t = t)
}

test_that("special terms are located when the formula has interactions (#72)", {
  p <- parse_pffr_model_formula(Y ~ g:h + s(a) + x * g + c(z))
  expect_equal(
    p$term_strings,
    c("s(a)", "x", "g", "c(z)", "g:h", "g:x")
  )
  expect_equal(p$where_specials$s, 1)
  expect_equal(p$where_specials$c, 4)
  expect_equal(p$where_specials$par, c(2, 3, 5, 6))
  expect_error(
    parse_pffr_model_formula(Y ~ g + g:s(a)),
    "Interactions involving"
  )
})

test_that("factor-by-factor interactions agree with the direct mgcv fit (#72)", {
  skip_on_cran()
  set.seed(7201)
  sim <- sim_factor_data()
  d <- sim$data
  t <- sim$t
  nt <- length(t)

  m <- suppressWarnings(pffr(Y ~ g * h, yind = t, data = d, sandwich = FALSE))

  # reference: treatment-coded dummies written out by hand
  dummies <- function(g, h) {
    list(
      gb = as.numeric(g == "b"),
      gc = as.numeric(g == "c"),
      hv = as.numeric(h == "v"),
      gbhv = as.numeric(g == "b" & h == "v"),
      gchv = as.numeric(g == "c" & h == "v")
    )
  }
  long <- long_format(d$Y, t, dummies(d$g, d$h))
  vc <- function(by) {
    sprintf("s(tt, by = %s, bs = 'ps', k = 5, m = c(2, 1))", by)
  }
  ref_formula <- as.formula(paste(
    "y ~ s(tt, bs = 'ps', k = 20, m = c(2, 1)) +",
    paste(vc(c("gb", "gc", "hv", "gbhv", "gchv")), collapse = " + ")
  ))
  ref <- suppressWarnings(mgcv::gam(ref_formula, data = long, method = "REML"))

  expect_equal(as.vector(t(fitted(m))), as.vector(fitted(ref)), tolerance = 1e-6)
  expect_equal(m$rank, length(m$coefficients))
  expect_equal(
    m$pffr$label_map[c("g", "h", "g:h")],
    list(
      g = c("s(yindex.vec):gb", "s(yindex.vec):gc"),
      h = "s(yindex.vec):hv",
      `g:h` = c("s(yindex.vec):gb.hv", "s(yindex.vec):gc.hv")
    )
  )
  expect_setequal(
    unname(m$pffr$short_labels),
    c(
      "Intercept(yindex)", "gb(yindex)", "gc(yindex)", "hv(yindex)",
      "gb:hv(yindex)", "gc:hv(yindex)"
    )
  )

  # coefficient functions: same parameterisation as the reference
  cf <- suppressMessages(coef(m, n1 = nt))
  expect_named(
    cf$smterms,
    c(
      "Intercept(yindex)", "gb(yindex)", "gc(yindex)", "hv(yindex)",
      "gb:hv(yindex)", "gc:hv(yindex)"
    )
  )
  sm_ref <- ref$smooth[[5]]
  expect_equal(sm_ref$label, "s(tt):gbhv")
  beta_ref <- mgcv::PredictMat(sm_ref, data.frame(tt = t, gbhv = 1)) %*%
    coef(ref)[sm_ref$first.para:sm_ref$last.para]
  expect_equal(
    as.vector(cf$smterms[["gb:hv(yindex)"]]$value),
    as.vector(beta_ref),
    tolerance = 1e-5
  )
  # ... which recovers the true interaction 2 sin(pi t)
  expect_lt(max(abs(beta_ref - 2 * sin(pi * t))), 0.5)
  expect_equal(unname(rownames(summary(m)$s.table)), names(cf$smterms))

  # predictions for new data, factors given as factor or character
  nd <- expand.grid(g = c("c", "a", "b"), h = c("v", "u"))
  ref_pred <- predict(ref, long_format(matrix(0, 6, nt), t, dummies(nd$g, nd$h)))
  expect_equal(
    as.vector(t(predict(m, newdata = nd))),
    as.vector(ref_pred),
    tolerance = 1e-6
  )
  nd_chr <- data.frame(
    g = as.character(nd$g),
    h = as.character(nd$h),
    stringsAsFactors = FALSE
  )
  expect_equal(predict(m, newdata = nd_chr), predict(m, newdata = nd))
  expect_error(
    predict(m, newdata = data.frame(g = "z", h = "u")),
    "new level"
  )
  expect_error(
    predict(m, newdata = data.frame(g = "a")),
    "missing covariate"
  )
})

test_that("factor effects reduce to the cell means of lm() for constant coefficients (#72)", {
  skip_on_cran()
  set.seed(7202)
  sim <- sim_factor_data()
  d <- sim$data
  t <- sim$t

  # First-order difference penalties with very large smoothing parameters
  # force all coefficient functions to be constant over t, so that the fit
  # must reproduce the least squares fit of the corresponding linear model.
  fit_const <- function(formula, n_smooth) {
    suppressWarnings(pffr(
      formula,
      yind = t,
      data = d,
      sandwich = FALSE,
      sp = rep(1e10, n_smooth)
    ))
  }
  long <- long_format(d$Y, t, list(x = d$x, g = d$g, h = d$h))
  lm_fitted <- function(formula) {
    matrix(fitted(lm(formula, data = long)), nrow(d), length(t), byrow = TRUE)
  }

  expect_equal(
    fitted(fit_const(Y ~ g, 3)),
    lm_fitted(y ~ g),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
  expect_equal(
    fitted(fit_const(Y ~ g + h, 4)),
    lm_fitted(y ~ g + h),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
  expect_equal(
    fitted(fit_const(Y ~ g * h, 6)),
    lm_fitted(y ~ g * h),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
  expect_equal(
    fitted(fit_const(Y ~ x * g, 6)),
    lm_fitted(y ~ x * g),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
  expect_equal(
    fitted(fit_const(Y ~ 0 + g + x:g, 6)),
    lm_fitted(y ~ 0 + g + x:g),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
})

test_that("numeric-by-factor interactions and contrasts are handled (#72)", {
  skip_on_cran()
  set.seed(7203)
  sim <- sim_factor_data()
  d <- sim$data
  t <- sim$t
  nt <- length(t)

  m <- suppressWarnings(pffr(Y ~ x * g, yind = t, data = d, sandwich = FALSE))
  X <- model.matrix(~ x * g, d)[, -1]
  colnames(X) <- c("x", "gb", "gc", "xgb", "xgc")
  long <- long_format(d$Y, t, as.data.frame(X))
  ref <- suppressWarnings(mgcv::gam(
    y ~
      s(tt, bs = "ps", k = 20, m = c(2, 1)) +
        s(tt, by = x, bs = "ps", k = 5, m = c(2, 1)) +
        s(tt, by = gb, bs = "ps", k = 5, m = c(2, 1)) +
        s(tt, by = gc, bs = "ps", k = 5, m = c(2, 1)) +
        s(tt, by = xgb, bs = "ps", k = 5, m = c(2, 1)) +
        s(tt, by = xgc, bs = "ps", k = 5, m = c(2, 1)),
    data = long,
    method = "REML"
  ))
  expect_equal(as.vector(t(fitted(m))), as.vector(fitted(ref)), tolerance = 1e-6)
  expect_equal(m$rank, length(m$coefficients))
  expect_equal(
    unname(m$pffr$short_labels[m$pffr$label_map[["x:g"]]]),
    c("x:gb(yindex)", "x:gc(yindex)")
  )
  rows <- c(5, 1, 17)
  expect_equal(
    predict(m, newdata = d[rows, c("x", "g")]),
    fitted(m)[rows, ],
    tolerance = 1e-8,
    ignore_attr = TRUE
  )

  # sum-to-zero contrasts set on the factor are used in the fit and in
  # predictions for new data; the model space, hence the fit for very large
  # smoothing parameters, is that of the treatment coding
  d_sum <- d
  contrasts(d_sum$g) <- contr.sum(3)
  m_sum <- suppressWarnings(pffr(
    Y ~ g + x,
    yind = t,
    data = d_sum,
    sandwich = FALSE,
    sp = rep(1e10, 4)
  ))
  expect_equal(m_sum$pffr$par_design$columns, c("g1", "g2", "x"))
  expect_equal(
    unname(m_sum$model$g1[seq(1, by = nt, length.out = nrow(d))]),
    unname(model.matrix(~g, d_sum)[, "g1"])
  )
  long_sum <- long_format(d$Y, t, list(x = d$x, g = d$g))
  expect_equal(
    as.vector(t(fitted(m_sum))),
    unname(fitted(lm(y ~ g + x, data = long_sum))),
    tolerance = 1e-5
  )
  nd <- data.frame(g = c("c", "a"), x = c(0.3, -1))
  expect_equal(
    predict(m_sum, newdata = nd)[, 1],
    unname(predict(lm(y ~ g + x, data = long_sum), nd)),
    tolerance = 1e-5
  )
})

test_that("by-variables of parametric terms are identifiable and do not clash (#72)", {
  n <- 12
  env <- list2env(list(
    g = factor(rep(c("a", "b", "c"), 4)),
    h = factor(rep(c("u", "v", "v", "u", "u", "u"), 2)),
    gb = seq_len(n) / n,
    x = rep(c(-1, 1), 6)
  ))
  # the cell (c, v) is empty: its interaction dummy is not identifiable
  expect_warning(
    res <- pffr_build_par_design(
      c("g", "h", "g:h"),
      has_intercept = TRUE,
      formula_env = env,
      frml_env = globalenv(),
      yind_vec_name = "t.vec",
      bs_yindex = list(bs = "ps", k = 5)
    ),
    "not identifiable.*gc:hv"
  )
  design <- res$design
  expect_equal(design$columns, c("gb", "gc", "hv", "gb:hv"))
  # `gb` is another variable of the model and must not be overwritten
  expect_equal(design$by_names, c("gb.", "gc", "hv", "gb.hv"))
  expect_equal(env$gb, seq_len(n) / n)
  expect_equal(env$gb., as.numeric(env$g == "b"))
  expect_equal(design$term, c(1, 1, 2, 3))
  expect_equal(
    res$term_strings[3],
    "s(t.vec, by = gb.hv, bs = \"ps\", k = 5)"
  )
  new <- pffr_par_design_columns(
    design,
    data.frame(g = c("b", "c"), h = c("v", "u"))
  )
  expect_equal(
    new,
    list(gb. = c(1, 0), gc = c(0, 1), hv = c(1, 0), gb.hv = c(1, 0))
  )

  # plain numeric covariates keep their name
  res_num <- pffr_build_par_design(
    "x",
    has_intercept = TRUE,
    formula_env = env,
    frml_env = globalenv(),
    yind_vec_name = "t.vec",
    bs_yindex = list(bs = "ps", k = 5)
  )
  expect_equal(res_num$design$by_names, "x")
  expect_equal(res_num$term_strings, "s(t.vec, by = x, bs = \"ps\", k = 5)")
})

test_that("dummies and covariates with the same name are kept apart (#72)", {
  skip_on_cran()
  set.seed(7204)
  n <- 40
  nt <- 10
  t <- seq(0, 1, length.out = nt)
  d <- data.frame(trt = factor(rep(1:2, n / 2)), trt2 = runif(n))
  d$Y <- outer(as.numeric(d$trt), t) +
    outer(d$trt2, 3 * cos(3 * t)) +
    matrix(rnorm(n * nt, sd = 0.1), n, nt)
  m <- suppressWarnings(pffr(
    Y ~ trt + trt2,
    yind = t,
    data = d,
    sandwich = FALSE
  ))
  long <- long_format(
    d$Y,
    t,
    list(d2 = as.numeric(d$trt == 2), trt2 = d$trt2)
  )
  ref <- suppressWarnings(mgcv::gam(
    y ~
      s(tt, bs = "ps", k = 20, m = c(2, 1)) +
        s(tt, by = d2, bs = "ps", k = 5, m = c(2, 1)) +
        s(tt, by = trt2, bs = "ps", k = 5, m = c(2, 1)),
    data = long,
    method = "REML"
  ))
  expect_equal(as.vector(t(fitted(m))), as.vector(fitted(ref)), tolerance = 1e-6)
  expect_equal(predict(m, newdata = d), fitted(m), ignore_attr = TRUE)
  nd <- data.frame(trt = factor(c(2, 1, 2)), trt2 = c(0.1, 0.9, 0.4))
  nd_long <- long_format(
    matrix(0, 3, nt),
    t,
    list(d2 = as.numeric(nd$trt == 2), trt2 = nd$trt2)
  )
  expect_equal(
    as.vector(t(predict(m, newdata = nd))),
    as.vector(predict(ref, nd_long)),
    tolerance = 1e-6
  )

  labels <- c("Intercept(yindex)", "trt2 [trt](yindex)", "trt2(yindex)")
  cf <- suppressMessages(coef(m, n1 = nt))
  expect_named(cf$smterms, labels)
  expect_equal(unname(rownames(summary(m)$s.table)), labels)
  # the labels belong to the right coefficient functions
  expect_gt(min(cf$smterms[["trt2 [trt](yindex)"]]$value), -0.5)
  expect_lt(min(cf$smterms[["trt2(yindex)"]]$value), -2)
})

test_that("varying coefficients are centred if c() terms contain their constant part (#72)", {
  skip_on_cran()
  set.seed(7205)
  sim <- sim_factor_data()
  d <- sim$data
  t <- sim$t
  fit <- function(formula) {
    m <- suppressWarnings(pffr(formula, yind = t, data = d, sandwich = FALSE))
    expect_equal(m$rank, length(m$coefficients))
    expect_equal(predict(m, newdata = d), fitted(m), ignore_attr = TRUE)
    m
  }
  pterms <- function(m) suppressMessages(coef(m, n1 = 5))$pterms
  expect_same_fit <- function(m1, m2) {
    expect_equal(fitted(m1), fitted(m2), tolerance = 1e-5)
  }

  # the old way to specify factor effects: level means and centred curves
  long <- long_format(d$Y, t, list(g = d$g))
  ref <- suppressWarnings(mgcv::gam(
    y ~ 0 + g + s(tt, by = g, bs = "ps", k = 5, m = c(2, 1)),
    data = long,
    method = "REML"
  ))
  m_old <- fit(Y ~ -1 + c(g) + g)
  expect_equal(
    as.vector(t(fitted(m_old))),
    as.vector(fitted(ref)),
    tolerance = 1e-5
  )
  p <- pterms(m_old)
  expect_equal(p[, "value"], coef(ref)[1:3], tolerance = 1e-5)
  expect_equal(
    unname(p[, "se"]),
    unname(sqrt(diag(vcov(ref)))[1:3]),
    tolerance = 1e-4
  )
  level_means <- c(tapply(rowMeans(d$Y), d$g, mean))
  expect_equal(unname(p[, "value"]), unname(level_means), tolerance = 1e-5)
  expect_same_fit(m_old, fit(Y ~ 0 + g))

  # with an intercept: differences of level means
  m_int <- fit(Y ~ c(g) + g)
  expect_same_fit(m_int, fit(Y ~ g))
  expect_equal(
    unname(pterms(m_int)[, "value"]),
    unname(c(level_means[1], level_means[-1] - level_means[1])),
    tolerance = 1e-5
  )

  # numeric covariates
  m_x <- fit(Y ~ c(x) + x)
  expect_same_fit(m_x, fit(Y ~ x))
  expect_equal(
    unname(pterms(m_x)[, "value"]),
    unname(coef(lm(rowMeans(d$Y) ~ d$x))),
    tolerance = 1e-5
  )

  # not all level curves can be centred: identifiable, but with a warning
  m0 <- fit(Y ~ 0 + g)
  w <- testthat::capture_warnings(
    m1 <- pffr(Y ~ 0 + c(1) + g, yind = t, data = d, sandwich = FALSE)
  )
  expect_match(w, "functions of gc are centred", all = FALSE)
  expect_equal(m1$rank, length(m1$coefficients))
  expect_same_fit(m1, m0)

  # nothing to centre
  expect_false(any(fit(Y ~ c(x) + g)$pffr$par_design$centred))
  expect_error(
    pffr(Y ~ c(g) + g, yind = t, data = d, algorithm = "gamm4"),
    "Remove the c\\(\\) terms"
  )
})

test_that("varying coefficients are centred if smooth c() terms contain their constant part (#155)", {
  skip_on_cran()
  set.seed(155)
  n <- 40
  t <- seq(0, 1, length.out = 25)
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = gl(2, n / 2))
  d$Y <- I(
    outer(d$x, 1 + sin(2 * pi * t)) +
      d$x^2 +
      matrix(rnorm(n * 25, sd = 0.3), n)
  )
  fit <- function(formula) {
    pffr(formula, yind = t, data = d, sandwich = FALSE)
  }
  centred <- function(m) m$pffr$par_design$centred
  # rank deficiency of the design, i.e. ignoring the penalties
  deficiency <- function(m) {
    X <- predict(m, type = "lpmatrix", reformat = FALSE)
    ncol(X) - qr(X, tol = 1e-9)$rank
  }

  m <- fit(Y ~ c(s(x)) + x)
  expect_true(centred(m))
  expect_equal(deficiency(m), 0)
  expect_equal(predict(m, newdata = d), fitted(m), ignore_attr = TRUE)
  # without centring: same fit (up to the smoothing parameters), but confounded
  long <- long_format(d$Y, t, list(x = d$x))
  ref <- mgcv::gam(
    y ~ s(tt, bs = "ps", k = 20, m = c(2, 1)) +
      s(x) +
      s(tt, by = x, bs = "ps", k = 5, m = c(2, 1)),
    data = long,
    method = "REML"
  )
  expect_equal(deficiency(ref), 1)
  expect_equal(as.vector(t(fitted(m))), as.vector(fitted(ref)), tolerance = 1e-3)
  # the linear effect averaged over t is in c(s(x)). It is estimated precisely.
  cf <- suppressMessages(coef(m, n1 = 25))$smterms
  beta <- cf[[3]]$coef
  expect_lt(abs(mean(beta$value)), 1e-8)
  expect_lt(max(abs(beta$value - sin(2 * pi * t))), 0.2)
  f <- cf[[2]]$coef
  expect_equal(
    unname(coef(lm(value ~ x + I(x^2), f))[2:3]),
    c(1, 1),
    tolerance = 0.1
  )
  expect_lt(max(beta$se), 0.1)

  # other smooths with an unpenalized linear function
  for (f in c(
    Y ~ c(s(x, by = g)) + x,
    Y ~ c(te(x, z, k = 4)) + x,
    Y ~ c(s(x, k = 4, fx = TRUE)) + x,
    Y ~ c(s(x, by = z)) + z
  )) {
    m <- fit(f)
    expect_true(centred(m))
    expect_equal(deficiency(m), 0)
  }

  # not confounded: no linear function of x in the smooth, or a penalized one
  for (f in c(
    Y ~ c(s(z)) + x,
    Y ~ c(ti(x, z, k = 4)) + x,
    Y ~ c(s(x, bs = "ts")) + x,
    Y ~ 0 + c(s(x)) + x
  )) {
    expect_false(centred(fit(f)))
  }
})

test_that("factor levels without data are dropped (#72)", {
  skip_on_cran()
  set.seed(7206)
  sim <- sim_factor_data()
  d <- sim$data
  fit <- function(data) {
    suppressWarnings(pffr(Y ~ g, yind = sim$t, data = data, sandwich = FALSE))
  }
  m <- fit(d)
  nd <- data.frame(g = c("b", "a"))
  # unused reference level, unused last level
  for (lvls in list(c("z", "a", "b", "c"), c("a", "b", "c", "z"))) {
    d_z <- d
    d_z$g <- factor(d$g, levels = lvls)
    m_z <- fit(d_z)
    expect_equal(m_z$pffr$par_design$columns, c("gb", "gc"))
    expect_equal(fitted(m_z), fitted(m))
    expect_equal(predict(m_z, newdata = nd), predict(m, newdata = nd))
    expect_error(
      predict(m_z, newdata = data.frame(g = factor("z", levels = lvls))),
      "new level"
    )
  }

  # levels that occur only for curves without observations have no data either
  for (as_g in list(as.factor, as.character)) {
    d_na <- d
    d_na$g <- as_g(d_na$g)
    d_na$Y[d$g == "a", ] <- NA
    m_na <- fit(d_na)
    expect_equal(m_na$pffr$par_design$columns, "gc")
    expect_equal(m_na$rank, length(m_na$coefficients))
    expect_error(predict(m_na, newdata = nd), "new level")
  }
})

test_that("offset() terms in the formula are used (#72)", {
  skip_on_cran()
  set.seed(7207)
  n <- 40
  nt <- 10
  t <- seq(0, 1, length.out = nt)
  d <- data.frame(x = rnorm(n), expo = exp(rnorm(n)))
  d$W <- matrix(rnorm(n * nt), n, nt)
  d$Y <- matrix(
    rpois(n * nt, d$expo * exp(1 + 0.3 * outer(d$x, t) + 0.5 * d$W)),
    n,
    nt
  )
  m <- suppressWarnings(pffr(
    Y ~ x + offset(log(expo)) + offset(0.5 * W),
    yind = t,
    data = d,
    family = poisson(),
    sandwich = FALSE
  ))
  long <- long_format(d$Y, t, list(x = d$x, expo = d$expo))
  long$W <- as.vector(t(d$W))
  ref <- suppressWarnings(mgcv::gam(
    y ~
      s(tt, bs = "ps", k = 20, m = c(2, 1)) +
        s(tt, by = x, bs = "ps", k = 5, m = c(2, 1)) +
        offset(log(expo) + 0.5 * W),
    data = long,
    family = poisson(),
    method = "REML"
  ))
  expect_equal(as.vector(t(fitted(m))), as.vector(fitted(ref)), tolerance = 1e-6)
  rows <- c(7, 3)
  expect_equal(
    as.vector(t(predict(m, newdata = d[rows, c("W", "x", "expo")]))),
    as.vector(predict(ref, long[c(61:70, 21:30), ])),
    tolerance = 1e-6
  )
  expect_equal(
    as.vector(predict(m, newdata = d[7, c("x", "expo", "W")])),
    as.vector(predict(ref, long[61:70, ])),
    tolerance = 1e-6
  )
  expect_error(
    predict(m, newdata = d[rows, c("x", "W")]),
    "missing offset variable: expo"
  )

  # same as the `offset` argument
  m_arg <- suppressWarnings(pffr(
    Y ~ x,
    yind = t,
    data = d,
    family = poisson(),
    sandwich = FALSE,
    offset = log(d$expo) + 0.5 * d$W
  ))
  expect_equal(fitted(m), fitted(m_arg), tolerance = 1e-6)
})

test_that("bootstrap samples without a rare factor level are failed replicates (#72)", {
  skip_on_cran()
  set.seed(7208)
  sim <- sim_factor_data(n = 21, nt = 8)
  d <- sim$data
  # the reference level is observed for one curve only
  d$g <- factor(c("a", rep(c("b", "c"), 10)))
  m <- suppressWarnings(pffr(Y ~ g, yind = sim$t, data = d, sandwich = FALSE))
  B <- 8
  set.seed(1)
  indices <- boot::boot(seq_len(21), \(x, i) i, R = B)$t
  n_without_a <- sum(rowSums(indices == 1) == 0)
  expect_true(n_without_a > 0 && n_without_a < B)
  set.seed(1)
  w <- testthat::capture_warnings(
    b <- pffr_coefboot(m, B = B, n1 = 5, showProgress = FALSE)
  )
  expect_match(w, "bootstrap replicates failed", all = FALSE)
  expect_equal(b$ci_meta$n_failed, n_without_a)
})
