# The truth returned by pffr_simulate() has to be the version of the effects
# that pffr() identifies (#71).

sum_terms <- function(truth) Reduce(`+`, truth$etaTerms)
max_abs <- function(x) max(abs(x))

# estimated terms incl. constant in the functional intercept, on the data grid
fitted_terms <- function(m, d) {
  p <- lapply(predict(m, newdata = d, type = "terms"), as.matrix)
  pt <- coef(m, se = FALSE)$pterms
  int <- grep("^s\\([^:]*\\)$", names(p))[1]
  if ("(Intercept)" %in% rownames(pt)) {
    p[[int]] <- p[[int]] + pt["(Intercept)", "value"]
  }
  p
}

test_that("smooth truths are centred at each t, remainders are in the intercept", {
  te_fun <- function(x1, x2, t) outer(x1 + x2^2, 1 + t)
  forms <- list(
    list(Y ~ s(z), "beta"),
    list(Y ~ s(z), "dnorm"),
    list(Y ~ s(z), "sine"),
    list(Y ~ s(z), "cosine"),
    list(Y ~ s(z), "polynomial"),
    list(Y ~ s(z), "step"),
    list(Y ~ s(z), "random"),
    list(Y ~ s(z), 2),
    list(Y ~ te(z, z2), "sine"),
    list(Y ~ te(z, z2), "beta"),
    list(Y ~ t2(z, z2), te_fun),
    list(Y ~ ti(z), "sine"),
    list(Y ~ c(te(z, z2)), "gaussian_2d"),
    list(Y ~ c(s(z)), "linear"),
    list(Y ~ c(s(z)), function(x) x^2 + 1)
  )
  for (f in forms) {
    label <- attr(terms(f[[1]]), "term.labels")
    d <- pffr_simulate(
      f[[1]],
      n = 30,
      nygrid = 15,
      seed = 1,
      effects = setNames(list(f[[2]]), label)
    )
    truth <- attr(d, "truth")
    info <- paste(label, if (is.function(f[[2]])) "function" else f[[2]])
    effect <- truth$etaTerms[[label]]
    expect_lt(max_abs(colMeans(effect)), 1e-10, label = info)
    expect_equal(sum_terms(truth), truth$eta, info = info)
    # beta evaluated at the data gives the effect
    beta <- truth$beta[[label]]
    if (is.function(beta)) {
      x <- lapply(intersect(c("z", "z2"), names(d)), \(v) as.numeric(d[[v]]))
      if (!grepl("^c\\(", label)) x <- c(x, list(attr(d, "yindex")))
      expect_equal(
        matrix(do.call(beta, x), 30, 15),
        effect,
        info = info,
        check.attributes = FALSE
      )
    } else {
      expect_equal(max_abs(beta), 0, info = info)
    }
    expect_equal(
      truth$etaTerms$intercept,
      matrix(truth$beta$intercept, 30, 15, byrow = TRUE),
      info = info
    )
  }
})

test_that("ti() truths satisfy the constraints on both margins", {
  t <- seq(0, 1, length.out = 11)
  f12 <- function(x1, x2, t) outer(x1 + x2^2 + x1 * x2 + 1, 1 + t)
  d <- pffr_simulate(
    Y ~ ti(x1) + ti(x2) + ti(x1, x2),
    n = 25,
    nygrid = 11,
    seed = 1,
    effects = list(x1 = "sine", x2 = "cosine", "ti(x1, x2)" = f12)
  )
  truth <- attr(d, "truth")
  x1 <- as.numeric(d$x1)
  x2 <- as.numeric(d$x2)
  expect_equal(sum_terms(truth), truth$eta)
  # closed form of the ANOVA decomposition; x1, x2 have mean 0
  expect_equal(mean(x1), 0)
  expect_equal(
    truth$etaTerms[["ti(x1, x2)"]],
    outer(x1 * x2, 1 + t),
    check.attributes = FALSE
  )
  expect_equal(
    truth$etaTerms[["ti(x1)"]],
    center_smooth_effect(outer(cos(x1), t - 0.5) + outer(x1, 1 + t)),
    check.attributes = FALSE
  )
  expect_equal(
    truth$etaTerms[["ti(x2)"]],
    center_smooth_effect(
      outer(sin(x2), cos(2 * pi * t)) + outer(x2^2, 1 + t)
    ),
    check.attributes = FALSE
  )
  expect_equal(
    truth$beta[["ti(x1, x2)"]](x1, x2, t),
    truth$etaTerms[["ti(x1, x2)"]]
  )
  expect_equal(truth$beta[["ti(x1)"]](x1, t), truth$etaTerms[["ti(x1)"]])
  # interaction with main effects that are not in the model
  expect_warning(
    pffr_simulate(Y ~ ti(x1, x2), n = 20, nygrid = 10, seed = 1),
    "main effects of x1 and x2"
  )
})

test_that("factor truths are the coefficients of the model matrix", {
  g <- factor(rep(1:3, 8), labels = c("a", "b", "c"))
  t <- seq(0, 1, length.out = 12)
  sim <- function(f, g) {
    d <- pffr_simulate(f, data = list(g = g), n = 24, nygrid = 12, seed = 1)
    truth <- attr(d, "truth")
    expect_equal(sum_terms(truth), truth$eta)
    truth
  }
  check <- function(truth, X) {
    expect_equal(rownames(truth$beta$g), colnames(X))
    expect_equal(truth$etaTerms$g, X %*% truth$beta$g, check.attributes = FALSE)
  }
  truth <- sim(Y ~ g, g)
  check(truth, model.matrix(~g)[, -1])
  expect_equal(truth$etaTerms$g[g == "a", ], matrix(0, 8, 12))
  # intercept is the curve of the reference level
  expect_equal(truth$beta$intercept, truth$eta[1, ])

  g_sum <- g
  contrasts(g_sum) <- "contr.sum"
  truth_sum <- sim(Y ~ g, g_sum)
  check(truth_sum, model.matrix(~g_sum)[, -1] |> `colnames<-`(c("g1", "g2")))
  expect_equal(truth_sum$beta$intercept, colMeans(truth_sum$eta))
  expect_equal(truth_sum$eta, truth$eta)

  truth0 <- sim(Y ~ 0 + g + c(te(x1, x2)), g)
  check(truth0, model.matrix(~ 0 + g))
  expect_lt(max_abs(colMeans(truth0$etaTerms[["c(te(x1, x2))"]])), 1e-10)
})

test_that("constant linear truths vanish at x = 0", {
  sim <- function(f, ...) {
    d <- pffr_simulate(f, n = 20, nygrid = 10, seed = 1, effects = list(...))
    truth <- attr(d, "truth")
    expect_equal(sum_terms(truth), truth$eta)
    c(truth, list(d = d))
  }
  # numbers are slopes, as for varying coefficients (#155)
  truth <- sim(Y ~ c(x), x = 3)
  expect_equal(
    truth$etaTerms[["c(x)"]][, 1],
    3 * as.numeric(truth$d$x),
    check.attributes = FALSE
  )
  expect_equal(truth$beta[["c(x)"]], 3)
  expect_equal(
    truth$beta$intercept,
    intercept_presets$beta(seq(0, 1, length.out = 10))
  )
  truth <- sim(Y ~ c(x) + x, "c(x)" = 3)
  expect_equal(truth$beta[["c(x)"]], 3)
  expect_equal(
    truth$etaTerms[["c(x)"]][, 1],
    3 * as.numeric(truth$d$x),
    check.attributes = FALSE
  )
  # x is centred for the varying coefficient after evaluating c(x)
  truth <- sim(Y ~ c(x) + x, "c(x)" = "linear")
  expect_equal(
    truth$etaTerms[["c(x)"]][, 1],
    2 * as.numeric(truth$d$x),
    check.attributes = FALSE
  )
  # defaults for c()-terms
  expect_equal(sim(Y ~ c(x))$beta[["c(x)"]](1), 2)
})

test_that("constant effects of factors use the codes of the levels (#155)", {
  g <- gl(3, 8)
  for (effect in list("linear", 2)) {
    d <- pffr_simulate(
      Y ~ c(g),
      data = list(g = g),
      n = 24,
      nygrid = 10,
      effects = list(g = effect)
    )
    expect_equal(
      attr(d, "truth")$etaTerms[["c(g)"]][, 1],
      2 * (as.numeric(g) - 1),
      check.attributes = FALSE
    )
  }
})

test_that("all covariates of s() terms are simulated (#155)", {
  f <- function(x1, x2, t) outer(x1 + x2^2, 1 + t)
  for (formula in list(Y ~ s(x1, x2), Y ~ s(x1, x2, k = K))) {
    label <- attr(terms(formula), "term.labels")
    d <- pffr_simulate(
      formula,
      n = 20,
      nygrid = 10,
      effects = setNames(list(f), label)
    )
    expect_named(d, c("x1", "x2", "Y"))
    effect <- f(as.numeric(d$x1), as.numeric(d$x2), attr(d, "yindex"))
    expect_equal(attr(d, "truth")$etaTerms[[label]], center_smooth_effect(effect))
  }
})

test_that("terms that cannot be simulated give an error (#155)", {
  for (formula in c(
    Y ~ x1:x2,
    Y ~ x1 * x2,
    Y ~ c(x1:x2),
    Y ~ log(x1),
    Y ~ 0 + c(1),
    Y ~ c(x1, x2),
    Y ~ s(x1, by = x2),
    Y ~ x1 + offset(x2)
  )) {
    expect_error(pffr_simulate(formula, n = 10), "does not support")
  }
})

test_that("historical effects are zero for s >= t without `limits` (#155)", {
  d <- pffr_simulate(Y ~ ff(X1), n = 10, effects = list(X1 = "historical"))
  beta <- attr(d, "truth")$beta[["ff(X1)"]]
  outside <- outer(attr(d, "xindex"), attr(d, "yindex"), `>=`)
  expect_true(all(beta[outside] == 0))
  expect_true(any(beta[!outside] != 0))
})

test_that("ff() truth respects the integration limits", {
  d <- pffr_simulate(
    Y ~ ff(X1),
    n = 10,
    nygrid = 15,
    nxgrid = 15,
    limits = \(s, t) s <= t
  )
  beta <- attr(d, "truth")$beta[["ff(X1)"]]
  s <- attr(d, "xindex")
  expect_true(all(beta[outer(s, s, `>`)] == 0))
  expect_equal(beta[outer(s, s, `<=`)], outer(s, s, ff_presets$cosine)[
    outer(s, s, `<=`)
  ])
})

test_that("truth is centred over observed points for incomplete responses", {
  d <- pffr_simulate(Y ~ s(z), n = 30, nygrid = 15, propmissing = 0.6, seed = 1)
  truth <- attr(d, "truth")
  n_i <- tabulate(d$ydata$.obs, 30)
  expect_gt(length(unique(n_i)), 1)
  expect_lt(max_abs(colSums(truth$etaTerms[["s(z)"]] * n_i)), 1e-10)
  expect_equal(sum_terms(truth), truth$eta)
})

test_that("legacy scenarios return identifiable terms that add up to eta", {
  withr::local_options(refund.pffr_simulate.scenario.warned = TRUE)
  set.seed(1)
  for (propmissing in c(0, 0.5)) {
    truth <- attr(
      pffr_simulate(scenario = "all", n = 30, propmissing = propmissing),
      "truth"
    )
    expect_equal(sum_terms(truth), truth$eta, check.attributes = FALSE)
    if (propmissing == 0) {
      expect_lt(max_abs(colMeans(truth$etaTerms$xsmoo)), 1e-10)
      expect_lt(max_abs(colMeans(truth$etaTerms$xte)), 1e-10)
    }
  }
  d <- pffr_simulate(scenario = c("lin", "factor", "2factor"), n = 30)
  truth <- attr(d, "truth")$etaTerms
  expect_equal(
    truth$int + truth$xlin + truth$xfactor + truth$x2factor,
    attr(d, "truth")$eta,
    check.attributes = FALSE
  )
  expect_equal(max_abs(truth$xfactor[d$xfactor == 1, ]), 0)
  expect_equal(max_abs(truth$x2factor[d$x2factor == 1, ]), 0)
  # terms that are not in the scenario do not affect the intercept
  d <- pffr_simulate(scenario = "lin", n = 30)
  truth <- attr(d, "truth")
  expect_equal(
    truth$etaTerms$int + truth$etaTerms$xlin,
    truth$eta,
    check.attributes = FALSE
  )
})

test_that("legacy scenarios return coefficients that match the terms (#155)", {
  withr::local_options(refund.pffr_simulate.scenario.warned = TRUE)
  set.seed(1)
  d <- pffr_simulate(scenario = "all", n = 30, nxgrid = 12, nygrid = 15)
  truth <- attr(d, "truth")
  beta <- truth$beta
  expect_setequal(names(beta), names(truth$etaTerms))
  t <- attr(d, "yindex")
  x <- lapply(d[c("xlin", "xsmoo", "xte1", "xte2", "xconst")], as.numeric)
  effects <- list(
    int = matrix(beta$int, 30, 15, byrow = TRUE),
    X1 = unclass(d$X1) %*% beta$X1 / 12,
    xlin = outer(x$xlin, beta$xlin),
    xsmoo = beta$xsmoo(x$xsmoo, t),
    xfactor = rbind(0, beta$xfactor)[as.numeric(d$xfactor), ],
    xte = matrix(beta$xte(x$xte1, x$xte2), 30, 15),
    xconst = matrix(beta$xconst * x$xconst, 30, 15)
  )
  for (term in names(effects)) {
    expect_equal(
      effects[[term]],
      truth$etaTerms[[term]],
      check.attributes = FALSE,
      info = term
    )
  }
})

test_that("pffr() recovers every single term of the truth", {
  skip_on_cran()
  smooth_t <- list(bs = "ps", k = 8, m = c(2, 1))
  d <- pffr_simulate(
    Y ~ s(z) + xlin + xfactor + c(te(x1, x2)) + c(x3),
    n = 80,
    nygrid = 20,
    seed = 1,
    SNR = 1e6,
    effects = list(xfactor = \(g, t) outer(g, 1 + sin(2 * t)), x3 = "linear")
  )
  m <- pffr(
    Y ~ s(z) + xlin + xfactor + c(te(x1, x2, k = c(6, 6))) + c(x3),
    yind = attr(d, "yindex"),
    data = d,
    sandwich = FALSE,
    bs.yindex = smooth_t
  )
  est <- fitted_terms(m, d)
  truth <- attr(d, "truth")$etaTerms
  expect_error_below <- function(est, truth, tol) {
    expect_lt(sqrt(mean((est - truth)^2)), tol)
  }
  expect_error_below(est[["s(yindex.vec)"]], truth$intercept, 0.02)
  expect_error_below(est[["ti(z,yindex.vec)"]], truth[["s(z)"]], 0.02)
  expect_error_below(est[["s(yindex.vec):xlin"]], truth$xlin, 0.02)
  expect_error_below(
    Reduce(`+`, est[grep("xfactor", names(est))]),
    truth$xfactor,
    0.02
  )
  expect_error_below(est[["te(x1,x2)"]], truth[["c(te(x1, x2))"]], 0.02)
  expect_error_below(est[["x3"]], truth[["c(x3)"]], 0.02)
  # the coefficient functions for the factor
  b3 <- coef(m, se = FALSE, n1 = 20)$smterms[["xfactor3(yindex)"]]
  if (is.null(b3)) fail("no coefficient function for level 3")
  expect_lt(
    max_abs(b3$coef$value - attr(d, "truth")$beta$xfactor["xfactor3", ]),
    0.02
  )
})

test_that("incomplete legacy data work if the number of missing values is not whole", {
  withr::local_options(refund.pffr_simulate.scenario.warned = TRUE)
  set.seed(2504)
  # 75.6 of 216 values
  expect_no_warning(
    d <- pffr_simulate(scenario = "smoo", n = 12, nygrid = 18, propmissing = 0.35)
  )
  ydata <- d$ydata
  expect_equal(nrow(ydata), 216 - 76)
  expect_equal(anyDuplicated(ydata[c(".obs", ".index")]), 0)
  Y <- unclass(d$data$Y)
  expect_equal(
    ydata$.value,
    Y[cbind(ydata$.obs, match(ydata$.index, attr(d, "yindex")))]
  )
  # truth is centred over the observed points
  truth <- attr(d, "truth")
  n_i <- tabulate(ydata$.obs, 12)
  expect_gt(length(unique(n_i)), 1)
  expect_lt(max_abs(colSums(truth$etaTerms$xsmoo * n_i)), 1e-10)
  expect_equal(
    truth$etaTerms$int + truth$etaTerms$xsmoo,
    truth$eta,
    check.attributes = FALSE
  )
})
