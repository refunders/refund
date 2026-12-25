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
