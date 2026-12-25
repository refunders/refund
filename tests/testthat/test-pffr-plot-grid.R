test_that("coef() and plot() are correct for non-equidistant yind (#91)", {
  skip_on_cran()
  set.seed(91)
  n <- 40
  # half of the evaluation points in the first 3% of the range
  yind <- c(seq(0, 0.03, length.out = 30), seq(0.03, 1, length.out = 31)[-1])
  sex <- rep(0:1, n / 2)
  beta_sex <- function(t) 1 + cos(2 * pi * t) + 3 * exp(-t / 0.05)
  Y <- outer(rep(1, n), 20 + 5 * sin(2 * pi * yind)) +
    outer(sex, beta_sex(yind)) +
    matrix(rnorm(n * 60, sd = 0.2), n)
  dat <- data.frame(sex = sex)
  dat$Y <- I(Y)
  bs <- list(bs = "ps", k = 20, m = c(2, 1))
  m <- pffr(Y ~ sex, yind = yind, data = dat, bs.yindex = bs, bs.int = bs)

  pdf(NULL)
  on.exit(dev.off())
  p <- plot(m)
  cf <- suppressMessages(coef(m, seWithMean = FALSE))

  # both evaluate on 100 equidistant points, not on yind
  expect_equal(p[[2]]$x, seq(0, 1, length.out = 100))
  sex_t <- cf$smterms[["sex(yindex)"]]
  expect_equal(sex_t$x, p[[2]]$x)
  expect_equal(c(sex_t$value), c(p[[2]]$fit))
  # plot.gam's se are already multiplied by the width of the bands
  for (k in 1:2) {
    expect_equal(as.vector(cf$smterms[[k]]$se), plot_gam_se(p[[k]]))
  }
  expect_lt(max(abs(sex_t$value - beta_sex(sex_t$x))), 0.25)

  # the values at yind are the differences between predictions for the sexes
  diff_sex <- c(diff(predict(m, newdata = data.frame(sex = 0:1))))
  expect_lt(max(abs(diff_sex - beta_sex(yind))), 0.25)
  # reference: direct mgcv fit of the long-format data
  long <- data.frame(
    y = c(t(Y)),
    t = rep(yind, times = n),
    sex = rep(sex, each = length(yind))
  )
  b <- mgcv::gam(
    y ~
      s(t, bs = "ps", k = 20, m = c(2, 1)) +
        s(t, by = sex, bs = "ps", k = 20, m = c(2, 1)),
    data = long,
    method = "REML"
  )
  at <- function(t) {
    c(
      predict(b, data.frame(t = t, sex = 1)) -
        predict(b, data.frame(t = t, sex = 0))
    )
  }
  expect_equal(diff_sex, at(yind), tolerance = 1e-4, check.attributes = FALSE)
  expect_equal(
    c(sex_t$value),
    at(sex_t$x),
    tolerance = 1e-4,
    check.attributes = FALSE
  )
})
