#--------------------------------------
# ff() effective-rank / weak-identifiability guard
#--------------------------------------
#
# ff(check.ident = TRUE) warns when the effective rank of Cov(X(s)) --- the
# number of eigenvalues covering >= 99.5% of the variance --- falls below
# 1.5 * k_s, the marginal basis dimension along s. The historical check only
# fired at the much weaker rank < k_s, so weakly identified designs (part of
# beta(t, s) outside the span of the observed curves) were silent.

# n curves spanned by `rank` smooth components: effective rank ~ `rank`.
low_rank_curves <- function(n, s, rank, sd_decay = 0.9) {
  scores <- matrix(
    rnorm(n * rank, sd = rep(sd_decay^(seq_len(rank) - 1), each = n)),
    n,
    rank
  )
  basis <- sapply(seq_len(rank), function(j) sin(j * pi * s))
  scores %*% t(basis)
}

test_that("ff() warns when the effective rank is below 1.5 * k_s", {
  set.seed(20260804)
  s <- seq(0, 1, length.out = 40)
  X <- low_rank_curves(40, s, rank = 5)

  expect_warning(
    ff(X, xind = s, splinepars = list(bs = "ps", k = c(8, 5))),
    "Effective rank of <X>"
  )
  # message carries both numbers and the threshold
  w <- tryCatch(
    ff(X, xind = s, splinepars = list(bs = "ps", k = c(8, 5))),
    warning = conditionMessage
  )
  expect_match(w, "below 1.5 \\* k = 12")
  expect_match(w, "k = 8 basis functions")
  expect_match(w, "weakly identified")
})

test_that("the hard rank < k_s case is flagged inside the same warning", {
  set.seed(20260805)
  s <- seq(0, 1, length.out = 40)
  # rank ~ 6 (above the separate "very low rank" warning at <= 4) vs k_s = 10
  X <- low_rank_curves(40, s, rank = 6, sd_decay = 1)

  w <- tryCatch(
    ff(X, xind = s, splinepars = list(bs = "ps", k = c(10, 5))),
    warning = conditionMessage
  )
  expect_match(w, "identifiable only through the penalty")
})

test_that("ff() does not warn when the effective rank clears 1.5 * k_s", {
  set.seed(20260806)
  s <- seq(0, 1, length.out = 40)
  # rank ~ 15 against k_s = 5 (needs 7.5)
  X <- low_rank_curves(60, s, rank = 15, sd_decay = 1)

  expect_no_warning(
    ff(X, xind = s, splinepars = list(bs = "ps", k = c(5, 5)))
  )
})

test_that("check.ident = FALSE switches the guard off", {
  set.seed(20260804)
  s <- seq(0, 1, length.out = 40)
  X <- low_rank_curves(40, s, rank = 5)

  expect_no_warning(
    ff(
      X,
      xind = s,
      splinepars = list(bs = "ps", k = c(8, 5)),
      check.ident = FALSE
    )
  )
})

test_that("the guard survives a rank cap set by the number of curves", {
  set.seed(20260807)
  s <- seq(0, 1, length.out = 40)
  # only 6 curves: centred effective rank <= 5 however rich the generator is
  X <- low_rank_curves(6, s, rank = 20, sd_decay = 1)

  w <- tryCatch(
    ff(X, xind = s, splinepars = list(bs = "ps", k = c(8, 5))),
    warning = conditionMessage
  )
  expect_match(w, "cannot exceed min\\(nrow\\(X\\) - 1, ncol\\(X\\)\\) = 5")
})

# rank-5 centred variation around a common mean curve of size `mean_scale`:
# the mean adds one direction to the uncentred SVD (small scale) or swamps the
# variation (large scale), but never changes the rank of Cov(X(s)).
curves_with_mean <- function(
  mean_scale,
  n = 60,
  s = seq(0, 1, length.out = 40)
) {
  basis <- sapply(1:5, function(j) sin(j * pi * s))
  scores <- scale(matrix(rnorm(n * 5), n, 5), scale = FALSE)
  mean_curve <- cos(0.5 * pi * s) + s^2
  scores %*%
    t(basis) +
    mean_scale * matrix(mean_curve, n, length(s), byrow = TRUE)
}

effective_rank <- function(X) {
  ev <- svd(X, nu = 0, nv = 0)$d^2
  min(which(cumsum(ev) / sum(ev) >= 0.995))
}

test_that("the rank guard uses centred X: a mean curve does not add rank", {
  set.seed(1)
  s <- seq(0, 1, length.out = 40)
  X <- curves_with_mean(1, s = s)
  # fixture sanity: uncentred rank 6 would clear 1.5 * 4, centred rank 5 not
  expect_equal(effective_rank(X), 6)
  expect_equal(effective_rank(scale(X, scale = FALSE)), 5)

  w <- tryCatch(
    ff(X, xind = s, splinepars = list(bs = "ps", k = c(4, 5))),
    warning = conditionMessage
  )
  expect_match(w, "Effective rank of <X> is 5, below 1.5 \\* k = 6")
})

test_that("a dominant mean curve does not deflate the centred rank", {
  set.seed(1)
  s <- seq(0, 1, length.out = 40)
  X <- curves_with_mean(10, s = s)
  # uncentred rank 4 would trip the "very low effective rank" warning
  expect_equal(effective_rank(X), 4)
  expect_equal(effective_rank(scale(X, scale = FALSE)), 5)

  warns <- character()
  withCallingHandlers(
    ff(X, xind = s, splinepars = list(bs = "ps", k = c(4, 5))),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("Very low effective rank", warns)))
  expect_match(warns, "Effective rank of <X> is 5", all = FALSE)
})

#--------------------------------------
# isotropic bases, basistype = "s" (#93)
#--------------------------------------

test_that("ff() does not apply marginal basis checks to isotropic bases", {
  set.seed(20260808)
  s <- seq(0, 1, length.out = 40)
  X <- low_rank_curves(40, s, rank = 8, sd_decay = 1)

  # k = 30 bivariate basis functions are not k_s = 30 basis functions along s
  expect_no_warning({
    default <- ff(X, xind = s, basistype = "s")
    tp <- ff(
      X,
      xind = s,
      basistype = "s",
      splinepars = list(bs = "tp", k = 30)
    )
  })
  expect_identical(as.character(tp$call[[1]]), "s")
  expect_identical(tp$call$bs, "tp")
  expect_null(tp$call$xt)

  # the warning about X itself does not depend on the basis
  X3 <- low_rank_curves(40, s, rank = 3, sd_decay = 1)
  expect_warning(
    ff(X3, xind = s, basistype = "s", splinepars = list(bs = "tp", k = 10)),
    "Very low effective rank"
  )
})

test_that("pffr with isotropic ff() term matches a direct mgcv fit", {
  skip_on_cran()
  set.seed(20260809)
  n <- 30
  s <- seq(0, 1, length.out = 25)
  yind <- seq(0, 1, length.out = 15)
  X <- low_rank_curves(n, s, rank = 10, sd_decay = 1)
  beta <- outer(s, yind, function(s, t) sin(pi * s) * t + s)
  L <- refund:::compute_integration_weights(
    matrix(s, n, length(s), byrow = TRUE),
    "simpson"
  )
  Y <- (L * X) %*% beta + matrix(rnorm(n * 15, sd = 0.05), n)
  dat <- data.frame(Y = I(Y), X = I(X))

  expect_no_warning(
    m <- pffr(
      Y ~
        ff(
          X,
          xind = s,
          basistype = "s",
          splinepars = list(bs = "tp", k = 15)
        ),
      yind = yind,
      data = dat,
      bs.int = list(bs = "ps", k = 8, m = c(2, 1)),
      sandwich = FALSE
    )
  )

  # long format, stacked by column (pffr stacks by row)
  i <- rep(seq_len(n), times = 15)
  long <- list(y = c(Y), t = rep(yind, each = n))
  long$S <- matrix(s, n * 15, length(s), byrow = TRUE)
  long$T <- matrix(long$t, n * 15, length(s))
  long$LX <- (L * X)[i, ]
  b <- mgcv::gam(
    y ~
      s(t, bs = "ps", k = 8, m = c(2, 1)) +
        s(S, T, by = LX, bs = "tp", k = 15),
    data = long,
    method = "REML"
  )
  expect_equal(c(fitted(m)), as.vector(fitted(b)), tolerance = 1e-4)
  expect_equal(m$sp, b$sp, tolerance = 1e-2, check.attributes = FALSE)
  expect_equal(c(predict(m, newdata = dat[4:6, ])), c(fitted(m)[4:6, ]))

  # coefficient surface: estimate of the direct fit, close to the truth
  cf <- suppressMessages(coef(m, n2 = 10))$smterms[["ff(X)"]]$coef
  nd <- list(t = rep(0, 100), S = cf[, 1], T = cf[, 2], LX = rep(1, 100))
  ref <- predict(b, newdata = nd, type = "terms")[, 2]
  expect_equal(cf$value, unname(ref), tolerance = 1e-3, check.attributes = FALSE)
  truth <- sin(pi * cf[, 1]) * cf[, 2] + cf[, 1]
  expect_lt(sqrt(mean((cf$value - truth)^2)), 0.1)
})
