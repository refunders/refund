# Issue #33: one implementation of the trapezoidal rule for FPCA and
# regression terms. The functions below are frozen copies of the four
# implementations that existed before consolidation.

old_quadWeights <- function(argvals) {
  D <- length(argvals)
  1 /
    2 *
    c(
      argvals[2] - argvals[1],
      argvals[3:D] - argvals[1:(D - 2)],
      argvals[D] - argvals[D - 1]
    )
}

old_ciw_trapezoidal <- function(xind) {
  nxgrid <- ncol(xind)
  diffs <- t(apply(xind, 1, diff))
  0.5 *
    cbind(
      diffs[, 1],
      t(apply(diffs, 1, stats::filter, filter = c(1, 1)))[, -(nxgrid - 1)],
      diffs[, nxgrid - 1]
    )
}

old_getL_trapezoidal <- function(tind.i) {
  nt.i <- length(tind.i)
  diffs <- diff(tind.i)
  if (length(diffs) > 1) {
    0.5 *
      c(
        diffs[1],
        stats::filter(diffs, filter = c(1, 1))[-(nt.i - 1)],
        diffs[(nt.i - 1)]
      )
  } else {
    rep(0.5 * diffs, 2)
  }
}

old_lofocv_trapezoidal <- function(argvals) {
  half_steps <- diff(argvals) / 2
  c(0, half_steps) + c(half_steps, 0)
}

set.seed(3301)
quad_grids <- list(
  regular_odd = seq(0, 5, length.out = 41),
  regular_even = seq(0, 5, length.out = 40),
  shifted = seq(-2, 7.5, length.out = 17),
  irregular_odd = sort(c(0, 5, runif(19, 0, 5))),
  irregular_even = sort(c(0, 5, runif(18, 0, 5))),
  three = c(0, 0.2, 1),
  four = c(1, 2, 4, 8)
)

test_that("quadWeights() reproduces all previous trapezoidal implementations (#33)", {
  for (nm in names(quad_grids)) {
    g <- quad_grids[[nm]]
    w <- refund:::quadWeights(g)
    # bit-identical to the previous quadWeights(): FPCA results are unchanged
    expect_identical(w, old_quadWeights(g), info = nm)
    # the regression helpers summed neighbouring differences instead of
    # differencing neighbours-but-one: same rule, equal up to rounding
    # (the old matrix helper needs at least two rows, see below)
    expect_equal(
      w,
      old_ciw_trapezoidal(rbind(g, g))[1, ],
      tolerance = 1e-14,
      info = nm
    )
    expect_equal(w, as.vector(old_getL_trapezoidal(g)), tolerance = 1e-14, info = nm)
    expect_equal(w, old_lofocv_trapezoidal(g), tolerance = 1e-14, info = nm)
    # closed form: weights sum to the length of the domain, and the rule is
    # exact for linear functions
    expect_equal(sum(w), diff(range(g)), tolerance = 1e-14, info = nm)
    expect_equal(
      sum(w * (2 + 3 * g)),
      2 * diff(range(g)) + 1.5 * (max(g)^2 - min(g)^2),
      tolerance = 1e-13,
      info = nm
    )
  }
})

test_that("compute_integration_weights('trapezoidal') is unchanged row by row (#33)", {
  for (nm in c("regular_odd", "regular_even", "irregular_odd", "irregular_even")) {
    g <- quad_grids[[nm]]
    # rows with different grids, as for ff() terms with subject-specific xind
    xind <- rbind(g, g * 2 - 1, sort(g^2))
    new <- refund:::compute_integration_weights(xind, "trapezoidal")
    old <- old_ciw_trapezoidal(xind)
    expect_identical(dim(new), dim(old), info = nm)
    expect_equal(unname(new), unname(old), tolerance = 1e-14, info = nm)
    # a single curve (e.g. one row of newdata) keeps its matrix shape; the
    # previous implementation returned a (nxgrid - 2) x 3 matrix here
    one <- refund:::compute_integration_weights(xind[1, , drop = FALSE], "trapezoidal")
    expect_identical(dim(one), c(1L, length(g)), info = nm)
    expect_equal(as.vector(one), refund:::quadWeights(g), info = nm)
    expect_false(identical(dim(old_ciw_trapezoidal(xind[1, , drop = FALSE])), dim(one)), info = nm)
  }
})

test_that("lf.vd weights (getL) are unchanged for trapezoidal integration (#33)", {
  g <- quad_grids$irregular_even
  nt <- length(g)
  tind <- rbind(g, g, g)
  n.int <- c(nt, 7L, 2L)
  L <- refund:::getL(tind, integration = "trapezoidal", n.int = n.int)
  for (i in seq_along(n.int)) {
    w <- old_getL_trapezoidal(g[seq_len(n.int[i])])
    expect_equal(L[i, ], c(w / sum(w), rep(0, nt - n.int[i])), tolerance = 1e-14)
  }
})

test_that("fpca.sc() and mfpca.sc() reject quadrature rules they cannot use (#33)", {
  Y <- matrix(rnorm(60), 6, 10)
  # 'midpoint' has a zero weight, which used to give NaN eigenfunctions
  expect_error(fpca.sc(Y, integration = "midpoint"), "trapezoidal")
  expect_error(
    mfpca.sc(Y, id = rep(1:3, each = 2), integration = "midpoint"),
    "trapezoidal"
  )
})

test_that("quadWeights() handles two grid points and rejects fewer (#33)", {
  # previously returned a length-4 vector containing NA
  expect_identical(refund:::quadWeights(c(1, 3)), c(1, 1))
  expect_equal(
    refund:::compute_integration_weights(rbind(c(1, 3), c(0, 1)), "trapezoidal"),
    rbind(c(1, 1), c(0.5, 0.5))
  )
  expect_error(refund:::quadWeights(1), "at least two")
  expect_error(refund:::quadWeights(1:3, method = "simpson"), "trapezoidal or midpoint")
})

test_that("rules that differ between helpers stay different (#33)", {
  g <- quad_grids$irregular_odd
  # 'midpoint' is a right Riemann sum: first weight zero, total = domain length
  mid <- refund:::quadWeights(g, method = "midpoint")
  expect_identical(mid, c(0, diff(g)))
  # 'riemann' in ff/lf/af gives the first point the mean spacing instead
  rie <- as.vector(refund:::compute_integration_weights(matrix(g, 1), "riemann"))
  expect_equal(rie, c(mean(diff(g)), diff(g)))
  expect_equal(sum(rie) - sum(mid), mean(diff(g)))
})
