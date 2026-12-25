# fpc() terms in pfr(): the fit is checked against models that are set up by
# hand (#62). See helper-pfr-dti.R.

test_that("two fpc() terms use their own curves, in both orders (#62)", {
  skip_on_cran()
  dti <- dti_complete()
  fit_cr <- pfr(pasat ~ fpc(cca) + fpc(rcst), data = dti)
  fit_rc <- pfr(pasat ~ fpc(rcst) + fpc(cca), data = dti)

  hand_cca <- fpc_by_hand(dti$cca)
  hand_rcst <- fpc_by_hand(dti$rcst)
  Z_cca <- hand_cca$Z(dti$cca)
  Z_rcst <- hand_rcst$Z(dti$rcst)
  ref <- mgcv::gam(
    dti$pasat ~ Z_cca + Z_rcst,
    paraPen = list(Z_cca = list(hand_cca$S), Z_rcst = list(hand_rcst$S)),
    method = "REML"
  )
  expect_equal(ncol(fit_cr$smooth[[1]]$V.A), ncol(Z_cca))
  expect_equal(ncol(fit_cr$smooth[[2]]$V.A), ncol(Z_rcst))
  expect_equal(as.numeric(fitted(fit_cr)), as.numeric(fitted(ref)), tolerance = 1e-5)
  expect_equal(as.numeric(fitted(fit_rc)), as.numeric(fitted(ref)), tolerance = 1e-5)

  # estimated coefficient functions on the grids of the curves
  beta_ref <- list(
    cca = drop(hand_cca$basis %*% coef(ref)[1 + seq_len(ncol(Z_cca))]),
    rcst = drop(
      hand_rcst$basis %*% coef(ref)[1 + ncol(Z_cca) + seq_len(ncol(Z_rcst))]
    )
  )
  beta_hat <- function(fit, select, n_grid) {
    as.numeric(
      coef(
        fit,
        select = select,
        coords = list(seq(0, 1, length.out = n_grid)),
        se = FALSE
      )$value
    )
  }
  scale_cca <- max(abs(beta_ref$cca))
  scale_rcst <- max(abs(beta_ref$rcst))
  expect_equal(beta_hat(fit_cr, 1, 93) / scale_cca, beta_ref$cca / scale_cca, tolerance = 1e-4)
  expect_equal(beta_hat(fit_cr, 2, 55) / scale_rcst, beta_ref$rcst / scale_rcst, tolerance = 1e-4)
  expect_equal(beta_hat(fit_rc, 2, 93) / scale_cca, beta_ref$cca / scale_cca, tolerance = 1e-4)
  expect_equal(beta_hat(fit_rc, 1, 55) / scale_rcst, beta_ref$rcst / scale_rcst, tolerance = 1e-4)
})

test_that("fpc() terms can have different settings (#62)", {
  skip_on_cran()
  dti <- dti_complete()
  fit <- pfr(
    pasat ~ fpc(cca, ncomp = 6, k = 20) + fpc(rcst, pve = 0.9, k = 15),
    data = dti
  )
  hand_cca <- fpc_by_hand(dti$cca, k = 20, ncomp = 6)
  hand_rcst <- fpc_by_hand(dti$rcst, k = 15, pve = 0.9)
  Z_cca <- hand_cca$Z(dti$cca)
  Z_rcst <- hand_rcst$Z(dti$rcst)
  ref <- mgcv::gam(
    dti$pasat ~ Z_cca + Z_rcst,
    paraPen = list(Z_cca = list(hand_cca$S), Z_rcst = list(hand_rcst$S)),
    method = "REML"
  )
  expect_equal(ncol(fit$smooth[[1]]$V.A), 6)
  expect_equal(ncol(fit$smooth[[2]]$V.A), ncol(Z_rcst))
  expect_equal(as.numeric(fitted(fit)), as.numeric(fitted(ref)), tolerance = 1e-5)

  # unpenalized FPCR-C term next to a penalized FPCR-R term
  fit_mixed <- pfr(
    pasat ~ fpc(cca, method = "fpca.sc", ncomp = 3, k = 20) + fpc(rcst, k = 15),
    data = dti
  )
  expect_equal(ncol(fit_mixed$smooth[[1]]$V.A), 3)
  # the smoothing parameter of the first term is fixed at 0, not estimated
  expect_named(fit_mixed$sp, "s(rcst.tmat):L_fpc.rcst")
  expect_equal(sum(fit_mixed$edf[2:4]), 3, tolerance = 1e-6)
  expect_equal(
    as.numeric(predict(fit_mixed, newdata = list(cca = dti$cca, rcst = dti$rcst))),
    as.numeric(fitted(fit_mixed)),
    tolerance = 1e-6
  )
})

test_that("fpc() drops curves with missing values", {
  skip_on_cran()
  data(DTI, package = "refund", envir = environment())
  # rcst is missing for some scans, in part or completely
  expect_true(anyNA(DTI$rcst))
  # the principal components are those of all complete curves, with or
  # without a response
  complete <- DTI[complete.cases(DTI$rcst), ]
  fit <- pfr(pasat ~ fpc(rcst), data = DTI)
  ref <- pfr(pasat ~ fpc(rcst), data = complete)
  expect_equal(nobs(fit), sum(!is.na(complete$pasat)))
  expect_equal(as.numeric(fitted(fit)), as.numeric(fitted(ref)), tolerance = 1e-8)
  expect_equal(coef(fit), coef(ref), tolerance = 1e-8)

  pred <- predict(fit, newdata = list(rcst = DTI$rcst[1:20, ]))
  incomplete <- !complete.cases(DTI$rcst[1:20, ])
  expect_true(any(incomplete))
  expect_equal(is.na(as.numeric(pred)), incomplete)
  expect_equal(
    as.numeric(pred)[!incomplete],
    as.numeric(predict(ref, newdata = list(rcst = DTI$rcst[1:20, ][!incomplete, ]))),
    tolerance = 1e-8
  )
})
