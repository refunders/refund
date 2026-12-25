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

# Basis, design and penalty of an fpc() term with `ncomp` components: the
# decomposition is applied to X B with the P-spline basis B, see ?fpc.
fpc_method_by_hand <- function(X, method, ncomp, k = 40) {
  argvals <- seq(0, 1, length.out = ncol(X))
  sm <- mgcv::smoothCon(
    mgcv::s(argvals, bs = "ps", k = k),
    data = data.frame(argvals = argvals),
    absorb.cons = FALSE
  )[[1]]
  XB <- X %*% sm$X
  V <- switch(
    method,
    svd = svd(XB, nv = ncomp)$v,
    fpca.sc = fpca.sc(XB, npc = ncomp)$efunctions,
    fpca.face = fpca.face(XB, npc = ncomp)$efunctions,
    fpca.ssvd = fpca.ssvd(XB, npc = ncomp)$efunctions
  )
  basis <- sm$X %*% V
  list(
    basis = basis,
    Z = X %*% (simpson_weights(ncol(X)) * basis),
    S = crossprod(V, sm$S[[1]] %*% V)
  )
}

test_that("fpc() works for all methods, also with a single component (#147)", {
  skip_on_cran()
  data(DTI, package = "refund", envir = environment())
  dti <- dti_complete()
  # further scans with a response and an incomplete curve are not used
  incomplete <- DTI[!complete.cases(DTI$rcst) & !is.na(DTI$pasat), ]
  expect_gt(nrow(incomplete), 0)
  dti_na <- rbind(dti, incomplete)
  grid <- list(seq(0, 1, length.out = 55))
  for (method in c("svd", "fpca.sc", "fpca.face", "fpca.ssvd")) {
    for (ncomp in c(1, 3)) {
      hand <- fpc_method_by_hand(dti$rcst, method, ncomp)
      Z <- hand$Z
      for (penalize in c(TRUE, FALSE)) {
        info <- paste(method, ncomp, penalize)
        ref <- if (penalize) {
          mgcv::gam(
            dti$pasat ~ Z,
            paraPen = list(Z = list(hand$S)),
            method = "REML"
          )
        } else lm(dti$pasat ~ Z)
        fit <- pfr(
          pasat ~ fpc(rcst, method = method, ncomp = ncomp, penalize = penalize),
          data = dti
        )
        expect_equal(ncol(fit$smooth[[1]]$V.A), ncomp, info = info)
        expect_equal(
          as.numeric(fitted(fit)),
          as.numeric(fitted(ref)),
          tolerance = 1e-5,
          info = info
        )
        beta <- drop(hand$basis %*% coef(ref)[-1])
        beta_hat <- coef(fit, coords = grid)
        expect_true(all(is.finite(beta_hat$se)), info = info)
        expect_equal(
          as.numeric(beta_hat$value) / max(abs(beta)),
          beta / max(abs(beta)),
          tolerance = 1e-4,
          info = info
        )
        expect_equal(
          as.numeric(predict(fit, newdata = list(rcst = dti$rcst))),
          as.numeric(fitted(fit)),
          tolerance = 1e-8,
          info = info
        )

        fit_na <- pfr(
          pasat ~ fpc(rcst, method = method, ncomp = ncomp, penalize = penalize),
          data = dti_na
        )
        expect_equal(fitted(fit_na), fitted(fit), tolerance = 1e-8, info = info)
      }
    }
  }
})

test_that("unpenalized fpc() terms are tested as in a linear model (#147)", {
  dti <- dti_complete()
  for (ncomp in c(1, 3)) {
    fit <- pfr(
      pasat ~ fpc(cca, ncomp = ncomp, penalize = FALSE),
      data = dti
    )
    Z <- predict(fit, type = "lpmatrix")[, -1, drop = FALSE]
    ref <- summary(lm(dti$pasat ~ Z))$fstatistic
    expect_equal(
      as.numeric(summary(fit)$s.table[1, c("F", "p-value")]),
      c(ref[[1]], pf(ref[[1]], ref[[2]], ref[[3]], lower.tail = FALSE)),
      tolerance = 1e-6
    )
  }
})

# Proportion of the variance of X B around its mean that is explained by linear
# combinations of the columns of V.
explained_by_hand <- function(XB, V) {
  XB <- scale(XB, scale = FALSE)
  1 - sum(lm.fit(V, t(XB))$residuals^2) / sum(XB^2)
}

test_that("pve is the proportion of variance explained (#146)", {
  skip_on_cran()
  dti <- dti_complete()
  argvals <- seq(0, 1, length.out = 93)
  B <- mgcv::smoothCon(
    mgcv::s(argvals, bs = "ps", k = 40),
    data = data.frame(argvals = argvals),
    absorb.cons = FALSE
  )[[1]]$X
  XB <- dti$cca %*% B
  for (method in c("svd", "fpca.ssvd")) {
    for (pve in c(0.7, 0.99)) {
      info <- paste(method, pve)
      fit <- pfr(pasat ~ fpc(cca, method = method, pve = pve), data = dti)
      V <- fit$smooth[[1]]$V.A
      ncomp <- ncol(V)
      expect_gt(explained_by_hand(XB, V), pve)
      expect_gt(ncomp, 1)
      expect_lte(explained_by_hand(XB, V[, -ncomp, drop = FALSE]), pve)
      expect_equal(
        fit$smooth[[1]]$pve[ncomp],
        explained_by_hand(XB, V),
        tolerance = 1e-8,
        info = info
      )
      # the same model as with this number of components
      ref <- pfr(pasat ~ fpc(cca, method = method, ncomp = ncomp), data = dti)
      expect_equal(fitted(fit), fitted(ref), tolerance = 1e-8, info = info)
    }
  }

  # a constant added to all curves does not change the variance. The number of
  # components can only increase by one, for the changed mean curve
  dti$shifted <- dti$cca + 10
  n_svd <- ncol(pfr(pasat ~ fpc(cca), data = dti)$smooth[[1]]$V.A)
  n_shifted <- ncol(pfr(pasat ~ fpc(shifted), data = dti)$smooth[[1]]$V.A)
  expect_true(n_shifted %in% (n_svd + 0:1))

  # pve = 1 uses all components
  all_comp <- pfr(pasat ~ fpc(cca, pve = 1, k = 15), data = dti)
  expect_equal(ncol(all_comp$smooth[[1]]$V.A), 15)
  # the rule of fpca.ssvd() is still available
  # (it warns if there are more curves than basis functions)
  suppressWarnings({
    rule <- pfr(pasat ~ fpc(cca, method = "fpca.ssvd", pve = NULL), data = dti)
    npc_rule <- fpca.ssvd(XB)$npc
  })
  expect_equal(ncol(rule$smooth[[1]]$V.A), npc_rule)
  expect_error(pfr(pasat ~ fpc(cca, pve = NULL), data = dti), "Need either")
})
