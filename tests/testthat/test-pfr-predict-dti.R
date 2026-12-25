# predict.pfr() for new data is checked against sums computed from the
# estimated coefficient functions (#63). See helper-pfr-dti.R.

test_that("predict() for fpc() terms and new data matches a hand computation (#63)", {
  skip_on_cran()
  dti <- dti_complete()
  train <- dti[1:150, ]
  test <- dti[-(1:150), ]

  # the example of the report
  fit_one <- pfr(pasat ~ fpc(rcst), data = dti[1:100, ])
  pred_one <- predict(fit_one, newdata = dti[-(1:100), ])
  beta_one <- coef(fit_one, coords = list(seq(0, 1, length.out = 55)), se = FALSE)$value
  expect_equal(
    as.numeric(pred_one),
    fit_one$coefficients[[1]] +
      as.numeric(dti$rcst[-(1:100), ] %*% (simpson_weights(55) * beta_one)),
    tolerance = 1e-8
  )

  fit <- pfr(pasat ~ fpc(cca) + fpc(rcst) + sex, data = train)
  beta_cca <- coef(fit, select = 1, coords = list(seq(0, 1, length.out = 93)), se = FALSE)$value
  beta_rcst <- coef(fit, select = 2, coords = list(seq(0, 1, length.out = 55)), se = FALSE)$value
  term_cca <- as.numeric(test$cca %*% (simpson_weights(93) * beta_cca))
  term_rcst <- as.numeric(test$rcst %*% (simpson_weights(55) * beta_rcst))
  b <- fit$coefficients
  expected <- b[["(Intercept)"]] +
    b[["sexfemale"]] * (test$sex == "female") +
    term_cca +
    term_rcst
  expect_equal(as.numeric(predict(fit, newdata = test)), expected, tolerance = 1e-8)

  # type = "terms": one named column per term
  terms_new <- predict(fit, newdata = test, type = "terms")
  expect_equal(
    colnames(terms_new),
    c("sex", "s(cca.tmat):L_fpc.cca", "s(rcst.tmat):L_fpc.rcst")
  )
  expect_equal(as.numeric(terms_new[, 2]), term_cca, tolerance = 1e-8)
  expect_equal(as.numeric(terms_new[, 3]), term_rcst, tolerance = 1e-8)
  expect_equal(colnames(predict(fit, type = "terms")), colnames(terms_new))
  # a covariate's name selects its term
  expect_equal(
    predict(fit, newdata = test, type = "terms", terms = "cca"),
    predict(fit, newdata = test, type = "terms", terms = "s(cca.tmat):L_fpc.cca")
  )
  expect_equal(as.numeric(predict(fit, type = "terms", terms = "rcst")),
    as.numeric(predict(fit, type = "terms")[, 3]))
  expect_error(
    predict(fit, newdata = test, type = "terms", terms = "nope"),
    "Invalid terms"
  )

  # standard errors from the design matrix of the new data
  design <- cbind(
    1,
    test$sex == "female",
    (test$cca * rep(simpson_weights(93), each = nrow(test))) %*%
      mgcv::Predict.matrix(fit$smooth[[1]], data.frame(cca.tmat = seq(0, 1, length.out = 93))),
    (test$rcst * rep(simpson_weights(55), each = nrow(test))) %*%
      mgcv::Predict.matrix(fit$smooth[[2]], data.frame(rcst.tmat = seq(0, 1, length.out = 55)))
  )
  pred_se <- predict(fit, newdata = test, se.fit = TRUE)
  expect_equal(as.numeric(pred_se$fit), expected, tolerance = 1e-8)
  expect_equal(
    as.numeric(pred_se$se.fit),
    as.numeric(sqrt(rowSums((design %*% fit$Vp) * design))),
    tolerance = 1e-6
  )
})
