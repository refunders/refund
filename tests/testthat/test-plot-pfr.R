test_that("plot.pfr() draws random effect terms", {
  # mgcv does not export its plot method for "random.effect" smooths, so
  # refund needs its own: without it, plot() failed in plot.mgcv.smooth().
  data(DTI, package = "refund")
  d <- DTI[DTI$visit == 1 & complete.cases(DTI$cca), ]
  d$sex <- factor(d$sex)
  fit <- pfr(pasat ~ lf(cca, k = 10) + re(sex), data = d)
  pdf(NULL)
  on.exit(dev.off())
  pd <- plot(fit, pages = 1)
  expect_length(pd, 2)
  # the QQ plot shows the predicted random effects
  re_smooth <- fit$smooth[[2]]
  expect_s3_class(re_smooth, "random.effect")
  expect_equal(
    as.numeric(pd[[2]]$fit),
    unname(fit$coefficients[re_smooth$first.para:re_smooth$last.para])
  )
})
