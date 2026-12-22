context("Testing pfr")

test_that("pfr with parametric or mgcv terms does not modify formula or global environment", {
  skip_on_cran()

  if (!exists("DTI")) {
    data("DTI", envir = environment())
  }
  DTI1 <- DTI[DTI$visit == 1 & complete.cases(DTI), ]
  DTI1$z <- seq_len(nrow(DTI1))

  # 1. Formula created in a dedicated environment (DTI1 resolvable from frml_env)
  frml_env <- new.env(parent = globalenv())
  frml_env$DTI1 <- DTI1
  frml <- pasat ~ lf(cca, k = 30) + sex
  environment(frml) <- frml_env

  before_frml <- ls(frml_env, all.names = TRUE)
  before_global <- ls(globalenv(), all.names = TRUE)

  fit_par <- pfr(frml, data = DTI1)
  expect_s3_class(fit_par, "pfr")
  expect_identical(ls(frml_env, all.names = TRUE), before_frml)
  expect_identical(ls(globalenv(), all.names = TRUE), before_global)

  # 2. Formula created in .GlobalEnv with DTI1 bound in .GlobalEnv (issue #101 repro)
  had_dti1 <- exists("DTI1", envir = globalenv(), inherits = FALSE)
  if (had_dti1) {
    old_dti1 <- get("DTI1", envir = globalenv(), inherits = FALSE)
  }
  assign("DTI1", DTI1, envir = globalenv())
  before_global_repro <- ls(globalenv(), all.names = TRUE)
  on.exit({
    added <- setdiff(ls(globalenv(), all.names = TRUE), before_global_repro)
    if (length(added)) rm(list = added, envir = globalenv())
    if (had_dti1) {
      assign("DTI1", old_dti1, envir = globalenv())
    } else if (exists("DTI1", envir = globalenv(), inherits = FALSE)) {
      rm("DTI1", envir = globalenv())
    }
  }, add = TRUE)

  global_frml <- pasat ~ lf(cca, k = 30) + sex
  environment(global_frml) <- globalenv()

  fit_global <- pfr(global_frml, data = DTI1)
  expect_s3_class(fit_global, "pfr")
  expect_identical(
    setdiff(ls(globalenv(), all.names = TRUE), before_global_repro),
    character(0)
  )

  # 3. Formula with mgcv smooth term s()
  before_global_smooth <- ls(globalenv(), all.names = TRUE)
  smooth_frml <- pasat ~ lf(cca, k = 30) + s(z, k = 5)
  environment(smooth_frml) <- frml_env
  fit_smooth <- pfr(smooth_frml, data = DTI1)
  expect_s3_class(fit_smooth, "pfr")
  expect_identical(ls(frml_env, all.names = TRUE), before_frml)
  expect_identical(ls(globalenv(), all.names = TRUE), before_global_smooth)
})

test_that("pfr resolves variables from data and formula environment without overwriting", {
  skip_on_cran()

  if (!exists("DTI")) {
    data("DTI", envir = environment())
  }
  DTI1 <- DTI[DTI$visit == 1 & complete.cases(DTI), ]

  # 1. data shadows frml_env$sex without overwriting it, and model uses DTI1$sex
  frml_env <- new.env(parent = globalenv())
  frml_env$DTI1 <- DTI1
  frml_env$extra_covar <- seq_len(nrow(DTI1))
  frml_env$sex <- "sentinel"

  frml_shadow <- pasat ~ lf(cca, k = 30) + sex
  environment(frml_shadow) <- frml_env

  fit1 <- pfr(frml_shadow, data = DTI1)
  expect_s3_class(fit1, "pfr")
  expect_identical(frml_env$sex, "sentinel")
  expect_true(any(grepl("^sex", names(fit1$coefficients))))

  # 2. Parametric covariate from formula environment not present in data
  frml_extra <- pasat ~ lf(cca, k = 30) + extra_covar
  environment(frml_extra) <- frml_env
  fit2 <- pfr(frml_extra, data = DTI1)
  expect_s3_class(fit2, "pfr")
  expect_true("extra_covar" %in% names(fit2$coefficients))
  expect_false("pasat" %in% ls(frml_env, all.names = TRUE))

  # 3. Helper-scoped data while formula was defined outside helper
  fit_helper <- function(f) {
    local_dat <- DTI1
    pfr(f, data = local_dat)
  }
  fit3 <- fit_helper(frml_shadow)
  expect_s3_class(fit3, "pfr")
  expect_identical(frml_env$sex, "sentinel")
  expect_true(any(grepl("^sex", names(fit3$coefficients))))

  # 4. Environment data with hidden binding (.mycov)
  env_dat <- list2env(DTI1, envir = new.env())
  env_dat$.mycov <- seq_len(nrow(DTI1))
  frml_hidden <- pasat ~ lf(cca, k = 30) + .mycov
  environment(frml_hidden) <- frml_env
  fit4 <- pfr(frml_hidden, data = env_dat)
  expect_s3_class(fit4, "pfr")
  expect_true(".mycov" %in% names(fit4$coefficients))
})

test_that("fgam with parametric terms does not modify formula or global environment", {
  skip_on_cran()

  if (!exists("DTI")) {
    data("DTI", envir = environment())
  }
  DTI1 <- DTI[DTI$visit == 1 & complete.cases(DTI), ]

  had_dti1 <- exists("DTI1", envir = globalenv(), inherits = FALSE)
  if (had_dti1) {
    old_dti1 <- get("DTI1", envir = globalenv(), inherits = FALSE)
  }
  assign("DTI1", DTI1, envir = globalenv())
  on.exit({
    if (had_dti1) {
      assign("DTI1", old_dti1, envir = globalenv())
    } else if (exists("DTI1", envir = globalenv(), inherits = FALSE)) {
      rm("DTI1", envir = globalenv())
    }
  }, add = TRUE)

  frml_env <- new.env(parent = globalenv())
  frml_env$DTI1 <- DTI1
  frml <- pasat ~ lf(cca, k = 30) + sex
  environment(frml) <- frml_env

  before_frml <- ls(frml_env, all.names = TRUE)
  before_global <- ls(globalenv(), all.names = TRUE)

  fit <- fgam(frml, data = DTI1)
  expect_s3_class(fit, "fgam")
  expect_identical(ls(frml_env, all.names = TRUE), before_frml)
  expect_identical(ls(globalenv(), all.names = TRUE), before_global)
})
