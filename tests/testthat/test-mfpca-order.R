test_that("mfpca.sc preserves input rows with unequal and skipped visits (#92)", {
  set.seed(92)
  id <- factor(rep(1:16, length.out = 41), levels = 17:1)
  visit <- rep(1:3, each = 16)[seq_along(id)]
  visit[26] <- 3
  keep <- seq_along(id) != 32
  id <- id[keep]
  visit <- visit[keep]
  y <- matrix(rnorm(length(id) * 20), nrow = length(id)) +
    rnorm(16)[as.integer(id) - 1] +
    visit
  y[2, 4] <- NA
  fit <- function(i, two) {
    mfpca.sc(y[i, ], id[i], visit[i], twoway = two, nbasis = 5, npc = 2)
  }
  p <- sample(seq_along(id))
  for (two in c(TRUE, FALSE)) {
    a <- fit(seq_along(id), two)
    b <- fit(p, two)
    expect_equal(b$Y.df$Y, y[p, ])
    expect_equal(b$Yhat, a$Yhat[p, ])
    expect_equal(b$Yhat.subject, a$Yhat.subject[p, ])
    expect_identical(rownames(b$scores$level1), levels(factor(id)))
    expect_equal(b$eta, a$eta)
    expect_equal(b$evalues, a$evalues)
    expect_equal(b$scores$level1, a$scores$level1)
    expect_equal(b$scores$level2, a$scores$level2[p, ])
    expect_equal(
      a$Yhat.subject[26, ] - a$eta[, 3],
      a$Yhat.subject[10, ] - a$eta[, 1]
    )
  }
})

test_that("implicit visits count within each subject in encounter order", {
  set.seed(92)
  id <- factor(rep(1:12, each = 3), levels = 13:1)
  y <- matrix(rnorm(36 * 20), 36) + rep(rnorm(12), each = 3)
  a <- mfpca.sc(y, id, twoway = TRUE, nbasis = 5, npc = 2)
  p <- order(rep(1:3, 12), -as.integer(id))
  b <- mfpca.sc(y[p, ], id[p], twoway = TRUE, nbasis = 5, npc = 2)
  expect_equal(b$Y.df$visit, rep(1:3, each = 12))
  expect_equal(b$Yhat, a$Yhat[p, ])
  expect_equal(b$scores$level2, a$scores$level2[p, ])
  expect_error(mfpca.sc(y, id[-1]), "one non-missing id")
  expect_error(mfpca.sc(y, id, visit = NA), "one non-missing visit")
})

test_that("explicit NA factor levels do not silently drop observations", {
  y <- matrix(1:24, 4)
  labels <- addNA(c(1, 1, 2, NA))
  expect_error(mfpca.sc(y, labels), "one non-missing id")
  expect_error(mfpca.sc(y, c(1, 1, 2, 2), labels), "one non-missing visit")
})
