#' Bayesian Function-on-scalar regression
#'
#' Wrapper function that implements several approaches to Bayesian function-
#' on-scalar regression. Currently handles real-valued response curves; models
#' can include subject-level random effects in a multilevel framework. The
#' residual curve error structure can be estimated using Bayesian FPCA or a
#' Wishart prior. Model parameters can be estimated using a Gibbs sampler
#' or variational Bayes.
#'
#' @param formula a formula indicating the structure of the proposed model.
#' Random intercepts are designated using \code{\link{re}}(). Rows of the data
#' can be in any order.
#' @param data an optional data frame, list or environment containing the
#' variables in the model. If not found in data, the variables are taken from
#' environment(formula), typically the environment from which the function is
#' called.
#' @param est.method method used to estimate model parameters. Options are "VB",
#' "Gibbs", and "GLS" with "VB" as default. Variational Bayes is a fast approximation to
#' the full posterior and often provides good point estimates, but may be
#' unreliable for inference. "GLS" doesn't do anything Bayesian -- just fits an
#' unpenalized GLS estimator for the specified model.
#' @param cov.method method used to estimate the residual covariance structure.
#' Options are "FPCA" and "Wishart", with default "FPCA"
#' @param ... additional arguments that are passed to individual fitting functions.
#'
#' @details
#' Results for the curves are returned in the order of the rows of the data. For
#' models with random intercepts, reordering the subjects does not change the
#' results. Reordering the curves of the same subject changes the random numbers
#' that are used for each curve, i.e. the draws of the Gibbs samplers and the
#' starting values for \code{est.method = "VB"} with \code{cov.method = "FPCA"}.
#'
#' Curves with missing values in the response (at any point), the covariates or
#' the grouping variable are not used in the fit. With random intercepts, they
#' have \code{NA} rows in \code{Yhat}, \code{ranef} and the FPC scores, so that
#' these results have one row for each row of the data. Without random
#' intercepts, the rows are missing in the results.
#'
#' The variational Bayes algorithms (\code{est.method = "VB"}) stop if no element
#' of the fitted values (separately for the fixed effects, the random intercepts
#' and the FPC part of the residuals), relative to the standard deviation of the
#' response, and of the logarithm of the residual variance changes by more than
#' \code{tol} (default \code{1e-4}) in one iteration. At least \code{min.iter}
#' (default 10) and at most \code{max.iter} (default 1000) iterations are used.
#' There is a warning if the algorithm did not converge. These arguments can be
#' supplied in \code{...}. The number of \code{iterations} and whether the
#' algorithm \code{converged} are returned. Note that variational Bayes with
#' \code{cov.method = "FPCA"} underestimates the uncertainty: credible bounds
#' can be much narrower than those of the Gibbs sampler, in particular with
#' random intercepts.
#'
#' With random intercepts, \code{Yhat} contains the fixed effects plus the random
#' intercept of the subject. It is the same for all curves of a subject if the
#' covariates do not vary within subjects.
#'
#' @references
#' Goldsmith, J., Kitago, T. (2016).
#' Assessing Systematic Effects of Stroke on Motor Control using Hierarchical
#' Function-on-Scalar Regression. \emph{Journal of the Royal Statistical Society:
#' Series C}, 65 215-236.
#'
#' @return A list of class \code{"fosr"} returned by the selected fitting
#'   function. See the individual fitting functions for details.
#' @author Jeff Goldsmith \email{ajg2202@@cumc.columbia.edu}
#' @export
#'
#' @examples
#'
#' \dontrun{
#'
#' library(reshape2)
#' library(dplyr)
#' library(ggplot2)
#'
#' ##### Cross-sectional real-data examples #####
#'
#' ## organize data
#' data(DTI)
#' DTI = subset(DTI, select = c(cca, case, pasat))
#' DTI = DTI[complete.cases(DTI),]
#' DTI$gender = factor(sample(c("male","female"), dim(DTI)[1], replace = TRUE))
#' DTI$status = factor(sample(c("RRMS", "SPMS", "PPMS"), dim(DTI)[1], replace = TRUE))
#'
#' ## fit models
#' default = bayes_fosr(cca ~ pasat, data = DTI)
#' VB = bayes_fosr(cca ~ pasat, data = DTI, Kp = 4, Kt = 10)
#' Gibbs = bayes_fosr(cca ~ pasat, data = DTI, Kt = 10, est.method = "Gibbs", cov.method = "Wishart",
#'                    N.iter = 500, N.burn = 200)
#' OLS = bayes_fosr(cca ~ pasat, data = DTI, Kt = 10, est.method = "OLS")
#' GLS = bayes_fosr(cca ~ pasat, data = DTI, Kt = 10, est.method = "GLS")
#'
#' ## plot results
#' models = c("default", "VB", "Gibbs", "OLS", "GLS")
#' intercepts = sapply(models, function(u) get(u)$beta.hat[1,])
#' slopes = sapply(models, function(u) get(u)$beta.hat[2,])
#'
#' plot.dat = melt(intercepts); colnames(plot.dat) = c("grid", "method", "value")
#' ggplot(plot.dat, aes(x = grid, y = value, group = method, color = method)) +
#'    geom_path() + theme_bw()
#'
#' plot.dat = melt(slopes); colnames(plot.dat) = c("grid", "method", "value")
#' ggplot(plot.dat, aes(x = grid, y = value, group = method, color = method)) +
#'    geom_path() + theme_bw()
#'
#' ## fit a model with an interaction
#' fosr.dti.interaction = bayes_fosr(cca ~ pasat*gender, data = DTI, Kp = 4, Kt = 10)
#'
#'
#' ##### Longitudinal real-data examples #####
#'
#' data(DTI2)
#' class(DTI2$cca) = class(DTI2$cca)[-1]
#' DTI2 = subset(DTI2, select = c(cca, id, pasat))
#' DTI2 = DTI2[complete.cases(DTI2),]
#'
#' default = bayes_fosr(cca ~ pasat + re(id), data = DTI2)
#' VB = bayes_fosr(cca ~ pasat + re(id), data = DTI2, Kt = 10, cov.method = "Wishart")
#'
#' }
#'
bayes_fosr = function(
  formula,
  data = NULL,
  est.method = "VB",
  cov.method = "FPCA",
  ...
) {
  tf <- terms.formula(formula, specials = "re")
  trmstrings <- attr(tf, "term.labels")
  specials <- attr(tf, "specials") # if there are no random effects this will be NULL
  where.re <- specials$re - 1
  ranef = length(where.re)

  if (ranef == 0 & est.method == "GLS") {
    ret = gls_cs(formula = formula, data = data, ...)
  } else if (ranef == 0 & est.method == "OLS") {
    ret = ols_cs(formula = formula, data = data, ...)
  } else if (ranef == 0 & est.method == "VB" & cov.method == "FPCA") {
    ret = vb_cs_fpca(formula = formula, data = data, ...)
  } else if (ranef == 0 & est.method == "VB" & cov.method == "Wishart") {
    ret = vb_cs_wish(formula = formula, data = data, ...)
  } else if (ranef == 0 & est.method == "Gibbs" & cov.method == "FPCA") {
    ret = gibbs_cs_fpca(formula = formula, data = data, ...)
  } else if (ranef == 0 & est.method == "Gibbs" & cov.method == "Wishart") {
    ret = gibbs_cs_wish(formula = formula, data = data, ...)
  } else if (ranef == 1 & est.method == "VB" & cov.method == "FPCA") {
    ret = vb_mult_fpca(formula = formula, data = data, ...)
  } else if (ranef == 1 & est.method == "VB" & cov.method == "Wishart") {
    ret = vb_mult_wish(formula = formula, data = data, ...)
  } else if (ranef == 1 & est.method == "Gibbs" & cov.method == "FPCA") {
    ret = gibbs_mult_fpca(formula = formula, data = data, ...)
  } else if (ranef == 1 & est.method == "Gibbs" & cov.method == "Wishart") {
    ret = gibbs_mult_wish(formula = formula, data = data, ...)
  } else {
    stop(
      "The combination of estimation method and covariance structure you specified is not yet implemented."
    )
  }

  ret
}

#' Data for the multilevel fitting functions of bayes_fosr()
#'
#' Rows with missing values in the response, the covariates or the grouping
#' variable are dropped. The remaining rows are sorted into contiguous blocks of
#' subjects, in the order of the levels of the grouping variable.
#'
#' @param formula Model formula with one `re()` term.
#' @param data Data frame, list or environment with the variables, or `NULL`.
#' @returns A list with the response matrix `Y`, the fixed effects design `X`,
#'   the indicator matrix `Z` of the subjects (columns) and the subject number
#'   `subject` of the sorted rows; the row of the sorted data for each row of the
#'   input (`rows`, `NA` if it was dropped) and the row names of the input
#'   (`row_names`), see `restore_rows()`; the `terms` of the fixed effects and
#'   their model frame `frame` with all rows of the input.
#' @noRd
multilevel_data <- function(formula, data) {
  tf <- terms.formula(formula, specials = "re")
  where.re <- attr(tf, "specials")$re - 1
  if (length(where.re) != 1) {
    stop("The formula must contain exactly one random intercept re().")
  }
  frame <- model.frame(tf[-where.re], data = data, na.action = stats::na.pass)
  terms <- attr(frame, "terms")

  re_call <- match.call(re, str2lang(attr(tf, "term.labels")[where.re]))
  group <- paste(deparse(re_call$x), collapse = " ")
  id_data <- if (is.data.frame(data)) {
    data
  } else {
    stats::get_all_vars(as.formula(paste("~", group), environment(formula)), data)
  }
  Z <- random_intercept_design(group, id_data)
  if (nrow(Z) != nrow(frame)) {
    stop("Variable lengths differ (found for the grouping variable in re()).")
  }

  complete <- complete.cases(frame) & rowSums(Z) > 0
  if (!any(complete)) stop("There are no rows without missing values.")
  used <- frame[complete, , drop = FALSE]
  attr(used, "terms") <- terms
  Z <- Z[complete, , drop = FALSE]
  Z <- Z[, colSums(Z) > 0, drop = FALSE]
  subject <- max.col(Z, ties.method = "first")
  index <- order(subject)
  rows <- rep(NA_integer_, length(complete))
  rows[complete] <- order(index)
  list(
    Y = model.response(used, "numeric")[index, , drop = FALSE],
    X = model.matrix(terms, used)[index, , drop = FALSE],
    Z = Z[index, , drop = FALSE],
    subject = subject[index],
    rows = rows,
    row_names = row.names(frame),
    terms = terms,
    frame = frame
  )
}

#' Rows of a result in the order of the input data
#'
#' @param x Matrix with rows as in `design$Y`.
#' @param design List returned by `multilevel_data()`.
#' @returns Matrix with one row for each row of the input, `NA` for those that
#'   were not used in the fit.
#' @noRd
restore_rows <- function(x, design) {
  x <- x[design$rows, , drop = FALSE]
  if (!is.null(rownames(x))) rownames(x) <- design$row_names
  x
}

#' Between- and within-subject parts of a fixed effects design
#'
#' The Wishart fitters use the hierarchically centred form of the model
#' `Y_ij = x_ij'beta + b_i + e_ij`, i.e. `Y_ij = m_i + (x_ij - x_i)'beta + e_ij`
#' for the subject-level curves `m_i ~ N(x_i'beta, .)` with subject means `x_i`.
#' As the deviations `x_ij - x_i` sum to zero for each subject, they do not enter
#' the update of `m_i`. They are exactly zero for covariates that are constant
#' within subjects.
#'
#' @param X Fixed effects design matrix with one row per curve.
#' @param subject Integer vector with the number of the subject of each row.
#' @returns A list with the subject means `between` (one row per subject) and the
#'   deviations `within` (one row per curve).
#' @noRd
split_design <- function(X, subject) {
  first <- X[match(seq_len(max(subject)), subject), , drop = FALSE]
  # differences to the first row, so that constant covariates have no
  # rounding errors
  X <- X - first[subject, , drop = FALSE]
  means <- rowsum(X, subject) / tabulate(subject)
  list(between = first + means, within = X - means[subject, , drop = FALSE])
}

#' Sum of posterior covariances of linear combinations of coefficient vectors
#'
#' For a matrix `B` of spline coefficients (one column for each fixed effect) and
#' a design matrix `X` with rows `x_i`, the variational updates of variance
#' parameters contain the sum over `i` of `Var(B x_i)`. The covariances between
#' the coefficients of different fixed effects are needed for this.
#'
#' @param sigma Covariance matrix of `as.vector(B)`.
#' @param XtX The cross product of `X`.
#' @returns A square matrix with `nrow(B)` rows.
#' @noRd
sum_var_coef <- function(sigma, XtX) {
  p <- ncol(XtX)
  K <- ncol(sigma) / p
  ret <- matrix(0, K, K)
  for (k in seq_len(p)) {
    for (l in seq_len(p)) {
      ret <- ret +
        XtX[k, l] * sigma[seq_len(K) + K * (k - 1), seq_len(K) + K * (l - 1)]
    }
  }
  ret
}

#' Largest change of the state of a VB algorithm in one iteration
#'
#' @param new,old Lists of numeric vectors or matrices; `old` is `NULL` in the
#'   first iteration.
#' @returns A number.
#' @noRd
vb_change <- function(new, old) {
  if (is.null(old)) return(Inf)
  max(abs(unlist(new) - unlist(old)))
}

warn_not_converged <- function(iter) {
  warning(
    "The VB algorithm did not converge in ", iter, " iterations. ",
    "Consider increasing max.iter.",
    call. = FALSE
  )
}

#' Joint update of all mean parameters in the FPCA variational algorithms
#'
#' Separate updates of the variational means of fixed effects, random effects and
#' scores converge very slowly if e.g. the variance between subjects is large.
#' For given FPCs and variances, their fixed point is the solution of one linear
#' system, `Y_ij = Theta (B x_ij + b_i) + psi' c_ij + e_ij` with Gaussian priors
#' for `B`, `b_i` and `c_ij`. It is computed here by eliminating `c_ij` and `b_i`.
#'
#' @param Y,X Response and fixed effects design with one row per curve.
#' @param Theta,P Spline basis functions (columns) and penalty matrix.
#' @param prec Expected residual precision.
#' @param prec.BW,prec.BZ Expected precisions of the coefficients of the fixed
#'   effects and the random effects.
#' @param psi FPCs (rows).
#' @param sigma.C Variational covariance of the scores of a curve.
#' @param subject Subject of each row, 1, 2, ..., or `NULL`.
#' @returns A list with the scores `C` and the coefficients `BZ` (`NULL` without
#'   random effects). The update of the fixed effects follows from these.
#' @noRd
vb_joint_means <- function(
  Y,
  X,
  Theta,
  P,
  prec,
  prec.BW,
  psi,
  sigma.C,
  subject = NULL,
  prec.BZ = NULL
) {
  p <- ncol(X)
  K <- ncol(Theta)
  # precision of a curve after elimination of the scores
  tM <- prec * (t(Theta) - prec * t(Theta) %*% t(psi) %*% sigma.C %*% psi)
  G <- tM %*% Theta
  lhs <- crossprod(X) %x% G + diag(prec.BW, p, p) %x% P
  rhs <- as.vector(tM %*% crossprod(Y, X))
  if (!is.null(subject)) {
    n <- tabulate(subject)
    sum_X <- rowsum(X, subject)
    sum_Y <- tM %*% t(rowsum(Y, subject))
    sigma.BZ <- lapply(n, function(n_i) solve(n_i * G + prec.BZ * P))
    for (i in seq_along(n)) {
      cross <- sum_X[i, , drop = FALSE] %x% G
      lhs <- lhs - t(cross) %*% sigma.BZ[[i]] %*% cross
      rhs <- rhs - t(cross) %*% sigma.BZ[[i]] %*% sum_Y[, i]
    }
  }
  BW <- matrix(solve(lhs, rhs), K, p)
  resid <- Y - X %*% t(BW) %*% t(Theta)
  BZ <- NULL
  if (!is.null(subject)) {
    BZ <- vapply(
      seq_along(n),
      function(i) {
        drop(sigma.BZ[[i]] %*% (sum_Y[, i] - G %*% BW %*% sum_X[i, ]))
      },
      numeric(K)
    )
    resid <- resid - t(BZ)[subject, , drop = FALSE] %*% t(Theta)
  }
  list(C = prec * resid %*% t(psi) %*% sigma.C, BZ = BZ)
}

#' Rescale scores and FPCs in the FPCA variational algorithms
#'
#' `C %*% psi` does not change if the scores `C` are multiplied by `t(R)` and the
#' FPCs by the inverse. The algorithms change this scale very slowly. This
#' computes the `R` that maximizes the variational lower bound, so that the fixed
#' point of the algorithm does not change (parameter expansion).
#'
#' @param C,sigma.C Variational means (one row per curve) and covariance matrix of
#'   the scores.
#' @param Bpsi,sigma.Bpsi Variational means (one column per FPC) and covariance
#'   matrix of the spline coefficients of the FPCs.
#' @param P Penalty matrix.
#' @param prec.Bpsi Expected precisions of the FPC coefficients.
#' @returns A list with the rescaled `C` and `Bpsi`, and the matrix `R`.
#' @noRd
vb_rescale_fpc <- function(C, sigma.C, Bpsi, sigma.Bpsi, P, prec.Bpsi) {
  n <- nrow(C)
  K <- nrow(Bpsi)
  Kp <- ncol(Bpsi)
  # expected cross products of the scores and penalized ones of the FPCs
  S <- crossprod(C) + n * sigma.C
  Q <- t(Bpsi) %*% P %*% Bpsi
  for (k in seq_len(Kp)) {
    for (l in seq_len(Kp)) {
      block <- sigma.Bpsi[seq_len(K) + K * (k - 1), seq_len(K) + K * (l - 1)]
      Q[k, l] <- Q[k, l] + sum(P * block)
    }
  }
  bound <- function(R) {
    R <- matrix(R, Kp)
    if (det(R) <= 0) return(-1e100)
    inv <- solve(R)
    (n - K) * log(det(R)) -
      0.5 * sum(S * crossprod(R)) -
      0.5 * sum(prec.Bpsi * diag(t(inv) %*% Q %*% inv))
  }
  gradient <- function(R) {
    R <- matrix(R, Kp)
    inv <- solve(R)
    as.vector(
      (n - K) * t(inv) -
        R %*% S +
        t(inv) %*% Q %*% inv %*% diag(prec.Bpsi, Kp, Kp) %*% t(inv)
    )
  }
  opt <- stats::optim(
    as.vector(diag(Kp)),
    bound,
    gradient,
    method = "BFGS",
    control = list(fnscale = -1, reltol = 1e-14, maxit = 200)
  )
  R <- matrix(opt$par, Kp)
  list(C = C %*% t(R), Bpsi = Bpsi %*% solve(R), R = R)
}

###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
