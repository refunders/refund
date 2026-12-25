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

###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
###############################################################
