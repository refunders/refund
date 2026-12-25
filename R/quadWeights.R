#' Compute quadrature weights
#'
#' Utility function for numerical integration on a (possibly non-equidistant)
#' grid: \eqn{\int f(t) dt \approx \sum_j w_j f(t_j)}.
#'
#' This is the single implementation of the trapezoidal rule in \pkg{refund}:
#' it is used by \code{\link{fpca.sc}}, \code{\link{mfpca.sc}},
#' \code{\link{mfpca.face}}, the variational Bayes FPCA functions, the
#' cross-validation criterion of \code{\link{fosr}}, and, via
#' \code{\link{compute_integration_weights}}, by
#' \code{integration = "trapezoidal"} in \code{\link{ff}}, \code{\link{sff}},
#' \code{\link{lf}}, \code{\link{af}} and \code{\link{lf.vd}}.
#'
#' \code{method = "trapezoidal"} gives the composite trapezoidal rule, with
#' weights \eqn{(t_2 - t_1)/2}, \eqn{(t_{j+1} - t_{j-1})/2} and
#' \eqn{(t_D - t_{D-1})/2}, which sum to \eqn{t_D - t_1}.
#'
#' \code{method = "midpoint"} is, despite its name, a right-endpoint Riemann
#' sum with weights \eqn{(0, t_2 - t_1, \dots, t_D - t_{D-1})}, which also sum
#' to \eqn{t_D - t_1}. It is \emph{not} the same rule as
#' \code{integration = "riemann"} in \code{\link{ff}}, \code{\link{lf}} etc.,
#' whose first weight is the mean grid spacing instead of zero (see
#' \code{\link{compute_integration_weights}}). Because its first weight is
#' zero it cannot be used for the weighted eigendecompositions in
#' \code{\link{fpca.sc}} and \code{\link{mfpca.sc}}. Simpson's rule is only
#' available in \code{\link{compute_integration_weights}}.
#'
#' @param argvals function arguments: a numeric vector of at least two
#'   increasing values.
#' @param method quadrature method. Can be either \code{"trapezoidal"} or
#'   \code{"midpoint"}.
#' @return a vector of quadrature weights for the points supplied in \code{argvals}.
#' @author Clara Happ, with modifications by Philip Reiss
#' @keywords internal
quadWeights <- function(argvals, method = "trapezoidal") {
  D <- length(argvals)
  if (D < 2) {
    stop("function quadWeights: need at least two <argvals>")
  }
  ret <- switch(
    method,
    trapezoidal = if (D == 2) {
      rep(1 / 2 * (argvals[2] - argvals[1]), 2)
    } else {
      1 /
        2 *
        c(
          argvals[2] - argvals[1],
          argvals[3:D] - argvals[1:(D - 2)],
          argvals[D] - argvals[D - 1]
        )
    },
    midpoint = c(0, diff(argvals)),
    stop(
      "function quadWeights: choose either trapezoidal or midpoint quadrature rule"
    )
  )

  return(ret)
}
