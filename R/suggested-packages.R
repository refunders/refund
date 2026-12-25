#' Stop with an informative message if a suggested package is not installed
#'
#' @param pkg Name of the package.
#' @param what What the package is needed for, completes "needed for ...".
#' @returns `TRUE`, invisibly.
#' @noRd
check_suggested <- function(pkg, what) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "Package \"", pkg, "\" is needed for ", what, ". ",
      "Please install it, e.g. with install.packages(\"", pkg, "\").",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Block-diagonal matrix
#'
#' Dimnames are kept if all blocks have them.
#'
#' @param ... Matrices, possibly with zero rows and columns.
#' @returns A dense matrix.
#' @noRd
block_diag <- function(...) {
  Reduce(
    function(a, b) {
      out <- matrix(0, nrow(a) + nrow(b), ncol(a) + ncol(b))
      out[seq_len(nrow(a)), seq_len(ncol(a))] <- a
      out[nrow(a) + seq_len(nrow(b)), ncol(a) + seq_len(ncol(b))] <- b
      if (!is.null(dimnames(a)) && !is.null(dimnames(b))) {
        dimnames(out) <- Map(c, dimnames(a), dimnames(b))
      }
      out
    },
    list(...)
  )
}

#' Design matrix of a random intercept
#'
#' @param group Grouping factor: variable name (or interaction `"a:b"`), as a
#'   character string.
#' @param data Data frame containing the grouping variables.
#' @returns Indicator matrix with one column for each observed level.
#'   Rows with a missing grouping factor are zero.
#' @noRd
random_intercept_design <- function(group, data) {
  group <- parse(text = group)[[1]]
  for (v in intersect(all.vars(group), names(data))) {
    data[[v]] <- as.factor(data[[v]])
  }
  id <- droplevels(as.factor(eval(group, data)))
  Z <- matrix(
    0,
    nrow = length(id),
    ncol = nlevels(id),
    dimnames = list(row.names(data), levels(id))
  )
  Z[cbind(seq_along(id), as.integer(id))] <- 1
  Z
}

#' Subject of each row of a random intercept design
#'
#' @param Z Indicator matrix from `random_intercept_design()`.
#' @returns Integer vector: column of `Z` (level of the grouping factor) for
#'   each row.
#' @noRd
subject_index <- function(Z) {
  if (any(rowSums(Z) == 0)) {
    stop("Missing values in the grouping variable of re() are not allowed.")
  }
  max.col(Z, ties.method = "first")
}

#' Subject-level fixed effects design for the Wishart fitters
#'
#' @param X Fixed effects design matrix with one row per curve.
#' @param subject Integer vector from `subject_index()`.
#' @returns Matrix with one row per subject, in the order of the levels.
#' @noRd
subject_design <- function(X, subject) {
  Wi <- X[match(seq_len(max(subject)), subject), , drop = FALSE]
  if (any(X != Wi[subject, , drop = FALSE])) {
    warning(
      "Some covariates vary within subjects. With a Wishart prior, fixed ",
      "effects are modeled at the subject level and only the covariate values ",
      "in the first row of each subject are used.",
      call. = FALSE
    )
  }
  Wi
}
