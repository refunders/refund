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
