#--------------------- Functions for Testing Monotonicity ---------------------#

#-------------------- Helper Functions for pval_iv_m_jb() ---------------------#

#' Generate the transformed outcomes for testing monotonicity
#'
#' @inheritParams pval_iv_m
#'
#' @return An \eqn{n \times 1} vector.
#' @noRd
transform_outcome_iv_m <- function(D) {
  W <- -D
  return(W)
}

#' Check the validity of the input of `pval_iv_m()`
#'
#' @inheritParams pval_iv_m
#'
#' @noRd
check_input_pval_iv_m <- function(Z, D, stat.null, Z.perm, nperm) {
  if (is.null(Z) || !is.numeric(Z)) {
    stop("`Z` must be a numeric vector for the instrument.")
  }
  if (anyNA(Z)) {
    stop("`Z` must not contain missing values.")
  }
  if (!all(Z %in% c(0, 1))) {
    stop("`Z` must contain only 0s and 1s.")
  }
  if (sum(Z == 1) == 0 || sum(Z == 0) == 0) {
    stop("`Z` must contain at least one unit assigned to treatment (1) and one to control (0).")
  }

  if (is.null(D) || !is.numeric(D)) {
    stop("`D` must be a numeric vector for the treatment.")
  }
  if (anyNA(D)) {
    stop("`D` must not contain missing values.")
  }
  if (!all(D %in% c(0, 1))) {
    stop("`D` must contain only 0s and 1s.")
  }
  if (sum(D == 1) == 0 || sum(D == 0) == 0) {
    stop("`D` must contain at least one treated (1) and one control (0) unit.")
  }
  if (length(D) != length(Z)) {
    stop("`D` and `Z` must have the same length.")
  }

  if (!is.null(stat.null) && !is.numeric(stat.null)) {
    stop("`stat.null` must be a numeric vector or NULL.")
  }

  if (!is.null(Z.perm)) {
    if (!is.matrix(Z.perm) || !is.numeric(Z.perm) || !all(Z.perm %in% c(0, 1))) {
      stop("`Z.perm` must be a numeric 0/1 matrix or NULL.")
    }
  }

  if (!is.numeric(nperm) || length(nperm) != 1 || !is.finite(nperm) || nperm < 1) {
    stop("`nperm` must be a single positive integer.")
  }
}

#------------------------------ Main Functions --------------------------------#

#' Randomization test for monotonicity
#' Approach 1: generate transformed outcomes, then apply joint bounded null `pval_jb()`.
#'
#' @inheritParams pval_iv_m
#'
#' @return The p-value for testing monotonicity.
#' @noRd
pval_iv_m_jb <- function(Z, D, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  # Generate transformed outcomes
  W <- transform_outcome_iv_m(D = D)
  pval <- pval_jb(
    Z = Z, Y.mat = W, c = 0, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  return(pval)
}

#' Randomization test for monotonicity
#'
#' @param Z Instrument (\eqn{n \times 1} vector).
#' @param D Treatment (\eqn{n \times 1} vector).
#' @param stat.null An \eqn{nperm \times 1} vector whose empirical distribution
#' approximates the randomization distribution of the test statistic.
#' * if `stat.null = NULL` (default), the function will calculate it internally.
#' @param Z.perm An \eqn{n \times nperm} matrix that specifies the permuted assignments
#' for approximating the null distribution of the test statistic.
#' * if `Z.perm = NULL` (default), the function will calculate it internally.
#' @param nperm A positive integer that specifies the number of permutations to
#' approximate the randomization distribution of the test statistic.
#'
#' @return The p-value for testing monotonicity.
#' @examples
#' Z <- c(1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
#' D <- c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
#' pval_iv_m(Z, D, stat.null = NULL, Z.perm = NULL, nperm = 10^4)
#' @export
pval_iv_m <- function(Z, D, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  check_input_pval_iv_m(
    Z = Z, D = D, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  pval <- pval_iv_m_jb(
    Z = Z, D = D, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  return(pval)
}
