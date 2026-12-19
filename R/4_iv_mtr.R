#------------- Functions for Testing Monotone Treatment Response --------------#

#------------------- Helper Functions for pval_iv_mtr_jb() --------------------#

#' Generate the transformed outcomes for testing monotone treatment response
#'
#' @inheritParams pval_iv_mtr
#'
#' @return An \eqn{n \times 1} vector.
#' @noRd
transform_outcome_iv_mtr <- function(Y) {
  W <- -Y
  return(W)
}

#' Check the validity of the input of `pval_iv_mtr()`
#'
#' @inheritParams pval_iv_mtr
#'
#' @noRd
check_input_pval_iv_mtr <- function(Z, Y, stat.null, Z.perm, nperm) {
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

  if (is.null(Y) || !is.numeric(Y)) {
    stop("`Y` must be a numeric vector for the outcome.")
  }
  if (anyNA(Y)) {
    stop("`Y` must not contain missing values.")
  }
  if (length(Y) != length(Z)) {
    stop("`Y` and `Z` must have the same length.")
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

#' Randomization test for monotone treatment response
#' Approach 1: generate transformed outcomes, then apply joint bounded null `pval_jb()`.
#'
#' @inheritParams pval_iv_mtr
#'
#' @return The p-value for testing monotone treatment response.
#' @noRd
pval_iv_mtr_jb <- function(Z, Y, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  # Generate transformed outcomes
  W <- transform_outcome_iv_mtr(Y = Y)
  pval <- pval_jb(
    Z = Z, Y.mat = W, c = 0, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  return(pval)
}

#' Randomization test for monotone treatment response
#'
#' @param Z Instrument (\eqn{n \times 1} vector).
#' @param Y Outcome (\eqn{n \times 1} vector).
#' @param stat.null An \eqn{nperm \times 1} vector whose empirical distribution
#' approximates the randomization distribution of the test statistic.
#' * if `stat.null = NULL` (default), the function will calculate it internally.
#' @param Z.perm An \eqn{n \times nperm} matrix that specifies the permuted assignments
#' for approximating the null distribution of the test statistic.
#' * if `Z.perm = NULL` (default), the function will calculate it internally.
#' @param nperm A positive integer that specifies the number of permutations to
#' approximate the randomization distribution of the test statistic.
#'
#' @return The p-value for testing monotone treatment response.
#' @examples
#' Z <- c(1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
#' Y <- c(4, 4, 4, 4, 6, 6, 0, 2, 2, 2, 3, 3)
#' pval_iv_mtr(Z, Y, stat.null = NULL, Z.perm = NULL, nperm = 10^4)
#' @export
pval_iv_mtr <- function(Z, Y, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  check_input_pval_iv_mtr(
    Z = Z, Y = Y, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  pval <- pval_iv_mtr_jb(
    Z = Z, Y = Y, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  return(pval)
}
