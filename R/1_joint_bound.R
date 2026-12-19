#----------------- Functions for Testing Joint Bounded Null -------------------#

#---------------------- Helper Functions for pval_jb() ------------------------#

#' Calculate the test statistic for joint bounded null
#'
#' `test_stat_jb()` calculates generalized difference-in-means test statistics.
#'
#' @inheritParams pval_jb
#'
#' @return A scalar.
#' @noRd
test_stat_jb <- function(Z, Y.mat) {
  Y.mat <- as.matrix(Y.mat)
  # Approach 1:
  stat <- test_stat_jb_multiple(Z.perm = matrix(Z, ncol = 1), Y.mat = Y.mat)
  # Approach 2:
  # stat <- max(colMeans(Y.mat[Z == 1, , drop = FALSE]) - colMeans(Y.mat[Z == 0, , drop = FALSE]))
  return(stat)
}

#' Calculate the test statistic for multiple assignments at once
#'
#' `test_stat_jb_multiple()` computes the maximum difference-in-means statistic
#' across \eqn{J} outcomes for each of \eqn{nperm} treatment assignments.
#'
#' @inheritParams pval_jb
#'
#' @return An \eqn{nperm \times 1} vector.
#' @noRd
test_stat_jb_multiple <- function(Z.perm, Y.mat) {
  Y.mat <- as.matrix(Y.mat)
  n <- nrow(Y.mat)
  # number of treated/control units under each assignment
  n1 <- colSums(Z.perm) # number of treated units under each assignment (nperm x 1 vector)
  n0 <- n - n1 # number of control units under each assignment (nperm x 1 vector)

  total_sum <- colSums(Y.mat) # total outcome sum (J x 1 vector)
  treated_sum <- crossprod(Y.mat, Z.perm) # treated outcome sum (J x nperm matrix)

  # Calculate scaled differences in means
  dim.scaled <- n * treated_sum - outer(total_sum, n1) # J x nperm matrix
  stat.vec <- apply(dim.scaled, 2, max) / (n0 * n1) # nperm x 1 vector
  return(stat.vec)
}

#' Generate treatment assignments from a completely randomized experiment
#'
#' `assign_CRE()` draws `nperm` independent assignments, each assigning
#' exactly `m` of `n` units to treatment.
#'
#' @param n A positive integer that specifies the number of units.
#' @param m A positive integer that specifies the number of treated units.
#' @inheritParams pval_jb
#'
#' @return An \eqn{n \times nperm} matrix.
#' @examples
#' assign_CRE(n = 5, m = 3, nperm = 10^4)
#' @noRd
assign_CRE <- function(n, m, nperm) {
  Z.perm <- matrix(0, nrow = n, ncol = nperm)
  for (iter in 1:nperm) {
    Z.perm[sample.int(n, m), iter] <- 1
  }
  return(Z.perm)
}

#' Generate randomization distribution of the test statistic
#'
#' `null_dist_jb()` generates the null distribution of the generalized difference-in-means
#' test statistic for an experiment with `m` treated out of `n` units.
#'
#' @param n A positive integer that specifies the number of units.
#' @param m A positive integer that specifies the number of treated units.
#' @inheritParams pval_jb
#'
#' @return An \eqn{nperm \times 1} vector.
#'
#' @examples
#' Y.mat <- cbind(Y1 = c(2, 4, 3, 1, 0), Y2 = c(4, 8, 5, 3, 9))
#' null_dist_jb(n = 5, m = 3, Y.mat = Y.mat, Z.perm = NULL, nperm = 10^4)
#' @noRd
null_dist_jb <- function(n, m, Y.mat, Z.perm = NULL, nperm = 10^4) {
  Y.mat <- as.matrix(Y.mat)
  # Generate the Z.perm matrix
  if (is.null(Z.perm)) {
    Z.perm <- assign_CRE(n, m, nperm)
  }
  nperm <- ncol(Z.perm)

  # Approach 1:
  stat.null <- test_stat_jb_multiple(Z.perm = Z.perm, Y.mat = Y.mat)
  # Approach 2:
  # stat.null <- rep(NA, nperm)
  # for(iter in 1:nperm){
  #   stat.null[iter] <- test_stat_jb(Z = Z.perm[, iter], Y.mat = Y.mat)
  # }
  return(stat.null)
}

#' Check the validity of the input of `pval_jb()`
#'
#' @inheritParams pval_jb
#'
#' @noRd
check_input_pval_jb <- function(Z, Y.mat, c, stat.null, Z.perm, nperm) {
  if (is.null(Z) || !is.numeric(Z)) {
    stop("`Z` must be a numeric vector for the treatment.")
  }
  if (anyNA(Z)) {
    stop("`Z` must not contain missing values.")
  }
  if (!all(Z %in% c(0, 1))) {
    stop("`Z` must contain only 0s and 1s.")
  }
  if (sum(Z == 1) == 0 || sum(Z == 0) == 0) {
    stop("`Z` must contain at least one treated (1) and one control (0) unit.")
  }

  Y.mat <- as.matrix(Y.mat)
  if (!is.numeric(Y.mat) || anyNA(Y.mat)) {
    stop("`Y.mat` must be numeric and must not contain missing values.")
  }
  if (nrow(Y.mat) != length(Z)) {
    stop("`Y.mat` and `Z` must have the same number of units.")
  }

  if (!is.numeric(c) || anyNA(c)) {
    stop("`c` must be numeric and must not contain missing values.")
  }
  if (length(c) != 1 && !(NROW(c) == length(Z) && NCOL(c) == ncol(Y.mat))) {
    stop("`c` must be a scalar or an n x J matrix.")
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

#' Randomization test for joint bounded null hypotheses
#'
#' `pval_jb()` tests \eqn{H_0: \tau_i^{(j)} \leq c_{ij}}
#' for all units \eqn{i} and outcomes \eqn{j = 1, \ldots, J}.
#'
#' @param Z Treatment (\eqn{n \times 1} vector).
#' @param Y.mat Multiple outcomes (\eqn{n \times J} dataframe/matrix/vector).
#' @param c A scalar or \eqn{n \times J} matrix that specifies the joint bounded null hypotheses.
#' @param stat.null An \eqn{nperm \times 1} vector whose empirical distribution
#' approximates the randomization distribution of the test statistic.
#' * if `stat.null = NULL` (default), the function will calculate it internally.
#' @param Z.perm An \eqn{n \times nperm} matrix that specifies the permuted assignments
#' for approximating the null distribution of the test statistic.
#' * if `Z.perm = NULL` (default), the function will calculate it internally.
#' @param nperm A positive integer that specifies the number of permutations to
#' approximate the randomization distribution of the test statistic.
#'
#' @return The p-value for testing the specified joint bounded null hypotheses of interest.
#' @export
pval_jb <- function(Z, Y.mat, c = 0, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  check_input_pval_jb(
    Z = Z, Y.mat = Y.mat, c = c, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  Y.mat <- as.matrix(Y.mat)
  n <- length(Z) # number of observations
  n1 <- sum(Z) # number of treated units

  # Impute the control potential outcomes if null hypothesis H0: tau = c is true
  Y0.mat.imp <- Y.mat - Z * c

  # Calculate the test statistic for each treatment assignment permutation
  # As nperm -> infinity, stat.null can approximate to the null distribution G0()
  if (is.null(stat.null)) {
    stat.null <- null_dist_jb(n, n1, Y.mat = Y0.mat.imp, Z.perm = Z.perm, nperm = nperm)
  }

  # Calculate the observed test statistic
  stat.obs <- test_stat_jb(Z = Z, Y.mat = Y0.mat.imp)

  pval <- mean(stat.null >= stat.obs)
  return(pval)
}
