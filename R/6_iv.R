#-------------------- Functions for Testing IV Validity -----------------------#

#--------------------- Helper Functions for pval_iv_jb() ----------------------#

#' Find the components of the test statistic for a combination of IV assumptions
#'
#' @param assumptions A character vector with elements among `"ER"`, `"M"`, `"MTR"`.
#'
#' @return A character vector with elements among `"er"`, `"m"`, `"er_m"`, `"mtr"`.
#' @noRd
components_iv <- function(assumptions) {
  comps <- c()
  if (all(c("ER", "M") %in% assumptions)) {
    comps <- c(comps, "er_m") # ER and M
  } else {
    if ("ER" %in% assumptions) {
      comps <- c(comps, "er") # ER
    }
    if ("M" %in% assumptions) {
      comps <- c(comps, "m") # M
    }
  }
  if ("MTR" %in% assumptions) {
    comps <- c(comps, "mtr") # MTR
  }
  return(comps)
}

#' Generate the transformed outcomes for a combination of IV assumptions
#'
#' @inheritParams pval_iv
#'
#' @return A matrix with \eqn{n} rows that collects the columns of every component.
#' @noRd
transform_outcome_iv <- function(Z, D, Y, assumptions, method.list) {
  comps <- components_iv(assumptions)
  W <- NULL
  if ("er" %in% comps) {
    W <- cbind(W, transform_outcome_iv_er(Z = Z, D = D, Y = Y, method.list = method.list))
  }
  if ("m" %in% comps) {
    W <- cbind(W, transform_outcome_iv_m(D = D))
  }
  if ("er_m" %in% comps) {
    W <- cbind(W, transform_outcome_iv_er_m(D = D, Y = Y, method.list = method.list))
  }
  if ("mtr" %in% comps) {
    W <- cbind(W, transform_outcome_iv_mtr(Y = Y))
  }
  return(W)
}

#------------------- Helper Functions for pval_iv_fast() ----------------------#

#' Calculate the test statistic for a combination of IV assumptions
#'
#' `test_stat_iv_fast()` returns the maximum of the test statistics of the components.
#'
#' @inheritParams pval_iv
#' @param Z.obs Observed instrument (\eqn{n \times 1} vector).
#'
#' @return A scalar.
#' @noRd
test_stat_iv_fast <- function(Z, D, Y, Z.obs, assumptions, method.list) {
  comps <- components_iv(assumptions)
  stat <- -Inf
  if ("er" %in% comps) {
    stat <- max(stat, test_stat_iv_er_fast(Z = Z, D = D, Y = Y, Z.obs = Z.obs, method.list = method.list))
  }
  if ("m" %in% comps) {
    stat <- max(stat, test_stat_jb(Z = Z, Y.mat = transform_outcome_iv_m(D = D)))
  }
  if ("er_m" %in% comps) {
    stat <- max(stat, test_stat_iv_er_m_fast(Z = Z, D = D, Y = Y, method.list = method.list))
  }
  if ("mtr" %in% comps) {
    stat <- max(stat, test_stat_jb(Z = Z, Y.mat = transform_outcome_iv_mtr(Y = Y)))
  }
  return(stat)
}

#' Generate randomization distribution of the test statistic for a combination of IV assumptions
#'
#' @param n A positive integer that specifies the number of units.
#' @param m A positive integer that specifies the number of instrumented units (Z = 1).
#' @param Z.obs Observed Instrument (\eqn{n \times 1} vector).
#' @inheritParams pval_iv
#'
#' @return An \eqn{nperm \times 1} vector.
#' @noRd
null_dist_iv_fast <- function(n, m, D, Y, Z.obs, assumptions, method.list,
                              Z.perm = NULL, nperm = 10^4) {
  # Generate the Z.perm matrix
  if (is.null(Z.perm)) {
    Z.perm <- assign_CRE(n, m, nperm)
  }
  nperm <- ncol(Z.perm)

  comps <- components_iv(assumptions)
  stat.null <- rep(-Inf, nperm)
  if ("er" %in% comps) {
    stat.null <- pmax(stat.null, null_dist_iv_er_fast(
      n = n, m = m, D = D, Y = Y, Z.obs = Z.obs, method.list = method.list, Z.perm = Z.perm, nperm = nperm
    ))
  }
  if ("m" %in% comps) {
    stat.null <- pmax(stat.null, test_stat_jb_multiple(
      Z.perm = Z.perm, Y.mat = transform_outcome_iv_m(D = D))
    )
  }
  if ("er_m" %in% comps) {
    stat.null <- pmax(stat.null, null_dist_iv_er_m_fast(
      n = n, m = m, D = D, Y = Y, method.list = method.list, Z.perm = Z.perm, nperm = nperm
    ))
  }
  if ("mtr" %in% comps) {
    stat.null <- pmax(stat.null, test_stat_jb_multiple(
      Z.perm = Z.perm, Y.mat = transform_outcome_iv_mtr(Y = Y))
    )
  }
  return(stat.null)
}

#' Randomization test for a combination of IV assumptions
#' Approach 1: generate transformed outcomes, then apply joint bounded null `pval_jb()`.
#'
#' @inheritParams pval_iv
#'
#' @return The p-value for testing a combination of assumptions.
#' @noRd
pval_iv_jb <- function(Z, D, Y, assumptions, method.list,
                       stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  # Generate transformed outcomes
  W <- transform_outcome_iv(
    Z = Z, D = D, Y = Y, assumptions = assumptions, method.list = method.list
  )
  pval <- pval_jb(
    Z = Z, Y.mat = W, c = 0, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  return(pval)
}

#' Randomization test for a combination of IV assumptions
#' Approach 2: combine the fast statistics of the components
#'
#' @inheritParams pval_iv
#'
#' @return The p-value for testing a combination of assumptions.
#' @noRd
pval_iv_fast <- function(Z, D, Y, assumptions, method.list,
                         stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  n <- length(Z) # number of units
  n1 <- sum(Z) # number of instrumented units
  if (is.null(stat.null)) {
    stat.null <- null_dist_iv_fast(
      n = n, m = n1, D = D, Y = Y, Z.obs = Z, assumptions = assumptions,
      method.list = method.list, Z.perm = Z.perm, nperm = nperm
    )
  }

  # Calculate the observed test statistic
  stat.obs <- test_stat_iv_fast(
    Z = Z, D = D, Y = Y, Z.obs = Z, assumptions = assumptions, method.list = method.list
  )

  pval <- mean(stat.null >= stat.obs)
  return(pval)
}

#' Check the validity of the input of `pval_iv()`
#'
#' @inheritParams pval_iv
#'
#' @noRd
check_input_pval_iv <- function(Z, D, Y, assumptions, fast, method.list, stat.null, Z.perm, nperm) {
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

  if (is.null(Y) || !is.numeric(Y)) {
    stop("`Y` must be a numeric vector for the outcome.")
  }
  if (anyNA(Y)) {
    stop("`Y` must not contain missing values.")
  }
  if (length(Y) != length(Z)) {
    stop("`Y` and `Z` must have the same length.")
  }

  if (length(assumptions) == 0 || !all(assumptions %in% c("ER", "M", "MTR"))) {
    stop("`assumptions` must contain one or more of 'ER', 'M', and 'MTR'.")
  }

  if (!(isTRUE(fast) || isFALSE(fast))) {
    stop("`fast` must be TRUE or FALSE.")
  }

  if (is.null(method.list) || !is.list(method.list) || is.null(method.list$name)) {
    stop("`method.list` must be a list with a `name` element.")
  }
  if (!(method.list$name %in% c("all", "evenly"))) {
    stop("`method.list$name` must be 'all' or 'evenly'.")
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

#' Randomization test for a combination of IV assumptions
#'
#' `pval_iv()` tests any combination of the exclusion restriction (`"ER"`),
#' monotonicity (`"M"`), and monotone treatment response (`"MTR"`).
#' The test statistic is the maximum of the test statistics of the chosen parts,
#' all evaluated on the same permuted assignments:
#' `"ER"` as in [pval_iv_er()],
#' `"M"` as in [pval_iv_m()],
#' `"MTR"` as in [pval_iv_mtr()].
#' `"ER"` and `"M"` together use the statistic of [pval_iv_er_m()], not the two parts separately.
#' @param Z Instrument (\eqn{n \times 1} vector).
#' @param D Treatment (\eqn{n \times 1} vector).
#' @param Y Outcome (\eqn{n \times 1} vector).
#' @param assumptions A character vector with one or more of `"ER"`, `"M"`, and `"MTR"`.
#' The default `c("ER", "M")` tests the validity of the IV model.
#' @param fast An indicator that specifies the choice of computing test statistic:
#' * `TRUE`: calculate cumulative sums over the sorted outcomes directly,
#' * `FALSE`: generate transformed outcomes, then apply joint bounded null `pval_jb()`.
#' @param method.list A list that specifies the choice of test statistic:
#' * `list(name = "evenly", a = 0, b = 5, L = 5)`: the evenly spaced grid statistic
#' with parameter `a = 0, b = 5, L = 5`, where `a` specifies the lower bound,
#' `b` specifies the upper bound, `L` specifies the number of subintervals.
#' * `list(name = "all")` (default): the statistic with all possible configurations.
#' @param stat.null An \eqn{nperm \times 1} vector whose empirical distribution
#' approximates the randomization distribution of the test statistic.
#' * if `stat.null = NULL` (default), the function will calculate it internally.
#' @param Z.perm An \eqn{n \times nperm} matrix that specifies the permuted assignments
#' for approximating the null distribution of the test statistic.
#' * if `Z.perm = NULL` (default), the function will calculate it internally.
#' @param nperm A positive integer that specifies the number of permutations to
#' approximate the randomization distribution of the test statistic.
#'
#' @return The p-value for testing a combination of IV assumptions.
#' @examples
#' Z <- c(1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
#' D <- c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
#' Y <- c(4, 4, 4, 4, 6, 6, 0, 2, 2, 2, 3, 3)
#' pval_iv(
#'   Z, D, Y, assumptions = c("ER", "M"), fast = TRUE, method.list = list(name = "all"),
#'   stat.null = NULL, Z.perm = NULL, nperm = 10^4
#' )
#' pval_iv(
#'   Z, D, Y, assumptions = c("ER", "M"), fast = FALSE, method.list = list(name = "all"),
#'   stat.null = NULL, Z.perm = NULL, nperm = 10^4
#' )
#' @export
pval_iv <- function(Z, D, Y, assumptions = c("ER", "M"), fast = TRUE,
                    method.list = list(name = "all"), stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  check_input_pval_iv(
    Z = Z, D = D, Y = Y, assumptions = assumptions, fast = fast,
    method.list = method.list, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  if (fast) {
    pval <- pval_iv_fast(
      Z = Z, D = D, Y = Y, assumptions = assumptions, method.list = method.list,
      stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
    )
  } else {
    pval <- pval_iv_jb(
      Z = Z, D = D, Y = Y, assumptions = assumptions, method.list = method.list,
      stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
    )
  }
  return(pval)
}
