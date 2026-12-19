#---------------- Functions for Testing Exclusion Restriction -----------------#

#------------------- Helper Functions for pval_iv_er_jb() ---------------------#

#' Generate the transformed outcomes for testing exclusion restriction
#'
#' @inheritParams pval_iv_er
#'
#' @return An \eqn{n \times 4(|V| + 1)} matrix for \eqn{|V|} intervals:
#' the first \eqn{|V| + 1} columns are \eqn{W^{(1,1,V)}},
#' the second \eqn{|V| + 1} columns are \eqn{W^{(1,0,V)}},
#' the third \eqn{|V| + 1} columns are \eqn{W^{(0,1,V)}},
#' the fourth \eqn{|V| + 1} columns are \eqn{W^{(0,0,V)}}.
#' @noRd
transform_outcome_iv_er <- function(Z, D, Y, method.list) {
  grid <- make_grid(Y = Y, method.list = method.list)
  intervals <- make_intervals(grid = grid)
  # Add an interval that contains no observed outcome
  intervals <- rbind(intervals, c(lower = Inf, upper = Inf))

  YinV <- outer(Y, intervals[, "lower"], ">=") & outer(Y, intervals[, "upper"], "<=")
  W11 <- Z * D * YinV + (1 - Z) * (1 - D * (1 - YinV))
  W10 <- Z * (1 - D) * YinV + (1 - Z) * (1 - (1 - D) * (1 - YinV))
  W01 <- Z * D * (1 - YinV) + (1 - Z) * (1 - D * YinV)
  W00 <- Z * (1 - D) * (1 - YinV) + (1 - Z) * (1 - (1 - D) * YinV)
  W <- cbind(W11, W10, W01, W00)
  return(W)
}

#------------------ Helper Functions for pval_iv_er_fast() --------------------#

#' Compute the minimum and maximum weighted sum over given intervals
#'
#' `range_interval_sum()` calculates \eqn{\inf_V \sum_{i=1}^n Q_i 1\{Y_i \in V\}}
#' and \eqn{\sup_V \sum_{i=1}^n Q_i 1\{Y_i \in V\}},
#' where \eqn{V} ranges over all real intervals (`intervals = NULL`) or
#' over the rows of given `intervals`.
#' @param Y Outcome (\eqn{n \times 1} vector).
#' @param Q Weight (\eqn{n \times 1} vector).
#' @param intervals A matrix or `NULL`.
#'
#' @return A vector of two scalars.
#' @noRd
range_interval_sum <- function(Y, Q, intervals = NULL) {
  O <- order(Y)
  Y <- Y[O]
  Q <- Q[O]
  Qg <- as.numeric(tapply(Q, match(Y, unique(Y)), sum)) # collapse ties
  S <- c(0, cumsum(Qg))
  if (is.null(intervals)) {
    # all intervals
    return(c(min = min(S - cummax(S)), max = max(S - cummin(S)))) # empty set gives 0
  } else {
    # given intervals
    U <- unique(Y) # distinct Y, aligned with Qg
    upper <- findInterval(intervals[, 2], U) # number of distinct Y <= upper endpoint
    lower <- findInterval(intervals[, 1], U, left.open = TRUE) # number of distinct Y < lower endpoint
    return(c(
      min = min(0, S[upper + 1] - S[lower + 1]), # sum of Q over [intervals[k,1], intervals[k,2]], min over k
      max = max(0, S[upper + 1] - S[lower + 1]) # sum of Q over [intervals[k,1], intervals[k,2]], max over k
    ))
  }
}

#' Calculate the test statistic for exclusion restriction
#'
#' `test_stat_iv_er_fast()` calculates generalized difference-in-means test statistics.
#'
#' @inheritParams pval_iv_er
#' @param Z.obs Observed instrument (\eqn{n \times 1} vector).
#'
#' @return A scalar.
#' @noRd
test_stat_iv_er_fast <- function(Z, D, Y, Z.obs, method.list) {
  if (method.list$name == "evenly") {
    grid <- make_grid(Y = Y, method.list = method.list)
    intervals <- make_intervals(grid = grid)
  }
  if (method.list$name == "all") {
    intervals <- NULL
  }
  n1 <- sum(Z)
  n0 <- length(Z) - n1
  Q11_01 <- Z * D * n0 - (1 - Z) * D * n1
  Q10_00 <- Z * (1 - D) * n0 - (1 - Z) * (1 - D) * n1
  rng11_01 <- range_interval_sum(Y = Y, Q = Q11_01, intervals = intervals)
  rng10_00 <- range_interval_sum(Y = Y, Q = Q10_00, intervals = intervals)

  B11 <- (1 - Z.obs) * (1 - D)
  B10 <- (1 - Z.obs) * D
  B01 <- 1 - Z.obs * (1 - D)
  B00 <- 1 - Z.obs * D
  c11 <- sum(Z * B11) * n0 - sum((1 - Z) * B11) * n1
  c10 <- sum(Z * B10) * n0 - sum((1 - Z) * B10) * n1
  c01 <- sum(Z * B01) * n0 - sum((1 - Z) * B01) * n1
  c00 <- sum(Z * B00) * n0 - sum((1 - Z) * B00) * n1
  stat <- max(
    rng11_01[["max"]] + c11,
    rng10_00[["max"]] + c10,
    -rng11_01[["min"]] + c01,
    -rng10_00[["min"]] + c00
  ) / (n1 * n0)
  return(stat)
}

#' Generate randomization distribution of the test statistic for exclusion restriction
#'
#' @inheritParams pval_iv_er
#' @param n A positive integer that specifies the number of units.
#' @param m A positive integer that specifies the number of instrumented units (Z = 1).
#' @param Z.obs Observed instrument (\eqn{n \times 1} vector).
#'
#' @return An \eqn{nperm \times 1} vector.
#' @noRd
null_dist_iv_er_fast <- function(n, m, D, Y, Z.obs, method.list, Z.perm = NULL, nperm = 10^4) {
  # Generate the Z.perm matrix
  if (is.null(Z.perm)) {
    Z.perm <- assign_CRE(n, m, nperm)
  }
  nperm <- ncol(Z.perm)

  stat.null <- rep(NA, nperm)
  for (iter in 1:nperm) {
    stat.null[iter] <- test_stat_iv_er_fast(
      Z = Z.perm[, iter], D = D, Y = Y, Z.obs = Z.obs, method.list = method.list
    )
  }
  return(stat.null)
}

#' Check the validity of the input of `pval_iv_er()`
#'
#' @inheritParams pval_iv_er
#'
#' @noRd
check_input_pval_iv_er <- function(Z, D, Y, fast, method.list, stat.null, Z.perm, nperm) {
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

#' Randomization test for exclusion restriction
#' Approach 1: generate transformed outcomes, then apply joint bounded null `pval_jb()`.
#'
#' @inheritParams pval_iv_er
#'
#' @return The p-value for testing the exclusion restriction.
#' @noRd
pval_iv_er_jb <- function(Z, D, Y, method.list, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  # Generate transformed outcomes
  W <- transform_outcome_iv_er(Z = Z, D = D, Y = Y, method.list = method.list)
  pval <- pval_jb(
    Z = Z, Y.mat = W, c = 0, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  return(pval)
}

#' Randomization test for exclusion restriction
#' Approach 2: calculate cumulative sums over the sorted outcomes directly
#'
#' @inheritParams pval_iv_er
#'
#' @return The p-value for testing the exclusion restriction.
#' @noRd
pval_iv_er_fast <- function(Z, D, Y, method.list, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  n <- length(Z) # number of units
  n1 <- sum(Z) # number of instrumented units
  if (is.null(stat.null)) {
    stat.null <- null_dist_iv_er_fast(
      n = n, m = n1, D = D, Y = Y, Z.obs = Z, method.list = method.list,
      Z.perm = Z.perm, nperm = nperm
    )
  }

  # Calculate the observed test statistic
  stat.obs <- test_stat_iv_er_fast(Z = Z, D = D, Y = Y, Z.obs = Z, method.list = method.list)

  pval <- mean(stat.null >= stat.obs)
  return(pval)
}

#' Randomization test for exclusion restriction
#'
#' @inheritParams pval_iv_er_m
#'
#' @return The p-value for testing the exclusion restriction.
#'
#' @examples
#' Z <- c(1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
#' D <- c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
#' Y <- c(4, 4, 4, 4, 6, 6, 0, 2, 2, 2, 3, 3)
#' pval_iv_er(
#'   Z, D, Y, fast = TRUE, method.list = list(name = "all"),
#'   stat.null = NULL, Z.perm = NULL, nperm = 10^4
#' )
#' pval_iv_er(
#'   Z, D, Y, fast = FALSE, method.list = list(name = "all"),
#'   stat.null = NULL, Z.perm = NULL, nperm = 10^4
#' )
#' @export
pval_iv_er <- function(Z, D, Y, fast = TRUE, method.list = list(name = "all"),
                       stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  check_input_pval_iv_er(
    Z = Z, D = D, Y = Y, fast = fast, method.list = method.list,
    stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  if (fast) {
    pval <- pval_iv_er_fast(
      Z = Z, D = D, Y = Y, method.list = method.list,
      stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
    )
  } else {
    pval <- pval_iv_er_jb(
      Z = Z, D = D, Y = Y, method.list = method.list,
      stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
    )
  }
  return(pval)
}
