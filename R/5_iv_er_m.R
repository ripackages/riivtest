#--------- Functions for Testing Exclusion Restriction + Monotonicity ---------#

#------------------- Helper Functions for pval_iv_er_m_jb() -------------------#

#' Generate grid
#'
#' @inheritParams pval_iv_er_m
#'
#' @return A numeric vector.
#' @examples
#' make_grid(Y = c(5, 3, 2, 2, 4, 1), method.list = list(name = "all"))
#' @noRd
make_grid <- function(Y, method.list) {
  if (method.list$name == "evenly") {
    grid <- seq(from = method.list$a, to = method.list$b, length.out = method.list$L + 1)
  }
  if (method.list$name == "all") {
    grid <- Y
  }
  return(sort(unique(grid)))
}

#' Generate all closed intervals with endpoints on a grid
#'
#' `make_intervals()` returns every interval \eqn{[g_l, g_u]} with \eqn{l \le u},
#' including single points \eqn{[g_k, g_k]}, where \eqn{g_1 < \cdots < g_K} are the
#' unique values of `grid`.
#'
#' @param grid A numeric vector.
#'
#' @return A matrix with \eqn{K(K+1)/2} rows and 2 columns, which contains
#' all possible subintervals.
#' @examples
#' make_intervals(grid = c(1, 2, 3, 4, 5))
#' @noRd
make_intervals <- function(grid) {
  grid <- sort(unique(grid))
  intervals <- expand.grid(lower = grid, upper = grid)
  intervals <- as.matrix(intervals[intervals$lower <= intervals$upper, ])
  return(intervals)
}

#' Generate the transformed outcomes for testing exclusion restriction and monotonicity
#'
#' @inheritParams pval_iv_er_m
#'
#' @return An \eqn{n \times (2|V| + 1)} matrix for \eqn{|V|} intervals:
#' the first \eqn{|V|} columns are \eqn{W^{(1,V)}},
#' the next \eqn{|V|} columns are \eqn{W^{(2,V)}},
#' the last column is zero
#' (the transformed outcomes for any interval that contains no observed outcome).
#' @noRd
transform_outcome_iv_er_m <- function(D, Y, method.list) {
  grid <- make_grid(Y = Y, method.list = method.list)
  intervals <- make_intervals(grid = grid)

  YinV <- outer(Y, intervals[, "lower"], ">=") & outer(Y, intervals[, "upper"], "<=")
  W <- cbind(-YinV * D, YinV * (1 - D), 0)
  return(W)
}

#----------------- Helper Functions for pval_iv_er_m_fast() -------------------#

#' Compute the maximum weighted sum over given intervals
#'
#' `max_interval_sum()` calculates \eqn{\sup_V \sum_{i=1}^n Q_i 1\{Y_i \in V\}},
#' where \eqn{V} ranges over all real intervals (`intervals = NULL`) or
#' over the rows of given `intervals`.
#'
#' @param Y Outcome (\eqn{n \times 1} vector).
#' @param Q Weight (\eqn{n \times 1} vector).
#' @param intervals A matrix or `NULL`.
#'
#' @return A scalar.
#' @examples
#' max_interval_sum(Y = c(1, 2, 3), Q = c(1, 2, 3), intervals = NULL) # 6 = 1 + 2 + 3
#' max_interval_sum(Y = c(3, 1, 2), Q = c(4, 3, -1), intervals = NULL) # 6
#' # {1} = 3, {2} = -1, {3} = 4, [1, 2] = 2, [2, 3] = 3, [1, 3] = 6
#' @noRd
max_interval_sum <- function(Y, Q, intervals = NULL) {
  O <- order(Y)
  Y <- Y[O]
  Q <- Q[O]
  Qg <- as.numeric(tapply(Q, match(Y, unique(Y)), sum)) # collapse ties
  S <- c(0, cumsum(Qg))
  if (is.null(intervals)) {
    # all intervals
    return(max(S - cummin(S))) # empty set gives 0
  } else {
    # given intervals
    U <- unique(Y) # distinct Y, aligned with Qg
    upper <- findInterval(intervals[, 2], U) # number of distinct Y <= upper endpoint
    lower <- findInterval(intervals[, 1], U, left.open = TRUE) # number of distinct Y < lower endpoint
    return(max(0, S[upper + 1] - S[lower + 1])) # sum of Q over [intervals[k,1], intervals[k,2]], max over k
  }
}

#' Calculate the test statistic for exclusion restriction and monotonicity
#'
#' `test_stat_iv_er_m_fast()` calculates generalized difference-in-means test statistics.
#'
#' @inheritParams pval_iv_er_m
#'
#' @return A scalar.
#' @noRd
test_stat_iv_er_m_fast <- function(Z, D, Y, method.list) {
  if (method.list$name == "evenly") {
    grid <- make_grid(Y = Y, method.list = method.list)
    intervals <- make_intervals(grid = grid)
  }
  if (method.list$name == "all") {
    intervals <- NULL
  }
  n1 <- sum(Z)
  n0 <- length(Z) - n1
  Q1 <- (1 - Z) * D * n1 - Z * D * n0
  Q2 <- Z * (1 - D) * n0 - (1 - Z) * (1 - D) * n1
  stat <- max(
    max_interval_sum(Y = Y, Q = Q1, intervals = intervals),
    max_interval_sum(Y = Y, Q = Q2, intervals = intervals)
  ) / (n1 * n0)
  return(stat)
}

#' Generate randomization distribution of the test statistic for exclusion restriction and monotonicity
#'
#' @param n A positive integer that specifies the number of units.
#' @param m A positive integer that specifies the number of instrumented units (Z = 1).
#' @inheritParams pval_iv_er_m
#'
#' @return An \eqn{nperm \times 1} vector.
#' @noRd
null_dist_iv_er_m_fast <- function(n, m, D, Y, method.list, Z.perm = NULL, nperm = 10^4) {
  # Generate the Z.perm matrix
  if (is.null(Z.perm)) {
    Z.perm <- assign_CRE(n, m, nperm)
  }
  nperm <- ncol(Z.perm)

  stat.null <- rep(NA, nperm)
  for (iter in 1:nperm) {
    stat.null[iter] <- test_stat_iv_er_m_fast(
      Z = Z.perm[, iter], D = D, Y = Y, method.list = method.list
    )
  }
  return(stat.null)
}

#' Check the validity of the input of `pval_iv_er_m()`
#'
#' @inheritParams pval_iv_er_m
#'
#' @noRd
check_input_pval_iv_er_m <- function(Z, D, Y, fast, method.list, stat.null, Z.perm, nperm) {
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

#' Randomization test for exclusion restriction and monotonicity
#' Approach 1: generate transformed outcomes, then apply joint bounded null `pval_jb()`.
#'
#' @inheritParams pval_iv_er_m
#'
#' @return The p-value for testing the exclusion restriction and monotonicity.
#' @noRd
pval_iv_er_m_jb <- function(Z, D, Y, method.list, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  # Generate transformed outcomes
  W <- transform_outcome_iv_er_m(D = D, Y = Y, method.list = method.list)
  pval <- pval_jb(
    Z = Z, Y.mat = W, c = 0, stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  return(pval)
}

#' Randomization test for exclusion restriction and monotonicity
#' Approach 2: calculate cumulative sums over the sorted outcomes directly
#'
#' @inheritParams pval_iv_er_m
#'
#' @return The p-value for testing the exclusion restriction and monotonicity.
#' @noRd
pval_iv_er_m_fast <- function(Z, D, Y, method.list, stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  n <- length(Z) # number of units
  n1 <- sum(Z) # number of instrumented units
  if (is.null(stat.null)) {
    stat.null <- null_dist_iv_er_m_fast(
      n = n, m = n1, D = D, Y = Y, method.list = method.list,
      Z.perm = Z.perm, nperm = nperm
    )
  }

  # Calculate the observed test statistic
  stat.obs <- test_stat_iv_er_m_fast(Z = Z, D = D, Y = Y, method.list = method.list)

  pval <- mean(stat.null >= stat.obs)
  return(pval)
}

#' Randomization test for exclusion restriction and monotonicity
#'
#' @param Z Instrument (\eqn{n \times 1} vector).
#' @param D Treatment (\eqn{n \times 1} vector).
#' @param Y Outcome (\eqn{n \times 1} vector).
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
#' @return The p-value for testing the exclusion restriction and monotonicity.
#' @examples
#' Z <- c(1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
#' D <- c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
#' Y <- c(4, 4, 4, 4, 6, 6, 0, 2, 2, 2, 3, 3)
#' pval_iv_er_m(
#'   Z, D, Y, fast = TRUE, method.list = list(name = "all"),
#'   stat.null = NULL, Z.perm = NULL, nperm = 10^4
#' )
#' pval_iv_er_m(
#'   Z, D, Y, fast = FALSE, method.list = list(name = "all"),
#'   stat.null = NULL, Z.perm = NULL, nperm = 10^4
#' )
#' @export
pval_iv_er_m <- function(Z, D, Y, fast = TRUE, method.list = list(name = "all"),
                         stat.null = NULL, Z.perm = NULL, nperm = 10^4) {
  check_input_pval_iv_er_m(
    Z = Z, D = D, Y = Y, fast = fast, method.list = method.list,
    stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
  )
  if (fast) {
    pval <- pval_iv_er_m_fast(
      Z = Z, D = D, Y = Y, method.list = method.list,
      stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
    )
  } else {
    pval <- pval_iv_er_m_jb(
      Z = Z, D = D, Y = Y, method.list = method.list,
      stat.null = stat.null, Z.perm = Z.perm, nperm = nperm
    )
  }
  return(pval)
}
