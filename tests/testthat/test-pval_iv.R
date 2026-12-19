Z <- c(1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
D <- c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
Y <- c(4, 4, 4, 4, 6, 6, 0, 2, 2, 2, 3, 3)

# All 924 assignments with 6 of 12 units treated: exact p-values, no randomness
Z.all <- apply(combn(12, 6), 2, function(idx) as.numeric(1:12 %in% idx))

test_that("fast and jb paths give the exact p-values", {
  for (fast in c(TRUE, FALSE)) {
    expect_equal(pval_iv_er(Z, D, Y, fast = fast, Z.perm = Z.all), 30 / 924)
    expect_equal(pval_iv_er(Z, D, Y, fast = fast, method.list = list(name = "evenly", a = 0, b = 6, L = 3), Z.perm = Z.all), 19 / 924)
    expect_equal(pval_iv_er_m(Z, D, Y, fast = fast, Z.perm = Z.all), 24 / 924)
    expect_equal(pval_iv_er_m(Z, D, Y, fast = fast, method.list = list(name = "evenly", a = 0, b = 6, L = 3), Z.perm = Z.all), 7 / 924)
    expect_equal(pval_iv(Z, D, Y, assumptions = c("ER", "M", "MTR"), fast = fast, Z.perm = Z.all), 218 / 924)
  }
})

test_that("fast and jb paths use the same random permutations", {
  set.seed(2026)
  p.fast <- pval_iv_er_m(Z, D, Y, fast = TRUE, nperm = 1000)
  set.seed(2026)
  p.jb <- pval_iv_er_m(Z, D, Y, fast = FALSE, nperm = 1000)
  expect_equal(p.fast, p.jb)
  expect_equal(p.fast, 0.026)
})
