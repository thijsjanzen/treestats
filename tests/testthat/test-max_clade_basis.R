context("max_clade_basis")

test_that("usage", {
  ref <- function(phy) {
    n <- ape::Ntip(phy)
    k <- ape::node.depth(phy, method = 1)[-(1:(n + 1))]
    sum(1 / (k * (k + 1)))
  }

  standard_test(treestats::max_clade_basis, ref, tol = 1e-4)
})

test_that("yule", {
  test_yule(treestats::max_clade_basis)
})

test_that("wrong_object", {
  test_abuse(treestats::max_clade_basis)
})

test_that("yule normalization, odd and even tree sizes", {
  # exact expectation under the Yule model (root excluded):
  # E[C_k] = 2n / (k (k + 1)) for 2 <= k < n
  exact_expectation <- function(n) {
    k <- 2:(n - 1)
    sum(2 * n / (k * (k + 1))^2)
  }
  set.seed(42)
  for (n in c(36, 37, 57, 100, 101)) {
    phy <- ape::rphylo(n = n, birth = 1, death = 0)
    testthat::expect_equal(treestats::max_clade_basis(phy, "yule"),
                           treestats::max_clade_basis(phy) /
                             exact_expectation(n))
  }
})
