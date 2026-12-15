context("mean nearest taxon distance")

test_that("usage", {
  if (requireNamespace("picante")) {
    test_func <- function(phy) {
      n <- length(phy$tip.label)
      sample_mat <- matrix(data = 1, nrow = n, ncol = n)
      colnames(sample_mat) <- phy$tip.label

      picante::mntd(sample_mat, cophenetic(phy),
                    abundance.weighted = FALSE)[[1]]
    }

    standard_test(treestats::mntd, test_func)
    test_polytomies(treestats::mntd, test_func)
  }
})

test_that("unrooted", {
  set.seed(42)
  focal_tree <- ape::rphylo(n = 100, birth = 1, death = 0)
  a1 <- treestats::mntd(focal_tree)
  a2 <- treestats::mntd(ape::unroot(focal_tree))
  testthat::expect_equal(a1, a2)
})

test_that("wrong_object", {
  test_abuse(treestats::mntd)
})
