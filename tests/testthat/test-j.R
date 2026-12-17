context("entropy j")

test_that("usage", {
  if (requireNamespace("picante")) {

    ref_func <- function(phy) {
      n <- length(phy$tip.label)
      sample_mat <- matrix(data = 1, nrow = n, ncol = n)
      colnames(sample_mat) <- phy$tip.label

      a2 <- picante::mpd(sample_mat, stats::cophenetic(phy),
                         abundance.weighted = FALSE)[[1]]
      return(a2 / n)
    }

    standard_test(treestats::entropy_j, ref_func)
  }
})

test_that("polytomies", {
  if (requireNamespace("picante")) {

    test_func <- function(phy) {
      n <- length(phy$tip.label)
      sample_mat <- matrix(data = 1, nrow = n, ncol = n)
      colnames(sample_mat) <- phy$tip.label

      a2 <- picante::mpd(sample_mat, stats::cophenetic(phy),
                         abundance.weighted = FALSE)[[1]]
      return(a2 / n)
    }

    test_polytomies(treestats::entropy_j, test_func)
  }
})

test_that("unrooted", {
  set.seed(42)
  focal_tree <- ape::rphylo(n = 100, birth = 1, death = 0)
  a1 <- treestats::entropy_j(focal_tree)
  a2 <- treestats::entropy_j(ape::unroot(focal_tree))
  testthat::expect_equal(a1, a2)
})


test_that("wrong_object", {
  test_abuse(treestats::entropy_j)
})
