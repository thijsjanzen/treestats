context("colless_like")

test_that("usage", {
  if (requireNamespace("treebalance")) {

    ref_func <- function(phy) {
      treebalance::collesslikeI(phy, f.size = "ln", dissim = "mdm")
    }

    standard_test(treestats::colless_like, ref_func)

    ref_func2 <- function(phy) {
      treestats::colless(phy) * (1 + log(2 + exp(1))) / 2
    }

    standard_test(treestats::colless_like, ref_func2)
  }
})

test_that("polytomies", {
  if (requireNamespace("treebalance")) {

    ref_func <- function(phy) {
      treebalance::collesslikeI(phy, f.size = "ln", dissim = "mdm")
    }

    test_polytomies(treestats::colless_like, ref_func)
  }
})

test_that("wrong_object", {
  test_abuse(treestats::colless_like)
})
