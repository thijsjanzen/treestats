context("colless_quad")

test_that("usage", {
  if (requireNamespace("treebalance")) {

    ref_func <- function(phy) {
      treebalance::collesslikeI(phy, f.size = "ln", dissim = "mdm")
    }

    standard_test(treestats::colless_like, ref_func)
    # for binary trees, colless is equal:
    standard_test(treestats::colless_like, treestats::colless)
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
