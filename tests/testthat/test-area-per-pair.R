context("area per pair")

test_that("usage", {
  if (requireNamespace("treebalance")) {
    standard_test(treestats::area_per_pair, treebalance::areaPerPairI)
  }
})

test_that("polytomies", {
  if (requireNamespace("treebalance")) {
    test_polytomies(treestats::area_per_pair, treebalance::areaPerPairI)
  }
})


test_that("abuse", {
  test_abuse(treestats::area_per_pair)
})
