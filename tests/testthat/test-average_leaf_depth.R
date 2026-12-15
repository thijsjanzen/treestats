context("average leaf depth")

test_that("usage", {
  if (requireNamespace("treebalance")) {
    standard_test(treestats::average_leaf_depth, treebalance::avgLeafDepI)
  }
})

test_that("polytomies", {
  if (requireNamespace("treebalance")) {
    test_polytomies(treestats::average_leaf_depth, treebalance::avgLeafDepI)
  }
})

test_that("normalization", {
  test_yule(treestats::average_leaf_depth)
})



test_that("abuse", {
  test_abuse(treestats::average_leaf_depth)
})
