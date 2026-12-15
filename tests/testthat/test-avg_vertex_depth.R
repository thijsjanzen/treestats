context("avg vertex depth")

test_that("usage", {
  if (requireNamespace("treebalance")) {
    standard_test(treestats::avg_vert_depth, treebalance::avgVertDep)
  }
})

test_that("polytomies", {
  if (requireNamespace("treebalance")) {
    test_polytomies(treestats::avg_vert_depth, treebalance::avgVertDep)
  }
})

test_that("yule", {
  test_yule(treestats::avg_vert_depth)
})

test_that("abuse", {
  test_abuse(treestats::avg_vert_depth)
})
