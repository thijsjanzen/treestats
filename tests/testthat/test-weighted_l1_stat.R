context("weighted_l1_dist")

test_that("usage", {
  if (requireNamespace("treebalance")) {
    standard_test(treestats::weighted_l1_dist,
                  treebalance::weighL1dist)
  }
})

if (requireNamespace("treebalance")) {
  test_polytomies(treestats::weighted_l1_dist,
                  treebalance::weighL1dist)
}

test_that("abuse", {
  test_abuse(treestats::weighted_l1_dist)
})
