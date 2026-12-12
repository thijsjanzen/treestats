context("modified_cherry_index")

test_that("usage", {
  if (requireNamespace("treebalance")) {
    standard_test(treestats::modified_cherry_index,
                  treebalance::mCherryI)
  }
})

if (requireNamespace("treebalance")) {
  test_polytomies(treestats::modified_cherry_index,
                  treebalance::mCherryI)
}

test_that("abuse", {
  test_abuse(treestats::modified_cherry_index)
})
