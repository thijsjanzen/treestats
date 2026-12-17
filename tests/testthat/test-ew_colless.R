context("ew_colless")

test_that("usage", {
  if (requireNamespace("treebalance")) {
    standard_test(treestats::ew_colless, treebalance::ewCollessI)
  }
})

test_that("polytomies", {
  if (requireNamespace("treebalance")) {
    test_polytomies(treestats::ew_colless, treebalance::ewCollessI)
  }
})

test_that("yule", {
  testthat::skip_on_cran()
  test_yule(treestats::ew_colless)
})

test_that("wrong_object", {
  test_abuse(treestats::ew_colless)
})
