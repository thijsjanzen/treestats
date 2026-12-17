context("colless_corr")

test_that("usage", {
  if (requireNamespace("treebalance")) {

    ref_func <- function(phy) treebalance::collessI(phy, method = "corrected")

    standard_test(treestats::colless_corr, ref_func)
  }
})

test_that("yule", {
  testthat::skip_on_cran()
  test_yule(treestats::colless_corr)
})

test_that("polytomies", {
  if (requireNamespace("treebalance")) {
    ref_func <- function(phy) treebalance::collessI(phy, method = "corrected")

    test_polytomies(treestats::colless_corr, ref_func)
  }
})


test_that("wrong_object", {
  test_abuse(treestats::colless_corr)
})
