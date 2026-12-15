context("crown_age")

test_that("usage", {
  if (requireNamespace("adephylo")) {

    ref_func <- function(phy) max(adephylo::distRoot(phy))

    standard_test(treestats::tree_height, ref_func)

    # and now without root.edge
    focal_tree <- ape::rphylo(100, 1, 0)
    age1 <- treestats::crown_age(focal_tree)
    age2 <- max(adephylo::distRoot(focal_tree))
    testthat::expect_equal(age1, age2)

    age3 <- treestats::crown_age(treestats::phylo_to_l(focal_tree))
    testthat::expect_equal(age3, age1)
  }
})

test_that("polytomies", {
  if (requireNamespace("adephylo")) {
    test_func <- function(phy) {
        max(adephylo::distRoot(phy))
    }
    testthat::expect_warning(
      # these are warnings from adephylo.
      # adding this testthat catcher inside the test_func
      # breaks the test.
      test_polytomies(treestats::crown_age, test_func)
    )
  }
})

test_that("wrong_object", {
  test_abuse(treestats::crown_age)
  test_abuse(treestats::tree_height)
})
