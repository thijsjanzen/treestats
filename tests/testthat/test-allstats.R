context("all_statistics")

test_that("usage", {
  testthat::skip_on_cran() # these tests take very long

  set.seed(42)
  focal_tree <- ape::rphylo(n = 10, birth = 1, death = 0)

  testthat::expect_invisible(
   all_stats <- treestats::calc_all_stats(focal_tree)
  )

  testthat::expect_length(all_stats, 75)

  # none of the statistics is limited by tree size any more (the Laplacian
  # spectrum and the minimum eigenvalues need no dense matrix), so all of
  # them are available for larger trees
  focal_tree <- ape::rphylo(n = 2000, birth = 1, death = 0)
  testthat::expect_silent(
    all_stats <- treestats::calc_all_stats(focal_tree)
  )
  testthat::expect_false(any(is.na(unlist(all_stats))))
})
