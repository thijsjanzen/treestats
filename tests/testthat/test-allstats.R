context("all_statistics")

test_that("usage", {
  testthat::skip_on_cran() # these tests take very long

  set.seed(42)
  focal_tree <- ape::rphylo(n = 10, birth = 1, death = 0)

  testthat::expect_invisible(
   all_stats <- treestats::calc_all_stats(focal_tree)
  )

  testthat::expect_length(all_stats, 75)

  focal_tree <- ape::rphylo(n = 23175, birth = 1, death = 0)
  # no warnings: the minimum adjacency eigenvalue is no longer skipped for
  # large trees
  testthat::expect_silent(
    all_stats <- treestats::calc_all_stats(focal_tree)
  )

  testthat::expect_true(
    is.na(all_stats[names(all_stats) == "laplace_spectrum_a"]))
  testthat::expect_true(
    is.na(all_stats[names(all_stats) == "laplace_spectrum_p"]))
  testthat::expect_true(
    is.na(all_stats[names(all_stats) == "laplace_spectrum_e"]))
  testthat::expect_true(
    is.na(all_stats[names(all_stats) == "laplace_spectrum_g"]))

  # the minimum Laplacian eigenvalue uses a sparse matrix, so it is
  # available for large trees as well
  testthat::expect_false(is.na(all_stats[names(all_stats) == "min_laplace"]))
  # the minimum adjacency eigenvalue needs no matrix, so it is available for
  # large trees as well
  testthat::expect_false(is.na(all_stats[names(all_stats) == "min_adj"]))
})
