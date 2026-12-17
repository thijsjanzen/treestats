context("rpanda")

test_that("usage", {
  testthat::skip_on_cran() # RPANDA uses iGraph for the Laplacian spectrum
                           # this can cause BLAS issues
                           # also, RPANDA is no longer on CRAN

  if (requireNamespace("RPANDA")) {
    set.seed(42)
    focal_tree <- ape::rphylo(n = 5, birth = 1, death = 0)

    ref <- RPANDA::spectR(focal_tree)
    stat <- treestats::laplacian_spectrum(focal_tree)

    diff_eig <- sum(ref$eigenvalues - stat$eigenvalues)
    testthat::expect_equal(0, diff_eig)
    testthat::expect_equal(ref$asymmetry, stat$asymmetry)
    testthat::expect_equal(ref$peakedness, stat$peakedness, tolerance = 0.01)
    testthat::expect_equal(ref$principal_eigenvalue, stat$principal_eigenvalue)
    testthat::expect_equal(ref$eigengap, stat$eigengap)


    stat2 <- treestats::laplacian_spectrum(
      phy = treestats::phylo_to_l(focal_tree)
    )
    testthat::expect_true(all.equal(stat, stat2))
  }
})

test_that("polytomies", {
  if (requireNamespace("RPANDA")) {
    for (focal_tree in poly_trees) {
      stat <- treestats::laplacian_spectrum(focal_tree)
      ref <- RPANDA::spectR(focal_tree)

      diff_eig <- sum(ref$eigenvalues - stat$eigenvalues)
      testthat::expect_equal(0, diff_eig)
      testthat::expect_equal(ref$asymmetry, stat$asymmetry)
      testthat::expect_equal(ref$peakedness, stat$peakedness, tolerance = 0.01)
      testthat::expect_equal(ref$principal_eigenvalue,
                             stat$principal_eigenvalue)
      testthat::expect_equal(ref$eigengap, stat$eigengap)
    }
  }
})

test_that("wrong_object", {
  test_abuse(treestats::laplacian_spectrum)
})

test_that("eigenvalues without the dense matrix", {
  dense_ev <- function(phy) {
    sort(treestats:::get_eigen_values_arma_cpp(ape::reorder.phylo(phy)),
         decreasing = TRUE)
  }
  set.seed(7)
  for (i in 1:8) {
    phy <- switch(i %% 4 + 1,
                  ape::rphylo(n = 60, birth = 1, death = 0),
                  ape::rphylo(n = 60, birth = 1, death = 0.4, fossils = TRUE),
                  ape::rtree(50),
                  ape::di2multi(ape::rtree(50), tol = 0.1))
    testthat::expect_equal(treestats::laplacian_spectrum(phy)$eigenvalues,
                           dense_ev(phy))
  }

  # zero-length and very short branches: falls back to the dense matrix
  phy <- ape::rtree(40)
  phy$edge.length[c(3, 10)] <- c(0, 1e-12)
  testthat::expect_equal(treestats::laplacian_spectrum(phy)$eigenvalues,
                         dense_ev(phy))
})
