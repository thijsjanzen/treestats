context("min_adj_eigenvalue")

test_that("usage", {
  ref_func <- function(phy) {
    n <- max(phy$edge)
    adj <- matrix(0, n, n)
    adj[phy$edge] <- phy$edge.length
    adj <- adj + t(adj)
    ev <- eigen(adj, symmetric = TRUE, only.values = TRUE)$values
    return(min(ev[ev > 1e-11 * max(abs(ev))]))
  }

  set.seed(42)
  for (i in 1:10) {
    phy <- ape::rphylo(n = sample(5:150, 1), birth = 1, death = 0.3,
                       fossils = i %% 2 == 0)
    testthat::expect_equal(treestats::min_adj_eigenvalue(phy), ref_func(phy))
    testthat::expect_equal(
      treestats::min_adj_eigenvalue(treestats::phylo_to_l(phy)),
      treestats::min_adj_eigenvalue(phy))
  }

  # non-ultrametric trees and polytomies
  for (i in 1:10) {
    phy <- ape::rtree(sample(5:150, 1))
    if (i %% 2 == 0) {
      p2 <- ape::di2multi(phy, tol = 0.1)
      if (ape::is.rooted(p2)) phy <- p2
    }
    testthat::expect_equal(treestats::min_adj_eigenvalue(phy), ref_func(phy))
  }

  # very short branches: a fixed shift of 1e-9 would miss these eigenvalues
  phy <- ape::rphylo(n = 50, birth = 1, death = 0)
  phy$edge.length <- phy$edge.length * 1e-4
  testthat::expect_equal(treestats::min_adj_eigenvalue(phy), ref_func(phy))
})

test_that("abuse", {
  test_abuse(treestats::min_adj_eigenvalue)
})
