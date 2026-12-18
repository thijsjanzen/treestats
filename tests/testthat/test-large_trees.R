reference_tip_dist <- function(phy) {
  d <- ape::cophenetic.phylo(phy)
  d[lower.tri(d)]
}

reference_node_dist <- function(phy, weight) {
  if (!weight) phy$edge.length <- rep(1, length(phy$edge.length))
  ape::dist.nodes(phy)
}

test_that("unrooted and multifurcating trees, without distance matrix", {
  set.seed(42)
  for (r in 1:10) {
    focal_tree <- ape::rtree(sample(5:60, 1))
    multi_tree <- ape::di2multi(focal_tree, tol = 0.3)
    trees <- list(ape::unroot(focal_tree),
                  multi_tree,
                  ape::unroot(multi_tree))
    for (phy in trees) {
      d <- reference_tip_dist(phy)
      testthat::expect_equal(treestats::mean_pair_dist(phy), mean(d))
      testthat::expect_equal(treestats::var_pair_dist(phy),
                             mean((d - mean(d))^2))
      testthat::expect_equal(treestats::psv(phy), mean(d) / 2)

      n <- ape::Ntip(phy)
      for (w in c(TRUE, FALSE)) {
        dn <- reference_node_dist(phy, w)
        testthat::expect_equal(treestats::wiener(phy, weight = w),
                               sum(dn[lower.tri(dn)]))
        testthat::expect_equal(treestats::max_closeness(phy, weight = w),
                               max(1 / rowSums(dn)))
        testthat::expect_equal(treestats::diameter(phy, weight = w),
                               max(dn[1:n, 1:n]))
      }
    }
  }
})

test_that("large unrooted and multifurcating trees", {
  skip_on_cran()
  # with a distance matrix, these trees would need ~80 GB of memory
  set.seed(42)
  phy <- ape::rphylo(n = 50000, birth = 1, death = 0)
  trees <- list(ape::unroot(phy),
                ape::di2multi(phy, tol = stats::quantile(phy$edge.length,
                                                         0.2)))
  for (focal_tree in trees) {
    testthat::expect_true(is.finite(treestats::mean_pair_dist(focal_tree)))
    testthat::expect_true(is.finite(treestats::var_pair_dist(focal_tree)))
    testthat::expect_true(is.finite(treestats::psv(focal_tree)))
    testthat::expect_true(is.finite(treestats::wiener(focal_tree)))
    testthat::expect_true(is.finite(treestats::max_closeness(focal_tree)))
    testthat::expect_true(is.finite(treestats::diameter(focal_tree)))
  }
})
