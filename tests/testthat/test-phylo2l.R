context("phylo2L")

test_that("usage", {
  set.seed(42)
  focal_tree <- ape::rphylo(n = 500, birth = 1, death = 0)

  ltable_1 <- DDD::phylo2L(focal_tree)
  ltable_2 <- treestats::phylo_to_l(focal_tree)

  diff <- ltable_1 - ltable_2

  for (i in 1:4) {
    testthat::expect_lt(mean(diff[, i]), 1e-6)
  }

  # again, but with extinct lineages:
  set.seed(42)
  focal_tree <- ape::rphylo(n = 100, birth = 1, death = 0.3, fossils = TRUE)

  ltable_1 <- DDD::phylo2L(focal_tree)
  ltable_2 <- treestats::phylo_to_l(focal_tree)

  diff <- ltable_1 - ltable_2
  for (i in 1:4) {
    testthat::expect_lt(mean(diff[, i]), 1e-6)
  }
})

test_that("missing branch lengths", {
  phy <- ape::read.tree(text = "((a,b),(c,(d,e)));")
  testthat::expect_error(treestats::phylo_to_l(phy), "no branch lengths")
  testthat::expect_error(treestats::branching_times(phy), "no branch lengths")

  phy$edge.length <- rep(1, 3)
  testthat::expect_error(treestats::phylo_to_l(phy), "does not match")

  phy$edge.length <- c(NA, rep(1, 7))
  testthat::expect_error(treestats::phylo_to_l(phy), "NA values")
})
