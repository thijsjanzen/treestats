context("nltt")

test_that("usage", {
  if (requireNamespace("nLTT")) {
    set.seed(42)
    tree1 <- ape::rphylo(n = 100, birth = 1, death = 0)
    tree2 <- ape::rphylo(n = 100, birth = 0.5, death = 0)

    nltt       <- treestats::nLTT(tree1, tree2)
    nltt_check <- nLTT::nLTTstat(tree1, tree2)
    testthat::expect_equal(nltt, nltt_check)


    empty_tree <- ape::rphylo(n = 2, birth = 1, death = 0)
    nltt_base <- treestats::nLTT_base(tree1)
    nltt_base2 <- treestats::nLTT(tree1, empty_tree)
    nltt_base3 <-  nLTT::nLTTstat(tree1, empty_tree)

    testthat::expect_equal(nltt_base, nltt_base2, tolerance = 1e-3)
    testthat::expect_equal(nltt_base, nltt_base3, tolerance = 1e-3)

    empty_tree <- ape::read.tree(text = "(1:4,2:4):0;")
    nltt_stat <- nLTT::nltt_diff(tree1, empty_tree)
    testthat::expect_equal(nltt_stat, nltt_base, tolerance = 1e-3)
    testthat::expect_equal(nltt_stat, nltt_base2, tolerance = 1e-3)

    # test ltable functionality
    ltab1 <- treestats::phylo_to_l(tree1)
    ltab2 <- treestats::phylo_to_l(tree2)
    nltt3 <- treestats::nLTT(ltab1, ltab2)
    testthat::expect_equal(nltt3, nltt)

    # mixed ltable:
    nltt4 <- treestats::nLTT(ltab1, tree2)
    testthat::expect_equal(nltt4, nltt)

    nltt5 <- treestats::nLTT(tree1, ltab2)
    testthat::expect_equal(nltt5, nltt)
  }
})

test_that("polytomies", {
  for (focal_tree in poly_trees) {
    if (ape::is.ultrametric(focal_tree)) {
      res <- try_stat(focal_tree, treestats::nLTT_base)
      testthat::expect_true(!is.na(res))
    }
  }
})

test_that("wrong_object", {
  set.seed(42)
  tree1 <- ape::rphylo(n = 10, birth = 1, death = 0)
  testthat::expect_error(
    treestats::nLTT(10, tree1),
    "input object has to be phylo or ltable"
  )

  testthat::expect_error(
    treestats::nLTT(list(), tree1),
    "input object has to be phylo or ltable"
  )
})

test_that("wrong_object", {
  test_abuse(treestats::nLTT_base)
})

test_that("non-ultrametric trees", {
  # nLTT only depends on the node times, measured back from the tip farthest
  # from the root. Extending all tip branches to that tip gives an ultrametric
  # tree with the same node times, and so the same nLTT.
  set.seed(42)
  ref_tree <- ape::rphylo(n = 20, birth = 1, death = 0)
  for (r in 1:10) {
    focal_tree <- ape::rtree(30)
    depth <- ape::node.depth.edgelength(focal_tree)
    is_tip <- focal_tree$edge[, 2] <= ape::Ntip(focal_tree)
    extended_tree <- focal_tree
    extended_tree$edge.length[is_tip] <- focal_tree$edge.length[is_tip] +
      max(depth) - depth[focal_tree$edge[is_tip, 2]]
    testthat::expect_true(ape::is.ultrametric(extended_tree))
    for (o in c("cladewise", "postorder", "pruningwise")) {
      testthat::expect_equal(
        treestats::nLTT(ape::reorder.phylo(focal_tree, o), ref_tree),
        treestats::nLTT(extended_tree, ref_tree))
    }
  }
})
