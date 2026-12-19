test_that("statistics do not depend on the order of the edges", {
  # the C++ code expects parents before children in the edge matrix
  # (cladewise order); trees in other orders are reordered first
  set.seed(5)
  trees <- list(ape::rphylo(n = 30, birth = 1, death = 0),
                ape::rphylo(n = 30, birth = 1, death = 0.4, fossils = TRUE),
                ape::rtree(30),
                ape::di2multi(ape::rtree(30), tol = 0.15),
                ape::unroot(ape::rtree(30)))
  ref_tree <- ape::rphylo(n = 20, birth = 1, death = 0)

  not_statistics <- c("l_to_phylo", "phylo_to_l", "list_statistics",
                      "ltable_to_newick", "create_fully_balanced_tree",
                      "create_fully_unbalanced_tree", "make_unbalanced_tree",
                      "rebase_ltable")
  stat_names <- setdiff(getNamespaceExports("treestats"), not_statistics)

  calc <- function(stat_name, phy) {
    f <- getExportedValue("treestats", stat_name)
    out <- tryCatch(suppressWarnings(suppressMessages(
      if (stat_name == "nLTT") f(phy, ref_tree) else f(phy))),
      error = function(e) conditionMessage(e))
    out <- unlist(out)
    if (!is.null(names(out))) out <- out[order(names(out))]
    return(out)
  }

  for (focal_tree in trees) {
    for (stat_name in stat_names) {
      cladewise <- calc(stat_name, focal_tree)
      for (o in c("postorder", "pruningwise")) {
        testthat::expect_equal(
          calc(stat_name, ape::reorder.phylo(focal_tree, o)),
          cladewise,
          label = paste(stat_name, o))
      }
    }
  }
})
