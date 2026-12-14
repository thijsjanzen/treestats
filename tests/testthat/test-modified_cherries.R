context("modified_cherry_index")

test_that("usage", {
  if (requireNamespace("treebalance") &&
      existsFunction("mCherryI", where = asNamespace("treebalance"))) {
    standard_test(treestats::modified_cherry_index,
                  treebalance::mCherryI)
  }

  ref_func <- function(phy) {
    n <- treestats::number_of_lineages(phy)
    return(n - 2 * treestats::cherries(phy))
  }
  standard_test(treestats::modified_cherry_index,
                ref_func)

})

if (requireNamespace("treebalance")) {

  ref_func <- function(phy) {
    if (treestats::check_binary(phy)) {
      n <- length(phy$tip.label)
      return(n - 2 * treestats::cherries(phy))
    }
    return(NA_real_)
  }

  test_polytomies(treestats::modified_cherry_index,
                  ref_func)
}

test_that("abuse", {
  test_abuse(treestats::modified_cherry_index)
})
