context("beta")

test_that("usage", {
  if (requireNamespace("apTreeshape")) {
    beta_treestats <- treestats::beta_statistic(extant_tree)
    beta_ref       <- apTreeshape::maxlik.betasplit(
      apTreeshape::as.treeshape(extant_tree))

    testthat::expect_equal(beta_treestats, beta_ref$max_lik, tolerance = 0.05)

    bal_tree <- treestats::create_fully_balanced_tree(extant_tree)

    beta_treestats <- treestats::beta_statistic(bal_tree)
    beta_ref       <- apTreeshape::maxlik.betasplit(bal_tree)

    testthat::expect_equal(beta_treestats, beta_ref$max_lik, tolerance = 0.05)


    unbal_tree <- treestats::create_fully_unbalanced_tree(extant_tree)

    beta_treestats <- treestats::beta_statistic(unbal_tree)
    beta_ref       <- apTreeshape::maxlik.betasplit(unbal_tree)

    testthat::expect_equal(beta_ref$max_lik, -2, tolerance = 0.01)
    testthat::expect_equal(beta_treestats, beta_ref$max_lik, tolerance = 0.05)
    testthat::expect_equal(beta_treestats, -2, tolerance = 0.01)


    # test methods
    comp_methods <- function(sim_tree) {
      beta1 <- treestats::beta_statistic(sim_tree, algorithm = "subplex")
      beta3 <- treestats::beta_statistic(sim_tree, algorithm = "simplex")
      beta4 <- apTreeshape::maxlik.betasplit(sim_tree)$max_lik
      testthat::expect_equal(beta1, beta4, tolerance = 0.1)
      testthat::expect_equal(beta1, beta3, tolerance = 0.1)

      ltab <- treestats::phylo_to_l(sim_tree)
      beta5 <- treestats::beta_statistic(ltab)
      testthat::expect_equal(beta1, beta5, tolerance = 0.1)
    }

    comp_methods(bal_tree)
    comp_methods(extant_tree)

    # ltable
    beta_treestats <- treestats::beta_statistic(extant_tree)
    focal_ltable <- treestats::phylo_to_l(extant_tree)
    beta_ltable  <- treestats::beta_statistic(focal_ltable)
    testthat::expect_equal(beta_ltable, beta_treestats, tolerance = 0.1)
  }
})

test_that("polytomies", {
  if (requireNamespace("apTreeshape")) {
    local_func <- function(phy) {
      res <- apTreeshape::maxlik.betasplit(phy)
      return(res$max_lik)
    }
    test_polytomies(treestats::beta_statistic, local_func)
  }
})


# abuse
test_that("abuse", {
  focal_tree <- ape::rphylo(n = 10, birth = 1, death = 0)

  testthat::expect_error(
    treestats::beta_statistic(phy = focal_tree, algorithm = "none"),
    "no algorithm chosen")
  testthat::expect_error(
    treestats::beta_statistic(phy = focal_tree, algorithm = "COBYLA"),
    "no algorithm chosen")

  focal_tree <- ape::rphylo(n = 2, birth = 1, death = 0)

  testthat::expect_warning(
    treestats::beta_statistic(phy = focal_tree, algorithm = "none"),
    "Trees with only two tips have undefined beta")

  test_abuse(treestats::beta_statistic)
})

test_that("ltable with extinct lineages: same as the phylo", {
  # both inputs give the same splits and likelihood; results differ only by
  # optimizer stopping points
  set.seed(8)
  for (i in 1:5) {
    phy <- ape::rphylo(n = 100, birth = 1, death = 0.4, fossils = TRUE)
    ltab <- treestats::phylo_to_l(phy)
    for (alg in c("subplex", "simplex")) {
      a1 <- treestats::beta_statistic(ltab, algorithm = alg)
      a2 <- treestats::beta_statistic(phy, algorithm = alg)
      testthat::expect_lt(abs(a1 - a2), 0.01)
    }
  }
})
