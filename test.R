set.seed(42)
focal_tree <- ape::rphylo(n = 4, birth = 1, death = 0)
bal_tree <- treestats::create_fully_balanced_tree(focal_tree)

c1 <- treestats::double_cherries(bal_tree)
testthat::expect_equal(c1, 1)

ltab <- treestats::phylo_to_l(bal_tree)
c2 <- treestats::double_cherries(ltab)
testthat::expect_equal(c2, 1)
