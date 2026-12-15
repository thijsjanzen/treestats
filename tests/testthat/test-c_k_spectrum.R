context("C_k spectrum")

test_that("usage", {
  phy <- ape::read.tree(text =
                          "((t2:1,t5:1):1,((t6:1,t1:1):1,(t3:1,t4:1):1):1);")
  res <- treestats::c_k_spectrum(phy)
  answ <- c(3, 0, 1, 0, 1)
  names(answ) <- 2:6
  testthat::expect_equal(res, answ)

  ltab <- treestats::phylo_to_l(phy)
  res2 <- treestats::c_k_spectrum(ltab)
  testthat::expect_equal(res2, answ)
})


test_that("abuse", {
  test_abuse(treestats::c_k_spectrum)
})
