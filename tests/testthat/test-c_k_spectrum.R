context("C_k spectrum")

test_that("usage", {
  phy <- ape::read.tree(text = "((t2,t5),((t6,t1),(t3,t4)));")
  res <- treestats::c_k_spectrum(phy)
  answ <- c(3, 0, 1, 0, 1)
  names(answ) <- 2:6
  testthat::expect_equal(res, answ)
})


test_that("abuse", {
  test_abuse(treestats::c_k_spectrum)
})
