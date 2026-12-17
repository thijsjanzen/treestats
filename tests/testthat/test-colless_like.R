context("colless_like")

test_that("usage", {
  if (requireNamespace("treebalance")) {

    for (f_func in c("ln", "exp")) {
      for (d_func in c("mdm", "var", "sd")) {

        ref_func <- function(phy) {
          treebalance::collesslikeI(phy, f.size = f_func, dissim = d_func)
        }

        treestats_func <- function(phy) {
          treestats::colless_like(phy, f.size = f_func, dissim = d_func)
        }

        standard_test(treestats_func, ref_func)
      }
    }

    ref_func2 <- function(phy) {
      treestats::colless(phy) * (1 + log(2 + exp(1))) / 2
    }

    standard_test(treestats::colless_like, ref_func2)
  }
})

test_that("polytomies", {
  if (requireNamespace("treebalance")) {

    for (f_func in c("ln", "exp")) {
      for (d_func in c("mdm", "var", "sd")) {

        ref_func <- function(phy) {
          treebalance::collesslikeI(phy, f.size = f_func, dissim = d_func)
        }

        treestats_func <- function(phy) {
          treestats::colless_like(phy, f.size = f_func, dissim = d_func)
        }

        test_polytomies(treestats_func, ref_func)
      }
    }
  }
})

test_that("wrong_object", {
  test_abuse(treestats::colless_like)
})
