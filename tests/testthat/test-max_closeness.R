context("max_closeness")

test_that("usage", {
  test_func <- NULL
  if (requireNamespace("igraph")) {

    test_func <- function(phy, use_weights = FALSE) {
      df <- as.data.frame(cbind(phy$edge,
                                weight = phy$edge.length))
      g <- igraph::graph_from_data_frame(df, directed = FALSE)

      w <- NA
      if (use_weights) w <- phy$edge.length
      ref_closeness <- igraph::closeness(g, weights = w)
      return(max(ref_closeness))
    }
  } else if (requireNamespace("ape")) {
    test_func <- function(phy, use_weights = TRUE) {
      phy2 <- phy
      if (!use_weights) phy2$edge.length <- rep(1, length(phy2$edge.length))
      vv <-  ape::dist.nodes(phy2)
      farness <- rowSums(vv)
      closeness <- 1 / farness
      return(max(closeness))
    }
  }

  if (!is.null(test_func)) {
    treestats_func <- function(phy) treestats::max_closeness(phy, TRUE)
    ref_func <- function(phy) test_func(phy, TRUE)
    standard_test(treestats_func, ref_func)
    test_polytomies(treestats_func, ref_func)

    treestats_func <- function(phy) treestats::max_closeness(phy, FALSE)
    ref_func <- function(phy) test_func(phy, FALSE)
    standard_test(treestats_func, ref_func)
    test_polytomies(treestats_func, ref_func)
  }
})

test_that("normalization", {
  set.seed(42)
  focal_tree <- ape::rphylo(n = 30, birth = 1, death = 0)

  c1 <- treestats::max_closeness(focal_tree, weight = TRUE)
  c2 <- treestats::max_closeness(focal_tree,  weight = TRUE,
                                 normalization = "tips")
  testthat::expect_lt(c1, c2)

  stats1 <- c()
  stats2 <- c()
  for (n in seq(100, 200, by = 10)) {
    focal_tree <- ape::rphylo(n = n, birth = 1, death = 0)
    stats1 <- c(stats1, treestats::max_closeness(focal_tree))
    stats2 <- c(stats2, treestats::max_closeness(focal_tree,
                                                 normalization = "tips"))
  }

  a1 <- cor(stats1, seq(100, 200, by = 10))
  a2 <- cor(stats2, seq(100, 200, by = 10))

  testthat::expect_lt(abs(a2), abs(a1))
  testthat::expect_lt(abs(a2), 0.5)
})

test_that("wrong_object", {
  test_abuse(treestats::max_closeness)
})
