context("diameter")

test_that("usage", {
  test_func <- function(phy, use_weight = TRUE) {
    df <- as.data.frame(cbind(phy$edge,
                              weight = phy$edge.length))
    g <- igraph::graph_from_data_frame(df, directed = FALSE)
    used_weights <- NA
    if (use_weight) used_weights <- phy$edge.length

    return(igraph::diameter(g, weights = used_weights))
  }

  treestats_func <- function(phy) {
    return(treestats::diameter(phy, TRUE))
  }

  standard_test(treestats_func, test_func)
  test_polytomies(treestats_func, test_func)

  test_func2 <- function(phy) test_func(phy, FALSE)
  treestats_func2 <- function(phy) treestats::diameter(phy, FALSE)

  standard_test(treestats_func2, test_func2)
  test_polytomies(treestats_func2, test_func2)
})

test_that("wrong_object", {
  test_abuse(treestats::diameter)
})
