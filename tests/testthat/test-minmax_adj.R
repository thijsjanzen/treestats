context("minmax_adj")

test_that("usage", {
  if (requireNamespace("igraph")) {
    test_func <- function(phy) {
      df <- as.data.frame(cbind(phy$edge,
                                weight = phy$edge.length))
      g <- igraph::graph_from_data_frame(df, directed = FALSE)

      adj_mat <- igraph::as_adjacency_matrix(g, attr = "weight", sparse = FALSE)
      ref <- eigen(adj_mat)$values
      ref <- round(ref, digits = 10)
      return(ref)
    }

    min_ref <- function(phy) {
      ref <- test_func(phy)
      return(min(ref[ref > 0]))
    }
    max_ref <- function(phy) {
      return(max(test_func(phy)))
    }

    min_treestats <- function(phy) {
      res <- treestats::minmax_adj(phy)
      return(res$min)
    }
    max_treestats <- function(phy) {
      res <- treestats::minmax_adj(phy)
      return(res$max)
    }
    standard_test(min_treestats, min_ref, tol = 1e-5)
    standard_test(max_treestats, max_ref)

    test_polytomies(min_treestats, min_ref, tol = 1e-5)
    test_polytomies(max_treestats, max_ref)
  }

  # test rspectra use
  ref <- treestats::minmax_adj(extant_tree,
                               use_rspectra = FALSE)

  a2 <- treestats::minmax_adj(extant_tree,
                              use_rspectra = TRUE)
  testthat::expect_equal(ref$min, a2$min)
  testthat::expect_equal(ref$max, a2$max)
})

test_that("min and max: non-ultrametric, polytomies, short branches", {
  ref_func <- function(phy) {
    n <- max(phy$edge)
    adj <- matrix(0, n, n)
    adj[phy$edge] <- phy$edge.length
    adj <- adj + t(adj)
    ev <- eigen(adj, symmetric = TRUE, only.values = TRUE)$values
    return(list(min = min(ev[ev > 1e-11 * max(abs(ev))]), max = max(ev)))
  }

  set.seed(42)
  for (i in 1:10) {
    phy <- ape::rphylo(n = sample(5:150, 1), birth = 1, death = 0.3,
                       fossils = i %% 2 == 0)
    testthat::expect_equal(treestats::minmax_adj(phy), ref_func(phy))
    testthat::expect_equal(
      treestats::minmax_adj(treestats::phylo_to_l(phy)),
      treestats::minmax_adj(phy))
  }

  for (i in 1:10) {
    phy <- ape::rtree(sample(5:150, 1))
    if (i %% 2 == 0) {
      p2 <- ape::di2multi(phy, tol = 0.1)
      if (ape::is.rooted(p2)) phy <- p2
    }
    testthat::expect_equal(treestats::minmax_adj(phy), ref_func(phy))
  }

  # very short branches: a fixed shift of 1e-9 would miss these eigenvalues
  phy <- ape::rphylo(n = 50, birth = 1, death = 0)
  phy$edge.length <- phy$edge.length * 1e-4
  testthat::expect_equal(treestats::minmax_adj(phy), ref_func(phy))
})

test_that("wrong_object", {
  test_abuse(treestats::minmax_adj)
})
