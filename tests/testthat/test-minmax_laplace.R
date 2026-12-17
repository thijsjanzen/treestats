context("minmax_laplace")

test_that("usage", {
  if (requireNamespace("igraph")) {
    test_func <- function(phy) {
      df <- as.data.frame(cbind(phy$edge,
                                weight = phy$edge.length))
      g <- igraph::graph_from_data_frame(df, directed = FALSE)

      lapl_mat <- igraph::laplacian_matrix(g,
                                           normalization = "unnormalized",
                                           sparse = FALSE)
      ref <- eigen(lapl_mat)$values
      ref <- round(ref, digits = 10)
      return(ref)
    }

    min_ref <- function(phy) {
      ref <- test_func(phy)
      return(min(ref[ref > 1e-5]))
    }
    max_ref <- function(phy) {
      return(max(test_func(phy)))
    }

    # ltables with extinct lineages trigger an intended warning in
    # minmax_laplace(); mute only that one so other warnings still show
    quiet_minmax <- function(phy) {
      withCallingHandlers(
        treestats::minmax_laplace(phy),
        warning = function(w) {
          if (grepl("extinct lineages are present", conditionMessage(w))) {
            invokeRestart("muffleWarning")
          }
        })
    }

    min_treestats <- function(phy) {
      return(quiet_minmax(phy)$min)
    }
    max_treestats <- function(phy) {
      return(quiet_minmax(phy)$max)
    }
    standard_test(min_treestats, min_ref, tol = 1e-5)
    standard_test(max_treestats, max_ref)

    test_polytomies(min_treestats, min_ref, tol = 1e-5)
    test_polytomies(max_treestats, max_ref)
  }

  set.seed(42)
  focal_tree <- ape::rphylo(n = 5, birth = 1, death = 0)

  a1_1 <- treestats::minmax_laplace(focal_tree)

  # because treeCentrality is not available on CRAN, we precompute reference
  # values:
  # ref <-
  #    treeCentrality::computeSpectrum(focal_tree, weight = TRUE, dist = FALSE,
  #                                    full = TRUE, lap = TRUE, norm = FALSE)


  ref <- c(5.684185e-01, 4.343028e-01, 1.754782e-01, 1.248247e-01, 7.433148e-02,
           3.966736e-02, 3.384060e-02, 4.262393e-03, 3.699463e-17)
  ref <- round(ref, digits = 10)
  testthat::expect_equal(a1_1$min, min(ref[ref > 0]), tolerance = 0.01)

  testthat::expect_equal(a1_1$max, max(ref), tolerance = 0.01)

  ltab <- treestats::phylo_to_l(focal_tree)

  testthat::expect_equal(
    treestats::minmax_laplace(focal_tree),
    treestats::minmax_laplace(ltab))

  focal_tree <- ape::rphylo(n = 5, birth = 1, death = 0.2, fossils = TRUE)

  ref <- c(3.609466e+00,  2.997761e+00,  2.771082e+00,  1.951827e+00,
           1.704470e+00,  1.384831e+00,  9.340857e-01,  7.710821e-01,
           7.093589e-01,  3.099265e-01,  2.548943e-01,  1.853926e-01,
           1.459424e-01,  3.611505e-02,  1.862803e-02,  6.809262e-03,
           -1.202488e-16)
  ref <- round(ref, digits = 10)
  # ref <-
  #     treeCentrality::computeSpectrum(focal_tree, weight = TRUE, dist = FALSE,
  #                                      full = TRUE, lap = TRUE, norm = FALSE)
  a1_1 <- treestats::minmax_laplace(focal_tree)

  testthat::expect_equal(a1_1$min, min(ref[ref > 0]), tolerance = 0.001)

  testthat::expect_equal(a1_1$max, max(ref), tolerance = 0.001)

  ltab <- treestats::phylo_to_l(focal_tree)

  testthat::expect_warning(
    a2_1 <- treestats::minmax_laplace(ltab)
  )

  testthat::expect_equal(a2_1$min, min(ref[ref > 0]))
  testthat::expect_equal(a2_1$max, max(ref), tolerance = 0.001)

  # test rspectra use
  ref <- treestats::minmax_laplace(focal_tree,
                                   use_rspectra = FALSE)

  a2 <- treestats::minmax_laplace(focal_tree,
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
    lap <- diag(rowSums(adj)) - adj
    ev <- eigen(lap, symmetric = TRUE, only.values = TRUE)$values
    return(list(min = min(ev[ev > 1e-11 * max(ev)]), max = max(ev)))
  }

  set.seed(42)
  for (i in 1:10) {
    phy <- ape::rphylo(n = sample(5:150, 1), birth = 1, death = 0)
    testthat::expect_equal(treestats::minmax_laplace(phy), ref_func(phy))
    testthat::expect_equal(
      treestats::minmax_laplace(treestats::phylo_to_l(phy)),
      treestats::minmax_laplace(phy))
  }

  for (i in 1:10) {
    phy <- ape::rtree(sample(5:150, 1))
    if (i %% 2 == 0) {
      p2 <- ape::di2multi(phy, tol = 0.1)
      if (ape::is.rooted(p2)) phy <- p2
    }
    testthat::expect_equal(treestats::minmax_laplace(phy), ref_func(phy))
  }

  # very short branches: a fixed shift of 1e-9 would miss these eigenvalues
  phy <- ape::rphylo(n = 50, birth = 1, death = 0)
  phy$edge.length <- phy$edge.length * 1e-4
  testthat::expect_equal(treestats::minmax_laplace(phy), ref_func(phy))

  # a zero-length branch adds a second zero eigenvalue; the minimum is the
  # smallest strictly positive one
  phy <- ape::rtree(30)
  phy$edge.length[5] <- 0
  testthat::expect_equal(treestats::minmax_laplace(phy), ref_func(phy))
})

test_that("wrong_object", {
  test_abuse(treestats::minmax_laplace)
})
