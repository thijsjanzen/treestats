#' Adjancency Matrix properties
#' @description Calculates the eigenvalues of the Adjancency Matrix, where the
#' Adjacency matrix is a square matrix indicate whether pairs of vertices
#' are adjacent or not on a graph - here, entries in the matrix indicate
#' connections between nodes (and betweens nodes and tips). Entries in the
#' adjacency matrix are weighted by branch length. Then, using the adjacency
#' matrix, we calculate the spectral properties of the matrix, e.g. the
#' minimum positive and maximum positive eigenvalues of the matrix.
#' By default, only the minimum positive and the maximum eigenvalue are
#' calculated, without building the matrix: for a tree, the number of
#' eigenvalues below any value x follows from a single pass from the tips to
#' the root (Jacobs & Trevisan 2011), so both eigenvalues are found by
#' bisection, in O(n) memory and for trees of any size. Zero eigenvalues,
#' which trees often have many of, do not affect the result. Eigenvalues
#' smaller than 1e-13 times the largest eigenvalue are treated as zero.
#' @param phy phylo object or ltable
#' @param use_rspectra if TRUE (default), only the minimum and maximum
#' eigenvalues are calculated, with the fast method described above (despite
#' the name, RSpectra is no longer needed for this). If FALSE, all eigenvalues
#' are calculated from the full matrix and returned as well, which is slow
#' and limited to trees with fewer than 46341 nodes.
#' @param force_min deprecated and ignored: the minimum positive eigenvalue
#' is now computed for trees of any size.
#' @return List with the minimum and maximum eigenvalues
#' @references  Chindelevitch, Leonid, et al. "Network science inspires novel
#' tree shape statistics." Plos one 16.12 (2021): e0259877.
#'
#' Jacobs, David P., and Vilmar Trevisan. "Locating the eigenvalues
#' of trees." Linear Algebra and its Applications 434.1 (2011): 81-88.
#' @export
minmax_adj <- function(phy, use_rspectra = TRUE, force_min = FALSE) {
  phy <- check_tree(phy,
                    require_binary = FALSE,
                    require_ultrametric = FALSE,
                    require_rooted = FALSE)

  if (inherits(phy, "matrix")) {
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (inherits(phy, "phylo")) {

    # all eigenvalues: full matrix, slow and restricted in size
    if (!use_rspectra) {
      return(slow_calc(phy))
    }

    # minimum and maximum: eigenvalue counting on the tree plus bisection,
    # no matrix needed (see tree_eigen.h)
    res <- minmax_adj_cpp(phy)
    if (is.nan(res$min)) res$min <- NA_real_
    if (is.nan(res$max)) res$max <- NA_real_
    return(list(min = res$min,
                max = res$max))
  }

  stop("input object has to be phylo or ltable")
}


#' @keywords internal
slow_calc <- function(phy) {

  # prepping matrix in Rcpp yields no speed gain
  mat_size <- max(phy$edge)

  if (mat_size > 10000) {
    warning("calculating all eigenvalues without RSpectra can be slow
              for large trees")
  }

  if (mat_size > 46340) {  # floor(sqrt(2^31 - 1)))
    stop("tree too big, memory allocation fail")
  }
  lap_mat <- matrix(0, mat_size, mat_size)
  lap_mat[phy$edge] <- phy$edge.length
  lap_mat <- lap_mat + t(lap_mat)

  eigen_vals <- eigen(lap_mat,
                      symmetric = TRUE,
                      only.values = TRUE)$values

  eigen_vals <- round(eigen_vals, digits = 10)

  max_val <- max(eigen_vals)
  min_val <- min(eigen_vals[eigen_vals > 0])
  return(list("max" = max_val,
              "min" = min_val,
              "values" = eigen_vals))
}
