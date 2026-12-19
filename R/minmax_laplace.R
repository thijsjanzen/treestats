#' Laplacian Matrix properties
#' @description Calculates the eigenvalues of the Laplacian Matrix, where the
#' Laplacian matrix is the matrix representation of a graph, in this case a
#' phylogeny.
#' By default, only the minimum positive and the maximum eigenvalue are
#' calculated, without building the matrix: for a tree, the number of
#' eigenvalues below any value x follows from a single pass from the tips to
#' the root (Jacobs & Trevisan 2011), so both eigenvalues are found by
#' bisection, in O(n) memory and for trees of any size. Eigenvalues smaller
#' than 1e-13 times the largest eigenvalue are treated as zero.
#' @param phy phylo object or ltable
#' @param use_rspectra if TRUE (default), only the minimum and maximum
#' eigenvalues are calculated, with the fast method described above (despite
#' the name, RSpectra is no longer needed for this). If FALSE, all eigenvalues
#' are calculated from the full matrix and returned as well, which is slow.
#' @param force_min deprecated and ignored: the minimum positive eigenvalue
#' is now computed for trees of any size.
#' @return List with the minimum and maximum eigenvalues
#' @references  Chindelevitch, Leonid, et al. "Network science inspires novel
#' tree shape statistics." Plos one 16.12 (2021): e0259877.
#'
#' Jacobs, David P., and Vilmar Trevisan. "Locating the eigenvalues
#' of trees." Linear Algebra and its Applications 434.1 (2011): 81-88.
#' @export
minmax_laplace <- function(phy,
                           use_rspectra = TRUE,
                           force_min = FALSE) {
  phy <- check_tree(phy,
                    require_binary = FALSE,
                    require_ultrametric = FALSE,
                    require_rooted = FALSE)

  if (inherits(phy, "matrix")) {
    if (sum(phy[, 4] > -1))
      warning("minmax_laplace may give incorrect results for the minimal value due to conversion to a phylo object, when extinct lineages are present")  # nolint
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (inherits(phy, "phylo")) {

    # all eigenvalues: full matrix, slow
    if (!use_rspectra) {
      return(slow_calc_minmax_laplace(phy))
    }

    # minimum and maximum: eigenvalue counting on the tree plus bisection,
    # no matrix needed (see tree_eigen.h)
    res <- minmax_laplace_cpp(phy)
    if (is.nan(res$min)) res$min <- NA_real_
    if (is.nan(res$max)) res$max <- NA_real_
    return(list(min = res$min,
                max = res$max))
  }
  stop("input object has to be phylo or ltable")
}


slow_calc_minmax_laplace <- function(phy) {

  mat_size <- max(phy$edge)
  if (mat_size > 46340) {  # floor(sqrt(2^31 - 1)))
    stop("tree too big, memory allocation fail")
  }

  lap_mat <- matrix(0, mat_size, mat_size)
  lap_mat[phy$edge] <- ifelse(rep(TRUE, mat_size - 1), # weight is always true
                              phy$edge.length, 1)

  lap_mat <- lap_mat + t(lap_mat)
  degrees <- rowSums(lap_mat)
  lap_mat <- diag(degrees) - lap_mat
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
