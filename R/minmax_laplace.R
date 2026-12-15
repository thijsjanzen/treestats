#' Laplacian Matrix properties
#' @description Calculates the eigenvalues of the Laplacian Matrix, where the
#' Laplacian matrix is the matrix representation of a graph, in this case a
#' phylogeny.
#' When the R package \pkg{RSpectra} is available, a faster
#' calculation can be used, which does not calculate all eigenvalues, but only
#' the maximum and minimum. As such, when using this option, the vector of all
#' eigenvalues is not returned.
#' @param phy phylo object or ltable
#' @param use_rspectra boolean to indicate whether the helping package RSpectra
#' should be used, in which case only the minimum and maximum values are
#' returned, and not the full list of eigenvalues, which makes the computation
#' much faster.
#' @param force_min deprecated and ignored: the minimum positive eigenvalue
#' is now computed with a sparse matrix, for trees of any size.
#' @return List with the minimum and maximum eigenvalues
#' @references  Chindelevitch, Leonid, et al. "Network science inspires novel
#' tree shape statistics." Plos one 16.12 (2021): e0259877.
#' @export
minmax_laplace <- function(phy,
                           use_rspectra = TRUE,
                           force_min = FALSE) {
  check_tree(phy,
             require_binary = FALSE,
             require_ultrametric = FALSE,
             require_rooted = FALSE)

  if (inherits(phy, "matrix")) {
    if (sum(phy[, 4] > -1))
      warning("minmax_laplace may give incorrect results for the minimal value due to conversion to a phylo object, when extinct lineages are present")  # nolint
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (inherits(phy, "phylo")) {

    if (!use_rspectra || !requireNamespace("RSpectra", quietly = TRUE)) {
      return(slow_calc_minmax_laplace(phy))
    }

    edges   <- phy$edge
    lengths <- phy$edge.length
    n_nodes <- max(edges)

    matvec_fun <- function(x, args) {
      Lx_tree_weighted(edges, lengths, x, n_nodes)
    }

    mat_size <- max(phy$edge)
    max_val <- RSpectra::eigs_sym(matvec_fun,
                                  n = mat_size,
                                  k = 1,
                                  which = "LA",
                                  opts = list(retvec = FALSE))$values

    sparse_mat <- sparse_tree_matrix(phy, laplacian = TRUE)
    min_val <- min_positive_eigenvalue(sparse_mat, max_val)
    return(list(min = min_val,
                max = max_val))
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

# Sparse matrix representation of a phylogeny: the weighted adjacency matrix,
# or the weighted Laplacian (degree matrix minus adjacency). A tree has only
# ~2n nonzero entries, so this stays small for any tree size.
sparse_tree_matrix <- function(phy, laplacian) {
  n <- max(phy$edge)
  # both triangles explicitly, so the result is a general dgCMatrix
  adj <- Matrix::sparseMatrix(i = c(phy$edge[, 1], phy$edge[, 2]),
                              j = c(phy$edge[, 2], phy$edge[, 1]),
                              x = c(phy$edge.length, phy$edge.length),
                              dims = c(n, n))
  if (laplacian) adj <- Matrix::Diagonal(x = Matrix::rowSums(adj)) - adj
  return(adj)
}

# Smallest strictly positive eigenvalue, via shift-invert. With a sparse
# matrix, RSpectra uses a sparse LU decomposition. Two stages:
# 1. a tiny shift relative to the largest eigenvalue locates the eigenvalue
#    robustly (a fixed shift such as 1e-9 skips real eigenvalues below it,
#    e.g. for trees with very short branches), but the nearly singular
#    shifted matrix limits precision to ~1e-7;
# 2. shifting to half that estimate separates it well from the zero
#    eigenvalue and gives full precision.
min_positive_eigenvalue <- function(sparse_mat, max_val) {
  rough <- RSpectra::eigs_sym(sparse_mat, k = 1, which = "BE",
                              sigma = 1e-12 * max_val,
                              opts = list(retvec = FALSE))$values
  RSpectra::eigs_sym(sparse_mat, k = 1, which = "BE",
                     sigma = 0.5 * rough,
                     opts = list(retvec = FALSE))$values
}
