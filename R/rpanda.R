#' @keywords internal
integr <- function(x, f) {
  # get lengths of var and integrand
  n <- length(x)

  # trapezoidal integration
  integral <- 0.5 * sum((x[2:n] - x[1:(n - 1)]) * (f[2:n] + f[1:(n - 1)]))

  # print definite integral
  return(integral)
}


#' @keywords internal
skew_ness <- function(x) {
  n <- length(x)
  return((sum((x - mean(x)) ^ 3) / n) / (sum((x - mean(x)) ^ 2) / n) ^ (3 / 2))
}

#' Laplacian spectrum statistics, from RPANDA
#' @description Computes the distribution of eigenvalues for the modified graph
#' Laplacian of a phylogenetic tree, and several summary statistics of this
#' distribution. The modified graph Laplacian of a phylogeny is given by the
#' difference between its' distance matrix (e.g. all pairwise distances between
#' all nodes), and the degree matrix (e.g. the diagonal matrix where each
#' diagonal element represents the sum of branch lengths to all other nodes).
#' Each row of the modified graph Laplacian sums to zero. For a tree with n
#' tips, there are at most \eqn{N = 2n-1} nodes, and hence the modified graph
#' Laplacian is represented by a \eqn{N x N} matrix. Where RPANDA relies on the
#' package igraph to calculate the modified graph Laplacian, the treestats
#' package uses C++ to directly calculate the different entries in the matrix.
#' The eigenvalues are found without building the dense distance matrix: the
#' inverse of the distance matrix of a tree is sparse plus a rank-one term
#' (Bapat et al. 2005), so the number of eigenvalues below any value follows
#' from one pass over the tree, and all eigenvalues are found by bisection.
#' This takes O(N^2) time and O(N) memory, instead of O(N^3) time and
#' O(N^2) memory, and can use several threads. For small trees (fewer than
#' 600 nodes), where the dense matrix is faster, and for trees with branches
#' shorter than 1e-8 times the longest branch (including zero-length
#' branches), the dense matrix is used.
#' @param phy phy
#' @param num_threads number of threads used to compute the eigenvalues of
#' larger trees. Defaults to the option \code{treestats.num_threads}, or 1
#' if that is not set, e.g. \code{options(treestats.num_threads = 4)}. It is
#' limited to the number of cores of the machine, and to 2 during
#' R CMD check (when \code{_R_CHECK_LIMIT_CORES_} is set). All threads have
#' finished when the function returns.
#' @return list with five components: 1) eigenvalues the vector of eigen
#' values, 2) principal_eigenvalue the largest eigenvalue of the spectral
#' density distribution 3) asymmetry the skewness of the spectral density
#' distribution 4) peak_height the largest y-axis value of the spectral
#' density distribution and 5) eigengap the position of the largest
#' difference between eigenvalues, giving the number of modalities in the tree.
#' @references Eric Lewitus, Helene Morlon, Characterizing and Comparing
#' Phylogenies from their Laplacian Spectrum, Systematic Biology, Volume 65,
#' Issue 3, May 2016, Pages 495–507, https://doi.org/10.1093/sysbio/syv116
#'
#' Bapat, R. B., Kirkland, S. J., and Neumann, M. "On distance matrices and
#' Laplacians." Linear Algebra and its Applications 401 (2005): 193-209.
#' @export
laplacian_spectrum <- function(phy,
                               num_threads = getOption("treestats.num_threads",
                                                       1)) {

  phy <- check_tree(phy,
                    require_binary = FALSE,
                    require_ultrametric = FALSE,
                    require_rooted = FALSE)

  if (inherits(phy, "matrix")) {
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (!inherits(phy, "phylo")) {
    stop("input object has to be phylo or ltable")
  }
  n <- length(phy$tip.label)
  m <- n - 1
  nm <- n + m

  dens_rpanda <- function(x,
                          bw = stats::bw.nrd0,
                          n = 4096,
                          from = min(x) - 3 * sd, to = max(x) + 3 * sd,
                          adjust = 1,
                          ...) {
    if (has_na <- any(is.na(x))) {
      x <- stats::na.omit(x)
      if (length(x) == 0)
        stop("no finite or non-missing data!")
    }
    sd <- (if (is.numeric(bw))
      bw[1]
      else bw(x)) * adjust
    xx <- seq(from, to, len = n)

    # equal to rowMeans(outer_cpp(xx, x, sd)), without the n x length(x)
    # matrix
    y <- kde_grid_cpp(from, to, n, x, sd)

    structure(list(x = xx,
                   y = y,
                   bw = sd,
                   call = match.call(),
                   n = length(x),
                   data.name = deparse(substitute(x)),
                   has.na = has_na),
              class = "density")
  }

  phy <- ape::reorder.phylo(phy)

  # Without a dense matrix (O(N) memory, O(N^2) time), unless the tree is
  # small (the dense matrix is faster there), or branches are extremely short
  # relative to the longest one: that method uses the inverse of the distance
  # matrix, which involves 1 / branch length, and loses precision below a
  # ratio of about 1e-8.
  bl <- phy$edge.length
  if (nm >= 600 && min(bl) > 1e-8 * max(bl)) {
    x <- get_eigen_values_tree_cpp(phy, check_num_threads(num_threads))
  } else {
    # the dense matrix needs nm^2 entries
    if (nm > 46340) { # sqrt(2^31 - 1) #nolint
      stop("tree too big: branch lengths differ too much in size (more than ",
           "1e8-fold) for the method for large trees")
    }
    x <- get_eigen_values_arma_cpp(phy)
  }
  x <- sort(x, decreasing = TRUE)

  d <- dens_rpanda(log(x))
  dsc <- d$y / (integr(d$x, d$y))
  principal_eigenvalue <- max(x)
  skewness <- skew_ness(x)
  peak_height <- max(dsc)
  gaps <- abs(diff(x))
  gap_mat <- as.matrix(gaps)  # nolint
  modalities <- seq_along(gap_mat)
  gap_mat_col <- cbind(modalities, gap_mat)  # nolint
  eigen_gap <- subset(gap_mat_col, gap_mat_col[, 2] == max(gap_mat_col[, 2]))
  res <- list(eigenvalues = x,
              principal_eigenvalue = principal_eigenvalue,
              asymmetry = skewness,
              peakedness = peak_height,
              eigengap = eigen_gap[, 1])
  return(res)
}

#' Number of threads to use, restricted for CRAN
#' @description Checks the requested number of threads, and limits it to 2
#' when R CMD check limits the number of cores (_R_CHECK_LIMIT_CORES_).
#' The C++ code further limits it to the number of cores of the machine.
#' @param num_threads requested number of threads
#' @return number of threads to use
#' @keywords internal
check_num_threads <- function(num_threads) {
  valid <- is.numeric(num_threads) && length(num_threads) == 1 &&
    isTRUE(num_threads >= 1 && num_threads == round(num_threads))
  if (!valid) {
    stop("num_threads should be a single whole number of at least 1")
  }
  limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (nzchar(limit) && tolower(limit) != "false") {
    num_threads <- min(num_threads, 2)
  }
  return(as.integer(num_threads))
}
