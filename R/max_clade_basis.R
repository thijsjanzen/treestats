#' Maximum Clade-basis statistic
#' @description The Maximum Clade-basis statistic measures consistency with the
#' Yule model, such that the statistic is maximized for a Yule tree. Values
#' lower than those expected under a Yule tree are indicative of the focal tree
#' not being the result of a Yule process. Although the statistic can also be
#' calculated for non-binary trees, the interpretation of the statistic is
#' unclear for non-binary trees.
#' @param phy phylogeny or ltable
#' @param normalization normalization, either 'none' (default) or yule
#' @return Statistic
#' @references Bauman, D. J., & Rosenberg, N. A. (2026). Basis statistics for
#' phylogenetic tree shape: tree balance formulas beyond expectations. arXiv
#' preprint arXiv:2610.40894.
#' @export
max_clade_basis <- function(phy, normalization = "none") {

  normalization <- check_normalization_key(normalization)

  phy <- check_tree(phy,
                    require_binary = FALSE,
                    require_ultrametric = FALSE,
                    require_rooted = TRUE)

  if (inherits(phy, "matrix")) {
    return(calc_max_clade_basis_ltable_cpp(phy, normalization))
  }
  if (inherits(phy, "phylo")) {
    return(calc_max_clade_basis_cpp(as.vector(t(phy$edge)), normalization))
  }
  stop("input object has to be phylo or ltable")
}



#' c_k spectrum
#' @description The C_k spectrum returns a vector of the number of all subtrees
#' of size k. This can in turn be used in other statistics or functions
#' @param phy phylogeny or ltable
#' @return C_k spectrum
#' @references Bauman, D. J., & Rosenberg, N. A. (2026). Basis statistics for
#' phylogenetic tree shape: tree balance formulas beyond expectations. arXiv
#' preprint arXiv:2610.40894.
#' @export
c_k_spectrum <- function(phy) {

  phy <- check_tree(phy,
                    require_binary = FALSE,
                    require_ultrametric = FALSE,
                    require_rooted = TRUE)

  if (inherits(phy, "matrix")) {
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (inherits(phy, "phylo")) {
    res <- calc_c_k_dist_cpp(as.vector(t(phy$edge)))
    res <- res[-c(1, 2)] # remove 0 & 1 tips and the root
    names(res) <- 2:(1 + length(res))
    return(res)
  }
  stop("input object has to be phylo or ltable")
}
