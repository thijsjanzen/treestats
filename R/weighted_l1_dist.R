#' Weighted l1 distance
#' @description The weighted l1 distance represents the D index, which is
#' defined as the distance between the observed distribution of subtrees, and
#' the expected distribution of subtrees under the Yule model. For each number
#' k of subtrees of size z, we calculate z * abs(f_n_z - p_n_z), where f_n_z is
#' the frequency of subtrees of size z (e.g. k / (n - 2)) and p_n_z is the
#' expected frequency of subtrees of size z under the Yule model, which is given
#' by n / (n - 1) * 2 / (z * (z + 1)).
#' @param phy phylogeny or ltable
#' @return Statistic
#' @references Bauman, D. J., & Rosenberg, N. A. (2026). Basis statistics for
#' phylogenetic tree shape: tree balance formulas beyond expectations. arXiv
#' preprint arXiv:2610.40894.
#' @export
weighted_l1_dist <- function(phy) {

  check_tree(phy,
             require_binary = TRUE,
             require_ultrametric = FALSE,
             require_rooted = TRUE)

  if (inherits(phy, "matrix")) {
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (inherits(phy, "phylo")) {
    return(weighl1_dist_cpp(as.vector(t(phy$edge))))
  }
  stop("input object has to be phylo or ltable")
}
