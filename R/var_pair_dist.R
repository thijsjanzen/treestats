#' Variance of all pairwise distances.
#' @description After calculating all pairwise distances between all tips,
#' this function takes the variance across these values.
#' @param phy phylo object or ltable
#' @return Variance in pairwise distance
#' @references  Webb, C., D. Ackerly, M. McPeek, and M. Donoghue. 2002.
#' Phylogenies and community ecology. Annual Review of Ecology and
#' Systematics 33:475-505.
#' @details The population variance (divided by the number of tip pairs,
#' n(n - 1)/2) is returned, not the sample variance returned by stats::var().
#' @export
var_pair_dist <- function(phy) {
  phy <- check_tree(phy,
                    require_binary = FALSE,
                    require_ultrametric = FALSE,
                    require_rooted = FALSE)

  if (inherits(phy, "matrix")) {
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (inherits(phy, "phylo")) {

    if (ape::is.rooted(phy) && check_binary(phy)) {
       return(calc_var_mpd_cpp(phy))
    } else {
      # unrooted or non-binary trees; population variance
      return(calc_pair_dist_moments_cpp(phy)[[2]])
    }
  }
  stop("input object has to be phylo or ltable")
}
