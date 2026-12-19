#' Diameter statistic
#' @description The Diameter of a tree is defined as the maximum length of a
#' shortest path. When taking branch lengths into account, this is equal to
#' twice the crown age.
#' For an unrooted tree, distances are measured on the tree as given, so the
#' unweighted diameter can be 1 smaller than for the rooted version of the
#' same tree.
#' @param phy phylo object or ltable
#' @param weight if TRUE, uses branch lengths.
#' @return Diameter
#' @references  Chindelevitch, Leonid, et al. "Network science inspires novel
#' tree shape statistics." PloS one 16.12 (2021): e0259877.
#' @export
diameter <- function(phy,
                     weight = FALSE) {

  phy <- check_tree(phy,
                    require_binary = FALSE,
                    require_ultrametric = FALSE,
                    require_rooted = FALSE)

  if (inherits(phy, "matrix")) {
    diam_stat <- calc_diameter_ltable_cpp(phy, weight)
    return(diam_stat)
  }
  if (inherits(phy, "phylo")) {
    # works for rooted and unrooted trees, including polytomies
    diam_stat <- calc_diameter_cpp(as.vector(t(phy$edge)),
                                   phy$edge.length,
                                   weight)
    return(diam_stat)
  }
  stop("input object has to be phylo or ltable")
}
