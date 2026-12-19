#' Cherry index
#' @description Calculate the number of cherries, from the phyloTop package.
#' A cherry is a pair of sister tips.
#' @param input_obj phylo object or ltable
#' @param normalization "none", "yule", or "pda", the found number of
#' cherries is divided by the expected number, following
#' McKenzie & Steel 2000.
#' @return number of cherries
#' @references McKenzie, Andy, and Mike Steel. "Distributions of cherries for
#' two models of trees." Mathematical biosciences 164.1 (2000): 81-92.
#' @export
cherries <- function(input_obj, normalization = "none") {
  normalization <- check_normalization_key(normalization)
  input_obj <- check_tree(input_obj,
                          require_binary = FALSE,
                          require_ultrametric = FALSE,
                          require_rooted = FALSE)

  num_cherries <- 0

  if (inherits(input_obj, "matrix")) {
    num_cherries <- cherries_ltable_cpp(input_obj)
  } else if (inherits(input_obj, "phylo")) {
    num_cherries <- cherries_cpp(as.vector(t(input_obj$edge)))
  } else {
    stop("input object has to be phylo or ltable")
  }

  if (normalization == "yule") {
    if (inherits(input_obj, "matrix")) {
      n <- length(input_obj[, 1])
    }
    if (inherits(input_obj, "phylo")) {
      n <- length(input_obj$tip.label)
    }
    expected_num_cherries <- n / 3
    num_cherries <- num_cherries / expected_num_cherries
  }

  if (normalization == "pda") {
    if (inherits(input_obj, "matrix")) {
      n <- length(input_obj[, 1])
    }
    if (inherits(input_obj, "phylo")) {
      n <- length(input_obj$tip.label)
    }
    expected_num_cherries <- n / 4
    num_cherries <- num_cherries / expected_num_cherries
  }

  return(num_cherries)
}



#' modified Cherry index
#' @description Calculate the number of leaves that are not cherries.
#' A cherry is a pair of sister tips.
#' @param phy phylo object or ltable
#' @return number of leaves that are not cherries
#' @references Fischer, M., Herbst, L., Kersting, S., Kühn, A. L., & Wicke, K.
#' (2023). Tree balance indices: A comprehensive survey.
#' Springer International Publishing. https://doi.org/10.1007/978-3-031-39800-1
#' Kersting & Fischer (2021) Mathematical Biosciences 341:108690
#' (doi: 10.1016/j.mbs.2021.108690)
#' @export
modified_cherry_index <- function(phy) {

  phy <- check_tree(phy,
                    require_binary = TRUE,
                    require_ultrametric = FALSE,
                    require_rooted = FALSE)
  if (inherits(phy, "matrix")) {
    phy <- treestats::l_to_phylo(phy, drop_extinct = FALSE)
  }
  if (inherits(phy, "phylo")) {

    num_cherries <- treestats::cherries(phy)

    num_leaves <- treestats::number_of_lineages(phy)
    mCherry <- num_leaves - 2 * num_cherries
    return(mCherry)
  }

  stop("input object has to be phylo or ltable")
}
