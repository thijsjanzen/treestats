# Changelog

## Version 1.75.17

- diameter, wiener, max_closeness, mean_pair_dist, var_pair_dist and psv
  no longer build a distance matrix for unrooted or multifurcating
  trees. They now work for trees of any size (previously, memory ran out
  for trees with about 10000 tips, and ape refused trees with more than
  23170 tips).
- laplacian_spectrum no longer stops for trees with more than 23170
  tips; the limit now only applies to the dense matrix method, which is
  used for small trees or for trees with extremely short branches.
- diameter: the documentation now correctly describes unrooted trees.
- Fixed: for phylo objects whose edges were not in cladewise order (for
  example after ape::reorder.phylo(phy, “postorder”)), several
  statistics gave wrong results, among which var_pair_dist, wiener,
  max_closeness, mntd, max_betweenness, crown_age, tree_height,
  pigot_rho, beta_statistic, branching_times and phylogenetic_diversity.
  Trees are now reordered to cladewise order first, which costs nothing
  for trees that are already in cladewise order.
- Fixed: nLTT on phylo objects with tips at different heights read
  beyond the end of a vector, which gave arbitrary results (seen on
  Windows). Node times are now measured back from the tip farthest from
  the root; results for ultrametric trees and for trees with extinct
  lineages are unchanged.

## Version 1.75.16

CRAN release: 2026-12-17

- beta_statistic: the COBYLA algorithm has been removed, as it
  occasionally stopped before reaching the optimum. The default is now
  “subplex”. The likelihood is now computed in double precision, the
  optimizer no longer fails near the lower bound of beta = -2, and
  ltables with extinct lineages give the same result as the
  corresponding phylo object.
- beta_statistic and mntd are much faster for large trees.
- minmax_laplace: like minmax_adj, the minimum positive and maximum
  eigenvalues are found without building a matrix, for trees of any size
  and without needing RSpectra. The minimum is now also correct for
  trees with very short branches.
- minmax_adj: the minimum positive and maximum eigenvalues are now found
  without building a matrix (eigenvalue counting on the tree plus
  bisection), for trees of any size, and without needing RSpectra. This
  also fixes inaccurate minima for trees with very short branches.
- laplacian_spectrum: the eigenvalues are computed without building the
  dense distance matrix (O(N^2) time and O(N) memory instead of O(N^3)
  and O(N^2)), and the spectral density without building a 4096 x n
  matrix. For a tree with 2000 tips this is about 10 times faster. Each
  pass over the tree evaluates 8 values at once, and the eigenvalues of
  larger trees can be computed on several threads, with the new argument
  num_threads or options(treestats.num_threads = …) (default: 1 thread).
- Added the Colless-like index (this is especially usefull for
  polytomous trees)
- Added clear error messages when using phylo_to_l on a tree without
  branch lengths

## Version 1.74.16

- Added the modified cherries index.
- Fixed support of the j_one statistic for polytomous trees
- Updated speed figures

## Version 1.73.15

- Added the weighted l1 statistic.

## Version 1.72.15

- Added the c_k spectrum function, related to the max_clade_basis
  statistic

## Version 1.72.14

- Added the max_clade_basis statistic, following equation 7.2 from
  Bauman & Rosenberg, arXiv:2610.40894.

## Version 1.71.14

- Added Yule expectation corrections for the following statistics:
  ew_colless, rogers, sshape, total_internal_path, total_path,
  avg_vertex_depth, stairs1 and stairs2, following the publication by
  Bauman & Rosenberg, arXiv:2610.40894.

## Version 1.71.13

CRAN release: 2026-08-24

- Polytomies were not handled correctly, and code for the following
  statistics was adjusted accordingly: ILnumber, entropy_j,
  tot_internal_path, tot_path, max_width, max_del_width, max_depth,
  mw_over_md, phylogenetic_diversity, var_pair_dist and var_leaf_depth.
- Several statistics previously not available for non-binary trees were
  expanded to be applicable to non-binary trees as well (use at your own
  discretion, as normalization constants might not be applicable): b1,
  b2, cherries, pitchforks, double_cherries, sackin index, total
  cophenetic index, area_per_pair and average_leaf_depth. max_closeness,
  area_per_pair and average_leaf_depth.
- For an overview of which statistics can be used with non-binary trees,
  please consult the table in the README file, which has been updated
  accordingly.

## Version 1.71.12

CRAN release: 2026-06-16

- Updated calculation of how to crown age was calculated to avoid
  edge-case miscalculations, and to speed up calculation as well.

## Version 1.71.11

- Added inverse sum of branch lengths statistic.

## Version 1.70.11

CRAN release: 2026-05-20

- Replaced ::Rf_error with Rcpp::stop()
- Added vignette on the effect of tree size
- Added vignette visualizing correlations between statistics

## Version 1.70.10

- Added matrix-free calculations for eigenvalue related calculations,
  for the eigenvector and the adjacency matrix related summary
  statistics. These are no longer restricted by tree size (although for
  very large trees, calculations might still take considerable time,
  scaling is much better now).
- Added matrix-free calculations for the min_max laplacian function
- Note that the RPANDA related statistics are NOT matrix free possible:
  these require all distances between all tips and all nodes, which can
  not be done matrix-free (so these are restricted to trees \< ~20k
  nodes, and relatively slow).

## Version 1.70.9

- Added function to calculate statistics for large trees, which skips
  several distance matrix based statistics that can cause extreme memory
  usage

## Version 1.70.8

CRAN release: 2025-11-12

- Removed all references and vignettes making use of the package abcrf,
  as this is longer available on CRAN.
- Improved compliance to noSuggests CRAN policy.

## Version 1.70.7

CRAN release: 2025-09-11

- Fixed numerical issue in calculating mean pair distance for very large
  trees
- Now use armadillo to calculate Eigen values.
- Added the function ‘sshape’, which was previously called the blum
  statistic (the blum function remains available as well). Thanks Sophie
  Kersting for pointing this out!
- Polished the manual.

## Version 1.70.6

- Added support for unrooted trees
- Added check if tree is unrooted, and aborting if statistic does not
  support this
- Updated reference table in the README file, showing which statistics
  are available for unrooted trees, and which statistics (appear) to be
  affected by root position
- Using treebalance functions when treestats functions do not suffice
  (e.g. for rquartet for polytomous trees)
- Updated Wiener test, to include distance matrix based calculation

## Version 1.70.5

CRAN release: 2024-08-26

- Updated references.

## Version 1.70.4

CRAN release: 2024-07-17

- Removed C++20 dependency

## Version 1.70.3

- Version numbering has improved to include the number of statistics
  available.

## Version 1.1.3

- Reduced dependencies, Matrix and RSpectra are no longer required (but
  availability will improve speed!)
- calc_all_stats, calc_topology_stats and calc_brts_stats no longer
  return a named list, but return a named vector, for ease of rapid
  calculation across many trees

## Version 1.1.2

- Removed dependencies to nodeSub by integrating functions to generate
  fully balanced and unbalanced into treestats.
- Renamed ‘calc_balance_stats’ to ‘calc_topology_stats’, and included
  only statistics that take the topology (without the branch lengths)
  into account.

## Version 1.1.1

- Added the following statistics:
  - minimum(\>0) eigenvalue of the Adjacency matrix
  - maximum eigenvalue of the Adjacency matrix
  - minimum(\>0) eigenvalue of the Laplacian matrix
  - maximum eigenvalue of the Laplacian matrix
  - double cherries
  - root imbalance
  - four prong
  - Renamed eigenvector to eigen_centrality (in line with the analogous
    function in igraph)

## Version 1.1.0

- Added several new statistics:
  - Colless-corrected
  - Colless-Quadratic
  - Total path index
  - Total internal path index
  - Average vertex depth
  - Max Width over Max Depth

## Version 1.0.7

- Added checks to each statistic verifying the statistic requires an
  ultrametric or binary tree - this should avoid some rare instances
  where memory access violations would pop up when providing a
  non-binary tree to a statistic assuming a binary input phylogeny. Many
  thanks to Fien Strijthaegen for pointing this out.

## Version 1.0.6

- Added treeness statistic

## Version 1.0.5

CRAN release: 2024-01-30

- Squashed a bug in imbalance_steps that would incorrectly calculate for
  smaller trees
- Added bioRxiv link to DESCRIPTION
- Added CITATION file

## Version 1.0.4

- Corrected wording of variation in branch length statistics to
  correctly reflect variance, instead of variation

## Version 1.0.3

CRAN release: 2024-01-12

- First release to CRAN
