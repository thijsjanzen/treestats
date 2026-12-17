# Laplacian spectrum statistics, from RPANDA

Computes the distribution of eigenvalues for the modified graph
Laplacian of a phylogenetic tree, and several summary statistics of this
distribution. The modified graph Laplacian of a phylogeny is given by
the difference between its' distance matrix (e.g. all pairwise distances
between all nodes), and the degree matrix (e.g. the diagonal matrix
where each diagonal element represents the sum of branch lengths to all
other nodes). Each row of the modified graph Laplacian sums to zero. For
a tree with n tips, there are at most \\N = 2n-1\\ nodes, and hence the
modified graph Laplacian is represented by a \\N x N\\ matrix. Where
RPANDA relies on the package igraph to calculate the modified graph
Laplacian, the treestats package uses C++ to directly calculate the
different entries in the matrix. The eigenvalues are found without
building the dense distance matrix: the inverse of the distance matrix
of a tree is sparse plus a rank-one term (Bapat et al. 2005), so the
number of eigenvalues below any value follows from one pass over the
tree, and all eigenvalues are found by bisection. This takes O(N^2) time
and O(N) memory, instead of O(N^3) time and O(N^2) memory, and can use
several threads. For small trees (fewer than 600 nodes), where the dense
matrix is faster, and for trees with branches shorter than 1e-8 times
the longest branch (including zero-length branches), the dense matrix is
used.

## Usage

``` r
laplacian_spectrum(phy, num_threads = getOption("treestats.num_threads", 1))
```

## Arguments

- phy:

  phy

- num_threads:

  number of threads used to compute the eigenvalues of larger trees.
  Defaults to the option `treestats.num_threads`, or 1 if that is not
  set, e.g. `options(treestats.num_threads = 4)`. It is limited to the
  number of cores of the machine, and to 2 during R CMD check (when
  `_R_CHECK_LIMIT_CORES_` is set). All threads have finished when the
  function returns.

## Value

list with five components: 1) eigenvalues the vector of eigen values, 2)
principal_eigenvalue the largest eigenvalue of the spectral density
distribution 3) asymmetry the skewness of the spectral density
distribution 4) peak_height the largest y-axis value of the spectral
density distribution and 5) eigengap the position of the largest
difference between eigenvalues, giving the number of modalities in the
tree.

## References

Eric Lewitus, Helene Morlon, Characterizing and Comparing Phylogenies
from their Laplacian Spectrum, Systematic Biology, Volume 65, Issue 3,
May 2016, Pages 495–507, https://doi.org/10.1093/sysbio/syv116

Bapat, R. B., Kirkland, S. J., and Neumann, M. "On distance matrices and
Laplacians." Linear Algebra and its Applications 401 (2005): 193-209.
