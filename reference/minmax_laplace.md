# Laplacian Matrix properties

Calculates the eigenvalues of the Laplacian Matrix, where the Laplacian
matrix is the matrix representation of a graph, in this case a
phylogeny. By default, only the minimum positive and the maximum
eigenvalue are calculated, without building the matrix: for a tree, the
number of eigenvalues below any value x follows from a single pass from
the tips to the root (Jacobs & Trevisan 2011), so both eigenvalues are
found by bisection, in O(n) memory and for trees of any size.
Eigenvalues smaller than 1e-13 times the largest eigenvalue are treated
as zero.

## Usage

``` r
minmax_laplace(phy, use_rspectra = TRUE, force_min = FALSE)
```

## Arguments

- phy:

  phylo object or ltable

- use_rspectra:

  if TRUE (default), only the minimum and maximum eigenvalues are
  calculated, with the fast method described above (despite the name,
  RSpectra is no longer needed for this). If FALSE, all eigenvalues are
  calculated from the full matrix and returned as well, which is slow.

- force_min:

  deprecated and ignored: the minimum positive eigenvalue is now
  computed for trees of any size.

## Value

List with the minimum and maximum eigenvalues

## References

Chindelevitch, Leonid, et al. "Network science inspires novel tree shape
statistics." Plos one 16.12 (2021): e0259877.

Jacobs, David P., and Vilmar Trevisan. "Locating the eigenvalues of
trees." Linear Algebra and its Applications 434.1 (2011): 81-88.
