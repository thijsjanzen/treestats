# Laplacian Matrix properties

Calculates the eigenvalues of the Laplacian Matrix, where the Laplacian
matrix is the matrix representation of a graph, in this case a
phylogeny. When the R package RSpectra is available, a faster
calculation can be used, which does not calculate all eigenvalues, but
only the maximum and minimum. As such, when using this option, the
vector of all eigenvalues is not returned.

## Usage

``` r
minmax_laplace(phy, use_rspectra = TRUE, force_min = FALSE)
```

## Arguments

- phy:

  phylo object or ltable

- use_rspectra:

  boolean to indicate whether the helping package RSpectra should be
  used, in which case only the minimum and maximum values are returned,
  and not the full list of eigenvalues, which makes the computation much
  faster.

- force_min:

  deprecated and ignored: the minimum positive eigenvalue is now
  computed with a sparse matrix, for trees of any size.

## Value

List with the minimum and maximum eigenvalues

## References

Chindelevitch, Leonid, et al. "Network science inspires novel tree shape
statistics." Plos one 16.12 (2021): e0259877.
