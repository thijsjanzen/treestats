# Adjancency Matrix properties

Calculates the eigenvalues of the Adjancency Matrix, where the Adjacency
matrix is a square matrix indicate whether pairs of vertices are
adjacent or not on a graph - here, entries in the matrix indicate
connections between nodes (and betweens nodes and tips). Entries in the
adjacency matrix are weighted by branch length. Then, using the
adjacency matrix, we calculate the spectral properties of the matrix,
e.g. the minimum positive and maximum positive eigenvalues of the
matrix. When the R package RSpectra is available, a faster calculation
can be used, which does not calculate all eigenvalues, but only the
maximum and minimum. As such, when using this option, the vector of all
eigenvalues is not returned. The maximum is then found with RSpectra,
without building the matrix. The minimum positive eigenvalue is found
without any matrix as well: for a tree, the number of eigenvalues below
any value x follows from a single pass from the tips to the root (Jacobs
& Trevisan 2011), so the eigenvalue is found by bisection, in O(n)
memory and for trees of any size. Zero eigenvalues, which trees often
have many of, do not affect the result. Eigenvalues smaller than 1e-13
times the largest eigenvalue are treated as zero.

## Usage

``` r
minmax_adj(phy, use_rspectra = TRUE, force_min = FALSE)
```

## Arguments

- phy:

  phylo object or ltable

- use_rspectra:

  boolean to indicate whether the helping package RSpectra should be
  used, in which case only the minimum and maximum values are returned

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
