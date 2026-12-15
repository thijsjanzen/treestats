# Smallest positive eigenvalue of the adjacency matrix

Calculates the smallest positive eigenvalue of the adjacency matrix of a
tree, weighted by branch length (the minimum returned by
[`minmax_adj`](https://thijsjanzen.github.io/treestats/reference/minmax_adj.md)),
without building a matrix. For a tree, the number of eigenvalues below
any value x follows from a single pass from the tips to the root (Jacobs
& Trevisan 2011), so the eigenvalue is found by bisection in O(n log(1 /
tolerance)) time and O(n) memory. Zero eigenvalues, which trees often
have many of, do not affect the result. Eigenvalues smaller than 1e-13
times the largest eigenvalue are treated as zero.

## Usage

``` r
min_adj_eigenvalue(phy)
```

## Arguments

- phy:

  phylo object or ltable

## Value

Smallest positive eigenvalue, or NA if there is none.

## References

Jacobs, David P., and Vilmar Trevisan. "Locating the eigenvalues of
trees." Linear Algebra and its Applications 434.1 (2011): 81-88.

Chindelevitch, Leonid, et al. "Network science inspires novel tree shape
statistics." Plos one 16.12 (2021): e0259877.
