# Weighted l1 distance

The weighted l1 distance represents the D index, which is defined as the
distance between the observed distribution of subtrees, and the expected
distribution of subtrees under the Yule model. For each number k of
subtrees of size z, we calculate z \* abs(f_n_z - p_n_z), where f_n_z is
the frequency of subtrees of size z (e.g. k / (n - 2)) and p_n_z is the
expected frequency of subtrees of size z under the Yule model, which is
given by n / (n - 1) \* 2 / (z \* (z + 1)).

## Usage

``` r
weighted_l1_dist(phy)
```

## Arguments

- phy:

  phylogeny or ltable

## Value

Statistic

## References

Bauman, D. J., & Rosenberg, N. A. (2026). Basis statistics for
phylogenetic tree shape: tree balance formulas beyond expectations.
arXiv preprint arXiv:2610.40894.
