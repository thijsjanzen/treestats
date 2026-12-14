# Colless-like index

A generalisation of the Colless index to multifurcating trees. At each
internal node, the balance value is the dissimilarity D of the f-sizes
of the child subtrees, where the f-size of a subtree is the sum of
f(out-degree) over all its nodes. Please note that if you want to
implement custom weight or dissimilarity measures, we refer you to
treebalance::collesslikeI.

## Usage

``` r
colless_like(phy, f.size = "ln", dissim = "mdm")
```

## Arguments

- phy:

  phylo object or ltable

- f.size:

  weight function, either "ln" (default, f(k) = ln(k + e)) or "exp"
  (f(k) = e^k). "ln" is recommended; "exp" can cause numerical issues
  for large trees.

- dissim:

  dissimilarity measure: "mdm" (default, mean deviation from median),
  "var" (sample variance), or "sd" (standard deviation).

## Value

Colless-like index

## References

A. Mir, L. Rotger, and F. Rosselló. Sound Colless-like balance indices
for multifurcating trees. PLOSONE, 13(9):e0203401, 2018. doi:
10.1371/journal.pone.0203401
