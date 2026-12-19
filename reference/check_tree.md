# Checks the input tree, and returns it with the edges in cladewise order

Checks the input tree, and returns it with the edges in cladewise order

## Usage

``` r
check_tree(
  phy,
  require_binary = FALSE,
  require_ultrametric = FALSE,
  require_rooted = FALSE
)
```

## Arguments

- phy:

  phylo object or ltable

- require_binary, require_ultrametric, require_rooted:

  which properties the tree needs to have

## Value

the input; a phylo object is returned with its edges in cladewise order
(parents before children), which the C++ code relies on. This costs
nothing for trees that are already in cladewise order.
