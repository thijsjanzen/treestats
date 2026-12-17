# Tree size and normalization

## Introduction

Most summary statistics of phylogenetic trees depend on the size of the
tree: a larger tree has, for example, more cherries and a larger Sackin
index. When comparing trees of different sizes, such statistics partly
measure tree size rather than tree shape. To correct for this, treestats
offers two kinds of normalization for many statistics:

- **Yule**: the statistic is divided by its expected value under the
  Yule (pure-birth) model, for a tree of the same size;
- **Tips**: the statistic is divided by the number of tips.

For the remaining statistics, no normalization is available. In this
vignette we explore how well these corrections remove the effect of tree
size: first on trees simulated under the Yule model, and then on trees
simulated under a diversity-dependent model, for which the Yule-based
corrections were not derived.

## Approach

For a range of tree sizes, we simulate a number of trees per size,
calculate all statistics for each tree with
`calc_all_stats(normalize = TRUE)` (which applies the available
normalization to each statistic), and summarise each statistic per tree
size by its mean and its 2.5% and 97.5% quantiles.

A statistic that is unaffected by tree size shows a flat line in the
plots below; a statistic that still depends on tree size shows a trend.

``` r

tree_sizes  <- ceiling(10^seq(1, log10(500), length.out = 10))  # 10 to 500 tips
num_repl    <- 30   # trees per tree size
speciation  <- 0.5  # speciation rate, the same for all trees

# crown age at which a pure-birth tree is expected to have n tips
# (2 * exp(speciation * t) = n)
crown_age <- function(n) log(n / 2) / speciation
```

The helper functions below simulate the trees, calculate and summarise
the statistics, and plot the results.

``` r

# Simulates num_repl trees for every tree size with simulate_tree(n), and
# returns one row per tree and statistic. Some statistics are not defined for
# very small trees (e.g. fewer than 4 tips); they are then NA, and the
# corresponding warnings are suppressed.
simulate_stats <- function(simulate_tree) {
  res <- list()
  for (n in tree_sizes) {
    for (r in seq_len(num_repl)) {
      stats <- suppressWarnings(suppressMessages(
        treestats::calc_all_stats(simulate_tree(n), normalize = TRUE)))
      res[[length(res) + 1]] <- tibble::tibble(target_size = n,
                                               statistic = names(stats),
                                               value = as.numeric(stats))
    }
  }
  dplyr::bind_rows(res)
}

# Mean and 2.5% and 97.5% quantiles of every statistic per target tree size,
# together with the mean number of tips of the simulated trees and the type
# of normalization of the statistic
summarise_stats <- function(stats) {
  observed_size <- stats |>
    filter(.data$statistic == "number_of_lineages") |>
    group_by(.data$target_size) |>
    summarise(tree_size = mean(.data$value))

  stats |>
    filter(.data$statistic != "number_of_lineages") |>
    group_by(.data$target_size, .data$statistic) |>
    summarise(mean  = mean(.data$value, na.rm = TRUE),
              lower = quantile(.data$value, 0.025, na.rm = TRUE),
              upper = quantile(.data$value, 0.975, na.rm = TRUE),
              .groups = "drop") |>
    left_join(observed_size, by = "target_size") |>
    left_join(norm_info, by = "statistic")
}

# Statistic against tree size, for one type of normalization: the line shows
# the mean, the band the 2.5% - 97.5% quantiles
plot_normalization <- function(summary, normalization, title, ncol = 5) {
  summary |>
    filter(.data$Normalization == normalization) |>
    ggplot(aes(x = .data$tree_size, y = .data$mean)) +
    geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper),
                fill = "purple", alpha = 0.2) +
    geom_line(col = "gold") +
    geom_point(col = "blue") +
    scale_x_log10() +
    facet_wrap(~statistic, scales = "free_y", ncol = ncol) +
    theme_minimal() +
    xlab("Number of extant tips") +
    ylab("Statistic (mean and 95% interval)") +
    ggtitle(title)
}
```

The type of normalization of each statistic is listed in a table that
accompanies the treestats paper:

``` r

norm_info <- read.table("https://raw.githubusercontent.com/thijsjanzen/treestats-scripts/main/datasets/families_2026.txt", # nolint
                        header = TRUE)[, c("Statistic", "Normalization")]
colnames(norm_info)[1] <- "statistic"
table(norm_info$Normalization)
```

    ## 
    ## None Tips Yule 
    ##   45   12   18

## Yule trees

We simulate trees under the Yule model with TreeSim, conditioned on both
the number of tips and the crown age, so that every tree has exactly the
target size.

``` r

stats_yule <- simulate_stats(function(n) {
  TreeSim::sim.bd.taxa.age(n = n, numbsim = 1, lambda = speciation, mu = 0,
                           age = crown_age(n), mrca = TRUE)[[1]]
})
summary_yule <- summarise_stats(stats_yule)
```

All statistics calculated by `calc_all_stats` should appear in the table
with normalization types; statistics that do not are left out of the
plots:

``` r

setdiff(unique(summary_yule$statistic), norm_info$statistic)
```

    ## character(0)

### Normalized by the Yule expectation

``` r

plot_normalization(summary_yule, "Yule",
                   "Yule trees: statistics normalized by the Yule expectation")
```

![](Tree_size_files/figure-html/yule_yule-1.png)

Most of these statistics are close to flat: on Yule trees, the Yule
normalization largely removes the effect of tree size. The spread around
the mean (the purple band) does not disappear, and it is larger for
small trees, for which statistics vary more between trees.

### Normalized by the number of tips

For some statistics, no expectation under the Yule model is known, and
the statistic is divided by the number of tips instead:

``` r

plot_normalization(summary_yule, "Tips",
                   "Yule trees: statistics normalized by the number of tips")
```

![](Tree_size_files/figure-html/yule_tips-1.png)

This correction is less effective: several of these statistics still
change with tree size, because they do not grow linearly with the number
of tips.

### Not normalized

Finally, the statistics for which no normalization is available:

``` r

plot_normalization(summary_yule, "None",
                   "Yule trees: statistics without normalization", ncol = 7)
```

![](Tree_size_files/figure-html/yule_none-1.png)

Many of these show clear trends with tree size. When comparing trees of
different sizes with these statistics, differences may simply reflect
the difference in tree size, rather than a difference in the process
that generated the trees.

## Diversity-dependent trees

The Yule normalization uses the expected value of a statistic under the
Yule model. Does it still work for trees generated by another process?
To find out, we simulate trees under a diversity-dependent model with
DDD, where the speciation rate declines linearly with the number of
species (`ddmodel = 1`) and the carrying capacity K equals the target
tree size. Because diversification slows down as the number of species
approaches K, the trees are smaller than the target size, and their size
varies between replicates; the x-axis therefore shows the mean number of
tips of the simulated trees.

``` r

stats_dd <- simulate_stats(function(n) {
  DDD::dd_sim(pars = c(speciation, 0, n),   # speciation, extinction, K
              age = crown_age(n),
              ddmodel = 1)$tes
})
summary_dd <- summarise_stats(stats_dd)
```

### Normalized by the Yule expectation

``` r

plot_normalization(summary_dd, "Yule",
                   "DD trees: statistics normalized by the Yule expectation")
```

![](Tree_size_files/figure-html/dd_yule-1.png)

Perhaps surprisingly, most Yule-normalized statistics are still close
to 1. This is expected: in this model the speciation rate changes over
time, but at any moment all lineages have the same rate. Under such
models the tree topology has the same distribution as under the Yule
model, and only the branching times differ. All Yule-normalized
statistics are based on the topology only, so their Yule expectation
still applies. The correction would no longer hold for models in which
lineages differ in their rates, for example when the speciation rate
depends on a trait.

### Normalized by the number of tips

``` r

plot_normalization(summary_dd, "Tips",
                   "DD trees: statistics normalized by the number of tips")
```

![](Tree_size_files/figure-html/dd_tips-1.png)

### Not normalized

``` r

plot_normalization(summary_dd, "None",
                   "DD trees: statistics without normalization", ncol = 7)
```

![](Tree_size_files/figure-html/dd_none-1.png)

Here the diversity dependence does show up, in statistics based on
branching times. The gamma statistic, for example, becomes increasingly
negative for larger trees, reflecting the slowdown of diversification as
the number of species approaches K.

## Conclusion

Few statistics are insensitive to tree size. The Yule normalization
removes most of the effect of tree size from the topological statistics,
both for Yule trees and for trees from models in which all lineages
share the same rates, such as the diversity-dependent model used here.
Normalizing by the number of tips is less effective, and statistics
without normalization often depend strongly on tree size. When comparing
trees of different sizes, it is therefore important to keep the effect
of tree size in mind. See the treestats paper (Janzen & Etienne 2024)
for a more thorough analysis.
