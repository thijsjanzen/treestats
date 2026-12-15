# Getting started

## Using treestats

The treestats package provides an easy to use interface to calculate
summary statistics on phylogenetic trees. To obtain a list of all
supported summary statistics use:

``` r

list_statistics()
```

    ##  [1] "area_per_pair"          "average_leaf_depth"     "avg_ladder"            
    ##  [4] "avg_vert_depth"         "b1"                     "b2"                    
    ##  [7] "beta"                   "cherries"               "colless"               
    ## [10] "colless_corr"           "colless_like"           "colless_quad"          
    ## [13] "crown_age"              "diameter"               "double_cherries"       
    ## [16] "eigen_centrality"       "eigen_centralityW"      "ew_colless"            
    ## [19] "four_prong"             "gamma"                  "i_stat"                
    ## [22] "il_number"              "imbalance_steps"        "j_one"                 
    ## [25] "j_stat"                 "laplace_spectrum_a"     "laplace_spectrum_e"    
    ## [28] "laplace_spectrum_g"     "laplace_spectrum_p"     "max_adj"               
    ## [31] "max_betweenness"        "max_clade_basis"        "max_closeness"         
    ## [34] "max_closenessW"         "max_del_width"          "max_depth"             
    ## [37] "max_ladder"             "max_laplace"            "max_width"             
    ## [40] "mean_branch_length"     "mean_branch_length_ext" "mean_branch_length_int"
    ## [43] "mean_inv_branch_dist"   "min_adj"                "min_laplace"           
    ## [46] "mntd"                   "modified_cherries"      "mpd"                   
    ## [49] "mw_over_md"             "nltt_base"              "number_of_lineages"    
    ## [52] "phylogenetic_div"       "pigot_rho"              "pitchforks"            
    ## [55] "psv"                    "rogers"                 "root_imbalance"        
    ## [58] "rquartet"               "sackin"                 "sshape"                
    ## [61] "stairs"                 "stairs2"                "symmetry_nodes"        
    ## [64] "tot_coph"               "tot_internal_path"      "tot_path"              
    ## [67] "tree_height"            "treeness"               "var_branch_length"     
    ## [70] "var_branch_length_ext"  "var_branch_length_int"  "var_depth"             
    ## [73] "vpd"                    "weighted_l1_dist"       "wiener"

If your favourite summary statistic is missing, please let the
maintainer know, treestats is a dynamic package always under
development, and the maintainers are always looking for new statistics!

Given a phylogenetic tree, you can now use of the available functions to
calculate your summary statistic of choice. Let’s take for instance the
Colless statistic (and we generate a dummy tree):

``` r

phy <- ape::rphylo(n = 100, birth = 1, death = 0.1)

treestats::colless(phy)
```

    ## [1] 257

Looking at the documentation of the colless statistic
([`?colless`](https://thijsjanzen.github.io/treestats/reference/colless.md)),
we find that the function also includes options to normalize for size:
either ‘pda’ or ‘yule’:

``` r

treestats::colless(phy, normalization = "yule")
```

    ## [1] -0.9192387

### Multiple statistics

The treestats package supports calculating many statistics in one go.
For this, several functions have been set up aptly. Firstly, the
function `calc_all_stats` will calculate all statistics:

``` r

all_stats <- calc_all_stats(phy)
```

Similarly, we can also blanket apply all topology associated summary
statistics:

``` r

balance_stats <- calc_topology_stats(phy)
unlist(balance_stats)
```

    ##      area_per_pair average_leaf_depth         avg_ladder     avg_vert_depth 
    ##       1.255859e+01       7.630000e+00       2.250000e+00       6.673367e+00 
    ##                 b1                 b2               beta           cherries 
    ##       5.339845e+01       5.719727e+00       1.196567e+00       3.200000e+01 
    ##            colless       colless_corr       colless_like       colless_quad 
    ##       2.570000e+02       5.297877e-02       3.278606e+02       4.235000e+03 
    ##           diameter    double_cherries   eigen_centrality         ew_colless 
    ##       2.000000e+01       5.000000e+00       2.833317e-01       4.607934e-01 
    ##         four_prong             i_stat          il_number    imbalance_steps 
    ##       1.100000e+01       4.712378e-01       3.600000e+01       8.700000e+01 
    ##              j_one    max_betweenness    max_clade_basis      max_closeness 
    ##       8.707544e-01       1.251500e+04       7.959908e+00                 NA 
    ##      max_del_width          max_depth         max_ladder          max_width 
    ##       1.400000e+01       1.200000e+01       3.000000e+00       4.600000e+01 
    ##         mw_over_md         pitchforks             rogers     root_imbalance 
    ##       3.833333e+00       1.700000e+01       5.900000e+01       7.500000e-01 
    ##           rquartet             sackin             sshape             stairs 
    ##       3.961488e+06       7.630000e+02       1.589107e+02       5.959596e-01 
    ##            stairs2     symmetry_nodes           tot_coph  tot_internal_path 
    ##       6.650377e-01       5.900000e+01       6.686000e+03       5.650000e+02 
    ##    tot_path_length          var_depth 
    ##       1.328000e+03       3.213100e+00
