# Speed improvement

## Speed

An important goal during the development of treestats, has been to
provide not only a vast collection of phylogenetic tree statistics, but
also ensure that calculation of these statistics is fast and reliable.
During development, results of the developed code have continuously been
tested against reference code from other packages. After ensuring
correctness, profiling methods have been used to improve calculation
speed.

### Timing the relationship with tree size

Tree size is an important factor in determining calculation performance.
We have varied tree size from 10 to 1000 in logarithmicly appropriate
steps, calculating statistics for 10 randomly generated Yule trees per
tree size.

![](https://raw.githubusercontent.com/thijsjanzen/treestats-scripts/speed/Figure_S3_S4/Figure_S3.png)

Results show that for many statistics, treestats code provides a serious
speed improvement over the old R code. Furthermore, scaling with tree
size is much better (consider for instance mpd and mntd, which scale
exponentially with tree size using R, but linear with using treestats).
Two functions are faster in other packages: colless and gamma. These two
functions are slower in treestats due to additional checks before
performing the calculations, these checks verify whether the tree is
binary (for colless) or ultrametric (for the gamma statistic).

### Worst culprits

The figure below shows the average computation time per statistic for a
large-ish tree of 1000 tips. It shows that most statistics compute in
well under 0.01 second (e.g. under 10 milliseconds), except for the
Laplacian distance matrix statistics (e.g. spectrum analysis from
RPANDA), which are now around 0.2 seconds.

![](https://raw.githubusercontent.com/thijsjanzen/treestats-scripts/speed/Figure_S3_S4/Figure_speed.png)

### Speed improvement

Although that might seem much slower than the other statistics, this
poses a huge improvement over previously existing code. Indeed, we see
that for many statistics, the speed improvement is at least a factor 10,
with for some statistics (mntd, mpd, psv) a speed improvement around
four-five orders of magnitude. Currently, for many functions speed is
limited by preliminary checks if the used tree is ultrametric and/or
binary (if required), and code converting a phy object to C++ objects.
Nevertheless, improvements are considerable and we hope that these
improvements in calculation speed allow for a broader application of
many summary statistics.

![](https://raw.githubusercontent.com/thijsjanzen/treestats-scripts/speed/Figure_S3_S4/Figure_S4.png)
