# Number of threads to use, restricted for CRAN

Checks the requested number of threads, and limits it to 2 when R CMD
check limits the number of cores (\_R_CHECK_LIMIT_CORES\_). The C++ code
further limits it to the number of cores of the machine.

## Usage

``` r
check_num_threads(num_threads)
```

## Arguments

- num_threads:

  requested number of threads

## Value

number of threads to use
