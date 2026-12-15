// Copyright 2022 - 2025 Thijs Janzen
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
#include <RcppArmadillo.h>
#include "util.h"          // NOLINT [build/include_subdir]
#include "tree_eigen.h"    // NOLINT [build/include_subdir]

// smallest positive and largest eigenvalue of a tree matrix
Rcpp::List tree_minmax(const Rcpp::List& phy,
                       tree_spectrum::matrix_type type) {
  tree_spectrum spec(phy_to_edge(phy), phy_to_el(phy), type);
  return Rcpp::List::create(Rcpp::Named("min") = spec.min_positive_eigenvalue(),
                            Rcpp::Named("max") = spec.max_eigenvalue());
}

// weighted adjacency matrix
// [[Rcpp::export]]
Rcpp::List minmax_adj_cpp(const Rcpp::List& phy) {
  return tree_minmax(phy, tree_spectrum::matrix_type::adjacency);
}

// weighted Laplacian matrix
// [[Rcpp::export]]
Rcpp::List minmax_laplace_cpp(const Rcpp::List& phy) {
  return tree_minmax(phy, tree_spectrum::matrix_type::laplacian);
}
