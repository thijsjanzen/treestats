// Copyright 2022 - 2025 Thijs Janzen
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
//
//
/// other statistics


#include <vector>
#include <array>
#include <RcppArmadillo.h>

#include "util.h"        // NOLINT [build/include_subdir]
#include "mpd.h"         // NOLINT [build/include_subdir]
#include "mntd.h"        // NOLINT [build/include_subdir]

// [[Rcpp::export]]
double calc_mpd_cpp(const std::vector<int>& edge,
                     const std::vector<double>& el) {
  mpd_tree::phylo_tree focal_tree(edge, el);
  auto mpd = focal_tree.calculate_mpd();
  return mpd;
}

// [[Rcpp::export]]
double calc_var_mpd_cpp(const Rcpp::List& phy) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);
  return calc_var_mpd_stat(edge, el);
}

// [[Rcpp::export]]
Rcpp::NumericVector calc_pair_dist_moments_cpp(const Rcpp::List& phy) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);
  auto res = calc_pair_dist_moments(edge, el);
  return Rcpp::NumericVector::create(res[0], res[1]);
}

// [[Rcpp::export]]
double calc_mntd_general_cpp(const Rcpp::List& phy) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);
  return calc_mntd_general(edge, el);
}

// [[Rcpp::export]]
double calc_mntd_cpp(const Rcpp::List& phy) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);
  return calc_mntd_stat(edge, el);
}

// [[Rcpp::export]]
double calc_mntd_ltable_cpp(const Rcpp::NumericMatrix& ltable_R) {
  auto ltab = convert_to_ltable(ltable_R);
  return calc_mntd_ltable(ltab);
}

// [[Rcpp::export]]
Rcpp::List calc_inv_path_cpp(const std::vector<int>& edge,
                             const std::vector<double>& el,
                             bool add_one) {
  mpd_tree::phylo_path_tree focal_tree(edge, el, add_one);
  std::vector<std::vector<double>> res = focal_tree.calculate_inv_path_length();

  Rcpp::NumericVector distances(res.size());
  Rcpp::NumericVector tip_ids(res.size());
  for (size_t i = 0; i < res.size(); ++i) {
    distances(i)  = res[i][0];
    tip_ids(i)    = res[i][1];
  }
  return Rcpp::List::create(Rcpp::Named("distances")  = distances,
                            Rcpp::Named("tip_ids")    = tip_ids);
}
