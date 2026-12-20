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
// /// BRTS based statistics

#include <vector>
#include <array>
#include <functional>
#include <algorithm>
#include <RcppArmadillo.h>

#include "branching_times.h" // NOLINT [build/include_subdir]
#include "phylo2L.h"
#include "pigot_rho.h"       // NOLINT [build/include_subdir]
#include "gamma.h"           // NOLINT [build/include_subdir]
#include "nltt.h"            // NOLINT [build/include_subdir]
#include "crown_age.h"       // NOLINT [build/include_subdir]

#include "util.h"            // NOLINT [build/include_subdir]


// [[Rcpp::export]]
std::vector< double > branching_times_cpp(const Rcpp::List& phy) {
  return branching_times_phy(phy);
}

// [[Rcpp::export]]
std::vector<double>
  branching_times_ltable_cpp(const Rcpp::NumericMatrix& mat_in) {
    std::vector<double> out(mat_in.nrow() - 1);
    for (int i = 1; i < mat_in.nrow(); ++i) {
      out[i - 1] = mat_in(i, 0);
    }
    return out;
  }

// [[Rcpp::export]]
double calc_rho_complete_cpp(const Rcpp::List& phy) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);

  double crown_age = calc_crown_age(edge, el);
  phylo phylo_tree(edge, el);
  rho pigot_rho(phylo_tree, crown_age);
  return pigot_rho.calc_pigot_rho();
}


// [[Rcpp::export]]
double calc_rho_cpp(const Rcpp::List& phy) {
  size_t num_nodes = static_cast<size_t>(phy["Nnode"]);

  if (num_nodes < 200) {
    return calc_rho_complete_cpp(phy);
  }

  auto brts = branching_times_cpp(phy);
  return calc_rho(brts);
}

// [[Rcpp::export]]
double calc_rho_ltable_cpp(const Rcpp::NumericMatrix& ltab) {
  auto brts = branching_times_ltable_cpp(ltab);
  return calc_rho(brts);
}

// [[Rcpp::export]]
double calc_phylodiv_cpp(const Rcpp::List& phy,
                         double t,
                         double extinct_acc) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);

  double crown_age = calc_crown_age(edge, el);  // ignore root edge
  phylo phylo_tree(edge, el);

  // function below calculates [0, T], max_t is in [T, 0]
  t = crown_age - t;

  return calculate_phylogenetic_diversity(phylo_tree,
                                          t,
                                          crown_age,
                                          extinct_acc);
}


// [[Rcpp::export]]
double calc_phylodiv_ltable_cpp(const Rcpp::NumericMatrix& ltable_R) {
  auto local_ltab = convert_to_ltable(ltable_R);
  return calculate_phy_div_ltable(local_ltab);
}

// [[Rcpp::export]]
double calc_mean_branch_length_cpp(const Rcpp::NumericVector& edge_length) {
  auto sum_bl = std::accumulate(edge_length.begin(), edge_length.end(), 0.0);
  return sum_bl * 1.0 / (edge_length.size());
}

// [[Rcpp::export]]
double calc_mean_branch_length_ltable_cpp(const Rcpp::NumericMatrix& ltable_R) {
  auto local_ltab = convert_to_ltable(ltable_R);
  double sum_bl = calculate_phy_div_ltable(local_ltab);
  double n = ltable_R.nrow();
  double num_branches = n + n - 2;
  return sum_bl * 1.0 / num_branches;
}

// [[Rcpp::export]]
double calc_gamma_cpp(const Rcpp::List& phy) {
  std::vector<double> brts = branching_times_cpp(phy);
  return calc_gamma(brts);
}

// [[Rcpp::export]]
double calc_gamma_ltable_cpp(const Rcpp::NumericMatrix& ltab_in) {
  std::vector<double> brts = branching_times_ltable_cpp(ltab_in);
  return calc_gamma(brts);
}

void prepare_brts_for_nltt(std::vector<double>& brts) {
  std::sort(brts.begin(), brts.end(), std::greater<double>());
  for (auto& t : brts) t *= -1;
  brts.push_back(0.0);
}

// Branching times measured back from the tip farthest from the root (the
// present), independent of the order of the edges. For ultrametric trees, and
// for trees in which the extant tips are the farthest from the root, this is
// identical to branching_times_cpp. For other trees, branching_times_cpp
// measures from an arbitrary tip (as ape::branching.times does), which can
// make branching times negative.
std::vector< double > branching_times_from_present(const Rcpp::List& phy) {
  check_edge_lengths(phy);
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);

  size_t max_node = 0;
  for (const auto& e : edge) max_node = std::max({max_node, e[0], e[1]});

  std::vector< std::vector< size_t > > child_edges(max_node + 1);
  std::vector< char > is_child(max_node + 1, 0);
  for (size_t i = 0; i < edge.size(); ++i) {
    child_edges[edge[i][0]].push_back(i);
    is_child[edge[i][1]] = 1;
  }
  size_t root = edge[0][0];
  for (const auto& e : edge) {
    if (!is_child[e[0]]) {
      root = e[0];
      break;
    }
  }

  // distance from the root, parents before children
  std::vector< double > depth(max_node + 1, 0.0);
  std::vector< size_t > stack = {root};
  double present = 0.0;
  while (!stack.empty()) {
    auto v = stack.back();
    stack.pop_back();
    if (child_edges[v].empty()) present = std::max(present, depth[v]);
    for (auto ei : child_edges[v]) {
      depth[edge[ei][1]] = depth[v] + el[ei];
      stack.push_back(edge[ei][1]);
    }
  }

  std::vector< double > brts;
  for (size_t v = 1; v <= max_node; ++v) {
    if (!child_edges[v].empty()) brts.push_back(present - depth[v]);
  }
  return brts;
}

// [[Rcpp::export]]
double calc_nltt_cpp(const Rcpp::List& phy1,
                     const Rcpp::List& phy2) {
  std::vector<double> brts_one = branching_times_from_present(phy1);
  std::vector<double> brts_two = branching_times_from_present(phy2);
  prepare_brts_for_nltt(brts_one);
  prepare_brts_for_nltt(brts_two);
  auto nltt = calc_nltt(brts_one, brts_two);
  return nltt;
}


// [[Rcpp::export]]
double calc_nltt_ltable_cpp(const Rcpp::NumericMatrix& ltab1,
                            const Rcpp::NumericMatrix& ltab2) {
  auto brts_one = branching_times_ltable_cpp(ltab1);
  auto brts_two = branching_times_ltable_cpp(ltab2);
  prepare_brts_for_nltt(brts_one);
  prepare_brts_for_nltt(brts_two);
  auto nltt = calc_nltt(brts_one, brts_two);
  return nltt;
}

// [[Rcpp::export]]
double calc_crown_age_cpp(const Rcpp::List& phy) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);

  return calc_crown_age(edge, el);
}

