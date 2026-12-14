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
// DEPTH BASED statistics

#include <vector>
#include <array>
#include <string>
#include <RcppArmadillo.h>

#include "util.h"        // NOLINT [build/include_subdir]
#include "depth.h"       // NOLINT [build/include_subdir]
#include "ltable.h"      // NOLINT [build/include_subdir]
#include "sym_nodes.h"   // NOLINT [build/include_subdir]


// [[Rcpp::export]]
bool check_is_binary_rcpp(const std::vector<int>& parent_list) {
  return is_binary(parent_list);
}


// [[Rcpp::export]]
int calc_max_del_width_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list);
  return tree->calc_max_del_width();
}

// [[Rcpp::export]]
double calc_max_del_width_ltable_cpp(const Rcpp::NumericMatrix& l_from_R) {
  auto l_in_cpp = convert_to_ltable(l_from_R);
  ltab::stat s(l_in_cpp);
  return s.max_del_width();
}

// [[Rcpp::export]]
int calc_max_width_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list);
  return tree->calc_max_width();
}

// [[Rcpp::export]]
double calc_max_width_ltable_cpp(const Rcpp::NumericMatrix& l_from_R) {
  auto l_in_cpp = convert_to_ltable(l_from_R);
  ltab::stat s(l_in_cpp);
  return s.calc_max_width();
}

// [[Rcpp::export]]
int calc_max_depth_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list);
  return tree->max_depth();
}

// [[Rcpp::export]]
double calc_avg_vert_depth_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list);
  return tree->calc_avg_vert_depth();
}

// [[Rcpp::export]]
double tot_internal_path_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list);
  return tree->calc_tot_int_path();
}

// [[Rcpp::export]]
double calc_max_depth_ltable_cpp(const Rcpp::NumericMatrix& l_from_R) {
  auto l_in_cpp = convert_to_ltable(l_from_R);
  ltab::stat s(l_in_cpp);
  return s.calc_max_depth();
}

// [[Rcpp::export]]
double calc_var_leaf_depth_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list);
  return tree->var_leaf_depth();
}

// [[Rcpp::export]]
double calc_var_leaf_depth_ltable_cpp(const Rcpp::NumericMatrix& l_from_R) {
  auto l_in_cpp = convert_to_ltable(l_from_R);
  ltab::stat local_tree(l_in_cpp);
  return local_tree.calc_var_leaf_depth();
}

// [[Rcpp::export]]
int calc_sym_nodes_cpp(const std::vector<int>& parent_list) {
  sym_nodes::sym_node_tree focal_tree(parent_list);
  return focal_tree.calc_sym_nodes();
}

// [[Rcpp::export]]
double calc_b1_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list,
                                       depth::used_for::b1);
  return tree->calc_b1();
}



// [[Rcpp::export]]
double calc_b1_ltable_cpp(const Rcpp::NumericMatrix& l_from_R) {
  auto l_in_cpp = convert_to_ltable(l_from_R);
  ltab::stat s(l_in_cpp);
  return s.calc_b1();
}

// [[Rcpp::export]]
double calc_b2_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list,
                                       depth::used_for::b1);
  return tree->calc_b2();
}

// [[Rcpp::export]]
double calc_b2_ltable_cpp(const Rcpp::NumericMatrix& l_from_R) {
  auto l_in_cpp = convert_to_ltable(l_from_R);
  ltab::stat s(l_in_cpp);
  return s.calc_b2();
}


// [[Rcpp::export]]
double calc_mw_over_md_cpp(const std::vector<int>& parent_list) {
  auto mw = calc_max_width_cpp(parent_list);
  auto md = calc_max_depth_cpp(parent_list);
  return 1.0 * mw / md;
}

// [[Rcpp::export]]
double calc_mw_over_md_ltable_cpp(const Rcpp::NumericMatrix& l_from_R) {
  auto mw = calc_max_width_ltable_cpp(l_from_R);
  auto md = calc_max_depth_ltable_cpp(l_from_R);
  return 1.0 * mw / md;
}

// [[Rcpp::export]]
double calc_root_imbalance_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list,  depth::used_for::sackin);
  return tree->root_imbalance();
}



// [[Rcpp::export]]
double calc_j_one_cpp(const std::vector<int>& parent_list) {
  auto tree = depth::create_depth_tree(parent_list, depth::used_for::sackin);
  return tree->calc_j_one();
}



// [[Rcpp::export]]
double calc_colless_like_cpp(const std::vector<int>& parent_list,
                             std::string f,
                             std::string dissim) {
  auto tree = depth::create_depth_tree(parent_list, depth::used_for::sackin);
  return tree->colless_like(f, dissim);
}





