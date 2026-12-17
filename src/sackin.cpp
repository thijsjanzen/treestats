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
// SACKIN BASED Summary statistics

#include <vector>
#include <array>
#include <string>
#include <RcppArmadillo.h>

#include "util.h"     // NOLINT [build/include_subdir]
#include "ltable.h"   // NOLINT [build/include_subdir]
#include "cherries.h" // NOLINT [build/include_subdir]
#include "depth.h"    // NOLINT [build/include_subdir]


namespace correction_sackin {

double correct_pda(size_t n,
                  double Is) {
  double denom = powf(n, 1.5f);
  return 1.0 * Is / denom;
}

double correct_yule(size_t n,
                    double Is) {
  double sum_count = 0.0;
  for (size_t j = 2; j <= n; ++j) {
    sum_count += 1.0 / j;
  }
  return 1.0 * (Is - 2.0 * n * sum_count) / n;
}
}   // namespace correction_sackin

// [[Rcpp::export]]
double calc_sackin_cpp(const std::vector<int>& tree_edge,
                       const Rcpp::String& normalization) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);

  double output = static_cast<double>(sackin_tree->calc_sackin());

  if (normalization == "yule") {
    size_t n  = sackin_tree->size();
    output = correction_sackin::correct_yule(n, output);
  }
  if (normalization == "pda") {
    size_t n  = sackin_tree->size();
    output = correction_sackin::correct_pda(n, output);
  }

  return output;
}


// [[Rcpp::export]]
double calc_sackin_ltable_cpp(const Rcpp::NumericMatrix& ltab,
                       const Rcpp::String& normalization) {
  auto local_ltab = convert_to_ltable(ltab);
  return calc_sackin(local_ltab, normalization);
}


// [[Rcpp::export]]
double calc_tot_coph_cpp(const std::vector<int>& tree_edge) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);

  return sackin_tree->calc_tot_coph();
}

// [[Rcpp::export]]
double calc_tot_coph_ltable_cpp(const Rcpp::NumericMatrix& ltab) {
  auto local_ltab = convert_to_ltable(ltab);
  ltab::stat s(local_ltab);
  return s.calc_tot_coph();
}

double normalize_blum(double stat, size_t n, double log_base) {
    double base_log = std::log(log_base);
    double expected_val = std::log(n - 1) / base_log;
    double add = 0.0;
    for (size_t r = 2; r <= n - 1; ++r) {
      add += 1.0 * (std::log(r - 1) / base_log) / (r * (r + 1));
    }
    expected_val += 2 * n * add;

    return stat / expected_val;
}


// [[Rcpp::export]]
double calc_blum_cpp(const std::vector<int>& tree_edge,
                     std::string normalize,
                     double log_base) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  double output = sackin_tree->calc_blum(log_base);

  if (normalize == "yule") {
    size_t n  = sackin_tree->size();
    output = normalize_blum(output, n, log_base);
  }

  return output;
}
// [[Rcpp::export]]
double calc_blum_ltable_cpp(const Rcpp::NumericMatrix& ltab_in,
                            std::string normalize,
                            double log_base) {
  auto local_ltab = convert_to_ltable(ltab_in);
  ltab::stat s(local_ltab);
  auto output = s.calc_blum(log_base);
  if (normalize == "yule") {
    size_t n  = local_ltab.size();
    output = normalize_blum(output, n, log_base);
  }
  return output;
}


// [[Rcpp::export]]
size_t cherries_cpp(const std::vector<int>& tree_edge) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  return sackin_tree->count_cherries();
}

// [[Rcpp::export]]
size_t calc_double_cherries_cpp(const std::vector<int>& tree_edge) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  return sackin_tree->count_double_cherries();
}

// [[Rcpp::export]]
size_t calc_four_prong_cpp(const std::vector<int>& tree_edge) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  return sackin_tree->count_four_prong();
}

// [[Rcpp::export]]
size_t cherries_ltable_cpp(const Rcpp::NumericMatrix& ltable_R) {
  auto local_ltab = convert_to_ltable(ltable_R);
  return calc_cherries_ltable(local_ltab);
}

// [[Rcpp::export]]
size_t pitchforks_cpp(const std::vector<int>& tree_edge) {
  // ltable version uses colless
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  return sackin_tree->count_pitchforks();
}

double calc_max_clade_basis_expected(size_t n) {
  // 13.0 / 2.0, not 13 / 2: n is an integer type, so 13 * n / 2 would
  // round down for odd n
  double expected = 4.0 * n * harmonic2(n - 1) - 13.0 * n / 2.0 + 4.0 +
                    2.0 / n;
  return expected;
}

// [[Rcpp::export]]
double calc_max_clade_basis_cpp(const std::vector<int>& tree_edge,
                            const std::string& normalization) {
  // ltable version uses colless
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  auto stat = sackin_tree->calc_max_clade_basis();
  if (normalization == "yule") {
    size_t n  = sackin_tree->size();
    auto expected_val = calc_max_clade_basis_expected(n);
    stat *= 1.0 / expected_val;
  }
  return stat;
}

// [[Rcpp::export]]
double calc_max_clade_basis_ltable_cpp(const Rcpp::NumericMatrix& ltab_in,
                                      std::string normalize) {
  auto local_ltab = convert_to_ltable(ltab_in);
  ltab::stat s(local_ltab);
  auto output = s.calc_max_clade_basis();
  if (normalize == "yule") {
    size_t n  = local_ltab.size();
    auto expected_val = calc_max_clade_basis_expected(n);
    output *= 1.0 / expected_val;
  }
  return output;
}



// [[Rcpp::export]]
std::vector<size_t> calc_c_k_dist_cpp(const std::vector<int>& tree_edge) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  return sackin_tree->calc_c_k_spectrum();
}

// [[Rcpp::export]]
double weighl1_dist_cpp(const std::vector<int>& tree_edge) {
  auto sackin_tree = depth::create_depth_tree(tree_edge,
                                              depth::used_for::sackin);
  auto c_k_vec =  sackin_tree->calc_c_k_spectrum();

  auto n = c_k_vec.size() - 1;    // because the vector is root + 1
  double stat = 0.0;

  double inv_n1 = 1.0 / (n - 1);

  for (size_t z = 2; z < c_k_vec.size(); ++z) {
    double f_n_z = c_k_vec[z] * inv_n1;

    double p_n_z = z == n ?
                        inv_n1 :
                        (inv_n1 * n) * 2.0 / (z * (z + 1));

    stat += z * std::abs(f_n_z - p_n_z);
  }
  return stat;
}
