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
// Laplacian matrix statistics
//
//
//
#include <RcppArmadillo.h>

#include <vector>
#include <cmath>
#include <algorithm>
#include "util.h"         // NOLINT [build/include_subdir]
#include "dist_nodes.h"   // NOLINT [build/include_subdir]
#include "mgl_spectrum.h" // NOLINT [build/include_subdir]

// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]
Rcpp::NumericVector get_eigen_values_arma_cpp(const Rcpp::List& phy) {
  auto edge = phy_to_edge(phy);
  auto el   = phy_to_el(phy);

  auto num_nodes = phy["Nnode"];
  Rcpp::StringVector tips = phy["tip.label"];
  auto num_tips = tips.size();

  std::vector< std::vector< double >> lapl_mat = dist_nodes(edge,
                                                            el,
                                                            num_tips,
                                                            num_nodes);
  arma::mat A(lapl_mat.size(), lapl_mat[0].size());
  for (size_t i = 0; i < lapl_mat.size(); ++i) {
    for (size_t j = 0; j < lapl_mat[i].size(); ++j) {
      A(i, j) = -lapl_mat[i][j];
    }
    A(i, i) = std::accumulate(lapl_mat[i].begin(), lapl_mat[i].end(), 0.0);
  }

  arma::vec eigvals;
  arma::eig_sym(eigvals, A);

  // collect in a std::vector: Rcpp::NumericVector::push_back copies the
  // whole vector on every call
  std::vector< double > out;
  out.reserve(eigvals.n_elem);
  for (const auto& i : eigvals) {
    if (i >= 1) out.push_back(i);
  }

  return Rcpp::wrap(out);
}

// [[Rcpp::export]]
Rcpp::NumericMatrix prep_adj_mat(const std::vector<int>& parent_list,
                                 const std::vector<double>& br_len,
                                 bool use_br_len) {
  auto max_num = *std::max_element(parent_list.begin(), parent_list.end());
  Rcpp::NumericMatrix out_mat(max_num, max_num);

  if (use_br_len) {
    for (size_t i = 0; i < parent_list.size(); i += 2) {
      auto x = parent_list[i] - 1;
      auto y = parent_list[i + 1] - 1;
      out_mat(x, y) = out_mat(y, x) = br_len[i / 2];
    }
  } else {
    for (size_t i = 0; i < parent_list.size(); i += 2) {
      auto x = parent_list[i] - 1;
      auto y = parent_list[i + 1] - 1;
      out_mat(x, y) = out_mat(y, x) = 1;
    }
  }
  return(out_mat);
}

// General normal distribution PDF
double normal_pdf(double x, double mu, double sigma) {
  static const double inv_sqrt_2pi = 0.3989422804014327;   // 1.0 / sqrt(2 * pi)
  double a = (x - mu) / sigma;
  return (inv_sqrt_2pi / sigma) * std::exp(-0.5 * a * a);
}

// [[Rcpp::export]]
Rcpp::NumericMatrix outer_cpp(const std::vector<double>& xx,
                              const std::vector<double>& x,
                              double sd) {
  Rcpp::NumericMatrix out(xx.size(), x.size());

  for (size_t i = 0; i < xx.size(); ++i) {
    for (size_t j = 0; j < x.size(); ++j) {
       out(i, j) = normal_pdf(xx[i], x[j], sd);   //  dens(xx[i] * x[j]);
    }
  }
  return out;
}

// Gaussian kernel density of x on an evenly spaced grid of n_grid points from
// 'from' to 'to', i.e. rowMeans(outer_cpp(grid, x, sd)), without building the
// n_grid x length(x) matrix.
// Along an even grid, consecutive kernel values of one data point satisfy
//   g[i + 1] = g[i] * r[i],  r[i + 1] = r[i] * exp(-h^2 / sd^2),
// so after one exp() per data point each further value costs two
// multiplications. Each data point is walked outwards from its nearest grid
// point until its kernel drops below 1e-20 of the peak (beyond ~9.6 sd).
// The recurrence is re-anchored with exact exp() calls every 128 steps, which
// keeps the relative error near machine precision.
// [[Rcpp::export]]
std::vector<double> kde_grid_cpp(double from, double to, int n_grid,
                                 const std::vector<double>& x, double sd) {
  std::vector<double> y(n_grid, 0.0);
  if (n_grid < 2 || x.empty()) return y;

  const double h = (to - from) / (n_grid - 1);
  const double c = 0.5 / (sd * sd);
  const double q = std::exp(-2.0 * c * h * h);
  const double cutoff = 1e-20;
  const int reanchor = 128;

  for (double xj : x) {
    int i0 = static_cast<int>(std::lround((xj - from) / h));
    i0 = std::max(0, std::min(n_grid - 1, i0));

    // upwards (i0, i0 + 1, ...) and downwards (i0 - 1, i0 - 2, ...)
    for (int dir : {1, -1}) {
      int i = (dir == 1) ? i0 : i0 - 1;
      int steps = 0;
      double g = 0.0, r = 0.0;
      while (i >= 0 && i < n_grid) {
        if (steps % reanchor == 0) {
          const double d = (from + i * h) - xj;
          g = std::exp(-c * d * d);
          r = std::exp(-c * (2.0 * d * dir * h + h * h));
        } else {
          g *= r;
          r *= q;
        }
        if (g < cutoff && (from + i * h - xj) * dir > 0) break;
        y[i] += g;
        i += dir;
        ++steps;
      }
    }
  }

  static const double inv_sqrt_2pi = 0.3989422804014327;
  const double norm = inv_sqrt_2pi / (sd * x.size());
  for (auto& v : y) v *= norm;
  return y;
}

// Eigenvalues >= 1 of the modified graph Laplacian, without building the
// dense distance matrix (see mgl_spectrum.h). Requires branch lengths > 0.
// [[Rcpp::export]]
std::vector<double> get_eigen_values_tree_cpp(const Rcpp::List& phy,
                                              int num_threads = 1) {
  mgl_spectrum spec(phy_to_edge(phy), phy_to_el(phy));
  return spec.eigenvalues_above(1.0, 1e-10, num_threads);
}

