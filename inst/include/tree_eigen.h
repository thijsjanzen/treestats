// Copyright 2022 - 2025 Thijs Janzen
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
#pragma once

#include <vector>
#include <array>
#include <cmath>
#include <limits>
#include <algorithm>

// Eigenvalue location for the weighted adjacency matrix A of a tree, without
// building a matrix (Jacobs & Trevisan 2011, Locating the eigenvalues of
// trees, Linear Algebra and its Applications 434: 81-88).
//
// Gaussian elimination of A - xI from the tips towards the root creates no
// fill-in on a tree, so its pivots follow from one O(n) pass:
//   pivot(v) = -x - sum over children c of w(v, c)^2 / pivot(c).
// By Sylvester's law of inertia, the number of negative pivots equals the
// number of eigenvalues of A smaller than x.
class tree_adjacency_spectrum {
 public:
  // edge: (parent, child) pairs with 1-based node ids, as in ape
  tree_adjacency_spectrum(const std::vector< std::array< size_t, 2 >>& edge,
                          const std::vector< double >& el) {
    size_t max_node = 0;
    for (const auto& e : edge) max_node = std::max({max_node, e[0], e[1]});

    std::vector< std::vector< size_t > > child_edges(max_node + 1);
    std::vector< bool > is_child(max_node + 1, false);
    for (size_t i = 0; i < edge.size(); ++i) {
      child_edges[edge[i][0]].push_back(i);
      is_child[edge[i][1]] = true;
    }

    parent_.assign(max_node + 1, 0);
    w2_.assign(max_node + 1, 0.0);
    double max_w2 = 0.0;
    std::vector< double > abs_row_sum(max_node + 1, 0.0);
    for (size_t i = 0; i < edge.size(); ++i) {
      parent_[edge[i][1]] = edge[i][0];
      w2_[edge[i][1]] = el[i] * el[i];
      max_w2 = std::max(max_w2, w2_[edge[i][1]]);
      abs_row_sum[edge[i][0]] += std::abs(el[i]);
      abs_row_sum[edge[i][1]] += std::abs(el[i]);
    }
    // Gershgorin: all eigenvalues lie in [-upper_bound_, upper_bound_]
    upper_bound_ = *std::max_element(abs_row_sum.begin(), abs_row_sum.end());
    // smallest pivot magnitude allowed (as in LAPACK's dstebz)
    pivmin_ = std::numeric_limits<double>::min() * std::max(1.0, max_w2);

    // post-order (children before parents), iteratively
    for (size_t root = 1; root <= max_node; ++root) {
      if (is_child[root] || child_edges[root].empty()) continue;
      std::vector< size_t > stack = {root};
      std::vector< size_t > pre;
      while (!stack.empty()) {
        size_t v = stack.back();
        stack.pop_back();
        pre.push_back(v);
        for (size_t i : child_edges[v]) stack.push_back(edge[i][1]);
      }
      post_order_.insert(post_order_.end(), pre.rbegin(), pre.rend());
    }
    pivot_.resize(max_node + 1);
  }

  // number of eigenvalues of A strictly smaller than x
  size_t count_below(double x) {
    for (size_t v : post_order_) pivot_[v] = -x;
    size_t num_negative = 0;
    for (size_t v : post_order_) {
      double a = pivot_[v];
      if (std::abs(a) < pivmin_) a = -pivmin_;
      if (a < 0) ++num_negative;
      if (parent_[v] != 0) pivot_[parent_[v]] -= w2_[v] / a;
    }
    return num_negative;
  }

  // Smallest strictly positive eigenvalue, by bisection. The spectrum of a
  // tree is symmetric, so count_below(x) - count_below(-x) equals the number
  // of zero eigenvalues for 0 < x <= lambda_min and increases by 2 just above
  // lambda_min. Zero eigenvalues, however many, do not affect the search.
  // Returns NaN if there is no positive eigenvalue.
  double min_positive_eigenvalue(double rel_tol = 1e-14) {
    if (upper_bound_ <= 0.0) return std::nan("");
    auto in_band = [&](double x) { return count_below(x) - count_below(-x); };

    // eigenvalues below this are indistinguishable from zero
    double lo = 1e-13 * upper_bound_;
    double hi = 1.01 * upper_bound_;
    const size_t num_zero = in_band(lo);
    if (in_band(hi) == num_zero) return std::nan("");

    for (int iter = 0; iter < 200 && (hi - lo) > rel_tol * hi; ++iter) {
      const double mid = 0.5 * (lo + hi);
      if (in_band(mid) > num_zero) {
        hi = mid;
      } else {
        lo = mid;
      }
    }
    return 0.5 * (lo + hi);
  }

  // Largest eigenvalue, by bisection: the smallest x with all eigenvalues
  // below x. Returns NaN if the tree has no edges.
  double max_eigenvalue(double rel_tol = 1e-14) {
    if (upper_bound_ <= 0.0) return std::nan("");
    const size_t num_nodes = post_order_.size();
    double lo = 0.0;    // a tree with an edge has a positive eigenvalue
    double hi = 1.01 * upper_bound_;
    for (int iter = 0; iter < 200 && (hi - lo) > rel_tol * hi; ++iter) {
      const double mid = 0.5 * (lo + hi);
      if (count_below(mid) == num_nodes) {
        hi = mid;
      } else {
        lo = mid;
      }
    }
    return 0.5 * (lo + hi);
  }

 private:
  std::vector< size_t > parent_;      // 0 for a root
  std::vector< double > w2_;          // squared length of the edge above
  std::vector< size_t > post_order_;
  std::vector< double > pivot_;
  double upper_bound_ = 0.0;
  double pivmin_ = 0.0;
};
