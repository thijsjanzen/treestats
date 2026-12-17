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

// Eigenvalue location for matrices with the sparsity pattern of a tree:
// the weighted adjacency matrix A, or the weighted Laplacian L = D - A
// (D: diagonal matrix of summed branch lengths per node). No matrix is built
// (Jacobs & Trevisan 2011, Locating the eigenvalues of trees, Linear Algebra
// and its Applications 434: 81-88).
//
// Gaussian elimination of M - xI from the tips towards the root creates no
// fill-in on a tree, so its pivots follow from one O(n) pass:
//   pivot(v) = M(v, v) - x - sum over children c of w(v, c)^2 / pivot(c),
// with M(v, v) = 0 for A and the summed branch lengths of v for L.
// By Sylvester's law of inertia, the number of negative pivots equals the
// number of eigenvalues of M smaller than x.
class tree_spectrum {
 public:
  enum class matrix_type { adjacency, laplacian };

  // edge: (parent, child) pairs with 1-based node ids, as in ape
  tree_spectrum(const std::vector< std::array< size_t, 2 >>& edge,
                const std::vector< double >& el,
                matrix_type type) : type_(type) {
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
    diag_.assign(max_node + 1, 0.0);
    double max_w2 = 0.0;
    std::vector< double > abs_row_sum(max_node + 1, 0.0);
    for (size_t i = 0; i < edge.size(); ++i) {
      parent_[edge[i][1]] = edge[i][0];
      w2_[edge[i][1]] = el[i] * el[i];
      max_w2 = std::max(max_w2, w2_[edge[i][1]]);
      abs_row_sum[edge[i][0]] += std::abs(el[i]);
      abs_row_sum[edge[i][1]] += std::abs(el[i]);
      if (type_ == matrix_type::laplacian) {
        diag_[edge[i][0]] += el[i];
        diag_[edge[i][1]] += el[i];
      }
    }
    // Gershgorin: all eigenvalues lie in [-upper_bound_, upper_bound_]
    for (size_t v = 0; v <= max_node; ++v) {
      upper_bound_ = std::max(upper_bound_,
                              std::abs(diag_[v]) + abs_row_sum[v]);
    }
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

  // number of eigenvalues strictly smaller than x
  size_t count_below(double x) {
    for (size_t v : post_order_) pivot_[v] = diag_[v] - x;
    size_t num_negative = 0;
    for (size_t v : post_order_) {
      double a = pivot_[v];
      if (std::abs(a) < pivmin_) a = -pivmin_;
      if (a < 0) ++num_negative;
      if (parent_[v] != 0) pivot_[parent_[v]] -= w2_[v] / a;
    }
    return num_negative;
  }

  // Largest eigenvalue: the smallest x with all eigenvalues below x.
  // Returns NaN if the tree has no edges.
  double max_eigenvalue(double rel_tol = 1e-14) {
    if (upper_bound_ <= 0.0) return std::nan("");
    const size_t num_nodes = post_order_.size();
    return bisect([&](double x) { return count_below(x) == num_nodes; },
                  0.0, 1.01 * upper_bound_, rel_tol);
  }

  // Smallest strictly positive eigenvalue. Eigenvalues smaller than 1e-13
  // times the largest eigenvalue are indistinguishable from zero, and
  // treated as zero. Zero eigenvalues, however many, do not affect the
  // search. Returns NaN if there is no positive eigenvalue.
  //  - adjacency: the spectrum of a tree is symmetric, so
  //    count_below(x) - count_below(-x) equals the number of zero eigenvalues
  //    for 0 < x <= lambda_min, and increases by 2 just above lambda_min.
  //  - Laplacian: positive semi-definite, so count_below(x) equals the number
  //    of zero eigenvalues (one for a connected tree, more if branches have
  //    zero length) until x passes lambda_min.
  double min_positive_eigenvalue(double rel_tol = 1e-14) {
    if (upper_bound_ <= 0.0) return std::nan("");
    auto num_below = [&](double x) {
      return type_ == matrix_type::adjacency ?
                count_below(x) - count_below(-x) :
                count_below(x);
    };
    const double lo = 1e-13 * upper_bound_;
    const double hi = 1.01 * upper_bound_;
    const size_t num_zero = num_below(lo);
    if (num_below(hi) == num_zero) return std::nan("");
    return bisect([&](double x) { return num_below(x) > num_zero; },
                  lo, hi, rel_tol);
  }

 private:
  // smallest x in [lo, hi] for which above(x) is true, with above()
  // false at lo and true at hi
  template <typename F>
  double bisect(F above, double lo, double hi, double rel_tol) {
    for (int iter = 0; iter < 200 && (hi - lo) > rel_tol * hi; ++iter) {
      const double mid = 0.5 * (lo + hi);
      if (above(mid)) {
        hi = mid;
      } else {
        lo = mid;
      }
    }
    return 0.5 * (lo + hi);
  }

  matrix_type type_;
  std::vector< size_t > parent_;      // 0 for a root
  std::vector< double > w2_;          // squared length of the edge above
  std::vector< double > diag_;        // diagonal of the matrix
  std::vector< size_t > post_order_;
  std::vector< double > pivot_;
  double upper_bound_ = 0.0;
  double pivmin_ = 0.0;
};
