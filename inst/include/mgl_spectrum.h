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
#include <stdexcept>

// Eigenvalues of the modified graph Laplacian of a tree (as in RPANDA),
//   M = diag(r) - Dist,
// where Dist holds the path lengths between all pairs of nodes (tips and
// internal nodes) and r_i is the sum of row i of Dist, without building Dist.
//
// 1. For a tree with positive branch lengths w,
//      Dist^-1 = -L/2 + tau tau^T / (2 W),
//    with L the Laplacian with weights 1 / w, tau_i = 2 - degree_i and W the
//    total branch length (Bapat, Kirkland & Neumann 2005, Linear Algebra and
//    its Applications 401: 193-209). Dist has exactly one positive
//    eigenvalue (Graham & Pollak 1971).
// 2. With Lambda = diag(r) - mu I, T = -L/2 - Lambda^-1 (which has the
//    sparsity pattern of the tree) and u = tau / sqrt(2 W), inertia
//    identities of block matrices give the number of negative eigenvalues of
//    M - mu I, i.e. the number of eigenvalues of M below mu:
//      neg(M - mu I) = neg(Lambda) + neg(T + u u^T) - (N - 1)
//      neg(T + u u^T) = neg(T) + neg(-1 - u^T T^-1 u) - 1
//    neg(T) and u^T T^-1 u follow from one elimination pass from the tips to
//    the root, so counting takes O(N) time.
// 3. All eigenvalues above a lower limit are then found by bisection,
//    in O(N^2 log(1 / tolerance)) time and O(N) memory.
class mgl_spectrum {
 public:
  // edge: (parent, child) pairs with 1-based node ids, as in ape;
  // all branch lengths must be positive
  mgl_spectrum(const std::vector< std::array< size_t, 2 >>& edge,
               const std::vector< double >& el) {
    size_t max_node = 0;
    for (const auto& e : edge) max_node = std::max({max_node, e[0], e[1]});

    std::vector< std::vector< size_t > > children(max_node + 1);
    std::vector< size_t > parent(max_node + 1, 0);
    std::vector< double > w(max_node + 1, 0.0);
    std::vector< double > inv_w_sum(max_node + 1, 0.0);
    std::vector< int > degree(max_node + 1, 0);
    double total_length = 0.0;
    for (size_t i = 0; i < edge.size(); ++i) {
      if (!(el[i] > 0.0)) {
        throw std::invalid_argument(
            "mgl_spectrum needs positive branch lengths");
      }
      const size_t p = edge[i][0], c = edge[i][1];
      children[p].push_back(c);
      parent[c] = p;
      w[c] = el[i];
      inv_w_sum[p] += 1.0 / el[i];
      inv_w_sum[c] += 1.0 / el[i];
      ++degree[p];
      ++degree[c];
      total_length += el[i];
    }

    size_t root = 0;
    for (size_t v = 1; v <= max_node; ++v) {
      if (parent[v] == 0 && !children[v].empty()) {
        root = v;
        break;
      }
    }
    if (root == 0) throw std::invalid_argument("tree without root");

    // pre-order (parents before children), iteratively
    std::vector< size_t > pre_order;
    pre_order.reserve(max_node);
    std::vector< size_t > stack = {root};
    while (!stack.empty()) {
      const size_t v = stack.back();
      stack.pop_back();
      pre_order.push_back(v);
      for (size_t c : children[v]) stack.push_back(c);
    }
    n_ = pre_order.size();

    // r_v = sum of distances from v to all nodes: node counts of subtrees,
    // the sum of depths at the root, then moving the reference node down
    std::vector< double > subtree_size(max_node + 1, 1.0);
    for (auto it = pre_order.rbegin(); it != pre_order.rend(); ++it) {
      if (parent[*it] != 0) subtree_size[parent[*it]] += subtree_size[*it];
    }
    std::vector< double > depth(max_node + 1, 0.0), r(max_node + 1, 0.0);
    for (size_t v : pre_order) {
      if (parent[v] != 0) depth[v] = depth[parent[v]] + w[v];
      r[root] += depth[v];
    }
    for (size_t v : pre_order) {
      if (parent[v] != 0) {
        r[v] = r[parent[v]] + w[v] * (static_cast<double>(n_) -
                                      2.0 * subtree_size[v]);
      }
    }

    // store everything in post-order positions: children before parents,
    // and sequential memory access in count_below()
    std::vector< size_t > pos(max_node + 1, 0);
    for (size_t i = 0; i < n_; ++i) pos[pre_order[n_ - 1 - i]] = i;
    parent_pos_.resize(n_);
    base_.resize(n_);
    r_.resize(n_);
    t_.resize(n_);
    u_.resize(n_);
    const double u_scale = 1.0 / std::sqrt(2.0 * total_length);
    double max_t2 = 0.0;
    for (size_t i = 0; i < n_; ++i) {
      const size_t v = pre_order[n_ - 1 - i];
      parent_pos_[i] = (parent[v] != 0) ? pos[parent[v]] : n_;  // n_: dummy
      base_[i] = -0.5 * inv_w_sum[v];
      r_[i] = r[v];
      t_[i] = (parent[v] != 0) ? 0.5 / w[v] : 0.0;   // T(v, parent(v))
      u_[i] = (2.0 - degree[v]) * u_scale;
      max_t2 = std::max(max_t2, t_[i] * t_[i]);
      r_max_ = std::max(r_max_, r[v]);
    }
    pivmin_ = std::numeric_limits<double>::min() * std::max(1.0, max_t2);
    pivot_.resize(n_ + 1);
    y_.resize(n_ + 1);
  }

  // number of eigenvalues of M strictly smaller than mu
  long count_below(double mu) {
    long num_negative = 0;   // neg(Lambda) + neg(T)
    for (size_t i = 0; i < n_; ++i) {
      double lambda = r_[i] - mu;
      if (lambda < 0) ++num_negative;
      if (std::abs(lambda) < pivmin_) lambda = -pivmin_;
      pivot_[i] = base_[i] - 1.0 / lambda;
      y_[i] = u_[i];
    }
    // elimination of T from the tips to the root, and s = u^T T^-1 u
    double s = 0.0;
    for (size_t i = 0; i < n_; ++i) {
      double a = pivot_[i];
      if (std::abs(a) < pivmin_) a = -pivmin_;
      if (a < 0) ++num_negative;
      const double inv_a = 1.0 / a;
      s += y_[i] * y_[i] * inv_a;
      const size_t p = parent_pos_[i];
      pivot_[p] -= t_[i] * t_[i] * inv_a;
      y_[p] -= t_[i] * inv_a * y_[i];
    }
    // neg(T + u u^T) = neg(T) + neg(-1 - s) - 1 (bordered matrix), and
    // Dist^-1 has N - 1 negative eigenvalues
    const long neg_schur = (-1.0 - s < 0) ? 1 : 0;
    return num_negative + neg_schur - 1 - (static_cast<long>(n_) - 1);
  }

  // all eigenvalues >= lower, in increasing order, by bisection with
  // shared intervals, to relative precision rel_tol
  std::vector< double > eigenvalues_above(double lower,
                                          double rel_tol = 1e-12) {
    struct interval {
      double lo, hi;
      long count_lo, count_hi;
    };
    // Gershgorin: all eigenvalues lie in [0, 2 * max(r)]
    const double upper = 2.0 * r_max_ * (1.0 + 1e-10) + 1.0;
    std::vector< double > out;
    std::vector< interval > todo = {{lower, upper,
                                     count_below(lower), count_below(upper)}};
    while (!todo.empty()) {
      const interval a = todo.back();
      todo.pop_back();
      const long k = a.count_hi - a.count_lo;
      if (k == 0) continue;
      if (a.hi - a.lo <= rel_tol * a.hi) {
        for (long j = 0; j < k; ++j) out.push_back(0.5 * (a.lo + a.hi));
        continue;
      }
      const double mid = 0.5 * (a.lo + a.hi);
      const long count_mid = count_below(mid);
      todo.push_back({a.lo, mid, a.count_lo, count_mid});
      todo.push_back({mid, a.hi, count_mid, a.count_hi});
    }
    std::sort(out.begin(), out.end());
    return out;
  }

 private:
  size_t n_ = 0;
  std::vector< size_t > parent_pos_;
  std::vector< double > base_;   // -L(v, v) / 2
  std::vector< double > r_;
  std::vector< double > t_;
  std::vector< double > u_;
  std::vector< double > pivot_;
  std::vector< double > y_;
  double r_max_ = 0.0;
  double pivmin_ = 0.0;
};
