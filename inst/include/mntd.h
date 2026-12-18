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
#pragma once

#include <vector>
#include <array>
#include <numeric>
#include <limits>
#include <algorithm>

double calc_mntd_ltable(const ltable& ltable_) {
  std::vector<double> dist(ltable_.size() + 1, -1);

  for (const auto& i : ltable_) {
    auto parent = std::abs(i[1]);
    auto daughter = std::abs(i[2]);
    auto dist_to_nearest_taxon = 2 * i[0];
    if (i[3] != -1) {
      dist_to_nearest_taxon = i[0] + (i[0] - i[3]);
    }

    if (daughter < 0 || daughter > dist.size()) {
      throw std::out_of_range("daughter outside dist");
    }

    dist[daughter] = dist_to_nearest_taxon;

    if (parent < 0 || parent > dist.size()) {
      throw std::out_of_range("parent outside dist");
    }

    if (dist[parent] > 0) {
      if (dist_to_nearest_taxon < dist[parent]) {
        dist[parent] = dist_to_nearest_taxon;
      }
    } else {
      dist[parent] = dist_to_nearest_taxon;
    }
  }

  dist[0]= 0.0;
  auto sum_dist = std::accumulate(dist.begin(), dist.end(), 0.0);
  return sum_dist * 1.0 / ltable_.size();
}

double calc_mntd_stat(const std::vector< std::array< size_t, 2 >>& edge,
                      const std::vector<double>& el) {
  size_t root_no = edge[0][0];
  size_t max_num = 0;
  for (const auto& i : edge) {
    if (i[0] > max_num) max_num = i[0];
    if (i[0] < root_no) root_no = i[0];
  }

  std::vector<double> node_heights(max_num + 1, 0);
  for (size_t i = 0; i < edge.size(); ++i) {
    node_heights[edge[i][1]] = node_heights[edge[i][0]] + el[i];
  }

  // first N entries are distance from root to tips.
  double crown_age = *std::max_element(node_heights.begin(),
                                       node_heights.begin() + root_no);

  for (auto& i : node_heights) {
    i = crown_age - i;
  }

  // and now we calculate mntd, this is always the distance
  // to the parent root * 2.
  double mntd = 0.0;
  for (const auto& i : edge) {
    if (i[1] < root_no) {  // we now have a tip
      mntd += node_heights[i[0]] * 2;
    }
  }

  mntd *= 1.0 / (root_no - 1);
  return(mntd);
}

// this improved version was fully cooked by chatGPT
double calc_var_mpd_stat(
    const std::vector<std::array<size_t, 2>>& edge,
    const std::vector<double>& el) {

  const size_t n_edges = edge.size();
  const size_t n_nodes = n_edges + 1;
  const size_t n_tips = (n_edges + 2) / 2;

  // Number of tips below each node.
  std::vector<size_t> n(n_nodes, 0);

  // Sum of distances from descendant tips to node.
  std::vector<double> s(n_nodes, 0.0);

  // Sum of squared distances from descendant tips to node.
  std::vector<double> q(n_nodes, 0.0);

  // Sum of pairwise distances within subtree.
  double total_sum = 0.0;

  // Sum of squared pairwise distances within subtree.
  double total_sum_sq = 0.0;

  /*
   * ape's edge matrix is normally ordered such that children occur
   * after their parents. Therefore process edges backwards.
   *
   * First initialize tip counts.
   */
  for (size_t i = 0; i < n_edges; ++i) {
    const size_t child = edge[i][1] - 1;

    // Tips are the first n_tips nodes in ape numbering.
    if (child < n_tips)
      n[child] = 1;
  }

  /*
   * Process each edge from the tips towards the root.
   */
  for (size_t i = n_edges; i-- > 0;) {
    const size_t parent = edge[i][0] - 1;
    const size_t child  = edge[i][1] - 1;
    const double length = el[i];

    const size_t nc = n[child];

    if (nc == 0)
      continue;

    // Distances from child descendants to parent.
    const double sc =
      s[child] + static_cast<double>(nc) * length;

    const double qc =
      q[child]
    + 2.0 * length * s[child]
    + static_cast<double>(nc) * length * length;

    /*
     * Combine this child with all previously processed children
     * of the parent.
     */
    const size_t np = n[parent];

    if (np > 0) {
      total_sum +=
        static_cast<double>(nc) * s[parent]
      + static_cast<double>(np) * sc;

      total_sum_sq +=
      static_cast<double>(nc) * q[parent]
      + static_cast<double>(np) * qc
      + 2.0 * s[parent] * sc;
    }

    n[parent] += nc;
    s[parent] += sc;
    q[parent] += qc;
  }

  const double pairs =
    static_cast<double>(n_tips) *
    static_cast<double>(n_tips - 1) / 2.0;

  if (pairs == 0.0)
    return 0.0;

  // Population variance of all unordered tip pairs.
  const double mean = total_sum / pairs;

  return total_sum_sq / pairs - mean * mean;
}

// Mean and population variance of the distances between all pairs of tips,
// for any tree (rooted or unrooted, polytomies allowed) and any order of the
// edges, in O(n) time and memory. Per node v, we track the number of tips
// below v (n), and the sum (s) and sum of squares (q) of the distances from
// those tips to v. When a child subtree c is merged into v, every tip in c is
// paired with every tip already collected at v, which adds
// n_c * s_v + n_v * s_c to the sum of distances, and
// n_c * q_v + n_v * q_c + 2 * s_v * s_c to the sum of squared distances
// (with s_c, q_c measured from v).
// Node ids are 1-based as in ape. Returns {mean, variance}; both are NaN for
// fewer than two tips.
inline std::array<double, 2> calc_pair_dist_moments(
    const std::vector< std::array< size_t, 2 >>& edge,
    const std::vector< double >& el) {
  size_t max_node = 0;
  for (const auto& e : edge) max_node = std::max({max_node, e[0], e[1]});

  std::vector< std::vector< size_t > > child_edges(max_node + 1);
  std::vector< char > is_child(max_node + 1, 0);
  for (size_t i = 0; i < edge.size(); ++i) {
    child_edges[edge[i][0]].push_back(i);
    is_child[edge[i][1]] = 1;
  }
  size_t root = edge.empty() ? 0 : edge[0][0];
  for (const auto& e : edge) {
    if (!is_child[e[0]]) {
      root = e[0];
      break;
    }
  }

  // nodes in pre-order (parents before children), independent of edge order
  std::vector< size_t > order;
  order.reserve(max_node);
  std::vector< size_t > stack = {root};
  while (!stack.empty()) {
    auto v = stack.back();
    stack.pop_back();
    order.push_back(v);
    for (auto ei : child_edges[v]) stack.push_back(edge[ei][1]);
  }

  std::vector< double > n(max_node + 1, 0.0);
  std::vector< double > s(max_node + 1, 0.0);
  std::vector< double > q(max_node + 1, 0.0);
  double total_sum = 0.0;
  double total_sum_sq = 0.0;

  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    auto v = *it;
    if (child_edges[v].empty()) {  // tip
      n[v] = 1.0;
      continue;
    }
    for (auto ei : child_edges[v]) {
      auto c = edge[ei][1];
      double len = el[ei];
      double nc = n[c];
      double sc = s[c] + nc * len;
      double qc = q[c] + 2.0 * len * s[c] + nc * len * len;

      total_sum += nc * s[v] + n[v] * sc;
      total_sum_sq += nc * q[v] + n[v] * qc + 2.0 * s[v] * sc;

      n[v] += nc;
      s[v] += sc;
      q[v] += qc;
    }
  }

  double n_tips = n[root];
  double pairs = n_tips * (n_tips - 1.0) / 2.0;
  if (pairs <= 0.0) {
    double nan = std::numeric_limits<double>::quiet_NaN();
    return {nan, nan};
  }
  double mean = total_sum / pairs;
  // E[d^2] - E[d]^2 can come out slightly below zero by rounding
  double var = std::max(0.0, total_sum_sq / pairs - mean * mean);
  return {mean, var};
}

// Mean nearest taxon distance for any rooted tree (ultrametric or not,
// polytomies allowed), in O(n). Two passes over the tree:
//   down[v]: distance from node v to the closest tip in its own subtree
//   up[v]:   distance from node v to the closest tip outside its subtree
// For a tip, up[tip] is the distance to its nearest other tip.
// Node ids are 1-based as in ape: tips are 1..n_tips.
inline double calc_mntd_general(
    const std::vector< std::array< size_t, 2 >>& edge,
    const std::vector< double >& el) {
  const double inf = std::numeric_limits<double>::infinity();
  size_t max_node = 0;
  for (const auto& e : edge) max_node = std::max({max_node, e[0], e[1]});

  std::vector< std::vector< size_t > > child_edges(max_node + 1);
  std::vector< bool > is_child(max_node + 1, false);
  for (size_t i = 0; i < edge.size(); ++i) {
    child_edges[edge[i][0]].push_back(i);
    is_child[edge[i][1]] = true;
  }

  size_t root = 0;
  for (size_t v = 1; v <= max_node; ++v) {
    if (!is_child[v] && !child_edges[v].empty()) {
      root = v;
      break;
    }
  }
  if (root == 0) return 0.0;

  // pre-order (parents before children), iteratively to avoid deep recursion
  std::vector< size_t > order;
  order.reserve(max_node);
  std::vector< size_t > stack = {root};
  while (!stack.empty()) {
    size_t v = stack.back();
    stack.pop_back();
    order.push_back(v);
    for (size_t i : child_edges[v]) stack.push_back(edge[i][1]);
  }

  // pass 1 (children before parents): closest tip below
  std::vector< double > down(max_node + 1, inf);
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const size_t v = *it;
    if (child_edges[v].empty()) {
      down[v] = 0.0;   // a tip
      continue;
    }
    for (size_t i : child_edges[v]) {
      down[v] = std::min(down[v], el[i] + down[edge[i][1]]);
    }
  }

  // pass 2 (parents before children): closest tip outside the subtree
  std::vector< double > up(max_node + 1, inf);
  for (size_t v : order) {
    double best1 = inf, best2 = inf;
    size_t best1_edge = edge.size();
    for (size_t i : child_edges[v]) {
      const double d = el[i] + down[edge[i][1]];
      if (d < best1) {
        best2 = best1;
        best1 = d;
        best1_edge = i;
      } else if (d < best2) {
        best2 = d;
      }
    }
    for (size_t i : child_edges[v]) {
      const double via_sibling = (i == best1_edge) ? best2 : best1;
      up[edge[i][1]] = el[i] + std::min(up[v], via_sibling);
    }
  }

  double sum = 0.0;
  size_t n_tips = 0;
  for (size_t v = 1; v <= max_node; ++v) {
    if (child_edges[v].empty() && is_child[v]) {
      sum += up[v];
      ++n_tips;
    }
  }
  return n_tips > 0 ? sum / n_tips : 0.0;
}

