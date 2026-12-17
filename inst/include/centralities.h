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
#include <algorithm>   // min element
#include <utility>     // swap
#include <stack>

#include "util.h"       // NOLINT [build/include_subdir]
#include "binom.h"      // NOLINT [build/include_subdir]
#include "ltable_traversal.h"  // NOLINT [build/include_subdir]

using edge   = std::vector< std::array< size_t, 2 >>;

struct LRSizes {
  void compute(const edge& e,
               const std::vector<double>& el,
               bool is_poly) {
    if (is_poly) {
      root_no = e[0][0];
      max_node_no = e[0][0];

      for (const auto& i : e) {
        if (i[0] < root_no) root_no = i[0];
        if (i[0] > max_node_no) max_node_no = i[0];
      }

      n_ = root_no - 1;
      N_ = max_node_no;
    } else {
      n_ = 1 + static_cast<int>(static_cast<int>(e.size()) * 0.5);  // num tips
      N_ = 2 * n_ - 1;
    }

    Tab = std::vector< std::vector< double >>(N_ - n_);
    for (auto& i : Tab) i.reserve(2);   // already reserve 2 daughters

    std::array<int, 2> curRow;

    for (int ind = N_ - 2; ind >= 0; ind--) {
      curRow = { static_cast<int>(e[ind][0]) - n_ - 1,
                 static_cast<int>(e[ind][1]) - n_ - 1 };

      if (ind < 0 || ind >= static_cast<int>(el.size())) {
        throw std::runtime_error("ind out of range el");
      }

      double W = use_branch_length ? el[ind] : 1.0;

      if (curRow[1] >= static_cast<int>(Tab.size())) {
        throw std::runtime_error("curRow[1] out of range Tab");
      }

      double new_val = W;
      if (use_max) {
        if (curRow[1] > 0) {
          new_val += *std::max_element(Tab[curRow[1]].begin(),
                                       Tab[curRow[1]].end());
        }
      } else {
        // use sum
        if (curRow[1] > 0) {
          for (size_t i = 0; i < Tab[curRow[1]].size(); ++i) {
            new_val += Tab[curRow[1]][i];
          }
        }
      }

      int x = curRow[0];
      if (x < 0 || x >= static_cast<int>(Tab.size())) {
        throw std::runtime_error("curRow[0] out of range Tab");
      }

      Tab[x].push_back(new_val);
    }
  }

  std::vector<double> create_q(const int offset) {
    std::vector<double> q(Tab.size(), 0.0);
    size_t cnt = 0;
    for (const auto& i : Tab) {
      q[cnt] = offset + std::accumulate(i.cbegin(), i.cend(), 0.0);
      cnt++;
    }
    return q;
  }

  LRSizes(bool use_br, bool use_m) : use_branch_length(use_br), use_max(use_m) {
    n_ = N_ = -1;   // will be set later
  }

  int n_;
  int N_;
  bool use_branch_length;
  bool use_max;
  int root_no;
  int max_node_no;
  std::vector< std::vector<double> > Tab;   // (n - 1, { -1, -1 });
};

double wiener(const edge& e,
              const std::vector<double>& el,
              bool normalize = false,
              bool weight = false,
              bool is_poly = false) {
  LRSizes sub_tree_sizes(false, false);
  sub_tree_sizes.compute(e, el, is_poly);
  auto q = sub_tree_sizes.create_q(1);

  int N = sub_tree_sizes.N_;

  double W = 0.0;
  for (size_t i = 0; i < e.size(); ++i) {
    int curEndpoint = static_cast<int>(e[i][1]);
    double curQ = 1.0;
    if (curEndpoint <= sub_tree_sizes.n_) {
        curQ = 1;
    } else {
        curQ = q[curEndpoint - sub_tree_sizes.n_ - 1];
    }

    double bl = weight ? el[i] : 1.0;

    W += curQ * (N - curQ) * bl;
  }

  if (normalize) {
    W *= 1.0 / binom_coeff_2(N);
  }

  return W;
}

double max_betweenness(const edge& e,
                       const std::vector<double>& el,
                       bool is_poly) {
  LRSizes sub_tree_sizes(false, false);

  sub_tree_sizes.compute(e, el, is_poly);

  auto q = sub_tree_sizes.create_q(0);

  double max_betweenness = -1.0;
  for (size_t i = 0; i < sub_tree_sizes.Tab.size(); ++i) {
    double sum_sq = 0.0;
    for (double s : sub_tree_sizes.Tab[i]) {
        sum_sq += s * s;
    }

    double child_pairs = (q[i] * q[i] - sum_sq) / 2.0;

    double N_ = sub_tree_sizes.N_;

    double local_b = child_pairs + q[i] * (N_ - 1 - q[i]);

    if (local_b > max_betweenness) max_betweenness = local_b;
  }
  return max_betweenness;
}

double sum_weighed_heights(const edge& e,
                           const std::vector<double>& el,
                           int n,
                           int N) {
  std::vector<double> Tab(N, 0.0);
  for (int ind = 0; ind < N - 1; ++ind) {
    auto curRow = e[ind];

    if (curRow[1] - 1 < 0 || curRow[1] - 1 > Tab.size()) {
      throw std::runtime_error("curRow[1] in weighed_heights out of range");
    }
    if (curRow[0] - 1 < 0 || curRow[0] - 1 > Tab.size()) {
      throw std::runtime_error("curRow[0] in weighed_heights out of range");
    }
    if (ind < 0 || ind >= static_cast<int>(el.size())) {
      throw std::runtime_error("ind out of range in weighed_heights");
    }

    Tab[curRow[1] - 1] = el[ind] + Tab[curRow[0] - 1];
  }

  return std::accumulate(Tab.begin(), Tab.end(), 0.0);
}


double min_farness(const edge& local_edge,
                   const std::vector<double>& el,
                   bool weight,
                   bool is_poly) {
  LRSizes sub_tree_sizes(false, false);   // do not pass weight here.
  sub_tree_sizes.compute(local_edge, el, is_poly);

  auto sizes = sub_tree_sizes.create_q(0);

  size_t n = sub_tree_sizes.n_;
  int    N = sub_tree_sizes.N_;

  std::vector<double> farness(N);

  if (n >= farness.size()) {
    throw std::runtime_error("n >= farness.size()");
  }

  if (weight) {
    farness[n] = sum_weighed_heights(local_edge, el, n, N);
  } else {
    farness[n] = std::accumulate(sizes.begin(), sizes.end(), 0.0);
  }

  for (size_t ind = 0; ind < local_edge.size(); ++ind) {
    auto curRow = local_edge[ind];
    auto kid = curRow[1];

    if (kid > n) {
      if (kid - n - 1 < 0 || kid - n - 1 >= sizes.size()) {
        throw std::runtime_error("kid - n - 1 outside range");
      }
    }

    double subSize = kid > n ? 1.0 + sizes[kid - n - 1] : 1.0;

    double W = weight ? el[ind] : 1.0;

    if (kid - 1 < 0 || kid - 1 >= farness.size()) {
      throw std::runtime_error("kid outside range");
    }
    if (curRow[0] - 1 < 0 || curRow[0] - 1 >= farness.size()) {
      throw std::runtime_error("curRow outside range");
    }

    farness[kid - 1] = farness[curRow[0] - 1] + (N - 2 * subSize) * W;
  }

  return *std::min_element(farness.begin(), farness.end());
}

struct Edge {
  int to;
  double w;
};

void dfs(int start,
         const std::vector<std::vector<Edge>>& adj,
         std::vector<double>& dist) {
  std::fill(dist.begin(), dist.end(), -1.0);

  std::stack<int> st;
  st.push(start);
  dist[start] = 0;

  while (!st.empty()) {
    int v = st.top();
    st.pop();

    for (auto &e : adj[v]) {
      if (dist[e.to] < 0) {
        dist[e.to] = dist[v] + e.w;
        st.push(e.to);
      }
    }
  }
}

double diameter(const edge& e,
                const std::vector<double>& el,
                bool weight = false) {
  // chatgpt magic
  int max_num_nodes = e[0][0];
  for (const auto& i : e) {
    if (i[0] > max_num_nodes) max_num_nodes = i[0];
  }

  std::vector<std::vector<Edge>> adj(max_num_nodes);

  for (int i = 0; i < e.size(); i++) {
    int a = e[i][0] - 1;
    int b = e[i][1] - 1;
    double w = weight ? el[i] : 1.0;

    adj[a].push_back({b, w});
    adj[b].push_back({a, w});
  }

  std::vector<double> dist(max_num_nodes, -1);
  dfs(e[0][0] - 1, adj, dist);

  int u = std::max_element(dist.begin(), dist.end()) - dist.begin();
  std::fill(dist.begin(), dist.end(), -1.0);
  dfs(u, adj, dist);

  return *std::max_element(dist.begin(), dist.end());
}



// LTABLE associated code
double max_betweenness_ltable(const ltable& ltab_) {
  ltable_node_traversal trav(ltab_);        // init=2, merge=sum
  std::vector<std::array<double, 2>> pairs;
  pairs.reserve(ltab_.size() - 2);
  trav.traverse([&](int L, int R) {
    pairs.push_back({L - 1.0, R - 1.0});
  });

  std::vector<double> q(pairs.size());
  for (size_t i = 0; i < pairs.size(); ++i)
    q[i] = pairs[i][0] + pairs[i][1];
  auto n = q.size();
  double max_b = -1.0;
  for (size_t i = 0; i < pairs.size(); ++i) {
    auto local_b = pairs[i][0] * pairs[i][1] + q[i] * (2 * n - q[i]);
    if (local_b > max_b) max_b = local_b;
  }
  return max_b;
}

double diameter_ltable(const ltable& ltab_,
                       bool weight) {
  double diam = 0.0;
  if (weight) {
    // Weighted: branch length = branching time (col 0).
    // Already O(n), unchanged.
    for (size_t i = 1; i < ltab_.size(); ++i) {
      double d = 2.0 * ltab_[i][0];
      if (d > diam) diam = d;
    }
  } else {
    ltable_depth_traversal trav(ltab_);     // init=1, merge=1+max
    trav.traverse([&](int L, int R) {
      double d = static_cast<double>(L + R);
      if (d > diam) diam = d;
    });
  }
  return diam;
}
