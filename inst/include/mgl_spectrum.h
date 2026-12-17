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
#include <cstdint>
#include <thread>
#include <atomic>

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
//    in O(N^2 log(1 / tolerance)) time and O(N) memory. Each pass over the
//    tree evaluates `kLanes` shifts at once (shared memory reads, vectorised
//    arithmetic), and intervals can be refined on several threads
//    (std::thread, no other dependencies).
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
  }

  static constexpr int kLanes = 8;   // shifts per pass over the tree

  // scratch memory for counting; one per thread
  struct workspace {
    std::vector< double > pivot, y;
  };
  workspace make_workspace() const {
    workspace ws;
    ws.pivot.resize((n_ + 1) * kLanes);
    ws.y.resize((n_ + 1) * kLanes);
    return ws;
  }

  // number of eigenvalues of M strictly smaller than mu
  int64_t count_below(double mu) const {
    workspace ws = make_workspace();
    double shifts[kLanes];
    int64_t counts[kLanes];
    for (int l = 0; l < kLanes; ++l) shifts[l] = mu;
    count_below(shifts, counts, &ws);
    return counts[0];
  }

  // the same for `kLanes` shifts at once: one pass over the tree. The loops
  // over the kLanes have no dependencies, so the compiler can vectorise them.
  void count_below(const double* mu, int64_t* counts, workspace* ws) const {
    double num_negative[kLanes] = {0.0};   // neg(Lambda) + neg(T)
    double s[kLanes] = {0.0};              // u^T T^-1 u
    double* pivot = ws->pivot.data();
    double* y = ws->y.data();
    for (size_t i = 0; i < n_; ++i) {
      const double ri = r_[i], bi = base_[i], ui = u_[i];
      double* pv = pivot + i * kLanes;
      double* yv = y + i * kLanes;
      for (int l = 0; l < kLanes; ++l) {
        double lambda = ri - mu[l];
        num_negative[l] += (lambda < 0) ? 1.0 : 0.0;
        lambda = (std::abs(lambda) < pivmin_) ? -pivmin_ : lambda;
        pv[l] = bi - 1.0 / lambda;
        yv[l] = ui;
      }
    }
    // elimination of T from the tips to the root
    for (size_t i = 0; i < n_; ++i) {
      const double ti = t_[i], t2 = ti * ti;
      double* pv = pivot + i * kLanes;
      double* yv = y + i * kLanes;
      double* pp = pivot + parent_pos_[i] * kLanes;   // root: dummy slot n_
      double* yp = y + parent_pos_[i] * kLanes;
      for (int l = 0; l < kLanes; ++l) {
        double a = pv[l];
        a = (std::abs(a) < pivmin_) ? -pivmin_ : a;
        num_negative[l] += (a < 0) ? 1.0 : 0.0;
        const double inv_a = 1.0 / a, yl = yv[l];
        s[l] += yl * yl * inv_a;
        pp[l] -= t2 * inv_a;
        yp[l] -= ti * inv_a * yl;
      }
    }
    // neg(T + u u^T) = neg(T) + neg(-1 - s) - 1 (bordered matrix), and
    // Dist^-1 has N - 1 negative eigenvalues
    for (int l = 0; l < kLanes; ++l) {
      const int64_t neg_schur = (-1.0 - s[l] < 0) ? 1 : 0;
      counts[l] = static_cast<int64_t>(num_negative[l]) + neg_schur - 1 -
                  (static_cast<int64_t>(n_) - 1);
    }
  }

  // all eigenvalues >= lower, in increasing order, to relative precision
  // rel_tol, using up to num_threads threads
  std::vector< double > eigenvalues_above(double lower,
                                          double rel_tol = 1e-10,
                                          int num_threads = 1) const {
    // Gershgorin: all eigenvalues lie in [0, 2 * max(r)]
    const double upper = 2.0 * r_max_ * (1.0 + 1e-10) + 1.0;
    workspace ws = make_workspace();
    std::vector< interval > todo = {{lower, upper,
                                     count_below(lower), count_below(upper)}};
    std::vector< double > out;

    const int max_threads = std::max(1,
        static_cast<int>(std::thread::hardware_concurrency()));
    num_threads = std::max(1, std::min(num_threads, max_threads));
    if (num_threads == 1) {
      refine(&todo, &ws, &out, rel_tol, 0);
      std::sort(out.begin(), out.end());
      return out;
    }

    // split serially until there is enough work for all threads ...
    refine(&todo, &ws, &out, rel_tol, 16 * static_cast<size_t>(num_threads));
    // ... then refine the intervals in parallel: each thread takes the next
    // interval from a shared counter, with its own workspace and results
    std::atomic< size_t > next(0);
    std::vector< std::vector< double > > found(num_threads);
    auto run = [&](int t) {
      workspace wst = make_workspace();
      std::vector< interval > mine;
      for (size_t i = next++; i < todo.size(); i = next++) {
        mine.assign(1, todo[i]);
        refine(&mine, &wst, &found[t], rel_tol, 0);
      }
    };
    std::vector< std::thread > threads;
    for (int t = 1; t < num_threads; ++t) threads.emplace_back(run, t);
    run(0);
    for (auto& th : threads) th.join();   // back to a single thread
    for (const auto& f : found) out.insert(out.end(), f.begin(), f.end());
    std::sort(out.begin(), out.end());
    return out;
  }

 private:
  struct interval {
    double lo, hi;
    int64_t count_lo, count_hi;   // eigenvalues below lo and below hi
  };

  // Refines the intervals in `todo`, writing converged eigenvalues to `out`.
  // Each pass evaluates `kLanes` points: one per interval (bisection) when
  // there are enough intervals, otherwise several per interval. If
  // stop_at > 0, stops as soon as `todo` holds at least stop_at intervals.
  void refine(std::vector< interval >* todo, workspace* ws,
              std::vector< double >* out, double rel_tol,
              size_t stop_at) const {
    double shifts[kLanes];
    int64_t counts[kLanes];
    std::vector< interval > batch;
    while (!todo->empty()) {
      if (stop_at > 0 && todo->size() >= stop_at) return;
      // collect up to `kLanes` intervals that still need splitting
      batch.clear();
      while (!todo->empty() && batch.size() < static_cast<size_t>(kLanes)) {
        const interval a = todo->back();
        todo->pop_back();
        const int64_t k = a.count_hi - a.count_lo;
        if (k == 0) continue;
        if (a.hi - a.lo <= rel_tol * a.hi) {
          for (int64_t j = 0; j < k; ++j) out->push_back(0.5 * (a.lo + a.hi));
          continue;
        }
        batch.push_back(a);
      }
      if (batch.empty()) continue;
      // points per interval: spread all kLanes over the batch
      const int nb = static_cast<int>(batch.size());
      int used = 0;
      std::vector< int > points(nb);
      for (int j = 0; j < nb; ++j) {
        points[j] = kLanes / nb + (j < kLanes % nb ? 1 : 0);
        for (int q = 1; q <= points[j]; ++q) {
          const interval& a = batch[j];
          shifts[used++] = a.lo + (a.hi - a.lo) * q / (points[j] + 1);
        }
      }
      for (int l = used; l < kLanes; ++l) shifts[l] = shifts[0];
      count_below(shifts, counts, ws);
      // split each interval at its points
      used = 0;
      for (int j = 0; j < nb; ++j) {
        double lo = batch[j].lo;
        int64_t count_lo = batch[j].count_lo;
        for (int q = 0; q < points[j]; ++q, ++used) {
          todo->push_back({lo, shifts[used], count_lo, counts[used]});
          lo = shifts[used];
          count_lo = counts[used];
        }
        todo->push_back({lo, batch[j].hi, count_lo, batch[j].count_hi});
      }
    }
  }

 private:
  size_t n_ = 0;
  std::vector< size_t > parent_pos_;
  std::vector< double > base_;   // -L(v, v) / 2
  std::vector< double > r_;
  std::vector< double > t_;
  std::vector< double > u_;
  double r_max_ = 0.0;
  double pivmin_ = 0.0;
};
