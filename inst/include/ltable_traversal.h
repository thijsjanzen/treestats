// inst/include/ltable_traversal.h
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
#include <algorithm>   // std::max
#include "util.h"      // NOLINT [build/include_subdir]

// ---------------------------------------------------------------------------
// ltable_traversal
//
// A single O(n) backward scan over a standard ltable. Visits every internal
// merge point exactly once, youngest first, without copying or mutating the
// ltable.
//
// Template parameters
//   INIT  — starting value for each row's working counter (1 or 2)
//   MERGE — how to combine L and R into the new parent value:
//             merge_sum:     parent = L + R          (tip-count statistics)
//             merge_max:     parent = 1 + max(L, R)  (depth / diameter)
//
// Usage:
//   ltable_traversal<1, merge_sum> trav(ltab);
//   trav.traverse([&](int L, int R) { stat += some_fn(L, R); });
// ---------------------------------------------------------------------------

struct merge_sum {
  static int apply(int L, int R) { return L + R; }
};

struct merge_max {
  static int apply(int L, int R) { return 1 + std::max(L, R); }
};

template <int INIT, typename MERGE>
class ltable_traversal {
 public:
  explicit ltable_traversal(const ltable& l)
    : ltable_(l), state_(l.size(), INIT) {
    verify_ltable();
  }

  // Visit every internal node youngest-first.
  // fn is called as fn(L, R) for each merge.
  // The ltable is never modified; state_ is a fresh working array per call.
  template <typename F>
  void traverse(F&& fn) {
    std::fill(state_.begin(), state_.end(), INIT);   // reset for reuse
    for (int i = static_cast<int>(ltable_.size()) - 1; i > 0; --i) {
      int parent = std::abs(static_cast<int>(ltable_[i][1])) - 1;
      int L = state_[i];
      int R = state_[parent];
      state_[parent] = MERGE::apply(L, R);
      fn(L, R);
    }
  }

  double collect_stat(double (*fn)(int, int)) {
    double s = 0.0;
    traverse([&](int L, int R) { s += fn(L, R); });
    return s;
  }

  void verify_ltable() {
    for (size_t i = 0; i < ltable_.size(); ++i) {
      auto id = std::abs(ltable_[i][2]);
      if (id != i + 1) {
        throw std::out_of_range("misformed ltable");
      }
    }
  }

  std::size_t size() const { return ltable_.size(); }

 private:
  const ltable& ltable_;     // non-owning — no copy, no mutation
  std::vector<int> state_;   // working array, reset before each traverse
};

// Convenience aliases matching the two use-cases
using ltable_tip_traversal   = ltable_traversal<1, merge_sum>;  // tip counts
using ltable_depth_traversal = ltable_traversal<1, merge_max>;  // depths

// For betweenness: needs node counts (tips + internal), so init=2, same merge
using ltable_node_traversal  = ltable_traversal<2, merge_sum>;
