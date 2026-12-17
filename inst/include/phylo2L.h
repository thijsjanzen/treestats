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

#include <RcppArmadillo.h>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>

#include <utility>
#include <string>

#include "branching_times.h"   // NOLINT [build/include_subdir]

// row_of_child[v] = index of the row in pre_Ltable whose child (column 2)
// is node v, or npos if there is none (the root). Node ids are 1-based.
inline std::vector< size_t > make_row_of_child(
    const std::vector< std::array<double, 6>>& pre_Ltable,
    size_t max_node) {
  std::vector< size_t > row_of_child(max_node + 1, std::string::npos);
  for (size_t i = 0; i < pre_Ltable.size(); ++i) {
    row_of_child[static_cast<size_t>(pre_Ltable[i][2])] = i;
  }
  return row_of_child;
}

// Traces each lineage back in time. Tips are processed in label order
// (1, 2, ..., n); each tip claims its ancestors until it reaches a node
// already claimed by an earlier tip (or the root). This gives the same
// result as repeatedly merging the row with the smallest child id into its
// parent's row, but in O(n) instead of O(n^2).
inline std::vector< std::array<double, 6>> get_realL(
    const std::vector< std::array<double, 6>>& pre_Ltable,
    const std::vector< size_t >& row_of_child,
    size_t num_tips) {
  std::vector< size_t > claimed_by(row_of_child.size(), 0);
  std::vector< std::array<double, 6>> realL;
  realL.reserve(num_tips);

  for (size_t tip = 1; tip <= num_tips; ++tip) {
    size_t row = row_of_child[tip];
    if (row == std::string::npos) continue;
    const double ee = pre_Ltable[row][5];
    while (true) {
      const size_t parent = static_cast<size_t>(pre_Ltable[row][1]);
      std::array<double, 6> entry = pre_Ltable[row];
      entry[2] = static_cast<double>(tip);
      entry[5] = ee;
      if (claimed_by[parent] != 0) {          // joins an earlier lineage
        entry[1] = static_cast<double>(claimed_by[parent]);
        realL.push_back(entry);
        break;
      }
      claimed_by[parent] = tip;
      const size_t parent_row = row_of_child[parent];
      if (parent_row == std::string::npos) {  // reached the root
        realL.push_back(entry);
        break;
      }
      row = parent_row;                       // continue up the tree
    }
  }

  std::sort(realL.begin(), realL.end(), [&](const std::array< double, 6>& v1,
                        const std::array< double, 6>& v2) {
      return v1[0] == v2[0] ? v1[2] < v2[2] : v1[0] > v2[0];
    });
  return realL;
}

inline
  std::vector< std::array< double, 4> > phylo_to_l_cpp(const Rcpp::List& phy) {
  std::vector< double > brts = branching_times_phy(phy);

  auto min_brts = *std::min_element(brts.begin(), brts.end());
  if (min_brts < 0.0) {
    for (auto& i : brts) {
      i += fabs(min_brts);
    }
  }

  size_t num_species = static_cast<size_t>(phy["Nnode"]) + 1;

  Rcpp::StringVector tiplabel = phy["tip.label"];
  Rcpp::NumericMatrix edge    = phy["edge"];
  Rcpp::NumericVector edge_length = phy["edge.length"];

  size_t num_tips = tiplabel.size();

  std::vector< double > brt_preL(edge.nrow());
  double min_brt_preL = 1e10;

  for (int i = 0; i < edge.nrow(); ++i) {
    auto index = edge(i, 0) - num_tips - 1;   // -1 because 0 indexing
    brt_preL[i] = brts[index];
    if (brt_preL[i] < min_brt_preL) {
      min_brt_preL = brt_preL[i];
    }
  }

  if (min_brt_preL == 0.0) {
    double correction = 0.0;
    for (int i = 0; i < edge_length.size(); ++i) {
      if (brt_preL[i] == 0.0) {
        if (edge_length[i] > correction) {
          correction = edge_length[i];
        }
      }
    }

    for (auto& i : brt_preL) {
      i += correction;
    }
  }

  std::vector< std::array<double, 6>> pre_Ltable(brt_preL.size());

  for (size_t i = 0; i < brt_preL.size(); ++i) {
    pre_Ltable[i][0] = brt_preL[i];
    pre_Ltable[i][1] = edge(i, 0);
    pre_Ltable[i][2] = edge(i, 1);
    pre_Ltable[i][3] = edge_length[i];
    pre_Ltable[i][4] = brt_preL[i] - edge_length[i];
  }

  // all identical up to here (23-11-2023)
  size_t max_node = 0;
  for (int i = 0; i < edge.nrow(); ++i) {
    max_node = std::max(max_node, static_cast<size_t>(edge(i, 0)));
    max_node = std::max(max_node, static_cast<size_t>(edge(i, 1)));
  }
  const std::vector< size_t > row_of_child = make_row_of_child(pre_Ltable,
                                                               max_node);
  auto find_row = [&](size_t node) {
    return node < row_of_child.size() ? row_of_child[node] : std::string::npos;
  };

  std::vector<double> eeindicator(edge_length.size(), 0);

  std::vector< size_t > extant_species_index;
  for (size_t i = 0; i < pre_Ltable.size(); ++i) {
    if (pre_Ltable[i][4] <= 1e-6) {
      extant_species_index.push_back(pre_Ltable[i][2]);
      eeindicator[i] = -1;
    }
  }

  std::sort(extant_species_index.begin(), extant_species_index.end());
  for (size_t i = 1; i <= num_species; ++i) {
    bool found = std::binary_search(extant_species_index.begin(),
                                    extant_species_index.end(),
                                    i);
    if (!found) {
      size_t index = find_row(i);
      if (index != std::string::npos) {
        eeindicator[index] = pre_Ltable[index][4];
      }
    }
  }

  // verified correct so far
  for (size_t i = 0; i < eeindicator.size(); ++i) {
    pre_Ltable[i][5] = eeindicator[i];
  }

  // verified identical

  std::vector< std::array<double, 6>> realL = get_realL(pre_Ltable,
                                                        row_of_child,
                                                        num_tips);

  std::vector< std::array< double, 4> > L(realL.size());

  // position (1-based) in realL of each lineage label (column 2)
  std::vector< size_t > pos_of_label(num_tips + 1, 0);
  for (size_t i = 0; i < realL.size(); ++i) {
    pos_of_label[static_cast<size_t>(realL[i][2])] = i + 1;
  }

  for (size_t i = 0; i < realL.size(); ++i) {
    L[i][0] = realL[i][0];
    L[i][1] = realL[i][1];
    L[i][2] = i + 1;
    L[i][3] = realL[i][5];

    const size_t parent_label = static_cast<size_t>(realL[i][1]);
    if (parent_label <= num_tips && pos_of_label[parent_label] != 0) {
      L[i][1] = pos_of_label[parent_label];
    }
  }

  L[0][1] = 0;
  L[0][2] = -1;
  L[1][1] = -1;

  // daughters of each row, by (positive) parent id
  std::vector< std::vector< size_t > > daughters(L.size() + 1);
  for (size_t j = 0; j < L.size(); ++j) {
    if (L[j][1] > 0 && L[j][1] <= L.size()) {
      daughters[static_cast<size_t>(L[j][1])].push_back(j);
    }
  }

  // propagate the negative sign of the first crown lineage to its
  // descendants; daughters always come after their parent, so one
  // forward pass suffices
  for (size_t i = 1; i < L.size(); ++i) {
    if (L[i - 1][2] < 0) {
      const auto ref = static_cast<size_t>(std::abs(L[i - 1][2]));
      for (size_t j : daughters[ref]) {
        L[j][1] = L[i - 1][2];
        L[j][2] *= -1;
      }
    }
  }

  return L;
}
