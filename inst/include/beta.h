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

#include <random>
#include <cmath>
#include <array>
#include <unordered_map>
#include <nloptrAPI.h>
#include <algorithm>
#include <utility>
#include <string>
#include <vector>
#include <numeric>
#include <exception>
#include <stdexcept>
#include <RcppArmadillo.h>


class betastat {
 public:
  explicit betastat(const std::vector< std::array< int, 2 >> e) : edge(e) {
    tiplist = std::vector<int>(edge.size() + 2, -1);
    update_lr_matrix();
  }

  explicit betastat(const ltable& lt_in) : lt_(lt_in) {
    update_lr_matrix_ltable();
  }

  double calc_likelihood(double beta) const {
    std::vector< double > sn = get_sn(beta);
    std::vector< double > ll(lr_.size());
    assert(ll.size() == n_.size());
    for (size_t i = 0; i < n_.size(); ++i) {
      auto index = n_[i];
      assert(index < sn.size() );
      ll[i] = calc_log_prob(i, sn[ index ], beta);
    }
    // 0.0, not 0.f: sum in double
    double sumll = std::accumulate(ll.begin(), ll.end(), 0.0);
    return sumll;
  }

 private:
  std::vector< std::array<int, 2>> lr_;
  std::vector< std::array<int, 2>> edge;
  int max_n_;
  std::vector< int > n_;

  std::vector< int > tiplist;

  const ltable lt_;

  int get_num_tips(const int& label,
                   const int& root_label) {
    if (label >= static_cast<int>(tiplist.size()) ||
        label < 0) {
      throw std::out_of_range("label outside tiplist.size()");
    }

    if (label < root_label) {
      tiplist[label] = 1;
      return 1;
    }

    if (tiplist[label] > 0) {   // tiplist is populated with -1
      return(tiplist[label]);
    }

    std::vector< int > matches(2);
    auto match1 = std::lower_bound(edge.begin(), edge.end(), label,
                                   [&](const auto& a, int val){
      return a[0] < val;
    });

    if (match1 != edge.end()) {
      if ((*match1)[0] == label) {
        matches[0] = (*match1)[1];
        match1++;
        if ((*match1)[0] == label) {
          matches[1] = (*match1)[1];
        } else {
          matches.pop_back();
        }
      }
    } else {
      throw std::runtime_error("can't find matches");
    }

    int s = 0;
    for (const auto& i : matches) {
      s += get_num_tips(i, root_label);
    }
    tiplist[label] = s;
    return s;
  }


  void update_lr_matrix() {
    auto root_label = edge[0][0];

    std::sort(edge.begin(), edge.end(), [&](const auto& a, const auto& b) {
      return a[0] < b[0];
    });

    for (size_t i = 0; i < edge.size(); ++i) {
      if (i + 1 < edge.size()) {
        auto j = i + 1;
        std::array< int, 2> lr;
        lr[0] = get_num_tips(edge[i][1], root_label);
        lr[1] = get_num_tips(edge[j][1], root_label);

        if (lr[0] > lr[1]) {
          std::swap(lr[0], lr[1]);
        }
        size_t total_num_lin = lr[0] + lr[1];
        n_.push_back(total_num_lin);
        lr_.push_back(lr);
        i++;
      }
    }

    max_n_ = *std::max_element(n_.cbegin(), n_.cend());
  }


  double calc_i_n_b(int i, int n, double b) const {
    double nom   = std::tgamma(1.f*(i + 1 + b)) *
                   std::tgamma(1.f*(n - i + 1 + b));
    double denom = std::tgamma(1.f*(i + 1)) *
                   std::tgamma(1.f*(n - i + 1));
    return(nom / denom);
  }

  double calc_i_n_b_l(int i, int n, double b) const {
    return lgamma(i + 1 + b) + lgamma(n - i + 1 + b) -
      lgamma(i + 1) - lgamma(n - i + 1);
  }

  std::vector<double> get_sn(double b) const {
    std::vector<double> sn(max_n_ + 1, 0.0);
    std::vector<double> xn(max_n_ + 1, 0.0);

    if (sn.size() < 4) {
      throw std::out_of_range("get_n too small tree");
    }

    xn[2] = 1.0;
    xn[3] = 0.5;

    // exp, not expf: single precision here makes the likelihood jagged
    sn[2] = std::exp(calc_i_n_b_l(1, 2, b));
    sn[3] = std::exp(calc_i_n_b_l(1, 3, b)) + std::exp(calc_i_n_b_l(2, 3, b));

    if (max_n_ >= 3) {
      for (int n = 3; n < max_n_; ++n) {
        auto term1 = n + 2 + 2 * b;
        auto term2 = 2 * (n + b) * xn[n];
        xn[n + 1] = ((n + b) * (n + 1) * xn[n]) / (n * term1 + term2);
        sn[n + 1] =  (1.0 / (n + 1) ) * (term1 + term2 / n) * sn[n];
      }
    }

    return sn;
  }

  double calc_log_prob(int index, double sn, double beta) const {
    double l = lr_[index][0];
    double r = lr_[index][1];
    return lgamma(beta + l + 1) + lgamma(beta + r + 1) -
           lgamma(l + 1) - lgamma(r + 1) - log(sn);
  }

  /// ltable member functions
  // For each unique branching time (youngest first), the numbers of tips
  // (extant and extinct) on both sides of the split, counting only daughters
  // born strictly later. One backward pass in O(n log n): count[r] holds the
  // tips of the lineage in row r plus all its daughters processed so far.
  // Rows sharing a branching time are handled as one group, as before: two
  // rows form a pair (e.g. the crown), one row splits from its parent, and
  // groups of other sizes get {0, 0}.
  void update_lr_matrix_ltable() {
    max_n_ = 0;
    const size_t n = lt_.size();
    auto row_of = [](double id) {
      return static_cast<size_t>(std::abs(static_cast<long long>(id))) - 1;
    };

    // every row is one lineage ending in a tip, extant or extinct, as in
    // the phylo version, where extinct tips are ordinary tips
    std::vector< int > count(n, 1);

    // row indices sorted by branching time, youngest first (stable, so rows
    // with equal times keep their original order)
    std::vector< size_t > order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
      return lt_[x][0] < lt_[y][0];
    });

    size_t g = 0;
    while (g < n) {
      size_t g_end = g;
      while (g_end < n && lt_[order[g_end]][0] == lt_[order[g]][0]) ++g_end;
      const size_t group_size = g_end - g;

      std::array<int, 2> lr = {0, 0};
      if (group_size == 2) {
        lr[0] = count[row_of(lt_[order[g]][2])];
        lr[1] = count[row_of(lt_[order[g + 1]][2])];
      } else if (group_size == 1) {
        lr[0] = count[row_of(lt_[order[g]][2])];
        lr[1] = count[row_of(lt_[order[g]][1])];
      }
      if (lr[0] > lr[1]) std::swap(lr[0], lr[1]);
      const int total_num_lin = lr[0] + lr[1];
      if (total_num_lin > max_n_) max_n_ = total_num_lin;
      n_.push_back(total_num_lin);
      lr_.push_back(lr);

      // only now add this group's lineages to their parents, so that splits
      // at the same time do not count each other
      for (size_t k = g; k < g_end; ++k) {
        const size_t r = order[k];
        if (lt_[r][1] != 0) count[row_of(lt_[r][1])] += count[r];
      }
      g = g_end;
    }
  }
};

// Lower limit of beta. The likelihood is NaN at exactly -2 (lgamma(0)), but
// has a finite limit there, so the optimizer stops just above it.
constexpr double beta_lower_limit = -2.0 + 1e-6;

// Data passed to the nlopt objective. nlopt is C code, so no exception may
// propagate through it: the objective stores any exception here, stops the
// optimizer, and calc_beta() rethrows it once nlopt_optimize() has returned.
struct nlopt_f_data {
  explicit nlopt_f_data(const betastat& b_in) : b(b_in) {}
  const betastat b;
  nlopt_opt opt = nullptr;
  std::exception_ptr error;
};

inline double objective(unsigned int n, const double* x, double*,
                        void* func_data) {
  auto psd = reinterpret_cast<nlopt_f_data*>(func_data);
  try {
    const double ll = psd->b.calc_likelihood(x[0]);
    // e.g. at beta = -2 exactly, lgamma(0) makes the likelihood NaN; a NaN
    // breaks the simplex comparisons, so report it as a very poor value
    return std::isfinite(ll) ? -ll : HUGE_VAL;
  } catch (...) {
    psd->error = std::current_exception();
    nlopt_force_stop(psd->opt);
    return HUGE_VAL;
  }
}

// Owns an nlopt_opt and destroys it on every exit path, including a throw.
class nlopt_handle {
 public:
  explicit nlopt_handle(nlopt_algorithm algo) : opt_(nlopt_create(algo, 1)) {
    if (!opt_) throw std::runtime_error("could not create nlopt optimizer");
  }
  ~nlopt_handle() { nlopt_destroy(opt_); }
  nlopt_handle(const nlopt_handle&) = delete;
  nlopt_handle& operator=(const nlopt_handle&) = delete;
  nlopt_opt get() const { return opt_; }

 private:
  nlopt_opt opt_;
};

template< class T>
double calc_beta(const T& edge,
                 double lower_lim,
                 double upper_lim,
                 std::string algorithm,
                 double abs_tol,
                 double rel_tol) {
  nlopt_algorithm algo;
  const double init_val = -1.9;
  if (algorithm == "subplex") {
    algo = NLOPT_LN_SBPLX;
  } else if (algorithm == "simplex") {
    algo = NLOPT_LN_NELDERMEAD;
  } else {
    throw std::invalid_argument("no algorithm chosen");
  }

  betastat beta_calc(edge);
  nlopt_f_data optim_data(beta_calc);

  nlopt_handle opt(algo);
  optim_data.opt = opt.get();

  double llim[1] = {lower_lim};
  double ulim[1] = {upper_lim};
  nlopt_set_lower_bounds(opt.get(), llim);
  nlopt_set_upper_bounds(opt.get(), ulim);
  nlopt_set_min_objective(opt.get(), objective, &optim_data);
  nlopt_set_xtol_rel(opt.get(), rel_tol);
  nlopt_set_ftol_abs(opt.get(), abs_tol);

  std::vector<double> x = {init_val};
  double minf;
  auto nloptresult = nlopt_optimize(opt.get(), x.data(), &minf);

  // an exception thrown inside the objective: rethrow it now that we are
  // back in C++ (opt is destroyed by nlopt_handle during unwinding)
  if (optim_data.error) std::rethrow_exception(optim_data.error);

  if (nloptresult < 0) {
    Rcpp::warning("beta: optimization failed (nlopt code %d)",
                  static_cast<int>(nloptresult));
  }

  return x[0];  // beta
}
