// BSD 2-Clause License
//
// Copyright 2020 James Melville
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// 1. Redistributions of source code must retain the above copyright notice,
//    this list of conditions and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above copyright notice,
//    this list of conditions and the following disclaimer in the documentation
//    and/or other materials provided with the distribution.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.

#ifndef UWOT_PERPLEXITY_H
#define UWOT_PERPLEXITY_H

#include "bandwidth.h"

#include <atomic>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace uwot {

namespace calibration {

// Use negative entropy so the objective increases with beta. For u = beta*d2,
// the derivative with respect to log(beta) is the weighted variance of u.
struct GaussianRow {
  const std::vector<double> &d2;
  std::size_t first;
  double minimum, maximum;

  double start() const { return 3.0 / d2.back(); }

  double value(double beta, double *variance = nullptr) const {
    double z = static_cast<double>(first);
    double sum = 0.0, second = 0.0;
    for (auto k = first; k < d2.size(); ++k) {
      const double u = beta * d2[k];
      const double w = std::exp(-u);
      z += w;
      sum += d2[k] * w;
      if (variance && w > 0) {
        second += (w * u) * u;
      }
    }
    const double mean = beta * sum / z;
    if (variance) {
      *variance = second / z - mean * mean;
    }
    return -(std::log(z) + mean);
  }

  static double propose(double beta, double diff, double variance) {
    return beta * (1 - diff / variance);
  }

  static double radius(double beta, double tol, double variance) {
    return beta * (3 * tol / variance);
  }
};

} // namespace calibration

inline auto find_beta(const std::vector<double> &d2, double target, double tol,
                      std::size_t n_iter, std::size_t &n_window_search_fails,
                      bool direct = false) -> double {
  // The sorted, shifted distances start with one zero per tied minimum.
  // These neighbors always have weight one, so H >= log(number of ties).
  std::size_t first_positive = 0;
  while (first_positive < d2.size() && d2[first_positive] == 0.0) {
    ++first_positive;
  }
  const double min_entropy =
      first_positive > 1 ? std::log(static_cast<double>(first_positive)) : 0.0;
  if (first_positive == d2.size()) {
    if (n_iter == 0 || std::abs(min_entropy - target) >= tol) {
      ++n_window_search_fails;
    }
    return 1.0;
  }

  const calibration::GaussianRow row{d2, first_positive,
                                     -std::log(static_cast<double>(d2.size())),
                                     -min_entropy};
  return calibration::solve(row, -target, tol, n_iter, n_window_search_fails,
                            direct);
}

inline void perplexity_search(std::size_t i, const std::vector<double> &nn_dist,
                              std::size_t n_neighbors, double target,
                              double tol, std::size_t n_iter,
                              std::vector<double> &d2,
                              std::vector<double> &nn_weights, bool save_sigmas,
                              std::vector<double> &sigmas,
                              std::size_t &n_window_search_fails,
                              bool direct = false) {
  auto i_begin = n_neighbors * i;

  // Skip self and shift squared distances by the nearest squared distance.
  // Factoring keeps every tied minimum exactly zero even with fused arithmetic.
  const double nearest = nn_dist[i_begin + 1];
  for (std::size_t k = 1; k < n_neighbors; k++) {
    const double d = nn_dist[i_begin + k];
    d2[k - 1] = (d - nearest) * (d + nearest);
  }
  if (!std::isfinite(d2.back())) {
    throw std::overflow_error("Distances too large for Gaussian calibration");
  }

  double beta =
      find_beta(d2, target, tol, n_iter, n_window_search_fails, direct);

  double Z = 0.0;
  for (std::size_t k = 0; k < n_neighbors - 1; k++) {
    double W = std::exp(-d2[k] * beta);
    Z += W;
    // no longer need d2 at this point, store final W there
    d2[k] = W;
  }
  for (std::size_t k = 1; k < n_neighbors; k++) {
    nn_weights[i_begin + k] = d2[k - 1] / Z;
  }

  if (save_sigmas) {
    sigmas[i] = 1 / sqrt(beta);
  }
}

inline void perplexity_search(
    std::size_t begin, std::size_t end, const std::vector<double> &nn_dist,
    std::size_t n_neighbors, double target, double tol, std::size_t n_iter,
    std::vector<double> &res, bool save_sigmas, std::vector<double> &sigmas,
    std::atomic_size_t &n_search_fails, bool direct = false) {
  // number of calibration failures in this window
  std::size_t n_window_search_fails = 0;
  std::vector<double> d2(n_neighbors - 1, 0.0);

  for (std::size_t i = begin; i < end; i++) {
    perplexity_search(i, nn_dist, n_neighbors, target, tol, n_iter, d2, res,
                      save_sigmas, sigmas, n_window_search_fails, direct);
  }

  // Update global count of failures
  n_search_fails += n_window_search_fails;
}

} // namespace uwot

#endif // UWOT_PERPLEXITY_H
