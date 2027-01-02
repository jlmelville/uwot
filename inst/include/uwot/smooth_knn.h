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

#ifndef UWOT_SMOOTH_KNN_H
#define UWOT_SMOOTH_KNN_H

#include "bandwidth.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

#include "pforr.h"

namespace uwot {

// Start the running mean with any implicit zero distances already counted.
inline auto mean_average(const std::vector<double> &v, std::size_t begin,
                         std::size_t end, std::size_t count = 0) -> double {
  long double mean = 0.0;
  for (auto i = begin; i < end; ++i) {
    ++count;
    mean += (v[i] - mean) / count;
  }
  return static_cast<double>(mean);
}

inline auto mean_average(const std::vector<double> &v,
                         std::size_t implicit_zeros = 0) -> double {
  return mean_average(v, 0, v.size(), implicit_zeros);
}

// nn_dist is sorted non-decreasing nearest neighbor distances
// nzero_begin points to the index of the first non-zero distance
// nzero_end points to one past the index of the last non-zero distance
// (n_neighbors + 1)
inline auto find_rho(const std::vector<double> &nn_dist,
                     std::size_t nzero_begin, std::size_t nzero_end,
                     double local_connectivity, double tol) -> double {
  double rho = 0.0;
  auto nnzero = nzero_end - nzero_begin;
  if (nnzero >= local_connectivity) {
    auto index = static_cast<int>(std::floor(local_connectivity));
    double interpolation = local_connectivity - index;
    if (index > 0) {
      rho = nn_dist[nzero_begin + index - 1];
      if (interpolation >= tol) {
        // rho = (1 - interp) * rho + interp * d_{i+1}
        rho += interpolation * (nn_dist[nzero_begin + index] - rho);
      }
    } else if (nnzero > 0) {
      // typical code-path: rho is the smallest non-zero distance
      rho = interpolation * nn_dist[nzero_begin];
    }
  } else if (nnzero > 0) {
    // not enough non-zero distances, return the largest non-zero distance
    rho = nn_dist[nzero_end - 1];
  }

  return rho;
}

namespace calibration {

struct SmoothKnnRow {
  const std::vector<double> &dist;
  std::size_t first, end;
  double rho, minimum, maximum;

  double start() const { return dist[end - 1] - rho; }

  // The derivative with respect to 1/sigma is minus the first moment.
  double value(double sigma, double *moment = nullptr) const {
    double sum = minimum;
    double weighted = 0.0;
    for (auto j = first; j < end; ++j) {
      const double offset = dist[j] - rho;
      const double w = std::exp(-offset / sigma);
      sum += w;
      if (moment) {
        weighted += offset * w;
      }
    }
    if (moment) {
      *moment = weighted;
    }
    return sum;
  }

  static double propose(double sigma, double diff, double moment) {
    const double inverse = 1 / sigma + diff / moment;
    return inverse > 0 ? 1 / inverse : 0.0;
  }

  static double radius(double sigma, double tol, double moment) {
    return sigma * (3 * tol / (moment / sigma));
  }
};

} // namespace calibration

// Find the normalization factor for the smoothed distances
inline auto find_sigma(const std::vector<double> &nn_dist, std::size_t i_begin,
                       std::size_t i_end, double target, double rho, double tol,
                       std::size_t n_iter, std::size_t &n_window_search_fails,
                       bool direct = false) -> double {
  // The sorted prefix at or below rho contributes one per neighbor at
  // every bandwidth. Only the remaining weights can change.
  auto first_active = i_begin;
  while (first_active < i_end && nn_dist[first_active] <= rho) {
    ++first_active;
  }
  const double min_sum = static_cast<double>(first_active - i_begin);
  const double max_sum = static_cast<double>(i_end - i_begin);
  if (first_active == i_end) {
    if (n_iter == 0 || std::abs(min_sum - target) >= tol) {
      ++n_window_search_fails;
    }
    return 1.0;
  }

  const calibration::SmoothKnnRow row{nn_dist, first_active, i_end,
                                      rho,     min_sum,      max_sum};
  return calibration::solve(row, target, tol, n_iter, n_window_search_fails,
                            direct);
}

// NB nn_dist must be in sorted non-decreasing order
inline void smooth_knn(std::size_t i, const std::vector<double> &nn_dist,
                       const std::vector<std::size_t> &nn_ptr, bool skip_first,
                       const std::vector<double> &target,
                       double local_connectivity, double tol,
                       std::size_t n_iter, double min_k_dist_scale,
                       double mean_distances, bool save_sigmas,
                       std::vector<double> &nn_weights,
                       std::vector<double> &sigmas, std::vector<double> &rhos,
                       std::size_t &n_window_search_fails,
                       bool direct = false) {

  // i_begin points to start of ith distances
  // i_end points to one past end of ith distances
  std::size_t i_begin;
  std::size_t i_end;
  // Space optimization for kNN (typical case): store the number of neighbors
  // as the only entry in nn_ptr
  if (nn_ptr.size() == 1) {
    const auto n_neighbors = nn_ptr[0];
    i_begin = n_neighbors * i;
    i_end = i_begin + n_neighbors;
  } else {
    i_begin = nn_ptr[i];
    i_end = nn_ptr[i + 1];
  }

  // nzero_begin points to start of ith non-zero distances
  auto nzero_begin = i_end;
  for (auto j = i_begin; j < i_end; j++) {
    if (nn_dist[j] > 0.0) {
      nzero_begin = j;
      break;
    }
  }

  auto rho = find_rho(nn_dist, nzero_begin, i_end, local_connectivity, tol);
  double targeti = target.size() == 1 ? target[0] : target[i];
  // Only sparse training graphs omit the leading self distance. Include
  // that zero in the bandwidth floor while fitting all stored distances.
  auto sigma =
      find_sigma(nn_dist, i_begin + (skip_first ? 1 : 0), i_end, targeti, rho,
                 tol, n_iter, n_window_search_fails, direct);
  // safeguard sigma
  if (rho > 0.0) {
    const auto row_mean =
        mean_average(nn_dist, i_begin, i_end, skip_first ? 0 : 1);
    sigma = (std::max)(min_k_dist_scale * row_mean, sigma);
  } else {
    sigma = (std::max)(min_k_dist_scale * mean_distances, sigma);
  }

  // create the final membership strengths
  for (auto j = i_begin; j < i_end; j++) {
    auto rj = nn_dist[j] - rho;
    nn_weights[j] = rj <= 0.0 ? 1.0 : std::exp(-rj / sigma);
  }

  if (save_sigmas) {
    sigmas[i] = sigma;
    rhos[i] = rho;
  }
}

inline void smooth_knn(
    std::size_t begin, std::size_t end, const std::vector<double> &nn_dist,
    const std::vector<std::size_t> &nn_ptr, bool skip_first,
    const std::vector<double> &target, double local_connectivity, double tol,
    std::size_t n_iter, double min_k_dist_scale, double mean_distances,
    bool save_sigmas, std::vector<double> &nn_weights,
    std::vector<double> &sigmas, std::vector<double> &rhos,
    std::atomic_size_t &n_search_fails, bool direct = false) {
  // number of calibration failures in this window
  std::size_t n_window_search_fails = 0;

  for (std::size_t i = begin; i < end; i++) {
    smooth_knn(i, nn_dist, nn_ptr, skip_first, target, local_connectivity, tol,
               n_iter, min_k_dist_scale, mean_distances, save_sigmas,
               nn_weights, sigmas, rhos, n_window_search_fails, direct);
  }

  // Update global count of failures
  n_search_fails += n_window_search_fails;
}

inline auto reset_local_metric(const std::vector<double> &probabilities,
                               std::size_t i_begin, std::size_t i_end,
                               double target, double tol, std::size_t n_iter,
                               std::size_t &n_window_search_fails) -> double {

  constexpr auto double_max = (std::numeric_limits<double>::max)();
  double lo = 0.0;
  double hi = double_max;
  double mid = 1.0;
  double mid_best = mid;
  double adiff_min = double_max;

  bool converged = false;
  for (std::size_t iter = 0; iter < n_iter; iter++) {
    double psum = 0.0;
    for (auto j = i_begin; j < i_end; j++) {
      psum += std::pow(probabilities[j], mid);
    }

    double adiff = std::abs(psum - target);
    if (adiff < tol) {
      converged = true;
      break;
    }

    if (adiff < adiff_min) {
      adiff_min = adiff;
      mid_best = mid;
    }

    if (psum < target) {
      hi = mid;
      mid = 0.5 * (lo + hi);
    } else {
      lo = mid;
      if (hi == double_max) {
        mid *= 2;
      } else {
        mid = 0.5 * (lo + hi);
      }
    }
  }
  if (!converged) {
    ++n_window_search_fails;
    mid = mid_best;
  }
  return mid;
}

inline void reset_local_metric(std::vector<double> &probabilities,
                               const std::vector<std::size_t> &prob_ptr,
                               std::size_t i, double target, double tol,
                               std::size_t n_iter,
                               std::size_t &n_window_search_fails) {

  auto i_begin = prob_ptr[i];
  auto i_end = prob_ptr[i + 1];

  auto mid = reset_local_metric(probabilities, i_begin, i_end, target, tol,
                                n_iter, n_window_search_fails);

  // create the final membership strengths
  for (auto j = i_begin; j < i_end; j++) {
    probabilities[j] = std::pow(probabilities[j], mid);
  }
}

inline void reset_local_metric(std::size_t begin, std::size_t end,
                               std::vector<double> &probabilities,
                               const std::vector<std::size_t> &prob_ptr,
                               double target, double tol, std::size_t n_iter,
                               std::atomic_size_t &n_search_fails) {
  std::size_t n_window_search_fails = 0;
  for (auto i = begin; i < end; i++) {
    reset_local_metric(probabilities, prob_ptr, i, target, tol, n_iter,
                       n_window_search_fails);
  }
  n_search_fails += n_window_search_fails;
}

} // namespace uwot

#endif // UWOT_SMOOTH_KNN_H
