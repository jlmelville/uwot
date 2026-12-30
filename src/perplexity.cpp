//  UWOT -- An R package for dimensionality reduction using UMAP
//
//  Copyright (C) 2018 James Melville
//
//  This file is part of UWOT
//
//  UWOT is free software: you can redistribute it and/or modify
//  it under the terms of the GNU General Public License as published by
//  the Free Software Foundation, either version 3 of the License, or
//  (at your option) any later version.
//
//  UWOT is distributed in the hope that it will be useful,
//  but WITHOUT ANY WARRANTY; without even the implied warranty of
//  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//  GNU General Public License for more details.
//
//  You should have received a copy of the GNU General Public License
//  along with UWOT.  If not, see <http://www.gnu.org/licenses/>.

#include <cmath>
#include <vector>

#include <Rcpp.h>

#include "pforr.h"
#include "uwot/perplexity.h"

using namespace Rcpp;

namespace {

// The soft correlation dimension (Lee et al., 2015) is twice the variance
// of log probability under the conditional distribution. A weighted online
// update avoids subtracting nearly equal moments for almost uniform rows.
double intrinsic_dimension(const double *prob, std::size_t n) {
  double mass = 0.0, mean = 0.0, sum_sq = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    const double p = prob[k];
    if (p > 0.0) {
      const double delta = std::log(p) - mean;
      const double fraction = p / (mass + p);
      sum_sq += mass * fraction * delta * delta;
      mean += fraction * delta;
      mass += p;
    }
  }
  return 2.0 * sum_sq / mass;
}

} // namespace

// [[Rcpp::export]]
List calc_row_probabilities_parallel(NumericVector nn_dist,
                                     std::size_t n_vertices, double perplexity,
                                     std::size_t n_iter = 200,
                                     double tol = 1e-5, bool ret_sigma = false,
                                     std::size_t n_threads = 0,
                                     std::size_t grain_size = 1,
                                     bool direct = false) {
  if (n_vertices == 0 || nn_dist.size() % n_vertices != 0 ||
      nn_dist.size() / n_vertices < 2) {
    stop("Expected at least two neighbor distances per training observation");
  }
  std::size_t n_neighbors = nn_dist.size() / n_vertices;
  auto nn_distv = as<std::vector<double>>(nn_dist);

  double target = std::log(perplexity);
  std::atomic_size_t n_search_fails{0};
  std::vector<double> nn_weights(n_vertices * n_neighbors);
  std::vector<double> sigmas(ret_sigma ? n_vertices : 0);
  std::vector<double> dimensions(ret_sigma ? n_vertices : 0);

  auto worker = [&](std::size_t begin, std::size_t end) {
    uwot::perplexity_search(begin, end, nn_distv, n_neighbors, target, tol,
                            n_iter, nn_weights, ret_sigma, sigmas,
                            n_search_fails, direct);
    if (ret_sigma) {
      for (auto i = begin; i < end; ++i) {
        dimensions[i] = intrinsic_dimension(nn_weights.data() + i * n_neighbors,
                                            n_neighbors);
      }
    }
  };

  pforr::parallel_for(0, n_vertices, worker, n_threads, grain_size);

  const NumericMatrix weights(n_neighbors, n_vertices, nn_weights.begin());
  const auto failures = n_search_fails.load();
  if (ret_sigma) {
    return List::create(_("matrix") = weights, _("n_failures") = failures,
                        _("sigma") = sigmas, _("dint") = dimensions);
  }
  return List::create(_("matrix") = weights, _("n_failures") = failures);
}
