#ifndef UWOT_BENCH_BATCH_FIXED_H
#define UWOT_BENCH_BATCH_FIXED_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <vector>

#include "uwot/gradient.h"

namespace uwot {

// Symmetric batch UMAP, specialized for a fixed embedding dimension.
template <std::size_t Dim, typename Worker>
void accumulate_batch_fixed(Worker &worker, std::size_t begin,
                            std::size_t end) {
  const auto &coords = worker.update.head_embedding;
  const auto &gradient = worker.gradient;
  auto &sampler = worker.sampler;
  std::vector<float> position(Dim), displacement(Dim);
  for (auto source = begin; source < end; ++source) {
    const auto dj = Dim * source;
    std::copy_n(coords.data() + dj, Dim, position.begin());
    std::array<float, Dim> sums{};
    auto accumulate = [&](std::size_t target, bool attractive) {
      const auto dk = Dim * target;
      // Runtime width preserves the generic reduction's rounding on this build.
      const float d2 =
          d2diff(position, 0, coords, dk, worker.ndim,
                 std::numeric_limits<float>::epsilon(), displacement);
      const float coeff = attractive ? gradient.grad_attr(d2, dj, dk)
                                     : gradient.grad_rep(d2, dj, dk);
      for (std::size_t d = 0; d < Dim; ++d) {
        const float value = gradient.clamp_grad(coeff * displacement[d]);
        if (attractive) {
          sums[d] += 2.0 * value;
        } else {
          sums[d] += value;
        }
      }
    };

    auto prng = worker.rng_factory.create(source);
    for (auto edge = worker.positive_ptr[source];
         edge < worker.positive_ptr[source + 1]; ++edge) {
      if (!sampler.is_sample_edge(edge)) {
        continue;
      }
      accumulate(worker.positive_tail[edge], true);
      const auto n_neg = sampler.get_num_neg_samples(edge);
      for (std::size_t i = 0; i < n_neg; ++i) {
        const auto target = prng(worker.n_tail_vertices, edge, sampler.epoch);
        if (target != source) {
          accumulate(target, false);
        }
      }
      sampler.next_sample(edge, n_neg);
    }
    std::copy(sums.begin(), sums.end(), worker.update.gradient.data() + dj);
  }
}

} // namespace uwot
#endif
