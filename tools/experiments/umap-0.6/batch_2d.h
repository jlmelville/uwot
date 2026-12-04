#ifndef UWOT_BENCH_BATCH_2D_H
#define UWOT_BENCH_BATCH_2D_H

#include <algorithm>
#include <cstddef>
#include <limits>

namespace uwot {

// Symmetric batch UMAP. Each source owns its gradient until the epoch ends.
template <typename Worker>
void accumulate_batch_2d(Worker &worker, std::size_t begin, std::size_t end) {
  const auto &coords = worker.update.head_embedding;
  const auto &gradient = worker.gradient;
  auto &sampler = worker.sampler;
  for (auto source = begin; source < end; ++source) {
    const auto dj = 2 * source;
    const float x = coords[dj], y = coords[dj + 1];
    float gx = 0, gy = 0;
    auto accumulate = [&](std::size_t target, bool attractive) {
      const auto dk = 2 * target;
      const float dx = x - coords[dk], dy = y - coords[dk + 1];
      float d2 = 0;
      d2 += dx * dx;
      d2 += dy * dy;
      d2 = std::max(std::numeric_limits<float>::epsilon(), d2);
      if (attractive) {
        const float coeff = gradient.grad_attr(d2, dj, dk);
        gx += 2.0 * gradient.clamp_grad(coeff * dx);
        gy += 2.0 * gradient.clamp_grad(coeff * dy);
      } else {
        const float coeff = gradient.grad_rep(d2, dj, dk);
        gx += gradient.clamp_grad(coeff * dx);
        gy += gradient.clamp_grad(coeff * dy);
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
    worker.update.gradient[dj] = gx;
    worker.update.gradient[dj + 1] = gy;
  }
}

} // namespace uwot
#endif
