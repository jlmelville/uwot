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

#ifndef UWOT_EPOCH_H
#define UWOT_EPOCH_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "sampler.h"
#include "update.h"

namespace uwot {
template <typename Worker, typename Progress, typename Parallel>
void optimize_layout(Worker &worker, Progress &progress, unsigned int n_epochs,
                     Parallel &parallel) {
  for (auto n = 0U; n < n_epochs; n++) {
    run_epoch(worker, n, n_epochs, parallel);

    if (progress.is_aborted()) {
      break;
    }
    progress.report();
  }
}

template <typename Worker, typename Parallel>
void run_epoch(Worker &worker, std::size_t epoch, std::size_t n_epochs,
               Parallel &parallel) {
  worker.epoch_begin(epoch, n_epochs);
  parallel.pfor(worker.n_items, worker);
  worker.epoch_end(epoch, n_epochs, parallel);
}

// Keep the original edge numbers for both the sampler and deterministic RNG.
// Stable grouping also preserves each query's serial order of updates.
struct QueryEdges {
  std::vector<unsigned int> ptr;
  std::vector<unsigned int> order;

  static std::size_t count(std::size_t coordinates, std::size_t ndim) {
    if (ndim == 0 || coordinates % ndim != 0) {
      throw std::invalid_argument("Invalid query embedding dimensions");
    }
    return coordinates / ndim;
  }

  QueryEdges(const std::vector<unsigned int> &head, std::size_t n_queries)
      : ptr(n_queries + 1) {
    if (head.size() > (std::numeric_limits<unsigned int>::max)()) {
      throw std::length_error("Too many edges for query indexing");
    }
    for (auto query : head) {
      if (query >= n_queries) {
        throw std::out_of_range("Edge refers to an unknown query");
      }
      ++ptr[query];
    }
    std::partial_sum(ptr.begin(), ptr.end(), ptr.begin());
    order.resize(head.size());
    // Fill backwards, turning end offsets into start offsets in place.
    for (auto i = head.size(); i > 0; --i) {
      order[--ptr[head[i - 1]]] = static_cast<unsigned int>(i - 1);
    }
  }
};

template <typename Gradient, typename Update, typename RngFactory,
          bool ByQuery = false>
struct EdgeWorker {
  const Gradient &gradient;
  Update &update;
  const std::vector<unsigned int> &positive_head;
  const std::vector<unsigned int> &positive_tail;
  uwot::Sampler sampler;
  std::size_t ndim;
  std::size_t n_tail_vertices;
  std::size_t n_items;
  std::size_t n_threads;
  RngFactory rng_factory;
  std::optional<QueryEdges> queries;

  EdgeWorker(const Gradient &gradient, Update &update,
             const std::vector<unsigned int> &positive_head,
             const std::vector<unsigned int> &positive_tail,
             uwot::Sampler &&sampler, std::size_t ndim,
             std::size_t n_tail_vertices, std::size_t n_threads)
      : gradient(gradient), update(update), positive_head(positive_head),
        positive_tail(positive_tail), sampler(std::move(sampler)), ndim(ndim),
        n_tail_vertices(n_tail_vertices),
        n_items(ByQuery ? QueryEdges::count(update.head_embedding.size(), ndim)
                        : positive_head.size()),
        n_threads(std::max(n_threads, std::size_t{1})),
        rng_factory(ByQuery ? n_items : this->n_threads) {
    if constexpr (ByQuery) {
      static_assert(std::is_same_v<Update, InPlaceUpdate<false>>,
                    "Query ownership requires a fixed reference");
      if (&update.head_embedding == &update.tail_embedding) {
        throw std::invalid_argument(
            "Query and reference coordinates must be separate");
      }
      queries.emplace(positive_head, n_items);
    } else if constexpr (std::is_same_v<Update, InPlaceUpdate<true>> ||
                         std::is_same_v<Update, InPlaceUpdate<false>>) {
      if (n_threads > 1) {
        throw std::invalid_argument("Parallel in-place updates require atomic "
                                    "coordinates or query ownership");
      }
    }
  }

  void epoch_begin(std::size_t epoch, std::size_t n_epochs) {
    rng_factory.reseed();
    sampler.epoch = epoch;
    update.epoch_begin(epoch, n_epochs);
  }

  template <typename Parallel>
  void epoch_end(std::size_t epoch, std::size_t n_epochs, Parallel &parallel) {
    update.epoch_end(epoch, n_epochs, parallel);
  }

  // A window can be resumed between interrupt checks without reseeding its RNG.
  auto make_window(std::size_t end, std::size_t thread_id) {
    auto visit = [this, thread_id, disp = std::vector<float>(ndim)](
                     std::size_t edge, auto &prng) mutable {
      process_edge(update, gradient, sampler, prng, positive_head,
                   positive_tail, ndim, n_tail_vertices, edge, thread_id, disp);
    };
    if constexpr (ByQuery) {
      return [this, visit = std::move(visit)](std::size_t first,
                                              std::size_t last) mutable {
        for (auto query = first; query < last; ++query) {
          auto prng = rng_factory.create(query);
          for (auto i = queries->ptr[query]; i < queries->ptr[query + 1]; ++i) {
            visit(queries->order[i], prng);
          }
        }
      };
    } else {
      return [visit = std::move(visit), prng = rng_factory.create(end)](
                 std::size_t first, std::size_t last) mutable {
        for (auto edge = first; edge < last; ++edge) {
          visit(edge, prng);
        }
      };
    }
  }

  void operator()(std::size_t begin, std::size_t end, std::size_t thread_id) {
    make_window(end, thread_id)(begin, end);
  }
};

template <typename Gradient, typename Update, typename RngFactory>
struct NodeWorker {
  const Gradient &gradient;
  Update &update;
  const std::vector<unsigned int> &positive_head;
  const std::vector<unsigned int> &positive_tail;
  const std::vector<unsigned int> &positive_ptr;
  uwot::Sampler sampler;
  std::size_t ndim;
  std::size_t n_tail_vertices;
  std::size_t n_items;
  RngFactory rng_factory;

  NodeWorker(const Gradient &gradient, Update &update,
             const std::vector<unsigned int> &positive_head,
             const std::vector<unsigned int> &positive_tail,
             const std::vector<unsigned int> &positive_ptr,
             uwot::Sampler &&sampler, std::size_t ndim,
             std::size_t n_tail_vertices)
      : gradient(gradient), update(update), positive_head(positive_head),
        positive_tail(positive_tail), positive_ptr(positive_ptr),
        sampler(std::move(sampler)), ndim(ndim),
        n_tail_vertices(n_tail_vertices), n_items(positive_ptr.size() - 1),
        rng_factory(n_items) {}

  void epoch_begin(std::size_t epoch, std::size_t n_epochs) {
    rng_factory.reseed();
    sampler.epoch = epoch;
    update.epoch_begin(epoch, n_epochs);
  }

  template <typename Parallel>
  void epoch_end(std::size_t epoch, std::size_t n_epochs, Parallel &parallel) {
    update.epoch_end(epoch, n_epochs, parallel);
  }

  auto make_window(std::size_t, std::size_t thread_id) {
    return [this, thread_id](std::size_t begin, std::size_t end) {
      (*this)(begin, end, thread_id);
    };
  }

  void operator()(std::size_t begin, std::size_t end, std::size_t) {
    if (ndim == 2) {
      accumulate_sources<2>(begin, end);
    } else if (ndim == 3) {
      accumulate_sources<3>(begin, end);
    } else if (ndim == 10) {
      accumulate_sources<10>(begin, end);
    } else {
      accumulate_sources<0>(begin, end);
    }
  }

private:
  template <std::size_t Dim>
  void accumulate_sources(std::size_t begin, std::size_t end) {
    const auto &head = update.head_embedding;
    const auto &tail = update.tail_embedding;
    const bool shared = &head == &tail;
    const auto width = Dim ? Dim : ndim;
    using Buffer = std::conditional_t<Dim == 0, std::vector<float>,
                                      std::array<float, Dim>>;
    Buffer sums;
    if constexpr (Dim == 0) {
      sums.resize(width);
    }
    using Displacement =
        std::conditional_t<Dim == 2, std::array<float, 2>, std::vector<float>>;
    Displacement disp;
    if constexpr (Dim != 2) {
      disp.resize(width);
    }
    for (auto source = begin; source < end; ++source) {
      const auto dj = source * width;
      std::array<float, 2> position;
      if constexpr (Dim == 2) {
        std::copy_n(head.data() + dj, 2, position.begin());
      }
      std::fill(sums.begin(), sums.end(), 0.0f);

      auto accumulate = [&](std::size_t target, bool attractive) {
        const auto dk = target * width;
        float d2 = 0;
        if constexpr (Dim == 2) {
          for (std::size_t d = 0; d < 2; ++d) {
            disp[d] = position[d] - tail[dk + d];
            d2 += disp[d] * disp[d];
          }
          d2 = (std::max)(std::numeric_limits<float>::epsilon(), d2);
        } else {
          // Keep the runtime-width reduction and operand layout used by the
          // edge worker, including its floating-point rounding.
          d2 = d2diff(head, dj, tail, dk, ndim,
                      std::numeric_limits<float>::epsilon(), disp);
        }
        const float coeff = attractive ? gradient.grad_attr(d2, dj, dk)
                                       : gradient.grad_rep(d2, dj, dk);
        for (std::size_t d = 0; d < width; ++d) {
          const float value = gradient.clamp_grad(coeff * disp[d]);
          if (Update::move_tail && attractive) {
            sums[d] += 2.0 * value;
          } else {
            sums[d] += value;
          }
        }
      };

      auto prng = rng_factory.create(source);
      for (auto edge = positive_ptr[source]; edge < positive_ptr[source + 1];
           ++edge) {
        if (!sampler.is_sample_edge(edge)) {
          continue;
        }
        accumulate(positive_tail[edge], true);
        const auto n_neg = sampler.get_num_neg_samples(edge);
        for (std::size_t i = 0; i < n_neg; ++i) {
          const auto target = prng(n_tail_vertices, edge, sampler.epoch);
          if (target != source || !shared) {
            accumulate(target, false);
          }
        }
        sampler.next_sample(edge, n_neg);
      }
      // The embedding is fixed throughout the epoch. Only this source writes
      // its gradient, including a zero gradient when it had no sampled edges.
      std::copy(sums.begin(), sums.end(), update.gradient.data() + dj);
    }
  }
};
} // namespace uwot

#endif // UWOT_EPOCH_H
