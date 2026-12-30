// Compare source-local accumulation with the original edge-by-edge update.
#include "rng.h"
#include "rparallel.h"
#include "uwot/lookup.h"

#include <cstring>

// [[Rcpp::depends(dqrng)]]
// [[Rcpp::plugins(cpp17)]]

// The epoch comparison shares an RNG between both paths. Check first draws
// separately, since projection and batch fitting restart one stream per row.
// [[Rcpp::export]]
void check_tau_seeds() {
  constexpr std::size_t draws = 8192;
  batch_tau_factory batch(draws);
  batch.reseed();
  tau_factory windows(2);
  for (std::size_t n : {127, 128, 250}) {
    std::vector<bool> per_row(n), fixed_end(n);
    for (std::size_t i = 0; i < draws; ++i) {
      per_row[batch.create(i)(n, 0, 0)] = true;
      windows.reseed();
      fixed_end[windows.create(384)(n, 0, 0)] = true;
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (!per_row[i] || !fixed_end[i]) {
        Rcpp::stop("Tausworthe first draws missed a target at size %d",
                   static_cast<int>(n));
      }
    }
  }
  if (windows.create(4)() == windows.create(8)()) {
    Rcpp::stop("Short edge ranges started with the same Tausworthe draw");
  }
  // Random fixtures rarely hit seeds that vanish under the component masks.
  uwot::tau_prng low(1, 7, 15);
  low();
  if (!low.state0 || !low.state1 || !low.state2) {
    Rcpp::stop("A Tausworthe component was stuck at zero");
  }
}

template <bool MoveTail, typename Factory, typename Gradient>
void compare_epochs(const Gradient &gradient, const std::vector<float> &start,
                    std::size_t ndim, std::size_t threads) {
  const auto n = start.size() / ndim;
  std::vector<unsigned int> head, tail, ptr{0};
  std::vector<float> intervals;
  for (std::size_t i = 0; i < n; ++i) {
    // Vary the degree and leave some sources isolated.
    for (std::size_t j = 1; j <= i % 7; ++j) {
      head.push_back(i);
      tail.push_back((i + j) % n);
      intervals.push_back(1.0f + 0.25f * j);
    }
    ptr.push_back(head.size());
  }

  auto coords = start, reference_coords = start;
  // For projection the reference coordinates live in a separate, fixed array.
  const std::vector<float> fixed(start.rbegin(), start.rend());
  auto tail_coords = fixed;
  auto make_update = [&](std::vector<float> &x) {
    return uwot::BatchUpdate<MoveTail>(
        x, MoveTail ? x : tail_coords,
        std::make_unique<uwot::Adam>(1, 0.5f, 0.9f, 1e-7f, x.size()),
        std::make_unique<uwot::DoNothingCallback>());
  };
  auto update = make_update(coords);
  auto reference = make_update(reference_coords);
  uwot::Sampler reference_sampler(intervals, 5);
  uwot::NodeWorker<Gradient, decltype(update), Factory> worker(
      gradient, update, head, tail, ptr, uwot::Sampler(intervals, 5), ndim, n);
  RParallel parallel(threads, 1);
  constexpr std::size_t epochs = 15;
  for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
    worker.epoch_begin(epoch, epochs);
    reference.epoch_begin(epoch, epochs);
    reference_sampler.epoch = epoch;
    auto old_loop = [&](std::size_t begin, std::size_t end, std::size_t id) {
      std::vector<float> disp(ndim);
      for (auto source = begin; source < end; ++source) {
        auto rng = worker.rng_factory.create(source);
        for (auto edge = ptr[source]; edge < ptr[source + 1]; ++edge) {
          uwot::process_edge(reference, gradient, reference_sampler, rng, head,
                             tail, ndim, n, edge, id, disp);
        }
      }
    };
    parallel.pfor(n, old_loop);
    parallel.pfor(n, worker);
    if (std::memcmp(reference.gradient.data(), update.gradient.data(),
                    coords.size() * sizeof(float)) != 0) {
      Rcpp::stop("Gradients differ at epoch %d", static_cast<int>(epoch + 1));
    }
    reference.epoch_end(epoch, epochs, parallel);
    worker.epoch_end(epoch, epochs, parallel);
    if (!MoveTail && tail_coords != fixed) {
      Rcpp::stop("Reference coordinates changed at epoch %d",
                 static_cast<int>(epoch + 1));
    }
    if (std::memcmp(reference_coords.data(), coords.data(),
                    coords.size() * sizeof(float)) != 0) {
      Rcpp::stop("Coordinates differ at epoch %d", static_cast<int>(epoch + 1));
    }
  }
}

template <bool MoveTail, typename Gradient>
void compare_rngs(const Gradient &gradient, const std::vector<float> &start,
                  std::size_t ndim, std::size_t threads) {
  compare_epochs<MoveTail, batch_pcg_factory>(gradient, start, ndim, threads);
  compare_epochs<MoveTail, batch_tau_factory>(gradient, start, ndim, threads);
  compare_epochs<MoveTail, deterministic_factory>(gradient, start, ndim,
                                                  threads);
}

// [[Rcpp::export]]
void check_batch(const std::vector<float> &start, std::size_t ndim,
                 std::size_t threads) {
  constexpr float a = 1.8956059f, b = 0.80063784f, gamma = 1.0f;
  auto compare = [&](const auto &gradient) {
    compare_rngs<true>(gradient, start, ndim, threads);
    compare_rngs<false>(gradient, start, ndim, threads);
  };
  compare(uwot::umap_gradient(a, b, gamma));
  compare(uwot::apumap_gradient(a, b, gamma));
  compare(uwot::lookup_umap_gradient(a, b, gamma));
}

// Pin the approximation itself, since both batch paths use the same power
// function. Test high words on both sides of the bias.
// [[Rcpp::export]]
void check_approx_pow() {
  if (uwot::fastPrecisePow(0.125f, 0.5f) != 0x1.7893fp-2f ||
      uwot::fastPrecisePow(4.0f, 2.75f) != 0x1.7c49fp+5f) {
    Rcpp::stop("Approximate power coefficients changed");
  }
}

// [[Rcpp::export]]
void check_lookup(float a, float b, float gamma) {
  const uwot::umap_gradient exact(a, b, gamma);
  const uwot::lookup_umap_gradient lookup(a, b, gamma);
  for (float d2 : {0x1p-24f, 0x1p-23f, 1.0f, 0x1p16f, 1e9f}) {
    if (lookup.grad_attr(d2, 0, 0) != exact.grad_attr(d2, 0, 0) ||
        lookup.grad_rep(d2, 0, 0) != exact.grad_rep(d2, 0, 0)) {
      Rcpp::stop("Coefficient differs at a table knot or outside the table");
    }
  }
  for (int exponent = -23; exponent < 16; ++exponent) {
    for (int i = 1; i < 1024; i += 2) {
      const float d2 = std::ldexp(1.0f + i / 1024.0f, exponent);
      const float attr = lookup.grad_attr(d2, 0, 0) / exact.grad_attr(d2, 0, 0);
      const float rep = lookup.grad_rep(d2, 0, 0) / exact.grad_rep(d2, 0, 0);
      if (!(std::abs(attr - 1) < 1e-5f && std::abs(rep - 1) < 1e-5f)) {
        Rcpp::stop("Interpolated coefficient exceeds the relative tolerance");
      }
    }
  }
}
