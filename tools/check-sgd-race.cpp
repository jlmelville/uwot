// Standalone ThreadSanitizer reproducer. See tools/README.md.
#include "pforr.h"
#include "uwot/epoch.h"
#include "uwot/tauprng.h"

#include <cmath>
#include <string>

struct Factory {
  explicit Factory(std::size_t) {}
  void reseed() {}
  uwot::deterministic_ng create(std::size_t) { return {}; }
};

int main(int argc, char **argv) {
  const std::string mode = argc == 2 ? argv[1] : "";
  if (mode != "fit" && mode != "project" && mode != "batch") {
    return 2;
  }

  constexpr unsigned n = 200;
  std::vector<float> coords(n * 2);
  std::vector<unsigned> head, tail, ptr{0};
  // In-place edges are ordered by tail, so each half contains every head.
  // The batch control uses the same complete graph grouped by head.
  for (unsigned i = 0; i < n; ++i) {
    coords[2 * i] = i * 0.03f;
    for (unsigned j = 0; j < n; ++j) {
      if (i != j) {
        head.push_back(mode == "batch" ? i : j);
        tail.push_back(mode == "batch" ? j : i);
      }
    }
    ptr.push_back(head.size());
  }

  const uwot::umap_gradient gradient(1, 1, 1);
  uwot::Sampler sampler(std::vector<float>(head.size(), 1), 5);
  auto callback = std::make_unique<uwot::DoNothingCallback>();
  auto run = [](auto &worker) {
    worker.epoch_begin(1, 10);
    pforr::parallel_for_indexed(worker.n_items, worker, 2, 1);
  };
  if (mode == "fit") {
    // Separate atomic loads and stores would pass TSan but can lose updates.
    uwot::AtomicCoordinate total(0);
    auto add = [&](std::size_t begin, std::size_t end, std::size_t) {
      for (auto i = begin; i < end; ++i) {
        total += 1;
      }
    };
    pforr::parallel_for_indexed(32768, add, 2, 1);
    if (total != 32768) {
      return 1;
    }

    std::vector<uwot::AtomicCoordinate> shared(coords.begin(), coords.end());
    uwot::InPlaceUpdate<true, uwot::AtomicCoordinate> update(shared, shared, 1,
                                                             nullptr);
    uwot::EdgeWorker<uwot::umap_gradient, decltype(update), Factory> worker(
        gradient, update, head, tail, std::move(sampler), 2, n, 2);
    run(worker);
    const std::vector<float> result(shared.begin(), shared.end());
    if (result == coords ||
        !std::all_of(result.begin(), result.end(),
                     [](float x) { return std::isfinite(x); })) {
      return 1;
    }
  } else if (mode == "project") {
    auto fixed = coords;
    auto reference = coords;
    uwot::InPlaceUpdate<false> update(coords, fixed, 1, std::move(callback));
    uwot::EdgeWorker<uwot::umap_gradient, decltype(update), Factory, true>
        worker(gradient, update, head, tail, std::move(sampler), 2, n, 2);
    run(worker);
    if (fixed != reference || coords == reference) {
      return 1;
    }
    uwot::InPlaceUpdate<false> serial(reference, fixed, 1, nullptr);
    uwot::EdgeWorker<uwot::umap_gradient, decltype(serial), Factory> control(
        gradient, serial, head, tail,
        uwot::Sampler(std::vector<float>(head.size(), 1), 5), 2, n, 1);
    control.epoch_begin(1, 10);
    control(0, head.size(), 0);
    if (coords != reference) {
      return 1;
    }
  } else {
    uwot::BatchUpdate<true> update(
        coords, coords, std::make_unique<uwot::Sgd>(1), std::move(callback));
    uwot::NodeWorker<uwot::umap_gradient, decltype(update), Factory> worker(
        gradient, update, head, tail, ptr, std::move(sampler), 2, n);
    run(worker);
  }
}
