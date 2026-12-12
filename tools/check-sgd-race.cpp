// Standalone ThreadSanitizer reproducer. See tools/README.md.
#include "pforr.h"
#include "uwot/epoch.h"
#include "uwot/tauprng.h"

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
  // In-place edges are ordered by tail, so both workers visit every head.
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
  auto in_place = [&](auto &update) {
    uwot::EdgeWorker<uwot::umap_gradient,
                     std::remove_reference_t<decltype(update)>, Factory>
        worker(gradient, update, head, tail, std::move(sampler), 2, n, 2);
    run(worker);
  };
  if (mode == "fit") {
    uwot::InPlaceUpdate<true> update(coords, coords, 1, std::move(callback));
    in_place(update);
  } else if (mode == "project") {
    auto fixed = coords;
    uwot::InPlaceUpdate<false> update(coords, fixed, 1, std::move(callback));
    in_place(update);
  } else {
    uwot::BatchUpdate<true> update(
        coords, coords, std::make_unique<uwot::Sgd>(1), std::move(callback));
    uwot::NodeWorker<uwot::umap_gradient, decltype(update), Factory> worker(
        gradient, update, head, tail, ptr, std::move(sampler), 2, n);
    run(worker);
  }
}
