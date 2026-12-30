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

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <type_traits>
#include <vector>

#include "uwot/coords.h"
#include "uwot/epoch.h"
#include "uwot/gradient.h"
#include "uwot/lookup.h"
#include "uwot/optimize.h"
#include "uwot/sampler.h"

#include "rng.h"
#include "rparallel.h"
#include "rprogress.h"

using namespace Rcpp;

// Check the input before narrowing, then enforce bounds that rounding can hit.
auto nonnegative_float(const List &args, const char *name, double fallback = 0)
    -> float {
  if (!args.containsElementNamed(name)) {
    return static_cast<float>(fallback);
  }
  const RObject x = args[name];
  if (!(Rf_isReal(x) || Rf_isInteger(x)) || Rf_xlength(x) != 1 ||
      Rf_isArray(x)) {
    stop("%s must be a single number", name);
  }
  const double value = as<double>(x);
  if (!std::isfinite(value) || value < 0 ||
      value > std::numeric_limits<float>::max()) {
    stop("%s must be finite and non-negative in single precision", name);
  }
  return static_cast<float>(value);
}

auto positive_float(const List &args, const char *name, double fallback = 0)
    -> float {
  const float value = nonnegative_float(args, name, fallback);
  if (value == 0) {
    stop("%s must be positive in single precision", name);
  }
  return value;
}

struct UmapFactory {
  bool move_other;
  const std::string &rng_type;
  std::vector<float> &head_embedding;
  std::vector<float> &tail_embedding;
  const std::vector<unsigned int> &positive_head;
  const std::vector<unsigned int> &positive_tail;
  const std::vector<unsigned int> &positive_ptr;
  unsigned int n_epochs;
  unsigned int n_head_vertices;
  unsigned int n_tail_vertices;
  const std::vector<float> &epochs_per_sample;
  float initial_alpha;
  List opt_args;
  float negative_sample_rate;
  bool batch;
  std::size_t n_threads;
  std::size_t grain_size;
  std::unique_ptr<uwot::EpochCallback> epoch_callback;
  bool verbose;

  UmapFactory(bool move_other, const std::string &rng_type,
              std::vector<float> &head_embedding,
              std::vector<float> &tail_embedding,
              const std::vector<unsigned int> &positive_head,
              const std::vector<unsigned int> &positive_tail,
              const std::vector<unsigned int> &positive_ptr,
              unsigned int n_epochs, unsigned int n_head_vertices,
              unsigned int n_tail_vertices,
              const std::vector<float> &epochs_per_sample, float initial_alpha,
              List opt_args, float negative_sample_rate, bool batch,
              std::size_t n_threads, std::size_t grain_size,
              std::unique_ptr<uwot::EpochCallback> epoch_callback, bool verbose)
      : move_other(move_other), rng_type(rng_type),
        head_embedding(head_embedding), tail_embedding(tail_embedding),
        positive_head(positive_head), positive_tail(positive_tail),
        positive_ptr(positive_ptr), n_epochs(n_epochs),
        n_head_vertices(n_head_vertices), n_tail_vertices(n_tail_vertices),
        epochs_per_sample(epochs_per_sample), initial_alpha(initial_alpha),
        opt_args(opt_args), negative_sample_rate(negative_sample_rate),
        batch(batch), n_threads(n_threads), grain_size(grain_size),
        epoch_callback(std::move(epoch_callback)), verbose(verbose) {}

  template <typename Gradient> void create(const Gradient &gradient) {
    if (move_other) {
      select_batch<true>(gradient);
    } else {
      select_batch<false>(gradient);
    }
  }

  template <bool DoMove, typename Gradient>
  void select_batch(const Gradient &gradient) {
    if (batch) {
      select_rng<DoMove, true>(gradient);
    } else {
      if constexpr (!DoMove) {
        if (n_threads > 1) {
          // Only queries move. Give each one its own random stream.
          select_rng<false, false, true>(gradient);
          return;
        }
      }
      select_rng<DoMove, false>(gradient);
    }
  }

  template <bool DoMove, bool Batch, bool ByQuery = false, typename Gradient>
  void select_rng(const Gradient &gradient) {
    if (rng_type == "pcg") {
      using Factory =
          std::conditional_t<Batch || ByQuery, batch_pcg_factory, pcg_factory>;
      create_worker<DoMove, Batch, ByQuery, Factory>(gradient);
    } else if (rng_type == "tausworthe") {
      using Factory =
          std::conditional_t<Batch || ByQuery, batch_tau_factory, tau_factory>;
      create_worker<DoMove, Batch, ByQuery, Factory>(gradient);
    } else if (rng_type == "deterministic") {
      create_worker<DoMove, Batch, ByQuery, deterministic_factory>(gradient);
    } else {
      stop("Invalid rng type: %s", rng_type);
    }
  }

  std::unique_ptr<uwot::Optimizer> create_optimizer(List opt_args) {
    const auto method = opt_args.containsElementNamed("method")
                            ? as<std::string>(opt_args["method"])
                            : "adam";
    const float alpha = nonnegative_float(opt_args, "alpha", 1.0);
    if (method == "adam") {
      const float beta1 = nonnegative_float(opt_args, "beta1", 0.9);
      const float beta2 = nonnegative_float(opt_args, "beta2", 0.999);
      if (beta1 >= 1 || beta2 >= 1) {
        stop("Adam beta1 and beta2 must be less than 1 in single precision");
      }
      const float eps = positive_float(opt_args, "eps", 1e-7);
      if (verbose) {
        Rcerr << "Optimizing with Adam" << " alpha = " << alpha
              << " beta1 = " << beta1 << " beta2 = " << beta2
              << " eps = " << eps << std::endl;
      }
      return std::make_unique<uwot::Adam>(alpha, beta1, beta2, eps,
                                          head_embedding.size());
    } else if (method == "sgd") {
      if (verbose) {
        Rcerr << "Optimizing with SGD" << " alpha = " << alpha << std::endl;
      }
      return std::make_unique<uwot::Sgd>(alpha);
    } else {
      stop("Unknown optimization method: %s", method);
    }
  }

  template <bool DoMove, bool Batch, bool ByQuery, typename RandFactory,
            typename Gradient>
  void create_worker(const Gradient &gradient) {
    uwot::Sampler sampler(epochs_per_sample, negative_sample_rate);
    const std::size_t ndim = head_embedding.size() / n_head_vertices;

    if constexpr (Batch) {
      auto opt = create_optimizer(opt_args);
      uwot::BatchUpdate<DoMove> update(head_embedding, tail_embedding,
                                       std::move(opt),
                                       std::move(epoch_callback));
      uwot::NodeWorker<Gradient, decltype(update), RandFactory> worker(
          gradient, update, positive_head, positive_tail, positive_ptr,
          std::move(sampler), ndim, n_tail_vertices);
      optimize(worker);
    } else {
      auto in_place = [&](auto &head, auto &tail) {
        using Coordinate = typename std::decay_t<decltype(head)>::value_type;
        uwot::InPlaceUpdate<DoMove, Coordinate> update(
            head, tail, initial_alpha, std::move(epoch_callback));
        uwot::EdgeWorker<Gradient, decltype(update), RandFactory, ByQuery>
            worker(gradient, update, positive_head, positive_tail,
                   std::move(sampler), ndim, n_tail_vertices, n_threads);
        optimize(worker);
      };
      if constexpr (DoMove) {
        if (n_threads > 1) {
          std::vector<uwot::AtomicCoordinate> shared(head_embedding.begin(),
                                                     head_embedding.end());
          in_place(shared, shared);
          std::copy(shared.begin(), shared.end(), head_embedding.begin());
          return;
        }
      }
      in_place(head_embedding, tail_embedding);
    }
  }

  template <typename Worker> void optimize(Worker &worker) {
    RProgress progress(n_epochs, verbose);
    RParallel parallel(n_threads, grain_size);
    uwot::optimize_layout(worker, progress, n_epochs, parallel);
    // The progress monitor has already consumed the R interrupt.
    if (progress.monitor.is_aborted()) {
      throw Rcpp::internal::InterruptedException();
    }
  }
};

auto r_to_coords(NumericMatrix head_embedding,
                 Nullable<NumericMatrix> tail_embedding) -> uwot::Coords {
  auto head_vec = as<std::vector<float>>(head_embedding);
  if (tail_embedding.isNull()) {
    return uwot::Coords(std::move(head_vec));
  } else {
    auto tail_vec = as<std::vector<float>>(tail_embedding);
    return uwot::Coords(std::move(head_vec), std::move(tail_vec));
  }
}

void validate_args(List method_args,
                   const std::vector<std::string> &arg_names) {
  for (auto &arg_name : arg_names) {
    if (!method_args.containsElementNamed(arg_name.c_str())) {
      stop("Missing embedding method argument: %s", arg_name);
    }
  }
}

void create_umap(UmapFactory &umap_factory, List method_args) {
  std::vector<std::string> arg_names = {"a", "b", "gamma", "approx_pow"};
  validate_args(method_args, arg_names);

  const float a = positive_float(method_args, "a");
  const float b = positive_float(method_args, "b");
  const float gamma = nonnegative_float(method_args, "gamma");
  RObject approx_pow = method_args["approx_pow"];
  if (TYPEOF(approx_pow) == STRSXP) {
    if (as<std::string>(approx_pow) != "lookup") {
      stop("Unknown approx_pow mode");
    }
    const uwot::lookup_umap_gradient gradient(a, b, gamma);
    umap_factory.create(gradient);
  } else if (as<bool>(approx_pow)) {
    if (!uwot::valid_approx_exponent(b)) {
      stop("b is too large for approx_pow = TRUE");
    }
    const uwot::apumap_gradient gradient(a, b, gamma);
    umap_factory.create(gradient);
  } else {
    const uwot::umap_gradient gradient(a, b, gamma);
    umap_factory.create(gradient);
  }
}

void create_tumap(UmapFactory &umap_factory, List method_args) {
  std::vector<std::string> arg_names = {"gamma"};
  validate_args(method_args, arg_names);
  const float gamma = nonnegative_float(method_args, "gamma");

  const uwot::tumap_gradient gradient(gamma);
  umap_factory.create(gradient);
}

void create_umapai(UmapFactory &umap_factory, List method_args) {
  std::vector<std::string> arg_names = {"ai", "b", "ndim", "gamma"};
  validate_args(method_args, arg_names);

  std::vector<float> ai = method_args["ai"];
  const float b = positive_float(method_args, "b");
  std::size_t ndim = method_args["ndim"];
  const float gamma = nonnegative_float(method_args, "gamma");
  const uwot::umapai_gradient gradient(std::move(ai), b, ndim, gamma);
  umap_factory.create(gradient);
}

void create_umapai2(UmapFactory &umap_factory, List method_args) {
  std::vector<std::string> arg_names = {"ai", "aj", "b", "ndim", "gamma"};
  validate_args(method_args, arg_names);

  std::vector<float> ai = method_args["ai"];
  std::vector<float> aj = method_args["aj"];
  const float b = positive_float(method_args, "b");
  std::size_t ndim = method_args["ndim"];
  const float gamma = nonnegative_float(method_args, "gamma");
  const uwot::umapai2_gradient gradient(std::move(ai), std::move(aj), b, ndim,
                                        gamma);
  umap_factory.create(gradient);
}

void create_largevis(UmapFactory &umap_factory, List method_args) {
  std::vector<std::string> arg_names = {"gamma"};
  validate_args(method_args, arg_names);

  const float gamma = nonnegative_float(method_args, "gamma");
  const uwot::largevis_gradient gradient(gamma);
  umap_factory.create(gradient);
}

// Wrap Rcpp Function for use as a callback
template <bool DoMoveVertex> struct REpochCallback : uwot::EpochCallback {
  Function f;
  std::size_t ndim;
  REpochCallback(Function f, std::size_t ndim) : f(f), ndim(ndim) {}
  void operator()(std::size_t epoch, std::size_t n_epochs,
                  const std::vector<float> &head_embedding,
                  const std::vector<float> &tail_embedding) override {
    NumericMatrix head_mat(ndim, head_embedding.size() / ndim,
                           head_embedding.begin());
    auto head_matt = transpose(head_mat);
    NumericMatrix tail_mat(ndim, tail_embedding.size() / ndim,
                           tail_embedding.begin());
    auto tail_matt = transpose(tail_mat);
    f(epoch + 1, n_epochs, head_matt, tail_matt);
  }
};

template <> struct REpochCallback<true> : uwot::EpochCallback {
  Function f;
  std::size_t ndim;
  REpochCallback(Function f, std::size_t ndim) : f(f), ndim(ndim) {}
  void operator()(std::size_t epoch, std::size_t n_epochs,
                  const std::vector<float> &head_embedding,
                  const std::vector<float> &) override {
    NumericMatrix m(ndim, head_embedding.size() / ndim, head_embedding.begin());
    auto mt = transpose(m);
    f(epoch + 1, n_epochs, mt);
  }
};

auto create_callback(Nullable<Function> epoch_callback, std::size_t ndim,
                     bool move_other) -> std::unique_ptr<uwot::EpochCallback> {
  if (epoch_callback.isNull()) {
    return nullptr;
  } else {
    if (move_other) {
      return std::make_unique<REpochCallback<true>>(
          as<Function>(epoch_callback), ndim);
    } else {
      return std::make_unique<REpochCallback<false>>(
          as<Function>(epoch_callback), ndim);
    }
  }
}

// [[Rcpp::export]]
NumericMatrix optimize_layout_r(
    NumericMatrix head_embedding, Nullable<NumericMatrix> tail_embedding,
    const std::vector<unsigned int> &positive_head,
    const std::vector<unsigned int> &positive_tail,
    const std::vector<unsigned int> &positive_ptr, unsigned int n_epochs,
    unsigned int n_head_vertices, unsigned int n_tail_vertices,
    const std::vector<float> &epochs_per_sample, const std::string &method,
    List method_args, float initial_alpha, List opt_args,
    Nullable<Function> epoch_callback, float negative_sample_rate,
    const std::string &rng_type = "tausworthe", bool batch = false,
    std::size_t n_threads = 0, std::size_t grain_size = 1,
    bool move_other = true, bool verbose = false) {

  if (!batch && (!std::isfinite(initial_alpha) || initial_alpha < 0)) {
    stop("learning_rate must be finite and non-negative in single precision");
  }
  auto coords = r_to_coords(head_embedding, tail_embedding);
  const std::size_t ndim = head_embedding.size() / n_head_vertices;
  auto uwot_ecb = create_callback(epoch_callback, ndim, move_other);

  UmapFactory umap_factory(move_other, rng_type, coords.get_head_embedding(),
                           coords.get_tail_embedding(), positive_head,
                           positive_tail, positive_ptr, n_epochs,
                           n_head_vertices, n_tail_vertices, epochs_per_sample,
                           initial_alpha, opt_args, negative_sample_rate, batch,
                           n_threads, grain_size, std::move(uwot_ecb), verbose);
  if (verbose) {
    Rcerr << "Using method '" << method << "'" << std::endl;
  }
  if (method == "umap") {
    create_umap(umap_factory, method_args);
  } else if (method == "tumap") {
    create_tumap(umap_factory, method_args);
  } else if (method == "largevis") {
    create_largevis(umap_factory, method_args);
  } else if (method == "leopold") {
    create_umapai(umap_factory, method_args);
  } else if (method == "leopold2") {
    create_umapai2(umap_factory, method_args);
  } else {
    stop("Unknown method: '%s'", method);
  }

  const auto &embedding = coords.get_head_embedding();
  NumericMatrix result(no_init(head_embedding.nrow(), head_embedding.ncol()));
  for (std::size_t i = 0; i < embedding.size(); ++i) {
    if (!std::isfinite(embedding[i])) {
      stop("Optimization produced non-finite embedding coordinates");
    }
    result[i] = embedding[i];
  }
  return result;
}
