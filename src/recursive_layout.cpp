// Coarse Adam layout adapted from umap-learn 0.6.1, layouts.py.
// Copyright (c) 2017 Leland McInnes. See inst/UMAP-LICENSE.txt.
#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <random>
#include <vector>

using namespace Rcpp;
namespace {
using std::vector;
using Vec = vector<float>;
using Ids = vector<int>;

// The force-ratio probes use an independent NumPy RandomState(42) per
// layout. Draw bounded ranks with its rejection rule, without reseeding R.
Ids sample_ranks(std::mt19937 &rng, std::size_t count, int limit) {
  uint32_t mask = 1;
  while (mask < uint32_t(limit - 1))
    mask = (mask << 1u) | 1u;
  Ids ranks(count);
  for (int &value : ranks) {
    do {
      value = int(rng() & mask);
    } while (value >= limit);
  }
  return ranks;
}

uint64_t hash64(uint64_t x) {
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30u)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27u)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31u);
}
int start_at(int center, int size, int n) {
  return std::clamp(center - size / 2, 0, n - size);
}
// Approximate projection order by stable buckets. A crowded bucket
// (often coincident positions) triggers a full sort in the reference.
void project(const Vec &x, double dx, double dy, Ids &order) {
  const int n = int(order.size()), bins = std::max(1, n / 4);
  if (!std::isfinite(dx) || !std::isfinite(dy))
    stop("Invalid projection direction in recursive layout");
  vector<double> y(n);
  Ids bucket(n), offset(bins);
  for (std::size_t i = 0; i < y.size(); ++i)
    y[i] = double(x[2 * i]) * dx + double(x[2 * i + 1]) * dy;
  auto [lo, hi] = std::minmax_element(y.begin(), y.end());
  double scale = *hi > *lo ? bins / (*hi - *lo) : 0.;
  for (int i = 0; i < n; i++) {
    bucket[i] = std::min(bins - 1, int((y[i] - *lo) * scale));
    offset[bucket[i]]++;
  }
  if (*std::max_element(offset.begin(), offset.end()) > 256) {
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int i, int j) { return y[i] < y[j]; });
    return;
  }
  int s = 0;
  for (auto &z : offset) {
    int count = z;
    z = s;
    s += count;
  }
  for (int i = 0; i < n; i++)
    order[offset[bucket[i]]++] = i;
}

// Match umap-learn's radial-table eligibility for the coarse curve.
// Gamma is fixed at 4 and the adaptive scale stays near the half-window prior.
struct Kernel {
  Kernel(double a, double b, bool small)
      : a(a), b(b), small(small),
        use_tables(!small && a >= 1e-8 && a <= 1e8 && b >= .5 && b <= 1.5) {}
  double a, b, scale = 1.;
  const bool small, use_tables;
  static constexpr double gamma = 4.;
  Vec att;
  vector<double> rep;
  double attraction(double t) const {
    return t > 0 ? -2 * a * b * std::pow(t, b - 1.) / (1. + a * std::pow(t, b))
                 : 0;
  }
  double repulsion(double t) const {
    if (t <= 0)
      return 0.;
    double r = std::sqrt(t),
           c = scale * 2 * gamma * b / ((.001 + t) * (1. + a * std::pow(t, b)));
    return gamma * std::tanh(c * r / gamma) / r;
  }
  void set_scale(double s) {
    if (!use_tables) {
      scale = s;
      return;
    }
    if (att.empty()) {
      att.resize(40 * 129);
      for (int e = 0; e < 40; e++)
        for (int k = 0; k <= 128; k++)
          att[std::size_t(e) * 129 + k] =
              float(attraction(std::ldexp(1. + k / 128., e - 30)));
    }
    if (rep.empty() || s != scale) {
      scale = s;
      rep.resize(60 * 513);
      for (int e = 0; e < 60; e++)
        for (int k = 0; k <= 512; k++)
          rep[std::size_t(e) * 513 + k] =
              repulsion(std::ldexp(1. + k / 512., e - 40));
    }
  }
  template <int bits, int low, class T>
  float lookup(float t, const vector<T> &v) const {
    static_assert(sizeof(float) == sizeof(uint32_t));
    uint32_t raw;
    std::memcpy(&raw, &t, sizeof(raw));
    int e = int(raw >> 23u) - low;
    constexpr int bins = int(1u << unsigned(bits));
    constexpr uint32_t step = 1u << (23u - bits);
    if (e < 0 || e >= int(v.size()) / (bins + 1))
      return float(bits == 7 ? attraction(t) : repulsion(t));
    int j = e * (bins + 1) + int((raw & 0x7fffffu) / step);
    T f = T(raw & (step - 1u)) / T(step);
    return float(v[j] + f * (v[j + 1] - v[j]));
  }
  void add(int i, int j, bool negative, const Vec &x, Vec &u) const {
    i *= 2;
    j *= 2;
    float dx = x[i] - x[j], dy = x[i + 1] - x[j + 1], t = dx * dx + dy * dy;
    if (t <= 0.f)
      return;
    if (use_tables) {
      float c = negative ? lookup<9, 87>(t, rep) : lookup<7, 97>(t, att);
      u[i] += c * dx;
      u[i + 1] += c * dy;
    } else if (negative) {
      float c = float(scale * 2. * gamma * b);
      c = float(c / ((.001 + double(t)) * (1. + a * std::pow(double(t), b))));
      float g = std::sqrt(c * c * t);
      double f = g > 0 ? gamma * std::tanh(g / gamma) / g : 1.;
      u[i] = float(u[i] + (c * dx) * f);
      u[i + 1] = float(u[i + 1] + (c * dy) * f);
    } else {
      float c = float(-2. * a * b * std::pow(double(t), b - 1.));
      c = float(c / (1. + a * std::pow(double(t), b)));
      if (small)
        c *= .5f;
      u[i] += c * dx;
      u[i + 1] += c * dy;
    }
  }

  // Compare global and windowed negative forces on the same 128 sources.
  // Winsorize log ratios before averaging to limit the effect of outliers.
  double ratio(const Vec &x, const Ids &order, int win,
               std::mt19937 &rng) const {
    const int n = int(order.size());
    const auto src = sample_ranks(rng, 128, n);
    const auto local = sample_ranks(rng, 5 * 128, win);
    const auto global = sample_ranks(rng, 5 * 128, n);
    vector<double> logs;
    for (int s = 0; s < 128; s++) {
      int i = 2 * order[src[s]], first = start_at(src[s], win, n);
      double norm[2];
      for (int q = 0; q < 2; q++) {
        double rx = 0, ry = 0;
        for (int p = 5 * s; p < 5 * s + 5; p++) {
          int j = 2 * order[q ? first + local[p] : global[p]];
          float dx = x[i] - x[j], dy = x[i + 1] - x[j + 1],
                t = dx * dx + dy * dy;
          double c = 2 * gamma * b /
                     (double(.001f + t) * (1 + a * std::pow(double(t), b)));
          double g = c * std::sqrt(t),
                 clip = g > 0 ? gamma * std::tanh(g / gamma) / g : 1.;
          rx += c * dx * clip;
          ry += c * dy * clip;
        }
        norm[q] = std::sqrt(rx * rx + ry * ry);
      }
      if (norm[0] > 0 && norm[1] > 0)
        logs.push_back(std::log(norm[0]) - std::log(norm[1]));
    }
    if (logs.empty())
      return 1.;
    auto sorted = logs;
    std::sort(sorted.begin(), sorted.end());
    auto quantile = [&](double p) {
      double t = double(logs.size() - 1) * p;
      int i = int(t);
      return sorted[i] + (t - i) * (sorted[std::ceil(t)] - sorted[i]);
    };
    double lo = quantile(.1), hi = quantile(.9), sum = 0;
    for (double z : logs)
      sum += std::clamp(z, lo, hi);
    return std::exp(sum / double(logs.size()));
  }
};
} // namespace

// [[Rcpp::export]]
NumericMatrix recursive_layout(const NumericMatrix &start, const S4 &graph,
                               double a, double b, bool good, int window,
                               const NumericMatrix &directions,
                               const RawVector &key) {
  IntegerVector ptr = graph.slot("p"), to = graph.slot("i");
  NumericVector weights = graph.slot("x");
  const int n = start.nrow(), epochs = directions.ncol();
  const bool small = n <= 1024;
  if (n < 2 || n > INT_MAX / 2 || start.ncol() != 2 || ptr.size() != n + 1 ||
      weights.size() != to.size() || !to.size() || ptr[n] != to.size() ||
      epochs < 2 || directions.nrow() != 2 || key.size() != 8 || window < 1 ||
      window >= n)
    stop("Invalid coarse layout inputs");

  uint64_t salt = 0;
  for (int i = 0; i < 8; ++i)
    salt |= uint64_t(key[i]) << (8u * i);
  salt = hash64(salt);
  Kernel forces(a, b, small);
  Vec x(2 * std::size_t(n)), update(x.size()), m(x.size()), v(x.size());
  for (int i = 0; i < 2 * n; ++i) {
    x[i] = float(start(i / 2, i % 2));
    if (!std::isfinite(x[i]))
      stop("Invalid initial coordinate in recursive layout");
  }
  Ids order(n), rank(n);
  std::iota(order.begin(), order.end(), 0);

  // Both direct kernels carry forward each edge's next positive and
  // negative epoch. Only the table kernel uses fixed-point firing rates.
  vector<double> interval, next, next_negative;
  vector<uint32_t> rates;
  const float max_weight = float(max(weights));
  if (forces.use_tables)
    rates.reserve(to.size());
  else
    interval.reserve(to.size());
  for (double weight : weights) {
    const float samples = float(epochs) * (float(weight) / max_weight);
    if (!(samples > 0))
      stop("Invalid coarse edge weight");
    const double spacing = epochs / double(samples);
    if (forces.use_tables)
      rates.push_back(
          uint32_t(std::ceil(std::min(1., 1. / spacing) * 2147483648.)));
    else
      interval.push_back(spacing);
  }
  if (!forces.use_tables) {
    next = interval;
    next_negative = interval;
    for (double &t : next_negative)
      t *= 1.5;
  }

  // Fixed independently at each level to reproduce Python's force probes.
  std::mt19937 probe_rng(42);
  const double prior = std::pow(double(window) / n, .75);
  double scale = prior, anchor = 0;
  constexpr double beta1 = .9f, beta2 = .99f;
  const int warmup = std::min(100, epochs / (good ? 8 : 2));
  for (int epoch = 0; epoch < epochs; ++epoch) {
    checkUserInterrupt();
    if (epoch > 0 || !small)
      project(x, directions(0, epoch), directions(1, epoch), order);
    if (!small) {
      for (int i = 0; i < n; i++)
        rank[order[i]] = i;
      if (epoch >= 10 && epoch <= epochs / 2 && epoch % 10 == 0) {
        double ratio = forces.ratio(x, order, window, probe_rng);
        if (epoch == 10)
          anchor = scale / ratio;
        else {
          double raw = std::clamp(anchor * ratio, .5 * prior, 2. * prior);
          scale *= std::exp(.1 * std::clamp(std::log(raw / scale), std::log(.9),
                                            std::log(1.1)));
        }
      }
      forces.set_scale(scale);
    }

    std::fill(update.begin(), update.end(), 0.f);
    for (int i = 0; i < n; ++i) {
      // The general Adam fallback keeps the large layout's local window.
      // Only the small kernel samples from the full projection.
      const int first = small ? 0 : start_at(rank[i], window, n);
      const int width = small ? n : window;
      int total = 0;
      for (int k = ptr[i]; k < ptr[i + 1]; ++k) {
        if (!forces.use_tables) {
          if (next[k] > epoch)
            continue;
          next[k] += interval[k];
        } else {
          const uint64_t q = uint64_t(epoch) * rates[k];
          if (!epoch || (q & 0x7fffffffu) >= rates[k])
            continue;
          const int count = int(q >> 31u);
          total += (count * 2) / 3 - ((count - 1) * 2) / 3;
        }
        forces.add(i, to[k], false, x, update);
        if (!forces.use_tables) {
          const double spacing = interval[k] * 1.5;
          const int take = int((epoch - next_negative[k]) / spacing);
          for (int p = 0; p < take; ++p) {
            const int offset = int((int64_t(k) * (epoch + p + 1)) % width);
            forces.add(i, order[first + offset], true, x, update);
          }
          next_negative[k] += take * spacing;
        }
      }
      if (forces.use_tables) {
        // Draw negatives from a window centered on this source's rank.
        uint32_t w = hash64(salt ^ (uint64_t(i) * 0x9E3779B97F4A7C15ULL) ^
                            (uint64_t(epoch) * 0xD1B54A32D192ED03ULL));
        for (int p = 0; p < total; ++p) {
          w += 0x9E3779B9u;
          const int j = order[first + int((uint64_t(w) * window) >> 32u)];
          forces.add(i, j, true, x, update);
        }
      }
    }

    // The reference leaves both moments unchanged for zero gradients.
    const double alpha =
        epoch < warmup
            ? (good ? .15 : .9) * std::pow(1. - double(epoch) / warmup, 2) + .1
            : .15 * (1. - double(epoch - warmup) / (epochs - warmup)) + .05;
    const double c1 = 1. - std::pow(beta1, epoch + 1),
                 c2 = 1. - std::pow(beta2, epoch + 1);
    for (int i = 0; i < 2 * n; ++i) {
      if (update[i] == 0.f)
        continue;
      m[i] = float(beta1 * m[i] + (1. - beta1) * update[i]);
      v[i] = float(beta2 * v[i] + (1. - beta2) * (update[i] * update[i]));
      x[i] = float(x[i] + alpha * (m[i] / c1) / (std::sqrt(v[i] / c2) + 1.e-4));
      if (!std::isfinite(x[i]))
        stop("Non-finite coordinate in recursive layout");
    }
  }
  NumericMatrix result(n, 2);
  for (int i = 0; i < 2 * n; ++i)
    result(i / 2, i % 2) = x[i];
  return result;
}
