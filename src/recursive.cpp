// Recursive initialization adapted from umap-learn 0.6.1, label_prop.py
// and utils.py. Copyright (c) 2017 Leland McInnes. See inst/UMAP-LICENSE.txt.
#include <Rcpp.h>
#include <climits>
#include <cmath>
#include <cstdint>
#include <vector>

using namespace Rcpp;

// Round at the same boundaries as the reference float32 arrays. R's matrix
// products still accumulate in double precision.
// [[Rcpp::export]]
NumericVector recursive_float(const NumericVector &x) {
  NumericVector result = no_init(x.size());
  if (x.hasAttribute("dim"))
    result.attr("dim") = x.attr("dim");
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    const float value = static_cast<float>(x[i]);
    if (!std::isfinite(value))
      stop("Non-finite value in single-precision recursive initialization");
    result[i] = value;
  }
  return result;
}

namespace {
// One Tausworthe draw from the per-row state for a search that found no
// labeled neighbor. Match the signed shift without shifting negative integers.
uint32_t mix(uint64_t x, uint32_t mask, unsigned a, unsigned b, unsigned c) {
  uint64_t mid = uint32_t(x << b) ^ x;
  uint64_t shifted = mid >> c;
  if (mid >> 63u)
    shifted |= (~uint64_t{0}) << (64u - c);
  return ((uint32_t(x) & mask) << a) ^ uint32_t(shifted);
}

int fallback(const IntegerVector &seed, int row, int parts) {
  auto state = [&](int k) { return uint64_t(int64_t(seed[k]) + row); };
  uint32_t u = mix(state(0), ~1u, 12, 13, 19) ^ mix(state(1), ~7u, 4, 2, 25) ^
               mix(state(2), ~15u, 17, 3, 11);
  int64_t value = u < (1u << 31u) ? int64_t(u) : int64_t(u) - 0x100000000LL;
  return int((value % parts + parts) % parts);
}
} // namespace

// A symmetric dgCMatrix stores the neighbors of each vertex in its column.
// [[Rcpp::export]]
IntegerVector recursive_labels(const S4 &graph, const IntegerVector &hubs,
                               const IntegerVector &seed, bool coarse) {
  IntegerVector p = graph.slot("p"), j = graph.slot("i");
  NumericVector w = graph.slot("x");
  if (p.size() < 2 || p.size() - 1 > INT_MAX || hubs.size() >= p.size())
    stop("Invalid graph dimensions for label propagation");
  const int n = int(p.size() - 1), m = int(hubs.size());
  if (m < 1 || seed.size() != 3 || j.size() != w.size() || p[0] != 0 ||
      p[n] != j.size())
    stop("Invalid graph or seeds for label propagation");
  std::vector<int> label(n, -1);
  for (int k = 0; k < m; ++k) {
    int h = hubs[k];
    if (h < 0 || h >= n || label[h] >= 0)
      stop("Invalid hub in label propagation");
    label[h] = k;
  }
  std::vector<double> votes(m);
  std::vector<int> seen;
  int missing = n - m, previous = missing;
  // Fixed assignments. Read the previous pass only. Ties go to the last
  // label in first-encounter order, including equality with the threshold.
  for (int step = 0; step < 100 && missing > 0; ++step) {
    checkUserInterrupt();
    std::vector<int> next = label;
    for (int i = 0; i < n; ++i) {
      if (label[i] >= 0)
        continue;
      double mass = 0;
      seen.clear();
      for (int t = p[i]; t < p[i + 1]; ++t) {
        mass += w[t];
        int k = label[j[t]];
        if (k < 0)
          continue;
        if (votes[k] == 0)
          seen.push_back(k);
        double sum = votes[k] + w[t];
        votes[k] = coarse ? double(float(sum)) : sum;
      }
      double best = coarse ? .1 * mass : 1.;
      int winner = -1;
      for (int k : seen) {
        if (votes[k] >= best) {
          best = votes[k];
          winner = k;
        }
        votes[k] = 0;
      }
      if (winner >= 0) {
        next[i] = winner;
        --missing;
      }
    }
    label.swap(next);
    if (step % 5 == 0) {
      if (missing == previous)
        break;
      previous = missing;
    }
  }

  // Unlike voting, the bounded depth-first search reads newly filled rows.
  std::vector<int> todo;
  for (int i = 0; i < n; ++i) {
    if (i % 4096 == 0)
      checkUserInterrupt();
    if (label[i] >= 0)
      continue;
    todo.assign(1, i);
    for (int k = 0; k < 100 && !todo.empty() && label[i] < 0; ++k) {
      int v = todo.back();
      todo.pop_back();
      for (int t = p[v]; t < p[v + 1]; ++t) {
        int z = j[t];
        if (label[z] >= 0) {
          label[i] = label[z];
          break;
        }
        todo.push_back(z);
      }
    }
    if (label[i] < 0)
      label[i] = fallback(seed, i, m);
  }
  return wrap(label);
}
