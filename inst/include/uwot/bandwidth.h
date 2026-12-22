// BSD 2-Clause License
//
// Copyright 2026 James Melville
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

#ifndef UWOT_BANDWIDTH_H
#define UWOT_BANDWIDTH_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace uwot {
namespace calibration {

// Both objectives increase with the search parameter (sigma or beta).
struct Bracket {
  double lo = 0.0;
  double hi = (std::numeric_limits<double>::max)();

  double update(double x, bool above) {
    if (above) {
      hi = x;
    } else {
      lo = x;
    }
    return hi == (std::numeric_limits<double>::max)() ? 2 * x : 0.5 * (lo + hi);
  }
};

// Follow the original search from 1. With a verified window, monotonicity
// determines the direction outside it. Even skipped evaluations cost a step.
template <typename Row>
double bisect(const Row &row, double target, double tol, std::size_t limit,
              std::size_t &failures, const Bracket *window = nullptr) {
  Bracket bounds;
  double x = 1.0, best = x;
  double best_error = (std::numeric_limits<double>::max)();
  for (std::size_t i = 0; i < limit; ++i) {
    if (window && (x <= window->lo || x >= window->hi)) {
      x = bounds.update(x, x >= window->hi);
      continue;
    }
    const double value = row.value(x);
    const double diff = value - target;
    const double error = std::abs(diff);
    if (error < tol) {
      return x;
    }
    if (error < best_error) {
      best = x;
      best_error = error;
    }
    if ((target < row.minimum && value == row.minimum) ||
        (target > row.maximum && value == row.maximum)) {
      break;
    }
    x = bounds.update(x, diff > 0);
  }
  if (window) {
    // A skipped point could have been the best failed iterate.
    return bisect(row, target, tol, limit, failures);
  }
  ++failures;
  return best;
}

template <typename Row>
double solve(const Row &row, double target, double tol, std::size_t limit,
             std::size_t &failures, bool direct) {
  // Ties can put the target at or beyond an attainable limit. Preserve
  // bisection's stopping rule and failure count for these rows.
  if (!(target > row.minimum && target < row.maximum)) {
    return bisect(row, target, tol, limit, failures);
  }
  Bracket bounds;
  double x = row.start();
  // Limit the extra work of predicting the bisection stopping interval.
  const auto steps = direct ? limit : (std::min)(limit, std::size_t{12});
  for (std::size_t i = 0; i < steps && x > 0 && std::isfinite(x); ++i) {
    double moment = 0.0;
    const double diff = row.value(x, &moment) - target;
    const bool usable = moment > 0 && std::isfinite(moment);
    if (std::abs(diff) < tol) {
      if (direct) {
        return x;
      }
      if (!usable) {
        break;
      }
      // Estimate three tolerance widths from the slope, then verify both
      // misses with a margin. The estimate alone never decides a step.
      const double radius = row.radius(x, tol, moment);
      const Bracket window{x - radius, x + radius};
      if (window.lo > 0 && std::isfinite(window.hi) &&
          row.value(window.lo) - target < -1.5 * tol &&
          row.value(window.hi) - target > 1.5 * tol) {
        return bisect(row, target, tol, limit, failures, &window);
      }
      break;
    }
    const double fallback = bounds.update(x, diff > 0);
    const double next = usable ? row.propose(x, diff, moment) : 0.0;
    x = bounds.lo < next && next < bounds.hi ? next : fallback;
  }
  return bisect(row, target, tol, limit, failures);
}

} // namespace calibration
} // namespace uwot

#endif // UWOT_BANDWIDTH_H
