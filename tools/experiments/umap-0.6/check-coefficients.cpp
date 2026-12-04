// Compare the actual float coefficients used in the timed public layouts.
#include "lookup.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

double relative_error(float value, float reference) {
  return std::abs((static_cast<double>(value) - reference) / reference);
}

void check_curve(float min_dist, float a, float b) {
  const uwot::umap_gradient exact(a, b, 1);
  const uwot::apumap_gradient approx(a, b, 1);
  const lookup_gradient repulsion(a, b, 1);
  const attraction_repulsion_gradient both(a, b, 1);
  double max_rep = 0, max_attr = 0, approx_rep = 0, approx_attr = 0;
  unsigned samples = 0;
  for (int exponent = -23; exponent < 16; ++exponent) {
    for (int i = 0; i < 4096; ++i) {
      const float d2 = std::ldexp(1.0f + i / 4096.0f, exponent);
      const float rep = exact.grad_rep(d2, 0, 0);
      const float attr = exact.grad_attr(d2, 0, 0);
      const float lookup_rep = both.grad_rep(d2, 0, 0);
      const float lookup_attr = both.grad_attr(d2, 0, 0);
      assert(std::isfinite(lookup_rep) && std::isfinite(lookup_attr));
      assert(repulsion.grad_rep(d2, 0, 0) == lookup_rep);
      assert(repulsion.grad_attr(d2, 0, 0) == attr);
      if (i % 8 == 0) {
        assert(lookup_rep == rep);
        assert(lookup_attr == attr);
      }
      max_rep = std::max(max_rep, relative_error(lookup_rep, rep));
      max_attr = std::max(max_attr, relative_error(lookup_attr, attr));
      approx_rep =
          std::max(approx_rep, relative_error(approx.grad_rep(d2, 0, 0), rep));
      approx_attr = std::max(approx_attr,
                             relative_error(approx.grad_attr(d2, 0, 0), attr));
      ++samples;
    }
  }
  assert(both.grad_rep(0, 0, 0) == exact.grad_rep(0, 0, 0));
  for (float d2 : {0x1p-24f, 0x1p16f, 1e9f}) {
    assert(both.grad_rep(d2, 0, 0) == exact.grad_rep(d2, 0, 0));
    assert(both.grad_attr(d2, 0, 0) == exact.grad_attr(d2, 0, 0));
  }
  const float last = std::nextafter(0x1p16f, 0.0f);
  assert(relative_error(both.grad_rep(last, 0, 0), exact.grad_rep(last, 0, 0)) <
         1e-5);
  assert(relative_error(both.grad_attr(last, 0, 0),
                        exact.grad_attr(last, 0, 0)) < 1e-5);
  assert(max_attr > 0 && max_attr < 1e-5 && max_rep < 1e-5);
  assert(approx_attr > max_attr && approx_rep > max_rep);
  std::cout << "min_dist=" << min_dist << " samples=" << samples
            << " max_relative_lookup_attr=" << max_attr
            << " max_relative_lookup_rep=" << max_rep
            << " max_relative_approx_attr=" << approx_attr
            << " max_relative_approx_rep=" << approx_rep << '\n';
}

int main() {
  // find_ab_params(spread = 1, min_dist), converted to float by uwot.
  check_curve(0.01f, 1.8956058663810722f, 0.8006378440608558f);
  check_curve(0.1f, 1.576943460357951f, 0.895060878032636f);
}
