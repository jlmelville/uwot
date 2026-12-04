// Experimental coefficient lookups in ordinary UMAP.
#ifndef UWOT_EXPERIMENT_LOOKUP_H
#define UWOT_EXPERIMENT_LOOKUP_H

#include "uwot/gradient.h"
#include <cstdint>
#include <cstring>

class coefficient_table {
public:
  template <typename Coefficient>
  explicit coefficient_table(Coefficient coefficient) : values(intervals + 1) {
    for (std::uint32_t i = 0; i <= intervals; ++i) {
      const std::uint32_t bits = first_bits + (i << fraction_bits);
      float d2;
      std::memcpy(&d2, &bits, sizeof(d2));
      values[i] = coefficient(d2);
    }
  }

  static bool covers(float d2) { return d2 >= 0x1p-23f && d2 < 0x1p16f; }

  float interpolate(float d2) const {
    std::uint32_t bits;
    std::memcpy(&bits, &d2, sizeof(bits));
    const auto offset = bits - first_bits;
    const auto index = offset >> fraction_bits;
    const auto fraction = (offset & (stride - 1)) * (1.0f / stride);
    return values[index] + fraction * (values[index + 1] - values[index]);
  }

private:
  static_assert(std::numeric_limits<float>::is_iec559 &&
                sizeof(float) == sizeof(std::uint32_t));
  // Top nine mantissa bits select one of 512 intervals per octave.
  static constexpr unsigned fraction_bits = 23 - 9;
  static constexpr std::uint32_t stride = 1u << fraction_bits;
  static constexpr std::uint32_t first_bits = (127u - 23u) << 23;
  static constexpr std::uint32_t intervals = (23u + 16u) * 512u;
  std::vector<float> values;
};

class lookup_gradient : public uwot::umap_gradient {
public:
  lookup_gradient(float a, float b, float gamma)
      : uwot::umap_gradient(a, b, gamma), repulsion([this](float d2) {
          return uwot::umap_gradient::grad_rep(d2, 0, 0);
        }) {}

  float grad_rep(float d2, std::size_t i, std::size_t j) const {
    return coefficient_table::covers(d2)
               ? repulsion.interpolate(d2)
               : uwot::umap_gradient::grad_rep(d2, i, j);
  }

private:
  coefficient_table repulsion;
};

class attraction_repulsion_gradient : public lookup_gradient {
public:
  attraction_repulsion_gradient(float a, float b, float gamma)
      : lookup_gradient(a, b, gamma), attraction([this](float d2) {
          return uwot::umap_gradient::grad_attr(d2, 0, 0);
        }) {}

  float grad_attr(float d2, std::size_t i, std::size_t j) const {
    return coefficient_table::covers(d2)
               ? attraction.interpolate(d2)
               : uwot::umap_gradient::grad_attr(d2, i, j);
  }

private:
  coefficient_table attraction;
};
#endif
