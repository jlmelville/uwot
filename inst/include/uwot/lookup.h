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
#ifndef UWOT_LOOKUP_H
#define UWOT_LOOKUP_H

#include "gradient.h"
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace uwot {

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

class lookup_umap_gradient : public umap_gradient {
public:
  lookup_umap_gradient(float a, float b, float gamma)
      : umap_gradient(a, b, gamma), attraction([this](float d2) {
          return umap_gradient::grad_attr(d2, 0, 0);
        }),
        repulsion(
            [this](float d2) { return umap_gradient::grad_rep(d2, 0, 0); }) {}

  float grad_attr(float d2, std::size_t i, std::size_t j) const {
    return coefficient_table::covers(d2) ? attraction.interpolate(d2)
                                         : umap_gradient::grad_attr(d2, i, j);
  }
  float grad_rep(float d2, std::size_t i, std::size_t j) const {
    return coefficient_table::covers(d2) ? repulsion.interpolate(d2)
                                         : umap_gradient::grad_rep(d2, i, j);
  }

private:
  coefficient_table attraction, repulsion;
};
} // namespace uwot
#endif // UWOT_LOOKUP_H
