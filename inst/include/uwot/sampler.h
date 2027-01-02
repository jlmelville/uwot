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

#ifndef UWOT_SAMPLER_H
#define UWOT_SAMPLER_H

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace uwot {

// Weighted edge sampler
class Sampler {
public:
  std::size_t epoch;

  Sampler(const std::vector<float> &epochs_per_sample,
          float negative_sample_rate)
      : epoch(0), epochs_per_sample(epochs_per_sample),
        epoch_of_next_sample(epochs_per_sample),
        epochs_per_negative_sample(epochs_per_sample.size()),
        epoch_of_next_negative_sample(epochs_per_sample.size()) {
    if (!(negative_sample_rate > 0) || !std::isfinite(negative_sample_rate)) {
      throw std::invalid_argument(
          "negative_sample_rate must be finite and positive");
    }
    std::size_t esz = epochs_per_sample.size();
    float nsr = 1.0 / negative_sample_rate;
    for (std::size_t i = 0; i < esz; i++) {
      epochs_per_negative_sample[i] = epochs_per_sample[i] * nsr;
      epoch_of_next_negative_sample[i] = epochs_per_negative_sample[i];
    }
  }
  auto is_sample_edge(std::size_t edge) const -> bool {
    return epoch_of_next_sample[edge] <= epoch;
  }
  auto get_num_neg_samples(std::size_t edge) const -> std::size_t {
    if (epoch <= epoch_of_next_negative_sample[edge]) {
      return 0;
    }
    const auto count = (epoch - epoch_of_next_negative_sample[edge]) /
                       epochs_per_negative_sample[edge];
    if (count >=
        static_cast<float>((std::numeric_limits<std::size_t>::max)())) {
      throw std::overflow_error(
          "negative_sample_rate produces too many samples");
    }
    return static_cast<std::size_t>(count);
  }

  void next_sample(std::size_t edge, std::size_t num_neg_samples) {
    epoch_of_next_sample[edge] += epochs_per_sample[edge];
    if (num_neg_samples > 0) {
      epoch_of_next_negative_sample[edge] +=
          num_neg_samples * epochs_per_negative_sample[edge];
    }
  }

private:
  std::vector<float> epochs_per_sample;
  std::vector<float> epoch_of_next_sample;
  std::vector<float> epochs_per_negative_sample;
  std::vector<float> epoch_of_next_negative_sample;
};

} // namespace uwot

#endif // UWOT_SAMPLER_H
