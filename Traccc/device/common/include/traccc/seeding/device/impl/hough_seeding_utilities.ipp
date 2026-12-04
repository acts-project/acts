// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <cassert>
#include <cmath>
#include <numbers>
#include <utility>

#include "traccc/definitions/math.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/device/global_index.hpp"
#include "vecmem/containers/jagged_device_vector.hpp"
#include "vecmem/memory/device_atomic_ref.hpp"

#include <cassert>
#include <cmath>
#include <numbers>
#include <utility>

namespace traccc::device {

TRACCC_HOST_DEVICE
inline std::pair<global_index_t, global_index_t> get_col_row(
    const global_index_t global_index,
    [[maybe_unused]] const global_index_t n_cols, const global_index_t n_rows) {
  assert(global_index < n_cols * n_rows);
  global_index_t col = global_index / n_rows;
  return {col, global_index - n_rows * col};
}

template <typename T>
TRACCC_HOST_DEVICE inline std::pair<global_index_t, global_index_t>
get_wedge_element(const global_index_t global_index,
                  const vecmem::jagged_device_vector<const T>& container) {
  global_index_t current_size = global_index;
  global_index_t wedge_idx = 0;
  global_index_t element_idx = 0;

  for (global_index_t i(0); i < container.capacity(); ++i) {
    if (container[i].capacity() > current_size) {
      wedge_idx = i;
      element_idx = current_size;
      break;
    }
    current_size -= container[i].capacity();
  }
  return {wedge_idx, element_idx};
}

TRACCC_HOST_DEVICE
inline unsigned short count_bits(unsigned long long x) {
#ifdef __CUDA_ARCH__
  return static_cast<unsigned short>(__popcll(x));
#else
  x -= (x >> 1) & 0x5555555555555555ULL;

  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);

  x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;

  return static_cast<unsigned short>((x * 0x0101010101010101ULL) >> 56);
#endif
}

TRACCC_HOST_DEVICE
inline int quant(scalar min, scalar max, unsigned nSteps, scalar val) {
  return static_cast<int>((val - min) / (max - min) *
                          static_cast<scalar>(nSteps));
}

TRACCC_HOST_DEVICE
inline scalar transform(const scalar qopt_value, const scalar r,
                        const scalar phi, const scalar magnetic_field_z) {
  const scalar d0 = 0;
  scalar phi_value =
      math::asin(0.50f * r * magnetic_field_z * qopt_value - d0 / r) + phi;
  return ::remainderf(phi_value, 2.00f * std::numbers::pi_v<scalar>);
}

TRACCC_HOST_DEVICE
inline bool contributes_to_peak(const scalar min_x, const scalar max_x,
                                const scalar min_y, const scalar max_y,
                                const scalar r, const scalar phi,
                                const scalar bfield_z) {
  scalar lo = transform(min_x, r, phi, bfield_z);
  scalar hi = transform(max_x, r, phi, bfield_z);
  if (lo > hi) {
    std::swap(lo, hi);
  }
  // Keep the inclusive bin boundaries and the original unordered comparisons.
  return !(lo > max_y || hi < min_y);
}

TRACCC_HOST_DEVICE
inline bool is_local_maximum(const global_index_t globalIndex,
                             const global_index_t n_cols,
                             const global_index_t n_rows,
                             const unsigned int value,
                             const unsigned short* plane, const long long col,
                             const long long row) {
  const long long rows = n_rows;
  const long long cols = n_cols;

  for (int dx = -1; dx <= 1; ++dx) {
    const long long neighbor_col = col + dx;
    if (neighbor_col < 0 || neighbor_col >= cols) {
      continue;
    }

    for (int dy = -1; dy <= 1; ++dy) {
      const long long neighbor_row = (row + dy + rows) % rows;
      const auto neighbor_index =
          static_cast<unsigned long long>(neighbor_col) * n_rows +
          static_cast<unsigned long long>(neighbor_row);

      if (neighbor_index == globalIndex) {
        continue;
      }

      const unsigned int neighbor_value = plane[neighbor_index];
      const bool strict = (dx == -1) || (dx == 0 && dy == 1);
      if (neighbor_value > value || (strict && neighbor_value == value)) {
        return false;
      }
    }  // loop on dx
  }  // loop on dy
  return true;
}

}  // namespace traccc::device
