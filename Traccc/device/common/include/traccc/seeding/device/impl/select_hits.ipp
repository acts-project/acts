// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <cassert>
#include <limits>

#include <vecmem/containers/device_vector.hpp>
#include <vecmem/containers/jagged_device_vector.hpp>

#include "traccc/definitions/math.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/device/global_index.hpp"

namespace traccc::device {

inline constexpr scalar invalid_cot_theta = std::numeric_limits<scalar>::max();
inline constexpr scalar cot_theta_tolerance = 0.001f;

TRACCC_HOST_DEVICE inline bool valid_cot_theta(const scalar value) {
  // The maximum value marks the diagonal and rejected pairs.
  return value >= -invalid_cot_theta && value < invalid_cot_theta;
}

TRACCC_HOST_DEVICE inline bool cot_theta_hit_matches(const scalar value,
                                                     const scalar mode,
                                                     const bool is_reference) {
  return is_reference || (valid_cot_theta(value) &&
                          math::abs(value - mode) <= cot_theta_tolerance);
}

TRACCC_HOST_DEVICE inline unsigned int cot_theta_sort_size(
    const unsigned int n_values) {
  unsigned int size = 1u;
  while (size < n_values) {
    size *= 2u;
  }
  return size;
}

template <typename subgroup_t>
TRACCC_HOST_DEVICE inline void sort_cot_theta_values(
    vecmem::device_vector<scalar>& values, const unsigned int size,
    const subgroup_t& subgroup) {
  const unsigned int lane = subgroup.lane_id();
  const unsigned int width = subgroup.size();
  for (unsigned int span = 2u; span <= size; span *= 2u) {
    for (unsigned int stride = span / 2u; stride != 0u; stride /= 2u) {
      for (unsigned int pair = lane; pair < size / 2u; pair += width) {
        // Each pair owns two distinct slots for this bitonic sort step.
        const unsigned int left = 2u * pair - (pair & (stride - 1u));
        const unsigned int right = left + stride;
        const scalar a = values[left];
        const scalar b = values[right];
        const bool ascending = (left & span) == 0u;
        if (ascending ? a > b : a < b) {
          values[left] = b;
          values[right] = a;
        }
      }
      subgroup.sync();
    }
  }
}

template <typename subgroup_t>
TRACCC_HOST_DEVICE inline scalar find_cot_theta_mode(
    const vecmem::device_vector<const scalar>& matrix,
    vecmem::data::vector_view<scalar>& scratch_view,
    const subgroup_t& subgroup) {
  const unsigned int n_values = matrix.capacity();
  const unsigned int size = cot_theta_sort_size(n_values);
  assert(size <= scratch_view.capacity());
  vecmem::device_vector<scalar> values(scratch_view);
  const unsigned int lane = subgroup.lane_id();
  for (unsigned int i = lane; i < size; i += subgroup.size()) {
    const scalar value = i < n_values ? matrix[i] : invalid_cot_theta;
    values[i] = valid_cot_theta(value) ? value : invalid_cot_theta;
  }
  subgroup.sync();
  sort_cot_theta_values(values, size, subgroup);

  if (lane == 0u) {
    scalar mode = invalid_cot_theta;
    unsigned int best_count = 0u;
    unsigned int first = 0u;
    while (first < n_values && values[first] != invalid_cot_theta) {
      const scalar value = values[first];
      unsigned int end = first + 1u;
      while (end < n_values &&
             cot_theta_hit_matches(values[end], value, false)) {
        ++end;
      }
      // The first group with the highest frequency wins ties.
      if (end - first > best_count) {
        best_count = end - first;
        mode = value;
      }
      first = end;
    }
    values[0] = mode;
  }
  subgroup.sync();
  return values[0];
}

template <typename subgroup_t>
TRACCC_HOST_DEVICE inline void select_hits(
    const global_index_t peak, const unsigned int n_images,
    const subgroup_t& subgroup,
    const vecmem::data::vector_view<const unsigned int>& nn_outcome_view,
    const vecmem::data::jagged_vector_view<const global_index_t>& hits_view,
    const vecmem::data::jagged_vector_view<const scalar>& cot_theta_matrix_view,
    vecmem::data::vector_view<scalar>& scratch_view,
    vecmem::data::vector_view<scalar>& mode_values_view,
    vecmem::data::vector_view<unsigned int>& n_filtered_hits_view,
    vecmem::data::vector_view<global_index_t>& hit_indexes_view) {
  if (peak >= n_images) {
    return;
  }

  const vecmem::device_vector<const unsigned int> nn_outcome(nn_outcome_view);
  if (nn_outcome[peak] == 0u) {
    return;
  }

  const vecmem::jagged_device_vector<const global_index_t> hits(hits_view);
  const unsigned int n_hits = hits[peak].capacity();
  if (n_hits < 3u) {
    return;
  }

  const vecmem::jagged_device_vector<const scalar> cot_theta_matrices(
      cot_theta_matrix_view);
  const auto& matrix = cot_theta_matrices[peak];
  assert(matrix.capacity() == n_hits * n_hits);
  const scalar mode = find_cot_theta_mode(matrix, scratch_view, subgroup);
  if (mode == invalid_cot_theta) {
    return;
  }

  const unsigned int lane = subgroup.lane_id();
  const unsigned int width = subgroup.size();
  unsigned int best_count = 0u;
  global_index_t best_hit = 0u;
  for (unsigned int row = 0u; row < n_hits; ++row) {
    unsigned int count = 0u;
    for (unsigned int base = 0u; base < n_hits; base += width) {
      const unsigned int col = base + lane;
      const bool matches =
          col < n_hits &&
          cot_theta_hit_matches(matrix[row * n_hits + col], mode, row == col);
      count += subgroup.rank_and_count(matches).count;
    }
    if (count > best_count) {
      best_count = count;
      best_hit = row;
    }
  }

  if (lane == 0u) {
    vecmem::device_vector<scalar> mode_values(mode_values_view);
    vecmem::device_vector<unsigned int> n_filtered_hits(n_filtered_hits_view);
    vecmem::device_vector<global_index_t> hit_indexes(hit_indexes_view);
    mode_values[peak] = mode;
    n_filtered_hits[peak] = best_count;
    hit_indexes[peak] = best_hit;
  }
}

}  // namespace traccc::device
