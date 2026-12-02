// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "traccc/device/global_index.hpp"
#include "traccc/seeding/device/impl/contributing_hit_search.ipp"

namespace traccc::device {

TRACCC_HOST_DEVICE
inline void find_contributing_hits(
    const global_index_t globalIndex, const global_index_t n_cols,
    const global_index_t n_rows, const unsigned int n_images,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::vector_view<const scalar>& edges_y_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_r_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_phi_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_bfield_z_view,
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_wedge_association_view,
    const vecmem::data::jagged_vector_view<const global_index_t>&
        global_index_view,
    const vecmem::data::vector_view<const unsigned int>& nn_outcome_view,
    vecmem::data::jagged_vector_view<global_index_t>& hits_view) {
  if (globalIndex >= n_images) {
    return;
  }

  // does not pass the NN selection
  const vecmem::device_vector<const unsigned int> nn_outcome(nn_outcome_view);
  if (nn_outcome[globalIndex] == 0) {
    return;
  }

  // get coordinates
  const vecmem::jagged_device_vector<const global_index_t> global_index(
      global_index_view);
  const auto [wedge_idx, element_idx] =
      get_wedge_element<global_index_t>(globalIndex, global_index);

  const vecmem::device_vector<const scalar> edges_x(edges_x_view);
  const vecmem::device_vector<const scalar> edges_y(edges_y_view);

  const global_index_t peak_global_index = global_index[wedge_idx][element_idx];
  const auto [col, row] = get_col_row(peak_global_index, n_cols, n_rows);
  const scalar min_x = edges_x[col];
  const scalar max_x = edges_x[col + 1];
  const scalar min_y = edges_y[row];
  const scalar max_y = edges_y[row + 1];

  vecmem::jagged_device_vector<global_index_t> hits(hits_view);

  const vecmem::device_vector<const unsigned long long>
      spacepoint_wedge_association(spacepoint_wedge_association_view);
  const vecmem::device_vector<const scalar> spacepoint_r(spacepoint_r_view);
  const vecmem::device_vector<const scalar> spacepoint_phi(spacepoint_phi_view);
  const vecmem::device_vector<const scalar> spacepoint_bfield_z(
      spacepoint_bfield_z_view);

  const unsigned long long wedge_id = (1ULL << wedge_idx);
  for (global_index_t i(0); i < spacepoint_r.capacity(); ++i) {
    // contributes to wedge
    if ((spacepoint_wedge_association[i] & wedge_id) == 0ULL) {
      continue;
    }
    if (contributes_to_peak(min_x, max_x, min_y, max_y, spacepoint_r[i],
                            spacepoint_phi[i], spacepoint_bfield_z[i])) {
      hits[globalIndex].push_back(i);
    }
  }
}

template <typename subgroup_t>
TRACCC_HOST_DEVICE inline void write_contributing_hits(
    global_index_t peak, const subgroup_t& subgroup,
    const contributing_hit_search& search,
    const vecmem::data::jagged_vector_view<global_index_t>& hits_view) {
  if (peak >= search.n_peaks) {
    return;
  }
  const auto output_view = hits_view.ptr()[peak];
  const unsigned int count = output_view.capacity();
  if (count == 0u) {
    return;
  }
  if (count <= hits_per_peak_cache) {
    const vecmem::device_vector<const global_index_t> cached(
        cached_hits_for_peak(search, peak));
    vecmem::device_vector<global_index_t> output(output_view);
    for (unsigned int i = subgroup.lane_id(); i < count; i += subgroup.size()) {
      output[i] = cached[i];
    }
    return;
  }

  // Replay only this peak in its wedge and write the full, ordered row.
  [[maybe_unused]] const auto found =
      collect_wedge_hits(search, peak, subgroup, output_view);
  assert(found == count);
}

}  // namespace traccc::device
