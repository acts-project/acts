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

template <typename subgroup_t>
TRACCC_HOST_DEVICE inline void find_contributing_hits(
    const global_index_t peak, const subgroup_t& subgroup,
    const unsigned int n_cols, const unsigned int n_rows,
    const unsigned int n_peaks,
    const vecmem::data::jagged_vector_view<const global_index_t>&
        peak_bins_view,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::vector_view<const scalar>& edges_y_view,
    const vecmem::data::vector_view<const scalar>& radius_view,
    const vecmem::data::vector_view<const scalar>& phi_view,
    const vecmem::data::vector_view<const scalar>& bfield_z_view,
    const vecmem::data::vector_view<const global_index_t>&
        wedge_hit_counts_view,
    const vecmem::data::vector_view<const global_index_t>& wedge_hit_ids_view,
    const vecmem::data::vector_view<const global_index_t>& cached_hits_view,
    vecmem::data::jagged_vector_view<global_index_t>& hits_view) {
  if (peak >= n_peaks) {
    return;
  }
  auto output_view = hits_view.ptr()[peak];
  const unsigned int count = output_view.capacity();
  if (count == 0u) {
    return;
  }
  if (count <= hits_per_peak_cache) {
    const vecmem::device_vector<const global_index_t> cached(
        cached_hits_for_peak(cached_hits_view, peak));
    vecmem::device_vector<global_index_t> output(output_view);
    for (unsigned int i = subgroup.lane_id(); i < count; i += subgroup.size()) {
      output[i] = cached[i];
    }
    return;
  }

  // Replay only this peak in its wedge and write the full, ordered row.
  [[maybe_unused]] const auto found = collect_wedge_hits(
      peak, subgroup, n_cols, n_rows, peak_bins_view, edges_x_view,
      edges_y_view, radius_view, phi_view, bfield_z_view, wedge_hit_counts_view,
      wedge_hit_ids_view, output_view);
  assert(found == count);
}

}  // namespace traccc::device
