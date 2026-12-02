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
