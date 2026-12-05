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
TRACCC_HOST_DEVICE inline void count_contributing_hits(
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
    vecmem::data::vector_view<global_index_t>& cached_hits_view,
    const vecmem::data::vector_view<const unsigned int>& nn_outcome_view,
    vecmem::data::vector_view<unsigned int>& counts_view) {
  if (peak >= n_peaks) {
    return;
  }
  unsigned int found = 0u;
  const vecmem::device_vector<const unsigned int> nn_outcome(nn_outcome_view);
  if (nn_outcome[peak] != 0u) {
    auto cache_view = cached_hits_for_peak(cached_hits_view, peak);
    found = collect_wedge_hits(peak, subgroup, n_cols, n_rows, peak_bins_view,
                               edges_x_view, edges_y_view, radius_view,
                               phi_view, bfield_z_view, wedge_hit_counts_view,
                               wedge_hit_ids_view, cache_view);
  }
  if (subgroup.lane_id() == 0u) {
    vecmem::device_vector<unsigned int> counts(counts_view);
    counts[peak] = found;
  }
}

}  // namespace traccc::device
