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
    global_index_t peak, const subgroup_t& subgroup,
    const contributing_hit_search& search,
    const vecmem::data::vector_view<const unsigned int>& nn_outcome_view,
    const vecmem::data::vector_view<unsigned int>& counts_view) {
  if (peak >= search.n_peaks) {
    return;
  }
  unsigned int found = 0u;
  const vecmem::device_vector<const unsigned int> nn_outcome(nn_outcome_view);
  if (nn_outcome[peak] != 0u) {
    const auto cache_view = cached_hits_for_peak(search, peak);
    found = collect_wedge_hits(search, peak, subgroup, cache_view);
  }
  if (subgroup.lane_id() == 0u) {
    vecmem::device_vector<unsigned int> counts(counts_view);
    counts[peak] = found;
  }
}

}  // namespace traccc::device
