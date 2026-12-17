// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// System include(s).
#include <limits>

namespace traccc::device {

TRACCC_HOST_DEVICE inline void fill_pkf_seed_sort_keys(
    const global_index_t globalIndex,
    const fill_pkf_seed_sort_keys_payload& payload) {
  const bound_track_parameters_collection_types::const_device seeds(
      payload.seeds_view);
  vecmem::device_vector<device::sort_key> keys(payload.keys_view);
  vecmem::device_vector<unsigned int> ids(payload.ids_view);

  if (globalIndex >= seeds.size()) {
    return;
  }

  const vecmem::device_vector<const unsigned int> keep(payload.keep_view);
  keys.at(globalIndex) = (keep.size() == 0u || keep.at(globalIndex) != 0u)
                             ? device::get_sort_key(seeds.at(globalIndex))
                             : std::numeric_limits<device::sort_key>::max();
  ids.at(globalIndex) = globalIndex;
}

}  // namespace traccc::device
