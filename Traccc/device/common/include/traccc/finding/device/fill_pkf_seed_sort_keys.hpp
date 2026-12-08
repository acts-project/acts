// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/device/global_index.hpp"

// Project include(s).
#include "traccc/edm/device/sort_key.hpp"
#include "traccc/edm/track_parameters.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

/// (Event Data) Payload for the @c traccc::device::fill_pkf_seed_sort_keys
/// function
struct fill_pkf_seed_sort_keys_payload {
  /// View object to the vector of seed track parameters
  bound_track_parameters_collection_types::const_view seeds_view;

  /// View object to the vector of sort keys (output)
  vecmem::data::vector_view<device::sort_key> keys_view;

  /// View object to the vector of seed indices (output)
  vecmem::data::vector_view<unsigned int> ids_view;

  /// View object to the seed flags (optional): seeds with flag 0 get the
  /// largest sort key, so that they are sorted to the end
  vecmem::data::vector_view<const unsigned int> keep_view{};
};

/// Fill the sort key and the seed index for every seed of the progressive
/// Kalman filter
///
/// The seeds are sorted only once before the track following, because the
/// progressive Kalman filter does not stop on the sensitive surfaces
///
/// @param[in] globalIndex   The index of the current thread
/// @param[in,out] payload   The function call payload
///
TRACCC_HOST_DEVICE inline void fill_pkf_seed_sort_keys(
    global_index_t globalIndex, const fill_pkf_seed_sort_keys_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/fill_pkf_seed_sort_keys.ipp"
