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
#include "traccc/finding/device/progressive_kalman_filter.hpp"

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/finding/finding_config.hpp"

namespace traccc::device {

/// Build the output track of a seed from the results of the progressive
/// Kalman filter
///
/// Runs after @c traccc::device::progressive_kalman_filter. It reads the track
/// statistics and the track state candidates of the seed and fills the track
/// container. It does not depend on the detector or the magnetic field.
///
/// Thread @c i builds the output track @c i from the seed
/// @c payload.seed_ids_view[i]. In this kernel, the seed index view must
/// contain all seeds (e.g. sorted by track length). If the view is empty,
/// thread @c i builds the track of seed @c i.
///
/// @param[in] globalIndex   The index of the current thread (= track index)
/// @param[in] cfg           Track finding config object
/// @param[in,out] payload   The payload of the progressive Kalman filter
///
TRACCC_HOST_DEVICE inline void build_pkf_tracks(
    global_index_t globalIndex, const finding_config& cfg,
    const progressive_kalman_filter_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/build_pkf_tracks.ipp"
