// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/device/concepts/thread_id.hpp"
#include "traccc/finding/device/find_tracks_payload.hpp"

// Project include(s).
#include "traccc/definitions/primitives.hpp"
#include "traccc/finding/finding_config.hpp"

// Detray include(s)
#include <detray/core/concepts.hpp>

namespace traccc::device {

/// Find at most one successor for a live input track on its current surface.
///
/// Each thread selects the compatible measurement with the lowest predicted
/// chi2, breaking ties by measurement index. If no measurement qualifies or
/// the update fails, the thread creates a hole when allowed. If a hole is
/// forbidden in that case, the track ends and its previous link becomes a
/// tip if the track is long enough.
///
/// @tparam detector_t Device detector type
/// @tparam thread_id_t Thread identifier type
/// @param[in] thread_id Global x index identifies the input track parameters
/// @param[in] cfg Track finding configuration with one branch per surface
/// @param[in] det_data View of the tracking detector
/// @param[in,out] payload Event data, per-input outputs, link count and tips
///
template <detray::concepts::detector detector_t,
          concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void find_tracks_noncombinatorial(
    const thread_id_t& thread_id, const finding_config& cfg,
    typename detector_t::const_view_type det_data,
    const find_tracks_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/find_tracks_noncombinatorial.ipp"
