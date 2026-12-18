// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "../../../utils/thread_id.hpp"
#include "../find_tracks_noncombinatorial.cuh"

// Project include(s).
#include "traccc/finding/device/find_tracks_noncombinatorial.hpp"

namespace traccc::cuda {
namespace kernels {

/// Run @c traccc::device::find_tracks_noncombinatorial for one input track.
///
/// @tparam detector_t Device detector type
/// @param[in] cfg Track finding configuration with one branch per surface
/// @param[in] det View of the tracking detector
/// @param[in,out] payload Event data and outputs for this step
template <detray::concepts::detector detector_t>
__global__ void find_tracks_noncombinatorial(
    const __grid_constant__ finding_config cfg,
    const __grid_constant__ typename detector_t::const_view_type det,
    const __grid_constant__ device::find_tracks_payload payload) {
  device::find_tracks_noncombinatorial<detector_t>(details::thread_id1{}, cfg,
                                                   det, payload);
}

}  // namespace kernels

template <detray::concepts::detector detector_t>
void find_tracks_noncombinatorial(
    const dim3& grid_size, const dim3& block_size, const cudaStream_t& stream,
    const finding_config& cfg, const typename detector_t::const_view_type& det,
    const device::find_tracks_payload& payload) {
  kernels::find_tracks_noncombinatorial<detector_t>
      <<<grid_size, block_size, 0, stream>>>(cfg, det, payload);
}
}  // namespace traccc::cuda
