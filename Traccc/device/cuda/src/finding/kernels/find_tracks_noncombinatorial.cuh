// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/finding/device/find_tracks_payload.hpp"
#include "traccc/finding/finding_config.hpp"

// Detray include(s).
#include <detray/core/concepts.hpp>

// CUDA include(s).
#include <cuda_runtime.h>

namespace traccc::cuda {

/// Launch @c traccc::device::find_tracks_noncombinatorial on a CUDA stream.
///
/// @tparam detector_t Device detector type
/// @param[in] grid_size Number of thread blocks in the grid
/// @param[in] block_size Number of threads per block
/// @param[in] stream CUDA stream for the launch
/// @param[in] cfg Track finding configuration with one branch per surface
/// @param[in] det View of the tracking detector
/// @param[in,out] payload Event data and outputs for this step
template <detray::concepts::detector detector_t>
void find_tracks_noncombinatorial(
    const dim3& grid_size, const dim3& block_size, const cudaStream_t& stream,
    const finding_config& cfg, const typename detector_t::const_view_type& det,
    const device::find_tracks_payload& payload);
}  // namespace traccc::cuda
