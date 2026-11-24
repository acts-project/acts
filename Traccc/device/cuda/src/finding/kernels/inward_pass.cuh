// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/finding/device/inward_pass.hpp"
#include "traccc/finding/measurement_selector.hpp"

namespace traccc::cuda::kernels {

/// CUDA kernel for @c traccc::device::prepare_inward_pass
__global__ void prepare_inward_pass(
    const __grid_constant__ device::prepare_inward_pass_payload payload);

/// CUDA kernel for @c traccc::device::map_inward_tips
__global__ void map_inward_tips(
    const __grid_constant__ device::map_inward_tips_payload payload);

/// CUDA kernel for @c traccc::device::join_inward_tracks
__global__ void join_inward_tracks(
    const __grid_constant__ measurement_selector::config calib_cfg,
    const __grid_constant__ device::join_inward_tracks_payload payload);

}  // namespace traccc::cuda::kernels
