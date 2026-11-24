// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "../../utils/global_index.hpp"
#include "inward_pass.cuh"

namespace traccc::cuda::kernels {

__global__ void prepare_inward_pass(
    const __grid_constant__ device::prepare_inward_pass_payload payload) {
  device::prepare_inward_pass(details::global_index1(), payload);
}

__global__ void map_inward_tips(
    const __grid_constant__ device::map_inward_tips_payload payload) {
  device::map_inward_tips(details::global_index1(), payload);
}

__global__ void join_inward_tracks(
    const __grid_constant__ measurement_selector::config calib_cfg,
    const __grid_constant__ device::join_inward_tracks_payload payload) {
  device::join_inward_tracks(details::global_index1(), calib_cfg, payload);
}

}  // namespace traccc::cuda::kernels
