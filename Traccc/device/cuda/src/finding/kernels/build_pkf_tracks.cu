// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "../../utils/global_index.hpp"
#include "build_pkf_tracks.cuh"

// Project include(s).
#include "traccc/finding/device/build_pkf_tracks.hpp"

namespace traccc::cuda::kernels {

__global__ void build_pkf_tracks(
    const __grid_constant__ finding_config cfg,
    const __grid_constant__ device::progressive_kalman_filter_payload payload) {
  device::build_pkf_tracks(details::global_index1(), cfg, payload);
}

}  // namespace traccc::cuda::kernels
