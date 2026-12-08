// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/finding/device/build_pkf_tracks.hpp"

namespace traccc::cuda::kernels {

__global__ void build_pkf_tracks(
    const __grid_constant__ finding_config cfg,
    const __grid_constant__ device::progressive_kalman_filter_payload payload);

}
