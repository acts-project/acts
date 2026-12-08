// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "../../utils/global_index.hpp"

// Project include(s).
#include "traccc/finding/device/deduplicate_pkf_seeds.hpp"
#include "traccc/finding/finding_config.hpp"

// Detray include(s).
#include <detray/core/detector.hpp>

namespace traccc::cuda::kernels {

/// CUDA kernel for running @c traccc::device::fill_pkf_seed_perigee
///
/// @tparam detector_t The (host) detector type
/// @tparam bfield_t The magnetic field view type
template <detray::concepts::detector detector_t, typename bfield_t>
__global__ void fill_pkf_seed_perigee(
    const __grid_constant__ finding_config cfg,
    const detray::detector_view_t<detector_t> det_view, const bfield_t field,
    const __grid_constant__ device::fill_pkf_seed_perigee_payload payload) {
  const detray::detector_device_t<detector_t> det{det_view};
  device::fill_pkf_seed_perigee(details::global_index1(), cfg, det, field,
                                payload);
}

/// CUDA kernel for running @c traccc::device::mark_pkf_seed_duplicates
__global__ void mark_pkf_seed_duplicates(
    const __grid_constant__ finding_config cfg,
    const __grid_constant__ device::mark_pkf_seed_duplicates_payload payload);

}  // namespace traccc::cuda::kernels
