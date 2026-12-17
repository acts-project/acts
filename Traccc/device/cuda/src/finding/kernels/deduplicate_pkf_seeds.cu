// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "deduplicate_pkf_seeds.cuh"

namespace traccc::cuda::kernels {

__global__ void mark_pkf_seed_duplicates(
    const __grid_constant__ finding_config cfg,
    const __grid_constant__ device::mark_pkf_seed_duplicates_payload payload) {
  device::mark_pkf_seed_duplicates(details::global_index1(), cfg, payload);
}

}  // namespace traccc::cuda::kernels
