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
#include "traccc/finding/device/remove_pkf_duplicates.hpp"

namespace traccc::cuda::kernels {

template <typename resume_state_t>
__global__ void remove_pkf_duplicates(
    const __grid_constant__ device::fill_pkf_resume_sort_keys_payload<
        resume_state_t>
        payload) {
  device::remove_pkf_duplicates(details::global_index1(), payload);
}

}  // namespace traccc::cuda::kernels
